"""Offline semantic checks for the existing synthetic rack documentation figures.

Default tests run no Rust, renderer, network or native GUI. The opt-in Gibson
replay uses GENTLE_CONTRACT_CLI without building Rust; native CI jobs supply it.
Missing explicitly configured executables fail rather than skip. Existing provenance and
regeneration commands live in docs/figures/README.md. Temporary hero outputs
exercise the Python presentation transform, not current Rust-export freshness.
"""

from pathlib import Path
import hashlib
import json
import os
import re
import subprocess
import sys
import tempfile
import unittest
import xml.etree.ElementTree as ET

ROOT = Path(__file__).resolve().parents[1]
FIGURES = ROOT / "docs/figures"
# Historical publication bytes, verified against Git blobs at d58e1746.
GIBSON_ARCHIVE_SHA256 = {
    "gibson_single_insert_lineage.svg": "02fc3a82e6d24313ef91929581f359147e926010c5adcbc51543ce316f087461",
    "gibson_single_insert_lineage.png": "f3011dde0609348a9e98e2e5d0fd6af491751e92b4739d589869968204ba5e68",
}


def verify_gibson_archives(directory):
    for name, expected in GIBSON_ARCHIVE_SHA256.items():
        if hashlib.sha256((directory / name).read_bytes()).hexdigest() != expected:
            raise ValueError(f"Historical Gibson asset changed: {name}")


def fixture_reverse_complement(sequence):
    if set(sequence) - set("ACGT"):
        raise ValueError("Gibson replay fixture requires unambiguous A/C/G/T")
    return sequence.translate(str.maketrans("ACGT", "TGCA"))[::-1]


class GibsonArchiveTests(unittest.TestCase):
    def test_pinned_publication_hashes_reject_preexisting_drift(self):
        verify_gibson_archives(FIGURES)
        with tempfile.TemporaryDirectory() as temp:
            directory = Path(temp)
            for name in GIBSON_ARCHIVE_SHA256:
                (directory / name).write_bytes((FIGURES / name).read_bytes())
            for name in GIBSON_ARCHIVE_SHA256:
                original = (directory / name).read_bytes()
                (directory / name).write_bytes(original + b"drift")
                with self.assertRaisesRegex(ValueError, name):
                    verify_gibson_archives(directory)
                (directory / name).write_bytes(original)

    def test_replay_reverse_complement_refuses_ambiguous_fixture_bases(self):
        self.assertEqual(fixture_reverse_complement("ACGTAC"), "GTACGT")
        with self.assertRaisesRegex(ValueError, "unambiguous"):
            fixture_reverse_complement("ACNT")


class RackFigureReviewTests(unittest.TestCase):
    def test_scad_openings_retain_bottom_floor_in_all_templates(self):
        cases = (("cell_culture_plate", 6, 1.0),
                 ("gibson_single_insert_storage_rack", 24, 1.2),
                 ("gibson_single_insert_pipetting_rack", 24, 2.0))
        for stem, count, floor in cases:
            text = (FIGURES / f"{stem}.scad").read_text()
            for source in (text, text.replace("\n", "\r\n")):
                with self.subTest(stem=stem, crlf="\r" in source):
                    dimensions = dict(re.findall(r"^(\w+) = ([0-9.]+);", source, re.M))
                    self.assertEqual(float(dimensions["floor_thickness"]), floor)
                    self.assertLess(floor, float(dimensions["rack_height"]))
                    cuts = re.findall(r"translate\(\[([0-9.]+), ([0-9.]+), floor_thickness\]\) cylinder\(h=rack_height - floor_thickness \+ 0.10, d=opening_diameter\);", source)
                    self.assertEqual(len(cuts), count)
                    self.assertNotIn(", -0.05]) cylinder", source)
                    for x, y in cuts:
                        radius = float(dimensions["opening_diameter"]) / 2
                        self.assertGreaterEqual(float(x) - radius, 0)
                        self.assertLessEqual(float(x) + radius, float(dimensions["outer_width"]))
                        self.assertGreaterEqual(float(y) - radius, 0)
                        self.assertLessEqual(float(y) + radius, float(dimensions["outer_depth"]))
        exporter = (ROOT / "src/engine/state/lineage_containers.rs").read_text()
        self.assertIn(", floor_thickness]) cylinder(h=rack_height - floor_thickness + 0.10", exporter)
        self.assertNotIn(", -0.05]) cylinder", exporter)

    def test_hero_transform_preserves_existing_isometric_surface_coordinates(self):
        ns = {"s": "http://www.w3.org/2000/svg"}
        for stem in ("gibson_single_insert_rack_isometric", "cell_culture_plate_isometric"):
            source = FIGURES / f"{stem}.svg"
            original = ET.parse(source).getroot()
            with tempfile.TemporaryDirectory() as temp:
                output = Path(temp) / "hero.svg"
                result = subprocess.run([sys.executable, str(FIGURES / "render_rack_isometric_hero.py"), str(source), str(output)], capture_output=True, text=True, timeout=15)
                self.assertEqual(result.returncode, 0, result.stderr)
                hero = ET.parse(output).getroot()
            self.assertEqual(hero.attrib["data-rack-isometric-template"], original.attrib["data-rack-isometric-template"])
            self.assertEqual([e.attrib["points"] for e in original.findall("s:polygon", ns)][:3], [e.attrib["points"] for e in hero.findall("s:polygon", ns)][:3])
            self.assertIn("data-rack-hero-background", ET.tostring(hero, encoding="unicode"))


@unittest.skipUnless(os.environ.get("GENTLE_CONTRACT_CLI"), "set GENTLE_CONTRACT_CLI for actual Gibson replay")
class GibsonReplayTests(unittest.TestCase):
    def test_two_fresh_replays_preserve_scientific_lineage_and_lanes_not_image_bytes(self):
        cli = str(Path(os.environ["GENTLE_CONTRACT_CLI"]).resolve())
        verify_gibson_archives(FIGURES)
        destination = "gibson_destination_pgex"
        insert = "gibson_insert_demo"
        product = "gibson_destination_pgex_with_gibson_insert_demo"
        left, right = "insert_1_left_insert_primer", "insert_1_right_insert_primer"
        snapshots = []
        for replay in range(2):
            with tempfile.TemporaryDirectory(prefix="gentle-gibson-replay-") as temp:
                state = Path(temp) / "fresh.json"

                def run(*args, parse=True):
                    result = subprocess.run([cli, "--state", str(state), *args], cwd=ROOT,
                                            capture_output=True, text=True, timeout=120)
                    self.assertEqual(result.returncode, 0, result.stderr)
                    return json.loads(result.stdout) if parse else result.stdout

                self.assertFalse(state.exists())
                run("workflow", "@docs/examples/workflows/gibson_specialist_testing_baseline.json")
                before = json.loads(state.read_bytes())
                self.assertEqual(set(before["sequences"]), {destination, insert})
                applied = run("gibson", "apply", "@docs/figures/gibson_single_insert_readme.plan.json")["result"]
                after = json.loads(state.read_bytes())
                self.assertEqual(set(applied["created_seq_ids"]), {left, right, product})
                self.assertEqual(set(after["sequences"]), {destination, insert, left, right, product})

                def bases(data, seq_id):
                    return bytes(data["sequences"][seq_id]["seq"]["seq"]).decode("ascii").upper()

                vector, fragment = bases(before, destination), bases(before, insert)
                fixture_reverse_complement(vector)
                fixture_reverse_complement(fragment)
                for seq_id in (destination, insert):
                    self.assertEqual(after["sequences"][seq_id]["seq"], before["sequences"][seq_id]["seq"])
                self.assertEqual(bases(after, product), vector[:941] + fragment + vector[941:])
                self.assertEqual(after["sequences"][product]["seq"]["topology"], "Circular")
                reverse = fixture_reverse_complement
                self.assertTrue(bases(after, left).startswith(vector[911:941]))
                self.assertTrue(fragment.startswith(bases(after, left)[30:]))
                self.assertTrue(bases(after, right).startswith(reverse(vector[941:971])))
                self.assertTrue(reverse(fragment).startswith(bases(after, right)[30:]))
                for primer in (left, right):
                    self.assertGreaterEqual(len(bases(after, primer)), 48)
                    self.assertLessEqual(len(bases(after, primer)), 65)
                    self.assertEqual(after["sequences"][primer]["seq"]["topology"], "Linear")
                lineage = after["lineage"]
                node_ids = {node: row["seq_id"] for node, row in lineage["nodes"].items()}
                edges = sorted((node_ids[row["from_node_id"]], node_ids[row["to_node_id"]])
                               for row in lineage["edges"])
                self.assertEqual(edges, sorted((source, output) for source in (destination, insert)
                                              for output in (left, right, product)))
                self.assertTrue(all(row["op_id"] == applied["op_id"] for row in lineage["edges"]))
                containers = after["container_state"]
                self.assertEqual(len(containers["arrangements"]), 1)
                arrangement = next(iter(containers["arrangements"].values()))
                lanes = [containers["containers"][cid]["members"] for cid in arrangement["lane_container_ids"]]
                self.assertEqual(lanes, [[destination], [insert], [product]])
                self.assertEqual(arrangement["lane_role_labels"], ["vector", "insert_1", "product"])
                svg = Path(temp) / "current-lineage.svg"
                run("render-lineage-svg", str(svg), parse=False)
                self.assertEqual(ET.parse(svg).getroot().tag, "{http://www.w3.org/2000/svg}svg")
                snapshots.append({"sequences": {key: bases(after, key) for key in after["sequences"]},
                                  "edges": edges, "lanes": lanes})
                print(f"Gibson replay {replay + 1}: two inputs, two primers, product {len(bases(after, product))} bp, three lanes")
        self.assertEqual(snapshots[0], snapshots[1])
        verify_gibson_archives(FIGURES)


if __name__ == "__main__":
    unittest.main()
