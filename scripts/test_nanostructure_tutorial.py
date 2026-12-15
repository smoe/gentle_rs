"""Offline source checks for the DNA nanostructure inspector tutorial."""

import json
import unittest
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
STEM = "11-01_two_helix_nanostructure_inspector"
SOURCE = ROOT / "docs" / "tutorial" / "sources" / f"{STEM}.json"
GUIDE = ROOT / "docs" / "tutorial" / f"{STEM}.md"
FIXTURES = ROOT / "test_files" / "fixtures" / "nanostructures" / "two_helix"


class NanostructureTutorialTests(unittest.TestCase):
    def test_catalog_source_and_review_registration(self):
        source = json.loads(SOURCE.read_text(encoding="utf-8"))
        self.assertEqual(source["schema"], "gentle.tutorial_source.v4")
        self.assertEqual(source["id"], "two_helix_nanostructure_inspector")
        self.assertEqual(source["catalog"]["group"], "11")
        self.assertEqual(source["catalog"]["path"], f"docs/tutorial/{STEM}.md")

        catalog = json.loads((ROOT / "docs/tutorial/catalog.json").read_text())
        entry = next(row for row in catalog["entries"] if row["id"] == source["id"])
        self.assertEqual(entry["path"], source["catalog"]["path"])

        reviews = json.loads((ROOT / "docs/tutorial/review_manifest.json").read_text())
        review = next(row for row in reviews["entries"] if row["tutorial_id"] == source["id"])
        self.assertEqual(review["tutorial_status"], "active")
        self.assertIsNone(review["human_reviewed_at"])

    def test_guide_teaches_scope_recipes_and_decision_owners(self):
        text = GUIDE.read_text(encoding="utf-8")
        for phrase in (
            "no claimed application",
            "How difficult is this?",
            "Scaffolded DNA origami",
            "Tiles or DNA bricks",
            "Wireframe, bundle or free-form structures",
            "Human input is needed for",
            "AI or deterministic software can help with",
            "Experimental evidence is needed for",
            "Where oxView and oxDNA fit",
            "not proof about a tube",
            "missing covalent bond",
            "missing nucleotide or an open gap",
            "not a genomic variant",
            "both complementary strands of helix 1 at offset",
            "deliberate mismatch",
            "ideal lattice: designers use indels",
            "not Watson-Crick mismatches",
            "twist or curvature",
        ):
            self.assertIn(phrase, text)

    def test_guide_uses_provenance_documented_parity_fixture(self):
        text = GUIDE.read_text(encoding="utf-8")
        for name in ("two-helix.sc", "two-helix.cadnano-v2.json"):
            self.assertTrue((FIXTURES / name).is_file())
            self.assertIn(name, text)
        provenance = (FIXTURES / "README.md").read_text(encoding="utf-8")
        self.assertIn("synthetic", provenance.lower())
        self.assertIn("build_two_helix_fixture.py", provenance)

    def test_native_view_reuses_shared_read_only_operation(self):
        ui = (ROOT / "src/app/nanostructure_ui.rs").read_text(encoding="utf-8")
        self.assertIn("Operation::InspectNanostructureDesign", ui)
        self.assertIn("project state unchanged", ui)
        self.assertIn("does not predict folding", ui)
        self.assertIn("not Watson-Crick mismatches", ui)
        self.assertIn("redistribute strain", ui)
        self.assertNotIn("parse_scadnano", ui)
        self.assertNotIn("parse_cadnano", ui)

        glossary = json.loads((ROOT / "docs/glossary.json").read_text())
        command = next(row for row in glossary["commands"] if row["path"] == "nanostructures inspect")
        self.assertIn("gui-menu", command["interfaces"])


if __name__ == "__main__":
    unittest.main()
