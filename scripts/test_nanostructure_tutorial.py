"""Offline source checks for the DNA nanostructure inspector tutorial."""

import json
import unittest
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
STEM = "11-02_two_helix_nanostructure_inspector"
SOURCE = ROOT / "docs" / "tutorial" / "sources" / f"{STEM}.json"
GUIDE = ROOT / "docs" / "tutorial" / f"{STEM}.md"
PRIMER_STEM = "11-01_dna_origami_primer"
PRIMER_SOURCE = ROOT / "docs" / "tutorial" / "sources" / f"{PRIMER_STEM}.json"
PRIMER = ROOT / "docs" / "tutorial" / f"{PRIMER_STEM}.md"
CADNANO_STEM = "11-03_read_cadnano_honeycomb_geometry"
CADNANO_SOURCE = ROOT / "docs" / "tutorial" / "sources" / f"{CADNANO_STEM}.json"
CADNANO_GUIDE = ROOT / "docs" / "tutorial" / f"{CADNANO_STEM}.md"
CADNANO_WORKFLOW_STEM = "11-04_plan_cadnano_staples_and_export"
CADNANO_WORKFLOW_SOURCE = (
    ROOT / "docs" / "tutorial" / "sources" / f"{CADNANO_WORKFLOW_STEM}.json"
)
CADNANO_WORKFLOW_GUIDE = ROOT / "docs" / "tutorial" / f"{CADNANO_WORKFLOW_STEM}.md"
RECIPE_STEM = "11-05_choose_nanostructure_recipe"
RECIPE_SOURCE = ROOT / "docs" / "tutorial" / "sources" / f"{RECIPE_STEM}.json"
RECIPE_GUIDE = ROOT / "docs" / "tutorial" / f"{RECIPE_STEM}.md"
FIXTURES = ROOT / "test_files" / "fixtures" / "nanostructures" / "two_helix"


class NanostructureTutorialTests(unittest.TestCase):
    def test_primer_defines_terms_and_design_uses(self):
        source = json.loads(PRIMER_SOURCE.read_text(encoding="utf-8"))
        self.assertEqual(source["id"], "dna_origami_primer")
        self.assertEqual((source["catalog"]["group"], source["catalog"]["group_position"]), ("11", 1))

        text = PRIMER.read_text(encoding="utf-8")
        for phrase in (
            "the **scaffold**: one long single-stranded DNA molecule",
            "A **staple** is a shorter DNA oligonucleotide",
            "Staples are not generic glue",
            "Why use DNA as construction material?",
            "A **sticky end** or **cohesive end**",
            "A **Holliday junction**",
            "A **double-crossover (DX) tile**",
            "5′ and 3′ direction; antiparallel pairing",
            "At a **crossover**",
            "that discontinuity is a **nick**",
            "intentional lattice mismatch",
            "not Watson–Crick mismatches",
            "A **loopout**",
            "An **extension**",
            "How a scaffolded origami is designed",
            "Route the scaffold",
            "Partition the complementary path into staples",
            "Assemble and validate experimentally",
            "Structural and dynamic DNA nanotechnology",
            "An evidence ladder",
            "DNA aptamers for gene-therapy targeting",
            "It is not a staple",
            "receptor-mediated internalisation",
            "SELEX or cell-SELEX",
            "not a current authority",
            "11.02: Understand a two-helix DNA nanostructure",
        ):
            self.assertIn(phrase, text)

    def test_catalog_source_and_review_registration(self):
        source = json.loads(SOURCE.read_text(encoding="utf-8"))
        self.assertEqual(source["schema"], "gentle.tutorial_source.v4")
        self.assertEqual(source["id"], "two_helix_nanostructure_inspector")
        self.assertEqual(source["catalog"]["group"], "11")
        self.assertEqual(source["catalog"]["group_position"], 2)
        self.assertEqual(source["catalog"]["path"], f"docs/tutorial/{STEM}.md")

        catalog = json.loads((ROOT / "docs/tutorial/catalog.json").read_text())
        entry = next(row for row in catalog["entries"] if row["id"] == source["id"])
        self.assertEqual(entry["path"], source["catalog"]["path"])

        reviews = json.loads((ROOT / "docs/tutorial/review_manifest.json").read_text())
        primer_review = next(row for row in reviews["entries"] if row["tutorial_id"] == "dna_origami_primer")
        self.assertEqual(primer_review["tutorial_status"], "active")
        review = next(row for row in reviews["entries"] if row["tutorial_id"] == source["id"])
        self.assertEqual(review["tutorial_status"], "active")
        self.assertIsNone(review["human_reviewed_at"])

        cadnano_source = json.loads(CADNANO_SOURCE.read_text(encoding="utf-8"))
        self.assertEqual(cadnano_source["schema"], "gentle.tutorial_source.v4")
        self.assertEqual(cadnano_source["id"], "read_cadnano_honeycomb_geometry")
        self.assertEqual(
            (cadnano_source["catalog"]["group"], cadnano_source["catalog"]["group_position"]),
            ("11", 3),
        )
        cadnano_entry = next(
            row for row in catalog["entries"] if row["id"] == cadnano_source["id"]
        )
        self.assertEqual(cadnano_entry["path"], cadnano_source["catalog"]["path"])
        cadnano_review = next(
            row for row in reviews["entries"] if row["tutorial_id"] == cadnano_source["id"]
        )
        self.assertEqual(cadnano_review["tutorial_status"], "active")
        self.assertIsNone(cadnano_review["human_reviewed_at"])

        workflow_source = json.loads(CADNANO_WORKFLOW_SOURCE.read_text(encoding="utf-8"))
        self.assertEqual(workflow_source["id"], "plan_cadnano_staples_and_export")
        self.assertEqual(
            (workflow_source["catalog"]["group"], workflow_source["catalog"]["group_position"]),
            ("11", 4),
        )
        workflow_entry = next(
            row for row in catalog["entries"] if row["id"] == workflow_source["id"]
        )
        self.assertEqual(workflow_entry["path"], workflow_source["catalog"]["path"])
        workflow_review = next(
            row for row in reviews["entries"] if row["tutorial_id"] == workflow_source["id"]
        )
        self.assertEqual(workflow_review["tutorial_status"], "active")
        self.assertIsNone(workflow_review["human_reviewed_at"])

        recipe_source = json.loads(RECIPE_SOURCE.read_text(encoding="utf-8"))
        self.assertEqual(recipe_source["id"], "choose_nanostructure_recipe")
        self.assertEqual(
            (recipe_source["catalog"]["group"], recipe_source["catalog"]["group_position"]),
            ("11", 5),
        )
        recipe_entry = next(
            row for row in catalog["entries"] if row["id"] == recipe_source["id"]
        )
        self.assertEqual(recipe_entry["path"], recipe_source["catalog"]["path"])
        recipe_review = next(
            row for row in reviews["entries"] if row["tutorial_id"] == recipe_source["id"]
        )
        self.assertEqual(recipe_review["tutorial_status"], "active")
        self.assertIsNone(recipe_review["human_reviewed_at"])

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

    def test_cadnano_lesson_connects_geometry_interface_and_file_without_overclaiming(self):
        text = CADNANO_GUIDE.read_text(encoding="utf-8")
        for phrase in (
            "B-form DNA makes roughly one helical turn per 10.5 base pairs",
            "three neighbour directions",
            "**7 base pairs**",
            "**7, 14 and 21 base pairs**",
            "The **slice view**",
            "The **path view**",
            "An **oligo** in cadnano is a complete physical scaffold or staple molecule",
            "`vstrands`",
            "`scaf` and `stap`",
            "`skip` records deleted positions and `loop` records inserted bases",
            "two-helix.cadnano-v2.json",
            "two-helix.sc",
            "does **not** yet validate lattice-specific crossover windows",
            "cadnano Tutorial 1",
            "Shawn Douglas",
            "not to operate the",
            "or to claim that the design will assemble",
        ):
            self.assertIn(phrase, text)
        self.assertNotIn("will fold", text.lower())

    def test_cadnano_workflow_preserves_dependency_order_and_ordering_boundary(self):
        text = CADNANO_WORKFLOW_GUIDE.read_text(encoding="utf-8")
        for phrase in (
            "cadnano1",
            "Choose virtual helices in cross-section",
            "Route the scaffold as one physical backbone",
            "Add and edit staples deliberately",
            "Assign the scaffold sequence, then derive staples",
            "Review the export as a bill of materials",
            "unwanted circular staples",
            "introduce 5′ and 3′ ends",
            "rederive and review affected staples",
            "Export is not approval",
            "must not infer",
            "submit an order without explicit authorisation",
            "two-helix.sc",
            "two-helix.cadnano-v2.json",
            "not** to fabricate an order sheet",
            "cadnano Tutorial 2",
        ):
            self.assertIn(phrase, text)

    def test_native_view_reuses_shared_read_only_operation(self):
        ui = (ROOT / "src/app/nanostructure_ui.rs").read_text(encoding="utf-8")
        self.assertIn("Operation::InspectNanostructureDesign", ui)
        self.assertIn("project state unchanged", ui)
        self.assertIn("does not predict folding", ui)
        self.assertIn("docs/tutorial/11-01_dna_origami_primer.md", ui)
        self.assertIn("not Watson-Crick mismatches", ui)
        self.assertIn("redistribute strain", ui)
        self.assertNotIn("parse_scadnano", ui)
        self.assertNotIn("parse_cadnano", ui)

        glossary = json.loads((ROOT / "docs/glossary.json").read_text())
        command = next(row for row in glossary["commands"] if row["path"] == "nanostructures inspect")
        self.assertIn("gui-menu", command["interfaces"])

    def test_recipe_lesson_separates_architecture_function_and_evidence(self):
        text = RECIPE_GUIDE.read_text(encoding="utf-8")
        for phrase in (
            "Four layers of a design",
            "Recipe 1: scaffolded DNA origami",
            "Recipe 2: single-stranded DNA bricks",
            "32-nt strands with four 8-nt binding domains",
            "Recipe 3: hierarchical and periodic assembly",
            "Shape is not yet a tool",
            "Name the physical role of the nanostructure",
            "Multivalent aptamer display",
            "DNA aptamers for gene-therapy targeting",
            "functional moiety—here a targeting ligand—not a staple",
            "binding or create steric interference",
            "uptake can occur without endosomal escape",
            "Who decides what?",
            "AI assistance",
            "not validate an IEGT targeting construct",
            "Part 2: Nanofabrication via DNA Single Stranded Bricks",
            "Part 3: DNA-Nanostructure Tools",
            "machine-readable captions were not",
        ):
            self.assertIn(phrase, text)


if __name__ == "__main__":
    unittest.main()
