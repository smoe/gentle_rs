#!/usr/bin/env python3
"""Deterministic unit tests for the external tutorial GUI acceptance runner."""

from __future__ import annotations

import unittest
from pathlib import Path
from tempfile import TemporaryDirectory

from scripts import tutorial_gui_acceptance as acceptance


class TutorialGuiAcceptanceTests(unittest.TestCase):
    def test_feature_target_uses_prepared_content_scope_not_sequence_scope(self) -> None:
        runner = object.__new__(acceptance.TutorialAcceptanceRun)
        runner.sequence_scopes = {"source": "subject-sequence"}
        prepared = {"feature_bindings": [{"source_sequence_id": "source",
                     "feature_index": "0", "subject_scope": "subject-feature",
                     "group_subject_scope": "subject-group"}]}
        runner.feature_scopes = runner.feature_scope_map(prepared)
        runner.feature_group_scopes = runner.feature_scope_map(prepared, group=True)
        step = {"id": "select-snv", "subject": {"sequence": "source", "feature_index": "0"}}
        self.assertEqual(runner.scope_for_step(step), "subject-feature")
        self.assertEqual(runner.scope_for_step({**step, "target": "dna.feature_tree.group"}), "subject-group")
        for subject in [{"sequence": "source", "feature_index": "1"},
                        {"feature_index": "0"}, {"sequence": "source", "feature_index": "00"}]:
            with self.assertRaises(acceptance.AcceptanceFailure):
                runner.scope_for_step({**step, "subject": subject})

    def test_invalid_or_duplicate_prepared_feature_bindings_fail_closed(self) -> None:
        valid = {"source_sequence_id": "source", "feature_index": "0", "subject_scope": "scope"}
        for field, value in [("source_sequence_id", ""), ("feature_index", 0),
                             ("feature_index", "-1"), ("feature_index", "00"),
                             ("feature_index", "\u0660"), ("subject_scope", None)]:
            with self.subTest(field=field, value=value), self.assertRaises(acceptance.AcceptanceFailure):
                acceptance.TutorialAcceptanceRun.feature_scope_map(
                    {"feature_bindings": [{**valid, field: value}]})
        with self.assertRaises(acceptance.AcceptanceFailure):
            acceptance.TutorialAcceptanceRun.feature_scope_map({"feature_bindings": [valid, valid]})

    def test_window_set_is_exact_subject_bound_and_detects_duplicates(self) -> None:
        import copy
        self.assertEqual(acceptance.sequence_subject_scope("tss_locus"),
                         "subject-d5d56e660296e866e6a0c16f7deed261")
        ids = ["tss_locus", "member_plus", "member_minus"]
        items = [{"semantic_id": "window.dna_viewer", "window_id": "window.dna_viewer",
                  "subject_scope": acceptance.sequence_subject_scope(seq_id),
                  "state": {"visible": True, "enabled": True}} for seq_id in ids]
        def verdict(rows):
            return acceptance.dna_windows_observation({"items": rows}, ids)["status"]
        self.assertEqual(verdict(list(reversed(items))), "pass")
        self.assertEqual(verdict(items[:-1]), "fail")
        self.assertEqual(verdict(items + [items[0]]), "fail")
        for field, value in [("subject_scope", None), ("subject_scope", "subject-wrong"),
                             ("state", {"visible": True, "enabled": False})]:
            changed = copy.deepcopy(items)
            changed[0][field] = value
            self.assertEqual(verdict(changed), "fail")
        for invalid in [[], ["a", "a"], [""]]:
            with self.assertRaises(acceptance.AcceptanceFailure):
                acceptance.dna_windows_observation({"items": items}, invalid)

    def test_metadata_checkpoint_saves_before_on_disk_verification(self) -> None:
        for kind in ["facts", "report", "state", "artifact", "expected_effects"]:
            step = {"scientific_effect": False, "verifiers": [{"kind": kind}]}
            self.assertTrue(acceptance.should_save_after_step(True, step, False))
            self.assertFalse(acceptance.should_save_after_step(False, step, False))
        for kind in acceptance.VISUAL_VERIFIERS:
            step = {"scientific_effect": False, "verifiers": [{"kind": kind}]}
            self.assertFalse(acceptance.should_save_after_step(True, step, False))
            self.assertTrue(acceptance.should_save_after_step(True, step, True))

    def test_runner_saves_forget_before_verifying_and_keeps_windows_visual(self) -> None:
        from types import SimpleNamespace
        from unittest.mock import Mock
        runner = object.__new__(acceptance.TutorialAcceptanceRun)
        runner.starter_preparation = {"project_path": "/tmp/unused-project.json"}
        runner.args = SimpleNamespace(timeouts={"io": 10, "instant": 5})
        runner.sequence_scopes = {}
        base = {"prose_step": 1, "window": "window.tss_workspace", "subject": {},
                "interaction": {"kind": "click"}, "timeout_class": "io", "scientific_effect": False}
        runner.acceptance = {"steps": [
            {**base, "id": "forget", "target": "tss.confirm_forget", "persists_project_state": True,
             "verifiers": [{"kind": "facts"}]},
            {**base, "id": "windows", "target": "tss.inspect", "persists_project_state": False,
             "verifiers": [{"kind": "dna_windows"}]},
        ]}
        runner.steps = []
        runner.write_ledger = Mock()
        runner.wait_snapshot = Mock(return_value={"generation": 3})
        runner.item_for = Mock(return_value={"semantic_id": "target"})
        runner.emit_x11 = Mock(return_value={})
        runner.wait_after_interaction = Mock(return_value={"generation": 2})
        runner.retain_step_evidence = Mock(return_value={})
        events = []
        def save(*args):
            events.append("save")
            return {"generation": 3}
        def verify(step, *args):
            events.append(step["id"])
            return []
        runner.save_project = Mock(side_effect=save)
        runner.verify_step = Mock(side_effect=verify)
        runner.execute_steps()
        self.assertEqual(events, ["save", "forget", "windows"])
        self.assertEqual(runner.steps[1]["visual_verdict"], "pass")
        self.assertEqual(runner.steps[1]["scientific_verdict"], "not_requested")

    def test_absent_confirmation_only_satisfies_explicit_absence(self) -> None:
        runner = object.__new__(acceptance.TutorialAcceptanceRun)
        verifier = {"kind": "visible_claim", "semantic_id": "tss.confirm_forget", "visible": False}
        self.assertTrue(runner.visible_claim_holds({"items": []}, verifier, "subject-test"))
        self.assertFalse(runner.visible_claim_holds({"items": []}, {**verifier, "visible": True}, "subject-test"))
        self.assertFalse(runner.visible_claim_holds({"items": []}, {**verifier, "enabled": True}, "subject-test"))

    def test_window_verifier_uses_declared_starter_mapping(self) -> None:
        runner = object.__new__(acceptance.TutorialAcceptanceRun)
        runner.acceptance = {"starter": {"seq_id_map": {"logical": "physical"}}}
        snapshot = {"items": [{"semantic_id": "window.dna_viewer", "window_id": "window.dna_viewer",
                               "subject_scope": acceptance.sequence_subject_scope("physical"),
                               "state": {"visible": True, "enabled": True}}]}
        self.assertEqual(runner.dna_windows_verify(snapshot, {"seq_ids": ["logical"]})["status"], "pass")

    def test_window_set_is_waited_for_before_advancing(self) -> None:
        from unittest.mock import Mock
        runner = object.__new__(acceptance.TutorialAcceptanceRun)
        runner.acceptance = {"starter": {}}
        runner.wait_snapshot = Mock()
        runner.wait_after_interaction({"id": "open", "verifiers": [
            {"kind": "dna_windows", "seq_ids": ["member"]}]}, None, 3, 10)
        predicate = runner.wait_snapshot.call_args.args[0]
        self.assertFalse(predicate({"items": []}))
        self.assertTrue(predicate({"items": [{"semantic_id": "window.dna_viewer", "window_id": "window.dna_viewer",
                                             "subject_scope": acceptance.sequence_subject_scope("member"),
                                             "state": {"visible": True, "enabled": True}}]}))
        self.assertEqual(runner.wait_snapshot.call_args.kwargs["after_generation"], 3)

    def test_tss_report_uses_fixed_validating_route_not_registry_metadata(self) -> None:
        from types import SimpleNamespace
        from unittest.mock import Mock
        runner = object.__new__(acceptance.TutorialAcceptanceRun)
        runner.args = SimpleNamespace(gentle_cli=Path("/tmp/gentle_cli"))
        runner.process_environment = {}
        report = {"schema": "gentle.tss_collection.v1", "collection_id": "toy", "members": [{"id": "a"}]}
        runner.recorder = SimpleNamespace(run_json=Mock(return_value=SimpleNamespace(payload={"result": {"tss_collection": report}})))
        verifier = {"schema": report["schema"], "report_id": "toy", "required_fields": ["members"]}
        result = runner.show_report(Path("/tmp/project.json"), verifier, "inspect")
        self.assertEqual(result["report_id"], "toy")
        self.assertEqual(runner.recorder.run_json.call_args.args[0][-2:], ["shell", "promoters tss-collection toy"])
        report["collection_id"] = "another_collection"
        with self.assertRaises(acceptance.AcceptanceFailure):
            runner.show_report(Path("/tmp/project.json"), verifier, "inspect")
        runner.recorder.run_json.return_value.payload = {"result": {"tss_collection_list": {"collections": []}}}
        with self.assertRaises(acceptance.AcceptanceFailure):
            runner.show_report(Path("/tmp/project.json"), verifier, "inspect")

    def test_sequence_oracle_identity_checks_bases_topology_ends_and_features(self) -> None:
        import copy
        project = {"sequences": {"s": {"seq": {
            "seq": [65, 67, 71, 84], "topology": "Linear", "features": [],
        }, "overhang": {}, "gc_content": {"cached": 1}}}}
        expected = acceptance.sequence_content_identity(project, "s")
        changed = copy.deepcopy(project)
        changed["sequences"]["s"]["gc_content"] = {"cached": 99}
        self.assertEqual(expected, acceptance.sequence_content_identity(changed, "s"))
        for field, value in [("seq", [65]), ("topology", "Circular"), ("features", ["changed"])]:
            changed = copy.deepcopy(project)
            changed["sequences"]["s"]["seq"][field] = value
            self.assertNotEqual(expected, acceptance.sequence_content_identity(changed, "s"))
        changed = copy.deepcopy(project)
        changed["sequences"]["s"]["overhang"] = {"forward_5": "A"}
        self.assertNotEqual(expected, acceptance.sequence_content_identity(changed, "s"))
        with self.assertRaises(acceptance.AcceptanceFailure):
            acceptance.sequence_content_identity(project, "missing")

    def test_canonical_contract_hash_ignores_object_key_order(self) -> None:
        left = {"steps": [{"id": "a", "subject": {"b": "2", "a": "1"}}]}
        right = {"steps": [{"subject": {"a": "1", "b": "2"}, "id": "a"}]}
        self.assertEqual(
            acceptance.sha256_bytes(acceptance.canonical_json_bytes(left)),
            acceptance.sha256_bytes(acceptance.canonical_json_bytes(right)),
        )

    def test_json_path_supports_array_indices(self) -> None:
        value = {"pairs": [{"forward": {"end": 42}}]}
        self.assertEqual(acceptance.json_path(value, "pairs.0.forward.end"), 42)
        with self.assertRaises(KeyError):
            acceptance.json_path(value, "pairs.1.forward.end")

    def test_fixed_shell_command_quotes_runner_owned_paths(self) -> None:
        command = acceptance.fixed_shell_command(
            ["facts", "eval", "@/tmp/run with spaces/fact.json"]
        )
        self.assertEqual(
            command,
            "facts eval '@/tmp/run with spaces/fact.json'",
        )

    def test_report_assertions_cover_values_relations_and_non_empty(self) -> None:
        report = {
            "schema": "gentle.primer_design_report.v1",
            "report_id": "demo",
            "roi_start": 20,
            "roi_end": 40,
            "pairs": [{"forward_end": 10, "reverse_start": 50}],
        }
        verifier = {
            "schema": "gentle.primer_design_report.v1",
            "required_fields": ["report_id", "pairs.0.forward_end"],
            "assertions": [
                {"kind": "value", "path": "report_id", "equals": "demo"},
                {"kind": "value", "path": "pairs", "non_empty": True},
                {
                    "kind": "relation",
                    "left_path": "pairs.0.forward_end",
                    "op": "lte",
                    "right_path": "roi_start",
                },
            ],
        }
        acceptance.assert_report_contract(report, verifier)
        report["pairs"] = []
        with self.assertRaises(acceptance.AcceptanceFailure):
            acceptance.assert_report_contract(report, verifier)

    def test_profile_selection_requires_typed_acceptance(self) -> None:
        manifest = {
            "chapters": [
                {"id": "a", "gui_acceptance": {"profile": "smoke"}},
                {"id": "b", "gui_acceptance": {"profile": "offline-core"}},
            ]
        }
        selected = acceptance.selected_chapters(manifest, [], "smoke")
        self.assertEqual([chapter["id"] for chapter in selected], ["a"])
        with self.assertRaises(acceptance.AcceptanceFailure):
            acceptance.selected_chapters(manifest, ["missing"], None)

    def test_view_only_contract_starts_from_a_satisfied_navigation_invariant(self) -> None:
        self.assertEqual(
            acceptance.expected_starter_completion_truth({"view_only": True}),
            "satisfied",
        )
        self.assertEqual(
            acceptance.expected_starter_completion_truth({}),
            "unsatisfied",
        )

    def test_environment_values_are_hashed_not_exposed(self) -> None:
        rows, names = acceptance.redacted_environment(
            {
                "PATH": "/usr/bin",
                "GENTLE_CACHE": "/private/cache",
                "MISTRAL_API_KEY": "secret-value",
            }
        )
        self.assertEqual(names, {"GENTLE_CACHE", "MISTRAL_API_KEY"})
        serialized = str(rows)
        self.assertNotIn("/private/cache", serialized)
        self.assertNotIn("secret-value", serialized)
        self.assertTrue(all(len(row["value_sha256"]) == 64 for row in rows))

    def test_pending_metadata_is_flushed_before_scientific_effect(self) -> None:
        self.assertTrue(
            acceptance.should_flush_pending_save_before_step(
                True, {"scientific_effect": True}
            )
        )
        self.assertFalse(
            acceptance.should_flush_pending_save_before_step(
                False, {"scientific_effect": True}
            )
        )
        self.assertFalse(
            acceptance.should_flush_pending_save_before_step(
                True, {"scientific_effect": False}
            )
        )

    def test_pre_scientific_save_restores_the_original_native_viewport(self) -> None:
        from types import SimpleNamespace
        from unittest.mock import Mock

        runner = object.__new__(acceptance.TutorialAcceptanceRun)
        runner.starter_preparation = {"project_path": "/tmp/unused-project.json"}
        runner.args = SimpleNamespace(
            timeouts={"interactive": 5, "compute": 10, "io": 10, "instant": 5}
        )
        base = {
            "prose_step": 1,
            "window": "window.pcr_design",
            "subject": {},
            "verifiers": [],
        }
        runner.acceptance = {
            "steps": [
                {
                    **base,
                    "id": "edit",
                    "target": "pcr.design.report_id",
                    "interaction": {"kind": "replace_text"},
                    "timeout_class": "interactive",
                    "persists_project_state": True,
                    "scientific_effect": False,
                },
                {
                    **base,
                    "id": "run",
                    "target": "pcr.design.run",
                    "interaction": {"kind": "click"},
                    "timeout_class": "compute",
                    "persists_project_state": True,
                    "scientific_effect": True,
                    "before": {"fact": "report.exists"},
                    "after": {"fact": "report.exists"},
                },
            ]
        }
        runner.steps = []
        runner.write_ledger = Mock()
        runner.scope_for_step = Mock(return_value=None)
        runner.wait_snapshot = Mock(
            side_effect=[
                {"generation": 1},
                {"generation": 2},
                {"generation": 3},
                {"generation": 5},
            ]
        )
        runner.item_for = Mock(return_value={"semantic_id": "target"})
        runner.emit_x11 = Mock(return_value={})
        runner.wait_after_interaction = Mock(
            side_effect=[{"generation": 2}, {"generation": 4}]
        )
        runner.save_project = Mock(
            side_effect=[{"generation": 3}, {"generation": 5}]
        )
        runner.native_target_binding = Mock(
            return_value={"x11_client_window_id": "0xPCR"}
        )
        runner.ensure_native_window_active = Mock(return_value=[["xdotool", "windowactivate"]])
        runner.fact_eval = Mock(
            side_effect=[{"truth": "unsatisfied"}, {"truth": "satisfied"}]
        )
        runner.verify_step = Mock(return_value=[])
        runner.retain_step_evidence = Mock(return_value={})

        runner.execute_steps()

        runner.ensure_native_window_active.assert_called_once_with("0xPCR")
        self.assertEqual(
            runner.steps[1]["post_save_target_refocus"],
            [["xdotool", "windowactivate"]],
        )

    def test_scoped_lookup_does_not_fall_back_unless_explicit(self) -> None:
        runner = object.__new__(acceptance.TutorialAcceptanceRun)
        snapshot = {
            "items": [
                {
                    "semantic_id": "window.dna_viewer",
                    "window_id": "window.dna_viewer",
                    "subject_scope": None,
                }
            ]
        }
        self.assertIsNone(
            runner.item_for(
                snapshot,
                "window.dna_viewer",
                subject_scope="subject-deadbeef",
            )
        )
        self.assertIsNotNone(
            runner.item_for(
                snapshot,
                "window.dna_viewer",
                subject_scope="subject-deadbeef",
                allow_unscoped_fallback=True,
            )
        )

    def test_screenshot_geometry_uses_physical_pixels_and_clamped_context(self) -> None:
        item = {
            "rect_logical_points": {
                "min_x": 100.0,
                "min_y": 50.0,
                "max_x": 180.0,
                "max_y": 90.0,
            },
            "pixels_per_point": 1.5,
        }
        rectangle = acceptance.semantic_pixel_rect(item)
        self.assertEqual(
            rectangle,
            {"min_x": 150, "min_y": 75, "max_x": 270, "max_y": 135},
        )
        crop = acceptance.padded_crop_rect(rectangle, 320, 200)
        self.assertEqual(crop["min_x"], 0)
        self.assertEqual(crop["min_y"], 0)
        self.assertEqual(crop["max_x"], 320)
        self.assertEqual(crop["max_y"], 200)

    def test_xwininfo_geometry_and_client_to_root_translation(self) -> None:
        native = acceptance.parse_xwininfo_geometry(
            """
  Absolute upper-left X:  1
  Absolute upper-left Y:  20
  Width: 800
  Height: 600
""",
            4194306,
        )
        self.assertEqual(
            native,
            acceptance.NativeWindowGeometry(4194306, 1, 20, 800, 600),
        )
        semantic_window = {
            "rect_logical_points": {
                "min_x": 0.0,
                "min_y": 0.0,
                "max_x": 800.0,
                "max_y": 600.0,
            },
            "pixels_per_point": 1.0,
        }
        target = {
            "rect_logical_points": {
                "min_x": 118.0,
                "min_y": 346.0,
                "max_x": 156.0,
                "max_y": 384.0,
            },
            "pixels_per_point": 1.0,
        }
        self.assertEqual(
            acceptance.native_screen_rect(target, semantic_window, native),
            {"min_x": 119, "min_y": 366, "max_x": 157, "max_y": 404},
        )

    def test_native_translation_rejects_mismatched_scale_and_bounds(self) -> None:
        native = acceptance.NativeWindowGeometry(7, 100, 200, 400, 300)
        semantic_window = {
            "rect_logical_points": {
                "min_x": 10.0,
                "min_y": 20.0,
                "max_x": 410.0,
                "max_y": 320.0,
            },
            "pixels_per_point": 1.0,
        }
        target = {
            "rect_logical_points": {
                "min_x": 20.0,
                "min_y": 30.0,
                "max_x": 40.0,
                "max_y": 50.0,
            },
            "pixels_per_point": 2.0,
        }
        with self.assertRaises(acceptance.AcceptanceFailure):
            acceptance.native_screen_rect(target, semantic_window, native)
        target["pixels_per_point"] = 1.0
        target["rect_logical_points"]["max_x"] = 500.0
        with self.assertRaises(acceptance.AcceptanceFailure):
            acceptance.native_screen_rect(target, semantic_window, native)

    def test_parent_network_namespace_is_explicit_and_distinct(self) -> None:
        acceptance.validate_parent_network_namespace("net:[22]", "net:[11]")
        for own, parent in [
            ("net:[11]", "net:[11]"),
            ("not-a-namespace", "net:[11]"),
            ("net:[22]", ""),
        ]:
            with self.assertRaises(acceptance.AcceptanceFailure):
                acceptance.validate_parent_network_namespace(own, parent)

    def test_ewmh_client_and_process_identifiers_are_parsed_exactly(self) -> None:
        self.assertEqual(
            acceptance.parse_ewmh_client_ids(
                "_NET_CLIENT_LIST(WINDOW): window id # 0x400002, 0x4001cb"
            ),
            [4194306, 4194763],
        )
        self.assertEqual(
            acceptance.parse_ewmh_process_id(
                "_NET_WM_PID(CARDINAL) = 3785622", 4194306
            ),
            3785622,
        )
        self.assertEqual(
            acceptance.parse_ewmh_client_ids(
                "_NET_CLIENT_LIST:  no such atom on any window."
            ),
            [],
        )
        self.assertIsNone(
            acceptance.parse_ewmh_process_id(
                "_NET_WM_PID:  not found.", 4194306
            )
        )
        with self.assertRaises(acceptance.AcceptanceFailure):
            acceptance.parse_ewmh_client_ids("unexpected")

    def test_png_dimensions_and_teaching_svg_bind_one_raw_capture(self) -> None:
        with TemporaryDirectory() as temporary:
            root = Path(temporary)
            png = root / "step.raw.png"
            png.write_bytes(
                b"\x89PNG\r\n\x1a\n"
                + b"\x00\x00\x00\rIHDR"
                + (640).to_bytes(4, "big")
                + (480).to_bytes(4, "big")
            )
            self.assertEqual(acceptance.png_dimensions(png), (640, 480))
            output = root / "step.context.svg"
            acceptance.write_screenshot_view_svg(
                output,
                png,
                640,
                480,
                {"min_x": 100, "min_y": 80, "max_x": 500, "max_y": 380},
                {"min_x": 220, "min_y": 160, "max_x": 280, "max_y": 200},
                "chapter / step",
            )
            svg = output.read_text(encoding="utf-8")
            self.assertIn('href="step.raw.png"', svg)
            self.assertIn('x="-100"', svg)
            self.assertIn('width="60" height="40"', svg)
            self.assertIn("chapter / step", svg)


if __name__ == "__main__":
    unittest.main()
