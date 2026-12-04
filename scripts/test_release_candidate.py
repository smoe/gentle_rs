#!/usr/bin/env python3
"""Offline release-policy regressions; all Git/installer fixtures are synthetic.

Fixtures are recreated in temporary directories by these tests. No published
tag, private input, network service, Cargo build or real installer is used.
Run with: python3 -m unittest scripts.test_release_candidate -v
"""

from __future__ import annotations

import copy
import hashlib
import json
import os
from pathlib import Path
import re
import subprocess
import sys
import textwrap
import tomllib
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

from scripts import release_candidate as policy
from scripts import release_recovery as recovery_policy
from scripts import check_tutorial_checkouts as checkouts


HISTORICAL_PANEL_REPORTS = tuple(
    f"artifacts/patz1_transcript_assay_panels_cli/artifacts/{name}.report.json"
    for name in (
        "patz1_endpoint_end_matrix",
        "patz1_routine_common_region_screen",
        "patz1_sybr_juc_panel",
    )
)


def validate_historical_panel_provenance(report):
    """Check retained generator identity, independently of today's Cargo version.

    Runtime result compatibility is checked by the Rust tutorial replay; this
    fast gate validates historical provenance and, at its caller, raw hashes.
    """
    if not isinstance(report, dict) or report.get("schema") != "gentle.transcript_assay_panel.v2":
        raise ValueError("unexpected panel schema")
    identity = None
    for field in ("selected_assays", "short_sybr_junction_assays"):
        assays = report.get(field)
        if not isinstance(assays, list) or (field == "selected_assays" and not assays):
            raise ValueError(f"missing or invalid {field}")
        for assay in assays:
            try:
                summary = assay["primer_pair_summary"]
                if summary["schema"] != "gentle.primer_pair_summary.v2":
                    raise ValueError("unexpected primer summary schema")
                version = summary["provenance"]["gentle_version"]
                revision = summary["selection_audit_generator_revision"]
            except (KeyError, TypeError) as error:
                raise ValueError("missing generator provenance") from error
            if not isinstance(version, str) or not re.fullmatch(
                r"(0|[1-9][0-9]*)\.(0|[1-9][0-9]*)\.(0|[1-9][0-9]*)"
                r"(-[0-9A-Za-z-]+(\.[0-9A-Za-z-]+)*)?(\+[0-9A-Za-z-]+(\.[0-9A-Za-z-]+)*)?",
                version,
            ):
                raise ValueError("invalid generator version")
            if not isinstance(revision, str) or not (
                revision == version
                or re.fullmatch(re.escape(version) + r"\+git\.[0-9a-fA-F]{7,40}", revision)
            ):
                raise ValueError("generator revision does not match its version")
            if identity is not None and identity != (version, revision):
                raise ValueError("mixed generator identities within one report")
            identity = (version, revision)
    return identity


class WorkspaceCompilerPolicyTests(unittest.TestCase):
    def test_workspace_members_inherit_compiler_compatibility_policy(self) -> None:
        root = Path(__file__).resolve().parents[1]
        workspace = tomllib.loads((root / "Cargo.toml").read_text())["workspace"]
        for member in workspace["members"]:
            with self.subTest(member=member):
                package = tomllib.loads((root / member / "Cargo.toml").read_text())["package"]
                self.assertEqual(package["edition"], {"workspace": True})
                if "rust-version" in package:
                    self.assertEqual(package["rust-version"], {"workspace": True})
                    self.assertIn("rust-version", workspace["package"])

    def test_sequence_design_keeps_its_private_dependency_free_version(self) -> None:
        root = Path(__file__).resolve().parents[1]
        manifest = tomllib.loads((root / "crates/gentle-sequence-design/Cargo.toml").read_text())
        self.assertEqual(manifest["package"]["version"], "0.1.0")
        self.assertIs(manifest["package"]["publish"], False)
        self.assertEqual(manifest.get("dependencies", {}), {})


class PlatformTestHelperScopeTests(unittest.TestCase):
    """Source guards for Unix-only helpers; Windows compilation remains external."""

    def test_unix_only_helpers_keep_their_existing_callers_target_scope(self):
        root = Path(__file__).resolve().parents[1]
        helpers = {
            "src/engine/tests.rs": (
                "primer_specificity_collection_test_design_report",
                "primer_specificity_parity_projection",
            ),
            "src/engine_shell/tests.rs": (
                "read_acquisition_test_env_lock", "primer3_fixture_path",
                "write_cutrun_shell_reference_catalog", "prepare_cutrun_shell_anchor",
            ),
        }
        callers = {
            "src/engine/tests.rs": (
                "collection_primer_specificity_matches_direct_per_member_assessment",
                "primer3_runtime_reduction_stops_child_and_preserves_output_receipt",
            ),
            "src/engine_shell/tests.rs": (
                "execute_primers_design_internal_vs_primer3_fixture_normalization_parity",
                "execute_primers_preflight_reports_reachable_primer3",
                "execute_cutrun_prepare_and_project_return_shared_payloads",
                "execute_reads_acquire_prepare_with_fake_sra_toolkit_reports_outputs",
                "execute_reads_acquire_prepare_can_be_cancelled_from_progress_callback",
            ),
        }
        for path, names in helpers.items():
            source = (root / path).read_text(encoding="utf-8")
            for name in names:
                with self.subTest(path=path, name=name):
                    self.assertRegex(source, rf"(?m)^#\[cfg\(unix\)\]\nfn {name}\(")
            for name in callers[path]:
                with self.subTest(path=path, caller=name):
                    self.assertRegex(source, rf"(?m)^#\[cfg\(unix\)\]\n(?:#\[test\]\n)?fn {name}\(")

    def test_unix_only_imports_do_not_gate_the_shared_import_groups(self):
        root = Path(__file__).resolve().parents[1]
        for path, item in (
            ("src/engine/tests.rs", "sequence_ops::Primer3PairDesignOptions"),
            ("src/engine_shell/tests.rs", "BIGWIG_TO_BEDGRAPH_ENV_BIN"),
        ):
            with self.subTest(path=path, item=item):
                source = (root / path).read_text(encoding="utf-8")
                self.assertRegex(source, rf"(?m)^#\[cfg\(unix\)\]\nuse crate::engine::{item};$")


class DependencyPinTests(unittest.TestCase):
    @staticmethod
    def vector_pdf_writer_binding_is_shared(lock):
        # Cargo qualifies locked dependency names when multiple versions coexist.
        bindings = []
        for owner in ("GENtle", "svg2pdf"):
            packages = [package for package in lock["package"] if package["name"] == owner]
            if len(packages) != 1:
                return False
            writers = [dependency for dependency in packages[0].get("dependencies", [])
                       if dependency.split()[0] == "pdf-writer"]
            if len(writers) != 1:
                return False
            bindings.append(writers[0])
        return bindings[0] == bindings[1]

    def test_vector_pdf_writer_and_svg2pdf_share_the_same_locked_dependency(self) -> None:
        root = Path(__file__).resolve().parents[1]
        lock_text = (root / "Cargo.lock").read_bytes().decode("utf-8")
        for newline in ("\n", "\r\n"):
            with self.subTest(newline=repr(newline)):
                lock = tomllib.loads(lock_text.replace("\r\n", "\n").replace("\n", newline))
                self.assertTrue(
                    self.vector_pdf_writer_binding_is_shared(lock),
                    "GENtle and svg2pdf must share pdf-writer: to_chunk returns typed Chunk/Ref values",
                )

    def test_vector_pdf_writer_guard_accepts_shared_bindings_not_a_global_version_pin(self) -> None:
        # Synthetic lock graphs: unrelated writer versions may coexist safely.
        for binding in ("pdf-writer", "pdf-writer 0.12.1", "pdf-writer 0.15.0"):
            with self.subTest(binding=binding):
                lock = {"package": [
                    {"name": "GENtle", "dependencies": [binding]},
                    {"name": "svg2pdf", "dependencies": [binding]},
                    {"name": "pdf-writer", "version": "0.12.1"},
                    {"name": "pdf-writer", "version": "0.15.0"},
                ]}
                self.assertTrue(self.vector_pdf_writer_binding_is_shared(lock))

    def test_vector_pdf_writer_guard_rejects_split_missing_or_ambiguous_bindings(self) -> None:
        for bindings in (("pdf-writer 0.15.0", "pdf-writer 0.12.1"),
                         ("pdf-writer 0.12.1", "pdf-writer 0.15.0"),
                         ("pdf-writer", None), (None, "pdf-writer")):
            with self.subTest(bindings=bindings):
                lock = {"package": [
                    {"name": name, "dependencies": [binding] if binding else []}
                    for name, binding in zip(("GENtle", "svg2pdf"), bindings)
                ]}
                self.assertFalse(self.vector_pdf_writer_binding_is_shared(lock))
        self.assertFalse(self.vector_pdf_writer_binding_is_shared({"package": []}))
        self.assertFalse(self.vector_pdf_writer_binding_is_shared({"package": [
            {"name": "GENtle", "dependencies": ["pdf-writer"]},
            {"name": "svg2pdf", "dependencies": ["pdf-writer"]},
            {"name": "svg2pdf", "dependencies": ["pdf-writer"]},
        ]}))
        self.assertFalse(self.vector_pdf_writer_binding_is_shared({"package": [
            {"name": "GENtle", "dependencies": ["pdf-writer 0.12.1", "pdf-writer 0.15.0"]},
            {"name": "svg2pdf", "dependencies": ["pdf-writer 0.12.1"]},
        ]}))

    @staticmethod
    def exact_locked_requirement(requirement, versions):
        return (
            isinstance(requirement, str)
            and re.fullmatch(r"=\d+\.\d+\.\d+", requirement) is not None
            and requirement[1:] in versions
        )

    @staticmethod
    def compatible_locked_requirement(requirement, versions):
        # Only full stable, nonzero-major caret requirements are authorized for bio.
        # This is a narrow policy check, not a replacement for Cargo's resolver.
        def stable_version(value):
            match = re.fullmatch(
                r"([1-9][0-9]*)\.(0|[1-9][0-9]*)\.(0|[1-9][0-9]*)", value
            ) if isinstance(value, str) else None
            return tuple(map(int, match.groups())) if match else None

        minimum = stable_version(requirement.removeprefix("^")) if isinstance(requirement, str) else None
        return minimum is not None and any(
            (version := stable_version(locked)) is not None
            and version[0] == minimum[0]
            and version >= minimum
            for locked in versions
        )

    def test_flagged_dependencies_have_exact_locked_requirements(self) -> None:
        root = Path(__file__).resolve().parents[1]
        manifest_text = (root / "Cargo.toml").read_bytes().decode("utf-8")
        lock_text = (root / "Cargo.lock").read_bytes().decode("utf-8")
        # Semantic TOML consistency only, not Cargo resolution or compilation.
        for newline in ("\n", "\r\n"):
            manifest = tomllib.loads(manifest_text.replace("\r\n", "\n").replace("\n", newline))
            lock = tomllib.loads(lock_text.replace("\r\n", "\n").replace("\n", newline))
            for section, names in (
                (manifest["workspace"]["dependencies"], ("egui", "mlua", "rustyline")),
                (manifest["dependencies"], ("eframe", "egui_extras", "lopdf", "scraper")),
            ):
                for name in names:
                    with self.subTest(dependency=name, newline=repr(newline)):
                        spec = section[name]
                        requirement = spec["version"] if isinstance(spec, dict) else spec
                        versions = {package["version"] for package in lock["package"]
                                    if package["name"] == name}
                        self.assertTrue(
                            self.exact_locked_requirement(requirement, versions),
                            f"{name}: {requirement!r} is not an exact pin to a locked version {versions}",
                        )

    def test_loose_or_unlocked_requirements_cannot_pass_the_guard(self) -> None:
        # Hand-crafted version requirements, never registry/network fixtures.
        for requirement in ("*", "0.*", "4.0.*", "0.37.*", "^0.37.0", "0.37.0",
                            "=999.0.0", None):
            with self.subTest(requirement=requirement):
                self.assertFalse(self.exact_locked_requirement(requirement, {"0.37.0"}))
        self.assertTrue(self.exact_locked_requirement("=0.37.0", {"0.37.0"}))

    def test_bio_has_a_compatible_locked_requirement_in_both_newlines(self) -> None:
        root = Path(__file__).resolve().parents[1]
        manifest_text = (root / "Cargo.toml").read_bytes().decode("utf-8")
        lock_text = (root / "Cargo.lock").read_bytes().decode("utf-8")
        for newline in ("\n", "\r\n"):
            with self.subTest(newline=repr(newline)):
                manifest = tomllib.loads(manifest_text.replace("\r\n", "\n").replace("\n", newline))
                lock = tomllib.loads(lock_text.replace("\r\n", "\n").replace("\n", newline))
                spec = manifest["workspace"]["dependencies"]["bio"]
                requirement = spec["version"] if isinstance(spec, dict) else spec
                versions = {package["version"] for package in lock["package"]
                            if package["name"] == "bio"}
                self.assertTrue(
                    self.compatible_locked_requirement(requirement, versions),
                    f"bio: {requirement!r} must allow compatible updates and match a locked release {versions}",
                )

    def test_bio_allows_newer_compatible_locked_releases(self) -> None:
        for requirement in ("4.2.2", "^4.2.2"):
            for version in ("4.2.2", "4.2.3", "4.3.0", "4.12.0"):
                with self.subTest(requirement=requirement, version=version):
                    self.assertTrue(self.compatible_locked_requirement(requirement, {version}))
        self.assertTrue(self.compatible_locked_requirement("4.2.2", {"3.0.0", "4.3.0"}))

    def test_bio_refuses_unbounded_exact_prerelease_or_incompatible_requirements(self) -> None:
        for requirement in ("*", "=4.*", "4.*", "4.2.*", "4", "4.2", "=4.2.2",
                            ">=4.2.2", "~4.2.2", "^^4.2.2", "4.2.2, <6",
                            "4.2.2-rc.1", "04.2.2", "4.02.2", "0.2.2", None):
            with self.subTest(requirement=requirement):
                self.assertFalse(self.compatible_locked_requirement(requirement, {"4.2.2"}))
        for versions in (set(), {"4.2.1"}, {"4.1.99"}, {"5.0.0"},
                         {"4.3.0-rc.1"}, {"not-a-version"}):
            with self.subTest(versions=versions):
                self.assertFalse(self.compatible_locked_requirement("4.2.2", versions))


class NativeBuildSettingsTests(unittest.TestCase):
    def test_repository_recipe_matches_selected_profile(self) -> None:
        root = Path(__file__).resolve().parents[1]
        self.assertEqual(policy.package_build_recipe(root), {
            "opt_level": 2, "lto": "off", "codegen_units": 256,
            "incremental": False, "debug": 0, "debug_assertions": True,
            "overflow_checks": True, "panic": "unwind", "strip": "none",
        })

    def test_all_version_labels_select_the_same_opt2_recipe(self) -> None:
        for tag in ("v0.1.0-internal.11", "v0.1.0-internal.12", "v0.1.0-internal.13",
                    "v2.3.4-internal.1+build.7",
                    "v0.1.0", "v2.3.4+internal.11", "v0.1.0-rc.1", "v0.1.0-notinternal.11"):
            with self.subTest(tag=tag):
                self.assertEqual(policy.native_build_settings(tag), {
                    "native_profile": "package-opt2", "native_target_subdir": "package-opt2",
                })
        for tag in ("main", "v0.1.0-internal.11\n", "../v0.1.0-internal.11"):
            with self.subTest(tag=tag), self.assertRaises(ValueError):
                policy.native_build_settings(tag)


class ReleaseCandidateTests(unittest.TestCase):
    def write_manifest(self, version: str) -> None:
        # Synthetic candidate manifest; spell out the recipe independently.
        (self.root / "Cargo.toml").write_text(textwrap.dedent(f'''\
            [workspace.package]
            version = "{version}"
            [profile.package-opt2]
            inherits = "dev"
            opt-level = 2
            lto = "off"
            codegen-units = 256
            incremental = false
            debug = 0
            debug-assertions = true
            overflow-checks = true
            panic = "unwind"
            strip = "none"
        '''))

    def setUp(self) -> None:
        self.temp = TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.root = Path(self.temp.name)
        self.git("init", "-q")
        self.git("config", "user.email", "synthetic@example.invalid")
        self.git("config", "user.name", "Synthetic release test")
        self.write_manifest("0.1.0-internal.10")
        (self.root / "Cargo.lock").write_text("# Synthetic lockfile\nversion = 4\n")
        self.git("add", ".")
        self.git("commit", "-qm", "synthetic candidate")
        self.sha = self.git("rev-parse", "HEAD")
        self.tag = "v0.1.0-internal.10"
        self.git("remote", "add", "origin", str(self.root))
        self.env = {
            "CANDIDATE_EVENT": "workflow_dispatch", "CANDIDATE_ACTION": "",
            "CANDIDATE_SHA": self.sha, "PUBLISH_REQUESTED": "false",
            "RELEASE_TAG": self.tag, "WORKFLOW_REVISION": self.sha,
            "CANDIDATE_EVENT_SHA": self.sha,
        }

    def git(self, *args: str) -> str:
        return subprocess.check_output(["git", "-C", str(self.root), *args], text=True).strip()

    def test_validation_needs_no_tag_and_does_not_fetch_or_create_one(self) -> None:
        with patch.object(policy, "tag_revision", side_effect=AssertionError("must not fetch a tag")):
            record = policy.prepare(self.root, self.env)
        self.assertFalse(record["publish"])
        self.assertEqual(record["mode"], "validate_only")
        self.assertEqual(record["revision"], self.sha)
        self.assertEqual(self.git("tag", "--list"), "")

    def test_manual_runs_reject_empty_short_branch_and_injected_sha(self) -> None:
        for value in ("", "main", self.sha[:8], "refs/tags/" + self.tag, "$(touch bad)"):
            with self.subTest(value=value), self.assertRaises(ValueError):
                policy.prepare(self.root, {**self.env, "CANDIDATE_SHA": value})

    def test_checkout_must_match_explicit_sha(self) -> None:
        with self.assertRaisesRegex(ValueError, "expected candidate SHA"):
            policy.prepare(self.root, {**self.env, "CANDIDATE_SHA": "0" * 40})

    def test_package_label_and_tag_input_validation(self) -> None:
        for tag in ("v0.1.0-internal.11", "main", "../v0.1", "v0.1\noutput=true", "v0.1;bad"):
            with self.subTest(tag=tag), self.assertRaises(ValueError):
                policy.prepare(self.root, {**self.env, "RELEASE_TAG": tag})

    def test_validation_ignores_older_tag_but_publication_rejects_it(self) -> None:
        self.git("tag", self.tag)
        (self.root / "change").write_text("next synthetic revision\n")
        self.git("add", ".")
        self.git("commit", "-qm", "synthetic later candidate")
        later = self.git("rev-parse", "HEAD")
        env = {**self.env, "CANDIDATE_SHA": later}
        self.assertEqual(policy.prepare(self.root, env)["revision"], later)
        with self.assertRaisesRegex(ValueError, "approved candidate SHA"):
            policy.prepare(self.root, {**env, "PUBLISH_REQUESTED": "true"})
        self.assertEqual(self.git("rev-parse", self.tag), self.sha)

    def test_explicit_publication_accepts_matching_annotated_tag(self) -> None:
        self.git("tag", "-am", "synthetic tag", self.tag)
        record = policy.prepare(self.root, {**self.env, "PUBLISH_REQUESTED": "true"})
        self.assertTrue(record["publish"])
        self.assertEqual(record["mode"], "publish")

    def test_internal_profile_does_not_depend_on_publication_mode(self) -> None:
        self.git("tag", self.tag)
        for event, action, publish in (("workflow_dispatch", "", "false"),
                                       ("workflow_dispatch", "", "true"),
                                       ("release", "published", "false")):
            with self.subTest(event=event, publish=publish):
                record = policy.prepare(self.root, {
                    **self.env, "CANDIDATE_EVENT": event,
                    "CANDIDATE_ACTION": action, "PUBLISH_REQUESTED": publish,
                })
                self.assertEqual(record["native_profile"], "package-opt2")
                self.assertEqual(record["native_target_subdir"], "package-opt2")

    def test_candidate_rejects_missing_or_changed_package_profile(self) -> None:
        path = self.root / "Cargo.toml"
        original = path.read_text()
        for before, after in (
            ('opt-level = 2', 'opt-level = 1'), ('opt-level = 2', 'opt-level = 3'),
            ('lto = "off"', 'lto = false'),
            ('inherits = "dev"', 'inherits = "release"'),
            ('debug-assertions = true', 'debug-assertions = false'),
            ('overflow-checks = true', 'overflow-checks = false'),
            ('panic = "unwind"', 'panic = "abort"'),
            ('codegen-units = 256', 'codegen-units = 1'),
            ('[profile.package-opt2]', '[profile.other]'),
        ):
            with self.subTest(setting=before):
                path.write_text(original.replace(before, after))
                with self.assertRaisesRegex(ValueError, "package recipe"):
                    policy.validate_checkout(self.root, self.tag, self.sha)

    def test_publication_requires_an_existing_tag(self) -> None:
        with self.assertRaises(subprocess.CalledProcessError):
            policy.prepare(self.root, {**self.env, "PUBLISH_REQUESTED": "true"})

    def test_only_explicit_publication_events_are_allowed(self) -> None:
        self.assertFalse(policy.publication_allowed("workflow_dispatch", "", "false"))
        self.assertTrue(policy.publication_allowed("workflow_dispatch", "", "true"))
        self.assertFalse(policy.publication_allowed("push", "", "false"))
        self.assertTrue(policy.publication_allowed("release", "published", "false"))
        for event, action, requested in (
            ("push", "", "true"), ("release", "created", "false"),
            ("pull_request", "", "false"), ("workflow_dispatch", "", "yes"),
        ):
            with self.subTest(event=event, action=action), self.assertRaises(ValueError):
                policy.publication_allowed(event, action, requested)

    def test_tag_push_is_validation_only_even_on_a_tag_ref(self) -> None:
        record = policy.prepare(self.root, {
            **self.env, "CANDIDATE_EVENT": "push", "CANDIDATE_REF": f"refs/tags/{self.tag}",
        })
        self.assertFalse(record["publish"])
        with self.assertRaises(ValueError):
            policy.prepare(self.root, {**self.env, "CANDIDATE_EVENT": "push", "CANDIDATE_REF": "refs/heads/main"})

    def test_release_event_is_bound_to_its_original_sha(self) -> None:
        with self.assertRaisesRegex(ValueError, "expected candidate SHA"):
            policy.prepare(self.root, {
                **self.env, "CANDIDATE_EVENT": "release", "CANDIDATE_ACTION": "published",
                "CANDIDATE_EVENT_SHA": "0" * 40,
            })

    def test_dirty_metadata_and_mismatched_lock_fail(self) -> None:
        record = policy.prepare(self.root, self.env)
        with self.assertRaisesRegex(ValueError, "Cargo.lock"):
            policy.validate_checkout(self.root, self.tag, self.sha, "0" * 64)
        (self.root / "Cargo.lock").write_text("# changed\nversion = 4\n")
        with self.assertRaisesRegex(ValueError, "uncommitted"):
            policy.prepare(self.root, self.env)
        with self.assertRaisesRegex(ValueError, "Cargo.lock"):
            policy.validate_checkout(self.root, self.tag, self.sha, record["cargo_lock_sha256"])

    def checkout_policy_fixture(self, attributes: bytes) -> dict:
        self.git("config", "core.autocrlf", "false")
        (self.root / "Cargo.lock").write_bytes(b"# Synthetic lockfile\nversion = 4\n")
        (self.root / ".gitattributes").write_bytes(attributes)
        self.git("add", "Cargo.lock", ".gitattributes")
        self.git("commit", "-qm", "synthetic checkout policy")
        self.sha = self.git("rev-parse", "HEAD")
        return policy.prepare(self.root, {**self.env, "CANDIDATE_SHA": self.sha})

    def test_repo_checkout_policy_preserves_candidate_lockfile_on_both_modes(self) -> None:
        attributes = (Path(__file__).resolve().parents[1] / ".gitattributes").read_bytes()
        candidate = self.checkout_policy_fixture(attributes)
        for mode in checkouts.MODES:
            with self.subTest(mode=mode[0]):
                checkout = self.root / f"checkout-{mode[0]}"
                checkouts.prepare_checkout(self.root, checkout, mode, revision=self.sha)
                record = policy.validate_checkout(
                    checkout, self.tag, self.sha, candidate["cargo_lock_sha256"]
                )
                self.assertEqual(record["cargo_lock_sha256"], candidate["cargo_lock_sha256"])
                with (checkout / "Cargo.lock").open("ab") as stream:
                    stream.write(b"# changed after checkout\n")
                with self.assertRaisesRegex(ValueError, "Cargo.lock"):
                    policy.validate_checkout(checkout, self.tag, self.sha, candidate["cargo_lock_sha256"])

    def test_unprotected_crlf_lockfile_is_not_silently_normalized(self) -> None:
        candidate = self.checkout_policy_fixture(b"# Deliberately missing LF rule\n")
        checkout = self.root / "checkout-crlf"
        checkouts.prepare_checkout(self.root, checkout, checkouts.MODES[1], revision=self.sha)
        self.assertIn(b"\r\n", (checkout / "Cargo.lock").read_bytes())
        with self.assertRaisesRegex(ValueError, "Cargo.lock no longer matches"):
            policy.validate_checkout(checkout, self.tag, self.sha, candidate["cargo_lock_sha256"])

    def test_workflow_cli_writes_receipt_and_typed_job_outputs(self) -> None:
        script = Path(policy.__file__).resolve()
        output = self.root / "receipt.json"
        job_outputs = self.root / "job-outputs.txt"
        env = {**os.environ, **self.env, "GITHUB_OUTPUT": str(job_outputs)}
        subprocess.run(
            [sys.executable, str(script), "prepare", "--root", str(self.root), "--output", str(output)],
            env=env, check=True, capture_output=True, text=True,
        )
        record = json.loads(output.read_text())
        values = dict(line.split("=", 1) for line in job_outputs.read_text().splitlines())
        self.assertEqual(values["publish"], "false")
        self.assertEqual(values["revision"], self.sha)
        self.assertEqual(values["mode"], "validate_only")
        self.assertEqual(values["native_profile"], "package-opt2")
        self.assertEqual(values["native_target_subdir"], "package-opt2")
        self.assertEqual(record["native_profile"], values["native_profile"])
        verify_env = {
            **env, "EXPECTED_REVISION": self.sha, "EXPECTED_LOCK_SHA256": record["cargo_lock_sha256"],
            "CANDIDATE_MODE": "validate_only",
        }
        subprocess.run(
            [sys.executable, str(script), "verify", "--root", str(self.root)],
            env=verify_env, check=True, capture_output=True, text=True,
        )
        failed = subprocess.run(
            [sys.executable, str(script), "verify", "--root", str(self.root)],
            env={**verify_env, "EXPECTED_LOCK_SHA256": ""}, capture_output=True, text=True,
        )
        self.assertNotEqual(failed.returncode, 0)
        self.assertIn("lockfile SHA-256 is required", failed.stderr)

    def test_failed_prepare_does_not_write_receipt_or_job_outputs(self) -> None:
        output = self.root / "receipt.json"
        job_outputs = self.root / "job-outputs.txt"
        result = subprocess.run(
            [sys.executable, str(Path(policy.__file__).resolve()), "prepare", "--root", str(self.root), "--output", str(output)],
            env={**os.environ, **self.env, "CANDIDATE_SHA": "main", "GITHUB_OUTPUT": str(job_outputs)},
            capture_output=True, text=True,
        )
        self.assertNotEqual(result.returncode, 0)
        self.assertFalse(output.exists())
        self.assertFalse(job_outputs.exists())

    def installers(self) -> tuple[Path, dict, list[Path]]:
        candidate = policy.prepare(self.root, self.env)
        folder = self.root / "artifacts"
        folder.mkdir()
        receipts = []
        for platform, extension in (("linux", "tar.gz"), ("macos", "dmg"), ("windows", "zip")):
            name = f"gentle-{self.tag}-{platform}-x64"
            suffix = f'-{candidate["native_profile"]}'
            artifact = folder / f"{name}{suffix}.{extension}"
            artifact.write_bytes(b"synthetic installer, not executable")
            receipt = {
                **{k: candidate[k] for k in ("tag", "revision", "cargo_lock_sha256", "workflow_revision", "mode")},
                "schema": "gentle.release_build.v1", "platform": platform, "arch": "x64",
                "features": [], "default_features": True, "profile": candidate["native_profile"],
                "incremental": False, "debug": 0,
                "opt_level": 2, "lto": "off", "codegen_units": 256,
                "debug_assertions": True, "overflow_checks": True,
                "panic": "unwind", "strip": "none",
                "binaries": ["gentle", "gentle_cli", "gentle_mcp",
                             "gentle_examples_docs", "gentle_publication_report"],
                "binary_identities": {name: {
                    "version": f"GENtle {self.tag[1:]}\nSource revision {self.tag[1:]}+git.{self.sha}",
                    "sha256": hashlib.sha256(f"synthetic {platform} {name}".encode()).hexdigest(),
                } for name in policy.BINARIES},
                "rustc": "synthetic rustc", "cargo": "synthetic cargo",
                "artifact_sha256": hashlib.sha256(artifact.read_bytes()).hexdigest(),
            }
            path = folder / f"{name}.build.json"
            path.write_text(json.dumps(receipt))
            receipts.append(path)
        return folder, candidate, receipts

    def test_three_platform_collection_preserves_validation_only_state(self) -> None:
        folder, candidate, _ = self.installers()
        result = policy.collect_installers(folder, candidate)
        self.assertEqual(result["revision"], self.sha)
        self.assertEqual(result["mode"], "validate_only")
        self.assertEqual(result["profile"], "package-opt2")
        self.assertEqual(result["opt_level"], 2)
        self.assertEqual(result["lto"], "off")
        self.assertEqual(len(result["artifacts"]), 3)
        self.assertTrue(all(row["bytes"] > 0 for row in result["artifacts"]))
        self.assertEqual(set(result["binary_identities"]), {"macos", "windows", "linux"})
        for platform, identities in result["binary_identities"].items():
            policy.validate_binary_identities(identities, candidate["tag"], candidate["revision"])
            self.assertEqual(identities["gentle_cli"]["sha256"],
                             hashlib.sha256(f"synthetic {platform} gentle_cli".encode()).hexdigest())

    def test_collection_rejects_missing_stale_or_malformed_native_identities(self) -> None:
        folder, candidate, paths = self.installers()
        original = json.loads(paths[0].read_text())
        variants = [None, {}, [], {**original["binary_identities"], "gentle_js": {}}]
        for name in policy.BINARIES:
            missing = copy.deepcopy(original["binary_identities"])
            del missing[name]
            variants.append(missing)
            for field, value in (("version", "unversioned"), ("version", None),
                                 ("version", original["binary_identities"][name]["version"].replace(self.sha, "0" * 40)),
                                 ("sha256", "bad"), ("sha256", True)):
                changed = copy.deepcopy(original["binary_identities"])
                changed[name][field] = value
                variants.append(changed)
        for identities in variants:
            paths[0].write_text(json.dumps({**original, "binary_identities": identities}))
            with self.subTest(identities=identities), self.assertRaises(ValueError):
                policy.collect_installers(folder, candidate)
        missing = copy.deepcopy(original)
        del missing["binary_identities"]
        paths[0].write_text(json.dumps(missing))
        with self.assertRaises(ValueError):
            policy.collect_installers(folder, candidate)

    def test_final_version_label_cannot_bypass_opt2_packaging_policy(self) -> None:
        self.write_manifest("0.1.0")
        self.git("add", "Cargo.toml")
        self.git("commit", "-qm", "synthetic final release")
        self.sha = self.git("rev-parse", "HEAD")
        self.tag = "v0.1.0"
        self.env.update(CANDIDATE_SHA=self.sha, CANDIDATE_EVENT_SHA=self.sha,
                        RELEASE_TAG=self.tag, WORKFLOW_REVISION=self.sha)
        folder, candidate, paths = self.installers()
        self.assertEqual(candidate["native_profile"], "package-opt2")
        result = policy.collect_installers(folder, candidate)
        self.assertEqual(result["profile"], "package-opt2")
        self.assertTrue(all("-package-opt2." in item["name"] for item in result["artifacts"]))
        for path in paths:
            receipt = json.loads(path.read_text())
            receipt["profile"] = "release"
            path.write_text(json.dumps(receipt))
        with self.assertRaisesRegex(ValueError, "profile"):
            policy.collect_installers(folder, candidate)

    def test_internal_collection_rejects_mixed_and_consistently_wrong_profiles(self) -> None:
        folder, candidate, paths = self.installers()
        for path in paths:
            receipt = json.loads(path.read_text())
            receipt["profile"] = "release"
            path.write_text(json.dumps(receipt))
            with self.assertRaisesRegex(ValueError, "profile"):
                policy.collect_installers(folder, candidate)
        for key, value in (("native_profile", "release"), ("native_target_subdir", "release")):
            with self.subTest(key=key), self.assertRaisesRegex(ValueError, key):
                policy.collect_installers(folder, {**candidate, key: value})

    def test_collection_rejects_a_consistent_opt1_baseline(self) -> None:
        folder, candidate, paths = self.installers()
        for path in paths:
            receipt = json.loads(path.read_text())
            receipt.update(profile="package-opt1", opt_level=1)
            path.write_text(json.dumps(receipt))
        for path in list(folder.glob("*.tar.gz")) + list(folder.glob("*.dmg")) + list(folder.glob("*.zip")):
            path.rename(path.with_name(path.name.replace("-package-opt2.", "-package-opt1.")))
        with self.assertRaisesRegex(ValueError, "profile"):
            policy.collect_installers(folder, candidate)

    def test_internal_archive_name_exposes_package_profile(self) -> None:
        folder, candidate, _ = self.installers()
        path = next(folder.glob("*.zip"))
        self.assertTrue(path.name.endswith("-package-opt2.zip"))
        path.rename(path.with_name(path.name.replace("-package-opt2.zip", ".zip")))
        with self.assertRaisesRegex(ValueError, "named"):
            policy.collect_installers(folder, candidate)

    def test_standalone_collector_uses_the_desktop_binary_contract(self) -> None:
        folder, candidate, _ = self.installers()
        output = self.root / "release-attributes.json"
        subprocess.run(
            [sys.executable, str(Path(policy.__file__).resolve()), "collect",
             "--root", str(self.root), "--artifacts", str(folder), "--output", str(output)],
            env={**os.environ, **self.env, "EXPECTED_REVISION": self.sha,
                 "EXPECTED_LOCK_SHA256": candidate["cargo_lock_sha256"],
                 "CANDIDATE_MODE": "validate_only"},
            check=True, capture_output=True, text=True,
        )
        self.assertEqual(json.loads(output.read_text())["revision"], self.sha)

    def test_consistently_wrong_revision_still_fails_against_candidate(self) -> None:
        folder, candidate, paths = self.installers()
        for path in paths:
            receipt = json.loads(path.read_text())
            receipt["revision"] = "0" * 40
            path.write_text(json.dumps(receipt))
        with self.assertRaisesRegex(ValueError, "revision"):
            policy.collect_installers(folder, candidate)

    def test_incompatible_or_missing_receipts_fail_closed(self) -> None:
        folder, candidate, paths = self.installers()
        original = json.loads(paths[0].read_text())
        for key, value in (
            ("schema", "unknown"), ("tag", "v0.1.0-internal.11"), ("revision", "0" * 40),
            ("cargo_lock_sha256", "0" * 64), ("workflow_revision", "0" * 40),
            ("mode", "publish"), ("profile", "release-fast"), ("features", ["script-interfaces"]),
            ("incremental", True), ("incremental", None), ("debug", 1), ("debug", None),
            ("opt_level", 0), ("opt_level", 1), ("opt_level", 3),
            ("opt_level", True), ("lto", "thin"),
            ("codegen_units", 16), ("debug_assertions", False), ("debug_assertions", 1),
            ("overflow_checks", False), ("panic", "abort"), ("strip", "symbols"),
            ("default_features", False), ("default_features", None),
            ("binaries", None), ("binaries", original["binaries"][:-1]),
            ("binaries", [*original["binaries"], "gentle_js", "gentle_lua"]),
            ("rustc", ""), ("cargo", ""),
        ):
            changed = copy.deepcopy(original)
            changed[key] = value
            paths[0].write_text(json.dumps(changed))
            with self.subTest(field=key), self.assertRaises(ValueError):
                policy.collect_installers(folder, candidate)
        for key in ("features", "default_features", "binaries", *policy.PACKAGE_BUILD_RECIPE):
            changed = copy.deepcopy(original)
            del changed[key]
            paths[0].write_text(json.dumps(changed))
            with self.subTest(missing=key), self.assertRaises(ValueError):
                policy.collect_installers(folder, candidate)
        paths[0].unlink()
        with self.assertRaisesRegex(ValueError, "exactly Linux"):
            policy.collect_installers(folder, candidate)

    def test_modified_or_empty_installer_fails(self) -> None:
        folder, candidate, _ = self.installers()
        path = next(folder.glob("*.zip"))
        path.write_bytes(b"changed")
        with self.assertRaisesRegex(ValueError, "digest"):
            policy.collect_installers(folder, candidate)
        path.write_bytes(b"")
        with self.assertRaisesRegex(ValueError, "non-empty"):
            policy.collect_installers(folder, candidate)

    def test_duplicate_platform_or_misnamed_archive_fails(self) -> None:
        folder, candidate, paths = self.installers()
        original = json.loads(paths[0].read_text())
        paths[0].write_text(json.dumps({**original, "platform": "macos"}))
        with self.assertRaisesRegex(ValueError, "exactly Linux"):
            policy.collect_installers(folder, candidate)
        paths[0].write_text(json.dumps(original))
        next(folder.glob("*.zip")).rename(folder / "unrelated.zip")
        with self.assertRaisesRegex(ValueError, "non-empty candidate artifact"):
            policy.collect_installers(folder, candidate)


class ReleaseRecoveryTests(unittest.TestCase):
    TAG = "v0.1.0-internal.13"
    REVISION = "4" * 40
    LOCK = "8" * 64
    WORKFLOW = "a" * 40
    FINALIZER = "b" * 40

    def fixture(self, directory: str):
        root = Path(__file__).resolve().parents[1]
        artifact = Path(directory) / f"gentle-{self.TAG}-linux-x64-package-opt2.tar.gz"
        artifact.write_bytes(b"recovered-package")
        identities = {
            name: {
                "version": (f"GENtle {self.TAG[1:]}\n"
                            f"Source revision {self.TAG[1:]}+git.{self.REVISION}"),
                "sha256": hashlib.sha256(name.encode()).hexdigest(),
            }
            for name in recovery_policy.BINARIES
        }
        candidate = {
            "schema": "gentle.release_candidate.v1", "tag": self.TAG,
            "revision": self.REVISION, "cargo_lock_sha256": self.LOCK,
            "workflow_revision": self.WORKFLOW, "mode": "validate_only",
            "publish": False, "native_profile": "package-opt2",
            "native_target_subdir": "package-opt2",
        }
        local = {
            "schema": "gentle.local_isolated_build_recovery.v1", "tag": self.TAG,
            "revision": self.REVISION, "cargo_lock_sha256": self.LOCK,
            "profile": "package-opt2", "jobs": 1, "cargo_exit_status": 0,
            "recovery_method": "read-only extraction; Cargo was not rerun",
            "artifact": artifact.name, "artifact_bytes": artifact.stat().st_size,
            "artifact_sha256": recovery_policy.digest(artifact),
            "binary_sha256": {name: value["sha256"] for name, value in identities.items()},
        }
        smoke = {
            "schema": "gentle.native_package_smoke.v1", "tag": self.TAG,
            "revision": self.REVISION, "platform": "linux",
            "binary_identities": identities,
        }
        build_log = (f"revision={self.REVISION} platform=Linux profile=package-opt2 "
                     "incremental=0 dev_debug=0\n"
                     "rustc 1.100.0 (synthetic)\ncargo 1.100.0 (synthetic)\n"
                     "network_interface=lo\n")
        driver = ("Finished `package-opt2` profile [optimized] target(s)\n"
                  "Exit status: 0\ncommand_returncode=0\n"
                  ".tar.gz.partial: Cannot open: Permission denied\n")
        return root, artifact, candidate, local, smoke, build_log, driver

    def test_recovered_linux_receipts_bind_original_and_finalizer_runs(self) -> None:
        with TemporaryDirectory() as directory:
            values = self.fixture(directory)
            build, recovered = recovery_policy.recovered_linux_receipts(
                values[0], values[1], values[3], values[4], values[2],
                values[5], values[6], "45628857779", "c" * 64, self.FINALIZER,
            )
        self.assertEqual(build["schema"], "gentle.release_build.v1")
        self.assertEqual(build["workflow_revision"], self.WORKFLOW)
        self.assertEqual(build["mode"], "validate_only")
        self.assertEqual(recovered["schema"], "gentle.release_recovery.v1")
        self.assertEqual(recovered["source_run_id"], "45628857779")
        self.assertEqual(recovered["source_workflow_revision"], self.WORKFLOW)
        self.assertEqual(recovered["finalizer_workflow_revision"], self.FINALIZER)
        self.assertFalse(recovered["cargo_rerun"])

    def test_recovery_rejects_changed_identity_or_incomplete_evidence(self) -> None:
        with TemporaryDirectory() as directory:
            values = self.fixture(directory)
            for index, key, value in (
                (3, "cargo_exit_status", 1),
                (3, "artifact_sha256", "0" * 64),
                (4, "platform", "windows"),
            ):
                changed = copy.deepcopy(values[index])
                changed[key] = value
                args = list(values)
                args[index] = changed
                with self.subTest(key=key), self.assertRaises(ValueError):
                    recovery_policy.recovered_linux_receipts(
                        args[0], args[1], args[3], args[4], args[2], args[5], args[6],
                        "45628857779", "c" * 64, self.FINALIZER,
                    )
            with self.assertRaisesRegex(ValueError, "Permission"):
                recovery_policy.recovered_linux_receipts(
                    values[0], values[1], values[3], values[4], values[2],
                    values[5], values[6].replace("Permission denied", "success"),
                    "45628857779", "c" * 64, self.FINALIZER,
                )

    def test_source_candidate_requires_validation_only_exact_identity(self) -> None:
        with TemporaryDirectory() as directory:
            candidate = self.fixture(directory)[2]
            self.assertIs(recovery_policy.source_candidate(
                candidate, self.TAG, self.REVISION), candidate)
            for key, value in (("tag", "v0.1.0-internal.12"),
                               ("revision", "0" * 40), ("mode", "publish"),
                               ("publish", True), ("native_profile", "dev")):
                changed = copy.deepcopy(candidate)
                changed[key] = value
                with self.subTest(key=key), self.assertRaises(ValueError):
                    recovery_policy.source_candidate(changed, self.TAG, self.REVISION)


class WorkflowWiringTests(unittest.TestCase):
    def test_retained_tutorial_reports_preserve_historical_provenance_and_hashes(self) -> None:
        root = Path(__file__).resolve().parents[1]
        generated = root / "docs/tutorial/generated"
        ledger = json.loads((generated / "report.json").read_bytes())
        for path in HISTORICAL_PANEL_REPORTS:
            with self.subTest(path=path):
                payload = (generated / path).read_bytes()
                self.assertIsNotNone(validate_historical_panel_provenance(json.loads(payload)))
                self.assertEqual(hashlib.sha256(payload).hexdigest(), ledger["file_checksums"][path],
                                 f"{path}: historical bytes and recorded hash must match; preserve its LF rule")

    def test_historical_panel_provenance_is_not_a_current_version_gate(self) -> None:
        # Hand-crafted minimal panel for provenance validation, not biological
        # acceptance. The real result comparison is exercised in Rust replay.
        report = {
            "schema": "gentle.transcript_assay_panel.v2",
            "selected_assays": [{"primer_pair_summary": {
                "schema": "gentle.primer_pair_summary.v2",
                "provenance": {"gentle_version": "0.1.0-internal.11"},
                "selection_audit_generator_revision": "0.1.0-internal.11",
            }}],
            "short_sybr_junction_assays": [],
        }
        for version in ("0.1.0-internal.10", "0.1.0-internal.11", "0.1.0-internal.12"):
            for revision in (version, version + "+git." + "a" * 40):
                changed = copy.deepcopy(report)
                summary = changed["selected_assays"][0]["primer_pair_summary"]
                summary["provenance"]["gentle_version"] = version
                summary["selection_audit_generator_revision"] = revision
                self.assertEqual(validate_historical_panel_provenance(changed), (version, revision))
        for field in ("gentle_version", "selection_audit_generator_revision"):
            for bad in (None, "", "not-a-version", 12, "0.1.0-internal.12"):
                changed = copy.deepcopy(report)
                summary = changed["selected_assays"][0]["primer_pair_summary"]
                target = summary["provenance"] if field == "gentle_version" else summary
                target[field] = bad
                with self.subTest(field=field, value=bad), self.assertRaises(ValueError):
                    validate_historical_panel_provenance(changed)
        missing = copy.deepcopy(report)
        del missing["selected_assays"][0]["primer_pair_summary"]["provenance"]["gentle_version"]
        with self.assertRaises(ValueError):
            validate_historical_panel_provenance(missing)
        wrong_schema = copy.deepcopy(report)
        wrong_schema["schema"] = "gentle.transcript_assay_panel.v3"
        with self.assertRaises(ValueError):
            validate_historical_panel_provenance(wrong_schema)
        mixed = copy.deepcopy(report)
        mixed["short_sybr_junction_assays"] = copy.deepcopy(report["selected_assays"])
        mixed["short_sybr_junction_assays"][0]["primer_pair_summary"]["selection_audit_generator_revision"] += "+git." + "b" * 40
        with self.assertRaises(ValueError):
            validate_historical_panel_provenance(mixed)

    def test_routine_ci_requires_both_desktop_platforms_without_linux_rust_jobs(self) -> None:
        root = Path(__file__).resolve().parents[1]
        text = (root / ".github/workflows/ci.yml").read_text()
        job_parts = re.split(r"\n  ([a-z][a-z0-9-]*):\n", text.split("\njobs:\n", 1)[1])
        jobs = dict(zip(job_parts[1::2], job_parts[2::2]))
        for platform in ("macos", "windows"):
            header = jobs[platform].split("    steps:\n", 1)[0]
            self.assertIn(f"runs-on: {platform}-latest", header)
            self.assertNotRegex(header, r"(?m)^    (needs|if|continue-on-error):")
        for removed in ("select-platform", "linux", "headless-linux"):
            self.assertNotIn(removed, jobs)
        self.assertNotIn("linux_release_ci.sh", text)
        self.assertNotIn("\n      platform:\n", text.split("\njobs:", 1)[0])
        for name, job in jobs.items():
            if "runs-on: ubuntu-24.04" not in job:
                continue
            if name in ("release-policy", "ci-summary"):
                self.assertNotRegex(job, r"(?m)^\s*(?:run:\s*)?cargo\s+(?:build|check|test|run)\b")
            else:
                self.assertIn("if: github.event_name == 'workflow_dispatch' && inputs.audit_followups", job)

    def test_glen_linux_release_keeps_headless_and_full_checks(self) -> None:
        root = Path(__file__).resolve().parents[1]
        script = (root / "scripts/linux_release_ci.sh").read_text()
        for command in (
            "cargo check --locked --no-default-features --bin gentle_cli --bin gentle_mcp",
            "cargo tree --locked --no-default-features --edges normal --prefix none",
            "cargo check --locked --no-default-features --tests",
            "cargo test --locked --no-default-features --test capability_registry_parity -- --test-threads=1",
            "cargo check --locked --all-features",
            "cargo test --locked --workspace",
            "cargo run --locked --bin gentle_examples_docs -- parity-matrix-check",
        ):
            self.assertRegex(script, rf"(?m)^{re.escape(command)}(?: > [^\n]+)?$")
        self.assertIn('if [[ "$head" != "$candidate" ]]', script)
        self.assertIn("git status --porcelain --untracked-files=all --ignored=matching", script)
        self.assertEqual(script.count("\nrequire_clean_candidate\n"), 2)

    @unittest.skipUnless(os.name != "nt", "Executes a Unix Bash recipe with stub tools")
    def test_linux_release_checks_fail_closed_without_running_cargo(self) -> None:
        root = Path(__file__).resolve().parents[1]
        script = (root / "scripts/linux_release_ci.sh").read_text()
        stub = r'''
uname() { printf '%s\n' Linux; }
sha256sum() { printf '%s\n' 'synthetic lock hash'; }
rustc() { printf '%s\n' 'synthetic Rust version'; }
python3() {
  if [[ "$1" == "-c" ]]; then command python3 "$@"; else printf '%s\n' 'synthetic Python check'; fi
}
cargo() {
  printf '%s\n' "$*" >>"$STUB_CALLS"
  [[ "$CARGO_TARGET_DIR" == "$CARGO_BUILD_BUILD_DIR" && "$PYTHONDONTWRITEBYTECODE" == 1 ]] || return 96
  case "$TMPDIR" in "$PWD"|"$PWD"/*) return 98 ;; esac
  case "$1" in
    tree) printf '%s\n' "$STUB_TREE" ;;
    test)
      if [[ "$*" == "test --locked --workspace" ]]; then
        if [[ "$STUB_SCENARIO" == "source drift" ]]; then
          printf '%s\n' changed > candidate.txt
        elif [[ "$STUB_SCENARIO" == "untracked drift" ]]; then
          printf '%s\n' generated > after-build.txt
        fi
        return "$STUB_WORKSPACE_EXIT"
      fi
      ;;
    run)
      case " $* " in
        *" workflow "*)
          [[ "$6" == "--state" && "$7" == "$TMPDIR/workflow_state.json" ]] || return 97
          printf '%s\n' 'synthetic workflow state' > "$7"
          ;;
        *" render-svg "*) printf '%s' synthetic > "${!#}" ;;
      esac
      ;;
  esac
  return 0
}
'''
        cases = (
            ("clean", 0, True, True),
            ("wrong SHA", 2, False, False),
            ("modified lock", 2, False, False),
            ("untracked config", 2, False, False),
            ("ignored config", 2, False, False),
            ("relative target", 2, False, False),
            ("internal target", 2, False, False),
            ("symlink target", 2, False, False),
            ("internal temp", 2, False, False),
            ("desktop leak", 1, True, False),
            ("workspace failure", 17, True, True),
            ("source drift", 2, True, True),
            ("untracked drift", 2, True, True),
        )
        for scenario, expected, cargo_expected, workspace_expected in cases:
            with self.subTest(scenario=scenario), TemporaryDirectory() as directory:
                work = Path(directory)
                checkout = work / "checkout"
                checkout.mkdir()
                calls = work / "cargo calls"
                temp = work / "scratch temp"
                temp.mkdir()
                git = ["git", "-C", str(checkout), "-c", "user.name=Test Fixture",
                       "-c", "user.email=fixture@example.invalid", "-c", "core.hooksPath=/dev/null",
                       "-c", "commit.gpgsign=false"]
                subprocess.run([*git, "init", "-q"], check=True, capture_output=True)
                (checkout / "candidate.txt").write_text("original\n")
                (checkout / "Cargo.lock").write_text("synthetic\n")
                subprocess.run([*git, "add", "candidate.txt", "Cargo.lock"], check=True)
                subprocess.run([*git, "commit", "-qm", "Synthetic candidate"], check=True)
                sha = subprocess.check_output([*git, "rev-parse", "HEAD"], text=True).strip()
                env = {**os.environ, "STUB_SCENARIO": scenario,
                       "STUB_TREE": "gentle-protocol v0.1.0", "STUB_WORKSPACE_EXIT": "0",
                       "STUB_CALLS": str(calls), "TMPDIR": str(temp),
                       "CARGO_TARGET_DIR": str(work / "a target")}
                if scenario == "wrong SHA":
                    sha = "0" * 40
                elif scenario == "modified lock":
                    (checkout / "Cargo.lock").write_text("changed\n")
                elif scenario in ("untracked config", "ignored config"):
                    if scenario == "ignored config":
                        exclude = checkout / ".git/info/exclude"
                        exclude.parent.mkdir(parents=True, exist_ok=True)
                        exclude.write_text(".cargo/\n")
                    (checkout / ".cargo").mkdir()
                    (checkout / ".cargo/config.toml").write_text('[build]\nrustflags = ["--cfg", "test"]\n')
                elif scenario == "relative target":
                    env["CARGO_TARGET_DIR"] = "relative"
                elif scenario == "internal target":
                    env["CARGO_TARGET_DIR"] = str(checkout / "target")
                elif scenario == "symlink target":
                    (work / "alias").symlink_to(checkout, target_is_directory=True)
                    env["CARGO_TARGET_DIR"] = str(work / "alias" / "target")
                elif scenario == "internal temp":
                    (checkout / "temp").mkdir()
                    env["TMPDIR"] = str(checkout / "temp")
                elif scenario == "desktop leak":
                    env["STUB_TREE"] = "egui v0.37.0"
                elif scenario == "workspace failure":
                    env["STUB_WORKSPACE_EXIT"] = "17"
                result = subprocess.run(
                    ["bash", "-c", stub + script, "linux-release-ci", sha],
                    cwd=checkout, env=env,
                    # Several real Git/Python processes run even with Cargo stubbed.
                    # This is a hang guard, not a release-performance assertion.
                    capture_output=True, text=True, timeout=60,
                )
                self.assertEqual(result.returncode, expected, result.stdout + result.stderr)
                self.assertEqual("Linux release validation passed:" in result.stdout, expected == 0)
                invoked = calls.read_text().splitlines() if calls.exists() else []
                self.assertEqual(bool(invoked), cargo_expected)
                self.assertEqual("test --locked --workspace" in invoked, workspace_expected)

    def test_native_full_suites_keep_default_feature_parity_coverage(self) -> None:
        root = Path(__file__).resolve().parents[1]
        text = (root / ".github/workflows/ci.yml").read_text()
        for platform, command in (
            ("macos", "cargo test -q --locked --workspace"),
            ("windows", "cargo test -q --locked --workspace"),
        ):
            with self.subTest(platform=platform):
                following = text.split(f"\n  {platform}:\n", 1)[1]
                job = re.split(r"\n  [a-z][a-z0-9-]*:\n", following, maxsplit=1)[0]
                body = job.split("      - name: Full test suite\n", 1)[1].split(
                    "\n      - ", 1)[0]
                self.assertEqual(body.strip(), f"run: {command}")

    def test_native_jobs_run_manuscript_process_contracts_with_built_binaries(self) -> None:
        root = Path(__file__).resolve().parents[1]
        text = (root / ".github/workflows/ci.yml").read_text()
        for platform, suffix, build in (
            ("macos", "", "cargo build --locked --bin gentle_cli --bin gentle_mcp"),
            ("windows", ".exe", "cargo build --features script-interfaces --bins"),
        ):
            with self.subTest(platform=platform):
                following = text.split(f"\n  {platform}:\n", 1)[1]
                job = re.split(r"\n  [a-z][a-z0-9-]*:\n", following, maxsplit=1)[0]
                step = "      - name: Scientific CLI and MCP process contracts\n"
                body = job.split(step, 1)[1].split("\n      - ", 1)[0]
                for variable, binary in (("CLI", "gentle_cli"), ("MCP", "gentle_mcp")):
                    self.assertIn(f"GENTLE_CONTRACT_{variable}: ${{{{ github.workspace }}}}/target/debug/{binary}{suffix}", body)
                self.assertIn("-m unittest scripts.test_early_feature_review scripts.test_observed_transcript_contract scripts.test_taxonomy_codon_preparation -v", body)
                self.assertNotIn("continue-on-error:", body)
                self.assertNotIn("if:", body)
                self.assertLess(job.index(build), job.index(step))
                self.assertLess(job.index(step), job.index("- name: Full test suite"))

    def test_windows_checks_adapter_processes_before_long_test_suites(self) -> None:
        root = Path(__file__).resolve().parents[1]
        text = (root / ".github/workflows/ci.yml").read_text()
        windows = text.split("\n  windows:\n", 1)[1].split("\n  ci-summary:\n", 1)[0]
        step = "      - name: CLI and MCP process-boundary regressions\n"
        self.assertIn(step, windows)
        body = windows.split(step, 1)[1].split("\n      - name:", 1)[0]
        self.assertIn(
            "run: cargo test -q --locked --test adapter_error_contract "
            "--test reporter_construct_handoff_cli", body)
        self.assertNotIn("continue-on-error:", body)
        self.assertNotIn("if:", body)
        for later in ("Examples and tutorial schema/drift checks",
                      "Workflow example runtime tests", "Full test suite"):
            self.assertLess(windows.index(step), windows.index(f"- name: {later}\n"))

    def test_native_jobs_check_tutorial_discovery_before_long_runtime_suites(self) -> None:
        root = Path(__file__).resolve().parents[1]
        text = (root / ".github/workflows/ci.yml").read_text()
        step = "      - name: Agent tutorial discovery regressions\n"
        for platform in ("macos", "windows"):
            with self.subTest(platform=platform):
                following = text.split(f"\n  {platform}:\n", 1)[1]
                job = re.split(r"\n  [a-z][a-z0-9-]*:\n", following, maxsplit=1)[0]
                self.assertIn(step, job)
                body = job.split(step, 1)[1].split("\n      - name:", 1)[0]
                self.assertIn(
                    "run: cargo test -q --locked --lib -j1 app::tests::agent_gui_context_ -- --test-threads=1", body)
                self.assertNotIn("continue-on-error:", body)
                self.assertNotIn("if:", body)
                for later in ("Examples and tutorial schema/drift checks",
                              "Workflow example runtime tests", "Full test suite"):
                    self.assertLess(job.index(step), job.index(f"- name: {later}\n"))

    def test_native_jobs_run_primer_and_glossary_regressions_before_full_suite(self) -> None:
        root = Path(__file__).resolve().parents[1]
        text = (root / ".github/workflows/ci.yml").read_text()
        for platform in ("macos", "windows"):
            with self.subTest(platform=platform):
                following = text.split(f"\n  {platform}:\n", 1)[1]
                job = re.split(r"\n  [a-z][a-z0-9-]*:\n", following, maxsplit=1)[0]
                # The module filter includes the original path test and the
                # mixed genomic/cDNA import test; Windows skips only Unix fixtures.
                for name, test_filter in (
                    ("Primer multi-reference regressions", "engine::primer_specificity_multi::tests::"),
                    ("Glossary command regressions", "engine_shell::tests::glossary_"),
                ):
                    step = f"      - name: {name}\n"
                    body = job.split(step, 1)[1].split("\n      - name:", 1)[0]
                    self.assertIn(
                        f"run: 'cargo test -q --locked --lib -j1 {test_filter} -- --test-threads=1'", body)
                    self.assertNotIn("--exact", body)
                    self.assertNotIn("continue-on-error:", body)
                    self.assertNotIn("if:", body)
                    for later in ("Examples and tutorial schema/drift checks",
                                  "Workflow example runtime tests", "Full test suite"):
                        self.assertLess(job.index(step), job.index(f"- name: {later}\n"))

    def test_native_jobs_run_allele_fixtures_without_ambient_stack_override(self) -> None:
        root = Path(__file__).resolve().parents[1]
        text = (root / ".github/workflows/ci.yml").read_text()
        self.assertIn(
            "      - run: python3 -m unittest scripts.test_default_stack_test_runner -v\n",
            text,
        )
        step = "      - name: Allele and reporter fixtures without ambient stack override\n"
        for platform in ("macos", "windows"):
            with self.subTest(platform=platform):
                following = text.split(f"\n  {platform}:\n", 1)[1]
                job = re.split(r"\n  [a-z][a-z0-9-]*:\n", following, maxsplit=1)[0]
                body = job.split(step, 1)[1].split("\n      - name:", 1)[0]
                self.assertIn("shell: bash", body)
                self.assertIn("set -euo pipefail", body)
                interpreter = "python" if platform == "windows" else "python3"
                self.assertIn(
                    f'runner_config="$({interpreter} scripts/default_stack_test_runner.py --cargo-config)"',
                    body,
                )
                self.assertIn(
                    'cargo test --config "$runner_config" --locked --lib "$filter" -- --test-threads=1',
                    body,
                )
                self.assertLess(body.index("--cargo-config"), body.index("cargo test"))
                self.assertNotIn("unset RUST_MIN_STACK", body)
                for test_filter in ("dbsnp_", "materialize_variant_allele",
                                    "reporter_construct_handoff_", "variant_followup_allele_pair_",
                                    "test_support::heavy_stack_tests"):
                    self.assertIn(test_filter, body)
                self.assertNotIn("continue-on-error:", body)
                self.assertNotIn("if:", body)
                self.assertLess(job.index(step), job.index("- name: Full test suite\n"))

    def test_native_gui_audit_keeps_preflight_and_rollback_regressions(self) -> None:
        root = Path(__file__).resolve().parents[1]
        text = (root / ".github/workflows/ci.yml").read_text()
        following = text.split("\n  vkorc1-gui-audit:\n", 1)[1]
        job = re.split(r"\n  [a-z][a-z0-9-]*:\n", following, maxsplit=1)[0]
        self.assertIn("for filter in promoter_pair_ variant_followup_allele_pair_", job)
        self.assertIn("reporter_construct_handoff_", job)
        self.assertIn("promoter_action_rows_", job)
        self.assertIn(
            "cargo test --locked --no-default-features --features desktop-gui,gui-test-support", job)
        self.assertNotIn("continue-on-error:", job)

    def test_workflows_use_reviewed_node24_compatible_actions(self) -> None:
        # Upstream action.yml runtimes were checked on 2026-09-16. The two
        # composite actions use shell steps or Node 24 sub-actions already.
        reviewed_actions = {
            "actions/checkout@v5",
            "actions/setup-python@v6",
            "actions/cache@v5",
            "actions/upload-artifact@v6",
            "actions/download-artifact@v7",
            "actions/attest-build-provenance@v3",
            "docker/setup-buildx-action@v4",
            "docker/build-push-action@v7",
            "docker/login-action@v4",
            "docker/metadata-action@v6",
            "softprops/action-gh-release@v3",
            "dtolnay/rust-toolchain@stable",
        }
        root = Path(__file__).resolve().parents[1]
        for workflow in sorted((root / ".github/workflows").iterdir()):
            if workflow.suffix not in (".yml", ".yaml"):
                continue
            text = workflow.read_text()
            with self.subTest(workflow=workflow.name):
                self.assertNotRegex(
                    text,
                    r"(?m)^\s*(?:ACTIONS_ALLOW_USE_UNSECURE_NODE_VERSION|"
                    r"FORCE_JAVASCRIPT_ACTIONS_TO_NODE24):",
                )
                for reference in re.findall(r"(?m)^\s*(?:-\s+)?uses:\s+(\S+)", text):
                    reference = reference.strip("\"'")
                    if not reference.startswith("./"):
                        self.assertIn(reference, reviewed_actions,
                                      "Review upstream runs.using before changing action versions")

    def test_publication_jobs_are_explicit_and_default_permissions_are_read_only(self) -> None:
        root = Path(__file__).resolve().parents[1]
        for name, job in (("release.yml", "publish-release"), ("container.yml", "container-publish")):
            with self.subTest(workflow=name):
                text = (root / ".github/workflows" / name).read_text()
                before_jobs = text.split("\njobs:")[0]
                self.assertIn("permissions:\n  contents: read", before_jobs)
                # Input details are checked separately to catch a true default.
                self.assertNotIn("default: true", before_jobs)
                self.assertIn("        default: false", before_jobs)
                self.assertIn("      candidate_sha:", before_jobs)
                publication = text.split(f"\n  {job}:\n")[1]
                self.assertIn("needs.candidate.outputs.publish == 'true'", publication)
                self.assertIn("inputs.publish == true", publication)
                self.assertIn("github.event.action == 'published'", publication)
                self.assertIn("ref: ${{ needs.candidate.outputs.revision }}", publication)
                self.assertIn("scripts/release_candidate.py", publication)
                self.assertIn("uses: ./.github/workflows/release-candidate.yml", text)

    def test_recovery_finalizer_is_explicit_source_bound_and_fail_closed(self) -> None:
        root = Path(__file__).resolve().parents[1]
        text = (root / ".github/workflows/release-recovery.yml").read_text()
        before_jobs = text.split("\njobs:")[0]
        self.assertIn("permissions:\n  contents: read\n  actions: read", before_jobs)
        self.assertIn("        default: false", before_jobs)
        self.assertIn("run-id: ${{ inputs.source_run_id }}", text)
        self.assertIn("run-id: ${{ needs.source.outputs.source_run_id }}", text)
        self.assertIn("--source-run-id \"$SOURCE_RUN_ID\"", text)
        self.assertIn("--finalizer-workflow-revision \"$GITHUB_WORKFLOW_SHA\"", text)
        self.assertIn("candidate/scripts/package_desktop.py smoke --platform linux", text)
        self.assertIn("candidate/scripts/release_candidate.py collect --root candidate --artifacts dist", text)
        self.assertGreaterEqual(text.count("ref: ${{ github.workflow_sha }}"), 4)
        self.assertGreaterEqual(text.count("path: candidate"), 4)
        publication = text.split("\n  publish:\n", 1)[1]
        self.assertIn("if: inputs.publish == true", publication)
        self.assertIn("contents: write", publication)
        self.assertIn("git -C candidate fetch --no-tags origin \"refs/tags/$RELEASE_TAG\"", publication)
        self.assertIn("[[ \"$(git -C candidate rev-parse FETCH_HEAD^{commit})\" == \"$EXPECTED_REVISION\" ]]", publication)
        self.assertNotIn("dist/**/*.tar.gz", publication.split("uses: softprops/action-gh-release@v3", 1)[1])
        self.assertIn("dist/**/*.recovery.json", publication)

    def test_candidate_checks_run_on_every_push_and_pr(self) -> None:
        root = Path(__file__).resolve().parents[1]
        text = (root / ".github/workflows/ci.yml").read_text()
        self.assertIn("python3 -m unittest scripts.test_release_candidate -v", text)

    def test_audit_agent_cli_is_opt_in_source_bound_and_never_receives_authentication(self) -> None:
        root = Path(__file__).resolve().parents[1]
        text = (root / ".github/workflows/ci.yml").read_text()
        job = text.split("\n  audit-agent-cli:\n", 1)[1].split("\n  vkorc1-gui-audit:\n", 1)[0]
        self.assertIn("if: github.event_name == 'workflow_dispatch' && inputs.audit_followups", job)
        self.assertIn("contents: read", job)
        self.assertIn("cargo build --locked --no-default-features --bin gentle_cli", job)
        self.assertIn("assert revision == os.environ['GITHUB_SHA']", job)
        self.assertIn("line.endswith('+git.' + revision)", job)
        self.assertIn("'live_agent_accepted': False, 'package_accepted': False", job)
        self.assertIn("agent-audit-cli-macos-${{ github.sha }}", job)
        for forbidden in ("secrets.", "codex login", "agents ask", "OPENAI_API_KEY", "CODEX_HOME"):
            self.assertNotIn(forbidden, job)

    def test_ci_summary_requires_release_policy_and_both_builds(self) -> None:
        root = Path(__file__).resolve().parents[1]
        text = (root / ".github/workflows/ci.yml").read_text()
        summary = text.split("\n  ci-summary:\n", 1)[1]
        dependencies = summary.split("    needs:\n", 1)[1].split("    if:", 1)[0]
        self.assertEqual(dependencies.split(), ["-", "release-policy", "-", "macos", "-", "windows"])
        self.assertIn("name: CI / selected platform", summary)
        self.assertIn("    if: always()", summary)
        script = textwrap.dedent(summary.split("        run: |\n", 1)[1])
        results = {
            "RELEASE_POLICY_RESULT": "success",
            "MACOS_RESULT": "success",
            "WINDOWS_RESULT": "success",
        }
        cases = [(results, True)]
        for required in results:
            for outcome in ("failure", "cancelled", "skipped", ""):
                cases.append(({**results, required: outcome}, False))
        for case, should_pass in cases:
            with self.subTest(results=case):
                completed = subprocess.run(
                    ["bash", "-c", script], env={**os.environ, **case},
                    capture_output=True, text=True, timeout=10,
                )
                self.assertEqual(
                    completed.returncode == 0, should_pass,
                    completed.stdout + completed.stderr,
                )


if __name__ == "__main__":
    unittest.main()
