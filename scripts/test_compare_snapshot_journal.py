"""Synthetic libtest logs and temporary dummy checkouts; no real builds or timing."""

import json
from pathlib import Path
import subprocess
import tempfile
import unittest
from unittest.mock import patch

from scripts import compare_snapshot_journal as probe


def sample_log():
    lines = [f"test {probe.TEST} ... ok", "", "successes:"]
    for count in (10000, 0, 100, 1000):
        for sample, duration in enumerate((5, 1, 3)):
            lines.append(
                f"snapshot_cost synthetic_bp=1000000 journal={count} sample={sample} "
                f"read_lock_ms={count + duration}.000 commit_lock_ms=0.00{duration}"
            )
    lines.append("test result: ok. 1 passed; 0 failed; 0 ignored; 0 measured; 80 filtered out")
    return "\r\n".join(lines)


class SnapshotJournalTests(unittest.TestCase):
    def test_comparison_separates_locks_and_uses_medians_not_sample_order(self):
        log = sample_log()
        changed = log.replace("10003.000", "10002.000").replace("0.003", "0.004")
        rows = probe.compare(probe.parse_probe(log), probe.parse_probe(changed))
        self.assertEqual([row["journal"] for row in rows], [0, 100, 1000, 10000])
        self.assertEqual(rows[-1]["read_lock_ms"], {
            "before_median": 10003.0, "after_median": 10002.0, "after_minus_before": -1.0,
        })
        self.assertEqual(rows[-1]["commit_lock_ms"]["after_minus_before"], 0.001)
        self.assertEqual(rows[1]["read_lock_ms"]["before_median"], 103.0)

    def test_incomplete_or_wrong_probe_has_no_comparison(self):
        log = sample_log()
        for original, replacement in (
            (probe.TEST, "unrelated::test"),
            ("1 passed", "0 passed"),
            ("0 failed", "1 failed"),
            ("0 ignored", "1 ignored"),
            ("synthetic_bp=1000000", "synthetic_bp=1000"),
            ("sample=2", "sample=0"),
            ("sample=2", "sample=3"),
            ("journal=10000", "journal=20000"),
            ("read_lock_ms=5.000", "read_lock_ms=NaN"),
            ("snapshot_cost", "missing"),
            ("successes:", "test result: FAILED"),
        ):
            with self.subTest(original=original, replacement=replacement):
                with self.assertRaises(ValueError):
                    probe.parse_probe(log.replace(original, replacement, 1))

    def test_isolated_targets_and_no_verdict_if_second_run_fails(self):
        with tempfile.TemporaryDirectory(prefix="GENtle O'Brien journal ") as tmp:
            root = Path(tmp).resolve()
            before, after = root / "old", root / "new"
            for checkout in (before, after):
                for name in ("src/background_engine.rs", "Cargo.toml", "Cargo.lock", ".cargo/config.toml"):
                    path = checkout / name
                    path.parent.mkdir(parents=True, exist_ok=True)
                    path.write_bytes(b"synthetic")

            targets = []

            def fake_run(command, *, cwd, env, stdout, stderr, check):
                self.assertTrue(check)
                self.assertIn("--locked", command)
                self.assertIn("--offline", command)
                self.assertIn("desktop-gui", command)
                self.assertIn(probe.TEST, command)
                self.assertNotIn("GENTLE_GIT_COMMIT", env)
                self.assertNotIn("GIT_COMMIT_HASH", env)
                self.assertNotIn("CARGO_BUILD_TARGET_DIR", env)
                target = Path(env["CARGO_TARGET_DIR"])
                self.assertEqual(Path(env["CARGO_BUILD_BUILD_DIR"]), target)
                self.assertTrue(target.is_dir())
                self.assertEqual(target.parent, output)
                self.assertNotIn(target, targets)
                targets.append(target)
                stdout.write(sample_log().encode())
                if cwd == after and fail:
                    raise subprocess.CalledProcessError(1, command)

            with (
                patch.object(probe, "check_source"),
                # platform.platform() may itself call subprocess.check_output for bytes.
                patch.object(probe, "subprocess", wraps=subprocess) as commands,
                patch.dict(probe.os.environ, {
                    "CARGO_TARGET_DIR": "shared",
                    "CARGO_BUILD_TARGET_DIR": "shared-target",
                    "CARGO_BUILD_BUILD_DIR": "shared-cache",
                    "GENTLE_GIT_COMMIT": probe.BEFORE,
                    "GIT_COMMIT_HASH": probe.AFTER,
                }),
            ):
                commands.check_output.return_value = "same tool version"
                commands.run.side_effect = fake_run
                for fail in (True, False):
                    output = root / ("partial" if fail else "complete")
                    comparison = output / "comparison.json"
                    if fail:
                        with self.assertRaises(subprocess.CalledProcessError):
                            probe.run(before, after, output)
                        self.assertFalse(comparison.exists())
                    else:
                        probe.run(before, after, output)
                        record = json.loads(comparison.read_text(encoding="utf-8"))
                        self.assertEqual(record["before"]["revision"], probe.BEFORE)
                        self.assertEqual(record["after"]["revision"], probe.AFTER)
                        self.assertEqual(len(record["medians"]), 4)
                    self.assertTrue((output / "before.log").is_file())
                    self.assertTrue((output / "after.log").is_file())
                    self.assertFalse(any(target.exists() for target in targets))
