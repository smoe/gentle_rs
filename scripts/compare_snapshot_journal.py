"""Run the historical GENtle journal probe on two pinned, clean worktrees.

The caller supplies the worktrees. Only temporary Cargo output is removed;
the raw logs and machine-readable comparison belong to the caller.
"""

from __future__ import annotations

import argparse
from datetime import datetime, timezone
import hashlib
import json
import os
from pathlib import Path
import platform
import re
from statistics import median
import subprocess
import sys
import tempfile


BEFORE = "bffdce833e864121f60734844da91916fef444fa"
AFTER = "d9baab833ca1a7d610dc2f5ce90edab6725df40f"
TEST = "background_engine::tests::detached_execution_snapshot_cost_probe"
SIZES = (0, 100, 1000, 10000)
SAMPLES = range(3)
TIMING = re.compile(
    r"snapshot_cost synthetic_bp=1000000 journal=(\d+) sample=(\d+) "
    r"read_lock_ms=(\d+\.\d{3}) commit_lock_ms=(\d+\.\d{3})"
)
SETTINGS = {
    "CARGO_INCREMENTAL": "0",
    "CARGO_PROFILE_TEST_DEBUG": "0",
    "RUST_TEST_NOCAPTURE": "0",
    "CARGO_TERM_COLOR": "never",
}
COMMAND = [
    "cargo", "test", "--locked", "--offline", "-j", "1", "-p", "GENtle", "--lib",
    "--no-default-features", "--features", "desktop-gui", "--", TEST,
    "--exact", "--ignored", "--show-output", "--test-threads=1", "--color", "never",
]


def parse_probe(log: str) -> dict[tuple[int, int], tuple[float, float]]:
    lines = log.splitlines()
    summaries = [line for line in lines if line.startswith("test result:")]
    if (
        lines.count(f"test {TEST} ... ok") != 1
        or len(summaries) != 1
        or not summaries[0].startswith("test result: ok. 1 passed; 0 failed; 0 ignored;")
    ):
        raise ValueError(f"Expected one named successful run of {TEST}")
    rows = {}
    for line in lines:
        if not line.startswith("snapshot_cost"):
            continue
        match = TIMING.fullmatch(line)
        if not match:
            raise ValueError(f"Unexpected probe output: {line}")
        size, sample, read, commit = match.groups()
        key = int(size), int(sample)
        if key in rows:
            raise ValueError(f"Duplicate journal/sample: {key}")
        rows[key] = (float(read), float(commit))
    expected = {(size, n) for size in SIZES for n in SAMPLES}
    if rows.keys() != expected:
        raise ValueError(f"Missing or unexpected journal/sample: {sorted(rows.keys() ^ expected)}")
    return rows


def compare(before, after):
    results = []
    for size in SIZES:
        row = {"journal": size}
        for i, metric in enumerate(("read_lock_ms", "commit_lock_ms")):
            old, new = (
                median(samples[size, n][i] for n in SAMPLES) for samples in (before, after)
            )
            row[metric] = {
                "before_median": old,
                "after_median": new,
                "after_minus_before": round(new - old, 3),
            }
        results.append(row)
    return results


def check_source(root: Path, revision: str) -> None:
    def git(*args):
        return subprocess.check_output(["git", *args], cwd=root, text=True).strip()

    if git("rev-parse", "--show-prefix") or git("rev-parse", "HEAD") != revision:
        raise ValueError(f"Expected worktree root at {revision}: {root}")
    if git("status", "--porcelain", "--untracked-files=all"):
        raise ValueError(f"Worktree is not clean: {root}")


def run(before: Path, after: Path, output: Path) -> None:
    roots = (("before", before, BEFORE), ("after", after, AFTER))
    environment = {**os.environ, **SETTINGS}
    # Both historical build scripts prefer inherited revision labels over Git HEAD.
    # Use the verified checkout and never reuse the caller's Cargo output.
    for var in (
        "GENTLE_GIT_COMMIT", "GIT_COMMIT_HASH",
        "CARGO_BUILD_TARGET_DIR", "CARGO_BUILD_BUILD_DIR", "CARGO_TARGET_DIR",
    ):
        environment.pop(var, None)

    def versions(root):
        return {
            tool: subprocess.check_output(
                [tool, "-Vv"], cwd=root, env=environment, text=True
            ).strip()
            for tool in ("cargo", "rustc")
        }

    for _, root, revision in roots:
        if output.is_relative_to(root):
            raise ValueError("Keep the results outside both worktrees")
        check_source(root, revision)
    files = ("src/background_engine.rs", "Cargo.lock", "Cargo.toml", ".cargo/config.toml")
    hashes = {}
    for name in files:
        content = (before / name).read_bytes()
        if content != (after / name).read_bytes():
            raise ValueError(f"Different probe or build inputs: {name}")
        hashes[name] = hashlib.sha256(content).hexdigest()
    tools = versions(before)
    if versions(after) != tools:
        raise ValueError("Both worktrees must use the same Rust and Cargo versions")
    output.mkdir()
    record = {
        "started_utc": datetime.now(timezone.utc).isoformat(),
        "platform": platform.platform(),
        "tools": tools,
        "command": COMMAND,
        "settings": SETTINGS,
        "input_sha256": hashes,
        "synthetic_bp": 1_000_000,
        "samples_per_size": len(SAMPLES),
    }
    results = []
    for label, root, revision in roots:
        log = output / f"{label}.log"
        print(f"{label}: {revision} (log: {log})", flush=True)
        check_source(root, revision)
        with tempfile.TemporaryDirectory(dir=output, prefix="target-") as target:
            with log.open("xb") as stream:
                # A Cargo config can set build.build-dir independently of target-dir.
                subprocess.run(
                    COMMAND, cwd=root,
                    env={**environment, "CARGO_TARGET_DIR": target, "CARGO_BUILD_BUILD_DIR": target},
                    stdout=stream, stderr=subprocess.STDOUT, check=True,
                )
        check_source(root, revision)
        raw = log.read_bytes()
        results.append(parse_probe(raw.decode("utf-8", errors="replace")))
        record[label] = {"revision": revision, "log_sha256": hashlib.sha256(raw).hexdigest()}
    record["medians"] = compare(*results)
    with (output / "comparison.json").open("x", encoding="utf-8") as stream:
        json.dump(record, stream, indent=2, allow_nan=False)
        stream.write("\n")
    print("journal | fork before -> after (ms) | commit before -> after (ms)")
    for row in record["medians"]:
        values = [
            f"{row[key]['before_median']:.3f} -> {row[key]['after_median']:.3f}"
            for key in ("read_lock_ms", "commit_lock_ms")
        ]
        print(row["journal"], *values, sep=" | ")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("before", type=Path, help=f"Clean worktree at {BEFORE}")
    parser.add_argument("after", type=Path, help=f"Clean worktree at {AFTER}")
    parser.add_argument("output", type=Path, help="New results directory outside the worktrees")
    args = parser.parse_args()
    try:
        run(args.before.resolve(), args.after.resolve(), args.output.resolve())
    except (OSError, ValueError, subprocess.CalledProcessError) as error:
        sys.exit(f"Journal comparison incomplete: {error}")
