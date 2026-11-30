#!/usr/bin/env python3
"""Validate a recovered Linux package and emit release-compatible receipts."""

from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path
import re

if __package__:
    from .package_desktop import BINARIES, validate_binary_identities
    from .release_candidate import PACKAGE_PROFILE, package_build_recipe
else:
    from package_desktop import BINARIES, validate_binary_identities
    from release_candidate import PACKAGE_PROFILE, package_build_recipe


def digest(path: Path) -> str:
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def full_sha(value: object, label: str) -> str:
    if not isinstance(value, str) or not re.fullmatch(r"[0-9a-f]{40}", value):
        raise ValueError(f"{label} must be a full lowercase commit SHA")
    return value


def sha256(value: object, label: str) -> str:
    if not isinstance(value, str) or not re.fullmatch(r"[0-9a-f]{64}", value):
        raise ValueError(f"{label} must be a lowercase SHA-256")
    return value


def source_candidate(record: object, tag: str, revision: str) -> dict:
    if not isinstance(record, dict) or record.get("schema") != "gentle.release_candidate.v1":
        raise ValueError("unsupported source candidate receipt")
    if record.get("tag") != tag or record.get("revision") != full_sha(revision, "revision"):
        raise ValueError("source candidate identity mismatch")
    full_sha(record.get("workflow_revision"), "source workflow revision")
    sha256(record.get("cargo_lock_sha256"), "candidate Cargo.lock digest")
    if record.get("mode") != "validate_only" or record.get("publish") is not False:
        raise ValueError("source run must retain validation-only build receipts")
    if record.get("native_profile") != PACKAGE_PROFILE or record.get("native_target_subdir") != PACKAGE_PROFILE:
        raise ValueError("source candidate package profile mismatch")
    return record


def parse_toolchains(build_log: str, revision: str) -> tuple[str, str]:
    header = (
        f"revision={revision} platform=Linux profile={PACKAGE_PROFILE} "
        "incremental=0 dev_debug=0"
    )
    if build_log.splitlines()[:1] != [header]:
        raise ValueError("recovered build log identity mismatch")
    rustc = re.findall(r"(?m)^rustc [^\r\n]+$", build_log)
    cargo = re.findall(r"(?m)^cargo [^\r\n]+$", build_log)
    if len(rustc) != 1 or len(cargo) != 1:
        raise ValueError("recovered build log needs one Rust and Cargo identity")
    interfaces = re.findall(r"(?m)^network_interface=(.+)$", build_log)
    if interfaces != ["lo"]:
        raise ValueError("recovered build did not retain the offline network boundary")
    return rustc[0], cargo[0]


def recovered_linux_receipts(
    root: Path,
    artifact: Path,
    recovery: object,
    smoke: object,
    candidate: dict,
    build_log: str,
    build_driver_log: str,
    source_run_id: str,
    evidence_bundle_sha256: str,
    finalizer_workflow_revision: str,
) -> tuple[dict, dict]:
    if not isinstance(recovery, dict) or recovery.get("schema") != "gentle.local_isolated_build_recovery.v1":
        raise ValueError("unsupported local recovery evidence")
    expected_artifact = f"gentle-{candidate['tag']}-linux-x64-{PACKAGE_PROFILE}.tar.gz"
    actual_hash = digest(artifact)
    expected_recovery = {
        "tag": candidate["tag"],
        "revision": candidate["revision"],
        "cargo_lock_sha256": candidate["cargo_lock_sha256"],
        "profile": PACKAGE_PROFILE,
        "jobs": 1,
        "cargo_exit_status": 0,
        "artifact": expected_artifact,
        "artifact_bytes": artifact.stat().st_size,
        "artifact_sha256": actual_hash,
    }
    for key, value in expected_recovery.items():
        if recovery.get(key) != value:
            raise ValueError(f"local recovery {key} mismatch")
    method = recovery.get("recovery_method")
    if not isinstance(method, str) or "Cargo was not rerun" not in method:
        raise ValueError("local recovery method does not exclude a Cargo rerun")

    if not isinstance(smoke, dict) or smoke.get("schema") != "gentle.native_package_smoke.v1":
        raise ValueError("unsupported recovered package smoke receipt")
    for key, expected in {
        "tag": candidate["tag"], "revision": candidate["revision"], "platform": "linux",
    }.items():
        if smoke.get(key) != expected:
            raise ValueError(f"recovered package smoke {key} mismatch")
    identities = smoke.get("binary_identities")
    validate_binary_identities(identities, candidate["tag"], candidate["revision"])
    hashes = recovery.get("binary_sha256")
    if not isinstance(hashes, dict) or hashes != {
        name: identities[name]["sha256"] for name in BINARIES
    }:
        raise ValueError("recovered package binary hashes differ from local evidence")

    if build_driver_log.count("Finished `package-opt2` profile [optimized] target(s)") != 1:
        raise ValueError("recovered driver log lacks one successful package build")
    for marker in ("Exit status: 0", "command_returncode=0", ".tar.gz.partial: Cannot open: Permission denied"):
        if marker not in build_driver_log:
            raise ValueError(f"recovered driver log lacks marker: {marker}")
    rustc, cargo = parse_toolchains(build_log, candidate["revision"])
    recipe = package_build_recipe(root)
    build_receipt = {
        "schema": "gentle.release_build.v1",
        "tag": candidate["tag"], "revision": candidate["revision"],
        "platform": "linux", "arch": "x64", "features": [],
        "default_features": True, "binaries": list(BINARIES),
        "binary_identities": identities, "profile": PACKAGE_PROFILE,
        **recipe,
        "rustc": rustc, "cargo": cargo,
        "cargo_lock_sha256": candidate["cargo_lock_sha256"],
        "workflow_revision": candidate["workflow_revision"],
        "mode": candidate["mode"], "artifact_sha256": actual_hash,
    }
    recovery_receipt = {
        "schema": "gentle.release_recovery.v1",
        "tag": candidate["tag"], "revision": candidate["revision"],
        "source_run_id": str(int(source_run_id)),
        "source_workflow_revision": candidate["workflow_revision"],
        "finalizer_workflow_revision": full_sha(
            finalizer_workflow_revision, "finalizer workflow revision"),
        "artifact": artifact.name,
        "artifact_bytes": artifact.stat().st_size,
        "artifact_sha256": actual_hash,
        "evidence_bundle_sha256": sha256(evidence_bundle_sha256, "evidence bundle digest"),
        "cargo_rerun": False,
        "recovery_method": method,
    }
    return build_receipt, recovery_receipt


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=Path("."))
    parser.add_argument("--artifact", type=Path, required=True)
    parser.add_argument("--recovery-evidence", type=Path, required=True)
    parser.add_argument("--smoke-receipt", type=Path, required=True)
    parser.add_argument("--source-candidate", type=Path, required=True)
    parser.add_argument("--tag", required=True)
    parser.add_argument("--revision", required=True)
    parser.add_argument("--build-log", type=Path, required=True)
    parser.add_argument("--build-driver-log", type=Path, required=True)
    parser.add_argument("--source-run-id", required=True)
    parser.add_argument("--evidence-bundle-sha256", required=True)
    parser.add_argument("--finalizer-workflow-revision", required=True)
    parser.add_argument("--build-output", type=Path, required=True)
    parser.add_argument("--recovery-output", type=Path, required=True)
    args = parser.parse_args()
    candidate_data = json.loads(args.source_candidate.read_text(encoding="utf-8"))
    candidate = source_candidate(candidate_data, args.tag, args.revision)
    build, recovery = recovered_linux_receipts(
        args.root, args.artifact,
        json.loads(args.recovery_evidence.read_text(encoding="utf-8")),
        json.loads(args.smoke_receipt.read_text(encoding="utf-8")),
        candidate,
        args.build_log.read_text(encoding="utf-8", errors="strict"),
        args.build_driver_log.read_text(encoding="utf-8", errors="strict"),
        args.source_run_id, args.evidence_bundle_sha256,
        args.finalizer_workflow_revision,
    )
    for path, record in ((args.build_output, build), (args.recovery_output, recovery)):
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(json.dumps(record, indent=2) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
