# GENtle `v0.1.0-internal.14` Release Notes

Status: development draft after the published
[.13 prerelease](release_notes_v0.1.0-internal.13.md#publication-evidence).
No `.14` candidate SHA, tag, packages, publication or acceptance is claimed.
The `.13` native installer recovery remains separate.

## Development Baseline

- The rollover changes workspace version metadata and its documentation only.
  It does not change dependency resolutions, build profiles, historical
  tutorial provenance or the `.13` tag.
- Routine GitHub CI requires macOS and Windows. Glen runs Linux desktop and
  headless validation at the exact selected release SHA. See the
  [Linux release recipe](../release.md#linux-release-validation).
- For an authorized package build in the isolated 4-vCPU Ubuntu VM, use the
  [local build handoff](../glen_next_verification_handoff.md#internal14-local-release-build-parallelism).
  Local parallelism does not change Hosted CI, package smokes or release authority.

## Acceptance Ledger

All gates are pending. Once a candidate is selected, record the exact revision,
lock hash, toolchain, profile and evidence for each gate. Earlier scoped results
remain useful, but do not certify new binaries or artifacts.

| Gate | Pending evidence |
| --- | --- |
| Windows CI | Successful automated tests at the selected SHA. Manual native Windows GUI is not a release gate. |
| macOS CI | Successful automated tests at the selected SHA. |
| Linux at Glen | Full workspace and headless checks at that same SHA. |
| Native packages | Windows ZIP, macOS DMG and Linux tarball, with source-bound receipts and extracted-package smokes. |
| Headless container | Matching build-only image receipt and no-network runtime smokes. |
| Rollover and parity | Version guard, canonical tutorial and parity checks using source-matched binaries. |
| Functional readiness | Outstanding container/rack/export, expression and explicit storage-projection checks from the [prior ledger](release_notes_v0.1.0-internal.13.md#internal13-acceptance-ledger), as applicable to the selected scope. |
| Glen readiness verdict | Source-bound verdict distinguishing failures, open checks and carry-forward work. |
| Owner approval | Explicit authority for the selected SHA's tag and publication after the preceding gates. |
