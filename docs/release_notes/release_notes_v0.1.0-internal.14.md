# GENtle `v0.1.0-internal.14` Release Notes

Status: development draft after the published
[.13 prerelease](release_notes_v0.1.0-internal.13.md#publication-evidence).
No `.14` release freeze, tag, packages, publication or acceptance is claimed.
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

**Verification candidate only, on hold (2026-12-16).** Clean detached checkout
of pushed `7ce11bebde4364cb87b7d1c998a0db065f02c61a`, root `Cargo.lock` SHA-256
`e50b79f4e7def5df969a0dd62eb84f23c08d19549d53bc4bdb358e2c270534ab`.
The [desktop CI run](https://github.com/smoe/gentle_rs/actions/runs/49695090784)
passed, but the [native macOS debug check](../glen_next_verification_handoff.md#macos-verification-at-7ce11beb-2026-12-16)
twice hit a tutorial worker stack overflow. A larger environment stack is not
a fix. This is not a release selection or permission to start Linux validation.

Release gates remain pending. The intended native profile is `package-opt2`
with default features and stable Rust. Record the actual toolchain, revision,
lock hash and evidence at owner selection. A repair needs a new revision;
do not transfer passes to it or to the subsequent window-gradient merge.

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
