# AGENTS.md

Repository-local instructions for coding agents working in this project.

## Scope

- This file applies to the whole repository rooted at this directory.
- Follow these rules in addition to platform/tool-level safety policies.

## Read First

Before non-trivial edits, read:

1. [`docs/architecture.md`](docs/architecture.md)
2. [`docs/decisions.md`](docs/decisions.md)
3. [`docs/roadmap.md`](docs/roadmap.md)
4. Relevant interface docs for your change:
   - GUI: [`docs/gui.md`](docs/gui.md)
   - CLI: [`docs/cli.md`](docs/cli.md)
   - Protocol: [`docs/protocol.md`](docs/protocol.md)
5. [`docs/biological_extension_guide.md`](docs/biological_extension_guide.md)
   when adding or adapting biological behavior.
6. [`docs/CHANGELOG.md`](docs/CHANGELOG.md) when investigating completed
   work, regressions, or historical status.
7. [`docs/maintenance_chore_plan.md`](docs/maintenance_chore_plan.md) when
   running recurring hygiene, drift, parity, release-readiness, provenance, or
   decision-expiry chores.
8. [`docs/quickstart_claude.md`](docs/quickstart_claude.md) when setting up or
   explaining Claude-driven internal Agent Assistant or external checkout loops.
9. [Cross-platform regression rules in `docs/testing.md`](docs/testing.md#cross-platform-regression-rules)
   before changing filesystem I/O, shell commands, byte-bound fixtures,
   provenance validation, or tests for those paths.

## Core Principles

- Keep one deterministic engine contract across GUI/CLI/JS/Lua.
- Do not duplicate business/biology logic in frontend adapters.
- Prefer extending shared parser/executor paths over adding one-off command paths.
- Keep behavior deterministic and machine-readable (structured errors/results).
- Prefer engine-owned portable records for findings, reports, and explanation
  artifacts so they can be inspected across GUI/CLI/MCP/JS/Lua/Python and future
  frontends instead of living only in one adapter session.
- Avoid introducing new core-engine dependencies on GUI/app-native modules when
  a shared engine/helper boundary would suffice; preserve headless/agent-friendly
  reuse and keep future browser/WebAssembly ports possible.

Reference: [`docs/architecture.md`](docs/architecture.md)

## Planning and Status Discipline

- Treat [`docs/roadmap.md`](docs/roadmap.md) as the source of truth for:
  - the current release gate,
  - next-session priorities,
  - high-level phase ordering,
  - one-line parking-lot ideas.
- If you materially change project status or close/open a gap, update
  `docs/roadmap.md` in the same change.
- Immediately after an owner-confirmed release, advance `main` to the next
  internal development version as the first follow-up task, without waiting
  for another reminder. Follow the [post-release checklist](docs/release.md#post-release-development-version):
  synchronize `Cargo.toml`, workspace entries in `Cargo.lock`, README, roadmap,
  changelog and the next release-note draft/index, then run the version guard.
  Do not advance an active candidate before the release is confirmed, move
  tags, publish, or reinterpret pending acceptance as passed. If offline, do
  this on the first resumed development session; this is not a background job.
- Do not add a `Done` entry to `docs/roadmap.md`. Move completed work directly
  to [`docs/CHANGELOG.md`](docs/CHANGELOG.md) in the same session.
- Put durable architecture constraints/invariants in
  [`docs/decisions.md`](docs/decisions.md) or
  [`docs/architecture.md`](docs/architecture.md), not in ad-hoc code comments
  or roadmap-only notes.
- Put speculative but non-committed future ideas in the roadmap parking-lot
  section, not mixed into priority phases or architecture invariants.
- Use [`docs/maintenance_chore_plan.md`](docs/maintenance_chore_plan.md) for
  recurring repo hygiene, architecture drift, test/provenance,
  release-readiness, parity, and decision-expiry scans.
- For session-close hygiene, prefer
  `scripts/maintenance_chore.py session-close --plan PATH_OR_LABEL` before
  handoff, then report any warnings or failures.
- Keep the roadmap overview brief and the full file at most 2,000
  whitespace-separated words. Its session-close budget check is advisory, not
  a release/CI gate; migrate detailed evidence to existing plans, handoffs or
  release ledgers before adding more, preserving links and open requirements.
- For weekly or post-merge drift review, prefer
  `scripts/maintenance_chore.py drift-scan --base-ref REF` as the first pass,
  then manually inspect any warning before treating it as a bug.

## Testing Expectations

- Before editing, merging or starting Cargo, check for active test runners
  using this checkout or its build directories, including `cargo-nextest`
  after compilation. A free Cargo lock does not mean the run has finished.
  Wait for the runner to exit or use a [separate checkout and private build
  directories](docs/testing.md#isolating-a-long-nextest-run). Never replace
  another run's inputs or executables.
- Run targeted tests for changed code paths first.
- Run `cargo check -q` before handoff.
- If tests are missing for the changed behavior, add them or document the gap in
  `docs/roadmap.md`.
- Do not claim behavior is complete without at least one deterministic test path
  (unit or integration) that exercises it.
- For portability repairs, reproduce the failed boundary, not only a helper:
  include hash-bound inputs in LF/CRLF checkout tests, quote paths through the
  shared shell helper, and validate raw paths before normalization. Do not
  weaken hashes, change shell grammar, or homogenize fixture identifiers merely
  to make a failing test pass.
- Every new byte-exact generated-file freshness check must include a scoped
  checkout policy and LF/CRLF coverage in the fast `scripts.test_tutorial_checkouts`
  CI gate. This includes Markdown projections, not just hashed fixtures or JSON;
  do not defer newline coverage to the full Rust suite.
- Separate primary failures from cascades (for example, mutex poisoning after
  an export panic). Record the tested SHA/platform and explicitly identify
  unrun native-Windows checks; a sampled CI pass or macOS run is not proof of
  Windows file-handle, path, or packaging behavior.

## Test Data Provenance (Mandatory)

- Every committed fixture under `test_files/` or `tests/` must document:
  - origin (exact source or explicit synthetic/hand-crafted status),
  - deterministic recreation/retrieval steps,
  - where it is used in GENtle (runtime/parser/tests).
- Add or update a nearby fixture README/manifest as part of the same change.

Reference: the test-data provenance rule in
[`docs/architecture.md`](docs/architecture.md).

## GUI and Agent Safety

- Keep screenshot capture paths disabled unless explicitly approved by project
  policy.
- Preserve agent guardrails:
  - no recursive/nested `agents ask` execution from agent-suggested commands,
  - avoid creating command routes that can silently bypass that rule.
- For UI-intent features, use shared `ui ...` shell command contracts and keep
  GUI handlers thin.
- For external AI/automation deployment, prefer the published GHCR image in
  headless `mcp` mode over the browser GUI container path:
  - mount an explicit project/state file,
  - communicate over stdio,
  - avoid depending on noVNC/Xvfb when the task is tool-driven rather than
    interactive.
- On macOS, before suggesting OpenSCAD installation for `.scad` inspection or
  rendering, first check whether the user already has the direct app binary at:
  `/Applications/OpenSCAD.app/Contents/MacOS/OpenSCAD`
  - if it exists, prefer using that path
  - do not default to recommending the deprecated Homebrew `openscad` cask

References:

- [`docs/architecture.md`](docs/architecture.md)
- [`docs/decisions.md`](docs/decisions.md)
- [`docs/roadmap.md`](docs/roadmap.md)
- [`docs/CHANGELOG.md`](docs/CHANGELOG.md)
- [`docs/maintenance_chore_plan.md`](docs/maintenance_chore_plan.md)

## Documentation and Handoff

- Update docs when user-visible behavior changes.
- Treat tutorials as an active user-contract layer, not passive afterthoughts:
  when tutorial files, examples, command behavior, or generated tutorial docs
  are touched, proactively check whether tutorial prose still matches the
  implementation and whether the language is understandable for an experienced
  wet-lab biologist.
- During recurring maintenance, inspect tutorials for implementation drift,
  readability, and biological teaching depth without waiting for an explicit
  user reminder. Tutorials are intentionally close to the leaves of the system,
  so small wording and teaching improvements are acceptable when they preserve
  the underlying workflow contract and stay scoped to tutorial material.
- Codex may record a `codex` tutorial review/sign-off for readability,
  pedagogy, workflow clarity, and machine/human reproducibility. Such a review
  does not replace human scientific approval and must not claim biological
  correctness beyond repository evidence.
- Tutorial review records should live in tutorial source/catalog metadata, not
  in this policy file. Prefer reviewer identifiers such as `codex` and GitHub
  handles such as `smoe`, plus review date, reviewed source-version date, target
  audience, review kind, and verdict.
- In handoff notes, list:
  - files changed,
  - tests run,
  - any remaining risks or missing tests.

## Source Documentation Plan

- Goal: make `cargo doc` output useful at module/API level for every file under
  `src/`.
- Completion criterion: this plan is complete when every tracked Rust source
  file under `src/` has a top-level `//!` summary, every `pub mod` in
  `src/lib.rs` has a short `///` description, and the pilot expectations below
  have been met or explicitly superseded in `docs/decisions.md`.
- Baseline requirement:
  - each module/file should have a top-level `//!` summary,
  - each `pub mod` in `src/lib.rs` should carry a short `///` description,
  - key public structs/enums/functions should explain purpose + invariants.
- Pilot module for style and scope:
  - `src/genomes.rs` should document:
    - catalog/source resolution model,
    - preparation/indexing lifecycle and manifest side effects,
    - annotation parsing behavior (formats + malformed-line policy),
    - extraction/BLAST contracts and failure modes.
- Rollout sequence:
  1. Complete module-level docs in infrastructure-heavy modules
     (`genomes`, `engine`, `engine_shell`).
  2. Cover rendering and UI orchestration modules.
  3. Cover adapter modules (`cli/js/lua`) and remaining utilities.
  4. Keep docs updated in the same change whenever public behavior changes.
