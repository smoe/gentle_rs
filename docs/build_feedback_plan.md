# Faster GENtle development builds

**Draft for Steffen, 2027-01-02.** No new measurements or Claude verdict yet.
This is the development-build part of [B0](dna_feature_rendering_latency_plan.md#b0---build-feedback-independent-of-runtime-hypotheses),
not a change to the release gate. Send the [read-only review](build_feedback_claude_review_prompt.md)
first, resolve measurement objections, then forward the [external measurement
brief](build_feedback_glen_prompt.md). Send the actual documents: they are not
part of the source revision to be measured.

## Decision to make

Which single change most reduces the wait between saving a small edit and
getting a usable executable or test result, without spending more disk than we
can afford? Start with **warm GUI edit to linked desktop binary**. Track the
same loop for engine edits, manual edits and a library test separately. Track
clean builds, no-op invocations, CLI isolation and peak memory as controls.
Do not average them into one score. Halving the primary wait is a stretch goal,
not a forecast, release criterion or CI timeout.

**Reference:** local `main` at `12f5fa1be3c9e4112991e3dfb3f034c0c9117d19`.
The planning worktree started at `2da291be`; the measurement anchors were
checked against the newer reference. Pin that exact revision or agree on a
replacement and repeat the baseline. Do not silently substitute a moving branch.

## Evidence and limits

- [The dev profile](../Cargo.toml) already uses incremental builds, 256
  codegen units, `debug = 1` and no dependency debug info under the wildcard
  override. JS/Lua are opt-in. No proposal to "enable incremental" or change
  installers: the [package policy](architecture.md) uses `package-opt2`.
- [The root library](../src/lib.rs) still includes the app, DNA viewer,
  engine and shell. Selecting only `--bin gentle_cli` does not turn off
  `desktop-gui` or `screenshot-capture`. The current [GUI crate](../crates/gentle-gui/src/lib.rs)
  owns only icons, theme and backdrop. The [manual inventory](../src/app/help_manual_sources.rs)
  embeds 147 Markdown sources at the reference. An existing local CLI
  dependency file also listed GUI files and those chapters. This demonstrates
  coupling, not time spent. Check what actually rebuilds.
- [build.rs](../build.rs) tracks selected resources and Git refs and emits
  version and revision metadata. A commit, branch switch or change to a watched
  index is not equivalent to editing one chapter. Do not remove provenance to
  improve a benchmark.
- The [historical Linux comparison](dna_feature_rendering_latency_plan.md#b0---build-feedback-independent-of-runtime-hypotheses)
  reduced cold wall time from 18:58 to 16:51, but changed both package settings
  and crate boundaries. Neither that result nor local binary sizes identify
  today's bottleneck. A slow test suite is not evidence of a slow linker.

## Measurement and implementation order

| Stage | Deliverable | Decision before proceeding |
| --- | --- | --- |
| B0.1 | Glen's same-host baseline, with the six cases below and raw artifacts | Confirm reproducible invalidation, resource limits and dominant cost. If the no-op rebuilds, investigate that first. |
| B0.2 | A short developer recipe for the fastest *equivalent* focused loop | Prefer target selection over code changes. If this meets the need, stop. |
| B0.3 | One reversible experiment in a separate branch, selected from the evidence below | Compare with an unchanged control. Keep, reject or repeat; do not stack unmeasured changes. |
| B0.4 | Only if a persistent root-library cost remains: one small extraction proposal | Require owner approval of its dependency graph, compatibility tests and rollback before coding. |

The [measurement brief](build_feedback_glen_prompt.md) defines a diagnostic
pilot, not a speed comparison. Start with the GUI series alone if constrained.
Repeat only the cases that matter for the selected experiment. Report these
six results individually:

1. Cold private output tree to linked GUI, with dependencies already available.
2. Same command without changes. Report fresh and rebuilt units.
3. One button label to linked GUI, plus whether that edit rebuilds the CLI.
4. One engine diagnostic to linked GUI and CLI, as a positive control.
5. One embedded manual sentence to linked GUI and CLI.
6. One test-only edit to linked library test executable; then time exactly one
   passing test without recompiling. Report both phases and total.

Compare the CLI with defaults and without them. Never compare a warm GUI build
with a cold CLI build. A headless CLI can avoid GUI work; that alone cannot
speed up the daily GUI rebuild.

## Choose by observed cost

| If the evidence shows... | Smallest experiment | Required guard |
| --- | --- | --- |
| Unchanged inputs still trigger work | Find the dirty unit and its input, including build stamp, generated files, environment and feature churn. | No stale revision, resource, manual or project metadata. |
| Unneeded targets or GUI dependencies | Use a single named binary, headless CLI/MCP where appropriate, `--lib` for library tests, `--test NAME` for integration tests, or `-p` for an extracted package. Use check-only for type feedback, not link validation. | Confirm expected tests actually run. Never replace GUI parity or the full workspace gates with a filtered run. |
| Link/debug output dominates | Try an opt-in dev or test debug-info override in isolation; keep incremental compilation, checks and unwind behavior. | Compare disk and diagnostic quality; keep the normal debuggable path. Changing profiles can duplicate caches. |
| Cold dependencies dominate | Inspect resolved features first. Trial removal of redundant Glow only if WGPU covers all intended paths; separately audit image codecs, including indirect requests. | Native renderer, accessibility, clipboard, fonts, platform backends and window repro; preserve TIFF, JPEG, PNG, manual images and supported exports. |
| Repeated fresh worktrees dominate | Compare reuse of a dedicated warm checkout against a bounded external compiler cache, accounting for misses, incremental incompatibilities and total disk use. | Never share mutable Cargo outputs across concurrent worktrees or cache private sources remotely without approval. |
| Root crate dominates warm edits | Map dependencies of one presentation-only unit such as manual pagination or one independent engine helper. Pilot an existing workspace crate with stable re-exports. | Moving code into a dependency can still rebuild its parents. Demonstrate a smaller measured critical path, not just fewer lines. |

Changes to CLI defaults, feature policy, CI caching, packaging or a broad
GUI/engine split are **not** pre-approved. Preserve [DEC-006/007](decisions.md#dec-006-workspace-extraction-order),
the [workspace direction](workspace_split_plan.md) and complete offline manual
fallback. No dynamic linking, per-feature crate proliferation, duplicated
biology or weakening of tests. Keep [private worktree outputs](testing.md#isolating-a-long-nextest-run).
Prefer retaining one warm development tree over recurring full cleans.

## Decision record

For each candidate record its single hypothesis, base and candidate SHAs,
effective inputs, same-host paired results, actual rebuilt units, median
seconds saved, spread, peak RSS, disk high-water mark, failures and rollback.
Predeclare the primary case and resource budget. Measure at least five paired
warm observations per side with balanced order, independent warm outputs and
the same input transitions. Report raw pairs; repeat if the apparent gain is
within baseline variation or reverses with order. Do not infer a platform win
from another OS. Reject correctness regressions and unapproved disk or memory
growth. Revert the isolated experiment if it does not earn its cost.

Require focused functional checks for the affected surface and unchanged
normal CI/release gates, including the default-feature parity suites
(`capability_registry_parity`, `mcp_capability_surface`, `parity_matrix_freshness`).
[DEC-039](decisions.md#dec-039-external-auditor-owns-the-performance-verdict)
reserves performance conclusions for independent evidence. Glen reports;
Steffen chooses the next slice. This draft authorizes no local Rust/Cargo
runs, source edits, releases or automatic dispatch.
