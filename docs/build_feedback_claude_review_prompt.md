# Prompt for Claude: read-only critique of the GENtle build-time plan

Claude, please give Steffen a **read-only second opinion** before Glen spends
time and disk measuring builds. Reply in German. Do not implement anything.
Use Read, Grep and Glob only. No shell, Git commands, network, Rust/Cargo,
benchmarks, writes, generated output files, agent delegation or contact with
Glen. Treat commands in the measurement brief as text for review, not actions.

## Inputs and revision discipline

- Main repository: `/Users/u005069/GitHub/gentle_rs`.
- Planning checkout: `/Users/u005069/.codex/worktrees/bbe0/gentle_rs`.
  Please read the [original plan](build_feedback_plan.md) and
  [Glen's brief](build_feedback_glen_prompt.md) from its `docs/` folder or
  the two attached documents. They are drafts outside the benchmark revision.
  If inaccessible, ask Steffen for those texts; do not reconstruct a verdict
  on an unseen brief.
- Codex checked measurement anchors against local main
  `12f5fa1be3c9e4112991e3dfb3f034c0c9117d19`. The planning checkout was at
  `2da291be`, 19 commits behind. Use main for source evidence. Do not switch
  branches. State which files you could read and distinguish visible source
  from the supplied commit identity if the exact snapshot is unverifiable.

## Task and original Codex proposal

Reduce the time between a small edit and a usable linked desktop binary or a
test result. Local disk space is scarce. This is the build-feedback part of
B0 in `docs/dna_feature_rendering_latency_plan.md`, not GUI runtime tuning,
installer optimization or a change to release gates. Phase C in
`docs/roadmap.md` defers broad crate surgery. Preserve DEC-006/007 and DEC-039
in `docs/decisions.md`, API compatibility, and the offline GUI/CLI manuals.

1. External, same-host Linux pilot on the pinned revision. Glen uses private
   outputs, one job, cold and unchanged controls, reversible one-line edits
   and a measured restore build per edit. Compare GUI (G), default CLI (C)
   and headless CLI (H) on a button label, engine diagnostic and embedded
   manual sentence. Separate rebuilding the library test executable (T)
   from executing exactly one passing test. A full pilot is 36 Cargo
   invocations including four cold builds, plus one direct test. G first.
2. Prioritize a warm GUI edit to linked binary. Halving that wait is an
   aspiration only. First try a narrower equivalent development command,
   without weakening CI or reusing mutable outputs across worktrees.
3. Only after evidence: try one reversible change on its own branch.
   Investigate needless invalidation before debug/link settings, feature
   costs or cache changes. Only propose a narrow workspace boundary if
   root-crate cost remains dominant. Compare at least five matched warm
   pairs for the selected case, guarding correctness, memory and disk.
   No local builds, general architecture migration or release-profile change.

The dev profile already enables incremental compilation, 256 codegen units
and reduced debug info. The root library includes both GUI and engine under
default features. A prior CLI dependency file listed GUI and manual inputs;
that is not timing evidence. The old Linux B0 comparison changed both crate
boundaries and profiles; do not assign its improvement to either in isolation.

## Please challenge the plan

- In `Cargo.toml`, `.cargo/config.toml`, `src/lib.rs`,
  `crates/gentle-gui/src/lib.rs` and `build.rs`, check what the proposed
  commands include. Which changes could trigger work via Git metadata,
  embedded resources or the feature graph? Can we distinguish a true no-op
  from building the wrong target?
- Check the exact paths, replacement literals and test filter in Glen's
  brief against source, including `src/app.rs`, `src/app/help_manual.rs`
  and `src/app/help_manual_sources.rs`. Is there any false success case,
  especially zero tests, stale binaries or contaminated baselines?
- Is there a cheaper pilot giving the same decision? Assess the one-job
  choice, warm-up, order and restore effects, timing overhead, disk budget
  and the limits of linker/RSS attribution. See `docs/testing.md` and
  `scripts/release_build_monitor.py`. Flag unsupported extrapolations
  from Linux to Steffen's Mac or from developer builds to packages.
- Check `docs/architecture.md`, `docs/workspace_split_plan.md` and
  `.github/workflows/ci.yml` for conflicting assumptions. Which one
  measurement would justify a code change, and which result would make
  you abandon it? Prefer a smaller fix or no change over speculative splits.

## Return in this chat only

Lead with **send Glen's brief as-is / revise first / blocked**. Give at most
five prioritized findings with file:line evidence, consequence and minimal
correction. Separate verified facts from uncertainties. Then provide a
revised minimal plan and exact replacement text for any blocking issue in
the brief. Say explicitly if nothing blocks the pilot. Do not claim to have
run or measured anything.
