# Prompt for Glen: measure GENtle build feedback

Steffen can forward this document as-is. The [development plan](build_feedback_plan.md)
is useful context but not required to run the baseline.

## Assignment

Glen, please measure **developer wait time after a one-line edit** on your own
isolated Linux build host. This is a baseline only. No optimization, GUI launch,
screenshots, release build, CI dispatch, commits, pushes or edits to shared
checkouts. Do not execute anything on Steffen's Mac. If resources are limited,
return the partial evidence and the next missing case rather than changing the
recipe. Report what is measured, not a projected speedup.

Repository: `smoe/gentle_rs`. Pinned local main:
`12f5fa1be3c9e4112991e3dfb3f034c0c9117d19`.
Expected SHA-256 of the committed LF `Cargo.lock`:
`57dbd2eb213f1c02aa286579fb9be3448468a07b28bb54b1cbc4910a56121a55`.
Use a local mirror with this commit and already available locked dependencies.
If either is unavailable, ask Steffen for the exact revision or provisioning;
do not quietly change revision, resolve new dependencies or go online.

## Safety and reproducibility

1. Read `AGENTS.md`, `.cargo/config.toml`, `docs/testing.md` (isolating a long
   nextest run), and B0 in `docs/dna_feature_rendering_latency_plan.md`.
   Confirm no other build, test runner or nextest process uses the checkout
   or outputs. Use a fresh, clean, detached disposable worktree of the exact
   commit. Do not move HEAD, touch refs or commit between cases.
2. Record SHA, lock hash, OS/arch, CPU and allocation, RAM/cgroup limit, swap,
   filesystem, free space, power/load, toolchain versions and host target,
   linker, effective Cargo configuration, jobs and relevant flags. Redact
   secrets; no environment dumps. Use one fixed, already installed toolchain.
   No wrapper/compiler cache, profile overrides or custom flags for this
   baseline. Keep the repo stack setting. If site policy prevents this,
   describe the deviation before comparing results.
3. Set a conservative disk reserve and host time budget before starting.
   Keep logs outside the source and build trees. For each series use new
   private, initially empty output paths outside the checkout; set both
   `CARGO_TARGET_DIR` and `CARGO_BUILD_BUILD_DIR` to that series' same private
   absolute directory. Never share them between series. Run serially. Reuse
   that directory **within** a series. Check available space before each
   series and monitor it during builds. Stop before breaching the reserve or
   thrashing. Never run `cargo clean`, purge other caches or stop other jobs.
4. Save the original bytes and SHA-256 of each file below. Work on one file
   at a time in the disposable checkout only. Require exactly one match of
   the complete old string, preserve LF and all other bytes. Keep each patch
   and hash. Restore just that file from your saved bytes after each edit
   run, only if it still matches your edited hash. Verify original bytes and
   clean Git status before continuing. On unexpected changes stop, do not
   overwrite. Keep evidence and restore clean input even after a failed run.

## Series and commands

Use one build job for comparability, the default development/test profiles,
`GENTLE_SKIP_REMOTE_TESTS=1`, no network or private data. Run from the
disposable checkout. Only the following commands define the timed workloads.
Capture both output streams and the true exit code without timing the setup,
hashing, log collection or restoration.

| Series | Command | Edits | Question |
| --- | --- | --- | --- |
| G | `cargo build --locked --offline -j1 --timings --bin gentle` | U, E, M | Cold, unchanged and edit-to-linked desktop binary |
| T | `cargo test --locked --offline -j1 --timings --lib --no-run --message-format=json` | T | How long to rebuild a single library test executable? |
| C | `cargo build --locked --offline -j1 --timings --bin gentle_cli` | U, E, M | Does a default CLI build pay for GUI-only edits? |
| H | `cargo build --locked --offline -j1 --timings --no-default-features --bin gentle_cli` | U, E, M | Does disabling desktop defaults isolate those edits? |

Run G first, then T, C and H as space permits. **Pilot only:** budget 10
Cargo invocations for G, 6 for T and 10 each for C and H, plus one direct
test. These include four cold builds in total. If that is too expensive,
return G first. Finish one series and save its evidence before allocating
the next. Only your own disposable series outputs may be retired to free
space. If an option is unsupported, report the exact error;
agree on any instrumentation change rather than mixing unlike samples.
The CLI comparison is C versus H, not G versus H. T is a different profile.
Do not start a full workspace test or substitute `cargo check` for a link.

### Exact reversible edits

| ID | Path | Replace this literal | With |
| --- | --- | --- | --- |
| U | `src/app/bench_calculator_ui.rs` | `ui.button("Calculate").clicked()` | `ui.button("Calculate now").clicked()` |
| E | `src/engine/analysis/gene_expression_map.rs` | `"Supply either comparison or reports, not both"` | `"Supply comparison or reports, but not both"` |
| M | `docs/gui/rna-read-panel.md` | `For an existing report see [Saved read ends and pileup]` | `For a saved report see [Saved read ends and pileup]` |
| T | `src/app/help_manual.rs` | `assert!(book.markdown.contains("Keep this example."));` | `assert!(book.markdown.contains("Keep this example."), "Example missing");` |

U changes only a button label, E only a compiled engine error string, M only
a chapter (not the generated index or catalog), and T only the assertion
diagnostic in a unit test. Do not run any modified product on real data.
Use actual content changes, not a timestamp touch. Do not backdate files.

### Protocol for each series

1. **Cold:** execute the series command once with empty private outputs.
   Cold means Cargo outputs, not the OS page cache or dependency downloads.
   Report this single observation as diagnostic only.
2. **No-op:** run the identical command three more times with no changes.
   Verify no unexpected compilation. If continuously dirty, keep the evidence,
   diagnose separately and stop that series before measuring edits.
3. **Warm edit:** with the unmodified baseline already built, apply one edit,
   verify its diff and execute the same command. Save the result. Restore
   original bytes, then run the same command again to rebuild the baseline.
   Log this reverse transition separately; **do not** count it as a forward
   sample. Check that the unmodified inputs are warm again before another edit.
4. Collect **one** forward sample per edit, in order `U E M` for G/C/H and
   just `T` for the library test. These are diagnostic observations, not
   performance verdicts. Keep failures and anomalies; do not silently
   retry or drop them.
   A fresh H result after U or M is an expected possibility, not a failed run;
   E should exercise shared code. Check dependency metadata if it does not.
5. **T only:** on each forward build find the actual library test executable
   in that invocation's Cargo JSON `compiler-artifact` record (root package,
   library target `gentle`, test profile, non-null executable). Do not guess
   a path. Run that executable from the checkout separately with
   `--exact app::help_manual::tests::manual_index_preserves_searchable_sections_after_legacy_links --test-threads=1`.
   Set `RUST_MIN_STACK=16777216` explicitly for this direct invocation.
   Require exit 0 and exactly one passed, not zero or ignored. Time it
   separately before restoring T. Report build, execution and combined time.
   The filter does not reduce which library tests are compiled.

## Return to Steffen

- One table per series: phase/edit, completed/attempted, individual wall
  seconds (median and range for repeats), largest compiler RSS, process-tree RSS, linker
  RSS if observed, peak disk occupancy and end-size delta. Include no-op
  and restore rows separately. Record artifact sizes without double-counting
  hard links. For H, also show whether a GUI unit or chapter was an input.
- Retain per-invocation commands, timestamps, exit status, wall/user/system
  times, stdout/stderr, Cargo timings HTML copied before the next invocation,
  test JSON and exact result, rebuilt units, edits and checksums, disk and
  memory samples, host description and tool versions. Supply a redacted
  manifest and accessible evidence location, not binaries or target trees.
- Time the child command with a monotonic clock. For memory, sample its
  descendants, including actual linker/driver processes; note sampling
  interval and shared-page double counting. Keep build and link attribution
  separate. Cargo unit timings are not standalone linker timings; do not
  add overlapping intervals. If using `scripts/release_build_monitor.py`,
  its polling and shutdown can distort short runs and its RSS summaries
  do not isolate the linker. Use it only as a separate diagnostic where
  appropriate. Mark unobserved metrics unavailable, never zero.
- Name the biggest observed wait in seconds, explain what rebuilt, and
  recommend **one** smallest follow-up with a counterexample that would
  change your mind. Distinguish Linux evidence from macOS/Windows and
  development builds from package or runtime acceptance. Stop and report;
  no code change or follow-up experiment is authorized.
