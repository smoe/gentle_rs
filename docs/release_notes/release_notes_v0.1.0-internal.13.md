# GENtle `v0.1.0-internal.13` Release Notes

Status: published prerelease at `42b92fae` with incomplete native packaging;
see [publication evidence](#publication-evidence). The preparation record
below followed the owner-published
[`.12` prerelease](release_notes_v0.1.0-internal.12.md#publication-evidence)
at `5e6201a69a599cba87491c86cfd7311cb6fee173` on 2026-10-13.
**Release aim (owner, 2026-10-15):** review early containers, pools, arrangements,
racks/plates and 3D exports; finish minimal provider-neutral protein-expression
drafts and explicit collection-to-storage projection, each with a tutorial.
The preparation record does not establish exact-candidate acceptance.
The thin expression inspector is a stretch goal; ranking and broad storage
expansion remain later work. Native latency, real-reference primer-import
performance, profile comparisons, live-agent and the historical scientific
ledgers carry forward as non-blocking work, not waived or completed checks.

Release blockers are green Windows, macOS and full Linux CI; build-only native
installers/container with extracted-package smokes; Glen's rollover, version,
tutorial and readiness verdict; and owner approval, all at one selected source.
Owner clarification 2026-11-23: manual Windows GUI acceptance is not required
for release. Windows CI (including automated GUI tests), all three native
packages and extracted-package smokes remain mandatory. Pending/failed manual
Windows GUI reviews stay visible without being marked passed.
Try `package-opt2` first; if hosted builds fail, select a new candidate containing
the separately prepared `package-opt1` fallback and repeat the gates.

## Publication Evidence

The [owner-published prerelease](https://github.com/smoe/gentle_rs/releases/tag/v0.1.0-internal.13)
was published on 2026-11-25 at 13:57:22 UTC. Its tag points to
`42b92faefab6180bc1adc69aaeb0f1c3077435f5`.

- [Container run 45628864986](https://github.com/smoe/gentle_rs/actions/runs/45628864986)
  passed its build check and published the headless GHCR image.
- [Installer run 45628857779](https://github.com/smoe/gentle_rs/actions/runs/45628857779)
  passed the macOS and Windows package smokes, but the Linux build was
  interrupted by runner shutdown. Aggregate package validation and native
  publication were skipped. The prerelease had no attached assets when
  checked on 2026-12-01.

The `.14` development rollover does not close `.13` recovery or backfill any
acceptance gate. Keep the tag, original run results and source-bound receipts
unchanged.

## Changes Since Internal.12

Verification below is bounded to the 2026-10-15 preparation session, not a
release verdict. The [early-feature audit](../audits/early_feature_review_20261015.md)
and [preparation handoff](../internal_13_preparation_handoff.md) retain details.

### A: Early Features And Physical Exports

- Review the .2-.9 containers, pools/aliquots, arrangements/gels, racks/plates,
  cloning, cartoons, dotplots, sequencing confirmation, guides and expert views.
  Source routes, tests and tutorial coverage remain connected; no inspected
  family was orphaned. Native interaction and Rust acceptance remain pending.
- Correct OpenSCAD rack/plate cutters that left a cap above the wells. Preserve
  dimensions and slot centres; synchronize all three reference SCAD examples.
  Six before/after OpenSCAD renders exit 0 at 1000 x 750; two offline semantic
  checks pass. Fresh engine exports and the new all-template Rust regression
  remain unrun. Geometry is a draft, not qualified fabrication or physical stock.
- Document cell-culture templates, non-embossed labels and current fillet/label
  recess limitations rather than implying print readiness. Glen's native checks
  include rack drag/drop, label scale and normal-size 3D inspection.

### B: Provider-Neutral Expression Review

- Generate a review-only neutral draft from a stored product and eight explicitly
  reviewed requirement topics. Keep product/CDS provenance, unresolved questions
  and conservative readiness/quote eligibility visible. A provider is never
  inferred; a GeneArt projection requires explicit selection and local permission.
- Make [tutorial 09.03](../tutorial/09-03_protein_expression_handoff_cli.md)
  self-contained with an offline synthetic coding-product starter and clearly
  labelled review-only requirements. Shared CLI/Shell and model-free MCP paths
  have authored tests, not executed Rust evidence. Python source checks pass
  with optional real-binary cases skipped.
- Keep the walkthrough manual/hybrid: its starter is an executable engine
  workflow, but the draft is a shared-shell report, not a workflow operation.
  No thin inspector, chassis/provider ranking, provider contact or ordering ships
  in this slice. User-supplied review fixtures are not real-project consent.

### C: Explicit Set-To-Storage Projection

- Add `CreateGeneSetArrangement` on existing reviewed `op` routes. A complete
  resolved set plus one explicit exclusive-singleton tube binding per member
  creates an ordered serial arrangement and linked default storage rack.
  Require physical-placement intent, a fresh ID and 1..24 members; retain the
  logical set, source tubes, content snapshots and arrangement/rack links.
- Reuse the existing small-tube template, labels, isometric and SCAD exporters.
  [Tutorial 03.10](../tutorial/03-10_gene_set_storage_projection.md) supplies a
  synthetic starter and manual/hybrid path. No pooling, cloning, freezer-box
  template, automatic stock inference or dedicated GUI mapper is added.
- Four Rust regressions and offline source/tutorial checks are authored.
  Tutorial discovery/source registration and LF/CRLF coverage are in place;
  opt-in CLI replay for both starters is wired into platform CI. Rust execution,
  generator freshness, actual fresh exports and their OpenSCAD render remain
  Glen/CI prerequisites, not accepted output. GUI Shell and existing generic
  MCP operations reuse the shared contract and its approval boundary.

### Post-.12 Repairs And Build Preparation

- Help links now follow relative tutorial chapters in-app; promoter actions wrap
  within the visible area. These are source changes, not new native acceptance.
- Retain XML text-backing normalization, compiler-policy centralization, explicit
  fixture/worker stacks, and the owner's completed dependency/lock refresh at
  their actual evidence boundaries. Focused Linux dbSNP verification passes
  12/12 at `6b7109db`; it is not a Windows or full-suite pass at this candidate.
- The owner-requested `pin-ubuntu-2404` integration pins ten formerly rolling
  jobs to Ubuntu 24.04; its hosted verification remains pending. The separate
  `package-opt1-fallback` remains **unmerged** and main keeps opt2. Publish the
  integrated source before candidate selection; select opt1 only after hosted
  opt2 failure and repeat gates at the new source. No push ran during integration.

## Development Baseline

- The version rollover itself changes only application/workspace metadata and release
  projections. Dependencies, `package-opt1`, `bench-audit`, `release-fast` and
  the independent `gentle-sequence-design` version remain unchanged.
- Main already contains post-tag read-only primer-panel specificity-matrix
  inspection (`dee6033d`, merged through `a76b8418`) and opt-in import-phase
  diagnostics (`52908b2f`), with subsequent fixture/identity repairs. These are
  `.13` development content, not features of the released `.12` packages.
- Diagnostics are not a demonstrated performance repair. Current-source CI,
  real-reference measurements and native acceptance retain distinct scopes.

## Next Bounded Optimization Step

The owner's 2026-10-13 request selects `package-opt2` for future native/container
builds, raising only opt-level 1 to 2. `package-opt1` remains unchanged for
comparisons. Keep LTO off, 256 codegen units, assertions/overflow checks on,
unwinding, no stripping, incremental/debug off, one build job and unoptimized
helpers. Build paths, archive suffixes and receipts name `package-opt2`.
No dependency or application behavior changes. Exact-source package builds,
extracted smokes and measured resource/runtime comparison remain not-run;
no speedup, native acceptance, push or dispatch follows from implementation.

## Non-Blocking Carry-Forward

These checks retain their scientific/native scope but do not block `.13` under
the owner's 2026-10-15 decision. The release blockers are in the table below.

1. Validate S6 cold/warm startup and first use after lazy help discovery using
   the [latency plan](../dna_feature_rendering_latency_plan.md). CPU checkpoints
   and headless frame tests do not measure native presentation latency.
2. Have Glen compare `dev`, `package-opt1` and `package-opt2` at one SHA/toolchain/host: build
   resources, repeated startup, PATZ1 open/resize and unchanged UI/export output.
   Successful `.12` hosted packaging does not establish a speedup.
3. Resolve the [real-reference primer-import performance block](../glen_post_blast_import_phase_trace.md)
   from bounded phase/CPU evidence, preserving terminal rules, HSP coverage,
   reference bindings, fingerprints and atomicity. Do not infer biological
   failure from a timeout or authorize panel fan-out before this prerequisite.
4. Complete the [remaining native/human tutorial checks](../glen_final_candidate_execution_handoff.md#remaining-native-and-human-checks),
   independent extracted-package review, 08.04 host-policy prerequisites and
   live-agent work only at an explicitly authorized source and host.
5. Keep FLNA native orientation/readability, historical-release and experimental
   checks pending. The human teaching-exon choice and transcript-version label
   addendum are already recorded; do not reopen them or activate the draft.
6. Preserve the separate `.10`/`.11` scientific ledgers. New checks at a new
   SHA do not backfill acceptance of those released artifacts.

## Internal.13 Acceptance Ledger

The pre-publication ledger below is retained as a historical checklist. Its
**Pending** rows are not replaced with passes by the tag or partial artifact
publication above. Record exact source, lockfile, toolchain,
profile, run URLs, binary/artifact hashes and reviewer in the final receipts.
All nine rows remain required. Only manual native Windows GUI acceptance is
non-blocking, including that portion of linked functional/native handoffs.
This does not waive automated Windows tests or any package check. See the
[owner clarification](../decisions.md#windows-gui-acceptance-is-not-a-release-gate).

Development evidence received 2026-11-09: Glen's [scoped pixel-guard return](../glen_next_verification_handoff.md#glen-pixel-guard-linux-return-and-release-inventory-2026-11-09)
passes seven tests and the locked test-target check at `01d42b71`.
Existing [CI run 42614359386](https://github.com/smoe/gentle_rs/actions/runs/42614359386)
passes Windows and full Linux workspace suites, headless, release safety and
the aggregate at that same source; macOS was skipped. These available receipts
do not select a candidate, close any table row automatically, certify native
GUI/packages/container, or authorize a dispatch/tag/publication. Preserve the
existing candidate procedure and do not repeat unrelated completed campaigns.

| Gate | Status | Required evidence | Evidence location | Verification / procedure (not executed here) | Responsible | Current gap |
| --- | --- | --- | --- | --- | --- | --- |
| Windows CI | Pending | Green at the selected candidate, not an earlier worker repair | Selected-SHA Actions run/job URL and full logs, linked here. | Complete [`ci.yml`](../../.github/workflows/ci.yml) `windows` job (`windows-latest`), including `cargo test -q --locked --workspace`; follow the [candidate procedure](../internal_13_preparation_handoff.md#owner-procedure). | CI; owner selects the candidate and authorizes release dispatches. | Candidate not selected; matching Windows verdict pending. Earlier source-bound results above remain historical evidence. |
| macOS CI | Pending | Same SHA; dispatch explicitly if the push sampled Linux | Selected-SHA Actions run/job URL and full logs, linked here. | Complete [`ci.yml`](../../.github/workflows/ci.yml) `macos` job (`macos-latest`), including `cargo test -q --locked --workspace`; [explicit dispatch](../internal_13_preparation_handoff.md#owner-procedure) if unsampled. | CI; owner authorizes the candidate/dispatch. | Candidate not selected; a matching macOS verdict is required, not an inferred runner architecture or an older pass. |
| Full Linux CI | Pending | Explicit `platform=linux` dispatch, not sampled/headless alone | Selected-SHA Actions run/job URL and full logs, linked here. | Complete [`ci.yml`](../../.github/workflows/ci.yml) `linux` job (`ubuntu-24.04`), including `cargo test --locked --workspace -j1`; [dispatch procedure](../internal_13_preparation_handoff.md#owner-procedure). | CI; owner authorizes the candidate/dispatch. | Candidate not selected; dedicated full-Linux receipt pending. The earlier passing source is not acceptance of a future candidate. |
| Native build-only packages | Pending | Three packages, exact-source receipts and extracted smokes | Actions installer artifacts with `*.build.json` receipts, `release-metadata-<SHA>` artifact and run URL. | [Build-only procedure](../release.md#build-only-candidate-verification) and [`release.yml`](../../.github/workflows/release.yml), with `package-opt2` and `publish=false`; retain all [extracted-package smokes](../release.md#smoke-checks-in-release-workflow), not just compilation. | CI builds/collects; owner authorizes dispatch. | Candidate not selected; matching three-platform archives, binary identities, hashes and extracted-smoke receipts pending. |
| Headless container build-only | Pending | Same source/profile, runtime-cli no-network smokes, no publication | Actions `container-evidence-<SHA>` artifact (`container-build.json`) and full run URL/logs. | [Build-only procedure](../release.md#build-only-candidate-verification) and complete [`container.yml`](../../.github/workflows/container.yml) `runtime-cli` build/smokes, with `package-opt2` and `publish=false`. | CI; owner authorizes dispatch. | Candidate not selected; matching image/build identity and no-network runtime/helper smoke receipt pending. Published `.12` evidence stays separate. |
| Rollover/version/tutorial/parity | Pending | Glen's external checks, starter replay and generator freshness | Glen's [delivery receipt](../internal_13_rollover_glen_handoff.md#delivery), with logs/hashes and a retained evidence location linked here or in the [return handoff](../glen_next_verification_handoff.md#how-to-return-results). | [Rollover commands](../internal_13_rollover_glen_handoff.md#required-checks-not-run-locally) and [generated follow-up](../internal_13_preparation_handoff.md#external-completion-before-candidate-selection), using same-source binaries and preserving historical baseline bytes. | Glen on an approved external host; owner supplies the selected source. | Candidate-bound version, starter, LF/CRLF, generator and parity receipts pending; an authored test or static policy check is not execution evidence. |
| A/B/C functional readiness | Pending | New Rust tests, both tutorial paths, fresh SCAD and native rack review | Glen's command/export/native-review receipt and artifact hashes, retained through the [return handoff](../glen_next_verification_handoff.md#how-to-return-results) and linked here. | [Focused checks and literal 09.03/03.10 replay](../internal_13_preparation_handoff.md#external-completion-before-candidate-selection), plus the [native early-feature checklist](../glen_final_candidate_execution_handoff.md#internal13-early-features); inspect freshly exported SCAD. | Glen; CI executes automated cases. | Selected-candidate integrated A/B/C and native review receipts pending; reference/template renders alone do not close this row. |
| Glen's release readiness verdict | Pending | Scoped verdict distinguishing blockers from carry-forward | Named, dated Glen verdict with source/lock/profile and supporting receipt links, retained through the [return handoff](../glen_next_verification_handoff.md#how-to-return-results) and linked here. | Human review under [owner procedure, step 7](../internal_13_preparation_handoff.md#owner-procedure); distinguish blockers, failures, not-run checks and non-blocking carry-forward. No command can substitute for the verdict. | Glen, returned through the owner. | Candidate not selected; corresponding scoped readiness verdict pending. Earlier scientific/native ledgers retain their own boundaries. |
| Owner tag/publication approval | Pending | Explicit approval after the preceding gates | Explicit owner decision naming the selected SHA/profile and supporting receipts, recorded or linked in this ledger. | Human approval after preceding gates; [candidate approval](../release.md#candidate-approval) and [tagged-release procedure](../release.md#standard-tagged-release) are instructions, not authorization. | Owner. | Candidate selection and final tag/publication approval remain open; this table authorizes neither. |

Follow the ordered [candidate procedure](../internal_13_preparation_handoff.md#owner-procedure),
including pushing the merged Ubuntu-pin tip before selecting the candidate.

## Verification Boundary

Normal [CI run 38432492850](https://github.com/smoe/gentle_rs/actions/runs/38432492850)
finished successfully at `8b6f8186c81636491dadb446e94ca68429ba0860`, final update
2026-10-13 19:05:33 UTC. Windows, macOS, headless CLI/MCP, release safety and
the selected-platform gate passed; full Linux and optional audit jobs skipped.
This resolves that repaired-fixture run, not later main `024ed6c0` or this
rollover. See the [dated audit update](../glen_audit_followups_20261008.md#repaired-source-audit-authorization-at-8b6f8186).

Local Rust execution is prohibited for this session. `cargo metadata`, the
Rust version guard, Cargo check/build/test and a freshly built tutorial replay
are **not run**. The [rollover handoff](../internal_13_rollover_glen_handoff.md)
names the required external commands and receipt boundaries. Historical `.11`
tutorial bytes/hashes remain intact; do not regenerate merely to print `.13`.

All existing tags/assets stay unchanged. This record triggers no push,
workflow dispatch, benchmark run or publication.
