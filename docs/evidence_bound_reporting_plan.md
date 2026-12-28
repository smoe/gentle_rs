# Evidence-Bound Reporting

Status as of 2026-12-28. The [four owner decisions](decisions.md#preserve-evidence-and-withhold-unsupported-conclusions)
are settled. Verify E0, E1 and E2.0 together on one revision. The remaining
slices are proposals for [read-only review](evidence_bound_reporting_claude_review_prompt.md).
This is not a test receipt, a release gate or an instruction to start a build.

## What users should see

| Situation | Keep visible | Do not imply or permit |
| --- | --- | --- |
| A calculation is valid but a required observation is missing | Calculation, source, missing observation and affected conclusion | A measured outcome, a negative result, or an action requiring that observation |
| A model applies under stated assumptions | Estimate, model, reference and relevant limitation alongside the value | A measurement or a claim outside that scope |
| A saved input changed, disappeared or cannot be verified | Original report, original identity if known, reason it is historical | Substituting today's sequence or applying the old review |
| A candidate list has a reporting limit | Number of rows shown, limit when echoed or known from the preview, and any reported omissions on that list | A total derived from the limit, completeness from silence, or truncation of unrelated lists |

These conditions can coexist. For example, a historical estimate can still
have a valid model description and an incomplete list. Preserve all three
facts. Successful execution is not a scientific verdict. A missing required
input for the calculation itself remains an error, not a partial success.

## Starting point

Source baseline: `3db86c07`. Recheck before implementation. Use the existing
[plasmid report](whole_plasmid_site_directed_mutagenesis_plan.md) as the first
consumer; do not broaden its biological scope. Reuse typed report fields,
not the wording of a label, an agent response or a warning. A
[presentation descriptor](claim_evidence_current_model_audit.md#stage-1-descriptor-boundary)
can describe a role; it cannot establish a result or authorize an action.

- [Portable v1](../crates/gentle-protocol/src/site_directed_mutagenesis.rs)
  has strict records, model and limitation fields, and list-local
  `CandidateListDisclosure::{Truncated, NotReported}`. Its output digest
  does not bind the input. Preserve D1 names, absent optional fields and
  legacy round trips. Do not silently add keys to a strict v1 reader.
- The [specialist](../src/app/site_directed_mutagenesis_ui.rs) checks the
  preview revision and signature. These are useful session guards, not a
  portable proof of the original input. Warnings after a table and a collapsed
  nonclaims section alone do not qualify a value seen in isolation.

## Implementation order

### E0. Repair the engine report before presentation

E0 (`26add375`) rejects `max_candidates: 0` for enabled marker searches
and copies the selected marker's caveats to the report with its enzyme and
one-based position. The originals stay in the plan and the disclosure stays
local to the replacement list. Earlier CI on `91684dc2` was reported green
for E0; this is not verification of the integrated E2.0 baseline.
The separate zero-distance policy (`max_distance_from_snp_bp`) remains open.

### E1. Visible limits without a format change

The [producer](../src/engine/analysis/site_directed_mutagenesis.rs) does not
report a total before truncation. The marker plan echoes `max_candidates`.
The report does not echo the request's `candidate_limit`. The GUI retains
that limit with its preview. A v1 notice reports omissions
on its own list. A full last row alone says nothing about omissions.

The [specialist](../src/app/site_directed_mutagenesis_ui.rs) presents warnings
and nonclaims in report order before the details, including the reference for
the estimate. Each displayed Tm carries the report's model and generic fallback
description when supplied. The panel makes no per-pair method inference.
It reads `CandidateListDisclosure` independently for the current primer list,
the marker plan and each marker's combined pairs. Showing only the best
combined pair is distinct from the producer omitting rows.

Seven GUI regressions cover the rendered text, including short primers,
warning order, below-limit, exact-limit and truncated lists, sibling
isolation and the retained preview limit. They and the four E0 regressions
remain unrun on the E2.0 changes. No local Rust checks are authorized here.
Full envelope checks, switching the replacement list in both directions
and cartoon parity remain separate verification work.

Open owner questions:

- Should a versioned additive field identify the Tm method per primer pair,
  following the `mutation_offsets_0based` precedent?
- Should a future report echo `candidate_limit` for readers without the request?
- For E3, should the generic restriction routes carry the methylation caveat?
  The [current decision](decisions.md#methylation-markers-are-not-cleavage-evidence)
  distinguishes the local refusal from those routes.

### E2. Verify saved inputs before reuse

**Source review:** E2.1–E2.4 proposed on `78286e37`; inventory rechecked on
`92eca0bb` against the E2.0 baseline `c31579a0`. Apply
[rule 2](decisions.md#preserve-evidence-and-withhold-unsupported-conclusions)
to the plasmid specialist first. Distinguish a fresh request, an in-session
preview and reuse of an earlier review. Do not infer identity from a sequence
ID alone, or authorization from identical bases. No new storage in E2.0.

#### E2.0. Use consistent evidence within one evaluation

- Read the runtime restriction catalog once if marker lookup or diagnostics
  need it, and not at all otherwise. Use the same definitions for lookup and
  both comparisons. A missing file is normal. If an installed file cannot be
  used, name it and the classified reason once in report warnings, alongside
  the fact that the built-in catalog was used. Never expose OS or parser text.
- **Settled by the owner, 2026-12-28:** changes to the runtime file take
  effect at the next evaluation without restarting GENtle. No process cache.
  Preview and apply are **separate evaluations**. A change between them is
  not detected by E2.0. Comparing their effective definitions belongs to E2.2.
- Reuse the [M11a input check](whole_plasmid_site_directed_mutagenesis_plan.md#follow-up-review-2026-12-26-macos-arm64).
  Capture the digest under the same read guard as the preview. Send that
  captured value at apply; never substitute a digest of the current template.
  Show the engine's refusal reason. Reject an explicit marker selection
  without `expected_template_sha256` in shared preflight before reconciliation
  or operation-ID allocation. Fresh requests without a selection may omit it.
- The pin covers uppercase stored forward bases only: no header, newline,
  rotation or reverse complementation. It does **not** bind topology, CDS
  annotations, catalog, project or object identity. The report's
  `expected_sequence_sha256` describes the predicted output, not the input.
  Neither hash establishes review or approval.

Author isolated regressions for catalog reuse, classified fallback and
disclosure, wire refusal and state neutrality, unpinned compatibility, and
rendered refusal after replacement under an unchanged revision. Verification
on the integrated revision, including E0 and E1, is delegated.

#### E2.1. Protect the current preview

| Route | Evidence available | Remaining boundary |
| --- | --- | --- |
| [Specialist](../src/app/site_directed_mutagenesis_ui.rs) | The same draft can retain its report, signature, limit and revision. E2.0 adds a session-only input pin. | Recheck the reviewed inputs when applying. Keep the edit, revision and duplicate-submit guards. |
| [Project save and load](../src/app.rs) | `save_project_to_file` writes [ProjectState](../src/engine.rs). The derived sequence and lineage survive. Loading resets the specialist. | There is no dedicated saved QuikChange preview here. Opening a project must never reconstruct one from the derived sequence. Undo and redo restore session checkpoints. |
| [Journal and run-bundle export](../src/engine/state/sequence_ops.rs) | A journal row pairs the operation with its [result](../src/engine/protocol.rs). The export includes selected rows, plus export-time state. | The original pin can be absent. Neither later state nor the v1 output digest proves the original inputs. No direct saved-report apply route was found. |
| [Shell operations, workflows and macros](../src/engine_shell.rs) and [stored agent plans](../src/agent_execution.rs) | These can supply executable requests, including JSON from files. | A file, macro or confirmation alone conveys no prior scientific review. Preserve ordinary fresh requests and their existing checks. Require explicit typed intent for reviewed reuse. |
| [GUI workflow runner](../src/main_area_dna.rs#L7924-L7948) | Parses a JSON array of operations directly, outside the specialist. | Shared preflight rejects unpinned selections only; the runner does not attest review and earlier successful steps can remain. |
| [MCP operation](../src/mcp_server.rs#L3649) | Deserializes the caller's operation directly. | Confirmation is not proof of the preview inputs. The same selection rule applies; ordinary requests may remain unpinned. |

Bind the source ID and session owner to the preview and recheck them with
the revision under the apply write guard. Preserve the explicit SNP-only choice.
Refuse an unresolved marker selection rather than silently dropping it.
Keep the original report readable after a failed check, require new review
before retrying, and never retry without the pin. Verify the journal contains
the captured digest and that project replacement at the same revision cannot
authorize apply. This still does not compare the external dependencies.

#### E2.2. Compare all inputs that determine the reviewed result

Build a typed, in-memory comparison in the shared engine before choosing a
storage format. Reuse the planner's resolved inputs for both verification
and calculation. Keep separate reasons for differences in these groups.

- **Source.** Verify the original sequence ID, its project and object identity,
  forward digest and topology. The [Gibson precedent](../src/gibson_planning/product_origins.rs)
  pairs ID, lineage node and digest. [Node IDs](../src/engine/state/lineage_containers.rs)
  are local counters and may be reconstructed. Engine instance IDs expire
  on reload. Never infer continuity from a path, matching bases or a newly
  reconciled node.
- **Request.** Retain the requested substitution, effective constraints
  including limits, diagnostic names, marker policy and exact selection
  (including no marker). Keep output naming and execution approval separate
  from scientific equivalence. A rank or GUI signature cannot identify a
  reviewed candidate.
- **Dependencies.** Capture the [planner's](../src/engine/analysis/site_directed_mutagenesis.rs)
  relevant CDS spans, strand, frame, labels, unresolved or competing overlaps
  and effective translation tables, including overlaps at potential marker
  positions. Include the model and algorithm versions and the enzyme definitions
  actually used, including recognition and relevant cut geometry. Resolve the
  [runtime catalogue](../src/enzymes.rs) once per evaluation as in E2.0,
  then compare those inputs across evaluations. Detect changed defaults or fallback
  affecting those definitions. Ignore unrelated catalogue rows and display
  settings. Identify copied annotations and settings separately if the review
  also covers the materialized record.

Use [canonical JSON and SHA-256](../src/digest_utils.rs) over a versioned
projection with explicit defaults. Preserve meaningful array order. Exclude
timestamps, viewport state and unrelated metadata. Bind the exact reviewed
request, selection and report together so a substituted report cannot borrow
another review. A digest establishes neither authorship nor permission.

Return a typed, read-only assessment distinguishing matching inputs, changed
inputs, unavailable evidence, legacy records with no binding, and invalid or
unsupported bindings. Preserve the original report, recorded identity and
limitations. Show the historical status and reason beside the affected result.
Only a match can proceed to existing approval checks. For every other outcome,
offer a separate fresh preview once inputs are available. Never backfill
missing historical facts or transfer a previous approval.

#### E2.3. Decide persistence before enabling reviewed reuse

**Owner decision required before changing a format.** Which object should
reopen for review, a project-local design or a portable export? What stable
identity survives save-as, copying or reimport? Until that identity is
defined, keep cross-session evidence historical. Do not create a new store
for an assumed reader.

For the chosen route, review a distinct versioned record and apply contract
with migration and old-reader tests. Keep [strict v1 reports](../crates/gentle-protocol/src/site_directed_mutagenesis.rs)
unchanged. Older operation and workflow readers can discard extra fields,
including siblings of `workflow`. Choose a shape they cannot execute as
an ordinary request. Check decoding and re-encoding through the
[managed command path](../src/command_execution/rna_artifacts.rs) too.
Never downgrade a reviewed request into an executable unbound operation.
Preserve legacy inspection and the optional pin for fresh requests without a selection.

#### E2.4. Enforce at commit and verify

Recheck the recorded binding on inspection and again inside shared preflight
against the state being committed, before index repair or operation-ID
allocation. Commit only the result of that validated evaluation. For
[detached work](../src/command_execution.rs), retain owner, structure,
journal and cancellation checks. Revalidate external dependencies at live
publication or decline reviewed reuse on that route. Keep unsupported
wrappers closed until they preserve both the binding and refusal guarantees.
Ordinary workflows can retain successful earlier steps and macros can record
failed attempts. Preserve their existing semantics.

| Regression group | Required observation |
| --- | --- |
| Live preview | Unchanged input applies once. Reject a duplicate submission. Separately change a base outside the edit, then test a different starting base at the edited position with the same predicted output. Both changes under the original ID must block apply. |
| Identity and dependencies | Refuse a different ID with identical bases, a replaced object, missing source, topology change, altered CDS context, changed enzyme definition or changed selection. A cosmetic edit leaves the content comparison unchanged even if the session revision guard requires preview again. |
| Persistence and adapters | Round-trip the chosen record, verify unchanged reuse, reopen in another project with colliding IDs, swap reports and exercise missing, malformed and unknown versions. Verify legacy v1 round trips, ordinary unpinned requests and rejection of unsupported reviewed requests through direct and wrapped routes. |
| Commit race | Inject a change after inspection and before apply, and after detached evaluation before publication. Prove the checked snapshot supplied the result. |

Extend [the refusal tests](../src/engine/tests.rs) using synthetic inputs,
missing indexes and pending redo. Compare project data, lineage, containers,
dirty state, all revisions, operation counter, journal, undo/redo and approvals
before and after inspection or refusal. Create no output or file. Check the
actual GUI message and retained report, successful lineage and undo, then
rerun E0/E1 and the relevant adapter and serialization tests on one recorded
revision. Report unrun routes and platforms explicitly.

### E3. Enforce D3 per conclusion

For each claim, document the required evidence, source fields and affected
actions. The engine returns the supported result and the specific reason
for withholding a dependent conclusion. Keep independent results available.
Preserve stricter existing refusals. Do not implement authorization by
parsing prose or disabling a GUI button alone.

Acceptance: sufficient, limited, absent, conflicting and stale evidence;
an unavailable conclusion beside a supported one; direct requests bypassing
the GUI; and a warning acknowledgement that cannot turn unknown into pass.
Use synthetic records. Enzyme-specific classifications, catalogue placement
and scientific model changes require separate review.

### E4. Check parity and extend only on evidence

For each slice compare the same report across supported GUI, export, CLI,
MCP, script and Agent Assistant routes. A shortened agent response must
retain material limitations and identify its source. Do not add a new
command just to fill a matrix cell. Keep unsupported routes explicit.
Verify that inspection leaves project bytes, revisions, dirty state, journal
and undo/redo unchanged. Then review a second existing consumer, such as a
saved sequencing assessment, before generalizing any shared representation.

The Main thread owns builds, tests and acceptance. Reuse its exact-source
receipts; record missing checks separately for serialization, engine behavior,
adapter parity, native interaction and scientific review. An earlier protocol
pass does not verify the enclosing API or GUI. No universal claim schema,
new provider calls, scientific defaults or release changes are proposed.
