# Evidence-Bound Reporting

Status as of 2026-12-26. The [four owner decisions](decisions.md#preserve-evidence-and-withhold-unsupported-conclusions)
are settled. E0 and the E1 panel changes await execution checks. The remaining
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
local to the replacement list. Its four engine regressions remain unrun.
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
are unrun. No local Rust build, test or `cargo check` was performed.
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

Inventory each actual save, reopen and apply route before adding storage.
Reuse an existing source binding where sufficient. Specify the stable source
identity, representation and digest of the sequence, topology and only the
other inputs that affect the result. Distinguish changed, unavailable and
never bound. A sequence ID alone cannot detect replacement; identical bases
alone do not authorize a different object.

Recheck in the shared engine against the state being committed, not only
when opening the preview. Keep existing session and approval guards. A stale
or unbound record may be inspected; require a fresh, explicitly reviewed
result before reuse. Never fill a historical gap from the current project.
Keep new independent requests distinct from replay. If an existing contract
cannot carry the binding, stop for a versioning and migration review.

Acceptance: unchanged reuse, same ID with edited content, different ID with
identical content, changed dependencies, missing or legacy input, and change
between preview and commit. Refusal must not create output, history entries
or approvals. Cosmetic changes alone must not alter the content binding.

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
