# Evidence-Bound Reporting

Status: implementation proposal, 2026-12-24. The [four owner decisions](decisions.md#preserve-evidence-and-withhold-unsupported-conclusions)
are settled. The order and implementation below are for [read-only review](evidence_bound_reporting_claude_review_prompt.md).
This is not a test receipt, a release gate or an instruction to start a build.

## What users should see

| Situation | Keep visible | Do not imply or permit |
| --- | --- | --- |
| A calculation is valid but a required observation is missing | Calculation, source, missing observation and affected conclusion | A measured outcome, a negative result, or an action requiring that observation |
| A model applies under stated assumptions | Estimate, model, reference and relevant limitation alongside the value | A measurement or a claim outside that scope |
| A saved input changed, disappeared or cannot be verified | Original report, original identity if known, reason it is historical | Substituting today's sequence or applying the old review |
| A result list was shortened | For example, "Showing 5 of 12" or "5 shown; additional rows omitted" | An invented total, an exhaustive search, or truncation of unrelated lists |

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

Subject to owner review. Before E1, reject `max_candidates: 0` for enabled
marker searches and copy the selected marker's caveats to the report with
its enzyme and one-based position. Keep the originals in the plan and the
disclosure local to the replacement list. No v1 fields or statuses change.
The separate zero-distance policy (`max_distance_from_snp_bp`) remains open.

### E1. Visible limits without a format change

Start with read-only presentation of existing evidence. Trace a result from
the [producer](../src/engine/analysis/site_directed_mutagenesis.rs) through
[selection](../src/engine.rs) and [OpResult](../src/engine/protocol.rs) to
the specialist, cartoon and existing machine outputs. Use a shared, transient
projection only where consumers would otherwise duplicate interpretation.

- Put the estimate's model, reference and key limitation at the point of use.
  Keep the full explanation accessible. If missing, report that rather than
  reconstructing historical assumptions from current defaults.
- Use the v1 notice reader for each of the main, nested and replacement
  lists. Preserve unrelated warnings. Replace the disclosure with the list,
  not with its parent. Filtered or paged views state their own visible count
  separately from producer omissions and search coverage.
- Acceptance: below, exactly at and above the limit; legacy silence; one
  truncated child among complete siblings; switching the displayed list in
  both directions. Check the full result envelope and what users see, not
  just the helper. No report rewrite, project mutation or change in ranking.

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
