# Roadmap 8: inventory review gate (proposal only)

Baseline: 8b110a40df55ab82eae49cf026ac31c90905b0c4. See
[Stage 1](synthetic_biology_integration_plan.md#stage-1--sequence-bound-origami)
and [inspector](gui/dna-nanostructure-inspector.md). No authorization for
scientific computation, procurement or physical work. Do not start implementation
until the association acceptance record and the following contract are reviewed.

## Scope confirmed on 2026-12-29

Apply the [existing association decision](decisions.md#dna-nanostructure-import-is-read-only-and-loss-aware)
(paragraph beginning “An approved scaffold association”). Explicit selection,
immutable reviewed evidence and no implicit active association are existing
constraints, not new decisions. The following projection and display rules
refine them. This document is for review only, not an implementation.

## Existing and missing

The protocol already owns source identities, strand and domain records,
sequence state, scaffold segment previews, issues and loss-aware stored
associations. Review is distinct from persistence. A design strand is not
evidence of a physical oligo. No portable, versioned inventory with per-field
provenance and an explicit unresolved-domain ledger was identified here.

## Proposed read-only contract

One engine projection, serialized by gentle-protocol; CLI, MCP, GUI and
exports consume the same payload. No new persistence path. Input: an explicit
project and association ID plus expected approval digest. Neither name, M13,
length nor list order is a selection policy.

- Envelope: schema/version, association ID, approved preview digest, design
  content identity and format, source revision and project sequence identity,
  orientation, coordinate convention, start and engine version. Preserve
  separate original-source and converted-artifact identities when available.
- Identity state: current, stale or unverifiable. Revalidate before current
  use. Missing source is not equality. Keep old reviewed evidence immutable;
  changing an identity needs a new review, never automatic replacement.
- Rows: stable source strand ID and original ordinal; role and domain references;
  physical 5-prime to 3-prime order if explicitly available. Distinguish
  source order from display order. Never merge repeated strands by sequence.
  Do not assign ambiguous roles. Preserve unresolved candidates separately.
- Each value: imported (artifact digest and field path), derived (versioned
  method, inputs, assumptions) or unavailable (reason and source reference).
  No new derivation in this slice. Unknown is not an empty string, zero or
  inferred complement. Conflicting records retain both origins.
- Unresolved rows: stable strand/domain reference, reason code, affected
  field, severity and source issue. Include partial routes, conversion loss,
  ambiguous roles and unsupported features. Never reconstruct lost information.
- An inventory is neither stock nor an order. Procurement, predictions and
  observations are separate records linked by identity, not status upgrades.

## Acceptance criteria before any later extension

1. Same approved input yields the same ordered rows across engine, CLI and MCP;
   GUI counts and unresolved reasons agree after save/reopen.
2. Missing association, changed design, sequence, orientation or start cannot
   yield a current inventory. Old evidence remains inspectable and unchanged.
3. Lossy input retains all original losses and unavailable fields. A duplicate
   strand and a partial domain remain separately auditable.
4. No automatic selection, silent mutation, ordering side effects or claims
   of observed assembly. Old projects still open without inventory metadata.

## 2D demonstrator evidence inventory

Scope: integration plan, inspector, two-helix fixture and association reports
at the baseline above. This is not a survey of private experimental notebooks.

- Intent: a planar carrier and aptamer/protein addressing are described in the
  plan. No experiment-specific design release is established by that plan.
- Prediction: fixture geometry and sequence compatibility concern the synthetic
  example only. No validated cargo-distance or functional prediction identified.
- Observed assembly: no linked measurement of folding, purity or aggregation.
- Occupancy: no measured fraction or stoichiometry linked to a sample.
- Arrangement: no measured positions or distance uncertainties. CAD coordinates
  do not measure molecular location or attachment orientation.
- Function: no linked activity, affinity or controlled functional comparison.
  Neither proximity nor occupancy establishes substrate channeling.

Verdict: ready as a software evidence-boundary example, not a measured
demonstrator. Missing measurements are unknown, not negative results.

## Review contract: historical evidence and current status

The inventory is a read-only projection of already available data. No second
store, inferred default, automatic selection of a sole record, or write on
read. Without an explicit association ID, list choices only. An unknown ID
cannot fall back to another record. An absent store means no recorded approval.

| Evidence available at read time | Display | Current confirmation |
| --- | --- | --- |
| All required identities rechecked and matching | Current | Only for this reviewed scope |
| At least one known change | Stale | No |
| Missing or unreadable source, no known change | Unverifiable | No |

If both conditions occur, show stale and retain the separate unavailable-source
reason. Keep the original reviewed report readable in both historical states.
Do not update its stored digest, repair losses or silently approve new inputs.
A review of changed inputs is a separate explicit action.

## Identity and parity

Compare the reviewed inputs, approved preview digest and scientific report
for content identity. Compare storage provenance separately. An operation ID
is local to its operation history. A different persisted operation ID may
change the association checksum without a scientific parity failure. Never
strip provenance from the stored record. With equivalent histories require
full-record equality, as in the [acceptance record](origami-acceptance.md).

## Evidence and tutorial boundary

No linked experimental data identified in this repository review. Leave
sample, assay and measurement references unassigned; do not generate examples
that could be mistaken for observations. Native GUI acceptance remains open.

Keep the same target image twice in the tutorial comparison. Ask: *What can
we actually infer about the history of a finished product from the product
itself?* Label each illustration as a native GENtle export with provenance
or a didactic sketch. Neither is evidence of physical assembly. A screenshot
is evidence of a particular interface state, not a measured outcome.
