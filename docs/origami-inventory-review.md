# Roadmap 8: inventory review gate (proposal only)

Baseline: 8b110a40df55ab82eae49cf026ac31c90905b0c4. See
[Stage 1](synthetic_biology_integration_plan.md#stage-1--sequence-bound-origami)
and [inspector](gui/dna-nanostructure-inspector.md). No authorization for
scientific computation, procurement or physical work. Do not start implementation
until the association acceptance record and the following contract are reviewed.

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

## Decisions for Steffen

1. Accept a read-only projection with no new persisted inventory (recommended)?
2. Permit explicitly historical, unverified display when original sources
   cannot be reopened, while forbidding current status (recommended)?
3. Which existing sample IDs, assay records and evidence owner, if any, may
   be referenced for the demonstrator? Until supplied keep it design-only.
