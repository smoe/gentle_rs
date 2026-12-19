# Claim And Evidence Semantics In The Current GENtle Model

Status: non-binding architecture and presentation audit  
Audited source: `d76f7ba54ca29f655d9d25f4dbba8d5c711f56f1`  
Scope: current persisted objects, project-graph projections and read-only UI
opportunities; no schema, migration or execution change is proposed here.

## Question

The [laboratory-language design note](laboratory_language_design_note.md)
separates intent, material, operation, prediction, observation, evidence, claim
and provenance. This audit asks which of those meanings GENtle already stores,
where they are projected into the current project graph, and where a shared
label would overstate what the underlying record establishes.

## Executive Finding

GENtle already has enough typed structure for a useful **display-only first
step**, but not one uniform claim/evidence model.

Three strong but deliberately local structures exist:

1. `MolecularOperationProductGraph` distinguishes planned operations, executed
   operations, idealised computed states, project records and experimental
   observations within one molecular handoff.
2. `SequencingConfirmationReport` separates requested targets, input evidence,
   read-level observations, variant interpretations and target-level outcomes.
3. `ConstructReasoningGraph` separates design evidence, derived facts,
   decision nodes and candidates.

The general project graph does not preserve those distinctions. Its GUI
projection groups dotplots, exports, design reasoning, read interpretation and
sequencing confirmation under the single kind `Analysis`. That is useful for
navigation but too coarse for epistemic presentation. The safest near-term
change is therefore a read-only projection vocabulary over existing records,
not a new universal persistent claim type.

## Current Object Classification

| Current object | Best current lane | What it establishes | What it must not imply |
| --- | --- | --- | --- |
| `ProjectState.sequences` / `DNAsequence` | digital record | A sequence record exists in the project. | A physical sample, verified clone, functional role or successful experiment. |
| `LineageGraph`, `LineageNode`, `LineageEdge` | derivation provenance | How sequence records were imported or derived and by which software operation. | That the corresponding wet-lab transformation occurred or succeeded. |
| `Container` and arrangements | logical grouping / layout | Declared membership and project organisation. | Physical co-location, clone identity, population homogeneity or measured abundance. |
| `OperationRecord` | software execution record | GENtle applied an operation and retained its structured result. | Biological execution, experimental success or validation. |
| `LineageMacroInstance` | workflow execution audit | A macro expansion ran, failed or was cancelled and which operations it contained. | A laboratory protocol was physically performed. |
| `MolecularOperationProductGraph` operation node | plan or recorded software operation | The handoff's declared operation and its local `claim_status`. | Experimental occurrence unless explicitly represented as such by a bound record. |
| `MolecularOperationProductGraph` product node | project record, prediction or observation | Product geometry and binding status within that handoff. | Physical material merely because a sequence-equivalent preview exists. |
| `GelImageRecord` | observation source | Immutable original image bytes and acquisition-level image identity are retained. | A band identity, size conclusion or biological claim. |
| `GelImageAnalysisReport` | measurement analysis | Calibration-bound size estimates and their warnings. | Complete construct identity or confirmation beyond the measured gel resolution. |
| observed-read `Observation` / read result | observation source or computed interpretation | Retained input evidence and the computed alignment geometry, bases, skips and coverage must remain distinguishable. | Experimental acquisition from a sequence-only input, or a gene-, isoform- or construct-level conclusion without the enclosing assessment. |
| `SequencingConfirmationTargetSpec` | verification intent / expected signal | What region or junction is intended to be tested and the acceptance thresholds. | That the target is present. |
| `SequencingConfirmationReadResult` | computed interpretation | How one bound sequence or trace aligns and which discrepancies were found. | Experimental acquisition, or a construct-level verdict by itself. |
| `SequencingConfirmationTargetResult` and variant rows | scoped assessment | Supported, contradicted or insufficient evidence for a declared target or difference. | Unqualified whole-construct validation or physical sample identity. |
| `GenomicMotifEvidenceReport` | computed/annotation evidence | A provenance-bound motif query, coverage state and returned computed hits. | In-vivo binding, regulation or experimental observation. |
| `DesignEvidence` | design-reasoning input | Sequence/context evidence with class, provenance and editable status for a stated objective. | Universal experimental evidence; it may be annotation, context, hypothesis or override. |
| `DesignFact` | derived design fact | A reusable conclusion explicitly based on evidence IDs. | A direct observation. |
| `DesignDecisionNode` | reasoning step | Which evidence/facts and method produced facts or candidates. | Execution or acceptance of the proposed construct. |
| `ConstructCandidate` | design proposal | A candidate satisfies a stated design objective under recorded reasoning. | A materialised or experimentally confirmed construct. |
| GUI/SVG lineage `Analysis` node | navigation projection | An inspectable report or export belongs to the project lineage. | One common epistemic class shared by all analysis nodes. |

## Existing Strengths To Reuse

### Explicit non-claims

Molecular workflow graphs and several study reports already retain `non_claims`
or equivalent warnings. These should be shown beside summaries rather than
hidden in raw JSON. They are the most reliable way to prevent a plausible
diagram from becoming an unsupported statement.

### Stable local identities

Reports use stable report, evidence, target, variant, decision and candidate
IDs. The project graph already links many report IDs to source sequence lineage
nodes. A display projection can navigate these identities without guessing from
labels, colour, sequence equality or recency.

### Observation before interpretation

Gel-image and sequencing-confirmation contracts retain source observations
separately from estimates or verdicts. The observed-transcript contracts retain
per-record alternatives and explicit unassessed states. These are sound models
for future assay families.

### Fail-closed availability

Many evidence reports distinguish unavailable, incomplete, unassessed,
truncated and insufficient states. The UI should preserve these terms rather
than render absence as a negative result or collapse them into one warning.

## Current Conflations And Gaps

### `Analysis` is a navigation class, not an epistemic class

The lineage UI's `LineageAnalysisKind` distinguishes report families, but its
parent `LineageNodeKind::Analysis` includes computation, design reasoning,
observation-backed assessment and export. A single colour or generic
“analysis complete” badge cannot safely describe them all.

### “Evidence” is domain-local and overloaded

`DesignEvidence` may represent a hard fact, annotation, context, hypothesis or
user override. `GenomicMotifEvidenceReport` records computed motif hits.
Sequencing-confirmation evidence refers to bound sequence/trace observations.
The shared word is useful to users, but software must display the local class
and source rather than infer equal strength.

### Project records are not material records

The project has rich sequence and logical-container identity, but no general
portable identity for tube, clone, culture, cell population, passage, aliquot
or sampling time. Current graph edges therefore establish digital derivation,
not a physical chain of custody.

### Assay and claim identities are not general project nodes

Sequencing confirmation has target and evidence IDs internally, and gel
analysis has image/band IDs, but these usually appear as one report-level
project node. Cross-assay claims cannot yet point uniformly to multiple
observations, controls, populations and timepoints.

### Provenance is strong but fragmented

Lineage, operation/run IDs, provider hashes, input fingerprints, method fields
and source references exist in several contracts. Their meanings are not one
generic relation vocabulary: software derivation, data-provider provenance,
method adaptation and experimental support must remain distinct.

### Outcome scope is report-specific

Sequencing confirmation has `confirmed`, `contradicted` and
`insufficient_evidence`; other families use available/unavailable, pass/fail,
resolved/unresolved or domain-specific classes. A future common record must not
erase assay resolution, subject scope or the reason for an unresolved state.

## Safe Display-Only Projection

Stage 1 can be implemented without changing persistent records. For each
selected project-graph node, derive a presentation descriptor only from its
explicit type and stored fields:

| Presentation badge | Eligible current records | Display rule |
| --- | --- | --- |
| **Record** | sequences, containers, arrangements | Say “project record”; never “material” unless a future explicit material binding exists. |
| **Plan** | construct candidates, planned molecular operations, target specifications | Show objective and expected outcome separately. |
| **Computed** | dotplots, motif scans, idealised products, design facts | Show algorithm/model and inputs; do not use an observation icon. |
| **Observation** | retained gel image or sequencing trace source | Show source identity and recorded import provenance before interpretation; the badge does not authenticate acquisition or establish physical sample identity. |
| **Assessment** | sequencing target verdict, calibrated band estimate, scoped comparison | Show outcome, scope, thresholds, warnings and supporting observation IDs. |
| **Decision** | construct-reasoning decision node or accepted/rejected review state | Show method and input evidence/fact IDs; do not imply execution. |
| **Export** | SVG/report publication artifact | Show generator and source report; never promote export creation to scientific evidence. |

If a record does not fit exactly, return an explicit **Unknown** descriptor;
the existing **Analysis** navigation label can remain. Do not classify by
user-visible name, report filename, colour, path, graph position or a substring
such as `evidence`. In particular, do not use
`infer_lineage_analysis_kind_from_row` for this: its legacy ID/origin fallbacks
are navigation conveniences, not evidence.

## Inspector Mapping With Existing Fields

The proposed inspector lanes can already be partially populated:

1. **Identity** — node/report/sequence ID, schema, timestamp and checksum where
   explicitly stored.
2. **Subject** — source sequence, expected construct, target interval, container
   membership or report-owned biological context.
3. **Intent** — construct objective, molecular planned operation or
   confirmation target specification.
4. **Operation** — operation/run ID and software execution result; label it as
   software execution unless a separate experimental record exists.
5. **Prediction** — expected bases, target geometry, idealised product or
   predicted band sizes.
6. **Observation** — image, trace, read, aligned bases, observed band or other
   explicitly retained source measurement.
7. **Assessment** — status, estimate, comparison, derived fact or decision,
   including scope and thresholds.
8. **Provenance** — lineage parent, provider/input hashes, method/model version,
   source refs and operation/run IDs in separate labelled groups.
9. **Limits and non-claims** — warnings, unavailable/unassessed reasons,
   truncation and explicit non-claims.

**Material context**, **assay procedure**, **controls**, **population**,
**passage/timepoint** and literature relation must remain visibly unavailable
unless their report family stores them explicitly.

## Worked Current Examples

### Restriction-cloning PCR handoff

The molecular graph is primarily a **plan**. Direct project records and
sequence-equivalent previews may be navigated, but planned PCR, digest and
ligation nodes are not observations. Its `non_claims` should be visible in the
inspector. A future wet-lab result must arrive as a separate observation and
assessment, not by changing a planned node after the fact.

### Sequencing confirmation

This is the closest current model to the proposed chain:

**target specification → bound sequence/trace → computed read alignment →
target/variant assessment**

The project graph currently collapses that chain into one Analysis node. A
read-only expanded inspector can expose the existing sub-identities without
changing storage.

The sequence input may be synthetic; the alignment remains a computation even
when a retained trace supplies the input. A trace record can carry an
Observation badge describing that source without certifying physical origin.

### Gel image analysis

`GelImageRecord` is the observation source; calibration bands and band
positions are analyst inputs; `GelBandSizeEstimate` is an assessment with
explicit out-of-range and localization warnings. It does not establish a
construct-level claim unless a future claim record binds the estimate to a
subject and expected signal.

### Construct reasoning

This graph already models **evidence → fact → decision → candidate**. It should
not be relabelled as experimental validation. A design-evidence input is a
Record, with its native evidence class and editable status; a derived fact is
Computed, a reasoning step is a Decision, and a candidate is a Plan rather
than a physical product.

## Stage 1 Descriptor Boundary

`gentle-protocol` now defines the serializable but non-persisted
`gentle.presentation_element_address.v1` and
`gentle.presentation_descriptor.v1` contracts. The address identifies one
typed record or one component of a mixed report and can retain the existing
`MolecularFocusAddress`. The descriptor adds one primary badge, a narrow
description, an explicit non-claim, a stable rule ID, the stored fields used by
that rule and optional native status/evidence class. This is a presentation
wire contract, not a new project record, operation, GUI or agent route.

`src/engine/claim_presentation.rs` consumes resolved typed objects and builds
that shared descriptor. Classification depends only on the reviewed source
kind and the listed stored fields. Labels, names, paths, colours, graph/screen
position and sequence similarity are rejected as classification bases.

- Classify molecular nodes inside a validated graph using their actual claim
  and binding statuses. A declared experimental observation without a bound
  observation-source record stays Unknown. An executed-operation node is a
  statement in that workflow, not proof of journal or laboratory execution.
  An idealised state with a planned-placeholder binding stays a Plan; only
  the sequence-equivalent preview is Computed.
- Classify report components independently of their enclosing report. A
  restriction-cloning handoff is a Plan; its computed products, recorded
  references and planned steps retain distinct roles. A mixed reasoning graph
  has no single specific badge.
- Keep unavailable and incomplete source data explicit. Insufficient-evidence
  variant rows without a source ID are legitimate assessments; positive or
  negative outcomes missing their required source references remain Unknown.
  Native statuses describe the supplied record, not independently verified
  truth. Deserialization defaults are not evidence of acquisition, success or
  raw field presence.
- The descriptor does not resolve source IDs, check current applicability,
  authenticate image or trace acquisition, recalculate estimates, or verify
  exported files. The later inspector must retain the actual report and
  evidence IDs (including contradicting IDs), warnings and native outcomes.
  Untyped or unreviewed report families remain Unknown; no claim is inferred
  from a path, label or navigation classification. Resolve and classify at
  the report/selection boundary, not on every repaint.

Synthetic regressions cover the roles, missing bindings, unsupported schemas,
synthetic/read-versus-trace data, incomplete sizing and motif evidence,
label/ID independence and unchanged project revisions/history. Build and
test execution are delegated to the main integration worktree.

## Recommended Sequence

1. **Presentation vocabulary and address.** The shared transient descriptor now
   projects reviewed artifact families and report components to the seven
   badges plus Unknown. Keep extending its negative tests before adding
   consumers.
2. **Inspector reuse.** Populate the lanes from existing report fields, with
   explicit unavailable reasons. Preserve report-native terminology and IDs.
3. **Expanded read-only navigation.** For sequencing confirmation, gel images
   and construct reasoning, navigate report-owned observation/assessment IDs
   inside the inspector without creating project objects or changing the active
   sequence-tool subject.
4. **Contemporary domain review.** Test the vocabulary against current cloning,
   sequencing, imaging and cell-engineering examples before broadening it.
5. **Only then consider persistent protocol records.** A later proposal may introduce
   subject/material, assay, observation and claim bindings. It needs independent
   schema, migration and provenance review.

## Acceptance Boundaries For Stage 1

- Purely read-only navigation and presentation.
- No project dirty flag, revision, journal, undo/redo or active tool-subject
  change from selecting a badge or inspector row.
- Same classification for GUI, SVG/export explanation and agent-readable
  summary when they project the same stored object.
- Unknown and unavailable remain explicit; no inference from labels or paths.
- Biological colours remain independent from selection and epistemic badges.
- Every displayed assessment links to the exact supporting stored IDs or says
  that the current report family cannot expose them.

## Deferred Protocol Questions

This audit deliberately does not choose:

- a universal `Claim` or `Evidence` schema;
- physical material, sample, clone, population or passage identity;
- cross-assay confidence scales;
- literature relation records;
- claim supersession or contradiction across reports;
- migration of existing report families;
- new workflow execution, cartoons or laboratory automation.

Those questions remain Stage 2 work. The current model is strong enough to
improve language and navigation now, but not to pretend that one generic
“validated” status already exists.
