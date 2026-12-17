# Observed Transcript Structures (Experimental S1)

Source-relative near offsets, motif context and explicit sample recurrence use
the separate [J1 assessment](observed_splice_junction_assessment.md). It consumes
saved S1 evidence without changing this v1 contract.

Independent isoform accuracy is **not yet validated**. The
[bounded validation design below](#independent-isoform-validation-design)
separates known mixture composition from independently labelled reads.

Interpret **saved genomic Phase 2 evidence**, not raw reads. Ask which exact
splice patterns were observed and which supplied gene/transcript models remain
compatible. A compatible RNA pattern does not establish a complete transcript,
an exclusive isoform, independent molecules, expression or a protein.

Original implementation baseline: local `main`/`gentle_rs_2_main` at `a2637079`
plus the S1 working diff. Committed S1 was rebased as `929c54e4` onto `b8e0118f`;
the [post-rebase receipt](observed_transcript_structures_plan.md#s1-commit-and-rebase)
records the repeated checks separately. Focused macOS verification is not
a native, cross-platform, scientific or release verdict.
The [reviewed plan and ledger](observed_transcript_structures_plan.md) retain
the earlier S0 results separately. No new aligner, dependency, GUI or SAM/BAM
ingress is added, and existing Phase 2 report/TSV output is not rewritten.

## Shared Commands

```text
rna-reads transcript-structures REQUEST_JSON_OR_@FILE
rna-reads transcript-structures-show REPORT [--table TABLE.tsv] [--rows N] [--binding JSON_OR_@FILE] [--verify-artifacts]
rna-reads transcript-structures-cancel REQUEST_JSON_OR_@FILE
```

These are shared-shell commands, also available through CLI shell execution.
The raw operations are `SummarizeObservedTranscriptStructures`,
`InspectObservedTranscriptStructures` and `CancelObservedTranscriptStructures`.
Generic MCP `op` requires `confirm:true`, even for inspection; generic scripting
and agent routes use the same typed engine operation, not another analyser.
Capability discovery provides nonexecutable placeholders, not evidence or a
default gene. Report/marker write attempts require approval independently of
project-state mutation. There is no dedicated graphical viewer in this slice.

## Request

`src/engine/protocol/observed_transcripts.rs` defines strict versioned records.
Summarization takes `gentle.observed_transcript_structures_request.v1`:

| Field | Meaning |
|---|---|
| `source` | Exact `gentle.primer_payload_result_binding.v1`, kind `alignments`; preserve its actual outcome. |
| `source_report` | Raw `path`, prefixed `sha256`, `bytes` for that report. The path must agree with the binding. Raw and semantic hashes are distinct. |
| `batch_id` | Exactly one explicitly selected saved genomic batch. Transcriptome-only batches are refused, not projected speculatively. |
| `reference_gene` | Mandatory `{source_id,gene_id}` selecting a stable gene ID in a named source. No symbol, species, locus, strand, canonical transcript or TP53 default. |
| `comparison_genes` | Explicit stable gene IDs in additional sources; equal names are not automatic cross-source identity. |
| `annotation_sources` | `{source_id,provider,reference}` entries. `reference` reuses `PrimerPayloadReference` and the existing normalized annotation schema. |
| `required_flank_bases` | Explicit uncalibrated support requirement, included in the digest; not a biological universal. |
| `budgets` | Existing `PrimerPayloadBudgets` for intake/publication, all required and positive. |
| `kernel_budgets` | Existing S0 structural ceilings, including legal-path alternatives, operations, model comparisons and total work. |
| `output_dir`, `cancel_path` | A fresh output directory and optional exact-request cancellation marker. |

Each annotation reference must declare genomic scope and the selected batch's
exact assembly and reference FASTA digest. Its own normalized annotation ID,
release, raw hash, target lengths, gene IDs, strand and exon geometry are
validated independently. Providers may use different source-specific gene IDs.
Unknown/ambiguous gene resolution remains typed, without falling back to another
gene. Off-target observations are retained instead of filtered by the selector.

S1 validates the source report's semantic identity and actual raw bytes; source
trace and query manifests; retained query/trace dependencies and exclusions;
all published Phase 2 artifact hashes to EOF; and exact unique completed
`(batch_id,query_id)` row accounting. Read/source/sample/barcode/primer context
must agree with the bound queries. Rehashed contradictory geometry is still an
error. Old classification, expected-target fractions and broad transcript/gene
labels do not decide structure compatibility.

No original FASTQ, PAF or reference FASTA is reopened. Those source digests are
recorded producer evidence, not a new search or base-matching verification.
The saved prepared query FASTA and retained Phase 1 payload witnesses **are**
verified. A previously approved all-anchor replay is not run again here.

Phase 2 segments do not retain every target length. S1 uses bound annotation
lengths; if any competitor's length is unavailable, the **whole query view**
is unassessed, rather than promoting the remaining mappings. Excluded or
unassessed anchor views also prevent definite support from another anchor of
the same original record. Original source digest and record index, not QNAME
alone, govern counting. Missing input units remain disclosed source coverage
gaps; they are never extrapolated into records or biological zeros.

## Saved Results

The compact `gentle.observed_transcript_structures_report.v1` contains the exact
request, semantic digest, stage outcome, source/cohort/completed/missing-unit
metadata, optional counts, artifact hashes and nonclaims. MCP and oversized
managed results return `gentle.observed_transcript_structures_result_binding.v1`,
not an unbounded observation population. Small managed results retain the typed
metadata report; the job receipt always carries its result binding. Bindings
name the actual report path, request/content
digests and outcome. They establish internal consistency, not authentication.

The fresh directory contains `report.json` and these hashed `artifacts/` files:

| Artifact | Contents |
|---|---|
| `structures.json` | `gentle.observed_transcript_structures_data.v1`: full typed kernel analysis, if completed, plus unavailable views. |
| `read_structures.tsv` | Original-record support, legal hypotheses, query/primer context, endpoint constraints and observations. |
| `structure_catalog.tsv` | Exact physical chain families, record support, and nonadditive sample/barcode/priming/primer groups. |
| `reference_compatibility.tsv` | Every source-specific model relation for each observation; no winner or protein label. |
| `junction_catalog.tsv` | Exact skipped intervals by observation/record, flank qualification, best-path membership and source-specific annotated-model matches. Rows are observations, not independent counts. |
| `unavailable.tsv` | Excluded/missing views and reasons, including unknown target lengths and uncompleted batches. |

TSVs use one quoted `row_json` column, preserving nested geometry and alternatives
without inventing a second table analyser. Read sequences are not exported.
S0's Rust API remains experimental, but S1 v1's published serialized shape is
versioned: later changes need an explicit compatibility/version policy, not
regeneration of old evidence.
Different anchors may appear in multiple rows/groups; do not add their counts.
Junction annotation is `null` when comparison is unavailable, not an empty
annotation match. Novelty is relative to the selected gene's models in each
bound source snapshot, not to every model in that source.

`SourceComparison.junction_relation` compares exact observed skips with models
whose `gene_ids` contain the explicitly selected gene ID for that source:

| Relation | Meaning within that selected gene's models |
|---|---|
| `consecutive_model_run` | At least one model contains the observed skips as a consecutive run. Supported-block/model compatibility remains a separate relation. |
| `contains_unannotated_junction` | At least one observed skip is absent from those models on the observed contig. |
| `all_junctions_annotated_no_single_model_contains_run` | Each observed skip occurs in those models, but no single model contains the complete observed consecutive run. |

A junction annotated only in an antisense or neighbouring gene of the same
source is therefore still unannotated in this selected-gene comparison. This
does not establish that the junction is absent from the whole annotation or
biologically novel. For off-gene evidence and outside-locus qualification, use
the separate [saved junction assessment](observed_splice_junction_assessment.md)
(`rna-reads splice-junctions-assess`).

The physical chain digest covers exact genomic skips and coordinate authority,
not the selected gene, model strand or read endpoints. Query orientation is not
RNA transcription direction. Unspliced records retain observations but no
empty-chain family. Detailed `N` skips, supported `M/=/X` blocks, masks, `D`
deletions and coarse/unavailable geometry remain distinct. Tolerance is zero.

`contained_partial` requires a consecutive shorter skip run and no supported
genomic block in any same-record observation of that shorter chain overlapping
a skip missing from it. One base of overlap is a conflict (`alternatives`);
half-open touching boundaries and deletion gaps without block support are not.
The guard also checks nonoptimal observations of an already-possible chain,
without changing hypotheses or definite/possible support. Unspliced observations
remain outside this containment rule.

## Control, Limits And Lifecycle

The selected batch is one atomic analysis unit. Cancellation is cooperative
between bounded intake/query/segment/record units. It is not immediate worker
termination. A cancelled/control-error report has absent counts if analysis
did not complete; a completed unit may be retained with a later cancel/fault
outcome. An uncompleted source batch produces `unavailable` with absent counts,
not an empty measured distribution. `completed` describes the selected analysis,
not independent validation or completeness of the entire source experiment.

Hash, data, geometry and resource errors publish **no final report**. Output
must be a fresh directory; all artifacts are staged, writers are byte-bounded
and closed before publication, and the final report is written last. Orphan
artifacts after a filesystem publication failure are not completed evidence.
The report's semantic digest clears `content_sha256` and hashes sorted-key JSON.

S1 admits at most 32 annotation sources, 4096 prepared queries/evidence rows,
and 128 MB input/output budgets. Lower caller limits still apply globally,
including retained trace/query dependencies and nonselected-batch evidence.
Individual records are bounded by `max_line_bytes`; inspection returns at most
1000 rows and 8 MB of selected JSON. Over-budget requests fail, never truncate.

Inspection reads saved S1 output only; it does not reopen source annotations or
reports. Default zero-row inspection validates report identity, not sidecar
bytes. Requesting rows verifies the entire selected table at EOF; explicit
`--verify-artifacts` verifies all saved sidecars, not a new biological analysis.

These three named operations join the request-aware preserve-content lifecycle:
constructors do not repair the project and CLI/MCP suppress implicit saves.
Raw `apply` still appends the existing execution audit, without checkpoint,
undo/redo or project-content changes; it does **not** promise a journal-free
raw API. Managed standalone publication discards its detached journal and does
not merge into the live project. Shell inspection/control use independent lanes.
Mixed workflows keep the existing conservative lifecycle; no broad migration.

## Verification Scope

Synthetic Rust regressions cover actual file-backed Phase 2 intake, opposite
annotation strands and variable gene contexts, preserved source bytes, deletion
of original FASTQ/PAF/FASTA before consumption, LF/CRLF bytes, tampering,
accounting, resource errors, cancellation/faults, saved inspection, shared shell,
MCP and managed publication. The owner subsequently authorized focused local
S1 execution on 2026-10-27, following the existing reviewed plan without another
Claude consultation. Final macOS/aarch64 runs pass S1 **14/14**, S0 **24/24**,
primer-payload **46/46**, lifecycle Slice 3 **11/11**, full-registry introspection
**1/1**, and canonical parity producer/document equality **1/1**, with no failed
or ignored tests in those final groups. Filters overlap; these are not summed
as distinct tests. The Phase 2 group retains ten old serialized-row/work cases.

Locked/offline Cargo check passes for the headless library, CLI and MCP, and
with default features and `--tests` (including GUI result constructors).
The first build exposed omitted optional fields in three headless result
constructors and an invalid `OpResult::default()` in a new test. All ten explicit
headless/GUI constructors now set the fields to `None`; the serialization test
uses a real engine result. The first S1 execution passed 13/14: its sole failure
incorrectly expected the compact envelope for a small managed result. The test
now checks the typed small report **and** its exact receipt binding, without
changing publication behavior or weakening live journal/redo assertions.

The exact working-tree source/binary fingerprints and commands are in the
[executed ledger](observed_transcript_structures_plan.md#s1-executed-verification-2026-10-27).
Existing headless dead-code and large `__eh_frame` linker warnings remain;
none were suppressed. Actual CLI-process, scripting VM, native, Linux/Windows,
full-suite and scientific acceptance remain for the consolidated Glen/CI pass.

Local fast checks: 27 Python tests (26 passed, one expected binary-dependent
skip), documentation-status checks, formatting and whitespace pass. The Python
suite includes LF/CRLF checkout/documentation checks and six S1 source-contract
guards, not execution of the Rust analyser. Session-close reports four OK, two
expected warnings (intentional working diff/generated-looking glossary and
manual plan-fidelity review), and zero failures. Unrelated `output/` is untouched.

```bash
CARGO_BUILD_JOBS=1 cargo test --locked --offline --no-default-features --lib observed_transcripts -- --test-threads=1
CARGO_BUILD_JOBS=1 cargo test --locked --offline --no-default-features --lib observed_transcript_structures -- --test-threads=1
CARGO_BUILD_JOBS=1 cargo test --locked --offline --no-default-features --lib primer_payload -- --test-threads=1
CARGO_BUILD_JOBS=1 cargo test --locked --offline --no-default-features --lib lifecycle_slice3 -- --test-threads=1
CARGO_BUILD_JOBS=1 cargo test --locked --offline --no-default-features --lib execute_introspect_capabilities_projects_full_registry_with_fact_annotations -- --test-threads=1
CARGO_BUILD_JOBS=1 cargo test --locked --offline -p gentle-protocol shared_workbench_route_keeps_canonical_parity_projection_current -- --test-threads=1
CARGO_BUILD_JOBS=1 cargo check -q --locked --offline --no-default-features --lib --bin gentle_cli --bin gentle_mcp
CARGO_BUILD_JOBS=1 cargo check -q --locked --offline --tests
```

The parity test calls the same canonical producer as `parity-matrix-check`;
the standalone documentation-helper CLI was not built/run. Recheck affected
guards after integration or source changes, without repeating unchanged passes
as new evidence. Native/platform/scientific review remains separate;
SAM-text/BAM ingress, observed-lane GUI/rendering and protein consequences are
later slices, not implied by this delivery.

## Independent Isoform Validation Design

Status: a [reference-only audit](#sirv-annotation-only-audit) and a prospective
read study. No independent read-accuracy result, benchmark percentage or biological
validation is claimed. Existing TP53/TP73 examples and hand-crafted unit tests
check software behavior, not independently established isoform origins.

### Reference Material And Permission Boundary

The concrete candidate is Prjibelski and colleagues' [IsoQuant deposit,
version 3, DOI 10.5281/zenodo.7611877](https://zenodo.org/records/7611877).
It declares CC BY 4.0 and supplies real SIRV-Set4 Nanopore cDNA data:
`Lexogen.SIRVs.Set4.ONT_cDNA.R10.4.sorted.bam` (201.6 MB, provider MD5
`1baddc71c3d4fa80c191922c7c54b7ac`) and a 5.7-kB index. Pin this version,
not `/latest`; version 2 misleadingly named its R9.4 file R10.4.
The deposit also includes a small reference archive and deliberately reduced
annotations. Its mouse simulations are a separate software-control resource,
not experimental read truth. These are potential materials, not GENtle results.

Only the 80,097-byte `Lexogen.SIRV_Set4.reference.zip` was downloaded to a
temporary directory for inspection; no external file was committed. Its SHA-256
is `9b0d4002a2050e11973c1fcb9d3f4a1a6f71879044bbb518f396dcbca033f8f3`.
The contained `SIRV_isoforms_multi-fasta-annotation.expressed.gtf` has 69
transcript IDs (SHA-256
`46bfd8d2f709832a5b87c54d818ba7ec7a5983e3934186b7fa1c5e032114854f`).
Do not substitute `expressed_kept.gtf` or `reduced.gtf` as a complete competitor
set. Their omission of models can create spurious uniqueness.

This reference covers the seven short-control loci `SIRV1` through `SIRV7`,
not every long SIRV, ERCC or native-background transcript in a Set4 experiment.
Keep those out-of-reference reads and their denominator visible; never call
their lack of a model a negative finding. Completeness is relative to the
declared short-control universe, not the entire experimental transcriptome.

[Lexogen's reference page](https://www.lexogen.com/sirvs/download/) distinguishes
normal, deliberately altered and lot-specific annotations. Freeze the actual
mixture/lot certificate and matching reference before analysis; a modern
annotation package must not silently replace the deposit's older reference.
Record the actual library ID, product/set, mixture identity, lot/batch,
certificate version/hash and their evidence source. Missing fields are
`unavailable`; do not infer them from the BAM filename. Lexogen describes
Set4 as E0 plus ERCCs and long SIRVs; E0/E1/E2 alternatives belong to Set1,
not three interchangeable Set4 variants. Without a matching certificate,
input-ratio comparisons remain unavailable.
Credit the deposit authors and retain its declared license and vendor notices.
Experimental SIRV controls test technical discrimination of designed RNAs;
they do not establish accuracy on native human alternative splicing.

The BAM/index, library/lot metadata and a suitable truth-labelled read subset
are not present locally. The deposited mixed-library BAM supplies at most
mixture-level truth: downloading it cannot supply independent per-read origin
labels. The read-truth arm needs additional independently labelled material;
its acceptance threshold cannot be met by approving this download alone.
Obtain owner approval before the 201.6-MB download,
SAM expansion or extraction, naming an external cache path and disk budget;
do not place raw reads in Git. The reference download does not authorize that
larger acquisition. Keep the candidate annotation's completeness/lot match and
the read-truth gap explicit even though the deposit declares a reuse license.

### Freeze What Each Arm Can Test Before Running GENtle

- **Mixture arm:** the independent certificate defines which RNAs were mixed
  and their input ratios. It does not label each sequenced read, guarantee that
  every input RNA was sampled, or turn read counts into input concentrations.
  Report supported, compatible-only, absent-evidence and unavailable models
  separately, with denominators for expected isoforms, evaluable loci and input
  libraries. Do not compute per-read assignment accuracy from mixture ratios.
- **Read-truth arm:** require blinded read labels from independently verified,
  separately prepared single-isoform material or molecule-linked barcodes with
  measured cross-contamination. Bind each label to original file hash and
  record index, not QNAME alone. A label inferred from GENtle or from the very
  alignment being assessed is not independent truth. Retain unlabelled reads.
- **Resolvability arm:** preselect genuinely distinguishing and shared-only
  intervals using the frozen reference and an independent reviewer. Initial
  candidates are SIRV101/SIRV103: the inspected annotation shares lower-coordinate
  exons but differs at the high-coordinate terminal exon/junction. On the reverse
  strand, that is the 5' end. Check **all** relevant competing models,
  not just this pair, before declaring any region unique. Shared-only evidence
  must retain both compatible models, potentially more. A unique source label
  does not make a shared-only observation discriminating.
- **Derived controls:** crops/masked views and simulated reads can test these
  distinctions deterministically; keep parent-read bindings and mark derivation.
  They are software/resolvability controls, not additional independent samples
  or a new biological validation dataset.

For reproducible annotation reconnaissance, the pinned expressed GTF above
contains these exons on `SIRV1` (1-based inclusive, not GENtle storage):

| Model | First four exons | Fifth exon | Last exon |
| --- | --- | --- | --- |
| SIRV101 | 1001-1484; 6338-6473; 6561-6813; 7553-7814 | 10283-10366 | 10445-10786 |
| SIRV103 | 1001-1484; 6338-6473; 6561-6813; 7553-7814 | 10283-10366 | 10648-10791 |

This small attributed excerpt from the Prjibelski/IsoQuant deposit (CC BY 4.0,
reference archive and GTF hashes above; Lexogen control identifiers) explains
the proposed pair, not uniqueness against the other 67 models. A pilot balanced
between these two known source isoforms must still use all 69 short-control
models as annotation competitors, including locus filtering where applicable.
An annotation-only resolvability audit and explicitly synthetic software
controls can proceed before read acquisition; they cannot close read accuracy.

### SIRV Annotation-Only Audit

On 2026-12-16, the [Lexogen Set 4 Norm reference dated 2021-05-07](https://www.lexogen.com/sirvs/download/)
supplied 69 short-control transcript models on SIRV1 through SIRV7. The audit
uses the eight models with the same reference contig as the two targets: six
reverse-strand models (`SIRV101`, `SIRV102`, `SIRV103`, `SIRV105`, `SIRV106`,
`SIRV107`) and two forward-strand models (`SIRV108`, `SIRV109`). The other 61
models cannot share these **coordinates**; this does not exclude alternative
read placements. The archive's combined annotation has the same short-locus
exon rows when compared by contig, strand, gene, transcript and bounds.

The [22-row compatibility table](examples/sirv_annotation_resolvability.tsv)
splits exons at every competing exon boundary on either strand. A model matches
an exon block if an exon covers the whole block, or a junction if two adjacent
exons enclose the exact intron. Bounds are 1-based inclusive, in increasing
reference order. Junction donor and acceptor columns instead name the flanking
exon bases in the targets' 5'-to-3' direction. `with_strand` uses only models on
the target strand; `without_strand` also counts the listed opposite-strand
matches. `unique` always means **one annotated model at this placement**.

| Target | Distinguishing exon block | Distinguishing junction (donor to acceptor) |
| --- | --- | --- |
| SIRV101 | `10445..10553` | `10445 -> 10366` (intron `10367..10444`) |
| SIRV103 | None | `10648 -> 10366` (intron `10367..10647`) |

Both junctions are unique even without a strand assumption in this annotation.
The SIRV103-only block *within the target pair* (`10787..10791`) still matches
SIRV107 and, without strand information, SIRV108 and SIRV109. The four junctions
shared by the target pair are also shared with at least one other model.

To reproduce the table, download only the
[vendor reference ZIP](https://www.lexogen.com/wp-content/uploads/2021/06/SIRV_Set4_Norm_Sequences_20210507.zip)
(`01cfdea229703b1ff553fe9a3c0f2629113126c5af81bfe16aafe009583b4f30`
SHA-256) and extract just the GTF member, preserving its original bytes:

```bash
unzip -p SIRV_Set4_Norm_Sequences_20210507.zip \
  '*/SIRV_isoforms_multi-fasta-annotation_C_20210507.gtf' > sirv-short.gtf
python3 scripts/audit_sirv_resolvability.py --reference lexogen-set4-20210507 \
  sirv-short.gtf > sirv_annotation_resolvability.tsv
```

The script requires GTF SHA-256
`631727e5f1b8345f9dfb896696481b5a458d3ef9cde1185fd5c661f26f228e71`.
The versioned Zenodo resource returned HTTP 403, so this is a separately
pinned **vendor audit**, not a replay of the IsoQuant annotation. The target
exon coordinates match the earlier excerpt, but the full competitor geometry
has not been compared across sources. When the exact IsoQuant GTF is available,
use `--reference isoquant-set4-v3` with its distinct SHA-256 pin. No BAM or
reads were downloaded, no aligner ran, and no lot match, qualified junction
coverage, read identity or assignment accuracy is established by this table.

### Existing Analysis Path And Required Receipt

Use the shared `rna-reads transcript-annotation-prepare` and
`rna-reads transcript-structures-from-sam` boundaries, not a second isoform
classifier. Pin the external aligner/version/arguments; retain alternative
alignments, declared caps, selection scope and limitations. Convert BAM to SAM
without losing relevant rows; bind conversion, exact SAM bytes, contig dictionary,
row-to-unit manifest, annotation and explicit gene/source selectors. Do not
invent complete-search declarations or promote possible-only aligner evidence
to definite support. GENtle's model compatibility is conditional on this input,
not a claim of full-length RNA identity.

The following are command templates, **not an executed benchmark**. The request
files must first contain reviewed actual hashes, selector, transcript-row/gap
policies, budgets and fresh output directories, as documented in the
[existing preparation/intake guide](cli/observed-transcripts.md).

```sh
gentle_cli rna-reads transcript-annotation-prepare @sirv-annotation-request.json
gentle_cli rna-reads transcript-structures-from-sam @sirv-sam-request.json
gentle_cli rna-reads transcript-structures-from-sam-show OUTPUT/report.json --verify-artifacts
```

Record software/source/lock/tool versions, raw and semantic hashes, all policies,
sampling seed, complete original-record manifest and counts before filtering.
Choose a bounded subset by original record identity **before** seeing GENtle's
calls. Evaluate the union of compatible models across every retained eligible
hypothesis; missing annotation or an unresolved alternative withholds uniqueness.
Freeze the precise relation-to-compatibility interpretation before unblinding.
Also freeze `required_flank_bases`, the distinguishing intervals/junctions and
the annotation competitor set. In the junction-based pilot, the distinguishing
stratum requires the discriminating junction to be spanned with that many
qualified aligned bases on **each** side. Keep uncertain geometry, missing
coverage and unresolved alternative placements in a separate unevaluable
stratum, not automatically in shared-only. Shared-only means the observed,
qualified region is shared by the retained competitors. Unique exon or terminal
sequence could define a different discrimination study, but not a post-hoc
change to this junction pilot. Record strata before revealing GENtle's calls.

### Counts And Prospective Acceptance

For `N_input`, report predeclared exclusions with reasons; retain separate
`N_known_truth` and `N_unknown_truth`. Within known truth, partition every read
exactly once into correct unique, incorrect unique, ambiguous, no compatible
model, or unavailable. Split ambiguous sets into truth included/excluded.
Report every count as `n/N_known_truth`, and repeat by distinguishing/shared-only
stratum with its own denominator. Also report unique-call error
`incorrect_unique/(correct_unique + incorrect_unique)`; a zero denominator is
not evaluable, not 0%. Never drop unavailable reads to inflate accuracy.
Unknown-truth reads can report call/ambiguity/availability rates, not correctness.

The initial, deliberately small acceptance proposal is at least 200 independently
labelled distinguishing reads and 200 shared-only observations, balanced across
the two source isoforms and selected without looking at GENtle. Require no
incorrect unique call in this pilot and no forced unique call from a shared-only
view while its competitors remain compatible; publish all abstentions and all
denominators regardless of outcome. Zero observed errors is not perfect accuracy.
This size/error rule is a **proposal requiring owner sign-off before unblinding**,
not a calibrated performance threshold. Incomplete/unknown truth cannot pass
the accuracy arm; insufficient distinguishing coverage is inconclusive, not
failure of the biological model. Repeating the same inputs must preserve the
semantic result, independently of rendering bytes.

The vendor audit completes a reference-only comparison. Before the experimental
pilot, replay the annotation check on the exact IsoQuant GTF and obtain separate
acquisition/truth approval and independently labelled material. Neither the
vendor audit nor the previous examples validate isoform assignment accuracy.
