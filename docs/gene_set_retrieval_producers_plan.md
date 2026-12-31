# Gene Set Retrieval Producers: Landed Status And Design History

Implementation review: 2026-08-04; documentation status reconciled 2026-10-07.
This date does not claim a new runtime or GUI acceptance run.

Implementation status: the offline direct-list, ontology-assignment, and
co-regulated producer slices are landed across the shared protocol, engine,
shell/direct CLI, persistence, lineage export, tests, and user documentation.
The producer commands remain GUI shell-only rather than prominent GUI
authoring workflows. [Optional overrepresentation](protocol.md#gene-group-overrepresentation-g3)
is a separate downstream comparison. Live provider synchronization is deferred.

## Purpose

This document records the accepted design and current implementation status of
retrieval-backed gene-set producers. It is retained as design history, not as
an instruction to reimplement the shipped producer layer.

The durable output is a provenance-rich `GeneSetResolutionReport`: a logical
gene set, not a transient symbol list, sequence, or physical pool. Producers
acquire or derive candidate members from explicit local inputs and then reuse
the existing gene-set resolver.

## Status Summary

| Area | Current status |
|---|---|
| Additive producer protocol metadata | Landed |
| Offline direct-list producer | Landed |
| Offline ontology-assignment producer | Landed |
| Offline co-regulated producer | Landed |
| Explicit local cache import routes | Landed |
| Typed `GeneSet` lineage artifacts | Landed |
| Prominent GUI producer authoring | Not implemented; GUI shell access only |
| Statistical gene-set enrichment | Optional G3 upper-tail comparison; [offline acceptance](#g3-offline-acceptance) |
| Live GO download/indexing | Deferred explicit importer |
| Live Ensembl ortholog/paralog sync | Deferred; offline ortholog workflows exist |

The authoritative interface status is generated in
[`gui_cli_mcp_parity.md`](gui_cli_mcp_parity.md). The producer commands,
promoter-cohort command, and ortholog commands are GUI shell-only. By contrast,
`gene-sets resolve` and `gene-sets create-pool` have prominent GUI affordances.

## G3 Offline Acceptance

On 2026-12-30/31, macOS 27.3 (26C62), Apple silicon, an isolated checkout
with its own Cargo target and committed lockfile was used for:

```sh
cargo test --locked --offline -p GENtle --lib --bin gentle_cli gene_set_groups_
cargo build --locked --offline --bin gentle --bin gentle_cli --bin gentle_mcp
```

At `90b6b3c0947bd367fbec524a937217f69b1162f5` the build succeeded. All
23 library and 2 CLI tests passed, none ignored. The six new G3 tests
individually reported `ok`:

- `gene_set_groups_enrichment_upper_tail_matches_subset_enumeration`
- `gene_set_groups_enrichment_retains_small_and_underflowing_tails`
- `gene_set_groups_enrichment_corrects_the_declared_family_and_keeps_request_order`
- `gene_set_groups_enrichment_withholds_results_without_a_clean_contrast`
- `gene_set_groups_enrichment_mcp_matches_shell_for_a_complete_reference`
- `gene_set_groups_inspector_reopens_enrichment_and_rejects_changed_probabilities`

The local synthetic control used ten IDs G01 through G10, selection G01-G03,
and four sets: Full (G01-G03), All (the universe), Zero (G04-G06) and
Partial (G01, G05, G07). The reference, reports and GMT were created locally.
For each family below, compare explicit reports and a local gene-ID GMT
(`local`, version `v1`), each with and without statistics. Use
`gene-sets compare-groups --enrichment hypergeometric-bh` and MCP
`InspectGeneSetGroups` with `"enrichment":"hypergeometric_bh"`.

| Requested family | Checked outcome |
|---|---|
| Full, All | Full: 3/3 vs 3/10, expected 0.9, fold 10/3, upper tail 1/120, BH 2/120. All: no contrast, no statistics, still counted in the family. |
| Zero | 0/3 vs 3/10, expected 0.9, fold 0, raw and adjusted p = 1. |
| Partial, Zero, All, Full | Order preserved, three tests, four groups in the correction. |

All 12 combinations matched across the CLI and MCP processes: parsed JSON
reports and byte-identical TSV, including counts, expected hits, folds,
raw and corrected probabilities and their logarithms. An independent
enumeration of all 120 three-ID subsets reproduced the statistics.
Withheld statistics were null in JSON and blank in TSV. With testing off,
the reports and 23-column TSV matched the pre-G3 CLI at `0bbdea62`.
The project SHA-256 stayed unchanged after every invocation.

Native exception at `90b6b3c0`: in Genome > Gene Set Inspector > Functional
groups, comparing the two stored lists with the local GMT **without**
statistics aborted the application. The macOS trace showed a stack guard
fault in `GroupView::start` via read-only snapshot dispatch into
`GentleEngine::apply_with_progress`. The worker had no explicit stack size.
The project file was unchanged. This was not a statistical failure.

### Post-merge retest

On 2026-12-31 the isolated checkout was at
`36354174a4115e1648b17b46e0ea5cd26c6cd7a6` **plus** the local fix in
`src/app/gene_set_groups_ui.rs` (Git blob
`683799a0e26e5be9de486a75ae961b12a624b032`). The worker now requests a
16 MiB stack and reports a failure to start. Both commands above and
`cargo check --locked --offline -q` passed. All 30 library and 3 CLI tests
passed, none ignored, including the six named above and
`gene_set_groups_inspector_worker_dispatches_on_a_read_only_snapshot`.
The latter checks the actual worker against a direct comparison and verifies
that the live engine revision is unchanged. All 12 CLI/MCP comparisons
passed again and matched the original JSON and TSV results.

The same debug binary (SHA-256
`5acf69afb7984dbf2cf337a117f891f59e24c61a3f0372195b592eab6ad3c304`)
ran natively outside Cargo without `RUST_MIN_STACK`:

- In a separate 980 x 760 Inspector, comparing the stored lists no longer
  aborted. Toggling testing cleared the old result. Counts alone appeared
  with testing off. With testing on, the summary identified three tests
  and a family of four. The group named `All` showed the no-variation
  warning, not a p-value.
- Reopening the two-group JSON showed Full's adjusted p as 0.0167.
  Changing the raw p to 0.5 in a copy caused the Inspector to reject it
  as inconsistent without retaining the previous details.
- In an 800 x 600 main window with `GENTLE_MACOS_HOSTED_CHILD_VIEWPORTS=1`,
  the reopened four-group report stacked details below the scrollable list.
  Switching from Partial to Zero to Full updated the details. Zero showed
  p = 1; Full showed 0.9 expected, 3.3333-fold, p = 0.0083 and BH = 0.0333.

The project remained saved with Undo/Redo 0/0. Its SHA-256 before and after
the native runs was
`6796dfc74743f530085ebccba431f53047a832dfb4929b753aa5bd0075df9adf`.
No native Windows run, full workspace suite or native G6 limma acceptance
was performed here.

## Accepted Design

### Producers Stay Above Resolution

`GeneSetRequest` remains the normalized resolver taxonomy:

- `CatalogGroup`
- `ExplicitMembers`
- `ExternalMapping`
- `GenomicNeighbors`
- `Random`

Retrieval producers are acquisition and normalization steps above that
taxonomy. They select candidate members from a local cache or evidence table,
then resolve those candidates through `ExplicitMembers`. This avoids one new
request variant per provider and preserves existing resolver behavior for
deduplication, unresolved rows, context binding, and provenance.

The three landed producer kinds are:

```rust
pub enum GeneSetProducerKind {
    DirectGeneList,
    OntologyAssignment,
    CoRegulatedCohort,
}
```

### Distinct GO-Shaped Paths

Two paths may mention the same ontology term but answer different questions:

- `GeneSetRequest::ExternalMapping` resolves reviewed local GENtle catalog
  groups whose `external_mappings` cite the term.
- `GeneSetProducerKind::OntologyAssignment` selects genes that a named offline
  provider/cache assigns to the term, then resolves those genes as explicit
  members.

Neither path is statistical enrichment. Ontology assignment supplies a term's
membership set. Enrichment compares a foreground set with an explicit
background universe and reports term-level statistics.

### Offline-First And Explicit Provenance

Producer execution is deterministic and local-cache based. It does not hide a
network fetch inside `gene-sets resolve`, collection operations, promoter
analysis, or CUT&RUN analysis.

Producer-backed reports preserve:

- producer kind and review status
- provider id, label, and version
- cache id, path, version, digest, and import identity
- organism, taxon id, and symbol namespace
- structured query and filter metadata
- unresolved candidate rows and warnings
- per-member source provenance
- for co-regulated cohorts, dataset/contrast/condition, normalization,
  scoring, threshold, sign/direction, and declared relationship metadata

Retrieved membership is not a trust shortcut. The conservative review default
is `unreviewed`, and a co-regulated cohort carries an interpretation note that
co-membership does not prove regulation.

### Logical Artifacts, Not Physical Samples

Produced reports are persisted as logical gene-set artifacts. Lineage export
uses `LineageSvgNodeKind::GeneSet`, keeping these artifacts distinct from
sequences and physical pools. Downstream promoter and CUT&RUN analyses can link
to the same gene-set artifact. Physical material is created only through an
explicit operation such as `gene-sets create-pool`.

## Landed Protocol Surface

The shared protocol defines:

- `GeneSetProducerKind`
- `GeneSetResolutionReviewStatus`
- `GeneSetProducerProvenance`
- `GeneSetProducerFilter`
- `GeneSetProducerQueryMetadata`
- `GeneSetCoRegulatedProducerMetadata`
- additive producer/query/context fields on `GeneSetResolutionReport`

The local cache schemas are:

- `gentle.gene_set_direct_list_cache.v1`
- `gentle.gene_set_ontology_assignment_cache.v1`
- `gentle.gene_set_co_regulated_cache.v1`

These additions retain the `gentle.gene_set_resolution.v1` schema and use
defaulted/optional fields so older reports remain readable.

## Landed Producer Families

### Direct Gene List

`gene-sets produce direct-list` reads a local JSON, TSV, or CSV cache containing
gene symbols or ids. It selects an optional list/query, resolves the candidate
members through existing explicit-member semantics, and preserves provider,
cache, context, query, filter, and unresolved-row provenance.

### Ontology Assignment

`gene-sets produce ontology-assignment` reads a local assignment cache and
selects genes assigned to a specified term under optional evidence and filter
constraints. A term with no assignment rows produces an unresolved term row
and warning rather than a silent successful empty set.

The implementation and tests keep this path distinct from local
`ExternalMapping` catalog lookup.

### Co-Regulated Cohort

`gene-sets produce co-regulated` reads local evidence-derived cohort rows,
filters by dataset/contrast/condition, applies an explicit score threshold and
sign-direction rule, and records the declared relationship expectation.

The report preserves the normalization and scoring recipe. Downstream evidence
may compare observations with the declared expectation through non-blocking
relationship flags, but the producer does not claim confirmed regulation.

## Landed Commands

Producer routes:

```text
gene-sets produce direct-list
gene-sets produce ontology-assignment
gene-sets produce co-regulated
```

Explicit local cache import routes:

```text
resources import-gene-list-cache
resources import-ontology-assignment-cache
resources import-co-regulated-cache
```

Exact arguments and output contracts are documented in [`cli.md`](cli.md) and
[`protocol.md`](protocol.md). The shell routes dispatch shared engine
operations rather than duplicating producer biology in an adapter.

## Validation Coverage

Deterministic tests cover:

- additive protocol serialization and backward-compatible defaults
- all three local cache schemas and unsupported-major-version rejection
- provider/cache/context/query/filter provenance
- unresolved and duplicate member handling
- ontology assignment versus local `ExternalMapping`
- co-regulated threshold, direction, and anti-relationship behavior
- producer shell parsing and engine dispatch
- typed gene-set lineage rendering
- glossary/capability interface parity

Tiny synthetic local fixtures are used; producer tests do not require live
network access.

## Historical Phase Outcomes

The original forward plan was implemented as the following slices:

| Original phase | Outcome |
|---|---|
| Phase 0: design | Superseded by this landed-status record |
| Phase 1: additive protocol metadata | Landed |
| Phase 2: direct-list producer | Landed |
| Phase 3: ontology-assignment producer | Landed |
| Phase 4: co-regulated producer | Landed |
| Phase 5: graph-visible gene-set artifacts | Landed |
| Phase 6: live importers | Local file importers landed; network sync remains deferred |

## Still Open

### Statistical Enrichment

Enrichment should be modeled as a separate analysis report, provisionally
`GeneSetEnrichmentReport`, not as `GeneSetProducerKind::Enrichment`.

Its inputs should include:

- a resolved foreground logical gene set
- an explicit background universe
- identifier namespace and mapping audit
- one ontology/assignment cache with provider and release provenance
- biological-context compatibility policy
- statistical and multiple-testing-correction parameters

Its outputs should include term-level counts, effect/statistical measures,
adjusted values, unresolved-member accounting, warnings, and exact input/cache
bindings. Enrichment must not redefine provider term membership or imply causal
regulation. A later explicit user operation may materialize a selected term's
provider-assigned members, but that remains an ontology-assignment producer
action rather than a side effect of enrichment.

### Live Provider Synchronization

Live GO download/indexing and live Ensembl ortholog/paralog synchronization
remain explicit, opt-in future importer work. They must write reviewable,
versioned local artifacts and must not become hidden resolver network calls.

### GUI Product Decision

Prominent producer authoring in the GUI is a separate product decision. The
current shell-only GUI status is accurate and should not be changed by
documentation cleanup alone. That decision now belongs to the active
[GUI collection plan](gui_gene_set_collection_operations_plan.md#producer-authoring-decision);
this file retains the producer design history.

## Durable Defaults

- Keep `GeneSetRequest` small; producers stay above resolution.
- Default retrieved sets to `unreviewed`.
- Require provider/cache and biological-context provenance.
- Preserve unresolved rows instead of silently dropping them.
- Keep ontology assignment, local catalog external mapping, and enrichment
  semantically distinct.
- Treat co-regulated membership as a declared evidence-derived cohort, not
  proof of regulation.
- Keep gene sets logical until an explicit materialization/pooling operation.
- Keep producer execution offline by default and live synchronization explicit.
