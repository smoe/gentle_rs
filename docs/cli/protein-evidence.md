# Protein and Structure Evidence

<!-- manual-counterparts:start -->
Related GUI reference: [Loading and creating sequences](../gui/loading-and-creating-sequences.md).
These topic links do not imply identical feature coverage across interfaces.
<!-- manual-counterparts:end -->

UniProt mapping capability status:

- shared shell (`gentle_cli shell`, GUI shell): supported via `uniprot ...` commands
  - `uniprot fetch QUERY [--entry-id ID]`
    - `QUERY` is a UniProtKB/Swiss-Prot accession or entry name, for example
      `P04637` or `P53_HUMAN`; `--entry-id` names the stored GENtle metadata
      entry and is not the UniProt accession unless you deliberately reuse it.
  - `uniprot import-swissprot PATH [--entry-id ID]`
  - `uniprot list` / `uniprot show ENTRY_ID`
  - `uniprot map ENTRY_ID SEQ_ID [--projection-id ID] [--transcript ID]`
  - `uniprot projection-list [--seq SEQ_ID]`
  - `uniprot projection-show PROJECTION_ID`
  - `uniprot feature-coding-dna PROJECTION_ID FEATURE_QUERY [--transcript ID] [--mode genomic_as_encoded|translation_speed_optimized|both] [--speed-profile human|mouse|yeast|ecoli]`
  - `uniprot resolve-ensembl-links PROJECTION_ID [--transcript ID]`
  - `uniprot transcript-accounting PROJECTION_ID [--transcript ID]`
  - `uniprot compare-ensembl-exons PROJECTION_ID [--transcript ID] [--ensembl-entry ID]`
  - `uniprot compare-ensembl-peptide PROJECTION_ID [--transcript ID] [--ensembl-entry ID]`
  - `uniprot build-linked-transcript-inventory REQUEST_JSON_OR_@FILE`
    - builds `gentle.uniprot_linked_transcript_inventory.v1` from explicit
      UniProt entry/isoform/transcript links and one or more transcript FASTA
      resources; the request declares assembly, annotation release, resource
      identity, and output path;
    - every resolved record carries exact mature-cDNA SHA-256 and length;
      missing or conflicting transcript sequences remain explicit denominator
      records and are never inferred from a gene name or protein identifier.
  - `uniprot audit-projection PROJECTION_ID [--transcript ID] [--ensembl-entry ID] [--report-id ID]`
  - `uniprot audit-parity PROJECTION_ID [--transcript ID] [--ensembl-entry ID] [--report-id ID]`
  - `uniprot audit-list [--seq SEQ_ID]`
  - `uniprot audit-show REPORT_ID`
  - `uniprot audit-export REPORT_ID OUTPUT.json`
  - `uniprot audit-parity-list [--seq SEQ_ID]`
  - `uniprot audit-parity-show REPORT_ID`
  - `uniprot audit-parity-export REPORT_ID OUTPUT.json`
- shared feature-expert route: supported for stored UniProt genome projections
  via the same expert command family used by splicing/isoform inspection
  - `inspect-feature-expert SEQ_ID uniprot-projection PROJECTION_ID [--feature-key KEY]... [--feature-key-not KEY]...`
  - `render-feature-expert-svg SEQ_ID uniprot-projection PROJECTION_ID [--feature-key KEY]... [--feature-key-not KEY]... OUTPUT.svg`
  - default behavior hides UniProt `CONFLICT` annotations unless they are
    explicitly re-included with `--feature-key CONFLICT`
  - each transcript now gets its own projected protein-coverage rail, so
    missing or partial domains stay transcript-specific instead of every
    isoform inheriting the full reference-protein annotation set
  - when transcript features do not carry `cds_ranges_1based`, GENtle now
    prefers compatible `CDS` features before falling back to exon spans, which
    keeps RefSeq-style records closer to the actual encoded product
  - exported UniProt-projection SVGs now combine:
    - a coordinate-true genomic transcript/exon panel that preserves exon
      positions and introns
    - a shared genomic-exon-column transcript/product panel that reuses one
      exon-family color across aligned transcript segments and translated
      peptide segments
    - isoform-local protein axes, which make skipped-exon domain loss easier to
      read without discarding the genomic panel above
  - those CDS/exon colors are now keyed by genomic exon family/position, not by
    local segment order inside each transcript/product lane, so vertically
    matching locus exons keep the same color even when transcript boundaries
    differ slightly
  - membrane/topology-style features (`SIGNAL`, `TRANSIT`, `TOPO_DOM`,
    `TRANSMEM`, `INTRAMEM`) render in a dedicated lower band beneath the main
    protein rail so dense labels stay readable
- shared shell (`gentle_cli shell`, GUI shell): GenBank accession import
  - `genbank fetch ACCESSION [--as-id ID]`
    - `ACCESSION` is an NCBI GenBank nucleotide accession; `--as-id` names the
      local GENtle sequence id created from the fetched record.
- shared shell (`gentle_cli shell`, GUI shell): dbSNP-guided annotated region extraction
  - `dbsnp fetch RS_ID GENOME_ID [--flank-bp N] [--output-id ID] [--annotation-scope none|core|full] [--max-annotation-features N] [--catalog PATH] [--cache-dir PATH]`
    - `RS_ID` is a dbSNP identifier such as `rs9923231`; `GENOME_ID` is a
      prepared GENtle genome catalog id, and `--output-id` names the local
      sequence extracted around that variant.
    - A custom catalog whose reference identity yields no recognizable assembly
      family produces `dbsnp_assembly_check=unavailable`. The fetched slice remains
      inspectable, but allele materialization is refused even if its base matches;
      a matching base alone is not assembly or coordinate authority.
- engine operations behind those commands:
  - `FetchUniprotSwissProt`, `ImportUniprotSwissProt`, `ProjectUniprotToGenome`,
    `FetchGenBankAccession`, `FetchDbSnpRegion`
- reverse-translation is now also available through dedicated shared-shell /
  direct CLI commands:
  - `reverse-translate run PROTEIN_SEQ_ID [--output-id ID] [--speed-profile human|mouse|yeast|ecoli] [--speed-mark fast|slow] [--translation-table N] [--target-anneal-tm-c F] [--anneal-window-bp N]`
  - `reverse-translate list-reports [PROTEIN_SEQ_ID]`
  - `reverse-translate show-report REPORT_ID`
  - `reverse-translate export-report REPORT_ID OUTPUT.json`
  backed by `ReverseTranslateProteinSequence` plus persisted
  reverse-translation report inspection/export routes.
- construct-reasoning protein-to-DNA handoff is now also available through the
  shared shell:
  - `construct-reasoning build-protein-dna-handoff SEQ_ID PROTEIN_SEQ_ID [--transcript TRANSCRIPT_ID] [--projection-id ID] [--ensembl-entry ID] [--feature-query TEXT] [--ranking-goal balanced_provenance|native_fidelity|expression_optimized] [--speed-profile human|mouse|yeast|ecoli] [--speed-mark fast|slow] [--translation-table N] [--target-anneal-tm-c F] [--anneal-window-bp N] [--objective-id ID] [--graph-id ID]`
  - `construct-reasoning list-graphs [SEQ_ID]`
  - `construct-reasoning show-graph GRAPH_ID`
  - `construct-reasoning list-inspection-actions GRAPH_ID [--fact-id ID] [--annotation-id ID] [--candidate-id ID] [--evidence-id ID] [--seq-id ID] [--action-kind KIND] [--summary-id ID]`
  - `construct-reasoning run-inspection-action GRAPH_ID ACTION_ID [--word-size N] [--step N] [--max-mismatches N] [--tile-bp N] [--id DOTPLOT_ID] [--render-svg OUTPUT.svg]`
  - `construct-reasoning set-annotation-status GRAPH_ID ANNOTATION_ID draft|accepted|rejected|locked`
  - `construct-reasoning write-annotation GRAPH_ID ANNOTATION_ID`
  - `construct-reasoning export-graph GRAPH_ID OUTPUT.json`
  backed by `BuildProteinToDnaHandoffReasoning` plus the existing persisted
  construct-reasoning graph store.
  - `construct-reasoning show-graph` now returns both the full portable graph
    and a compact CLI-facing `summary` block:
    - `summary_lines`
    - `warning_lines`
    - `fact_summaries`
    - graph-level `inspection_actions[]` entries for deterministic
      repeat/similarity dotplot handoffs, including `action_id`,
      `rationale`, `driving_evidence_ids[]`, source fact/annotation/summary
      ids, mode, focus range, and optional RepeatMasker/UCSC `rmsk`-backed
      repeat-family provenance
    - current fact summaries now include adapter-capture review plus the new
      similarity-derived predictor rows for PCR/amplification,
      nanopore/direct-sequencing, repeat-driven mapping, and cloning stability
    - repeat/similarity fact summaries expose `task_severities[]` rows with
      task (`pcr`, `nanopore_sequencing`, `read_mapping`,
      `cloning_stability`, `construct_maintenance`), explicit objective
      applicability/basis, intrinsic `base_severity`/`base_score`, transparent
      `objective_adjustment`, effective severity/score, rationale, and
      supporting evidence ids, plus compact `task_severity: ...` detail lines
    - construct objectives may declare authoritative `intended_tasks[]`;
      missing intent retains conservative legacy positive inference while an
      explicit empty list means none of the current task vocabulary applies
    - repeat/mobile-element facts summarize overlapping materialized
      RepeatMasker/UCSC `rmsk`-style annotations as
      `curated_repeat_support[]` rows with repeat name/class/family and
      supporting evidence ids, while non-overlapping rmsk rows do not upgrade
      unrelated internal predictions
  - `construct-reasoning list-inspection-actions` returns the same graph-level
    `inspection_actions[]` objects, filtered by source fact/annotation/summary
    ids, candidate ids, driving evidence ids, sequence id, or action kind when
    requested, so CLI/agent/ClawBio layers do not rediscover GUI dotplot
    affordances from labels.
    Responses include `snapshot_status` (`current|stale|unknown` plus reasons),
    and action records can carry typed `repeat_family_provenances[]` for all
    overlapping curated families rather than one parsed note string.
  - `construct-reasoning run-inspection-action` resolves one `action_id`,
    feeds its mode and focus range to the shared `ComputeDotplot` operation,
    stores the resulting dotplot payload, and optionally invokes
    `RenderDotplotSvg` for an evidence artifact. The structured response also
    includes the resolved `compute_parameters` block used for the shared
    operation. The stored dotplot and its list summary retain `op_id`, `run_id`,
    and a typed `gentle.dotplot_inspection_provenance_citation.v1` citation to
    the graph, action, rationale, source facts/annotations/candidates/summaries,
    driving evidence, fingerprint, and resolved dotplot parameters. A
    fingerprinted stale graph is rejected until the reasoning build route that
    created it is rerun, preventing old action ranges from being run against
    changed sequence/features, objective intent, or reasoning rules. Request or
    source mismatches persist as `status=fail`; unverifiable legacy snapshots
    remain `unknown`. Manual dotplots omit the citation rather than recording a
    failed one.
  - `construct-reasoning set-annotation-status` updates one persisted
    annotation candidate in place and returns:
    - the updated portable graph
    - the updated `annotation_candidate`
    - the same shared `summary` block exposed by `construct-reasoning show-graph`
  - `construct-reasoning write-annotation` materializes one accepted or locked
    generated annotation candidate as an ordinary sequence feature and returns:
    - the refreshed portable graph
    - the refreshed or already-backed `annotation_candidate`
    - a `writeback` report (`gentle.annotation_candidate_writeback.v1`) with
      `created`, `already_present`, and the resulting `feature_id`
    - the same shared `summary` block exposed by `construct-reasoning show-graph`
  - for adapter/linker restriction-capture facts, that summary now surfaces the
    same shared-engine review as the GUI inspector:
    - per-motif conflicts across capture plus retrieval sites
    - the stronger `all named adapter motifs already occur on the insert` case
    - `methylation may rescue this, but the enzyme-specific methylation
      knowledge base is still incomplete`
- additional protein-sequence operations are still available through the shared
  engine contract (`apply_operation` / workflow JSON):
  - `ImportUniprotEntrySequence`
  - `DeriveProteinSequences`
    - transcript-first and self-sufficient; UniProt is optional comparison
      evidence, not the source of truth for what peptide products exist
  - protein and peptide molecule labels are treated as one first-class
    `protein` family for shared import/export and FASTA metadata purposes

## NCBI Taxonomy And Codon-Optimisation Preparation

Taxonomy answers **which organism** and **which genetic code**; it does not
measure how often that host uses synonymous codons. The expression host may
differ from the source organism of your protein. GENtle now keeps these inputs
separate, without changing DNA or invoking either existing sequence designer.

Commands use the shared engine in the CLI, GUI Shell, MCP generic `op`,
JS/Lua shell wrappers and Python's operation wrapper:

```sh
gentle_cli taxonomy fetch 9606
gentle_cli taxonomy resolve @taxonomy-query.json
gentle_cli codon-optimization prepare @codon-preparation.json
```

MCP's generic `op` tool retains its existing `confirm=true` requirement, including
for these read-only operations. This is adapter approval, not a project mutation.

`9606` is the NCBI **organism TaxId** for human, not a GeneID, HGNC identifier,
GenBank accession or local sequence ID. Fetch explicitly contacts NCBI Datasets
over HTTPS for that one positive numeric TaxId. It has a 30-second timeout and
8-MiB response limit; it does not fetch descendants, download the full taxonomy,
install tools, cache files or save project content. Agent/tool approval gates
remain applicable. The report retains the endpoint, response digest, retrieval
time, parsed records and raw JSON. A live response is not a pinned NCBI release.

For offline reuse, save just the raw provider response (the `jq` JSON processor
is optional tooling, not a GENtle dependency):

```sh
gentle_cli taxonomy fetch 9606 > taxonomy-fetch.json
jq '.result.ncbi_taxonomy.raw_response' taxonomy-fetch.json > ncbi-taxonomy.json
```

Alternatively use an NCBI Datasets taxonomy JSON/JSONL export you already have.
The offline query file is:

```json
{
  "schema": "gentle.ncbi_taxonomy_query.v1",
  "snapshot": {
    "path": "ncbi-taxonomy.json",
    "snapshot_label": "NCBI response saved 2026-12-04"
  },
  "query": "9606"
}
```

An optional `snapshot.expected_sha256` must be `sha256:` plus the exact raw
file's 64 lowercase digest characters. GENtle always reports the actual digest;
if an expected digest is supplied, changes including LF/CRLF conversion are
refused, not normalized away. The label is caller-declared provenance, not a
verified NCBI version. Local resolution never contacts a server. It accepts a
Datasets API `reports` envelope or taxonomy JSONL rows, with snake-case API or
camel-case export field names; it does not accept a full taxdump archive.
Paths inside JSON are relative to the process working directory, not the
request file's directory; use absolute paths for portable scripted invocations.

Queries resolve a primary TaxId, an explicitly recorded secondary TaxId, or an
exact scientific/common name (ASCII case-insensitive). Ambiguity is returned,
not resolved by taking the first hit. A missing ID means not found **in this
snapshot**, not deleted from NCBI. A paginated source cannot establish unique
name resolution or absent IDs. Duplicate primary IDs are refused. Parent IDs
retain provider order; the named-rank classification is not a complete lineage
reconstruction. Snapshots are limited to 8 MiB and 1,024 records; use selected
organisms rather than a whole-taxonomy export.

Saving or reformatting `raw_response` with `jq` changes its bytes: bind the saved
file's digest, not the digest of the original live HTTP response.

For preparation, embed the same query and explicitly choose the compartment:

```json
{
  "schema": "gentle.codon_optimization_preparation_request.v1",
  "host": {
    "schema": "gentle.ncbi_taxonomy_query.v1",
    "snapshot": {
      "path": "ncbi-taxonomy.json",
      "snapshot_label": "NCBI response saved 2026-12-04"
    },
    "query": "9606"
  },
  "compartment": "primary"
}
```

Compartments are `primary`, `mitochondrial`, `plastid`, or `hydrogenosome`.
Primary also covers organisms without a nucleus. A missing organelle code never
falls back to primary or code 1. Unsupported bundled codes remain unavailable.
The report binds the actual bundled code asset and its explicit 64-triplet
elongation mapping; `*` means stop. It does not model initiation, context-specific
stop interpretation, RNA editing or translation exceptions.

Without quantitative usage data the status is `needs_usage_profile`, not
optimised or ready for expression. The existing preferred-codon CSV is not
substituted. To supply data, add:

```json
"usage_profile": {
  "path": "host-codon-counts.json",
  "expected_sha256": "sha256:ACTUAL_64_LOWERCASE_HEX_DIGEST"
}
```

The count file uses `gentle.codon_usage_profile.v1` with `tax_id` (resolved
primary ID), `compartment`, `genetic_code_id`, nonempty `source`, `version`,
`derivation`, and `counts`: exactly all 64 distinct uppercase DNA triplets,
including stops, each with a nonnegative integer count. Declare the real source
and selection/derivation (such as which CDS collection); do not invent counts
from an organism name or convert frequencies to fictitious observations.
Profile identity must match exactly: no ancestor, related species or strain
fallback. Missing, negative, duplicate or overflowing counts are refused.
Zero observations remain zero; a sense-codon family with no observations yields
`usage_profile_incomplete`, with the missing families named. No smoothing or
zero-frequency repair is performed.

#### Include A GenScript Reference

Instead of entering or converting the counts, select the host on the
[GenScript codon-frequency page](https://www.genscript.com/tools/codon-frequency-table),
display its table, and save that result as a UTF-8 HTML file. Submit the
saved page directly in the same `usage_profile` slot:

```json
"usage_profile": {
  "path": "genscript-saved-page.html",
  "expected_sha256": "sha256:ACTUAL_64_LOWERCASE_HEX_DIGEST",
  "format": {"kind": "genscript_html", "snapshot_label": "Browser capture 2026-12-10"}
}
```

GENtle reads the integer **Number** columns, not the rounded frequencies,
and hashes the exact saved HTML. It accepts a single table with a printed
host name matching the resolved scientific name, and a displayed
`Standard` code matching NCBI primary code 1. It checks all displayed
residues. A synonym, strain mismatch, or code 11 binding is not
silently treated as a match. If the printed identity is insufficient,
use a separately documented, matching JSON profile instead.

The assessment also accepts this source via `preparation.usage_profile`.
No project or sequence data is sent to GenScript. The citation identifies
the user-saved page and capture label, not a verified vendor database release
or an independently reconstructed CDS collection. GENtle does not bundle
the table or fetch it in the background.

`inputs_prepared` only means the supplied host/code/count inputs are consistent.
`optimizer_available` and `optimization_performed` remain false. This route
does not calculate CAI/tAI, rank or generate DNA, claim improved expression,
transfer an approval, or change the existing reverse-translation and synthetic
motif/GC-design semantics. Quantitative objectives, explicit CDS/protein
invariants and an independently reviewable optimiser are later work.

Sources: [NCBI taxonomy metadata](https://www.ncbi.nlm.nih.gov/datasets/docs/v2/how-tos/taxonomy/taxonomy/),
[Datasets taxonomy schema](https://www.ncbi.nlm.nih.gov/datasets/docs/v2/reference-docs/data-reports/taxonomy/),
and [NCBI genetic codes](https://www.ncbi.nlm.nih.gov/Taxonomy/taxonomyhome.html/index.cgi?chapter=tgencodes).

### Read-Only Codon-Usage Assessment

`gentle_cli codon-optimization assess @assessment.json` counts the internal
codons of one explicitly declared synthetic insert against your supplied
reference profile. It does not choose codons, calculate a score or write DNA.
For example, the following hand-written toy request wraps the same preparation
inputs; replace the marked digests with hashes of the actual local files:

```json
{
  "schema": "gentle.codon_usage_assessment_request.v1",
  "purpose": "synthetic_coding_insert",
  "target": {"kind": "inline_sequence", "sequence": "ATGAAATAA"},
  "cds": {"start_0based": 0, "end_0based_exclusive": 9},
  "protein_sequence": "MK",
  "preparation": {
    "schema": "gentle.codon_optimization_preparation_request.v1",
    "host": {
      "schema": "gentle.ncbi_taxonomy_query.v1",
      "query": "9606",
      "snapshot": {
        "path": "ncbi-taxonomy.json",
        "snapshot_label": "locally saved reference",
        "expected_sha256": "sha256:TAXONOMY_FILE_DIGEST"
      }
    },
    "compartment": "primary",
    "usage_profile": {
      "path": "host-codon-counts.json",
      "expected_sha256": "sha256:PROFILE_FILE_DIGEST"
    }
  }
}
```

Use `{"kind":"loaded_sequence","seq_id":"ID"}` instead to read an existing
linear DNA sequence (supply its project to the CLI). The CDS is explicitly
forward, contiguous, zero-based half-open and at most 12,000 bases within
bounded ACGT DNA. Its literal ATG and terminal stop are reported separately
and omitted from occurrence rows; the supplied protein includes the initial
M but no terminal stop. Assessment admits only the primary compartment with
code 1 or 11; this does not change codes supported by preparation.

Read `result.codon_usage_assessment`. Rows are ordered by triplet and report
`cds_occurrences`, `reference_count`, `reference_synonym_max_count` and
`reference_family_total`. Read the count/max pair as an exact ratio: a zero
count in a populated family is a valid observation, not missing evidence.
Reference counts and totals are decimal strings, so even large integers survive
JavaScript parsing. The profile citation retains its total across the 64
triplets (including stops), declared derivation and raw hash.
`profile.unobserved_residues` is empty on an `assessed` report; a nonempty
list identifies an incomplete reference profile, not a feature of the CDS.

The bundled `assets/host_profiles.json` catalog describes cloning and
propagation hosts. It provides neither reference counts nor evidence of
expression, and it cannot substitute for a `gentle.codon_usage_profile.v1`.

`not_applicable` means a valid CDS with no internal sense codons.
After preparation returns a report, even one with missing evidence, the
following checks apply in order:

1. A non-primary compartment returns `unsupported_scope` with
   `reason: assessment_requires_primary_compartment`, even if the host did
   not resolve. `taxonomy_status` still reports that lookup outcome.
2. A resolved code other than 1 or 11 returns `unsupported_scope` with
   `reason: assessment_requires_code_1_or_11`. A missing code is not an
   unsupported code.
3. If the primary reference is not ready, the report returns
   `reference_unavailable` with the preparation reason, such as
   `needs_host_resolution`, `genetic_code_unavailable`, `needs_usage_profile`
   or `usage_profile_incomplete`. An unobserved sense family still makes a
   profile incomplete even if that family is absent from the target.

Malformed inputs and digest/identity mismatches detected during preparation
remain errors. CDS shape, literal ATG and protein length are checked
before preparation. Terminal/internal stops and residue agreement are checked
only after an admitted host mapping and a complete usage profile, so an
unavailable report does not certify the translation. No DNA, aggregate score,
CAI or readiness for expression is implied. GUI Shell uses the same command;
generic MCP `op` uses `AssessCodonUsage` with its existing `confirm=true` guard.

### Genomic Codon Profiles

For a complete offline replay with pinned inputs, start with the
[FUS and altFUS walkthrough](../tutorial/06-09_fus_altfus_codon_usage.md)
or [map aligned codons across species](../tutorial/06-10_map_codon_usage_across_species.md).

Use the shared `op` route from CLI, GUI Shell, MCP, JS or Lua. Freeze the
locus before analysis; use the exact raw lookup and raw sequence byte hashes
from the stored entry. A local inline reference instead takes forward-strand
bases, their SHA-256, source, full native interval and transcript records.
GENtle does not fetch a reference, find alternative ORFs or infer orthology.

```bash
gentle_cli --state frozen.gentle.json ensembl-gene fetch FUS --species homo_sapiens --assembly GRCh38 --entry-id fus-grch38
gentle_cli --state frozen.gentle.json shell 'op @genomic-codons.json' > result.json
jq '.result.genomic_codon_profile' result.json > report.json
```

In `genomic-codons.json`, wrap the request as
`{"BuildGenomicCodonProfile":{"request":{...}}}`. Set `schema` to
`gentle.genomic_codon_profile_request.v1` and supply:

- `loci`: each locus has an `id`, `tax_id`, `genetic_code_id`, and a
  `reference`. For `kind: ensembl_entry`, give `entry_id`, `assembly`,
  `lookup_sha256` and `sequence_sha256` as lowercase hex. For `kind: inline`,
  give `assembly`, `contig`, `start_1based`, `sequence`, `sequence_sha256`,
  `source` and `transcripts`. An empty `selected_transcripts` list means all;
  otherwise use exact versioned accessions.
- `additional_orfs`: a list on a locus. Each item binds an exact
  `transcript` to an `orf` carrying `id`, `evidence`, `source`,
  `expected_length_aa` or `expected_protein`, and `geometry`. A
  `transcript_span` is zero-based, half-open in the spliced transcript in
  translation order and includes the stop. `genomic_endpoints` accepts
  inclusive CDS endpoints and checks the immediately adjacent spliced triplet
  for the stop only when the annotation excludes it. `partial` and
  `unresolved` are explicit inventory outcomes. V1 supports literal ATG
  starts, ordinary table-specific stops, and unambiguous CDS bases only.
- `usage`: optional pinned taxonomy and codon-count preparation input.
  Bind it to the native species and translation table, not a heterologous
  expression host. For stored Ensembl entries the resolved species must
  agree with the annotation. The report retains the usage SHA, provenance and
  compartment. A zero numerator with a positive synonymous maximum is an
  observed zero; missing counts or an unobserved family yield no value.
- `alignments`: explicit `protein` or `pfam_match_columns` rows, with
  `relationship` (`ortholog`, `paralog`, or `protein_domain`) and `source`.
  Each member binds `track: {locus, transcript, orf}` and supplies uppercase
  `aligned` residues and parallel `residues_1based` positions; a hyphen must
  pair with a null. Optional `lineage` counts are distinct labelled eligible
  lineages, not weights. The engine verifies each residue. Unaligned
  residues remain in the native panels. Mapping errors reject comparison;
  absent metric evidence does not. Stats use unweighted mapped internal
  codons, separately counting eligible and scored codons, with
  amino-acid-specific strata. Different scored compartments cannot be pooled.
- `overlaps`: optional named `first` and `second` track keys on the same
  bound locus. Only internal codons whose three positions are all in the
  shared genomic CDS footprint count. Each side reports a distribution and
  its own denominators, not a score sum.

Set `include_svg: true` to receive native, overlap and alignment panels.
For example, write the first native SVG and tabulate its codons:

```bash
jq -r '.figures[] | select(.id == "Human FUS" and .kind == "native_genomic") | .svg' report.json > fus.svg
jq -r '.loci[] as $l | $l.transcripts[] as $t | $t.orfs[] as $o | $o.codons[] |
  [$l.assembly,$l.contig,$t.strand,$t.transcript,$o.id,$o.evidence,.index_1based,.triplet,.residue,
   (.genomic_positions_1based[]),.usage.reference_count,.usage.reference_synonym_max_count] |
  @tsv' report.json > codons.tsv
```

The three genomic coordinates are 1-based in translation order, including
on reverse strands and across introns. The ratio is a descriptive reference
frequency, not a translation-speed or expression estimate. Protein columns
do not lift genomic coordinates between assemblies.

#### Compare a saved UniProt feature with its flanks

Add a `feature_profiles` array inside the same request. This example fragment
uses the synthetic identifiers from the
[offline regression](../../src/engine/analysis/genomic_codon_profile_tests.rs).
Replace the placeholder with the lowercase SHA-256 of the stored
`raw_swiss_prot_text` bytes, including their original line endings, without
a `sha256:` prefix. Use the actual project entry ID, not a search alias.

```json
{
  "feature_profiles": [{
    "track": {"locus": "A", "transcript": "plus.1", "orf": "primary"},
    "entry_id": "TOY1",
    "uniprot_sha256": "<64 lowercase hex characters>",
    "isoform": "TOY1-1",
    "feature_indices_1based": [1, 2, 3],
    "flank_residues": 3
  }]
}
```

Select by row number in the **entire** parsed UniProt feature table. Use the
displayed isoform ID or, if no alternative products are declared, the primary
accession. An exact match to the full translated ORF is required. Check the
profile and feature statuses before interpreting the windows. The operation
does not download Pfam or infer a domain span from a family identifier.

Read the report in N-to-C order. Each feature has an N-terminal flank, core
and C-terminal flank. Compare their actual lengths and scored counts, not
just the requested width. A short loop between helices can appear in both
flanks; `shared` identifies such repeated residues within the selection.
For each point, look up `codons[residue_1based - 1]` on its selected ORF to
recover the triplet and its three positions, even across a splice junction.

```bash
jq '.feature_profiles[] | {accession, status, features: [.features[] |
  {kind, raw_location, status, windows: [.windows[] |
    {region, covered_residues, eligible, scored, missing, zero_count, mean_bits}]}]}' report.json
```

The [two log scores](../protocol.md#uniprot-feature-windows) describe codon
usage. Neither shows that an ORF is translated, how fast it is translated,
or how a membrane protein inserts. This optional comparison adds JSON only;
the existing SVG panels are unchanged.

## Protease Catalogs and Digestion

- `proteases list [--filter TEXT] [--output OUTPUT.json]`
  - Lists the built-in protease catalog through one deterministic JSON report.
  - Search matches the curated biotech-facing metadata now carried by the
    protease rows:
    - names and aliases
    - cleavage-pattern notation
    - specificity summaries
    - common applications such as `proteomics` or `tag_removal`
  - Catalog rows also drive the shared protein-digest operation below.
- `proteases show QUERY [--output OUTPUT.json]`
  - Resolves one protease by exact name or alias first, then by unique
    catalog-search match.
  - Useful for sequence-specific tag-cleavage proteases such as `TEV protease`,
    `HRV 3C protease`, `Thrombin`, `Factor Xa`, or residue-specific entries
    such as `Trypsin`.
- `proteases digest SEQ_ID PROTEASE[,PROTEASE...] [--output-prefix PREFIX] [--min-length-aa N] [--predict-only]`
  - Predicts cleavage sites on a first-class protein/peptide sequence using the
    built-in protease catalog and returns
    `gentle.protease_digest_report.v1`.
  - By default the predicted peptide products are materialized as first-class
    `peptide` sequences with source-protein and transcript-derived provenance
    qualifiers when the source protein carries them.
  - `--predict-only` keeps the operation report-only and does not create
    sequence entries; `--min-length-aa` filters short peptide products.
- `proteases digest-gel-svg SEQ_ID PROTEASE[,PROTEASE...] OUTPUT.svg [--min-length-aa N] [--ladder NAME] [--ladders CSV]`
  - Renders the same prediction-only protease digest as a protein-gel SVG using
    the shared protein ladder renderer.
  - The operation still returns `gentle.protease_digest_report.v1`, so ClawBio
    can combine a compact structured digest report with the PNG raster that the
    wrapper derives from the declared SVG artifact.

<!-- manual-page-nav:start -->

---

[CLI Manual](../cli.md) | [Previous: Isoform Architecture and Genomic Regions](isoform-architecture.md) | [Next: Primer Design and Handoff](primers.md)
<!-- manual-page-nav:end -->
