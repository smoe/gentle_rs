# Gene Groups and Gene Sets

<!-- manual-counterparts:start -->
Related GUI reference: [Gene Set Inspector And Collection Operations](../gui/gene-set-inspector-and-collection-operations.md).
These topic links do not imply identical feature coverage across interfaces.
<!-- manual-counterparts:end -->

- Shared shell:
  - Commands:
    - `gene-groups list [--catalog PATH] [--filter TEXT] [--output OUTPUT.json]`
    - `gene-groups show GROUP_ID [--catalog PATH] [--output OUTPUT.json]`
    - `gene-groups resolve TOKEN [--catalog PATH] [--output OUTPUT.json]`
    - `gene-groups doctor [--catalog PATH] [--output OUTPUT.json]`
    - `gene-groups draft --description TEXT [--member SYMBOL] [--candidate SYMBOL=EVIDENCE] [--go GO:NNNNNNN] [--output GROUP.json]`
    - `gene-sets resolve [GROUP_ID|--group GROUP_ID|--members A,B|--go GO:NNNNNNN|--neighbors GENE --flank-genes N|--random-size N --seed N] [--genome GENOME_ID] [--output OUTPUT.json]`
    - `gene-sets check-background FOREGROUND BACKGROUND`
    - `gene-sets compare-groups --limma @REQUEST.json` (inspect the selection, optionally add groups as below)
    - `gene-sets heatmap (--comparison PATH | --report LABEL PATH --report LABEL PATH [--report LABEL PATH ...]) [--view groups|shared-genes] [--metric fold|adjusted-p] [--scale-max N] [--format json|tsv|svg]`
    - `gene-sets gene-heatmap (--comparison PATH | --report LABEL PATH --report LABEL PATH [--report LABEL PATH ...]) --group LABEL [--probe-audit JSON_OR_@FILE] [--sort gene-id|selected-first|conflicts-first] [--filter all|selected|multiple|conflicts|missing] [--search TEXT] [--scale-max N] [--format json|tsv|svg]`
    - `gene-sets expression-map SEQ_ID (--comparison PATH | --report LABEL PATH --report LABEL PATH [--report LABEL PATH ...]) --group LABEL --probe-audit JSON_OR_@FILE --column LABEL [--column LABEL ...] [--range START..END] [--scale-max N] [--format json|tsv|svg]`
    - `gene-sets probe-transcripts SEQ_ID (--comparison PATH | --report LABEL PATH --report LABEL PATH [--report LABEL PATH ...]) --group LABEL --probe-audit JSON_OR_@FILE --column LABEL [--column LABEL ...] [--scale-max N] [--format json|tsv|svg]`
    - `gene-sets probe-junctions SEQ_ID (--comparison PATH | --report LABEL PATH --report LABEL PATH [--report LABEL PATH ...]) --group LABEL --probe-audit JSON_OR_@FILE --column LABEL [--column LABEL ...] --junction-report PATH --reference-fasta PATH [--scale-max N] [--format json|tsv|svg]`
    - `gene-sets compare-groups FOREGROUND BACKGROUND --group LABEL SOURCE [--group LABEL SOURCE ...] [--enrichment hypergeometric-bh] [--format json|tsv]`
    - `gene-sets compare-groups FOREGROUND BACKGROUND --group-catalog FILE --member-kind gene_id|symbol --provider-id ID --provider-version VERSION [--list-id ID ...] [--genome ID] [--enrichment hypergeometric-bh] [--format json|tsv]`
    - `gene-sets produce direct-list --cache CACHE.json_or_tsv [--query LIST_ID] [--genome GENOME_ID] [--provider-id ID] [--provider-version VERSION] [--cache-version VERSION] [--organism NAME|--taxon-id N|--namespace NAMESPACE] [--output OUTPUT.json]`
    - `gene-sets produce ontology-assignment --cache CACHE.json_or_tsv --term GO:NNNNNNN [--ontology-namespace GO] [--evidence-code CODE] [--genome GENOME_ID] [--provider-id ID] [--provider-version VERSION] [--cache-version VERSION] [--organism NAME|--taxon-id N|--namespace NAMESPACE] [--output OUTPUT.json]`
    - `gene-sets produce co-regulated --cache CACHE.json_or_tsv --dataset DATASET_ID --contrast LABEL --score METHOD --threshold RULE --direction both|positive|negative [--relationship co-regulated|anti-co-regulated|manual] [--genome GENOME_ID] [--output OUTPUT.json]`
    - `gene-sets create-pool RESOLUTION_ID --member-container MEMBER_ID=CONTAINER_ID [--member-container MEMBER_ID=CONTAINER_ID ...] [--output-prefix PREFIX] [--container-name NAME] [--preview | --apply --expected-plan-fingerprint-sha256 SHA256] [--path REPORT.json]`
    - `gene-sets promoter-cohort GENOME_ID [--resolution RESOLUTION.json|--group GROUP_ID|--members A,B|--go GO:NNNNNNN] [--relationship manual|co-regulated|anti-co-regulated] [--output OUTPUT.json]`
    - `gene-sets regulatory-partner-screen GENOME_ID --resolution RESOLUTION.json --anchor-motif MOTIF --partner-motif MOTIF [--cutrun-support SUPPORT.json] [--max-distance-bp N] [--output OUTPUT.json]`

## Catalog Curation and Resolved Gene Sets

- `gene-groups list [--catalog PATH] [--filter TEXT] [--output OUTPUT.json]`
  - Lists deterministic local gene-group catalog entries.
  - Default discovery uses built-in, system, user, and project overlays.
  - The built-in catalog declares Gene Ontology as an external resource
    namespace (`GO`) and seeds groups such as `yamanaka_factors`.
  - The built-in catalog also seeds `regulation_of_alternative_splicing`,
    anchored to `GO:0000381` while remaining local reviewable GENtle knowledge.
  - `resources status` reports `gene_ontology` as a declared external mapping
    namespace; GO download/indexing is not implemented in this slice.
- `gene-groups show GROUP_ID [--catalog PATH] [--output OUTPUT.json]`
  - Shows one group with aliases, members, curation status, external mappings,
    and source provenance.
  - Release/runbook helpers such as
    `scripts/pancreas_gene_rna_screen.sh group-plan GROUP` consume this same
    shared output to write reviewable per-member RNA-screen command plans
    without hard-coding TP73, Gene Ontology, or any other single resource as the
    authoritative group definition.
- `gene-groups resolve TOKEN [--catalog PATH] [--output OUTPUT.json]`
  - Resolves a user token against group ids, labels, and aliases.
- `gene-groups doctor [--catalog PATH] [--output OUTPUT.json]`
  - Validates catalog overlays and reports duplicate ids, alias collisions,
    malformed memberships, malformed GO ids, mapping/resource issues, and
    source digests.
- `gene-groups draft --description TEXT [--id ID] [--label LABEL] [--short-description TEXT] [--organism NAME] [--taxon-id N] [--namespace NAMESPACE] [--alias TEXT] [--tag TEXT] [--usage TEXT] [--member SYMBOL] [--members A,B,C] [--candidate SYMBOL=EVIDENCE] [--unresolved-candidate TEXT] [--go GO:NNNNNNN] [--agent-provider NAME] [--agent-model NAME] [--agent-generated-at UTC] [--provenance TEXT] [--output GROUP.json]`
  - Creates a review-gated catalog fragment from an explicit long description
    and optional candidate members/mappings.
  - `--member` marks user-supplied candidates; `--candidate SYMBOL=EVIDENCE`
    marks agent/literature-suggested candidates and preserves the evidence
    note in the member row.
  - Output is `gentle.gene_group_draft.v1` with `review_required=true`, the
    description hash, agent provenance when supplied, member counts,
    candidate-member rows, unresolved candidates, the proposed group record,
    warnings, and the output path when a fragment was written.
  - The command never promotes the group into a trusted catalog by itself; add
    the generated fragment to a user/project catalog only after review.
- `gene-sets resolve [GROUP_ID|--group GROUP_ID|--members A,B|--go GO:NNNNNNN|--neighbors GENE --flank-genes N|--random-size N --seed N] [--genome GENOME_ID] [--catalog PATH] [--genome-catalog PATH] [--allow-draft] [--allow-deprecated] [--output OUTPUT.json]`
  - Resolves an analysis-ready gene-set operand from catalog groups, explicit
    members, local external mappings, same-chromosome neighbors, or
    deterministic random sampling.
  - The `Resolve new set` mode in `Genome > Gene Set Inspector...` constructs
    this same engine operation for all five source kinds, persists the report,
    and exposes resolved/unresolved rows plus provenance and JSON export.
  - `gene-groups resolve` identifies a catalog entry; `gene-sets resolve`
    expands genes, applies curation/member gating, deduplicates resolved
    identities, and records provenance/warnings.
- `gene-sets create-pool RESOLUTION_ID --member-container MEMBER_ID=CONTAINER_ID [--member-container MEMBER_ID=CONTAINER_ID ...] [--output-prefix PREFIX] [--container-name NAME] [--preview | --apply --expected-plan-fingerprint-sha256 SHA256] [--path REPORT.json]`
  - Converts explicit user intent, not logical membership alone, into one
    physical `Pool` container. The resolution must be complete and every member
    must bind to a distinct, exclusive singleton source container containing
    exactly one loaded sequence.
  - Preview is the default and does not mutate the project. It returns a
    `gentle.gene_set_pool_creation.v1` report with the membership lock, exact
    source snapshot hashes, planned derived aliquot ids, reserved container id,
    and `sha256_gene_set_pool_plan_v1` fingerprint.
  - Apply requires the exact preview fingerprint. It derives one lineage-linked
    aliquot sequence from each source, places the aliquots in the new physical
    pool, and retains the source containers and their latest mappings. Any
    unresolved member, missing/duplicate binding, stale source snapshot, or
    namespace drift rejects before mutation.
  - `--path` optionally writes the portable report JSON; it does not export a
    `gentle.pool.v1` artifact. Use `collections run export-pool` on the created
    container for that later handoff.
- `gene-sets check-background FOREGROUND BACKGROUND`
  - The [Gene Set Inspector](../gui/gene-set-inspector-and-collection-operations.md)
    offers the same check and can reuse both inputs in **Functional groups**.
  - For example, compare genes selected from an expression study with
    **all genes eligible for selection in that study**, not every gene in
    the genome. Supply both lists explicitly, each as a stored resolution ID
    or an `@file` produced by `gene-sets resolve --output` or `gene-sets produce`.
    No live lookup, project write or statistical test is performed.

    ```sh
    gentle_cli shell "gene-sets check-background @selected.json @assayed.json"
    ```

  - Inspect `result.gene_set_background`. Start with `context_comparison` and
    `needs_review`, then review both inputs' unresolved queries, missing IDs,
    duplicate counts and warnings. A symbol alone never supplies a gene ID.
    `id_overlap.foreground_only_gene_ids` lists selected IDs absent from the
    supplied background. An `incomplete` context allows only a text comparison
    of IDs, not an assertion that the reference releases agree. Incompatible
    or invalid references suppress the overlap. See the [protocol](../protocol.md)
    for the exact rules. No enrichment or significance is inferred.
  - Newly resolved lists with a prepared genome record the requested name and
    actual genome, the local index checksum and available reference details.
    A missing preparation checksum is not repaired by comparison. Older reports
    remain readable; if their reference declarations differ from newer ones,
    resolve both lists again against the same prepared genome.
- `gene-sets compare-groups FOREGROUND BACKGROUND --group LABEL SOURCE [--group LABEL SOURCE ...] [--enrichment hypergeometric-bh] [--format json|tsv]`
  - Which selected genes belong to each group, and how many genes in the
    experiment belong to it? Use the same two inputs as `check-background`.
    Repeat `--group` with a distinct display label and a stored resolution ID
    or `@REPORT.json`. Use `gene-sets produce ontology-assignment` for an
    assigned GO term and `gene-sets produce direct-list` for a curated list,
    such as a lab's cancer hallmark group. Supply the same prepared
    `--genome` when resolving lists: without an index, explicit members can
    have only symbols. Check `resolved_members[].gene_id` before comparing.
    Do not give raw cache files, GO terms or display labels as `--group` sources.

    ```sh
    gentle_cli gene-sets compare-groups @selected.json @assayed.json \
      --group "GO term" @term.json --group "Lab list" @custom.json > groups.json
    gentle_cli gene-sets compare-groups @selected.json @assayed.json \
      --group "GO term" @term.json --group "Lab list" @custom.json --format tsv > groups.tsv
    ```

  - JSON: read `result.gene_set_groups.background_check` first. Selected
    IDs outside the background appear in `id_overlap.foreground_only_gene_ids`
    and **do not** enter either count. For example, selected A/B/X and
    assayed A/B/C with group B/C/D give **1 of 2** selected (B, not A)
    and **2 of 3** assayed (B and C). X is excluded, D is outside the
    background. An ID may belong to multiple groups.
  - TSV: one row per requested group. Blank counts mean unavailable, not zero.
    `id_only` means the reference declarations are incomplete. Review
    `needs_review` and the JSON diagnostics before interpreting any counts.
    Missing membership in a supplied list is not evidence against a function.
    By default only counts are reported. Neither mode ranks groups or
    changes the project. See the
    [G2 report and MCP example](../protocol.md#gene-group-membership-g2).
- `gene-sets compare-groups FOREGROUND BACKGROUND --group-catalog FILE --member-kind gene_id|symbol --provider-id ID --provider-version VERSION [--list-id ID ...] [--genome ID] [--genome-catalog PATH] [--cache-dir DIR] [--organism NAME] [--taxon-id N] [--namespace NAMESPACE] [--enrichment hypergeometric-bh] [--format json|tsv]`
  - Instead of repeated `--group`, read one **local** catalog, for example a
    lab's functional groups. Record which provider and version you used.
    All groups appear in list-ID order unless you repeat `--list-id` to select
    specific groups in the requested order. No downloads or project edits.

    ```sh
    gentle_cli gene-sets compare-groups @selected.json @assayed.json \
      --group-catalog lab.gmt --member-kind symbol --provider-id lab \
      --provider-version v1 --genome "My prepared genome" --list-id Repair --list-id Cycle
    ```

  - **GMT:** one line per group with tab-separated group ID, description
    (may be empty), then one or more members. No header. Description URLs
    are not followed. **CSV/TSV:** one member per row, header `list_id`
    and either `gene_id` or `symbol`, optional `list_label`.
    **JSON:** for example
    `{"lists":[{"id":"Repair","members":["A","B"]},{"id":"Cycle","members":["B","C"]}]}`.
    These names and members are illustrative, not reference data.
  - Specify the kind of identifier, not the file format. Symbols require
    an exact, unique name match in the prepared gene index. Missing or
    ambiguous entries are reported, never guessed. Without a genome, only
    declared gene IDs are accepted; the catalog does not inherit the
    reference of the other lists. Use the same prepared genome and, where
    applicable, namespace as the selection and background. Keep the file
    and full JSON for provenance. TSV is a summary of the same rows.
  - **Optional overrepresentation test (G3), for either input form.**
    Ask whether the selected genes contain more members of a group than
    expected when sampling the same number of genes uniformly without
    replacement from the supplied background. Use the genes actually eligible
    for selection in the experiment. Choose the groups **before** inspecting
    hits and request them together, not as a series of single-group tests.

    ```sh
    gentle_cli gene-sets compare-groups @selected.json @assayed.json \
      --group Repair @repair.json --group Cycle @cycle.json \
      --enrichment hypergeometric-bh --format tsv
    ```

    Example: three of ten eligible genes belong to Repair. A selection of
    three would contain 0.9 Repair genes on average. If all three are in
    Repair, the observed/expected ratio is 3.33 and the upper-tail p-value
    is 1/120. If Cycle cannot be tested, it still occupies one of two
    places in the correction: the adjusted Repair p-value is 2/120.
    Cycle has blank statistics, not a p-value of one.

    Only comparable, review-free counts with a contrast are tested.
    Check `enrichment_status`, the mapping diagnostics and the number tested.
    A valid zero-hit group has p = 1. An ID-only comparison, unresolved
    mappings, or selected genes outside the background require review
    instead. See [G3 rules](../protocol.md#gene-group-overrepresentation-g3).
    This tests overrepresentation, not pathway activation or causation.
- `gene-sets compare-groups --limma @REQUEST.json`
  - **Which measured genes went up or down?** Use a complete, already fitted
    contrast and its matching annotation, not a hit list, a selected genomic
    region or an RMA intensity matrix. For example, take the existing
    `transcript_cluster_limma_*.tsv` and `transcript_cluster_feature_annotation.tsv`
    from [the array helper](tracks-arrays.md), or their matching probeset
    equivalents. No R, CEL processing, downloads or project import.
  - Example `up.json` (illustrative cutoffs, not defaults; replace the genome
    with a locally prepared reference matching your annotation):

    ```json
    {
      "contrast_path": "transcript_cluster_limma_treated-control.tsv",
      "annotation_path": "transcript_cluster_feature_annotation.tsv",
      "contrast": "treated-control",
      "gene_column": "gene_symbol",
      "genome_id": "Human GRCh38 Ensembl 116",
      "direction": "up",
      "min_abs_logfc": 1.0,
      "max_adj_p": 0.05
    }
    ```

    ```sh
    gentle_cli gene-sets compare-groups --limma @up.json
    gentle_cli gene-sets compare-groups --limma @up.json \
      --group-catalog local.gmt --member-kind symbol --provider-id lab \
      --provider-version v1 --genome "Human GRCh38 Ensembl 116" --format tsv
    ```

    Paths are relative to the executing process, **not** to the JSON file.
    Declare the direction as fitted; `down` selects negative logFC without
    reversing the contrast. Use `gene_id` for an explicit column of stable
    IDs. Without a prepared index these IDs permit descriptive comparisons
    only. Specify the genome independently for the request and the catalog.
  - Inspect exclusions and conflicts in the full JSON first. A gene with
    two qualifying increases counts once. If it also has a qualifying
    decrease it remains in the background but neither selection. A gene
    with only missing measurements is not in the background. Supply
    `--group` or `--group-catalog` to compare, and only then optionally
    `--enrichment hypergeometric-bh`. The adjusted p-values from limma
    filter features; the separate G3 correction concerns groups, not genes.
    See [G6 rules and MCP](../protocol.md#local-limma-selection-g6).
- `gene-sets heatmap (--comparison PATH | --report LABEL PATH --report LABEL PATH [--report LABEL PATH ...]) [--view groups|shared-genes] [--metric fold|adjusted-p] [--scale-max N] [--format json|tsv|svg]`
  - If you used **Save comparison...** in the Gene Set Inspector, supply
    just that file. No individual reports or array files are needed:

    ```bash
    gentle_cli gene-sets heatmap --comparison experiment.gentle-heatmap.json > groups.json
    gentle_cli gene-sets heatmap --comparison experiment.gentle-heatmap.json \
      --format svg > groups.svg
    ```

    This uses the saved labels, column order and colours. `--metric` and
    `--scale-max` override the corresponding display settings for this export
    only. `groups.json` is a view, like **Copy JSON**, not a comparison file.
    Keep the original file and redirect output to a different path.
  - Alternatively, repeat `--report` with saved **JSON** from `compare-groups`.
    Do not use array tables, a selection audit without groups or a TSV. Give each of
    2 to 64 reports a unique column label and a local path without `@`.
    For example, compare two independently saved selections:

    ```bash
    gentle_cli gene-sets heatmap --report Early early.json --report Late late.json > groups.json
    gentle_cli gene-sets heatmap --report Early early.json --report Late late.json \
      --metric adjusted-p --scale-max 5 --format svg > comparison.svg
    gentle_cli gene-sets heatmap --report Early early.json --report Late late.json \
      --format tsv > comparison.tsv
    ```

  - To find genes shared by several groups **in the same column**, choose
    [shared genes](../protocol.md#shared-genes-g12) with either input form:

    ```bash
    gentle_cli gene-sets heatmap --comparison experiment.gentle-heatmap.json \
      --view shared-genes --format svg > shared.svg
    gentle_cli gene-sets heatmap --report Early early.json --report Late late.json \
      --view shared-genes --format tsv > shared.tsv
    ```

    Look under `result.gene_set_heatmap.shared_genes` in JSON. The TSV
    separates overview, column, gene and pair rows. In the SVG, numbers
    count hit groups, `!` marks opposing qualifying probes and `-` means
    no recorded membership. A gene hitting group A early and B late does
    not by itself give an A/B pair. No new test is run.
  - In the default `groups` view, JSON retains source evidence, IDs, SHA-256 digests and limitations.
    TSV has one row per group and column. The SVG shows fold enrichment
    by default. For `adjusted-p` it prints the original BH-adjusted p-value
    and colours by its recorded negative log10 value. A maximum of 5 means
    a p-value of 0.00001 or smaller has the darkest colour. Changing the
    maximum changes neither the numbers nor which genes were selected.
  - Grey cells explain missing or untested values. An exclamation mark
    means GENtle cannot reliably compare membership. A gene seen only in
    Early was selected only there, not necessarily absent later. A difference
    in colour is **not** a test of change over time.
    See [G7 limits and MCP](../protocol.md#saved-group-heatmap-g7).

- `gene-sets gene-heatmap (--comparison PATH | --report LABEL PATH --report LABEL PATH [--report LABEL PATH ...]) --group LABEL [--probe-audit JSON_OR_@FILE] [--sort gene-id|selected-first|conflicts-first] [--filter all|selected|multiple|conflicts|missing] [--search TEXT] [--scale-max N] [--format json|tsv|svg]`

    Which genes contributed to a selected group, and what was measured in
    the other contrasts? Use the same comparison file or repeat `--report`
    with the original **group reports**, never both. At least one report
    needs G6 measurements for the exact group. For example, inspect genes
    with opposing qualifying probes or incomplete measurements:

    ```bash
    gentle_cli gene-sets gene-heatmap --comparison experiment.gentle-heatmap.json \
      --group "Cell cycle" --filter conflicts --format svg > conflicts.svg
    gentle_cli gene-sets gene-heatmap --comparison experiment.gentle-heatmap.json \
      --group "Cell cycle" --filter missing --format tsv > missing.tsv
    ```

    The group colour ceiling does not apply to logFC. See
    [G11 replay and MCP](../protocol.md#saved-comparison-replay-g11).
    With separate group reports, the equivalent input syntax is:

    ```bash
    gentle_cli gene-sets gene-heatmap --report Early early.json --report Late late.json \
      --group "Cell cycle" --sort selected-first > genes.json
    gentle_cli gene-sets gene-heatmap --report Early early.json --report Late late.json \
      --group "Cell cycle" --filter selected --scale-max 1.5 --format svg > genes.svg
    gentle_cli gene-sets gene-heatmap --report Early early.json --report Late late.json \
      --group "Cell cycle" --filter conflicts --format tsv > conflicts.tsv
    ```

    `--group` is the exact label (list ID for a catalog). The default includes
    all recorded members, not just hits. `--filter selected` keeps whole rows
    selected in at least one column, including below-threshold values elsewhere.
    `--filter conflicts` requires opposing probes that met the original
    thresholds, not just opposite signs. `--filter missing` includes a gene
    when any column lacks a probe or a complete measurement.
    `--search` matches part of a gene or probe ID without regard to case.
    `--scale-max` changes only the symmetric logFC colour limit (default 2).
    See [G8 evidence and MCP](../protocol.md#saved-gene-heatmap-g8).

    **Additional probe annotation (G13).** If the mapping used to assign
    genes has no positions, keep that original TSV and supply a separate
    coordinate TSV. Both need an exact `feature_id` column. For example,
    a synthetic `audit.json` for one gene in one displayed column:

    ```json
    {
      "column": "Early", "gene_id": "GENE_A",
      "original_path": "original_mapping.tsv",
      "coordinates_path": "additional_positions.tsv",
      "genome_id": "assembly.1", "coordinate_system": "one_based_inclusive"
    }
    ```

    ```bash
    gentle_cli gene-sets gene-heatmap --comparison experiment.gentle-heatmap.json \
      --group "Cell cycle" --probe-audit @audit.json > checked.json
    ```

    The same option works with repeated `--report`. Only JSON is supported
    for this check. Inspect `result.gene_heatmap.probe_audit.rows`, not just
    the command exit code: individual features can be missing or ambiguous.
    To repeat against identical coordinate bytes, copy `coordinates_sha256`
    from the audit into `expected_coordinates_sha256` in the request.
    See [file requirements and outcomes](../protocol.md#additional-probe-annotation-g13).
- `gene-sets expression-map SEQ_ID (--comparison PATH | --report LABEL PATH --report LABEL PATH [--report LABEL PATH ...]) --group LABEL --probe-audit JSON_OR_@FILE --column LABEL [--column LABEL ...] [--range START..END] [--scale-max N] [--format json|tsv|svg]`
  - **Map stored expression values (G16).** Which parts of the loaded
    sequence did the probes for `GENE_A` cover in Early and Late? Use
    the G13 `audit.json` above. Name the linear DNA sequence in the
    project explicitly. Its verified anchor must match the declared genome.
    For example, with a window named `locus` at least 500 bases long:

    ```bash
    gentle_cli --state project.gentle.json gene-sets expression-map locus \
      --comparison experiment.gentle-heatmap.json --group "Cell cycle" \
      --probe-audit @audit.json --column Early --column Late > map.json
    gentle_cli --state project.gentle.json gene-sets expression-map locus \
      --comparison experiment.gentle-heatmap.json --group "Cell cycle" \
      --probe-audit @audit.json --column Early --column Late \
      --range 101..500 --scale-max 3 --format svg > map.svg
    gentle_cli --state project.gentle.json gene-sets expression-map locus \
      --report Early early.json --report Late late.json --group "Cell cycle" \
      --probe-audit @audit.json --column Early --column Late \
      --range 101..500 --scale-max 3 --format tsv > map.tsv
    ```

    The range counts bases **within the loaded sequence**, starting at 1
    and including both ends. Omit it for the whole sequence. Each `--column`
    names a comparison label, not a contrast formula. Tracks follow the
    original comparison order. `--scale-max` changes only the colour scale
    (default 2, range 0.01 to 1000).

    Inspect `result.gene_expression_map.lanes[].probes[]` or the TSV if
    a mark is missing. A probe outside the crop is different from one
    without a confirmed position. A junction can have just one visible
    edge. The command never adds annotations or recalculates expression.
    See [coordinates, exclusions and MCP](../protocol.md#expression-map-replay-g16).
- `gene-sets probe-transcripts SEQ_ID (--comparison PATH | --report LABEL PATH --report LABEL PATH [--report LABEL PATH ...]) --group LABEL --probe-audit JSON_OR_@FILE --column LABEL [--column LABEL ...] [--scale-max N] [--format json|tsv|svg]`
  - **Which annotated transcripts could a probe distinguish by position?**
    G17 compares the same checked probes as G16 with the transcript
    features on the loaded sequence. Use the `audit.json` above. The
    transcript features need the exact `gene_id` (here `GENE_A`), an
    identifier and exon structure. GENtle does not guess from a gene
    name or treat the span of a gene as one exon.

    ```bash
    gentle_cli --state project.gentle.json gene-sets probe-transcripts locus \
      --comparison experiment.gentle-heatmap.json --group "Cell cycle" \
      --probe-audit @audit.json --column Early --column Late > matrix.json
    gentle_cli --state project.gentle.json gene-sets probe-transcripts locus \
      --comparison experiment.gentle-heatmap.json --group "Cell cycle" \
      --probe-audit @audit.json --column Early --column Late --format svg > matrix.svg
    gentle_cli --state project.gentle.json gene-sets probe-transcripts locus \
      --report Early early.json --report Late late.json --group "Cell cycle" \
      --probe-audit @audit.json --column Early --column Late --format tsv > matrix.tsv
    ```

    In the SVG, read across a probe row. `E2` means that the entire
    interval fits inside that model's second local exon. `E1 > E2` means
    that both positions match the boundaries of consecutive exons.
    If another transcript has an extra exon between these positions,
    its cell says `not adjacent`. Neither an isolated edge nor partial
    overlap is a complete match. `?` means insufficient evidence, not
    absence. Exon numbers are local to **each model**.

    The last columns show saved logFC by contrast. Colour limits affect
    display only. The comparison uses the whole loaded locus, so `--range`
    is not accepted. A match in only one of several models is a clue
    about geometry, **not** proof that this isoform was expressed or
    that the probe binds uniquely. See [G17 and MCP](../protocol.md#probe-transcript-matrix-g17).
- `gene-sets probe-junctions SEQ_ID (--comparison PATH | --report LABEL PATH --report LABEL PATH [--report LABEL PATH ...]) --group LABEL --probe-audit JSON_OR_@FILE --column LABEL [--column LABEL ...] --junction-report PATH --reference-fasta PATH [--scale-max N] [--format json|tsv|svg]`
  - **Did the RNA reads show the same splice junction as the array probe?**
    Start with the G17 locus and probe audit above. Supply a completed
    J1 `report.json` with its `artifacts/` directory and the original,
    uncompressed reference FASTA used for the RNA evidence. Neither a
    sequence excerpt nor an assembly name alone is sufficient.

    ```bash
    gentle_cli --state project.gentle.json gene-sets probe-junctions locus \
      --comparison experiment.gentle-heatmap.json --group "Cell cycle" \
      --probe-audit @audit.json --column Early --column Late \
      --junction-report "RNA assessment/report.json" --reference-fasta genome.fa \
      --format svg > junctions.svg
    ```

    Omit `--format` for JSON or use `--format tsv` for one row per probe
    and column. Read `exact` as **both** exon boundaries agreeing, even on a
    reverse window. A one-base shift is not a match. `not_observed_in_report`
    means this report has no such skip, not that splicing was absent.
    `not_assessable` indicates insufficient evidence; `not_junction` marks
    interval probes. Blank RNA counts are not zeros.

    The RNA counts belong to the whole J1 report, not to the individual
    array contrasts. Never sum counts across rows sharing a junction ID.
    No isoform expression or unique probe binding follows from agreement.
    See [G19 and MCP](../protocol.md#probe-junction-evidence-g19).
- `gene-sets produce direct-list --cache CACHE.json_or_tsv [--query LIST_ID] [--genome GENOME_ID] [--provider-id ID] [--provider-version VERSION] [--cache-version VERSION] [--organism NAME|--taxon-id N|--namespace NAMESPACE] [--filter FIELD=VALUE] [--output OUTPUT.json]`
  - Reads a local direct gene-list cache and emits a
    `gentle.gene_set_resolution.v1` report with
    `producer.producer_kind="direct_gene_list"`.
  - JSON caches can use schema `gentle.gene_set_direct_list_cache.v1` with
    top-level `members[]` or `lists[]` entries selected by `--query`.
    TSV/CSV caches use `symbol` or `gene_id` columns and may include
    `list_id`/`list_label` for query selection.
  - Candidate members are resolved through the existing `explicit_members`
    resolver, so genome-coordinate resolution, duplicate collapse, and
    unresolved-member reporting match `gene-sets resolve --members`.
  - The route is offline-only. It requires provider provenance plus
    provider/cache version metadata and at least one interpretation context
    field (`organism`, `taxon_id`, or `symbol_namespace`) from the cache or
    CLI flags.
- `gene-sets produce ontology-assignment --cache CACHE.json_or_tsv --term GO:NNNNNNN [--ontology-namespace GO] [--evidence-code CODE] [--genome GENOME_ID] [--provider-id ID] [--provider-version VERSION] [--cache-version VERSION] [--organism NAME|--taxon-id N|--namespace NAMESPACE] [--filter FIELD=VALUE] [--output OUTPUT.json]`
  - Reads a local ontology-assignment cache and emits a
    `gentle.gene_set_resolution.v1` report with
    `producer.producer_kind="ontology_assignment"`.
  - JSON caches can use schema
    `gentle.gene_set_ontology_assignment_cache.v1` with assignment arrays
    named `assignments`, `terms`, `ontology_terms`, `entries`, or `rows`.
    TSV/CSV caches use term columns such as `term`, `term_id`, or `go_id` plus
    `symbol` or `gene_id`.
  - `--evidence-code CODE` is recorded as a structured
    `evidence_code=CODE` filter and filters assignment rows before member
    resolution. Additional `--filter FIELD=VALUE` constraints are also stored
    and applied to assignment rows.
  - This route is distinct from `gene-sets resolve --go GO:NNNNNNN`, which
    resolves local GENtle catalog groups that cite the GO term. Ontology
    assignment retrieval resolves provider/cache membership rows through
    `explicit_members`.
  - The route is offline-only. A term with no matching assignment rows returns
    an unresolved term row plus a warning rather than silently returning an
    empty success.
- `gene-sets produce co-regulated --cache CACHE.json_or_tsv --dataset DATASET_ID --contrast LABEL --score METHOD --threshold RULE --direction both|positive|negative [--relationship co-regulated|anti-co-regulated|manual] [--genome GENOME_ID] [--provider-id ID] [--provider-version VERSION] [--cache-version VERSION] [--organism NAME|--taxon-id N|--namespace NAMESPACE] [--filter FIELD=VALUE] [--output OUTPUT.json]`
  - Reads a local expression/regulatory cohort cache and emits a
    `gentle.gene_set_resolution.v1` report with
    `producer.producer_kind="co_regulated_cohort"` and
    `co_regulated_metadata`.
  - JSON caches can use schema `gentle.gene_set_co_regulated_cache.v1` with
    row arrays named `rows`, `records`, `members`, or `entries`. TSV/CSV
    caches use `dataset_id`, `contrast`, `symbol`/`gene_id`, and a numeric
    score column such as `score`, `value`, `logfc`, or the method named by
    `--score`.
  - `--threshold` accepts `score>=N`, `score>N`, `score<=N`, `score<N`,
    `abs>=N`, or `abs>N`. `--direction` accepts `both`, `positive`, or
    `negative`.
  - The default relationship is `co-regulated` for this route, but callers can
    record `manual` or `anti-co-regulated`. The relationship is preserved as an
    expectation in metadata; it is not a computed regulatory verdict.
  - The route is offline-only and does not run expression quantification or
    regulatory inference. It materializes candidate members from an existing
    local cache.
  - Produced gene-set reports are persisted as logical lineage artifacts.
    `render-lineage-svg` renders them as `GeneSet` nodes linked to their
    producer operation and downstream promoter/CUT&RUN analysis reports, not as
    sequence or pool nodes.
- `gene-sets promoter-cohort GENOME_ID [--resolution RESOLUTION.json|--group GROUP_ID|--members A,B|--go GO:NNNNNNN|--neighbors GENE --flank-genes N|--random-size N --seed N] [--relationship manual|co-regulated|anti-co-regulated] [--upstream-bp N] [--downstream-bp N] [--catalog PATH] [--genome-catalog PATH] [--output OUTPUT.json]`
  - `--relationship` records a user-declared expectation for downstream
    evidence inspection; it does not claim the genes are co-regulated or
    anti-co-regulated.
  - Builds promoter windows for the resolved set using the shared promoter/TSS
    resolver and the default 1000 upstream / 200 downstream geometry.
  - `--relationship` records a declared cohort expectation. CUT&RUN gene-set
    regulatory-support reports can derive non-blocking occupancy consistency
    flags from that declaration; promoter cohorts simply carry the declaration
    forward.
  - V1 stays offline-first: GO resolves only from local `external_mappings`,
    and live Ensembl ortholog/paralog retrieval is not implemented.
  - Draft members are included with explicit warnings; recipes that used
    `.status // "included"` may miss those warnings.
- `gene-sets regulatory-partner-screen GENOME_ID --resolution RESOLUTION.json --anchor-motif MOTIF [--anchor-motif MOTIF ...] --partner-motif MOTIF [--partner-motif MOTIF ...] [--min-llr-bits BITS] [--motif-threshold MOTIF=BITS] [--max-distance-bp N] [--anchor-mode occupancy-preferred|motif-only] [--cutrun-support SUPPORT.json] [--upstream-bp N] [--downstream-bp N] [--genome-catalog PATH] [--cache-dir PATH] [--output OUTPUT.json]`
  - Runs `InspectRegulatoryPartnerScreen` over the exact members in an existing
    `gentle.gene_set_resolution.v1` report. It resolves strand-aware promoter
    sequences through the prepared-genome index and uses the shared uncapped
    TFBS scanner for both motif roles.
  - The default minimum LLR is `0` bits and the default maximum center distance
    is `100` bp. Repeat `--motif-threshold MOTIF=BITS` for stricter per-motif
    absolute thresholds. Anchor and partner queries must resolve to distinct
    motif ids.
  - The portable result contains exact promoter/genome motif intervals, every
    anchor-by-partner tuple, signed distance and orientation, source-report
    SHA-256 bindings, and one replayable decision-tree trace per gene.
  - `--anchor-mode occupancy-preferred` uses an optional existing
    `gentle.gene_set_cutrun_regulatory_support.v1` report. An evaluated promoter
    with zero support is a fail branch; an unevaluated promoter is an unknown
    branch. `motif-only` leaves occupancy unknown by design.
  - The Gene Set Inspector consumes the same command and opens with a compact
    candidate table; its TSV clipboard view projects the same ledger. The
    advanced tree still highlights genes by trace, and selecting a gene shows
    promoter-oriented DNA with exact anchor, partner, overlap, and TSS spans.
    The GUI's explicit `Use 150 bp` shortcut corresponds to `--max-distance-bp
    150`; no shared defaults change. This is a TSS-window motif screen, not a
    CUT&RUN-summit-centred scan, and expression is not evaluated.
  - Motif proximity and promoter occupancy are association evidence, not proof
    of direct or causal co-regulation. This first screen does not perform
    matched-control enrichment, multiple-testing correction, time-ordering, or
    distal-element analysis.

<!-- manual-page-nav:start -->

---

[CLI Manual](../cli.md) | [Previous: Host Profiles](hosts.md) | [Next: Source-Coherent Transcripts](transcripts.md)
<!-- manual-page-nav:end -->
