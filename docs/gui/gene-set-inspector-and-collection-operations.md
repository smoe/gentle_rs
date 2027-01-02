### Gene Set Inspector And Collection Operations

<!-- manual-counterparts:start -->
Related CLI reference: [Collections](../cli/collections.md) | [Gene Groups and Gene Sets](../cli/gene-sets.md).
These topic links do not imply identical feature coverage across interfaces.
<!-- manual-counterparts:end -->

- Gene sets and other multi-sequence selections should enter the GUI through
  the same collection-subject mental model rather than as a separate editor
  island:
  - a gene set is a logical collection source that resolves to auditable
    members, warnings, and provenance
  - a pool/container is a physical collection that may contain multiple
    molecules in one sample
  - an arrangement is an ordered collection for lanes, racks, plates, and
    labels
  - an alignment is an analytical collection with member order plus column
    correspondence
  - derived collections, such as promoter windows or neighboring loci, preserve
    links back to each source member
- Collection GUI affordances must stay thin over shared engine/shell contracts:
  the GUI should collect the collection operand, show per-member and aggregate
  readiness/errors/results, and call the same named operation or shell route
  that CLI/MCP/agent surfaces can invoke.
- `Genome > Gene Set Inspector...` has six shared-engine modes:
  - `Resolve new set` authors catalog-group, explicit-member, local external
    mapping, genomic-neighbor, or deterministic-random sources
  - source-specific validation and shared genome/catalog/cache gates construct
    the same `ResolveGeneSet` payload as `gene-sets resolve`
  - resolution runs in a detached engine snapshot, persists through the normal
    engine operation, and auto-selects the exact new report when its commit is
    current; stale results do not change project state
  - `Inspect & run` shows report-level review state, resolved and unresolved
    members, member-owned status/confidence metadata, warnings, provenance, and
    portable JSON copy/export
  - **Check background** answers a question before counting groups: could
    each gene on my shortlist have been selected from this experiment?
    For example, choose the differentially expressed genes as **Selection**
    and all genes eligible for selection in the same experiment as
    **Background**. Choose each list independently from the project or use
    **Resolution JSON...** for a saved gene-set resolution. Two files also
    work in an empty project. No group catalog is needed.
  - Choose **Check background**. Expand the IDs outside the background,
    shared IDs, mapping problems and references. Counts use distinct exact
    gene IDs, not matching symbols. Incomplete references permit an ID-only
    comparison. Conflicting or invalid references withhold overlap, which
    is different from finding zero shared IDs. A matching declaration does
    not establish that the experiment used the right background.
    **Copy check JSON** copies the [G1 report](../cli/gene-sets.md), not a
    resolution to load as a new list.
  - With at least one shared ID, **Use lists in Functional groups** carries
    both original inputs into the comparison form. It does not start G2.
    File inputs are the copies already checked. To use a changed file,
    check again. Changing either input or the project invalidates the
    handoff. **Change lists** leaves the checked pair. Choose a catalog
    and **Compare groups** to count hits within the background. The
    overrepresentation test starts unchecked and requires separate opt-in.
  - `Functional groups` opens a saved G2 JSON report even without project
    lists. Alternatively select two stored resolutions (selection and
    background), a [local GMT, CSV, TSV or JSON catalog](../cli/gene-sets.md),
    member type, provider and version. Supply the same prepared genome for
    all lists; symbols require one. The genome catalog and cache paths come
    from `Resolve new set`. The comparison runs in the background. `Stop waiting`
    discards its result without cancelling the worker or writing to the project.
  - For a completed array analysis choose **Functional groups → Local limma
    contrast** (automatic unless a project list or a checked pair is available).
    Open the full
    [contrast and annotation TSVs](../cli/gene-sets.md), name the contrast,
    choose the gene column, Up or Down, minimum absolute logFC and maximum
    adjusted p-value. Provide a locally prepared genome for symbols.
    **Inspect selection** displays the measured background, selection,
    excluded features and genes with multiple or conflicting measurements.
    Expand the evidence and hover over a feature to inspect its annotation.
    No array processing is launched.
  - Enable **Compare with a local group catalog** to pass the same selection
    and background to the comparison. The genome field then applies to
    both inputs. Keep the JSON for later reopening without source files.
    The TSV summarizes groups, not individual measurements.
  - The two bars show hits among selected genes **in the background** and
    among all background genes on a common 0–100% scale. Select a group
    to see IDs, exclusions, missing assignments and reference details to the
    right, or below on narrow windows. **IDs only** means the reference is
    incompletely documented. No counts means unavailable, not zero hits.
    Copy JSON for the full report or TSV when the report includes that projection.
  - Leave **Test for overrepresentation** off for descriptive counts. Switch
    it on before running a comparison to ask whether a group occurs more
    often in the selection than expected from the supplied background.
    The overview shows the Benjamini-Hochberg adjusted p-value or why the
    test was withheld. Select a row for expected hits, observed/expected
    ratio and raw one-sided p-value. All requested groups contribute to
    the correction, not just the visible rows. Opening a saved report
    does not add a test to an earlier count-only analysis. See the
    [G3 assumptions and limitations](../protocol.md#gene-group-overrepresentation-g3).
  - Under **Functional groups**, choose **Add to heatmap** to keep a copy
    of the current result. Return to **Functional groups** for the next
    contrast and repeat. A selection without named groups cannot be added.
    No intermediate export or clipboard step is needed.
  - **Heatmap** also accepts local reports via **Add JSON reports...**.
    Combine 2 to 64 reports, give each column a unique label, reorder with
    **Up** and choose **Compare reports**. Hover over a column for its source,
    digest and any recorded limma thresholds. Switch between fold enrichment
    and adjusted p or change the colour maximum without reopening the files.
    Grey cells show why no test value is available, with hit counts if known.
  - Select a cell to inspect counts, the hit genes and any stored feature
    measurements. **Only here** refers to membership of this selection,
    not expression exclusively in this condition. **!** withholds gene
    comparisons; select the row's cell to see why. No difference between
    columns is tested. **Copy SVG**, **Copy TSV** and **Copy JSON** use the
    loaded results. **Stop waiting** ignores late worker results. See the
    [G7 comparison rules](../protocol.md#saved-group-heatmap-g7).
  - Choose **Save comparison...** in the group heatmap to keep all reports,
    labels, order, colour metric and ceiling together. Use a new filename.
    **Open comparison...** replaces the displayed columns only after checking
    the file. The original reports can be moved or removed. A **Snapshot**
    is frozen; to reread a changed source, remove its column and add the
    file again. This [G9 file](../protocol.md#heatmap-comparisons-g9)
    contains measurements and source paths. Review before sharing.
    **Copy JSON** exports the current projection, not a reopenable comparison.
  - Choose **Shared genes** for a [read-only overview](../protocol.md#shared-genes-g12)
    of the loaded reports. **Multiple hit groups** finds genes that hit
    at least two groups in a single column. **Group pairs** lists only
    nonempty intersections. Click a gene in a pair to inspect that column.
    Change columns to distinguish a known member from a selected hit (*).
    Review the limitations and expand **Source and excluded groups** for
    missing groups, reference gaps and conflicts without known membership.
  - **Probe conflicts** shows opposing calls that both passed the saved
    thresholds, not just two logFC values with different signs. Where the
    column has limma data, choose a group to open its gene heatmap with
    the exact gene and column selected. The search field also contains the ID.
    **Back to shared genes** keeps your selection.
    Copy buttons export the **full** overview, not just the filtered list.
    A repeated hit is not independent confirmation.
  - To see which genes contribute, select a group cell and choose **Gene
    heatmap**. At least one loaded comparison must include limma measurements.
    **Back to groups** returns to the same G7 selection. Neither view reloads
    the original arrays. The colours now show **logFC**, not enrichment:
    blue is negative, red positive, near-white zero. Read the contrast and
    direction in each column's tooltip before comparing colours.
  - An asterisk marks a selected gene. **?** means only an exact ID match,
    not proven membership. Select a cell for the saved probe call, logFC and
    feature-level adjusted p. A grey **conflict** indicates opposite qualifying
    calls. Use **+** beside the gene to see each probe separately. A dash on
    a probe line is not zero. **Unassigned probes** are a separate audit of
    the input report, not evidence for the group.
  - Set **Show**, **Sort**, a gene/probe search or the colour limit, then
    **Apply view**. Filters keep all columns of matching genes. Copy the
    applied view as JSON, long-form TSV or SVG (all probe lines expanded).
    [G8 rules](../protocol.md#saved-gene-heatmap-g8) explain the limitations.
  - If the original mapping lacks positions, select a gene cell and expand
    **Check additional probe annotation**. Choose **Original G6 mapping...**
    (the exact TSV used for the contrast), then **Additional coordinates...**.
    Enter the genome ID and confirm 1-based inclusive positions only if
    documented by the source. **Check assignments** checks **all** assigned
    features for that gene and column, even from an expanded probe line.
  - **Matched** means the second file agrees on the feature and gene.
    **Feature ID only** means the position is linked by feature ID alone.
    Missing, conflicting, ambiguous or invalid rows have no accepted position.
    Hover for details. **Copy audit JSON** includes both paths and checksums.
    Changing cells or choosing **Stop waiting** discards late results.
    The [G13 check](../protocol.md#additional-probe-annotation-g13) alone
    does not open a window or change the original annotation.
  - To follow a **Matched** row, choose **Find in DNA** next to that probe.
    The heatmap selects its measurement or annotation row. Choose another
    probe in the list to switch. A matching feature ID alone is insufficient.
    Hover over **Additional annotation** to check the coordinate source
    and original assignment. Both files are checked again before the
    search and before opening a target. If either changed, review the
    files and run **Check assignments** again.
  - Choose the DNA window and local interval, individual junction edge or
    overlapping exon segment. Only verified windows covering the complete
    interval or both edges qualify. The two edges can be inspected separately;
    their order is not a donor/acceptor prediction. **Stop waiting** discards
    a pending jump. [G14](../protocol.md#supplementary-probe-navigation-g14)
    selects bases without adding an annotation or changing a saved view.
  - To see the saved expression values on the **linear DNA map**, expand
    **Expression tracks on linear DNA** after **Check assignments**.
    Tick the comparisons to display, then use **Find in DNA** on a matched
    probe and choose a window. With no boxes checked, this only locates
    the probe. Hover over disabled choices to see why they cannot share
    this annotation. Changing the choice cancels the previous jump.
  - Each track shows probes of the checked gene, not all genes in the
    window. Blocks are intervals. Circles mark individual junction edges;
    a dotted connector is not a measured interval or a splice call.
    Overlaps occupy separate rows. Counts refer to the whole chosen DNA
    window; zooming can leave a track empty. **Omitted** counts assigned
    features without a corroborated, fully covered location.
  - Blue means negative logFC, white means zero and red means positive.
    A grey cross means logFC or adjusted p is missing. Change the **+/-**
    colour limit for all tracks together without changing any value.
    Hover for exact values, the saved call, coordinates and source checksums.
    Click a block or circle to return to its cell in the original heatmap.
  - **Map + tracks SVG...** saves the current horizontal range with all
    selected tracks, including vertically scrolled rows. Choose a new file.
    **Stop waiting** discards the export. **Clear tracks** removes the
    temporary display. Neither project save nor the ordinary map export
    includes these [G15 tracks](../protocol.md#expression-tracks-g15).
  - **Which transcript models fit a probe?** After **Check assignments**,
    choose **Find in DNA** for a matched probe. Under **Compare transcripts**,
    click a DNA window. Select contrasts under **Expression tracks on linear DNA**
    beforehand or leave them unchecked to use the audited contrast alone.
    Alternatively, click **Compare transcripts** above the expression tracks on
    the DNA map while the original heatmap is still open. Both routes use the
    entire loaded window, not the zoomed region. The transcript features must
    carry the exact gene ID. No preliminary save or array processing is needed.
  - Read across one probe row. Green **E2** means the probe interval lies
    entirely within the model's second local exon. **E1 > E2** means both
    positions coincide with adjacent exon boundaries. Amber **not adjacent**
    means another exon intervenes; neither that, **edge only** nor **partial**
    is an exact match. A dash means no match; **?** means unknown.
    Hover for boundaries, overlap and unresolved model details.
  - **Matches only one of several models** requires one complete match and
    at least one evaluated alternative, with no unresolved cells in that row.
    It does not show that the isoform was expressed or the probe binds uniquely.
    Searching by probe ID or filtering hides rows, never competitors.
  - Click a model cell to inspect the probe on DNA, not the entire exon.
    For a junction the first edge opens initially; choose **Edge 1** or
    **Edge 2** below the matrix to visit either position in source order.
    A probe without a confirmed position has no DNA jump. Click an assigned
    logFC cell to return to that probe and contrast in the gene heatmap.
    **NA** means incomplete measurement; **absent** means no assigned probe,
    not a measured zero. **Back to gene heatmap** preserves the prior selection.
  - **Sources** shows the reference and checksums. **JSON...**, **TSV...**
    and **SVG...** save the complete [G17 matrix](../protocol.md#probe-transcript-matrix-g17),
    even when filtered. Choose a new file. The two mapping files are rechecked
    for opening, DNA navigation and export. If either changes, repeat **Check
    assignments**. **Stop waiting** discards a pending result or staged file.
  - If the **original** mapping already contains positions, select a single
    assigned probe in the gene heatmap.
    Expand a multi-probe gene first. Use **Choose original annotation TSV...**
    and supply the feature annotation used for that contrast, not the limma
    values or a CEL file. **Reuse annotation TSV** is available for the same
    annotation in this view. The file is checked again on every use. The
    comparison itself does not include this separate coordinate table.
  - Check the chromosome, interval or junction edges, strand and any exon
    identifier. A transcript-cluster interval describes that cluster, not
    the precise footprint of an individual oligo. Only proceed if the table
    uses 1-based inclusive positions on the indicated genome. Supply its
    exact GENtle genome ID if absent, then **Confirm and find in project**.
    Choose a matching DNA window and interval. The selection is local to
    that window; no feature is added. Junction edges are separate targets,
    never a continuous measurement across the intervening sequence.
    [G10 navigation](../protocol.md#probe-navigation-g10) offers overlapping
    exon segments for inspection, not proof of transcript use or splicing.
  - `Regulatory partners` accepts anchor and partner motif queries, absolute
    thresholds, promoter geometry, a distance rule, and an optional persisted
    gene-set CUT&RUN support report. It dispatches the shared
    `gene-sets regulatory-partner-screen` command on a detached engine snapshot
    and caches the portable result in the inspector
  - results open with a **Candidate list**: gene, predicted anchor and partner
    matrix IDs/sites, signed motif-centre distance, both LLR scores, proximity
    outcome, promoter-level CUT&RUN support, and expression (`Not evaluated`).
    Nearby pairs are shown first; a checkbox includes distant pairs without
    changing the report. Counts are motif pairs/member rows, not independent
    peaks or enrichment. Genes without displayed pairs remain inspectable.
  - `Use 150 bp` explicitly changes the form's proximity parameter; it does not
    change the existing shared default or select a 500 bp neighbourhood.
    The current scan window remains **TSS-centred**, not CUT&RUN-peak-centred.
    ENCODE/Ensembl regulatory annotation and promoter similarity are not gates.
  - `Copy candidate table (TSV)` copies the displayed rows with tuple/member,
    transcript, genome, operation/run identifiers and input-report digests.
    Keep `Copy report JSON` for the complete evidence and threshold policy.
  - selecting a candidate's gene opens its promoter sequence detail. The
    **Advanced evidence: decision tree and all genes** section retains the
    branching tree derived from the engine report.
    Hovering a node highlights every gene whose recorded trace traverses that
    node; selecting a gene displays its strand-aware promoter DNA with the
    exact anchor, partner, overlapping-role, and TSS bases highlighted
  - the tree and sequence renderer do not rescan DNA or derive GUI-local
    biology. Exact motif intervals, tuples, occupancy state, and node membership
    all come from `gentle.regulatory_partner_screen.v1`
  - wording remains evidence-focused: motif-family matches and promoter-level
    occupancy are cross-gene association evidence, not proof of a unique bound
    protein or causal co-regulation
  - the next peak-centred/expression-aware slice is specified separately in
    [`cofactor_candidate_interface_plan.md`](../cofactor_candidate_interface_plan.md);
    the current view does not substitute predicted motifs for measured summits
  - external mappings are resolved from configured local catalogs; opening the
    form does not perform a live ontology lookup
  - the collection-operation catalog is projected from canonical
    engine-operation lifting policies rather than maintained as a GUI-only list
  - typed adapters cover promoter-cohort derivation (`derive`),
    primer-specificity assessment (`map`), restriction-site scanning (`map`),
    non-mutating TFBS hit scanning (`map`), restriction digestion (`map`), and
    explicit physical gene-set pooling (`combine`), each with independent form
    state and operation-specific results
  - pool export, pooled-gel rendering, and serial arrangement remain visible but
    disabled with their typed physical-pool or materialization requirements
  - primer specificity binds every logical member to one exact persisted
    primer-design report, then chooses a one-based pair rank and prepared local
    BLAST target
  - restriction scanning binds every logical member to one loaded DNA
    sequence, accepts optional enzyme names/site caps/cut geometry, and shows
    aggregate site counts without guessing sequence identity from gene labels
  - TFBS hit scanning binds the same explicit sequences, requires one or more
    motif queries, and exposes shared default/per-TF likelihood thresholds.
    Its computation is unlimited by default; result rows show retained hit
    counts and whether caps, failures, or unscanned effective motifs made the
    aggregate incomplete
  - restriction digestion binds every logical member to one loaded DNA
    sequence and requires explicit known enzyme names. The first run previews
    deterministic fragment ids without changing the project; apply is enabled
    only for that exact fingerprint-locked plan. Applied fragments retain
    per-source lineage and can be opened directly from the result table. The
    operation does not create a pooled container
  - physical pool creation requires a complete resolution and binds every
    member to one distinct exclusive singleton source container. Preview locks
    the exact source snapshots, output aliquot ids, and reserved pool id;
    apply creates lineage-linked derived aliquots in one exclusive physical
    pool while retaining all source containers
  - promoter derivation chooses one prepared genome, strand-aware window sizes,
    and an optional relationship expectation
  - all adapters execute one shared shell command against one complete
    collection membership in a detached engine snapshot; `Discard result`
    always suppresses display and cooperatively prevents commit when the worker
    observes the request before detached commit, but does not remove an output
    file the shared command already wrote
  - result views keep per-member execution outcomes separate from biological
    verdicts and verify that the returned collection subject is still the one
    displayed by the inspector
- The inspector never infers an assay from a gene symbol. Missing bindings,
  unavailable pair ranks, mixed or mismatched biological context, stale
  detached results, and member-level execution failures remain explicit. The
  portable collection report can be copied as JSON, and persisted child reports
  can be opened in PCR Designer.
- Detailed implementation plan:
  [`gui_gene_set_collection_operations_plan.md`](../gui_gene_set_collection_operations_plan.md).
- Operations offered for a collection should expose the engine-declared lifting
  behavior in their controls and result view:
  - map per member
  - combine into one explicit pool/sample
  - compare members together
  - arrange/place members
  - derive new members from each source member
  - reject with a typed reason when a collection is not valid input

<!-- manual-page-nav:start -->

---

[GUI Manual](../gui.md) | [Previous: Anchored Region Extraction (Engine Ops)](anchored-region-extraction-engine-ops.md) | [Next: Splicing Expert Workspace](splicing-expert-workspace.md)
<!-- manual-page-nav:end -->
