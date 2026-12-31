# GENtle Tutorial Guide

This is the canonical entry page for GENtle tutorials.

## Choose a Task

- [Cloning strategies in GENtle](./cloning-strategies.md): review a Golden Gate routine and a Gibson preview with illustrated junctions.

- **Screen custom-primed FASTQ across several genes:** start with
  [10.04: targeted cDNA FASTQ panel](./10-04_targeted_nanopore_fastq_panel.md).
  Rehearse on five artificial loci, then one completed barcode13/14 chunk;
  every stage has an inner-agent route. Keep shared-exon reads ambiguous.

You do not need to understand the tutorial machinery before beginning.

- **Design primers from one required region:** start with
  [Simple PCR From a Selected Core Region](./04-01_simple_pcr_selection_gui.md).
- **Find primer-pair markers for PATZ1 isoforms:** use
  [Find Primer-Pair Markers for PATZ1 Isoforms](./04-08_gene_assay_study_gui.md)
  to compare Ensembl/RefSeq annotations and explain which transcript classes
  a panel covers but still cannot tell apart.
- **Check a pair against genomic and transcriptome references:** use
  [Reference-Bound Primer Specificity](./04-09_reference_bound_primer_specificity.md)
  to understand exact mappings, required/optional evidence, external searches and
  separate verdicts before making laboratory or order-readiness claims.
- **Inspect or edit a sequence:** use
  [Stateless Sequence Inspection](./02-02_stateless_sequence_inspection_gui_cli.md)
  or [Annotation Curation](./02-05_feature_editor_gui_cli.md).
- **Plan cloning or assembly:** use the
  [Gibson specialist walkthrough](./03-05_gibson_specialist_testing_gui.md).
  If the desired construct exists only as intent, begin with
  [Design From a Desired Construct Cartoon](./03-12_desired_construct_cartoon.md)
  before choosing or binding an experimental route.
  For work, waiting, cost and protocol-supplier discovery, use
  [Cloning planning with Promega as the worked context](./09-04_cloning_time_cost_and_protocol_suppliers.md).
- **Follow a synthetic-biology design-build-verify route:** use
  [Synthetic Biology in GENtle](./03-09_synthetic_biology_design_build_verify.md),
  which links sequence design, assembly, lineage, physical planning and
  sequencing confirmation without pretending its teaching fixtures are one
  continuous experimental construct.
- **Compare transcript and genomic structure:** use the
  [cDNA/genomic dotplot walkthrough](./02-03_tp73_cdna_genomic_dotplot_gui.md).
- **Inspect Clariom D evidence on TP73:** use
  [Microarray evidence](./07-04_microarray_evidence_gui_cli.md), with authentic
  vendor coordinates and explicitly synthetic contrast values.
- **Measure bands in a gel image:** use
  [Measured gel sizing](./10-03_measured_gel_sizing_gui_cli.md), with a drawn
  ladder exercise and a band that must remain unestimated, then the optional
  real TapeStation cleanup/combined-priming companion. Full distributions and
  lane subtraction remain a separate, input-bound follow-up.
- **Investigate promoters or TFBS evidence:** begin with the
  [tutorial landscape](./landscape_overview.md) and choose the regulatory
  chapter matching your evidence source.
- **Replay an exact, machine-checked workflow:** open the
  [executable reference hub](./generated/README.md).

Within generated walkthroughs, each step keeps **GUI**, **CLI (terminal)**,
and **Ask the inner agent** together. Related commands may inspect a result
rather than perform the GUI action. In the GUI Shell, enter the shared command
inside `gentle_cli shell '...'`, without that wrapper; other terminal commands
are not automatically GUI Shell commands. UI intents open windows only in the
GUI, and a separate CLI does not inherit unsaved GUI state. Inner-agent examples
ask for a proposed command and expected result, not execution permission. Each
generated chapter also provides an **outer-agent replay** bound to its canonical
workflow and an explicit disposable state path. That replay returns structured
artifacts and receipts; it does not claim access to the unsaved GUI project.

## How This Guide Is Organized

Guided walkthroughs teach the task. Executable reference chapters preserve the
exact workflow, artifacts and provenance. Start with the guided page; switch to
its executable companion when you need reproducible replay or auditing.

Machine-readable catalog source:

- [`docs/tutorial/catalog.json`](./catalog.json)
- generated from:
  - [`docs/tutorial/sources/catalog_meta.json`](./sources/catalog_meta.json)
  - [`docs/tutorial/sources/*.json`](./sources/)
- review metadata:
  - [`docs/tutorial/review_manifest.json`](./review_manifest.json)
- presentation-overhaul audit:
  - [`docs/tutorial/coverage_audit.md`](./coverage_audit.md) (historical snapshot,
    not the current gap list)

`review_manifest.json` is hand-maintained tutorial review metadata, not test
fixture data from an external source. It is deterministically recreated from
the current tutorial ids in `docs/tutorial/catalog.json` and
`docs/tutorial/manifest.json`, then filled with review dates as tutorials are
read by Codex or a human reviewer. The tutorial checker treats missing, stale,
or unknown review entries as warnings so review provenance cannot mask
execution drift.

GENtle has two tutorial tracks:

- guided walkthroughs: hand-written pages for first-time learning, GUI context,
  and topic-level orientation
- executable reference chapters: machine-generated, numbered chapters for
  reproducible workflow replay and artifact auditing

Use the guided walkthroughs first when you want a human teaching path. Use the
executable reference chapters when you want to run or inspect the exact
workflow operations behind a topic.

### Find Existing Coverage Before Proposing a New Chapter

The catalog includes hand-written guides and reference pages as well as generated
chapters. The executable manifest has a different purpose: it lists chapters
backed by executable source metadata, including a few with a hand-written GUI
companion. Absence from that manifest alone does not mean a tutorial is missing.
Do not add a hand-written page to it merely to increase a count.

For a current, non-executing inventory, run from the checkout being reviewed:

```sh
python3 scripts/tutorial_acceptance.py inventory --output /tmp/gentle-tutorial-coverage.json
```

Read the exact revision alongside its coverage rows. Catalog presence, workflow
replay, live GUI completion and human biological review are separate facts. The
inventory reports unexecuted work as `not_run`; it is not a release verdict.
Archived reviews and withdrawn artifacts are useful history, not instructions
to reimplement work that has since landed.

Common destinations already available here:

- [Synthetic endpoint/SYBR transcript panels (not PATZ1)](./generated/chapters/04-06_patz1_transcript_assay_panels_cli.md),
  alongside [primer-pair determination](./generated/chapters/04-02_pcr_selection_batch_primer_pairs_offline.md).
- [RT pools, differential junctions, specificity and study planning](./04-07_transcript_assay_followup_gui_cli.md)
  joins these steps while keeping incomplete evidence and execution approval explicit.
- [Metabion handoff](./09-01_metabion_external_service_handoff_gui_cli.md) and
  [GeneArt handoff](./09-02_geneart_external_service_handoff_gui_cli.md).
- [Sequencing confirmation: CLI](./10-01_sequencing_confirmation_trace_cli.md)
  and [GUI](./10-02_sequencing_confirmation_gui.md).
- [Cryptic-splicing evidence](./07-03_cryptic_splicing_evidence_cli_gui.md), a
  hand-written walkthrough, and [portable genomic regions](./generated/chapters/08-10_portable_genomic_regions_offline.md).

The two new worked guides below fill different teaching needs: MCP transport
and report parity, and deliberate annotation curation. Neither claims automated
GUI coverage that has not been run.

## Why Actions Recur Across Tutorials

Different biological questions can legitimately reuse the same GENtle action.
For example, sequence retrieval, region selection, primer design, or report
export may appear in several tutorials while serving different goals. The
repeated action is not a new implementation: it should still resolve to one
canonical engine capability, with the tutorial supplying the particular
context, argument bindings, and explanation.

The architecture tracks a future context-labelled tutorial-action model in
which repeated actions can reveal reusable workflow patterns without making
frequency a claim of biological correctness. Until that model is implemented,
the concrete commands, workflow examples, fact-based readiness checks, and
recorded outcomes remain authoritative. See the
[context-labelled tutorial action graph](../architecture.md#context-labelled-tutorial-action-graph-design-direction)
for the design and its safeguards.

## Tutorials By Content Group

Tutorial numbers describe the topic group first and learning position second.
The track marker distinguishes a hand-written guide, executable reference or
hub. Review status is not copied into these manually maintained rows: consult
the generated [catalog](catalog.json), [reference hub](generated/README.md) or
GENtle Help, which derive it from [review metadata](review_manifest.json).
Historical human review dates and staleness remain there unchanged. A review
is not an executed workflow/native acceptance pass. Use Help's **Copy Feedback
Context** when reporting confusion or an execution failure.

### Getting Started & Interfaces

- `01.01` [GENtle Agent Assistant and Agent Interfaces Tutorial](./01-01_agent_interfaces.md) - reference; status `manual/reference` - [file feedback](../../.github/ISSUE_TEMPLATE/tutorial-confusion.md). Use this when: Practical guide for the in-app Agent Assistant, provider quick starts, reviewed shared-shell suggestions, CLI/shared shell, MCP, and external coding agents.
- `01.02` [Contribute to GENtle development](./generated/chapters/01-02_contribute_to_gentle_development.md) - executable reference; status `generated+checked/human-pending` - [file feedback](../../.github/ISSUE_TEMPLATE/tutorial-confusion.md). Use this when: Machine-checked generated chapter; listed in Tutorials for explicit human functional confirmation.
- `01.03` [Discover MCP Tools and Verify a Shared GENtle Result (Offline)](./01-03_mcp_offline_roundtrip.md) - guided CLI/MCP; status `manual/hybrid`; Codex readability/command review, human review pending. Discovery, confirmation refusal, a typed operation, and CLI/shared-shell report parity on synthetic DNA.
- `reference` [GENtle Tutorial (Generated)](./generated/README.md) - reference hub; status `generated+checked` - [file feedback](../../.github/ISSUE_TEMPLATE/tutorial-confusion.md). Use this when: Generated from docs/tutorial/sources plus executable workflows; validated by tutorial-check.
- `reference` [GENtle Tutorial Landscape Overview](./landscape_overview.md) - reference; status `manual/reference` - [file feedback](../../.github/ISSUE_TEMPLATE/tutorial-confusion.md). Use this when: Graphical overview of current tutorial dependencies, roadmap-grounded additions, and heuristic human-feedback intensity.

### Sequence Basics & Lineage

- `02.01` [Load FASTA, branch, and reverse-complement](./generated/chapters/02-01_load_branch_reverse_complement_pgex_fasta.md) - executable reference; status `generated+checked/human-pending` - [file feedback](../../.github/ISSUE_TEMPLATE/tutorial-confusion.md). Use this when: Machine-checked generated chapter; listed in Tutorials for explicit human functional confirmation.
- `02.02` [Stateless Sequence Inspection Tutorial](./02-02_stateless_sequence_inspection_gui_cli.md) - guided GUI/CLI; status `manual/hybrid` - [file feedback](../../.github/ISSUE_TEMPLATE/tutorial-confusion.md). Use this when: Parity walkthrough for direct restriction-site, TFBS hit, and TFBS score-track inspection from pasted or local DNA without first creating project state.
- `02.03` [Retrieve a cDNA and Compare It Against the Genomic Sequence (Dotplot Tutorial)](./02-03_tp73_cdna_genomic_dotplot_gui.md) - guided GUI; status `manual` - [file feedback](../../.github/ISSUE_TEMPLATE/tutorial-confusion.md). Use this when: Screenshot-backed manual tutorial for cDNA-vs-genomic comparison.
- `02.04` [Compare TP73 cDNA against TP73 genomic context via dotplot (online)](./generated/chapters/02-04_tp73_cdna_genomic_dotplot_online.md) - executable reference; status `generated+checked/human-pending` - [file feedback](../../.github/ISSUE_TEMPLATE/tutorial-confusion.md). Use this when: Machine-checked generated chapter; listed in Tutorials for explicit human functional confirmation. Requires explicit online setup for full execution.
- `02.05` [Curate Annotations with Preview, Apply and Undo (Offline)](./02-05_feature_editor_gui_cli.md) - guided GUI/CLI; status `manual/hybrid`; Codex readability/command review, human and live GUI review pending. Location/Create/Delete/Split/Merge, coordinate conventions, shared-identifier review and unchanged DNA.

### Cloning & Assembly

- `03.01` [Load pGEX and digest with BamHI/EcoRI](./generated/chapters/03-01_load_and_digest_pgex.md) - executable reference; status `generated+checked/human-pending` - [file feedback](../../.github/ISSUE_TEMPLATE/tutorial-confusion.md). Use this when: Machine-checked generated chapter; listed in Tutorials for explicit human functional confirmation.
- `03.02` [Digest -> Ligation -> ExtractRegion minimal slice](./generated/chapters/03-02_digest_ligation_extract_region_minimal.md) - executable reference; status `generated+checked/human-pending` - [file feedback](../../.github/ISSUE_TEMPLATE/tutorial-confusion.md). Use this when: Machine-checked generated chapter; listed in Tutorials for explicit human functional confirmation.
- `03.03` [Gibson two-fragment overlap planning baseline](./generated/chapters/03-03_gibson_two_fragment_overlap_preview.md) - executable reference; status `generated+checked/human-pending` - [file feedback](../../.github/ISSUE_TEMPLATE/tutorial-confusion.md). Use this when: Machine-checked generated chapter; listed in Tutorials for explicit human functional confirmation.
- `03.04` [Gibson Specialist Starter Project (offline)](./generated/chapters/03-04_gibson_specialist_testing_baseline.md) - executable reference; status `generated+checked/human-pending` - [file feedback](../../.github/ISSUE_TEMPLATE/tutorial-confusion.md). Use this when: Machine-checked generated chapter; listed in Tutorials for explicit human functional confirmation.
- `03.05` [Gibson Specialist Testing Tutorial](./03-05_gibson_specialist_testing_gui.md) - guided GUI; status `manual/hybrid` - [file feedback](../../.github/ISSUE_TEMPLATE/tutorial-confusion.md). Use this when: Hands-on test script for the destination-first Gibson specialist with shared CLI parity.
- `03.06` [Gibson Arrangements Starter Project (offline)](./generated/chapters/03-06_gibson_arrangements_baseline.md) - executable reference; status `generated+checked/human-pending` - [file feedback](../../.github/ISSUE_TEMPLATE/tutorial-confusion.md). Use this when: Machine-checked generated chapter; listed in Tutorials for explicit human functional confirmation.
- `03.07` [Gibson Arrangements Tutorial](./03-07_gibson_arrangements_gui.md) - guided GUI; status `manual/hybrid` - [file feedback](../../.github/ISSUE_TEMPLATE/tutorial-confusion.md). Use this when: Hands-on walkthrough for Gibson-created arrangements, lane inspection, and arrangement-level gel export.
- `03.08` [Gibson Physical Rack Tutorial](./03-08_gibson_physical_rack_gui.md) - guided GUI; status `manual/hybrid` - [file feedback](../../.github/ISSUE_TEMPLATE/tutorial-confusion.md). Use this when: Hands-on walkthrough for turning one arrangement-ready Gibson result into a linked physical rack, README-grade isometric SVG, carrier labels, and OpenSCAD export.
- `03.09` [Synthetic Biology in GENtle: Design, Build, Track and Verify](./03-09_synthetic_biology_design_build_verify.md) - operational learning route; status `manual/reference` - [file feedback](../../.github/ISSUE_TEMPLATE/tutorial-confusion.md). Use this when: You want an honest route across sequence design, Gibson assembly, lineage/rack planning and sequencing confirmation, with explicit planning-versus-experiment boundaries.
- `03.10` [Place A Logical Gene Set Into A Storage Rack](./03-10_gene_set_storage_projection.md) - guided CLI / GUI Shell; status `manual/hybrid` - [file feedback](../../.github/ISSUE_TEMPLATE/tutorial-confusion.md). Use this when: You want to explicitly bind a synthetic logical set to source tubes and inspect arrangement, rack, labels, isometric SVG and OpenSCAD outputs without claiming physical inventory. Runtime acceptance remains pending.
- `03.11` [Follow a PCR Cartoon Through the Workflow to the Project Record](./03-11_molecular_workflow_navigation.md) - guided GUI; status `manual/hybrid` - [file feedback](../../.github/ISSUE_TEMPLATE/tutorial-confusion.md). Use this when: You want to trace a cartoon strand to a saved record or work backwards from a planned operation without running it.
- `03.12` [Design From a Desired Construct Cartoon](./03-12_desired_construct_cartoon.md) - guided GUI; status `manual/hybrid` - [file feedback](../../.github/ISSUE_TEMPLATE/tutorial-confusion.md). Use this when: The target structure and constraints are known before parental plasmids or complete DNA are available.

### Primers, PCR & qPCR

- `04.01` [Simple PCR From a Selected Core Region](./04-01_simple_pcr_selection_gui.md) - guided GUI; status `manual/hybrid` - [file feedback](../../.github/ISSUE_TEMPLATE/tutorial-confusion.md). Use this when: Beginner-friendly selection-first PCR walkthrough centered on core ROI, maximum primer distance from the core, and maximum amplicon length.
- `04.02` [Determine and review PCR primer pairs (offline)](./generated/chapters/04-02_pcr_selection_batch_primer_pairs_offline.md) - executable reference; status `generated+checked/human-pending` - [file feedback](../../.github/ISSUE_TEMPLATE/tutorial-confusion.md). Use this when: You want a reproducible primer-pair determination example with retained ranked reports, one clean top candidate, and one explicit heuristic advisory.
- `04.03` [qPCR Across Exon Junctions](./04-03_qpcr_exon_junctions_gui.md) - guided GUI; status `manual/hybrid` - [file feedback](../../.github/ISSUE_TEMPLATE/tutorial-confusion.md). Use this when: GUI-first walkthrough for seeding shared-transcript or transcript-specific qPCR from Splicing Expert, including junction-only transcript evidence and shared-shell parity commands.
- `04.04` [Guide practical filtering and oligo generation](./generated/chapters/04-04_guides_filter_and_generate_oligos.md) - executable reference; status `generated+checked/human-pending` - [file feedback](../../.github/ISSUE_TEMPLATE/tutorial-confusion.md). Use this when: Machine-checked generated chapter; listed in Tutorials for explicit human functional confirmation.
- `04.05` [Guide oligo export (CSV + protocol)](./generated/chapters/04-05_guides_export_csv_and_protocol.md) - executable reference; status `generated+checked/human-pending` - [file feedback](../../.github/ISSUE_TEMPLATE/tutorial-confusion.md). Use this when: Machine-checked generated chapter; listed in Tutorials for explicit human functional confirmation.
- `04.06` [Synthetic Transcript-Panel CLI Regression Walkthrough (Not PATZ1)](./generated/chapters/04-06_patz1_transcript_assay_panels_cli.md) - executable reference. Compare the synthetic band matrix with the junction-panel report. For the PATZ1 example, see 04.08.

- `04.07` [RT Pools, Differential Junctions, Specificity and Study Planning](./04-07_transcript_assay_followup_gui_cli.md) - guided GUI/CLI; status `manual/hybrid`; Codex source review, human and live GUI review pending. Bounded synthetic follow-up with explicit missing evidence and separate planning/execution approvals.
- `04.08` [Find Primer-Pair Markers for PATZ1 Isoforms](./04-08_gene_assay_study_gui.md) - guided GUI. Inspect the retained PATZ1 annotations and distinguish candidate markers from validated evidence.
- `04.09` [Check One Primer Pair Against Explicit References](./04-09_reference_bound_primer_specificity.md) - guided GUI/CLI. Check exactly which references support a specificity report.

### Genome Context & Coordinates

- `05.01` [Find and extend the right genomic target (local catalog)](./generated/chapters/05-01_find_and_extend_genomic_target_local_catalog.md) - executable reference; status `generated+checked/human-pending` - [file feedback](../../.github/ISSUE_TEMPLATE/tutorial-confusion.md). Use this when: Machine-checked generated chapter; listed in Tutorials for explicit human functional confirmation.
- `05.02` [Prepare a reference genome cache (online)](./generated/chapters/05-02_prepare_reference_genome_online.md) - executable reference; status `generated+checked/human-pending` - [file feedback](../../.github/ISSUE_TEMPLATE/tutorial-confusion.md). Use this when: Machine-checked generated chapter; listed in Tutorials for explicit human functional confirmation. Requires explicit online setup for full execution.
- `05.03` [Retrieve TP63 and extend the displayed region by +/-2 kb (online)](./generated/chapters/05-03_tp63_anchor_extension_online.md) - executable reference; status `generated+checked/human-pending` - [file feedback](../../.github/ISSUE_TEMPLATE/tutorial-confusion.md). Use this when: Machine-checked generated chapter; listed in Tutorials for explicit human functional confirmation. Requires explicit online setup for full execution.

### Transcript, Protein & Projection

- `06.01` [Reverse Translate an Imported Protein and Audit the Result](./06-01_protein_reverse_translation_gui.md) - guided GUI; status `manual/hybrid` - [file feedback](../../.github/ISSUE_TEMPLATE/tutorial-confusion.md). Use this when: GUI-first manual check for Ensembl protein import, reverse translation, provenance inspection, and lineage reopen.
- `06.02` [Transcript-Native Protein Expert Sanity Check](./06-02_protein_transcript_native_expert_gui.md) - guided GUI; status `manual/hybrid` - [file feedback](../../.github/ISSUE_TEMPLATE/tutorial-confusion.md). Use this when: Local-first manual check for transcript-native Protein Expert opening, provenance visibility, and derived-only SVG export.
- `06.03` [TP53 isoform architecture expert panel (online)](./generated/chapters/06-03_tp53_isoform_architecture_online.md) - executable reference; status `generated+checked/human-pending` - [file feedback](../../.github/ISSUE_TEMPLATE/tutorial-confusion.md). Use this when: Machine-checked generated chapter; listed in Tutorials for explicit human functional confirmation. Requires explicit online setup for full execution.
- `06.04` [TP53 UniProt domain mapping and feature-coding DNA query (online)](./generated/chapters/06-04_tp53_uniprot_projection_online.md) - executable reference; status `generated+checked/human-pending` - [file feedback](../../.github/ISSUE_TEMPLATE/tutorial-confusion.md). Use this when: Machine-checked generated chapter; listed in Tutorials for explicit human functional confirmation. Requires explicit online setup for full execution.
- `06.05` [Audit a TP73 UniProt Projection Against Ensembl and Derived Coding Sequence (CLI Tutorial)](./06-05_tp73_uniprot_projection_audit_cli.md) - guided CLI; status `manual/hybrid` - [file feedback](../../.github/ISSUE_TEMPLATE/tutorial-confusion.md). Use this when: CLI-first walkthrough for the integrated TP73 UniProt/Ensembl projection audit, the reusable low-level primitives, parity comparison, and the unsent maintainer-email draft.
- `06.06` [PATZ1 Gene-Locus Evidence Composition (Offline Synthetic Demo)](./generated/chapters/06-06_patz1_gene_locus_evidence_offline.md) - executable reference. Inspect the evidence attached to a synthetic locus, not an authentic PATZ1 sequence.

- `06.07` [Redesign a synthetic coding insert: remove a motif and control GC](./06-07_synthetic_sequence_design.md) - guided GUI Shell/CLI; executable command regressions, human/native review pending. Joint constraints, separate exact-output approval and same-session undo/redo on a literal 12-bp example; no natural-gene recoding.
- `06.08` [Compare CD44 Genome, Transcripts, and Protein Products](./06-08_cd44_genome_transcript_protein_gui.md) - guided GUI; status `manual/hybrid` - [file feedback](../../.github/ISSUE_TEMPLATE/tutorial-confusion.md). Use this when: You want to compare canonical membrane CD44 with the short CD44RC transcript product in the coordinate-linked native view without confusing splice-defined secretion with proteolytic shedding.
- `06.09` [Trace Codon Usage in the FUS and altFUS Reading Frames](./06-09_fus_altfus_codon_usage.md) - offline CLI replay with the frozen exercise pack. Export the locus and overlap and trace both triplets to their shared DNA.
- `06.10` [Map codon usage to the genome and compare it across species](./06-10_map_codon_usage_across_species.md) - offline CLI replay with the same pack. Follow protein alignment columns into each assembly and distinguish gaps from missing reference counts.

### RNA Reads, Splicing & Expression

- `07.01` [Batch-Compare cDNA FASTA.GZ Samples for One Target Gene (CLI Tutorial)](./07-01_rna_read_batch_gene_support_cli.md) - guided CLI; status `manual/hybrid` - [file feedback](../../.github/ISSUE_TEMPLATE/tutorial-confusion.md). Use this when: Start with the general synthetic saved-input coverage/pileup rehearsal and explicit source/gene/transcript/sample bindings; newer Rust/native acceptance remains pending. Historical mapping path: Hands-on batch workflow for interpreting many gzipped cDNA FASTA files, exporting a target-gene cohort sheet, then comparing transcript-bound 5′/3′-UTR reach and ranking genes for a focus sample without confusing clipped ends with exact short UTRs.
- `07.02` [Probe TP53-family sparse indexing from a TP53 locus (online)](./generated/chapters/07-02_tp53_multi_gene_sparse_mapping_online.md) - executable reference; status `generated+checked/human-pending` - [file feedback](../../.github/ISSUE_TEMPLATE/tutorial-confusion.md). Use this when: Machine-checked generated chapter; listed in Tutorials for explicit human functional confirmation. Requires explicit online setup for full execution.
- `07.03` [Inspect Cryptic-Splicing Hypotheses Without Calling Them Events](./07-03_cryptic_splicing_evidence_cli_gui.md) - guided CLI/GUI; status `manual/hybrid` - [file feedback](../../.github/ISSUE_TEMPLATE/tutorial-confusion.md). Use this when: You want an offline walkthrough that keeps structural candidates, optional splice-model ranking, observed RNA junction evidence, and projected protein-feature context explicitly separate.
- `07.04` [Find Clariom D Evidence Along the TP73 Locus](./07-04_microarray_evidence_gui_cli.md) - guided GUI/CLI; status `manual/hybrid`. Learn input roles, inspect/project the retained vendor subset and navigate nearest array evidence without treating synthetic statistics as experiment data.

### Regulatory, TFBS & Reporter Design

- `08.01` [TFBS Similarity Ranking Tutorial](./08-01_tfbs_similarity_ranking_gui.md) - guided GUI; status `manual/hybrid` - [file feedback](../../.github/ISSUE_TEMPLATE/tutorial-confusion.md). Use this when: GUI sign-off tutorial for ranking candidate transcription-factor motifs against one anchor motif over the same DNA span, with JSON export and workflow/ClawBio replay links.
- `08.02` [Promoter Design for VKORC1 / rs9923231](./08-02_vkorc1_variant_followup_expert_gui.md) - guided GUI; status `manual/hybrid` - [file feedback](../../.github/ISSUE_TEMPLATE/tutorial-confusion.md). Use this when: Shortest GUI path for the current ClawBio-facing story: start from the dbSNP marker, drive the dedicated Promoter design window, and export one portable promoter-reporter handoff bundle.
- `08.03` [Promoter Design Artifact Slice (Offline Synthetic TP73 Locus)](./generated/chapters/08-03_promoter_design_artifact_slice_offline.md) - executable reference; status `generated+checked/human-pending` - [file feedback](../../.github/ISSUE_TEMPLATE/tutorial-artifact-figure.md). Use this when: Machine-checked generated chapter; listed in Tutorials for explicit human functional confirmation.
- `08.04` [VKORC1 / rs9923231 PGx Alert -> Mammalian Luciferase Reporter (GUI Tutorial with Matching CLI Commands)](./08-04_vkorc1_warfarin_promoter_luciferase_gui.md) - guided GUI; status `manual/hybrid` - [file feedback](../../.github/ISSUE_TEMPLATE/tutorial-confusion.md). Use this when: Hand-written GUI-first tutorial for turning the VKORC1/rs9923231 pharmacogenomic alert into one mammalian promoter-reporter planning workflow with explicit engine and CLI mapping.
- `08.05` [Plan a Reporter Construct Handoff from a Saved Candidate Set](./08-05_reporter_construct_handoff_cli.md) - guided CLI; status `manual/hybrid` - [file feedback](../../.github/ISSUE_TEMPLATE/tutorial-confusion.md). Use this when: CLI/agent walkthrough for turning a saved promoter-reporter candidate set into a read-only luciferase macro handoff plan with typed readiness and explicit follow-up commands.
- `08.06` [Promoter Motif Control-Set Comparison Tutorial](./08-06_promoter_motif_control_comparison.md) - guided GUI/CLI; status `manual/hybrid` - [file feedback](../../.github/ISSUE_TEMPLATE/tutorial-confusion.md). Use this when: Promoter-region interpretation tutorial for common motif search, foreground-vs-control motif review, and conservative over-/under-representation screening of motif signals and motif co-occurrence.
- `08.07` [Promoter Cohorts With Gene-Set and Ortholog Relationship Flags](./generated/chapters/08-07_promoter_gene_set_ortholog_cohort_offline.md) - executable reference. Read the relationship flags in a cohort report.
- `08.08` [Gene-Set and Ortholog Promoter Cohorts (Offline Synthetic TP73 Demo)](./generated/chapters/08-08_gene_set_ortholog_promoter_cohorts_offline.md) - executable reference. Compare the gene set and its orthologs in a synthetic example.
- `08.09` [Promoter-Reporter Panel Planning (Offline Approval-Gated Demo)](./generated/chapters/08-09_promoter_reporter_panel_planning_offline.md) - executable reference. Distinguish a proposal from an approved action.
- `08.10` [Save and Share Genomic Regions (Offline SERPINE1 Example)](./generated/chapters/08-10_portable_genomic_regions_offline.md) - executable reference. Inspect the coordinates and provenance that travel with a region.
- `08.11` [Plan Exact A/B Regulatory-Fragment Contrasts (Offline)](./generated/chapters/08-11_regulatory_fragment_panel_planning_offline.md) - executable reference. Identify what differs between two proposed fragments.
- `08.12` [Conserved Blocks and Testable Promoter-Module Hypotheses](./generated/chapters/08-12_region_homology_promoter_modules_offline.md) - executable reference. Distinguish conservation from functional evidence. Runtime replay needs BLAST+.
- `08.13` [Explain a PWM/PSSM score versus binding affinity: TP73 and TSS promoter traces](./08-13_motif_logo_to_promoter_trace.md) - guided GUI/CLI; status `manual/hybrid` - [file feedback](../../.github/ISSUE_TEMPLATE/tutorial-confusion.md). Use this when: Explain PWM/PSSM and JASPAR TFBS scores, pseudocounts, binding-affinity limits, the corrected TP73 tail and shared-scale TSS promoter traces. Opens a teaching guide without a loaded project; replay needs a built CLI.
- `08.14` [Explore promoter cofactors: from TA/DN associations to a saved motif region](./08-14_promoter_cofactor_browser.md) - guided GUI/CLI; status `manual/hybrid`; human/live GUI review pending. Use this when: Inspect a package without a genome, compare cohort odds ratios and anchor frequencies, interpret retained strand scores and sample/control support, and preserve a selected site as a report-bound genomic region. Includes an offline shared-CLI replay and optional local IRF9 walkthrough.
- `08.15` [From annotated transcript starts to reusable TSS windows](./08-15_tss_collection_gui.md) - offline synthetic GUI/CLI walkthrough with an [executable reference](./generated/chapters/08-15_tss_collection_gui.md); Codex source review 2026-09-19; human/live GUI review pending. Use this when: Preview and approve starts, validate members, open windows repeatedly, then cancel/confirm forgetting and undo. The 18-step automated subset and manual restart/stale-member checklist have separate verdicts.
- `08.16` [Inspect TFBS and regulatory evidence at one annotated TSS](./08-16_tss_regulatory_view_gui.md) - offline synthetic native-GUI walkthrough with retained public inputs and revision-bound screenshots. Use this after 08.15 when you want to distinguish exon/CDS context, supplied CUT&RUN/chromatin signal, stored motif peaks, report score curves, imported peaks and other annotations without turning any of them into a binding or promoter-activity claim. GUI, GUI Shell and inner-agent examples invoke the same shared operation.
- `08.17` [Compare E2F1, PATZ1 and TP73 motif curves at the human ΔNp73 TSS](./08-17_tp73_dnp73_factor_curves.md) - offline walkthrough on the retained public TP73 RefSeq excerpt. Use this after 08.16 when you want the same native view on a real locus: it recovers the GenBank REGION anchor, shows why the P1/TAp73 start is not inspectable in that excerpt, approves only the internal ΔNp73 start, then computes and exports locally scored E2F1, PATZ1 and TP73 curves. Every step has GUI, Agent Assistant and inner-agent parity; local scoring and export also run fully headless. Separate non-cross-calibrated scales; no occupancy or reporter claim.
- `08.18` [Compare sequence environments of a repeat cohort](./08-18_repeat_environment_cohorts.md) - offline shared-shell software exercise with explicitly invented rmsk labels on a bacterial reference, followed by optional genuine assembly-matched resources. Keep identical DNA at distinct loci separate, summarize stored midpoint windows and report unavailable transcript geometry honestly. RNA ranking is unimplemented; Rust execution and native/resource acceptance are pending.

### External Services & Handoffs

- `09.01` [Prepare a Metabion Handoff from Shared External-Service Contracts](./09-01_metabion_external_service_handoff_gui_cli.md) - guided GUI/CLI; status `manual/hybrid` - [file feedback](../../.github/ISSUE_TEMPLATE/tutorial-confusion.md). Use this when: Safe handoff rehearsal for Metabion oligo and m-block requests through the shared provider catalog, preflight, and quote bundle contracts; no vendor submission.
- `09.02` [Prepare a GeneArt Handoff from Shared External-Service Contracts](./09-02_geneart_external_service_handoff_gui_cli.md) - guided GUI/CLI; status `manual/hybrid` - [file feedback](../../.github/ISSUE_TEMPLATE/tutorial-confusion.md). Use this when: Safe GeneArt cloned-gene and protein-expression quote-handoff rehearsal through the shared provider catalog, preflight, quote bundle, and return_spec contracts; no vendor submission.
- `09.03` [Plan a High-Yield Protein-Expression Handoff](./09-03_protein_expression_handoff_cli.md) - guided GUI/CLI/MCP/agent; status `manual/hybrid` - [file feedback](../../.github/ISSUE_TEMPLATE/tutorial-confusion.md). Use this when: You want to compare the shared protein-expression report across interfaces, retaining explicit selection and withholding without provider contact. Four real macOS teaching captures are retained; integrated Rust/native parity acceptance remains pending.
- `09.04` [Plan Cloning Work, Waiting And Cost With Protocol-Publishing Suppliers](./09-04_cloning_time_cost_and_protocol_suppliers.md) - guided GUI/CLI; status `manual/hybrid` - [file feedback](../../.github/ISSUE_TEMPLATE/tutorial-confusion.md). Use this when: You need to explain bench attention, critical-path waiting, purchasing proxies and unknown costs, then filter source-backed global suppliers by country and readable protocol format without contacting them. Promega is the worked example; timing and cost inputs are synthetic.

### Sequencing Confirmation & QC

- `10.01` [Confirm a Construct from an Imported Sequencing Trace (CLI Tutorial)](./10-01_sequencing_confirmation_trace_cli.md) - guided CLI; status `manual/hybrid` - [file feedback](../../.github/ISSUE_TEMPLATE/tutorial-confusion.md). Use this when: Hands-on local walkthrough for seq-trace import, trace-aware seq-confirm run, and shared report export.
- `10.02` [Inspect an Imported Sequencing Trace and Confirm a Construct (GUI Tutorial)](./10-02_sequencing_confirmation_gui.md) - guided GUI; status `manual/hybrid` - [file feedback](../../.github/ISSUE_TEMPLATE/tutorial-confusion.md). Use this when: GUI-first walkthrough for raw trace import, baseline-aware confirmation, chromatogram inspection, and lineage reopen.
- `10.03` [Estimate a PCR Band's Size from a Gel Image](./10-03_measured_gel_sizing_gui_cli.md) - guided GUI/CLI; status `manual/hybrid`. Confirm ladder marks, explain the 707-bp midpoint and refuse extrapolation; optional synthetic apparent-kDa and signed-algebra/weighted-operand exercises plus a real TapeStation companion, without inferring experimental distributions or biological subtraction coefficients from region summaries.
- `10.04` [Screen targeted cDNA FASTQ across independent gene loci](./10-04_targeted_nanopore_fastq_panel.md) - GUI-only synthetic rehearsal plus matching CLI/MCP/inner-agent routes; status `manual/hybrid`. Prepare a gene-set panel, review files/checksums/policy, monitor/cancel nonmodally, inspect bound evidence and export exact co-nomination sets. Rust/native/live-agent and real-library calibration remain pending.

### DNA Nanotechnology

- `11.01` [DNA origami: from scaffold and staples to a designed structure](./11-01_dna_origami_primer.md) - offline beginner primer; status `manual/hybrid`. Learn what scaffold, staples, domains, helices, crossovers, nicks, indels, loopouts and extensions mean, why designers use them, and where modelling and experimental evidence enter.
- `11.02` [Understand a two-helix DNA nanostructure](./11-02_two_helix_nanostructure_inspector.md) - offline read-only GUI/CLI walkthrough; status `manual/hybrid`. Apply the vocabulary to the tiny parser and notation fixture; compare scaffolded, tile/brick and wireframe recipes; separate human intent, AI/software assistance, simulation and experimental evidence.
- `11.03` [Read cadnano honeycomb geometry before reading its file](./11-03_read_cadnano_honeycomb_geometry.md) - offline read-only GUI/CLI lesson; status `manual/hybrid`. Relate helix phase to cadnano's three neighbour directions, 7-base candidate spacing and 21-base repeat, then inspect virtual helices, oligos, routing arrays and explicit format losses in the two-helix fixture.
- `11.04` [Plan a cadnano shape, staples and sequence export](./11-04_plan_cadnano_staples_and_export.md) - offline read-only GUI/CLI lesson; status `manual/hybrid`. Follow the dependency chain from Slice selection and scaffold routing through staple partitioning and sequence derivation to a reviewed, provenance-bound order-table handoff; do not fabricate lost sequences or place an external order.
- `11.05` [Choose a DNA nanostructure recipe from shape to function](./11-05_choose_nanostructure_recipe.md) - offline decision lesson; status `manual/hybrid`. Compare scaffolded origami, DNA bricks and hierarchical assembly, then turn a shape or multivalent aptamer-display idea into explicit mechanical, functional and experimental requirements without claiming delivery or efficacy.

## Confidence Map

Treat the tutorial catalog as three confidence bands:

### Recommended now

- Guided walkthroughs that point back to shared exported artifacts or
  deterministic workflows.
- The generated executable reference hub when reproducibility or artifact audit
  matters most:
  [`docs/tutorial/generated/README.md`](./generated/README.md)
- The single-insert Gibson specialist testing path, especially when paired
  with the offline starter project and `gibson preview` parity check.

### Works with caveats

- Manual/hybrid tutorials that are intentionally mapped to engine or CLI
  routes, but still depend on live GUI wording and layout.
- Multi-insert Gibson walkthrough work for preview/review, with the current
  apply guardrail on destination opening still in force.
- Trace-aware sequencing confirmation via both the GUI specialist and
  CLI/shared shell is ready for deterministic local use.
- Current sequencing-confirmation caveat:
  chromatogram review is still variant-focused rather than a full whole-trace
  browser.

### Exploratory / drift-prone

- Purely manual GUI walkthroughs where screenshots and control labels can drift
  faster than generated runtime chapters.
- Topics whose underlying product areas are still explicitly marked as open
  roadmap gaps rather than stable daily-use paths.

## Machine-Readable Catalog

The discoverable tutorial catalog remains machine-readable and is generated
from `docs/tutorial/sources/`:

- [`docs/tutorial/catalog.json`](./catalog.json) lists both hand-written
  walkthroughs and the generated hub for application discovery.
- [`docs/tutorial/manifest.json`](./manifest.json) lists executable reference
  chapters and their workflow examples for tutorial project generation.

## Type and Status Labels

Use the labels above as trust/maintenance signals:

- `generated+checked`
  - produced from executable examples and validated by
    `cargo run --bin gentle_examples_docs -- tutorial-check`
  - best choice when reproducibility matters most
- `generated+checked/human-pending`
  - generated and machine-checked, but listed separately for explicit human
    functional confirmation
  - use this queue when you want to pick one tutorial and validate that the
    prose, GUI affordances, and expected artifacts still line up
- `manual`
  - hand-written walkthrough
  - useful for GUI and screenshot-driven learning
  - higher drift risk when controls or layout change
- `manual/hybrid`
  - hand-written tutorial with explicit links to executable workflows or shared
    engine command paths
  - good bridge between GUI learning and reproducible automation
- `manual/reference`
  - explanatory or operational guide
  - intended for concepts, interfaces, and mental models rather than
    end-to-end biological execution

## Review Labels

Use the review badge to decide what kind of feedback is most useful:

- `review unreviewed`
  - no Codex or human review date has been recorded yet
  - run the tutorial and report whether the prose, GUI labels, commands, and
    artifacts still match what you see
- `review codex_reviewed`
  - Codex has reviewed wording, workflow clarity, and reproducibility against
    repository evidence
  - this is not a substitute for human scientific approval
- `review human_reviewed`
  - a named human reviewer has recorded a review date in
    `docs/tutorial/review_manifest.json`
- `review stale`
  - the recorded human review is older than the freshness window or a
    dependency-aware check has detected changed tutorial source, workflow, or
    declared graphics inputs

## Suggested Learning Paths

### Path A: New to GENtle

1. Read [`docs/tutorial/04-01_simple_pcr_selection_gui.md`](./04-01_simple_pcr_selection_gui.md)
2. Use [`docs/tutorial/landscape_overview.md`](./landscape_overview.md) to choose your next topic.
3. Open [`docs/tutorial/generated/README.md`](./generated/README.md) when you want the matching executable reference chapter.

### Path B: GUI-first cloning planning

1. Read [`docs/tutorial/08-02_vkorc1_variant_followup_expert_gui.md`](./08-02_vkorc1_variant_followup_expert_gui.md)
2. Continue with [`docs/tutorial/08-04_vkorc1_warfarin_promoter_luciferase_gui.md`](./08-04_vkorc1_warfarin_promoter_luciferase_gui.md) if you want the fuller background and CLI mapping
3. Use [`docs/tutorial/08-05_reporter_construct_handoff_cli.md`](./08-05_reporter_construct_handoff_cli.md) to turn the saved promoter-candidate report into a reviewed macro-readiness plan
4. Save the resulting project state and exported bundle for later CLI/agent replay

### Path B1: GUI-first simple PCR

1. Open `File -> Open Tutorial Project...` -> `Primers, PCR & qPCR` -> `04.01 Simple PCR From a Selected Core Region`
2. Follow [`docs/tutorial/04-01_simple_pcr_selection_gui.md`](./04-01_simple_pcr_selection_gui.md) from the loaded TP73 starter project
3. Use the richer executable PCR chapter afterward if you need batch queueing or painted primer windows

### Path B6: CLI-first multi-transcript PCR

1. Run the canonical offline workflow in [`04.06 Synthetic Transcript-Panel CLI Regression Walkthrough (Not PATZ1)`](./generated/chapters/04-06_patz1_transcript_assay_panels_cli.md)
2. Replay its endpoint operation through `primers design-transcript-assay-panel @FILE` and inspect the first-end x terminal-end band matrix
3. Replay its required-junction SYBR operation and confirm that no internal probe is created
4. Use one explicit `--state` project to list, show, and export both persisted reports before adapting the operations to real transcript annotations
5. Continue with [04.07](./04-07_transcript_assay_followup_gui_cli.md) for RT pools, selection evidence, external specificity and approved study planning

### Path B3: TFBS similarity sign-off

1. Read [`docs/tutorial/08-01_tfbs_similarity_ranking_gui.md`](./08-01_tfbs_similarity_ranking_gui.md)
2. Load the tiny synthetic FASTA and verify the GUI `TFBS similarity` path end-to-end
3. Replay the matching offline workflow and ClawBio request if you want parity before release sign-off

### Path B4: Promoter motif foreground/control review

1. Begin with [`docs/tutorial/generated/chapters/08-03_promoter_design_artifact_slice_offline.md`](./generated/chapters/08-03_promoter_design_artifact_slice_offline.md) if you want the offline single-promoter artifact slice first
2. Read [`docs/tutorial/08-06_promoter_motif_control_comparison.md`](./08-06_promoter_motif_control_comparison.md)
3. Export foreground and control promoter TFBS summaries with the same motif panel, score kind, and promoter window
4. Compare common motifs, weaker-than-control motifs, and motif co-occurrence rows before deciding which candidates deserve occupancy, expression, or reporter follow-up

### Path B2: Protein workflow sanity checks

1. Read [`docs/tutorial/06-02_protein_transcript_native_expert_gui.md`](./06-02_protein_transcript_native_expert_gui.md)
2. Verify transcript-native Protein Expert open/export from one local project
3. Continue with [`docs/tutorial/06-01_protein_reverse_translation_gui.md`](./06-01_protein_reverse_translation_gui.md)
4. Confirm reverse-translation provenance and lineage reopen behavior

### Path C: Gibson specialist testing

1. Read [`docs/tutorial/03-05_gibson_specialist_testing_gui.md`](./03-05_gibson_specialist_testing_gui.md)
2. Run the GUI preview/export steps with local inputs
3. Replay the exported plan through `gibson preview` for parity checking

### Path D: Gibson arrangements and gel export

1. Read [`docs/tutorial/03-07_gibson_arrangements_gui.md`](./03-07_gibson_arrangements_gui.md)
2. Optionally begin from [`docs/tutorial/generated/chapters/03-06_gibson_arrangements_baseline.md`](./generated/chapters/03-06_gibson_arrangements_baseline.md)
3. Inspect the prebuilt singleton output containers and reusable arrangement
4. Export one arrangement-level gel with ladders flanking the sample lanes
5. Use the Gibson specialist tutorial separately if you also want to replay the
   cloning step itself

### Path E: Synthetic Biology design-build-verify

1. Read [03.09 Synthetic Biology in GENtle](./03-09_synthetic_biology_design_build_verify.md) for the evidence boundaries between design, predicted assembly, physical tracking and verification.
2. Author the target and unresolved constraints in [03.12 Desired Construct Cartoon](./03-12_desired_construct_cartoon.md) without inventing parent sequences.
3. Exercise the exact-output constraint workflow in [06.07](./06-07_synthetic_sequence_design.md).
4. Preview and apply the separate synthetic Gibson fixture in [03.05](./03-05_gibson_specialist_testing_gui.md), then inspect arrangements and rack exports in [03.07](./03-07_gibson_arrangements_gui.md) and [03.08](./03-08_gibson_physical_rack_gui.md).
5. Finish with [10.02 Sequencing Confirmation](./10-02_sequencing_confirmation_gui.md), retaining uncertainty and save/reopen evidence rather than claiming biological function.

### Path J: Gibson physical rack and README figure export

1. Read [`docs/tutorial/03-08_gibson_physical_rack_gui.md`](./03-08_gibson_physical_rack_gui.md)
2. Start from the arrangement-ready Gibson tutorial project
3. Open the linked rack draft from the arrangement row
4. Export the pseudo-3D/isometric rack SVG intended for README reuse
5. Optionally export fabrication SVG, carrier labels, and OpenSCAD from the
   same rack state

### Path E: Sequence-analysis and visualization

1. Read [`docs/tutorial/02-03_tp73_cdna_genomic_dotplot_gui.md`](./02-03_tp73_cdna_genomic_dotplot_gui.md)
2. Compare its screenshots to the live GUI state
3. Re-run the corresponding workflow example if you want a deterministic audit
   path

### Path F: Agents and automation

1. Read [`docs/tutorial/01-01_agent_interfaces.md`](./01-01_agent_interfaces.md)
2. Verify capabilities with `gentle_cli help` or MCP `tools/list`
3. Use executable tutorials as the reproducible backing layer

### Path F2: External-service handoff rehearsal

1. Read [`docs/tutorial/09-01_metabion_external_service_handoff_gui_cli.md`](./09-01_metabion_external_service_handoff_gui_cli.md)
2. Read [`docs/tutorial/09-02_geneart_external_service_handoff_gui_cli.md`](./09-02_geneart_external_service_handoff_gui_cli.md)
3. Run `services providers doctor` and `services providers list`
4. Preflight the bundled oligo, m-block, cloned-gene, and protein-expression
   request JSON examples
5. Generate quote-handoff bundles and inspect normalized JSON/CSV, email draft,
   WOP checklist, warnings, and required follow-up
6. Repeat the same review in `Services -> External Services...`

### Path G: GUI-first sequencing confirmation

1. Read [`docs/tutorial/10-02_sequencing_confirmation_gui.md`](./10-02_sequencing_confirmation_gui.md)
2. Load the tiny expected construct and baseline sequence
3. Import the bundled `3100.ab1` trace inside `Patterns -> Sequencing Confirmation...`
4. Run confirmation and inspect the intended-edit chromatogram
5. Reopen the stored report from lineage

### Path H: Trace-aware sequencing confirmation via shell/CLI

1. Read [`docs/tutorial/10-01_sequencing_confirmation_trace_cli.md`](./10-01_sequencing_confirmation_trace_cli.md)
2. Import the bundled `3100.ab1` trace into a dedicated temporary CLI state
3. Run `seq-confirm ... --trace-id ...` and inspect the stored report
4. Export JSON + TSV evidence artifacts for handoff or regression checks

### Path I: Batch RNA-read target-gene cohort comparison

1. Read [`docs/tutorial/07-01_rna_read_batch_gene_support_cli.md`](./07-01_rna_read_batch_gene_support_cli.md)
2. Start from one prepared target locus and identify the seed `mRNA` feature id
3. Interpret one saved RNA-read report per gzipped cDNA FASTA input
4. Align each saved report with `rna-reads align-report --selection all`
5. Export one target-gene sample sheet for abundance, exon-pair co-presence,
   and mean-length comparison

### Path J: TP73 UniProt/Ensembl projection audit

1. Optionally begin from the executable companion:
   [`docs/tutorial/generated/chapters/06-05_tp73_uniprot_projection_audit_cli.md`](./generated/chapters/06-05_tp73_uniprot_projection_audit_cli.md)
2. Read [`docs/tutorial/06-05_tp73_uniprot_projection_audit_cli.md`](./06-05_tp73_uniprot_projection_audit_cli.md)
3. Run the integrated `uniprot audit-projection ...` path on the stored TP73 projection
4. Inspect the saved audit report and local unsent maintainer-email draft
5. Rebuild the same reasoning from `resolve-ensembl-links`, `transcript-accounting`,
   `compare-ensembl-exons`, and `compare-ensembl-peptide`
6. Run `uniprot audit-parity ...` to compare the integrated Rust audit against
   the public primitive composition

### Path K: Tutorial planning and dependency triage

1. Read [`docs/tutorial/landscape_overview.md`](./landscape_overview.md)
2. Choose whether you want generated executable depth, GUI walkthrough depth,
   or contributor/reference material first
3. Use the dependency map to decide which starter chapter or companion tutorial
   should come before the page you actually want to follow

## Contributor Notes

When adding a tutorial, decide and document all three of these explicitly:

1. Tutorial type: walkthrough, executable chapter, or reference guide
2. Status: `generated+checked`, `manual`, `manual/hybrid`, or
   `manual/reference`
3. Primary audience: GUI-first, CLI-first, agent-facing, contributor, or
   biology-specific

Contributors should link new tutorials from this page in the same change so
discovery remains centralized.

Machine-readable discovery should also be updated in the same change:

- [`docs/tutorial/catalog.json`](./catalog.json)
- [`docs/tutorial/sources/catalog_meta.json`](./sources/catalog_meta.json)
- relevant [`docs/tutorial/sources/*.json`](./sources/)

## Maintenance Direction

Current chosen direction:

- keep tutorial authoring grounded in per-tutorial source units under
  `docs/tutorial/sources/`
- generate both:
  - discovery catalog: `docs/tutorial/catalog.json`
  - executable runtime manifest: `docs/tutorial/manifest.json`
- keep workflow execution grounded in `docs/examples/workflows/*.json`
- keep manual/tutorial-reference pages, but surface them through this one
  canonical landing page
- keep the distinction between tutorial, recipe, and reference material
  explicit in page metadata and catalog text

Planned next documentation evolution:

- keep reducing drift between source units and hand-written narrative pages
- explore stronger validation for manual tutorial bodies and page-local metadata
