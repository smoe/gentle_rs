# Dotplots, Flexibility and Alignment

<!-- manual-counterparts:start -->
Related GUI reference: [Map Modes And Dotplot Workspace](../gui/map-modes-and-dotplot-workspace.md).
These topic links do not imply identical feature coverage across interfaces.
<!-- manual-counterparts:end -->

## Preview a dotplot without importing DNA

Use `dotplot preview` to check a sequence against itself or a second sequence.
For example, these synthetic comparisons need no project:

```sh
gentle_cli dotplot preview --sequence-text ACGTACGTACGT --word-size 4 --step 1 --output self.svg
gentle_cli dotplot preview --sequence-text AAACCGTA --reference-sequence-text TACGGTTT --mode pair_reverse_complement --word-size 4 --step 1 --output pair.json
```

In the shared shell, either axis can instead be an existing project sequence:

```text
dotplot preview --sequence-text ACGTACGT --reference-seq locus --ref-start 100 --ref-end 200 --word-size 4
dotplot preview locus --start 100 --end 200 --reference-sequence-text ACGTACGT --word-size 4
```

The query runs along X and the reference along Y. Supply ungapped IUPAC
DNA letters, not FASTA headers. ASCII whitespace is ignored. Spans start
at zero and exclude the end: `100..200` selects bases 101 through 200.
Omitted bounds extend to the sequence ends. Without a reference the default
is `self_forward`; with one it is `pair_forward`. Use
`self_reverse_complement` or `pair_reverse_complement` to compare against
reverse-complement words. The default word size is 12, step 2, mismatches 0.
Only a project reference can supply exon/repeat annotations.

The response always includes `result.dotplot_preview`. Check `truncated`
before interpreting the points. Optional `--output` creates one **new** file:
an SVG figure or the same JSON report without the command envelope. Neither
stores a plot or sequence in the project. Use `dotplot compute` with loaded
sequences for a saved plot and subsequent overlays.

## Preview a DNA composition profile

Use `flex preview` to see where a sequence is AT-rich or has more A than T.
These are composition measures, not measurements of mechanical flexibility.
The same synthetic DNA can be viewed alone or below a dotplot:

```sh
gentle_cli flex preview --sequence-text AAAACCGGTTTTAT --bin-bp 4 --output content.svg
gentle_cli flex preview --sequence-text AAAACCGGTTTTAT --model at_skew --bin-bp 4 --output skew.json
gentle_cli dotplot preview --sequence-text AAAACCGGTTTTAT --word-size 3 --step 1 --flex-model at_skew --flex-bin-bp 4 --output combined.svg
```

The four bins here are `AAAA`, `CCGG`, `TTTT` and `AT`. The last, shorter bin
is kept. Choose one of two models:

- `at_richness` (default): the fraction of all letters that are A or T.
  The scores here are 1, 0, 1, 1. SVG shows them as percentages.
- `at_skew`: `(A - T) / (A + T)`. The scores here are 1, 0, -1, 0.
  Zero can mean equal A and T counts **or** no A or T in the bin.

Only literal A and T count toward A and T totals. Ambiguous IUPAC letters
still occupy positions. Supply ungapped DNA text or a project `SEQ_ID`,
optionally with `--start` and `--end` as above. Bins start at the selected
span and default to 25 bp. Smoothing is off by default. For example,
`--bin-bp 4 --smoothing-bp 12` averages each bin's score with its immediate
neighbors, using only available bins at the edges.

`result.flex_preview.track` contains the scores and original coordinates.
On `dotplot preview`, `--flex-model` adds the same track under
`result.dotplot_preview.flex_track` and beneath the plot in SVG. It always
follows the forward query (X), even for a reverse-complement reference.
Use `--flex-bin-bp` and `--flex-smoothing-bp` to adjust this track.

Without `--output`, only the report is returned. A new `.json` file contains
the report without the command envelope; a new `.svg` file contains the
figure. Neither preview saves a track. For a reusable project track use
`flex compute`, then `dotplot render-svg ... --flex-track ID`.

## Commands

- `gentle_cli`: supported via shared-shell/direct commands:
  - `dotplot preview|compute|overlay-compute|list|show|render-svg`
  - `render-dotplot-svg`
  - `transcripts derive`
  - `flex preview|compute|list|show`
  - `splicing-refs derive`
  - `align compute`
  backed by `PreviewDotplot`, `ComputeDotplot`, `ComputeDotplotOverlay`, `DeriveTranscriptSequences`,
  `PreviewFlexibilityTrack`, `ComputeFlexibilityTrack`, `DeriveSplicingReferences`,
  `AlignSequences`, and `RenderDotplotSvg`.
  - `dotplot compute` supports self and pairwise modes via
    `--mode self_forward|self_reverse_complement|pair_forward|pair_reverse_complement`
    with optional `--reference-seq`, `--ref-start`, and `--ref-end`.
  - `dotplot overlay-compute` accepts repeated `--query-spec JSON_OR_@FILE`
    payloads for shared-reference multi-query overlays; if `--reference-seq` is
    omitted, the owner sequence id is reused as the shared reference.
  - `dotplot render-svg` / `render-dotplot-svg` accept
    `--overlay-x-axis percent_length|left_aligned_bp|right_aligned_bp|shared_exon_anchor`
    so overlay exports can switch between normalized transcript length,
    left-aligned bp, right-aligned bp, and shared-exon-anchor layouts
    without recomputing the dotplot.
  - `transcripts derive` supports:
    - full-sequence derivation (all `mRNA`/`transcript` features)
    - selected feature derivation (`--feature-id`)
    - splicing-scope constrained derivation from one seed feature
      (`--scope ...` with exactly one `--feature-id`)
    - additive synthetic local `CDS` + translated-protein qualifiers when the
      admitted transcript has resolvable CDS context and translation-table
      metadata
  - exon-skipped isoform creation is a two-phase shared-shell route:
    - `transcripts exon-skip-plan SEQ_ID --feature-id N [--skip exon_2|START..END ...] [--overlap START..END ...] [--length-mod3 0|1|2] [--coding-mod3 0|1|2] [--coding-context utr-only|cds-only|mixed-utr-cds] [--phase-entry codon-boundary|split-codon|split-codon-1|split-codon-2|unavailable] [--feature-query-json JSON] [--plan-id ID]`
      where exon-skip `START..END` intervals are 1-based inclusive genomic
      coordinates
    - `transcripts exon-skip-materialize PLAN_ID [--candidate-id ID ...] [--output-prefix PREFIX] [--return genbank|cdna_fasta|amino_acid_sequence|amino_acid_fasta ...]`
    - phase 1 stores `gentle.exon_skip_selection_plan.v1`; phase 2 consumes the
      stored plan and creates both a genomic annotation product and retained
      exon cDNA/mRNA sequence
    - introspection exposes stored plans as `exon_skip_plan.exists(PLAN_ID)`;
      materialization readiness requires that fact, while planning can verify it
      after a deterministic `--plan-id` is supplied
    - phase-1 candidate rows include exon position (`ordinal`,
      `transcript_exon_count`, `transcript_position`), support frequency
      (`support_transcript_count`, `support_transcript_total`,
      `support_fraction`), full-exon frame hints (`length_bp`, `length_mod3`,
      `frame_neutral_length`), coding-only frame hints (`coding_skip_bp`,
      `coding_skip_mod3`, `frame_neutral_coding_skip`, `coding_context`),
      flanking intron lengths, optional `left_cds_phase` / `right_cds_phase`,
      stable `cds_phase_entry_kind`, and any `cds_phase_warning` /
      `coding_frame_note`; `--length-mod3`, `--coding-mod3`,
      `--coding-context`, and `--phase-entry` select by those engine-owned
      attributes
    - `--return` lets automation callers request a compact handoff payload in
      the materialization report, such as the adjusted GenBank entry or just
      the amino-acid sequence
    - coding hints are specific to the selected transcript, not all CDS records
      in the locus. Ambiguous associations are rejected; absent CDS context is
      `unknown`, not evidence for a UTR-only exon or a frame-neutral coding skip.
      Materialization projects the original CDS and warns when a coding end is
      lost; it does not replace an annotated fragment with a newly found ORF.
      Rebuild older stored plans before relying on their coding hints.
    - for the committed TP73 `NM_001126241.3` (DeltaNp73beta) annotation, skipping
      the terminal exon `80232..83686` removes 16 coding bases from the 1,353-bp
      CDS. The result is 1,337 coding bp within 1,571-bp spliced cDNA (including
      234 bp of retained 5' UTR), not a complete beta isoform: the native stop is
      lost and two trailing coding bases form an incomplete codon. These are
      local coordinates in `test_files/tp73.ncbi.gb`, not chromosome positions.
  - `transcripts residue-genomic-coordinates SEQ_ID RESIDUE_START [RESIDUE_END]`
    maps transcript-native protein residue(s) back to 1-based genomic codon
    nucleotide positions; `--transcript ID` narrows the query to a transcript
    id, label, or `n-N` feature id, and split codons across exon junctions are
    reported base-by-base in coding order.
- `gentle_js`: baseline support via `apply_operation` (`ComputeDotplot`,
  `DeriveTranscriptSequences`, `ComputeFlexibilityTrack`,
  `DeriveSplicingReferences`, `AlignSequences`) plus
  `render_dotplot_svg(...)` convenience wrapper over `RenderDotplotSvg`.
- `gentle_lua`: baseline support via `apply_operation` (`ComputeDotplot`,
  `DeriveTranscriptSequences`, `ComputeFlexibilityTrack`,
  `DeriveSplicingReferences`, `AlignSequences`) plus
  `render_dotplot_svg(...)` convenience wrapper over `RenderDotplotSvg`.
- `gentle_py`: baseline support via `op(...)` plus
  `render_dotplot_svg(...)` convenience wrapper over `RenderDotplotSvg`.


- Shared shell:
  - Commands:
    - `dotplot compute SEQ_ID [--reference-seq REF_SEQ_ID] [--start N] [--end N] [--ref-start N] [--ref-end N] [--mode self_forward|self_reverse_complement|pair_forward|pair_reverse_complement] [--word-size N] [--step N] [--max-mismatches N] [--tile-bp N] [--id DOTPLOT_ID]`
    - `dotplot overlay-compute OWNER_SEQ_ID [--reference-seq REF_SEQ_ID] --query-spec JSON_OR_@FILE [--query-spec JSON_OR_@FILE ...] [--ref-start N] [--ref-end N] [--word-size N] [--step N] [--max-mismatches N] [--tile-bp N] [--id DOTPLOT_ID]`
    - `dotplot list [SEQ_ID]`
    - `dotplot show DOTPLOT_ID`
    - `dotplot render-svg SEQ_ID DOTPLOT_ID OUTPUT.svg [--flex-track ID] [--display-threshold N] [--intensity-gain N] [--overlay-x-axis percent_length|left_aligned_bp|right_aligned_bp|shared_exon_anchor] [--overlay-anchor-exon START..END]`
    - `transcripts derive SEQ_ID [--feature-id N ...] [--scope all_overlapping_any_strand|target_group_any_strand|all_overlapping_target_strand|target_group_target_strand] [--output-prefix PREFIX]`
    - `transcripts residue-genomic-coordinates SEQ_ID RESIDUE_START [RESIDUE_END] [--transcript ID]`
    - `flex preview (SEQ_ID|--sequence-text DNA) [--start N] [--end N] [--model at_richness|at_skew] [--bin-bp N] [--smoothing-bp N] [--output FILE.svg|FILE.json]`
    - `flex compute SEQ_ID [--start N] [--end N] [--model at_richness|at_skew] [--bin-bp N] [--smoothing-bp N] [--id TRACK_ID]`
    - `flex list [SEQ_ID]`
    - `flex show TRACK_ID`
    - `splicing-refs derive SEQ_ID START_0BASED END_0BASED [--seed-feature-id N] [--scope all_overlapping_any_strand|target_group_any_strand|all_overlapping_target_strand|target_group_target_strand] [--output-prefix PREFIX]`
    - `align compute QUERY_SEQ_ID TARGET_SEQ_ID or --query-sequence-text TEXT --target-sequence-text TEXT [--query-id-hint TEXT] [--target-id-hint TEXT] [--query-range START..END|--query-start N --query-end N] [--target-range START..END|--target-start N --target-end N] [--mode global|local] [--comparison dna|protein|translated-dna] [--query-frame N] [--target-frame N] [--match N] [--mismatch N] [--gap-open N] [--gap-extend N]`
    - `reads acquire status MANIFEST.tsv --cache-dir DIR --work-dir DIR`
    - `reads acquire prepare MANIFEST.tsv --cache-dir DIR --work-dir DIR [--analysis-format fasta|fastq] [--read-layout single_end|paired_end|split_spot] [--threads N] [--max-size SIZE] [--min-free-gb N] [--drop-intermediate-fastq] [--continue-on-error]`
    - `reads acquire inspect RUN_ACCESSION --cache-dir DIR --work-dir DIR`
    - `reads acquire cancel RUN_ACCESSION --cache-dir DIR --work-dir DIR`

### Comparing proteins or translated DNA

Use the same `align compute` command in the CLI or GUI shell. The default is
the existing DNA alignment. To score residues with BLOSUM62, select
`--comparison protein`, or translate each coding-DNA span before scoring:

```sh
gentle_cli align compute --comparison protein --query-sequence-text MWIL --target-sequence-text MWVL
gentle_cli align compute --comparison translated-dna --query-sequence-text TTCCAT --query-frame -1 --target-sequence-text ATGGAG --target-frame 1
```

In the second example both rows read `ME` despite the different DNA strings.
Use project sequence IDs in place of inline text for imported records.
`--mode local|global` and affine gap scores apply to all comparisons;
`--match` and `--mismatch` are DNA-only. Frames are independent, relative to
each selected range, and default to +1. A negative frame reverse-complements
the range first. Standard genetic code (table 1) is used; incomplete terminal
codons are omitted, ambiguous translations are `X`, and stops remain `*`.
There is no automatic frame search or frameshift alignment.

The [tutorial](../tutorial/02-03_tp73_cdna_genomic_dotplot_gui.md#try-a-scored-alignment-instead-of-a-dotplot)
walks through this result. The [agent and scripting reference](../agent_interface.md#pairwise-alignment)
uses the same inputs and report through the typed operation.

The residue report includes both gapped rows. Identity counts equal symbols,
not conservative substitutions. CIGAR and coverage use aligned residues and
complete input residues respectively; aligned start/end coordinates refer to
the original inputs (zero-based, half-open, in ascending order even on the
reverse strand). Each protein or translated span is limited to 10,000 residues.

<!-- manual-page-nav:start -->

---

[CLI Manual](../cli.md) | [Previous: Feature Annotation](features.md) | [Next: Figure and Layout Exports](rendering.md)
<!-- manual-page-nav:end -->
