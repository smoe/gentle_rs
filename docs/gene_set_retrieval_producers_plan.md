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

## G1 Background Inspector and G2 Handoff: Offline Acceptance

On 2026-12-31, macOS 27.3 (26C62), arm64, tested
`5fc0e7d4ec232c84e1939e1cf455809e53971bb3` on main (rebased equivalent
of `b5cac6ea`). Used a clean checkout, committed lockfile, private Cargo
target, and synthetic local inputs. No downloads or enrichment tests.

```sh
cargo test --locked --offline -p GENtle --lib gene_set_background_inspector_
cargo build --locked --offline --bin gentle
cargo check --locked --offline -q
```

Build and check passed. All seven tests passed individually, none ignored:

- `gene_set_background_inspector_ignores_stopped_or_stale_workers_and_clears_handoff`
- `gene_set_background_inspector_two_files_report_duplicates_ambiguity_and_missing_ids`
- `gene_set_background_inspector_refuses_wrong_files_and_unknown_project_ids`
- `gene_set_background_inspector_distinguishes_matching_zero_incompatible_and_invalid`
- `gene_set_background_inspector_rejects_replaced_project_resolution_under_same_id`
- `gene_set_background_inspector_mixed_handoff_keeps_both_inputs_and_project_unchanged`
- `gene_set_background_inspector_renders_without_project_lists_or_catalog_at_two_widths`

Launched the desktop binary directly without `RUST_MIN_STACK`, using a
disposable profile and the hosted Gene Set Inspector. Binary SHA-256:
`532960182a3f48f46366e2026f4e0c38ba3b9d210e5f3abe42dd31e0aa13c61b`.

| Native content size (points) | Result |
|---|---|
| 800 x 600 | Project and file pairs, diagnostics, stop/restart and handoff exercised. Nested scroll areas reached the last group and warnings. Namespace wrapped separately from its field; no required action was inaccessible. |
| 1280 x 800 | Exact size not obtained. At maximized 1440 x 838, the hosted inspector retained its compact width. Mixed inputs, handoff and project switch passed; this was not a wide-panel test. |
| 1920 x 1080 | Beyond the available logical desktop; not tested. No native Windows or Linux sign-off. The automated 600- and 1100-point panel renders are not native acceptance. |

Use the local G3Toy reference with project lists `op-1` (G01-G03) and
`op-2` (G01-G10). A matching saved selection JSON plus project background
gave the same 3/3 common and seven background-only IDs. **Use lists in
Functional groups** showed both checked sources, did not run G2 and left
statistics off. Only **Compare groups** produced counts. A missing catalog
reference against bound lists withheld counts rather than reporting zeros.
With the matching reference and local gene-ID GMT (lab, v1):

| Group members | Both project and mixed inputs | Two ID-only files |
|---|---|---|
| G01, G02, G04 | 2/3 vs 3/10 | 2/2 vs 3/4 |
| G03, G05, G06 | 1/3 vs 3/10 | 0/2 vs 1/4 |
| G07, G08, G99 | 0/3 vs 2/10 | 0/2 vs 0/4 |

The two files wrapped a CLI selection (G01 twice, G02, G99, one missing
ID) and MCP background (G01, G02, G04, G05). The exact-ID-only warning,
duplicate, missing ID, ambiguous SharedSym (G01/G04) and G99 outside the
background were distinct. Replacing the selection file with G07/G08 after
checking preserved the checked copy in G2; rechecking gave 0/2 and disabled
handoff. Conflicting releases and a matching-reference empty intersection
also blocked handoff. **Stop waiting** on a whitespace-padded local JSON
kept both paths, discarded the late answer and allowed a fresh check.

Opening another project with the same list IDs cleared the result and
requested a new check, which showed G04-G06 in place of G01-G03. In-session
replacement during dispatch was covered by the regression test. Both project
files remained byte-identical; original project SHA-256:
`6796dfc74743f530085ebccba431f53047a832dfb4929b753aa5bd0075df9adf`.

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

## G5 and G6 Offline Acceptance

macOS 27.3 (26C62), arm64, 2026-12-31. Detached clean checkout of
`306c7e319b169addbaa94e0344e05f4feef76e1b` (includes G6 at `36354174`
and the Inspector worker fix at `e4d1ba40`); private Cargo target.

```sh
cargo test --locked --offline -p GENtle --lib --bin gentle_cli gene_set_groups_limma_
cargo build --locked --offline --bin gentle --bin gentle_cli --bin gentle_mcp
```

All three binaries built. All seven tests passed (six library, one CLI; none ignored):

- `gene_set_groups_limma_refuses_invalid_or_incomplete_requests`
- `gene_set_groups_limma_reports_unmatched_features_ambiguities_and_raw_source_digests`
- `gene_set_groups_limma_joins_by_id_and_counts_each_eligible_gene_once`
- `gene_set_groups_limma_mcp_matches_quoted_shell_and_keeps_project_unchanged`
- `gene_set_groups_limma_uses_prepared_symbols_and_withholds_ambiguous_evidence`
- `gene_set_groups_limma_inspector_reopens_without_sources_and_checks_selection`
- `gene_set_groups_limma_cli_projects_tsv_and_preserves_audit_json`

### Inputs and controls

The local E-MTAB-14704 Clariom D contrast `AdTAp73alpha-AdGFP` had
138,745 transcript clusters. No arrays were refitted or downloaded.
The earlier annotation lacked a gene column. For a temporary TSV, keep
`feature_id` and every original `geneassignment`, adding `gene_symbol`
with the `first_gene_symbol` rule in `scripts/probe_regions_oligo.R`.
The first displayed name is not proof of an unambiguous assignment.
Match against the prepared Human GRCh38 Ensembl 116 gene index.
Use three technical GMT panels, not curated pathways: take every 100th
lexicographically sorted distinct eligible ID starting at offsets 0, 1
and 2, independently of fold change. Provider `local`, version `v1`.

| Local input | SHA-256 |
|---|---|
| `transcript_cluster_limma_AdTAp73alpha-AdGFP.tsv` | `033bf43e17f2356136eb95e0c895653793d4111670ffb8aa78148a084cd2e06e` |
| Original `transcript_cluster_feature_annotation.tsv` | `aec0f4b112afed014efd22a08c4def3328f13e48b1140921d16044e2f1f2272c` |
| Temporary annotation projection | `a5de2f2e458f96a99ee802b3d1cf3cd2d717bec76d97db7c24de3ee893515651` |
| Prepared `genes.json` | `f9e89275e647477e3bb8cf227b1f3a91e278f8d1aeec1aa62b045d1ce14c5966` |
| Technical GMT | `abf3b81460ee6b0a86a54f0e5cde08f7db8d72a67d9eb5508196a0c7ab76bea3` |

The installed manifest pins older FASTA and GTF URLs containing
`/release-116/vertebrates/`. The current catalog correctly rejected this
combination ("Installed sequence source conflicts with the catalog").
For this replay only, export `assets/genomes.json` from `e0071c7b`
(SHA-256 `3858f8d9ef4b2bdfb330d4bfdab7e005b24f7e338e58316666d9dc8d545d9f6d`).
Use that catalog and the existing cache directory for both inputs.
The legacy index lacks a build-time gene-index hash. Matching the URLs
does not supply the missing evidence: all three real rows stayed
`id_only` with no p-values.

### CLI and MCP

Use `gene-sets compare-groups --limma @request.json` with
`--group-catalog`, `--member-kind gene_id`, provider ID/version, the same
reference options as the request, and `--format json` or `--format tsv`.
Compare with MCP `op` / `InspectGeneSetGroups` using the same limma object,
catalog and format. Request `hypergeometric-bh` (`hypergeometric_bh` in
MCP) except for the counts-only control.

All 16 process comparisons passed (eight cases, two formats each).
The structured reports matched including provenance and exclusions;
TSV matched byte for byte. Cross-checked TSV counts, direction, digests
and withheld p-value cells against JSON. Thresholds: absolute logFC at
least 1, adjusted p at most 0.05.

- Real contrast, Up and Down: an independent tally matched every feature
  ID, mapped gene and decision. 1,206 Up calls selected 1,189 genes;
  312 Down calls selected 311. Both used the same 30,719 distinct genes,
  including 1,373 with repeated measurements and none with opposing calls.
  31,349 features were below threshold. Of 105,878 exclusions, 52,584
  lacked annotation, 45,731 had no exact match, 5,993 had ambiguous
  annotations and 1,570 matched multiple loci.
- Synthetic control, Up and Down plus counts-only Up: two Up calls for
  G01 counted once. G02 had opposing calls and remained in the seven-gene
  background only. Down selected G08 and G09. One missing measurement,
  one ambiguous annotation and one annotation-only row were excluded.
  Counts-only omitted enrichment.
- Clean control, Up without a reference and Up/Down with the prepared
  G3Toy reference: the same unambiguous ID mapping gave no tests without
  reference proof and three of three tested groups with proof. All six
  sets of numeric results matched between JSON and TSV. Independent
  enumeration of the hypergeometric upper tail and BH adjustment
  confirmed both raw and adjusted p-values.

### Native macOS Inspector

The unmodified desktop binary (SHA-256
`1977e9117b44208aecd3d9b1087395c3d657435dca18089a5426dd5cbbb8bdca`)
ran outside Cargo without `RUST_MIN_STACK`, using a separate profile.

- In a 1280 x 838 Inspector, loaded local control TSVs and GMT, switched
  groups and checked the two bars against the side-by-side details. Up
  selected 1/7. Changing to Down, minimum 0.5 and maximum 0.02 selected
  3/7. Switching on testing showed 0/3 tested, not invented p-values.
  Opening the input form and measurement evidence together pushed the
  results below the window without a way to scroll the page.
- In an 800 x 600 main window with a hosted Inspector, `Stop waiting`
  discarded a pending 28 MiB real-report load. No late result appeared.
  After moving a separate control's source files out of reach, its JSON
  reopened with Down 2/7 and the three exclusions. Switching to Second
  updated the details below the list to 2/2 versus 4/7. The evidence
  retained p01/p02 for G01 and opposing p04/p05 calls for G02.

### Scroll repair and retest

Same base SHA plus the local `src/app/gene_set_groups_ui.rs` change
(Git blob `13191a3972dda7a618f49c1922e144677d3d33f6`). Rebuilt with
`cargo build --locked --offline --bin gentle`; desktop binary SHA-256
`ef1472d639e1fbcf63a1272a5135969191cd61c0a0d6b5bd4a00ca169cac7cc7`.
The toolbar stays fixed above a scrollable form and report. No statistical
or file-format change.

`cargo test --locked --offline -p GENtle --lib -- gene_set_groups_inspector_ gene_set_groups_limma_`
passed all 12 library tests (none ignored), including the six G6 library
tests above. The new
`gene_set_groups_inspector_scrolls_past_expanded_inputs_to_details`
checked the scroll range at 800 x 600 and 1280 x 800 in egui, with
reserved space for expanded evidence. This was not a native resize test.
`cargo check --locked --offline -q` also passed.

- At 800 x 600, with both panels expanded, scrolled down and clicked
  Third. The details below the list changed to 1/1 versus 2/7. Changing
  direction and thresholds cleared the old result. Switching testing
  on and back off returned to counts only with the same Down selection.
- In the separate 1440 x 838 Inspector, reopened the offline JSON and
  repeated the expanded-form comparison. Scrolling exposed both columns
  and Second's 3/3 versus 4/7. The feature table showed p09 missing a
  measurement, p10 ambiguous and p12 absent from the contrast. The
  nested lists still need separate scrolling when space is tight.
- Both app runs exited normally. The project remained saved, Undo/Redo
  0/0, SHA-256 `6796dfc74743f530085ebccba431f53047a832dfb4929b753aa5bd0075df9adf`.
  Source, reference, control and catalog hashes remained unchanged.

Native sizes are logical points. The exact 1280 x 800 native size was
not obtained. The display could not fit 1920 x 1080 at native scale.
No native Windows run or full workspace suite.

## G7 Offline Acceptance

2026-12-31, macOS 27.3 (26C62), arm64. Clean detached checkout of
`7396a01f8d57dc9107d4af6ab41abf684503d4c9` on `main`, parent
`75e95337449bd60aceb9873d83633d8047626d5e`. Private Cargo target.

```sh
cargo test --locked --offline -p GENtle --lib --bin gentle_cli gene_set_heatmap_
cargo build --locked --offline --bin gentle --bin gentle_cli --bin gentle_mcp
cargo check --locked --offline -q
```

All 11 tests passed (six engine, two GUI, one each for shell, MCP and
CLI; none ignored). Build and check passed. The macOS linker warned
about the size of `__eh_frame`.

- `gene_set_heatmap_aligns_by_name_and_partitions_three_columns_without_mutation`
- `gene_set_heatmap_cli_projects_svg_tsv_or_structured_json_from_saved_results`
- `gene_set_heatmap_colour_ceiling_never_changes_values_or_turns_underflow_into_zero`
- `gene_set_heatmap_inspector_drops_late_results_and_clears_inputs_on_project_change`
- `gene_set_heatmap_inspector_keeps_hit_measurements_and_zero_distinct_across_widths`
- `gene_set_heatmap_limma_reopens_without_inputs_and_preserves_thresholds_and_id_only_status`
- `gene_set_heatmap_mcp_matches_quoted_shell_in_all_formats_without_project_edits`
- `gene_set_heatmap_preserves_tested_zero_missing_and_counts_only_across_exports`
- `gene_set_heatmap_rejects_bad_partitions_statistics_duplicate_inputs_and_invalid_scale`
- `gene_set_heatmap_shell_rejects_bad_options_without_opening_reports`
- `gene_set_heatmap_withholds_shared_claims_for_changed_background_reference_or_definition`

### Heatmap controls

Use the local synthetic G3Toy reference and saved Functional groups JSON.
For the G6 control, use Up, minimum absolute logFC 1, maximum adjusted
p 0.05, and the same seven background genes (G01-G05, G08, G09).
The Focus group contains G01-G05. The three selections are
A (G01, G02, G03), B (G01, G02, G04) and C (G01, G05).
G01 has two measurements: p01 (2, 0.01) and p02 (1, 0.05).
Keep both measurements but count the gene once. For the zero control,
use the saved G3 Partial/Zero/All/Full report, G3 Full/All subset and
the corresponding four-group counts-only report.

### Process and export results

```sh
gentle_cli --state G7.gentle.json gene-sets heatmap --report A three/A.json \
  --report B three/B.json --report C three/C.json --metric fold --scale-max 4 --format json
gentle_mcp --state G7.gentle.json
```

Use the same absolute paths and labels in the MCP `op` tool's
`InspectGeneSetHeatmap.request.reports`. Repeat with TSV and SVG and
with CLI `adjusted-p` / MCP `adjusted_p`. The inputs included a bare
report, a CLI result and a wrapped MCP result.

- CLI and MCP matched in all three formats for eight cases: both metrics
  for the two controls and four separate Fold counterexamples. Checked
  332 matrix positions against the saved rows: order, source hashes,
  statuses, counts, measurements and values in JSON/TSV, plus labels,
  displayed precision and grey versus quantitative cells in parsed SVG.
- Independent set intersections and differences confirmed G01 shared by
  all, G02 shared by A and B only, G03/G04/G05 exclusive to A/B/C.
  Zero had fold 0 and adjusted p 1 in the full report, was missing in
  the subset and had counts only in the third. All had no contrast.
- Removing the G09 measurement (also flagged for review), changing the
  annotated release from r1 to r2, dropping G05 from Focus, or raising
  the logFC threshold to 1.1 withheld membership comparisons on affected
  rows. No shared or exclusive lists were fabricated.
- No array fitting or downloads. All 25 tracked QA files, including the
  project, retained their SHA-256 digests after the process and GUI runs.

### Native macOS results and limits

Ran the built executable outside Cargo with `env -u RUST_MIN_STACK`
and a disposable profile. Binary SHA-256:
`150d2803705c311c3479b13f6553ee865e50b3ede69d7687865e5e5797fdf8e8`.

- Genome > Gene Set Inspector > Heatmap: loaded three files, reordered
  B before C, changed A to Alpha and back, and removed a column.
  Editing inputs cleared the previous matrix. Scrolled to Track20 and
  back. Focus cell details matched the partitions and both G01 features.
  Missing, counts-only and tested zero remained distinct on screen.
- Switched Fold to Adjusted p and increased the colour maximum from 4
  to 5 without changing the displayed p-values. Pasted all three exports
  into plain text files. Against CLI/MCP at the same settings, all JSON
  fields matched, TSV (42,670 bytes) and SVG (13,221 bytes) were byte
  identical to CLI. Checked all 66 positions again at this scale.
- Added 100 MiB of leading JSON whitespace to each of two temporary G6
  reports to keep the reader busy. Stop waiting retained both inputs;
  starting again and choosing File > New Project during reading cleared
  them. Neither stale result appeared. Status saved, Undo/Redo 0/0;
  project SHA-256
  `6796dfc74743f530085ebccba431f53047a832dfb4929b753aa5bd0075df9adf`.
- The hosted Inspector and a separate native Inspector were exercised.
  At 1440 x 838 logical points the four-column warnings wrapped without
  covering the matrix. Detail values can be verbose (e.g. 1.4000000000000001
  versus tile 1.4). No functional defect reproduced. Could not establish
  exactly 1280 x 800; 1920 x 1080 exceeded the available logical desktop.
  Both exact sizes and native Windows remain open.

## G8 Offline Acceptance

2026-12-31, macOS 27.3 (26C62), arm64. Tested the merged main revision
`ecc60c603fd3e4281b001086d218e801aa001c68` in a clean detached checkout
with private Cargo outputs. Compared with `5e8cc1ea`, only the G1/G2
task document differed. The tests, binaries and native results below
refer to this revision **before** the registry correction.

```sh
cargo test --locked --offline -p GENtle --lib --bin gentle_cli gene_heatmap_
cargo check --locked --offline --bin gentle
cargo run --locked --offline --bin gentle_examples_docs -- parity-matrix-check
cargo build --locked --offline --bin gentle --bin gentle_cli --bin gentle_mcp
```

All 12 named tests passed (11 library, one CLI; no failures or ignores).
Seven exercised the engine, two the GUI, one each the shell, MCP and CLI.
Desktop check and build passed; the linker warned about `__eh_frame` size.
The initial parity check failed; see the isolated correction below.

- `gene_heatmap_cli_prints_only_requested_projection_from_saved_reports`
- `gene_heatmap_conflict_has_no_summary_value_and_ambiguous_probes_are_not_members`
- `gene_heatmap_expands_both_conflicting_probes_and_preserves_gene_selection`
- `gene_heatmap_exports_escape_labels_and_preserve_unrounded_long_form_evidence`
- `gene_heatmap_filters_keep_whole_rows_and_sort_without_changing_values`
- `gene_heatmap_inspector_shows_saved_probe_at_two_widths_and_drops_stale_worker`
- `gene_heatmap_mcp_matches_shell_for_three_formats_and_keeps_project_bytes`
- `gene_heatmap_refuses_known_reference_conflicts_even_with_a_third_unbound_column`
- `gene_heatmap_refuses_missing_group_bad_scale_and_inconsistent_annotations`
- `gene_heatmap_retains_unselected_zero_and_empty_selection_without_mutation`
- `gene_heatmap_scopes_feature_keys_to_annotation_and_preserves_missing_columns`
- `gene_heatmap_shell_requires_one_group_and_rejects_mixed_options`

### Saved reports and process exports

Reused the local G6 synthetic Up, Down and counts-only Up reports as
`samples/A.json`, `B.json` and `C.json`. Also used the G7 Focus controls
(bare, CLI and MCP wrappers), missing-measurement and release-mismatch
reports. No downloads, array refitting or new statistical tests.

```sh
gentle_cli --state G8.gentle.json gene-sets gene-heatmap \
  --report A "$PWD/samples/A.json" --report B "$PWD/samples/B.json" \
  --report C "$PWD/samples/C.json" --group First --format json
gentle_mcp --state G8.gentle.json
```

Used MCP stdio `tools/call`, tool `op`, `confirm: true`, operation
`InspectGeneHeatmap` with the same ordered label/path pairs, group,
options and format in `request`. Compared CLI `result.gene_heatmap`
with MCP `structuredContent.result.gene_heatmap` and compared the
separate TSV and SVG payloads byte for byte.

- All 18 comparisons passed: JSON, TSV and SVG for First, Second, Focus,
  First filtered to conflicts with search P05, First filtered to multiple
  probes, and Silent filtered to missing values. Both First filters used
  `--sort conflicts-first --scale-max 1.5`. Checked column hashes, selection,
  probe records and unassigned features against the saved inputs, the
  long-form TSV against the records and 84 parsed SVG tiles against the
  values, labels and colours.
- G04/A retained logFC 0.7 below threshold. G03/p06 had a measured zero;
  G09/p11 in the missing control was annotation-only with no logFC.
  G01 retained both 2 and 1, not their mean. G02 retained the conflict
  (+1.1 and -1.1), not zero. Ambiguous p10 (G06/G10) stayed unassigned.
- Replacing C with the conflicting reference release made both processes
  reject all three formats with `InvalidInput` (references or indexes conflict).

### Native Inspector on macOS

Launched `gentle` outside Cargo with `env -u RUST_MIN_STACK` and an isolated
profile. Binary SHA-256:
`301ea0e69603b58549b06b86f7e585eff193720c553004a2513a1b5316c3f6c1`.

- Genome > Gene Set Inspector > Heatmap: loaded and ordered A/B/C,
  opened Gene heatmap from First / A. Expanded the multiple and conflict
  rows. Positive probes were red, negative blue, zero neutral, and the
  summaries grey. Collapsing G01 kept the G02/p05 detail selected.
  The separate unassigned section showed both p10 annotations.
- Search P05 plus Conflicts narrowed the view to G02. Multiple probes
  with Conflicts first put G02 before G01. The legend followed the
  colour limit from 2 to 1.5. Copy actions disappeared while changes
  were pending. After Apply view, clipboard JSON matched all fields;
  TSV (9,113 bytes) and SVG (8,664 bytes) matched CLI/MCP byte for byte.
  Back to groups retained the original First / A cell.
- With saved G6 Up and Down reports for E-MTAB-14704 (138,745 clusters
  each), Stop waiting during load retained both inputs without a late
  matrix. Restarted, opened Panel1 / Up and scrolled through multiple
  pages of 308 genes. The selection and detail stayed visible. The 0.241
  tile for ENSG00000000003 showed logFC 0.241114214871995 in detail.
  Selected hits left 11 genes. Stopping a second G8 JSON copy kept
  those 11 genes and no late completion replaced the stopped status.
  The egui test separately discarded a pending result on project change.
- Status saved, Undo/Redo 0/0. All ten source reports retained their
  hashes. Project SHA-256 before and after the processes and native run:
  `6796dfc74743f530085ebccba431f53047a832dfb4929b753aa5bd0075df9adf`.

Native Inspector content measured 980 x 760 initially and 1440 x 838
maximized (logical points). At the larger size warnings wrapped and
controls and details remained readable without clipping. Exact native
1280 x 800 could not be set; 1920 x 1080 exceeded the available desktop.
Both sizes remain open. The egui regression used 600 x 720 and 1100 x 720,
not native windows. No native Windows or Linux run.

### Registry correction and retest

The original matrix check failed because `PUBLIC_ENGINE_OPERATION_NAMES`
omitted `InspectGeneHeatmap`. Generating a comparison file dropped that
one row and reduced five shell-only totals by one. The CLI and MCP routes
already worked. Added the name in `crates/gentle-protocol/src/lib.rs`
rather than removing the row from the committed matrix.

Retested `ecc60c60` plus only this one-line change (Git blob
`de9dab103346e028ce009f485f59638179d8ed1d`):

```sh
cargo run --locked --offline --bin gentle_examples_docs -- parity-matrix-check
cargo test --locked --offline -p GENtle --test capability_registry_parity -- \
  shell_annotated_operation_variants_are_in_the_public_engine_registry --exact
cargo check --locked --offline -q
```

All three passed. The matrix matched without regeneration. The registry
test ran once (one passed, none ignored, 34 filtered out). The full
workspace suite and a second native run were not part of this retest.

## G9 and G10 Offline Acceptance

Tested `a7b19629f3604d27af1240b12c66342667cf2f54` including G9
`781945bc573d7fa8d3977f14793427418dced398`, on macOS 27.3 (26C62),
arm64. The detached checkout used its committed lockfile, default
desktop features, private target/build directories, offline Cargo and
`GENTLE_SKIP_REMOTE_TESTS=1`. No downloads, array refit or new statistical
method. The two test filters ran on 2026-12-31.

```sh
cargo test --locked --offline --lib heatmap_comparison_
cargo test --locked --offline --lib gene_probe_navigation_
cargo check --locked --offline -q
cargo build --locked --offline --bin gentle
```

G9: 6 passed, 0 failed, 0 ignored. Each reported `ok`:

- `heatmap_comparison_inspector_stale_save_never_publishes`
- `heatmap_comparison_requires_unique_labels_bytes_and_a_current_matrix`
- `heatmap_comparison_matches_file_only_g7_and_never_overwrites`
- `heatmap_comparison_round_trip_preserves_order_settings_and_gene_evidence_without_files`
- `heatmap_comparison_inspector_transfers_once_and_keeps_matrix_on_failed_open`
- `heatmap_comparison_rejects_relabelled_reordered_or_replaced_inputs`

G10: 8 passed, 0 failed, 0 ignored. Each reported `ok`:

- `gene_probe_navigation_inspector_discards_late_location_after_selection_changes`
- `gene_probe_navigation_refuses_truncation_wrong_reference_and_stale_sequence`
- `gene_probe_navigation_keeps_all_anchors_and_only_overlapping_exon_segments`
- `gene_probe_navigation_focus_selects_local_interval_without_changing_project`
- `gene_probe_navigation_junction_selects_individual_edges_in_both_orientations`
- `gene_probe_navigation_preserves_original_annotation_bytes_across_g6_to_g9`
- `gene_probe_navigation_inspector_requires_one_exact_feature_and_column_digest`
- `gene_probe_navigation_refuses_conflicting_locations_wrong_ids_and_partial_junctions`

Both the check and GUI build passed. The macOS linker warned about
compact unwind offsets in `__eh_frame`. The app reported the tested
revision above (build 1798755791852, executable SHA-256
`babc9873ba05ecc35d6ecb1b18556b3059d9282d6d95cf187ebd701d3baad724`).
The native session ran outside Cargo with `RUST_MIN_STACK` unset,
an isolated profile and `GENTLE_MACOS_NATIVE_CHILD_VIEWPORTS=1`,
2026-12-31 to 2027-01-01 local time.

### G9: native comparison and restart

Used local synthetic G6 controls: G3Toy reference and cache, seven
measured genes, eight features, gene IDs, Control contrast, absolute
logFC at least 1, adjusted p at most 0.05, local GMT and the existing
one-sided BH option. No primary array data were processed.

- **Direct transfer passed.** Compared Up (1/7 selected) and Down (2/7)
  separately. Each **Add to heatmap** supplied one snapshot without a
  JSON export. Added a third saved G6 Up report with a different
  annotation digest. Renamed and moved columns to Down, Up, File.
  The inspector correctly withheld gene membership comparisons.
- **Display and save passed.** Switched from fold to adjusted p and
  changed the colour maximum from 4 to 5. The table gives fold / BH p
  rounded to three decimals. Independently checked the manifest and
  all three embedded report SHA-256 values, including byte identity of
  File with its input. Saved comparison SHA-256:
  `9071733479ab6627dabea5afc3e1a7e17b58ae93eb24efce47413363c72c5388`
  (includes local paths).

| Group | Down | Up | File |
| --- | --- | --- | --- |
| First | 0 / 1 | 2.333 / 0.643 | 2.333 / 0.643 |
| Second | 1.750 / 0.786 | 0 / 1 | 0 / 1 |
| Third | 1.750 / 0.786 | 3.500 / 0.643 | 3.500 / 0.643 |

- **Cold reopen passed.** Quit the process and moved the original
  report, contrast, annotation and GMT out of their recorded paths.
  Reopened from zero columns. Order, labels, all nine adjusted values,
  metric and maximum matched. Reopening First in G8 retained the two
  G01 probe values (p01: +2, adjusted p 0.01; p02: +1, 0.05).
  Separate annotation rows still showed dashes, not the measured
  zeros seen for G02 and G03.
- **Recovery passed.** An existing destination stayed byte-identical
  even after confirming Replace in the system dialog. An edited label
  without a matching manifest was rejected. **Stop waiting** while
  opening a valid comparison padded with 320 MiB of JSON whitespace
  did not install its renamed column. The valid matrix and First/Up
  selection survived each case.

### G10: native probe navigation

Restored only the synthetic CRLF annotation (SHA-256
`85e9525ce3fe5d8172325723dd09dc2e980f3d908c332bed51e41d3b125e2003`).
G10 rejected its LF-only copy. The original passed the digest check.
Confirmed G3Toy explicitly. Two verified opposite-strand windows over
chr1:1..300 were offered, not the unverified third. Each button opened
the indicated DNA window. These are 1-based inclusive positions,
cross-checked against the viewer's zero-based half-open selections;
reverse maps [a,b] to [301-b,301-a].

| Target | Forward | Reverse | Result |
| --- | --- | --- | --- |
| p01 (+) | 14..16 | 285..287 | Pass |
| Overlapping exon segment only | 11..18 | 283..290 | Pass |
| p02 (-), first junction edge | 80 | 221 | Pass |
| p02 (-), second junction edge | 21 | 280 | Pass |

- **Refusals passed.** p04 had conflicting positions (209..214 and
  209..215); p06 declared WrongToy. Neither offered a target. Switching
  probes cleared old targets. Switching to another project without
  anchors cleared the matrix and requested a reload. Stale sequence
  content and late answers were tested by regression, not by editing
  a live sequence.
- **State passed.** No new title asterisk; status saved, Undo 0 / Redo 0.
  Both project files and all input checksums matched after exit.
  The original anchored project SHA-256 was
  `b19b5775585f3708fba1c8ec3616e363e69f22fbca7e98574f027229d8dc37fe`.

### Display and open checks

- **Native macOS:** 980 x 760 and maximized 1440 x 838 content points
  (980 x 792 and 1440 x 870 including title bar). G9 controls, warning
  and selected-cell details were readable. At the larger size, expanding
  all three genes required scrolling. The last reverse junction button
  was reachable and selected base 280. No inaccessible action or
  overlapping label observed in these paths.
- **Supplementary egui layout passed** at 1280 x 800 and 1920 x 1080.
  A temporary test-only copy of the same revision loaded the native
  comparison and rendered the inspector with G01 expanded for probe
  selection. The group detail, file and scale controls, annotation
  and navigation controls and all eight target labels were inside
  their clip rectangles. The lowest target text ended at y=753.5.
  `cargo test --locked --offline --lib qa_g9_g10_layout_two_exact_viewports -- --nocapture`
  ran 1/1 after recompilation; an initial empty filter was discarded.
  This separate harness is not part of the 14 regressions or a native
  window test.
- **Still open:** exact native 1280 x 800 and 1920 x 1080 windows.
  The smaller size could not be set reliably; the larger exceeded the
  desktop. No native Windows or Linux run.
- **Authentic probe navigation remains open.** The available E-MTAB-14704
  report-bound mapping has no genomic coordinates. Local transcript
  cluster and probeset annotations do not match that digest. The
  synthetic geometry above is not a real-array acceptance result.

## G11 and G12 Offline Acceptance

2027-01-01, macOS 27.3 (26C62), arm64. Isolated checkout
`ec04879aa569fa5ed7d88286067ee9cdc8007922` includes `1bd4f4c5` and
`20a97985`, not the later lockfile change on main. Private target, desktop
defaults, one Cargo command at a time; no downloads, array refitting or new statistics.

```sh
cargo test --locked --offline --lib --bin gentle_cli g11_
cargo test --locked --offline --lib --bin gentle_cli g12_
cargo check --locked --offline -q
cargo build --locked --offline --bin gentle --bin gentle_cli
```

On the unmodified commit G11 passed 8 library + 1 CLI; G12 passed 10 of
11 library tests, then Cargo stopped before the CLI test. In the empty
foreground fixture, X outside Target was still selected, so Target was a
counted zero, not uncounted. Set the outside logFC to zero for this case
only and assert the empty foreground explicitly. The separate glossary
failure was a smoke invocation combining mutually exclusive `--report` and
`--comparison` for both heatmaps. Exercise the latter on its own, still
requiring `--group` for the gene view. No parser or analysis changes.

After the test-only corrections on that SHA: G11 9/9, G12 12/12, no
ignored cases, check and desktop/CLI build successful. The separate
`--lib` run passed the 11 `gene_heatmap_` tests and
`engine_shell::tests::glossary_cli_usage_flags_parse_one_by_one`. Temporary
UI probes were not counted as repository regressions. The prior full Nextest
suite was not rerun.

```text
g11_cli_replays_comparison_as_structured_json_or_plain_tsv_and_svg
g11_gene_replay_retains_filters_missingness_and_independent_logfc_scale
g11_group_replay_preserves_all_formats_and_overrides_only_requested_colours
g11_mcp_refuses_mixed_or_modified_inputs_without_creating_state
g11_mcp_replays_both_heatmaps_like_the_shell_in_all_formats
g11_operation_json_requires_one_source_and_preserves_legacy_wire_shape
g11_replay_rejects_projection_unknown_group_and_tampered_snapshot
g11_shell_requires_one_source_and_exposes_both_alternatives
g11_shell_round_trips_comparison_paths_without_opening_them
g12_cli_shared_genes_projects_only_the_requested_export
g12_counts_unique_hit_groups_and_never_forms_pairs_across_columns
g12_distinguishes_absent_probe_data_from_no_conflict_and_refuses_mixed_releases
g12_empty_selection_withholds_membership_but_keeps_saved_conflict_evidence
g12_exports_preserve_sources_conflicts_and_nonempty_pairs
g12_inspector_filters_conflicts_and_follows_a_pair_to_its_own_column
g12_inspector_keeps_overview_across_drilldown_and_drops_stale_work
g12_mcp_shared_genes_matches_shell_from_comparison_in_all_formats
g12_refuses_excess_pair_fanout_instead_of_truncating
g12_replays_frozen_inputs_and_leaves_default_group_output_unchanged
g12_retains_qualifying_probe_conflicts_without_promoting_them_to_hits
g12_shell_view_is_optional_and_exclusive_to_the_group_heatmap
```

### Saved inputs and exports

Local synthetic G9 comparison SHA-256
`9071733479ab6627dabea5afc3e1a7e17b58ae93eb24efce47413363c72c5388`,
columns Down, Up, File. The original source paths were absent. Extracted
each embedded report exactly, verified its digest, ran with three labelled
`--report` inputs (group metric adjusted-p, maximum 5), then moved those
temporary files away before running with `--comparison`. The latter retained
the original paths. After accounting for those paths alone, the outputs
matched for groups, genes (First) and shared genes.

- Ran real CLI and MCP stdio processes for each input route and each of
  JSON, TSV and SVG. Compared `gene-sets heatmap` with
  `InspectGeneSetHeatmap`, including `--view shared-genes` versus
  `view: shared_genes`, and `gene-sets gene-heatmap` with
  `InspectGeneHeatmap` via MCP `op` with confirmation. Structured reports
  matched; both text exports matched byte for byte between adapters.
- Recomputed within-column intersections from the saved hit lists:
  Second + Third shared G09 in Down; First + Third shared G01 in each of
  Up and File. Cross-checked TSV rows, pair IDs, column digests and limits;
  parsed SVG cell captions, hashes and limits. SVG is a summary, not a
  substitute for the detailed probe records.
- Mixed saved G8 A/B and G7 Extra reports: G02 had opposing calls and no
  hits in A/B; Extra had no probe evidence and lacked First. Missing groups
  and uncounted groups were checked separately from measured zero hits.
- Changed manifest and changed embedded report: both adapters refused
  both corruptions in every view and format. Incompatible references were
  refused for shared genes in all three formats.
- Project SHA-256
  `6796dfc74743f530085ebccba431f53047a832dfb4929b753aa5bd0075df9adf`
  and comparison SHA-256 unchanged after each call, including failures.

### Inspector coverage

Temporary egui probes, not native desktop acceptance: at 1280x800 and
1920x1080, applied searches B, A, C and Beta to Hits and conflicts,
Multiple hit groups, Probe conflicts and Group pairs respectively. Verified
the expected detail, four view selectors, three copy controls and Back to
groups within the clip rectangle. The repository regressions also checked
pair selection, exact gene/column focus, return state and dropping a
pending result on project switch.

A second temporary egui test at both sizes sent pointer events through
the heatmap panel. With input order reversed, followed Alpha + Beta to A,
opened Alpha, expanded A and selected a2 in Time 0 (second column, logFC
3). Back to shared genes kept A and its column; Back to groups kept the
original matrix. Each copy button emitted the complete expected JSON, TSV
or SVG via egui CopyText. Stop waiting discarded a late response and
rebinding to another project cleared a pending shared view.

Not a manual pass: the macOS session was locked, so native window
management, physical interaction and the system pasteboard remain open
at both sizes. Native Windows was not run.

## G13 Offline Acceptance

2027-01-01, macOS 27.3 arm64, isolated checkout
`f252f253f3f958d0ad3d5329d1ed6ca5708f8bf0` (includes `b405c5d5`).
Desktop defaults, private build directories, debug information and
incremental compilation disabled. Sequential commands:

```sh
cargo test --locked --offline --lib --bin gentle_cli g13_
cargo check --locked --offline -q
cargo build --locked --offline --bin gentle --bin gentle_cli --bin gentle_mcp
```

All three exited 0. The linker warned about `__eh_frame` size. `Cargo.lock`
was unchanged. **11 library tests and 1 CLI test passed by name**, none
ignored. Names matched all twelve `g13_` test functions on the tested SHA:

```text
g13_checks_both_byte_digests_and_refuses_malformed_tables
g13_cli_audits_exact_gene_and_column_from_local_group_reports
g13_does_not_override_original_locus_or_accept_ambiguous_netaffx_assignments
g13_duplicate_rows_must_agree_and_never_pick_the_first_position
g13_inspector_binds_results_to_gene_and_column_and_discards_late_replies
g13_keeps_feature_only_evidence_separate_and_never_joins_by_parent_or_name
g13_mcp_replays_same_annotation_audit_as_shell_without_project_writes
g13_replays_all_assigned_probes_without_replacing_the_mapping_or_mutating_state
g13_requires_exact_cell_json_only_and_preserves_ordinary_requests
g13_shell_audit_requires_a_declared_coordinate_system_and_json
g13_symbol_mappings_require_the_saved_token_not_a_new_symbol_lookup
g13_wrong_gene_genome_or_partial_geometry_never_yields_positions
```

### G13 CLI and MCP

Used the [G9 fixture](#g9-and-g10-offline-acceptance) and a copy of its
anchored project. Verified the three embedded reports against their hashes
before replay. With the same `--state` project, compared the full structured
`result.gene_heatmap` for each CLI call with MCP stdio `op`,
`confirm: true`, `InspectGeneHeatmap`, using the same inputs and
[probe audit request](protocol.md#additional-probe-annotation-g13). Also
compared `probe_audit` itself across these two input routes:

```sh
gentle_cli gene-sets gene-heatmap --report Down Down.json --report Up Up.json --report File File.json --group First --probe-audit @audit.json
gentle_cli gene-sets gene-heatmap --comparison G9.json --group First --probe-audit @audit.json
```

All results agreed for G01 / Up, G3Toy, 1-based inclusive. Each TSV was
an independent supplement, never a replacement for the CRLF G6 mapping.

| Supplement | p01 | p02 |
| --- | --- | --- |
| Matching interval with G01; junction without a gene key | Matched, 1:14..16 (+) | Feature ID only, edges 80 then 21 (-) |
| No p01; two p02 rows differing in platform ID | Missing | Ambiguous |
| Wrong gene; incomplete junction | Conflict | Invalid |
| Changed start; different row genome | Conflict | Conflict |

All four non-position statuses withheld coordinates. The first case also
passed with the supplement SHA-256 pinned. Both adapters on **both**
routes refused LF-converted original bytes, an incorrect supplement pin,
the original as its own supplement, the wrong genome, an unknown column
and an absent gene ID. No successful empty audit replaced an error.

### E-MTAB-14704

**Passed for one transcript cluster**, not a whole-array validation.
Replayed the local saved Down and Up G6 reports for
`AdTAp73alpha-AdGFP`, Panel1 / Up, declared Human GRCh38 Ensembl 116.
The saved contrast digest matched the existing limma table. The original
G6 symbol mapping and the additional `transcript_cluster_feature_annotation.tsv`
were separate inputs. No downloads, CEL processing or statistical reanalysis.

CLI and MCP agreed: `ENSG00000000003` / TSPAN6,
`TC0X00010329.hg.1`, one row in each file, `matched`, saved call
`below_threshold`. The local Clariom D Human r1 NA36 hg38 transcript
CSV independently gave chrX:100627108..100639991 (-); the supplied README
specifies 1-based inclusive positions. The report normalised chrX to X.
This is a cluster interval, not a physical footprint for every probe.

| Input | SHA-256 |
| --- | --- |
| Saved Up report | `4ca93a7fe4676257575125a4a53b9a2c045d45308841c2e65d66137904adee75` |
| Saved contrast | `033bf43e17f2356136eb95e0c895653793d4111670ffb8aa78148a084cd2e06e` |
| Original G6 mapping | `a5de2f2e458f96a99ee802b3d1cf3cd2d717bec76d97db7c24de3ee893515651` |
| Additional coordinates | `aec0f4b112afed014efd22a08c4def3328f13e48b1140921d16044e2f1f2272c` |

Project and comparison SHA-256 stayed unchanged after every process,
including refusals. All 27 tracked local test inputs matched the baseline
after both the synthetic and authentic runs.

### G13 Inspector

**Simulated, both 1280x800 and 1920x1080:** a temporary test-only
egui probe rendered the Inspector with the G9 comparison and G10 project
data. It supplied file paths directly, then sent pointer events through
the view. The initial probe looked for G02 without its expand control;
after correcting the selector in the probe, both sizes passed. This was
separate from the twelve regressions and did not change product code.

- All six row labels, interval and junction order, reasons and tooltips
  with source row counts were visible inside their clip rectangles.
  **Copy audit JSON** emitted the same structured JSON as the CLI for
  all three status pairs at each size.
- **Stop waiting** and switching genes dropped pending receivers:
  a deliberately late result could not be delivered. Changing columns
  cleared the previous file selection and confirmation.
- Expanded G01 and selected both probe lines. G10 refused the supplement
  as its original input. With the original file the resolver returned
  p01 14..16 and exon 11..18 (reverse 285..287 and 283..290), and p02
  edges 80, 21 (reverse 221, 280). Project state, mutation revision,
  undo count and dirty flag were unchanged.

**Native acceptance open:** the macOS binary started outside Cargo
without `RUST_MIN_STACK` and exited normally. All 27 file hashes still
matched, but the session was locked. Neither requested size was manually
tested. File dialogs, live cancellation, system clipboard and opening the
DNA windows still need interactive verification. The available screen was
1440x870 points. No native Windows or Linux run.

## G14 Offline Acceptance

macOS 27.3 (26C62), arm64, desktop defaults. Merge
`95ac4a1c465a519445ddeb892dbe5b9374cfb4ec` contains
`b83dd7e5ea1f045a60525b7363d8e88934fc2ab3`. On that exact tree the
first command stopped **before any tests ran**: E0277 at
`src/app/gene_probe_navigation_ui.rs:244`. The shared G10/G14 target list
promised only `Hash`; egui 0.38.1 requires `AsIdSalt` (also `Debug`).
Retested that SHA with **only** the helper argument changed to
`id: impl egui::AsIdSalt` (file blob
`7f75573061f96f9b1060a17a2475ed0a9dcba5df`). No change to either caller's IDs.

Private checkout and build directories; no incremental compilation or
debug information. Sequential runs:

```sh
cargo test --locked --offline --lib g14_
cargo test --locked --offline --lib --bin gentle_cli g13_
cargo check --locked --offline -q
cargo build --locked --offline --bin gentle
```

**G14: 8/8** (five engine, three Inspector), none ignored:

```text
g14_copied_audit_cannot_promote_feature_only_or_unresolved_rows_to_targets
g14_inspector_drops_late_jumps_on_stop_probe_and_cell_changes
g14_inspector_follows_the_exact_probe_line_not_its_name_or_row_number
g14_inspector_rechecks_sources_and_project_before_opening_a_chosen_window
g14_junction_preserves_source_order_and_requires_both_edges_in_one_window
g14_matched_probes_offer_both_orientations_and_exact_exon_segments_without_edits
g14_rechecks_both_file_digests_even_after_targets_were_offered
g14_rejects_replaced_projects_sequences_and_changed_exons
```

**G13: 12/12**, all eleven library cases and one CLI case listed in
[G13](#g13-offline-acceptance), none ignored. Actual passing names matched
all source functions for both filters. Check and build exited 0. The macOS
linker warned about `__eh_frame` size. Unchanged lockfile. Desktop executable
SHA-256: `5a321d94587f5fc5c5e2df331a9f306f37d1aba170f2ff96c831abdfd3bfeef8`.

### Inspector and DNA map

Reused the synthetic G13 project and the G9 comparison containing Down,
Up and File. All three embedded G6 reports matched their saved hashes
and original bytes. For First / G01 / Up, used the original CRLF mapping
and a separate TSV with both p01 and p02 assigned to G01 on G3Toy,
chromosome 1. The ID-only control omits the p02 gene key.

| Input | SHA-256 |
| --- | --- |
| G13.gentle.json | `b19b5775585f3708fba1c8ec3616e363e69f22fbca7e98574f027229d8dc37fe` |
| G9.json | `9071733479ab6627dabea5afc3e1a7e17b58ae93eb24efce47413363c72c5388` |
| Original.tsv | `85e9525ce3fe5d8172325723dd09dc2e980f3d908c332bed51e41d3b125e2003` |
| matched.tsv | `c785da16de37b8e40ed8b83f4fd224d3e559f464abb2ae6a8a5ad2671b3eedb8` |

**Native macOS, 1280x800 Inspector content, no tracks.** Launched the
debug executable directly without `RUST_MIN_STACK`. Loaded the saved
comparison, selected First / G01 / Up and checked the two TSVs. The
window offered a choice, not an automatic jump. p01 (logFC 2, adjusted
p 0.01) opened Forward at local bases 14..16. Changing to p02 highlighted
the right Up row (logFC 1, adjusted p 0.05), not the identically named File
probe. The two junction edges were separate choices; edge 80 opened
Reverse at local base 221. The map's selection messages showed zero-based
half-open 13..16 and 220..221 respectively. Scrolling was needed to reach
targets. The Inspector distinguished positional overlap from splice evidence.
The main title remained clean; normal exit. All eight project, comparison
and TSV SHA-256 values matched the baseline. This was not a native check
of every target, history or cancellation timing.

| Source (one-based) | Forward | Reverse |
| --- | --- | --- |
| p01 interval 14..16 (+) | 14..16 | 285..287 |
| overlapping exon segment | 11..18 | 283..290 |
| p02 junction 80 then 21 (-) | 80, 21 | 221, 280 |

**Authentic G14 spot check, not a manual GUI run.** With the local
E-MTAB-14704 AdTAp73alpha-AdGFP material from G13, a temporary test
(`cargo test --locked --offline --lib qa_only_annotation_viewports -- --nocapture --test-threads=1`)
passed `qa_only_annotation_viewports_authentic_cluster`. For Panel1 / Up,
TSPAN6 (ENSG00000000003), below-threshold TC0X00010329.hg.1 was Matched.
The local Ensembl 116 GRCh38 FASTA matched its manifest (SHA-1
`294c432b69a88521437ffe2a9080e08d3f84902c`). An independent FASTA-index
read of X:100627000..100640100 (+) matched the temporary unannotated
window (uppercase bases, SHA-256
`7dc379a074b2742785d1977754a46d8dc04f5f329628b661ceaee2c614fef671`).
X:100627108..100639991 (-) mapped to local 109..12992; the DNA window
selected [108,12992), with unchanged state and history. This verifies
coordinate translation, not a molecular footprint or expression claim.
The other temporary case failed to locate an off-screen row before
scrolling. It is not counted among the named regressions.

**Open:** native 1920x1080 (the available desktop was 1440x870 points),
Windows and Linux, interactive negative cases, all exon/edge choices and
manual navigation on the authentic material.

## G15 Offline Acceptance

2027-01-02, macOS 27.3 (26C62), arm64, desktop defaults. Integrated
`03d80f0e875f86b1eafe9f36c7464c70e21b7d5b` (patch-equivalent to
`b085e5f3`, with the G14 compiler fix) by fast-forward. The first
`cargo test --locked --offline --lib g15_` stopped before running tests:
E0277 because the new boxed TrackView did not implement Clone or Debug.
The first private retry was stopped when free space fell to about 1.2 GiB;
this is neither a pass nor a test failure.

The compiler fix `ef6f97f5` derives Debug and copies the shared track
snapshot and colour limit, not viewport geometry, pending export receivers
or status. The export test verifies that the original still owns the
staged output. Hit targets use `scope_id()` (also fixed separately in
`2da291be`). On this G16-integrated tree, nine of eleven G15 cases
passed; the pan/redraw and staged export cases panicked on discarded
egui texture updates. `90abc09d` explicitly clears the unused texture
deltas in the three headless frames. No renderer or assertion changed.

Retested on `13e987db10f16a76bb90c2ab49cc0abe0e6cccb0` with
`cargo test --locked --offline --lib g15_`: all **11 G15 tests** passed
(seven engine/SVG, four desktop), zero ignored. The filter also matches
one G16 test containing `g15_`, hence the Rust total of **12**, not a
twelfth G15 regression. G14 without tracks: 8/8. See
[G16](#g16-offline-acceptance) for the shared export checks and commands.

```text
g15_click_selects_the_exact_probe_and_column_only_in_the_original_view
g15_clips_intervals_and_never_extends_a_junction_to_the_viewport_edge
g15_does_not_turn_partial_values_into_measured_zero_or_mix_overlapping_probes
g15_keeps_contrasts_and_signed_measurements_separate_on_both_strands
g15_local_pan_and_redraw_use_the_visible_range_without_writing_the_project
g15_omits_unconfirmed_ids_and_partial_windows_instead_of_guessing
g15_rejects_mismatched_mappings_gene_keys_genomes_and_stale_targets
g15_stopping_discards_staged_svg_and_existing_destinations_are_protected
g15_svg_exports_only_the_selected_view_with_escaped_labels_and_digests
g15_svg_refuses_changed_project_dna_and_invalid_view_settings
g15_tracks_require_explicit_columns_and_both_unchanged_sources
```

**Native review remains open** on macOS and Windows at both requested
sizes, and on Linux. No interactive 1920x1080 run, live export dialog,
real-time cancellation, focus return or saved-project UI history claim
follows from headless tests. Use the existing synthetic G13 project and
comparison to complete the remaining checks:

1. Choose two compatible columns and a matched probe. Check both anchor
   orientations, the whole interval and both junction edges. Pan until
   only one edge remains, then neither. No invented endpoint or filled
   intron. Check overlapping marks, below-threshold values, missing vs
   zero and a shared colour change against the saved rows.
2. Click a block and each circle. Check the original column and expanded
   probe row, including after scrolling. A reloaded comparison must not
   accept the old click. Try mismatched mapping bytes and changed files.
3. Export the cropped map and inspect its SVG range, lane labels, marks,
   tooltips and digests. Cancel a pending export and try an existing path;
   neither may publish or overwrite. Clear tracks, reopen, compare the
   project, undo history, dirty flag and input hashes with the baseline.

## G16 Offline Acceptance

2027-01-02, macOS 27.3 (26C62), arm64. G16 `e628922d` entered
`main` via `7c2bb60f37bf4cd04e62f52894d36c2cfa44847d`. Separate checkout,
private Cargo target/build directories, desktop defaults, one build job,
incremental and debug information off. No result from the concurrently
running main-checkout Nextest is included.

- Initial run: `ef6f97f51f7e51f8521b12c558d095b463a10ad8` (merge plus the
  G15 compile repair). G16 11/11, G14 8/8, glossary 17/17, desktop check,
  CLI/MCP build and parity matrix passed. Two G15 headless tests failed
  on dropped egui texture updates. See [G15](#g15-offline-acceptance).
- `python3 -B scripts/generate_capability_maturity.py --check` reproduced
  four stale glossary digests. The bundled catalog and the cloning, PCR
  primer design and TSS collection projections still named the pre-G16
  glossary (`bb4be5b4`). Regeneration with `--write` changed just those
  four hashes to `47073d96`; the same check passed.
- Final verification: `13e987db10f16a76bb90c2ab49cc0abe0e6cccb0` including
  the test-only delta handling and four refreshed digests. **11/11 G16**
  (eight engine, one shell, one MCP, one CLI), **11/11 G15** plus the
  G16 overlap, **8/8 G14** and **17/17 glossary**; no ignored tests.
  Test names were matched to the functions in source. Desktop check,
  binary build and parity matrix passed. The macOS linker warned about
  `__eh_frame` size, not a link failure.

```sh
cargo test --locked --offline --lib --bin gentle_cli g16_
cargo test --locked --offline --lib g15_
cargo test --locked --offline --lib g14_
cargo test --locked --offline --lib engine_shell::tests::glossary_ -- --test-threads=1
cargo check --locked --offline
cargo build --locked --offline --bin gentle_cli --bin gentle_mcp --bin gentle_examples_docs
cargo run --locked --offline --bin gentle_examples_docs -- parity-matrix-check
```

G16 cases:

```text
g16_cli_maps_local_reports_and_prints_only_the_requested_projection
g16_keeps_omissions_in_tables_without_drawing_unverified_positions
g16_local_and_genomic_coordinates_keep_junction_source_order_on_either_strand
g16_mcp_matches_shell_for_three_formats_and_preserves_saved_project
g16_operation_preserves_project_and_returns_contrasts_in_source_order
g16_rejects_ambiguous_sources_columns_and_invalid_display_parameters_at_engine_boundary
g16_rejects_unknown_unverified_or_incompatible_windows_and_stale_annotations
g16_saved_comparison_replays_without_source_reports_and_with_independent_scale
g16_shell_requires_explicit_target_columns_and_exactly_one_source
g16_svg_matches_g15_projection_for_the_same_view_and_scale
g16_tsv_keeps_true_zero_distinct_from_missing_adjusted_p
```

### Process replay

Replayed [expression-map](protocol.md#expression-map-replay-g16) on the
saved synthetic G13 project, First / G01 / Up, using the G9 comparison
and, separately, its three embedded G6 reports (Down, Up, File).
Recovered individual report bytes without reserialization and checked
each against its saved SHA-256. The comparison path uses embedded
snapshots, not the original external paths. The selected columns are
two directions of Control, **not two independent contrasts**.

Example with paths shortened:

```sh
gentle_cli --state G13.gentle.json gene-sets expression-map Forward \
  --comparison G9.json --group First --probe-audit @audit.json \
  --column Up --column Down --range 15..26 --scale-max 4 --format svg
```

For the second form, replace `--comparison G9.json` with
`--report Down 'Down individual.json' --report Up 'Up individual.json' --report File 'File individual.json'`. The audit names G3Toy, original CRLF mapping,
supplement pinned by SHA-256, one-based inclusive coordinates and the
Up / G01 cell. Sent the equivalent request to a separate `gentle_mcp`
process via stdio `op`, `InspectGeneExpressionMap`, `confirm: true`.
Compared parsed reports, not the transport envelopes. For each TSV/SVG,
compared CLI stdout byte-for-byte to the MCP field and the remaining MCP
fields to JSON. Reports retained Down, Up source order.

| Local range (inclusive) | Observed placement |
| --- | --- |
| Forward 1..300 | p01 14..16; p02 edges 80, 21 |
| Reverse 1..300 | p01 285..287; p02 edges 221, 280 |
| Forward 15..26 / Reverse 265..286 | p01 clipped, p02 second edge only (21 / 280) |
| Forward 80..80 / Reverse 221..221 | p01 outside, p02 first edge only |
| Forward 87..119 / Reverse 180..199 | Both outside; no glyph, full coordinates retained in tables |

p01 and p02 retained logFC 2 and 1 and adjusted p 0.01 and 0.05.
Checked both local and genomic coordinates, DNA, mapping, supplement,
report and contrast digests, and all 39 TSV fields against JSON.
Parsed SVG lane captions, positions, edge counts, connecting lines,
colours at limits 2 and 4 and source hashes. Independently rendered
the full forward map and cropped reverse map with librsvg.

**Negative controls, both source forms:** a changed original or pinned
supplement, wrong genome, unknown column, unverified DNA or incompatible
File mapping failed on both interfaces. ID-only p02 was unplaced and
absent from SVG. With two conflicting assignments, both rows kept their
measurements and reasons without coordinates; SVG was refused rather
than drawing an unsupported location. With both probes merely outside
the view, SVG succeeded with empty lanes.

### Additional contrasts and G15 comparison

The second synthetic project used the existing G15 test helpers
`synthetic_probe_project`, `synthetic_probe_audit` and `freeze_test_heatmap`.
Tested Target / C, Sample 0 and Sample 2 (time 0 and time 2) on
assembly.1 chr7:101..200, sequences a (+) and b (-).

- c1 (104..106, logFC +2) mapped to 4..6 and 95..97. c2 (190 then 111,
  logFC -2) mapped to 90 then 11 and 11 then 90. Crops 6..11 and 90..95
  clipped c1 and showed only the second c2 edge. At scale 2, the positive
  and negative colours were `#a7252e` and `#1b4f97` respectively.
- An alternate supplement placed c2 at 105..108, overlapping c1.
  Both views separated the four marks across the two lanes. Opposing
  values were retained, not averaged.
- Sample 1 controls: B / p2 at 102..103 had logFC 0, adjusted p 0.01
  (neutral fill). D / d at 104..105 retained logFC 0.5 but no adjusted p
  (JSON null, empty TSV field, grey crossed mark, tooltip NA).

A temporary test on the final source plus a test-only hook ran once
(`cargo test --locked --offline --lib qa_compare_g15_desktop_replay -- --nocapture --test-threads=1`,
1/1; hook removed). It loaded both projects, opened their saved comparisons,
projected the gene heatmap, checked the live probe audit, resolved the
target, called the G15 track projection and `export_expression_svg`, and
compared with G16 at identical range, columns and scale. Serialized engine
state was unchanged. All **17/17 SVGs** (nine G13, eight additional)
also matched the unmodified CLI and MCP binaries byte-for-byte for both
source forms. All 48 SVG probe tooltips matched JSON logFC and adjusted p.
This tests the interactive view's export path, **not** native GUI operation.

### Read-only result and limits

On the final SHA, 120 paired CLI/MCP calls: 58 successful pairs and 14
expected refusals on G13, plus 48 successful pairs on the second project.
SHA-256 before and after each process agreed for the projects, comparisons,
individual reports, audit requests and mapping inputs. Negative cases
used separate files.

| File | SHA-256 before and after |
| --- | --- |
| G13.gentle.json | `b19b5775585f3708fba1c8ec3616e363e69f22fbca7e98574f027229d8dc37fe` |
| G9.json | `9071733479ab6627dabea5afc3e1a7e17b58ae93eb24efce47413363c72c5388` |
| Tracks.gentle.json | `d4cfa2f280d1e6788b23e6244192d5b634f72da1fc9615c190d0e4cd3b6e190c` |
| Tracks.json | `e672d44d5c78904ec7e0f0279de4a4419bcad69e9154e2c45ec958b3247b1d53` |

No G16 output discrepancy found in these synthetic cases. No downloads,
new statistics or array reprocessing. Native G15 interaction, authentic
expression-map replay and Windows/Linux checks remain open.

## G17 Offline Acceptance

2027-01-02, macOS 27.3 (26C62), arm64, `main` at
`97529c90499d056b56f63242add5bd742630088a`, default desktop features.
Ran sequentially with `GENTLE_SKIP_REMOTE_TESTS=1` and
`CARGO_BUILD_JOBS=2`. No downloads, array refitting or new statistics.

```sh
cargo test --locked --offline --lib --bin gentle_cli g17_
cargo test --locked --offline --lib --bin gentle_cli g16_
cargo check --locked --offline
cargo build --locked --offline --bin gentle_cli --bin gentle_mcp
cargo test --locked --offline --lib engine_shell::tests::glossary_ -- --test-threads=1
cargo test --locked --offline --test parity_matrix_freshness
python3 -B scripts/generate_capability_maturity.py --check
python3 -B -m unittest -v \
  scripts.test_capability_maturity.CapabilityMaturityTests.test_generated_catalogs_are_current_and_unassessed \
  scripts.test_capability_maturity.DiscoveryCatalogTests.test_parity_projection_has_unique_rows_gaps_and_exact_unique_totals
```

**G17: 11/11**, eight engine, one shell, one MCP and one CLI.
**G16: 11/11**, the same eleven named cases as [G16](#g16-offline-acceptance)
above. Each filter ran ten library tests and one CLI test. No ignored
tests. Matched the passing names against the corresponding source
functions, not just the totals.

```text
g17_bare_span_is_not_an_exon_and_exact_child_links_restore_a_model
g17_cli_returns_a_matrix_or_only_the_requested_tsv_or_svg
g17_interval_across_gap_and_shifted_edges_do_not_count_as_junctions
g17_intervals_and_adjacent_edges_are_separate_from_saved_expression
g17_invalid_and_inconsistent_exon_chains_cannot_make_a_probe_distinguishing
g17_mcp_replays_same_matrix_as_shell_without_modifying_the_saved_project
g17_no_gene_substrings_label_fallback_or_silent_duplicate_selection
g17_reverse_anchor_and_complement_preserve_exon_order_and_edge_coordinates
g17_shell_requires_an_audit_and_refuses_cropping_or_mixed_sources
g17_tsv_and_svg_replay_frozen_sources_without_reclassifying_or_losing_ids
g17_unconfirmed_coordinates_are_unknown_and_changed_sources_are_refused
```

**Build and freshness:** desktop check and both binaries passed.
The macOS linker warned about `__eh_frame` size, not a link failure.
Glossary 17/17, Rust parity matrix 1/1, capability generator and both
Python checks passed. All four capability projections matched the G17
glossary SHA-256 `45d47826f8981b619f449c61ca08b5a29af9f0f3af16d641d90633214d7ee253`.

### Process and export comparison

Reused the saved synthetic G15/G16 `Tracks.gentle.json` and `Tracks.json`
from [the second G16 project](#additional-contrasts-and-g15-comparison).
The original mapping was `old map.tsv`, with the one-based inclusive
supplement `Lab's locations.tsv` pinned by SHA-256. Used Target / C /
Sample 0, assembly.1 chr7:101..200. Requested Sample 2 then Sample 0 at
scale 2. Unpacked all three embedded report strings without
reserializing and checked each against its stored hash.

Example (paths shortened):

```sh
gentle_cli --state models.gentle.json gene-sets probe-transcripts a \
  --comparison Tracks.json --group Target --probe-audit @audit.json \
  --column 'Sample 2' --column 'Sample 0' --scale-max 2 --format json
```

For separate reports, replaced `--comparison Tracks.json` with
`--report 'Sample 0' 'Sample 0.json' --report 'Sample 1' 'Sample 1.json' --report 'Sample 2' 'Sample 2.json'`.
Repeated with `--format tsv` and `--format svg`. For the G16 control,
used `gene-sets expression-map` with JSON and no range. Sent the
equivalent [protocol requests](protocol.md#probe-transcript-matrix-g17)
via stdio `gentle_mcp --state models.gentle.json`, tool `op`,
`confirm: true`, `InspectProbeTranscriptMatrix` or `InspectGeneExpressionMap`.

**Pass:** nine cases, each with a comparison and with three separate
reports. Each replay used a fresh CLI process and a fresh MCP process
for each of G16 JSON and G17 JSON, TSV and SVG (72 pairs, 144 launches).
For every pair the structured results agreed, including G17 `source`
against the entire G16 report (local 1..100). CLI TSV and SVG bytes
matched their MCP fields and both source forms gave identical exports.
Compared all 40 columns in 82 TSV rows with JSON. Verified
the 72 SVG cells across the nine distinct figures and checked saved
measurements and contrast hashes against the original reports.

### Geometry and controls

The original windows contained an exon but no T1, T2 or T3 model.
Temporary copies added models for gene C in the order T3, T1, T2 in
window a and their reverse-complement locations in b. Both outputs
sorted them as T1, T2, T3. Coordinates below are one-based and inclusive
in a.

| Model | Exons | c1: 4..6 | c2: edges 90, 11 |
| --- | --- | --- | --- |
| T1 | 1..11, 90..100 | full, 3 bp | exact, E1 to E2 |
| T2 | 1..11, 30..40, 90..100 | full, 3 bp | non-adjacent, E1 and E3 |
| T3 | 1..5, 80..100 | partial, 2 bp | no match |

- Forward and reverse: c1 `shared_subset`, c2 `one_of_many`. In b,
  c1 mapped to 95..97 and c2 to 11, 90. Exon ordinals and conclusions
  were identical. Junction cells had no invented overlap length.
- Changed only the c2 supplement edge 190 to 191 (local 91): one
  unpaired edge in both T1 and T2, no exact match, same annotation hash.
- Changed only T1 exon 2 start from 90 to 91: one unpaired T1 edge,
  T2 still non-adjacent. All of G16 `source` stayed identical, including
  DNA SHA-256 `59879b9ada8bc406008d9b219d780f63d172ab827957bfcd6cd50bb1d0ccce16`.
  Independently hashing the ordered annotation table and window context
  confirmed the change from
  `a5fcd91df513cb2124232e3819597ea222fb5de85953ea140b59ac262cabfdb0`
  to `bbb1f864d24779ccb60c06ff2538f4f877c2bc3cff6c47893977b1c97f37a312`.
- Added T4 with only a span 1..100: `span_without_exons`, both rows
  `unresolved` despite the exact T1 junction. T1 alone produced
  `single_model` for both rows. A feature-ID-only c1 produced three
  unknown cells, distinct from c2's evaluated T3 `no_match`.
- Sample 1 controls with one model each: B / p2 retained logFC 0
  and adjusted p 0.01; D / d retained logFC 0.5 but no adjusted p
  (JSON null, TSV blank). Neither measurement was imputed.

SHA-256 of all 25 input files matched before and after each invocation.
The saved comparison and original project have the [G16
hashes](#read-only-result-and-limits); the annotated working project was
`3af34b69c8b28c0b5a932ec850bf46f1c5df0c104133adbfb8873aa33c5125b1`.

### SVG review

Rendered all nine distinct SVGs independently with librsvg 2.63.5.
At native size the model IDs, strands, sample labels and legend were
legible without overlaps or clipping. Teal indicated complete matches,
amber partial or separated edges, grey `?` unresolved and `-` no match.
At scale 2, +2 was red and -2 blue. A measured zero was labelled `0`
on neutral fill; the incomplete measurement was grey `NA`. The figure
explicitly limits the result to geometry: it does not demonstrate
isoform expression, observed splicing or probe specificity.

**One presentation defect and retest.** The one-probe, one-model
figure read "1 probes" and "1 local transcript models". Switched to
"Probes: 1 | Local transcript models: 1" and extended the existing CLI
test. This follow-up used the same SHA plus only the renderer and CLI test
edits (Git blobs `19c394a6581efb73a0b10a4a9c24cb6f88de3687` and
`5d6033290a22f2f427434ee991d85c66546b442e`, respectively).

```sh
cargo test --locked --offline --bin gentle_cli g17_cli_returns_a_matrix_or_only_the_requested_tsv_or_svg
cargo build --locked --offline --bin gentle_cli --bin gentle_mcp
cargo check --locked --offline -q
```

With one Cargo job, the extended CLI test passed 1/1, both binaries
rebuilt and the check passed. Replayed all 72 pairs with unchanged input
hashes. CLI JSON and TSV stayed byte-identical; the SVG count line was
the only change, including in the MCP result. Re-rendered the three-model,
zero and incomplete examples. No clipping or overlap. The full regression
counts above refer to the unmodified commit, not this focused retest.

**Open:** Windows and Linux execution and authentic data. These were
synthetic process and exported-figure checks on macOS, not a native
Inspector session or a biological validation.

## G18 Offline Acceptance

**Pending (Main thread).** Record the SHA, platform, desktop build and all
twelve named `g18_` tests (`cargo test --locked --offline --lib g18_`).
Recheck G15, G16 and G17 including CLI/MCP, glossary, parity and capability
catalog freshness. No new statistical analysis or downloads.

1. Use the [G17](#g17-offline-acceptance) three-model locus. In the
   [inspector](gui/gene-set-inspector-and-collection-operations.md) compare
   from a matched heatmap probe, first with no track boxes checked, then
   Sample 0 and Sample 2. Open the same matrix on a zoomed expression map.
   At 680x460 and 1280x800 check frozen headings, scrolling, tooltips,
   individual IDs and details. Confirm that only c2 survives the one-of-many
   filter, with T2 still visible as non-adjacent. No unresolved competitor
   or single-model case may pass that filter.
2. Visit c1 at local 4..6 and the two c2 edges (90 and 11) separately.
   Preserve the map colour limit. Select c2 in Sample 2 to return to that
   exact expanded measurement. Check missing, incomplete and zero cells.
3. While filtered, compare complete JSON, TSV and SVG to G17 for identical
   columns, DNA, files and scale. Confirm no overwrite. Repeat with changed
   mapping files, edited features, a different comparison, a project switch,
   and **Stop waiting**. No late jump or staged file may be published after
   cancellation. Verify project and input bytes around read-only actions.
   Record native platform and authentic-data gaps separately.

## G19 Offline Acceptance

Pending on one recorded SHA and platform. Main thread: run the `g19_`
library and `gentle_cli` filters with `--locked --offline`. Require 11 named
passes (8 engine, 1 shell, 1 MCP, 1 CLI). Recheck G17, J1, the glossary,
capability projections and interface parity. No new aligner or download.

1. Compare [CLI and MCP](protocol.md#probe-junction-evidence-g19) in JSON,
   TSV and SVG on the same saved comparison, then repeat with explicit
   reports. Check the complete embedded matrix against G17 JSON and the
   evidence keyed by full ID against the saved J1 assessment. Confirm
   unchanged project and input hashes. Record authentic-data and native
   Windows gaps separately.
2. On the synthetic five-base skip, check both window strands, both edge
   orders and repeated probes. Two probes and two columns still refer to
   **one** J1 partition. Distinguish the one-base shift, interval and
   out-of-window probe. Check model labels, signed logFC, 8 count fields,
   blank/NA versus zero and XML escaping.
3. Reject an edited assessment or sibling artifact, a changed FASTA base
   inside **or outside** the window, the wrong assembly and duplicate
   contig IDs. Missing gene context must not produce an exact match.
   Do not interpret matching geometry as expression of an isoform.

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
