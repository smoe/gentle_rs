# Protein Domain And Flank Codon Profiles

Status: read-only [feature-window pilot](cli/protein-evidence.md#compare-a-saved-uniprot-feature-with-its-flanks)
in `BuildGenomicCodonProfile`, not a release gate. The
[saved-project regressions](../src/engine/analysis/genomic_codon_profile_tests.rs)
and [offline replays](#gentle-execution-2026-12-28) passed on macOS.
The synthetic versioned example covers a domain,
two helices and a reverse-strand topology feature.

The [frozen human panels](../test_files/fixtures/uniprot_feature_windows/README.md)
cover TP53, TP73, E2F1 and PATZ1 plus a separate EGFR membrane case.
Source extraction matched all five displayed peptides to the versioned
Ensembl 116 MANE translations, despite different gene versions. No usage
profile is supplied; missing evidence must remain distinct from zero.
The [reference regressions](../src/engine/analysis/genomic_codon_profile_reference_tests.rs)
cover both panels. Feature-specific GUI tracks remain open.

## First: Bind Features To The Native CDS

1. **Start from a saved, reviewed UniProtKB entry.** Reuse the raw record and
   feature table from [Protein Evidence](cli/protein-evidence.md). Keep the
   accession, isoform, sequence version or digest, source snapshot and feature
   evidence. Use actual residue ranges for `DOMAIN`, `REGION`, `TRANSMEM` and
   `TOPO_DOM`; retain uncertainty and distinguish signals and intramembrane
   features from membrane-spanning helices. A Pfam cross-reference identifies a
   family but may not locate its hits. Do not equate a UniProt `DOMAIN` with a
   Pfam match. If exact Pfam spans are needed later, allow a separate, explicit
   [InterPro/Pfam lookup](https://pfam-docs.readthedocs.io/en/latest/api.html)
   for that protein. Cache the source response and release; keep multiple hits
   and separate fragments distinct. No bulk mirror or implicit lookup.
2. **Join the existing projection and codon records.** Reuse GENtle's UniProt
   feature-to-genome projection and
   [`BuildGenomicCodonProfile`](cli/protein-evidence.md#genomic-codon-profiles).
   Require an explicit, versioned transcript and CDS whose translated peptide
   exactly matches the annotated isoform for the pilot. Keep each residue's
   triplet and three 1-based genomic positions in translation order, with the
   assembly, contig and strand. This preserves splice-junction and reverse-strand
   codons without treating introns as coding bases. Report ambiguous isoforms,
   peptide mismatches and uncertain boundaries separately; do not score them as
   if verified.

## Then: Compare Feature Cores And Flanks

For a selected feature, report its core and each flank separately, in protein
N-to-C order. Use declared flank widths in residues, show the actual covered
length after clipping at the protein ends, and stop transmembrane flanks before
the next helix. Report overlapping or shared windows so that the same codons
are not treated as independent observations. Count only eligible internal
codons, and distinguish missing usage evidence from observed zeros.

Use the same pinned native-species codon-count reference for all panels. Show
two log-frequency views side by side: frequency within the encoded amino acid,
centered on that amino acid's expected log frequency; and frequency relative to
the mean over all sense codons, without amino-acid conditioning. The second
view includes differences in amino-acid composition; the first asks about
synonymous choice. Show cumulative sums and per-window mean scores (the slopes),
with eligible and scored codon counts. Do not silently substitute pseudocounts
for zero or missing counts. Keep GC3 and amino-acid composition visible, and do
not read short windows as evidence of a stable trend.

**First acceptance:** One saved, versioned example with a domain and a membrane
feature, plus synthetic regressions for a reverse-strand junction codon,
isoform mismatch, unresolved bounds and clipped/shared flanks. One portable,
read-only engine report should feed all adapters; the GUI can later align the
feature, codon and score tracks without recalculating them.

## Roadmap Item 9: Acceptance Plan

**Question:** Can we reopen a project and trace each selected protein
interval and both flanks back to the right genomic bases, even at splice
junctions? Verify the existing [operation](protocol.md#uniprot-feature-windows),
not a new analysis. The [EGFR source comparison](#egfr-source-comparison-2026-12-26)
is recorded separately from the [GENtle replay](#gentle-execution-2026-12-28).

### 1. Establish the baseline

Claude reviewed the proposal against `main` at `73f838b5`, before the
EGFR fixture. Keep the four human cases from `22651074` intact. The Main
thread owns builds, tests and acceptance. Use the
[offline replay instructions](../test_files/fixtures/uniprot_feature_windows/README.md#reproduce-offline)
on one recorded SHA. Require named passes for all eleven synthetic,
two four-protein and three EGFR tests. Run without `-q` or retain equivalent
per-test evidence. Missing, filtered-out or ignored required cases leave
acceptance open, regardless of exit code. Run the checkout guard separately.

Expect TP53/TP73/E2F1/PATZ1 to yield 20/7/10/4 mapped rows respectively,
with exact full peptides, all genomic triplets in translation order and
correctly clipped/shared flanks. Keep missing records, ambiguous isoforms and
conflicting peptides distinct. No human usage profile is supplied: no
scores or observed zero counts may be inferred.

### 2. Close the synthetic gaps first

The [synthetic controls](../src/engine/analysis/genomic_codon_profile_tests.rs)
need no provider record. Select only the first helix unless
otherwise noted. An unselected helix can constrain a flank, but cannot
contribute to `shared`.

| Neighbor in the saved feature table | Required result for the selected helix |
|---|---|
| Helices at 2 and 4, flank width 3 | C-flank contains only residue 3, not shared; selecting both makes 3 shared |
| Uncertain second helix, nonzero flanks | `unresolved_neighbor`, no windows |
| Same uncertainty, zero flanks | Exact first core maps with two empty flanks; the uncertain row itself is not made exact |
| Overlapping helices, nonzero flanks | `overlapping_helices`, no windows |
| Directly adjacent helices, both selected | Both map, with empty facing flanks |

For these variants pin the actual synthetic bytes. Separately change a
non-sequence field of a saved record, reopen it with the original request
and require a record SHA-256 refusal, not an empty or successful report.
Keep the existing wrong-request-digest test as the opposite direction.

### 3. Freeze a separate membrane case

The [frozen human EGFR record](../test_files/fixtures/uniprot_feature_windows/data/P00533.txt)
is [UniProt P00533](https://rest.uniprot.org/uniprotkb/P00533.txt),
entry 302, sequence 2, displayed product `P00533-1`. Its MANE accession
pair `ENST00000275493.7` / `ENSP00000275493.2` also occurs in the local
GRCh38 Ensembl 116 annotation. Retain the distinct gene references
`ENSG00000146648.22` (UniProt) and `.23` (GTF). This metadata check does
not establish peptide identity.

The [extractor](../test_files/fixtures/uniprot_feature_windows/extract.py)
selects EGFR with `--panel egfr`, including an explicit control row. Compare
the regenerated four-case files byte for byte with the originals. The
separate `egfr_request.json` and `egfr_expected.json` accompany `P00533.txt`.
Stop on source drift, ambiguous mapping
or any discrepancy between translated CDS plus stop and the displayed
1,210 residues plus stop. Do not fetch anything during testing.

The [LF/CRLF guard](../scripts/test_tutorial_checkouts.py) requires both
requests and their exact, disjoint accession sets. The union must
match all five text files. Check each raw digest under both checkout
modes and the unprotected negative control. Never derive the expected
file inventory solely from the requests being checked.

### 4. Check the saved EGFR report

Use **precursor numbering**, 1-based inclusive, not mature-chain numbering.
Select by index in the **entire** frozen feature table. Verify row identities,
notes and evidence qualifiers against the raw source before freezing the
expectations. Require **seven distinct returned rows**, not just six mapped
ones. The [reference test helper](../src/engine/analysis/genomic_codon_profile_reference_tests.rs)
must assert the explicit SIGNAL control separately, without relaxing the
mapped-only requirement for the original panel. With five-residue flanks:

| FT row | Source feature | Source note or control | Expected N / C flanks | First and last core residue, chr7 triplet starts |
|---:|---|---|---|---|
| 1 | SIGNAL 1..24 | Negative control: `unsupported_feature`, never a helix | No windows | Not projected |
| 3 | TOPO_DOM 25..645 | Extracellular | 20..24 / 646..650 | L 55019350, S 55172996 |
| 4 | TRANSMEM 646..668 | Helical (23 residues) | 641..645 / 669..673 | I 55172999, M 55173065 |
| 5 | TOPO_DOM 669..1210 | Cytoplasmic | 664..668 / empty | R 55173068, A 55205612 |
| 8 | DOMAIN 712..979 | Protein kinase (268 residues) | 707..711 / 980..984 | F 55173993, L 55200402 |
| 9 | REGION 688..704 | Important for dimerization, phosphorylation and activation | 683..687 / 705..709 | L 55173921, L 55173969 |
| 10 | REGION 1097..1137 | Disordered | 1092..1096 / 1138..1142 | V 55205273, E 55205393 |

Residues 20..24 belong to the flank of row 3, not to an extracellular
topology assignment or a window of row 1. Mature-chain residue 688 is
precursor residue 712, not the start of row 9.

Expect 18 windows, exactly one empty. Check every occurrence of each
residue against fixed inclusive `shared` ranges, not another visit counter:
641..650, 664..673, 683..984 and 1092..1142. Residues 20..24 must be
unshared. Repeat without both TOPO_DOM rows: only 707..709 are shared.
The single plus-strand helix and its flanks lie within one exon; they
cannot establish neighbor handling or reverse-strand junction behavior.

### 5. Separate peptide identity from positional accuracy

Extraction reproduced both review digests from the pinned sources with
the same encodings as the four-case panel. GENtle must independently
reproduce the table anchors and these targets:

- Peptide without stop: `dbb4583267ad40a7dfd854ee3c44ce4be38e137d0570e3eb76cf1854a74e7246`.
- All genomic positions including stop: `81e3696fe13818e8d3b79cae7fcaf9558f6dcc83ea7c0a795ba1475ac9396d1d`.

Concatenate GTF CDS and stop blocks instead of following the engine's
exon projection. This is a separate calculation on the **same annotation**,
not independent validation of Ensembl. The inline sequence hash does not
bind exon coordinates. In a copy of the request only, move the first
exon end from 55019365 to 55019364 and the next start from 55142286 to
55142285. Require unchanged coding DNA and peptide, but a different first
base position for codon 30 and a different position digest. The regression
must catch this; do not require a new runtime refusal for a valid inline
model. Never regenerate the expected positions from the altered request.

### 6. Record the verdict

#### EGFR source comparison (2026-12-26)

**Source data only**, `91684dc223459543ecc025e470110e0968632b2a`,
macOS 27.3 arm64, Python 3.15.2 and jq. No GENtle execution. The separate
[EGFR request](../test_files/fixtures/uniprot_feature_windows/data/egfr_request.json)
and [expected values](../test_files/fixtures/uniprot_feature_windows/data/egfr_expected.json)
were compared with the frozen Swiss-Prot text and local Ensembl 116 files,
without running the fixture extractor. The original four-protein panel was
not part of this comparison; the [extractor replay](#extractor-replay-for-both-panels-2026-12-26)
below covers it.

**Selection.** All seven index/key/interval triples above match the
314-row feature table. SIGNAL is an annotated signal peptide with
ECO:0000269 evidence. The negative control concerns its treatment by
GENtle, not its existence. Rows 3, 4 and 5 carry ECO:0000255. Row 8 cites
PRU00159, row 9 has no evidence qualifier and row 10 cites MobiDB-lite.

**Windows.** All 12 core endpoint triplets agree with the table. The six
supported intervals yield 18 windows, 17 nonempty. Pairwise intersections
of the expanded intervals reproduce the four shared ranges above (373
distinct residues); omitting rows 3 and 5 leaves only 707..709.

**Protein.** Translating the 28 GTF CDS blocks and separate stop from the
FASTA with code 1 reproduces all 1,210 Swiss-Prot residues followed by
exactly one stop (TGA at 55205615..55205617). The peptide SHA-256 matches
section 5.

**Positions.** The inline chr7:55019017..55211628 sequence matches all
192,612 uppercased FASTA bases. The 28 saved exons match the GTF. Comparing
the spliced request against the concatenated GTF CDS and stop blocks gave
**0 differences in 3,633 positions**, including 16 split codons. Both
projections yield the section 5 position digest.

**Shifted junction.** Only coding base 88 changes address: codon 30 goes
from (55019365, 55142286, 55142287) to (55142285, 55142286, 55142287).
Both encode Val (GTT). All coding bases including the stop remain
identical, but the position SHA-256 becomes
`80701cd8b7e8c3a8e586e8d022d7aa91a8f7bb211b42a5945e39ca62fcb3cd96`.

The local FASTA and GTF SHA-1 values matched the [source pins](../test_files/fixtures/uniprot_feature_windows/extract.py).
The following SHA-256 values bind the three fixture files in order:

```text
b720252ce46a4c89b16b2038f7ccbf20c14654dc9711b94f756bcfcb8c7b27b9  P00533.txt
bf52711cb715454b53c095d5b92285fa0cf3fc96aa61832336913b4db2fc3051  egfr_request.json
60133b5e9dd92f01014a86c710a234b33e4a53dd23f295ff59beffd8963f72a8  egfr_expected.json
```

For the [source-side reconstruction](../test_files/fixtures/uniprot_feature_windows/README.md#reproduce-offline),
use the local FASTA index and the exact GTF transcript ID on chr7 (+).
To reproduce just the original and shifted position hashes **without a genome
cache**, run from the repository root. This shortcut is specific to EGFR:
the three stop bases immediately follow the last coding base in the same exon.
The offset changes only the in-memory projection, not the saved request.

```bash
data=test_files/fixtures/uniprot_feature_windows/data
for offset in 0 1; do
  jq -jr --argjson offset "$offset" '
    .loci[0].reference.transcripts[0] |
    .orfs[0].geometry as $g |
    .exons[0].end_1based -= $offset |
    .exons[1].start_1based -= $offset |
    [.exons[] | range(.start_1based; .end_1based + 1) |
      select(. >= $g.start_1based and . <= ($g.end_1based + 3))] |
    join(",")
  ' "$data/egfr_request.json" | shasum -a 256
done
```

#### Extractor replay for both panels (2026-12-26)

**Source data only**, `78286e3725d5f3fb44fe4930385339daaf652484`,
macOS 27.3 arm64, Python 3.15.2. No GENtle execution. Claude ran the
[re-extraction commands](../test_files/fixtures/uniprot_feature_windows/README.md#reproduce-offline)
for both panels into a new scratch directory, from the frozen UniProt text
and the local Ensembl 116 files. The extractor checked the SHA-1 pins of
the FASTA and GTF and the SHA-256 pins of all five records.

All **four generated JSON files were byte-identical** (`cmp`) to the frozen
ones. The four-case pair is also unchanged since `22651074`, so adding EGFR
did not alter it, as section 3 requires. The five UniProt records are copied
from the frozen directory, not downloaded again; their match confirms only
the pinned bytes. SHA-256 of the four-case pair; the EGFR values are above:

```text
662b9ac6b2a493b12a8cceee1036326dd62e68e9e49470e7bb7fb11acfeac99f  request.json
7e45acdfc1fdae1aa171b4bf23bae0a84b92f2e41ddca4950622da4dec16e736  expected.json
```

This shows that the fixtures can be regenerated from the pinned sources. It
does not validate the Ensembl annotation or GENtle's own projection.

#### GENtle execution (2026-12-28)

**Passed offline** on macOS 27.3 (26C62), arm64, at
`8b110a40df55ab82eae49cf026ac31c90905b0c4`, the merge of `a340a9fa`.
The tests and CLI used a clean detached checkout, its committed lockfile
and private build directories. `gentle_cli --version` reported that same
full revision (0.1.0-internal.14, build 1798427156597). The inputs were
the frozen human Swiss-Prot 2026_04 records and Ensembl 116 GRCh38 MANE
fixtures, not new downloads. **Native Windows was not run.**

From that checkout's root, using the [README function](../test_files/fixtures/uniprot_feature_windows/README.md#reproduce-offline)
unchanged, with a different temporary directory for each call:

```bash
export CARGO_NET_OFFLINE=true GENTLE_SKIP_REMOTE_TESTS=1
export CARGO_TARGET_DIR="$PWD/target" CARGO_BUILD_BUILD_DIR="$PWD/target"
cargo test --locked --offline --no-default-features --lib genomic_codon_profile_
python3 -m unittest -v scripts.test_tutorial_checkouts.TutorialCheckoutTests.test_uniprot_feature_window_records_survive_lf_crlf_checkouts
cargo build --locked --offline --no-default-features --bin gentle_cli
export PATH="$PWD/target/debug:$PATH"
gentle_cli --version
# Define replay_panel as in the fixture README.
replay_panel request.json expected.json P04637 O15350 Q01094 Q9HBE1
replay_panel egfr_request.json egfr_expected.json P00533
```

The CLI build and the subsequent `cargo check --locked --offline --no-default-features --lib -q`
both exited 0. The compiler reported unused code; the macOS linker warned
about the size of `__eh_frame` in the test and CLI builds.

**Regressions.** Each required name occurred exactly once: 11/11 synthetic,
2/2 four-protein and 3/3 EGFR, 0 failed, 0 ignored. The 4,048 filtered
tests included none of the required cases.

| Group | Rust test | Result |
|---|---|---|
| Synthetic | `genomic_codon_profile_projects_both_strands_through_op_without_mutation` | ok |
| Synthetic | `genomic_codon_profile_saved_features_preserve_positions_counts_and_scores_through_op` | ok |
| Synthetic | `genomic_codon_profile_feature_flanks_stop_at_neighbor_and_flag_shared_residues` | ok |
| Synthetic | `genomic_codon_profile_unselected_helix_clips_without_sharing` | ok |
| Synthetic | `genomic_codon_profile_uncertain_neighbor_only_blocks_flanked_comparison` | ok |
| Synthetic | `genomic_codon_profile_overlapping_and_adjacent_helices_are_distinct` | ok |
| Synthetic | `genomic_codon_profile_changed_saved_qualifier_invalidates_old_request` | ok |
| Synthetic | `genomic_codon_profile_feature_binding_refuses_ambiguous_mismatched_or_stale_evidence` | ok |
| Synthetic | `genomic_codon_profile_features_are_opt_in_and_indices_are_checked` | ok |
| Synthetic | `genomic_codon_profile_rejects_stale_sources_and_invalid_columns` | ok |
| Synthetic | `genomic_codon_profile_uses_pinned_ensembl_bytes_not_the_cached_summary` | ok |
| Four proteins | `genomic_codon_profile_reference_saved_human_windows_match_cds_blocks` | ok |
| Four proteins | `genomic_codon_profile_reference_missing_ambiguous_and_conflicting_evidence` | ok |
| EGFR | `genomic_codon_profile_egfr_saved_precursor_maps_domain_helix_and_topology` | ok |
| EGFR | `genomic_codon_profile_egfr_without_topology_only_shares_kinase_and_region_flanks` | ok |
| EGFR | `genomic_codon_profile_egfr_junction_shift_changes_positions_not_peptide` | ok |

Both tightened checks in `a340a9fa` ran. In the mixed-evidence case the
sorted accessions equalled `O15350, P04637, Q01094, Q9HBE1` exactly, with
no missing or duplicate entry. In the shifted EGFR copy, the first base of
codon 30 moved from 55019365 to 55142285 without changing the triplets or
peptide. The positions matched the **exact** shifted SHA-256
`80701cd8b7e8c3a8e586e8d022d7aa91a8f7bb211b42a5945e39ca62fcb3cd96`,
not just a value different from the original.

**Checkout: 1/1 passed.** The five pinned records and four JSON files
survived LF and CRLF checkout. The unprotected CRLF control detected drift.

**Saved-project replays: 2/2 passed.** Each call started empty. All five
peptides matched exactly, as did the selected feature indices, keys and
intervals. For each CLI report, hashing the ordered genomic positions of
every codon including the stop (README encoding) reproduced the frozen
digest for each protein.

| Gene | Accession | Returned | Mapped | Windows | Eligible / missing |
|---|---|---:|---:|---:|---:|
| TP53 | P04637 | 20 | 20 | 60 | 1834 / 1834 |
| TP73 | O15350 | 7 | 7 | 21 | 494 / 494 |
| E2F1 | Q01094 | 10 | 10 | 30 | 755 / 755 |
| PATZ1 | Q9HBE1 | 4 | 4 | 12 | 234 / 234 |
| EGFR | P00533 | 7 | 6 | 18 | 1567 / 1567 |

EGFR row 1 (SIGNAL 1..24) remained `unsupported_feature` with no windows.
Of the 18 mapped windows exactly one was empty: the C-flank at residue 1210.
The counts above sum window occurrences, not distinct codons. All five loci
reported `reference_unavailable`; each eligible point was `missing_reference`
and starts were excluded. No observed zero counts, scores, cumulative scores
or window means were reported.

**Receipts.** The post-import project SHA-256 was identical before and
after each query (`cmp`); this does not assert an empty journal. Both raw
JSON reports, projects, hash files and logs were retained locally. These
digests identify this run, not future temporary projects.

| Panel | File | SHA-256 |
|---|---|---|
| Four proteins | Project before and after | `adf310969a3116ac6b598b8bcae94ad69c111a32f1f27179266c7f7b36d83863` |
| Four proteins | `result.json` | `6fc5817c1146313ccc1385b2cb4b1769587b9fc929295d1c6c4746cc98c45763` |
| EGFR | Project before and after | `6d4c2802cf36c70a9799d762243fe1aedf59f8b3e588ec870845d0ed89bf9f46` |
| EGFR | `result.json` | `8452fe325be31b45f7c7e705798a47ad51e13f15257d843a558429868ae0d4d2` |

This closes the read-only projection pilot only. Human frequency comparisons
still require a separately agreed, pinned count reference.

### Read-only follow-up review for Claude

Review roadmap item 9 against the supplied local `main` checkout. Treat
the revised plan as review input, not as implemented behavior. State the
review SHA if verifiable and identify missing or unverified inputs.
Compare the protocol above with
`src/engine/analysis/genomic_codon_profile{,_features,_tests,_reference_tests}.rs`,
`crates/gentle-engine/src/uniprot.rs`, the fixture extractor and the checkout
guard. Could dropping SIGNAL, ignoring an unselected neighbor, shifting
the first junction, or skipping a required case still give a false pass?
Check which targets have actually been confirmed from frozen sources.
Distinguish source-level findings from pending execution. Return prioritized
findings with file and line evidence, then a revised minimal plan. No
edits, builds, tests, network requests or contact with other agents.

## Later: Topology And Family-Level Questions

- **Transmembrane pilot.** Ask whether codon profiles differ between annotated
  helices, their cytosolic and non-cytosolic flanks, and loops within versus
  between candidate helix pairs. Keep compartment, loop length and the
  Lys/Arg flank asymmetry described by
  [von Heijne](https://pmc.ncbi.nlm.nih.gov/articles/PMC1167256/) as separate
  observations. An adjacent pair with a short non-cytosolic loop in an annotated
  ER topology is a candidate for comparison, not evidence that the two helices
  inserted together. Keep unknown topology out of sided comparisons. See
  [Smalinskaite et al.](https://pubmed.ncbi.nlm.nih.gov/42341748/).
- **Sherlocc-style family comparison.** Once single-protein projection is
  reliable, ask whether low-frequency codon clusters recur at comparable domain
  positions. Follow [Sherlocc](https://doi.org/10.1093/bioinformatics/bts149)
  in separating protein positions from alignment columns, not in adopting a
  fixed rarity cutoff. Use explicitly selected, release-pinned seed alignments
  or curated homologs, verifying amino acid and CDS mappings for every member.
  A Pfam span alone does not supply match columns. Report eligible support and
  gaps by column, account for related members and overlapping windows, and use
  amino-acid-matched null comparisons before calling a pattern conserved.

[Engel et al. (2021)](https://www.mdpi.com/2073-4409/10/5/1128) found that
synonymous variants of a model potassium channel could differ in cellular
localization, with effects depending on the channel and expression context,
including cell state. This motivates recording experimental localization and
its conditions as evidence separate from annotated topology and codon counts.
The study did not directly measure local elongation rates or paired insertion;
neither codon score should be presented as a prediction of either mechanism or
of protein sorting.
