# Protein Domain And Flank Codon Profiles

Status: read-only [feature-window pilot](cli/protein-evidence.md#compare-a-saved-uniprot-feature-with-its-flanks)
in `BuildGenomicCodonProfile`, not a release gate. Run the new
[saved-project regressions](../src/engine/analysis/genomic_codon_profile_tests.rs)
before accepting the pilot. The synthetic versioned example covers a domain,
two helices and a reverse-strand topology feature.

The [frozen human panels](../test_files/fixtures/uniprot_feature_windows/README.md)
cover TP53, TP73, E2F1 and PATZ1 plus a separate EGFR membrane case.
Source extraction matched all five displayed peptides to the versioned
Ensembl 116 MANE translations, despite different gene versions. No usage
profile is supplied; missing evidence must remain distinct from zero.
The [saved-project regressions](../src/engine/analysis/genomic_codon_profile_reference_tests.rs)
are prepared, not accepted. Feature-specific GUI tracks remain open.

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
is recorded separately from the pending GENtle replay.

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
not part of this comparison.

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

#### GENtle execution (pending, Main thread)

In the [engine source](../src/engine/analysis/genomic_codon_profile_features.rs),
`windows` rejects SIGNAL as unsupported and `compare` retains that row
with empty windows on an exact peptide match. This reading does **not**
establish the saved-project result. The replay, regression suites and
native Windows checks were not run in this review.

Record SHA, platform, exact commands, matched test counts and failures
separately for synthetic controls, four human cases, EGFR and checkout
portability. Require a saved-project replay through the shared operation,
unchanged project content and explicit rejection of stale source bytes.
Hash the saved project immediately before and after the CLI query, after
import. Report native Windows as unrun unless actually exercised.
Do not equate an unchanged project with an empty operation journal.
Fix only reproduced deviations. No new scores, GUI tracks, recoding,
family comparison or inference about membrane insertion. Real human
frequency comparisons require a separately agreed, pinned count reference.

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
