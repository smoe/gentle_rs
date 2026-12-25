# Protein Domain And Flank Codon Profiles

Status: read-only [feature-window pilot](cli/protein-evidence.md#compare-a-saved-uniprot-feature-with-its-flanks)
in `BuildGenomicCodonProfile`, not a release gate. Run the new
[saved-project regressions](../src/engine/analysis/genomic_codon_profile_tests.rs)
before accepting the pilot. The synthetic versioned example covers a domain,
two helices and a reverse-strand topology feature.

The [frozen human panel](../test_files/fixtures/uniprot_feature_windows/README.md)
adds TP53, TP73, E2F1 and PATZ1. Source extraction matched all four displayed
peptides to the versioned Ensembl 116 MANE translations, despite different
gene versions. The [saved-project replay](../src/engine/analysis/genomic_codon_profile_reference_tests.rs)
for 39 regions and two domains is pending execution. No usage profile is
supplied; missing evidence must remain distinct from zero. The first
acceptance below still needs an authentic membrane example. Feature-specific
GUI tracks are also open.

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
