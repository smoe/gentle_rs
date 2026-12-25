# Human UniProt feature windows on GRCh38

These are real, public reference records, not patient data or a synthetic
project. The fixture asks whether GENtle can find each annotated stretch of
protein and its two flanks in the corresponding spliced genomic sequence.
It does not estimate translation speed, expression or functional effects.

## Frozen sources

UniProtKB/Swiss-Prot 2026_04, human (TaxID 9606), retrieved 2026-12-25.
The links below are the original retrieval URLs, not immutable version URLs.
The four complete text files in [data](data) are unmodified, including LF
and the final terminator. Copyright UniProt Consortium, distributed under
[CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The JSON files
are GENtle fixture projections, not original provider records.

| Gene | Accession (entry / sequence version) | Product used | MANE transcript | Protein | aa | REGION | DOMAIN |
|---|---|---|---|---|---:|---:|---|
| TP53 | [P04637](https://rest.uniprot.org/uniprotkb/P04637.txt) (316 / 4) | P04637-1 | ENST00000269305.9 | ENSP00000269305.4 | 393 | 20 | none |
| TP73 | [O15350](https://rest.uniprot.org/uniprotkb/O15350.txt) (256 / 1) | O15350-1 | ENST00000378295.9 | ENSP00000367545.4 | 636 | 6 | SAM 485..551 |
| E2F1 | [Q01094](https://rest.uniprot.org/uniprotkb/Q01094.txt) (259 / 1) | Q01094 | ENST00000343380.6 | ENSP00000345571.5 | 437 | 10 | none |
| PATZ1 | [Q9HBE1](https://rest.uniprot.org/uniprotkb/Q9HBE1.txt) (212 / 1) | Q9HBE1-1 | ENST00000266269.10 | ENSP00000266269.5 | 687 | 3 | BTB 41..130 |

E2F1 has no alternative-products block in this snapshot. Use its primary
accession, not a guessed isoform suffix. A missing DOMAIN row means no
such feature-table key, not absence of biological domains. The BTB row
has an explicit evidence qualifier; the SAM row does not. No record here
has a TRANSMEM or TOPO_DOM feature. This is not a membrane-protein replay.

The local GENtle cache supplied Ensembl release 116 GRCh38
[soft-masked genomic FASTA](https://ftp.ensembl.org/pub/release-116/vertebrates/fasta/homo_sapiens/dna/Homo_sapiens.GRCh38.dna_sm.toplevel.fa.gz)
and [GTF](https://ftp.ensembl.org/pub/release-116/vertebrates/gtf/homo_sapiens/Homo_sapiens.GRCh38.116.gtf.gz).
Both decompressed files matched the manifest SHA-1 values pinned in
[extract.py](extract.py). The gene IDs agree **only at stable-ID level**:
[expected.json](data/expected.json) retains both gene versions. No exon
versions or genomic positions were inferred from a gene symbol.

| Gene | UniProt gene xref / Ensembl 116 version | Contig, strand | Split codons | Example residue: genomic positions in translation order |
|---|---|---|---:|---|
| TP53 | ENSG00000141510.20 / .21 | 17, - | 5 | 25: 7676522, 7676521, 7676403 |
| TP73 | ENSG00000078900.17 / .18 | 1, + | 7 | 495: 3731064, 3731065, 3731463 |
| E2F1 | ENSG00000101412.14 / .15 | 20, - | 4 | 118: 33680326, 33679974, 33679973 |
| PATZ1 | ENSG00000100105.19 / .20 | 22, - | 3 | 549: 31328787, 31327309, 31327308 |

## What was actually compared

During extraction the versioned MANE transcript **and** protein agreed for
all four entries. Concatenating the annotated GTF CDS and stop-codon blocks
in strand order, using the repository's standard genetic code, reproduced
every displayed peptide exactly followed by one stop. This is a source-data
comparison, not a GENtle runtime or GUI acceptance receipt.

- [request.json](data/request.json) supplies one reference-forward, uppercase
  interval per transcript, including introns, complete exon coordinates
  and CDS endpoints. Protein length is derived from the CDS. The peptide
  is **not** supplied as an ORF input. Selection uses 1-based indices in
  the entire UniProt feature table. All 41 supported rows are included.
- [expected.json](data/expected.json) instead uses the individual CDS and
  stop rows. Each positions digest is SHA-256 over comma-separated ASCII
  decimal 1-based positions, including the stop, without a trailing newline.
  The peptide digest excludes the stop. Each feature tuple holds the
  original row number, key and literal interval.
- Expect five residues on either side, clipped at the protein ends, with
  shared positions marked. No codon-usage data are supplied: eligible
  positions must be missing, not zero-count or scored. The start is
  excluded. The negative cases are synthetic, in memory only: omit the
  entries, swap the TP53 and TP73 tracks, or mark a second PATZ1 product
  as displayed and bind the changed hash. The intact E2F1 control must
  remain interpretable in the mixed case.

## Reproduce offline

From the repository root, no cache or network is needed for the
[engine tests](../../../src/engine/analysis/genomic_codon_profile_reference_tests.rs).
They import the files into a temporary project, save and reopen it, and
exercise the shared operation. Only setup modifies the temporary project.
The broader filter includes the existing synthetic membrane cases.

```bash
cargo test --locked --offline --no-default-features --lib genomic_codon_profile
python3 -m unittest scripts.test_tutorial_checkouts.TutorialCheckoutTests.test_uniprot_feature_window_records_survive_lf_crlf_checkouts
```

For manual inspection, use an **empty temporary project** and the
[shared shell](../../../docs/cli/protein-evidence.md#genomic-codon-profiles)
from the repository root. With `gentle_cli` on PATH and `jq`:

```bash
panel=test_files/fixtures/uniprot_feature_windows/data
work=$(mktemp -d)
for id in P04637 O15350 Q01094 Q9HBE1; do
  gentle_cli --state "$work/panel.gentle.json" shell "uniprot import-swissprot $panel/$id.txt"
done
jq '{BuildGenomicCodonProfile:{request:.}}' "$panel/request.json" > "$work/profile.json"
gentle_cli --state "$work/panel.gentle.json" shell "op @\"$work/profile.json\"" > "$work/result.json"
jq '.result.genomic_codon_profile.feature_profiles[] |
    {accession, status, rows: (.features | length)}' "$work/result.json"
```

To re-extract from the original sources instead, use Python 3.11+ and the
already prepared directory containing `sequence.fa`, its matching
`sequence.fa.fai` and `annotation.gtf`. The output directory must not exist:

```bash
python3 test_files/fixtures/uniprot_feature_windows/extract.py \
  assets/data/genomes/human_grch38_ensembl_116 /tmp/new-uniprot-panel
```

By default this uses the frozen text files. Alternatively supply
`--records DIR` with the four exact accession-named downloads above.
The extractor refuses changed records rather than silently updating the
panel. No downloads, aligners or GENtle executable are involved in extraction.
