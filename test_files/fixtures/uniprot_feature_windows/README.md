# Human UniProt feature windows on GRCh38

These are real, public reference records, not patient data or a synthetic
project. The fixture asks whether GENtle can find each annotated stretch of
protein and its two flanks in the corresponding spliced genomic sequence.
It does not estimate translation speed, expression or functional effects.

## Frozen sources

UniProtKB/Swiss-Prot 2026_04, human (TaxID 9606), retrieved 2026-12-25.
The links below are the original retrieval URLs, not immutable version URLs.
The five complete text files in [data](data) are unmodified, including LF
and the final terminator. Copyright UniProt Consortium, distributed under
[CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The JSON files
are GENtle fixture projections, not original provider records.

| Gene | Accession (entry / sequence version) | Product used | MANE transcript | Protein | aa | REGION | DOMAIN |
|---|---|---|---|---|---:|---:|---|
| TP53 | [P04637](https://rest.uniprot.org/uniprotkb/P04637.txt) (316 / 4) | P04637-1 | ENST00000269305.9 | ENSP00000269305.4 | 393 | 20 | none |
| TP73 | [O15350](https://rest.uniprot.org/uniprotkb/O15350.txt) (256 / 1) | O15350-1 | ENST00000378295.9 | ENSP00000367545.4 | 636 | 6 | SAM 485..551 |
| E2F1 | [Q01094](https://rest.uniprot.org/uniprotkb/Q01094.txt) (259 / 1) | Q01094 | ENST00000343380.6 | ENSP00000345571.5 | 437 | 10 | none |
| PATZ1 | [Q9HBE1](https://rest.uniprot.org/uniprotkb/Q9HBE1.txt) (212 / 1) | Q9HBE1-1 | ENST00000266269.10 | ENSP00000266269.5 | 687 | 3 | BTB 41..130 |
| EGFR | [P00533](https://rest.uniprot.org/uniprotkb/P00533.txt) (302 / 2) | P00533-1 | ENST00000275493.7 | ENSP00000275493.2 | 1210 | 2 | Protein kinase 712..979 |

E2F1 has no alternative-products block in this snapshot. Use its primary
accession, not a guessed isoform suffix. A missing DOMAIN row means no
such feature-table key, not absence of biological domains. The BTB row
has an explicit evidence qualifier; the SAM row does not. Only the
separate EGFR panel covers a real TRANSMEM helix and TOPO_DOM intervals.

The local GENtle cache supplied Ensembl release 116 GRCh38
[soft-masked genomic FASTA](https://ftp.ensembl.org/pub/release-116/vertebrates/fasta/homo_sapiens/dna/Homo_sapiens.GRCh38.dna_sm.toplevel.fa.gz)
and [GTF](https://ftp.ensembl.org/pub/release-116/vertebrates/gtf/homo_sapiens/Homo_sapiens.GRCh38.116.gtf.gz).
Both decompressed files matched the manifest SHA-1 values pinned in
[extract.py](extract.py). The gene IDs agree **only at stable-ID level**:
[expected.json](data/expected.json) and [egfr_expected.json](data/egfr_expected.json)
retain both gene versions. No exon
versions or genomic positions were inferred from a gene symbol.

| Gene | UniProt gene xref / Ensembl 116 version | Contig, strand | Split codons | Example residue: genomic positions in translation order |
|---|---|---|---:|---|
| TP53 | ENSG00000141510.20 / .21 | 17, - | 5 | 25: 7676522, 7676521, 7676403 |
| TP73 | ENSG00000078900.17 / .18 | 1, + | 7 | 495: 3731064, 3731065, 3731463 |
| E2F1 | ENSG00000101412.14 / .15 | 20, - | 4 | 118: 33680326, 33679974, 33679973 |
| PATZ1 | ENSG00000100105.19 / .20 | 22, - | 3 | 549: 31328787, 31327309, 31327308 |
| EGFR | ENSG00000146648.22 / .23 | 7, + | 16 | 30: 55019365, 55142286, 55142287 |

## What was actually compared

During extraction the versioned MANE transcript **and** protein agreed for
all five entries. Concatenating the annotated GTF CDS and stop-codon blocks
in strand order, using the repository's standard genetic code, reproduced
every displayed peptide exactly followed by one stop. This is a source-data
comparison, not a GENtle runtime or GUI acceptance receipt.

- [request.json](data/request.json) supplies one reference-forward, uppercase
  interval per transcript, including introns, complete exon coordinates
  and CDS endpoints. Protein length is derived from the CDS. The peptide
  is **not** supplied as an ORF input. Selection uses 1-based indices in
  the entire UniProt feature table. All 41 supported rows of the original
  four proteins are included. EGFR is not appended to this request.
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

## EGFR membrane case

[egfr_request.json](data/egfr_request.json) binds the full [P00533 record](data/P00533.txt)
by SHA-256. Number the precursor from residue 1, **not** from the processed
chain starting at 25. Select rows 1, 3, 4, 5, 8, 9 and 10 of the complete
feature table. SIGNAL is an explicit negative control: it must be returned
as `unsupported_feature` without windows, not silently discarded or
reported as a membrane helix. The other six rows must map to 18 windows,
including an empty C-terminal flank at residue 1210.

The [acceptance table](../../../docs/protein_domain_codon_profiles_plan.md#4-check-the-saved-egfr-report)
gives residue letters, genomic anchors and shared intervals. Repeat without
the topology rows: only 707..709 should remain shared. This single helix
does not test interactions between helices; synthetic controls do.

In a synthetic **copy** of the EGFR request the first exon end and the
second exon start each move one base left. Codon 30 then starts at
55142285, not 55019365. Its bases and peptide are identical, but the
position digest must change. The two projections use different calculations
on the same GTF, not independent sources of biological evidence.
The [source comparison at 91684dc2](../../../docs/protein_domain_codon_profiles_plan.md#egfr-source-comparison-2026-12-26)
records both position digests and how to reproduce them from the request
alone. It is not a saved-project replay.

## Reproduce offline

From the repository root, no cache or network is needed for the
[engine tests](../../../src/engine/analysis/genomic_codon_profile_reference_tests.rs).
They import the files into a temporary project, save and reopen it, and
exercise the shared operation. Only setup modifies the temporary project.
Run without quiet mode. Record the SHA, OS and named results for the 11
synthetic, two original panel and three EGFR tests at this revision.
A missing or ignored case is not a pass. The checkout test separately
checks the five raw record hashes and the bytes of all four generated
JSON files in both checkout modes, with an unprotected negative control.

```bash
(
  set -eu
  cargo test --locked --offline --no-default-features --lib genomic_codon_profile_
  python3 -m unittest -v scripts.test_tutorial_checkouts.TutorialCheckoutTests.test_uniprot_feature_window_records_survive_lf_crlf_checkouts
)
```

For each saved-project replay, use an **empty temporary project** and the
[shared shell](../../../docs/cli/protein-evidence.md#genomic-codon-profiles)
from the repository root. Point PATH at the `gentle_cli` build for the
recorded SHA. Save both reports and the before/after hash checks. The
summary below requires all requested profiles, the frozen peptide digests
and FT rows, and the correct window types, including no windows for SIGNAL.
The Rust cases separately check the translated codons and genomic positions.
With `jq` and `shasum`:

```bash
replay_panel() (
  set -eu
  panel=test_files/fixtures/uniprot_feature_windows/data
  work=$(mktemp -d)
  state="$work/panel.gentle.json"
  request=$1
  expected=$2
  shift 2
  echo "Replay directory: $work"
  for id in "$@"; do
    gentle_cli --state "$state" shell "uniprot import-swissprot $panel/$id.txt"
  done
  jq '{BuildGenomicCodonProfile:{request:.}}' "$panel/$request" > "$work/profile.json"
  shasum -a 256 "$state" > "$work/before.sha256"
  gentle_cli --state "$state" shell "op @\"$work/profile.json\"" > "$work/result.json"
  shasum -a 256 "$state" > "$work/after.sha256"
  cmp "$work/before.sha256" "$work/after.sha256"
  jq -e --slurpfile req "$panel/$request" --slurpfile ref "$panel/$expected" '
    .result.genomic_codon_profile.feature_profiles |
    if (map(.selection) != $req[0].feature_profiles or
        (map(.selection.track.locus) | sort) != ($ref[0] | keys))
    then error("Missing, reordered or unexpected profile")
    else map(
      $ref[0][.selection.track.locus] as $case |
      if (.accession == .selection.entry_id and .status == "exact_peptide" and
          .peptide_sha256 == $case.peptide_sha256 and
          [.features[] | [.feature_index_1based, .kind, .raw_location]] == $case.features and
          all(.features[];
            if .kind == "SIGNAL" then .status == "unsupported_feature" and .windows == []
            else .status == "mapped" and
              [.windows[].region] == ["n_flank","core","c_flank"] end))
      then {accession, status, rows: (.features | length),
            features: [.features[] | {kind, raw_location, status, windows: (.windows | length)}]}
      else error("Unexpected peptide or feature result for " + .selection.track.locus) end)
    end' "$work/result.json"
)
(
  set -eu
  replay_panel request.json expected.json P04637 O15350 Q01094 Q9HBE1
  replay_panel egfr_request.json egfr_expected.json P00533
)
```

To re-extract from the original sources instead, use Python 3.11+ and the
already prepared directory containing `sequence.fa`, its matching
`sequence.fa.fai` and `annotation.gtf`. Recreate each panel in a new
directory; the original invocation still defaults to `--panel four`.

```bash
fixture=test_files/fixtures/uniprot_feature_windows
genome=assets/data/genomes/human_grch38_ensembl_116
out=$(mktemp -d)
python3 "$fixture/extract.py" "$genome" "$out/four"
python3 "$fixture/extract.py" "$genome" "$out/egfr" --panel egfr
for file in "$out"/{four,egfr}/*; do
  cmp "$file" "$fixture/data/$(basename "$file")" || exit 1
done
```

By default this uses the frozen text files. Alternatively supply
`--records DIR` with the selected panel's exact accession-named downloads above.
The extractor refuses changed records rather than silently updating the
panel. No downloads, aligners or GENtle executable are involved in extraction.
