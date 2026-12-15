# Frozen inputs for 06.09 and 06.10

The [repository pack](fus-inputs-20261215.zip) contains ten public-data
inputs and the original twelve-entry SHA256SUMS. **It deliberately does
not include the two Kazusa profiles.** See [06.09](../../06-09_fus_altfus_codon_usage.md)
for local preparation. No login, sample data or network access by GENtle
is required. This is a fixed teaching snapshot, not a live database mirror.

## Provenance and reuse

- The [Ensembl data policy](https://www.ensembl.org/info/about/legal/disclaimer.html)
  applies to the saved REST captures and alignment. The example uses public
  reference loci, not individual samples: GRCh38 ENSG00000089280.22 and
  GRCm39 ENSMUSG00000030795.20. The saved project retains the original
  lookups and sequences, captured on 2026-12-10 and 2026-12-11 UTC, with
  their URLs. A release number was not supplied in the responses.
  The two sequence files, the canonical peptides ENSP00000254108.8 and
  ENSMUSP00000101858.4, and the Ensembl Compara one-to-one alignment are
  also included separately for inspection.
- The UniProt Consortium, [UniProtKB A0A823ADP9](https://www.uniprot.org/uniprotkb/A0A823ADP9/entry),
  entry version 3, sequence version 1. [UniProt data](https://www.uniprot.org/api-documentation/)
  are available under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).
  The snapshot retains the text record and its parsed representation. The
  GENtle request includes derived transcript mappings with references to
  [Brunet et al.](https://doi.org/10.15252/embr.202050640); the article and
  figures are not included. Predicted mappings are not translation evidence.
- The two taxonomy files are serialized [NCBI Taxonomy](https://www.ncbi.nlm.nih.gov/datasets/taxonomy/)
  responses for 9606 and 10090. See [NCBI data policy](https://www.ncbi.nlm.nih.gov/home/about/policies/).
- Counts are supplied separately by the reader. Source: Nakamura, Gojobori
  and Ikemura (2000), [Codon Usage Database](https://www.kazusa.or.jp/codon/readme_codon.html),
  pooled GenBank CDS counts. See [Kazusa's site policy](https://www.kazusa.or.jp/en-sitepolicy/).
  The checksums identify the original local profiles, not a redistribution
  licence. Do not commit the restored profiles or the original private archive.

## Recreating the repository ZIP

The archive is an allowlist, not a recursive project export. Starting in the
verified original input directory from the local 2026-12-15 pack, preserve
the file bytes, modes and timestamps. With Info-ZIP 3.0 and a **new** output
path outside that directory, omit UID, GID and extended fields:

```bash
TZ=UTC zip -X -9 /tmp/fus-inputs-20261215.zip SHA256SUMS altfus-uniprot.txt \
  frozen.gentle.json fus-grch38-sequence.json fus-grcm39-sequence.json \
  human-canonical.json human-mouse-homology.json mouse-canonical.json \
  request.json taxonomy-human.json taxonomy-mouse.json
```

Check the result against the archive digest in 06.09. Different ZIP tools
or metadata can change this digest even with identical input files. The
reader helper validates the repository archive before reading any member.
It reconstructs the two excluded profiles in the scratch directory only;
their hashes must match the original manifest. Do not refresh sources in
place or substitute a new provider release for this example.
