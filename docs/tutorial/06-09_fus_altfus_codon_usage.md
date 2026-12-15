# Trace Codon Usage in the FUS and altFUS Reading Frames

**Goal:** Replay the frozen human FUS locus, export the locus and overlap
figures, and trace one codon from each reading frame back to its DNA bases.
Allow 15 minutes. No provider queries, genome download, or project edits are
needed.

## 1. Open the frozen project

Use the local `genomic-codon-tutorial-inputs-20261215.tar.gz` exercise pack and
a GENtle CLI that supports `BuildGenomicCodonProfile`. The pack is separate
from Git. It contains the saved project, typed request, pinned counts and
the source captures needed to check the examples. The package and commands
are shared with the [cross-species tutorial](06-10_map_codon_usage_across_species.md).
If the original evidence bundle is already present, its directory has the
same layout and input files. Do not refresh it in place from live services.

From the GENtle checkout, run this in Bash with `jq`. `GENTLE_CLI`, if set, must
be an absolute path to the executable. The relative paths inside the request
are resolved from the unpacked scratch directory, not from beside the JSON.

```bash
set -euo pipefail
gentle=${GENTLE_CLI:-"$PWD/target/debug/gentle_cli"}
pack="$PWD/artifacts/genomic-codon-tutorial-inputs-20261215.tar.gz"
work=$(mktemp -d)
tar -xzf "$pack" -C "$work"
cd "$work"
bundle=artifacts/genomic-codon-profiles-20261211
(cd "$bundle" && shasum -a 256 -c SHA256SUMS)

"$gentle" --state "$bundle/frozen.gentle.json" shell "op @$bundle/request.json" > operation.json
jq -e '.result.genomic_codon_profile | select(.schema == "gentle.genomic_codon_profile.v1")' \
  operation.json > codons.json
jq -er '.figures[] | select(.id == "Human FUS" and .kind == "native_genomic") | .svg' \
  codons.json > fus-native.svg
jq -er '.figures[] | select(.id == "FUS-201 and altFUS" and .kind == "shared_genomic_overlap") | .svg' \
  codons.json > fus-altfus-overlap.svg
(cd "$bundle" && shasum -a 256 -c SHA256SUMS)
```

`--state` opens the frozen project for the CLI. You can also open the unpacked
`frozen.gentle.json` in GENtle to inspect its retained evidence, but the exercise
uses the saved state, not unsaved GUI edits. Open the resulting SVGs to locate
GRCh38 chromosome 16 in the locus view and the two tracks in the overlap inset.

## 2. Trace the same DNA in two reading frames

FUS-201 (`ENST00000254108.12`) is the transcript for both tracks. Its annotated
CDS starts at offset 76 of the spliced transcript; the explicit altFUS ORF
starts at offset 116. That difference changes the reading register. Neither
the figure nor the report implies that a ribosome switches frame in flight.

```bash
jq -r --slurpfile ref "$bundle/fus-grch38-sequence.json" '
  .loci[] | select(.id == "Human FUS") as $locus
  | $locus.transcripts[] | select(.transcript == "ENST00000254108.12")
  | .orfs[] | .id as $orf | .codons[]
  | select(($orf == "ENSP00000254108.8" and .index_1based == 16)
        or ($orf == "IP_243680" and .index_1based == 3))
  | (.genomic_positions_1based | map(. - $locus.interval.start_1based as $i
        | $ref[0].seq[$i:($i+1)]) | join("")) as $bases
  | [$orf, .index_1based, .triplet, .residue,
     (.genomic_positions_1based | join(",")), $bases] | @tsv
' codons.json
```

| Track | Codon | Triplet | Residue | Three GRCh38 bases, in translation order |
|---|---:|---|---|---|
| FUS-201 | 16 | `GCC` | A | `31182520,31182521,31182522` |
| altFUS `IP_243680` | 3 | `CCT` | P | `31182521,31182522,31182523` |

Check that the last column of the command matches the reported triplet. The
two middle genomic bases are shared, but the partition into triplets differs.
These are 1-based positions, not one bounding interval per codon. Keeping all
three positions also works when a triplet crosses a splice junction. This
example uses the forward strand; a reverse-strand reconstruction must take
the complement in the report's translation order.

## 3. Read the overlap without turning it into a rate

```bash
jq '.overlaps[] | select(.id == "FUS-201 and altFUS")
    | {shared_bases, fus: (.first | {eligible, scored, mean}),
       altfus: (.second | {eligible, scored, mean})}' codons.json
```

The overlap is **513 genomic bases**. GENtle includes only internal codons
whose three positions all lie within the shared CDS footprint. It scores
170/170 FUS-201 codons and 169/169 altFUS codons. Their mean reference ratios
are approximately 0.848 and 0.802. Each ratio divides the pooled human count
by the largest synonymous count for that residue. The tracks encode
different amino acids; the difference in these two averages does not hold
amino-acid composition constant. These ratios are also not the separate
cumulative log scores used to explore regional slopes.

Keep three questions separate:

1. **Codon usage:** How common was this triplet in the declared reference table?
2. **Measured translation speed:** How quickly did elongation proceed in a
   specified experimental context? This replay contains no such measurement.
3. **Evidence of translation:** Was the ORF translated in a sample?
   [Brunet et al.](https://link.springer.com/article/10.15252/embr.202050640)
   reported separate ribosome-profiling and protein evidence for altFUS. The
   coordinate projection is not a new experiment or proof for each isoform.

### Frozen provenance

The retained Ensembl API captures identify human `ENSG00000089280.22` on
GRCh38 and mouse `ENSMUSG00000030795.20` on GRCm39. They were captured on
2026-12-10 and 2026-12-11 UTC; the payloads did not state an Ensembl release.
The alternative peptide is UniProtKB `A0A823ADP9`, sequence version 1. The
native-species count profiles reproduce the captured pooled Kazusa/GenBank
tables. The request binds the raw Ensembl, taxonomy and count bytes. Verify
the pack's checksums rather than substituting a newer provider response.
