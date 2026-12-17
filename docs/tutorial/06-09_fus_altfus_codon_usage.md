# Trace Codon Usage in the FUS and altFUS Reading Frames

**Goal:** Replay the frozen human FUS locus, export the locus and overlap
figures, and trace one codon from each reading frame back to its DNA bases.
Allow 15 minutes once you have the inputs. The analysis is offline and does
not edit the project. First-time readers need two reference tables.

For a clean checkout, use the repository ZIP route below; the original local
archive is not required. Once you have the two rendered count tables, setup and
both tutorials run offline. GENtle does not fetch replacements for the pinned
inputs. See the [clean-checkout replay receipt](../glen_next_verification_handoff.md#fus-clean-checkout-replay)
for the verified build, expected values, and limits of that check.

## 1. Open the frozen project

The [frozen project and source files](inputs/fus/fus-inputs-20261215.zip)
are in this checkout ([provenance](inputs/fus/README.md)). ZIP SHA-256:
`46bc6d3ca71700315d42ea99a3e28af8d7ecb9b9c5ba9fb072ae4b05064f4d71`.
Use Bash, Python 3, `jq`, `shasum` and a GENtle CLI supporting
`BuildGenomicCodonProfile`. If the CLI is not in `target/debug`, set
`GENTLE_CLI` to its absolute path before setup. Start in the GENtle checkout:

```bash
set -euo pipefail
gentle=${GENTLE_CLI:-"$PWD/target/debug/gentle_cli"}
work=$(mktemp -d)
```

**Repository ZIP:** This excludes the two Kazusa count tables. Obtain those
separately for your own use. If you have the original full pack, skip to
the alternative below.

1. Open the Kazusa [human table](https://www.kazusa.or.jp/codon/cgi-bin/showcodon.cgi?aa=1&species=9606)
   and [mouse table](https://www.kazusa.or.jp/codon/cgi-bin/showcodon.cgi?species=10090).
2. Copy the **rendered table text**, including all 64 codons and the integer
   counts in parentheses, into two UTF-8 plain-text files outside the checkout.
   Do not copy HTML or just the rounded frequencies.
3. Adjust the last two paths below. The helper verifies the ZIP before
   reading it and checks both
   reconstructed profiles against the original hashes before writing anything.
   If a table has changed, stop rather than editing the hashes.

```bash
python3 scripts/prepare_fus_tutorial.py "$work" "$HOME/Downloads/human.txt" "$HOME/Downloads/mouse.txt"
```

Expect `10 verified from archive + 2 restored by helper` and the names of
both verified profiles. The helper prints the prepared directory to stdout.
Run `shasum` **in that directory**, not on the unpacked ZIP: `SHA256SUMS`
describes all twelve inputs, including the two profiles built from your
tables. Both must pass the same check as the ten archived files.

**Already have the original full pack?** Instead of the Python command,
use the following with the same fresh `work` directory. This is the original
local copy, not the repository ZIP.

```bash
pack=artifacts/genomic-codon-tutorial-inputs-20261215.tar.gz
printf '%s  %s\n' 7f9430d3bfcecf430ecb49581005a367343de1fe94e6324b481d3bcba5a43850 "$pack" | shasum -a 256 -c -
tar -xzf "$pack" -C "$work"
```

**Continue here for either route.** Run from the scratch directory because the
request resolves paths from there. Keep this shell open for
[the cross-species exercise](06-10_map_codon_usage_across_species.md).

```bash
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
