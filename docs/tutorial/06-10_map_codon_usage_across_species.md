# Map codon usage to the genome and compare it across species

**Goal:** Follow an aligned protein residue back to a genomic codon in each
assembly. Distinguish a gap from a mapped codon with no usage reference.
Allow 15 minutes. Start with the same offline input pack and `codons.json`
produced by the [FUS and altFUS tutorial](06-09_fus_altfus_codon_usage.md#1-open-the-frozen-project).
Use its scratch directory and the `gentle` and `bundle` variables. If starting
here, first complete section 1 of 06.09: the [repository ZIP](inputs/fus/fus-inputs-20261215.zip)
alone does not contain the two count tables. Keep both verified profiles
for the baseline before removing one reference in the comparison.

## 1. Open the protein alignment first

This example uses the **canonical** human FUS and mouse Fus orthologs, not an
alignment between FUS and altFUS. The 535-column protein alignment is the
retained Ensembl Compara one-to-one call. Removing its gaps matches the
versioned Ensembl protein captures `ENSP00000254108.8` and
`ENSMUSP00000101858.4`. GENtle receives the aligned residues and their 1-based
ungapped protein positions in the typed request. It verifies those bindings;
this operation does not infer a new protein alignment or choose orthologs.
Do not align the codon-frequency values themselves: codon scores are placed
*after* the residue-to-codon mapping.

```bash
jq -r '.BuildGenomicCodonProfile.request.alignments[]
       | select(.id == "FUS human-mouse orthologs") | .members[]
       | ">\(.track.orf)\n\(.aligned)"' "$bundle/request.json" > fus-proteins.aln.faa
jq -er '.figures[] | select(.id == "FUS human-mouse orthologs" and .kind == "protein_alignment") | .svg' \
  codons.json > fus-human-mouse-alignment.svg
jq -er '.figures[] | select(.id == "Mouse Fus" and .kind == "native_genomic") | .svg' \
  codons.json > fus-mouse-native.svg
```

Inspect the aligned FASTA or the alignment SVG. The mouse and human native
figures each use their own assembly; the shared axis in the alignment figure
is a **protein column index**, not a shared genomic coordinate.

## 2. Trace column 2 and a real alignment gap

Read the members and cells in the same order. Extract the two columns below
and re-read the bases from the independently retained sequence files.

```bash
jq --slurpfile human "$bundle/fus-grch38-sequence.json" \
   --slurpfile mouse "$bundle/fus-grcm39-sequence.json" '
  (.loci | map({key: .id, value: .}) | from_entries) as $loci
  | .alignments[] | select(.id == "FUS human-mouse orthologs") as $a
  | $a.columns[] | select(.index_1based == 2 or .index_1based == 56) as $c
  | {column: $c.index_1based, stats: $c.stats,
     cells: [range($a.members | length) as $i
       | $loci[$a.members[$i].track.locus] as $l | $c.cells[$i] as $cell
       | (if $l.id == "Human FUS" then $human[0].seq else $mouse[0].seq end) as $seq
       | {assembly: $l.assembly, contig: $l.contig, codon: $cell,
          bases: (if $cell == null then null else
            ($cell.genomic_positions_1based | map(. - $l.interval.start_1based as $j
               | $seq[$j:($j+1)]) | join("")) end)}]}
' codons.json
```

At column **2**, both residues are alanine. Compare the output with these
expected values:

| Track | Native coordinates | Triplet | Reference ratio |
|---|---|---|---|
| Human | GRCh38 chr16: `31180218,31180219,31180220` | `GCC` | `1127679 / 1127679` = 1.000 |
| Mouse | GRCm39 chr7: `127566740,127566741,127566742` | `GCT` | `491093 / 637878` = 0.770 |

Column 2 has two eligible and two scored codons, mean approximately **0.885**.
At column **56**, the human cell is a gap: there is no corresponding residue,
codon or genomic triplet. Mouse `GGT` remains mapped and scored. The column has
one eligible and one scored codon, so the mean is the mouse ratio alone
(approximately **0.539**), not half of it.

## 3. Remove a reference without removing a codon

Write a second request that omits only the mouse count evidence. This does not
change the mouse protein, its alignment columns, or any of its genomic bases.
The original request and project stay unchanged.

```bash
jq 'del(.BuildGenomicCodonProfile.request.loci[] | select(.id == "Mouse Fus") | .usage)
    | .BuildGenomicCodonProfile.request.include_svg = false' \
  "$bundle/request.json" > no-mouse-usage.request.json
"$gentle" --state "$bundle/frozen.gentle.json" shell 'op @no-mouse-usage.request.json' \
  > no-mouse-usage.operation.json
jq '.result.genomic_codon_profile.alignments[] | select(.id == "FUS human-mouse orthologs")
    | .columns[] | select(.index_1based == 2 or .index_1based == 56)
    | {column: .index_1based, stats, cells}' no-mouse-usage.operation.json
(cd "$bundle" && shasum -a 256 -c SHA256SUMS)
```

At column 2, the mouse `GCT` and all three positions remain, but its `usage`
is `null`: **2 eligible, 1 scored**, mean **1.000**. That is a change in evidence
coverage, not a change in the genome or a gain in codon preference. At column
56, the human cell is still a gap and the mouse codon has no usage value:
**1 eligible, 0 scored**, and the mean is `null`, not zero. A recorded zero
count in a populated synonymous family would instead be a scored value.

These are dimensionless frequencies relative to separate pooled species
references, not comparable absolute elongation rates. Orthology and a verified
codon mapping do not establish that either ORF is translated in a particular
sample. See the [companion discussion](06-09_fus_altfus_codon_usage.md#3-read-the-overlap-without-turning-it-into-a-rate)
for the distinction between frequency, speed and evidence of translation.
