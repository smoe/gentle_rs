"""Extract a frozen human reference panel offline, without calling GENtle."""

import argparse
import hashlib
import itertools
import json
from pathlib import Path
import re


HERE = Path(__file__).resolve().parent
RECORDS = {
    "TP53": ("P04637", "8f8244c92ca60137dc199a16464586919e1c866bb52075802ff22cedd8270876"),
    "TP73": ("O15350", "0ef58ca006e44ccf973f2c7fffa758332ba56ed734732aa4bad9b1cbcbb0e567"),
    "E2F1": ("Q01094", "32cff93731a7d60c6fdfd6a7b68dc6d5348cd5b353ba948e29db6ea3f846eeca"),
    "PATZ1": ("Q9HBE1", "5a69d204e7d7f31cded17086856e204ae843d80301b50d1a8ff586a545d52d87"),
    "EGFR": ("P00533", "b720252ce46a4c89b16b2038f7ccbf20c14654dc9711b94f756bcfcb8c7b27b9"),
}
PANELS = {"four": ("TP53", "TP73", "E2F1", "PATZ1"), "egfr": ("EGFR",)}
# Negative controls are selected by original FT row, not by supported type.
CONTROLS = {"EGFR": {(1, "SIGNAL", "1..24")}}
GENOME = "294c432b69a88521437ffe2a9080e08d3f84902c"
ANNOTATION = "0dd678ad0b9ebe1b9a19a05aa13f94e0cecf57ca"


def sha256(text):
    return hashlib.sha256(text.encode("ascii")).hexdigest()


def mane_rows(path, genes):
    """Keep the original CDS blocks independently of the exon-based engine input."""
    digest = hashlib.sha1()
    rows = {gene: [] for gene in genes}
    with path.open("rb") as source:
        for line in source:
            digest.update(line)
            if b'tag "MANE_Select"' not in line:
                continue
            chrom, _, kind, start, end, _, strand, _, attrs = line.decode().split("\t")
            if kind not in {"transcript", "exon", "CDS", "stop_codon"}:
                continue
            fields = dict(re.findall(r'(\w+) "([^"]+)"', attrs))
            gene = fields.get("gene_name")
            if gene in rows:
                rows[gene].append((chrom, kind, int(start), int(end), strand, fields))
    if digest.hexdigest() != ANNOTATION:
        raise ValueError("Expected the frozen Ensembl 116 annotation.gtf")
    return rows


def read_interval(genome, chrom, start, end):
    index = (genome / "sequence.fa.fai").read_text().splitlines()
    row, = [line.split("\t") for line in index if line.startswith(chrom + "\t")]
    size, offset, width, stride = map(int, row[1:5])
    if not 1 <= start <= end <= size:
        raise ValueError("Outside reference")
    line, column = divmod(start - 1, width)
    with (genome / "sequence.fa").open("rb") as fasta:
        fasta.seek(offset + line * stride + column)
        length = end - start + 1
        breaks = (column + length - 1) // width
        raw = fasta.read(length + breaks * (stride - width))
    sequence = b"".join(raw.splitlines()).decode("ascii").upper()
    if len(sequence) != length:
        raise ValueError("Reference length mismatch")
    return sequence


def extract(genome, gene, accession, record, rows):
    (chrom, _, first, last, strand, attrs), = [r for r in rows if r[1] == "transcript"]
    transcript = attrs["transcript_id"] + "." + attrs["transcript_version"]
    gene_id = attrs["gene_id"] + "." + attrs["gene_version"]
    (enst, protein), = re.findall(r"^DR   MANE-Select; (\S+); (\S+);", record, re.M)
    (xref, isoform), = re.findall(
        rf"^DR   Ensembl; {re.escape(enst)}; {re.escape(protein)}; (ENSG\d+\.\d+)\.(?: \[(\S+)\])?$",
        record, re.M,
    )
    if enst != transcript or xref.split(".")[0] != attrs["gene_id"]:
        raise ValueError(f"{gene}: incompatible MANE or gene identity")
    spans = {"exon": [], "CDS": [], "stop_codon": []}
    for contig, kind, start, end, direction, fields in rows:
        if (contig, direction) != (chrom, strand) or any(
            attrs[k] != fields[k] for k in ("gene_id", "gene_version", "transcript_id", "transcript_version")
        ):
            raise ValueError(f"{gene}: ambiguous annotation")
        if kind == "CDS" and fields["protein_id"] + "." + fields["protein_version"] != protein:
            raise ValueError(f"{gene}: protein version mismatch")
        if kind in spans:
            spans[kind].append((start, end))
    sequence = read_interval(genome, chrom, first, last)
    # Independent oracle: concatenate GTF coding rows, not spliced exon endpoints.
    positions = [pos for a, b in sorted(spans["CDS"] + spans["stop_codon"]) for pos in range(a, b + 1)]
    if strand == "-":
        positions.reverse()
    coding = "".join(sequence[pos - first] for pos in positions)
    if strand == "-":
        coding = coding.translate(str.maketrans("ACGT", "TGCA"))
    tables = json.loads((HERE.parents[2] / "assets/codon_tables.json").read_bytes())
    standard, = [row["sequence"] for row in tables if row["id"] == 1]
    code = dict(zip(map("".join, itertools.product("TCAG", repeat=3)), standard))
    peptide = "".join(record.split("\nSQ   ")[1].split("\n", 1)[1].split("//")[0].split())
    translated = "".join(code[coding[i:i+3]] for i in range(0, len(coding), 3))
    if translated != peptide + "|":
        raise ValueError(f"{gene}: CDS and annotated stop do not reproduce the displayed protein")
    ft = re.findall(r"^FT   (\w+) +(\S+)", record, re.M)
    indexed = [(i, key, loc) for i, (key, loc) in enumerate(ft, 1)]
    controls = CONTROLS.get(gene, set())
    if not controls.issubset(indexed):
        raise ValueError(f"{gene}: missing or changed control row")
    features = [row for row in indexed
                if row[1] in {"DOMAIN", "REGION", "TRANSMEM", "TOPO_DOM"} or row in controls]
    geometry = dict(kind="genomic_endpoints", start_1based=min(spans["CDS"])[0],
                    end_1based=max(spans["CDS"])[1])
    source = f"Ensembl 116 GRCh38 MANE_Select {gene_id} {enst}"
    orf = dict(id=protein, evidence="annotated", source=source, geometry=geometry,
               expected_length_aa=sum(b - a + 1 for a, b in spans["CDS"]) // 3)
    model = dict(id=attrs["transcript_id"], version=int(attrs["transcript_version"]),
                 label=attrs["transcript_name"], biotype=attrs["transcript_biotype"],
                 strand=1 if strand == "+" else -1, orfs=[orf],
                 exons=[dict(start_1based=a, end_1based=b) for a, b in sorted(spans["exon"])])
    reference = dict(kind="inline", assembly="GRCh38", contig=chrom, start_1based=first,
                     sequence=sequence, sequence_sha256=sha256(sequence), source=source, transcripts=[model])
    locus = dict(id=gene, tax_id=9606, genetic_code_id=1, reference=reference)
    selection = dict(track=dict(locus=gene, transcript=enst, orf=protein),
                     entry_id=accession, isoform=isoform or accession, uniprot_sha256=RECORDS[gene][1],
                     feature_indices_1based=[i for i, _, _ in features], flank_residues=5)
    expected = dict(uniprot_gene_xref=xref, ensembl_gene=gene_id, peptide_sha256=sha256(peptide),
                    positions_sha256=sha256(",".join(map(str, positions))), features=features)
    print(gene, transcript, protein, len(peptide), "aa,", len(features), "features,", xref, "vs", gene_id)
    return locus, selection, expected


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("genome", type=Path)
    parser.add_argument("output", type=Path, help="new directory")
    parser.add_argument("--panel", choices=PANELS, default="four")
    parser.add_argument("--records", type=Path, default=HERE / "data")
    args = parser.parse_args()
    with (args.genome / "sequence.fa").open("rb") as source:
        if hashlib.file_digest(source, "sha1").hexdigest() != GENOME:
            raise ValueError("Expected the frozen Ensembl 116 sequence.fa")
    genes = PANELS[args.panel]
    rows = mane_rows(args.genome / "annotation.gtf", genes)
    request = dict(schema="gentle.genomic_codon_profile_request.v1", loci=[], feature_profiles=[])
    expected = {}
    files = {}
    for gene in genes:
        accession, digest = RECORDS[gene]
        name = accession + ".txt"
        files[name] = (args.records / name).read_bytes()
        if hashlib.sha256(files[name]).hexdigest() != digest:
            raise ValueError(f"{name}: not the frozen UniProt record")
        locus, selection, expected[gene] = extract(
            args.genome, gene, accession, files[name].decode("utf-8"), rows[gene]
        )
        request["loci"].append(locus)
        request["feature_profiles"].append(selection)
    args.output.mkdir()
    for name, data in files.items():
        (args.output / name).write_bytes(data)
    prefix = "" if args.panel == "four" else args.panel + "_"
    for name, data in [("request.json", request), ("expected.json", expected)]:
        (args.output / (prefix + name)).write_bytes((json.dumps(data, indent=2) + "\n").encode())


if __name__ == "__main__":
    main()
