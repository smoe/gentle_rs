#!/usr/bin/env python3
"""Project exact annotation geometry for the SIRV101/SIRV103 pilot, without reads."""

import argparse
import csv
import hashlib
import io
import re
import sys
from collections import defaultdict
from dataclasses import dataclass
from pathlib import Path


REFERENCE_HASHES = {
    "lexogen-set4-20210507": "631727e5f1b8345f9dfb896696481b5a458d3ef9cde1185fd5c661f26f228e71",
    "isoquant-set4-v3": "46bfd8d2f709832a5b87c54d818ba7ec7a5983e3934186b7fa1c5e032114854f",
}
TARGETS = frozenset(("SIRV101", "SIRV103"))
SHORT_LOCI = {f"SIRV{i}" for i in range(1, 8)}
MAX_GTF_BYTES = 256 * 1024
ID_ATTRIBUTE = re.compile(r'(?:^|;)\s*(gene_id|transcript_id)\s+"([A-Za-z0-9_.-]+)"\s*(?=;|$)')
HEADER = (
    "reference", "seqid", "target_strand", "feature", "start_1based_inclusive",
    "end_1based_inclusive", "donor_exon_base_1based", "acceptor_exon_base_1based",
    "target_models", "same_strand_models", "opposite_strand_models",
    "with_strand", "without_strand",
)
Span = tuple[int, int]


@dataclass(frozen=True)
class Transcript:
    id: str
    gene: str
    seqid: str
    strand: str
    exons: tuple[Span, ...]  # 0-based half-open, in reference order

    def junctions(self):
        return ((left[1], right[0]) for left, right in zip(self.exons, self.exons[1:]))


def parse_exons(gtf: str) -> list[Transcript]:
    identities = {}
    exons = defaultdict(list)
    for number, line in enumerate(gtf.splitlines(), 1):
        if not line.strip() or line.startswith("#"):
            continue
        fields = line.split("\t")
        if len(fields) != 9:
            raise ValueError(f"GTF line {number}: expected nine columns")
        seqid, _, kind, start, end, _, strand, _, attributes = fields
        if kind != "exon":
            continue
        keys = ID_ATTRIBUTE.findall(attributes)
        ids = dict(keys)
        if len(keys) != 2 or set(ids) != {"gene_id", "transcript_id"}:
            raise ValueError(f"GTF line {number}: expected one gene_id and one transcript_id")
        if strand not in ("+", "-") or not seqid:
            raise ValueError(f"GTF line {number}: expected a reference name and explicit strand")
        if not re.fullmatch(r"[0-9]+", start) or not re.fullmatch(r"[0-9]+", end):
            raise ValueError(f"GTF line {number}: expected integer exon bounds")
        first, last = int(start), int(end)
        if first < 1 or last < first:
            raise ValueError(f"GTF line {number}: invalid inclusive exon bounds")
        tid = ids["transcript_id"]
        identity = (ids["gene_id"], seqid, strand)
        if identities.setdefault(tid, identity) != identity:
            raise ValueError(f"GTF line {number}: conflicting identity for {tid}")
        exons[tid].append((first - 1, last))

    models = []
    for tid, spans in sorted(exons.items()):
        spans.sort()
        if any(left[1] >= right[0] for left, right in zip(spans, spans[1:])):
            raise ValueError(f"{tid}: overlapping, duplicate, or touching exons")
        models.append(Transcript(tid, *identities[tid], tuple(spans)))
    return models


def load_reference(path: Path, reference: str) -> list[Transcript]:
    with path.open("rb") as source:
        data = source.read(MAX_GTF_BYTES + 1)
    if len(data) > MAX_GTF_BYTES or hashlib.sha256(data).hexdigest() != REFERENCE_HASHES[reference]:
        raise ValueError(f"GTF SHA-256 does not match the pinned {reference} annotation")
    models = parse_exons(data.decode("utf-8"))
    if len(models) != 69 or {model.seqid for model in models} != SHORT_LOCI:
        raise ValueError("expected 69 transcript models across SIRV1 through SIRV7")
    return models


def audit_rows(reference: str, models: list[Transcript]):
    targets = [model for model in models if model.id in TARGETS]
    if len(targets) != len(TARGETS) or {(m.gene, m.seqid, m.strand) for m in targets} != {
        ("SIRV1", "SIRV1", "-")
    }:
        raise ValueError("expected both pilot targets on the SIRV1 reverse strand")
    seqid, strand = targets[0].seqid, targets[0].strand
    locus = [model for model in models if model.seqid == seqid]

    def row(kind, span, compatible):
        same = sorted(model.id for model in compatible if model.strand == strand)
        pilot = sorted(TARGETS.intersection(same))
        if not pilot:
            return None
        opposite = sorted(model.id for model in compatible if model.strand != strand)
        start, end = span
        # A reverse-strand donor is on the high-coordinate side of the intron.
        donor, acceptor = (end + 1, start) if kind == "junction" else ("", "")
        return (
            reference, seqid, strand, kind, start + 1, end, donor, acceptor,
            ",".join(pilot), ",".join(same), ",".join(opposite),
            "unique" if len(same) == 1 else "shared",
            "unique" if len(same) + len(opposite) == 1 else "shared",
        )

    # Split at both strands' exon boundaries so compatibility holds across each block.
    boundaries = sorted({bound for model in locus for exon in model.exons for bound in exon})
    for start, end in zip(boundaries, boundaries[1:]):
        compatible = [m for m in locus if any(a <= start and end <= b for a, b in m.exons)]
        if result := row("exon_block", (start, end), compatible):
            yield result

    by_junction = defaultdict(list)
    for model in locus:
        for intron in model.junctions():
            by_junction[intron].append(model)
    for intron, compatible in sorted(by_junction.items()):
        if result := row("junction", intron, compatible):
            yield result


def render_tsv(reference: str, models: list[Transcript]) -> str:
    out = io.StringIO(newline="")
    writer = csv.writer(out, delimiter="\t", lineterminator="\n")
    writer.writerow(HEADER)
    writer.writerows(audit_rows(reference, models))
    return out.getvalue()


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--reference", required=True, choices=sorted(REFERENCE_HASHES))
    parser.add_argument("gtf", type=Path, help="exact short-control GTF member, not the ZIP or BAM")
    args = parser.parse_args()
    try:
        table = render_tsv(args.reference, load_reference(args.gtf, args.reference))
    except (OSError, ValueError) as error:
        parser.error(str(error))
    sys.stdout.buffer.write(table.encode("ascii"))


if __name__ == "__main__":
    main()
