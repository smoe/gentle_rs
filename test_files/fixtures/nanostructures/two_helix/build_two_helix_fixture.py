#!/usr/bin/python3
"""Create a deterministic two-helix scadnano/cadnano interoperability fixture."""

import argparse
import hashlib
import importlib.metadata
import json
from pathlib import Path

import scadnano as sc


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def summarize(design: sc.Design) -> dict:
    strands = []
    for ordinal, strand in enumerate(design.strands):
        domains = []
        for domain in strand.domains:
            if not isinstance(domain, sc.Domain):
                raise ValueError(f"unsupported non-domain element: {type(domain).__name__}")
            domains.append({
                "helix": domain.helix,
                "forward": domain.forward,
                "start_0based": domain.start,
                "end_0based_exclusive": domain.end,
                "deletions_0based": list(domain.deletions),
                "insertions_0based_length": [list(item) for item in domain.insertions],
            })
        sequence = strand.dna_sequence
        strands.append({
            "ordinal": ordinal,
            "name": strand.name,
            "role": "scaffold" if strand.is_scaffold else "staple",
            "dna_length": strand.dna_length(),
            "sequence_state": "assigned" if sequence is not None else "unassigned",
            "sequence_sha256": hashlib.sha256(sequence.encode()).hexdigest() if sequence else None,
            "domains_5prime_to_3prime": domains,
            "crossover_count": sum(
                left["helix"] != right["helix"] for left, right in zip(domains, domains[1:])
            ),
        })
    return {
        "grid": design.grid.value,
        "helix_count": len(design.helices),
        "strand_count": len(design.strands),
        "strands": strands,
    }


def geometry_only(summary: dict) -> list:
    return [
        {
            "role": strand["role"],
            "dna_length": strand["dna_length"],
            "domains_5prime_to_3prime": strand["domains_5prime_to_3prime"],
        }
        for strand in summary["strands"]
    ]


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("output_dir", type=Path)
    parser.add_argument("--deb-sha256", required=True)
    args = parser.parse_args()
    args.output_dir.mkdir(parents=True, exist_ok=True)

    staple_left = sc.Strand([
        sc.Domain(helix=1, forward=True, start=0, end=16),
        sc.Domain(helix=0, forward=False, start=0, end=16),
    ], name="staple-left")
    staple_right = sc.Strand([
        sc.Domain(helix=0, forward=False, start=16, end=32),
        sc.Domain(helix=1, forward=True, start=16, end=32),
    ], name="staple-right")
    scaffold = sc.Strand([
        sc.Domain(helix=1, forward=False, start=0, end=16),
        sc.Domain(helix=0, forward=True, start=0, end=32),
        sc.Domain(helix=1, forward=False, start=16, end=32),
    ], is_scaffold=True, name="scaffold")
    design = sc.Design(strands=[scaffold, staple_left, staple_right], grid=sc.square)
    design.add_deletion(helix=0, offset=11)
    design.add_insertion(helix=1, offset=6, length=1)

    motif = "ACGTTGCAAGTC"
    scaffold_sequence = (motif * 6)[:scaffold.dna_length()]
    design.assign_dna(scaffold, scaffold_sequence)
    assert all(
        strand.dna_sequence is not None and len(strand.dna_sequence) == strand.dna_length()
        for strand in design.strands
    )

    sc_path = args.output_dir / "two-helix.sc"
    cadnano_path = args.output_dir / "two-helix.cadnano-v2.json"
    staple_path = args.output_dir / "staples.tsv"
    design.write_scadnano_file(
        filename=sc_path.name,
        directory=str(sc_path.parent),
        warn_duplicate_strand_names=False,
    )
    # write_cadnano_v2_file embeds the absolute output path in cadnano's
    # informational "name" field.  Use the lower-level serializer with a
    # stable basename so independently generated fixtures are byte-identical.
    cadnano_path.write_text(
        design.to_cadnano_v2_json(name=cadnano_path.name) + "\n", encoding="utf-8"
    )

    loaded_sc = sc.Design.from_scadnano_file(str(sc_path))
    loaded_cadnano = sc.Design.from_cadnano_v2(
        directory=str(cadnano_path.parent), filename=cadnano_path.name
    )
    before = summarize(loaded_sc)
    after = summarize(loaded_cadnano)
    assert geometry_only(before) == geometry_only(after)

    with staple_path.open("w", encoding="utf-8", newline="") as handle:
        handle.write("name\tlength_nt\tsequence\tsha256\n")
        for strand in loaded_sc.strands:
            if not strand.is_scaffold:
                sequence = strand.dna_sequence
                handle.write(
                    f"{strand.name}\t{strand.dna_length()}\t{sequence}\t"
                    f"{hashlib.sha256(sequence.encode()).hexdigest()}\n"
                )

    report = {
        "schema": "gentle.nanostructure_design.prototype.v0",
        "coordinate_contract": {
            "offsets": "0-based",
            "ends": "end-exclusive",
            "domain_order": "5-prime to 3-prime",
        },
        "producer": {
            "python_distribution": "scadnano",
            "version": importlib.metadata.version("scadnano"),
            "debian_binary_sha256": args.deb_sha256,
        },
        "source_artifacts": {
            sc_path.name: sha256(sc_path),
            cadnano_path.name: sha256(cadnano_path),
            staple_path.name: sha256(staple_path),
        },
        "scadnano": before,
        "cadnano_v2_roundtrip": after,
        "geometry_roundtrip_equal": True,
        "observed_losses_in_cadnano_v2_roundtrip": {
            "strand_names": [strand["name"] for strand in before["strands"]]
            != [strand["name"] for strand in after["strands"]],
            "assigned_sequences": any(
                strand["sequence_state"] == "assigned" for strand in before["strands"]
            ) and not any(
                strand["sequence_state"] == "assigned" for strand in after["strands"]
            ),
        },
        "normalization_note": (
            "cadnano's informational name field is fixed to a basename; raw imported files "
            "must still retain their original byte hash separately from a semantic hash."
        ),
        "interpretation_limit": (
            "Topology round-trip is not evidence that the structure folds or is experimentally stable."
        ),
    }
    assert report["observed_losses_in_cadnano_v2_roundtrip"] == {
        "strand_names": True,
        "assigned_sequences": True,
    }
    (args.output_dir / "normalized-report.json").write_text(
        json.dumps(report, indent=2, sort_keys=True) + "\n", encoding="utf-8"
    )
    print("two-helix deterministic fixture: PASS")


if __name__ == "__main__":
    main()
