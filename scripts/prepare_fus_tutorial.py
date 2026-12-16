"""Reassemble the frozen 06.09/06.10 inputs offline, without distributing count tables."""

import argparse
import hashlib
import io
import json
from pathlib import Path
import re
import sys
import zipfile


PACK = Path(__file__).resolve().parents[1] / "docs/tutorial/inputs/fus/fus-inputs-20261215.zip"
SHA256 = "46bc6d3ca71700315d42ea99a3e28af8d7ecb9b9c5ba9fb072ae4b05064f4d71"
BUNDLE = Path("artifacts/genomic-codon-profiles-20261211")
SOURCES = {
    "human": (9606, "https://www.kazusa.or.jp/codon/cgi-bin/showcodon.cgi?aa=1&species=9606"),
    "mouse": (10090, "https://www.kazusa.or.jp/codon/cgi-bin/showcodon.cgi?species=10090"),
}


def frozen_inputs(archive):
    if hashlib.sha256(archive).hexdigest() != SHA256:
        raise ValueError("FUS exercise ZIP checksum mismatch; use the pack from this checkout")
    with zipfile.ZipFile(io.BytesIO(archive)) as source:
        files = {name: source.read(name) for name in source.namelist()}
    hashes = {}
    for line in files["SHA256SUMS"].decode("ascii").splitlines():
        digest, name = line.split("  ./")
        hashes[name] = digest
    expected = set(hashes) - {f"kazusa-{species}-profile.json" for species in SOURCES}
    if set(files) != expected | {"SHA256SUMS"}:
        raise ValueError("Unexpected FUS input inventory")
    for name in expected:
        if hashlib.sha256(files[name]).hexdigest() != hashes[name]:
            raise ValueError(f"Checksum mismatch: {name}")
    return files, hashes


def profile(species, text):
    # Rendered tables contain either a frequency alone or extra amino-acid
    # and fraction columns. Only the integer in parentheses is evidence.
    counts = {}
    for codon, count in re.findall(
        r"\b([ACGU]{3})\s+(?:[A-Z*]\s+\d+\.\d+\s+)?\d+\.\d+\s*\(\s*(\d+)\s*\)", text
    ):
        key = codon.replace("U", "T")
        if key in counts:
            raise ValueError(f"Duplicate codon in {species} table")
        counts[key] = int(count)
    if len(counts) != 64:
        raise ValueError(f"Expected 64 codons in {species} table, found {len(counts)}")
    tax_id, url = SOURCES[species]
    record = {
        "schema": "gentle.codon_usage_profile.v1",
        "tax_id": tax_id,
        "compartment": "primary",
        "genetic_code_id": 1,
        "source": url,
        "version": "2026-12-11 rendered table capture, source release not supplied",
        "derivation": "Exact parenthesised integer counts from the pooled Kazusa GenBank CDS table, transcribed from the rendered page; U converted to T.",
        "counts": dict(sorted(counts.items())),
    }
    return (json.dumps(record, indent=2) + "\n").encode("utf-8")


def prepare(work, human, mouse):
    files, hashes = frozen_inputs(PACK.read_bytes())
    archived = len(hashes) - len(SOURCES)
    restored = []
    for species, path in (("human", human), ("mouse", mouse)):
        name = f"kazusa-{species}-profile.json"
        data = profile(species, path.read_text(encoding="utf-8"))
        if hashlib.sha256(data).hexdigest() != hashes[name]:
            raise ValueError(f"{species} counts do not match the frozen example; do not change the pin")
        files[name] = data
        restored.append(name)
    target = work / BUNDLE
    target.mkdir(parents=True, exist_ok=False)
    for name, data in files.items():
        (target / name).write_bytes(data)
    print(f"{archived} verified from archive + {len(restored)} restored by helper "
          f"and verified: {', '.join(restored)}", file=sys.stderr)
    return target


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for arg in ("work", "human", "mouse"):
        parser.add_argument(arg, type=Path)
    args = parser.parse_args()
    try:
        print(prepare(args.work, args.human, args.mouse))
    except (OSError, ValueError) as error:
        parser.error(str(error))
