"""Cache an explicitly selected local vendor catalog; never fetch or import a project."""

import argparse
import hashlib
import json
import os
from pathlib import Path, PureWindowsPath
import re
import tempfile
from urllib.parse import urlsplit


ROOT = Path(__file__).resolve().parents[1] / "assets/cache/plasmid-catalogs"
SNAPGENE = "https://www.snapgene.com/plasmids"
FORMATS = {".dna", ".gb", ".gbk", ".gbff", ".genbank", ".embl", ".emb"}
MAX_FILE = 32 * 1024 * 1024


def digest(data):
    return hashlib.sha256(data).hexdigest()


def read_bounded(path, limit):
    if not path.is_file() or path.stat().st_size > limit:
        raise ValueError(f"not a regular file within size limit: {path}")
    with path.open("rb") as stream:
        data = stream.read(limit + 1)
    if not data or len(data) > limit:
        raise ValueError(f"empty or oversized file: {path}")
    return data


def label(value):
    if not isinstance(value, str) or not value.strip() or not value.isprintable():
        raise ValueError(f"expected a nonempty label, got {value!r}")
    return value


def https(value):
    parts = urlsplit(label(value))
    if parts.scheme != "https" or not parts.hostname or parts.username is not None:
        raise ValueError("catalog provenance requires a public HTTPS URL without user info")
    return value


def publish(path, data):
    """Atomic no-clobber publication in a private, caller-owned cache."""
    path.parent.mkdir(parents=True, exist_ok=True)
    if not path.exists():
        out = tempfile.NamedTemporaryFile(dir=path.parent, delete=False)
        tmp = Path(out.name)
        try:
            with out:
                out.write(data)
                out.flush()
                os.fsync(out.fileno())
            try:
                os.link(tmp, path)
                return
            except FileExistsError:
                pass
        finally:
            tmp.unlink()
    if path.is_symlink() or read_bounded(path, len(data)) != data:
        raise ValueError(f"existing cache entry differs: {path}")


def stage(manifest, cache, vendor, catalog_url):
    base = manifest.resolve().parent
    raw = read_bounded(manifest, 8 * 1024 * 1024)
    rows = json.loads(raw)
    if not isinstance(rows, list) or not 1 <= len(rows) <= 5000:
        raise ValueError("expected 1..5000 selected records")
    snapshot = {"schema": "gentle.vendor_plasmid_catalog.v1", "vendor": label(vendor),
                "catalog_url": https(catalog_url), "manifest_sha256": digest(raw), "entries": []}
    seen = set()
    for row in rows:
        if not isinstance(row, dict):
            raise ValueError("expected a catalog record")
        # SnapGene selection manifests use setID/plasmidID/plasmidName.
        key = (label(row.get("collection", row.get("setID"))), label(row.get("id", row.get("plasmidID"))))
        if key in seen:
            raise ValueError(f"duplicate collection and id: {key}")
        seen.add(key)
        name = label(row.get("name", row.get("plasmidName")))
        page, url = https(row["page"]), https(row["url"])
        relative = label(row["file"])
        if PureWindowsPath(relative).anchor or "\\" in relative or ".." in Path(relative).parts:
            raise ValueError("file must be a relative path inside the manifest directory")
        source = (base / relative).resolve(strict=True)
        suffix = source.suffix.lower()
        if not source.is_relative_to(base) or suffix not in FORMATS:
            raise ValueError(f"unsupported file or outside manifest directory: {relative}")
        data = read_bounded(source, MAX_FILE)
        sha = digest(data)
        if row.get("sha256", sha) != sha or row.get("plasmidSize", len(data)) != len(data):
            raise ValueError(f"source hash or size mismatch: {relative}")
        obj = f"objects/{sha}{suffix}"
        publish(cache / obj, data)
        snapshot["entries"].append({"collection": key[0], "id": key[1], "name": name,
                                    "page": page, "url": url, "bytes": len(data),
                                    "sha256": sha, "object": obj})
    snapshot["entries"].sort(key=lambda row: (row["collection"], row["id"]))
    data = (json.dumps(snapshot, indent=2, sort_keys=True) + "\n").encode()
    path = cache / "snapshots" / (digest(data) + ".json")
    publish(path, data)  # Only the snapshot marks a complete selection.
    return path


def verify(path):
    data = read_bounded(path, 16 * 1024 * 1024)
    if path.name != digest(data) + ".json" or path.parent.name != "snapshots":
        raise ValueError("unexpected snapshot path or digest")
    snapshot = json.loads(data)
    if snapshot["schema"] != "gentle.vendor_plasmid_catalog.v1":
        raise ValueError("unknown snapshot format")
    for row in snapshot["entries"]:
        sha, obj = row["sha256"], row["object"]
        suffix = Path(obj).suffix
        if not re.fullmatch("[0-9a-f]{64}", sha) or suffix not in FORMATS or obj != f"objects/{sha}{suffix}":
            raise ValueError(f"invalid object key: {obj}")
        source = path.parent.parent / obj
        raw = read_bounded(source, MAX_FILE)
        if source.is_symlink() or digest(raw) != sha or len(raw) != row["bytes"]:
            raise ValueError(f"cached object failed verification: {obj}")
    return len(snapshot["entries"])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    subs = parser.add_subparsers(dest="action", required=True)
    add = subs.add_parser("stage")
    add.add_argument("manifest", type=Path)
    add.add_argument("--vendor", default="SnapGene")
    add.add_argument("--catalog-url", help="required for vendors other than SnapGene")
    add.add_argument("--cache", type=Path, default=ROOT)
    subs.add_parser("verify").add_argument("snapshot", type=Path)
    args = parser.parse_args()
    try:
        if args.action == "stage":
            url = args.catalog_url or (SNAPGENE if args.vendor == "SnapGene" else None)
            print(stage(args.manifest, args.cache, args.vendor, url))
        else:
            print(f"Verified {verify(args.snapshot)} catalog records")
    except (OSError, KeyError, TypeError, ValueError) as err:
        parser.exit(1, f"catalog cache: {err}\n")


if __name__ == "__main__":
    main()
