"""Offline tests with invented catalog metadata and opaque, synthetic file bytes."""

import json
from pathlib import Path
import tempfile
import unittest

from scripts.plasmid_catalog_cache import SNAPGENE, stage, verify


class CatalogTests(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.root = Path(temp.name)
        self.cache = self.root / "cache"
        self.source = self.root / "source"
        self.source.mkdir()
        self.manifest = self.source / "manifest.json"
        self.row = dict(plasmidID="toy-A", setID="examples", plasmidName="Toy A",
                        file="a.dna", page="https://example.org/a", url="https://example.org/a.dna")
        (self.source / "a.dna").write_bytes(b"synthetic version 1")

    def stage(self, *rows):
        self.manifest.write_text(json.dumps(rows), encoding="utf-8")
        return stage(self.manifest, self.cache, "Example", SNAPGENE)

    def test_snapshot_reuse_change_and_corruption(self):
        one = self.stage(self.row)
        self.assertEqual(self.stage(self.row), one)
        self.assertEqual(verify(one), 1)
        (self.source / "a.dna").write_bytes(b"synthetic version 2")
        two = self.stage(self.row)
        self.assertNotEqual(one, two)
        self.assertEqual(verify(one), 1)
        obj = self.cache / json.loads(two.read_bytes())["entries"][0]["object"]
        obj.write_bytes(b"corrupt")
        with self.assertRaises(ValueError):
            verify(two)
        with self.assertRaises(ValueError):
            self.stage(self.row)
        self.assertEqual(obj.read_bytes(), b"corrupt")

    def test_shared_blob_for_distinct_entries(self):
        other = dict(collection="generic", id="other", name="Other", file="a.dna",
                     url=self.row["url"], page=self.row["page"])
        snapshot = self.stage(self.row, other)
        self.assertEqual(verify(snapshot), 2)
        self.assertEqual(len(list((self.cache / "objects").iterdir())), 1)

    def test_invalid_input_never_publishes_a_snapshot(self):
        for rows in [(self.row, self.row), (dict(self.row, file="../outside.dna"),),
                     (dict(self.row, file="C:/outside.dna"),), (dict(self.row, sha256="wrong"),),
                     (dict(self.row, plasmidSize=0),), (dict(self.row, page="file:///tmp/x"),)]:
            with self.subTest(rows=rows), self.assertRaises(ValueError):
                self.stage(*rows)
            self.assertFalse((self.cache / "snapshots").exists())
