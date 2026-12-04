# Local vendor plasmid catalogs

Use the [SnapGene plasmid collection](https://www.snapgene.com/plasmids) or
another vendor's catalog to select the records you need. The cache stages
already-downloaded files; it does not crawl a site, contact a vendor, or import
anything into GENtle. Keep vendor files local unless you have permission to
redistribute them.

From the GENtle checkout:

```sh
python3 scripts/plasmid_catalog_cache.py stage /path/to/selection/manifest.json
python3 scripts/plasmid_catalog_cache.py verify /path/printed/by/stage.json
```

The manifest is a JSON array with one record per selected file. SnapGene
selections can use `setID`, `plasmidID`, `plasmidName`, `file`, `page`, `url`
and optional `plasmidSize`. For another provider, pass `--vendor NAME
--catalog-url HTTPS_URL` and use `collection`, `id`, `name`, `file`, `page`
and `url`. Use a file path relative to the manifest. The two URLs document the
record page and file source. Include `sha256` when you have an independently
verified digest; otherwise the recorded hash identifies the local bytes, not
their authenticity.

The default cache is the git-ignored `assets/cache/plasmid-catalogs/`; use
`--cache DIR` to choose another private directory. Each snapshot preserves the
vendor, source URLs, input manifest digest, and the size and SHA-256 of each
original file. The `object` field locates the file relative to the cache root.
Identical files share storage. Changed bytes produce a new snapshot without
replacing the old one; an incomplete run never publishes a partial snapshot.

Use **File > Preview Sequence File...** on an object for read-only inspection.
Use **File > Open Sequence...** separately to add it to a project.

## SnapGene import verification, 2026-12-04

The 20-file lecture selection produced snapshot
`611a9b7d3b4fc90c05193174cffbb9b5d1c142e80ae22c55e9622494d0ded977`.
All source file hashes matched the prior import TSV. Each original went
through `gentle_cli`'s normal `LoadFile` operation into a fresh state before
and after the reader fix. The complete base strings, topology, and all 238
original features (name, type, strand and positions) matched the source
packets. The 16 unaffected feature lists also matched the old imports exactly.

| Map | Before | After |
|---|---:|---:|
| pGL3-Basic | 15 | 12 |
| pGL3-Control | 17 | 14 |
| pETDuet-1 | 28 | 24 |
| pGEX-4T-1 | 15 | 13 |
| All 20 files | 262 | 250 |

The 250 features comprise 238 original features and 12 distinct imported primer
sites. pGL3-Basic (file SHA-256
`a10ebb51b6b9032257f2dccc07eb5c7955f2c5620fd138db139ca5e4840f0b04`) retains
nine original features plus RVprimer3 at 4760..4779 (+), RVprimer4 at
2061..2080 (-), and GLprimer2 at 89..111 (-), each once. Positions are
1-based and inclusive. This verifies the imported records, not a native GUI
screenshot or a change to the original vendor files.
