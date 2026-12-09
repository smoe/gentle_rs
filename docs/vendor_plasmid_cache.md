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

## Suggest Catalog Annotations

In a DNA window, open **Sequence Tools > Suggest catalog annotations...** and
select one of the checksum-named JSON files in `snapshots/`. **Scan cache
snapshot** verifies the snapshot and every selected object before using its
annotations. It never contacts vendor URLs or imports the reference sequences
into the project.

Headless clients can request the same calculation using generic `op` with
`{"SuggestVendorPlasmidAnnotations":{"seq_id":"plasmid","snapshot_path":"<cache>/snapshots/<sha256>.json"}}`.
The result is `OpResult.vendor_annotation_review`, schema
`gentle.vendor_annotation_review.v1`; proposal intervals are zero-based and
end-exclusive. Host approval must precede the local file read, and a successful
scan does not write or reconcile the project.

The engine searches both strands for unique exact matches to local feature
intervals with at least 12 unambiguous bases. Repeats, orientation ambiguity
and conflicting annotations are counted, not resolved by choosing a winner.
It also withholds compound and origin-spanning features, and never turns a
primer-binding annotation into an oligo. An existing feature of the same type,
strand and coordinates is left alone. Review is bounded to 32 references,
16 MiB of object bytes, 512 source features and 200,000 bases per record.

Review the type, interval, strand and source of each proposed annotation.
The swatch previews GENtle's map color, not the original vendor's styling.
An explicit `regulatory_class` is shown and copied if the nonempty source
claims agree. If they disagree, the row says so and leaves the class unset;
it can still be adopted without that class. GENtle does not infer a class
from a label or color.
Check the rows to add, or use **Select all proposals** after reviewing the
list. **Already present: leave unchanged** shows matching project annotations
separately. **Add selected annotations** adds the batch in one undoable step;
no existing records are replaced. Adopted records retain the source feature
type (which drives GENtle's map color), label and hash provenance.
After a successful apply, the dialog lists the rows added in that batch
separately from the matching project annotations it left unchanged.

Headless clients use `op` with `ApplyVendorPlasmidAnnotations` and a
`request`: `seq_id`, `snapshot_path`, `expected_snapshot_sha256`,
`expected_target_sha256`, `expected_annotation_sha256`, `expected_review_sha256`, and the
zero-based `selected_indices` into the review's `proposals` table. Copy
the expected hashes from `snapshot_sha256`, `target_sha256` and
`annotation_sha256` and `review_sha256` in the review. The operation re-verifies the snapshot
and its objects and checks that target bases, topology and feature table
still match, then checks the reviewed proposals' digest. Legacy requests
without `expected_review_sha256` remain valid only when none of the selected
rows carries a regulatory class or a class conflict. Duplicate or out-of-range
indices reject the entire batch.
The result reports `added_proposal_indices` and the distinct
`existing_matches` left unchanged. `already_annotated` retains its existing
count of matching source features, which may exceed the distinct count.

Scan again after applying a batch or changing the target. Matching sequence
supports annotation transfer; it does not demonstrate feature function.

### Local GenBank and EMBL references

The same dialog also accepts an explicit GenBank or EMBL file. Click **List
reference records**, then **Scan selected record**. With more than one record
the selection starts empty: choose a one-based record number before scanning.
Names and accessions may repeat; the displayed number identifies the record's
position in the file. Only that record supplies annotations. No reference
sequence is added to the project.

The same exact-match, existing-feature and batch-adoption rules apply. Local
files must be regular non-symlink files of at most 2 MiB. The reader permits
up to 256 records, each with at most 200,000 bases and 512 features. It requires
a complete, valid file even if only one record will be used. The recorded
provenance is the hash of the exact source bytes plus the record number.

For automation, use `PreviewSequenceFileRecords` to enumerate the file and
obtain `source_sha256`. Then use generic `op` with
`{"ReviewLocalAnnotationReference":{"seq_id":"plasmid","reference":{"path":"reference.gb","expected_sha256":"sha256:...","record_number":2}}}`.
Omitting `record_number` is allowed only for a single-record file. The result
is `result.local_annotation_review` (`gentle.local_annotation_review.v1`).

Use `ApplyLocalReferenceAnnotations` with a `request` containing `seq_id`, the
same `reference`, and the reviewed `selected_indices` (zero-based positions in
`proposals`). Copy `target_sha256`, `annotation_sha256`, and `review_sha256`
from the review into `expected_target_sha256`, `expected_annotation_sha256`,
and `expected_review_sha256`. Switching to another record in the same file
requires a new review. A change to the file bytes, target or reviewed record
rejects the whole batch. Generic MCP `op` retains its confirmation requirement.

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
