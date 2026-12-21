# Project and Sequence State

<!-- manual-counterparts:start -->
Related GUI reference: [Engine Ops State Persistence](../gui/engine-ops-state-persistence.md) | [Loading and creating sequences](../gui/loading-and-creating-sequences.md).
These topic links do not imply identical feature coverage across interfaces.
<!-- manual-counterparts:end -->

`state-summary` output includes:

- sequences
- containers
  - each container row now includes `declared_contents_exclusive`
- display visibility flags

Project aliases:

- `save-project PATH` aliases `export-state PATH`
- `load-project PATH` aliases `import-state PATH`

### Search the loaded project

```bash
gentle_cli --state project.gentle.json op '{"SearchProject":{"request":{"action":"search","query":"demo","kind":"feature"}}}'
```

Omit `kind` to search all four types: `sequence`, `feature`, `primer` and
`report`. Copy the exact `target` from a hit into
`SearchProject.request: {"action":"inspect","target":...}` to read that record.
Both actions return `result.project_search`. The same payload works in the
generic MCP `op` tool with its normal host confirmation. No project save or
folder scan is performed. See the [search contract](../protocol.md#loaded-project-search).

### Select records from a sequence file

Use `sequence-file preview` to list the records in a local SnapGene DNA,
GenBank, EMBL or nucleotide FASTA file. To share the second record, even if
its name repeats, use `sequence-file export` with its one-based
`record_number` and the exact `result.sequence_file_records_preview.source_sha256`
from the first command. Replace the quoted placeholder, keeping the
`sha256:` prefix.

```bash
gentle_cli sequence-file preview collection.gb
gentle_cli sequence-file export collection.gb --record 2 --expected-sha256 'sha256:<from preview>' --output second.svg
gentle_cli sequence-file export collection.gb --record 2 --expected-sha256 'sha256:<from preview>' --output second.embl
```

The output extension selects the full linear or circular map (`.svg`),
GenBank (`.gb`, `.gbk`, `.genbank`) or EMBL (`.embl`, `.emb`). Use a new
path. A changed input requires a fresh preview. Neither command imports a
sequence or saves a project. See the [export receipt and MCP payload](../protocol.md#selected-sequence-file-records).

To **import** records into a project instead:

```bash
gentle_cli --state project.gentle.json op '{"PreviewSequenceFileRecords":{"path":"collection.gb"}}'
gentle_cli --state project.gentle.json op '{"ImportSequenceFileRecords":{"request":{"path":"collection.gb","expected_sha256":"sha256:<from preview>","record_numbers":[1,3]}}}'
```

The preview returns `result.sequence_file_records_preview` without saving the
project. Use its exact `source_sha256` for `expected_sha256`. Records are
identified by one-based position, not name. The import returns
`result.created_seq_ids`; it changes the project but not the input file.
Both payloads work via the generic MCP `op` tool with host confirmation.

### Restriction enzyme display sets

Save named REBASE lists in a project for maps and SVGs, not for analysis.
For example, to share a map with a short list of labels:

```bash
gentle_cli --state project.gentle.json enzyme-sets create "Lab map" --enzymes EcoRI,BamHI
gentle_cli --state project.gentle.json enzyme-sets select "Lab map"
gentle_cli --state project.gentle.json enzyme-sets list
gentle_cli --state project.gentle.json enzyme-sets edit "Lab map" --rename "Figure 1" --enzymes EcoRI,HindIII
gentle_cli --state project.gentle.json enzyme-sets export figures.json
gentle_cli --state other.gentle.json enzyme-sets import figures.json
```

For an unsaved sequence use `sequence-file preview` as above, then:

```bash
gentle_cli --state project.gentle.json sequence-file export collection.gb --record 2 --expected-sha256 'sha256:<from preview>' --output figure.svg --enzyme-set "Figure 1"
```

Without `--enzyme-set` the file preview SVG has no cut layer, even when a
project set is active. The option is SVG-only. The ordinary project map
uses the active set in preferred modes. `enzyme-sets custom --enzymes EcoRI`
uses an unnamed map list; `enzyme-sets reset` restores inheritance.
`enzyme-sets delete "Figure 1"` deletes the set, not any catalog entry.
See the [portable JSON and MCP contract](../protocol.md#restriction-enzyme-display-sets).

### Unavailable Candidate Sidecars

A permissive load can open unaffected sequences when a candidate sidecar is
missing or malformed. Its original reference and structured
`candidate_sets_load_warning` remain available in project metadata; this is not
an empty candidate collection. Candidate commands and project Save/Save As,
including implicit CLI/MCP saves, refuse with `candidate_store_unavailable`.
The saver creates no staging/output directories and does not replace the project
or remove its sidecars on this refusal. A command may already have changed its
transient engine or written a separate approved artifact; this is not rollback.
One-shot CLI/MCP errors explain that transient changes are discarded when the
invocation ends, while separately written files remain.

Restore the original dependency or intact project/sidecar backup and reopen.
Old warning-only states cannot recover a lost reference by guessing a filename.
There is no automatic repair/discard command. `state-summary` and unaffected
inspection remain available. Strict-load opt-in retains its existing hydration
errors; unknown-schema and old warning-only projects remain loadable, but
candidate use and saving stay blocked. No new count validation is implied.


- Shared shell:
  - Commands:
    - `containers set-exclusive CONTAINER_ID true|false`
    - `load-project PATH`
    - `save-project PATH`
    - `sequence create --sequence-text DNA [--output-id ID] [--name TEXT] [--topology linear|circular]`
      - creates a persistent project sequence from inline bases so an
        Agent Assistant or external agent can promote a paper/vendor/database
        sequence into the same state used by GUI, GUI Shell, and later commands

<!-- manual-page-nav:start -->

---

[CLI Manual](../cli.md) | [Previous: Error Behavior](errors.md) | [Next: Collections](collections.md)
<!-- manual-page-nav:end -->
