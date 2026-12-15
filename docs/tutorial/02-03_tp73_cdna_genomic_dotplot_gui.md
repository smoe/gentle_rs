# Retrieve a cDNA and Compare It Against the Genomic Sequence (Dotplot Tutorial)

> Type: `GUI walkthrough`
> Status: `manual`
> Drift note: this page is screenshot-backed and useful for visual onboarding,
> but it is more exposed to GUI layout drift than generated tutorial chapters.

This tutorial shows a practical and biologically meaningful comparison:

1. fetch one TP73 cDNA sequence,
2. retrieve TP73 genomic context,
3. compare cDNA (query) against genomic DNA (reference) in the Dotplot map.

## Goal

Use this pair:

- cDNA/query: `NM_001126241.3`
- genomic/reference: TP73 locus extracted from `Human GRCh38 Ensembl 116`

This gives an exon-vs-intron-aware view where cDNA blocks align to genomic exon
regions.

## Quick Path (Minimal Controls)

Use this first; only tune parameters if needed:

1. Fetch cDNA (`NM_001126241.3`) as `tp73_cdna`
2. Retrieve genomic TP73 locus as `tp73_genomic`
3. Open sequence window for `tp73_cdna`
4. Switch primary map mode to `Dotplot map`
5. Set `Mode=pair_forward` and `reference_seq_id=tp73_genomic`
6. Click `Compute dotplot`

Default behavior now aims at a full first picture:

- `half_window_bp`: auto-filled to the larger query/reference length
- `word`: default `7`
- `step`: default `1`
- `mismatches`: default `0` (exact-seed baseline)

## The Same Operation Through Three Interfaces

Keep these routes together when adapting the example. They all reach the same
engine-owned dotplot operation; only the way you express the request changes.

**GUI:** follow the five steps below.

**CLI (terminal):** after both sequences are loaded in the CLI's state, run:

```bash
gentle_cli shell 'dotplot compute tp73_cdna --reference-seq tp73_genomic --mode pair_forward --word-size 7 --step 1 --max-mismatches 0 --id tp73_cdna_vs_genomic_dotplot'
gentle_cli shell 'dotplot show tp73_cdna_vs_genomic_dotplot'
```

**GUI Shell:** to work on the currently open GUI project, use the commands
inside the quotes, without `gentle_cli shell` or the outer quotes. Terminal
commands use `.gentle_state.json` by default; pass `--project PATH` to work on
a saved project instead. A separate CLI does not inherit unsaved GUI state.

**Ask the inner agent:**

> I have `tp73_cdna` and `tp73_genomic` loaded. Propose the exact GENtle
> command for a forward pairwise dotplot with word size 7, step 1 and no seed
> mismatches. Tell me what result I should expect and what would make the plot
> inconclusive. Do not execute it until I approve.

From a source checkout, replace `gentle_cli` with
`cargo run --bin gentle_cli --`. Fetching the accession and preparing the
reference require network access; the dotplot itself is local once both
sequences are loaded.

### Outer agent (MCP or ClawBio/OpenClaw)

An outer agent does not inherit the open GUI project, its unsaved sequences,
or an implicit genome cache. Give it the canonical workflow, a disposable
state path, and the repository-relative catalog/cache inputs. Ask it to report
network and reference-preparation prerequisites before running:

> Use GENtle's `gentle-cloning` skill to replay
> `docs/examples/workflows/tp73_cdna_genomic_dotplot_online.json` against a new
> disposable state. First report the accession, genome catalog/cache, network
> requirement, output IDs and expected dotplot artifact. Do not infer either
> sequence from an open GUI. Return the structured operation results, retained
> artifact and reproducibility receipt, and stop if the pinned reference cannot
> be prepared.

Equivalent direct wrapper request:

```json
{
  "schema": "gentle.clawbio_skill_request.v1",
  "mode": "workflow",
  "state_path": "/tmp/gentle-tp73-cdna-genomic-dotplot.state.json",
  "workflow_path": "docs/examples/workflows/tp73_cdna_genomic_dotplot_online.json",
  "timeout_secs": 1800
}
```

Direct structured invocation is explicit execution. If a conversational agent
delegates a networked or state-changing route, preserve that route's
proposal/approval boundary instead of treating this example as blanket
permission.

## GUI Workflow

Initial state:

![Main window start](../screenshots/tutorial_cdna_genomic_01_main_start.png)
*Figure 1. Main window before starting the cDNA-vs-genomic tutorial.*

### Step 1: Fetch TP73 cDNA (query)

1. Open `File -> Fetch GenBank Accession...`
2. Accession: `NM_001126241.3`
3. `as_id`: `tp73_cdna`
4. Click `Fetch and Import`

![Fetch cDNA dialog](../screenshots/tutorial_cdna_genomic_02_fetch_cdna_dialog.png)
*Figure 2. GenBank fetch dialog for the TP73 cDNA accession.*

### Step 2: Prepare and retrieve TP73 genomic context (reference)

1. Open `Genome -> Prepare Reference Genome...`
2. Select `Human GRCh38 Ensembl 116`
3. Click `Prepare`
4. Open `File -> Retrieve Genomic Sequence...`
5. Gene query: `TP73`
6. Occurrence: `1`
7. Output ID: `tp73_genomic`
8. Click `Retrieve`

![Prepare/Retrieve genome dialog](../screenshots/tutorial_cdna_genomic_03_prepare_genome_dialog.png)
*Figure 3. Reference-genome preparation/retrieval dialog used to extract the TP73 genomic locus.*

![Retrieve TP73 genomic dialog](../screenshots/tutorial_cdna_genomic_04_retrieve_tp73_genomic_dialog.png)
*Figure 4. Retrieve Genomic Sequence dialog with TP73 query and output ID prefilled.*

![Sequences loaded in lineage](../screenshots/tutorial_cdna_genomic_05_sequences_loaded.png)
*Figure 5. Main lineage view after both `tp73_cdna` and `tp73_genomic` are loaded.*

### Step 3: Open query sequence window (cDNA view) and switch to Dotplot map

1. Open sequence window for `tp73_cdna`
2. Verify the cDNA is visible in the standard sequence/DNA map view
3. Switch primary map mode to `Dotplot map`

![cDNA sequence window](../screenshots/tutorial_cdna_genomic_06_cdna_sequence_window.png)
*Figure 6. `tp73_cdna` sequence window before switching to dotplot mode.*

### Step 4: Configure pairwise dotplot

Set only the required controls first:

1. `Mode`: `pair_forward`
2. `reference_seq_id`: `tp73_genomic`
3. Keep `ref_start` / `ref_end` empty for first pass
4. Keep or set:
   - `word <= 7` (recommended start: `7`, or `6` for higher sensitivity)
   - `step = 1`
   - `mismatches = 0`
5. Click `Compute dotplot`

If the first pass is sparse/noisy, tune in this order:

1. Click `Auto contrast`
2. Keep `mismatches=0`, reduce `word` (for example `7 -> 6`)
3. Keep `step=1` where feasible for exon-stripe continuity
4. If you entered explicit `ref_start/ref_end`, click `Fit ref span to hits`, then recompute

![Dotplot workspace (TP73 cDNA vs genomic)](../screenshots/tutorial_cdna_genomic_07_dotplot_window.png)
*Figure 7. Dotplot workspace showing a successful TP73 cDNA-vs-genomic map with high-sensitivity settings (`word<=7`, `step=1`, `mismatches=0`).*

![Pair-forward dotplot result](../screenshots/tutorial_cdna_genomic_08_pair_forward_result.png)
*Figure 8. Pair-forward result highlighting exon-aligned block structure for TP73 cDNA versus genomic reference.*

### Step 5: Graphical inspection

What to expect in cDNA-vs-genomic mode:

- cDNA exons appear as separated diagonal blocks on genomic coordinates.
- Gaps between blocks correspond to intronic distances in genomic space.
- Strong continuous diagonal across the full range is not expected for
  spliced cDNA vs unspliced genomic reference.

Interaction notes:

- Hover shows `x(query)` and `y(reference)` coordinates.
- Click locks crosshair.
- In pair mode, selection sync is from the query/x axis.
- Right-click clears crosshair.

### Interpretation Card (Quick Read)

- Expected positive-control pattern:
  - separated forward-diagonal blocks corresponding to exon-aligned cDNA matches
  - non-matching gaps between blocks correspond to intronic genomic distances
- Sparse/noisy map usually means sensitivity is too low for this span:
  - increase seed sensitivity first (`word <= 7`)
  - keep dense sampling (`step = 1`)
  - keep exact seeds first (`mismatches = 0`)
- Recovery baseline for this TP73 route:
  - `mode = pair_forward`
  - `word = 7` (or `6` if needed)
  - `step = 1`
  - `mismatches = 0`
  - default includes automatic reference-span fitting when `ref_start/ref_end` are left empty

### Step 5b: Confirm analysis artifact in lineage

1. Return to the main lineage window.
2. Confirm the computed dotplot appears as an analysis node.
3. Open/select that node to revisit the same artifact context.

![Dotplot stored as lineage node](../screenshots/tutorial_cdna_genomic_09_dotplot_as_node.png)
*Figure 9. Dotplot artifact represented as an analysis node in the main lineage view.*

### Step 6: Optional orientation sanity check

Set mode to `pair_reverse_complement` and recompute.

For a same-orientation mapping, this usually weakens or removes the main
forward block structure.

## Equivalent CLI Commands

Canonical reusable workflow source:

- `docs/examples/workflows/tp73_cdna_genomic_dotplot_online.json`

Run the same end-to-end route as one canonical workflow:

```bash
cargo run --bin gentle_cli -- workflow @docs/examples/workflows/tp73_cdna_genomic_dotplot_online.json
```

Fetch cDNA:

```bash
cargo run --bin gentle_cli -- shell 'genbank fetch NM_001126241.3 --as-id tp73_cdna'
```

Prepare genome and retrieve TP73 genomic locus:

```bash
cargo run --bin gentle_cli -- genomes prepare "Human GRCh38 Ensembl 116" --catalog assets/genomes.json --cache-dir data/genomes
cargo run --bin gentle_cli -- genomes extract-gene "Human GRCh38 Ensembl 116" TP73 --occurrence 1 --output-id tp73_genomic --catalog assets/genomes.json --cache-dir data/genomes
```

Compute pairwise dotplot (baseline practical pass):

```bash
cargo run --bin gentle_cli -- shell 'dotplot compute tp73_cdna --reference-seq tp73_genomic --mode pair_forward --word-size 7 --step 1 --max-mismatches 0 --id tp73_cdna_vs_genomic'
```

Inspect result:

```bash
cargo run --bin gentle_cli -- shell 'dotplot show tp73_cdna_vs_genomic'
```

## Try a scored alignment instead of a dotplot

A dotplot locates similar stretches. To see which residues line up, try this
small example in the GUI shell or after `gentle_cli`. No project sequences or
network connection are needed. Both DNA strings are invented for this exercise.

```text
align compute --comparison translated-dna --query-sequence-text TTCCAT --query-frame -1 --target-sequence-text ATGGAG --target-frame 1
```

Look under `alignment.residue_alignment`: both rows read `ME`. Reversing
and complementing the query gives `ATGGAA`; its last codon and the target's
`GAG` both encode E. The CIGAR is `2=` (two residues), but the aligned
interval on each DNA input is `[0,6)` (six bases). The frames are supplied,
not inferred. For two already translated proteins, choose `--comparison protein`
instead. A positive substitution score does not necessarily mean identity.

The [same example as an operation](inputs/synthetic_translated_alignment.json)
is runnable via [MCP, JavaScript, Lua and Python](../agent_interface.md#pairwise-alignment).

## Notes

- Pair modes require `reference_seq_id`.
- If `ref_start` / `ref_end` are omitted, compute starts with full reference
  span and then auto-fits to the hit envelope (+padding) with one recompute.
- Default `half_window_bp` is auto-filled from the larger sequence length to
  show the full context on first compute.
- Refine `word`/`step` only when needed.

## Screenshot Coverage and Provenance

The nine captures below are public TP73/GRCh38 teaching images from
2026-03-20. They remain useful for orientation and interpretation, but they
predate the repository's current checksum-bound screenshot evidence format and
do not identify an exact display-binary revision. Treat them as **legacy manual
evidence**, not as current automated GUI acceptance. The canonical workflow is
the executable parity contract; a future native recapture should retain these
same teaching checkpoints with hashes and semantic snapshots.

Available, embedded, and now declared in the tutorial catalog:

- `docs/screenshots/tutorial_cdna_genomic_01_main_start.png`
- `docs/screenshots/tutorial_cdna_genomic_02_fetch_cdna_dialog.png`
- `docs/screenshots/tutorial_cdna_genomic_03_prepare_genome_dialog.png`
- `docs/screenshots/tutorial_cdna_genomic_04_retrieve_tp73_genomic_dialog.png`
- `docs/screenshots/tutorial_cdna_genomic_05_sequences_loaded.png`
- `docs/screenshots/tutorial_cdna_genomic_06_cdna_sequence_window.png`
- `docs/screenshots/tutorial_cdna_genomic_07_dotplot_window.png`
- `docs/screenshots/tutorial_cdna_genomic_08_pair_forward_result.png`
- `docs/screenshots/tutorial_cdna_genomic_09_dotplot_as_node.png`

Optional additions (not required for this template):

1. `docs/screenshots/tutorial_cdna_genomic_10_dotplot_fit_ref_span.png`
   - Could illustrate manual refit only when explicit reference spans are set.
2. `docs/screenshots/tutorial_cdna_genomic_11_dotplot_reverse_complement_check.png`
   - Could illustrate an optional `pair_reverse_complement` orientation sanity check.

## Feedback

If this tutorial is confusing, execution-stale, biologically suspect, or missing a useful figure, please open the matching tutorial issue template and include the context copied from GENtle Help -> Tutorial -> Copy Feedback Context.

- Tutorial title:
- Tutorial/chapter id:
- Step reached:
- Expected vs. actual:
- Interface used: GUI / CLI / Agent Assistant / ClawBio

Paste the Tutorial feedback context here:

```text

```
