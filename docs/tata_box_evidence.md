# Inspecting TATA-Box Evidence

Start in the DNA viewer's **TFBS scan > TATA-box evidence** window. Inspect
the loaded sequence or selection, click a result's coordinates to navigate,
and optionally **Add selected to DNA map**. Adding features is explicit and
undoable. Inspection and file reading run in the background. No EPD download
or external program is required for local annotations and predictions.
The command palette also exposes **TATA-box Evidence**; it opens the current
sequence's workspace, or queues it while the sequence loads.

## Three Different Questions

| Evidence | What it tells you | What it does not establish |
|---|---|---|
| Source annotation | The loaded source labels this exact feature `TATA_box` or `TATA_signal`; qualifiers are retained. | That the annotation was experimentally validated. |
| EPDnew classification | A promoter has an evidence-backed TSS and an explicit positive/negative computational TATA classification. | The exact motif interval, occupancy, or autonomous promoter function. |
| GENtle TBP prediction | An exact versioned TBP PFM scores this oriented sequence above the chosen threshold. | Experimental binding or transcription initiation. |

EPD's [published classification rule](https://epd.expasy.org/epd/EPDnew_select.php)
uses FindM near -28 +/-3 bp from the TSS. Its BED track describes the promoter,
not the TATA motif. GENtle therefore shows that evidence at the TSS, separately
from exact source/prediction intervals. It does not multiply overlapping evidence
into an uncalibrated confidence score.

## Local Inspection

In the shared Shell, after loading a sequence with id `promoter`:

```text
promoters tata-screen '{"seq_id":"promoter"}' --output tata-report.json
```

The default uses exact transcript 5-prime boundaries as candidate TSSs, retains
each transcript, and scans motif starts from -40 to -15 bp on its strand.
Partial transcript geometry is not silently interpreted as an exact TSS.
If the sequence has no transcript annotations, provide a measured or explicitly
assumed TSS. For a first transcribed base at position 101 on the forward strand:

```text
promoters tata-screen '{"seq_id":"promoter","additional_tss":[{"id":"my_TSS","position_0based":100,"reverse":false,"source":"user-supplied TSS; specify experiment or assumption"}]}'
```

For exploratory scanning without known TSS context:

```text
promoters tata-screen '{"seq_id":"promoter","scan_without_tss":true,"minimum_llr_bits":6.0}'
```

Short AT-rich motifs are common. A hit outside a credible promoter context is
particularly weak evidence. The score threshold is not a p-value. The default
is [JASPAR TBP MA0108.3](https://jaspar.elixir.no/matrix/MA0108.3/), a 7-base
matrix; its version and actual matrix-content hash travel with every report.

## Optional EPDnew Inputs

For human GRCh38, download both files explicitly from the same release. These
commands are preparation, not part of the read-only screen:

```sh
mkdir -p data/resources/epd
curl --fail --location https://epd.expasy.org/ftp/epdnew/H_sapiens/006/Hs_EPDnew_006_hg38.bed -o data/resources/epd/Hs_EPDnew_006_hg38.bed
curl --fail --location https://epd.expasy.org/ftp/epdnew/H_sapiens/006/db/promoter_motifs.txt -o data/resources/epd/promoter_motifs.txt
```

Supply this EPD object in a screen request, or paste it in the viewer's optional
EPD source section. The human template includes the [audited Human 006
pins](promoter_database_epdnew_006_p0.md#bezug-und-prüfsummen). Fill in the
empty `prepared_manifest_path` with the local `manifest.json` for the genome
from which you extracted the displayed locus, not the EPD folder:

```json
{
  "bed_path": "data/resources/epd/Hs_EPDnew_006_hg38.bed",
  "motifs_path": "data/resources/epd/promoter_motifs.txt",
  "assembly": "hg38",
  "taxon_id": 9606,
  "release": "006",
  "source_url": "https://epd.expasy.org/ftp/epdnew/H_sapiens/006/",
  "expected_bed_sha256": "sha256:3ecac81b26ed99cc4d91e84f9dedd123de250a42981920d8d065e09c2ca114f8",
  "expected_motifs_sha256": "sha256:1e7692f5368816e7e777e910a04065f02c6d4318be6f073c17c6bd20d3a628b0",
  "expected_bed_rows": 29598,
  "expected_motifs_rows": 29599,
  "prepared_manifest_path": "",
  "required": true
}
```

Refresh old templates rather than relabelling a file. The EPD declaration is
`hg38`; the project requires an independently verified GRCh38 extraction.
The [same checks as the promoter comparison](cli/promoters.md#compare-with-annotated-starts-in-a-loaded-locus)
bind the FASTA source, checksum, exact primary chromosome and oriented bases.
The motif count includes its header. Missing motif-table IDs remain unassessed.
With `required: false`, missing proof leaves local evidence available without
EPD-derived starts. A changed file that contradicts its pins fails inspection.
Review the new report before adding markers; materialization rechecks the files
and reference. For reference lookup without a project use **EPD promoters**.

The optional published-file parser check uses those same local downloads:

```sh
GENTLE_TEST_EPD_BED=data/resources/epd/Hs_EPDnew_006_hg38.bed \
GENTLE_TEST_EPD_MOTIFS=data/resources/epd/promoter_motifs.txt \
cargo test --locked --offline --lib tata_epd_published_files_opt_in -- --ignored
```

Ordinary runs ignore this test. An explicit run needs both variables and
checks the original bytes, row counts, classification IDs and starts on both
strands. This parser check is not a real-locus projection test.

## Keep And Reuse Results

`Copy report JSON` retains evidence, coordinates, model/file hashes, warnings
and the interpretation caveat. `Copy command` retains the exact input request.
To add selected rows headlessly, use:

```text
promoters tata-materialize @reviewed-tata-selection.json
```

The JSON object contains `screen` (the report's effective `request`),
`expected_report_sha256` (its `content_sha256`), and an explicit `row_ids` array.
This is a distinct mutation: changed sequence, annotations, anchor, EPD files,
model or parameters require another review. Added candidates keep their evidence
class and provenance as feature qualifiers and use the existing regulatory
feature layer in the DNA map. EPD classification markers remain labelled TSSs.

Direct CLI uses the same command following `gentle_cli --state PROJECT`.
MCP uses the advertised `op` tool with `ScreenTataBoxes` or
`MaterializeTataBoxFeatures`; normal tool confirmation still applies. JS, Lua,
Python and workflows accept these same operation JSON payloads, with no separate
scoring path in the adapters. The inner agent discovers them through capabilities
and the glossary. No existing reports or annotations are rewritten by inspection.
