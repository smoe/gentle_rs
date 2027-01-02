## RNA Read Panel

<!-- manual-counterparts:start -->
Related CLI reference: [RNA Read Panel](../cli/rna-read-panel.md).
These topic links do not imply identical feature coverage across interfaces.
<!-- manual-counterparts:end -->

For an existing report see [Saved read ends and pileup](#saved-read-ends-and-pileup).

Prepare targeted RNA-read panels in **Genome > RNA Read Panel...**, also available
through the command palette and `ui open|focus|close rna-read-panel`. Refresh
loaded loci and stored gene sets, bind the target set to independently annotated gene groups, review exact identities
and provenance, and retain all annotated transcripts unless deliberately restricted.
Use Retrieve gene... for the existing prepared-reference import window; it does
not automatically download or select genes. Unknown provenance remains blank.
Use **Gene sets... > Resolve new set > Explicit members** to reuse the existing
gene-set model. Select that stored resolution and **Bind loaded gene-set members**;
exact stable IDs are required, unresolved or competing sources refuse binding.
Manual source choices remain available to resolve competing loaded views, not
to redefine the gene set by labels. Expanding the targets requires a new resolved
set, then a new panel version. The source fields describe the reference binding.
Build new panel saves the existing shared build request to a fresh panel file.
Open panel retains its original source rows; adding loci extends it after source
hash checks. Recompose all sources explicitly unlocks retained rows for editing
or removal. Neither action overwrites earlier panels or reinterprets old screens.
Workers use history-free project snapshots; other windows remain usable. If the
project changes during a successful save, the file is disclosed as an earlier
snapshot, not promoted as the current panel. Closing the editor is not cancellation
of an approved file write. These controls do not launch FASTQ screening.
Shared-agent screens/summary exports retain their bound external reports
without merging a private journal into the active project. Unrelated edits do
not invalidate published file-only evidence. A cancelled/control-error report
remains inspectable, not successful screening; late host cancellation does not
rewrite an engine-published outcome. Metadata inspection and marker cancellation
have independent bounded capacity.

The **Screen** page accepts explicit completed FASTQ/gzip files, per-file
sample/barcode/priming and checksum bindings, an inspected panel, policy and
fresh output/control paths. Selecting files does not process them. Review the
captured JSON before **Run reviewed screen (writes files)**; later edits require
new review. **Load request...** admits a metadata worker through independent
observation capacity without reading the file on the GUI thread or locking the
live project. It does not consume an execution slot or open referenced reads;
loaded panel pins require fresh inspection. Save typed requests and copy the
matching CLI command without screening. The **Runs** page shows cached shared-service receipts, file ordinal,
current-file reads and compressed decoder read-ahead, not a checksum verdict or
ETA. **Request cancellation** writes the shared request-bound marker; request
failure is distinct from worker cancellation. Closing the window does not cancel
approved work; project edits/replacement do not discard file-only outcomes.
Session-local receipts are not restart recovery. Reopen saved reports explicitly
after restarting. Native acceptance remains with Glen/CI; see the
[active implementation plan](../rna_panel_gui_processing_plan.md).

Agent Assistant **Stop** stops model generation, not a submitted screen.
Its pending-command **Cancel** requests same-process cooperative cancellation,
even for a raw request without `cancel_path`. RNA **Request cancellation** and
`panel-cancel` use the declared marker instead (required by native reviewed
runs); marker-write failures stay visible, with no silent service-cancel fallback.
Neither stopping the model nor replacing a project implicitly cancels an
artifact-only screen. A terminal published outcome cannot be relabelled later.

**Keep panel in project graph** retains a validated snapshot through the same
build operation. The main lineage graph and its SVG export show the target gene
set, panel gene/transcript counts, loaded source DNA relationships and any retained
parent-panel version. These are reference definitions, not read-support results.
Right-click the panel to **Open RNA Read Panel**, or double-click it; gene-set
nodes open the existing inspector. Save/reload preserves the snapshot even if
its external file moves; extension still requires that file and current sources.
Undo removes project registration, not the external panel file. Clearing the
checkbox makes a file-only build; CLI/agents control the same choice with
`register_in_project`.

The native **Inspect** page projects the shared panel, screen or summary record.
New panel previews warn about exact mature sequences shared across loci;
inspection lists their sequence hashes and all locus/member IDs. Check source
provenance: shared RNA can reflect duplicate annotation views or distinct genes.
This diagnostic does not block or merge otherwise independent loci. Missing
historical diagnostics are labelled unrecorded; only selected templates are
compared. Existing overlapping-source admission remains separate.
Published runs reopen with their exact result binding; saved-file inspection
after restart is explicit and does not invent a submitted-service receipt.
The view retains verified/missing file units, control diagnostics, sample
coverage, all class/member associations and non-claims. Nomination prefixes are
bounded and explicitly unverified. New screen inspection also projects optional
index/per-file work counters; missing historical profiles are unrecorded, not
zero. Summary sets show their optional sequence-sharing evidence, not an origin
assignment or explanation of read ambiguity. **Verify summary tables** is separate
bounded background work, not a FASTQ reread. Long count tables use virtualized rows.
Panel and summary inspection also show the engine's optional exon-based source-
overlap assessment, annotated antisense intervals/member IDs and conservative
mapping fallbacks. Legacy absence keeps the historical record-extent rule;
no adapter infers genomic strands or assigns a read's origin.
**Add screen to summary** or **Export > Add screen reports...** selects explicit
inputs. Review the summary request before **Export reviewed summary (writes
files)**; compatibility/deduplication remains engine-owned. Reopen the bound
summary and review its retained source hashes and partial coverage. Nothing is
automatically attached to the project graph.

**Prepare synthetic rehearsal... (writes files)** creates only a fresh synthetic
directory through the existing shared demo operation; it does not load a project
or run reads. The starter includes a resolved toy gene set for native preparation.
Use File > Open Project explicitly and follow the complete no-shell rehearsal
in tutorial 10.04. Capture/runtime/scientific acceptance remains Glen/CI work.

[Tutorial 10.04](../tutorial/10-04_targeted_nanopore_fastq_panel.md)
provides `panel-demo`, `panel-build`, `panel-screen`, `panel-show` and
`panel-cancel` routes for every stage. Export read-support summaries with
`rna-reads panel-export-summary REQUEST_JSON_OR_@FILE`, then reopen them using
`panel-show`. The tables retain class-bound partial co-nomination sets; their counts
are supporting reads, not molecule copies. Export requires write approval.
Use `panel-show SUMMARY_PATH --verify-artifacts` explicitly to verify the three
summary tables, not FASTQ/nomination sidecars. Default inspection is metadata-only.
Missing input/sample ledgers distinguish unassessed from zero. Byte progress
includes decoder read-ahead, not checksum success; no whole-read fit is inferred.
If a marker fails mid-run, the result warns and says `control_error`. Inspect
the diagnostic and verified/missing input ledger with `panel-show`; counts
from the unfinished unit are discarded. The agent must not describe that as
completed analysis or your authorized cancellation. A summary of preserved
units remains partial; fresh control/output paths require an explicit retry.
Use a disposable project before loading
the synthetic starter. Review writes and explicit sample/file bindings; live
model/GUI responsiveness and real-library calibration are not established by
the authored headless tests. For an initial long file, the terminal CLI is an
alternative that does not occupy a GUI command session.

### Saved Read Ends And Pileup

The **Exon-locus report** control inspects the new locus report through the same
service. Leave the model key blank for fixed genomic coordinates, or paste an
explicit saved model key for mature mRNA 5'-to-3' projection. Both annotation
strands, individual read/hypothesis geometry and assignment reasons share the
virtualized viewer. Paging/class filters retain original denominators. These
controls do not turn alignment direction into RNA origin; shared-exon evidence
remains ambiguous. Prepare build/export as exact typed drafts and approve writes
before I/O. Native scrolling/window acceptance remains pending, not implied by
headless fixtures. [Contract](../rna_read_end_metrics.md#exon-locus-and-coupled-transcript-projection).
The selected transcript track is above reads on either strand; genome tracks
merge matching annotation/transcript bindings across samples with all model keys
retained in details. Outside-window original A/T attachments are off-axis text,
not clamped symbols. Admitted/raw-only membership and alternative UTR counts are
explicit. A preferred model without junction support still has unresolved RNA
strand; a full-chain label is not a complete RNA/end claim.

The **Read ends / pileup** tab is the experimental saved-evidence viewer for
the shared `RnaReadEnds` operation. It starts with no transcript, sample or
report selected. Use the [synthetic 07.01 rehearsal](../tutorial/07-01_rna_read_batch_gene_support_cli.md)
first. Paste an explicit typed command draft, review source/gene/transcript and
ordered sample/file bindings, then approve the exact request before any write
or configured-tool execution. Draft parsing reads no files on the UI thread.
Changing a reviewed selection invalidates approval. The remaining file/config
bindings are edited in the JSON draft; no model is inferred from the active DNA.

Inspection takes the completed report's raw file binding. Apply sort/filter/page
choices through the shared engine and retain both original denominators above
the virtualized rows. Every optimal hypothesis remains a stacked sublane;
hover gives saved row/QNAME/RG/flag/candidate provenance. Separate UTR5, UTR3,
length, clip, A/T and signal-estimate toggles are display choices in the hashed
view spec, not a biological score or a change in censoring. Advanced enumerated
filters can be supplied in an explicit inspect command; Clear all filters
removes them deliberately. Exports reuse the same engine page and SVG renderer.
The genomic axis always runs biologically from mRNA 5' on the left to 3' on the
right, also for minus-strand transcripts. Same-direction lanes are above the
divider, opposite below; conflicting hypotheses or original sequences remain
in **Alternatives**. This is not pore direction. Supply optional hash-bound
`original_bases` in the reviewed build draft to enable literal A/T evidence;
missing bases stay unavailable. A is magenta, T turquoise (`12A`, `18T`); hollow
means not fully aligned. Original-query coordinates and partial alignment remain
in the saved evidence. Internal runs are marked nonterminal. Unfiltered per-unit
counters above the lanes remain unchanged by filters or page size. See the
[input/interpretation contract](../rna_read_end_metrics.md#original-bases-and-oriented-single-read-lanes).
No physical tail length or complete-transcript claim follows from these marks.
Long labels/statuses wrap onto additional lines. Virtual lanes use cached
renderer heights rather than squeezing the text into a fixed-height image;
export page-height/pixel caps still apply, so reduce the explicit page size if
needed. Neither wrapping nor paging changes the original denominators.

Jobs use the existing managed service without a live-project commit. A stop
request is cooperative, not confirmed termination; await the job receipt. Pure
projection/coverage/pileup work has periodic cancellation hooks; rendering/font
conversion is checked before/after its bounded call, not preempted inside the
converter. Successful external reports survive a late host cancel, while an
export receipt does not replace the inspected pileup binding. Native Linux/
macOS/Windows usability, save/reopen, large-lane responsiveness and handle closure
remain unverified at this source. No screenshots or biological approval are implied.

<!-- manual-page-nav:start -->

---

[GUI Manual](../gui.md) | [Previous: TSS / Regulatory DNA Display](tss--regulatory-dna-display.md) | [Next: RNA-Binding Protein Evidence](rna-binding-protein-evidence.md)
<!-- manual-page-nav:end -->
