# Redesign a synthetic coding insert: remove a motif and control GC

If the redesigned insert is one component of a target that does not yet have
complete parent DNA, first state its role and fixed constraints in
[03.12 Design From a Desired Construct Cartoon](./03-12_desired_construct_cartoon.md).
The target cartoon can retain an exact insert or a semantic/unknown component;
this tutorial supplies an explicit sequence-design operation only for the
small exact coding example below.

Can you change a coding DNA sequence without changing its protein, while removing
an unwanted recognition sequence and controlling both overall and local GC?
This ten-minute exercise makes every change small enough to check by eye.

The input is a **hand-crafted synthetic example**, not TP73, PATZ1 or another
natural gene. Its 12 bases encode MFK (methionine, phenylalanine, lysine), followed
by a stop codon. The unusual GC limits are teaching values, **not recommended
thresholds for expression or synthesis**. This experimental feature is outside
the `.12` release gate and does not claim full DNA Chisel compatibility.

## Before you start

Use a new, disposable GENtle project or a new working folder for the CLI.
No genome, JASPAR database, network access or inner agent is needed. The current
GUI route is **Shell / Agent Assistant**, not a dedicated optimization editor.

Open the [committed request](inputs/synthetic_sequence_design.json) and place a
working copy called `request.json` in your tutorial folder. Run the commands
from that folder, or replace file arguments with quoted absolute paths.
For GUI-hosted window-opening commands, use **Agent Assistant**; the DNA viewer's
sequence-local Shell and a headless CLI return an unapplied UI intent instead.
Keep one GUI Shell session open for the later undo/redo exercise.

## 1. Understand the input and the constraints

```text
Input:     ATG TTT AAA TAA
Protein:    M   F   K  stop
Expected:  ATG TTT AAG TAA
```

The synonymous choices here are `TTT/TTC` for F and `AAA/AAG` for K.
GENtle freezes the ATG start and the original stop codon, as well as any flanks
or explicitly protected bases. The CDS is `[0,12)`: zero-based, including base 0
but excluding base 12. The supplied protein `MFK` excludes the stop.

The unwanted motif `TTTAAA` crosses the F/K codon boundary at `[3,9)`.
It is palindromic, so scanning both strands reports this physical site once,
with strand `both`. These are literal DNA patterns, not enzyme-name lookups.

The request below imposes **three joint constraints**:

- Remove `TTTAAA` on both strands across the supplied sequence.
- Require exactly two G/C bases in the whole 12-base CDS.
- Require exactly one G/C base in each complete 6-base CDS window, moving one
  base at a time. There are seven windows, `[0,6)` through `[6,12)`.

GC bounds are inclusive integer basis points: 10000 means 100%.
For this deliberately tiny example, 1666..1667 basis points rounds to 2/12
globally and 1/6 locally. GENtle reports the integer counts, not an approximate
floating-point comparison. Frozen start/stop bases count; flanks and shortened
edge windows do not. All requested constraints must pass together.

Your `request.json` should contain exactly:

```json
{
  "schema": "gentle.dna_sequence_design_request.v1",
  "target": {"kind": "inline_sequence", "sequence": "ATGTTTAAATAA"},
  "purpose": "synthetic_coding_insert",
  "cds": {"start_0based": 0, "end_0based_exclusive": 12},
  "protein_sequence": "MFK",
  "genetic_code": 1,
  "protected_intervals": [],
  "avoid_motifs": [{"pattern": "TTTAAA", "strand": "both"}],
  "gc_content": {"min_basis_points": 1666, "max_basis_points": 1667},
  "gc_window": {"window_bp": 6, "min_basis_points": 1666, "max_basis_points": 1667},
  "search_strategy": "conflict_directed",
  "max_evaluations": 4096,
  "output_seq_id": "synthetic_mfk_redesign"
}
```

## 2. Preview without creating DNA

In GUI Shell or Agent Assistant's command field:

```text
sequence-design plan @request.json --path preview.json
```

CLI equivalent, using one explicit disposable project path throughout:

```sh
gentle_cli --state tutorial.gentle.json sequence-design plan @request.json --path preview.json
```

This writes `preview.json` but creates no project sequence or container.
It also leaves a missing `tutorial.gentle.json` missing, and does not implicitly
rewrite an existing project or its candidate sidecars. Use a **fresh filename**
in an **existing directory**. GENtle refuses an existing destination, including
an identical earlier preview, an empty file, a directory or a symlink. It does
not create folders, overwrite a report or offer an overwrite flag. Keep the
first preview: for a repeated run choose, for example, `preview-run2.json` and
review the changed write command again. Do not delete earlier evidence to retry.

CLI/MCP protect the active/default project filename even before it exists and
the whole derived `<project filename>.candidates` sidecar tree. The GUI protects
its currently bound project and that tree. Generic JavaScript/Lua state-only
calls have no backing filename to infer, but still cannot overwrite any existing
destination. Unicode folder paths are supported; ambiguous non-ASCII report/
project names in the same directory are conservatively refused. Choose a
different existing output directory if that protection rejects the name.

Publication stages complete JSON and refuses a competing destination that
appears during the run. It is not a parent-directory sandbox or a crash-durability
guarantee. A later explicit **Save As** can replace a report, and an already
written report can survive later cancellation or a stale managed-job commit.
Report files and command/scientific completion are separate facts.
The raw CLI/MCP op and nonempty all-inspection workflow routes share this rule;
MCP still requires `confirm=true`. Empty/mixed workflows and opaque agent-plan
wrappers retain legacy construction/save behavior. In-memory undo/redo and dirty
revisions stay unchanged, while successful operation journals still advance.
The managed no-path Agent Assistant exception is explained below; it does not
change the file-writing commands above or raw CLI/MCP/scripting journals.
The input is inline DNA in the request, not an existing sequence to overwrite.
Planning also leaves any already stored project DNA unchanged.

**Review before continuing.** Look for:

| Field | Expected observation |
| --- | --- |
| `status` | `feasible` |
| `source_sequence` | `ATGTTTAAATAA` |
| `output_sequence` | `ATGTTTAAGTAA`, still MFK followed by the frozen stop |
| `edits` | One A-to-G substitution at zero-based position 8 (base 9 in a 1-based viewer) |
| `initial_matches` | One `TTTAAA` site at `[3,9)`, strand `both` |
| `gc_content.input/output.gc_bases` | 1 before, 2 after; integer bounds both 2 |
| `gc_window.input` | Counts `1,1,1,0,0,0,0` over the seven windows |
| `gc_window.output` | Seven exact intervals, each with count 1 and `satisfies_bounds=true` |
| `optimization_complete` / `minimum_edits_proven` | Both true for this tiny fully resolved search |
| `approval_digest` | A real content-bound digest, needed only after review |

Keep search claims separate from DNA validation. A budget stop is unresolved,
not proof of infeasibility. Cancelled or unresolved reports have no applicable
output. Missing output measurements are absent, not zeros.

## 3. Approve and create the exact output

Only if you accept the exact DNA, edits, constraints and limitations, copy the
**actual `approval_digest` from your own preview** into the following command.
`ACTUAL_REVIEWED_DIGEST` is a placeholder, not a digest to submit.

```text
sequence-design apply @preview.json --approve ACTUAL_REVIEWED_DIGEST
```

CLI equivalent:

```sh
gentle_cli --state tutorial.gentle.json sequence-design apply @preview.json --approve ACTUAL_REVIEWED_DIGEST
```

Do not pipe a digest automatically from planning into application. The pause
is the review step; requesting a preview is not permission to create DNA.
Changing the request, strategy or output requires a new preview and approval.

The result creates `synthetic_mfk_redesign` and one singleton container named
`Synthetic sequence design`. Inline input has synthetic-import provenance;
it does not invent a parent sequence or inherit unrelated source annotations.
Its receipt must say `output_constraints_verified=true` and
`search_claims_verified=false`: apply rechecks the output, but does not rerun
search or certify the preview's minimum-edit claim. Saved metadata keeps the
submitted report tagged `unverified_portable_preview`, separate from the receipt.

In GUI-hosted Agent Assistant, open the new DNA window:

```text
ui open sequence-window synthetic_mfk_redesign
```

Verify the length is 12 bp and the bases read `ATGTTTAAGTAA`.
Headless CLI use creates the same project DNA, not a native window. You can open
`tutorial.gentle.json` in the GUI for inspection, but reopening does not restore
the previous process's undo stack.

## 4. Undo and redo in the same GUI session

If you applied through the same still-open GUI Shell/Agent Assistant session,
inspect history and explicitly undo:

The `history ...` spellings below are for **GUI Shell**. In the **Agent Assistant
prompt**, use the direct local aliases `/history`, `/undo` and `/redo` instead.
They need no configured agent provider and do not send a model request.

```text
history status
history undo
```

The new sequence, its container and design metadata should disappear together.
The preview file stays on disk: undo is not a file-deletion operation.
Explicitly redo to restore the exact product and its provenance:

```text
history redo
```

**CLI limitation:** each `gentle_cli` invocation starts a new engine session.
Saving project state does not save undo checkpoints. A separate
`gentle_cli shell 'history undo'` cannot undo an earlier process's apply.
Use the uninterrupted GUI session for this exercise. The deterministic
same-session regression below tests these commands, without claiming live GUI
acceptance. Do not substitute deletion for undo.

## 5. Why local GC adds a real requirement

All four possible sequences retain MFK and the original ATG/TAA:

| DNA | Total G/C | Motif absent? | Whole-CDS GC passes? | Every 6-base window passes? |
| --- | --- | --- | --- | --- |
| `ATGTTTAAATAA` | 1 | no | no | no |
| `ATGTTCAAATAA` | 2 | yes | yes | no |
| `ATGTTTAAGTAA` | 2 | yes | yes | yes |
| `ATGTTCAAGTAA` | 3 | yes | no | no |

The second row demonstrates the trap: a satisfactory average does not imply
satisfactory local windows. The third row is the only sequence satisfying all
three requests. This table is independently checked in the fast tutorial tests.

As an optional second preview, omit `search_strategy` to select enumeration.
It should return the same tiny-case DNA and edit, not the same search history
or approval digest. Use a fresh output such as `preview-enumeration.json` in the
same existing directory. Keep previews in separate files, review them separately,
and do not reuse an existing output ID for another apply. Neither the teaching
table nor this small example establishes runtime performance on long inserts.

## Inner-agent route

Ask GENtle's Agent Assistant:

> This is an explicitly synthetic ATGTTTAAATAA coding insert for MFK, CDS
> [0,12), genetic code 1. Preview removal of TTTAAA on both strands, GC bounds
> 1666..1667 basis points over the complete CDS and over every full 6-base
> window, using conflict_directed, budget 4096 and output ID
> synthetic_mfk_redesign. Show the actual DNA, edits, all integer counts and
> search status. Do not apply yet.

The agent should propose the same parser-valid `sequence-design plan` command.
When it includes `--path`, give explicit approval for the report-write attempt
before the agent executes it. This is separate from approving DNA application.
A cancelled search may still save a report after that approval; a saved file
does not turn `cancelled` into a completed search. Without `--path`, the request
adds no new confirmation, but any candidate/tool requirement still applies.
Direct CLI use above is your explicit invocation, not a new `--confirm` option.
It must not invent output DNA or hashes, infer a CDS from a label, recode a
natural assay template, or silently select another strategy. No agent is needed
to replay this tutorial. In Agent Assistant, **Use reviewed result in next
prompt** shares result content only with your consent; it is not application
approval. Execution receipts alone do not give the model the complete report.
Approve a subsequent exact apply command separately. Window opening and
undo/redo also require explicit review, not `auto` execution.

## Optional no-file preview in Agent Assistant

To inspect without writing a preview file, use the same request without `--path`:

```text
sequence-design plan @request.json
```

When run as a standalone background command in Agent Assistant, this retains
an immutable project snapshot but adds **no project History row**. Its result
and command receipt are local, bounded and **nonpersistent**; consumption does
not save them in the project. This prevents a preview's journal entry from
invalidating another running job. It is not a guarantee that concurrent DNA
edits are safe: a structural edit or project replacement before publication
refuses the result. Display-only changes do not invalidate it.

After publication, a later same-project edit marks the displayed preview as
**historical snapshot evidence**. That warning also appears when you explicitly
share it with the inner agent. A replaced-project preview cannot be shared as
current-project evidence. Re-preview changed DNA; Apply independently revalidates
the exact source, annotations, genetic code and output ID and still needs the
reviewed approval digest.

An edit to an unrelated sequence can trigger the historical warning without
invalidating the original source. Apply checks the actual constraints rather
than treating every project edit as a changed insert. Changed source DNA,
changed source annotations or an occupied output ID still require resolution;
a historical warning is never permission to skip those checks.

Cancel before publication discards the no-file result;
after publication Cancel does not retract it. An exhausted/infeasible search is
not a feasible design merely because the command finished successfully.

The `--path preview.json` commands above still write a file and keep their
existing journal behavior. A workflow containing a no-path preview, GUI Shell
execution outside this managed Agent Assistant route, and raw CLI/MCP/JavaScript/
Lua calls also retain their existing journal contracts. Sharing a result remains
an explicit user action, never permission to send data or Apply automatically.
The managed preview check needs a GUI/host session; a CLI-only replay cannot
prove its History, concurrency or delayed-sharing behavior.
To inspect History while keeping this preview in the result panel, open
**Windows > Show Operation History**. Running `/history` is also local, but
replaces the latest command result, so inspect/share the preview first.

### If Opening The Project Reports Missing Candidate Data

An unavailable candidate sidecar is **not an empty** candidate collection.
GENtle preserves its unresolved reference and a structured load diagnostic;
unaffected sequence inspection and this no-path preview remain available.
Candidate operations and project saves (including **Save As** and implicit
saves) refuse with `candidate_store_unavailable` before save-owned filesystem
changes. This is not permission to replace missing candidates or discard them.

Keep unsaved work separate, restore the original dependency or an intact
project/sidecar backup, then **reopen** the original project. Restoring files
does not silently unlock the degraded session. An older warning-only file may
already have lost its reference and needs a backup; GENtle does not guess it.
No automatic repair/discard or rollback of earlier edits/exports is provided.
Healthy projects retain their existing save behavior. See the
[project persistence reference](../cli/projects.md#unavailable-candidate-sidecars).

In the GUI, read the save error in the status area: a refused save does not mark
the project clean or continue a pending New/Open/Close action. Keep the unsaved
session open until you have deliberately secured that work. In a one-shot
CLI/MCP invocation, any transient edits are not saved and disappear when that
invocation ends. A report/export already written to its own file is **not rolled
back**. This safeguard is not a whole-command transaction or a new check of
declared record counts. Unknown-schema and old warning-only projects remain
inspectable, even with strict loading, but cannot be saved or used as candidates.

## Executable checks and independent review

Fast, standard-library-only source/teaching checks:

```sh
python3 -m unittest scripts.test_sequence_design_tutorial
```

To exercise the actual CLI, point at already built current binaries:

```sh
GENTLE_TUTORIAL_BIN_DIR=/absolute/path/to/binaries python3 -m unittest scripts.test_sequence_design_tutorial
```

Without that variable the CLI checks explicitly skip, not pass. With it set,
missing binaries or failed commands are failures. Tests build nothing, use no
network/model and write only temporary projects/reports. For the shared-parser
apply/undo/redo check in one engine session:

```sh
cargo test --lib sequence_design_tutorial --locked --offline -j 1 -- --test-threads=1
```

Glen: audit one frozen source SHA with binary/input hashes, toolchain, features
and effective profile recorded. Repeat both strategies, inspect all seven
windows and the separate receipt claims, then capture the reviewed preview and
the created DNA in the native GUI. Check same-session undo/redo. Preserve raw
captures and semantic evidence; report CLI, GUI, scientific usefulness and
performance verdicts separately. Native/platform, inner-model and human
scientific acceptance are pending until independently performed.

For the repair and both GC slices together, follow the
[exact-candidate acceptance procedure](../sequence_design_acceptance.md).
Its 18 literal exhaustive cases compare both strategies separately from search
counts; honestly rehashed attacks distinguish output validation from unverifiable
minimum-edit claims. With explicit candidate/evidence settings, the companion
retains raw inputs, outputs and command receipts rather than deleting them.
Offline source checks and skipped CLI tests do not close that audit.

**Success means** that this explicit synthetic request produces the exact
approved sequence with jointly satisfied constraints and coherent provenance.
It does not establish expression, folding, splicing, synthesis, ordering or
experimental suitability. For your own insert, supply its real DNA, protein,
CDS, protected bases and justified thresholds; never borrow the toy's limits.

If a step fails, retain its command, report/status, exact revision and interface
in [tutorial feedback](../../.github/ISSUE_TEMPLATE/tutorial-confusion.md).
For missing files use quoted absolute paths; for `invalid` inspect admission
diagnostics; for `search_exhausted` do not claim infeasibility; for an existing
output ID choose a new ID and obtain a new preview and approval.
