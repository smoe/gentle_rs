---
chapter_id: "simple_pcr_selection_gui"
title: "Simple PCR From a Selected Core Region"
tier: "core"
example_id: "simple_pcr_selection_gui"
source_example: "docs/examples/workflows/simple_pcr_selection_gui.json"
example_test_mode: "always"
executed_during_generation: true
automated_status: "passing"
review_status: "codex_reviewed"
review_stale: false
codex_reviewed_at: "2026-10-01"
human_reviewed_at: null
human_reviewer: null
review_stale_reason: null
review_issue_template: null
review_issue_template_path: null
generated_artifact_dir: "docs/tutorial/generated/artifacts/simple_pcr_selection_gui"
---

# Simple PCR From a Selected Core Region

Open an 800-base local TP73 extract and walk through the smallest useful PCR story: select the must-cover core ROI, derive bounded primer-search windows, and verify the saved result.

This chapter uses the 800-base interval [61520, 62320) of the committed TP73 locus, shared with the scripted PCR oracle. Open `tp73_locus`, the compact extract; `simple_pcr_source_locus` retains the full input for provenance. The fixed smoke core is extract bases 201..600 (1-based inclusive), or `[200, 600)` in engine coordinates. Because the selection-formula field uses 0-based, end-exclusive coordinates, enter `=200 .. 600`. With the default 150-base distance, GENtle searches bases 51..200 for the forward primer and 601..750 for the reverse primer. This bounds template and flank search sizes without relaxing primer rules or precomputing a GUI result.

See also: guided walkthrough [docs/tutorial/04-01_simple_pcr_selection_gui.md](../../04-01_simple_pcr_selection_gui.md). Use that page first when you want a human-led path; this chapter is the executable reference.

## What You Will Accomplish

- Start a simple PCR directly from one sequence selection.
- Interpret the beginner PCR controls as deterministic flank-window constraints around the selected core ROI.
- Review saved primer pairs in terms of amplicon length and left/right distance from the core ROI.

## Before You Start

**Prerequisites:** Read [Chapter 1: Load FASTA, branch, and reverse-complement](./02-01_load_branch_reverse_complement_pgex_fasta.md) first.

**Useful when:**

- You want the shortest possible path from one selected region to one PCR design attempt.
- You want to learn the meaning of core ROI, maximum primer distance from the core, and maximum amplicon length without queueing or painting multiple regions.
- You want one offline tutorial project that opens directly into local TP73 context before using the PCR Designer.

## At a Glance

1. Open File -> Open Tutorial Project..., then choose Simple PCR From a Selected Core Region.
2. Open tp73_locus (800 bases) and enter =200 .. 600 in the 0-based, end-exclusive selection-formula field; this selects biological bases 201..600.
3. Right-click the selection and choose Simple PCR from selection.
4. In PCR Designer, read the seeded core and flank windows before adjusting max primer distance from core or max amplicon; click Apply simple flank windows after changing the distance.
5. Set report ID simple_pcr_demo_primers, run Design Primer Pairs, and inspect the in-panel saved-report preview for a non-empty pair list, left/right distance from the core ROI, and clean flanking.

## Cartoon Interface Checkpoints

Treat each cartoon as a projection of the named contract, not as decorative evidence. The checks below constrain interpretation without upgrading planning to experimental fact.

### Operation plan: `simple-pcr-plan`

- Contract: `pcr.assay.pair`
- Learner check: Verify that the green required ROI is flanked by the red and blue primer-search windows and that the selected candidate binds inside those windows.
- Establishes: The selection, search-window and predicted amplicon geometry of the current pair-PCR plan.
- Does not establish: Genome-wide primer specificity.
- Does not establish: Successful amplification or experimental product identity.


## Walkthrough: GUI, CLI and Inner Agent

Each step pairs GUI instructions with related terminal commands or guidance and a review-only inner-agent prompt. Some steps require GUI interaction; a listing command only inspects results, it does not perform the design. CLI snippets assume an installed `gentle_cli` and use GENtle's default `.gentle_state.json` unless stated otherwise. From a source checkout, replace `gentle_cli` with `cargo run --bin gentle_cli --`. Add `--state PATH` or `--project PATH` for an explicit sandbox; a separate CLI process does not inherit the open GUI project's unsaved state.

In the **GUI Shell**, enter only the shared command inside `gentle_cli shell '...'`, without the executable prefix or outer quotes. Run UI-opening commands there to open windows: a headless CLI returns the UI intent but does not open a GUI. Other terminal commands are not automatically GUI Shell commands. Inner-agent examples request a proposal for review; they are not executed during tutorial generation.

### Step 1: Open the tutorial project

**GUI**

Open `File -> Open Tutorial Project..., then choose Simple PCR From a Selected Core Region`.

**CLI (terminal)**

```bash
gentle_cli workflow @docs/examples/workflows/simple_pcr_selection_gui.json
```

**Ask the inner agent**

> Open the Simple PCR tutorial project and tell me which compact sequence I should inspect. Show the exact GENtle operation for review; do not execute it until I approve.

**Expected**

> The starter project contains the 800-base TP73 extract `tp73_locus` and its full source locus; open the extract. The primer backend is pinned to the deterministic internal implementation.

**Why it matters**

The compact 800-base extract keeps the beginner exercise bounded while the full source locus remains available for provenance.

### Step 2: Select the required core region

**GUI**

Open `tp73_locus` (800 bases) and enter `=200 .. 600` in the 0-based, end-exclusive selection-formula field; this selects biological bases 201..600.

**CLI (terminal)**

```bash
# GUI-only selection gesture. For a fully scripted primer-design payload, use Chapter 13's batch PCR route.
```

**Ask the inner agent**

> For the open `tp73_locus` tutorial sequence, explain how the 1-based inclusive biological interval 201..600 is entered as `=200 .. 600` in GENtle's 0-based, end-exclusive selection-formula field. Show the exact operation for review; do not execute it.

**Expected**

> The formula `=200 .. 600` selects the 400-base engine ROI `[200, 600)`, corresponding to biological bases 201..600 (1-based inclusive).

**Why it matters**

The core ROI describes the biology that must be covered; it is not a guess at the complete amplicon.

### Step 3: Start Simple PCR from the selection

**GUI**

Right-click the selection and choose `Simple PCR from selection`.

**CLI (terminal)**

```bash
gentle_cli shell 'ui open pcr-design'
```

**Ask the inner agent**

> Propose the GENtle operation that opens Simple PCR from my current selection. Explain which shared UI-intent route it uses; do not execute it.

**Expected**

> The PCR Designer opens from the same shared UI-intent route used by agent and shell callers.

**Why it matters**

GUI, shell and agent callers converge on the same engine-owned PCR Designer intent.

### Step 4: Set the flank and amplicon limits

**GUI**

In `PCR Designer`, read the seeded core and flank windows before adjusting `max primer distance from core` or `max amplicon`; click `Apply simple flank windows` after changing the distance.

**CLI (terminal)**

```bash
# The scripted equivalent is a DesignPrimerPairs request with explicit core_start/core_end and flank limits.
```

**Ask the inner agent**

> Using the selected core ROI, propose practical flank-window and maximum-amplicon settings. Show the resulting GENtle request for review; do not run primer design.

**Expected**

> The default 150-base distance maps engine core `[200, 600)` to forward search `[50, 200)` and reverse search `[600, 750)`; a changed distance must be applied before design.

**Why it matters**

These two limits control where primers may move and how long the product may become before detailed thermodynamic tuning is attempted.

![Deterministic pair-PCR mechanism template. Use the current report for actual ROI, windows, oligos and amplicon; the template is not specificity or amplification evidence.](../../../figures/pcr_pair_protocol_cartoon.svg)

*Figure: Deterministic pair-PCR mechanism template. Use the current report for actual ROI, windows, oligos and amplicon; the template is not specificity or amplification evidence. Regenerate with `gentle_cli protocol-cartoon render-svg pcr.assay.pair OUTPUT.svg`.*

> SVG text labels: `GENtle Protocol Cartoon: PCR Assay (pair-primer baseline) | Four-step PCR strip: context+ROI, primer constraint windows, primer placement, and ROI-bounded amplicon outcome. | 1 ...`. If the embedded preview omits text in the GUI, open the linked SVG or use these labels as the figure legend.

### Step 5: Design and review primer pairs

**GUI**

Set report ID `simple_pcr_demo_primers`, run `Design Primer Pairs`, and inspect the in-panel saved-report preview for a non-empty pair list, left/right distance from the core ROI, and clean flanking.

**CLI (terminal)**

```bash
gentle_cli shell 'primers list-reports'
```

**Ask the inner agent**

> Propose the command that designs the primer pairs and the command that lists the saved reports. State the expected report fields; do not execute either command.

**Expected**

> After primer design, the visible `simple_pcr_demo_primers` preview contains at least one pair and report rows expose amplicon length plus left/right distance from the core ROI.

**Why it matters**

The report makes the design auditable by exposing product length, core-flanking geometry and primer properties.


## Ask an Outer Agent (MCP or ClawBio/OpenClaw)

An outer agent does not inherit the unsaved GUI project. Give it this chapter's canonical workflow and an explicit disposable state path; ask it to retain the structured result, artifacts and reproducibility receipt instead of replacing them with prose.

> Use GENtle's `gentle-cloning` skill to replay `docs/examples/workflows/simple_pcr_selection_gui.json` against a new disposable state. First report the exact workflow, inputs, state path, outputs and whether the selected route needs confirmation. Do not infer state from an open GUI. Return the structured result, produced artifacts and reproducibility receipt, and state any unmet prerequisite.

Equivalent direct structured request for the generic wrapper:

```json
{
  "schema": "gentle.clawbio_skill_request.v1",
  "mode": "workflow",
  "state_path": "/tmp/gentle-simple-pcr-selection-gui.state.json",
  "workflow_path": "docs/examples/workflows/simple_pcr_selection_gui.json",
  "timeout_secs": 300
}
```

Submitting a direct structured request is an explicit wrapper invocation. If natural language selects a narrower delegated skill and that route mutates state, selects biological material or writes artifacts, the caller must preserve that skill's proposal/approval boundary and approve only the exact bound digest. This tutorial generation step does not invoke an agent or grant approval.

## Interpretation and Reference

## Parameters That Matter

- `core ROI` (where used: map selection and PCR Designer starter block)
  - Why it matters: This is the part of the biology that must definitely be included in the PCR product.
  - How to derive it: Select only the indispensable sequence interval, not the full desired amplicon.
- `max primer distance from core` (where used: PCR Designer starter block)
  - Why it matters: This sets how far upstream and downstream primers may move away from the required core region.
  - How to derive it: Choose the largest flank width you are comfortable allowing for primer search on each side of the core ROI.
- `max amplicon` (where used: Design primer pairs form)
  - Why it matters: This caps product length so the simple-PCR result stays experimentally practical.
  - How to derive it: Set the longest acceptable product length for the assay before running primer design.

## Applied Concepts

- **Shared Engine Contract** (`shared_engine_contract`): GUI, CLI, shell, and scripting interfaces execute the same operation semantics.
- **Deterministic Workflows** (`deterministic_workflows`): Operation chains should produce stable IDs and comparable outputs across repeated runs.

## Follow-up Commands

```bash
gentle_cli workflow @docs/examples/workflows/simple_pcr_selection_gui.json
gentle_cli shell 'ui open pcr-design'
gentle_cli shell 'primers list-reports'
```

## Checkpoints

- The tutorial project contains the 800-base TP73 extract `tp73_locus`; the full source remains available for provenance.
- A non-empty selection exposes `Simple PCR from selection` in the DNA-window context menu.
- The PCR Designer shows the `Simple PCR starter` block.
- After primer design, the report preview shows left/right distance from the core ROI and whether the pair cleanly flanks the core.

## Tutorial Provenance

- Chapter id: `simple_pcr_selection_gui`
- Tier: `core`
- Example id: `simple_pcr_selection_gui`
- Tutorial source JSON: `docs/tutorial/sources/04-01_simple_pcr_selection_gui.json`
- Workflow file: `docs/examples/workflows/simple_pcr_selection_gui.json`
- Generated artifact dir: `docs/tutorial/generated/artifacts/simple_pcr_selection_gui`
- Example test_mode: `always`
- Executed during generation: `yes`
- Automated status: `passing`
- Review status: `codex_reviewed`
- Codex reviewed at: `2026-10-01`
- Human reviewed at: `not recorded`
- Inspect the source JSON when you need full option-level detail.

## Feedback

If this tutorial is confusing, execution-stale, biologically suspect, or missing a useful figure, please open the matching tutorial issue template and include the context below.

- Tutorial title: `Simple PCR From a Selected Core Region`
- Tutorial/chapter id: `simple_pcr_selection_gui`
- Step reached:
- Expected vs. actual:
- Interface used: GUI / CLI / Agent Assistant / ClawBio

Paste the Tutorial feedback context here:

```text

```
