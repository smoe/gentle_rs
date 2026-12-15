---
chapter_id: "digest_ligation_extract_region_minimal"
title: "Digest -> Ligation -> ExtractRegion minimal slice"
tier: "core"
example_id: "digest_ligation_extract_region_minimal"
source_example: "docs/examples/workflows/digest_ligation_extract_region_minimal.json"
example_test_mode: "always"
executed_during_generation: true
automated_status: "passing"
review_status: "unreviewed"
review_stale: false
codex_reviewed_at: null
human_reviewed_at: null
human_reviewer: null
review_stale_reason: null
review_issue_template: "Tutorial confusion"
review_issue_template_path: ".github/ISSUE_TEMPLATE/tutorial-confusion.md"
generated_artifact_dir: "docs/tutorial/generated/artifacts/digest_ligation_extract_region_minimal"
---

# Digest -> Ligation -> ExtractRegion minimal slice

Run a full mini-loop from fragment production to assembled product extraction.

This chapter models a compact molecular cloning routine as one real dependency chain: BamHI/EcoRI digestion creates three fragments, the compatible `d_1` and `d_2` sticky-end products are ligated into `lig_1`, and a 120-base target segment is extracted as `lig_extract` for subsequent validation or design. The selected pair demonstrates fragment lineage and end compatibility; it does not reconstruct the complete source plasmid.

## What You Will Accomplish

- Execute a minimal end-to-end cloning chain.
- Track how intermediate IDs are consumed by downstream operations.
- Use ExtractRegion output as a stable hand-off point for later analyses.

## Before You Start

**Prerequisites:** Read [Chapter 3: Load pGEX and digest with BamHI/EcoRI](./03-01_load_and_digest_pgex.md) first.

**Useful when:**

- You want to test whether your planned digest/ligation sequence is internally consistent.
- You need a deterministic extracted segment for primer design or annotation checks.
- You want a regression slice that exercises core cloning operations together.

## Walkthrough: GUI, CLI and Inner Agent

Each step pairs GUI instructions with related terminal commands or guidance and a review-only inner-agent prompt. Some steps require GUI interaction; a listing command only inspects results, it does not perform the design. CLI snippets assume an installed `gentle_cli` and use GENtle's default `.gentle_state.json` unless stated otherwise. From a source checkout, replace `gentle_cli` with `cargo run --bin gentle_cli --`. Add `--state PATH` or `--project PATH` for an explicit sandbox; a separate CLI process does not inherit the open GUI project's unsaved state.

In the **GUI Shell**, enter only the shared command inside `gentle_cli shell '...'`, without the executable prefix or outer quotes. Run UI-opening commands there to open windows: a headless CLI returns the UI intent but does not open a GUI. Other terminal commands are not automatically GUI Shell commands. Inner-agent examples request a proposal for review; they are not executed during tutorial generation.

### Step 1: Start from the loaded FASTA sequence in the GUI

**GUI**

Start from the loaded FASTA sequence in the GUI.

**CLI (terminal)**

```bash
gentle_cli op '{"LoadFile":{"path":"test_files/pGEX_3X.fa","as_id":"pgex_fasta"}}'
```

**Ask the inner agent**

> In the current GENtle project, help me perform this tutorial step: Start from the loaded FASTA sequence in the GUI. Show the exact GENtle operation or command and its expected result for my review. State any missing input. Do not execute it until I approve.

**Expected**

> The source sequence is loaded as `pgex_fasta`, ready to feed cloning operations.

### Step 2: Digest with BamHI and EcoRI; inspect the three products and the complementary sticky ends on d_1 and d_2

**GUI**

Digest with BamHI and EcoRI; inspect the three products and the complementary sticky ends on `d_1` and `d_2`.

**CLI (terminal)**

```bash
gentle_cli op '{"Digest":{"input":"pgex_fasta","enzymes":["BamHI","EcoRI"],"output_prefix":"d"}}'
```

**Ask the inner agent**

> In the current GENtle project, help me perform this tutorial step: Digest with BamHI and EcoRI; inspect the three products and the complementary sticky ends on `d_1` and `d_2`. Show the exact GENtle operation or command and its expected result for my review. State any missing input. Do not execute it until I approve.

**Expected**

> BamHI/EcoRI digestion creates `d_1`, `d_2`, and `d_3`; `d_1` and `d_2` expose compatible GATC/CTAG sticky ends.

### Step 3: Ligate d_1 and d_2 with the sticky-end protocol, then extract bases 0..120 from lig_1

**GUI**

Ligate `d_1` and `d_2` with the sticky-end protocol, then extract bases 0..120 from `lig_1`.

**CLI (terminal)**

```bash
gentle_cli workflow @docs/examples/workflows/digest_ligation_extract_region_minimal.json
```

**Ask the inner agent**

> In the current GENtle project, help me perform this tutorial step: Ligate `d_1` and `d_2` with the sticky-end protocol, then extract bases 0..120 from `lig_1`. Show the exact GENtle operation or command and its expected result for my review. State any missing input. Do not execute it until I approve.

**Expected**

> Sticky-end ligation consumes `d_1` and `d_2` to create `lig_1`; extraction then consumes `lig_1` to create the 120-base `lig_extract`.


## Ask an Outer Agent (MCP or ClawBio/OpenClaw)

An outer agent does not inherit the unsaved GUI project. Give it this chapter's canonical workflow and an explicit disposable state path; ask it to retain the structured result, artifacts and reproducibility receipt instead of replacing them with prose.

> Use GENtle's `gentle-cloning` skill to replay `docs/examples/workflows/digest_ligation_extract_region_minimal.json` against a new disposable state. First report the exact workflow, inputs, state path, outputs and whether the selected route needs confirmation. Do not infer state from an open GUI. Return the structured result, produced artifacts and reproducibility receipt, and state any unmet prerequisite.

Equivalent direct structured request for the generic wrapper:

```json
{
  "schema": "gentle.clawbio_skill_request.v1",
  "mode": "workflow",
  "state_path": "/tmp/gentle-digest-ligation-extract-region-minimal.state.json",
  "workflow_path": "docs/examples/workflows/digest_ligation_extract_region_minimal.json",
  "timeout_secs": 300
}
```

Submitting a direct structured request is an explicit wrapper invocation. If natural language selects a narrower delegated skill and that route mutates state, selects biological material or writes artifacts, the caller must preserve that skill's proposal/approval boundary and approve only the exact bound digest. This tutorial generation step does not invoke an agent or grant approval.

## Interpretation and Reference

## Parameters That Matter

- `Ligation.protocol` (where used: operation 3)
  - Why it matters: Protocol controls compatibility logic (e.g., blunt vs sticky behavior).
  - How to derive it: Choose based on end chemistry produced by upstream digest products.
- `ExtractRegion.from / to` (where used: operation 4)
  - Why it matters: Defines the exact segment handed to downstream interpretation.
  - How to derive it: Derive boundaries from feature coordinates or expected amplicon/design window.

## Applied Concepts

- **Deterministic Workflows** (`deterministic_workflows`): Operation chains should produce stable IDs and comparable outputs across repeated runs.
- **Sequence Lineage** (`sequence_lineage`): Derived sequences are explicit products linked to upstream inputs and operations.

## Checkpoints

- Digest creates exactly `d_1`, `d_2`, and `d_3` from `pgex_fasta`.
- Lineage records both `d_1` and `d_2` as parents of `lig_1`; `pgex_fasta` is not a direct ligation input.
- ExtractRegion creates the 120-base `lig_extract` from `lig_1`.

## Tutorial Provenance

- Chapter id: `digest_ligation_extract_region_minimal`
- Tier: `core`
- Example id: `digest_ligation_extract_region_minimal`
- Tutorial source JSON: `docs/tutorial/sources/03-02_digest_ligation_extract_region_minimal.json`
- Workflow file: `docs/examples/workflows/digest_ligation_extract_region_minimal.json`
- Generated artifact dir: `docs/tutorial/generated/artifacts/digest_ligation_extract_region_minimal`
- Example test_mode: `always`
- Executed during generation: `yes`
- Automated status: `passing`
- Review status: `unreviewed`
- Codex reviewed at: `not recorded`
- Human reviewed at: `not recorded`
- Inspect the source JSON when you need full option-level detail.

## Feedback

If this tutorial is confusing, execution-stale, biologically suspect, or missing a useful figure, please open the matching tutorial issue template and include the context below.

- Tutorial title: `Digest -> Ligation -> ExtractRegion minimal slice`
- Tutorial/chapter id: `digest_ligation_extract_region_minimal`
- Step reached:
- Expected vs. actual:
- Interface used: GUI / CLI / Agent Assistant / ClawBio

Paste the Tutorial feedback context here:

```text

```
