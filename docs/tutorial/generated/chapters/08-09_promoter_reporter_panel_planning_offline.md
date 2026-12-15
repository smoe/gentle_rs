---
chapter_id: "promoter_reporter_panel_planning_offline"
title: "Promoter-Reporter Panel Planning (Offline Approval-Gated Demo)"
tier: "core"
example_id: "promoter_reporter_panel_planning_offline"
source_example: "docs/examples/workflows/promoter_reporter_panel_planning_offline.json"
example_test_mode: "always"
executed_during_generation: true
automated_status: "passing"
review_status: "codex_reviewed"
review_stale: false
codex_reviewed_at: "2026-08-29"
human_reviewed_at: null
human_reviewer: null
review_stale_reason: null
review_issue_template: null
review_issue_template_path: null
generated_artifact_dir: "docs/tutorial/generated/artifacts/promoter_reporter_panel_planning_offline"
---

# Promoter-Reporter Panel Planning (Offline Approval-Gated Demo)

Build a read-only, content-addressed promoter-reporter panel proposal from one synthetic motif-anchored fragment and an exactly validated synthetic vector, inspect its evidence and non-claims, then materialize only the exact approved digest.

A reporter-panel design is not one opaque cloning command. GENtle first binds the selected promoter candidate, source sequence, exact vector identity, explicit mutation policy, request-specific scientific caveats, shared cloning strategy, primers, predicted circular products, and export paths into one proposal digest. Planning runs the full workflow on a detached project state and writes no constructs. The digest proves which bytes were reviewed but is not itself evidence that a person reviewed them. After a separate human review, a materialization request must repeat the independently supplied approved digest; any changed project sequence, candidate file, helper catalog, policy, caveat, or proposal field makes the approval stale.

This chapter stays offline by using a repository-owned 240 bp synthetic MCS-layout vector and a 151 bp synthetic promoter fragment. The vector is deliberately not pGL4.10 and the fragment is not real TP73 regulatory DNA. V1 requires the explicit `p53_family_core_disruption_v1` policy rather than silently applying p53-family substitutions to a generic promoter request. The candidate response element is sequence-motif evidence only, and its stated-rule mutant is a testable sequence proposal rather than proof of lost occupancy or reporter function.

## What You Will Accomplish

- Distinguish read-only panel planning from digest-approved project mutation and file export.
- Explain which source, vector, workflow, product, and path facts are bound by the proposal digest.
- Inspect a fixed p53-family core-edit rule and its PWM/restriction-site audits without turning either into a functional claim.
- Require an explicit mutation policy and keep study-specific caveats bound to the reviewed request rather than adding gene-specific prose globally.
- Recognize why the synthetic MCS fixture validates only against its own catalog identity and must be rejected as pGL4.10.
- Use the same engine contract from the Promoter design GUI and the `promoters panel-*` shell routes.

## Before You Start

**Prerequisites:** Read [Chapter 24: Promoter Design Artifact Slice (Offline Synthetic TP73 Locus)](./08-03_promoter_design_artifact_slice_offline.md) first.

**Useful when:**

- You want to inspect every construct, primer, warning, and output path before a panel changes project state.
- You want a deterministic offline example of exact-vector validation and shared panel cloning strategy selection.
- You want scripts to fail closed when a proposal or any bound input drifts after review.
- You want wild-type and stated-rule motif-mutant products without treating a PWM score change as functional proof.

## At a Glance

1. Open the synthetic MCS vector fixture and synthetic panel source sequence in GENtle.
2. Open Promoter design for the synthetic source and expand Promoter-reporter panel.
3. Paste the request JSON from docs/examples/assets/promoter_reporter_panel_demo_request.json, adjusting only the loaded sequence IDs or output directory when needed.
4. Click Plan panel; confirm the vector validation is verified, the selected motif interval is 88..108, and both wild-type and mutant circular products are listed.
5. Review the shared cloning strategy, primer readiness, exact output paths, warnings, and the non-claims that motif evidence is not occupancy or functional proof.
6. Type the displayed full proposal digest into the approval field. The materialization button remains disabled for a missing or different digest.
7. Click Materialize approved panel only after review; confirm the receipt lists project sequence IDs, GenBank/SVG outputs, and the construct/primer manifest.
8. Change a bound candidate or vector input and confirm the old digest is rejected as stale rather than silently reused.

## Walkthrough: GUI, CLI and Inner Agent

Each step pairs GUI instructions with related terminal commands or guidance and a review-only inner-agent prompt. Some steps require GUI interaction; a listing command only inspects results, it does not perform the design. CLI snippets assume an installed `gentle_cli` and use GENtle's default `.gentle_state.json` unless stated otherwise. From a source checkout, replace `gentle_cli` with `cargo run --bin gentle_cli --`. Add `--state PATH` or `--project PATH` for an explicit sandbox; a separate CLI process does not inherit the open GUI project's unsaved state.

In the **GUI Shell**, enter only the shared command inside `gentle_cli shell '...'`, without the executable prefix or outer quotes. Run UI-opening commands there to open windows: a headless CLI returns the UI intent but does not open a GUI. Other terminal commands are not automatically GUI Shell commands. Inner-agent examples request a proposal for review; they are not executed during tutorial generation.

### Step 1: Open the synthetic MCS vector fixture and synthetic panel source sequence in GENtle

**GUI**

Open the synthetic MCS vector fixture and synthetic panel source sequence in GENtle.

**CLI (terminal)**

```bash
gentle_cli workflow @docs/examples/workflows/promoter_reporter_panel_planning_offline.json
```

**Ask the inner agent**

> In the current GENtle project, help me perform this tutorial step: Open the synthetic MCS vector fixture and synthetic panel source sequence in GENtle. Show the exact GENtle operation or command and its expected result for my review. State any missing input. Do not execute it until I approve.

**Expected**

> The canonical workflow executes entirely offline and completes the read-only panel plan.

### Step 2: Open Promoter design for the synthetic source and expand Promoter-reporter panel

**GUI**

Open `Promoter design` for the synthetic source and expand `Promoter-reporter panel`.

**CLI (terminal)**

```bash
gentle_cli --state /tmp/gentle-promoter-panel-state.json op '{"LoadFile":{"path":"test_files/fixtures/reporter_vectors/synthetic_mcs_backbone.gb","as_id":"synthetic_panel_vector"}}'
```

**Ask the inner agent**

> In the current GENtle project, help me perform this tutorial step: Open `Promoter design` for the synthetic source and expand `Promoter-reporter panel`. Show the exact GENtle operation or command and its expected result for my review. State any missing input. Do not execute it until I approve.

**Expected**

> The exact 240 bp circular synthetic vector is loaded under the ID required by the request.

### Step 3: Paste the request JSON from docs/examples/assets/promoter_reporter_panel_demo_request.json, adjusting only the loaded sequence IDs or output directory when needed

**GUI**

Paste the request JSON from `docs/examples/assets/promoter_reporter_panel_demo_request.json`, adjusting only the loaded sequence IDs or output directory when needed.

**CLI (terminal)**

```bash
gentle_cli --state /tmp/gentle-promoter-panel-state.json op '{"LoadFile":{"path":"docs/examples/assets/promoter_reporter_panel_demo_source.fasta","as_id":"synthetic_panel_source"}}'
```

**Ask the inner agent**

> In the current GENtle project, help me perform this tutorial step: Paste the request JSON from `docs/examples/assets/promoter_reporter_panel_demo_request.json`, adjusting only the loaded sequence IDs or output directory when needed. Show the exact GENtle operation or command and its expected result for my review. State any missing input. Do not execute it until I approve.

**Expected**

> The 151 bp candidate source is loaded under the candidate set's pinned sequence ID.

![Circular map of the explicitly synthetic MCS-layout vector used to exercise exact-vector validation; this is not pGL4.10.](../artifacts/promoter_reporter_panel_planning_offline/artifacts/promoter_reporter_panel_demo.synthetic_vector.svg)

*Figure: Circular map of the explicitly synthetic MCS-layout vector used to exercise exact-vector validation; this is not pGL4.10. Regenerate with `cargo run --bin gentle_examples_docs -- tutorial-generate`.*

> SVG text labels: `GENTLE_SYNTHETIC_MCS (GENTLE_SYNTHETIC_MCS.1) | 240 bp | MCS | luc2_demo | 9 BsrI | 11 HapII, MnoI, MspI | 11 Cfr10 | 12 HpaII`. If the embedded preview omits text in the GUI, open the linked SVG or use these labels as the figure legend.

### Step 4: Click Plan panel; confirm the vector validation is verified, the selected motif interval is 88..108, and both wild-type and mutant circular products are listed

**GUI**

Click `Plan panel`; confirm the vector validation is verified, the selected motif interval is `88..108`, and both wild-type and mutant circular products are listed.

**CLI (terminal)**

```bash
gentle_cli --state /tmp/gentle-promoter-panel-state.json shell 'promoters panel-plan @docs/examples/assets/promoter_reporter_panel_demo_request.json --path /tmp/gentle-promoter-panel-proposal.json'
```

**Ask the inner agent**

> In the current GENtle project, help me perform this tutorial step: Click `Plan panel`; confirm the vector validation is verified, the selected motif interval is `88..108`, and both wild-type and mutant circular products are listed. Show the exact GENtle operation or command and its expected result for my review. State any missing input. Do not execute it until I approve.

**Expected**

> Planning writes one proposal JSON but does not add the proposed fragments, primers, or constructs to project state.

![Linear map of the 151 bp synthetic promoter-fragment input.](../artifacts/promoter_reporter_panel_planning_offline/artifacts/promoter_reporter_panel_demo.source.svg)

*Figure: Linear map of the 151 bp synthetic promoter-fragment input. Regenerate with `cargo run --bin gentle_examples_docs -- tutorial-generate`.*

> SVG text labels: `MaeII | TthI | NspHI,SphI | AquI,BstSI,Cfr9I,NspIII,NspSAI,XcyI | HapII,MnoI,MspI | AvaI,SecI,XmaI | HpaII | SmaI`. If the embedded preview omits text in the GUI, open the linked SVG or use these labels as the figure legend.

### Step 5: Review the shared cloning strategy, primer readiness, exact output paths, warnings, and the non-claims that motif evidence is not occupancy or functional proof

**GUI**

Review the shared cloning strategy, primer readiness, exact output paths, warnings, and the non-claims that motif evidence is not occupancy or functional proof.

**CLI (terminal)**

```bash
jq '{proposal_id,proposal_digest,vector_validation,cloning_strategy,members,products,artifacts,warnings,nonclaims}' /tmp/gentle-promoter-panel-proposal.json
```

**Ask the inner agent**

> In the current GENtle project, help me perform this tutorial step: Review the shared cloning strategy, primer readiness, exact output paths, warnings, and the non-claims that motif evidence is not occupancy or functional proof. Show the exact GENtle operation or command and its expected result for my review. State any missing input. Do not execute it until I approve.

**Expected**

> The proposal exposes the vector hash/validation, candidate binding, stated-rule mutation audit, shared strategy, primers, circular product hashes, artifact paths, warnings, and non-claims.

### Step 6: Type the displayed full proposal digest into the approval field. The materialization button remains disabled for a missing or different digest

**GUI**

Type the displayed full proposal digest into the approval field. The materialization button remains disabled for a missing or different digest.

**CLI (terminal)**

```bash
# Separate human review from integrity checking. After reviewing the proposal above, paste its exact digest here; do not derive it in the materialization command.
APPROVED_PANEL_DIGEST='<paste reviewed proposal_digest>'
test "$APPROVED_PANEL_DIGEST" != '<paste reviewed proposal_digest>'
gentle_cli --state /tmp/gentle-promoter-panel-state.json shell "promoters panel-materialize @/tmp/gentle-promoter-panel-proposal.json --approve $APPROVED_PANEL_DIGEST"
```

**Ask the inner agent**

> In the current GENtle project, help me perform this tutorial step: Type the displayed full proposal digest into the approval field. The materialization button remains disabled for a missing or different digest. Show the exact GENtle operation or command and its expected result for my review. State any missing input. Do not execute it until I approve.

**Expected**

> Materialization succeeds only when a separately supplied, human-reviewed digest exactly matches a freshly recomputed proposal; it then writes GenBank/SVG files and a tabular construct/primer manifest.

7. Click `Materialize approved panel` only after review; confirm the receipt lists project sequence IDs, GenBank/SVG outputs, and the construct/primer manifest.
8. Change a bound candidate or vector input and confirm the old digest is rejected as stale rather than silently reused.

## Complete Workflow Replay

When an individual GUI gesture has no standalone shell command, replay the complete canonical workflow:

```bash
gentle_cli workflow @docs/examples/workflows/promoter_reporter_panel_planning_offline.json
gentle_cli shell 'workflow @docs/examples/workflows/promoter_reporter_panel_planning_offline.json'
```

## Ask an Outer Agent (MCP or ClawBio/OpenClaw)

An outer agent does not inherit the unsaved GUI project. Give it this chapter's canonical workflow and an explicit disposable state path; ask it to retain the structured result, artifacts and reproducibility receipt instead of replacing them with prose.

> Use GENtle's `gentle-cloning` skill to replay `docs/examples/workflows/promoter_reporter_panel_planning_offline.json` against a new disposable state. First report the exact workflow, inputs, state path, outputs and whether the selected route needs confirmation. Do not infer state from an open GUI. Return the structured result, produced artifacts and reproducibility receipt, and state any unmet prerequisite.

Equivalent direct structured request for the generic wrapper:

```json
{
  "schema": "gentle.clawbio_skill_request.v1",
  "mode": "workflow",
  "state_path": "/tmp/gentle-promoter-reporter-panel-planning-offline.state.json",
  "workflow_path": "docs/examples/workflows/promoter_reporter_panel_planning_offline.json",
  "timeout_secs": 300
}
```

Submitting a direct structured request is an explicit wrapper invocation. If natural language selects a narrower delegated skill and that route mutates state, selects biological material or writes artifacts, the caller must preserve that skill's proposal/approval boundary and approve only the exact bound digest. This tutorial generation step does not invoke an agent or grant approval.

## Interpretation and Reference

## Parameters That Matter

- `approval digest` (where used: promoters panel-materialize --approve)
  - Why it matters: The digest binds the complete normalized plan and detects drift. Supplying it proves byte identity, not that a human actually reviewed or approved the plan.
  - How to derive it: After independently reviewing the proposal, paste its exact `proposal_digest` into `APPROVED_PANEL_DIGEST`. Do not extract it automatically in the same command that materializes the panel.
- `candidate interval 0..151; motif interval 88..108` (where used: fragment extraction and stated-rule motif mutation)
  - Why it matters: The motif interval must remain inside the selected fragment and is reported in source and fragment coordinates.
  - How to derive it: Use the pinned synthetic candidate set; real panels should consume already-reviewed promoter candidate reports.
- `output_dir` (where used: planned GenBank, SVG, and manifest paths)
  - Why it matters: Artifact paths are part of the approval basis and existing files are never overwritten.
  - How to derive it: Choose a new empty directory before planning; re-plan if the destination changes.

## Applied Concepts

- **Shared Engine Contract** (`shared_engine_contract`): GUI, CLI, shell, and scripting interfaces execute the same operation semantics.
- **Deterministic Workflows** (`deterministic_workflows`): Operation chains should produce stable IDs and comparable outputs across repeated runs.
- **Promoter Motif Controls** (`promoter_motif_controls`): Foreground promoter motif signals should be compared with matched controls before being treated as candidate enrichment, depletion, or co-occurrence evidence.
- **Artifact Exports** (`artifact_exports`): Representative outputs (CSV/protocol/SVG/text) are retained for auditability and sharing.
- **Tutorial Drift Checks** (`tutorial_drift_checks`): Tutorial content is generated from executable examples and verified in automated checks.

## Follow-up Commands

```bash
jq '.products[] | {member_id,allele,assembly_model,length_bp,sequence_sha256,primer_seq_ids}' /tmp/gentle-promoter-panel-proposal.json
jq '.members[] | {label,fragment_role,motif_start_in_fragment_0based,motif_end_in_fragment_0based_exclusive,mutation}' /tmp/gentle-promoter-panel-proposal.json
cat /tmp/gentle-promoter-reporter-panel-demo-products/synthetic_tp73_demo_panel.construct_primer_manifest.tsv
```

## Checkpoints

- The tutorial workflow executes offline and leaves the engine state free of planned fragments, primers, and assembled products.
- Both retained SVGs are deterministic renderings of explicitly synthetic sequences.
- The planned proposal contains two products for the one selected member: wild type and stated-rule motif mutant.
- The proposal carries a non-empty primer list and preserves the synthetic luc2_demo annotation in both circular predicted products.
- A wrong digest and a changed candidate file are rejected before state or output files change.
- The CLI materialization example requires a separately pasted reviewed digest; it never pipes or assigns the proposal digest directly into the mutating command.

## What This Chapter Produces

- [`artifacts/promoter_reporter_panel_planning_offline/artifacts/promoter_reporter_panel_demo.source.svg`](../artifacts/promoter_reporter_panel_planning_offline/artifacts/promoter_reporter_panel_demo.source.svg)

  - Embedded above near Step 4; kept here as an audit link.

> SVG text labels: `MaeII | TthI | NspHI,SphI | AquI,BstSI,Cfr9I,NspIII,NspSAI,XcyI | HapII,MnoI,MspI | AvaI,SecI,XmaI | HpaII | SmaI`. If this embedded preview omits text in the GUI, open the linked SVG or use these labels as the figure legend.

- [`artifacts/promoter_reporter_panel_planning_offline/artifacts/promoter_reporter_panel_demo.synthetic_vector.svg`](../artifacts/promoter_reporter_panel_planning_offline/artifacts/promoter_reporter_panel_demo.synthetic_vector.svg)

  - Embedded above near Step 3; kept here as an audit link.

> SVG text labels: `GENTLE_SYNTHETIC_MCS (GENTLE_SYNTHETIC_MCS.1) | 240 bp | MCS | luc2_demo | 9 BsrI | 11 HapII, MnoI, MspI | 11 Cfr10 | 12 HpaII`. If this embedded preview omits text in the GUI, open the linked SVG or use these labels as the figure legend.


## Tutorial Provenance

- Chapter id: `promoter_reporter_panel_planning_offline`
- Tier: `core`
- Example id: `promoter_reporter_panel_planning_offline`
- Tutorial source JSON: `docs/tutorial/sources/08-09_promoter_reporter_panel_planning_offline.json`
- Workflow file: `docs/examples/workflows/promoter_reporter_panel_planning_offline.json`
- Generated artifact dir: `docs/tutorial/generated/artifacts/promoter_reporter_panel_planning_offline`
- Example test_mode: `always`
- Executed during generation: `yes`
- Automated status: `passing`
- Review status: `codex_reviewed`
- Codex reviewed at: `2026-08-29`
- Human reviewed at: `not recorded`
- Inspect the source JSON when you need full option-level detail.

## Feedback

If this tutorial is confusing, execution-stale, biologically suspect, or missing a useful figure, please open the matching tutorial issue template and include the context below.

- Tutorial title: `Promoter-Reporter Panel Planning (Offline Approval-Gated Demo)`
- Tutorial/chapter id: `promoter_reporter_panel_planning_offline`
- Step reached:
- Expected vs. actual:
- Interface used: GUI / CLI / Agent Assistant / ClawBio

Paste the Tutorial feedback context here:

```text

```
