# GENtle Tutorial Landscape Overview

> Type: `operational reference + planning map`
> Status: `manual/reference`
> Drift note: this page mixes committed tutorial pages from the current catalog
> with roadmap-grounded proposed additions. The feedback-loop intensity labels
> are heuristic, not measured telemetry.

## Dependency and Maturity Map

Start at the [tutorial catalog](./README.md) or the
[generated tutorial hub](./generated/README.md). Follow **solid arrows** for
a direct handoff or **dotted arrows** for a companion example. Dashed boxes
are proposals. Colors describe editorial feedback, not scientific confidence.

![Tutorial routes from the catalog and starter projects to guided chapters, with proposed follow-ups below](../figures/tutorial_landscape.svg)

## Follow a Route

Use the chapter links below to open a page in Help. The numbers match the map.

- **Agent interfaces:** [01.01 Agent interfaces](./01-01_agent_interfaces.md)
  explains how to replay examples from the [generated hub](./generated/README.md).
- **TP73:** Compare the [02.04 online dotplot](./generated/chapters/02-04_tp73_cdna_genomic_dotplot_online.md)
  with the [02.03 cDNA and genome walkthrough](./02-03_tp73_cdna_genomic_dotplot_gui.md).
- **Gibson:** Open the [03.04 specialist starter](./generated/chapters/03-04_gibson_specialist_testing_baseline.md)
  for [03.05 specialist testing](./03-05_gibson_specialist_testing_gui.md)
  or [03.07 arrangements](./03-07_gibson_arrangements_gui.md). To start with
  an arrangement already prepared, use the [03.06 arrangement starter](./generated/chapters/03-06_gibson_arrangements_baseline.md).
- **PCR:** Compare the queue in [04.02 primer pairs](./generated/chapters/04-02_pcr_selection_batch_primer_pairs_offline.md)
  with the handoff in [08.04 VKORC1 reporter](./08-04_vkorc1_warfarin_promoter_luciferase_gui.md).
- **RNA reads:** Follow [07.02 TP53 sparse mapping](./generated/chapters/07-02_tp53_multi_gene_sparse_mapping_online.md)
  with [07.01 batch gene support](./07-01_rna_read_batch_gene_support_cli.md).
- **Sequencing:** Inspect the same trace in the [10.01 CLI tutorial](./10-01_sequencing_confirmation_trace_cli.md)
  and the [10.02 GUI tutorial](./10-02_sequencing_confirmation_gui.md).

## How to Read the Colors

- **Orange (high):** manual or hybrid tutorials with explicit checkpoints,
  interface comparisons or repeated user feedback.
- **Amber (medium):** practical walkthroughs and starter projects with fewer
  explicit human checkpoints.
- **Blue-gray (low):** hubs, references and examples that rely mainly on
  automated checks rather than repeated walkthroughs.

The proposed follow-ups are a warfarin / Factor X example after 08.04 and
sample metadata or seed capture after 07.01.

## Proposed Next Tutorial Additions

These are not committed pages yet. They are the most defensible next additions
based on current roadmap signals.

The dbSNP rs9923231 entry is already covered by
[08.02's Promoter design path](08-02_vkorc1_variant_followup_expert_gui.md) and
[08.04's reporter walkthrough](08-04_vkorc1_warfarin_promoter_luciferase_gui.md).
Their existence is not real-locus/scientific acceptance; inspect their current
input and gate limitations before using them as evidence.

### 1. RNA batch sample-metadata tutorial

Why it belongs next:

- the RNA batch gene-support tutorial now covers the evidence metrics layer
- the roadmap still calls out user metadata for sample-sheet cohorts as the
  next missing layer (`condition`, `timepoint`, `replicate`, extraction notes)
- once that lands, users will need a tutorial that explains how to merge the
  biological evidence metrics with cohort annotations cleanly

Roadmap grounding:

- [`docs/roadmap.md`](../roadmap.md) sample-sheet cohort metadata follow-up

### 2. Seed-capture workflow tutorial

Why it belongs next:

- the roadmap explicitly tracks seed-capture/enrichment as a future reusable
  workflow abstraction
- once implemented, it will need a tutorial that explains where it fits
  relative to today’s two-pass RNA-read flow

Roadmap grounding:

- [`docs/roadmap.md`](../roadmap.md) seed-capture workflow abstraction track

## Important Caveat About the Feedback Map

This page does **not** claim to measure real user counts or exact usage
telemetry.

Instead, it is a planning/maintenance map that asks:

- which tutorials are tightly coupled to repeated human-facing workflows,
- which ones mostly rely on generated/runtime validation,
- where one tutorial clearly hands off into another, and
- which new pages would reduce the highest navigation or onboarding gaps next.

That makes it useful for tutorial planning even before we have formal product
analytics for documentation usage.

## Related Reading

- tutorial landing page:
  [`docs/tutorial/README.md`](./README.md)
- generated tutorial hub:
  [`docs/tutorial/generated/README.md`](./generated/README.md)
- roadmap tutorial baseline and pending follow-ups:
  [`docs/roadmap.md`](../roadmap.md)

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
