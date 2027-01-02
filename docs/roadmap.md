# GENtle Roadmap

Last session: 2026-12-29 04:00. Routine CI requires macOS/Windows.
[Glen handoff](glen_next_verification_handoff.md).

Advisory budget: 2,000 words. Completed work belongs
in [CHANGELOG.md](CHANGELOG.md), durable rules in [decisions.md](decisions.md),
and contracts in [protocol.md](protocol.md).

## Release Gate

Published baseline: `v0.1.0-internal.13`; retain its
[publication ledger](release_notes/release_notes_v0.1.0-internal.13.md#publication-evidence).
Current candidate: `v0.1.0-internal.14` (development only). Verify
[remaining native checks](glen_next_verification_handoff.md#macos-worker-and-navigation-at-ca10e5e8).
No release freeze or publication.

For release, complete the
[acceptance ledger](release_notes/release_notes_v0.1.0-internal.14.md#acceptance-ledger):

1. Use one clean, pushed SHA, lockfile and profile for all checks.
2. Obtain green Windows/macOS CI and Glen's full Linux validation at that SHA,
   including locked checks, tests and canonical tutorial/parity freshness.
3. Build all three native packages with receipts and extracted smokes; retain
   the headless container identity/receipt and no-network CLI/MCP smokes.
4. Complete rollover/version/tutorial/parity and the A/B/C functional/native
   checks below, then obtain Glen's scoped readiness verdict.
5. Obtain explicit owner tag/publication approval. After confirmed release,
   perform the next development-version rollover.

Use the [release procedure](release.md#build-only-candidate-verification):
`package-opt2` first; select the separate
opt1 fallback only after a retained hosted failure, on a new candidate.
These instructions authorize no push, dispatch, tag, build or publication.

Only manual Windows GUI acceptance is non-blocking
([owner clarification](decisions.md#windows-gui-acceptance-is-not-a-release-gate)).

Historical `.10`/`.11` ledgers and results carry forward without becoming
`.13` blockers. Older passes never certify new source; headless checks do not
replace GUI acceptance. [Verification navigation](glen_next_verification_handoff.md#roadmap-detail-navigation-2026-11-20).
The [historical CI correction](https://github.com/smoe/gentle_rs/blob/7c52082c24fca85817d70956146623eef6f24607/docs/internal_12_candidate_preparation.md#corrected-ci-evidence)
remains source-bound.

## Next Session Priorities

1. Track both desktop suites per pushed SHA. Reserve external
   [Linux validation](glen_next_verification_handoff.md#linux-release-validation)
   for the selected release candidate.
2. Prepare A/B/C release evidence only when a candidate is selected; retain
   historical package and scientific receipts without reissuing completed work.
   [Acceptance ledger](release_notes/release_notes_v0.1.0-internal.14.md#acceptance-ledger).
3. Carry only remaining read-end/exon-locus, C1-C4, RNA and native-platform gaps;
   do not repeat the completed reader, barcode, VM or bound-artifact campaigns.
   [Detailed boundaries](glen_next_verification_handoff.md#roadmap-detail-navigation-2026-11-20).
4. [EPDnew P1-P6](gui/tss--regulatory-dna-display.md): native TSS/tutorials,
   [manifest-bound TATA and Ensembl 116 acceptance](promoter_database_epdnew_006_p0.md#weiterhin-offen).
   Synthetic geometry is not proof.
   [Read-only tutorial review](tutorial_review_claude_prompt.md).
   [Native checklist](glen_final_candidate_execution_handoff.md#remaining-native-and-human-checks).
5. Preserve save/preview guards; defer queues and durable admission.
   [Migration plan](asynchronous_command_execution_plan.md#reconciled-codex-plan-2026-09-14).
6. Review authentic-reference primer-PAIR studies and specificity imports,
   retaining ambiguity, source bindings and separate order readiness.
   [Specialist scope](primer_design_specialist_plan.md).
7. Check the exact IsoQuant SIRV annotation before approving bounded read
   acquisition and independent read truth. [Vendor audit](observed_transcript_structures.md#sirv-annotation-only-audit).
8. Glen: advance the [synthetic-biology plan](synthetic_biology_integration_plan.md):
   review the approval-bound persisted scaffold association, then separately
   derive its staples and measure a 2D aptamer/protein demonstrator before any
   enzyme-channeling claim.

## .13 Priorities

Carryover from the 2026-10-15 owner priority: minimal working paths, not feature breadth.
Retain the [.13 ledger](release_notes/release_notes_v0.1.0-internal.13.md#internal13-acceptance-ledger)
for historical status; carry unresolved requirements into the next review.

- A: review early containers, pools/aliquots, arrangements/gels, racks/plates
  and 3D exports. Check fresh GENtle-exported SCAD, nine legacy baselines and
  native controls; template renders do not establish physical fit.
  [Labware scope](../data/labware/README.md).
- B: verify provider-neutral protein-expression drafts and tutorial 09.03:
  explicit provider choice, unanswered inputs and no submission/order/contact.
  Inspector refinements are stretch-only; ranking is later work.
  [Expression workflow](tutorial/09-03_protein_expression_handoff_cli.md).
- C: verify explicit complete-set/source-tube binding, one serial/default
  storage rack, provenance, save/reopen, undo/redo and fresh exports; no implicit
  placement or new freezer mapper.
  [Storage workflow](tutorial/03-10_gene_set_storage_projection.md).

The first official `0.1` direction remains the separately owner-earmarked
[Glen release aims](official_0_1_release_aims.md), not an expansion of `.13`.

## Phase A: AI Communication And Safety Plane

Keep GUI, CLI, MCP, JS/Lua and ClawBio/OpenClaw thin over shared engine/shell
contracts. Prioritize reachability, fact-annotated discovery, explicit approvals
and typed UI intents, not tool counts or autonomous biology.
See [agent contracts and exclusions](agent_interface.md).

Validate descriptor/runtime/tutorial parity before live model-quality review.
New skill activation, alias routing, commercial APIs and credentials require
separate contracts; provider handoffs are not submission or procurement.
See [capability maturity](capability_maturity.md).

Verify the shared expression inspector and explicit provider gates before later
chassis/vector/provider ranking; execute actual JS/Lua VMs rather than infer
acceptance from compilation. Check catalog imports and tutorial 09.04 without
inventing commercial offers or calibrated timing.
See [external-service contracts](catalog_updates.md).

## Synthetic Biology Integration Priority

Use DNA origami as the first typed assembly substrate; keep geometry/simulation
external. Treat genetic circuits as a
[later compilation path](synthetic_biology_integration_plan.md#genetic-circuit-compilation-boundary):
intent, host/gate library, DNA, prediction, material, observation and assessment
remain distinct. Sequence alone establishes no function; compiler integration
awaits shared read-only contracts and tests.

## Phase B: Cloning Routine Standardization

Scope routine preflight, replayable macros and protocol packs to selected workflows.
Keep portable records, auditable candidates and engine-owned biology; never
silently optimize constructs.
[PCR navigation](glen_molecular_navigation_prompt.md): [verify strand hits, restored scrolling and remaining links](glen_next_verification_handoff.md#macos-designer-return-on-2026-12-20).
Check macOS sizing/tabs, pre-navigation cartoon-instance fingerprints, [junction reload](junction-identity-handoff.md#editor-restart) and [requirement recovery](tutorial/selection-design-review.md#check-the-round-trip).
Later combine intent and evidence.
Preserve selection across [collapsed recipes](cloning_routine_catalog_plan.md)
and expanded sequential/parallel branches.
Verify [claim descriptors](claim_evidence_current_model_audit.md#stage-1-descriptor-boundary); defer inspector/schema integration.

## Phase C: Engine And Protocol Parity Hardening

Harden shared file, sequencing, primer, projection and RNA contracts with
targeted tests; defer broad crate surgery. Separate strict engine/reachability
parity from optional first-class surfacing.
See [parity policy](architecture.md#1-product-intent).

Verify [inline](inline_operand_audit.md) flexibility profiles and dotplot exports against stored results.
Keep Clariom/probe/transcript evidence
ambiguity, provenance and unknown states; overlap/intensity are not isoform
validation or antibody compatibility.

### Reserved For Anze: Repeat/Similarity Inspection Follow-Up

Extend collection inspection only through portable, objective-aware evidence
records; curated repeat families and broader sequence-set mappings stay scoped.

## Phase D: Visualization And Workflow UX

Verify offline [manual navigation](manual_navigation_plan.md), hosted/modal/detached
Help and F1 including [Cartoon](gui/desired-construct-cartoon.md), dense DNA/splicing inspection,
scroll/zoom, deterministic exports and context-click actions on real hosts.
No unrelated redesign; static tests cannot replace native acceptance.

Retain microarray captures as attributed raw evidence; high-contrast teaching
derivatives and parent-overview polish remain separate. Keep cryptic-splicing
v2, persisted report selectors and richer provider GUI refinements deferred.
See [contextual availability](contextual_action_availability_plan.md).

### Viewer-First Review Follow-Ups

Local macOS reference: SnapGene 9.0.1 in [Viewer mode](https://support.snapgene.com/hc/en-us/articles/30921331709076).
Use it for available views and interchange; locked features are documentation-only.
Review existing workflows first; this is not a parity target or release gate.

- Check remaining [presentation export](gui/toolbar-buttons.md) restriction
  presets and [SVG/PNG parity](protocol.md#single-page-plasmid-figure).
- Check [cut-to-cut label dragging](gui/map-interactions.md#select-between-restriction-cuts)
  on native linear and ring maps, including both arcs and cancellation.
- Check the opt-in [Kozak context marker](gui/dna-window-panels.md) on native
  linear and circular maps, including reverse-strand CDS starts.
- Verify the [read-only preview](glen_next_verification_handoff.md#read-only-sequence-file-preview)
  on native hosts: [export the displayed record](gui/loading-and-creating-sequences.md#preview-a-sequence-file)
  as SVG, GenBank or EMBL without importing checked rows. Verify
  [map sets](cli/projects.md#restriction-enzyme-display-sets), JSON exchange and unchanged analysis defaults.
- Verify [binary DNA feature display names](sequence_format_parity.md#binary-snapgene-dna)
  in Viewer 9.0.1 with and without explicit labels. Keep 7.1.1 as fallback only.
- [Gibson comparison: macOS 5/5 at `0ea5ddf3`](glen_next_verification_handoff.md#native-macos-gibson-fragment-comparison-at-0ea5ddf3).
  Windows remains unverified. Check [two-map](gui/map-interactions.md#compare-spans-on-two-dna-maps)
  reverse and origin-spanning selections.
- Verify [two-fragment cloning](gui/gibson-workspace.md) on a native host:
  direct ligation, Gibson preview/apply, read-only In-Fusion preflight and
  the [direct product-map primer check](gui/gibson-workspace.md#check-an-existing-primer-pair-on-the-product).
- Verify [primer inventory](glen_next_verification_handoff.md#primer-inventory)
  save/reopen, Undo/Redo and shared-operation parity without implying stock
  from a design or order draft.

#### SnapGene 9 Adoption Candidates

In priority order, informed by the [9.0 release notes](https://www.snapgene.com/updates/snapgene-version-9-0-0):

1. Review the literature source tooltip after the
   [macOS library save/reopen smoke](glen_next_verification_handoff.md#portable-primer-libraries-macos-acceptance).
   Verify [targeted qPrimerDB lookup](cli/primers.md#look-up-one-gene-in-qprimerdb)
   in the native library window. Keep membership distinct from stock,
   annotation and assay validation.
2. Verify [selected sequence-file imports](gui/loading-and-creating-sequences.md#preview-a-sequence-file)
   on native hosts: multi-record selection, changed-file refusal and one Undo.
   Keep recursive folder indexing deferred.
3. Verify [circular map rotation](gui/map-interactions.md#rotate-a-circular-map)
   on a native host with a selected feature and restriction-cut interval.
   Include [split map/text views](gui/map-interactions.md#split-the-map-and-sequence-text)
   and circular fit/zoom with dense restriction labels and the GC track visible.
   Metadata, tooltip and trace polish follow demonstrated need.

Cloud CRISPR scoring is not an adoption candidate.

## Phase E: Integration Polish And Deferred Policy Items

Reduce distribution risk through reproducible native/container receipts,
headless MCP smokes and truthful installation docs. Capture/viewport consent,
translations and small-window fonts require native review; no new screenshots
are authorized by this roadmap.
See [release procedures](release.md).

## Phase F: Interpretation Later

Keep [interpretation](evidence_bound_reporting_plan.md) inspectable, bounded and separately approved before
mutation. Verify E0/E1/E2.0 together before extending preview reuse.
For read-end/exon-locus and C1-C4, verify only unproved native/data/
release boundaries; preserve original hypotheses, counts, bindings and caps.
See [remaining evidence navigation](glen_next_verification_handoff.md#roadmap-detail-navigation-2026-11-20).

Image-to-state proposals, richer findings, cohort reasoning and wet-lab digital
twins are later work. Rendered geometry is not physical fit or biological
validity; no private archive regeneration or new data run is authorized.
See [robotic simulation plan](robotic_wetlab_simulation_plan.md).

## Parking Lot

These are unselected follow-ups, not release commitments or execution authority.
Existing implementations retain their own verification ledgers.

- Verify the [bench calculator](protocol.md#bench-calculator) natively, including
  A260 path length and composition-based molar mass. Keep mass-concentration
  dilution and [OD600 cell counts](vectorbuilder_bio_tools.md) separate.
- Verify [assembly origins and selective adoption](gui/serial-gel-ladder-view.md#preview-a-restriction-digest) natively.
- Sequence-design GUI, codon objectives and a verified standalone compiler
  contract: [scope](dna_sequence_optimization_plan.md).
- Full-taxdump indexing and separately reviewed objective selection beyond
  [descriptive codon-usage assessment](codon_optimization_plan.md).
- Non-ATG initiation and explicit recoding evidence for
  [native genomic codon profiles](cli/protein-evidence.md#genomic-codon-profiles).
- [Sherlocc-style family comparisons](protein_domain_codon_profiles_plan.md#later-topology-and-family-level-questions).
- TSS original-input rescoring, shared-scale/PDF checks and source acceptance:
  [profiles](tss_tfbs_profiles.md#rescoring-existing-reports).
- A bounded representative Simple-PCR native smoke preset.
- Stream/index UniProt transcript inventory and bound finalization progress.
- Extend semantic GUI IDs and candidate tutorial gates; review Gibson/dotplot.
- Provenance-complete array evidence and approved transcript-study execution.
- Readiness-bound agent tutorial actions and explicit receipt replay.
- Optional OS credential storage and a bounded quota-generation probe.
- Separate opt-in coding-agent mode with workspace scope, diff review and
  rollback, never inherited Assistant execution authority.
- Opt-in Mistral conformance without implicit model calls.
- Restriction cut-offset/usage audit, detail popovers and linear-SVG clipping.
- Portable report/finding inspection and exhaustive operation-effect metadata.
- Graph-inspectability and operation-effect metadata for non-sequence mutations.
- Larger cohort/locus navigation without collapsing reads or hard-coded genes.
- Explicit observed-junction `relative_to`; separate spliced-view conflicts.
- Vendor protocols, scheduling, quantities and dated offers beyond synthetic
  time/cost breakdowns.
- Cross-gene homology anchors, extensible gene groups and ontology bridges.
- Provider/CRO integrations and redistributable Luebeck vector resources.
- VKORC1/Factor X companion after constructs, controls and readouts are agreed.
- Bind SERPINE1 comparisons to actual insert/vector and CUT&RUN manifests.
- Primer walking, contig management and helper-construct terminology cleanup.
- CUT&RUN controls, replicates, calibrated differentials and whole-genome input.
- Quantitative Ensembl/ENCODE lanes with assay, units and context retained.
- Deeper Primer3/preflight, virtual PCR, multiplex, LAMP and allele-specific
  assays: [audit](primer3_parity_audit_20261103.md).
- Global RT-PCR redesign over genome/transcriptome evidence and explicit QC:
  [staged plan](rt_capture_primer_redesign_plan.md); supplied-pair checks follow
  the [compatibility plan](primer_blast_local_compatibility_plan_20261116.md#revised-minimal-commit-order).
- Advanced/Mutagenesis handoffs, persisted views and derived single-primer
  inspection: [residual scope](primer_design_specialist_plan.md).
- GuideRNA search execution and cross-backend ranking (after the
  provenance-bound, read-only report import),
  macro packaging and separately approved base/prime S2:
  [editing preparation](base_prime_editing_preparation.md).
- Lifecycle extensions beyond Slice 3-6: opaque wrappers, queues, durability
  and broader exporter safety.
- Cross-tool comparison and separately assessed JS plain-JSON ingress.
- Measured gels: remaining native checks, coefficients/masks, scaled references,
  vendor traces, D5000, ratios and replicate inference; no enrichment claim.
  [Cross-ladder permission](decisions.md#cross-ladder-residual-policy) does not
  approve real coefficients or masks; see [gel boundaries](gel_workbench.md).
- Maintenance automation.
- Local server/browser ownership; WebAssembly later.
- More collection adapters over shared policies:
  [collection plan](gui_gene_set_collection_operations_plan.md).
- Verify [G1-to-G2 handoff](gui/gene-set-inspector-and-collection-operations.md), [G2 counts and G2.1 references](cli/gene-sets.md).
  Windows: [G3 overrepresentation](gene_set_retrieval_producers_plan.md#g3-offline-acceptance), withheld rows and family correction.
  G4 catalog/CLI/MCP; [G16](gene_set_retrieval_producers_plan.md#g16-offline-acceptance)/[G17](gene_set_retrieval_producers_plan.md#g17-offline-acceptance) Windows/Linux, authentic G17; [G18 GUI](gene_set_retrieval_producers_plan.md#g18-offline-acceptance)/[G19](gene_set_retrieval_producers_plan.md#g19-offline-acceptance).
  Check [G5 details](gui/gene-set-inspector-and-collection-operations.md) and [G6 limma](protocol.md#local-limma-selection-g6) on
  [Windows](gene_set_retrieval_producers_plan.md#g5-and-g6-offline-acceptance) at 1280x800 and 1920x1080.
  Native macOS/Windows 1280x800, 1920x1080: [G7](gene_set_retrieval_producers_plan.md#g7-offline-acceptance)/[G8](gene_set_retrieval_producers_plan.md#g8-offline-acceptance), [G9/G10](gene_set_retrieval_producers_plan.md#g9-and-g10-offline-acceptance), [G11/G12](gene_set_retrieval_producers_plan.md#g11-and-g12-offline-acceptance), [G13](gene_set_retrieval_producers_plan.md#g13-offline-acceptance)/[G14](gene_set_retrieval_producers_plan.md#g14-offline-acceptance)/[G15](gene_set_retrieval_producers_plan.md#g15-offline-acceptance); verify authentic G10/G14 interactively.
  Preserve explicit universe, mapping/context provenance, unresolved counts and multiple-testing correction; no causal claim.
- Reporter boundary/native-cloning QA with real peaks, controls and cohorts:
  [selector](reporter_fragment_selection.md).
- Regulatory-partner calibration, background cohorts, ontology and distal
  evidence, preserving the exact-hit audit layer.
- Paralog resolution only with a concrete consumer and relationship provenance.
- RNA panel throughput, queues/attachment and primer-payload calibration:
  [processing plan](rna_panel_gui_processing_plan.md).
- Observed-structure/J1 affected-source verification; J2/J3 stay owner-gated:
  [junction plan](observed_junction_consequences_plan.md).
- [Synonymous motif and digest preview](protocol.md#synonymous-restriction-report-prototype):
  [macOS motif preview verified](glen_next_verification_handoff.md#native-synonymous-restriction-preview-at-77c207cc).
  Revisit `site_present` in v2; dedicated CLI deferred.
- Catalog annotations: [macOS cache batch/Undo at `c7a8c84a`](glen_next_verification_handoff.md#native-macos-catalog-batch-and-undo-at-c7a8c84a)
  needs no rerun. Native Windows, adopted class/color, the added/unchanged
  row display and explicit multi-record GenBank/EMBL selection remain open.
- Termination catalogs/calibration, circular-complete scans and dedicated GUI:
  [termination plan](transcription_termination_annotation_plan.md).
- Glossary/help inversion from typed descriptors:
  [remaining discovery work](introspection.md#12-deferred-follow-up).

## Scope And Session Close

- Do not add private proposal, grant, sequencing or unrelated paper/figure work.
- No broad engine extraction, GUI redesign or speculative protocol expansion
  without a selected task; keep business logic engine-owned.
- Do not add a `Done` entry. Move completed work directly to
  [CHANGELOG.md](CHANGELOG.md); durable rules belong in [decisions.md](decisions.md).
- Migrate detailed evidence before expanding this file; retain open requirements
  through [handoff navigation](glen_next_verification_handoff.md#roadmap-detail-navigation-2026-11-20).
- Run `scripts/maintenance_chore.py session-close --plan PATH_OR_LABEL`;
  report warnings and actual tests, without changing source-bound verdicts.
