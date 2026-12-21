# GENtle Architecture (Working Draft)

## Multi-Locus RNA Panel Boundary

`engine/analysis/rna_panel` is a separate portable nomination contract, not an
extension of the single-coordinate `RnaReadInterpretationReport` or a second
aligner. It reuses mature-transcript geometry and Rust-Bio sparse chaining.
Its strict streaming intake hashes the same compressed bytes it parses; each
verified input unit streams nominations to sidecars rather than retaining reads
in memory. Independent locus/member identities, ambiguity and explicit resource
failures survive every adapter. Synthetic tutorial preparation, inspection and
cancellation also live at this shared boundary, so no tutorial stage requires
an inner agent to run OS Python/touch commands. Source sequences stay unchanged;
external writes retain confirmation. See [the invariant](decisions.md#independent-locus-fastq-panel-nominations)
and [the protocol](protocol.md#multi-locus-fastq-screening).
The report-only summary uses this same boundary: count each class/member
co-nomination set once, expose overlapping per-member support separately, retain partial
source status and reject duplicate input hashes. No FASTQ reread, molecular
abundance estimate or adapter-local reassignment is introduced.
Partial seed co-nomination is not whole-read compatibility, even with one
candidate's junction support. V2 preserves joint class/member counts; v1's
lost association remains unresolved. Named missing inputs and per-sample
coverage distinguish unassessed from zero. Request-bound throttled cancellation,
read-ahead-labelled byte progress and explicit bounded summary-table verification
live here, not in adapters. Default inspection remains metadata-only.
Post-start marker failures are explicit control-error outcomes, retaining
verified units and source diagnostics without converting the failure into
authorized cancellation, successful analysis or biological absence. Summary
and agent consumers preserve that distinction; data/resource failures are
not broadened into partial-result recovery.
The native RNA-panel editor projects shared source discovery and build requests,
not a GUI-owned transcript index. Read-only source discovery is also available
through shared-shell `panel-build --list-sources`. Optional base-panel extension
revalidates original loaded source hashes and writes a new immutable panel;
source changes/removals require explicit recomposition. Earlier screens/counts
never acquire a new competitor universe implicitly. GUI workers remain snapshot-
bound and do not hold the engine lock during panel construction or file I/O.
The existing gene-set resolution is the target operand; per-locus source and
transcript selections are reference bindings, not a second gene-list model.
Exact resolution hashes, annotated stable IDs and explicit reference contexts
govern the binding. Optional project registration retains validated immutable
panel snapshots in metadata through the same engine operation, with normal
undo/redo. GUI and SVG lineage projections show the set, source DNA and parent
panel relationships without probing external files. External file publication
and project registration are separate effects: undo cannot remove files, and a
stale detached commit must disclose a possibly written but unattached file.
Managed standalone screen/summary jobs are now the explicit artifact-only
exception: their self-describing published evidence is retained without a live
engine/journal merge. Ordinary project edits cannot stale that evidence, nor can
its retention stale another detached job. Mutation jobs keep their original
guards. Shared result bindings distinguish submitted/effective requests and
panel/report identities; metadata inspection can verify the expected binding
without rereading manifests, original FASTQ or current locus records. Observation
and marker control have separately bounded host lanes; neither is run on the
paint thread or gated by full execution slots. Native Prepare/Screen/Runs/
Inspect/Export pages project the same shared contracts. UI edits cannot change
an approved in-flight request; closing the view is not cancellation. Explicit
saved-file reopening is not worker recovery. Integration acceptance is tracked
in [the implementation ledger](rna_panel_gui_processing_plan.md).

## Publication projections

Multi-gene publication output follows a request → resolved report → renderer
boundary. File resolution and primer-table normalisation happen once. Web and
print renderers consume the same record, preserving gene order, primer rows,
captions, figure inventory, and provenance. Bespoke analysis scripts may
prepare evidence inputs but must not maintain a second publication data model.

Last updated: 2026-05-07

This document describes how GENtle is intended to work and the durable
architecture constraints behind implementation choices.

It has two goals:

- Human-readable architecture guide
- Stable record of architectural decisions and invariants

Related shared documents:

- `docs/protocol.md`: operation/state/result contracts
- `docs/roadmap.md`: current release gate, next priorities, and execution
  phases
- `docs/decisions.md`: durable architecture and implementation decisions
- `docs/CHANGELOG.md`: completed-work history migrated out of the roadmap

## 1. Product intent

GENtle is a DNA/cloning workbench with multiple access paths:

- GUI for interactive use
- JavaScript shell for scripted experiments
- Lua shell for scripted experiments
- Python module wrapper for scripted/notebook automation
- CLI for automation and AI tools
- MCP server route for tool-based AI integration, including capability
  discovery/negotiation (`tools/list`, `capabilities`)

The long-term requirement is strict behavioral parity:

- The same biological operations must run through the same core routines,
  regardless of entry point.
- This document does not describe any current protocol that could be used
  to change the human genome or that of animals or plants.

Cartoon-projection maturity is a separate capability-registry dimension:

- `absent`: no claimed molecular-cartoon projection; this is the conservative default for legacy rows.
- `summary`: a passive visual summary exists, without identity-bearing interaction evidence.
- `interactive`: stable semantic targets resolve to exact project objects or explicitly report a report-scoped field.
- `verified`: interactive behavior plus reproducible native and headless/SVG tests prove the acceptance criteria below.

A verified cartoon must project the same engine/report facts and stable operation/sequence identities, perform no independent biological inference, preserve inputs, intermediates, outputs, warnings and nonclaims, and distinguish real project-object navigation from report-scoped entities. Open, render, scroll and hit-test are read-only: project bytes, mutation revision, dirty state and undo/redo remain unchanged. Native and deterministic SVG/headless projections must both be tested. Existing capabilities remain `absent` unless evidence supports a stronger explicit claim.

Adapter parity policy — three levels:

- Engine capability parity (strict):
  - Every operation is part of one engine-owned set.
  - Adapters do not own additional operations.
- Reachability parity (strict):
  - Every operation is invokable from every adapter via the shared shell
    pass-through: GUI Shell window, `gentle_cli shell '<command>'`, MCP
    shell-like routes, and JS/Lua shell wrappers.
  - No operation is reachable from one adapter and not another.
- First-class surfacing (per-adapter):
  - Each adapter independently chooses which operations get prominent
    affordances, such as menu items, named CLI subcommands, MCP `tools/list`
    entries, or ClawBio skill operations.
  - This is allowed to differ by design and reflects the adapter's UX nature:
    GUI surfaces operations whose value is inspecting reasoning, lineage, and
    decisions, plus tactile workflow steps a user wants to drive
    interactively.
  - CLI/MCP surfaces workflow-preparation operations, batch/parameter-sweep
    operations, and one-off operations an agent typically reaches for.
  - ClawBio surfaces a curated agent-friendly skill set, deliberately narrower
    than CLI/MCP.
  - JS/Lua surfaces scripting-natural operations; coverage depth tracks the
    feature gate.
- A row that is "not first-class" on a surface is not a parity gap.
- A row that is "not reachable" on a surface is a parity gap.

Wet-lab semantic rule (target model):

- A main DNA window represents a wet-lab container (tube/vial), not a single
  guaranteed molecule.
- A container may hold multiple candidate molecules/fragments.
- Filter-like steps (PCR, gel extraction, in silico selection) produce a new
  container with a narrower candidate set.

Sequence collection subject rule (target model):

- A set of sequences should be treated as a first-class engine-owned subject,
  not as a GUI-only convenience loop over single-sequence actions.
- Gene sets are one producer of such subjects: they resolve catalog groups,
  explicit members, local external mappings, genomic neighborhoods, or
  deterministic samples into auditable member rows. They are not a separate GUI
  object class with private behavior.
- Portable collection members refer to report-owned biological-context rows
  rather than duplicating assembly/annotation metadata on every member.
  Coordinate- or reference-sensitive lifted operations must declare whether
  they require a homogeneous context and reject missing or mixed contexts
  before biological work begins. A membership-only fingerprint is never a
  substitute for comparing those contexts.
- Existing collection-like concepts keep their own semantics:
  - logical sets preserve membership and provenance without implying physical
    mixing
  - pools/containers represent one sample that may contain multiple molecules
  - arrangements preserve semantic order for lanes, racks, plates, or other
    experimental layouts
  - alignments preserve member order plus aligned-column correspondence
  - derived collections preserve source-member provenance for subsequences,
    promoter windows, fragments, amplicons, and neighboring loci
  - storage collections preserve physical placement through containers,
    arrangements, racks, and future inventory/freezer views
- Cross-species ortholog mappings remain a specialized, evidence-bearing
  contract rather than a generic relationship inferred from matching symbols.
  Mapping endpoints may cite report-owned biological contexts; context
  agreement constrains taxon/reference interpretation but does not itself
  establish orthology, paralogy, or functional equivalence. Provider-specific
  relationship/confidence values remain preservable even when GENtle cannot
  classify them into a canonical vocabulary.
- Any operation that is valid for one stored sequence should declare how it
  lifts over a collection before a prominent GUI affordance is added:
  map per member, combine/pool, compare/align, arrange/place, derive new
  members, or reject with a typed reason.
- GUI, CLI, JS, Lua, Python, MCP, and agent routes must call the same lifted
  engine/shell operation path. Adapters must not implement their own hidden
  per-member loops with different readiness, error, or provenance behavior.
- Detailed implementation plan:
  `docs/gui_gene_set_collection_operations_plan.md`.

Primer/oligo identity rule (target model):

- A PCR primer should not be modeled as only a DNA string.
- In a cloning workflow, a primer appears in progressively more concrete forms:
  - concept: once PCR is chosen, the workflow requires primer roles such as
    forward and reverse primer; qPCR additionally requires a probe role when a
    probe-based assay is selected.
  - retrieval/design constraint: once the region or amplicon to amplify has
    been selected, each role becomes a constraint on a substance to retrieve,
    design, order, or select from local stock. This constraint includes the
    binding window, orientation, acceptable length/Tm/GC/specificity,
    admissible tails or modifications, and local/vendor availability.
  - instantiation: once a candidate is chosen, the constraint is satisfied by a
    concrete oligo design with sequence, coordinates, diagnostics, provenance,
    and later material status.
- Current primer-design operations bridge the constraint-to-instantiation
  boundary in silico: `DesignPrimerPairs` and `DesignQpcrAssays` persist
  deterministic reports and may materialize graph-visible primer/probe sequence
  artifacts for accepted candidates.
- Such in-silico instantiations are not evidence that the oligo exists in the
  lab. The project [primer inventory](protocol.md#primer-inventory) binds a
  local record ID to a saved design. After `designed`, the user records
  `reviewed`, `ordered`, `received`, `available_locally` and `consumed` in order
  with a local evidence reference for each step. This changes neither PCR
  design nor an order form. Identical sequences do not merge inventory records.
- Primer/probe ordering should be modeled as a batch artifact, analogous to an
  assembly or arrangement: multiple concrete oligo instantiations can belong
  together in one reviewed order form because they share one experimental
  purpose, provider route, commercial context, or bench timing.
- An oligo order form is neither a wet-lab container nor a silent vendor
  submission. It is a logistics/procurement artifact with stable line-item
  order, shared order metadata (for example scale, purification, delivery
  channel, provider route), and links back to the primer/qPCR reports, pair or
  assay ranks, roles, and sequences that justified each line item.
- Identical or near-identical oligos from different PCR intents may be
  de-duplicated or intentionally kept separate only by an explicit review step;
  the default should preserve provenance and make grouping decisions visible.
- GUI, CLI, JS, Lua, Python, MCP, and agent routes must preserve this
  distinction. No adapter may silently equate a planned primer or persisted
  design artifact with physical stock.

Project fact-graph planning rule (target model):

- Agent-facing planning should converge on an engine-owned structured project
  fact graph rather than relying on an LLM to interpret prose state summaries.
- Human-readable preconditions and expected outcomes remain useful comments for
  users and AI systems, but deterministic planning needs parallel typed logic:
  `precondition_expr` for readiness checks and `expected_effects[]` for
  post-execution verification.
- Negative biological or design requirements must be proof-backed positive
  facts when possible. For example, "no EcoRI site in this insert" should be a
  `restriction_site.absent` fact with subject, enzyme, coordinate range, and
  basis report, not an inference from a missing restriction-site feature.
- The planner should treat unknown, present, and verified-absent as distinct
  states. Missing state means unknown unless a complete-enough verification
  report establishes absence for the stated scope.

Rack-placement rule (target model):

- An `arrangement` describes semantic sample order for one experiment
  (for example ladder/vector/insert/product), not the physical carrier by
  itself.
- A `rack profile` describes the physical carrier shape independently from the
  experiment:
  - row/column dimensions
  - coordinate naming
  - fill direction
  - reserved/blocked positions
- Built-in rack profiles should explicitly include common bench carriers such
  as small tube racks, 96-well plates, and 384-well plates.
- Custom rack geometries should layer on the same persisted snapshot model
  (`rows`, `columns`, coordinate scheme, fill direction) rather than forcing a
  second physical-placement abstraction.
- Multiple arrangements may share one physical rack; rack placement must
  therefore stay separate from experiment identity.
- Where GENtle already has plate-coordinate conventions (for example existing
  `Plate384` CSV export support), rack placement should reuse the same
  coordinate vocabulary instead of inventing a parallel naming scheme.
- A1-style row labels may extend beyond `Z` as `AA`, `AB`, ... when custom
  carriers exceed 26 rows; this is still the same coordinate vocabulary, not a
  second naming scheme.
- Physical rack placement should consume arrangement order rather than
  re-describing sample meaning in a second disconnected structure.
  Persisted rack entries therefore point back to:
  - `arrangement_id`
  - arrangement-local order index
  - one occupant (`container` or `ladder_reference`)
- Serial arrangements may keep one canonical `default_rack_id` so the same
  experiment order has a deterministic draft physical placement without
  preventing later reuse on shared racks.
- Rack/arrangement label export should stay engine-owned as well:
  - GUI and CLI choose among shared deterministic label-sheet presets
  - sheet geometry must not live only in one frontend adapter
- Physical rack fabrication/export should stay engine-owned too:
  - printable carrier templates are downstream projections of the same rack
    snapshot, not a second physical-placement model
  - the same linked arrangement/rack-placement records should be consumable by:
    - planning/fabrication SVG
    - presentation/isometric SVG
    - label/front-strip export
    - parameterized 3D/OpenSCAD export
    - simulation-facing JSON export and future simulation adapters
- Quick rack-authoring templates should also stay engine-owned:
  - they are convenience overlays on one persisted rack snapshot
  - they may adjust fill direction and blocked coordinates together
  - they must not create a second competing placement model
- Rack editing should remain order-preserving by default:
  moving one sample or one arrangement block shifts neighboring occupied
  positions in fill order rather than encouraging arbitrary free-floating holes.

Strategic aims:

1. Keep one deterministic engine contract across GUI, CLI, JS, Lua, Python,
   and MCP.
2. Preserve provenance so every derived result can be traced and replayed.
3. Make every process exportable as a human-readable protocol text that a
   technical assistant can follow step by step (inputs, operations, expected
   outputs, and checkpoints).
   - The first shared implementation is `ExportLabAssistantInstructions`, which
     turns operation-journal rows plus sequence/container state into a Markdown
     handoff with material IDs, design-derived steps, checkpoints, safety scope,
     and record-keeping notes.
4. Support optional, explicit screenshot artifact generation for documentation
   and progress communication without weakening default safety boundaries
   (compile-time feature gate + explicit runtime opt-in).
5. Provide context-sensitive hover descriptions for actionable GUI buttons so
   control intent is explicit and shared button references are unambiguous.
6. Require explicit provenance documentation for all test data fixtures so
   source/reconstruction and usage context are always clear.
7. Support optional per-window-type visual identity cues (subtle monochrome
   image backdrops + color accents) without harming scientific readability.
8. Make sequence/feature transfer pathways explicit and deterministic,
   including in-app selection extraction and planned cross-application
   clipboard interchange through the same engine operation contracts.
9. Keep low-latency sequence inspection state-optional when biology does not
   require persisted project context:
   - if an operation only needs sequence letters, optional topology, and an
     optional local span, the shared engine contract should accept either:
     - a stored `seq_id`, or
     - inline ASCII sequence text through the same operand model
   - GUI selection actions, CLI/shared-shell calls, MCP/agent wrappers, and
     external tools such as ClawBio/OpenClaw should all reuse that same
     contract rather than forking separate "quick scan" logic
   - promoting an inline/stateless inspection result into project state
     remains an explicit second step, not an automatic side effect

Biological-extension composition rule:

- A request for a related assay, adjusted search policy, or new evidence
  interpretation must first be classified as an existing parameter, a
  composition of existing engine services, or a missing biological primitive.
- Reusable transcript, coordinate, candidate, scoring, and evidence helpers may
  remain non-exported source-level seams. Document their biological invariant
  for `cargo doc --document-private-items`, but do not expose private Rust names
  through runtime introspection as an accidental wire contract.
- Promote only the stable biological decision to a versioned request/report
  and shared `Operation`. Adapters collect inputs and present the report; they
  do not reproduce the constituent biology.
- Capability descriptions, readiness, protocol docs, explicit non-claims, and
  deterministic edge tests must make the extension understandable without
  reverse-engineering a frontend callback.
- The implementation workflow and current source seam inventory are documented
  in `docs/biological_extension_guide.md`.

Circular ORF / map coordinate invariant:

- The legacy `OpenReadingFrame` record retains 0-based inclusive `from`/`to`
  bounds in reference-strand order, including the stop codon. `from > to`
  means an origin crossing on either strand, not reversed bounds to sort.
- Shared ORF helpers convert these records to half-open, unrolled bounds or
  origin-split spans for GUI and SVG consumers. Detection reads every codon
  base topology-aware and limits a prediction to one molecule-length traversal.
- Feature segments use 0-based half-open boundaries; an exclusive end equal
  to sequence length must not collapse to zero. Human feature hover labels
  convert to 1-based inclusive coordinates only at presentation.
- Desktop map rotation is window-local presentation state. Drawing and pointer
  input use inverse transforms; sequence coordinates, project state and exported
  maps are unaffected.
- Predicted ORFs remain separate from annotation-backed CDS interpretation;
  their existence does not establish translation or protein function.

Test-data provenance rule:

- Every committed test fixture (for example under `test_files/` or `tests/`)
  must have clear provenance documentation.
- Documentation must include at least:
  - exact upstream/source reference when known, or an explicit statement that
    it is synthetic/hand-crafted
  - deterministic self-creation/retrieval steps
  - where in GENtle the fixture is used (runtime path, parser path, and/or
    test names)
- New fixture files are not considered done until this provenance note exists
  in a nearby README or equivalent fixture manifest.

Sequence-format policy (shared annotated records, XML additive):

- GenBank and EMBL are peer annotated nucleotide interchange formats over the
  same internal record. Format-specific adapters must not duplicate annotation
  biology; both exporters share INSDC location/qualifier serialization. FASTA
  is deliberately sequence-only, not an equivalent annotation export. See
  [parity scope and metadata limitations](sequence_format_parity.md).
- XML support is additive and must normalize to the same internal structures
  used by GenBank import before touching business logic.
- The first XML scope is sequence + feature/annotation import only (no
  format-specific behavior divergence).
- XML parser adapters should target explicit NCBI dialects (`GBSet/GBSeq`,
  `INSDSet/INSDSeq`) and reject unknown dialects with clear diagnostics.
- Cross-format fixtures must remain small and paired (same biological content
  across `.fa`, `.gb`, `.embl`, `.xml`) so parity tests can detect semantic drift.
- Proprietary or binary parser logic that has value beyond GENtle itself
  should live in a headless reusable crate whenever practical.
- GENtle should then depend on that crate only through a thin adapter boundary
  into shared engine state instead of re-embedding parser behavior inside GUI
  or engine adapters.

Information-preserving transfer default (decision):

- Default behavior for import/retrieval/transcode paths is to preserve and
  transfer relevant structured biological information (sequence + annotation)
  whenever source data contains it.
- For genome-region retrieval specifically, annotation projection defaults to
  `annotation_scope=core` when unset.
- `annotation_scope=full` is available for richer transfer and can be paired
  with `max_annotation_features` to keep payload size bounded.
- Opt-out is allowed when associated data volume is large and not immediately
  relevant to the active cloning task, but this must be explicit at the call
  site.
- Gene-level annotation is considered core cloning context and should not be
  omitted by default.
- One-off remote region retrieval is allowed for fast, explicit locus/ROI
  questions, but it must materialize the sequence through the same engine
  state/provenance contract as prepared-reference extraction.
- Prepared local references remain the preferred path when callers need
  repeatable, annotation-rich context; remote region fetches should therefore
  record their REST source and anchor orientation clearly instead of pretending
  to be local catalog products.

Internal-first execution rule:

- When GENtle already exposes a shared engine/CLI/GUI route for a biological
  task, development, tutorials, figure generation, and agent workflows should
  prefer that internal route before reaching for an ad-hoc external tool.
- The main motivation is bug-finding: exercising the internal path is how we
  discover missing metadata, clipped intervals, awkward command surfaces, and
  parity gaps before users do.
- External tools remain acceptable for upstream validation, reproducibility
  checks, or bootstrapping when the internal route is genuinely unavailable or
  unreasonable.
- If an external path is materially easier than a nearby internal GENtle path,
  treat that as a product signal:
  - improve the internal path,
  - or explicitly de-emphasize/remove the partial local path,
  - but do not silently let the external workaround become the de facto
    product behavior.

External-service integration rule:

- Vendor/CRO/eProcurement integrations must enter GENtle through provider-
  neutral, engine-owned service request/status/artifact contracts.
- Protein-expression handoffs build the canonical neutral delivery request
  from stored product evidence and supplied reviewed requirements, never a
  vendor example. V2 separates that draft from optional, explicit provider
  binding; missing permission, ambiguous product identity, provider exclusions
  or absent catalog capabilities withhold provider actions. V1 remains readable.
  An unusable or unresolved product has no service draft. Drafts retain observed
  CDS evidence and unresolved protein-to-DNA decisions; reviewed requirements
  are requests, not designed constructs or predicted expression. Quote suggestions
  additionally require canonical local preflight eligibility and quote support.
- Provider-specific adapters (for example GeneArt) translate those contracts to
  official APIs or dashboard handoff packets; GUI/CLI/MCP/ClawBio must not
  hard-code vendor-specific biology or commerce behavior.
- Routine provider behavior, channel definitions, template mappings, validation
  rules, delivery/QC hints, and required follow-up policies belong in
  overlay-discovered provider config catalogs (`assets/`, system, user, then
  project) rather than in GUI/CLI adapters. Later catalog sources may override
  earlier provider ids, and doctor routes should expose provenance/debug output.
- Credentials, purchase-order values, shipping details, and account enablement
  state stay out of project state. Project state may retain only explicit
  provider project/order identifiers, redacted receipts, lineage links, and
  user-approved artifacts needed for replay/audit.
- Direct vendor submission or ordering is mutating external behavior and must
  require explicit confirmation, stronger than ordinary local project
  mutations. Quote/dashboard handoff remains the safe default when API support
  or account enablement is uncertain.
- Primer/probe order forms should enter this layer as provider-neutral
  order-batch artifacts. Provider adapters may translate the batch into a
  Metabion WOP/email+Excel packet, a GeneArt dashboard/API request, or another
  configured route, but the project-facing artifact remains one reviewed batch
  of oligo line items with lineage links.
- External-service operations that wait on remote processing should use the
  same inspectable progress/status/cancel/artifact posture as other
  long-running GENtle work, even if provider-side cancellation is represented
  only as a local "cancel polling / mark abandoned" action.

Shell modularisation rule:

- Shared shell syntax and discoverability contracts should move into
  `crates/gentle-shell` as soon as they are root-independent.
- While the full engine still lives in the root crate, root
  `engine_shell` remains the execution compatibility layer and re-exports
  shell-owned contracts for older call sites.
- The full typed `ShellCommand` parser may move before the executor only after
  all command field types it needs live in root-independent crates, preferably
  `gentle-protocol`.
- When a command field type moves to `gentle-protocol`, its stable spelling
  helpers (`as_str`, labels, extension inference, and similar adapter-facing
  methods) move with it; lower adapters must not recreate those mappings.
- If shell parsing needs aliases for an engine-owned contract enum, those alias
  parsers should live with the shared contract when they are stable enough for
  cross-adapter reuse; avoid parallel shell-local and engine-local enums.
- The public shell executor boundary must remain stack-safe for test harnesses,
  CLI, GUI, MCP, and agent callers. Until the large root-crate dispatcher is
  split into smaller crate-owned executors, `execute_shell_command_with_options`
  runs the typed dispatcher on an explicitly sized worker stack and uses a
  guard to avoid recursively spawning workers for nested workflow/macro
  commands.
- The executor moves to `gentle-shell` only after `gentle-engine` owns the
  `GentleEngine` type, avoiding a dependency cycle from `gentle-shell` back to
  the root crate.

Tooltip coverage rule:

- Every actionable GUI button must include a concise, context-sensitive
  hover description (`on_hover_text`).
- This includes menu actions, toolbar buttons, dialog primary/secondary
  actions, shell controls, and strict engine operation triggers.
- Definition of done for new controls: button label + hover description
  are both present at implementation time.
- Maintenance check: scan button call sites and verify coverage before
  release (for example via `rg` over `.button`/`.small_button` call sites).

Visual consistency rule:

- Legends must map 1:1 to rendered glyph semantics (shape + color + label).
- If node/track glyph semantics change, legend text/colors must be updated in
  the same change.
- Engine-owned SVG exports should expose stable `data-gentle-role` and, where
  useful, `data-gentle-feature-kind` attributes on semantic biological glyphs
  so tests and downstream tools can inspect figures without depending only on
  text placement or raster screenshots.
- Restriction-site hover/popover UI must consume the shared
  `RestrictionSiteExpertView` detail contract rather than deriving cut
  geometry, recognition text, or site counts in GUI-only tooltip code.
- Interaction contracts should be explicit where ambiguity is costly
  (for example, click vs double-click behavior).

cDNA presentation rule:

- `cDNA` mode defaults to intrinsic cDNA evidence and must not automatically
  flood the map with contextual transcript projections.
- Contextual transcript-projection features should be tagged explicitly in
  qualifiers (for deterministic filtering across adapters/reloads).
- Showing all contextual transcripts in `cDNA` mode is an explicit opt-in
  action, not default behavior.

Interaction consistency rule:

- GUI scroll/zoom interaction must follow one cross-surface policy:
  - default wheel/trackpad motion scrolls or pans content
  - zoom is reserved for `Shift + wheel` on zoom-capable canvases
  - `Option` (Alt) + drag enters hand-pan mode on zoom-capable canvases
  - in linear DNA view, wheel/trackpad pan must support both axes:
    horizontal movement pans bp viewport; vertical movement pans rendered lane stack
- Cursor affordances must mirror mode intent:
  - `Option` hover uses hand (`Grab`)
  - `Option` drag uses grabbing hand (`Grabbing`)
  - `Shift` hover on zoom-capable canvases uses zoom cursor (`ZoomIn`/`ZoomOut`)
- Arrow keys pan active scroll surfaces; `Shift + arrows` map to zoom intents
  on zoom-capable canvases.
- Linear DNA toolbar `Fit` actions must be explicit and non-ambiguous:
  - `Fit Seq`: full sequence horizontal fit
  - `Fit Features`: geometry-based vertical fit for currently shown subsequence
- Non-zoom scroll panes should expose keyboard navigation (`Arrow`,
  `PageUp/PageDown`, `Home/End`) when the pane is active and text fields do not
  hold keyboard focus.
- Temporary compatibility aliases are allowed (for example legacy
  `Cmd/Ctrl + wheel` or `Space + drag`) but must be documented and treated as
  transitional.

Window visual identity rule:

- Backdrop styling is decorative and optional; it must never reduce readability
  of sequence/map labels, controls, or quantitative overlays.
- Window-role gradients must remain stable (`main`, `sequence`, `splicing`,
  `pool`, `configuration`, `help`, `agent assistant`, `synthetic biology`,
  `PCR designer`) and
  should not encode scientific semantics.
- GUI theme tokens must keep decorative window-surface colors separate from
  biological/analysis colors such as strand, feature, node, warning, and
  success semantics.
- Scientific canvas fills/strokes must be mode-aware for both light and dark
  egui visuals instead of hard-coding a color that only works in one system
  theme.
- Backdrop images are expected to be monochrome or monochrome-tinted in
  rendering, with low opacity and a fast global disable path.
- Missing or unresolvable images use one generated green-gradient placeholder;
  fallback rendering must not depend on network or local asset availability.

Discoverability rule:

- High-frequency actions must be reachable from both menus and searchable
  command surfaces (Command Palette).
- GUI status reporting should be centralized (status bar + background jobs
  panel) so long-running work is visible and cancellable.
- Hovered actionable controls should expose a stable human-readable name for
  shared debugging/support language.
- Command discoverability and documentation should be glossary-driven:
  - shell command help is generated from `docs/glossary.json` (single source of truth)
  - the help viewer should support interface/language filtering (GUI shell,
    GUI menu, CLI shell, CLI direct, JS, Lua, MCP, or all) to avoid duplicated
    manuals while keeping context-specific views.
- GUI and CLI manual topic files are authoritative. `docs/manuals.json` owns their
  ordering/groups, reciprocal topic links and legacy aliases; `scripts/manual_docs.py` projects the
  index links and embedded source inventory, not another maintained prose copy.
  The native reader paginates within each source file and searches the complete
  book. Runtime chapters must come from one complete, compatible resource root;
  otherwise use the whole embedded book, never an index-only or mixed fallback.
  Stable window Help topics are presentation metadata, separate from Agent Help,
  capture IDs, translated titles and engine/UI-intent operations. Registered
  windows must carry a documentation target. Images/tutorial artifacts remain
  installed resources, not embedded text assets.
  Both books share file-scoped anchors, whole-book Find/Copy and navigation
  history. Every topic either declares counterpart links or an explicit absence
  reason; related-topic links do not imply identical interface capabilities.
- Menu information architecture should separate sequence ingress from reference
  lifecycle:
  - `File` may include sequence ingress/start actions (for example local open,
    accession fetch, and sequence retrieval) because users treat these as
    project-seeding entry points.
  - `Genome` remains the canonical home for prepared-reference lifecycle and
    heavy analysis workflows (prepare, BLAST, track import, inspection).
- Prepared-reference inspection must remain directly reachable from
  `Genome -> Prepared References...`, and searchable as
  `Prepared References` in Command Palette.
- Prepared-cache cleanup must remain directly reachable from
  `Genome -> Clear Caches...` and from within `Prepared References...` so users
  can inspect and reclaim local prepared-cache disk usage without hunting for
  filesystem paths manually.
- Chromosome inspection currently lives inside `Prepared References...` as an
  embedded `Chromosome inspector` section (one proportional line per contig).
- Configuration dialogs with staged edits must keep primary commit actions
  (`Cancel`/`Apply`) persistently visible (not scroll-hidden) and expose an
  explicit unapplied-changes indicator.

Prepared cache cleanup rule:

- Prepared-cache cleanup is conservative by design and must operate only on
  explicit known cache roots (reference/helper `cache_dir` values), never by
  scanning arbitrary workspace paths.
- Partial cleanup modes are rebuild-oriented and may delete only derived
  artifacts (`sequence.fa.fai`, `genes.json`, BLAST DB sidecars) while keeping
  cached FASTA/annotation sources and manifests intact.
- Project state files, catalog JSON, MCP/runtime files, backdrop/runtime
  caches, and developer build artifacts (`target/`) are not treated as cache.
- Orphaned remnants may be shown during inspection but require explicit
  full-delete cleanup modes before removal.

Operation graph-inspectability rule:

- Every successful mutating operation must be inspectable in the main lineage
  graph view.
- For sequence-producing operations, inspectability means:
  - created sequence lineage nodes exist
  - parent/child lineage edges are emitted with the operation id
  - related containers/arrangements are attached when operation semantics are
    container-like
- For non-sequence operations (for example analysis/report/export), adapters
  must project dedicated graph-visible artifact nodes linked by operation id.
- Frontends must not keep operation outcomes only in status text; graph
  projection is a definition-of-done requirement.

Historical tutorial baseline rule:

- Retained tutorial outputs are historical references, not evidence that every
  later package version generated them. A version bump alone must neither
  invalidate nor relabel their generator provenance.
- For the three explicitly allowlisted synthetic transcript-panel reports,
  tutorial replay compares parsed results while projecting only
  `primer_pair_summary.selection_audit_generator_revision` and
  `primer_pair_summary.provenance.gentle_version` in `selected_assays` and
  `short_sybr_junction_assays`. Both fields must exist and form one valid,
  consistent generator identity per report. Fresh output must match the
  executing binary's package and source revision; schemas and all other data
  remain part of the comparison, including input hashes and scientific results.
- Validate each side's original raw-file checksum before projecting the three
  corresponding checksum values in the generation ledger. No blanket version,
  provenance or checksum exclusion is permitted. LF-pinned baselines and
  LF/CRLF negative controls preserve the raw-byte integrity contract.
- Newly generated files retain their actual source revision. Existing
  timestamp normalization is separate; it must not overwrite generator identity.
  A changed scientific result requires explicit review and legitimate baseline
  regeneration, not a broader ignore list. Replay compatibility, historical
  provenance and native-package/scientific acceptance are separate verdicts.

Computational artifact provenance rule:

- Persisted non-sequence computational outputs that may influence sample
  interpretation or bench decisions must not remain metadata-only.
- Such outputs should carry one stable artifact/report id plus enough portable
  provenance to answer:
  - which operation/run produced this?
  - which sequences and non-sequence inputs did it rely on?
  - which parameter regime or effective settings were used?
  - how can a GUI/CLI/agent reopen or export the same artifact again?
- Minimum portable provenance fields for persisted computational artifacts:
  - `artifact_id` or `report_id`
  - `op_id`
  - `run_id`
  - upstream `seq_id` / related sequence ids
  - external input descriptors when applicable
    (path/accession/import id and checksum when practical)
  - generated timestamp
  - request/effective parameter summary or a pointer to the stored request
- Legacy SHA-1 compatibility fields must not be computed in-process for
  external-download verification. If SHA-1 is the only available upstream
  checksum, GENtle delegates to platform tools; without such a tool the file is
  recorded as not SHA-1 verified and relies only on basic corruption/parse
  checks. `GENTLE_SHA1_TOOL` can override tool discovery, and
  `GENTLE_DISABLE_LEGACY_SHA1=1` disables legacy SHA-1 checks explicitly.
- Legacy field names such as `*_sha1` may remain readable for persisted
  compatibility, but regenerated local provenance fingerprints should carry an
  algorithm-prefixed stronger digest, currently `sha256:<hex>`, and must not
  reintroduce the Rust `sha1` crate.
- If the output is persisted and sample-relevant, it should project as a
  graph-visible analysis artifact node rather than living only in a hidden
  metadata store.
- Transient helper overlays may remain session-local only when they are
  clearly marked as derived helper state, not final scientific conclusions,
  and can be regenerated deterministically from persisted inputs/reports.

## 2. Core architecture rule

GENtle should follow a single-engine architecture:

1. `Core engine` (single source of truth)
2. `Adapters/frontends` (GUI, JS, Lua, Python, CLI, MCP server)
3. `View model/renderers` (presentation layer only)

### Non-negotiable invariant

Frontends must not implement their own cloning/business logic.
They only translate user input into engine operations and display results.
This includes MCP tool handlers.

### Optional embedded scripting adapters

The Rust-embedded JavaScript and Lua adapters are compile-time optional.

Rules:

- default Cargo builds should optimize for GUI/CLI/MCP/docs workflows and must
  not require JS/Lua runtime dependencies
- current native release packaging builds only `gentle`, `gentle_cli`,
  `gentle_mcp`, `gentle_examples_docs` and `gentle_publication_report` with
  default desktop features; embedded JS/Lua binaries are not packaged
- source builds may opt into `script-interfaces`; their separate CI checks
  remain required rather than adding those dependencies to release packaging
- embedded JS/Lua adapter modules and binaries may be feature-gated, but their
  engine contracts must remain identical when enabled
- Python remains a separate thin wrapper over `gentle_cli`
  (`integrations/python/gentle_py`) and should not pull new Rust-side biology
  logic into a dedicated Python build path
- feature-gating adapters must never be used to fork engine behavior or create
  adapter-only business logic

Compile, bundle, smoke and staging paths must agree on the effective profile.
After the successful `.11` `dev` artifact cycle, the owner's 2026-10-01 first
optimization step selected `package-opt1` for the published `.12` artifacts.
The 2026-10-13 bounded follow-up selects `package-opt2` and `target/package-opt2`
for future native installers and the headless container, irrespective of
label/publication mode (see [release process](release.md)). Keep `package-opt1`
unchanged for source-matched comparisons. Archives carry `-package-opt2`; collection
rejects recipes inconsistent with the current policy. The explicit profile
inherits `dev`, sets `opt-level=2`, `lto="off"`, 256 codegen units,
`incremental=false`, `debug=0`, assertions/overflow checks on, panic unwinding
and no stripping. Receipts bind all these settings. Rust-built package helpers
also use unoptimized installation; distribution-provided dependencies are unchanged.
The unused release profile still disables all LTO with `lto="off"`, retaining
other defaults rather than forcing a single codegen unit. Do not substitute
`lto=false`, which permits within-crate thin LTO. The explicit `release-fast`
and `bench-audit` profiles retain their definitions but are not artifact-build
profiles for this bounded optimization step. Package receipts bind
the profile, default-feature selection, additional features and binary list;
changing that recipe requires fresh exact-candidate package acceptance.

Cargo profiles must not select normal user-facing content or scientific export
content. In particular, internal `dev` installers use the same DNA-map labels,
SVG composition and RNA-read progress policy as `release`; `debug_assertions`
is not a UI feature flag. This applies to pre-1.0 packages as well, with no
automatic diagnostic-mode switch at 1.0. Explicitly requested tracing/profiling
may record the actual build configuration. Keep invariant and overflow checks
as development error detectors rather than disabling them for presentation
parity; their failure behavior and optimization-dependent timing remain distinct
from the ordinary UI/export contract.

Workspace extraction follows DEC-006/007 and does not imply dynamic linking.
Root-independent engine modules compile as ordinary Rust library crates and are
statically linked into the packaged binaries; the root crate may preserve their
public paths through compatibility re-exports. Rust `dylib` ABI coupling and
cross-platform loader policy are not accepted merely as build-memory tactics.

### Container/distribution policy

GENtle's container distribution should stay Dockerfile-first and Debian-first.

Rules:

- maintain one primary OCI image definition (`Dockerfile`) rather than
  parallel Dockerfile + Apptainer/Singularity recipes by default
- the published image is genuinely headless, built with `--no-default-features`
  and an explicit binary list, without GUI or embedded JS/Lua dependencies:
  - CLI
  - MCP server
  - documentation/example helper
  - Python wrapper availability
  - helper-tool integrations already expected by the engine (`blastn`,
    `makeblastdb`, `primer3`, BigWig conversion, RNA structure)
- prefer Debian packages whenever available; the Rust toolchain in container
  builder stages should come from Debian `rust-all`
- non-Debian additions are acceptable only as narrow, explicit exceptions when
  a shipped GENtle feature would otherwise be unavailable in the image
- GUI remains in native desktop packages; embedded scripting remains an
  optional source build. Do not build or redistribute either, Xvfb or VNC/noVNC
  in the OCI image
- Linux/Apptainer support should consume the same OCI image whenever possible
  (`docker://` / `docker-archive://`) rather than creating a separate
  packaging logic path prematurely
- GitHub/container-registry publishing is a release/distribution concern; it
  should publish the same OCI artifact that local Docker and Linux Apptainer
  users consume

## 3. Implementation status, decisions, and roadmap

Current priorities and release-gate rules are maintained in `docs/roadmap.md`.
Completed work is recorded in `docs/CHANGELOG.md`. Durable implementation
constraints and architectural decisions are indexed in `docs/decisions.md`.

Documentation distinguishes current contracts, active plans, pending acceptance
handoffs and historical results. Retire completed requests only after recording
the result, transferring open items and updating inbound links; preserve pending
scientific/platform acceptance. The [maintenance retirement checklist](maintenance_chore_plan.md#retiring-plans-and-handoffs)
defines the procedure. Embedded help must be refreshed rather than deleted.

## 4. Engine model

### State

`ProjectState` stores:

- `sequences: HashMap<SeqId, DNAsequence>`
- current sequence windows now admit DNA, RNA, and first-class protein
  sequences. UniProt integration still keeps genome-projection state in
  metadata, but imported/derived proteins may now also materialize as native
  sequence entries.
- `metadata: HashMap<String, serde_json::Value>`
  - includes in-memory candidate scoring/filter sets at
    `metadata["candidate_sets"]` (`gentle.candidate_sets.v1`)
  - on disk, candidate metadata may be a sidecar reference
    (`gentle.candidate_sets.ref.v1`) pointing to JSONL-indexed records
  - candidate sidecar load/save now uses stricter safety semantics:
    - atomic project-file writes
    - staged/rollback-aware sidecar replacement
    - strict-load opt-in via env (`GENTLE_CANDIDATE_STORE_STRICT_LOAD`)
      with non-strict warning fallback metadata
    - [Slice 6](operation_lifecycle_slice6_plan.md) preserves unresolved references
      and load diagnostics, refuses shared saves/candidate access before save-owned
      filesystem changes, and retains unavailable facts instead of false absence;
      recovery requires restoring the dependency/backup and reopening
- `lineage: LineageGraph`
  - `nodes` (sequence lineage nodes with origin + creation op)
  - `seq_to_node` (current sequence id -> latest lineage node)
  - `edges` (parent -> child derivation edges, including multi-parent ligation)
  - `macro_instances` (shared-shell macro execution records with typed bound
    ports, emitted op ids, and status)
- analysis artifacts (dotplots/flexibility tracks) are persisted in
  `metadata["dotplot_analysis"]` and projected into GUI lineage as dedicated
  analysis nodes linked from source sequence lineage nodes
- `container_state: ContainerState`
  - `containers` (explicit singleton/pool/selection containers)
  - `seq_to_latest_container` (latest container membership index)
  - `next_container_counter` (stable container id generation)
  - each container now also records whether the declared member list is
    intended to be exhaustive (`declared_contents_exclusive=true`, default) or
    whether measured/known members are only a partial view of a more complex
    mixture (`false`, needed for tissue- or lysate-derived samples)

Container semantics now exist as first-class state.
`SelectCandidate` remains explicit in-silico disambiguation when multiple
possible products exist.

When reconstructing sequence-only or partially populated container state,
allocate missing singleton IDs in lexicographic sequence-ID order, never hash
iteration order. Preserve existing IDs, membership bindings and creation records;
repeated reconciliation must not allocate additional containers.

Display state (`ProjectState.display`) now also carries repeat, TFBS, and VCF
display/filter criteria so interactive GUI filtering and SVG export use one
shared contract.

### Operation-based execution

Clients submit operations (or workflows of operations).
Engine returns `OpResult` with:

- deterministic operation id (`op_id`)
- created/changed sequence ids
- warnings/messages

This enables:

- reproducibility
- auditability
- machine-to-machine use
- operation-level undo/redo and replay support

Scientific workflows that need human review before mutation may compose these
operations through a content-addressed proposal. Regulatory reporter-panel
planning, for example, runs native-fragment extraction, optional explicitly
scoped motif-control mutation, primer design, cloning, product validation, and
export planning in a detached engine; the reporter modality is a catalog-bound
vector choice rather than a separate biological contract. Candidate anchors
and response/motif/occupancy evidence remain distinct, provenance-bearing
records in the proposal; independent study evidence is bound through member
requests and merged without replacing sequence-derived rows. No adapter may
upgrade a motif hit to occupancy or causality. The live project and planned
construct-artifact paths remain unchanged. An
adapter may write the proposal JSON itself when the caller supplies an explicit
proposal path. The separate materialization operation recomputes the complete
proposal against current project state and bound input files, requires the
exact proposal digest, refuses existing output paths, and commits the detached
state only after every artifact is written.
Adapters may present or transport that contract but must not reconstruct the
biology or reduce approval to a boolean.

Multi-fragment regulatory-panel planning is a separate, read-only consumer of
exact persisted genomic regions. It binds both ROI identity and current
content, rejects stale local projections and mixed assemblies/releases, and
selects a bounded deterministic cover of explicitly requested pairwise
contrasts. Each sequence/context evidence family remains an independent typed
lane; unevaluated evidence cannot become a pass. Ordered fragment instances,
orientations, and spacers are not forced through the legacy single-fragment
promoter-panel materializer. A separate exact-product proposal binds full DNA,
annotations, ordered instances, omitted vector annotations and output IDs.
Its digest must be explicitly approved; fresh source validation and detached
execution make all products one atomic, undoable change. Exact designed
context replacement is not a simulated cloning reaction or a product-QA pass.

Sequence-computable regulatory-fragment evidence is populated in the same
read-only engine operation and stored as typed, content-addressed observations.
The shared renderer is a passive projection of that plan. It never recomputes
evidence or promotes an opaque report citation to evaluated status. External
Ensembl, TFBS, CUT&RUN, or chromatin content must arrive through a typed report
resolver before its lane can leave `not_evaluated`. The initial resolver accepts
hash-bound typed locus/reporter documents, checks their current sequence/anchor,
assembly and gene-annotation release, and retains original layer content and
availability. It neither runs new analyses nor equates overlap with activity.

Portable locus-evidence composition also fails closed. Every requested
occupancy/chromatin source remains represented with a typed availability state
instead of disappearing when unavailable. Predicted regulatory-score rows may
share a scale across different matrices, models, or providers only through an
exact typed cross-source calibration id and digest; display labels,
calibration prose, and matching units are not calibration contracts.

### Asynchronous Command Lifecycle

The system-wide rule is [DEC-048](decisions.md#dec-048-command-submission-and-observation-never-wait-for-execution):
command submission, execution and observation are separate across GUI, inner
agent, CLI, shared shell, MCP, JS, Lua and Python. A caller does not need to
choose a special background command to preserve responsiveness.

- Submission returns promptly with a stable command identity and current state,
  or a bounded structured rejection. Immediate feedback means independence
  from work duration, not a promise of zero wall-clock latency. Only bounded
  local admission work belongs on this path; network/disk access, large-input
  hashing, executable probes and resource validation are execution phases.
- Status/progress reads return the latest timestamped, revisioned snapshot,
  including unavailable/stale observations, without waiting for the worker,
  fresh I/O or its engine lock. Result retrieval is separate and reports when
  a result is not ready; it must not implicitly wait for completion.
- The lifecycle distinguishes acceptance/queueing, validation, waiting for
  approval or a dependency/resource, running, cancellation/termination in
  progress, and terminal success/failure/cancellation/interruption. Waiting
  states expose blockers and what can unblock them. These are semantic
  requirements, not a new wire enum declared by this document.
- A command's wait never creates application-wide or conversation-wide
  modality. Unrelated commands remain usable; conflicting/dependent commands
  are explicitly queued or blocked. Execution uses short commit locks and
  existing versioned-snapshot rules, never a live engine lock for a long run.
- Submission is not execution approval, completion or scientific readiness.
  Scheduling preserves the approved operation payload and bindings. A cancel
  request is not confirmed cancellation; results are published only under the
  operation's existing validation and atomicity rules.
- Waiting for a final result is an explicit caller-side policy, including CLI
  convenience wrappers. Worker ownership and lifetime are reported explicitly;
  returning a job ID must not imply survival after its host exits.
- Nonblocking execution does not require queued/completed message noise for
  quick work. A presentation grace period may show only the final result, but
  must never wait on the UI thread. A workflow is one managed activity even if
  each child step is quick; observation/control and conversation remain usable.

Migration status: this invariant governs implementation but is not yet enforced
universally. The managed Agent Assistant families and interactive BLAST use
background workers; unaudited command families can still execute under the
engine write lock. Expanded-stack shell workers are synchronously joined; they are
stack protection, not background submission. BLAST-specific async routes are
existing migration foundations, not a caller obligation or a general solution.
The first prerequisites preserve complete macro history on rollback and treat
BLAST job-store transitions as auxiliary metadata, not structural edits.
BLAST admission now captures only the bounded project BLAST settings; executable
probes run in workers. Its bounded FIFO progresses independently of observation.
Status/list read cached observations without dispatch or persistence. Compact
start/cancel receipts omit full result reports, which must be exported explicitly.
This remains a process-scoped service, not durable general job admission;
the detached display/metadata merge remains the project commit contract.
Track the runtime correction and missing regressions in [roadmap.md](roadmap.md).
The [review draft](asynchronous_command_execution_plan.md) separates button/text
submission, presentation timing, workflow supervision and conversation ownership.

Progress/cancellation contract:

- Engine progress callbacks are cooperative and return `bool`.
- `true` continues the running operation.
- `false` requests cancellation.
- Long-running operations that support this contract (genome-track imports and
  genome-prepare flow, plus shared read acquisition) can stop early while
  returning warnings/progress summaries.
- Genome-prepare additionally supports explicit timeboxing (`timeout_seconds`
  in operation payload, `--timeout-secs` in CLI/shell, `timeout_sec` in GUI).
- Shared read acquisition must treat SRA Toolkit downloads/dumps as explicit
  cancellable setup work: write activity JSON with the cancel-marker path,
  emit progress snapshots, terminate the external child process group on
  cancellation, and keep monitoring configured disk-space thresholds while the
  child process is running.
- Annotation parsing during genome preparation is fault-tolerant: malformed
  tabular annotation lines are skipped, summarized, and reported with capped
  file/line examples in warnings.

Interactive orchestration contract:

- Long-running jobs are surfaced in one GUI background-jobs panel with progress
  snapshots and cancel/retry controls where the engine callback contract
  supports cancellation.
- Long-running GUI workers execute from immutable/versioned engine snapshots.
  Mutating results use an optimistic short-lock commit and are rejected as
  stale if project structure or journal history changed meanwhile. Concurrent
  viewport/display changes and disjoint persisted UI/session metadata are
  retained in both the committed state and its new undo checkpoints.
  Detached forks exclude inherited undo/redo checkpoints; successful commits
  preserve the live history and append only checkpoints created by detached
  operations.
- Detached baselines also bind a process-local project-instance identity. New
  engines and deserialization get fresh identities; clones and verified checkpoint
  imports within one detached execution retain ownership. Matching revisions alone
  never authorize a result after project replacement. This identity is not serialized
  and does not alter scientific request/approval digests.
- `command_execution` places bounded host admission above the synchronous shell
  executor. Worker-owned snapshots preserve the expanded-stack executor's immediate
  join safety. Cached receipts and cancellation use a separate control lock;
  publication serializes cancellation with the existing guarded engine commit.
  Failed/cancelled managed commands discard unpublished engine deltas, not external
  effects. Blocking CLI callers retain their prior nontransactional prefix semantics.
- Observation-only background computation uses the same engine execution baseline but
  clones no inherited undo/redo checkpoints and never enters the commit path.
  Managed generic Op/Workflow normally publishes its operation journal through
  the guarded commit even for Plan/S1 inspections; it preserves project content,
  dirty revisions and undo/redo, not journal identity. A concurrent journal
  append can still make another job stale. No observation-lane exemption follows
  from a false `state_changed` or registry read-only label (DEC-026).
  The owner-authorized [Slice 5](operation_lifecycle_slice5_plan.md) exception
  covers only standalone managed Plan with no output path: it still takes a
  project snapshot/Execution slot, but publishes a bounded source-bound command
  result without merging its private journal. Owner/structural freshness and
  cancellation are serialized by engine-read then job locks. Host consumers
  retain the owner/revision stamp and recheck it on display/explicit sharing:
  later same-project edits mark historical evidence, replacement forbids
  attribution. No project History row, durable audit, generic stale-guard change
  or scientific-report schema change follows. All other routes stay as above.
  Raw full-engine clones are not permitted in GUI workers: retaining unneeded
  shared history can keep complete historical project snapshots alive.
- Persisted metadata edits made outside `apply` go through the engine auxiliary
  metadata accessor. They advance the mutation revision and invalidate redo,
  because an older redo checkpoint could otherwise restore stale metadata.
- The engine exposes separate execution, persisted-state mutation, and
  structural revisions.
  GUI dirty-state detection compares the mutation revision with the last saved
  revision instead of serializing and hashing the complete project on a timer.
- `LifecycleRequest` selects construction/repair/implicit-save preservation
  only for decoded Plan/S1 operations and nonempty all-covered workflows.
  `from_state_for` keeps fresh engine identity, defaults and counter reseeding
  without reconciling supplied state; apply uses the same selector. Ordinary
  construction, mixed/empty/opaque wrappers and payload parsing stay unchanged.
  File-backed preservation starts after shared loading/hydration; Slice 3 alone
  does not protect an explicit report path aliasing a project. The separate
  Plan-only Slice 4 writer below supplies destination safety. See the
  [Slice 3 contract and remaining boundaries](operation_lifecycle_slice3_plan.md).
- Plan's optional report output has a dedicated fresh-file-only writer, not a
  changed global export helper. An existing parent is required; exact pretty
  JSON is staged, synced and published without replacing a destination. Hosts
  bind a serde-skipped project path to exclude even its absent filename and the
  derived save-owned candidate tree. History-free forks/checkpoint imports keep
  that context; guarded commit retains the live binding after Save As. It is
  not project metadata, scientific identity, dirty state or a new stale rule.
  Native parent identity and conservative name comparison are scoped safety,
  not a hostile directory-swap or crash-durability guarantee. See the
  [Slice 4 contract](operation_lifecycle_slice4_plan.md).
- Root-frame orchestration is O(1) unless a cheap revision/count stamp changes.
  Expensive signatures, serialization, disk/network I/O, and subprocess
  preflight belong behind such a gate or in a background worker.
- Presentation caches are sparse/lazy where the conceptual model is dense:
  unsupported exon transitions, for example, are represented by a shared
  render-time sentinel rather than cached per-cell strings.
- Operation history is surfaced in a dedicated GUI panel backed by the engine
  journal and checkpoint stacks. Snapshots share immutable journal records and
  fork at most one bounded tail block on append. Undo and redo retain exact
  journal versions; the serialized journal remains an ordered array.

### Provenance and DAG (recommended)

Yes, every state should carry provenance metadata, and yes, this naturally
forms a DAG.

Proposed model:

- `ProjectState.metadata["provenance"]` stores:
  - `state_id`: deterministic or UUID id of this state snapshot
  - `parents`: zero or more parent `state_id`s
  - `created_at`: timestamp
  - `source_context`: optional descriptor (GUI session, CLI run, API caller)
  - `last_run_id`: workflow/run identifier when applicable
- Every applied operation appends an operation record edge:
  - `from_state_id` -> `to_state_id`
  - `op_id`, `run_id`, `operation payload hash`, `result summary`

Why this works with your CLI concern:

- GUI: can provide rich `source_context` (window/session/project metadata).
- CLI/agents: can omit human context and still provide machine context
  (`run_id`, tool name, caller id) when available.
- If no external context is provided, provenance still remains valid through
  operation edges and parent state ids.
- Current implementation now appends extraction-level provenance entries at
  `ProjectState.metadata["provenance"]["genome_extractions"]` for
  `ExtractGenomeRegion` and `ExtractGenomeGene`, including source descriptors,
  checksum fields, and anchor-strand context (`anchor_strand`) when available.
- `ExtractGenomeGene` now also auto-derives an exon-concatenated synthetic
  companion sequence (`<seq_id>__exons`) when transcript exon annotation is
  available; this derived sequence is lineage-linked to the extracted genomic
  gene sequence and intentionally not recorded as one contiguous genome anchor.

Practical rule:

- Context fields are optional, but lineage fields (`state_id`, `parents`,
  operation edge) are mandatory for DAG integrity.

## 5. Adapter responsibilities

### GUI

- Convert UI events to engine operations
- Render state and selections
- Never duplicate biology logic
- Provide searchable action routing (Command Palette) that dispatches only to
  existing engine/adaptor actions (no duplicate logic path).
- Route hosted/specialist working windows through `egui_compat::HostedWindowSpec`
  and `show_hosted_window` so stable ids, safe-area clamping, foreground focus,
  viewport-builder defaults, and stale title-layer cleanup stay centralized.
- Route one-shot GUI prompts through `egui_compat::ModalWindowSpec` and
  `show_modal_window` so stable ids, foreground ordering, centered placement,
  close-state reconciliation, and safe-area clamping stay centralized. Direct
  production `egui::Window::new` calls should remain inside `egui_compat`; tests
  may use them only to exercise compatibility behavior.
- Keep anchored-data imports preflighted in UI (detected anchor, matching
  status, projected targets), while execution remains engine-owned.
- Current GUI-only routing note:
  - reference/helper status dialogs (including `Prepared References...`) are
    opened via menu/command-palette actions in `src/app.rs`
  - prepared-cache cleanup (`Genome -> Clear Caches...`) is a GUI specialist
    over shared engine/cache-inspection helpers; adapters must not invent their
    own filesystem cleanup rules
  - shared shell `ui ...` commands can query prepared references and
    open/focus/close catalogued GUI dialogs without duplicating GUI-only logic

### JavaScript/Lua shells

- Provide ergonomic function wrappers
- Internally call engine operations
- Return structured results where possible
- Keep helper parity for state/display mutations (`set_parameter`,
  `set_vcf_display_filter`) so automation does not depend on GUI-only controls

### CLI (`gentle_cli`)

- Stable JSON interface for scripted and AI-driven workflows
- State import/export and summary
- Capabilities reporting
- Shared shell command path (`shell`) aligned with GUI Shell panel
- Structured command glossary contract:
  - source file: `docs/glossary.json`
  - consumed by runtime `help` rendering (`text|json|markdown`)
  - intended as single machine-readable command semantics index for
    CLI/GUI-shell/JS/Lua documentation generation
  - glossary `usage` rows are syntax skeletons; operand metavariables such as
    `QUERY`, `SEQ_ID`, `GENOME_ID`, `ENTRY_ID`, `PATH`, and `OUTPUT.svg` are
    interpreted through the operand-convention section in `docs/cli.md` plus the
    route-specific manual text
  - AI helpers must not infer command operands from uppercase placeholder names
    alone; when the relevant manual/glossary context is absent or ambiguous,
    they should ask for the missing identifier instead of inventing one
- Protocol-first workflow example contract:
  - canonical source files: `docs/examples/workflows/*.json`
  - schema: `gentle.workflow_example.v1`
  - snippet generator binary: `gentle_examples_docs`
  - generated adapter snippets: `docs/examples/generated/*.md`
  - canonical human-facing tutorial entry page: `docs/tutorial/README.md`
    - aggregates generated executable chapters, GUI walkthroughs, and
      agent-facing/reference tutorials
    - keeps tutorial type/status labels explicit so executable and
      hand-written material are distinguishable at discovery time
  - canonical machine-readable tutorial discovery catalog:
    `docs/tutorial/catalog.json`
    - schema: `gentle.tutorial_catalog.v2`
    - lists both generated tutorial collections and hand-written pages
    - supports optional group placement and nullable/absent decimal ids for
      reference/navigation units
    - current consumer for GUI help/tutorial discovery
    - source of runtime manifest resolution for `Open Tutorial Project...`
  - tutorial discovery authoring source units:
    - `docs/tutorial/sources/catalog_meta.json`
      (`gentle.tutorial_catalog_meta.v2`)
    - `docs/tutorial/sources/*.json`
      (`gentle.tutorial_source.v4`; legacy `gentle.tutorial_source.v3` and
      `gentle.tutorial_source.v2` remain readable)
    - generated outputs:
      - `docs/tutorial/catalog.json`
      - `docs/tutorial/manifest.json`
    - generation commands:
      `gentle_examples_docs tutorial-catalog-generate`
      `gentle_examples_docs tutorial-manifest-generate`
    - check commands:
      `gentle_examples_docs tutorial-catalog-check`
      `gentle_examples_docs tutorial-manifest-check`
  - generated tutorial runtime manifest: `docs/tutorial/manifest.json`
  - tutorial runtime schema: `gentle.tutorial_manifest.v2`
  - committed tutorial runtime outputs: `docs/tutorial/generated/`
  - tutorial generator/check commands:
    - `gentle_examples_docs tutorial-generate`
    - `gentle_examples_docs tutorial-check`
  - tutorial visual integrity uses the same source/catalog/manifest and existing
    `graphics.kind` contract, not a separate coverage registry. Offline checks
    validate local asset roots, structure, step placement and retained archive
    hashes. Historical captures, date-only legacy images and deterministic
    figures remain distinct; none establishes current-candidate GUI acceptance.
    Reference chapters need not contain decorative images. Capture policy is
    unchanged.
  - test gating by example metadata:
    - `always`: execute in default test runs
    - `online`: execute only with `GENTLE_TEST_ONLINE=1`
    - `GENTLE_SKIP_REMOTE_TESTS=1` force-disables remote-resource tests
      regardless of `GENTLE_TEST_ONLINE`
    - `skip`: parse/validate only
  - tutorial information-architecture rule:
    - users should have one canonical landing page for tutorials
    - executable chapters may remain generated, but manual walkthroughs and
      reference guides must be linked from the same entry point
    - distinction between tutorial, recipe, and reference material should be
      explicit in page metadata/catalog text
    - each generated step keeps its GUI action, related terminal command or
      guidance, inner-Agent-Assistant request, expected result and rationale
      adjacent; distinguish terminal wrappers from GUI Shell syntax, UI intents
      from GUI effects, and CLI state from the GUI's unsaved state
    - heading fallbacks preserve complete instructions, including accession
      versions, paths and coordinate ranges; concise headings are explicit data
    - inner-agent examples request an exact operation for human review and do
      not authorize execution; tutorial generation never invokes a provider
    - learner-facing pages lead with outcome, prerequisites and the shortest
      path; detailed parameters, provenance and maintainer evidence follow the
      walkthrough rather than obstructing it
    - light tutorial navigation is catalog-owned: each page may name at most
      three prerequisite and three continuation tutorial ids. Generated
      chapter prerequisites project into the same catalog fields, while manual
      pages declare them in their catalog source. Consumers resolve ids against
      the catalog rather than inferring a sequence from filenames or decimal
      numbering
- Screenshot bridge status (temporarily disabled by security policy):
  - historical implementation existed as a compile-time + runtime gated adapter
    bridge (`screenshot-capture` feature + `--allow-screenshots` startup flag)
  - observed field behavior:
    - endpoint security (Cortex XDR) flagged related local test/process activity
      as malware
    - repeated warnings were seen for targeted test invocations of screenshot
      paths
  - current enforced behavior:
    - `screenshot-window` is rejected with a deterministic
      "disabled by security policy" message
    - `--allow-screenshots` is rejected by CLI/GUI startup parsing
    - screenshot-specific tests/invocation entry points were removed
    - rendering snapshot tests are now behind opt-in feature flag
      `snapshot-tests` and are disabled by default
  - immediate policy:
    - keep screenshot/image-capture execution disabled by default in this repo
    - keep auto-updated documentation with graphics postponed
  - how to re-enable later (intentional opt-in process):
    - obtain endpoint-security approval/exception first (project path, Rust test
      binaries, and host screenshot utility execution path)
    - revert screenshot security-disable gates in:
      - `src/engine_shell.rs` (`screenshot-window` parse/execute branches)
      - `src/bin/gentle.rs` and `src/bin/gentle_cli.rs`
        (`--allow-screenshots` argument handling and help text)
    - optionally restore screenshot-specific tests only after security exception
      is confirmed stable
    - rebuild with feature `screenshot-capture`
      (example: `cargo run --features screenshot-capture --bin gentle -- --allow-screenshots`)
    - run with startup flag `--allow-screenshots` for any process that should
      accept screenshot commands
    - validate from GUI shell first (active GENtle window only)
    - if snapshot tests are intentionally desired again, run with explicit
      feature opt-in (example:
      `cargo test --features snapshot-tests -q render_export::tests::snapshot_`)

#### Cross-platform screenshot relaunch (deferred)

This track is intentionally deferred until GUI stability improves and should be
kept as a design target, not an active implementation item.

Fixed decisions for relaunch:

- active GENtle window only for raster screenshot capture
- all GENtle windows are eligible targets (main, sequence, and auxiliary
  specialist windows)
- capture content area only (no native OS title bar/frame pixels)
- raster screenshot capture is GUI-context only
- CLI/MCP headless workflows use explicit SVG export commands instead of raster
  screenshot capture

Implementation direction:

- use a shared `egui/eframe` viewport screenshot event pipeline for all desktop
  platforms
- avoid OS shell screenshot utilities in the primary path
- keep screenshot capture behind explicit runtime/feature opt-in policy gates
  even after relaunch

Tutorial review projection invariant:

- Generated review metadata uses committed Git dates and repository-relative
  dependency paths, never checkout mtimes. The committed catalog's review-age
  reference is the checked-out commit date; live warnings use the current date.
- Unavailable dependency history is an explicit generation/check failure, not
  evidence that a reviewed tutorial is fresh. Missing graphics remain the first
  staleness reason, followed by newest UTC commit date and dependency priority.

### Context-labelled tutorial action graph (design direction)

Tutorials will often reuse the same engine capability in different biological,
experimental, and teaching contexts. The capability meaning must remain
canonical rather than being restated independently by every tutorial. A future
tutorial-source revision should therefore separate:

- **episode context**: goal, biological setting, material, assay, constraints,
  evidence assumptions, and audience;
- **action identity**: a stable capability/intent reference plus argument
  bindings and declared preconditions/effects;
- **interface projection**: GUI instructions, CLI/shared-shell syntax, and an
  agent-facing verbal request derived from that same action;
- **episode outcome**: accepted success, conditional success, rejection,
  failure, or a teaching-only explanatory step.

The context should be introduced once in human prose. Individual steps should
repeat only context deltas, exceptions, and explicit operands needed for
execution. This keeps the generated chapter readable while preserving complete
machine bindings.

The motivating analogy is the coloured-tool account of K-lines in Minsky's
*Society of Mind*: a hand marked before bicycle repair transfers the same colour
to every tool used, while a tool used for several jobs accumulates several
colours. See Marvin Minsky, *The Society of Mind* (1986), section 8.1; an
[MIT-hosted later discussion](https://www.mit.edu/~dxh/marvin/web.media.mit.edu/~minsky/eb8.html)
revisits the same account. For GENtle, colours are semantic labels rather than
display colours. The tutorial is the worked episode; the derived skill or
context-sensitive selector is closer to the K-line.

Two complementary label forms are needed. A unique episode label preserves
which tutorial contributed an observation, while structured context facets
allow generalization across episodes. Each action occurrence belongs to an
episode, carries its bindings/order/outcome, and references one canonical
capability. The capability's many-colour profile is derived from those
occurrences; it must not mutate or duplicate the capability descriptor itself.

This produces a labelled, ordered tutorial-action graph with two useful query
directions:

- **forward activation**: start from a user's goal and current context, then
  retrieve previously useful actions or action paths whose labels and
  preconditions fit;
- **inverse construction**: start from an action, inspect the different
  contexts and neighboring actions in which it succeeded, and identify
  reusable action bundles or candidate paths for a new workflow.

Useful graph signals include independent episode support, context diversity per
action, transitions reused across independent contexts, and stable action
subsequences shared by several tutorials. These are discovery and ranking
signals only. They do not establish biological validity or causality, and raw
tutorial counts must be deduplicated by semantic episode/context identity so
copied examples do not manufacture support.

The graph must retain negative and conditional evidence. A failed, rejected,
or counterproductive action is not given the same positive label as an accepted
step. Inferred paths must preserve ordering, dependency, provenance, and
approval requirements. Before execution, every candidate path is rebound to
the current project and checked through capability readiness and the fact graph;
inverse construction never bypasses confirmation or becomes an autonomous
execution policy.

This direction continues the precondition/capability model from
[Möller et al. (1999), *EDITtoTrEMBL: a distributed approach to high-quality automated protein sequence annotation*](https://doi.org/10.1093/bioinformatics/15.3.219).
EDITtoTrEMBL selected analysis modules according to declared capabilities,
preconditions, dependencies, and the properties of the actual sequence. GENtle
retains that input-bound discipline and adds tutorial episodes as contextual
evidence about how validated capabilities have been composed.

In agent terminology, a capability is a tool, a tutorial is a worked episode,
and a skill is a curated generalization over applicable episodes. Codex,
Claude, ClawBio, or OpenClaw may use context labels to discover the skill and
propose a bound action path; GENtle remains authoritative for current facts,
readiness, execution, and verified effects. No new versioned schema should be
declared until a pilot over an existing tutorial proves the context taxonomy,
projection rules, and graph queries.

### MCP server (implemented parity-expanded baseline)

Current baseline:

- `gentle_mcp` stdio server route is available.
- MCP serves both:
  - tool execution (`tools/call`)
  - capability discovery/negotiation (`tools/list`, `capabilities`, `help`)
- Exposed tools:
  - `capabilities`
  - `state_summary`
  - `restriction_site_detail`
  - `op` (shared engine operation execution; explicit `confirm=true` required)
  - `workflow` (shared engine workflow execution; explicit `confirm=true` required)
  - `help`
  - `ui_intents`
  - `ui_intent`
  - `ui_prepared_genomes`
  - `ui_latest_prepared`
- Handlers are thin and map to existing shared contracts
  (`GentleEngine::capabilities`, state summary, `Engine::apply`,
  `Engine::apply_workflow`, glossary-backed help, and shared shell
  parser/executor for `ui ...` and `inspect-feature-expert ... restriction`
  routes).
- Mutating MCP tools persist project state to disk after successful execution.
- Structured JSON-RPC diagnostics are returned for invalid requests/params.
- UI-intent MCP tools are explicitly non-mutating and reject unexpected
  `state_changed=true` results from routed shared-shell commands.
- MCP state access is file-backed (`state_path`) rather than live GUI-memory
  inspection; unsaved in-memory GUI edits are not exposed through MCP until
  persisted.
- Pointing MCP at the same project state file as active GUI/CLI workflows is
  an intentional shared-state model and should be treated as a trusted-client
  boundary.
- Adapter-equivalence tests cover MCP-vs-shared-shell parity for:
  `ui_intents`, `ui_prepared_genomes`, `ui_latest_prepared`, `ui_intent`, and
  `restriction_site_detail`.

Remaining expansion scope:

- extend mutating tool breadth and additional shell-route coverage over shared
  paths.
- extend adapter-equivalence tests for additional MCP vs CLI shell flows.
- keep zero MCP-only biology logic branches.

Feature expert-view command baseline (implemented):

- `inspect-feature-expert` (shared shell) returns a structured expert view for
  a selected feature target.
- `render-feature-expert-svg` renders the same expert view to SVG via engine
  operation `RenderFeatureExpertSvg`.
- Target kinds currently supported:
  - TFBS feature by feature id
  - restriction site by cut position (with optional enzyme/recognition span
    hints)
- Direct CLI (`gentle_cli`) forwards both commands, and JS/Lua wrappers expose
  equivalent calls.

### GUI intent command plane (implemented baseline)

Current baseline:

- Shared shell `ui ...` commands now exist:
  - `ui intents`
  - `ui open TARGET ...`
  - `ui focus TARGET ...`
  - `ui open recent-project ITEM_ID`
  - `ui open tutorial-project CHAPTER_ID`
  - `ui open tutorial-guide TUTORIAL_ID`
  - `ui open configuration [SECTION]`
  - `ui focus configuration [SECTION]`
  - `ui close configuration`
  - `ui open sequence-window SEQ_ID`
  - `ui focus sequence-window SEQ_ID`
  - `ui close TARGET`
  - `ui close sequence-window SEQ_ID`
  - `ui selection sequence-window SEQ_ID [--range START..END]`
  - `ui prepared-genomes ...`
  - `ui latest-prepared SPECIES ...`
- GUI-side intent handlers in `src/app.rs` now map `ui open|focus|close`
  intents to existing dialog openers/closers (Prepared References,
  prepare/retrieve/blast, track import, agent assistant, helper-genome dialogs)
  and close individual DNA sequence windows through an explicit `SEQ_ID`.
- Recent-project ids are opaque, path-free GUI-host tokens. The shared shell and
  MCP can parse and report them, but only the live GUI host resolves a token
  against its current Open Recent Project list. Tutorial chapter ids resolve
  through the same generated catalog used by the File menu. Configuration
  sections use the shared `UiConfigurationSection` vocabulary and route to the
  existing Apply/Cancel window rather than mutating global settings silently.
- GUI-side selection handlers set or report an active DNA sequence-window
  selection through the same shared command plane; feature-layer display
  visibility stays an engine-owned `SetDisplayVisibility` operation exposed by
  shared shell `display show|hide|visibility` commands.
- UI-intent capability/introspection output is available via `ui intents`.
- Command Palette entries for UI-intent targets are generated from the shared
  `UiIntentTarget` metadata (title, detail, keywords) instead of duplicating
  those labels inside the GUI adapter; helper-genome targets participate in
  the same metadata path.
- Query helpers are implemented and can be composed with open/focus/close for
  prepared-reference selection, for example:
  - `ui open prepared-references --species human --latest`
  - explicit `--genome-id` overrides query-based selection

Remaining additions for full text/voice GUI control:

1. Keep destructive operation confirmation semantics explicit when driven by
   text/voice commands.
2. Continue intent-grammar hardening for broader natural-language-to-intent
   mapping while preserving deterministic execution.
3. Add optional voice transport (STT/TTS) that emits/consumes the same
   deterministic intent contracts through the existing agent interface.
4. Extend the intent plane with explicit clipboard/export intents so
   cross-application copy/paste can be routed through auditable engine
   operations rather than frontend-only ad hoc handlers.

UI-intent tool routine (target contract for MCP/agent/voice adapters):

1. Discover:
   - caller requests current intent capability catalog (`ui intents` equivalent)
   - adapter returns stable action/target list and required/optional arguments
2. Resolve:
   - caller resolves target selection deterministically (for example
     `ui prepared-genomes` / `ui latest-prepared`) before open/focus/close execution
   - ambiguous query results must return structured "needs disambiguation"
     payloads instead of guessing
3. Guard:
   - mutating/destructive intents require explicit confirmation field in the
     adapter request before execution
   - non-mutating intents (`open`, `focus`, `close`, list/query helpers) execute without
     mutating confirmation
4. Execute:
   - adapter maps request to existing shared `ui ...` command contracts
     (single parser/executor path; no frontend-local behavior forks)
   - GUI host performs only thin routing to existing window/dialog openers
5. Report:
   - adapter returns structured result with `executed`, `resolved_target`,
     warnings/errors, and optional follow-up suggestions (for example candidate
     target list for user choice)
   - result payloads stay machine-readable and adapter-equivalent

Voice path note:

- Biology-by-voice should route through the same agent interface used for text
  suggestions/execution, with voice as transport only
  (STT -> agent prompt -> deterministic shell/UI intents -> TTS).
- No biology logic should move into voice-specific code.

## 6. Protocol-first direction

GENtle should expose versioned machine contracts:

- operations
- state
- results
- errors
- capabilities

Why:

- makes AI/automation robust
- simplifies future integrations (including OpenClaw)
- reduces coupling to Rust internals

### SiLA capability and laboratory-resource boundary

Status: architecture direction; author source review 2026-11-10, not owner,
provider or scientific acceptance. Not an implemented SiLA client, provider
integration, scheduler or physical execution capability.
This extends the planning/rack ownership rules and the
[equipment authority boundary](decisions.md#equipment-descriptions-do-not-grant-execution-authority),
not `gentle.rack_equipment_description.v1`. That record remains source-backed
geometry, not an institutional inventory or evidence of executable actions.

**Ownership and identity.** GENtle owns experiment/protocol semantics, samples,
materials, lineage, quantities, timing requirements, typed step requirements,
candidate assessment, assignment preview/approval and accepted execution
evidence. A step normally requests a capability such as centrifugation,
fluorescence measurement or temperature control, not a device ID. A preferred
device is a separate selection preference, never a substitute for constraints.

[DIYLabBot](https://github.com/smoe/DIYLabBot) is the intended first external
laboratory-resource provider, not a claimed working GENtle integration. IEGT
motivates the first real-lab use; requirements and acceptance remain provider-
and institution-neutral. The provider owns provider-scoped equipment-instance
identity, private endpoint/SiLA-server bindings, observed feature definitions,
live reachability, locks/reservations, local operational policy and any later
room placement.
GENtle consumes bound evidence rather than duplicating that inventory/geometry.
Names, vendors/models, CAD shapes, inventory presence and ontology classes
cannot establish operational capability or current availability.

`ServerUUID` identifies a SiLA server, not by itself a physical instrument or
an authenticated peer. The provider must declare the device/resource mapping
and allocation scope. Direct and gateway paths to the same physical device
must resolve to one reviewed resource identity and coordinated allocation
domain. Locking one path does not prove exclusion through another; exclusive
assignment is refused without evidence of authority covering every command
path. Multiple authenticated endpoints for the same server may be legitimate
aliases only when explicitly declared by the provider, not inferred from a
shared `ServerUUID`. An undeclared repeated UUID is an unresolved identity
conflict, neither an alias nor a second device, and blocks exclusive assignment.
Declared aliases are not duplicate inventory items or independent lock domains.
Conflicting identity claims are refused; explicitly modeled shared-server
resources must not be mistaken for independent lock domains.
UUID/feature discovery must be bound to trusted local endpoint configuration
and authenticated transport; content hashes alone do not establish authenticity.

**Executable vocabulary and evidence.** Use SiLA 2's Feature Definition Language
(FDL), not an OWL ontology or a private command vocabulary, as the primary
operational interface contract. The normative
`org.silastandard/core/SiLAService/v1` exposes `ServerUUID`,
`ImplementedFeatures` and `GetFeatureDefinition`. Match required commands,
properties, types, declared units/ranges and execution errors against the
retrieved feature definition, not just a matching feature name.
The fully qualified feature identifier (FQI) includes the major version;
also bind the full `FeatureVersion`, maturity and exact definition-content
digest. GENtle's digest basis is SHA-256 over the UTF-8 encoding of the exact
`FeatureDefinition` XML string returned by `GetFeatureDefinition`, preserving
whitespace and any BOM; not XML canonicalization or gRPC transport framing.
Record the algorithm and basis explicitly. This is a GENtle binding policy,
not a SiLA-mandated hash format.
A cached advertisement is a timestamped snapshot, not live readiness.
Revalidate its identity/content and required operational evidence before use;
drift invalidates the old assignment rather than silently rebinding it.
Optional OBI identifiers may annotate scientific meaning but prove neither
implementation nor scientific suitability. Missing semantics stay unknown.
Free-text descriptions cannot silently become executable constraints; needs
without typed definitions or reviewed bindings remain unresolved.

A reviewed binding maps an abstract capability to feature/command identifiers
and typed constraints, with author, evidence source, named reviewer and approval,
review date, binding version and explicit freshness/invalidation rules. Reusable
mapping templates are distinct from instance qualification: assignment must bind
the provider instance, exact feature-definition digest and relevant
hardware/configuration evidence, including rotor, capacity and vessel
compatibility where required. A rotor/configuration change invalidates
affected qualification; missing or stale qualification remains unknown.
Neither vendor names nor agent prose can supply this approval or silently
replace provider evidence.

**Requirements and substitution.** A future typed requirement must express:

- the abstract capability and identity/version of its reviewed binding, or
  explicitly required feature FQIs for deliberately interface-specific steps;
  either route requires an accepted full-version policy and command/property
  identifiers where the whole feature is too broad;
- typed parameter constraints, units/ranges, required capacity and labware
  compatibility, including any necessary operational context;
- exclusive-use needs, allocation scope and permitted substitution policy;
- explicit required/optional/unknown fields and mock/simulator/physical class.

Only candidates satisfying every required constraint may be ranked by
preference. A free but incompatible device is not a fallback. Units or context
must not be guessed: RPM alone, for example, does not satisfy an RCF requirement
without the necessary rotor evidence and an explicit conversion policy.
Keep no compatible candidate, no reachable compatible candidate and no free
compatible candidate distinct. Missing, stale or conflicting evidence means
`unknown` or typed refusal, not `available`. Bind the preview/approval to the
resolved assignment; fallback outside its approved substitution policy needs
a fresh preview/approval, not a rewritten abstract protocol requirement.

Execution class is not solely a static provider declaration. Bind the observed
execution mode at command acceptance and retain its evidence in the receipt.
When `org.silastandard/core/SimulationController/v1` is advertised, check its
`SimulationMode` state, not merely the feature's presence. This feature is not
universal: otherwise require separately reviewed provider mode evidence or
retain `unknown`, never infer physical mode from its absence. The provider
contract must bind mode evidence to acceptance; an earlier unprotected read
does not close a mode-change race. Acceptance-time evidence does not cover a
later queued start without a provider guarantee. Check mode-switch commands
`StartSimulationMode`/`StartRealMode` in the affected-calls list; their lock
protection is not implicit. Mode drift invalidates the affected
assignment or leaves the actual execution class unresolved. Simulated success
cannot prove physical action; a real-mode observation alone proves neither
physical completion nor biological success. Switching mode requires separate
authority, not an automatic readiness action.

**Allocation is not scheduling or execution.** The reviewed
`org.silastandard/core/LockController/v2` definition has `FeatureVersion=2.0`
and `MaturityLevel=Draft`. `LockController/v1`, also listed at `sila_base` v1.2
in Claude's source review, is a different FQI and is not covered by this review.
The v2 definition's `LockServer`, `UnlockServer`, `IsLocked`,
`LockIdentifier` metadata and inactivity timeout support immediate server
locking for protected calls. This is not a universal normative reservation
guarantee; inspect the lock metadata's affected-calls list and verify coverage
of the required calls and the provider's resource scope. Absence of this
feature is not evidence of exclusive availability.
Another reservation mechanism requires its own explicit, reviewed contract.
Allocation/release and device commands require explicit authority and local
policy; they must not be hidden side effects of read-only readiness queries.

`IsLocked=false` is only an observation. Discovery followed by acquisition is
race-prone: allocation exists only after server-confirmed acquisition under
the required scope, with defined timeout/release handling. `IsLocked=true`
identifies no holder; neither it, a stored token nor successful acceptance of
a token-carrying call proves current ownership. The reviewed definition leaves
token handling while unlocked and lock continuity across server restart/client
disconnect unspecified. Holder confirmation, continuity and renewal require
reviewed provider evidence; without it, allocation remains uncertain. Recheck
assignment freshness before a separately authorized command. Locks do not
supply future calendar booking, queues or predicted availability; those need a scheduler
contract. Nor do they establish hardware safety, manual-use exclusion or
successful protocol execution.

An accepted command may outlive the inactivity timeout. Require allocation
coverage through its terminal outcome under a declared timeout or verified
safe renewal policy. Execution-info/response subscriptions must not be assumed
to renew the lock: their calls do not carry command-initiation client metadata.
Do not invent a generic heartbeat or repeat the work command as renewal.
If coverage expires or cannot be established before a terminal outcome, mark
the allocation uncertain and reconcile it; expiry proves neither that work
stopped nor that retry or fallback is safe.

The client supplies the lock identifier. `Timeout=0` disables expiry; require
a bounded nonzero timeout unless a separately reviewed recovery/release path
justifies an infinite lock. A lost acquisition response means acquisition is
unknown, not failed. Keep the identifier only in an approved restricted
runtime/credential store, with explicit custody, lifetime and crash/restart
recovery/release rules. Persistence requires an approved recovery path; the
storage mechanism and concrete timeout/renewal values remain deployment
decisions. A missing token is not evidence of release.

Timeout, cancellation, unlock or transport loss does not prove a physical
command stopped or never started. Preserve an unknown outcome until reconciled;
do not automatically retry or switch devices after uncertain command acceptance.
Future execution needs stable step/attempt identity and explicit duplicate/
retry policy, not an exactly-once claim derived from a lock. Keep sensitive
lock identifiers out of ordinary project metadata, public artifacts,
command/error logs and agent transcripts, including during recovery.

Reconciliation of an observable command requires its server-bound Command
Execution UUID, distinct from the lock token. Retain it as soon as acceptance
returns in restricted evidence under explicit custody and crash/restart recovery
rules, with its declared lifetime and updates (or the server lifetime if none
is declared). Retrieval calls carry no lock metadata; keep this handle private.
A handle lost/expired before outcome retrieval leaves the outcome unknown, not
failed. An unobservable command has no such handle: a lost response needs
separately reviewed provider evidence to resolve its outcome. Acceptance is
not start; the server may defer execution or issue an error. Retaining a UUID
does not prove restart survival.

**Receipts and privacy.** A future assignment/execution record must bind the
submitted requirement and digest, protocol step/attempt and approval, provider
identity and instance ID, observed `ServerUUID`, exact feature FQIs/full versions
and definition digests, reviewed mapping/instance qualification and relevant
configuration, canonical allocation domain and timestamped allocation/renewal/
loss observations, reachability, submitted scientific parameters, command FQI,
restricted execution handle and lifetime where applicable, acceptance/start
evidence and terminal outcome (or explicit unknown), provider-declared class
and acceptance-bound mode evidence (or unknown), and reassignment reasons/
history. Assignment-only evidence must not imply that a device was actually
used. Accept receipts through separate validation; planning, reservation,
command acceptance, start, completion, biological success and receipt acceptance
are different states. No discovery or equipment description grants physical
execution authority or physical rollback.

Qualification runs must bind their actual tested source tree/revision, input
and definition hashes, commands, exit codes, environment and test/skip counts
in a sealed evidence manifest. Reading logs is not independent execution or
hash verification. Add later commit/cleanup metadata as a separately linked
receipt rather than rewriting the sealed original. Refreshing a source pin
requires reviewing its semantic change, not just accepting a matching digest.

If a provider persists a source-bound process journal, source drift must not
silently rebind it, discard pending intents or imply a failed physical action.
Require a documented read-only inspection/recovery path tied to the original
trusted profile/revision; any active reconciliation still requires its own
authority. Verify preservation through the runtime/reconciliation entry points,
not only with artificial signature strings in a store helper. Byte-preservation
claims require checking initializer side effects as well as logical records.

Full bindings belong in access-controlled local evidence. Public projections
must omit credentials, lock tokens, execution handles, private endpoints and
sensitive lab/room information; use non-leaking opaque references resolved by
a private local overlay. Preserve a reviewed, privacy-preserving verifiable link to the
restricted receipt without presenting a redacted view as the complete original.
A bare digest of predictable private identifiers is not anonymization; choose
any cryptographic linkage under a separate threat model, not an assumed
universal salt/hash recipe. Do not expose identifying UUIDs or sensitive
parameters merely because they are useful in private provenance.

Matching and assessment remain engine-owned behind one shared engine contract
reachable from GUI, CLI, JS, Lua, Python and MCP. Assessment, allocation/release
and command submission remain separate operations with separately authorized
effects. Frontends must not create device-selection loops, implicit discovery
or approval bypasses. This direction adds no runtime schema, adapter, catalog
entry, network probe or default action; unconfigured existing projects and
rack-equipment v1 bytes remain unchanged.

**Future implementation acceptance, not executed tests:**

1. Of two compatible centrifuges, the preferred one is locked; the second is
   selected and server-confirmed locked under the approved substitution policy.
2. A free second device missing required RCF, temperature, capacity or vessel
   compatibility is refused instead of weakening the requirement.
3. All compatible devices are locked: the step stays unassigned with explicit
   contention/unavailability; no queue, booking, execution or success is inferred.
4. An unreachable server, stale definition snapshot or unknown lock state
   never becomes evidence of availability; `IsLocked=true` without holder/
   continuity evidence never proves that GENtle holds the lock.
5. A server lacking `LockController` can be discovered, but is not silently
   considered exclusively reservable; a feature with incomplete affected-call
   coverage likewise cannot establish the required exclusivity.
6. Two plans contend for one exclusive scope: require a provider contract for
   atomic acquisition and confirmed authority before GENtle submits a command.
   A rejected contender reports contention or re-resolves; contradictory
   confirmations make authority uncertain and block further submission until
   reconciled, rather than implying a client-side guarantee of server behavior.
7. Exercise lost acquisition/command responses, client/server restart,
   cancellation, explicit release and lock expiry during a long run. GENtle
   retains unknown acquisition/outcome or lost coverage as applicable, follows reviewed token
   recovery/release rules and must not submit a second work command or fallback
   without reconciliation and explicit retry authority. Monitoring alone must
   not falsely establish renewal; an infinite lock needs a reviewed release path.
   Recover the execution handle with its server binding/lifetime or leave the
   outcome unknown; queued acceptance alone proves neither start nor start-time
   mode.
8. FQI, full feature version, exact-string definition digest, reviewed mapping,
   trusted instance binding or relevant hardware/configuration drift invalidates
   the affected assignment before command execution. Missing qualification
   cannot be repaired by interpreting free text.
9. Duplicate instance IDs within a provider and conflicting server/device
   bindings are refused; undeclared repeated server UUIDs remain unresolved,
   not inferred aliases. Provider-declared authenticated endpoint aliases do not
   create new devices; direct/gateway paths to one device share a coordinated
   allocation domain, or exclusive assignment is refused. Explicit shared-server mappings
   retain their declared shared scope.
10. The receipt names the actually used fallback device and reassignment reason
    without changing the abstract requirement or losing the first attempt.
11. Mock, simulator and physical advertisements cannot be silently substituted
    across trust classes, even when their feature definitions match. A physical
    server entering simulation mode invalidates physical-use qualification;
    unknown/unbound mode stays unknown, including without `SimulationController`.
    Receipts retain the acceptance-bound mode, and GENtle does not silently
    switch modes or treat simulated success as physical execution.
12. Without a configured provider, existing projects and rack-equipment v1
    output bytes stay unchanged; no device discovery or execution is triggered.

Sources: [SiLA standard](https://sila-standard.com/),
[official base definitions](https://gitlab.com/SiLA2/sila_base),
[core specification Part A, FQI rules](https://sila-standard.com/wp-content/uploads/2022/03/SiLA-2-Part-A-Overview-Concepts-and-Core-Specification-v1.1.pdf#page=87),
[SiLAService definition](https://gitlab.com/SiLA2/sila_base/-/blob/v1.2/feature_definitions/org/silastandard/core/SiLAService-v1_0.sila.xml)
and [LockController draft definition](https://gitlab.com/SiLA2/sila_base/-/blob/v1.2/feature_definitions/org/silastandard/core/LockController-v2_0.sila.xml),
plus [SimulationController definition](https://gitlab.com/SiLA2/sila_base/-/blob/v1.2/feature_definitions/org/silastandard/core/SimulationController-v1_0.sila.xml).
All three feature links pin the reviewed `sila_base` v1.2 release;
that release tag is not the feature version or a promise that the draft will
remain unchanged. The tagged SimulationController check (`FeatureVersion=1.0`,
`MaturityLevel=Verified`) is attributed to Claude's source review of 2026-11-10;
Codex could not retrieve that tagged raw file, and no byte comparison is claimed.
Future assignments must bind their actually retrieved definitions,
not assume any source link or maturity label establishes live readiness.

## 7. AI-tooling requirement

GENtle should be usable as a skill/tool by agents.

Minimum requirements:

1. Deterministic operation endpoints
2. Structured errors and warnings
3. State persistence and export
4. Capability negotiation
5. Stable versioning policy

ClawBio/OpenClaw compatibility direction:

- Present GENtle to ClawBio as a thin skill wrapper around deterministic
  `gentle_cli` command surfaces (not by duplicating biology logic in the skill).
- Wrapper outputs should remain reproducibility-first:
  `report.md`, `result.json`, and reproducibility artifacts
  (`commands.sh`, `environment.yml`, checksums).
- Keep command contracts explicit in request payloads so orchestration layers
  can route high-level asks while execution remains replayable.
- Keep short portable skill discovery separate from generated, protocol-owned
  capability-maturity records. `introspect capabilities` exposes the same
  compiled catalog used to generate optional ClawBio sidecars. Registry
  coverage is not scientific validation; evidence is scoped to exact tested
  runtime/input/resource identities and never changes readiness or permissions.
  See [the contract](capability_maturity.md) and DEC-015.
- The wrapper is also the process-supervision boundary. Status-only `SIGUSR1`
  targets the exact active GENtle child, never its process group; GENtle owns
  any downstream Primer3 status request. `SIGINT`/`SIGTERM` terminate the
  child-owned execution group with bounded escalation, and timeout or
  interruption remains a failed wrapper outcome even when the child exits
  zero. Signal events belong to orchestration provenance, not scientific
  claims.

Current work satisfies (1) through (4) for most operations; remaining gaps are
mainly view-model formalization and promoting remaining adapter-level utility
contracts into stable engine operations.

MCP direction:

- MCP is the preferred standardized route for external AI tool orchestration and
  capability negotiation.
- `agents ask` remains supported as a complementary route for chat-like
  assistance and suggested-command execution.
- The machine-facing prose compiler (`agents plan` / `agents execute-plan`)
  sits between those layers:
  - it accepts prose like the local assistant,
  - but it returns typed execution candidates instead of chat-oriented
    suggestion rows,
  - and it executes stored candidates through the same shell/op/workflow paths
    used elsewhere.

AI role split (durable rule):

- GUI Agent Assistant and `agents ask` are the local human-facing chat layer.
- `agents plan` / `agents execute-plan` are the machine-facing prose-compiler
  and replayable execution layer.
- MCP is the preferred external tool-orchestration surface.
- ClawBio/OpenClaw should own orchestration/policy outside GENtle and should
  share the typed planner/transport boundary rather than nesting GENtle's chat
  assistant runtime.

Agent conversation ownership (durable rule):

- Provider processes may be stateless or ephemeral. GENtle, not a provider-
  specific session id, owns the inner Agent Assistant transcript.
- Successful user/assistant turns are stored as versioned project metadata and
  reloaded with the project; credentials, API keys, endpoint overrides, and
  other session-only provider configuration are never stored in that record.
  User prompt text is stored verbatim, so users must not paste secrets into a
  prompt.
- A bounded recent transcript is sent as the `x_conversation` extension of the
  next `gentle.agent_request.v1` payload. This gives Codex Local and native or
  OpenAI-compatible adapters the same follow-up context with a deterministic
  turn-count limit.
- The GUI keeps provider setup in `Configuration -> Agent Systems`; the Agent
  Assistant window is reserved for conversation and reviewed actions.
- Agent-proposed undo/redo transitions are never auto-executed. They require an
  explicit user action, and GUI execution must use the same background-job
  guard plus window/cache refresh path as the regular Edit-menu history action.

### Agent assistant bridge (implemented)

GENtle now provides a shared agent-assistance bridge across GUI and CLI shell:

- Shared shell commands:
  - `agents list [--catalog PATH]`
  - `agents preflight SYSTEM_ID [--live] [--catalog PATH] [--base-url URL] [--model MODEL] [--timeout-secs N] [--connect-timeout-secs N] [--read-timeout-secs N] [--max-retries N] [--max-response-bytes N]`
  - `agents discover-models SYSTEM_ID [--catalog PATH] [--base-url URL]`
  - `agents ask SYSTEM_ID --prompt TEXT [--catalog PATH] [--base-url URL] [--model MODEL] [--timeout-secs N] [--connect-timeout-secs N] [--read-timeout-secs N] [--max-retries N] [--max-response-bytes N] [--allow-auto-exec] [--allow-web-research] [--execute-all] [--execute-index N ...] [--no-state-summary]`
  - `agents plan SYSTEM_ID --prompt TEXT [--catalog PATH] [--base-url URL] [--model MODEL] [--timeout-secs N] [--connect-timeout-secs N] [--read-timeout-secs N] [--max-retries N] [--max-response-bytes N] [--max-candidates N] [--no-state-summary] [--no-mutating-candidates]`
  - `agents execute-plan PLAN_JSON_OR_@FILE --candidate-id ID [--confirm]`
- Catalog source defaults to `assets/agent_systems.json`.
- Catalog entries describe transport and invocation details:
  - `builtin_echo` (offline/demo transport)
  - `external_json_stdio` (external adapter command over stdin/stdout JSON)
    - co-shipped local harnesses include Codex Local and Pi Local
    - both run in isolated temporary working directories and receive only the
      explicit GENtle request; Pi Local disables sessions, built-in tools,
      extension discovery, skills, prompt templates, and project-context
      discovery. When the user explicitly enables public-web research for one
      request, GENtle loads only its co-shipped search/page extension and
      allowlists only those two tools; shell, project-file, credential, and
      private-network access remain unavailable. Prompt-derived search terms
      may leave the machine, so sensitive projects should keep this opt-in off
    - Pi Local live preflight checks the exact intended no-tools/no-session Pi
      command shape with `--help`, so unsupported local CLI flags are reported
      without sending a prompt to a model
  - `native_openai` / `native_openai_compat` (built-in HTTP adapters with optional per-request base URL/model override)
  - `native_openai_compat` is the preferred path for OpenAI-compatible hosted
    providers (including [clawbio.ai](https://clawbio.ai/)) through explicit
    base-URL + model selection
  - `native_openai_compat` requires explicit model resolution (catalog model or
    per-request override; `unspecified` is rejected) and keeps endpoint host/port
    deterministic (no hidden host fallback probing)
  - runtime guardrails are overrideable per request (timeout/connect/read,
    retry budget, max response bytes) and surfaced in invocation telemetry
- Agent request payload includes:
  - system id and prompt
  - optional project state summary context
  - when project context is enabled, an additive `x_introspection` extension
    built from the same engine snapshot:
    - the complete registered fact-type count map,
    - a deterministic bounded sample of current project facts,
    - explicit included/omitted counts and a truncation flag,
    - read-only command routes for complete fact projection, expression
      evaluation, capability readiness, and effect verification
  - an always-present, prompt-matched `x_helper_catalog` projection of at most
    six records from GENtle's own helper/vector catalog, including exact known
    product, catalogue, accession, constraints, provenance URLs, and valid
    GENtle retrieval routes. Matching also considers the bounded recent
    conversation so a short follow-up remains grounded
  - for systems that declare web-research support, an `x_web_access` capability
    record. It is disabled unless the user opts in for that request and grants
    only bounded public HTTP/HTTPS search and page reading; agents are forbidden
    from transmitting sequences, local paths, credentials, personal data, or
    confidential project details in queries or URLs
  - an optional `x_local_documents` extension when the current prompt names an
    exact absolute path to a supported text document:
    - GENtle reads and validates the document rather than granting the provider
      filesystem access,
    - at most four documents, 128 KiB per document, and 256 KiB total are
      included, with UTF-8 validation, truncation state, and SHA-256 provenance,
    - one level of prioritized local Markdown guide/runbook links may be
      included when they remain under the explicitly named document's directory
      tree and within the same limits,
    - missing/unreadable documents become typed request warnings rather than
      silent omissions or filesystem searches.
  - an optional GUI-only `x_gui_context` extension containing bounded mirrors
    of the live host's recent-project rows, executable tutorial catalog,
    tutorial guides/references, deterministic prompt-matched recommendations,
    and Configuration sections:
    - recent projects expose an opaque id, path-free display metadata, file
      availability/size/time, and an exact host intent command,
    - executable tutorial rows retain chapter/example identity, summary, tier,
      use cases, objectives, concepts, prerequisites, expected outcomes,
      GUI-acceptance profile, online and review status,
    - guide/reference rows retain catalog identity and an exact Help-opening
      command without exposing repository paths,
    - a bounded lexical shortlist is computed before provider invocation from
      the current request, using recent user turns only to resolve a
      context-light follow-up; it reports matched terms and fields, remains a
      retrieval score rather than biological confidence, and does not replace
      the longer-term context-labelled action graph,
    - Configuration rows provide exact tab-opening commands; opening a tab does
      not itself change credentials, executable paths, or other global state.
- The system prompt embeds an engine-generated fact vocabulary and a compact
  introspection control card. It does not rely on the provider being able to
  open repository documentation files; remote HTTP models and the isolated
  Codex Local bridge receive the same runtime guidance.
- `x_introspection` is advisory model context, not an execution bypass. Missing
  open-world facts remain unknown, parser/engine validation remains
  authoritative, and suggested commands keep their existing confirmation
  policy.
- `x_local_documents` is explicit request context, not ambient project access.
  Its contents are sent to the selected provider, are treated as untrusted
  reference material, and cannot raise the provider's command or confirmation
  permissions. Sequence files continue through GENtle import operations rather
  than this text-document channel.
- `x_helper_catalog` is catalog knowledge, not loaded project state. Agents
  consult it before guessing or searching externally and must not claim a
  catalogued sequence is loaded until a GENtle retrieval operation succeeds.
- Public-web research belongs to the selected inner-agent transport, not to a
  general GENtle browser. The Pi adapter is the first capable transport. Its
  bridge records actual searches and pages after tool execution as
  `x_web_research`; model-authored provenance from native HTTP replies is
  discarded. Web content remains untrusted evidence and cannot increase
  command-execution authority.
- GUI provider selection is durable but credentials are not:
  - the selected catalog system id may be stored in GUI settings
  - manual API-key, endpoint, model, and runtime overrides remain session-only
  - native providers resolve credentials in deterministic order: GUI session
    override, provider environment variable, then a bounded conventional token
    file read (`~/.codex_token`, `~/.claude_token`, or `~/.mistral_token`)
  - token-file contents are never written to project state, settings, logs, or
    diagnostics; Codex Local continues to use its CLI/App login and does not
    consume the OpenAI token-file fallback
  - Pi Local likewise delegates credentials to Pi and does not read or persist
    Pi's authentication store; GENtle owns conversation persistence for this
    stateless adapter invocation
- Agent Assistant provider adapters are not source-editing agents. Any future
  inner coding-agent mode must define a separate engine-facing contract for
  workspace scope, tool permission, patch review, tests, and rollback rather
  than inheriting Agent Assistant command execution rights.
- Agent response payload supports mixed outcomes per reply:
  - plain assistant message (`chat`)
  - follow-up questions (`ask`)
  - suggested shell commands with explicit execution intent (`ask` or `auto`)
- Machine-facing planner payloads are separate and typed:
  - `gentle.agent_plan_request.v1`
  - `gentle.agent_plan_result.v1`
  - `gentle.agent_execution_result.v1`

Execution safety model:

- There is no global always-execute mode.
- Execution is evaluated per returned suggestion:
  - explicit user-run by index (`--execute-index`, GUI per-row Run)
  - bulk explicit run (`--execute-all`)
  - auto-only when caller enables `--allow-auto-exec`, suggestion intent is
    `auto`, and the shared parser classifies the command as non-mutating;
    mutating suggestions remain reviewable but require an explicit row/index or
    bulk execution action
- Nested/recursive `agents ask` execution is blocked in suggested-command runs.
- Suggested commands are executed through the same shared shell parser/executor
  used by GUI shell and `gentle_cli shell`.
- The GUI keeps the per-suggestion action visible in a wrapping card. A
  suggestion is runnable only after the shared parser accepts it and its
  execution intent is not `chat`; malformed model output remains inspectable
  but cannot bypass parser validation.
- This includes BLAST shell routes (`genomes blast`, `helpers blast`,
  `genomes blast-track`, `helpers blast-track`) when agents suggest them.
- Async BLAST job contract baseline is now available through shared shell:
  - `genomes/helpers blast-start`
  - `genomes/helpers blast-status`
  - `genomes/helpers blast-cancel`
  - `genomes/helpers blast-list`
- Async BLAST execution is now scheduler-backed (bounded FIFO queue with
  configurable max-concurrency), exposing explicit `queued`/`running` states
  before terminal outcomes.
- The same async BLAST surface is exposed through MCP tools
  (`blast_async_start|status|cancel|list`) with shared parser/executor parity.
- Remaining limitation:
  - the system-wide asynchronous lifecycle above is not yet implemented for
    every command; the agent is not responsible for choosing an async variant.
  - agent auto-execution currently runs one suggested command at a time and does
    not yet orchestrate multi-step poll/wait loops automatically for async jobs.
  - planned primer-pair multi-BLAST specificity fan-out still needs dedicated
    workflow-level async orchestration on top of the baseline job primitives.
- Protocol-level JSON shapes and exact command contract are specified in
  `docs/protocol.md` (agent catalog/request/response schemas and execution
  intent semantics).

Minimal-success rollout profile (recommended):

- Start with catalog-driven stdio adapters (for example OpenAI bridge command)
  rather than ad-hoc RAG/training.
- Keep default interaction mode at `chat` + `ask`; enable `auto` only for
  tightly allowlisted low-risk commands.
- Include compact machine context (`state_summary` plus bounded
  `x_introspection`) instead of large free-form project dumps to keep prompts
  deterministic and understandable. Fact-type counts and truncation metadata
  tell the model when it must ask for a read-only introspection command rather
  than guess from an omitted fact.
- For local/small models, provide a domain bootstrap package:
  - command glossary and operand conventions: `docs/glossary.json` plus
    `docs/cli.md`
  - agent/protocol contract: `docs/protocol.md`
  - `docs/ai_cloning_primer.md`
  - `docs/ai_task_playbooks.md`
  - `docs/ai_prompt_contract.md`
  - `docs/examples/ai_cloning_examples.md`
  - optional term extension: `docs/ai_glossary_extensions.json`

### Candidate query/optimization command contract (current)

Current implementation is engine-level and exposed through:

- first-class `gentle_cli candidates ...`
- shared shell (`gentle_cli shell` + GUI shell panel)
- dedicated Engine Ops GUI candidate panel

Command surface:

- `candidates list`
- `candidates show SET_NAME [--limit N] [--offset N]`
- `candidates metrics SET_NAME`
- `candidates delete SET_NAME`
- `candidates generate SET_NAME SEQ_ID --length N ...`
- `candidates generate-between-anchors SET_NAME SEQ_ID --length N ...`
- `candidates score SET_NAME METRIC_NAME EXPRESSION`
- `candidates score-distance SET_NAME METRIC_NAME ...`
- `candidates score-weighted SET_NAME METRIC_NAME --term METRIC:WEIGHT[:max|min] ...`
- `candidates top-k INPUT_SET OUTPUT_SET --metric METRIC --k N ...`
- `candidates pareto INPUT_SET OUTPUT_SET --objective METRIC[:max|min] ...`
- `candidates filter INPUT_SET OUTPUT_SET --metric METRIC ...`
- `candidates set-op union|intersect|subtract LEFT RIGHT OUTPUT`
- `macros run [--transactional] [--file PATH | SCRIPT_OR_@FILE]`
- `macros template-list|template-show|template-put|template-delete|template-import|template-run ...`
- `routines list [--catalog PATH] [--family NAME] [--status NAME] [--tag TAG] [--query TEXT]`
- `routines explain ROUTINE_ID [--catalog PATH]`
- `routines compare ROUTINE_A ROUTINE_B [--catalog PATH]`
- `candidates macro [--transactional] [--file PATH | SCRIPT_OR_@FILE]`
- `candidates template-list|template-show|template-put|template-delete|template-run ...`
- `set-param NAME JSON_VALUE`
- Starter cloning-pattern pack: `assets/cloning_patterns.json` (`gentle.cloning_patterns.v1`)
- Hierarchical per-template cloning-pattern catalog:
  `assets/cloning_patterns_catalog/**/*.json`
  (`gentle.cloning_pattern_template.v1`)
- `macros template-import PATH` supports:
  - single template file
  - legacy pack file
  - recursive directory import
- Typed cloning-routine manifest baseline:
  `assets/cloning_routines.json` (`gentle.cloning_routines.v1`)
- First Gibson + restriction family baselines are now shipped:
  - routine: `gibson.two_fragment_overlap_preview`
  - template:
    `assets/cloning_patterns_catalog/gibson/overlap_assembly/gibson_two_fragment_overlap_preview.json`
  - routine: `restriction.digest_ligate_extract_sticky`
  - template:
    `assets/cloning_patterns_catalog/restriction/digest_ligation/digest_ligate_extract_sticky.json`
- GUI `Patterns` menu mirrors the catalog folder hierarchy and routes imports
  through the same shared-shell command path.
- GUI `Patterns` menu now also exposes routine catalog discovery grouped by
  family/status and routine-linked template import actions.
- Multiple template runs in one project are supported today via normal
  operation execution and persistence.
- Macro-instance lineage nodes are now first-class in graph/SVG rendering and
  record success/failure/cancel status with optional status message.
- Shared-shell macro introspection contracts are available via:
  - `macros instance-list`
  - `macros instance-show MACRO_INSTANCE_ID`
- Shared-shell preflight now supports routine-family semantic hooks in addition
  to generic typed-port checks:
  - Gibson routines validate adjacent sequence overlap compatibility against
    declared overlap length (`overlap_bp`) before mutation.
  - Restriction routines validate enzyme resolution and digest-sanity semantics
    (distinct enzyme inputs, recognition-site presence, fragment-index and
    extract-range checks) before mutation.
- Gibson specialist destination-opening suggestions must remain shared-model
  derived:
  - the selected destination sequence may contribute MCS-aware opening hints
    through existing feature annotations plus actual unique restriction-site
    resolution on that sequence
  - end geometry (`blunt`, `5' overhang`, `3' overhang`) must come from the
    shared restriction-enzyme model, not adapter-local heuristics
  - specific cutter suggestions must use shared REBASE-derived recognition/cut
    geometry and fill the actual cleavage window between recessed termini, not
    merely the recognition span text range
  - GUI may present those suggestions in a specialist-friendly way, but it must
    not hard-code vector-specific sites or maintain a separate biology rule set
  - this keeps destination-first Gibson planning aligned with the same
    annotation and restriction-site evidence already used elsewhere in GENtle
- Gibson specialist execution/reopen behavior must also remain shared-contract
  driven:
  - mutating apply goes through one engine operation
    (`ApplyGibsonAssemblyPlan`)
  - the operation log stores the canonical plan JSON used for that apply
  - GUI lineage click-to-reopen behavior reloads the saved plan from the
    operation record instead of keeping a frontend-only shadow state
  - output sequence nodes (primers + assembled product) remain ordinary engine
    sequences linked by lineage edges, not a GUI-only side channel
  - assembled-product feature transfer must remain explicit about
    opening-consumed annotations:
    - destination and insert features are transferred deterministically onto
      the assembled product through the shared engine path
    - destination features intersecting the consumed opening are now rewritten
      when a truthful projection is available:
      - one-sided overlaps are trimmed to the surviving span
      - simple spanning features are projected as multipart remnants across the
        edited locus
      - MCS-like features are projected to the edited locus as one continuous
        annotation so post-assembly restriction-site validation can include
        insert-derived sequence
    - only features that still cannot be projected honestly are dropped
      - this is especially important for MCS annotations or other vector-local
      insertion-site markers, which must be cross-checked against the
      assembled product rather than trusted from the pre-cloning vector

Concrete patch plan: routine-application assistant and alternative-awareness

- Extend routine metadata (`gentle.cloning_routines.v1`) with additive
  explanation fields used by both humans and AI:
  - `purpose`, `mechanism`, `requires[]`, `contraindications[]`
  - `confusing_alternatives[]` (routine ids)
  - `difference_matrix[]` (fixed comparison axes)
  - `disambiguation_questions[]`
  - `failure_modes[]`
- Add non-mutating shared-shell explainability routes:
  - `routines explain ROUTINE_ID`
  - `routines compare ROUTINE_A ROUTINE_B`
- Keep these routes adapter-equivalent (GUI/CLI/JS/Lua/MCP consume the same
  JSON payload; no adapter-only explanation logic branches).
- Add a GUI Routine Assistant that applies routines in deterministic stages:
  - goal capture -> ranked candidates -> compare (`why this / why not`) ->
    typed parameter form -> preflight preview -> transactional run -> export.
- Keep preflight semantics authoritative for execution gating; explanation data
  is guidance and decision context, not an execution shortcut.
- Extend protocol/run-bundle export with optional routine decision trace:
  selected routine, considered alternatives, disambiguation answers, and
  preflight summary at decision time.
- Add deterministic parity tests for explain/compare payloads and assistant
  stage mapping (`routine -> form -> preflight -> execution`).

Meta-planning layer (time/cost/local-fit) and lab-management agent constraints:

- Scope boundary (v1):
  - planning affects recommendation/ranking only,
  - execution semantics of cloning operations remain unchanged.
- Engine-owned planning contracts:
  - `gentle.planning_profile.v1`
  - `gentle.planning_objective.v1`
  - `gentle.planning_estimate.v2` (output-only; input schemas remain v1)
  - `gentle.planning_suggestion.v1`
  - `gentle.planning_sync_status.v1`
- Effective profile merge order is deterministic:
  - `global_profile -> confirmed_agent_overlay -> project_override`
- Routine-ranking payloads include planning estimates:
  - `estimated_time_hours`, `estimated_cost`, `local_fit_score`,
    `composite_meta_score`, and machine-readable explanation details.
- A separate synthetic bench-step catalog models one restriction/ligation
  routine, never the computational macro script. Hands-on and unattended work
  are sums; elapsed ranges use dependency-only critical paths plus the existing
  delay heuristic. Other routines retain explicitly labelled legacy elapsed
  scalars and unknown breakdowns. These are not validated laboratory timings.
- The read-only Protocol Overview projects those recorded steps through one
  source-bound report and deterministic SVG in `routines explain`. Its GUI
  uses the same dependency geometry/details, never another schedule. Columns
  mean dependency depth, not elapsed time; arrows are prerequisites, not
  material transfers. Unmodelled/legacy records stay unavailable. Planned
  steps create no lineage nodes, engine operations or approvals. Existing
  molecular protocol cartoons remain separate until material identities are
  explicitly bound; computational macro scripts are not bench protocols.
- Molecular workflow composition is an operation/product DAG. Products carry
  dataflow between sequential transformations, parallel preparation branches
  and later joins. Named recipes are collapsible graph views, not alternative
  execution semantics. Expanded GUI and exported graphics must project the
  same engine-owned records and retain whether each node is an executed
  operation, an idealised computed state or only a planned mechanism step.
  The first concrete projection is embedded in restriction-cloning PCR handoff
  reports: it preserves the existing `PcrAdvanced`, insert/vector `Digest` and
  planned `Ligation` payloads while making their parallel preparation and
  fan-in explicit. Its GUI SVG is generated from that portable report record;
  it does not replace the current ordered workflow executor or claim that the
  planned transformations occurred.
- Portable molecular cartoons must carry stable event, molecule-state, strand
  and coordinate-segment identities from their shared report. GUI hit testing,
  exported SVG and later cross-view navigation must resolve those identities,
  never labels, colours, sequence equality, screen position or a previous
  preview. The first duplex-end implementation is the read-only exact
  5′-resection preview. Its SVG is a projection of the validated report and its
  display selection remains UI-only.
- Ranking and `max_time_hours` keep the original family/base scalar plus
  summed delays, independently of that display model. The shared explanation
  records `time_policy` and all views label this legacy policy proxy. Merely
  adding/changing a synthetic bench model cannot improve a candidate's score,
  change its family winner or change a guardrail verdict. A calibrated timing
  policy would require a separate decision, not automatic cross-basis ranking.
- Cost totals retain their previous arithmetic, exposing stock-drawn material,
  one-unit missing-material purchasing proxy, machine-run and routine-base
  components. Unknown/unpriced classes remain explicit; none is an orderable
  quote or quantity-aware inventory calculation.
- Purchasing simplification (explicit v1 design decision):
  - missing required local material class adds procurement delay,
  - default delay is `10` business days (`procurement_business_days_default`),
  - item-level override supported (`inventory.<class>.procurement_business_days`),
  - delay is applied once per missing required class (deduplicated),
  - business-day delays map to `estimated_time_hours` using the deterministic
    approximation `24h * 7/5` per business day, not an actual calendar or date.
- Lab-management agent integration policy:
  - sync mode supports both pull and push suggestion capture,
  - all incoming/outgoing agent updates are persisted as `pending` suggestions
    with source/confidence/snapshot metadata,
  - updates are advisory; activation requires explicit user accept/reject
    action (no auto-apply).

Sequence-linked construct reasoning graph direction:

- The logic of "which region to take, how much context to keep, what to fuse
  next, and which construct candidate best matches the objective" belongs in
  GENtle's shared engine, not in adapter-local AI/GUI logic.
- This layer should remain sequence-linked, inspectable, and editable:
  - genomic/transcript spans stay visible on sequence coordinates,
  - decision nodes derive reusable facts/candidates from those spans,
  - humans can accept/reject/lock or boundary-edit those nodes explicitly.
- Not every reasoning input is itself a sequence span:
  - host-strain genotype/phenotype, host-transition steps, helper-vector
    profile traits, and medium/selection conditions must remain first-class
    reasoning nodes in the same portable graph even when they do not map to
    one coordinate interval on the plasmid or genome.
  - only sequence-backed consequences of those nodes (for example exact
    methylation-sensitive motifs, complementation genes carried on the
    construct, or repeat/self-similarity windows) should render as DNA-window
    overlays.
  - repeat/self-similarity and future mobile-element/RepeatMasker-style
    findings should enter the same engine-owned `annotation_candidates` /
    `annotation_candidate_summaries` pathway rather than inventing a second
    adapter-local overlay or raw glyph track for similarity analysis.
  - UCSC `rmsk`/RepeatMasker table resources should stay assembly-specific and
    interval-indexed in shared resource code; adapters should materialize only
    overlapping rows into GENtle features and preserve original `repName`,
    `repClass`, and `repFamily` qualifiers for display/filtering.
  - Prepared `rmsk` interval indexes are the shared overlap-service boundary:
    engine, shell, GUI, and future adapters should query/project them through
    the same coordinate helper, including chromosome/contig alias resolution,
    then materialize selected rows as ordinary `repeat_region` sequence features
    rather than inventing parallel repeat tracks.
  - frontends must not fake non-sequence host facts as anonymous sequence spans
    just to make them visible.
- Evidence classes must remain explicit rather than collapsed into one opaque
  confidence value:
  - `hard_fact`
  - `reliable_annotation`
  - `context_evidence`
  - `soft_hypothesis`
- Restriction-site positions and cDNA-confirmed exon boundaries are examples of
  hard facts; TFBS and similar regulatory-role calls are expected to remain
  soft hypotheses unless independently validated.
- Fuzzy logic may be used inside explicit decision nodes for tradeoffs such as
  compactness vs baggage or host-fit vs confidence, but not for exact sequence
  geometry facts.
- Routine/protocol execution stays downstream of construct reasoning:
  - reasoning derives construct candidates,
  - Routine Assistant/routine ranking chooses how to build them,
  - execution semantics remain deterministic.
- The reasoning graph must remain portable across GUI/CLI/JS/Lua/MCP/ClawBio
  and usable offline from project metadata/run-bundle artifacts.
- Catalog-backed reference/helper knowledge must remain compatible with this
  reasoning direction:
  - source/install metadata ("where do I fetch or prepare this asset from?")
    must stay separate from semantic helper/construct metadata ("what does this
    vector/host/helper offer, require, or constrain?")
  - helper/vector semantics should normalize into engine-owned portable records
    (affordances, constraints, functional components, and typed relationships)
    rather than living only in adapter prompts or free-text notes
  - exact commercial-vector planning must use catalog-owned, versioned sequence
    expectations rather than product-specific constants in engine code. A
    supplied or explicitly fetched sequence is checked against those portable
    expectations, and unresolved or rejected identity fails closed before
    construct commands are emitted; sequence validation is not a claim about
    physical stock identity
  - helper list/status surfaces now carry the first normalized helper
    `interpretation` record; new adapters and future planner routes should
    extend that shared record instead of inventing parallel helper-meaning
    payloads
  - that shared interpretation record may include normalized ontology-friendly
    terms and routine-planning hints; downstream tools should consume those
    fields directly rather than re-deriving helper/vector compatibility from
    prose descriptions
  - normalized helper terms are resolved through a catalog-extensible helper
    semantics vocabulary (`assets/helper_semantics_vocabulary.json` plus
    system/user/project overlays) so local construct classes can add aliases,
    descriptions, and routine hints without changing engine code
  - architectural decision:
    the helper semantics vocabulary is a deterministic engine-owned knowledge
    layer, not an agent-interface substitute or prompt convention. Agent
    surfaces may consume, explain, rank, and suggest additions to this
    vocabulary, but they must not be the source of truth for helper/vector
    meaning.
  - this separation matters because the vocabulary provides:
    - deterministic behavior across GUI/CLI/JS/Lua/MCP/ClawBio
    - local and network-independent operation for air-gapped or reproducible
      deployments
    - debuggable, versionable, reviewable JSON facts instead of hidden prompt
      state
    - explicit overlay provenance for built-in, system, user, and project
      knowledge
    - stable machine-readable terms that planning, routine ranking, and
      constraint reasoning can consume without re-interpreting prose
  - therefore resolved vocabulary inspection and validation are part of the
    architecture, not merely convenience UI: shared routes such as
    `helpers vocabulary list` and `helpers vocabulary doctor` expose the
    effective term catalog, aliases, descriptions, sources, routine hints,
    fragment digests, duplicate canonical terms, alias collisions, and
    routine-hint/routine-family diagnostics so users, agents, MCP, and ClawBio
    can debug what GENtle will treat as known before it interprets helper
    constructs
  - the emerging reasoning/constraint engine should consume those normalized
    records so catalog-backed helper knowledge, planner suggestions, and future
    ontology terms stay aligned across GUI/CLI/MCP/ClawBio instead of growing
    separate frontend-local interpretations
  - richer ontology-backed vocabularies are expected later, but the first
    catalog-semantic layer should already preserve enough typed structure that
    future ontology mapping is additive rather than a rewrite

Gene-group knowledge-layer rule:

- Public ontologies such as Gene Ontology are reference/evidence namespaces, not
  the sole authority for how GENtle users may group genes.
- GENtle needs a local, deterministic, catalog-extensible gene-group layer for
  lab-facing concepts that are useful in experimental reasoning even when they
  are not accepted terms in a public ontology, such as reprogramming-factor
  shorthand, clinical/research panels, family aliases, or project-specific
  gene cohorts.
- A gene-group record should keep:
  - stable id, label, aliases, short description, and long definition
  - scope, including organism/taxon, symbol namespace, and optional reference
    genome/transcript-source expectations
  - membership rows with canonical gene symbol/id, optional species-specific
    identifiers, evidence notes, confidence/status, and provenance
  - external mappings such as GO, Reactome, MSigDB, HPO, MeSH, UniProt keyword,
    or lab/project namespaces when available
  - curation status (`draft`, `reviewed`, `curated`, `deprecated`) and source
    provenance sufficient for offline debugging and reproducible reports
- GO mappings are therefore additive anchors: a GENtle group may point to GO
  terms where useful, but lack of a GO term must not prevent a lab-useful group
  from existing locally.
- Gene Ontology should be represented through the same resource/catalog
  discipline as other external data: a declared namespace/resource in the
  catalog metadata, explicit mappings on records, and doctor/debug output for
  malformed or unsupported mappings.
- AI-assisted gene-group creation is allowed only as a provenance-marked draft
  workflow:
  - the user supplies a long definition / scope
  - an agent may propose a stable id, label, short description, aliases, and
    candidate gene memberships
  - the shared `gene-groups draft` route stores the proposal as a draft catalog
    fragment with generation provenance, an input-description hash, candidate
    memberships/external mappings, explicit separation between user-supplied
    and agent/literature-suggested candidates, unresolved candidates, warnings,
    and `review_required=true`
  - GENtle must not treat AI-proposed memberships as curated facts until a user
    or project policy promotes them
- Downstream operations consume resolved catalog records, not hidden prompt
  state. This keeps group-based promoter/TFBS comparisons, motif-order queries,
  RNA-read cohorts, CUT&RUN summaries, MCP tools, and ClawBio reports
  deterministic and inspectable.
- Long-running runbooks and release evidence bundles that use a group should
  snapshot the resolved group record and catalog/overlay provenance beside the
  generated analysis artifacts, so later readers can reproduce which reviewed
  lab term, ontology anchor, or project-local cohort definition was active.

Decision-trace capture/export contract (detailed plan):

- Why this exists:
  - Routine execution provenance currently captures what ran, but not why one
    routine was selected over alternatives.
  - `decision_trace` closes that gap by serializing user/agent intent,
    alternatives considered, preflight gating, and final execution outcome in
    one deterministic record.
- Non-goals for phase 1:
  - No autonomous recommendation engine.
  - No hidden ranking logic in adapters.
  - No mutation of execution behavior based on trace content.

- Scope (phase 1):
  - Capture routine-selection intent and gating outcomes from GUI
    `Routine Assistant` runs.
  - Persist traces in project metadata while a session is active.
  - Include the finalized trace payload in `ExportProcessRunBundle` output.
  - Keep all fields additive and optional for backward-compatible loading.

- Lifecycle capture points (ordered):
  - `assistant_started`: assistant session ID allocated, source adapter recorded.
  - `intent_captured`: goal text/query text plus routine-list filters recorded.
  - `candidates_shown`: deterministic ordered candidate IDs snapshot recorded.
  - `routine_selected`: selected routine ID + presented alternatives snapshot.
  - `comparison_opened` (0..N): each compare pair and comparison payload hash.
  - `disambiguation_answered` (0..N): ordered answer commits, no inferred values.
  - `bindings_committed`: typed input-port bindings frozen for preflight.
  - `preflight_evaluated` (1..N): latest preflight snapshot retained as
    canonical gate state, prior snapshots retained in history.
  - `execution_submitted` (0..1): transactional flag and submission timestamp.
  - `execution_finished` (0..1): success/failure plus macro-instance and op IDs.
  - `trace_exported` (0..N): run-bundle path(s) and export timestamps.

- Trace object schema (planned):
  - schema: `gentle.routine_decision_trace.v1`
  - identity:
    - `trace_id` (deterministic per assistant run)
    - `source` (`gui_routine_assistant`, then `cli/js/lua`)
    - `status` (`draft`, `preflight_failed`, `ready`, `executed`,
      `execution_failed`, `aborted`, `exported`)
    - `created_at_unix_ms`, `updated_at_unix_ms`
  - intent and search context:
    - `goal_text`
    - `query_text`
    - `candidate_snapshot`:
      - applied list/search filters
      - ordered candidate routine IDs displayed to the user
      - optional `catalog_version`/`catalog_hash`
  - selection and alternatives context:
    - `selected_routine` (id/title/family/status/template)
    - `alternatives_presented` (ordered routine IDs)
    - `candidate_planning_scores[]` keeps `estimated_time_hours` as the
      modeled typical elapsed time (or legacy scalar when no model was used).
      Its optional `estimated_time_hours_basis` identifies which quantity was
      recorded. `time_policy_proxy_hours` instead records the input to ranking
      and the time limit. `guardrail_failures[]` explains the recorded limit
      result. Older traces keep unknown hours/basis and unrecorded reasons
      rather than deriving them from the elapsed estimate or current policy.
    - `comparisons` (ordered):
      - `left_id`, `right_id`
      - shared/left-only/right-only tags
      - aligned `difference_matrix` rows consumed by UI
      - optional payload hash for determinism/debug
  - disambiguation context:
    - `disambiguation_questions_presented` (ordered IDs/text)
    - `disambiguation_answers` (ordered by question ID)
    - free-text allowed now; typed answer schema is additive in later version
  - parameter and gating context:
    - `bindings_snapshot` (typed port -> bound value map)
    - `preflight_history` (ordered snapshots)
    - `preflight_snapshot` (last snapshot, canonical):
      - `can_execute`
      - `warnings[]`
      - `errors[]`
      - `contract_source`
      - optional checked-port summary hash/count
  - execution context:
    - `execution_attempted`
    - `execution_success`
    - `transactional`
    - `macro_instance_id` (when available)
    - `emitted_operation_ids` (ordered)
    - `execution_error` (structured summary if failed)
  - export context:
    - `export_events[]`:
      - `run_bundle_path`
      - `exported_at_unix_ms`
      - optional `bundle_hash`

- Run-bundle placement (planned):
  - `gentle.process_run_bundle.v1` includes top-level
    `decision_traces[]` (ordered by `created_at_unix_ms` then `trace_id`).
  - Bundle export can include:
    - all traces (default for reproducibility)
    - selected trace by ID (optional future export filter)

- Determinism and normalization rules:
  - Stable ordering is mandatory for candidates, comparisons, questions,
    answers, preflight snapshots, and emitted operation IDs.
  - Missing optional values are represented explicitly as `null` or empty arrays
    (no adapter-specific field dropping).
  - Text normalization at capture time:
    - trim outer whitespace
    - preserve user-entered interior whitespace
    - preserve case (no adapter-side rewriting)
  - Trace ID generation must be deterministic relative to assistant session
    identity and monotonic local counter, not wall-clock randomness.

- Failure/cancel behavior:
  - If execution is never submitted, export partial trace with
    `execution_attempted=false` and current status (`draft`,
    `preflight_failed`, or `aborted`).
  - If preflight fails, trace remains exportable and includes complete
    `preflight_snapshot` + history.
  - If execution fails, trace includes structured failure summary and emitted
    operation IDs up to failure boundary.

- Retention and redaction policy (phase 1):
  - Trace fields must avoid secret capture by default; only user-visible
    assistant inputs and deterministic engine outputs are recorded.
  - File paths may be stored when they are explicit binding inputs; no
    automatic expansion of unrelated environment paths.
  - Additive redaction flags may be introduced later, but default export is
    full trace for reproducibility.

- Adapter-parity target:
  - GUI is phase-1 producer.
  - CLI/JS/Lua should submit equivalent payloads through the same schema once
    routine-assistant flows are exposed there.
  - Adapters may differ in UX, but not in serialized field meaning or
    ordering semantics.

- Validation and test expectations:
  - deterministic snapshot tests for success/failure/aborted traces
  - round-trip load/save test preserving ordering and null/empty field shape
  - run-bundle export tests verifying trace inclusion and stable serialization
  - parity tests where the same staged decisions from different adapters yield
    schema-equivalent trace payloads.

This enables reusable query composition:

1. generate explicit candidate sets
2. attach base/derived scores
3. run explicit optimizer primitives (weighted objective, top-k, Pareto frontier)
4. filter by absolute threshold and/or quantile
5. intersect/union/subtract with other candidate sets

### Primer/qPCR and sequence-specific RT-primer report command contract (baseline)

Primer-pair, qPCR, and terminal-exon sequence-specific RT-primer-pool design are
first-class engine operations plus shared-shell inspection/export paths:

- Engine operation:
  - `DesignPrimerPairs { template, roi_start_0based, roi_end_0based, forward, reverse, pair_constraints?, min_amplicon_bp, max_amplicon_bp, max_tm_delta_c?, max_pairs?, report_id? }`
  - `DesignTerminalExonRtPrimerPool { request }`
  - `ExportTerminalExonRtPrimerPoolReport { report_id, path }`
  - `PcrOverlapExtensionMutagenesis { template, edit_start_0based, edit_end_0based_exclusive, insert_sequence?, constraints?, output_prefix? }`
  - `DesignQpcrAssays { template, roi_start_0based, roi_end_0based, forward, reverse, probe, pair_constraints?, min_amplicon_bp, max_amplicon_bp, max_tm_delta_c?, max_probe_tm_delta_c?, max_assays?, report_id? }`
  - `TestCdnaPcr { seq_id, source_feature_id, forward_primer, reverse_primer, transcript_id?, min_amplicon_bp?, max_amplicon_bp?, max_mismatches?, require_3prime_exact_bases?, path?, svg_path?, materialize_products?, product_output_prefix?, product_gel_svg_path?, product_gel_ladders? }`
  - `TestCdnaQpcr { seq_id, source_feature_id, forward_primer, reverse_primer, probe, transcript_id?, min_amplicon_bp?, max_amplicon_bp?, max_mismatches?, require_3prime_exact_bases?, path?, svg_path?, materialize_products?, product_output_prefix?, product_gel_svg_path?, product_gel_ladders? }`
  - `BuildTranscriptQpcrPanel { seq_id, source_feature_id, shared_qpcr_report_id, path? }`
  - `DesignTranscriptAssayPanel { seq_id, source_feature_id, assay_kind?, cdna_synthesis?, objective, coverage_policy, forward, reverse, probe, pair_constraints?, min_amplicon_bp?, max_amplicon_bp?, max_tm_delta_c?, max_probe_tm_delta_c?, max_assays_per_class?, max_mismatches?, require_3prime_exact_bases?, oligo_dt_5prime_risk_threshold_bp?, junctions[], junction_evidence_paths[], junction_evidence_priority?, min_3prime_junction_overlap_bp?, min_5prime_junction_overlap_bp?, annotation_release?, report_id?, path? }`
  - `TestCdnaQpcrFasta { cdna_fasta_paths[], forward_primer, reverse_primer, probe, transcript_id?, min_amplicon_bp?, max_amplicon_bp?, max_mismatches?, require_3prime_exact_bases?, path?, svg_path? }`
  - `forward`/`reverse` side constraints now include optional sequence-level filters:
    `fixed_5prime`, `fixed_3prime`, `required_motifs[]`, `forbidden_motifs[]`,
    and `locked_positions[]` (offset/base locks, IUPAC-aware).
  - cDNA PCR/qPCR assay testing derives transcript templates through the same
    engine-owned splicing/qPCR transcript-template path used by transcript-aware
    qPCR design, or streams external transcript FASTA/FASTA.gz records through
    the same primer/probe/product scanner for broad Ensembl cDNA/ncRNA screens;
    adapters may choose how to present reports, but must not construct
    competing cDNA products or transcript hit geometry locally.
  - terminal-exon RT-primer-pool design composes the same engine-owned
    Splicing Expert grouping, mature-transcript construction, strand-aware
    exon mapping, primer heuristics, operation history, and report persistence.
    The GUI and command adapters supply ordered target identities and display
    the resulting report; they must not independently infer a terminal exon,
    reverse-complement a target window, or rerank pool members.
  - each terminal-exon target resolves one explicit transcript. Candidate
    windows are wholly within its terminal exon and are measured from that
    exon's transcript-oriented start, including for reverse-strand genes. The
    sequence-specific 3-prime segment is the reverse complement of the selected
    mature-transcript window and the complete oligo is the fixed 5-prime
    adapter followed by that segment.
  - terminal-exon RT-primer-pool selection is deliberately priority ordered:
    earlier request targets are fixed before later targets are ranked against
    the existing pool. Fixed-adapter, self-, and prior-pool complementarity are
    ranked before distance from the terminal-exon start. Tm is retained as a
    descriptive metric but is not a ranking input in this workflow.
  - this initial RT-primer-pool operation does not claim whole-transcriptome or
    whole-genome specificity. Such evidence must remain a separate explicit
    screen rather than being inferred from terminal-exon geometry or low local
    complementarity scores.
  - multi-transcript assay panels group transcripts as fundamentally
    indistinguishable only when their normalized mature cDNA bytes are
    identical. Near matches remain separate design classes.
  - multi-transcript assay kind is additive and backward compatible: omitted
    mode remains TaqMan, while endpoint RT-PCR and SYBR qPCR use primer-only
    records. Endpoint first x terminal combinations come only from annotated
    mature transcripts; requested junctions are evaluated outside the bounded
    automatic-anchor search and retain explicit required/preferred outcomes.
  - oligo-dT RT completeness is represented per transcript-by-assay cell as
    annotation-derived 3-prime-to-5-prime reach. Categorical risk requires an
    explicit experiment-specific threshold; structural target absence and
    geometrically indeterminate no-product outcomes remain distinct.
  - exact-hit prefilters may only prove negative cases. When mismatch-tolerant
    amplification is permitted, the full cDNA assay scanner remains the source
    of truth and candidates are not discarded for lacking an exact hit.
  - transcript-derived cDNA PCR/qPCR assay tests are intentionally
    non-mutating unless `materialize_products` is set or `product_gel_svg_path`
    is requested. In the materializing path, GENtle derives each detected
    product sequence from the transcript template, creates deterministic
    product sequence entries, groups them into one singleton/pool container,
    and renders optional product-gel SVGs through the shared pool-gel renderer
    so non-specific products remain visible as multiple vial/gel bands.
    Materialization is idempotent: repeat runs with the same assay, transcript,
    coordinates, and product sequence reuse the existing product sequence ids
    and matching product container instead of minting duplicate vials.
    Product-gel layouts also emit engine-owned text band rows/summary lines so
    Telegram, CLI, ClawBio, JS, and Lua can explain the gel even when an image
    preview is unavailable or text labels fail to rasterize on a host.
  - cDNA PCR/qPCR reports and transcript-aware qPCR assay contexts carry
    engine-owned genomic-DNA carryover risk classifications. The classification
    uses mapped exon/source ranges, junction-spanning primer/probe evidence, and
    the configured amplicon window so GUI, CLI, ClawBio, JS, and Lua present the
    same cDNA-vs-genomic contamination warning semantics.
  - cDNA assay reports own the transcript-map graphic
    (`gentle.cdna_assay_transcript_map.v1`) that overlays functional
    amplicons, primer hits, and probe hits on transcript cDNA axes; adapters
    and ClawBio wrappers should export or rasterize that SVG instead of
    recalculating assay geometry.
  - `DesignPrimerPairs` materializes graph-visible outputs:
    - one derived sequence per forward/reverse primer in each accepted pair
    - one container per primer pair (forward + reverse members)
    - lineage edges from template sequence to each created primer sequence
    - these outputs are in-silico primer instantiations, not proof that the
      corresponding physical oligos have been ordered, received, or found in
      local stock
  - `PcrOverlapExtensionMutagenesis` materializes graph-visible staged outputs:
    - outer/inner primer sequences
    - stage-1 left/right fragments and stage-2 mutant product
    - stage-specific containers for left/right/final assemblies
- Persisted metadata:
  - `primer_design_reports` (`gentle.primer_design_reports.v1`)
  - `qpcr_design_reports` (`gentle.qpcr_design_reports.v1`)
  - report payload schema: `gentle.primer_design_report.v1`
  - terminal-exon RT-primer request schema:
    `gentle.terminal_exon_rt_primer_pool_request.v1`
  - terminal-exon RT-primer report schema:
    `gentle.terminal_exon_rt_primer_pool.v1`
  - report payload schema: `gentle.qpcr_design_report.v1`
  - transcript assay panel payload schema: `gentle.transcript_assay_panel.v2`
- Shared-shell commands:
  - `primers design REQUEST_JSON_OR_@FILE [--backend auto|internal|primer3] [--primer3-exec PATH]`
  - `primers design-terminal-exon-rt-pool REQUEST_JSON_OR_@FILE`
  - `primers design-qpcr REQUEST_JSON_OR_@FILE [--backend auto|internal|primer3] [--primer3-exec PATH]`
  - `primers test-cdna-pcr SEQ_ID FEATURE_ID --forward SEQ --reverse SEQ [...] [--svg OUTPUT.svg] [--materialize-products] [--product-gel-svg OUTPUT.svg]`
  - `primers test-cdna-qpcr SEQ_ID FEATURE_ID --forward SEQ --reverse SEQ --probe SEQ [...] [--svg OUTPUT.svg] [--materialize-products] [--product-gel-svg OUTPUT.svg]`
  - `primers test-cdna-qpcr-fasta CDNA_FASTA[.gz] [CDNA_FASTA[.gz] ...] --forward SEQ --reverse SEQ --probe SEQ [...] [--svg OUTPUT.svg]`
  - `primers seed-from-feature SEQ_ID FEATURE_ID`
  - `primers seed-from-splicing SEQ_ID FEATURE_ID`
  - `primers list-reports`
  - `primers show-report REPORT_ID`
  - `primers export-report REPORT_ID OUTPUT.json`
  - `primers list-qpcr-reports`
  - `primers show-qpcr-report REPORT_ID`
  - `primers export-qpcr-report REPORT_ID OUTPUT.json`

Adapter contract:

- `gentle_cli` exposes this surface directly (`gentle_cli primers ...`) by
  forwarding into the same shared-shell parser/executor path.
- JS/Lua adapters consume the same operation contract via `apply_operation`;
  Python uses `GentleClient.op(...)`; and MCP/agent callers use the published
  typed operation through the generic MCP `op` tool. All can use the same
  report inspection/export routes; the specialized shell spelling need not be
  duplicated as a dedicated MCP tool.
- No adapter-specific primer-design business logic is permitted.
- ROI seed helpers are intentionally non-mutating and return seed payload
  schema `gentle.primer_seed_request.v1` with ready-to-run operation JSON for
  both pair-PCR and qPCR design.

Primer3 wrapper integration status (baseline implemented):

- `DesignPrimerPairs` remains the canonical external contract for
  GUI/CLI/JS/Lua/agent/MCP entry points; Primer3 integration is an engine
  backend implementation detail.
- Engine backend selection is now explicit and deterministic via parameters:
  - `primer_design_backend = auto|internal|primer3`
  - `primer3_executable` (default `primer3_core`)
- The GUI's `Primer backend and Primer3 preflight` panel already exposes
  backend/executable settings and an explicit `Probe Primer3` action. It calls
  the shared engine preflight and displays reachability, version/progress
  capability, resolved path, working directory and probe diagnostics. The
  shared-shell equivalent is `primers preflight`; implementation does not
  establish current-candidate native GUI acceptance.
- `auto` mode attempts Primer3 and deterministically falls back to the internal
  backend with explicit warning text when Primer3 is unavailable.
- GENtle probes `primer3_core --help` once per resolved executable identity and
  enables `--progress` only when that option is advertised. Its bounded
  per-record work counters are parsed from stderr without mixing status lines
  into Boulder output or backend error text. These counters describe candidate
  evaluations, not elapsed time or an ETA.
- On Unix, GENtle explicitly unblocks `SIGUSR1` in the child before `exec` so
  Primer3's progress handler remains usable even though GENtle reserves that
  signal for its own diagnostics. Once a valid progress row has established
  support, a stalled status stream is prompted with `SIGUSR1`; GENtle does not
  signal a binary before support has been observed.
- A legacy Primer3 binary whose help omits `--progress` is launched directly
  without the flag. If a binary advertises the option but rejects it at run
  time, GENtle retries once without the flag. Cancellation of a progress-
  capable run terminates and reaps the child and is never reinterpreted by
  `auto` mode as permission to fall back to the internal backend.
- Primer3 outputs are normalized into the existing
  `gentle.primer_design_report.v1` pair schema with shared deterministic
  ranking/tie-break behavior.
- Reports now carry backend provenance metadata:
  - requested backend
  - used backend
  - optional fallback reason
  - optional Primer3 executable/version details
- Remaining work:
  - deeper Primer3 constraint mapping parity for edge-case constraints
  - broader fixture-backed equivalence matrix between internal and Primer3
  - multi-BLAST specificity tiers integrated into primer-pair post-filtering

### Primer/PCR/BLAST UI and internal BLAST abstraction plan (new)

Goal: present coherent user interfaces for single-primer design, primer-pair
design, and BLAST, while enforcing one engine-owned BLAST abstraction reused by
all three pathways.

Detailed implementation plan: `docs/primer_design_specialist_plan.md`.

Current status (2026-03-01):

- Engine now implements layered BLAST option resolution and validation, with
  persisted request/effective option provenance in BLAST reports/import history.
- Shared-shell/CLI and JS/Lua routes can now submit per-request BLAST JSON
  option overrides.
- GUI now includes a BLAST options section with quick controls, presets,
  advanced JSON editing, and engine-backed effective-options preflight preview.

Internal abstraction (engine-owned, adapter-neutral):

- Add a shared BLAST service boundary used by GUI/CLI/JS/Lua/MCP-facing flows:
  - request shape includes:
    - query payload(s)
    - target genome/helper selection
    - `task`
    - JSON options object (`options_json`) for advanced thresholds/controls
  - response shape includes:
    - parsed hits
    - warnings/errors
    - invocation/provenance
    - resolved effective options (post-default merge)
  - progress shape includes:
    - phase/status text
    - query-level done/total counts
    - elapsed time
- Keep deterministic option resolution in engine:
  - built-in defaults
  - optional defaults file
  - project-level override operation
  - per-request JSON override
  - strict validation for unknown keys and type/range mismatches
- Primer and primer-pair scoring/specificity steps must call this service, not
  invoke BLAST binaries directly from adapter/UI code.

BLAST specialist UI direction:

- Keep the dedicated BLAST viewport and evolve it to a five-block structure:
  1. Input (`manual`, `project sequence`, `project pool`)
  2. Target (`prepared genome/helper`)
  3. Options (quick controls + advanced JSON editor + presets)
  4. Execution (run/cancel/retry with shared progress contract)
  5. Results (hits table, import-to-track, export JSON, invocation detail)
- Show both invocation template (pre-run) and resolved invocation (post-run)
  consistently in status/results.

Single-primer design UI direction:

- Add a dedicated primer-design specialist window, sequence-context aware.
- Required sections:
  - target region (selection/feature/manual coordinates)
  - primer constraints (length/GC/Tm/3' rules/homopolymer/ambiguity)
  - specificity policy (none/quick/strict) backed by shared BLAST service
  - ranked result list with per-primer diagnostics
- Provide actions to annotate selected primer(s), export sets, and forward
  selected primers into PCR workflows.

Primer-pair (PCR) design UI direction:

- Keep `DesignPrimerPairs` as canonical engine operation and expand GUI around
  explicit pair-design workflows (amplicon intent + pair constraints +
  specificity tier + ranked reports).
- Paint-first pair-PCR interaction is adapter/UI orchestration on top of the
  existing `DesignPrimerPairs` contract:
  - semantic paint roles are fixed (`ROI`, upstream window, downstream window)
    and map to deterministic ROI/queue metadata, not to adapter-local biology
    logic.
  - painted state is GUI/session state; no engine operation schema changes are
    introduced for this UX layer.
- Dedicated PCR specialist routing should stay on shared UI-intent contracts
  (`ui open pcr-design`, `ui focus pcr-design`) so GUI/agent adapters can
  request the same sequence-context PCR workspace deterministically.
- Pair-specificity stages that fan out into multiple BLAST checks must use the
  same async progress/cancel semantics as standalone BLAST.
- Selected pair handoff into `Pcr`/`PcrAdvanced`/`PcrMutagenesis` should be
  explicit and deterministic (no adapter-local hidden transformations).

Parity/invariant requirements:

- No adapter-specific biology logic for primer/blast scoring.
- Same request/response/progress/provenance semantics across GUI/CLI/JS/Lua.
- Operation history and lineage summaries must preserve BLAST invocation and
  effective-option provenance for primer and primer-pair specificity checks.

Local anchor model (for candidate/extraction workflows):

- Local sequence anchors are an in-sequence abstraction (`SequenceAnchor`) and
  are intentionally separate from genome-provenance anchoring metadata used by
  `ExtractGenomeRegion`/`ExtractGenomeGene`/`ExtendGenomeAnchor`.
- Current local anchor forms: absolute `Position` and `FeatureBoundary`
  (`Start|End|Middle`).

Feature-distance geometry controls (engine + shell/CLI):

- `--feature-geometry feature_span|feature_parts|feature_boundaries`
- `--feature-boundary any|five_prime|three_prime|start|end`
- `--strand-relation any|same|opposite`
- defaults preserve prior behavior (`feature_span` + `any`)
- `--feature-boundary` is only meaningful with `feature_boundaries`

## 8. Rendering and interpretation direction

Two additional layers are needed for full human/AI collaboration:

1. `state -> view model -> rendering`
2. `human drawing/image -> interpreted state proposal` (later)

Important separation:

- Engine remains deterministic and biology-centric
- Rendering remains presentation-centric
- Image interpretation remains probabilistic and should output proposals,
  not direct mutations without confirmation
- Local sequence orientation and genomic strand are independent contracts.
  Engine-owned locus reports must state both the genomic gene strand and the
  direction in which local coordinates increase on the display. Renderers use
  the latter exactly once; they must not infer a second reversal from genomic
  strand after an import has already produced a gene-oriented reverse
  complement. Coordinate-bearing strand metadata should expose explicit local
  and genomic values rather than one frame-ambiguous field.

### Feature expert view contract (implemented baseline)

Expert plots for selected features are engine-owned view models, not GUI-local
recomputations. This keeps GUI/CLI/JS/Lua behavior aligned.

Shared view model:

- `FeatureExpertTarget`: stable target selector
  (TFBS feature, restriction site, splicing-seeded feature, or isoform panel).
- `FeatureExpertView`: typed payload with one of:
  - `TfbsExpertView`
  - `RestrictionSiteExpertView`
  - `SplicingExpertView`
  - `IsoformArchitectureExpertView`

TFBS expert semantics:

- One motif column per PSSM position.
- Column bar total height is information content:
  - `IC_j = 2 + sum_b (p_j,b * log2(p_j,b))`
  - convention: `0 * log2(0) = 0`
- Nucleotide segments stack within each bar by their relative frequencies
  (`p_j,A/C/G/T`).
- The matched sequence instance is overlaid as a polyline crossing the chosen
  base segment in each column.
- Instruction text is part of the shared model so GUI and exported SVG can show
  consistent explanatory wording.
- A versioned motif ID identifies one matrix, not a factor-name alias for a
  different release. Compact resource supplementation must match the exact ID;
  explicit runtime PFMs take precedence over bundled values. Historical matrix
  versions must not be silently substituted for current IDs or vice versa.

Motif-layering rule:

- GENtle now has two related but distinct motif-interpretation families:
  - generic DNA motif statistics and score tracks (currently JASPAR/TFBS/PSSM)
  - splice-aware RNA-binding motif interpretation (currently ATtRACT/RBP)
- Generic motif statistics are sequence-window centric:
  - matrix normalization
  - log-odds or related score transforms
  - per-position/per-window score summaries
  - score-oriented exports/figures over a chosen DNA span
- Splice-aware RBP interpretation is context centric:
  - transcript-strand filtering
  - exon / donor flank / acceptor flank / intron classification
  - explicit organism fallback behavior
  - provenance tied to one local motif resource snapshot
- Shared math should be reused where biologically appropriate, but the product
  contracts must stay distinct:
  - TFBS/PSSM score-track contracts must not silently become splice-evidence
    contracts
  - ATtRACT splice-evidence payloads must not silently collapse into generic
    promoter/TF score tracks
- If ATtRACT gains PWM/PSSM-backed scoring, that work should reuse one shared
  motif-statistics helper layer under the engine while preserving the
  higher-level RBP/splicing payload semantics.

Restriction-site expert semantics:

- Render a compact top/bottom strand view for the recognized site context.
- Mark cleavage position explicitly.
- Include enzyme/site metadata and shared instruction text.

Splicing expert semantics:

- Group transcripts by shared locus/gene context and strand.
- Render one transcript lane per isoform on a shared coordinate axis.
- Keep exon/intron geometry coordinate-true (labels never resize feature
  geometry).
- Mark donor/acceptor boundaries with canonical/non-canonical motif context.
- Summarize alternative-splicing events and transcript-vs-exon membership in a
  matrix.
- Loaded UniProt evidence is relevant only through an exact normalized xref to
  an explicitly identified transcript in the displayed locus, or an exact
  stable Ensembl gene-ID xref to its unambiguous annotated gene ID. Names,
  labels, lengths and projections do not establish relevance. Without either
  relation, transcript reference status stays `not_evaluated`; a gene-only
  relation never establishes a transcript xref. The engine owns classification
  and content-bound evidence shared by all presentation adapters.
- Render junction-support arcs from the same engine payload used by GUI and
  SVG export.

Isoform-architecture expert semantics:

- Import is panel-driven and explicit:
  - curated JSON resource (`gentle.isoform_panel_resource.v1`)
  - imported via `ImportIsoformPanel { seq_id, panel_path, panel_id?, strict }`
- Rendering model is two-section and deterministic:
  - transcript/exon architecture lanes on genomic coordinates
  - protein/domain architecture lanes on amino-acid coordinates
- One stable row order is shared between transcript and protein sections.
- Domain/transactivation annotations come from the curated panel resource, not
  from GUI-local inference.
- Transcript mapping warnings are part of the shared payload, so GUI, shell,
  CLI, and SVG export report identical mapping diagnostics.

Export semantics:

- `RenderFeatureExpertSvg` is the canonical engine export path.
- `RenderIsoformArchitectureSvg` is the canonical panel-specific export path.
- GUI detail panel and shell/CLI scripting consume the same expert view
  contract before/while exporting.
- SVG output is therefore adapter-equivalent by construction.

### Alternative-splicing interpretation contract (implemented baseline)

Alternative-splicing interpretation now follows the same deterministic
engine-owned view-model pattern used by other feature expert views.

Shared splicing view model:

- `FeatureExpertTarget::SplicingFeature`: target selector.
- `SplicingExpertView`: typed payload carrying:
  - transcript lanes over one shared genomic axis
  - exon/intron geometry per transcript
  - splice-boundary markers (donor/acceptor)
  - event summaries (for example exon skip, alt 5', alt 3', mutually exclusive,
    intron retention)
  - optional junction-evidence arcs and support values
  - optional transcript-vs-exon presence matrix.

Rendering invariants:

- Biological geometry is coordinate-driven:
  - exon rectangles are sized strictly by genomic coordinates.
  - labels must never expand exon/intron footprints or hide neighboring
    exon-intron structures.
- One lane per transcript in splicing mode with stable lane ordering.
- Introns are rendered as connectors only; exon presence/absence carries the
  primary interpretation.

Interaction and export semantics:

- GUI splicing mode, SVG export, and scripting interfaces must consume the same
  `SplicingExpertView` contract.
- Boundary/event summaries must therefore be adapter-equivalent by design.
- Implemented operations mirror the expert-view pattern:
  - inspect splicing view payload (`inspect-feature-expert ... splicing ...`)
  - render splicing view SVG from the same payload
    (`render-feature-expert-svg ... splicing ...`).

Transcript coding identity is separate from shared exon/locus overlap. CDS
derivation and exon-skip planning use the selected transcript's explicit coding
ranges or a unique compatible annotation association, never the union of locus
CDS features. An exact transcript ID takes precedence; unlabeled RefSeq CDS
records may bind through the same gene and explicit transcript-variant token,
with strand and complete exon containment checked. A same-gene, exon-contained
CDS without a variant link is admitted only when unique. Conflicting identities,
overlapping coding alternatives or translation tables are not silently merged.
Explicitly transcript-bound, disjoint CDS fragments remain one coding model.

Exon-skip materialization resolves that coding model before deletion and
projects it onto retained exons in transcript order. Lost annotated coding ends
are partial-fragment warnings, not permission to choose a new ORF or borrow
another isoform's CDS. Retain phase/translation-table context and an explicit
empty coding-range marker when all coding bases are lost; unannotated transcripts
remain eligible for disclosed ORF inference. Generated phase-trimmed CDS ranges
use `codon_start=1`, with the input offset recorded as `source_codon_start`, so
re-derivation never trims the same phase twice. Synthetic partial translations
must not inherit the source protein accession as their own identity.

Derived cDNA bases and synthetic mRNA/exon/CDS locations are already in
transcript orientation. Their active `strand` is therefore local `+`;
`source_strand` records orientation relative to the immediate `source_seq_id`,
not necessarily an absolute genomic strand. It is provenance only, never a
request to reverse-complement the derived bases again. Genomic source features
retain their original locations and strand.

### Source-coherent locus transcript presentation

The optional `gentle.transcript_structure_presentation.v1` layer is separate
from `SplicingExpertView` and PCR mature-cDNA equivalence. Physical exon IDs bind
assembly/chromosome/strand/exact intervals; structure groups bind full ordered
exon chains and independently keyed CDS geometry/availability. Source records,
designations, releases and hashes never become a consensus or preferred TSS.
Clipping cannot determine equivalence; wire identities are rebuilt at ingestion.
Locus and detailed TSS SVGs use one shared projection. Payload omissions are
typed unassessed coverage, not per-transcript absence warnings. See
[source mappings and export contract](transcript_source_presentation.md).

Native DNA-map and Splicing Expert comparison lanes consume one engine-owned
local projection. Use the sequence anchor orientation exactly once, preserve
uncropped chain identities and require a live sequence/anchor binding for
navigation. The presentation assembly must exactly match the enclosing locus
assembly and the declared annotation build. The anchor's `genome_id` is a
catalog key, not an independent assembly identifier, and must not be compared
to that assembly label. Live navigation still requires the exact saved catalog
key, chromosome, interval, orientation and sequence binding. Independent
catalog-to-assembly authority is not yet retained in this report: identical
sequence bytes do not prove that a caller's assembly declaration is correct.
Do not infer that authority from substring matching or aliases. Comparison rows
never acquire project feature IDs and must not
enter support matrices, transcript derivation or primer-design scope. Only
complete-chain/strand matches may link a loaded transcript to comparison rows;
CDS equivalence is a separate question. Filters and row highlights are display
state, not scientific selection or materialization.

### RNA-seq evidence direction for cloning-candidate regions (planned)

Primary near-term scope is small genomic region interpretation for cloning
candidate workflows, not whole-transcriptome alignment inside GENtle.

Detailed implementation plan:
`docs/rna_seq_nanopore_cloning_regions_plan.md`.

Detailed follow-up plan for multi-gene origin classification and sparse
annotated seed indexing:
`docs/rna_read_origin_sparse_index_plan.md`.

Architecture constraints for this track:

- RNA evidence handling must remain engine-owned and deterministic; adapters
  only invoke/display shared contracts.
- GUI role split should remain explicit:
  - `Splicing Expert` is annotation-first and report-viewer-first.
  - transcript derivation and primer/qPCR ROI seeding stay in `Splicing Expert`
    because they are splicing-locus quick actions, not mapping-configuration
    controls.
  - exon-skipped isoform creation is explicitly two-phase:
    selection/planning produces an engine-owned plan record, and
    materialization consumes that stored plan to create genomic annotation and
    cDNA products without silently re-planning.
  - adapter-facing exon-skip return payloads (GenBank, cDNA FASTA, amino-acid
    text/FASTA) must be produced by the engine report, not invented by GUI,
    MCP, or ClawBio wrappers after the fact.
  - `RNA-read Mapping` is the dedicated workspace for
    `InterpretRnaReads`/`AlignRnaReadReport` run configuration, workflow
    staging, live progress, and export actions.
  - persisted RNA-read reports are the bridge between those two surfaces, so
    GUI inspection and mapping execution stay loosely coupled while sharing the
    same engine-owned report payloads.
- Initial RNA-seq path is Nanopore cDNA evidence ingestion with deterministic
  filtering and partial ROI mapping overlays.
- Read-orientation handling must stay explicit and deterministic:
  cDNA-oriented poly-T prefix reverse-complement normalization is configurable,
  and direct-RNA mode must remain available without implicit strand mixing.
- For `all-overlap / any-strand` scope, RNA-read interpretation should remain
  a single combined run, but assignment decisions must include
  strand-partitioned diagnostics and deterministic tie-breaks so cross-strand
  seed reuse is always auditable.
- Deferred mapping pass for this track should remain seed-hash based (exon-only
  then exon-exon junction then intronic fallback) instead of mandatory
  dynamic-programming alignment, so behavior stays deterministic and scalable on
  large long-read batches.
- Batch-oriented outputs must remain engine-owned: sample-sheet export contracts
  (TSV + machine-readable frequency columns) are shared across GUI/CLI/agents
  and derived from persisted RNA-read reports.
- SRA-backed read preparation must stay in a shared, headless acquisition layer:
  RNA expression and CUT&RUN consume prepared FASTA/FASTQ outputs plus
  `gentle.read_acquisition_report.v1` records rather than embedding separate
  downloader/conversion logic in each workflow.
- Per-read exon-path and exon/transition abundance TSV exports should remain
  first-class engine contracts (not GUI-only derivations) so downstream cohort
  analysis is adapter-equivalent.
- Fixed seed-hit thresholds are bootstrap defaults for phase-1 only; the
  architecture must support a transcriptome-scale signal-to-noise model that can
  derive dynamic acceptance thresholds from empirical background distributions.
- Suggestion-first curation applies: RNA-derived edit candidates are
  non-mutating until explicitly user-confirmed through shared engine edit
  operations.
- Cross-adapter parity (GUI/CLI/shared shell) is required for summary
  inspection/export surfaces.
- GUI inspection may be richer than CLI text output, but it must remain an
  introspection view over engine-owned explanation records: score inputs,
  thresholds, provenance, accepted/rejected reasons, and per-row diagnostics
  should come from persisted payloads or shared helper contracts, not from
  duplicate GUI-side biology logic.
- Long-running RNA-read interpretation should avoid exclusive engine-write
  lock residency during compute-heavy read parsing/filtering so adapters stay
  responsive while progress streams are active.
- SNR/background diagnostics must be persisted in engine-owned report payloads
  so GUI/CLI/shared shell/agent adapters can explain decisions consistently.
- RNA-read seed evidence should remain reusable outside interpretation-only
  views; primer-design workflows may consume persisted seed-support maps as
  deterministic guidance input (candidate-region ranking), but primer scoring
  contracts must remain engine-owned and adapter-equivalent.

Ownership/defer boundary:

- Transposon-specific interpretation and modeling decisions are intentionally
  deferred pending Anze Karlek's direction.
- Seed-capture workflow abstraction (biotech analogy for seed-hash filtering) is
  intentionally deferred for a follow-up track; when implemented, it should be
  a reusable engine operation usable in generic workflows, not only a splicing
  expert window action (tracked in
  `docs/rna_seq_nanopore_cloning_regions_plan.md`).

### Dotplot + promoter-flexibility contract (implemented baseline; follow-ups)

Goal:

- Add low-latency sequence-self and sequence-vs-sequence analysis in sequence
  windows without coupling biological logic to GUI rendering.
- Support promoter-oriented interpretation (repeat structure + local
  flexibility proxies) through engine-owned, exportable view models.

Design constraints:

- Dotplot must not block first paint of sequence windows.
- Dotplot/flexibility computation must be cancellable and progress-reported.
- GUI/CLI/JS/Lua/SVG must consume the same engine payloads.
- Feature geometry remains authoritative; analysis overlays are additive.

Status (2026-03-19):

- Implemented baseline:
  - engine operations `ComputeDotplot` and `ComputeFlexibilityTrack`
  - persisted analysis payloads in project metadata (`dotplot_analysis`)
  - shared-shell/CLI read/write command surfaces:
    - `dotplot compute|overlay-compute|list|show|render-svg`
    - `render-dotplot-svg`
    - `flex compute|list|show`
  - engine SVG export parity:
    - `RenderDotplotSvg { seq_id, dotplot_id, path, flex_track_id?, display_density_threshold?, display_intensity_gain?, overlay_x_axis_mode? }`
    - shared-shell/CLI command route: `render-dotplot-svg ...`
    - GUI `Export Dotplot SVG...` now uses the same engine operation (no
      GUI-only renderer path for persisted exports)
  - lineage projection parity:
    - SVG export operations are materialized as analysis nodes in the main
      lineage table/graph and linked to source sequences via operation edges
  - adapter convenience wrapper parity:
    - JS: `render_dotplot_svg(...)`
    - Lua: `render_dotplot_svg(...)`
    - Python: `render_dotplot_svg(...)`

Engine objects and operations:

- Dotplot payload schema:
  - `gentle.dotplot_view.v2`
  - typed fields:
    - `seq_id`
    - `reference_seq_id?` (self mode keeps this `null`)
    - `span_start_0based`, `span_end_0based`
    - `reference_span_start_0based`, `reference_span_end_0based`
    - `mode` (`self_forward`, `self_reverse_complement`, `pair_forward`,
      `pair_reverse_complement`)
    - `word_size`, `step_bp`, `max_mismatches`
    - sparse/packed match points in deterministic order
    - per-query-bin boxplot summary over reference-hit coordinates:
      - `boxplot_bin_count`
      - `boxplot_bins[]` with `min/q1/median/q3/max` and `hit_count`
    - optional aggregated density tiles (multiresolution)
- Flexibility payload schema:
  - `gentle.flexibility_track.v1`
  - typed fields:
    - `seq_id`, span
    - bin size
    - one or more score series (for example bendability, A/T-run burden,
      duplex-destabilization proxy)
    - normalization metadata and min/max ranges
- Operations:
  - implemented:
    - `ComputeDotplot { seq_id, reference_seq_id?, span_start_0based?, span_end_0based?, reference_span_start_0based?, reference_span_end_0based?, mode, word_size, step_bp, max_mismatches, tile_bp?, store_as? }`
    - `ComputeFlexibilityTrack { seq_id, span_start_0based?, span_end_0based?, model, bin_bp, smoothing_bp?, store_as? }`
    - `RenderDotplotSvg { seq_id, dotplot_id, path, flex_track_id?, display_density_threshold?, display_intensity_gain? }`
  - optional later:
    - explicit inspect operations (`InspectDotplot`, `InspectFlexibilityTrack`)
      if adapter-neutral retrieval routes need to be operation-based instead of
      shell read commands.

Low-latency strategy (engine-first):

- Use indexed seeds (k-mer/minimizer style) for candidate match discovery, not
  O(n^2) brute-force raster loops.
- Implemented baseline optimization:
  - when `ComputeDotplot.max_mismatches == 0`, engine uses indexed exact-seed
    matching over sampled windows instead of brute-force pairwise comparisons.
- Build multiresolution tiles so initial view is coarse+fast; refine only for
  visible region/zoom level.
- Cache results in project metadata keyed by `(seq_id, span, params_hash)`.
- Reuse cache across GUI redraws and SVG export; no adapter-side recomputation.
- Route long runs through background jobs with cooperative cancellation and
  deterministic progress phases (`index`, `seed-match`, `tile-aggregate`,
  `finalize`).

GUI contract (implemented baseline + follow-ups):

- Implemented:
  - sequence-window `Dotplot map` compact launcher (separate from map background)
  - dedicated standalone `Dotplot` workspace window (full controls + rendering)
  - bounded-span compute controls (compact launcher + workspace)
  - pair-mode helper to fit `ref_start/ref_end` to loaded hit envelope (+padding)
  - linked hover/locked crosshair behavior
  - pair-mode rendering with separate query/reference axis spans
  - query-axis selection sync in pair mode
  - sparse pairwise diagnostics (orientation hinting, strict-parameter warning,
    reference-edge warning)
- Follow-ups:
  - optional overlay mode with low alpha while keeping dedicated panel mode as
    primary for readability
  - compact parameter presets:
  - `fast-preview` (large word, coarse step)
  - `balanced`
  - `sensitive` (small word, fine step)
  - promoter-flexibility toggles as separate tracks shown beneath/alongside
    dotplot (not fused into dotplot colors by default).

Determinism and parity rules:

- Same parameter set must yield byte-stable JSON payloads (ordering and
  rounding rules fixed in engine).
- SVG export consumes only stored/returned engine payloads.
- CLI/JS/Lua interfaces call the same operations and can render/export the same
  artifacts without GUI-only logic.

Testing contract:

- Deterministic fixture tests with known direct repeats, inverted repeats, and
  low-complexity promoter motifs.
- Parameter-sensitivity tests (`word_size`, `max_mismatches`, `step_bp`) with
  stable expected deltas.
- Snapshot tests for `RenderDotplotSvg`.
- Regression tests for cache-key correctness and cancellation behavior.

### Amino-acid translation row contract (deferred)

The sequence-panel amino-acid row path is intentionally deferred and must remain
non-operative until translation semantics are engine-defined.

Deferred-scope rules:

- Frontend renderers must not infer amino-acid rows from raw DNA/exon context.
- Translation-table resolution must be explicit and deterministic (for example
  codon table identifiers, including contexts where table choice differs by
  species/organelle).
- Deterministic amino-acid output must be transcript/CDS-context aware (frame
  and phase semantics are required); exon-only translation requests are
  therefore not implicitly rendered.
- Until the contract is implemented in engine/view-model form, dormant AA-row
  renderer paths must no-op safely (never panic).

## 9. Decision log (concise)

- Adopt single shared engine for all frontends: accepted
- Use JSON operation/workflow protocol for automation: accepted
- Add capabilities endpoint for integration negotiation: accepted
- Keep rendering separate from core operations: accepted
- Promote pool export to engine operation (`ExportPool`): accepted
- Promote sequence/map SVG and lineage SVG export to engine operations
  (`RenderSequenceSvg`, `RenderLineageSvg`): accepted and implemented
- Promote DNA ladder catalog export to engine operation (`ExportDnaLadders`)
  and expose ladder inspection/export across CLI/JS/Lua/shared shell:
  accepted and implemented
- Add opt-in screenshot artifact bridge (`--allow-screenshots`) for
  documentation/progress image generation with active-window-only capture:
  accepted and implemented historically (adapter-level command path; macOS
  backend), then temporarily disabled in this branch due endpoint-security
  warnings until explicit exception/approval is in place
- Postpone auto-updated documentation with graphics:
  accepted and postponed (manual documentation updates remain in effect)
- Add protocol-grade process export as a strategic requirement:
  accepted and planned (engine-level contract pending)
- Promote container semantics to first-class engine state: accepted and
  implemented (`ProjectState.container_state`)
- Add container-first operations: accepted and implemented
  (`DigestContainer`, `MergeContainersById`, `LigationContainer`,
  `FilterContainerByMolecularWeight`)
- Add normalized engine state summary and expose via CLI/JS/Lua:
  accepted and implemented
- Add thin Python adapter wrapper over deterministic CLI contracts
  (`integrations/python/gentle_py`):
  accepted and implemented
- Make embedded JS/Lua adapters compile-time optional while keeping Python as a
  separate CLI wrapper:
  accepted and implemented
- Add TFBS safety cap semantics (`default=500`, `0=unlimited`):
  accepted and implemented
- Add shared TFBS display filtering criteria and enforce parity in SVG export:
  accepted and implemented
- Add shared VCF display filtering criteria (class/FILTER/QUAL/INFO) and enforce
  parity in SVG export: accepted and implemented
- Add dedicated GUI BLAST viewport with background execution/progress and
  project-sequence/pool query modes: accepted and implemented
- Add BigWig genome-signal import operation (`ImportGenomeBigWigTrack`) with
  `bigWigToBedGraph` conversion and shared shell/adapter exposure:
  accepted and implemented
- Defer sequence-panel amino-acid row rendering until transcript/CDS-aware
  translation contracts (explicit table + phase/frame context) are engine-owned:
  accepted and deferred
- Add cancellable background genome-track import in GUI using shared engine
  progress callbacks: accepted and implemented
- Add shared shell `set-param` and JS/Lua helpers (`set_parameter`,
  `set_vcf_display_filter`) for display-parameter parity: accepted and
  implemented
- Add genome-anchor extension operation (`ExtendGenomeAnchor`) and expose it via
  shared shell/CLI/JS/Lua adapters: accepted and implemented
- Add candidate feature-distance geometry controls (`feature_geometry_mode`,
  `feature_boundary_mode`) across engine and shell/CLI: accepted and
  implemented
- Add candidate feature strand-relation control (`feature_strand_relation`) in
  engine operation schema and shell/CLI/GUI adapters: accepted and implemented
- Add tracked genome-signal subscriptions with auto-sync for newly anchored
  sequences via engine-managed subscription metadata:
  accepted and implemented
- Add agent-assistant bridge with catalog-driven transports, per-reply
  execution intents, shared-shell execution, and standalone GUI viewport:
  accepted and implemented
- Keep explicit compatibility target for OpenAI-compatible hosted providers
  (including [clawbio.ai](https://clawbio.ai/)) via `native_openai_compat`:
  accepted and implemented
- Add ClawBio/OpenClaw skill scaffold that wraps deterministic `gentle_cli`
  routes and emits reproducibility bundles:
  accepted and implemented (`integrations/clawbio/skills/gentle-cloning`)
- Add curated isoform-panel import + TP53-style transcript/protein expert view
  + deterministic SVG export route (`ImportIsoformPanel`,
  `RenderIsoformArchitectureSvg`): accepted and implemented
- Add async long-running command execution contract for agent-suggested BLAST
  and primer-pair multi-BLAST workflows: accepted and planned
- Add shared GUI intent command plane (`ui intents`, `ui open|focus|close`, prepared
  query helpers) and wire it into GUI-host dialog openers with deterministic
  prepared-reference selection: accepted and implemented (baseline)
- Add MCP server adapter that exposes shared deterministic command/operation
  surfaces to external AI tools without duplicating biology logic:
  accepted and implemented as a parity-expanded baseline
  (`capabilities`, `state_summary`, `op`, `workflow`, `help`,
  `ui_intents`, `ui_intent`, `ui_prepared_genomes`, `ui_latest_prepared`)
  with explicit confirmation semantics for mutating tools and routed shared
  parser/executor paths for UI-intent tools
- Replace runtime process-environment mutation for tool-path overrides with a
  process-local override registry (`tool_overrides`) to keep Rust 2024-safe
  behavior without unsafe env writes: accepted and implemented
- Prevent idle redraw churn by deduplicating window-title viewport commands in
  GUI update loop: accepted and implemented
- Defer for now: `import-pool` engine operation until first-class container
  semantics settle for stable import behavior across adapters.
- Add guideRNA-design base layer:
  accepted and partially implemented as first-class engine operations
  (`UpsertGuideSet`, `DeleteGuideSet`, `FilterGuidesPractical`,
  `GenerateGuideOligos`, `ExportGuideOligos`, `ExportGuideProtocolText`) with
  shared-shell/CLI exposure via `guides ...`; remaining phase covers off-target
  ranking and macro-template packaging (`docs/rna_guides_spec.md`).
- Add design-constraint filtering operation (`FilterByDesignConstraints`;
  GC bounds, homopolymer cap, U6 `TTTT` avoidance, forbidden motifs): accepted
  and implemented.
- Add feature expert-view model + SVG export contract (TFBS + restriction
  sites) and expose through GUI/shell/CLI/JS/Lua:
  accepted and implemented.
- Add first-class alternative-splicing interpretation view model (transcript
  lanes, splice boundaries, event summaries, junction overlays) with strict
  GUI/SVG parity and no label-driven geometry distortion:
  accepted and implemented baseline (follow-up hardening remains: dense-fixture
  regressions + dedicated primary map-mode integration).
- Add candidate-set scoring/filter/set-algebra workflow (derived expressions,
  value+quantile filters, and explicit set union/intersection/subtraction):
  accepted and implemented as first-class engine operations, exposed through
  first-class CLI (`gentle_cli candidates ...`), shared shell (`candidates`),
  and dedicated GUI Engine Ops candidate forms.
- Add first-class primer-pair design/report baseline (`DesignPrimerPairs`) with
  shared-shell report inspection/export (`primers design|list-reports|show-report|export-report`)
  and metadata persistence (`gentle.primer_design_report.v1`):
  accepted and implemented baseline, including shared Thermo Fisher-style
  modified Allawi/SantaLucia nearest-neighbor Tₘ scoring with fixed effective
  salt/concentration assumptions (follow-up planned for richer
  ion-/structure-aware thermodynamic scoring and off-target evaluation tiers).
- Add Primer3 wrapper backend integration for `DesignPrimerPairs` with
  deterministic request/response normalization, provenance capture, and
  adapter-equivalent behavior across GUI/CLI/JS/Lua/agent/MCP:
  accepted and planned.
- Add optional per-window-type visual identity backdrops with persisted app
  settings and subtle tint/watermark rendering:
  accepted and in progress (experimental GUI implementation).
- Unify configuration editing contract with explicit staged-change signaling and
  always-visible commit footer controls (`Cancel`/`Apply`) for configuration
  viewports: accepted and implemented.
- Adopt contract-first source documentation policy to support
  human/Codex maintainability without high-noise churn:
  accepted and in progress.
  - Add concise rustdoc comments (`//!`, `///`) on core modules/types/functions
    that define contracts, invariants, and non-obvious semantics.
  - Prefer "why/invariant/edge-case" documentation over line-by-line narration.
  - Keep documentation updates in focused low-noise passes so delivery and
    rebases stay stable.
### Molecular view navigation is identity-based and read-only

For saved restriction-cloning handoffs, the project lineage, molecular
operation/product graph and mechanism cartoon may project the same record.
Their bidirectional links use one validated
`gentle.molecular_navigation_map.v1` record scoped by handoff and graph.
Workflow nodes, project records, cartoon events, molecules, features, strands
and optional feature ranges carry stable identifiers. Labels, colours,
sequence equality, screen coordinates and the most recently rendered preview
are never navigation keys. Selection remains GUI-only and navigating never
executes an operation, creates material, changes Undo/Redo or dirties a
project. Missing, stale and legacy links remain visibly unavailable.
