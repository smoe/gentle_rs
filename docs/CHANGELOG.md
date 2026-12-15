# GENtle Changelog

## 2026-12-15 - Keep Synonymous Restriction Previews Current

- The sequence-window preview discards old reports when controls change or a
  new search starts. Show reached search limits even when candidates were
  found. The motif-only engine operation and its search bounds are unchanged.
- Start the preview with blank sequence-specific fields. Explain invalid
  inputs, distinguish the original and modified motif positions, and show
  coordinate conventions, original amino acids and report caveats directly.

## 2026-12-15 - Annotate Plasmid Comparison Introspection

- Share the external-write fact and confirmation requirement between
  `render-plasmid-comparison` and `RenderPlasmidComparisonFigures`.
  The engine still validates the request and its destination before export.

## 2026-12-15 - Inspect DNA Nanostructure Designs Without Inventing Lost Data

- Inspect bounded scadnano `.sc` and cadnano-v2 JSON through one read-only
  engine operation shared by CLI, GUI shell, JavaScript, Lua and MCP.
- Preserve topology, indels, coordinates, source-byte and semantic identities;
  report cadnano-v2 name/sequence loss and unsupported constructs explicitly.
- Add a provenance-bound two-helix fixture and cross-platform byte checks. The
  report is design evidence, not a claim that the structure folds or is stable.

## 2026-12-14 - Correct Tutorial Scientific Contracts

- Preserve CDS nucleotide phase when a UniProt feature begins or ends in a
  codon split across exons, including reverse-strand projections. Verify the
  reconstructed feature DNA end to end rather than inferring it from rounded
  amino-acid spans.
- Make the digest/ligation tutorial consume the retained digest fragments,
  pin the PCR selection to the documented 0-based half-open interval, and
  distinguish a content digest from independent human approval.
- Correct current Genome-menu routes and restore the active native viewport
  after the GUI acceptance harness saves a dirty project before a scientific
  action.

## 2026-12-14 - Migrate SVG Rasterization To resvg 0.51

- Use explicit font resolvers for PNG exports, raster-backed PDF, and native
  SVG previews. Audit the font data retained by each parsed SVG, including
  nested images and filter content. The separate vector PDF backend is unchanged.
- Bound the direct `resvg` dependency to the supported 0.51 series rather than
  admitting breaking versions automatically.

## 2026-12-12 - Restore Headless Plasmid Comparison PNG Export

- Share presentation-card cropping between desktop and headless builds.
  Verify that the PNG export publishes two decodable cards, a comparison
  slide and a receipt matching the published sizes and checksums.

## 2026-12-11 - Expose Same-Scale Plasmid Comparisons To Automation

- Add one shared typed operation and direct CLI/MCP route for two or three
  plasmid presentation maps with export-only labels and colors.
- Atomically publish same-scale cards, a 16:9 slide, and a checksum receipt as
  SVG or PNG without changing project annotations or display settings.

## 2026-12-11 - Profile Native Genomic Codons

- Project complete, declared transcript ORFs through native exon chains and
  compare verified protein alignment columns using exact reference codon
  counts. Return transcript inventory, shared-footprint summaries and
  optional SVGs through the read-only shared operation.

## 2026-12-11 - Trace Predicted Digest Bands To Recorded Assembly Origins

- Show which recorded Gibson source fragments contribute to each predicted
  band member's retained duplex core in the GUI, read-only report and SVG.
  Keep merged members distinct; label junctions without inventing a source.
  Withhold missing or stale attribution. Gel sizes and the digest review
  lock are unchanged, and the preview does not validate an experimental gel.

## 2026-12-11 - Check A Saved Primer Pair On A Chosen Product

- Open the existing exact product check from a selected primer-report row.
  Carry the original oligos and report rank into a read-only dialog, require
  a separate target choice, and hide results when that choice changes. No
  new primer design, specificity search, or project write is performed.

## 2026-12-10 - Inspect Fragments From Predicted Digest Bands

- Click a predicted sample band or pick it from a list to see its exact
  fragment members, including merged bands. Inspect each product map without
  keeping it; adoption still requires checking explicit fragment rows.

## 2026-12-10 - Compare Selected Spans On Two DNA Maps

- Compare loaded DNA spans with independent ranges and directions, including
  circular wraps, in the map window or through a shared read-only operation.
  Show selected locations, stored coordinates, alignment coverage and gaps
  without changing the sequences or implying assembly provenance.

## 2026-12-10 - Omit Unassessed Codon Rarity

- Remove the always-false rarity flag from synonymous restriction candidate
  reports. No codon-usage evidence or search-ranking behavior is implied.

## 2026-12-10 - Accept A Saved GenScript Codon Frequency Table

- Accept a user-saved HTML table as an optional input for read-only codon
  usage. Use digest-bound integer counts and validate the printed host and
  code. Traditional JSON profiles are unchanged; no network fetch is added.

## 2026-12-10 - Show Restriction Sites On Plasmid Presentation Maps

- Add optional restriction ticks with presentation-sized labels or a legend
  to SVG and PNG exports. Use the existing enzyme filters or name enzymes
  explicitly, with positions from the same cut geometry as the virtual digest.
- Keep selected annotations, transparency, and the central name and length.
  CLI and MCP can now publish PNG as well as SVG without editing the project.

## 2026-12-10 - Correct Predicted Restriction Gel Sizes

- Size predicted bands from the reference-strand cut boundaries, including
  circular wraps, while preserving the separately stored duplex cores and
  overhangs. The pUC19c HinfI digest now accounts for all 2,686 bases.
- Separate the strand lines from the bases in restriction-site inspection and
  SVG export. Label inter-base cut positions and the visible overhang bases.

## 2026-12-10 - Set Plasmid Figure Style In Automation

- Choose label size, canvas transparency and the position-1 marker when
  exporting a single-page plasmid SVG through CLI or MCP. Older requests
  retain the same defaults and do not write display settings to the project.

## 2026-12-10 - Export One Plasmid Presentation Figure

- Export a single-page SVG through the shared CLI and MCP operation from
  selected circular DNA annotations. Reuse the GUI presentation renderer,
  preserve origin-crossing regions, and refuse existing destinations without
  rewriting the project.

## 2026-12-09 - Check An Existing Primer Pair On A Cloning Product

- Inspect both oligos' exact binding sites and expected amplicon sizes from
  a Gibson or ligation product map or through the shared read-only operation.
  Multiple pairings and circular origin wraps stay visible. This checks only
  the chosen product, writes no project data, and makes no global specificity claim.

## 2026-12-09 - Trace And Keep Selected Digest Fragments

- Display actual template spans and end cuts for each predicted fragment,
  including circular origin wraps and separate overhangs. Keep only the
  reviewed rows in one undoable operation after revalidating the preview.

## 2026-12-09 - Restore Native Operation History On macOS

- Paint Operation History in its own native viewport, without depending on
  a main-window repaint. Undo and Redo still use the standard project actions.
- Verified on macOS 27.2.1 (26B131) with local desktop build `1796847367020`
  from the repaired working tree based on `b411b28d`: importing the synthetic
  `HistoryToy.fa` showed one journal entry when the window opened. Undo and
  Redo in that window changed the counts from 1/0 to 0/1 and back; the native
  close button left the restored entry intact. The focused Rust regression
  `macos_history_child_paints_journal_and_handles_native_close` passed 1/1.

## 2026-12-09 - Compare A Recorded Gibson Fragment With Its Product

- Inspect the unchanged source span and its product section directly from the
  DNA map. Keep the recorded orientation and coordinates, and refuse missing
  or changed inputs without writing project state.

## 2026-12-09 - Render A Predicted Digest Fragment Map

- Inspect fragment lengths even when fragments share a predicted gel band.
  Copy one fragment's linear or circular SVG map from the DNA window or
  request it through the shared read-only operation.

## 2026-12-09 - Show Which Catalog Annotations Were Added

- After committing an annotation batch, show its added rows separately from
  existing matches that were left unchanged. This works for cache snapshots
  and local GenBank/EMBL references.

## 2026-12-09 - Copy A Predicted Digest Gel As SVG

- Copy a current read-only digest preview directly from the DNA window,
  without adding fragments. Name the predicted sample lane with the resolved
  enzymes in both the preview and shared SVG.

## 2026-12-09 - Use Protein Sequences In The Bench Calculator

- Estimate the molar mass of one unmodified amino-acid chain using GENtle's
  existing residue mass model. Use the estimate for mass-to-amount,
  amount-to-mass and mass-from-molarity conversions in the GUI and shared op.

## 2026-12-09 - Correct GUI Parity For Raw Engine Operations

- List the bench calculator, digest preview and annotation operations as
  shell-reachable without changing their existing desktop controls.

## 2026-12-09 - Prevent A Crash When Adopting Catalog Annotations

- Give the background annotation apply worker an explicit stack for engine
  dispatch. The reviewed batch still commits in one undoable step.

## 2026-12-09 - Fit The Circular Map And Keep Restriction Labels Readable

- Use the full map pane at fit zoom with or without split. Keep restriction
  labels separate and within the map pane, retaining cut marks when names do
  not fit. Avoid overlapping restriction labels in the circular sequence text.
- Draw the circular GC track as adjoining arcs, preserving the existing bins
  and colors even when one bin spans the whole circle.

## 2026-12-09 - Show Theoretical Fragment Concentration In The Digest Preview

- Accept optional template amount and final digest volume in the DNA
  window's gel preview. Display the shared read-only calculation per
  predicted fragment and discard the displayed preview when inputs change.

## 2026-12-09 - Open The Bench Calculator From The DNA Toolbar

- Add a toolbar entry that opens the existing independent calculator without
  copying the selected bases. Route the Services menu and command palette
  through the same option-free `ui open bench-calculator` intent.

## 2026-12-09 - Preview Class And Color Before Catalog Adoption

- Show the map swatch and source-reported regulatory class of proposed
  annotations. Copy an agreed class with the feature; surface incompatible
  source classes rather than choosing one. Keep existing features intact.
- Bind vendor batches carrying class information to the exact review as
  well as the snapshot and target state.

## 2026-12-09 - Estimate Oligo Concentration From A260

- Add a sequence-based extinction estimate for a single unmodified DNA or
  RNA oligo. Report the estimated coefficient and table provenance separately
  from the bulk and known-coefficient models.

## 2026-12-09 - Check A Dilution From Known Volumes

- Given stock molarity and the stock and diluent volumes, report final
  volume and molarity. Keep the existing target-based dilution planner.
  Both directions use explicit units and the shared read-only calculator.

## 2026-12-09 - Estimate Molar Mass From DNA Or RNA Composition

- Use pasted sequence with explicit molecule type and end chemistry for
  read-only mass/amount conversions and mass from molarity. Report the
  estimated covalent molar mass without storing the pasted sequence.
- Accept the equivalent base counts in the shared calculator operation.
  Keep the existing supplied-mass path for modifications and other models.

## 2026-12-09 - Split Map And Sequence Text

- Dock map and sequence text side by side when there is room, with a stacked
  fallback in narrow windows. Keep navigation independent while sharing the
  selected bases, and allow the text to stop following map selections.
- Add window-local circular map zoom without changing coordinates or exports.
- Outline the visible map features that contain a clicked text base, without
  selecting a feature record or moving the map.

## 2026-12-09 - Adopt Reviewed Catalog Annotations In One Batch

- Review proposed additions separately from existing exact matches. Adopt
  selected rows in one undoable change after rechecking the source snapshot
  and target. The DNA window and shared operation use the same batch path.
- Accept local GenBank and EMBL references. Require a record selection for
  multi-record input and bind any adoption to the reviewed record and bytes.

## 2026-12-08 - Preview A Restriction Digest On A Virtual Gel

- Preview the predicted digest bands next to the DNA window's Digest button,
  even for a single linearized product. Reuses the existing digest and gel
  paths without creating project fragments or changing export behavior.
- Expose the same preview through `op` with normalized gel conditions,
  fragment and band rows, optional theoretical molarity and an optional
  in-memory SVG.

## 2026-12-08 - Add A Unit-Aware Bench Calculator

- Convert mass and amount with a supplied molar mass, compute mass from
  molarity and volume, or calculate stock and diluent volumes. The GUI and
  shared operation use the same read-only arithmetic and explicit units.
- Estimate nucleic-acid concentration from A260 with explicit optical-path
  basis and dilution, using published bulk factors or a supplied molar
  extinction coefficient. This does not infer sample purity.

## 2026-12-08 - Look Up Selected Genes In qPrimerDB

- Add an explicit one-gene qPrimerDB lookup to the primer library, keyed by
  organism/assembly and NCBI Gene ID. Filter results to exact RefSeq versions
  locally and preserve provider provenance. No mirroring, sequence upload
  or literature search.
- Collapse exact repeated provider rows without changing the exact assembly,
  RefSeq or primer-role checks. Reject conflicting duplicates and identify the
  failed identity check and response row. The original live response was not
  retained, so its specific rejection reason is still unconfirmed.

## 2026-12-08 - Reuse Local Primer Libraries And Source Records

- Save and reopen portable primer libraries. Review CSV/TSV, saved PrimerBank
  results and external primer pairs against selected loaded sequences without
  a network call. Keep pair roles, source claims and missing literature
  citations visible and separate from computed exact oligo placements.

## 2026-12-08 - Import Provenance-Bound Guide Off-Target Reports

- Import externally produced reports through the shared guide operation
  contract without starting CRISPRitz or another search process. Verify the
  source checksum and guide-set digest; check required producer fields and hit
  consistency before persisting the report. Manifest and tool provenance are
  producer claims, not independently verified. Malformed, stale or oversized
  input fails closed without changing project state.
- List, show and project facts distinguish an unchanged guide-set binding
  from historical evidence after replacement. Offline regression fixtures
  cover this distinction and the provenance receipt without a Unix-only helper.
- Preserve CRISPRitz `Position` and `Cluster Position` values without silently
  converting coordinates. Reports explicitly remain computational evidence,
  not specificity confirmation, clinical guidance or an ordering decision.

## 2026-12-08 - Rotate Circular DNA Maps

- Turn and reset circular DNA maps without changing sequence coordinates,
  project data or exports. Features, restriction labels, Gibson fragment
  origins and selections follow the view, including cut-to-cut selection.

## 2026-12-08 - Show Gibson Fragment Origins On The Product Map

- Record Gibson product spans during assembly and show them on the linear or
  circular product map, with source coordinates, orientation and assembly
  identity. Mark changed or missing evidence and engineered overlaps without
  reconstructing older products or implying experimental verification.

## 2026-12-08 - Select Sequence Records Before Importing

- Preview nucleotide FASTA and multi-record GenBank/EMBL alongside SnapGene DNA.
  Inspect records independently of the checked import selection. The shared
  preview and import operations bind selection to the exact file bytes and
  add only the chosen records as one undoable step.
- Verified [loaded project search on native macOS](glen_next_verification_handoff.md#loaded-project-search-native-macos-acceptance)
  at `2dad729d`, including all four hit types and an unchanged project.

## 2026-12-08 - Search Records In The Loaded Project

- Search sequences, annotations, primers and saved reports from the Edit menu
  or the shared `SearchProject` operation. Typed, source-labelled results lead
  back to the exact annotation or saved record without persisting view changes,
  editing the project or scanning directories.

## 2026-12-08 - Prevent A Stack Overflow In Desktop Primer Preview

- Give the detached primer-preview worker an explicit 16 MiB stack so native
  launches do not depend on Cargo's test-thread environment. A worker
  regression checks that successful dispatch leaves the live project and
  journal untouched. See the [native acceptance receipt](glen_next_verification_handoff.md#primer-library-preview-native-macos-acceptance).

## 2026-12-07 - Preview Existing Primer Tables Without Editing Projects

- Preview CSV/TSV oligos against explicitly selected loaded sequences in
  Sequence Tools or through the shared `PreviewPrimerLibrary` operation.
  Report exact unique, ambiguous or unmatched placements per primer and target,
  including circular origin spans, input digests and stable oligo identity.
  No annotations, inventory events, design or stock claims are produced.

## 2026-12-07 - Mark Binary SnapGene Exports As Double-Stranded

- Set the double-stranded DNA flag independently of topology. SnapGene 9
  otherwise opens the binary export as single-stranded even though GENtle's
  own round-trip retains the sequence and annotations.
- Cover the strand flag for both topologies and through shared `SaveFile`.
  The import path and both GenBank variants are unchanged.

## 2026-12-07 - Fix SnapGene GenBank Parity Fixture

- Use an EMBL-valid synthetic record ID so the test reaches the opt-in
  SnapGene export after capturing ordinary GenBank and EMBL baselines.
  Record the cached macOS test-binary results in the Glen handoff.
  No production format behavior changed.

## 2026-12-05 - Restore egui 0.38 Desktop Compilation

- Align the active vendored CommonMark viewer/backend manifests with the owner's
  egui/egui_extras/eframe 0.38 update, retaining upstream `.orig` metadata.
  Resolve the root lockfile without downgrading the owner's other updates;
  the desktop graph now has one egui/egui_extras family instead of 0.37 and 0.38.
- Use public ColorImage `resolution()`/`pixels()` accessors for PNG encoding
  and attachment dimensions.
  Capture consent, transport approval and image contents are unchanged.
- On macOS at `0407f850ab45133f2e690cbac57093234090dab1` plus working-tree
  changes, `cargo check -q --locked`, the 12 offline compatibility guards and
  scoped whitespace checks pass. Existing synthetic capture-to-PNG and Markdown
  pane-rendering regressions each pass (1/1). The test linker retains its large
  compact-unwind-table warning. Native Windows/Linux and real GUI capture are
  unrun. Renderer feature work is excluded from this change.
- Verify the isolated commit scope on 2026-12-07: HEAD plus only the egui
  manifests, required lock changes, public image accessors and these notes passes
  `cargo check -q --locked --offline` and all 12 compatibility guards. Renderer
  files, lopdf and unrelated dependency updates are excluded from the commit.

## 2026-12-05 - Track Report-Bound Primer Inventory

- Inspect saved PCR and qPCR roles, then track separate project records for
  reviewed designs without conflating equal sequences or assuming stock.
- Record each material-status step with a local evidence reference. Keep
  order drafts separate, reject stale writes and preserve ordinary Undo/Redo.

## 2026-12-05 - Select Between Restriction-Enzyme Labels

- Drag between visible labels to select the reference-strand cut interval and
  read its length in bp. On rings, follow the desired arc across position 1
  when needed. No sequence edit or PCR painting occurs.

## 2026-12-05 - Suggest Annotations From Vendor Catalog Snapshots

- Scan an explicitly selected staged snapshot for exact, unique feature
  matches. Keep ambiguous and already annotated sites separate from proposals.
- Expose the same read-only review through the shared `op` operation; approve
  the local file read without enabling any vendor fetch or annotation write.
- Preserve source and snapshot digests when the user explicitly adds one
  annotation through the existing undoable feature-curation operation.
  No vendor contact, automatic import or change on preview.

## 2026-12-05 - Review Cloning Of Two Stored Fragments

- Add a Sequence Tools workspace that shows end classes, both fragment orders
  and circular-product deduplication before creating any project output.
- Share pair planning with `Ligation`, revalidate the reviewed inputs before
  a single apply, and test incompatible ends and stale same-length inputs.
- Preview and apply one existing-termini Gibson plan with the shared engine.
  Reuse the In-Fusion overlap preflight without running its template.

## 2026-12-04 - Export Binary SnapGene DNA Snapshots

- Add `SnapGeneDna` on shared `SaveFile` and the DNA viewer's **Export for
  SnapGene** menu. Keep the two SnapGene formats explicit and no-clobber;
  standard GenBank and EMBL paths are unchanged.
- Write the reader's typed packet model in a deterministic order, including
  notes, features, primers and opaque payloads where present. Project GENtle
  records without inventing primer objects or changing feature locations.
- Add synthetic packet and export regressions; native Viewer acceptance is open.

## 2026-12-04 - Export GenBank For SnapGene

- Add an opt-in `GenBankSnapGene` format on shared `SaveFile` and a separate
  DNA-viewer action. Preserve standard GenBank and EMBL output; add documented
  SnapGene header markers and simple feature colors to the export copy only.
- Cover shared-shell export, compound and reverse geometry, original notes,
  and refusal to overwrite or write `.dna`. Native Viewer acceptance remains
  separate from the automated regressions.

## 2026-12-04 - Preserve Ranking Time In Routine Decision Traces

- Record the ranking/time-limit proxy, the elapsed estimate's basis and
  failed-limit reasons in the existing v1 trace and exported run bundle.
  Old traces retain unknowns; planning scores, limits and order are unchanged.
- Add a headless regression from `routines list` through save/reopen to the
  exported JSON, plus legacy-load and normalization tests.

## 2026-12-04 - Distinguish Codon Assessment Scope And Missing Evidence

- Replace the combined C1 scope reason with separate compartment and code
  reasons. An excluded compartment is reported even without a resolved host,
  without claiming that a genetic code was found. Primary assessments still
  preserve missing taxonomy, code and profile reasons. The read-only report
  shape, exact counts, legacy designer and deferred C2 scope are unchanged.
- Verified at `5f2eab31` plus this change on macOS arm64: 8 codon-usage and
  17 taxonomy tests (overlapping filters), the locked offline default
  `cargo check -q`, and 24 documentation checks passed. No full suite, native
  Windows/Linux, manual GUI or live network run.

## 2026-12-04 - Preserve Distinct SnapGene Primer Sites

- Import each visible primer site once per primer, position and strand, preferring
  the regular description. This fixes duplicate annotations in maps, lists and
  exports without changing the source file.
- Add an offline [vendor plasmid cache](vendor_plasmid_cache.md) for selected
  SnapGene and other vendor originals. Staging is separate from project import.

## 2026-12-04 - Assess Codon Usage Without Recoding

- Implement C1 of the [assessment plan](codon_optimization_plan.md) through
  shared `codon-optimization assess` / `AssessCodonUsage`. Bind an explicit
  synthetic CDS and primary code 1/11 to local taxonomy and usage evidence.
  Return internal codon occurrences and exact count/maximum ratios with
  reference family totals and declared derivation. Distinguish zero observations
  from unavailable reference evidence. No score, CAI, recoding, file export or
  project mutation; preparation, legacy sequence design and their wire contracts
  are unchanged. Reconcile Qwen 3.6 and Claude's reviews in the plan; C2 onward
  remains deferred.
- Verified on macOS arm64 with rustc 1.101.0-beta.4, at `2b423583` plus the C1
  working changes. Locked offline headless filters passed: 7 codon-usage, 17
  taxonomy, 47 sequence-design and 102 introspection tests (filters overlap).
  Direct binary filters required Cargo's existing configured test-thread stack.
  CLI/MCP process reports agree for inline and loaded inputs, retaining exact
  large counts and leaving existing saved project bytes unchanged. The parity
  matrix and all 30 generated tutorial checks passed (two existing stale-review
  warnings), as did 105 checkout/documentation tests and locked default-feature
  `cargo check -q --lib --tests`. No dependency or lockfile change. No full-suite,
  manual GUI, scripting VM, native Windows/Linux or real-profile run.

## 2026-12-04 - Add Source-Bound NCBI Taxonomy And Codon Input Preparation

- Add shared `taxonomy fetch`, `taxonomy resolve` and `codon-optimization
  prepare` operations, discoverable through CLI, GUI Shell, MCP generic `op`
  and script/Python operation wrappers. Explicit fetch requests one bounded
  NCBI TaxId; local NCBI Datasets JSON/JSONL snapshots remain fully offline.
  Preserve ambiguity, partial-source status, explicit secondary IDs, parent
  identity order and primary/mitochondrial/plastid/hydrogenosome code metadata.
- Prepare an explicit expression host and compartment against actual bundled
  genetic-code bytes and optional hash-bound quantitative codon counts. Refuse
  mismatched host/code/compartment, malformed/duplicate/overflowing counts and
  implicit fallback; expose unobserved sense families without smoothing.
  The legacy preferred-codon catalog is not quantitative evidence. No DNA is
  recoded, no optimiser/CAI/tAI is implemented, no expression benefit is claimed,
  and existing reverse-translation/designer semantics remain unchanged.
- Keep project content and undo unchanged, retain conservative remote-read
  approval, and dispatch these I/O operations through background observation
  workers. Add synthetic taxonomy/profile, parser/engine parity and LF/CRLF
  translation-asset byte tests. A small public human taxonomy record was read
  only to verify the API shape; no bulk taxonomy or genome data was downloaded.
- Verification on macOS arm64, rustc 1.101.0-beta.4, `23217de0` plus this
  working-tree change: 17 focused taxonomy tests, 102 introspection tests,
  6 MCP capability tests and 121 protocol tests pass. All 105 LF/CRLF checkout
  tests and 35 process/workflow checks pass, including actual offline CLI/MCP
  equality and the generic MCP `op` confirmation guard. The default-feature
  `cargo check -q --locked --offline` and default-feature `--tests --lib` checks
  pass (test compilation is not full-suite execution). Rust builds use locked/offline,
  single-job, debug-level-0 settings; no dependency or lockfile change.
  Canonical parity, tutorial catalog/manifest and all 30 generated chapters
  pass their checks; two pre-existing stale human reviews remain warnings.
  Maturity projections refresh only the glossary digest, not maturity claims.
  Full-suite execution, native Windows/Linux, manual GUI, script VMs and a live
  network run of the new binary remain unverified; fixtures are synthetic and
  tests never contact NCBI. Quantitative optimisation remains follow-up work.

## 2026-12-04 - Protein And Translated-DNA Alignment

- Extend `align compute` with local/global BLOSUM62 comparisons of proteins
  and independently framed DNA translations. Reports retain gapped residues
  and coordinates in the original inputs. Existing DNA scoring is unchanged.

## 2026-12-04 - Compare Circular Presentation Maps At Equal Scale

- Add an optional position-1 tick, separate from the annotated ori region.
- Compare two or three circular project sequences with the same ring diameter,
  font size and stroke widths. Export cropped individual PNGs and a 16:9
  comparison slide without rescaling individual cards or altering annotations.
- Offer optional transparent backgrounds for individual and comparison SVGs
  and PNGs. Crop transparent PNG cards using alpha so labels, leaders and even
  opaque white features are retained.

## 2026-12-03 - Export Presentation Maps For Circular Plasmids

- Add a separate presentation SVG export with selection-only geometry,
  per-region color and label, adjustable label size, and centered name and
  length. Existing exports and project annotations are unchanged.
- Exercise pUC19 geometry (`ori`, `bla`, MCS), origin splits, overlapping
  highlights, export-only styles and no-clobber publication in regressions.

## 2026-12-03 - Mark Annotated CDS Start Context In DNA Maps

- Add an opt-in, read-only Kozak context overlay for exact annotated CDS
  starts on linear and circular maps. Project annotations and the TATA-box
  workflow are unchanged. Add strand, clipping, and headless paint regressions.

## 2026-12-03 - Close Manuscript Review Gaps Without Changing Scientific Policy

- Treat incomplete/conflicting planning metadata as unknown rather than a
  synthetic duration. Keep failed-limit reasons and cost rows together in
  Protocol Overview; show recorded comparability in the difference matrix.
  Add wire-payload and headless GUI regressions without changing scores,
  guardrails, bench models or public report formats.
- Clarify that the mixed SIRV BAM cannot supply independent per-read truth.
  Require recorded mixture/lot provenance, predeclared junction flanks and all
  69 short-control competitors; include the attributed candidate exon excerpt.
  Separate an annotation-only next step from experimental data/truth approval.
- Pin historical Gibson image hashes with mutation and LF/CRLF negative
  controls. Wire actual Gibson and observed-transcript CLI/MCP process tests
  into both existing native CI jobs, and pin public report/count key sets in
  the serializer regression. Clarify the archival tutorial metadata and
  regenerate only its catalog projection. No archived image is regenerated.
- Verification on macOS arm64, `683fb353` plus this follow-up, with
  `rustc 1.101.0-beta.4`: 22 planning, 12 headless Routine Assistant and 17
  observed-transcript default-feature library tests pass. The 35 focused Python
  checks pass without skips using freshly built, same-source CLI/MCP binaries;
  all 104 checkout tests also pass. Locked/offline default-feature Cargo check
  passes. The three tutorial checks pass with the existing `04660d43` generator
  (unchanged generator code), retaining two old-review warnings. The lockfile
  and archived image hashes are unchanged. The linker still warns about large
  `__eh_frame`; no full-suite, native-GUI, Windows or hosted-CI pass is claimed.
  The task-owned temporary target was removed; the owner's target is untouched.

## 2026-12-02 - Test Semantic Gibson Replay And Actual Result Serialization

- Replay the existing Gibson plan twice in independent temporary projects:
  preserve both inputs, two primer sequences/roles, the 5266-bp circular product,
  six source/output lineage edges and vector/insert/product sample lanes.
  Parse fresh SVGs without requiring identical rendering bytes; preserve the
  archived SVG/PNG and correct the regeneration instructions to avoid overwriting them.
- Reproduce the failing four-consecutive-source-lines assertion, then replace
  that assertion with a real `OpResult` serializer regression covering all four
  optional observed transcript/SAM fields, nested report/inspection payloads,
  omission rather than null, round trips and unchanged Phase 2 evidence.
  Strengthen the existing actual CLI/MCP process fixture with public JSON checks.
- The 38 focused Python checks, including both actual process fixtures, pass
  using owner-built CLI/MCP source `04660d43` (these analysis paths are unchanged
  through baseline `d58e1746`). This does not certify new display code, native
  GUI behavior, another platform or biological outcomes.
- At `d58e1746` plus this working diff, 21 planning and 17 observed-transcript
  headless Rust tests pass; the latter includes the new serializer regression
  (also run separately, 1/1). Locked/offline default-feature `cargo check -q`
  passes after granting the local Swift compiler cache access. Existing
  headless dead-code and large `__eh_frame` linker warnings remain; none are
  suppressed. No full-suite, native-GUI, Windows/Linux or scientific pass is
  inferred. The task-owned temporary build directory is removed after checking.

## 2026-12-02 - Specify Independent Isoform Validation Without Claiming Accuracy

- Identify a version-pinned SIRV experimental dataset and inspect only its
  80-kB reference archive. Document annotation hashes, complete short-control competitor
  models, license attribution and the unapproved 201.6-MB read acquisition.
- Separate mixture-level composition from independently labelled read truth,
  distinguishing/shared-only views, unavailable evidence and all denominators.
  Record prospective acceptance and needed owner decisions in the
  [validation design](observed_transcript_structures.md#independent-isoform-validation-design).
  No raw reads were imported, benchmark run, biological accuracy established
  or manuscript/submodule changed.

## 2026-12-02 - Clarify Which Planning Time Controls The Rank

- Reuse the existing shared CLI/Routine Assistant display and
  `explanation.time_policy`; no ranking, time limit, schema or bench model is
  changed. Explicitly label the family proxy as the input for ranking and the
  time limit, retain failure reasons, and display missing step-model durations
  as `not modeled` rather than presenting the family scalar as modeled elapsed time.
- Add a real consultation regression with 3.2-hour modeled elapsed time versus
  the 6-hour policy proxy: the five-hour limit still fails and scoring retains
  the proxy. The same display lines occur immediately below its rank. Existing
  counterfactual ranking/guardrail tests are retained, not reimplemented.

## 2026-12-02 - Keep Standalone Proteins Out Of The DNA Viewer

- UniProt and Ensembl protein imports still create project and lineage
  records, but do not open a DNA window. The project opener and GUI Shell
  also refuse to display standalone proteins as DNA.

## 2026-12-02 - Preview Local Sequence Files Without Import

- Preview one local SnapGene, GenBank, or EMBL record with its map, bases,
  and synchronized feature selection. Keep the picker and bounded file read
  nonblocking; refuse multi-record files rather than selecting one silently.
- Keep the preview independent of project state and History. The existing
  **Open Sequence...** action remains the separate import path.

## 2026-12-01 - Show Stored Protein Evidence In Project Lineage

- Show UniProt and Ensembl evidence as project nodes before DNA is imported.
  Treat evidence-only projects as unsaved content after acquisition.
- Reopen the stored entry from the node and review its explicit reference
  candidates. Stage a reference-genome gene search or fetch a selected
  linked nucleotide record without asserting a genomic anchor.

## 2026-12-01 - Separate Manual Contents From Protein Evidence Help

- Keep the topic tree and manual text in independently clipped columns in wide
  Help windows. Keep the compact contents layout on narrow windows.
- Explain the nucleotide prerequisite in Protein Evidence; leave external
  evidence acquisition available before loading DNA, but disable
  coordinate-linked actions until a nucleotide target exists.

## 2026-12-01 - Reject Dirty Linux Release Checkouts

- Check the exact candidate and full Git status before and after Linux release
  validation. Reject untracked or ignored Cargo configuration and source drift.
- Keep Cargo output, temporary files and CLI workflow state outside the checkout.
  Cover refusal and clean completion using disposable Git checkouts without
  building Rust.

## `v0.1.0-internal.14` - Development Rollover, 2026-12-01

- Advance the workspace version and its seven inherited lockfile entries.
  Keep the private `gentle-sequence-design` version, dependency resolutions
  and build profiles unchanged.
- Synchronize README, embedded reviewer quickstart, roadmap and the
  [new release draft](release_notes/release_notes_v0.1.0-internal.14.md).
  Preserve historical tutorial provenance and the incomplete native package
  status of the published `.13` prerelease. This selects no `.14` candidate.

## 2026-12-01 - Run Routine CI On macOS And Windows

- Require both native jobs alongside the Python release-policy gate on every
  routine CI run. Remove Unix platform sampling and routine Linux Rust jobs.
  Keep the existing required-check name and explicit specialist audits.
- Move full Linux and headless checks to the exact-source
  [Glen release recipe](release.md#linux-release-validation). Linux packaging,
  release recovery, container smokes and publication gates are unchanged.

## 2026-11-30 - Add Fail-closed Finalization For A Recovered Release Package

- Add a manual recovery-finalizer workflow that binds an existing release tag,
  exact candidate, failed source run, retained macOS/Windows artifacts, and two
  preuploaded Linux recovery assets before doing any release work.
- Smoke every Linux entrypoint from the downloaded tarball, reconcile the local
  recovery record with the original validation-only candidate receipt, and
  issue both a source-compatible build receipt and an explicit recovery receipt.
- Keep the original failed release run unchanged. Publication remains an
  explicit false-by-default dispatch and rechecks the tag, all three package
  receipts, and the Linux asset digest immediately before attaching the
  retained packages and recovery metadata to the existing prerelease.

## 2026-11-24 - Record Glen's Actual V8 Pass

- Glen ran the exact registered-operation V8 regression at `e1160a93` on
  Debian x86_64: **1/1 passed**. Retain the [source-bound receipt](glen_next_verification_handoff.md#accepted-v8-return-at-e1160a93),
  distinguishing the counted run from the earlier exit-only observation.
- Close the focused scripting handoff without repeating Lua or other completed
  checks. Same-source CI and package acceptance remain separate.

## 2026-11-24 - Record Glen's Termination Scripting Checks And Cover V8

- Retain Glen's locked Linux test-target compile and **1/1** results for each
  termination test at `e9e1e0d5`. Lua ran in a VM; JavaScript exercised the
  Rust adapter without invoking V8.
- Replace that adapter-only JavaScript test with a V8 regression for engine
  report identity, byte-aware project state and unchanged project-file bytes.
  Keep the [Glen follow-up](glen_next_verification_handoff.md#termination-scripting-return-and-v8-follow-up-2026-11-24)
  limited to the new test. No production change, local Rust build or push.

## 2026-11-24 - Verify Native macOS Project Open And GUI Shell Redo

- Use the owner-built `2ae5c446` GUI to open, cancel and reopen a synthetic
  project through the AppKit sheet. Confirm Cmd+O, no second sheet after a
  repeated shortcut, and the unsaved-changes Cancel/Don't Save decisions.
- Verify immediate Redo, Redo after read-only inspection, and Redo refusal
  after a new operation. The feature count moves between zero and one; the
  saved input bytes remain identical after exiting without saving.
- The [native receipt](glen_next_verification_handoff.md#native-macos-picker-and-gui-shell-history-pass)
  distinguishes controller-only cases and leaves only the two actual VM
  checks in this handoff. No Codex build, repeated controller tests or push.

## 2026-11-24 - Confirm The Twelve Project Picker Controller Results

- Read the owner's in-progress Nextest record at `2ae5c446`: all twelve picker
  controller tests individually passed on macOS arm64. The full run had not
  finished, and these tests did not open a native dialog.
- Confirm the same-source GUI window is available but automated input has not
  produced a verified picker result. The [Glen handoff](glen_next_verification_handoff.md#asynchronous-project-picker-repair-2026-11-24)
  now retains only the native picker/Redo and actual JS/Lua checks. No Codex
  build, test rerun or push.

## 2026-11-24 - Guard The Asynchronous Project Picker Fallback

- On macOS, refuse project-file selection when AppKit cannot host a sheet;
  rfd would otherwise fall back to the synchronous modal loop. Suppress a
  duplicate request before it can replace an unsaved-changes decision.
- Exercise the unavailable-sheet path and a duplicate after a late edit;
  assert canonical loaded paths in the synthetic file tests. Updated
  [Glen checklist](glen_next_verification_handoff.md#asynchronous-project-picker-repair-2026-11-24):
  twelve controller tests and native acceptance remain unrun. No local Rust
  build, push, dependency change or migration of other dialogs.

## 2026-11-24 - Avoid Reentrant Native Project-Open Dialog

- Recover the primary winit event-handler re-entrancy panic from the existing
  local panic hook; distinguish the later cannot-unwind/SIGABRT cascade.
- Replace only synchronous project-file selection with a nonblocking async
  picker, root wakeup, duplicate/owner guards and revision-bound unsaved review.
  Preserve unchanged Discard approval, project loading and recent-path behavior;
  do not migrate other dialogs or alter the history/engine contracts.
- Add eleven synthetic controller regressions, including LF/CRLF and Unicode
  paths, and document the [remaining native/Rust checks](glen_next_verification_handoff.md#asynchronous-project-picker-repair-2026-11-24).
  No local Rust build or native pass is claimed; the available GUI predates the
  repair. No dependency/lock change, repeated completed test campaign or push.

## 2026-11-24 - Integrate Primer Groundwork And Record Blocked Native Redo

- Fast-forward main to `gentle_rs_2_main` at `4ec86787`, retaining its frozen
  primer identity fixtures, unwired mismatch classifier and scoped Windows GUI
  release-policy clarification. No history implementation or dependency change.
- Attempt only the open native history boundary with the existing `702d65e0`
  GUI. Record the owner's actual project-dialog crash separately from tooling
  failures; synthetic annotation application succeeds, but subsequent Undo/Redo
  input is not verified. Keep the original input bytes and prior passing tests
  unchanged. See the [native attempt](glen_next_verification_handoff.md#native-redo-attempt-and-project-dialog-crash-2026-11-24).
  No local Rust build, repeated completed campaign, push or publication.

## 2026-11-23 - Keep Cross-Platform CI Required, Exclude Manual Windows GUI Acceptance

- Apply the owner's clarification only to manual native Windows GUI acceptance;
  retain pending/failed review states without requiring that review for release.
- Keep Windows/macOS/full Linux CI, automated GUI tests and all three native
  packages with exact-source receipts and extracted smokes mandatory. Withdraw
  the broader uncommitted CI/package exemptions; no workflow, collector,
  dependency or runtime behavior change remains.
- Align the roadmap, `.13` ledger and release/Glen/owner handoffs with the
  [decision](decisions.md#windows-gui-acceptance-is-not-a-release-gate).
- After rebase onto `702d65e0`, all 83 offline release-policy/documentation
  tests pass at `644a220e` plus this documentation diff. No hosted CI dispatch,
  native GUI acceptance or new Rust build was performed.

## 2026-11-22 - Confirm Source-Matched Redo Rerun And Narrow Host Checks

- Inspect the owner's `f76a6840` Nextest rerun: all five new GUI Shell history
  regressions and the version guard pass, with 5379 skips including prior passes.
  Retain exact run/artifact/lock identities without calling the narrow rerun
  a new green full suite or rebuilding/repeating it locally.
- Record two failed CUA attachment attempts as inconclusive tooling: no File Open
  or native history action obtained. Preserve native/Windows scope
  separately; do not turn a tool continuation error into a product finding.
- Narrow Glen's work to the native failed boundary and two actual JS/Lua VM
  cases. Source-bound Linux/headless and safety CI pass; Windows/macOS remain
  in progress at observation. See the [current scoped return](glen_next_verification_handoff.md#f76a6840-redo-return-and-remaining-host-checks).
  No Rust source/dependency change, local build, push, dispatch or publication.

## 2026-11-22 - Restore Roadmap Version Marker After Owner Test Run

- Retain the owner's finalized Nextest return: 5363 passed, one roadmap-marker
  failure and 16 skipped. Recorded default registry/freshness and termination/CLI
  cases pass; the five newer GUI history tests and actual JS/Lua VMs are absent.
- Restore `Current candidate` in the compact roadmap, keeping the development-only,
  unselected/unpublished boundary. Leave the Rust release guard unchanged.
  Direct execution of its existing binary passes the single failed test; do not
  turn that rerun into a new green full-suite or repaired-GUI claim.
- Extend the fast documentation-status gate with matching version/status/section
  checks and LF/CRLF/public-version negative controls. Reproduce its failure
  before the wording fix; all 24 documentation/checkout tests pass afterward.
  See the [terminal receipt and narrow remaining request](glen_next_verification_handoff.md#owner-nextest-return-and-roadmap-marker-repair-2026-11-22).
  No local Rust build, dependency change, push, dispatch or publication.

## 2026-11-22 - Verify Actual Termination MCP Stdio And Canonical Parity

- Reuse newly available owner-built executables reporting `5faca9cd`, without
  starting a Rust build: the canonical Rust parity checker passes, and actual
  initialized MCP stdio proves unique discovery, confirmation before input I/O,
  unchanged bytes for inspection/denied/stale apply and explicit single-feature
  materialization. Retain exact binary/lock identities and synthetic-only scope
  in the [additional return](glen_next_verification_handoff.md#additional-mcp-stdio-and-canonical-parity-return-2026-11-22).
- Observe the owner's existing Nextest run as live/incomplete, not passed; its
  test list lacks the five Redo-repair regressions. Leave that run/target alone
  and require a matching new test/native build for the GUI repair. No source
  change, push, dispatch, cleanup or scientific/release acceptance in this update.

## 2026-11-22 - Preserve GUI Shell Redo After Command Execution

- Remove only automatic shell-UI metadata persistence after shared-shell
  success, which discarded the Redo entry immediately after Undo. Keep shared
  execution/display synchronization and the engine's side-edit safeguard;
  genuine operations and explicit persisted settings still invalidate Redo.
- Add five synthetic actual-controller Rust regressions for normal/alias
  Undo/Redo, intervening inspection, failed commands and both invalidation
  controls. Document prompt/history behavior and the [pending verification](glen_next_verification_handoff.md#gui-shell-redo-repair-2026-11-22).
  No local Rust build/test or post-fix native pass is claimed; existing binaries
  predate this patch. Native Windows stays an owner-confirmed external gate.
  No push, dispatch, dependency update or biological-contract change.

## 2026-11-22 - Record Termination Process Passes And Native Redo Defect

- Reuse the existing updated-lock CLI/test binaries without compilation: the
  synthetic actual-process Python/CLI companion passes, as does the selected
  in-process MCP discovery/confirmation regression (1/1, 5178 filtered).
- Verify native macOS screening parity, stale-review refusal, explicit
  single-feature annotation and Undo removal. Record the immediate GUI Shell
  Redo failure and its automatic UI-metadata persistence boundary separately;
  preserve the engine's intentional side-edit redo invalidation and make no
  source-fix or green native-history claim. The synthetic input remains unchanged.
- Narrow remaining work to the history repair and unrun VM/stdio/parity/platform
  checks in the [current handoff](glen_next_verification_handoff.md#termination-process-and-native-shell-return-2026-11-22).
  Documentation only; no new Rust build, push, dispatch or biological acceptance.

## 2026-11-22 - Record Native PCR Safeguards And Embedded Focus

- Exercise the existing synthetic macOS GUI binary without rebuilding: refuse
  destination drift and a circular-source change during pending replacement;
  clear pending/form state across project replacement and reopening the same ID.
- Verify the embedded counterpart opens/scrolls the basic form, preserves both
  original oligos and accepts field focus, with no implicit PCR or input-file
  change. Record deliberate topology operations and preference writes separately
  from preparation. Keep Windows/native and updated-lock broader CI unclaimed;
  retain the initial wrapper launch failure and final session cleanup in the
  [scoped receipt](glen_next_verification_handoff.md#native-pcr-safeguards-and-viewports-2026-11-22).
  No source, dependency or termination change, Rust build/test, push or dispatch.

## 2026-11-22 - Build Updated Dependencies And Exercise Native PCR Handoff

- Following explicit owner build authorization, build GUI/CLI at `14146c93`
  plus the owner's updated lockfile. All 17 PCR, 10 PNG and six vector-PDF
  regressions, the locked test-target check and 71 dependency/release Python
  checks pass; no source patch was needed. Record binary/lock/toolchain
  identities and the non-fatal compact-unwind linker warning without suppressing it.
- Verify the synthetic macOS native transfer, form scroll, Replace/Cancel and
  tail refusal, unchanged other PCR modes, no PCR execution/product/History
  growth and unchanged input-file bytes. Keep report-selection preference
  writes distinct from preparation, and native stale/project-switch, viewport,
  updated-lock platform/full-suite and release gates explicitly open. See the
  [scoped receipt](glen_next_verification_handoff.md#updated-lock-macos-pcr-verification-2026-11-22).
  Preserve the owner's dependency update and unrelated work; nothing pushed.

## 2026-11-22 - Reconcile PCR Verification With Glen And Same-Source CI

- Record Glen's focused return at exact `5e14ed0c`: locked test-target check,
  17 PCR, 21 termination, two exact-reference, one protocol and four Python
  checks pass; no patch recommended. Retain his unrun full-suite/native/CLI
  scope and missing toolchain details without inventing a sealed receipt.
- Independently inspect terminal-green [CI run 44800702871](https://github.com/smoe/gentle_rs/actions/runs/44800702871)
  and Windows/macOS logs: workspace root suites pass 5102/5167 cases,
  respectively, with 17 ignored each; headless and safety pass, full Linux and
  optional GUI/audit jobs skip. Bind all results to the original SHA, not the
  later roadmap commit. No new release or scientific acceptance follows.
- Narrow the next PCR request to native form/focus, confirmation/cancel and
  stale-state checks; do not reissue completed Rust tests. No source-matched
  local GUI binary or downloadable artifact was available, so native acceptance
  remains not run. See the [return and native-only checklist](glen_next_verification_handoff.md#simple-pcr-glen-and-ci-return-2026-11-22).
  No production source, local Rust build, push, dispatch or publication.

## 2026-11-20 - Condense Roadmap And Warn On Planning Accumulation

- Replace the stale October session briefing and repeated release/phase evidence
  with a short current overview, seven bounded priorities and linked phase/
  parking-lot navigation. Keep the `.13` A/B/C aim, unchanged nine-gate release
  ledger and separate historical/scientific boundaries; select no candidate and
  mark no acceptance passed. The [migration map](glen_next_verification_handoff.md#roadmap-detail-navigation-2026-11-20)
  retains detailed owners, unique open requirements and the immutable prior text.
- Add an advisory 2,000-word `session-close` check, documented in agent/chore
  guidance. Keep the existing 200-400-line/failure checks; word overflow only
  warns and cannot alone fail the command. Add offline synthetic LF/CRLF,
  boundary and actual-process regressions to the existing Python CI gate.
  All 37 targeted maintenance/tutorial/TapeStation checks pass after restoring
  the two direct evidence links identified by existing guards. Documentation,
  manual and release-structure checks pass; session-close reports five OK,
  two expected dirty-work/plan reminders and no failures.
  No engine/biology, dependency, generated-artifact or release-policy change;
  no local Rust build, push, dispatch or publication.

## 2026-11-20 - Repair Simple PCR Handoff Compilation

- Address Glen's default-feature E0277/E0599 findings at `ccd839dc`: derive
  `Clone, Debug` on the outer and pending handoff state, retain `Default`, move
  the paint regression to egui 0.37 `run_ui` and discard unused texture deltas.
  Remove the unused engine-test wildcard import. Preparation, confirmation,
  report binding, PCR execution and termination semantics are unchanged.
- Add a cloned-pending-state Rust regression and fast trait/API source guards.
  Thirteen Python source/tutorial checks pass; the 17 Rust regressions and native
  GUI remain unrun locally. Preserve Glen's headless pass separately from the
  default compile failure and zero executed Rust tests. See the
  [focused handoff](glen_next_verification_handoff.md#simple-pcr-compile-repair-2026-11-20).

## 2026-11-19 - Prepare Simple PCR From An Explicit Saved Primer Pair

- Add a read-only engine validation helper and an explicit button in the
  existing report preview. Admit only tail-free saved pairs with matching
  displayed report, exact rank and current template binding sites; copy both
  oligos unchanged, retaining backend/source and point-in-time hash information.
- Fill and focus only the existing simple-PCR form; execution remains a separate
  click. Confirm replacement of occupied fields and reject source, project or
  destination drift while confirmation is pending. Do not persist UI metadata,
  mutate project/History or touch Advanced/Mutagenesis fields or Unique defaults.
- Add 16 synthetic Rust regressions and fast source/wiring guards. Rust/native
  execution remains with Glen/CI; no new Operation, command or report schema,
  readiness approval, local Rust build, push or termination-behavior change.
  See the [implementation ledger](primer_design_specialist_plan.md#simple-pcr-pair-preparation-ledger-2026-11-19).


## 2026-11-17 - Freeze Primer Specificity Identities And Stage Mismatch Rules

- Freeze synthetic stored policy, single/multi handoff, populated report,
  summary and panel-selection records using baseline `b62d21c9` serializers.
  Reopen them through the real identity/hash and selected-report paths instead
  of rebuilding expectations from current defaults. Include changed-command,
  changed-alignment and changed-selected-report negative controls.
- Preserve the original bytes/checksum with scoped LF policy and LF/CRLF
  checkout tests, including a missing-policy control. The fixture is explicitly
  synthetic, with baseline capture/recreation provenance; it is not Glen's
  PATZ1/GFI1/TBCE acceptance evidence or an externally executed BLAST result.
- Add a private, unwired classifier for complete ungapped mismatch counts:
  per-primer total/last-five thresholds and the six-total ignore boundary,
  with separate per-site reasons, count validation and deterministic truth-table,
  symmetry and 9,216-case decomposition coverage. It is not called by requests,
  searches, imports, pair construction or verdict generation.
- Retain the reviewed [local compatibility plan](primer_blast_local_compatibility_plan_20261116.md)
  and original review request. Runtime schemas, legacy policy/IDs, BLAST arguments,
  CLI/MCP behavior, reference preparation and dependencies remain unchanged.
  Reader, alignment/deduplication, named-profile wiring, RefSeq intake and real
  acceptance are later slices, not an additional `.13` gate.
- Verify 23 focused headless Rust tests and 100 checkout tests, plus the default-
  feature locked/offline Cargo check after allowing Swift cache writes. Preserve
  existing warnings and separate native Windows/Linux, full-suite and real-data
  acceptance; the plan retains the exact recipe and fixture identity.

## 2026-11-16 - Add Shared Termination And 3′-Processing Evidence

- Implement `terminators screen` and separately reviewed, undoable
  `terminators materialize` through shared engine operations. Exact reference
  matching binds caller-supplied catalog bytes, sequence and provenance; candidates
  remain separate from source annotations and measured termination activity.
- Add opt-in pure bacterial intrinsic and mammalian Pol II sequence/context
  heuristics with explicit authored policies, strand-aware source intervals,
  cleavage-window hypotheses and resource/unsupported/missing-context outcomes.
  No RNAfold, automatic transcript/UTR inference or bundled biological catalog.
- Keep direct CLI, shell, generic MCP/JS/Lua/Python and GUI-shell reachability;
  require confirmation for write attempts and preserve project content during
  inspection. Retain source annotations and portable selected provenance during
  digest-bound application. Update scoped discovery/manual projections and
  source-bound maturity hashes without changing maturity status.
- Track new-source verification and remaining scientific/native scope in the
  [implementation ledger](transcription_termination_annotation_plan.md#implementation-ledger--2026-11-16).
  Dedicated GUI and circular-complete analysis remain separate work.
- Verify locally on macOS arm64: 21 termination, 2 exact matcher, 2 glossary,
  1 CLI forwarding, 1 protocol, and 1 each Lua/JavaScript adapter tests pass;
  default-feature Cargo check, rebuilt CLI/Python/GenBank smoke, canonical parity
  freshness, 99 checkout tests, manual/maturity checks and whitespace checks pass.
  Preserve the initial failures and their fixes in the ledger; native Windows/
  Linux, full-suite, dedicated GUI and scientific acceptance remain unrun.
- During commit review on 2026-11-20, reproduce the missing MCP `commandPaths`
  for both terminator commands with the existing Python discovery guard. Register
  the routes and extend the MCP test to check discovery before execution. Prior
  local Rust results above predate this repair; new-source Rust/parity and native
  verification remain external. See the [review handoff](glen_next_verification_handoff.md#termination-evidence-commit-review-2026-11-20).


## 2026-11-16 - Plan Termination And Transcript 3′-End Annotation

- Save the [proposed annotation plan](transcription_termination_annotation_plan.md)
  and [read-only Claude prompt](transcription_termination_claude_review_prompt.md).
  Sequence exact reference recognition before separate bacterial intrinsic and
  mammalian Pol II candidate profiles; preserve cleavage/UTR/termination
  distinctions, shared-engine reports and selected stale-bound writeback.
- Record the silent first Claude attempt and the retry's invalid OAuth token
  error. Subsequently reconcile the owner-supplied [Claude review](transcription_termination_claude_review.md):
  select one shared exact-recognition primitive, non-wrapping initial intervals,
  pure v1 scoring without RNAfold, explicit catalog/provenance prerequisites and
  parity in each executable phase. Record accepted and qualified advice in the
  plan; external review execution remains reviewer-reported. Implementation,
  scientific validation and release scope remain unselected; no Rust changed.
- Incorporate the supplied review continuation: fix dedicated protocol ownership,
  enumerate first-slice parity/matrix and confirmation acceptance, choose an
  explicitly supplied catalog with typed unavailability, and defer dedicated GUI.
  Keep the guide-table correction as separate follow-up; no executable changes.

## 2026-11-16 - Reconcile The Proposed Primer UX Follow-Ups

- Ground the owner-forwarded Mistral proposal in existing Lineage/report and
  PCR Designer entry points. Distinguish saved-report navigation, panel readiness
  cards and selected-pair preparation for PCR execution; none substitutes for
  proof of the others. Prioritize a path audit before a bounded handoff change,
  then a primer-scoped report locator rather than a new all-domain dashboard.
- Correct the specialist plan's pending historical Slice B verification:
  retain Glen's Linux/parity receipts and completed reader repair, without
  claiming measured real-reference panel capacity or renewed native acceptance.
  Keep persisted views and derived single-primer inspection separately gated.
- Record proposals only: no new UI/command/schema, maturity promotion, Rust
  execution, private-data run or push. The tool-disabled Mistral Vibe review
  attempt stopped at startup; no model critique or Claude review is claimed.

## 2026-11-15 - Record Glen's Focused C3 Regression Return

- Attribute Glen's fresh-main review at exact `919e7163`, four commits after
  `114126e0`: diff/docs review and whitespace check passed, with 23/23 engine
  `cdna_interpretation` cases and 10/10 root cases without default features.
  The engine selection includes all six new cache regressions; no concrete
  regression or corrective patch was reported. Do not request these checks
  again as missing or add their counts to earlier overlapping campaigns.
- Keep the stopped broad default-feature build separate from the successful
  targeted run. Record the reported atomic status time, temporary-worktree
  removal and 6,472-file / 7.6-GiB Cargo cleanup without inferring target
  isolation, raw-log verification or a completed default-feature gate.
- Narrow the remaining [handoff](glen_next_verification_handoff.md#glen-c3-regression-return-at-919e7163-2026-11-15)
  to unreported actual CLI/Python and independent raw-artifact evidence, with
  native/platform, scientific and release acceptance unchanged. Preserve local
  eight-view C3 results, the 100M cap, all reads/models and WM793/TP73 sparse
  callability; this documentation change runs no local Rust or real-data job.

## 2026-11-14 - Complete Bound TP53 Then TP73 C3 Reruns

- Use source `9b68ebb6` for all eight full/panel Q20/Q30 linked views, retaining
  the default 100M ceiling, original policies/reads and all 40/20 models.
  TP53 uses 62.5–76.9M work; TP73 uses 8.9–10.3M. Both full-Q20 requests are
  exactly equal to their retained historical cap-refusal requests.
- Audit all 6,640 rows and original codon witnesses, exact C2 gene fields except
  linkage, same-unit C3 support/competitor consistency and 450 unchanged input,
  C1 and C2 bindings. Both no-linkage full-Q20 reports remain byte-identical.
- Preserve WM793/TP73 ten-unit undercoverage, 9/14 Q20 and 11/15 Q30 uncallable
  sites and observed shared ALT2/2. Compatible/discriminating support is
  conditional on supplied hypotheses/models, not full isoforms or DNA alleles.
- Record 115 engine tests, six Python/CLI cases (both real processes, zero
  skips), headless build and default locked/offline check; retain raw artifacts,
  old refusals and [the source-bound result](tp53_tp73_c3_capacity_20261114.md).
  New-source/host and scientific/release acceptance remain separate.
- Attribute Glen's reported `72176091` software return and explicit unavailable
  raw-artifact audit; do not claim locally obtained archive bytes or later-source
  acceptance from that return.

## 2026-11-14 - Share C3 Admissibility Work Within The Existing Cap

- Index immutable sample units and reuse per-site/ALT admissible-model masks
  across output-model rows, removing repeated all-competitor calculations.
  Bound retained cache storage/entries, stream oversized entries through the
  same walker and meter construction, hits, projection, copying and eviction.
- Preserve geometry/hypothesis short circuits, quality and raw identity guards,
  all reads/models, output schema and no-linkage C2 output/work. The 100-million
  work ceiling and input/output limits remain unchanged; no cap-based dropping.
- Freeze the old algorithm as a test-only oracle. All 115 engine-library tests
  pass, including 42 plus/minus field/error cases and a 2,048-unit/40-model
  capacity control where legacy exhausts 100M and optimized execution fits.
  Bounded fallback, cancellation/work/output limits, context isolation and all
  256 model-mask bits pass.
- The owner-authorized TP53 then TP73 linked reruns now have a separate
  [source-bound receipt](tp53_tp73_c3_capacity_20261114.md). Keep earlier
  refusals, WM793/TP73 undercoverage and scientific/native acceptance explicit.


## 2026-11-13 - Record The Documentation-Only Routine Scan

- Record Glen's no-regression report at `114126e0`: 17/17 focused engine and
  8/8 Python source checks passed. Keep these attributed, overlapping results
  separate from the earlier C2-C4 acceptance; no new raw archive was supplied.
- Confirm that only five documentation files changed after `5d310958` and
  independently observe terminal same-source CI `43343570552`: Windows,
  macOS, Linux/headless, release safety and aggregate passed; full Linux and
  optional GUI/audit jobs skipped. This closes the routine CI-query gap without
  expanding native, data or release acceptance.
- Retain the scan-infrastructure finding: its Cargo call inherited the shared
  target. Require an explicit verified run-owned target for future calls and
  cleanup only after process checks. The shared cache was correctly left alone;
  no GENtle source fix, local Rust execution or repeat campaign is needed.

## 2026-11-13 - Run Bound TP53 Then TP73 Conditional Consequences

- Commit verification documentation at `114126e0` before executing the newly
  authorized real-data follow-up. Use repaired source `984ce08d` for all eight
  full/panel Q20/Q30 C1/C2 outputs; retain all 40/20 models and original cohorts.
- Record conditional TP53 Leu145Arg joint RNA patterns and Pro72Arg support,
  the shared synonymous TP73 Thr173 observation and 3′-UTR projections. Keep
  per-sample REF/ALT/callable counts, minor/below-threshold patterns, model
  absence and WM793/TP73 ten-unit undercoverage explicit; infer no DNA genotype,
  protein expression, CNV or cross-splicing mechanism.
- Preserve the initial order-only refusal and subsequent C3 work-cap refusals
  for both genes. Final reports explicitly use linkage none/null, unavailable
  rather than zero support. Keep the 100-million cap and all input/model/read
  sets unchanged; bounded C3 capacity remains follow-up work.
- Verify 109 engine-library, 63 selected headless cDNA and six Python checks,
  including both actual CLI process cases, plus default locked/offline compile
  after the Swift-cache sandbox refusal. Independently audit 6,640 annotation
  rows/same-unit codon evidence and all 440 unchanged bound files. Retain
  [the source-bound report](tp53_tp73_conditional_consequences_20261113.md) and
  run-owned full JSON/provenance outputs; no new-source CI/native/scientific
  or release approval is inferred and no private archive is regenerated.

## 2026-11-13 - Normalize cDNA Linkage Identity Before Authentication

- A real TP53 attempt over unchanged saved artifacts exposed an order-only C3
  refusal: comparison hashes normalized evidence, while linkage hashed the raw
  lowering order. Reverse-strand block order and reordered samples can differ.
- Extract the existing kernel normalization and reuse it before C3 request-hash
  verification. Preserve validation order, raw input equality, original reports,
  observations, counts, phase, thresholds and every drift refusal.
- Add shared-hash/byte-preservation and genuine file-service order/drift
  regressions. After cleaning only the task-owned target, 109 engine-library
  and 63 selected headless cDNA tests pass with locked/offline dependencies.
  Existing binaries and input bytes are retained; native/platform and final
  real-data consequence acceptance remain separate from these tests.
- The owner now authorizes TP53 followed by TP73 conditional consequences over
  the existing bound artifacts. C1 retained all 40 TP53 models, and a separately
  labelled consequence-only control preserved inherited evidence. The initial
  linked refusal remains recorded; final linked execution follows the repair.

## 2026-11-12 - Record Glen's C2-C4 Runtime And Windows Repair Verification

- Record accepted Linux verification at exact `5d310958`: three compile gates,
  17/17 kernel, 9/9 headless service/MCP, 11/11 script-interfaces with real
  JS/Lua VMs, 1/1 selector refusal and 6/6 CLI/Python companion checks, including
  both actual-process cases with zero skips. Profile counts overlap. Preserve
  the earlier failed-source report and accepted C1/projection receipts without
  requesting completed campaigns again.
- Independently verify all 64 archive manifest entries, standalone/report byte
  equality and old/new comparison JSON/input manifests. Fresh `4966a3a5` and
  `5d310958` binaries produce byte-identical raw comparison JSON on identical
  synthetic files/paths. Keep the first ENOSPC build and successful run-owned-
  target cleanup/rebuild distinct; no product defect is established by it.
- Supplement Glen's blocked log access with a read-only fetch of the successful
  same-source Windows job: rustc 1.99.1, workspace/engine checks green, zero
  occurrences of all eight named helper/import warnings in the raw log. Other
  manifest warnings remain; zero check annotations was not the proof.
- Reconcile the C1-C4 requirement ledger and remaining handoff. Native GUI,
  unproved Windows process paths/handles and the separately authorized real
  TP53 receipt remain outside this scoped pass.
- Independently observe terminal same-SHA CI run `43246772124`: macOS and
  Windows workspace suites, Linux/headless, release safety and aggregate pass;
  full Linux and optional GUI/audit jobs skip. This is no native GUI, real-data
  or selected-candidate package acceptance.
  No source changes, repeated Rust campaign, private-data run, push or release
  acceptance. See the [full source-bound return](glen_next_verification_handoff.md#glen-return-at-5d310958).

## 2026-11-12 - Scope Unix-Only Test Helpers On Windows

- Give the two imports and six helpers named in the Windows warnings the same
  `cfg(unix)` scope as their existing callers. Keep shared helpers available on
  Windows, retain every test body and add no blanket unused/dead-code allowance.
- Add two fast source regressions to the existing release-policy suite for
  helper/import scopes and their already Unix-only callers. This is not Windows
  compilation proof; external Unix/Windows test-target checks remain required.
- The repeated E0282 message shows the old untyped tuple: `d41bb602` already
  declares `(String, String, String)`. The old Windows CI failure is not a
  failure of that later fix or acceptance of its unrun C2-C4 runtime gates.

## 2026-11-12 - Repair C2-C4 Identity Binding And Crate-Test Type Inference

- Record Glen's rejected Linux result at `2f1a3062`: compile/parity and several
  independent gates passed, but the Rust/actual-CLI fixtures failed before
  consequences, VM or MCP execution; the engine crate's test target separately
  failed E0282. The historical comparison-byte gate was blocked, not passed.
- Build C1 requests with the normalized annotation reference ID, preserving the
  intentionally different saved-analysis source ID. Remove only C2's erroneous
  cross-namespace equality requirement; retain strict C1 rederivation, shared raw
  annotation, gene/reference/model and C3 request-hash guards. No wire change or
  fixture-ID homogenization. Add positive and fail-closed regressions, including
  LF/CRLF/quoted-path request construction and an actual-CLI wrong-selector case.
- Type the test's geometry-map key explicitly as `(String, String, String)`.
  Retest only failed/new boundaries before historical byte comparison; preserve
  completed `2f1a3062` projection gates and earlier accepted C1/Read-End evidence.
  Rust/VM/actual-process verification of these repairs remains with Glen/CI;
  no local Rust build, push or scientific acceptance is claimed.
## 2026-11-12 - Distinguish Glen's Clean Verification From The Routine Scan

- Record the owner-supplied successful clean Linux run at `4966a3a5` separately
  from the other repository's ENOSPC-limited routine scan. C1 compile/core/GTF,
  real JS/Lua VMs, MCP/shell, canonical parity and actual CLI acceptance passed;
  the C1 companion ran 4/4 with zero skips. Explicit samtools 1.24 BAM/CRAM and
  all eight Read-End filter tests also passed.
- Correct the plan, C1 reference and Glen handoff so these completed campaigns
  are not requested as missing. Preserve report/binary/lock identities, the
  report's then-in-progress CI observation and the separately recorded later
  terminal CI result. No raw-log revalidation, local Rust run or later-source,
  native-host, scientific or release acceptance is inferred.

## 2026-11-12 - Add Conditional cDNA Interpretation (C2-C4)

- Add a separate read-only, raw/hash-bound batch service and pure consequence
  kernel over unchanged comparison/C1 artifacts. Preserve inherited samples,
  counts, statuses and phase; retain all same-unit codon patterns and incomplete
  units, predicted HGVS and conservative version/CDS/start/stop handling.
- Share saved-analysis lowering for optional same-unit isoform compatibility,
  competitor exclusion and selected-model uniqueness. Require normalized input
  hash equality; no QNAME join or cross-read splice assembly. Frozen labels use
  exact genomic alleles with attribution, not live/clinical interpretation.
- Reuse shared shell/direct CLI, generic MCP and VM/Python routes; add pure
  JSON/TSV/summary projections, cumulative limits, typed discovery, synthetic
  regressions and LF/CRLF checkout coverage. The optional process replay now
  compares the actual Python client with direct JSON/text routes using an
  explicit binary, with no Cargo fallback; mocked delegation checks stay
  separate from runtime evidence. Other genes/barcodes/private data,
  project mutation, new dependencies and publication remain outside scope.
- Record the HGVS correction to the original proposal: transcript delins need
  not be genomic-adjacent. Protein predictions use parentheses; stop extension
  numbering includes the replaced stop. OD-I1-I5 keep conservative defaults.
  See the [plan](cdna_allele_interpretation_plan.md) and
  [remaining Glen gates](glen_next_verification_handoff.md#c2-c4-conditional-cdna-interpretation-2026-11-12).
  New Rust/VM/process/native and canonical-generator checks remain unrun here.
  Earlier green CI at `4966a3a5` is source-bound, not this implementation's pass.

## 2026-11-11 - Clarify The Read-End Input Limit

- Expose the existing 8,387,584-byte single-charge ceiling in read-end
  discovery and explain memory refusals without changing admission or output.
  Add boundary regressions for bound JSON and cumulative build inputs.

## 2026-11-11 - Opt In To Keeping A Locus-Selected SAM

- `select_locus` keeps its SAM temporary unless `retain_selected_sam` is true.
  A completed opted-in analysis publishes the exact file with the other
  budgeted, hash-verified artifacts. Add a native-stub regression for omitted,
  false and true settings, retained-file tampering and cancellation before commit.

## 2026-11-11 - Distinguish Exact Values From Bounds In Pileup Sorting

- Sort observed values and right-censored lower bounds in separate groups for
  both UTR ends and read length. Keep missing-value placement and sample/unit
  tie-breaks unchanged. Only the view order changes, not the measurements,
  coverage or report schema. Add a regression for ascending and descending pages.

## 2026-11-11 - Isolate Indexed-Locus samtools Calls

- Clear the parent environment before the version probe, header read and region
  selection. All three receive the locale and private reference paths recorded
  in the existing receipt. Add a native-stub regression for all three calls;
  no local Rust build or test was run.

## 2026-11-11 - Repair C1 Shell Error And Request Ownership Boundaries

- Fix the owner's two C1 compile errors at `d927ffa8`: explicitly convert the
  engine error to the shell's existing String error type, and consume the input
  iterator before moving its request into the report. No additional clones,
  dependency/lock changes, budget weakening or biological/schema changes.
- Add regressions for shell error text and unchanged project/journal state,
  owned report requests and exact input budgets with/without protein FASTA;
  strengthen the actual-CLI tamper diagnostic. Rust/process verification remains
  external; the [C1 handoff](glen_next_verification_handoff.md#c1-bound-coding-models-2026-11-11)
  records the primary failures and compile-first order without reopening old
  cDNA/locus campaigns. No local Rust build or push.

## 2026-11-11 - Derive Bound Coding Transcript Models (C1)

- Add one read-only file service/operation and shared CLI/GUI Shell/MCP/VM route
  for bound GTF, unchanged normalized annotation, locus and optional protein
  FASTA. Capture coding attributes through the existing strict GTF grammar,
  reuse exon projection and table-1 translation, and bind the genetic-code asset.
- Separate mRNA-end tags from CDS completeness; preserve phases across exon
  junctions, explicit stop convention, version conflicts and biological reasons.
  Refuse structural/binding errors, non-nuclear context, budgets and cancellation
  without repair, publication, project/undo mutation or provider contact.
- Add invented plus/minus/split-codon, stop/phase/version/protein, LF/CRLF,
  tamper/budget/cancellation, shared-route and VM/MCP regression cases, plus an
  opt-in actual-CLI companion and checkout coverage. Update discovery/maturity
  projections and the [new-only verification scope](glen_next_verification_handoff.md#c1-bound-coding-models-2026-11-11).
  Python/source checks do not certify Rust/runtime behavior; canonical Rust
  generation and C1 runtime acceptance remain with Glen/CI. No local Cargo,
  private-data rerun or push. HGVS/consequences and C2-C4 remain separate.

## 2026-11-11 - Record Glen's Integrated cDNA And Exon-Locus Pass

- Attribute the focused 208-test/zero-skip return and locked check to exact
  `d8656d46`, including the real CLI/JS/Lua/MCP, anchor-171, five-format and
  provenance/checkout checks. Keep the separate routine scan and its four
  expected skips outside those totals; no source fix or repeated campaign.
- Independently read terminal same-SHA CI run `42945255867`: Windows/macOS
  workspace suites, Linux/headless, release safety and aggregate pass. Full
  Linux and optional GUI/audit jobs skip; native GUI and candidate/package/
  scientific gates remain separate. Remote full receipts/hashes are retained
  by Glen but were not independently inspected here.
- Preserve the TP73 interpretation limits: local transitive RNA patterns are
  not complete DNA alleles, sparse WM793 stays unassessed, shared ALT is not a
  cell-line difference, and absent switch/K>2 flags establish neither biological
  absence nor normal copy number.
  Documentation only; no Rust execution, data rerun, push or dispatch.

## 2026-11-10 - Bind Real TP53/TP73 Intake And Correct Local Phase Scope

- Rebase the comparison worktree onto main `249173ee` and consume Glen's
  real fixture `42e819c9` with explicit source/reference/annotation bindings.
  Preserve main's independent CF01 and exon-locus review entries and receipts.
- Add bounded disjoint producer partitions combined before one sample's engine
  discovery/phasing pass. Preserve all original records/models, bases/qualities,
  stable original-source unit IDs, completeness declarations and cumulative
  budgets. Keep the original unpartitioned memory-guard failure visible.
- Supersede the overly conservative whole-vector seed requirement with supported
  transitive local partial-pattern joins, retained link witnesses and unresolved
  ambiguous/weak/disconnected relationships. Switch support remains leave-one-
  original-unit-out, and splice evidence stays on the same read/hypothesis.
- Add explicit optional phase-marker scope without filtering discovery or reads;
  panels derived from the same Q20 data remain post hoc exploratory. Reusing them
  at Q30 is sensitivity, not prospective or independent validation. Separate each
  sample's callability/depth/allele support from pooled candidate counts; RNA/cDNA
  evidence against GRCh38 is not a germline/somatic/editing or CNV diagnosis.
- Verify 140 unique Rust and 45 Python tests, one expected optional legacy CLI
  skip, the default locked/offline check, original-record partition equivalence
  and all eight source-matched real-data runs. The [receipt](tp53_tp73_cdna_fixture_analysis_20261110.md#verification-and-artifact-receipt)
  retains exact source/binary hashes, per-sample evidence and transitive witnesses;
  no DNA genotype or scientific acceptance is inherited. Scope stays TP53/TP73.

## 2026-11-10 - Add Bound cDNA SNP And Local Haplotype Comparison

- Extend the existing allele-screen module with a pure quality-aware cDNA
  comparison kernel and thin saved-evidence service. Preserve original bases,
  quality, mapping alternatives and distinct-unit denominators; project sites
  into individual transcripts and compare samples without forcing two alleles.
- Add the existing family's `--compare-cdna` shared/direct CLI mode, typed
  `CompareCdnaAlleles` result, read-only discovery and project-free observation
  policy. No file publication, project/history mutation or automatic original-
  read joining; legacy allele-screen and observed-transcript contracts stay.
- Record the historical pre-rebase `8df29b7d` receipt: 125 unique Rust and 122
  Python tests passed locally, with one expected optional
  legacy CLI replay skip. The default locked/offline check and source-matched
  headless CLI replay pass after the owner-authorized fresh-worktree clean;
  [the ledger](cdna_allele_comparison.md#verification-ledger) records exact source,
  binary hashes, corrected fixture failures and build warnings. Full/native-
  platform and scientific acceptance remain separate.
- Document uncalibrated candidate phasing, same-hypothesis junction/switch
  evidence and excess-haplotype limitations. TP53 then TP73, separately for
  SK-MEL-28/barcode15 and WM793/barcode16, awaited Glen's bound assets at this
  initial stage. The later delivery/analysis has a separate source receipt; no
  DNA genotype, trans-splicing mechanism or CNV conclusion follows.

## 2026-11-10 - Authenticate The Real-cDNA Fixture Regenerator And Checkouts

- Integrate Glen's bot commits `a7d16efd`/`42e819c9`, preserving attribution,
  all 18 retained data hashes and the separate verification-prompt boundary.
- Verify actual source sizes/full streamed SHA-256 before output creation,
  including cohort receipts and the combined per-gene GTF bytes. Write only
  computed, verified bindings; preserve immutable-source and fresh-output rules.
- Add synthetic drift/CLI/Bash-entry controls and fast real LF/CRLF checkout
  checks for the text, BAM/BAI/gzip and manifest, with missing-rule negatives.
  No private-source regeneration, Rust build, new biological analysis, push or
  publication is performed; runtime/VM/native acceptance remains separate.

## 2026-11-10 - Retain The External CF01 Review Boundary

- Record the owner-supplied external CF01/SiLA review without importing its
  logs, pins, runtime or acceptance claims into GENtle. Its revision/files are
  absent here; no independent execution/hash verification is claimed.
- Clarify future qualification receipts, source-pin semantic review and
  source-bound journal inspection/recovery with pending-intent preservation.
  External runtime/gallery test gaps remain with that repository. Documentation
  only; no new SiLA client, device/network action or Rust execution.

## 2026-11-10 - Correct The Locus Anchor Fixture And Attribute Claude's Return

- Preserve the supplied two-line test correction from 165 to 171, and assert
  original-query `[65,77)`, reference `[165,177)` and the off-window relation.
  Document the existing first-interval midpoint/nearest-block-edge attachment;
  production anchor, scoring, work caps and wire values are unchanged.
- Attribute Claude's headless macOS arm64 return at `b95aae07`: renderer 7/7,
  original locus 31/32 and corrected scratch-overlay 32/32, not a pristine or
  newer-lock acceptance. Record 5,543,670 synthetic work units; the approximate
  360-read estimate is extrapolation, not a tested threshold or CPU profile.
  Keep distinct-isoform capacity, default/VM/actual-CLI/native/Windows checks
  and OD-L4 open without repeating completed campaigns. No local Rust execution.

## 2026-11-10 - Add Bounded Real TP53/TP73 cDNA Development Reads

- Add an owner-authorized 5.1 MB integration fixture from the frozen native
  ONT-cDNA cohort: SK-MEL-28/barcode15 and WM793/barcode16 TP53/TP73 locus
  reads, each retained as primary-alignment BAM plus original-base/quality
  FASTQ. Keep low-MAPQ locus evidence visible so later code can distinguish
  support, ambiguity, missing coverage and uncallable positions itself.
- Bind the reads to Ensembl 116 / GRCh38 locus annotation and genomic-region
  FASTA, confirmed sample metadata, cohort receipts, deterministic extraction,
  readwise geometry/quality metadata and generated checksums. Reuse the
  existing transcript FASTA fixtures rather than duplicating them.
- State the scientific boundary explicitly: same-read allele/splice evidence
  may nominate apparent switches; extra RNA haplotype clusters remain review
  triggers. Neither establishes trans-splicing, editing or genomic copy number
  without artifact review and matched DNA evidence. No analysis result or
  product implementation is claimed by adding the corpus.
- Add a separate Codex verification prompt for the current exon-locus anchor
  handoff. It requires exact-source evidence and real nonempty execution while
  forbidding source changes, private-data runs, pushes, publication and repeats
  of already closed campaigns; the new cDNA asset does not widen that scope.

## 2026-11-10 - Align The Vector-PDF Writer Dependency With Svg2pdf

- Restore the direct pdf-writer requirement to the 0.12 API line used by
  svg2pdf 0.13, whose `to_chunk` exposes concrete `Chunk`/`Ref` types. Resolve
  one shared writer instead of mixing 0.12 and 0.15 objects; PDF rendering,
  font auditing and output semantics remain unchanged.
- Add an offline lock-graph guard with split/missing/ambiguous binding controls
  and LF/CRLF parsing. It permits future shared versions and unrelated writer
  versions elsewhere in the graph. Preserve the owner's other dependency
  updates; locked Rust compile and vector-PDF tests remain external checks.

## 2026-11-10 - Attribute The Separate Incomplete 7fa6b15a Routine Scan

- Record the two-commit routine scan through `7fa6b15a`: renderer 6/6,
  formatting/whitespace pass and no concrete regression. Broader Rust execution
  stopped during compilation for lack of disk space, not a proven code defect.
- Keep its two skipped CLI cases and ambiguous Python count separate from
  Glen's earlier completed same-source focused return; no duplicate totals,
  revoked earlier evidence or inferred acceptance of the newer `244ad139`.
  Retain run-owned/shared-cache cleanup boundaries and request effective-target/
  free-space preflight before the next authorized new-source verification.
  Documentation only; no source fix, build, push or repeated campaign.

## 2026-11-10 - Repair Source-Reviewed Exon-Locus Boundaries

- Address the owner's attributed source-only Claude review against `7fa6b15a`
  plus this thread's uncommitted extension; no runtime reproduction is claimed.
  Keep the unreleased v1 schemas/rule version, legacy gene-filtered semantics,
  dependency/lock state, scoring tuple/preferred flags and configured caps.
- Keep outside-window A/T attachments in data/off-axis text, require junctions
  for conditional strand support, preserve opposite-strand identical-chain
  competitors and classify full junction chains independently of deletion gaps
  and endpoints. Do not introduce overhang tolerance or a new biological claim.
- Cache competitor exon unions once per sample/model and report consumed work;
  distinguish unavailable exclusions, raw-only membership, declared-but-absent
  annotation/CDS, alternative UTR facts and unioned run counters. Retain bad-hash
  and absent-original refusal; de-duplicate genome tracks with all model keys.
- Add 13 core review regressions, three service regressions and stronger
  existing controls, including a realistic query-disjoint scale/chimera fixture.
  Replace the Python source grep with fixture behavior and make the actual CLI
  replay ingest LF/CRLF graphs and export a narrow-window JSON page. Rust/VM/
  actual-CLI/native execution and capacity measurement remain Glen/CI work;
  OD-L1 through OD-L4 stay pending beyond their documented defaults.

## 2026-11-09 - Add General Exon-Locus Pileups And Scored Alternatives

- Add versioned nested locus build/inspect/export actions to the existing
  authenticated read-end service. Keep genomic membership before gene filtering,
  every read once, both-strand annotation tracks, hypothesis geometry and stable
  IDs across explicit mature-transcript projections. No fixed gene/barcode logic.
- Retain all scored assignments/reasons/conflicts and rule/model bindings;
  splice/exon evidence outranks endpoints, shared overlaps stay ambiguous,
  BAM direction/uncalibrated A-T do not decide RNA origin. Missing annotation
  retains genomic evidence; changed bindings recompute, wrong hashes refuse.
- Reuse original-base, cancellation/approval, no-clobber, shared SVG/PNG/PDF
  scene and actual-layout pixel guards. Add bounded candidates/geometry/runs,
  per-sample input/locus/visible counters and synthetic Rust/process/VM controls.
- Prepare a read-only Claude critique prompt, without invoking Claude. Python
  source/fixture checks and rustfmt parsing are not Rust/runtime/native passes;
  those remain with Glen/CI. No push or local Rust build; release scope unchanged.

## 2026-11-09 - Record Glen's Scoped Oriented-Pileup Pass

- Attribute the `7fa6b15a` isolated return: both locked checks, renderer 6/6,
  root plus real JS/Lua/MCP 47/47, source-matched CLI and rehearsal 8/8 with
  both actual-process cases and zero skips. Record the reported binary hash;
  independently confirm only the local lockfile hash, not an absent raw archive.
- Read existing CI `42648565446`: Windows/headless/release safety pass, macOS
  still runs, full Linux and optional audit/GUI jobs skip. Native GUI is not_run;
  no final overall/platform/package/scientific verdict or release approval.
- Close the fulfilled execution request without repeating completed campaigns.
  Keep the later exon-locus/common-genome-track/scored-Assignments proposal
  separate from the completed contract; its expanded prompt/tests 11-21 are
  now retrieved over normal HTTPS and hash-verified (`d72152e0...d79df6d`).
  Record a minimal draft plan, not implementation or a new release gate;
  no TP73-specific code, changed scoring rules or allowlist bypass.
  Documentation only; no Rust, push, dispatch or new product implementation.

## 2026-11-09 - Add Oriented Original-Read Pileups And Literal A/T Evidence

- Extend the existing read-end service with optional hash-bound original bases
  and explicit saved-analysis/unit/QNAME/full-axis checks. No implicit FASTQ
  join or reconstruction of missing hard clips from SAM/reference bases.
- Emit v2 pileups with conservative v1 reading, stable unit keys, original
  literal A/T/query coordinates, terminal/internal runs (60/10 defaults), covered
  intervals, retained alternatives and unfiltered nonadditive unit counters.
  UTR/censoring and coverage denominators remain unchanged.
- Share mRNA-direction groups/dividers, magenta A/turquoise T, hollow unaligned
  glyphs and wrapped heights across native lanes and all five exports. Preserve
  approval, cancellation/input protection, no-clobber and actual pixel guards.
- Add 18 Rust regressions, update typed discovery and strengthen actual JS/Lua/MCP/conversion fixtures and
  provide a synthetic plus/minus actual-CLI replay. Nine Python fixture/source
  checks pass; two real-process cases skip without a source-matched binary. Rust, native,
  Windows and scientific acceptance remain external. No local Rust or push.

## 2026-11-09 - Record Pixel-Guard Acceptance And Bound The Release Inventory

- Verify Glen's `01d42b71` archive and all 17 manifest entries. Raw logs pass
  renderer 4/4, budget 2/2, actual small PNG/PDF conversion 1/1 and locked
  test-target check, with zero failures/skips. Retain the prior PDF visual
  reference at `1c4a4a5a`; do not relabel it as a newly retained artifact.
- Read existing same-source CI run `42614359386`: Windows/full suite, full
  Linux/full suite, headless, release safety and aggregate pass; macOS and
  optional GUI/scroll/audit jobs skipped. The always-on Windows traversal
  fixture is covered by that full-suite pass, not a new native GUI verdict.
- Close only the focused development retry, not the unselected .13 ledger.
  Record available platform evidence and the remaining candidate, macOS,
  package/container, functional/readiness and owner-approval requirements.
  No local Rust, repeated campaign, freeze, push, dispatch, build or publication.

## 2026-11-09 - Enforce Read-End Pixel Limits Against Actual Wrapped Layout

- Verify Glen's `a5496266` focused archive and all seven manifest entries;
  preserve renderer 3/3 and bio policy 5/5/full 54-test passes at that source.
  The source scan's separate GitHub query was incomplete, not CI acceptance.
- Replace the stale 54-pixel row estimate with public dimensions from the same
  checked layout used for SVG. Include wrapped header/title/legend and lanes;
  reject height/multiplication overflow and PNG/PDF above 32,000,000 pixels
  before SVG serialization/conversion/publication. Preserve SVG/JSON/TSV-only
  output, byte caps, normal-page layout and scientific/report contracts.
- Add renderer height overflow and dimension-equality controls, service exact
  boundary/overflow and header/lane underestimation refusals, and actual small
  PNG-height comparison. No oversized raster is allocated by those regressions.
  Rust/runtime execution remains with Glen/CI; no local Rust build, push,
  dependency change, private analysis or scientific approval is claimed.

## 2026-11-08 - Preserve Raw Traversal In The Windows Specificity-Bundle Fixture

- Repair the reported Windows full-suite failure at `1c4a4a5a`: chained
  `PathBuf::join` on a canonical verbatim path can remove `..` before the test
  calls the destination validator. Construct the raw spelling with the native
  separator, assert its traversal component survives, and require the exact
  unsafe-path refusal plus absent output and unchanged foreign evidence.
- Keep rollback, no-overwrite and production path validation unchanged. This
  test-only repair still requires the focused Rust rerun on native Windows;
  no local Rust build/test, push or scientific acceptance is claimed.

## 2026-11-08 - Permit Compatible Bio Updates Without Changing The Locked Graph

- Change only `workspace.dependencies.bio` from `=4.*` to `4.2.2`, allowing
  compatible stable 4.x updates when explicitly updating the lockfile. Preserve
  every other manifest setting/pin and the exact current `Cargo.lock` bytes.
- Give only bio a narrow bare/caret stable-release policy guard with a compatible
  locked release. Retain the other seven exact-pin guards. Add positive future
  patch/minor controls, lower/next-major/prerelease/unlocked and wildcard/exact/
  open-range refusals, and actual-manifest LF/CRLF checks.
- Record root ownership, deliberate `cargo update -p bio` and `--locked` CI in
  decisions/testing and the Glen handoff. This changes no dependency resolution,
  Rust minimum or scientific/runtime verdict. No local Cargo build/update,
  push, dispatch or publication.
- Verification: five dependency-policy tests and all 54 offline release-policy
  tests pass (the five are included). Structured TOML comparison confirms the
  single bio change; raw lockfile comparison and SHA-256 confirm unchanged bytes.

## 2026-11-08 - Record Linux Selection/Export Passes And Guard The Layout Test Parser

- Verify Glen's `1c4a4a5a` archive hash and all 81 manifest entries. Retain the
  real-samtools 9/9 selection pass, overlapping exact BAM/CRAM/FAI controls and
  actual CLI/export 1/1 with complete bounded SVG/PNG/PDF, no-clobber and no
  project state. The raw version bytes confirm non-UTF-8 compiler flags.
- Keep the renderer's 2/3 result red at that source: `y="` matched inside
  `font-family="` in the numeric test helper. Preserve the existing test-only
  separator repair and add explicit `data-x`/`data-y` negative controls without
  weakening any layout assertion or changing product rendering/selection.
- Narrow Glen's retry to the three renderer tests only. Native GUI/scrolling,
  Windows, normal CI and scientific acceptance stay separate. Existing owner/
  Claude supervisor-test edits are preserved; Codex ran no local Rust or push.

## 2026-11-08 - Run Wrapped Pileup And Selection Repairs On macOS

- Compile `1c4a4a5a` on macOS arm64 and run the changed renderer, selection and
  supervisor scopes plus the actual-CLI rehearsal; see the
  [handoff counts](glen_next_verification_handoff.md#local-macos-check-at-1c4a4a5a-2026-11-08).
- Fix two test-only defects: the renderer layout test's attribute parser matched
  `y="` inside `font-family="`, and the supervisor fixture's 5 s default timeout
  was shorter than the changed stub's first launch. No production code changed.
  Real BAM/CRAM, raster review and native lane heights remain open.

## 2026-11-08 - Retain Glen's Read-End Passes And Repair Diagnostic/Text Boundaries

- Verify Glen's `7c5214ec` archive, its 100-entry manifest and 38-entry tutorial
  submanifest. Preserve Linux generation, generated-tree parity, default/headless,
  read-end/service/VM/MCP/CLI passes at their actual source; the existing local
  canonical matrix patch is byte-identical. See the active Glen handoff.
- Localize the real BAM attempt's UTF-8 failure to `samtools --version` stdout,
  not binary alignment decoding. Preserve invalid diagnostic bytes with explicit
  reversible ASCII escapes, keep valid UTF-8 unchanged and retain strict SAM/
  CRAM-header decoding. Add native-stub and tool-metadata regressions. Preserve
  the owner's existing synthetic FASTA cap and native-stub timeout repairs.
- Wrap complete pileup text with deterministic glyph advances and grow SVG/
  native lane heights without changing scientific values, JSON/TSV or geometry.
  Add layout bounds/text-preservation and actual-CLI export assertions. Existing
  raster/output limits remain; native usability and real-tool acceptance stay
  open. Six scoped Python/source/checkout checks pass; the actual-CLI replay is
  skipped. No local Rust build/test, private analysis or publication by Codex.

## 2026-11-08 - Run Repaired Read-End Source On macOS And Regenerate Parity

- Compile all targets of `7c5214ec` on macOS arm64 with the committed lockfile
  and run the read-end, selection, supervisor, VM/MCP, glossary, renderer and
  parity scopes plus the actual CLI rehearsal; see the
  [handoff counts](glen_next_verification_handoff.md#local-macos-execution-2026-11-08).
- Fix two selection-test defects: the synthetic stub's 2 s timeout was shorter
  than its first launch, and a 1 KiB hash cap refused the 2016-byte FASTA.
  No production code or contract changed.
- Regenerate `docs/gui_cli_mcp_parity.md` with the canonical generator (two new
  read-end rows and counts). Linux/Windows CI, real samtools and native GUI
  acceptance remain open.

## 2026-11-08 - Record Read-End Generator Compile Failure And Existing Repair

- Verify Glen's `1d5eed33` archive hash and all 11 manifest entries; the separate
  report is byte-identical. The first canonical generator build exits 101 with
  nine diagnostics across three causes; its empty matrix diff is not freshness
  evidence, and all downstream runtime/native gates remain not_run.
- Record the owner's existing `6adee466` ("Claude fixing build failures"):
  explicit GUI helper import, typed coverage accumulator, borrowed-identity
  clones for publication and unused-import removal. No duplicate source repair
  or local Rust execution; successful compilation remains unverified.
- Update the integration ledger and Glen retry order: default-feature canonical
  generation first on the repaired pushed source, then only the still-open
  parity/read-end checks. Preserve completed unrelated campaigns and separate
  Windows/native/real-tool acceptance.

## 2026-11-08 - Honor Safe-Lock SCAD Corner Radius And Label Depth

- Correct only the floor-/collar-seated Safe-Lock SCAD bodies to use the
  declared 2-mm corner radius and 6-mm label-pocket depth. Keep D1's low-Y
  edge, existing X placement, 0.8-mm recess, bore positions and 2-mm floor.
  Safe-Lock solid/source bytes intentionally change; other templates, tube
  models, equipment-v1 records/hash pins and profile derivation do not.
- Add two Rust export-operation regressions for both support modes, minimal
  and compact grids, project-state preservation and unrelated legacy branches.
  They are authored/formatted but not run locally; Cargo check and actual new
  CLI/MCP output remain external under the standing no-local-Rust restriction.
- Add source/newline, four pre-fix byte-pin and native mesh-section checks.
  The latter verify corner arcs, all bores, pocket bounds, floor, D1 and a
  changed-parameter control without duplicating the Rust solid implementation.
  Correct the new test's initial ideal-circle assumption using the fixed
  56-gon apothem bound plus SVG rounding, not an adaptive tolerance.
- The full local Python/OpenSCAD labware suite passes 14/14 with no skips;
  retain the previous 2026-11-07 inspection/hashes as historical pre-fix
  evidence. No Rust build, installation, fixture publication or physical-fit
  claim. See the [scoped correction ledger](robotic_wetlab_simulation_plan.md#safe-lock-geometry-correction-2026-11-08).

## 2026-11-08 - Add Reviewed Native Read-End Pileup And Synthetic 07.01 Route

- Add an initially unbound Read ends / pileup tab to the existing RNA panel.
  Reviewed typed source/gene/transcript/sample bindings, separate view channels,
  explicit engine sort/filter/paging, persistent original denominators and
  virtualized shared-renderer sublanes keep interpretation outside the GUI.
  Use existing managed admission/cancellation/receipts; retain the original
  pileup binding after export and key previews by both report and view hashes.
- Add cooperative pure-work hooks and preserve cancellation/control diagnostics
  through the configured reader. Bound JSON serialization and aggregate parsed
  input admission; PNG/PDF calls remain bounded but are not preempted internally.
  Root service returns the exact published completion's raw file binding.
- Migrate tutorial 07.01 to begin with the general synthetic saved-input route;
  retain older batch mapping and explicitly historical Python-oracle/ranking
  material, without relabelling captures or changing Python biology.
  Regenerate catalog with the existing canonical generator at `2d2b8b42`, whose
  generator sources are unchanged. Catalog/manifest checks: 70 entries/30 chapters.
  This does not execute or certify the new Rust registry/core.
- Author three GUI, one virtualized-renderer, one cooperative-core and three
  actual JS/Lua/MCP boundary regressions; all Rust/VM/native checks remain unrun
  locally. Five Python rehearsal/source checks pass; actual CLI replay is skipped
  without an explicitly provided binary. Canonical Rust parity regeneration is
  still external; no full green integration or biological verdict is claimed.

## 2026-11-08 - Connect Authenticated Read-End Services And Exports

- Add one shared typed `RnaReadEnds` operation and `rna-reads read-ends` route
  for build, saved inspection, JSON/TSV/SVG/PNG/PDF export, configured indexed
  selection and exact-request cancellation. Preserve request-aware approval,
  project-free managed work, retained completions after late cancellation and
  existing generic MCP/JS/Lua/Python/nested-agent boundaries.
- Authenticate completed S2.3 result/artifact bindings and actual normalized
  annotation/model files before pure interpretation. Saved pileup inspection
  never reopens original alignments/models. Reuse the S2.3 owned-artifact,
  report-last no-clobber publisher; reject externally fabricated claims of
  GENtle-executed selection on the old direct-SAM route.
- Author six service and two managed-policy Rust tests plus an opt-in actual
  CLI synthetic rehearsal. Local Python: three fixture/source checks pass, one
  binary-dependent replay skipped. Rust, VM, MCP runtime and native checks are
  unrun. Maturity sidecars were regenerated canonically; glossary is the
  authoritative hand-authored source, not a hand-edited generated projection.
- Canonical parity generation needs the updated Rust registry. It was **not**
  replaced by a hand-edited matrix or a stale binary: external generation and
  freshness execution remain pending, so this integration is not CI acceptance.

## 2026-11-08 - Bound Explicit Local Indexed Alignment Selection

- Consolidate the metadata-probe and DuckDB subprocess loops into one direct-child
  supervisor with capped capture/staged stdout, timeout, cancellation, reaping
  and closed/synced output handles. Metadata stdout now has an explicit 512 MiB
  cap; DuckDB retains its capped/truncation semantics. This is not a hostile
  process-tree sandbox or a guarantee against stalled kernel/filesystem calls.
- Add explicitly configured local samtools region selection through BED/indexed
  iteration and the existing strict SAM decoder. Bind executable/version/argv,
  index/dictionary and emitted header/output; whole alignment SHA verification
  requires an explicit full pass. Index pairing remains a producer declaration,
  plus size/mtime/hash and tool-warning refusal, not a full index correctness proof.
- CRAM requires bound FASTA/FAI, dictionary agreement and private local-only
  REF_PATH/REF_CACHE. Reject alternate header UR locations before slice decoding;
  no default remote reference lookup, implicit executable discovery or read filter.
  Region QNAME+RG groups retain incomplete search/views and per-SAM identity.
  The new executed-selection receipt does not reinterpret declared BamConversion.
- Authored four supervisor and six portable/one Unix selection tests, including
  an opt-in real samtools BAM/CRAM test. None compiled/run locally. No private
  data, BLAST/reference preparation or existing-reader campaign was repeated.

## 2026-11-08 - Add Saved Read-End Pileup And Explicit Views

- Added per-declared-unit lane groups with stacked optimal hypotheses, saved
  rows/candidate provenance, separate N/other-gap/segment connectors and
  off-axis clip/composition/tail evidence. Selected model geometry is checked
  against normalized annotation even when no read nominates that transcript.
- Explicit enumerated sorts/filters and whole-unit paging retain both original
  denominators; sublane budgets refuse with required counts, never sample.
  Headless SVG uses the shared transcript-direction frame. JSON/TSV retain
  identical lane evidence; optional intron compression is not implemented.
- Six root and one renderer Rust regressions are authored but unrun. Local
  rustfmt parsing and Python/document checks are not Rust/runtime acceptance.
  Authenticated service, exports and native GUI are later integration steps.

## 2026-11-08 - Add Saved Read-End Coverage And Separate Evidence Contracts

- Add pure `gentle.rna_read_end_coverage.v1` composition with explicit source,
  sample/gene bindings, per-analysis deduplication, denominators/exclusions,
  compatibility classes, missing reasons and exact-only quantiles. Conditional
  min/max interval coverage retains hypotheses without fractional assignment.
- Add the separate composition schema with explicit unavailable/no-bound-basecall
  result (OD2), and configured raw-signal tail import validation (OD3). Retain QC,
  caller/kit/basecaller/parameter/manifest provenance; never substitute basecalls
  for physical estimates or change UTR statuses.
- Author eight Rust regressions, uncompiled/unrun locally. No file authentication,
  commands, GUI, new dependency, implicit thresholds or private-data replay.

## 2026-11-08 - Refine The Shared Read-End Core For Pileups

- Require parsed normalized annotation in the pure core and compare used model
  contig, strand, exons and gene membership, not only copied digest strings.
  The service still owns raw artifact authentication; no old SAM wire changes.
- Retain every optimal hypothesis/candidate projection, saved relations,
  transcript intervals and both end metrics. Derive collapsed unit results
  from these records; separate annotation genes from complete-model genes.
- Add additive clip lengths/kinds without reinterpreting censoring, and one
  shared eligibility constant. Keep unknown/missing models and all alternatives.
- Author 20 Rust tests (unrun), retaining 31 shared literal geometry cases and
  adding six soft/hard/mixed/unknown/reverse/minus clip controls. Python checks
  exercise the unchanged projector under LF/CRLF; Rust acceptance stays external.
  No adapter, coverage, private-data processing, push or local Rust build.

## 2026-11-08 - Reconcile The Read-End Pileup Integration Plan

- Fold the owner-supplied Claude review into the [seven-step ledger](rna_read_end_integration_plan.md): annotation geometry, uncollapsed projections, additive clips, required pileup and explicitly configured bounded ingress.
- Confirm that SAM annotation binding hashes identify normalized annotation bytes.
  Record OD1-OD6 defaults and later owner decisions without changing censoring,
  old wires, Python behavior or private evidence. Implementation/acceptance stays
  separately tracked per step; no local Rust build, push, dispatch or tag.

## 2026-11-08 - Add The Pure Shared V2 UTR Core

- Implement only step 1 of the general UTR/coverage/Poly(A) plan: pure bounded
  `observed_transcript_structures::read_ends` over existing SAM assessments and
  strict V2 models, with no genes, barcodes or sample defaults. Reuse the shared
  coordinate transform; retain source/unit bindings and candidate/path ambiguity.
- Keep original CDS and explicit stop intervals separate, including split minus
  stops. Typed observed/censored/missing metrics preserve anchors, true zeros and
  lower bounds. Refuse malformed identities, cross-unit/nonoptimal path links,
  invalid axes and exhausted budgets without publishing partial output.
- Add 17 Rust regressions plus a provenance-documented 31-case synthetic corpus
  shared with the unchanged Python projector, including LF/CRLF checks. Rust
  compilation/execution remains unverified under the no-local-Rust restriction;
  the [Glen handoff](glen_next_verification_handoff.md#shared-utr-core-step-1-2026-11-08)
  requests focused external checks without repeating completed data campaigns.
- Existing Python outputs/v1 reading and S0/S1/S2 wires are unchanged. The new
  Rust entry accepts V2 only and is not a file-authentication service, registered
  operation or frozen result schema. No new adapter, coverage, Poly(A), indexed
  input, export, dependency, private-data run, push or scientific claim is added.
- Local verification: 50 Python read-end tests plus 19 documentation/checkout
  tests pass; scoped formatting, documentation status and whitespace pass.
  These are authoring-diff checks, not Rust/VM/native or biological acceptance.

## 2026-11-08 - Record Glen's Focused Linux Containment Verification

- Admit the manifest-sealed return for exact `1cf7e120`: nine new containment
  tests and six unchanged preservation/control tests pass on Linux, with zero
  failures/skips. Raw commands, streams and exit codes support all 15 passes.
- Verify all 35 listed file hashes, separate/archive report identity, the
  committed lockfile hash and changed-Rust-path fingerprint. Retain archive and
  manifest identities in the [handoff](glen_next_verification_handoff.md#glen-linux-return-received-2026-11-08).
  The binary hash is a retained receipt, not a locally rehashed binary.
- Close only this focused Linux request, retaining the original authored/unrun
  history. Windows, GUI, full-suite, later-source and biological acceptance are
  separate; the new indexed RNA/UTR/Poly(A) work is not implemented by this pass.
  No production source, original evidence, local Rust, push or dispatch changes.

## 2026-11-07 - Inspect The Safe-Lock Pilot With Native OpenSCAD

- Fast-forward the workbranch to local main, finally `1cf7e120`, and inspect
  the fixed 4x6 rack plus independent 1.5 ml reference tube with installed
  OpenSCAD 2026.04.04 / Manifold on macOS arm64. Reuse the CLI at embedded
  source `89df315a`, with unchanged exporter/profile sources; no Rust build
  or new-main test pass is claimed. No installation or exporter change.
- Native meshes, three rendered views and seven mesh sections confirm outer
  bounds, 24 bore centers/diameters, the 2 mm floor and retained D1 orientation.
  Repeated real-CLI exports match bytes and preserve the synthetic project.
- Record two existing discrepancies, without changing legacy geometry:
  `corner_radius=2` is unused and corners are square; declared label depth
  `6` is unused while the pocket spans `8.4` mm. Native rendering passes,
  not full scalar/solid conformance. Carry resolution as a separate scope.
- Link the original pre-commit pilot receipt to delivery commit `88cf72b6`
  without relabelling the historical execution as a later rerun. Retain local
  temporary evidence and explicit native-platform/physical/scientific limits
  in the [inspection receipt](robotic_wetlab_simulation_plan.md#native-openscad-inspection-2026-11-07).

## 2026-11-07 - Preserve Containment Conflicts And Selected-Gene Relation Scope

- Correct shared observed-structure reconciliation: a shorter skip chain is not
  contained when any same-record observation of it has a supported genomic block
  overlapping a missing longer-chain skip. Earlier `ContainedPartial` labels in
  those conflict cases were wrong; they now become `Alternatives`. Keep both
  physical chains possible and the existing definite-support intersection.
- Keep record-local block witnesses outside `CoreFamily`, including nonoptimal
  witnesses of an already-possible chain. Use genomic half-open intervals and
  the existing total-work budget; touching ends and unsupported deletion gaps
  remain valid partials. No new schema, chain digest, DAG/path-count policy,
  unspliced-conflict rule or Phase 2 behavior/bytes change is introduced.
- Clarify junction-relation labels as relative to the selected gene's models in
  each source, with off-gene evidence left to the separate junction assessment.
  Correct stale rendering guidance: observed lanes derive from saved reports,
  with a future public render/lane seam instead of the project/symbol builder.
- Author nine inline synthetic regressions: eight shared-kernel cases and one
  two-row SAM-unit case. They are **not run locally**, and no Cargo check or
  Rust build is run, following the supplied review's execution restriction.
  Queue execution/preservation checks in the [existing consolidated handoff](glen_next_verification_handoff.md#observed-structure-containment-conflict-2026-11-07).
- Rebase fast-forwards to local main `6c1edcf3e4bf0e765f755e5b0cf5b64866925b25`,
  which already contains the two RT-primer commits. Fetched `origin/main` is
  `2d2b8b42e3610ef1874f63057b24b92f520a4e04`; reviewed core/comparison/DAG
  symbols are unchanged from `e4bc7386`. Preserve the 400-line roadmap with one
  existing list item reflowed solely to make room for the owner-decision line.
  No private evidence, provider/Claude call, push or dispatch is performed.
- Documentation-status, scoped rustfmt, static scope and whitespace checks pass.
  Session-close reports four OK, two expected worktree/plan-fidelity reminders,
  zero failures; compilation/runtime verification remains with Glen/CI.

## 2026-11-07 - Retain Glen's Reported 15/16 Panel Outcome

- Record the owner-relayed 80-gene regular-cDNA audit at `7f667f4d`: no gene
  passes the prespecified exact-count/censoring gate; no threshold was relaxed.
  Preserve reported counts/read-length differences and the separate weak A/T
  signal as attributed results, not independently checked biological evidence.
- Correct the active handoff: the initial analysis is already completed.
  After the focused ranking repair check, validate only retained projection
  tables with `2d2b8b42`; valid-data scoring is unchanged. Do not repeat BAM/
  FASTQ/model/projection campaigns or relabel historical outputs with a new SHA.
- Clarify the per-gene observed-plus-censored gate denominator versus all-row
  percentages. Keep the run adapter, cohort scope and missing provenance
  explicit; scalable complete intake, calibrated poly(A), other contrasts and
  scientific acceptance remain separate. No private data, thresholds, runtime
  code, local Rust, push or dispatch changed.
- Documentation-only checks: 19 status/contract tests, manual inventory and
  whitespace checks pass; roadmap remains 400 lines. Existing owner changes
  to `Cargo.toml`, `paper` and private/untracked files are left untouched.

## 2026-11-07 - Reject Malformed Detailed RNA Projection Values

- Repair Glen's reproduced `missing/17` and blank `right_censored` admissions
  in the one shared gene-ranking reader. Validate status/value before gene
  filtering and counts: observed/censored values must be nonnegative integers;
  missing values must be empty. Both ordinary and explicit-contrast rankings
  refuse invalid files before output creation instead of changing eligibility.
- Add two refusal regressions across LF/CRLF, quoted/Unicode paths and missing/
  ambiguous genes, plus a literal valid-zero/count/median control. Preserve
  source bytes, censored lower bounds and all existing ranking thresholds.
  Clarify detailed-table versus four-column comparator policy and update the
  bounded Glen handoff; no real inputs are cleaned or analyzed.
- Retain Glen's 45/45 RNA and 1/1 Linux Rust-freshness pass at `7f667f4d` as
  historical source-bound evidence, not acceptance of this later repair.
  No local Rust, matrix regeneration, push, dispatch or biological approval.
- Local repair checks: 48 read-end and 20 documentation/checkout tests pass
  on macOS arm64 / Python 3.15.0, no skips. Valid generated tutorial bytes,
  manual/status, whitespace and the 400-line roadmap contract are preserved.

## 2026-11-06 - Import Glen's Canonical Panel-Parity Repair

- Apply Glen / smoe-bot's original generated patch to
  `docs/gui_cli_mcp_parity.md` unchanged: 17 insertions / 5 deletions, four
  glossary commands, four operations, four MCP tools and adapter totals.
  The 299,119-byte file matches SHA-256
  `03b3bd99e1342409fd6a4a0130f20355d25bd96fcf1b88de45053fdb1e728c55`.
- Verify all 13 compact-handoff manifest entries and unchanged generator/
  registry inputs from `27a8de33` through `34660ecf`. Retain Glen's raw
  generator/check success and 29+1 post-generation Linux parity passes;
  attribute broader panel/protocol/example results to his supplied report.
- Close the generated-file request, not integrated Windows/CI, real-reference
  or scientific acceptance. Preserve the earlier red clean-source result and
  wait for normal CI rather than repeating completed Linux/BLAST campaigns.
  No manual matrix reconstruction, guard weakening, local Rust, push or dispatch.
- Import checks: 37 Python metadata/documentation/checkout tests pass, including
  exact matrix bytes under LF/CRLF policy; manual/status and whitespace checks
  pass. Roadmap remains 400 lines. Rust freshness on integrated main remains CI work.

## 2026-11-06 - Record Glen's Confirmed Panel-Parity Projection Failure

- Attribute the 14 targeted Python passes and 0/1 headless parity-freshness
  failure to Glen's exact `27a8de33` scan. Keep the known stale generated
  matrix open; neither this record nor the UTR merge establishes its repair.
- Confirm unchanged generator/registry inputs through `56fe826b`. Request
  only Glen's canonical generated Markdown/patch and focused receipt; the
  local docs binary is older (`f3d8f86f`) and cannot certify the new operations.
  No manual matrix edits, guard weakening, local Rust, push or dispatch.

## 2026-11-06 - Integrate Glen's Repaired Standalone UTR Stack

- Merge Glen / smoe-bot's three original commits through `3ff28802` with
  repair `cf4f59d3`, preserving attribution and the newer main primer/reader
  records. Reconcile only the changelog and verification-handoff conflicts.
- The merged working tree passes 45 read-end, 87 documentation/checkout and
  51 release-helper Python tests (183 total, zero skips), plus manual/status
  and whitespace checks. The roadmap remains 400 lines. No Rust code,
  dependency, comparator or historical evidence is changed by this merge.
- Native Windows, canonical Rust tutorial/parity checks, real annotation and
  biological/release acceptance remain separate. No local Rust build/test,
  push, workflow dispatch or private sequencing analysis is performed.

## 2026-11-05 - Add Standalone Multi-Reference Specificity For Synthetic Panels

- Prepare one existing all-assay handoff per available reference and import one
  complete external command inventory atomically. Verify exact design/source,
  oligos, geometry, commands, retained bytes and limits before storing immutable
  per-assay evidence. Partial runs never activate a selection or alter readiness.
- Add shared CLI/shell and confirmed MCP routes, historical show/list and generic
  scripting operation access. No new GUI, BLAST execution or scoring rules.
- Owner retained the draft admission ceilings for synthetic use after Glen's
  Linux reader verification at `e4bc7386`. Rust execution, canonical matrix
  generation/checking, native Windows and real-panel capacity remain unverified.

## 2026-11-05 - Retain Glen's Scoped Linux Reader And MCP Pass

- Retain Glen's original 6,219-byte report byte-identically at SHA-256
  `c8d83113058f4adfe31097db62bd361d9f2aee0d8bf57018afac353f6354f676`,
  with provenance, scoped LF policy and a real LF/CRLF checkout regression.
  Source/tree/lock identities match `e4bc7386`; raw sealed-bundle verification
  remains outstanding and execution results are explicitly attributed to Glen.
  Twenty documentation/checkout tests pass, including the scoped LF/CRLF case.
- Record the Linux default/headless checks, 9/2/10/5/13 focused groups,
  parity 28/28 and freshness 1/1, plus framed discovery of all four RT paths.
  All four ACTB/TP53 imports now complete and reopen, unlike the older timeouts.
  Close only the scoped Linux reader/import and queued MCP/parity requests.
- Keep same-source tracing equivalence distinct from absent real old/new
  reports; retain TP53 deadline headroom, increased observed RSS and the
  non-counterbalanced timing boundary. Native Windows and scientific/release
  acceptance stay open. No reader code change, Rust execution, new replay,
  UTR integration, push or dispatch is performed here.

## 2026-11-05 - Repair Standalone UTR Projection Boundaries

- Repair the four independently reproduced boundaries in Glen / smoe-bot's
  UTR stack ending at `3ff28802`. Keep numeric censored bounds in detailed
  projections but leave the comparator's censored/missing cells blank; do not
  weaken the existing comparator or its refusal of insufficient exact evidence.
- Intersect candidates across each whole path before checking model availability;
  preserve absent candidates and unknown gene assignments. Require coding-side
  support at each connected boundary, retaining legitimate observed zero.
- V2 models retain original CDS and explicit stop intervals. Derive a shared
  boundary for separate/included/overlapping and exon-split stops on both
  strands. Partial, absent and legacy v1 stop evidence stays unknown; invalid
  complete stops are refused. No inferred `+3`, provider/barcode/gene hardcode,
  aligner work or scientific acceptance.
- Add synthetic regressions and real Python preparer/projector/comparator CLI
  replay under LF/CRLF and spaced/apostrophe/Unicode paths, scoped tutorial
  byte policies and checkout/regeneration tests. Expand the existing fast
  Python CI scope and wire the same scope into normal Windows CI. Correct the
  directly affected comparator argument example; update model guidance and
  Glen's bounded handoff. No local Rust, push, dispatch or private-data run.
- Authoring: 45 focused Python tests, 86 documentation/checkout tests and
  51 release-candidate helpers pass on macOS arm64 / Python 3.15.0, zero skips.
  Native Windows and real frozen-annotation/biological acceptance remain open;
  results are worktree-bound, not acceptance of an integrated main revision.

## 2026-11-05 - Add Transcript-Bound RNA Read-End Projection And Gene Ranking

- Add a standalone GTF-to-model preparer and downstream projector for completed
  observed-SAM evidence. Bind assembly, reference FASTA and annotation digests;
  project exon blocks in transcript orientation; require explicit CDS-boundary
  anchors; retain clipped ends as right-censored and incompatible/ambiguous
  geometry as missing rather than zero.
- Emit comparator-ready whole-read, 5′-UTR and 3′-UTR metrics plus detailed
  transcript/gene rows. Add focus-sample gene ranking based on the median of
  sample-level median differences, with minimum-depth and censoring gates so
  individual reads are not presented as biological replicates.
- Add an explicit contrast-sheet path for the actual six-barcode design:
  SK-MEL-28 is barcodes 13/15/17 and WM793 is 14/16/18; barcode16 versus 15 is
  the primary regular-cDNA comparison, while enriched pairs 14/13 and 18/17
  remain separate directional counterchecks and are never pooled into the
  primary ranking.
- Extend tutorial 07.01 with two deterministic SVG teaching figures and a
  six-sample synthetic replay. Keep the TP73–MDM2/MDM4 motivation explicit but
  make no causal, polyadenylation-site, molecule-completeness or real-sample
  claim. This first slice is a standalone analysis utility, not an engine/MCP
  route or GUI.
- Focused Python verification covers plus/minus strand, CDS anchoring, clipping,
  transcript ambiguity, GTF coordinates, per-sample ranking and censoring;
  private sequencing inputs and biological acceptance are not run.

## 2026-11-05 - Reuse Parsed Reference Indexes Within Specificity Interpretation

- Add an interpretation-local prepared reader shared by both primer directions
  and subject-window fallbacks. Reuse only parsed FASTA indexes; retain fresh
  resource resolution, manifest/file checks, FASTA reads, terminal evidence and
  outer reference validation. No global/window/negative cache, annotation reuse,
  hit truncation, schema or biological-policy change.
- Bind manifest/index content, check changed metadata and rehash before returning
  the child report. Refuse stale reused data, including equal-size/restored-mtime
  index edits, without upgrading incomplete evidence or changing ordinary
  unavailable-resource warnings/fallbacks. Keep public uncached readers intact.
- Add eleven synthetic Rust regressions for uncached/cached equivalence,
  deterministic parse counts, aliases, missing/corrupt/stale resources,
  LF/CRLF, quoted/Unicode paths and handle closure. Add five offline wiring
  guards with negative controls to existing non-Rust CI, and update the focused
  Glen handoff and reference contract. Rust/native/performance verification
  remains pending; no local Rust build/test, real replay, push or dispatch.
- Authoring checks: 41 offline source/metadata/documentation tests passed, zero
  skips; scoped rustfmt, parent-module parsing, manual/status and whitespace
  checks pass. All eleven new Rust tests remain unexecuted locally.

## 2026-11-05 - Record Post-BLAST Phase Attribution At dfca3261

- Verify Glen's 17,854-byte evidence archive, all 82 manifest entries and the
  byte-identical published report. Retain 28 focused Rust passes and locked
  Cargo check at their actual Linux source/toolchain, not later MCP changes.
- Close only the phase-attribution diagnostic: both real imports stop inside
  `forward_hits`, with earlier full annotation decodes and alias construction
  measured separately. Keep all four timeouts, unfinished spans and timing-
  origin limits explicit; no speedup, CPU-stack or specificity pass is claimed.
- Record repeated prepared-window/index work as a source-level repair
  candidate, with scoped equivalence/staleness tests proposed before any new
  real replay. No production change, local Rust, BLAST/reference preparation,
  push, dispatch or six-gate acceptance is performed.

## 2026-11-04 - Advertise RT Capture Commands In MCP Discovery

- Add the four existing RT assessment/comparison/redesign and saved-junction
  command paths to the generic MCP `op` tool's `tools/list` metadata. Their
  glossary/registry entries already exist; the reported missing-registry error
  also matches adapter surfacing and arose from the absent discovery paths.
- Keep the existing registry, parity assertions, request schemas, operation
  execution and approval rules unchanged. Add an actual-tools/list Rust
  regression and an offline source guard for every declared `mcp-op` path;
  the source guard first reproduced exactly these four omissions.
- No matrix/maturity regeneration, new tool or biological logic is required.
  Rust/runtime verification remains pending with Glen/CI; no local Rust build,
  push or dispatch is performed.
- Authoring checks: 36 offline metadata/documentation tests passed, zero skips;
  manual/status, scoped regression formatting and whitespace checks passed.
  The Rust tools/list integration regression remains unrun locally.

## 2026-11-04 - Record Focused Native Windows Comparator Verification

- Record Glen's 16/16 native Windows x64 / NTFS / Python 3.15.2 comparator
  tests at `108cc5e5`, zero failures or skips, including both symlink cases.
  Independently inspect the successful run's explicit candidate checkout and
  immutable environment/test receipts; no comparator or Rust rerun here.
- Close the scoped Windows request in the handoff and update its roadmap/manual
  status. Distinguish Git's LF receipt copies from the manifest's CRLF hashes;
  both original hashes match explicit CRLF reconstruction. No claim of raw
  Actions-artifact revalidation, GUI/package or biological acceptance follows.
  Transcript-aware UTR extraction remains separately unimplemented.

## 2026-11-04 - Implement The Test-Only OpenSCAD Emitter Pilot

- Add one fixed, unoccupied, unblocked 4x6 Safe-Lock floor-seated rack
  regression using the existing export operation and temporary outputs only.
  Check all nine scalar declarations, 24 row-major hole translations, fixed
  literals, separately bounded spec comparisons and byte-identical repeats.
  Reuse the existing tube tests; add no runtime schema, route, exporter or CAD
  execution. Preserve production geometry and legacy publication behavior.
- Record the owner's limited D1 approval to retain the row-A / label-strip-edge
  orientation; later deck mapping and D2 file-mode policy remain separate.
- Locked/offline headless verification on macOS arm64 passes the new case,
  43 selected engine regressions and four unchanged render-labware tests
  (filters overlap), plus Cargo check. Scoped formatting/documentation and
  whitespace checks pass; existing dead-code/linker warnings remain. See the
  [source-bound receipt](robotic_wetlab_simulation_plan.md#test-only-emitter-pilot-2026-11-04).
  Native CAD, Windows, default-feature/GUI, full-workspace and physical/scientific
  acceptance were not run or inferred.

## 2026-11-04 - Harden Glen's Read-End Metric Comparator

- Adapt the standalone utility and its two original tests from Glen /
  `smoe-bot` commit `a1cf936d`, without merging its parent branch or introducing
  a new engine/MCP capability. Transcript-aware UTR extraction stays separate.
- Preserve TSV newlines and reject ragged/malformed rows instead of joining
  multiline numbers or ignoring fields. Allow explicit observed zero while
  retaining blank censored/missing values. Add a generic, recorded per-metric
  positive-value option, without inferred barcode/gene/metric-name rules, and
  bound scalar values to the exact integer range used by the plotting output.
- Require a fresh directory under an existing parent. Close/sync private staging
  files before atomic no-clobber hard-link publication, JSON last. Preserve
  racing files/symlinks; failed runs may remain partial and require a fresh
  path, not automatic cleanup or retry. Unsupported hard links fail closed.
- Add synthetic real-process, quoting/LF-CRLF, censoring, publication-race,
  symlink, file-closure and failure regressions to the offline CI gate; document
  fixture provenance and remaining native Windows/filesystem limits. No private
  reads, new biological result, Rust build/test, push or CI dispatch is involved.
- Local macOS arm64 / Python 3.15.0 verification: 16 focused tests and 86 offline
  release/metadata/documentation checks passed, zero skips. At that authoring
  boundary native Windows and upstream extraction remained unverified; the
  later Windows-only result is recorded separately above.

## 2026-11-04 - Reconcile RT Capture Integration Metadata And Smoke Inputs

- Integrate `gentle_rs_3` through `be6de439`, retaining both branches' histories
  and main's tutorial/protein-length repairs. Regenerate the four maturity
  catalogs from the merged glossary without upgrading their evidence.
- Reconcile parity totals from 965 unique rows and verify their identities and
  ordering against merged glossary, operation and MCP declarations. Canonical
  Rust generator/freshness acceptance remains pending, not inferred from this
  source-level reconciliation.
- Supply the four new typed JSON command smokes through their existing
  discovery templates instead of `{}`. Keep strict parsers and full glossary
  checks unchanged; add focused typed-operation/read-only regression coverage
  and an offline source guard. This required merge adaptation changes no
  biological algorithm, request schema or execution permission.
- The interrupted Q-Q utility repair remains separate and unimplemented. No
  local Rust build/test, push or CI dispatch is performed for the merge.
- Merge checks: 37 offline metadata/documentation/LF-CRLF checks passed, zero
  skips; manual/status, scoped formatting and whitespace checks passed. Runtime
  verification remains external.

## 2026-11-04 - Retain Glen's Native Microarray Tutorial Evidence

- Port the microarray documentation from Glen / `smoe-bot` commit `37bc0cea`,
  preserving both raw PNGs and `evidence.json` byte-for-byte. Retain separate
  GUI and CLI producer identities; no current-main or cross-platform acceptance
  is inferred. Leave the parent native overview and CD44/TSS changes separate.
- Keep main's evidence-reading card, clarify the captured beta row versus the
  earlier 45-bp example, and explain Tracks/Array navigation after reopening.
  Reconcile the backlog contextually, retaining opaque/high-contrast teaching
  derivatives and genuine CEL/human interpretation as open work.
- Add archive/source projection checks and real LF/CRLF pixel/input regressions
  with missing-policy controls. Keep tutorial review status unreviewed and
  generated chapters unchanged. No Rust build/test, new capture, push or CI
  dispatch is performed.
- Offline validation selected 121 tests: 118 passed, three binary-dependent
  cases skipped. The visual-only gate, manual/status and whitespace checks pass;
  this is archive/documentation verification, not new native GUI acceptance.

## 2026-11-04 - Narrow The Equipment Conformance Proposal

- Split the robotics roadmap's first CAD-source gate from catalog expansion,
  simulator contracts/worlds and the later CUT&RUN benchmark. Propose one
  existing Safe-Lock floor-seated family, a 1.5 ml reference-tube visualization
  and the existing OpenSCAD-source backend; retain the carrier's joint 1.5/2.0 ml
  derivation inputs and preserve all shipped geometry and equipment-v1 bytes.
- Define exact-source versus numerical-replay verdicts and later receipt
  completeness, retry/idempotence and partial-run acceptance requirements.
  Keep D1/rights review explicit, D2 repository-wide, and unknown physical
  capabilities unavailable. Add a read-only Claude review prompt.
- Incorporate the owner-supplied source-only Claude review: make emission
  checks distinct from literal derivation oracles, document independent tube
  and rack checks and different blocked-position semantics, and pin the rack
  identity, empty blocked set and numerical tolerances. Reuse existing tube
  coverage and defer the proposed runtime report/schema; the new pilot is a
  test-only rack-emission regression with temporary outputs.
- This is a documentation-only proposal, not implementation, tool execution,
  review sign-off, simulator installation or physical/scientific acceptance.
  Manual/status and whitespace checks pass; Rust/CAD execution was not run and
  no local Claude invocation or new-source runtime acceptance is claimed.

## 2026-11-04 - Clarify Tutorial Views And Protein-Length Provenance

- Respond to the available portion of Glen's overnight tutorial review:
  distinguish CD44's current native tables from its separately exported SVG,
  add readable product/coordinate checkpoints and a microarray evidence card,
  and replace 08.02's machine-local backbone link with a checkout-relative link.
- Remove the current protein table's external/legacy expected-length fallback
  from `derived aa`. Missing derivations remain unavailable; reference lengths
  retain their separate source/expectation label. Engine translation, comparison
  records, SVG geometry and scientific verdicts are unchanged.
- Add source/teaching guards and four synthetic Rust regressions, including a
  bounded semantic paint check. Keep raw captures, evidence manifests, catalog
  projections and historical review dates unchanged. Glen's unpublished native
  overview/color mapping and new screenshots still require their source files;
  track those limits and image derivation requirements in the focused handoff.
  Offline verification: 116 tests passed, three binary-dependent cases skipped;
  LF/CRLF, manual/status, scoped formatting and whitespace checks passed.
  No local Rust build/test, new capture, push or CI dispatch is performed.

## 2026-11-04 - Reconcile Primer Preflight Readiness Coverage

- Clean up the parallel repairs after merge `82996294`: retain `069bd37b`'s
  descriptor, fallback preconditions and catalog regression, replacing the
  duplicate catalog test with focused shell/MCP readiness coverage.
- Check bound MCP arguments with a missing executable name, unbound readiness,
  empty unmet/unknown atoms and unchanged engine state. Preserve the useful
  canonical introspection/protocol clarification: readiness permits requesting
  a probe, not proof of tool reachability. Execution and schemas do not change.
- The incoming `5fb2ae1d` author reports locked/offline headless verification
  on macOS arm64: 102 introspection tests, Cargo check, 15 offline metadata
  tests and documentation/whitespace checks passed. Existing dead-code/linker
  warnings remain. This is source-bound evidence, not a merged-source pass;
  default-feature/GUI, full-suite and native Windows checks were not run.

## 2026-11-04 - Annotate The MCP Primer Preflight Contract

- Add the missing fact-annotated `primers_preflight` descriptor alongside
  `primers preflight`, with the MCP tool's three optional argument names and
  matching read-only, no-confirmation, empty-project-precondition semantics.
  Backend/tool availability stays a probe result, not an invented project fact.
- Retain both branches' regressions for the capability catalogs, unique MCP
  row, bound/unbound readiness and unchanged project state, plus the offline
  source guard. Preserve the full-registry annotation assertions that exposed
  the omission; no capability is hidden, relabelled globally or exempted from
  those checks. Execution, dependencies, maturity and scientific verdicts are
  unchanged. Catalog readiness permits a probe, not proof of tool reachability.
- Update the bounded Glen handoff and introspection/protocol documentation.
  Main's authoring checks passed 46 offline tests; no local Rust build/test,
  push or CI dispatch was performed by the integrating thread.
- The incoming `7de50ad9` author reports locked/offline headless verification
  on macOS arm64: 101 introspection tests, six preflight tests (overlapping
  filters) and Cargo check passed. Existing dead-code/linker warnings remain.
  These results do not certify the merged source; default-feature/GUI,
  full-suite and native Windows verification remain separate.

## 2026-11-03 - Accept Exact Pins In The egui Compatibility Guard

- Teach the GUI version-family guard to accept Cargo's leading `=` while
  retaining the egui/eframe/vendor/lock family comparisons. Add positive exact-
  pin and malformed/different-family controls; the new test fails before repair.
  No dependency, lockfile, runtime or CI coverage is weakened.
- Retain Glen's reported scoped passes at `89df315a` and the independent JS
  loader failure in the verification handoff. The populated-project `u128`
  transport defect remains open; do not hide it by removing fixture timestamps
  or claiming that successful compilation establishes JS runtime acceptance.
- Fourteen focused Python checks pass; no local Rust build/test, push or
  dispatch is performed. Same-source CI and JS/native acceptance remain separate.

## 2026-11-03 - Inspect Retained Specificity In PCR Designer

- Add **Review specificity** beside the saved transcript-panel handoff. It
  reads the existing matrix on a detached read-only worker, independently of
  primer design. Project instance/revision, displayed report identity and
  canonical report ID guard delivery; a busy UI poll keeps the reply pending.
- Page genomic and transcriptome evidence separately. Preserve receipt order,
  historical-only assays, independent active/superseded flags, exact child
  bindings, diagnostics, unassessed lists, unlinked citations and nonclaims.
  The Shell copy action and the engine/CLI/MCP contracts are unchanged.
- Add offline routing coverage and synthetic Rust tests for presentation,
  navigation, stale/closed views and unchanged project state. See the
  [verification handoff](glen_next_verification_handoff.md#native-panel-specificity-review-2026-11-03).
  No local Rust build/test, push, dispatch, BLAST run or scientific acceptance
  is claimed. Native GUI and Windows checks remain pending.

## 2026-11-03 - Validate Rack Equipment Values And Catalog Bindings

- Add read-only `ValidateRackEquipmentJson` / `racks equipment-validate` and
  `gentle.rack_equipment_validation.v1`: hash the inspected bytes, retain fixed
  diagnostic codes, and distinguish internal consistency from this producer's
  built-in catalog match. Canonical raw/typed-value comparison catches ignored
  nested fields and lossy f32 values before source/binding verification.
- Keep the typed verifier as a compatibility wrapper; matching self-consistent
  content does not authenticate drawings, qualify fit or grant robot authority.
  Bound file inspection to regular inputs and 16 MiB; content refusals are
  findings, while filesystem/resource failures remain structured engine errors.
- Record optional compact-pitch input without changing either v1 constant or
  bytes for absent overrides. Compact-pitch records written by `602d7fe6` omit
  this input and now report a catalog mismatch safely. The family/instance hash
  pair is the asset key; catalog matching is a separate explicit verdict.
  When `602d7fe6` reached `origin/main` during authoring, stop at the requested
  publication gate and obtain Steffen's explicit approval to keep this additive
  optional field in v1. Older strict v1 readers reject newly populated overrides;
  absent-override records remain byte-compatible.
- Reuse neutral, namespaced JSON-report destination admission and staging.
  Sequence-design error messages and its seam tests remain unchanged; equipment
  exports now protect the bound project and save-owned candidate subtree.
  Refused destinations change from `Io` to `InvalidInput` under the
  `rack_equipment_export` namespace. No legacy geometry/export or project-content
  policy changes; no-clobber writers close staging handles before publication.
- Characterize current PCR96 row-A/label-edge orientation without changing
  frames. Keep orientation D1, repository-wide Unix file-mode D2 and native
  Windows publication open. V1 mass/inertia stay null; populated inertia needs
  a later schema with component order, reference point and frame.
- Add raw-value, forged-source/catalog, override compatibility, shell/agent,
  protected-path, serialization/hash and MCP state-preservation regressions.
  Establish all three hash pins for each of seven synthetic 8x12 templates
  with producer version `pinned`; later changes require a projection bump or
  an explicitly documented deliberate re-pin.
  Verification receipts and explicit unrun boundaries are retained in the
  [follow-up ledger](robotic_wetlab_simulation_plan.md#verification-follow-up-2026-11-03).
  No maturity upgrade, dependency change, push, tag, CI dispatch or robot action.
## 2026-11-04 - Constrained RT Redesign For Explicit Transcript Groups

- Add read-only `RedesignRtPrimers` / `primers redesign-rt` with a strict
  versioned request and portable report. Compose canonical mature-transcript
  enumeration, shared metrics and the existing comparison/assessment contracts;
  preserve source/CDS geometry, digests and the complete comparison denominator.
- Require an explicit transcript subset and mature anchor interval. Shared mode
  requires an exact full-tail site per required member; strict 3′-UTR mode also
  rejects exact or ambiguity-compatible sites outside its known annotated UTR.
  Keep comparison-only isoforms visible and the fixed handle separately typed.
- Deduplicate exhaustive admitted enumeration, disclose the capped first
  shortlist and leave additional qualifying tails background-unassessed.
  Preserve failed/unresolved declared seed limits without refill or ranking;
  use all-site mismatch counts including intended sites, without inferred
  exclusions. Unknown or ambiguous background evidence cannot pass a limit.
- Bound generation, geometry, background/comparison work and response output.
  Empty generation does not open background files; resource failures cannot
  masquerade as an empty design. Managed execution retains the project snapshot
  lane; no content mutation, artifact publication, scientific acceptance,
  abundance, calibrated structure or order-readiness change follows.
- The owner requested and obtained commit `fee72185` for the previous three
  slices before this separate implementation. See the [fourth-slice ledger](rt_capture_primer_redesign_plan.md#fourth-slice-implementation-ledger).
  Seventeen focused checks, 42 related Rust regressions and 105 Python checks
  pass locally on macOS arm64, including the all-ambiguous reference projection
  regression and temporary LF/CRLF boundaries. Canonical parity and scoped
  formatting/documentation/manual/maturity checks and default-feature Cargo
  check pass. Session-close has four OK, two expected reminders, zero failures;
  see the ledger for provenance and unrun native/scientific acceptance.

## 2026-11-04 - Inspect Saved Primer–Payload Junction Evidence

- Add read-only `InspectPrimerPayloadJunctions` / `rna-reads primer-junctions`
  and a portable joined report. Reuse saved trace/query validation and the
  existing payload aggregator; fully verify evidence sidecars and population
  before capped row previews, filters or pagination.
- Preserve original-read hit alternatives, observed full/core boundaries,
  primer-oriented query geometry, masks and terminal seed reasons. Show up to
  64 saved masked payload bases per query without a second reverse complement
  or fabricated reference flanks. Core-only observations do not become full
  synthetic-primer trim claims.
- Reproduce and validate partner/edge counts using original whole ambiguity
  sets and distinct `(file_id, record_index)` keys. Keep anchor observations,
  overlapping denominators and source outcomes/missing units independent;
  refuse duplicate source-byte aliases and inconsistent rehashed aggregates.
- Extract the existing query validator's already-verified trace rows/bases
  without changing its legacy wrapper behavior or producer report formats.
  Wire typed/shared-shell/MCP discovery, expensive project-free observation
  and required parity/maturity projections. No original FASTQ, original
  reference/annotation or PAF is reopened and no new artifact is published.
- Retain bounded input/table/response controls, cancellation and saved
  cancelled/control-error evidence. See the [third-slice ledger](rt_capture_primer_redesign_plan.md#third-slice-implementation-ledger).
  Native forms, abundance, candidate-specific flank rescoring, ordering and
  RT-mechanism conclusions remain separate. No dependency/lockfile changes,
  private-data replay, push or publication is part of this slice.
- Verification on macOS arm64 in the worktree based on `89df315a`: all 15
  inspector tests, 38 existing payload and 29 trace tests, 105 Python checks,
  canonical Rust parity comparison and default-feature offline Cargo check
  pass. Documentation/maturity/format/whitespace checks pass; session-close
  has four OK, two expected reminders and zero failures. The ledger retains
  exact binary/stack settings, existing linker warning, prior separate
  discovery failure and unrun native/platform/scientific acceptance.

## 2026-11-04 - Compare RT Candidates In Explicit Isoform Context

- Add shared `CompareRtPrimerCandidates` / `primers compare-rt-candidates`
  and a separate portable comparison request/report, preserving the original
  assessment schema and bytes. Compose the prospective assessment once with
  one explicit loaded transcript universe and source/cDNA revision digests.
- Extract the existing capture CDS projection into one shared geometry helper.
  Retain every exact tail binding on both source strands, with CDS/5′-UTR/
  3′-UTR/mixed/unknown context and source coordinates. Keep CDS gaps, missing
  annotations and ambiguity-compatible sites distinct from proven absence;
  repeated sites count once per covered member, without shrinking denominators.
- Compare tail/full-oligo GC/Tm and shared complementary-run diagnostics in
  caller order, without a universal ranking, hairpin prediction or readiness
  upgrade. Add pre-view annotation/depth/geometry and later search/output
  limits, partial-CDS parse refusal and cooperative cancellation.
- Wire read-only typed/shared-shell/MCP access, project-source provenance,
  registry/discovery and required parity/maturity projections. Comparison uses
  the normal project snapshot lane; it does not generalize the prior file-only
  artifact policy. Document the [comparison contract](cli/rt-primer-assessment.md)
  and [second-slice ledger](rt_capture_primer_redesign_plan.md#second-slice-implementation-ledger).
- Retrospective junction inspection, abundance, automatic redesign, native GUI
  lanes, calibrated structure and ordering remain separate. No private data,
  dependency change, push, dispatch or publication is included.
- Verification on macOS arm64 in the worktree based on `89df315a`: 14 new
  comparison tests, 9 existing capture tests, 14 first-slice assessment tests,
  105 Python checks, canonical Rust parity rendering and default-feature offline
  Cargo check pass. The broader headless full-registry introspection test fails
  on unchanged `primers_preflight` metadata (`registry_only`); this is retained
  as a separate follow-up, not repaired or hidden by this slice. See the ledger
  for the exact binary/stack setting, compiler workaround and unrun native/
  cross-platform/process/scientific checks. Session-close: four OK, two
  expected reminders, zero failures. Lockfile and prior `outputs/` unchanged.

## 2026-11-04 - Assess Supplied RT Primers Against Explicit Backgrounds

- Add shared `AssessRtPrimerCandidates` / `primers assess-rt-candidates`,
  strict versioned request and portable result. Reuse existing component-based
  oligos, panel validation, content-bound FASTA files, verified byte intake,
  callback cancellation and managed expensive observation policy.
- Count terminal 6/8/10/12 positional mismatches and contiguous 3′ runs per
  physical reference window. Preserve genomic strand alternatives, biological
  RNA orientation, circular-origin windows, repeated-site versus record units,
  verified intended-orientation exclusions and bounded exact examples.
- Keep missing scopes, ambiguous windows and short inputs explicitly unassessed.
  Work/byte/base/record limits refuse excess without a partial report. The
  report changes no order readiness or project content; generic engine apply
  retains its ordinary journal without a content revision/undo checkpoint.
- Add synthetic Rust intake/geometry/identity/cancellation and shared-shell,
  discovery/history/managed-policy regressions. Register the command and its
  manual topic, refreshing only required navigation, parity and glossary-input
  maturity digests; no maturity evidence is upgraded. Legacy trace/payload
  schemas, algorithms and bytes are unchanged.
- Retrospective old-primer cohorts, abundance, isoform/CDS context,
  thermodynamics, automatic redesign, saved-report publication and native forms
  remain separate. This is bounded subset screening, not whole-human-genome
  scalability or biological validation. See the
  [implementation ledger](rt_capture_primer_redesign_plan.md#first-slice-implementation-ledger).
- Verification in the macOS arm64 worktree based on `89df315a`: 14 new Rust
  tests, 29 trace and 38 payload regressions, 105 Python checks, canonical Rust
  parity rendering and documentation/format/whitespace checks pass. The default
  offline Cargo check passes after allowing Swift's nested build sandbox and
  using temporary module caches. Lockfile unchanged; native Windows/Linux,
  actual process/VM/GUI, whole-reference performance and scientific acceptance
  remain separate. Session-close: four OK, two reminders, zero failures.

## 2026-11-04 - Scope Glen's RT Capture Primer Redesign Findings

- Fetch `origin/main` at `89df315a`; the working branch already matches it,
  so the requested rebase requires no rewritten commits. Preserve unrelated
  untracked `outputs/`.
- Read Glen's linked HTTPS report and candidate table, then map the requested
  RT identity, terminal-risk matrix, junction inspection, isoform context and
  comparison onto existing shared primer/capture/trace/payload owners in
  [the implementation plan](rt_capture_primer_redesign_plan.md).
- Propose supplied-candidate assessment first, followed by per-isoform context,
  joined inspection, constrained redesign and explicit abundance weighting.
  Keep prospective searches separate from the old-primer-selected cohort,
  and retain missing/incomplete evidence and experimental limitations.
- This change is planning only: no new command, Rust implementation, reference
  download, private-read replay, order approval or release gate. Claude review
  was offered but not performed; prepare a separate
  [read-only review prompt](rt_capture_primer_claude_review_prompt.md) at the
  owner's request without invoking or waiting for Claude.
  Runtime/native/scientific acceptance is open.

## 2026-11-03 - Restore Exact Pins For Glen's Flagged Dependencies

- With owner authorization, replace only the eight flagged manifest constraints
  with their existing locked versions: bio `=4.0.1`, egui/eframe/egui_extras
  `=0.37.0`, mlua `=0.12.2`, rustyline `=19.0.0`, lopdf `=0.46.0` and scraper
  `=0.29.0`. Preserve features, optional/default-feature flags, workspace
  inheritance, all other requirements and the exact `Cargo.lock` bytes.
- Add a guard to the existing offline release-policy suite for exact locked
  requirements in LF/CRLF TOML, with loose/unlocked negative controls. It fails
  on all eight old constraints before the repair. This checks manifest/lock
  consistency, not Cargo resolution or compiler/platform compatibility.
- Keep Rust verification with Glen/CI through the scoped handoff. No local
  Cargo invocation, lockfile regeneration, dependency upgrade, push, dispatch
  or goal resumption is part of this separate repair.
- Verification: all 51 offline release-policy tests pass, including both new
  guards. Structured TOML comparison confirms only the eight version fields
  changed; the lockfile SHA-256 is unchanged. Documentation/maturity and
  whitespace checks pass; session-close has four OK, two reminders, zero failures.

## 2026-11-03 - Link Panel Results To Retained Specificity Review

- Add a copy action to the transcript-panel report for the existing
  `primers transcript-assay-specificity-matrix` reader. Bind the exact visible
  report ID with the shared shell quoting helper; do not execute on paint/copy,
  add a new matrix model, launch BLAST or change readiness.
- Explain unassessed evidence and the separate reference/policy scopes beside
  the action. Add parser/clipboard/no-identity regressions and an offline source
  guard; document the native Shell continuation and bounded Glen checks.
- This closes a presentation/discovery gap only. Multi-reference panel fan-out,
  probe-specific matrices and automatic acceptance remain outside this slice.
  No local Rust build, push, CI dispatch or scientific acceptance is claimed.

## 2026-11-03 - Preserve Glen's Robotics Roadmap And Add Offline Equipment Projection

- Merge Glen's three forward-ported roadmap commits intact from the
  checksum-verified bundle based on `888e49ce`. Preserve the later-release,
  equipment/world ownership, private-lab and physical-safety boundaries; no
  new release gate, simulator installation or robot execution is authorized.
- Add shared `ExportRackEquipmentJson` / `racks equipment-json` and the
  separately versioned `gentle.rack_equipment_description.v1`. Reuse existing
  template geometry/slot helpers and drawing profiles; bind template revision,
  canonical source and report content. Explicit rack-local metre frames,
  carrier-top slot centres and an unverified body envelope are descriptions,
  not collision/inertial models, liquid/grasp poses or equipment capabilities.
- Preserve every physical slot and blocking policy; exclude occupants,
  sequences, sample names and room geometry. Keep mass/inertia unknown and
  permitted actions empty. Return the same typed description in `OpResult`;
  normalize its embedded f32 serialization across typed API, shell/MCP JSON
  values and saved files without changing existing geometry or legacy exports.
- Publish complete files without overwriting destinations, closing staging
  handles before publication. Preserve project content/history checkpoints and
  derive agent write approval from the decoded operation, not model flags.
  Refresh required discovery/provenance projections without upgrading maturity.
- Add deterministic geometry/legacy-output, serialization, hash/tamper,
  blocking/pitch, budget/refusal, path-quoting, no-clobber, introspection and
  forged-agent-approval tests. The [implementation ledger](robotic_wetlab_simulation_plan.md#verification-ledger)
  records exact verification and remaining native/physical/full-suite limits.
  A [read-only Claude review prompt](robotic_wetlab_equipment_review_prompt_20261103.md)
  is prepared; no Claude review or scientific acceptance is claimed.

## 2026-11-03 - Port Publication Fault Tests And Preserve Audit Evidence

- Port the two pending test-only changes from
  `codex/glen-six-gate-recheck-20261102`, with formatting only. Handle Windows
  `PermissionDenied` at the injected directory rename while asserting complete
  owned-output cleanup; retain the successful-replacement orphan checks.
- Add independent annotation/SAM regressions requiring rollback to preserve
  an unowned artifact, remove owned artifacts and omit the completion report.
  Production publication, validation and biology are unchanged; the source
  worktree is untouched and the already integrated glossary fix is not repeated.
- Preserve the historical six-gate evidence, six rechecked receipt/log hashes,
  cross-receipt binary/archive agreement and terminal-versus-in-progress CI
  distinction in the audit ledger. Do not resume the cleared goal, relabel old
  results as current-source acceptance or reopen completed `.12` publication.
- Both affected Rust modules pass on macOS arm64 (28 + 12 tests, no skips), as
  do the scripting-enabled test-target Cargo check and eight offline retained-
  evidence/LF/CRLF checks. Preserve the source/toolchain/profile and unrun
  native-Windows/full-suite boundary in the
  [handoff](glen_next_verification_handoff.md#publication-fault-test-port-2026-11-03).
  No push, CI dispatch, release or package upload.

## 2026-11-03 - Protein Expression Named Scripting Bindings

- Add first-class JS/Lua `protein_expression_handoff(project, options)` readers
  of the existing shared report. Extract inline admission from MCP while
  preserving its state-path/error boundary. Keep defaults, missing questions,
  explicit provider selection and no-action/no-write behavior in the shared
  parser/executor; no new operation, schema or agent authorization is added.
- Preserve Lua reviewed empty lists/false through typed nested decoding; reject
  null fields, unknown options and implicit file ingress. JS transports options
  as JSON without changing the project codec and refuses unsafe timestamps.
- Add per-interface discovery signatures, report/state-preservation and invalid
  input tests, and one-line tutorial 09.03 rehearsals. Existing GUI screenshots
  remain bound to their historical source, not scripting acceptance. Generator
  builds are owner-authorized; Rust checks/tests and VM/native execution remain
  unrun here and delegated to Glen/CI. Capability maturity is not upgraded.
- Authoring verification: 127 offline Python tests pass with seven expected
  binary-dependent skips, including LF/CRLF checks. Canonical parity/tutorial,
  maturity/manual/documentation and whitespace checks pass. The generation-only
  headless build succeeds with existing warnings; this is not scripting or
  native acceptance. Session-close reports four OK, two reminders, zero failures.

## 2026-11-03 - Primer3 Preflight Reader Parity

- Reconcile the supplied Primer3 parity prompt against `9c07188d`: persistent
  settings, GUI PCR/qPCR/preflight, CLI forwarding and cancellation tests already
  exist. Retain them instead of adding duplicate doctor/config commands,
  scientific defaults or a second GUI. Record the remaining synchronous probe
  limitation separately in the scoped audit.
- Add MCP/JS/Lua preflight readers through the existing shared shell command,
  with discovery metadata and focused tests for defaults, overrides, missing
  tools, invalid arguments, persisted settings, GUI controls and agent execution.
  Keep project writes and backend-selection behavior unchanged. Document actual
  setup commands rather than placeholder tutorial hashes or invented routes.
- Refresh the canonical parity matrix and glossary hash in the four dependent
  maturity catalogs; no capability maturity or scientific evidence is upgraded.
  Protocol tests (120), LF/CRLF checkout and maturity tests (98), focused
  preflight tests (7 + 7, one opt-in body not run), registry/MCP/freshness
  suites (26 + 6 + 1), and the scripting-enabled Rust test-target check pass
  on macOS arm64. Clippy exits 0 with repository-wide warnings. See the
  [scoped audit](primer3_parity_audit_20261103.md) for validation and limitations.

## 2026-11-02 - Enable Recorded Local Nextest Reruns

- Install official prebuilt cargo-nextest 0.9.150 for macOS, verified against
  its published archive SHA-256
  `82a759b4d218d38359424196ab244c470e8f7c7d149c814fbbeef4d67c3c301a`.
  Tool version/config inspection is not a GENtle build or test result.
- Enable recording in a new user configuration without overwriting existing
  preferences. Add a reusable user-config template with bounded retention and
  repository defaults of one test process, no fail-fast and zero retries.
  This optional local runner does not replace ordinary Cargo/CI acceptance.
- Document full failure collection, selective recorded reruns, scope/record-ID
  limits and the final unfiltered run plus separate doctests. Distinguish
  nextest's test-thread `-j` from `--build-jobs`; keep recorded output local.
- Add offline config/documentation guards. No GENtle Rust build/test/check,
  Cargo dependency update, CI change, push, dispatch or package publication.

## 2026-11-02 - Register The Native Screenshot Test Viewport

- Repair the synthetic native/embedded routing test: `RawInput.viewports` only
  inventories the Help child; it does not keep that child alive at `end_pass`.
  Register the native case through `show_viewport_deferred` before approval so
  egui retains its queued command. The embedded case still targets the root.
- Preserve exactly-one-command and approved-target assertions; additionally
  check the native viewport class/callback. Production screenshot routing,
  consent and preview-before-send are unchanged; no capture is completed.
- The owner's subsequent compile exposed that `ViewportClass` has no `Debug`
  implementation. Use `matches!` for the class assertion rather than
  `assert_eq!`, retaining the same expected variant and an offline guard.
- Add a fail-before/pass-after offline fixture guard and update Glen's bounded
  rerun request. No local Rust build/check/test, push or dispatch occurred.
- Authoring verification: 40 offline passes, one binary-dependent skip; Rust
  syntax parsing, documentation/manual checks and whitespace pass. This does
  not establish a Rust or native screenshot verdict.

## 2026-11-02 - Earmark First Official 0.1 Release Aims

- Record Steffen's proposed use of Glen's priorities in
  `official_0_1_release_aims.md`: installable agent integration, an evidence-backed
  golden path, global RT-PCR specificity/redesign, long-read cohorts, shared
  lifecycle safety and targeted GUI performance/readability.
- Separate current regression repair and disciplined `.13` preparation from the
  later official-release aims. Note the already integrated SAM fixture repair;
  do not re-merge the audit branch or repeat accepted discovery checks.
- Retain shared-engine/approval, ambiguity, provenance and human scientific
  boundaries. This is earmarking, not implementation/runtime acceptance, a new
  freeze, version change, candidate selection or release/publication authority.
  Link the aims from the roadmap while retaining its 400-line invariant.

## 2026-11-02 - Require Headless Test Compilation And Parity In CI

- Extend the existing unconditional Linux headless job with locked, single-job
  compilation of all root test targets without default features and execution
  of `capability_registry_parity` in that same feature configuration. Keep the
  explicit binary check, desktop-dependency guard, native default-feature
  workspace suites and required CI-summary dependency unchanged.
- Add release-policy guards for both commands, retained desktop coverage and
  headless summary wiring, plus synthetic removal/weakening controls. The new
  coverage test fails before adding the CI steps. Remove the closed coverage
  gap from the roadmap and document the configured gates in `testing.md`.
- No production behavior, registry, test oracle, dependency or scientific
  artifact changes; no local Rust build, push or CI dispatch. Hosted execution
  and current-source Rust/native verification remain Glen/CI responsibilities.
- Local validation at `74085368` plus this patch: all 49 release-policy tests
  and 12 neighboring CI-consumer checks pass. This includes the 17 workflow
  tests and synthetic removal/weakening controls, not additional Rust passes.
  YAML parsing confirms both gates are in the required job. Documentation and
  whitespace checks pass, the lockfile is unchanged and the roadmap remains
  400 lines. Session-close has 4 OK, 2 expected scope/worktree warnings and
  0 failures; unrelated `outputs/` is preserved.

## 2026-11-02 - Use The Actual Pending Tutorial Scroll Key In Regression Tests

- Repair the test's incorrect derivation from `ScrollAreaOutput.id`: egui 0.37
  pre-hashes its scroll salt, unlike the independent pending-motion key.
  Share the existing UI-scoped key through one helper without changing its
  namespace, production scroll behavior or wheel/drag priority.
- Keep the queued-request and cancellation assertions intact. Add an idle-frame
  control proving a real pending offset is applied and consumed, plus an offline
  guard against restoring the guessed key. Rust reruns remain external; no local
  Rust build/check/test, dependency change, push or dispatch occurred.

## 2026-11-02 - Migrate Deprecated egui Identity APIs Without Changing Salts

- Rename 186 `Id::new` calls to the equivalent `Id::unique` and four UI `id()`
  calls to `scope_id()` across GUI, tests, reproduction tools and the patched
  Markdown adapters. A mechanical diff check confirms all arguments/salts are
  unchanged; there is no replacement with transient or positional IDs.
- Remove the obsolete stored capture-transport viewport; approval still routes
  to the chosen native viewport or its embedded host, and keeps the logical
  target for stale-window validation. Strengthen one-shot target assertions and
  add a native-versus-embedded routing regression without actual captures.
- Qualify the three new screenshot-test viewport references through the existing
  `egui` module after the owner's compile exposed the missing type import;
  extend the source guard for this boundary. No capture assertion is removed.
- Add offline guards for deprecated calls, negative/current API controls and
  the retained screenshot target boundary. No blanket warning suppression,
  dependency update, local Rust build/check/test, push or dispatch. Runtime
  compilation, window-state/focus and consent acceptance remain in Glen's handoff.
- Authoring checks: 91 offline passes, one explicit binary-dependent skip;
  syntax parsing, manual/documentation checks and whitespace pass. Packaging
  policy tests use synthetic/mocked executables, not real package acceptance.

## 2026-11-02 - Retain Glen's Scoped Discovery Verification

- Preserve the supplied `GENtle_discovery_verification_7f73a42a.md` unchanged:
  canonicalization 4/4, capability parity 23/23, freshness 1/1, canonical matrix
  generator OK and metadata/status 3/3 on Debian/Rust 1.97.1 at `7f73a42a`.
- Record 952 unique capability rows, 164 unique gap keys and 72 classified
  decisions. Remove the completed campaign from outstanding handoff requests.
  Retain the separate failing glossary gate and CI verdict; Glen's later
  clarification attributes the fixture's introduction to `afdbf8e4`, not the
  registry repair. Its fix already exists in `1e46525c`.
- Later egui source/lock, native/platform and release acceptance remain open.
  No Codex Rust rerun, push or dispatch; unrelated local files are excluded.

## 2026-11-02 - Complete egui 0.37 Synthetic Test Inputs

- Repair the owner's seven reported test-target compiler errors: add the
  explicit unknown wheel source in Help/tutorial events and replace three
  removed string-to-Id conversions with named `Id::unique` values.
- Apply the same event-field repair to both feature-gated promoter GUI tests
  and the GUI benchmark, preventing the same error in all-features/bench checks.
  Production behavior, stable names and deprecation warnings are unchanged.
- Add two offline compatibility guards, demonstrated failing before repair and
  passing afterward. Update Glen's scoped checklist; no local Rust build/check/
  test, capture, dependency update, push or dispatch occurred.

## 2026-11-02 - Align Desktop Adapters With The Owner's egui 0.37 Update

- Align both vendored CommonMark manifests with egui/egui_extras/eframe 0.37,
  retaining upstream `.orig` metadata. Refresh only those patched packages'
  dependency resolution, removing the obsolete 0.36 family. Preserve the owner's
  other manifest/lock updates and existing Bio/itertools selection.
- Replace removed screenshot events/UserData with viewport-bound, one-shot
  callbacks. Keep request/window identity, replay suppression, consent, local
  preview and explicit transport approval; callback completion repaints both
  source and root. Native macOS capture and the disabled CLI bridge are unchanged.
- Read clamped scroll offsets through the public API. Schedule tutorial edge
  hover through the next frame's public ScrollArea builder, yielding to new
  wheel/drag input. Update callback/consent tests and add pending-scroll guards;
  leave unrelated Id deprecations and stable GUI identities unchanged.
- Add four fast dependency/API guards to release-safety CI. These are source/
  manifest checks, not Rust/native acceptance. Cargo resolver and locked,
  offline no-deps metadata inspection ran; no local Rust build/check/test,
  screenshot, Claude call, push or dispatch was performed.

## 2026-11-02 - Port The Verified SAM Glossary Fixture Repair To Main

- Port `3e1b7bda`'s test source without merging the separate audit branch.
  Supply the full SAM result-binding fixture and retain three-route quoted-path,
  missing-field, unknown-field and non-JSON refusals. Runtime parsing is unchanged.
- The resulting test-file blob is exactly `f9830fcf57aa578efd2ded8bc6104323b9c241c1`,
  already exercised at `43670b25` in run `41375688160`: glossary 12/12 on both
  macOS and Windows. This addresses Glen's `7f73a42a` report; the old run stays red.
  New owner dependency updates and egui changes are not accepted by that result.
- Preserve the separate result: macOS root 4818/0/17, Windows root 4754/2/17;
  the two Windows directory-replacement fixture failures are not glossary
  cascades. Their in-progress audit-worktree edits are not included here.

## 2026-11-02 - Canonicalize Discovery Identities And Decision Status

- Remove four older introspection glossary entries, including the contradictory
  required-capability readiness signature. Preserve the current optional
  capability, filtering and evidence flags; no parser or approval change.
- Merge glossary rows into one registry descriptor per source/path, retaining
  primary prose and unioned routing metadata. Preserve disjoint JS/Lua usages
  explicitly and reject conflicting same-interface usage/operation signatures.
  Add focused Rust and offline metadata regressions for conflicts, uniqueness,
  readiness parsing, per-interface usages and exact parity counts.
- Remove identical repeated matrix rows and derive totals from unique identities:
  164 gap keys, including MCP 42, JS 61 and Lua 61. This repairs counting, not
  adapter reachability. Canonical Rust generation/freshness remains Glen/CI work.
  Refresh only the glossary source hash in four maturity catalogs; retained
  evidence, descriptor digests and unassessed verdicts are unchanged.
- Classify the 16 unlabelled decisions as active, retaining the two existing
  deferred decisions, and add a regression requiring one explicit status per
  decision section. Classification does not confer biological acceptance.
- Update the bounded Glen handoff and existing roadmap follow-up. No local
  Rust build/test/check, push, dispatch, Claude call or goal resumption.
- Authoring verification: 37 targeted Python tests pass, zero skips, including
  LF/CRLF parity checkout coverage. Maturity/manual/documentation freshness,
  scoped rustfmt and whitespace pass; lockfile unchanged. Session-close:
  4 OK, 2 expected warnings (worktree/generated files and manual scope review),
  0 failures. Roadmap remains 400 lines; runtime/canonical-generator checks stay
  pending in the handoff.

## 2026-11-01 - Repair Slice 6 Companion Error And Output Assertions

- Retain Claude's pending harness corrections: assert the specific
  `GentleCliError` and its stderr; opt out of JSON only for successful
  plain-text recovery Save As. Keep JSON defaults, exit-status checks and exact
  byte-preservation oracles intact; production behavior is unchanged.
- Add two offline mock regressions for stdout/exit handling and the Python
  client's typed stderr boundary, without starting binaries or Cargo.
- Attribute Claude's reported 24/24 corrected companion pass to `d9b1015c`
  binaries plus the uncommitted harness overlay. Preserve its supplied scoped
  Rust/VM receipts without claiming a Codex rerun, newer-main/J1 VM, native
  Windows/GUI, full-suite or package acceptance. Update the handoff, plan and
  existing roadmap line so completed checks are not reissued as still failing.
  No push, local Rust build/test/check, model call or goal resumption.
- Local authoring checks: 33 passes, 11 explicit process skips; documentation/
  manual freshness and whitespace pass. Session-close: 4 OK, 2 expected warnings,
  0 failures; roadmap stays 400 lines. Claude's real-process result stays separate.

## 2026-11-01 - Separate GUI-Oracle Parity Assertions From Headless Tests

- Gate the GUI-only oracle import and split its two assertion groups into
  desktop-only tests. Keep registry, CLI/MCP/ClawBio and GUI source-classification
  assertions headless; retain every existing default-feature assertion/message.
  No production module, capability registry, oracle data or CI change.
- Record the missing headless test-target CI gate as a parking-lot follow-up;
  preserve existing lifecycle verification commands and unrelated local work.
  The owner-authorized local checks for this narrow compile repair do not
  resume the previous goal or imply native/platform acceptance. No push.
- On macOS 27.2/arm64, Rust 1.100.0-beta.7: baseline parity 21/21, repaired
  headless parity 21/21 and desktop parity 23/23; zero failures/ignored tests.
  Both locked test-target Cargo checks, scoped rustfmt and unchanged-lockfile
  check pass. The first baseline attempt was sandbox-blocked in Swift's cache;
  its retry passed. Preserve existing dead-code/linker warnings. See the
  [source-bound command/results and test lists](glen_next_verification_handoff.md#headless-parity-test-gate-2026-11-01).
  Windows/Linux/CI and unrelated lifecycle runtime/native acceptance remain open.
  After those checks, rebase onto `3002836d` without changing the test source;
  do not infer verification of that newer main's RNA/lifecycle changes.

## 2026-11-01 - Reconcile J1 Geometry, Denominators And Producer Policy

- Address Claude's A1/A2 follow-up: same-contig nonoverlap with the selected
  gene's model span is outside_gene_locus without gene events; preserve near
  hits. Exact one-end sharing no longer depends on the both-ends near window,
  with donor/acceptor or unoriented start/end labels and synthetic controls.
- Split overlapping library unassessed causes while retaining the existing
  union aggregate. New v1 J1 results emit explicit cause counts; absent fields
  in earlier evidence stay unknown, not zero. Keep Phase 2/S1 code, schemas,
  digest rules and preservation oracles unchanged.
- Add JS/Lua VM regressions for generic assess plus bound inspection against
  direct engine scientific reports, exact project-byte preservation and fresh
  output paths. Rust/VM execution remains with Glen/CI, not a source-check pass.
- Record the forwarded B-i possible-only aligner policy without reversing
  `b6863907` or adding producer-specific parser rules. B-ii/B-iii are superseded;
  real biological-sample grouping and J2/J3 remain owner-gated. Retain Glen's
  rebased runtime evidence, correcting the older prompt's first-run premise.
  Update the contract/plan/roadmap and narrow the handoff to changed/unrun scopes.
  No local Rust build/test/check, push, model call or goal resumption.
- Authoring checks: 50 source/documentation passes, one explicit real-CLI skip;
  scoped formatting, documentation/manual/maturity freshness and whitespace
  pass. Lockfile unchanged; session-close has 4 OK, 2 expected warnings and
  0 failures. Roadmap stays 400 lines; Rust/VM/native acceptance is pending.

## 2026-10-30 - Repair Candidate-Store Save As Parent Ordering

- Reconcile Glen's reported verification at `b6863907`: retain passing J1,
  observed-transcript, primer-payload, glossary and lifecycle controls. Record
  the independently reproduced healthy Save-As failure as the primary defect,
  not its three mutex-poison cascades or a protein-interpretation failure.
  Exact-source Linux/Windows full-suite CI failed; Windows attribution lacked
  raw logs and macOS was skipped. No cross-platform acceptance is inferred.
- Move existing parent-directory creation before sidecar staging in the shared
  saver, still after the unresolved-store guard. Preserve load/count defaults,
  refusal-before-I/O, atomic JSON replacement and sidecar rollback behavior.
  Add synthetic populated/empty, nested-parent, LF/CRLF, quoted/Unicode-path and
  non-directory-parent regressions without relaxing existing refusal oracles.
- Narrow Glen's next checks to the failed aggregates, repair and remaining
  process/native/platform gaps. Correct J1's stale unverified heading; J2/J3
  remain proposals without protein/solubility or real-RNA acceptance. No local
  Rust build/test/check, model call, push or goal resumption.
- Local repair checks: 19 source/teaching and 20 documentation/checkout cases
  pass; 15 actual-binary cases skip. Scoped rustfmt, documentation/manual
  freshness and whitespace pass. Session-close: 4 OK, 2 expected warnings,
  0 failures; the roadmap stays 400 lines. Rust runtime acceptance is pending.

## 2026-10-29 - Expose Separate Bound SAM Structure Reports

- Add versioned SAM request/report/data/result bindings, exact S2.1 receipt
  joins and standalone report-last publication with saved offline inspection.
  Reuse the existing DAG/comparison kernel; preserve S0/S1/Phase 2 bytes and
  scientific scoring. Keep declared query units distinct from original reads.
- Retain nonoptimal observations while restricting catalogs to optimal paths;
  deduplicate certainty/qualification support independently. Source refusal,
  declared coordinate authority, cancellation and control errors remain explicit.
- Wire named shared operations/parser routes, approval/no-save lifecycle,
  independent managed publication, MCP compact receipts and agent feedback.
  Tests use temporary synthetic SAM/GTF, never live tools or provider data.
  See the [S2.3 ledger](observed_transcript_structures_s2_plan.md#s23-shared-interpretation-saved-evidence-and-adapters)
  for actual verification and remaining platform/scientific limits. No new GUI,
  BAM/aligner launch, reference verification, RNA/protein identity or novelty claim.
- Close the 2026-10-30 implementation audit with exact output-limit and forged
  approval regressions, 243 headless passes, nonzero reruns of all five close-out
  filters and both Cargo checks. Extend the actual CLI/framed-MCP smoke to
  opposite-strand gene contexts and reversed annotation-source order. Preserve
  the separate default-feature/parity receipts; optional Lua execution stops
  before compilation on an uncached locked dependency, with no download. Native,
  VM and real-data acceptance remain explicitly separate in the ledger.

## 2026-10-29 - Harden Private SAM Admission And Bind File/Unit Intake

- Exclude whole declared query units with unanchored skips or terminal deletions,
  retaining distinct reasons and unaffected independent units. Preserve the
  Phase 2 geometry walker, S1 wire bytes and existing biological scoring.
- Preserve strict-1.6 header admission by default; add an explicit private legacy
  version-label policy with the same supported-feature checks and original-version
  disclosure, not automatic header rewriting or full historical SAM support.
- Add private bounded, identity/hash/EOF-verified SAM/dictionary/manifest intake,
  exact row-to-unit witnesses, conversion/mask/search declarations and same-unit
  SA completeness checks. No QNAME identity inference, source mutation, implicit
  alignment/conversion or reference verification is introduced.
- Add inline synthetic file/admission/resource/cancellation regressions. Follow
  the [source-bound S2.2b ledger](observed_transcript_structures_s2_plan.md#s22b-private-fileunit-intake-2026-10-29)
  for private verification; the separate public S2.3 work is recorded above. Native,
  real-provider and scientific acceptance is not inferred from these private APIs.

## 2026-10-29 - Guard Degraded Candidate-Store Use And Persistence

- Implement the owner-authorized Claude revision, reusing a scoped snapshot of
  overlapping main-checkout work without editing that checkout. Preserve raw
  failed references and versioned diagnostics; guard shared candidate access
  and project saves before save-owned filesystem changes. Propagate unavailable
  facts/agent context instead of asserting empty candidate collections.
- Keep unknown schemas and legacy warning-only projects loadable but block
  candidate use/save. Preserve existing strict hydration behavior and count/
  schema defaults; defer count tightening, separator migration and general
  mutation preflight. Recovery is restore/backup plus reopen, never guessing.
- Surface GUI save failures without clearing dirty state/path/pending actions.
  One-shot CLI/MCP errors disclose transient-state loss and non-rollback of
  separately published files. No new resolver, repair/discard command, queue,
  approval exception or scientific change.
- Author eight engine safety regressions plus GUI, CLI/MCP feedback and public
  VM load/save controls, and extend the existing opt-in actual-process companion.
  Update tutorial 06.07, canonical interface/decision docs and the existing
  roadmap line. Rust/process/VM/native execution remains Glen/CI work, not an
  acceptance claim from source checks. Preserve unrelated `outputs/`, the paused
  goal and primary-checkout changes; no build, capture, model call or push.
- Local checks pass 19 source/teaching cases and two real LF/CRLF checkout
  cases; 15 actual-binary checks explicitly skip. Documentation/manual freshness
  and whitespace pass. Apply formatting only to changed Rust lines, preserving
  baseline drift. Session-close: 4 OK, 2 expected warnings, 0 failures; roadmap
  remains 400 lines. These are not compilation or runtime acceptance results.

## 2026-10-29 - Reconcile The Reported Lifecycle Slice 3/5 Return

- Record the owner's forwarded Claude result at `284e5b70`: 28 Rust passes on
  macOS/default features, comprising 17 Slice 5 tests and 11 Slice 3 controls,
  with unchanged lockfile. Attribute the report; no raw log/toolchain/binary
  receipt or new Codex Rust run is claimed. Keep the process/macOS rehearsal
  and its inconclusive native long-job/cancel outcome separate.
- Mark the shipped C1--C7 safeguards and follow-up tests as reviewed/reported
  passing at that source, not still-unimplemented or universally unrun. Preserve
  new-source, headless, VM/parity, other-suite and platform acceptance limits.
- Correct Cargo filter guidance: one before `--`, multiple test-binary filters
  after it. Retain the repository formatting gate while separating Claude's
  historical unrelated drift from scoped failures; do not mass-format or weaken
  the cosmetic busy-message guard. Update lifecycle status/handoff and the
  existing roadmap line, without adding a Done entry or new release gate.
- Include the separately prepared read-only degraded-sidecar review prompt;
  it requests critique of load/save safety, not implementation authorization.
  Documentation only; no runtime/scientific/approval change, build, Claude or
  provider call, native capture, push or goal resumption. Preserve unrelated
  `outputs/`.

## 2026-10-29 - Guard Saves After Degraded Candidate-Store Loading

Historical foundation at `1fdeb1d9`; the later Claude-reconciled entry above
supersedes its count/strict-load expansion, not its recorded authoring results.

- Implement owner-authorized Lifecycle Slice 6: retain unresolved references and
  structured load diagnostics, keep legacy warning-only states unresolved, and
  refuse shared saves/Save As/implicit saves before save-owned filesystem changes.
  Recovery requires restoring the original dependency/backup and reopening.
- Make candidate access fallible across engine/shell/GUI consumers; missing data
  is unavailable, not zero candidates. Validate sidecar counts before hydration,
  propagate unknown candidate facts and disclose unavailability to the agent.
  Healthy empty stores and intentional sidecar cleanup keep their semantics.
- Add synthetic missing/corrupt/truncated, LF/CRLF, quoted-path, save-target,
  strict/legacy/recovery and healthy controls; author opt-in CLI/MCP and JS/Lua
  boundary tests. Update tutorial 06.07, interface docs and Glen's bounded handoff.
  Rust/VM/process/native acceptance remains external; no local Rust or push.
  No automatic repair/discard, global rollback, exporter migration or goal resumption.
- Authoring verification: 37 Python/source tests passed, including LF/CRLF;
  two new actual-process checks explicitly skipped without same-source binaries.
  Scoped formatting, documentation/manual freshness and whitespace passed.

## 2026-10-29 - Reconcile Phase 2/S1 Search Completeness

- Admit an exactly empty search-limitations string only with explicit
  `declared_complete=true`. Retain whitespace rejection, producer provenance
  gates and conservative treatment of every nonempty limitations description.
  Preserve all v1 report formats, hashes, previously accepted results and S1
  certainty logic; no saved report is promoted or rewritten.
- Replace the synthetic junction fixture's in-memory certainty promotion with
  actual saved Phase 2/S1/J1 processing, alongside limited/incomplete controls,
  admission/provenance/round-trip tests and unchanged preservation oracles.
  Declaration-conditioned definite support is not proof of real exhaustive
  search, RNA identity, expression or scientific acceptance. See the
  [compatibility verification](observed_junction_consequences_plan.md#completeness-compatibility-follow-up).

## 2026-10-29 - Assess Saved Observed Splice Junctions (J1)

- Add a separate bounded, offline J1 request/report/binding and assess/show/cancel
  engine/shared-shell routes, generic MCP and managed-job result handling.
  Preserve S0/S1/Phase 2 records, output formats and biological semantics.
- Retain exact physical coordinates, per-source near offsets and nonexclusive
  geometry events, optional verified/declared motif context, per-record
  certainty/qualification, declared sample hierarchy and policy-bound recurrence.
  Publish five hashed artifacts before the no-clobber final report; inspection
  never reopens original scientific sources.
- Add generated synthetic fixtures, including corrected legacy CD274-like
  coordinates, 3/1/3/0 library support and incomplete-search controls. These are
  software regressions, not real RNA/scientific acceptance. CDS/ORF, UniProt,
  expression and verified SAM ingress remain out of scope. See the
  [source-bound verification ledger](observed_junction_consequences_plan.md#j1-execution-ledger).

## 2026-10-29 - Harden S2.1 Annotation Preparation Close-Out

- Keep staging/annotation handles out of the artifact-directory rename. Acquire
  cleanup identities afterward; preserve replaced output and explicitly report
  failed ownership acquisition as orphaned output. The S1 publisher is untouched.
- Validate version attributes as bounded, non-whitespace identifiers and expose
  absent/declared/inconsistent version evidence in S2.1 receipts instead of
  conflating absent and inconsistent values. The compatibility audit found no
  committed artifact dependency; S1/Phase 2 contracts and annotation geometry
  are unchanged.
- Add exact dictionary-charge boundary, malformed-version, refused-receipt,
  byte-exact annotation, replacement/reacquire and empty-attribute regressions.
  Document effective memory ceilings and strict raw paths without raising limits
  or claiming whole-provider capacity. Keep [source-bound verification](observed_transcript_structures_s2_plan.md#s21c-execution-and-close-out-2026-10-29)
  and native Windows/Linux, real-provider and scientific acceptance distinct.
- Final locked/offline default/headless checks pass; scoped RNA filters pass
  31/76/70/6/16 respectively, with 116 protocol and 21/6/1 registry/MCP/matrix
  tests green. These are separate overlapping scopes, not a full-suite total.
  Fast checks pass 31 with one explicit actual-CLI skip. No S2.2 implementation
  or new external/scientific acceptance is included.

## 2026-10-29 - Execute S2.1c Baseline Gates And Repair MCP Discovery

- Run the locked/offline default and headless checks and the five scoped RNA
  filters; preserve separate counts and the unchanged lockfile binding in the
  [close-out ledger](observed_transcript_structures_s2_plan.md#s21c-execution-and-close-out-2026-10-29).
- The default-feature discovery guards reproduce missing MCP `op` metadata
  for annotation prepare/cancel. Add those two advertised paths and extend the
  fast route guard, without changing execution, write approval or registry scope.
- Audit committed artifacts before B2/B3: no retained annotation receipts or
  tutorial/fixture dependency on the old version shape or whitespace grammar.
  Annotation hardening and S2.2 remain separate concerns.

## 2026-10-28 - Refresh Annotation Preparation Capability Projections

- Regenerate S2.1c's two shell and two engine-operation parity rows from the
  canonical registry. Refresh only the glossary hash in the four existing
  capability-maturity projections, preserving their verdicts and evidence.
- Matrix freshness and LF/CRLF byte-preservation checks pass; the previously
  failing maturity checkout case passes in both modes, with all 13 focused
  maturity checks green. Retain the original broader checkout failure and the
  headless-only registry integration compile limitation in the [follow-up ledger](observed_transcript_structures_s2_plan.md#s21c-projection-follow-up-2026-10-28).
- Preserve the concurrent S2.2a commit/rebase and its tested source separately.
  Canonical generator inputs are unchanged by the rebase; no new merged-source,
  desktop, native-platform or scientific acceptance is inferred.
- Verify the separate S2.1 close-out prompt in the primary checkout: Part A
  is only partly covered, B1-B5 remain pending, and its annotation-preparation
  file reservation stays in force. This follow-up changes no reserved source.

## 2026-10-28 - Repair Help And Observed-Transcript Smoke Fixtures

- Point synthetic Help clicks at an actual text row, excluding the galley's
  inline leading space. The old midpoint could hit the preceding footer link.
  Retain the exact embedded/manual destination assertion and capture/browser/
  project guards; add a real hyperlink-response negative control for the old hit point.
- Reuse existing typed discovery templates for observed-transcript structure
  and annotation prepare/cancel smoke commands, and supply a typed inspection
  binding instead of `{}`. Add schema/unknown-field refusals, quoted-path,
  confirmation and no-execution controls. No production parser, navigation,
  scientific admission or generated artifact changes.
- Record the owner's three failing tests and the bounded external rerun in
  Glen's handoff. Twenty-five Python/source checks passed, including LF/CRLF
  coverage; the new Rust regressions remain unrun locally. No push or resumption
  of the paused goal.

## 2026-10-28 - Add And Verify The Private Bounded SAM Text Decoder

- Continue after the owner reports tests have run; keep that report separate
  from unspecified commands/counts/platform/source receipts. Rebase onto local
  main `284e5b70`, preserving the merge, JS/Lua test repairs and Cargo.lock update.
  Keep the separate S2.1c parity-matrix refresh visible; no guessed acceptance.
- Implement only S2.2a's private incremental raw-line SAM subset, with exact
  byte hashing, explicit dictionary/header/field/type checks, bounded RG/SA/CG
  metadata and poisoned failure semantics. Retain every row/flag and ordinal;
  never group QNAMEs or manufacture source identity, masks/search completeness
  or alignments from tags. Sequence/quality/program/ignored-tag text is not kept.
- Reuse the unchanged decoded geometry/target checks. Add inline synthetic
  grammar/resource/control tests and integrations for both gene strands,
  asymmetric-clipping/basewise parity, MAPQ 0/255 and whole-unit exclusion.
  Frozen Phase 2/S1 DTOs, IDs, error/work and byte expectations are not edited.
- Owner-authorized local locked/offline headless verification passes 12 new
  SAM-text, 70 kernel, six preservation, 70 primer-payload, 16 S1-related and
  25 annotation-filter tests; filters overlap. Frozen byte/work expectations
  remain unchanged. Headless Cargo check passes with existing warnings.
  No file ingress, publication, schema/operations/adapters, GUI,
  dependency/profile change, new model call, private-data replay, push or
  native/scientific/release acceptance. See the [bounded ledger](observed_transcript_structures_s2_plan.md#s22a-private-text-decoder-2026-10-28).
- Fast source/documentation checks: 35 pass, one expected actual-process skip;
  scoped formatting, documentation status and whitespace pass. Session-close:
  4 OK, 2 expected warnings, 0 failures. Retain the new helper's borrowed-string
  compile correction and exact source/toolchain/binary receipts. Concurrent
  capability-maturity JSON edits and `output/` remain outside this commit;
  native/platform, full-suite, canonical parity and scientific gates stay open.

## 2026-10-28 - Rehearse Synthetic Lifecycle Through Existing Binaries

- At `284e5b7049016e42ea19dd4bd50d7e93516d7ca7`, execute the lifecycle/tutorial
  companions against existing revision-reporting CLI/MCP binaries: 25 passes,
  no skips (12 real-process checks). Retain hashes, logs and limitations outside
  Git; no build, model call, push or independent scientific verdict.
- With owner-approved transient captures and an isolated synthetic profile,
  observe no-file preview/no History row, historical labelling and explicit
  sharing, replaced-project result clearing, exact file preview and approved
  Apply, product/container removal on undo and restoration on redo. The GUI uses
  an identical-binary temporary app wrapper, not an accepted installer/package.
- Keep native cancellation/concurrent responsiveness inconclusive: automation
  times out before a visible cancel outcome. A rendering sample and subsequent
  empty runtime dump do not establish an engine defect, admission or a pass.
  Windows, VM/full-suite, package and biological/runtime verdicts stay separate.
- Clarify tutorial 06.07's observed History navigation boundary: GUI Shell uses
  `history ...`; Agent Assistant uses local `/history`, `/undo`, `/redo` aliases.
  Add a source teaching regression; update the existing plan/handoff/roadmap
  status without changing runtime code, approvals, science or unrelated work.
- Follow-up documentation/source validation: 14 checks and the real LF/CRLF
  tutorial-checkout case pass; manual freshness, documentation status and
  whitespace pass. Session-close has four OK, two intentional working-tree/
  plan-review warnings, no failures. These are separate from the 25-test replay.

## 2026-10-28 - Author Named Annotation Preparation Routes

- Commit verified S2.1b as `f55931ba`, preserving its exact execution receipts
  and untouched `output/`. Continue only with S2.1c's named preparation/cancel
  operations, shared parser/CLI/MCP/discovery, explicit constructor/no-save/
  checkpoint/approval policies and managed artifact/control boundaries.
- Add compact request/receipt/raw-file result correlation and distinct gene/
  dispatch outcomes; complete source refusal stays unavailable/partial. Preserve
  existing Phase 2/S1 DTO bytes with an omitted optional result field. Required
  UI literals gain `None` only; no GUI feature, SAM ingress or dependency change.
- Author synthetic shared-route, approval, cancellation, correlation, lifecycle,
  managed live-lock and MCP/state-file regressions. Rust execution, Cargo check
  and canonical parity regeneration await the new scoped local-build choice;
  old S2.1b tests/binary are not a C verdict. See the [current ledger](observed_transcript_structures_s2_plan.md#s21c-operation-boundary-2026-10-28).
- No new Claude invocation, push, native/platform/provider/scientific or release
  acceptance; workflows and raw-text admission keep their conservative policies.
- Fast C-source/documentation checks pass 34 cases with one expected binary-
  dependent skip; documentation status, scoped formatting and whitespace pass.
  Session-close: 4 OK, 2 expected warnings, 0 failures. These are not Rust,
  canonical generated-matrix freshness or native acceptance.

## 2026-10-28 - Add The Bound Annotation Preparation File Boundary

- Commit S2.1a and resolve its changelog-only rebase onto local main without
  dropping the Help repair entry. The resulting commit is `f78a592b`; its
  22 recorded source/config hashes remain unchanged. No fetch or push.
- Implement separately owner-authorized S2.1b: strict versioned dictionary,
  request and receipt, with one direct read-only-project engine method and
  explicit external output. Reuse the private GTF consumer, existing geometry,
  verified reader and preparation vocabulary; preserve Phase 2/S1 DTOs, bytes,
  validators and old helper limits/errors. No operation or adapter registration.
- Bind all raw GTF/dictionary bytes, source declarations, exact variable gene
  selector and policies. Separate incomplete execution from complete gene
  outcomes; missing/refused sources write no empty annotation. Publish a
  bounded receipt last into fresh output, with identity-aware collision checks,
  no clobber and owned-only cleanup/orphan disclosure. Disarm stale temporary
  directory cleanup after moving artifacts, preserving any recreated old name.
- Add inline synthetic file/hash/JSON/policy/control/path/publication regressions
  and the [direct-engine protocol](protocol.md#s21b-annotation-preparation-direct-engine-only).
  Focused macOS/aarch64 locked/offline headless verification passes 64 payload
  tests (15 new file-boundary cases), 58 kernel tests, six preservation guards
  and 16 S1-filter tests; filters overlap. Headless Cargo check and scoped
  rustfmt pass. Retain baseline compiler/linker warnings and unrelated whole-
  workspace formatting failures; exact source/binary receipts belong in the
  [ledger](observed_transcript_structures_s2_plan.md#s21b-file-boundary-2026-10-28).
- S2.1c lifecycle/approval/operations/CLI/MCP, SAM ingress, GUI, real-provider
  policies, native Windows/Linux, scientific and release acceptance remain
  separate. Unrelated `output/`, dependencies and generated artifacts untouched.

## 2026-10-28 - Repair Manual Navigation Compilation Boundaries

- Give the manual-history helper parent-module visibility so the existing
  Help toolbar can call Back/Forward without exposing a public API.
- Read the no-browser assertion from egui's `FullOutput.platform_output.commands`;
  preserve the separate viewport screenshot guard and project-mutation checks.
  Record the owner-reported E0624/E0609 failures in Glen's existing Help handoff.
  Rust compilation and native acceptance remain unverified locally; no push.

## 2026-10-28 - Repair Lifecycle Compile Boundaries And VM Test Oracles

- Reconcile Claude's review of `550e6e0a` against current source: `a52c7b74`
  already supplies the missing Slice 4 test-module path. Commit `496830db`
  narrows Help history navigation to parent-module visibility and fixes only
  the `FullOutput` command assertion, preserving correct `PlatformOutput` uses.
- Repair four lifecycle scripting tests without changing production adapters:
  Lua compares typed `ProjectState` values after decoding; JavaScript loads
  temporary synthetic projects through `load_project`, including its refusal
  baseline, and compares binary sequence contents explicitly. Retain the
  mutation/empty/mixed controls; add the same empty-workflow counterexample to
  each writer test and check retained report bytes after refusal.
- Record the seven exact external verification commands and each test's
  negative control in the consolidated Glen handoff. JS plain-JSON project
  ingress is deferred, not repaired here. No scientific report, approval digest,
  lifecycle policy or tutorial workflow changes. Rust/VM/native execution stays
  with Glen/CI; no push or resumption of the previous goal. Unrelated outputs
  remain untouched.
- Checks: 13 Python lifecycle/tutorial source cases pass with 12 process skips;
  19 documentation/LF/CRLF-checkout cases pass. Manual projection freshness,
  documentation status, scoped JS/Lua rustfmt and whitespace pass. Production
  JS/Lua source prefixes are byte-identical to their pre-repair versions; this
  is not Rust compilation or executed VM evidence.

## 2026-10-28 - Author The Private GTF Preparation Kernel

- Implement separately owner-authorized S2.1a at base `c5a9d63f`, preserving
  the earlier uncommitted review reconciliation. Add a private bounded
  incremental raw-line consumer, typed dictionary/policy/limit/outcome views,
  strict GTF row/attribute admission and whole-input identity indexing.
- Preserve configurable genes, exact decoded IDs/separate versions, source
  scope/provider declarations, raw LF/CRLF hashes, complete supplied exon lists,
  explicit gap policy and receipt-only refusal semantics (`annotation: None`).
  Unknown strand is not a second known locus; omitted diagnostic examples do
  not erase reason totals or strengthen a result. No annotation file is written.
- Add inline synthetic grammar, opposite-strand/two-gene, collision/version,
  resource/control and refusal cases, plus direct legacy touching-exon guards.
  Preserve all frozen S2.0a/S1/Phase 2 expectations, DTOs and production validators.
  The owner separately authorizes focused local locked/offline Rust execution;
  results are recorded in the [S2.1a ledger](observed_transcript_structures_s2_plan.md#s21a-implementation-2026-10-28).
- No public schema, file/JSON/SAM ingress, annotation receipt/publication,
  operation/lifecycle/adapter, GUI, dependency change, commit, fetch, push or
  real-data/native/scientific acceptance is included in this private slice.
- Final macOS/aarch64 locked/offline headless verification passes 58 observed
  structure tests (16 new pure cases plus the new legacy source guard), all six
  S2.0a guards, 16 S1-filter tests and 49 payload tests (new legacy catalog guard);
  filters overlap. The final rerun includes unknown-strand/UTF-8 and whitespace
  admission guards; all frozen expectations remain unchanged. Headless Cargo
  check and scoped rustfmt pass, with existing compiler/linker warnings retained.
- Fast documentation/contract checks have 33 passes and one expected skip;
  whitespace and local Markdown targets pass. Whole-workspace fmt retains 12
  unrelated baseline failures. Keep source/binary/lock/toolchain/profile hashes
  in the ledger; later main's Help-only change is not an RNA execution claim.

## 2026-10-28 - Reconcile The Supplied GTF Preparation Review

- Recheck Claude's S2.1 source-only critique at unchanged `c5a9d63f`. Replace
  the earlier annotation outline in the canonical S2 plan with receipt-only
  missing/refused-source outcomes, a strict contig dictionary, scoped GTF
  grammar, whole-file collision indexing, snapshot/selector bindings and
  preparation-specific resource limits. Keep legacy enums/DTOs/validators and
  Phase 2/S1 bytes unchanged; no empty v1 annotation stands for a refused gene.
- Qualify the proposed transcript-row policy: declarations can expose reuse
  but cannot prove complete models or biological identity. Distinguish
  normal exon repetition, selected-source conflicts and unrelated semantic
  diagnostics; retain exact-ID and within-supplied-bytes nonclaims.
- Verify the permissive genome parser's skip/lowercase/first-value behavior
  and the private file helpers' budget/publication constraints. Require narrow
  reuse, explicit path collisions, report-last failure handling and named
  lifecycle/approval coverage, not a generic writer or rollback assumption.
- Separate proposed S2.1a pure normalization, S2.1b file contracts/publication
  and S2.1c thin engine/adapters. Real-data gap/provider/budget policies stay
  owner decisions; no Rust implementation/execution, new model call, commit,
  fetch, push, Glen dispatch or runtime/scientific acceptance in this change.
- Documentation status, 18 LF/CRLF-aware documentation tests, local Markdown
  targets and whitespace pass. Session-close reports 4 OK, 2 warnings for the
  intentional documentation diff/untouched `output/` and manual plan fidelity.

## 2026-10-28 - Close Two Slice 5 Regression-Coverage Gaps

- After the owner requested continuation, statically cross-check the integrated
  `b0521123` paths at `a52c7b74`. Add an explicit read-only journal-append control
  during held preview execution, and a published-report-to-Apply test covering
  unrelated edits versus changed source DNA/features or output-ID occupation.
- Clarify tutorial 06.07: historical snapshot context does not automatically
  invalidate an unchanged source, while Apply still checks its exact bindings.
  Update the existing plan/handoff; runtime/policy/scientific code is unchanged.
  Rust/native verification remains with Glen/CI; no build, model call, push or
  resumption of the earlier goal. Unrelated outputs remain untouched.
- Checks: 13 Python source/teaching cases pass, 12 process checks skip, and the
  targeted LF/CRLF tutorial checkout test passes. Scoped rustfmt, documentation
  status and whitespace pass; the new Rust regressions are unrun.

## 2026-10-28 - Prepare The Private Observed-Transcript SAM Geometry Seam

- After committing/rebasing S2.0a as `a52c7b74`, implement the separately
  owner-authorized S2.0b private typed identity/context/segment/result seam.
  Keep one observation, DAG, reconciliation and comparer implementation;
  project legacy results to unchanged public DTOs/digest recipes. Preserve
  original admission, work/errors/order and stored-support assertions, without
  modifying the frozen S2.0a or ten-case Phase 2 expectations.
- Add pure normalization of already decoded, explicitly grouped SAM units:
  asymmetric hard/soft clips, reverse query axes, POS/dictionary/SEQ/QUAL
  checks, `D` versus `N`, unpadded `P`, MAPQ 0 versus absent 255, and fixed
  private identity domains. Never fabricate PAF identity or original-read
  provenance. Unsupported units lose all support segments, not only bad rows.
- Add inline synthetic/basewise oracle, equivalent-PAF physical-key, two-gene,
  identity/alternative/missing-mask, refusal and budget/control regressions.
  Reference/search authority stays declared; no text/file/tag parser, annotation
  preparation, new operation/schema/adapter, GUI, dependency, push or real-data
  acceptance. Verification is recorded in the [S2.0b ledger](observed_transcript_structures_s2_plan.md#s20b-implementation-2026-10-28).
- Scoped macOS/aarch64 locked/offline headless runs pass observed structures
  41/41 (13 new), all six S2.0a guards, S1 filter 16/16 and payload 48/48;
  filters overlap. Headless Cargo check, six-path rustfmt, whitespace and fast
  documentation/contract checks pass (33 executed, one expected skip).
  Whole-workspace fmt retains 12 unrelated baseline failures. Record exact
  source-manifest/binary/lock/toolchain/profile identity in the ledger; no
  default-GUI/full-suite/native/platform/scientific acceptance is claimed.

## 2026-10-28 - Record Glen's Scoped Lifecycle And Dotplot Return

- Retain the owner-relayed no-finding report at exact source `b8e0118f`:
  observed-transcript structure tests 23/23, Lifecycle Slice 3 11/11 and
  Dotplot focus/resize 2/2; Python source tests three passed, five binary skips.
  Glen reports one-job Rust execution in an isolated target after abandoning
  an inherited shared-target attempt. No runtime patch is recommended.
- Remove the implication that the focused Dotplot pair is wholly unrun.
  Keep changed-source regressions, actual-process/VM/native and newer S1,
  Slice 4/manual acceptance separate. The summary lacks raw evidence hashes,
  exact commands and platform/toolchain/features; no later-source or release
  pass is inferred. No local Rust, push or goal resumption.

## 2026-10-28 - Author Snapshot-Bound No-Path Preview Publication

- Implement owner-authorized Lifecycle Slice 5: only standalone managed
  no-path Plan publishes a bounded command result instead of merging its private
  journal. Retain project snapshot/Execution admission, exact typed request
  binding, owner/structural freshness and engine-read/job cancel ordering.
  Receipts disclose `preview`, source owner/revision and zero committed ops.
- Retain a tiny host-local preview stamp after consumption; Agent Assistant
  rejects wrong-owner attribution/sharing and marks later same-project edits
  as historical at display and explicit draft sharing. Scientific JSON, Apply
  source/output-ID validation, approvals and raw adapter journals are unchanged.
- Author synthetic concurrency, direct report/digest, stale owner/structure,
  metadata/Save As, cancellation-stage, worker-input, typed-binding, noncoverage,
  output-budget and delayed GUI sharing regressions. Preserve S1/workflow stale
  controls and raw operation behavior. No new resolver, queue or journal merge.
- Update tutorial 06.07, canonical GUI topics, protocol, DEC-026/architecture,
  lifecycle status, roadmap and consolidated handoff. Managed no-file previews
  have no project History row; their local command receipts are not durable.
  Runtime/Rust/VM/native checks remain Glen/CI's; no local build, model call,
  capture, push or resumption of the previous goal is claimed. The owner later
  requested a scoped commit/rebase, not execution or acceptance.
- Non-Rust verification: 25 focused lifecycle/tutorial/maturity checks pass
  with 12 actual-process skips (37 total); all 83 LF/CRLF-aware checkout tests
  pass. Manual projections, documentation status, maturity freshness and
  whitespace pass. Scoped rustfmt passes outside `app.rs`; its three pre-existing
  Help formatting groups are unchanged, verified by comparing formatter output
  against HEAD. No unrelated formatting edits are included.

## 2026-10-28 - Add Test-Only Observed Transcript S2.0a Preservation Guards

- Commit the reconciled plan as `36702cce`, then rebase onto local main
  `550e6e0a` as `e84b3f73` before test work. The owner authorizes S2.0a only,
  plus focused local Rust tests/check; no production refactor, SAM ingress or
  push. Keep the configurable gene and every production payload/kernel path.
- Add inline-synthetic frozen kernel byte/ID/work and error guards, segment
  context/default/order checks, and an independent v1 request/report/data/table
  replay against real S1 publication. Preserve actual paths and dependent
  hashes rather than normalizing away provenance. Retain the existing ten-case
  Phase 2 serialized-row/work oracle unchanged.
- Initial library-test compilation and whole-workspace formatting were blocked
  by main's missing test-module path in `sequence_design_preview.rs`; no tests
  execute in that attempt. Headless locked/offline library Cargo check passes
  with existing dead-code warnings. Keep this baseline defect distinct from
  preservation-test results; no test pass or native/platform claim follows.
- The owner approves only the missing `#[path]` under `#[cfg(test)]`, enabling
  the existing Slice 4 tests without changing runtime code. Capture and seal
  five fixed kernel byte/ID/work snapshots and ten errors; the first capture's
  two deliberate pending assertions are not counted as passing tests.
- Final macOS/aarch64 locked/offline headless runs pass new guards 6/6, S0
  28/28, S1 16/16 and full payload 48/48 (filters overlap; the ten legacy cases
  remain). The affected Slice 4 suite passes 14/14 on host after its sandbox
  Unix-socket fixture returns `EPERM`; preserve the primary environmental error.
  Headless Cargo check and scoped rustfmt pass; whole-workspace fmt exposes
  pre-existing changes in 12 unrelated Help/manual-adaptation files, left alone.
- Record exact source/binary/lock/toolchain/profile in the [S2.0a ledger](observed_transcript_structures_s2_plan.md#s20a-implementation-and-verification-2026-10-28).
  After checking for active processes, the approved cleanup removes only 9.1 GiB
  of inactive incremental cache, preserving binaries/sources/`output/`. No new
  profile, runtime behavior, old fixture or dependency change. No S2.0b, push,
  default-GUI/full-suite/platform/scientific or release acceptance follows.
- On the owner's subsequent commit/rebase request, preserve the pre-commit
  source/binary receipt separately from main's later lifecycle-preview work at
  `b0521123`. The S2.0a commit contains only preservation tests, their approved
  test-module path correction and status notes; S2.0b stays separately gated.

## 2026-10-28 - Reconcile The Supplied Observed Transcript S2 Review

- Check Claude's source-only feedback at main `550e6e0a` against the identical
  kernel/payload paths at worktree `6878d608`. Expand the proposed private seam
  to cover output identities, stored-support checks, fixed digest policies and
  comparison context. Put test-only byte/digest/work/error guards before any
  production refactor; keep configurable genes and Phase 2/S1 outputs unchanged.
- Make unknown search completeness and missing-mask qualification independent;
  specify zero interpreted segments for unsupported units, optimal-path-only
  family support, qualification-split SAM catalogs and declared/verified
  coordinate authority. Narrow optional-tag scope and type unsupported axes.
- Prefer GTF first; preserve literal source IDs and bind selectors. Propose
  always snapshot-tagged prepared annotation versions, typed duplicate-accession
  and touching/gap-policy refusals, without approving a biological intron cutoff,
  contig aliases, qualified IDs or a shorter QNAME-only accounting contract.
  Preserve the original review prompt as historical and update the existing
  umbrella/roadmap status, not a second competing plan.
- This is documentation reconciliation only. S2.0a and later implementation,
  Rust execution, real-data/Glen replay, fresh Claude sign-off, commit and push
  are not authorized by receipt of the review; unrelated `output/` is untouched.
- Verification: documentation status, 18 LF/CRLF-aware documentation tests,
  five local plan/prompt link targets and whitespace pass. Session-close has
  4 OK, 2 expected dirty-tree/manual-plan warnings and no failures.

## 2026-10-27 - Author Lifecycle Slice 4 Preview Writer Safety

- Implement the owner-authorized revised Plan-only report contract: preflight
  after approval, existing parent, no overwrite/mkdir/retry, exact pretty JSON
  staged/synced and published with no-clobber. Keep unrelated exporters and
  scientific requests/reports/digests unchanged; cancelled reports retain status.
- Add serde-skipped host project binding through CLI/MCP and GUI current-file
  paths, explicit history-free clones, checkpoint imports and guarded commits.
  Shell load/pool reconstruction retains host output semantics. Protect absent
  project names and the derived save-owned candidate tree. Stateless JS/Lua
  infers no filename. Use native directory identity and conservative ASCII
  comparison, refusing ambiguous same-parent non-ASCII names. Add the existing
  locked same-file 1.0.6 package as a direct root dependency; no version refresh.
- Author synthetic refusal/link/fault/race/history/serialization, managed/GUI,
  MCP and optional JS/Lua VM regressions. Extend the supplied-binary CLI/MCP/
  Python companion; retain distinct repeated previews and both strategies.
  Update tutorial 06.07, provenance, discovery/inner-agent guidance and contracts.
  No payload-resolution layer, context registry, new schema or stale predicate.
- Rust, actual-process/VM and native verification remains Glen/CI's. No local
  Rust build, model call, screenshot, push or goal resumption. Parent-directory
  swaps, crash durability and report survival against later explicit Save As
  remain unclaimed; retain original publication errors and best-effort cleanup.
- On the owner's mid-implementation request, rebase onto main `1804605f` using
  only a path-scoped Slice 4 stash, then restore all changes without conflict.
  Preserve RNA S1 and unrelated outputs/older stashes; retain recovery stash
  `617a89ee`. No WIP commit or new acceptance result is implied.
- Post-rebase freshness checks expose main's stale glossary-source hash after
  RNA S1. Refresh only that hash in the four generated maturity projections;
  capability definitions, maturity verdicts and evidence remain unchanged.
- Non-Rust checks pass: 22 focused lifecycle/tutorial/maturity checks, with 12
  explicit actual-process skips (34 total); all 75 checkout tests, including
  LF/CRLF; generated maturity freshness, documentation status, scoped rustfmt
  and whitespace. No Rust/VM/native acceptance follows from these checks.

## 2026-10-27 - Reconcile The Supplied Lifecycle Slice 4 Review

- Accept Claude's smaller fresh-only writer and single session host-path
  proposal: protect the derived save-owned candidate tree, drop loader-reference
  capture/context machinery, use the existing error surface and make no hostile-
  parent/crash-durability claim. Trace the actual sidecar save/remove body.
- Correct the automatic-clone assumption: managed forks use explicit
  `clone_without_history`; a new field must be copied there and retain the newer
  live binding across detached commit. Keep case-insensitive matching separate
  from Unicode normalization, with conservative refusal/support as an owner
  decision rather than a universal native alias guarantee. A locked transitive
  identity helper is not automatically a zero-effect direct dependency.
- Reconcile the plan, preserve the original prompt as historical and update
  parent/roadmap status. This is documentation only, not writer implementation,
  approval, new dependency/schema, Claude re-review or execution. Previous goal
  stays paused; unrelated outputs, Rust/native verification and push stay separate.

## 2026-10-27 - Organize Complete GUI And CLI Manuals With Contextual Help

- Advance this worktree to `1804605f` before the documentation move, preserving
  the latest Dotplot additions (GUI text identical to `a6ba0da6`). Move the RNA/catalog preamble behind the general
  introduction and add 29 named subtopics to Main window layout. The read-only
  migration comparison retains all 7,164 original nonblank lines, including
  duplicates and code/list indentation; it is not a Markdown-semantic proof.
- Add a heading-backed GUI contents tree, ancestor links, bounded section
  history and same-/cross-page GUI heading navigation. Preserve pagination,
  whole-manual Find and complete-source copying. Small windows retain a
  collapsible contents area; manual links never enter the capture/model path.
- Split the full GUI reference into 73 authoritative topic files, with a
  catalogued tree, generated embedding/navigation and 83 legacy anchor routes.
  External books load from one complete compatible resource root, or use the
  complete embedded text. Fix six pre-existing tutorial URLs with an explicit
  repair map. Images and tutorial artifacts still need installed resources.
- Bind ordinary Help to 40 stable window topics, separately from Agent Help.
  Shared specialist bars and registry entries require typed destinations;
  sequence auxiliary listings retain their existing public API. Add ordinary
  Help to the analysis windows, and use active-window context for native Help.
- Author duplicate/UTF-8 heading, LF/CRLF, pointer-click, history, missing-target,
  file-scoped anchor, full-book fallback and no-capture regressions. Add the
  Linux/Windows sibling-resource lookup and package inventory rejection of
  missing/untracked chapters. All 17 targeted Python documentation/checkout
  tests, 35 synthetic package tests and migration-loss controls pass. The
  earlier 77-test checkout run retains two
  pre-existing capability-maturity hash failures, isolated in the ledger.
  Local Rust/Cargo and native rendering have not run.
- Split the CLI manual into 69 authoritative topics in the same catalog,
  retaining all 8,862 original nonblank lines at `1804605f`, including commands,
  examples and limits. Add named subsections within long command lists and
  preserve all 31 relocated legacy heading destinations. Keep operand
  conventions and the discovery/task entry in the index; route feature-specific
  tests to canonical chapters without weakening glossary-wide coverage.
- Generate reciprocal GUI/CLI topic links, with explicit absence reasons for
  unmatched topics. Extend the existing file-scoped reader, Find/Copy, cache,
  fallback and Back/Forward to both books. Static counterpart/structure guards,
  real LF/CRLF checkouts, source-contract checks and synthetic package tests
  pass (100 tests). The authored cross-book click/search/cache and CLI fallback
  Rust tests remain unexecuted. External acceptance is recorded in the
  [implementation ledger](manual_navigation_plan.md).

## 2026-10-27 - Prepare Observed Transcript S2 For Review

- Inspect current S0/S1, PAF geometry/identity, annotation validation and named
  lifecycle seams at `1804605f`; prepare a bounded SAM-text/annotation plan and
  a forwardable read-only Claude prompt. Keep the reference gene explicit,
  existing Phase 2 and S1 bytes/digests frozen, and one shared interpretation
  kernel. Distinguish declared SAM query-unit support from original read identity.
- Propose explicit GTF/genePred preparation, snapshot provenance for unknown
  provider releases, clipping/dictionary/row accounting, incomplete-mask/search
  handling and finite resource/publication contracts. Link the current review
  from the umbrella plan/roadmap without changing historical verification.
  No implementation, schema adoption, Rust build, model invocation, new fixture,
  Glen dispatch, push or native/scientific acceptance is authorized or claimed.
- Verification: documentation status, 11 LF/CRLF-aware documentation tests,
  local plan/prompt link targets and whitespace pass. Session-close has 4 OK,
  2 expected warnings (intentional dirty documentation/untouched `output/` and
  manual plan fidelity), no failures. No Rust execution for this planning task.
- Before the owner-authorized commit/rebase on 2026-10-28, retain the original
  inspection baseline and note local main `7329f00f`'s Plan-only writer and
  manual-tree changes in the proposal/review prompt. Neither implements S2 or
  grants general writer/lifecycle coverage to its future operations.

## 2026-10-27 - Keep Dotplot Windows Separate From The DNA Map

- Remove implicit primary-map switches when opening/focusing dotplot or
  flexibility analyses, transcript comparisons and construct-reasoning repeat
  inspections. The explicit `Dotplot map` toolbar choice remains available;
  repeat-region focus, computation and inspection provenance are unchanged.
- Let its launcher fill the remaining pane height with bounded scrolling,
  rather than a content-height frame and forced 600-px width. Preserve existing
  saved view choices instead of guessing whether they were explicitly selected.
- Author focus/mode and egui resize/height regressions; update the existing
  feature/reasoning action assertions and GUI/Glen guidance. Local Rust builds
  and native verification remain unrun; no screenshot capture or push.
- Verification: 11 LF/CRLF-aware documentation tests, scoped rustfmt,
  documentation status and whitespace checks pass; these do not execute the
  new egui geometry or action regressions.

## 2026-10-27 - Consume Bound Observed Transcript Evidence (S1)

- Add separate versioned observed-structure summarize/inspect/cancel operations
  and shared shell/CLI, MCP and agent discovery. Select one saved genomic Phase
  2 batch and explicit source-bound stable gene IDs; no gene, organism, strand,
  canonical transcript or protein default. No original FASTQ/PAF/FASTA replay.
- Verify raw/semantic source bindings, query/trace witnesses, full artifact
  hashes and exact row accounting before S0 interpretation. Missing anchor views
  and unknown competitor lengths remain unavailable, never stronger support.
  Retain source/cohort gaps, per-source junction/model matches and nonadditive
  sample/barcode/primer support in separate JSON and five JSON-cell TSVs.
- Add bounded, fresh staged publication, cooperative request-bound cancellation,
  absent interrupted counts, saved-output inspection and named no-save/approval
  policy. Standalone managed publication keeps the live journal unchanged;
  raw apply retains its audit, and workflows retain conservative publication.
  Old Phase 2 schemas/files and absent-field result serialization are preserved.
- Author synthetic file-backed source/geometry/hash/control/resource, LF/CRLF,
  variable-gene, raw-lifecycle, shell/MCP and managed-publication regressions.
  After explicit owner authorization, repair omitted optional result fields in
  all ten headless/GUI constructors, replace a test's nonexistent default result
  and correct its small managed-response assumption without weakening binding/
  journal/redo assertions or changing publication behavior.
- Final macOS checks pass S1 14/14, S0 24/24, primer-payload 46/46, lifecycle
  11/11, full-registry introspection 1/1 and canonical parity freshness 1/1.
  Filters overlap; the old analyzer's ten byte/work cases remain. Headless
  library/CLI/MCP and default-feature test-target Cargo check pass. Keep initial
  compile/test failures and existing warnings distinct from the passing rerun;
  [the ledger](observed_transcript_structures_plan.md#s1-executed-verification-2026-10-27)
  binds exact source/binary/profile. Actual CLI/VM, native/Linux/Windows,
  full-suite, package and scientific acceptance remain open. No new dependency,
  private fixture, GUI feature, SAM/BAM, push or release claim.
- Commit as `a363f1bd`, rebase onto main `b8e0118f` as `929c54e4`, and retain
  both documentation tracks in the two conflicts. The same Rust groups and
  Cargo checks pass again on the rebased source; preserve pre/post source and
  binary fingerprints separately in the [integration receipt](observed_transcript_structures_plan.md#s1-commit-and-rebase).

## 2026-10-27 - Rebase S0 And Repair Lifecycle Test API Calls

- Commit S0 as `eaed85ff`, then rebase onto local main `f0b8371f`, producing
  plan `b739a8a5` and kernel `490014c6`. Resolve only changelog conflicts by
  retaining both histories; the 11 S0/Phase 2 Rust-path fingerprint is unchanged.
- The first post-rebase library-test build fails before execution on three
  `E0599` calls introduced by main's lifecycle tests: `undo()`/`redo()` do not
  exist. Replace them with the existing `undo_last_operation()` and
  `redo_last_operation()` methods in the two test files; keep assertions,
  fixtures, production behavior and scientific data unchanged. This bounded
  compile repair is required to execute the rebased S0/Phase 2 checks.
- Reconcile S0's notes with the independently landed lifecycle migration:
  covered Plan/editing inspections and workflows do not automatically cover
  future observed-transcript operations. Keep pre-rebase evidence historical
  and record post-rebase checks separately in the S0 ledger. No push or new
  implementation slice is authorized by this integration work.
- Post-repair macOS/aarch64 headless execution passes S0 23/23, primer payload
  35/35 and the affected lifecycle filter 11/11, all with no ignored cases.
  Locked/offline library Cargo check, format, documentation status, 11 LF/CRLF
  documentation tests and whitespace pass. Keep existing headless/linker
  warnings and separate the initial compile failure from the passing rerun;
  no full-suite, actual-process, VM, native or cross-platform acceptance.

## 2026-10-27 - Prepare Lifecycle Slice 4 For Review

- Inspect Plan's truncating JSON writer, existing staging/no-clobber and path
  helpers, host project binding and cached tempfile guarantees. Record the
  `f0b8371f` worktree and newer local main `a2637079`, including main's separate
  Slice 3 history-test repair; source inspection predates the owner's later
  commit/rebase request and does not claim execution of main's tests here.
- Draft a scoped Plan-only fresh-file writer/protected-project proposal and a
  forwardable read-only Claude prompt. Explicitly distinguish absent-project
  binding, sidecar hydration, native aliases, final-name races, directory races,
  cleanup and crash durability. No overwrite mode, global writer migration,
  payload resolver, runtime/schema/tutorial behavior change or policy adoption.
- Link the draft from the parent proposal and roadmap. Implementation remains
  separately authorized; Rust/native verification stays Glen/CI's. No direct
  Claude invocation, private input, local Rust build, push or goal resumption.

## 2026-10-27 - Preserve Covered Inspection Construction And Persistence

- Implement the owner-authorized, Claude-revised Lifecycle Slice 3 without a
  new payload-resolution layer. One pure decoded-request selector and factory
  preserve Plan/S1 state through raw CLI/MCP and generic JS/Lua operations and
  nonempty all-covered workflows, and suppress their implicit project saves.
  Ordinary loading, mixed/empty/opaque wrappers, parsers and approval stay legacy.
- Skip apply preamble repair for Plan as well as S1; retain fresh instance IDs,
  counter reseeding, journals and redo. Managed Op/Workflow still uses guarded
  journal publication, not the independent observation lane. Concurrent journal
  staleness, permissive sidecar loss on unmigrated saves and explicit report
  alias/writer safety remain documented boundaries, not silently fixed behavior.
- Author synthetic engine/history, workflow/failure/cancel, managed-publication,
  real scripting VM and opt-in CLI/MCP/Python regressions. Correct the MCP fixture:
  preview/denied Apply leave state absent; approved Apply creates exact DNA.
  Update tutorial 06.07 and shared contracts without changing scientific inputs.
  Rust/process/VM/native execution remains Glen/CI's; no local Rust build or push.

## 2026-10-27 - Implement The Pure Observed-Junction S0 Kernel

- Commit the revised plan as `c10bbd3e`, then rebase onto local main (no-op at
  `ce4d33b5`). Implement the owner-approved pure Rust S0 API with configurable,
  source-bound stable gene IDs, reused payload annotations, strand-neutral
  physical chains and explicit coverage/end/primer/quality limitations.
- Share operation geometry, query projection and best-equivalent DAG scoring
  with Phase 2 while retaining its wire records and decision/work semantics.
  Bound legal paths, reconcile original records across anchors and retain
  partial/conflicting alternatives. Distinguish known recombinations, unknown
  skips, unspliced coverage, coarse detail and terminal-model divergence.
- Add inline synthetic regressions, exhaustive legal-path/basewise oracles and
  a frozen pre-refactor analyzer for exact serialized-row/work comparisons.
  No real reads/primers, new operation/command, I/O behavior, dependency, SAM/BAM,
  GUI, protein inference or scientific acceptance is introduced.
- On owner request, clean only this checkout's GENtle package artifacts:
  26.9 GiB removed; measured target falls from about 31 GiB to 8.6 GiB before
  rebuilding. Other packages, source and unrelated `output/` are retained.
  Target is about 14 GiB after tests/check. Focused Rust execution is authorized for this
  task, not a global change to the standing external-verification policy.
- Final macOS/aarch64 headless verification: S0 23/23 and primer payload 35/35,
  no ignored cases; locked/offline library Cargo check, formatting, whitespace,
  documentation status and 11 LF/CRLF-aware documentation tests pass. Record
  source/binary/lock/toolchain bindings and commands in the implementation
  ledger. Keep existing headless/linker warnings. Session-close has four OK,
  two expected dirty-worktree/manual-plan warnings and no failures. No native,
  full-suite, Linux/Windows, real-data or scientific acceptance; no push.

## 2026-10-26 - Propose Observed Transcript Structure Evidence

- Inspect the owner's TP53 audit archive read-only: verify its ZIP hash/CRC and
  24 payload manifest entries, read scripts/reports and count stored tables.
  No audit script, BAM replay, aligner or conditional protein predictor runs;
  private reads/primers and archive files are not copied into the repository.
- Prepare a generic downstream evidence plan and forwardable Claude prompt.
  Reuse detailed Phase 2 operations/masks, not annotation-only splice edges;
  separate exact chains, tolerant reference relationships, RNA ends, retention
  evidence and read support. Specify explicit BAM/annotation ingress, source
  limitations, portable outputs, later shared presentation and adversarial tests.
- Make the owner's reference-gene requirement explicit in the plan and review
  prompt: a source-bound `reference_gene` request variable, per-source resolution,
  generic labels and two-gene/strand regressions; TP53 is only a replay example,
  with no species, assembly, locus or canonical-isoform default. Proposal only.
- Reconcile the owner's supplied Claude review against source: propose a
  strand-neutral physical chain, shared DAG/operation geometry, stable-gene-ID
  selection, record-level anchor reconciliation and reused annotation geometry.
  Distinguish known-junction combinations from new skips, tighten terminal/end
  claims, name resource/state tests and prefer explicit SAM-text ingress before
  binary BAM. Keep unspliced observation IDs, not structural-family IDs; legal
  DAG paths and SAM provenance need more than node membership or QNAME. Update
  the optional follow-up prompt; no implementation approval or execution.
- Link the proposal from the existing RNA roadmap item. Planning only: no new
  operation/schema, biological inference, implementation authorization, release
  gate, Claude invocation, local Rust execution, push or acceptance claim.
- Documentation status, 11 documentation-status tests including LF/CRLF
  checkouts, and whitespace checks pass. Session-close reports four OK, two
  expected working-tree/manual-plan warnings and no failures; the only unrelated
  untracked path is `output/`. No runtime, BAM or scientific verification runs.

## 2026-10-26 - Align Tutorial Agent Approval Count

- Correct the stale tutorial parser-classification expectation from 15 to 16:
  the `98c9331a` approval repair makes 06.07's explicit report-write preview
  require review. Keep five tutorials, 27 cases and eight author-declared
  project mutations unchanged; no runtime approval or tutorial contract changes.
- Extend the existing Rust regression with an auto-execution negative control
  for the real source-bound preview, and pin its reviewed/non-project-mutating
  declaration in the Python companion. Rust execution remains external; the
  focused rerun is recorded in Glen's handoff. No push or local Rust build.

## 2026-10-26 - Prepare Lifecycle Slice 3 For Review

- Inspect `320d5803` and prepare the constructor/workflow/autosave plan plus a
  forwardable read-only Claude prompt. Keep the implemented approval facet and
  its source-bound passes separate from the proposed migration.
- Specify covered typed inspections, conservative mixed/empty/opaque fallback,
  state-out and disk baselines, loader hydration, session/history preservation,
  captured payloads, managed-worker dependencies and fail-first adapter tests.
  Explicitly ask review to challenge wrapper scope and journal publication.
- Link the review draft from the parent proposal and roadmap. Planning only:
  no runtime/schema/fixture/tutorial change, implementation authorization, new
  release gate, Rust execution, Claude invocation, push or dispatch.
- Documentation status, 11 LF/CRLF-aware documentation-status tests and
  whitespace checks pass. Session-close reports four OK, two intentional
  working-tree/manual-plan warnings and no failures. These are not runtime
  execution or a Claude verdict on the proposed contract.

## 2026-10-26 - Consolidate Glen's Payload Verification Handoff

- Combine preparation, interpretation, mask/exclusion repairs and the CLI-doc
  repair into one incremental run-once checklist after the owner's normal push.
  Preserve existing linked anchors, completed source-bound evidence and separate
  native/live-agent/scientific gates; do not restart completed audit campaigns.
- Name the remaining Rust/freshness groups, previously skipped real-CLI class,
  synthetic tutorial and approved shell/MCP replays, platform/fault boundaries
  and manifest-backed return through Steffen. Documentation only; no new
  acceptance result, local Rust execution, push or dispatch.

## 2026-10-26 - Spell Out Primer Payload CLI Routes

- Replace the abbreviated `primer-payload-prepare|summarize|show|cancel` list
  with four complete command usages in the CLI manual. The existing Rust
  glossary coverage guard requires full paths and remains unchanged.
- Add a fast LF/CRLF-aware source check for every CLI glossary path, with the
  reported abbreviation as a negative control. No routing, engine, schema,
  confirmation or scientific behavior changes. Local Rust execution remains
  prohibited; the focused external rerun stays in Glen's handoff.
- Verification: 16 Python/source checks pass and one actual-CLI case skips;
  documentation status, maturity freshness and whitespace pass. Session-close
  has four OK, two expected dirty-worktree/manual-review warnings and no failures.


## 2026-10-26 - Execute Sequence-Design Approval And Parity Checks

- At `ab80743e` on macOS/arm64 with desktop defaults, pass 21 registry/adapter
  tests and one matrix-freshness test. Canonical matrix, 69-entry tutorial
  catalog and 30-chapter manifest checks pass without regeneration. The configured
  tutorial 06.07 companion passes 9/9, including four previously optional CLI cases.
- Rebase onto local main's RNA fixes, producing `98c9331a`. Default-feature
  locked/offline Cargo check and workspace formatting pass. Headless library
  filters pass sequence-design 32/32 and S1 14/14 with no ignored cases,
  including all five new approval boundaries, four MCP preview/apply parity
  tests and the unreconciled-state/MCP state-file controls. The earlier default
  library-test build was interrupted for rebase, not counted as a failed test.
- Record exact commands, sources, binary/lockfile hashes, toolchain, profile and
  feature scopes in the lifecycle proposal; reconcile the decision, editing
  plan, roadmap and single Glen handoff. No runtime fix, generated artifact,
  maturity or lockfile change was needed. Preserve the existing linker and
  headless unused-helper warnings rather than suppressing them.
- The owner approved local checks and removal of two inactive incremental
  caches only. Sources, active builds and untracked `output/` remain intact.
  Constructor/writer policy and S2 remain separately gated; no native GUI/cross-platform,
  full-suite, model, package, performance or scientific acceptance, push or dispatch.

## 2026-10-26 - Bind Payload Exclusions To Source Records And Policy

- Re-derive query/exclusion dispositions from the selected bound Phase 1 rows
  and captured preparation policy. Reject coherently rehashed manifests that
  hide eligible anchors, promote excluded ones, move exclusions between repeated
  read names/records, alter primer groups/reasons, or omit/duplicate observations.
- Share the existing anchor selection, primer-group/identity recipe and
  exclusion reason between writer and reader; pin the unchanged identity
  encoding independently. Enforce import record caps across completed units and
  exclusions, not just one file at a time. No valid wire/hash, Phase 1 data,
  biological threshold, confirmation or publication rule changes.
- Author nine additional Rust regressions and extend the optional real-CLI
  LF/CRLF replay with rehashed false-exclusion refusal and no-publication/source
  preservation assertions. These Rust/CLI paths are not locally executed.
  Independent Python pins/source checks do not establish runtime acceptance.
- Available verification across this continuation: 130 Python/source tests pass,
  one actual-CLI case skips; scoped rustfmt, documentation, maturity freshness
  and whitespace pass. Session-close: four OK, two intentional dirty-worktree/
  manual plan-fidelity warnings, no failures. No push or local Rust build/check.


## 2026-10-26 - Guard Primer Payload Mask Arithmetic

- Replace eager conditional mask arithmetic with one shared, validated payload
  geometry helper for preparation and manifest verification. Disjoint earlier/
  later hits are excluded before subtraction; empty, fully masked and reverse
  windows remain explicit. Invalid anchor/hit spans return a structured error.
- Guard zero/inconsistent expected-fraction denominators without eager division.
  No matching thresholds, Phase 1 bytes, scope, confirmation or publication
  rules change. No current-panel branch is added.
- Author five Rust regressions, including a 12,168-case basewise interval oracle,
  extreme coordinates and an all-anchor forward/reverse preparation/import
  round trip with original FASTQ removed before inspection. Add an independent
  Python arithmetic/source check; this is not Rust execution or acceptance.


## 2026-10-26 - Add Generic Primer-Free Payload Evidence (Experimental)

- Add strict Phase 2 schemas and separate verified query preparation: retained
  primary FASTA never reopens FASTQ; all-anchor replay requires explicit source
  mode and verifies complete source units. Opaque source/record/anchor IDs,
  competing primer groups and observed-primer masks prevent accidental pooling.
- Interpret explicit query-grouped PAF against content-bound annotations/FASTA,
  checking cg/cs spans, accounting and resource budgets. Retain best-equivalent
  segment alternatives, unavailable evidence, oriented seed observations and
  annotated splice compatibility without an aligner or mechanism inference.
- Export distinct-read partner profiles and separate primer/internal edge
  clusters with denominators, coverage deficits and maximum-span tolerance.
  Fresh staged artifacts, bounded inspection and request-bound cancellation use
  named non-project execution; generic MCP approval gates remain unchanged.
- Keep all panel/reference/cohort/policy choices data-driven. Phase 1 wire
  definitions and emitted TSV columns remain unchanged; its row decoder/header
  are reused. Initialize new optional result fields at existing constructor
  sites only; no GUI behavior is added. Refresh required registry projections.
- Author 20 Rust regressions, a synthetic tutorial 10.04 companion and optional
  actual-CLI replay; no private reads were processed. Local Rust execution,
  external canonical parity generation, native/live-agent and scientific
  acceptance remain pending. See the focused Glen handoff; no push or goal resume.
- Available verification: 127 Python/source checks pass, one actual-binary case
  explicitly skips. Scoped rustfmt, documentation status, maturity freshness and
  whitespace pass. Session-close: four OK, two intentional dirty-worktree/manual
  plan-fidelity warnings, no failures. This is not Rust or platform acceptance.

## 2026-10-26 - Plan Generic Primer Payload Partner Evidence

- Record the proposed seven-slice Phase 2 plan from Glen's supplied prompt,
  including verified query/anchor manifests, explicit reference/annotation and
  cohort bindings, PAF admission, ambiguity-preserving evidence, separate partner
  and edge counts, lifecycle/adapters and synthetic/external acceptance.
- Keep current panel names out of runtime policy, Phase 1 bytes unchanged and
  private data untouched. Identify primary-only FASTA and unverified inspector
  limitations before implementation. This is planning only, not a capability,
  acceptance result, release change or resumption of the paused goal.

## 2026-10-26 - Prepare Verified Primer-Free Query Copies

- Add strict Phase 2 data contracts and engine query preparation with explicit
  retained-primary versus original FASTQ replay modes. Bind selected source
  rows/anchors, preserve competing primer IDs and mask/exclude other observed
  primer intervals in new copies. Only EOF/hash-verified units publish.
- Reuse the unchanged Phase 1 TSV header/decoder and existing FASTQ/hash/control
  intake. No aligner, automatic input discovery, old wire change or project
  mutation. Six synthetic preparation regressions are authored; local Rust
  execution remains prohibited and acceptance is pending. Shared interpreter
  and adapter integration follows separately.

## 2026-10-26 - Require Approval For Sequence-Design Report Write Attempts

- Recheck Claude's six lifecycle findings at local main `b544a21b`. With explicit
  owner approval for slices 1--2, add a typed engine-owned approval facet only
  for Plan's optional report path. Any present path requires conversational
  confirmation; absent path adds none but cannot remove candidate/tool gates.
  Shared planner/auto-execution consumers reuse the parsed-command rule.
- Classify the static Plan operation/command family as External and require
  confirmation in detailed discovery, retaining optional artifact effects.
  Register the two already-implemented raw sequence-design IDs missing from
  the canonical list and reconcile their two shell-only matrix rows/counts;
  no new operation or maturity attestation is introduced.
  Preserve SaveFile, Apply, S1 and all unmigrated fallbacks; no solver, report,
  writer, checkpoint, reconciliation, autosave or destination-rule change.
- Author six Rust regressions for ordinary planner, forged/wrapped, cancelled
  report, path-presence and metadata/control boundaries. Flip the old with-path
  approval assertion without changing scientific/report/apply equalities.
  Reuse the existing synthetic tutorial fixture; no private inputs or new data.
- Reconcile the proposal, correct the overbroad S1 JS/Lua preservation claim,
  and explain write-attempt approval in CLI/protocol/tutorial 06.07 and the
  agent guidance/consolidated Glen handoff. Successful file publication is not a completed
  search. Constructor/workflow and alias/writer slices remain separate; no S2.
- Rust regressions and compiler checks remain unrun under the no-local-Rust
  restriction. Source implementation is not an executed security/native/scientific
  acceptance verdict. No push, model call, original Claude-prompt edit or private read.
- Local checks: 99 Python/source/teaching/checkout tests pass, four optional CLI
  replays skip; scoped rustfmt, documentation/maturity freshness and whitespace
  pass. The two matrix rows/counts follow canonical surfacing rules; exact Rust
  generator freshness still needs execution. Lockfile/maturity outputs unchanged.
  Session-close: four OK, two expected working-tree/plan warnings, zero failures.

## 2026-10-26 - Repair Five RNA Regression Fixtures Without Relaxing Guards

- Keep a real but deliberately malformed input in the overlap-refusal test so
  path preflight succeeds and the test reaches source admission before FASTQ
  parsing. Recompute the 200-template fixture's sequence-sharing diagnostics
  before resealing, preserving strict binding validation and all 200 members.
- Distinguish permitted core-boundary indels from evidence of primer boundary
  divergence: retain the original negative control and add an unambiguous
  three-base positive control. Inject a marker fault only after one verified
  unit for partial-retention coverage, and separately assert that a fault before
  EOF retains no unit. Keep publication reservation/sentinel assertions.
- Give the primer-trace glossary row-count smoke a concrete number and a file
  selection; test 0/4/1000 plus range-text, over-limit and missing-file refusals.
  Remove the already-reported unused test import. No production matching,
  validation, cancellation, confirmation or no-overwrite behavior changes.
- Add an independent tiny edit-distance oracle for the literal synthetic
  boundary controls. Rust execution remains unrun under the local restriction;
  source/Python checks do not establish that the reported full-suite failure
  is green. See the consolidated Glen follow-up for focused execution.
- Verification: 166 Python/source checks pass and five optional binary checks
  skip, including LF/CRLF coverage and the independent boundary oracle. Scoped
  rustfmt, documentation status, maturity freshness and whitespace pass.

## 2026-10-26 - Format Integrated Primer-Trace Adapters

- Integrate `gentle_rs_2_main` through `d17103f9`. The broader post-merge
  rustfmt check found formatting failures in 11 adapter/engine/test files,
  outside the earlier new-module-only formatting check. Apply rustfmt only to
  those affected files as a separate follow-up; no runtime or matching-policy
  change, generated metadata refresh or local Rust build is introduced.
- The imported primer-trace regressions remain authored, not Rust/native or
  biological acceptance. Private inputs, unrelated output and the paused goal
  remain untouched; no push or Glen communication.
- Verification after formatting: 164 Python/source checks pass, five optional
  binary checks skip; scoped rustfmt, documentation/maturity freshness and
  whitespace pass. Session-close: four OK, two expected warnings, no failures.

## 2026-10-26 - Expose Typed Primer Trace Discovery Examples

- Add request/operation examples to the existing seven primer-trace capability
  descriptors, reusing canonical types and policy/budget defaults. Keep oligos,
  digests/checksums/cancel path and completion unset; label every example as
  unresolved input and make orientation/default caveats explicit. No new command, model,
  matching policy, kit assumption, approval bypass or scientific claim.
- Author one shared-type/parser/approval regression, including refusal of the
  incomplete inline panel even with explicit sealing and refusal of cancellation
  without a reviewed marker target; extend the existing
  fast source guard. Explain preparation in protocol/CLI/tutorial 10.04 and
  Glen's consolidated checklist. All 25 primer-trace Rust regressions remain
  unrun under the standing no-local-Rust restriction; private data untouched.
- Verification: 164 Python tests pass, five optional binary checks skip; the
  focused 45-test source suite, scoped formatting/syntax parsing, documentation
  status, maturity freshness and whitespace pass. No lockfile, maturity
  projection, native, model-execution or scientific acceptance change.

## 2026-10-26 - Preserve Primer Trace Outcomes In Agent Feedback

- Rebase primer tracing onto `4acee734`, retaining RNA-screen work profiles,
  summary evidence and both consolidated verification checklists.
- Interpret full trace and compact managed receipt outcomes in agent feedback:
  cancellation stays cancelled, control errors stay failed, unknown/missing
  schemas or outcomes fail closed. Successful report inspection is distinct
  from the retained run's outcome; no biology or matching policy changes.
- Author synthetic managed-worker regressions for partial verified units under
  a held project write lock and compact output surviving project replacement
  and late Cancel after publication. Together with the feedback matrix these
  bring primer-trace Rust regressions to 24, still unrun under the standing
  no-local-Rust restriction. Private data and owner output remain untouched.
- Integrated-source checks: 164 Python tests pass, five optional binary checks
  skip; scoped rustfmt, documentation/maturity freshness and whitespace pass.
  `Cargo.lock` is unchanged. These checks are not Rust/native acceptance.

## 2026-10-26 - Bind RNA Source Overlap To Genomic Exons And Transcript Strands

- New panels bind an explicit exon-based admission rule, composing record-anchor
  orientation and template strand rather than comparing extraction directions
  or whole-record flanks. Same-strand exon overlap remains a refusal; annotated
  antisense overlap becomes a digest-bound diagnostic. Unknown/unmappable
  geometry retains a disclosed conservative fallback. Existing source-record,
  forward-DNA and declared-gene checks stay independent and unchanged.
- Retain the assessment in summary JSON, shared inspection/capability discovery
  and thin native projections. Update tutorial 10.04 with coordinate/orientation,
  antisense and explicit-rebuild guidance. Historical absent fields retain the
  former rule and exact hashes; no automatic upgrade, nomination, count, budget
  or intake-policy change is introduced.
- Author eleven inline synthetic Rust regressions for reflected extracts,
  antisense invariance, disjoint/adjacent exons, fallback/identity checks,
  historical wire compatibility, honestly rehashed tampering and summary access
  with/without verified units. Rust/native/CI verification remains with Glen/CI;
  no private sequencing data, push or paused-goal resumption.
- Offline verification: 115 Python tutorial/source/LF-CRLF checkout/maturity
  checks pass, plus scoped rustfmt, documentation status, maturity freshness
  and whitespace. Session-close has four OK, two expected warnings and no
  failures. No Rust/native or release-acceptance claim follows.

## 2026-10-26 - Observe RNA Work And Preserve Summary Sequence Evidence

- Add optional deterministic index and verified-file work profiles without
  changing panels, candidates, keys, sidecars, hard budgets or intake policy.
  Bound peak-ID retention and omit legacy absence. Project these observations
  through shared inspection and the thin native inspector, with no timing or
  calibrated performance claim.
- Retain shared-sequence groups and per-set citations/common-sequence flags
  in summary JSON/TSV. Historical panel evidence stays unknown; matching RNA
  is not physical gene identity, an explanation of ambiguity or reassignment.
  Add consistency checks and synthetic known/unknown/different-sequence,
  zero-unit and tamper regressions without relaxing source admission.
- Author real-base substitution/indel scripts and profiling equivalence tests;
  update tutorial 10.04 and the consolidated Glen handoff. Rust/native/CI
  verification remains external; no private reads, push or goal resumption.
- Verification: 114 Python source/tutorial/LF-CRLF checkout/maturity checks,
  scoped rustfmt, documentation status, maturity freshness and whitespace pass.
  Session-close reports four OK, two expected working-tree/manual-plan warnings
  and no failures. The 19 new Rust regressions remain authored, not executed.

## 2026-10-26 - Add Separate Primer-Anchored Read Trace Phase 0/1

- Add sealed explicit-oligo panels, digest-bound requests, local matching,
  independent evidence axes, file/read receipts, per-primer hit histograms and
  opt-in payload FASTA. Exact scans cover the read; bounded Myers approximate
  scans recover indel-aware boundaries. Contiguous core/probe evidence retains
  all templates; handles and payload-only matches never become target proof.
- Reuse strict FASTQ/EOF hashing and cancellation/publication primitives,
  retaining quality only for the new consumer. Existing RNA-screen and legacy
  interpretation calculations/schemas are unchanged. Missing/ambiguous inputs
  are not boundary divergence; multiple-anchor payloads remain unsegmented.
- Add shared shell/CLI and generic MCP/agent operations with explicit artifact
  approval, a named managed artifact-only binding, bounded inspection and
  project-file preservation. No new GUI or generic lifecycle-policy migration.
- Revise the forwarded prompt's unsupported all-44-mer assumption, define
  orientation/probe tolerances, and add a synthetic tutorial 10.04 addendum and
  consolidated Glen checks. Biological defaults/axis policy remain proposed;
  no kit identity, real-data, scientific or performance acceptance is claimed.
- Rust regressions are authored but unrun under the task's no-local-Rust
  instruction. Verification results are recorded in the revised plan/handoff;
  no private sequencing input, original order workbook, push or publication.
- Local verification: 162 Python checks passed, five optional binary-dependent
  skips; documentation/maturity freshness, scoped rustfmt and whitespace pass.
  Twenty-one new Rust tests remain unrun. Session-close: four OK, two expected
  dirty-tree/plan reminders, zero failures. Local main's later `4acee734` is not
  accepted by these baseline-`adacb2bc` results; integrate before Glen's run.

## 2026-10-25 - Separate Shared RNA Sequences From Source Identity

- Add optional digest-bound cross-locus mature-sequence groups to new panels,
  exposed by shared inspection and thin native preview/inspection views.
  Preserve all qualifying members and count each ambiguous set once; matching
  mature RNA does not establish duplicate physical sources. Unequal extracts
  with repeated declared gene/assembly identity keep the existing refusal.
  Historical omitted fields/hashes and legacy screening policies stay intact.
- Author synthetic different-extent duplicate, distinct-gene shared-sequence,
  exactness/order/tamper/legacy-byte and summary-count regressions. Pin complete
  legacy single-gene/sparse report preservation across file-only panel building
  and no-op expansion, retaining scientific fields and narrowly handling clock/
  request-mode differences. Update tutorial 10.04 and the Glen handoff.
- Rust/native verification stays with Glen/CI; no real reads, budget/index
  changes, identity inference, goal resumption or push.
- Verification: 113 Python source/tutorial/LF-CRLF checkout/maturity checks,
  scoped rustfmt, maturity freshness and whitespace pass. Session-close has
  four OK, two expected working-tree/manual-plan warnings and no failures.
  These do not execute the newly authored Rust assertions or native views.

## 2026-10-25 - Record Reported Focused macOS Labware Verification

- Retain the owner-forwarded Claude report at `39ac4e44`: protocol labware
  14 passed, render labware 4 passed, root filtered tests 289 passed, and
  Python/OpenSCAD 11 passed without skips. Actual OpenSCAD template rendering
  is reported; GENtle-exported files and physical fit were not tested by it.
- Update the labware README, consolidated Glen handoff and existing roadmap
  line so the strip repair no longer awaits its first reported focused rerun.
  Preserve full-suite/normal CI including Windows, nine legacy baselines,
  fresh exported-file renders and native GUI acceptance as open work.
- Attribute results to Claude's supplied summary, not a Codex rerun or a
  manifest-verified receipt; raw logs/toolchain details were not supplied.
  No runtime, geometry, generated artifacts or release/scientific approval
  change. No local Rust build, OpenSCAD rerun or push.

## 2026-10-25 - Accept Owned Semantic GUI Test IDs

- Let the GUI-test metadata wrapper own validated semantic IDs so dynamic RNA
  panel control IDs compile under `gui-test-support`; static IDs retain the
  same validation and serialized values.

## 2026-10-25 - Isolate Restricted RNA-Panel Test Artifacts

- Fixed the restricted-transcript-selection regression to write its second
  synthetic panel/input pair under a fresh subdirectory. The prior fixture
  reused the first panel path and therefore correctly triggered GENtle's
  no-overwrite guard before testing the intended competitor-selection rule.
- Production screening, publication and no-overwrite behavior are unchanged.

## 2026-10-25 - Record Permission For Cross-Ladder Gel Residuals

- Record the owner's decision that residuals across different ladders are
  acceptable. Update the active gel contract, comparison plan, tutorial 10.03,
  figure interpretation limits, roadmap and consolidated Glen checklist so
  this settled question is not presented as awaiting approval again.
- Retain each calibration/source, compatibility checks, gaps and warnings.
  Coefficients, background/marker masks and quantitative interpretation remain
  undecided; no implicit alignment, fitting or approval of synthetic `1/-1` for
  real samples follows. Existing public comparisons still perform no subtraction.
- Add a source-only policy/discovery regression. No engine arithmetic, frozen
  receipts, scientific figures, generated metadata or saved results change;
  native/platform/scientific acceptance remains separate. No local Rust, new
  real-data analysis, lifecycle implementation, capture, push or dispatch.
- Verification: all 55 source/fixture Python tests, documentation status and
  whitespace checks pass. Original scientific assets/receipts remain unchanged;
  roadmap stays 400 lines. These are not executed Rust or native acceptance.

## 2026-10-25 - Propose Request-Aware Preview Lifecycle Policy

- Inspect local main `81b67504` and prepare a design-only proposal beginning
  with `PlanDnaSequenceDesign` with/without its report path. Separate project,
  artifact, reconciliation, undo/history, implicit autosave and conversation
  approval; preserve independent MCP gates and conservative legacy fallback.
- Record current constructor repair, with-path shell exemption, direct-op
  autosave and metadata contradictions instead of calling the future policy
  implemented. Identify output/project aliasing, cancellation, mixed workflows
  and source-bound report/approval tests as explicit review boundaries.
- Prepare the owner's forwardable read-only Claude prompt and link the draft
  from the existing pre-S2 prerequisite. No Claude invocation/review, runtime,
  metadata/generated artifact, durable policy, tutorial, solver, dependency,
  biological or release change; no Rust execution, push, capture or dispatch.
- Verification: 48 source/tutorial Python checks, documentation status and
  tracked/new-document whitespace checks pass. These are planning checks,
  not execution of the proposed lifecycle or source-matched Rust acceptance.

## 2026-10-25 - Clear Stale RNA Draft Errors After Successful Retry

- Clear an earlier draft load/save error only when a later draft operation
  succeeds. Failed loads keep the current request and its review intact;
  successful loading still clears serialized panel pins and requires fresh review.
- Author native-path missing/invalid-file/retry coverage with CRLF/shebang JSON,
  quoted Unicode paths, unchanged source bytes and no project/history/output
  mutation. Extend held-screen model-Stop/project-replacement coverage to both
  marker-backed and markerless requests. Rust/native execution remains with
  Glen/CI; no local Rust build, private inputs or push.
- Verification: 111 Python source/maturity/LF-CRLF checks pass, plus scoped
  rustfmt, documentation status, maturity freshness and whitespace. Session-close
  reports four OK, two expected worktree/manual-plan warnings and no failures;
  the roadmap remains 400 lines. No current-source Rust/native pass is claimed.

## 2026-10-25 - Close Historical RNA Source And Strand Gaps

- Count a legacy sparse target as found only after its strand filter, while
  retaining already-present eligible lanes. Add a synthetic both-strand/present-
  lane regression; no winner-selection, posting cap or legacy default changes.
- Bind new loci to optional uppercase-forward-DNA hashes and flag equal DNA
  across independently annotated source IDs even without anchors. Historical
  panels omit the field and retain their digests/unknown duplicate coverage.
  Add restricted-competitor, repeat and legacy-source nonclaims to new reports.
- Keep resource budgets and failure semantics; expose observed posting hits in
  the anchor diagnostic and use checked run-wide key-byte admission. Author
  default-budget/shared-isoform, restricted-selection, no-anchor duplicate,
  legacy-byte, cumulative-key, whole-gzip-member loss and opposite-orientation
  tests. Empty reads remain hard refusals. Tutorial 10.04 explains these limits
  and keeps a position-index rewrite conditional on measurements/equivalence.
- Rust/native verification and authorized real-library calibration stay with
  Glen/CI. No private reads, forced isoform assignment, POD5, trimming, new
  continuation policy or previous-goal resumption.
- Verification: 111 Python RNA/tutorial/checkout/maturity checks, scoped
  rustfmt, maturity freshness and whitespace pass. Session-close reports four
  OK, two dirty-tree/manual-plan warnings, no failures and a 400-line roadmap.
  The separate labware mesh attempt remains blocked by OpenSCAD/Qt's processor
  requirement; no Rust/native acceptance is inferred.

## 2026-10-25 - Add A Derived Square-Cell Storage Box

- Add `safe_lock_storage_box_derived` through the existing rack exports, shared
  parser/generic operations and native template dropdown. Reuse grid admission
  and drawing profiles with explicit engineering assumptions for square cells,
  dividers, floor and lid; no commercial-box or physical-fit model is claimed.
- Include optional `storage_box` dimensions only for the new template; preserve
  old template fields/geometry and the original bore generator. Box SCAD has
  separate box/insert/lid modules, all grid cells including blocked positions,
  and no cylindrical bores. SVGs visibly disclose their round position markers.
  Refuse compact-pitch overrides and invalid source geometry before writes.
- Author protocol/engine/shell/GUI regressions for variable grids, dimensions,
  refusal diagnostics, metadata/legacy omission, disclosures and shared routes.
  Add Python/OpenSCAD checks over the actual SCAD template with literal derived
  parameters; these do not run the Rust exporter or qualify fit/temperature.
  Rust/native and legacy byte-baseline verification remain Glen/CI work.
- Verification: 19 focused Python source/maturity checks, scoped rustfmt and
  unchanged SCAD source-template projections for three existing carriers pass.
  Refresh only the four maturity projections required by updated glossary usage.
  The full 11-test labware command cannot pass here: the installed OpenSCAD/Qt
  aborts before reading old or new models (`Incompatible processor ... neon`).
  Seven source tests pass; all four mesh-test methods remain unaccepted. No
  exporter, physical-fit or Rust pass is inferred from those source checks.

## 2026-10-25 - Build Compact Carrier Disclosures Explicitly

- Construct conservative/compact nonclaims and assumptions directly instead
  of overwriting vector positions. Preserve wording, order and geometry for
  existing templates, including the conservative fields shared by compact ones.
- Extend the existing compact-pitch export regression to compare the first two
  nonclaims against the conservative spec. Rust/export-byte verification remains
  Glen/CI work; no local Rust/native run or push.

## 2026-10-25 - Pin S1 Inspection Of Unreconciled Projects

- Reconcile Claude's landed-S1 review against `09e62b3f`. Existing loaded
  fixtures already exercise unreconciled state; add an explicit both-strand,
  inline/loaded success/refusal regression with independent lineage/container
  repair controls. Strengthen the distinction between uppercase returned
  alleles, uppercase source DNA and the retained inline target spelling.
- Name the half-open window end without changing its value or bounds. Clarify
  S1-only no-reconcile/no-save policy and future indel normalization wording.
  Defer a broad lifecycle helper pending explicit policy review: registry
  `ReadOnly` also includes file writers, and legacy preview rules differ.
- Record the bounded Glen/CI rerun and pre-S2 policy prerequisite. No registry,
  confirmation, history, persistence, serialized report or biological behavior
  changes; no local Rust execution, push, capture or new release gate.
- Verification: 48 source/tutorial Python checks, documentation status,
  rustfmt and whitespace pass. These do not execute the new Rust assertions;
  their integrated execution remains in the consolidated Glen/CI request.

## 2026-10-25 - Align RNA Rehearsal Fixtures With Bound Result Contracts

- Repair glossary flag fixtures with a hand-crafted typed RNA result binding
  and the required `--request` companion for draft `--save`. Add a focused Rust
  parser regression retaining invalid-binding and missing-mode refusals; do not
  skip flags, loosen JSON parsing or allow draft saving on scientific execution.
- Reopen the MCP screen using its receipt-bound report path, not a temporary
  directory alias that differs on macOS. Require the forged-hash case to fail
  specifically on content binding. Keep exact location comparison in production.
- Update summary and MCP parity expectations for request-bound provenance:
  changed output paths/report ordering legitimately change submitted-request and
  content hashes. Independently compute those expected hashes and compare full
  records, including counts, ambiguity, source provenance and table receipts.
  Validate each request/result binding and compare MCP/direct verification on
  the same bound summary. Preserve LF/CRLF, no-input-reread, tamper, incompatible
  policy, confirmation and unchanged-state checks. Production is unchanged;
  Rust execution remains external, with no local build or push.
- Verification: 108 Python source/maturity/LF-CRLF checkout checks, scoped
  rustfmt, documentation status, maturity freshness and whitespace pass.
  Session-close: four OK, two expected dirty-tree/manual-plan warnings and no
  failures; roadmap remains 400 lines. No current-source Rust pass is claimed.

## 2026-10-25 - Admit RNA Draft Loads Independently And Clarify Cancellation

- Defer read-only screen-draft `@FILE` I/O to a bounded shared metadata loader;
  native Load uses parsed observation admission without an execution slot or
  live-project baseline. Keep JSON-file shebang/LF/CRLF support, the 128 MB
  source budget, the existing 16 MiB service-result limit and save approvals.
- Author held-worker regressions for busy-slot/locked-project native loading,
  lazy missing/invalid/oversized metadata and explicit agent-command cancellation
  with/without a marker. Test artifact-screen survival across model Stop/project
  replacement, retained partial bindings and unchanged live history. Existing
  post-publication cancel and project-bound owner-change guards remain intact.
- Tutorial 10.04 distinguishes model Stop, pending-command Cancel and marker
  control, removes obsolete CLI-only claims and keeps marker failures visible
  without a silent fallback. Record the same boundaries and Glen/CI checks in
  the interface docs and implementation ledger. Rust/native verification remains
  unrun locally; no private reads, previous-goal resumption or push.
- Local verification: 108 Python tutorial/source/checkout/maturity tests pass,
  as do scoped rustfmt, maturity freshness and whitespace. Session-close reports
  four OK, two dirty-tree/manual-plan warnings and no failures; roadmap remains
  400 lines. Unrelated `outputs/` is preserved.

## 2026-10-25 - Repair Native RNA Module Paths And Command Baseline Types

- Fix the owner's E0583 by explicitly binding the path-loaded native RNA
  workspace to `rna_panel_ui/processing.rs`, and that file to its existing
  `processing/evidence.rs` child. The missing processing methods were cascades;
  keep their handlers rather than replacing calls or disabling the workspace.
- Rename the worker's numeric journal baseline so it no longer shadows the
  optional admission baseline used by the project-commit guard. Preserve absent
  admission/replaced-instance refusal, operation counts and independent artifact
  retention; no stale/cancel/lock guard, public contract or dependency changes.
- Add LF/CRLF source regressions for the complete native module-path chain and
  distinct baseline roles. Both fail before the repair and pass afterward;
  all 19 RNA tutorial source checks and scoped rustfmt pass. These are not
  compilation or native acceptance. No local Rust build/test/check or push.
- The 12 capability-maturity checks, source freshness, documentation status and
  whitespace also pass. Rustfmt resolves the full native module tree. Session-
  close: four OK, two expected dirty-tree/manual-plan warnings, no failures;
  roadmap remains 400 lines. Unrelated paper, private inputs and outputs remain.

## 2026-10-24 - Complete The Native RNA Tutorial Rehearsal

- Reuse shared synthetic-demo preparation in the native workspace. Its starter
  now has exact toy gene IDs and a stored resolved gene set, enabling the same
  native binding/build path as real references without private reads or a shell.
- Extend tutorial 10.04 from preparation through request review, nonmodal runs,
  bound prefix inspection and summary/table export. Add semantic outcome/hash
  bindings, typed manual checkpoints, capture requirements and a Glen/CI handoff.
  Catalog/readme and actual menu/palette oracle expose the five added native
  command paths; scientific routes and approvals remain unchanged. Refresh
  maturity source hashes. Raw-operation surfacing stays separately classified.
- Author an app-route regression holding the live project write lock through
  screen, poll, bound reopen and summary; retain classes/unknowns with no journal
  mutation. Add metadata/projection checks. Rust/native/live-agent checks and
  screenshots remain Glen/CI work, not an asserted GUI acceptance pass. No
  private input, queued scheduler, result graph attachment or push.
- Verification: 104 Python source/checkout/maturity tests, scoped rustfmt,
  maturity freshness and whitespace pass. Canonical Rust generator, compilation,
  native/platform scheduling and live-model acceptance remain unrun locally.

## 2026-10-24 - Native RNA Evidence Inspection And Summary Export

- Add Inspect/Export pages over the existing shared operations, with automatic
  bound reopening of published runs/summaries and explicit saved-file reopening.
  Preserve submitted/effective identities, verified/missing inputs, failed-control
  diagnostics, sample coverage and every class/member set; do not assign isoforms.
- Keep nomination prefix inspection bounded/unverified and summary-table checks
  explicit, background and separate from original-read verification. Subsequent
  inspection retains the viewed hash; changed metadata cannot silently replace
  the prior snapshot. Virtualized count tables avoid dropping stored rows.
- Review explicit summary sources/output before file writing; core compatibility,
  duplicate checks and immutable publication remain shared. No graph attachment.
  Authored shared-report projection/export-review tests await Glen/CI Rust/native
  execution. Tutorial 10.04 now explains these native controls.

## 2026-10-24 - Native RNA Screen Setup And Monitor

- Add native Screen/Runs pages over the same app command service: explicit file,
  sample/checksum/policy binding, inspected panel pin, immutable reviewed Run,
  fresh paths and request-bound cancellation. Closing keeps work alive; cached
  read-ahead/reads are not completion or checksum acceptance. File-only outcomes
  remain separate from live project edits and graph attachment.
- Add shared metadata-only draft load/save under `panel-screen --request`, with
  fresh atomic saving, agent write confirmation and no FASTQ admission/IO.
- Author synthetic review/edit, close, semantic-target, draft LF/CRLF/quoted-path
  and approval tests. Rust/native checks remain Glen/CI; inspector/export and
  complete tutorial acceptance continue in the active plan.

## 2026-10-24 - Retain Bound File-Only RNA Results

- Classify only standalone screen and summary export as artifact-only managed
  work. Retain validated published results without merging their private journals
  into the live project; ordinary mutation/stale-owner safeguards remain intact.
- Preserve engine-published outcomes across late host cancellation, retaining
  cancelled/control-error reports as evidence with distinct lifecycle states.
  Bound small envelopes retain oversized file-only results without truncating
  the scientific report. Independent bounded observation/control lanes remain
  available when execution slots or the live project lock are occupied.
- Add optional reviewed-panel digest admission, submitted/effective request
  identities and bound report reopening on shared inspection routes. Omitted
  optional fields preserve legacy request/cancel/report bytes. Plain metadata
  inspection never reruns admission or rereads a changed manifest/FASTQ.
- Correct the existing registered-panel build's shared-shell mutation feedback;
  it remains a normal guarded project commit, not part of the file-only allowlist.
- Author synthetic channel-controlled concurrency, late/partial cancellation,
  control-error, capacity, provenance/tampering and LF/CRLF legacy regressions.
  Rust/native execution remains Glen/CI work; the subsequent native form,
  monitor, inspector/export and full 10.04 rehearsal remain in progress.
- Verification: 89 Python source/tutorial/checkout tests, scoped rustfmt,
  capability-maturity freshness and whitespace pass. This is not Rust/native
  acceptance and does not establish live-agent responsiveness or throughput.

## 2026-10-24 - Reconcile The Landed Gel-Density Review

- Recheck Claude's positive review against `08b29ad6`; retain the existing
  verified density projection, legacy output and explicit GUI/CLI defaults.
  No algorithm, renderer, tutorial, stored result or scientific policy changes.
- Clarify in GUI Help that summary and QQ wait for successful comparison
  verification. Failure exposes no trusted numbers; raw CLI inspection remains
  diagnostic. Extend the existing consolidated Glen checklist with this native
  behavior, mode/export parity and stale-result checks, not a new audit campaign.
- Link the existing `91070ae4` catalog repair and recorded six-test protocol
  pass without reclassifying older failed runs or claiming current full-suite,
  platform, native, scientific or release acceptance. Real-data subtraction
  remains undecided; no new Rust execution, push, capture or dispatch.
- Verification: 54 source/fixture Python tests, documentation status and
  whitespace checks pass. Session-close: four OK, two expected intentional-tree/
  manual-plan warnings, zero failures; roadmap remains 400 lines.

## 2026-10-24 - Native And Shared RNA-Panel Preparation

- Add Genome > RNA Read Panel, command-palette and shared UI-intent access for
  editable multi-locus preparation: refresh loaded annotations, review identities
  and transcript competitors, fill explicitly declared missing provenance, open
  a saved panel and build a new version. Geometry failures remain visible and
  unknown identities stay blank. No reads are run by these controls.
- Share read-only `panel-build --list-sources` discovery with CLI/agents/scripts
  and MCP's shell-plan route. Extend the existing build request with optional
  `base_panel_path`; verify original loaded source hashes, reject duplicates,
  and never overwrite/reinterpret old panels or counts. Explicit recomposition
  handles source edits/removal. GUI work runs on history-free snapshots.
- Reuse stored gene-set resolutions as targets, with exact report hashes,
  annotated stable-ID/source binding and explicit reference-context checks.
  Unresolved, missing or ambiguous mappings cannot become empty biological
  results. Discovery's source hashes also reject feature-ID drift.
- Add opt-in undoable project registration through that same build operation;
  GUI and SVG graphs show set/source/parent relationships and reference counts,
  not read support. Reopen saved panel snapshots from the graph, including after
  file relocation; extension still requires the actual file/current sources.
  Project undo never deletes exported panel files. Legacy file-only behavior
  and omitted optional-field digests remain unchanged.
- Extend tutorial 10.04 with native steps, the ten requested names, CLI/agent
  equivalence, immutable extension and changed-competitor cautions. Author
  synthetic 10-to-20-locus, stale/duplicate/LF-CRLF, GUI/shared-shell and MCP
  source-discovery tests. Rust/native acceptance remains Glen/CI work; no
  private reads, local Rust build, push or prior-goal resumption.

## 2026-10-24 - Read The GUI Manual In Small Sections

- Address the owner's blocked-wheel report: Help previously laid out all of
  `docs/gui.md` on every scroll frame. Keep that single source, but index it
  once per content change and render only the selected section. Add a section
  picker, previous/next navigation and numbered continuations for large
  sections, using complete Markdown blocks/top-level bullet items as boundaries.
- Preserve code, tables, nested items, cross-page reference links/footnotes,
  relative-link routing, full-manual Find and complete-source copying. Find
  chooses the section containing each match; selectable text is section-local.
  Existing tutorial/other-manual navigation, fonts, engine state and scientific
  exports are unchanged. Do not enable the vendored renderer's explicitly
  buggy scroll-virtualization API or duplicate the manual into generated files.
- Add deterministic source-coverage, LF/CRLF, cache-invalidation, search,
  navigation and real Help-renderer wheel-input regressions. Native macOS/
  Windows/packaged responsiveness remains a separate check, not a timed claim.
- Verification on macOS, Rust 1.100.0-beta.5, `2a37ae8d` plus this change:
  all 62 focused Help tests pass, including six new pagination/hosted-window
  regressions; 75 checkout and 18 startup-summary Python tests pass. Locked
  offline Cargo check, rustfmt, capability freshness and whitespace pass.
  Retain the nonfatal macOS oversized-unwind-table linker warning separately.
  Session-close: four OK, two expected intentional-worktree/manual-plan
  warnings, zero failures; roadmap remains 400 lines. No full-suite,
  physical/native-device or packaged performance acceptance is claimed.

## 2026-10-23 - Correct PCR-Strip Journal And Parser Regressions

- Address Glen's two isolated `fc75114a` test failures without production
  changes. Count the 16 successful model exports as 16 journal receipts while
  retaining unchanged project state and byte-identical repeated exports.
  Every invalid-count refusal must preserve the journal and sentinel file.
- Exercise invalid `tube_count` types through generic shell parsing followed
  by operation execution: parsing retains the JSON, deserialization refuses
  negative, fractional and string values. Preserve the quoted output path,
  existing model bytes, project state and history on refusal. Keep valid-count,
  legacy serialization and capability assertions. Rust reruns remain external;
  no local build, push or artifact regeneration is performed.
- Verification: six scoped labware source checks, rustfmt, documentation status,
  capability-maturity freshness and whitespace pass. Session-close reports four
  OK, two expected dirty-tree/manual-plan warnings and no failures; roadmap
  remains 400 lines. No Rust/runtime acceptance is claimed.

## 2026-10-23 - Preserve Verified FASTQ Units On Mid-Run Marker Errors

- Stop post-start marker faults with explicit `status=control_error`, preserving
  only checksum-verified closed file units and discarding the unfinished unit.
  Retain a bound code/message/path/phase/file diagnostic in screen reports and
  summary source runs; summaries stay partial, and screening feedback is failed,
  not authorized cancellation or successful analysis. Emit a result warning.
- Preserve preflight refusal, matching pre-start cancellation, normal marker
  polling cadence and hard parse/checksum/resource/publication errors. Absent
  optional diagnostics preserve historical v1/v2 report digest encoding. No
  automatic retry, reconciliation, index rewrite or new read class is added.
- Extend tutorial 10.04 with visible symptoms, three observation phases,
  inspection, retained-count interpretation and fresh-path recovery. Add the
  separately reviewed teaching cautions about restricted competitor sets and
  cumulative class-key budgets; do not change selection/index/legacy behavior.
- Author deterministic boundary/intake/finalization/zero-unit fault tests,
  malformed/nonregular markers, genuine cancellation, preserved hashes and
  partial summaries, failed-screen versus completed-inspection feedback, hard
  non-control failures and MCP inspection/export parity. Rust/native/real-data
  verification remains Glen/CI's; no private inputs, goal resume or push.

## 2026-10-23 - Align Stored-Plan And RNA MCP Tests With Approval Policy

- Replace the obsolete shell-plan expectation that a parameter write succeeds
  without approval. Require refusal with unchanged state/history for both honest
  and falsely read-only candidate flags, then verify confirmed execution adds
  exactly one operation. Keep a separate genuinely read-only, unconfirmed test.
- Preserve the raw MCP `op` confirmation gate in the RNA rehearsal: first assert
  refusal and byte-identical project/report files, then approve verification and
  retain direct-engine payload parity, unchanged report bytes and semantic
  project-state equality. No production gate, freshness or scientific assertion
  is weakened. Rust execution remains with the owner/Glen/CI; no local build,
  push or provider call is performed.
- Verification: 92 Python source/checkout checks pass, including LF/CRLF;
  scoped rustfmt, documentation status, maturity freshness and whitespace pass.
  Format one newly merged strip-test assertion as required by rustfmt.
  Session-close: four OK, two expected dirty-tree/manual-plan warnings, no
  failures; roadmap remains 400 lines. These are not Rust/runtime acceptance.

## 2026-10-23 - Use The Declared Hash Backend In RNA Table Verification

- Fix the owner's E0432: the RNA table verifier imported undeclared `sha2`.
  Use the root crate's existing `ring::digest` streaming SHA-256 context, as
  the FASTQ reader and digest helpers already do. Keep identical hash encoding,
  bounded reads, byte budgets, allowlists, size/mtime and symlink checks; no
  dependency, lockfile, result schema or stored digest changes.
- Remove the two unnecessary `Engine` imports added by the prior confirmation/
  starter repair; `GentleEngine::state` is an inherent method. Add an LF/CRLF
  source regression that fails before the backend repair and passes afterward.
  Existing artifact-verification Rust regressions remain the runtime gate;
  no local Rust build/test/check or push is performed.
- Verification: 35 focused source tests, scoped rustfmt, documentation status,
  maturity freshness and whitespace checks pass. These do not establish a
  current-source Rust compile or native artifact-verification pass.

## 2026-10-23 - Repair RNA Agent Confirmation And Tutorial Freshness

- Enforce the shared parsed-command mutation classification for shell/UI,
  raw-operation and workflow plan candidates before execution, regardless of
  model-supplied read-only flags. Preserve explicit candidate confirmation,
  nested-agent refusal, named read-only exemptions and direct MCP approval.
  Author real synthetic artifact denial/approval and read-only regressions;
  no candidate can downgrade a classified write by changing its metadata.
- Save the synthetic RNA starter through `GentleEngine::from_state` so its
  lineage/containers are already reconciled. Strengthen the existing MCP
  rehearsal with an idempotent-reload assertion; keep its scientific-payload
  parity and final unchanged-state assertions intact.
- Register tutorial 10.04 as explicitly unreviewed, with no invented Codex or
  human sign-off. Regenerate only catalog formatting with the existing
  `f37f7039` documentation binary (generator source unchanged); do not alter
  historical artifacts or suppress the extra review warning in the checker.
  Extend actual LF/CRLF checkout coverage to the new registration and canonical
  catalog bytes, plus source guards for both code repairs. Current-source Rust
  unit/native acceptance remains Glen/CI work; no local Rust build or push.
- Verification: 109 Python/source/LF-CRLF checkout tests pass without skips;
  scoped rustfmt, documentation status, maturity freshness and whitespace pass.
  Existing-binary catalog freshness and the full tutorial replay/check now pass;
  the two historical stale-human-review warnings remain explicit. The generator
  binary is from `f37f7039`, not a build of these agent/demo repairs. Session-
  close: four OK, two expected dirty-worktree/manual-plan warnings, no failures;
  roadmap stays at 400 lines. Preserve unrelated private data, paper and output.

## 2026-10-23 - Narrow FASTQ Co-Nomination And Inspection Repairs

- V2 screen/summary records preserve class plus member-set counts, name partial
  seed co-nomination honestly and retain v1 inspection without inventing lost
  class associations. No aligner, whole-read compatibility test, isoform resolver
  or molecule-count estimator is added; demo_1 explicitly shows the limitation.
- Preserve named uncompleted inputs and per-sample requested/verified coverage;
  unassessed samples have blank read counts, not zero. Keep resource-budget
  failure closed, now with file/read/record diagnostics. Throttle marker I/O
  and expose within-file processed-read/compressed-byte progress labelled for
  decoder read-ahead. Request-bound markers retain matching pre-start cancel
  and refuse stale/mismatched markers.
- Add opt-in `panel-show SUMMARY_PATH --verify-artifacts`: exact size/SHA-256
  verification of three allowlisted summary tables within 256 MB, separate
  from metadata display, original FASTQ and nomination sidecars. All routes
  remain shared and discoverable to inner/outer agents; writes still need approval.
- Update tutorial 10.04, source/catalog metadata and interface contracts;
  author regressions for v1/v2, joint counts, ambiguity, cancellation, progress,
  unassessed samples and table tampering/paths. Rust/native/real-data execution
  remains Glen/CI's; no private reads processed, old goal resumed or push.

## 2026-10-22 - Reconcile Glen's Two-Repair Verification

- Validate all 26 manifested payloads in the owner's 128,815-byte
  `gentle-two-repair-5ab0b02a-20261022.tar.gz`; retain archive/manifest hashes
  and source-bound results in the existing next-verification handoff.
- At `5ab0b02a`, Glen's Linux glossary 8/8 and protocol UI 2/2 pass; test-target
  GUI-support and all-features checks return 0. Same-source CI passes both
  repaired gates on Windows/macOS and completes Windows, Linux headless and
  release safety. Full Linux is skipped, not accepted.
- Preserve overall CI `39774820033` as failed: macOS stops later in the full
  suite, with no named test in the retained public receipts (HTTP 403). Do not
  invent a cause, reopen either completed repair or infer that subsequent
  provider/RNA changes are accepted. Keep disk-full warnings as environment
  observations; request no rerun of completed campaigns or shared-cache cleanup.
- Update active roadmap/handoff wording accordingly. RNA imports and their
  local source checks are separate; no local Rust, push or goal resumption.

## 2026-10-22 - Import RNA Panel JSON Values Explicitly

- The owner's local compiler reports E0425/E0433 in RNA panel inspection and
  its report-tampering test. Import `serde_json::Value` explicitly in both
  child modules instead of relying on the ancestor glob import. This is a
  missing name binding, not a dependency or JSON-contract change.
- Keep the existing inspection/tampering runtime regressions for Glen/CI;
  all six RNA tutorial source tests and recursive rustfmt pass. These checks
  do not establish Rust compilation. No local Rust build/test/check, private
  sequencing processing or push is performed.

## 2026-10-22 - Integrate RNA Panel And Resolve Its Child Modules

- Fast-forward main from `2ea67b1b` to `9a2594fc`, retaining the combined
  transcript-panel/FASTQ feature, synthetic tutorial 10.04 and its external
  acceptance limits. Preserve unrelated private data, output files and paper.
- Recursive rustfmt then fails to resolve the path-loaded RNA panel's bare
  child modules, looking for `analysis/input.rs`. Add explicit relative paths
  to `rna_panel/input.rs`, `tools.rs` and the test module, matching the existing
  sequence-design layout. No streaming, matching, approval or report semantics
  change. An LF/CRLF source-path regression fails before this repair and passes
  afterward; direct Rust compiler verification remains unrun.
- Verification after the repair: 117 source/metadata/checkout checks pass without
  skips, as do recursive rustfmt, capability-maturity freshness, documentation
  status and whitespace. Session-close reports 4 OK, 2 expected unrelated-dirty-
  worktree/manual-plan warnings and 0 failures; roadmap stays at 400 lines.
  Keep canonical Rust generation, runtime/CLI replay, native Windows handles,
  live-agent responsiveness and real-data calibration with Glen/CI. No private
  sequencing files, local Rust build, push, dispatch or goal resumption.

## 2026-10-23 - Export Ambiguity-Preserving FASTQ Read-Support Summaries

- Add shared `ExportRnaReadPanelSummary` and `rna-reads panel-export-summary`
  over explicit stored reports and their retained panel metadata. Export LF
  sample/transcript/ambiguous-set TSVs and a content-bound final JSON marker;
  no FASTQ or nomination-sidecar reread. Count singleton support separately
  from overlapping per-member ambiguous support; preserve exact sets without
  winners, fractional assignment, molecule-copy or expression claims.
- Validate common panel/full policy, source bindings, known sorted members,
  counts and checked arithmetic. Refuse duplicate compressed-input hashes,
  repeated reports, sample/barcode/priming conflicts and resource overflow.
  Cancelled sources stay partial; no-verified-file samples remain numerically
  unassessed. Fresh destinations/closed handles keep no-overwrite publication.
- Add inner-agent discovery/approval and MCP/shared-shell parity coverage.
  Reopen summaries using non-journaling `panel-show`. Keep handler changes thin;
  calculation lives in the separate engine analysis module. Add only required
  optional-result fields to existing exhaustive Rust literals.
- Extend tutorial 10.04 with an engine-generated summary request, spreadsheet
  table interpretation, explicit ambiguous A-or-B teaching and continuation
  limits. Give synthetic library read headers distinct identity so the demo
  does not submit byte-identical files under two sample names. Update scoped
  glossary/catalog/parity projections and their derived source hashes.
- Author seven synthetic summary Rust regressions and extend existing MCP/
  parser/agent tests; leave all Rust/native and canonical-generator execution
  to Glen/CI. No private reads, unrelated outputs, paused-goal change or push.
- Verification: 105 Python source/metadata/LF-CRLF checkout tests pass, with
  the six tutorial checks rerun after the final source/catalog edits. Scoped
  rustfmt, documentation status, maturity-source freshness and whitespace pass.
  Session-close: 4 OK, 2 expected pending/generated/manual-plan warnings,
  0 failures; roadmap stays 400 lines. These are not Rust/runtime acceptance.
- Retain the end-to-end, read-only Claude review prompt. Its initial CLI attempt
  failed authentication (HTTP 401); no second-opinion verdict is claimed.
  Match main's explicit child-path convention for both new summary modules;
  retain its existing JSON imports and source-scoped acceptance records.

## 2026-10-23 - Validate Reference-Bound SNV Intents Without Mutation

- Implement the owner-authorized S1 only: strict versioned request/report
  records compose existing reference/context primitives and share one bounded
  `EvaluateGenomeEditIntent` validator. Check exact source hashes, explicit
  inclusive anchors, both local orientations, one genomic-forward SNV and
  reconstructed desired DNA. Missing annotations remain unavailable; synthetic
  identity and caller-declared inline genomic identity remain explicit.
- Refuse stale/malformed bindings and ambiguous DNA. Loaded genomic input
  requires the newest typed retained provenance to be verified, complete and
  bound to the same versioned assembly/contig, interval and strand; do not
  fall back to older records or mix them through caller aliases. Unversioned
  catalog names do not authorize guessed accessions or provider lookups.
  Indels, circular/non-DNA input and editor feasibility are
  outside this slice. No network, project sequence, persisted report, file,
  mutation/structural revision or undo entry is created.
- Expose the existing generic operation across Shell/CLI/MCP/scripting and
  capability discovery. Preserve redo and legacy result deserialization;
  initialize the new optional result field at existing literals. Skip generic
  lineage/container repair for this inspection so even refused requests leave
  unreconciled state untouched. MCP retains
  its independent confirmation gate but does not create or rewrite state for
  this inspection. The CLI's separate legacy `op` route also withholds its
  usual state save; test actual LF/CRLF request-file loading, both progress
  paths, missing/existing project bytes and refusal. Preserve other operations'
  persistence and document the distinct CLI/shared-Shell result envelopes.
  Regenerate only the required canonical parity matrix.
- Document the implemented boundary, tested synthetic CLI payload, durable
  no-claims and separately authorized future S2. Keep the learner draft
  inactive, preserve unrelated output bundles and leave native/platform,
  scientific and release acceptance unclaimed.
- Rebase onto local main `2351fdcf`, preserving its Nanopore summary contract.
  Correct two upstream RNA-summary test calls from nonexistent `journal()` to
  `journal_len()` so the focused library test target can compile; no RNA
  algorithm, output or expected assertion changes.
- Verification on macOS 27.0.1 arm64, Rust 1.100.0-beta.5, local main
  `2351fdcf` plus this working change: 113 protocol tests (including two S1
  regressions), 13 S1 library/MCP tests, one CLI filesystem test and seven
  RNA-summary tests pass. Locked offline Cargo check, formatting, canonical
  parity generation, capability-maturity freshness and whitespace pass. The
  macOS linker emits its nonfatal oversized-unwind-table warning.
- The 95-test Python checkout/teaching run has 94 passes and one existing-main
  failure: `targeted_nanopore_fastq_panel` lacks a tutorial review-manifest
  entry. Do not manufacture a review or change unrelated tutorial metadata in
  this slice. Session-close: four OK, two expected dirty-tree/manual-plan
  warnings, zero failures; roadmap remains 400 lines. No full-suite,
  native-Windows/GUI, scientific or release acceptance is claimed.

## 2026-10-22 - Reconcile Claude's Base-Editing Software Review

- Verify the owner's forwarded reply against unchanged `2ea67b1b`; retain the
  original proposal in its prompt and record feedback plus revised decisions
  in the preparation brief. Claude reviewed source only, not the papers or
  experimental applicability. No direct consultation or runtime pass is claimed.
- Narrow proposed S1 to one read-only SNV, composing existing reference/context
  primitives with required-field validation. Specify checked inclusive-anchor
  conversion, engine-constructed projections, explicit error/refusal behavior,
  synthetic identity and independent ambiguity checks. Reuse existing ROI
  validation rather than treating permissive serde defaults as a proven live
  bypass; preserve legacy contracts and keep indels outside the first slice.
- Retain missing annotation as unavailable for sequence-only validation; require
  complete source/release only when bound. Require an exact explicit editor
  profile later without an impossible test of how a normalized guide's nuclease
  originated. Reuse DNA-design preview/stale-check patterns, not its private
  approval hash as laboratory approval or context equality as a full binding.
- Update the one related parking-lot item and the prompt's historical status.
  No source code, active tutorial, catalog, release gate, Rust execution,
  external-tool invocation or output bundle changes; implementation remains
  separately authorized and all scientific/native acceptance remains open.

## 2026-10-22 - Plan A Report-Backed Base-Editing Protocol

- Read the owner-requested Porto et al. review in its accessible PMC manuscript
  and inspect the current guide, oligo, bench-handoff and DNA-viewer contracts
  at `2ea67b1b`. Extend the existing preparation brief rather than creating a
  competing editing roadmap or treating generic guide intake as editor design.
- Specify the base-specific S1/S2/S4/S5/S6 sequence: reference-bound intent,
  reviewed/synthetic profiles, read-only SOP-bound protocol drafts, shared
  DNA-viewer/CLI/agent inspection and saved-result exports, then measured allele
  imports and an activated lesson. Keep feasibility, context approval,
  execution and functional evidence separate; do not invent laboratory values.
- Record the accessible Osgood et al. methods alternative: full access to the
  older L1 protocol specifically is not the only possible evidence route.
  Preserve exact-construct/source/correction review before biological presets.
  Update only the related parking-lot item; no editing implementation, active
  tutorial, generated catalog, release gate, Rust build, upload or tool execution.
  Optional Claude review is offered, not claimed; laboratory/native acceptance
  remains open. Existing local output bundles are untouched.
- At the owner's request, prepare a self-contained, read-only Claude review
  prompt identifying the uncommitted plan, original proposal, exact source
  baseline, reusable contracts and ten focused challenge questions. Keep the
  plan provisional pending the owner's forwarded reply; do not invoke Claude,
  implement a slice or claim that a review occurred.
- Verification: 20 tutorial-gap teaching/source tests pass, whitespace passes,
  and session-close reports four OK, two expected pending-change/manual-plan
  warnings and zero failures; roadmap remains 400 lines. No Rust/runtime test
  or experimental acceptance is claimed by these documentation checks.

## 2026-10-22 - Model Cut 0.2 ml PCR Strips

- Add the manufacturer-bound BRAND 781320 reference to the existing tube
  catalogue, citing page 6 and the raw SHA-256 of the official datasheet.
  Capacity is per tube; 9-mm pitch and the documented envelope remain distinct
  from explicitly illustrative transition, collar and bridge details.
- Extend `ExportTubeOpenScad` additively with optional `tube_count`: a strip
  defaults to eight and accepts one through eight contiguous retained tubes.
  Invalid counts refuse before overwriting files. The Rack workspace's tube
  models section offers the same bounded selection through the shared operation.
  No new inventory, rack geometry, operation name or shell parser is introduced.
- Preserve legacy profile/operation serialization when new fields are absent,
  individual-tube geometry and incomplete PCR-profile refusal. Author protocol,
  renderer, engine, shell and GUI-builder regressions with synthetic inputs.
- Verification: all nine Python/OpenSCAD labware tests pass, including finite
  bounds and connected geometry at every cut length. OpenSCAD required a run
  outside the sandbox after Qt's CPU-feature detection failed inside it. The
  mesh reader accepts optional OFF face colors. Rust tests/check/format and
  native GUI interaction are not run under the standing no-local-Rust limit;
  physical fit and cap/thermal/material qualification are not claimed.
- With owner approval, render and visually inspect PNG previews for one,
  three and eight tubes using the production SCAD template and the harness's
  literal dimensions/assumptions. All are fully framed; only internal bridges
  remain. Previews are kept outside the repository, not bundled as fixtures.
  This is template-level visual evidence, not execution of the Rust exporter
  or native GENtle GUI acceptance.

## 2026-10-22 - Isolate Provider Preview-Writer Test Sources

- Fast-forward local main to the owner's Windows LF-policy commit `1cfea9e3`;
  preserve the uncommitted owner lockfile byte-for-byte. Review the four
  reported failures against current source: `254091c7` already supplies numeric
  pitch smoke input, and `bfe685ed` already filters absent optional `.d` sources
  in the replacement/withdrawal fixtures. Do not weaken the real parser or
  explicit-source loader to repair obsolete test setup.
- Trace the remaining macOS `/etc` symlink failure to mixed test dependencies:
  preview/apply use a synthetic Context, while writing the preview rediscovered
  host-wide catalog sources. Factor the existing writer into a private helper
  with an explicit source list; use the fixture's own candidates in its reopen
  and no-overwrite checks. The public writer still discovers and validates all
  configured sources. Canonical root requirements and symlink refusal remain.
- Author Rust guards for exact file/directory catalog-destination refusal with
  unchanged source bindings, symlink destinations without overwriting source
  bytes, and an unrelated synthetic `/etc`-style symlink source ancestor that
  still fails closed without creating a preview. No process-global environment
  mutation or host-catalog access is introduced into these fixtures.
- An LF/CRLF source-only regression fails before the helper repair and passes
  afterward. Rust execution, including macOS reopen and native Windows path
  verification, remains external. No local Rust, push, dispatch or new candidate
  freeze; preserve unrelated paper/output files and historical evidence.
- Verification: 103 offline specialist-source/tutorial-checkout/labware-source
  tests pass without skips, as do scoped rustfmt and whitespace checks.
  Session-close reports 4 OK, 2 expected dirty-worktree/manual-plan warnings,
  0 failures; roadmap stays at 400 lines. The four incoming FASTA/TSV resources
  compare identically when ignoring only CR at line endings. The owner's
  uncommitted Cargo.lock retains SHA-256
  `7fb3e53f2911c07ffe55e437ee774473d22b045fa0bec9d10392564288a0095e`;
  it is neither changed nor included in this repair commit.

## 2026-10-22 - Reconcile Stashed LF Policy With Updated Main

- Resolve the owner's `stash pop` conflicts on `5ab0b02a`. Preserve the newer
  roadmap priorities and all upstream changelog entries; restore the local
  repository-wide LF policy and its separately source-bound Windows evidence.
  Keep the roadmap at 400 lines and historical verification claims unchanged.
- Include `.editorconfig` with the restored attributes, checkout regressions,
  fixture provenance and four formatting-only FASTA/TSV changes in the owner's
  requested commit. Preserve the retained stash as a recovery copy.
- Verification on native Windows 10, `5ab0b02a` plus the resolved LF changes:
  all 74 checkout tests finish in 261.634 s (72 passed, two host-restricted
  symlink cases skipped), including the LF/CRLF and staging boundary. The
  targeted LF-policy regression also passes separately in 11.774 s. Default
  `cargo check -q --locked --offline`, documentation status and whitespace
  checks pass. Exact comparisons retain every upstream changelog entry,
  roadmap priority and decision, plus the previously verified LF files.
  Pre-commit session-close: four OK, two expected pending-change/plan-label
  warnings, zero failures. Logs: local `target/stash-pop-resolution/`.
  Full Rust tests, all-features and release/native acceptance remain separate.

## 2026-10-22 - Compare Real Priming Profiles Without Subtraction In Tutorial 10.03

- Extend the existing public TapeStation replay with optional `--compare-priming`:
  six saved image-display profiles and all three within-cell pairs for each
  cell. Use retained C1/E1/G1 and D1/F1/H1 associations and their L1/L2
  calibrations; 100-5000 bp is requested, with unavailable edges retained.
  Reuse the engine for extraction, comparison and explicit-density PDF/JSON
  export; no new biological operation, statistics calculator or subtraction.
- Replay on the existing source-identified `40aa261d` macOS CLI, checking nine
  canonical implementation files against this checkout. Retain its binary hash,
  exact requests, six descriptive returns and four unaltered native-PDF page
  renderings, with provenance, scoped hashes and LF/CRLF coverage.
- Teach the unscaled-density versus normalized-shape distinction, both cells'
  manufacturer-like combined patterns, non-intermediate cell-2 median, QQ
  crossings and KS distance without p-values. Do not infer gene identity,
  fluorescence/yield, additive chemistry or custom enrichment. Keep original
  before/after evidence and real-data subtraction policy unchanged.
- This is a bounded existing-binary/tutorial return, not native GUI, platform,
  Rust-compilation, release or human scientific acceptance. No push/capture.
- Pre-rebase verification: the opt-in real CLI replay completes all six pairs; the
  unchanged default CLI sizing replay passes separately. The four fast suites
  run 133 cases with 6 expected skips; all executed cases pass. Visual contracts
  (68 tutorials / 95 assets), retained PNGs, LF/CRLF hashes and whitespace pass.
  No local Rust compilation/check or native GUI session is run.
- Rebase integration retains main's LF policy, provider-fixture and lockfile
  updates. Use its existing unprotected-checkout helper only in the new
  negative fixture, so the global LF fallback does not mask a missing scoped
  hash rule. Production checkout policy and retained evidence stay unchanged.

## 2026-10-22 - Screen Independent RNA Loci Directly From FASTQ/Gzip

- Add portable source-bound multi-locus panels, one combined packed-word index
  and Rust-Bio seed chaining. Retain all qualifying transcript/orientation
  candidates, shared-region equivalence sets, junction-flank evidence and
  explicit resource failures; no exclusive isoform, expression or uniqueness
  claim. Independent locus/selected/annotated counts stay separate. Refuse
  potentially overlapping source views rather than double-counting annotations.
- Strict four-line FASTQ validates markers, lengths, LF/CRLF and concatenated
  gzip. Hash raw compressed bytes with SHA-256 and supplier MD5 during the same
  parse, not an upfront pass; verify at EOF and reject growing/corrupt input.
  Stream TSV/optional nominated FASTA, retaining ambiguity labels. Fresh output
  publication and file-boundary cancellation preserve only verified units.
- Shared demo/build/screen/show/cancel operations serve CLI, GUI Shell, MCP,
  scripting/workflows and the inner agent. Add bounded row inspection with an
  explicit unverified-sidecar flag, cancellation feedback, approval regressions
  and a full synthetic shared-shell/MCP rehearsal. Legacy FASTA intake now
  refuses FASTQ before quality `>` can become a bogus header; legacy winner,
  posting-cap and strand-filter defects remain a separate follow-up.
- Keep named inspection/cancellation non-journaling so observation/control does
  not stale the running detached screen. Author a concurrent-control regression;
  completing inspection of a cancelled report is distinct from completing its
  analysis. No generic job-service or history policy is relaxed.
- Tutorial 10.04 starts with five artificial loci, alternative terminal exons
  and ambiguous shared reads, then a deliberately selected completed chunk for
  owner-bound 26R266-1/barcode13 and 26R266-2/barcode14. Every stage has an
  inner-agent route. An optional terminal helper only assembles JSON; it does
  not inspect downloads or make scientific decisions. Keep this first lesson
  unreviewed for joint improvement, not a validated sequencing assay.
- Add a direct `md-5` dependency already present at the same locked version;
  no package/version refresh. Update glossary and its maturity source hashes,
  source/catalog discovery, parity projection and scientific interface docs.
  Rust tests/checks, real-library/background calibration, throughput and native
  acceptance remain Glen/CI's. No actual FASTQ/POD5 was processed, no private
  data or unrelated outputs changed, no push and no previous-goal resume.
- Offline checks: `python3 -m unittest scripts.test_rna_panel_tutorial
  scripts.test_specialist_tutorials.SpecialistSourceTests` (28 passed),
  `python3 -m unittest scripts.test_tutorial_checkouts` (73 passed), documentation
  status, capability-maturity freshness, scoped rustfmt and whitespace. These
  are 101 Python/source checks, not execution of the new Rust paths. Session
  close reports 4 OK, 2 expected dirty/generated/manual-plan warnings, 0 failures;
  roadmap stays 400 lines. Canonical Rust catalog/parity checks remain unrun.

## 2026-10-22 - Keep Protocol-Overview GUI Identities Static And Pseudonymous

- Address Glen's independent E0521 report at `70969635`: the semantic helper
  accepted a borrowed dynamic ID even though `GuiTestId` requires a static
  token. Require `&'static str` and use `routine.protocol.step` for every node.
  Keep each step in its separate hashed subject scope. Raw step IDs would
  violate the semantic registry's privacy assertion even after fixing E0521.
- Author a feature-enabled Rust regression through the actual protocol view:
  multiple steps retain one static widget ID, distinct pseudonymous scopes,
  the owning window and unchanged project state. Keep egui interaction IDs,
  selection behavior, reports and engine/planning logic unchanged.
- An LF/CRLF source guard fails on the old implementation and passes with the
  repair. Update the GUI identity reference and bounded Glen handoff, retaining
  his reported labware/planning/test-target passes at their actual source.
  The two primary CI repairs are not new product/protocol scope or permission
  to repeat completed surveys. External Rust/all-features/normal CI and native
  acceptance remain pending; no local Rust, push, dispatch or provider call.
- Verification: 101 offline specialist-source/tutorial-checkout/labware-source
  tests pass with no skips, as do scoped rustfmt and whitespace. Session-close
  reports 4 OK, 2 expected dirty-worktree/manual-plan warnings and 0 failures;
  the roadmap remains 400 lines. No Rust test, build or compiler check ran here.

## 2026-10-22 - Repair The Carrier-Pitch Glossary Smoke Fixture

- Glen reports normal CI run `39739876557` fails the glossary filter on Linux
  and Windows at `70969635`. The generic usage sampler changes the literal
  pitch `14` into `demo`; this is a test-fixture defect, not a pitch-parser bug.
- Add a command-specific parser-only smoke line with a numeric pitch. Keep the
  production parser and rack confirmation unchanged. Author a Rust regression
  through the actual glossary helper for numeric and fractional millimetres,
  `--clear`, mutation classification and invalid/mixed arguments.
- An LF/CRLF source guard fails before the fixture repair and passes afterward.
  All five selected source-only labware checks and scoped shell-test rustfmt
  pass; these do not execute the parser or certify the Rust regression.
  Local Rust execution and normal CI remain unrun; use the unchanged
  `engine_shell::tests::glossary_` filter on the next ordinary verification.
  No catalog/parity regeneration, push or workflow dispatch is performed.

## 2026-10-21 - Integrate Windows Repairs With Newer Main

- Merge Windows commit `bfe685ed` with local `79756465`, preserving the newer
  gel/reference, compact-carrier, rack-confirmation and editing documentation.
  Retain the owner's dependency updates without resolving another lockfile.
- Reconcile the overlapping carrier test: start with no placements for the
  Windows empty-scope/no-overwrite assertion, then place the synthetic container
  through the real arrangement operations before the successful export checks.
  Preserve the new absent pitch field and the separate unoccupied-guard tests.
- Preserve both histories and newer roadmap status. Windows results below bind
  their reported parent plus working-tree changes, not this merged source.
  Merged Rust, native and package verification remain external; no local Rust,
  push, workflow dispatch or publication is performed.
- Verification: 99 offline tests pass (specialist source checks, the complete
  tutorial-checkout suite and four source-only labware guards), including
  LF/CRLF and current documentation status. Scoped rustfmt and whitespace pass;
  session-close reports 4 OK, 2 expected dirty-worktree/manual-plan warnings,
  0 failures. The roadmap remains 400 lines. Preserve the unrelated dirty
  paper submodule, untracked review prompts and output directory.

## 2026-10-21 - Keep Repository Text LF On Windows

- Diagnose the owner's commit warnings: effective `core.autocrlf=true` and
  missing source-file LF attributes allow future CRLF working copies. The
  affected Rust blobs in owner-pushed `bfe685ed` already contain LF; the
  warning does not indicate CRLF source committed to Git.
- Add repository-wide `* text=auto eol=lf` and an LF editor default. Preserve
  binary files, explicit verbatim audit exceptions and scoped byte-contract
  rules without changing global Git configuration or historical hashes.
  Document the policy in decisions, testing and contributing guidance.
- Restore LF in the local text checkout, verifying unchanged text against
  index blobs and all 260 binary/verbatim resources against their original
  SHA-256 values. Normalize the four historical CRLF/mixed text blobs: pGEX
  and TP63 FASTA plus two TERT Spearman TSV tables. Preserve every line's
  content and document exact retained-blob recreation in adjacent READMEs.
  Refresh Git's stat/conversion metadata for 1,551 unchanged files, verifying
  that every indexed blob stays identical and no real changes are staged.
- Extend the fast checkout gate with actual LF/CRLF-policy clones and staging
  of newly added source, binary/verbatim controls and the four real resources.
  Remove the broad LF fallback only in missing-scoped-rule negative controls;
  retain their original byte/hash failure assertions. Use forward slashes for
  native Windows Git-rule selectors and generated-manifest lookup keys.
- The owner reports a successful local Windows build. Delete the obsolete
  `39725fde` local Windows ZIP as requested; this selects no release candidate
  and makes no new package or GUI acceptance claim.
- Verification on native Windows 10, `bfe685ed` plus these working changes:
  all 74 fast checkout tests finish successfully in 214.228 s (72 passed,
  two symlink cases skipped because the host cannot create symlinks). All
  eight repaired native cases pass separately in 87.306 s. The new policy
  regression also passes with the owner's actual Git Bash installation,
  Git `2.56.0.windows.2` (9.988 s), whose system configuration confirms
  `core.autocrlf=true`. `cargo check -q --locked --offline`, documentation
  status and whitespace checks pass. Session-close: four OK, two expected
  dirty-worktree/generated-data and plan-label warnings, zero failures;
  roadmap remains 400 lines. Evidence and complete changed-file inventory:
  local `target/line-ending-policy/verification-summary.json`. No new Linux,
  macOS, full Rust-suite or package acceptance is inferred from this repair.

## 2026-10-21 - Isolate Missing BLAST Tools In Async Tests

- Investigate the owner's two full-suite failures while BLAST jobs were still
  in preflight. The 10-second restart wait and 600-poll missing-genome wait
  assumed that invented executable names were promptly absent. Both tests pass
  individually (0.03 s), so the reported wall-time failure is not independently
  reproduced. A controlled native PATH experiment nevertheless launches four
  synthetic decoy programs from those supposedly missing-tool fixtures.
- Add a shared test-only missing-tool fixture: retain a private temporary
  directory and scoped override, configure an absolute absent `.exe` path with
  spaces, and never create an executable. Use it in async scheduler/shell
  fixtures and the corresponding MCP parity test. Preserve the existing waits,
  worker gate, stale-snapshot normalization and cancellation/queue assertions.
  Strengthen terminal preflight checks to require the exact configured paths,
  `found=false`, failed version probes and no resolved executable.
- Verification on Windows 10 Pro 22H2 build 19045, Rust/Cargo 1.99.1,
  `x86_64-pc-windows-msvc`, parent `39725fde` plus working-tree changes:
  all 17 async BLAST tests pass normally (0.72 s) and with four PATH decoys
  installed only in the test child (0.73 s, zero decoy launches). This proves
  host-tool isolation; it does not establish the precise cause of the owner's
  earlier elapsed-time stall. The unfiltered native parallel library rerun
  passes: 4,260 passed, 0 failed, 15 ignored in 715.67 s, including both reported
  tests and the MCP parity boundary.
- `cargo check -q --locked --offline`, scoped rustfmt and whitespace checks pass.
  Session-close has four OK, two expected worktree/scope warnings and no failures;
  roadmap remains 400 lines. Preserve generated GUI settings under the local
  `target/windows-test-repair/blast-worker-followup/` evidence directory.
- No production BLAST resolver, scheduler, timeout or biological behavior is
  changed. Preserve all preceding Windows repairs and the owner's Cargo.lock
  edits; no Unix run, rebuilt package, push, CI dispatch or release acceptance.

## 2026-10-21 - Repair Native Windows Catalog Paths And Test Fixtures

- Reproduce the reported catalog-update `os error 1` on Windows 10 Pro 22H2
  (build 19045). Defer ancestor metadata inspection until the root separator
  completes a Windows prefix such as `\\?\C:`. Keep raw traversal rejection,
  symlink checks and byte-bound preview/history validation. Add a native
  regression through the real JSON reader for drive and canonical/verbatim
  paths, including raw traversal negative controls.
- Reproduce nine model-list fixture failures with an unreachable ambient
  proxy. Inject a fixture-only loopback client into the shared request path;
  keep production proxy discovery and timeouts. Add a local explicit-proxy
  regression, without contacting a provider or changing process-wide settings.
  Read complete bounded HTTP headers with blocking socket I/O and finite
  timeouts. Give classification fixtures 20 seconds and the filesystem-backed
  genome progress/journaling fixture 60 seconds under parallel load, retaining
  every result/progress/journal assertion and other command waits at 10 seconds.
- Repair the carrier export fixture with one synthetic placed container,
  retaining geometry, disclosure, legacy JSON and read-only assertions. Also
  assert that empty-rack labels fail without overwriting an existing artifact.
  Filter optional absent catalog sources in two test setups as normal discovery
  does; retain strict explicit-source loading and missing-source preview binding.
- Replace the ATtRACT/MaxEnt importer's external `unzip` command with the existing
  Rust ZIP dependency. Three additional native test failures exposed this absent
  Windows tool. Read stored/deflated members without filesystem extraction;
  retain malformed/missing-member errors, literal nested names and table bytes.
  Cover mixed LF/CRLF bytes and exact directory-versus-compressed-ZIP MaxEnt
  table SHA-256 parity with inline, explicitly synthetic fixtures.
- Bring the independent integration-test oracle in line with the four existing
  catalog shell routes on MCP/JS/Lua. The descriptor was present; the stale
  expected surfacing caused a misleading "missing registry entry" failure.
  Keep exact command names, other adapter expectations and the override
  demotion guard. No protocol registry, parity overrides or matrix rows change.
- Targeted verification on parent `39725fde` plus these working-tree changes,
  Rust/Cargo 1.99.1, `x86_64-pc-windows-msvc`, ordinary default-feature dev tests:
  all 47 affected tests pass, plus all 14 live-probe tests under a broken ambient
  proxy. An intermediate unfiltered run reproduced nine HTTP failures and the
  genome timeout; the tutorial and four dependent motif tests passed. Do not
  interpret their earlier shared-registry poisoning as four biological defects
  or claim the unreproduced tutorial filesystem failure has a proven root cause.
  The unfiltered library run now passes: 4,260 passed, 0 failed, 15 ignored
  (739.71 s). All 144 binary-unit tests pass. After the integration-oracle-only
  repair, all nine integration targets pass (42 tests); doc-tests have no cases
  and succeed. Together these cover the standard root-package test targets:
  4,446 passed, 0 failed, 15 ignored. The full command originally stopped at the
  stale oracle; reruns cover all integration targets rather than repeating the
  unaffected library/binary suites. The helper-comment edit is documentation-only.
- Final `cargo check -q --locked --offline`, scoped rustfmt and whitespace checks
  pass. Session-close reports four OK, two expected warnings (intentional dirty
  worktree and manual scope confirmation), no failures; roadmap remains 400 lines.
  Preserve the test-created GUI settings as local evidence under `target/`,
  rather than leaving a new settings file in the repository root.
- Preserve the owner's pre-existing `Cargo.lock` edits. The earlier local
  Windows ZIP predates this patch; no rebuilt package, GUI acceptance, Unix run,
  push, CI dispatch, publication or scientific acceptance is claimed here.

## 2026-10-20 - Require Confirmation For Agent-Suggested Rack Mutations

- Correct shared-shell classification for all eleven rack mutators. The older
  omission allowed auto-intent suggestions with `--allow-auto-exec` to bypass
  the assistant's mutation-confirmation gate. Explicit Run/index/All remains
  available; `racks show`, export/non-rack policy and MCP tool permissions are
  unchanged. No carrier geometry, serialization or output strings change.
- Author per-variant parsing, actual blocked auto-execution/unchanged-state and
  explicitly selected execution coverage. Bind mutation cases/classification
  to the central rack handler with a drift guard; add a source-only Python
  LF/CRLF check and deliberately omitted-member negative control. Rust tests
  and the full root `--lib` verification remain Glen/CI work, not a local pass.
- Record the owner's storage clarification: floor-supported 1.5/2.0 ml tubes,
  square openings in top view and snug tube-to-divider contact, without literal
  tube-to-tube contact. Link the supplied Semadeni example as a source lead,
  distinguishing exterior dimensions/nominal volume from unverified fit. A
  variable-format box model and its physical qualification remain separate.
- Verification: four source-only Python checks, documentation status, scoped
  rustfmt and whitespace pass. Session-close: 4 OK, 2 expected warnings
  (intentional worktree changes and manual plan fidelity), 0 failures. No local
  Rust, GUI, live-agent or OpenSCAD execution; unrelated outputs are untouched.

## 2026-10-20 - Add An Unscaled Custom-Only Gel Reference Panel

- Extend read-only algebra inspection and single-result JSON/PDF export with an
  optional caller-selected reference. Keep its native bins and signal-per-size
  values on a separately labelled Y axis; no rebinning, arithmetic coefficient,
  normalization or fitted display factor is introduced. Preserve the residual,
  v1 receipt/digest and absent-reference output path.
- Validate reference geometry and retained sources, preserve zero versus missing
  values, include complete source provenance and account for reference bins in
  export limits. Reject ambiguous export pairing and incompatible size kinds.
- Reuse the GUI worker and shared renderer; bind inspection adoption/cache and
  export pairing to the explicit reference selection as well as existing state.
- Extend tutorial 10.03 with hand-checkable synthetic native-bin reference
  commands and explicit ordinary-comparison density selection. Real-data
  subtraction, coefficients, background/marker masks and cross-ladder policy
  remain undecided; separate axes do not establish comparable amplitudes.
- Verification on macOS: 8 protocol, 30 renderer and 77 root gel tests pass,
  including source tampering, stale GUI selection and tutorial PDF/JSON replay;
  3 manual visual writers remain ignored. The four fast tutorial/TapeStation/
  checkout suites run 128 tests with 6 expected skips. Locked/offline Cargo check,
  rustfmt and whitespace checks pass. The root test link emits an unwind-table
  size warning but succeeds. No native Windows/Linux, scientific or release
  acceptance is claimed; no push or capture is performed.

## 2026-10-20 - Add Explicit Compact Safe-Lock Carrier Spacing

- Persist optional whole-micrometre pitch on each rack, with exact decimal
  shared-shell parsing and `SetRackCarrierPitch` set/clear. Reuse rack mutation,
  history, generic operation, introspection and adapter paths. New fields are
  omitted when absent; existing Rack literals explicitly retain `None`.
- Derive compact Safe-Lock geometry with separate named web/collar allowances,
  conservative outer margins, support-mode validation and unverified provenance.
  Other physical templates refuse the override before writing; clear restores
  default output. Retain old template numbers and absent-override bytes.
- Expose the saved numeric pitch/Clear only for both Safe-Lock GUI selections,
  with unverified cap-clearance and incompatible-template messages. No GUI-only
  geometry, cap model, thermal/material claim or commercial-box fit is added.
- Author bounds/error-order, exact-decimal/legacy serde, 9x9 coordinates,
  save/reload/clear/undo/redo, shell/generic-op, unsupported no-write and variable
  grid-format guards. Record storage boxes as format-variable destinations with
  separate interior/divider/height/lid evidence; no fixed 9x9 box or box model.
- Update the glossary/parity projection and existing interface/provenance docs.
  Rust/native tests, canonical generator freshness, real OpenSCAD exports and
  legacy byte baselines remain Glen/CI work. No new release gate or push.
- Verification: three source-only SCAD-template/grid/newline checks and 85
  checkout/maturity tests pass after updating only the glossary hash in the four
  generated maturity projections. Initial LF/CRLF failures were stale hashes,
  not a maturity-verdict change. Generator check, documentation status, scoped
  rustfmt and whitespace pass; session-close has 4 OK, 2 expected warnings and
  no failures. No Rust, GUI, physical-model renderer or OpenSCAD execution here.

## 2026-10-20 - Give Carrier Label Regression Fixtures Placement Scope

- Correct three synthetic `labware_` fixtures to include one unoccupied A1
  guard placement. Carrier-label export deliberately refuses a rack without
  placements; preserve that product boundary rather than weakening it for tests.
- Claude reports 9/12 root labware passes at `09639034` and 12/12 with this
  temporary fixture repair on macOS. Those are reported probes, not execution
  of this committed source. Protocol/render reports remain separately scoped.
  Rust/native verification stays with Glen/CI; no geometry or product change.
- Scoped rustfmt and whitespace checks pass. Preserve unrelated outputs.

## 2026-10-20 - Show Coefficient-Weighted Signed Gel Operands

- Extend the engine-prepared algebra presentation with ordered nonzero-term
  contributions on the frozen residual grid. Preserve weighted integrals,
  densities and independent null coverage; do not collapse repeated IDs.
  Zero terms stay provenance/grid-only. Reject nonfinite projections without
  publishing partial curves, clear them on source mismatch and count their
  retained bins against the existing aggregate export limit.
- Share one axis and deterministic colour/line-style legend across the signed
  residual and coefficient-weighted operands in the existing GUI/PDF renderer.
  Draw the residual last; operand support never fills missing residual bins.
  Keep frozen algebra-v1 profile/digest/receipt bytes, comparison pages, worker
  caching, approvals and export routes unchanged. Legacy presentations default
  to residual-only. No unrelated references, fitted scales or new statistics.
- Extend tutorial 10.03 with hand-calculated operand contributions and a
  separate half-B control, used by the shared-shell regression. Author protocol,
  engine, renderer and cached-GUI assertions for sign/weight/order/repeated IDs,
  unequal bins/gaps, overflow, JSON/state/reopen and export budget refusal.
  Add a source-only rational-arithmetic oracle for LF and CRLF lesson text.
- Rust build/test/check and native/PDF visual acceptance remain Glen/CI work;
  earlier standalone-algebra evidence does not cover this overlay patch.
- Verification: 87 source-only tutorial/arithmetic/checkout Python tests pass,
  as do documentation status, scoped rustfmt and whitespace. Session-close:
  four OK, two expected warnings (intentional worktree and manual plan fidelity),
  zero failures. Correct only 10.03's stale index description; no generated
  tutorial catalog or unrelated artifacts are regenerated.
  The separate TapeStation source suite ran eight tests with one documented
  existing-CLI skip; these are not Rust or native acceptance results.

## 2026-10-20 - Draft A Synthetic Base And Prime Editing Lesson

- Expand the preparation brief into a learner-oriented, inactive tutorial with
  exact substitution/insertion/deletion answers, a nonzero-anchor reverse view,
  explicitly synthetic bystander counting, component-order review and separate
  callable/retained/input read denominators. No fake editing commands or guides.
- Put it outside `docs/tutorial`: Help's missing-catalog fallback scans that
  Markdown tree, so merely omitting a catalog entry would not prevent fallback
  discovery. Preserve runtime behavior and all active sources/catalog/manifest
  and review records; do not activate a missing editing pipeline.
- Add fast independent teaching-data arithmetic, strand, count, LF/CRLF semantic,
  inactive-discovery and link checks to the existing tutorial-gap Python suite.
  These check teaching examples, not engine, native GUI, experimental validity
  or human scientific acceptance. Keep actual profiles and implementation
  approval separate; no Rust build, model call, upload, order or release gate.
- Verification before rebase: all 18 tutorial-gap tests pass; the 100-test
  checkout/specialist suite has no failures and five declared skips. Whitespace
  passes; roadmap remains 400 lines. Maintenance reports four OK, two expected
  working-tree/manual-plan warnings and no failures.
- Reconcile onto main `17f846eb`, retaining its gel-overlay arithmetic test and
  labware history. All 19 combined tutorial-gap tests pass; the 100-test
  checkout/specialist rerun again has no failures and five opt-in CLI skips.

## 2026-10-20 - Prepare Reference-Bound Base And Prime Editing Slices

- Inspect local main `050c1030` after integrating the gel density commit and
  map existing guide filters/oligos, genomic context, SNV materialization,
  sequence-design approval and sequencing confirmation to their actual limits.
- Add a preparation-only brief with checked primary literature/corrections,
  access/provenance limits, proposed typed reports, applicability matrix,
  independently reviewable slices, deterministic test matrix and inactive
  learner challenge. Separate strand geometry, bystanders, PBS/RTT, component
  handoff, measured allele counts and human laboratory decisions.
- Link the brief from the parking lot only. No editing code, activated profile,
  tutorial/catalog regeneration, release gate, Rust build, model/provider call,
  sequence upload, order, push or publication; full base-protocol access and
  exact editor-profile review remain prerequisites for biological presets.

## 2026-10-20 - Guard Carrier Export Disclosures And Record Compact Storage Intent

- Author PCR96 successful SCAD/four-SVG regression coverage: exactly 96
  floor-preserving/open-top cuts, existing header/dimensions and exactly one
  semantic/visible disclosure per SVG. Preserve the earlier 8x12 floor-count
  guard rather than describing it as absent. Assert project state unchanged.
- Author legacy guards for the original SCAD first line and absence of every
  new disclosure comment/text across all three templates and four SVG kinds.
  These are not substitutes for Glen's pending byte baselines, real source-
  matched OpenSCAD renders, native GUI checks or physical qualification.
- Add both test names to the carrier handoff. No production code, template
  numbers, identities, serialization or export bytes are changed. Rust
  build/test/check remains Glen/CI work; no new executed Rust pass is claimed.
- The owner's newer clarification supersedes the review prompt's instruction
  to leave density pending: record requested adjustable sub-20-mm spacing,
  distinct dense transport/freezer use and commercial cardboard boxes as
  storage destinations, not mandatory fabrication targets. Amend only the
  related decision/roadmap/handoff; compact/box geometry is not implemented or
  qualified by this test tranche, and no new release gate follows.
- Verification: two source-only Python SCAD-template/newline checks, scoped
  rustfmt and whitespace checks pass. Session-close reports 4 OK, 2 warnings
  (intentional working changes and manual plan fidelity), 0 failures. These
  checks do not execute the new Rust regressions, OpenSCAD or the native GUI.

## 2026-10-20 - Repair Catalog Reachability Without Weakening Parity Overrides

- Trace both normal-CI primer-matrix failures at `bb1686bd` to the same invalid
  `catalog doctor` override seen by Glen's protocol and gel-image filters.
  Decoded Linux/Windows job logs were accessible through the GitHub connector;
  no independent primer-matrix defect or green integration is inferred.
- Declare the four existing catalog agent-plan routes in canonical MCP/JS/Lua
  shell reachability without inventing engine operations. Remove their twelve
  invalid positive overrides; keep the n/a-only loader and reachable-demotion
  guard unchanged. Preserve matrix row meanings, runtime/provider confirmation,
  all gel calculation/render/export code and historical evidence.
- Author protocol registry/projection and exact-path/adapter-boundary tests.
  The new offline override guard fails on the original twelve entries and then
  passes with all 18 specialist source tests after repair. Rust execution and
  canonical generator freshness remain with Glen/CI, not claimed locally.
- Record Glen's scoped Linux gel/10.03/JSON/PDF passes, five-page legacy raster
  comparison and partial X11/Xvfb result. Keep project/selection/Cancel native
  checks, unfiltered external integration and all six original audit gates open.
  No supplied raw evidence archive is manifest-verified by this message alone.
  Reconcile the next-check handoff and roadmap without a new release freeze.
  No local Rust build/test/check, push, dispatch or publication.
- Verification: 18 specialist source, 19 capability/gel-fixture and 73 checkout
  tests pass (110 distinct offline tests, no skips). Capability metadata stays
  fresh; scoped rustfmt, documentation status and whitespace pass. Roadmap is
  400 lines; session-close has four OK, two expected worktree/scope warnings,
  no failures. These checks do not certify the authored Rust repair.

## 2026-10-20 - Make Tutorial 09.04 A Vector-To-Protocol Review

- Reuse the unchanged 08.09 synthetic vector-validation workflow with isolated
  paths, its existing vector/insert maps and the shared proposal. Teach exact
  identity, MCS/site/orientation review and synthetic-versus-Promega separation
  before time/cost. No new vector biology, commercial facts or engine behavior.
- Add protocol-applicability questions, a readable supplier table and a
  report-derived human-review worksheet with retained raw-byte bindings.
  Keep unknowns, warnings, source evidence and approvals distinct. Move catalog
  administration to an optional advanced example, retaining the old main anchor.
- Author a prebuilt-CLI replay of the literal chapter/advanced commands,
  including maps, non-materialization, retained update history, stale approval,
  conflict and explicit withdrawal. Extend offline snippet/path/unknown/hash
  checks and existing LF/CRLF metadata coverage. Native screenshots are explicit
  pending checkpoints; static SVGs are not substituted for native evidence.
- Refresh only 09.04 catalog notes and Codex readability review date; human
  scientific approval, canonical Rust freshness, CLI replay and native checks
  remain Glen/CI work. Preserve unrelated outputs, keep the previous goal paused
  and do not push. No local Rust, provider contact or acceptance claim.
- Offline verification: 21 specialist source/snippet checks and two real
  LF/CRLF catalog/review checkout checks pass; capability-catalog freshness
  and whitespace pass. Session-close reports four OK, two expected
  worktree/plan warnings and no failures. No production code, vector workflow,
  fixtures, vendor catalog or existing SVG bytes changed.

## 2026-10-20 - Verified Density Views For Saved Gel Comparisons

- Reconcile both supplied Claude reviews against `bb1686bd`: retain the landed
  signed-algebra v1 work, and add the remaining ordinary-comparison density
  view without reopening deferred reference overlays, scaling or statistics.
- Share complete comparison replay between export and the GUI worker. A changed
  report gets no trusted plot/export; raw inspection remains diagnostic. Record
  the pre-existing warning-prose compatibility risk without changing v1 replay.
- Add optional PDF-only `comparison_display`; omission and explicit bin
  integrals retain legacy SVG bytes, pinned by a pre-refactor checksum. Density
  projects saved integral / bin width with one numeric axis, explicit declared
  units/acquisition caveats, zero/gaps and unsafe-geometry refusal. No stored
  result, digest, probability summary, profile, dependency or release changes.
- Cache only the shared profile panel, rasterized off-frame; retain native
  summary/QQ. The session selector defaults to density, also controls PDF
  export, and invalidates by revision/result/mode under existing project binding.
  Reject canceled, closed, stale and replaced-project results. JSON or empty
  comparison selections with a display mode fail rather than silently ignoring it.
- Extend hand-written tutorial 10.03 under separate density markers. Correct
  A/C's common grid to three bins `[100,125,200,400]` with integrals
  `[25,75,200]`; preserve the six algebra commands and unreviewed human/native
  metadata. No unrelated source/catalog regeneration or invented cell-line data.
- Targeted verification and remaining platform/native/scientific limits are
  recorded in the workbench contract; no push, dispatch, capture or release pass.
- Rebase onto local main `09639034`, preserving its audit notes and catalog
  repair; the six gel protocol tests now pass, along with the 14 Python lesson
  tests, Cargo check, formatting and whitespace. Earlier broader gel results
  retain their original source binding; no full-suite/native claim follows.

## 2026-10-20 - Restore The Carrier GUI Test Type Import

- Add the missing `RackPhysicalTemplateKind` import to the explicit
  `crate::engine` list in `src/app/tests.rs`, used by the three carrier-label
  assertions. Preserve production behavior and the existing regression.
- Include a default-feature `cargo check --tests` and ranking-guard rerun in
  the carrier handoff. Library-only checks do not compile the GUI test module;
  Claude's temporary-fix 20/20 result does not certify the reverted source.
  Rust verification remains with Glen/CI; no local Rust or new pass is claimed.

## 2026-10-20 - Bind PCR96 Carrier To The Official Tube Drawing

- Meet the conditional source gate using Eppendorf's Technical Drawings tab:
  retain URL/raw SHA-256/revision/page-4 callouts and product-page confirmation
  of 0.2 ml. Use conservative maximum OD 6.0 rather than the 5.8-mm main body;
  retain unknown seating collar and cap geometry, never use open-cap width
  as closed-cap clearance. Do not redistribute the PDF or model 0.1 ml tubes.
- Add the distinct floor-seated 8x12 carrier: 6.6-mm opening, 13-mm bore,
  2-mm floor, nominal 127.76 x 85.48 footprint and 9-mm pitch. Check standard
  text from SLAS, not the cell-culture template. Reject other grids before
  writes; retain explicit fit/cap/holder/thermal and standard-compliance limits.
- Make the shared tube renderer validate incomplete/nonfinite dimensions and
  return a structured error, mapped to engine InvalidInput before file writes.
  PCR inspection works; its body-and-collar visualization explicitly refuses
  the undocumented collar rather than crashing or fabricating geometry.
- Author profile/derivation/grid/footprint/A1/H12, incomplete-renderer,
  no-overwrite, floor/open-top, shell/generic-op and GUI label regressions.
  Extend the Python harness to actual SCAD fragments with literal geometry
  for all three new carriers. No new parity rows, release ledger or Rust run.
  Glen's handoff keeps legacy byte fixtures and source-matched/native acceptance
  separate. Preserve unrelated local files; no push, dispatch or publication.
- Verification at `78517c07` plus this PCR slice: 97 offline source/tutorial,
  LF/CRLF and SCAD-fragment checks pass. Final four-test mesh-harness rerun
  passes with all three carrier and three original tube meshes; this is not
  Rust derivation/exporter execution or fit evidence. Scoped formatting,
  documentation status, whitespace and four release-policy checks pass.
  Session-close has four OK/two expected scope/worktree warnings/no failures;
  roadmap stays 400 lines. Parity rows/counts are unchanged by inspection;
  canonical Rust freshness, all authored Rust tests and native GUI remain open.

## 2026-10-20 - Add Drawing-Derived Safe-Lock Support Modes

- Add collar-seated and floor-seated 1.5/2.0 ml carriers through existing rack
  exports, parser, generic operation and GUI selector. Derive conservative
  worst-case openings/depths at 20-mm pitch from both source profiles. Record
  named engineering assumptions and unverified geometry in every new export.
- Preserve old template arms/numbers/identities, floor/open-top SCAD and omitted
  optional metadata for legacy JSON. Author drawing/refusal, 4x9 coordinate,
  old-key absence, resource/no-write, shell/generic-op and GUI-label regressions.
  Record the owner's support/spacing/PCR intent and later box use cases.
- No new parity rows, release gate, local Rust, provider action or publication.
  Glen/CI retain Rust/native acceptance, nine committed byte baselines and
  source-matched mesh checks. Existing historical evidence remains unchanged.
- Verification: 21 source/tutorial tests, documentation status, scoped rustfmt
  and whitespace pass. Two Python tube-template tests pass (three existing
  tube meshes) outside the sandbox after its Qt NEON probe failure; this is
  neither new-carrier nor Rust exporter execution. Roadmap stays 400 lines.

## 2026-10-20 - Verify And Present Saved Signed Gel Algebra

- Rebase onto local main `5a8bd8ce`, then implement the owner-approved revised
  plan after Claude's supplied read-only review. Keep the existing distribution
  comparison renderer/pages unchanged; no reference overlays or fitted scales.
- Add read-only algebra inspection with frozen v1 serialization/calculation,
  bounded memoized dependency replay, cycle detection, typed verification and
  complete operand snapshots/warnings. Detect changed results/operands rather
  than trusting a supplied input hash. Reject new imported residual claims;
  legacy/unverifiable data stays inspectable but cannot be report-exported.
- Classify only the valid new inspection as read-only in the shared Shell;
  imports, algebra creation, export and malformed payloads retain conservative
  confirmation. Exercise both this classification and unchanged engine state.
- Render signed bin integral per bp/kDa with explicit zero, negative values and
  unavailable gaps. Name derived identity and input digest honestly instead of
  displaying inherited first-operand run/lane as the result's identity. Append
  full bounded provenance pages and expose ordered defaulted `algebra_ids` in
  saved PDF/JSON exports without changing empty-selection legacy output.
- Use the same SVG in the background-inspected GUI and report, caching by
  project revision/result and discarding stale, canceled or closed inspections.
  Rasterize with the configured shared font path in that worker, not the GUI
  image-loader frame. No frame-loop replay, normalization or new inference; export remains an
  explicit external no-clobber write with no project edit.
- Extend tutorial 10.03 with six shared-shell commands and independently
  calculable signed/missing/unequal-bin examples. Add explicit `synthetic`
  evidence so invented teaching inputs are not labelled vendor measurements;
  synchronize only this chapter's catalog notes. Public cell-line coefficients,
  native GUI/platform/scientific acceptance and raw vendor traces remain open.
- Targeted verification is recorded in `gel_workbench.md`; isolate main's
  existing `catalog doctor` parity failure from gel changes. No push, workflow
  dispatch, new Glen freeze/request, dependency or release-profile change.
- Required integration prerequisite: add the missing existing `eframe::egui`
  import in main's planning-protocol UI, which otherwise prevents all desktop
  root checks/tests from compiling. No planning behavior or dependency changes.

## 2026-10-20 - Separate Portable Skill Discovery From Scoped Capability Evidence

- Shorten generic ClawBio discovery to one bounded paragraph and retain the
  workflow inventory in a linked skill reference. Preserve generated triggers,
  legacy route IDs/plans, modes, approvals and delegation/digest algorithms.
  Keep the inner agent's system prompt, documentation bundle and bounded
  project-fact context unchanged; add a source-level regression for their
  separation from external skill metadata, without claiming live-model proof.
- Add stable IDs and ordered step bindings for all 97 routes across the three
  skills. Project explicit catalog/request/workflow/fixture bytes and a separate
  public evidence archive into a protocol-owned typed catalog and optional
  per-skill sidecars. `skill-info`/`intents` expose additive references without
  probing GENtle; shared introspection returns the same catalog with honest
  missing/ambiguous registry diagnostics. Ordinary use survives absent/bad
  metadata. Updated descriptor bytes require co-deployment and fresh approval
  where already bound; no old approval is silently transferred.
- Keep maturity, availability, execution outcome and permissions separate.
  Initial evidence is empty, not mined from parity/tutorial/release prose;
  every route remains unassessed. Scoped assessment distinguishes evidence
  kinds and exact runtime/input/resource identities, retains historical scope
  and gives failures/incomplete/withdrawn records precedence over a pass.
  No runtime probes, new execution policy, telemetry or private-output changes.
- Add offline metadata/compatibility/tamper checks, scoped raw-byte checkout
  rules, real LF/CRLF freshness and missing-rule negative controls in the fast
  CI gate. Author Rust protocol and read-only shared-shell regressions; their
  execution/build/check and native acceptance remain with Glen/CI. An initial
  broad Python run inadvertently reached an existing Cargo-backed graphics
  case and was interrupted; exclude those two cases from the offline rerun.
  No Rust verification is claimed. No push or release/biological claim;
  previous goal stays paused.
- Offline checks: 85 metadata/checkout tests, 112 wrapper tests (two Cargo-backed
  graphics cases excluded), and 24 focused descriptor tests pass. The initial
  broad run had one descendant-startup timing assertion fail; the unchanged
  test passes in the offline rerun. Local ClawBio `4929f33` accepts all 97
  updated routes in a metadata-only validator check. Both generators, scoped
  formatting and whitespace pass; session-close reports four OK, two expected
  worktree/plan warnings and no failures. Unrelated `outputs/` stays untouched.

## 2026-10-19 - Guard Absolute Cloning Ranking Policy Against Drift

- Add seven test-only guards beside the existing bench-model regressions:
  literal default/waiting consultation rank-family-routine/score snapshots,
  explicit tie structure, bit-identical model/weight counterfactuals, the
  declared policy-time slope, row-wise basis/consumers and a real reorder
  negative control. Read the real shared JSON consultation and assert state
  unchanged; print side-by-side differences with tolerant score comparisons.
- Correct the review's score-count slip: default results have six distinct
  scores, with seven rows in two alphabetical tie blocks and four singletons.
  Pin the waiting profile separately, including its different Golden Gate
  family winner. These are synthetic policy snapshots, not laboratory evidence
  or method recommendations; re-pinning needs an owner decision and changelog.
- Keep all existing 13 bench tests and the order-blind family check unchanged.
  No production scorer, weighting, sorting, contract, adapter, asset, bench
  model, roadmap or release ledger changes. Text output still shows only five
  candidates; deeper models and calibrated comparisons remain separate work.
- Rust execution/build/check remains Glen/CI work under the standing owner
  restriction. Claude measured the default at `8af42b97`; waiting expectations
  were independently derived offline, not re-measured with a Rust binary here.
  Authored tests do not establish a runtime, native, scientific or `.13` pass.
  Preserve unrelated files, keep the previous goal paused and do not push.
- Offline checks: both literal tables resolve to bundled routine IDs; existing
  13 tests/helpers are byte-unchanged and seven new tests are authored. The 17
  specialist source checks, scoped rustfmt and whitespace pass. Session-close
  has four OK, two expected worktree/plan warnings and no failures. Production
  files, assets and the 400-line roadmap are unchanged.

## 2026-10-19 - Align Expression CLI Preflight Expectations With Adapter Gates

- The reported Windows real-CLI failure at the eligibility assertion is stale
  after `293819fd`: its quote-disabled synthetic provider has no implemented
  direct adapter either, so canonical preflight now correctly refuses it.
  Correct the test expectation without relaxing production readiness policy.
- Explicitly disable both adapters in the synthetic overlay and require the
  missing-adapter blocking reason, distinct from the missing-source-field
  negative control. Retain eligible positive controls, LF/CRLF and quoted-path
  direct/shared-shell coverage, no quote/submission and unchanged file snapshots.
  Assertion diagnostics now include case, route, newline and full preflight.
- Verification: 19 offline specialist/tutorial source checks, scoped formatting,
  documentation status, whitespace and the four release-policy checks pass.
  Roadmap remains 400 lines; session-close has four OK, two expected scope/dirty
  worktree warnings and no failures. Production code and catalogs are unchanged.
- No local Rust build/test, provider contact, push or dispatch. The real CLI
  regression still requires external execution; offline checks do not certify
  its Windows or integrated runtime behavior. Preserve unrelated local files.

## 2026-10-19 - Separate Catalog Evidence And Guard Provider Imports

- Add shared read-only `catalog doctor` / `catalog search` over existing
  helper/provider catalogs. Keep five evidence lanes separate; product matches
  include helper/reference identities, documents remain linked references,
  offers/reviewed procedures remain unavailable, and private lab profiles are
  neither read nor overwritten. No supplier refresh or new factual catalog data.
- Add full-record, base-bound provider update bundles with explicit user/project
  scope, fresh non-overwriting previews, source-byte/directory binding, conflict
  and no-op decisions, and exact digest approval. Add withdrawal-aware config
  v2 tombstones so old readers reject rather than revive lower providers;
  legacy v1 remains readable without withdrawals. Apply revalidates under an
  immediate writer lock, retains prior bytes and a conditional recovery receipt,
  and atomically replaces one active catalog. No automatic replay, inbox watcher,
  vendor authentication, multi-file atomicity or power-loss guarantee.
- Route CLI/GUI Shell and selected MCP/script agent-plan candidates through the
  same executor; enforce confirmation for these artifact writes regardless of
  candidate flags. Preserve project state, planning scores/guardrails, biological
  results and existing quote/submission eligibility meanings. No new named MCP
  tool or GUI browser. Extend tutorial 09.04 with a disposable synthetic import.
- Author synthetic update/withdrawal, stale sources, re-hashed tampering,
  admission, LF/CRLF, lock, recovery, shell/path and agent-confirmation tests.
  Rust builds/tests/checks and native Windows/macOS verification remain Glen/CI
  work; no acceptance or release claim. Previous goal remains paused; no push.
- Offline verification: 93 Python checks ran, 89 passed and four optional
  binary checks skipped; the 17 source checks were rerun after final teaching
  edits. Scoped rustfmt and whitespace pass. Session-close reports four OK,
  two expected worktree/plan warnings and no failures. The parity projection
  is updated; its Rust generator/freshness check remains unrun, not certified.

## 2026-10-19 - Add A Preliminary Read-Only Protocol Overview

- Extend the shared `routines explain` report with a source-bound dependency
  diagram and deterministic SVG. One synthetic restriction/ligation model has
  recorded steps; unmodelled and legacy evidence remain unavailable, not zero
  work. The projection copies schedule/scenario/source fields; no timing,
  ranking, guardrail, cost or execution algorithm changes.
- Add Routine Assistant's Protocol Overview tab with bounded, fixed node
  geometry, zoom/fit/scroll, selectable source details, semantic targets and
  SVG/full-explanation copying. Verify the actual estimate and diagram rather
  than trusting wire fingerprints; changed bytes invalidate the view cache.
  Keep planned dependencies separate from executed lineage and molecular
  cartoons. No molecule/quantity/equipment identity, validated recipe, staffing
  feasibility, scheduler, material transfer or order readiness is inferred.
- Extend tutorial 09.04 with the GUI and shared JSON/SVG workflow and explicit
  native screenshot checkpoints. Author deterministic graph/binding/escape/
  budget/read-only, MCP executor parity and headless GUI/cache regressions; Rust execution and real
  screenshots remain Glen/CI work under the owner restriction. No local Rust,
  provider call, capture, push or `.13` acceptance expansion. The reviewed
  Safe-Lock/PCR carrier proposal is not implemented by this graph slice;
  preserve unrelated prompt files and `outputs/`.
- At `8af42b97` plus this source patch, 88 offline tutorial/source/checkout
  tests pass, including LF/CRLF; the 16 source checks were rerun after the
  final teaching edits. Scoped rustfmt and whitespace pass. Session-close
  has four OK, two expected worktree/plan warnings and no failures. No Rust
  build/test/check or new native screenshot was run. Glen/CI should run
  `cargo test --locked --lib planning_protocol`,
  `cargo test --locked --lib routine_assistant_protocol_overview`, existing
  `planning_wetlab` regressions, default/headless/gui-test-support checks and
  the updated CLI tutorial replay before native screenshot acceptance.

## 2026-10-19 - Keep Cloning Bench Models Independent Of Ranking Policy

- Correct the planning-v2 regression in which a new synthetic critical-path
  estimate changed both `composite_meta_score` and `max_time_hours` guardrails.
  Retain the original family/base duration plus summed delays for both policy
  decisions; display elapsed ranges independently. Model presence or revised
  bench durations no longer reward a routine with a better rank or guardrail.
- Record `explanation.time_policy` and use shared text/GUI/comparison labels
  for the legacy proxy. Historical reports lacking that record remain unknown,
  not reconstructed. Neither a policy comparison nor a guardrail pass proves
  laboratory duration or bounds the displayed scenario ranges. Calibrated
  cross-method ranking remains a separate policy decision.
- Add synthetic same-routine model-present/absent/altered regressions, all-22
  routine score checks, full consultation-order counterfactuals and a finite
  display/non-finite policy-time rejection. Extend tutorial 09.04 and its CLI
  regression with the distinct 6/90-hour policy and 3.2/87.2-hour display values.
- Verification on macOS at `293819fd` plus this repair: 13 focused bench-model
  tests and four existing consultation regressions pass; the rebuilt CLI passes
  the tutorial/guardrail replay. The 87 source/checkout tests (including LF/CRLF),
  rerun source tests, 68-entry catalog freshness, locked build/check, scoped
  formatting and whitespace pass. The known large `__eh_frame` linker warning
  remains non-blocking. Session-close has four OK, two expected worktree/plan
  warnings and no failures. No full-suite, native GUI, Windows or scientific
  acceptance is inferred. Supplier records, cloning macros and unrelated
  `outputs/` are unchanged; no push.

## 2026-10-19 - Teach Advisory Cloning Planning And Protocol Supplier Discovery

- Add tutorial 09.04 with two provenance-documented synthetic profiles:
  distinguish bench attention, unattended work, dependency critical paths,
  queue/procurement delays, unknown legacy breakdowns and four cost components.
  Use Promega pGL4.10[luc2] as the owner's worked context without treating
  synthetic times/prices as supplier evidence or downloading its sequence.
- Following the owner's revised scope, add an initial non-exhaustive global
  directory of twelve suppliers publishing readable HTML or text-PDF protocols,
  rather than a Europe-only company list. Shared catalog records retain dated
  protocol references, country codes and official country sources for filtering.
  Readable documents are not executable workflows or byte-pinned protocol copies.
- Keep new rows discovery-only. Shared preflight/quote/readiness cannot grant
  eligibility from `catalog_only`, and no unrelated provider inherits GeneArt's
  fallback turnaround text. Existing GeneArt/metabion adapters and automatic
  routing remain separate; no submission, order, provider preference, laboratory
  success or native GUI acceptance is established. Record review/CLI regression
  and LF/CRLF catalog-registration coverage; human scientific acceptance remains open.
- Verification: three new Rust unit tests passed before the fast-forward onto
  main `4283b440`; the merged CLI/docs-helper build, `cargo check -q --locked`
  (also with `--tests`),
  two real-CLI regressions (including four existing handoffs), 87 source/checkout
  tests and canonical tutorial-catalog freshness pass. A contradictory synthetic
  overlay also cannot enable a catalog-only adapter. The macOS linker retains
  its non-blocking large `__eh_frame` warning. Full Rust/native GUI/scientific
  acceptance is not inferred. Preserve unrelated `outputs/`; no push.

## 2026-10-19 - Integrate The Second Worktree's Gel Workbench

- Merge `gentle_rs_2_main` at `3a4e458b` into main, interpreting the owner's
  `gentle_rs_2` shorthand as the existing second worktree branch. Preserve
  the newer planning time/cost slice and both expression repairs.
- Resolve the sole conflict in `decisions.md` by retaining gel-profile
  boundaries under measured gels and the independent advisory planning
  section unchanged. Keep shared engine/protocol/rendering, GUI/Shell/MCP
  routes, parser dependency pins, authored regressions and incoming provenance.
- The incoming verification record identifies a base plus uncommitted working
  changes, not this integrated SHA. Retain it at that boundary; do not claim
  integrated Rust/native/full-suite or scientific acceptance from it. This
  merge runs no local Rust, invokes no providers and performs no capture.
- Preserve `paper`, `output/`, the untracked planning prompt, other worktrees
  and historical evidence; no push, dispatch, tag or publication.
- Integration verification: 24 focused fixture/source tests and 118
  tutorial-checkout/release-policy tests pass, including LF/CRLF. Matrix
  totals, required gel/expression rows, preserved planning decision/module,
  documentation status and whitespace pass. Roadmap stays 400 lines;
  release-gate is four OK, session-close four OK/two expected scope/worktree
  warnings/no failures. Integrated Rust/native acceptance remains pending.

## 2026-10-19 - Annotate The Expression MCP Introspection Contract

- The completed Windows job at `33e67234` exposes two additional primary
  full-registry failures: the newly named expression tool remains registry-only
  in `introspect capabilities` and `introspect all`. Register it with the
  existing read-only/no-project inspection helper and its seven optional
  transport arguments; no biology, runtime dispatch or readiness policy changes.
- Add a focused direct/aggregate regression for shared facts, optional arguments,
  registry identity and unchanged engine state. Keep the existing all-registry
  assertions intact; neither weakening tests nor hiding missing annotations.
- Verify Glen's archive and all 66 manifest-listed files, record focused parity
  closure and the inspector failure at their actual source, and narrow the
  remaining handoff to the hosted-layer and introspection repairs. Passed
  expression/parity groups and earlier audits are not reissued.
- Retain the in-progress CI observation separately from its completed Windows
  failure; no normal-CI, native, live-model, package or scientific pass is
  inferred. No local Rust, push, dispatch or provider call; preserve unrelated
  `paper`, `output/`, the untracked planning prompt and historical evidence.
- Offline verification: 132 tutorial-checkout/release-policy/specialist tests
  pass, including LF/CRLF. Documentation status, the five-command recheck's
  shell syntax/links, unchanged production inspector and whitespace pass.
  Roadmap remains 400 lines; release-gate is four OK and session-close has
  four OK, two expected scope/worktree warnings, no failures. Both repaired
  Rust boundaries still require external execution.

## 2026-10-19 - Correct The Inspector Hosted-Layer Regression

- Glen reproduces the small hosted-window assertion at `33e67234`: six of
  seven inspector tests pass, and the exact failing test fails again alone.
  Opening deliberately requests a foreground frame; the test incorrectly
  asserts the middle layer. Production rendering/focus behavior is unchanged.
- Exercise foreground-on-open and the following middle-layer frame explicitly,
  retaining focus-request consumption, visible window, report and unchanged
  engine-state assertions in each pass. Do not accept either layer loosely or
  remove the visibility check. Rust execution remains pending with Glen/CI.
- Eighteen offline specialist/tutorial source tests and whitespace pass. No
  local Rust, push, dispatch, capture or provider/model call. The separate
  newly observed MCP fact-annotation omission is not hidden by this test fix.

## 2026-10-19 - Separate Advisory Cloning Time And Cost

- Add output-only planning estimate v2: optional hands-on, unattended and
  elapsed scenario ranges, an explicit time basis, and dependency-aware step
  schedules. One restriction/ligation routine uses documented synthetic
  planning defaults; the other 21 retain labelled legacy elapsed scalars and
  unknown breakdowns, never invented zero work. In-silico macros are unchanged.
- Preserve the previous cost total while exposing stock-draw value, a one-unit
  missing-material purchasing proxy, machine run and routine base. Explain
  per-class contributions, unknown prices, delay prefixes and legacy machine
  occupancy basis. These figures are not orderable quotes or resource-aware
  schedules, and no wet-lab success or platform acceptance is established.
- Surface the same fields and labels in shared consultation/list/explain/
  compare output and Routine Assistant. Preserve routing gaps, ranking formulas,
  guardrails, profile/objective schemas and the broader parked wet-lab work;
  no release gate or candidate ledger is changed.
- Verification: 37 focused default-feature Rust unit tests and the canonical
  parity-freshness test pass, as do `cargo check -q --locked`, 72 LF/CRLF
  checkout tests, scoped formatting, documentation status and whitespace.
  The macOS test linker emits its large `__eh_frame` warning; full-suite and
  native/platform acceptance remain separate. Session-close has no failures;
  unrelated `outputs/` is preserved and nothing is pushed.

## 2026-10-19 - Integrate Both Branches And Narrow Glen's Follow-Up

- Merge `gentle_rs_2_main` at `03e1b800` and `gentle_rs_3` at `b3b3e8a9`
  into main, preserving public TapeStation fixtures/regressions, guarded
  VKORC1 preparation, expression MCP/agent alignment and retained teaching
  captures. Both integrations are conflict-free; no new capture is performed.
- Preserve the tube parity repair and newer expression registry projection.
  Commit one concise post-push Glen request for canonical parity/catalog
  freshness, seven inspector tests and the new MCP/agent/semantic-locator
  paths. The old covering checklist becomes background; completed `394dd5d`
  audits are not reissued and no model or native acceptance is inferred.
- No local Rust, Claude invocation, push, dispatch, provider/model call,
  package build or publication. Preserve `paper`, `output/`, other worktrees,
  historical evidence and the separate opt1 fallback. External execution of
  the integrated source remains pending, not an interim development freeze.
- Integration checks: 35 focused source/fixture/audit-guard tests and 118
  tutorial-checkout/release-policy tests pass, including LF/CRLF. Matrix row
  totals, tube/MCP rows, handoff shell syntax/links, documentation status and
  whitespace pass; roadmap remains 400 lines. Release-gate is four OK;
  session-close has four OK, two expected worktree/scope warnings, no failures.

## 2026-10-19 - Develop A Shared Measured-Gel Comparison Workbench

- Add one `GelWorkbench` operation/shared `gel-image workbench` route and a
  backward-compatible default-empty store for original sources, integrated-bin
  profiles and frozen comparisons. GUI, CLI, MCP and scripting reuse it;
  detection/inspection are read-only, imports/results are undoable and report
  export is an explicit no-clobber external write. Update capability/glossary
  and parity projections without a second adapter calculation.
- Add bounded PDF embedded-raster import with original/document and derived
  image hashes, explicit ambiguous-object selection, preserved supported soft
  masks and refusal of unsupported/encrypted structures. Add only opt-in
  native D5000 thumbnail ingestion: encrypted numerical members remain
  unsupported, private payloads/logs are never interpreted, and original archive
  bytes stay in local storage rather than operation/agent feedback. Pin the
  `lopdf`/`zip` parser dependencies; no Python/runtime ABI is introduced.
- Propose image peaks from explicitly drawn lanes, with polarity, smoothing,
  prominence, spacing and scan budgets; require separate acceptance of sample
  marks and retain confirmed ladder assignments. Derive calibrated display
  profiles with explicit background, white-alpha policy and optional missing
  marker intervals. Import declared numeric bin areas separately, retaining
  exact CSV bytes including LF/CRLF and distinguishing absent data from zero.
- Compare arbitrary compatible stored lanes across images/runs on explicit
  common valid size support: conserve integrated weights, disclose within-bin
  uniformity, record exclusions, unit-area shape normalization, quantiles,
  threshold fractions, weighted QQ points, KS distance and Wasserstein-1.
  No pixel/bin-based significance p-value, concentration, yield or gene-identity
  claim is made. Explicit linear combinations preserve signed residuals and
  missing operands instead of fitting/clipping a custom-primer contribution.
- Extend the existing background-worker editor with source controls, reviewed
  proposals, cross-run selectors, saved summaries/QQ, explicit coefficients
  and ordered before/after PDF/JSON export. Render a paired overview, source
  provenance and frozen detail/curve pages through the existing vector-PDF
  backend. Retain full hover labels in SVG; PDF is static. Update tutorial
  10.03's former global absence claims while keeping its real-data exercise
  size-only, and document the statistical interpretation in `gel_workbench.md`.
- Verify locally after the owner authorizes targeted Rust execution: 90 protocol,
  15 renderer, 48 workbench and 41 gel-sizing filter tests pass, with overlapping
  coverage counted separately. The optional visual writer passes explicitly;
  the five-page real-PDF report is rendered and inspected. Shared glossary parse,
  CLI-doc coverage, canonical parity freshness and locked Cargo check pass.
  Python fixture/LF-CRLF checks pass (79 tests, one explicit CLI-binary skip).
- Repair bugs exposed by those runs: use versioned stored-channel RGB luminance
  rather than implicit transfer conversion, reject invalid float channels,
  composite transparent previews over white while preserving opaque bytes and
  warnings, and enforce unknown-field rejection on the empty `inspect` action
  without changing its JSON. Correct headless texture-delta handling and the
  synthetic PDF writer's default xref mode; keep production PDF guards strict.
  Reuse reviewed real calibration assignments, follow invoked PDF text forms,
  and retain the unchanged sizing/math/source hashes. Tests run serially with
  debug symbols disabled; release profiles remain unchanged. Resolve the existing
  Swift bridge's outer-sandbox build restriction without a source workaround.
- Record exact local commands, source base plus uncommitted patch, toolchain,
  scopes and limitations in `gel_workbench.md`. Native GUI/Windows/Linux, full
  workspace, raw numerical inputs and human scientific acceptance remain open;
  old sizing evidence does not establish distribution accuracy. No Claude call,
  push, workflow dispatch, release or new Glen freeze/request performed.
- Actual vendor point-trace integration/unencrypted numeric format evidence,
  encrypted D5000 numerical decoding, standalone residual PDF pages, ratios/fitted mixture models and
  replicate-based inference remain open. Owner authorized direct development
  without another Claude consultation; this does not add a `.13` release gate
  or a new branch-specific Glen freeze/request.

## 2026-10-18 - Reconcile VKORC1 Platform Evidence And Audit Preparation

- Recheck run `38774813595` at `b2b6b30a` through the GitHub run/jobs API and
  decoded macOS/Windows logs: both execute all five stripped-child families
  with 12/2/7/2/2 passes and null child stack overrides. Preserve the overall
  failed run: macOS has two later storage-test failures, Windows one; full
  Linux skips. Link the already-recorded newer Linux/Windows `1c5be317` passes
  without converting that README-metadata failure into a green complete run.
- Correct the active next-action section rather than rewriting old receipts.
  Retain `6112095d` as implementation provenance, not an executable default;
  require an explicitly approved full published SHA and successful same-source
  normal push-CI run. Preserve ref/source/workflow/event/outcome guards and the
  non-atomic-dispatch warning. No source is selected and no command dispatched.
- Add an offline test of the actual documented Bash block using only a fake
  `gh` function and empty PATH: missing/malformed inputs, moved refs and
  mismatched/failed/incomplete/wrong-event CI cannot reach even a simulated
  dispatch. Keep real-data, physical-host and package acceptance open and use
  the single Glen handoff; the owner's existing `.13` aim is unchanged.
- Complete the requested rebase onto main `8f37453b`, preserving canonical
  parity/inspector and TapeStation follow-ups in the one 400-line roadmap.
  No local Rust, Claude, push, live dbSNP/reference fetch or publication.
- All 54 focused Python tests pass, including twelve offline command-guard
  scenarios and unchanged frozen-evidence checks. Documentation status and
  whitespace pass; real dispatch, new-source Rust and native/scientific
  acceptance remain unrun.

## 2026-10-18 - Repair Tube Parity Documentation And Record Glen's Return

- Apply the two missing tube-operation rows and five shell-only count changes
  from Glen's retained canonical generator output; preserve newer main's
  expression-inspector surfacing. No runtime, glossary or policy change.
- Verify the supplied archive checksum, small manifest and all 210 listed
  files. Record the `394dd5d` source/toolchain, focused sequence-design and real
  CLI passes, expression/storage replay, rack/labware and nine-file historical
  carrier comparison, without promoting the separate failed CI to a pass.
- Update the six-item ledger, sequence-design acceptance and remaining handoff:
  completed source-bound checks are not reissued; parity freshness/normal CI
  and the newer inspector remain pending. Native, live-agent, scroll, package
  and scientific verdicts stay separate; roadmap remains 400 lines.
- No local Rust, push, dispatch, model/provider call or package build. The
  regeneration wrapper invokes Cargo, so apply only its hash-verified retained
  delta and check it offline; canonical Rust freshness still requires Glen/CI.
  Preserve `paper`, `output/`, raw audit deliveries and historical evidence.
- Offline verification: 117 tutorial-checkout/release-policy tests pass,
  including LF/CRLF. Retained-output composition, row totals, 42 local fragment
  links, documentation status and whitespace pass. Release-gate is four OK;
  session-close has four OK, two expected scope/worktree warnings, no failures.

## 2026-10-18 - Protein Expression Interface Parity And Tutorial Screenshots

- Expose named, read-only MCP `protein_expression_handoff` through the existing
  shared command, with strict optional arguments and inline object payloads.
  Register discovery/parity surfaces and remove its stale MCP exclusion; no
  new biology, readiness rule, provider default or submission route is added.
- Add an inner-agent control-card rule for the same report/inspector, explicit
  product/provider choices, typed withholding and reviewed-result feedback.
  Author MCP/shared-shell/GUI and deterministic inner-agent command comparisons;
  source checks do not establish live-model behavior or native acceptance.
- Add read-only semantic window/control/status locators for capture, preserving
  copy-only actions and project state. Extend 09.03 with four-interface examples
  and the required four synthetic screenshots, captions and provenance. Repair
  stale tutorial text claiming the MCP tool/GUI inspector did not exist.
- Retain four real window-only macOS captures from the owner-rebuilt GUI at
  `9f01098b`, with exact binary/input/image hashes and an unchanged synthetic
  project. Add image references/graphics metadata and a manual receipt with
  explicit missing typed-report/snapshot evidence; no automated acceptance is
  fabricated. The parity follow-up is not compiled into this binary.
  No local Rust build/test/check, model/provider call, push or paused-goal
  change is performed here.
- Offline verification: 19 focused source/tutorial/publication tests and 71
  checkout tests pass, including the real PNG/project bindings under LF/CRLF.
  The visual archive checker passes for 67 tutorials. Whitespace is clean;
  session-close has four OK, two expected worktree/scope warnings, no failure.
  Canonical Rust generator/parity checks and the authored adapter tests remain
  unexecuted locally; the captures establish neither integrated adapter parity
  nor release/native scientific acceptance.

## 2026-10-18 - Give The GUI Manual A Guided Entry Point

- Put a short menu-first session and task-based navigation before the advanced
  GUI reference. Explain tutorial projects, sequence versus project opening,
  explicit subject focus, save/export and session-local undo boundaries.
- Link existing maps, primers, Gibson, reference/TSS evidence, gels, racks,
  the merged read-only expression inspector and consent-bound help. Preserve
  detailed reference sections, existing anchors, screenshots and confidence
  limits; no new GUI or scientific acceptance is claimed.
- Add an offline navigation/content guard. No local Rust, application/capture
  execution, provider/model call, push or dispatch; `paper`, `output/`, other
  worktrees and historical evidence remain untouched.
- Final offline suite: 132 passes and five explicit binary-dependent skips
  across 137 tests, including the merged specialist/tutorial contracts and
  LF/CRLF coverage. Documentation, links and whitespace pass; release-gate is
  four OK. Session-close has four OK, two expected worktree/scope reminders and
  no failure. Runtime/native acceptance remains open; roadmap stays 400 lines.

## 2026-10-18 - Integrate The Protein Expression Inspector

- Merge `gentle_rs_3` at `5893ebb0` into main without conflicts, retaining its
  read-only inspector, shared UI-intent route, tutorial/discovery changes and
  seven authored adapter regressions. No provider/model execution is performed.
- Keep the roadmap's 400-line layout with concrete pending verification
  criteria. Extend the current Glen handoff for inspector/report parity,
  missing inputs, stale workers, copy-only actions and canonical freshness;
  source checks do not close Rust, native or biological acceptance.
- Preserve the earlier CLI quick start, screenshot policy, unrelated `paper`,
  `output/` and the other worktree's `outputs/`. No local Rust build/test/check,
  push, dispatch, package operation or historical-evidence rewrite.
- Integration source/documentation checks pass 21/21, including the existing
  LF/CRLF documentation fixture; documentation status and whitespace pass.
  Rust, actual-CLI, canonical generator and native inspector checks remain open.

## 2026-10-18 - Teach The Real TapeStation Comparison And Bound Lane Algebra

- Extend existing tutorial 10.03 with the public two-report replay, saved-report
  GUI inspection, exact cell-line/priming/cleanup pairings and all ten vendor
  region summaries. Keep the synthetic exercise intact and mark region windows
  as unmatched; do not turn reported means into distributions or cleanup effects.
- Retain a source/hash/page-bound transcription of those tables, with LF/CRLF
  coverage and tutorial/pairing regressions. Distinguish physical length
  enrichment from targeted priming, absent comparisons from passes, and selected
  custom/mix peak marks from identified molecules or complete smear profiles.
- Record a separate shared-engine plan for numeric trace import, source-bound
  overlays, justified distribution measures and signed lane algebra. The
  supplied original before-cleanup `.D5000` contains encrypted measurement/model
  members; no trace is decoded or fabricated, no operational logs are published,
  and the later export/file remains pending. No profile or algebra operation,
  automatic detector, native GUI or biological acceptance is claimed.
- Run 97 Python tests with two explicit unrelated release-binary skips; the
  real gel CLI test and LF/CRLF checks pass. Catalog/manifest checks pass at
  67 entries/30 executable chapters, using the existing `1c5be317` helper with
  unchanged generator source; a fresh retained tutorial CLI replay also passes.
  No local Rust build/check, push or new candidate acceptance is performed.

## 2026-10-18 - Exercise Real TapeStation Gels Through GENtle

- Retain the owner's two public-use-approved 26R266 D5000 PDFs, their unscaled
  embedded gel PNGs and separately recorded annotation-assisted coordinates and
  vendor values. Document extraction, hashes, lane associations, two-ladder
  grouping, expired-ScreenTape warnings and the 100-5000 bp calibration limit.
- Add an ordinary engine regression plus an existing-CLI replay for import,
  sizing, project reopen, shared-Shell inspection and JSON/TSV/SVG export. Wire
  the replay into native CI using its already-built CLI; no extra build or
  dependency. Protect the hash-bound inputs with scoped LF/CRLF checkout tests.
- The actual macOS CLI replay compares all 13 supplied vendor sample peaks
  within 0.890%, and 14 cross-ladder controls within 3.671%. Three out-of-range
  marks stay null; 15 after-cleanup estimates have no vendor peak-table value
  and retain null agreement rather than a false pass. No calibration defect
  was found and no sizing mathematics is changed. This is not automatic peak
  detection, independent assay validation or a native GUI verdict.
- Replay binary source is `1c5be3175323eec41359b980b5a41e22c7edaec1`; canonical
  gel implementation files match working source `78e43576`. All 83 Python
  tests complete with two explicit skips, including the supplied-CLI regression;
  SVGs were rendered and inspected. New Rust-test compilation, Cargo check,
  native Windows and whole-candidate acceptance remain pending with CI/Glen;
  no local Rust build, push, dispatch or publication is performed.

## 2026-10-18 - Give The CLI Manual A First-Session Entry Point

- Put a short introduction, read-only discovery commands, installed/source
  invocation guidance and explicit saved-project handling ahead of the advanced
  reference. Link a worked sequence example without requiring raw JSON first.
- Add a task-based tutorial index at the README-linked `#commands` anchor and
  label the long command block as independent reference examples, not a script.
  Preserve all existing reference sections/anchors, README version metadata,
  tutorial sources and acceptance boundaries; no generated content is changed.
- Add an offline guard for discovery-first ordering, safe project guidance and
  the new navigation targets. No local Rust, GENtle execution, capture, model
  call, push or dispatch is performed; Claude consultation was offered but not
  requested or run. `paper` and `output/` remain untouched.
- All 116 tutorial-checkout/release-policy tests pass, including navigation and
  LF/CRLF checks; documentation status and whitespace pass. Release-gate reports
  four OK, and session-close reports four OK, two expected dirty-file/scope
  reminders and no failure. The roadmap remains unchanged at 400 lines.

## 2026-10-18 - Clarify GUI Screenshots Versus The Disabled CLI Bridge

- Correct the CLI manual's blanket screenshot wording: desktop Linux/macOS
  `Agent help` uses egui/eframe viewport capture with local preview and explicit
  sending; an agent-requested image still requires one-window user consent.
  The reserved `screenshot-window` route and `--allow-screenshots` stay disabled.
- Cross-link the GUI capture policy and document the separate macOS 14+
  ScreenCaptureKit feature/Screen Recording permission boundary. Replace the
  stale manual-only image wording with the existing SVG and reviewed tutorial
  evidence/staging routes, without enabling background capture or publication.
- Add an offline LF/CRLF semantic documentation regression. No capture,
  provider/model call, runtime/policy change, local Rust build/check/test, push
  or workflow dispatch is performed; native platform verification is not claimed.
- All 115 tutorial-checkout/release-policy tests pass. Documentation status,
  link fragments and whitespace pass; release-gate is four OK. Session-close
  has four OK, two expected dirty-file/scope reminders and no failure; the
  roadmap remains unchanged at 400 lines. `paper` and `output/` are untouched.

## 2026-10-18 - Read-Only Protein Expression Handoff Inspector

- Add Services/palette/shared `ui open|focus|close protein-expression-handoff`
  access to the existing v2 handoff report. Explicit product, pasted reviewed
  requirements and optional provider inputs run through the shared command on a
  history-free background snapshot; no provider/product defaults are loaded.
- Present readiness and unanswered questions, sequence/CDS/tag evidence,
  unchanged candidate rows, neutral/provider drafts and typed withholding
  reasons. Reports and shared suggested commands can be copied, not executed.
  Request/project changes reject stale results; inspection never commits state.
- Extend tutorial 09.03 with synthetic GUI neutral/withheld/projected paths,
  report comparison, stale/close checkpoints and unchanged project/history
  checks. Author deterministic GUI adapter and offline tutorial contracts.
- Rust builds/tests, canonical parity generation and native acceptance remain
  with Glen/CI; only source formatting was run locally, not Rust builds/tests/
  checks. No push, provider/model call or capture.
- Offline verification: 15 focused tutorial/source tests and 68 checkout tests
  pass, including LF/CRLF policy coverage; whitespace is clean. Session-close
  reports four OK, two expected dirty-worktree/scope reminders and no failure.

## 2026-10-18 - Integrate Rack And Tube Work Into Glen's Verification Request

- Merge `gentle_rs_2_main` at `5b1da7d3` into main. Resolve only the roadmap's
  session-summary conflict by retaining the current handoff/cadence and the
  incoming rack/resource scope; preserve both histories and authored tests.
- Extend the single Glen handoff with protocol/renderer, headless/default
  labware and rack-export checks, source-bound tube provenance, generic-op
  confirmation/state preservation and before/after legacy carrier baselines.
  Native and physical-fit acceptance remain separate; no new carrier decision.
- Explicitly retain the `8a0e2670` match-limit and `958b2238` 180/10,800-case
  IUPAC follow-up, including actual CLI execution rather than skipped tests.
  These commits were already integrated; offline passes do not close Rust
  acceptance or replace the historical `de9df8af` verdict.
- No local Rust, push, dispatch, model/provider call or package build. Preserve
  `paper`, `output/`, historical evidence and the separate opt1 fallback.
- Integration checks: 115 offline tutorial/release-policy/template-extraction
  tests pass, plus 18 sequence-design oracle/harness tests; four actual-CLI
  cases skip without a supplied binary and remain pending. Documentation,
  links and whitespace pass; release-gate is four OK, and session-close has
  four OK, two expected worktree/scope reminders and no failure. Roadmap stays
  400 lines. No OpenSCAD mesh or Rust-exporter acceptance is claimed here.

## 2026-10-18 - Commit Received Prompts And Consolidate Glen's Return Path

- Preserve the three received release-link, sequence-design and original Claude
  VKORC1 prompts verbatim as historical records, not active instructions.
  Distinguish their stale status/proposed policy from current decisions and
  retain the issued sequence-design handoff's SHA correction.
- Add one covering Glen handoff for the next owner push: verify the metadata
  repair, pending sequence-design Rust/actual-CLI paths and integrated .13
  tutorial paths without another release freeze or implicit dispatch. Define
  the owner-relayed response and small hash-manifested evidence delivery;
  remaining six-gate and release/native/scientific verdicts stay separate.
- Include the existing sequence-design README's `--locked` test instruction.
  Leave `paper`, `output/` and historical evidence untouched. No local Rust,
  push, workflow dispatch, model/provider call or package build is performed.
- Offline verification: 114 tutorial-checkout/release-policy tests pass,
  including LF/CRLF; documentation status, handoff link targets and whitespace
  pass. Release-gate reports four OK; session-close reports four OK, two
  expected working-tree/scope reminders and no failure. Roadmap stays 400 lines.

## 2026-10-18 - Retain Terminal Linux And Windows Regression Evidence

- Follow run `39066178748` at `1c5be317` through terminal failure. Linux and
  Windows both fail the same README release-label guard, not separate runtime
  defects; retain original final API snapshots and Windows CRLF/BOM log hashes
  beside the earlier Linux and in-progress records.
- Record the five actual stripped-child families passing 12/2/7/2/2 on each
  platform, including named worker/SPDI tests and null stack overrides. Root
  libraries pass 4,182/4,121 with 14 ignored each; those results do not turn the
  failed workspace/candidate into a pass. The repair at `57a2403a` is untested
  by this older run. Update the consolidated request so the finished bounded
  stack audit is not reissued, while all native/agent/scroll/package gates stay
  at their actual sources and scopes. No push, restart, dispatch or local Rust.
- Offline documentation/retained-evidence checks pass 24/24; whitespace and
  documentation status pass. Session-close has four OK, the expected unrelated
  dirty-file/scope reminders and no failure; roadmap remains at 400 lines.

## 2026-10-17 - Catch README Release-Label Drift Before Rust CI

- Diagnose Linux job `117494244802` at `1c5be317`: the root library passes
  4,182 tests (14 ignored), then the release-metadata integration test rejects
  the renamed README package-version label. Retain the failure, log hashes,
  five actual null-child-stack filter passes and remaining six-gate boundaries.
  The four storage and two reconstruction regressions pass at that source;
  neither a whole-workspace nor final-candidate pass follows.
- Include the existing one-line working-tree README correction deliberately,
  leaving the unrelated crate README change unstaged. Add an offline guard for
  the exact version-label contract and renamed/stale/missing negative controls,
  including LF/CRLF checks, to the existing fast tutorial-checkout CI gate.
  Do not weaken the Rust guard or change the package version. Local Rust and
  new-source acceptance remain unrun; no push, dispatch or package operation.
- Local offline verification passes all 114 tutorial-checkout/release-policy
  tests, including the README negative control and real LF/CRLF clones.
  Documentation-status/whitespace checks pass; session-close reports four OK,
  two expected dirty-file/scope reminders and no failures. Roadmap stays at
  400 lines. The Rust integration test itself still needs external execution.

## 2026-10-17 - Record Integrated CI Without Inheriting Acceptance

- Update the six-item Glen checklist from the existing push run at `1c5be317`:
  retain original run/job API snapshots and completed headless/safety log hashes.
  Record Linux dev/headless compile success, the actual toolchain/profile and
  18 sequence-design offline passes/four CLI skips, without a full-platform or
  final-candidate verdict while Linux/Windows continue running.
- Recheck 16 retained-record contracts without altering historical evidence.
  Optional GUI, authenticated-CLI and scroll jobs skip; native/agent/package
  acceptance stays open under the owner's release cadence. No local Rust,
  push, restart, dispatch, model call or package operation is performed.

## 2026-10-17 - Bound Rack Processing And Add Tube Reference Models

- Add a shared 1,536-position engineering budget with checked multiplication
  before rack coordinate expansion, reflow and export. Zero, oversized and
  overflowing grids refuse with `InvalidInput`; historical snapshots still
  deserialize intact. The GUI shows an unsupported-grid explanation instead
  of expanding the grid, and export refusal preserves existing target files.
- Add static Eppendorf Safe-Lock 0.5/1.5/2.0 ml drawing profiles, retaining
  source PDF hashes/revisions/pages and exact, approximate or unknown dimension
  status. Add deterministic solid outer-body/collar OpenSCAD visualizations;
  cap, hinge and cavity remain omitted and interpolation is explicitly labelled.
  No existing carrier geometry, persisted tube binding, fit/manufacturing claim,
  support method, storage box or `.13` acceptance expansion is introduced.
- Expose inspection/export through shared typed operations and generic `op`,
  with artifact-write introspection and collapsed Rack-workspace controls.
  Author protocol, renderer, engine, shared-shell/readiness and headless-GUI
  regressions, including state preservation, legacy result decoding and I/O
  refusals. Document source provenance and the deferred carrier decisions.
- At base `1c5be317` plus this patch on macOS, both offline model tests passed
  (all three body templates rendered with OpenSCAD 2026.04.04 and finite mesh
  bounds checked); 71 tutorial/source/checkout tests passed, two explicit
  real-CLI cases skipped. Formatting-only rustfmt and whitespace checks passed.
  OpenSCAD initially failed Qt CPU detection inside the sandbox; the approved
  outside-sandbox run passed after fixing the OFF-reader header assumption.
- No local Rust compilation, test, Cargo check or native GENtle run was made
  under the standing owner restriction. Rust/default/headless and native
  acceptance remain Glen/CI work, as do byte-exact legacy carrier baselines
  captured from the pre-change source. Template mesh checks are not execution
  of the Rust exporter or evidence of physical fit. No dependency, push,
  dispatch, release or scientific-output change is included.

## 2026-10-17 - Stabilize Reconstructed Container Identities

- Address Glen's reported headless storage failure at `b2b6b30a` (three passes,
  one failed engine/shared-shell parity test). Sort sequence IDs before creating
  missing fallback containers instead of assigning identities from randomized
  HashMap iteration. Existing container IDs, source bindings and creation records
  are not rewritten; no report/fixture comparison is relaxed.
- Add synthetic engine reconstruction regressions across six insertion orders,
  with exact ID/member assertions, idempotence, existing-counter continuation
  and persisted-state reopen preservation. Keep the existing storage parity
  test unchanged so it continues to exercise the actual public shell boundary.
- Offline verification: 48 Python storage-tutorial/release-policy tests passed;
  documentation-status guard and whitespace check passed; release-gate reported
  four OK, no warnings/failures. Session-close reported four OK and two expected
  reminders (dirty/untracked unrelated files and manual scope confirmation);
  roadmap remains at 400 lines. These checks do not execute the Rust regressions.
- Local Rust tests/checks and real-CLI acceptance remain unrun. Glen/CI should
  repeat `gene_set_arrangement` and `reconcile_containers` headless and default-
  feature library filters with an explicit isolated target, then the existing
  CLI/parity gates. No push, new dispatch, model call or historical evidence
  rewrite is included; native screenshots retain their reported source boundary.

## 2026-10-16 - Register And Gate The Minimal Release Tutorials

- Register storage tutorial 03.10 in source/catalog/index discovery and the
  review manifest without claiming a review or generated runtime chapter.
  Refresh 09.03's discovery text for provider-neutral drafts and explicit
  provider selection. Correct 03.10's direct-CLI versus shared-Shell result path.
- Add opt-in real-CLI replay of the committed expression/storage starters in
  isolated temporary projects: neutral/withheld/selected provider reports,
  unchanged review files, placement refusals, persisted set/tube provenance,
  reload and repeatable SVG/SCAD exports. Require an explicitly supplied binary;
  missing binaries fail rather than skip. Wire replay after the existing CLI
  smoke on Windows/macOS/Linux, without another build or workflow dispatch.
- Add fast source/discovery CI coverage and a real LF/CRLF catalog regression
  with a missing-registration negative control. Correct the external workflow
  test command to `--lib workflow_examples` and retain the parity trio.
- At local base `24de3978` plus this patch on macOS, 82 tutorial/source/checkout
  tests and 103 packaging-policy tests pass; five optional real-binary cases
  skip. YAML parsing and whitespace checks pass. Catalog projections were
  updated directly against the source contract, not regenerated with Rust;
  full generator freshness and real CLI replay remain unverified. No Rust,
  GENtle binary, Claude, provider/model, push or dispatch was run. Workflow
  snippets, fresh SCAD rendering, native/package and release acceptance remain
  in the preparation handoff; no engine/schema changes or historical artifacts.

## 2026-10-15 - Integrate Recovered Documentation Without Replacing Newer Work

- Rebase the recovered October 7 cleanup onto current main, preserving the
  published .12 evidence, .13 scope, Ubuntu runner pin, newer VKORC1 and
  sequence-design work, and conditional primer panel fan-out plan. Retain the
  exact original snapshot on a separate backup branch.
- Refresh the embedded preview for .13, consolidate completed request links
  into their historical result, and retain the older acceptance scope with an
  explicit historical boundary. Do not reopen completed package/CI gates or
  turn pending native/scientific work into acceptance.
- Carry over documentation-lifecycle and catalog guards with LF/CRLF tests;
  preserve version-pinned historical links and the newer historical pointer.
  No runtime Rust, dependency, generated tutorial/scientific baseline, provider,
  model, push, dispatch or publication change is included.
- Verification: 231 offline checks run, 228 pass and three explicitly disabled
  real-binary checks skip. The seven focused status tests also pass separately;
  visual inspection covers 66 tutorials, 86 declarations and 87 assets. Main's
  publication, .13 gate/priority and conditional fan-out sections are preserved
  verbatim. Whitespace and release-gate checks pass; session-close reports four
  OK, two intentional worktree/manual-scope warnings and no failures. Roadmap
  remains 400 lines; Rust/real-CLI and native acceptance are not claimed.

## 2026-10-15 - Integrate The Ubuntu 24.04 Runner Pin

- Merge `pin-ubuntu-2404` (`5e12565a`) at the owner's request, pinning ten
  formerly rolling jobs across CI, release, container and candidate workflows.
  Build steps, permissions, triggers, dependencies and package profiles stay
  unchanged; this is not an exact runner-image pin or Ubuntu 26 qualification.
- Reconcile release instructions and candidate status with the integration.
  Keep `package-opt1-fallback` separate and opt2 active. No push, workflow
  dispatch, local Rust build/check/test, package build or publication is run;
  hosted verification and release acceptance remain pending.

## 2026-10-15 - Add Exhaustive IUPAC Matcher Coverage

- Add literal, independently declared base/complement memberships for all 15
  IUPAC symbols in Rust and Python tests. Cover 180 symbol/base/strand cases
  and 10,800 two-symbol/repeated-dinucleotide/strand cases with fixed flanks.
- Rust compares complete production-matcher hit records, including overlapping
  windows, half-open coordinates, reverse-complement order and palindrome
  deduplication. Python checks the existing audit oracle's presence predicate
  without deriving expectations from Rust masks or the oracle's mapping.
- All 14 offline Python oracle/harness tests pass; whitespace checks pass.
  Rust tests, Cargo check and Rust formatting remain unrun locally under the
  owner restriction. Record those checks for Glen/CI without requesting another
  interim acceptance freeze. No production matcher/solver, scientific fixture,
  tutorial, generated artifact, dependency or approval semantics change.

## 2026-10-15 - Prepare Remaining VKORC1 Acceptance Without Dispatch

- Reconcile Claude's dated request with existing records: Windows synthetic
  dbSNP/SPDI/pair coverage is already evidenced at df5c8244; de9df8af CI has
  null child-stack receipts but aborts in its first filter on both platforms.
  Rehash both original local logs without retrieval or rewriting evidence.
  Preserve the later 6b7109db focused Linux 12/12 repair pass independently;
  Windows, other filters, native/public and package gates remain open.
- Prepare one owner-approved ci.yml request targeting the committed Python
  repair 6112095d, with Linux/audit_followups/audit_public_vkorc1 inputs,
  successful normal-CI and exact-ref guards, known side jobs and per-job
  artifact criteria. This is not an executed dispatch, a main freeze or a
  selected .13 aim; a different merged source needs deliberate owner selection.
- Add the physical macOS/Linux and native-Windows 08.04 checklist: multiallelic
  refusal with unchanged state/history/view, explicit-T unsuffixed pair, C/T
  identity, viewport access, genomic-forward labels and approved raw captures.
  Keep isolation blocks environmental and extracted-package checks separate.
- Record the bounded request/scope and typed residual verdicts. All 41 offline
  public/native-helper, frozen-CI and runner tests pass; owner-command Bash
  syntax and whitespace checks pass. No local Rust, network retrieval, model,
  push, workflow dispatch, package or release execution. Historical receipts,
  scientific fixtures, engine/GUI/workflow code and Cargo.lock are unchanged.

## 2026-10-15 - Prepare Internal.13 Candidate Handoff

- Draft user-facing A/B/C and post-.12 release notes with explicit verification
  boundaries and an entirely Pending candidate ledger. Reconcile the old
  undecided-aim handoff; keep native latency/import/profile/live-agent and
  historical scientific work non-blocking without manufacturing acceptance.
- Document owner integration/push, separate Ubuntu-pin merge/push before
  selection, full Linux plus Windows/macOS CI, opt2 build-only packages/container,
  conditional opt1 new-candidate fallback, Glen's checks, owner publication and
  post-confirmation .14 rollover. Pin/fallback stay separate and unmerged.
- Record new tutorial catalog/generated replay and fresh storage SCAD as
  external prerequisites. No local Rust, Claude, push, dispatch, provider/model
  action, historical evidence rewrite or publication is performed.
- Verification: 80 offline tutorial/checkout tests complete, 77 pass and three
  optional real-binary cases skip; active opt2 and separate fallback policy
  suites each pass 103/103, pin-branch candidate checks 46/46. Whitespace passes;
  session-close reports four OK, two intentional scope/worktree warnings and
  no failures. Roadmap remains 400 lines; Rust/runtime acceptance stays pending.

## 2026-10-15 - Add Explicit Minimal Gene-Set Storage Projection

- Add `CreateGeneSetArrangement` on existing reviewed `op` routes. Require a
  complete persisted set, exact distinct exclusive-singleton tube bindings,
  fresh arrangement ID and explicit physical-placement intent; cap this first
  slice at 24 members. Reuse serial/default-rack helpers without nested apply,
  pooling, cloning, annotation inference or a second layout implementation.
- Persist content-bound set/member/source snapshots and arrangement/rack links
  under versioned projection metadata. Return the standard arrange report;
  preserve source tubes and one outer undo boundary. Author refusal, order,
  save/reopen, undo/redo and shared-shell parity regressions.
- Add tutorial 03.10 with a synthetic executable starter and existing storage
  labels/isometric/OpenSCAD exports. Keep it manual/hybrid; generated menu
  registration, fresh runtime exports and Rust/parity acceptance remain Glen/CI.
  No new GUI mapper, curated MCP tool, freezer template or inventory claim.

## 2026-10-15 - Make The Minimal Expression Tutorial Self-Contained

- Add a documented hand-crafted coding-product starter and a separately labelled
  local-review-only requirements fixture. Tutorial 09.03 now has a literal
  offline neutral/in-house/explicit-provider path without private project IDs.
- Author deterministic MCP parity through the existing model-free
  `agent_execute_plan` shell executor, checking scientific payload and unchanged
  saved bytes/artifact count. Existing CLI/shared-shell cases remain unchanged.
- Keep the chapter manual/hybrid: the project starter is an engine workflow,
  but the report itself is a shared-shell contract, not a workflow operation.
  Inspector/ranking remain deferred. Rust/runtime acceptance remains Glen/CI;
  no provider, model, commercial action or local Rust execution is introduced.

## 2026-10-15 - Review Early Feature And Rack Documentation

- Inventory early cloning/analysis and physical-container features against
  .2-.9 release notes, current routes, deterministic test locations and tutorial
  coverage. Record the demonstrated rack-floor defect separately from unrun
  native/runtime checks; no family is claimed fully accepted or orphaned.
- Correct omitted cell-culture template documentation and distinguish digital
  geometry from qualified fabrication. Retain current no-fillet/no-embossing
  limitations rather than expanding the model. Add concrete native rack/label
  review to the final-release handoff. No local Rust or historical evidence edits.

## 2026-10-15 - Open Rack Wells Above Their Floors

- Early-feature source/render review found bottom-origin OpenSCAD cutters
  leaving solid caps above all three rack/plate templates. Start cuts at the
  declared floor and extend past the top; synchronize the three example SCAD
  sources without changing profile, placement, dimensions or SVG projections.
- Add an all-template synthetic operation regression. Rust execution remains
  with Glen/CI; OpenSCAD render checks are separate from engine/fabrication
  acceptance. No manufacturing, sterility or fit qualification is implied.

## 2026-10-15 - Select The Internal.13 Release Aim

- Record the owner's early-feature/3D review, minimal provider-neutral expression
  draft and explicit collection-to-storage tutorial scope. Inspector remains
  stretch-only and ranking is deferred. Keep latency/import/profile/live-agent
  and historical scientific checks open but non-blocking for this release.
- Require one selected source's three-platform CI, build-only package/container
  smokes, Glen's rollover/tutorial/readiness verdict and owner approval. Prepare
  opt1 as a separate fallback, not an implicit profile switch or acceptance.
- Documentation only; no local Rust, Claude, push, dispatch or publication.

## 2026-10-15 - Harden Sequence-Design Search Limits And Proof Tests

- Treat an edited candidate's match-diagnostic overflow as incomplete search
  in both strategies: skip that candidate/subtree, retain any freshly validated
  best, and withhold optimality/infeasibility proofs. Initial-input overflow,
  other validation failures and apply-time checks remain strict; cancellation
  still clears output. No schema, algorithm ID, resource cap or biology changes.
- Add six synthetic Rust regressions: larger-first lexicographic ties, exact
  equality pruning, the real 4,096-to-4,140 match boundary, retention/cancellation
  of a best before a later overflow, literal 4-6-position L/R spaces through
  46,656 variants, and 256 fixed-seed joint motif/GC/window/protection cases.
  Leave redundant-search/performance tuning separate from this correctness fix.
- Verification: all 12 existing offline Python oracle/harness tests pass.
  Independent Python fixture enumeration confirms 198 feasible/58 infeasible
  seeded cases, the three literal optima and both overflow fixtures' counts.
  This is fixture/policy evidence, not Rust execution: the authored tests,
  `cargo test --locked -p gentle-sequence-design`, `cargo check -q --locked`
  and Rust formatting checks remain unrun under the no-local-Rust restriction.
  Preserve Glen's earlier source-bound verdict; no new acceptance freeze,
  handoff bundle, dependency, fixture artifact, push or dispatch is introduced.

## 2026-10-15 - Verify The dbSNP Worker Repair On Linux

- Verify Glen's copied 34-entry evidence inventory and raw runner/exit records
  for `6b7109db`: all 12 `dbsnp_` tests pass with the child stack override removed,
  including the formerly crashing fetch and explicit worker-stack regressions.
  Debian x86_64/Rust 1.96.1, default-feature unoptimized test profile; runner
  Python checks pass 6/6. The original failing CI evidence remains unchanged.
- Close only this focused Linux defect verification, not Windows, the other
  Rust families, broad/native/release acceptance or the overall six-item goal.
  Update the ledger and release-preparation handoff without a new source freeze,
  bundle, push or dispatch. Original evidence remains external; no local Rust.
- Verification: all 11 local offline runner/frozen-CI checks pass, along with
  raw receipt/name/exit validation, whitespace and release-gate checks. Roadmap
  stays 400 lines; session-close has no failures and two intentional warnings.

## 2026-10-15 - Complete Provider-Neutral Expression Draft Boundaries

- Build on the shared neutral-draft/provider-binding implementation in
  `c670653e` and `1c44ac4a`. Withhold drafts for missing, unusable or ambiguous
  products; retain observed CDS context and explicitly unresolved coding DNA
  for protein-only targets. Map yield into optimization as well as delivery,
  and keep review status, service intent and nonclaims in the neutral metadata.
- Add explicit provider-discovery guidance without choosing a provider. Quote
  suggestions now require the canonical local preflight's eligibility and
  quote support as well as answered questions. No provider contact, submission,
  ordering, new service schema, dependency or GUI surface is introduced.
- Extend synthetic Rust/real-CLI tests for product/refusal/provenance boundaries,
  unavailable quotes and blocked preflights, complete supplied-topic mapping,
  state/history/revision equality and no-write direct/shared-shell preflight.
  Update tutorial 09.03 and the existing architecture/interface contracts.
- Verification: 82 offline specialist/tutorial/checkout checks run, 76 pass
  and six optional binary checks skip. Scoped Rust formatting and whitespace
  pass; session-close has four OK, two intentional worktree/scope warnings and
  no failures. Authored Rust/CLI tests, tutorial generation and locked Cargo
  check remain unrun locally; no runtime, native or provider acceptance follows.

## 2026-10-15 - Assert Public VKORC1 Marker Evidence Before Replay

- Make the public 08.04 audit inspect the saved rs9923231 marker before
  context or allele work: require matching reference/assembly checks, no
  fallback, SNV class, genomic-forward C with a reported T, GRCh38 and
  NC_000016.* at one-based 31096368. Retain every actual alternate and raw
  SPDI qualifier in the receipt, including an unverified snapshot on failure.
- Remove the fixed A,G,T assumption. Multiallelic bare-alternate probes must
  fail with the matching reason and unchanged persisted state; a unique
  alternate is explicitly not applicable, without claiming a refusal or
  creating an extra output. Direct/shared context still matches actual data.
- Add hand-crafted qualifier/placement and conditional-refusal tests plus
  mocked ingress tests through the actual audit driver. All 30 public/native
  helper tests pass offline; neither GENtle nor a network endpoint is invoked.
  No engine, allele policy, GUI, workflow or historical evidence is changed.
- Windows portability correction and terminal de9df8af default-stack failure
  were already retained; do not re-fetch, repeat or relabel those results.
  Owner-dispatch preparation and the remaining physical-host checks follow
  separately. No Rust build/test/check, push, dispatch, model or release run.

## 2026-10-15 - Defer Coordinated Acceptance To Release Preparation

- Apply the owner's development cadence: stop interim SHA freezes, recurring
  bundle transfers and waits for synchronized acceptance on every commit.
  Continue main development and ordinary focused/CI checks; keep tested-source
  identity as report metadata rather than repeated owner coordination.
- Consolidate the open six-item/native/agent/scroll/package gates at actual
  release preparation. Preserve historical evidence and pending failures;
  no acceptance criterion, no-local-Rust rule or push/publication restriction
  is waived. The old consolidated handoff is not an interim development blocker.
- Verification: compiler-policy tests, whitespace and release-gate checks pass;
  roadmap stays 400 lines. Session-close has no failures, with the existing
  intentional worktree/manual-scope warnings. No local Rust or push.

## 2026-10-15 - Record Scoped Sequence-Design Acceptance

- Record Glen's `prototype_pass` at exact `de9df8af`: 59 focused Rust passes,
  20 Python checks including four real-CLI tests/no skips, 18 oracle cases through
  both strategies, 360 bounded process runs and the virtual Linux/X11 native
  route. Overall/release remains `incomplete` after the separately retained
  stack failure; this does not accept `51a1634f`, newer main or `.12` packages.
- Verify 1,576 of the 1,600 original manifest entries across the main delivery
  and four-state supplement, including all saved states/receipts and 36 oracle
  reports. Only shader-cache files are omitted. Keep original bytes external;
  preserve the issued handoff and its fabricated-SHA correction notice.
- Reconcile the plan, acceptance criteria, six-item ledger and one-line roadmap
  entry without broadening native/usefulness/biological or performance claims.
  Keep the unverified minimum removed: a future pinned core-only toolchain pass
  cannot justify a workspace-wide floor. No compiler number, job or blanket
  publication gate for other members is introduced.
- Documentation only; no local Rust, push, workflow dispatch, model call,
  package execution or publication. All 73 scoped offline release/compiler-policy,
  oracle/source, stack-runner and frozen-CI checks pass. TOML, 141 local link
  targets/new anchors, whitespace and release-gate checks pass; roadmap stays
  400 lines. Session-close has four OK/two intentional worktree/manual-scope
  warnings and no failures.

## 2026-10-14 - Expose Explicit Expression Provider Binding In The Shared Shell

- Add optional `--provider PROVIDER` to protein-expression handoff, rejecting
  empty, missing and duplicate selections. Update tutorial 09.03, CLI/protocol,
  glossary and MCP exclusion wording: v2 builds a neutral request first;
  permitted catalog-supported binding alone enables provider suggestions.
- Author a real direct-CLI/shared-shell replay across nine synthetic cases in
  LF/CRLF paths with spaces/apostrophes and isolated HOME/XDG/catalog/temp roots.
  Before/after raw-file and directory snapshots check no writes; a project
  overlay removes expression capability to prove catalog gating. Core tests
  also cover absent requirements, exact DNA/protein identities and state flags.
- Expose the existing shared shell-argument quoting helper for that boundary
  test rather than duplicating escaping. Correct protein handoff text to show
  its amino-acid length, not a zero-bp placeholder; retain the legacy model.
- Verification: 76 offline specialist/checkout/walkthrough tests pass, with six
  explicit binary/platform skips (82 total). Rust formatting and whitespace
  checks pass; authored Rust/CLI
  regressions, locked check and native acceptance remain with Glen/CI under
  the owner's no-local-Rust instruction. Add commands to the consolidated
  handoff; no push, CI dispatch, catalog regeneration or provider call.

## 2026-10-14 - Retain Terminal `de9df8af` CI Failure

- Follow run `38599805415` through completion. Linux and Windows pass default
  checks and four early filters, then both abort in the first stripped-child
  dbSNP fixture. Preserve actual null child-stack receipts, raw API metadata
  and log hashes; later filters/full suites are unrun, not passes. Aggregate
  failure is a cascade. Safety has 275 passes/four real-CLI skips; headless
  compile/dependency checks pass. macOS/native/scroll/model/packages are unrun.
- Record the local nested-worker repair separately from failed-source evidence
  and keep all six gates open. Correct the stale Unix-only dbSNP claim using
  named old-source Windows logs, without broadening mock-BLAST acceptance.
- Add frozen-record/source-scope tests and fast LF/CRLF/missing-policy coverage.
  Preserve all historical evidence and unrelated untracked handoffs. No push,
  local Rust, workflow restart/dispatch, package/model call or publication.
- Verification: 127 offline checks pass after correcting the new negative
  control's assumption that compact API JSON contains line endings. Original
  bytes/hashes stay unchanged. YAML, whitespace and release-gate pass;
  session-close has no failures and roadmap remains 400 lines.

## 2026-10-14 - Give The dbSNP Fetch Worker An Explicit Stack

- Trace the confirmed Linux default-stack abort at `de9df8af` to the dialog's
  unnamed/default-sized worker boundary, while its caller fixture already uses
  a named 16-MiB stack. Use the adjacent GenBank ingress worker's explicit
  16-MiB policy and a stable worker name; failed creation clears the pending
  task and displays the error. No engine/allele rule or global override changes.
- Preserve the existing real dialog regression and add a hand-crafted 4-MiB
  stack/name probe through the production spawning seam. The repaired Linux
  filter should select 12 tests, not the old 11. Rust execution remains external;
  neither source inspection nor the failed old-source run accepts this repair.
- Verification: scoped rustfmt, whitespace and all 52 offline runner/release
  policy tests pass. No local Rust build/check/test, push or new CI dispatch.

## 2026-10-14 - Separate Expression Requirements From Provider Selection

- Emit a v2 protein-expression handoff with the existing canonical neutral
  delivery request. Preserve exact DNA/protein identity, reviewed requirements,
  annotation-only tag evidence and unanswered question IDs without loading a
  GeneArt template. Defaulted fields keep legacy v1 reports readable.
- Add a catalog-validated projection and typed withholding reasons for missing
  product identity, outsourcing permission, provider approval or capability.
  Provider preflight/quote suggestions require explicit permitted selection;
  quote suggestions additionally require resolved questions and CDS context.
- Author core semantic, legacy, state-invariance and catalog regressions.
  Local Rust execution remains delegated to Glen/CI; no build, provider call,
  project mutation, submission or output file is performed by the draft route.
  The CLI provider flag and tutorial follow in a separate commit.

## 2026-10-14 - Preserve Glen's Frozen Review And X11 Diagnostics

- Verify the 94-file small handoff and 21-file supplement manifests; preserve
  a 40-file review subset plus the complete 22-file supplement unchanged.
  Both full-tree manifest versions verify; only the final cleanup entry differs.
  Omitted screenshots, binaries and the archive are not independently verified.
- Record 28 scoped Linux Rust passes and locked check at `df5c8244`, without
  accepting the newer source/lockfile or treating shell-only stack removal as
  a default-stack child receipt. Keep original summary/claims byte-for-byte.
- Preserve producer-reported FLNA virtual-X11 success, Microarray/Gel blocks
  and TSS report-adoption failure separately. DRI3 warnings are not a proven
  cause. Add existing bounded runtime-status diagnostics to the next approved
  native attempt, not an extra rerun or speculative application/backend fix.
- Add six offline record checks and a fast LF/CRLF/missing-policy regression,
  including mixed-newline Openbox logs and empty streams. No local Rust,
  push, dispatch, large download, model/package run or scientific approval.
- Verification: all 121 offline record/checkout/runner/release-policy tests
  pass; YAML, scoped whitespace and release-gate checks pass. Session-close
  has four OK/two intentional warnings, no failures; roadmap stays 400 lines.

## 2026-10-14 - Route Relative Help Chapter Links In-App

- Repair the inert 03.09 Gibson hyperlinks: consume only relative Markdown
  URL commands emitted by the Help viewer and resolve them from the displayed
  document. Reuse catalog entries/manual tabs and load only the chosen page;
  leave web links, clipboard output and other windows' URL commands untouched.
- Show missing-target errors in Help. Fragment links open their target page
  with an explicit automatic-section-scrolling limitation, not a false jump.
- Add five deterministic Rust regressions, including actual pointer clicks on
  inline/reference links, LF/CRLF temporary pages in quoted paths, return/reuse,
  unchanged project state, manual/dynamic targets and output-command isolation.
  Tutorial prose/assets, scientific output and the owner lockfile are unchanged.
- Rust and native execution remain external under the owner's instruction.
  Add the focused filter and native 03.09 clicks to the existing consolidated
  handoff; no new audit request, push or dispatch is made.
- Verification: fast tutorial checkout/walkthrough/acceptance/source suites
  pass 99 tests with three explicit platform/binary skips (102 total).
  Formatting and whitespace checks pass; neither the new Rust regressions nor
  a native click replay has run locally.

## 2026-10-14 - Retain Completed `df5c8244` Normal CI Evidence

- Verify successful completion of run `38541824374` at its exact source and
  record the terminal macOS/Windows, headless and safety scopes with original
  job-log hashes. Count only each full-workspace invocation: macOS 4,696 and
  Windows 4,635 passed, zero failed, 17 ignored; focused repeats are not added.
- Update the six-item checklist without transferring these verdicts to the
  six newer local commits or owner-updated lockfile. GUI, scroll and audit-CLI
  jobs skip; packages/models are absent. The shell-only unset is not default-stack
  evidence, and zero selected optional snapshot tests are not visual acceptance.
- Preserve prior reports/receipts and fixture bytes. No local Rust execution,
  source/profile change, push, dispatch, binary/installer download or publication.
- Verification: reconstruct both full-workspace totals from the retained raw
  logs; all 108 offline release-policy/frozen-evidence/checkout tests pass.
  Whitespace and release-gate pass; session-close has four OK, two intentional
  worktree/manual-scope warnings and no failures. Roadmap remains 400 lines.

## 2026-10-14 - Bound Promoter Actions To The Visible Viewport

- Repair the right-clipped analysis/export rows observed in the unchanged
  `024ed6c0` native audit capture: their wrapping width now follows the visible
  viewport instead of the parameter grid's expanded content width. Keep the
  grid, action labels/enablement/handlers and separate pair row unchanged.
- Add two deterministic egui tests: reproduce the old overflow at minimum and
  default widths, then check all 23 real-window action labels using vertical
  input only and an unchanged project/journal. Include their filter in the
  existing opt-in GUI audit and Glen's final-tip request; no new dispatch.
- Rust/native execution remains external. This layout-only repair does not
  close native readability, agent, package or scientific gates. Original
  evidence, `paper`, `output/` and the frozen owner lockfile remain untouched.
- Verification: 80 offline release-policy/GUI-harness tests, scoped Rust
  formatting, CI YAML parsing, whitespace and release-gate checks pass.
  Roadmap remains 400 lines. Neither new Rust regression has run locally.

## 2026-10-14 - Freeze The Owner-Completed Dependency Update

- Commit the owner's completed `Cargo.lock` update unchanged, including GENtle's
  direct quick-xml 0.42 selection supported by `e3abfd3c`. Local package versions,
  the dependency-free sequence-design core and packaging profiles are unchanged.
- New raw lockfile SHA-256:
  `0b9729e60698e14d464b48230e606377a4e2e48054c2450be6f85760e999a6b9`.
  Glen will verify the final committed tip after remaining development, not an
  earlier coordination SHA; older CI does not accept these dependency changes.
- Static TOML checks validate all 848 package identities, unambiguous dependency
  references and registry checksum formats. This is not Cargo resolution,
  downloaded-crate checksum verification or Rust execution. All 46 offline
  release/compiler-policy tests, whitespace and release-gate pass; session-close
  has no failures, only intentional-worktree/manual-scope warnings. Roadmap stays
  400 lines. No local Rust or push.

## 2026-10-14 - Retain Non-Publishing Internal.12 Container Evidence

- Independently retrieve the 1,154-byte receipt ZIP from validate-only run
  `38322028567`; its GitHub digest and the original 2,425-byte JSON verify.
  Preserve source/workflow `5e6201a6`, locked opt1 recipe, three CI-observed
  binary identities and network-disabled smokes separately from publication.
- Update the six-gate checklist without closing independent native/extracted
  packages, current-source, live-agent, performance or scientific acceptance.
  No image/installer download, build, dispatch, model call or push; existing
  evidence, owner lockfile changes, `paper` and `output/` remain untouched.
- Add frozen-record and scoped LF/CRLF/missing-policy checks to the existing
  fast CI suites. All 148 offline checks, both focused checks, raw comparison
  with the origin, whitespace and release-gate pass. Session-close has no
  failures, only intentional-worktree/manual-scope warnings; roadmap stays 400 lines.

## 2026-10-14 - Neutralize Cargo's Stack Configuration At Test Execution

- Correct the focused native CI step: a shell `unset RUST_MIN_STACK` alone lets
  Cargo restore the 16-MiB configured value and cannot prove default-stack behavior.
  Use a narrowly scoped Cargo runner that removes only that variable immediately
  before test execution, retains runtime library paths and reports the environment.
- Keep original filters, fixture assertions, failure exits and the ordinary
  full-suite stack setting. Add synthetic subprocess/path/exit tests and update
  Glen's focused rerun instructions; no model/package/native acceptance is claimed.
- Verification: 52 offline runner/release-policy tests and five frozen-evidence
  tests pass, including a real Python child; YAML, whitespace and release-gate
  checks pass. Session-close has no failures, only intentional-worktree/manual-scope
  warnings; roadmap stays 400 lines. No Cargo/Rust build/check/test or push. Owner
  dependency edits and historical evidence remain untouched; external runs are pending.

## 2026-10-14 - Preserve SVG Prefix Checks Across Quick-XML Updates

- Normalize the text event's dereferenced byte/string backing explicitly before
  checking ASCII whitespace. This repairs the owner-observed 0.41-to-0.42
  compilation boundary without broadening SVG root/unit/budget admission.
- Extend the existing hand-crafted parser cases with an ASCII prefix and a
  refused non-breaking-space prefix. No new fixture file or dependency pin.
- Preserve the owner's uncommitted dependency updates. Rust verification is
  external; no local build/check/test or push.
- Verification: inspect the cached 0.41/0.42 text backing APIs; Rust 2024
  formatting and whitespace pass. The two parser tests still need Rust execution.

## 2026-10-14 - Centralize Workspace Compiler Compatibility

- Remove the private sequence-design crate's unverified Rust 1.85 floor and
  inherit the root-owned edition, leaving its `0.1.0` version, dependency-free
  core and biological behavior unchanged. No replacement Rust floor is chosen.
- Document root ownership of workspace-wide compiler/shared dependency policy;
  retain upstream requirements and historical MSRV evidence. Add offline guards
  against member-specific Rust floors and accidental core dependency/version drift.
- Owner-managed `Cargo.lock` updates are untouched. Rust/Cargo dependency
  resolution and build verification remain with the owner/Glen; no local Rust,
  dependency update or push.
- Verification: 46 offline release/compiler-policy tests, TOML parsing,
  whitespace and release-gate checks pass; roadmap remains 400 lines.

## 2026-10-14 - Verify Glen's Small Handoff And Completed Audit Receipts

- Verify all 262 manifest entries and exact 263-file small-handoff membership,
  plus copied complete-tree bindings and both exclusion-aware timing tables.
  Retain only 14 small reports/receipts with raw hashes and LF/CRLF coverage;
  no large archives, omitted binaries or raw traces are downloaded or relabelled.
- Record successful exact-`024ed6c0` Linux/Windows and three authorized audits:
  source-bound synthetic native C/T/oracle parity, 24 scroll CPU cases and a
  macOS headless CLI build, explicitly not a genuine live-agent run.
- Keep original native receipts separate from log-derived scroll/CLI JSON,
  reported omitted binary hashes and Glen's independently blocked physical-host
  GUI replay. Preserve historical evidence and keep physical/native readability,
  model, scientific, package and later-source acceptance open.
- Separate A's historical two-SHA lazy-discovery result from B's same-SHA
  dev/opt1 result. Neither accepts `.13` opt2 or justifies speculative caches.
  The test-only default-stack repair and new merged tutorial need fresh external
  Rust/source acceptance. No push, local Rust or new workflow dispatch.
- Verification: 133 offline checks run, 130 pass and three real-binary replays
  skip. All retained copies match their origins; hash membership, recomputed
  statistics and LF/CRLF/missing-policy checks pass. Rust 2024 formatting, YAML,
  whitespace and release-gate pass; roadmap stays 400 lines. Session-close has
  no failures, only intentional worktree/manual-fidelity warnings.
## 2026-10-14 - Wire The Merged Tutorial Boundary Checks Into CI

- Run Glen's new synthetic-biology reality-boundary tests in the offline
  safety job; add a wiring regression so they do not become manual-only checks.
- Remove the one trailing blank line flagged by whitespace checking in the
  merged backlog. No teaching content, catalog or historical visual changes.
- Verification: four scoped Python tests and whitespace pass. No Rust or push.

## 2026-10-14 - Isolate Heavy Allele And Reporter Test Fixtures

- Address Glen's exact-`024ed6c0` default-stack failures with a test-only
  16-MiB worker for the four affected fixture families. Keep original test
  names, fixture bodies, assertions and panic failures; no production change.
- Add small-caller-stack and panic-propagation regressions. Native CI unsets
  `RUST_MIN_STACK` for the original four filters and these helper tests before
  the long suite, with a scoped Python wiring guard.
- Glen's 11/2/7/2 larger-stack passes remain diagnostic evidence. Local Rust
  execution is prohibited; acceptance requires the original commands at this
  new source. No push or new workflow dispatch.
- Verification: 44 offline release/workflow policy tests, Rust 2024 formatting,
  YAML parsing, whitespace and release-gate checks pass. These execute no Rust
  regressions; roadmap remains 400 lines.

## 2026-10-14 - Retain Exact-Source CI And Start The Authorized Audits

- Verify whole normal CI at `024ed6c0`: successful macOS/Windows workspace,
  native LF/CRLF parity, early matrix/multi-reference and headless/helper checks.
  Preserve source-bound counts and API-original logs in a small checksum-verified
  archive; no named-test, real-reference, package or speedup verdict is inferred.
- Recheck the published ref and absence of duplicate dispatches after that
  prerequisite passes. Start only the owner-authorized 08.04 synthetic GUI,
  scroll CPU and macOS audit-CLI checks in run `38476197008`, with existing
  Linux/Windows/shared baselines. Verify its actual source is the authorized SHA.
- Keep a six-item pending ledger with exact live job handles. Public VKORC1
  preparation, model calls, packages, pushes and publication stay excluded;
  later unpushed `.13`/`package-opt2` is not accepted by this `.12`-source run.
  No local Rust or historical-evidence changes.
- Verification: whole-run/source/job metadata and scoped log counts inspected;
  gzip/member inventory and isolated manifest checks pass. Whitespace and
  release-gate pass; roadmap remains 400 lines. Session-close has no failures,
  only intentional worktree/manual-fidelity warnings. Audits are still live.

## 2026-10-14 - Prepare The Next Bounded Package Optimization

- After merging `gentle_rs_1_bbe0` and its `.13` rollover, implement the
  owner's requested optimization increase as `package-opt2`. Only opt-level
  changes from 1 to 2; retain `package-opt1` unchanged for same-source comparison.
- Align native/container commands, staging paths, archive names, strict recipe
  guards and receipts. Preserve LTO off, 256 codegen units, one build job,
  assertions, overflow checks, unwinding, no stripping and unoptimized helpers.
  Local dev, benchmark profiles, dependencies and biological behavior are unchanged.
- Add repository-recipe, old-recipe rejection and executable shell-guard tests;
  retain compiler-status/bundler boundary checks for all three dev/opt profiles.
  Exact-source builds, extracted-package smokes and measured performance remain
  external gates. The `.12` success and older CI do not accept the new recipe.
- No local Rust, push, package/audit dispatch, tag or publication. Keep the
  earlier authorized `024ed6c0` audit source and historical evidence separate.
- Verification: 99 offline packaging-policy tests and 55 LF/CRLF checkout
  tests pass. Five synthetic monitor tests pass outside the sandbox after its
  `ps` subprocess was denied inside it; no monitor repair is included. YAML,
  whitespace and release-gate checks pass; roadmap stays 400 lines. Session-close
  has no failures, only intentional worktree/manual-fidelity warnings.

## 2026-10-13 - Retain Completed Matrix-Repair CI And Audit Retarget

- Verify successful normal CI at exact `8b6f8186`: locked full-workspace and
  native LF/CRLF parity on Windows/macOS, ten early matrix tests each, plus
  scoped headless/safety results. Retain decoded logs and source-bound counts;
  quiet aggregates do not establish named-test or real-reference acceptance.
- Pre-dispatch ref validation detects owner-pushed `024ed6c0`; no optional run
  starts at a different source. Record explicit owner retargeting to that SHA
  only after its whole normal CI succeeds, retaining older verdicts separately.
- Keep all six pending acceptance boundaries explicit. No package build,
  model call, publication, push or local Rust execution; experimental
  sequence-design audit preparation remains outside the `.12` gate.
- Preserve a small manifest-bound log archive and a separate lossless Windows
  API-original log. Explicitly distinguish the CRLF-to-LF text copy from raw
  retained response bytes; original hashes, archive integrity and isolated
  membership checks pass. Release-gate/whitespace pass, roadmap stays 400
  lines and session-close has only intentional worktree/fidelity warnings.

## `v0.1.0-internal.13` - Development Rollover, 2026-10-13

- Advance the workspace and its seven inherited lockfile package versions
  after the owner-confirmed `.12` release. Keep the independently versioned
  `gentle-sequence-design` at `0.1.0`, dependencies and package profiles unchanged.
- Synchronize README, roadmap, next release draft/index and current release
  examples. The `.13` aim remains undecided; post-tag matrix inspection and
  import diagnostics are not retroactively part of `.12`.
- Preserve historical tutorial results and provenance. Local Rust execution
  remains prohibited: metadata/version guard/Cargo check and fresh tutorial
  replay are not run. The [Glen handoff](internal_13_rollover_glen_handoff.md)
  specifies exact-source validation without relabeling historical baselines.
- Carry the six unfinished acceptance groups into `.13`, leaving its aim
  undecided and offering three evidence-backed choices in the handoff. Record
  the completed `8b6f8186` normal-CI pass without extending it to later source;
  preserve the live-run observation as history. Prepare the Ubuntu host pin
  separately, with owner merge/push/dispatch decisions still open.

## 2026-10-13 - Record The Published Internal.12 Artifact Cycle

- Verify the owner-published `5e6201a6` prerelease, three `package-opt1`
  packages, four JSON receipts and successful release-event GHCR publication.
  Record the installer's pre-compilation Rust-setup failure, successful Ubuntu
  rerun, native package smokes and final validation/publication jobs separately.
- Correct current release projections and add a dated audit correction without
  rewriting historical evidence. Glen's `f35a58e6` review has matching Rust and
  workflow source but different bundled docs; it is not exact-package approval.
- Preserve independent native, live-agent, scientific and performance gates.
  Only read-only GitHub/Git inspection and non-Rust checks are used locally;
  no downloaded installers, tag changes, workflow dispatch or publication.

## 2026-10-14 - Add Synthetic Biology Learning Route And Tutorial Backlog

- Add an honest design-build-track-verify learning route across the existing
  synthetic sequence-design, Gibson, arrangement/rack and Sanger-confirmation
  tutorials. Keep the fixtures explicitly separate and distinguish predicted
  products, physical handling and biological function.
- Reuse provenance-labelled public/synthetic visual material: two deterministic
  SVG exports and two historical native Gibson screenshots. Record the
  current native screenshot queue instead of presenting old images as current
  candidate acceptance.
- Add a prioritized coverage backlog for assembly-method selection, RNA
  structure, microRNA target scanning, guide design and method-neutral sample
  tracking. Each future topic remains a separate reviewable commit.
- Integrate Glen's `b6e54e0a` on local main, resolving only the changelog
  overlap and preserving the `.13` rollover and test-stack repair. Verification:
  82 offline tutorial/checkout tests run, 79 pass and three real-binary replays
  skip; structural visual checks cover 66 catalog entries. No local Rust,
  current native capture, scientific approval or push is implied.

## 2026-10-13 - Record Integrated Sequence-Design Windows CI

- Cross-check completed Windows job `115490639067` at `024ed6c0`, including
  the exact CLI source stamp and successful locked workspace tests. Add the
  evidence to the existing sequence-design acceptance record, not a new handoff.
- Keep the safety job's 16 passes and four skipped real-CLI checks separate.
  Independent repair/GC, native, usefulness and runtime acceptance remain open;
  macOS was still running at inspection. No local Rust, dispatch or push.

## 2026-10-13 - Remove Obsolete Primer Specificity File Reader

- Remove the unused private `primer_specificity_blast_from_handoff` wrapper.
  Preserve the active retained-output parser and same-byte parse/hash binding;
  no import, reference-selection or readiness behavior changes.
- Rust build/test verification remains with Glen/CI; no push.

## 2026-10-13 - Record Repaired-Source Audit Authorization

- Record owner-pushed `8b6f8186` and explicit audit-only retargeting after its
  whole normal CI passes. Follow the actual live run, keeping packages,
  public-genome preparation, model calls, pushes and publication excluded.
- Retain the old completed Windows log/hash and root counts: 4,086 passes,
  eight failures, 14 ignored. The same invalid matrix fixture is the primary
  failure on both native platforms; do not invent a Windows-specific cause.
- Keep a source-bound six-item pending checklist, exact-ref dispatch checks
  and the separate unpushed FLNA evidence commit. No dispatch, local Rust or
  new-source gate completion follows from this coordination record.
- Verification: source/run/job identities and completed Windows log inspected;
  whitespace and release-gate pass, roadmap stays 400 lines. Session-close has
  no failures and only unrelated-worktree/manual-fidelity warnings.

## 2026-10-13 - Retain FLNA Transcript-Version Addendum

- Verify Glen's 773-byte addendum against the owner-supplied SHA-256 and
  compare the v2 decision byte-for-byte with the retained original. Preserve
  the addendum and new small manifest separately, without replacing old
  records or downloading images; add scoped LF rules and LF/CRLF hash coverage.
- Close only the stale version-label request: loaded annotation `.10` and
  UniProt `.9` remain distinct. Human exon selection stays closed, while
  native readability, historical release and scientific/experimental gates
  remain open. Keep the draft inactive and the historical request unchanged.
- Verification: 55 checkout tests and 13 scoped lesson checks pass, including
  LF/CRLF and missing-rule controls. Original decision/manifest and historical
  handoff body remain unchanged; whitespace and release-gate pass, roadmap
  stays 400 lines. Session-close has no failures, with intentional worktree
  and manual-fidelity warnings. No local Rust, push, audit dispatch, model
  call, package build or publication follows from this evidence commit.

## 2026-10-13 - Repair Panel Matrix Fixture Identity

- Diagnose Linux job `115356926933` at exact `6c87f8d1`: 4,147 root tests
  pass, eight matrix tests fail and 14 are ignored. All eight share a fixture
  that stores a raw panel ID while the established getter normalizes requests.
  This is not a download/environment failure or a reason to retry old code.
- Construct the synthetic stored report through the production normalizer;
  preserve the original spaces/apostrophe in shared-shell, raw-operation and
  MCP requests. Add raw/canonical lookup and unchanged-state assertions rather
  than simplifying identifiers or weakening production grammar/validation.
- Add the focused matrix filter to the existing Windows/macOS/Linux CI jobs
  before expensive adapter/full-suite steps; no new platform or build profile.
  No production behavior, reference/terminal rules or scientific data changes.
- The owner authorizes audit-only CI at `6c87f8d1` after normal CI passes;
  this failure leaves that prerequisite unmet. No audit/package dispatch,
  push, tag/publication or local Rust execution. The repair needs a new-SHA
  external focused/full-suite pass and explicit audit retargeting.
- Verification: 61 offline tutorial/checkout checks pass; scoped rustfmt,
  workflow structure and whitespace pass. Release-gate reports four passes,
  roadmap stays 400 lines and session-close has no failures, with intentional
  worktree/manual-fidelity warnings. No local Rust verification is claimed.

## 2026-10-13 - Retain Human FLNA Teaching-Exon Selection

- Preserve Glen's original 992-byte decision and small browser manifest with
  independently verified hashes, scoped LF rules and LF/CRLF missing-rule
  coverage. The human choice of local `19370-19393` (24 bp) is closed at
  `f35a58e6`; original audit files and assets remain untouched.
- Compare the unchanged retained CDS geometry and record its 24-bp difference.
  Distinguish loaded annotation `ENST00000360319.10` from UniProt/decision `.9`;
  request a separate label addendum without rewriting evidence or reopening
  selection. No version-equivalence, measured splice or functional claim.
- Update only active handoff, ledger, roadmap and inactive FLNA draft status.
  Native normal-size, historical release and scientific/experimental acceptance
  remain open. No tutorial activation, local Rust, push, dispatch or publication.
- Verification: all 68 offline teaching/checkout tests pass, including both
  checkout modes and missing-rule controls; retained hashes and the historical
  request body match. Release-gate has four passes, whitespace is clean and
  roadmap remains 400 lines. Session-close has no failures; unrelated-worktree
  and manual-fidelity warnings are explicit.

## 2026-10-13 - Narrow Glen's Active Tutorial Handoff

- Reconcile the active handoff with Glen's executed `f35a58e6` evidence; mark
  the old `5e6201a6` full command list historical instead of redispatching it.
  Preserve the original command text, byte-bound reports/manifests and all
  source/platform/profile attribution.
- Consolidate only native 08.16 lanes, microarray/gel navigation/captures/reopen,
  normal native FLNA plus human exon/provenance decisions, and native 04.09
  presentation with full real import deferred until an evidenced repair.
  No repeated 08.18 CLI/cohort-GUI task or reopening of tutorial-CI/link repairs.
- Keep `52908b2f`'s targeted matrix/trace diagnostics distinct from completed
  tutorial execution and from a performance fix. No native/scientific/package
  closure, screenshot-policy change, Rust execution, push or dispatch.
- Verify the original request body is unchanged, the scoped LF/CRLF original-
  evidence regression passes, release-gate has four passes and whitespace is
  clean. Roadmap stays 400 lines; session-close has no failures and only the
  existing unrelated-worktree/manual-fidelity warnings.

## 2026-10-13 - Instrument Post-BLAST Import Phases Without Changing Results

- Add opt-in `GENTLE_PRIMER_IMPORT_TRACE=1`: bounded, operation-local stderr
  JSON spans for admission, reference/database validation, annotation hash/read/
  decode, output parsing, hit evaluation, joins and persistence. Keep clocks
  and private identifiers out of reports, state and content bindings; do not
  cache resources, remove validation, change policy or claim a speedup.
- Author recorder error/count/cap/nested/unwind tests, a cross-platform
  missing-input refusal regression and exact-summary/unchanged-state trace
  assertions on the existing synthetic external-import replay. Rust execution
  remains with Glen; no local compilation or runtime acceptance claim.
- Commit the [privilege-free Glen procedure](glen_post_blast_import_phase_trace.md)
  for one same-source baseline/trace pair per real case, preserving both older
  evidence bundles and the 300-second total budget. Incomplete spans, overlapping
  wall time and trace overhead remain explicit; CPU attribution is not claimed.
- Verification: 61 offline tutorial/checkout tests pass; final scoped teaching
  recheck passes 6/6, rustfmt and whitespace pass, release-gate reports 4 OK
  and session-close has no failures. Its worktree/manual-fidelity warnings are
  explicit; roadmap remains 400 lines. No local Rust, push or dispatch.

## 2026-10-13 - Correct Matrix Test State-Path Argument

- Fix the merged MCP matrix regression's `PathBuf` argument for the existing
  `EngineState::save_to_path(&str)` contract, using the same checked UTF-8 path
  as its MCP reader. Keep the apostrophe/space path and unchanged-byte assertion.
- Source/signature, scoped rustfmt and whitespace checks only; no local Rust
  builds/tests, push or runtime acceptance claim. Merge `gentle_rs_3` at
  `9e717bb4`; the newly merged inspection/tutorial checks still need execution.

## 2026-10-13 - Make Sequence-Design Repair And GC Audits Reproducible

- Add a current exact-candidate acceptance procedure without rewriting Glen's
  historical `needs_fix` record or claiming the pending audit is closed. Retain
  the conflict-search completeness/pruning cross-read as Codex static evidence,
  not Claude, runtime or independent acceptance. Keep the work outside `.12`.
- Extend tutorial 06.07's actual-CLI companion with 18 independent literal
  4/36-word cases under both strategies and honestly rehashed output/fact/policy
  attacks, including the original valid non-minimal MEF example. Add opt-in
  source-stamped raw evidence retention and isolated profiles; no builds are
  launched by the companion. Tests preserve the output/search claim distinction.
- Add fast oracle/source checks to the existing lightweight CI gate. No solver,
  approval/readiness semantics, dependencies, private reports or fixture assets
  change. Rust execution, native, usefulness and exact-SHA acceptance remain
  with Glen/CI; skipped CLI tests are explicitly not passes.
- Verification: 71 offline oracle/harness/tutorial/checkout checks pass,
  including LF/CRLF coverage; four real-CLI tests remain explicit skips.
  Oracle/harness checks also pass with Python optimizations enabled. Whitespace
  and release-link checks pass; no local Rust or independent acceptance run.
- Refuse retained acceptance rather than silently skipping when the binary
  path is omitted. Keep primary matrix failures free of index-error cascades
  and exclude the receipt itself from its artifact map so repeated retention
  cannot bind an obsolete self-hash. These are audit-harness repairs only.
- Read the completed Windows `8b6f8186` CI log to confirm its exact checkout,
  binary source stamp, compiler, full-workspace success and LF/CRLF parity.
  Keep this existing CI evidence separate from the unexecuted new audit and
  Glen's pending native/usefulness/performance verdict; no named counts are
  inferred from quiet aggregate logs and no later candidate inherits the pass.

## 2026-10-13 - Retain Bounded Import Profiling Results

- Verify the owner-supplied 29,227-byte archive, all 75 manifest hashes and
  exact membership. Preserve Glen's report/manifest byte-for-byte and a
  [source-bound inspection receipt](audits/glen_followups_20261008/post_blast_profile_f35a58e6/README.md),
  with scoped LF rules and the existing LF/CRLF missing-policy regression.
- Record both exact-`f35a58e6` 60-second, 99%-CPU timeouts, unchanged inputs
  and reference inspection records, absent states and process cleanup. The
  two CPU samples are blocked by missing perf/existing policy, not passes.
- Independently recount the ten-second trace: 22 BLAST-index-prefix opens,
  four annotation opens, two TSVs and zero prepared FASTA/FAI opens. Correct
  the active FAI hypothesis without rewriting historical evidence or claiming
  a dominant phase; kernel-independent phase timings are the next boundary.
  No runtime repair, local Rust, push, CI dispatch or publication.
- Merge `gentle_rs_2_main` at `dee6033d` into main as `a76b8418`; restore the
  pending audit records without conflicts or unrelated-worktree changes.
  All 60 offline tutorial/checkout tests pass above the merge. Newly merged
  runtime code still needs exact-SHA Rust/native acceptance through Glen.

## 2026-10-13 - Preserve Conditional Fan-Out Rationale And Teach Slice A

- Retain Slice B's motivation, entry conditions, existing composition seams,
  atomic diagnostic-versus-panel boundary, proposed cumulative byte budget and
  unresolved work limits in the primer specialist plan. Link it from the
  roadmap without authorizing implementation or changing the release gate.
  Import profiling and separate approval remain prerequisites; readiness
  attachment remains a later policy decision, not a consequence of batching.
- Expand tutorial 04.09 with exact saved-panel discovery and a before/after-QA
  inspection exercise. Bind its printed Slice A command to the existing
  shared-parser/engine/raw-operation/reload regression instead of constructing
  an independent tutorial command. No new runtime or biological behavior.
- All 61 offline teaching/source and LF/CRLF checkout checks, formatting and whitespace pass.
  Rust execution stays with Glen/CI; no claim of native, real-reference or
  scientific acceptance, private report regeneration or new fixture data.

## 2026-10-13 - Prepare Bounded Post-BLAST Profiling Handoff

- Commit [Glen's import-only diagnostic procedure](glen_post_blast_import_profiling_f35a58e6.md)
  for frozen `f35a58e6`: verify original source/binary/reference/input bindings,
  restore only absent disposable absolute paths, and retain evidence unchanged.
- Limit two real-reference cases to four 60-second baseline/CPU attempts and
  one optional 10-second file-open trace, with five-second grace and a total
  five-minute import budget. Existing profiler permissions only; refusals,
  timeout/process/state outcomes and unresolved stacks stay explicit.
- Require hashes, complete commands, timing/RSS, CPU stacks/path counts and
  retained logs before a runtime repair. No local Rust, profiling execution,
  push, CI dispatch, package/tag/release or scientific approval.
- Verify shell-template syntax, local links and whitespace; release-gate has
  four passes and session-close has no failures. Roadmap remains 400 lines;
  unrelated worktree/manual-fidelity warnings stay explicit.

## 2026-10-13 - Inspect Retained Panel Specificity Without Changing Readiness

- Implement the owner-approved, Claude-reconciled Slice A only: a transient typed
  panel-specificity matrix and shared engine/shell/CLI/MCP/introspection route.
  Keep each receipt's design/reference/policy scope, active/superseded history,
  report snapshots, binding diagnostics and unassessed current-design assays.
  No timestamp winner, aggregate panel pass or inferred reference requirements.
- Verify retained identities, report hashes, assay/pair/tail interpretation,
  reference/policy/completeness and verdict consistency without resource probes.
  Historical designs remain history; matching standalone oligos are unlinked
  citations, not panel evidence. Do not record selections or change readiness.
- Author inline synthetic engine/shell/MCP, tamper/history, legacy/unlinked and
  save/reload tests. Update tutorial 04.09, scoped review/catalog metadata and
  interface/decision docs; initialize the additive result field in existing
  result literals only. No new scheduler, fan-out, fixture resources or GUI.
- Offline tutorial/source and LF/CRLF checkout checks pass 60/60; scoped rustfmt
  and whitespace pass. Rust builds/tests/checks, official catalog/parity freshness,
  native and real-reference acceptance remain with Glen/CI at the final SHA.
  No private reports, dependencies, historical audits, push or release gate change.

## 2026-10-13 - Retain Glen's Final-Candidate Review

- Independently verify the owner-supplied `f35a58e6` archive SHA/size, all 213
  file hashes and exact membership; retain the original report/manifest and a
  [bounded acceptance receipt](audits/glen_followups_20261008/candidate_f35a58e6/README.md).
  Pin these two exact-byte documents to LF and add LF/CRLF checkout coverage
  with a missing-policy negative control; no global newline-policy change.
  Update the six-item checklist without erasing older evidence or accepting a
  later documentation SHA. No archived binary is executed locally.
- Record passed DuckDB/LocalProject/learner/parity paths and 24 deterministic
  scroll observations. Independently confirm exact main CI completion,
  including macOS; skipped full Linux/GUI/model/package gates remain open.
  FLNA release/human/native gaps and ordinary native readability stay explicit.
- Record the real-reference post-BLAST import performance blocker. Repeated
  per-hit FASTA-index loading is a source-level diagnostic candidate, not a
  profiled cause or speedup claim. Request bounded import profiling and keep
  biological policy, raw evidence, limits and stale checks unchanged. No Rust
  build, runtime repair, push, workflow dispatch or publication.
- Local verification: all 55 offline checkout tests pass, including the new
  original-byte regression; whitespace and four release-link checks pass.
  Roadmap remains 400 lines; session-close has no failures and only unrelated
  worktree/manual-fidelity warnings.

## 2026-10-13 - Retain Completed Build-Only Container Evidence

- Follow the existing [container run 38322028567](https://github.com/smoe/gentle_rs/actions/runs/38322028567)
  to successful completion at exact `5e6201a6`, without starting or restarting
  it. Independently verify the 401/1,154-byte evidence ZIPs, source/lock/profile
  bindings and complete decoded build log. Record three CI binary hashes and
  the network-disabled entrypoint/RNAPKIN smoke in the six-item audit ledger.
- `validate_only`, `publish=false` / `pushed=false` and the skipped GHCR job
  preserve non-publication. This is only the older source's headless container
  pass, not the merged `2fffd4c0`, native-package, GUI/model/scroll or scientific
  acceptance. Preserve frozen requests and historical artifacts; no image or
  binaries downloaded, local Rust, push, dispatch or new runtime changes.
- Recheck nine recorded digests and run 41 offline release-candidate tests;
  all pass. Whitespace, release-link gate and session-close have no failures;
  unrelated dirt and the manual scope reminder remain explicit warnings.

## 2026-10-13 - Merge Visuals And Provenance Before Glen Acceptance

- Merge `d0526425` and `ac6ce53a` into main with its consolidated handoff and
  source-bound CI record. Both `gentle_rs_2_main` and `gentle_rs_3` are already
  ancestors; preserve both changelog histories and reconcile only the active
  roadmap line. No unrelated branch, data or historical output is imported.
- Include the nineteen placement decisions and H3K4me3 provenance clarification
  in the consolidated candidate request. Glen must use the full merged SHA from
  the owner's forwarded message after push; older `5e6201a6` CI/container work
  does not accept the integrated candidate. No local Rust, push or publication.
- Merged-tree checks: 69 Python tests pass (checkout/visual contracts, gap lessons
  and real-DuckDB fixture I/O); 15 handoff links/anchors and the release-link gate
  pass. Catalog/manifest freshness uses the existing `150a3390` helper with
  unchanged generator sources, not a current-SHA runtime acceptance binary.

## 2026-10-13 - Verify Source-Bound Main CI Execution Scope

- Independently inspect [run 38295036951](https://github.com/smoe/gentle_rs/actions/runs/38295036951)
  at exact `5e6201a6` and retain complete decoded job logs with explicit JSON
  and decoded-text hashes in the [audit ledger](glen_audit_followups_20261008.md#source-bound-ci-update-2026-10-13).
  macOS/Windows focused primer suites pass 9/8 tests respectively; Windows
  excludes the Unix-only mock fixture. Root suites pass 4,140/4,079, with 14
  ignored on each platform. Linux headless is compile-only evidence.
- Record empty artifact inventory, skipped Linux/full-native-agent-scroll jobs
  and zero-test snapshot steps rather than accepting their green labels as
  visual/package proof. Both frozen audit targets and the local coordination
  SHA still have no Actions runs. Keep all remaining acceptance gates open;
  source-bound tutorial-CI/link repair stays closed. No local Rust, push,
  workflow dispatch or scientific approval.

## 2026-10-13 - Consolidate Final-Candidate Glen Checks

- Integrate the relayed `gentle_rs_2_main` follow-ups into
  [one candidate execution request](glen_final_candidate_execution_handoff.md):
  08.16/08.18, microarrays/gels, remaining FLNA evidence and 04.09 specificity.
  Reuse tracked procedures and verified test names rather than another inbox
  checklist or a new implementation scope.
- Require the owner's full final pushed SHA, matching binaries and per-item
  evidence. Keep the six-gate ledger and frozen `e981469e`/`dfadf2a5` audits
  separately attributed, alongside historical `a403d2eb` evidence. Do not reopen
  the source-bound `5383f7ec` tutorial-CI/link repairs or claim any new acceptance.
- Documentation only; no local Rust, Claude invocation, push, workflow dispatch,
  publication or alteration of scientific/historical evidence.
- Verify all 13 handoff links/anchors, whitespace and the four-check release-link
  gate. Session-close has no failures; unrelated dirty files and the manual
  plan-fidelity reminder remain explicit. No execution acceptance follows.

## 2026-10-13 - Clarify E-MTAB-15709 Positive-Control Provenance

- The public SDRF identifies all three `pos_*_SKMel29` libraries as H3K4me3,
  not HDAC2 or an unspecified target. Add only this source-bound clarification
  and the checked SDRF URL/byte count/SHA-256 to the local processed-track README;
  do not extrapolate the identity to other datasets or unbound local filenames.
- Check DN terminology separately against the study description and its
  [primary publication](https://pmc.ncbi.nlm.nih.gov/articles/PMC12839168/), which
  specifies DNp73beta as DeltaEx2/3p73beta. Do not fold additional biological or
  dominant-negative claims into this minimal H3K4me3 documentation repair.
- No raw tracks, scientific bundles, Glen worktree files, RefSeq aliases or
  product behavior are imported or changed; no build or push.

## 2026-10-13 - Semantically Forward-Port Glen's Tutorial Visuals

- Review all 19 proposed placements from `d70bf25d` against main `5e6201a6`
  in a clean `codex/tutorial-visual-forward-port` worktree, without cherry-picking.
  [Individual decisions](tutorial/visual_forward_port_review.md) retain twelve
  placements, including three existing ones; five dotplot images already live
  in 02.03, and the old agent-viewer crop and degenerate-PCR/Sanger hero do not
  fit the newer consent and known-construct lessons.
- Preserve current hand texts, all asset bytes and historical artifact hashes.
  Correct captions that implied an arrangement node, fabrication geometry or
  current assay outputs. Distinguish TP73-AS3 tester examples from newly designed
  TP73 assays, cartoon overlap lengths from the plan, and Ensembl 113 in the
  legacy menu capture from this chapter's required Ensembl 116.
- Extend canonical graphics metadata, regenerate catalog/manifest and only the
  two affected generated chapters/report records. The existing `150a3390` helper
  has byte-identical docs-generator sources; this does not certify current-SHA
  runtime. Unrelated temporary replay differences are not imported or waived.
- Scoped Python verification: 85 tests, 82 pass and three expected binary-gated
  skips, including the visual contracts and LF/CRLF checkout cases. Catalog and
  manifest freshness pass; all 31 retained scientific artifact hashes remain
  unchanged. No Rust build/check/test, fresh GUI acceptance, push or publication.

## 2026-10-12 - Close The Source-Bound Tutorial CI Repair

- Independently verify [run 38223352242](https://github.com/smoe/gentle_rs/actions/runs/38223352242)
  completed successfully at exact `5383f7eceeb761d778b7d26efc7d0f5c4486d941`:
  safety, Linux headless, Windows, macOS and selected-platform aggregate pass,
  including tutorial metadata/LF-CRLF checkout and schema/parity runtime steps.
- Close only the review-manifest/LF-CRLF tutorial-CI and integrated link-repair
  tasks; retain their historical records and the earlier in-progress snapshot.
  Linux full-suite, scroll, authenticated-audit preparation and 08.04 GUI jobs
  are skipped, not acceptance evidence.
- Keep the frozen `e981469e` / `dfadf2a5` audits, six-item checklist, current
  08.16/08.18 DuckDB, native/tutorial/FLNA, live-agent and `package-opt1` gates
  open. No local Rust, push, dispatch, publication or artifact deletion.

## 2026-10-12 - Reconcile Glen's Interim Handoff Status

- Record Glen's four handoff dispositions at `5383f7ec` in the existing audit
  ledger, attributing his 66 Python tests, LF/CRLF checks and 4-OK release-link
  gate without inventing command logs, binary receipts or runtime acceptance.
- Keep two active workstreams: final-source tutorial/native/FLNA gates and the
  separate frozen `e981469e` / `dfadf2a5` audits. Preserve all six checklist
  statuses, canonical handoffs, attachments and historical evidence.
- Independently inspect the matching CI run: safety/headless checks pass,
  macOS/Windows remain in progress, and Linux full-suite/scroll/08.04 GUI are
  skipped at read time. No full-platform, package or scientific verdict follows.
- Clarify that only the three new unreviewed lessons retain null review dates;
  08.16's refreshed source review is not execution approval. No local Rust,
  push, workflow dispatch, artifact deletion or publication.

## 2026-10-12 - Refresh Tutorial 08.16's Scoped Codex Review

- Re-read the full 08.16 learner prose, including its optional DuckDB companion,
  against `0024fab1`: shared query/export flags, signed footprint geometry,
  full/partial coverage, score units and synthetic/non-claim boundaries.
  Refresh only its manifest/catalog review date and add the exact source,
  wet-lab audience and readability/pedagogy/source-consistency review scope.
- Preserve the three explicit unreviewed records and coverage regression already
  merged from `4ad6e5b6`; do not duplicate that repair or invent human approval.
- Add an offline regression for the stale review date, projection consistency
  and visible scope limits. Commands, fixtures, historical captures and Rust
  behavior are unchanged. Glen/CI still own current-source DuckDB/Rust, repeat,
  catalog/parity runtime, native and FLNA acceptance. No local Rust build or push.
- All 76 scoped Python source/checkout/fixture checks pass on macOS/arm64 with
  Python 3.14.7 and DuckDB 1.5.4, including two real DuckDB fixture I/O tests.
  This is not execution of GENtle's query/export pipeline or native acceptance.

## 2026-10-12 - Merge Tutorial Repair And Archive Inspection Into Main

- Merge `4ad6e5b6` and `e5859f4f` while retaining main's `228a4598` audit
  handoffs and GenBank/release-link repairs. Preserve both changelog histories.
- Keep main's active runner/compatibility links in their topic owners and its
  immutable historical CI URLs. The restored handoff is an explicitly labelled
  historical copy, not a second active planning ledger. Reconcile the incoming
  link regression with those source-owned destinations rather than reverting
  main's repair. Rust/runtime/native acceptance remains with Glen/CI.
- Merged-tree verification on macOS: 94 scoped Python tests pass, three have
  expected platform skips; formatting, whitespace and metadata freshness pass
  (65 catalog entries, 30 executable chapters). No local Rust build or runtime
  replay, push, dispatch, tag or publication.

## 2026-10-12 - Consolidate Glen's Frozen Audit Instructions

- Extend the [committed Glen handoff](glen_e981469e_execution_handoff.md) with
  the owner's `dfadf2a5` GenBank/variant and experimental sequence-design checks,
  exact checkout/tree/lockfile pins, commands and returned-evidence requirements.
  Keep the six `e981469e` gates and their bundle unchanged and separately reported.
- Require both SPDI regressions to execute, unchanged assembly/reference status,
  no manufactured VCF alleles and the intentional two-entry GUI pair undo policy.
  Keep native Windows, live reference/GUI, reporter and package acceptance distinct.
- Preserve output-validation versus unverified-search claims, independent
  two-strategy oracles and actual same-SHA CLI replay; runtime skips are not passes.
  Sequence design remains experimental and outside `.12` acceptance. No new
  Claude review, local Rust verification, Codex push or acceptance closure.

## 2026-10-12 - Commit Forwardable Glen Execution Instructions

- Add the focused [e981469e handoff](glen_e981469e_execution_handoff.md): bundle
  integrity/reconstruction, exact-source checks, the six execution gates and
  returned-evidence requirements. All supporting reading is repository-tracked;
  the owner will push it. Once pushed, fetching the exact source replaces the
  optional bundle transfer. Codex performs no push or workflow dispatch.
- Keep the explicitly requested audit target separate from newer merge
  `5b599808`, which includes the incoming production SPDI repair. Neither
  old-source acceptance nor a newer-main push run certifies the other SHA.
- On exact `5b599808`, all 263 scoped offline helper tests pass on macOS/arm64
  (81.537 s), including two real DuckDB fixture checks. Raw log
  `/private/tmp/gentle-merge-5b599808-offline.log`, SHA-256
  `71da327320014db8b333e49ecac9a2259bb8e4c382632bff65f3e0bd14772a5e`.
  Scoped formatting/whitespace pass; no Rust or native/package pass is claimed.

## 2026-10-12 - Merge GenBank Interchange And Release-Link Repairs

- At the owner's request, merge `gentle_rs_3` tip `dfadf2a5` into local `main`
  without conflicts, preserving both histories and the existing audit handoff.
- Retain the incoming guarded SPDI unfolding and its synthetic LF/CRLF
  round-trip tests, plus the release-link repairs. Scoped rustfmt and whitespace
  pass; no local Rust build/check/test or runtime acceptance is claimed.
- The requested Glen audit target stays `e981469e`; it excludes this newer
  production fix and cannot certify current main. Prepare the committed handoff
  for the owner's push, without pushing or changing historical evidence.

## 2026-10-12 - Preserve Wrapped dbSNP JSON On GenBank Re-Import

- Recheck the VKORC1 review against the local integrated source: the original
  M1/M2/M3/L1 engine and GUI repairs are present. Successful pair materialization
  deliberately retains two canonical undo entries; do not change that contract.
- Static inspection identifies an additional interchange edge: `gb-io` retains
  hard wraps as literal newlines, which can split compact SPDI JSON tokens.
  Restore only physical folds in unparseable `dbsnp_spdi` values that unfold to
  SPDI-shaped JSON. Keep valid JSON, escapes, malformed payloads, ordinary notes,
  allele order, empty strings and assembly/reference checks unchanged.
- Add inline hand-crafted GenBank export/shared-loader re-import regressions
  for LF/CRLF, escaped quotes and long insertion/deletion/replacement payloads,
  plus negative controls. Document the custom-catalog unavailable-assembly gate.
  No new operation, GUI undo policy, dependency, fixture file or private output.
- Rust execution remains deferred to Glen/CI: run `cargo test --locked --lib
  dbsnp_spdi_`, then `cargo check -q --locked` on the exact committed source.
  Live dbSNP/GRCh38, tutorial 08.04 native C/T, Windows, reporter orientation,
  topology and release acceptance remain open; source inspection is not a pass.

## 2026-10-12 - Repair Deleted Release-Handoff Links

- Repair five active links to the intentionally deleted `.12` candidate handoff
  without restoring its planning ledger. Pin historical CI/handoff evidence to
  its retained source revision; keep the CLI/JASPAR-lock recheck distinct from
  the open CertUtil sharing-violation note and current `.12` acceptance.
- Keep the verified rolling/pinned Ubuntu inventory in the release guide and
  the retained 25-mode ClawBio review scope in its onepager. Runner and removal
  decisions remain owner-pending; workflows and compatibility are unchanged.
- Preserve `.11` history, the `.12` development draft, historical mentions and
  all scientific, GUI, performance and package acceptance limitations.

## 2026-10-12 - Inspect Glen's Retained Tutorial Evidence

- Verify the supplied archive SHA-256, safe member types/paths and all 89 root
  checksum entries without running archived code. Independently compare A1's
  saved queries, unchanged window arrays, 33 receipt output hashes and 1,001-bp
  FASTA/GenBank/EMBL sequence parity. Its fixture-genome companion does not
  accept the newer 08.16 preset; A3 does not execute the new LocalProject test.
- Confirm genuine retained FLNA raw payload equality, 30,120-base sequence,
  stable canonical selector and both exact reviewed UniProt joins. Correct the
  draft/handoff's missing-input status, but retain the missing release record,
  teaching-exon and native/scientific gates. Do not label a dated REST snapshot
  release-pinned, commit the external archive or activate the learner guide.
- Record findings, digests and a no-push follow-up in
  [the independent inspection](glen_tutorial_inputs_review_20261012.md).
  Glen's executed Linux evidence remains bound to `a403d2eb`; no local Rust,
  DuckDB query, native display, release or biological approval is claimed.
- Recheck all 97 scoped Python cases: 94 pass and three have expected platform
  skips. Metadata freshness and local documentation links pass; the restored
  historical body is byte-identical after removing only its new banner.

## 2026-10-12 - Repair Tutorial Review Registration And Candidate Links

- Reproduce Glen's missing-review boundary before the repair: 07.04 and 10.03
  lack entries, and the newer local 08.18 has the same defect. Register all
  three as active guided walkthroughs with null review dates/reviewer; the
  catalog now says `unreviewed`, not `missing_review_manifest_entry`. Do not
  fabricate approval or rewrite the committed tutorial report to hide warnings.
- Restore the deleted candidate-preparation handoff from the parent of
  `afbef444`, preserving its original body and adding an explicit historical
  banner/current-ledger pointer. All five existing release/roadmap/ClawBio
  links and their three named anchors resolve again; no release policy changes.
- Add failing-before/passing-after source regressions for canonical review
  registration and handoff links, plus real disposable LF/CRLF checkouts for
  the three manual identities and existing catalog-byte policy. Full current-
  source tutorial replay/checkout and Rust verification remain with Glen/CI;
  the older docs helper is used only for unchanged metadata generation/checks.
- Verification on macOS: 94 scoped Python tests pass, with three expected
  platform skips; `cargo fmt --check` and whitespace checks pass. Catalog
  and manifest freshness pass (65 entries, 30 executable chapters). These
  source/checkout checks are not a fresh binary `tutorial-check` verdict.

## 2026-10-12 - Prepare No-Push Merged-Source Glen Handoff

- Freeze the remaining execution gates at merged `e981469e`, not the earlier
  `f56fdf84` CI source. All 263 scoped offline tests pass on macOS/arm64
  (39.148 s), including two real DuckDB fixture checks; retain the command and
  raw log hash in the [six-item ledger](glen_audit_followups_20261008.md).
- Prepare a 46,038-byte Git bundle from the published prerequisite `f56fdf84`.
  Independently reconstruct the exact merged HEAD/tree and unchanged lockfile
  in a clean temporary checkout, then record its checksum and Glen's recovery
  commands. The owner relays this locally prepared bundle through the chat;
  delivery, external execution and native/package acceptance remain unclaimed.
- No local Rust build/check/test, push, dispatch or historical-evidence change.

## 2026-10-12 - Merge Imported-TSS And Repeat Tutorial Preparation

- At the owner's request, merge `gentle_rs_2_main` commit `ae491a0c` into
  `main`, preserving both histories without conflicts. Retain the pending
  Rust/native/scientific gates and the input-pending FLNA draft.
- All 93 scoped offline lesson, fixture, LF/CRLF checkout, acceptance-helper
  and walkthrough-source tests pass on the merged tree (21.894 s), including
  two real DuckDB 1.5.4 I/O checks. Log
  `/private/tmp/gentle-merge-ae491a0c-offline.log`, SHA-256
  `25f6821ebe3a2c14f9e33341d8a1f7673501daa98bfef7512f8f2c4ec068a073`.
- Catalog/manifest freshness passes with the existing `150a3390` helper
  (65 entries, 30 executable chapters), not a merged-source runtime verdict.
  Scoped rustfmt and whitespace checks pass. No local Rust build/check/test,
  push, historical-evidence change or inherited `f56fdf84` acceptance.

## 2026-10-12 - Confirm Glen Relay And Refuse Older Local Binaries

- The owner chooses to relay the frozen-source execution handoff from this chat;
  record that channel without claiming delivery to Glen or external execution.
- Existing CLI/MCP/docs binaries self-report `150a3390`, not `f56fdf84`, so they
  cannot supply fresh acceptance. No local package-opt1 payload is present.
  Preserve those binaries; no rebuild, push or historical-evidence change.

## 2026-10-12 - Pin Merged Audit Handoff And Bounded CI Evidence

- Pin Glen's six-gate execution handoff to already-published `f56fdf84`, with
  the exact lockfile, 258 passing macOS/arm64 offline tests and retained log hash.
  Replace the outdated unpublished-source bundle instruction with a clean
  external checkout; no delivery or external execution is claimed.
- Inspect and hash the same-source Linux CI logs: 221 release-safety tests plus
  the discovery guard, and headless CLI/MCP compiler/dependency checks pass.
  Windows/macOS full suites are pending; full Linux and opt-in audits are skipped.
  Native, genuine-agent, scroll and package-opt1 acceptance remain open.
- Keep the execution source frozen independently of this status-only commit.
  No Codex push, dispatch, local Rust execution, historical-evidence change,
  tag, publication or human scientific approval.

## 2026-10-12 - Merge Readiness And Tutorial Follow-Ups

- At the owner's request, merge local `gentle_rs_3` commits `974064f5` and
  `6b434ced` into `main`, preserving the separately committed audit handoff.
  The merge is conflict-free and all eight offline tutorial-source checks pass.
- No push or local Rust execution. The merged readiness tests still require
  Glen/CI execution; unrelated `paper`, `output/` and historical evidence remain
  untouched.

## 2026-10-12 - Record Offline Follow-Up Evidence And Glen Execution Gates

- On exact local `1737b01e`, retain the 241-test macOS/arm64 offline pass,
  unchanged lockfile and log hashes in the six-item checklist. No new runtime,
  live-agent, native, scroll-timing or package-opt1 acceptance is inferred.
- At the owner's direction, prepare an exact-source, no-push handoff for Glen's
  remaining execution gates. Transfer only unpublished source/status commits;
  require fresh same-source evidence, separate platform failures and no tags,
  publication, credential transfer or human scientific approval.
- Historical evidence and unrelated worktree files remain untouched. Syntax,
  whitespace and session-close checks pass, with the two intentional warnings
  for worktree dirt and manual plan-scope confirmation.

## 2026-10-12 - Bind Public VKORC1 Audits To Clean Source Inputs

- Follow-up 4's helper claimed a clean candidate without checking Git status;
  fail-first boundary tests admit both modified tracked tutorial inputs and
  untracked inputs before the repair. Reuse the shared clean-checkout and CLI
  identity validators before evidence creation, network access or operations.
- Refuse missing, stale or duplicate source observations and binaries changed
  during their version probe. Recheck the checkout and CLI hash before a pass,
  and bind the tutorial command source's raw hash in new receipts. Preserve
  failed-run diagnostics and all historical receipts without rewriting them.
- Pin only the two public-audit source/workflow inputs to LF and exercise both
  checkout policies plus independent missing-rule negative controls. Existing
  tutorial prose, generated output and biological behavior remain unchanged.
- All 14 focused public-audit/checkout tests and 241 broader offline tests pass
  on macOS; Python syntax, script help and whitespace checks pass. Fixtures
  use a disposable Git repository, mock version output and a refused fetch,
  never real GENtle, live agents, downloaded references or native GUI input.
- Commit separately on local `main`, without pushing or local Rust execution.
  Fresh exact-source live/native/scroll and package-opt1 acceptance remain open.

## 2026-10-12 - Preserve Partial Readiness Alternatives

- Keep unbound `any` branches at their exact tree positions, including nested
  `all` and `not`, rather than dropping them or treating binding diagnostics
  as a flat veto. Reuse the engine's shared Kleene truth rules: false OR unknown
  remains unknown; true OR unknown remains satisfied. Empty expressions retain
  their existing meanings. No fabricated facts or new wire-schema variants.
- Keep native TSS export's mutually exclusive target behavior: explicitly
  supplying `SEQ_ID` or `COLLECTION_ID` selects that prerequisite. A missing
  selected target stays blocked; no selector stays unknown. Export admission,
  consent, scoring, curves, receipts and scientific results are unchanged.
- Add deterministic synthetic tests for the shared truth table, partially
  bound/nested expressions, real shared-shell gel alternatives, unbound effect
  verification and selected sequence/collection TSS routes. Update the older
  mixed-input gel assertion to distinguish unknown alternatives from a fully
  assessed blocked conjunction; keep the missing-input diagnostic.
- Teach the corresponding readiness checks in tutorial 01.01 with four
  read-only gel-input examples and an explicit diagnostic/verdict distinction.
  In 08.17, show selected window/collection checks and explain why a missing
  selected TSS target stays blocked. Neither prerequisite readiness nor this
  source review grants approval, verifies an export or establishes biology.
  Add offline tutorial-source guards without regenerating scientific artifacts
  or changing historical review/screenshot evidence.
- Verification: Rust build/check/tests are deliberately left to Glen/CI on
  the committed SHA. Scoped formatting, whitespace and session-close checks
  are recorded at handoff; no Rust, native GUI or biological acceptance is
  claimed. Unrelated `outputs/`, lockfile and generated projections stay untouched.

## 2026-10-12 - Synchronize Package-Monitor Signal Regression

- Reproduce the recorded monitor-test startup race with a hand-crafted 300-ms
  Python delay: the old fixed 100-ms wait terminates the process before signal
  handlers exist, returning `-15` instead of the required forwarded `143`.
- Wait for the first flushed resource sample, retain a finite readiness bound
  and subprocess cleanup, and add the delayed-start regression. Assert that
  SIGTERM also reaches the child. Production monitoring is unchanged.
- All five focused monitor tests and 235 scoped offline release, package,
  container, checkout and tutorial-audit tests pass on macOS. Process sampling
  requires execution outside the filesystem sandbox; its earlier `ps` permission
  failures are environmental, separate from the reproduced startup race.
- Continue the six audit follow-ups on local `main`; no Rust build/check/test,
  push, workflow dispatch, historical-evidence change or package acceptance.

## 2026-10-12 - Align Synthetic Specificity Hits With Their Reference

- Repair the multi-reference import fixture's contradictory perfect-hit data:
  repeated `ACGT` at forward `100..119` and reverse `219..200` yields five
  terminal mismatches on each primer. The shared interpreter correctly rejects
  those hits under the unchanged zero-mismatch policy.
- Phase the hand-crafted FASTA as repeated `CGTA`, retaining the same subjects,
  coordinates, hit receipts and genomic/cDNA mappings. Assert that each emitted
  hit's strand-oriented reference window equals its command-role primer before
  writing the TSV. Keep atomicity, replay, tamper and stale-reference checks.
- On macOS, the source-data geometry check passes both binding orientations and
  reproduces the old five-mismatch negative control. All 94 scoped offline
  primer-tutorial, release-policy and LF/CRLF checkout tests pass, as do scoped
  Rust formatting and whitespace checks; none execute the Rust interpreter.
- Rust execution remains pending under the no-local-build restriction. This
  fixture repair changes no production biology or acceptance policy; commit
  locally on `main` without pushing or altering historical evidence.

## 2026-10-12 - Prepare Imported-TSS and Repeat-Cohort Tutorial Scrutiny

- Follow the supplied read-only Claude review: extend 08.16 only with a compatible
  nonempty imported-hit companion; add manual 08.18 for repeat-locus selection
  and window summaries. Cross-link existing local-scoring/reporter lessons rather
  than inventing control biology or duplicating engine logic. FLNA stays an
  input-pending draft outside the catalog until Glen supplies genuine retained
  public data and stable transcript/feature selectors.
- Reuse the subset generator via a bounded `tss-view` preset with full/clipped
  six-base footprints, opposite strands, genuine zero and signed raw scores.
  Full/partial coverage comes from actual queries, not edited reports. Local
  DuckDB 1.5.4 checks preserve the default's 15 Parquet tables/bytes and five
  catalog-table contents against `150a3390`; no binary-catalog identity claim.
- Add regression source for actual shared query/attach/export and saved repeat
  cohort/window execution, plus fixture provenance, source/oracle checks and
  raw-rmsk LF/CRLF hash coverage. Keep two identical sequences at distinct loci;
  missing transcript geometry is explicit and RNA ranking remains unimplemented.
  New Rust compilation/execution and native acceptance stay with Glen/CI.
- On macOS, all 84 scoped Python tests pass, including two actual DuckDB/Parquet
  fixture checks, with no mocked GENtle acceptance. Catalog/manifest freshness
  checks use the unchanged `150a3390` docs helper: 65 entries, unchanged 30
  executable chapters/six GUI contracts. Historical reports, screenshots and
  human review dates are untouched. The reconciled Claude plan and second Glen
  handoff retain exact scope, commands, required evidence and return instructions.
  No local Rust build/check, network retrieval, push or release verdict.

## 2026-10-12 - Add Mergeable Microarray and Measured-Gel Lessons

- Add manual/hybrid tutorials 07.04 and 10.03: existing vendor-coordinate TP73
  projection with explicitly synthetic contrasts, and manual gel-image sizing
  with a reproducibly drawn PNG, exact requests/checksums, 707-bp log-size
  interpolation, out-of-range nulls and a separate apparent-kDa appendix.
- Reuse shared operations without changing scientific or GUI behavior. Remove
  copied README review badges in favor of generated review metadata; replace
  the stale planned rs9923231 entry with existing 08.02/08.04 links. Historical
  human reviews, executable contracts and retained outputs are unchanged.
- Add independent PNG/arithmetic/source checks and hash-bound LF/CRLF checkout
  coverage. Catalog projection is regenerated with an existing baseline-source
  generator; Rust execution, native screenshots and scientific acceptance remain
  pending. Glen's exact-candidate scrutiny is requested in
  `glen_microarray_gel_tutorial_review_20261012.md`; this is not release approval.
- On macOS, 79 scoped Python tests pass, as do catalog/manifest freshness and
  whitespace checks: 64 catalog entries, unchanged 30 executable chapters and
  six GUI contracts. The visual gate admits only the new gel input directory
  as an additional asset root and labels its PNG a generated figure, not a
  screenshot. Session-close has zero failures; warnings cover remaining
  in-flight slices and manual scope confirmation. No local Rust build/check.

## 2026-10-11 - Retain Exact-Source Package Identity Gate Evidence

- On local `main` at `6b39e5d8`, rerun all 162 scoped offline package, release,
  container, checkout and audit tests successfully (26.485 s). Pin the log hash
  and source/lockfile in the six-item ledger; record the new identity contract
  without accepting real native binaries, Rust tests or `.12` packages.
- Session-close reports zero failures; the two warnings are intentional
  `paper`/`output/` dirt and manual scope confirmation. All changes remain local,
  with historical evidence unchanged and no GitHub push or workflow dispatch.

## 2026-10-11 - Bind Native Package Smokes To All Five Binary Identities

- Address follow-up 6's extracted-package identity gap: the existing smoke
  accepted stale/unversioned binaries when hashes and plaintext `REVISION`
  matched, because version/help exit codes were not source checks. A fail-first
  synthetic test reproduces all 75 stale/ambiguous cases across three layouts.
- Require explicit tag/SHA and each of the five binaries' exact version/source
  lines. Add the publication helper's missing `--version`/`-V` probe before
  input loading, with a Rust process regression. Preserve other entrypoint,
  capability, resource, manifest, checksum and relocation smokes.
- Retain observed versions/final hashes in a new external smoke receipt, then
  per-platform build receipts and aggregate metadata. Refuse altered binaries,
  existing/in-payload receipt paths and incomplete/stale/malformed identities;
  do not rewrite or accept historical receipts under the new gate.
- On macOS, all 73 scoped package/release-policy tests and all 162 broader
  offline package/policy/container/checkout/audit Python tests pass. Rust
  formatting, release YAML/embedded Python parsing and whitespace pass.
  Tests use synthetic stand-ins, not native GENtle.
  Rust compilation/process tests and real package-opt1 acceptance remain pending
  under the no-local-build rule. Work stays on local `main`; nothing is pushed,
  dispatched, tagged or published, and no scientific/latency verdict changes.

## 2026-10-11 - Reconcile Audit Gates With Local Main Development

- Update the six-item follow-up ledger with the owner's latest local-main and
  explicit-request-only push authority. Separate current `b2307cf4` source and
  lockfile from historical `30f23aa4` preservation and `3ac4a02d` bounded passes.
- Record the preceding `f39bed3c` Windows success and Linux/macOS fixture-path
  failures by exact job and SHA, without inheriting old runtime/package verdicts.
  Corrected-source Rust, final-source audits and `.12` package acceptance remain
  pending. No historical evidence, local Rust execution or GitHub push changes.

## 2026-10-11 - Correct The Prepared cDNA Manifest Test Path

- CI at `f39bed3c` passes the complete Windows job in run `38159995322`,
  including glossary and portable primer regressions. Linux/macOS stop at the
  Unix-only import fixture's manifest read before exercising the actual import;
  neither stopped suite is accepted.
- The negative control incorrectly treats a catalog cache root as its install
  directory. Derive the manifest location from the newly prepared resource's
  returned sequence path and explicitly require a fresh resource. Keep the
  prepared-kind mismatch, atomicity, replay and tamper assertions unchanged;
  no production behavior or safety validation changes.
- Continue development on local `main` at the owner's request. No push is
  authorized without a new explicit owner request, and corrected-SHA Rust
  verification remains pending under the no-local-build restriction.
- Scoped edition-2024 rustfmt and whitespace checks pass. The offline
  primer-tutorial, release-candidate and LF/CRLF tutorial-checkout suites pass
  all 93 tests on macOS; these checks do not execute the repaired Rust fixture.

## 2026-10-11 - Repair Multi-Reference And Glossary CI Regressions

- Trace CI run `38146419434` at `d637f1d0`: macOS fails the mixed-reference
  import and glossary smoke tests; Windows fails glossary smoke (the import
  fixture is Unix-only). Both platforms pass Lua/all-features checks, and
  Linux headless checks pass; the full Linux suite was not selected.
- Prepare the synthetic cDNA fixture through the sequence-only resource route,
  not `PrepareGenome`, which records a genomic index. Reuse BLAST-resource
  inspection in multi-reference preflight and the shared child-handoff builder;
  retain actual-kind, content identity, sequence-count and stale-evidence checks.
  Regression coverage refuses a prepared-kind mismatch before files/state change
  and retains mixed-reference import, replay, undo/redo and tamper checks.
- Give glossary smoke a hand-crafted typed request with distinct genomic/cDNA
  references and a quoted output path; explicitly retain rejection of `{}`.
  Run both regression groups before long native CI suites on all three platforms,
  including the existing path-safety regression, with an offline workflow guard.
- Native Rust verification remains remote-only and pending at the corrected SHA.
  These repairs do not certify `.12`, real-reference biology or package acceptance;
  `paper`, `output/` and historical evidence remain untouched.
- Pre-commit macOS verification: all 70 scoped offline tutorial, release-policy
  and checkout tests pass; scoped rustfmt, synthetic JSON, CI YAML and whitespace
  checks pass. Session-close reports no failures and two routine warnings for
  intentional worktree dirt and manual scope confirmation.

## 2026-10-11 - Repair Current Build Boundaries

- Gate the GUI-only region-homology validator re-export with `desktop-gui`.
  Engine-internal validation continues to use the module directly, while
  headless CLI/MCP builds no longer import a symbol whose only external caller
  is the desktop genomic-regions view. No operation, protocol, report, cache or
  biological behavior changes.
- Give the byte-backed quick-xml text event an explicit `&[u8]` binding before
  testing prefix whitespace. This preserves the strict SVG parser introduced at
  `70bdcf02` while avoiding an ambiguous nested `AsRef` inference that blocked
  compilation of the root test target.
## 2026-10-09 - Merge Remaining Development Branches For Main Push

- At the owner's explicit request, integrate `gentle_rs_3` tip `4c24ce70`
  into main after audit merge `1ff8aa0d`; `gentle_rs_2_main` tip `b1547544`
  is already included. Preserve both changelog histories and the stronger
  raw-traversal, symlink and structured-error path regression from `e42daa02`.
- Repair the incoming commit's two missing result fields in all ten production
  and test constructors, with empty defaults only. Add an offline source guard
  and run the 04.09 module in the existing fast CI policy job;
  this required integration repair does not alter primer or engine behavior.
- The owner now authorizes a normal push of main to origin. Keep `paper`,
  `output/` and historical evidence untouched and unstaged; no tag, release
  publication, local Rust execution or scientific approval follows.
- New multi-reference behavior and generated catalog/parity projections require
  fresh Rust-backed CI at the merged SHA. Older candidate checks do not certify
  this integration or close `.12` package acceptance.
- Pre-commit verification on macOS: 184/185 offline Python tests pass. The
  unchanged monitor SIGTERM test returns `-15` instead of `143`, also on isolated
  rerun; retain this failure rather than weakening or changing its test here.
  Scoped edition-2024 rustfmt, YAML and whitespace checks pass. A concurrent
  uncommitted dependency-lock update is excluded from the merge and push.

## 2026-10-09 - Integrate Owner-Requested Audit Follow-Ups Into Main

- Merge codex tip `4c394efe` (45 commits above `b1547544`) into local main
  with both histories preserved and no merge conflicts. The owner explicitly
  authorized this direction after the original isolated-branch restriction.
- Record that changed authority and pending gates in the follow-up ledger and
  roadmap. Keep `paper`, `output/` and historical evidence unchanged and unstaged;
  no push of main, local Rust build, tag or release publication is authorized.
- Preserve every prior acceptance's exact tested SHA. The existing codex CI
  runs at `e42daa02` do not certify this new main merge; `.12` native/package
  acceptance and the overall six-item goal remain open.
- Verification: all 181 scoped offline Python tests pass on macOS (44.214 s),
  log SHA-256 `0dc847be996a1301ddbb91e1bd1d18acf47a605cd324885582a5035cd1eb9168`.
  The first sandboxed run fails four monitor assertions due to denied `ps`;
  reproduction and full unsandboxed rerun identify permission, not code drift.
  Scoped formatting, YAML parsing and whitespace pass; Rust execution remains
  remote-only. No production changes beyond the codex merge.

## 2026-10-09 - Keep Primer Path Fixtures Portable And Raw

- Repair the exact macOS full-CI failure at `3ac4a02d`: its temporary directory
  contains the system `/var` symlink, which the production export validator
  correctly rejects. Canonicalize only the trusted test root before constructing
  the valid new bundle and existing-evidence controls; production is unchanged.
- Construct traversal as raw `OsString`, proving its parent component reaches
  the validator even for canonical Windows verbatim roots. Require structured
  `InvalidInput` for traversal, existing evidence and deliberate Unix symlinks;
  retain native Windows verbatim rejection. No safety normalization shortcut.
- Run the exact path regression early in all three native CI jobs, before
  long suites, with an offline policy test guarding selection/order and refusal
  to hide failure. This targeted workflow change is required to verify the fix.
- Targeted Rust/full-platform acceptance remains remote-only at a new frozen
  source. Successful `3ac4a02d` packages do not excuse that source's macOS failure
  or imply acceptance of the repaired test. No local Rust build or main edit.
- Verification: all 159 scoped offline Python tests pass on macOS (39.621 s),
  log SHA-256 `281b05762db8e5703920bb922c73b407cb5e81e67339a828e1c736555b5f9ca6`;
  scoped rustfmt, CI YAML parsing and `git diff --check` pass. Native Rust gates
  remain pending at the next exact source, without inheriting prior passes.

## 2026-10-09 - Accept Fresh Public And Live-Agent Evidence

- Retain fresh `3ac4a02d` public receipt, exact source-bound base projection
  and genuine review-first agent receipt. Verify all 44 public hashes,
  byte-exact SVG recreation, unchanged requests/refusal, and full ordered
  record parity after manually executing the two reviewed explicit commands.
  Inspect the labelled public 588 C/T projection separately from native GUI.
- Keep older evidence unchanged and preserve build receipts' original false
  live-agent/package flags. Extend scoped LF/CRLF negative controls to all
  nine current receipts. No automatic mutation, credentials or Claude use.
- Record successful Linux/Windows CI and both non-publishing package builds,
  but keep `.12` acceptance open: macOS full CI failed one temporary-path
  regression, and extracted native packages still need independent checking.
  The next fix is separately scoped to the fixture, not symlink policy.

## 2026-10-09 - Verify Repaired Native And Scroll Evidence

- Retain unchanged exact-source `3ac4a02d` native, scroll and macOS CLI build
  receipts separately from all historical evidence. Independently verify 115
  native hashes, 19 focused Rust passes, eight ordinary Linux/X11 steps and
  all three full oracle records; inspect four unedited synthetic captures.
- Verify all 25 scroll hashes and 24 bidirectional CPU cases, with unchanged
  content and bounded viewports. Execute the downloaded macOS CLI's version
  and verify its two build artifact hashes; no local Rust build or live-agent
  acceptance is implied. Add scoped five-receipt LF/CRLF negative controls.
- After focused success, dispatch both native and container package checks
  at frozen source `3ac4a02d` with `publish=false`. Keep the remote source
  fixed and this evidence commit local; extraction, actual container identity
  and full-platform gates remain pending. Main, `paper`, `output/`, tags and
  historical artifacts stay unchanged. No timing or scientific approval.

## 2026-10-08 - Freeze The Repaired Audit Candidate

- Freeze source/workflows at `3ac4a02dd81a7b2dabe3c2bd82b28d76f6ce21da`
  on the remote codex branch, still based on local main `b1547544`. Record
  fresh Linux/Windows and macOS/Windows run links without inheriting older
  GUI, live-agent, scroll, full-platform or package passes.
- At that exact SHA, 157 local offline Python tests and all 180 remote policy
  tests pass; Linux headless CLI/MCP Rust checks pass. Retain raw-log hashes
  in the six-item checklist. No local Rust execution or actual-container pass.
- This evidence/status-only commit stays local to preserve the remote freeze.
  Primary main, `paper`, `output/` and historical evidence remain untouched.

## 2026-10-08 - Repair Rebased Primer Handoff Compilation

- Address the exact `1e12fd0f` CI compiler failures carried in from local main:
  explicitly import `std::fs` in the standalone multi-reference module and
  initialize the optional handoff to `None` in all four production and six
  test-only `OpResult` literals. Preserve engine/schema behavior and existing
  specificity/path/rollback regressions; no result-constructor refactor.
- The fix is eleven source lines. Scoped `rustfmt --check` and whitespace
  checks pass; Rust check/tests remain remote-only and pending at the new SHA.
  Missing public-audit binaries were build-failure cascades, not data refusals.
  The main checkout, historical receipts, `paper` and `output/` stay unchanged.

## 2026-10-08 - Bind Container Binaries To The Candidate

- Fix the `.git`-excluded Docker build's missing embedded source identity by
  passing the frozen candidate SHA only to the GENtle build; RNAPKIN stays dev.
  Retain the bounded `package-opt1` recipe and non-publishing workflow guards.
- Before recording container acceptance, execute all three binaries' versions
  and SHA-256 probes in the loaded image without networking. Reject unbound,
  stale, duplicate or wrong-version identities, malformed hashes and failed
  commands without emitting a partial receipt. Add eight offline regressions;
  all 23 container-policy tests pass locally on macOS without Docker/Rust builds.
  The broader seven-suite offline check also passes all 157 Python tests.
- This repair requires a new frozen candidate and fresh acceptance. Existing
  `6d8b4db7` receipts remain unchanged; their help-only smoke does not establish
  embedded binary identity. No main, tag, release or GHCR publication.

## 2026-10-08 - Reconcile Latest Main And Audit Pair Protections

- Include main's newer `b1547544` merge in the isolated codex rebase before
  fresh CI. Preserve all 34 audit commits and the prior status commit, both
  changelog histories and pending acceptance scopes; do not alter main itself.
- Resolve the overlapping pair boundary by retaining main's reusable guarded
  rollback helper and GUI documentation unchanged. Both main preflight/late-
  refusal tests and all four audit `promoter_pair_` tests remain selected by
  native CI. Do not restore the older inline panic/indexing path or duplicate
  the helper. Mixed-SNV/indel, primer and rack source changes are retained.
- Existing `6d8b4db7` receipts remain immutable historical passes only.
  Rebased `2783d80b` plus this status-only diff passes all 149 fast Python
  tests, scoped formatting and whitespace checks on macOS. Fresh exact-SHA
  Actions acceptance remains pending; no Rust execution locally, Claude,
  tag, main merge, publication or scientific/performance claim.

## 2026-10-08 - Rebase Audit Follow-Ups Onto Current Main

- Rebase only `codex/glen-audit-followups-20261008` in its isolated managed
  worktree onto `51f31afacef0fc942f523aea16d56f32790f3dee`. Retain all 34 audit
  commits and both changelog histories; range-diff shows 32 unchanged patches
  and two changelog-only placement/context resolutions. No runtime conflict
  resolution or primary-main, `paper`, `output/` or historical-evidence edits.
- Preserve the exact original-byte acceptance and all immutable `6d8b4db7`
  receipts. Reset the current candidate's GUI, public/live-agent, visual, scroll
  and package gates to pending; rewritten commits do not inherit old verdicts.
  Fresh exact-SHA CI and non-publishing package checks remain required.
- The committed pre-rebase evidence HEAD `24bf5f4f` passes all 149 focused
  Python tests. Rebased `1d8774e4` plus this status-only diff also passes all 149,
  scoped `rustfmt --check` and whitespace checks on macOS. Lockfile, original
  report and historical receipts remain unchanged. Rust build/check/test stays
  exclusively on CI under the owner's restriction. No Claude, main merge,
  tag, release publication or scientific/performance acceptance.

## 2026-10-08 - Accept Fresh Public And Live-Agent Evidence

- Independently verify all 44 public artifacts at frozen runtime SHA `6d8b4db7`;
  retain unchanged receipt and labelled base-window JSON/SVG. Inspect the honest
  projection separately from unedited synthetic native captures and historical
  whole-map previews; no public-locus GUI or scientific approval is implied.
- Preserve the older-starter pilot's full-record mismatch. Repeat real-agent
  clarification and explicit-T requests from the fresh public starter, without
  automatic execution or credential inspection. Reviewed execution preserves
  both sources, and all four full ordered `Seq` records match both CI routes.
  Retain separate CLI-build and executed-live receipts with scoped LF/CRLF
  guards; runtime/package acceptance stays bound to `6d8b4db7`, not this ledger.

## 2026-10-08 - Accept The Frozen Native Contract And Scroll Cases

- At runtime candidate `6d8b4db7`, independently verify all 115 native artifact
  hashes, 18 focused Rust tests, eight ordinary Linux/X11 input steps and all
  three full oracle sequence records. Raw T-entry and reachable pair-button
  captures stay honest; the synthetic 20-base guard is not human-locus proof.
- Retain same-SHA native and scroll receipts without replacing older evidence.
  Verify all 25 scroll hashes and 24 deterministic viewport/content cases;
  add scoped LF/CRLF receipt tests. Full platform, public/live-agent and package
  acceptance remain separate from these dev-profile, non-timed checks.

## 2026-10-08 - Independently Verify The Retained Original Audit

- After approved access was restored, verify the unchanged `30f23aa4` archive's
  319,263,072-byte length, pinned archive/manifest digests, `zstd -t` and all
  721 safe regular-file members. Inspect bounded original project, raw image
  and Criterion records without executing historical binaries or altering them.
- Preserve a new integrity receipt and its scoped LF/CRLF checkout regression.
  This closes archive preservation, not source/profile authenticity, historical
  test re-execution, latency, package acceptance or human scientific approval.
  Runtime/package candidate `6d8b4db7` stays frozen independently of this ledger.

## 2026-10-08 - Preserve Reporter Handoff JSON In The Shared Shell

- The rebased `b13f2b65` Linux and Windows full suites reject the reporter
  handoff at JSON decoding (`key must be a string`). Quote all four generated
  operation payloads with the existing shared shell helper; do not change
  parsing grammar, allele validation or the review-first execution policy.
- Add a synthetic parser/executor regression for extraction, reference,
  alternate and temporary FASTA loading with spaces, apostrophes, quotes and
  backslashes. Keep this family in focused native CI before package dispatch.
  Local Rust execution remains prohibited; new-SHA remote acceptance is pending.

## 2026-10-08 - Reconcile The Audit Branch With Main

- Finish the owner's rebase onto `84cc8e16`, preserving all 29 audit commits,
  main's dbSNP/assembly checks, cDNA orientation and boundary-cache regressions.
  Resolve the GUI pair conflict with pure preflight followed by the existing
  rollback transaction; keep both regression families in focused native CI.
- Independently verify the approved 139,612-byte manifest, 721 safe unique
  paths, 11 supplied inventory hashes and unchanged retained report. Fetch only
  small metadata and stop the obsolete installer transfer on the train.
- Preserve pre-rebase verdicts under their original SHAs; require fresh CI and
  exact-candidate packages after the rebase. No local Rust build, large artifact
  transfer, main merge, publication or scientific acceptance is performed.

## 2026-10-08 - Supply The Visibility Regression's Wheel Phase

- Match the maintained scroll benchmark and GUI tests by setting the synthetic
  wheel event's required `TouchPhase::Move`. This repairs the focused test's
  `E0063` compile failure at `1f5610fd`, not its unexecuted visibility verdict.
- Keep the actual vertical-wheel, visible/enabled button and unchanged-state
  assertions intact. Remote Rust and native replay must pass at a new SHA;
  no local Rust build/check/test or product-input change is made.

## 2026-10-08 - Count The New 08.04 Agent Contract In The Catalog Regression

- Update the aggregate tutorial-agent regression for the five new 08.04 cases:
  five tutorials, 27 cases, eight declared and 15 parser-classified mutations.
  Keep all parser findings and review-first mutation checks unchanged.
- Linux and macOS CI at `62f7180b` fail only the outdated four-tutorial
  assertion in the 95-test workflow filter. The retained generator report
  independently confirms the new totals; Rust execution of this repair remains
  pending on CI, with no local Rust build/check/test.

## 2026-10-08 - Keep The Promoter Pair Action Vertically Reachable

- Put the existing reference/alternate pair button at the start of a dedicated
  action row. The wide parameter grid must not push it beyond the default
  promoter viewport's right edge; no engine or allele-choice behavior changes.
- Add a deterministic scroll-only visibility regression, retaining the native
  tutorial's enabled/visible and exact persisted-oracle requirements. Rust and
  native acceptance must run on CI; the `62f7180b` failure remains historical.

## 2026-10-08 - Retain The Native Audit's Hashed GUI Settings

- The `62f7180b` upload omitted its isolated hidden GUI-settings file even
  though the receipt hashed it. Retain hidden files only within the audit-owned
  evidence directory, never the runner's real home, and guard that upload scope.
- Verify the 91 available artifact hashes and retain the missing-file diagnosis.
  Native replay reaches explicit T but fails at pair-button visibility; this
  retention repair alone does not accept the GUI or the final candidate.

## 2026-10-08 - Import The Required 08.04 Tutorial Projections

- Import only the five companion projections checked by CI at `0cba2e9c`:
  catalog, manifest, generated hub/chapter and ledger. Preserve the three
  historical PATZ1 reports and their hashes without regeneration.
- Keep restored ledger Unicode and its final LF unchanged, and test real
  generated chapter/hub hashes in LF/CRLF checkouts with a negative control.
  Generator workflow success is not native input or human scientific approval.

## 2026-10-08 - Supply The Native Audit's X11 Keyboard Library

- The retained `0cba2e9c` startup panic identifies the missing dynamically
  loaded `libxkbcommon-x11` dependency. Install its development/runtime package
  in the opt-in native audit job and guard that wiring with a fast regression.
- All 50 retained artifact hashes, focused Rust filters and four generation
  checks are verified at that SHA. Native input replay remains unaccepted;
  no application workaround, local Rust build or historical evidence change.

## 2026-10-08 - Verify The Public VKORC1 Agent And Base Projection

- Independently verify all 44 public audit artifacts at `a1fb305a`, matching
  direct/shared-shell reports and the 1,089-bp inserts' sole C/T difference at
  position 588. The labelled base SVG is legible and is not a native screenshot.
- The matching CI-built macOS CLI exercises real allele clarification, then
  help-grounded `ask` suggestions. Reviewed execution preserves both source
  records and matches the CI insert records. Final-candidate, native GUI,
  package and human scientific acceptance remain separate and pending.

## 2026-10-08 - Preserve Unprivileged Native Replay Diagnostics

- Drop namespace-creation privilege before the native tutorial runner so its
  private projects belong to the Actions user, not root. Upload diagnostics
  before public reference preparation; do not mask the GUI's initial exit 101.
- The public CLI/shared-shell audit at `a1fb305a` passed separately. Native
  startup, screenshots and final-candidate acceptance remain pending.

## 2026-10-08 - Verify A Help-Grounded Synthetic Live-Agent Pilot

- The CI-built macOS dev CLI at `f99c44a1` ran three real Codex requests with
  the host's authorized login. The model asks for A/G/T clarification, then
  command syntax; after GENtle help, both proposed C/T commands parse and stay
  unexecuted until review. Bare-alternate refusal leaves saved bytes unchanged;
  reviewed commands preserve the source and create exactly one C/T difference.
- Document the help/review boundary and retain exact response/project hashes
  in the six-item checklist. This 20-base synthetic pilot does not close the
  public-locus, final-candidate package or human scientific acceptance gates.

## 2026-10-08 - Align The Public Audit With GENtle's RefSNP Endpoint

- The complete reference prepared successfully at `8d81f417`; the audit
  helper's obsolete `/beta/` endpoint then returned 404. Match the existing
  engine endpoint, guard that agreement and retain the response before costly
  preparation. No engine URL, biological operation or historical input changes.
- The corrected public endpoint returns rs9923231 with GRCh38 C and A/G/T;
  full candidate-bound workflow and live-agent acceptance still require CI.

## 2026-10-08 - Supply The Required 08.04 Use-Case Context

- The retained Linux diagnostic at `4de826d1` identifies a missing use-case
  context in the synthetic companion, not a runtime allele failure. Add two
  scoped teaching contexts and a fast metadata regression; keep manifest
  validation intact and all native/public/scientific acceptance pending.

## 2026-10-08 - Supply A Source-Bound Agent-Audit CLI From CI

- Add an opt-in macOS headless CLI build with source/lock/binary/toolchain and
  architecture receipts so final-candidate agent acceptance needs no local Rust
  build. CI never invokes a model, receives credentials or publishes a release.
- Keep real authentication and review-first execution on the authorized local
  host; a retained dev binary does not certify agent quality or native packages.

## 2026-10-08 - Keep Public C/T Visual Proof Separate From Native Captures

- Export a source/binary-bound base window only after the public input/parity
  audit passes. Highlight the sole C/T difference without modifying any native
  canvas or historical image; full raw sequence case and hashes remain in JSON.
- Seven public assertion/view and four synthetic/retention Python tests pass
  on macOS. Authored SVG coverage is not an executed public, native GUI,
  reporter-construct or human scientific acceptance verdict.

## 2026-10-08 - Retain Portable Native Audit Failure Logs

- Keep Rust test filters unchanged but replace colons in their CI log basenames
  so diagnostic artifacts can be downloaded on Windows as well as Unix.
- Expose bounded generation/replay failure excerpts and retain exit codes.
  Four helper/retention and 37 release-policy Python regressions pass on macOS;
  failed generation remains unaccepted and native replay still requires CI.

## 2026-10-08 - Prepare Public 08.04 Follow-Up Inputs In CI

- Add an explicitly opt-in, non-publishing public-data audit using GENtle's
  complete catalogue-bound reference preparation and existing allele/report
  operations. Preserve the exact public refSNP response, input manifests/hashes,
  read-only report parity, ambiguous refusal and explicit C/T insert evidence.
- Keep the raw reference cache off this local checkout and out of the uploaded
  evidence. Retain a public starter for later authenticated final-candidate
  agent acceptance; authored assertions do not establish a live pass, native
  public-locus GUI acceptance or scientific approval.

## 2026-10-08 - Verify Deterministic Scroll CPU Cases

- The opt-in Linux smoke at `d1bf3fd3` passed all 24 fixture/size/direction
  observations. Retain the exact dev-profile receipt and independently checked
  binary/input/log hashes in [new follow-up evidence](audits/glen_followups_20261008/README.md).
- This closes benchmark-case verification only. Native latency, performance
  regression thresholds and package acceptance remain distinct; the older
  audit is unchanged. Linux/Windows lib-test visibility errors are separately
  repaired and require their own new CI execution.

## 2026-10-08 - Add Non-Publishing Native 08.04 CI Replay

- Compile focused promoter-pair, feature-binding and semantic-policy regressions
  only in CI. Generate and check disposable projections without overwriting
  historical evidence, and retain the required projection delta for review.
- Replay ordinary native input under isolated X11, retaining raw screenshots,
  exact binary/source/lock receipts and a distinctly labelled synthetic
  base-level comparison. Two base-proof tests and all 37 release-policy tests
  pass locally; native execution remains pending and is not online acceptance.

## 2026-10-08 - Declare The Offline 08.04 Allele-Pair Guard

- Add an incomplete load-only starter, independent engine oracle and typed
  feature-bound GUI contract for explicit C/T pair materialization. The nearby
  provenance identifies the 20-base input as synthetic, not human VKORC1 DNA.
- Add five review-first shared-shell agent-parity cases to the online tutorial.
  A persisted-base regression requires exactly one C/T difference and unchanged
  source DNA. New input/chapter LF rules include fast LF/CRLF negative controls.
- Python harness plus scoped checkout checks pass 26/26 on macOS. Rust execution,
  generated projections and native replay remain CI-only and pending; no live
  agent, full online workflow or scientific acceptance is claimed.

## 2026-10-08 - Bind Promoter Tutorial Controls To Exact Subjects

- Add read-only GUI test rectangles for Promoter design, its explicit alternate
  base, paired materialization, scrolling and status. The closed tutorial
  vocabulary rejects lists or executable text in the allele field.
- Bind feature-tree navigation to the prepared feature's exact content and
  kind-group identity, not just a sequence label or first matching row. Missing
  and ambiguous bindings fail closed. Python harness regressions pass 25/25;
  Rust compilation and native input acceptance remain CI/external-only.

## 2026-10-08 - Keep Promoter Allele-Pair Refusal Atomic

- The 08.04 GUI pair action previously created its reference insert before an
  unspecified multiallelic alternate was refused. Run the same two shared
  engine operations inside the existing rollback boundary and publish GUI
  success only after both pass; no biological logic or single-allele CLI
  semantics are duplicated or changed.
- Add hand-crafted regressions for missing/invalid alternate refusal with
  unchanged project/history, plus explicit-T parity with direct engine results
  and exactly one C/T difference. These are synthetic adapter tests, not live
  VKORC1 or laboratory acceptance. Rust execution remains CI/external-only.

## 2026-10-08 - Add Real Wheel-Input CPU Benchmark Cases

- Extend the maintained GUI operations benchmark with real horizontal egui
  wheel input and a separately timed following frame at all four screen sizes.
  Fresh warmed inputs and window destruction stay outside each timed loop.
- Require untimed bidirectional viewport movement, unchanged sequence/annotation
  content and nonempty paint output. Emit source/content-bound observations;
  keep the authentic optional PATZ1 workload and older baselines unchanged.
- Add an opt-in, non-publishing CI smoke that prepares PATZ1 offline and retains
  all 24 observations, the executable, build logs, toolchain and lock/source
  receipts. This is authored coverage, not an executed or native-latency pass.
  Formatting and whitespace checks pass; no local Rust builds/tests were run.

## 2026-10-08 - Preserve Glen's Exact-Candidate Tutorial And GUI Audit

- Retain the owner-supplied [Linux/X11 audit](glen_tutorial_parity_gui_audit_20261008.md)
  unchanged, bound to `30f23aa4cb084694870a139714d0f0fef1726378` and the original
  report SHA-256. Record reported checkout/walkthrough passes (18/9), splicing
  protocol/renderer/root passes (10/9/108) and VKORC1 explicit-T parity without
  calling them new Codex runs or macOS/Windows acceptance.
- Add the owner-authorized [six-item evidence checklist](glen_audit_followups_20261008.md).
  Raw archive verification, typed 08.04 GUI/agent execution, live model planning,
  base-level visual proof, scroll benchmarking and .12 package-opt1 acceptance
  remain pending. Stripped development binaries and CPU proxy measurements do
  not close package, native-latency or scientific gates.
- No historical preview, fixture, dependency, release version or publication
  changes. Unrelated `paper` and `output/` remain untouched; Rust validation
  belongs to CI/external execution under the owner's no-local-build restriction.
- Exact report bytes verified against the supplied original; LF/CRLF checkout
  regressions, including the missing-attribute negative control, pass 21/21 on
  macOS. `git diff --check` passes; the raw audit bundle remains unverified.

## 2026-10-09 - Clarify Reverse Translation Versus Constrained Design

- Document the intentional separation of protein-to-DNA candidate generation
  from explicit synthetic-DNA constraint checking. Local codon/Tm preferences
  and preferred-codon diagnostics do not certify motif or hard GC compliance;
  the designer's shared validator owns only its requested output constraints.
- Mark the original Claude consultation prompt with the implemented slice
  commits and point to the active plan instead of treating its historical
  proposal as open work. Keep Glen's repair/new-slice acceptance pending and
  output validation distinct from unverified search provenance.
- Documentation only: no solver, adapter, metric, approval, tutorial fixture or
  release-gate change. Complete search can prove infeasibility; budget-stopped
  search without a feasible result remains unresolved. Rust execution remains
  deferred under the owner's no-local-build instruction.

## 2026-10-09 - Standalone Multi-Reference Specificity And Tutorial 04.09

- Add one-pair preparation/import/show/list with explicit 1-8 prepared references,
  required/optional status, no fallback or implicit resource installation, and
  caller-labelled intended mappings. Preparation writes a fresh non-executing
  handoff and pending process-manifest template, not a specificity verdict.
- Validate current pair/template, commands, policy, query files, retained output
  sizes/hashes, completeness and reference/annotation identities before atomic
  import. Keep genomic and transcriptome verdicts independent; missing, stale,
  partial/cancelled and optional-only evidence never becomes a vacuous pass.
- Retain immutable scientific-content summaries and child evidence; historical
  display performs no database probes. No panel-readiness attachment or scheduler.
  Expose shared shell/engine/MCP/scripting/workflow discovery and agent guidance;
  adapter execution/parity verification remains pending with Glen/CI.
- Add tutorial 04.09 explaining each feature and its biological motivation,
  learning requests, external execution checklist, verdicts, exact panel-selection
  history and non-claims. Register it in the grouped catalog with source/readability
  review only; no native GUI, real-data or inner-agent acceptance claimed.
- Author synthetic admission, manifest/hash/source/tail/policy, verdict matrix,
  LF/CRLF, save/reload, stale-index/annotation, atomic persistence and adapter
  regressions. Rust compilation/execution remains with Glen/CI, not locally run.
- Offline tutorial source checks pass 3/3 and checkout-policy tests pass 20/20;
  scoped Rust formatting and whitespace pass. The updated catalog/parity
  projections still require Rust-backed freshness checks at the frozen SHA.

## 2026-10-08 - Reference-Bound Primer Specificity and Plan Reconciliation

- Bind intended-target geometry to the original source reference, assembly and
  release, or an explicit exact target-reference mapping. Missing or incompatible
  binding is `not_assessed`; a chromosome alias is not an assembly mapping.
- Select panel specificity using hash-bound companion receipts independently
  for genomic and transcriptome evidence, not the newest timestamp or a legacy
  summary string. Complete re-finalization retains the replaced selection and
  its report snapshot; incomplete finalization cannot replace it.
- Hash the same retained BLAST bytes that are parsed, include annealing/tail
  interpretation in pair binding and recheck database/annotation identities on
  finalization and explicit readiness construction.
- Reconcile the historical specialist-window plan with the existing PCR
  Designer, transcript-panel forms and Primer3 preflight. Filtered views,
  general single-primer design and panel-wide multi-reference integration are
  not claimed implemented.
- Add synthetic binding, reference-selection/history, legacy and changed-tail
  regressions. Rust execution and Cargo check remain deferred to Glen/CI under
  the owner's no-local-build instruction; formatting/whitespace are checked.

## 2026-10-08 - Guard Mixed dbSNP Alleles And VKORC1 Pair Rollback

- Reconcile the full `91038fe0` review against clean `d8a2a1c1`: M1 reference
  and assembly checks, M2 lossless non-SNV SPDI and L1 reviewed alternate
  handoffs already landed in `f14255cb`. Do not duplicate those engine paths
  or treat prior source inspection as a fresh test pass.
- Complete M2's all-alleles boundary: check every retained raw SPDI
  deleted/inserted sequence before emitting SNV-only VCF fields. An indel
  excluded from normalized same-reference alternates must not permit partial
  SNP classification. Extend the existing synthetic fetch regression with
  mixed SNP/deletion and SNP/insertion cases, raw evidence equality and
  no-materialization assertions.
- Close the remaining M3 execution gap in this checkout: preserve shared
  preflight, then compose the two canonical allele operations under one write
  lock with the existing engine rollback helper. Publish GUI success/output
  names only after both succeed. No biology, command/schema, automatic
  approval, successful-pair undo granularity or external-file transaction is
  changed.
- Strengthen the preflight test with unchanged active-view assertions and add
  an inline hand-crafted late-refusal regression through the GUI's execution
  seam: restore project/history, retain existing redo, invalidate revisions,
  and retry with exact unsuffixed reference/alternate names and unchanged
  source. No real-locus fixture or scientific artifact is invented.
- Add `docs/vkorc1_allele_review_followup_20261008.md` with M1-M3/L1 evidence,
  focused commands and separate native C/T/raw-archive/package gates; update
  GUI and durable decisions. L2/L3 cosmetics remain out of scope.
  Rust tests and Cargo check stay with Glen/CI under the owner's instruction;
  no native GUI, real-reference or release acceptance is claimed.
- Local macOS formatting and whitespace pass. Python tutorial
  checkout/walkthrough checks run 29 cases: 26 pass, three explicit
  existing-binary replay skips. Session-close reports four OK, two routine
  warnings for nine intentional edited/new files and manual scope confirmation,
  no failures; the roadmap remains 400 lines. No Cargo build/test is run.

## 2026-10-08 - Reconcile Primer Backlog With Live Preflight

- Cross-check the older `6f5f2365` review against local `84cc8e16`, without
  fetching or inferring implementation from unrelated commit volume. Remove
  the stale architecture remaining-work bullet: the GUI already calls the
  shared Primer3 preflight and displays executable/version/progress status.
  A successful probe is not design-equivalence or specificity acceptance.
- Keep constraint/fixture parity and tiered multi-BLAST post-filtering open.
  Clarify that existing local pair/collection specificity selects one target
  per request, and that specialised RT/capture oligos and explicit or
  overlap-extension tails are not general single-primer/adapter design.
  Name the still-planned `primers view-*` contracts in the roadmap parking lot;
  no new primer feature or release gate is introduced.
- Inspect existing engine preflight success, native-about, failed-probe,
  missing-executable and default-executable tests, plus the shared-shell
  preflight regression. Do not claim they were run: Rust verification remains
  with Glen/CI. Changes are documentation only; no source, poster, tutorial,
  dependency or generated artifact is changed.

## 2026-10-08 - Bind Legacy Splicing Cache To Boundary Content

- Record Claude's independently reported macOS results at `30f23aa4`:
  protocol splicing 10 passed; renderer splicing 9 passed, 1 intentional manual
  FLNA smoke ignored; root splicing 108 passed. Claude did not run the full
  root suite or Cargo check. These results do not verify the later cDNA repair,
  this fallback-key follow-up, native fonts or Glen's live FLNA/2400-px gate.
- Confirm the remaining fallback cache-key omission at `58d88173`. Hash the
  complete ordered boundary records with existing length-prefixed helpers,
  including transcript identity, both positions, side/motif/pair/class,
  canonical flags and annotation. Valid engine-fingerprint handling, biological
  records, SVG output and the dense-matrix test remain unchanged.
- Add an inline hand-crafted regression for empty and malformed fingerprints:
  every marker field and boundary addition/removal changes the fallback key;
  identical views reuse the cached model, while an annotation-only edit refreshes
  both summary hover and motif details without mutating the original view.
- Rust execution stays with Glen/CI under the owner's latest instruction.
  Run `cargo test --locked --lib splicing_boundary_fallback_cache` and the
  broader splicing gates, then Cargo check at the final SHA. No new fixture
  files, dependencies, schema changes, acceptance or performance claims.
- Formatting and whitespace pass. Session-close reports four OK, two routine
  warnings for five intentional uncommitted files and manual scope confirmation,
  no failures; the roadmap remains 400 lines.

## 2026-10-08 - Correct Primer3 Preflight Implementation Status

- Recheck Claude's primer-design status review against `f14255cb`. Remove the
  stale GUI-preflight remaining-work bullet from the architecture document:
  `Probe Primer3` already calls the shared engine preflight and renders its
  diagnostic status. Record the GUI location and equivalent `primers preflight`
  route without claiming new native acceptance.
- General single-primer design, automatic tail/adapter selection, persisted
  filtered report views, tiered multi-reference specificity and deeper Primer3
  parity remain separate open work. Existing terminal-exon RT-pool design,
  supplied 5-prime tails and explicit specificity workflows are narrower
  implemented capabilities, not evidence that those broader gaps are closed.
- Documentation only; no biological results, readiness gates, command routes,
  release priorities, generated artifacts or private outputs change. Verify
  source call sites, whitespace and session-close hygiene; Rust execution and
  Cargo check remain deferred to Glen/CI under the owner's instruction.

## 2026-10-08 - Prevent Reversing Transcript-Oriented cDNA Twice

- Investigate the reported exon-skip phase regression against `30f23aa4`.
  Generated cDNA mRNA/exon features retained the source's active minus-strand
  qualifier despite forward local locations; re-derivation consequently
  reverse-complemented the already-oriented cDNA. The observed `LK` matches
  the reverse complement of the expected `TTTTAA` coding fragment (`F`).
- Keep local mRNA/exon/CDS `strand=+` and preserve the immediate source
  orientation as `source_strand` in the shared transcript producer. Do not
  change CDS selection, phase projection, translation tables, genomic products
  or the test's expected proteins.
- Strengthen the existing six-case exon-skip regression (both strands, three
  phases) with explicit local/source orientation and unchanged cDNA assertions.
  Replace the palindromic ordinary-transcript fixture with a hand-crafted
  asymmetric sequence, check no-CDS re-derivation, and add public-operation
  re-derivation after a JSON project round-trip on both source strands.
- Rust execution and Cargo check remain deferred to Glen/CI under the owner's
  latest instruction. Run `cargo test --locked -p GENtle --lib test_exon_skip`,
  `cargo test --locked -p GENtle --lib test_derive_transcript_sequences`, then
  `cargo check -q --locked` and the complete failed library gate at one SHA.
  Existing saved cDNAs with the old incorrect qualifiers are not migrated by
  this producer fix; regenerate affected derived records from their sources.
  No dependency, fixture file, schema, generated artifact or release change.
- Formatting, whitespace and independent codon arithmetic checks pass (not
  Rust execution). Session-close reports four OK, two routine warnings for the
  six intentional uncommitted files and manual scope confirmation, no failures.

## 2026-10-08 - Guard dbSNP Allele Follow-Up Evidence And Pair Preflight

- Record separate extracted-reference and requested/selected assembly-family
  checks on fetched dbSNP markers. Disclose fallback explicitly; missing,
  ambiguous or incomplete reference evidence stays unavailable. A matching base
  never upgrades an unverified assembly fallback into compatible coordinates;
  unavailable/mismatching checks block allele materialization. Legacy markers
  retain fresh reference validation without a retrospective assembly claim.
- Emit VCF allele qualifiers only for clean SNVs. Keep selected-placement SPDI
  JSON, including empty insertion/deletion strings and multi-base replacements,
  under `dbsnp_spdi`; non-SNV focal markers are not full variant intervals.
- Validate both GUI inserts through the existing pure engine helper before
  applying either. Validation refusal leaves no reference orphan or changed
  output names. Shared read-only handoffs use that validator to bind a unique
  loaded alternate explicitly; missing/ambiguous/invalid evidence produces a
  review-required command note. No new operation, schema or agent bypass.
- Add inline synthetic engine/fetch, reference-span, GUI retry and shared-shell
  handoff regressions. Update protocol, GUI and tutorials 08.04/08.05, preserving
  historical WIP artifact bytes and scientific/native acceptance boundaries.
  Rust tests/builds and Cargo check remain deferred to Glen/CI under the owner's
  no-local-build rule. No private reports, catalogs or dependencies are changed.
- Local macOS checks on `30f23aa4` plus this diff: formatting and whitespace
  pass; Python tutorial checkout/walkthrough tests report 26 passed and three
  expected external-replay skips. Session-close reports four OK, two warnings
  (intentional edits/unrelated untouched `outputs/`, and manual scope review),
  no failures; the roadmap stays at 400 lines.
- Deferred focused commands: `cargo test --locked --lib dbsnp_ -- --test-threads=1`,
  `cargo test --locked --lib materialize_variant_allele -- --test-threads=1`,
  `cargo test --locked --lib reporter_construct_handoff_ -- --test-threads=1`,
  `cargo test --locked --lib variant_followup_allele_pair_ -- --test-threads=1`,
  then `cargo check -q --locked`. No current-revision Rust, native GUI or real
  VKORC1 acceptance verdict is claimed.
- Changed code: `src/engine/analysis/feature_expert_ops.rs`,
  `src/engine/analysis/variant_promoter.rs`, `src/engine/ops/operation_handlers.rs`,
  `src/engine/ops/reporter_ops.rs`, `src/engine/tests.rs`,
  `src/main_area_dna/variant_followup.rs` and `src/main_area_dna/tests.rs`.
  Documentation: this changelog, `docs/decisions.md`, `docs/protocol.md`,
  `docs/gui.md`, `docs/roadmap.md`, and the two tutorial guides named above.

## 2026-10-08 - Address Splicing Presentation Review Follow-Ups

- From `a02ef777`, cache boundary summary labels/hovers, per-transcript motif
  rows and class counts in the existing validated content-keyed presentation.
  GUI and SVG share readable source-note text and one boundary/pair exception
  predicate; no Rust debug fields leak into summary hovers. Biological payloads,
  fingerprints, evidence classification and derivation order remain unchanged.
- Preserve compact legacy GUI lanes unless evaluated groups/badges need room.
  Explain badge `+N` and `?` consistently as extra exact-xref sources and loaded-
  evidence diagnostics, not automatic transcript ambiguity. Keep dense SVG
  matrix cells positive, bounded and nonoverlapping, including header borders;
  disclose sub-2-pixel compression without dropping source cells. Remove the
  obsolete test-only lane lookup; active shared row-table interaction tests stay.
- Add inline synthetic regressions for content-bound cache reuse/replacement,
  legacy spacing, actual GUI arc-label suppression, emitted dense-matrix
  geometry, canonical dinucleotides in noncanonical pairs, readable escaped
  hovers, arc collisions, long IDs, mixed strands and boundary-summary overflow.
  These are authored coverage, not executed acceptance. Rust tests/builds and
  Cargo check remain deferred to Glen/CI under the owner's no-local-build rule;
  live FLNA/native-font/native-platform and performance acceptance remain open.
- Deferred checks: `cargo test --locked -p gentle-protocol splicing`,
  `cargo test --locked -p gentle-render splicing`, root GUI splicing regressions
  (`cargo test --locked --lib splicing_ -- --test-threads=1`), then
  `cargo check -q --locked`. No private reports, downloaded fixtures, dependency
  updates, schema changes, generated artifacts or release claims are included.
- Formatting and whitespace checks pass. Session-close reports four OK, two
  warnings (intentional edits/unrelated untouched `outputs/`, and manual scope
  confirmation), no failures. The diff is limited to the supplied review.

## 2026-10-08 - Reconcile Glen's Historical TP73 CUT&RUN Comparison Branch

- Record `b8b73158` as merged in ancestry-only commit `4a8e81d` on
  `a02ef777`, leaving the tree unchanged. The 21 non-changelog outputs of
  `54c8924a` equal the already-integrated `c21298fb`; main's different
  changelog wording deliberately qualifies the uncorrected observations.
  `b8b73158` is patch-equivalent to `dcc1a2b9`. Preserve all later input,
  assembly, lane-validation, counting, layout and shared-geometry corrections
  rather than restoring obsolete report bytes or completeness claims.
- Prepare [the read-only Claude prompt](tp73_cutrun_promoter_comparison_claude_prompt.md)
  against the exact merged tree; Claude was not invoked. Local macOS arm64 /
  Python 3.14.7 passes 29 Python-only selection/comparison, SVG layout and
  retained-bundle integrity checks. Seven BigWig tests could not import
  `pyBigWig`; the source-binding/geometry groups (14 checks, including real-CLI
  execution) are deferred.
  No local Cargo execution, raw-data replay or native platform acceptance.
- Reproduce a scoped checkout risk: the retained candidate JSON lacks an
  LF policy, and Git's CRLF filter changes its receipt-bound SHA-256 from
  `dd467f4d...` to `f7a9be2c...`. The prompt requests LF/CRLF regression coverage,
  not hash normalization or scientific regeneration. Keep the documented
  stronger CUT&RUN receipt refresh with Glen and the original source inputs.
- No source, fixture, report, dependency, catalog, tag or release gate changes.
  The handoff only adds this prompt and updates session orientation; unrelated
  `paper` and `output/` remain untouched. No push or Claude consultation.
- Whitespace and session-close checks pass: four OK, two warnings, no failures.
  Warnings identify the intentional documentation/unrelated dirty files and
  the manual scope-fidelity reminder; the roadmap remains 400 lines.

## 2026-10-08 - Integrate Glen's VKORC1 Reporter WIP Conservatively

- Merge `40430f98` from `bot/vkorc1-promoter-reporter-wip-20261008`, retaining
  Glen's ancestry rather than cherry-picking over the newer CDS/splicing work.
  Preserve dbSNP alleles with the selected placement coordinates. Carry
  explicit `alternate_allele` through the engine, shell, GUI and inner-agent
  guidance; single-alternate and legacy payloads remain readable.
- Add integration guards for unambiguous A/C/G/T, reported membership,
  reference-distinct alternates and contradictory reference/alternate requests.
  Invalid selection creates no output. Quote GUI-generated Bash alternate
  arguments and test placement coherence, legacy JSON and invalid selections.
  These narrowly required repairs do not redesign reporter assembly.
- Update tutorial 08.04 and interface docs with the explicit genomic-forward
  T selection, online prerequisites and conservative materialization semantics.
  Retain Glen's JSON/SVG bytes as historical unverified WIP, add a provenance
  README and scoped LF/CRLF checksum regression, and reconcile stale status
  projections. Synthetic backbone, blunt-product choice, promoter-to-luc2
  orientation and circular topology still need independent verification;
  preview presence is not current-candidate, native or wet-lab acceptance.
- The requested detailed read-only Claude CLI review was attempted after
  integration, but returned no response after 23 minutes and was stopped.
  The integration is not Claude-reviewed; a detailed forwarding prompt is
  supplied for the owner. Real-data replay, native-platform checks and release
  gates remain pending; no remote push, tag or publication is performed.
- Local macOS verification on `a02ef777` plus the integration diff: 66 focused
  variant, seven dbSNP, three shared-shell materialization and three fresh
  catalog/manifest/agent-guidance tests pass. The latter shell regression checks
  both flag names, ambiguous refusal and exact selected-base provenance.
  Fifty Python checkout/walkthrough/acceptance tests pass with three expected
  skips, including retained-artifact LF/CRLF hashes. Locked offline Cargo
  check, formatting, Bash syntax and whitespace checks pass. The existing
  documentation binary also passes the 29-chapter tutorial check (two known
  stale human-review warnings); this is not a fresh CLI real-data replay.
  Session-close confirms scope/provenance and 400 roadmap lines; its dirty-tree
  warning describes the intentional pending merge, not unrelated user files.

## 2026-10-07 - Make Dense Splicing Views Readable Without Reordering Biology

- Apply Claude's reviewed FLNA plan on `b1c47ed6`, with fetched public base
  `04debbe0`. Reuse the landed exact UniProt evidence; add one pure protocol
  display layout, not a second matcher or serialized contract. Join by feature
  ID, group locally referenced/other evaluated/unevaluated transcripts, keep
  target first per group, and retain ambiguous/missing joins and orphan rows.
  Payload order, derivation order, fingerprint and all biological data stay
  unchanged; other isoform/RNA views deliberately retain payload order.
- Share half-open row bands between GUI painting, hover, selection and context
  menus. Retain egui's menu anchor across frames so intron actions do not lose
  their target after opening; the new interaction regression exposed this
  defect. Headers are inert. Show one exact-xref accession/review badge per lane,
  retaining full source provenance in hovers/JSON. Keep every boundary tick and
  exceptional marker; deduplicate only oriented motif-summary text. Replace
  repetitive exon/support words with collision-checked target IDs, shared
  matrices and hovers. SVG text stays at least 8 px; tests measure emitted
  text boxes and exon exclusions rather than merely counting fewer labels.
  Matrix backgrounds precede headers, and cell numbers must fit their own
  cells, preventing later backgrounds from silently covering accepted text.
- Record the scoped files, commands, public FLNA input/output hashes and
  remaining independent acceptance in
  [Glen's handoff](glen_flna_splicing_readability_handoff_20261007.md). The manual
  renderer smoke covers 36 transcripts, 103 unique exons and 1,858 retained
  boundary markers summarized in 146 rows; the 2400-px PNG was visually checked.
  Inputs came from an explicitly identified older CLI, not a fresh current-main
  executable. No downloaded fixture is committed; no native GUI, Windows,
  whole-workspace or release acceptance is claimed.
- Local macOS verification: eight protocol, five renderer and 107 serial root
  splicing tests pass, plus the separately invoked saved-FLNA renderer smoke.
  Locked offline Cargo check, formatting and whitespace checks pass. An
  intermediate parallel ATtRACT test failure passes serially but remains a
  separate synchronization investigation, not a fix claimed by this change.
## 2026-10-07 - Reconcile Documentation Lifecycles And Embedded Preview

- Rebase the isolated tutorial work onto local `main` at `b1c47ed6`; public
  `origin/main` remains `04debbe0`. Preserve both completed changes and the
  original checkout's unrelated outputs. No push, release or private report
  regeneration is included.
- Retire three completed implementation/review prompts, replace the historical
  tutorial-regeneration request with a compact reported acceptance record, and
  point the old gene-assay request to its dated result. Keep active sequence-
  design, TSS, latency and scientific/native acceptance handoffs unchanged.
- Refresh the embedded Reviewer Quickstart for `.12`, fresh independent
  offline states, current selection controls and PCR Designer. Reconcile the
  22 routines/23 templates, RNA, legacy intake and sequencing-confirmation
  plans with source; preserve their real residuals. The ROI-capture option is
  still inactive, not evidence of completed annotation-independent capture.
  Persisted primer filtered views remain proposals, not registered commands.
- Shorten the roadmap's orientation section and retain its detailed pending
  acceptance scope/CI decisions in the `.12` ledger without changing gates or
  relabelling historical results. Add the four-part retirement rule to the
  canonical architecture/maintenance docs. Record verified duplicate glossary
  descriptor identities as a separate protocol/backlog follow-up; leave the
  generated parity matrix and glossary unchanged.
- Add the no-build semantic status guard and seven deterministic regressions
  to the existing fast tutorial checkout suite, including actual LF/CRLF Git
  clones. These check documentation/source contracts, not workflow execution,
  GUI acceptance, biology, performance or current Rust compilation. No runtime
  logic, fixtures, dependency/catalog JSON or generated scientific output changes.
- Validation on macOS arm64: all 49 fast checkout tests pass, including the
  seven status guards and LF/CRLF regressions; 95 additional tutorial/evidence/
  release-policy tests pass with six explicit unconfigured-binary skips.
  The standalone status and visual checks pass (61 tutorial entries, 72 visual
  declarations, 77 inspected assets); whitespace is clean. Session-close reports
  four OK, two warnings (intentional dirty edits and manual scope confirmation),
  no failures. Rust tests/checks and native GUI/platform acceptance remain
  deferred under the owner's no-local-build policy. No runtime acceptance is
  inferred from these source/text checks.

## 2026-10-07 - Preserve Transcript CDS Identity Through Exon Skipping

- From `04debbe0`, fix the DeltaNp73beta investigation's shared-engine boundary:
  RefSeq transcript `NM_001126241.3` now binds its unlabeled CDS through the
  explicit variant-3 note, same gene, strand and exon geometry. Exact transcript
  IDs win; incompatible identities and ambiguous coding alternatives are not
  merged. Keep explicitly bound disjoint CDS fragments, and propagate ambiguity
  errors through transcript capture as well as derivation/planning.
- Replace exon-skip planning's locus-wide CDS union with the selected coding
  model; absent coding context is unknown rather than UTR-only. Materialization
  binds the original CDS before deletion, preserves frame/table context, warns
  about lost coding ends, and never replaces a known removed CDS with a new ORF.
  Saved genomic/cDNA products retain that projection; generated CDS phase is
  applied once, and partial products reference the source protein accession
  without claiming it as their own identity.
- Add a public-fixture shared-shell regression for full CDS 1,353 bp, terminal
  coding contribution 16 bp, retained coding fragment 1,337 bp and spliced cDNA
  1,571 bp. Add synthetic ambiguity/identity controls, explicit fragment ordering,
  both-strand codon-start projection and persistence, and the contrast between
  removed annotated CDS and genuinely unannotated ORF inference. Document the
  fixture's pinned bytes and public retrieval interval without regenerating it.
- Rust builds/tests/checks remain deliberately deferred to Glen/CI under the
  owner's no-local-build restriction; the existing executable and earlier
  arithmetic are not validation of this patch. Claude was not invoked, per
  owner instruction. No dependency, schema, tutorial/catalog, release gate,
  private output or unrelated submodule change is included.
- Deferred one-SHA commands: `cargo test --locked --lib test_tp73_dnp73beta`,
  `cargo test --locked --lib test_transcript_cds_resolution`,
  `cargo test --locked --lib exon_skip`, existing transcript/protein derivation
  and transcript-capture regressions, then `cargo check -q --locked`. Rebuild
  older stored plans before trusting their coding hints.
- Formatting and whitespace checks pass. Session-close reports four OK, two
  warnings (intentional/unrelated dirty files and manual scope confirmation),
  no failures. No native Windows check was run; source review is not platform
  acceptance. The phase-trim export repair is required for this projection's
  saved-product round-trip, not a separate optimization or feature.

## 2026-10-07 - Check Tutorial Visual Contracts Without Desktop Or Build Dependencies

- On isolated public-main base `04debbe0`, extend the existing tutorial checkout
  gate, not the Rust generator or a parallel visual registry. Derive coverage
  from canonical tutorial source/catalog/manifest and inspect generated pages
  by `chapter_id`, including chapters whose catalog points to a manual guide.
  Validate approved local paths, PNG headers, bounded SVG XML/dimensions,
  source metadata and exact step placement. Reference pages need no image quota.
- Preserve screenshot/figure distinctions and recorded historical revisions.
  Retained raw images, selected crops and semantic snapshots remain hash-bound;
  legacy date-only images stay explicitly non-authoritative. Refuse malformed
  bindings, remote image links, escaped paths and an unrelated same-named manual
  capture. Add a no-binary `--visuals-only` inventory and synthetic fail-first
  tests, plus real-asset LF/CRLF checks and scoped screenshot SVG/snapshot rules.
- This is the independently executable validation part of Glen's tutorial
  handoff. Its `d70bf25d` commit/branch could not be fetched from either configured
  repository; no claim is made that its 19 placements were forward-ported.
  Supply the patch or published ref before that separate semantic comparison.
  No new captures, scientific outputs, unrelated historical branches, Rust
  dependencies or release gates are introduced.
- Validation on macOS arm64: tutorial checkout/walkthrough/specialist tests
  pass with the existing `04debbe0` CLI/MCP binaries, and 45 GUI-acceptance/
  screenshot-provenance tests pass. The base-revision documentation binary
  confirms 61 catalog entries, 29 runtime chapters and unchanged generated
  outputs; retain the two existing stale human-review warnings. Structural
  inspection covers 72 declarations/77 assets, with a separate Pillow decode
  of 61 PNGs. Formatting and whitespace checks pass. Rust compilation remains
  deferred under the owner's no-local-build policy. Two chapters were rendered
  to offline HTML and their referenced images inspected; browser page inspection
  was blocked by local-file URL policy, not bypassed. No native GUI acceptance.

## 2026-10-06 - Teach Joint Synonymous Motif And GC Design In Tutorial 06.07

- From `cee1aef4`, add a human-readable, offline synthetic MFK walkthrough with
  one literal forbidden motif, CDS-wide GC and all seven sliding windows.
  Explain exact integer/coordinate facts, the global-only counterexample,
  separate real-digest approval, output/search verification boundaries, and
  same-session undo/redo rather than promising cross-process CLI history.
- Register the hand-written page in the canonical tutorial source/catalog and
  Help navigation, with Codex source review and pending human/native acceptance.
  Keep the 29-chapter generated manifest unchanged. The small teaching request
  has explicit synthetic provenance and recreation steps, not a natural-gene
  label or production thresholds. Link it from GUI/CLI docs.
- Add a literal independent four-word oracle, LF/CRLF semantic checks using
  real temporary Git checkouts, actual CLI tests under both strategies, and
  a shared-parser apply/undo/redo regression. Agent draft discovery now covers
  four tutorials and 22 cases; confirmation/undo safety remains unchanged.
  Actual CLI cases skip explicitly without a configured built binary, and
  authorize only synthetic test inputs when enabled, not learner approval.
- Local macOS arm64 verification on `cee1aef4` plus this tutorial diff: all
  25 source/actual-CLI/checkout checks pass without skips, as do 27 focused
  engine/MCP tests and the tutorial agent-contract regression. Catalog/manifest
  checks and the full 29-chapter tutorial check pass, retaining the two existing
  stale human-review warnings. Locked offline Cargo check, formatting and
  whitespace checks pass. Debug linking retains
  the previously observed large-unwind-table warning; no performance inference.
  Glen's exact-revision CLI/native review, screenshots, usefulness/performance
  and human scientific approval remain pending. No solver, production route,
  dependency, generated scientific artifact, release profile or `.12` gate
  changes; full-workspace and native Windows/Linux checks are unrun.
- Session-close reports four OK, two warnings and no failures: intentional
  tutorial edits plus the unrelated, untouched handoff deletion, and the manual
  plan-fidelity reminder. Changes stay within the requested executable tutorial,
  its registration/provenance, shared-command tests and documentation links.

## 2026-10-06 - Correct The Sequence-Design Persistence Test's JSON Comparison

- Keep the real project-byte serialization and reload, but compare the original
  and reloaded typed states through the same JSON conversion. The previous
  assertion mixed parsed decimal JSON with directly widened `f32` display
  settings, making unchanged values such as opacity `0.9` compare unequal.
- Preserve the exact submitted-preview, approval, receipt, container, lineage
  and target-origin assertions for both inline and loaded sequence targets.
  Production code, provenance policy, dependency locks and fixtures are unchanged.
  Local Rust builds/tests remain deferred to CI under the owner's restriction;
  source inspection identifies the assertion defect but is not an executed pass.

## 2026-10-06 - Require Exact UniProt Relations For Splicing Reference Evidence

- Starting from `afbef444`, implement the owner's exact-relevance clarification,
  not the attached proposal's broader dense-figure/grouping redesign. Add one
  default-safe transcript-reference record to the shared splicing matrix rows,
  keyed to lanes by feature ID. Reuse UniProt transcript normalization/matching
  and the strict stable Ensembl gene-ID parser. Gene names, labels, protein
  lengths, partial IDs and saved projections cannot establish relevance; absent
  exact relations remain `not_evaluated`. An exact gene-only relation can make
  an entry relevant, but not a transcript referenced. Unknown transcript identity
  and multi-gene scopes remain explicit rather than producing absence claims.
- Bind source entry/accession, review availability, exact relations and raw
  xref tuples to content hashes and the existing presentation fingerprint.
  GUI matrix hovers and SVG lane/matrix titles consume this shared evidence;
  keep geometry, ordering, existing routes, project state and scientific
  selection unchanged. Move the existing plain xref record into the shared
  protocol with the original engine re-export, without changing its wire shape.
- Add inline synthetic protocol, engine/shared-shell, SVG and GUI-cache tests
  for legacy availability, normalized matches, gene-only relations, false
  label/name/projection paths, missing IDs, ambiguity, deterministic ordering,
  read-only inspection and provenance/fingerprint changes. No public natural-gene
  data, catalogs, dependencies, new routes or online operations are introduced.
  Rust tests/builds/Cargo check and live FLNA acceptance remain deferred to
  Glen/CI under the existing no-local-build restriction; they are not claimed
  by static review. The broader readability work remains separate.

## 2026-10-06 - Add Explicit Sliding-Window GC To Synthetic Design

- Start the owner-authorized next slice after rebasing onto fetched `main`
  `afbef444`. Optional `gc_window` checks every full one-base-step window in the
  declared CDS, including frozen bases but not flanks/partial edges. Integer
  bounds, full-window coordinates/counts and distinct invalid/infeasible/
  unresolved/cancelled outcomes are shared across both solvers and fresh apply.
- Conflict direction uses the codon's overlapping bases, retaining all synonyms
  of direction-capable codons; whole-codon GC is not substituted at partial edges.
  Prefix counts and explicit work/row caps bound complete evaluations. Window
  algorithm/policy identities are explicit; omitted windows preserve legacy
  approvals. Rehashed invalid DNA/facts/coordinates are refused. Preserve main's
  unverified-preview wrapper, verified-output/unverified-search receipts and one
  outer derivation/undo boundary.
- Add independent literal synthetic oracles, joint motif/global/window checks,
  partial codons, frozen/invalid/empty geometry, budgets/cancellation and shared
  shell/CLI/MCP/discovery tests. Extend the CLI/GUI Shell/inner-agent walkthrough
  without a separate editor, route, dependency, generated catalog or natural-gene
  fixture. This remains outside `.12`; Claude review, Glen's independent verdict,
  native/platform, upstream compatibility and performance are not claimed.
- Repair the newly merged persistence regression test exposed by verification:
  compare both sides through persisted JSON text rather than widened in-memory
  `f32` values, and canonicalize only the unordered restriction-group map's
  serialized pairs. Every coordinate/name and the remaining full project state,
  approvals, metadata and origins remain checked; no production behavior changes.
  The corrected persistence test also passes ten separate process repetitions.
- Local macOS arm64 verification: core 23/23, protocol 5/5, engine/MCP 26/26,
  CLI 4/4 and LF/CRLF checkout 18/18 pass. Canonical parity-matrix check,
  locked offline Cargo check, formatting and whitespace checks pass. Debug links
  emit the large-unwind-table warning; no profile change or performance inference.
  Full workspace, native Windows/Linux, live GUI/Pi, MSRV and upstream comparison
  are unrun. The unrelated handoff deletion stays untouched; no push/tag/dispatch
  or `.12` acceptance follows.
- Session-close reports four OK, two warnings and no failures: intentional dirty
  files (including the unrelated deletion) and the manual plan-fidelity reminder.
  The sole extra change is the prerequisite persistence-test repair above.
- Rebase onto fetched `main` `9014f54e` preserves the exact UniProt work and
  reconciles the overlapping persistence-test repair. The test counts above
  describe `afbef444` plus this slice, not acceptance of the new splicing work.

## 2026-10-06 - Reconcile The Pre-GC Review Without Reimplementing The Slice

- Commit the preceding apply/provenance repair as `13377b12`, leaving the
  unrelated deleted handoff and private outputs untouched. Claude's additional
  review targeted `dc8c5252`; static inspection of `164b44ce` confirms the joint
  validator, GC conflict selection, integer bounds/extrema, output-dependent
  facts, policy identity and adapter discovery already implement its requirements.
  Record F-1 through F-8 against the actual paths in the existing design plan.
- Clarify the only missing admission diagnostic: an empty motif list without
  explicit GC bounds is invalid with
  `at_least_one_motif_or_explicit_gc_bounds_required`, not biological
  infeasibility. Preserve the motif cap, valid-input behavior, feasible
  report/approval bytes, algorithm IDs and schemas.
- Strengthen synthetic tests: malformed bounds and missing constraints under
  both strategies; exact motif-only, joint and GC-only budgets distinguishing
  full DNA length from the CDS GC pass; and honestly rehashed output/fact/policy
  tampering through both strategy-specific apply gates. Keep existing unrestricted
  eight/36-state oracles and cancellation/legacy tests, and correct the review's
  21-bp example in the handoff rather than weakening its empty-window test.
- No search algorithm, heuristics, dependency, adapters, fixtures, catalogs or
  private reports change. Formatting and whitespace checks pass; session-close
  reports four OK, two warnings, no failures. Warnings identify intentional and
  unrelated dirty files plus the manual scope-fidelity reminder.
  Rust builds/tests/checks and canonical parity execution remain
  deferred to Glen/CI under the owner's no-local-build restriction; prior GC
  results and static inspection are not acceptance of the new patch. The handoff
  lists the pure-core, protocol, root, CLI and parity commands at one frozen SHA.
  No push, dispatch, performance verdict or `.12` acceptance is implied.

## 2026-10-06 - Close Sequence-Design Apply Ownership And Metadata Gaps

- Reconcile Claude's `2f3a60f0` review on local `main` `164b44ce`, preserving
  the newer GC constraints, search algorithms, preview/approval bytes and
  default-false legacy receipt policy. Persist the unchanged submitted report
  inside a typed `unverified_portable_preview` wrapper, separate from output
  verification. Reject unknown receipt/wrapper fields and verified wrapper
  variants; historical unlabelled metadata remains unverified, without migration.
- Complete all fallible materialization and metadata serialization before state
  insertion. Remove the inner detached fork/commit; the outer apply owns
  journaling, undo, lineage and its named `Synthetic sequence design` singleton
  container. Host-level detached execution retains its stale-result gate.
  Inline DNA has `ImportedSynthetic` provenance; loaded DNA has `Derived`
  provenance with the original source edge, not an invented inline parent.
- Add four deterministic tests for unknown receipt fields, persisted JSON/reload
  counts and both origins, successful detached apply/undo/redo, and stale
  concurrent-edit/reopened-project rejection without leaking output or history.
  Extend existing exact-apply, forged two-edit and shell/GC provenance assertions
  for the named container and tagged preview. Keep synthetic inputs inline and
  documented; no dependencies, adapters, fixtures or private reports change.
- Formatting and whitespace checks pass. Rust builds, tests and Cargo check are
  deliberately unrun under the owner's no-local-build restriction; the earlier
  GC slice's results are not acceptance of this patch. The focused Glen/CI
  commands are in `docs/dna_sequence_optimization_plan.md`. Preserve unrelated
  `outputs/` and the pre-existing deleted internal-candidate handoff. The owner
  requested this scoped commit; no push, tag, dispatch, performance claim or
  `.12` acceptance is implied.

## 2026-10-06 - Add Reviewed CDS-Wide GC Constraints To Synthetic Design

- Implement the owner-approved GC slice after Claude's read-only review of
  `dc8c5252`, rebased early onto fetched `main` `2f3a60f0`. Optional inclusive
  basis-point bounds cover the complete declared CDS, including frozen bases,
  not flanks. Convert once to integer count bounds; separate malformed input,
  empty/unreachable counts, unresolved search and cancellation. Keep absent
  GC/output facts distinct from zero and preserve GC-absent serialized approvals.
- Both existing solvers, final validation and fresh apply use one motif/GC
  predicate. Conflict search branches over all synonyms of direction-capable
  codons, without assuming monotonic GC improvement; cursor-based DFS frames
  avoid quadratic copied branch lists. Bind GC policy, algorithm identity and
  rederived count facts to the reviewed proposal. Preserve main's verified-output
  versus unverified-search distinction and one outer apply/undo/provenance boundary.
- Add independent literal four/eight/36-state synthetic checks, exact integer
  endpoints, coupled constraints, cancellation and honestly rehashed invalid
  outputs/facts. Extend shared shell, direct CLI, confirmed MCP and inner-agent
  discoverability without a new route/editor. Document a synthetic MFK walkthrough
  in `docs/cli.md`, the existing design plan and shared interface/decision docs.
  No dependencies, profiles, workflows, natural-gene fixtures or generated
  catalogs change; this remains outside `.12` and is not DNA Chisel compatibility,
  biological suitability, performance or independent acceptance evidence.
- Necessary build prerequisite: repair `2f3a60f0`'s `DNAsequence::set_name` call
  from `Option<String>` to the required `String`, after the focused root build
  reproduced E0277. Correct two new test expectations: count apply's journal delta
  after the recorded preview, and use exact 25% GC for the coupled MEF parity
  fixture. The two pre-existing unrelated documentation deletions are untouched.
- Verification on patched `2f3a60f0`, Darwin 27 arm64, Rust/Cargo
  1.100.0-beta.1: all 43 focused Rust tests pass (17 core, three protocol,
  17 engine/shell/MCP, three CLI, three glossary/docs); 25 Python tests pass with
  three expected platform skips, including LF/CRLF checks. Canonical parity
  freshness, locked offline Cargo check, formatting and whitespace pass.
  Retain the known large `__eh_frame` linker warning. Session-close: four OK,
  two warnings, no failures, for intentional dirty work and manual scope review.
  Full workspace, native GUI/Windows/Linux/Pi, MSRV, script runtimes, upstream
  comparison and Glen's exact-candidate/usefulness/performance verdict are unrun.
  No commit, push, tag, dispatch or release acceptance is implied.

## 2026-10-06 - Separate Sequence-Design Validation From Search Claims

- Address Glen's 2026-10-05 `needs_fix` audit: source inspection confirms both
  reporting/provenance defects still exist at `dc8c5252`. Approval remains an
  exact content binding, not an authenticated search signature. Apply freshly
  validates output constraints/edits without rerunning optimization; receipts
  explicitly distinguish `output_constraints_verified=true` from
  `search_claims_verified=false`. Retain the unchanged approved preview only as
  `submitted_proposal`, with a search non-claim in receipt/CDS annotation and
  user-visible result. Legacy receipt fields default to no verification claim;
  historical metadata is not rewritten or certified.
- Materialize validated DNA without a nested public sequence-creation operation.
  The outer apply owns one journal/undo entry, one derived lineage node and one
  singleton container with the same operation ID. The public engine apply
  helper delegates to that shared operation rather than bypassing provenance.
- Add the valid but non-minimum two-edit MEF reproducer for both strategies,
  client-rehashed frozen-stop rejection, legacy receipt parsing, exact provenance
  counts, loaded-source edges, public-helper/shared-shell parity and full state
  undo/redo coverage. Preserve preview approval bytes, solver behavior, existing
  sources and unrelated `paper`/`output/` changes. Commit/push requested by the
  owner; no local builds/tests, tag or workflow dispatch. Independent repair
  acceptance remains pending; no `.12` gate or performance claim is added.
- Formatting and whitespace checks pass. Session-close: four OK, two warnings,
  no failures; warnings identify the intentional uncommitted patch plus
  unrelated dirty artifacts and the manual scope-fidelity reminder.

## 2026-10-05 - Add Explicit Bounded Conflict Search For Synthetic Inserts

- Continue the owner-requested sequence-design slices from integrated local
  `main` `d221aa1a`, keeping the default full-enumeration algorithm and old
  serialized approval basis. Add opt-in `search_strategy=conflict_directed`
  through the same typed preview/apply request, with a separately bound algorithm
  ID and policy. No Python/runtime dependency, profile change or GUI-only solver.
- Reuse complete admission and full-sequence validation. An explicit bounded
  DFS stack branches on current violations, including newly created conflicts,
  and performs sound edit-cost pruning; only completed traversal proves minimum
  edits/infeasibility. Budget interruption and cancellation retain conservative
  outcomes. Apply validates exact approved DNA without rerunning either search.
- Extend independent four/eight-state synthetic oracles, new-conflict and
  large-unrelated-space tests, legacy/default serialization, client-rehashed
  strategy/policy rejection, undo and shared shell/CLI/MCP confirmation parity.
  Document explicit inner-agent selection and renewed approval. Candidate-count
  reductions are not a runtime verdict, biological suitability or `.12` gate;
  Glen's first-slice audit and new-mode independent measurements remain pending.
- Local pre-commit verification on patched `d221aa1a`, Darwin 27 arm64,
  Rust/Cargo 1.100.0-beta.1: all 24 targeted Rust tests pass (11 core, one
  protocol, ten engine/shell/MCP, two CLI), plus 25 Python tests with three
  expected platform skips, locked default-feature Cargo check, formatting and
  whitespace checks. Retain the known large `__eh_frame` linker warning.
  Full workspace, native Windows/Linux/GUI/Pi, Rust 1.85 and upstream/runtime
  measurements are unrun. Session-close: four OK, two warnings, zero failures;
  dirty entries are intentional, with manual plan fidelity still a reminder.

## 2026-10-05 - Integrate Tutorial Path Repair With TSS Follow-Up

- Merge `gentle_rs_2_main` at `50d1b997` into the annotated TSS follow-up
  `0cea59f2`. Preserve both changelog records and the `.12` CI/package handoff;
  reconcile the roadmap summary without combining branch-specific verification
  into a merged-candidate verdict. Only documentation conflicts were resolved;
  no local builds/tests, push, tag or workflow dispatch.

## 2026-10-05 - Restore Annotated Anchor Extension And Unbound TSS Readiness

- Repair the optional tutorial 08.17 extension route in the shared engine:
  reuse annotated-region extraction instead of emitting bare bases. Preserve
  derived lineage, parent records, exact reference provenance and strand-aware
  extension; expose the existing core-annotation telemetry and warnings.
  Reverse anchors remap locations/local strands and CDS coordinates, retaining
  genomic intervals/strand separately. No parent tracks or analyses are copied.
- Keep a fully unbound nonempty introspection `any` expression unknown, rather
  than reporting an empty false disjunction. Preserve bound readiness and the
  existing semantics of deliberately empty `any`/`all` expressions; exercise
  nested expressions and the real TSS export shell/operation aliases.
- Correct the collection-export test's apostrophe to the XML-escaped spelling;
  rendered scale policy, curves, bounds, scores and receipts are unchanged.
  Extend the inline synthetic flank regression through plus/minus annotation,
  fresh approval and TSS materialization, without private fixtures or report
  regeneration. Verification against `fb9e6e00` plus these worktree edits:
  124 focused Rust tests and 18 LF/CRLF checkout tests passed on macOS; one
  opt-in sequence-view test remains ignored. Formatting, whitespace and locked
  offline cargo check passed. Session-close had no failures; uncommitted edits
  and the pre-existing `outputs/` directory were noted. No live TP73, native
  Windows/Linux or release acceptance is claimed.

## 2026-10-05 - Reject Rooted Tutorial Paths On Windows

- Reconcile the supplied `.12` preparation prompt against integrated local
  `main` `fb9e6e00`: the catalog-history fix and candidate/roadmap handoff are
  already present in `42867017` and `d1883dde`. Preserve their original
  verification and the corrected historical catalog diff; no catalog or
  scientific artifact is regenerated.
- Read the newer public CI run `37292637621` at `462b5ffe`. The unbound Python
  mock and twentieth TSS case are already repaired locally, but Windows exposes
  one remaining path-admission failure: `/tmp/request.json` is rooted without
  a drive prefix and is not `Path::is_absolute()`. Reject `has_root()` before
  file lookup; retain traversal, quoting, Windows-spelling, symlink and mutation
  guards. This affects only the non-executing tutorial validator.
- Extend the actual parser/validator regression for slash-rooted, UNC-like,
  backslash-rooted and drive-relative inputs across guide, template and learner
  payload bindings. Document the policy and latest CI evidence in the existing
  candidate-preparation handoff. Native Windows, package/container, GUI,
  scientific and performance acceptance remain pending. No push, tag, dispatch,
  release-profile change or adjacent sequence-design work is included.
- Verification on the patched tree based on `fb9e6e00`, Darwin 27 arm64,
  Rust/Cargo 1.100.0-beta.1: 11 agent-parity tests and all 93 serial
  workflow-example library tests pass (no ignored cases). Both catalog tests
  also pass individually and from a fresh full clone. The 28 Python checks
  have 25 passes and three expected platform skips. Locked Cargo check,
  formatting and whitespace checks pass; retain the non-blocking linker
  `__eh_frame` warning. This is not the full workspace/all-target CI gate.

## 2026-10-05 - Keep Edit-Menu History And Popup Cleanup Consistent

- Address the supplied review of the GUI follow-up committed as `7ff01d83`:
  show Edit-menu checkpoint counts from the same nonblocking live snapshot as
  Undo/Redo readiness, not the root status cache. A busy project reports
  unavailable history instead of stale counts. Keep the history limit in
  Operation History rather than formatting full operation summaries during
  menu paint; disabled-button hovers retain the background-job explanation.
- Skip popup-data writes for lineage rows without a stored context subject,
  preserve cleanup after closing a menu, and return immediately after opening
  a pool. Clicked-project/subject identity and existing setup routes are unchanged.
- Add inline synthetic regressions for stale-cache/live-count divergence,
  snapshot consistency through Undo, busy/job readiness and closed-popup cleanup.
  The original 54-test verification below predates integration. Native/hosted
  acceptance remains Glen's; full-suite/native CI remains pending. Poster outputs,
  `paper` and Cargo.lock are untouched; no push, tag or workflow dispatch.
- Post-merge verification at `462b5ffe848e53bd287545ded11154bb9bee0288`:
  58 focused default-feature library tests passed, including the new live-snapshot
  and popup-cleanup regressions plus two engine-history tests. Ran
  `cargo test --lib --locked --offline -j 1` with the palette/readiness/subject,
  lineage-context/artifact and engine-history filters, `--test-threads=2`.
  `cargo check -q --locked --offline -j 1`, `cargo fmt --all --check` and
  `git diff --check` passed. HEAD and tracked source remained unchanged through
  verification on Darwin 27 arm64, Rust `1.101.0-nightly (c1070d693 2026-09-28)`.
  Test linking retained the large `__eh_frame` compact-unwind warning. No native
  GUI/Windows checks, screenshots or external scientific probes were run.
- Source inspection confirms Undo/Redo checkpoints are skipped by engine serde
  and project rehydration uses `GentleEngine::from_state` with empty stacks;
  the existing recovery text describes current behavior.
  Session-close: 4 ok, 2 warn, 0 fail (intentional dirty/local artifacts and
  manual plan-fidelity reminder); the diff stays within the supplied GUI review.

## 2026-10-05 - Pin Independent Sequence-Design Audit And Preserve Review History

- Commit the bounded synthetic-insert implementation and rebase onto local
  `main` `560be14b`, preserving newer TSS/GUI changes and both agent guidance
  paths. Archive the original `7669ed1c` review verbatim with a historical
  status banner; retain one active owner-authorized implementation contract.
- Add a forwardable [Glen audit prompt](glen_sequence_design_handoff_20261005.md)
  pinned to implementation `85d23ddb`, covering independent small-space oracles,
  exact-approval safety, shared-interface replay and bounded timing/RSS samples.
  Require SHA/profile/input-bound findings and retained evidence returned to
  Steffen; do not substitute nearby tips, claim `.12` acceptance or publish.
- Separate earlier `022af181`'s 27 passing targeted Rust checks from incomplete
  post-rebase verification. Pure-core tests and patched-tree Cargo checks pass;
  the slow `86ce6580` root-test rebuild was explicitly interrupted under
  concurrent build pressure, with final focused/native tests handed to Glen.
- Record the inherited Python checkout-test `NameError` at line 528: one test
  fails in eight subcases, with three platform skips among 27 tests. Leave
  that unrelated repair out of this scope; do not describe its gate as green.

## 2026-10-05 - Preserve Unknown Spacers In Negative-Strand Exon Regression

- Correct the negative-strand genome-extraction test to expect the documented
  24 `N` spacers, not spaces. Production already inserts unknown bases and
  preserves them during reverse complementation; extraction behavior is unchanged.
- Pin both projected exon ranges and their reverse genomic order so spacer
  length and negative-strand orientation remain guarded. No local builds or
  tests run; execution remains for CI.

## 2026-10-05 - Prepare Internal .12 Gates Without Dispatching

- Verify Windows job `109794599955` in run `36686854112` at `a51bbc06` ran the
  unfiltered locked workspace suite under normal parallelism. Close only the
  historical forwarded-services JASPAR-lock recheck; keep the separate CertUtil
  SHA-1 warning and every current native/scientific/GUI gate open.
- Carry `.10`/`.11` acceptance into `.12` without changing published ledgers.
  Keep 25 deprecated ClawBio compatibility modes; retention/removal now remains
  an explicit `.12` owner decision rather than a passed removal deadline.
- Add `internal_12_candidate_preparation.md` with frozen-SHA build-only command
  templates, receipt/smoke/resource requirements, compatibility call sites and
  the rolling Ubuntu job inventory. The installer matrix already pins Ubuntu
  24.04; propose other pinning for approval, without modifying workflows.
- No push, dispatch, package/container build, benchmark, tag, upload or acceptance
  verdict was performed. Missing measurements/image bytes remain unavailable.

## 2026-10-05 - Guard Tutorial Review History And Checkout Failure Checks

- Verify the October 4 CI failure against `f523a757`: its catalog retained the
  graphic-based reason while the generator chose the same-date source JSON.
  The review reversed that diff; `19889dae` already fixes it. Preserve the
  catalog correction and human-review status rather than regenerating reports
  or claiming that a timestamp fallback caused that historical failure.
- Remove the latent mtime fallback for reviewed dependency dates. Failed/empty
  Git history is an explicit generation/check error. Preserve missing-graphic,
  newest UTC commit date and dependency-priority ordering; render relative
  paths even for absolute source inputs. Bind committed-catalog review age to
  the revision date, keeping live warnings current-date-based.
- Add synthetic Git/date/history regressions and LF/CRLF date-tie coverage.
  Fix the unbound checkout-test mock introduced by the earlier catalog check,
  retaining stop-on-first-failure assertions. Align agent-parity counts with
  the new twentieth TSS export case, without changing approval guards.
- On macOS, all 92 serial workflow-example tests, the independent catalog/
  history/age checks, 18 fast checkout tests and `cargo check -q --locked`
  pass. Give the age-only fixture a tracked synthetic workflow rather than
  relaxing the error. Both catalog checks pass in a fresh full clone of the
  repair. No full workspace suite, package, benchmark, GUI, native Windows/Linux
  rerun or publication is claimed. Private outputs, report hashes, retained
  screenshots and package recipes are unchanged.

## 2026-10-05 - Synchronize Promoter Tutorial Catalog Review Metadata

- Refresh tutorial 08.03's catalog stale-review reason and feedback route to
  match its committed source history and already-refreshed chapter/hub/ledger.
  Preserve the human-review date, stale status, screenshots and scientific
  artifacts; this is catalog projection drift, not a newline repair.
- Run `tutorial-catalog-check` before the long LF/CRLF tutorial replay in CI.
  Extend the checkout regression to require the catalog check and stop on its
  failure. No local builds or tests run; native CI validation remains pending.

## 2026-10-05 - Bound Native TSS Hover Detail And Export Validated Collections

- Add a disclosed default cap of 128 score-window hover titles per matrix lane
  and local strand, retaining strongest and sampled evaluated starts. Every
  curve point, validity band and scoring count remains unchanged. Readers lose
  position-specific coordinate/raw-score/footprint tooltips at unsampled starts;
  each SVG lane prints emitted/total/omitted counts. Existing paint/file-size
  limits stay in place. This cap is an explicit proposed presentation default,
  not new biological evidence or a raised export limit.
- Use one shared top-three raw-score start summary in the native side panel and
  SVG, within each matrix lane/displayed span only. Retain TSS offsets, local
  strands, real zero and raw signed scores; exclude unavailable values and do
  not rank factors or predict binding. Keep virtualized native TSS row heights
  consistent so the added summaries cannot shift adjacent row geometry.
- Extend the existing shared `ExportTssViewSvg`/`promoters tss-view-svg` contract
  with an exclusive collection target: `--collection ID OUTPUT_DIR`. Validate
  `GetTssCollection` membership before scoring; stage at most 32 ordered SVG
  pages, an HTML index and a typed `gentle.tss_view_svg_export.v1` receipt before
  publication to a new directory, with a 32 MiB total bundle budget. Preserve
  supplied per-window/per-lane scales, including report-declared scaling, with
  no new cross-window calibration. Receipts bind the exact request, validated
  collection, ordered page/view/sequence/attachment hashes, geometry and index.
  Existing single-window payloads and flags retain their semantics.
- Document a separately approved prepared-reference anchor extension to reach
  P1 alongside P2 in tutorial 08.17. Preserve the offline core and `missing_flanks`
  refusal; no new public sequence or implicit reference download is added.
  Explicitly distinguish inner Agent Assistant from explicit-state outer
  MCP/ClawBio/OpenClaw operation, including headless `applied=false` for GUI
  intents. The ClawBio descriptor extension remains separate and must approve
  the settled collection target, output directory and artifact-write contract.
- Preserve the already-landed span-scoring behavior; add deterministic tests
  for hover bounds/complete curves, within-lane summaries, ordered collection
  receipts, stale/over-limit/mixed-target refusals, staging cancellation, raw-path
  and late destination-change refusals, shell
  compatibility, tutorial guidance and prepared-reference flank restoration.
  No local builds, Rust/Python tests or live GUI acceptance run for this tranche;
  only formatting/static inspection and catalog generation are performed.
  Canonical catalog regeneration preserves main's matching 08.03 stale-review
  reason/feedback correction, without changing its review status or scientific artifacts;
  no generated chapter or retained report is rewritten.
  Cargo.lock, private outputs, screenshots, startup/DNA-feature latency paths,
  release gates and delegate implementation are untouched. Acceptance/benchmarking
  remain Glen's; no push, tag or workflow dispatch.

## 2026-10-05 - Handle Fallible ScreenCaptureKit Filter Construction

- Adapt native window capture to ScreenCaptureKit 11's fallible content-filter
  builder. Propagate configuration errors through the existing capture-failure
  path before requesting an image; preserve permission and same-process guards.
- No local builds, tests or screenshot captures run; macOS validation remains
  pending.

## 2026-10-04 - Clarify Object Context Menus, Palette And History

- Lead graph/table node context menus with the clicked item's identity,
  inspection and existing sequence/pool/saved-analysis viewers before bookkeeping.
  Add PCR setup bound to the clicked single DNA, never unrelated selection or
  an old workspace target; explain non-DNA/missing/busy inputs without guessing
  a template from a pool. Retain the clicked subject through popup pointer
  movement; reject shifted/missing rows or replaced projects rather than retarget
  an open menu. Make table node cells click-sensitive and give blank graph space
  inspection/import directions. Record object-first discovery in the decisions.
- Replace long palette result rows with compact action names and a separate
  scrollable purpose/prerequisite/recovery area, shared by hosted/native paths.
  Disabled rows remain inspectable, arrow selection stays visible, and a
  stationary pointer no longer overrides keyboard navigation. Search descriptions,
  action titles and shared command contracts remain unchanged.
- Align egui Edit-menu and palette Undo/Redo with current engine checkpoint counts
  and the existing background-job guard, including a fresh dispatch check.
  Explain empty session history, active jobs and unavailable project locks rather
  than advertising an action that cannot run.
- Clarify that TATA/cryptic screens and PCR/sequencing-confirmation launchers open
  setup or review, not automatic analysis. Add inline synthetic clicked-object,
  popup identity, history, stale dispatch, minimum-window, disabled-hover and
  keyboard regressions; refresh the GUI manual and bounded availability plan. Live native/hosted acceptance remains
  pending; this changes no biology, permissions, dependency or release gate.
- Historical implementation verification (before integration): 54 focused
  default-feature library tests passed for action
  readiness, subject selection, palette/history and lineage context/artifact
  routing; `cargo check -q --locked --offline -j 1`, `cargo fmt --all --check`
  and `git diff --check` passed. Tested patched baseline `564ea09` on Darwin 27 arm64,
  Rust `1.101.0-nightly (c1070d693 2026-09-28)`. Test linking emitted a large
  `__eh_frame` compact-unwind warning. No native GUI/Windows acceptance checks,
  screenshot captures or external scientific probes were run.
  This 54-test run predates integration at `7ff01d83`; it is historical evidence,
  not a test verdict for current main.
- Session-close: 4 ok, 2 warn, 0 fail (intentional dirty/unrelated artifacts and
  the manual plan-fidelity reminder). Scoped diff review matches the approved
  availability follow-up plus the owner's object-context discovery request;
  broader context-menu coverage remains next work, not completed acceptance.

## 2026-10-05 - Preview Synonymous Motif Removal For Synthetic Inserts

- Add the dependency-free, independently versioned private sequence-design core
  for explicit synthetic forward code-1 CDSs, preserving protein, literal
  start/stop, flanks and protected bases while removing finite IUPAC motifs.
- Add deterministic bounded full enumeration, full final validation, coupled
  edit oracle and explicit invalid/unsupported/feasible/unresolved/infeasible/
  cancelled outcomes. Incomplete search does not establish edit optimality.
- Add shared engine preview/exact-approval operations, shell/direct CLI, MCP-op
  reachability and inner-agent capability/guidance. Application rechecks hashes,
  current mapping and protection without rerunning search, retains a receipt
  and creates one undoable source-linked derivation without stale annotations.
- Keep GC, broader DNA Chisel specifications, dedicated GUI and performance/
  independent biological acceptance deferred, outside the `.12` release gate.
- Rebase onto local `main` `564ea09b`, retaining its dependency/Help update and
  both changelog entries. On macOS, 7 core, 6 engine/MCP, 1 CLI, 2 glossary,
  6 MCP surface, 1 parity-matrix and 4 version checks passed, plus default/test
  compilation, formatting, whitespace and 27 Python checks (3 platform skips).
  Add re-hashed oversized-preview admission controls; native GUI/Pi/Windows,
  full-workspace tests and independent acceptance remain unclaimed.

## 2026-10-02 - Separate Historical Baselines From Current Replay

- Refresh the generated 08.03 chapter, tutorial hub and generation ledger after
  the merged source review changed its stale-review metadata, outer-wrapper
  evidence and feedback route. Preserve the three historical panel baselines;
  this removes the macOS/Windows tutorial-drift failure without regenerating
  their version-bound bytes.
- Integrate Glen's `e462de1f` by fast-forward and record his Rust 1.96.1
  exact-commit LF/CRLF replay and 17/17 checkout-regression results in the `.12`
  ledger and roadmap. Integration review confirmed the scoped diff and raw
  hashes; no local builds or tests were run. Native macOS/Windows Actions and
  package acceptance remain pending.
- Keep the three synthetic transcript-panel tutorial reports' original `.11`
  provenance and unchanged bytes/checksums. A package-version bump alone no
  longer requires regenerating historical reference results.
- Replace current-version assertions for retained files with schema,
  generator-identity and raw-hash validation. Replay still requires the running
  binary's version/source revision and compares all result data except two
  explicitly scoped generator fields. Validate both original hashes before
  comparing the three corresponding generation-ledger entries; unrelated
  provenance, input hashes, result fields and ledger content stay guarded.
- Stop overwriting the generator revision during retained-output copying.
  Pin the baseline files to LF and add checkout negative controls plus focused
  malformed-provenance, stale-generator, changed-result and corrupt-hash tests.
- Update the release checklist, architecture/testing contract, `.12` status
  and Glen handoff. These supersede the mandatory-regeneration handoff below.
  No local builds or tests run; current replay and platform acceptance remain
  pending, rather than being inferred from the policy change.

## 2026-10-02 - Integrate Glen's Tutorial Review With Portability Repairs

- Integrate the 34-commit tutorial review through `ae21fc05` while preserving
  the `.12` version and `package-opt1` rollover. Historical Linux GUI evidence
  does not certify the merged candidate or Windows/macOS acceptance.
- Pin four new checksum-bound TP53/TP73 text artifacts to LF and add a checkout
  regression with an unprotected CRLF negative control. Preserve artifact bytes
  and recorded hashes.
- Keep promoter-manifest entries relative to the manifest directory, with no
  fallback to unrelated current-directory files. Correct the canonical example
  and its replay adapter together; add operation-level missing-file and path
  regressions, and document the shared contract.
- Remove three surplus README trailing blank lines. No local builds or tests
  run; the `.12` report-regeneration blocker remains open for Glen.
- Add the post-integration Glen prompt with the exact merged SHA, three stale
  reports, safe regeneration procedure and pending gates. Its later
  [recorded result](internal_12_tutorial_baseline_acceptance.md) supersedes the
  request, not pending native/package acceptance.

## 2026-10-01 - Prepare `v0.1.0-internal.12` And Stage Package Optimization

- Record the owner-confirmed `.11` publication at `a51bbc06`: native installer
  run `36714939304`, container publication `36714939309` and push CI
  `36686854112` passed. Preserve its tags, `-dev` assets, receipts and historical
  failure ledger; do not promote pending GUI/scientific acceptance to passed.
- Advance the workspace version and its seven local lockfile entries to `.12`,
  without dependency updates. Synchronize README, roadmap and release-note
  draft/index with the published baseline and the new development candidate.
- Introduce `package-opt1` for native/container compilation and staging:
  opt-level 1, all LTO off, 256 codegen units, assertions/overflow checks on,
  panic unwinding, no stripping, incremental state or debug information. Keep
  local dev, audit profiles, one-job limits, five native/three headless binaries
  and unoptimized helper installations unchanged; JS/Lua remain excluded.
- Bind the explicit Cargo recipe into receipts and archive names, reject old
  or mismatched candidates before packaging, and expand source/policy guards.
  Update DEC-039 and the latency plan: Glen compares same-SHA packaged profiles;
  neither build success nor the historical benchmark ladder proves a speedup.
- No local tests, package builds or benchmarks run. Version-bound tutorial
  regeneration requires the separately requested focused generator rebuild;
  until that is completed, the three retained `.11` reports will fail the fast
  tutorial-version guard. Do not push this preparation as a CI-ready rollover.
  Locked offline Cargo metadata, Python/TOML/YAML syntax and whitespace checks
  passed; these are not substitutes for execution tests or native packaging.

## 2026-10-01 - Review Tutorial Interfaces And Agent Roles

- Review tutorial 08.03 with native three-to-two promoter-collapse and
  two-candidate evidence-matrix captures. Teach that an mRNA launch seeds a
  one-transcript filter, record the still-blocked native TFBS actions, and fix
  fresh direct-workflow manifest resolution so all six just-written artifacts
  are reported present instead of being looked up below `artifacts/artifacts`.

- Review tutorial 08.01 with exact native setup captures and direct/outer-agent
  artifact parity. Record the whole-sequence GUI stack overflow instead of
  presenting headless success as GUI acceptance, and frame the 46 bp fixture
  with 25 bp smoothing as deterministic software evidence rather than TF
  binding, motif-equivalence or co-occupancy evidence.

- Review tutorial 01.01 against current Agent Assistant, MCP and ClawBio
  contracts. Distinguish the live-project inner agent, explicit-state outer
  agents and repository coding agents; add a retained publication-safe GUI
  capture and explain screenshot consent as a separate provider disclosure.
- Document the outer-agent artifact/receipt expectation and delegated mutation
  proposal boundary without claiming current-HEAD GUI or model acceptance.
- Review tutorial 01.03 as an outer-agent/MCP transport lesson. Add bounded
  inner- and outer-agent prompts, separate shared capability reachability from
  MCP evidence, and explain why protocol bytes and receipts—not a terminal
  screenshot—are the informative acceptance artifacts.
- Generate one explicit outer-agent replay contract for every executable
  tutorial chapter. Bind it to the chapter's canonical workflow and disposable
  state, require structured artifacts/receipts, distinguish direct wrapper use
  from approval-bound conversational delegation, and never imply access to an
  unsaved GUI project.
- Keep an explicit source-level opt-out for chapters whose editorial review is
  unresolved; tutorial 01.02 remains skipped rather than receiving misleading
  agent prose from the common generator.
- Correct tutorial 02.02 to the actual 46 nt / `0..46` fixture span, add native
  screenshots for the configured TFBS panel and populated RE/TFBS inspectors,
  and distinguish review-first inner-agent help from explicit-state outer
  replay. Record the twice-reproduced GUI score-track stack overflow as a
  blocker instead of presenting the headless workflow pass as GUI acceptance.
- Refresh tutorial 02.01 without duplicating its retained GUI-acceptance
  captures: each inner-agent prompt now binds the exact input/output IDs,
  lineage expectation and approval boundary, while catalog metadata names the
  existing GUI, CLI/shared-shell and explicit-state outer-agent surfaces.
- Register all nine legacy screenshots used by tutorial 02.03, retain them as
  useful TP73/GRCh38 orientation evidence while stating their missing
  exact-binary provenance, and add an explicit outer-agent workflow request
  with network, genome-cache and approval boundaries.
- Keep tutorial 02.04 as the executable online companion to 02.03 rather than
  duplicating its screenshots. Bind inner-agent proposals to the public
  accession, Ensembl catalog/cache boundary, exact dotplot parameters and
  review-before-mutation contract; reserve structured artifacts and the
  reproducibility receipt as the online execution evidence.
- Give generated outer-agent requests for online tutorials a 7200-second
  wrapper budget so reference-cache preparation cannot be cut off by the old
  300-second offline default.
- Review tutorial 02.05 with the exact synthetic 120 bp fixture. Retain native
  Location and Create previews bound to the display revision, GUI binary and
  fixture hashes; describe inner proposals and explicit-state outer replay
  without claiming full Apply/Undo/Redo GUI acceptance.
- Review tutorial 03.01 against its typed GUI-acceptance package. Replace
  generic inner-agent prose with exact load/digest proposals, make `frag_1`
  and `frag_2` plus their pool/lineage the checkpoint, and distinguish the
  deterministic in-silico digest from physical digest or gel validation.
- Reframe tutorial 03.03 as overlap preflight plus concatenation preview. Bind
  inner-agent proposals to exact 320 bp inputs and the 20 bp shared span, state
  that current outputs are 640 bp with duplicated overlap rather than a 620 bp
  Gibson product, and separate outer workflow preparation from macro-preflight
  evidence.
- Review tutorial 03.05 as the full destination-first Gibson exercise. Correct
  the six-section checklist, add exact review-before-apply inner/outer prompts,
  and register the useful legacy lineage screenshot while stating that it
  predates current exact-binary GUI evidence.
- Review tutorial 03.07 as the semantic lane-order layer after Gibson apply.
  Embed the deterministic arrangement-gel SVG, explain why it is stronger than
  a dialog screenshot, and bind inner/outer agents to exact arrangement IDs,
  lane order, disposable state and separately approved file export.
- Review tutorial 03.08 as the physical projection layer. Embed the canonical
  isometric rack SVG and bind agents to the exact rack, arrangement, occupied
  positions, template and output path while separating digital placement from
  real tube occupancy, fabrication fitness and print safety.
- Review tutorial 04.01 without replacing its current typed GUI-acceptance
  evidence. State that outer agents cannot inherit the unsaved map selection
  and that the canonical workflow prepares only the starter sequence and
  backend; require a separately reviewed `DesignPrimerPairs` payload and a
  persisted report before treating outer replay as design evidence.
- Review tutorial 04.02 against both retained primer-design reports. Replace
  generic inner-agent prompts with exact, separately approved ROI/window,
  design, inspection and export requests; preserve the second report's real
  homopolymer/secondary-structure advisory and avoid claiming GUI screenshot,
  genome-wide specificity or wet-lab acceptance from local ranking.
- Repair tutorial 04.03's fastest path: the compact 800-base PCR extract has
  no TP73 transcript lanes, while retained `simple_pcr_source_locus` supports
  the verified feature-3 / `NM_005427.4` junction-only seed with 15
  transcripts and 18 unique exons. Replace shell placeholders with discovered
  ids and bind inner/outer agents to seed review before design or export.
- Reframe tutorial 04.04 as an offline registry/filter/formatting lesson, not
  proof of target identity or cloning readiness. Record the real `g1`/`g3`
  pass and `g2` U6-terminator failure, explain why `passed_only` reads the
  source-set filter report, and bind each mutating agent step separately.
- Review tutorial 04.05 against its retained CSV and protocol-text bytes.
  Require agents to expose registry mutation and both file writes separately,
  verify the shared guide/set/template/oligo values, and label the outputs as
  review artifacts rather than ordering approval or a validated laboratory
  SOP.
- Review legacy tutorial 04.06 as a synthetic CLI regression course rather
  than human PATZ1 biology. Correct its two-versus-three panel wording and
  replace eleven generic agent prompts with separate fixture, panel, compose,
  export and external-specificity approvals while retaining the three exact
  report artifacts as its evidence.
- Review tutorial 04.07 with its dedicated real-binary replay. Add copyable
  inner/outer-agent prompts for RT-pool geometry, missing JUC-threshold
  provenance and the normalize/plan/execute approval sequence; keep external
  specificity, vendor submission and wet-lab work outside those approvals.
- Review tutorial 05.01 against the prepared LocalProject fixture. Bind agents
  to the gene rather than duplicate CDS occurrence of plus-strand `etpC`, the
  exact `AB011549.2` coordinates and shared cache, and the 877-to-1127 bp
  strand-aware 5-prime extension with its lineage edge.
- Repair tutorial 05.02's status/prepare ordering. Require a read-only
  Ensembl-116 source and effective-cache preflight before network/disk approval,
  document that `data/genomes` resolves to `assets/data/genomes` for the asset
  catalog, replace the broken `/release-116/vertebrates/` human and mouse source
  URLs with Ensembl's published release tree, and keep current acceptance
  explicitly offline/`skipped_online`.
- Review tutorial 05.03 without hiding its large online prerequisite. Bind TP63
  to `ENSG00000073282` and its Ensembl-116 chromosome/strand/coordinate row,
  explain the strand-aware 5-prime/3-prime coordinate changes and final 270025
  bp anchor, split status, extraction and ordered extension proposals for the
  inner agent, and retain an exact workflow/digest boundary for outer replay.
- Review tutorial 06.01 against the live native Protein Evidence window and
  current shared-shell routes. Add a hash-bound pre-fetch orientation capture,
  identify the nominal protein as BRAF-201 rather than TP73, add copyable
  inner/outer-agent boundaries, and record the correctly targeted Ensembl
  provider failure plus unstable CLI path without claiming downstream success.
  A separate mistargeted generic-fetch smoke exposed a default-worker stack
  overflow; give the sequence-ingress worker the same explicit 16 MiB stack
  used by other heavy engine workers and retain both real GUI evidence states.
- Review tutorial 06.02 against the local TP73 project, native Protein Expert
  and shared shell. Bind the unfiltered 15-row view and the filtered
  `NM_005427.4` 636-aa result, expose missing-CDS ORF inference instead of
  presenting it as curated protein truth, repair the incomplete CLI examples,
  and add bounded inner/outer-agent requests plus two exact GUI captures.
  Prefer gene metadata from the transcript features actually present in the
  expert lanes, preventing unrelated locus annotations from supplying the
  Protein Expert title. Keep the headless native save-dialog result explicitly
  unaccepted while recording the successful 1200×880 shared-shell SVG export.
- Review tutorial 06.03 without conflating its skipped online preparation with
  local panel acceptance. Reuse the retained Ensembl-116 TP53 source to verify
  strict 7/7 transcript/protein mapping, open the native Isoform Expert and add
  two exact GUI captures. Regenerate the canonical architecture SVG with the
  current 1400-pixel renderer, preserving exon-family colour links between
  coordinate-true transcript geometry and isoform-local protein products.
  Replace generic inner-agent prose with cache-aware, separately approved
  prepare/extract/import/export boundaries and keep outer replay bound to an
  explicit disposable state, artifacts and receipt.
- Review tutorial 06.04 through a live P04637 fetch and a bounded,
  provenance-bound GRCh38/Ensembl-116 TP53 locus while Ensembl's sequence REST
  endpoint returned HTTP 500. Retain two native GUI captures plus the exact
  mapping and coding-DNA read-backs: six mapped transcripts, 16 explicit
  missing-transcript warnings and one exon-11 DNA-binding match spanning amino
  acids 368-387 and 60 genomic bases. Replace generic inner-agent prompts with
  network/cache/mutation approvals and honest partial-coverage boundaries.
  Preserve every valid IUPAC ambiguity code during complement operations so an
  N-only geometry fixture yields visible `N` bases rather than spaces; keep
  such placeholder DNA explicitly non-interpretable.
- Repair and review tutorial 06.05 against the fully prepared Ensembl-116 TP73
  locus. Replace the biologically wrong TP63 accession `Q9H3D4` with reviewed
  TP73 `O15350`, remove the retired hard-coded Ensembl protein dependency, and
  require full exon/CDS annotation. Fix transcript accounting to intersect
  genomic exons with the already mapped genomic CDS ranges instead of
  transcript-local coordinates; all ten reviewed rows now satisfy
  `translated_nt / 3 = derived_aa`. Retain native audit/parity captures and a
  compact evidence bundle: six real protein-length mismatches, four rows
  limited by Ensembl REST HTTP-500 missing evidence, and zero direct-vs-composed
  divergences. Keep the maintainer-email text explicitly local and unsent, and
  bind inner/outer agents to identity, evidence and approval boundaries.
- Review tutorial 06.06 through its complete offline PATZ1 fixture and native
  Splicing Expert. Retain Evidence- and Locus-figure captures that expose the
  deliberate GRCh37 mismatch, three negative-strand transcript models, four
  projected synthetic tracks, two occupancy groups, one TP73 motif track and
  two probe-effect rows. Replace generic inner-agent prompts with evidence-
  specific checks, keep the outer agent on a disposable canonical-workflow
  replay, and state explicitly that neither route converts synthetic layers
  into experimental PATZ1 regulation.
- Review tutorial 07.01 through all five RNA-read batch routes and the native
  mapping workspace. Retain two small TP53 acceptance captures showing six
  aligned target-assigned fragments alongside zero seed-passed, complete and
  direct-transition reads. Clarify that `selection=all`, target assignment,
  molecule completeness and junction evidence are separate claims; bind the
  inner agent to the selected persisted report and the outer agent to an
  explicit state, sorted file/report manifest, approvals and structured
  receipts while the one-shot batch-manifest operation remains absent.
- Repair and review tutorial 07.02 against a cached Ensembl-116 TP53 extraction
  and the committed 10,000-read fixture. Bind the report to mRNA feature `1`
  instead of the gene row at feature `0`, restoring native GUI report access.
  Reframe the chapter as an explicit local-annotation boundary: TP53 matches,
  TP63/TP73 remain missing, no additional sparse lanes are added, 11 reads pass
  phase 1 and none are aligned. Retain two native captures and require inner and
  outer agents to preserve cache/network approval, feature identity,
  requested-versus-matched genes and phase-1-only nonclaims.

## 2026-09-30 - Teach PATZ1 Primer Panels As Candidate Isoform Markers

- Rework tutorial 04.08 as "Find Primer-Pair Markers for PATZ1 Isoforms",
  retaining the interrupted draft's outcome-first orientation. Make G1-G3 the
  core exercise and separate optional study planning, readiness and dossier
  export. Explain cDNA classes, matrix cells and the retained seven-pair,
  13-class result with nine unresolved class pairs; do not imply a five-pair
  budget, UniProt prioritization or differential-expression evidence.
- Add current GUI controls, matched CLI routes and review-only agent prompts.
  Remove the inapplicable endpoint/isoform-end-matrix feasibility command from
  the SYBR workflow. Distinguish Primer3 availability from biological feasibility
  and an exploratory panel from the separately pending study.
- Register the six existing, hash-bound G1-G6 teaching views in discovery
  metadata without changing evidence bytes. Correct the stale screenshot-pending
  statement and explicitly describe G6 as pre-export controls, not a completed
  export. Refresh Codex source-review metadata, not human scientific approval.
- Extend source guards for title/catalog/graphic consistency and the unsupported
  command. No local builds, tests, GUI replay or agent invocation run; current
  execution acceptance remains with CI and Glen.
## 2026-09-30 - Scope Native TSS Export Scoring To The Requested Span

- Start from `da942858` on `gentle_rs_2_main`. `promoters tss-view-svg`
  now passes the requested span to the shared InlineSequence scorer instead
  of scoring the full window and only clipping the plot. Evaluate complete
  footprints within the span, on both strands; exclude boundary-crossing
  footprints without padding. Preserve zero/unavailable masks and local to
  genomic coordinate projection, including negative genomic strands.
- Keep admission bound to the full annotated window (50,000 bp and 1,000,000
  matrix/base combinations). Bind both the full sequence and scored-span
  digest, coordinates, matrix identity and cache identity. Counts retain their
  evaluated/possible strand-window meaning, including empty or ambiguous spans.
- Native GUI/report export remains presentation-only. Its original counts,
  calibration and scales differ deliberately from a freshly scored subspan;
  empirical quantiles now refer to that subspan. Document this distinction in
  CLI, GUI, protocol, agent guidance, tutorial 08.17 and Glen's handoff.
- Add deterministic regressions for actual target-scan steps, both strands,
  zero versus missing scores, short/invalid spans, identity and admission,
  coordinate-aware selection and the real TP73 proximal counts. Preserve the
  existing P1 missing-flanks refusal. The tutorial remains unreviewed in the
  unchanged review manifest; no catalog metadata or screenshot status changes.
- **Not run, by request:** local builds, Cargo check, Rust/Python tests,
  tutorial replay, native GUI checks and benchmarks. Formatting and whitespace
  inspection only; this is implementation pending verification, not Glen's
  acceptance or a speed claim. Committed on owner request on 2026-10-05;
  no Cargo.lock change, push, tag or workflow dispatch.
- Hover-density policy still awaits owner choice (proposed cap: 128 scored
  titles per lane/strand); the current hover behavior is unchanged. P1 upstream
  retrieval, per-matrix strongest-position summaries and collection export
  remain separate follow-ups; no cross-window scale policy was chosen.

## 2026-09-30 - Add Approval-Bound Outer Routing For TSS Collections

- Add the descriptor-only `gentle-tss-collection` ClawBio/OpenClaw skill for
  the six shared commands in tutorial 08.15. It delegates all execution to the
  existing `gentle-cloning` runtime and adds no coordinate, sequence, storage
  or interpretation logic.
- Keep preview, registry listing, member validation and GUI handoff read-only.
  Route materialization and explicit registry removal through the existing
  content-addressed proposal/approval contract, binding the selected route,
  request file, runtime and project state before execution.
- Compare direct GENtle, the generic wrapper and the focused descriptor on the
  public synthetic starter at merged `f70be167`: direct and wrapped preview
  bytes match; generic structured materialization remains intentionally direct;
  delegated materialization first leaves state unchanged, then executes only
  the approved stored proposal. This is outer-route acceptance, not live
  natural-language model, GUI-host, real-locus or biological validation.
- Merge integration preserves Glen's `3bd49de6` history and the lazy-Help work.
  Normalize only whitespace in the imported documents/catalog and record the
  08.16/08.17 descriptor follow-up in the roadmap. Existing proposal digests
  retain their original source binding; the experiment was not rerun here.
- Local macOS verification: 36 Python descriptor/delegation/approval tests pass;
  tutorial draft parity and the nested-agent guard pass using the previous
  clean-build test binary (Rust sources and dependencies are unchanged).
  Locked offline Cargo check, formatting and whitespace checks pass on the
  merged tree. This does not claim native GUI, Windows or approver authentication.

## 2026-09-30 - Validate Tutorial Agent Contracts Before Replay

- Share tutorial command/guide/parser validation between library regressions
  and `gentle_examples_docs tutorial-check`. Discover every declared contract
  and report stable case-bound findings before loading or replaying workflows;
  successful checks expose separate author-mutation and parser-mutation counts.
- Bind learner-created JSON requests to repository templates matching guide
  code blocks semantically, including LF/CRLF. Preserve unapproved placeholders;
  resolve guide/template/`@file` paths against the explicit repository root,
  rejecting raw traversal, absolute paths and symlink escapes.
- Replace inline TSS parser overrides and tautological agent-response
  construction with the shared validator. Add synthetic parser/path/template
  regressions and a real CLI early-failure test. Keep existing source schema,
  generated artifacts, execution guards and scientific results unchanged.
- The non-executing parity step is not a new approval mechanism or a claim of
  model/native-GUI acceptance. Tutorial-check's later workflow replay is still
  executable; native Windows validation remains for CI/Glen.

## 2026-09-30 - Exercise Nested-Agent Protection After Explicit Macro Approval

- Repair the nested-agent macro regression after mutating suggestions became
  ineligible for automatic execution. The old test expected a dispatch error,
  but the macro is now correctly blocked earlier by the confirmation gate.
- Cover automatic rejection without project changes and both explicit approval
  routes (`--execute-index` and `--execute-all`), which must still fail with the
  nested-agent recursion guardrail. Assert dispatch/error counts and feedback
  status separately; production safety rules remain unchanged.
- No local builds or tests run; CI must execute the expanded regression.

## 2026-09-30 - Pin Lazy Help Audit Pair And Heading-Image Regression

- Bind S6 and Glen's handoff to `e723f46e -> 64baba4f`, whose dependencies,
  tutorial content and instrumentation match. Separate current-main acceptance
  and historical startup symptoms from attribution of this bounded change.
- Clarify that first-use menu tracing does not measure subsequent menu frames;
  font sharing and failed-image caching still require measured evidence.
- Add an LF/CRLF catalog-loader regression for relative SVG images inside a
  heading: retain raw title markup and source bytes, with zero image work.
  No production behavior, tutorial artifacts or performance verdict changes.
- Verification after rebasing onto `a51bbc06` and a clean macOS rebuild:
  seven Help, five startup-trace and the updated nested-agent macro test pass;
  39 Python checks pass with three expected platform skips. Locked offline
  Cargo check, formatting and whitespace checks pass. Native timing and
  Windows acceptance remain separate; the test linker retains its known
  oversized unwind-table warning.

## 2026-09-30 - Make TSS Tutorial Agent Parity Executable

- Add a versioned outer-agent parity contract to tutorials 08.15, 08.16 and
  08.17. Nineteen documented Agent Assistant/shared-shell drafts must remain in
  their guides and parse through GENtle's shared command grammar; the five
  project-mutating examples are explicitly `ask`-only. The test constructs the
  host-facing agent response deterministically and does not contact a model.
- Reject parser-classified mutating suggestions from both GUI and headless
  automatic execution, even if a provider labels them `auto`. The proposal
  remains visible and an explicit Run/index/all action can still execute it.
  Preserve the stronger existing undo/redo wording and all recursion guards.
- This proves tutorial command/admission parity, not model response quality,
  live GUI behavior, biological correctness or human scientific approval.

## 2026-09-30 - Keep TSS Lifecycle Coverage Independent Of Tutorial Steps

- Repair the TSS starter/oracle regression after tutorial 08.15 intentionally
  moved Forget/Undo out of its ten-step learner contract. The test still looked
  up the removed `confirm_forget` and `undo_forget` steps and panicked before
  exercising registry recovery.
- Assert the collection completion fact directly before/after recovery, keeping
  the independent starter/oracle, report, reopen, sequence-preservation, exact
  undo restoration and stale-member rejection checks. No production behavior,
  tutorial content or generated artifacts change.
- No local builds or tests run; CI must rerun the existing failing regression.

## 2026-09-30 - Integrate Tutorial Navigation With Lazy Help

- Merge Glen's complete `3f894777` tutorial-navigation commit without replacing
  the existing lazy image preparation or TSS collection focus corrections.
- Add catalog-loader regressions for both link directions, the three-link
  boundary and legacy entries without navigation metadata, plus a same-window
  forward/back test proving that link resolution prepares no images and a
  transition prepares only the selected page, retaining missing-image fallback.
- Glen's Linux/Xvfb review remains evidence for his exact commit; this merge
  does not claim native Windows/macOS acceptance or Help latency improvements.

## 2026-09-29 - Add Bounded Tutorial Learning Routes

- Extend the canonical tutorial catalog with up to three explicit prerequisite
  and continuation ids per page. Reuse generated chapters' existing
  prerequisite declarations rather than creating a second relationship source;
  reject blank, duplicate, self-referential and unknown targets.
- Show catalog relationships as compact **Prerequisite** and **Continue with**
  buttons below the in-app Help topic selector. Decimal ids keep the row small,
  while hover text retains the full title and summary; file-discovery fallback
  remains usable without inventing relationships.
- Seed three bounded learning routes: Gibson preview through physical rack,
  simple PCR through transcript-assay follow-up, and motif interpretation
  through TSS collection, evidence attachment and local factor curves. This is
  navigation only; tutorial execution, biological conclusions and agent
  approval behavior are unchanged.

## 2026-09-29 - Integrate TSS Collection Usability And Preserve Mixed-Window Focus

- Merge Glen's complete `504ae0f4` branch, retaining its code and exact
  `1fcee6c0` Linux/X11 evidence separately from merged-candidate acceptance.
- Preserve first-member focus priority after new members are registered even
  when that first member was already open. Cover mixed open/new members for
  both open and focus commands, and restore the pending-window reuse check.
  Describe a focus request rather than claiming native focus has completed.
- Use a text-only validated heading: Glen's retained screenshot shows an
  unsupported checkmark glyph. Keep fonts, historical images, full JSON and
  validation semantics unchanged; align GUI documentation with the learner path.

## 2026-09-29 - Repair RNAPKIN's Unoptimized PNG Renderer

- Diagnose container run `36561534544`, job `109383399310`, at `8a87118f`:
  compilation and SVG rendering succeeded, then RNAPKIN PNG rendering aborted
  with a misaligned pointer dereference in `plotters-bitmap 0.3.2` (`rgb.rs:215`).
  This is not a GENtle compiler failure, missing font library or timeout.
- Keep upstream RNAPKIN 0.3.9 and unoptimized builds with safety checks. Verify
  its published source archive by SHA-256 and install against a separate locked
  dependency graph selecting the upstream bitmap fix in 0.3.3. Only its bitmap,
  backend and GIF package versions change; GENtle's root lockfile is untouched.
- Add an SVG/PNG smoke before GENtle compilation, retaining the unprivileged,
  network-disabled final-image smoke. Bind the helper lock in the container
  receipt and add recipe, dependency and LF/CRLF regression coverage.
- Source/lockfile inspection only; no local builds or tests run. A fresh
  container CI run on the repaired candidate must establish execution acceptance.

## 2026-09-29 - Prepare Only Selected Tutorial Images

- Discover tutorial and guided-walkthrough titles from raw Markdown, retaining
  heading/catalog/filename precedence, grouping, review metadata and fallbacks.
  Stop preparing SVG images and their fonts for every unselected tutorial just
  to populate a menu. Keep the initial selected tutorial and manuals preloaded.
- Opening a guide by path now prepares its images once, through the same
  selected-page loader, shared font configuration, PNG cache and image fallback.
  No new font declarations, rendering policy, scientific output or network use.
- Add deterministic discovery/selected-page regressions for LF/CRLF titles,
  missing/invalid text, catalog ordering, successful image conversion, cache
  reuse and failed-conversion fallback. Native before/after first-use and
  cold/warm acceptance remain Glen's task; the excluded local rehearsal is not
  a responsiveness verdict.

## 2026-09-29 - Clarify Validated TSS Collections And Window Focus

- Replace the always-expanded TSS collection fingerprint/member dump with a
  visible validated summary and collapsed technical details. Preserve the full
  fingerprint, JSON export and member metadata without making them the first
  thing a learner must parse; long stable IDs retain their full hover text.
- Open collection members in a bounded 48-pixel cascade and deterministically
  bring the first member forward. Reopening reuses the same windows and the
  native Window menu remains the explicit route to any other named member.
- Extend tutorial 08.15's executable contract to observe the validated summary
  and describe the focus behavior. The exact `1fcee6c0` Linux/X11 native replay
  passed all ten steps; refresh both publication-safe captures and retain the
  still-cluttered four-window state only in the raw evidence bundle.

## 2026-09-29 - Make The TSS-Collection Tutorial A Learner Workflow

- Reduce tutorial 08.15's executable native GUI path from an 18-step mixed
  learner/maintenance sequence to the ten-step scientific core: preview exact
  annotated starts, approve the digest-bound selection, distinguish unchecked
  registry discovery from validation, and open the three materialized windows.
  Keep forget/undo, restart and deliberately stale-member checks as a separate
  contributor checklist; repeated-open reuse remains a focused application test.
- Add an explicit GUI/Shell/Agent Assistant mapping for inventory,
  materialization, validation and hosted window opening. The inner agent may
  explain or draft exact shared commands but may not invent TSS IDs/digests or
  turn prose into mutation approval.
- Publish two reviewed synthetic GUI captures for the preview and validated
  collection. Retain the valid four-window capture only in the raw evidence
  bundle because overlapping windows make it poor instruction; tell learners to
  use the native Window menu for a named member.
- Add simple next-step pointers among 08.13 score interpretation, 08.15 window
  derivation, 08.16 retained evidence and 08.17 public TP73 local scoring.
  Native offline Linux/X11 replay passed all 10 steps at `8a87118f`; this is not
  Windows/macOS, human scientific or live-promoter acceptance.

## 2026-09-29 - Integrate Glen's TSS And Simple-PCR Evidence

- Merge TSS tutorial evidence through `272106a1` and the complete Simple-PCR
  tutorial branch through `3649ec60`, including its semantic-ID and capture-focus
  fixes. The later PCR handoff refers to that same branch, not additional work.
- Preserve the recorded evidence bytes and add scoped LF checkout rules for the
  newly bound TP73 input, TSS snapshots and PCR snapshot/SVGs. Add a fast checkout
  regression for all eleven newly bound files, with a missing-rules negative
  control for the seven text files; do not normalize hashes or rewrite receipts.
- Verify all nineteen retained-file hashes across the three evidence manifests.
  No local builds, tests or native GUI replay run during integration. Glen's
  Linux/X11 captures remain bound to `8652ecf2` (TSS) and `9070cb1d` (PCR), not
  merged-candidate, Windows/macOS or human scientific acceptance. The PCR image
  exposes the report and leading result rows, but its lower rows remain clipped.

## 2026-09-29 - Align The TSS UI Catalog Regression

- Update `ui_intent_catalog_rows_are_complete` to assert the exact three optional
  TSS-view arguments: `collection_id`, `report_path` and `matrix_ids`. The local
  scoring route added the third argument, but the catalog test still expected
  two. Keep menu/action and optional-argument consistency checks unchanged.
- Test-only correction; no production behavior or generated metadata changes.
  No local builds or tests run; CI confirmation remains pending.

## 2026-09-28 - Refresh And Illustrate The Native TSS Tutorials

- Refresh tutorial 08.16 from exact revision `8652ecf2` so its synthetic
  annotation-only and attached-report captures show the current evidence
  legend, navigation and lane controls. Rebind the screenshots, semantic
  snapshots, binary and public inputs in the retained evidence manifest.
- Extend tutorial 08.17 with publication-safe native captures of all five
  annotated TP73 starts, the approved 701 bp DeltaNp73 window before scoring
  and the three local TP73/E2F1/PATZ1 score lanes. Keep the missing-flanks
  refusal, separate lane scales and non-occupancy/non-binding interpretation
  explicit.
- Correct the two observed documentation drifts: use the current GUI labels
  **Inspect starts (no changes)** and **Approve and create selected windows**,
  and stop claiming that the synthetic 08.16 fixture contains imported DuckDB
  hits. The current fixture intentionally contains none.
- Retain the host-safety observation: an unbound Agent Assistant scoring request
  is refused instead of selecting a project sequence implicitly. The equivalent
  explicit GUI settings and the separately replayed headless SVG route produce
  the expected 11-lane view.

## 2026-09-28 - Make The Simple-PCR Tutorial Show Its Result

- Rewrite tutorial 04.01 around one explicit mental model: the selected core
  ROI is the must-cover interval, while the two primer-search windows flank it.
  Show the exact 1-based and engine-coordinate geometry for the bundled TP73
  exercise, state visible success criteria, and add bounded troubleshooting.
- Publish the saved primer-report preview as an observe-only semantic GUI
  surface. The executable walkthrough now requires that preview to be visible
  in addition to validating a non-empty persisted report and first-pair
  flanking geometry, then records an explicit scroll before photographing the
  result rows rather than treating an off-screen result as useful evidence.
- Reactivate the native window containing a verified result before retaining a
  GUI screenshot. This prevents a later project-save shortcut from leaving the
  main window over the evidence surface; scientific actions and save ordering
  remain unchanged.
- Keep the toolbar's selection-navigation semantics unique when the same two
  actions are also rendered in the map context menu, and hold automated
  secondary clicks for one ordinary input-frame interval. This restores the
  executable selection-to-PCR route without introducing a hidden setup action.

## 2026-09-27 - Refresh The TSS Export Parity Projection

- Add the omitted `ExportTssViewSvg` row and its five shell-route count increments
  to `docs/gui_cli_mcp_parity.md`. This is the only registry-input change since
  the matrix's last update; adapter behavior and gap counts remain unchanged.
- Derive this bounded projection update from the unchanged renderer without
  running the Cargo-based generator, builds or tests. Keep the exact freshness
  assertion and existing LF/CRLF checkout regression; CI confirmation is pending.

## 2026-09-27 - Help Startup Attribution, Not A Loading Change

- Split help preparation into manual loading, shell-reference generation,
  tutorial discovery and selected-tutorial loading. Record first help/tutorial
  handler and tutorial-menu discovery work once, without skipping later calls.
  A separate first changed-topic load span covers the in-window Topic picker.
- Add bounded, opt-in, path-free session totals for SVG visits, cache hits,
  cache-directory failures and rasterization attempts/outcomes/time. Keep
  unfinished work, counter contention and saturation explicit, independently
  from the existing 512-event budget; no per-image events or live file writes.
- Extend the offline reader and deterministic producer/adapter/reader tests;
  old v1 traces without counters remain readable as unavailable, not zero.
  No help-loading, cache-policy, font-loading, scientific or build-profile
  changes; documentation describes diagnostics only. The 37.5 s cause and any
  improvement remain unmeasured here.
- Reconcile Claude's read-only review into S6: Glen first compares identical
  cold/warm binaries, then the instrumented subphases plus first help use.
  Font sharing, raw-heading discovery and negative caching await attribution.
- Implementation verification on macOS with Rust/Cargo 1.99.0-beta.7: 16
  startup-trace and six existing help regressions, 18 offline-reader tests,
  `cargo check -q --locked --offline -j1`, formatting and whitespace checks pass.
  The test link reports a large `__eh_frame` warning but succeeds. No full-suite,
  native-Windows or Linux/macOS performance acceptance is claimed.

## 2026-09-27 - Native Linux GUI Attribution

- Integrate Glen's two audit commits through `1d6ff354` as a merge, retaining
  the exact `0467867c` evidence boundary. Later tree reuse and TSS presentation
  changes still need their own acceptance. Supersede the old boundary-audit
  assignment without discarding its reproduction instructions; raw storage
  checksums remain auditor-reported, not locally reverified. No runtime change.
- Exercise a locally rebuilt, exact-identity `0467867c` internal-`dev` GUI in
  fresh Linux/Xvfb profiles. Authentic PATZ1 opens with its 20,802-bp
  minus-strand locus, 13 transcript rows, selection, layer toggling, four
  resizes, zoom and explicit range navigation intact. The bound synthetic TSS
  report opens through the direct reviewed Agent-Assistant command and keeps
  coordinates, evidence classes, missing control and score curves distinct.
- Reproduce a 37.461--37.807 s `help_preparation` span across empty, PATZ1 and
  TSS startups; project decode/install remain milliseconds. PATZ1 dispatch to
  the first CPU-side native-content marker is 833 ms, while the tiny TSS case
  is 217 ms. Select help preparation as the next measured startup slice rather
  than inferring another feature-rendering optimization.
- Keep boundaries explicit: the original successful Linux Actions artifact
  could not be downloaded with the invalid local GitHub credential, this Xvfb
  host lacks an EWMH window manager, the supplied TSS fixture has no nonempty
  DuckDB hit rows, and no macOS check was possible. A public circular pGEX-3X
  SVG regression passes without creating a circular timing promise.

## 2026-09-27 - Current DNA-Feature Boundary Audit

- Retain Glen's exact-`main` `bench-audit` baseline at `0467867c`: two clean,
  direct-binary replays completed all 130 content-bound Criterion cases and 90
  work-counter observations, including the explicit 250-kbp/5,000-feature
  derived-layer boundary.
- Record boundary medians of 62.696 ms pan, 52.328 ms zoom and 51.209 ms mRNA
  toggle. Each rebuilds feature-tree/layer counts once but scans zero GC bases;
  steady, selection and hover rebuild neither. The 117 cases shared with the
  retained `ee9eb483` post-GC baseline remain broadly continuous (+1.72%
  geometric aggregate; 104/117 within +/-5% under two quick repeats).
- Keep this CPU characterization separate from native GUI correctness,
  responsiveness and package acceptance. The cold thin-LTO audit build itself
  used 21,023,304 KiB maximum RSS; it is not the internal `dev` package recipe
  and does not demonstrate hosted-runner suitability.

## 2026-09-27 - Complete TSS Export And Tutorial Registration

- Add the missing fact-annotated introspection contract for `ExportTssViewSvg`
  and `promoters tss-view-svg`: a loaded sequence is required, SVG writing is
  an external effect, and report/motif/coordinate validation remains at execution.
  Add focused direct/aggregate introspection and unbound-readiness coverage.
- Register tutorial 08.17 in the authoring sources and review manifest, not
  only the generated catalog. Align its catalog projection with the generator's
  unreviewed status and issue routing; screenshots and native acceptance remain
  pending. Correct Glen's handoff to add graphics to the source then regenerate.
  The existing catalog freshness/count tests and LF/CRLF policy stay intact.
- No local builds or tests run; the five reported regressions need CI confirmation.

## 2026-09-27 - Restore The Release-Gate Version Marker

- Restore the roadmap's explicit `Current candidate: v0.1.0-internal.11`
  marker required by `release_metadata_matches_cargo_package_version`; the
  replacement prose named the same version but no longer matched the guard.
  Keep publication history and pending acceptance separate. No package version,
  tag, dependency, or test expectation changes; no local builds or tests run.

## 2026-09-27 - Agent Parity For Native TSS Scoring And Export

- Add `Operation::ExportTssViewSvg` and `promoters tss-view-svg SEQ_ID
  OUTPUT.svg [--report REPORT_JSON] [--motif ACCESSION]... [--score-kind KIND]
  [--keep-negative] [--span START..END] [--width PX]`: a fully headless export
  of the native annotated-TSS presentation, drawing exactly what the GUI's
  **Export View SVG** draws for the same attachments. It decodes the annotated
  window, optionally attaches a validated profile report and optionally computes
  local curves, then writes atomically and reports the lane count, exported
  local span and SVG SHA-256. A sequence without GENtle annotated-TSS metadata
  is refused rather than guessed, and factor-name aliases do not resolve to a
  matrix. `--score-kind` is not inherited from a viewer and falls back to the
  route default, so it must be repeated per export.
- Add `ui open|focus tss-view --local-score ACCESSION[,ACCESSION...]
  [--score-kind KIND] [--keep-negative]`, mirroring the existing `--report`
  intent. The GUI host adopts the request into the TSS view's own controls
  before computing, so the displayed settings always describe the curves that
  were produced; the separate TFBS panel and its caches stay untouched. The
  intent is consumed exactly once and a repaint does not queue a second job.
  Headless shells record `applied=false`. `matrix_ids` is registered as an
  introspected `tss-view` intent argument.
- Preserve the existing evidence-class separation: report-backed, locally
  computed and imported DuckDB lanes keep separate, non-cross-calibrated
  scales, and unavailable windows remain distinct from a scored zero.
- Add tutorial 08.17, a real-locus walkthrough on the retained public TP73
  RefSeq excerpt: recover its GenBank REGION anchor, preview all five annotated
  starts (the P1/TAp73 start is reported `missing_flanks` because the excerpt
  has no upstream flank), approve only the internal dNp73 start at 1:3690672,
  then compute and export locally scored E2F1 `MA0024.3`, PATZ1 `MA1961.2` and
  TP73 `MA0861.2` curves. Every step has GUI, Agent Assistant and inner-agent
  parity; scoring and export also run fully headless. No new fixture is added.
- Tests: headless export over the real TP73 record (lane classes, aligned
  genomic/TSS-relative/local coordinates, terminal-unavailable band, alias and
  plain-locus refusal), hosted-intent adoption and single consumption,
  over-budget refusal leaving panel state untouched, and shell parse/receipt
  coverage including `--keep-negative` and rejected options.
- Not done: no GUI run, screenshot, benchmark or native-Windows check. The
  exporter still emits one hover title per scored window start, so a 701 bp
  three-matrix export is already 1.2 MB of SVG; whether that, rather than
  scoring, is the practical ceiling is assigned to Glen in
  `docs/tp73_dnp73_factor_curves_glen_handoff.md` and deliberately unchanged here.

## 2026-09-27 - Repair The macOS Bundler Contract

- Release run `36273325748`, macOS job `108491306694`, installed unpinned
  `cargo-bundle 0.12.0` and rejected the obsolete root `osx_info_plist_exts`
  field after compilation. Pin that tool version, preserving unoptimized
  helper installation and the current `dev` package recipe.
- Put bundle settings under the explicit `bin.gentle` selection and macOS
  options under `.osx`; remove the unsupported `windows` table (Windows icons
  still come from `build.rs`). Replace the full extension plist with only the
  consent-text fragment so generated version, executable and icon keys remain
  authoritative rather than being nested or overwritten by stale values.
- Add a real-tool macOS preflight before the expensive application build,
  using an isolated target directory and a prebuilt system executable. Verify
  generated metadata, consent, icon and binary bytes, then repeat validation
  on the real bundle. Package the previously built GENtle binary directly,
  without invoking another Cargo build.
- Add offline metadata, bundle-output and workflow-order regressions to the
  existing early CI packaging gate. No local builds or tests run at the
  owner's request; native preflight, DMG and extracted-package acceptance
  remain pending. No tag or published asset is changed.

## 2026-09-26 - Pause Optimization Across Artifact Builds

- Select unoptimized `dev` for every native installer version label, not only
  internal prereleases. Keep build/bundle/staging paths, `-dev` archive names
  and fail-closed receipts aligned; reject optimized candidate settings early.
- Replace Docker's remaining `release-fast` build with `dev`, staging from
  `target/debug`. Apply the cold `incremental=false`, `debug=0` recipe and record
  it in the container receipt. Build `rnapkin` and `cargo-bundle` with
  `cargo install --debug -j1` as well. GUI/JS/Lua exclusions remain unchanged.
- Preserve optimized profile definitions and Glen's benchmark ladder. Record
  restoration of release optimization as a separate follow-up after the first
  successful native/container artifact cycle, not an automatic tag side effect.
- Extend the existing early CI packaging-policy checks for all version labels,
  helper commands, container output paths and receipts. No local builds or tests
  run at the owner's request; native/container acceptance remains pending.

## 2026-09-26 - Profile-Independent Normal Presentation

- Remove debug-only routing-tier text from the live linear DNA map, view-SVG
  menu and SVG header, including the extra exported header offset. Internal
  `dev` packages now follow the normal release presentation instead of selecting
  content from `debug_assertions`.
- Use the same 10,000-read/two-second phase-1 RNA progress policy in every
  profile, retaining initial/final events and phase-2 per-read alignment updates.
  Keep assertions, overflow checks, explicit profiler metadata and the cheap
  cold-package recipe unchanged; this is not a speed or failure-mode parity
  claim and does not enable optimization.
- Separate view-SVG composition from the save dialog to test real screen,
  wide-context and print exports. Add a painted-header regression and a fast
  package-policy guard; adapt the existing histogram integration test to cross
  the shared read-count boundary without a profile-specific exception.
- No local builds or tests run at the owner's request. Native CI and package
  acceptance remain pending; no tag, dispatch or version rollover is included.

## 2026-09-25 - Complete Motif Guide Query Coverage

- Restore tutorial 08.13's explicit use case, `Compare promoter/TSS traces
  with shared scales`, in source and catalog. The shortened `shared-scale
  traces` wording lost exact query terms and allowed general promoter projects
  to outrank the guide. Title restoration alone did not repair this query.
- Split all seven real-catalog query contracts into independent Rust tests,
  preserving rank-one/top-three and command/payload assertions, with shortlist
  scores and matching fields in ranking failures. Run them before long tutorial
  replays on every selected native CI platform; guard that workflow ordering
  and the restored metadata in the lightweight Python checks.
- No production ranking algorithm, package profile or biological behavior
  changes. No local builds or tests run at the owner's request; native CI
  verification remains pending.

## 2026-09-25 - TSS Evidence Legends And Span Navigation

- Distinguish locally computed forward curves (violet), report curves (blue)
  and stored peaks (green), with a shared native/SVG legend. Label local strands
  explicitly and preserve upper-plus/lower-minus unavailable bands in SVG;
  missing scores remain gaps, not zeros. Scoring and source records are unchanged.
- Show an explicit unavailable-units label for valid empty DuckDB subsets.
  Report-only hits and curve footprints offer DNA-span navigation, not an
  implied stored annotation. Navigation selects the exact span, clears stale
  feature highlights and creates no annotations; stored features retain their
  original annotation action. Remove the unused annotation-view copy.
- Extend synthetic plus/minus regressions for units, palette/legend parity,
  unavailable halves and navigation without mutation. Live visual acceptance
  remains separate from these focused tests.

## 2026-09-25 - Restore Motif Guide Ranking Metadata

- Complete the tutorial 08.13 discovery repair: its renamed title removed
  `Explain`, so the shared lexical ranker gave `Explain PWM` only 19 points
  while the promoter-reporter panel scored 26 through use cases and learning
  objectives. The earlier summary repair did not address that ranking change;
  this failure is platform-independent and unrelated to installer profiles.
- Restore the original explanatory title in source, catalog and chapter,
  matching the existing tutorial index. Keep the 08.16 native-viewer split,
  ranking algorithm and Rust rank-one assertions unchanged. Extend the existing
  early Python metadata guard to cover the title as well as the summary.
- No local builds or tests run at the owner's request; CI verification remains
  pending.

## 2026-09-25 - First Measured Root-Crate Build Boundary

- Move the root-independent RNA target-rescue, allele-aware read screen, UCSC
  RepeatMasker and UniProt modules into `gentle-engine`, preserving the
  established `gentle::*` module paths through compatibility re-exports. Keep
  ordinary static workspace linking; no Rust dynamic-library ABI or loader
  contract is introduced.
- Make cold native package builds disable incremental compilation and debug
  information while retaining internal `dev` debug assertions and overflow
  checks. Bind both effective settings in each platform receipt and reject
  missing or incompatible recipes during collection.
- A same-host cold Linux comparison against `b7448898` measured the combined
  extraction and package-recipe change at `6f39e1c9`: peak `rustc` RSS fell
  from 9,317,412 to 8,716,432 KiB (-6.45%), peak build-tree RSS from 9,491,584
  to 8,890,908 KiB (-6.33%), wall time from 18:58.18 to 16:51.23 (-11.15%),
  and the extracted-smoke-tested archive from 668,226,000 to 466,594,311 bytes
  (-30.17%). The dominant sampled compiler unit was still `gentle-gui`, at
  about 8.6 GiB RSS; a sampled final GNU `ld` process was about 3.9 GiB.
  Because source boundaries and the cold profile recipe changed together, this
  comparison does not assign either reduction to one change. It supports the
  bounded static-crate direction but does not yet make small hosted runners a
  demonstrated fit.
- Integration on 2026-09-26 preserves the tutorial discovery fixes and repairs
  a root-test call to the extracted crate's private FASTQ helper. The existing
  report-sourced allele-screen regression now reads its unchanged fixture with
  the existing `bio` reader; its assertions and the public engine API stay
  unchanged. No local builds or tests were run during integration at the
  owner's request; merged-SHA native CI remains pending.

## 2026-09-25 - Unoptimized Internal Installers

- Select Cargo `dev` for every `vX.Y.Z-internal.N` native installer, including
  published prereleases; other version labels retain `release`. Compile,
  macOS bundle, entrypoint smokes and staging share that selection, without a
  second optimized GENtle build. Keep one build job, five binaries, immutable
  candidate checks and explicit publication approval; containers are unchanged.
- Mark internal archives with `-dev` and bind the actual profile in candidate,
  platform and aggregate receipts. Reject mixed or consistently wrong profiles
  and old candidate helpers that cannot declare the selected output directory.
- Add synthetic profile-selection, workflow-command and receipt regressions
  for CI. Keep development-package GUI evidence separate from optimized latency
  and historical `bench-audit` results. This is a build-cost mitigation, not a
  diagnosis or confirmed fix for compiler kills and runner shutdowns.
- No local builds or tests run at the owner's request; native CI and actual
  package acceptance remain pending. Existing tagged workflows do not acquire
  these changes just by being rerun.

## 2026-09-25 - Offline Startup Trace Attribution Reader

- Add a dependency-free reader for existing `gentle.gui_startup_trace.v1`
  diagnostics. Retain exact input bytes and hashes alongside JSON/Markdown
  per-subject CPU markers, inclusive spans and scheduling/hydration boundaries.
  Do not sum nested/parallel work or label the native-loop lifetime as startup.
- Keep failed/interrupted work explicit, reject malformed identities and
  ordering, and leave missing/ambiguous durations unavailable. Recorded losses
  suppress derived durations; prior evidence directories are never overwritten.
- Add synthetic phase-contract, loss/failure, multiple-window and real CLI
  LF/CRLF/hash regressions to lightweight CI. The reader does not launch the GUI,
  benchmark or build; source identity is producer-reported, not independent
  binary verification. No runtime/profile change or native acceptance claim.

## 2026-09-25 - Motif Tutorial Discovery Metadata Repair

- Restore tutorial 08.13's no-project prerequisite and TFBS, tail-probability
  and TP73 score-300 search context in its authoring source and discovery
  catalog. The native-viewer tutorial split remains intact. The rewrite in
  `fa9277eb` removed metadata consumed by the inner agent, causing the same
  platform-independent GUI-context assertion on current `main`; this is
  separate from the tagged release's installer failures.
- Keep the existing Rust recommendation regression unchanged. Extend the
  lightweight source/catalog guard with `300` and `shared`, and run that guard
  in the early CI policy job without compiling Rust or replaying the CLI.
- No local builds or tests run at the owner's request; CI verification remains
  pending.

## 2026-09-25 - Unix Release-Build Resource Diagnostics

- Add a dependency-free release-build monitor that streams two-second process
  tree and direct `rustc` RSS samples while preserving Cargo exit codes and
  forwarding termination signals. Record Linux memory pressure, cgroup events
  and swap plus macOS available-memory and swap estimates in both the retained
  log and the live Actions stream, so runner loss need not erase the last sample.
- Keep the native release recipe, five-binary/default-feature request, one build
  job and 360-minute allowance unchanged. Rank a root-package profile experiment
  ahead of Ubuntu-only swap and broad B0 extraction, but implement none without
  a sampled build-only replay. The two `.11` Unix failures still do not prove OOM.
- Guard the monitor's process-tree accounting and 0/101/143 exit propagation,
  and keep existing packaging/logging policy tests. No native package build,
  workflow dispatch, paid runner, tag, release or publication is performed.

## 2026-09-25 - Internal.12 Latency Audit Scope

- Record the owner's 2026-09-24 interactive envelope as linear loci through
  250 kbp with 5,000 loaded features; retain 2 Mbp and 10,000-feature cases as
  stress tests rather than release-target timing cases.
- Optimize linear views first. Circular maps retain correctness and native
  interaction regression requirements, but `.12` has no circular timing budget.
- Keep startup and interaction numbers open until Glen proposes host-bound
  baselines and the owner agrees them before optimization. These scope choices
  are not performance acceptance.

## 2026-09-25 - Reuse Feature-Tree Structure During Pan And Zoom

- Separate the tree's annotation/settings identity from viewport visibility.
  Pan and zoom reuse labels, filters and nested membership while updating all
  visible counts with the same exon-aware, half-open overlap rules. Keep both
  strands' intron-only views invisible and invalidate on annotation, topology,
  filter, grouping and relevant display changes. No biological output changes.
- Add a separate recount counter, full-rebuild equivalence/invalidation tests
  and a 5,000-feature boundary regression. An opt-in developer CPU diagnostic
  isolates 50 continuous pans at three densities without a timing threshold;
  it does not establish native responsiveness or release acceptance.
- Keep toolbar feature traversal, first-window/startup work and Glen's
  compatible optimized/native comparisons open. No worker migration, new
  interval index, culling, release/version change or private-data regeneration.

## 2026-09-25 - Glen's Fixed-Pair GC Audit And Boundary Follow-Up

- Record the owner's relay of Glen's `ad0338a7 -> ee9eb483` audit: two complete
  smokes, four complete ABBA runs, eliminated count-path GC scans and measured
  CPU benefit. Preserve the reproducible +5.0% mRNA-toggle regression at
  250 kbp / 10,000 features rather than claiming a general GUI repair.
- Retain the external report location and supplied manifest digest in the
  handoff; raw evidence was not retrieved or independently reanalysed here.
- Reconcile the handoff, latency plan and roadmap around the existing exact
  250 kbp / 5,000-feature workload before selecting another performance patch.
  Native/profile comparisons remain deferred, not waived; disk headroom is a
  prerequisite for Glen's next build. No runtime change, audit dispatch, file
  cleanup or release acceptance is made by this documentation update.

## 2026-09-24 - TSS Scoring And Hosted Attachment Integration

- Merge `gentle_rs_3` at `a2271076`, preserving Glen's vertical native viewer,
  hosted report queue and evidence provenance alongside local scoring and SVG
  export. Wait for local scoring before starting a queued report attachment;
  reject export while an attachment is queued rather than exporting old lanes.
- Add a deterministic hosted-queue/local-job integration regression. No local
  builds, tests or benchmarks run; merged-revision CI and Glen's native
  acceptance remain pending.

## 2026-09-24 - TSS Tutorial Integration Portability

- Merge Glen's `09c4196f`, retaining native display evidence bound to `99563576`
  rather than claiming it verifies the merged revision.
- Pin the two hash-bound TSS semantic snapshots to LF as well as the retained
  report inputs. Add a checkout regression covering all eight evidence hashes
  in LF/CRLF modes and a missing-rule control for the snapshots. Existing
  evidence bytes and hashes are unchanged; a file-scoped whitespace exception
  preserves the receipt-bound GenBank export's padded ORIGIN line.
- No local builds or tests run at the owner's request; merged-revision CI and
  native GUI verification remain pending.

## 2026-09-24 - Independent Local TSS Scoring

- Add explicit, bounded local TSS scoring through the shared InlineSequence
  scorer, with independent settings, background progress/cancellation and cache.
  Locally computed curves retain their score kind and exact matrix provenance;
  attached report curves and imported peaks keep their own values and scales.
- Bind shared score reports to the actual scanned bases and resolved matrices,
  with additive provenance available to every adapter. Local lanes require
  validity masks, preserving genuine zero versus unavailable windows. Stale,
  cancelled or registry-changed work is not published. Native SVG retains the
  separate local receipt. No network queries, annotations or private reports
  are produced; live GUI acceptance remains with Glen.
- Refresh only the two affected synthetic cohort JSON reports and generation
  checksums for additive scoring provenance; their scores remain unchanged.

## 2026-09-24 - Explicit TFBS Evaluability And Native TSS SVG

- Add per-strand validity masks to shared TFBS score tracks without changing
  numeric array types. Missing/ambiguous windows and legacy unknown validity
  are not zero scores; valid clipped zeros remain scores. Peaks exclude gaps,
  correlations omit incomplete tracks, and numeric-only consumers reject them.
  Shared SVG and native plots preserve gaps without joining across them.
- Export the native TSS evidence plot through a headless renderer, preserving
  the selected span/lanes, source scales, both coordinate orientations, attached
  report curves, sparse peaks, missingness and hover provenance. Bind SVG
  metadata to view/sequence/report hashes and presentation options. Background
  atomic publication never falls back to the standard map or silently truncates
  excessive work. This is a view projection, not rescoring or a receipt audit.
- Add synthetic evaluability, legacy, strand, gap, selection, provenance and
  export-failure regressions. Live TSS GUI acceptance and native Windows file
  publication remain separate; no private reports were regenerated.
- Refresh the two dependent synthetic cohort reports, score-track teaching SVG
  and tutorial checksums. Preserve existing positive-peak classifications;
  evaluated zeros must not acquire shared/cohort-conserved peak status.

## 2026-09-24 - Exact DNA Latency Boundary Workload

- Add the proposed 250 kbp / 5,000-feature boundary to the existing independent
  length/density ladder, preserving the original nine fixture identities. The
  synthetic boundary includes explicit cut sites, ORFs and methylation motifs;
  130 cases and 90 counter observations cover deferred/loaded trees and the same
  interactions. It is not a full restriction-catalog or real-project workload.
- Record current derived-layer totals, enabled flags and viewport-eligible
  counts without rebuilding caches or changing the measured counters. Reject
  unavailable inventories and empty/disabled boundary layers, not as biological
  absence but as incomplete audit preparation.
- Bind workload identity across the binary, receipt and observations; retain
  legacy 117-case replay without treating it as boundary coverage. Match every
  Criterion estimate to its content-bound case ID rather than only counting
  files. Add deterministic fixture, stale-cache, legacy, malformed-evidence and
  LF/CRLF log tests. No runtime optimization, numerical acceptance, release
  scope confirmation or native macOS performance verdict is claimed.

## 2026-09-24 - Packaged-Profile Latency Acceptance

- Define native "release-like" acceptance as the packaged `--release` GUI;
  distinguish it from both Criterion harness modes. Preserve `bench-audit`
  continuity and record the two-step release-profile change without assuming
  a runtime speedup or slowdown.
- Assign Glen a repeated, same-SHA, same-host PATZ1 native open/resize profile
  comparison, with matched conditions, binary hashes and retained distributions.
  Keep it separate from code-change baselines; no universal timing offset or
  LTO-only causal claim is justified by that comparison.
- Align the latency plan, benchmark runbook, DEC-039, testing guide and roadmap.
  Documentation only: no installer-CI stages or build settings changed, and no
  local builds, tests or benchmarks run. Glen's measurements remain pending.

## 2026-09-24 - Native Release LTO And Failure Diagnostics

- Inspect the complete logs of installer run `35968255595` at `ad0338a7`:
  macOS's `rustc` library process received SIGKILL (9), with Cargo then returning
  101; Ubuntu's runner reported shutdown and exit 143. Neither establishes OOM.
  Both already used one build job, no JS/Lua, and disabled debug/incremental
  compilation. Do not treat redundant flags as a memory fix or increase jobs.
- Windows job `107531770703` in that same run passed compilation, entrypoint
  and extracted-ZIP smokes, and artifact upload at `ad0338a7`, taking 2h12m53s.
  A 90-minute job timeout would have interrupted this successful run. Retain
  that Windows verdict for the original recipe; it does not verify the new
  `lto="off"` candidate or prove the cause of either Unix termination.
- Disable remaining within-crate LTO through Cargo's native release
  `lto="off"`, retaining other defaults and the five-binary package inventory.
  Keep the container/audit thin-LTO profiles and historical acceptance unchanged.
- Retain combined compiler output and Unix resource statistics as diagnostic
  artifacts without masking a failed build. Runner loss can still prevent the
  final log upload. Add profile/wiring guards and synthetic process-boundary
  regressions for successful and failed builds; no real compiler runs in those
  logging regressions.
- No local builds or tests run at the owner's request. GitHub must verify
  native packages at a new candidate SHA; this is a mitigation, not a confirmed
  root-cause repair. No tags, publication, paid runners or cache policy changed.

## 2026-09-24 - Exact-Revision GUI Latency Audit Handoff

- Prepare Glen's bounded comparison of `ad0338a7` and `ee9eb483`, with separate
  clean worktrees/targets, serial offline builds, build wall-time/RSS records,
  prebuilt smoke runs and paired CPU replays. Keep the existing runner,
  fixtures and runtime code unchanged.
- Specify remaining native startup attribution and honest unavailable/lost
  evidence. Work counters, quick CPU samples and native responsiveness remain
  distinct; workload admission and release acceptance are not silently granted.
- Align the handoff with `main`'s `0e3fd09a` measurement contract: identify the
  packaged-release candidate separately from the fixed GC comparison and retain
  a same-SHA native profile comparison as a third experiment. Bind effective
  profile settings without assuming a runtime penalty from disabling LTO.
- This is a handoff document, not a dispatched audit, published commit or new
  performance result. Glen must have both exact source objects before running it.

## 2026-09-24 - Avoid GC Scans For DNA Layer Counts

- Count visible GC bins from sequence length, bin size and half-open viewport
  geometry instead of computing whole-sequence GC values only to discard them.
  Preserve partial final bins, zero-bin clamping and full-sequence counts for
  circular views. GC values, annotation visibility and biological outputs are
  unchanged; no cache or background-worker policy is added.
- Add exhaustive small-geometry and density-ladder count oracles plus integer
  edge cases. The live layer-count/pan regression requires correct boundary
  counts, zero count-path GC-base scans and unchanged project state while still
  exposing the remaining tree rebuilds.
- Keep broader S2 work and Glen's timed/native acceptance open. The removed
  sequence scan is an algorithmic work reduction, not a claim that startup,
  panning or the full `.12` workload has met a responsiveness budget.
- On macOS, nine focused GC/layer/cache Rust tests, twelve audit-runner Python
  tests, locked offline `cargo check`, formatting and whitespace checks pass.
  Native GUI, Windows and timed auditor acceptance were not run.

## 2026-09-23 - Native TSS Evidence Tutorial And Report-Attachment Parity

- Split the regulatory teaching path by question: tutorial 08.13 now focuses on
  PWM/PSSM score interpretation, 08.15 retains collection derivation/lifecycle,
  and new 08.16 teaches native per-TSS inspection with public synthetic inputs.
- Add `ui open|focus tss-view --report REPORT_JSON` so GUI Shell and reviewed
  inner-agent suggestions use the same bounded, hash/geometry-validating report
  attachment as **Load TSS profile report...**. It targets only the active
  annotated TSS viewer and performs no rescoring or evidence query.
- Retain separate screenshots before/after profile attachment and distinguish
  annotation, CUT&RUN/chromatin signal, stored motif peaks, score curves and
  unavailable evidence. The native viewer remains a per-TSS peer; integrated
  whole-locus PDF composition remains a separate publication path.

## 2026-09-23 - CLI Service Parity Registry Isolation

- Windows job `107075366344` at `e4c94bf3` built successfully but failed one
  CLI test: `services status` observed the concurrent JASPAR sync test's
  one-motif registry in one adapter call and the restored 2,633-motif registry
  in the other. The differing summary line followed the same count change.
- Hold the existing CLI JASPAR test mutex for the entire shared service-parity
  helper, covering status, handoff and guide without changing runtime behavior,
  normalizing scientific fields or disabling parallel tests. Keep the existing
  full-output parity assertions and document the reader/writer isolation rule.
- No local builds or tests run at the owner's request. Native Windows and
  parallel-suite confirmation remain pending. The identical CertUtil sharing
  violation on both sides is a separate legacy-checksum probe issue, not the
  cause of this assertion; it is recorded for follow-up, not changed here.

## 2026-09-22 - Lower-Cost Native Release Builds

- Return the native release profile to Cargo defaults, removing forced fat LTO
  and one codegen unit while retaining optimization level 3 and one CI build
  job. Make the container/audit profiles' formerly inherited panic/stripping
  settings explicit so their effective configuration stays unchanged.
- Build and package only GUI, CLI, MCP, examples/docs and publication-report
  binaries. Keep JS/Lua as optional source interfaces with ordinary CI coverage,
  not native release dependencies; do not build the unshipped GUI repro tools.
- Bind installer receipts to default features, no additional features and the
  five-binary inventory. Replace macOS bundle executables from that inventory
  so stale scripting binaries cannot leak into the package. Add offline guards
  for profile/build/package parity, stale bundles and receipt rejection.
- No local builds or tests run at the owner's request. All-platform package CI
  and Glen's runtime acceptance remain pending. Ubuntu job `106760981415`
  reported runner shutdown/exit 143, not proven OOM; this change does not claim
  a confirmed diagnosis. Existing tags and historical evidence are untouched.

## 2026-09-22 - Headless RNA Renderer Dependencies

- Container job `106712018459` at `a10715cb` completed GENtle's headless
  `release-fast` build in 75m14s, then failed installing `rnapkin` because
  Fontconfig development files were absent. Add Fontconfig/FreeType build
  libraries and explicit runtime libraries, retaining the existing fonts
  without adding GUI or embedded scripting dependencies.
- Pin `rnapkin` to `0.3.9` with `--locked -j1` and install it before the long
  GENtle build in a source-independent layer. Keep installation failures fatal
  rather than silently publishing an image missing a documented helper.
- Extend container CI with dynamic-link checks and bounded, network-free SVG
  and PNG rendering of a hand-crafted hairpin. Add fast container-policy
  regressions for dependencies, install ordering, version and smoke wiring.
- No local builds or tests run at the owner's request; Linux container CI must
  verify the repair. Release tags and acceptance status remain unchanged.

## 2026-09-22 - Selected Assay Integration Review

- Merge Glen's `18ae846e` with its original history. Distinguish the table's
  0-based half-open intervals from the plots' 1-based inclusive positions in
  the live selected-pair view; stored coordinates and geometry are unchanged.
- Extend the rendered-label regression to require both coordinate conventions,
  the missing-specificity warning and the absence of order approval. Glen's
  public PATZ1/A6 visual review remains source-commit evidence, not native
  acceptance of the merged revision.

## 2026-09-22 - Selected Transcript-Assay Amplicon Footprint

- Make the Gene assay study selected-pair map visually distinguish forward
  primer, predicted amplicon and reverse primer on the mature-cDNA axis.
  Exact product boundaries now have explicit start/end markers and a filled
  span, so a stored assay's amplified region is legible without deriving it
  from coordinate text alone. Pair the full-transcript overview with an
  explicitly labelled expanded amplicon detail where the two primers and
  their inward-facing orientation remain readable for short products.
- Keep the coordinate claim narrow: the map displays mature-cDNA coordinates
  from the persisted panel report and does not fabricate a genomic projection.
  Primer arrows may be widened for visibility; the product boundaries remain
  exact. Add deterministic geometry and rendered-label regressions.

## 2026-09-22 - CLI Process Stack Boundary

- Run the standalone CLI's parsing and dispatch on one synchronously joined
  16-MiB worker, matching the existing MCP policy. Windows job `106500574945`
  at `c8d02be8` overflowed the CLI process main stack in `reporters plan-handoff`
  despite `RUST_MIN_STACK=16777216`; that variable does not resize main.
- Preserve reporter logic, JSON output, structured stderr, exit status and
  panic propagation. The real-binary reporter test removes inherited stack
  configuration and compares stdout with the saved handoff; the CLI error
  regression also removes the variable and preserves existing usage output.
- Run these CLI/MCP boundary regressions earlier in Windows CI, before tutorial
  replays and long test suites, with an offline workflow-ordering guard.
- No local builds or tests run at the owner's request. Native Windows CI must
  verify the fix; no release tag or acceptance status is changed.

## 2026-09-21 - Parity Matrix Checkout Line Endings

- Pin the generated `docs/gui_cli_mcp_parity.md` to LF. Windows job
  `106385613077` at `24c1ecf1` differed only in 1,150 CRLF line endings;
  matrix content, the generator and strict freshness comparison are unchanged.
- Cover the real Markdown in the existing no-build Python CI checkout gate,
  including a missing-rule negative control. Run `parity-matrix-check` first
  in both prebuilt-binary LF/CRLF replays, before the longer tutorial checks.
  Require this early coverage for all byte-exact generated-file checks in the
  contributor/testing guidance, not only hashed inputs and generated JSON.
- No local builds or tests run at the owner's request. GitHub CI must execute
  the new regression and confirm native Windows freshness at the repaired SHA.

## 2026-09-21 - Ensembl HTTP Fixture Socket Mode

- Explicitly restore blocking mode on the accepted connection in the synthetic
  Ensembl region HTTP test. Windows can inherit the nonblocking listener mode,
  causing request-line reads to fail with `WouldBlock` before HTTP data arrives.
- Retain the 60-second accept deadline, 10-second read/write timeouts and all
  request, sequence, anchor and provenance assertions. Production networking
  and timeout policy are unchanged. The tutorial 60-second progress notices
  are unrelated to this failure.
- No local builds or tests run at the owner's request; Windows CI must verify
  the existing engine integration regression.

## 2026-09-21 - Bounded Startup CPU Checkpoints

- Add optional `GENTLE_GUI_STARTUP_TRACE` recording for native setup, app
  initialization, project decoding/installation and first root/workspace/DNA
  CPU frames. Deferred DNA loading distinguishes scheduling, lock wait, cloning
  and hydration. Loading/error placeholders do not claim content.
- Keep the recorder bounded and nonblocking, with explicit loss counts and
  failed/interrupted scopes. Use only process-local ordinals and fixed labels;
  write a new JSON file on exit, never overwrite retained evidence or write on
  the paint path. The ordinary GUI remains uninstrumented by default.
- Document a direct-binary runbook and limitations: Rust-entry is not OS
  launch, CPU-frame return is not compositor/subject-readiness confirmation,
  and forced termination may leave no output. No optimization, new profile,
  scientific behavior change or performance acceptance is claimed.

## 2026-09-21 - Reconcile .12 Performance Review

- Address the owner-supplied Claude review with an explicit startup/first usable
  content slice, conditional first-content budget dependencies, a native macOS
  cross-check and pending workload/circular-scope decisions before timed audits.
- Separate measured build feedback from runtime work, reuse the existing
  build-once runner, and distinguish Cargo crate extraction from a single-root
  GUI workspace. No broad extraction, new profile or runtime change is approved.
- Keep the implementation sequence in the latency plan; replace the historical
  GUI acceptance report's duplicate task list with a pointer. Preserve its
  original verdicts and receipts. No new performance or release acceptance is
  claimed; the revised proposal still needs owner scope choices.

## 2026-09-21 - DNA Latency Plan Consolidation

- Merge the duplicated hypothesis and S0 sections into one latency plan. Keep
  S0's implemented developer tools separate from Glen's pending timed/native
  audit, and rename S1 to match allocation/dependency work rather than promise
  that another rectangle cache key avoids resize layout.
- Integrate the full-sequence GC rescan, exact exon-overlap and derived-data
  freshness constraints into their relevant hypotheses and slices. Work counters
  do not prove timing dominance. No runtime, roadmap priority or release-gate
  change; S1-S5 remain conditional on measured evidence.

## 2026-09-21 - MCP Process Stack Boundary

- Run the MCP stdio loop on one synchronously joined 16-MiB worker, including
  typed request decoding and operation dispatch. Windows CI job `106187346909`
  at `558587b6` overflowed the process main stack during the digest integration
  test despite `RUST_MIN_STACK=16777216`; that variable does not enlarge main.
- Keep protocol framing, confirmation, persistence and engine behavior intact.
  Real-binary tests remove inherited stack configuration, assert saved digest
  fragments, and cover stderr-only transport failure with unsuccessful exit.
- No local build or tests run at the owner's request; native Windows CI must
  confirm the repair. No tag or release-status change.

## 2026-09-21 - Windows CLI Fetch Fixture JSON

- Serialize the dbSNP CLI parity fixture's genome catalog with `serde_json`
  instead of interpolating native paths into JSON. Windows backslashes caused
  the primary catalog-parse failure; the subsequent GenBank `PoisonError` was
  a cascade from the shared environment lock, not a second parser defect.
- Exercise drive, UNC, verbatim and quoted path strings through the same fixture
  writer and production catalog loader on every host. Production behavior and
  mutex poisoning safeguards are unchanged; native Windows acceptance remains
  a separate CI requirement.

## 2026-09-21 - Regulatory/TSS Subset Motif Reader

- Extend the shared optional genomic-motif query with a distinct regulatory/TSS
  provider, catalog discovery and exact annotated gene/TSS selection. Keep
  full-scan and TP73-cofactor readers unchanged. Verify delivered metadata and
  selected payloads without executing package SQL or opening original-atlas files.
- Preserve negative/fractional scores, both orientations, full BED footprints,
  retention floors, known-empty MT coverage, physical TSS windows and separate
  transcript/regulatory gene ownership. Bind portable subset provenance and
  enforce it when attaching reports to native TSS views and SVG/PDF exports.
- Add virtualized ownership details to the existing regional GUI inspector,
  shared-shell/agent discovery and a [small offline tutorial](regulatory_motif_subset.md).
  No project mutation, scoring, dependency, download or implicit annotation.
- Provide a reproducible synthetic DuckDB/Parquet generator and explicit real
  integration tests, including relocation, corrupt/missing files, source floors,
  bounded large metadata and shared-shell execution. Retain tests of saved
  scope/strand presentation and legacy-reader behavior. Production delivery,
  live GUI and native Windows acceptance remain unclaimed and assigned to Glen.

## 2026-09-20 - .12 DNA Feature Rendering Latency Plan

- Record the owner-selected `.12` priority in the roadmap and
  `dna_feature_rendering_latency_plan.md`: measure feature-density scaling,
  construction/hydration and native event-to-content latency before optimizing
  a confirmed hotspot. Glen retains benchmark ownership; proposed interaction
  budgets are not acceptance, and no runtime performance change is claimed.

## 2026-09-20 - Required Windows CI And Tutorial Version Replay

- Merge `gentle_rs_2_main` at `1d85d4ce` by fast-forward, preserving unrelated
  local roadmap, paper and poster work.
- Restore Windows builds and tests on every push/PR. Sample only Linux/macOS;
  keep manual platform selection and require Windows success in the existing
  aggregate check even when the Unix job passes.
- Reproduce the tutorial mismatch from Windows job `106081399002` on macOS:
  three retained assay reports still declare `.10` after the `.11` version bump.
  Replay their workflow at `.11` rather than weakening comparison or input
  hashes. Add an early report-version gate and explicit rollover instructions.
  The Cargo nightly-lint message is a warning, not the failing build step.
- Regeneration changes only 14 version fields in the three reports and their
  three output checksums; scientific values and input hashes are unchanged.
- Validation on macOS at `1d85d4ce` plus this repair: 36 Python policy/checkout
  tests, 16 focused Rust tests, all 29 tutorial chapters, locked Cargo check,
  formatting and whitespace checks pass. Isolated LF/CRLF replays pass with
  the four regenerated files explicitly overlaid, not as exact-commit evidence.
  Existing linker and two stale tutorial-review warnings remain. No full-suite,
  live GUI or native-Windows acceptance is claimed; no tags or push.

## 2026-09-20 - Report-Backed Native TSS Evidence

- Add background attachment of the existing TSS `report.json` to an annotated
  DNA window. Reuse export validation and sparse-hit projection; require exact
  reference, promoter, sequence and strand-aware window identity, not DNA alone.
- Show full forward/reverse TFBS arrays with gaps, numeric axes, source units,
  hover and motif-footprint selection, alongside separately scaled imported
  DuckDB hits with coverage/truncation and provenance. Original annotations
  remain unchanged. Report lanes have no invented DNA feature identifiers.
- Keep attachment/cache state independent of the TFBS panel and reject stale
  worker results. Bound file/array admission and visible drawing; no new scoring,
  database query, automatic data discovery or native export is introduced.
- Add synthetic projection, file-loading, identity, missing-data, strand and
  native-frame/worker regressions. Live CD44/TGFB1 acceptance and explicit
  dynamic-scoring contracts remain follow-ups, not a new release gate.

## 2026-09-20 - DNA Feature Latency Measurement Foundation

- Reconcile Claude's `.12` plan with the existing layout dirty check, exact
  viewport visibility semantics and sequence-derived cache freshness. Keep
  native attribution and auditor-owned budgets ahead of runtime optimization.
- Add nine synthetic length/density fixtures, 117 constructor/hydration/frame
  and interaction cases, and 81 content-bound counter observations. Preserve
  biology and display behavior; no cache key, default, scheduling or culling
  rule changes. Existing TP73/PATZ1 and native acceptance remain separate.
- Add an offline build-once/replay runner with executable/source/profile
  receipts, isolated runtime directories, raw failure/timeout evidence and
  per-interaction work tables. Timed audits reject development-profile builds.
- Add optional privacy-minimized cache diagnostics and finer Puffin scopes,
  including the full-sequence GC work performed on a layer-count cache miss.
  This is measurement support, not a speedup or release performance verdict.
- Developer verification on macOS before rebasing on `6e65129b`: 14 focused
  Rust tests, 12 Python runner
  tests, the 26-case TP73/control GUI-operation smoke, and two 117-case density
  smokes pass. Each density process emits the same 81 work observations;
  `cargo check -q --locked --offline` (also with `gui-profiler`), formatting
  and whitespace checks pass.
  Statistical/native audits and the opt-in authentic PATZ1 workload were not
  run. Development linking retains the known large-`__eh_frame` warning.

## `v0.1.0-internal.11` - Alpha Candidate

- Pin the hash-bound public PATZ1 gene-assay GUI snapshots and context SVGs to
  LF checkout bytes. A disposable LF/CRLF Git-checkout regression verifies all
  18 retained screenshot, snapshot and context hashes without changing the
  captured evidence or its recorded digests.
- Canonicalize JSON maps used by genomic-region identities, embedded source
  records, collection-membership fingerprints and transcript-assay operation
  fingerprints. This keeps those hashes identical when optional JavaScript
  dependencies enable serde_json's insertion-order map backend, while retaining
  the established field order and hashes of typed region content. Existing
  fixture hashes and scientific inputs remain unchanged.
- Synchronize the owner-requested `.11` workspace version, all seven local
  lockfile package versions, README, roadmap and release-note index; external
  dependency versions are unchanged. The earlier `.11` tag at `e1c7dfb2`
  contains `.10` metadata and remains untouched, not a valid corrected candidate.
- Expand the [release notes](release_notes/release_notes_v0.1.0-internal.11.md)
  around gene-informed primer pairs, source-aware transcript inspection, TSS
  workflows, vector reports and package parity. Keep exact-SHA acceptance and
  experimental validation separate from implemented features and older CI.
- Recheck `gentle_rs_2_main`: it already equals `main` at `e1c7dfb2`; no new
  merge changes are required. Preserve unrelated paper and poster work.
- Require prompt post-release development-version rollover through `AGENTS.md`
  and the release checklist, without automatic tagging or publication.
- At the owner's follow-up request, embed the isoform primer-pair poster in
  README and retain its native SVG and source/interpretation notes in the
  figure catalog. Label it as a conceptual explanation, not computed evidence.
- Verification on macOS, `e1c7dfb2` plus this version/docs/figure update: four
  release-version tests, 48 release/package/container policy tests, locked
  offline Cargo metadata/check, format and whitespace checks pass. The rebuilt
  GUI reports `.11`; debug linking warns about large `__eh_frame` unwind tables
  but succeeds. SVG byte identity, XML/local links and the rendered README-size
  preview were checked. No full-suite, native Windows/package or benchmark run.

## 2026-09-20 - Integrate Glen's PATZ1 GUI Benchmark

- Integrate Glen's two benchmark/evidence commits through
  `9a0b9e88da34986923cd959625b54b410f7127f5`, based on `6aa71b11`, while retaining
  the subsequent portability and reviewed-result handoff repairs.
- Add opt-in authentic PATZ1 construction, hydration, four-size frame and resize
  smoke coverage through the real sequence-bound report loader. Preserve the
  fixture-manifest series identity and separately recorded project/report hashes.
- Prioritize release-like native profiling without the snapshot writer,
  startup/first-open and event/repaint analysis, and a prebuilt runner for `.12`.
  Make caching and other runtime changes conditional on measured hotspots.
  Glen's retained Linux measurements are historical external evidence, not
  timings reproduced on this merged checkout or general GUI acceptance.

## 2026-09-20 - Reviewed Repair Boundaries And Complete Draft Limits

- Count all UTF-8 bytes of a reviewed-result draft, including the command,
  previous-command prefix and framing. Exact-limit input is accepted; overflow
  and oversized results leave the draft intact without sending or approving work.
- Remove the unsupported assembly-versus-catalog-key checks and restore distinct
  identifier fixtures. Keep source/locus assembly, hashes, geometry and live
  anchor checks; independent anchor-to-assembly proof remains an explicit gap.
- Restore the established shared-shell escape grammar and quote the resolution
  caller. Missing path-like JSON arguments now produce file-read diagnostics.
- Exercise raw traversal at export and both receipt readers before normalization,
  add a native-Windows path probe, and prove canonical annotation paths still
  identify their fixtures. Retain writable PDF synchronization and strict hashes.
- Extend the input audit to workflow references and all tracked JSON digest
  records; distinguish three confirmed raw-hash gaps from ten consumer-audit
  candidates. No scientific fixtures, receipts or checkout rules were changed.
- Validation on macOS, `dbb305a7` plus this repair: 92 focused Rust tests and
  nine LF/CRLF checkout tests passed; one artifact-generation test was explicitly
  ignored. Locked Cargo check, formatting and whitespace checks passed. This
  was not a full-suite or native-Windows run; the Windows-only probe is pending.

## 2026-09-20 - Inner-Agent Transcript Assay Result Handoffs

- Add an explicit, bounded **Use reviewed result in next prompt** action for
  local structured command results. The inner agent can now receive reviewed
  feature-query, feasibility and transcript-panel rows instead of guessing from
  execution-receipt hashes; oversized results fail without truncation, nothing
  is sent until the next request and the handoff is never execution approval.
- Teach the bridge and authentic PATZ1 tutorial to use this iterative handoff
  across feature discovery, feasibility, design and panel review while retaining
  the 13-Ensembl design universe, unresolved distinctions, specificity gaps and
  separate approvals. Checkout preparation and the locus-report file picker
  remain explicit user actions, not fictional agent capabilities.

## 2026-09-20 - Windows Root-Cause Guidance And Input Coverage

- Trace Windows run `35461010366` to six causes: one LF-bound input, a
  cross-platform assembly/catalog regression, PDF flush rights, shell quoting,
  canonical path spelling and a normalized-away traversal test. Three PDF
  failures also caused two poisoned-lock failures, not ten independent defects.
- Require the portability checklist in `docs/testing.md` through `AGENTS.md`,
  including raw-path tests, distinct identity namespaces and native acceptance.
- Extend the existing LF/CRLF checkout test to follow retained adapter input
  fingerprints and verify their exact digests, not only output bytes. Preserve
  scientific fixtures and recorded hashes; other unpinned inputs remain tracked.
- All nine checkout tests, locked Cargo check, formatting and whitespace checks
  pass locally. Removing only the input LF rule in a disposable negative control
  reproduces the exact Windows digest. Native Windows execution remains pending.

## 2026-09-20 - GUI Usability Acceptance Follow-up

- Reproduce the current upstream TSS tutorial failure at the unreachable TFBS
  control, then re-verify the restored native-window, worker-stack and root
  repaint fixes in two independent network-isolated 18-step GUI runs.
- Record exact binaries, focused deterministic gates, the unresolved `.11`
  package-version/tag mismatch and a bounded `.12` usability backlog in
  `gui_usability_acceptance_20260920.md`. Passing the synthetic lifecycle is
  explicitly not a general GUI responsiveness verdict.
- Extend the optimized GUI audit with an authentic public PATZ1 project (20,802
  bp, 75 loaded features, 13 Ensembl transcripts and 17 Ensembl/RefSeq source
  records), four viewport sizes and first-frame-after-resize timings. Keep
  headless CPU paint costs separate from native X11 resize-to-semantic-update
  latency; the latter remains visibly above an interactive frame budget.

## 2026-10-08 - Keep Physical-Rack Exports Reachable In Compact Windows

- Bound the Rack grid to the space above its footer so a `820 x 520` native
  Rack window keeps label preview and physical-carrier exports reachable.
  Large racks continue scrolling inside the existing grid viewport; persisted
  rack content, drag/drop semantics and engine-owned exports are unchanged.
- Wrap rack/profile/template/blocked controls, condense the four-card help strip
  to one interaction summary at compact height, and split the footer into clear
  `Labels` and `Physical carrier exports` groups. This is presentation-only and
  adds no engine lookup, biological decision or background work per frame.
- Extend the Gibson Physical Rack tutorial and GUI reference with the compact-
  window check. Retain native before/after captures and compare the unchanged
  GUI Criterion profile before claiming no latency regression.

## 2026-09-19 - Final Windows TSS And Path Portability Follow-up

- Open rendered PDFs with write permission before durable synchronization,
  compare unsupported-annotation errors with the canonical manifest path and
  force LF checkout for the checksum-bound Glen adapter input.
- The initial repair also broadened shell escaping, homogenized a catalog/assembly
  fixture and added a defensive parent predicate without repairing the normalized
  traversal test. The September 20 follow-up corrects those shortcomings.
- The ten named failure tests passed locally on macOS after that initial repair.
  That was not Windows acceptance, nor proof of the changed shell/identity
  contracts; native Windows confirmation remains pending.

## 2026-09-19 - Published Release Version Guard

- Accept the Cargo version as either the current candidate or published
  baseline within the roadmap's Release Gate section, rather than falsely
  requiring the published `.10` to remain a candidate. Keep exact-version
  matching and all other metadata checks; synthetic LF/CRLF regressions reject
  wrong versions and unrelated historical mentions. No version or tag changes.

## 2026-09-19 - Release Evidence and .11 Verification Handoff

- Recheck the published `.10` outcome: Windows packaging succeeded, macOS was
  cancelled, Linux failed, aggregate validation/publication were skipped and
  no release assets were attached. Keep post-tag fixes separate from `.10`.
- Correct workflow-ref/repository selection and retain the observed CI IDs:
  Windows verified the earlier tutorial LF fix, but native acceptance of
  `36ba15a0` remains pending. Document fresh collection IDs after the TSS
  gene-identity change and native Windows annotated-export checks for Glen.
- Prepare, but do not dispatch, one-SHA native CI/container/package commands.
  Correct the supplied review's counts (59 directly Unix-gated tests, 26 in
  engine tests) and receipt assumption (no repository field in current JSON;
  retain repository/run URLs alongside it). Renumber the duplicate primer
  similarity decision to DEC-049 without changing its policy.
- Validation: documentation whitespace checks and session-close hygiene
  (four OK, two warnings: intentional dirty worktree and manual plan-fidelity
  review). No push, tag, workflow dispatch or scientific regeneration.

## 2026-09-19 - Ambiguous TSS Gene-Link Diagnostics

- Warn when a matching label-only transcript has conflicting same-source/same-strand gene IDs, retaining label grouping, output identity and approval rules; deterministic regressions cover both strands, case-insensitive queries and unrelated ID-query suppression.

## 2026-09-19 - Source Comparison in DNA Map and Splicing Structure

- Extract binding-checked genomic-to-local annotation projection into
  `gentle-engine`; the locus inspector and new native panels reuse it. Preserve
  full-chain identity, CDS/phase alternatives, annotated starts, source records
  and provenance; reverse-complemented negative-strand loci are not reversed twice.
- Add read-only source-comparison panels to the standard linear DNA map and
  Splicing Expert Structure tab, sharing filters/highlights and DNA viewport.
  Selection highlights complete-chain matches; double-click fits a chain
  without assigning PCR selection. External annotations never become loaded
  features or change the transcript/primer-design universe.
- Extend authentic PATZ1 tutorial checkpoint G1 and Glen's screenshot request
  to both native surfaces. Circular overlays and persisted display preferences
  remain out of scope; live GUI acceptance is still pending. The existing
  actionable Structure canvas retains its full-locus layout rather than being
  silently re-scaled to the new comparison panel's DNA viewport.
- Initially compared presentation assembly with the anchor catalog key; the
  September 20 repair removes that invalid cross-namespace check. Source/locus
  declarations are checked, but independent anchor assembly proof remains open.
- Verification: 10 engine projection/identity tests, five annotation-adapter
  tests (including real PATZ1), and five locus-inspector tests pass. Locked
  offline `cargo check`, formatting, whitespace and tutorial catalog/manifest
  checks pass. Two Python tutorial tests pass; the optional CLI replay is
  skipped. Full-workspace and live GUI acceptance were not run.

## 2026-09-19 - Windows CI Path and Fixture Portability

- Serialize native paths as JSON strings in reference/helper/CUT&RUN test
  catalogs and quote shared-shell path arguments. Add host-independent
  regressions for Windows drive, UNC, verbatim, whitespace and apostrophe
  spellings instead of relying on POSIX temporary-directory names.
- Fix TSS export directory validation on Windows: append the root to a drive
  or UNC prefix before inspecting it. Preserve ancestor/symlink, traversal,
  fresh-destination and receipt checks; no scientific outputs are rewritten.
- Preserve LF bytes for checksum-bound TSS/context fixtures and exact
  probe-adapter snapshots, with actual LF/CRLF checkout regression coverage.
  Correct platform-specific test assertions, close the saved-project fixture
  handle before atomic replacement, apply the read-only catalog fixture on
  Windows too, and serve the synthetic Ensembl region response over loopback
  rather than using a filename containing Windows-invalid colons.
- Validation on macOS: 209 affected cases pass in the batch; the remaining
  Ensembl case passes directly through Cargo (the Python launcher's sandbox
  denies its loopback socket). Three new Rust regressions, the existing export
  symlink guard, nine checkout tests, `cargo check --locked`, formatting and
  whitespace checks pass. Native Windows CI and the full workspace suite still
  require a fresh run; these checks do not claim Windows acceptance.

## 2026-09-19 - Authentic PATZ1 Tutorial and Source-Aware Transcript Display

- Replace the 04.08 toy walkthrough with pinned public human PATZ1 data:
  13 Ensembl 116 transcripts and four versioned RefSeq mRNAs on GRCh38.
  Retain exact source bytes/hashes, retrieval instructions and an independent
  RefSeq genomic-sequence check of the negative-strand Ensembl import.
  Offline preparation plans but does not execute primer design or BLAST.
- Add Ensembl, RefSeq, shared full-exon-chain and source-only views to the
  Splicing Expert locus inspector, using the existing portable source join.
  Preserve distinct CDS/phase rows, exact accessions and missing-provider
  uncertainty. Display filters do not change the design universe or exports.
  SVG exports use the same full-chain membership with visible labels/colours,
  while retaining complete source/version details in hover text.
- The authentic Primer3 2.6.1 development replay selected seven primer pairs:
  all 13 mature-cDNA classes covered, nine class pairs unresolved, correctly
  a partial discrimination panel. RefSeq records remain comparison context,
  not silently assessed targets. Whole-reference specificity, live GUI/Glen
  screenshots and laboratory acceptance remain pending. Relabel the older
  synthetic CLI chapter explicitly as a regression example, not PATZ1 biology.
- Verification: source-join, adapter/strand and GUI-presentation regressions,
  SVG semantics, supplied-binary offline preparation, real Primer3 replay,
  `cargo check`, format/whitespace and 29-chapter tutorial-check pass. The two
  existing stale human-review warnings remain; no renewed human sign-off is
  inferred. Public fixture provenance and live screenshot request are retained.

## 2026-09-19 - TSS Tutorial Native-Window Acceptance Fix

- Give native DNA sequence viewports the same `1200 x 860` initial working
  size and `820 x 520` minimum used by hosted viewers. The 18-step synthetic
  TSS tutorial otherwise opened its locus in an inherited `800 x 600` child
  viewport. Also give the resizable toolbar panel a bounded 30%-height initial
  allocation; its old content-sized first pass left later action rows outside
  the visible scroll viewport. Together these changes keep the registered
  `TFBS scan` target reachable by ordinary X11 input.
- Add regressions for the native viewport builder and toolbar-panel height
  bounds. These changes affect initial window presentation only; sequence
  state, toolbar operations and scientific verification contracts are
  unchanged.
- Run TSS preview/materialization work on a named 16 MiB worker stack and show
  a bounded GUI error if worker creation fails. The live binary previously
  inherited Rust's 2 MiB thread default and could abort while cloning the
  project snapshot even though Cargo-driven tests inherited the repository's
  larger `RUST_MIN_STACK` setting.
- Wake the root viewport when a collection-open request originates in a child
  DNA viewer. Without that cross-viewport repaint, an idle root left the
  validated request queued and no subject-bound member windows appeared.

## 2026-09-19 - Splicing Intent and Collection Smoke Regressions

- Separate the Splicing Expert intent tests from DNA-viewer reasoning-cache
  initialization: disable the unrelated overlay in the pending-window routing
  fixture and snapshot the initialized viewer in the controller fixture. Keep
  full project-state equality checks, plus/minus coverage, retained inspection
  state and subject-bound cancellation assertions.
- Exercise `--tss-collection` as an alternative to `--seq-ids` in glossary flag
  smoke tests for primer specificity, restriction scanning and digestion. Keep
  the parser's mixed-subject rejection and approval requirements unchanged.
- No runtime, biological, persisted-format or generated-artifact changes.

## 2026-09-19 - Complete Transcript-Panel Inspection

- Replace the GUI's first-40-transcripts/first-24-assays matrix and first-80
  band-row truncation with independent page controls. Selected-pair transcript
  outcomes are paged too, retaining every stored row without expanding the
  number drawn at once. Paging leaves report data and exports unchanged.
- Show the shared experimental-handoff coverage explanation in both the gene
  study and transcript-panel views. Keep annotation records, exact mature-cDNA
  classes, UniProt-linked records, uncovered and unassessed targets distinct.
  Expose stored panel interpretation beside transcript IDs and label missing
  matrix cells as not assessed. No primer selection, scoring or specificity
  rule changes; no complete-annotation, isoform-discrimination or order claim
  is inferred from a completed design objective.
- Extend tutorial 04.08 and Glen's G2/G3 acceptance request for coverage scope
  and large-panel navigation. Live GUI performance, authentic-reference
  specificity and the original paper-facing study bundle remain pending.
- The previously interrupted ten gene-study and eleven managed-command tests
  passed locally at the clean baseline `8284c4ca`; this closes that old local
  verification gap without substituting for independent acceptance.
- On the updated working tree, all 60 `transcript_assay_` regressions (including
  four new presentation tests), ten study tests and eleven managed-command
  tests passed. The Python tutorial suite ran 88 tests with 12 declared optional
  skips. Offline locked Cargo checks (default and `gui-test-support --lib`),
  formatting and whitespace checks passed. No full-workspace, native GUI,
  real-data or procurement acceptance is implied by these checks.

## 2026-09-19 - TSS Tutorial Lifecycle Acceptance

- Extend the synthetic TSS GUI contract from nine to 18 steps, including
  repeated member opening, cancel/confirm Forget, Undo and fresh inspection.
  An exact subject-bound DNA-window verifier detects missing or duplicate
  viewers; independent report and sequence checks remain the scientific oracle.
- Register Cancel, Edit and Undo semantic targets without adding an automation
  command path. Undo retains scientific-state authority and before/after facts;
  a visual window count cannot authorize or certify a scientific change.
- Save pending metadata before typed on-disk verification so registry removal
  is checked against current state, not the old project file. Explicit absent
  confirmation controls satisfy only standalone negative visibility checks.
- Add deterministic contract, identity, lifecycle and runner regressions.
  No live Xvfb or TP73 acceptance is claimed; save/restart and deliberately
  edited-member GUI checks remain on the manual checklist. No private data or
  biological algorithms changed.
- Verification: 15 focused Rust tests with `gui-test-support`, 31 Python
  runner/provenance/checkout tests, helper/CLI build, offline locked Cargo
  check, formatting and whitespace checks passed. Catalog/manifest regeneration
  and 29-chapter tutorial generation/freshness passed with online execution
  disabled. Two pre-existing human-review staleness warnings remain, as does
  the non-fatal macOS large-unwind-table linker warning.

## 2026-09-18 - TSS Tutorial Rebase Integration

- Retain main's saved-collection browser and offline GUI tutorial when rebasing
  the gene-identity fix. Refresh the public synthetic oracle's exact approval
  and sequence IDs from the engine-emitted preview, plus its source/manifest
  state assertions. DNA, coordinates, strands and memberships are unchanged;
  no saved user collection is migrated or implicitly reapproved.
- Extend the independent starter/oracle regression to check every sequence ID
  named by the GUI state verifiers, not just report fields and completion facts.
- Post-rebase verification: 24 TSS engine, four shell and four GUI-handler tests;
  the independent starter/oracle test, generated-tutorial check, two catalog/
  manifest consistency tests and 17 Python tutorial-runner tests all passed.
  Offline locked Cargo check, formatting and whitespace checks also passed.
  Live GUI and full-workspace acceptance remain separate.

## 2026-09-18 - TSS Gene Identity Follow-Up

- Resolve missing transcript gene labels from unambiguous same-source/strand
  ID associations before symbol filtering; retain distinct starts and original
  annotations. Group by resolved gene ID rather than display spelling, using
  case-insensitive labels only when no ID is available. Report conflicting
  labels without guessing a canonical name or borrowing across sources/strands.
- Preserve stored label-sensitive collections and their approvals without
  silent migration. Fresh grouping requires fresh approval and a new namespace
  when the old one is occupied. Add synthetic shared-engine regressions for
  symbol/ID membership, case variants, both strands, ambiguity, deterministic
  display and historical saved-collection bindings.
- Correct T3's earlier one-directional completion account. Glen's real
  TP73/DeltaNp73 and exact-revision GUI acceptance remain pending.
- Verification: 22 TSS engine tests, four shell tests and four GUI-handler
  tests passed, along with offline locked Cargo check, formatting and whitespace
  checks. Full-workspace and live-GUI acceptance were not run in this follow-up.

## 2026-09-18 - Windows Tutorial Verification Follow-Up

- Reproduce the two tutorial-index failures from Windows CI `35386839336` with
  a disposable CRLF checkout. Pin only the generated catalog and manifest to
  LF; retain strict byte comparison, with no tutorial/evidence regeneration.
- Compare the regulatory-fragment planning test's output path as a filesystem
  path, preserving the same expected destination across native separators.
- Record the already-committed semantic-ID lifetime fix `d9f75837`, retain
  main's T3 grouping/diagnostic fixes and refreshed tutorial oracle, and
  prioritize same-SHA CI/container/package and real-data acceptance before
  more `.11` features. No biological behavior or approval gate was changed.
- The new checkout regression failed for both generated JSON files before the
  fix and passed afterward. All 56 tutorial-checkout/release-policy/packaging/
  container Python checks, formatting and whitespace checks passed. Native
  Windows reruns and remote package/container acceptance remain separate gates.

## 2026-09-18 - Desktop Package Contents And Extraction Checks

- Stage the same seven desktop entrypoints and tracked resources on Windows,
  macOS and Linux. Windows no longer archives only `gentle.exe`; macOS includes
  CLI/MCP/script helpers and tutorial fixtures as well as the app. Keep downloaded
  caches out of all packages, including cargo-bundle's copied resource tree;
  retain the generated icon declared by the macOS app's `Info.plist`.
- Bind every staged package to its revision and file checksums. Check the mounted
  DMG or extracted archive away from the checkout, executing capabilities,
  entrypoint help/version commands and tutorial-manifest validation. Keep native
  CI and live GUI/scientific acceptance distinct from offline packaging tests.
- Add synthetic layout, ZIP/tar round-trip, removed-checkout relocation,
  missing-resource/binary, tampering and error-propagation tests to release-policy
  CI. Published `.10` archives, tags, versions and release permissions are unchanged.
- Validation: 13 packaging tests and 35 existing release-policy/container tests
  passed, plus workflow YAML/Bash syntax, whitespace and release-gate checks.
  The offline locked Cargo check was stopped during a fresh dependency build
  under concurrent build/disk pressure; no Rust source changed. Native package
  execution, live GUI checks and Glen's exact-SHA acceptance remain pending.

## 2026-09-18 - Internal .11 Review Reconciliation

- Correct the release notes, process, roadmap and gel documentation against the
  published `.10` tag `84f34a9e`: publication at 17:37:26 UTC occurred without a
  recorded exact-candidate verdict. Preserve Pending acceptance rows and name
  the failed release-container run; do not attribute later headless fixes or
  tutorial/vector-PDF integration to the tag. No tag or release was changed.
- Incorporate Claude's scope review against local `8597a6ee`: TSS endpoint,
  exclusion and gene-link fixes already landed in `085b98ec`, and the `.11`
  integration branch is merged. Prioritize packaging and exact-SHA acceptance;
  keep lab-dependent capture specificity/order readiness and calibrated cofactor
  ranking deferred. Record manual gel inclusion without claiming real-image QC.

## 2026-09-18 - Agent-Guided Transcript Primer-Pair Inspection

- Add shared, explicit `ui open|focus|close splicing-expert SEQ_ID FEATURE_ID`
  intents and MCP/catalog discovery. Reuse the existing annotation-first
  expert, preserve an already-open inspection, defer opening while its DNA
  loads and cancel only the matching pending/open expert. Closing never
  deletes a sequence, feature or report; headless calls report `applied=false`.
- Supply inner models a compact transcript-assay control card and expand the
  AI task playbook: resolve real feature IDs, distinguish common detection
  from isoform discrimination, review coverage and evidence, and require
  separate specificity/complete-oligo QA before reviewed ordering. No primer
  algorithm, biological acceptance threshold or order state is changed.
- Add synthetic route, MCP parity, plus/minus expert lifecycle and prompt
  parsing regressions. Live GUI/inner-model and scientific acceptance remain
  separate from deterministic tests.

## 2026-09-18 - Headless Container Build Resources

- Copy `icons/` into the Docker builder before compilation: `build.rs` checks
  these files even with GUI features disabled. This fixes the missing-resource
  failure in container run `35377537228`, without adding GUI dependencies or
  icons to the runtime payload. Full image-build acceptance remains with CI.
- Check that every embedded-resource directory declared by `build.rs` has a
  matching Docker copy before compilation; reproduce the missing-icons failure
  before the fix. Release tags and published artifacts are unchanged.

## 2026-09-18 - TSS Collection Browsing And Synthetic Acceptance

- Add read-only `ListTssCollections` / `promoters tss-list`, with sorted registry
  metadata and explicit not-checked, legacy and invalid states. Discovery does
  not hash member sequences or silently validate/migrate a collection.
- Add a refreshable collection browser to the TSS workspace; explicit inspection
  remains asynchronous. Selection clears old validation/confirmation, and
  displayed validation expires after project-instance or structural changes.
- Add synthetic plus/minus starter and independent approved oracle workflows,
  semantic controls, and a nine-step typed Linux GUI acceptance contract using
  the shared validating collection report. The workspace is scrollable.
- Document separate manual open/save/reopen, stale-member, confirmed forget and
  undo acceptance. Deterministic tests are not Linux desktop or live TP73 proof;
  those acceptance runs remain with Glen. No generic MapCollection was added.

## 2026-09-18 - TSS Workflow Review Follow-Ups

- Share exact transcript endpoint interpretation between TSS inventory and
  extraction: support both reverse-join encodings without promoting clipped
  first exons, fuzzy starts or mixed strands to exact TSSs.
- Group mixed gene-ID annotations only through unambiguous source/strand-bound
  gene-label links; retain original feature provenance. Separate locus-level
  unassigned transcripts from requested-gene exclusions, preserving legacy
  report readability and stored collection bindings.
- Expose validated TSS subjects on restriction-scan, digest and primer-specificity
  shell routes as well as TFBS. Preserve digest approvals, member freshness and
  primer-report requirements; no generic MapCollection is introduced.
- Add background collection inspection and explicitly confirmed metadata-only
  forgetting to the existing TSS GUI workspace, with copied JSON, stale
  diagnostics and retained-sequence/name-collision guidance. Add deterministic
  engine, shell and GUI-handler regressions; live TP73 acceptance remains Glen's
  separate task.

## 2026-09-18 - Gene-Informed Primer-Pair Study Workspace

- Continue `.11` on `gentle_rs_2_main`, fast-forwarded to local `main` at
  `8597a6ee`; no `.10` release, version, tag or publication changes.
- Add `Gene assay study` to the existing PCR Designer and a direct entry from
  Splicing Expert. Inspect saved typed plans, declared evidence and missing
  assessments, transcript scope, automatic recommendations and explicit
  overrides without inheriting execution authority from imported files.
- Present both selected primers on a mature-cDNA axis, stored per-transcript
  product predictions and selection evidence. Distinguish source-sequence
  comparison panels from plan-bound results; rename the candidate sequence
  table so it no longer implies order approval. Biological calculations and
  persisted report fields are unchanged.
- Reuse shared normalization, planning, approved workflow execution and
  canonical dossier export. Separate planning review from exact-workflow
  review, invalidate review on edits, and use managed background tasks with
  progress, cancellation, receipts and stale-project protection. Require new
  output directories and reject reused panel identities.
- Add catalogued manual/hybrid tutorial [04.08](tutorial/04-08_gene_assay_study_gui.md),
  a supplied-binary offline preparation helper, and a
  [dated GUI acceptance result](gene_assay_study_glen_acceptance_20260920.md).
  Reuse the public PATZ1 fixture without weakening it: comparison panels do not
  establish feasibility of the stricter separate study plan, and the teaching
  dossier remains pending. Original paper-facing source inputs, live GUI
  screenshots and human/experimental approval remain outstanding.
- Verification: Python tutorial suite (86 tests, 12 optional skips), supplied-CLI
  helper replay, catalog/manifest and formatting/whitespace checks passed.
  Initial Rust tests found a stale-plan attachment defect; committed-revision
  receipts and a post-commit-edit regression address it. Final Rust rebuild,
  semantic-feature check and generated-tutorial rerun remain with Glen at the
  user's request; see the [exact handoff](gene_assay_study_gui_plan.md#verification-handoff).
  This is an implementation slice, not a release or scientific acceptance.

## 2026-09-18 - Genuinely Headless Container Distribution

- Build only CLI, MCP and the examples helper with Cargo default features
  disabled; remove GUI and embedded JS/Lua compilation and redistribution from
  Docker. Preserve the native installer feature set and engine contracts.
- Retain the Python wrapper, scientific helper tools and runtime assets; ship
  fonts for headless figure export without a desktop or VNC stack. Reject removed
  launcher modes explicitly and preserve argument-safe MCP/Apptainer dispatch.
- Publish one headless image under `cli`, `<tag>-cli`, `<tag>` and `latest`;
  stop refreshing GUI tags. Record disabled default features and exact binaries
  in the build receipt, preserving candidate binding and owner publication gates.
- Add offline launcher/workflow regressions and a resolved-dependency guard;
  CI also checks entrypoints, missing runtime libraries and omitted binaries.
  Actual reduced-container build and memory acceptance remain with container CI.

## 2026-09-18 - Internal .11 Integration Review

- Start `codex/internal.11` without changing `main`, package versions or `.10`
  release acceptance. Merge Glen's tutorial commit `cfd83bcc` with its history;
  selectively port vector-PDF commits `14f00836` and `00c9fa93` with attribution.
- Fix two tutorial-review findings: fallback headings now retain complete
  accessions, paths, coordinate ranges and instructions; terminal wrappers,
  GUI Shell syntax, UI-opening effects and separate process state are explicitly
  distinguished. Keep generated agent examples review-only and regenerate the
  affected chapter text from the shared generator.
- Correct fractional vector-PDF page dimensions in both the audit and
  multipage renderer; add geometry and failed-later-page preservation tests.
  Reuse the raster backend's font-family preferences after visual review
  exposed proportional-font substitution for `monospace` on macOS; add an
  actual used-font-identity parity regression for all three generic families.
  Existing raster PDF defaults and biological scoring remain unchanged.
- Record the [`.11` implementation slices](internal_11_plan.md): dedicated
  typed capture GUI, reference-bound permitted-multilocus specificity, optional
  expression/array ranking, reviewed order handoff and the eight-gene public
  replay. These capture extensions are planned, not implemented or approved
  for procurement. Assess the older RefSeq patch separately, rather than
  silently broadening assembly matching in a PDF integration.
- Verification: 32 tutorial Rust tests plus the standalone 28-chapter generated
  check; 56-entry catalog and manifest checks; 6 vector-PDF tests, 38 raster/TSS
  export tests, 10 CLI rendering tests and the opt-in synthetic export passed.
  Python checks passed 43 compositor cases and 73 tutorial cases (11 optional
  skips). Default locked Cargo check, formatting and whitespace checks passed.
  Poppler confirmed text extraction, font embedding, two-page ordering and no
  raster images in the CLI vector composition; both pages were visually reviewed.
  Two stale human-review warnings and the macOS large-unwind-table linker
  warning remain. Full-workspace, live GUI/agent and real-data acceptance were
  not run; these implementation checks do not approve a release.

## 2026-09-17 - Windows ClawBio Parity Fixtures

- Replace the affected workflow/path and PNG-summary Bash fixtures with native
  Python fixtures, preserving literal workflow-file arguments and native paths.
  Retain the artifact assertions and separate real SVG rasterization tests.
- Bind compatibility diagnostics to actual GENtle arguments rather than a
  one-token executable assumption; cover interpreter, Cargo, container and
  state-file prefixes without losing the full executed command.
- Windows CI rerun remains required; local wrapper tests are not Windows
  packaging or scientific acceptance.

## 2026-09-17 - Human-Readable Three-Interface Tutorials

- Reorder generated chapters around learner outcome, prerequisites, a full
  at-a-glance path and the walkthrough before parameter/provenance reference.
- Keep GUI, installed-CLI/GUI-Shell and review-only inner-agent examples beside
  each operation. Generated agent prompts ask for the exact command and
  expected result but never authorize or perform execution.
- Add optional concise step titles and rationales to the existing v4 tutorial
  source contract. Preserve backward readability and derive safe fallback
  headings without reusing truncated prose as section titles.
- Replace Help's opening provenance paragraph with compact quick facts; retain
  complete canonical provenance at each generated chapter's end.
- Put task choice first on the tutorial landing page, add quick reader metadata
  for the Simple PCR and cDNA/genomic dotplot guides, and embed the existing
  public Simple-PCR walkthrough captures in its hand-written companion.

## 2026-09-17 - Transcript Capture Discovery

- Add gene-agnostic, shared-engine exact-site discovery across annotated
  transcript sets, with explicit primer roles/windows, independent budgets
  and sharing permissions. Preserve legacy terminal-exon RT-pool behavior.
- Persist source-bound capture reports with omitted bases, retained-sequence
  equivalence, all retained-candidate occurrences and stage-aware fixed-oligo
  diagnostics. Expose the typed operation and shared shell/introspection path.
- Declare the capture command's MCP `op` projection in glossary metadata and
  refresh the parity matrix, including the merged TSS collection routes.
- Keep specificity, actual amplification, order handoff and real-gene
  acceptance explicitly unassessed; see `transcript_capture_pools.md`.
- Keep each capture target's candidate-retention quota bound to actual target
  coverage, not merely permission to share. Cover unequal transcript-set
  sizes so one target cannot displace every candidate for another.
- Document the local release-bound order/orientation review separately from
  experimental acceptance: a terminal-exon site is not necessarily a 3-prime
  UTR site, and exact binding coverage does not establish intact CDS capture.
- Clarify the existing terminal-exon/capture pool self- and cross-interaction
  checks and the separate Primer3 thermodynamic follow-up. Complementary-base
  runs are not hairpin/dimer Tm values; complete oligos, reaction stages and
  explicit chemical assumptions remain necessary for review.

## 2026-09-17 - TSS Collection Snapshot And Truncation Review

- Replace cache-sensitive source/member hashes with versioned authoritative
  sequence/anchor snapshots. Preserve reload/recompute reuse; fail closed on
  edited members or legacy snapshots. Add undoable metadata-only forgetting,
  retaining member sequences and lineage.
- Reject clipped transcript starts using genomic bounds and preserve 5-prime
  truncation during linear extraction, including removed first exons. Surface
  excluded annotations explicitly; retain exact starts with fuzzy 3-prime ends.
- Add typed `TssCollection` map subjects and shared-shell `--tss-collection`
  scanning, validating all members before analysis/output. Expose diagnostic
  rows in the existing GUI and document recovery and historical-data limits.
- Add prepared GenBank/separate-process, recomputation, plus/minus clipping,
  legacy/undo and stale-scan regressions. Glen's real TP73/DeltaNp73 GUI and CLI
  acceptance remains pending; synthetic tests do not replace scientific review.

## 2026-09-17 - TSS GUI Discovery Parity

- Register both TSS inventory and approved materialization in the GUI
  menu/palette oracle, preserving their prominent capability declarations.
- Add a command-palette launcher for the existing transcript-start preview and
  approval form. Require an explicit DNA subject and reuse open or lazy-loading
  viewers; launching never approves or creates a TSS collection.
- Cover missing subjects, pending/existing viewers and non-DNA refusal without
  weakening the capability-parity checks.

## 2026-09-17 - Explicit Prepared Transcript Index Availability

- Reject GenBank/XML whole-genome transcript inventory requests with typed
  `Unsupported` diagnostics rather than empty records, even when an old
  transcript sidecar is cached. Prepared inspection no longer calls such
  sidecars ready. Valid empty GTF/GFF indexes and on-demand rebuilding remain.
- Preserve the error through promoter-background preflight before BLAST/cache
  reuse. Interval enrichment also reports unsupported indexing; extraction
  keeps sequence output and its existing explicit annotation warning.
- Add offline synthetic index, extraction and promoter-caller regressions.
  Clarify prepared-index versus loaded-feature TSS scope without changing
  derive-then-map semantics. Live TP73 GUI acceptance remains with Glen.

## 2026-09-16 - BLAST Admission, Queue And Cached Status

- Move async BLAST executable preflight onto the worker, using bounded,
  cancellable probes. Capture only bounded BLAST settings, not the full project,
  journal or undo/redo. Start v2 explicitly reports preflight pending; final
  diagnostics and request/result hashes remain inspectable through status.
- Agent Assistant Run and typed BLAST commands select the shared async route
  with unchanged query/options. Preserve synchronous CLI/script behavior.
- Bound the existing FIFO to 64 waiting jobs; use numeric same-time ordering,
  advance on worker completion/failure, and distinguish requested cancellation
  from termination. Do not publish success after pre-publication cancellation.
- Make BLAST status/list observation-only, including saved interrupted receipts.
  Start/cancel persist compact receipts without copying full search reports;
  retrieve/export results before host exit. Keep legacy receipts readable and
  process-scoped MCP continuation intact; no durable resumption is claimed.
- Add synthetic admission, queue, options, cancellation, observation and agent
  feedback regressions. Compilation/test execution is deferred to main at the
  owner's request; general command queuing and live GUI acceptance remain open.

## 2026-09-16 - Verified Promoter-Cofactor DNA Annotation

- Add shared saved-motif feature preview and explicit digest-approved attachment.
  Verify source-row provenance, structured catalog assembly/taxon, exact local
  reference DNA and strand-aware projection; reject stale inputs and duplicate
  attachment. Reuse ordinary feature curation and undo/redo, retaining raw
  scores and lossless saved-region evidence. No downloads or coverage inference.
- Add preview/target/confirmation controls to the existing cofactor browser,
  with engine-path and rendered-button tests. Keep unstranded evidence as regions
  because the simple feature editor cannot represent unknown direction.
- Extend the offline tutorial through local synthetic reference preparation and
  CLI feature attachment. Let its metadata guard accept both pending and valid
  named/dated human reviews. Native desktop/IRF9 scientific acceptance remains
  a human follow-up; automated checks do not sign it off.

## 2026-09-16 - Node 24 GitHub Actions Runtime

- Migrate CI, release-candidate, installer and container action references to
  verified Node 24 major versions, including Docker and GitHub Release actions.
  Keep the already-compatible attestation and Rust-toolchain actions unchanged.
- Preserve build flags, artifact layout, cache keys, permissions and explicit
  publication gates; do not enable insecure Node 20 fallback or runtime forcing.
- Add an offline workflow-reference guard and document runner requirements.
  Local builds/tests are deferred to GitHub at the owner's request; hosted
  packaging acceptance is still pending.

## 2026-09-16 - Agent Interface Translations

- Extend all eight GUI language catalogs across Agent Assistant and Agent
  Systems configuration: controls, tooltips, template names, bundled provider
  descriptions, setup guidance, screenshot review, response details, command
  results and execution states. Keep custom catalog prose and machine-facing
  records unchanged; wrap configuration rows for longer translations.
- Add catalog/key/placeholder guards and offline rendered-GUI tests across the
  language set, including unchanged command, preflight, response and clipboard
  JSON assertions. Placeholder formatting never reinterprets braces in inserted
  user/provider text.

## 2026-09-16 - Preview-Bound TSS Sequence Collections

- Add exact annotated-start inventory, approved atomic derivation and persisted
  collection inspection through shared engine/shell/MCP operations. Retain gene,
  source, strand and transcript membership; block incomplete flanks, ambiguous
  annotations, stale previews and collisions rather than guessing or overwriting.
- Add a DNA-viewer preview/selection workspace and collection-targeted native TSS
  window intents, with background validation/loading and existing-window reuse.
  Inner-agent guidance names this route for German and English TSS requests.
- Add an explicit, bounded preview-to-prompt handoff so the agent can use returned
  IDs/digests without silently disclosing command output or approving execution.
- Preserve transcript-oriented DNA, readable coordinate titles, projected exons,
  genomic anchors and parent lineage without claiming verified report provenance.
  Existing TFBS collection scans remain optional. Loaded-locus annotation scope
  is explicit; no whole-genome enumeration or new generic map executor was added.
- Add synthetic engine/shell/GUI regressions and a focused
  [walkthrough](tss_workspace.md). Real TP73 GUI/agent acceptance remains external.

## 2026-09-15 - Report-Bound Promoter-Cofactor Regions And Tutorial

- Reuse `regions capture` for selected cofactor anchors, retained hits and
  promoters. Preserve raw scores, source coordinates, strand, promoter/gene
  links and separate sample/control summaries in digest-bound source reports;
  support existing exact-anchor forward/reverse projection without downloads.
- Flag edited query forms while retaining the actual displayed threshold and
  report-bound copy/save behavior. Keep overview/detail, original statistics,
  fixed-floor counts and missing-versus-zero semantics explicit.
- Give only the opt-in real-Parquet correctness test a 120-second request
  budget; production defaults, limits and fail-closed deadlines are unchanged.
- Register group 08 tutorial 08-14 with shared synthetic fixture metadata and a
  real CLI/Parquet replay, plus an optional coordinate-selected IRF9 appendix.
  Native GUI/human acceptance and explicit DNA-feature attachment remain pending;
  summarized depth is not reconstructed as coverage.

## 2026-09-15 - Audited Vector TSS PDF Peer

- Add explicit `vector_pdf` TSS-profile export alongside the unchanged
  raster-backed `pdf` compatibility path. The new representation keeps vector
  geometry and embeds selectable text, with backend, dimensions, source SVG,
  lockfile and used-font identities recorded in the receipt.
- Keep interaction claims representation-specific: SVG retains per-hit title
  hover, while the PDF is static. A PDF may locally rasterize SVG features its
  backend cannot represent; it is not advertised as a browser substitute.
- Add `svg-vector-pdf-set` and a `--pdf-representation vector` compositor path
  so final multipage locus/TSS reporter bundles can use the same audited vector
  representation rather than only their component TSS pages.

## 2026-09-15 - `.10` Notes And Scientific Regeneration Input Gate

- Refresh the `.10` draft with corrected TFBS tails/scaling, imported-hit
  triangles, annotated-format parity and reference/agent hardening. Distinguish
  implemented features from pending final-SHA, installed-package and scientific
  acceptance. Tagging, workflow dispatch and publication remain owner actions.
- Address Claude's supplied regeneration review by requiring a complete,
  hash-bound input set and the previous machine-readable report before a
  before/after claim. Audit the historical 58-window/30-track/13-selection Git
  inputs without restoring scientific outputs; document the still-missing
  original scoring and locus bindings. No scores or published bundles change.

## 2026-09-15 - Cross-Platform Release Lockfile Identity

- Pin `Cargo.lock` to LF so raw-byte candidate receipts survive Windows-style
  checkout conversion. Preserve the dependency graph and strict digest checks;
  no dependency update or lockfile-content change is involved.
- Test both checkout policies using the repository's actual attributes, plus
  deliberate missing-rule and post-checkout modification failures. Clarify that
  retagging triggers container checks, while desktop installer validation needs
  explicit dispatch and defaults to no publication.

## 2026-09-15 - Windows PATZ1 Tutorial Evidence Identity

- Pin the PATZ1 probe and composed isoform-evidence JSON fixtures to LF on
  checkout. Windows CRLF conversion changed the probe input's SHA-256 and
  therefore the tutorial's retained common-region/SYBR report provenance.
- Check the fixture digest against retained provenance and compare all three
  freshly generated PATZ1 assay reports in the focused workflow regression.
  Preserve byte-exact engine hashing and strict tutorial checks; no scientific
  inputs, scores, selected assays or generated artifacts are changed.
- Add a portable checkout replay to every selected CI platform: the existing
  binary validates both LF and Windows-style CRLF local checkouts without a
  second Rust build. Synthetic harness tests cover hash drift, explicit LF
  protection, binary preservation, source isolation and failed/timeout checks.
  This tests checkout portability, not a substitute for native-OS acceptance.
- The new CRLF replay exposed drift in the portable-regions BED export and
  synthetic occupancy input. Pin those bytes to LF and check the export's
  manifest digest and the figure's source digest;
  do not hide the mismatch with line-ending-insensitive receipt validation.

## 2026-09-15 - Contextual Availability Review Closeout

- Record Claude's user-forwarded follow-up on `c1eb0ef7`: the revised pilot
  design is accepted, the sticky-focus finding is withdrawn, and the initial
  no-test review is distinguished from the follow-up's 15 reported passing tests.
  Correct the stale second-review status in the
  [availability plan](contextual_action_availability_plan.md). No runtime,
  release-gate or deferred-scope change; live GUI acceptance remains outstanding.

## 2026-09-15 - Fragment-Candidate Glossary Smoke Fixture

- Give both CLI glossary smoke checks a synthetic typed request for
  `promoters fragment-candidates` instead of the generic empty JSON object.
  Cover the base route, quoted request/output paths, and continued rejection
  of `{}`. No parser validation, scientific behavior or generated artifacts change.

## 2026-09-15 - Background Agent Commands And Workflow Cancellation

- Agent Assistant Run and direct command submission admit genome preparation,
  operation/workflow JSON, macros/templates and a verified single study workflow
  to a headless command service. Probes, snapshotting and shell execution run on
  workers; the prompt draft is retained. Quick completions avoid a queued banner.
  Held commands have visible status/cancel controls independent of the model.
- Bind detached work to a non-persisted project instance, including across
  close/reopen with matching revision counters. Preserve exact command text,
  result hashes, original conversation attribution, terminal errors and separate
  computed/committed counts. Keep existing display/metadata merge protections.
- Add workflow/statement boundary progress and cancellation checks; forward
  operation and genome preparation callbacks through the shared shell. Cancelled
  workflows return errors, not successful partial result lists. Managed failures
  discard the unpublished engine delta; synchronous nontransactional callers keep
  their existing completed-prefix semantics. External files/resources are not
  rolled back. Shell preparation still journals once; dialog preparation is unchanged.
- Admission is bounded to four active commands and 32 retained receipts/results;
  engine-lock contention is reported without waiting. Interactive results above
  16 MiB are rejected before commit. Cross-thread runtime nesting is preserved.
  Remaining command families, durable jobs, pure cached BLAST observation and
  real T2T/GUI acceptance remain explicitly pending in the responsive-command plan.

## 2026-09-15 - Shared TSS Geometry And Bound Peak Seeds

- Move fixed TSS-window bounds, connected stretches and feature intersections
  into stateless `ComputeTssWindowGeometry` in the shared core. The similarity
  preparation script requires that operation and retains request/report/binary
  hashes; fixed similarity windows are not replaced by adaptive reporter inserts.
- Add optional explicit called-peak BED sources to reporter boundary proposals,
  bound to source lanes, hashes, assembly, cell line and declared caller/control
  settings. Stale/missing sources fail closed. Raw coverage and overlap labels
  never become seeds automatically; peak retention is not an independent vote.
- Keep all candidate variants transcript-oriented, including compact alternatives
  seeded from unstranded intervals. Add synthetic orientation, provenance,
  source-protection, legacy and real-CLI preparation regressions. No peak caller,
  private-data QA or regeneration of accepted scientific bundles is implied.

## 2026-09-15 - Transaction And BLAST Status Prerequisites

- Transactional workflow/candidate macros restore the pre-run project, journal
  and undo/redo history on statement, parse or nested-macro errors. Rollback
  advances revisions instead of resetting them, invalidating older detached
  work. The public workflow path still retains its failure lineage receipt.
  An unwind also restores engine state without swallowing the panic; external
  files, resources and running jobs are explicitly outside this guarantee.
- Retain private history checkpoints through immutable shared ownership, with
  copy-on-write when detached commits rebase them. Taking a rollback baseline
  no longer requires a deep copy of every historical project; current state
  and the journal still need copying. No persisted schema changes.
- Persist BLAST job transitions/prunes through auxiliary metadata mutation:
  keep restart recovery and dirty-state reporting, but do not invalidate a
  detached scientific result solely through a structural revision bump.
  Byte-identical status stores remain no-ops. Status reads still can persist
  transitions; cached observation and general nonblocking submission remain
  future slices of the [responsive-command plan](asynchronous_command_execution_plan.md).

## 2026-09-15 - Agent Helper Relevance And Attributable Feedback

- Rank bundled helper/vector matches by the current question, then the latest
  user message, then its assistant reply. Drop older turns from catalog search
  without removing them from conversation context; bound and deduplicate search
  terms while preserving short follow-up grounding and deterministic ties.
- Exclude manual/unattributed command receipts from model projection. Keep their
  local execution log and result display, count omissions, and retain the
  session, visible-turn, privacy and undo/redo safeguards.
- Add synthetic ranking, term-budget, stale-topic, attribution and live offline
  worker regressions. No async executor, polling or receipt-replay behavior is
  introduced; those remain separate follow-ups.

## 2026-09-14 - System-Wide Asynchronous Command Invariant

- Document DEC-048: prompt command admission and nonblocking status observation
  across every adapter, with explicit lifecycle/blockers and caller-side waiting.
  Asynchronous execution is GENtle's responsibility, not an agent's choice of a
  special command. Preserve approval, snapshot/commit and readiness semantics.
- Track agent-requested genome preparation and offline responsiveness/parity
  regressions as outstanding work. This is documentation only: no runtime fix,
  protocol change, interruption or restart of an existing preparation is claimed.
- Add the [responsive-command/workflow review draft](asynchronous_command_execution_plan.md):
  unify prepared buttons with explicit command input, suppress quick-result
  message noise and supervise whole workflows separately from conversation.
- Reconcile Claude's supplied review against source: prioritize confirmed macro
  rollback and BLAST status side effects, reuse existing runtime/detached workers,
  and retain slash-derived input. Preserve already-implemented display/metadata
  merging; do not replace it with blanket stale-result rejection. The revised
  plan remains documentation, not an implemented asynchronous execution fix.

## 2026-09-14 - Prepared NCBI Transcript Joins And Indexing Progress

- Integrate Glen's independent `edc776bc`, `f66aff41` and `a6916702` fixes:
  distinguish NCBI gene symbols from transcript names, group exon/CDS records
  by genomic sequence plus GFF3 relationship ID, and retain separate alignments
  of the same public accession. FASTA and tabular annotation indexing now
  updates progress at start/end and 8 MiB line-boundary checkpoints rather than
  every short line; cancellation uses those same byte-based checkpoints.
- Harden the imported joins for shared GFF3 `Parent` lists and child-before-mRNA
  input, retaining each parent's exon/CDS geometry and authoritative transcript
  identity. Child feature IDs/names and RNA parent IDs are not gene/accession
  substitutes. Add synthetic order, shared-parent, identity and cancellation
  regressions alongside the existing prepared-index tests.
- Existing prepared indexes require explicit `Reindex Using Cached Files`;
  reference files, retained reports and public scientific bundles are not
  silently refreshed. Keep the integrated source-coherent presentation; defer
  Glen's standalone comparison/page commits pending shared-engine reuse and
  stronger accession/index provenance. See the
  [integration decision](transcript_source_presentation.md#standalone-comparison-review).

- Generalize the collection launcher's typed app readiness presentation for
  the bounded menu/palette pilot. Disabled rows explain missing inputs; both
  palette paths reject disabled Enter/click and recheck state on dispatch.
  Imports and configuration remain independent of scientific input readiness.
- Add explicit gRNA Routine Assistant setup actions, distinct from import:
  candidate scans bind selected DNA, anchor scans collect validated boundaries,
  and oligo preparation requires an explicitly chosen stored guide set.
  Shared macro preflight uses explicit port-to-parameter mapping and the
  existing engine anchor checks. Project/binding changes invalidate gRNA
  execution readiness. No guide-design biology or release gate is changed.
- Keep catalog/template validation outside paint and cache immutable
  capability-descriptor lookup. Resolve the default preflight catalog as a
  packaged asset; no caller-selected import path is rewritten.
- Add inline synthetic readiness, mouse/Enter, project-change, gRNA binding,
  macro execution and descriptor-cache regressions. Native GUI and additional
  action families remain separate follow-ups in the roadmap.

## 2026-09-14 - Explicit Template Imports And Sequence Launch Subjects

- Patterns uses a refreshable background snapshot for both its directory tree
  and routine-import browser, reusing shared catalog validation without
  project-dependent planning during paint. Reuse startup asset resolution for
  checkout/macOS/Linux catalog lookup; explicit file/folder imports stay explicit.
- Use catalog titles, correct gRNA/CRISPR casing, and truthful "Import ...
  template" labels. Import remains available without selected DNA.
- Remove arbitrary sequence defaults from DNA-specialist launches and Gibson
  prefill. Explicit subject selection uses the engine's existing molecule-kind
  classification; generic sequence tools retain their broader input contract.
  The palette preserves its initiating subject across focus changes and rejects
  a closed origin or replaced project. Shared UI-intent summaries retain the
  launcher's missing-input explanation as well as the command identity.
  General disabled-row/submenu readiness
  and gRNA binding remain follow-up work, not part of this slice.
- Add synthetic catalog-cache/refresh, packaged-path and subject-selection
  regressions. No assay scoring, saved workflow identifiers or release gate changed.

## 2026-09-14 - Genome Discovery And Progress Ownership

- Correct Ensembl vertebrate discovery to use `pub/current/fasta/` and
  `pub/current/gtf/`, avoiding the missing legacy `current_gtf/` alias. Quick
  install and explicit catalog updates now use flat release directories for
  release 116 and later, matching the published layout. Existing catalogs and
  prepared genomes are not automatically rewritten or downloaded again.
- Keep preparation progress bound to the job's genome, catalog, cache and
  Reference/Helper scope. Selecting something else leaves the job running and
  links to Background Jobs rather than displaying its progress under another
  genome. Retain this identity after success/failure and use the actual task
  genome in Background Jobs even before its first progress message.
- Add offline URL-builder/discovery/install/update coverage and a synthetic
  worker/render regression for selection changes and completion ownership.

## 2026-09-14 - Source-Coherent Transcript And TSS Presentation

- Optional hash-bound Ensembl-entry/GFF3 sources now feed locus and TSS context
  requests. Shared physical exons and full exon-chain/CDS groups retain every
  source identity/designation without inferring a preferred biological TSS.
- Overview and detail pages share source-coloured TSS ticks, strand-aware deltas
  and hover provenance. Bounded omissions have one typed unassessed-coverage
  statement instead of repeated missing-geometry warnings. Legacy layouts remain.
- PDF composition can also publish ordered original SVGs, an HTML index,
  selected FASTA and deterministic ZIP under its receipt. PDF receives the same
  staged SVG bytes. No private report was regenerated.
- See [workflow and source-field limitations](transcript_source_presentation.md).

## 2026-09-14 - Evidence-Guided Reporter Boundary Proposals

- Added read-only `promoters fragment-candidates` and its shared operation:
  bound locus annotations/model sites seed variable inserts, retaining required
  promoter/evidence context before the soft 700 bp preference. Explained,
  transcript-oriented extensions and shortening keep parent alternatives and
  explicit blockers; saved regions and approved constructs are unchanged.
- Optional exact-vector validation binds the MCS and per-insert restriction
  checks, proposing bounded trims around dispensable internal sites. Native
  genomic sites remain visible context, distinct from PCR-added cloning sites.
- Descriptive sample/control comparisons use fixed envelopes and explicit
  missingness, not optimized trial inserts. Raw coverage does not become a peak
  or a binding claim. Current transcript geometry and local/genomic evidence
  coordinates are checked, including reverse-oriented loaded loci.
- TSS exports retain optional historical selection-window extents/sequence
  identity independently of display geometry in JSON, legends, annotated
  sequence comments and PDF composition bindings. Missing legacy geometry is
  not inferred. See [workflow and limitations](reporter_fragment_selection.md).

## 2026-09-14 - TSS Track And Annotation Isolation Regressions

- Added synthetic multi-window checks for CUT&RUN context attachment and SVG
  cropping, including overlapping and empty windows, both genomic/loaded
  orientations, missing controls and rejection of another TSS's context.
- Check each window's TFBS batch result against its standalone result, isolate
  single-window input changes, and verify per-accession/both-strand SVG points
  across continuation pages and shared scales. Imported-hit tests now check
  window-specific retention and offsets, not only common scale limits.
- Documented legitimate repetition on continuation pages and in overlapping
  genomic windows. The supplied PDF's repeated context belongs to continuation
  pages of the same TSS; different windows retain different tracks. These are
  audit regressions, not rescoring or changes to retained reports, and do not
  replace source-data or final-candidate acceptance.
- Documented shared-exon records in annotated exports and added a synthetic
  GenBank/EMBL regression retaining distinct transcript IDs and exon ordinals
  for identical clipped exon spans on both strands. No coordinate-only
  deduplication or change to the exported DNA is introduced.

## 2026-09-14 - Native Annotated TSS Inspection

- Added DNA-viewer TSS / Regulatory mode over a headless, sequence-hash-bound
  presentation helper for existing annotated TSS EMBL/GenBank exports. It keeps
  source records intact and uses coordinate-led titles, local/genomic/TSS rulers,
  source/transcript/matrix lanes, filtering, hover provenance and DNA selection.
- Preserved signal gaps, unavailable sources, score kinds, strand distinctions
  and original features; negative motif values are hidden only in presentation.
  Decoding runs outside paint, cached between frames with virtualized lane rows.
- Added shared `ui open|focus|close tss-view` navigation and synthetic geometry,
  format-round-trip, GUI-frame and shell/host regression coverage. Full typed
  report attachment and native export remain separate; the `.10` release gate
  is not broadened by this first native consumer.

## 2026-09-13 - Explained inner-agent fact relevance

- Added request-aware ordering within the existing fair fact budget: named
  identities/identifier terms, then a known active sequence, then stable
  fallback. Shared GUI and shell paths use one deterministic scorer; CLI/MCP
  do not invent an active viewport. Selection explanations preserve exact fact
  values and evidence fields and do not imply biological relevance or readiness.
- Kept the 128-fact limit, eight-row configuration cap, complete counts and
  alias omission. Ranking reads the current prompt only, never stale dialogue,
  result bodies or sequence bytes. Missing explanation fields remain readable.
- Added offline flooded-project, identifier-boundary, legacy, shell and GUI
  worker regressions. Broader helper-catalog relevance, background-job
  follow-up, headless receipt replay and live-model conformance remain separate.

## 2026-09-13 - Grounded inner-agent context and execution feedback

- Replaced first-128 fact truncation with deterministic round-robin selection,
  a small configuration budget, alias omission and per-type included counts.
  Canonical facts, readiness rules and total counts are unchanged.
- Added shared, hash-bound execution receipts and session-only GUI feedback.
  Parse/policy rejection is not execution; failed Ensembl sequence imports
  after metadata retrieval are partial, and deferred UI/BLAST jobs are not
  reported as completed. Historical completion and current applicability are
  separate. Receipt recording does not mutate project metadata or undo/redo.
- Headless suggestion results expose receipts and status counts. Stored-plan
  success results retain additive feedback; a shared fallible-attempt API also
  exposes failure receipts without converting CLI errors into successes.
- Kept raw commands/output/errors local instead of adding them to model
  feedback. Correlation uses session, turn, suggestion and content hashes.
  Updated Codex/Pi bridge guidance to use all supplied context while keeping
  scientific QA and approval distinct from command completion.
- Added offline projection, execution, lifecycle, privacy, history and bridge
  regressions. Relevance ranking, automatic deferred-job observation and live
  Mistral conformance remain follow-ups; no model determinism is claimed.

## 2026-09-13 - Imported Motif Triangles In Detailed TSS Plots

- Added explicit saved DuckDB-query report attachment through both shared TSS
  export routes, preserving original evidence, source hashes and local scores.
- Detailed matrix rows gain separate score-scaled triangles: base = TFBS span,
  up/down = displayed strand, with original genomic direction, bp and scores
  in hover/print labels and a complete receipt-bound hit TSV. Partial spans,
  clipping, retention floors and truncation remain visible, not negative calls.
- Added synthetic projection, sparse/partial-query, source rejection, shared
  scale and export/replay tests. This does not update existing figures or add
  triangles to the full-locus overview/native viewer; real-package figure
  acceptance remains a separate regeneration task.

## 2026-09-13 - Peer GenBank and EMBL Annotated Exports

- Added EMBL to shared `SaveFile`, capability discovery and the viewer export
  dialog. Both annotated serializers use one record and INSDC feature writer;
  the corrected GenBank LOCUS formatting also applies to ordinary sequence saves.
  A missing molecule type uses GENtle's DNA default rather than allowing a
  reader to mistake circular topology for a molecule-type token.
- EMBL import now retains supported record metadata and provenance comments,
  repeated/valueless qualifiers and wrapped translations. Ambiguous native
  header crosswalks stay labelled comments rather than invented taxonomy.
- TSS exports accept `embl` alone or beside `genbank`, with promoter membership,
  exact report projection and file hashes checked by the receipt verifier.
  Annotated-only bundles no longer incorrectly require image metadata; graphical
  exports still require complete image audits.
  The compositor accepts selected EMBL records with the same staged publication
  and rollback guarantees as GenBank/PDF/FASTA.
- Added synthetic round-trip, shared-shell/GUI, plus/minus TSS and tampering
  regressions. Existing scientific bundles remain untouched; no scores are
  recomputed. Real-bundle and external-reader acceptance remain separate gates.

## 2026-09-13 - Correct annotated TSS GenBank LOCUS columns

- Integrated Glen's `d37bd427` unchanged on its exact `d978b0c4` base. The TSS
  exporter replaces only the LOCUS line emitted by `gb-io` with fixed-column
  linear-DNA metadata; sequences, feature bodies and stored scores are untouched.
- The existing synthetic plus/minus export test now asserts the LOCUS field
  positions as well as strand/clipping round trips, raw peak scores and report
  immutability. No parser-warning suppression or weakened validation is added.
- Documented fresh-directory re-export and receipt refresh for earlier files;
  the deterministic date remains an explicitly labelled placeholder. Glen's
  reported real-data QC is not independent local or packaged-release acceptance.

## 2026-09-13 - Merge Glen's context fix and extend annotated TSS exports

- Merged the complete reviewed Glen branch at `2f3ee696` through `d0762a20`,
  preserving `7dacf898` assembly checks, tutorial refresh and manual/hybrid GUI
  evidence with original authorship. This is not final packaged-release acceptance.
- Kept SVG hover text and added printable side summaries for strand-aware
  genomic feature limits, cropping and supplied signal extents; BigWig intervals
  are not labelled individual reads. TF maximum notes now include genomic starts.
- Added receipt-bound, shared-engine GenBank TSS export using exact stored,
  hash-verified context DNA and annotations, without rescoring. The compositor
  can retain selected records beside its FASTA/PDF, with rollback and source
  hashes. Older contexts fail closed for GenBank until enriched from their
  original score report. CDS segments do not acquire invented coding phase.
- Existing public and private PDFs are untouched. New display/sequence exports
  still need Glen's exact-candidate regeneration and inspection.

## 2026-09-13 - Refresh tutorial artifacts after the TFBS tail correction

- Corrected the generated-tutorial mismatch reported by macOS CI at `e489cfaf`
  by explicitly rerunning the three synthetic promoter workflows with the
  corrected shared scorer. Original workflow inputs and bundled matrices are
  unchanged; dependent figures, comparisons and checksums are regenerated.
- Refreshed the PATZ1 locus-evidence and portable-regions tutorial SVGs for the
  same fix's pixel-range/mean presentation and aggregation labels. Their stored
  report values are unchanged; these two updates are presentation-only.
  This also addresses the local `tutorial_check_passes_on_committed_tree` and
  `workflow_examples_patz1_locus_evidence_preserves_visual_evidence_classes`
  snapshot failures without relaxing either assertion.
- Added a regression for the committed gene-set reports' corrected tail-method
  marker and finite, bounded forward/reverse traces. Freshness checks remain
  strict; no platform exception, relaxed comparison or scoring change is added.
- Updated stale-output notes with the replay procedure and historical revision.
  Private five-gene reports, human-review dates and release approval are untouched.

## 2026-09-13 - Visible overlapping TSS windows and unoccluded score peaks

- Retained connected stretches for similarity/receipt joins while showing each
  supplied window as a separately labelled, coloured, translucent band and
  exact TSS marker. Overlap is explicitly not stronger biological evidence.
  Close detail-axis labels no longer collide; input reordering preserves colours.
- Moved the shared TSS score guide behind the curves: its opaque white backing
  could erase narrow peaks precisely at the TSS. The guide is now dotted, with
  distinct symbols for already-stored strand maxima, not new peak calls.
  Added synthetic plus/minus
  coverage for peaks, inherited CUT&RUN scale and missing controls without
  changing scores, coordinates, selection or normalization.
- Clarified that context-enabled TSS detail pages and the bottom promoterome
  similarity insets are distinct views. Existing private/receipt-bound figures
  are not regenerated or claimed accepted by these presentation changes.

## 2026-09-12 - Web interface release horizon

- Reserved the local-first server with optional browser interaction for the
  first regular release, rather than internal `.11` scope. This is a scheduling
  decision, not an implementation or acceptance claim; the `.10` gate is unchanged.

## 2026-09-12 - Discoverable motif-score tutorial and reviewed examples

- Integrated Glen's tutorial `0668ed93` and expanded its source/catalog summary
  for PWM/PSSM, JASPAR TFBS scores, pseudocounts, background tails, TP73 and
  shared-scale TSS questions. The existing inner-agent retrieval path supplies
  the exact guide-opening command; no new ranking or scoring logic is added.
- Added a GUI-context regression for seven scoring questions, including an
  empty project, and source/catalog metadata checks. Recorded this Codex review
  separately from human scientific approval and live GUI acceptance.
- Corrected the teaching diagram's aligned sites and information-content
  stacks, and tested both against its synthetic PFM. Worked tables now carry
  explicit units instead of labelling a log10 tail score as bits.
- Made tutorial output paths and its optional CLI replay portable to macOS
  without weakening symlink guards. Corrected the mock-DuckDB verification
  claim; real Parquet and GUI-capture acceptance remain separate. Original
  receipt-bound reports and older background-derived outputs are unchanged.

## 2026-09-11 - Motif-score interpretation tutorial

- Added an illustrated wet-lab-facing tutorial from synthetic PFM counts and
  logos through likelihood-ratio contributions, reverse strands, ambiguous
  windows and dense promoter/TSS traces, with a formula-complete appendix.
- Kept the independent `jaspar-mapping` scan, GENtle local scoring and reduced
  promoter-cofactor package as three explicit provenance paths. Added a
  machine-checked native-policy comparison table and the corrected TP73
  MA0861.2 inclusive-tail example.
- Added a compact, public plus/minus TSS replay using the existing synthetic
  fixture and `shared_across_tss` scaling. No private package or genome-wide
  data is committed, and the three older background-normalized tutorial
  artifacts remain explicitly stale pending separately reviewed rescoring.

## 2026-09-11 - Conservative TFBS tails and comparable TSS traces

- Corrected accumulated quantization error and cancellation in modeled
  inclusive background tails. Direct log survival preserves very small tails;
  raw PWM scores and existing smoothing remain unchanged. Exact TP73 MA0861.2
  maximum now scores 9.632959861247 rather than 300. Reports version the
  approximation; existing scientific outputs are never silently rescored.
- Added per-accession `shared_across_tss` display ranges across all report
  windows/both strands, prominent scale notices and preserved export policy.
  Compressed locus traces use separate-strand range/mean glyphs without joining
  bucket maxima. Original arrays and negative-display policy remain unchanged.
- Added exhaustive, tiny-tail, actual-PFM, shared-engine/export and renderer
  regressions. Documented approximation limits and original-input regeneration;
  private five-gene rescoring/publication acceptance remains Glen's follow-up.

## 2026-09-11 - Primer MCP introspection annotations

- Added missing fact descriptors for `primer_reports`,
  `transcript_assay_specificity_plan` and
  `transcript_assay_specificity_finalize`, retaining the full-registry checks.
- Reused the shell specificity preconditions/effects with MCP confirmation,
  and described conditional report export without claiming unconditional
  writes or a biological pass. Added descriptor-level regression coverage;
  execution and scientific policy are unchanged.

## 2026-09-11 - Read-only promoter cofactor packages

- Added a distinct reduced-package reader, never masquerading as a complete
  genomic motif scan. It verifies completion, exact assembly and streamed file
  hashes and executes bounded GENtle-owned Parquet queries, not supplied SQL.
- Added shared inspection, rankings, candidate availability, anchor/detail and
  promoter/gene queries. Cohort significance stays separate from site evidence;
  sparse zeros require covered anchor/motif/band scope. Raw score precision,
  strand ties, sample identity and many-to-many ownership remain explicit.
- Added a background GUI browser with TA/DN estimates, confidence intervals,
  original adjusted significance, frequency denominators, source species and
  genomic-region navigation. No genome or DuckDB becomes a startup dependency.
- Added synthetic contracts/Parquet regressions and a wet-lab/programmatic
  walkthrough. Annotated GenBank/EMBL exports, mutagenesis proposals and raw
  coverage-block projection are separate follow-ups, not part of this reader.

## 2026-09-11 - Locus evidence on detailed TSS profile pages

- Added optional, shared-engine `--context-manifest` enrichment for computed or
  previously exported TSS profiles. Exact file, sequence, reference and interval
  checks bind the supplied locus, full locus FASTA and optional TATA report.
- Detailed pages now align CUT&RUN/chromatin intervals, sample/control states,
  transcript exons, CDS spans, annotated translation boundaries and separately
  classified TATA evidence with the existing TF-score axis. Cropped signal keeps
  the source scale; missing data is not zero or biological absence.
- Enriched JSON retains the projected evidence and input hashes for SVG/PNG/PDF
  replay without original context files or TF rescoring. The PDF compositor
  rejects mismatched detail/overview locus hashes. Score-only exports and
  their defaults remain unchanged.
- Added synthetic strand, corruption, missing-evidence, rollback, replay and
  compositor coverage plus an offline context example. Glen's private CUT&RUN
  bundle has not been rerun by this implementation.

## 2026-09-11 - Tutorial follow-up and primer MCP reachability

- Added an offline synthetic PATZ1 walkthrough joining terminal-exon RT pools,
  differential-junction selection audits, panel specificity handoffs and
  normalized gene-isoform study planning. It distinguishes shared terminal-exon
  priming from isoform specificity, missing threshold provenance from negative
  evidence, and planning approval from execution approval. Added bounded
  request fixtures, provenance and optional supplied-binary replay tests.
- Revised the already-existing Metabion/GeneArt and sequencing-confirmation
  guides rather than duplicating them: fresh isolated output directories,
  current commands/GUI labels, explicit offline handoff limitations, trace
  format distinctions and regression companions. Their catalog descriptions
  support interest-guided discovery; Codex review is not human GUI acceptance.
- Corrected the trace tutorial's expected SNP verdict: the fixture's stored
  confidence is 9, below the engine threshold of 20, so a matching called base
  remains low-confidence/insufficient evidence rather than a confirmed edit.
  Called-base span/junction support is not quality-weighted construct validation.
- Added bounded MCP `primer_reports` inspection/export and whole-panel
  `transcript_assay_specificity_plan` / `transcript_assay_specificity_finalize`
  adapters over the existing shell parser/executor. Fourteen command paths now
  have real MCP routes; remaining parity gaps are not relabelled as covered.
  Writes require confirmation before file/state access, and complete panel
  finalization persists the shared scientific result. Added refusal, argument,
  shared-policy, export and persisted-result regressions.
- Pi's review did not supersede the release gate: Glen's original-input
  CUT&RUN receipt, corrected five-gene TSS regeneration and exact-candidate
  biological/GUI acceptance remain open. No release-readiness verdict is implied.

## 2026-09-10 - Integrated TSS composition and review hardening

- Merged Glen's exact `8fd677c2` contribution before applying review fixes:
  aligned locus/detail PDF pages, selected-TSS FASTAs and a bound compositor.
- Fixed shared TF query expansion to retain resolved matrix accessions for
  exact, all-motif and family queries. Re-resolving the factor name had collapsed
  the three TFAP2C overview tracks onto one matrix; scores must be regenerated,
  not relabeled. Added accession/score regressions using the bundled PFMs.
- Hardened compositor joins against actual FASTA bases, transcript memberships,
  strand-aware intervals, reference metadata and a required receipt-bound locus
  JSON. Its resolved JASPAR accessions must match the detail panel, rejecting
  the known stale overview instead of recomposing it as if validated.
- Retained TSS continuation pages while exporting each selected FASTA once.
  Staged all outputs, published the receipt last without replacing existing
  files, and added failure/rollback/race regressions. Caught errors leave no
  unreceipted outputs from the invocation; crash recovery remains explicit.
- Restored exact per-page used-font auditing in multi-page PDFs without changing
  their lossless pixels or dimensions. Added font-identity and failure regressions.
- The published real-data replacement remains pending Glen's private input
  replay; no updated PDF, independent reference validation or release acceptance
  is claimed by these source fixes. See the compositor's regeneration checklist.

## 2026-09-10 - Runnable and interest-guided Agent Assistant tutorials

- Fixed Agent Assistant suggestion readiness so `ui.host_available`
  preconditions are evaluated against the live GUI host. Exact
  `ui open tutorial-project ...` suggestions no longer lose their Run action
  merely because the current project is empty; headless behavior is unchanged.
- Instructed inner agents to rank one to three catalogued tutorials after the
  user describes an interest, explain the match, prefer reviewed non-stale
  offline material when otherwise comparable, and ask a concise question
  instead of dumping the catalog when the intent is still broad.
- Extended the GUI-only tutorial context with use cases, objectives, concepts,
  prerequisites, expected outcomes, and GUI-acceptance profiles. It now also
  exposes non-project walkthroughs/references and a deterministic top-five
  shortlist matched against the current request plus recent user intent. Match
  terms and fields explain retrieval; the score is not biological confidence.
- Added the path-free `ui open tutorial-guide TUTORIAL_ID` shared-shell/MCP
  intent. A live GUI resolves the stable catalog id and opens that teaching
  page in Help, while `ui open tutorial-project CHAPTER_ID` remains the route
  that builds a worked tutorial project.
- Reframed the first reply around scientific goals, supplied data and local lab
  constraints. The assistant now presents tutorials as adaptable starting
  paths, distinguishes model knowledge from engine evidence, and explains that
  GUI, CLI, scripting, and agent surfaces project shared functionality. Missing
  projections are reported as parity gaps rather than manual-only exceptions.
- Added deterministic host-readiness, tutorial retrieval, catalog-dispatch,
  and prompt-policy regressions. The card check only adds the in-process
  GUI-host fact and does not perform external tool or filesystem probes during
  repaint.

## 2026-09-10 - Lossless PDF compression and concise TSS CLI output

- Replaced uncompressed PDF RGB streams with lossless FlateDecode/zlib using
  the existing dependency. Resolution, page geometry, pixels and URI links are
  unchanged; TSS receipts explicitly record the encoding and hash final bytes.
- Exported TSS CLI results default to artifact-linked summaries. Global
  `--full-report` restores full JSON stdout; saved reports/TSVs, compute-only
  results and GUI/MCP contracts stay complete. Summaries retain warnings and
  verification limits without treating bundle integrity as reference validation.
- Added synthetic pixel round-trip, deterministic compression, PDF structure,
  receipt and CLI projection regressions. No scientific formula or fixture
  changed. TSV compression/pagination redesign are outside this focused fix.
  Glen's reported 58-TSS/30-matrix acceptance binds `44b73e4a`; real bundle size
  and exact-candidate acceptance must be repeated for these presentation changes.

## 2026-09-10 - Gel introspection and GUI/tutorial regression repairs

- Completed gel-image shell/operation fact annotations and report readiness.
  Saved drafts remain distinct from validated sizing reports; exports retain
  their external-write confirmation requirement. Added the same missing
  annotations for the newly landed TSS-profile operations without pretending
  their supplied report files are persisted project records.
- Added complete parser-only gel requests and a temporary synthetic TSS report
  to glossary smoke coverage, preserving strict runtime validation. Flag tests
  retain quoted paths. CLI documentation now spells out every gel command.
- Isolated English-label GUI tests from concurrent language changes with a
  scoped, test-only language override. Configuration-width coverage now measures
  stability after egui's initial sizing passes, while retaining its absolute
  width bound and tightening the settled-frame tolerance.
- Regenerated only the three stale locus SVG tutorial snapshots and their
  checksums after the chromosome-label/centred-scale renderer change. Evidence
  geometry, teaching text and review dates are unchanged; exact snapshot
  comparisons and scientific assertions remain in place.

## 2026-09-10 - Accession-pinned TSS profile documents

- Added a shared, report-owned TSS profile workflow with exact versioned JASPAR
  matrix resolution, both-strand scoring, independent row scales, readable logos,
  transcript-relative axes, pagination and within-factor matrix comparisons.
  Raw scores remain separate from display clipping; unavailable windows remain
  null. GUI Shell, CLI and typed operations/MCP share the same implementation.
- Reads the existing target-TSS export and integrated-selection formats with
  exact reference expectations, checksums and strand-aware geometry. Selection
  transcript memberships are subsets; FASTA/manifest memberships must be equal.
  Identical DNA at distinct loci is retained with a warning, as requested.
  Read-only checks pass for the real 58 TSS records, 13 selected windows and
  30 pinned matrices. These checks do not establish reference authenticity or
  replace Glen's committed-producer, five-gene scoring and visual acceptance.
- Added atomic JSON/TSV/SVG/PNG/raster-PDF exports, report-only replay and receipts
  binding input/source/producer identities, outputs and actual raster font faces.
  Enabled the existing JSON parser's exact floating-point round-trip feature
  after replay exposed a one-bit score change; no dependency version changed.
  Existing score formulas and historical locus renderers remain unchanged.
- Two existing primer tests needed their GUI-only assertions feature-gated so
  the headless verification build could compile; scientific assertions remain
  unconditional. The required parity-table regeneration also picks up the
  already-landed gel-image routes, without adding new gel behavior. Native TSS
  wizard support, full real-data replay and release acceptance remain separate;
  the `.10` release gate is unchanged. See the [workflow and verification
  commands](tss_tfbs_profiles.md) and [implementation plan](tss_tfbs_profile_plan.md).

## 2026-09-10 - Worked MCP and Feature Editor tutorials

- Added two offline, hand-written walkthroughs over existing operations: MCP
  discovery/confirmation/report parity, and Feature Editor Location/Create/
  Delete/Split/Merge with preview locks, coordinate conventions, review-only
  overlaps/shared identifiers and unchanged DNA. Tiny synthetic inputs and
  real-binary regression companions make the command path reproducible without
  implying live GUI acceptance. The MCP teaching helper retains raw transport
  evidence and compares scientific fields while preserving separate invocation
  metadata. Neither guide adds a new engine route or generated chapter.
- Linked existing transcript-primer, vendor, sequencing, cryptic-splicing and
  saved-region coverage instead of duplicating it. Marked the old presentation
  coverage audit as historical and documented the current inventory workflow
  so resolved work is not mistaken for new tutorial gaps. Human scientific and
  Feature Editor GUI sign-off remain separate checks for Glen.

## 2026-09-10 - Candidate-bound tutorial acceptance

- Added an external, offline tutorial acceptance coordinator for Glen: derived
  coverage inventory, explicit frozen candidate and three-binary identity checks,
  fixed source/artifact checks and Linux/X11 delegation, retained failure receipts,
  and exact checkpoint/project/screenshot binding. The documentation helper now
  exposes the shared `--version` identity. Green runs derive screenshot choices;
  explicit candidate-verified staging does not overwrite earlier captures or
  publish private material. Historical screenshot integrity remains a separate
  check, not current acceptance. Repairs can reference an earlier failed report
  by hash without reusing its passes. Synthetic offline regressions exercise the
  contract; live Linux acceptance and broader GUI coverage remain with Glen.

- The acceptance freshness check exposed stale promoter-reporter tutorial maps
  after the restriction-recognition correction. Regenerated only the two affected
  SVGs, their chapter label summaries and artifact hashes. The tutorial's
  workflows, synthetic sequences and biological interpretation are unchanged;
  these maps now include the corrected IUPAC/reverse-strand restriction sites.

## 2026-09-09 - Promoterome preparation and ordered similarity inspection

- Refined the locus-report genomic overview: chromosome-qualified endpoint
  labels now identify the plotted reference explicitly, and the genomic scale
  bar is centred so it cannot collide with either physical endpoint. Exact-
  geometry Ensembl eMAR duplicates are folded into their matching displayed
  feature (for example, `enhancer + eMAR`), while distinct eMAR intervals and
  every original source row remain available. Focused renderer tests cover the
  bound chromosome preference, scale geometry, exact-only folding and retained
  standalone eMAR rows; both axis directions were reviewed on real locus data.

- Integrated Glen's replacement `ff44ebde` / `a5b01843`, excluding withdrawn
  `c91bf912`. All 36 occupancy lanes are restored; independent local BigWig
  checks matched source hashes, 11,797 genomic intervals and their plotted
  heights. Follow-up validation fixes reject a locus/annotation assembly that
  disagrees with the receipt-bound genome catalog and compare the complete
  native interval/score multiset, accounting for clipping, requested filters
  and six-decimal importer precision. Local coordinates now use the sequence
  anchor orientation, not the gene strand. All 60 focused Python tests pass;
  reviewed figures remain unchanged. Glen must refresh the validation receipt
  against his original request/report JSON before claiming the stronger gate;
  no local Rust suite or real BLAST replay was run.

- Extended the TSS-local report appender with translucent, colour-matched
  background bands behind the upper genomic lanes, retaining exact stretch
  labels and reciprocal similarity links. Bands follow the bound axis on both
  strands, stop before the independently scaled similarity section, and leave
  original scientific SVG elements unchanged. Synthetic tests cover layering,
  source-element preservation, boundary validation and determinism. Glen's
  withdrawn `c91bf912` replay remains unmerged: its chromosome-7-only BigWig
  adapter emptied CD44/TGFB1 occupancy lanes. Corrected real-data regeneration
  and per-locus 12-lane acceptance remain with Glen; no scientific figures or
  receipts were regenerated locally.

- Corrected circular ORF discovery on the reverse strand and codons split by
  the origin; all six frames now retain boundary starts/stops and deterministic
  ordering, with no second-lap predictions. Activated the previously disabled
  reverse test and added exhaustive synthetic rotations. Shared span conversion
  keeps GUI and SVG ORF overlays on the correct arc, including linear views of
  circular molecules and full-lap SVGs. Circular feature bounds retain terminal
  bases and adjacent segments; hover labels explicitly use 1-based coordinates.
  ORF record fields, frame labels and the existing minimum threshold remain
  compatible. Historical overlays are not retroactively reanalysed, and these
  predictions do not replace annotated CDSs or establish translation.

- Corrected restriction recognition: genuine IUPAC reverse complements,
  content-derived palindrome checks, both-strand matching and origin-crossing
  circular hits. Ambiguous template bases must be fully permitted by the motif;
  unknown bases are not treated as confirmed specific matches. Shared scans,
  map/unique-site inventories and digest geometry now retain reverse hits.
  Out-of-molecule cuts remain recognition-only rather than causing a digest
  panic or fabricated cut coordinates. Existing enzyme catalog values are
  unchanged; earlier restriction-derived absence/uniqueness claims should be
  rechecked for nonpalindromic or degenerate motifs before wet-lab use.

- Clarified the prepared-reference import window's whole-gene versus CDS-span
  modes: the optional upstream flank is measured from the coding start, not
  the transcription start. Visible, wrapped explanations distinguish explicit
  coordinate extraction (no automatic flank), potentially misleading output
  names, and viewer-local positions. New copy is localised in all eight
  catalogs; extraction behavior and API options are unchanged.

- Added `Zoom to selection` and `Go to selection` to the DNA viewer navigation
  row and map context menu, including off-screen, formula-entered selections.
  Navigation preserves the selection and scientific project state. Toolbar
  controls wrap at the window width, with bounded vertical scrolling to keep
  the map accessible; coordinate fields synchronise to the newly applied view.
  Both actions are localised in all eight language catalogs.

- Grouped `Help -> Tutorials` by the existing catalog topics instead of one
  clipped list. Help and File tutorial menus now bound their size to the window,
  wrap long titles, and support wheel/trackpad, scrollbar and edge-hover
  scrolling. Tutorial selection, catalog order and project-opening behavior
  are unchanged; headless GUI regressions exercise selection at the end of an
  overflowing list in a small viewport.

- Fixed TSS-local report integration: preparation checks selected reference
  geometry, transcript membership and sequence identity; both renderers require
  the bound locus JSON, and tall reports also require a predeclared, panel-matched
  original SVG. Existing outputs cannot overwrite bound evidence. Minus-strand
  frequency/HSP strips now follow the displayed axis, and footer space comes
  from the rows actually drawn. Upper-genome TSS-stretch rows share exact IDs,
  colours and SVG links with the similarity section while preserving the
  original evidence lanes. All 48 focused Python checks pass, with synthetic
  SVG visual checks on both strands. Retained real-data artifacts remain
  historical pending Glen's full source-bound regeneration; no local Cargo or
  real BLAST run was attempted.

- Prepared a candidate-first regulatory-partner interface in the Gene Set
  Inspector. The headless rendering helper joins exact ledger IDs, preserves
  engine order/proximity outcomes and distinguishes unknown from evaluated
  zero CUT&RUN support. The GUI offers a virtualized table, TSV copy, an
  explicit 150 bp shortcut, and optional advanced evidence. No motif rescoring,
  new biological ranking, schema/default change or scientific fixture refresh
  is included. The current screen remains TSS-window/motif-centred; reviewed
  experimental anchors and expression integration are follow-up work in
  `cofactor_candidate_interface_plan.md`. Deterministic presentation tests are
  added; Rust/native acceptance remains with Glen/CI on the resource-limited
  development machine.

- Hardened the TP73 comparison scripts after review: validate receipt-bound
  reference files, transcript membership and strand/TSS geometry; use one
  gene-ID exclusion policy across counts and detail rows; audit raw target/HSP
  cap saturation and propagate lower-bound labels. Reports now derive their
  parameters and observations from bound inputs, reverse-oriented blocks no
  longer produce automatic order breaks, and explicit PNG rendering records
  its tool and output hashes. Historical evidence remains unchanged and is
  labelled uncorrected; real-data replay and publication acceptance remain
  with Glen. All 25 focused Python checks pass, including a mocked end-to-end
  preparation/comparison/rendering run. No Cargo build or real BLAST run was
  attempted on the local machine.

- Integrated the selected-gene promoterome result into the prior regulatory
  evidence view at transcript-oriented −500/+200 bp. Every overlapping Ensembl
  feature is clipped to the displayed stretch and receives its own exploratory
  other-promoter recurrence summary, while the 15-factor TFBS predictions and
  12 CUT&RUN/H3K4me3 lanes appear only once per connected stretch. The first
  uncorrected run suggested broad recurrence in an approximately 100-bp repeat-rich
  tract in distal `SERPINE1` promoter `ENSR7_93H5NS`; `CD44`, `TGFB1`, and the
  proximal `SERPINE1` feature intersections appeared sparse. Reference,
  query-gene and HSP-cap corrections require a fresh real-data replay before
  these observations may motivate a split/deletion contrast.

- Retained the first TP73 CUT&RUN-supported promoterome comparison for the
  selected CD44, TGFB1 and SERPINE1 transcript models. Seven distinct
  GRCh38/Ensembl-116 −2,000/+200 TSS windows pass an inspectable matched-GFP
  BigWig rule. The versioned compact evidence includes source hashes, candidate
  sequences, historical window/gene/transcript frequency summaries, top promoter
  rows, block-order rendering and explicit non-claims; the 474 MiB raw BLAST
  tables remain regenerable rather than committed.

- Merged Glen's five-commit promoter-similarity tutorial branch through
  `6ae4cd1d`: added the offline view-only navigation contract, wrapped region
  analysis actions, correct DNA-viewport ownership for hosted panels, and a
  bounded presentation delay before X11 captures. Opening an analysis now
  closes the underlying region manager. The chapter includes five teaching
  views from four checkpoints, with all 20 evidence files unchanged and bound
  to `b087cb22` and its GUI binary. These prove navigation and parameter review,
  not BLAST execution or promoter function. Local publication/hash, JSON/source
  consistency and formatting checks pass; merged-candidate runtime acceptance
  remains with Glen/CI. Preserved the full-history CI fix and `.10` release gate.

- Changed the macOS, Linux and Windows CI tutorial-check jobs to fetch full
  Git history. Shallow history collapsed per-file change dates at `1be4d8b5`,
  changing a stale-review feedback link and failing the generated README check.
  The README stays tracked and strict drift checks remain enabled; no generated
  files or review dates were changed. End-to-end confirmation awaits CI.

- Fast-forwarded Glen's preparation commits `b5a10983` and `9864727b`, then
  the separate GUI/tutorial commit `7d5d860e`, preserving their original hashes.
  Preparation now accepts canonical region sets, captures verified Ensembl
  promoter annotations, builds transcript-linked promoterome indexes, and
  compares candidates while retaining shared-window transcript memberships,
  declared assembly/annotation identities, receipts and completeness limits.
  Local checks cover Python syntax, JSON/source-manifest consistency, all 60
  retained tutorial checksums, Rust formatting and diff cleanliness; builds,
  runtime tests and native GUI acceptance remain delegated to Glen/CI.
  The candidate remains unreleased `.10`; the real CD44/TGFB1/SERPINE1 manual
  ROI set still needs canonical export before any reporter recommendation.

- Added an ordered transcript-promoter recurrence matrix to saved-region
  homology reports. The `Promoter similarity...` action searches the prepared
  same genome and annotates accepted loci against strand-aware transcript
  windows, keeping distinct window, gene and transcript frequencies. Matrix
  blocks encode query position, identity, target-promoter order and orientation;
  changed order/orientation begins an explicit unjoined segment. Search-budget
  truncation turns frequency counts into labelled lower bounds. Protocol, SVG,
  virtualized GUI and tutorial coverage repeat that these are structural design
  observations, not promoter activity or reporter sufficiency claims.

## 2026-09-09 - `.11` development: manual measured-gel editor

- Added Patterns -> Gel Image Analysis and the shared `ui open|focus|close
  gel-image-editor` intent, including command-palette/window-list discovery.
  Manual lane rectangles, ladder sizes, sample marks, band movement/correction,
  zoom/scroll, calibration inspection and JSON/TSV/SVG export reuse the sizing
  engine rather than a second GUI calibration algorithm.
- Added digest-bound, incomplete `SaveGelImageDraft` assignments with Shell/MCP
  parity and project save/reopen protection. Draft-only undo snapshots avoid
  cloning unrelated DNA state or invalidating structural layout caches. Revised
  measurements get new immutable report ids; stale displayed results cannot be
  exported until reanalysis or explicitly reopening their saved assignments.
- Image verification/preview generation, analysis and export run in workers.
  The GUI commits only current, uncanceled mutation results; heavy discarded
  snapshots are released off the UI thread. Closing the window preserves drafts;
  pending exports remain explicit, non-undoable file writes.
- Added a manual walkthrough and synthetic editor regressions for pixel-center
  mapping, pointer interaction, assignment constraints, persistence/history,
  stale/canceled results and idle-frame texture reuse. Native window performance,
  real-gel accuracy, ladder catalogs and reviewed peak detection remain pending.
  `.10` version and release gates are unchanged.
- Verification: 25 gel/editor tests, six shared UI-intent catalog tests, four
  existing engine-history regressions and one command-palette parity test passed.
  `cargo check --locked --offline --features gui-test-support`, formatting and
  whitespace checks passed. No whole-workspace or native GUI acceptance is claimed.

## 2026-09-09 - `.11` development: measured-gel sizing foundation

- Added local PNG/JPEG/TIFF-page-zero import with unchanged original bytes,
  digest-bound pixel coordinates, bounded previews and shared immutable image
  allocations across undo snapshots. This development is isolated on
  `codex/gel-image-dev`; `.10` version, release gate and packaging are unchanged.
- Added manual ladder calibration in log10(bp or apparent kDa), explicit
  migration direction, localization-only size bounds and out-of-range results
  without extrapolation. Saved reports are immutable; revised assignments use
  a new report id and normal engine undo/redo.
- Shared engine, CLI/GUI Shell and MCP `op` routes import, analyze, inspect and
  export validated JSON/TSV/SVG evidence. SVGs embed a preview with ladder scale,
  reference/sample legend and scientific caveats. Exports never overwrite files.
  The dedicated click-based GUI editor, automatic detection, real-image accuracy
  review and Glen's responsiveness acceptance are not yet implemented/claimed.
- Verification: 15 targeted gel-image, save-protection and MCP-consent tests
  passed; `cargo check --locked --offline`, formatting and whitespace checks
  passed. This is not a whole-workspace or real-gel acceptance verdict.

## 2026-09-08 - `v0.1.0-internal.10` candidate preparation

- Integrated Glen's `f93f795c` screenshot contribution after the hardening merge:
  three introductory tutorials now link ten teaching views from eight captured
  checkpoints. All 40 raw/derived/sidecar/snapshot files remain byte-identical to
  upstream, with publication hashes bound to `3de4803a` and its GUI binary.
  Included the repeatable publisher and screenshot-caption regression; human
  review dates and both stale-review warnings remain unchanged. Local publication
  integrity, tutorial hashes, Python syntax and Rust formatting checks pass;
  no live GUI, full tutorial regeneration or runtime tests were repeated here.
  GitHub inline rendering of the SVGs' relative PNG references remains unchecked.

- Integrated Glen's `3de4803a` tutorial hardening: PCR designer viewports poll
  completed workers even when the parent DNA viewer is idle, lineage nodes use
  ranks within their own layer, and the CUT&RUN GUI test serializes motif-catalog
  overrides. Retained the exact-matrix tutorial refresh, including the portable
  regions locus figure and honest stale-review notices. Merge reconciliation
  preserves the `.10` candidate/version metadata, our synthetic overlap fixture,
  and poisoned-lock isolation while adding Glen's explicit matrix-ID checks.
  Glen's upstream acceptance is not a new verdict for this merged candidate.

- Reconciled the tutorial fix from `89ee68fe` with the restored `.10` candidate:
  updated only 14 version/audit labels in the three retained PATZ1 assay reports
  and their checksums. Scientific results, refreshed JASPAR figures and the new
  version-drift regression remain unchanged. These normalized tutorial snapshots
  are not a new runtime acceptance claim.

- Added build-only installer/container CI dispatch with a full candidate SHA
  and `publish=false` default. Shared checks bind version, source, lockfile and
  workflow revision; installers retain digest-bound packages/receipts and
  containers retain both runtime identities plus no-network entrypoint smoke.
  Publication needs an explicit manual request or published-release event and
  a matching existing tag; tag pushes alone no longer publish GHCR images.
  Offline synthetic policy regressions run in CI. Native packaging, Docker
  execution and Glen's scientific/performance acceptance remain unverified.

- Corrected the premature `.11` version advance: `.10` remains unreleased until
  Glen supplies a readiness verdict and the release owner approves publication.
  Restored workspace/package and documentation version references to `.10`,
  transferred the pending exact-candidate ledger to its release notes, and
  retained `.11`'s draft path as a correction notice. The existing `.10` tag is
  unchanged and is not evidence of acceptance of the current candidate.

- Adjusted the synthetic general-locus motif island and its sequence-hash binding
  so the exact 16 bp TP73 matrix still exercises a one-base overlap with SP1.
  The regression retains overlap and coordinate checks. The affected locus/TATA
  tests now restore bundled matrices under the shared lock and recover the test
  serialization guard after a prior panic, without masking the original failure.
  Updated only the stale `.10` package/audit labels in the three retained PATZ1
  assay reports to `.11` and refreshed checksums; primer sequences, scores and
  verdicts are unchanged. A cheap report-version regression catches future release
  drift. Current-revision builds and runtime tests remain for Glen/CI.
- Refreshed the PATZ1 locus-evidence SVG and synthetic TP73 promoter score-track
  SVG/similarity table after the exact JASPAR 2026 PFM correction, including their
  tutorial checksums. The focused PATZ1 workflow regression now also compares
  its output with the retained snapshot; full tutorial drift checks remain strict.
  Artifacts were regenerated offline with the existing binary, unchanged scoring
  and rendering code, and the current full-matrix runtime catalog. Current-revision
  builds and tests remain delegated to Glen/CI rather than claimed from that run.
- Made the conservation tutorial's BLAST runtime check optional when native
  tools are missing, without installing tools or treating a skip as acceptance.
  Installed-tool failures remain errors, and all tutorial drift checks remain
  active; generated documentation no longer depends on BLAST availability.
  Added a source-controlled three-isoform TP73 CDS fixture with ENA provenance,
  hashes, a tool-free provenance test and an optional real-index/self-match test.
  Runtime verification is delegated to Glen/CI; no local build or native test
  was run for this change.
- Integrated Glen's live X11 acceptance corrections from `c7f3f005` while
  preserving native-window, focus, screenshot-provenance and typed-outcome
  boundaries. The Simple-PCR GUI starter now uses the same 800-base TP73
  extract as its oracle, retaining the source and explicit coordinate mapping
  instead of designing on the full locus. Its ten-minute live gate is unchanged.
- Prepared the exact-candidate scientific, GUI, benchmark and packaging gates.
  Their initial `.11` designation was premature and is corrected to `.10`
  above; no earlier green result is promoted to candidate acceptance.
- Added actual Ubuntu 24.04 x64 tarball construction and extracted-package
  smoke to release CI, with tracked resources, integrity inventory and
  revision/lockfile-bound platform receipts. Linux download availability still
  requires a successful tagged packaging run; Debian/RPM/AppImage remain deferred.
  `gentle_publication_report --help` now exits successfully without reading
  inputs, supporting the non-executing release entrypoint smoke.

- Saved-region genomic motif queries now preserve assembly references in their
  reports and report identities, validate them against the optional DuckDB
  package before reading hits, and return explicit incompatible/unverified
  assembly states without partial evidence. Matching genome ids cannot bypass
  the reference check. Focused protocol, provider and shared-shell regressions
  cover compatibility, missing identity, mixed-set rejection and read-only state.

- Added exact-product review and digest approval to the existing regulatory
  fragment GUI panel. Product DNA, topology, source instances and annotation
  omissions stay inspectable; creation uses the shared atomic operation and
  displays its receipt without promoting `not_evaluated` product QA to a pass.
  Input changes and replanning clear review, and creation consumes approval.

- Added a three-source TATA-box screen and DNA-viewer evidence workspace:
  source `regulatory_class=TATA_box`/legacy `TATA_signal` annotations, optional
  EPDnew BED8 + motif-table classifications, and strand-aware full-PFM TBP
  predictions. Exact model/input hashes, missing evidence, transcript TSS
  context, and EPD's promoter-level (not exact-site) meaning remain separate.
  Inspection is read-only and runs off the GUI thread; adding selected rows
  to the DNA map is explicit, digest-gated and undoable. CLI/shared shell,
  MCP `op`, workflows and language adapters use the same operations.

- Refreshed the built-in JASPAR 2026 catalog with all 2,633 exact full PFMs and
  pinned upstream provenance. Compact snapshots now supplement by exact
  versioned ID only; older matrices can no longer masquerade as newer IDs via
  a factor-name match. Explicit runtime matrices retain priority and the 2022
  archive remains available for explicitly identified historical inputs. TBP
  now uses its 7 bp MA0108.3 matrix, TP73 its 16 bp MA0861.2 matrix; the reporter
  disruption audit explicitly requests the latter. Existing saved reports and
  external scan databases are not rewritten; local scores using the old fallback
  can change on recomputation and must not be mixed as identical model evidence.

- Corrected MCP discovery for both regulatory-product operations: their shared
  typed `op` routes are now explicitly advertised instead of missing from the
  capability surface. Regression tests retain tool confirmation, digest approval,
  unchanged state on rejection and exact saved product content. Conservation
  now shares the Saved Genomic Regions opener, with tests for actual open/queued
  manager state and repeated reuse of an existing viewer, not status text alone.

- Surfaced the saved-genomic-regions manager as a first-class destination
  instead of a viewer-only control. A shared `saved-genomic-regions` UI intent
  now backs a `Genome > Saved Genomic Regions...` menu item, a command-palette
  entry, and headless `ui open|focus|close saved-genomic-regions`, so agents
  reach the same window as people. The `regions create/capture/list/update/
  import/export` routes now project as GUI-prominent in the parity matrix,
  matching the controls that actually drive them; `regions inspect` and
  `regions derive` stay shell-only because no GUI control exists for them yet.

- Linux tutorial GUI acceptance now binds each semantic viewport to its exact
  native X11 client and translates egui client-area coordinates through a
  stable root-screen client origin before input or screenshot annotation.
  Window decorations can no longer displace clicks/crops, repeated pointer
  locations do not deadlock `xdotool --sync`, and network isolation compares
  against a caller-captured parent namespace without requiring `/proc/1`.
  Child viewports now publish fresh semantic generations and exact hover state;
  the runner flushes deferred metadata before scientific actions, records
  bounded scroll navigation, and requires a new dirty transition before saving
  results. Detached GUI operations explicitly wake the root project view.
  Primer-design workers use a named 16 MiB stack instead of aborting on real
  designs, and the digest row remains reachable in ordinary-width windows.

- Added a manifest-driven companion for reproducibly extracting transcript-TSS
  promoter windows through GENtle across catalogued genomes/releases, exporting
  exact sequence/provenance rows, collapsing identical windows, and preparing
  separate candidate-pool BLAST and permissive canonical-k-mer comparison
  resources with command, tool, artifact, and checksum receipts. The companion
  keeps whole-genome uniqueness, orthology, TF binding, and regulatory function
  outside the claims of candidate-pool similarity.

- Regulatory-fragment plans now resolve explicitly supplied, byte-hashed typed
  locus/reporter content for Ensembl annotation, regulatory-model scores and
  CUT&RUN/chromatin lanes. Current sequence/anchor, assembly, gene-annotation
  release, selected row identities and coordinates are checked. Original
  source payloads and unavailable states are retained; citations alone remain
  unevaluated and no overlap is promoted to regulatory activity.

- Added separate exact-product planning and digest-approved atomic
  materialization for ordered regulatory-fragment instances and spacers.
  Proposals bind uppercase DNA, topology, output IDs, projected annotations and
  explicit annotation omissions. Changed sources, tampering and output collisions
  fail without partial products. The legacy single-fragment materializer is
  unchanged; these are designed molecules, not validated cloning reactions.

- Added typed Linux GUI acceptance contracts for branch/reverse-complement and
  restriction digest alongside Simple PCR, with semantic controls reached by
  ordinary X11 input. Starter projects remain distinct from completed oracles;
  sequence verification compares bases, topology, annotations and end geometry,
  not just product IDs. Live Xvfb replay remains required before release sign-off.

- Added the missing Genomic Region Conservation command-palette action, which
  opens saved-region selection and preserves that request during deferred
  sequence loading. Corrected glossary smoke inputs for JSON report/plan
  payloads and mutually exclusive motif-evidence targets. Tutorial generation
  tests now scope their native BLAST tools so concurrent test stubs cannot
  invalidate the synthetic homology indexes.

- Completed the offline conservation tutorial beyond the initial screen. A
  small orchestration-only companion now invokes GENtle for the SVG and four
  module scenarios, retains exact workflows/requests and output hashes, and
  verifies insertion provenance, decisions, and read-only project preservation.
  Synthetic evidence cases make standalone, shared-locus paired, gap, and
  strict-repetition outcomes explicit. GUI instructions cover request exchange,
  virtualized block navigation, and cancellation without claiming live Xvfb
  acceptance; the remaining GUI acceptance check is tracked in the roadmap.
  Visual verification also separated the SVG support heading from its first
  lane label, with a structural spacing regression assertion.

- Conservation alignment and block lists now use visible-row layout. All
  retained loci remain reachable and block selection jumps to the matching
  query tile. Active BLAST searches emit bounded heartbeats and support Cancel
  through the existing child supervisor; switching/closing the workspace
  cancels work and late results are query-binding checked. Offscreen egui tests
  cover a 100-kb/80-row view and a real spawned synthetic child tests cancellation.

- The Conservation workspace now edits and imports/exports the shared homology
  request rather than always running defaults. Target IDs, required/optional
  choices, orthology loci/provenance, catalog/cache paths, and all search
  thresholds remain intact across GUI/CLI exchange. Region/digest mismatches
  fail before import; execution uses an immutable request copy. New semantic
  controls and deterministic import-binding tests cover the workflow.

- Paired conserved-module hypotheses now verify target-locus geometry instead
  of query spacing alone. Typed partner contexts retain block coordinates,
  strand, HSP sources, query/target gaps, and pass/failure reasons. Exact gap
  preservation is the default; an explicit gap-difference tolerance is
  available. Synthetic regressions cover reverse orientation, changed spacing,
  tolerance, reordered blocks, and separate loci.

- Promoter-module assessment now distinguishes an unassessed same-genome
  search from observed zero repetition. Missing, unrequested, and
  budget-exceeded targets cannot pass the uniqueness rule or justify a
  standalone/paired candidate; completed zero-hit searches remain evaluable.
  Synthetic regressions cover these states without changing operation inputs.

- Corrected regulatory-fragment plan SVG source-bar placement and base-pair
  tooltips. Stable construct aliases and bounded labels keep long plan/member
  ids from obscuring contrast explanations; full ids remain in SVG tooltips.

- Added a deterministic offline regulatory-fragment panel tutorial. It binds
  three exact ROIs on the pinned Ensembl-116 SERPINE1 locus to caller-declared
  candidate, partner, and promoter-context roles, then plans the bounded
  eight-member contrast set with only the requested order, orientation, and
  spacing variants. The generated locus figure, workflow assertions, evidence
  lane review, and CLI/GUI instructions preserve `not_evaluated` semantics and
  stop before unsupported ordered multi-fragment materialization.

- Added read-only genomic-region homology and promoter-module assessment.
  `regions homology-screen` searches only validated local genomic-DNA BLAST
  indexes, binds every database content fingerprint, retains the exact
  same-genome locus as a control, and keeps expected orthologs, unassigned
  cross-species similarity, and same-genome non-self similarity distinct.
  Query-referenced rows use fixed query columns (`.`, substitution, deletion,
  or blank); target insertions remain structured provenance and never widen
  the display. Exact-support blocks can be projected onto the shared gene-locus
  figure or assessed with `promoters assess-conserved-modules`, whose
  standalone, paired-context, repetitive, and insufficient outcomes retain
  their thresholds, evidence IDs, decision trace, alternatives, and explicit
  non-claims. The separate Conservation workspace runs on an immutable project
  snapshot with target/phase progress, deterministic JSON/SVG export, semantic
  GUI controls, and an explicit action for saving a selected block. Missing
  optional indexes remain typed unavailable and do not affect ordinary GENtle
  use. A synthetic offline tutorial documents the complete evidence boundary.

- Added the engine-owned regulatory-reporter study composer. One typed request
  now accepts an explicit gene list or prior resolved cohort, prepared genome,
  outermost-or-explicit transcript TSS policy, exact per-member evidence gates,
  vector identity, and mutation policy; the shared operation extracts annotated
  promoter loci, writes content-hashed candidate sets and a panel request, and
  returns the existing context-bound readiness report without planning or
  materializing constructs. Co-regulated cohort provenance remains a distinct
  perturbation-response evidence row rather than an occupancy or causality
  claim. The shell, MCP generic-operation surface, Agent Assistant template,
  protocol, CLI reference, and reporter-study playbook expose the same route.

- Hardened optional DuckDB-backed genomic motif evidence with explicit
  per-contig constant scan bounds for Parquet predicate pushdown, regression
  coverage for half-open geometry, truncation, package containment, geometry
  mismatch, and package-fingerprint changes, and direct queries over saved
  genomic region sets through the existing shared operation.

- Added thin GUI and shell consumers for exact regulatory-fragment panels. The
  Promoter design window now binds candidate, partner, minimal-promoter, and
  reference-control roles from persisted genomic regions, declares exact
  comparison geometry, runs the shared read-only planner, caches all independent
  evidence lanes, and exports digest-valid JSON/SVG artifacts. Dedicated
  `promoters regulatory-panel-plan` and `regulatory-panel-render` routes expose
  the same engine operations without adding adapter-local biology; ordered
  multi-fragment materialization remains explicitly unavailable.

- Populated the regulatory-fragment planner's five sequence-computable
  evidence lanes with deterministic typed observations: full-fragment matches
  in ROI-bound reference sequences, global and exact-word panel/vector
  similarity, existing construct-reasoning repeat/low-complexity findings,
  pair-specific junction matches, and existing panel-wide cloning risk.
  Evidence lanes carry stable assessment ids/digests and lane-local findings;
  Ensembl, TFBS, and CUT&RUN citations remain explicitly `not_evaluated` until
  their typed report content is available. Added a passive shared SVG renderer
  for genomic anchors, ordered construct geometry, contrasts, evidence states,
  omissions, blockers, and scientific non-claims.

- Added the read-only first slice of an exact regulatory-fragment contrast
  planner. Versioned request/plan records bind persisted ROI identity and
  content, current sequence projections, assembly/release, vector context,
  explicit A/B geometry, policy, evidence citations, and bounds. A deterministic
  minimal-cover algorithm emits exact inserts, pairwise contrasts, typed
  inclusion/omission reasons, cloning feasibility, conservative labels, and
  eight separate evidence lanes under an exact approval digest.
  Ordered multi-fragment materialization remains explicitly unsupported rather
  than being forced through the legacy byte-compatible single-fragment panel.

- Made tutorial GUI screenshots updateable evidence rather than anonymous
  bitmaps. The external X11 acceptance runner now preserves one untouched raw
  capture, binds it to the exact source/binary, tutorial contract, semantic
  snapshot generation, target scope and physical-pixel rectangle, and emits a
  versioned provenance sidecar. Whole-screen orientation and padded interaction
  views are lossless SVG projections of that same PNG, with explicit crop
  transforms and hashes; typed reports and saved state remain the scientific
  oracle.

- Bound newly composed locus reports to exact DNA and genome-anchor identity.
  The inspector rejects mismatched imports, treats unbound legacy reports as
  historical evidence, and rechecks staged reporter regions before saving.
  Schema-directed loading now preserves reporter-comparison envelopes through
  preview, copy, JSON, SVG, and PDF export instead of accidentally parsing them
  as plain locus reports. Interactive inspection adds individual transcript/CDS,
  translation-boundary, occupancy/chromatin, retained-site and canonical
  reporter rows, material legends, and shared numeric TF-score axes. Headless
  pointer-driven regression coverage follows negative-anchor selection through
  region save, project reopen, and BED/JSON export; external desktop acceptance
  remains a separate release gate.

- Added engine-owned, portable genomic regions of interest and region sets.
  Canonical records bind explicit species/assembly/contig identity, 0-based
  half-open geometry, strand, optional exact sequence projections, independent
  evidence references, explicit derivations, and stable identity/content
  digests. Shared operations and `regions ...` routes cover create, source
  capture, list, inspect, presentation updates, union/intersection/hull,
  bounded import, and JSON or BED6+manifest export across CLI/shell/MCP and
  adapters. The DNA viewer now offers a resizable Saved genomic regions
  manager, selection/CUT&RUN/Ensembl capture actions, portable copy/export, and
  locus overlays. Evidence-available saved occupancy regions now also draw
  very thin boundary guides through every coordinate-bearing locus track,
  keeping a deliberately selected dominant CUT&RUN window visible without
  deriving dominance from incomparable lane scores. A generated offline
  SERPINE1 tutorial exercises the complete workflow with pinned public
  annotation plus clearly synthetic regulatory and occupancy evidence.
  Splicing Expert alternative-boundary details are now sorted before
  fingerprinting so independently generated locus reports remain byte-stable.

- Made gene-locus regulatory score lanes quantitatively readable. Every JASPAR
  or provider-neutral lane now has a labeled zero-based Y axis with midpoint
  and maximum ticks; background-tail rows identify their displayed value as
  `-log10 Ptail`, rather than suggesting that it is the underlying LLR. The
  shared renderer floors negative source samples at zero and omits negative
  thresholds/sites from SVG, PNG, and PDF presentation while retaining the
  original values in the portable report for audit.

- Added optional Ensembl Regulation 2026-08 annotation resources for human
  GRCh38/hg38 and mouse GRCm39/mm39. Explicit resource commands fetch a pinned
  annotation API snapshot (or consume a complete offline API response),
  normalize it into a deterministic interval file, and build a content-bound
  sparse index. Shared engine/shell operations query or materialize promoter,
  enhancer, open-chromatin, CTCF, and EMAR features with release,
  species/assembly, coordinate, associated-gene, and source-digest provenance.
  The catalog exposes the corresponding activity-matrix and primary-analysis
  locations while keeping annotation, activity, and quantitative signal as
  separate evidence layers. Missing optional resources do not affect startup
  or unrelated GENtle functionality.

- Integrated pinned Ensembl Regulation annotations into canonical gene-locus
  and promoter-reporter preparation. Optional bounded index queries now retain
  source/release/assembly and content-digest bindings, conservative TSS and
  reporter-overlap geometry, typed unavailable states, and optional exact
  digest locks without materializing project features. The combined renderer
  adds a capped Ensembl-only section with safe live provider links; PDF export
  writes matching URI annotations over the raster-backed page. SCREEN evidence
  remains a separate capability and missing Ensembl resources remain inert.

- Added optional ENCODE SCREEN Registry V4 enhancer-like cCRE resources for
  human GRCh38/hg38 and mouse GRCm38/mm10. Explicit resource commands can
  download or index the external ELS BEDs; content-bound sparse indexes support
  fast anchored-locus overlap reports and materialization as ordinary
  `regulatory_region` features. Species/assembly and BED hashes are checked
  before projection, biological non-claims are carried in the report, and
  missing optional resources add no startup work or loss of unrelated
  functionality.

- Closed the remaining tutorial GUI acceptance isolation/typing gaps: acceptance
  profiles are now the closed `smoke`, `offline-core`, and `full` vocabulary;
  ordinary tutorial project builds use process- and invocation-specific
  temporary workspaces; and the external GUI runner supplies an isolated
  `TMPDIR` alongside its isolated HOME/XDG profile.

- Grounded every Agent Assistant request in a prompt-matched projection of
  GENtle's helper/vector catalog, including exact known product, catalogue,
  accession, constraints, source URLs, and valid retrieval routes. Matching
  also uses bounded recent conversation context, so follow-up questions can
  recognize an earlier vector reference such as Promega pGL4.10[luc2] instead
  of asking the user to supply information GENtle already has. The pGL4.10
  card now points at Promega's current E6651 product page rather than its
  retired product-family URL.

- Added per-request public-web research for Pi Local. A visible GUI checkbox or
  `agents ask --allow-web-research` explicitly enables only the co-shipped
  public search and page-reading tools; Pi still has no shell, project-file,
  credential, or private-network access. DNS and redirects are checked,
  responses are bounded, obviously query-unrelated search responses fail
  closed, and the contract forbids transmitting sensitive project material.
  Actual search/page provenance is attached by the bridge as
  `gentle.agent_web_research.v1`, and the GUI shows those sources separately
  from model prose. Native models cannot self-assert that audited provenance.

- Added context-bound promoter-reporter panel readiness inspection. The new
  engine report and `promoters panel-readiness` route accept either a panel
  request or a prior proposal, reuse exact vector and candidate/TSS/evidence
  resolution, rerun the complete detached planner, reject stale proposal
  content, and distinguish review-ready from exact-digest materialization
  readiness. Per-member evidence kinds remain machine-readable; missing
  evidence stays explicit without being interpreted as absent occupancy, and
  no durable Boolean can outlive changed project or file content. The route has
  direct CLI, GUI-shell, dedicated read-only MCP, and
  generic operation parity. Also linked the promoter-architecture CLI example
  to its protocol schemas while leaving the broader gene/cohort-to-panel
  composer on the roadmap.

- Closed the final reported PATZ1/GUI-audit regressions after the strand fix.
  The dedicated Criterion package now enables the feature-gated desktop GUI
  modules it benchmarks without restoring root application binaries to the
  benchmark build, and its headless frame path explicitly consumes egui 0.36
  texture deltas instead of panicking without a renderer. Added a
  contract-driven Linux/X11 tutorial acceptance runner
  that validates the Rust-owned closed control catalog, materializes isolated
  starter/oracle projects through shared workflow rewriting, sends only ordinary
  desktop events, saves through the GUI, and retains content-bound snapshot,
  screenshot, project, command, fact, and report evidence with distinct product,
  contract, and harness failure classes. Regenerated and re-reviewed the PATZ1
  locus evidence artifact against the corrected strand-aware renderer.

- Corrected negative-strand Ensembl locus rendering by separating genomic gene
  strand from the direction of the already-oriented local sequence axis.
  Gene-locus reports now carry an explicit, backward-compatible local-axis
  direction; codons, TF-score sites, motif hits, and reporter transcript/TSS
  rows expose both local and genomic strand semantics. A gene-oriented
  negative-strand regression covers descending genomic labels, ATG-before-stop
  display order, occupancy/PWM coordinates, reporter geometry, and the
  existing genomic-orientation PATZ1 counterexample.

- Added an explicit reporter-material legend to every promoter-reporter SVG
  path so orange spliced exon/cDNA stretches are distinguished from teal
  genomic source intervals and schematic red `LUC` blocks in both standalone
  and combined gene-locus figures. Expanded the offline LOCUSDEMO acceptance
  figure with independently scaled local JASPAR inputs for PATZ1 and E2F1
  alongside its existing TP73 and SP1 rows.

- Added optional, read-only access to finalized `jaspar-mapping` sparse
  whole-genome motif packages through `gentle.genomic_motif_evidence.v1`.
  Explicit bounded motif sets can be queried over an anchored DNA window or
  several BED-style genomic intervals from the shared CLI/shell/agent route;
  the DNA viewer runs the same operation in the background and displays a
  transient overlay. Reports retain package, DuckDB, score-policy, selected
  Parquet-inventory, threshold-floor, compatibility, and truncation
  provenance. Missing packages or DuckDB executables are typed optional
  states: they add no startup work and do not disable GENtle's local TFBS
  scans or score tracks. The command palette opens an existing anchored DNA
  viewer for this workflow and falls back to genomic-sequence retrieval when
  that prerequisite is missing.

- Added an external Linux/X11 tutorial-acceptance runner for the typed GUI
  contract. It prepares distinct starter/oracle projects through
  `gentle_examples_docs`, resolves pseudonymous sequence scopes with GENtle's
  canonical helper, drives only ordinary `xdotool` events, saves through the
  GUI, and independently verifies typed facts and reports. Per-step ledgers
  bind semantic rectangles, snapshot generations, X11 events, verifier output,
  screenshots, project/artifact hashes, clean-profile settings, and an explicit
  network-enforcement declaration. Linux acceptance also records a named EWMH
  window manager and the exact starter/oracle workflow sources. The Simple PCR
  contract now includes the main-window sequence-opening action, removing its
  former untyped setup step.

- Hardened typed tutorial GUI acceptance before adding an external runner.
  Contracts now target only a closed semantic-control catalog with declared
  interactions and authority, distinguish project persistence from scientific
  effects, replace rather than append text under target-specific policies,
  reject vacuous verifiers and unsafe artifact paths, and verify sequence-id
  mappings against executed starter/oracle state. The Simple PCR oracle now
  proves a non-empty ROI-flanking pair rather than report existence alone.
  Semantic snapshots publish clipped interaction geometry, and the PCR
  Designer reports `blocked` until active sequence content renders.

- Hardened the composed gene-locus evidence contract after external review.
  Every explicitly requested occupancy/chromatin lane now survives as a typed
  `available`, `not_prepared`, `no_compatible_interval`, or
  `assembly_mismatch` row with stable source/digest/assembly and explicit
  assay/mark/factor metadata. Regulatory score tracks now use typed calibration
  states and exact calibration id/digest bindings; prose no longer authorizes
  shared scaling, different matrices/models/providers fail closed without an
  exact cross-source calibration, and per-source factor bindings remove
  multi-matrix label ambiguity. The offline preparation acceptance now checks
  SVG, PNG, and PDF, while a pinned public Ensembl-116 SERPINE1 case composes
  its reporter rows with clearly synthetic evidence in the canonical figure.

- Added the first typed tutorial GUI acceptance contract for
  the offline Simple PCR walkthrough. The source-owned contract binds prose
  steps to semantic GUI controls, an incomplete starter, a separate oracle,
  closed interaction kinds, visual evidence, and engine fact expressions;
  deterministic tests reject pre-completed starters and require the oracle to
  satisfy the completion fact. Known-path File-menu saves now avoid native file
  dialogs, semantic snapshots expose project save state and PCR Designer
  controls, and the engine fact graph exposes closed-world
  `primer_design_report.exists`. This establishes the contract and proof
  boundary only; the external Python/Xvfb checkpoint-ledger runner remains a
  pre-release follow-up.

- Composed the canonical promoter-reporter architecture comparison with the
  normalized gene-locus evidence contract. Reporter requests may now embed one
  locus-evidence request; the report retains both contracts, and the existing
  reporter renderer projects its already-audited design segments onto the same
  strand-aware axis as occupancy/chromatin lanes, predicted TF score tracks,
  transcript models, and the genomic scale bar. Synthetic luciferase coding
  bodies appear as attached, explicitly non-scale `LUC` blocks rather than
  receiving invented genomic coordinates. `PrepareGeneLocusEvidence`
  can bind and export that combined report and SVG/PNG/PDF family directly;
  legacy reporter requests and figures remain unchanged. Documented
  `spliced_5utr`/`genomic_5utr` architecture tokens are also accepted as input
  aliases for the historical compact serde spellings.

- Updated the complete egui desktop family from `0.35.0` to `0.36.1`, including
  `eframe`, `egui_extras`, and the vendored CommonMark adapters. Keeping the
  family on one version avoids incompatible duplicate `Ui`/`Widget` types and
  makes the upstream macOS viewport/fullscreen changes available for the next
  manual window-stability smoke; this does not yet claim that smoke has passed.

- Added an engine-owned regulatory-partner screen for resolved gene sets. The
  portable report records uncapped threshold-passing anchor/partner motif hits,
  exact promoter and genomic coordinates, every motif tuple, source-report
  hashes, and evaluated/unevaluated promoter-occupancy states in a replayable
  decision tree. `gene-sets regulatory-partner-screen` exposes the same
  operation used by the Gene Set Inspector, where tree-node hover highlights
  matching genes and gene selection paints contributing motif and TSS spans on
  strand-aware promoter DNA. The screen remains association evidence and makes
  no unique-factor, causal-regulation, temporal-order, or distal-element claim.

- Generalized the engine-owned gene-locus evidence figure into an end-to-end
  Ensembl-to-artifact workflow. Ensembl imports now persist verified canonical
  genome anchors and annotation-derived versioned isoform panels without
  guessing missing CDS geometry; typed occupancy/chromatin roles, independent
  provider-neutral TF score tracks, and hidden/automatic/fixed genomic scale
  bars share one portable report and renderer. `PrepareGeneLocusEvidence`
  composes explicit-network or offline Ensembl input, BED/BigWig projection,
  SVG plus optional PNG/PDF, and a digest-bound receipt with local paths
  redacted by default. A synthetic public fixture exercises two transcript/TSS
  and CDS-start classes, TP73/H3K4me3 lanes, two JASPAR requests, an offline
  external score provider, and an exact 1000 bp scale bar.

- Added an engine-owned, read-only promoter-reporter architecture comparison
  for transcript-rich loci. One portable request/report now separates
  TSS-proximal transcriptional, synthetic spliced-5'-UTR, genomic-5'-UTR, and
  explicitly requested endogenous-ATG fusion models; reuses fail-closed CDS
  phase/split-codon geometry; reports ordered/total/max intron burden and ATG
  policy; and keeps initiation evidence, theoretical motifs, and CUT&RUN
  occupancy as non-interchangeable evidence layers. Shared JSON/SVG exports,
  shell/CLI and generic MCP reachability, and a thin Promoter Design inspector
  use the same contract. A pinned Ensembl-116 GRCh38 SERPINE1 fixture verifies
  two TSS classes, one common CDS start, and representative leader geometries
  without treating annotation or occupancy as promoter usage.
- Generalized the approval-gated promoter-reporter panel from a mandatory
  luciferase/p53-mutant pair to an evidence-guided regulatory reporter
  contract. `native_only_v1` now emits one unchanged construct per member,
  member-specific overrides retain explicitly requested p53-family controls,
  motif/interval/variant anchors and overlapping evidence are bound into the
  proposal digest, and `canonical_cds_start_exclusive` retains the complete
  annotated 5' UTR without copying source-ATG bases. Final products preserve
  catalog-required vector annotations generically; legacy pGL4/luc2 fields and
  p53-family behavior remain compatible. Added a matching Agent Assistant
  template and conservative local-model playbook.

- Added offline, anchor-oriented ortholog promoter conservation comparison.
  Resolved equal-window cohorts can now be globally aligned through
  `orthologs conservation-comparison`, with indel-aware pairwise evidence and
  exact shared intervals reported in promoter-relative and genomic anchor
  coordinates. Existing ortholog promoter sequence similarity now uses the
  shared global aligner instead of direct prefix identity.
- Restored release-container builds after the Affymetrix platform registry
  became a compile-time engine resource. The Docker context now admits and the
  builder copies only that small tracked registry from the otherwise excluded
  `data/` tree, without packaging experimental or prepared resource data.

- Stabilized primer Tm values across operating-system math libraries by
  quantizing shared Tm, Tm-difference, and derived score metrics to nanodegree
  reporting precision before ranking and serialization. This prevents
  insignificant platform-dependent floating-point tails from changing Pareto
  membership, retained tutorial reports, and their checksums; ties are now
  resolved deterministically at the declared precision.

- Hardened Splicing Expert cache identity at the GUI boundary. Serialized view
  fingerprints are now recomputed once when Splicing Expert or RNA-read windows
  accept a view, so stale or fabricated digests cannot retain stale biological
  presentation data while normal repaint lookups remain constant-time. RNA-read
  histogram inputs now use an explicit monotonic data revision instead of
  vector addresses and lengths.

- Corrected semantic GUI publication for sequence nodes in the scrollable
  project graph. Partially visible nodes now publish only their clipped,
  clickable viewport intersection, while fully offscreen nodes remain
  discoverable but report `visible=false`; semantic smoke drivers can no longer
  select a stale offscreen coordinate from a large project graph.

- Isolated external Criterion audits in a dedicated, non-published
  `gentle-benchmarks` workspace package. Routine and exact release-like modes
  now compile GENtle as a library without preparing its seven application
  binaries or enabling screenshot capture; benchmark algorithms, fixture
  hashes, scientific assertions, profiles, and auditor ownership are unchanged.

- Completed cross-viewport publication for the opt-in semantic GUI snapshot.
  Root frames now retain the latest rectangles and unsettled state from active
  native children while dropping closed viewports, and the Linux TP73 smoke
  opens a project-graph sequence through its read-only semantic rectangle
  before waiting for the DNA splitters.

- Closed the remaining Splicing Expert-adjacent stale-cache path in the
  RNA-read seed histogram. Its biological presentation key now reuses the
  engine-fingerprint/content-digest identity of `SplicingExpertView` instead of
  a process pointer, so changed exon geometry invalidates exon/intron guides
  even when the view allocation address is unchanged. Progress and seed-catalog
  snapshots retain their constant-time identities behind explicit replacement
  invalidation.

- Repaired the opt-in semantic GUI release surface for the independently
  scheduled native DNA child viewport. Agent-help controls now receive explicit stable window
  identities instead of guessing from translated titles, repeated child
  repaints replace their previous rectangles without weakening duplicate-id
  checks within one paint, and the Linux smoke waits for the DNA viewer plus
  splitter rather than accepting an earlier settled main-window snapshot.

- Made canonical-CDS-start promoter-reporter extension fail closed on
  `codon_start`/`phase` offsets, conflicting or malformed entry annotations,
  5'-partial location markers, and non-`ATG` entry triplets. Split start codons
  remain supported on both strands, while UTR/uORF analysis no longer proceeds
  from a boundary that cannot establish a canonical translation start.

- Removed repeated full-view hashing from the idle Splicing Expert render path.
  Engine-built views now carry a stable SHA-256 presentation fingerprint that
  the GUI can compare in constant time, while legacy and manually constructed
  payloads retain the prior content-digest fallback. Deterministic engine and
  GUI regressions pin both paths.

- Corrected transcript-bound promoter-reporter extension when an annotated CDS
  start codon crosses an exon junction. GENtle now consumes the first three
  coding bases from transcript-ordered CDS ranges on either strand, extends the
  genomic fragment through the final contributing base, and records both the
  enclosing span and exact codon-source ranges. Forward/reverse split-codon
  regressions and an end-to-end plan/materialize test protect the construct
  sequence and approval-bound audit.

- Hardened the splicing evidence implementation after review. The Splicing
  Expert presentation cache now uses a streaming content digest over the exact
  transcript/exon/junction inputs it renders instead of a process pointer.
  Cryptic-splicing tests now pin in-frame versus frameshift consequences and
  all donor/acceptor insert-boundary classes. Added an opt-in, bounded
  reference-parity test that normalizes user-supplied MaxEntScan tables and
  compares native Rust scores with upstream `score5.pl`/`score3.pl` without
  bundling or redistributing those resources.

- Closed the reproducible `v0.1.0-internal.10` integration gaps without adding
  adapter-only biology. The generic confirmed MCP `op` boundary now advertises
  and tests the existing typed UniProt linked-transcript inventory and
  cryptic-splicing inspection/export operation family, including typed errors
  and explicit JSON/SVG output boundaries; host-local MaxEnt resource
  normalization remains an explicit non-portable exclusion. Splicing Expert
  now resolves isoform panels from those imported for the active sequence: one
  panel is seeded, multiple
  panels require an explicit persisted choice, no panel remains blocked, and
  the unrelated global panel-editor value is a separately labelled advanced
  action. The affected tutorial command and review records were re-audited,
  while release notes now keep TP73/PATZ1 GUI smoke and copied-state IRF9
  acceptance as pending pre-tag gates on the exact candidate revision.

- Added an explicit transcript-bound extended-fragment policy to promoter-
  reporter panel requests. Extended members now derive their genomic endpoint
  through the selected transcript's annotated CDS start codon, fail closed on
  missing or ambiguous transcript/CDS geometry, and retain a portable boundary
  audit. The audit reports spliced 5'-UTR exon geometry plus typed upstream-ATG,
  uORF, and intervening-intron warnings; CLI/MCP JSON and the Promoter design
  review consume the same proposal object. Core-fragment behavior is unchanged.

- Completed the engine-owned cryptic-splicing inspection arc without changing
  `gentle.cryptic_splicing_screen.v1` semantics. Portable operations and shared
  shell routes now inspect/export/render the screen, join digest- and
  coordinate-bound RNA junction evidence in
  `gentle.cryptic_splicing_evidence_overlay.v1`, and separately project
  candidate removals onto digest-bound UniProt feature geometry in
  `gentle.cryptic_splicing_protein_projection.v1`. Added optional native
  MaxEntScan scoring over provenance- and table-hash-bound user resources,
  deterministic global top-K selection for scored searches, explicit
  evaluated/reported/ranking accounting, source binding on newly generated RNA
  reports and UniProt projections, operation/run identities, stale-model-aware
  GUI controls, and JSON/SVG parity. Missing, invalid, mismatched, or legacy
  evidence remains absent/failed/not-assessable while structural rows remain
  inspectable; no candidate is treated as observed splicing without bound RNA
  support. All five portable cryptic-splicing routes are now projected through
  the confirmation-gated MCP `op` tool; user-supplied MaxEnt resource sync
  remains an explicitly documented external-mutation exclusion.

- Completed the approval-gated promoter-reporter panel arc with shared
  `PlanPromoterReporterPanel` and `MaterializePromoterReporterPanel` operations,
  `promoters panel-plan|panel-materialize` shell/direct-CLI routes, fact-aware
  introspection, and a thin Promoter design GUI. Read-only planning now composes
  selected promoter candidates, exact vector identity, stated-rule
  wild-type/mutant pairs, shared restriction or Gibson strategy, cloning
  primers, sequence-accurate circular products, feature checks, and planned
  GenBank/SVG/manifest exports under one content digest. Materialization
  requires that exact digest, recomputes all bound state and file inputs,
  refuses drift and overwrites, commits atomically, and returns a state-bound
  receipt. Requests must now select the explicit
  `p53_family_core_disruption_v1` mutation policy; omitted policy fails closed,
  and study-specific caveats are request-bound rather than hard-coded into the
  generic operation. A synthetic offline tutorial demonstrates the review
  boundary without bundling or impersonating pGL4.10, and behavioral tests
  cover deterministic planning, wrong/stale approval rejection,
  product/manifest creation, and GUI cache parity.

- Added a stated-rule p53-family response-element disruption report for
  promoter-reporter design. V1 changes only the conserved oriented C/G core
  positions in one or two contiguous 10-bp half-sites, preserves sequence
  length, and separately audits TP73/TP53/TP63 JASPAR local score maxima plus
  newly created or lost sites for the selected cloning enzymes. The PWM audit does
  not optimize substitutions, and the report explicitly avoids functional
  ablation or occupancy claims.

- Added a deterministic promoter-reporter panel cloning strategy report that
  composes the existing vector MCS ordering and restriction-site scanner. It
  selects the first directional enzyme pair without an internal recognition
  site in any panel insert, records every blocking insert/site count, and falls
  back explicitly to Gibson when the vector has no ordered pair or every pair
  is blocked.

- Added catalog-owned exact reporter-vector identity validation to the existing
  reporter construct handoff. The built-in pGL4.10[luc2] helper entry now pins
  Promega E6651 / GenBank AY738222.1 metadata and required MCS/luc2 annotation
  bounds without bundling the commercial sequence. Explicit fetches and
  handoffs report observed values, derived unique sites, and enzyme-name
  equivalence notes; absent or rejected exact identity suppresses construct
  commands. Deterministic offline tests use a provenance-labelled synthetic MCS
  fixture that is explicitly refused as pGL4.10, while real retrieval remains
  opt-in.

- Generalized the existing promoter-reporter candidate operation without
  adding a new operation or schema family. Transcript promoter windows can now
  form deterministic same-gene/same-strand TSS classes when first exons overlap;
  class rows retain transcript membership, representative TSS provenance, and
  a machine-readable grouping reason. Reporter-fragment policy can resolve a
  local variant, local motif annotation, or explicit interval, union the anchor
  flank with strand-aware TSS geometry, and report overlength proposals as
  typed rejections. The omitted-policy VKORC1 variant path keeps its prior v1
  serialization and behavior, and motif annotations remain sequence evidence
  rather than occupancy or functional claims.

- Added feature-gated, path-free semantic GUI acceptance metadata for the
  bounded TP73/PATZ1 release path. Native harnesses can locate main/DNA,
  Splicing Expert, and Agent Assistant controls by stable dotted purpose IDs,
  domain-separated SHA-256 pseudonymous row scopes, post-layout logical
  rectangles, state, and frame
  generation without translated labels or fixed coordinates. The opt-in JSON
  snapshot is read-only and provides no listener, input injection, command
  execution, or screenshot-consent bypass. Scope hashes prevent literal-value
  disclosure but are not presented as anonymity for guessable inputs.

- Made both Splicing Expert `Use panel control` actions sequence-scoped. A
  shared TP53 default can no longer leak into a PATZ1 view; GENtle accepts the
  visible id only when it belongs to the active sequence and otherwise selects
  that sequence's most recently imported panel.

- Added a dedicated `bench-audit` Cargo profile for practical external
  Criterion sampling. It preserves release `opt-level=3` and stripping while
  using thin LTO, 16 codegen units, and the unwind panic strategy Cargo already
  requires for benchmark targets, avoiding a second root-library panic variant
  for integration-benchmark binary preparation. Plain `cargo bench` remains
  the exact release-like fat-LTO mode. Audit documentation keeps profile result
  trees and labels separate and forbids cross-profile baseline comparisons.
  Build revision tracking now watches repository-wide `packed-refs` only when
  the active branch has no loose ref, avoiding expensive audit-cache misses
  caused by unrelated Git maintenance in another worktree.

- Added a dependency-free, engine-owned cryptic-splicing structural screen for
  loaded sequence spans. The new `gentle.cryptic_splicing_screen.v1` report
  keeps GT-AG structural candidates, optional splice-model scores, observed
  junction evidence, and CDS consequences as separate evidence layers; applies
  deterministic pair budgets; and records content hashes and coordinate
  provenance. Shared shell JSON/SVG routes and one background Splicing Expert /
  Sequence Tools adapter expose the same read-only report without persisting
  candidate rows or treating a sequence motif as observed splicing.

- Added external-auditor-ready Criterion targets with GUI responsiveness as the
  primary concern. The real eager DNA-window constructor, deferred UI-thread
  hydration boundary, first embedded frame, and steady embedded frame now run
  against a feature-free control and the public TP73 locus with hash-bound
  benchmark identities. A secondary deterministic
  target exercises primer-specificity parsing and in-memory finalization at
  100, 1,000, and 6,600 HSPs. Criterion remains benchmark-only; GENtle authors
  provide compile/smoke evidence while Glen, the named external auditor for
  the current release assessment, owns stable-host baselines, real GUI/Puffin
  review, and the performance verdict.

- Made individual mRNA records directly usable from the DNA viewer: cached
  feature-tree rows now show spliced length and available transcript/isoform
  names, and their context menus copy raw or FASTA sequence or export FASTA
  through the shared strand-aware transcript derivation path. Medium-sized
  feature groups are virtualized earlier and the pane resize handle is easier
  to grab, reducing stalls while browsing transcript-rich annotations.

- Grounded the inner GUI Agent Assistant in the same recent-project, executable
  tutorial, and Configuration catalogs visible in GENtle. GUI requests now
  carry bounded `gentle.agent_gui_context.v1` rows with path-free recent-file
  metadata, opaque host-resolved ids, tutorial provenance/review fields, and
  exact parser-validated open commands. Added shared shell/MCP intents for
  opening a known recent project, building a tutorial project, and focusing one
  of the five Configuration tabs; stale/missing recent items fail closed and
  opening Configuration never silently mutates global settings.

- Corrected authoritative UniProt-linked transcript coverage so every inventory
  record is evaluated through its own mature-cDNA digest and exact panel
  equivalence group rather than inheriting the enclosing protein target's
  coverage. Versioned inventory transcript ids now match versionless local
  annotation by normalized Ensembl stable id while preserving exact source ids;
  legacy reports without the record-level join fail closed to unavailable.

- Joined content-bound UniProt linked-transcript inventories into transcript
  assay coverage resolution. Primer panels now retain off-locus denominator
  records, permit cDNA coverage inference only through exact mature-cDNA
  digests, keep genomic specificity separate, and reject assembly, annotation-
  release, missing-sequence, ambiguity, and unmatched-digest problems before
  Primer3. Audit-only requests remain compatible but do not produce an
  authoritative linked-record coverage claim.

- Added the deterministic `gentle.uniprot_linked_transcript_inventory.v1`
  evidence layer and shared `uniprot build-linked-transcript-inventory` route.
  Explicit UniProt isoform/transcript links are resolved against content-bound
  transcript FASTA resources; exact mature-cDNA identities carry hashes and
  lengths, while missing or conflicting off-locus records remain visible and
  cannot silently shrink a primer-coverage denominator.

- Kept narrowed UniProt primer panels honest about the broader annotation
  universe: assay reports now retain optional pre-narrowing exact-cDNA group
  denominators, handoffs distinguish unassessed from assessed-but-uncovered
  records, and engine-owned aggregate specificity/QC/order-readiness totals
  render with exact blocker identifiers. Legacy missing totals remain
  unavailable rather than becoming zero or pass.

- Added a fresh-session Agent Assistant start card for opening an existing
  sequence document or general Configuration. Suggested commands now apply
  their typed fact preconditions as live execution gates: blocked rows are
  dimmed, manual and automatic execution fail closed, and rows become runnable
  when an earlier action creates the required object. DNA-viewer UI intents now
  report queued/opening/focused state explicitly in Agent Assistant, while the
  deferred loader uses bounded repaint polling rather than an unthrottled
  spinner loop. Lazy-opened documents with more than 300 features now keep the
  expensive grouped feature browser behind an explicit load button instead of
  building it automatically in the second frame.

- Added plain, provenance-bound primer coverage denominators to experimental
  assay handoffs and publication QA: broader annotation transcript records and
  distinct mature-cDNA sequences remain separate from UniProt protein targets,
  linked transcript records, and distinct linked mature-cDNA sequences. Legacy
  handoffs now render missing denominator evidence as unavailable rather than
  zero, while existing specificity/QC/order-readiness gates remain unchanged.

- Made DNA-viewer opening truthful and non-mutating: the opening status and
  shared runtime frame now remain active through deferred payload hydration and
  the first real-content paint, then clear on readiness, failure, or closure.
  Opening no longer performs an eager unbounded restriction/computed-feature
  refresh against shared project state; eager windows retain their local
  derived-display initialization without the GUI-thread engine write lock or a
  false unsaved-project revision.

- Added user-approved, agent-requested screenshots without widening GENtle's
  headless capture boundary. `gentle.agent_response.v1` now accepts one bounded,
  path-free screenshot request; Agent Assistant shows its reason and provider,
  lets the user select one registered GENtle content window, and consumes a
  turn/provider/project/viewport-bound approval exactly once. The capture reuses
  the existing egui PNG/20 MiB/temp-file preview path and still requires `Ask
  Agent` before transport. Provider/project/window changes, decline, clear,
  timeout, replay, unsupported image systems, and active tasks fail closed;
  `screenshot-window`, native agent-requested capture, and adapter capture
  commands remain disabled.

- Grounded every Agent Assistant request in a bounded, path-free inventory of
  manifest-backed local references, and supplied Pi Local with the same shared
  parser contract as native providers. Agents are now instructed to prefer a
  prepared-genome `extract-gene` plus strand-aware `extend-anchor` chain before
  suggesting network retrieval. Direct Ensembl gene fetch remains available as
  a confirmation-gated fallback and now accepts an assembly assertion plus
  symmetric or directional 5-prime/3-prime flanks; imported annotations retain
  the actual expanded genomic span on both strands.

- Kept committed tutorial assay artifacts deterministic across Git checkouts by
  normalizing their selection-audit generator revision to the package version;
  ordinary engine reports still retain the complete source revision.

- Routed the separate Sequence tools surface through GENtle's hosted-window
  compatibility wrapper instead of constructing a direct `egui::Window`.

- Fixed Array setup navigation after sequence-specific controls moved into the
  separate Sequence tools window: the action now opens and scrolls directly to
  the Clariom D panel. Added a dedicated read-only `Microarrays` Configuration
  tab with file-role/source guidance and bounded checkout-local status for
  Thermo Fisher support archives, E-MTAB-14704 inputs, analyzed TP73 tables, and
  the synthetic demonstration output. The sequence panel reuses those checks
  for explicit local suggestions without downloading files, overwriting user
  paths, or presenting synthetic fixtures as biological evidence.

- Prevented automatic first-frame lineage panel fitting from marking a freshly
  opened, saved project as modified. Sequence-node opening now shows the
  translated `Opening DNA Sequence Viewer…` status while the viewer is queued
  or completing its first render, and removes it once the viewer is open.

- Moved sequence-specific configuration and execution controls out of the DNA
  map toolbar into a separate resizable Sequence tools window. Engine Ops,
  Shell, genome-anchor extension, repeat-index configuration, and the Clariom D
  probe-region workflow no longer consume map height; the new workspace has
  two-dimensional scrolling and German/English labels for its main controls
  and Clariom workflow stages.

- Added explicit, bounded local-document grounding for the Agent Assistant.
  Exact supported text paths in GUI/CLI prompts (or the GUI `Attach text
  document...` picker) now produce validated `gentle.agent_local_documents.v1`
  request context with UTF-8 checks, byte/truncation limits, SHA-256 provenance,
  typed read warnings, and one prioritized local Markdown guide-link level.
  Pi remains tool-free: it can use supplied roadmap/runbook text to propose
  reviewed GUI intents or coach manual observations without browsing the
  project tree. The UI warns that copied contents are sent to the selected
  provider.

- Added live Pi command-shape probing to Agent Assistant setup. `agents preflight
  pi_local_stdio --live` and GUI `Test Setup` now invoke the selected Pi binary
  with GENtle's exact ephemeral no-tools/no-session flags plus `--help`, catching
  unsupported local Pi CLI flags without sending a prompt to a model.

- Added explicit, window-bound screenshot help for Agent Assistant. `Agent help`
  captures the GENtle viewport where it was clicked before opening the
  assistant, presents a local preview, and sends that image only after the
  user submits the prompt to an image-capable provider. Optional macOS native
  full-window capture uses ScreenCaptureKit, is restricted to GENtle-owned
  windows, and fails clearly when Screen Recording permission is unavailable.
  Codex/Pi bridges and native multimodal providers share the attachment
  contract; stored conversation turns retain path-free provenance only.

- Fixed invisible Agent Assistant results for GENtle-local read-only commands.
  `/help` now opens the built-in Help window at the Shell Commands tab, and
  `/list` renders a compact current-project overview instead of recording only
  `success - executed`. The latest local command result remains available in a
  dedicated panel with complete JSON copy support. `/list` object rows now expose
  contextual shared-shell actions and can focus the complete main-window project
  overview rather than duplicating its full lineage/analysis model; shared shell
  payloads and headless behavior are unchanged.

- Added Pi as a local, multi-provider Agent Assistant harness. The co-shipped
  bridge runs an ephemeral tool-free Pi request in an isolated directory,
  keeps conversation state in GENtle, discovers provider-qualified models via
  `pi --list-models`, forwards explicit model choices, and never reads Pi's
  credential store. The generic stdio response boundary now also accepts one
  complete top-level Markdown JSON fence while retaining strict schema,
  unknown-field, and surrounding-prose rejection.

- Clarified the DNA viewer's microarray state and made nearest-array navigation
  reusable. An empty layer now opens `Array setup...` directly at the built-in
  Clariom D Human profile, populated layers distinguish in-view from
  full-sequence counts, and the context menu can focus the nearest projected
  interval. The additive shared feature-query contract and shell option
  `--nearest-to` expose the same deterministic distance ordering to CLI and
  embedding clients; transcript association remains an explicit probe-region
  interpretation step.

- Hardened the approval-bound transcript-assay fallback adapters after a real
  IRF9 replay. The shared shell worker now reserves enough stack for the nested
  strict/fallback reports, selection audit, and combined gel payload. Ordinary
  Cargo builds also bind the repository HEAD into one package-plus-commit
  source revision used by both fallback execution and selection-audit
  provenance; source archives without Git remain explicitly package-bound.

- Added an approval-bound informative fallback for infeasible strict
  transcript-primer panels. The engine preserves the typed strict coverage
  failure, derives a separate best-effort operation only for that failure
  class, and binds the parent operation, policy, search context, exact diff,
  engine revision, and outputs in a persisted execution audit. The new
  budgeted selector counts both presence/absence and threshold-resolvable
  product-size distinctions, reports a bounded-greedy rather than optimality
  claim, and exposes marginal/redundancy/unresolved-target evidence. Every
  fallback stays visibly partial and includes a combined virtual gel or typed
  no-products reason. Planner/workflow digests, shared shell/MCP/direct JSON,
  PCR Designer controls, publication projection, and synthetic IRF9 acceptance
  evidence use the same engine contract; legacy requests remain fail-closed.

- Completed replayable transcript-assay selection provenance across
  interpretation, planning, saved reports, and publication. Probe-region
  interpretations can bind an effect threshold to its policy source/digest
  and normalized request digest; JUC evidence receives typed preferred,
  required, below-threshold, or incomplete dispositions. Selection audits now
  carry computed/legacy status, method, generator revision, stable target
  identity, and separate observation/projection/matched-target counts. Legacy
  artifacts never borrow later thresholds or present absent audits as
  computed zeroes. Gene-set publication can digest-bind a primer row to one
  transcript-panel assay and render only its sanitized engine decision.

- Clarified transcript-assay selection reports for differential Clariom JUC
  validation. Pair summaries now distinguish geometry-only junction evidence
  from rows that pass an explicit contrast/effect threshold, retain the
  qualifying contrast and threshold, and expose incremental, leave-one-out,
  and redundant binary transcript-detection value. Required response-
  associated junction assays with no exclusive discrimination are now stated
  as separately retained validation obligations rather than appearing to add
  isoform discrimination; descriptive effects remain explicitly distinct
  from significance or isoform-abundance claims.

- Made exhaustive cDNA primer-specificity handoff import scale with complete
  BLAST HSP count. New handoffs retain validated `qlen`/`qseq`/`sseq` fields
  and convert complete-query HSPs directly into persisted full-primer
  evidence; legacy and partial HSPs keep the established subject-window
  semiglobal fallback. Existing subject-grouped bounded product pairing and
  all native completeness, intended-target, allowlist, and provenance gates
  remain authoritative. Independent linear-fallback reports are not promoted
  into native GENtle passes.

- Extended terminal-exon sequence-specific RT-primer pools with optional,
  exhaustive local genomic-DNA BLAST evidence. Reports now retain exact
  full-length hits, raw HSP counts, genomic-uniqueness readiness, and prepared
  database/tool/content-fingerprint provenance; the PCR ClawBio skill exposes
  the same reviewed request as an explicit delegated intent.

- Improved terminal-exon sequence-specific RT-primer pools from greedy caller-
  order selection to deterministic bounded pool-wide selection. Reports retain
  the exact policy and evaluated-state count, and the existing all-against-all
  interaction matrix now describes the jointly selected complete oligos and
  their variable segments.

- Made biological workflow extension an explicit GENtle development path.
  A new guide classifies related requests as parameterization, engine-service
  composition, or a missing primitive; documents reusable private
  transcript/window/coordinate/oligo seams; and provides parity, provenance,
  non-claim, and edge-test checklists. Agent Assistant now offers an `Adapt a
  biological workflow` prompt and returns an implementation brief instead of
  inventing commands for unsupported biology. The terminal-exon RT-primer
  handler was decomposed onto named private transcript-resolution,
  canonical-window, and deterministic-ranking helpers without changing its
  public request/report.

- Added a first-class terminal-exon sequence-specific RT-primer-pool workflow.
  The shared engine now composes Splicing Expert transcript resolution,
  strand-aware mature-transcript/exon mapping, fixed-adapter and multiplex
  complementarity ranking, persisted provenance, undo, and JSON export. PCR
  Designer, shared shell/direct CLI, MCP introspection, JavaScript, Lua, and
  Python operation adapters consume the same
  `gentle.terminal_exon_rt_primer_pool.v1` report; Tm remains descriptive and
  global specificity is explicitly not inferred.

- Added non-mutating construct-reasoning inspection across project-sequence
  selections and homogeneous gene-set resolutions. The shared
  `collections run construct-reasoning-inspection` route returns per-member
  actions, fingerprints, successes, and failures without persisting temporary
  graph snapshots or publishing dangling graph report IDs.

- Added a content-bound `gentle.transcript_assay_cdna_similarity_map.v1`
  planning seam for transcript-assay design. Whole-cDNA similarity intervals
  can now rank bounded Primer3 records toward lower-risk regions while exact
  operation digests, template coordinates, BLAST/database provenance, emitted
  Primer3 constraints, and final complete-cDNA/genomic specificity gates stay
  explicit and unchanged.
- Added collapsed structured evidence panes beside construct-reasoning
  inspection buttons. The GUI now presents action geometry, readable dotplot
  mode, rationale, discrete evidence/context rows, repeat-family provenance,
  and task-severity fields without flattening optional values into prose;
  legacy provenance fallback and stale-action refusal remain unchanged.

- Added deterministic related-sequence group-target primer design and explicit
  primer-pair Pareto alternatives. `DesignPrimerGroupTarget` aligns loaded
  members, derives exact conserved binding intervals, bounds work before
  Primer3, and reports a complete pair-by-member product matrix under strict or
  explicit best-effort coverage. Existing primer and transcript-panel reports
  now expose bounded non-dominated tradeoffs without changing their selection
  or specificity gates.

- Extended Primer-BLAST-style primer planning without surrendering GENtle's
  transcript-aware contracts. GENtle can now build content-bound whole-cDNA
  similarity maps, combine variant/repeat/similarity intervals as explicit
  hard or soft pre-Primer3 evidence, emit reviewed chemistry settings, cap
  junction-side matches, realign complete primers after BLAST, retain narrowly
  reviewed off-target products, render stored alignments as HTML, and propose
  content-bound replacements after panel specificity failure. Advisory design
  evidence never substitutes for the final complete-cDNA/genomic gates.

- Grounded Agent Assistant and `agents ask` requests in engine-owned
  introspection whenever project context is enabled. The additive
  `gentle.agent_introspection_context.v1` extension carries a bounded current
  fact projection, complete fact-type counts, explicit truncation metadata,
  and read-only retrieval routes without granting providers filesystem access
  or changing execution authority. The agent-interface tutorial now includes a
  Mistral-compatible facts-before-action exercise that tests open-world absence
  reasoning on a deterministic local sequence.

- Expanded the inner Agent Assistant tutorial with two introspection-complete,
  offline exercises and documented the precise determinism boundary between
  variable model proposals and GENtle's fixed parser, readiness, execution,
  and effect-verification contracts. The testing guide now specifies an
  opt-in, self-skipping native-Mistral conformance routine.

- Grouped all project lifecycle commands at the top of the File menu, with
  `Save Project...` immediately beside `Close Project` before sequence and
  resource commands.

- Made the JASPAR Expert catalog sortable by every displayed column, show
  cached species names directly, and fetch missing metadata for only the
  on-screen rows through its existing background operation. Always-visible
  horizontal and vertical scroll bars keep the full controls, motif details,
  sequence logo, matrices, and score distributions reachable at smaller
  window sizes.

- Replaced the sparse standard macOS About panel with one localized,
  GENtle-owned About experience shared by the native application menu and the
  in-app Help menu. The compact Finder-inspired card now presents version,
  build, authorship, preview status, and licence; `More Info …` expands to the
  mascot, reproducibility context, project/documentation/credit links, and a
  copyable build identity. The German native menu item is now `Über GENtle`.

- Added an orthogonal transcript-assay coverage-universe contract. Existing
  all-annotation plans remain byte-compatible, while explicit transcript sets
  and content-bound UniProt projection audits can define mandatory targets for
  any existing panel objective. UniProt universes now bind the complete named
  protein-isoform inventory rather than multiplying mapped transcript rows;
  reports group every mapping beneath its protein target, retain annotation/CDS
  discordance, and record coverage separately from distinction. Unmapped named
  isoforms stop before Primer3 without weakening `require_all` or `best_effort`.

- Replaced the PCR skill's hidden 30-minute isoform-workflow ceiling with an
  approval-bound `execution_timeout_secs` slot. Single-study design defaults to
  a two-hour allowance and ordered multi-study execution to eight hours, while
  callers may review and override either ceiling before approval; documentation
  now distinguishes this wrapper policy from Primer3 runtime and records the
  workload dimensions that affect transcript-panel cost.

- Added manifest-driven multi-gene publication bundles. A shared resolved
  report now drives a responsive PARK7-style HTML overview and a printable
  companion containing the complete primer-pair list and all selected locus,
  primer/exon-map, and virtual-gel figures. The new
  `gentle_publication_report` binary makes this reusable for arbitrary gene
  sets and emits an auditable generation receipt. Bundle filenames are confined
  to the output root, colliding asset basenames are rejected, and optional PDF
  tool failures identify their executable override without leaving a false PDF
  link in the resolved report.

This file is the auditable record of completed work that used to accumulate in
[`roadmap.md`](roadmap.md). Keep entries brief and outcome-focused. Durable
implementation rules belong in [`decisions.md`](decisions.md), not here.

Maintenance rule:

- Do not add completed-work bullets to [`roadmap.md`](roadmap.md).
- At the end of each session, move completed roadmap items here.
- Prefer a date and one short outcome sentence. Include command names,
  document names, schemas, or feature names only when they help a reader
understand what changed.

## 2026-08-09

- Hardened ClawBio CLI supervision. On POSIX, `SIGUSR1` now reaches only the
  exact active GENtle child, while `SIGINT`/`SIGTERM` stop the child-owned
  execution group with bounded escalation. Timeout and interruption remain
  failed wrapper outcomes even if a child handles the signal and exits zero;
  receipts retain the actual child status, signal events, complete output, and
  hashes as orchestration provenance rather than scientific claims.
- Hardened bounded Primer3 integration around platform and signal behavior.
  Engine-owned executable discovery now honors Windows `PATHEXT`, and a
  progress-capable binary is not sent `SIGUSR1` until it has emitted its first
  valid progress row. Repository-owned fake-binary protocol tests always run;
  only separately marked live-binary integration tests remain opt-in.
- Per-gene continuation now refuses approved operations with declared external
  output paths before executing anything, because filesystem writes cannot be
  revoked by its in-memory rollback. Rolling back a failed gene also restores
  `last_checkpoint_manifest` to the last valid whole-gene boundary. Continue
  mode now writes checkpoints only at complete-gene boundaries, so a
  rolled-back partial gene emits no new discoverable checkpoint; abort mode
  retains its existing per-operation recovery checkpoints.

## 2026-08-06

- A primer-pair QC status of `warning` is no longer reported as a failed
  `critical_qc` gate. A failed gate blocks regardless of whether the policy
  requires it, so treating a caution as a failure made it unwaivable and
  indistinguishable from real QC failure. `warning` is now `incomplete`: it
  still blocks under the default policy, and a recorded `fail` still blocks
  unconditionally.
- Regenerated the PATZ1 transcript-assay tutorial artifacts, which had not been
  refreshed when bounded Primer3 search landed and therefore no longer matched
  the generator.
- GENtle now chooses between multiple installed Primer3 builds instead of
  taking the first `PATH` match: `--progress` support wins first, then the
  highest version, then the newest file. An explicitly configured path is still
  used unchanged, and `primers preflight` reports every candidate and why one
  was selected.
- Primer3 protocol, progress, runtime-reduction, preflight, and candidate
  ranking tests use repository-owned deterministic fake executables and run
  without a system Primer3 installation. The separate tests that intentionally
  exercise a genuine installed binary remain explicit opt-in integration
  checks.
- Added opt-in per-gene continuation to approved multi-gene study batches.
  `primers execute-gene-isoform-study-workflow-batch --on-gene-failure continue`
  rolls a failing gene back to its own boundary and carries on with the other
  precomputed genes, moving atomicity from the batch down to the gene rather
  than removing it. Approval, verification, and coverage semantics are
  unchanged, the reuse checkpoint freezes at the last contiguous prefix, and
  the report names every skipped gene.
- Isoform-assay dossiers can now be published while a study is incomplete.
  Genes carry a `resolved`/`pending`/`unresolved` status with a reason, derived
  from the gene's own contents when the request does not declare one. The index
  lists what is outstanding and every incomplete page opens with a notice, so
  biologists can start on the finished genes and the dossier is regenerated
  once the remaining results arrive.

## 2026-08-05

- Added sequence-aware bounded Primer3 search plans for transcript-assay
  operations. Endpoint and junction targets now expose annotation-anchored
  allowed/rejected intervals, deterministic work budgets, exact Primer3 fields,
  and fail-before-launch statuses; suspicious progress can stop one bounded
  record without weakening strict coverage. ClawBio process supervision now
  forwards status/termination signals to the active process group and records
  exact child output hashes.
- Made approved multi-gene isoform-assay execution truly atomic in memory and
  on disk, added gene/workflow/operation ordinals to runtime/SIGUSR1 status,
  and added opt-in content-bound operation checkpoints with a separately
  approved exact-prefix reuse proposal. Compatible work can now survive a
  later batch failure or an appended gene without automatic reuse or weakened
  approval/provenance checks.
- Added deterministic pre-Primer3 feasibility for endpoint transcript end
  matrices. Exact approved operations now expose stable reaction/class ids and
  structural blockers through `gentle.transcript_assay_panel_feasibility.v1`;
  strict single- or multi-study execution rejects impossible geometry before
  any operation runs, while explicit best-effort reports retain skipped
  reactions. Endpoint searches now request four candidate pairs per reaction
  by default instead of the previous tenfold candidate surplus.

## 2026-08-04

- Integrated Primer3 bounded-progress reporting across engine, GUI, and CLI.
  GENtle now detects the `--progress` capability from cached help probes,
  streams candidate-work counters when available, safely requests refreshed
  Unix status with `SIGUSR1`, preserves cancellation without an accidental
  `auto` fallback, and runs older Primer3 binaries directly in legacy mode.

## 2026-08-03

- Made isoform-study normalization directly reusable by emitting the normalized
  request as stdout, and added content-bound multi-study workflow composition
  and execution. The `gentle-pcr-primer-design` 0.6.0 descriptor now offers one
  second-stage approval that prevalidates the complete ordered set before any
  shared project state is changed.
- Closed the two-stage isoform-study approval chain: plans now bind the exact
  emitted workflow bytes, `primers execute-gene-isoform-study-workflow`
  verifies both workflow and ordered-operation digests before execution, and
  the PCR ClawBio descriptor exposes distinct read-only normalization, first
  approval, and second approval routes.
- Added non-destructive `genomes adopt-blast-resource` metadata repair for an
  existing transcriptome-cDNA BLAST database. Adoption validates the expected
  index fingerprint, records or verifies the prepared FASTA identity, can
  compare all accession/length rows, regenerates only subject annotations,
  preserves legacy manifests, and never invokes `makeblastdb`; ordinary
  preparation now protects content-bound indices from implicit replacement.
- Expanded gene isoform-assay dossier publication with GENtle-owned quality-
  assurance and provenance projections in every standard profile. Gene pages
  now expose exact readiness gates, evidence ids, blockers/warnings, and a
  role-described plan-to-handoff-to-order chain with schema/report identities,
  policy/panel bindings, source paths, and SHA-256 digests.
- Dossier PDF rendering now discovers Chromium, Google Chrome, and Microsoft
  Edge through `PATH` and conventional Linux, macOS, and Windows locations,
  while preserving `GENTLE_BROWSER_BIN` as the authoritative override.
- Content-bound legacy gene-set publication bundles with a deterministic
  `bundle-manifest.json`, while preserving the v1 generation schema and
  `copied_files[]`. Added regression coverage for browser-PDF failure,
  presentation profile/block filtering, iterative study overrides, and v1
  projection-option rejection.
- Added deterministic gene isoform-assay study planning, two digest-bound
  approval subjects (normalized evidence/policy inputs and exact ordered design
  operations), readiness-bound oligo-order creation, and canonical multi-gene
  dossier publication. GENtle now owns the meta-page, one HTML page per gene,
  declared presentation blocks/profiles, print HTML/PDF projection, and
  provenance-rich order sheets; OpenClaw may select and host those projections
  but cannot rewrite their scientific content.
- Added a fail-closed two-phase approval contract for confirmation-gated
  ClawBio delegation. Scientific PCR routes now emit a content-addressed
  `gentle.clawbio_execution_proposal.v1`, execute only an exact caller-approved
  proposal, and reject route/runtime/state/input/backend drift; list, show, and
  preflight diagnostics remain automatic, while direct structured GENtle use
  is unchanged. Local Cargo launchers are pinned to their built executable and
  OCI execution requires an immutable image digest before approval.

## 2026-08-02

- Added a bounded external-primer handoff mode to the co-shipped ClawBio skill.
  Explicit qPCR/endpoint-PCR records now retain GENtle's native provenance and
  return an input-to-result ID/hash join with verified report, state, runtime,
  and artifact bindings; cloning/sequencing oligos remain typed
  `not_submitted`, with no discussion-state or interpretation logic added to
  the engine.
- Declared the existing serial-arrangement gel renderer as a
  context-agnostic collection `arrange` while retaining container `combine`
  semantics and explicit physical-pool rejections for project selections and
  logical gene sets. Arrangement gel preview/export now shares the engine's
  serial-mode readiness check, preserves tested lane order, and stays disabled
  for plate layouts without affecting their rack/plate actions.
- Added explicit physical pooling for complete resolved gene sets.
  `CreateGeneSetPool` and `gene-sets create-pool` preview a deterministic,
  fingerprint-locked plan from one exclusive singleton source container per
  member; apply derives lineage-linked aliquot sequences into one physical
  pool while retaining every source tube. The Gene Set Inspector uses the same
  typed command and exposes per-member source/output provenance.
- Hardened physical-container pool export in the Lineage GUI: export work now
  runs in a detached engine snapshot rather than serializing sequence JSON
  under the egui-thread write lock, and completion requires a typed,
  schema-checked `gentle.collection_pool_export.v1` report whose container and
  artifact path match the request. Missing container members are also covered
  by an atomic no-output regression test.
- Prevented in-silico `Selection` containers from being exported as physical
  `gentle.pool.v1` artifacts; engine and Lineage GUI readiness now accept only
  exhaustive physical singleton or pool containers.
- Fixed Gene Set Inspector collection readiness so promoter forms follow actual
  gene-set selection changes, unsupported GUI context modes are identified as
  adapter gaps rather than biological policy rejections, and the selected
  operation reuses its already computed readiness.

## 2026-08-01

- Added restriction digestion as the first mutating collection `map`
  operation. Shared shell/CLI/MCP and the Gene Set Inspector now preview exact
  source- and namespace-locked fragment plans before apply; successful apply
  preserves circular/linear direct-digest semantics, creates individually
  openable sequences with per-source lineage, and never implies a pooled
  physical container.
- Made direct and collection digest convergence independent of machine load by
  replacing the per-enzyme wall-clock deadline with deterministic fragment,
  round, repeated-state, and progress guards.
- Standardized A5-A7 collection output wrappers as additive, version-tolerant
  report contracts while keeping their member-binding request records strict.
- Added the direct shared-shell `digest` parity route, made unknown restriction
  enzymes fail closed before mutation, and removed digest progress text from
  stdout so MCP stdio framing remains valid.
- Added a local-only E-MTAB-14704 Clariom D probe-set activity renderer and
  runbook. It emits provenance-bound descriptive raw-PM tables and figures with
  explicit E1/E2/E3 pairing, bounded streamed inputs, deterministic SVG/PDF
  metadata, and clear non-significance/non-specificity/non-isoform caveats.
- Added non-mutating TFBS hit scanning as a collection `map` operation.
  Project sequences and explicitly sequence-bound gene-set members now share
  direct-scan motif/threshold semantics across engine, shell/CLI/MCP, and the
  Gene Set Inspector; the portable wrapper distinguishes retained aggregate
  hits from complete counts when members fail or a cap stops motif scanning.
- Added physical-container pool export as an atomic collection `combine`.
  `ExportPoolCollection` and `collections run export-pool` reuse the existing
  `gentle.pool.v1` exporter, return `gentle.collection_pool_export.v1`
  provenance and membership-lock metadata, and reject non-exclusive containers
  before writing because the pool artifact cannot preserve incomplete contents.
  The Lineage container row calls the same shell/engine route, and the lift
  registry now also declares the already-shipped container pooled-gel action.
- Added restriction-site scanning as the second collection `map` operation.
  Project sequences and explicitly sequence-bound gene-set members now use the
  same topology-aware scanner through engine, shell/CLI/MCP, and the Gene Set
  Inspector; a portable wrapper carries child reports and aggregate site
  counts without dangling report ids.
- Replaced the Gene Set Inspector's one-off primer action with a
  registry-projected collection-operation launcher. Typed promoter-cohort and
  primer-specificity adapters now share detached execution and subject checks,
  while physical pool, pooled-gel, and serial-arrangement policies remain
  visible with their canonical typed rejection reasons.

## 2026-07-31

- Added all five gene-set source kinds to `Genome > Gene Set Inspector...`:
  the GUI now constructs the same `ResolveGeneSet` payloads as the shell,
  commits resolutions through detached engine execution, auto-selects current
  results, and exposes resolved/unresolved membership, provenance, warnings,
  and portable JSON before existing collection operations.
- Added depth-aware, auditable sequence-representation verdicts to
  `gentle.rna_allele_hash_screen.v3`: phased variant/transcript/block summaries
  and the gene roll-up now distinguish preferred, balanced, low-depth, and
  unphased evidence while retaining RNA-report expression depth as labeled
  context rather than a causation or significance claim.
- Added an in-figure transcript-feature legend to the shared gene-locus SVG
  renderer, explicitly identifying exon, intron, CDS, annotated start-codon,
  and annotated stop-codon glyphs.
- Split Clariom evidence in the shared gene-locus report into separately scaled
  abundance/splice-geometry and differential-activity lanes. Tables may now
  supply both `log2_mean_*` and `log2_*_minus_*` columns; the figure retains
  explicit cautions that array signal prioritizes assay regions but does not
  prove PCR-primer binding, significance, or isoform identity.
- Added project-backed and Salmon-aware read sourcing to
  `rna-reads allele-hash-screen`: target-gene accepted reads can flow directly
  from a persisted RNA-read report, Salmon outputs select IDs from explicit
  sequence files, and `gentle.rna_allele_hash_screen.v2` records per-read and
  aggregate source provenance while retaining v1 deserialization.
- Added offline, assembly-aware primer/probe variation screening through
  `ScreenPrimerVariants` and `primers screen-variants`: one local VCF pass now
  emits source-fingerprinted, strand-aware, handoff-ready
  `gentle.primer_variant_evidence.v1` reports without treating unknown allele
  frequency or incompatible reference evidence as clear. An optional
  frequency-gated follow-up now proposes newly identified mixed-IUPAC primer
  pairs for frequent simple SNPs, preserves selected VCF annotations for
  inspection, and reuses IUPAC-aware cDNA matching without treating a synthesis
  mixture as a genotype or splice-effect correction.
- Linked reasoning-guided dotplots back to their recommending
  construct-reasoning graphs in interactive and exported lineage views;
  lineage details now distinguish verified, failed, unknown, and absent/manual
  citations and expose the stored rationale and driving evidence ids.
- Kept tutorial evidence digests byte-exact while tolerating Windows CRLF
  checkouts: the tutorial runner stages an LF-normalized UTF-8 input only when
  that normalized content exactly matches the pinned SHA-256 digest. Windows
  builds also no longer import the Unix-only SIGUSR1 `AtomicBool`.
- Persisted construct-reasoning inspection provenance on stored dotplots:
  payloads and list summaries now retain operation/run identity plus a verified
  graph/action/fact/evidence/request citation, while manual absence remains
  distinct from failed or unknown verification.
- Preserved an existing gene-set resolution's operation/run identity when
  deriving a promoter cohort, preventing one logical source set from appearing
  as duplicate lineage nodes. Anonymous inline resolutions still receive a
  stable identity when first persisted.
- Fixed generic `r_oligo` platform annotation discovery: the helper now
  resolves the selected pdInfo package's bundled SQLite database instead of
  hard-coding Clariom D Human, allows only an unambiguous package-local
  fallback, and refuses probeset runs that would otherwise emit coordinate
  columns without annotations.
- Completed Promoter design parity for ortholog ambiguity review and export:
  the GUI now exposes `reject|first|preserve`, renders preserved mapping
  candidates, and exports cohort/comparison JSON through the shared engine
  operations.
- Added an additive, fail-closed normalized CUT&RUN contract to
  `gentle.ortholog_promoter_comparison.v1`. Quantitative cross-species rows
  require explicit method, unit, shared reference, provenance, one
  source-bound value per resolved promoter, and matching selected evidence;
  otherwise GENtle retains qualitative states and reports `not_comparable`
  without comparing raw intensity.
- Added the descriptor-only `gentle-pcr-primer-design` OpenClaw/ClawBio skill.
  Explicit PCR, RT-PCR, SYBR, TaqMan, imported-primer, and specificity intents
  now delegate to the existing `gentle-cloning` runtime while preserving
  GENtle-owned evidence, provenance, and review states. Delegation now fails
  closed on a stale or partial two-skill deployment and records only the
  selected route, without claiming reproducible natural-language routing.
- Added the topic-neutral `gentle.clawbio_execution_manifest.v1` provider
  receipt. It content-binds requests and immutable inputs before and after a
  run, mutable state snapshots, wrapper/runtime identity, command outputs,
  native result identifiers/statuses, and artifacts while keeping execution
  outcome separate from biological verdicts. PCR routes also use exact
  pointer/hash/projection-backed `gentle.clawbio_claim_ledger.v1` attribution;
  caller-supplied source prefixes cannot claim GENtle authority.
- Added an optional, post-run discussion-moderation handoff adapter. It verifies
  exact caller input and provider-result hashes, emits a typed computed-evidence
  object plus a canonical analysis-run intake, and leaves permission checks,
  recording, replay, freshness, and interpretation to the caller-owned ledger.
- Extended the experimental assay handoff with a GENtle-attributed virtual gel
  containing one comparable lane per primer pair and explicit predicted-empty
  lanes.
  Transcript-panel requests now preserve oligo-dT priming, cap-dependent
  5-prime capture, and supplied completeness evidence as separate `[input]`
  claims, without promoting those preparation assumptions to GENtle findings.

## 2026-07-30

- Added `rna-reads verify-dexseq` and
  `gentle.rna_read_dexseq_verification.v1`: GENtle now exports a matched
  flattened GFF/count pair, performs bounded non-downloading R/DEXSeq
  preflight, and can prove the pair loads through the real
  `DEXSeqDataSetFromHTSeq()` contract.
- Hardened preserved ortholog ambiguity reports: species-only mappings now
  retain organism context without fabricating a genome id, candidate labels
  expose provider source when available, and the closed-policy v1
  compatibility boundary is explicit.
- Added `ambiguity_policy=preserve` for offline ortholog promoter resolution.
  It leaves ambiguous targets unresolved while retaining ordered, structured
  mapping candidates with portable context and provider evidence; existing
  `reject` and `first` behavior is unchanged.
- Bound the existing offline ortholog resource and promoter-cohort reports to
  portable biological-context registries. Orthology type/confidence now use
  open typed vocabularies that preserve provider-specific legacy strings;
  context organism/genome conflicts fail before catalog access, while
  symbol-only mappings and the existing `reject`/`first` ambiguity behavior
  remain compatible.
- Unified protein-gel, peptide-gel, 2D-gel, and isoform-evidence molecular
  weights on the amino-acid residue-mass model. All routes now add one terminal
  water per chain and reject ambiguous residues instead of silently producing
  a zero-mass estimate; gel errors consistently identify empty sequences or
  list the ambiguous/unsupported residues.
- Made probe-region R readiness use the same explicit, repeatable
  `--r-library-path` contract as the generated oligo/affy helpers. Preflight now
  batches and bounds direct package/version checks, records effective
  `.libPaths()`, and names those paths in diagnostics when sandbox, user, and
  system R installations disagree.
- Added report-owned biological-context registries for resolved gene sets and
  portable collection-operation reports. Promoter derivation and gene-set
  primer-specificity mapping now require a homogeneous context matching the
  requested genome and reject missing or mixed contexts before coordinate or
  BLAST work, while legacy report-level context fields remain readable.
- Added `Genome > Gene Set Inspector...` as the first prominent collection GUI
  consumer. It requires explicit persisted gene-to-primer-report bindings,
  executes the shared `collections run primer-specificity` route in a detached
  background snapshot, and keeps member execution outcomes distinct from child
  reports' biological specificity verdicts.
- Added primer-selection provenance to `gentle.primer_design_report.v1`:
  exact additive score terms, bounded deterministic evaluated near misses with
  explicit capture completeness, and report-fingerprinted construct-reasoning
  decisions whose rejected intervals reuse the existing linear-map overlay.
- Extended the same descriptive provenance to
  `gentle.qpcr_design_report.v1`: exact primer/probe score terms, bounded
  evaluated assay near misses, report-bound reasoning graphs, and cached
  score/capture inspection in the existing PCR Designer. Region-level repeat,
  variant, and paralogue exclusions remain explicitly unconsulted and are
  recorded as `not_run` rather than implied clear.
- Added engine-owned collection `map` execution for primer specificity through
  `AssessPrimerPairSpecificityCollection` and
  `collections run primer-specificity`. Persisted gene sets use explicit
  member-to-primer-report bindings, project sequences may resolve one unique
  report, and the aggregate `gentle.collection_operation.v1` keeps execution
  failures separate from each child report's biological verdict.
- Upgraded the gene isoform evidence ledger to
  `gentle.gene_isoform_evidence.v2`, retaining every contrast/source
  measurement without cross-unit magnitude selection, adding typed PSR/JUC
  provenance, ambiguity-safe protein identity/mass, and rule-based assay
  recommendation tiers. Added pure-read
  `gentle.gene_transcript_assay_routine.v1` composition for existing evidence,
  panel, specificity, and order-table artifacts, plus R/oligo package-version
  and input-fingerprint inspection without package installation.
- Added the first engine-owned collection-lifting slice:
  `gentle.collection_lift_policy_registry.v1` capability policies,
  subject-aware canonical membership fingerprints, and portable
  `gentle.collection_operation.v1` reports. Gene-set promoter cohorts now link
  source genes to derived windows through typed per-member rows and persisted
  report ids, while logical gene sets are explicitly rejected as implicit
  physical pools or gel lanes.

## 2026-07-29

- Preserved gene-level identity for prepared transcriptome BLAST resources in
  checksum-bound `gentle.blast_subject_annotation_index.v1` sidecars. Primer
  specificity hits and products now retain optional Ensembl/GenBank subject
  annotation in compact and full reports without allowing gene identity to
  affect transcript-level intended-product matching; readiness ceilings also
  record their human-readable derivation.
- Completed the primer-specificity follow-up with narrow Ensembl transcript
  version matching, persisted panel genome anchors, distinct external
  `pass|specificity_fail|not_assessed|incomplete` outcomes, panel-inherited
  readiness ceilings plus long-product warnings, indexed/compact v4 reports,
  complete shell help, and catalog-driven preparation/inspection of
  `transcriptome_cdna` BLAST resources.
- Hardened persisted primer-specificity artifacts as
  `gentle.primer_specificity_report.v3`: each HSP now exposes unaligned query
  bases and effective mismatches, expected products are explicit per genomic or
  transcriptome target space, intended isoform coverage and
  junction/genomic-carryover have independent four-state results, and cited
  design pairs are content-fingerprinted against the oligos actually assessed.
- Completed engine-owned feature-record curation with strict Split/Merge
  preview/apply variants in `gentle.feature_record_curation.v2`, shared
  `features split` / `features merge` routes, and matching Feature Editor tabs.
  Split is limited to an internal boundary in one exact simple feature; Merge
  requires exactly touching simple records with identical kind, strand, and
  ordered qualifiers. Both use per-feature plus annotation-state locks and
  normal undo/redo, while ambiguous topology or metadata reconciliation is
  rejected.
- Extended primer-specificity v2 with transcript-set intended products,
  GENtle-derived target geometry for imported pairs, effective mismatches for
  partial HSPs, and independent genomic-carryover and transcriptome-specificity
  readiness gates that retain failed or incomplete evidence.

## 2026-07-28

- Added engine-owned `gentle.feature_record_curation.v1` Create/Delete
  preview/apply operations, portable annotation-state locks, ordered
  duplicate/valueless qualifier preservation, full undo/redo, shared
  `features create` / `features delete` routes, and Create/Delete tabs in the
  DNA Feature Editor. Overlap and shared INSDC identifiers remain
  informational review evidence; automatic propagation remains deferred.
- Extended the engine-owned Feature Location Editor and shared
  `features edit-location` route to edit one exact child in flat
  `Join`/`Order` annotations, including outer-complement reverse-strand
  compounds. Segment edits preserve the complete location topology and
  qualifiers, report stored versus biological segment numbering, expose typed
  overlap/direction/CDS-length warnings and cross-role related boundaries, and
  keep nested, fuzzy, topology-changing, and circular cross-origin locations
  read-only.
- Corrected primer-specificity interpretation for minus-strand targets and
  per-HSP query coverage, and made exhaustive BLAST coverage enforceable by
  setting a subject cap above the validated database sequence count; direct and
  handoff reports now expose `search_completeness`, and unproven searches yield
  `incomplete` rather than a specificity pass.
- Promoted the existing primer-specificity report family to persisted
  `gentle.primer_specificity_report.v2` computational artifacts with stable
  ids, operation/run and database provenance, explicit independent assessment
  states, design-report citations, CLI inspection/export, and GUI lineage
  reopening; raw primer pairs remain explicit about absent selection
  provenance.

## 2026-07-27

- Added engine-owned exact feature-location preview/apply operations,
  `features edit-location`, optimistic-concurrency fingerprints, undo/redo,
  adapter introspection, and a GUI Feature Location Editor reached from the
  command palette and feature context menus; complex/fuzzy locations remain
  explicitly read-only and related annotations are review-only.

## 2026-07-23

- Added provenance-aware JSON/TSV external primer-pair import with stable
  sequence-derived identities, duplicate-source retention, shared Tm/GC/oligo-QC
  metrics, cDNA product and genomic-carryover evaluation, optional prepared-genome
  specificity and product gels, and an explicit rule that provider claims never
  count as transcript-coverage or specificity evidence.

## 2026-07-22

- Added a policy-aware PrimerBank adapter with live or saved-HTML search,
  typed `gentle.primerbank_search.v1` records, exact pair lookup, JSON export,
  and an explicit continuation into GENtle's transcript-aware cDNA PCR test
  without inferring genomic specificity or experimental validation; typed
  requested-versus-observed species checks are available to every adapter and
  cDNA continuation now refuses mismatched or unresolved catalog records and
  independently rejects a conflicting project-sequence organism annotation.
- Added deterministic per-panel experimental assay handoffs with canonical
  oligo/pair identities, automatic pair-linked cDNA tests, exact product-
  sequence classes, versioned readiness gates, optional provenance-bound
  variant evidence, procurement formulation projection, and JSON/TSV exports
  across the shared engine, PCR Designer, shell/CLI, and generic adapter
  surfaces.
- Added experimental-practicality provenance to multi-transcript primer panels:
  annotation-only routine common-region screening, separate PSR/JUC support,
  preferred-versus-allowed product ranges, explicit long-range fallbacks,
  bounded alternatives, and conservative endpoint-gel interpretation now flow
  through the shared engine, shell/CLI, GUI, and JSON adapters.
- Rejected opposing PCR primer pairs whose binding footprints overlap, aligned
  transcript-panel selection with its product matrix, and regenerated the PATZ1
  SYBR tutorial so every selected pair detects its own design transcript;
  legacy summary enrichment now preserves unknown origin and restores only
  explicitly recorded requested-junction overlaps.
- Completed the offline CUT&RUN V1-V3 release path with a built-in synthetic
  TP73 catalog dataset, prepared BED and paired-read evidence, zero-flank
  mapping against an imported genome anchor, custom catalog/cache replay in V3
  and its GUI inspector, and deterministic JSON/TSV workflow artifacts.
- Completed the `gentle.primer_pair_summary.v2` communication contract with
  canonical design-amplicon coordinates/length, explicit separation from
  cross-transcript predicted products, blank-specificity normalization, and
  exact regression checks across primer, QC, backend, junction, and export
  fields.
- Extended `gentle.primer_pair_summary.v2` with immutable sequence-derived
  primer identities, transcript/exon display labels, aliases, typed origin and
  selection provenance, three distinct junction semantics, and structured
  Clariom region evidence that never implies exact probe-sequence reuse.
- Updated the Rust dependency graph to the latest Rust 1.98-beta-compatible
  releases, including Deno 0.408, V8 149, Temporal 0.2.4, ICU 2.2, Serde
  1.0.229, and libc 0.2.189; direct requirements now use normal semver ranges
  instead of exact or wildcard pins, while the embedded JavaScript shell keeps
  its synchronous interface through an owned Tokio runtime and a V8 execution
  smoke test.
- Added `blastdbcmd`-backed BLAST database component inspection and
  content-bound primer-specificity handoffs; specificity now searches all
  database subjects, normalizes prepared-FASTA identifiers, distinguishes
  genomic carryover from transcriptome cross-amplification, and models
  junction-spanning assays without inventing contiguous genomic targets.
- Added `gentle.primer_pair_summary.v1` to selected transcript-panel assays so
  CLI/MCP/API and JSON exports carry one joined, assay-neutral communication
  view of the exact primer sequences, lengths, melting temperatures, GC values,
  pair delta-Tm, transcript products, QC reasons, specificity state, and tool
  provenance without guessing a PCR annealing temperature.

## 2026-07-21

- Made serial/pool-gel SVG labels collision-aware: dense gels now keep short
  lane names horizontal, wrap isolated long names, angle difficult dense names,
  and move band text that cannot fit between lanes into the fragment table;
  callers can override both lane- and band-label placement explicitly.
- Added redundant transcript-isoform identity cues to serial/pool gels:
  recognized Ensembl or RefSeq transcript accessions now retain a deterministic
  color and relative marker position across lanes and merged bands, while a
  side legend and fragment rows provide an `O`/`I` binary text fallback.
- Added aggregate transcript-assay panel specificity handoff/finalization:
  mechanical wrappers now return per-command exit and output identities, while
  GENtle alone classifies complete all-assay evidence as `pass`,
  `specificity_fail`, or `incomplete` and atomically persists only `pass`.
- Added deterministic `primers specificity-plan` / `specificity-import`
  handoffs so external schedulers can own BLAST process completion while GENtle
  retains query, database, policy, and result-interpretation provenance; the
  shared `PreparePrimerPairSpecificityHandoff` /
  `ImportPrimerPairSpecificityHandoff` operations expose the same lifecycle to
  CLI workflows, MCP, JavaScript, and Lua, and the transcript-assay panel can
  also request inline report-only or required-pass local BLAST confirmation.
- Added a deterministic offline CLI tutorial for the synthetic PATZ1 endpoint
  RT-PCR and primer-only SYBR transcript panels, including full-operation
  `@FILE` execution, persisted report inspection/export, oligo-dT interpretation
  safeguards, and required Clariom-style junction review.
- Added a full-operation JSON form to
  `primers design-transcript-assay-panel`, so the complete
  `DesignTranscriptAssayPanel` request is reusable unchanged across direct CLI,
  shared shell, workflows, MCP, JavaScript, and Lua while retaining the concise
  flag form.

## 2026-07-20

- Added GUI parity for `gentle.transcript_assay_panel.v2` in PCR Designer:
  endpoint/SYBR/TaqMan setup from Splicing Expert, strict or best-effort
  coverage, explicit/Clariom junction inputs, background execution, persisted
  report load/export, and graphical product/band matrices with per-cell
  oligo-dT reach interpretation.
- Extended `gentle.transcript_assay_panel.v2` with backward-compatible endpoint
  RT-PCR, primer-only SYBR, and TaqMan modes; annotated first x terminal reaction
  and band matrices; required/preferred explicit or Clariom JUC targets;
  Primer3 junction tags; order/provenance/specificity rows; oligo-dT cautions;
  per-cell annotation-derived RT-reach assessments with optional experimental
  risk thresholds; and a deterministic synthetic PATZ1 endpoint-plus-SYBR
  workflow.
- Added persisted `gentle.transcript_assay_panel.v2` reports with exact mature-cDNA
  equivalence classes, transcript-by-assay product matrices, strict-by-default
  pan-transcript coverage, explicit best-effort partials, and shared shell
  list/show/export lifecycle commands; the legacy fixed-component panel now
  uses canonical primer candidate generation and labels byte-identical models.
- Kept portable ClawBio parity coverage active on Windows while excluding the
  two POSIX-only Bash launcher tests that cannot run from a normal CRLF
  checkout; macOS and Linux retain launcher coverage.

## 2026-07-19

- Made `gentle_examples_docs tutorial-check` treat CRLF and LF as equivalent
  for known text artifacts while retaining byte-exact drift checks for binary
  files, so normal Windows checkouts pass tutorial validation.
- Added a graphical `Locus figure` tab to Splicing Expert that composes the
  shared `gentle.gene_locus_evidence_display.v1` report, previews it in the
  GUI, reports local-resource readiness, supports relocation and JSON/SVG/PDF
  export, and continues selected junction/qPCR evidence into existing assay
  design and reviewed oligo-order paths.
- Added a deterministic offline PATZ1 locus-composer workflow, synthetic
  PSR/JUC and grouped-occupancy fixtures, generated tutorial/SVG, structural
  visual-regression checks, and focused Puffin scopes for composition costs.
- Standardized GUI evidence wording around observed evidence, candidate
  association, design constraint, not evaluated, and unresolved evidence
  without changing the stable wire spellings.

## 2026-07-18

- Upgraded the optional embedded Lua adapter to `mlua 0.12`/`mlua-sys 0.11`
  and the current vendored Lua and LuaJIT sources while retaining Lua 5.4,
  Serde conversion, and the shared engine/shell behavior.
- Distinguished generated probe-region evidence from prepared array datasets
  in live feature-tree grouping, and pinned backward-compatible inspection of
  coordinate-less v1 output while continuing to refuse its genome projection.
- Added the engine-owned `gentle.protein_expression_requirements.v1` contract
  and `planning protein-expression-handoff --requirements`, with strict schema
  validation, topic-specific missing-question resolution, report replay, and an
  explicit guard that withholds provider actions for in-house-only work.
- Made protein-expression provider handoffs readiness-consistent across text
  and JSON, and replaced tutorial-protein commands with product-specific,
  project-referenced GeneArt review drafts when a selected DNA/protein product
  is ready for provider preflight.

## 2026-07-14

- Extended `gentle.gene_locus_evidence_display.v1` with a generic,
  anchor-verified Clariom-style probe-effect overlay that preserves PSR
  intervals, JUC spans, contrast values, source provenance, and one
  zero-centered SVG scale; the committed 24-row PATZ1 fixture now substitutes
  for the local CEL-analysis tree in CI.

## 2026-07-13 - `v0.1.0-internal.10` release candidate

- Hardened construct reasoning with typed objective task intent, separate
  intrinsic/applicability/effective severity fields, typed multi-family repeat
  provenance, and SHA-256 input/rule fingerprints; GUI and shell readers now
  report stale snapshots and refuse outdated inspection actions until rebuild.
- Added a read-only `gentle.gene_isoform_evidence.v1` feature-expert target,
  deterministic SVG, PATZ1 minus-strand fixture, and Splicing Expert Evidence
  tab that keep transcript geometry, RNA/cDNA support, probe constraints,
  expression, and existing qPCR candidates as separately auditable layers.
- Extended that inspector with selected projected BED/BigWig occupancy lanes,
  shared-scale transcript-aligned SVG rendering, GUI/CLI selection, and a local
  TA/DN CUT&RUN figure runbook without treating locus occupancy as isoform
  regulation.
- Added the pure-read `gentle.gene_locus_evidence_display.v1` composition and
  deterministic SVG target, aligning strand-aware transcript/CDS metrics,
  annotated start/stop glyphs, explicitly grouped occupancy lanes, continuous
  JASPAR motif scores, and deduplicated junction-qPCR markers; added a PATZ1
  layout separating two cell lines and reproducible SVG/PNG/PDF commands.
- Prepared the `v0.1.0-internal.10` release boundary for changes since
  `v0.1.0-internal.9` (2026-06-05), with the genome-anchored TP73 evidence
  viewer as the primary release story and a self-contained summary in
  [`release_notes_v0.1.0-internal.10.md`](release_notes/release_notes_v0.1.0-internal.10.md).
- Consolidated this cut's other major outcomes around Clariom/probe-region and
  RNA evidence, fact-aware agent introspection, gene-set/promoter reasoning,
  review-gated material/service handoffs, and extensive GUI responsiveness and
  background-execution hardening.
- Aligned the interim release gate and release-process documentation, retained
  deprecated ClawBio normalizer modes through `.10`, added indexed release-note
  navigation and a version-consistency guard, and improved package metadata.
- Repaired Codex Local structured responses by making the bridge schema strict-
  compatible, carrying human-readable command preconditions/outcomes, and
  distinguishing schema rejection from genuine network failure.
- Separated Agent Assistant conversation from provider setup in
  `Configuration -> Agent Systems`, and added a bounded, project-stored
  `gentle.agent_conversation.v1` transcript so ephemeral Codex/local-model
  requests retain explicit follow-up context without persisting credentials.
- Added protocol-owned `/history`, `/undo`, and `/redo` aliases. GUI history
  aliases use guarded transitions with full view/cache refresh, while
  agent-proposed undo/redo always requires explicit user confirmation.
- Reordered Agent Systems configuration around the persistent provider
  dropdown, collapsed secondary quick-start/catalog controls, and added
  session-only native-provider token-file fallback with explicit source and
  file-permission diagnostics.
- Replaced the Agent Assistant's horizontally scrolling suggestion table with
  wrapping cards that keep each `Run` control and validation reason visible;
  invalid, empty, and chat-only suggestions remain non-executable.

## 2026-07-18

- Made RNA target-rescue junction and exon-intron-boundary catalogs
  boundary-specific, separated RNA-anchored from unanchored retained-intron
  evidence, and added lockstep paired-end fragment screening with explicit
  physical-read and evidence-unit counts.

## 2026-07-12

- Added the same content inset to the DNA viewer's feature-description pane as
  the feature tree above it, keeping long sequence descriptions clear of the
  hosted-window edge.
- Moved projected microarray intervals from the detached regulatory ceiling
  into the coordinate-aligned feature stack in both the live DNA viewer and
  linear SVG export.
- Extended Codex Local discovery to the current macOS ChatGPT bundled CLI and
  app executable while retaining explicit `CODEX_BIN`, `PATH`, and legacy
  Codex app support.
- Added immediate Codex Local model selection backed by the CLI's visible local
  model metadata, with shared GUI/CLI discovery and `codex --model` forwarding.

## 2026-07-13

- Hardened the offline RNA allele hash screen with strict transcript-reference
  validation, phase-block and unphased allele-level reporting, bounded inline
  read calls with complete streamed TSV output, paired-fragment accounting,
  and local PASS biallelic VCF projection through an explicit transcript map.
- Extended the standalone target rescue screen with optional local exon,
  junction, exon-intron-boundary, intron, and genomic-region k-mer catalogs;
  matches are reported as conservative structural candidates rather than
  transcript, fusion, or novelty calls.

## 2026-07-11

- Reworked the repository landing documentation into a concise, visually
  structured README; moved the detailed cloning, genome-context, primer/qPCR,
  physical-carrier, and agent narratives into `docs/showcase.md`; and
  centralized optional-tool, RNA rescue-screen, figure-provenance, licensing,
  contributor-agent guidance, and the inner/outer agent distinction in their
  dedicated manuals and landing-page overview.
- Closed GUI performance and state-tracking gaps: read-only RNA/Agent workers
  exclude inherited engine history, metadata-only track/planning edits mark the
  project dirty and invalidate stale redo, genome-track auto-sync avoids
  unchanged-frame serialization, idle RNA mapping uses the slower repaint
  cadence, BigWig preflight runs in the background, and cached splicing
  transitions now scale with supported transitions rather than exon pairs.

## 2026-07-10

- Hardened GUI responsiveness: long engine jobs now execute on detached,
  revision-checked snapshots; dirty checks use a constant-time state revision;
  layer/GC/lineage/title/JASPAR derivations are cached; and dense JASPAR and
  feature-tree lists use virtualized rows.
- Made unchanged sequence-window display synchronization a constant-time cache
  hit, while display, structure, feature, topology, sequence-replacement, and
  presentation changes still force a complete settings refresh.
- Moved GenBank, UniProt, Ensembl-protein, UniProt-linked GenBank, remote
  JASPAR, all-anchored track import, tracked-file reapply, and track auto-sync
  work off the egui thread with typed completion, stale-result protection,
  duplicate suppression, and explicit cancel/stop-waiting states.

## 2026-07-09

- Persisted the RNA-read disjoint exonic-part partition and added
  `rna-reads export-dexseq-annotation-gff` plus
  `rna-reads export-dexseq-counts-tsv`, producing a mutually joinable DEXSeq
  flattened annotation and strict two-column HTSeq-style count table without
  changing existing exon-path or abundance exports.

## 2026-07-08

- Made undo/redo checkpoints for display-only DNA-view operations cheap.
  `SetDisplayVisibility` and `SetLinearViewport` now snapshot only
  `DisplaySettings` plus history bookkeeping instead of cloning full sequence
  state, while full checkpoints remain the default for data-mutating
  operations.

## 2026-07-05

- Added a deterministic allele-aware RNA-read hash screen
  (`gentle.rna_allele_hash_screen.v1`) with a standalone
  `gentle_cli allele-hash-screen` adapter, shared
  `rna-reads allele-hash-screen` shell route, and synthetic FUS fixture.

## 2026-07-04

- Removed the in-process Rust `sha1` dependency. Local regenerated
  fingerprints now use the shared SHA-256 helper, while legacy SHA-1 download
  verification remains delegated to external platform tools.

## 2026-07-03

- Updated the direct macOS Objective-C bridge dependencies to the current
  `objc2` 0.6 / `objc2-app-kit` 0.3 / `objc2-foundation` 0.3 stack, migrated
  the native menu bridge to the new class-definition API, and kept the lockfile
  refresh for `num-bigint` and `rustc-hash`.
- Delegated legacy SHA-1 download verification to external platform tools,
  exposed `legacy_sha1` in resource status, and documented
  `GENTLE_SHA1_TOOL` / `GENTLE_DISABLE_LEGACY_SHA1` for optional verification
  control.

## 2026-07-02

- Added an in-memory runtime activity stack exposed through
  `introspect runtime`, MCP `runtime_status`, and Unix SIGUSR1 STDERR dumps.
  Shared-shell dispatch, Agent Assistant requests, genome preparation, and GUI
  background jobs now mirror current phase/progress without writing a status
  file.
- Extended `gentle.runtime_status.v1` with observed `activities[]` sourced
  from existing genome-prepare, CUT&RUN shared-asset, and BLAST async ledgers,
  with explicit process-local/cross-process/stale labelling.
- Added a compact GUI status-bar runtime indicator while live process-local
  runtime frames are active.
- Split genome-prepare transcript indexing progress from gene indexing. Tabular
  annotation prepares now report `index_transcripts` /
  `reuse_transcript_index` with the `Transcript Index` step, while gene-index
  progress remains `index_genes` / `reuse_gene_index`. Existing-manifest
  prepares also report a phase-only `verify_checksums` heartbeat before source
  checksum verification.

## 2026-06-28

- Projected built-in shell help from the shared protocol capability registry.
  Glossary command capability descriptors now carry usage, interfaces, and
  aliases, so `help --format json` and topic help expose one descriptor-backed
  command surface while `docs/glossary.json` remains the transitional
  compile-time seed.
- Extended `introspect capabilities` registry metadata so glossary-backed rows
  expose the same descriptor-backed `usage`, `interfaces`, and `aliases` fields
  used by built-in help.
- Promoted `docs/introspection.md` from proposal wording to an implemented
  contract summary, including the `introspect verify-effects` route and the
  actual headless `ui.host_available` fact shape.
- Moved the full glossary/help-generation inversion out of the implemented
  introspection contract and into the roadmap parking lot as deferred work.
- Added a first glossary-to-protocol projection bridge for JSON help output:
  `help --format json` and topic help rows now include the matching shared
  protocol `capability` descriptor for glossary commands when available.
- Completed fact-aware introspection coverage for the current shared
  capability registry. The last pool/container, primer-specificity, and
  reserved screenshot rows now have descriptors. List-valued pool/container
  rows now use `foreach_arg` readiness atoms so every supplied sequence or
  container id is checked before execution when arguments are bound.
- Added fact-aware introspection for CUT&RUN and RNA-read interpretation
  routes, including dataset preparation/projection, read interpretation,
  regulatory-support reports, gene-set regulatory support, and RNA-read
  batch-map outputs.
- Added fact-aware introspection for external resource/report routes, including
  array probe-region conversion/planning, ortholog promoter reports, miRNA
  target scans, RNA transcript-index export, service project-source routing,
  and batch plan/run commands.
- Added fact-aware introspection for explicit cloning/handoff rows, including
  Gibson preview/apply payload routes, protein-to-DNA construct-reasoning
  handoffs, reporter construct handoffs, and the raw restriction-cloning PCR
  handoff operation.
- Added fact-aware introspection for gene-group/gene-set resource rows,
  including draft gene-group reports, gene-set resolution/producer routes, and
  promoter-cohort construction.
- Added fact-aware introspection for adapter/file utility rows, including
  run-bundle shell export, pool import helpers, RNA-read sample-sheet shell
  export, GenBank writer helpers, and VCF display-filter configuration helpers.
- Added fact-aware introspection for repeat/similarity evidence routes:
  repeat annotation queries, repeat overlap/materialization reports,
  repeat-window TFBS summaries, and raw TFBS hit scanning.
- Added fact-aware introspection for report/export/resource/promoter summary
  operations, including process/lab exports, JASPAR entry inspection, RNA-read
  sample-sheet export, multi-gene promoter TFBS summary/render, and scalar
  promoter evidence summaries.
- Added fact-aware introspection for shell-level prepared-genome UI query
  routes (`ui prepared-genomes`, `ui latest-prepared`) and the lower-case
  `set_parameter` adapter alias.
- Added fact-aware introspection for reference/helper genome extraction and
  anchor extension/verification routes. Extraction effects verify loaded
  `sequence.exists(OUTPUT_ID)` results while prepared-cache validation remains
  execution-time behavior.
- Added fact-aware introspection for raw single-container transform operation
  rows: `DigestContainer`, `LigationContainer`, and
  `FilterContainerByMolecularWeight`. These rows require
  `container.exists(CONTAINER_ID)` and model product creation as
  `may_on_success` because product ids are execution-derived.
- Added fact-aware introspection for RNA-read report inspection shell routes:
  `rna-reads show-alignment`, `rna-reads show-alignments`,
  `rna-reads summarize-gene-support`, `rna-reads inspect-gene-support`,
  `rna-reads inspect-alignments`, and `rna-reads inspect-concatemers`.
- Added closed-world `isoform_panel.exists` and `isoform_panel.seq_id`
  introspection facts for imported curated isoform panels. Panel import,
  inspect, render, validation, and raw render operation rows now expose
  fact-aware readiness/effect descriptors that preserve the sequence binding.
- Added closed-world `exon_skip_plan.exists` introspection for persisted
  exon-skip selection plans. Transcript derivation aliases, splicing-reference
  derivation, residue-coordinate lookup, exon-skip planning/materialization,
  and raw exon-skip operation rows now expose fact-aware readiness/effect
  descriptors.
- Added fact-aware introspection for the glossary `digest` alias and raw
  `SelectCandidate` operation row. Both require
  `sequence.exists(INPUT_SEQ_ID)`; `SelectCandidate` can verify a deterministic
  `sequence.exists(OUTPUT_ID)` result.
- Added fact-aware introspection for raw `ExtractAnchoredRegion` and the
  `render-dotplot-svg` shell alias. Anchored extraction is readiness-only
  because candidate ids are prefix/rank-derived; the dotplot alias requires the
  loaded sequence and persisted dotplot facts and models SVG output as an
  external handoff.
- Added fact-aware introspection for raw `ProjectGenomeInterval`,
  `TestCdnaPcr`, `TestCdnaQpcr`, and `TestCdnaQpcrFasta`. Genome interval
  projection and FASTA screening remain execution-time external-file reads,
  while transcript-derived cDNA assay tests require `sequence.exists(SEQ_ID)`
  and declare conservative optional-output effects.
- Added matching fact-aware introspection for the shell cDNA assay-test routes:
  `primers test-cdna-pcr`, `primers test-cdna-qpcr`, and
  `primers test-cdna-qpcr-fasta`.

## 2026-06-27

- Added fact-aware introspection for sequence-gated variant promoter/reporter
  routes and raw operation rows: `variant annotate-promoters`,
  `AnnotatePromoterWindows`, `variant promoter-context`,
  `SummarizeVariantPromoterContext`, `variant reporter-fragments`,
  `SuggestPromoterReporterFragments`, and `AnnotateTfbs`. Optional JSON output
  paths are modeled as `artifact.written` external handoffs rather than
  invented persistent project reports.
- Added closed-world `dotplot.exists` and `flexibility_track.exists` project
  facts plus fact-aware introspection for dotplot/flex compute, show, overlay,
  and SVG render routes. Deterministic `DOTPLOT_ID`/`TRACK_ID` bindings can now
  be verified after compute operations, while dotplot SVG export remains an
  external handoff.
- Added closed-world `candidate_set.exists` introspection for persisted
  candidate-window sets and fact-aware readiness/effect descriptors for
  candidate generation, show/metrics, score, filter, top-k, Pareto, set algebra,
  and delete routes. Delete rows are readiness-gated and verify closed-world
  absence after successful deletion.
- Added closed-world `guide_set.exists`, `guide_filter_report.exists`, and
  `guide_oligo_set.exists` introspection for guide-design workflows, including
  fact-aware descriptors for guide-set upsert/show/filter/delete, oligo
  generation/list/show, and guide oligo/protocol exports.
- Added closed-world `container.exists`, `arrangement.exists`, and
  `rack.exists` introspection for persisted wet-lab container/rack authoring,
  including readiness/effect descriptors for arrangement creation, rack
  placement/mutation, and rack SVG/OpenSCAD/simulation exports.
- Added closed-world `workflow_macro_template.exists`,
  `candidate_macro_template.exists`, and `macro_instance.exists`
  introspection for persisted macro templates and recorded macro lineage rows,
  including readiness/effect descriptors for template show/upsert/delete/run
  and macro-instance inspection.
- Added fact-aware external sequence creation introspection for `LoadFile`,
  `genbank fetch`, `FetchGenBankAccession`, `ensembl-region fetch`,
  `FetchEnsemblRegion`, `dbsnp fetch`, `FetchDbSnpRegion`,
  `FetchUniprotLinkedGenBank`, `ImportUniprotEntrySequence`, and Ensembl
  gene/protein entry sequence import routes. These routes have no project-state
  preconditions, and post-run verification checks `sequence.exists(OUTPUT_ID)`
  when a deterministic id was supplied.
- Added fact-aware introspection for tracked genome signal-file subscription
  routes: `tracks tracked list`, `tracks tracked add`,
  `tracks tracked remove`, `tracks tracked clear`, and
  `tracks tracked apply`.
- Added fact-aware introspection for planning consultation, protein-expression
  handoff, planning profile/objective mutation, suggestion resolution, and
  sync status/pull/push routes.
- Added fact-aware introspection for resource sync/import/install/benchmark
  routes plus local cache cleanup and publication-dataset preparation routes.
- Added fact-aware introspection for raw core sequence operation rows:
  `SaveFile`, `Digest`, `Pcr`, `PcrAdvanced`, `PcrMutagenesis`, and
  `PcrOverlapExtensionMutagenesis`. PCR rows require a loaded template and can
  verify deterministic product ids; digest and overlap-extension rows are
  readiness-only until prefix/rank-derived products are projected as facts.
- Added closed-world `uniprot_entry.exists`,
  `ensembl_gene_entry.exists`, and `ensembl_protein_entry.exists`
  introspection for stored protein/gene metadata entries. UniProt and Ensembl
  fetch/import routes can verify explicit entry ids, show/import-sequence
  routes require stored metadata facts, and metadata-backed sequence imports can
  still verify deterministic `sequence.exists(OUTPUT_ID)` products.
- Added closed-world `uniprot_projection.exists` introspection for persisted
  UniProt genome projections. Projection-specific show, feature-coding,
  Ensembl-link resolution, transcript-accounting, Ensembl-comparison, and
  audit-generation routes now use that fact for readiness; projection
  generation can verify a deterministic `PROJECTION_ID`.
- Tightened construct-reasoning repeat-family wording so rmsk-backed Alu-like
  evidence uses curated-family support language while rmsk-absent heuristic
  calls retain the soft-catalog caveat.
- Extended fact/introspection projection with report, view, and configuration
  facts plus glossary/parity metadata for `facts` and `introspect` shell routes.
- Added Agent Assistant hover help for prompt templates, project-state context,
  and auto-run suggestions, and fixed External Services window routing so
  native child viewports render directly instead of appearing as nested hosted
  windows.

## 2026-06-26

- Added the first shared `introspect facts|capabilities|readiness|all`
  implementation, including additive fact domains, explicit headless
  `ui.host_available=false`, deterministic agent-system
  `host.tool_available` facts, registry-backed capability discovery,
  fact-annotated readiness descriptors, and `--seq-id` / `--readiness`
  introspection scoping.
- Added `introspect verify-effects` to verify fact-annotated
  `must_on_success` effects against the current fact graph plus supplied
  evidence, starting with restriction-scan report verification.
- Added fact-aware introspection for `sequence create`, including readiness
  with no fact preconditions and post-run verification that the requested
  output sequence id exists.
- Added fact-aware introspection for `variant materialize-allele`, including
  input sequence readiness and post-run verification of the materialized output
  sequence id.
- Added fact-aware readiness introspection for `align compute`, checking that
  both loaded query and target sequence ids exist before alignment.
- Added matching fact-aware introspection for the raw `AlignSequences`
  operation row so registry-driven adapters can make the same query/target
  readiness check as the shell command.
- Added fact-aware readiness introspection for `render-svg`, `render-rna-svg`,
  and `render-lineage-svg`, checking sequence inputs where applicable and
  modeling external SVG files as `artifact.written` `external_handoff` effects.
- Added matching fact-aware introspection for the raw render operation rows
  `RenderSequenceSvg`, `RenderRnaStructureSvg`, `RenderFeatureExpertSvg`,
  `RenderTfbsScoreTrackCorrelationSvg`, and `RenderLineageSvg`, keeping
  registry-driven adapters aligned with the shell render commands.
- Added fact-aware introspection for unambiguous raw persisted-report operation
  rows: `ListSequencingConfirmationReports`, `ListCutRunReadReports`,
  `ListRnaReadReports`, `ExportSequencingConfirmationReport`,
  `ExportSequencingConfirmationSupportTsv`, `ExportCutRunReadCoverage`, and
  `ExportRnaReadReport`.
- Added fact-aware introspection for raw persisted-report show operations:
  `ShowSequencingConfirmationReport`, `ShowCutRunReadReport`, and
  `ShowRnaReadReport`.
- Updated `introspect readiness` to evaluate full descriptor
  `precondition_expr` trees, including `any` branches, and added fact-aware
  introspection for the shared raw `ExportPrimerDesignReport` operation across
  primer and qPCR design reports.
- Added fact-aware introspection for raw primer/qPCR design operations:
  `DesignPrimerPairs`, `DesignInsertionPrimerPairs`, and `DesignQpcrAssays`.
- Added fact-aware introspection for raw `ReverseTranslateProteinSequence`,
  including protein-kind input readiness and deterministic output sequence
  effect verification.
- Added fact-aware introspection for raw `MaterializeVariantAllele`, including
  input-sequence readiness and deterministic output sequence effect
  verification.
- Added fact-aware readiness introspection for the read-only `rna-info`
  sequence inspector.
- Added fact-aware introspection for `reverse-translate run`, including
  protein-kind input readiness and post-run verification of the requested
  coding-DNA output sequence id.
- Added `report.exists` fact projection for persisted reverse-translation
  reports and fact-aware readiness introspection for
  `reverse-translate show-report`.
- Added `report.exists` fact projection for persisted primer/qPCR design
  reports and fact-aware introspection for `primers design` and
  `primers design-qpcr`, including template-sequence readiness and post-run
  verification of the requested report id.
- Added `report.exists` fact projection and fact-aware introspection for
  `primers prepare-restriction-cloning`, checking template, primer-report, and
  destination-vector readiness and verifying the generated handoff report.
- Added fact-aware readiness introspection for persisted primer, qPCR, and
  restriction-cloning report inspection commands:
  `primers show-report`, `primers show-qpcr-report`, and
  `primers show-restriction-cloning-handoff`.
- Added fact-aware, no-precondition catalog readiness for report-list commands:
  `primers list-reports`, `primers list-qpcr-reports`,
  `primers list-restriction-cloning-handoffs`, and
  `reverse-translate list-reports`.
- Added fact-aware readiness introspection for `features tfbs-summary`, treating
  it as a read-only sequence inspector whose readiness depends on the inspected
  `sequence.exists` fact.
- Added matching fact-aware introspection for the raw `SummarizeTfbsRegion`
  operation row with the same sequence-readiness model.
- Added fact-aware introspection for the raw
  `QueryProteinResidueGenomicCoordinates` operation row as a read-only
  sequence inspector.
- Added fact-aware catalog readiness for self-description commands
  `capabilities` and `state-summary`, both with empty project preconditions.
- Added fact-aware readiness introspection for `features query` and
  `features export-bed`; feature queries are read-only sequence inspectors,
  while BED exports model the output path as an `artifact.written` external
  handoff.
- Added matching fact-aware introspection for the raw `ExportFeaturesBed`
  operation row, keeping registry-driven adapters aligned with the shell BED
  export command.
- Added fact-aware introspection for raw sequence-context operations:
  `InspectSequenceContextView` checks sequence readiness, and
  `ExportSequenceContextBundle` additionally models its output directory as an
  external artifact handoff.
- Added fact-aware readiness introspection for `inspect-feature-expert` and
  `render-feature-expert-svg`; both require the inspected sequence to exist,
  and the SVG renderer models its output path as an `artifact.written`
  external handoff.
- Added matching fact-aware introspection for the MCP `restriction_site_detail`
  tool row, preserving the same sequence-readiness semantics as its shared
  `inspect-feature-expert ... restriction` shell route.
- Added fact-aware introspection for genome preparation/cache maintenance and
  BLAST job-control routes (`genomes|helpers prepare`, install/remove,
  synchronous BLAST, async BLAST start/cancel, `PrepareGenome`,
  `prepare_genome`, and JS/Lua BLAST helpers). These rows intentionally model
  catalog/cache/job effects as external local state rather than project facts.
- Added fact-aware introspection for generic execution routes
  (`apply_operation`, `apply_workflow`, MCP `op`/`workflow`, `macros run`, and
  `candidates macro`) using command-dependent `may_on_success` effects instead
  of pretending their concrete project effects are knowable before parsing the
  supplied payload.
- Registered `view.selection` and `view.visible_tracks` fact vocabulary entries
  and added fact-aware catalog readiness for the `display` visibility command
  with a `view.visible_tracks` view-session effect.
- Added fact-aware catalog readiness for `ui intents`, exposing GUI intent
  discovery as a no-precondition view-intent route.
- Added fact-aware catalog readiness for `help`, exposing shell help/topic
  lookup as a no-precondition command-catalog route.
- Added fact-aware catalog readiness for `history status`, exposing
  undo/redo availability as a no-precondition status route.
- Registered `facts graph` and `facts eval` in the shared glossary and added
  fact-aware catalog readiness for both fact-layer routes.
- Added fact-aware readiness introspection for `reverse-translate export-report`,
  checking the source report and modeling the output JSON path as an
  `artifact.written` external handoff.
- Added fact-aware readiness introspection for `primers export-report` and
  `primers export-qpcr-report`, using persisted report facts and external JSON
  handoff effects.
- Added fact-aware readiness introspection for
  `primers export-restriction-cloning-handoff`, using the persisted handoff
  report fact and an external JSON handoff effect.
- Added `report.exists` fact projection for persisted sequencing-confirmation
  reports and fact-aware readiness introspection for `seq-confirm list-reports`,
  `seq-confirm show-report`, `seq-confirm export-report`, and
  `seq-confirm export-support-tsv`.
- Added fact-aware, no-precondition catalog readiness for
  `cutrun list-read-reports` and `rna-reads list-reports`.
- Extended `config.param` fact projection to cover persisted display settings,
  metadata-backed BLAST option parameters, and accepted `set-param` aliases, so
  Agent/MCP readiness and effect checks can reason about display configuration
  with the same closed-world facts as engine parameters.
- Added closed-world absence effect verification for candidate-set, guide-set,
  workflow macro-template, and candidate macro-template delete routes using
  `not(...exists)` hard effects.
- Added `report.exists` fact projection for persisted CUT&RUN read and RNA-read
  interpretation reports, plus fact-aware readiness introspection for
  `cutrun show-read-report`, `cutrun export-coverage`,
  `rna-reads show-report`, and `rna-reads export-report`.
- Added fact-aware introspection for raw RNA-read gene-support operations:
  `SummarizeRnaReadGeneSupport` and `InspectRnaReadGeneSupport` require an
  existing `rna_read` report and treat optional JSON output paths as external
  artifact handoffs.
- Added fact-aware introspection for no-project local catalog/report operations
  `SummarizeJasparEntries`, `BenchmarkJasparRegistry`, `ListJasparCatalog`,
  `ResolveTfQueries`, `ListReporterCatalog`, and `RecommendReporters`, treating
  optional JSON output paths as external artifact handoffs.
- Added `config.param` fact projection for engine-owned configuration
  parameters and fact-aware `set-param` introspection, including JSON-value
  effect verification through `introspect verify-effects`.
- Added fact-aware introspection for direct sequence-derivation operation rows
  `Reverse`, `Complement`, `ReverseComplement`, `Branch`, and `ExtractRegion`,
  checking the input sequence and verifying deterministic output sequence ids.
- Added fact-aware introspection for the raw `SetTopology` operation row,
  checking the target sequence and verifying the projected `sequence.circular`
  boolean fact.
- Added readiness-only fact-aware introspection for the raw `RecomputeFeatures`
  operation row, checking that the target sequence exists without inventing a
  computed-feature freshness fact.
- Added the closed-world `view.viewport` fact projection and fact-aware
  introspection for the raw `SetLinearViewport` operation row, including nested
  argument binding for exact viewport verification.
- Added closed-world `view.visible_tracks` fact projection from persisted
  display-layer booleans so words-only clients can read back visible track
  state, not only see display intent descriptors.
- Added fact-aware introspection for raw `SetDisplayVisibility` and
  `SetParameter` operation rows, mirroring the existing `display` and
  `set-param` shell descriptors without introducing duplicate fact names.
- Added fact-aware introspection for specialized RNA-read artifact exports
  such as hit FASTA, target-quality, exon-path, exon-abundance, score-density,
  alignment TSV, isoform-triage, and alignment-dotplot exports, including raw
  engine operation rows.
- Added fact-aware introspection for RNA-read alignment, isoform preflight, and
  hit-sequence materialization routes, with conservative effect declarations
  for selection-dependent materialized sequence ids.
- Added fact-aware introspection for built-in DNA/RNA ladder catalog list and
  export routes, including JS/Lua helper names and raw ladder export operation
  rows.
- Added fact-aware introspection for agent-system catalog list routes
  `agents list`, `agent_systems`, and `list_agent_systems`, keeping configured
  system enumeration distinct from live adapter/model-discovery readiness.
- Added fact-aware introspection for the raw `agent_preflight` MCP/tool
  operation row, mirroring `agents preflight` through the shared
  `host.tool_available(SYSTEM_ID)` readiness fact.
- Added fact-aware introspection for protocol-cartoon catalog, render, template
  validation, and template export routes, including the raw engine operation
  rows and external SVG/JSON artifact handoff effects.
- Added fact-aware introspection for no-project external inspection routes:
  prepared-cache inspection, CUT&RUN dataset catalog/status inspection, and
  array helper inspection/rendering, with SVG artifact handoff modeling where
  applicable.
- Added fact-aware readiness descriptors for genome-track imports, BLAST-track
  imports, and array projection routes. These rows require the loaded target
  sequence and intentionally remain readiness-only until feature
  freshness/track-update facts are projected.
- Added fact-aware introspection for no-project catalog/list routes covering
  candidate sets, candidate macro templates, guide sets, workflow macro
  instances/templates, and routine catalog list/explain/compare operations.
- Added fact-aware introspection for construct-reasoning graph list routes,
  treating optional sequence ids as filters rather than readiness
  preconditions.
- Added closed-world `construct_reasoning_graph.exists` introspection for
  persisted construct-reasoning graphs, including readiness/effect descriptors
  for named graph inspection, inspection-action listing/running, annotation
  status/writeback routes, and graph JSON export.
- Added fact-aware introspection for persisted dotplot and flexibility-track
  list routes, treating optional sequence ids as filters rather than readiness
  preconditions.
- Added fact-aware introspection for local metadata/catalog routes covering
  reference/helper catalog listing, stored Ensembl gene/protein metadata lists,
  and gene-group list/show/resolve/doctor routes with optional JSON artifact
  handoffs.
- Added fact-aware introspection for shell-level resource/catalog inspection
  routes covering JASPAR summary/list/inspect/TF-query resolution, resource
  status, UCSC rmsk indexing suggestions, publication dataset list/status,
  reference/helper catalog validation, and helper vocabulary list/doctor
  commands.
- Added fact-aware introspection for reporter catalog shell routes
  `reporters list`, `reporters recommend`, `reporters export-corpus`, and raw
  `ExportReporterCorpus`, keeping shell and operation-level catalog readiness
  aligned.
- Added fact-aware introspection for service readiness/provider catalog routes
  `services status`, `services providers list`, and
  `services providers doctor`, with optional doctor JSON output modeled as an
  external artifact handoff.
- Added fact-aware introspection for planning read-back routes
  `planning profile show`, `planning objective show`, and
  `planning suggestions list`, keeping mutating planning updates separate.
- Added fact-aware introspection for host/helper/protease/microRNA catalog
  helper routes, including JS/Lua/MCP helper catalog row names and optional
  protease JSON artifact handoffs.
- Added fact-aware introspection for reference/helper genome cache inspection
  and adapter readbacks (`genomes status|genes`, `helpers status|genes`,
  `list_reference_genomes`, `list_reference_catalog_entries`,
  `is_reference_genome_prepared`, `list_reference_genome_genes`), keeping
  concrete catalog/cache validation as execution-time behavior.
- Added fact-aware descriptors for the top-level read-only introspection shell
  routes: `introspect facts`, `introspect capabilities`,
  `introspect readiness`, `introspect verify-effects`, and `introspect all`.
- Added fact-aware introspection for async BLAST status/list readbacks:
  `genomes blast-status`, `helpers blast-status`, `genomes blast-list`,
  `helpers blast-list`, `blast_async_status`, and `blast_async_list`, while
  leaving start/cancel/execution rows registry-only until their external
  runtime effects are modeled.
- Added fact-aware introspection for agent model-discovery routes
  `agents discover-models` and `agent_models`, using the same
  `host.tool_available(SYSTEM_ID)` readiness model as agent preflight while
  declaring no project effects for model enumeration.
- Added fact-aware introspection for adapter parity aliases:
  `state_summary`, `reference_catalog_entries`, `ui_intents`,
  `ui_prepared_genomes`, and `ui_latest_prepared`.
- Added fact-aware introspection for generic GUI intent requests:
  `ui open`, `ui focus`, `ui close`, and `ui_intent`, with readiness gated by
  `ui.host_available`.
- Added fact-aware introspection for sequence-scan report/render routes:
  `FindRestrictionSites`, `features tfbs-score-tracks-svg`,
  `RenderTfbsScoreTracksSvg`, `SummarizeTfbsScoreTracks`,
  `features tfbs-track-similarity`, and `SummarizeTfbsTrackSimilarity`.
- Added fact-aware introspection for local external-service handoff routes:
  `services delivery-route`, `services project-preflight`,
  `services project-quote`, `services handoff`, and `services guide`, while
  keeping `services route-project-source` separate until conditional
  project-object preconditions are modeled.
- Added fact-aware introspection for agent dispatch rows: `agents ask`,
  `ask_agent_system`, `agents plan`, and `agent_plan` now use
  `host.tool_available(SYSTEM_ID)` readiness, while `agents execute-plan` and
  `agent_execute_plan` model supplied-plan execution as payload-ready with
  command-dependent `may_on_success` effects.
- Added fact-aware introspection for SRA/read-acquisition job-control rows:
  `reads acquire status`, `reads acquire prepare`, `reads acquire inspect`,
  `reads acquire cancel`, and raw `ReadAcquire*` rows are payload/path-ready,
  with prepare/cancel external state updates modeled as `artifact.written`
  handoffs.
- Added fact-aware introspection for Ensembl discovery/catalog-maintenance
  routes: availability, installable-list, preview, and update-spec rows are
  ready without project state, while update rows model external catalog writes
  as `artifact.written` handoffs.
- Added fact-aware introspection for project/session utility rows:
  `history undo`, `history redo`, `load-project`, `load_project`,
  `save-project`, `save_project`, and `load_dna` now expose conservative
  readiness/effect descriptors.
- Added closed-world `sequencing_trace.exists` introspection for imported
  sequencing-trace evidence records, including readiness/effect descriptors for
  trace import/list/show shell routes and raw operation rows.
- Added fact-aware introspection for sequencing-confirmation execution and
  primer overlay suggestion rows: `seq-confirm run`, `ConfirmConstructReads`,
  `seq-primer suggest`, and `SuggestSequencingPrimers` now model expected
  construct sequence readiness plus deterministic confirmation-report effect
  verification when explicit report ids are supplied.
- Added fact-aware introspection for protease catalog/digest and protein-gel
  rendering routes. Protease digest readiness now requires an existing
  protein-kind sequence, persisted protein-derivation reports project as
  `report.exists == protein_derivation`, and SVG render routes model their
  output paths as `artifact.written` handoffs.
- Added fact-aware introspection for raw transcript/protein/splicing
  derivation rows: `DeriveTranscriptSequences`, `DeriveProteinSequences`, and
  `DeriveSplicingReferences` now require `sequence.exists(SEQ_ID)`, declare
  conservative derived-sequence effects, and verify protein-derivation reports
  when deterministic report ids are supplied.
- Added fact-aware introspection for non-mutating primer helper readbacks:
  Primer3/backend preflight, feature/splicing ROI seed helpers, restriction
  cloning vector suggestions, and restriction-cloning handoff request seeding.

## 2026-06-24

- Added shared Agent Assistant/shell controls for DNA sequence-window selection
  (`ui selection sequence-window ...`) and project display-layer visibility
  (`display show|hide|visibility`), keeping window/selection actions separate
  from sequence deletion.
- Added Promoter design GUI parity for offline ortholog promoter cohorts and
  comparisons, plus ortholog relationship expectations that emit non-blocking
  TFBS/CUT&RUN divergence or concordance flags.

## 2026-06-22

- Added retrieval-producer metadata to `gentle.gene_set_resolution.v1` and the
  offline `gene-sets produce direct-list` route for local JSON/TSV gene-list
  caches, resolving candidates through the existing explicit-member resolver.
- Added the offline `gene-sets produce ontology-assignment` route for local
  ontology assignment JSON/TSV caches, keeping provider term membership distinct
  from local gene-group `external_mapping` resolution.
- Added the offline `gene-sets produce co-regulated` route for local
  evidence-derived cohort caches with explicit dataset/contrast, score
  threshold, sign-direction, and relationship-expectation metadata.
- Made produced gene-set resolutions, promoter cohorts, and gene-set CUT&RUN
  support reports persist as logical lineage artifacts rendered as `GeneSet`
  nodes, linked from producer operation to downstream analysis.

## 2026-06-21

- Added shared operand metavariable conventions for glossary `usage` rows and
  updated Agent Assistant prompt guidance so inner helpers consult GENtle docs
  before proposing commands and ask instead of guessing ambiguous operands.
- Added JS and Lua adapter bindings for construct-reasoning inspection actions,
  so scripts can list and run the same portable dotplot recommendations exposed
  through CLI, ClawBio, and MCP shell routes.
- Made construct-reasoning repeat/similarity task severity quantitative and
  objective-specific with protocol `score` fields, explicit score-to-bucket
  thresholds, and visible objective boost/down-weight rationales.

## 2026-06-19

- Deepened construct-reasoning repeat-family interpretation with a shared
  Alu/SINE/LINE/LTR/satellite taxonomy, stricter internal-vs-curated
  corroboration, and confidence tiers for repeat-family provenance.
- Added rule-based `task_severities[]` to construct-reasoning facts so
  repeat/similarity warnings can report PCR, nanopore, read-mapping, cloning
  stability, and construct-maintenance severity without creating extra map
  overlays.
- Completed the Clariom/probe-region real-data-to-figure bridge slice with
  coordinate-consistent `gentle.probe_region_evidence_interpretation.v2`,
  gated `arrays run-probe-region-backend`, GUI shared-capability surfacing, and
  runbook/docs coverage for the explicit E-MTAB-14704 TP73 loop.

## 2026-06-18

- Integrated materialized RepeatMasker/UCSC `rmsk`-style repeat annotations
  into construct reasoning so overlapping curated Alu/SINE repeat-family rows
  back soft internal repeat/mobile-element calls without duplicating fact rows.
- Made native HTTP agent transports tolerant of local models that omit or
  mis-shape the `schema` field when the returned JSON otherwise matches
  `gentle.agent_response.v1`; external stdio adapters remain strict.
- Added an explicit Msty MLX OpenAI-compatible agent template for
  `http://localhost:11973/v1`, with GUI/CLI docs that distinguish it from the
  `11964` Msty gateway when that gateway reports no model ids.
- Added construct-reasoning inspection-action rationale to the portable action
  payload and surfaced action mode, focus, evidence ids, and rationale in the
  existing GUI inspector rows.
- Added offline-first ortholog promoter reasoning with local
  `gentle.ortholog_resource.v1` mapping resources,
  `ResolveOrthologPromoterCohort`, `SummarizeOrthologPromoterComparison`, and
  `orthologs resolve-promoter-cohort` / `orthologs promoter-comparison` shell
  routes, including species/genome-matched CUT&RUN motif-support states.
- Added additive `relationship_flags[]` to
  `gentle.promoter_cohort_comparison.v1`, surfacing unexpected TFBS-track
  divergence for declared co-regulated promoter cohorts and unexpected
  concordance for declared anti-co-regulated cohorts as non-blocking review
  cues.

## 2026-06-17

- Documented sequence collection subjects as the shared model for gene sets,
  pools, arrangements, alignments, derived collections, and storage projections,
  with a GUI implementation plan for adapter-parity operation lifting.
- Completed gene-set cohort relationship support by deriving evaluated-only
  CUT&RUN occupancy consistency flags for declared co-regulated and
  anti-co-regulated promoter cohorts.
- Extended `planning protein-expression-handoff --seq-id` with read-only
  sequence/readiness/CDS/tag context so high-yield protein-expression handoffs
  report product uncertainty before review-gated provider or construct work.
- Added optional gene-set promoter-cohort relationship expectations
  (`manual`, `co_regulated`, `anti_co_regulated`) to promoter cohort and
  CUT&RUN aggregate reports, with non-blocking expectation flags and
  `--relationship` shell parsing.
- Routed protein-expression `suggested_next_actions[]` from
  `product_definition.readiness.status`, distinguishing CDS candidates,
  protein-only targets, and sequences that need CDS/ORF boundary review.
- Added Promoter design GUI parity for promoter expression evidence and
  cached CUT&RUN regulatory-support reports, additive four-state TFBS support
  status, and promoter cohort comparison; `genomes promoter-cohort-comparison`
  emits `gentle.promoter_cohort_comparison.v1`.
- Added portable construct-reasoning inspection actions for repeat/similarity
  dotplot handoffs, carrying deterministic action ids and driving evidence ids
  in the graph payload instead of deriving GUI buttons from labels.
- Added `construct-reasoning list-inspection-actions` and
  `run-inspection-action` so CLI/ClawBio users can list the same portable
  repeat/similarity dotplot recommendations and compute/render the selected
  action through shared dotplot operations; listing now supports fact,
  annotation/candidate, evidence, sequence, action-kind, and summary filters,
  and ClawBio exposes typed request modes
  `construct-reasoning-list-inspections` and
  `construct-reasoning-run-inspection` over the same shell contract.
- Added optional true PM probe-intensity matrix input to
  `arrays import-apt-probe-region-output` and the Clariom D GUI panel, with
  probe-level sample, condition-summary, and logFC columns preserved in
  `probe_intensity_chrom_order.csv`.
- Added `--level pm_probe` projection for probe-region helper outputs, so true
  PM probe rows marked `probe_level_input` can become genome-anchored array
  features without promoting parent-summary fallback rows.
- Added `arrays interpret-probe-region-evidence` /
  `InterpretProbeRegionEvidence` to compare projected probe/probeset-region
  array features with transcript/exon geometry while preserving shared
  transcript, multi-hit, and coordinate-projection ambiguity.
- Added first-class sequence-window controls to run and preview
  `InterpretProbeRegionEvidence` reports from the Clariom D / probe-region
  evidence panel, including bounded evidence and transcript geometry tables.
- Extended `InterpretProbeRegionEvidence` with explicit per-evidence
  transcript mappings that record exon ordinals, exon ranges, junction spans,
  and overlap base counts without turning array evidence into isoform calls.
- Added conservative geometry scores and score-basis guardrails to
  `InterpretProbeRegionEvidence`, with transcript-level unique/shared/
  constraining score sums for review-only probeset evidence triage.
- Added transcript-level `review_status` labels to probe-region interpretation
  reports so GUI/CLI users can triage unique, shared, constraining, and absent
  geometry without treating the result as an isoform call.

## 2026-06-16

- Added `services route-project-source` plus External Services GUI helpers so
  selected sequences/spans, persisted oligo order forms, and primer report pair
  ranks can produce delivery-route candidates while preserving duplicate-review
  gates before quote handoff.
- Added first-class sequence-window GUI controls for importing explicit APT
  probe-region summaries plus annotation tables into inspectable GENtle helper
  output, reusing the shared shell import/inspect/export/project contracts.
- Added Phase B oligo order handoff routes: `primers oligo-order route` and
  `quote` now reuse external-service delivery/quote contracts, block unreviewed
  duplicate forms before quote handoff, and preserve oligo line-item
  provenance/modification fields in normalized JSON/CSV bundles.

## 2026-06-15

- Added Phase A first-class oligo order forms under `primers oligo-order`,
  with deterministic line ids, primer/qPCR report provenance, duplicate/reuse
  grouping, review marking, list/show/export, and persistence inside the
  existing primer-design report store.
- Added the command-palette `Evidence Preparation` assistant for the TP73
  evidence-viewer proof path, reusing shared operations for local repeat,
  array, BED, TFBS, and proof-export preparation while keeping CEL/R/vendor
  steps as explicit copy-command handoffs.
- Added `services delivery-route` and the
  `gentle.external_service_delivery_route.v1` contract so generic "deliver this
  sequence" wording is classified by sequence kind before selecting Metabion or
  GeneArt quote-handoff routes.
- Added ClawBio external-service intents and request examples for provider
  catalog/doctor checks plus review-only Metabion oligo/m-block and GeneArt
  cloned-gene/protein-expression preflight and quote handoff routes.
- Routed high-yield protein-expression ClawBio intents such as "maximal amount
  of protein" to the read-only `planning protein-expression-handoff` request
  example and added the same scenario to the experimental follow-up catalog,
  graph, and human guide, with a review-gated GeneArt protein-expression quote
  packet as the downstream provider handoff.
- Added an explicit `services project-quote @...` suggested next action to the
  protein-expression handoff report so GeneArt preflight and quote-packet
  preparation remain separate review stages.
- Added a native GUI inspector for completed probe-region helper output, plus
  coordinate/build provenance, bounded preview rows, and projection-readiness
  blockers in `gentle.probe_region_output_inspection.v1`.
- Added `arrays render-probe-region-output-svg` and a matching GUI export
  control for deterministic native SVG plots of inspected `mean_log2_*` and
  `log2FC_*` probe-region helper tracks.
- Added `arrays project-probe-region-output` / `ProjectProbeRegionOutput` for
  direct-coordinate-compatible projection of inspected helper `log2FC_*` rows
  into genome-anchored array features.
- Added first-class sequence-window controls for projecting inspected
  probe-region helper output into genome-anchored array features without
  leaving the Clariom D evidence panel.
- Added explicit `coordinate_projections[]` / `projection_maps[]` support for
  probe-region helper-output projection, reusing the existing interval-map
  contract to preserve native and displayed array coordinates.
- Added explicit Affymetrix Power Tools command planning to
  `arrays probe-regions` when user-supplied PGF/CLF and optional MPS library
  files are present.
- Added `arrays import-apt-probe-region-output` to convert explicit APT summary
  output plus an explicit annotation/NetAffx coordinate table into GENtle's
  probe-region helper-output directory contract.
- Extended explicit APT probe-region imports with optional sample metadata
  matching that writes `mean_log2_*`, `sd_log2_*`, and default `log2FC_*`
  tracks for native inspection, plotting, and projection.
- Added optional `probe_intensity_chrom_order.csv` output for explicit APT
  imports when annotation rows provide PM probe coordinates, marking values as
  parent probeset-summary intensities when no explicit PM probe matrix is
  supplied.

## 2026-06-14

- Added the read-only `planning protein-expression-handoff` route emitting
  `gentle.protein_expression_handoff.v1` with product context, chassis/route
  candidates, high-yield missing questions, and a GeneArt protein-expression
  preflight scaffold.
- Added tutorial `09.03` for using the protein-expression handoff route from
  CLI/agent workflows, plus a ClawBio example request.

## 2026-06-13

- Added `arrays inspect-probe-region-output` to validate completed
  `probe_regions_oligo.R` output directories and summarize region-table,
  sample, condition, logFC, chromosome/gene, manifest, and provenance status as
  `gentle.probe_region_output_inspection.v1`.

## 2026-06-12

- Added `arrays probe-regions` as a shared-shell, GUI-shell-visible
  Affymetrix CEL probe/probeset-region preflight, emitting
  `gentle.probe_region_plan.v1` with CEL, metadata, annotation/library,
  platform, dependency, backend-candidate, metadata/contrast, output, and
  cache-readiness checks.
- Added `scripts/probe_regions_oligo.R` as a generic explicit R/oligo helper
  for the `arrays probe-regions` plan, producing chromosome-ordered intensity
  CSVs, expression/feature TSVs, limma contrast tables, provenance, and an
  RMA-normalized matrix manifest from user-supplied CEL files.

## 2026-06-06

- Added `protein_expression_max_yield` as a planning consultation
  `biological_intent`, with explicit high-yield protein-expression questions
  before any construct/vector route is accepted.

## 2026-06-05

- Switched push/PR CI to one commit-sampled platform per run, with manual
  platform override, a PowerShell-native Windows validation pass matching the
  Unix test shape, clearer `macOS` naming, a single Linux runner when Linux is
  selected, and no multi-GB `target` cache restores.
- Limited the container-image workflow to release tags and manual dispatch so
  ordinary pushes and PRs no longer build Docker CLI/GUI images.
- Added explicit `biological_intent` fields to reporter recommendation and
  reporter construct handoff reports, and staged generated synthetic-biology
  chef background assets for a future synthetic-biology window.

## 2026-06-04

- Wired the ClawBio `gentle-cloning` skill toward the existing reporter
  catalog, recommender, corpus export, and reporter construct handoff routes
  so synthetic-biology follow-up quotes GENtle reports instead of improvising.

## 2026-05-29

- Added opt-in GUI frame profiling behind `--features gui-profiler` and
  `GENTLE_GUI_PROFILE=1`, with coarse Puffin spans for app, DNA-window,
  DNA-map, sequence-text, and feature-tree latency investigations.

## 2026-05-28

- Switched the startup splash screen to the app-ready transparent mascot asset
  at `assets/mascots/Mascot_transparent.png` and enlarged its splash
  presentation.
- Defaulted macOS back to native OS child viewports on `egui/eframe` `0.34.3`,
  with `GENTLE_MACOS_HOSTED_CHILD_VIEWPORTS=1` left as the explicit hosted
  fallback and root-window fullscreen restoration disabled on macOS.
- Delayed new macOS native sequence windows until the root window leaves
  fullscreen/maximized state, avoiding the unstable Split View-style flicker
  path when opening the first child window.
- Tightened hosted egui window frame-drag ownership so resize-edge drags keep
  priority over lower hosted-window body hits while ordinary hosted-window body
  interactions such as DNA selection are no longer treated as frame drags.
- Added a six-well cell-culture plate rack profile/template, culture-well SVG
  rendering, arrangement-labelled top-down `racks hero-svg`, `svg-pdf`
  conversion, and README figure assets for plate-layout presentation.

## 2026-05-27

- Added the `codex_local_stdio` Agent Assistant provider and
  `scripts/codex-agent-bridge`, allowing GENtle to route inner-agent requests
  through a logged-in local Codex CLI/App account without requiring
  `OPENAI_API_KEY`.
- Hardened hosted egui window drag ownership during embedded-window resize/move
  interactions so lower hosted windows do not react to a drag that began on the
  active window frame.
- Switched the egui/eframe family from the temporary upstream git override to
  the published `0.34.3` crates while preserving GENtle's hosted-window
  title-bar movement and lower-window drag lockout in the compatibility wrapper.
- Added the shared `mirna` target-site scan service with built-in
  `hsa-miR-96-5p` seed catalog support, JSON schema
  `gentle.mirna_target_scan.v1`, and CLI/shared-shell commands for seed
  explanation, catalog inspection, and annotated target scanning.
- Added `Patterns -> microRNA Target Scan...` as a graphical GUI wrapper over
  the shared scan command, including seed-pairing drawings, region-specific
  splicing interpretation, and side-by-side ortholog/candidate snippet scans.
- Hardened the microRNA scanner with typed evidence tags, a reverse-strand
  coordinate regression, and warnings when a known catalog name is paired with a
  non-canonical mature-sequence override.

## 2026-05-26

- Refreshed `Cargo.lock` after a pre-release `cargo update` and verified the
  release-facing examples/tutorial checks against the updated patch versions.
- Fixed linear DNA-map drag selection so drags that originate on splitters or
  hosted-window decorations cannot become sequence selections after entering
  the map canvas.
- Added `integrations/clawbio/local_agent_handoff.md` as a shared routing note
  for Codex, Claude, OpenClaw, and other local agents: use GENtle through the
  known ClawBio `gentle-cloning` runner, inspect `result.json`/`report.md` and
  artifacts, and avoid inventing a second GENtle command surface.
- Tightened DNA-map drag ownership checks so hosted auxiliary window drags
  cannot pass through into DNA selection.

## 2026-05-24

- Added `File -> New Sequence...` and `File -> New Sequence from Clipboard...`
  so typed or clipboard IUPAC DNA can become an ordinary project sequence
  through `CreateSequenceFromText`.
- Added a phase-1 GENtle-side ClawBio bridge: compact GUI context export,
  `CancelToken`-based subprocess transport, `result.json` parsing, and an
  updated federation/boundary contract in `docs/clawbio_gentle_integration_onepager.md`.
- Added the phase-2 ClawBio GUI panel under `Services -> ClawBio...`, with
  worker-thread dispatch, cancellation, stdout/stderr output-bundle logs,
  artifact/report links, and verbatim suggested-action request dispatch.
- Fixed the External Services provider/service picker so changing from
  metabion to GeneArt refreshes the editable request JSON and clears stale
  preflight/quote previews.

## 2026-05-23

- Started Phase 4 of the tutorial presentation overhaul by surfacing
  `review_manifest.json` status in `catalog.json`, generated tutorial
  front matter, generated and human tutorial hubs, and GUI tutorial hover text.
- Completed the second Phase 4 tutorial review slice: catalog/generated
  tutorial outputs now carry dependency-aware stale reasons, feedback issue
  template links, and the two May 18 human reviews are recorded as stale after
  the subsequent tutorial source changes.
- Began Phase 5 of the tutorial presentation overhaul by carrying declared
  `graphics[]` metadata through catalog/manifest/report outputs, embedding the
  promoter-design generated TFBS SVG beside its tutorial step, and tracking one
  existing screenshot-backed dotplot tutorial figure as review-staleness input.

## 2026-05-22

- Added a Phase 0 tutorial coverage audit for the decimal-numbering overhaul,
  identifying uncataloged tutorial-like Markdown pages and the TP73/VKORC1
  promoter-luciferase decision gate before schema or rename work begins.
- Began Phase 1 of the tutorial presentation overhaul with v2 catalog/manifest
  schemas, v4 source-unit grouping/graphics fields, a 10-group tutorial
  taxonomy, and two newly cataloged guided walkthroughs for stateless sequence
  inspection and TFBS similarity ranking.
- Completed the Phase 1 tutorial group-assignment review gate: all 40 source
  units now use `gentle.tutorial_source.v4`, 38 tutorial units carry derived
  decimal ids, and the generated hub plus landscape overview remain grouped but
  intentionally unnumbered.
- Began Phase 2 tutorial presentation regrouping: the human tutorial hub,
  generated reference hub, Help tutorial picker, and `File -> Open Tutorial
  Project...` menu now present tutorials by content group and decimal id rather
  than flat lists or tier-only buckets.
- Began Phase 3 tutorial filename convergence: numbered tutorial sources,
  generated chapters, and hand-written walkthroughs now use decimal
  `<GG>-<PP>_<unit_id>` filenames, while unnumbered reference units keep
  explicit `ref_*.json` source names.
- Archived superseded TP73 promoter/luciferase tutorial pointers and moved the
  planned VKORC1 / Factor X companion tutorial note into the roadmap parking
  lot instead of active tutorial numbering.
- Added deterministic helper vector-card and catalog-doctor inspection routes
  with GUI Planning-window parity for metadata-only vector candidates.

## 2026-05-21

- Added metadata-only Luebeck S1 vector/resource candidates to the helper
  catalog, with explicit sequence availability, redistribution, biosafety,
  procurement, host-compatibility, marker/origin, and empty-backbone fields.

## 2026-05-19

- Added GUI export for lab-assistant cloning handoff reports and upgraded
  `ExportLabAssistantInstructions` to `gentle.lab_assistant_instructions.v2`
  with ODT/DOCX editable reports plus embedded lineage graphics where
  rasterization is available.
- Made `gentle_examples_docs tutorial-check` failures include paste-ready
  tutorial feedback context with chapter/source/workflow/artifact paths and a
  suggested issue-template category.
- Added `gentle.tutorial_review_manifest.v1` review metadata with nonfatal
  tutorial-check warnings for missing, unknown, or stale tutorial review
  entries.
- Regenerated executable tutorial chapters with review/automation provenance
  front matter and a standardized tutorial feedback section.
- Added a GUI Tutorial help button that copies issue-ready feedback context
  with tutorial id, source JSON, workflow, artifact, version, platform, and
  current search context.
- Grouped the in-app Tutorial topic picker by catalog audience buckets and
  added standardized feedback sections to hand-written tutorial pages.
- Added the read-only `planning consult cloning` route and
  `gentle.planning_cloning_consultation.v1` report so Agent Assistant and
  ClawBio can quote deterministic cloning-strategy/vector advice instead of
  improvising prose.
- Pinned `planning consult cloning` v1 to the 11 catalogued routine families,
  kept `--seq-id` traceability-only, and left marker/promoter/MCS gaps as
  explicit questions instead of narrative ranking heuristics.
- Clarified the Agent Assistant tutorial's same-live-state relationship with
  the GUI and GUI Shell, and added `CreateSequenceFromText` /
  `sequence create --sequence-text ...` so agent-proposed sequence text can be
  materialized as an ordinary project sequence.
- Added direct OpenAI usage and billing hyperlinks to GUI quota-failure
  messages from the Agent Assistant, including `Test Setup` live-probe results
  whose static configuration is otherwise available.
- Tightened the native Agent Assistant system prompt so providers are told to
  suggest only GENtle shared-shell commands, avoid invented `fs.*`/gateway-style
  verbs, ask for local file paths when discovery is outside the GENtle contract,
  and use ASCII punctuation for egui-safe rendering.
- Documented the current non-OpenClaw command boundary for the in-app Agent
  Assistant, including Finder/Spotlight as the macOS path-discovery fallback
  before handing a selected file path to GENtle.
- Added a protocol-owned GENtle-local slash alias registry covering `/help`,
  `/list`, GUI file opening, exact file import, pasted sequence creation, and
  explicit external fetch aliases while keeping vague filesystem/OpenClaw-style
  commands rejected with typed alternatives.
- Added `Ctrl+Return` submission for the Agent Assistant prompt editor.
- Added a `Copy Response JSON` button for the latest Agent Assistant response.
- The Agent Assistant suggestion table now validates suggested commands before
  enabling `Run`, marking hallucinated or unsupported commands as invalid.

## 2026-05-18

- Split the tutorial hub into hand-written guided walkthroughs versus
  machine-generated executable reference chapters, with reciprocal links for
  generated chapters that have guided counterparts.
- Added native Mistral Agent Assistant integration with a quick-start GUI route,
  `MISTRAL_API_KEY` session/env handling, model discovery, and live setup
  preflight parity.
- Added tutorial stewardship rules so recurring maintenance checks tutorial
  implementation drift, wet-lab readability, biological teaching depth, and
  Codex-versus-human review sign-off boundaries.
- Kept the Agent Assistant and Agent Interfaces tutorial pinned in the
  in-app `Help -> Tutorials` picker even if catalog discovery falls back to
  markdown scanning.
- Enriched the first generated tutorial batch with v3 per-step CLI snippets,
  expected-result callouts, and prerequisite links.
- Enriched the Gibson generated tutorial batch with v3 per-step CLI snippets,
  expected-result callouts, and prerequisite links.
- Enriched the online generated tutorial batch with v3 per-step CLI snippets,
  expected-result callouts, and prerequisite links to reference preparation.
- Completed generated tutorial-source enrichment so every executable chapter
  now has v3 per-step CLI/expected-result teaching fields.
- Polished generated tutorial rendering with quieter provenance in Help,
  applied-concept wording, earlier parameter explanation, CLI state guidance,
  SVG label fallbacks, and capped tutorial-project progress before final open.
- Surfaced documentation-only guided walkthroughs, including the Agent
  Assistant and Agent Interfaces tutorial, from `File -> Open Tutorial
  Project...` so readers can find them from the tutorial-opening menu as well
  as `Help -> Tutorials`.
- Fixed `File -> Open Tutorial Project... -> Guided walkthroughs` to read all
  `manual/reference` tutorial entries from `docs/tutorial/catalog.json`
  instead of showing only the hard-coded agent tutorial entry.

## 2026-05-17

- Added v3 tutorial-source teaching fields for generated chapters, including
  per-step CLI/expected-outcome rendering, prerequisite links, and online
  local-execution callouts while keeping v2 sources loadable during migration.
- Added a reporter construct handoff tutorial that shows how to generate and
  inspect `gentle.reporter_construct_handoff.v1` from a saved
  promoter-reporter candidate set before running any macro commands.

## 2026-05-16

- Restored shared-shell reachability for the reporter catalog/recommender
  family so `reporters list`, `reporters recommend`, and
  `reporters export-corpus` now work through GUI Shell and
  `gentle_cli shell ...` as documented.

## 2026-05-15

- Regenerated the GUI/CLI/MCP parity matrix from `CapabilityDescriptor`
  surfacing metadata and added a freshness guard plus regeneration script.
- Replaced binary capability adapter exposure with per-adapter surfacing states
  and added `EngineError.cause_chain` preservation across adapter boundaries.
- Made engine-backed missing adapter routes render as parity gaps unless a
  curated not-applicable override supplies a real justification.
- Added `gui-menu` glossary surfacing and GUI menu/palette oracle checks so the
  parity matrix can distinguish first-class GUI affordances from GUI shell reachability.
- Added conservative RNA-read isoform triage TSV export for known-isoform,
  ambiguous, gene-supported/no-call, and off-target/bad-seed read bins without
  calling novel isoforms.
- Added Splicing Expert isoform read-support inspection using saved RNA-read
  mapped-isoform triage counts, with audit/export links back to contributing
  aligned reads.
- Fixed Agent/Routine Assistant hosted-window focus lookup so embedded macOS
  windows are raised by their stable hosted ids instead of stale title layers.
- Added an offline reporter-recommender V1 with a provenance-gated local
  reporter catalog, deterministic constraint ranking, rejected-candidate
  reasons, and JSON/JSONL corpus export for local AI retrieval or training prep.
- Added a read-only reporter construct handoff plan that joins saved
  promoter-reporter candidate reports, the offline luciferase recommender, and
  the existing `allele_paired_promoter_luciferase_reporter` macro without
  creating constructs automatically.

## 2026-05-14

- Made `AlignSequences` accept inline ASCII `SequenceScanTarget` operands for
  stateless pairwise alignment while preserving legacy `query_seq_id` /
  `target_seq_id` workflows.
- Added a protocol-owned capability registry for CLI/MCP/JavaScript/Lua
  discovery and normalized CLI/MCP adapter failures into structured
  `EngineError` payloads.
- Added a short in-tree agent development loop with `scripts/dev-gentle-cli`,
  `gentle_cli doctor --agent`, and a dedicated `docs/agent_dev_loop.md`.
- Hardened MCP capability discovery so `tools/list` carries glossary-backed
  descriptions, input/output schema metadata, mutating/external safety flags,
  and a documented exclusion ledger for shell commands without dedicated tools.
- Added generated tutorial chapters that still need explicit human functional
  confirmation to the tutorial catalog and Help -> Tutorials picker with the
  `generated+checked/human-pending` status.

## 2026-05-13

- Selected the TP73 genome-anchored evidence viewer as the next release aim and
  added the offline proof workflow, public runbook, fixture provenance, and
  generic genome-track detail polish needed for the first smoke path.
- Added a GUI/CLI/MCP parity audit and brought the glossary-backed help catalog
  in sync for implemented agent preflight/model/planning routes plus
  construct-reasoning graph routes.
- Fixed hosted Promoter design foregrounding so DNA-owned auxiliary windows now
  open above their parent sequence window instead of behind it.
- Added a dedicated macOS `egui` viewport investigation pack plus a separate
  source folder for the minimal repro harness.
- Added an optional `--expression-tsv` heatmap overlay to isoform architecture
  SVG exports, keyed by `isoform_id`/`sample_label` values.

## 2026-05-12

- Cleared the completed interim-release block from `docs/roadmap.md` and reset
  the roadmap to choosing the next release aim.

## 2026-05-11

- Revised the GUI egui stack from `0.34.1` to `0.34.2` across `eframe`,
  `egui`, `egui_extras`, and the `gentle-gui` helper crate.
- Added the ClawBio `mode=intents` runtime descriptor surface, trigger-keyword
  generation/drift checks, and a provider-neutral default scope for
  `services handoff`.
- Added `rna-reads show-alignments` for headless batch export of the same
  per-read alignment display payload used by `rna-reads show-alignment` and the
  GUI splicing-expert detail pane.

## 2026-05-10

- Moved sequence file-loading dispatch into `dna_sequence::load_from_file` so
  engine, JS, Lua, and tests no longer depend on `GENtleApp` for parser
  selection.
- Added a TP73 pancreas proof-bundle `audit` handoff to
  `scripts/tp73_pancreas_rna_mapping.sh`, including gene-group snapshot capture
  and expanded evidence-bundle paths for release review.

## 2026-05-09

- Aligned the `docs/release.md` Local Pre-Tag Smoke Checklist with the roadmap
  release gate by adding `cargo check -q` before the release build matrix.
- Split roadmap maintenance into `roadmap.md` for next work, this changelog for
  completed work, and `decisions.md` for durable implementation decisions.
- Added [`maintenance_chore_plan.md`](maintenance_chore_plan.md) to define
  five recurring repository hygiene chores: session close, daily bug scan,
  weekly drift/test/provenance scan, release-gate readiness, and monthly
  decisions/parity review.
- Added `scripts/maintenance_chore.py session-close` as the first runnable
  maintenance chore implementation, covering roadmap size, completed-history
  bullets, invariant links, conflict markers, worktree/artifact warnings, and
  plan-fidelity handoff evidence.
- Polished the session-close runner after external review: conflict-marker
  detection now uses the exact seven-equals Git separator, split-doc existence
  is checked explicitly, and plan fidelity is reported as a manual reminder.
- Added `scripts/maintenance_chore.py drift-scan --base-ref REF` as the first
  weekly drift/test/provenance automation slice, warning when shared
  engine/protocol/shell-contract files change without obvious test evidence in
  the same diff.
- Polished `drift-scan` after external review by narrowing the warning to
  shared-contract code without separate test-file evidence, recognizing plural
  Rust `_tests.rs` files, normalizing rename status display, and documenting
  inline-test and pure protocol-doc limits.
- Added `scripts/maintenance_chore.py release-gate` as the first
  release-readiness automation slice, checking compact roadmap release-gate
  structure, local release-gate links, release-facing document presence, and
  `cargo check` alignment with `docs/release.md`.
- Hardened the release-gate scan after external review so a missing roadmap
  returns a structured failure and titled Markdown links do not produce false
  broken-link findings.
- ClawBio/OpenClaw `gentle-cloning` capabilities replies gained shared
  UI-intent catalog handoff support through `ui_intent_catalog`,
  `ui_intent_catalog_error`, and `kind = ui_intent` suggested actions.
- Stash-pop conflicts around UI-intent roadmap/docs wording were resolved by
  preserving both shared GUI catalog consumption and ClawBio/OpenClaw handoff
  documentation.

## 2026-05-08

- Release planning narrowed pre-release work to TP73 pancreatic Nanopore cDNA
  proof artifacts, release-signoff tests, GUI smoke, and documentation
  alignment.
- Gene-agnostic pancreas RNA screening was routed through
  `scripts/pancreas_gene_rna_screen.sh` for seed-only cohort triage and
  optional retained-read alignment.

## 2026-05-02

- Restriction-site inspection gained pinned Description-panel details plus
  `Copy Summary` and `Copy Detail JSON` actions for protocol notes and agent
  handoff.
- Restriction-site context menus gained pin/copy actions for hovered or
  selected labels without changing the rendering layer.

## 2026-05-01

- Restriction-site hover tooltips began reusing the shared
  `RestrictionSiteExpertView`, including enzyme grouping, cut geometry,
  tooltip lines, and REBASE links.
- `restriction_site_detail` exposed the same restriction-site detail record
  through MCP for non-rendered agent inspection.
- GUI Agent Assistant suggested-command execution and shared plan execution
  reject nested `agents ...` invocations across the full ask/plan/execute
  family.

## 2026-04-28

- RepeatMasker/UCSC `rmsk`-style repeat annotations gained deterministic
  labels and subtype colors across GUI maps, feature-tree grouping/filtering,
  and SVG export.

## 2026-04-21

- Repeat/mobile-element reasoning gained direct Dotplot and RevComp Dotplot
  actions from the DNA-window inspector.

## 2026-04-18

- Construct-reasoning annotation candidates gained accepted/rejected/locked
  review state, shared shell/CLI mutation routes, GUI curation, and JS/Lua/MCP
  parity.
- Accepted or locked construct-reasoning annotation candidates can be written
  back as ordinary sequence features through a shared engine report.
- Construct-reasoning graphs gained portable annotation-candidate summaries so
  long genomic views can show collapsed context instead of raw overlap lists.
- Similarity/repeat/mobile-element reasoning began emitting generated
  repeat-region annotations and operational-risk facts for PCR, mapping,
  nanopore, and cloning review.

## 2026-04-17

- Construct-reasoning overlays were narrowed to annotation-grade and
  decision-linked spans so raw restriction/TFBS evidence no longer floods long
  genomic windows by default.
- Construct-reasoning graphs gained a portable annotation-candidates layer
  shared by the sequence overlay and inspector.

## 2026-04-16

- Adapter/linker restriction-capture reasoning was added to construct
  objectives, GUI summaries, run bundles, shared shell/CLI, JS, Lua, and MCP.

## 2026-04-13

- Variant markers became first-class construct-reasoning evidence with
  promoter/TFBS/CDS/UTR/splice effect hypotheses and first assay-family
  suggestions.
- Routine planning began consuming transcript-aware variant summaries and
  construct-reasoning context for `routines list`, `routines explain`, and
  `routines compare`.

## 2026-04-12

- Construct-reasoning contracts reserved host/helper/growth fields and began
  emitting non-sequence context facts and decisions.
- Host-route restriction/methylation, selection/complementation, helper-backed
  selection, and growth-condition interpretation were added to shared
  construct-reasoning outputs.
- Process run-bundles gained a portable `construct_reasoning` section for
  ClawBio/OpenClaw offline inspection.
- DNA-window inspection gained non-sequence construct-reasoning summaries while
  keeping overlays sequence-only.
- A starter host-profile catalog and GUI browser were added.

## 2026-04-10

- Construct-reasoning overlays gained hover/click inspection, side-panel
  evidence details, and GUI filters without mutating the engine-owned graph.

## 2026-04-09

- Construct-reasoning graph records and metadata storage were introduced for
  deterministic read-only reasoning over existing sequence evidence.
- The DNA window began auto-refreshing a read-only reasoning graph and painting
  selected reasoning spans through a `Reasoning` layer.

## 2026-03-19

- Async BLAST job durability was hardened with persisted job snapshots,
  deterministic restart/reload recovery, cancellation semantics, and
  conformance coverage.
- Prepare-job cancellation and timeout classification became engine-owned and
  deterministic.
- BLAST and related genome routes gained external-binary preflight diagnostics
  for `blastn` and `makeblastdb`.

## 2026-03-04

- Malformed GTF/GFF annotation reporting began summarizing non-fatal parse
  issues with file/line context in prepare/report payloads.

## 2026-03-03

- JS adapter parity tests began comparing shared-shell-backed import-pool,
  REBASE sync, and JASPAR sync outcomes.
- Lua adapter parity tests began comparing import-pool, REBASE sync, and
  JASPAR sync outcomes.
- CLI forwarded-dispatch parity tests began verifying import-pool and resource
  sync routes against shared-shell execution.

## 2026-02-27

- MCP UI-intent parity tests began comparing discovery, prepared-query,
  latest-selection, and open-intent outputs against shared-shell `ui ...`
  execution.

## 2026-02-24

- Shared-shell execution tests began covering local-fixture REBASE and JASPAR
  resource sync without network dependency.

## Undated Historical Baseline Imported From Roadmap

- Shared engine operation/workflow execution exists in `src/engine.rs` with
  adapters for GUI, CLI, shared shell, JS, Lua, Python wrapper, and MCP.
- Build tooling defaults to per-worktree Cargo target directories, while
  release-installer CI avoids stale `target/` caches for tag/manual builds.
- Multi-crate extraction has started around `gentle-protocol`,
  `gentle-engine`, `gentle-render`, `gentle-shell`, and `gentle-gui`, with
  portable contracts and selected render/shell/gui helpers already moved.
- Engine, engine-shell, and GUI module decomposition has begun, including
  extracted tests, helper modules, and navigation-oriented module docs.
- Shared shell and CLI cover capabilities, state summary, genomes, helpers,
  resources, tracks, ladders, candidates, services, protocol cartoons,
  RNA-read routes, CUT&RUN routes, sequencing confirmation, UI intents, and
  many direct rendering/export paths.
- Python integration exists as `integrations/python/gentle_py`, wrapping
  deterministic CLI contracts.
- ClawBio/OpenClaw integration exists as a copy-ready `gentle-cloning` skill
  scaffold with local checkout and Apptainer launchers, example requests,
  reproducibility bundles, PNG-first graphics bundling, lifecycle-aware
  suggested actions, and first-run bootstrap documentation.
- MCP server baseline exposes deterministic tool routes including
  `capabilities`, `state_summary`, guarded `op`/`workflow`, `help`,
  UI-intent tools, prepared-genome helpers, BLAST async tools, and
  restriction-site detail.
- GUI Agent Assistant and typed planner/execution boundaries exist; machine
  callers are expected to prefer typed `agents plan` / `agents execute-plan`
  style contracts over chat-only flows.
- GUI command palette, menus, shell, agent, MCP, and ClawBio discovery now
  consume the shared UI-intent target catalog instead of maintaining separate
  target lists.
- Feature expert views for TFBS, restriction, splicing, isoform panels, and
  related SVG exports are engine-owned and exposed through multiple adapters.
- Candidate-set scoring/filter/set algebra, guide-set operations, practical
  guide filtering, oligo/protocol export, and design-constraint filtering are
  first-class engine operations.
- Reference/helper genome catalog, preparation, extraction, BLAST, anchored
  track import, subscription, and cache cleanup surfaces are implemented across
  engine/shell/CLI/GUI paths.
- Genome-anchor resolution supports deterministic fallback policy controls.
- BigWig/VCF/BED/BLAST genome-track imports and display filters are shared
  engine/display contracts.
- SnapGene `.dna` import is supported through a reusable headless parser crate
  with synthetic fixtures alongside GenBank/EMBL/XML parity fixtures.
- XML import is additive and GenBank-like in semantics, with XML dialect
  rejection/parity tests.
- Process run-bundle export, protocol-cartoon rendering, lab-assistant
  instruction export, routine decision traces, and protocol template export
  have shared record/export baselines.
- Cloning routine catalog, macro templates, macro validation, routine explain
  and compare, Routine Assistant GUI baseline, macro lineage visualization, and
  baseline restriction/Gibson/Golden Gate/Gateway/TOPO/TA/GC/In-Fusion/
  NEBuilder HiFi packs are present.
- Gibson specialist, Gibson preview/apply, arrangement/rack/ladder state,
  rack-profile authoring, label export, fabrication/export, OpenSCAD export,
  and rack simulation JSON paths are present.
- Virtual pool gels, protein gels, protease digest gels, 2D protein gels,
  arrangement-aware gel exports, and text band rows are present.
- Primer design, qPCR assay design, primer specificity assessment, Primer3
  backend baseline, backend preflight, and progress parity exist, with richer
  constraint parity still tracked as future work.
- PCR, advanced PCR, mutagenesis, overlap-extension mutagenesis,
  insertion-primer design, restriction-cloning PCR handoff, transcript-derived
  cDNA assays, and qPCR setup/promotion helpers are present.
- UniProt, Ensembl gene/protein, GenBank, dbSNP, and related projection/import
  paths exist with persisted reports and provenance for several artifact
  families.
- Alternative-splicing interpretation baseline exists with transcript lanes,
  boundaries, event/evidence summaries, primary map read-only mode, and expert
  SVG parity.
- RNA-read interpretation includes seed/preflight workflows, retained-read
  alignment, saved report stores, GUI mapping workspace, CLI/ClawBio examples,
  target-gene cohort summaries/audits, score-density export, and batch mapping
  helpers.
- CUT&RUN support includes dataset status/prepare/project/read interpretation,
  ROI read reports, coverage/export, regulatory-support inspection, and GUI
  inspector baselines.
- Isoform architecture panels, curated TP53/TP73 panel resources, online/offline
  workflows, expert SVG exports, protein/domain lanes, and validation reports
  are present.
- TFBS/JASPAR resources include catalog listing, remote metadata sync,
  deterministic registry benchmarks, single-entry inspection, promoter-window
  summaries, multi-gene promoter views, score tracks, score-track similarity,
  and query resolution.
- Promoter and variant context work includes variant promoter summaries,
  reporter-fragment suggestions, allele materialization, luciferase planning
  examples, and regulatory evidence ledgers.
- Dense rendering controls, adaptive linear DNA letter routing, scroll/zoom
  policy, display visibility, topology, viewport controls, and GUI declutter
  baselines are present.
- Agent recursion guardrails block nested `agents ...` execution directly and
  through macro expansion paths.
- Test-data provenance policy, remote-resource skip policy, source-documentation
  pilot docs, and cargo-doc module documentation goals are established.
- Screenshot artifact support exists historically but remains disabled by
  security policy unless explicit opt-in/approval is restored.
