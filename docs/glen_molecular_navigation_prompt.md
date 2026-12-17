# Glen: Link the project graph, molecular workflow and mechanism cartoon

Implement read-only, two-way navigation between three views of the same
project. Start with one saved restriction-cloning handoff. Use the existing
[operation/product graph](cloning_routine_catalog_plan.md#operationproduct-composition-and-graphics)
on main (reference: `44da5df9`), not a new workflow executor.

## What the user should be able to do

1. In **Vials and Operations** (project lineage), select a handoff, operation
   or bound product. Open **Molecular Workflow** with that instance in view.
   Keep the PCR Designer as a specialist editor: add **Show in project plan**
   to its saved handoff and a route back to that exact report.
2. Select a workflow step or product. In **Mechanism**, reveal and highlight
   its cartoon events, strands and bound regions. Keep matching segments
   consistently coloured, label similarity versus complementarity, and use
   a separate selection outline. Preserve selection when switching views.
3. Click an event, strand or segment to return to the corresponding workflow
   node and reveal its project records, including input/output vials where
   explicitly bound. Support multiple panels per operation and multiple
   inputs per panel. Highlight all matches; offer a chooser when ambiguous.

## Implementation boundaries

- Use the saved `workflow_hints.operation_product_graph` in
  `src/engine/ops/operation_handlers.rs`. Cover tailed PCR, the independent
  vector and insert preparation branches, and their join at planned ligation.
  Keep the graph navigable at readable scale in its own project view, not
  just the PCR Designer thumbnail.
- Define one portable, validated mapping in the shared engine/protocol.
  Scope node IDs by handoff and graph; bind actual lineage run/operation
  IDs and material records only where supported. Address cartoon targets
  by instance, event, molecule and optional feature/strand range. Resolve
  both directions from the same mapping. Never match by label, colour,
  sequence equality, screen position or last preview. Keep selection UI-only.
- Reuse `crates/gentle-protocol/src/molecular_workflow.rs` and the renderers
  in `crates/gentle-render/src/{molecular_workflow,protocol_cartoon}.rs`.
  Use the same identities for hit testing and exported SVG. The built-in
  tailed-PCR illustration has example lengths, not project measurements.
  Clearly distinguish a schematic from a bound region.
- A recorded handoff is not an executed PCR. For planned steps, return to
  the owning handoff, not a fictional operation or vial. Keep computed
  previews, planned products and physical evidence distinct. Show unavailable
  links for missing, stale or legacy data. Never run a step on navigation.
  Defer other recipes, scheduling and unrelated editor changes.

## Acceptance and handoff

- Start with the synthetic directed-pair case in `src/engine/tests.rs`.
  Use two handoffs sharing a template and local node names. Round-trip the
  first PCR through all three views after opening the second. Test both
  branches, the shared join, ambiguous links and missing references.
- Verify selection after scrolling and resizing, and resolve the same IDs
  after reopening the project. Navigation must not change project data,
  dirty state, Undo/Redo or the operation journal.
- Check the rendered result, not just XML: independently scroll both axes,
  avoid overlapping edge labels and show both ends without truncation
  (insert EcoRI to HindIII, backbone HindIII to EcoRI). Compare GUI and SVG.
- Update relevant docs and add focused regressions. Report the exact SHA,
  tests, native platform and any unverified checks. Return a reviewable
  branch; do not merge or push to upstream main.
