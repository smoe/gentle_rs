## Desired Construct Cartoon

<!-- manual-counterparts:start -->
No direct CLI counterpart: The interactive target editor is available in the GUI. See the [target contract](../protocol.md#desired-construct-intent-contract) for the underlying data.
<!-- manual-counterparts:end -->

Open **Desired Construct Cartoon** from the command palette. This specialist is
an intent editor, not a sequence viewer: add, remove and reorder circular target
components; set orientation and knowledge state; bind existing project sequences;
and inspect live validation plus planning readiness. A collapsible target
preview projects the same draft through a render-only cartoon specification.
Labels remain horizontal, knowledge and choice authority remain distinct, and
known assigned-feature lengths are proportional to one another. Missing lengths
stay schematic. Explicit plasmid infrastructure remains a filled feature; only
explicitly unassigned flanks are compressed into neutral dashed line arcs, with
no claim that they are random or function-free. The terminal segment of an
explicit function group tapers slightly in its reading direction; grouping is
never inferred from adjacency. An explicit TSS uses a larger outside arrow so
the boundary remains legible. Ordinary junction markers are hidden unless a
presentation requests them; biological glyphs such as a TSS must be supplied
explicitly and are never inferred from component names. The window scrolls
within a compact desktop viewport. The initial named presentation profile is
`schematic_default_v1`; it centralizes palette, labels and glyph styling without
entering the saved biological target contract. Later styles may change this
projection without migrating targets or experiment plans.

When you switch from **Semantic requirement** to **Project sequence**, the
editor remembers the text for that component in the current draft. Switch
back to restore it, with or without **Unbind**. Returning to **Project
sequence** starts with no selection. Only the active mode is saved and used
for planning. To save the requirement, switch back before saving. Loading a
target, changing projects or removing the component clears its remembered text.

In **Boundary constraints**, add a rule to an adjacent pair, optionally
set its overlap in bp, edit its note and select user-fixed or planner-flexible
authority. Add again for another rule on the same pair. Reordering
preserves each rule. A displaced flexible rule warns without blocking save;
restore adjacency or explicitly retire a displaced fixed rule before saving. Removing a component lists discarded rules.
The Gibson warnings identify which junctions use the 20 bp default.

For an **Exact sequence** or a selected **Project sequence**, choose
**Dotplot** to compare the component with itself or **Composition** to view
AT content. Hover over the chart for one-based positions or bin values.
The dotplot shows the word length and sampling step. Both views use the
forward source, not the component's orientation in the draft or the whole
target. The interactive input limit is 1 MiB per component.

Click the active preview again to hide it. Changing the source or orientation
clears the preview. Pasted DNA stays inline even if its label matches a project
ID. Inspection creates no records, files, journal entries or undo steps.

**Screen source** checks one fixed component, not the assembled circle or
its junctions. Paste just the `policy` object from an existing
[`negative-design preview` request](../protocol.md#negative-design-preview),
not the target or a previous result. Choose **Run screen**. GENtle takes
the forward source from the component: pasted DNA is linear; a whole
project DNA record keeps its own topology. The screen accepts at most
100,000 unambiguous bases. There is no implicit policy or generated DNA.

The check runs in the background. **Stop waiting** discards the result;
it does not terminate the calculation. Editing the policy, changing the
source or orientation, replacing the project or closing the preview
discards the previous result. Totals include findings omitted by the
report limit. **Copy screen report** copies the full JSON receipt, including
the request and any pasted DNA, to the clipboard. No hits means only that
the supplied checks found none. It neither establishes biological neutrality
nor changes the plan's readiness.

When you first open the editor in a project, GENtle loads the saved
`desired.construct.1` target if present. To open another target, enter its
exact **Target id** and choose **Load saved target**. This replaces the
current draft, including unsaved edits. Typing an ID alone does not give
permission to overwrite an existing target. If a save reports a stale
target, keep any edits you need before loading the current version.

Opening, editing, validation and planning are draft-only and do not alter project
bytes, dirty state, journal or undo history. **Save target contract** persists one
versioned target artifact through the shared engine operation. **Apply executable
Gibson plan** is separate and remains disabled until the exact saved target has
all source bindings and passes the existing Gibson validator. Unknown sequence
is never invented, and a complete-looking cartoon is not evidence that material
exists or that an experiment will succeed.

[Walkthrough: design from a desired construct cartoon](../tutorial/03-12_desired_construct_cartoon.md).

<!-- manual-page-nav:start -->

---

[GUI Manual](../gui.md) | [Previous: Routine Assistant](routine-assistant.md) | [Next: Gibson Workspace](gibson-workspace.md)
<!-- manual-page-nav:end -->
