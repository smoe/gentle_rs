### Project Overview And Collections

<!-- manual-counterparts:start -->
Related CLI reference: [Collections](../cli/collections.md).
These topic links do not imply identical feature coverage across interfaces.
<!-- manual-counterparts:end -->

The selector at the top left of the main window shows the current view.
Choose **Graph** or **Table** there. You can also right-click the empty graph
background and choose **Table**.

Click the **project name** or the pencil beside it, or choose **File → Rename
Project...**. Type over the selected name and press **Enter** or click **Apply**.
**Esc** or **Cancel** discards the edit. Save the project to keep the new name.
An existing project file keeps its filename and location.

Hover over the name to see the full title, the path of a saved project and
the menu shortcuts for renaming and [changing language or graphics
settings](configuration-window.md).

- `Table`: tabular lineage view with per-sequence actions
- `Graph`: node/edge lineage visualization; this is the default for fresh
  projects and sessions without a saved lineage workspace preference.
  In an empty graph, click **Open Sequence...** to load one or more sequence
  files into this project for editing. Below the button, the File menu paths
  show how to open a saved project or start a tutorial.
- the project header shows counts for sequences, pools, analyses, containers
  and arrangements. On smaller windows, open **Overview** for those counts.
  Click a nonzero count to focus the corresponding area:
  - sequence/pool/analysis counts focus the lineage graph/table area
  - container and arrangement counts bring back the lower panels and enlarge
    the relevant section
- **Hide panels** gives the whole working area to the current view. **Show
  panels** restores the split. Empty lower panels take no space. On narrow
  windows, these controls and **Node groups** are in **Overview**.
- analysis artifacts (dotplots, flexibility tracks, persisted primer/qPCR
  design reports, persisted transcript-native protein-derivation reports,
  persisted UniProt genome projections, and
  sequencing-confirmation reports) appear in lineage as dedicated analysis
  nodes linked to their source sequences
- SVG export operations (sequence, dotplot, feature-expert/splicing, gel) are
  also materialized as lineage analysis nodes, linked by operation edges for
  provenance/script parity
- `Containers`: container list with kind/member-count, contents mode, open
  actions, per-container gel export, and pool-artifact export for declared
  exhaustive containers
- the container table keeps its headings in view as you scroll. Hover over a
  shortened container or representative ID to read the full identifier.
  Open the current **Contents** value to change the mode:
  - `Declared only`: the listed members are intended to be the full known contents of a clean vial/tube
  - `Known subset`: the listed members are known/measured constituents of a more complex sample that may also contain unlisted material
- `Arrangements`: ordered layouts across containers, with arrangement-level
  gel preview/export for `Serial` layouts and linked physical rack drafts for
  serial or plate layouts. `Plate` rows keep gel actions disabled with the
  shared engine explanation that only serial arrangements can render gels.
- Rack placement is a linked physical layer on top of arrangements, not a replacement for them:
  - arrangements keep the semantic sample order
  - racks/plates keep the physical A1-slot placement

### Rename project

Click the project name in the main window, edit the name and confirm to
change the display name. This does not rename the file on disk. Use **Save
As** to choose a different file.

### Unsaved changes

Before continuing, choose **Save** to write the current project, **Don't Save**
to continue without saving the edits, or **Cancel** to return to the project.
Opening Help does not confirm the pending action.

<!-- manual-page-nav:start -->

---

[GUI Manual](../gui.md) | [Previous: Main window layout](main-window-layout.md) | [Next: Physical Arrangements And Project Layout](physical-arrangements-and-project-layout.md)
<!-- manual-page-nav:end -->
