## Map interactions

<!-- manual-counterparts:start -->
No direct CLI counterpart: This chapter describes desktop presentation or interaction; no dedicated command reference is paired with it.
<!-- manual-counterparts:end -->

The DNA map supports mouse interactions:

- Hover: highlights/inspects map elements
- Click: selects a feature
- Double-click: creates a sequence selection from the clicked feature or restriction site

### Rotate a circular map

Use **Rotate view** above a circular DNA map to turn it clockwise, or
**Reset rotation** to return to the original orientation. Features, restriction
sites, Gibson fragment origins and the selected region move with the map.
The **Start (1)** marker still marks the first base, wherever it is drawn.
Rotation affects only the open map view. It does not change the sequence,
its coordinates, the saved project or exports.

Use **Map zoom** to enlarge or shrink the ring independently of the sequence
text. **Fit circle** restores the original scale. Features, selections and
hit targets follow the same geometry; zoom does not change base coordinates.

The ring fits the available map pane, including in split view. Restriction
labels occupy separate columns beside the ring. At high density or in a small
pane, GENtle drops positions from labels, shortens grouped names or omits
labels that cannot fit, while keeping cut marks visible. Hover over a label
to see its full names and cut position.
Widen the map pane or choose a more selective enzyme filter to reduce clutter.
The GC-content track draws each bin as an arc on a continuous ring.

### Split the map and sequence text

Turn on **Split map and text** in the DNA toolbar to see both in the same
window. On a wide window the text docks to the right of the map; on a narrow
window it stays below the map. Resize the divider as needed.

Scroll the text or pan and zoom the map independently. Both panes show one
shared base selection. Clicking a feature on the map highlights its bases
in the text; click a base in the forward text row to select it in both panes
without moving the map viewport. The map outlines visible features containing
that base, without choosing one of them for editing. A gap between joined
segments is not part of the feature highlight. Use **Go to selection** if
the base is outside the visible linear map. **Follow map selection** is on by default:
turn it off to keep the current text scroll position even when the map
selection changes.

The split setting, follow option and navigation changes made in split mode
belong to the open window, not the project. Exiting split mode restores the
normal map and text display settings. Very long sequences still respect the
configured sequence-text length limit.

### Select Between Restriction Cuts

Drag from one visible restriction-enzyme label to another. GENtle highlights
the DNA between the two displayed reference-strand cut boundaries, not between
the ends of the recognition motifs. The map shows the length in bp during the
drag, and the viewer reports it after release.

On a ring map, follow the desired arc with the mouse. Dragging past position 1
can select a continuous interval across the origin. Both directions are
supported; the two arcs between the same cuts can have different lengths.
Releasing outside a label or on another label for the same cut leaves the old
selection intact. This gesture does not digest DNA, change the PCR ROI, or
edit the project. Double-clicking an individual restriction site still uses
the existing site selection.

### Unified scroll/zoom policy

Across GUI panes, GENtle uses one interaction policy:

- Default wheel/trackpad scroll pans or scrolls content.
- `Shift + wheel/trackpad` zooms on zoomable canvases.
- `Option` (`Alt`) + drag enables hand-pan mode (`Grab`/`Grabbing` cursor).
- Arrow keys pan the active hovered region.
- `Shift + ArrowUp/ArrowRight` zoom in, `Shift + ArrowDown/ArrowLeft` zoom out
  on zoomable canvases.
- Non-zoom scroll panes (help/table/list areas) support keyboard scrolling with
  `Arrow`, `PageUp/PageDown`, and `Home/End` when hovered and no text field has
  keyboard focus.

### Linear DNA map: zoom and pan (mouse/touchpad)

When the sequence is in linear mode and your pointer is over the map:

- wheel/trackpad scroll pans the map:
  - horizontal motion pans the bp viewport left/right
  - vertical motion pans the rendered map lanes up/down
- `Shift + wheel` zooms around the current cursor position
- `Option + drag` pans the map by hand

Toolbar alternatives (linear mode):

- `-`: zoom out
- `+`: zoom in
- `Fit Seq`: reset to full sequence span and recenter vertically
- `Fit Features`: keep the current subsequence span and recenter the feature lanes vertically
- `Zoom to selection`: fit the complete current selection, including one entered
  by formula outside the visible range
- `Go to selection`: centre the selection at the current zoom level; if the
  selection is wider than the view, use `Zoom to selection` to see all of it
- `Pan` slider: move the current viewport left/right
- Right-side vertical slider (`V pan`) in the map panel: move feature lanes up/down
  directly; `0` applies vertical feature fit for the current subsequence

For a promoter and nearby first-exon region, select the intended coordinates
with `Selection formula`, press `Apply Sel`, then `Zoom to selection`. Numeric
selection formulas use 0-based, end-exclusive boundaries, whereas the `Go`
viewport fields use 1-based inclusive coordinates. For feature-relative
selection, use the intended annotated transcript/TSS rather than treating
`CDS.start` as a transcription start. A negative resolved coordinate means the
requested interval extends outside the loaded sequence: retrieve/extend the
sequence or explicitly choose a smaller interval. GENtle does not silently
truncate that biological request.

### Lineage graph: zoom and pan (mouse/touchpad)

In **Graph** view, open **Legend & controls** to see the symbols and gestures.

- Zoom:
  - `Shift + wheel` over the graph (primary)
  - `Cmd/Ctrl + wheel` also zooms (legacy alias kept for compatibility)
  - use `-`, `+`, the slider or the editable percentage to zoom
  - **1:1** resets zoom to 100%; **Fit** adjusts zoom to the graph area.
    Columns spread across spare horizontal space. A very tall graph may
    still need scrolling at the minimum zoom.
  - **Reset layout** restores default node placement after manual moves
- Pan:
  - scrollbars, wheel, or touchpad scrolling
  - `Option + drag` pans by hand
  - `Space + drag` on empty background remains available as a legacy alias
- Node layout:
  - drag a node with the mouse to reposition it
  - double-click a node to open it (`pool` nodes open pool view)
  - single-click selects a node for visual focus
  - hover shows node details at pointer; pool nodes include pool range and
    auto-selected ladder hints
  - moved positions are persisted in project metadata and restored when the
    project is reopened
  - automatic graph layout uses DAG layering (parents left, children right)
    with crossing-minimizing ordering between layers
- Dense graph readability:
  - **Compact labels** shortens operation labels and fits node names to
    their columns, even in small projects. Hover for details or turn off
    the option to see the full labels.
  - operation transitions are rendered as square glyph nodes between tube nodes
    (Petri-net style), with compact operation symbols inside the square
  - operation squares now use a consistent symbol/color set by operation family
    (for example digest, ligation, PCR, extract, filter)
  - when collapsed groups project multiple hidden operations onto one visible
    transition, the square shows a count symbol (for example `2`) and grouped
    edge text summarizes the merged operation set
  - collapsed group representative nodes display a compact hidden-internals
    badge: total hidden operation count plus top hidden operation-family chips
    (same symbol/color set as transition squares)
  - edge labels are omitted where they would overlap a reserved label or
    symbol. Hover over the operation square for its full name.
- Workspace persistence:
  - changing node positions, zoom, compact labels or the preferred split
    also stores the current scroll position in the project workspace.
    Scrolling or panning alone does not edit the project or mark it unsaved.
  - the lineage page itself is vertically scrollable; oversized graph areas no
    longer hide the containers/arrangements section
  - in both `Table` and `Graph` view, drag the lower edge of the lineage pane
    to resize it against the containers pane

### Compare spans on two DNA maps

Select a range on the first DNA map, then right-click and choose
**Compare DNA map spans...**. Choose the second loaded DNA sequence and
review the two ranges. Positions count from 1, including both endpoints.
On a circular map, an end before the start selects a span across position 1.
The **Reverse complement** checkbox changes the comparison direction, not
the coordinates or sequence in the project.

Use **Global** to compare both complete selected spans or **Local** to look
for their best matching subspans. The two overview bars mark the selected
locations on their own full-length maps. The alignment below shows stored
coordinates, matching letters, differences and gaps; coverage is relative
to the selected spans. A short local match does not establish a match
between the whole sequences. The check is read-only and does not infer a
cloning origin or validate sequencing evidence.

<!-- manual-page-nav:start -->

---

[GUI Manual](../gui.md) | [Previous: Toolbar buttons](toolbar-buttons.md) | [Next: Linear map conventions](linear-map-conventions.md)
<!-- manual-page-nav:end -->
