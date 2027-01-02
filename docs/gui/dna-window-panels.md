### DNA Window Panels

<!-- manual-counterparts:start -->
Related CLI reference: [Window and Display Intents](../cli/display.md).
These topic links do not imply identical feature coverage across interfaces.
<!-- manual-counterparts:end -->

A DNA window is split into two visual areas:

- DNA map panel: graphical map (circular or linear)
- Sequence panel: text-oriented sequence rows

Both panels can be shown/hidden from the toolbar.
- On macOS-hosted windows, the sequence-text toggle now keeps a stable
  bottom-panel layout slot even while hidden/auto-hidden, reducing repaint
  churn and transient relayout artifacts when switching the text panel on/off.
- Hovering a visible restriction-site label or tick shows a compact shared
  restriction-site tooltip with enzyme/site count, recognition span, cut
  geometry, caret-marked top/bottom cut positions, and REBASE/note metadata
  when available; clicking the same site still opens the richer description
  panel expert view and the hover reminds users that click pins the details.
  The same presentation-ready lines are serialized as
  `tooltip_lines[]` by `inspect-feature-expert ... restriction ...` for
  scripts and external tools.
- **Display > Kozak context at CDS starts** adds a teal context span and a
  start tick to the linear or circular **Standard map**. It is off by default
  and changes only the current window, not the sequence, annotations, or
  project history. The span shows up to six preceding local DNA bases and
  up to four coding bases on the annotated strand. It stops at sequence
  edges (including the circular origin) and at the end of the first CDS
  segment. Only exact CDS entries with a contiguous `ATG` are marked; partial,
  nonzero-phase, split-codon, or otherwise unresolved starts are omitted.
  This is local DNA context, not a scan for new starts, a reconstruction of
  spliced RNA, or a score for translation initiation.

#### Synonymous restriction-site preview

The DNA window's **Sequence tools > Engine operations > Synonymous
restriction-site engineering** panel is read-only. The sequence-specific
fields start blank. The panel explains missing inputs or invalid bounds
beside the disabled search button. The CDS start is zero-based and the end
is exclusive. Changing an input or starting another search clears the old
report, even if the new search fails.

Read the result heading before interpreting a position:

- **Create:** there is a new motif start in the modified CDS. The position
  refers to the first new match, not one already present in the original.
- **Destroy:** at least one original motif existed and none remains in the
  modified CDS. The position refers to the first removed match.

Motif starts are zero-based in the **full sequence**. Base and codon indices
on each edit line are zero-based **within the CDS**. GENtle checks that the
final CDS translates to the same declared protein.

A limit warning means the results may be incomplete, even with hits. The
panel displays at most five candidates and reports how many more were returned.
The search uses literal forward-strand motif checks, not a codon-usage
assessment. To also compare the original and a selected candidate, see
[virtual digest comparison](serial-gel-ladder-view.md#compare-a-synonymous-restriction-candidate).
Neither result is experimental evidence. See the
[report contract](../protocol.md#synonymous-restriction-report-prototype).

### Sequence tools

Check which sequence is active before choosing an engine operation or running
a shell command. Scroll within **Sequence Tools** for the operation controls
and their output. From the engine tools you can
[suggest catalog annotations](feature-tree-and-selection.md#suggest-catalog-annotations),
[inspect saved primers](toolbar-buttons.md#primer-inventory) or
[preview a primer library](toolbar-buttons.md#primer-library).

### Operation failed

Read the error before choosing **Close**. Check the sequence, selection and
required inputs named in the message. Closing the message dismisses it; it
does not retry the operation. Correct the inputs in the originating tool
before running it again.

<!-- manual-page-nav:start -->

---

[GUI Manual](../gui.md) | [Previous: Loading and creating sequences](loading-and-creating-sequences.md) | [Next: Strand Placement](strand-placement.md)
<!-- manual-page-nav:end -->
