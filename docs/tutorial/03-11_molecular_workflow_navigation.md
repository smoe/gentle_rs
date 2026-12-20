# Follow a PCR Cartoon Through the Workflow to the Project Record

**03.11 | Offline | About 10 minutes | No experiment or new design**

Imagine someone points to the blue end of a PCR cartoon and asks, "Which
primer is that, and did we run this step?" You can answer the first question
by following a link. The second requires a different kind of evidence.

| View | Question it can answer |
| --- | --- |
| PCR mechanism | Which drawn strand or segment am I looking at? |
| Molecular Workflow | Which planned step uses this input, and what would it produce? |
| Project graph and Operation History | Which records exist, and what did this GENtle session actually record? |

## Open the example

1. Extract the [two-handoff project](inputs/molecular-workflow.zip) into a
   temporary folder. In a checkout the ZIP is under `docs/tutorial/inputs/`.
2. Use **File > Open Project...** to open `baseline.gentle.json` from that
   folder. Use the **Graph** tab, not **Open Sequence...**. Expect 14
   sequences, 6 analyses and 8 containers.
3. Right-click **Synthetic test template** (`tpl`) and choose **Open related
   Molecular Workflow**. The two choices both say `product.template`. This
   name identifies a role *within* a workflow, not a unique project record.
   Choose the report containing `restriction_directed_copy` (ending
   `49353b3c9a221147`). In a small window, expand **Nodes & details** to see
   the handoff ID and node buttons. Check the handoff above the diagram.

The two reports use the same template on purpose. If only one option appears,
check that you clicked the shared template rather than a derived record.
Use **Diagram zoom** or scroll the diagrams independently. The text buttons
let you select a box even if it is outside the visible area.

## Start with the picture

1. Choose **Tailed PCR**, then **tailed primer layout** in the **Selection
   inspector** below the diagrams. If the schematic is hidden after another
   selection, use **Clear selection** to browse it again.
2. In **PCR mechanism**, click the short blue primer at the bottom of the
   middle drawing. Expect **Extended reverse primer** in the workflow and
   `product.reverse_primer` in the inspector. Click the **top** strand at
   that same blue site. Does the workflow select another primer?
3. Repeat at the red site. Check your interpretation against this table.

| Site in this drawing | Top strand | Bottom strand | Selected input |
| --- | --- | --- | --- |
| Blue | Complementary | Similar | Extended reverse primer |
| Red | Similar | Complementary | Extended forward primer |

The primer stays the same when you change strands. What changes is the
relationship to the strand you clicked. The colors and lengths are schematic:
do not read a base position from the picture. If a tooltip says **Part of**,
the link is to the containing molecule, not a separately recorded segment.

The blue outline in the **project** is a link highlight, not a change to the
target of your next command. Use **Show sequence record** if you actually want
to select the linked row. Press **Escape** with Molecular Workflow active to
clear the diagram selection without deleting anything.

## Now start with the plan

Select **Ligation**. Trace the arrows *backwards* to the two incoming boxes:

| Input to the join | Where its branch leads back |
| --- | --- |
| Selected insert fragment | Digest insert amplicon, then Tailed amplicon, then Tailed PCR |
| Selected vector backbone | Digest destination vector, then Destination vector |

Try **Selected insert fragment**, then **Ligation**, then **Back** and
**Forward**. These buttons revisit selections; they do not undo or repeat
operations. The two branches share a join, not a requirement that every box
on the top branch must run before the bottom branch.

Choose either digest. **Mechanism unavailable** is the expected answer in
this example. There is a planned operation, but no linked drawing of that
step. A PCR illustration left over from the previous selection would be
misleading. Return to **Tailed PCR** to recover the linked schematic.

## Check the evidence

- **Show owning operation** asks for the operation that recorded this
  handoff (`op-6`), not an execution of the selected planned step. A newly
  opened project may have no corresponding entry in this session's journal.
  An unavailable entry is not permission to invent one.
- **Show handoff in project plan** selects the handoff. Revisit the shared
  template and choose the other report (ending `61eed9796a319e87`). Its
  owner is `op-4`. The same local box names now refer to the other report.
- **Open exact report in PCR Designer** takes you to the saved preview.
  Scroll to **Saved handoff preview**, check the report ID and, optionally,
  use **Copy cloning graph SVG**. Do not create another handoff. Close the
  Designer and the template window without editing. In this freshly opened
  project, expect no unsaved marker (`*`) and **Undo 0 / Redo 0**. Following
  a link is not a project edit.

**Exit question:** Does **Planned clone sequence** prove that ligation
happened? No. The workflow describes an idealised result. A saved report,
a recorded software operation and an observed laboratory result are three
different things.

## About this example

The ZIP contains only a frozen, synthetic GENtle project. It came from the
offline navigation check on `99676f94`, before GUI use. It uses the directed
pair example from [the engine regression](../../src/engine/tests.rs#L9622)
with two report names, `restriction_directed` and `restriction_directed_copy`.
Use the archived file to reproduce the IDs; a newly created project can have
different IDs. The checkout test checks the saved links, not mouse behavior.

Archive SHA-256: `038cc956feb84d4dafca558ab0c76961453a9136f9419057c417ef4f3db290e1`.

[Tutorial index](README.md) | [PCR Designer manual](../gui/primer-qpcr-and-sequence-specific-rt-design.md)
