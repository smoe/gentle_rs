## Main window layout

<!-- manual-counterparts:start -->
Related CLI reference: [Window and Display Intents](../cli/display.md).
These topic links do not imply identical feature coverage across interfaces.
<!-- manual-counterparts:end -->

The main project window holds the project overview, lineage, containers and
arrangements. Opening a sequence gives it a separate DNA window with its own
map, bases and annotation controls. Use the Windows menu to return to an open
view; opening a tool does not create a separate project.

- [Project overview and collections](project-overview-and-collections.md)
- [DNA window panels](dna-window-panels.md)
- [Lineage node actions](lineage-node-actions.md)
- [Physical arrangements and project layout](physical-arrangements-and-project-layout.md)
- [Open windows and focus](open-windows-and-focus.md)

### Bench calculator

Use **Services > Bench calculator...** or the **Bench calculator...** button
in the DNA-window toolbar. Both open the same dialog without copying the
selected sequence. Use it for mass/amount conversion,
mass from molarity and volume, or stock/diluent volumes. Enter a known
molar mass, or select **Estimate molar mass from sequence** and paste
one strand of unmodified DNA or RNA. Choose the molecule type and ends.
For double-stranded DNA, GENtle assumes a complementary second strand
with the same end chemistry. Use a known mass for modified molecules.
Choose **Protein (amino-acid sequence)** for the estimate of one unmodified
chain with free termini. Enter a known molar mass for a modified protein
or a complex.

**Dilution to a target concentration** returns the volumes of stock solution
and diluent to mix. **Dilution from known volumes** goes the other way:
enter both volumes and the stock molarity to get the final volume and
molarity. The calculator assumes the diluent contains none of the solute
and the volumes add.

**Concentration from A260** estimates the original sample's concentration
using a bulk DNA/RNA factor, your supplied molar extinction coefficient,
or a pasted unmodified DNA or RNA oligo. The oligo model estimates the
coefficient for a single unpaired strand, not for a duplex or folded RNA.
Enter the blank-corrected reading and dilution, and check whether the
instrument already normalized the reading to a 1 cm optical path.
Inputs and results have explicit units. The calculator does not change the
project. See the
[calculation examples](../cli/operation-examples.md#bench-calculator).

<!-- manual-page-nav:start -->

---

[GUI Manual](../gui.md) | [Previous: Notes and limitations](notes-and-limitations.md) | [Next: Project Overview And Collections](project-overview-and-collections.md)
<!-- manual-page-nav:end -->
