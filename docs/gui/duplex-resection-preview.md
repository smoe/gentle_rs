### 5′-End Resection Preview

<!-- manual-counterparts:start -->
No direct CLI counterpart: The command reference is [Preview Exact 5′-End Resection](../cli.md#preview-exact-5-end-resection).
<!-- manual-counterparts:end -->

Open **Patterns → 5′-End Resection Preview...** and explicitly choose one
loaded linear blunt dsDNA sequence. GENtle never chooses a sequence simply
because it is the only one present.

Enter the exact idealised nucleotide count to remove from the left forward-
strand 5′ end and the right reverse-strand 5′ end. **Preview** invokes the same
read-only engine operation used by CLI, scripts and agents. **Clear** removes
only the displayed report. Changing the sequence, either input field or the
project invalidates the displayed result and its copy actions. Choose
**Preview** again to inspect the new inputs.

The native-scale SVG shows the before and after strand geometry, exposed 3′
regions and source coordinates. It can be copied together with the underlying
JSON report. Stable event, molecule-state, strand and segment identities are
embedded in the report and SVG for later bidirectional navigation. Colours,
labels and screen positions are presentation and are not identity.

This view is an exact sequence-geometry calculation. It does not create a
molecular product or undo checkpoint, execute an exonuclease reaction, claim
homogeneous wet-lab endpoints, or establish annealing and assembly.

<!-- manual-page-nav:start -->

---

[GUI Manual](../gui.md) | [Previous: QuikChange-Style Plasmid Mutagenesis](quikchange-mutagenesis-workspace.md) | [Next: Sequencing Confirmation Workspace](sequencing-confirmation-workspace.md)
<!-- manual-page-nav:end -->
