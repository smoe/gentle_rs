# QuikChange-Style Plasmid Mutagenesis

<!-- manual-counterparts:start -->
No direct CLI counterpart: The command is already documented by the shared QuikChangeStylePlasmidMutagenesis protocol contract; this chapter describes desktop interaction.
<!-- manual-counterparts:end -->

Open a circular DNA sequence, select one base when convenient, then choose
`Patterns -> Correct SNP by mutagenesis...`. The same specialist is available
as **Correct SNP by mutagenesis** in the command palette.

The specialist uses the stored forward-sequence coordinate system. Its visible
position is 1-based; position 1 is engine coordinate 0 at the circular origin.
A reverse-complement display does not change the stored coordinate or turn the
requested allele into its complement. A single-base selection is prefilled;
otherwise enter the coordinate explicitly.

Choose a different desired A/C/G/T base and inspect the engine-owned defaults
for primer length, target melting temperature, GC range and candidate count.
**Preview (read-only)** calls the pure planner. Opening, editing, previewing,
rendering and closing do not edit the project, create journal entries or change
undo/redo availability.

Read the report warnings and **Scientific nonclaims** under **Read-only
prediction** before reviewing the candidates. These statements are visible
without opening a section. Each estimated Tm, including the best combined
pair for a marker, appears with the report's model and fallback assumptions.
The estimate assumes an exact match to the predicted sequence. The report
does not identify the calculation method for each pair.

The primer list opens by default. Each list shows its row count and the
reporting limit used for that preview. A notice beside a list means the
engine omitted additional rows. The total is unknown. Reaching the limit
alone does not trigger a notice, and silence does not establish completeness.
For each marker you see the best combined pair. If the report returned more
pairs, the panel distinguishes the number returned from the one shown.

The report also shows complementary primers in 5′→3′ orientation, mutation
offset, GC, score, primer warnings, overlapping CDS consequences and any
optional diagnostic restriction-site count changes. DpnI is a separate,
methylation-dependent parental-template-removal protocol card. Its
applicability is unknown unless compatible methylation provenance is available;
DpnI cannot be selected as an ordinary diagnostic-screen enzyme.

The optional **synonymous screening marker** planner compares the requested SNP
alone with one additional synonymous nucleotide substitution. Choose a bounded
enzyme set, distance and candidate limit, then preview. Confident proposals
require one interpretable single-span CDS and a known translation table. Every
candidate shows the exact extra nucleotide, codon/amino-acid proof, parent / SNP
only / combined whole-plasmid site counts and digest fragments, and recomputed
combined-primer metrics. Ambiguous or unsupported CDS contexts and searches with
no useful candidate are labelled explicitly. No candidate is selected
automatically: **Requested SNP only** remains selected until you choose a row,
and selection is reversible before apply.

A diagnostic restriction screen neither performs nor proves the substitution.
Sequencing remains required. The predicted PCR material is nicked circular DNA,
and a materialized sequence is only a sequence-equivalent design.

After **Preview**, a horizontally scrollable molecular cartoon projects the exact engine report. It separates the circular parent and SNP locus, complementary 5′→3′ primers, an optional visually distinct synonymous marker with its codon/amino-acid proof, the predicted nicked circular PCR intermediate, conditional DpnI guidance, diagnostic screening, and sequencing/warning/nonclaim cards. The intermediate is never presented as a verified covalently closed clone.

This is a **process cartoon**: numbered panels and the arrows between them
describe an ordered modeled workflow. The molecule renderer itself remains
topology-aware—the parent and predicted intermediate are circular while the
primer-pair state is linear. This does not make the QuikChange-style operation
valid for a linear template; that operation still requires a circular
whole-plasmid construct. A single locus or construct drawing without modeled
transitions is a separate **situation cartoon**.

![Reviewed VKORC1 rs9923231 QuikChange-style mechanism cartoon](../figures/vkorc1_rs9923231_quikchange_mechanism.png)

This retained documentation figure uses the illustrative VKORC1-luciferase
reporter and previews C>T without applying it. It is not evidence of therapy,
cellular correction, a physical clone or experimental performance.
Its green duplex is the methylated parent, red/blue are the overlapping
primers and their incorporated origins, yellow is the freshly synthesized
extension, and orange is the requested edit. The primers are drawn outside the
green template duplex. Each single-strand gap marks the junction where
plasmid-length extension returns to the 5′ end of its own incorporated primer.
A fragmented dotted green parental circle motivates conditional DpnI
use only when methylation makes the parent a plausible target. The classic
QuikChange-style path assumes standard non-prephosphorylated primers, no
in-vitro ligation and cellular nick repair after transformation; it is not the
separate Q5/KLD mechanism.

**Cartoon targets** use stable semantic identities. Parent and applied-output targets open their real sequence objects. Primer, edit, DpnI, diagnostic, sequencing, warning and nonclaim targets resolve to exact report fields and explicitly say that they are report-scoped rather than persisted sequences. Opening, rendering, scrolling and clicking these targets are read-only.

Only **Create derived sequence** executes
`QuikChangeStylePlasmidMutagenesis`. It preserves the parent, creates one normal
From/To lineage derivation and adds an undo checkpoint. The button requires a
current preview and is disabled after submission until inputs change.

<!-- manual-page-nav:start -->

---

[GUI Manual](../gui.md) | [Previous: Gibson Workspace](gibson-workspace.md) | [Next: 5′-End Resection Preview](duplex-resection-preview.md)
<!-- manual-page-nav:end -->
