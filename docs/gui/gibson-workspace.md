### Gibson Workspace

<!-- manual-counterparts:start -->
No direct CLI counterpart: This chapter describes desktop presentation or interaction; no dedicated command reference is paired with it.
<!-- manual-counterparts:end -->

To assemble inserts into a destination, start with
[Plan a Gibson assembly](#plan-a-gibson-assembly). For an existing product,
inspect [fragment origins](#fragment-origins-on-the-product-map) or
[check a primer pair](#check-an-existing-primer-pair-on-the-product).

#### Review two fragments

For two already stored fragments, use **Sequence Tools > Engine operations >
Review two fragments...**. Choose two distinct linear DNA records. Preview
does not create sequences or add a History entry.

- **Direct ligation** compares both orders using the recorded blunt or sticky
  ends. If a circle is allowed, rotationally equivalent circles count once.
  **Create reviewed products** calls the existing `Ligation` operation.
- **Gibson** treats the first record as the linear destination and the second
  as the insert. Choose the insert orientation and preview the existing
  termini plan. The preview reports junction lengths and blocking errors.
  **Apply reviewed Gibson plan** calls the same engine path as the specialist
  below; it creates a simulated linear product and designed primer records.
- **In-Fusion preflight** checks the existing left suffix and right prefix at
  the chosen overlap length, in that order. It uses the same overlap checks
  as the routine preflight and does not run the concatenation template or
  create a product.

Changed inputs require a new review. The workspace does not replace the
specialist for defined openings and multiple inserts, and these simulations
do not establish experimental success.

#### Fragment origins on the product map

Open the assembled product after **Apply Gibson Cloning**. The map shows
the recorded destination pieces, ordered inserts and engineered overlap
windows as a colored strip or ring. Hover the band or expand **Gibson
fragment origins (simulated)** for product and source positions (counted
from 1), source ID, insert orientation and the assembly record ID. A gray
segment retains the recorded product position but its source is missing
or no longer matches the original. Engineered overlaps have their own
color and are not attributed base-for-base to unchanged source DNA.

The map uses the recorded product sequence and topology. If either changes
or the record cannot be validated, it does not draw the old positions.
Use **Gibson fragment origins** in the map context menu to toggle the
display or check an older record. GENtle reports unavailable coordinates
instead of filling them in from annotations or today's source sequences.
The map explains an in-silico assembly, not a measured result.

To compare an unchanged source fragment with its recorded product section,
right-click its colored band and select **Compare source with product**.
You can also select **Compare source** next to its row in the origin list.
The read-only window aligns the two spans in product orientation and labels
their coordinates. A reverse-complemented source has descending source
coordinates. The comparison uses the recorded spans, not a search for a new
placement. If the source is missing, unverified or has different bases, or the product no
longer matches the record, GENtle does not compare the spans. Engineered
overlaps have no unchanged source span to compare. No project sequence,
annotation or history entry is created. This is not a sequencing check.

#### Plan a Gibson assembly

- `Patterns -> Gibson...`
  - opens a dedicated destination-first Gibson specialist window for one or
    more inserts into one destination.
  - sections:
    1. `Destination`
       - choose destination sequence
       - choose `existing termini` or `defined cut/opening`
       - active DNA window pre-fills the destination by default when possible
       - optionally fill left/right cut edges from the active DNA selection
       - suggests biologically meaningful openings from MCS annotations and
         unique restriction sites when the destination already exposes them
       - default view starts with unique cutters named by the MCS annotation
         and marks them as `(MCS)`
       - `Show other unique cutters` reveals single-cutters elsewhere on the
         destination when you want to search beyond the MCS
       - when no MCS is present or no suggestions are found, `Search unique
         cleavage sites` explicitly re-scans all known restriction enzymes and
         reports when none are unique on the current destination
       - `Feature` column shows the overlapping gene when available, otherwise
         another overlapping feature label; MCS-linked rows also show the MCS
         location there
       - suggestion cells use compact wrapped columns so longer feature or
         REBASE text does not force the Gibson window excessively wide
       - shows end geometry (`blunt`, `5' overhang`, `3' overhang`) so sites
         such as `SmaI` can be chosen directly from the specialist
       - specific cutter suggestions show a compact `Cut` summary derived from
         REBASE and fill the actual cleavage window:
         - equal left/right cut edges mean a blunt cutpoint
         - different left/right cut edges mean the two primer-relevant termini
           of a sticky cut
       - `Opening sketch` renders the destination sequence at the exact cut or
         opening and then shows the destination after it has been opened into
         separate left/right arms
       - once preview is available, the same sketch also shows the two resolved
         destination 5' ends with their current Gibson overlap sizes and
         sequences
       - tooltips and quick help explain the difference between MCS-linked
         cutters and other unique cutters outside the annotated MCS
    2. `Inserts`
       - choose one or more insert sequences and orientations
       - insert rows are ordered explicitly in the GUI
       - one insert creates two terminal junctions; each additional insert
         adds one internal Gibson junction
       - current execution guardrail:
         multi-insert Gibson currently requires a defined destination opening;
         `existing_termini` remains the single-fragment handoff path
       - extra insert rows can be added, removed, and reordered directly in
         the specialist
    3. `Design Targets`
       - Gibson-specific overlap bp range
       - when overlap length is derived rather than fixed, GENtle prefers the
         shortest acceptable overlap inside that range
       - minimum overlap Tm
       - priming-segment Tm window
       - priming-segment length window
       - optional `new unique site` REBASE enzyme name:
         request one new unique restriction site on the assembled product by
         mutating one terminal overlap when possible
       - current v1 limit for that unique-site request:
         defined-site, single-insert plans with palindromic cutters
       - dedicated `Tm Model` box repeats the shared assumptions in a visually
         separate section
       - displayed Tm values use the shared Thermo Fisher-style modified
         Allawi/SantaLucia nearest-neighbor model used across GENtle:
         exact-complement duplex assumption, Allawi/SantaLucia 1997
         Watson-Crick table and terminal initiation terms, fixed 215 mM
         effective monovalent salt term, fixed 500 nM primer concentration,
         Thermo Fisher high-fidelity empirical adjustment, no
         mismatch/dangling-end/Mg correction, and fallback to the simple 2/4
         estimate for ambiguous or very short sequences
    4. `Review`
       - `Preview Gibson Plan` stays disabled until the current opening is
         actually defined enough to build a plan; for `defined opening`, that
         means both cut-edge fields must be set (or filled from a cutter
         suggestion / active selection)
       - resolves the ordered Gibson junction chain (`n + 1` junctions for
         `n` inserts)
       - derives one left and one right insert primer per fragment as
         `5' overlap + 3' priming`
       - `Opening sketch` extends into an insert-primer construction view so
         the actual overlap segment and insert-priming segment are both shown
       - `Target review` now separates overlap success from PCR-priming
         success, so it is explicit when the 5' Gibson overlaps already
         resolve cleanly and the remaining blocker is only the 3' gene-
         specific priming window
       - shows blocking errors, warnings, and a mechanism graphic explicitly
         labelled as planned rather than executed chemistry
       - priming-segment failures now explain the best available insert-end
         candidate explicitly, including when the insert terminus is simply too
         short / too low-`Tm` for the requested Gibson primer window
       - when overlap derivation succeeds but PCR priming still fails, the
         review now exposes structured next-step relaxations with one-click
         apply buttons:
         increase max priming length and/or lower the minimum priming `Tm`,
         then rerun the shared preview immediately
       - when a `new unique site` request is present, the review shows whether
         the product already had one unique site or which terminal overlap was
         engineered, including the enzyme name, overlap sequence, motif offset,
         and mutation count
       - visible findings use styled `Tₘ` rendering; the copyable findings box
         keeps plain `Tm` text for reliable copying
       - findings, resolved junctions, primer suggestions, and status text are
         copyable directly from the window
       - the in-window cartoon preview is rasterized from the same resolved
         deterministic SVG payload; when a platform-specific widget issue still
         prevents inline display, the exported SVG plus the textual review
         blocks remain the canonical inspection path
       - preview JSON carries a machine-readable claim boundary: resection,
         annealing, polymerase fill-in and nick sealing are planned mechanism
         steps; the terminal sequence is idealised/computed, and neither the
         graphic nor preview records an experimental observation
       - single-insert previews show both destination-insert junctions
         explicitly instead of collapsing the mechanism to one representative
         overlap
       - multi-insert previews now carry the whole ordered fragment chain
         through the same shared review/export path
       - cartoon panel text now avoids raw nucleotide strings inside the
         panels; the cartoon stays focused on mechanism while sequence details
         remain in the textual review blocks
       - the `Insert primer construction` block now shows both primers
         explicitly, including compact full-sequence plus `5' overlap` and
         `3' priming` parts
       - preview notes repeat the shared Tm-model assumptions so GUI and CLI
         users see the same explanation
    5. `Outputs`
       - shows the exact primer/product nodes the current apply step will
         create
       - `Apply Gibson Cloning` only enables after preview reports no blocking
         errors, then runs one shared engine operation and creates new sequence
         nodes for two primers per insert plus the assembled product
       - if preview is blocked, the status text now repeats the concrete
         blocking reason instead of only reporting an error count, including the
         multi-insert `defined opening` guardrail when applicable
       - in lineage `Graph` view, that apply step is projected as one explicit
         Gibson operation hub between the destination + insert inputs and all
         created outputs
       - in `Containers`, those three Gibson outputs land as separate
         singleton containers rather than one pooled multi-output container,
         matching the expected separate primer/product vials
       - in `Arrangements`, Gibson apply also records one reusable serial lane
         setup comprising the original vector, the ordered insert lane(s), and
         the assembled product, with recommended DNA ladders ready for gel
         export
       - `Cancel` closes the specialist without applying anything and keeps the
         current draft available when the window is reopened
       - the assembled product carries transferred destination/insert features
       - partially consumed destination annotations are trimmed or projected
         when a truthful product-side rewrite is available
       - surviving MCS annotations are revalidated against actual restriction
         sites on the assembled product, including new sites introduced by the
         insert
       - export plan JSON
       - export preview JSON
       - export primer summary
       - export the explicitly labelled mechanism SVG
       - hand off to Routine Assistant when current execution paths can accept it
  - uses the same shared preview command as CLI/shell:
    - `gibson preview PLAN_JSON_OR_@FILE [--output OUTPUT.json]`
  - shared mutating command parity:
    - `gibson apply PLAN_JSON_OR_@FILE`
  - GUI-first testing tutorial:
    - `docs/tutorial/03-05_gibson_specialist_testing_gui.md`
  - deliberately does not embed the generic PCR/qPCR specialist UI

#### Check an existing primer pair on the product

Open the Gibson or ligation product, then right-click its DNA map and select
**Check primer pair on this product...**. Paste the two existing oligos in
their original 5′→3′ orientation and choose **Check exact matches**.

Alternatively, in the Primer Designer's **Primer report preview**, select a
saved pair's rank and click **Check selected pair on a product...**. The dialog
shows the report ID and full saved oligos. Choose a loaded DNA product (which
can differ from the design template), then run **Check exact matches**. Changing
the target clears the previous result. Opening the dialog does not run a check.

Expand the two primer rows to see their exact sites, coordinates and extension
directions. The amplicon list shows the expected size and both site numbers
for every inward-facing pair on this product. Circular coordinates show where
a site or amplicon wraps around the map origin. Two primers can both have
sites without forming a pair; repeated sites may give several candidate sizes.

The check uses the complete oligos. It does not account for mismatches,
nonbinding 5′ tails or experimental PCR conditions. It adds no annotations
or sequences and does not search for off-targets on other sequences.

<!-- manual-page-nav:start -->

---

[GUI Manual](../gui.md) | [Previous: Desired Construct Cartoon](desired-construct-cartoon.md) | [Next: QuikChange-Style Plasmid Mutagenesis](quikchange-mutagenesis-workspace.md)
<!-- manual-page-nav:end -->
