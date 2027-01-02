# DNA Nanostructure Inspector

<!-- manual-counterparts:start -->
No direct CLI counterpart: The diagram is GUI-only. For the shared report, see [Inspect a DNA nanostructure](../cli.md#inspect-a-dna-nanostructure).
<!-- manual-counterparts:end -->

Open **Patterns → DNA Nanostructure Inspector...** or choose **DNA Nanostructure
Inspector** in the command palette. Both open the same window. Choose a local
scadnano `.sc` file or cadnano-v2 `.json` file to inspect it without changing
the open GENtle project.

The specialist view calls the same `InspectNanostructureDesign` operation as the
GUI Shell, CLI, JavaScript, Lua and MCP routes. It shows:

- one rail per design helix;
- scaffold and staple paths in 5′→3′ domain order;
- crossovers between helices;
- insertion, deletion and open-end/nick markers;
- sequence availability, topology and geometry digests;
- explicit conversion losses, unsupported domains and warnings.

Optionally enable **Preview binding to a project scaffold sequence** and choose
one project sequence explicitly. GENtle never chooses by name or length. Choose
forward or reverse-complement orientation; for a circular sequence also enter
the required zero-based start in the oriented sequence. The same shared
operation then reports exact project identity and checksums, domain-level
matches, ambiguity, contradictions and missing design information. The project
remains unchanged.

After reviewing that exact preview, enter an explicit association ID and tick
the approval control to store it. GENtle repeats the inspection and accepts the
approval only when the current preview checksum is identical. A changed or
missing design/scaffold reference is rejected without project changes. Stored
associations follow Undo and Redo in stable ID order without a refresh; persistence is
undoable and survives save/reopen. The inspector never chooses M13 or another
sequence implicitly, and it does not silently replace an existing ID.

### One approval, three possible answers

Reopen the project and look above the file controls. **Reviewed** describes
a historical decision, not a live check. Compare the approved preview digest
with the stored record digest: the latter also reflects storage history.
Check the listed design path before pressing **Check sources**. The button
reads that file and uses the recorded sequence ID, orientation and offset.
It does not approve, update or replace the stored association.

- **Match:** the engine reproduced the approved preview at check time.
- **Stale:** a difference was established. Even a newline changes the raw
  design identity. This does not imply a different physical structure.
- **Not verifiable:** comparison could not be completed, for example because
  the file or project scaffold was missing. This is not proof of a change.

**Last check** is a point-in-time comparison, not a file monitor. Check again
after editing a source. The view retains only the most recent comparison.
None of these results establishes experimental assembly.

The drawing is a topology view. It is not a molecular rendering or a prediction
of folding, stability, yield, kinetics or safety. A bridge says that a strand
crosses from one designed helix to another; it does not show a relaxed 3D path.
An open circle is a strand end; two adjacent ends at one helix position form a
nick, meaning backbone discontinuity rather than necessarily a missing base or
duplex gap. `+n` and deletion markers change nucleotide count relative to the
helix-offset raster; their screen symbols are not predicted bumps or dents.
These indels are deliberate deviations from the ideal helix lattice: they can
change local helix length and phase, redistribute strain, and bias twist or
curvature. In the tutorial fixture both complementary strands are adjusted
together, so the design adds or omits a base pair rather than introducing a
Watson-Crick mismatch. The inspector records this design intent but does not
predict the relaxed 3D deformation.

## The two-helix tutorial fixture

The repository fixture under
`test_files/fixtures/nanostructures/two_helix/` is deliberately the smallest
interesting test rather than a useful finished device. It contains two helices,
one scaffold, two staples, four crossovers, one insertion, one deletion and an
open scaffold nick. This is enough to teach the notation and detect parser or
conversion errors without hiding them inside a large origami.

Use **Open primer** for the introductory chapter (11.01), then follow the
link to the two-helix walkthrough (11.02).

## Formats and losses

scadnano can retain strand names and assigned sequences used by the fixture.
Its cadnano-v2 export preserves comparable topology and helix placement but not
those names or sequences. The inspector reports those losses rather than
reconstructing plausible-looking values.

The topology digest compares strand routing, including open versus circular
strands. The geometry digest additionally requires comparable positions for
every helix. If positions are unavailable, GENtle reports topology only.

## Current boundary

Design inspection and scaffold-binding preview remain read-only. A separate
explicitly approved operation can persist the reviewed association, including
incomplete evidence and format losses; this is not evidence of physical
assembly or folding. It does not derive staple sequences. GENtle does not yet
provide point-and-click routing, staple-order sheets, or an oxView/oxDNA
export. Those are separate future slices because each adds design decisions
rather than mere presentation.

<!-- manual-page-nav:start -->

---

[GUI Manual](../gui.md) | [Previous: Sequencing Confirmation](sequencing-confirmation.md) | [Next: Promoter Cofactors](promoter-cofactors.md)
<!-- manual-page-nav:end -->

### Compare report snapshots

Inspect a design and choose **Pin reference**. Inspect a second file in the
same window. Compare the source names and assigned sequence counts in the
two columns. The source paths and hashes identify the snapshots. A matching
drawing does not imply matching sequences; unavailable geometry is not a
match. The panel does not monitor files or renew approvals. **Unpin reference**
removes the comparison; **Clear** discards both snapshots.

### Read a historical strand inventory

Expand **Reviewed strand inventory** under a specific approval. This reads its
stored design report, not the file currently open. Inspect completeness and
expand provenance for losses, unsupported features and warnings. **Check
sources** is a separate action. A missing file does not erase the old rows.

In the two-helix scadnano fixture the report contains one scaffold and two
staples (staple-left and staple-right). Assigned means sequence information
in the design, not material in stock or an observed assembly. This view
reuses the strand table; it is not a per-domain resolution report.

### Compare the same design in two formats

Open each [two-helix example](../../test_files/fixtures/nanostructures/two_helix/)
in turn. Compare **Strand inventory** and **Provenance, losses, and unsupported
features**. No scaffold association or approval is needed.

| Report field | two-helix.sc | two-helix.cadnano-v2.json |
| --- | --- | --- |
| Topology and geometry digests | Reference | Both match |
| Source strand names | scaffold, staple-left, staple-right | Unavailable; displayed IDs are not original names |
| Assigned sequences | 3 | 0 |
| Semantic digest | Reference | Different |

The export preserves the paths but not the names or sequence assignments.
Zero assignments means the file supplies none, not that the strands are
absent. Look for both loss codes: `cadnano_v2_strand_names_unavailable` and
`cadnano_v2_sequences_unavailable`. Do not transfer an approval on the
strength of a matching drawing.
