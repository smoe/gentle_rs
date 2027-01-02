# Two routes, one target — a reading exercise

**What can we actually infer about the history of a finished product from the product itself?**

Open the two GENtle teaching cartoons at the same insert count. Cover the
titles and middle panels. Can you distinguish the rings? Now uncover the
middle panels. For Gibson, look for the repeated X that appears once in the
combined view. For Golden Gate, open the close-up first. Cover the bottom panel.
Follow the coloured letters through the two cuts on each duplex.
The grey regions bearing the recognition sites leave. Which strand
projects on each side? Read down the columns, not left to right on both
strands: their polarities are opposite. Uncover the comparison. Changing
one base breaks a pair even though both ends still have the same length.
The bottom example is a pairing diagram, not a ligated molecule.
The blue backbone V is present from the start. Grey on the starting vector
marks the replaced section. The coloured numbers identify the intended
inserts, not the order of laboratory operations.

The target is deliberately identical. An intended map alone cannot identify
the route, prove that a reaction occurred or demonstrate its success. For a
documented route, consult project history; for an observed outcome, seek
independent measurements.

## Generate the comparison

From the repository root, using the headless Rust renderer:
```sh
cargo run --locked -q -p gentle-render --example assembly_story -- golden-gate-closeup > closeup.svg
cargo run --locked -q -p gentle-render --example assembly_story -- gibson 3 > gibson.svg
cargo run --locked -q -p gentle-render --example assembly_story -- golden-gate 3 > golden-gate.svg
```

The count is **inserts in addition to one vector**, not the total number
of DNA pieces. For one vector and one insert use 1. For N inserts use
pages 1 through ceil(N/6), passing the page number after the count.
Numbers follow clockwise order; successive pages highlight the next
group in the same ring. The middle panel magnifies the transition to
the first insert shown on that page. Other regions of the ring are
muted. Narrow segments eventually become visually indistinguishable;
the tile numbers and page ranges are the index, not arc widths.

These are native gentle-render SVGs with a didactic, illustrative layout.
They are **not** populated from an engine assembly plan. The fixed letters are illustrative; no project sequences,
compatibility checks, inferred order, execution records, or GUI integration.
The existing fixed protocol templates and their snapshots remain untouched.
