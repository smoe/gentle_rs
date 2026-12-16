# Plan a cadnano shape, staples and sequence export

This lesson follows the geometric background in
[11.03](11-03_read_cadnano_honeycomb_geometry.md). It turns the chapter order
of the official cadnano Tutorial 2 into a current, tool-independent design
checklist. The 2008 recording demonstrates cadnano1; button positions and some
gestures differ in later cadnano releases. The molecular decisions remain more
important than reproducing the historical clicks.

## Learning goals

After the lesson you should be able to:

1. separate cross-section selection from strand routing;
2. route and audit one continuous scaffold before deriving staples;
3. explain why staple nicks, lengths and crossovers are design decisions;
4. distinguish assigning a scaffold sequence from deriving staple sequences;
5. treat an exported staple CSV as a reviewable ordering handoff, not proof of
   folding or an instruction to place an order automatically.

## The workflow shown by cadnano Tutorial 2

The video's published chapters progress through interface orientation, Slice
panel selection, scaffold routing, crossover installation, staple editing,
sequence generation, grouping/ordering and export. That order is useful because
each downstream artifact depends on the decisions before it.

### 1. Choose virtual helices in cross-section

The Slice panel establishes which virtual helices exist and which are lattice
neighbours. Selecting six circles does not create six DNA molecules. It creates
six intended duplex axes on which physical scaffold and staple strands can
later be routed.

Record the lattice type, row/column positions, intended dimensions and any
deliberate departures from the ideal lattice. A pretty cross-section without a
routing plan is not yet a molecular design.

### 2. Route the scaffold as one physical backbone

Draw occupied scaffold intervals in the Path view, then install crossovers that
continue the same 5′→3′ molecule between neighbouring helices. Audit the entire
route rather than checking each crossover in isolation:

- does every intended duplex region receive scaffold?
- is the scaffold one continuous linear or circular oligo as intended?
- where are its physical ends or deliberate nick?
- does its nucleotide count fit the chosen scaffold sequence?
- are crossovers compatible with neighbour direction, polarity and phase?

A screen path can be topologically continuous yet mechanically strained. The
routing audit is necessary, not sufficient, evidence for a viable design.

### 3. Add and edit staples deliberately

Staples provide the complementary path and tie scaffold regions together.
Software may create an initial staple layout, but the designer still chooses
where individual synthesised oligos begin and end. Breaking or joining a staple
changes physical molecules, not merely the appearance of a line.

Review at least:

- staple length and the lengths of its individual binding domains;
- crossover placement and the number of helices visited;
- nick placement relative to mechanically loaded or functional regions;
- unwanted circular staples, which have no 5′/3′ ends for ordinary synthesis;
- planned extensions, modifications and attachment handles;
- repeated or complementary sequence features that could promote off-target
  pairing.

Current cadnano 2.5 explicitly refuses staple export when circular staple
oligos remain and asks the user to introduce 5′ and 3′ ends. That is a useful
general rule: every exported order row must correspond to a defined physical
oligo.

### 4. Assign the scaffold sequence, then derive staples

Routing determines which scaffold bases face each staple domain. Assigning an
exact scaffold sequence therefore enables complementary staple sequences to be
derived. The operations are not interchangeable:

1. bind a named, exact scaffold sequence to the routed scaffold;
2. verify length, circularity and starting/register assumptions;
3. derive each staple in its physical 5′→3′ domain order;
4. rederive and review affected staples after any routing, crossover, indel or
   scaffold-register change.

Colour is useful for visual grouping, but it is not sequence identity,
purification chemistry or evidence that two strands belong in one order pool.
Likewise, a displayed complementary sequence does not establish acceptable
melting behaviour, uniqueness or assembly yield.

### 5. Review the export as a bill of materials

The video's final stages group staples and export sequences. In cadnano 2.5,
the sequence export is a CSV assembled from physical oligos and includes fields
such as start, end, colour, 5′ modification, sequence, 3′ modification and an
abstract-sequence field. A vendor order may require a different schema.

Before ordering, preserve and inspect:

- a stable design identifier and source-file digest;
- one unambiguous oligo name per row;
- sequence written 5′→3′ and expected nucleotide length;
- terminal/internal modifications with vendor-compatible notation;
- scale and purification requirements;
- plate, well and group assignments, if used;
- duplicate sequences, missing sequences and unexpected circular strands;
- the scaffold product and every separately supplied non-staple component;
- the exact design revision from which the table was derived.

Export is not approval. A human must review the design purpose, synthesis
constraints, budget and experimental plan before an external order is placed.
Software or an AI may prepare and validate a draft table, but it must not infer
missing chemistry or submit an order without explicit authorisation.

## Apply the checklist to GENtle's fixture

Inspect `two-helix.sc` in the DNA Nanostructure Inspector and answer:

1. Which strand is the 64-nt scaffold, and where are its two physical ends?
2. Which two 32-nt staples would become order rows?
3. Which domains and crossovers determine each staple's 5′→3′ sequence order?
4. Which paired insertion and deletion change the length accounting?
5. Are names and assigned sequences present in this source?

Then inspect `two-helix.cadnano-v2.json`. Its routing and indels remain
comparable, but the export has lost strand names and assigned sequences. The
correct conclusion is **not** to fabricate an order sheet from the cadnano-v2
report. Return to a sequence-bearing source or explicitly bind and verify a
scaffold before deriving a new, provenance-bound staple table.

GENtle currently stops at this read-only comparison. Scaffold binding, staple
derivation, synthesis checks and an order-sheet preview remain roadmap work.
Their safe order is the same one taught here: bind source and routing first,
derive second, review the complete bill of materials, and require separate
confirmation for any external order.

## Source note

The workflow follows the official
[cadnano Tutorial 2](https://www.youtube.com/watch?v=EabqNaYAI7o), published by
the cadnano project in 2012 under a Creative Commons Attribution licence. Its
published chapters cover interface/navigation, Slice panel selection, scaffold
routing, crossovers, staple editing, sequence generation, grouping/ordering and
export. The current
[cadnano documentation](https://cadnano.readthedocs.io/en/master/tutorial.html)
identifies it as the original start-to-finish design and staple-export lesson.
Current export semantics are cross-checked against the cadnano 2.5
[main-window export guard](https://github.com/cadnano/cadnano2.5/blob/ce6ff019b88ee7728de947bd86b35861cf57848d/cadnano/views/cnmainwindow.py)
and
[oligo CSV construction](https://github.com/cadnano/cadnano2.5/blob/ce6ff019b88ee7728de947bd86b35861cf57848d/cadnano/part/nucleicacidpart.py).

Continue with [11.05: Choose a DNA nanostructure recipe from shape to
function](11-05_choose_nanostructure_recipe.md) before treating a routed shape
as a functional tool.
