# Read cadnano honeycomb geometry before reading its file

This lesson deepens the [DNA-origami primer](11-01_dna_origami_primer.md)
and the [two-helix inspection exercise](11-02_two_helix_nanostructure_inspector.md).
It explains why cadnano does not treat every screen position as an equally
plausible crossover site. The goal is to read a design, not to operate the
cadnano editor or to claim that the design will assemble.

## Learning goals

After the lesson you should be able to:

1. distinguish a virtual helix, a physical oligo and a lattice position;
2. explain why rotational helix phase constrains crossovers;
3. recognise the 7-base candidate spacing and 21-base repeat used by the
   idealised cadnano honeycomb model;
4. read the principal cadnano-v2 fields without mistaking array links for a
   relaxed three-dimensional structure;
5. compare cadnano-v2 and scadnano reports while retaining explicit losses.

## Start with the molecule, not the software

B-form DNA makes roughly one helical turn per 10.5 base pairs. A backbone site
therefore rotates around the helix axis as its offset advances. Two duplexes
can be adjacent in cross-section while their candidate backbone sites face
away from one another at a particular offset.

A crossover must satisfy more than proximity in a drawing:

- the two virtual helices must be neighbours in the chosen lattice;
- the relevant backbones must face the shared interface at compatible
  rotational phases;
- strand polarity must permit one physical 5′→3′ backbone to continue;
- the resulting routing, staple lengths and mechanical constraints must still
  be acceptable.

The first three are geometric and topological preconditions. They do not prove
favourable folding, yield or stability.

## Why a honeycomb lattice creates a repeating rule

In a honeycomb arrangement each virtual helix has three neighbour directions,
separated by approximately 120° around its axis. In cadnano's idealised model,
advancing **7 base pairs** rotates the duplex by about two thirds of a turn.
That brings the next neighbour direction into the crossover-facing phase. The
three directions therefore cycle over **7, 14 and 21 base pairs**, and the
orientation pattern repeats after 21 base pairs, or approximately two turns.

```text
offset along a virtual helix:    0       7       14      21
crossover-facing neighbour:     A       B       C       A again
                                \_______ one 21-bp repeat ______/
```

This is the central lesson of cadnano's original Tutorial 1: the honeycomb
cross-section and the path view are two projections of one geometric model.
The software exposes candidate crossover positions derived from that model;
it is not merely snapping arbitrary curves to a grid.

Do not turn the mnemonic into a universal law. Square-lattice and free-form
designs use different geometric assumptions, insertions and deletions alter
local phase, and a relaxed structure can depart from the ideal lattice.

## Read cadnano's two views as coordinate systems

The **slice view** places circles on a cross-sectional lattice. Selecting a
circle creates or selects a **virtual helix**: an intended double-helix axis in
space. The circle is not a nucleotide and its helix number is not a strand ID.

The **path view** unfolds each virtual helix along nucleotide offsets. Forward
and reverse rails represent the two antiparallel strand directions sharing
that axis. Scaffold and staple paths occupy intervals on those rails;
crossovers continue one physical path onto a neighbouring virtual helix.

An **oligo** in cadnano is a complete physical scaffold or staple molecule. A
single oligo may contain several contiguous strand segments because crossovers
carry it between virtual helices. Conversely, many oligos can occupy different
intervals of one virtual helix.

## What cadnano-v2 stores

A cadnano-v2 JSON file stores a dense `vstrands` table. For each virtual helix:

- `num` is the virtual-helix identifier;
- `row` and `col` place it in the lattice cross-section;
- `scaf` and `stap` encode predecessor/successor links at each offset;
- `skip` records deleted positions and `loop` records inserted bases.

Each `scaf` or `stap` entry describes links to the previous and next
helix/offset pair. A sentinel link denotes a physical strand end. These arrays
are routing records, not Cartesian atomic coordinates. Following reciprocal
links reconstructs an oligo; drawing every occupied array cell as a separate
molecule would be wrong.

The two formats in GENtle's fixture also illustrate an exchange boundary:
cadnano-v2 retains the routing, lattice placement and indels, but this export
does not retain the scadnano strand names or assigned sequences. GENtle reports
those losses rather than inventing replacements.

## Inspect the two-helix cadnano fixture

1. Open **Patterns → DNA Nanostructure Inspector...**.
2. Inspect
   `test_files/fixtures/nanostructures/two_helix/two-helix.cadnano-v2.json`.
3. Confirm two virtual helices at cadnano lattice positions `(row 0, col 0)`
   and `(row 1, col 0)`. GENtle normalises these to `[column, row]` before
   computing a comparable geometry digest.
4. Follow the reconstructed scaffold and two staples rather than counting
   occupied array entries as separate molecules.
5. Locate the paired deletion (`skip = -1`) and insertion (`loop = 1`). They
   change nucleotide count and local phase relative to the ideal lattice; the
   markers do not specify the final bend or twist.
6. Inspect `two-helix.sc` and compare the reports. Topology and comparable
   helix placement agree, while names and assigned sequences are available
   only from the scadnano source.

This tiny fixture is deliberately not a textbook 21-bp honeycomb bundle. Its
purpose is to test routing, format parity, explicit indels and loss reporting.
Use the 7/21-bp pattern to understand cadnano's geometric model, not to infer
that every crossover in an arbitrary imported file is mechanically validated.

## A safe reading checklist

Before describing a cadnano design, ask:

1. Which virtual helices are lattice neighbours?
2. Which complete physical oligos are reconstructed from the links?
3. Where are the strand ends, nicks and crossovers?
4. Which crossovers are compatible with the declared lattice and helix phase?
5. Which insertions or deletions intentionally shift local phase?
6. Which names, sequences, modifications or unsupported domains were lost?
7. Is the statement about topology, ideal design geometry, simulated relaxed
   geometry or experimental structure?

GENtle currently answers the routing, inventory, declared-position and loss
questions. It does **not** yet validate lattice-specific crossover windows,
author cadnano designs or predict folding. A future authoring tool should make
candidate crossover phases visible and flag exceptions without silently
rewriting an imported design.

## Source note

The geometric teaching sequence follows the official
[cadnano Tutorial 1](https://www.youtube.com/watch?v=cwj-4Wj6PMc), recorded by
Shawn Douglas in 2008 and published by the cadnano project in 2012 under a
Creative Commons Attribution licence. Its published chapters progress from DNA
model basics through crossover positioning and pattern extension to cadnano
design rules. The current
[cadnano documentation](https://cadnano.readthedocs.io/en/master/tutorial.html)
describes it as the geometric background for building three-dimensional shapes
on a honeycomb lattice. The interface terminology is cross-checked against the
[cadnano scripting documentation](https://cadnano.readthedocs.io/en/master/scripting.html),
which distinguishes physical oligos, strand segments and virtual helices. The
archived cadnano 2.5
[honeycomb lattice implementation](https://github.com/cadnano/cadnano2.5/blob/ce6ff019b88ee7728de947bd86b35861cf57848d/cadnano/fileio/lattice.py)
defines a 21-base step over two turns and a one-third, 7-base sub-step; these
constants ground the numerical mnemonic used above.

Continue with [11.04: Plan a cadnano shape, staples and sequence export](11-04_plan_cadnano_staples_and_export.md)
to follow the dependency chain from Slice selection and scaffold routing to a
reviewable, provenance-bound staple-order handoff.
