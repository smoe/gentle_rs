# Understand a two-helix DNA nanostructure

New to DNA origami? Read
[11.01: DNA origami: from scaffold and staples to a designed structure](11-01_dna_origami_primer.md)
first. It explains the vocabulary and why each design element is used.

This tutorial is for a molecular biologist who has not designed DNA
nanostructures before. It uses a deliberately small synthetic file to explain
the notation, not to advertise the file as a useful finished object.

## Learning goals

After the walkthrough you should be able to:

1. distinguish a **design helix** from a DNA strand;
2. follow scaffold and staple domains in 5′→3′ order;
3. recognise crossovers, a nick, an insertion and a deletion;
4. explain what GENtle knows from the file and what it does not know;
5. choose among broad design recipes before asking software or an AI to route
   strands;
6. identify the points where human intent or experimental evidence is still
   required.

## First: what could a DNA nanostructure be good for?

DNA base pairing can be used as an addressable construction material. Published
work uses designed assemblies as, for example, spatial organisers, molecular
rulers, calibration objects, biosensor components and research prototypes for
presenting or carrying other molecules. A design file alone does not establish
that any particular application works. Function depends on sequence, geometry,
buffer, temperature, preparation, purification and measurement.

Our two-helix fixture has **no claimed application**. Think of it as the
nanostructure equivalent of a two-exon parser fixture: small enough to inspect
by eye, complicated enough to exercise the important links.

## How difficult is this?

There are several different difficulties which are easy to conflate:

| Task | Two-helix fixture | A useful larger structure |
|---|---|---|
| Draw a topology | small and teachable | hundreds to thousands of routing decisions |
| Assign compatible sequences | already supplied in the `.sc` fixture | constraint-heavy; unwanted complementarity and synthesis rules matter |
| Obtain a plausible 3D starting model | schematic only | conversion and relaxation are normally needed |
| Predict assembly | not attempted | model-dependent and still not experimental proof |
| Assemble and validate | not demonstrated | protocol, purification and measurements are indispensable |

Creating this tiny file in a design program is not especially difficult for an
experienced user. Creating a robust functional structure can be a substantial
engineering project. More nucleotides do not merely mean more typing; they add
routing, strain, sequence, synthesis and validation choices.

## Open the fixture

1. Start GENtle from this source checkout.
2. Choose **Patterns → DNA Nanostructure Inspector...**.
3. Choose
   `test_files/fixtures/nanostructures/two_helix/two-helix.sc`.
4. Leave the format at **auto-detect** and select **Inspect**.

The same read-only operation can be replayed without the GUI:

```sh
gentle_cli nanostructures inspect \
  test_files/fixtures/nanostructures/two_helix/two-helix.sc
```

No sequence or project object is created. The result is a portable
`gentle.nanostructure_design.v1` report.

## Read the picture from the rails outward

### 1. Rails are helices, not molecules

The two horizontal rails labelled `H0` and `H1` are coordinate systems for two
intended double-helical regions. A rail does not mean that one continuous DNA
molecule occupies the whole line.

### 2. Coloured paths are molecules

The blue path is the long **scaffold**. Orange and green paths are shorter
**staples**. Each path is ordered 5′→3′. Open circles mark physical strand ends;
the blue open endpoints therefore expose the scaffold nick rather than closing
it into a ring.

A nick is a missing covalent bond in one sugar-phosphate backbone, not
necessarily a missing nucleotide or an open gap in the duplex. Adjacent bases
may remain paired to their partners and stacked across the nick. The design
therefore establishes strand continuity and endpoints, but not how strongly the
helix frays, bends or remains assembled under a chosen condition.

In this fixture the two scaffold ends meet at helix 1, offset 16. The left and
right staples are also separate molecules whose ends meet at that boundary.
Crossovers connect the surrounding domains into one network; they do not prove
that the nicked region is stable.

### 3. Bridges are crossovers

When one coloured path leaves one rail and continues on the other, the same
strand crosses between intended helices. Four such transitions are present in
the fixture. Their wide screen-space bridges improve readability; they are not
relaxed molecular trajectories or measured distances.

### 4. Local length adjustments are not new strands

An insertion or deletion is counted relative to the abstract helix-offset
raster; it is not a genomic variant or accidental DNA damage. A `+1` means one
extra nucleotide within the same coordinate span. A `−1` means that one design
offset contributes no nucleotide. This is normally a deliberate mismatch to
the ideal lattice: designers use indels to change local helix length and phase,
redistribute torsional or bending strain, and thereby bias the relaxed structure
towards a twist or curvature.

The fixture places the `+1` on both complementary strands of helix 1 at offset
6, so that span contains one additional paired position. Similarly, it places
the `−1` on both complementary strands of helix 0 at offset 11, so that span
contains one paired position fewer. These are therefore intentionally added or
omitted complementary base pairs, **not Watson-Crick mismatches**. A one-sided
insertion could instead form an unpaired loopout or bulge. In either case the
design intentionally changes local structure; the schematic marker alone does
not predict the direction or magnitude of the resulting deformation, nor
whether it improves assembly. A geometric model and ultimately experiment are
needed for that.

## Compare the cadnano-v2 representation

Now inspect
`two-helix.cadnano-v2.json` from the same directory.

The topology and comparable helix positions should match the `.sc` design.
However, the report lists strand names and assigned sequences as conversion
losses. GENtle refuses to invent them. This is why the specialist view separates
three questions:

- **topology:** are the strands routed and opened/closed the same way?
- **geometry:** are comparable helix positions also the same?
- **sequence content:** which exact bases are actually available?

For the geometric reason that cadnano exposes only particular candidate
crossover offsets on a honeycomb lattice, continue with
[11.03: Read cadnano honeycomb geometry before reading its file](11-03_read_cadnano_honeycomb_geometry.md).
That lesson distinguishes a lattice-valid candidate from evidence that a
complete design will assemble or relax as intended.

## Choose a recipe before optimising details

The fixture resembles the smallest possible **scaffolded parallel-helix**
example, but it is not the only recipe.

### Scaffolded DNA origami

One long scaffold is routed through many helices and many shorter staples hold
neighbouring scaffold domains together. It is attractive when a large
addressable object and many functional attachment positions are wanted.

### Tiles or DNA bricks

Many similarly sized strands form repeated tiles or brick-like units. There may
be no privileged long scaffold. This can simplify some modular designs while
increasing the number of independently ordered components.

### Wireframe, bundle or free-form structures

Helices follow edges, curves, bundles or mesh-like geometry. This is useful when
shape is the primary intent, but discretisation, junction geometry and strain
become more prominent design questions.

The correct choice begins with purpose and constraints, not with whichever
button a design package exposes first.

## Who supplies which decision?

### Human input is needed for

- the intended function, dimensions and acceptable failure modes;
- required attachment sites, orientation and accessibility;
- available scaffold, oligo budget and synthesis constraints;
- buffer, temperature, assembly, purification and validation plan;
- acceptance of trade-offs among size, stiffness, component count and cost.

### AI or deterministic software can help with

- enumerating routing and crossover alternatives;
- checking strand continuity, lengths, nicks and circularity;
- proposing staple partitions and sequence assignments under declared rules;
- screening obvious complementarity, synthesis and format constraints;
- preparing comparable candidates, provenance and downstream handoff files.

These are proposals or checks. An AI must not silently choose experimental
purpose, invent missing format data, or describe one simulation as validation.

### Experimental evidence is needed for

- whether the intended product actually assembles;
- purity and competing products;
- geometry under the real conditions;
- stability over time and under perturbation;
- whether any attached functional component behaves as intended.

## Where oxView and oxDNA fit

The current GENtle canvas is a topology explanation. A future handoff can
generate coordinates and open the structure in **oxView** for interactive 3D
inspection in a browser. **oxDNA** can then relax or simulate a declared model,
usually through local or server computation, with oxView displaying the result.

That adds valuable evidence about the model, not proof about a tube. The handoff
must retain the source design, conversion assumptions, model parameters and any
features that could not be represented.

## Current GENtle boundary and next sensible slices

Available now:

- read-only `.sc` and cadnano-v2 inspection;
- a graphical topology view;
- explicit sequence/format losses;
- separate topology and geometry comparison digests;
- identical engine semantics across GUI, CLI and agent routes.

Not available yet:

1. point-and-click routing or crossover editing;
2. scaffold binding and staple sequence derivation;
3. oligo ordering tables and synthesis checks;
4. oxView/oxDNA export and relaxation receipts;
5. folding, stability, yield or safety claims.

That order is intentional: first understand and preserve a design, then add
authoring decisions, then add simulation and logistics without confusing any of
them with experimental validation.
