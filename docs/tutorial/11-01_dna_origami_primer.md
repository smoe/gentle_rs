# DNA origami: from scaffold and staples to a designed structure

This primer introduces the vocabulary and design logic needed before reading a
DNA-origami drawing. It does not assume previous nanotechnology experience. The
next tutorial applies these concepts to GENtle's deliberately small
[two-helix fixture](11-02_two_helix_nanostructure_inspector.md).

## The central idea

Ordinary double-stranded DNA is locally predictable: two antiparallel strands
hybridise through complementary bases. DNA origami uses that predictability as
a construction rule. A designer chooses which distant parts of one long DNA
strand should be brought together, then supplies many shorter complementary
strands that bind those parts and hold the intended routing.

In **scaffolded DNA origami** the two principal component classes are:

- the **scaffold**: one long single-stranded DNA molecule routed through the
  whole object;
- the **staples**: many shorter synthetic oligonucleotides, each designed to
  bind selected scaffold regions.

A minimal topology sketch looks like this:

```text
helix H0 rail:  0 ------------------------------------ 32
scaffold:       5'=========>=========\
                                      \  crossover
helix H1 rail:  0 ---------------------\-------------- 32
scaffold:                              =========>====3'

staple A:       3'<=======/=======5'       nick       5'=======\======>3'
                      crossover                         staple B
```

The rails are coordinate systems, not molecules. The coloured or labelled
paths are molecules. A molecular rendering would show two intertwined DNA
backbones for each paired region; a topology drawing instead emphasises which
strand occupies which helix interval and where it changes helices.

## Vocabulary: what each element means and why it is used

### Scaffold

The **scaffold** is the long routing strand. It may be a natural or engineered
sequence and may begin as a circular or linear molecule. Its path connects most
parts of a scaffolded origami into one addressable object.

The scaffold is used to:

- provide a continuous backbone through the design;
- reduce the number of independent long components that must find one another;
- give each position along the route a sequence address;
- carry sequence or chemical features when the application requires them.

A line labelled “scaffold” describes intended molecular continuity. It does not
by itself prove that the scaffold folds into the drawn shape.

### Staple

A **staple** is a shorter DNA oligonucleotide with one or more complementary
binding sections. Different sections of the same staple can hybridise to
scaffold regions that are distant along the scaffold sequence or placed on
neighbouring design helices. The staple thereby constrains those regions to be
near one another.

Staples are not generic glue. Their sequences and domain order encode specific
connections. Designers use them to:

- hold neighbouring scaffold segments together;
- create crossovers between helices;
- partition the design into experimentally synthesised oligos;
- provide selected attachment handles or modified ends;
- tune assembly and allow selected regions to be omitted or exchanged.

A staple list is therefore both structural information and an ordering list.
Lengths, unwanted complementarity, repeated sequences, modifications and
purification requirements are practical design constraints.

### 5′ and 3′ direction; antiparallel pairing

Every DNA strand has a **5′ end** and a **3′ end**. Strand paths are read 5′→3′.
In an ordinary duplex, its partner runs antiparallel. Direction matters because
a crossover must continue a physical backbone with valid polarity; reversing a
line in a drawing is not merely cosmetic.

### Domain

A **domain** is a consecutive part of one physical strand treated as one design
unit. A helix domain occupies an interval on a design helix. A staple with two
helix domains may bind two separate scaffold intervals. Domain boundaries often
occur at crossovers or strand ends, but a domain is a design abstraction rather
than an independently synthesised molecule.

A **loopout** is a run of nucleotides that connects domains without being
assigned to a design helix. An **extension** is an unpaired segment at a strand
end. Loopouts and extensions can provide flexible linkers or functional handles,
but their 3D conformations are not fixed by a topology rail.

### Design helix, rail, offset and lattice

A **design helix** or **rail** is a coordinate axis for an intended duplex
region. An **offset** identifies a position along it. A **lattice** arranges
parallel helices using assumed spacing and crossover geometry, for example a
square or honeycomb organisation.

These coordinates make routing editable and comparable. They are not measured
atomic coordinates. Two designs can share topology while differing in helix
placement, and a relaxed structure can deviate from its ideal lattice.

### Hybridisation and base pairing

**Hybridisation** is the association of complementary, antiparallel DNA
segments. Watson–Crick A–T and G–C pairing supplies much of the sequence
specificity used by staples. Pairing is necessary for the intended duplexes,
but sequence complementarity alone does not establish assembly yield,
uniqueness, kinetics or mechanical stability.

### Crossover

At a **crossover**, one physical strand leaves one helix and continues on a
neighbouring helix. Crossovers couple helices and are the main routing elements
that turn separate duplex regions into a connected object.

Designers use crossover number and spacing to:

- connect scaffold segments and bundles;
- constrain relative helix position and orientation;
- route staples across neighbouring helices;
- distribute mechanical constraints.

A large bridge in a 2D schematic is only a readable connector. It is not the
relaxed molecular trajectory or a measured distance.

### Strand end and nick

A **strand end** is a physical 5′ or 3′ terminus. When two otherwise adjacent
segments are base-paired but their sugar-phosphate backbone is not covalently
continuous, that discontinuity is a **nick**. A nick does not necessarily mean
a missing base or an open duplex gap; bases on either side can remain paired
and stacked.

Nicks arise naturally where the design divides one conceptual path into
separately synthesised staples or where a linear scaffold begins and ends. Their
placement matters for local fraying, ligation, mechanical load and experimental
handling. Moving a nick changes molecular composition even when the pictured
helix occupancy looks similar.

### Insertion and deletion: intentional lattice mismatch

In DNA-origami notation an **insertion** adds nucleotide(s) relative to a fixed
helix-coordinate span. A **deletion** omits nucleotide(s) at a design offset.
These are design indels, not automatically genomic variants or accidental DNA
damage.

When both complementary strands are adjusted together, a `+1` adds a paired
position and a `−1` removes one. These are not Watson–Crick mismatches. They are
intentional deviations from the ideal lattice, used to change local helix
length or phase, redistribute torsional and bending strain, and bias twist or
curvature. When only one strand carries extra bases, the unpaired nucleotides
may instead form a bulge or loopout.

The marker states the intended nucleotide bookkeeping and structural
perturbation. It cannot alone predict the direction or magnitude of the relaxed
3D deformation. That requires an explicit geometric model, simulation under
declared assumptions and experimental validation.

### Circular and linear strands

A **linear strand** has two physical ends. A **circular strand** has a continuous
backbone and no ends. A drawing that places a linear strand's endpoints at the
same coordinate must still retain the nick; otherwise it silently changes the
molecule into a circle.

### Topology, geometry and sequence

These three levels answer different questions:

- **topology:** which domains belong to each strand, in what order, with which
  crossovers, ends and circularity?
- **design geometry:** where are the helices and offsets placed in the design
  coordinate system?
- **sequence:** which exact bases occupy each physical strand?

A topology can be preserved while sequences are lost during format conversion.
A matching topology also does not imply matching 3D geometry, folding or
stability.

## How a scaffolded origami is designed

### 1. State the intended purpose and constraints

Choose the desired dimensions, stiffness or flexibility, attachment sites,
buffer and temperature range, available scaffold, oligo budget and acceptable
failure modes. A shape without a purpose can still be a learning object, but it
cannot be optimised meaningfully for an unspecified assay.

### 2. Choose a geometric representation

Select parallel helices, a bundle, a curved object, a wireframe or another
recipe. Establish design helices and, where appropriate, a lattice. This is a
starting geometry rather than a prediction of the final conformation.

### 3. Route the scaffold

Plan one continuous 5′→3′ scaffold path through the intended duplex regions.
Place scaffold crossovers where helix phase and geometry permit them. Decide
whether the scaffold is linear, circular or deliberately nicked.

### 4. Partition the complementary path into staples

Derive complementary domains and group them into synthesizable staple strands.
Staples often cross helices so that one molecule ties multiple scaffold regions
together. Choose nick positions deliberately rather than simply cutting at
convenient screen coordinates.

### 5. Add structural adjustments and functional features

Use insertions or deletions only with a stated mechanical intention. Add
loopouts or extensions for flexible connections or attachment handles. Record
which features are paired, unpaired, modified or unsupported by an exchange
format.

### 6. Assign and screen sequences

Compute staple sequences from the scaffold routing where possible. Check strand
lengths, complementarity, repeats, undesired interactions, synthesis constraints
and modifications. These checks reduce obvious problems; they do not prove a
unique folding pathway.

### 7. Inspect and simulate

Inspect topology and conversion losses first. Generate a 3D starting model,
then relax or simulate it with tools such as oxDNA and view it in oxView. Record
model, salt, temperature and force-field assumptions. Simulation evaluates that
model; it is not experimental evidence.

### 8. Assemble and validate experimentally

Order the oligos, combine scaffold and staples under a documented annealing
protocol, purify products and measure assembly, purity, geometry and function.
Gel electrophoresis, microscopy or other assays answer different questions;
none should be inferred from a clean design drawing.

## Who makes which decisions?

A human supplies the purpose, biological context, acceptable trade-offs and the
experimental validation plan. Deterministic software or an AI can enumerate
routes, propose crossover and staple partitions, derive sequences, find
constraint violations and compare alternatives. It should expose assumptions
and unsupported features rather than silently inventing them.

Simulation supplies model-dependent evidence about candidate conformations.
Experiments decide whether material assembled under real conditions and whether
it performs the intended function.

## Read GENtle's two-helix fixture next

Continue with [11.02: Understand a two-helix DNA nanostructure](11-02_two_helix_nanostructure_inspector.md).
There you can identify one scaffold, two staples, four crossovers, strand ends
and a nick, plus paired `+1` and `−1` adjustments. The fixture is a parser and
teaching object, not a useful finished device or a folding prediction.
