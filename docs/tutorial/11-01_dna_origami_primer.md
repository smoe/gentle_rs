# DNA origami: from scaffold and staples to a designed structure

This primer introduces the vocabulary and design logic needed before reading a
DNA-origami drawing. It does not assume previous nanotechnology experience. The
next tutorial applies these concepts to GENtle's deliberately small
[two-helix fixture](11-02_two_helix_nanostructure_inspector.md).

## Why use DNA as construction material?

DNA combines several useful properties:

- complementary sequences provide programmable molecular recognition;
- duplex dimensions, helical pitch and mechanical behaviour are sufficiently
  characterised to support explicit design models;
- oligonucleotides can be synthesised with chosen sequences, terminal groups
  and many chemical modifications;
- enzymes provide a mature toolkit for cutting, joining, copying and analysing
  nucleic acids;
- many components can self-assemble by hybridisation under a controlled
  annealing protocol;
- gels, AFM, TEM and cryo-EM can interrogate different aspects of the products.

“Programmable” does not mean that a large structure folds uniquely or works
automatically. Local base pairing is much more predictable than global
assembly, kinetics, mechanical relaxation or biological function.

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

## From small motifs to larger recipes

DNA origami belongs to a wider family of nucleic-acid nanotechnology. Several
motifs form a useful conceptual ladder:

1. A **hairpin** or **stem-loop** is one strand that pairs with itself, leaving
   a loop between the paired arms.
2. A **sticky end** or **cohesive end** is an unpaired terminal overhang chosen
   to hybridise with a complementary overhang. It need not be palindromic.
3. A **Holliday junction** is a four-arm junction in which strands pass between
   duplexes. Natural junctions participate in recombination; designed immobile
   junctions inspired controlled crossover motifs.
4. A **double-crossover (DX) tile** joins two duplexes with two crossovers.
   Sticky ends, often called **pads** in tile systems, can assemble many tiles
   into a larger **DNA lattice**.
5. A **wireframe** places duplexes along the edges of a polygon or polyhedron.
   Bundles, rings and nanotubes instead arrange several helices side by side or
   close repeated units into a larger object.
6. **Scaffolded DNA origami** routes one long scaffold through many domains and
   uses many staples to constrain it into a designed two- or three-dimensional
   organisation.

A Holliday junction, an origami crossover and a tile-to-tile sticky end are
related ideas but not synonyms: a crossover continues a backbone between
helices, whereas a sticky end joins separate components through new pairing.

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

## Structural and dynamic DNA nanotechnology

**Structural DNA nanotechnology** primarily specifies an intended arrangement:
origami sheets, bundles, wireframes, lattices or nanotubes. **Dynamic DNA
nanotechnology** additionally specifies state changes, often using toehold-
mediated strand displacement, triggered hairpins or sequential hybridisation.
Walkers, switches, circuits and responsive assemblies belong mainly to this
second category.

The two categories can be combined. An origami may present a dynamic switch or
an aptamer-triggered component, but topology inspection alone cannot describe
reaction kinetics, trigger specificity or state occupancy. GENtle's current
Nanostructure Inspector covers the structural design contract only.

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

## An evidence ladder: what each observation contributes

- **A native or agarose gel** can show mobility distributions, aggregation and
  enrichment of a product-sized population. Mobility is not a direct shape
  measurement.
- **AFM** can show surface-adsorbed particles, lateral form and height. Surface
  binding and drying or imaging conditions may alter flexible structures.
- **TEM** provides projected particle images under the chosen staining or cryo
  preparation. A projection is not automatically a unique 3D structure.
- **Cryo-EM** can support three-dimensional reconstruction and structural
  heterogeneity analysis, subject to preparation, particle selection and model
  assumptions.
- **oxDNA** evaluates a coarse-grained model under declared parameters. It is a
  simulation, not an experimental observation.
- **A functional assay** is needed for the proposed use. Structural agreement
  alone does not demonstrate receptor binding, internalisation, delivery or
  therapeutic effect.

These methods are complementary. A convincing claim states which rung supplies
which evidence instead of treating one attractive image as proof of the whole
design-and-function chain.

## IEGT application checkpoint: DNA aptamers for gene-therapy targeting

A **DNA aptamer** is an oligonucleotide selected to fold into a structure that
binds a molecular target. It is not a staple: a staple is designed primarily to
hybridise with scaffold domains, whereas an aptamer is intended to recognise a
protein, cell-surface receptor or another non-scaffold target.

An aptamer can nevertheless be displayed by a nanostructure. Possible design
patterns include:

- encoding the aptamer as an unpaired staple extension;
- attaching a separately synthesised aptamer through a complementary handle;
- using a defined covalent linker or terminal modification;
- presenting several copies with controlled spacing and orientation.

GENtle could represent the aptamer sequence, target, chemistry, evidence and
attachment site; check strand identity, valency, linker placement, unwanted
complementarity and synthesis constraints; and preserve those decisions in an
ordering and assay handoff. It must not infer that the aptamer remains folded or
accessible after attachment.

For gene-therapy targeting, the biological evidence chain is longer:

1. affinity and specificity for the intended target molecule;
2. binding to the native receptor on relevant cells, with competition and
   receptor-negative controls;
3. retained binding after linker and carrier attachment;
4. receptor-mediated internalisation and suitable intracellular trafficking;
5. increased delivery or transduction in target cells rather than binding
   alone;
6. reduced off-target delivery in relevant primary-cell mixtures;
7. serum stability, dose-response, safety and in-vivo biodistribution evidence.

The attachment chemistry and decisive assays depend on whether the gene-
therapy platform is, for example, AAV, lentivirus, an LNP or a DNA
nanostructure. A known aptamer plus a known carrier chemistry can therefore
enter GENtle at the design-handoff stage. A new receptor or unvalidated aptamer
still requires aptamer selection, often SELEX or cell-SELEX, and experimental
validation before GENtle may describe it as a targeting candidate.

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

Then use [11.03: Read cadnano honeycomb geometry before reading its file](11-03_read_cadnano_honeycomb_geometry.md)
to connect rotational helix phase, the 7/21-bp honeycomb crossover pattern,
cadnano's slice/path views and the actual cadnano-v2 routing arrays.


## Source note and further reading

The motif progression and the idea of pairing a design sequence with microscopy
were prompted in part by Shrishaila CD's 2016 teaching deck
[“Dna nanotechnology”](https://www.slideshare.net/slideshow/dna-nanotechnology/56874764)
([archived 2025 rendering](https://web.archive.org/web/20250128184804/https://www.slideshare.net/slideshow/dna-nanotechnology/56874764)).
The deck is useful orientation, not a current authority: this primer does not
adopt its claims that sticky ends are generally palindromic, that assembled DNA
objects self-replicate, or that broad medical and agricultural applications are
already established.

Primary landmarks include Seeman's proposal of nucleic-acid junctions and
lattices ([1982](https://doi.org/10.1016/0022-5193(82)90002-9)), DX-tile
crystals by Winfree and colleagues
([1998](https://doi.org/10.1038/28998)), and scaffolded DNA origami by
Rothemund ([2006](https://doi.org/10.1038/nature04586)). These papers establish
historical design concepts; they do not validate a new therapeutic application.
