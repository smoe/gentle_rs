# Choose a DNA nanostructure recipe from shape to function

The preceding lessons introduced DNA-origami vocabulary, GENtle's two-helix
fixture and cadnano routing. This lesson moves one level upward: choose an
architecture because its **shape, mechanics, addressability and assembly
route** fit a purpose. A drawing that resembles the desired object is only the
start of that decision.

William Shih's three-part nanofabrication overview is useful here because it
places scaffolded origami, single-stranded DNA bricks and functional research
tools in one engineering story. The talks date from 2014. Their case studies
are historical demonstrations and hypotheses, not current clinical evidence.

## Learning goals

After the lesson you should be able to:

1. distinguish scaffolded origami from single-stranded brick assembly and
   hierarchical or periodic assembly;
2. explain why a crossover, nick or indel can change mechanics without proving
   a particular relaxed 3D shape;
3. choose an architecture for a rigid ruler, curved carrier, periodic material
   or multivalent ligand display;
4. separate human intent, deterministic design checks, AI suggestions,
   simulation and experimental evidence;
5. turn a DNA-aptamer targeting idea into an evidence plan rather than a
   therapeutic claim.

## Four layers of a design

Keep four questions separate even when one drawing shows them together.

1. **Topology:** Which physical strands are connected, paired or crossed?
2. **Design geometry:** On which ideal helix axes, offsets and lattice
   positions are those strands placed?
3. **Mechanics and relaxed structure:** How do crossover density, nicks,
   paired indels, unpaired bases and environmental conditions redistribute
   twist, bend and strain?
4. **Function:** Which molecule is displayed, what can it reach, and what
   measured process is expected to follow?

GENtle's current inspector reports the first two layers only. oxDNA can test a
coarse-grained mechanical model. Neither route proves folding, binding,
cellular uptake or therapeutic action.

## Recipe 1: scaffolded DNA origami

One long **scaffold** passes through much of the object. Many shorter
**staples** bind separated scaffold domains and join neighbouring helices by
crossovers. The scaffold supplies continuity; the staples provide local
addressability and constrain the route.

Choose this recipe when you need:

- a relatively large sheet, bundle, shell or curved multi-helix object;
- many individually addressable staple positions for handles or labels;
- a routed backbone whose continuity can be audited;
- mechanical programming through crossovers, paired insertions/deletions and
  controlled nicks.

Costs include one privileged long strand, many distinct staple oligos and a
strong dependency between routing, scaffold register and derived staple
sequences. A paired insertion or deletion intentionally changes local base-pair
count relative to the ideal lattice and can bias twist or curvature. It is not
a Watson–Crick mismatch and does not by itself predict the final deformation.

## Recipe 2: single-stranded DNA bricks

A brick design has no long privileged scaffold. The 2012 3D DNA-brick scheme
used 32-nt strands with four 8-nt binding domains; each strand occupies a local
voxel-like neighbourhood and binds selected neighbours. Those dimensions
describe that recipe, not every possible brick system. The desired object is
encoded by choosing which bricks are present and how their domains complement
one another.

Choose bricks when you need:

- modular addition or omission of small local volume elements;
- solid or porous 3D shapes without routing one long scaffold;
- a design that can be assembled from many similarly sized oligos;
- systematic enumeration or automated selection of shape variants.

The modular picture is not effortless assembly. Hundreds of components create
concentration, stoichiometry, defect and off-target-pairing concerns. Assembly
depends on nucleation and growth: a complete set of pairwise-complementary
domains does not guarantee a high-yield object. Software can enumerate strands
and check complementarity; experiment must establish nucleation window, yield,
defect distribution and structural fidelity.

## Recipe 3: hierarchical and periodic assembly

An origami or tile can itself become a building block. **Sticky ends** or other
specific interfaces join many copies into a larger lattice, tube, crystal or
finite superstructure. This separates two design scales:

- intracomponent folding produces one tile or origami unit;
- intercomponent interfaces determine how units nucleate, grow, terminate and
  form defects.

Choose this route for periodic materials or objects larger than one scaffold
can conveniently encode. It adds another failure layer: a well-folded monomer
may still aggregate, misregister or form an unintended lattice. Report monomer
quality and superstructure quality separately.

## Shape is not yet a tool

Shih's third talk illustrates several ways a DNA structure can act as
experimental infrastructure: weak ordering media for NMR, rigid handles in
single-molecule force measurements, spatial organisation of motor proteins,
control of membrane-fusion geometry, and research into how particle shape
affects cellular uptake. These examples teach a general rule:

> Name the physical role of the nanostructure before naming an application.

Possible roles include a ruler, orienting medium, force handle, multivalent
display surface, steric gate, cargo enclosure or assembly template. Each role
has a different acceptance test. A structure being visible by AFM or TEM is not
evidence that a displayed ligand remains folded or that a cargo reaches the
cytosol.

## Decision exercise

For each brief, choose a starting recipe and state one reason **against** it.

### A. Rigid molecular ruler

A multi-helix scaffolded bundle offers controlled spacing and many attachment
sites. Test actual rigidity and handle coupling under the measurement
conditions; an ideal bundle drawing is not a calibrated ruler.

### B. Curved carrier or shell

Scaffolded origami can distribute paired indels and crossover constraints to
bias curvature. Simulate the intended mechanics, then measure the resulting
shape ensemble. Do not equate an indel symbol with a known bend angle.

### C. Periodic porous material

Tiles, bricks or origami monomers with programmed interfaces can grow a
repeating lattice. Test nucleation, termination, registry and defects at both
the monomer and superstructure levels.

### D. Multivalent aptamer display

Scaffolded origami offers individually addressable staple extensions and is a
natural first prototype when aptamer number and spacing are experimental
variables. A smaller tile or brick assembly may be preferable when size,
component count or scaffold dependence dominates. The architecture choice
cannot be made from aptamer affinity alone.

## IEGT case: DNA aptamers for gene-therapy targeting

A DNA aptamer is a sequence-defined ligand selected to adopt a binding-competent
structure. It is a **functional moiety—here a targeting ligand—not a staple by
definition**. It may be attached through a staple extension, a hybridisation
handle or another reviewed conjugation route.

The nanostructure can make these variables explicit:

- aptamer copy number and whether all copies are chemically identical;
- spacing, orientation and distance from the carrier surface;
- linker length and flexibility;
- co-display of controls or additional ligands;
- carrier size, shape, charge and mechanical compliance;
- placement relative to cargo, openings and sterically crowded regions.

Those variables may influence avidity and accessibility, but the design file
does not establish either. In particular, multivalency can improve apparent
binding or create steric interference; receptor binding can occur without
internalisation; uptake can occur without endosomal escape; and cytosolic
delivery can still fail to produce the intended gene-therapy effect.

Use the following evidence ladder:

1. verify aptamer sequence, folding conditions and target affinity independently;
2. verify conjugation identity, occupancy and orientation on the structure;
3. show that the assembled display retains target binding against sequence,
   valency and carrier controls;
4. measure cell-type selectivity, uptake and internalisation separately;
5. locate trafficking and test endosomal escape rather than inferring it;
6. measure payload delivery and biological activity with appropriate controls;
7. only then assess stability, immunological response, biodistribution,
   toxicity and efficacy in a justified in-vivo model.

The historical DNA-nanorobot and cell-uptake examples in Shih's talk motivate
questions at this boundary. They do not validate an IEGT targeting construct.

## Who decides what?

**Human scientific input** supplies the biological target, acceptable risk,
architecture trade-off, functional controls and evidence threshold.

**Deterministic software** can check strand continuity, polarity, domain
complementarity, crossover windows, component inventory, sequence provenance
and reproducible geometry. GENtle currently provides only a read-only subset
of these checks.

**AI assistance** can compare recipes, expose missing assumptions, propose
control matrices and draft parameter sweeps. It must not invent missing
sequences, silently choose a receptor or upgrade a simulated result into
experimental evidence.

**Simulation** can compare plausible relaxed structures and mechanical
responses under an explicit model. Its output remains model-dependent.

**Experiment** decides whether the object assembles, which conformations occur,
whether a functional ligand remains active and whether the intended biological
process actually follows.

## Record the decision

Complete this short design brief before drawing strands:

1. intended physical role, not just application label;
2. chosen recipe and rejected alternative;
3. required dimensions, compliance and addressable sites;
4. functional molecule, attachment route and negative controls;
5. topology/design-geometry checks;
6. simulation question and model limitation;
7. experimental evidence required before the next claim.

This brief is the useful handoff to cadnano, scadnano, oxDNA, an AI assistant or
a wet-lab collaborator. It keeps purpose upstream of routing.

## Source note

The conceptual sequence follows William Shih's 2014 iBiology series:
[Part 1: Nanofabrication via DNA Origami](https://www.youtube.com/watch?v=Ek-FDPymyyg),
[Part 2: Nanofabrication via DNA Single Stranded Bricks](https://www.youtube.com/watch?v=noWkRxKYBhU)
and [Part 3: DNA-Nanostructure Tools](https://www.youtube.com/watch?v=5cmg1oa4-fg),
summarised on the official
[iBiology talk page](https://www.ibiology.org/biophysics/nanofabrication/).
The published chapter sequences and representative slide frames were available;
machine-readable captions were not. Consequently this lesson teaches the
durable design distinctions rather than attributing unverified verbatim claims.

The brick distinction is cross-checked against Ke *et al.*, “Three-dimensional
structures self-assembled from DNA bricks,” *Science* 338 (2012),
[doi:10.1126/science.1227268](https://doi.org/10.1126/science.1227268).
The historical logic-gated nanorobot example is Douglas *et al.*, *Science* 335
(2012), [doi:10.1126/science.1214081](https://doi.org/10.1126/science.1214081);
it is cited as research context, not as evidence for clinical gene delivery.
