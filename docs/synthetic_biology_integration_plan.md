# Synthetic Biology Integration Plan

Status: selected product direction; staged implementation remains subject to the
roadmap and ordinary review. This plan grants no wet-lab execution, procurement,
external submission or efficacy claim.

## Product Boundary

GENtle should support **addressable molecular assemblies** without trying to
replace their geometry editors, simulators or experimental validation. DNA
origami is the first concrete substrate because it connects GENtle's strongest
objects—DNA sequence, oligos, features, lineage and order drafts—to a spatially
addressable structure. The durable abstraction must also accommodate DNA tiles
and bricks, wireframes, protein arrays, dynamic strand-displacement systems and
other synthetic-biology constructs when a concrete biological use requires them.

The division of responsibility is:

- cadnano/scadnano or later specialist tools own design geometry and routing;
- oxDNA/oxView or later backends own model-dependent relaxation and simulation;
- GENtle owns scaffold, staple, handle and modification identity; component and
  attachment records; order drafts; lineage; evidence status; and reproducible
  import/export handoffs;
- experiments own folding, occupancy, activity, affinity, transport and efficacy.

The shared engine contract must remain reachable through GUI, CLI, shell,
JS/Lua and MCP. A GUI-only molecular-assembly interpretation is not acceptable.

## Genetic Circuit Compilation Boundary

Voigt/Cello-style programming of living cells is a later consumer of GENtle's
sequence, workflow and evidence contracts, not an extension of the origami
assembly model and not a claim that annotated DNA is executable software. The
following identities must remain separately addressable:

1. functional intent, inputs, outputs and truth table;
2. abstract circuit topology;
3. explicit host/chassis and versioned gate-technology library;
4. assigned sensors, gates, promoters, repressors and actuators;
5. compiled DNA sequence and exported synthesis representation;
6. predicted dynamic or population-level distributions;
7. synthesized, received and host-associated material states;
8. time-, growth- and assay-bound observations;
9. scoped assessment of prediction versus observation.

A promoter, repressor or assembled sequence does not establish gate function.
Reusable gate records need their host, quantitative transfer function and
measurement conditions, orthogonality/crosstalk matrix, insulation strategy,
burden or toxicity limits, provenance and library version. Sensors and
actuators need equally explicit biological interfaces; RNA-polymerase flux is
one implementation vocabulary, not a universal signal type.

GENtle may later exchange a hardware-description language such as Verilog, but
an external compiler should own circuit synthesis until a portable read-only
request/report contract and deterministic counterexamples are reviewed. A
compiler output is computed, not observed; an order or synthesis receipt is not
proof of cellular material; and agreement in one host and assay is not universal
function. Dynamic measurements and population distributions must remain
observations distinct from the assessment that a circuit met its specification.

The 2015 [Chris Voigt iBiology talk](https://www.ibiology.org/bioengineering/genetic-circuits/)
is design-language evidence for this separation, not validation of a future
GENtle implementation or of a particular circuit.

## Evidence Vocabulary

Reports and tutorials must keep the following claims distinct:

1. **Addressable attachment:** a cargo is intended for a named handle/site.
2. **Observed occupancy:** a method measured cargo at, or compatible with, that
   site; input stoichiometry alone is not occupancy.
3. **Colocalisation:** cargos share one assembly within the resolution of the
   observation.
4. **Local enrichment or exclusion:** the DNA surface, aptamer or material
   changes effective substrate/cofactor concentration.
5. **Confinement:** a cavity, tube or boundary restricts accessible volume.
6. **Substrate channeling:** an intermediate is preferentially transferred or
   protected from bulk competition between sequential enzymes.
7. **Function:** a separately measured biological or catalytic outcome.

A faster endpoint reaction proves none of items 4–6 by itself. GENtle must store
which claim an assay addresses and what alternative explanation remains.

## Stage 1 — Sequence-Bound Origami

**Handoff to Glen (roadmap item 8).** Start from the existing read-only
`gentle.nanostructure_scaffold_binding_preview.v1`, available in the
[shared CLI](cli.md#inspect-a-dna-nanostructure) and
[inspector](gui/dna-nanostructure-inspector.md#current-boundary).
The preview records an explicitly selected project sequence, orientation,
circular start and checksums; it distinguishes matching regions,
contradictions, ambiguity, incomplete routes and information discarded by
cadnano-v2. It creates no project binding. M13 is not a default. The separate
approval-bound association operation now stores that exact reviewed evidence
with stale-input rejection, Undo/Redo and save/reopen; it does not derive
staples or establish experimental success.

Keep the [read-only import](decisions.md#dna-nanostructure-import-is-read-only-and-loss-aware)
unchanged. For review, identify the exact source revision and preview
checksum, distinguish an explicit approval from a preview, and show how
changed inputs invalidate that approval. Report persistence, derivation and
measured evidence separately; none follows from a successful inspection.

Only a later slice may deterministically derive staple sequences from an
approved association while preserving orientation, circular rotation,
insertions/deletions, loopouts, extensions and unsupported format features.
Never reconstruct information that cadnano-v2 discarded.

Outputs:

- read-only scaffold/design preview with source, checksums and unresolved rows;
- approval-bound persisted scaffold/design association;
- physical 5′→3′ staple inventory;
- unresolved/unsupported-domain report;
- deterministic re-open, Undo/Redo and cross-interface tests;
- order draft kept distinct from stock, purchase and successful synthesis.

## Stage 2 — Functional Handles And Attachments

Represent a functional site as a typed attachment record rather than a free-text
staple note. Minimum fields are assembly/design identity, staple/domain address,
terminal or internal modification, handle sequence, cargo identifier, attachment
site, chemistry, valency, linker composition/range, expected orientation,
purification state and evidence of retained cargo function.

Biotin–streptavidin is the first robust reference route, not presumed optimal
chemistry. Wild-type streptavidin's size and tetravalency must remain visible
because they can crosslink assemblies and blur stoichiometry. A directional 1:1
route—such as site-specific biotinylation with engineered streptavidin,
SNAP/Halo chemistry, enzymatic ligation or a unique conjugation site—should be
represented in parallel. Direct DNA conjugation is not assumed function-neutral.

## Stage 3 — Measured 2D Demonstrator

Use a flat, inspectable origami before tubes or cavities. First validate
addressing with visible cargo, then compare an aptamer or protein at several
sites. Preserve nominal staple positions separately from estimated cargo
separation: protein size, attachment residue, linker contour length and
flexibility prevent a CAD coordinate from being a measured protein distance.

Required evidence includes folding/purity, cargo occupancy, aggregation or
crosslinking, and retained activity/affinity. The first demonstrator should
compare at least two linker regimes and several separations from near-contact to
a clearly separated condition. A negative/blocked handle and a cargo-free
origami control are mandatory.

## Stage 4 — IEGT Aptamer Targeting

Bind a selected aptamer sequence and its folding/affinity provenance to explicit
extensions or handles. Compare valency, spacing, orientation, accessibility and
linker choices. Store target identity, assay context and unresolved risks.

The evidence ladder remains:

1. sequence identity and aptamer folding/affinity;
2. conjugation yield and assembly occupancy;
3. target-selective binding against relevant controls;
4. cell association and internalisation distinguished from surface binding;
5. intracellular trafficking and endosomal escape;
6. payload delivery and biological effect;
7. only then bounded in-vivo questions.

GENtle must never infer targeting, internalisation, delivery or efficacy from
placement on an origami design.

## Stage 5 — Enzyme Placement And Mechanism

Begin with a simple two-enzyme reference cascade and an independently useful
IEGT system only after attachment and occupancy are measurable. Compare free
enzymes, enzymes on separate origamis, both enzymes on one origami at several
distances, swapped order/orientation, linker regimes, inactive enzymes, bare
origami and conjugated enzymes without origami. Match measured occupancy rather
than input quantity alone.

A channeling claim additionally requires an active soluble competitor or
scavenger for the intermediate, tested across geometry, competitor concentration
and dilution. Resistance of a near pair to intermediate capture supports direct
transfer more strongly than rate enhancement alone. Time-resolved kinetics and
independent activity measurements are required.

Literature anchors include the modular GOx/HRP nanoreactor
([Fu et al. 2015](https://doi.org/10.1039/C4CC08472A)), directional pathway
regulation ([Fu et al. 2016](https://doi.org/10.1002/anie.201603183)),
light-controlled channeling ([Chen et al. 2018](https://doi.org/10.1021/jacs.8b05429)),
attachment-strategy comparisons
([Eklund et al. 2021](https://doi.org/10.1021/acsnano.1c05411)), and the finding
that colocalisation can dominate detailed arrangement on a 3D wireframe
([Dey et al. 2022](https://doi.org/10.1021/jacsau.1c00387)). These are precedent,
not evidence for a new GENtle design.

## Stage 6 — Broader Synthetic-Biology Assemblies

Promote only primitives demonstrated by earlier stages: sequence-addressed
components, typed attachment sites, assembly membership, geometry references,
state/evidence separation and reproducible handoffs. Reuse them for tiles,
bricks, wireframes, dynamic circuits or other assemblies only when a named
consumer exposes a missing contract. Do not encode one laboratory's recipe as a
universal biological rule.

Candidate extensions must state:

- the biological question and checkable answer;
- which existing primitive is composed and which primitive is genuinely absent;
- deterministic fixtures and negative controls;
- adapter parity and migration behavior;
- what GENtle refuses to conclude.

## Immediate Implementation Order

1. Scaffold/design binding and deterministic staple materialisation.
2. Staple/handle/modification inventory plus order-draft projection.
3. Attachment and occupancy evidence records.
4. Flat 2D aptamer/protein geometry series and tutorial.
5. Optional oxDNA/oxView handoff with model/version/checksum provenance.
6. Two-enzyme mechanism study only after stages 1–4 are experimentally usable.

Window styling, decorative backgrounds and unrelated GUI polish remain separate
UX work and must not displace this scientific sequence.
