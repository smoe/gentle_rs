# Cloning Routine Catalog: Current Contract And Residual Scope

Source review: 2026-10-07. The original catalog/typed-port/macro-graph foundation
is implemented; this file is not an instruction to rebuild it.

## Current Contract

`assets/cloning_routines.json` is the maintained `gentle.cloning_routines.v1`
catalog. Its 22 definitions cover restriction, PCR, sequence transforms, guide
workflows, Gibson, Golden Gate, Gateway, TOPO, TA/GC, In-Fusion and NEBuilder
HiFi. The current entries are marked `implemented`; that status describes the
declared template, not comprehensive protocol support or wet-lab validation.

Each definition supplies identity, family/status, vocabulary, explainability,
a backing template and typed input/output ports. Discover the actual inventory
with `routines list`, `routines explain ROUTINE_ID` and
`routines compare ROUTINE_A ROUTINE_B`; see [CLI contracts](cli.md) rather than
assuming every variant of a named family exists.

`assets/cloning_patterns_catalog/` stores the templates, including a separate
promoter-reporter template that is not a peer cloning-routine family.
[Pattern catalog](cloning_pattern_catalog.md) documents imports and inventory.

Macro execution already records typed `LineageMacroInstance` objects,
resolved inputs/outputs, expanded operations and status. Lineage graph macro
boxes and their edges are implemented. Repeated runs retain distinct instance
IDs; preflight and execution failures remain visible. Shared shell/engine
contracts, not GUI-local biology, own this behavior.

## Remaining Scope

The [roadmap](roadmap.md) Phase B owns future variants and protocol-pack
clarity. Do not mark a whole family missing because a directional, multi-insert
or screening variant lacks a template, or mark a whole family complete because
one template is present.

For each proposed variant, first identify an actual gap in `routines list`
and `macros template-list`. State its junction/product semantics, typed ports,
failure modes and shared-engine preflight. Require deterministic tests for
binding, repeated-instance recording and exact output geometry before adding
it. General vendor-protocol and wet-lab process modeling remains deferred;
catalog presence is not a laboratory success claim.

## Operation/Product Composition And Graphics

The reusable abstraction is a directed operation/product graph, not a named
cloning family. An operation consumes typed molecular products or states and
emits new products or states. A workflow may connect these transformations in
sequence, fan independent inputs out to parallel preparation steps, or join
several products at one assembly operation. A named recipe such as Gibson is
one collapsible view of such a graph.

Every molecular transformation claimed as a reusable primitive should provide
one engine-owned, portable mechanism description from which GENtle can render:

- input and output molecules with 5′/3′ polarity, topology, coordinates and
  relevant end geometry;
- the exact bases or strand boundaries retained, added, removed, exposed,
  annealed, filled or sealed;
- product edges that make sequential dependencies, parallel branches and
  fan-in explicit;
- a concise textual explanation and deterministic graphical export;
- the distinction between an idealised computed molecular state, a planned
  protocol step and an experimentally observed product.

The GUI and exported figure must be projections of the same operation/product
records used by CLI and agents, not separately maintained drawings. A workflow
view should allow one named macro box to expand into its operation/product DAG
and collapse again without changing provenance. Intermediate products may be
shown without becoming project sequences; persistence is a separate, explicit
decision.

Initial core review should cover ordinary and tailed PCR, restriction cleavage,
fragment extraction, ligation and Gibson planning. PCR extension already has
standalone engine operations. Gibson currently has a dedicated plan/apply path
and mechanism cartoon. Exact idealised 5′ exonuclease resection now has a
standalone read-only preview with stable event, molecule-state, strand and
segment identities, but it does not materialise a product or claim homogeneous
wet-lab endpoints. Homology-arm annealing, polymerase fill-in and nick sealing
remain unavailable as standalone transformations. Until those primitives and
an explicit composition contract exist, an expanded Gibson graphic must mark
all four as planned mechanism steps rather than executed engine operations.

Acceptance for the first graphical composition slice requires:

1. one deterministic sequential example and one parallel-then-joined example;
2. identical operation/product identities in expanded GUI, SVG export and
   machine-readable output;
3. an equivalence check between the collapsed recipe product and the expanded
   graph's terminal computed product;
4. no conversion of planned steps, idealised intermediates or cartoons into
   claims of physical reaction completion.

## Design Provenance

The original vocabulary crosswalk used review identifier
`S1016847825000585` / `PMID:40449799`. This is historical design provenance,
not a new literature assessment or evidence that a GENtle template reproduces
every method in that review.
