# Whole-plasmid SNP site-directed mutagenesis: first vertical slice

## Scope

This slice supports an **in-silico correction of one selected nucleotide in a circular plasmid or sequence construct** using a whole-plasmid site-directed mutagenesis PCR plan. It does not claim to permanently correct a genomic SNP in cells.

The shared engine owns the operation and report so CLI/adapters and a future specialist GUI can use the same contract. The initial UI boundary is intentionally left documented rather than adding a partial GUI: a specialist view should gather the template, zero-based substitution position, desired base, configurable primer constraints, optional diagnostic enzymes, and output ID, then render the returned report without independently changing project state.

## Distinct biological steps

1. **Mutagenesis action** — design complementary mutagenic primer candidates around the requested substitution and materialize the predicted corrected circular construct when the operation is applied. Candidate ranking exposes the configured primer-length, target-Tm, and GC constraints. The reported Wallace Tm is a transparent planning heuristic, not a universal or vendor-specific protocol guarantee.
2. **DpnI parental-template removal** — report an explicit post-PCR treatment aimed at methylated parental plasmid. DpnI does not create the substitution and does not guarantee complete parental-template removal.
3. **Diagnostic restriction screening** — optionally compare selected enzyme site counts in parent and predicted corrected constructs. A gain/loss may support clone screening; digestion neither performs nor proves the correction. If selected enzymes show no site-count difference, the report says so.
4. **Verification by sequencing** — always retained as required verification of the intended substitution and relevant surrounding construct sequence. A restriction screen is not definitive.

## Engine contract and state semantics

- `Operation::WholePlasmidSiteDirectedMutagenesis` is the only mutating entry point. It validates a circular template, a non-no-op A/C/G/T substitution, and configurable primer bounds.
- The planner is pure over the supplied sequence and enzyme list. It returns candidate primers, bounded CDS consequence calls, DpnI and sequencing plans, diagnostic restriction changes, warnings, and the predicted corrected sequence. Opening/rendering a returned report does not apply an operation.
- Applying the operation clones the source record with only its sequence replaced, preserving topology, annotations, and sequence-level settings; it creates a new derived sequence rather than editing the parent in place.
- The normal engine operation journal, dirty/mutation revision, undo/redo checkpoint, singleton-container, and From/To lineage paths remain authoritative.
- CDS consequence calls are limited to unambiguous single-span CDS features whose frame can be interpreted without guessing. Unsupported/complex overlapping CDS annotations are reported as unresolved.

## Deferred product boundary

A complete GUI specialist view is deferred. It should use the engine-owned report and established operation execution path, expose all scientific defaults, label the corrected sequence as predicted until experimentally verified, and keep DpnI, restriction screening, and sequencing as separate steps. No preview/open/render path should call the mutating operation.
