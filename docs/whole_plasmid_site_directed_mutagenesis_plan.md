# QuikChange-style plasmid SNP mutagenesis: first vertical slice

## Scope

This slice supports an **in-silico correction of one selected nucleotide in a circular plasmid or sequence construct** using a narrowly scoped QuikChange-style overlapping-primer PCR plan. It does not claim to permanently correct a genomic SNP in cells.

The shared engine owns the operation and report so CLI/adapters and a future specialist GUI can use the same contract. The initial UI boundary is intentionally left documented rather than adding a partial GUI: a specialist view should gather the template, zero-based substitution position, desired base, configurable primer constraints, optional diagnostic enzymes, and output ID, then render the returned report without independently changing project state.

## Distinct biological steps

1. **Mutagenesis action** — design complementary overlapping mutagenic primer candidates around the requested substitution. The expected PCR product is a **nicked circular double-stranded DNA intermediate**, not a fully covalently closed plasmid. The materialized circular sequence is only a sequence-equivalent design representation. Candidate ranking exposes configurable primer-length, target-Tm and GC constraints and uses GENtle's shared primer-Tm estimator with its reported assumptions.
2. **DpnI parental-template removal** — report an explicit post-PCR protocol step aimed at methylated parental plasmid. Methylation applicability is a tri-state and defaults to `unknown`; no parent or mutant digestion outcome is inferred without methylation provenance. DpnI is never simulated here as an ordinary restriction digest.
3. **Diagnostic restriction screening** — optionally compare selected enzyme site counts in parent and predicted corrected sequences through the shared `FindRestrictionSites` inline circular/IUPAC scanner. A gain/loss may support clone screening; digestion neither performs nor proves the correction. DpnI is rejected as a diagnostic enzyme in this path.
4. **Verification by sequencing** — always retained as required verification of the intended substitution and relevant surrounding construct sequence. A restriction screen is not definitive.

## Engine contract and state semantics

- `Operation::QuikChangeStylePlasmidMutagenesis` is the only mutating entry point. It validates a circular template, a non-no-op A/C/G/T substitution, and configurable primer bounds.
- The sequence planner is pure over the supplied sequence. The mutating handler obtains optional diagnostic comparisons through two read-only inline circular `FindRestrictionSites` scans, then returns candidate primers, bounded CDS consequence calls, DpnI and sequencing plans, warnings, nonclaims, an expected-sequence SHA-256 and the predicted sequence.
- Applying the operation clones the source record with only its sequence replaced, preserving topology, annotations, and sequence-level settings; it creates a new derived sequence rather than editing the parent in place.
- The normal engine operation journal records every applied operation. Only committed edits receive an undo checkpoint and advance dirty/mutation revision; the applied mutagenesis edit also uses normal singleton-container and From/To lineage paths.
- CDS consequence calls are limited to unambiguous single-span CDS features whose frame can be interpreted without guessing. Unsupported/complex overlapping CDS annotations are reported as unresolved.

## Pending owner decisions

- **D1: Public names.** The [adapter matrix](gui_cli_mcp_parity.md) already lists
  `QuikChangeStylePlasmidMutagenesis`. The move to `gentle-protocol` retains that
  operation name and `gentle.quikchange_style_plasmid_mutagenesis_report.v1`.
  A vendor-neutral rename needs a compatibility decision for existing JSON
  clients and stored reports.
- **D2: Specialist view.** The GUI remains deferred. Moving the records does
  not introduce a new interface or change the execution boundary below.
- **D3: Diagnostic evidence.** The policy for warnings versus refusals remains
  open. [Methylation markers are not cleavage evidence](decisions.md#methylation-markers-are-not-cleavage-evidence);
  the record move does not change diagnostic behavior.

## Deferred product boundary

A complete GUI specialist view is deferred. It should use the engine-owned report and established operation execution path, expose all scientific defaults, label the corrected sequence as predicted until experimentally verified, and keep DpnI, restriction screening, and sequencing as separate steps. No preview/open/render path should call the mutating operation.
