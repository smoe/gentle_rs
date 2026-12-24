# QuikChange-style plasmid SNP mutagenesis: first vertical slice

## Scope

This slice supports an **in-silico correction of one selected nucleotide in a circular plasmid or sequence construct** using a narrowly scoped QuikChange-style overlapping-primer PCR plan. It does not claim to permanently correct a genomic SNP in cells.

The first slice defined the shared engine contract and deferred the specialist
view. The later GUI work is separate from the portable record changes below.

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

## Decision status

- **D1: Public names (owner confirmed).** Keep the operation name
  `QuikChangeStylePlasmidMutagenesis`, the report schema ID
  `gentle.quikchange_style_plasmid_mutagenesis_report.v1` and the generated
  ID infix `_qcm_`. Moving the types into `gentle-protocol` is not a wire
  rename. Existing callers and stored reports require no name migration.
- **D2: Specialist view (superseded).** After the common base `acb16603`,
  `main` gained a preview API in `5ed98da3` and the specialist view in
  `77138842`. The portable record changes add no GUI. Verification of
  `77138842` alone does not cover the separate record changes.
- **D3: Diagnostic evidence (principle confirmed).** [Preserve supported
  evidence and withhold unsupported conclusions](decisions.md#preserve-evidence-and-withhold-unsupported-conclusions).
  Warn only for limitations of a supported statement. The [enzyme-specific
  rules and data representation](decisions.md#methylation-markers-are-not-cleavage-evidence)
  still need separate review. This decision does not change runtime behavior.

## Report compatibility

The portable v1 reader keeps the optional fields present on `main` at
`11cb049e`. Older reports may omit the two report-level marker fields and
the nested `mutation_offsets_0based` list. A JSON round-trip must preserve
populated fields without inserting empty ones into older documents.
The `candidate_list_truncated:` notice uses existing warnings and
limitations rather than adding JSON keys.
The contract tests cover serialization, detection of omitted rows and
isolation of list notices. They do not validate the engine or the biology.

## View boundary

Opening, previewing or rendering a report must not invoke the mutating
operation or change project state. The view should show the engine's report
and defaults, label the sequence as predicted until experimentally verified,
and keep DpnI, restriction screening and sequencing distinct.
