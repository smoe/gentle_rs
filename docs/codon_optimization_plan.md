# Codon Usage: Assessment Before Optimisation

Status: C1 implemented; C2 onward deferred. Revised 2026-12-04 after Qwen 3.6's
read-only review and reconciled with Claude's review of the earlier draft.
Source inspected: `2b423583`, including taxonomy foundation `5ab3062d`.
C1 only was authorised. No new release gate or independent acceptance.
The [revised review prompt](codon_optimization_claude_review_prompt_20261204.md)
records the proposed scope before implementation.

## Decision After Review

**C1 is descriptive only.** Given a reference usage profile and a coding
sequence, report which codons the sequence contains and how often the supplied
reference observed them. Do not rank, recommend, rewrite or generate DNA.
Do not emit fixed-point weights, an aggregate score, CAI/tAI or an approval
digest. C1 can be reviewed and authorised independently of any metric.

Withdraw `relative_usage_sum_v1` as the recommended search objective. Sum
and geometric mean can rank the same candidates differently; ease of integer
arithmetic is not a scientific rationale for choosing between them. The review
did not establish how common ranking reversals or quantisation ties are in a
representative dataset. The issue is the unvalidated choice of objective, not
that a scaled ratio necessarily misrepresents an individual observation.

Claude independently recommended exact ratios and dropping the proposed sum.
C1 accepts reference family/all-codon totals and preserves the declared
derivation verbatim. The owner's scope excludes Claude's suggested top-synonym
fraction and optimisation ceiling, and there are no selected/forced codons to
classify. Profile completeness and preparation flags are unchanged. Solver and
apply findings do not authorise C2/C3.

**C2 (candidate preview) stays deferred.** CAI is not selected by default.
Any later objective needs a stated use case, defensible reference cohort and
explicit conventions for zero counts, included codons and numerical comparison.
If CAI is considered, review a separately versioned or hash-bound reference-set
record (cohort identity, selection criteria, data version and derivation).
Free-text `source`, `version` and `derivation` are sufficient to *describe* the
supplied profile in C1, not to verify that it represents highly expressed genes
or a particular strain, cell line or experimental condition. No profile v2 or
new evidence catalog is needed for C1.

## What Exists And What Does Not

| Source seam | Verified boundary |
| --- | --- |
| `src/engine/analysis/taxonomy.rs`, `gentle_protocol::taxonomy` | Existing offline host resolution and exact TaxId/code/compartment validation for bounded, hash-bound counts. `inputs_prepared` does not validate a CDS. |
| `assets/codon_tables.json` and `taxonomy_tests.rs` | The asset has 64 entries each for codes 1, 2 and 11. The bundled 1 and 11 elongation strings are identical; their IDs remain distinct. Code 2 is supported for mitochondrial preparation and tested (`TGA` translates to W); the unknown-code test uses `9999`. Neither fact widens C1 admission. |
| `assets/host_profiles.json` | Cloning and propagation host metadata, not usage counts or evidence of expression. It cannot substitute for a bound `CodonUsageProfile`. |
| `crates/gentle-sequence-design/src/lib.rs` | Existing designer is code 1 only and requires a motif or explicit GC constraint. It may stop at unchanged feasible DNA because it minimises edits, not because it has optimised usage. |
| `crates/gentle-sequence-design/src/conflict_search.rs` | Expands hard-constraint violations and prunes by edit cost. Its old proof cannot certify a different objective. |
| `src/engine/analysis/sequence_design.rs`, `gentle_protocol::sequence_design` | Existing v1 source binding, exact approval, fresh apply checks and one undoable derivation. No new caller should change its admission, wire format, approval bytes or meaning. |

The [synthetic design plan](dna_sequence_optimization_plan.md) and
[active decisions](decisions.md#synthetic-sequence-design-boundaries) remain
authoritative for landed behaviour. Historical receipts do not certify C1.

## C1: Read-Only Assessment Contract

Shared `AssessCodonUsage` through
`codon-optimization assess REQUEST_JSON_OR_@FILE`. One strict, new request and
report, `gentle.codon_usage_assessment_request.v1` and
`gentle.codon_usage_assessment.v1`. Keep preparation, reverse translation and
sequence design separate and unchanged. C1 does not call either designer.

- **Subject:** One explicit synthetic insert, inline or loaded linear uppercase
  ACGT DNA, with an explicit forward contiguous CDS, zero-based half-open
  coordinates and expected protein (without stop). Require literal initial ATG,
  a terminal stop and no internal stops, and check the declared protein against
  the resolved elongation mapping. Refuse ambiguous, joined, reverse, circular,
  partial or overlapping-CDS requests; do not infer geometry from a feature name.
- **Scope:** Primary compartment, codes 1 and 11 only. This is a narrow
  assessment policy, not a claim that other codes cannot be read, that all
  bacteria use code 11, or that alternative starts are invalid. No automatic
  conversion between 1 and 11 despite identical bundled elongation mappings.
  Keep the existing designer's code-1 and motif/GC checks intact; share only
  genuinely common validation, not synonymous choice generation or search.
- **Evidence:** Reuse the local preparation service with exact raw expected
  SHA-256 on both declared inputs. Bind resolved primary TaxId, compartment,
  code, snapshot/profile hashes and version/derivation, actual mapping/asset
  and assessed DNA/span. Do not trust a submitted preparation result or default
  to a preferred-codon list. Missing evidence, incomplete families or scope
  mismatch must withhold the assessment; distinguish them from malformed input
  and from a verified zero count. No network, automatic cache or project write.
- **Result:** Deterministically ordered rows for distinct internal sense codons
  observed in the CDS: triplet, amino acid, CDS occurrences, reference count and
  maximum reference count among its synonyms. The last two integers are the
  exact count/max ratio, not a scaled weight. Encode those two fields as
  canonical decimal strings so JavaScript readers do not round large `u64`
  counts. Include each observed family's total and the profile total across
  all 64 triplets as decimal strings, not as scores. Do not copy the full
  bound profile into the report; retain its provenance and raw hash.
  Report literal start/stop separately; exclude them and flanks
  from occurrence rows. Internal singleton codons still get descriptive rows.
  An internal codon absent from a populated reference family has numerator zero;
  an entirely unobserved family remains incomplete, not `0/0`, and is not
  smoothed. If an otherwise valid CDS has no internal codons, return
  `not_applicable` with no rows. No rank, aggregate score or expression claim.
- **Interfaces:** Use one shared read-only engine operation, bounded execution
  lane and normal parser/direct CLI/GUI Shell/generic MCP/JS/Lua/Python paths.
  Generic MCP `op` still requires `confirm=true`, even for reads. No new native
  GUI, write/export operation or widening of automatic agent context forwarding.
  Keep `optimizer_available=false` and `optimization_performed=false` on the
  existing preparation report throughout C1.

Do not add motif/GC, protected intervals or edit budgets as assessment inputs:
this route makes no edits. Such constraints matter only to a later, separately
reviewed design contract. Preserve existing file/sequence ceilings rather than
increasing them for the assessment.

## C1 Tests And Stop Gate

- Hand-crafted counts with exact ratio numerators/denominators; assert CDS
  multiplicity, deterministic order, exclusion of start/stop/flanks, internal
  singleton handling, zero within an observed family, missing family, large
  `u64` counts above JavaScript's safe integer range and an ATG-to-stop-only
  CDS. Assert no score, weights or DNA proposal keys on the wire, not even
  null placeholders.
- Check exact host/code/profile/hash binding. Cover accepted code 1 and 11,
  code 2 valid in preparation but outside assessment scope, alternative-start
  refusal and unknown code. Pin that legacy design still refuses code 11 and an
  otherwise valid no-motif/no-GC request, with existing v1 JSON and approval
  behaviour intact.
- After implementation, verify no project-content/undo change, shared parser
  and actual CLI/MCP report parity, discovery/annotation coverage, and refusal
  by generic MCP without confirmation. Document synthetic fixture provenance
  and apply repository LF/CRLF rules to any retained byte-bound fixture. Run
  focused locked tests, default `cargo check -q` and test compilation; record
  what actually ran and what remains unverified. No build is needed for this
  plan itself.
- **Stop after C1.** Review the report with a declared reference profile and
  check whether the descriptive result answers a real question before asking
  the owner to authorise anything further. Model review is not validation of the
  evidence, the code, or experimental usefulness.

C1 intentionally validates the declared CDS and protein separately from the
legacy designer. This bounded overlap leaves the legacy admission and approval
contract untouched. Before any later shared validation refactor, pin
representative legacy request and full report bytes, including the approval
digest. Those checks are a prerequisite to the refactor, not a C1 code change.

## Later Gates, Not An Implementation Specification

- **C2:** No selected objective, solver or start date. Review the intended
  use case, evidence and metric first. A bounded search cannot claim optimality
  without a valid proof; hard constraints and score comparison are distinct.
  Do not reuse the existing edit-minimum proof or assume full enumeration is
  practical for ordinary inserts: the space is the product of the legal choices.
  If a preview is eventually added, settle `optimizer_available` as software
  capability, not a particular request's readiness. Prefer documenting that
  distinction to adding a speculative readiness field to strict v1. Preparation
  would still never execute an optimiser.
- **C3:** Separate exact approval and fresh validation before any materialisation
  or undoable change. Keep exact output verification separate from search claims;
  no approval is inherited from taxonomy, assessment or the legacy designer.
- **C4:** Independent functional and scientific review on a pinned revision and
  reference profile, only if later slices are selected. Score improvement alone
  cannot validate expression, folding, function or suitability for synthesis.

## Scientific Sources

[Sharp and Li's CAI paper](https://pmc.ncbi.nlm.nih.gov/articles/PMC340524/)
uses a defined highly expressed reference set. The C1 count/max ratios are
descriptive components, not CAI. [Kudla et al.](https://pubmed.ncbi.nlm.nih.gov/19359587/)
found initiation-region folding important in a particular E. coli reporter
experiment; that result does not calibrate GENtle or generalise to every host.
The [NCBI genetic codes](https://www.ncbi.nlm.nih.gov/Taxonomy/taxonomyhome.html/index.cgi?chapter=tgencodes)
distinguish elongation assignments from permitted initiation; C1's literal ATG
restriction is a choice of scope, not an organism-wide biological rule.
