# Claude Review Prompt: Descriptive Codon-Usage Assessment

Revised 2026-12-04 after Qwen 3.6's review. Historical pre-implementation
prompt; the supplied Claude review addressed the earlier proposal.

```text
Please critically review the revised GENtle proposal in read-only mode. Do not
edit files or memory, build, run tests, download resources, or contact other
agents. Return concise findings here. Source inspection is not test evidence.

Repo: /Users/u005069/.codex/worktrees/47dd/gentle_rs
Baseline: 2b423583, including taxonomy foundation 5ab3062d. The plan is in the
working tree. If HEAD has moved, distinguish changed facts from prior findings.

Context: codon objectives are a roadmap follow-up, not a release gate. The
owner requested a plan and review prompt, not runtime work. Codex originally
proposed descriptive assessment, a quantitative preview, separate application,
and independent acceptance. It floated an integer linear usage objective.
Qwen 3.6 pointed out the ambiguous score contract in the first slice and the
lack of evidence for the proposed objective. The revised Codex plan removes
the aggregate score and does not select CAI or any alternative objective.

Read docs/codon_optimization_plan.md and the taxonomy and synthetic-design
decisions in docs/decisions.md. Cross-check these source observations:
- crates/gentle-protocol/src/taxonomy.rs and src/engine/analysis/taxonomy.rs:
  strict profile v1 has raw counts and declared source/version/derivation;
  preparation checks exact identity and hashes, not cohort quality or a CDS.
- assets/codon_tables.json entries 1, 2 and 11 each map all 64 codons. Code 2
  is exercised by the mitochondrial test in taxonomy_tests.rs; the unknown
  code case uses 9999. The code 1 and 11 elongation strings are identical, but
  their identity and initiation rules must not be conflated.
- crates/gentle-sequence-design/src/lib.rs and conflict_search.rs: old v1 is
  code-1-only, requires a motif or explicit GC bounds and minimises edits.
  Its early-exit/pruning proofs do not justify a future usage objective.
- src/engine/analysis/sequence_design.rs, src/engine/operation_lifecycle.rs,
  src/command_execution/rna_artifacts.rs, src/engine_shell/command_parsers.rs,
  src/mcp_server.rs and scripts/test_taxonomy_codon_preparation.py: check
  separation, execution lane, and generic MCP confirmation.

Review only what remains actionable now:
1. Is C1 a useful read-only assessment as specified? Check internal codon
   counting, the exact reference count/max denominator, zero vs missing,
   no-internal-codon behaviour, scope of primary codes 1/11 and ATG admission.
   Is any declared input or fixture unnecessary for this descriptive contract?
2. Are the evidence/failure boundaries and report tests sufficient, without
   changing strict usage-profile v1, legacy design or preparation flags?
   Identify the smallest safe existing validation seam to reuse.
3. Check that the plan stops after C1 and avoids treating a review, count ratio
   or declared provenance as experimental validation. If relevant, name which
   scientific decision would need a separate owner review before C2, but do
   not choose an objective, design a solver or extend the scope now.

Return findings first, severity ordered with source references. Distinguish
verified facts from recommendations and list only blocking changes plus a
minimal revised C1 plan. Say whether C1 is ready for owner authorisation after
those changes. Do not report unrun tests, biological or release acceptance.
```
