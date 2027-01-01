# QuikChange-style plasmid SNP mutagenesis: first vertical slice

## Scope

This slice supports an **in-silico correction of one selected nucleotide in a circular plasmid or sequence construct** using a narrowly scoped QuikChange-style overlapping-primer PCR plan. It does not claim to permanently correct a genomic SNP in cells.

The first slice defined the shared engine contract and deferred the specialist
view. The later GUI work is separate from the portable record changes below.

## Distinct biological steps

1. **Mutagenesis action** — design complementary overlapping mutagenic primer candidates around the requested substitution. The expected PCR product is a **nicked circular double-stranded DNA intermediate**, not a fully covalently closed plasmid. The materialized circular sequence is only a sequence-equivalent design representation. Candidate ranking exposes configurable primer-length, target-Tm and GC constraints and uses GENtle's shared primer-Tm estimator with its reported assumptions.
   This classic QuikChange-style path assumes standard, non-prephosphorylated
   primers and contains no kinase or in-vitro ligation step. Transformation
   precedes cellular repair of the two predicted strand-specific nicks. This
   must not be conflated with Q5/KLD mutagenesis, where kinase and ligase act
   on a linear back-to-back-primer PCR product before transformation.
   Each predicted nick is the junction at which plasmid-length extension has
   returned to the 5′ end of its own incorporated primer. The two junctions
   therefore lie on opposite strands at opposite ends of the overlapping
   primer-origin region; they are not arbitrary ring breaks or a double-strand
   break.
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
  still need separate review. New diagnostic rows state the evidence limit
  in `interpretation` so it travels with the counts. The notice applies to
  every row; it neither assigns an enzyme class nor predicts a sample outcome.

## Report compatibility

The portable v1 reader keeps the optional fields present on `main` at
`11cb049e`. Older reports may omit the two report-level marker fields and
the nested `mutation_offsets_0based` list. A JSON round-trip must preserve
populated fields without inserting empty ones into older documents.
The `candidate_list_truncated:` notice uses existing warnings and
limitations rather than adding JSON keys.
The contract tests cover serialization, detection of omitted rows and
isolation of list notices. They do not validate the engine or the biology.

### Review handoff: 2027-01-01 (macOS arm64)

The dated records below describe their own revisions. The local integration
at `43522d19` combines `07be8d19`, the JSON evidence in `1eb8d243` and the
report terminology work through `3e9facb7`. All six Rust files from the
terminology branch match `21d89f9b` byte for byte. The earlier 100-line
`plasmid_report_op_result_json_round_trip` function matched `78fe0e5d`,
notwithstanding unrelated gene-set changes elsewhere in the test file.
Source identity is not a test run on the combined revision.

| Review | Status on this branch |
| --- | --- |
| M1, M2 | Already in the base: public registry, shell descriptor guard, parity row and changelog. [D1 and D2](#decision-status) retain the names and distinguish the separate GUI work. |
| M3 | Partial. The existing refusal and per-row limitation are present. [D3](#decision-status) does not settle the proposed classification rules or representation. |
| M4, M8.1 | Integrated. [Four exact tests](#m4-and-m81-offline-verification) passed on the earlier branch. The existing cDNA regression was extended but not run there. |
| M5, M9, M10 | Disclosure only. The report states limits on interpretation, placement and the estimated quantity. No new heuristics or score decomposition. No M10a range was measured; reachability is unverified. |
| M6, M7 | Strict portable records, named field errors and engine re-exports are present. The request schema constant is not a new required input key. |
| M8.2 through M8.6 | The [rank and digest checks](#m82-and-m84-offline-verification-2026-12-29-macos-273-arm64) passed on `d220e7bb`. List-local omissions, unresolved annotations and five state-neutral refusal cases have dedicated coverage in source. |
| M11 | Input digest check, design-only container label and [decision record](decisions.md#methylation-markers-are-not-cleavage-evidence) present. No general marker or digest change. |

`694828ca` extends the synthetic [outer JSON test](../src/engine/tests.rs)
with both old and current CDS labels, two unresolved entries in non-sorted
order and a misspelled field on the second otherwise complete row. This
uses wire placeholders, not a planner or project.

#### Extended OpResult JSON verification (2027-01-01, macOS 27.3 arm64)

Tested clean revision `4e4283bc2a2df2ab16d63090446092fdc7ae4bb3` in a
separate checkout with private Cargo target and build directories:

```sh
cargo test --locked --offline --lib engine::tests::plasmid_report_op_result_json_round_trip -- --exact --test-threads=1
```

**1 passed, 0 failed, 0 ignored, 5,809 filtered out.** The named test
confirmed that the JSON round-trip preserves both labels and list order
and rejects the unknown nested field. The first build stopped before
test execution because Swift could not write its Clang module cache.
With cache access, the same offline command exited 0; the macOS linker
warning about `__eh_frame` was nonfatal. `Cargo.lock` stayed unchanged.

**Not run on this branch:** the library `mutagenesis` filter, registry
parity, matrix freshness, `cargo check`, native GUI and Windows checks.

#### Archived main-checkout evidence, not a branch pass

The macOS arm64 recording `4663acba-39f5-4298-9c82-e282d6bf4a59`
(2027-01-01, 01:30 +0100) had 6,015 passes, **two failures** (G12 and
glossary flags) and 20 skips. Reading its saved `test-finished` events
without running tests confirmed:

- All 38 distinct GENtle library names containing `mutagenesis` passed,
  including the named unknown-key, omission, unresolved-feature and
  state-neutral refusal checks. All three `parse_workflow_json_payload`
  tests also passed.
- All 35 `capability_registry_parity` tests passed, including the public
  registry guard. `gui_cli_mcp_parity_matrix_is_fresh` passed separately.
- `plasmid_report_op_result_json_round_trip` passed by name. That same
  name also identifies the extended test on the separate branch.

The main reflog places HEAD at `ed676f6c` when recording started, not
necessarily when the binaries were built. Neither that revision nor
`05934634` contains the added assertions. The recording cannot certify
the combined branch or replace its still-unrun checks above.

### Verification record: 2026-12-23 (macOS, arm64)

**Partial.** Source review of `main` at
`3db86c07521bbd74db95c6fba86b549ff368b68a` confirmed the report changes
merged via `a49b0718`. The following results are from earlier
`gentle-protocol` runs with `--locked --offline`, not a run on this merge:

| Source as committed | Scope | Result |
| --- | --- | --- |
| `5e1a2102` | List limits, disclosure replacement, defaults, unknown fields and v1 JSON compatibility | 5/5 passed |
| `7685cae9` | Existing v1 round-trip and new nested-list isolation round-trip | 2/2 passed |

The two runs covered six distinct tests: the original v1 round-trip ran
twice. The protocol module on `main` matches `7685cae9`, but
neither run compiled the engine re-export added in `7a857ac2` or exercised
the enclosing `OpResult` JSON. The available `gentle_cli` (build
`1798043146222`) reported source `e0cc4c19`, before the merge.

### Recorded runs reviewed 2026-12-24 (macOS, arm64)

**Partial, not a pass on `609db052`.** Offline replay of two saved Nextest
logs showed which tests actually ran:

- `4d7ad8df` started before the report merge `a49b0718`. Eight tests in
  `engine::site_directed_mutagenesis::tests` and two in
  `engine::tests::quikchange_*` passed. This does not verify the merged
  disclosure code.
- `f38ac75e` passed 26/26, including all 16 failures from the first run
  matched by test binary and name. It did not repeat either group above
  or the portable report tests. It finished before the `609db052` commit.

At `609db052` the portable module still matches `7685cae9`. The legacy
JSON check in `src/engine/tests.rs` reads a standalone report, not the
enclosing `OpResult`. Neither recording establishes that list notices
survive that outer JSON round-trip.

### Follow-up review: 2026-12-26 (macOS, arm64)

Source inspection against the 2026-12-20 review of `178dab84`. Base:
`ae05b202`. The December 23 and 24 results above predate these changes.

| Review items | Evidence or remaining gap |
| --- | --- |
| M1, M2 | Registry guard and parity entry present (`e7a0b490`); scope and limitations recorded in the changelog (`acb16603`). |
| M3 | The existing DpnI refusal uses normalized names across all three inputs. D3 confirms the evidence principle, not the proposed enzyme-specific rules or their representation. Both remain open. |
| M4 | Contrary to the review, `AminoAcids::is_start_codon` does not recognize alternative starts. Classification remains unchanged. |
| M5, M9 | The report distinguishes modeled complementarity from observed dimer formation and limits the placement caveat to the single-edit search. No new heuristics or score decomposition. |
| M6, M7 | Strict v1 records live in `gentle-protocol`; the engine re-exports them. The public names follow D1. A follow-up on `95a87af5` adds regression coverage for named constraint errors through `op`, raw workflows and wrapped examples. |
| M8 | E0 (`26add375`) adds disclosure tests and strengthens the `OpResult` round-trip from `510d205a`. M8.5 fixes a missed case: reversed outer bounds could silently exclude origin-crossing joins. M8.6 checks five invalid inputs on a live project with missing indexes and pending redo, including the operation counter, state, history and revisions. M8.1, M8.2 and M8.4 remain open. |
| M10 | The estimate's reference is disclosed (`4913c1de`, M10b). No range was measured for M10a. |
| M11 | Optional operation input `expected_template_sha256` checks current content before planning (M11a). This is not a [saved-design binding](evidence_bound_reporting_plan.md#e2-verify-saved-inputs-before-reuse). The container label (`f4fe0ac7`) and evidence boundary (`d960714c`) are recorded. |

**Not run:** local Rust builds, the library `mutagenesis` filter, the
`parse_workflow_json_payload` filter, the portable JSON and `OpResult` tests, `capability_registry_parity`,
`parity_matrix_freshness` and `cargo check`. The added regression tests
are source changes, not passes. Native GUI behavior, Windows/macOS CI and
biological validity were not assessed here.

### Output integrity and recorded coverage (2026-12-28, macOS arm64)

**M8.2: test added, not run.** The existing [preview fixture](../src/app/site_directed_mutagenesis_ui.rs)
already exercised two lengths for the omission notice, but it returned
only one row. `preview_report_ranks_across_lengths_are_stable_under_truncation`
checks both lengths and ranks 1 and 2. Rows sort by descending reported
score, then by ascending length for ties across lengths. Repeating the
preview must preserve the complete rows; reducing the limit to one must
return exactly the first row. This checks ordering, not score validity.

**M8.4: test extended, not run.** Relative to `e9773ef9`,
`quikchange_style_plasmid_mutagenesis_is_preview_safe_lineaged_and_undoable`
in [the engine tests](../src/engine/tests.rs) now checks the entire synthetic
output. Only byte zero may differ from the input. The preview and applied
report must both carry the independently pinned `expected_sequence_sha256`;
the stored bytes must equal the preview after Apply and again after Redo.
The pin covers the existing fixture's 80 ASCII bytes with no line ending.
`shasum -a 256` and `openssl dgst -sha256` agreed on the expected bytes,
without using the engine's hash helper. This is a report integrity check,
not experimental verification.

**Earlier evidence only.** Reading `cargo-nextest nextest replay -R ba3f6fe0 --status-level pass`
showed 5,898 passes and 20 skips. The local branch history places the run
between `8b110a40` and the documentation-only `e9773ef9`; this does not
establish a clean checkout or an exact lockfile. Recorded passes included:

| Scope | Passes |
| --- | ---: |
| Library names containing `mutagenesis`, including the old M8.4 test but not the new M8.2 test | 37 |
| `engine_shell::tests::parse_workflow_json_payload*` | 3 |
| `engine::tests::plasmid_report_op_result_json_round_trip` | 1 |
| `capability_registry_parity`, including the shell-to-registry guard | 35 |
| `gui_cli_mcp_parity_matrix_is_fresh` | 1 |

No new Cargo build, test, parity generation or `cargo check` was run for
these changes. The recording is not evidence for the separate protocol-crate
tests, native Windows or the new assertions.

### Interpreting rank (2026-12-28)

The v1 report now distinguishes ranking from evidence of success or of
meeting the requested temperature. This clarifies two existing `nonclaims`
without changing their number, the JSON fields or any calculation. It does
not decompose the score (M9) or establish a reachable range (M10a).
Neither a mismatch nor agreement with the default has been demonstrated.

### Offline verification of `560c3da4` (2026-12-29, macOS 27.3 arm64)

Tested `560c3da4309c2ad34a4f2da6012df64d20641097` in a clean worktree
with private Cargo outputs. The first check stopped because Swift could
not write the Clang module cache. With local cache access restored:

| Command | Result |
| --- | --- |
| `cargo check --locked --offline -q` | Exit 0 |
| `cargo test --locked --offline --lib engine::tests::plasmid_report_op_result_json_round_trip -- --exact` | 1 passed, 0 failed, 0 ignored, 5,713 filtered out |

The [round-trip test](../src/engine/tests.rs) uses synthetic JSON, not a
planner invocation. It checks an envelope without a report, a legacy v1
report and a populated report with nested list notices. Each retains its
JSON values and produces identical bytes on reserialization.

**Compiled, not executed:** the M8.2 and M8.4 tests above and
`diagnostic_restriction_change_is_optional_and_screening_is_not_verification`
(including the new wording assertions) appeared in the test binary's
symbol table but were excluded by `--exact`. No broader library, protocol,
parity, GUI or Windows checks ran in this verification.

- Unchanged `Cargo.lock` SHA-256: `bc026a386fd2c9037a6ffdffba5e83359e691e3506f9bdb61a562857b95927a5`.
- Local test binary SHA-256: `a30f81d401bcfbb6bd03b0a76aa7a59c7717c35e658790d1057b832fa197c619`.

### M8.2 and M8.4 offline verification (2026-12-29, macOS 27.3 arm64)

Tested `d220e7bb05fa20cd7526a06d429b159f3a5380b6` in a clean worktree
with private Cargo outputs. The `Cargo.lock` SHA-256 matched the value
above before and after the run.

```sh
cargo test --locked --offline --lib -- --exact --test-threads=1 \
  app::site_directed_mutagenesis_ui::tests::preview_report_ranks_across_lengths_are_stable_under_truncation \
  engine::tests::quikchange_style_plasmid_mutagenesis_is_preview_safe_lineaged_and_undoable
```

| Regression | Result |
| --- | --- |
| M8.2 | Passed. Repeated previews preserved ranked rows across lengths; truncation retained exactly the first row. |
| M8.4 | Passed. Preview and applied report matched the pinned digest. Stored bytes matched the preview after Apply and Redo; state, lineage and Undo assertions passed. |

Exit 0: 2 passed, 0 failed, 0 ignored, 5,720 filtered out (0.24 s).
The macOS linker warned about `__eh_frame` size but linked successfully.
Only these two synthetic software regressions ran, not the separate
disclosure assertions, native Windows checks or experimental validation.

### Diagnostic row disclosure (2026-12-30, M3 partial)

The [engine test](../src/engine/analysis/site_directed_mutagenesis.rs)
`diagnostic_restriction_change_is_optional_and_screening_is_not_verification`
now checks the limits on the row itself, not just the enclosing report.
Neither the December 29 runs nor the JSON test below executed this test.
The new wording has not been verified in a running engine or native UI.

### Diagnostic row JSON verification (2026-12-30, macOS arm64)

Tested `78fe0e5d22e06c12eac5c2c46b06fa312aedf2c0` in a clean worktree
with private Cargo outputs and an unchanged `Cargo.lock`.

```sh
cargo test --locked --offline --lib engine::tests::plasmid_report_op_result_json_round_trip -- --exact --test-threads=1
```

Exit 0: 1 passed, 0 failed, 0 ignored, 5,721 filtered out (0.01 s).
The macOS linker warned about `__eh_frame` size but linked successfully.
The [synthetic JSON test](../src/engine/tests.rs) preserved two distinct
`interpretation` values on their respective rows across the full `OpResult`
round-trip. Adding the unknown key `interpretaion` to an otherwise complete
second row was rejected by name. No planner, project or sequence was used.

At `0bbdea62` the test body was unchanged. This is not a test run on the
merged revision. No broader library, parity, standalone Cargo check or
native Windows verification ran as part of this check.

### CDS report vocabulary (2026-12-31, M4 and M8.1)

In `01ae8666` (base `20c45216`), the plasmid and cDNA reports share the
[substitution terms](../crates/gentle-engine/src/coding_substitution.rs).
Only the cDNA path formats protein HGVS. The plasmid report still uses
translation table 1. Its start check recognizes ATG only, unlike the
assumption in the December 20 review. An internal ATG or the first whole
codon after a partial codon is not treated as an initiator. Invalid frames
and unknown residues do not support a consequence call.

The follow-up to `01ae8666` checks all frame and table declarations before
assigning a term. It withholds only the affected CDS when the frame is
conflicting, the declared table is invalid or unsupported, or a translation
exception is present. It does not interpret additional tables or exceptions.

Regression coverage added: both strands for all six terms, offset and
unresolved CDS cases, mixed annotations in both declaration orders,
existing cDNA notation paired with its terms, and
lossless v1 JSON for both historical and current spellings. No new schema,
GUI, candidate ranking or change to saved reports.

#### M4 and M8.1 offline verification

2026-12-31, macOS 27.3 arm64. Tested `21d89f9bb437ba6873388be6c0e2f17a8b79870e`
in a clean worktree with private Cargo outputs. Both runs left `Cargo.lock`
unchanged (SHA-256 `bc026a386fd2c9037a6ffdffba5e83359e691e3506f9bdb61a562857b95927a5`).

```sh
cargo test --locked --offline -p gentle-protocol --lib -- --exact \
  site_directed_mutagenesis::tests::v1_report_preserves_original_cds_consequence_spellings --test-threads=1
cargo test --locked --offline -p GENtle --lib -- --exact \
  engine::site_directed_mutagenesis::tests::cds_consequences_use_shared_terms_in_translation_order_on_both_strands \
  engine::site_directed_mutagenesis::tests::cds_consequences_do_not_guess_initiation_frame_or_unresolved_residues \
  engine::site_directed_mutagenesis::tests::cds_consequences_withhold_only_rows_with_unsupported_or_conflicting_declarations \
  --test-threads=1
```

All four named tests passed. The protocol run preserved both old and new
v1 spellings (1 passed, 154 filtered out). The engine run checked all six
terms on both strands, withheld unsupported calls, and kept the valid row
beside conflicting declarations (3 passed, 5,756 filtered out). Both
exited 0 with no failures or ignores.

The initial engine build stopped before tests: the sandbox blocked Swift
while building `apple-metal`. The same offline command succeeded with
local Swift access, with a macOS linker warning about `__eh_frame` size.
Only newly added tests ran. The extended existing cDNA test, wider filters,
parity checks, standalone `cargo check`, native GUI and Windows were not run.

## View boundary

Opening, previewing or rendering a report must not invoke the mutating
operation or change project state. The view should show the engine's report
and defaults, label the sequence as predicted until experimentally verified,
and keep DpnI, restriction screening and sequencing distinct.
