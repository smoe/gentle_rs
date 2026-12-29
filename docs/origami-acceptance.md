# Roadmap 8 / scaffold association acceptance — 2026-12-29

Base: smoe/gentle_rs main 8b110a40df55ab82eae49cf026ac31c90905b0c4.
Both 7064975a and 4517beef are ancestors. No production code change.
Linux x86_64 Debian forky/sid, rustc 1.99.1, Cargo 1.99.1. Dedicated
worktree and target. Run from repository root with these test additions:

```sh
export CARGO_TARGET_DIR=/srv/scratch/cargo-target/origami-acceptance-20261229
export CARGO_PROFILE_TEST_DEBUG=0 CARGO_PROFILE_DEV_DEBUG=0
export CARGO_INCREMENTAL=0 CARGO_BUILD_JOBS=6
(cd test_files/fixtures/nanostructures/two_helix && sha256sum -c SHA256SUMS)
cargo test --offline --locked --lib --bin gentle_cli nanostructure
cargo test --offline --locked --lib nanostructure_reverse_circular_selection_is_part_of_approval -- --nocapture
cargo test --offline --locked --test nanostructure_association_cli_mcp -- --nocapture
cargo check -q --offline --locked
```

All three fixture checksums passed. Filtered Cargo test: 26 library and
1 CLI tests passed, zero failed or ignored; 5679 and 142 filtered out.
No unfiltered suite claim. For hash capture the built library test executable
was also invoked directly with the filter above. Without Cargo's stack setting
it overflowed; with RUST_MIN_STACK=16777216 from .cargo/config.toml it passed.
This is a test-thread portability limitation, not a native GUI run.

## Evidence map

- Explicit selection: UI test refusing implicit selection even for a single
  sequence; new reverse case includes a second sequence named M13.
- Forward compatibility and reproducibility: committed two-helix fixture.
  Reverse complement: independently transformed fixture, circular offset 7,
  all 64 positions matched after orientation and wrap. Offset 6, changed
  orientation, omitted start and start equal to length did not persist a
  record with the reviewed approval. No undo record on rejection.
- Reviewed reverse preview digest:
  `sha256:853b8e87e4c2b7c66b228746b2a116bdf9f9f0dda7e6739f203a91bac3213f36`.
- Changed design bytes, sequence and missing project reference: rejection.
  Duplicate association ID rejected. JSON round trip and Undo/Redo verified;
  reverse case also exercises ProjectState save_to_path/load_from_path.
- cadnano-v2 loss and unverifiable positions survive storage. Compatibility
  is not evidence of physical assembly. Inspector tests below are automated
  UI contracts only, not a native interactive acceptance or cross-platform run.

## Passed test names (filtered suite)

```text
test app::nanostructure_ui::tests::command_palette_opens_nanostructure_inspector_without_loading_a_file ... ok
test app::nanostructure_ui::tests::domain_traversal_respects_five_prime_direction ... ok
test app::nanostructure_ui::tests::fixture_inspection_renders_without_mutating_project_state ... ok
test app::nanostructure_ui::tests::inspector_registers_as_a_focusable_specialist_window ... ok
test app::nanostructure_ui::tests::scaffold_and_staples_are_visually_distinct ... ok
test app::nanostructure_ui::tests::scaffold_binding_never_selects_the_only_project_sequence_implicitly ... ok
test app::nanostructure_ui::tests::sequence_state_type_remains_available_to_the_view_contract ... ok
test engine::nanostructure_association_tests::approved_nanostructure_association_persists_reopens_and_round_trips_history ... ok
test engine::nanostructure_association_tests::incomplete_nanostructure_evidence_is_preserved_without_becoming_a_claim ... ok
test engine::nanostructure_association_tests::nanostructure_association_rejects_changed_sequence_design_and_missing_reference ... ok
test engine::nanostructure_association_tests::nanostructure_reverse_circular_selection_is_part_of_approval ... ok
test engine_shell::tests::glossary_nanostructure_flags_keep_explicit_scaffold_and_zero_offset ... ok
test engine_shell::tests::nanostructure_inspection_parser_and_capability_are_shared_and_read_only ... ok
test engine_shell::tests::nanostructure_inspection_rejects_bad_format_and_extra_arguments ... ok
test engine_shell::tests::nanostructure_inspection_routes_require_confirmation_without_project_effects ... ok
test engine_shell::tests::nanostructure_scaffold_association_operations_are_shared_and_classified ... ok
test nanostructure::tests::circular_scaffold_requires_explicit_orientation_start ... ok
test nanostructure::tests::geometry_length_overflow_is_an_input_error ... ok
test nanostructure::tests::malformed_cadnano_link_is_rejected ... ok
test nanostructure::tests::oversized_regular_file_is_rejected_before_json_decode ... ok
test nanostructure::tests::scadnano_and_cadnano_preserve_geometry_but_report_losses ... ok
test nanostructure::tests::scaffold_binding_marks_incomplete_routes_and_cadnano_sequence_loss ... ok
test nanostructure::tests::scaffold_binding_matches_explicit_project_sequence_reproducibly ... ok
test nanostructure::tests::scaffold_binding_reports_wrong_length_and_same_length_sequence_change ... ok
test nanostructure::tests::sequenced_loopouts_and_extensions_return_an_explicit_partial_report ... ok
test nanostructure::tests::topology_distinguishes_closure_and_geometry_binds_helix_positions ... ok
test tests::test_parse_forwarded_shell_command_routes_nanostructure_inspection ... ok
```

Verification revision: d184df1eafb2ca9a95c19ef03561cbe023868172.

## Process parity and conclusion

PASS: nanostructure_association_cli_mcp_matches_engine_after_reopen.
Forward preview: `sha256:ec537ab4aa8bfca30d3830047ea4deee3f3277abbc0992a7a86ea3894dc55ded`.
Separate local files; actual gentle_cli op and gentle_mcp stdio tools/call
with explicit confirmation. Both preview outputs contained the engine digest.
Both stored association lists, read back via ProjectState, equal the full
fresh-engine result including its association digest. Process parity tested
on the forward fixture only; not a Cartesian product of all negative cases.

The first comparison failed because the continuous engine had already run
the preview (op-2 for persistence), whereas the two-process path restarts
(op-1). This affects persisted_by_op_id and association_sha256, not the
design report or approved preview digest. The final regression tests both
lifecycles and compares entire records for equal lifecycles. Do not treat
association_sha256 as a session-independent scientific identity.

Cargo check -q --offline --locked passed. The manifest warning about
lints.cargo is unrelated. 28 distinct automated tests passed. No native
desktop interaction, experimental validation or new scientific computation.
Automated acceptance complete within that scope; native sign-off remains open.
See [next milestone, decisions and evidence](origami-inventory-review.md).

See the [separate stack finding](origami-stack-finding.md) for direct-runner conditions.
