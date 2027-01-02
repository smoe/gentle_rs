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

## Pinned Inspector comparison on macOS, 2027-01-02

Tested main `20a069393ef6d0b75c383b57d899ca7498ef509c`, which includes
`69b1f9dc456be3cf96803ba68df3c1e51e94c6aa` and Glen's
`45a1f3b60bd5f3f23449f996a6f6cd52c33e651e`. The Inspector source and
two-helix fixtures were unchanged from `69b1f9dc`. macOS 27.3 (26C62),
Apple silicon, native debug build `v0.1.1798896394378`.

```sh
cargo test --locked --offline --lib app::nanostructure_ui::tests::
cargo build --locked --offline --bin gentle
cargo check -q --locked --offline --bin gentle
```

Build and check passed. The macOS linker warned about `__eh_frame` size;
the desktop build and check flagged an unrelated unused `egui` import.
All nine tests in `app::nanostructure_ui::tests::` passed (0 failed,
0 ignored, 5,883 filtered out):

- `scaffold_and_staples_are_visually_distinct`
- `sequence_state_type_remains_available_to_the_view_contract`
- `domain_traversal_respects_five_prime_direction`
- `inspector_registers_as_a_focusable_specialist_window`
- `scaffold_binding_never_selects_the_only_project_sequence_implicitly`
- `command_palette_opens_nanostructure_inspector_without_loading_a_file`
- `pinned_comparison_exposes_missing_assignments_and_unknown_geometry`
- `fixture_inspection_renders_without_mutating_project_state`
- `review_history_tracks_undo_redo_and_source_checks`

The pinned test also removed both geometry digests and confirmed
`not comparable`. That case was automated, not a third native fixture.

### Native checks

Ran the same executable (SHA-256
`079d015695bef7230e328610fb3a391f50e05a4f056fbe2a1253dc609b0122b8`)
in a temporary macOS app bundle outside Cargo without `RUST_MIN_STACK`.
Used isolated profiles and a disposable copy of
`test_files/synthetic.project.gentle.json`. In **Patterns > DNA Nanostructure
Inspector**, used absolute paths under
`test_files/fixtures/nanostructures/two_helix/`, auto-detect, **Inspect**
on the scadnano file, **Pin reference**, then **Inspect** on the JSON.

| Displayed field | Reference: two-helix.sc | Inspected: two-helix.cadnano-v2.json |
| --- | --- | --- |
| Source names | 3/3 | 0/3 |
| Assigned sequences | 3/3 | 0/3 |
| Reported losses | 0 | 2 |

- **Comparison passed.** Self-comparison showed three matches. Across
  formats: topology `same`, geometry `same`, semantic digest `different`.
  Each full source path and SHA-256 matched its file and the fixture
  [manifest](../test_files/fixtures/nanostructures/two_helix/SHA256SUMS).
  Only the inspected column showed `cadnano_v2_strand_names_unavailable`
  and `cadnano_v2_sequences_unavailable`.
- **Readability passed.** At 800 x 600 the paths wrapped within their
  columns. Scrolling the report exposed both loss messages and **Unpin
  reference**. In the enlarged 1440 x 838 content area (2x Retina), the
  full comparison and action were visible together. The longer right path
  wrapped, slightly offsetting the counts, without obscuring text.
- **Controls passed.** Unpin removed the comparison but retained the
  cadnano report. Clear with both slots occupied returned to **Start here**.
  The next inspection offered **Pin reference**, not a stale comparison.
- **No approval transfer.** In a separate preview, explicitly selected
  a synthetic project record and checked the approval box without an
  association ID. Editing the path alone left the old snapshot visible.
  Inspecting the second file changed the preview digest and reset the box
  to unchecked. Storage remained disabled; no association was saved.
- **State unchanged.** Both sessions showed `Status: saved`, no title
  asterisk, `Undo 0 / Redo 0` and zero stored associations. Both exited
  normally. The project copy retained SHA-256
  `05b66a0927a789b9ad239a7eeb4bc5c632709949a446941b0d36aba7711efbd4`
  after each exit. Both design file hashes were unchanged.

This is native macOS acceptance of the snapshot comparison only. Native
Windows/Linux comparison and the full approval/persistence lifecycle were
not exercised here.
