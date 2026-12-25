# M13 cartoon rendering fixture

- `NC_003287.2.gb` is the frozen NCBI RefSeq GenBank record for accession
  `NC_003287.2`. Preserve the original spacing and final blank line. The
  manifest binds the file bytes separately from the parsed sequence.
- `NC_003287.2.module_model.json` is a hand-curated display model for that
  record, not an additional set of reference annotations.
- `NC_003287.2.module_model.schematic_default_v1.svg` is the expected output
  of the module and feature-track renderer, not an experimental observation.

Retrieve the exact three files offline from the project root with
`git archive 41d0f44523ee3a23f9dde39bb73127c8218bf5cf -- test_files/fixtures/m13`
and extract the archive in a scratch directory. To regenerate only the SVG
in a disposable checkout, run:

```sh
cargo test --locked --offline -p GENtle --lib --features snapshot-tests -- --ignored --exact app::desired_construct_ui::tests::write_m13_reference_module_snapshot
```

In `src/app/desired_construct_ui.rs`,
`m13_reference_modules_render_deterministically_in_compact_and_large_native_views`
checks the input digests, compares the SVG byte for byte and exercises the
preview at two sizes. The cartoon checkout regression in
`scripts/test_tutorial_checkouts.py` checks LF and CRLF worktrees.
