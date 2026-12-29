# Technical finding: direct Rust test runner stack overflow

Observed 2026-12-29 on Debian forky/sid x86_64, rustc and Cargo 1.99.1.
Verification source: d184df1eafb2ca9a95c19ef03561cbe023868172.
See [acceptance record](origami-acceptance.md) for the isolated build profile.

## Observations

- The filtered Cargo suite passed. A direct invocation of its library test
  binary without the Cargo-provided stack setting aborted with a stack
  overflow in the reverse circular selection test thread.
- The same binary and filter passed with RUST_MIN_STACK=16777216, matching
  [.cargo/config.toml](../.cargo/config.toml). The normal Cargo invocation
  supplies this setting; launching an executable directly need not.

## Reproduction on Linux

Use the acceptance record environment. Locate the library test executable
in Cargo’s “Running unittests src/lib.rs” output; the suffix varies by build.
Set BIN to that executable. Run each line independently; the first command
below deliberately exercises the failure case without writing a core dump.

```sh
case_name=nanostructure_reverse_circular_selection_is_part_of_approval
(ulimit -c 0; env -u RUST_MIN_STACK "$BIN" "$case_name" --nocapture)
RUST_MIN_STACK=16777216 "$BIN" "$case_name" --nocapture
```

This narrows the symptom to test-thread stack sensitivity. It does not
identify the responsible stack frame or establish an application main-thread
fault. No minimum sufficient size was measured. No fix, global stack change,
native GUI sign-off or scientific parity failure is claimed.
