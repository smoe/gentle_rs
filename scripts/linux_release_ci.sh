#!/usr/bin/env bash
# Authorized, exact-source Linux validation on Glen's isolated release host.
set -euo pipefail

if [[ $# != 1 || ! "$1" =~ ^[0-9a-f]{40}$ ]]; then
  echo "Usage: bash scripts/linux_release_ci.sh FULL_CANDIDATE_SHA" >&2
  exit 2
fi

if [[ "$(uname -s)" != Linux ]]; then
  echo "Linux release validation requires a Linux host" >&2
  exit 2
fi

cd "$(git rev-parse --show-toplevel)"
if [[ "$(git rev-parse HEAD)" != "$1" || "$(git rev-parse --is-shallow-repository)" != false ]]; then
  echo "Use a full checkout at the exact candidate SHA" >&2
  exit 2
fi
if [[ -n "$(git status --porcelain --untracked-files=no)" ]]; then
  echo "Use a clean candidate checkout" >&2
  exit 2
fi

: "${CARGO_TARGET_DIR:?Set CARGO_TARGET_DIR to an absolute, run-owned target directory}"
if [[ "$CARGO_TARGET_DIR" != /* ]]; then
  echo "CARGO_TARGET_DIR must be absolute" >&2
  exit 2
fi
export CARGO_TARGET_DIR
export RUST_MIN_STACK=16777216
work="$(mktemp -d)"
trap 'rm -rf -- "$work"' EXIT

printf 'Linux release candidate: %s\n' "$1"
uname -a
sha256sum Cargo.lock
rustc -Vv
cargo -V

cargo check --locked --no-default-features --bin gentle_cli --bin gentle_mcp
cargo tree --locked --no-default-features --edges normal --prefix none > "$work/headless-dependencies.txt"
for package in arboard eframe egui egui_commonmark egui_extras gentle-gui rfd winit; do
  if grep -Eq "^${package} v" "$work/headless-dependencies.txt"; then
    echo "Desktop dependency '${package}' leaked into the headless graph" >&2
    exit 1
  fi
done
cargo check --locked --no-default-features --tests
cargo test --locked --no-default-features --test capability_registry_parity -- --test-threads=1

cargo check --locked
for feature in js-interface lua-interface script-interfaces; do
  cargo check --locked --features "$feature"
done
cargo check --locked --all-features
runner_config="$(python3 scripts/default_stack_test_runner.py --cargo-config)"
for filter in dbsnp_ materialize_variant_allele reporter_construct_handoff_ \
  variant_followup_allele_pair_ test_support::heavy_stack_tests; do
  cargo test --config "$runner_config" --locked --lib "$filter" -- --test-threads=1
done
cargo test --locked --workspace

cargo run --locked --bin gentle_dna_viewer_repro -- --list-modes
cargo run --locked --features js-interface --bin gentle_js -- --version
cargo run --locked --features lua-interface --bin gentle_lua -- --version
cargo run --locked --bin gentle_examples_docs -- --check
cargo run --locked --bin gentle_examples_docs -- parity-matrix-check
python3 scripts/check_tutorial_checkouts.py --binary "$CARGO_TARGET_DIR/debug/gentle_examples_docs"
python3 scripts/generate_clawbio_trigger_keywords.py --check
python3 scripts/generate_capability_maturity.py --check
python3 -m pytest integrations/clawbio/skills/gentle-cloning/tests/ -q

for workflow in load_branch_reverse_complement_pgex_fasta load_and_digest_pgex \
  guides_filter_and_generate_oligos digest_ligation_extract_region_minimal; do
  cargo run --locked --bin gentle_cli -- workflow "@docs/examples/workflows/$workflow.json"
done
GENTLE_TUTORIAL_BIN_DIR="$CARGO_TARGET_DIR/debug" \
  python3 -m unittest scripts.test_release_workflow_tutorials.ReleaseTutorialBinaryTests -v
GENTLE_GEL_TEST_CLI="$CARGO_TARGET_DIR/debug/gentle_cli" \
  python3 -m unittest scripts.test_gel_tapestation.TapeStationBinaryTests -v

cli=(cargo run --locked --bin gentle_cli -- --state "$work/gentle_state.json")
"${cli[@]}" op '{"LoadFile":{"path":"test_files/pGEX_3X.fa","as_id":"pgex"}}'
"${cli[@]}" op '{"SetDisplayVisibility":{"target":"Features","visible":false}}'
"${cli[@]}" op '{"SetDisplayVisibility":{"target":"MethylationSites","visible":false}}'
"${cli[@]}" render-svg pgex linear "$work/pgex.linear.svg"
"${cli[@]}" render-svg pgex circular "$work/pgex.circular.svg"
test -s "$work/pgex.linear.svg"
test -s "$work/pgex.circular.svg"

git diff --exit-code HEAD -- Cargo.lock Cargo.toml
printf 'Linux release validation passed: %s\n' "$1"
