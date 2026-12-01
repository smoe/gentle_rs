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

root="$(git rev-parse --show-toplevel)"
cd "$root"
checkout="$(pwd -P)"
candidate="$1"
if [[ "$(git rev-parse --is-shallow-repository)" != false ]]; then
  echo "Use a full checkout at the exact candidate SHA" >&2
  exit 2
fi

require_clean_candidate() {
  local head status
  head="$(git rev-parse HEAD)" || return 2
  status="$(git status --porcelain --untracked-files=all --ignored=matching --ignore-submodules=none)" || return 2
  if [[ "$head" != "$candidate" ]]; then
    echo "Use a full checkout at the exact candidate SHA" >&2
    return 2
  fi
  if [[ -n "$status" ]]; then
    printf 'Candidate checkout is not clean:\n%s\n' "$status" >&2
    return 2
  fi
}
require_clean_candidate

canonical_path() {
  python3 -c 'from pathlib import Path; import sys; print(Path(sys.argv[1]).resolve())' "$1"
}

require_external_path() {
  case "$1" in
    "$checkout"|"$checkout"/*)
      printf '%s must point outside the candidate checkout\n' "$2" >&2
      return 2
      ;;
  esac
}

: "${CARGO_TARGET_DIR:?Set CARGO_TARGET_DIR to an absolute, run-owned target directory}"
if [[ "$CARGO_TARGET_DIR" != /* ]]; then
  echo "CARGO_TARGET_DIR must be absolute" >&2
  exit 2
fi
CARGO_TARGET_DIR="$(canonical_path "$CARGO_TARGET_DIR")"
temp_root="$(canonical_path "${TMPDIR:-/tmp}")"
require_external_path "$CARGO_TARGET_DIR" CARGO_TARGET_DIR
require_external_path "$temp_root" TMPDIR
export CARGO_TARGET_DIR
export CARGO_BUILD_BUILD_DIR="$CARGO_TARGET_DIR"
export RUST_MIN_STACK=16777216
export PYTHONDONTWRITEBYTECODE=1
work="$(mktemp -d "$temp_root/gentle-linux-release.XXXXXX")"
trap 'rm -rf -- "$work"' EXIT
export TMPDIR="$work"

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
python3 -m pytest -o "cache_dir=$work/pytest-cache" integrations/clawbio/skills/gentle-cloning/tests/ -q

for workflow in load_branch_reverse_complement_pgex_fasta load_and_digest_pgex \
  guides_filter_and_generate_oligos digest_ligation_extract_region_minimal; do
  cargo run --locked --bin gentle_cli -- --state "$work/workflow_state.json" \
    workflow "@docs/examples/workflows/$workflow.json"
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

require_clean_candidate
printf 'Linux release validation passed: %s\n' "$1"
