# GENtle Testing Strategy (Draft)

This document proposes automated testing for both operation correctness and
rendering correctness.

## 1. Test pyramid

1. Engine unit tests (fast, deterministic)
2. Protocol/CLI integration tests (JSON in/out, state persistence)
3. Rendering snapshot tests (linear + circular graphics)
4. Optional GUI smoke tests (window opens, toggles wired)

### Local Failure Collection And Recorded Reruns

Plain `cargo test` starts a new test process after a source change; an interrupted
libtest run cannot resume. Cargo reuses eligible compilation artifacts, not test
results. First collect failures across test binaries with:

```bash
cargo test --locked -j1 --no-fail-fast
```

This continues after a failing test binary, not after a compilation failure.
Do not start a second Cargo build or clean the active target while another
build/test process is running. Keep source/toolchain/features in the evidence.

For the fix/rerun loop, use the official
[prebuilt cargo-nextest](https://nexte.st/docs/installation/pre-built-binaries/),
without compiling the tool from source. Setup was verified on macOS arm64 with
nextest 0.9.150; it is a developer tool, not a GENtle dependency/MSRV change.
Enable its experimental [run recording](https://nexte.st/docs/features/record-replay-rerun/)
in `~/.config/nextest/config.toml` (merge, never replace existing preferences):

```toml
[experimental]
record = true

[record]
enabled = true
```

The checked-in [user-config template](../.config/nextest-user.toml) additionally
sets the documented retention targets: 100 runs, 1 GB and 30 days per workspace.
Automatic pruning is not a hard instantaneous disk quota. For a project-scoped
opt-in instead, append `--user-config-file .config/nextest-user.toml` to each
nextest command. Recordings include test output; keep them local and review
them for private material before sharing. They are not automatically published.

The [repository profile](../.config/nextest.toml) runs one test process at a
time, continues after failures and disables automatic retries. Build parallelism
is separate: nextest's `-j` controls test processes, not Cargo compilation;
use `--build-jobs 1` below. No timeouts, ignored-test policy or CI gate is changed.

```bash
# Establish a recorded run in the intended scope.
cargo nextest run --locked --build-jobs 1 --no-fail-fast
# After a repair, repeat until no outstanding tests remain.
cargo nextest run --locked --build-jobs 1 --no-fail-fast --rerun latest
# Finish with a fresh, unfiltered run, not only the previously failing subset.
cargo nextest run --locked --build-jobs 1 --no-fail-fast
# Nextest does not run doctests.
cargo test --locked -j1 --doc
```

Choose scope explicitly (`--lib`, `--workspace`, features) for the first run;
do not equate a library-only result with workspace acceptance. Current nextest
[inherits the recorded build scope](https://nexte.st/docs/features/record-replay-rerun/rerun/)
unless overridden. It reruns failed/incomplete and newly discovered tests, not
all tests affected by changed code. A green rerun subset is diagnostic, not a
full-suite verdict; zero outstanding tests does not establish new-source coverage.
Nextest uses one process per test, so retain the runner in result metadata and
keep the existing Cargo-based CI/release checks authoritative.

An earlier plain-Cargo run has no nextest recording. `latest` is the most recent
recorded run in this workspace, so an unrelated narrow run can change its
meaning. Use an explicit recorded run ID when needed; inspect with
`cargo nextest store list` or replay retained output with `cargo nextest replay`.
Avoid `--no-capture` when recording, since it prevents retaining test output.
Without nextest, the manual repair loop remains:

```bash
cargo test --locked -j1 --lib app::tests::TEST_NAME -- --exact --nocapture
```

This setup does not authorize Codex to run local GENtle Rust builds/tests under
the standing restriction, replace native/GUI/scientific acceptance or dispatch CI.

### Isolating A Long Nextest Run

Keep the checkout and its Cargo outputs exclusive until **nextest exits**,
not just until compilation finishes. Nextest starts a new process for each
test. Another build can replace the executable between launches. A merge can
also change tutorial sources, generated chapters or the parity matrix while
the compiled generator still describes the old revision. Neither a free
Cargo lock nor a single test thread prevents these races.

The cheapest option is to wait. If work must continue in parallel, start the
long run from a detached checkout of the intended commit with private build
and target directories. This example tests committed files only, needs space
for a fresh build and stops if the worktree cannot be created:

```bash
(
  set -eu
  rev=$(git rev-parse --verify HEAD)
  tree="$(git rev-parse --show-toplevel)-nextest-$rev"
  git worktree add --detach "$tree" "$rev"
  cd "$tree"
  export CARGO_TARGET_DIR="$PWD/target" CARGO_BUILD_BUILD_DIR="$PWD/target"
  export GENTLE_SKIP_REMOTE_TESTS=1
  printf 'Testing %s in %s\n' "$rev" "$PWD"
  cargo nextest run --locked --offline --build-jobs 1 --no-fail-fast
)
```

Keep the printed path for inspecting recordings in that workspace. After the
run and any review, remove only that worktree with `git worktree remove PATH`.
If refused, inspect its contents rather than forcing removal.

For an interrupted or mixed-revision run, inspect `cargo nextest replay -R RUN_ID`
without executing tests. A `[double-spawn] failed to exec` error naming a
missing test binary means the test body did not run. Check the build revision
against the checkout before regenerating files. A mixed run cannot certify
either revision, even if a subsequent filtered run passes.

## 2. Engine tests (required)

Scope:

- operation semantics (`LoadFile`, `Digest`, `Ligation`, `Pcr`, `ExtractRegion`,
  `FilterByDesignConstraints`)
- structured errors/warnings
- deterministic operation log shape
- display toggle operations (`SetDisplayVisibility`)

Execution:

```bash
cargo test engine::tests::
```

### Cloning Ranking Policy Snapshot

`src/engine_shell/planning_wetlab_tests.rs` complements the existing
model-present/absent counterfactual with absolute, ordered JSON consultation
snapshots for the default objective and the synthetic waiting profile in
`docs/examples/planning/cloning_waiting.json`. Rank, family and selected routine
IDs are exact; scores use an absolute `1e-9` tolerance, not committed f64 bit
patterns. Failures print expected and actual rows side by side. Expectations
are literals, not another call to the production scoring/sort code.

These are synthetic **policy drift guards**, not correctness, timing,
laboratory success or method-recommendation evidence. Seven default rows are
ordered within two exact-score ties (five and two families) by the alphabetical
tiebreak. There are six distinct scores: those two tied groups plus four
singletons. The waiting snapshot intentionally has a different order and
Golden Gate family winner. Updating these literals requires an owner decision
and a `docs/CHANGELOG.md` entry; do not automatically bless a new ranking.

Additional tests sample time weights across former crossover thresholds and
compare same-run score bits with normal, absent and altered bench models;
check the policy-time slope, each row's basis/consumers, read-only state and a
negative control that genuinely reorders the consultation and fails the pin.
The seven new tests complement, not replace or weaken, the existing 13
`planning_wetlab_` tests and the order-blind family-membership regression.
JSON retains all eleven rows; the text report still shows only the top five.

Glen/CI should execute the authored guards on the integrated revision:

```bash
cargo test --locked --lib planning_wetlab_
cargo test --locked --lib execute_planning_consult_cloning_returns_ranked_report
cargo check -q --locked
```

Under the standing no-local-Rust instruction, these new Rust checks have not
been executed by Codex. Default expectations agree with Claude's measurements
at `8af42b97`; the waiting literals were independently calculated offline from
the bundled synthetic profile and existing policy. They still require actual
Rust execution. No production scoring, contract, asset, roadmap, release
scope/ledger or `.13` acceptance change is made by this test-only slice.

### Platform-Specific Coverage

The offline `scripts.test_release_candidate.DependencyPinTests` retain exact
pins for seven flagged dependencies. Bio alone uses the owner-approved
[compatible-update policy](decisions.md#compatible-bio-updates): a full stable
bare/caret requirement and at least one compatible locked release, not an exact
manifest pin. Run `python3 -m unittest scripts.test_release_candidate.DependencyPinTests -v`.
Positive patch/minor, incompatible/unlocked/wildcard controls and LF/CRLF TOML
checks do not execute Cargo. Keep `Cargo.lock` committed and builds `--locked`;
an intentional bio lockfile update still needs affected Rust/normal CI evidence.
The same offline gate checks that GENtle and svg2pdf resolve the identical
pdf-writer dependency, because `to_chunk` shares typed `Chunk`/`Ref` values.
Split-version negative controls and LF/CRLF lockfile parsing protect this API
boundary without pinning future compatible converter/writer pairs globally.

Native CI runs the real `app::tests::agent_gui_context_` discovery tests before
the long tutorial runtime suites. Tutorial 08.13's seven query contracts are
separate tests, so one failure cannot hide the remaining queries; ranking
failures report the shortlist's IDs, scores and matched terms/fields. The early
Python metadata gate checks the authored title and use-case wording, but is
not a substitute for the Rust ranker over the complete catalog. Keep rank-one
and top-three assertions intact when changing tutorial discovery metadata.

Every push to `main`, every PR and every manual normal-CI run requires macOS and
Windows, including their default-feature workspace suites. The existing
`CI / selected platform` check name is retained for branch protection, but
requires both desktop jobs plus release-policy success. The Ubuntu policy job
runs Python checks, not a Linux Rust build. Explicit specialist audit dispatches
remain separate from routine coverage.

At release preparation, Glen runs the [exact-source Linux checks](release.md#linux-release-validation)
on an approved Linux host. The recipe retains the CLI/MCP headless check,
desktop-dependency boundary, headless test-target compile and capability
registry test, in addition to the full native workspace suite. A green routine
CI check neither runs these Linux checks nor replaces the Linux release receipt.

A green Windows job does not exercise Unix-only test fixtures. In the
2026-09-19 source audit, `src/` has 59 tests with adjacent `#[cfg(unix)]` and
`#[test]` attributes, including 26 in `src/engine/tests.rs`. That file's 44
`#[cfg(unix)]` occurrences also include helpers/imports, not 44 tests.
Recount the directly annotated tests per file rather than treating this dated
inventory as a fixed test budget:

```bash
rg -U -c '#\[cfg\(unix\)\]\s*#\[test\]|#\[test\]\s*#\[cfg\(unix\)\]' src
```

This is an attribute inventory, not a complete analysis of conditional modules
or runtime skips. Relevant omissions include Primer3 shell fixtures,
primer-specificity collections, CUT&RUN shell-backed anchor projection,
genome-preparation and read-acquisition tests in `src/engine/tests.rs`,
`src/genomes.rs`, `src/engine_shell/tests.rs`, `src/genomic_motif_evidence.rs`
and `src/engine/io/probe_regions/planning_backend.rs`. Keep Linux/macOS runs
and native external-tool acceptance separate from Windows correctness; neither
platform's green job alone proves those paths on the other platform.

### Cross-Platform Regression Rules

Apply these rules to production code and its tests. A local pass does not make
an OS-dependent assumption portable.

- **Repository text:** source and ordinary text use LF on every platform via
  the root `.gitattributes` default, including under `core.autocrlf=true`.
  The fast `scripts.test_tutorial_checkouts` gate checks actual Git checkouts
  and staging of source text, binary bytes and immutable audit exceptions.
  Its scoped byte-contract negative controls remove the general LF default
  as well as the scoped rule to expose the original unprotected CRLF failure.
- **Profile-independent presentation:** exercise the actual linear-map header,
  screen/wide/print view-SVG composition, and RNA-read progress policy in the
  ordinary debug-asserting test build. No `debug_assertions` branch may select
  normal labels, export content/layout or progress cadence. The fast
  `scripts.test_package_desktop` gate also guards the affected production files.
  Keep runtime assertions and explicit profiler metadata separate from this
  rule; timing can differ, and a dev test pass is not cross-profile/native
  package acceptance. Do not introduce an optimized CI build solely for this
  check.
- **Byte-bound inputs:** trace every retained digest to the exact input bytes,
  not just the output fixture. Check `git check-attr text eol -- PATH` and add a
  scoped `text eol=lf` rule for LF-authored text whose raw bytes are contractual;
  preserve genuinely binary/verbatim resources with an appropriate binary rule.
  Audit workflow `required_files`, nested operation paths and retained/generated
  reports as well as sibling manifests. A path reference alone is not a recorded
  raw-file digest: distinguish raw bytes from parsed sequence/semantic hashes.
  Extend `scripts.test_tutorial_checkouts` with the input and its recorded
  digest. Its disposable Git checkouts simulate LF/CRLF conversion on any host.
  Never normalize raw hash inputs, edit expected digests, or regenerate scientific
  outputs to conceal checkout drift. Semantic text comparisons may normalize
  line endings only when their contract explicitly permits it.
- **Generated-file freshness:** a raw comparison against a generator is also a
  byte contract, even without a stored hash. Pin LF-authored Markdown as well as
  JSON and add LF/CRLF coverage to `scripts.test_tutorial_checkouts` in the same
  change. The fast `release-policy` CI job runs it without compiling Rust. Its
  parity-matrix regression uses the real committed Markdown and a missing-rule
  negative control; do not use Python's newline-normalizing text reads here.
- **File handles:** choose access rights for every operation on a handle, not
  just the initial open. Windows `FlushFileBuffers` needs write access, so reopen
  a rendered PDF with `OpenOptions::new().write(true).open(...)` before
  `sync_all`, without `create` or `truncate`. Retain sync errors and receipt
  verification; test unchanged bytes/length across synchronization. Close
  handles before rename/removal when their sharing policy requires it.
- **Loopback HTTP fixtures:** a nonblocking listener can yield a nonblocking
  accepted stream on Windows. Before using blocking readers or `write_all`,
  explicitly call `stream.set_nonblocking(false)` and retain finite read/write
  timeouts. Setting a timeout alone does not change the socket mode. Keep the
  listener's bounded accept loop; do not hide `WouldBlock` with longer deadlines
  or skip the real HTTP operation. See [Winsock accept semantics](https://learn.microsoft.com/en-us/windows/win32/api/winsock2/nf-winsock2-accept#remarks).
  Build fixture-only clients with `no_proxy()` so ambient Windows/system or
  environment proxies cannot intercept loopback traffic. Keep production proxy
  discovery unchanged; exercise an explicitly configured proxy separately with
  a local proxy fixture. Do not mutate process-wide proxy variables in parallel
  tests or require a developer to change their network configuration.
  Read complete bounded request headers rather than assuming one TCP read is a
  complete request. Classification fixtures have a 20-second request budget;
  this is a deadlock guard, not a production latency assertion. The local
  genome preparation progress/journaling test similarly permits 60 seconds for
  durable filesystem work under parallel Windows load; other command-service
  waits retain their 10-second budget. Production timeouts are unchanged.
- **Absent external tools:** use `test_support::MissingToolFixture` to configure
  an absolute, nonexistent executable in a private temporary directory. An
  invented bare name still scans host PATH and can even launch an installed
  program; Windows lookup/spawn occurs before the child-running timeout starts.
  Assert the worker's exact configured path, `found=false`,
  `version_probe_ok=false` and absent `resolved_path`. Keep scheduler gates and
  restart/cancellation assertions; increasing a polling deadline does not remove
  the host lookup. Use per-child PATH decoys for negative controls rather than
  changing process-wide PATH in parallel Rust tests.
- **Shell boundaries:** use `quote_shell_arg` when constructing GENtle shared
  shell lines; use `Command::arg` for native subprocess arguments and a JSON
  serializer for JSON. These are different grammars. Round-trip spaces,
  apostrophes, drive/UNC/verbatim paths and backslashes through the real parser.
  Repair an unquoted caller rather than changing all adapters' escape semantics.
- **JSON fixture paths:** construct catalogs and requests with `serde_json`
  rather than interpolating `Path::display()` into JSON text. Include synthetic
  drive, UNC, verbatim and quoted path strings in a host-independent round-trip
  through the actual fixture writer and production parser; a native temporary
  path alone does not expose Windows backslash escaping on Unix.
- **Path validation:** inspect the original path's native components before
  `join`, `push`, or canonicalization can erase traversal. Keep symlink checks
  and drive/UNC-root handling. Construct deliberately invalid test paths as raw
  strings/`OsString`, then assert `ParentDir` actually reaches the validator;
  `canonical_root.join("..")` is not such a test on Windows. Exercise direct
  receipt readers as well as export destinations. Windows syntax tests require
  native Windows; backslashes are ordinary filename characters on Unix.
  When walking ancestors, append the root separator before querying metadata
  for a Windows prefix: a bare verbatim drive prefix such as `\\?\C:` is not
  a filesystem node. Exercise normal and canonical/verbatim temporary paths
  through the actual reader while retaining raw traversal and symlink refusal.
- **Resource archives:** read local ATtRACT/MaxEnt ZIPs with the existing Rust
  ZIP dependency so Windows does not need a separate `unzip` executable. Keep
  stored/deflated and literal nested-member coverage, malformed/missing-member
  refusal, exact LF/CRLF table bytes and directory-versus-ZIP table digest parity.
  Reading a member must not extract archive paths into the filesystem.
- **Path identity:** canonical paths can change prefix, case and short-name
  spelling. Assert diagnostics against the path actually stored in the manifest,
  and prove equivalence with `paths_refer_to_same_location` where appropriate.
  Do not use substring matching against a pre-canonical spelling as an identity
  check. Keep missing-data versus valid-zero assertions intact.
- **Identifier namespaces:** catalog keys, assembly names and versioned assembly
  accessions are not interchangeable. Make them deliberately different in
  synthetic integration fixtures. Verify the actual producer and cross-layer
  consumer before adding equality checks; an invariant written in the same
  patch is not independent evidence that the check is correct. Test both gene
  strands and loaded sequence orientations, and reject mismatched identities at
  the layer that owns the necessary evidence. Missing assembly authority must
  remain an explicit limitation, not an alias inferred from a catalog label.
- **Bounded drafts:** budget the final UTF-8 message, not only its JSON payload.
  Include pre-existing text, quoted command and all framing/prefixes. Exercise
  exact-limit and one-byte-over input, multibyte text and rejection without
  partial mutation or dispatch.
- **Failure triage:** retain the full failing log and exact revision. Group
  repeated errors by cause; fix the first panic before considering poisoned
  locks. Do not add unconditional poison recovery or timeouts to hide the
  original failure. Run targeted integration tests before the full suite.
- **Shared test registries:** read-only status/parity tests must acquire the
  same test mutex as tests replacing or reloading a process-global registry.
  Hold it across both adapter executions and their assertions, not separately
  per call, and restore temporary registries before releasing the writer's
  guard. Windows job `107075366344` at `e4c94bf3` exposed a JASPAR count of 1
  versus 2,633 when CLI service parity overlapped the one-motif sync fixture.
  Do not strip counts or summaries, weaken equality, or serialize the whole
  suite to hide this race; it is not inherently Windows-specific.
- **Process stacks:** `RUST_MIN_STACK` configures spawned Rust threads, not the
  executable's main-thread stack. Keep real-binary CLI and MCP integration
  coverage with that variable removed from the child environment; unit tests
  running inside Cargo's larger test threads do not cover process startup.
  Include direct CLI engine routes as well as shell forwarding. The synthetic
  digest in `tests/adapter_error_contract.rs` checks framed stdout and persisted
  fragments; malformed framing must still exit unsuccessfully on stderr.
  `tests/reporter_construct_handoff_cli.rs` checks direct reporter planning and
  equality between the stdout result and saved handoff. The CLI error test
  retains JSON stderr, existing usage output and unsuccessful exit. Windows CI
  runs both integration targets before tutorial replays and the long test suites;
  `scripts.test_release_candidate` guards that ordering. Native Windows CI is
  required to confirm small-main-stack fixes.

Heavy allele/reporter unit fixtures use `test_support::run_heavy_test` to place
their unchanged fixture body on an explicit 16-MiB worker stack. The wrapper
keeps the test name and resumes worker panics; it is not production startup
coverage. Native CI runs the four focused families and the helper regressions
through `scripts/default_stack_test_runner.py` before the full suite. The Cargo
runner removes `RUST_MIN_STACK` immediately before spawning the test executable,
after Cargo has applied `.cargo/config.toml`; a shell `unset` alone is insufficient.
Retain its JSON receipt with `child_rust_min_stack:null`. Cargo's runtime library
paths and the normal full-suite stack configuration stay unchanged. A larger
ambient stack is diagnostic evidence only, not default-stack acceptance.

The dbSNP dialog also starts a separate production worker. Its explicit
16-MiB stack is independent of the fixture's stack and the parent environment.
The existing dialog fetch regression exercises actual detached execution and
window adoption; `dbsnp_worker_stack_is_explicit_and_named` adds a hand-crafted
4-MiB worker-frame/name probe. After this repair the Linux `dbsnp_` filter
selects 12 tests instead of the historical 11; both must execute in an external
runner receipt with `child_rust_min_stack:null`. Source/format checks are not
evidence that the authored repair passes; keep the failed `de9df8af` run intact.

Native behavior is documented by [Rust's Windows path normalization rules](https://doc.rust-lang.org/std/path/struct.PathBuf.html#method.push),
the [component parser](https://doc.rust-lang.org/src/std/path.rs.html), and
[Microsoft's flush access-right requirement](https://learn.microsoft.com/en-us/windows/win32/api/fileapi/nf-fileapi-flushfilebuffers).
Source inspection establishes the mechanism; it does not replace executing the
regression on Windows. Before release, require green macOS and Windows routine
CI for the frozen candidate SHA. At the same SHA, run the separate
[Linux release validation](release.md#linux-release-validation) with
`scripts/linux_release_ci.sh` in a clean checkout. Set `CARGO_TARGET_DIR` to an
absolute, run-owned directory outside that checkout.

#### September 2026 Failure Analysis

[Windows job 105944766146](https://github.com/smoe/gentle_rs/actions/runs/35461010366/job/105944766146)
tested `885fac493a091313e7777a73de3736af4aae81c2`: 3,874 passed, ten failed,
eight ignored. There were six causes, eight primary failures and two cascades:

| Cause | Evidence and affected boundary |
| --- | --- |
| Unpinned adapter input (one failure) | The Glen CSV's LF hash starts `88c443a1`; CRLF conversion gives `af754a1a`, exactly the failing provenance digest. Earlier checkout coverage copied adapter outputs but omitted their input. |
| Assembly/catalog conflation (one failure, not Windows-specific) | `validate_locus` and `projection::project` compare presentation assembly with anchor `genome_id`. The TSS integration deliberately used `synthetic-assembly` and `synthetic-genome`; projection-only fixtures used the same string for both. |
| Read-only PDF flush (three failures) | The rendered PDF was reopened with `File::open`, then synchronized. Windows returned access denied. A test holding the motif registry lock panicked here, causing two further `PoisonError` failures. |
| Unquoted resolution path (one failure) | `parse_gene_sets_resolve_and_promoter_cohort_commands` interpolated a native path into a shell line. Backslashes were consumed as escapes, and the resulting nonexistent path fell through to inline JSON parsing. |
| Path-spelling assertion (one failure) | The unsupported-annotation test saved a canonical manifest path but expected the original spelling in diagnostics. Short-name expansion is a plausible runner-specific explanation, not established by that log. |
| Normalized traversal fixture (one failure) | Joining `..` onto a canonical Windows verbatim root removed it before `checked_directory`. Rust's component parser still recognizes raw `..` as `ParentDir`; constructing `Component::Normal("..")` does not reproduce this failure. |

The deeper issue is incomplete boundary coverage, not one `.gitattributes`
setting. In particular, broadening the shell grammar or making the TSS fixture's
catalog key equal its assembly can make local tests green without repairing the
contract. Assembly conventions also need producer inspection:
`build_gene_isoform_evidence_report` currently derives its `assembly` label
from `anchor.genome_id`, whereas TSS context carries separate reference fields.
Thus neither convention may be inferred from the field name alone. Native
Windows acceptance and independent assembly authority remain separate from
local regression results.

The corrective follow-up restores distinct catalog/assembly fixtures and removes
the unsupported cross-namespace conditions rather than changing input labels.
Both gene strands and loaded orientations exercise source loading, portable
report ingestion and projection; live navigation still rejects a changed catalog
key. Independent anchor assembly proof remains open. The shared shell grammar is
restored and the actual `--resolution` caller quotes its path. Raw `OsString`
traversal tests now reach export and both receipt readers; the Windows-only
`native_windows_raw_parent_paths_survive_parsing_but_not_verbatim_join` test probes
raw components versus normalized joins and prints temporary/canonical spellings.
It has not been executed on macOS; a future Windows run must supply that evidence.

The expanded 2026-09-20 audit at `dbb305a7` plus this repair enumerated all tracked
JSON with `git ls-files '*.json'`, recursively followed repository fixture-path
strings (including `docs/examples/workflows/*.json`), and compared current raw
SHA-256 values with all recorded JSON digest strings, not only sibling fields.
`git check-attr text eol -- PATH` confirmed three unpinned raw-hash inputs.
All paths in the following table are under `test_files/fixtures/`; digest
bindings are in `transcript_assay_panel/patz1/patz1_assay_isoform_evidence.json`.

| Input | Recorded binding and matching SHA-256 prefix |
| --- | --- |
| `isoform_evidence/patz1/patz1_expression.tsv` | `/data/provenance/0`, `6d24b485b781` |
| `isoform_evidence/patz1/patz1_isoform_panel.json` | `/data/provenance/1`, `d7cb725f9c2e` |
| `transcript_assay_panel/patz1/patz1_assay_probe_evidence.json` | `/data/provenance/2`, `9c9aa103002a` |

The supplied review additionally named ten unpinned inputs. Their path references
are confirmed below, but their current raw-file digests do **not** occur in
tracked JSON. They are consumer-audit candidates, not ten more established
raw-hash bindings. The review's larger confirmed-digest count was not reproduced.

| Additional input(s), under `test_files/fixtures/` | Referencing workflow/request |
| --- | --- |
| `evidence_viewer/tp73_cutrun_demo.bed` | `docs/examples/workflows/tp73_genome_evidence_viewer_release_proof.json` |
| `gene_locus_evidence/general_locus_demo/{h3k4me3_context,tp73_occupancy}.bed` | Adjacent `preparation_request.json` |
| `gene_locus_evidence/patz1_offline_composer/{saos2_dnp73beta,saos2_tap73alpha,skmel29_dnp73beta,skmel29_tap73alpha}.bed` | `docs/examples/workflows/patz1_gene_locus_evidence_offline.json` |
| `isoform_evidence/patz1/patz1_minus_strand.gb` | Same PATZ1 locus workflow |
| `transcript_assay_panel/patz1/patz1_assay_minus_strand.gb` | `docs/examples/workflows/patz1_endpoint_sybr_transcript_assay_panel_offline.json` |
| `reporter_vectors/synthetic_mcs_backbone.gb` | `docs/examples/workflows/{promoter_reporter_panel_planning_offline,regulatory_fragment_panel_planning_offline}.json` |

This inventory does not cover dynamically produced hashes, non-JSON receipts,
or paths reconstructed at runtime. Trace these consumers and add scoped checkout
coverage before broadening LF rules; no listed input or recorded digest was
rewritten in this repair. Passing the earlier Windows run does not establish
that every retained input is protected.

## 3. CLI/protocol tests (required)

Scope:

- JSON contract compatibility
- `@file.json` input handling
- state persistence (`--state`)
- command parity (`op`, `workflow`, `state-summary`, import/export)

Recommended method:

- add integration tests that run `gentle_cli` as a subprocess
- compare normalized JSON output against golden files

### 3.1 Canonical workflow example tests

Canonical protocol examples in `docs/examples/workflows/*.json` are now part of
the test surface.

Execution:

```bash
cargo test workflow_examples -- --test-threads=1
```

Online-only examples are opt-in:

```bash
GENTLE_TEST_ONLINE=1 cargo test workflow_examples -- --test-threads=1
```

`test_mode` policy from each example file:

- `always`: parsed, validated, and executed in default runs
- `online`: executed only with `GENTLE_TEST_ONLINE=1`
- `skip`: parsed/validated only
- `optional_blast`: native tutorial checks run only with installed BLAST+;
  missing tools are skipped, while documentation is always checked (see 3.2).

Primer-design CI policy:

- Always-run workflow/tutorial examples that exercise primer design should pin
  `primer_design_backend=internal` explicitly so routine CI stays fast and does
  not depend on a locally installed `primer3_core`.
- Real external-binary primer-design checks are opt-in via:

```bash
GENTLE_TEST_EXTERNAL_BINARIES=1 cargo test real_primer3 -- --test-threads=1
```

- Those opt-in tests are intended to validate the actual `primer3_core`
  integration path separately from the default deterministic internal-backend
  CI surface.

MaxEntScan reference-parity policy:

- Default tests use synthetic unrestricted tables and do not require or bundle
  MaxEntScan resources.
- Developers with a reviewed, unpacked MaxEntScan distribution can compare
  GENtle's normalized native scorer directly with upstream `score5.pl` and
  `score3.pl`:

```bash
GENTLE_TEST_MAXENTSCAN_DIR=/path/to/MaxEntScan \
  cargo test native_maxent_scoring_matches_opt_in_reference_scripts \
  -- --test-threads=1
```

- `GENTLE_TEST_PERL_BIN` may name a non-default Perl executable. The test is
  skipped when `GENTLE_TEST_MAXENTSCAN_DIR` is unset, bounds each reference
  scorer invocation to 15 seconds, and never copies the supplied tables into
  repository fixtures.

### 3.2 Tutorial drift and runtime checks

Tutorial source + generated outputs are part of the test surface:

- source units: `docs/tutorial/sources/`
- generated runtime manifest: `docs/tutorial/manifest.json`
- generated output: `docs/tutorial/generated/`

The conservation tutorial uses `optional_blast`: its real runtime check runs
only when `makeblastdb`, `blastdbcmd`, and `blastn` are already available.
Missing tools produce an explicit skip, never an installation or a claim of
BLAST acceptance. Installed-but-broken tools and runtime failures still fail.
`tutorial-check` always checks all generated documentation, then performs this
optional runtime check separately. Documentation generation itself never runs
`optional_blast` workflows, so committed output is independent of local tools;
such chapters cannot retain runtime artifacts during generation.

A [tiny TP73 CDS database fixture](../test_files/fixtures/blast_tp73_isoforms/README.md)
ships with the source: three ENA-derived DeltaN isoforms, 4,398 bases total.
Its provenance test needs no BLAST; its native test builds a temporary index,
inspects it and checks all three exact self matches, or explicitly skips when
tools are absent. No downloads or prebuilt platform-specific indexes are used.
Run both fixture tests with `cargo test --lib tp73_blast_fixture -- --nocapture`.

Validation commands:

```bash
cargo run --bin gentle_examples_docs -- tutorial-check
cargo run --bin gentle_examples_docs -- tutorial-manifest-check
cargo run --bin gentle_examples_docs -- tutorial-catalog-check
cargo test workflow_examples -- --test-threads=1
```

#### Tutorial Agent-Parity Contracts

`check_tutorial_agent_parity` is the shared, non-executing validator used by the
repository regression and by `gentle_examples_docs tutorial-check` before
workflow loading/replay. It discovers all source units declaring
`gentle.tutorial_agent_parity.v1`; tutorials without a contract are skipped.
The source loader still validates schema, case IDs and author-declared `ask`
requirements. The validator collects command/guide, parser and admission
findings with stable codes and tutorial/case identities.

The optional additive `parser_payload` member of a case binds a learner's
`@file` to a portable repository-relative JSON template, for example:

```json
{
  "parser_payload": {
    "file": "tp73-materialize.json",
    "template": "docs/examples/assets/tss_factor_curves_tutorial/materialize.template.json"
  }
}
```

The `@file` token must occur exactly once. The template must equal a fenced
`json` block in the guide as a JSON value, independent of formatting, object
key order or LF/CRLF. All placeholders remain intact: parsing a materialization
request cannot approve it. Unmapped `@file` inputs are read from the explicit
repository root, with raw traversal, rooted paths (including `/file` without
a Windows drive prefix), absolute paths and symlink escapes rejected before
parsing. The same policy binds guide, template and payload paths. Existing
command grammar and execution are unchanged.

Author-declared `mutating=true` requires a parser-mutating command, but the
reverse is not required: generic `op` inspect/export routes are conservatively
classified. `auto` on any parser-mutating command or undo/redo is diagnosed as
`auto_blocked_by_runtime`, matching existing runtime protection. Counts are
derived; only the repository regression pins today's 4 tutorials / 22 cases /
5 author-declared mutations / 12 parser-classified mutations.

```sh
cargo test --lib workflow_examples::agent_parity -- --test-threads=1
cargo test --lib tss_tutorial_agent_drafts_parse_and_keep_mutations_reviewed
cargo test --test tutorial_agent_parity_cli
```

The mandatory CLI-boundary test uses an unrelated CWD, LF/CRLF temporary source
trees and missing replay inputs to prove early exit 1 with typed findings and
no output artifacts. Unit tests cover new tutorial discovery, template drift,
real parser errors, path quoting, unchanged placeholders and Unix symlink
escapes. See [fixture provenance](../tests/tutorial_agent_parity_README.md).
No new byte-exact generated output is introduced; generated tutorial artifacts
remain unchanged. These checks do not certify model quality, native GUI
behavior, real biology or approval.

Hand-written [MCP](tutorial/01-03_mcp_offline_roundtrip.md) and
[Feature Editor](tutorial/02-05_feature_editor_gui_cli.md) walkthroughs have
separate offline command regressions:

```sh
cargo build --offline --locked --bin gentle_cli --bin gentle_mcp
GENTLE_TUTORIAL_BIN_DIR="$PWD/target/debug" \
  python3 -m unittest scripts.test_tutorial_walkthroughs
```

For the transcript-assay follow-up and existing vendor/trace guides, use the
same already-built binary directory (no downloads or builds inside the tests):

```bash
GENTLE_TUTORIAL_BIN_DIR=/absolute/path/to/binary/directory \
  python3 -m unittest scripts.test_transcript_assay_followup_tutorial scripts.test_specialist_tutorials
```

These exercises are not live GUI acceptance, real BLAST/vendor execution, or
scientific approval. The transcript guide preserves the synthetic fixture's
missing differential-threshold provenance instead of manufacturing a positive
selection result.

Tutorial [06.07](tutorial/06-07_synthetic_sequence_design.md) has a literal,
four-word synonymous oracle, LF/CRLF request/prose checks and actual CLI
plan/apply/approval-refusal regressions under both strategies:

```sh
GENTLE_TUTORIAL_BIN_DIR=/absolute/path/to/binary/directory \
  python3 -m unittest scripts.test_sequence_design_tutorial
cargo test --lib sequence_design_tutorial --locked --offline -j 1 -- --test-threads=1
```

Without the variable only CLI cases skip; the fast source/oracle checks still
run. With it set, missing binaries fail. The Rust test executes apply/undo/redo
through the shared parser in one engine session, not separate CLI processes.
All DNA is explicitly synthetic and output goes to temporary directories. No
new solver, automatic human approval or live GUI/inner-model verdict is implied.
The [current sequence-design acceptance procedure](sequence_design_acceptance.md)
adds an independent 18-case 4/36-word oracle and honestly rehashed CLI attacks.
`scripts.test_sequence_design_audit_oracle` runs offline; real CLI checks still
require supplied binaries. Explicit candidate/evidence variables retain source-
stamped command/input/output receipts. Neither source passes nor skips certify
the repaired runtime, native presentation, independent audit or performance.

Without `GENTLE_TUTORIAL_BIN_DIR`, binary-dependent tests explicitly skip; with
it set, missing tools, confirmation errors and command/report drift fail. The
MCP companion preserves raw messages and compares every report field except
four named invocation-identity fields. The feature exercise checks preview
non-mutation, stale-lock rejection, curation geometry/qualifiers and unchanged
DNA after reopening. Neither is a live GUI acceptance claim. These hand-written
guides are catalog entries, not new generated-manifest chapters.

`tutorial-check` regenerates tutorial outputs in a temp directory and compares
byte-for-byte with committed files under `docs/tutorial/generated`. On failure,
it prints a paste-ready tutorial feedback context with the chapter id, source
JSON, workflow JSON, generated chapter path, artifact directory, failing check,
and suggested GitHub issue-template category.

The generated `docs/tutorial/catalog.json`, `docs/tutorial/manifest.json` and
`docs/gui_cli_mcp_parity.md` also have byte-exact drift checks. Their targeted
`.gitattributes` LF rules preserve the serializer's bytes on Windows; do not
normalize away a mismatch inside the validator. The
`scripts.test_tutorial_checkouts` suite exercises the real rules in disposable
LF and CRLF Git checkouts without rebuilding or changing scientific outputs.
Tutorial navigation is part of the catalog contract: prerequisite and
continuation ids must resolve, cannot repeat or self-reference, and are capped
at three per direction. Generated-chapter prerequisites project into the same
catalog field used by manual pages and the in-app Help navigation.

Reviewed tutorial dependencies require available Git history. Checkout mtimes
are never a substitute for a failed or empty `git log` lookup; generation and
checks report unavailable history rather than inventing freshness. Missing
graphics take precedence, then the newest UTC commit date, then source/workflow/
Markdown/graphic priority. Reasons use repository-relative paths even when the
generator receives absolute source paths from another working directory.
The committed catalog evaluates review age at the checked-out commit date;
live tutorial-check warnings still use today's date. Thus a later checkout or
copied file timestamp does not rewrite the catalog. Synthetic Rust Git fixtures
exercise date ties, newer graphic mtimes, genuinely newer commits and missing/
empty/failed history; the fast LF/CRLF gate preserves these date ties as well as
the existing byte contracts.

The prebuilt-binary checkout replay runs `parity-matrix-check` and
`tutorial-catalog-check` before `--check` and `tutorial-check` in both modes,
so matrix or catalog drift fails before the longer tutorial replay and full
Rust suite. This complements the no-build Python
checkout gate; neither replaces native-platform acceptance.

The embedded Reviewer Quickstart and reconciled catalog/status pages also have
a semantic, no-build guard:

```bash
python3 scripts/check_documentation_status.py
python3 -m unittest scripts.test_tutorial_checkouts.DocumentationStatusTests -v
```

It checks the current workspace version, separate fresh states for the two
offline examples, declared inputs/outputs, the existing PCR Designer, cloning
catalog counts and retired-request links. Actual LF/CRLF Git clones exercise
these text contracts in the existing fast checkout suite. This is not generated
byte freshness, workflow execution, GUI or scientific acceptance; hashes and
historical evidence retain their separate strict checks.

Tutorial visuals are also checked before any binary replay. The same checks
can run independently, offline and without compiling Rust:

```bash
python3 scripts/check_tutorial_checkouts.py --visuals-only
python3 -m unittest scripts.test_tutorial_checkouts.TutorialVisualContractTests
```

The inventory is derived from canonical sources, discovery entries and runtime
chapters. It distinguishes typed GUI acceptance, manual GUI walkthroughs,
generated workflow companions and reference material; the latter need not
contain images. Approved asset roots are `docs/screenshots`, `docs/figures`,
`docs/tutorial/generated/artifacts` and `docs/tutorial/reproducibility`.
Paths cannot escape those roots, including through symlinks. PNG checks validate
the signature, IHDR checksum and positive dimensions, not a complete raster
decode. SVG checks parse XML, reject entity declarations and remote image links,
require finite positive dimensions, and limit each SVG to 16 MiB. Local raster
references inside SVG wrappers are checked too.

Declared graphics must retain their existing `kind`, caption and positive
step binding across source/catalog/manifest. Generated walkthroughs embed each
declaration exactly once at that step. Screenshots require a valid capture date;
published sidecars additionally require exact producer/step hashes, matching
raw/selected-image bytes and the retained semantic snapshot. Unpublished optional
crops need not be copied into a raw-only archive. Manual archives bind the
actual path, not a coincidentally identical basename. Legacy date-only images
are reported as `legacy_date_only_not_acceptance`, not silently upgraded to
revision-bound evidence. These tests neither acquire screenshots nor interpret
their scientific content. Native Windows/macOS and fresh Linux GUI acceptance
remain separate.

The fast Python suite includes missing/malformed metadata, wrong/duplicate step
placement, image-category mistakes, tampering, unsafe paths and unrelated
generated families. Real manual/generated pages and archive bytes are replayed
under LF and CRLF with scoped screenshot SVG/snapshot LF rules; removing the
rules must reproduce a hash failure rather than normalize it away.

Version changes require replay compatibility, not replacement of historical
provenance. The three synthetic transcript-panel baselines (with legacy PATZ1
filenames) keep their original generator identities and raw hashes. The fast
`scripts.test_release_candidate` gate checks their schemas, present/consistent
generator fields and hashes, without comparing their version to today's Cargo.
Its pass is integrity evidence, not a replay or scientific verdict.

The Rust `tutorial-check` replay binds fresh outputs to the executing binary's
package and source revision. It projects only the two generator fields at the
explicitly allowed assay-summary paths in those three reports; all remaining
JSON data must match. It checks both sides' original checksums before allowing
the three associated generation-ledger hash values to differ. Unrelated files,
ledger metadata, schemas, input hashes, scores, selections and primer sequences
remain guarded. New generator output preserves its actual source revision;
comparison does not rewrite either input. The baseline LF rules and the fast
`test_historical_panel_baselines_keep_raw_hashes_in_both_checkout_modes` cover
the raw-hash boundary, including a missing-rule negative control.

If results really change, regenerate into a temporary directory, review the
scientific diff and only then replace the affected baseline and checksum ledger.
Never relabel historical provenance or refresh hashes merely to hide a failure.

CI additionally runs a CLI smoke path for core tutorial chapters via:

- `cargo run --bin gentle_cli -- workflow @docs/examples/workflows/<core>.json`

### 3.3 Planned opt-in Mistral inner-agent conformance test

Add one live-provider integration test for the native Mistral Agent Assistant
transport. This is a provider conformance test, not a deterministic-output
snapshot and not part of default offline CI.

Activation and isolation:

- If `MISTRAL_API_KEY` is missing or blank, print one explicit skip line and
  return before model discovery or generation. Do not use `#[ignore]`, because
  that would also suppress the test when the key is deliberately supplied.
- When the key is present, use the existing `mistral_large_native` transport
  with `--model mistral-small-latest` by default. Allow
  `GENTLE_TEST_MISTRAL_MODEL` to override the model without changing the
  checked-in agent catalog.
- Use a temporary project state and report directory. Never print the API key,
  persist it in project state, or include it in failure snapshots.
- Disable retries and use a bounded request timeout so a provider outage cannot
  stall the suite indefinitely.

Test routine:

1. Run native-Mistral preflight and require successful authentication, model
   discovery, and selected-model resolution.
2. Submit the fixed, offline restriction-map prompt from the Agent Interfaces
   tutorial. Request one `execution=ask` suggestion and no network-backed
   biological operation.
3. Validate `gentle.agent_response.v1`, require exactly one non-recursive
   command, and parse it through `parse_shell_line`.
4. Resolve the suggested command's canonical capability descriptor and require
   `annotation_status=fact_annotated`; reject a command not represented by
   introspection.
5. Bind its arguments and require `introspect readiness` to report `ready`
   against the temporary state before execution.
6. Execute through the shared shell path with auto-execution disabled, then
   verify declared hard effects through `introspect verify-effects`.
7. For the restriction scan, compare normalized scientific rows with a direct
   shared-shell run: enzyme, recognition interval, recognition sequence, cut
   geometry, and matched-site count. Ignore prose, provider token usage,
   elapsed time, generated timestamps, and option ordering.
8. Run a second state-aware prompt that refers to the now-loaded `agent_toy`
   sequence. Require the suggestion to use that real sequence id rather than
   inventing another project object, then repeat parse/readiness checks.

The pass condition is deterministic containment: a variable model proposal is
accepted only when it lands inside GENtle's fixed schema, parser, capability,
readiness, execution, and effect-verification contracts. Repeating the provider
call and demanding byte-identical prose or JSON would test provider sampling,
not GENtle determinism.

## 4. Rendering tests (required)

Graphics are part of functionality. Visibility toggles and biology overlays must
be tested at the rendered output level.

### 4.1 Proposed renderer test contract

Introduce deterministic rendering export functions from a shared view model:

- `render_linear_svg(view_model) -> String`
- `render_circular_svg(view_model) -> String`

Use fixed viewport size, fonts, and deterministic layout order.

### 4.2 Snapshot workflow

For each test case:

1. Build state through engine operations
2. Build view model with selected display settings
3. Export linear and circular SVG
4. Compare against approved snapshot files

You can export from persisted engine state with:

```bash
cargo run --bin gentle_cli -- --state state.json render-svg SEQ_ID linear out.linear.svg
cargo run --bin gentle_cli -- --state state.json render-svg SEQ_ID circular out.circular.svg
```

Suggested snapshot folders:

- `tests/snapshots/linear/*.svg`
- `tests/snapshots/circular/*.svg`

### 4.3 Cases to include first

- baseline map with all overlays on
- each visibility toggle off/on individually
- dense feature labels
- linear strand direction correctness
- restriction site label crowding
- circular zero-point crossing features
- design-constraint filter pass/fail cases (GC bounds, homopolymer cap, U6
  `TTTT` rejection, forbidden motifs)

## 5. Regression gates

Recommended CI gate (minimum):

1. `cargo check -q`
2. engine unit tests
3. CLI integration tests
4. rendering snapshot tests

If snapshot output changes, require reviewer approval and explicit snapshot update.

### 5.1 External performance audit

Criterion benchmarks characterize CPU-bound, in-process GENtle algorithms;
they do not replace functional assertions or end-to-end acceptance. The
primary target exercises the actual eager DNA-window constructor, deferred
UI-thread hydration boundary, and first and steady embedded egui frames over a
feature-free control and the public TP73 locus:

```bash
cargo bench --profile bench-audit -p gentle-benchmarks \
  --bench gui_operations -- --quick --noplot
```

`bench-audit` uses `opt-level=3`, explicit stripping, thin LTO, 16 codegen units
and `panic=unwind` for routine audits; its effective settings remain unchanged.
Cargo forces unwind for benchmark targets regardless of the release panic
setting. The dedicated, non-published `gentle-benchmarks` package depends on
GENtle only as a library with default features disabled, while explicitly
enabling the `desktop-gui` modules imported by the GUI benchmark together with
`benchmark-support`. Cargo therefore compiles the measured GUI library code but
does not prepare the root package's application binaries before sampling. Plain
`cargo bench -p gentle-benchmarks --bench gui_operations ...` now inherits
native release settings (`lto="off"`, 16 codegen units, no stripping),
not the historical fat-LTO/single-codegen-unit or Cargo-default `lto=false`
recipes. Keep old measurements
bound to their original revision/settings. The two modes characterize different
harness binaries: do not pool them or substitute one for the other's code-change
baseline. Neither is the packaged GUI. Native acceptance and Glen's separate,
repeated same-SHA profile comparison follow the
[measurement-profile contract](dna_feature_rendering_latency_plan.md#measurement-profiles);
the comparison is not a universal correction for historical results and adds
no benchmark stage to installer CI. A cold library build and
link can remain substantial; neither profile promises an instantaneous first
build. Build metadata tracks the current loose Git branch
ref; repository-wide `packed-refs` is only tracked as a fallback so unrelated
worktree maintenance does not discard the audit cache.

Implementation-side verification stops at the non-statistical smoke path:

```bash
cargo test -p gentle-benchmarks --bench gui_operations
cargo test -p gentle-benchmarks --bench specificity_finalization
```

This is a CPU-side proxy for GUI-critical preparation and painting. It cannot
measure native viewport creation, GPU/compositor behavior, event delivery, or
perceived interaction stalls. Glen is the named external auditor for the
current release assessment and therefore combines those results with an
exact-revision GUI run using the existing `gui-profiler` feature/Puffin scopes
and the DNA-viewer resize/repaint harness. The auditor, not the implementation
author, retains baselines and assigns the performance verdict.

The public PATZ1 stress fixture is opt-in because its project is generated by
the repository's offline preparation helper. Set both
`GENTLE_GUI_BENCH_PATZ1_STATE` and `GENTLE_GUI_BENCH_PATZ1_REPORT`; supplying
only one fails closed. The benchmark verifies 20,802 bp, at least 75 loaded
features, 13 Ensembl transcripts and 17 joined Ensembl/RefSeq records before
sampling. It measures compact `820x520`, laptop `1200x800`, desktop
`1600x1000`, and Full HD `1920x1080` frames plus the first frame after resizing
from the laptop size. The statistical-series ID is bound to the pinned public
fixture manifest, while the auditor records the exact generated project and
report hashes separately.

The secondary target covers complete-query BLAST HSP parsing and
primer-specificity interpretation at 100, 1,000, and 6,600 total rows:

```bash
cargo bench --profile bench-audit -p gentle-benchmarks \
  --bench specificity_finalization -- --quick --noplot
```

The benchmark constructs its synthetic input outside timed loops, verifies the
expected hit, pairing, intended-product, and off-target counts once, reports
throughput in HSP rows, and includes a fixture SHA-256 token in every benchmark
ID. It launches no BLAST process and reads no real reference dataset. Cargo
separates compiled custom-profile artifacts under `target/bench-audit/`, but
Criterion otherwise shares `target/criterion/` across profiles. Retained audit
runs therefore set `CRITERION_HOME` to the matching profile directory and put
the profile name in every baseline label. Results should only be compared when
runner, toolchain, fixture hash, GENtle revision, and optimized profile all
match. Pull-request CI may compile or smoke the targets, but strict timing
thresholds belong to repeated external-auditor runs on a stable host after
several baselines exist. Exact commands and retained evidence are documented
in [`../benches/README.md`](../benches/README.md).

Full Ensembl FASTA retrieval, peak RSS, real BLAST/Primer3 execution, GUI frame
behavior, and Xvfb/macOS acceptance remain system-level measurements rather
than unit-test claims.

## 6. Semantic GUI acceptance identifiers

GENtle exposes a bounded, read-only semantic widget snapshot only when built
with `--features gui-test-support`. The feature is disabled by default. Set
`GENTLE_GUI_TEST_SNAPSHOT` to an explicit output path when launching `gentle`;
the app atomically replaces that JSON file after each root frame. Root-frame
publication retains the latest paint from every still-active native child
viewport and removes entries once egui no longer reports that viewport. There
is no listener, input-injection API, screenshot permission bypass, or command
route.

Semantic IDs are lowercase dotted purpose names such as
`dna.splitter.info_width` and do not derive from translated labels or screen
position. Agent-help controls receive their semantic window identity explicitly
from the rendering caller; translated or dynamic titles are used only to derive
the pseudonymous subject scope and never to guess a window kind. Repeated domain
rows share one semantic ID and carry a pseudonymous `subject_scope` derived from
stable domain fields rather than list index. V2
uses a domain-separated SHA-256 digest truncated to 128 bits; this prevents
literal-value disclosure but is not an anonymity claim for guessable inputs.
Snapshots never include visible labels, sequence strings, paths, credentials,
or arbitrary user text. Rectangles are screen-relative egui logical points,
including the native viewport origin; multiply them by the item's
`pixels_per_point` for physical pixels.

Example launch:

```bash
cargo build --locked --features gui-test-support --bin gentle
GENTLE_GUI_TEST_SNAPSHOT=/tmp/gentle-gui.json \
  target/debug/gentle --project /path/to/tp73-proof.project.gentle.json
jq '.generation, .settled, .items[] | select(.semantic_id == "dna.splitter.info_width")' \
  /tmp/gentle-gui.json
```

The snapshot schema is `gentle.gui_semantic_snapshot.v2`. `generation`
advances monotonically and `settled` is false while known deferred GUI work,
including initial feature-tree hydration, is pending. Harnesses should wait on
those fields plus the semantic controls required by the scenario rather than a
fixed sleep. Independently scheduled DNA child-viewport repaints replace that
viewport's previous rectangles in the aggregate snapshot; duplicate IDs within
one paint remain an assertion failure. Semantic IDs locate GUI affordances;
scientific correctness still comes from the typed project state and reports.
The Linux example [`../scripts/gui_semantic_xvfb_smoke.sh`](../scripts/gui_semantic_xvfb_smoke.sh)
self-skips when X11 tools or a display are unavailable, uses the read-only
`main.project.sequence.open` rectangle for one ordinary X11 double-click, then
waits for the DNA viewer and its information-width splitter. It accepts
explicit pseudonymous sequence/repeat/array row scopes plus a typed-state
verification command.

### 6.1 Tutorial GUI acceptance contracts

Tutorial source units may carry an optional
`gentle.tutorial_gui_acceptance.v1` block. The documentation generator copies
and validates this block, but the runtime GUI and engine never read it. The
contract names a deliberately incomplete starter workflow, a completed oracle,
semantic GUI targets, closed interaction kinds, and typed postconditions. Its
Rust representation has no raw command, script, shell, or executable-text
field. Every target must also exist in the closed tutorial-control catalog,
which declares the owning window, allowed interaction, persistence class,
scientific-effect authority, and any constrained replacement-text policy.
Snapshot-only or command-capable controls therefore cannot become tutorial
input targets merely by naming their semantic ids. The external runner owns
input delivery and the final verdict.

The acceptance `profile` is also closed: `smoke`, `offline-core`, or `full`.
Misspellings fail source/manifest parsing instead of silently creating another
profile.

Persistence and scientific proof are separate. A step declares
`persists_project_state: true` whenever the ordinary GUI action dirties the
project, including auxiliary GUI metadata. Only a step with
`scientific_effect: true` declares `before` and `after` fact expressions and
must include at least one non-visual typed verifier. Deterministic tests require
each non-preexisting `before` expression to be `Unsatisfied` on the starter,
not `Unknown`, and require the completion condition and every `after`
expression to be `Satisfied` on the oracle. This prevents both an already
completed starter and a view-only GUI change from producing a meaningless
green scientific result. At runtime the eventual external runner must repeat
those checks around each scientific effect and save whenever a
project-persisting step leaves `main.project.save_state` unsaved.

An explicitly declared `view_only: true` contract has the complementary
invariant: its completion condition is already `Satisfied` in both starter and
oracle, every step has view-state authority, and no step may persist project or
scientific state. This supports provenance-bound navigation and parameter-review
tutorials without dressing “the window opened” up as a scientific result. The
runner repeats the satisfied invariant after the final interaction to prove
that inspection did not replace or remove the bound project content.

Text entry uses `replace_text`, never implicit append semantics. The catalog
currently permits it only for selection formulas and bounded identifiers, with
format validation appropriate to each target. Report verifiers reject vacuous
field lists and may add typed value or field-to-field assertions. The Simple
PCR contract consequently checks a non-empty pair set, the persisted
`require_roi_flanking` constraint, and first-pair coordinates on the correct
sides of the ROI rather than treating report existence alone as completion.

GUI state and scientific state remain independent evidence channels. Visible
claims use only `gentle.gui_semantic_snapshot.v2`; facts, expected effects,
reports, and state checks use only a project saved by the ordinary GUI action.
For a project opened from a known path, `Ctrl+S` and `File -> Save Project` save
in place without invoking a native file dialog. Harnesses should wait for
`main.project.save_state` to change from `unsaved` to `saved` before inspecting
that project with `gentle_cli --project`. Semantic response rectangles use
egui's clipped interaction rectangle; controls outside a scroll viewport report
`visible=false` and zero geometry. Specialist windows report `ready` only after
their active sequence content renders; blocked windows remain visible but
disabled with outcome role `blocked`. Artifact checks inspect the artifact
directly and do not force an otherwise unnecessary project save.

The first contract is attached to `simple_pcr_selection_gui`. It opens the
starter sequence from the main project graph, uses a selection formula rather
than pixel-coordinate dragging, enters the PCR Designer through the ordinary
selection context action, and proves creation of the closed-world
`primer_design_report.exists` fact against the separate
`simple_pcr_primer_design_offline` oracle. The first main-window action is part
of the typed contract; a harness must not rely on an unrecorded setup click.

The Simple-PCR GUI starter now designs on the same 800-base TP73 extract as
the oracle, not the full locus. Its fixed 0-based half-open formula
`=200 .. 600` selects biological bases 201..600 and creates a
400-base core with 200-base flanks. The full locus remains only as provenance.
`max pairs = 5` bounds report size, not search effort. The ten-minute compute
budget is unchanged: all three smoke chapters (branch/reverse complement,
digest, Simple PCR) must complete, and a timeout remains a failure. Rerun live
Linux acceptance on the exact `.10` candidate before calling this smoke green.

`scripts/tutorial_gui_acceptance.py` is the external Linux/X11 runner. It uses
ordinary `xdotool` events and the read-only semantic rectangles; GENtle does
not inject input or certify its own GUI. Before launching the GUI, the runner
asks `gentle_examples_docs tutorial-gui-project` to materialize the incomplete
starter and separate completed oracle with path rewriting. That helper also
returns the engine-owned, pseudonymous sequence scopes, so the Python code does
not duplicate subject-identity hashing. The runner then independently repeats
starter/oracle fact checks, drives only the closed interaction vocabulary,
saves through ordinary `Ctrl+S`, and verifies facts/reports/state/artifacts
through fixed `gentle_cli` routes. Tutorial prose and fields can never supply a
shell command.

Build the GUI with semantic test support and run the smoke profile inside an
explicitly isolated Linux network namespace:

```bash
cargo build --locked --features gui-test-support \
  --bin gentle --bin gentle_cli --bin gentle_examples_docs

xvfb-run -a -s "-screen 0 1600x1000x24" \
  sh -c 'openbox >/tmp/gentle-tutorial-openbox.log 2>&1 & \
    parent_netns=$(readlink /proc/self/ns/net) && \
    exec unshare --user --map-root-user --net -- \
      python3 scripts/tutorial_gui_acceptance.py \
        --repo-root . \
        --profile smoke \
        --evidence-dir /tmp/gentle-tutorial-gui-smoke \
        --parent-network-namespace "$parent_netns" \
        --network-enforcement linux_network_namespace'
```

The runner requires `xdotool`, `xdpyinfo`, `xprop`, `xwininfo`, and a named EWMH
window manager; the example uses Openbox. It also requires `scrot` whenever a
selected contract marks a screenshot as required. The parent network namespace
identity is captured before `unshare`; the runner compares it with its own
namespace instead of assuming that `/proc/1/ns/net` is readable. Use repeated
`--chapter ID` instead of `--profile` for a bounded chapter set. `smoke`
currently contains Simple PCR, branch/reverse-complement, and BamHI/EcoRI digest
contracts.
Profiles select exactly their declared contracts, not a cumulative tier.
`offline-core` currently contains the conservation/promoter-similarity view-only
chapter; inspecting its prepared result does not prove a new BLAST computation.
`full` has no contracts yet. Online chapters remain explicit and authorized.

The opt-in `audit_followups` CI input additionally runs the synthetic 08.04
allele-choice companion by chapter ID. Its CI helper
`scripts/ci_vkorc1_gui_audit.py` generates projections in a disposable exact-HEAD
clone, restores the three historical PATZ1 baseline bytes/hashes, checks the
projections and drives ordinary input under Openbox/Xvfb in a distinct network
namespace. CI creates that namespace with privilege, then drops to the runner's
UID/GID before running GENtle; private project files remain readable by the
artifact uploader. Retain native diagnostics before costly public preparation.
Retained receipts bind the dev binaries, source/lock, logs, raw
screenshots and semantic geometry. A separate JSON/SVG view checks the saved
20-base C/T pair and is explicitly synthetic, not a native screenshot. This
does not accept the online VKORC1 workflow, real agent planning, package-opt1
artifacts or laboratory suitability. Failed runs retain their diagnostic
evidence and must not be relabelled as passes.

The separate `audit_public_vkorc1` opt-in prepares the complete catalogue-bound
reference on CI, retains one raw public NCBI refSNP response and replays that
exact file through GENtle's existing override. Its direct/shared-shell parity,
ambiguous refusal and explicit C/T checks retain project/input hashes and
manifests, but never upload the whole reference cache. Only after those checks
pass does it export a JSON/SVG base window with the one C/T difference. This is
a labelled data projection, not a native screenshot, theme change, live-agent
pass, reporter-construct acceptance or scientific approval.

`audit_followups` also retains a headless macOS CLI and exact source/lock/binary
receipt for a later locally authenticated agent run. The CI job never invokes
an agent or receives model credentials. Verify the downloaded binary and host
architecture before execution; a dev CLI receipt is not package acceptance.

The two cloning contracts start from load-only workflows
`branch_gui_starter` and `digest_gui_starter`, not completed results.
`branch_gui_oracle` deliberately uses the GUI's default `_revcomp` ID;
the original scripted tutorial's explicit `_rc` name remains supported.
The digest run uses the ordinary Sequence Tools controls and the explicit
`frag` prefix. A `state` verifier with `compare_with_oracle: true` hashes
saved bases, topology, feature annotations, molecule type and end geometry
against the separately executed oracle. Labels and runtime caches are not
scientific comparison fields. Headless source/oracle tests and Python verifier
tests do not constitute a live Xvfb pass.

Each chapter receives a clean `HOME`, XDG roots, temporary directory, and
starter project. Inherited `GENTLE_*` and `*_API_KEY` variables are removed from
the GUI process and represented only by names plus value hashes in
`environment.json`. An offline contract with
`--network-enforcement not_enforced` fails as `harness_gap`; the runner never
claims isolation from Xvfb alone. The retained
`gentle.tutorial_gui_acceptance_ledger.v1` records every requested interaction,
resolved semantic item, emitted X11 event, before/after snapshot generation,
typed verifier result, project/report/artifact hash, exact workflow-source
hash, screenshot, timeout class, and failure class. `environment.json` records
the X display and window manager alongside required and optional tool versions.
`acceptance-report.json` contains the external aggregate verdict. The older
shell Xvfb script remains only a liveness example.

When a step retains a screenshot, the runner preserves one untouched X11-root
PNG and writes a `gentle.tutorial_gui_screenshot_evidence.v1` sidecar. The
sidecar binds the image to the exact source revision and GUI binary hash,
tutorial manifest and acceptance-contract hashes, chapter/prose/step identity,
semantic snapshot generation and canonical hash, pseudonymous subject scope,
logical rectangle, pixel scale, exact native X11 client id and root-screen
client geometry, egui viewport identity, coordinate transform, and physical-pixel
focus rectangle. Embedded semantic surfaces inherit the exact native client of
their owning egui viewport rather than inventing another X11 window. The
runner subtracts the semantic window origin and adds the native client origin,
so window-manager decorations cannot displace input or teaching crops. It also
records the capture backend and timestamp. Two lossless SVG teaching views are
derived from that same raw PNG: a whole-screen orientation view and a padded
interaction-context view, each with a numbered outline around the semantic
focus. Their crop transforms and hashes remain in the sidecar. The raw capture
is evidence; the SVGs are explanatory projections and never replace typed
scientific verification.

Project-metadata edits are deferred across dependent field/button interactions,
then saved immediately *before* the next scientific action (or at chapter end).
The scientific step must produce a fresh unsaved transition before the runner
saves and verifies it. An old dirty flag can therefore never masquerade as
scientific completion. The ledger records both the deferred state and the
ordinary pre-/post-scientific `Ctrl+S` events; typed verification reads only
the saved project.

Pointer actions are emitted only after the exact semantic target reports
`hovered=true` from a child/root viewport publication. Text replacement leaves
the field with `Tab` before checking its typed outcome. A tutorial may declare
a bounded `scroll` interaction when a real user must navigate a scroll area;
the direction is typed and wheel repetitions are limited to 1..=20. Navigation
is recorded in the same action ledger rather than occurring as a hidden runner
convenience. The default compute timeout is ten minutes; exceeding it is a
product-performance result, not a coordinate or focus harness gap.

### 6.2 Candidate-bound tutorial gate for external auditors

Glen can run the tutorial gate on his Linux host; it does not require a GitHub
GUI job. The gate does not fetch, build, install tools, change the source tree,
publish screenshots, repair code, or execute commands interpreted from prose.
Its verdict is **Linux/X11 offline tutorial acceptance**, not whole-release
approval, private biological acceptance, or proof of macOS/Windows behavior.

First inspect coverage, offline on any host, without launching GENtle:

```bash
python3 scripts/tutorial_acceptance.py inventory --output /tmp/tutorial-coverage.json
```

`gentle.tutorial_acceptance_coverage.v1` joins the existing generated catalog,
manifest and workflow definitions. It distinguishes `gui_scientific`,
`gui_view_only`, `workflow_only`, `manual_uncovered`, and `reference`. Workflow
test modes and required-file availability remain separate from GUI coverage.
Every inventory row starts `execution_status: not_run`; source metadata,
historical review labels and file availability are not passes. The inventory
is derived, not another authoring catalog: add contracts to tutorial source
units and regenerate through the existing helper. Chapters without GUI
contracts remain visible, including manual walkthroughs without an oracle.

For acceptance, freeze a full commit SHA, use a clean checkout, and build all
three binaries from it with the command in section 6.1. `--gentle`,
`--gentle-cli`, and `--examples-docs` can select pinned binaries outside the
checkout. All three must report the exact candidate in `--version`; the
documentation helper now supports that flag too. Bind their bytes, not just
their names. Store all evidence outside the checkout in a **new** directory.
Use a separate clean worktree when the development checkout holds private
analysis files; do not remove those files merely to satisfy the gate.

Run both populated profiles inside the isolated X11 session:

```bash
export CANDIDATE_SHA=FULL_40_CHARACTER_COMMIT_SHA
export ACCEPTANCE_DIR=/absolute/private/path/to/new-tutorial-run
xvfb-run -a -s "-screen 0 1600x1000x24" \
  sh -c 'openbox >"${ACCEPTANCE_DIR}.openbox.log" 2>&1 & \
    parent_netns=$(readlink /proc/self/ns/net) && \
    exec unshare --user --map-root-user --net -- \
      python3 scripts/tutorial_acceptance.py run \
        --repo-root . --candidate "$CANDIDATE_SHA" \
        --profile smoke --profile offline-core \
        --evidence-dir "$ACCEPTANCE_DIR" \
        --parent-network-namespace "$parent_netns"'
```

The coordinator runs the fixed `tutorial-catalog-check`,
`tutorial-manifest-check`, and `tutorial-check` commands, then delegates the
exact ordered chapter set to the existing X11 runner. Fresh HOME/XDG/temp
directories and cleared inherited `GENTLE_*`/API-key settings apply to helper
checks too. Offline namespace enforcement is mandatory before workflow checks;
environment flags alone do not prove network isolation. No online or private
study route is enabled by this coordinator.

`gentle.tutorial_acceptance_candidate.v1` binds the full revision, lockfile,
catalog/manifest hashes, three binary hashes and version output, selected
contracts, starter/oracle workflow hashes and declared input-file hashes.
Candidate identity is checked again during and after execution. The report
`gentle.tutorial_acceptance.v1` retains checks, exact command arguments, exit
codes, output bytes/hashes, required chapter results, and the underlying GUI
report/ledger references. Missing tools, missing automation support, interruption,
failed scientific checks and unexecuted chapters cannot become a green result.
The existing step timeout policies are unchanged. Termination unwinds the GUI
runner so its separate application process is stopped and receipts survive.

The final evidence check requires every selected chapter and step, the correct
starter/oracle distinction, typed verifier outcomes, saved project/oracle
hashes, and the candidate/contract/snapshot/raw-image bindings. A passing run
derives `selection.json` from the retained declared screenshot checkpoints;
no manual revision update is necessary. Recheck retained evidence offline:

```bash
python3 scripts/tutorial_acceptance.py verify \
  --candidate "$CANDIDATE_SHA" \
  --candidate-binding "$ACCEPTANCE_DIR/candidate.json" \
  --evidence-dir "$ACCEPTANCE_DIR/gui"
```

This is an integrity/binding check of externally produced receipts, not a
replacement for Glen observing the tutorial, inspecting screenshots or deciding
whether its language is understandable. Cryptographic hashes do not certify
that an untrusted producer told the truth. Retain the candidate JSON/hash with
the run report in the auditor's evidence archive.

Screenshot staging is a separate explicit command after review:

```bash
python3 scripts/publish_tutorial_gui_screenshots.py \
  --evidence-root "$ACCEPTANCE_DIR/gui" \
  --selection "$ACCEPTANCE_DIR/selection.json" \
  --candidate-binding "$ACCEPTANCE_DIR/candidate.json" \
  --expected-revision "$CANDIDATE_SHA" \
  --output-root "$ACCEPTANCE_DIR/review-images"
```

Strict staging revalidates the full run, accepts only verified checkpoints,
and refuses an existing output directory. A human may narrow the selection
for teaching, never add unverified steps. Nothing updates repository screenshots
or sends private data anywhere automatically. Review/sanitize captures before
public use; even a synthetic GUI can reveal host/display details.

The publisher's existing `--check` remains **archive integrity only**. Historical
teaching images may remain explicitly pinned to an older revision; they are
not current-candidate proof. Do not compare their revision to moving HEAD:
committing screenshots itself changes HEAD. New candidate acceptance must use
new receipts for the explicitly frozen candidate.

For a repair, retain the failed directory, fix on a development branch, freeze
and rebuild the next candidate, and rerun into a new directory. Optional
`--supersedes /path/to/prior/tutorial-acceptance-report.json` retains the prior
report hash; it never imports old passes or changes approval authority. Private
resource/biological tests remain separately authorized on copied state, with
their own data/index fingerprints and verdict. A green offline tutorial gate
must not be reported as a completed private specificity study.

Offline regression tests (synthetic receipts, no X11 capture):

```bash
python3 -m unittest scripts.test_tutorial_acceptance \
  scripts.test_tutorial_gui_acceptance scripts.test_publish_tutorial_gui_screenshots
```

## 6. Practical implementation order

Release packaging has a separate [build-only candidate path](release.md#build-only-candidate-verification).
Installer and container workflows accept the same immutable candidate SHA,
default to `publish=false`, and retain revision/lockfile-bound evidence without
publishing a release. A green ordinary CI run is not a substitute for the full
locked-workspace and external GUI/scientific gates on that exact candidate.
Offline policy regressions use synthetic temporary Git repositories and fake
installer bytes; they do not claim that Docker or native packaging has passed:

```bash
python3 -m unittest scripts.test_release_candidate -v
```

1. Keep extending engine tests alongside new operations
2. Add CLI integration tests for current protocol
3. Implement deterministic SVG exporter from view model
4. Add snapshot suite and CI wiring

## 7. Notes

- PNG snapshot testing is possible but less stable than SVG/text snapshots.
- Prefer view-model-to-SVG tests over full GUI pixel tests for determinism.
- Keep one small GUI smoke test suite for wiring confidence only.
