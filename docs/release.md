# Release Process

The current installer workflow prepares these layouts; published artifacts
retain the layout of their tagged source:

- macOS: `.dmg` containing the app, the five release entrypoints in
  `Contents/MacOS/`, and tracked resources in `Contents/Resources/`
- Windows: `.zip` containing a `gentle-<tag>/` directory, the five release entrypoints
  in `bin/`, and tracked resources alongside it
- Linux: `.tar.gz` for x86-64, built on Ubuntu 24.04; GUI plus CLI/MCP/docs/report
  entrypoints and tracked resources. See [Linux tarball quick start](linux_tarball.md).

The five native binaries are `gentle`, `gentle_cli`, `gentle_mcp`,
`gentle_examples_docs` and `gentle_publication_report`. Embedded JavaScript/Lua
and the two GUI reproduction binaries are not built or packaged by this
workflow. JS/Lua remain optional source builds with separate CI checks.

**Staged optimization (owner decision, 2026-10-01):** `.11` completed the
temporary optimization pause with native artifacts and container publication at
`a51bbc064ea29d4e7a03c559c5a6e0a6f8e1bd29` on 2026-09-30. Preserve those `dev`
artifacts. `.12` shipped `package-opt1`; its successful artifact cycle is
retained below, separately from native and performance acceptance.

**Next bounded step (owner request, 2026-10-13):** future builds select
`package-opt2`, changing only optimization level 1 to 2. Keep `package-opt1`
unchanged as a same-source comparison baseline. This is permission to prepare
the recipe, not evidence of faster runtime, package acceptance or permission
to dispatch/publish. Fresh exact-source native/container receipts and extracted
smokes are required before accepting the new recipe; preserve all `.12` assets.

Compilation and macOS bundling use `--profile package-opt2`, one Cargo build job
and `target/package-opt2`; JS/Lua stay excluded. The profile inherits `dev`,
sets `opt-level=2`, disables all LTO, and keeps 256 codegen units,
`incremental=false`, `debug=0`, assertions/overflow checks enabled, panic
unwinding and no stripping. Local `dev` is unchanged. The Rust-built
packaging/rendering helpers (pinned `cargo-bundle` and
`rnapkin`) also use `cargo install --debug -j1`, not the default optimized tool
profile. Distribution-provided runtime dependencies are unchanged.

The macOS bundler is pinned to `cargo-bundle 0.12.0`. Its `--bin gentle`
selection reads `[package.metadata.bundle.bin.gentle]`, not the package-level
defaults; macOS options belong in its `.osx` subtable. `Info.plist` in the source
tree is an extension fragment containing the screen-capture consent text, not
a complete plist document. The bundler generates the name, current package
version, executable and icon keys. Windows icons remain owned by `build.rs`
and the Windows packaging steps, not a cargo-bundle `windows` table.

Before compiling GENtle, the macOS installer job runs the pinned bundler over
the real manifest with `/usr/bin/true` as a prebuilt stand-in, in a disposable
target directory. `package_desktop.py verify-macos-bundle` checks the resulting
plist, consent text, icon and exact copied binary. This is a packaging-contract
preflight, not a GENtle launch or acceptance test. The final bundling call uses
`--binary-path` for the already-built `target/package-opt2/gentle`, avoiding another
Cargo build, and passes the same validation before staging. Keep the pin,
metadata, extension and early packaging-policy tests aligned when upgrading
the tool. Native extracted-package smokes remain required.

The optimized `release`, `release-fast` and `bench-audit` definitions remain in
`Cargo.toml`, but artifact workflows do not select them. Glen's benchmark ladder
is unchanged and is not run as part of packaging. Further optimization must
update native/container commands, profile guards, paths, receipts and regression
tests together, with fresh exact-candidate acceptance; historical optimized
results do not certify the new recipe. Even unoptimized builds can exhaust a
runner's memory, and runtime work may be slower. The successful baseline does not establish
the cause or resolution of a compiler kill or runner shutdown.
Platform receipts bind the optimization level, LTO, codegen units, incremental,
debug, assertions, overflow, panic and strip settings as well as the profile.
Candidate verification checks the explicit Cargo profile before compiling;
missing or different receipt values fail collection rather than silently
combining recipes. Build-only runs do not create tags or replace `.11` assets.

The package profile is not a separate user-interface mode: normal DNA-map
labels, view SVG exports and RNA-read progress policy are profile-independent.
Do not disable assertions or overflow checks to obtain that presentation parity.
`dev`, `package-opt1` and `package-opt2` retain the safety checks; explicit profiler
receipts continue to identify the real build and its potentially different timing.
This policy does not automatically change at version 1.0. See the
[profile/content invariant](architecture.md#optional-embedded-scripting-adapters).

Installer builds stream combined compiler output into
`gentle-release-build.log`, including revision/toolchain, initial Unix memory
and disk information, `/usr/bin/time` resource statistics, and two-second
process-tree samples on macOS/Linux. The samples report the root tree and
`rustc` RSS separately plus Linux pressure/cgroup/swap or macOS available/swap
state. They are written to both the file and the live Actions stream; an abrupt
runner shutdown can therefore leave the last sample even when neither final
statistics nor the `always()` artifact upload executes. Sampling is approximate,
not a kernel OOM verdict. The monitor preserves Cargo's exit status and forwards
termination signals; it does not mask failures. These logs are diagnostics, not
package acceptance receipts.

A controlled external Linux cold build on 2026-09-25 provides the first
measurement of the revised internal recipe and bounded B0 extraction. Against
the same-host `b7448898` baseline, `6f39e1c9` reduced peak `rustc` RSS from
9,317,412 to 8,716,432 KiB and peak process-tree RSS from 9,491,584 to
8,890,908 KiB. The build completed in 16:51.23 without swap or memory pressure;
the 466,594,311-byte `-dev` archive passed all extracted-package smokes. This is
Linux diagnostic evidence only, not a GitHub-runner, macOS, Windows, package or
release-acceptance verdict. It also combines a source-boundary change with the
new incremental/debug settings and therefore cannot attribute the reduction to
either factor alone.

At `ad0338a7`, run `35968255595` recorded macOS job `107531770716`'s library
compiler ending in `signal: 9, SIGKILL`, followed by Cargo exit 101. Memory
pressure is plausible, not established by that signal alone. Ubuntu job
`107531770722` instead reported runner shutdown and exit 143. Debug information
and incremental compilation were already disabled; repeating those flags is
not a new mitigation. Do not raise parallelism or infer a timeout from these
logs, and do not switch to paid runners without explicit approval.

Windows job `107531770703` in the same run passed the full package build,
entrypoint and extracted-ZIP smokes, and artifact upload at `ad0338a7` in
2h12m53s. This is a passing Windows package verdict for the original recipe,
not evidence for the subsequent `lto="off"` change or a diagnosis of the Unix
failures. Keep the default 360-minute job allowance: a 90-minute cap would
have interrupted this successful build.

Explicitly approved releases also publish container images through GitHub
Container Registry (GHCR); a tag push alone only runs build checks:

- headless CLI image:
  `ghcr.io/<owner>/<repo>:cli` and `ghcr.io/<owner>/<repo>:<tag>-cli`
- the same headless image is published as `ghcr.io/<owner>/<repo>:<tag>` and
  `ghcr.io/<owner>/<repo>:latest` by an explicitly approved publish run
- GUI and embedded JS/Lua are no longer built or redistributed in containers;
  historical `gui` / `<tag>-gui` images are not refreshed. Bare tags and `latest`
  now mean headless, not browser GUI. Native packages retain the GUI, not scripting.
- current image platform: `linux/amd64`

The RNA drawing helper `rnapkin` is pinned to the checksum-verified `0.3.9`
source archive and installed unoptimized with `--locked --debug -j1`, using the
separate [container helper lockfile](../docker/rnapkin/README.md). The published
lockfile's `plotters-bitmap 0.3.2` aborts on misaligned RGB pointer writes in the
dev build; the scoped replacement selects upstream's fixed `0.3.3` plus its
required backend/GIF dependencies without changing GENtle's root lockfile.
Do not suppress this with optimization, disabled assertions or a skipped PNG
smoke. The build receipt records the helper lockfile's digest separately.

Its Plotters renderer needs Fontconfig and FreeType development libraries in
the builder, corresponding runtime libraries in the final image, and DejaVu
fonts in both stages. These support headless rendering, not the GENtle GUI.
The builder renders a hand-crafted RNA hairpin to SVG and PNG before GENtle's
long compilation. Container CI still repeats both renders without network
access as the unprivileged runtime user and checks dynamic linking. The PNG
check exercises font loading and bitmap drawing, not only executable discovery.
This is a packaging smoke, not validation of an RNA folding prediction.

The current release workflow adds an actual Linux tarball; Debian, RPM and AppImage
packaging remain deferred. `linux_distribution=tarball` records the artifact
actually built. Both `.11` and `.12` supply that download. The `.12` hosted
build and CI package smokes passed at `5e6201a6`; independent native acceptance
and profile-performance comparison remain separate.

## Actions Runtime

CI, candidate resolution, installers and containers use action versions that
declare Node 24, rather than forcing Node 20 actions onto a different runtime.
The selected action versions require Actions Runner 2.327.1 or newer; the
GitHub-hosted runner observed during `.10` validation was 2.337.0.
Self-hosted runners must also satisfy the Node 24 OS/architecture requirements.
These are CI runner requirements, not new requirements for the GENtle binaries.
See [GitHub's Node 20 retirement notice](https://github.blog/changelog/2025-09-19-deprecation-of-node-20-on-github-actions-runners/).

This runtime-only migration uses `checkout@v5`, `setup-python@v6`, `cache@v5`,
`upload-artifact@v6`, `download-artifact@v7`, Docker setup/login v4, build/push v7,
metadata v6 and `softprops/action-gh-release@v3`. Artifact upload v5 and download
v6 only had preliminary Node 24 support and still declared Node 20. The existing
attestation v3 already delegates to Node 24 actions; the Rust-toolchain action
uses shell steps. Both remain unchanged. Artifact names, extraction layout,
cache keys, build profiles, candidate checks and publication approval remain
unchanged. The offline workflow-wiring test guards these reviewed references;
actual execution and package validation remain GitHub's responsibility.

The two `.11` release-event installer runs establish the current native-build
state. Run `35968255595` at `ad0338a7` had Windows job `107531770703` pass in
2h12m53s, macOS job `107531770716` fail after the root-library compiler received
SIGKILL (Cargo 101), and Ubuntu job `107531770722` end when the runner shut down
(143). Run `36010984447` at `ffe5c637` repeated the Unix failures in the
**Build locked release binaries** step: macOS job `107671438533` failed with
SIGKILL/Cargo 101 and Ubuntu job `107671438797` ended with 143, while Windows
job `107671439337` passed in 1h32m45s. Both runs skipped package collection and
release publication, so neither produced attached Unix packages. The second
macOS diagnostic reports 1394 s elapsed and parent-process maximum RSS of
3,174,760,448 bytes; that parent statistic may omit the killed compiler's peak
and does not prove OOM. The second Ubuntu job retained no build-log artifact.

The failure boundary is narrower than “GENtle does not compile on Unix”:

- Push-CI macOS job `107616866117` at `0e3fd09a` passed, but it exercised
  development/test builds rather than the optimized native-release recipe.
- Container job `107618359047` at `ffe5c637` passed a Linux `release-fast`
  build with thin LTO, optimization level 2 and no default/desktop features.
  It compiled the headless CLI/MCP/docs targets, not the desktop root library.
- Windows package job `107671439337` passed the same `lto="off"`, default
  desktop-feature, five-binary native-release recipe that failed on both Unix
  runners. Target and runner resources differ, so this is not proof that the
  Unix failures are source-independent, but it rules out an unconditional
  failure of that exact source/profile/feature request.
- macOS job `107671438533` had already compiled dependency crates before the
  optimized root GENtle library was killed. Its logged parent-process rusage
  may not contain the compiler peak. Ubuntu job `107671438797` has no retained
  build log, so its last crate and memory state are unavailable.

Glen's original response to these historical failures was diagnostics-only.
The integrated workflow retains those diagnostics for the `package-opt2` step;
it does not restore the old optimized release recipe.
Features, targets, parallelism and the 360-minute allowance
remain unchanged. Consider further repairs only after an approved build-only
replay supplies samples for the actual selected profile:

1. If `rustc` RSS or pressure coincides with the kill, test the smallest
   root-package-only profile override (for example codegen units or optimization
   level) on all three native targets. This creates another build recipe and
   invalidates direct comparison with Glen's current packaged-release timings;
   record it in the latency plan and DEC-039 before using its binaries.
2. Consider Ubuntu swap only if Linux samples show memory pressure and the
   hosted environment permits it. It cannot explain or repair macOS by itself
   and must not convert a compiler failure into silent thrashing.
3. Pursue latency-plan B0 build-boundary work only if compiler attribution shows
   the root desktop crate is the material build-feedback/resource boundary.
   This is higher-cost architecture work, not a first response to two
   undiagnosed terminations.

Larger or paid runners remain an unapproved option, not an implemented fix.
The public Actions API confirms job/run outcomes and runner labels, but the
current local GitHub credential could not download the protected Set-up-job
logs or artifacts; exact image versions and hardware lines therefore remain
unavailable in this review rather than being inferred from `*-latest` labels.

## Ubuntu Runner Decision

The [official runner migration notice](https://github.com/actions/runner-images/issues/14748)
announces the rolling `ubuntu-latest` transition to Ubuntu 26 from
2026-10-19 through 2026-11-19. It corroborates the earlier
[historical handoff](https://github.com/smoe/gentle_rs/blob/7c52082c24fca85817d70956146623eef6f24607/docs/internal_12_candidate_preparation.md#ubuntu-runner-decision),
not a current runner-image verdict or Ubuntu 26 qualification. On 2026-10-15,
the owner requested integration of `pin-ubuntu-2404` (`5e12565a`) into main,
pinning the ten formerly rolling hosts below. No push or dispatch ran here.

| Workflow | Jobs pinned to `ubuntu-24.04` |
| --- | --- |
| [ci.yml](../.github/workflows/ci.yml) | `release-policy`, `select-platform`, `headless-linux`, `linux`, `ci-summary` |
| [container.yml](../.github/workflows/container.yml) | `container-build-check`, `container-publish` |
| [release.yml](../.github/workflows/release.yml) | `collect-packages`, `publish-release` |
| [release-candidate.yml](../.github/workflows/release-candidate.yml) | `resolve` |

The Linux `build-installers` matrix and CI's `vkorc1-gui-audit` and
`gui-scroll-audit` jobs already pinned **`ubuntu-24.04`** and are unchanged.
No `ubuntu-latest` hosts remain in these workflows. Release-specific image
updates can still change dependencies, graphics/fonts, Docker/BuildKit and
runtime libraries at the same source/lockfile; the label is not an exact image
digest. Ubuntu 26 qualification remains separate. The
[preparation handoff](internal_13_preparation_handoff.md#owner-procedure)
still requires an owner-approved push of the integrated tip before candidate
selection or dispatch. Build/test steps, permissions, triggers and dependencies
are unchanged; the opt1 fallback remains unmerged. Integration is not hosted
CI, package acceptance or publication. Approved build-only work follows
[candidate verification](#build-only-candidate-verification).

## Candidate Approval

`v0.1.0-internal.10` was published as a prerelease on 2026-09-18 at
17:37:26 UTC, at `84f34a9e479d0dee5d8476aba29c379d370f57e1`, **without recorded
exact-candidate acceptance**. Its [gate ledger](release_notes/release_notes_v0.1.0-internal.10.md#exact-candidate-gate-ledger)
remains Pending. Publication, a successful build or an individual passing test
is not scientific or installed-package sign-off.

`v0.1.0-internal.11` was first published as a prerelease on 2026-09-24 at
07:11:06 UTC while its tag pointed to `ad0338a7e5bd14442ca50722a16eb1677cb82790`.
The owner then moved the tag to
`ffe5c637d5dddaf2f48daa3fa529d6e9bafd4c7b` and republished at 14:11:29 UTC.
The September 24 review recorded no release assets. Its two installer runs are
recorded above as history, not as a claim about the current remote tag or asset
inventory; recheck both before dispatch. Successful headless container
publications do not supply native packages or acceptance for later candidates.

The owner confirmed the completed `.11` release on 2026-09-30. At `a51bbc06`,
[installer run 36714939304](https://github.com/smoe/gentle_rs/actions/runs/36714939304)
and [container publication 36714939309](https://github.com/smoe/gentle_rs/actions/runs/36714939309)
passed. The release carries all three native packages and four JSON receipts.
This closes the artifact-cycle prerequisite, not scientific or GUI acceptance.
That release prompted the `.12` development rollover; its tags/assets remain
unchanged. No tag mutation, workflow dispatch or publication is authorized here.

The owner published `v0.1.0-internal.12` as a prerelease at
`5e6201a69a599cba87491c86cfd7311cb6fee173` on 2026-10-13 at 01:02:04 UTC.
[Installer run 38330176948](https://github.com/smoe/gentle_rs/actions/runs/38330176948)
attempt 2 passed: Ubuntu recovered from an initial Rust-setup failure before
compilation; macOS/Windows results, extracted-package smokes, receipt validation
and publication succeeded. All three `package-opt1` packages and four JSON
receipts were uploaded by 10:05 UTC. The
[release-event container run 38330177090](https://github.com/smoe/gentle_rs/actions/runs/38330177090)
passed its smoke and GHCR publication at the same SHA. The
[`.12` release ledger](release_notes/release_notes_v0.1.0-internal.12.md#publication-evidence)
names each job and asset and distinguishes Glen's source-equivalent `f35a58e6`
review from exact-package acceptance. Keep all tags/assets unchanged; native,
scientific, live-agent and performance approval is not inferred from publication.

## Linux Release Validation

Routine GitHub CI runs macOS and Windows plus Python release-policy checks.
It no longer selects a Unix platform or builds Rust on Linux. For a selected
release SHA, Glen runs the Linux desktop and headless checks with a complete,
clean checkout and a private, run-owned Cargo target:

```bash
CARGO_TARGET_DIR=/absolute/run-owned/target \
  bash scripts/linux_release_ci.sh "$CANDIDATE_SHA"
```

Set `CANDIDATE_SHA` to the approved full SHA. Use a Linux host with the native
build prerequisites from the [Linux installer setup](../.github/workflows/release.yml),
Rust/Cargo and Python with pytest. The script verifies the exact SHA and rejects
tracked changes, untracked files and ignored files before and after the checks.
Keep `CARGO_TARGET_DIR`, `TMPDIR` (default `/tmp`) and any redirected log outside
the checkout. Workflow state and temporary outputs go into the run's scratch
directory. The script runs locked checks, the headless
dependency boundary and parity, all-feature compilation checks, the native
workspace suite and tutorial/CLI replays. Retain the terminal result, complete
log, exact SHA, lock digest, platform, toolchain and any skipped cases. Do not
repeat the Linux suite for routine pushes or substitute a container or package
smoke for it. No build or publication is authorized by this recipe.

## Build-Only Candidate Verification

The historical `.13` [preparation procedure](internal_13_preparation_handoff.md#owner-procedure)
records the earlier hosted Linux dispatch. For current candidates use
[Glen's Linux validation](#linux-release-validation) instead. Retain the
remaining order: select one pushed candidate, obtain Windows/macOS CI plus
exact-source Linux validation, then verify the build-only installers/container
and obtain Glen's readiness review. Main stays opt2; a separately prepared opt1 fallback
requires an owner-selected new candidate after hosted failure, not mixed-profile
receipts or reuse of `.12` acceptance. The [.13 ledger](release_notes/release_notes_v0.1.0-internal.13.md#internal13-acceptance-ledger)
starts Pending. These are future approved actions, not executed commands here.

Owner clarification 2026-11-23: manual Windows GUI acceptance is non-blocking.
Windows/macOS/Linux CI, automated GUI tests, all three native packages and
their extracted-package smokes remain required. Keep missing/failed manual
Windows GUI reviews visible, not passed. See the [decision](decisions.md#windows-gui-acceptance-is-not-a-release-gate).

After the tutorial fix and candidate changes are merged, record one clean
candidate commit and use it for both workflows. Run these commands only after
explicit push/dispatch approval and when that commit is available on GitHub.
The pushed `--ref` must contain workflow definitions with `candidate_sha` inputs
and profile-aware packaging helpers. The selected source must also include
`native_profile` and `native_target_subdir` outputs in `release_candidate.py`;
the current installer workflow rejects helpers that do not select
`package-opt2:package-opt2` before compilation. The selected source must include the matching Dockerfile
too; using a newer workflow does not rewrite an older candidate's Dockerfile.
Rerunning an old tagged workflow does not import these changes from `main`.
`--ref` selects the workflow definition;
`candidate_sha` selects the exact source to build. Keep the selected ref frozen
at the candidate while dispatching the acceptance runs.

Use `-R smoe/gentle_rs` explicitly for upstream verification. Do not dispatch
against the fork's stale `smoe-bot/gentle_rs:main`: checked 2026-09-19, it is
`3b9fc25ea4b5165a3d3088f1846e9976687afe9a` from 2026-06-21 and lacks these helpers.
An approved fork run instead needs a newly pushed compatible ref and an explicit
repository choice. JSON receipts record source/workflow revisions but currently
have no repository field; retain the repository and full Actions run URL beside
every receipt, rather than treating a fork run as upstream evidence.

```bash
CANDIDATE_SHA=$(git rev-parse HEAD)
WORKFLOW_REF=main # must already be pushed at CANDIDATE_SHA
gh workflow run release.yml -R smoe/gentle_rs --ref "$WORKFLOW_REF" \
  -f tag=v0.1.0-internal.13 -f candidate_sha="$CANDIDATE_SHA" -F publish=false
gh workflow run container.yml -R smoe/gentle_rs --ref "$WORKFLOW_REF" \
  -f tag=v0.1.0-internal.13 -f candidate_sha="$CANDIDATE_SHA" -F publish=false
```

Manual runs default to **build-only**. They require the full 40-character commit
SHA and a version label matching `Cargo.toml`; branch names and abbreviated
SHAs are rejected. The version label need not be an existing tag. Build-only
verification can therefore test a `.13` SHA before a `.13` tag exists.
It does not certify, create or move a tag.
These examples require `.13` in the candidate's committed Cargo metadata;
update the label for subsequent development versions, never only the tag.
Build/check jobs have read-only repository permission;
the write-capable publication jobs are skipped.

Download the Actions artifacts from those specific run IDs, not from a generic
"latest" run. Installer runs retain three actual packages, per-platform build
receipts and an aggregate metadata receipt. Container checks build/load only
`runtime-cli`, run its CLI/MCP/docs entrypoints with networking disabled,
check runtime libraries/assets and the absence of GUI/JS/Lua binaries, and
retain the local image ID/digest and a container receipt. Docker build records
remain with the Actions run; container validation does not upload images to GHCR.
Because the Docker context excludes `.git`, both workflow build paths pass the
full candidate SHA as `GENTLE_GIT_COMMIT`. Before writing a validation receipt,
CI executes each of the three loaded-image binaries with `--version` and checks
its exact version-plus-source revision, then hashes that binary in the same
image. All six probes disable networking; missing/stale identities, malformed
digests or failed commands refuse the receipt. Per-binary versions and SHA-256
digests are retained under the image's `binary_identities`. Manual Docker builds
may supply the same build argument; omitting it provides no source-bound claim.
These are packaging/entrypoint checks, not graphical or scientific acceptance.

The shared `gentle.release_candidate.v1` receipt records candidate SHA, lockfile
hash, workflow revision, version label, `validate_only`/`publish` mode and the
selected native profile/output subdirectory. Installer receipts also bind the
actual archive digest, toolchain, actual `package-opt2` profile and recipe,
`default_features: true`, `features: []` (no additional features), and
the five-binary inventory. Collection compares every receipt with the selected
candidate, not merely with the other receipts; missing, stale, mixed-mode,
wrong-profile or modified packages fail closed. Docker uses `package-opt2`
with the same optimization/safety settings and the Debian `forky` build argument.
Its receipt records `default_features: false`, `features: []`
and the explicit CLI/MCP/docs binary list; the build checks that desktop and
embedded scripting dependencies are absent. Native installers use the default
desktop features without opting into scripting.
`.gitattributes` keeps `Cargo.lock` byte-identical under LF and CRLF checkouts;
candidate receipts continue to hash actual bytes, not normalized text. The
offline release-policy tests exercise both Git checkout policies and reject
unprotected conversion or subsequent lockfile edits.

Only after Glen's readiness verdict and release-owner approval may an owner
explicitly request `publish=true`, with the same SHA and an already-existing tag
that points to it. Publishing a GitHub Release is also an explicit publication
event. The tag is checked before building and again in the publication job;
an older/moved tag fails rather than silently publishing another revision.
Publication is a new run, not promotion of previously retained validation
artifacts: its own checks/receipts must pass, and external dependency changes
can produce different bytes even for the same source SHA. Do not treat earlier
artifact hashes as the hashes of the published packages.

No workflow dispatch, tag change, GHCR push or GitHub Release publication is
authorized merely by these instructions. Both real CI workflows still need to
run successfully on the selected candidate.

## Source Archive Exclusions

Tutorial runtime-generated files are committed for GitHub browsing under:

- `docs/tutorial/generated/`

They are excluded from `git archive` source bundles via:

- `.gitattributes`:
  - `docs/tutorial/generated export-ignore`
  - `docs/tutorial/generated/** export-ignore`

Local guard check:

```bash
archive_path=/tmp/gentle-src.tar
git archive --format=tar HEAD > "$archive_path"
tar -tf "$archive_path" | grep '^docs/tutorial/generated/' && echo "unexpected"
```

## Workflows

- CI validation workflow: `.github/workflows/ci.yml`
  - Runs checks/tests on pushes to `main` and pull requests.
  - Does not publish release assets.
- Container workflow: `.github/workflows/container.yml`
  - Runs no-push build checks for the Debian-first headless `runtime-cli`
    target on tag pushes, published-release events and
    manual dispatch, using the resolved immutable candidate commit.
  - Publishes `linux/amd64` GHCR images only on a published-release event or
    an explicit manual `publish=true` run after matching tag/SHA checks:
    `:cli`, `:<tag>-cli`, `:<tag>` and `:latest` all refer to the headless image.
  - A tag push alone never logs into GHCR or moves `latest`.
- Release workflow: `.github/workflows/release.yml`
  - Triggered automatically when a GitHub Release is published.
  - Can also be run manually via `workflow_dispatch` with inputs:
    - `tag`
    - `candidate_sha` (full commit SHA, required for manual runs)
    - `publish` (boolean, defaults to `false`)
    - `linux_distribution` (currently only `tarball`)
  - Builds macOS and Windows installers and a Linux tarball, runs smoke checks,
    and retains Actions artifacts in both modes. Publication is separate and
    explicit, never a side effect of a build-only run.
  - Resolves the candidate once and checks out that SHA in every subsequent
    job. Release events bind to the event SHA and verify the tag still matches.
  - Forces `CARGO_TARGET_DIR=target` for the release job so installer artifact
    discovery stays inside the checked-out workspace even if a developer or CI
    wrapper has overridden the default local target directory.
  - Caches the Cargo registry, but intentionally builds installer artifacts
    from a fresh per-run local `target/` tree rather than restoring a cached
    `target/` directory, so stale tag-build outputs cannot masquerade as a
    successful package build.
  - Logs the selected `${CARGO_TARGET_DIR}/${NATIVE_TARGET_SUBDIR}` layout after each
    platform build so missing bundle/binary regressions fail close to the build
    step rather than only during later packaging collection.
  - Also publishes a release-attributes JSON file:
    - `gentle-<tag>-release-attributes.json`
    - schema marker: `gentle.release_attributes.v1`
    - includes actual `linux_distribution`, profile, common revision and lockfile hash,
      plus artifact names, sizes and SHA-256 digests.
  - Checks tag/package identity and builds only the five locked native binaries
    before packaging. Per-platform build receipts bind tag, full revision,
    lockfile hash, toolchain and profile; publication rejects mismatched or
    missing platform receipts and missing archive formats.
- Shared identity workflow: `.github/workflows/release-candidate.yml` calls
  `scripts/release_candidate.py`. Its fail-closed policy is tested offline by
  `python3 -m unittest scripts.test_release_candidate -v` on every CI push/PR.

## Artifact Naming

For the next bounded optimization step, release assets are normalized to:

- `gentle-<tag>-macos-<arch>-package-opt2.dmg`
- `gentle-<tag>-windows-<arch>-package-opt2.zip`
- `gentle-<tag>-linux-x64-package-opt2.tar.gz`
- `gentle-<tag>-<platform>-<arch>.build.json`
- `gentle-<tag>-release-attributes.json`

Example:

- `gentle-v0.1.0-macos-arm64-package-opt2.dmg`
- `gentle-v0.1.0-windows-x64-package-opt2.zip`
- `gentle-v0.1.0-linux-x64-package-opt2.tar.gz`
- `gentle-v0.1.0-release-attributes.json`

New installer archives append `-package-opt2` before the extension, for example
`gentle-v0.1.0-internal.13-linux-x64-package-opt2.tar.gz`,
`gentle-v0.1.0-internal.13-macos-arm64-package-opt2.dmg` and
`gentle-v0.1.0-internal.13-windows-x64-package-opt2.zip`. Receipt filenames and inner
package layouts stay unchanged; both per-platform and aggregate receipts
declare `profile: package-opt2`. The collector rejects a missing suffix or a receipt
claiming the wrong profile, even when all three platforms agree on that error.

## Local Pre-Tag Smoke Checklist

Before pushing an internal or public release tag, run a release-shaped local
smoke pass that matches the packaging profile, default features and explicit
binary inventory.

Required local matrix:

```bash
TAG=v0.1.0-internal.13 # must match the candidate's Cargo version
PROFILE=$(python3 -c 'import sys; from scripts.release_candidate import native_build_settings; print(native_build_settings(sys.argv[1])["native_profile"])' "$TAG")
TARGET_SUBDIR=$(python3 -c 'import sys; from scripts.release_candidate import native_build_settings; print(native_build_settings(sys.argv[1])["native_target_subdir"])' "$TAG")
cargo check -q --locked
cargo test --locked --workspace
cargo test --locked -q --test release_version_consistency
cargo build --locked --profile "$PROFILE" -j1 --bin gentle --bin gentle_cli --bin gentle_mcp \
  --bin gentle_examples_docs --bin gentle_publication_report
"target/$TARGET_SUBDIR/gentle" --version
"target/$TARGET_SUBDIR/gentle_cli" capabilities
"target/$TARGET_SUBDIR/gentle_examples_docs" --check
"target/$TARGET_SUBDIR/gentle_examples_docs" tutorial-check
"target/$TARGET_SUBDIR/gentle_examples_docs" tutorial-manifest-check
"target/$TARGET_SUBDIR/gentle_examples_docs" tutorial-catalog-check
"target/$TARGET_SUBDIR/gentle_mcp" --help
"target/$TARGET_SUBDIR/gentle_publication_report" --help
```

Record the full candidate SHA, clean-tree status, lockfile hash, toolchain and
features/profile before running gates. Use the same checkout and built
binaries for the whole evidence set. Results from nearby commits cannot be
combined into an exact-candidate pass; the `.10` release notes contain the
pending scientific, GUI, tutorial and packaging gate ledger. Glen owns Linux
acceptance; Windows/macOS and the headless Docker target require CI evidence.

In particular, all three Linux tutorial smoke chapters must finish. The compact
Simple-PCR input bounds the work; it does not waive the ten-minute compute
budget, the non-empty primer report or the ROI-flanking checks.

Release-note expectations for that smoke pass:

- record pass/fail per command in the versioned internal release-notes document
  under `docs/release_notes/`
- call out any intentionally skipped entrypoint or known failure explicitly
- when exercising the pre-release CUT&RUN proof path, follow
  [`docs/cutrun_release_smoke.md`](cutrun_release_smoke.md) and record whether
  the proof used processed evidence only or also included ROI read
  interpretation, plus whether the optional DNA-window GUI report inspector was
  used to review the same regulatory-support payload

Release-workflow assumptions to re-check before tagging:

- macOS installer output remains `.dmg`
- Windows installer output remains `.zip`
- Linux tarball is actually built, extracted and checked before publication

## Standard Tagged Release

1. Commit the version and lockfile together with the release-facing metadata.
   Verify `cargo test --locked -q --test release_version_consistency` and the
   exact candidate's CI/package gates; a local uncommitted version edit is not
   part of the tagged source. Keep final publication approval separate.
2. Create and push a version tag:
   - `git tag vX.Y.Z`
   - `git push smoe vX.Y.Z`
3. Publish a GitHub Release for that tag.
4. Wait for `Release Installers` workflow completion.
5. Verify GitHub Release contains all three desktop artifacts, their build
   receipts and the release-attributes inventory. Check the separate container
   workflow for the headless image from the same tag.

## Post-Release Development Version

As the first development task after an owner-confirmed release, advance `main`
to the next internal version without waiting for another reminder. After the
`.12` release this means `0.1.0-internal.13`, not a change to the released tag.
Do not advance while a version is still the active candidate, or infer completed
publication from a tag push, a successful build, or a draft GitHub Release.

1. Update `[workspace.package].version` in root `Cargo.toml` and every local
   workspace-version-inheriting package entry in `Cargo.lock`. Independently
   versioned `gentle-sequence-design` keeps its own private component version.
   Do not run a broad `cargo update`
   or change dependency resolutions as part of the rollover.
2. Update the README badge/current version/release-note link, the roadmap's
   `Current candidate` and `Published baseline`, the changelog version heading,
   and the next release-note draft plus `docs/release_notes/README.md`.
   Preserve the released notes' actual verdicts and pending evidence.
3. Run `cargo metadata --locked --offline --no-deps --format-version 1`,
   `cargo test --locked -q --test release_version_consistency`, and
   `cargo check -q --locked`. Rebuild `gentle_examples_docs` at the new version
   and run `tutorial-check`. Historical transcript-panel baselines may retain
   an earlier generator version when their validated result projection matches
   the current replay; a version bump alone does not require rewriting them.
   If results differ, use `tutorial-generate --tutorial-output TEMP_DIR`, inspect
   the scientific diff and deliberately update only the affected baselines and
   their generated checksum ledger. Keep the new generator's real identity;
   never relabel old provenance or suppress scientific differences. Run
   `python3 -m unittest scripts.test_release_candidate -v` and
   `cargo run --locked --bin gentle_examples_docs -- tutorial-check`.
   Review the diff for dependency, scientific-result or unrelated fixture churn.
4. Commit the synchronized development metadata. Push only within the owner's
   authorization; never create/move a tag, upload artifacts or publish a
   release as a side effect. If no agent session is active, do this at the
   first resumed development session, not through an implied background job.

Before the next release, compare its label against the **committed** candidate
manifest, not merely the working copy or the current `main` branch. A rerun of
an old tag uses that tag's original manifest; later source fixes require a new
candidate. The existing release-candidate safety check must remain fail-closed.

## Manual Release Re-run

Use Actions → `Release Installers` → `Run workflow` and provide:

- `tag`: the version label matching the candidate's `Cargo.toml`
- `candidate_sha`: the full 40-character commit to rebuild
- `publish`: leave `false` for build-only downloadable Actions artifacts
- `linux_distribution`: `tarball` (the only implemented Linux download format)

Only an explicitly approved `publish=true` run updates release assets; its tag
must already point to the candidate SHA. A build-only run does not require a
tag to exist and never creates, moves or publishes one.

A tag push triggers container build checks, not `Release Installers`. To rebuild
Windows/macOS/Linux packages after retagging, dispatch this workflow explicitly
with the intended SHA and mode. Container publication remains separate and
requires its own approved publication event.

## Smoke Checks in Release Workflow

`scripts/package_desktop.py` stages the same five entrypoints and tracked
resource inventory on all three platforms. It excludes untracked caches,
rejects resource links outside the checkout, and records `REVISION`, `VERSION`
and `SHA256SUMS`. On macOS it replaces cargo-bundle's resource and executable
directories in a fresh app, retaining its declared generated icon, so local
downloads or stale scripting binaries cannot enter the DMG through a bundle glob.
Linux still records `ldd` output and rejects unresolved runtime libraries.

After mounting the DMG or extracting the ZIP/tarball under runner temporary
storage, the workflow checks the full inventory and candidate revision. It
runs all five packaged entrypoints with `--version`, requiring one exact package
version and one full selected source-SHA line from each. `VERSION`/`REVISION`
files and successful help commands alone cannot certify an executable's source.
It also runs the existing help smokes, `gentle_cli capabilities`
and `gentle_examples_docs tutorial-manifest-check` with the packaged resource
directory as cwd, outside the checkout. A missing binary/resource, changed
checksum, failing command or stale tutorial manifest fails the job. macOS
detaches the mounted image even on failure; Windows propagates Python failure.

The smoke accepts explicit `--tag`/`--revision` inputs and can write a new
`--output` receipt outside the extracted payload. The workflow uses
`gentle.native_package_smoke.v1` to retain all five observed versions and final
binary hashes, refusing binaries changed during smoke. Per-platform build
receipts and aggregate release attributes carry these `binary_identities`;
collection rejects missing, stale, short-SHA, duplicate or malformed identities.
Older receipts without these observations remain historical, not accepted by
the new collection gate. Identity strings and hashes are not authenticated
build provenance and do not replace independent archive-byte verification,
full-platform tests or native GUI/scientific acceptance.

For command-line use, start from the extracted Windows/Linux directory (with
its `assets/` and `docs/`) and invoke `bin/gentle_cli[.exe]`. In a copied macOS
app, use `Contents/Resources/` as cwd and invoke `../MacOS/gentle_cli`.
Keep the whole package together, not just one executable.

Offline Python tests use synthetic Git repositories and executable stand-ins;
they check layouts, archive round-trips, relocation and failure propagation.
Native CI must still run the real binaries. These smoke checks are not live
GUI acceptance, arbitrary-cwd compatibility, scientific acceptance, code
signing or proof that external tools such as BLAST/Primer3 are installed.

## Rollback / Recovery

### Finalizing a package recovered from a failed release run

Do not relabel or conceal a failed release run. When compilation and package
staging completed but export failed, a separately audited read-only recovery
may be finalized by `.github/workflows/release-recovery.yml`. This is an
exception path, not a substitute for the normal release workflow.

Before dispatch, attach exactly these two ingress assets to the existing
prerelease:

- `gentle-<tag>-linux-x64-package-opt2.tar.gz`
- `gentle-<tag>-linux-x64-recovery-evidence.tar.gz`

The evidence archive has a flat, fixed inventory: `MANIFEST.sha256`,
`recovery-evidence.json`, `build.log`, `build-driver.log`,
`package-SHA256SUMS`, and `runtime-libraries.txt`. `MANIFEST.sha256` covers the
other five files. Record the SHA-256 of both ingress assets and supply them,
the full candidate SHA, and the numeric source run ID as dispatch inputs.

Run once with `publish=false`. The workflow downloads the original candidate
receipt and retained macOS/Windows package artifacts from that source run,
safely extracts the Linux inputs, verifies the evidence manifest, executes the
normal extracted-package smoke over all five Linux entrypoints, and runs the
standard three-platform collector. Its Linux build receipt deliberately keeps
the source run's `workflow_revision` and `validate_only` mode so it can be
combined with the two retained receipts; a separate
`gentle.release_recovery.v1` receipt records the source run, finalizer workflow,
evidence digest, and that Cargo was not rerun.

Only after the validation-only run is green may the owner dispatch the same
inputs with `publish=true`. The publication job fetches the tag again, requires
it to resolve to the exact candidate, reruns the three-platform collector, and
redownloads the Linux release asset to verify its digest immediately before
attaching macOS, Windows, build, release-attribute, and recovery receipts. It
does not replace the already verified Linux ingress asset. The source run stays
red and remains the historical record of the export failure; the finalizer run
is the green record of recovery verification and publication.

If a release artifact is broken:

1. Fix on `main` and rerun the new candidate's gates.
2. Publish a new version/tag containing the fix. Do not move an existing tag
   or attach binaries from a different commit to it.
3. A same-tag workflow rerun is appropriate only for transient infrastructure
   failures: it rebuilds that tag, not the newer `main` fix. If needed, remove
   broken assets before republishing verified replacements for that same tag.

## Internal Release Notes

For internal tags, keep versioned release-note documents under
`docs/release_notes/`.
