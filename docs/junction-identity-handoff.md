# Codex handoff: boundary identity and deliberate degrees of freedom

Base 07be8d19; this revision supersedes the earlier one-rule-per-pair proposal.
Read docs/decisions.md (Intent Cartoons) and docs/tutorial/03-12_desired_construct_cartoon.md.
No local Rust build, tests or native acceptance were run. Delegate:

    cargo test --locked -p GENtle --lib desired_construct
    cargo check -q --locked

Review src/desired_construct.rs, src/app/desired_construct_ui.rs and
src/desired_construct_cartoon.rs. The directed pair identifies the boundary;
a distinct ID identifies each rule. With A → B displaced, user-fixed rules
block save; planner-flexible rules warn, remain stored and become active again
if adjacency returns. Removing an endpoint reports affected rules. Explicit
retirement stays available. A note cannot mask a length. Compatible rules share
one glyph; contradictory active lengths are not silently ranked. A warning is
not permission to change orientation. No new direction policy is inferred.

Exercise closure-only save, shuffled sparse lists, displaced pairs of both
authorities, flexible save/reopen, multiple notes and lengths in either order,
duplicate IDs, conflict refusal, default warnings, rendered removal, read-only
edits and the pinned v1 fingerprint. Native check still needed: add two rules,
reorder, save with only flexible displacement, reopen, restore adjacency and
inspect both rules. Verify shared finding codes in CLI/MCP/JS/Lua separately.

The serialized target, canonical ordering, fingerprint and apply guards are
unchanged. Planner warnings and derived boundaries are not serialized into the
target. Legacy full lists are preserved, not reclassified. Consumers must
replace contradictory_junction_order with junction_adjacency_absent and
inspect severity. See docs/protocol.md for duplicate IDs and conflicts.
No new dependent-finding undo or route-preview invalidation mechanism.

## Offline verification on 2027-01-01

macOS 27.3 (26C62), arm64; isolated
`ec04879aa569fa5ed7d88286067ee9cdc8007922`, default desktop features.

```sh
cargo test --locked --offline -p GENtle --lib desired_construct
cargo check --locked --offline -q
cargo build --locked --offline --bin gentle --bin gentle_cli --bin gentle_mcp
cargo build --locked --offline --features lua-interface --bin gentle_lua
```

32 passed, none ignored. Check and builds passed (non-fatal macOS linker
warning about compact unwind offsets). Coverage included closure-only save,
shuffled sparse constraints, either authority after reorder, multiple rules
in either order, duplicate IDs, length conflicts, defaults, rendered removal,
read-only rendering and the pinned legacy fingerprint.

CLI and MCP: separate temporary projects, fresh process per operation.
Two note IDs on one displaced pair survived save, project reload, restoration
of adjacency and a second reload with both notes and authorities intact.
Target fingerprints agreed across adapters, changing from
`f38ef3903d0e9c82f545f9833263d62ffad01f4ded908311bc20e4d2ecce5e08`
to `610a20bb2e338a8af32cf33b6f13df7aeeab0975bedc9adf67c6e0145ab368fe`.
Fixed displacement, duplicate rule IDs, stale expected digest and identical
resubmission were refused without writing the project.

CLI, MCP and Lua agreed on fixed displacement, duplicate-ID rejection
and accepting flexible displacement. **Finding-code parity is not established**:
the save handler forwards message text, not the validation finding IDs.
Lua was checked in memory, not for restart persistence. JS was not run:
no cached V8 archive for the offline build.

### Editor restart

A disposable cold-start probe on the original code reproduced data loss:
after saving two displaced flexible notes and reloading the project from
disk, the store contained both but the fresh editor had zero for the same
`desired.construct.1` ID. Opening alone did not write. An explicit save
of the default draft replaced both rules because the editor obtained the
expected fingerprint at save time instead of retaining the one loaded.

On the local correction to the same SHA, the editor binds to the project
instance, loads the saved default by exact ID and keeps the loaded or
last-saved fingerprint. Another ID requires an explicit load to replace an
existing record. No change to serialization or engine validation.

The post-fix library run (`cargo test --locked --offline --lib --
desired_construct qa_pointer_roundtrip --nocapture`) passed all 33 editor
and desired-construct regressions plus one temporary, unrelated heatmap
interaction probe. In particular,
`saved_rules_reopen_in_fresh_editor_and_stale_draft_cannot_replace_them`
verified the disk round trip, both flexible notes, read-only binding, restored
order, a rejected stale write from a second editor, reload and project
switch. The post-fix `cargo check --locked --offline -q` also passed.
The temporary probe is not part of the checkout; use the original
`desired_construct` filter for the 33 repository tests.

The isolated desktop process started and exited cleanly, but the Mac was
locked. Manual add/reorder/save/restart/restore in the native window and
native Windows remain open. No native result is inferred from egui.

## Future design decisions, not implemented here

Keep three independent axes: what must be conserved, which choices are
deliberately left open, and which edits are authorized. Distinguish an
unspecified choice from a requested random library member. Report remaining
degrees of freedom without treating all of them as defects.

A method-specific conflict can motivate a separate, reviewable change proposal,
never an automatic edit of a source record. A synonymous coding change preserves
translation, not necessarily regulation. Protect poorly understood promoters
and explicitly protected transcription-factor motifs, including overlaps with
coding regions. Protection takes precedence over a planner preference. Show
the conflicting requirements and leave the design unresolved rather than
inferring permission from missing annotations. No sequence rewrite, motif
detector, library sampling, or new strategy adapter is part of this patch.
