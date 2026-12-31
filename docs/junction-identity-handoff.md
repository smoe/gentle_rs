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
