# Claude Review: Evidence-Bound Reporting

Read-only review of GENtle (`gentle_rs`), from the repository root containing
this prompt. Inspect the working tree including the proposed documents, not
just the last commit. Cite the revision if available; otherwise say which
files you inspected. Use Read, Grep and Glob only. No edits, shell commands,
builds, tests, network calls, agent delegation or acceptance claims. The Main
thread owns verification. Do not start a parallel verification effort.

The owner approved [D3 and three related rules](decisions.md#preserve-evidence-and-withhold-unsupported-conclusions):
retain supported evidence but refuse unsupported conclusions, recheck saved
inputs before reuse, put assumptions beside results, and identify shortened
lists. Review the design, not whether to adopt those principles.

Read the [original Codex plan](evidence_bound_reporting_plan.md). It starts
with E1 (visible limits using existing records), then E2 (saved input binding),
E3 (engine enforcement per conclusion) and E4 (parity and a second consumer).
The first example is the [plasmid report](whole_plasmid_site_directed_mutagenesis_plan.md).
The wider roadmap context is [Phase F](roadmap.md#phase-f-interpretation-later).

Check these claims against the source rather than assuming them:

1. Follow `CandidateListDisclosure` from
   `crates/gentle-protocol/src/site_directed_mutagenesis.rs` through
   `src/engine/analysis/site_directed_mutagenesis.rs`, `src/engine.rs`,
   `src/engine/ops/operation_handlers.rs` and `src/engine/protocol.rs`.
   Does E1 preserve strict v1 readers, absent fields and list ownership
   through `OpResult`, including selection and replacement? Distinguish an
   omitted row, an exact limit, UI pagination and an incomplete search.
2. Compare `src/app/site_directed_mutagenesis_ui.rs`, the cartoon projection,
   [GUI manual](gui/quikchange-mutagenesis-workspace.md) and [protocol](protocol.md).
   Can a user or agent see a value without its reference and material caveat?
   Which field can support a concise label without guessing from free text?
3. Identify actual persistence and reuse paths. Which already check input
   identity at commit time, and which check only GUI revisions or an output
   digest? Can stale, missing or legacy bindings be inspected safely without
   authorizing replay? Flag any proposed wire change that needs versioning.
4. Challenge D3 with a mixed report: one supported result, one missing
   premise and an operation requiring the latter. Where must enforcement
   live so CLI, MCP and Agent Assistant cannot bypass it? Respect existing
   refusals and the [descriptor boundary](claim_evidence_current_model_audit.md#stage-1-descriptor-boundary).
   Do not propose enzyme-specific rules or a universal evidence schema.

Reply in German. Give prioritized findings with file, line, counterexample
and smallest correction. Separate current defects from plan risks and
missing test evidence. End with a revised minimal sequence, the first
independently reviewable change, its decisive regression cases and any
genuinely unresolved owner decision. If no blocker is found, say so.
