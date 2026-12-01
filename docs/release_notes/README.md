# Internal Release Notes

This directory stores versioned internal release-note drafts and signoff notes.
Keep one Markdown file per internal tag in this directory.

## Releases

| Version | Release status / date | Primary focus |
| --- | --- | --- |
| [`v0.1.0-internal.14`](release_notes_v0.1.0-internal.14.md) | Development draft; no selected candidate, tag or packages | Next internal development cycle; exact-source release gates pending |
| [`v0.1.0-internal.13`](release_notes_v0.1.0-internal.13.md) | Published prerelease at `42b92fae`, 2026-11-25; headless container published, native assets not attached as of 2026-12-01 | Early containers and racks, provider-neutral expression review and explicit storage projection; native recovery remains separate |
| [`v0.1.0-internal.12`](release_notes_v0.1.0-internal.12.md) | Published prerelease at `5e6201a6`, 2026-10-13; three native packages, four JSON receipts and container | First published `package-opt1` cycle; independent native/performance and scientific acceptance pending |
| [`v0.1.0-internal.11`](release_notes_v0.1.0-internal.11.md) | Published with all three native packages and container at `a51bbc06`, 2026-09-30 | Gene-informed primer-pair GUI, source-aware isoform comparison, TSS collections, vector reports and self-contained packages |
| [`v0.1.0-internal.10`](release_notes_v0.1.0-internal.10.md) | Published 2026-09-18; exact-candidate acceptance ledger remains pending | Genome evidence, corrected TFBS/TSS profiles, transcript-aware assays and annotated GenBank/EMBL export |
| [`v0.1.0-internal.9`](release_notes_v0.1.0-internal.9.md) | 2026-06-05 | macOS child windows, GUI profiling, ClawBio envelopes, and rack/plate exports |
| [`v0.1.0-internal.8`](release_notes_v0.1.0-internal.8.md) | 2026-05-28 | agent-surface formalization, workspace extraction, and interim stabilization |
| [`v0.1.0-internal.7`](release_notes_v0.1.0-internal.7.md) | 2026-05-11 | pre-refactor stability and adapter consolidation |
| [`v0.1.0-internal.6`](release_notes_v0.1.0-internal.6.md) | 2026-04-24 | regulatory evidence, motif reasoning, and automation handoff |
| [`v0.1.0-internal.5`](release_notes_v0.1.0-internal.5.md) | 2026-04-15 | protein-aware planning and construct reasoning |
| [`v0.1.0-internal.4`](release_notes_v0.1.0-internal.4.md) | 2026-04-07 | sequencing confirmation, RNA mapping, and multi-sequence dotplots |
| [`v0.1.0-internal.3`](release_notes_v0.1.0-internal.3.md) | 2026-03-31 | DNA-window workflows, RNA/splicing entry points, and promoter retrieval |
| [`v0.1.0-internal.2`](release_notes_v0.1.0-internal.2.md) | 2026-03-26 | deterministic agents, cloning workflows, and expert-view hardening |

The `.10` historical ledger remains bound to `84f34a9e`; later development
checks cannot certify it. The `.11` notes describe changes since that baseline
and keep their own acceptance status. The successful `.11` artifact cycle does
not close scientific/GUI acceptance. The `.12` ledger separately records its
successful `package-opt1` artifact cycle without promoting it to those verdicts.

`v0.1.0-internal.1` predates this versioned release-note directory. Historical
outcomes remain available in [`../CHANGELOG.md`](../CHANGELOG.md) and Git.
