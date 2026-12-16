# Background Assets

This directory contains optional background images used by GENtle windows.
`window_backdrops.tsv` records the reviewable built-in image assignment. Users
override image paths and both gradient colours in the local GUI settings; a
missing or unresolvable image is replaced automatically by GENtle's uniform green
gradient placeholder rather than a blank or broken surface.

- `Synthetic_Biology.png` is a generated bitmap added on 2026-06-05 for a
  future synthetic-biology window. Prompt summary: a legally distinct,
  cheerful puppet-like chef scientist cooking a playful molecular-biology
  experiment at a lab bench, with pipettes, tubes, agar plates, a thermocycler,
  electrophoresis box, plasmid maps, flasks, and negative space for UI overlay.
- `synthetic_biology_chef.png` is a Codex-generated alternate created on
  2026-06-05 with the same legally distinct lab-chef concept and preserved as
  an additional candidate background for future synthetic-biology UI work.
- `uniprot-logo.img.0df091.svg` is the [UniProt Consortium's wordmark](https://www.uniprot.org/uniprot-logo.img.0df091.svg),
  retrieved on 2026-12-01. GENtle uses it to identify UniProt as an evidence
  source in the Protein Evidence window, not to imply endorsement. The SVG is
  embedded so the background requires no network request.
