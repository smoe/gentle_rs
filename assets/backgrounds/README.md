# Background Assets

This directory contains optional background images used by GENtle windows.
`window_backdrops.tsv` records the reviewable built-in image assignment. Users
override image paths and both gradient colours in the local GUI settings; a
missing or unresolvable image is replaced automatically by GENtle's muted
slate-to-sand gradient placeholder rather than a blank or broken surface.

The BMFZ and Odin photographs are unchanged Telegram-delivered JPEGs supplied
by Steffen Moeller. The two people-free BMFZ views show the atrium entrance and
the interior gallery leading toward the IEGT on the third floor. The text-free
Odin portrait is an optional personal preset and is not assigned to a
scientific window role. Their SHA-256 values are:

- `BMFZ_atrium_exterior_at_night.jpg`: `e3bc81a060d31ab9cdea4cc34d75c5eb49f77ac8a4b9c8c778f45c295e7091ba`
- `BMFZ_atrium_interior_IEGT.jpg`: `cbe79d5ea90cd8a8cc7aaf60babfc67854007ecfb71492fc388b909d42686f67`
- `Odin_newfoundland_portrait.jpg`: `eb045241ffb2993cd30ff76f6f58dc3ab732ce78337113e44b50ce1f1554a3ba`

The three `L3003_*.jpg` defaults are unchanged 1280 x 960 selections from
Steffen Moeller's 2026-06-29 L3.003 photogrammetry series. They were selected
for colour, broad laboratory context and the absence of people or open working
documents. Their source-preview SHA-256 values are:

- `L3003_colourful_workbench.jpg`: `fff5c8b231c705620f44cda7b4384640e442b6aa34bc803b9c0a687f2bd6423a`
- `L3003_colourful_racks.jpg`: `c4e174d1beca211db868799dab776f1381a86779e456535d39a796121e94b96d`
- `L3003_extraction_arms.jpg`: `ab12af1ab381bf64d70c84e7c7a362650399aeed9a8e152219de0e4c5a533b3d`

- `PCR_Designer.png` (*The Persistence of Primers*) is an original AI-generated
  illustration created for GENtle on 2026-12-20, not a work by Salvador Dalí.
  The brief imagined Dalí painting a glass helix above a Mediterranean bay,
  with a melting watch draped over a tube rack. It is decorative, not a
  scientific diagram. Original PNG SHA-256:
  `d4d3941432e1684920b6f788f5cd9f0d2bbf466d956896310a8de373f3e57a91`.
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
