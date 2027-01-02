## Serial Gel (Ladder View)

<!-- manual-counterparts:start -->
Related CLI reference: [Racks, Pools and Ladders](../cli/racks-pools.md).
These topic links do not imply identical feature coverage across interfaces.
<!-- manual-counterparts:end -->

Use [Pool and arrangement gels](#pool-and-arrangement-gels) to review lane
order and compare predicted products with the ladder. For a single sequence,
[preview a restriction digest](#preview-a-restriction-digest).

### Preview a restriction digest

In the DNA sequence window, open **Engine Ops > Core cloning operations**.
Enter the restriction enzymes and click **Preview Digest Gel** next to **Digest**.
The predicted fragments appear together in one sample lane, including when a
single cut linearizes a circular template. This is a simulation, not a measured
gel. The preview creates no project sequences, containers or undo entry.

The preview shows the resolved enzyme names and uses the existing **gel
ladders** setting (blank means automatic). **Gel: TAE/TBE** changes the virtual
migration model, not the digest reaction. After changing the template, enzymes,
buffer or ladders, click again to refresh the preview. Expand
**Theoretical fragment concentration (optional)** to enter a template
amount (pmol) and a final digest volume (uL). Enter both values or leave
both blank. Click **Preview Digest Gel** again after editing. The estimate
is per predicted fragment instance, assuming complete digestion and no
loss; it is not a measured yield or a concentration per gel band.
Use **Copy Digest Gel SVG** to copy the current simulation to the clipboard.
The SVG labels the sample lane with the resolved enzymes and identifies it as
predicted. Use **Digest** only if you want to keep the fragments in the project.
Open **Predicted fragments** to see each fragment's number, gel size, topology,
and duplex core spans, even when fragments share a band. The gel size and
band labels use the distance along the reference strand between consecutive
cuts or template ends. A circular fragment may continue through position 1.
Duplex core spans count bases from 1 in traversal order and exclude
separately stored overhangs. End cuts show both strand boundaries from 0.
Click a band in the sample lane or choose it from the band list to show
just its fragments. A merged band shows each member separately; its apparent
size does not identify a single fragment. Select **View map** next to one
fragment to see its predicted product map, or copy that map as SVG. Use
**All predicted fragments** to remove the filter.

Check the rows you want to keep and click **Keep N selected fragment(s)**.
Reviewing a band or map does not check any rows. Checked rows remain selected
across band filters, and the button counts all of them. It adds only those
fragments (including their overhangs) in one undoable step, with the original
fragment numbers in their IDs. If the preview has
changed, run it again and select the rows again. **Digest** still keeps all
fragments.

You can also set **Fragment map** to a fragment number before refreshing
the preview to include its SVG for copying. Set it back to zero to omit it.
Both methods show the predicted product, not an interval on the input sequence. When its
displayed length differs from the gel size, the map is labeled **duplex core**.
For the same read-only simulation without a GUI, use
[`PreviewRestrictionDigestGel`](../protocol.md#restriction-digest-gel-preview)
through the shared `op` route.

#### Review the predicted digest of an assembly

Open the assembled product and use the same read-only digest preview. Select
a sample band, then read **Recorded assembly origin** for each member. For a
Gibson product with recorded spans, the names identify which source fragments
contribute to the retained duplex core. A row can list more than one source;
an engineered junction is named but not assigned to a source. The SVG's
fragment table also shows these labels, abbreviated where necessary.
Missing or changed product records do not get inferred from band size, even
when the project contains plausible source sequences.

Compare the predicted positions with any experimental gel separately. The
preview does not take observations as input or validate a clone. No fragment
is retained unless you choose an explicit **Keep** action.

#### Compare a synonymous restriction candidate

Under **Engine Ops > Synonymous restriction-site engineering**, run the
motif preview first. Enter a result number in **Virtual digest candidate**
and run the preview again to compare that candidate with the original. Leave
the number at zero to skip the simulation. The result gives the predicted
fragment lengths for both and says whether the simulated cut changed at the
reported motif. Equal fragment lengths do not always mean equal results: a
single circular cut opens one full-length fragment. Nothing is saved or
applied by this comparison.

### Pool and arrangement gels

When pool members are available, Engine Ops shows a virtual agarose-gel preview:

- one or two DNA ladders are auto-selected to span the pool bp range
- ladders are drawn in lanes next to a pool lane (bands from pool members)
- pool-band labels show bp, with multiplicity when multiple members have the
  same length

Serial gel export is available in two places:

- Engine Ops (`Export Pool Gel SVG`) for current sequence-id inputs.
- Main lineage page:
  - `Arrangements` table: `Preview Gel` opens an in-app serial-gel preview with
    live left/right ladder selectors, a rendered gel image, `Save to
    Arrangement`, and `Export SVG...`.
    Preview and gel-export controls are enabled only for `Serial`
    arrangements; `Plate` arrangements remain available for rack/plate work
    and show the engine-owned serial-only readiness explanation on the disabled
    gel controls.
  - `Containers` table: `Gel SVG` exports one lane for that container;
    `Export Pool` calls `collections run export-pool` and writes one
    `gentle.pool.v1` artifact. The action is disabled for empty or
    non-exclusive containers and for in-silico `Selection` containers, matching
    the shared engine preflight. After the native save dialog closes,
    validation, serialization, and writing run in a
    detached engine snapshot; the GUI reports success only after decoding and
    validating the typed export report against the requested container and
    destination path.
  - `Arrangements` table: `Export Gel` exports all lanes defined in that
    arrangement, using the arrangement's saved ladder pair when present or auto
    ladder selection otherwise. The canonical collection policy classifies
    this as context-agnostic `arrange`, preserving the declared lane order.
  - `Arrangements` table: `Open Lanes` lets you open one chosen lane or all lanes as compact DNA windows instead of always opening every lane at once.
  - `Arrangements` table: `Open Rack` opens the linked physical rack draft for
    that arrangement, creating the default rack on demand for older/legacy
    arrangements that do not yet have one.
  - `Arrangements` table: `Preview Labels` opens one in-app preview of the
    deterministic label sheet scoped to that arrangement on its linked rack
    draft.
    - the same preview window then exports the SVG once the cards look ready
      to print
    - arrangement-scoped label cards now prioritize:
      - rack position
      - role
      - sequence or ladder identity
      - bp length/topology when sequence-backed
    - long arrangement/op provenance no longer overflows each card; the scope
      is shown in the sheet header instead
  - `Arrangements` table: `Carrier SVG` exports one carrier-matched front-strip
    plus module-label SVG for that arrangement from its linked rack draft,
    using the currently selected physical template and carrier-label preset.
  - `Arrangements` table: `Place on Existing Rack...` appends the arrangement
    as one contiguous block onto another saved rack.

Tutorial companion:

- [`docs/tutorial/03-07_gibson_arrangements_gui.md`](../tutorial/03-07_gibson_arrangements_gui.md)
  walks through how a Gibson apply step creates singleton output containers,
  records one reusable serial arrangement, and then exports the arrangement as
  one ladder-flanked gel.

Ladder source:

- built-in ladder catalog: `assets/dna_ladders.json` (derived from historical
  GENtle ladder data; upstream legacy files used "marker" naming)
- built-in RNA ladder catalog: `assets/rna_ladders.json`
- historical references:
  - `https://github.com/GENtle-persons/gentle-m/blob/main/src/marker.txt`
  - `http://en.wikibooks.org/wiki/GENtle/DNA_markers`

Controls:

- `ladder preset`: quick selection for common ladder pairs (or Auto)
- `gel ladders`: optional comma-separated ladder names
  - if empty, ladder selection is automatic
- `Export Pool Gel SVG`: writes the current ladder + pool band view to SVG via
  shared engine operation `RenderPoolGelSvg`
- `Arrangement Preview Gel`:
  - left/right ladder selectors can be changed independently
  - changing one side while the other stays `Auto` coerces to the same named
    ladder on both sides, so single-ladder selection remains simple
  - `Auto` on both sides previews/export uses shared engine auto ladder
    selection
  - arrangement gel preview now also exposes one shared gel-condition bundle:
    - agarose %
    - buffer (`TAE` / `TBE`)
    - topology-aware circular migration on/off
  - topology-aware mode now distinguishes explicit circular-form hints like
    `supercoiled`, `relaxed circular`, and `nicked/open circular` when those
    terms appear in sequence names/definitions/comments; otherwise circular DNA
    stays on the generic circular heuristic
  - nearby fragments that co-migrate now collapse into one merged-band
    annotation instead of drawing several indistinguishable bars
  - when the lane roles look like `vector` / `insert` / `product`, the
    right-hand detail panel adds `Comparison hints` for insert sizing and
    vector-vs-product interpretation
  - matching role badges are drawn under the lane labels, so even generic lane
    names like `Tube A/B/C` still read as vector/insert/product immediately
  - the right-hand detail panel adds `Merged-band notes` so grouped bands are
    explained as observed-vs-actual lane readouts
  - `Save to Arrangement` persists the currently selected ladder pair for later
    `Export Gel` reuse
  - condition changes refresh the preview immediately and are reused by
    `Export SVG...` from that preview window

<!-- manual-page-nav:start -->

---

[GUI Manual](../gui.md) | [Previous: Pool Distribution (Engine Ops)](pool-distribution-engine-ops.md) | [Next: Rack View](rack-view.md)
<!-- manual-page-nav:end -->
