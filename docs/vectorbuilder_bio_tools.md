# VectorBuilder Bio Tools: GENtle Coverage

Compared on 2026-12-04 against GENtle `887a7c51` and the 19 entries in
[VectorBuilder's Bio Tools overview](https://en.vectorbuilder.com/tool/overview.html).
**Core** means there is a user-facing route for the main task, not that every
option or result matches. **Partial** means a specific part of the task is
missing or unverified. **Gap** means no user-facing equivalent was found in the
engine, shell glossary or manuals. The last column records unselected follow-ups,
not release gates. This is a software comparison, not a review of VectorBee,
the separate online vector-design studio, ordering, delivery or GMP services.

| Tool | Status | What GENtle offers; what is still open |
|---|---|---|
| shRNA target design | Gap | The [follow-up vocabulary](../integrations/clawbio/experimental_followup_requests.md) names shRNA; that is not a target-design tool. Track as a separate scope decision, not as part of guide or microRNA support. |
| gRNA target design | Partial | [Guide setup](gui/patterns-and-grna-setup.md) and [guide filtering](cli/guides.md) exist. Specificity ranking remains a separate [editing-preparation item](base_prime_editing_preparation.md); a practical-filter pass is not specificity validation. |
| Primer design | Core | The [PCR designer](gui/primer-qpcr-and-sequence-specific-rt-design.md) and [primer commands](cli/primers.md) design and review pairs; no need to build another designer. |
| Sequence alignment | Core (updated after audit) | [Pairwise local/global alignment](cli/dotplot.md#comparing-proteins-or-translated-dna) supports DNA, BLOSUM62 protein alignment and comparison of translated DNA with independently selected reading frames. |
| Sequence dot plot | Core | [Dotplot workspace](gui/map-modes-and-dotplot-workspace.md) and [shell](cli/dotplot.md) support self- and pairwise plots, including reverse-complement comparisons. |
| GC content | Partial | The viewer has a [GC track](gui/toolbar-buttons.md) with [tested binning](../src/gc_contents.rs). Track a whole-sequence/selected-range numeric readout with base counts, an explicit ambiguous-base denominator and a separately labelled CpG-island prediction; these are distinct outputs on the [vendor's tool](https://en.vectorbuilder.com/tool/gc-content-calculator.html). |
| DNA secondary structure | Gap | The existing [folding command](cli/rna-structure.md) accepts single-stranded **RNA** only. A DNA-specific prediction would need a DNA model; do not relabel the RNA result. |
| DNA reverse complement | Core | The DNA toolbar offers Rev, Comp and RevComp; the [engine example](cli/operation-examples.md) shows a reverse-complement product without replacing the input. |
| Codon table | Partial | [Bundled assets](../assets/README.md) distinguish translation tables from preferred codons. Neither is a browsable, sourced table of per-species usage frequencies. |
| Codon optimization | Partial | [Sequence design](cli/sequence-design.md) supports bounded synonymous changes; [reverse translation](gui/loading-and-creating-sequences.md) offers codon preferences. Broader codon objectives already have a [plan](dna_sequence_optimization_plan.md); these are not a general host-optimization verdict. |
| DNA translation | Core | [Transcript/CDS derivation](cli/dotplot.md) returns translated protein from annotated DNA, with [translation-table provenance](gui/loading-and-creating-sequences.md). This verifies the core conversion, not every input mode of a standalone translator. |
| DNA mass/moles | Gap | Track a bidirectional converter with explicit units and strand/length assumptions. A DNA size filter is not a converter. |
| RNA mass/moles | Gap | Track both directions using RNA-specific molecular mass; do not silently reuse the DNA assumption. |
| Protein mass/moles | Gap | GENtle [estimates unmodified protein mass](../src/amino_acids.rs), but does not expose a bidirectional amount converter. Reuse the estimate or accept a supplied molecular weight. |
| OD260 to concentration | Gap | Track a calculator that reports the chosen nucleic-acid factor, path-length convention, dilution and output units alongside the estimate. |
| Mass from molarity | Gap | Track a general solution calculator taking molecular weight, target molarity and final volume, with explicit units. |
| Dilution | Gap | Track stock and diluent volumes for a specified final volume; flag impossible inputs rather than returning a negative volume. |
| OD600 to cell count | Gap | Track only a calibration-based estimate. Report the calibration and units; without one, report that cell count is unavailable. |
| ORF database search | Partial | [GenBank accession fetch](gui/loading-and-creating-sequences.md) and the [local ORF overlay](gui/toolbar-buttons.md) exist. [VectorBuilder's search](https://en.vectorbuilder.com/tool/orf-search.html) retrieves database records by name, symbol or accession. Track species-aware lookup and inspection of versioned transcript/CDS alternatives before import; scanning the displayed sequence is not a substitute. |

**Suggested first step:** implement mass/moles, mass from molarity and dilution
as read-only calculations sharing unit handling. Check a round trip, mixed
units and invalid inputs before adding optical-density tools, which require
measurement assumptions. No project mutation or vendor account is needed.
