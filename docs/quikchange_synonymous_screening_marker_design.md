# Optional synonymous restriction marker for QuikChange-style SNP mutagenesis

## Scope

The existing requested SNP remains the primary intended edit. A read-only planner may propose one additional single-nucleotide substitution solely to create or remove a diagnostic restriction pattern. The extra substitution must be synonymous relative to the SNP-only predicted coding sequence; the primary SNP itself may be missense, synonymous, nonsense or stop-lost.

This capability is limited to circular plasmid/construct sequence design. It does not cover genomic editing, indels, codon optimisation or arbitrary multi-edit design.

## Candidate eligibility

Automatic proposals require exactly one CDS overlapping the requested SNP, represented as one exact span with an interpretable strand, codon start and available NCBI translation table. The marker coordinate must also overlap only that resolved CDS; a second CDS at either edit coordinate excludes the proposal. Missing or malformed coding qualifiers, absent CDS, joined/complex CDS and multiply overlapping CDS are reported as unsupported rather than defaulted or guessed.

The marker search is bounded by an explicit maximum circular distance from the SNP, candidate limit and enzyme-name set. If the set is empty, the engine-owned preferred diagnostic set is used. DpnI is excluded because its role here is methylation-dependent parental-template removal, not ordinary diagnostic screening. Motifs are evaluated by GENtle's shared circular IUPAC-aware restriction machinery.

Every candidate must:

- alter exactly one additional genomic nucleotide;
- preserve the affected amino acid in the SNP-only coding sequence under the resolved genetic code;
- change the chosen enzyme's whole-plasmid site placement, count or circular fragment pattern;
- fit at least one recomputed overlapping-primer geometry containing both edits.

## Whole-plasmid comparison and ranking

Each row reports parent, SNP-only and SNP-plus-marker site counts and predicted circular digest fragment lengths. Ranking prefers an exact SNP-only versus combined fragment-pattern difference, then fewer combined whole-plasmid cuts, shorter SNP-to-marker distance and feasible combined primers. A count change with the same predicted fragment lengths is retained only with a prominent limitation and is not ranked as practically useful. Multiple-cut patterns are shown in full rather than simplified to a unique-site claim.

The planner reports motif ambiguity and search/ranking bounds. It does not model vendor buffer compatibility, activity, star activity, methylation without metadata, partial digestion, gel resolution, expression, folding or codon-usage effects.

## Primer and materialisation semantics

SNP-only primers remain the legacy baseline. For every marker candidate the engine recomputes the forward/reverse complementary primer sequences, edit offsets, melting temperature, GC fraction, score and warnings from the combined sequence; it never decorates an SNP-only primer.

Preview, rendering, opening and selection are read-only. No candidate is auto-selected. The user may reversibly select either requested SNP only or one exact returned marker candidate. Only **Create derived sequence** executes the mutating operation. GUI apply is disabled if the project mutation revision has changed since preview. The operation revalidates the exact candidate against the current policy and template, rejects a selection when marker search is disabled, creates one derived sequence exactly once, preserves the parent, and uses the existing From/To lineage, journal, dirty revision and undo/redo machinery.

Existing operation/report JSON remains valid: marker policy and selection are optional/defaulted, and additive report fields are omitted when not used.

## Nonclaims

A diagnostic restriction pattern neither performs nor proves the requested edit. It is a clone-screening aid only. Sequencing of the intended edit and relevant surrounding construct remains required. The represented PCR product remains a predicted nicked circular DNA intermediate, not a verified isolated or covalently closed clone.
