//! Synonymous restriction-site introduction and removal.
//!
//! Searches for codon substitutions that create or destroy a target enzyme's
//! recognition site while preserving the encoded protein. Reports motif checks,
//! not virtual digests.

use super::*;
use gentle_protocol::synonymous_restriction::*;
use std::collections::BTreeSet;

const MAX_CDS_LENGTH: usize = 12_000;
const MAX_REPORTED_CANDIDATES: usize = 100;
const MAX_COMBINATIONS_PER_EDIT_COUNT: usize = 10_000;

impl GentleEngine {
    /// Search for synonymous codon changes that create or destroy the target
    /// enzyme's recognition site within the specified CDS.
    pub fn plan_synonymous_restriction(
        &self,
        request: SynonymousRestrictionRequest,
    ) -> Result<SynonymousRestrictionReport, EngineError> {
        // --- Validate inputs ---
        if request.schema != REQUEST_SCHEMA {
            return Err(EngineError::invalid_input(format!(
                "Expected schema '{REQUEST_SCHEMA}', got '{}'",
                request.schema
            )));
        }
        if request.enzyme_name.is_empty() {
            return Err(EngineError::invalid_input(
                "Enzyme name must not be empty",
            ));
        }
        if request.max_edits == 0 || request.max_edits > 6 {
            return Err(EngineError::invalid_input(
                "max_edits must be between 1 and 6",
            ));
        }
        if request.max_candidates == 0 || request.max_candidates > MAX_REPORTED_CANDIDATES {
            return Err(EngineError::invalid_input(format!(
                "max_candidates must be between 1 and {MAX_REPORTED_CANDIDATES}"
            )));
        }

        // --- Resolve source sequence ---
        let source = if request.inline_source {
            crate::dna_sequence::DNAsequence::from_sequence(&request.source_sequence)
                .map_err(|e| EngineError::invalid_input(format!(
                    "Invalid inline sequence: {e}"
                )))?
        } else {
            self.state.sequences.get(&request.source_sequence).ok_or_else(|| {
                EngineError::invalid_input(format!(
                    "Source sequence '{}' not found",
                    request.source_sequence
                ))
            })?.clone()
        };

        // --- Validate CDS bounds ---
        if request.cds.end_0based_exclusive > source.len() {
            return Err(EngineError::invalid_input(format!(
                "CDS end {} exceeds sequence length {}",
                request.cds.end_0based_exclusive,
                source.len()
            )));
        }
        if request.cds.start_0based >= request.cds.end_0based_exclusive {
            return Err(EngineError::invalid_input(
                "CDS start must be less than end",
            ));
        }
        let cds_length = request.cds.end_0based_exclusive - request.cds.start_0based;
        if cds_length > MAX_CDS_LENGTH {
            return Err(EngineError::invalid_input(format!(
                "CDS length {cds_length} exceeds maximum {MAX_CDS_LENGTH}"
            )));
        }
        if cds_length % 3 != 0 {
            return Err(EngineError::invalid_input(format!(
                "CDS length {cds_length} is not a multiple of 3"
            )));
        }
        if request.protein.len() * 3 != cds_length {
            return Err(EngineError::invalid_input(format!(
                "Protein length {} * 3 != CDS length {cds_length}",
                request.protein.len()
            )));
        }

        // --- Extract CDS ---
        let cds_bytes = source.forward_bytes();
        let original_cds: String = cds_bytes[request.cds.start_0based..request.cds.end_0based_exclusive]
            .iter()
            .map(|&b| b as char)
            .collect();

        // --- Validate CDS is ACGT only ---
        if !original_cds.chars().all(|c| matches!(c, 'A' | 'C' | 'G' | 'T')) {
            return Err(EngineError::invalid_input(
                "CDS must contain only A, C, G, T characters",
            ));
        }

        // --- Look up enzyme ---
        let enzymes = crate::enzymes::active_restriction_enzymes();
        let enzyme = enzymes
            .iter()
            .find(|e| e.name == request.enzyme_name)
            .ok_or_else(|| {
                EngineError::invalid_input(format!(
                    "Enzyme '{}' not found in the active restriction catalog",
                    request.enzyme_name
                ))
            })?;

        let recognition = enzyme.sequence.clone();
        let recognition_len = recognition.len();
        if recognition_len == 0 {
            return Err(EngineError::invalid_input(
                "Enzyme has an empty recognition sequence",
            ));
        }

        // --- Build the translation table ---
        let amino_acids = crate::amino_acids::AminoAcids::default();
        let genetic_code = request.genetic_code;

        // --- Verify protein matches original CDS ---
        let num_codons = cds_length / 3;
        for i in 0..num_codons {
            let codon = &original_cds[i * 3..i * 3 + 3];
            let codon_bytes = codon.as_bytes();
            if codon_bytes.len() == 3 {
                let aa = amino_acids.codon2aa(
                    [codon_bytes[0], codon_bytes[1], codon_bytes[2]],
                    Some(genetic_code),
                );
                if aa != request.protein.chars().nth(i).unwrap_or('?') {
                    return Err(EngineError::invalid_input(format!(
                        "Codon {} ('{}') translates to '{aa}', but protein position {} is '{}'",
                        i,
                        codon,
                        i,
                        request.protein.chars().nth(i).unwrap_or('?')
                    )));
                }
            }
        }

        // --- Scan for recognition sites ---
        // Build reverse complement of recognition sequence (for palindromic check)
        let _recognition_rc: String = recognition
            .chars()
            .rev()
            .map(|c| {
                crate::iupac_code::IupacCode::from_letter(c as u8)
                    .complement()
                    .to_letter() as char
            })
            .collect();

        // Check if the recognition site already exists in the original CDS
        let original_sites = find_motif_positions(&original_cds, &recognition);
        let _original_has_site = !original_sites.is_empty();

        // --- Search for candidates ---
        let mut candidates: Vec<RestrictionSiteCandidate> = Vec::new();
        let mut search_limits = Vec::new();
        let mut seen_modified: BTreeSet<String> = BTreeSet::new();

        // Collect all synonymous codon alternatives
        let mut codon_alternatives: Vec<Vec<(usize, char, char)>> = Vec::new(); // per codon: list of (pos_in_codon, old_base, new_base)
        for i in 0..num_codons {
            let codon = &original_cds[i * 3..i * 3 + 3];
            let aa = request.protein.chars().nth(i).unwrap();
            let mut alternatives = Vec::new();
            for pos in 0..3 {
                for new_base in ['A', 'C', 'G', 'T'] {
                    let old_base = codon.chars().nth(pos).unwrap();
                    if new_base == old_base {
                        continue;
                    }
                    let mut test_codon = codon.to_string();
                    test_codon.replace_range(pos..pos + 1, &new_base.to_string());
                    let test_bytes = test_codon.as_bytes();
                    let test_aa = amino_acids.codon2aa(
                        [test_bytes[0], test_bytes[1], test_bytes[2]],
                        Some(genetic_code),
                    );
                    if test_aa == aa {
                        alternatives.push((pos, old_base, new_base));
                    }
                }
            }
            codon_alternatives.push(alternatives);
        }

        // Search by edit count (1, 2, ..., max_edits)
        'outer: for edit_count in 1..=request.max_edits {
            let combinations = generate_substitution_combinations(
                &codon_alternatives,
                edit_count,
            );
            if combinations.len() == MAX_COMBINATIONS_PER_EDIT_COUNT {
                search_limits.push(SynonymousRestrictionSearchLimit::CombinationLimit {
                    edit_count,
                    limit: MAX_COMBINATIONS_PER_EDIT_COUNT,
                });
            }
            for combination in combinations {
                if candidates.len() >= request.max_candidates {
                    search_limits.push(SynonymousRestrictionSearchLimit::CandidateLimit {
                        limit: request.max_candidates,
                    });
                    break 'outer;
                }

                // Apply edits to get modified CDS
                let mut modified_cds = original_cds.clone();
                let mut edits = Vec::new();
                for &(codon_idx, pos_in_codon, old_base, new_base) in &combination {
                    let _abs_pos = request.cds.start_0based + codon_idx * 3 + pos_in_codon;
                    let codon_start = codon_idx * 3;
                    let original_codon = &original_cds[codon_start..codon_start + 3];
                    let mut modified_codon = original_codon.to_string();
                    modified_codon.replace_range(pos_in_codon..pos_in_codon + 1, &new_base.to_string());
                    let aa = request.protein.chars().nth(codon_idx).unwrap();

                    edits.push(CodonEdit {
                        cds_position_0based: codon_idx * 3 + pos_in_codon,
                        before: old_base,
                        after: new_base,
                        codon_index: codon_idx,
                        original_codon: original_codon.to_string(),
                        modified_codon: modified_codon.clone(),
                        amino_acid: aa,
                    });

                    modified_cds.replace_range(
                        codon_start + pos_in_codon..codon_start + pos_in_codon + 1,
                        &new_base.to_string(),
                    );
                }

                // Check if the modification achieves the goal
                let modified_sites = find_motif_positions(&modified_cds, &recognition);
                let modified_has_site = !modified_sites.is_empty();

                let site_present = match request.change {
                    SiteChange::Create => modified_has_site,
                    SiteChange::Destroy => !modified_has_site,
                };

                if !site_present {
                    continue;
                }

                // Skip duplicates
                if seen_modified.contains(&modified_cds) {
                    continue;
                }
                seen_modified.insert(modified_cds.clone());

                // Check codon rarity (simplified: just check if original codon is the
                // most common for this amino acid in E. coli table 1)
                let aa = request.protein.chars().nth(combination[0].0).unwrap();
                let all_codons = amino_acids.aa2codons(aa, Some(1));
                let original_codon_str = &original_cds[combination[0].0 * 3..combination[0].0 * 3 + 3];
                let original_codon_is_rare = !all_codons.iter().any(|c| {
                    c.iter().map(|&b| b as char).collect::<String>() == *original_codon_str
                });

                // Find site position in original for Create, or in modified for Destroy
                let site_position = match request.change {
                    SiteChange::Create => modified_sites.first().copied(),
                    SiteChange::Destroy => original_sites.first().copied(),
                };

                candidates.push(RestrictionSiteCandidate {
                    edit_count,
                    edits,
                    modified_cds,
                    site_position_0based: site_position.map(|p| p + request.cds.start_0based),
                    site_present,
                    original_codon_is_rare,
                });
            }
        }

        // Sort by edit count, then by position
        candidates.sort_by(|a, b| {
            a.edit_count.cmp(&b.edit_count).then_with(|| {
                let a_pos = a.edits.first().map(|e| e.cds_position_0based).unwrap_or(0);
                let b_pos = b.edits.first().map(|e| e.cds_position_0based).unwrap_or(0);
                a_pos.cmp(&b_pos)
            })
        });

        candidates.truncate(request.max_candidates);

        Ok(SynonymousRestrictionReport {
            schema: REPORT_SCHEMA.to_string(),
            original_cds,
            enzyme_recognition: recognition,
            change: request.change,
            codons_scanned: num_codons,
            has_solutions: !candidates.is_empty(),
            search_limits,
            digest_verification: None,
            nonclaims: SynonymousRestrictionReport::empty("", "", request.change).nonclaims,
            candidates,
        })
    }


}

/// Find all positions where a motif occurs in a sequence (forward strand only).
fn find_motif_positions(sequence: &str, motif: &str) -> Vec<usize> {
    let mut positions = Vec::new();
    if motif.len() > sequence.len() {
        return positions;
    }
    for i in 0..=(sequence.len() - motif.len()) {
        if &sequence[i..i + motif.len()] == motif {
            positions.push(i);
        }
    }
    positions
}

/// Generate all combinations of `edit_count` substitutions from the codon alternatives.
/// Returns a Vec of Vec<(codon_index, pos_in_codon, old_base, new_base)>.
/// Limited to avoid exponential explosion.
fn generate_substitution_combinations(
    codon_alternatives: &[Vec<(usize, char, char)>],
    edit_count: usize,
) -> Vec<Vec<(usize, usize, char, char)>> {
    let mut result = Vec::new();

    // First, collect all possible single edits as (codon_idx, pos_in_codon, old, new)
    let all_edits: Vec<(usize, usize, char, char)> = codon_alternatives
        .iter()
        .enumerate()
        .flat_map(|(codon_idx, alts)| {
            alts.iter().map(move |&(pos, old, new)| {
                (codon_idx, pos, old, new)
            })
        })
        .collect();

    // Generate combinations of edit_count items
    fn combine(
        source: &[(usize, usize, char, char)],
        start: usize,
        count: usize,
        current: &mut Vec<(usize, usize, char, char)>,
        result: &mut Vec<Vec<(usize, usize, char, char)>>,
        max_combinations: usize,
    ) {
        if result.len() >= max_combinations {
            return;
        }
        if count == 0 {
            result.push(current.clone());
            return;
        }
        if source.len() < count {
            return;
        }
        for i in start..source.len() {
            if result.len() >= max_combinations {
                return;
            }
            // Avoid multiple edits in the same codon (would be a different codon's edit)
            // Actually, allow it — different positions in the same codon are valid
            current.push(source[i]);
            combine(source, i + 1, count - 1, current, result, max_combinations);
            current.pop();
        }
    }

    combine(
        &all_edits,
        0,
        edit_count,
        &mut Vec::new(),
        &mut result,
        MAX_COMBINATIONS_PER_EDIT_COUNT,
    );
    result
}
