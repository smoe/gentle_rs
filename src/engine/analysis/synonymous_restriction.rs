//! Synonymous restriction-site introduction and removal.
//!
//! Searches for motif changes; optionally compares virtual digests for one result.

use super::*;
use gentle_protocol::synonymous_restriction::*;
use std::collections::BTreeSet;

const MAX_CDS_LENGTH: usize = 12_000;
const MAX_REPORTED_CANDIDATES: usize = 100;
const MAX_COMBINATIONS_PER_EDIT_COUNT: usize = 10_000;
const MAX_DIGEST_TEMPLATE_BP: usize = 25_000;
const MAX_DIGEST_FRAGMENTS: usize = 128;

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
        if request
            .digest_candidate_1based
            .is_some_and(|rank| rank == 0 || rank > request.max_candidates)
        {
            return Err(EngineError::invalid_input(
                "Digest candidate number must be in 1..=max_candidates",
            ));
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
        if recognition.is_empty() {
            return Err(EngineError::invalid_input(
                "Enzyme has an empty recognition sequence",
            ));
        }

        // --- Build the translation table ---
        let amino_acids = crate::amino_acids::AminoAcids::default();
        let genetic_code = request.genetic_code;
        if !amino_acids.codon_tables.contains_key(&genetic_code) {
            return Err(EngineError::invalid_input(format!(
                "Translation table {genetic_code} is not available",
            )));
        }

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

        // This prototype scans literal forward-strand motif matches only.
        let original_sites = find_motif_positions(&original_cds, &recognition);
        if request.change == SiteChange::Destroy && original_sites.is_empty() {
            if request.digest_candidate_1based.is_some() {
                return Err(EngineError::invalid_input(
                    "There is no candidate to digest: the original CDS has no matching motif",
                ));
            }
            let mut report =
                SynonymousRestrictionReport::empty(&original_cds, &recognition, request.change);
            report.codons_scanned = num_codons;
            return Ok(report);
        }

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

                // Alternatives at the same base cannot both be applied.
                if combination
                    .windows(2)
                    .any(|pair| pair[0].0 == pair[1].0 && pair[0].1 == pair[1].1)
                {
                    continue;
                }

                let mut modified_cds = original_cds.clone();
                for &(codon_idx, pos_in_codon, _, new_base) in &combination {
                    let position = codon_idx * 3 + pos_in_codon;
                    modified_cds.replace_range(position..position + 1, &new_base.to_string());
                }

                let modified_sites = find_motif_positions(&modified_cds, &recognition);
                let affected_position = match request.change {
                    SiteChange::Create => modified_sites
                        .iter()
                        .copied()
                        .find(|position| original_sites.binary_search(position).is_err()),
                    SiteChange::Destroy if modified_sites.is_empty() => {
                        original_sites.first().copied()
                    }
                    SiteChange::Destroy => None,
                };
                let Some(affected_position) = affected_position else {
                    continue;
                };

                // Individually synonymous edits in the same codon need not compose.
                let translation_preserved = modified_cds
                    .as_bytes()
                    .chunks_exact(3)
                    .zip(request.protein.chars())
                    .all(|(codon, expected)| {
                        amino_acids.codon2aa([codon[0], codon[1], codon[2]], Some(genetic_code))
                            == expected
                    });
                if !translation_preserved || !seen_modified.insert(modified_cds.clone()) {
                    continue;
                }

                let edits = combination
                    .iter()
                    .map(|&(codon_idx, pos_in_codon, old_base, new_base)| {
                        let start = codon_idx * 3;
                        CodonEdit {
                            cds_position_0based: start + pos_in_codon,
                            before: old_base,
                            after: new_base,
                            codon_index: codon_idx,
                            original_codon: original_cds[start..start + 3].to_string(),
                            modified_codon: modified_cds[start..start + 3].to_string(),
                            amino_acid: request.protein.chars().nth(codon_idx).unwrap(),
                        }
                    })
                    .collect();

                candidates.push(RestrictionSiteCandidate {
                    edit_count,
                    edits,
                    modified_cds,
                    site_position_0based: Some(affected_position + request.cds.start_0based),
                    site_present: true,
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

        let digest_verification = request
            .digest_candidate_1based
            .map(|rank| {
                let candidate = candidates.get(rank - 1).ok_or_else(|| {
                    EngineError::invalid_input(format!(
                        "Digest candidate {rank} is not available in the {} returned candidates",
                        candidates.len()
                    ))
                })?;
                self.verify_synonymous_restriction_digest(&source, enzyme, &request, rank, candidate)
            })
            .transpose()?;

        Ok(SynonymousRestrictionReport {
            schema: REPORT_SCHEMA.to_string(),
            original_cds,
            enzyme_recognition: recognition,
            change: request.change,
            codons_scanned: num_codons,
            has_solutions: !candidates.is_empty(),
            search_limits,
            digest_verification,
            nonclaims: SynonymousRestrictionReport::empty("", "", request.change).nonclaims,
            candidates,
        })
    }

    fn verify_synonymous_restriction_digest(
        &self,
        source: &DNAsequence,
        enzyme: &RestrictionEnzyme,
        request: &SynonymousRestrictionRequest,
        rank: usize,
        candidate: &RestrictionSiteCandidate,
    ) -> Result<DigestVerification, EngineError> {
        if super::sequence_ops::project_sequence_kind(source) != "dna" || !source.overhang().is_blunt() {
            return Err(EngineError::invalid_input(
                "Digest comparison requires DNA without explicit single-stranded overhangs",
            ));
        }
        if source.len() > MAX_DIGEST_TEMPLATE_BP {
            return Err(EngineError::invalid_input(format!(
                "Digest comparison accepts templates up to {MAX_DIGEST_TEMPLATE_BP} bp",
            )));
        }

        // Only the bases and topology affect this simulation. Do not copy features
        // onto the predicted fragments or add either template to project state.
        let mut record = source.clone_seq_record();
        record.features.clear();
        let original = DNAsequence::from_genbank_seq(record.clone());
        record.seq[request.cds.start_0based..request.cds.end_0based_exclusive]
            .copy_from_slice(candidate.modified_cds.as_bytes());
        let modified = DNAsequence::from_genbank_seq(record);
        let before = self.restriction_digest_cut_summary(&original, enzyme, MAX_DIGEST_FRAGMENTS)?;
        let after = self.restriction_digest_cut_summary(&modified, enzyme, MAX_DIGEST_FRAGMENTS)?;

        let motif_start = candidate.site_position_0based.ok_or_else(|| {
            EngineError::internal("Digest candidate is missing its affected motif start")
        })?;
        let site_template = match request.change {
            SiteChange::Create => &modified,
            SiteChange::Destroy => &original,
        };
        let len = site_template.len();
        let circular = site_template.is_circular();
        let expected_cut = enzyme
            .get_sites(site_template, None)
            .into_iter()
            .find(|site| site.forward_strand && site.offset == motif_start as isize)
            .filter(|site| site.can_cleave(len, circular))
            .and_then(|site| site.strand_cut_positions_for_topology(len, circular))
            .map(|(forward, reverse)| {
                if circular {
                    (forward % len, reverse % len)
                } else {
                    (forward, reverse)
                }
            });
        let verified = expected_cut.is_some_and(|cut| match request.change {
            SiteChange::Create => !before.cuts.contains(&cut) && after.cuts.contains(&cut),
            SiteChange::Destroy => before.cuts.contains(&cut) && !after.cuts.contains(&cut),
        });
        let detail = match (verified, request.change) {
            (true, SiteChange::Create) => "a cut appeared at the expected boundaries",
            (true, SiteChange::Destroy) => "the cut at the expected boundaries disappeared",
            (false, _) => "the expected cut change was not confirmed",
        };
        let positions = |cuts: &BTreeSet<(usize, usize)>| {
            cuts.iter().map(|&(forward, _)| forward).collect::<BTreeSet<_>>().into_iter().collect()
        };
        Ok(DigestVerification {
            verified,
            original_site_positions: positions(&before.cuts),
            modified_site_positions: positions(&after.cuts),
            explanation: format!("Virtual digest for motif start {motif_start} (0-based): {detail}"),
            candidate_1based: Some(rank),
            original_fragment_lengths_bp: before.fragment_lengths_bp,
            modified_fragment_lengths_bp: after.fragment_lengths_bp,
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
