//! Whole-plasmid single-nucleotide mutagenesis planning and consequence analysis.

use crate::{
    AMINO_ACIDS,
    amino_acids::AminoAcids,
    digest_utils::sha256_prefixed_str,
    dna_sequence::DNAsequence,
    engine::{
        CandidateListDisclosure, CdsSubstitutionConsequence, DiagnosticRestrictionChange,
        DpniParentTemplateRemovalPlan, GentleEngine, MethylationApplicability, MutagenicPrimerPair,
        RestrictionSiteScanReport, SITE_DIRECTED_MUTAGENESIS_REPORT_SCHEMA,
        SequencingVerificationPlan, SiteDirectedMutagenesisConstraints,
        SiteDirectedMutagenesisReport, SynonymousScreeningMarkerCandidate,
        SynonymousScreeningMarkerPlan, SynonymousScreeningMarkerPolicy,
    },
    feature_location::{exact_feature_location_snapshot, location_overlaps_usize},
    restriction_enzyme::RestrictionEnzyme,
};
use gentle_engine::coding_substitution::CodingSubstitution;
use gentle_protocol::FeatureLocationEditStrand;
use std::collections::{BTreeMap, BTreeSet};

fn complement(base: u8) -> u8 {
    match base.to_ascii_uppercase() {
        b'A' => b'T',
        b'C' => b'G',
        b'G' => b'C',
        b'T' => b'A',
        _ => b'N',
    }
}

pub(crate) fn reverse_complement(sequence: &str) -> String {
    sequence
        .bytes()
        .rev()
        .map(complement)
        .map(char::from)
        .collect()
}

fn circular_window(sequence: &[u8], start: isize, length: usize) -> String {
    let len = sequence.len() as isize;
    (0..length)
        .map(|offset| sequence[(start + offset as isize).rem_euclid(len) as usize] as char)
        .collect()
}

fn feature_label(feature: &gb_io::seq::Feature) -> String {
    for key in ["label", "gene", "locus_tag", "protein_id"] {
        if let Some((_, Some(value))) = feature
            .qualifiers
            .iter()
            .find(|(name, _)| name.eq_ignore_ascii_case(key))
        {
            return value.clone();
        }
    }
    "unnamed CDS".to_string()
}

fn aa_symbol(aa: char) -> char {
    match aa {
        crate::amino_acids::STOP_CODON => '*',
        crate::amino_acids::UNKNOWN_CODON => 'X',
        other => other,
    }
}

fn aa_display(aa: char) -> String {
    aa_symbol(aa).to_string()
}

// This report uses table 1 without translation exceptions. Inspect all
// declarations so their order cannot turn conflicting evidence into a call.
fn cds_report_frame_offset(feature: &gb_io::seq::Feature) -> Option<usize> {
    let mut frame = None;
    for (name, value) in &feature.qualifiers {
        let number = || value.as_deref()?.trim().parse::<usize>().ok();
        if name.eq_ignore_ascii_case("codon_start") {
            let declared = number()?;
            if !(1..=3).contains(&declared) || frame.is_some_and(|prior| prior != declared) {
                return None;
            }
            frame = Some(declared);
        } else if name.eq_ignore_ascii_case("transl_except")
            || (name.eq_ignore_ascii_case("transl_table") && number()? != 1)
        {
            return None;
        }
    }
    Some(frame.unwrap_or(1) - 1)
}

fn cds_consequences(
    dna: &DNAsequence,
    parent: &[u8],
    corrected: &[u8],
    position: usize,
) -> (Vec<CdsSubstitutionConsequence>, Vec<String>) {
    let mut resolved = Vec::new();
    let mut unresolved = Vec::new();
    for feature in dna
        .features()
        .iter()
        .filter(|feature| feature.kind.to_string().eq_ignore_ascii_case("CDS"))
    {
        let label = feature_label(feature);
        let Ok((bound_start, bound_end)) = feature.location.find_bounds() else {
            unresolved.push(label);
            continue;
        };
        let (Ok(bound_start), Ok(bound_end)) =
            (usize::try_from(bound_start), usize::try_from(bound_end))
        else {
            unresolved.push(label);
            continue;
        };
        // A join across the origin has no linear outer interval. Check its
        // segments for relevance, but never infer a codon from the join.
        if bound_start >= bound_end {
            if location_overlaps_usize(&feature.location, position, position + 1) == Some(true) {
                unresolved.push(label);
            }
            continue;
        }
        if position < bound_start || position >= bound_end {
            continue;
        }
        let Ok(location) = exact_feature_location_snapshot(feature) else {
            unresolved.push(label);
            continue;
        };
        let start = location.start_0based;
        let end = location.end_0based_exclusive;
        if end > parent.len() || end <= start {
            unresolved.push(label);
            continue;
        }
        let reverse = location.strand == FeatureLocationEditStrand::Reverse;
        let local = if reverse {
            end - 1 - position
        } else {
            position - start
        };
        let Some(frame_offset) = cds_report_frame_offset(feature) else {
            unresolved.push(label);
            continue;
        };
        if local < frame_offset {
            unresolved.push(label);
            continue;
        }
        let codon_start = frame_offset + ((local - frame_offset) / 3) * 3;
        if codon_start + 3 > end - start {
            unresolved.push(label);
            continue;
        }
        let (reference_cds, alternate_cds) = if reverse {
            (
                reverse_complement(std::str::from_utf8(&parent[start..end]).unwrap_or("")),
                reverse_complement(std::str::from_utf8(&corrected[start..end]).unwrap_or("")),
            )
        } else {
            (
                String::from_utf8_lossy(&parent[start..end]).into_owned(),
                String::from_utf8_lossy(&corrected[start..end]).into_owned(),
            )
        };
        let reference_codon = reference_cds[codon_start..codon_start + 3].to_string();
        let alternate_codon = alternate_cds[codon_start..codon_start + 3].to_string();
        let ref_bytes: [u8; 3] = reference_codon.as_bytes().try_into().unwrap();
        let alt_bytes: [u8; 3] = alternate_codon.as_bytes().try_into().unwrap();
        let reference = aa_symbol(AMINO_ACIDS.codon2aa(ref_bytes, Some(1)));
        let alternate = aa_symbol(AMINO_ACIDS.codon2aa(alt_bytes, Some(1)));
        if reference == 'X' || alternate == 'X' {
            unresolved.push(label);
            continue;
        }
        let codon_number_1based = (codon_start - frame_offset) / 3 + 1;
        // The first complete triplet after a partial codon is not an initiator.
        let at_initiator =
            codon_number_1based == 1 && frame_offset == 0 && AminoAcids::is_start_codon(&ref_bytes);
        let effect = CodingSubstitution::classify(reference, alternate, at_initiator);
        resolved.push(CdsSubstitutionConsequence {
            feature_label: label,
            strand: if reverse { "reverse" } else { "forward" }.into(),
            codon_number_1based,
            reference_codon,
            alternate_codon,
            reference_amino_acid: reference.to_string(),
            alternate_amino_acid: alternate.to_string(),
            consequence: effect.term().into(),
        });
    }
    (resolved, unresolved)
}

fn primer_candidates_for_edits(
    sequence: &[u8],
    edit_positions: &[usize],
    constraints: &SiteDirectedMutagenesisConstraints,
) -> Result<(Vec<MutagenicPrimerPair>, CandidateListDisclosure), String> {
    if edit_positions.is_empty()
        || edit_positions
            .iter()
            .any(|position| *position >= sequence.len())
    {
        return Err("Primer design requires in-range edit positions".into());
    }
    let primary = edit_positions[0];
    let mut candidates = Vec::new();
    let mut seen = BTreeSet::new();
    for length in constraints.min_primer_length_bp..=constraints.max_primer_length_bp {
        let primary_offsets: Vec<usize> = if edit_positions.len() == 1 {
            vec![length / 2]
        } else {
            (0..length).collect()
        };
        for primary_offset in primary_offsets {
            let start =
                (primary + sequence.len() - primary_offset % sequence.len()) % sequence.len();
            let offsets = edit_positions
                .iter()
                .map(|position| (position + sequence.len() - start) % sequence.len())
                .collect::<Vec<_>>();
            if offsets.iter().any(|offset| *offset >= length) {
                continue;
            }
            let forward = circular_window(sequence, start as isize, length);
            if !seen.insert(forward.clone()) {
                continue;
            }
            let reverse = reverse_complement(&forward);
            let gc = forward
                .bytes()
                .filter(|base| matches!(base, b'G' | b'C'))
                .count() as f64
                / length as f64;
            let tm = GentleEngine::estimate_primer_tm_c(forward.as_bytes());
            let mut warnings = Vec::new();
            if gc < constraints.min_gc_fraction || gc > constraints.max_gc_fraction {
                warnings.push(format!(
                    "GC fraction {gc:.3} is outside configured {:.3}..={:.3}",
                    constraints.min_gc_fraction, constraints.max_gc_fraction
                ));
            }
            let first = *offsets.iter().min().unwrap_or(&0);
            let last = *offsets.iter().max().unwrap_or(&0);
            if first < 8 || length - last - 1 < 8 {
                warnings.push("Edited span has fewer than 8 flanking bases on one side".into());
            }
            let span = last.saturating_sub(first);
            let score = 100.0
                - (tm - constraints.target_tm_c).abs()
                - (gc - 0.5).abs() * 20.0
                - warnings.len() as f64 * 8.0
                - span as f64 * 0.1;
            candidates.push(MutagenicPrimerPair {
                rank: 0,
                forward_sequence_5_to_3: forward,
                reverse_sequence_5_to_3: reverse,
                length_bp: length,
                mutation_offset_0based: primary_offset,
                mutation_offsets_0based: offsets,
                tm_c: tm,
                gc_fraction: gc,
                score,
                warnings,
            });
        }
    }
    candidates.sort_by(|a, b| {
        b.score
            .total_cmp(&a.score)
            .then(a.length_bp.cmp(&b.length_bp))
            .then(a.forward_sequence_5_to_3.cmp(&b.forward_sequence_5_to_3))
    });
    let disclosure =
        CandidateListDisclosure::truncate(&mut candidates, constraints.candidate_limit.max(1));
    for (index, candidate) in candidates.iter_mut().enumerate() {
        candidate.rank = index + 1;
    }
    Ok((candidates, disclosure))
}

pub(crate) fn plan(
    template_seq_id: &str,
    dna: &DNAsequence,
    position_0based: usize,
    desired_base: char,
    constraints: &SiteDirectedMutagenesisConstraints,
) -> Result<(SiteDirectedMutagenesisReport, String), String> {
    if !dna.is_circular() {
        return Err("Whole-plasmid site-directed mutagenesis requires a circular plasmid/construct template".into());
    }
    let parent = dna.get_forward_string().to_ascii_uppercase();
    if parent.is_empty() || position_0based >= parent.len() {
        return Err(format!(
            "Substitution position {position_0based} is outside template length {}",
            parent.len()
        ));
    }
    let desired_base = desired_base.to_ascii_uppercase();
    if !matches!(desired_base, 'A' | 'C' | 'G' | 'T') {
        return Err("Desired base must be one of A, C, G or T".into());
    }
    let reference_base = parent.as_bytes()[position_0based] as char;
    if !matches!(reference_base, 'A' | 'C' | 'G' | 'T') {
        return Err(format!(
            "Reference base at position {position_0based} must be an unambiguous A, C, G or T"
        ));
    }
    if reference_base == desired_base {
        return Err(format!(
            "Requested substitution is a no-op: position {position_0based} is already {desired_base}"
        ));
    }
    if constraints.min_primer_length_bp < 3
        || constraints.min_primer_length_bp > constraints.max_primer_length_bp
        || constraints.max_primer_length_bp > parent.len()
    {
        return Err(
            "Primer length constraints must satisfy 3 <= min <= max <= template length".into(),
        );
    }
    if !constraints.target_tm_c.is_finite()
        || !constraints.min_gc_fraction.is_finite()
        || !constraints.max_gc_fraction.is_finite()
        || constraints.min_gc_fraction < 0.0
        || constraints.min_gc_fraction > constraints.max_gc_fraction
        || constraints.max_gc_fraction > 1.0
        || constraints.candidate_limit == 0
    {
        return Err("Primer constraints require finite target Tm, 0 <= min GC <= max GC <= 1, and candidate_limit >= 1".into());
    }

    let mut corrected = parent.clone().into_bytes();
    corrected[position_0based] = desired_base as u8;
    let corrected_string = String::from_utf8(corrected.clone()).unwrap();
    let (candidates, disclosure) =
        primer_candidates_for_edits(&corrected, &[position_0based], constraints)?;
    let mut warnings = Vec::new();
    disclosure.write_to(&mut warnings);
    let (cds_consequences, unresolved_cds_features) =
        cds_consequences(dna, parent.as_bytes(), &corrected, position_0based);

    Ok((SiteDirectedMutagenesisReport {
        schema: SITE_DIRECTED_MUTAGENESIS_REPORT_SCHEMA.into(),
        workflow_style: "QuikChange-style overlapping-primer whole-plasmid mutagenesis".into(),
        template_seq_id: template_seq_id.into(),
        output_seq_id: None,
        position_0based,
        reference_base,
        desired_base,
        topology: "circular".into(),
        predicted_pcr_product_form: "nicked circular double-stranded DNA intermediate".into(),
        expected_sequence_sha256: sha256_prefixed_str(&corrected_string),
        primer_tm_model: GentleEngine::primer_tm_model_description(),
        candidates,
        cds_consequences,
        unresolved_cds_features,
        dpni_parent_template_removal: DpniParentTemplateRemovalPlan {
            explicit_step: true,
            methylation_applicability: MethylationApplicability::Unknown,
            applicability_basis: "Template methylation provenance and host-strain context were not supplied; no DpnI susceptibility is inferred".into(),
            target: "methylated parental plasmid template, if compatible methylation context is established".into(),
            limitation: "DpnI is represented as a protocol step, not simulated as an ordinary restriction digest. Without methylation context GENtle does not predict digestion of parent or mutant product, and treatment does not create the substitution or guarantee complete parent removal".into(),
        },
        diagnostic_restriction_changes: vec![],
        synonymous_screening_marker_plan: None,
        selected_synonymous_screening_marker: None,
        sequencing_verification: SequencingVerificationPlan {
            required: true,
            statement: "Verify the intended substitution and relevant surrounding construct sequence by sequencing; diagnostic digestion alone is not definitive".into(),
        },
        warnings,
        nonclaims: vec![
            "The materialized circular sequence is a sequence-equivalent design representation; it does not assert that the PCR intermediate is fully covalently closed".into(),
            "The predicted PCR product is a nicked circular DNA intermediate, not a verified isolated plasmid clone".into(),
            "DpnI applicability and digestion outcome are unknown without methylation provenance".into(),
            "Diagnostic restriction-site differences support screening only; sequencing remains required".into(),
            "Primer uniqueness on the template and off-target specificity were not assessed".into(),
            "Primer complementarity is part of the model, not evidence of dimer formation or a measure of reaction yield".into(),
            "A primer score is a ranking aid, not a probability of success. No ranking establishes optimal placement. \
             The single-edit search considers only one centered placement per length, not alternative primer geometries. \
             This limit does not describe combined edits.".into(),
            "First place does not imply that the estimated temperature meets the requested target. \
             The temperature estimate assumes an exact match to the predicted sequence. \
             It is not a measurement of binding to the original template and does not predict first-cycle binding or reaction yield.".into(),
        ],
    }, corrected_string))
}

fn qualifier_usize(feature: &gb_io::seq::Feature, name: &str) -> Result<Option<usize>, ()> {
    let Some((_, value)) = feature
        .qualifiers
        .iter()
        .find(|(key, _)| key.eq_ignore_ascii_case(name))
    else {
        return Ok(None);
    };
    value
        .as_deref()
        .ok_or(())?
        .trim()
        .parse()
        .map(Some)
        .map_err(|_| ())
}

fn circular_distance(a: usize, b: usize, len: usize) -> usize {
    let direct = a.abs_diff(b);
    direct.min(len - direct)
}

fn circular_digest_pattern(dna: &DNAsequence, enzyme: &RestrictionEnzyme) -> Vec<usize> {
    let mut cuts = enzyme
        .get_sites(dna, None)
        .into_iter()
        .filter(|site| site.can_cleave(dna.len(), true))
        .filter_map(|site| {
            site.strand_cut_positions_for_topology(dna.len(), true)
                .map(|cuts| cuts.0 % dna.len())
        })
        .collect::<Vec<_>>();
    cuts.sort_unstable();
    cuts.dedup();
    if cuts.len() < 2 {
        return vec![dna.len()];
    }
    let mut fragments = cuts
        .windows(2)
        .map(|pair| pair[1] - pair[0])
        .collect::<Vec<_>>();
    fragments.push(dna.len() - cuts[cuts.len() - 1] + cuts[0]);
    fragments.sort_unstable();
    fragments
}

fn site_count(dna: &DNAsequence, enzyme: &RestrictionEnzyme) -> usize {
    enzyme
        .get_sites(dna, None)
        .into_iter()
        .filter(|site| site.can_cleave(dna.len(), true))
        .count()
}

pub(crate) fn plan_synonymous_screening_markers(
    dna: &DNAsequence,
    position_0based: usize,
    snp_only_sequence: &str,
    constraints: &SiteDirectedMutagenesisConstraints,
    policy: &SynonymousScreeningMarkerPolicy,
    enzymes: &[RestrictionEnzyme],
) -> SynonymousScreeningMarkerPlan {
    let mut plan = SynonymousScreeningMarkerPlan {
        schema: "gentle.quikchange_synonymous_screening_marker_plan.v1".into(),
        status: "no_candidate".into(),
        cds_context: "not_resolved".into(),
        genetic_code: None,
        enzyme_names_scanned: enzymes.iter().map(|enzyme| enzyme.name.clone()).collect(),
        max_distance_from_snp_bp: policy.max_distance_from_snp_bp,
        max_candidates: policy.max_candidates,
        candidates: vec![],
        limitations: vec![
            "Restriction patterns are predictions for screening, not proof of the requested edit; sequencing remains required.".into(),
            "Ranking prefers exact fragment-pattern changes, fewer whole-plasmid cuts, shorter marker distance and feasible combined primers; it does not model vendor buffers, activity, star activity, methylation or gel resolution.".into(),
        ],
    };
    if !policy.enabled {
        plan.status = "not_requested".into();
        return plan;
    }
    if policy.max_candidates == 0 || policy.max_distance_from_snp_bp == 0 {
        plan.status = "unsupported_bounds".into();
        plan.limitations.push(
            "Marker search requires positive max_candidates and max_distance_from_snp_bp.".into(),
        );
        return plan;
    }
    let overlapping = dna
        .features()
        .iter()
        .filter(|feature| {
            feature.kind.to_string().eq_ignore_ascii_case("CDS")
                && feature
                    .location
                    .find_bounds()
                    .ok()
                    .is_some_and(|(start, end)| {
                        usize::try_from(start)
                            .ok()
                            .zip(usize::try_from(end).ok())
                            .is_some_and(|(start, end)| {
                                position_0based >= start && position_0based < end
                            })
                    })
        })
        .collect::<Vec<_>>();
    if overlapping.is_empty() {
        plan.status = "unsupported_no_cds".into();
        plan.cds_context = "no CDS overlaps the requested SNP".into();
        return plan;
    }
    if overlapping.len() != 1 {
        plan.status = "unsupported_multiple_cds".into();
        plan.cds_context = format!(
            "{} CDS features overlap the requested SNP; no feature was guessed",
            overlapping.len()
        );
        return plan;
    }
    let feature = overlapping[0];
    let label = feature_label(feature);
    let Ok(location) = exact_feature_location_snapshot(feature) else {
        plan.status = "unsupported_complex_cds".into();
        plan.cds_context = format!("CDS '{label}' is not one interpretable single span");
        return plan;
    };
    let start = location.start_0based;
    let end = location.end_0based_exclusive;
    if end > dna.len() || end <= start {
        plan.status = "unsupported_complex_cds".into();
        plan.cds_context = format!("CDS '{label}' has invalid bounds");
        return plan;
    }
    let genetic_code = match qualifier_usize(feature, "transl_table") {
        Ok(value) => value.unwrap_or(1),
        Err(()) => {
            plan.status = "unsupported_genetic_code".into();
            plan.cds_context = format!("CDS '{label}' has a malformed transl_table qualifier");
            return plan;
        }
    };
    if !AMINO_ACIDS.codon_tables.contains_key(&genetic_code) {
        plan.status = "unsupported_genetic_code".into();
        plan.cds_context =
            format!("CDS '{label}' requests unavailable translation table {genetic_code}");
        return plan;
    }
    let frame_offset = match qualifier_usize(feature, "codon_start") {
        Ok(value) => value.unwrap_or(1),
        Err(()) => {
            plan.status = "unsupported_complex_cds".into();
            plan.cds_context = format!("CDS '{label}' has a malformed codon_start qualifier");
            return plan;
        }
    }
    .checked_sub(1)
    .filter(|offset| *offset <= 2)
    .unwrap_or(usize::MAX);
    if frame_offset == usize::MAX {
        plan.status = "unsupported_complex_cds".into();
        plan.cds_context = format!("CDS '{label}' has an invalid codon_start");
        return plan;
    }
    let reverse = location.strand == FeatureLocationEditStrand::Reverse;
    let coding = if reverse {
        reverse_complement(&snp_only_sequence[start..end])
    } else {
        snp_only_sequence[start..end].to_string()
    };
    if frame_offset >= coding.len() || (coding.len() - frame_offset) < 3 {
        plan.status = "unsupported_complex_cds".into();
        plan.cds_context = format!("CDS '{label}' has no complete codon after codon_start");
        return plan;
    }
    plan.genetic_code = Some(genetic_code);
    plan.cds_context = format!(
        "single-span CDS '{label}' on {} strand",
        if reverse { "reverse" } else { "forward" }
    );

    let mut parent_dna = dna.clone();
    let mut snp_dna = dna.clone_with_replaced_sequence(snp_only_sequence);
    parent_dna.set_circular(true);
    snp_dna.set_circular(true);
    let parent_patterns = enzymes
        .iter()
        .map(|enzyme| {
            (
                enzyme.name.clone(),
                circular_digest_pattern(&parent_dna, enzyme),
            )
        })
        .collect::<BTreeMap<_, _>>();
    let snp_patterns = enzymes
        .iter()
        .map(|enzyme| {
            (
                enzyme.name.clone(),
                circular_digest_pattern(&snp_dna, enzyme),
            )
        })
        .collect::<BTreeMap<_, _>>();
    let parent_counts = enzymes
        .iter()
        .map(|enzyme| (enzyme.name.clone(), site_count(&parent_dna, enzyme)))
        .collect::<BTreeMap<_, _>>();
    let snp_counts = enzymes
        .iter()
        .map(|enzyme| (enzyme.name.clone(), site_count(&snp_dna, enzyme)))
        .collect::<BTreeMap<_, _>>();

    for codon_start in (frame_offset..coding.len().saturating_sub(2)).step_by(3) {
        let original_codon = coding[codon_start..codon_start + 3].to_string();
        let codon_bytes: [u8; 3] = original_codon.as_bytes().try_into().unwrap();
        let amino_acid = AMINO_ACIDS.codon2aa(codon_bytes, Some(genetic_code));
        if matches!(amino_acid, crate::amino_acids::UNKNOWN_CODON) {
            continue;
        }
        for within in 0..3 {
            let local = codon_start + within;
            let genomic = if reverse {
                end - 1 - local
            } else {
                start + local
            };
            if genomic == position_0based
                || circular_distance(genomic, position_0based, dna.len())
                    > policy.max_distance_from_snp_bp
            {
                continue;
            }
            let overlapping_marker_cds = dna
                .features()
                .iter()
                .filter(|candidate_feature| {
                    candidate_feature
                        .kind
                        .to_string()
                        .eq_ignore_ascii_case("CDS")
                        && candidate_feature.location.find_bounds().ok().is_some_and(
                            |(candidate_start, candidate_end)| {
                                usize::try_from(candidate_start)
                                    .ok()
                                    .zip(usize::try_from(candidate_end).ok())
                                    .is_some_and(|(candidate_start, candidate_end)| {
                                        genomic >= candidate_start && genomic < candidate_end
                                    })
                            },
                        )
                })
                .count();
            if overlapping_marker_cds != 1 {
                continue;
            }
            let reference_coding_base = coding.as_bytes()[local];
            for coding_base in b"ACGT" {
                if *coding_base == reference_coding_base {
                    continue;
                }
                let mut changed_codon = original_codon.clone().into_bytes();
                changed_codon[within] = *coding_base;
                if AMINO_ACIDS.codon2aa(
                    changed_codon.as_slice().try_into().unwrap(),
                    Some(genetic_code),
                ) != amino_acid
                {
                    continue;
                }
                let desired_genomic = if reverse {
                    complement(*coding_base)
                } else {
                    *coding_base
                };
                let mut combined = snp_only_sequence.as_bytes().to_vec();
                if combined[genomic] == desired_genomic {
                    continue;
                }
                combined[genomic] = desired_genomic;
                let combined_string = String::from_utf8(combined.clone()).unwrap();
                let Ok((combined_primers, disclosure)) = primer_candidates_for_edits(
                    &combined,
                    &[position_0based, genomic],
                    constraints,
                ) else {
                    continue;
                };
                if combined_primers.is_empty() {
                    continue;
                }
                let mut combined_dna = dna.clone_with_replaced_sequence(&combined_string);
                combined_dna.set_circular(true);
                for enzyme in enzymes {
                    let before_count = snp_counts[&enzyme.name];
                    let after_count = site_count(&combined_dna, enzyme);
                    let combined_pattern = circular_digest_pattern(&combined_dna, enzyme);
                    let practical = combined_pattern != snp_patterns[&enzyme.name];
                    let ambiguity = enzyme
                        .sequence
                        .bytes()
                        .any(|base| !matches!(base, b'A' | b'C' | b'G' | b'T'));
                    let mut warnings = vec![];
                    disclosure.write_to(&mut warnings);
                    if !practical {
                        warnings.push("Whole-plasmid predicted fragment lengths are unchanged; this motif change is not ranked as a useful gel pattern.".into());
                    }
                    if before_count > 1 || after_count > 1 {
                        warnings.push("The enzyme cuts multiple times in the SNP-only or combined plasmid; interpret the complete digest pattern rather than a single-site shortcut.".into());
                    }
                    if ambiguity {
                        warnings.push("The recognition motif contains IUPAC ambiguity; matching uses GENtle's shared definite-match scanner.".into());
                    }
                    let distance = circular_distance(genomic, position_0based, dna.len());
                    let score = (if practical { 10_000 } else { 0 })
                        - (after_count as i64 * 100)
                        - distance as i64;
                    let changed_codon_string = String::from_utf8(changed_codon.clone()).unwrap();
                    plan.candidates.push(SynonymousScreeningMarkerCandidate {
                        rank: 0,
                        position_0based: genomic,
                        reference_base: snp_only_sequence.as_bytes()[genomic] as char,
                        desired_base: desired_genomic as char,
                        distance_from_snp_bp: distance,
                        feature_label: label.clone(),
                        strand: if reverse { "reverse" } else { "forward" }.into(),
                        codon_number_1based: (codon_start - frame_offset) / 3 + 1,
                        snp_only_codon: original_codon.clone(),
                        snp_plus_marker_codon: changed_codon_string,
                        amino_acid: aa_display(amino_acid),
                        synonymous_proof: format!("Both codons translate to {} with NCBI translation table {genetic_code}", aa_display(amino_acid)),
                        enzyme: enzyme.name.clone(),
                        recognition_sequence: enzyme.sequence.clone(),
                        change: if after_count > before_count {
                            "creates_site"
                        } else if after_count < before_count {
                            "removes_site"
                        } else {
                            "relocates_site"
                        }
                        .into(),
                        parent_site_count: parent_counts[&enzyme.name],
                        snp_only_site_count: before_count,
                        combined_site_count: after_count,
                        parent_fragment_lengths_bp: parent_patterns[&enzyme.name].clone(),
                        snp_only_fragment_lengths_bp: snp_patterns[&enzyme.name].clone(),
                        combined_fragment_lengths_bp: combined_pattern,
                        practically_distinguishable: practical,
                        motif_contains_ambiguity: ambiguity,
                        score,
                        ranking_basis: vec![
                            format!("practical fragment-pattern difference: {practical}"),
                            format!("combined whole-plasmid cut count: {after_count}"),
                            format!("distance from requested SNP: {distance} bp"),
                            "combined-primer feasibility is required before ranking".into(),
                        ],
                        warnings,
                        combined_primer_candidates: combined_primers.clone(),
                        expected_sequence_sha256: sha256_prefixed_str(&combined_string),
                    });
                }
            }
        }
    }
    plan.candidates.sort_by(|a, b| {
        b.score
            .cmp(&a.score)
            .then(a.position_0based.cmp(&b.position_0based))
            .then(a.desired_base.cmp(&b.desired_base))
            .then(a.enzyme.cmp(&b.enzyme))
    });
    plan.candidates.dedup_by(|a, b| {
        a.position_0based == b.position_0based
            && a.desired_base == b.desired_base
            && a.enzyme.eq_ignore_ascii_case(&b.enzyme)
    });
    CandidateListDisclosure::truncate(&mut plan.candidates, policy.max_candidates)
        .write_to(&mut plan.limitations);
    for (index, candidate) in plan.candidates.iter_mut().enumerate() {
        candidate.rank = index + 1;
    }
    plan.status = if plan.candidates.is_empty() {
        "no_candidate"
    } else {
        "candidates_available"
    }
    .into();
    plan
}

pub(crate) fn diagnostic_restriction_changes(
    parent: &RestrictionSiteScanReport,
    corrected: &RestrictionSiteScanReport,
) -> Vec<DiagnosticRestrictionChange> {
    let mut enzymes = BTreeSet::new();
    enzymes.extend(parent.enzymes_scanned.iter().cloned());
    enzymes.extend(corrected.enzymes_scanned.iter().cloned());
    let mut changes = Vec::new();
    for enzyme in enzymes {
        let parent_rows = parent
            .rows
            .iter()
            .filter(|row| row.enzyme_name.eq_ignore_ascii_case(&enzyme))
            .collect::<Vec<_>>();
        let corrected_rows = corrected
            .rows
            .iter()
            .filter(|row| row.enzyme_name.eq_ignore_ascii_case(&enzyme))
            .collect::<Vec<_>>();
        if parent_rows.len() == corrected_rows.len() {
            continue;
        }
        let recognition_sequence = corrected_rows
            .first()
            .or_else(|| parent_rows.first())
            .map(|row| row.recognition_sequence.clone())
            .unwrap_or_default();
        changes.push(DiagnosticRestrictionChange {
            enzyme,
            recognition_sequence,
            parent_site_count: parent_rows.len(),
            corrected_site_count: corrected_rows.len(),
            interpretation: "The circular IUPAC sequence scan counts motif matches, not cuts. \
                Sample methylation is unknown; these counts do not predict cleavage. \
                Screening does not perform or prove the correction.".into(),
        });
    }
    changes
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn circular_origin_and_reverse_complement_are_correct() {
        let mut dna = DNAsequence::from_sequence("AACCGGTTAACCGGTT").unwrap();
        dna.set_circular(true);
        let constraints = SiteDirectedMutagenesisConstraints {
            min_primer_length_bp: 9,
            max_primer_length_bp: 9,
            ..Default::default()
        };
        let (report, corrected) = plan("p", &dna, 0, 'T', &constraints).unwrap();
        assert_eq!(corrected, "TACCGGTTAACCGGTT");
        let pair = &report.candidates[0];
        assert_eq!(
            pair.forward_sequence_5_to_3.as_bytes()[pair.mutation_offset_0based],
            b'T'
        );
        assert_eq!(
            pair.reverse_sequence_5_to_3,
            reverse_complement(&pair.forward_sequence_5_to_3)
        );
        assert!(
            pair.warnings
                .iter()
                .any(|warning| warning.contains("fewer than 8 flanking bases"))
        );
    }

    fn cds(label: &str, start: i64, end: i64, reverse: bool) -> gb_io::seq::Feature {
        let location = gb_io::seq::Location::simple_range(start, end);
        gb_io::seq::Feature {
            kind: "CDS".into(),
            location: if reverse {
                gb_io::seq::Location::Complement(Box::new(location))
            } else {
                location
            },
            qualifiers: vec![("label".into(), Some(label.into()))],
        }
    }

    #[test]
    fn cds_consequences_use_shared_terms_in_translation_order_on_both_strands() {
        // Synthetic CDS fragments, independent of the planner and primer search.
        for (prefix, from, to, old, new, number, term) in [
            ("", "ATG", "CTG", "M", "L", 1, "start_lost"),
            ("ATG", "ATG", "CTG", "M", "L", 2, "missense_variant"),
            ("", "AAA", "ACA", "K", "T", 1, "missense_variant"),
            ("ATG", "AAA", "AAG", "K", "K", 2, "synonymous_variant"),
            ("ATG", "CAA", "TAA", "Q", "*", 2, "stop_gained"),
            ("ATG", "TAA", "CAA", "*", "Q", 2, "stop_lost"),
            ("ATG", "TAA", "TAG", "*", "*", 2, "stop_retained_variant"),
        ] {
            for reverse in [false, true] {
                let oriented = |codon: &str| {
                    let sequence = format!("{prefix}{codon}");
                    if reverse {
                        reverse_complement(&sequence)
                    } else {
                        sequence
                    }
                };
                let parent = oriented(from);
                let alternate = oriented(to);
                let position = parent
                    .bytes()
                    .zip(alternate.bytes())
                    .position(|(a, b)| a != b)
                    .unwrap();
                let mut dna = DNAsequence::from_sequence(&parent).unwrap();
                dna.features_mut()
                    .push(cds("synthetic", 0, parent.len() as i64, reverse));
                let (calls, unresolved) =
                    cds_consequences(&dna, parent.as_bytes(), alternate.as_bytes(), position);
                assert!(unresolved.is_empty());
                assert_eq!(calls.len(), 1);
                let row = &calls[0];
                assert_eq!(row.strand, if reverse { "reverse" } else { "forward" });
                assert_eq!(row.codon_number_1based, number);
                assert_eq!(row.reference_codon, from);
                assert_eq!(row.alternate_codon, to);
                assert_eq!(row.reference_amino_acid, old);
                assert_eq!(row.alternate_amino_acid, new);
                assert_eq!(row.consequence, term, "{prefix}{from} -> {to}, {reverse}");
            }
        }
    }

    #[test]
    fn cds_consequences_do_not_guess_initiation_frame_or_unresolved_residues() {
        let mut dna = DNAsequence::from_sequence("CATG").unwrap();
        let mut feature = cds("partial", 0, 4, false);
        feature
            .qualifiers
            .push(("codon_start".into(), Some("2".into())));
        dna.features_mut().push(feature);
        let (calls, unresolved) = cds_consequences(&dna, b"CATG", b"CCTG", 1);
        assert!(unresolved.is_empty());
        assert_eq!(calls.len(), 1);
        assert_eq!(calls[0].codon_number_1based, 1);
        assert_eq!(calls[0].consequence, "missense_variant");

        for (parent, alternate, frame) in [
            ("ATG", "CTG", "bad"),
            ("ATG", "CTG", "0"),
            ("ATG", "CTG", "4"),
            ("ANN", "CNN", "1"),
        ] {
            let mut dna = DNAsequence::from_sequence(parent).unwrap();
            let mut feature = cds("unresolved", 0, 3, false);
            feature
                .qualifiers
                .push(("codon_start".into(), Some(frame.into())));
            dna.features_mut().push(feature);
            let (calls, unresolved) =
                cds_consequences(&dna, parent.as_bytes(), alternate.as_bytes(), 0);
            assert!(calls.is_empty());
            assert_eq!(unresolved, ["unresolved"]);
        }
    }

    #[test]
    fn cds_consequences_withhold_only_rows_with_unsupported_or_conflicting_declarations() {
        // Synthetic overlapping annotations on the same short test fragment.
        let mut dna = DNAsequence::from_sequence("AAA").unwrap();
        let mut add = |label: &str, fields: &[(&'static str, &str)]| {
            let mut feature = cds(label, 0, 3, false);
            for &(key, value) in fields {
                feature.qualifiers.push((key.into(), Some(value.into())));
            }
            dna.features_mut().push(feature);
        };
        add("conflict", &[("codon_start", "1"), ("CODON_START", "2")]);
        add("reversed", &[("codon_start", "2"), ("codon_start", "1")]);
        add("valid", &[("transl_table", "1"), ("codon_start", "1")]);
        add("other", &[("transl_table", "2")]);
        add("mixed", &[("transl_table", "1"), ("TRANSL_TABLE", "2")]);
        add("invalid", &[("transl_table", "unknown")]);
        add("exception", &[("transl_except", "unsupported")]);

        let (calls, unresolved) = cds_consequences(&dna, b"AAA", b"AAG", 2);
        assert_eq!(calls.len(), 1);
        assert_eq!(calls[0].feature_label, "valid");
        assert_eq!(
            unresolved,
            [
                "conflict",
                "reversed",
                "other",
                "mixed",
                "invalid",
                "exception"
            ]
        );
    }

    #[test]
    fn reports_forward_and_reverse_cds_consequences_without_mutating_preview_input() {
        let constraints = SiteDirectedMutagenesisConstraints {
            min_primer_length_bp: 9,
            max_primer_length_bp: 9,
            ..Default::default()
        };

        let mut forward = DNAsequence::from_sequence("ATGAAACCCCCCCCCCCCCC").unwrap();
        forward.set_circular(true);
        forward.features_mut().push(cds("forward_cds", 0, 6, false));
        forward.features_mut().push(gb_io::seq::Feature {
            kind: "CDS".into(),
            location: gb_io::seq::Location::Join(vec![
                gb_io::seq::Location::simple_range(0, 3),
                gb_io::seq::Location::simple_range(3, 6),
            ]),
            qualifiers: vec![("label".into(), Some("joined_cds".into()))],
        });
        let original_forward = forward.get_forward_string();
        let original_feature_count = forward.features().len();
        let (forward_report, _) = plan("forward", &forward, 4, 'C', &constraints).unwrap();
        assert_eq!(forward.get_forward_string(), original_forward);
        assert_eq!(forward.features().len(), original_feature_count);
        assert_eq!(forward_report.cds_consequences.len(), 1);
        assert_eq!(forward_report.unresolved_cds_features, ["joined_cds"]);
        let consequence = &forward_report.cds_consequences[0];
        assert_eq!(consequence.strand, "forward");
        assert_eq!(consequence.reference_codon, "AAA");
        assert_eq!(consequence.alternate_codon, "ACA");
        assert_eq!(consequence.reference_amino_acid, "K");
        assert_eq!(consequence.alternate_amino_acid, "T");
        assert_eq!(consequence.consequence, "missense_variant");

        let mut reverse = DNAsequence::from_sequence("CCCCCCCCCCTTTCATCCCC").unwrap();
        reverse.set_circular(true);
        reverse
            .features_mut()
            .push(cds("reverse_cds", 10, 16, true));
        let (reverse_report, _) = plan("reverse", &reverse, 11, 'G', &constraints).unwrap();
        assert_eq!(reverse_report.cds_consequences.len(), 1);
        let consequence = &reverse_report.cds_consequences[0];
        assert_eq!(consequence.strand, "reverse");
        assert_eq!(consequence.reference_codon, "AAA");
        assert_eq!(consequence.alternate_codon, "ACA");
        assert_eq!(consequence.reference_amino_acid, "K");
        assert_eq!(consequence.alternate_amino_acid, "T");
        assert_eq!(consequence.consequence, "missense_variant");
    }

    #[test]
    fn origin_crossing_and_fuzzy_cds_are_unresolved_only_at_overlapping_positions() {
        use gb_io::seq::{After, Before, Location};

        let sequence = "NNNNNNNNNNNN";
        let mut dna = DNAsequence::from_sequence(sequence).unwrap();
        dna.set_circular(true);
        let wrapped = Location::Join(vec![
            Location::simple_range(9, 12),
            Location::simple_range(0, 3),
        ]);
        for (label, location) in [
            ("wrapped", wrapped.clone()),
            ("reverse", Location::Complement(Box::new(wrapped))),
            ("fuzzy", Location::Range((3, Before(true)), (9, After(true)))),
        ] {
            dna.features_mut().push(gb_io::seq::Feature {
                kind: "CDS".into(),
                location,
                qualifiers: vec![("label".into(), Some(label.into()))],
            });
        }
        let bytes = sequence.as_bytes();
        for position in [0, 2, 3, 8, 9, 11] {
            let (calls, unresolved) = cds_consequences(&dna, bytes, bytes, position);
            assert!(calls.is_empty(), "unexpected call at {position}");
            if (3..9).contains(&position) {
                assert_eq!(unresolved, ["fuzzy"], "position {position}");
            } else {
                assert_eq!(unresolved, ["wrapped", "reverse"], "position {position}");
            }
        }
    }

    fn circular_scan(
        engine: &GentleEngine,
        label: &str,
        sequence: &str,
        enzymes: &[String],
    ) -> RestrictionSiteScanReport {
        engine
            .find_restriction_sites(
                crate::engine::SequenceScanTarget::InlineSequence {
                    sequence_text: sequence.into(),
                    topology: crate::engine::InlineSequenceTopology::Circular,
                    id_hint: Some(label.into()),
                    span_start_0based: None,
                    span_end_0based_exclusive: None,
                },
                enzymes,
                None,
                false,
                None,
                None,
            )
            .unwrap()
    }

    #[test]
    fn diagnostic_restriction_change_is_optional_and_screening_is_not_verification() {
        let mut dna = DNAsequence::from_sequence("AAAAGAATTTAAAACCCCGGGG").unwrap();
        dna.set_circular(true);
        let constraints = SiteDirectedMutagenesisConstraints {
            min_primer_length_bp: 9,
            max_primer_length_bp: 9,
            ..Default::default()
        };
        let (report, corrected) = plan("diagnostic", &dna, 9, 'C', &constraints).unwrap();
        assert_eq!(corrected, "AAAAGAATTCAAAACCCCGGGG");
        assert_eq!(
            report
                .dpni_parent_template_removal
                .methylation_applicability,
            MethylationApplicability::Unknown
        );
        assert!(
            report
                .predicted_pcr_product_form
                .contains("nicked circular")
        );
        assert!(report.primer_tm_model.contains("nearest-neighbor"));
        for limitation in [
            "uniqueness",
            "Primer complementarity is part of the model, not evidence of dimer formation",
            "A primer score is a ranking aid, not a probability of success",
            "single-edit search considers only one centered placement per length",
            "not alternative primer geometries",
            "This limit does not describe combined edits",
            "No ranking establishes optimal placement",
            "First place does not imply that the estimated temperature meets the requested target",
            "exact match to the predicted sequence",
            "not a measurement of binding to the original template",
            "does not predict first-cycle binding or reaction yield",
        ] {
            assert!(
                report.nonclaims.iter().any(|text| text.contains(limitation)),
                "missing report limitation: {limitation}"
            );
        }
        assert!(
            report
                .dpni_parent_template_removal
                .limitation
                .contains("not simulated as an ordinary restriction digest")
        );
        assert!(report.sequencing_verification.required);

        let engine = GentleEngine::new();
        let enzymes = vec!["EcoRI".to_string(), "BamHI".to_string()];
        let parent_scan = circular_scan(&engine, "parent", &dna.get_forward_string(), &enzymes);
        let corrected_scan = circular_scan(&engine, "corrected", &corrected, &enzymes);
        let changes = diagnostic_restriction_changes(&parent_scan, &corrected_scan);
        assert_eq!(changes.len(), 1);
        let change = &changes[0];
        assert_eq!(change.enzyme, "EcoRI");
        assert_eq!(
            (change.parent_site_count, change.corrected_site_count),
            (0, 1)
        );
        for limitation in [
            "motif matches, not cuts",
            "Sample methylation is unknown",
            "do not predict cleavage",
            "does not perform or prove",
        ] {
            assert!(
                change.interpretation.contains(limitation),
                "missing diagnostic row limitation: {limitation}"
            );
        }

        let bam_hi = vec!["BamHI".to_string()];
        let parent_scan = circular_scan(&engine, "parent", &dna.get_forward_string(), &bam_hi);
        let corrected_scan = circular_scan(&engine, "corrected", &corrected, &bam_hi);
        assert!(diagnostic_restriction_changes(&parent_scan, &corrected_scan).is_empty());
    }

    fn eco_ri() -> RestrictionEnzyme {
        crate::enzymes::active_restriction_enzymes()
            .into_iter()
            .find(|enzyme| enzyme.name == "EcoRI")
            .expect("built-in EcoRI")
    }

    fn marker_constraints(length: usize) -> SiteDirectedMutagenesisConstraints {
        SiteDirectedMutagenesisConstraints {
            min_primer_length_bp: 9,
            max_primer_length_bp: length,
            candidate_limit: 5,
            ..Default::default()
        }
    }

    fn marker_policy() -> SynonymousScreeningMarkerPolicy {
        SynonymousScreeningMarkerPolicy {
            enabled: true,
            enzyme_names: vec!["EcoRI".into()],
            max_distance_from_snp_bp: 8,
            max_candidates: 20,
        }
    }

    #[test]
    fn missense_primary_can_gain_an_additional_synonymous_marker_with_combined_primers() {
        let sequence = "GAGTTCAAACCCGAATTC";
        let mut dna = DNAsequence::from_sequence(sequence).unwrap();
        dna.set_circular(true);
        dna.features_mut()
            .push(cds("marker_cds", 0, sequence.len() as i64, false));
        let constraints = marker_constraints(sequence.len());
        let (snp_report, snp_only) = plan("p", &dna, 6, 'G', &constraints).unwrap();
        assert_eq!(
            snp_report.cds_consequences[0].consequence,
            "missense_variant"
        );
        let marker = plan_synonymous_screening_markers(
            &dna,
            6,
            &snp_only,
            &constraints,
            &marker_policy(),
            &[eco_ri()],
        );
        assert_eq!(marker.status, "candidates_available");
        let candidate = marker
            .candidates
            .iter()
            .find(|candidate| candidate.position_0based == 2 && candidate.desired_base == 'A')
            .expect("GAG to GAA EcoRI marker");
        assert_eq!(
            (
                candidate.snp_only_codon.as_str(),
                candidate.snp_plus_marker_codon.as_str()
            ),
            ("GAG", "GAA")
        );
        assert_eq!(candidate.amino_acid, "E");
        assert_eq!(
            (
                candidate.parent_site_count,
                candidate.snp_only_site_count,
                candidate.combined_site_count
            ),
            (1, 1, 2)
        );
        assert!(candidate.practically_distinguishable);
        assert!(
            candidate
                .warnings
                .iter()
                .any(|warning| warning.contains("multiple times"))
        );
        assert!(
            candidate
                .combined_primer_candidates
                .iter()
                .any(|primer| !primer.warnings.is_empty())
        );
        assert!(
            candidate
                .combined_primer_candidates
                .iter()
                .all(|primer| primer.mutation_offsets_0based.len() == 2)
        );
        let mut expected = snp_only.into_bytes();
        expected[2] = b'A';
        assert_eq!(
            candidate.expected_sequence_sha256,
            sha256_prefixed_str(&String::from_utf8(expected).unwrap())
        );
    }

    #[test]
    fn synonymous_primary_and_reverse_strand_marker_are_supported() {
        let sequence = "GAGTTCAAACCCGAATTC";
        let mut forward = DNAsequence::from_sequence(sequence).unwrap();
        forward.set_circular(true);
        forward
            .features_mut()
            .push(cds("forward", 0, sequence.len() as i64, false));
        let constraints = marker_constraints(sequence.len());
        let (report, snp_only) = plan("p", &forward, 8, 'G', &constraints).unwrap();
        assert_eq!(report.cds_consequences[0].consequence, "synonymous_variant");
        assert!(
            !plan_synonymous_screening_markers(
                &forward,
                8,
                &snp_only,
                &constraints,
                &marker_policy(),
                &[eco_ri()],
            )
            .candidates
            .is_empty()
        );

        let genomic = reverse_complement(sequence);
        let mut reverse = DNAsequence::from_sequence(&genomic).unwrap();
        reverse.set_circular(true);
        reverse
            .features_mut()
            .push(cds("reverse", 0, genomic.len() as i64, true));
        let primary_position = genomic.len() - 1 - 6;
        let (report, snp_only) = plan("r", &reverse, primary_position, 'C', &constraints).unwrap();
        assert_eq!(report.cds_consequences[0].strand, "reverse");
        assert_eq!(report.cds_consequences[0].consequence, "missense_variant");
        let marker = plan_synonymous_screening_markers(
            &reverse,
            primary_position,
            &snp_only,
            &constraints,
            &marker_policy(),
            &[eco_ri()],
        );
        assert!(
            marker
                .candidates
                .iter()
                .any(|candidate| candidate.strand == "reverse"
                    && candidate.snp_only_codon == "GAG"
                    && candidate.snp_plus_marker_codon == "GAA")
        );
    }

    #[test]
    fn origin_spanning_combined_primer_and_unsupported_cds_states_are_explicit() {
        let sequence = "AAAGAGTTCCCCGAATTC";
        let mut dna = DNAsequence::from_sequence(sequence).unwrap();
        dna.set_circular(true);
        dna.features_mut()
            .push(cds("origin_cds", 0, sequence.len() as i64, false));
        let constraints = marker_constraints(sequence.len());
        let (_, snp_only) = plan("origin", &dna, 0, 'G', &constraints).unwrap();
        let marker = plan_synonymous_screening_markers(
            &dna,
            0,
            &snp_only,
            &constraints,
            &marker_policy(),
            &[eco_ri()],
        );
        let candidate = marker
            .candidates
            .iter()
            .find(|candidate| candidate.position_0based == 5)
            .expect("origin marker");
        assert!(candidate.combined_primer_candidates.iter().any(|primer| {
            primer.mutation_offsets_0based.contains(&0)
                || primer
                    .mutation_offsets_0based
                    .iter()
                    .max()
                    .is_some_and(|offset| *offset > 10)
        }));

        let mut no_cds = DNAsequence::from_sequence(sequence).unwrap();
        no_cds.set_circular(true);
        let no_cds_plan = plan_synonymous_screening_markers(
            &no_cds,
            0,
            &snp_only,
            &constraints,
            &marker_policy(),
            &[eco_ri()],
        );
        assert_eq!(no_cds_plan.status, "unsupported_no_cds");
        dna.features_mut()
            .push(cds("overlap", 0, sequence.len() as i64, false));
        let multiple = plan_synonymous_screening_markers(
            &dna,
            0,
            &snp_only,
            &constraints,
            &marker_policy(),
            &[eco_ri()],
        );
        assert_eq!(multiple.status, "unsupported_multiple_cds");

        let mut complex = DNAsequence::from_sequence(sequence).unwrap();
        complex.set_circular(true);
        complex.features_mut().push(gb_io::seq::Feature {
            kind: "CDS".into(),
            location: gb_io::seq::Location::Join(vec![
                gb_io::seq::Location::simple_range(0, 9),
                gb_io::seq::Location::simple_range(9, sequence.len() as i64),
            ]),
            qualifiers: vec![("label".into(), Some("joined".into()))],
        });
        let complex_plan = plan_synonymous_screening_markers(
            &complex,
            0,
            &snp_only,
            &constraints,
            &marker_policy(),
            &[eco_ri()],
        );
        assert_eq!(complex_plan.status, "unsupported_complex_cds");

        let mut one_cds = DNAsequence::from_sequence(sequence).unwrap();
        one_cds.set_circular(true);
        one_cds
            .features_mut()
            .push(cds("one", 0, sequence.len() as i64, false));
        let no_useful_enzyme = plan_synonymous_screening_markers(
            &one_cds,
            0,
            &snp_only,
            &constraints,
            &marker_policy(),
            &[],
        );
        assert_eq!(no_useful_enzyme.status, "no_candidate");
    }

    #[test]
    fn marker_coordinate_overlap_malformed_qualifiers_and_relocated_sites_are_safe() {
        let sequence = "GAGTTCAAACCCGAATTC";
        let constraints = marker_constraints(sequence.len());
        let mut overlap = DNAsequence::from_sequence(sequence).unwrap();
        overlap.set_circular(true);
        overlap
            .features_mut()
            .push(cds("primary", 0, sequence.len() as i64, false));
        overlap
            .features_mut()
            .push(cds("marker_overlap", 0, 4, false));
        let (_, snp_only) = plan("overlap", &overlap, 6, 'G', &constraints).unwrap();
        let overlap_plan = plan_synonymous_screening_markers(
            &overlap,
            6,
            &snp_only,
            &constraints,
            &marker_policy(),
            &[eco_ri()],
        );
        assert!(
            overlap_plan
                .candidates
                .iter()
                .all(|candidate| candidate.position_0based != 2)
        );

        for (qualifier, value, status) in [
            ("transl_table", "not-a-table", "unsupported_genetic_code"),
            ("codon_start", "not-a-frame", "unsupported_complex_cds"),
        ] {
            let mut malformed = DNAsequence::from_sequence(sequence).unwrap();
            malformed.set_circular(true);
            let mut feature = cds("malformed", 0, sequence.len() as i64, false);
            feature
                .qualifiers
                .push((qualifier.into(), Some(value.into())));
            malformed.features_mut().push(feature);
            let malformed_plan = plan_synonymous_screening_markers(
                &malformed,
                6,
                &snp_only,
                &constraints,
                &marker_policy(),
                &[eco_ri()],
            );
            assert_eq!(malformed_plan.status, status);
        }

        let relocated_sequence = "AAAGTTAAACCCAAGTTC";
        let mut relocated = DNAsequence::from_sequence(relocated_sequence).unwrap();
        relocated.set_circular(true);
        relocated
            .features_mut()
            .push(cds("relocated", 0, relocated_sequence.len() as i64, false));
        let relocated_constraints = marker_constraints(relocated_sequence.len());
        let (_, relocated_snp_only) =
            plan("relocated", &relocated, 6, 'G', &relocated_constraints).unwrap();
        let mut enzyme: RestrictionEnzyme = serde_json::from_value(serde_json::json!({
            "name": "RelocI",
            "sequence": "AAG",
            "note": null,
            "cut": 1,
            "overlap": 0
        }))
        .unwrap();
        enzyme.check_palimdromic();
        let relocated_plan = plan_synonymous_screening_markers(
            &relocated,
            6,
            &relocated_snp_only,
            &relocated_constraints,
            &SynonymousScreeningMarkerPolicy {
                enzyme_names: vec!["RelocI".into()],
                ..marker_policy()
            },
            &[enzyme],
        );
        let candidate = relocated_plan
            .candidates
            .iter()
            .find(|candidate| candidate.position_0based == 2 && candidate.desired_base == 'G')
            .expect("same-count relocated site");
        assert_eq!(
            (candidate.snp_only_site_count, candidate.combined_site_count),
            (2, 2)
        );
        assert_eq!(candidate.change, "relocates_site");
        assert!(candidate.practically_distinguishable);
        assert_ne!(
            candidate.snp_only_fragment_lengths_bp,
            candidate.combined_fragment_lengths_bp
        );
    }

    #[test]
    fn globally_indistinguishable_single_cut_is_warned_and_not_ranked_useful() {
        let sequence = "GAGTTCAAACCCGGGCCC";
        let mut dna = DNAsequence::from_sequence(sequence).unwrap();
        dna.set_circular(true);
        dna.features_mut()
            .push(cds("marker_cds", 0, sequence.len() as i64, false));
        let constraints = marker_constraints(sequence.len());
        let (_, snp_only) = plan("p", &dna, 6, 'G', &constraints).unwrap();
        let marker = plan_synonymous_screening_markers(
            &dna,
            6,
            &snp_only,
            &constraints,
            &marker_policy(),
            &[eco_ri()],
        );
        let candidate = marker
            .candidates
            .iter()
            .find(|candidate| candidate.position_0based == 2)
            .expect("count-only candidate");
        assert_eq!(
            (candidate.snp_only_site_count, candidate.combined_site_count),
            (0, 1)
        );
        assert!(!candidate.practically_distinguishable);
        assert!(
            candidate
                .warnings
                .iter()
                .any(|warning| warning.contains("not ranked as a useful gel pattern"))
        );
    }
}
