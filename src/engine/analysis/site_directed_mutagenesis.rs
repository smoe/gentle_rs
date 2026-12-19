//! Whole-plasmid single-nucleotide mutagenesis planning and consequence analysis.

use crate::{
    AMINO_ACIDS,
    dna_sequence::DNAsequence,
    engine::{
        CdsSubstitutionConsequence, DiagnosticRestrictionChange, DpniParentTemplateRemovalPlan,
        MutagenicPrimerPair, SITE_DIRECTED_MUTAGENESIS_REPORT_SCHEMA, SequencingVerificationPlan,
        SiteDirectedMutagenesisConstraints, SiteDirectedMutagenesisReport,
    },
    feature_location::exact_feature_location_snapshot,
    restriction_enzyme::RestrictionEnzyme,
};
use gentle_protocol::FeatureLocationEditStrand;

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

fn wallace_tm(sequence: &str) -> f64 {
    let gc = sequence
        .bytes()
        .filter(|base| matches!(base, b'G' | b'C'))
        .count();
    (2 * (sequence.len() - gc) + 4 * gc) as f64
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

fn aa_display(aa: char) -> String {
    match aa {
        crate::amino_acids::STOP_CODON => "*".into(),
        crate::amino_acids::UNKNOWN_CODON => "X".into(),
        other => other.to_string(),
    }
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
        let frame_offset = feature
            .qualifiers
            .iter()
            .find(|(name, _)| name.eq_ignore_ascii_case("codon_start"))
            .and_then(|(_, value)| value.as_deref())
            .and_then(|value| value.trim().parse::<usize>().ok())
            .and_then(|value| value.checked_sub(1))
            .filter(|offset| *offset <= 2)
            .unwrap_or(0);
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
        let reference_amino_acid = aa_display(AMINO_ACIDS.codon2aa(ref_bytes, Some(1)));
        let alternate_amino_acid = aa_display(AMINO_ACIDS.codon2aa(alt_bytes, Some(1)));
        let consequence = if reference_amino_acid == alternate_amino_acid {
            "synonymous"
        } else if alternate_amino_acid == "*" {
            "stop_gained"
        } else if reference_amino_acid == "*" {
            "stop_lost"
        } else {
            "missense"
        };
        resolved.push(CdsSubstitutionConsequence {
            feature_label: label,
            strand: if reverse { "reverse" } else { "forward" }.into(),
            codon_number_1based: (codon_start - frame_offset) / 3 + 1,
            reference_codon,
            alternate_codon,
            reference_amino_acid,
            alternate_amino_acid,
            consequence: consequence.into(),
        });
    }
    (resolved, unresolved)
}

pub(crate) fn plan(
    template_seq_id: &str,
    dna: &DNAsequence,
    position_0based: usize,
    desired_base: char,
    constraints: &SiteDirectedMutagenesisConstraints,
    diagnostic_enzymes: &[RestrictionEnzyme],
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
    let mut candidates = Vec::new();
    for length in constraints.min_primer_length_bp..=constraints.max_primer_length_bp {
        let mutation_offset = length / 2;
        let start = position_0based as isize - mutation_offset as isize;
        let forward = circular_window(&corrected, start, length);
        let reverse = reverse_complement(&forward);
        let gc = forward
            .bytes()
            .filter(|base| matches!(base, b'G' | b'C'))
            .count() as f64
            / length as f64;
        let tm = wallace_tm(&forward);
        let mut warnings = Vec::new();
        if gc < constraints.min_gc_fraction || gc > constraints.max_gc_fraction {
            warnings.push(format!(
                "GC fraction {gc:.3} is outside configured {:.3}..={:.3}",
                constraints.min_gc_fraction, constraints.max_gc_fraction
            ));
        }
        if mutation_offset < 8 || length - mutation_offset - 1 < 8 {
            warnings.push("Substitution has fewer than 8 flanking bases on one side".into());
        }
        let score = 100.0
            - (tm - constraints.target_tm_c).abs()
            - (gc - 0.5).abs() * 20.0
            - warnings.len() as f64 * 8.0;
        candidates.push(MutagenicPrimerPair {
            rank: 0,
            forward_sequence_5_to_3: forward,
            reverse_sequence_5_to_3: reverse,
            length_bp: length,
            mutation_offset_0based: mutation_offset,
            tm_c_wallace: tm,
            gc_fraction: gc,
            score,
            warnings,
        });
    }
    candidates.sort_by(|a, b| {
        b.score
            .total_cmp(&a.score)
            .then(a.length_bp.cmp(&b.length_bp))
    });
    candidates.truncate(constraints.candidate_limit.max(1));
    for (index, candidate) in candidates.iter_mut().enumerate() {
        candidate.rank = index + 1;
    }

    let mut parent_dna = DNAsequence::from_sequence(&parent).map_err(|error| error.to_string())?;
    parent_dna.set_circular(true);
    let mut corrected_dna =
        DNAsequence::from_sequence(&corrected_string).map_err(|error| error.to_string())?;
    corrected_dna.set_circular(true);
    let mut diagnostic_restriction_changes = Vec::new();
    for enzyme in diagnostic_enzymes {
        let parent_count = enzyme.get_sites(&parent_dna, None).len();
        let corrected_count = enzyme.get_sites(&corrected_dna, None).len();
        if parent_count != corrected_count {
            diagnostic_restriction_changes.push(DiagnosticRestrictionChange {
                enzyme: enzyme.name.clone(),
                recognition_sequence: enzyme.sequence.clone(),
                parent_site_count: parent_count,
                corrected_site_count: corrected_count,
                interpretation: "Predicted digest-pattern difference can support clone screening but does not perform or prove the correction".into(),
            });
        }
    }
    diagnostic_restriction_changes.sort_by(|a, b| a.enzyme.cmp(&b.enzyme));
    let (cds_consequences, unresolved_cds_features) =
        cds_consequences(dna, parent.as_bytes(), &corrected, position_0based);
    let mut warnings = vec![
        "Primer Tm uses the configurable Wallace 2(A+T)+4(G+C) planning heuristic; it is not a vendor-specific protocol guarantee".into(),
    ];
    if diagnostic_restriction_changes.is_empty() {
        warnings.push("No diagnostic restriction-site gain/loss was found in the selected enzyme catalog; sequencing remains required".into());
    }

    Ok((SiteDirectedMutagenesisReport {
        schema: SITE_DIRECTED_MUTAGENESIS_REPORT_SCHEMA.into(),
        template_seq_id: template_seq_id.into(),
        output_seq_id: None,
        position_0based,
        reference_base,
        desired_base,
        topology: "circular".into(),
        candidates,
        cds_consequences,
        unresolved_cds_features,
        dpni_parent_template_removal: DpniParentTemplateRemovalPlan {
            explicit_step: true,
            target: "methylated parental plasmid template after whole-plasmid PCR".into(),
            limitation: "DpnI treatment enriches against parental template; it does not create the nucleotide substitution or guarantee complete parent removal".into(),
        },
        diagnostic_restriction_changes,
        sequencing_verification: SequencingVerificationPlan {
            required: true,
            statement: "Verify the intended substitution and relevant surrounding construct sequence by sequencing; diagnostic digestion alone is not definitive".into(),
        },
        warnings,
    }, corrected_string))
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
        let (report, corrected) = plan("p", &dna, 0, 'T', &constraints, &[]).unwrap();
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
        let (forward_report, _) = plan("forward", &forward, 4, 'C', &constraints, &[]).unwrap();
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
        assert_eq!(consequence.consequence, "missense");

        let mut reverse = DNAsequence::from_sequence("CCCCCCCCCCTTTCATCCCC").unwrap();
        reverse.set_circular(true);
        reverse
            .features_mut()
            .push(cds("reverse_cds", 10, 16, true));
        let (reverse_report, _) = plan("reverse", &reverse, 11, 'G', &constraints, &[]).unwrap();
        assert_eq!(reverse_report.cds_consequences.len(), 1);
        let consequence = &reverse_report.cds_consequences[0];
        assert_eq!(consequence.strand, "reverse");
        assert_eq!(consequence.reference_codon, "AAA");
        assert_eq!(consequence.alternate_codon, "ACA");
        assert_eq!(consequence.reference_amino_acid, "K");
        assert_eq!(consequence.alternate_amino_acid, "T");
    }

    fn synthetic_enzyme(name: &str, motif: &str) -> RestrictionEnzyme {
        serde_json::from_value(serde_json::json!({
            "name": name,
            "sequence": motif,
            "note": null,
            "cut": 1,
            "overlap": 0
        }))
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
        let eco_ri = synthetic_enzyme("EcoRI", "GAATTC");
        let unchanged = synthetic_enzyme("NoChange", "CCGG");
        let (report, corrected) = plan(
            "diagnostic",
            &dna,
            9,
            'C',
            &constraints,
            &[eco_ri, unchanged],
        )
        .unwrap();
        assert_eq!(corrected, "AAAAGAATTCAAAACCCCGGGG");
        assert_eq!(report.diagnostic_restriction_changes.len(), 1);
        let change = &report.diagnostic_restriction_changes[0];
        assert_eq!(change.enzyme, "EcoRI");
        assert_eq!(
            (change.parent_site_count, change.corrected_site_count),
            (0, 1)
        );
        assert!(change.interpretation.contains("does not perform or prove"));
        assert!(report.dpni_parent_template_removal.explicit_step);
        assert!(
            report
                .dpni_parent_template_removal
                .limitation
                .contains("does not create")
        );
        assert!(report.sequencing_verification.required);

        let no_change = synthetic_enzyme("NoChange", "CCGG");
        let (report, _) = plan("diagnostic", &dna, 9, 'C', &constraints, &[no_change]).unwrap();
        assert!(report.diagnostic_restriction_changes.is_empty());
        assert!(
            report
                .warnings
                .iter()
                .any(|warning| warning.contains("No diagnostic restriction-site gain/loss"))
        );
    }
}
