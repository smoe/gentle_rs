//! Deterministic, read-only duplex-end resection calculations.

use crate::{
    digest_utils::{canonical_json_string, sha256_hex_bytes, sha256_hex_str},
    dna_sequence::DNAsequence,
    iupac_code::IupacCode,
};
use gentle_protocol::duplex_resection::{
    DuplexEndGeometry, DuplexEndKind, DuplexGeometrySnapshot, DuplexInterval, DuplexSegmentRole,
    DuplexSequenceIdentity, DuplexSequenceSegment, DuplexStrand, DuplexTerminus,
    DuplexTransformationEvent, FIVE_PRIME_RESECTION_PREVIEW_SCHEMA,
    FivePrimeResectionPreviewReport, FivePrimeResectionPreviewRequest, ResectionEndpointModel,
};

fn sequence_text_5prime_to_3prime(bytes: &[u8]) -> String {
    bytes
        .iter()
        .map(|base| (*base as char).to_ascii_uppercase())
        .collect()
}

fn reverse_complement_text_5prime_to_3prime(bytes: &[u8]) -> String {
    bytes
        .iter()
        .rev()
        .map(|base| IupacCode::letter_complement(*base).to_ascii_uppercase() as char)
        .collect()
}

fn blunt_end(terminus: DuplexTerminus) -> DuplexEndGeometry {
    DuplexEndGeometry {
        terminus,
        kind: DuplexEndKind::Blunt,
        exposed_strand: None,
        length_nt: 0,
        exposed_sequence_5prime_to_3prime: None,
    }
}

fn strand_id(molecule_state_id: &str, strand: DuplexStrand) -> String {
    let suffix = match strand {
        DuplexStrand::Forward => "forward",
        DuplexStrand::Reverse => "reverse",
    };
    format!("{molecule_state_id}:strand:{suffix}")
}

fn segment(
    molecule_state_id: &str,
    strand: DuplexStrand,
    role: DuplexSegmentRole,
    start_0based: usize,
    end_0based_exclusive: usize,
) -> DuplexSequenceSegment {
    let strand_name = match strand {
        DuplexStrand::Forward => "forward",
        DuplexStrand::Reverse => "reverse",
    };
    let role_name = match role {
        DuplexSegmentRole::PairedCore => "paired_core",
        DuplexSegmentRole::ExposedOverhang => "exposed_overhang",
        DuplexSegmentRole::RemovedByResection => "removed_by_resection",
    };
    DuplexSequenceSegment {
        segment_id: format!(
            "{molecule_state_id}:segment:{strand_name}:{role_name}:{start_0based}..{end_0based_exclusive}"
        ),
        strand_id: strand_id(molecule_state_id, strand),
        strand,
        role,
        interval: DuplexInterval {
            start_0based,
            end_0based_exclusive,
        },
    }
}

/// Preview exact 5′-end resection while retaining source-coordinate identity.
///
/// This first contract accepts only nonempty linear dsDNA with blunt ends. It
/// deliberately refuses to compose pre-existing end geometry until that
/// composition has its own explicit biological contract.
pub(crate) fn preview_five_prime_resection(
    seq_id: &str,
    dna: &DNAsequence,
    request: FivePrimeResectionPreviewRequest,
) -> Result<FivePrimeResectionPreviewReport, String> {
    if request.seq_id != seq_id {
        return Err("The request sequence id does not match the resolved project sequence".into());
    }
    if !matches!(
        request.endpoint_model,
        ResectionEndpointModel::ExactIdealised
    ) {
        return Err("Unsupported 5-prime resection endpoint model".into());
    }
    if dna.is_circular() {
        return Err("5-prime resection preview requires linear DNA with explicit termini".into());
    }
    if dna.is_empty() {
        return Err("5-prime resection preview requires a nonempty DNA sequence".into());
    }
    if dna.is_protein_sequence()
        || dna.molecule_type().is_some_and(|value| {
            let normalized = value
                .trim()
                .to_ascii_lowercase()
                .replace(['_', '-', ' '], "");
            matches!(normalized.as_str(), "ssdna" | "rna" | "protein" | "peptide")
        })
    {
        return Err("5-prime resection preview requires double-stranded DNA".into());
    }
    if !dna.overhang().is_blunt() {
        return Err(
            "5-prime resection preview currently requires blunt input ends; existing overhangs are not composed implicitly"
                .into(),
        );
    }
    let left = request.left_5prime_resection_nt;
    let right = request.right_5prime_resection_nt;
    if left == 0 && right == 0 {
        return Err("At least one 5-prime end must have a positive resection length".into());
    }
    let len = dna.len();
    let resected = left
        .checked_add(right)
        .ok_or_else(|| "Combined resection length overflows the platform size".to_string())?;
    if resected >= len {
        return Err(format!(
            "Combined resection ({resected} nt) must leave at least one paired base from the {len} bp input"
        ));
    }

    let sequence = dna.forward_bytes();
    let sequence_sha256 = sha256_hex_bytes(sequence);
    let input_molecule_state_id = format!("project_sequence:{}:sha256:{}", seq_id, sequence_sha256);
    let event_seed = canonical_json_string(&serde_json::json!({
        "operation_kind": "five_prime_exonuclease_resection_preview",
        "source_sequence_sha256": &sequence_sha256,
        "request": &request,
    }))
    .map_err(|error| error.to_string())?;
    let event_id = format!(
        "five_prime_resection:sha256:{}",
        sha256_hex_str(&event_seed)
    );
    let output_molecule_state_id = format!("{event_id}:output");
    let input_forward_strand_id = strand_id(&input_molecule_state_id, DuplexStrand::Forward);
    let input_reverse_strand_id = strand_id(&input_molecule_state_id, DuplexStrand::Reverse);
    let before = DuplexGeometrySnapshot {
        molecule_state_id: input_molecule_state_id.clone(),
        forward_strand_id: input_forward_strand_id,
        reverse_strand_id: input_reverse_strand_id,
        reference_length_bp: len,
        forward_present: DuplexInterval {
            start_0based: 0,
            end_0based_exclusive: len,
        },
        reverse_present: DuplexInterval {
            start_0based: 0,
            end_0based_exclusive: len,
        },
        paired_core: DuplexInterval {
            start_0based: 0,
            end_0based_exclusive: len,
        },
        left_end: blunt_end(DuplexTerminus::Left),
        right_end: blunt_end(DuplexTerminus::Right),
        discontinuities: vec![],
        segments: vec![
            segment(
                &input_molecule_state_id,
                DuplexStrand::Forward,
                DuplexSegmentRole::PairedCore,
                0,
                len,
            ),
            segment(
                &input_molecule_state_id,
                DuplexStrand::Reverse,
                DuplexSegmentRole::PairedCore,
                0,
                len,
            ),
        ],
    };

    let left_end = if left == 0 {
        blunt_end(DuplexTerminus::Left)
    } else {
        DuplexEndGeometry {
            terminus: DuplexTerminus::Left,
            kind: DuplexEndKind::ThreePrimeOverhang,
            exposed_strand: Some(DuplexStrand::Reverse),
            length_nt: left,
            exposed_sequence_5prime_to_3prime: Some(reverse_complement_text_5prime_to_3prime(
                &sequence[..left],
            )),
        }
    };
    let right_end = if right == 0 {
        blunt_end(DuplexTerminus::Right)
    } else {
        DuplexEndGeometry {
            terminus: DuplexTerminus::Right,
            kind: DuplexEndKind::ThreePrimeOverhang,
            exposed_strand: Some(DuplexStrand::Forward),
            length_nt: right,
            exposed_sequence_5prime_to_3prime: Some(sequence_text_5prime_to_3prime(
                &sequence[len - right..],
            )),
        }
    };
    let mut after_segments = vec![
        segment(
            &output_molecule_state_id,
            DuplexStrand::Forward,
            DuplexSegmentRole::PairedCore,
            left,
            len - right,
        ),
        segment(
            &output_molecule_state_id,
            DuplexStrand::Reverse,
            DuplexSegmentRole::PairedCore,
            left,
            len - right,
        ),
    ];
    if left > 0 {
        after_segments.push(segment(
            &output_molecule_state_id,
            DuplexStrand::Forward,
            DuplexSegmentRole::RemovedByResection,
            0,
            left,
        ));
        after_segments.push(segment(
            &output_molecule_state_id,
            DuplexStrand::Reverse,
            DuplexSegmentRole::ExposedOverhang,
            0,
            left,
        ));
    }
    if right > 0 {
        after_segments.push(segment(
            &output_molecule_state_id,
            DuplexStrand::Reverse,
            DuplexSegmentRole::RemovedByResection,
            len - right,
            len,
        ));
        after_segments.push(segment(
            &output_molecule_state_id,
            DuplexStrand::Forward,
            DuplexSegmentRole::ExposedOverhang,
            len - right,
            len,
        ));
    }
    let after = DuplexGeometrySnapshot {
        molecule_state_id: output_molecule_state_id.clone(),
        forward_strand_id: strand_id(&output_molecule_state_id, DuplexStrand::Forward),
        reverse_strand_id: strand_id(&output_molecule_state_id, DuplexStrand::Reverse),
        reference_length_bp: len,
        forward_present: DuplexInterval {
            start_0based: left,
            end_0based_exclusive: len,
        },
        reverse_present: DuplexInterval {
            start_0based: 0,
            end_0based_exclusive: len - right,
        },
        paired_core: DuplexInterval {
            start_0based: left,
            end_0based_exclusive: len - right,
        },
        left_end,
        right_end,
        discontinuities: vec![],
        segments: after_segments,
    };

    let mut report = FivePrimeResectionPreviewReport {
        schema: FIVE_PRIME_RESECTION_PREVIEW_SCHEMA.into(),
        source: DuplexSequenceIdentity {
            project_sequence_id: seq_id.into(),
            name: dna.name().clone(),
            accession: dna.accession().map(str::to_string),
            version: dna.version().map(str::to_string),
            molecule_type: dna.molecule_type().map(str::to_string),
            circular: dna.is_circular(),
            length_bp: len,
            sequence_sha256,
        },
        request,
        transformation: DuplexTransformationEvent {
            event_id,
            operation_kind: "five_prime_exonuclease_resection_preview".into(),
            input_molecule_state_id,
            output_molecule_state_id,
            source_project_sequence_id: seq_id.into(),
        },
        before,
        after,
        paired_core_length_bp: len - resected,
        mechanism_label: "idealised 5-prime exonuclease resection".into(),
        interpretation: "Exact requested 5-prime removal exposes terminal 3-prime single-stranded regions while retaining the loaded forward sequence as the coordinate axis.".into(),
        non_claims: vec![
            "The preview does not claim that a real exonuclease produces homogeneous endpoints.".into(),
            "The preview does not execute a wet-lab reaction or create a derived project sequence.".into(),
            "The preview does not establish annealing, assembly, polymerase filling, nick sealing, yield, or experimental success.".into(),
        ],
        report_sha256: String::new(),
    };
    report.report_sha256 =
        sha256_hex_str(&canonical_json_string(&report).map_err(|error| error.to_string())?);
    Ok(report)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn exact_resection_exposes_opposite_three_prime_strands() {
        let dna = DNAsequence::from("AACCGGTTAA".to_string());
        let report = preview_five_prime_resection(
            "fragment",
            &dna,
            FivePrimeResectionPreviewRequest {
                seq_id: "fragment".into(),
                left_5prime_resection_nt: 3,
                right_5prime_resection_nt: 2,
                endpoint_model: ResectionEndpointModel::ExactIdealised,
            },
        )
        .unwrap();
        assert_eq!(report.paired_core_length_bp, 5);
        assert_eq!(report.after.paired_core.start_0based, 3);
        assert_eq!(report.after.paired_core.end_0based_exclusive, 8);
        assert_eq!(
            report.after.left_end.kind,
            DuplexEndKind::ThreePrimeOverhang
        );
        assert_eq!(
            report.after.left_end.exposed_strand,
            Some(DuplexStrand::Reverse)
        );
        assert_eq!(
            report
                .after
                .left_end
                .exposed_sequence_5prime_to_3prime
                .as_deref(),
            Some("GTT")
        );
        assert_eq!(
            report.after.right_end.exposed_strand,
            Some(DuplexStrand::Forward)
        );
        assert_eq!(
            report
                .after
                .right_end
                .exposed_sequence_5prime_to_3prime
                .as_deref(),
            Some("AA")
        );
        assert_eq!(report.report_sha256.len(), 64);
        report.validate_navigation_mapping().unwrap();
    }

    #[test]
    fn invalid_or_preexisting_end_geometry_is_refused() {
        let mut circular = DNAsequence::from("AACCGGTT".to_string());
        circular.set_circular(true);
        let request = FivePrimeResectionPreviewRequest {
            seq_id: "fragment".into(),
            left_5prime_resection_nt: 4,
            right_5prime_resection_nt: 4,
            endpoint_model: ResectionEndpointModel::ExactIdealised,
        };
        assert!(preview_five_prime_resection("fragment", &circular, request.clone()).is_err());

        let linear = DNAsequence::from("AACCGGTT".to_string());
        assert!(preview_five_prime_resection("fragment", &linear, request).is_err());
    }

    #[test]
    fn one_sided_resection_keeps_the_other_end_blunt() {
        let dna = DNAsequence::from("AACCGGTT".to_string());
        let report = preview_five_prime_resection(
            "fragment",
            &dna,
            FivePrimeResectionPreviewRequest {
                seq_id: "fragment".into(),
                left_5prime_resection_nt: 0,
                right_5prime_resection_nt: 3,
                endpoint_model: ResectionEndpointModel::ExactIdealised,
            },
        )
        .unwrap();
        assert_eq!(report.after.left_end.kind, DuplexEndKind::Blunt);
        assert_eq!(report.after.right_end.kind, DuplexEndKind::ThreePrimeOverhang);
        assert_eq!(report.after.paired_core.start_0based, 0);
        assert_eq!(report.after.paired_core.end_0based_exclusive, 5);
    }

    #[test]
    fn same_length_source_change_changes_stable_event_identity() {
        let request = FivePrimeResectionPreviewRequest {
            seq_id: "fragment".into(),
            left_5prime_resection_nt: 2,
            right_5prime_resection_nt: 2,
            endpoint_model: ResectionEndpointModel::ExactIdealised,
        };
        let first = preview_five_prime_resection(
            "fragment",
            &DNAsequence::from("AACCGGTT".to_string()),
            request.clone(),
        )
        .unwrap();
        let changed = preview_five_prime_resection(
            "fragment",
            &DNAsequence::from("AATCGGTT".to_string()),
            request,
        )
        .unwrap();
        assert_ne!(first.source.sequence_sha256, changed.source.sequence_sha256);
        assert_ne!(first.transformation.event_id, changed.transformation.event_id);
        assert_ne!(first.after.molecule_state_id, changed.after.molecule_state_id);
        assert_ne!(first.report_sha256, changed.report_sha256);
    }
}
