//! Deterministic SVG projection of portable duplex resection previews.
//!
//! Stable biological identities are carried as `data-*` attributes so a GUI
//! can later resolve selections without matching labels, colours or pixels.

use gentle_protocol::duplex_resection::{
    DuplexGeometrySnapshot, DuplexSegmentRole, DuplexStrand, FivePrimeResectionPreviewReport,
};

fn escape_xml(value: &str) -> String {
    value
        .replace('&', "&amp;")
        .replace('<', "&lt;")
        .replace('>', "&gt;")
        .replace('"', "&quot;")
        .replace('\'', "&apos;")
}

fn x_for(coordinate: usize, length: usize) -> f32 {
    const LEFT: f32 = 150.0;
    const WIDTH: f32 = 890.0;
    LEFT + coordinate as f32 / length.max(1) as f32 * WIDTH
}

fn role_name(role: DuplexSegmentRole) -> &'static str {
    match role {
        DuplexSegmentRole::PairedCore => "paired_core",
        DuplexSegmentRole::ExposedOverhang => "exposed_overhang",
        DuplexSegmentRole::RemovedByResection => "removed_by_resection",
    }
}

fn strand_name(strand: DuplexStrand) -> &'static str {
    match strand {
        DuplexStrand::Forward => "forward",
        DuplexStrand::Reverse => "reverse",
    }
}

fn render_snapshot(svg: &mut String, label: &str, snapshot: &DuplexGeometrySnapshot, top: f32) {
    let forward_y = top + 50.0;
    let reverse_y = top + 92.0;
    svg.push_str(&format!(
        "<g data-molecule-state-id=\"{}\" data-snapshot=\"{}\"><text class=\"dr-panel\" x=\"42\" y=\"{:.1}\">{}</text><text class=\"dr-direction\" x=\"42\" y=\"{:.1}\">forward 5′→3′</text><text class=\"dr-direction\" x=\"42\" y=\"{:.1}\">reverse 3′→5′</text>",
        escape_xml(&snapshot.molecule_state_id),
        escape_xml(&label.to_ascii_lowercase()),
        top + 22.0,
        escape_xml(label),
        forward_y + 5.0,
        reverse_y + 5.0,
    ));
    svg.push_str(&format!(
        "<line class=\"dr-axis\" x1=\"150\" y1=\"{forward_y:.1}\" x2=\"1040\" y2=\"{forward_y:.1}\"/><line class=\"dr-axis\" x1=\"150\" y1=\"{reverse_y:.1}\" x2=\"1040\" y2=\"{reverse_y:.1}\"/>"
    ));
    for segment in &snapshot.segments {
        let y = match segment.strand {
            DuplexStrand::Forward => forward_y,
            DuplexStrand::Reverse => reverse_y,
        };
        let x1 = x_for(segment.interval.start_0based, snapshot.reference_length_bp);
        let x2 = x_for(
            segment.interval.end_0based_exclusive,
            snapshot.reference_length_bp,
        );
        svg.push_str(&format!(
            "<line class=\"dr-segment dr-{}\" data-segment-id=\"{}\" data-strand-id=\"{}\" data-strand=\"{}\" data-role=\"{}\" data-start-0based=\"{}\" data-end-0based-exclusive=\"{}\" x1=\"{x1:.1}\" y1=\"{y:.1}\" x2=\"{x2:.1}\" y2=\"{y:.1}\"/>",
            role_name(segment.role),
            escape_xml(&segment.segment_id),
            escape_xml(&segment.strand_id),
            strand_name(segment.strand),
            role_name(segment.role),
            segment.interval.start_0based,
            segment.interval.end_0based_exclusive,
        ));
    }
    svg.push_str(&format!(
        "<text class=\"dr-coordinate\" x=\"150\" y=\"{:.1}\">0</text><text class=\"dr-coordinate\" x=\"1040\" y=\"{:.1}\" text-anchor=\"end\">{} bp</text></g>",
        reverse_y + 29.0,
        reverse_y + 29.0,
        snapshot.reference_length_bp,
    ));
}

/// Render one validated read-only resection report as deterministic SVG.
pub fn render_five_prime_resection_preview_svg(
    report: &FivePrimeResectionPreviewReport,
) -> Result<String, String> {
    report.validate_navigation_mapping()?;
    let mut svg = format!(
        "<svg xmlns=\"http://www.w3.org/2000/svg\" width=\"1120\" height=\"610\" viewBox=\"0 0 1120 610\" role=\"img\" aria-labelledby=\"dr-title dr-desc\" data-report-sha256=\"{}\" data-event-id=\"{}\"><title id=\"dr-title\">5′-resection preview</title><desc id=\"dr-desc\">Read-only exact idealised before/after strand geometry for project sequence {}</desc>",
        escape_xml(&report.report_sha256),
        escape_xml(&report.transformation.event_id),
        escape_xml(&report.source.project_sequence_id),
    );
    svg.push_str("<defs><marker id=\"dr-arrow\" markerWidth=\"10\" markerHeight=\"10\" refX=\"9\" refY=\"5\" orient=\"auto\"><path d=\"M0,0 L10,5 L0,10 Z\" fill=\"#365f72\"/></marker><style>.dr-title{font:700 27px sans-serif;fill:#123746}.dr-subtitle{font:500 14px sans-serif;fill:#405b66}.dr-panel{font:700 18px sans-serif;fill:#123746}.dr-direction{font:600 11px sans-serif;fill:#405b66}.dr-axis{stroke:#cad6da;stroke-width:3}.dr-segment{stroke-width:11;stroke-linecap:butt}.dr-paired_core{stroke:#3a7d75}.dr-exposed_overhang{stroke:#d89024}.dr-removed_by_resection{stroke:#a65252;stroke-dasharray:8 7;opacity:.72}.dr-coordinate{font:500 11px sans-serif;fill:#58717b}.dr-event{stroke:#365f72;stroke-width:3;marker-end:url(#dr-arrow)}.dr-event-label{font:700 14px sans-serif;fill:#264c5d}.dr-boundary{font:600 12px sans-serif;fill:#7f4b0d}.dr-end{font:600 12px sans-serif;fill:#264c5d}</style></defs><rect width=\"1120\" height=\"610\" fill=\"#f7fbfc\"/>");
    svg.push_str(&format!(
        "<text class=\"dr-title\" x=\"42\" y=\"42\">Exact idealised 5′-resection preview</text><text class=\"dr-subtitle\" x=\"42\" y=\"68\">{} · {} bp · source SHA-256 {}</text>",
        escape_xml(&report.source.project_sequence_id),
        report.source.length_bp,
        escape_xml(&report.source.sequence_sha256),
    ));
    render_snapshot(&mut svg, "Before", &report.before, 88.0);
    svg.push_str(&format!(
        "<g data-event-id=\"{}\" data-input-molecule-state-id=\"{}\" data-output-molecule-state-id=\"{}\"><line class=\"dr-event\" x1=\"550\" y1=\"245\" x2=\"550\" y2=\"290\"/><text class=\"dr-event-label\" x=\"570\" y=\"272\">{} (planned exact geometry)</text></g>",
        escape_xml(&report.transformation.event_id),
        escape_xml(&report.transformation.input_molecule_state_id),
        escape_xml(&report.transformation.output_molecule_state_id),
        escape_xml(&report.mechanism_label),
    ));
    render_snapshot(&mut svg, "After", &report.after, 304.0);
    svg.push_str(&format!(
        "<text class=\"dr-end\" x=\"150\" y=\"455\">left: {:?}, {} nt{}</text><text class=\"dr-end\" x=\"1040\" y=\"455\" text-anchor=\"end\">right: {:?}, {} nt{}</text>",
        report.after.left_end.kind,
        report.after.left_end.length_nt,
        report
            .after
            .left_end
            .exposed_sequence_5prime_to_3prime
            .as_ref()
            .map(|sequence| format!(" · 5′-{sequence}-3′"))
            .unwrap_or_default(),
        report.after.right_end.kind,
        report.after.right_end.length_nt,
        report
            .after
            .right_end
            .exposed_sequence_5prime_to_3prime
            .as_ref()
            .map(|sequence| format!(" · 5′-{sequence}-3′"))
            .unwrap_or_default(),
    ));
    for (index, non_claim) in report.non_claims.iter().enumerate() {
        svg.push_str(&format!(
            "<text class=\"dr-boundary\" data-nonclaim-index=\"{}\" x=\"42\" y=\"{:.1}\">Boundary {}: {}</text>",
            index,
            500.0 + index as f32 * 25.0,
            index + 1,
            escape_xml(non_claim),
        ));
    }
    svg.push_str("</svg>");
    Ok(svg)
}

#[cfg(test)]
mod tests {
    use super::*;
    use gentle_protocol::duplex_resection::*;

    fn snapshot(id: &str, before: bool) -> DuplexGeometrySnapshot {
        let forward = format!("{id}:forward");
        let reverse = format!("{id}:reverse");
        DuplexGeometrySnapshot {
            molecule_state_id: id.into(),
            forward_strand_id: forward.clone(),
            reverse_strand_id: reverse.clone(),
            reference_length_bp: 10,
            forward_present: DuplexInterval {
                start_0based: if before { 0 } else { 3 },
                end_0based_exclusive: 10,
            },
            reverse_present: DuplexInterval {
                start_0based: 0,
                end_0based_exclusive: if before { 10 } else { 8 },
            },
            paired_core: DuplexInterval {
                start_0based: if before { 0 } else { 3 },
                end_0based_exclusive: if before { 10 } else { 8 },
            },
            left_end: DuplexEndGeometry {
                terminus: DuplexTerminus::Left,
                kind: if before {
                    DuplexEndKind::Blunt
                } else {
                    DuplexEndKind::ThreePrimeOverhang
                },
                exposed_strand: (!before).then_some(DuplexStrand::Reverse),
                length_nt: if before { 0 } else { 3 },
                exposed_sequence_5prime_to_3prime: (!before).then(|| "GTT".into()),
            },
            right_end: DuplexEndGeometry {
                terminus: DuplexTerminus::Right,
                kind: if before {
                    DuplexEndKind::Blunt
                } else {
                    DuplexEndKind::ThreePrimeOverhang
                },
                exposed_strand: (!before).then_some(DuplexStrand::Forward),
                length_nt: if before { 0 } else { 2 },
                exposed_sequence_5prime_to_3prime: (!before).then(|| "AA".into()),
            },
            discontinuities: vec![],
            segments: vec![
                DuplexSequenceSegment {
                    segment_id: format!("{id}:forward:paired"),
                    strand_id: forward,
                    strand: DuplexStrand::Forward,
                    role: DuplexSegmentRole::PairedCore,
                    interval: DuplexInterval {
                        start_0based: if before { 0 } else { 3 },
                        end_0based_exclusive: if before { 10 } else { 8 },
                    },
                },
                DuplexSequenceSegment {
                    segment_id: format!("{id}:reverse:paired"),
                    strand_id: reverse,
                    strand: DuplexStrand::Reverse,
                    role: DuplexSegmentRole::PairedCore,
                    interval: DuplexInterval {
                        start_0based: if before { 0 } else { 3 },
                        end_0based_exclusive: if before { 10 } else { 8 },
                    },
                },
            ],
        }
    }

    fn report() -> FivePrimeResectionPreviewReport {
        FivePrimeResectionPreviewReport {
            schema: FIVE_PRIME_RESECTION_PREVIEW_SCHEMA.into(),
            source: DuplexSequenceIdentity {
                project_sequence_id: "fragment".into(),
                name: None,
                accession: None,
                version: None,
                molecule_type: Some("DNA".into()),
                circular: false,
                length_bp: 10,
                sequence_sha256: "abc".into(),
            },
            request: FivePrimeResectionPreviewRequest {
                seq_id: "fragment".into(),
                left_5prime_resection_nt: 3,
                right_5prime_resection_nt: 2,
                endpoint_model: ResectionEndpointModel::ExactIdealised,
            },
            transformation: DuplexTransformationEvent {
                event_id: "event:1".into(),
                operation_kind: "five_prime_exonuclease_resection_preview".into(),
                input_molecule_state_id: "before".into(),
                output_molecule_state_id: "after".into(),
                source_project_sequence_id: "fragment".into(),
            },
            before: snapshot("before", true),
            after: snapshot("after", false),
            paired_core_length_bp: 5,
            mechanism_label: "idealised 5-prime exonuclease resection".into(),
            interpretation: "preview".into(),
            non_claims: vec!["No wet-lab endpoint is observed.".into()],
            report_sha256: "report".into(),
        }
    }

    #[test]
    fn svg_carries_stable_navigation_identities() {
        let report = report();
        let svg = render_five_prime_resection_preview_svg(&report).unwrap();
        assert!(svg.contains("data-event-id=\"event:1\""));
        assert!(svg.contains("data-molecule-state-id=\"before\""));
        assert!(svg.contains("data-segment-id=\"after:forward:paired\""));
        assert!(svg.contains("data-strand-id=\"after:forward\""));
        assert!(svg.contains("data-start-0based=\"3\""));
    }

    #[test]
    fn invalid_cross_reference_is_refused_before_rendering() {
        let mut report = report();
        report.after.segments[0].strand_id = "wrong".into();
        assert!(
            render_five_prime_resection_preview_svg(&report)
                .unwrap_err()
                .contains("wrong strand id")
        );
    }
}
