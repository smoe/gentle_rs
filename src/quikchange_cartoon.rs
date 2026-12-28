//! Passive molecular-cartoon projection of engine-owned QuikChange reports.
//!
//! This module performs no biological inference. It copies facts from one
//! [`SiteDirectedMutagenesisReport`] into the existing generic protocol-cartoon
//! renderer and assigns stable semantic targets to painted regions.

use crate::engine::{
    MethylationApplicability, SiteDirectedMutagenesisReport, SynonymousScreeningMarkerCandidate,
};
use gentle_protocol::molecular_navigation::CartoonStrand;
use gentle_render::protocol_cartoon::{
    DnaEndStyle, DnaFeatureCartoon, DnaMoleculeCartoon, DnaTopologyCartoon, ProtocolCartoonAction,
    ProtocolCartoonEvent, ProtocolCartoonSpec, ProtocolCartoonStrandFillPattern,
    render_cartoon_with_regions,
};

pub const QUIKCHANGE_CARTOON_SCHEMA: &str = "gentle.quikchange_cartoon_projection.v1";
const DNA_COLOR: &str = "#4b7f52";
const SYNTHESIZED_DNA_COLOR: &str = "#d8b63f";
const EDIT_COLOR: &str = "#f28e2b";
const REPORT_FACT_COLOR: &str = "#8b969a";

#[derive(Clone, Debug, PartialEq, Eq)]
pub enum QuikChangeCartoonTarget {
    Sequence { seq_id: String },
    ReportField { path: String },
}

#[derive(Clone, Debug, PartialEq)]
pub struct QuikChangeCartoonHit {
    pub semantic_id: String,
    pub label: String,
    pub bounds: [f32; 4],
    pub target: QuikChangeCartoonTarget,
}

#[derive(Clone, Debug, PartialEq)]
pub struct QuikChangeCartoonProjection {
    pub schema: String,
    pub operation_identity: String,
    pub spec: ProtocolCartoonSpec,
    pub svg: String,
    pub hits: Vec<QuikChangeCartoonHit>,
}

fn feature(id: &str, label: impl Into<String>, length: usize, color: &str) -> DnaFeatureCartoon {
    DnaFeatureCartoon {
        id: id.into(),
        label: label.into(),
        length_bp: length.max(1),
        top_length_bp: length.max(1),
        bottom_length_bp: length.max(1),
        color_hex: color.into(),
        bottom_color_hex: color.into(),
        top_fill_pattern: ProtocolCartoonStrandFillPattern::Solid,
        bottom_fill_pattern: ProtocolCartoonStrandFillPattern::Solid,
        top_nick_after: false,
        bottom_nick_after: false,
    }
}

fn molecule(
    id: &str,
    label: impl Into<String>,
    topology: DnaTopologyCartoon,
    features: Vec<DnaFeatureCartoon>,
) -> DnaMoleculeCartoon {
    let linear = topology == DnaTopologyCartoon::Linear;
    DnaMoleculeCartoon {
        id: id.into(),
        label: label.into(),
        topology,
        features,
        left_end: linear.then_some(DnaEndStyle::Continuation),
        right_end: linear.then_some(DnaEndStyle::Continuation),
    }
}

fn selected_marker(
    report: &SiteDirectedMutagenesisReport,
) -> Option<&SynonymousScreeningMarkerCandidate> {
    let selected = report.selected_synonymous_screening_marker.as_ref()?;
    report
        .synonymous_screening_marker_plan
        .as_ref()?
        .candidates
        .iter()
        .find(|candidate| {
            candidate.position_0based == selected.position_0based
                && candidate.desired_base == selected.desired_base
                && candidate.enzyme == selected.enzyme_name
        })
}

fn selected_marker_diagnostic_summary(marker: &SynonymousScreeningMarkerCandidate) -> String {
    format!(
        "Diagnostic {}: whole-plasmid sites parent / SNP-only / SNP+marker = {} / {} / {}; predicted fragments {:?} / {:?} / {:?}. Screening is predictive and does not prove a clone.",
        marker.enzyme,
        marker.parent_site_count,
        marker.snp_only_site_count,
        marker.combined_site_count,
        marker.parent_fragment_lengths_bp,
        marker.snp_only_fragment_lengths_bp,
        marker.combined_fragment_lengths_bp,
    )
}

fn report_path(
    event: &str,
    molecule: Option<&str>,
    feature: Option<&str>,
    strand: Option<CartoonStrand>,
) -> Option<(&'static str, &'static str)> {
    match (event, molecule, feature, strand) {
        ("parent", Some("parent_construct"), None, _) => Some(("parent", "template_seq_id")),
        ("parent", Some("parent_construct"), Some("snp_locus"), _) => {
            Some(("snp", "position_0based"))
        }
        (
            "primers",
            Some("overlapping_primers"),
            Some("forward_primer_report"),
            Some(CartoonStrand::Top),
        ) => Some(("forward-primer", "candidates[0].forward_sequence_5_to_3")),
        (
            "primers",
            Some("overlapping_primers"),
            Some("reverse_primer_report"),
            Some(CartoonStrand::Bottom),
        ) => Some(("reverse-primer", "candidates[0].reverse_sequence_5_to_3")),
        ("primers", Some("overlapping_primers"), Some("snp_edit"), _) => {
            Some(("snp-edit", "position_0based"))
        }
        ("primers", Some("overlapping_primers"), Some("synonymous_marker_edit"), _) => {
            Some(("marker-edit", "selected_synonymous_screening_marker"))
        }
        ("nicked_intermediate", Some("predicted_nicked_circle"), None, _) => {
            Some(("intermediate", "predicted_pcr_product_form"))
        }
        ("verification", Some("dpni_parent_target"), Some("dpni_conditional_note"), _) => {
            Some(("dpni", "dpni_parent_template_removal"))
        }
        ("verification", Some("unmethylated_copy"), None, _) => {
            Some(("unmethylated-copy", "predicted_pcr_product_form"))
        }
        ("verification", Some("protocol_notes"), Some("diagnostic_screen"), _) => {
            Some(("diagnostic", "diagnostic_restriction_changes"))
        }
        ("verification", Some("protocol_notes"), Some("sequencing_required"), _) => {
            Some(("sequencing", "sequencing_verification"))
        }
        ("verification", Some("protocol_notes"), Some("warnings_nonclaims"), _) => {
            Some(("warnings", "warnings+nonclaims"))
        }
        ("verification", Some("derived_sequence"), None, _) => Some(("output", "output_seq_id")),
        _ => None,
    }
}

/// Build a deterministic, read-only projection of an existing report.
pub fn project_quikchange_cartoon(
    report: &SiteDirectedMutagenesisReport,
) -> QuikChangeCartoonProjection {
    let marker = selected_marker(report);
    let primer = marker
        .and_then(|row| row.combined_primer_candidates.first())
        .or_else(|| report.candidates.first());
    let primer_label = primer.map(|pair| format!(
        "Complementary overlapping primers, 5′→3′; forward {} bp, reverse complement; intended edit offset(s) {:?}",
        pair.length_bp,
        if pair.mutation_offsets_0based.is_empty() { vec![pair.mutation_offset_0based] } else { pair.mutation_offsets_0based.clone() },
    )).unwrap_or_else(|| "No candidate primer pair in report".into());
    let marker_caption = marker.map(|row| format!(
        "Distinct synonymous marker at position {} {}>{}; codon {}→{}, amino acid {} unchanged. {}",
        row.position_0based + 1, row.reference_base, row.desired_base,
        row.snp_only_codon, row.snp_plus_marker_codon, row.amino_acid, row.synonymous_proof,
    ));
    let cds_summary = if report.cds_consequences.is_empty() {
        "No resolved overlapping CDS consequence in the report".to_string()
    } else {
        report
            .cds_consequences
            .iter()
            .map(|row| {
                format!(
                    "{} {} strand codon {}: {}→{}, {}→{} ({})",
                    row.feature_label,
                    row.strand,
                    row.codon_number_1based,
                    row.reference_codon,
                    row.alternate_codon,
                    row.reference_amino_acid,
                    row.alternate_amino_acid,
                    row.consequence,
                )
            })
            .collect::<Vec<_>>()
            .join("; ")
    };
    let dpni = &report.dpni_parent_template_removal;
    let applicability = match dpni.methylation_applicability {
        MethylationApplicability::Applicable => "applicable",
        MethylationApplicability::NotApplicable => "not applicable",
        MethylationApplicability::Unknown => "unknown (default)",
    };
    let warning_summary = format!(
        "Warnings: {}. Nonclaims: {}. Exact text in report cards.",
        report.warnings.len(),
        report.nonclaims.len(),
    );
    let diagnostic_summary_short = if report.diagnostic_restriction_changes.is_empty() {
        "No selected diagnostic site-count change.".to_string()
    } else {
        let enzymes = report
            .diagnostic_restriction_changes
            .iter()
            .map(|change| change.enzyme.as_str())
            .collect::<Vec<_>>()
            .join(", ");
        format!(
            "{} predictive diagnostic site-count change(s): {enzymes}.",
            report.diagnostic_restriction_changes.len(),
        )
    };
    let diagnostic_summary_visible = marker.map_or(diagnostic_summary_short, |selected| {
        selected_marker_diagnostic_summary(selected)
    });

    let forward_primer_label = primer.map_or_else(
        || "Forward primer 5′→3′ unavailable".to_string(),
        |pair| format!("Forward primer 5′-{}-3′", pair.forward_sequence_5_to_3),
    );
    let reverse_primer_label = primer.map_or_else(
        || "Reverse primer 5′→3′ unavailable".to_string(),
        |pair| format!("Reverse primer 5′-{}-3′", pair.reverse_sequence_5_to_3),
    );
    let mut primer_features = vec![
        feature("forward_primer_report", forward_primer_label, 35, "#d1495b"),
        feature(
            "snp_edit",
            format!("SNP {}>{}", report.reference_base, report.desired_base),
            5,
            "#f28e2b",
        ),
    ];
    if marker.is_some() {
        primer_features.push(feature(
            "synonymous_marker_edit",
            "Synonymous marker",
            5,
            "#8e5bb7",
        ));
    }
    primer_features.push(feature(
        "reverse_primer_report",
        reverse_primer_label,
        35,
        "#3d6fb6",
    ));

    let output_label = report.output_seq_id.as_deref().map_or_else(
        || "Derived sequence (after explicit apply)".into(),
        |id| format!("Derived sequence '{id}' (sequence-equivalent design)"),
    );
    let mut incorporated_primer_left = feature(
        "incorporated_primer_left",
        "incorporated primer-derived DNA",
        10,
        "#3d6fb6",
    );
    incorporated_primer_left.bottom_color_hex = "#d1495b".into();
    let mut incorporated_primer_edit = feature(
        "nicked_product_edit",
        format!(
            "requested edit {}>{}",
            report.reference_base, report.desired_base
        ),
        6,
        EDIT_COLOR,
    );
    incorporated_primer_edit.label = "primer-encoded requested edit".into();
    let mut incorporated_primer_right = feature(
        "incorporated_primer_right",
        "incorporated primer-derived DNA; top-strand 5′ junction follows",
        10,
        "#3d6fb6",
    );
    incorporated_primer_right.bottom_color_hex = "#d1495b".into();
    incorporated_primer_right.top_nick_after = true;
    let mut synthesized_extension = feature(
        "synthesized_extension",
        "freshly synthesized, predicted unmethylated extension; bottom-strand 5′ junction follows",
        74,
        SYNTHESIZED_DNA_COLOR,
    );
    synthesized_extension.bottom_nick_after = true;

    let dpni_parent_fragments = (0..4)
        .map(|index| {
            let id = if index == 0 {
                "dpni_conditional_note".to_string()
            } else {
                format!("methylated_parent_fragment_{}", index + 1)
            };
            let label = if index == 0 {
                "DpnI fragments methylated or hemimethylated parental template; cut count is schematic"
            } else {
                "schematic DpnI fragment of parental template"
            };
            let mut fragment = feature(
                &id,
                label,
                25,
                DNA_COLOR,
            );
            fragment.top_fill_pattern = ProtocolCartoonStrandFillPattern::Dots50;
            fragment.bottom_fill_pattern = ProtocolCartoonStrandFillPattern::Dots50;
            fragment.top_nick_after = true;
            fragment.bottom_nick_after = true;
            fragment
        })
        .collect::<Vec<_>>();

    let predicted_unmethylated_product = vec![
        incorporated_primer_left.clone(),
        incorporated_primer_edit.clone(),
        incorporated_primer_right.clone(),
        synthesized_extension.clone(),
    ];
    let product_molecule_id = if report.output_seq_id.is_some() {
        "derived_sequence"
    } else {
        "unmethylated_copy"
    };
    let product_molecule_label = if report.output_seq_id.is_some() {
        output_label.clone()
    } else {
        "Fresh product retained".into()
    };

    let verification_molecules = vec![
        molecule(
            "dpni_parent_target",
            "DpnI-fragmented parent",
            DnaTopologyCartoon::Circular,
            dpni_parent_fragments,
        ),
        molecule(
            product_molecule_id,
            product_molecule_label,
            DnaTopologyCartoon::Circular,
            predicted_unmethylated_product,
        ),
        molecule(
            "protocol_notes",
            "Checks (not DNA)",
            DnaTopologyCartoon::Linear,
            vec![
                feature(
                    "diagnostic_screen",
                    "Selected-enzyme diagnostic screen",
                    34,
                    REPORT_FACT_COLOR,
                ),
                feature(
                    "sequencing_required",
                    "Sequencing required",
                    33,
                    REPORT_FACT_COLOR,
                ),
                feature(
                    "warnings_nonclaims",
                    "Warnings and nonclaims",
                    33,
                    REPORT_FACT_COLOR,
                ),
            ],
        ),
    ];
    let spec = ProtocolCartoonSpec {
        id: format!(
            "quikchange:{}:{}:{}",
            report.template_seq_id, report.position_0based, report.expected_sequence_sha256
        ),
        title: "QuikChange-style plasmid SNP mutagenesis".into(),
        summary: format!(
            "Engine report facts only. Parent {} · SNP locus {} {}>{}. Cartoon rendering, scrolling and hit-testing are read-only.",
            report.template_seq_id,
            report.position_0based + 1,
            report.reference_base,
            report.desired_base,
        ),
        events: vec![
            ProtocolCartoonEvent {
                id: "parent".into(),
                title: "Parent circular construct".into(),
                caption: format!(
                    "Stored sequence '{}'; explicit forward-sequence SNP locus {}.",
                    report.template_seq_id,
                    report.position_0based + 1
                ),
                action: ProtocolCartoonAction::Context,
                molecules: vec![molecule(
                    "parent_construct",
                    format!("Parent: {}", report.template_seq_id),
                    DnaTopologyCartoon::Circular,
                    vec![
                        feature("parent_backbone", "parent backbone", 95, DNA_COLOR),
                        feature(
                            "snp_locus",
                            format!("SNP {}>{}", report.reference_base, report.desired_base),
                            5,
                            EDIT_COLOR,
                        ),
                    ],
                )],
            },
            ProtocolCartoonEvent {
                id: "primers".into(),
                title: "Overlapping mutagenic primers".into(),
                caption: marker_caption.map_or_else(
                    || format!("{primer_label}. {cds_summary}."),
                    |proof| format!("{primer_label}. {proof} {cds_summary}."),
                ),
                action: ProtocolCartoonAction::Anneal,
                molecules: vec![molecule(
                    "overlapping_primers",
                    "Template excerpt + primers",
                    DnaTopologyCartoon::Linear,
                    primer_features,
                )],
            },
            ProtocolCartoonEvent {
                id: "nicked_intermediate".into(),
                title: "Predicted nicked circular extension product".into(),
                caption: format!(
                    "{}. Each nick is the junction where plasmid-length extension returns to the 5′ end of its incorporated primer. Never a verified covalently closed clone.",
                    report.predicted_pcr_product_form
                ),
                action: ProtocolCartoonAction::Extend,
                molecules: vec![molecule(
                    "predicted_nicked_circle",
                    "Primer origins + yellow extension",
                    DnaTopologyCartoon::Circular,
                    vec![
                        incorporated_primer_left,
                        incorporated_primer_edit,
                        incorporated_primer_right,
                        synthesized_extension,
                    ],
                )],
            },
            ProtocolCartoonEvent {
                id: "verification".into(),
                title: "Conditional parent removal and verification".into(),
                caption: format!(
                    "Why DpnI: green methylated parent may be fragmented; yellow fresh DNA is predicted unmethylated. Standard primers: no prephosphorylation assumed; no kinase or in-vitro ligation. Transform for cellular nick repair. Applicability: {applicability}. {diagnostic_summary_visible} Sequencing required. {warning_summary}",
                ),
                action: ProtocolCartoonAction::Custom {
                    label: "Remove parent, screen and verify".into(),
                },
                molecules: verification_molecules,
            },
        ],
    };
    let (svg, regions) = render_cartoon_with_regions(&spec, &[]);
    let operation_identity = spec.id.clone();
    let mut hits = Vec::new();
    for region in regions {
        let Some((suffix, path)) = report_path(
            &region.event_id,
            region.molecule_id.as_deref(),
            region.feature_id.as_deref(),
            region.strand,
        ) else {
            continue;
        };
        let target = match suffix {
            "parent" => QuikChangeCartoonTarget::Sequence {
                seq_id: report.template_seq_id.clone(),
            },
            "output" if report.output_seq_id.is_some() => QuikChangeCartoonTarget::Sequence {
                seq_id: report.output_seq_id.clone().unwrap(),
            },
            _ => QuikChangeCartoonTarget::ReportField { path: path.into() },
        };
        hits.push(QuikChangeCartoonHit {
            semantic_id: format!("{operation_identity}:{suffix}"),
            label: region.label,
            bounds: region.bounds,
            target,
        });
    }
    if !hits.iter().any(|hit| hit.semantic_id.ends_with(":snp")) {
        if let Some(parent) = hits.iter().find(|hit| hit.semantic_id.ends_with(":parent")) {
            let [x, y, width, height] = parent.bounds;
            hits.push(QuikChangeCartoonHit {
                semantic_id: format!("{operation_identity}:snp"),
                label: format!(
                    "SNP locus {} {}>{}",
                    report.position_0based + 1,
                    report.reference_base,
                    report.desired_base
                ),
                bounds: [x + width * 0.72, y + height * 0.18, 18.0, 18.0],
                target: QuikChangeCartoonTarget::ReportField {
                    path: "position_0based".into(),
                },
            });
        }
    }
    QuikChangeCartoonProjection {
        schema: QUIKCHANGE_CARTOON_SCHEMA.into(),
        operation_identity,
        spec,
        svg,
        hits,
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::dna_sequence::DNAsequence;
    use crate::engine::{
        Engine, GentleEngine, Operation, ProjectState, SiteDirectedMutagenesisConstraints,
        SynonymousScreeningMarkerPolicy, SynonymousScreeningMarkerSelection,
    };

    fn engine_with_plasmid(id: &str, sequence: &str) -> GentleEngine {
        let mut dna = DNAsequence::from_sequence(sequence).unwrap();
        dna.set_circular(true);
        let mut state = ProjectState::default();
        state.sequences.insert(id.into(), dna);
        GentleEngine::from_state(state)
    }

    fn vkorc1_reporter_projection() -> QuikChangeCartoonProjection {
        let mut records =
            DNAsequence::from_genbank_file("docs/figures/vkorc1_rs9923231_luciferase_construct.gb")
                .expect("load the retained illustrative VKORC1 reporter construct");
        assert_eq!(records.len(), 1);
        let dna = records.remove(0);
        assert!(dna.is_circular());

        let mut state = ProjectState::default();
        state
            .sequences
            .insert("vkorc1_rs9923231_reporter".into(), dna);
        let engine = GentleEngine::from_state(state);
        let constraints = SiteDirectedMutagenesisConstraints {
            min_primer_length_bp: 25,
            max_primer_length_bp: 35,
            candidate_limit: 3,
            ..Default::default()
        };
        let (report, _) = engine
            .preview_quikchange_style_plasmid_mutagenesis(
                "vkorc1_rs9923231_reporter",
                419,
                'T',
                &constraints,
                &[],
            )
            .expect("preview the illustrative rs9923231 allele substitution");
        assert_eq!(report.reference_base, 'C');
        assert_eq!(report.desired_base, 'T');
        project_quikchange_cartoon(&report)
    }

    fn snapshot(engine: &GentleEngine) -> (serde_json::Value, u64, usize, usize) {
        (
            serde_json::to_value(engine.state()).unwrap(),
            engine.mutation_revision(),
            engine.undo_available(),
            engine.redo_available(),
        )
    }

    #[test]
    fn vkorc1_reporter_mechanism_snapshot_is_process_cartoon_with_explicit_topologies() {
        let projection = vkorc1_reporter_projection();
        let expected = include_str!(
            "../tests/snapshots/quikchange_cartoon/vkorc1_rs9923231_reporter_mechanism.svg"
        );
        assert_eq!(format!("{}\n", projection.svg), expected);

        assert_eq!(projection.spec.events.len(), 4);
        assert!(projection.spec.events.iter().any(|event| {
            event
                .molecules
                .iter()
                .any(|molecule| molecule.topology == DnaTopologyCartoon::Linear)
        }));
        assert!(projection.spec.events.iter().any(|event| {
            event
                .molecules
                .iter()
                .any(|molecule| molecule.topology == DnaTopologyCartoon::Circular)
        }));
        assert_eq!(
            projection.spec.events[0].action,
            ProtocolCartoonAction::Context
        );
        assert_eq!(
            projection.spec.events[1].action,
            ProtocolCartoonAction::Anneal
        );
        assert_eq!(
            projection.spec.events[2].action,
            ProtocolCartoonAction::Extend
        );
        assert!(projection.svg.contains("data-topology=\"linear\""));
        assert!(projection.svg.contains("data-topology=\"circular\""));
        assert!(
            projection
                .svg
                .contains("data-complementary-primer-pair=\"true\"")
        );
        assert!(projection.svg.contains("data-primer-role=\"forward\""));
        assert!(projection.svg.contains("data-primer-role=\"reverse\""));
        assert!(projection
            .svg
            .contains("data-primer-placement=\"outside-template-duplex\""));
        assert!(
            projection
                .svg
                .contains("data-template-context=\"local-excerpt\"")
        );
        assert_eq!(
            projection
                .svg
                .matches("data-parent-template-strand=")
                .count(),
            2
        );
        assert_eq!(
            projection
                .svg
                .matches("data-aligned-primer-edit=\"true\"")
                .count(),
            2
        );
        assert_eq!(projection.svg.matches("data-overlap-x=").count(), 1);
        assert_eq!(projection.svg.matches("data-overlap-width=").count(), 1);
        assert_eq!(
            projection.svg.matches("data-strand-nick=\"top\"").count(),
            6
        );
        assert_eq!(
            projection
                .svg
                .matches("data-strand-nick=\"bottom\"")
                .count(),
            6
        );
        assert!(projection.svg.contains("#d8b63f"));
        assert!(projection.svg.contains("#4b7f52"));
        assert!(
            projection
                .svg
                .contains("DpnI-fragmented parent")
        );
        assert!(
            projection
                .svg
                .contains("Fresh product retained")
        );
        assert!(projection.svg.contains("Checks (not DNA)"));
        let extension_product = &projection.spec.events[2].molecules[0];
        let top_junction = extension_product
            .features
            .iter()
            .find(|feature| feature.id == "incorporated_primer_right")
            .unwrap();
        let bottom_junction = extension_product
            .features
            .iter()
            .find(|feature| feature.id == "synthesized_extension")
            .unwrap();
        assert!(top_junction.top_nick_after);
        assert!(!top_junction.bottom_nick_after);
        assert!(!bottom_junction.top_nick_after);
        assert!(bottom_junction.bottom_nick_after);
        assert!(projection.spec.events[2]
            .caption
            .contains("returns to the 5′ end of its incorporated primer"));
        let protocol_caption = &projection.spec.events[3].caption;
        assert!(protocol_caption.contains("no prephosphorylation assumed"));
        assert!(protocol_caption.contains("no kinase"));
        assert!(protocol_caption.contains("no kinase or in-vitro ligation"));
        assert!(protocol_caption.contains("Transform for cellular nick repair"));
    }

    #[cfg(feature = "snapshot-tests")]
    #[test]
    #[ignore = "writes the reviewed VKORC1 QuikChange mechanism SVG snapshot"]
    fn write_vkorc1_reporter_mechanism_snapshot() {
        let projection = vkorc1_reporter_projection();
        let path = std::path::Path::new(
            "tests/snapshots/quikchange_cartoon/vkorc1_rs9923231_reporter_mechanism.svg",
        );
        std::fs::create_dir_all(path.parent().unwrap()).unwrap();
        std::fs::write(path, format!("{}\n", projection.svg)).unwrap();
    }

    #[test]
    fn snp_only_projection_preserves_report_facts_dpni_boundary_and_specific_hits() {
        let engine = engine_with_plasmid("parent", "AAAAGAATTTAAAACCCCGGGG");
        let constraints = SiteDirectedMutagenesisConstraints {
            min_primer_length_bp: 9,
            max_primer_length_bp: 9,
            ..Default::default()
        };
        let before = snapshot(&engine);
        let (report, _) = engine
            .preview_quikchange_style_plasmid_mutagenesis(
                "parent",
                9,
                'C',
                &constraints,
                &["EcoRI".into()],
            )
            .unwrap();
        let projection = project_quikchange_cartoon(&report);
        if let Some(path) = std::env::var_os("GENTLE_QUIKCHANGE_CARTOON_SVG") {
            std::fs::write(path, &projection.svg).unwrap();
        }
        assert_eq!(snapshot(&engine), before);
        for semantic in [
            "data-event-id=\"parent\"",
            "data-feature-id=\"forward_primer_report\"",
            "data-feature-id=\"reverse_primer_report\"",
            "data-event-id=\"nicked_intermediate\"",
            "data-feature-id=\"dpni_conditional_note\"",
            "data-feature-id=\"diagnostic_screen\"",
            "data-feature-id=\"sequencing_required\"",
            "data-feature-id=\"warnings_nonclaims\"",
        ] {
            assert!(projection.svg.contains(semantic), "missing {semantic:?}");
        }
        let all_captions = projection
            .spec
            .events
            .iter()
            .map(|event| event.caption.as_str())
            .collect::<Vec<_>>()
            .join(" ");
        for text in [
            "Never a verified covalently closed clone",
            "Why DpnI:",
            "Applicability: unknown (default)",
            "EcoRI",
            "Sequencing required",
            "Warnings:",
            "Nonclaims:",
            "no prephosphorylation assumed",
            "no kinase",
            "no kinase or in-vitro ligation",
            "Transform for cellular nick repair",
        ] {
            assert!(all_captions.contains(text), "missing {text:?}");
        }
        assert!(
            projection.spec.events[3].molecules[0].features[0]
                .label
                .contains("methylated or hemimethylated")
        );
        assert!(
            !projection.svg.contains("DpnI ("),
            "DpnI must not be a diagnostic digest row"
        );
        let parent = projection
            .hits
            .iter()
            .find(|hit| hit.semantic_id.ends_with(":parent"))
            .unwrap();
        assert_eq!(
            parent.target,
            QuikChangeCartoonTarget::Sequence {
                seq_id: "parent".into()
            }
        );
        let snp = projection
            .hits
            .iter()
            .find(|hit| hit.semantic_id.ends_with(":snp"))
            .unwrap();
        assert_eq!(
            snp.target,
            QuikChangeCartoonTarget::ReportField {
                path: "position_0based".into()
            }
        );
        for suffix in [
            "forward-primer",
            "reverse-primer",
            "snp-edit",
            "dpni",
            "diagnostic",
            "sequencing",
            "warnings",
        ] {
            let hit = projection
                .hits
                .iter()
                .find(|hit| hit.semantic_id.ends_with(&format!(":{suffix}")))
                .unwrap();
            assert!(
                matches!(hit.target, QuikChangeCartoonTarget::ReportField { .. }),
                "{suffix}"
            );
        }
    }

    #[test]
    fn selected_marker_projection_includes_codon_proof_combined_primers_and_digest_patterns() {
        let sequence = "GAGTTCAAACCCGAATTC";
        let mut engine = engine_with_plasmid("parent", sequence);
        engine
            .state_mut()
            .sequences
            .get_mut("parent")
            .unwrap()
            .features_mut()
            .push(gb_io::seq::Feature {
                kind: "CDS".into(),
                location: gb_io::seq::Location::simple_range(0, sequence.len() as i64),
                qualifiers: vec![("label".into(), Some("marker_cds".into()))],
            });
        let constraints = SiteDirectedMutagenesisConstraints {
            min_primer_length_bp: 9,
            max_primer_length_bp: sequence.len(),
            candidate_limit: 5,
            ..Default::default()
        };
        let policy = SynonymousScreeningMarkerPolicy {
            enabled: true,
            enzyme_names: vec!["EcoRI".into()],
            max_distance_from_snp_bp: 8,
            max_candidates: 20,
        };
        let (plan, _) = engine
            .preview_quikchange_style_plasmid_mutagenesis_with_marker(
                "parent",
                6,
                'G',
                &constraints,
                &[],
                &policy,
                None,
            )
            .unwrap();
        let candidate = plan
            .synonymous_screening_marker_plan
            .as_ref()
            .unwrap()
            .candidates
            .iter()
            .find(|row| row.position_0based == 2 && row.desired_base == 'A')
            .unwrap();
        let selection = SynonymousScreeningMarkerSelection {
            position_0based: candidate.position_0based,
            desired_base: candidate.desired_base,
            enzyme_name: candidate.enzyme.clone(),
        };
        let before = snapshot(&engine);
        let (report, _) = engine
            .preview_quikchange_style_plasmid_mutagenesis_with_marker(
                "parent",
                6,
                'G',
                &constraints,
                &["EcoRI".into()],
                &policy,
                Some(&selection),
            )
            .unwrap();
        let projection = project_quikchange_cartoon(&report);
        assert_eq!(snapshot(&engine), before);
        assert!(
            projection
                .svg
                .contains("data-feature-id=\"synonymous_marker_edit\"")
        );
        let captions = projection
            .spec
            .events
            .iter()
            .map(|event| event.caption.as_str())
            .collect::<Vec<_>>()
            .join(" ");
        for text in [
            "Distinct synonymous marker",
            "GAG→GAA",
            "amino acid E unchanged",
            "parent / SNP-only / SNP+marker = 1 / 1 / 2",
            "predicted fragments",
        ] {
            assert!(captions.contains(text), "missing {text:?}");
        }
        assert!(
            projection
                .hits
                .iter()
                .any(|hit| hit.semantic_id.ends_with(":marker-edit")
                    && hit.target
                        == QuikChangeCartoonTarget::ReportField {
                            path: "selected_synonymous_screening_marker".into()
                        })
        );
        assert!(
            report
                .candidates
                .iter()
                .all(|pair| pair.mutation_offsets_0based.len() == 2)
        );
    }

    #[test]
    fn origin_crossing_and_reverse_strand_cds_are_projected_without_reinterpretation() {
        let origin = engine_with_plasmid("origin", "AACCGGTTAACCGGTT");
        let constraints = SiteDirectedMutagenesisConstraints {
            min_primer_length_bp: 9,
            max_primer_length_bp: 9,
            ..Default::default()
        };
        let (origin_report, _) = origin
            .preview_quikchange_style_plasmid_mutagenesis("origin", 0, 'T', &constraints, &[])
            .unwrap();
        let origin_projection = project_quikchange_cartoon(&origin_report);
        assert!(origin_projection.svg.contains("SNP locus 1 A&gt;T"));
        assert!(
            origin_projection.spec.events[1].molecules[0].features[0]
                .label
                .contains(&origin_report.candidates[0].forward_sequence_5_to_3)
        );

        let mut reverse = engine_with_plasmid("reverse", "CCCCCCCCCCTTTCATCCCC");
        reverse
            .state_mut()
            .sequences
            .get_mut("reverse")
            .unwrap()
            .features_mut()
            .push(gb_io::seq::Feature {
                kind: "CDS".into(),
                location: gb_io::seq::Location::Complement(Box::new(
                    gb_io::seq::Location::simple_range(10, 16),
                )),
                qualifiers: vec![("label".into(), Some("reverse_cds".into()))],
            });
        let before = snapshot(&reverse);
        let (reverse_report, _) = reverse
            .preview_quikchange_style_plasmid_mutagenesis("reverse", 11, 'G', &constraints, &[])
            .unwrap();
        let projection = project_quikchange_cartoon(&reverse_report);
        assert_eq!(snapshot(&reverse), before);
        assert!(
            projection.spec.events[1]
                .caption
                .contains("reverse_cds reverse strand codon")
        );
        assert!(projection.spec.events[1].caption.contains("AAA→ACA"));
    }

    #[test]
    fn applied_output_navigation_and_projection_remain_read_only_and_stable() {
        let mut engine = engine_with_plasmid("parent", "AACCGGTT".repeat(10).as_str());
        let constraints = SiteDirectedMutagenesisConstraints {
            min_primer_length_bp: 25,
            max_primer_length_bp: 25,
            candidate_limit: 1,
            ..Default::default()
        };
        let result = engine
            .apply(Operation::QuikChangeStylePlasmidMutagenesis {
                template: "parent".into(),
                expected_template_sha256: None,
                position_0based: 0,
                desired_base: 'T',
                constraints,
                diagnostic_enzyme_names: vec![],
                synonymous_screening_marker_policy: SynonymousScreeningMarkerPolicy::default(),
                selected_synonymous_screening_marker: None,
                output_id: Some("corrected".into()),
            })
            .unwrap();
        let report = result.site_directed_mutagenesis.as_deref().unwrap();
        let before = snapshot(&engine);
        let first = project_quikchange_cartoon(report);
        let second = project_quikchange_cartoon(report);
        assert_eq!(first, second);
        assert_eq!(snapshot(&engine), before);
        let output = first
            .hits
            .iter()
            .find(|hit| hit.semantic_id.ends_with(":output"))
            .unwrap();
        assert_eq!(
            output.target,
            QuikChangeCartoonTarget::Sequence {
                seq_id: "corrected".into()
            }
        );
        assert!(
            first
                .operation_identity
                .contains(&report.expected_sequence_sha256)
        );
    }
}
