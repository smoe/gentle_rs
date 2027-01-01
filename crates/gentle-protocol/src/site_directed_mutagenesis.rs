//! Portable plasmid SNP report records, independent of engine execution.

use serde::{Deserialize, Serialize};

/// Identifies the existing request contract, not an additional JSON field.
pub const REQUEST_SCHEMA: &str = "gentle.quikchange_style_plasmid_mutagenesis_request.v1";
pub const SITE_DIRECTED_MUTAGENESIS_REPORT_SCHEMA: &str =
    "gentle.quikchange_style_plasmid_mutagenesis_report.v1";

/// List-local metadata carried in existing v1 warnings or limitations. Legacy
/// reports without the notice do not establish that the list was complete.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum CandidateListDisclosure {
    NotReported,
    Truncated,
}

impl CandidateListDisclosure {
    const CODE: &'static str = "candidate_list_truncated:";

    /// Record actual omissions, not merely a list whose length equals its cap.
    #[must_use]
    pub fn truncate<T>(rows: &mut Vec<T>, limit: usize) -> Self {
        if rows.len() <= limit {
            return Self::NotReported;
        }
        rows.truncate(limit);
        Self::Truncated
    }

    pub fn from_notices(notices: &[String]) -> Self {
        if notices.iter().any(|text| text.starts_with(Self::CODE)) {
            Self::Truncated
        } else {
            Self::NotReported
        }
    }

    /// Replace only this list's disclosure when the displayed rows change.
    pub fn write_to(self, notices: &mut Vec<String>) {
        notices.retain(|text| !text.starts_with(Self::CODE));
        if self == Self::Truncated {
            notices.push(format!(
                "{} Additional rows were omitted. The reporting limit is not evidence that no other solution exists.",
                Self::CODE
            ));
        }
    }
}

#[derive(Clone, Debug, Serialize, Deserialize, PartialEq)]
#[serde(default, deny_unknown_fields)]
pub struct SiteDirectedMutagenesisConstraints {
    pub min_primer_length_bp: usize,
    pub max_primer_length_bp: usize,
    pub target_tm_c: f64,
    pub min_gc_fraction: f64,
    pub max_gc_fraction: f64,
    pub candidate_limit: usize,
}

impl Default for SiteDirectedMutagenesisConstraints {
    fn default() -> Self {
        Self {
            min_primer_length_bp: 25,
            max_primer_length_bp: 45,
            target_tm_c: 78.0,
            min_gc_fraction: 0.30,
            max_gc_fraction: 0.70,
            candidate_limit: 5,
        }
    }
}

#[derive(Clone, Debug, Serialize, Deserialize, PartialEq)]
#[serde(deny_unknown_fields)]
pub struct MutagenicPrimerPair {
    pub rank: usize,
    pub forward_sequence_5_to_3: String,
    pub reverse_sequence_5_to_3: String,
    pub length_bp: usize,
    pub mutation_offset_0based: usize,
    /// All edited positions within the forward primer. Legacy SNP-only reports
    /// may omit this additive field and use mutation_offset_0based.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub mutation_offsets_0based: Vec<usize>,
    pub tm_c: f64,
    pub gc_fraction: f64,
    pub score: f64,
    pub warnings: Vec<String>,
}

#[derive(Clone, Debug, Serialize, Deserialize, PartialEq, Eq)]
#[serde(default, deny_unknown_fields)]
pub struct SynonymousScreeningMarkerPolicy {
    pub enabled: bool,
    pub enzyme_names: Vec<String>,
    pub max_distance_from_snp_bp: usize,
    pub max_candidates: usize,
}

impl Default for SynonymousScreeningMarkerPolicy {
    fn default() -> Self {
        Self {
            enabled: false,
            enzyme_names: vec![],
            max_distance_from_snp_bp: 20,
            max_candidates: 12,
        }
    }
}

#[derive(Clone, Debug, Serialize, Deserialize, PartialEq, Eq)]
#[serde(deny_unknown_fields)]
pub struct SynonymousScreeningMarkerSelection {
    pub position_0based: usize,
    pub desired_base: char,
    pub enzyme_name: String,
}

#[derive(Clone, Debug, Serialize, Deserialize, PartialEq)]
#[serde(deny_unknown_fields)]
pub struct SynonymousScreeningMarkerCandidate {
    pub rank: usize,
    pub position_0based: usize,
    pub reference_base: char,
    pub desired_base: char,
    pub distance_from_snp_bp: usize,
    pub feature_label: String,
    pub strand: String,
    pub codon_number_1based: usize,
    pub snp_only_codon: String,
    pub snp_plus_marker_codon: String,
    pub amino_acid: String,
    pub synonymous_proof: String,
    pub enzyme: String,
    pub recognition_sequence: String,
    pub change: String,
    pub parent_site_count: usize,
    pub snp_only_site_count: usize,
    pub combined_site_count: usize,
    pub parent_fragment_lengths_bp: Vec<usize>,
    pub snp_only_fragment_lengths_bp: Vec<usize>,
    pub combined_fragment_lengths_bp: Vec<usize>,
    pub practically_distinguishable: bool,
    pub motif_contains_ambiguity: bool,
    pub score: i64,
    pub ranking_basis: Vec<String>,
    pub warnings: Vec<String>,
    pub combined_primer_candidates: Vec<MutagenicPrimerPair>,
    pub expected_sequence_sha256: String,
}

#[derive(Clone, Debug, Serialize, Deserialize, PartialEq)]
#[serde(deny_unknown_fields)]
pub struct SynonymousScreeningMarkerPlan {
    pub schema: String,
    pub status: String,
    pub cds_context: String,
    pub genetic_code: Option<usize>,
    pub enzyme_names_scanned: Vec<String>,
    pub max_distance_from_snp_bp: usize,
    pub max_candidates: usize,
    pub candidates: Vec<SynonymousScreeningMarkerCandidate>,
    pub limitations: Vec<String>,
}

#[derive(Clone, Debug, Serialize, Deserialize, PartialEq, Eq)]
#[serde(deny_unknown_fields)]
pub struct CdsSubstitutionConsequence {
    pub feature_label: String,
    pub strand: String,
    pub codon_number_1based: usize,
    pub reference_codon: String,
    pub alternate_codon: String,
    pub reference_amino_acid: String,
    pub alternate_amino_acid: String,
    /// New rows use Sequence Ontology terms. Preserve historical v1 spellings verbatim.
    pub consequence: String,
}

#[derive(Clone, Debug, Serialize, Deserialize, PartialEq, Eq)]
#[serde(deny_unknown_fields)]
pub struct DiagnosticRestrictionChange {
    pub enzyme: String,
    pub recognition_sequence: String,
    pub parent_site_count: usize,
    pub corrected_site_count: usize,
    pub interpretation: String,
}

#[derive(Clone, Copy, Debug, Default, Serialize, Deserialize, PartialEq, Eq)]
#[serde(rename_all = "snake_case")]
pub enum MethylationApplicability {
    Applicable,
    NotApplicable,
    #[default]
    Unknown,
}

#[derive(Clone, Debug, Serialize, Deserialize, PartialEq, Eq)]
#[serde(deny_unknown_fields)]
pub struct DpniParentTemplateRemovalPlan {
    pub explicit_step: bool,
    pub methylation_applicability: MethylationApplicability,
    pub applicability_basis: String,
    pub target: String,
    pub limitation: String,
}

#[derive(Clone, Debug, Serialize, Deserialize, PartialEq, Eq)]
#[serde(deny_unknown_fields)]
pub struct SequencingVerificationPlan {
    pub required: bool,
    pub statement: String,
}

#[derive(Clone, Debug, Serialize, Deserialize, PartialEq)]
#[serde(deny_unknown_fields)]
pub struct SiteDirectedMutagenesisReport {
    pub schema: String,
    pub workflow_style: String,
    pub template_seq_id: String,
    pub output_seq_id: Option<String>,
    pub position_0based: usize,
    pub reference_base: char,
    pub desired_base: char,
    pub topology: String,
    pub predicted_pcr_product_form: String,
    pub expected_sequence_sha256: String,
    pub primer_tm_model: String,
    pub candidates: Vec<MutagenicPrimerPair>,
    pub cds_consequences: Vec<CdsSubstitutionConsequence>,
    pub unresolved_cds_features: Vec<String>,
    pub dpni_parent_template_removal: DpniParentTemplateRemovalPlan,
    pub diagnostic_restriction_changes: Vec<DiagnosticRestrictionChange>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub synonymous_screening_marker_plan: Option<SynonymousScreeningMarkerPlan>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub selected_synonymous_screening_marker: Option<SynonymousScreeningMarkerSelection>,
    pub sequencing_verification: SequencingVerificationPlan,
    pub warnings: Vec<String>,
    pub nonclaims: Vec<String>,
}

#[cfg(test)]
mod tests {
    use super::*;
    use serde_json::json;

    #[test]
    fn candidate_list_discloses_only_actual_omissions() {
        use CandidateListDisclosure::{NotReported, Truncated};

        for (limit, expected) in [
            (0, Truncated),
            (2, Truncated),
            (3, NotReported),
            (4, NotReported),
        ] {
            let mut rows = vec![3, 1, 2];
            let notice = CandidateListDisclosure::truncate(&mut rows, limit);
            assert_eq!(notice, expected);
            assert_eq!(rows, [3, 1, 2][..limit.min(3)]);
            let mut messages = vec![];
            notice.write_to(&mut messages);
            assert_eq!(CandidateListDisclosure::from_notices(&messages), expected);
            if expected == Truncated {
                assert!(messages[0].starts_with("candidate_list_truncated:"));
                assert!(messages[0].contains("not evidence"));
            } else {
                assert!(messages.is_empty());
            }
        }
    }

    #[test]
    fn replacing_list_disclosure_does_not_transfer_unrelated_warnings() {
        let mut report = vec!["report warning".to_owned()];
        let child = vec![
            "child warning".to_owned(),
            "candidate_list_truncated: earlier wording".to_owned(),
        ];
        for _ in 0..2 {
            CandidateListDisclosure::from_notices(&child).write_to(&mut report);
        }
        assert_eq!(report.len(), 2);
        assert_eq!(report[0], "report warning");
        assert!(report[1].starts_with("candidate_list_truncated:"));
        CandidateListDisclosure::from_notices(&[]).write_to(&mut report);
        assert_eq!(report, ["report warning"]);
    }

    #[test]
    fn omitted_constraints_default_but_misspelled_keys_are_refused() {
        let empty: SiteDirectedMutagenesisConstraints = serde_json::from_str("{}").unwrap();
        assert_eq!(empty, SiteDirectedMutagenesisConstraints::default());

        let partial: SiteDirectedMutagenesisConstraints =
            serde_json::from_str(r#"{"candidate_limit":0}"#).unwrap();
        assert_eq!(
            partial,
            SiteDirectedMutagenesisConstraints {
                candidate_limit: 0,
                ..empty
            }
        );

        let error = serde_json::from_str::<SiteDirectedMutagenesisConstraints>(
            r#"{"candidate_limit":0,"max_gc_fraciton":0.95}"#,
        )
        .unwrap_err()
        .to_string();
        assert!(
            error.contains("unknown field") && error.contains("max_gc_fraciton"),
            "{error}"
        );
    }

    #[test]
    fn report_and_component_records_refuse_unknown_fields() {
        fn assert_strict<T: serde::de::DeserializeOwned + std::fmt::Debug>() {
            let error = serde_json::from_str::<T>(r#"{"unexpected_field":null}"#)
                .unwrap_err()
                .to_string();
            assert!(
                error.contains("unknown field") && error.contains("unexpected_field"),
                "{}: {error}",
                std::any::type_name::<T>()
            );
        }
        assert_strict::<SiteDirectedMutagenesisReport>();
        assert_strict::<MutagenicPrimerPair>();
        assert_strict::<SynonymousScreeningMarkerPolicy>();
        assert_strict::<SynonymousScreeningMarkerSelection>();
        assert_strict::<SynonymousScreeningMarkerCandidate>();
        assert_strict::<SynonymousScreeningMarkerPlan>();
        assert_strict::<CdsSubstitutionConsequence>();
        assert_strict::<DiagnosticRestrictionChange>();
        assert_strict::<DpniParentTemplateRemovalPlan>();
        assert_strict::<SequencingVerificationPlan>();
    }

    fn v1_report_wire() -> serde_json::Value {
        // Wire placeholders, deliberately not an executable request or sequence.
        json!({
            "schema": "gentle.quikchange_style_plasmid_mutagenesis_report.v1",
            "workflow_style": "", "template_seq_id": "", "output_seq_id": null,
            "position_0based": 0, "reference_base": "?", "desired_base": "?",
            "topology": "", "predicted_pcr_product_form": "",
            "expected_sequence_sha256": "", "primer_tm_model": "",
            "candidates": [{
                "rank": 0, "forward_sequence_5_to_3": "", "reverse_sequence_5_to_3": "",
                "length_bp": 0, "mutation_offset_0based": 0, "tm_c": 0.0,
                "gc_fraction": 0.0, "score": 0.0, "warnings": []
            }],
            "cds_consequences": [], "unresolved_cds_features": [],
            "dpni_parent_template_removal": {
                "explicit_step": false, "methylation_applicability": "unknown",
                "applicability_basis": "", "target": "", "limitation": ""
            },
            "diagnostic_restriction_changes": [],
            "sequencing_verification": {"required": false, "statement": ""},
            "warnings": [], "nonclaims": []
        })
    }

    #[test]
    fn v1_report_preserves_original_cds_consequence_spellings() {
        let mut wire = v1_report_wire();
        for term in [
            "missense",
            "synonymous",
            "missense_variant",
            "synonymous_variant",
            "stop_gained",
            "stop_lost",
            "stop_retained_variant",
            "start_lost",
        ] {
            wire["cds_consequences"] = json!([{
                "feature_label": "wire", "strand": "forward", "codon_number_1based": 1,
                "reference_codon": "", "alternate_codon": "",
                "reference_amino_acid": "", "alternate_amino_acid": "", "consequence": term
            }]);
            let report: SiteDirectedMutagenesisReport =
                serde_json::from_value(wire.clone()).unwrap();
            assert_eq!(report.cds_consequences[0].consequence, term);
            assert_eq!(serde_json::to_value(report).unwrap(), wire);
        }
    }

    #[test]
    fn v1_report_round_trips_with_and_without_optional_fields() {
        let mut wire = v1_report_wire();
        let check = |value: &serde_json::Value| {
            let report: SiteDirectedMutagenesisReport =
                serde_json::from_value(value.clone()).unwrap();
            assert_eq!(report.schema, SITE_DIRECTED_MUTAGENESIS_REPORT_SCHEMA);
            assert_eq!(&serde_json::to_value(report).unwrap(), value);
        };
        check(&wire);

        wire["candidates"][0]["mutation_offsets_0based"] = json!([0]);
        wire["synonymous_screening_marker_plan"] = json!({
            "schema": "", "status": "", "cds_context": "", "genetic_code": null,
            "enzyme_names_scanned": [], "max_distance_from_snp_bp": 0,
            "max_candidates": 0, "candidates": [], "limitations": []
        });
        wire["selected_synonymous_screening_marker"] = json!({
            "position_0based": 0, "desired_base": "?", "enzyme_name": ""
        });
        check(&wire);

        let mut report: SiteDirectedMutagenesisReport =
            serde_json::from_value(wire.clone()).unwrap();
        assert_eq!(
            CandidateListDisclosure::from_notices(&report.warnings),
            CandidateListDisclosure::NotReported
        );
        CandidateListDisclosure::Truncated.write_to(&mut report.warnings);
        let plan = report.synonymous_screening_marker_plan.as_mut().unwrap();
        CandidateListDisclosure::Truncated.write_to(&mut plan.limitations);
        let notice = &report.warnings[0];
        wire["warnings"] = json!([notice]);
        wire["synonymous_screening_marker_plan"]["limitations"] = json!([notice]);
        assert_eq!(serde_json::to_value(report).unwrap(), wire);
        check(&wire);
    }

    #[test]
    fn v1_nested_list_disclosure_stays_local_across_json_round_trip() {
        let mut wire = v1_report_wire();
        let row = &wire["candidates"][0];
        let mut extra_row = row.clone();
        extra_row["warnings"] = json!(["omitted row"]);
        let child = json!({
            "rank": 0, "position_0based": 0, "reference_base": "?", "desired_base": "?",
            "distance_from_snp_bp": 0, "feature_label": "", "strand": "",
            "codon_number_1based": 0, "snp_only_codon": "", "snp_plus_marker_codon": "",
            "amino_acid": "", "synonymous_proof": "", "enzyme": "", "recognition_sequence": "",
            "change": "", "parent_site_count": 0, "snp_only_site_count": 0,
            "combined_site_count": 0, "parent_fragment_lengths_bp": [],
            "snp_only_fragment_lengths_bp": [], "combined_fragment_lengths_bp": [],
            "practically_distinguishable": false, "motif_contains_ambiguity": false,
            "score": 0, "ranking_basis": [], "warnings": ["child warning"],
            "combined_primer_candidates": [row, extra_row], "expected_sequence_sha256": ""
        });
        wire["synonymous_screening_marker_plan"] = json!({
            "schema": "", "status": "", "cds_context": "", "genetic_code": null,
            "enzyme_names_scanned": [], "max_distance_from_snp_bp": 0,
            "max_candidates": 2, "candidates": [child, child], "limitations": ["plan note"]
        });
        let mut report: SiteDirectedMutagenesisReport =
            serde_json::from_value(wire.clone()).unwrap();
        let plan = report.synonymous_screening_marker_plan.as_mut().unwrap();
        let first = &mut plan.candidates[0];
        CandidateListDisclosure::truncate(&mut first.combined_primer_candidates, 1)
            .write_to(&mut first.warnings);

        let saved = serde_json::to_string(&report).unwrap();
        let reopened: SiteDirectedMutagenesisReport = serde_json::from_str(&saved).unwrap();
        let plan = reopened.synonymous_screening_marker_plan.as_ref().unwrap();
        let first = &plan.candidates[0];
        assert_eq!(
            CandidateListDisclosure::from_notices(&first.warnings),
            CandidateListDisclosure::Truncated
        );
        // Only the shortened list and its own notice may differ from the input.
        let retained = wire["candidates"].clone();
        let expected = &mut wire["synonymous_screening_marker_plan"]["candidates"][0];
        expected["combined_primer_candidates"] = retained;
        expected["warnings"] = json!(["child warning", first.warnings[1]]);
        assert_eq!(serde_json::to_value(reopened).unwrap(), wire);
    }
}
