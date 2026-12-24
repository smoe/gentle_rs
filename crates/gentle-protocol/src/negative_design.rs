//! Portable, read-only negative-design screening requests and receipts.
//!
//! A no-hit result is bounded to exact candidate bytes, catalogs and thresholds.
//! It never establishes biological neutrality or absence of unmodelled activity.

use serde::{Deserialize, Serialize};

pub const REQUEST_SCHEMA: &str = "gentle.negative_design_preview_request.v1";
pub const REPORT_SCHEMA: &str = "gentle.negative_design_preview_report.v1";
pub const CATALOG_CONTENT_SCHEMA: &str = "gentle.negative_design_catalog_content.v1";

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum NegativeDesignTopology {
    #[default]
    Linear,
    Circular,
}

#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(tag = "kind", rename_all = "snake_case", deny_unknown_fields)]
pub enum NegativeDesignTarget {
    InlineSequence {
        sequence_text: String,
        #[serde(default)]
        topology: NegativeDesignTopology,
        #[serde(default, skip_serializing_if = "Option::is_none")]
        id_hint: Option<String>,
    },
    LoadedSequence {
        seq_id: String,
        #[serde(default, skip_serializing_if = "Option::is_none")]
        span_start_0based: Option<usize>,
        #[serde(default, skip_serializing_if = "Option::is_none")]
        span_end_0based_exclusive: Option<usize>,
    },
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum NegativeDesignCatalogKind {
    ExactIupacMotifs,
    RestrictionSites,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum NegativeDesignStrand {
    Forward,
    Reverse,
    Both,
}

#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct NegativeDesignMotif {
    pub id: String,
    pub label: String,
    pub pattern_iupac: String,
    pub strand: NegativeDesignStrand,
}

/// `content_sha256` binds the canonical JSON projection containing schema, id,
/// version, kind and motifs. It is verified before candidate scanning.
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct NegativeDesignCatalogBinding {
    pub catalog_id: String,
    pub version: String,
    pub kind: NegativeDesignCatalogKind,
    pub content_sha256: String,
    pub motifs: Vec<NegativeDesignMotif>,
}

#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct NegativeDesignGcBounds {
    /// Inclusive integer basis points in 0..=10000.
    pub min_basis_points: u16,
    /// Inclusive integer basis points in 0..=10000.
    pub max_basis_points: u16,
}

#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct NegativeDesignTandemRepeatRule {
    /// Inspect repeat units from 2 bp through this inclusive bound.
    pub max_unit_bp: usize,
    /// Report a finding when at least this many consecutive copies occur.
    pub min_copies: usize,
}

#[derive(Clone, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
#[serde(default, deny_unknown_fields)]
pub struct NegativeDesignRules {
    /// Report maximal runs longer than this bound. `None` means not assessed.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub max_homopolymer_bp: Option<usize>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub tandem_repeat: Option<NegativeDesignTandemRepeatRule>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub gc_content: Option<NegativeDesignGcBounds>,
}

#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct NegativeDesignPolicy {
    pub policy_id: String,
    #[serde(default)]
    pub catalogs: Vec<NegativeDesignCatalogBinding>,
    #[serde(default)]
    pub rules: NegativeDesignRules,
    pub max_reported_findings: usize,
}

#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct NegativeDesignPreviewRequest {
    pub schema: String,
    pub target: NegativeDesignTarget,
    pub policy: NegativeDesignPolicy,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum NegativeDesignStatus {
    NoHitsInBoundScreens,
    FindingsDetected,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum NegativeDesignCartoonStatus {
    Unresolved,
    CandidateNotScreened,
    ScreenedNoHitsInBoundScreens,
    ScreenedFindingsDetected,
}

/// Project only exact report evidence into a cartoon status. A missing or stale
/// receipt never upgrades a fixed candidate to screened.
pub fn project_negative_design_cartoon_status(
    candidate_sha256: Option<&str>,
    report: Option<&NegativeDesignPreviewReport>,
) -> NegativeDesignCartoonStatus {
    let Some(candidate_sha256) = candidate_sha256.filter(|value| !value.is_empty()) else {
        return NegativeDesignCartoonStatus::Unresolved;
    };
    let Some(report) = report.filter(|report| report.candidate_sha256 == candidate_sha256) else {
        return NegativeDesignCartoonStatus::CandidateNotScreened;
    };
    match report.status {
        NegativeDesignStatus::NoHitsInBoundScreens => {
            NegativeDesignCartoonStatus::ScreenedNoHitsInBoundScreens
        }
        NegativeDesignStatus::FindingsDetected => {
            NegativeDesignCartoonStatus::ScreenedFindingsDetected
        }
    }
}

#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct NegativeDesignCatalogReceipt {
    pub catalog_id: String,
    pub version: String,
    pub kind: NegativeDesignCatalogKind,
    pub content_sha256: String,
    pub motif_count: usize,
}

#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct NegativeDesignMotifFinding {
    pub catalog_id: String,
    pub motif_id: String,
    pub motif_label: String,
    pub pattern_iupac: String,
    pub strand: NegativeDesignStrand,
    pub start_0based: usize,
    pub end_0based_exclusive_unwrapped: usize,
    pub wraps_origin: bool,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum NegativeDesignRuleKind {
    Homopolymer,
    TandemRepeat,
    GcContent,
}

#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct NegativeDesignRuleFinding {
    pub kind: NegativeDesignRuleKind,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub start_0based: Option<usize>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub length_bp: Option<usize>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub repeat_unit: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub copies: Option<usize>,
    pub wraps_origin: bool,
    pub detail: String,
}

#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct NegativeDesignGcAssessment {
    pub gc_bases: usize,
    pub total_bases: usize,
    pub gc_basis_points: u16,
    pub bounds: NegativeDesignGcBounds,
    pub satisfies_bounds: bool,
}

/// Complete scan receipt. Finding vectors may be capped, but total counts are
/// retained and scanning itself is never stopped by the report cap.
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct NegativeDesignPreviewReport {
    pub schema: String,
    pub request: NegativeDesignPreviewRequest,
    pub candidate_id: String,
    pub candidate_sha256: String,
    pub candidate_length_bp: usize,
    pub topology: NegativeDesignTopology,
    pub policy_sha256: String,
    pub catalogs: Vec<NegativeDesignCatalogReceipt>,
    pub status: NegativeDesignStatus,
    pub scan_complete: bool,
    pub no_hits_in_bound_screens: bool,
    pub evaluated_motif_windows: u64,
    pub total_motif_finding_count: usize,
    pub total_rule_finding_count: usize,
    pub reported_findings_truncated: bool,
    pub motif_findings: Vec<NegativeDesignMotifFinding>,
    pub rule_findings: Vec<NegativeDesignRuleFinding>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub gc_assessment: Option<NegativeDesignGcAssessment>,
    pub nonclaims: Vec<String>,
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn request_rejects_unknown_fields_and_defaults_optional_rules() {
        let raw = r#"{"schema":"gentle.negative_design_preview_request.v1","target":{"kind":"inline_sequence","sequence_text":"ACGT"},"policy":{"policy_id":"p","catalogs":[],"rules":{},"max_reported_findings":10}}"#;
        let request: NegativeDesignPreviewRequest = serde_json::from_str(raw).unwrap();
        assert_eq!(
            request.target,
            NegativeDesignTarget::InlineSequence {
                sequence_text: "ACGT".into(),
                topology: NegativeDesignTopology::Linear,
                id_hint: None
            }
        );
        assert_eq!(request.policy.rules, NegativeDesignRules::default());
        let unknown = raw.replace(
            "\"max_reported_findings\":10",
            "\"max_reported_findings\":10,\"surprise\":true",
        );
        assert!(serde_json::from_str::<NegativeDesignPreviewRequest>(&unknown).is_err());
    }

    #[test]
    fn cartoon_status_requires_an_exact_candidate_receipt_binding() {
        assert_eq!(
            project_negative_design_cartoon_status(None, None),
            NegativeDesignCartoonStatus::Unresolved
        );
        assert_eq!(
            project_negative_design_cartoon_status(Some("sha256:candidate"), None),
            NegativeDesignCartoonStatus::CandidateNotScreened
        );
        let request: NegativeDesignPreviewRequest = serde_json::from_str(
            r#"{"schema":"gentle.negative_design_preview_request.v1","target":{"kind":"inline_sequence","sequence_text":"ACGT"},"policy":{"policy_id":"p","catalogs":[],"rules":{"max_homopolymer_bp":8},"max_reported_findings":10}}"#,
        )
        .unwrap();
        let report = NegativeDesignPreviewReport {
            schema: REPORT_SCHEMA.into(),
            request,
            candidate_id: "candidate".into(),
            candidate_sha256: "sha256:candidate".into(),
            candidate_length_bp: 4,
            topology: NegativeDesignTopology::Linear,
            policy_sha256: "sha256:policy".into(),
            catalogs: vec![],
            status: NegativeDesignStatus::NoHitsInBoundScreens,
            scan_complete: true,
            no_hits_in_bound_screens: true,
            evaluated_motif_windows: 0,
            total_motif_finding_count: 0,
            total_rule_finding_count: 0,
            reported_findings_truncated: false,
            motif_findings: vec![],
            rule_findings: vec![],
            gc_assessment: None,
            nonclaims: vec![],
        };
        assert_eq!(
            project_negative_design_cartoon_status(Some("sha256:other"), Some(&report)),
            NegativeDesignCartoonStatus::CandidateNotScreened
        );
        assert_eq!(
            project_negative_design_cartoon_status(Some("sha256:candidate"), Some(&report)),
            NegativeDesignCartoonStatus::ScreenedNoHitsInBoundScreens
        );
    }
}
