//! Portable contracts for read-only, idealised duplex-end resection previews.
//!
//! Coordinates use the loaded forward strand as a zero-based, end-exclusive
//! reference axis.  The report describes one exact computational model; it
//! does not claim that a real exonuclease produces homogeneous endpoints.

use serde::{Deserialize, Serialize};
use std::collections::BTreeSet;

pub const FIVE_PRIME_RESECTION_PREVIEW_SCHEMA: &str = "gentle.five_prime_resection_preview.v1";

#[derive(Debug, Clone, Copy, Default, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum ResectionEndpointModel {
    /// Remove exactly the requested number of nucleotides from each 5′ end.
    /// This is an idealised sequence-geometry calculation, not an observed
    /// molecular endpoint distribution.
    #[default]
    ExactIdealised,
}

#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct FivePrimeResectionPreviewRequest {
    pub seq_id: String,
    pub left_5prime_resection_nt: usize,
    pub right_5prime_resection_nt: usize,
    #[serde(default)]
    pub endpoint_model: ResectionEndpointModel,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum DuplexStrand {
    /// Loaded/project sequence, rendered 5′→3′ from left to right.
    Forward,
    /// Complementary strand, rendered 3′→5′ from left to right.
    Reverse,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum DuplexTerminus {
    Left,
    Right,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum DuplexEndKind {
    Blunt,
    FivePrimeOverhang,
    ThreePrimeOverhang,
}

#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct DuplexInterval {
    pub start_0based: usize,
    pub end_0based_exclusive: usize,
}

#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct DuplexEndGeometry {
    pub terminus: DuplexTerminus,
    pub kind: DuplexEndKind,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub exposed_strand: Option<DuplexStrand>,
    pub length_nt: usize,
    /// Sequence of the exposed single strand in its own 5′→3′ direction.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub exposed_sequence_5prime_to_3prime: Option<String>,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum DuplexDiscontinuityKind {
    Nick,
    Gap,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum DuplexSegmentRole {
    PairedCore,
    ExposedOverhang,
    RemovedByResection,
}

/// Stable biological segment identity used by renderers and later navigation.
///
/// `segment_id` is derived from source identity, event identity, strand, role
/// and source-coordinate interval. It must never depend on colour, label,
/// layout order or screen coordinates.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct DuplexSequenceSegment {
    pub segment_id: String,
    pub strand_id: String,
    pub strand: DuplexStrand,
    pub role: DuplexSegmentRole,
    pub interval: DuplexInterval,
}

/// Internal strand discontinuity on the loaded-sequence coordinate axis.
///
/// A nick has equal start/end boundaries; a gap spans one or more missing
/// nucleotides.  The first resection preview does not create internal
/// discontinuities, but the portable geometry can describe them for later
/// fill/seal operations without inventing a second molecule model.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct DuplexDiscontinuity {
    pub strand: DuplexStrand,
    pub kind: DuplexDiscontinuityKind,
    pub start_0based: usize,
    pub end_0based_exclusive: usize,
}

#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct DuplexGeometrySnapshot {
    pub molecule_state_id: String,
    pub forward_strand_id: String,
    pub reverse_strand_id: String,
    pub reference_length_bp: usize,
    pub forward_present: DuplexInterval,
    pub reverse_present: DuplexInterval,
    pub paired_core: DuplexInterval,
    pub left_end: DuplexEndGeometry,
    pub right_end: DuplexEndGeometry,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub discontinuities: Vec<DuplexDiscontinuity>,
    pub segments: Vec<DuplexSequenceSegment>,
}

#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct DuplexTransformationEvent {
    pub event_id: String,
    pub operation_kind: String,
    pub input_molecule_state_id: String,
    pub output_molecule_state_id: String,
    pub source_project_sequence_id: String,
}

#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct DuplexSequenceIdentity {
    pub project_sequence_id: String,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub name: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub accession: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub version: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub molecule_type: Option<String>,
    pub circular: bool,
    pub length_bp: usize,
    pub sequence_sha256: String,
}

#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct FivePrimeResectionPreviewReport {
    pub schema: String,
    pub source: DuplexSequenceIdentity,
    pub request: FivePrimeResectionPreviewRequest,
    pub transformation: DuplexTransformationEvent,
    pub before: DuplexGeometrySnapshot,
    pub after: DuplexGeometrySnapshot,
    pub paired_core_length_bp: usize,
    pub mechanism_label: String,
    pub interpretation: String,
    pub non_claims: Vec<String>,
    /// SHA-256 of canonical report JSON with this field empty.
    pub report_sha256: String,
}

impl DuplexGeometrySnapshot {
    fn validate(&self, label: &str, segment_ids: &mut BTreeSet<String>) -> Result<(), String> {
        if self.molecule_state_id.trim().is_empty() {
            return Err(format!("{label} molecule_state_id is empty"));
        }
        if self.forward_strand_id.trim().is_empty()
            || self.reverse_strand_id.trim().is_empty()
            || self.forward_strand_id == self.reverse_strand_id
        {
            return Err(format!(
                "{label} requires two distinct non-empty strand ids"
            ));
        }
        let valid_interval = |interval: &DuplexInterval| {
            interval.start_0based <= interval.end_0based_exclusive
                && interval.end_0based_exclusive <= self.reference_length_bp
        };
        for (name, interval) in [
            ("forward_present", &self.forward_present),
            ("reverse_present", &self.reverse_present),
            ("paired_core", &self.paired_core),
        ] {
            if !valid_interval(interval) {
                return Err(format!("{label} {name} is outside the reference axis"));
            }
        }
        for segment in &self.segments {
            if segment.segment_id.trim().is_empty()
                || !segment_ids.insert(segment.segment_id.clone())
            {
                return Err(format!(
                    "{label} segment ids must be non-empty and unique across the report"
                ));
            }
            if !valid_interval(&segment.interval) {
                return Err(format!(
                    "{label} segment '{}' is outside the reference axis",
                    segment.segment_id
                ));
            }
            let expected_strand_id = match segment.strand {
                DuplexStrand::Forward => &self.forward_strand_id,
                DuplexStrand::Reverse => &self.reverse_strand_id,
            };
            if &segment.strand_id != expected_strand_id {
                return Err(format!(
                    "{label} segment '{}' references the wrong strand id",
                    segment.segment_id
                ));
            }
        }
        Ok(())
    }
}

impl FivePrimeResectionPreviewReport {
    /// Validate the stable biological mapping shared by adapters and renderers.
    ///
    /// This deliberately validates identities and references rather than any
    /// presentation property. Colours, labels and screen coordinates are not
    /// part of the navigation contract.
    pub fn validate_navigation_mapping(&self) -> Result<(), String> {
        if self.schema != FIVE_PRIME_RESECTION_PREVIEW_SCHEMA {
            return Err(format!(
                "Unsupported resection preview schema '{}'",
                self.schema
            ));
        }
        if self.source.project_sequence_id != self.request.seq_id
            || self.source.project_sequence_id != self.transformation.source_project_sequence_id
        {
            return Err("Source, request and transformation sequence ids disagree".into());
        }
        if self.transformation.event_id.trim().is_empty() {
            return Err("Transformation event_id is empty".into());
        }
        if self.transformation.input_molecule_state_id != self.before.molecule_state_id
            || self.transformation.output_molecule_state_id != self.after.molecule_state_id
        {
            return Err(
                "Transformation state references do not match before/after snapshots".into(),
            );
        }
        if self.before.molecule_state_id == self.after.molecule_state_id {
            return Err("Before and after molecule states must have distinct identities".into());
        }
        if self.before.reference_length_bp != self.source.length_bp
            || self.after.reference_length_bp != self.source.length_bp
        {
            return Err("Snapshot reference lengths do not match the source sequence".into());
        }
        let mut segment_ids = BTreeSet::new();
        self.before.validate("before", &mut segment_ids)?;
        self.after.validate("after", &mut segment_ids)?;
        Ok(())
    }
}
