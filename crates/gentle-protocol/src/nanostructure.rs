//! Portable, read-only DNA nanostructure inspection contracts.
//!
//! Coordinates are 0-based and end-exclusive. Domain order is always 5′→3′.
//! Reports preserve unavailable data as explicit losses rather than guessing it.

use std::collections::BTreeMap;

use serde::{Deserialize, Serialize};

pub const NANOSTRUCTURE_DESIGN_SCHEMA: &str = "gentle.nanostructure_design.v1";
pub const NANOSTRUCTURE_SCAFFOLD_BINDING_SCHEMA: &str =
    "gentle.nanostructure_scaffold_binding_preview.v1";
pub const NANOSTRUCTURE_SCAFFOLD_ASSOCIATION_SCHEMA: &str =
    "gentle.nanostructure_scaffold_association.v1";
pub const NANOSTRUCTURE_SCAFFOLD_ASSOCIATION_STORE_SCHEMA: &str =
    "gentle.nanostructure_scaffold_association_store.v1";
pub const NANOSTRUCTURE_SCAFFOLD_ASSOCIATION_REPORT_SCHEMA: &str =
    "gentle.nanostructure_scaffold_association_report.v1";

#[derive(Debug, Clone, Copy, Default, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum NanostructureFormatHint {
    #[default]
    Auto,
    Scadnano,
    CadnanoV2,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum NanostructureSourceFormat {
    Scadnano,
    CadnanoV2,
}

#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct NanostructureInspectionRequest {
    pub path: String,
    #[serde(default)]
    pub format: NanostructureFormatHint,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub scaffold_binding: Option<NanostructureScaffoldBindingRequest>,
}

#[derive(Debug, Clone, Copy, Default, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum NanostructureScaffoldOrientation {
    #[default]
    Forward,
    ReverseComplement,
}

#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct NanostructureScaffoldBindingRequest {
    pub project_sequence_id: String,
    pub orientation: NanostructureScaffoldOrientation,
    /// Zero-based start in the explicitly oriented sequence. Required for a
    /// circular project sequence and invalid when non-zero for a linear one.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub start_offset_0based: Option<usize>,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum NanostructureStrandRole {
    Scaffold,
    Staple,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum NanostructureSequenceState {
    Assigned,
    Partial,
    Unassigned,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum NanostructureCompleteness {
    Complete,
    PartialUnsupported,
}

#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct NanostructureCoordinateContract {
    pub offsets: String,
    pub ends: String,
    pub domain_order: String,
}

impl Default for NanostructureCoordinateContract {
    fn default() -> Self {
        Self {
            offsets: "0-based".into(),
            ends: "end-exclusive".into(),
            domain_order: "5-prime to 3-prime".into(),
        }
    }
}

#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct NanostructureInsertion {
    pub offset_0based: i64,
    pub length: i64,
}

#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct NanostructureDomain {
    pub helix: i64,
    pub forward: bool,
    pub start_0based: i64,
    pub end_0based_exclusive: i64,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub deletions_0based: Vec<i64>,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub insertions: Vec<NanostructureInsertion>,
}

#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct NanostructureHelix {
    pub helix_id: i64,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub grid_position: Option<[i64; 2]>,
    pub min_offset_0based: i64,
    pub max_offset_0based_exclusive: i64,
}

#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct NanostructureStrand {
    pub strand_id: String,
    pub source_ordinal: usize,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub source_name: Option<String>,
    pub role: NanostructureStrandRole,
    pub circular: bool,
    pub geometry_length_nt: usize,
    pub sequence_state: NanostructureSequenceState,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub sequence_length_nt: Option<usize>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub sequence_sha256: Option<String>,
    pub domains_5prime_to_3prime: Vec<NanostructureDomain>,
    pub crossover_count: usize,
}

#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct NanostructureIssue {
    pub code: String,
    pub path: String,
    pub detail: String,
}

#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct NanostructureSummary {
    pub helix_count: usize,
    pub strand_count: usize,
    pub scaffold_count: usize,
    pub staple_count: usize,
    pub crossover_count: usize,
    pub insertion_count: usize,
    pub deletion_count: usize,
    pub assigned_sequence_count: usize,
}

#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct NanostructureSource {
    pub path: String,
    pub format: NanostructureSourceFormat,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub declared_version: Option<String>,
    pub raw_sha256: String,
    pub byte_length: u64,
}

#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct NanostructureProjectSequenceIdentity {
    pub project_sequence_id: String,
    pub source_kind: String,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub name: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub accession: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub version: Option<String>,
    pub circular: bool,
    pub length_nt: usize,
    pub sequence_sha256: String,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum NanostructureScaffoldBindingStatus {
    Compatible,
    LengthMismatch,
    SequenceMismatch,
    AmbiguousSequence,
    UnverifiableDesignSequence,
    IncompleteRoute,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum NanostructureScaffoldSegmentStatus {
    Matched,
    Mismatched,
    Ambiguous,
    Unverifiable,
    Unmapped,
}

#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct NanostructureScaffoldSegmentPreview {
    pub domain_ordinal: usize,
    pub helix: i64,
    pub forward: bool,
    pub design_start_0based: i64,
    pub design_end_0based_exclusive: i64,
    pub scaffold_start_0based: usize,
    pub scaffold_end_0based_exclusive: usize,
    pub status: NanostructureScaffoldSegmentStatus,
    pub matched_nt: usize,
    pub mismatched_nt: usize,
    pub ambiguous_nt: usize,
}

#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct NanostructureScaffoldBindingPreview {
    pub schema: String,
    pub design_raw_sha256: String,
    pub source: NanostructureProjectSequenceIdentity,
    pub orientation: NanostructureScaffoldOrientation,
    pub start_offset_0based: usize,
    pub oriented_sequence_sha256: String,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub scaffold_strand_id: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub design_scaffold_length_nt: Option<usize>,
    pub status: NanostructureScaffoldBindingStatus,
    pub matched_nt: usize,
    pub mismatched_nt: usize,
    pub ambiguous_nt: usize,
    pub unverifiable_nt: usize,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub segments: Vec<NanostructureScaffoldSegmentPreview>,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub issues: Vec<NanostructureIssue>,
    pub report_sha256: String,
    pub interpretation_limit: String,
}

#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct NanostructureDesignReport {
    pub schema: String,
    pub source: NanostructureSource,
    pub coordinate_contract: NanostructureCoordinateContract,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub grid: Option<String>,
    pub helices: Vec<NanostructureHelix>,
    pub strands: Vec<NanostructureStrand>,
    pub summary: NanostructureSummary,
    pub semantic_sha256: String,
    /// Path-independent strand topology, including whether each strand is closed.
    pub topology_sha256: String,
    /// Topology plus exact helix grid positions, when every position is available.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub geometry_sha256: Option<String>,
    pub completeness: NanostructureCompleteness,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub losses: Vec<NanostructureIssue>,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub unsupported_features: Vec<NanostructureIssue>,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub warnings: Vec<NanostructureIssue>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub scaffold_binding_preview: Option<NanostructureScaffoldBindingPreview>,
    pub interpretation_limit: String,
}

/// Approval-bound request to persist one reviewed design/scaffold association.
///
/// The engine must recompute `inspection` against current file bytes and current
/// project sequence state, then require the resulting preview checksum to equal
/// `approved_preview_sha256`. The request never authorizes sequence generation.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct PersistNanostructureScaffoldAssociationRequest {
    pub association_id: String,
    pub inspection: NanostructureInspectionRequest,
    pub approved_preview_sha256: String,
}

/// Read-only query for stored associations. Omitting `association_id` lists all
/// records in stable identifier order.
#[derive(Debug, Clone, Default, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct InspectNanostructureScaffoldAssociationsRequest {
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub association_id: Option<String>,
}

/// Portable snapshot of the exact reviewed design report and scaffold preview.
///
/// A record is an approved project association only. It is not evidence that a
/// structure was assembled, folded, purified, stable, functional or performant.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct NanostructureScaffoldAssociation {
    pub schema: String,
    pub association_id: String,
    pub persisted_by_op_id: String,
    pub approved_preview_sha256: String,
    pub design_report: NanostructureDesignReport,
    pub association_sha256: String,
    pub interpretation_limit: String,
}

#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct NanostructureScaffoldAssociationStore {
    pub schema: String,
    #[serde(default, skip_serializing_if = "BTreeMap::is_empty")]
    pub associations: BTreeMap<String, NanostructureScaffoldAssociation>,
}

impl Default for NanostructureScaffoldAssociationStore {
    fn default() -> Self {
        Self {
            schema: NANOSTRUCTURE_SCAFFOLD_ASSOCIATION_STORE_SCHEMA.into(),
            associations: BTreeMap::new(),
        }
    }
}

#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct NanostructureScaffoldAssociationReport {
    pub schema: String,
    pub associations: Vec<NanostructureScaffoldAssociation>,
    pub interpretation_limit: String,
}
