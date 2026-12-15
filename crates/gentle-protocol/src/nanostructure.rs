//! Portable, read-only DNA nanostructure inspection contracts.
//!
//! Coordinates are 0-based and end-exclusive. Domain order is always 5′→3′.
//! Reports preserve unavailable data as explicit losses rather than guessing it.

use serde::{Deserialize, Serialize};

pub const NANOSTRUCTURE_DESIGN_SCHEMA: &str = "gentle.nanostructure_design.v1";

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
    pub interpretation_limit: String,
}
