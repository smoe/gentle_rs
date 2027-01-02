//! G17: geometric compatibility of audited probe locations and annotated transcript models.

use crate::gene_expression_map::GeneExpressionMapReport;
use serde::{Deserialize, Serialize};

pub const PROBE_TRANSCRIPT_MATRIX_SCHEMA: &str = "gentle.probe_transcript_matrix.v1";

/// Model columns are scoped to one loaded sequence's ordered annotation table.
/// Exons are local, 1-based inclusive, in transcript order, not genome-wide ranks.
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub struct ProbeTranscriptModel {
    pub feature_index: usize,
    pub transcript_id: Option<String>,
    pub local_strand: Option<char>,
    pub exons_1based: Vec<[usize; 2]>,
    pub issue: Option<String>,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum ProbeTranscriptMatch {
    FullExon,
    PartialExon,
    ExactJunction,
    UnpairedEdge,
    NonAdjacentEdges,
    NoMatch,
    Unknown,
}

/// Junction edges are single positions, never measured as a contiguous interval.
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub struct ProbeTranscriptCell {
    pub kind: ProbeTranscriptMatch,
    pub exon_ordinals: Vec<usize>,
    pub overlap_bp: Option<usize>,
}

/// Only complete geometric matches count, within the reported models only.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum ProbeModelScope {
    OneOfMany,
    SharedSubset,
    AllModels,
    SingleModel,
    NoExactMatch,
    Unresolved,
}

#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub struct ProbeTranscriptRow {
    pub feature_id: String,
    pub scope: ProbeModelScope,
    /// One cell per model in the same order as the report's transcripts.
    pub cells: Vec<ProbeTranscriptCell>,
}

/// Each probe occurs once. Measurements and placement reasons stay in the
/// embedded G16 lanes, keyed by exact feature ID and source column.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct ProbeTranscriptMatrixReport {
    pub schema: String,
    pub annotation_sha256: String,
    pub source: GeneExpressionMapReport,
    pub transcripts: Vec<ProbeTranscriptModel>,
    pub rows: Vec<ProbeTranscriptRow>,
    pub limitations: Vec<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub tsv: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub svg: Option<String>,
}
