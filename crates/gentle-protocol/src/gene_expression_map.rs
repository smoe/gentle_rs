//! G16: read-only, sequence-bound maps of saved gene heatmap measurements.

use crate::gene_heatmap::{
    GeneHeatmapStatus, ProbeAnnotationRequest, ProbeAnnotationStatus, ProbeCoordinates,
    ProbeGeometry,
};
use crate::gene_set_groups::{LimmaFeatureStatus, LimmaGeneColumn};
use crate::gene_set_heatmap::{HeatmapFormat, HeatmapInput};
use serde::{Deserialize, Serialize};

pub const GENE_EXPRESSION_MAP_SCHEMA: &str = "gentle.gene_expression_map.v1";

/// Exactly one G11 source. The audit identifies the gene and the column whose
/// corroborated probe locations may be shared across the requested columns.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct GeneExpressionMapRequest {
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub comparison: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub reports: Option<Vec<HeatmapInput>>,
    pub group: String,
    pub probe_audit: ProbeAnnotationRequest,
    pub columns: Vec<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub range_1based: Option<[usize; 2]>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub scale_max: Option<f64>,
    #[serde(default)]
    pub format: HeatmapFormat,
}

/// Map visibility is independent of the measurement and the saved statistical call.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum ProbePlacement {
    Visible,
    ClippedInterval,
    FirstEdgeOnly,
    SecondEdgeOnly,
    OutsideView,
    NotAudited,
    NotCorroborated,
    AssignmentMismatch,
    OtherContig,
    OutsideSequence,
}

/// Full locations use 1-based inclusive bases, with junction edges in source order.
/// Only corroborated assignments may carry coordinates.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct ExpressionMapProbe {
    pub feature_id: String,
    pub log_fc: Option<f64>,
    pub adj_p: Option<f64>,
    pub call: LimmaFeatureStatus,
    pub audit_status: Option<ProbeAnnotationStatus>,
    pub audit_reason: Option<String>,
    pub placement: ProbePlacement,
    pub genomic: Option<ProbeCoordinates>,
    pub local_1based: Option<ProbeGeometry>,
}

/// One selected column, including cells with no assigned features.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct ExpressionMapLane {
    pub column: String,
    pub contrast: String,
    pub report_sha256: String,
    pub contrast_sha256: String,
    pub cell_status: GeneHeatmapStatus,
    pub probes: Vec<ExpressionMapProbe>,
}

/// A reproducible projection, not a saved DNA annotation or a new analysis.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct GeneExpressionMapReport {
    pub schema: String,
    pub seq_id: String,
    pub dna_sha256: String,
    pub genome_id: String,
    pub chromosome: String,
    pub anchor_1based: [usize; 2],
    pub anchor_strand: char,
    pub range_1based: [usize; 2],
    pub group: String,
    pub gene_id: String,
    pub gene_column: LimmaGeneColumn,
    pub audit_column: String,
    pub audit_report_sha256: String,
    pub audit_contrast_sha256: String,
    pub original_sha256: String,
    pub coordinates_sha256: String,
    pub scale_max: f64,
    pub lanes: Vec<ExpressionMapLane>,
    pub limitations: Vec<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub tsv: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub svg: Option<String>,
}
