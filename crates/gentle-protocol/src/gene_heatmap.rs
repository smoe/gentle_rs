//! Read-only feature measurements for one named group across saved comparisons.

use crate::gene_set_groups::{
    GeneSetGroupStatus, GeneSetLimmaRequest, LimmaFeature, LimmaFeatureStatus, LimmaGeneColumn,
};
use crate::gene_set_heatmap::{HeatmapFormat, HeatmapInput};
use serde::{Deserialize, Serialize};

pub const GENE_HEATMAP_SCHEMA: &str = "gentle.gene_heatmap.v1";

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum GeneHeatmapSort {
    #[default]
    GeneId,
    SelectedFirst,
    ConflictsFirst,
}

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum GeneHeatmapFilter {
    #[default]
    All,
    Selected,
    Multiple,
    Conflicts,
    Missing,
}

/// A filter retains whole gene rows, not just the cells that match it.
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
#[serde(default, deny_unknown_fields)]
pub struct GeneHeatmapOptions {
    pub sort: GeneHeatmapSort,
    pub filter: GeneHeatmapFilter,
    pub search: String,
    pub scale_max: Option<f64>,
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct GeneHeatmapRequest {
    pub reports: Vec<HeatmapInput>,
    pub group: String,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub probe_audit: Option<Box<ProbeAnnotationRequest>>,
    #[serde(default)]
    pub options: GeneHeatmapOptions,
    #[serde(default)]
    pub format: HeatmapFormat,
}

/// Gene projections have their own logFC scale, independent of the saved group view.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(
    untagged,
    deny_unknown_fields,
    expecting = "Invalid gene heatmap request: supply group and either reports (label/path pairs) or comparison (one saved comparison path)"
)]
pub enum GeneHeatmapQuery {
    Reports(GeneHeatmapRequest),
    Comparison {
        comparison: String,
        group: String,
        #[serde(default, skip_serializing_if = "Option::is_none")]
        probe_audit: Option<Box<ProbeAnnotationRequest>>,
        #[serde(default)]
        options: GeneHeatmapOptions,
        #[serde(default)]
        format: HeatmapFormat,
    },
}

/// Unassigned features belong to the input report, never to a particular group or gene.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct GeneHeatmapColumn {
    pub input: HeatmapInput,
    pub sha256: String,
    pub group_status: Option<GeneSetGroupStatus>,
    pub limma: Option<GeneSetLimmaRequest>,
    pub contrast_sha256: Option<String>,
    pub annotation_sha256: Option<String>,
    pub unassigned: Vec<LimmaFeature>,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum GeneHeatmapStatus {
    MissingGroup,
    NoCounts,
    NotMember,
    NoMeasurements,
    NoProbe,
    Incomplete,
    Measured,
    Multiple,
    Conflict,
}

/// Selection and assay membership are independent of whether a logFC can be shown.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct GeneHeatmapCell {
    pub status: GeneHeatmapStatus,
    pub selected: Option<bool>,
    pub in_background: Option<bool>,
    pub features: Vec<LimmaFeature>,
}

/// Only identical feature IDs from identical annotation bytes share an expanded line.
#[derive(Clone, Debug, PartialEq, Eq, PartialOrd, Ord, Serialize, Deserialize)]
pub struct GeneHeatmapProbe {
    pub feature_id: String,
    pub annotation_sha256: String,
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct GeneHeatmapRow {
    pub gene_id: String,
    pub cells: Vec<GeneHeatmapCell>,
    pub probes: Vec<GeneHeatmapProbe>,
}

/// Exact stored measurements, plus presentation options and source limitations.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct GeneHeatmapReport {
    pub schema: String,
    pub group: String,
    pub options: GeneHeatmapOptions,
    pub scale_max: f64,
    pub columns: Vec<GeneHeatmapColumn>,
    pub unfiltered_gene_count: usize,
    pub rows: Vec<GeneHeatmapRow>,
    pub limitations: Vec<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub probe_audit: Option<Box<ProbeAnnotationAudit>>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub tsv: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub svg: Option<String>,
}

pub const PROBE_ANNOTATION_SCHEMA: &str = "gentle.probe_annotation_audit.v1";

/// Both files must be supplied explicitly. Saved contrast paths are never followed.
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct ProbeAnnotationRequest {
    pub column: String,
    pub gene_id: String,
    pub original_path: String,
    pub coordinates_path: String,
    pub genome_id: String,
    pub coordinate_system: ProbeCoordinateSystem,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub expected_coordinates_sha256: Option<String>,
}

/// A caller declaration, not independent assembly verification.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum ProbeCoordinateSystem {
    OneBasedInclusive,
}

/// Interval ends are inclusive. Junction positions retain source order.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum ProbeGeometry {
    Interval(usize, usize),
    Junction(usize, usize),
}

#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub struct ProbeCoordinates {
    pub chromosome: String,
    pub geometry: ProbeGeometry,
    pub strand: Option<String>,
    pub exon_id: Option<String>,
}

/// A unique feature alone does not corroborate its assignment to the gene.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum ProbeAnnotationStatus {
    Matched,
    FeatureIdOnly,
    Missing,
    Ambiguous,
    Conflict,
    Invalid,
}

#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub struct ProbeAnnotationRow {
    pub feature_id: String,
    pub original_token: String,
    pub saved_call: LimmaFeatureStatus,
    pub original_rows: usize,
    pub coordinate_rows: usize,
    pub status: ProbeAnnotationStatus,
    pub reason: String,
    pub coordinates: Option<ProbeCoordinates>,
}

/// Independent provenance for the saved report, contrast, original mapping and supplement.
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub struct ProbeAnnotationAudit {
    pub schema: String,
    pub group: String,
    pub request: ProbeAnnotationRequest,
    pub contrast: String,
    pub gene_column: LimmaGeneColumn,
    pub report_sha256: String,
    pub contrast_sha256: String,
    pub original_sha256: String,
    pub coordinates_sha256: String,
    pub rows: Vec<ProbeAnnotationRow>,
}
