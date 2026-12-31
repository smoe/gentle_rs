//! Read-only projection of saved gene group comparisons. No cross-contrast inference.

use crate::gene_set_background::GeneSetBackgroundReport;
use crate::gene_set_groups::{
    GeneSetEnrichmentSummary, GeneSetGroupCatalog, GeneSetGroupRow, GeneSetLimmaEvidence,
};
use serde::{Deserialize, Serialize};

pub const GENE_SET_HEATMAP_SCHEMA: &str = "gentle.gene_set_heatmap.v1";

/// Case-sensitive column label and one local G2/G3/G6 group report.
#[derive(Clone, Debug, Serialize, Deserialize, PartialEq, Eq)]
#[serde(deny_unknown_fields)]
pub struct HeatmapInput {
    pub label: String,
    pub path: String,
}

/// A G9 comparison embeds the original UTF-8 bytes. Its paths are provenance, not instructions.
pub const HEATMAP_COMPARISON_SCHEMA: &str = "gentle.gene_set_heatmap_comparison.v1";

#[derive(Clone, Debug, Serialize, Deserialize, PartialEq, Eq)]
#[serde(deny_unknown_fields)]
pub struct SavedHeatmapInput {
    pub input: HeatmapInput,
    pub sha256: String,
    pub report_json: std::sync::Arc<String>,
}

/// Explicitly chosen files can be mixed with snapshots during composition only.
#[derive(Clone, Debug)]
pub enum HeatmapSource {
    File(HeatmapInput),
    Snapshot(SavedHeatmapInput),
}

impl HeatmapSource {
    pub fn input(&self) -> &HeatmapInput {
        match self {
            Self::File(input) => input,
            Self::Snapshot(saved) => &saved.input,
        }
    }
}

/// Rebuild the G7 projection from these inputs; never trust a serialized matrix of cells.
#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct HeatmapComparison {
    pub schema: String,
    pub reports: Vec<SavedHeatmapInput>,
    pub metric: HeatmapMetric,
    pub scale_max: f64,
    pub manifest_sha256: String,
}

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum HeatmapMetric {
    #[default]
    Fold,
    AdjustedP,
}

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum HeatmapFormat {
    #[default]
    Json,
    Tsv,
    Svg,
}

/// Optional alternative projection of the same validated inputs.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum GroupHeatmapView {
    #[default]
    Groups,
    SharedGenes,
}

impl GroupHeatmapView {
    fn is_groups(&self) -> bool {
        *self == Self::Groups
    }
}

/// The ceiling affects colour only, never the displayed or exported values.
#[derive(Clone, Debug, Serialize, Deserialize, PartialEq)]
#[serde(deny_unknown_fields)]
pub struct GeneSetHeatmapRequest {
    pub reports: Vec<HeatmapInput>,
    #[serde(default, skip_serializing_if = "GroupHeatmapView::is_groups")]
    pub view: GroupHeatmapView,
    #[serde(default)]
    pub metric: HeatmapMetric,
    pub scale_max: Option<f64>,
    #[serde(default)]
    pub format: HeatmapFormat,
}

/// Exactly one source. A comparison inherits its saved colours unless overridden.
#[derive(Clone, Debug, Serialize, Deserialize, PartialEq)]
#[serde(
    untagged,
    deny_unknown_fields,
    expecting = "Invalid group heatmap request: use either reports (label/path pairs) or comparison (one saved comparison path)"
)]
pub enum GeneSetHeatmapQuery {
    Reports(GeneSetHeatmapRequest),
    Comparison {
        comparison: String,
        #[serde(default, skip_serializing_if = "GroupHeatmapView::is_groups")]
        view: GroupHeatmapView,
        #[serde(skip_serializing_if = "Option::is_none")]
        metric: Option<HeatmapMetric>,
        #[serde(skip_serializing_if = "Option::is_none")]
        scale_max: Option<f64>,
        #[serde(default)]
        format: HeatmapFormat,
    },
}

/// Shared evidence for one column, including feature-level measurements when available.
#[derive(Clone, Debug, Serialize, Deserialize, PartialEq)]
pub struct HeatmapColumn {
    pub input: HeatmapInput,
    pub sha256: String,
    pub background_check: GeneSetBackgroundReport,
    pub background_gene_ids: Vec<String>,
    pub catalog: Option<GeneSetGroupCatalog>,
    pub enrichment: Option<GeneSetEnrichmentSummary>,
    pub limma: Option<Box<GeneSetLimmaEvidence>>,
}

/// No source row means not requested. No partitions means membership comparison was withheld.
#[derive(Clone, Debug, Serialize, Deserialize, PartialEq)]
pub struct HeatmapCell {
    pub source: Option<Box<GeneSetGroupRow>>,
    pub only_here: Option<Vec<String>>,
    pub shared_with_some: Option<Vec<String>>,
}

/// Row order follows first appearance. Cells always correspond to columns in request order.
#[derive(Clone, Debug, Serialize, Deserialize, PartialEq)]
pub struct HeatmapRow {
    pub label: String,
    pub cells: Vec<HeatmapCell>,
    pub common_to_all: Option<Vec<String>>,
    pub limitations: Vec<String>,
}

/// The optional text projection is generated from this same record.
#[derive(Clone, Debug, Serialize, Deserialize, PartialEq)]
pub struct GeneSetHeatmapReport {
    pub schema: String,
    pub metric: HeatmapMetric,
    pub scale_max: f64,
    pub columns: Vec<HeatmapColumn>,
    pub rows: Vec<HeatmapRow>,
    pub limitations: Vec<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub shared_genes: Option<Box<SharedGeneOverview>>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub tsv: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub svg: Option<String>,
}

pub const SHARED_GENES_SCHEMA: &str = "gentle.shared_genes.v1";

/// Per-column evidence. An absent group, a withheld partition and zero hits differ.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct SharedGeneColumn {
    pub input: HeatmapInput,
    pub sha256: String,
    pub contrast_sha256: Option<String>,
    pub annotation_sha256: Option<String>,
    pub limma: Option<crate::gene_set_groups::GeneSetLimmaRequest>,
    pub missing_groups: Vec<String>,
    pub uncounted_groups: Vec<String>,
    pub id_only_groups: Vec<String>,
    pub review_groups: Vec<String>,
    pub conflicts_without_group: Vec<String>,
}

/// One gene in one input; probes are never counted as additional group hits.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct SharedGeneCell {
    pub in_background: bool,
    pub member_groups: Vec<String>,
    pub hit_groups: Vec<String>,
    pub recorded_conflict: Option<bool>,
    pub opposing_probes: Vec<crate::gene_set_groups::LimmaFeature>,
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct SharedGeneRow {
    pub gene_id: String,
    pub hit_columns: usize,
    pub max_hit_groups: usize,
    pub cells: Vec<SharedGeneCell>,
}

/// Sparse intersection of two foreground hit lists in a single column.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct SharedGenePair {
    pub column: String,
    pub left: String,
    pub right: String,
    pub gene_ids: Vec<String>,
}

/// Observed recurrence and conflicts, not an enrichment or replication test.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct SharedGeneOverview {
    pub schema: String,
    pub columns: Vec<SharedGeneColumn>,
    pub rows: Vec<SharedGeneRow>,
    pub pairs: Vec<SharedGenePair>,
    pub limitations: Vec<String>,
}
