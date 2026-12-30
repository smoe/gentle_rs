//! Portable group membership and optional, explicitly requested overrepresentation tests.

use crate::gene_set_background::{
    GeneSetBackgroundReport, GeneSetBackgroundSource, GeneSetInputAudit,
};
use crate::gene_sets::GeneSetProducerQueryMetadata;
use serde::{Deserialize, Serialize};
use std::collections::{BTreeMap, BTreeSet};

pub const GENE_SET_GROUPS_SCHEMA: &str = "gentle.gene_set_groups.v1";

/// Labels identify rows within a request. Only the resolution supplies membership.
#[derive(Debug, Clone, Serialize, Deserialize, PartialEq, Eq)]
#[serde(deny_unknown_fields)]
pub struct GeneSetGroup {
    pub label: String,
    pub source: GeneSetBackgroundSource,
}

/// Catalog columns are explicit: a symbol is never used as an ID or vice versa.
#[derive(Debug, Clone, Copy, Serialize, Deserialize, PartialEq, Eq)]
#[serde(rename_all = "snake_case")]
pub enum GeneSetMemberKind {
    GeneId,
    Symbol,
}

/// Local input for the same read-only comparison. Empty list_ids selects all groups.
#[derive(Debug, Clone, Serialize, Deserialize, PartialEq, Eq)]
#[serde(deny_unknown_fields)]
pub struct GeneSetGroupCatalog {
    pub path: String,
    pub provider_id: String,
    pub provider_version: String,
    pub member_kind: GeneSetMemberKind,
    #[serde(default)]
    pub list_ids: Vec<String>,
    pub genome_id: Option<String>,
    pub genome_catalog_path: Option<String>,
    pub cache_dir: Option<String>,
    pub organism: Option<String>,
    pub taxon_id: Option<String>,
    pub symbol_namespace: Option<String>,
}

/// TSV is a projection of the same structured result, never a request to write a file.
#[derive(Debug, Default, Clone, Copy, Serialize, Deserialize, PartialEq, Eq)]
#[serde(rename_all = "snake_case")]
pub enum GeneSetGroupFormat {
    #[default]
    Json,
    Tsv,
}

/// One predeclared family per request; the default comparison does not request a test.
#[derive(Debug, Clone, Copy, Serialize, Deserialize, PartialEq, Eq)]
#[serde(rename_all = "snake_case")]
pub enum GeneSetEnrichmentMethod {
    HypergeometricBh,
}

/// All requested groups count toward the correction, even when some tests are withheld.
#[derive(Debug, Clone, Serialize, Deserialize, PartialEq, Eq)]
pub struct GeneSetEnrichmentSummary {
    pub method: GeneSetEnrichmentMethod,
    pub family_size: usize,
    pub tested_count: usize,
}

/// Reasons not to interpret a descriptive count as a statistical result.
#[derive(Debug, Clone, Copy, Serialize, Deserialize, PartialEq, Eq)]
#[serde(rename_all = "snake_case")]
pub enum GeneSetEnrichmentStatus {
    Tested,
    NoCounts,
    IdOnly,
    ReviewRequired,
    NoContrast,
}

/// Inclusive upper tail and BH-adjusted probability. Underflow is null, never a zero p-value.
#[derive(Debug, Clone, Serialize, Deserialize, PartialEq)]
pub struct GeneSetEnrichmentStatistics {
    pub expected_hits: f64,
    pub fold_enrichment: f64,
    pub p_value: Option<f64>,
    pub log10_p_value: f64,
    pub adjusted_p_value: Option<f64>,
    pub log10_adjusted_p_value: f64,
}

/// Present on every row of a requested analysis; only tested rows have statistics.
#[derive(Debug, Clone, Serialize, Deserialize, PartialEq)]
pub struct GeneSetEnrichmentRow {
    pub status: GeneSetEnrichmentStatus,
    pub statistics: Option<GeneSetEnrichmentStatistics>,
}

/// Only compared and id_only have counts. The latter is a lexical comparison only.
#[derive(Debug, Clone, Copy, Serialize, Deserialize, PartialEq, Eq)]
#[serde(rename_all = "snake_case")]
pub enum GeneSetGroupStatus {
    Compared,
    IdOnly,
    InvalidContext,
    IncompatibleContext,
    NoUsableBackgroundIds,
    NoUsableForegroundIds,
    NoForegroundInBackground,
    NoUsableGroupIds,
}

/// Counts are distinct exact IDs. The foreground denominator excludes out-of-background IDs.
#[derive(Debug, Clone, Serialize, Deserialize, PartialEq, Eq)]
pub struct GeneSetGroupOverlap {
    pub foreground_hits: usize,
    pub foreground_total: usize,
    pub background_hits: usize,
    pub background_total: usize,
    pub foreground_hit_gene_ids: Vec<String>,
    pub foreground_non_hit_gene_ids: Vec<String>,
    pub background_hit_gene_ids: Vec<String>,
    pub group_outside_background_gene_ids: Vec<String>,
}

/// One requested row, including unavailable or partially resolved groups.
#[derive(Debug, Clone, Serialize, Deserialize, PartialEq)]
pub struct GeneSetGroupRow {
    pub label: String,
    pub group: GeneSetInputAudit,
    pub query_metadata: Option<GeneSetProducerQueryMetadata>,
    pub ambiguous_symbols: BTreeMap<String, BTreeSet<String>>,
    pub status: GeneSetGroupStatus,
    pub needs_review: bool,
    pub overlap: Option<GeneSetGroupOverlap>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub enrichment: Option<GeneSetEnrichmentRow>,
}

/// One shared background check, then one row per group in request order.
#[derive(Debug, Clone, Serialize, Deserialize, PartialEq)]
pub struct GeneSetGroupsReport {
    pub schema: String,
    pub background_check: GeneSetBackgroundReport,
    /// Replay parameters for a local file, not instructions to load it when viewing a report.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub catalog: Option<GeneSetGroupCatalog>,
    /// Store the universe once, not its potentially large complement for each group.
    pub background_gene_ids: Vec<String>,
    pub groups: Vec<GeneSetGroupRow>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub enrichment: Option<GeneSetEnrichmentSummary>,
    pub needs_review: bool,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub tsv: Option<String>,
}
