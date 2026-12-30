//! Portable, descriptive group membership. No significance test or ranking.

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
#[derive(Debug, Clone, Serialize, Deserialize, PartialEq, Eq)]
pub struct GeneSetGroupRow {
    pub label: String,
    pub group: GeneSetInputAudit,
    pub query_metadata: Option<GeneSetProducerQueryMetadata>,
    pub ambiguous_symbols: BTreeMap<String, BTreeSet<String>>,
    pub status: GeneSetGroupStatus,
    pub needs_review: bool,
    pub overlap: Option<GeneSetGroupOverlap>,
}

/// One shared background check, then one row per group in request order.
#[derive(Debug, Clone, Serialize, Deserialize, PartialEq, Eq)]
pub struct GeneSetGroupsReport {
    pub schema: String,
    pub background_check: GeneSetBackgroundReport,
    /// Replay parameters for a local file, not instructions to load it when viewing a report.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub catalog: Option<GeneSetGroupCatalog>,
    /// Store the universe once, not its potentially large complement for each group.
    pub background_gene_ids: Vec<String>,
    pub groups: Vec<GeneSetGroupRow>,
    pub needs_review: bool,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub tsv: Option<String>,
}
