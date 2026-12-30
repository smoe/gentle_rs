//! Read-only checks of two explicit gene-set resolutions, without enrichment statistics.

use crate::BiologicalContext;
use crate::gene_sets::{
    GeneSetProducerProvenance, GeneSetResolutionReport, GeneSetResolutionReviewStatus,
    GeneSetUnresolvedMember,
};
use serde::{Deserialize, Serialize};
use std::collections::{BTreeMap, BTreeSet};

/// Schema of the descriptive two-resolution check.
pub const GENE_SET_BACKGROUND_SCHEMA: &str = "gentle.gene_set_background.v1";

/// One explicit operand. A resolution ID is never a filename or gene symbol.
#[derive(Debug, Clone, Serialize, Deserialize, PartialEq, Eq)]
#[serde(rename_all = "snake_case")]
pub enum GeneSetBackgroundSource {
    ResolutionId(String),
    Report(Box<GeneSetResolutionReport>),
}

/// Whether complete, homogeneous reference declarations agree, not a validation of their origin.
#[derive(Debug, Clone, Copy, Serialize, Deserialize, PartialEq, Eq)]
#[serde(rename_all = "snake_case")]
pub enum GeneSetContextComparison {
    Matching,
    Incomplete,
    Incompatible,
    Invalid,
}

/// Problems scoped to one operand. Row numbers index resolved_members, starting at one.
#[derive(Debug, Clone, Serialize, Deserialize, PartialEq, Eq)]
#[serde(tag = "kind", rename_all = "snake_case")]
pub enum GeneSetInputIssue {
    NoUsableGeneIds,
    MissingGeneId {
        row: usize,
        symbol: String,
    },
    InvalidGeneId {
        row: usize,
        value: String,
    },
    RequestRowDifference {
        requested: usize,
        retained: usize,
    },
    InvalidContext {
        row: Option<usize>,
        reason: String,
    },
    MixedContexts {
        row: usize,
    },
    MissingContextField {
        field: String,
    },
    CountMismatch {
        field: String,
        declared: usize,
        observed: usize,
    },
}

/// Traceable identity and mapping diagnostics for one side of the comparison.
#[derive(Debug, Clone, Serialize, Deserialize, PartialEq, Eq)]
pub struct GeneSetInputAudit {
    pub resolution_id: String,
    pub resolution_sha256: String,
    pub source_kind: String,
    pub producer: Option<GeneSetProducerProvenance>,
    pub review_status: GeneSetResolutionReviewStatus,
    pub context: Option<BiologicalContext>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub index_evidence: Option<crate::gene_sets::GeneSetIndexEvidence>,
    pub requested_member_count: usize,
    pub resolved_row_count: usize,
    pub distinct_gene_id_count: usize,
    pub duplicate_queries: BTreeMap<String, usize>,
    pub duplicate_gene_ids: BTreeMap<String, usize>,
    pub unresolved_members: Vec<GeneSetUnresolvedMember>,
    pub warnings: Vec<String>,
    pub issues: Vec<GeneSetInputIssue>,
}

/// Exact, case- and version-sensitive identifier comparison, not a biological assertion.
#[derive(Debug, Clone, Serialize, Deserialize, PartialEq, Eq)]
pub struct GeneSetIdOverlap {
    pub shared_gene_ids: Vec<String>,
    pub foreground_only_gene_ids: Vec<String>,
    pub background_only_count: usize,
}

/// Stable for the same two typed inputs. No run timestamp, score or significance test.
#[derive(Debug, Clone, Serialize, Deserialize, PartialEq, Eq)]
pub struct GeneSetBackgroundReport {
    pub schema: String,
    pub foreground: GeneSetInputAudit,
    pub background: GeneSetInputAudit,
    pub context_comparison: GeneSetContextComparison,
    pub ambiguous_symbols: BTreeMap<String, BTreeSet<String>>,
    pub id_overlap: Option<GeneSetIdOverlap>,
    pub needs_review: bool,
}
