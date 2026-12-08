//! Read-only project search and revisitable, project-local result locators.

use serde::{Deserialize, Serialize};

pub const PROJECT_SEARCH_SCHEMA: &str = "gentle.project_search.v1";

#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum ProjectSearchKind {
    Sequence,
    Feature,
    Primer,
    Report,
}

/// A report's ID is scoped to its exact, supported project collection.
#[derive(Clone, Debug, PartialEq, Eq, PartialOrd, Ord, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct ProjectSearchReportId {
    pub store: String,
    pub collection: String,
    pub report_id: String,
}

#[derive(Clone, Debug, PartialEq, Eq, PartialOrd, Ord, Serialize, Deserialize)]
#[serde(tag = "kind", rename_all = "snake_case", deny_unknown_fields)]
pub enum ProjectSearchTarget {
    Sequence {
        seq_id: String,
    },
    Feature {
        seq_id: String,
        feature_index: usize,
        feature_sha256: String,
    },
    InventoryPrimer {
        inventory_id: String,
    },
    ReportPrimer {
        report: ProjectSearchReportId,
        row_index: usize,
        role: String,
        record_sha256: String,
    },
    Report {
        report: ProjectSearchReportId,
    },
}

#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(tag = "action", rename_all = "snake_case", deny_unknown_fields)]
pub enum ProjectSearchRequest {
    Search {
        query: String,
        #[serde(default)]
        kind: Option<ProjectSearchKind>,
    },
    Inspect {
        target: ProjectSearchTarget,
    },
}

#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub struct ProjectSearchHit {
    pub kind: ProjectSearchKind,
    pub title: String,
    pub source: String,
    pub matched_field: String,
    pub matched_value: String,
    pub target: ProjectSearchTarget,
}

#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub struct ProjectSearchDetail {
    pub title: String,
    pub source: String,
    pub target: ProjectSearchTarget,
    /// JSON text; an explicit excerpt, not necessarily valid JSON, when truncated.
    pub preview: String,
    pub truncated: bool,
}

#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub struct ProjectSearchOutput {
    pub schema: String,
    #[serde(flatten)]
    pub response: ProjectSearchResponse,
}

#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(tag = "action", rename_all = "snake_case")]
pub enum ProjectSearchResponse {
    Search {
        query: String,
        total_matches: usize,
        hits: Vec<ProjectSearchHit>,
    },
    Inspect {
        detail: ProjectSearchDetail,
    },
}
