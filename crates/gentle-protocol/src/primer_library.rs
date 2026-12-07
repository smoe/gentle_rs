//! Read-only preview of existing oligos on explicitly selected project records.

use serde::{Deserialize, Serialize};

pub const PRIMER_LIBRARY_PREVIEW_SCHEMA: &str = "gentle.primer_library_preview.v1";
pub const MAX_PRIMER_LIBRARY_TARGETS: usize = 16;

#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct PrimerLibraryPreviewRequest {
    /// Local UTF-8 CSV or TSV, selected by its extension.
    pub path: String,
    pub seq_ids: Vec<String>,
}

#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub struct PrimerLibraryPreview {
    pub schema: String,
    pub source_sha256: String,
    pub targets: Vec<PrimerLibraryTarget>,
    pub primers: Vec<PrimerLibraryPrimerPreview>,
}

#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub struct PrimerLibraryTarget {
    pub seq_id: String,
    pub length_bp: usize,
    pub circular: bool,
    /// Digest of the stored forward-strand bytes before case normalization.
    pub sequence_sha256: String,
}

#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub struct PrimerLibraryPrimerPreview {
    pub row: usize,
    pub name: String,
    pub description: Option<String>,
    pub labels: Option<String>,
    pub sequence_5_to_3: String,
    pub oligo_id: String,
    /// One result per selected target, in request order.
    pub matches: Vec<PrimerLibraryTargetMatch>,
}

#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub struct PrimerLibraryTargetMatch {
    pub seq_id: String,
    pub status: PrimerLibraryMatchStatus,
    /// At most two witnesses. An ambiguous row is not a full hit enumeration.
    pub placements: Vec<PrimerLibraryPlacement>,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum PrimerLibraryMatchStatus {
    Unique,
    Ambiguous,
    Unmatched,
}

#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub struct PrimerLibraryPlacement {
    pub start_0based: usize,
    /// Unrolled end; exceeds target length only when crossing a circular origin.
    pub end_0based_exclusive: usize,
    /// True for a reverse-complement match on the stored forward strand.
    pub reverse: bool,
}
