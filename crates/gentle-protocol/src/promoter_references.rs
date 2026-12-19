//! Exact, local promoter references and optional read-only locus comparisons.

use serde::{Deserialize, Serialize};

pub const PROMOTER_REFERENCE_SCHEMA: &str = "gentle.promoter_reference_inspection.v1";

/// Exactly one key. An EPD release symbol is not an Ensembl gene assignment.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum PromoterReferenceQuery {
    PromoterId(String),
    GeneSymbol(String),
    EnsemblGeneId(String),
}

/// Optional expectations apply to the original bytes and parsed data rows.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct PromoterReferenceFile {
    pub path: String,
    #[serde(default)]
    pub expected_sha256: Option<String>,
    #[serde(default)]
    pub expected_rows: Option<usize>,
}

/// One caller-declared release for all three roles, never inferred from paths.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct EpdReferenceSource {
    pub module: String,
    pub release: String,
    pub taxon_id: u64,
    pub assembly: String,
    pub bed: PromoterReferenceFile,
    #[serde(default)]
    pub symbols: Option<PromoterReferenceFile>,
    #[serde(default)]
    pub ensembl: Option<PromoterReferenceFile>,
}

#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct PromoterReferenceRequest {
    pub source: EpdReferenceSource,
    pub query: PromoterReferenceQuery,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub locus: Option<PromoterLocusRequest>,
}

/// The project gene selector is independent of the exact EPD lookup key.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct PromoterLocusRequest {
    pub seq_id: String,
    pub gene_query: String,
    pub prepared_manifest_path: String,
}

/// Evidence for the checked interval, not a fresh checksum of the entire genome.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct PromoterLocusBinding {
    pub genome_id: String,
    pub sequence_source: String,
    pub prepared_sequence_sha1: String,
    pub forward_interval_sha256: String,
    pub chromosome: String,
    pub epd_contig: String,
    pub refseq_contig: String,
    pub start_1based: usize,
    pub end_1based: usize,
    pub anchor_strand: char,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum PromoterComparisonBlocker {
    UnverifiedQueryFiles,
    NoReferenceHits,
    LocusUnavailable,
    AnchorUnverified,
    UnsupportedReference,
    PreparedReferenceMismatch,
    SequenceMismatch,
    InventoryUnavailable,
    ComparisonLimit,
}

/// A failed comparison never replaces the independent reference lookup.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[serde(tag = "status", rename_all = "snake_case")]
pub enum PromoterLocusComparison {
    Unavailable {
        reason: PromoterComparisonBlocker,
        detail: String,
    },
    Evaluated {
        binding: Box<PromoterLocusBinding>,
        inventory: Box<crate::tss_workspace::TssInventoryReport>,
        rows: Vec<PromoterLocusRow>,
    },
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum PromoterLocusStatus {
    DifferentContig,
    OutsideLocus,
    NoExactStarts,
    NoSameStrandStart,
    Compared,
}

/// One row per original EPD ID. Offsets refer to inventory rows, not inferred isoforms.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct PromoterLocusRow {
    pub promoter_id: String,
    pub status: PromoterLocusStatus,
    pub tss_local_0based: Option<usize>,
    pub offsets: Vec<PromoterStartOffset>,
}

#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct PromoterStartOffset {
    pub tss_id: String,
    pub annotated_tss_1based: u64,
    /// EPD minus annotation in transcription direction; positive means downstream.
    pub offset_bp: i64,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum ReferenceFileStatus {
    NotSupplied,
    Missing,
    Unpinned,
    Verified,
}

#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct ReferenceFileEvidence {
    pub status: ReferenceFileStatus,
    pub sha256: Option<String>,
    pub rows: Option<usize>,
}

/// Null coverage means the table was not read, not that it contained zero rows.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct PromoterMappingCoverage {
    pub missing_bed_ids: usize,
    pub orphan_ids: usize,
    pub repeated_pairs: usize,
    pub multi_value_ids: usize,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum PromoterReferenceStatus {
    Matches,
    NotListedInModule,
    NoDirectMapping,
    NotAssessable,
}

/// The 60 bp display window is not a functional promoter boundary.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct PromoterReferenceHit {
    pub promoter_id: String,
    pub contig: String,
    pub strand: char,
    pub window_start_0based: usize,
    pub window_end_0based_exclusive: usize,
    pub tss_0based: usize,
    pub tss_1based: usize,
    pub gene_symbol: Option<String>,
    pub ensembl_gene_ids: Vec<String>,
    pub erratum_url: Option<String>,
}

#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct PromoterReferenceReport {
    pub schema: String,
    pub provider: String,
    pub source_url: String,
    pub request: PromoterReferenceRequest,
    pub bed: ReferenceFileEvidence,
    pub symbols: ReferenceFileEvidence,
    pub ensembl: ReferenceFileEvidence,
    pub symbol_coverage: Option<PromoterMappingCoverage>,
    pub ensembl_coverage: Option<PromoterMappingCoverage>,
    /// Only the files required by the selected key, not biological completeness.
    pub query_files_verified: bool,
    pub status: PromoterReferenceStatus,
    pub hits: Vec<PromoterReferenceHit>,
    pub candidate_gene_ids: Vec<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub locus_comparison: Option<PromoterLocusComparison>,
    pub warnings: Vec<String>,
    pub non_claim: String,
}
