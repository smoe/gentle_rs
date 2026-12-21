//! Exact, local promoter references and optional read-only locus comparisons.

use serde::{Deserialize, Serialize};

pub const PROMOTER_REFERENCE_SCHEMA: &str = "gentle.promoter_reference_inspection.v1";
pub const MAX_EPD_REFERENCE_MARKERS: usize = 256;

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

impl EpdReferenceSource {
    /// Describe the locally audited Human 006 release (see the P0 file audit).
    /// This does no I/O. Inspection still checks the original bytes and row counts.
    pub fn human_006(directory: &std::path::Path) -> Result<Self, String> {
        if directory.as_os_str().is_empty() {
            return Err("Choose a local EPDnew release directory".into());
        }
        let file =
            |name: &str, rows: usize, digest: &str| -> Result<PromoterReferenceFile, String> {
                Ok(PromoterReferenceFile {
                    path: directory
                        .join(name)
                        .into_os_string()
                        .into_string()
                        .map_err(|_| "EPD paths must be valid UTF-8")?,
                    expected_sha256: Some(format!("sha256:{digest}")),
                    expected_rows: Some(rows),
                })
            };
        Ok(Self {
            module: "H_sapiens".into(),
            release: "006".into(),
            taxon_id: 9606,
            assembly: "hg38".into(),
            bed: file(
                "Hs_EPDnew_006_hg38.bed",
                29_598,
                "3ecac81b26ed99cc4d91e84f9dedd123de250a42981920d8d065e09c2ca114f8",
            )?,
            symbols: Some(file(
                "db/gene_description.txt",
                29_598,
                "5596af6893a49aa6331b88247c1cf612dcab27fa1f86a000cebcaf185b55966e",
            )?),
            ensembl: Some(file(
                "db/promoter_ensembl.txt",
                27_064,
                "a06ad839dd09a7ae211515abec5eb9b08c9e9cf7bc6b46042f06d1ddc1f93dd4",
            )?),
        })
    }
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
    /// SHA-256 of the compact typed report with this field omitted.
    #[serde(default, skip_serializing_if = "String::is_empty")]
    pub content_sha256: String,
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

/// One reference base in the orientation of the displayed DNA, not a promoter region.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct PromoterReferenceMarker {
    pub local_0based: usize,
    pub reverse: bool,
}

impl PromoterReferenceReport {
    /// Shared preview and application geometry. Application always re-inspects the inputs.
    pub fn marker(&self, hit_index: usize) -> Option<PromoterReferenceMarker> {
        let PromoterLocusComparison::Evaluated { binding, rows, .. } =
            self.locus_comparison.as_ref()?
        else {
            return None;
        };
        let hit = self.hits.get(hit_index)?;
        let row = rows.get(hit_index)?;
        if !self.query_files_verified
            || row.promoter_id != hit.promoter_id
            || hit.contig != binding.epd_contig
            || !matches!(
                row.status,
                PromoterLocusStatus::Compared
                    | PromoterLocusStatus::NoExactStarts
                    | PromoterLocusStatus::NoSameStrandStart
            )
        {
            return None;
        }
        Some(PromoterReferenceMarker {
            local_0based: row.tss_local_0based?,
            reverse: binding.anchor_strand != hit.strand,
        })
    }
}
