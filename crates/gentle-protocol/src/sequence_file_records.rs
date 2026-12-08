//! Portable inventory and explicit selection for bounded sequence-file imports.

use serde::{Deserialize, Serialize};

pub const SEQUENCE_FILE_RECORDS_SCHEMA: &str = "gentle.sequence_file_records.v1";

#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum SequenceFileFormat {
    #[serde(rename = "snapgene")]
    SnapGene,
    #[serde(rename = "genbank")]
    GenBank,
    Embl,
    Fasta,
}

#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub struct SequenceFileRecord {
    /// One-based position in the file. Names and accessions may repeat.
    pub record_number: usize,
    pub name: Option<String>,
    pub accession: Option<String>,
    pub length_bp: usize,
    pub circular: bool,
    pub feature_count: usize,
}

#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub struct SequenceFileRecordsPreview {
    pub schema: String,
    pub format: SequenceFileFormat,
    /// SHA-256 of the exact input bytes, prefixed with 'sha256:'.
    pub source_sha256: String,
    pub records: Vec<SequenceFileRecord>,
}

#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct ImportSequenceFileRecordsRequest {
    pub path: String,
    pub expected_sha256: String,
    /// Distinct one-based record numbers. Import order is the source order.
    pub record_numbers: Vec<usize>,
}
