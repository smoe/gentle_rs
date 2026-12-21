//! Portable inventory and explicit selection for bounded sequence-file imports and exports.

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

/// One verified source position, independent of the import checkbox selection.
#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct ExportSequenceFileRecordRequest {
    pub path: String,
    pub expected_sha256: String,
    /// One-based, even for files containing a single record.
    pub record_number: usize,
    /// New destination; its extension determines the writer.
    pub output: String,
    /// Optional project display set for SVG only. No implicit project selection.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub enzyme_set: Option<String>,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum SequenceFileExportFormat {
    Svg,
    #[serde(rename = "genbank")]
    GenBank,
    Embl,
}

impl SequenceFileExportFormat {
    pub fn extensions(self) -> &'static [&'static str] {
        match self {
            Self::Svg => &["svg"],
            Self::GenBank => &["gb", "gbk", "genbank"],
            Self::Embl => &["embl", "emb"],
        }
    }

    pub fn from_extension(extension: &str) -> Option<Self> {
        [Self::Svg, Self::GenBank, Self::Embl]
            .into_iter()
            .find(|format| {
                format
                    .extensions()
                    .iter()
                    .any(|ext| ext.eq_ignore_ascii_case(extension))
            })
    }
}

/// Identifies the selected input record and the bytes actually published.
#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct SequenceFileRecordExport {
    pub schema: String,
    pub source_sha256: String,
    pub source_format: SequenceFileFormat,
    pub record: SequenceFileRecord,
    pub output: String,
    pub output_format: SequenceFileExportFormat,
    pub output_sha256: String,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub enzyme_set: Option<crate::restriction_display::RestrictionDisplaySet>,
}

#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct ImportSequenceFileRecordsRequest {
    pub path: String,
    pub expected_sha256: String,
    /// Distinct one-based record numbers. Import order is the source order.
    pub record_numbers: Vec<usize>,
}
