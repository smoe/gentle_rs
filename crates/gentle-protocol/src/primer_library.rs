//! Read-only preview of existing oligos on explicitly selected project records.

use serde::{Deserialize, Serialize};
use std::collections::BTreeMap;

pub const PRIMER_LIBRARY_PREVIEW_SCHEMA: &str = "gentle.primer_library_preview.v1";
pub const PRIMER_LIBRARY_SCHEMA: &str = "gentle.primer_library.v1";
pub const PRODUCT_PRIMER_PAIR_SCHEMA: &str = "gentle.product_primer_pair.v1";
pub const MAX_PRIMER_LIBRARY_TARGETS: usize = 16;

#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct PrimerLibraryPreviewRequest {
    /// Local CSV, TSV or a supported versioned JSON document.
    #[serde(default, skip_serializing_if = "String::is_empty")]
    pub path: String,
    /// An explicitly requested lookup, mutually exclusive with a local path.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub qprimerdb: Option<QPrimerDbQuery>,
    pub seq_ids: Vec<String>,
}

/// One NCBI gene in one explicit qPrimerDB organism and reference assembly.
#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct QPrimerDbQuery {
    pub organism_key: String,
    pub ncbi_gene_id: u64,
    /// Exact NM_/XM_ accession versions, checked locally and never transmitted.
    /// If omitted, use selected records with a matching GeneID cross-reference.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub refseq_transcripts: Vec<String>,
}

#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub struct PrimerLibraryPreview {
    pub schema: String,
    pub source_sha256: String,
    pub targets: Vec<PrimerLibraryTarget>,
    pub primers: Vec<PrimerLibraryPrimerPreview>,
    /// Portable entries only. Preview placements are never saved as library facts.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub library: Option<PrimerLibrary>,
}

/// A local, portable list of supplied oligos and their source records.
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct PrimerLibrary {
    pub schema: String,
    pub name: String,
    pub entries: Vec<PrimerLibraryEntry>,
}

#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct PrimerLibraryEntry {
    pub name: String,
    pub description: Option<String>,
    pub labels: Option<String>,
    pub oligos: PrimerLibraryOligos,
    pub source: PrimerLibrarySource,
}

#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(tag = "kind", rename_all = "snake_case", deny_unknown_fields)]
pub enum PrimerLibraryOligos {
    Single {
        sequence_5_to_3: String,
    },
    Pair {
        forward_sequence_5_to_3: String,
        reverse_sequence_5_to_3: String,
    },
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum PrimerLibrarySourceKind {
    LocalTable,
    PublicDatabase,
    Literature,
    CommercialCatalogue,
    Laboratory,
    External,
}

#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct PrimerLibrarySource {
    pub kind: PrimerLibrarySourceKind,
    pub provider: Option<String>,
    pub record_id: Option<String>,
    /// Source wording, not a resolved project target.
    pub claimed_target: Option<String>,
    pub claimed_accession: Option<String>,
    /// A citation link for review, not a URL that this operation fetches.
    pub url: Option<String>,
    /// Digest of the source file when known, not proof that its claims are correct.
    pub input_sha256: Option<String>,
    /// E.g. DOI, PMID and table/supplement locator; retained as supplied.
    #[serde(default, skip_serializing_if = "BTreeMap::is_empty")]
    pub annotations: BTreeMap<String, String>,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub aliases: Vec<String>,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub validation_claims: Vec<String>,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum PrimerLibraryCitationStatus {
    Missing,
    Supplied,
}

impl PrimerLibrarySource {
    /// Report whether a citation was supplied, not whether the citation resolves.
    pub fn literature_citation_status(&self) -> Option<PrimerLibraryCitationStatus> {
        if self.kind != PrimerLibrarySourceKind::Literature {
            return None;
        }
        let supplied = |key| {
            self.annotations
                .get(key)
                .is_some_and(|value| !value.trim().is_empty())
        };
        Some(
            if (supplied("doi") || supplied("pmid")) && supplied("locator") {
                PrimerLibraryCitationStatus::Supplied
            } else {
                PrimerLibraryCitationStatus::Missing
            },
        )
    }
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
    /// One-based library entry; the two roles of a pair share this row.
    pub row: usize,
    pub name: String,
    pub description: Option<String>,
    pub labels: Option<String>,
    pub sequence_5_to_3: String,
    pub oligo_id: String,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub pair_id: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub pair_role: Option<PrimerLibraryPairRole>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub literature_citation_status: Option<PrimerLibraryCitationStatus>,
    /// One result per selected target, in request order.
    pub matches: Vec<PrimerLibraryTargetMatch>,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum PrimerLibraryPairRole {
    Forward,
    Reverse,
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

/// One supplied pair against the current bytes of one loaded DNA product.
#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct ProductPrimerPairRequest {
    pub seq_id: String,
    pub forward_sequence_5_to_3: String,
    pub reverse_sequence_5_to_3: String,
}

/// Exact, template-only matches; product rows are hypotheses, not assay validation.
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub struct ProductPrimerPairReport {
    pub schema: String,
    pub target: PrimerLibraryTarget,
    pub forward_sequence_5_to_3: String,
    pub reverse_sequence_5_to_3: String,
    pub forward_sites: Vec<PrimerLibraryPlacement>,
    pub reverse_sites: Vec<PrimerLibraryPlacement>,
    pub amplicons: Vec<ProductPrimerPairAmplicon>,
    pub non_acgt_bases: usize,
}

#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub struct ProductPrimerPairAmplicon {
    /// One-based indexes into the corresponding primer's site list.
    pub forward_site_1based: usize,
    pub reverse_site_1based: usize,
    /// Coordinates follow the stored forward strand regardless of primer role.
    pub start_0based: usize,
    /// May exceed the circular template length for a product crossing the origin.
    pub end_0based_exclusive: usize,
    pub length_bp: usize,
}
