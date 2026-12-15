//! Portable request and report for synonymous restriction-site introduction.
//!
//! The caller supplies an explicit CDS, its protein, a genetic code, and a
//! target restriction enzyme. The engine searches for codon substitutions that
//! meet the requested motif condition using individually synonymous alternatives.
//! The report separates motif checks, search limits, and optional virtual digest evidence.

use serde::{Deserialize, Serialize};

pub const REQUEST_SCHEMA: &str = "gentle.synonymous_restriction_request.v1";
pub const REPORT_SCHEMA: &str = "gentle.synonymous_restriction_report.v1";

/// Half-open interval on the coding strand, 0-based.
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct CdsInterval {
    pub start_0based: usize,
    pub end_0based_exclusive: usize,
}

/// Which change the caller wants.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum SiteChange {
    /// Introduce the enzyme's recognition site.
    Create,
    /// Remove the enzyme's recognition site.
    Destroy,
}

/// A single nucleotide substitution within the CDS.
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct CodonEdit {
    /// 0-based position in the CDS (not in the full sequence).
    pub cds_position_0based: usize,
    pub before: char,
    pub after: char,
    /// Which codon this edit belongs to (0-based codon index within the CDS).
    pub codon_index: usize,
    /// The original codon.
    pub original_codon: String,
    /// The codon in the final candidate, after all edits in this codon.
    pub modified_codon: String,
    /// The amino acid this codon encodes (must be unchanged).
    pub amino_acid: char,
}

/// One feasible candidate solution.
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct RestrictionSiteCandidate {
    /// Number of nucleotide changes needed.
    pub edit_count: usize,
    /// The individual edits, sorted by CDS position.
    pub edits: Vec<CodonEdit>,
    /// The resulting CDS sequence after all edits.
    pub modified_cds: String,
    /// Full-sequence 0-based start of the first new motif (Create) or first
    /// removed original motif (Destroy).
    pub site_position_0based: Option<usize>,
    /// Legacy field: true when the requested motif change was satisfied.
    /// For Destroy this means the motif is absent from the modified CDS.
    pub site_present: bool,
}

/// Request for synonymous restriction-site introduction or removal.
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct SynonymousRestrictionRequest {
    pub schema: String,
    /// The full sequence containing the CDS. Must be a loaded sequence ID or
    /// inline DNA. Inline sequences must be uppercase A/C/G/T.
    pub source_sequence: String,
    /// Inline flag: true means source_sequence is raw DNA, not a seq_id.
    pub inline_source: bool,
    /// The CDS interval within the source sequence.
    pub cds: CdsInterval,
    /// Expected protein sequence (without terminal stop).
    pub protein: String,
    /// NCBI translation table number (default 1).
    pub genetic_code: usize,
    /// Target enzyme by name (must exist in the active restriction catalog).
    pub enzyme_name: String,
    /// Whether to create or destroy the site.
    pub change: SiteChange,
    /// Maximum number of nucleotide edits to consider (default 3).
    pub max_edits: usize,
    /// Maximum number of candidates to return (default 20).
    pub max_candidates: usize,
    /// One-based rank in this report to compare against the original by virtual digest.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub digest_candidate_1based: Option<usize>,
}

impl Default for SynonymousRestrictionRequest {
    fn default() -> Self {
        Self {
            schema: REQUEST_SCHEMA.to_string(),
            source_sequence: String::new(),
            inline_source: false,
            cds: CdsInterval {
                start_0based: 0,
                end_0based_exclusive: 0,
            },
            protein: String::new(),
            genetic_code: 1,
            enzyme_name: String::new(),
            change: SiteChange::Create,
            max_edits: 3,
            max_candidates: 20,
            digest_candidate_1based: None,
        }
    }
}

/// Digest verification result for one candidate.
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct DigestVerification {
    /// Whether the observed cut change agrees at the reported motif start.
    pub verified: bool,
    /// Distinct 0-based forward cut boundaries observed in the original digest.
    pub original_site_positions: Vec<usize>,
    /// Distinct 0-based forward cut boundaries observed in the candidate digest.
    pub modified_site_positions: Vec<usize>,
    /// Human-readable explanation.
    pub explanation: String,
    /// Binds the comparison to a candidate in the same report.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub candidate_1based: Option<usize>,
    /// Predicted reference-strand fragment lengths, not apparent gel bands.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub original_fragment_lengths_bp: Vec<usize>,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub modified_fragment_lengths_bp: Vec<usize>,
}

/// A bound reached by the existing search, not evidence that no solution exists.
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(tag = "kind", rename_all = "snake_case", deny_unknown_fields)]
pub enum SynonymousRestrictionSearchLimit {
    CombinationLimit { edit_count: usize, limit: usize },
    CandidateLimit { limit: usize },
}

/// Report for one request, including any search bounds reached.
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct SynonymousRestrictionReport {
    pub schema: String,
    /// The original CDS sequence.
    pub original_cds: String,
    /// The enzyme recognition motif used for the search.
    pub enzyme_recognition: String,
    /// The requested change direction.
    pub change: SiteChange,
    /// Candidates found within the reported limits, sorted by edit count and position.
    pub candidates: Vec<RestrictionSiteCandidate>,
    /// Total number of codons scanned.
    pub codons_scanned: usize,
    /// Whether any candidate was found.
    pub has_solutions: bool,
    /// Limits reached. An empty list means no limit was reported within the requested edit range.
    pub search_limits: Vec<SynonymousRestrictionSearchLimit>,
    /// Read-only comparison for the explicitly requested rank, or `None` if not run.
    pub digest_verification: Option<DigestVerification>,
    /// Non-claims about biological impact.
    pub nonclaims: Vec<String>,
}

impl SynonymousRestrictionReport {
    pub fn empty(original_cds: &str, enzyme_recognition: &str, change: SiteChange) -> Self {
        Self {
            schema: REPORT_SCHEMA.to_string(),
            original_cds: original_cds.to_string(),
            enzyme_recognition: enzyme_recognition.to_string(),
            change,
            candidates: vec![],
            codons_scanned: 0,
            has_solutions: false,
            search_limits: vec![],
            digest_verification: None,
            nonclaims: vec![
                "Expression, folding, stability and function are not assessed.".to_string(),
                "Codon-usage rarity is not assessed."
                    .to_string(),
                "Candidate search uses only literal forward-strand motif matches within \
                 the CDS. Virtual digest evidence is separate and is not experimental confirmation."
                    .to_string(),
            ],
        }
    }
}
