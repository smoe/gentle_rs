//! Provenance-bound NCBI taxonomy and read-only codon-optimisation preparation.

use serde::{Deserialize, Serialize};
use std::collections::BTreeMap;

pub const QUERY_SCHEMA: &str = "gentle.ncbi_taxonomy_query.v1";
pub const REPORT_SCHEMA: &str = "gentle.ncbi_taxonomy_report.v1";
pub const PREPARE_SCHEMA: &str = "gentle.codon_optimization_preparation_request.v1";
pub const PREPARATION_SCHEMA: &str = "gentle.codon_optimization_preparation.v1";
pub const USAGE_SCHEMA: &str = "gentle.codon_usage_profile.v1";
pub const ASSESS_USAGE_REQUEST_SCHEMA: &str = "gentle.codon_usage_assessment_request.v1";
pub const ASSESS_USAGE_REPORT_SCHEMA: &str = "gentle.codon_usage_assessment.v1";

/// A local NCBI Datasets JSON/JSONL snapshot, never an implicit network request.
/// The label is caller-declared, not an authenticated NCBI release identifier.
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct TaxonomySnapshot {
    pub path: String,
    pub snapshot_label: String,
    #[serde(default)]
    pub expected_sha256: Option<String>,
}

#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct TaxonomyQuery {
    pub schema: String,
    pub snapshot: TaxonomySnapshot,
    /// Positive NCBI TaxId, or exact scientific/common name within this snapshot.
    pub query: String,
}

/// Match status describes only the supplied response/snapshot, not all taxonomy.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum TaxonomyMatchStatus {
    Resolved,
    Ambiguous,
    IncompleteSource,
    NotFound,
}

/// NCBI's primary code also covers organisms without a nucleus.
/// A compartment is required; mitochondrial/plastid codes never fall back to primary.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum GeneticCodeCompartment {
    Primary,
    Mitochondrial,
    Plastid,
    Hydrogenosome,
}

#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct TaxonomyGeneticCode {
    pub id: u32,
    pub name: String,
}

#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct TaxonomyClassification {
    pub rank: String,
    pub tax_id: u32,
    pub name: String,
}

#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct TaxonomyRecord {
    pub tax_id: u32,
    pub scientific_name: String,
    pub rank: String,
    pub common_name: Option<String>,
    pub secondary_tax_ids: Vec<u32>,
    /// Retained in provider order, without assuming its undocumented orientation.
    pub parent_tax_ids: Vec<u32>,
    pub classification: Vec<TaxonomyClassification>,
    pub genetic_codes: BTreeMap<GeneticCodeCompartment, TaxonomyGeneticCode>,
}

#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct TaxonomySource {
    pub provider: String,
    pub location: String,
    pub snapshot_label: String,
    pub sha256: String,
    pub bytes: usize,
    pub retrieved_at_unix_ms: Option<u64>,
}

/// Raw provider JSON is retained for explicit offline reuse, not auto-cached.
/// Digests establish content consistency, never provider authentication.
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct TaxonomyReport {
    pub schema: String,
    pub query: String,
    pub source: TaxonomySource,
    pub status: TaxonomyMatchStatus,
    pub match_kind: Option<String>,
    pub candidates: Vec<TaxonomyRecord>,
    pub raw_response: serde_json::Value,
    pub warnings: Vec<String>,
    pub nonclaims: Vec<String>,
}

/// Counts are supplied evidence, not inferred from taxonomy or a preferred codon.
/// All 64 uppercase DNA triplets, including stops, must be present explicitly.
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct CodonUsageProfile {
    pub schema: String,
    pub tax_id: u32,
    pub compartment: GeneticCodeCompartment,
    pub genetic_code_id: u32,
    pub source: String,
    pub version: String,
    pub derivation: String,
    #[serde(deserialize_with = "unique_counts")]
    pub counts: BTreeMap<String, u64>,
}

fn unique_counts<'de, D: serde::Deserializer<'de>>(
    deserializer: D,
) -> Result<BTreeMap<String, u64>, D::Error> {
    struct Counts;
    impl<'de> serde::de::Visitor<'de> for Counts {
        type Value = BTreeMap<String, u64>;
        fn expecting(&self, f: &mut std::fmt::Formatter) -> std::fmt::Result {
            f.write_str("at most 64 distinct codon counts")
        }
        fn visit_map<A: serde::de::MapAccess<'de>>(
            self,
            mut map: A,
        ) -> Result<Self::Value, A::Error> {
            let mut counts = BTreeMap::new();
            while let Some((codon, count)) = map.next_entry::<String, u64>()? {
                if counts.insert(codon, count).is_some() {
                    return Err(serde::de::Error::custom("Duplicate codon count"));
                }
                if counts.len() > 64 {
                    return Err(serde::de::Error::custom("Too many codon counts"));
                }
            }
            Ok(counts)
        }
    }
    deserializer.deserialize_map(Counts)
}

#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct CodonUsageInput {
    pub path: String,
    pub expected_sha256: String,
    #[serde(default, skip_serializing_if = "CodonUsageInputFormat::is_profile_json")]
    pub format: CodonUsageInputFormat,
}

/// File formats for locally supplied, digest-bound reference counts.
#[derive(Clone, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
#[serde(tag = "kind", rename_all = "snake_case", deny_unknown_fields)]
pub enum CodonUsageInputFormat {
    #[default]
    ProfileJson,
    #[serde(rename = "genscript_html")]
    GenScriptHtml {
        /// Identifies the user's capture, not a vendor database release.
        snapshot_label: String,
    },
}

impl CodonUsageInputFormat {
    fn is_profile_json(&self) -> bool {
        matches!(self, Self::ProfileJson)
    }
}

#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct CodonOptimizationPreparationRequest {
    pub schema: String,
    /// The expression host, not automatically the source organism of a CDS.
    pub host: TaxonomyQuery,
    pub compartment: GeneticCodeCompartment,
    #[serde(default)]
    pub usage_profile: Option<CodonUsageInput>,
}

#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct HostCodon {
    pub codon: String,
    /// Elongation residue; `*` means stop. No initiation/recoding inference.
    pub residue: String,
}

#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct CodonUsageAssessment {
    pub profile_sha256: String,
    pub profile: CodonUsageProfile,
    pub total_codons: u64,
    pub unobserved_codons: Vec<String>,
    pub unobserved_residues: Vec<String>,
}

/// `inputs_prepared` is not optimised DNA, designer approval or expression evidence.
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct CodonOptimizationPreparation {
    pub schema: String,
    pub host: TaxonomyReport,
    pub compartment: GeneticCodeCompartment,
    pub status: String,
    pub genetic_code: Option<TaxonomyGeneticCode>,
    pub local_genetic_code_asset_sha256: String,
    pub elongation_mapping: Vec<HostCodon>,
    pub elongation_mapping_sha256: Option<String>,
    pub usage: Option<CodonUsageAssessment>,
    pub missing_inputs: Vec<String>,
    pub optimization_performed: bool,
    pub optimizer_available: bool,
    pub nonclaims: Vec<String>,
}

/// One declared linear synthetic CDS, assessed against explicit local evidence.
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct CodonUsageAssessmentRequest {
    pub schema: String,
    pub purpose: String,
    pub target: crate::sequence_design::DnaDesignTarget,
    pub cds: crate::sequence_design::DesignInterval,
    /// Expected protein including initial M, excluding the terminal stop.
    pub protein_sequence: String,
    pub preparation: CodonOptimizationPreparationRequest,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum CodonUsageAssessmentStatus {
    Assessed,
    NotApplicable,
    ReferenceUnavailable,
    UnsupportedScope,
}

/// Integer reference counts are decimal strings on the wire, never floats.
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct CodonUsageCountRow {
    pub codon: String,
    pub residue: String,
    pub cds_occurrences: usize,
    pub reference_count: String,
    pub reference_synonym_max_count: String,
    pub reference_family_total: String,
}

/// Binds the supplied profile without duplicating all of its counts.
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct CodonUsageProfileCitation {
    pub sha256: String,
    pub source: String,
    pub version: String,
    pub derivation: String,
    pub total_reference_codons: String,
    pub unobserved_residues: Vec<String>,
}

/// Descriptive observations only, never a sequence proposal or a score.
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct CodonUsageAssessmentReport {
    pub schema: String,
    pub status: CodonUsageAssessmentStatus,
    pub reason: Option<String>,
    pub source_seq_id: Option<String>,
    pub sequence_sha256: String,
    pub cds: crate::sequence_design::DesignInterval,
    pub taxonomy_query: String,
    pub taxonomy_status: TaxonomyMatchStatus,
    pub taxonomy_source: TaxonomySource,
    pub tax_id: Option<u32>,
    pub scientific_name: Option<String>,
    pub compartment: GeneticCodeCompartment,
    pub genetic_code: Option<TaxonomyGeneticCode>,
    pub local_genetic_code_asset_sha256: String,
    pub elongation_mapping_sha256: Option<String>,
    pub profile: Option<CodonUsageProfileCitation>,
    pub start_codon: Option<String>,
    pub stop_codon: Option<String>,
    pub rows: Vec<CodonUsageCountRow>,
}
