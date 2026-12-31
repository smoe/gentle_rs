//! Feature-expert, splicing, and isoform helper routines used by engine
//! operations.
//!
//! This module keeps feature-oriented interpretation logic close together so
//! inspection/render/export operations reuse the same qualifier parsing rules.
//!
//! Look here for:
//! - feature qualifier normalization/parsing helpers
//! - splicing-reference derivation and isoform-path interpretation logic
//! - feature-centric summaries that feed both engine reports and expert views

use super::*;
use crate::attract_motifs;
use crate::ensembl_gene::{
    EnsemblGeneEntry, EnsemblGeneEntryStore, EnsemblGeneEntrySummary, EnsemblGeneTranscriptSummary,
    EnsemblRegionSequenceEntry,
    build_entry_from_rest_payloads as build_ensembl_gene_entry_from_rest_payloads,
    normalize_entry_id as normalize_ensembl_gene_entry_id,
    parse_region_sequence_json as parse_ensembl_region_sequence_json,
    resolve_query as resolve_ensembl_gene_query,
};
use crate::ensembl_protein::{
    EnsemblProteinEntry, EnsemblProteinEntrySummary, build_entry_from_rest_payloads,
    normalize_entry_id as normalize_ensembl_protein_entry_id,
    resolve_query as resolve_ensembl_query,
};
use crate::exon_frame::exon_cds_phase_cues;
use crate::uniprot::{
    UniprotEnsemblXref, UniprotFeature, UniprotFeatureProjection, parse_alternative_products,
};
use crate::{AMINO_ACIDS, amino_acids::STOP_CODON};
use gentle_protocol::{
    AttractPwmMappingPolicy, AttractRegionClass, AttractSpeciesMatchMode,
    AttractSplicingEvidenceHitRow, AttractSplicingEvidencePolicySummary,
    AttractSplicingEvidenceSettings, AttractSplicingEvidenceSummaryRow,
    AttractSplicingEvidenceView, IsoformExpressionMatrix, IsoformExpressionRow,
    SplicingIntronSignal,
};

const DEFAULT_DBSNP_REFSNP_ENDPOINT: &str =
    "https://api.ncbi.nlm.nih.gov/variation/v0/refsnp/{refsnp_id}";
const DBSNP_REFSNP_ENV_VAR: &str = "GENTLE_NCBI_DBSNP_REFSNP_URL";
const DEFAULT_ENSEMBL_REST_ENDPOINT: &str = "https://rest.ensembl.org";
const ENSEMBL_REST_BASE_ENV_VAR: &str = "GENTLE_ENSEMBL_REST_BASE_URL";
const ATTRACT_SPLICING_EVIDENCE_SCHEMA: &str = "gentle.attract_splicing_evidence.v1";

#[derive(Debug, Clone, PartialEq, Eq)]
pub(super) struct DbsnpResolvedPlacement {
    pub rs_id: String,
    pub chromosome: String,
    pub chromosome_display: String,
    pub position_1based: usize,
    pub assembly_name: Option<String>,
    pub gene_symbols: Vec<String>,
    pub reference_allele: Option<String>,
    pub alternate_alleles: Vec<String>,
    pub spdi_alleles: Vec<serde_json::Value>,
    pub requested_assembly_family: Option<String>,
    pub used_assembly_fallback: bool,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
/// Comparison of a selected SPDI reference span with the extracted DNA.
/// Missing, ambiguous or cropped bases are unavailable, never a mismatch claim.
pub(super) enum DbsnpReferenceCheck {
    Match,
    Mismatch,
    Unavailable,
}

impl DbsnpReferenceCheck {
    pub(super) fn as_str(self) -> &'static str {
        match self {
            Self::Match => "match",
            Self::Mismatch => "mismatch",
            Self::Unavailable => "unavailable",
        }
    }
}

impl DbsnpResolvedPlacement {
    pub(super) fn is_snv(&self) -> bool {
        let single_base = |value: &str| {
            value.len() == 1
                && matches!(
                    value.as_bytes()[0].to_ascii_uppercase(),
                    b'A' | b'C' | b'G' | b'T'
                )
        };
        self.reference_allele.as_deref().is_some_and(single_base)
            && self
                .alternate_alleles
                .iter()
                .all(|value| single_base(value))
            && !self.spdi_alleles.is_empty()
            && self.spdi_alleles.iter().all(|spdi| {
                ["deleted_sequence", "inserted_sequence"]
                    .iter()
                    .all(|field| {
                        spdi.get(*field)
                            .and_then(|value| value.as_str())
                            .is_some_and(single_base)
                    })
            })
    }

    pub(super) fn assembly_check(&self) -> &'static str {
        if !self.used_assembly_fallback
            && self
                .requested_assembly_family
                .as_deref()
                .is_some_and(|requested| {
                    self.assembly_name
                        .as_deref()
                        .and_then(GentleEngine::dbsnp_assembly_family_token)
                        .as_deref()
                        == Some(requested)
                })
        {
            "match"
        } else {
            "unavailable"
        }
    }

    pub(super) fn reference_check(
        &self,
        sequence: &[u8],
        local_start_0based: usize,
    ) -> DbsnpReferenceCheck {
        let Some(reference) = self.reference_allele.as_deref().filter(|value| {
            !value.is_empty()
                && value
                    .bytes()
                    .all(|base| matches!(base, b'A' | b'C' | b'G' | b'T'))
        }) else {
            return DbsnpReferenceCheck::Unavailable;
        };
        let Some(end) = local_start_0based.checked_add(reference.len()) else {
            return DbsnpReferenceCheck::Unavailable;
        };
        let Some(observed) = sequence.get(local_start_0based..end) else {
            return DbsnpReferenceCheck::Unavailable;
        };
        if !observed
            .iter()
            .all(|base| matches!(base.to_ascii_uppercase(), b'A' | b'C' | b'G' | b'T'))
        {
            return DbsnpReferenceCheck::Unavailable;
        }
        if observed.eq_ignore_ascii_case(reference.as_bytes()) {
            DbsnpReferenceCheck::Match
        } else {
            DbsnpReferenceCheck::Mismatch
        }
    }
}

#[derive(Clone)]
struct DerivedProteinExpertTranscript {
    transcript_id: String,
    transcript_label: String,
    transcript_feature_id: usize,
    is_reverse: bool,
    transcript_exons_1based: Vec<(usize, usize)>,
    genomic_cds_ranges_1based: Vec<(usize, usize)>,
    intron_ranges_1based: Vec<(usize, usize)>,
    cds_to_protein_segments: Vec<IsoformArchitectureCdsAaSegment>,
    derivation: Option<TranscriptProteinDerivation>,
}

#[derive(Clone)]
pub(crate) struct ExternalProteinOpinionAaSegment {
    pub(crate) aa_start: usize,
    pub(crate) aa_end: usize,
    pub(crate) genomic_start_1based: usize,
    pub(crate) genomic_end_1based: usize,
}

#[derive(Clone)]
pub(crate) struct ExternalProteinOpinionFeatureProjection {
    pub(crate) feature_key: String,
    pub(crate) feature_note: Option<String>,
    pub(crate) genomic_segments: Vec<ExternalProteinOpinionAaSegment>,
}

#[derive(Clone)]
pub(crate) struct ExternalProteinOpinionTranscript {
    pub(crate) transcript_id: String,
    pub(crate) transcript_feature_id: Option<usize>,
    pub(crate) strand: String,
    pub(crate) aa_segments: Vec<ExternalProteinOpinionAaSegment>,
    pub(crate) feature_projections: Vec<ExternalProteinOpinionFeatureProjection>,
}

#[derive(Clone)]
pub(crate) struct ExternalProteinOpinionViewSource {
    pub(crate) source: gentle_protocol::ProteinExternalOpinionSource,
    pub(crate) source_id: String,
    pub(crate) source_label: String,
    pub(crate) panel_source_label: String,
    pub(crate) transcript_id_filter: Option<String>,
    pub(crate) gene_symbol_hint: Option<String>,
    pub(crate) expected_length_aa: Option<usize>,
    pub(crate) feature_inventory_keys: Vec<String>,
    pub(crate) warnings: Vec<String>,
    pub(crate) transcripts: Vec<ExternalProteinOpinionTranscript>,
}

#[derive(Clone)]
enum ExternalProteinOpinionProvider<'a> {
    #[allow(dead_code)]
    Materialized(ExternalProteinOpinionViewSource),
    UniprotProjection {
        projection: &'a UniprotGenomeProjection,
        entry: &'a UniprotEntry,
    },
}

impl ExternalProteinOpinionProvider<'_> {
    fn transcript_id_filter(&self) -> Option<&str> {
        match self {
            Self::Materialized(source) => source.transcript_id_filter.as_deref(),
            Self::UniprotProjection { projection, .. } => {
                projection.transcript_id_filter.as_deref()
            }
        }
    }
}

impl GentleEngine {
    pub(super) fn normalize_dbsnp_rs_id(raw: &str) -> Result<(String, String), EngineError> {
        let trimmed = raw.trim();
        if trimmed.is_empty() {
            return Err(EngineError {
                code: ErrorCode::InvalidInput,
                message: "dbSNP rs_id cannot be empty".to_string(),

                cause_chain: vec![],
            });
        }
        let numeric = trimmed
            .strip_prefix("rs")
            .or_else(|| trimmed.strip_prefix("RS"))
            .or_else(|| trimmed.strip_prefix("Rs"))
            .or_else(|| trimmed.strip_prefix("rS"))
            .unwrap_or(trimmed)
            .trim();
        if numeric.is_empty() || !numeric.chars().all(|ch| ch.is_ascii_digit()) {
            return Err(EngineError {
                code: ErrorCode::InvalidInput,
                message: format!(
                    "Invalid dbSNP rs_id '{}' (expected digits or an rs-prefixed identifier such as rs9923231)",
                    raw
                ),

                cause_chain: vec![],
            });
        }
        Ok((format!("rs{numeric}"), numeric.to_string()))
    }

    pub(super) fn dbsnp_refsnp_url(refsnp_id: &str) -> String {
        let template = std::env::var(DBSNP_REFSNP_ENV_VAR)
            .ok()
            .filter(|value| !value.trim().is_empty())
            .unwrap_or_else(|| DEFAULT_DBSNP_REFSNP_ENDPOINT.to_string());
        if template.contains("{refsnp_id}") || template.contains("{rs_id}") {
            return template
                .replace("{refsnp_id}", refsnp_id)
                .replace("{rs_id}", refsnp_id);
        }
        if template.ends_with('/') {
            return format!("{template}{refsnp_id}");
        }
        template
    }

    fn json_scalar_to_string(value: &serde_json::Value) -> Option<String> {
        value
            .as_str()
            .map(|raw| raw.to_string())
            .or_else(|| value.as_u64().map(|raw| raw.to_string()))
            .or_else(|| value.as_i64().map(|raw| raw.to_string()))
    }

    fn dbsnp_assembly_family_token(raw: &str) -> Option<String> {
        let token = raw.trim();
        if token.is_empty() {
            return None;
        }
        for chunk in token.split(|c: char| !c.is_ascii_alphanumeric() && c != '.') {
            let lower = chunk.to_ascii_lowercase();
            if lower.is_empty() {
                continue;
            }
            let core = lower
                .split_once(".p")
                .map(|(prefix, _)| prefix)
                .unwrap_or(lower.as_str())
                .trim();
            if core.is_empty() {
                continue;
            }
            let has_alpha = core.chars().any(|c| c.is_ascii_alphabetic());
            let has_digit = core.chars().any(|c| c.is_ascii_digit());
            if has_alpha && has_digit {
                return Some(core.to_string());
            }
        }
        None
    }

    fn dbsnp_accession_chromosome_alias(raw: &str) -> Option<String> {
        let trimmed = raw.trim();
        if trimmed.is_empty() {
            return None;
        }
        let upper = trimmed.to_ascii_uppercase();
        let without_version = upper.split('.').next().unwrap_or(&upper);
        let suffix = without_version
            .strip_prefix("NC_")
            .or_else(|| without_version.strip_prefix("CM"))
            .unwrap_or(without_version)
            .trim_start_matches('0');
        if suffix.is_empty() || !suffix.chars().all(|ch| ch.is_ascii_digit()) {
            return None;
        }
        Some(match suffix {
            "23" => "X".to_string(),
            "24" => "Y".to_string(),
            "12920" => "MT".to_string(),
            other => other.to_string(),
        })
    }

    fn dbsnp_collect_gene_symbols(document: &serde_json::Value) -> Vec<String> {
        let mut symbols = std::collections::BTreeSet::new();
        let allele_annotations = document
            .get("primary_snapshot_data")
            .and_then(|value| value.get("allele_annotations"))
            .and_then(|value| value.as_array())
            .cloned()
            .unwrap_or_default();
        for allele_annotation in allele_annotations {
            let assembly_annotations = allele_annotation
                .get("assembly_annotation")
                .and_then(|value| value.as_array())
                .cloned()
                .unwrap_or_default();
            for assembly_annotation in assembly_annotations {
                let genes = assembly_annotation
                    .get("genes")
                    .and_then(|value| value.as_array())
                    .cloned()
                    .unwrap_or_default();
                for gene in genes {
                    for key in ["locus", "name", "symbol"] {
                        if let Some(symbol) = gene
                            .get(key)
                            .and_then(Self::json_scalar_to_string)
                            .map(|value| value.trim().to_string())
                            .filter(|value| !value.is_empty())
                        {
                            symbols.insert(symbol);
                        }
                    }
                }
            }
        }
        symbols.into_iter().collect()
    }

    pub(super) fn fetch_dbsnp_refsnp_text(
        refsnp_id: &str,
    ) -> Result<(String, String), EngineError> {
        let source_url = Self::dbsnp_refsnp_url(refsnp_id);
        let text = if let Some(path) = source_url.strip_prefix("file://") {
            std::fs::read_to_string(path).map_err(|e| EngineError {
                code: ErrorCode::Io,
                message: format!(
                    "Could not read dbSNP source file '{}' for rs{}: {e}",
                    path, refsnp_id
                ),

                cause_chain: vec![],
            })?
        } else {
            let client = reqwest::blocking::Client::builder()
                .timeout(Duration::from_secs(45))
                .build()
                .map_err(|e| EngineError {
                    code: ErrorCode::Io,
                    message: format!("Could not create dbSNP HTTP client: {e}"),

                    cause_chain: vec![],
                })?;
            let response = client.get(&source_url).send().map_err(|e| EngineError {
                code: ErrorCode::Io,
                message: format!(
                    "Could not fetch dbSNP refSNP '{}' from '{}': {e}",
                    refsnp_id, source_url
                ),

                cause_chain: vec![],
            })?;
            if !response.status().is_success() {
                let status = response.status();
                let detail = if status == reqwest::StatusCode::NOT_FOUND {
                    format!(
                        "dbSNP refSNP '{}' was not found (HTTP {}) at '{}'",
                        refsnp_id, status, source_url
                    )
                } else {
                    format!(
                        "dbSNP refSNP '{}' returned HTTP status {} at '{}'",
                        refsnp_id, status, source_url
                    )
                };
                return Err(EngineError {
                    code: ErrorCode::NotFound,
                    message: detail,

                    cause_chain: vec![],
                });
            }
            response.text().map_err(|e| EngineError {
                code: ErrorCode::Io,
                message: format!(
                    "Could not read dbSNP response body for rs{}: {e}",
                    refsnp_id
                ),

                cause_chain: vec![],
            })?
        };
        Ok((source_url, text))
    }

    pub(super) fn parse_dbsnp_refsnp_json(
        refsnp_id: &str,
        text: &str,
    ) -> Result<serde_json::Value, EngineError> {
        let document =
            serde_json::from_str::<serde_json::Value>(text).map_err(|e| EngineError {
                code: ErrorCode::InvalidInput,
                message: format!(
                    "Could not parse dbSNP response JSON for rs{}: {e}",
                    refsnp_id
                ),

                cause_chain: vec![],
            })?;
        if let Some(error_text) = document
            .get("error")
            .and_then(Self::json_scalar_to_string)
            .or_else(|| {
                document
                    .get("error")
                    .and_then(|value| value.get("message"))
                    .and_then(Self::json_scalar_to_string)
            })
        {
            return Err(EngineError {
                code: ErrorCode::NotFound,
                message: format!(
                    "dbSNP refSNP '{}' returned error: {}",
                    refsnp_id, error_text
                ),

                cause_chain: vec![],
            });
        }
        Ok(document)
    }

    pub(super) fn resolve_dbsnp_primary_placement(
        document: &serde_json::Value,
        requested_rs_id: &str,
        requested_assembly_family: Option<&str>,
    ) -> Result<DbsnpResolvedPlacement, EngineError> {
        let resolved_rs_id = document
            .get("refsnp_id")
            .and_then(Self::json_scalar_to_string)
            .map(|value| format!("rs{}", value.trim().trim_start_matches("rs")))
            .unwrap_or_else(|| requested_rs_id.to_string());
        let requested_family = requested_assembly_family
            .map(str::trim)
            .filter(|value| !value.is_empty())
            .map(|value| value.to_ascii_lowercase());
        let placements = document
            .get("primary_snapshot_data")
            .and_then(|value| value.get("placements_with_allele"))
            .and_then(|value| value.as_array())
            .ok_or_else(|| EngineError {
                code: ErrorCode::NotFound,
                message: format!(
                    "dbSNP record '{}' does not include any primary genomic placements",
                    resolved_rs_id
                ),

                cause_chain: vec![],
            })?;
        let mut available_assemblies = std::collections::BTreeSet::new();
        let mut available_families = std::collections::BTreeSet::new();
        let mut best: Option<(usize, DbsnpResolvedPlacement)> = None;
        for placement in placements {
            let placement_seq_id = placement
                .get("seq_id")
                .and_then(Self::json_scalar_to_string)
                .unwrap_or_default();
            let traits = placement
                .get("placement_annot")
                .and_then(|value| value.get("seq_id_traits_by_assembly"))
                .and_then(|value| value.as_array())
                .cloned()
                .unwrap_or_default();
            let mut best_trait_score = 0usize;
            let mut matched_assembly_name: Option<String> = None;
            for assembly_trait in traits {
                let is_chromosome = assembly_trait
                    .get("is_chromosome")
                    .and_then(|value| value.as_bool())
                    .unwrap_or(false);
                if !is_chromosome {
                    continue;
                }
                let assembly_name = assembly_trait
                    .get("assembly_name")
                    .and_then(Self::json_scalar_to_string);
                if let Some(name) = assembly_name.as_ref() {
                    available_assemblies.insert(name.clone());
                    if let Some(family) = Self::dbsnp_assembly_family_token(name) {
                        available_families.insert(family);
                    }
                }
                if let Some(requested_family) = requested_family.as_deref()
                    && assembly_name
                        .as_deref()
                        .and_then(Self::dbsnp_assembly_family_token)
                        .as_deref()
                        != Some(requested_family)
                {
                    continue;
                }
                let mut score = 0usize;
                if placement
                    .get("is_ptlp")
                    .and_then(|value| value.as_bool())
                    .unwrap_or(false)
                {
                    score += 8;
                }
                if assembly_trait
                    .get("is_top_level")
                    .and_then(|value| value.as_bool())
                    .unwrap_or(false)
                {
                    score += 4;
                }
                if !assembly_trait
                    .get("is_alt")
                    .and_then(|value| value.as_bool())
                    .unwrap_or(false)
                {
                    score += 2;
                }
                if !assembly_trait
                    .get("is_patch")
                    .and_then(|value| value.as_bool())
                    .unwrap_or(false)
                {
                    score += 1;
                }
                if matched_assembly_name.is_none() || score > best_trait_score {
                    best_trait_score = score;
                    matched_assembly_name = assembly_name;
                }
            }
            if requested_family.is_some() && matched_assembly_name.is_none() {
                continue;
            }
            if requested_family.is_none()
                && matched_assembly_name.is_none()
                && placement_seq_id.is_empty()
            {
                continue;
            }
            let allele_spdis = placement
                .get("alleles")
                .and_then(|value| value.as_array())
                .map(|alleles| {
                    alleles
                        .iter()
                        .filter_map(|allele| {
                            let spdi = allele.get("allele")?.get("spdi")?;
                            let position = spdi.get("position")?.as_u64()?;
                            let seq_id = spdi.get("seq_id").and_then(Self::json_scalar_to_string);
                            let deleted_sequence = spdi
                                .get("deleted_sequence")
                                .and_then(Self::json_scalar_to_string)
                                .unwrap_or_default()
                                .to_ascii_uppercase();
                            let inserted_sequence = spdi
                                .get("inserted_sequence")
                                .and_then(Self::json_scalar_to_string)
                                .unwrap_or_default()
                                .to_ascii_uppercase();
                            Some((
                                position as usize,
                                seq_id.unwrap_or_default(),
                                deleted_sequence,
                                inserted_sequence,
                                spdi.clone(),
                            ))
                        })
                        .collect::<Vec<_>>()
                })
                .unwrap_or_default();
            let (position_0based, spdi_seq_id, reference, _, _) =
                allele_spdis.first().cloned().ok_or_else(|| EngineError {
                    code: ErrorCode::NotFound,
                    message: format!(
                        "dbSNP record '{}' does not include chromosome-position allele coordinates",
                        resolved_rs_id
                    ),

                    cause_chain: vec![],
                })?;
            let reference_allele = (!reference.is_empty()).then_some(reference.clone());
            let mut alternate_alleles = allele_spdis
                .iter()
                .filter(|(position, seq_id, deleted, _, _)| {
                    *position == position_0based && *seq_id == spdi_seq_id && *deleted == reference
                })
                .filter_map(|(_, _, deleted, inserted, _)| {
                    (inserted != deleted).then_some(inserted.clone())
                })
                .collect::<Vec<_>>();
            alternate_alleles.sort();
            alternate_alleles.dedup();
            let chromosome = if spdi_seq_id.trim().is_empty() {
                placement_seq_id.clone()
            } else {
                spdi_seq_id
            };
            let overall_score = best_trait_score;
            let is_better = best
                .as_ref()
                .map(|(score, ..)| overall_score > *score)
                .unwrap_or(true);
            if is_better {
                best = Some((
                    overall_score,
                    DbsnpResolvedPlacement {
                        rs_id: resolved_rs_id.clone(),
                        chromosome,
                        chromosome_display: Self::dbsnp_accession_chromosome_alias(
                            &placement_seq_id,
                        )
                        .unwrap_or_else(|| placement_seq_id.clone()),
                        assembly_name: matched_assembly_name,
                        position_1based: position_0based.saturating_add(1),
                        gene_symbols: vec![],
                        reference_allele,
                        alternate_alleles,
                        spdi_alleles: allele_spdis
                            .into_iter()
                            .map(|(_, _, _, _, raw)| raw)
                            .collect(),
                        requested_assembly_family: requested_family.clone(),
                        used_assembly_fallback: false,
                    },
                ));
            }
            if best_trait_score >= 15 {
                // Prefer the first strong top-level chromosome placement that matches the requested assembly.
                break;
            }
        }
        let Some((_, mut resolved)) = best else {
            if let Some(requested_family) = requested_family.as_deref()
                && !available_families.contains(requested_family)
            {
                let mut fallback =
                    Self::resolve_dbsnp_primary_placement(document, requested_rs_id, None)?;
                fallback.requested_assembly_family = Some(requested_family.to_string());
                fallback.used_assembly_fallback = true;
                return Ok(fallback);
            }
            let available = if available_assemblies.is_empty() {
                "none reported".to_string()
            } else {
                available_assemblies
                    .into_iter()
                    .collect::<Vec<_>>()
                    .join(", ")
            };
            let detail = if let Some(requested_family) = requested_family.as_deref() {
                format!(
                    "dbSNP record '{}' has no top-level chromosome placement matching assembly family '{}' (available assemblies: {})",
                    resolved_rs_id, requested_family, available
                )
            } else {
                format!(
                    "dbSNP record '{}' has no usable top-level chromosome placement",
                    resolved_rs_id
                )
            };
            return Err(EngineError {
                code: ErrorCode::NotFound,
                message: detail,

                cause_chain: vec![],
            });
        };
        resolved.gene_symbols = Self::dbsnp_collect_gene_symbols(document);
        Ok(resolved)
    }

    pub(super) fn feature_qualifier_text(
        feature: &gb_io::seq::Feature,
        key: &str,
    ) -> Option<String> {
        feature
            .qualifier_values(key)
            .map(|value| value.split_whitespace().collect::<Vec<_>>().join(" "))
            .map(|value| value.trim().to_string())
            .find(|value| !value.is_empty())
    }

    pub(super) fn feature_qualifier_f64(feature: &gb_io::seq::Feature, key: &str) -> Option<f64> {
        feature
            .qualifier_values(key)
            .next()
            .and_then(|v| v.trim().parse::<f64>().ok())
    }

    pub(super) fn first_nonempty_feature_qualifier(
        feature: &gb_io::seq::Feature,
        keys: &[&str],
    ) -> Option<String> {
        for key in keys {
            if let Some(value) = Self::feature_qualifier_text(feature, key) {
                return Some(value);
            }
        }
        None
    }

    pub(super) fn serialize_ranges_1based(ranges: &[(usize, usize)]) -> Option<String> {
        let parts = ranges
            .iter()
            .filter_map(|(start, end)| {
                (*start > 0 && *end >= *start).then_some(format!("{start}-{end}"))
            })
            .collect::<Vec<_>>();
        (!parts.is_empty()).then_some(parts.join(","))
    }

    pub(super) fn parse_ranges_1based(raw: &str) -> Vec<(usize, usize)> {
        let mut out = vec![];
        for token in raw.split(',') {
            let trimmed = token.trim();
            if trimmed.is_empty() {
                continue;
            }
            let mut pieces = trimmed.splitn(2, '-');
            let Some(start_raw) = pieces.next() else {
                continue;
            };
            let Some(end_raw) = pieces.next() else {
                continue;
            };
            let Ok(start) = start_raw.trim().parse::<usize>() else {
                continue;
            };
            let Ok(end) = end_raw.trim().parse::<usize>() else {
                continue;
            };
            if start == 0 || end < start {
                continue;
            }
            out.push((start, end));
        }
        out.sort_unstable_by(|a, b| a.0.cmp(&b.0).then(a.1.cmp(&b.1)));
        out.dedup();
        out
    }

    pub(super) fn feature_qualifier_ranges_0based(
        feature: &gb_io::seq::Feature,
        key: &str,
    ) -> Vec<(usize, usize)> {
        Self::feature_qualifier_text(feature, key)
            .map(|raw| {
                Self::parse_ranges_1based(&raw)
                    .into_iter()
                    .map(|(start_1based, end_1based)| (start_1based - 1, end_1based))
                    .collect::<Vec<_>>()
            })
            .unwrap_or_default()
    }

    pub(super) fn is_tfbs_feature(feature: &gb_io::seq::Feature) -> bool {
        matches!(
            feature.kind.to_string().to_ascii_uppercase().as_str(),
            "TFBS" | "TF_BINDING_SITE" | "PROTEIN_BIND"
        )
    }

    pub(super) fn feature_display_label(
        feature: &gb_io::seq::Feature,
        feature_id: usize,
    ) -> String {
        let fallback = format!("{} #{}", feature.kind, feature_id + 1);
        let label = Self::first_nonempty_feature_qualifier(
            feature,
            &[
                "label",
                "name",
                "standard_name",
                "gene",
                "protein_id",
                "product",
                "region_name",
                "bound_moiety",
            ],
        )
        .unwrap_or(fallback);
        let trimmed = label.trim();
        if trimmed.is_empty() {
            format!("{} #{}", feature.kind, feature_id + 1)
        } else {
            trimmed.to_string()
        }
    }

    pub(super) fn feature_transcript_display_label(
        feature: &gb_io::seq::Feature,
        feature_id: usize,
    ) -> String {
        let fallback = format!("{} #{}", feature.kind, feature_id + 1);
        let label = Self::first_nonempty_feature_qualifier(
            feature,
            &[
                "product",
                "label",
                "name",
                "standard_name",
                "transcript_id",
                "gene",
                "gene_id",
                "locus_tag",
            ],
        )
        .unwrap_or(fallback);
        let trimmed = label.trim();
        if trimmed.is_empty() {
            format!("{} #{}", feature.kind, feature_id + 1)
        } else {
            trimmed.to_string()
        }
    }

    pub(super) fn normalize_column_frequencies(counts: [f64; 4]) -> [f64; 4] {
        let total = counts
            .iter()
            .copied()
            .map(|v| if v.is_finite() && v > 0.0 { v } else { 0.0 })
            .sum::<f64>();
        if total <= 0.0 {
            [0.25_f64, 0.25_f64, 0.25_f64, 0.25_f64]
        } else {
            [
                (counts[0].max(0.0) / total).clamp(0.0, 1.0),
                (counts[1].max(0.0) / total).clamp(0.0, 1.0),
                (counts[2].max(0.0) / total).clamp(0.0, 1.0),
                (counts[3].max(0.0) / total).clamp(0.0, 1.0),
            ]
        }
    }

    pub(super) fn information_content_bits(frequencies: &[f64; 4]) -> f64 {
        let entropy = frequencies
            .iter()
            .copied()
            .filter(|p| *p > 0.0)
            .map(|p| -p * p.log2())
            .sum::<f64>();
        (2.0 - entropy).clamp(0.0, 2.0)
    }

    pub(super) fn resolve_tfbs_scoring_motif(
        feature: &gb_io::seq::Feature,
    ) -> Result<(String, Option<String>, Vec<[f64; 4]>), EngineError> {
        let label = Self::feature_qualifier_text(feature, "label");
        let mut tokens = vec![];
        if let Some(tf_id) = Self::feature_qualifier_text(feature, "tf_id") {
            tokens.push(tf_id);
        }
        if let Some(bound) = Self::first_nonempty_feature_qualifier(
            feature,
            &["bound_moiety", "standard_name", "gene", "name"],
        ) {
            tokens.push(bound);
        }
        if let Some(raw_label) = label {
            let trimmed = raw_label.trim().to_string();
            if !trimmed.is_empty() {
                tokens.push(trimmed.clone());
                let label_upper = trimmed.to_ascii_uppercase();
                if let Some(stripped) = label_upper.strip_prefix("TFBS ") {
                    tokens.push(stripped.trim().to_string());
                }
            }
        }

        let mut last_error: Option<EngineError> = None;
        for token in tokens {
            if token.trim().is_empty() {
                continue;
            }
            match Self::resolve_tf_motif_for_scoring(&token) {
                Ok((tf_id, tf_name, _, matrix_counts)) => {
                    return Ok((tf_id, tf_name, matrix_counts));
                }
                Err(err) => {
                    last_error = Some(err);
                }
            }
        }
        Err(last_error.unwrap_or(EngineError {
            code: ErrorCode::InvalidInput,
            message:
                "Could not resolve TF motif for feature (missing tf_id/label resolvable in motif registry)"
                    .to_string(),
            cause_chain: vec![],}))
    }

    pub(super) fn build_tfbs_expert_view(
        &self,
        seq_id: &str,
        feature_id: usize,
    ) -> Result<TfbsExpertView, EngineError> {
        let dna = self
            .state
            .sequences
            .get(seq_id)
            .ok_or_else(|| EngineError {
                code: ErrorCode::NotFound,
                message: format!("Sequence '{seq_id}' not found"),

                cause_chain: vec![],
            })?;
        let feature = dna.features().get(feature_id).ok_or_else(|| EngineError {
            code: ErrorCode::NotFound,
            message: format!(
                "Feature id '{}' was not found in sequence '{}'",
                feature_id, seq_id
            ),

            cause_chain: vec![],
        })?;
        if !Self::is_tfbs_feature(feature) {
            return Err(EngineError {
                code: ErrorCode::InvalidInput,
                message: format!(
                    "Feature '{}' in '{}' is not a TFBS/protein-bind feature",
                    feature_id, seq_id
                ),

                cause_chain: vec![],
            });
        }
        let (from, _to) = feature.location.find_bounds().map_err(|e| EngineError {
            code: ErrorCode::InvalidInput,
            message: format!("Could not read TFBS feature range: {e}"),

            cause_chain: vec![],
        })?;
        if from < 0 {
            return Err(EngineError {
                code: ErrorCode::InvalidInput,
                message: "TFBS feature has negative range bounds".to_string(),

                cause_chain: vec![],
            });
        }

        let (tf_id, tf_name, matrix_counts) = Self::resolve_tfbs_scoring_motif(feature)?;
        if matrix_counts.is_empty() {
            return Err(EngineError {
                code: ErrorCode::InvalidInput,
                message: format!("Resolved motif '{tf_id}' has empty matrix"),

                cause_chain: vec![],
            });
        }
        let motif_length = matrix_counts.len();
        let start = from as usize;
        let end = start.saturating_add(motif_length);
        let mut matched_bytes = dna.get_range_safe(start..end).ok_or_else(|| EngineError {
            code: ErrorCode::InvalidInput,
            message: format!(
                "TFBS window {}..{} for feature '{}' exceeds sequence bounds",
                start + 1,
                end,
                feature_id
            ),

            cause_chain: vec![],
        })?;
        let is_reverse = feature_is_reverse(feature);
        if is_reverse {
            matched_bytes = Self::reverse_complement_bytes(&matched_bytes);
        }
        let matched_sequence = String::from_utf8_lossy(&matched_bytes).to_ascii_uppercase();

        let (llr_matrix, true_log_odds_matrix) = Self::prepare_scoring_matrices(&matrix_counts);
        let mut columns: Vec<TfbsExpertColumn> = Vec::with_capacity(motif_length);
        for idx in 0..motif_length {
            let counts = matrix_counts[idx];
            let frequencies = Self::normalize_column_frequencies(counts);
            let information_content_bits = Self::information_content_bits(&frequencies);
            let match_base = matched_bytes
                .get(idx)
                .map(|b| (*b as char).to_ascii_uppercase());
            let match_idx = matched_bytes.get(idx).and_then(|b| Self::base_to_idx(*b));
            let (match_frequency, llr_bits, true_log_odds_bits) = if let Some(base_idx) = match_idx
            {
                (
                    Some(frequencies[base_idx]),
                    Some(llr_matrix[idx][base_idx]),
                    Some(true_log_odds_matrix[idx][base_idx]),
                )
            } else {
                (None, None, None)
            };
            columns.push(TfbsExpertColumn {
                index_1based: idx + 1,
                counts,
                frequencies,
                information_content_bits,
                match_base,
                match_frequency,
                llr_bits,
                true_log_odds_bits,
                llr_rank_desc: None,
            });
        }

        let mut ranked = columns
            .iter()
            .enumerate()
            .filter_map(|(idx, col)| col.llr_bits.map(|score| (idx, score)))
            .collect::<Vec<_>>();
        ranked.sort_by(|a, b| b.1.total_cmp(&a.1).then_with(|| a.0.cmp(&b.0)));
        for (rank_idx, (col_idx, _)) in ranked.iter().enumerate() {
            if let Some(col) = columns.get_mut(*col_idx) {
                col.llr_rank_desc = Some(rank_idx + 1);
            }
        }

        let llr_from_columns = columns.iter().filter_map(|col| col.llr_bits).sum::<f64>();
        let true_log_odds_from_columns = columns
            .iter()
            .filter_map(|col| col.true_log_odds_bits)
            .sum::<f64>();
        let llr_total_bits =
            Self::feature_qualifier_f64(feature, "llr_bits").or(Some(llr_from_columns));
        let llr_quantile = Self::feature_qualifier_f64(feature, "llr_quantile");
        let true_log_odds_total_bits = Self::feature_qualifier_f64(feature, "true_log_odds_bits")
            .or_else(|| Self::feature_qualifier_f64(feature, "log_odds_ratio_bits"))
            .or(Some(true_log_odds_from_columns));
        let true_log_odds_quantile = Self::feature_qualifier_f64(feature, "true_log_odds_quantile")
            .or_else(|| Self::feature_qualifier_f64(feature, "log_odds_ratio_quantile"));

        Ok(TfbsExpertView {
            seq_id: seq_id.to_string(),
            feature_id,
            feature_label: Self::feature_display_label(feature, feature_id),
            tf_id,
            tf_name,
            strand: if is_reverse {
                "-".to_string()
            } else {
                "+".to_string()
            },
            start_1based: start + 1,
            end_1based: end,
            motif_length,
            matched_sequence,
            llr_total_bits,
            llr_quantile,
            true_log_odds_total_bits,
            true_log_odds_quantile,
            instruction: TFBS_EXPERT_INSTRUCTION.to_string(),
            columns,
        })
    }

    pub(super) fn resolve_restriction_site_target(
        &self,
        seq_id: &str,
        cut_pos_1based: usize,
        enzyme: Option<&str>,
        recognition_start_1based: Option<usize>,
        recognition_end_1based: Option<usize>,
    ) -> Result<(RestrictionEnzymeKey, Vec<String>, Option<String>), EngineError> {
        if cut_pos_1based == 0 {
            return Err(EngineError {
                code: ErrorCode::InvalidInput,
                message: "Restriction-site cut_pos_1based must be >= 1".to_string(),

                cause_chain: vec![],
            });
        }
        let dna = self
            .state
            .sequences
            .get(seq_id)
            .ok_or_else(|| EngineError {
                code: ErrorCode::NotFound,
                message: format!("Sequence '{seq_id}' not found"),

                cause_chain: vec![],
            })?;
        let enzyme_filter = enzyme
            .map(str::trim)
            .filter(|v| !v.is_empty())
            .map(|v| v.to_ascii_uppercase());
        let mut candidates: Vec<(RestrictionEnzymeKey, Vec<String>)> = Vec::new();
        for (key, names) in dna.restriction_enzyme_groups() {
            if key.pos() < 0 || (key.pos() as usize + 1) != cut_pos_1based {
                continue;
            }
            if let Some(start) = recognition_start_1based
                && (key.from() < 0 || (key.from() as usize + 1) != start)
            {
                continue;
            }
            if let Some(end) = recognition_end_1based
                && (key.to() < 0 || key.to() as usize != end)
            {
                continue;
            }
            if let Some(filter) = &enzyme_filter
                && !names
                    .iter()
                    .any(|name| name.to_ascii_uppercase() == *filter)
            {
                continue;
            }
            candidates.push((key.clone(), names.clone()));
        }
        if candidates.is_empty() {
            return Err(EngineError {
                code: ErrorCode::NotFound,
                message: format!(
                    "No restriction-site match found for cut position {} in '{}'",
                    cut_pos_1based, seq_id
                ),

                cause_chain: vec![],
            });
        }
        if candidates.len() > 1 {
            return Err(EngineError {
                code: ErrorCode::InvalidInput,
                message: format!(
                    "Restriction-site target is ambiguous for cut position {} in '{}'; provide enzyme and/or recognition start/end",
                    cut_pos_1based, seq_id
                ),

                cause_chain: vec![],
            });
        }
        let (key, mut names) = candidates.into_iter().next().unwrap_or_default();
        names.sort_by_key(|a| a.to_ascii_uppercase());
        names.dedup_by(|left, right| left.eq_ignore_ascii_case(right));
        let selected_enzyme = if let Some(filter) = enzyme_filter {
            names
                .iter()
                .find(|name| name.to_ascii_uppercase() == filter)
                .cloned()
        } else {
            names.first().cloned()
        };
        Ok((key, names, selected_enzyme))
    }

    pub(super) fn complement_iupac_text(seq: &str) -> String {
        seq.as_bytes()
            .iter()
            .map(|b| {
                Self::iupac_letter_complement(*b)
                    .unwrap_or(b'N')
                    .to_ascii_uppercase() as char
            })
            .collect()
    }

    pub(super) fn build_restriction_site_expert_view(
        &self,
        seq_id: &str,
        cut_pos_1based: usize,
        enzyme: Option<&str>,
        recognition_start_1based: Option<usize>,
        recognition_end_1based: Option<usize>,
    ) -> Result<RestrictionSiteExpertView, EngineError> {
        let (key, enzyme_names, selected_enzyme) = self.resolve_restriction_site_target(
            seq_id,
            cut_pos_1based,
            enzyme,
            recognition_start_1based,
            recognition_end_1based,
        )?;
        let dna = self
            .state
            .sequences
            .get(seq_id)
            .ok_or_else(|| EngineError {
                code: ErrorCode::NotFound,
                message: format!("Sequence '{seq_id}' not found"),

                cause_chain: vec![],
            })?;
        let start_1based = key.from().max(0) as usize + 1;
        let end_1based = key.to().max(0) as usize;
        let start0 = start_1based.saturating_sub(1);
        let end0 = end_1based;
        let mut site_sequence = dna
            .get_range_safe(start0..end0)
            .map(|bytes| String::from_utf8_lossy(&bytes).to_ascii_uppercase())
            .unwrap_or_default();
        let selected_enzyme_def = selected_enzyme.as_ref().and_then(|name| {
            dna.restriction_enzymes()
                .iter()
                .find(|enzyme| enzyme.name.eq_ignore_ascii_case(name))
        });
        let recognition_iupac = selected_enzyme_def.map(|enzyme| enzyme.sequence.clone());
        let enzyme_cut_offset_0based = selected_enzyme_def.map(|enzyme| enzyme.cut);
        let overlap_bp = selected_enzyme_def.map(|enzyme| enzyme.overlap);
        let enzyme_note = selected_enzyme_def.and_then(|enzyme| {
            enzyme
                .note
                .as_deref()
                .map(str::trim)
                .filter(|note| !note.is_empty())
                .map(str::to_string)
        });
        let rebase_url = selected_enzyme_def
            .map(|enzyme| format!("https://rebase.neb.com/rebase/enz/{}.html", enzyme.name));
        if site_sequence.is_empty()
            && let Some(iupac) = &recognition_iupac
        {
            site_sequence = iupac.to_ascii_uppercase();
        }
        let site_sequence_complement = Self::complement_iupac_text(&site_sequence);
        let max_cut = site_sequence.chars().count();
        let cut_index_0based = key.pos().saturating_sub(key.from()).max(0) as usize;
        let cut_index_0based = cut_index_0based.min(max_cut);
        let paired_cut_pos_1based = key.mate_pos().max(0) as usize + 1;
        let paired_cut_index_0based = key.mate_pos().saturating_sub(key.from()).max(0) as usize;
        let paired_cut_index_0based = paired_cut_index_0based.min(max_cut);

        let mut view = RestrictionSiteExpertView {
            seq_id: seq_id.to_string(),
            cut_pos_1based,
            paired_cut_pos_1based,
            recognition_start_1based: start_1based,
            recognition_end_1based: end_1based,
            cut_index_0based,
            paired_cut_index_0based,
            end_geometry: key.cut_geometry().kind_label().to_string(),
            number_of_cuts_for_enzyme: key.number_of_cuts(),
            selected_enzyme,
            enzyme_names,
            recognition_iupac,
            site_sequence,
            site_sequence_complement,
            enzyme_cut_offset_0based,
            overlap_bp,
            enzyme_note,
            rebase_url,
            tooltip_lines: vec![],
            instruction: RESTRICTION_EXPERT_INSTRUCTION.to_string(),
        };
        view.tooltip_lines = view.computed_tooltip_summary_lines();
        Ok(view)
    }

    pub(super) fn is_mrna_feature(feature: &gb_io::seq::Feature) -> bool {
        let kind = feature.kind.to_string();
        kind.eq_ignore_ascii_case("mRNA") || kind.eq_ignore_ascii_case("transcript")
    }

    pub(super) fn is_splicing_noncoding_transcript_feature(feature: &gb_io::seq::Feature) -> bool {
        let kind = feature.kind.to_string();
        kind.eq_ignore_ascii_case("ncRNA") || kind.eq_ignore_ascii_case("misc_RNA")
    }

    /// Shared transcript eligibility for splicing actions and read-only annotation matching.
    pub(crate) fn is_splicing_transcript_feature(feature: &gb_io::seq::Feature) -> bool {
        Self::is_mrna_feature(feature) || Self::is_splicing_noncoding_transcript_feature(feature)
    }

    pub(super) fn is_splicing_seed_feature(feature: &gb_io::seq::Feature) -> bool {
        Self::is_splicing_transcript_feature(feature)
            || Self::is_exon_feature(feature)
            || feature.kind.to_string().eq_ignore_ascii_case("gene")
            || feature.kind.to_string().eq_ignore_ascii_case("cds")
    }

    pub(super) fn is_exon_feature(feature: &gb_io::seq::Feature) -> bool {
        feature.kind.to_string().eq_ignore_ascii_case("exon")
    }

    pub(super) fn splicing_group_label(feature: &gb_io::seq::Feature, fallback: usize) -> String {
        Self::first_nonempty_feature_qualifier(
            feature,
            &[
                "gene",
                "gene_id",
                "locus_tag",
                "standard_name",
                "gene_synonym",
            ],
        )
        .unwrap_or_else(|| format!("mRNA-group-{}", fallback + 1))
    }

    pub(super) fn feature_transcript_id(feature: &gb_io::seq::Feature, fallback: usize) -> String {
        Self::first_nonempty_feature_qualifier(
            feature,
            &[
                "transcript_id",
                "standard_name",
                "product",
                "label",
                "name",
                "gene",
            ],
        )
        .unwrap_or_else(|| format!("transcript-{}", fallback + 1))
    }

    pub(super) fn range_vec_to_splicing(mut ranges: Vec<(usize, usize)>) -> Vec<SplicingRange> {
        ranges.sort_unstable_by(|a, b| a.0.cmp(&b.0).then(a.1.cmp(&b.1)));
        ranges
            .into_iter()
            .filter(|(start, end)| end > start)
            .map(|(start, end)| SplicingRange {
                start_1based: start + 1,
                end_1based: end,
            })
            .collect()
    }

    pub(super) fn range_vec_1based_to_splicing(
        mut ranges: Vec<(usize, usize)>,
    ) -> Vec<SplicingRange> {
        ranges.sort_unstable_by(|a, b| a.0.cmp(&b.0).then(a.1.cmp(&b.1)));
        ranges
            .into_iter()
            .filter(|(start, end)| *start > 0 && *end >= *start)
            .map(|(start, end)| SplicingRange {
                start_1based: start,
                end_1based: end,
            })
            .collect()
    }

    pub(super) fn order_ranges_for_transcript(
        mut ranges: Vec<(usize, usize)>,
        is_reverse: bool,
    ) -> Vec<(usize, usize)> {
        ranges.sort_unstable_by(|a, b| a.0.cmp(&b.0).then(a.1.cmp(&b.1)));
        if is_reverse {
            ranges.reverse();
        }
        ranges
    }

    pub(super) fn cds_ranges_to_reference_aa_segments(
        cds_ranges: Vec<(usize, usize)>,
        is_reverse: bool,
        reference_start_aa: Option<usize>,
    ) -> Vec<IsoformArchitectureCdsAaSegment> {
        let ordered = Self::order_ranges_for_transcript(cds_ranges, is_reverse);
        if ordered.is_empty() {
            return vec![];
        }
        let reference_start = reference_start_aa.unwrap_or(1).max(1);
        let mut cumulative_nt = 0usize;
        let mut out = vec![];
        for (start_0based, end_0based_exclusive) in ordered {
            if end_0based_exclusive <= start_0based {
                continue;
            }
            let segment_nt = end_0based_exclusive - start_0based;
            let local_aa_start = cumulative_nt / 3 + 1;
            // A CDS segment can begin or end inside a codon. Keep that shared
            // amino acid on both contributing genomic segments instead of
            // rounding the earlier segment down and making the later segment
            // appear to start at a codon boundary.
            let local_aa_end = cumulative_nt
                .saturating_add(segment_nt)
                .saturating_add(2)
                / 3;
            cumulative_nt = cumulative_nt.saturating_add(segment_nt);
            if local_aa_end < local_aa_start {
                continue;
            }
            let aa_start = reference_start.saturating_add(local_aa_start.saturating_sub(1));
            let aa_end = reference_start.saturating_add(local_aa_end.saturating_sub(1));
            out.push(IsoformArchitectureCdsAaSegment {
                genomic_start_1based: start_0based.saturating_add(1),
                genomic_end_1based: end_0based_exclusive,
                aa_start,
                aa_end,
            });
        }
        out
    }

    pub(super) fn clip_cds_aa_segments_to_product_length(
        segments: &mut Vec<IsoformArchitectureCdsAaSegment>,
        protein_length_aa: usize,
    ) {
        segments.retain(|segment| protein_length_aa > 0 && segment.aa_start <= protein_length_aa);
        for segment in segments {
            segment.aa_end = segment.aa_end.min(protein_length_aa);
        }
    }

    pub(super) fn sequence_slice_upper(dna: &DNAsequence, start: usize, end: usize) -> String {
        if end <= start {
            return String::new();
        }
        dna.get_range_safe(start..end)
            .map(|bytes| String::from_utf8_lossy(&bytes).to_ascii_uppercase())
            .unwrap_or_default()
    }

    pub(super) fn normalize_transcript_probe(raw: &str) -> String {
        let trimmed = raw.trim();
        if trimmed.is_empty() {
            return String::new();
        }
        let mut out = trimmed.to_ascii_uppercase();
        if let Some((prefix, suffix)) = out.rsplit_once('.')
            && !prefix.is_empty()
            && !suffix.is_empty()
            && suffix.chars().all(|ch| ch.is_ascii_digit())
        {
            out = prefix.to_string();
        }
        out
    }

    pub(super) fn feature_transcript_match_keys(
        feature: &gb_io::seq::Feature,
        fallback: usize,
    ) -> Vec<String> {
        let mut keys: BTreeSet<String> = BTreeSet::new();
        for key in [
            "transcript_id",
            "standard_name",
            "label",
            "name",
            "product",
            "protein_id",
        ] {
            if let Some(value) = Self::feature_qualifier_text(feature, key) {
                let normalized = Self::normalize_transcript_probe(&value);
                if !normalized.is_empty() {
                    keys.insert(normalized);
                }
            }
        }
        let fallback_id =
            Self::normalize_transcript_probe(&Self::feature_transcript_id(feature, fallback));
        if !fallback_id.is_empty() {
            keys.insert(fallback_id);
        }
        keys.into_iter().collect()
    }

    pub(super) fn normalize_uniprot_projection_id(raw: &str) -> Result<String, EngineError> {
        let trimmed = raw.trim();
        if trimmed.is_empty() {
            return Err(EngineError {
                code: ErrorCode::InvalidInput,
                message: "projection_id cannot be empty".to_string(),

                cause_chain: vec![],
            });
        }
        let mut out = String::with_capacity(trimmed.len());
        for ch in trimmed.chars() {
            if ch.is_ascii_alphanumeric() || matches!(ch, '_' | '-' | '.' | '@') {
                out.push(ch);
            } else {
                out.push('_');
            }
        }
        let normalized = out.trim_matches('_').to_string();
        if normalized.is_empty() {
            return Err(EngineError {
                code: ErrorCode::InvalidInput,
                message:
                    "projection_id must contain at least one ASCII letter, digit, '.', '-', '_' or '@'"
                        .to_string(),
                cause_chain: vec![],});
        }
        Ok(normalized)
    }

    pub(super) fn load_ensembl_gene_entry_store_from_metadata(
        value: Option<&serde_json::Value>,
    ) -> EnsemblGeneEntryStore {
        let mut store = value
            .cloned()
            .and_then(|v| serde_json::from_value::<EnsemblGeneEntryStore>(v).ok())
            .unwrap_or_default();
        if store.schema.trim().is_empty() {
            store.schema = ENSEMBL_GENE_ENTRIES_SCHEMA.to_string();
        }
        store
    }

    pub(super) fn read_ensembl_gene_entry_store(&self) -> EnsemblGeneEntryStore {
        Self::load_ensembl_gene_entry_store_from_metadata(
            self.state.metadata.get(ENSEMBL_GENE_ENTRIES_METADATA_KEY),
        )
    }

    pub(super) fn write_ensembl_gene_entry_store(
        &mut self,
        mut store: EnsemblGeneEntryStore,
    ) -> Result<(), EngineError> {
        if store.entries.is_empty() {
            self.state
                .metadata
                .remove(ENSEMBL_GENE_ENTRIES_METADATA_KEY);
            return Ok(());
        }
        store.schema = ENSEMBL_GENE_ENTRIES_SCHEMA.to_string();
        store.updated_at_unix_ms = Self::now_unix_ms();
        let value = serde_json::to_value(store).map_err(|e| EngineError {
            code: ErrorCode::Internal,
            message: format!("Could not serialize Ensembl gene entry metadata: {e}"),

            cause_chain: vec![],
        })?;
        self.state
            .metadata
            .insert(ENSEMBL_GENE_ENTRIES_METADATA_KEY.to_string(), value);
        Ok(())
    }

    pub(crate) fn upsert_ensembl_gene_entry(
        &mut self,
        mut entry: EnsemblGeneEntry,
    ) -> Result<(), EngineError> {
        let normalized = normalize_ensembl_gene_entry_id(&entry.entry_id);
        if normalized.is_empty() {
            return Err(EngineError {
                code: ErrorCode::InvalidInput,
                message: "Ensembl gene entry_id cannot be empty".to_string(),

                cause_chain: vec![],
            });
        }
        entry.entry_id = normalized.clone();
        if entry.schema.trim().is_empty() {
            entry.schema = "gentle.ensembl_gene_entry.v1".to_string();
        }
        entry.imported_at_unix_ms = Self::now_unix_ms();
        let mut aliases = BTreeSet::new();
        for value in std::iter::once(entry.entry_id.clone())
            .chain(std::iter::once(entry.gene_id.clone()))
            .chain(entry.aliases.clone())
            .chain(entry.gene_symbol.clone())
            .chain(entry.gene_display_name.clone())
            .chain(
                entry
                    .transcripts
                    .iter()
                    .map(|row| row.transcript_id.clone()),
            )
        {
            let normalized_alias = normalize_ensembl_gene_entry_id(&value);
            if !normalized_alias.is_empty() {
                aliases.insert(normalized_alias);
            }
        }
        entry.aliases = aliases.into_iter().collect::<Vec<_>>();

        let mut store = self.read_ensembl_gene_entry_store();
        store.entries.insert(entry.entry_id.clone(), entry);
        self.write_ensembl_gene_entry_store(store)
    }

    pub(super) fn get_ensembl_gene_entry_from_store(
        store: &EnsemblGeneEntryStore,
        entry_id: &str,
    ) -> Option<EnsemblGeneEntry> {
        let probe = normalize_ensembl_gene_entry_id(entry_id);
        if probe.is_empty() {
            return None;
        }
        if let Some(entry) = store.entries.get(&probe) {
            return Some(entry.clone());
        }
        store
            .entries
            .values()
            .find(|entry| {
                entry
                    .aliases
                    .iter()
                    .any(|alias| normalize_ensembl_gene_entry_id(alias) == probe)
            })
            .cloned()
    }

    pub fn get_ensembl_gene_entry(&self, entry_id: &str) -> Result<EnsemblGeneEntry, EngineError> {
        let store = self.read_ensembl_gene_entry_store();
        Self::get_ensembl_gene_entry_from_store(&store, entry_id).ok_or_else(|| EngineError {
            code: ErrorCode::NotFound,
            message: format!(
                "Ensembl gene entry '{}' not found in project metadata",
                entry_id.trim()
            ),

            cause_chain: vec![],
        })
    }

    pub fn list_ensembl_gene_entries(&self) -> Vec<EnsemblGeneEntrySummary> {
        let store = self.read_ensembl_gene_entry_store();
        let mut rows = store
            .entries
            .values()
            .map(|entry| EnsemblGeneEntrySummary {
                entry_id: entry.entry_id.clone(),
                gene_id: entry.gene_id.clone(),
                gene_symbol: entry.gene_symbol.clone(),
                species: entry.species.clone(),
                seq_region_name: entry.seq_region_name.clone(),
                genomic_start_1based: entry.genomic_start_1based,
                genomic_end_1based: entry.genomic_end_1based,
                sequence_genomic_start_1based: entry.sequence_genomic_start_1based,
                sequence_genomic_end_1based: entry.sequence_genomic_end_1based,
                flank_5prime_bp: entry.flank_5prime_bp,
                flank_3prime_bp: entry.flank_3prime_bp,
                transcript_count: entry.transcripts.len(),
                sequence_length: entry.sequence_length,
                imported_at_unix_ms: entry.imported_at_unix_ms,
                source_query: entry.source_query.clone(),
            })
            .collect::<Vec<_>>();
        rows.sort_by(|a, b| a.entry_id.cmp(&b.entry_id));
        rows
    }

    pub(super) fn load_ensembl_protein_entry_store_from_metadata(
        value: Option<&serde_json::Value>,
    ) -> EnsemblProteinEntryStore {
        let mut store = value
            .cloned()
            .and_then(|v| serde_json::from_value::<EnsemblProteinEntryStore>(v).ok())
            .unwrap_or_default();
        if store.schema.trim().is_empty() {
            store.schema = ENSEMBL_PROTEIN_ENTRIES_SCHEMA.to_string();
        }
        store
    }

    pub(super) fn read_ensembl_protein_entry_store(&self) -> EnsemblProteinEntryStore {
        Self::load_ensembl_protein_entry_store_from_metadata(
            self.state
                .metadata
                .get(ENSEMBL_PROTEIN_ENTRIES_METADATA_KEY),
        )
    }

    pub(super) fn write_ensembl_protein_entry_store(
        &mut self,
        mut store: EnsemblProteinEntryStore,
    ) -> Result<(), EngineError> {
        if store.entries.is_empty() {
            self.state
                .metadata
                .remove(ENSEMBL_PROTEIN_ENTRIES_METADATA_KEY);
            return Ok(());
        }
        store.schema = ENSEMBL_PROTEIN_ENTRIES_SCHEMA.to_string();
        store.updated_at_unix_ms = Self::now_unix_ms();
        let value = serde_json::to_value(store).map_err(|e| EngineError {
            code: ErrorCode::Internal,
            message: format!("Could not serialize Ensembl protein entry metadata: {e}"),

            cause_chain: vec![],
        })?;
        self.state
            .metadata
            .insert(ENSEMBL_PROTEIN_ENTRIES_METADATA_KEY.to_string(), value);
        Ok(())
    }

    pub(crate) fn upsert_ensembl_protein_entry(
        &mut self,
        mut entry: EnsemblProteinEntry,
    ) -> Result<(), EngineError> {
        let normalized = normalize_ensembl_protein_entry_id(&entry.entry_id);
        if normalized.is_empty() {
            return Err(EngineError {
                code: ErrorCode::InvalidInput,
                message: "Ensembl protein entry_id cannot be empty".to_string(),

                cause_chain: vec![],
            });
        }
        entry.entry_id = normalized.clone();
        if entry.schema.trim().is_empty() {
            entry.schema = "gentle.ensembl_protein_entry.v1".to_string();
        }
        entry.imported_at_unix_ms = Self::now_unix_ms();
        let mut aliases = BTreeSet::new();
        for value in std::iter::once(entry.entry_id.clone())
            .chain(std::iter::once(entry.protein_id.clone()))
            .chain(std::iter::once(entry.transcript_id.clone()))
            .chain(entry.aliases.clone())
            .chain(entry.gene_id.clone())
            .chain(entry.gene_symbol.clone())
            .chain(entry.transcript_display_name.clone())
        {
            let normalized_alias = normalize_ensembl_protein_entry_id(&value);
            if !normalized_alias.is_empty() {
                aliases.insert(normalized_alias);
            }
        }
        entry.aliases = aliases.into_iter().collect::<Vec<_>>();

        let mut store = self.read_ensembl_protein_entry_store();
        store.entries.insert(entry.entry_id.clone(), entry);
        self.write_ensembl_protein_entry_store(store)
    }

    pub(super) fn get_ensembl_protein_entry_from_store(
        store: &EnsemblProteinEntryStore,
        entry_id: &str,
    ) -> Option<EnsemblProteinEntry> {
        let probe = normalize_ensembl_protein_entry_id(entry_id);
        if probe.is_empty() {
            return None;
        }
        if let Some(entry) = store.entries.get(&probe) {
            return Some(entry.clone());
        }
        store
            .entries
            .values()
            .find(|entry| {
                entry
                    .aliases
                    .iter()
                    .any(|alias| normalize_ensembl_protein_entry_id(alias) == probe)
            })
            .cloned()
    }

    pub fn get_ensembl_protein_entry(
        &self,
        entry_id: &str,
    ) -> Result<EnsemblProteinEntry, EngineError> {
        let store = self.read_ensembl_protein_entry_store();
        Self::get_ensembl_protein_entry_from_store(&store, entry_id).ok_or_else(|| EngineError {
            code: ErrorCode::NotFound,
            message: format!(
                "Ensembl protein entry '{}' not found in project metadata",
                entry_id.trim()
            ),

            cause_chain: vec![],
        })
    }

    /// Protein evidence is project content even before a sequence is imported.
    #[cfg(feature = "desktop-gui")]
    pub(crate) fn has_stored_protein_evidence(&self) -> bool {
        [UNIPROT_ENTRIES_METADATA_KEY, ENSEMBL_PROTEIN_ENTRIES_METADATA_KEY]
            .iter()
            .any(|key| {
                self.state
                    .metadata
                    .get(*key)
                    .and_then(|store| store.get("entries"))
                    .and_then(serde_json::Value::as_object)
                    .is_some_and(|entries| !entries.is_empty())
            })
    }

    pub fn list_ensembl_protein_entries(&self) -> Vec<EnsemblProteinEntrySummary> {
        let store = self.read_ensembl_protein_entry_store();
        let mut rows = store
            .entries
            .values()
            .map(|entry| EnsemblProteinEntrySummary {
                entry_id: entry.entry_id.clone(),
                protein_id: entry.protein_id.clone(),
                transcript_id: entry.transcript_id.clone(),
                gene_symbol: entry.gene_symbol.clone(),
                sequence_length: entry.sequence_length,
                feature_count: entry.features.len(),
                imported_at_unix_ms: entry.imported_at_unix_ms,
                source_query: entry.source_query.clone(),
            })
            .collect::<Vec<_>>();
        rows.sort_by(|a, b| a.entry_id.cmp(&b.entry_id));
        rows
    }

    pub(super) fn load_uniprot_entry_store_from_metadata(
        value: Option<&serde_json::Value>,
    ) -> UniprotEntryStore {
        let mut store = value
            .cloned()
            .and_then(|v| serde_json::from_value::<UniprotEntryStore>(v).ok())
            .unwrap_or_default();
        if store.schema.trim().is_empty() {
            store.schema = UNIPROT_ENTRIES_SCHEMA.to_string();
        }
        store
    }

    pub(super) fn load_uniprot_projection_store_from_metadata(
        value: Option<&serde_json::Value>,
    ) -> UniprotGenomeProjectionStore {
        let mut store = value
            .cloned()
            .and_then(|v| serde_json::from_value::<UniprotGenomeProjectionStore>(v).ok())
            .unwrap_or_default();
        if store.schema.trim().is_empty() {
            store.schema = UNIPROT_GENOME_PROJECTIONS_SCHEMA.to_string();
        }
        store
    }

    pub(super) fn read_uniprot_entry_store(&self) -> UniprotEntryStore {
        Self::load_uniprot_entry_store_from_metadata(
            self.state.metadata.get(UNIPROT_ENTRIES_METADATA_KEY),
        )
    }

    pub(super) fn write_uniprot_entry_store(
        &mut self,
        mut store: UniprotEntryStore,
    ) -> Result<(), EngineError> {
        if store.entries.is_empty() {
            self.state.metadata.remove(UNIPROT_ENTRIES_METADATA_KEY);
            return Ok(());
        }
        store.schema = UNIPROT_ENTRIES_SCHEMA.to_string();
        store.updated_at_unix_ms = Self::now_unix_ms();
        let value = serde_json::to_value(store).map_err(|e| EngineError {
            code: ErrorCode::Internal,
            message: format!("Could not serialize UniProt entry metadata: {e}"),

            cause_chain: vec![],
        })?;
        self.state
            .metadata
            .insert(UNIPROT_ENTRIES_METADATA_KEY.to_string(), value);
        Ok(())
    }

    pub(super) fn read_uniprot_projection_store(&self) -> UniprotGenomeProjectionStore {
        Self::load_uniprot_projection_store_from_metadata(
            self.state
                .metadata
                .get(UNIPROT_GENOME_PROJECTIONS_METADATA_KEY),
        )
    }

    pub(super) fn write_uniprot_projection_store(
        &mut self,
        mut store: UniprotGenomeProjectionStore,
    ) -> Result<(), EngineError> {
        if store.projections.is_empty() {
            self.state
                .metadata
                .remove(UNIPROT_GENOME_PROJECTIONS_METADATA_KEY);
            return Ok(());
        }
        store.schema = UNIPROT_GENOME_PROJECTIONS_SCHEMA.to_string();
        store.updated_at_unix_ms = Self::now_unix_ms();
        let value = serde_json::to_value(store).map_err(|e| EngineError {
            code: ErrorCode::Internal,
            message: format!("Could not serialize UniProt projection metadata: {e}"),

            cause_chain: vec![],
        })?;
        self.state
            .metadata
            .insert(UNIPROT_GENOME_PROJECTIONS_METADATA_KEY.to_string(), value);
        Ok(())
    }

    pub(super) fn upsert_uniprot_entry(
        &mut self,
        mut entry: UniprotEntry,
    ) -> Result<(), EngineError> {
        let normalized = normalize_uniprot_entry_id(&entry.entry_id);
        if normalized.is_empty() {
            return Err(EngineError {
                code: ErrorCode::InvalidInput,
                message: "UniProt entry_id cannot be empty".to_string(),

                cause_chain: vec![],
            });
        }
        entry.entry_id = normalized.clone();
        if entry.schema.trim().is_empty() {
            entry.schema = "gentle.uniprot_entry.v1".to_string();
        }
        entry.imported_at_unix_ms = Self::now_unix_ms();
        let mut aliases = BTreeSet::new();
        for value in std::iter::once(entry.entry_id.clone())
            .chain(entry.aliases.clone())
            .chain(std::iter::once(entry.accession.clone()))
            .chain(std::iter::once(entry.primary_id.clone()))
        {
            let normalized_alias = normalize_uniprot_entry_id(&value);
            if !normalized_alias.is_empty() {
                aliases.insert(normalized_alias);
            }
        }
        entry.aliases = aliases.into_iter().collect::<Vec<_>>();

        let mut store = self.read_uniprot_entry_store();
        store.entries.insert(entry.entry_id.clone(), entry);
        self.write_uniprot_entry_store(store)
    }

    pub(super) fn get_uniprot_entry_from_store(
        store: &UniprotEntryStore,
        entry_id: &str,
    ) -> Option<UniprotEntry> {
        let probe = normalize_uniprot_entry_id(entry_id);
        if probe.is_empty() {
            return None;
        }
        if let Some(entry) = store.entries.get(&probe) {
            return Some(entry.clone());
        }
        store
            .entries
            .values()
            .find(|entry| {
                entry
                    .aliases
                    .iter()
                    .any(|alias| normalize_uniprot_entry_id(alias) == probe)
            })
            .cloned()
    }

    pub fn get_uniprot_entry(&self, entry_id: &str) -> Result<UniprotEntry, EngineError> {
        let store = self.read_uniprot_entry_store();
        Self::get_uniprot_entry_from_store(&store, entry_id).ok_or_else(|| EngineError {
            code: ErrorCode::NotFound,
            message: format!(
                "UniProt entry '{}' not found in project metadata",
                entry_id.trim()
            ),

            cause_chain: vec![],
        })
    }

    pub fn list_uniprot_entries(&self) -> Vec<UniprotEntrySummary> {
        let store = self.read_uniprot_entry_store();
        let mut rows = store
            .entries
            .values()
            .map(|entry| UniprotEntrySummary {
                entry_id: entry.entry_id.clone(),
                accession: entry.accession.clone(),
                primary_id: entry.primary_id.clone(),
                sequence_length: entry.sequence_length,
                feature_count: entry.features.len(),
                ensembl_xref_count: entry.ensembl_xrefs.len(),
                nucleotide_xref_count: entry.nucleotide_xrefs.len(),
                imported_at_unix_ms: entry.imported_at_unix_ms,
                source: entry.source.clone(),
            })
            .collect::<Vec<_>>();
        rows.sort_by(|a, b| a.entry_id.cmp(&b.entry_id));
        rows
    }

    pub fn get_uniprot_genome_projection(
        &self,
        projection_id: &str,
    ) -> Result<UniprotGenomeProjection, EngineError> {
        let projection_id = Self::normalize_uniprot_projection_id(projection_id)?;
        let store = self.read_uniprot_projection_store();
        store
            .projections
            .get(&projection_id)
            .cloned()
            .ok_or_else(|| EngineError {
                code: ErrorCode::NotFound,
                message: format!(
                    "UniProt genome projection '{}' was not found",
                    projection_id
                ),

                cause_chain: vec![],
            })
    }

    pub fn list_uniprot_genome_projections(
        &self,
        seq_filter: Option<&str>,
    ) -> Vec<UniprotGenomeProjectionSummary> {
        let seq_filter = seq_filter
            .map(str::trim)
            .filter(|v| !v.is_empty())
            .map(|v| v.to_string());
        let store = self.read_uniprot_projection_store();
        let mut rows = store
            .projections
            .values()
            .filter(|record| {
                seq_filter
                    .as_deref()
                    .map(|seq_id| record.seq_id == seq_id)
                    .unwrap_or(true)
            })
            .map(|record| UniprotGenomeProjectionSummary {
                projection_id: record.projection_id.clone(),
                entry_id: record.entry_id.clone(),
                seq_id: record.seq_id.clone(),
                created_at_unix_ms: record.created_at_unix_ms,
                op_id: record.op_id.clone(),
                run_id: record.run_id.clone(),
                transcript_id_filter: record.transcript_id_filter.clone(),
                transcript_projection_count: record.transcript_projections.len(),
            })
            .collect::<Vec<_>>();
        rows.sort_by(|a, b| a.projection_id.cmp(&b.projection_id));
        rows
    }

    fn normalize_uniprot_variant_feature_key(feature: &UniprotFeature) -> Option<String> {
        let key = feature.key.trim().to_ascii_uppercase();
        matches!(key.as_str(), "VARIANT" | "VAR_SEQ" | "CONFLICT").then_some(key)
    }

    fn uniprot_init_met_declared(entry: &UniprotEntry) -> bool {
        entry.features.iter().any(|feature| {
            feature.key.eq_ignore_ascii_case("INIT_MET")
                && feature.interval.start_aa == Some(1)
                && feature.interval.end_aa.unwrap_or(1) >= 1
        })
    }

    fn derive_uniprot_projection_transcript_context(
        &self,
        seq_id: &str,
        transcript_projection: &UniprotTranscriptProjection,
    ) -> Result<DerivedProteinExpertTranscript, EngineError> {
        let dna = self
            .state
            .sequences
            .get(seq_id)
            .ok_or_else(|| EngineError {
                code: ErrorCode::NotFound,
                message: format!("Sequence '{seq_id}' not found"),

                cause_chain: vec![],
            })?;
        let features = dna.features();
        let source_sequence_upper = dna.get_forward_string().to_ascii_uppercase().into_bytes();
        if let Some(feature_id) = transcript_projection.transcript_feature_id
            && let Some(feature) = features.get(feature_id)
            && Self::is_transcript_feature_for_derivation(feature)
        {
            return Self::build_derived_protein_expert_transcript(
                &source_sequence_upper,
                feature,
                features,
                feature_id,
                seq_id,
            );
        }
        let normalized_probe =
            Self::normalize_transcript_probe(&transcript_projection.transcript_id);
        for (feature_id, feature) in features.iter().enumerate() {
            if !Self::is_transcript_feature_for_derivation(feature) {
                continue;
            }
            let keys = Self::feature_transcript_match_keys(feature, feature_id);
            if !keys.iter().any(|key| key == &normalized_probe) {
                continue;
            }
            return Self::build_derived_protein_expert_transcript(
                &source_sequence_upper,
                feature,
                features,
                feature_id,
                seq_id,
            );
        }
        Err(EngineError {
            code: ErrorCode::NotFound,
            message: format!(
                "Projected transcript '{}' was not found as a derivable transcript in sequence '{}'",
                transcript_projection.transcript_id, seq_id
            ),

            cause_chain: vec![],
        })
    }

    fn overlap_1based(left: (usize, usize), right: (usize, usize)) -> Option<(usize, usize)> {
        let start = left.0.max(right.0);
        let end = left.1.min(right.1);
        (start > 0 && end >= start).then_some((start, end))
    }

    fn build_transcript_exon_contributions(
        transcript_exons_1based: &[(usize, usize)],
        cds_ranges_1based: &[(usize, usize)],
        is_reverse: bool,
    ) -> Vec<UniprotTranscriptExonContribution> {
        let ordered_exons =
            Self::order_ranges_for_transcript(transcript_exons_1based.to_vec(), is_reverse);
        ordered_exons
            .into_iter()
            .enumerate()
            .map(|(idx, exon)| {
                let overlaps = cds_ranges_1based
                    .iter()
                    .filter_map(|coding| Self::overlap_1based(exon, *coding))
                    .collect::<Vec<_>>();
                let coding_start_1based = overlaps.iter().map(|(start, _)| *start).min();
                let coding_end_1based = overlaps.iter().map(|(_, end)| *end).max();
                let coding_nt = overlaps
                    .iter()
                    .map(|(start, end)| end.saturating_sub(*start).saturating_add(1))
                    .sum::<usize>();
                UniprotTranscriptExonContribution {
                    ordinal: idx + 1,
                    exon_start_1based: exon.0,
                    exon_end_1based: exon.1,
                    exon_nt: exon.1.saturating_sub(exon.0).saturating_add(1),
                    coding_start_1based,
                    coding_end_1based,
                    coding_nt,
                }
            })
            .collect()
    }

    fn summarize_translation_accounting(
        transcript_id: &str,
        transcript_label: &str,
        transcript_feature_id: Option<usize>,
        is_reverse: bool,
        derivation: Option<&TranscriptProteinDerivation>,
        transcript_exons_1based: &[(usize, usize)],
        genomic_cds_ranges_1based: Option<&[(usize, usize)]>,
        entry: &UniprotEntry,
    ) -> UniprotProjectionTranscriptAccountingRow {
        let strand = if is_reverse { "-" } else { "+" }.to_string();
        let cds_ranges_1based = genomic_cds_ranges_1based
            .map(<[_]>::to_vec)
            .or_else(|| derivation.map(|value| value.cds_ranges_1based.clone()))
            .unwrap_or_default();
        let contributions = Self::build_transcript_exon_contributions(
            transcript_exons_1based,
            &cds_ranges_1based,
            is_reverse,
        );
        let contributing = contributions
            .iter()
            .filter(|exon| exon.coding_nt > 0)
            .cloned()
            .collect::<Vec<_>>();
        let total_exon_nt = contributions.iter().map(|exon| exon.exon_nt).sum::<usize>();
        let translated_nt = contributing
            .iter()
            .map(|exon| exon.coding_nt)
            .sum::<usize>();
        let untranslated_5prime_nt = if let Some(first) = contributing.first() {
            let nt_before = contributions
                .iter()
                .take_while(|exon| exon.ordinal < first.ordinal)
                .map(|exon| exon.exon_nt)
                .sum::<usize>();
            let within = match (first.coding_start_1based, first.coding_end_1based) {
                (Some(_coding_start), Some(coding_end)) if is_reverse => {
                    first.exon_end_1based.saturating_sub(coding_end)
                }
                (Some(coding_start), Some(_)) => {
                    coding_start.saturating_sub(first.exon_start_1based)
                }
                _ => 0,
            };
            nt_before.saturating_add(within)
        } else {
            total_exon_nt
        };
        let untranslated_3prime_nt = total_exon_nt
            .saturating_sub(untranslated_5prime_nt)
            .saturating_sub(translated_nt);
        let expected_aa_count = translated_nt / 3;
        let init_met_declared = Self::uniprot_init_met_declared(entry);
        UniprotProjectionTranscriptAccountingRow {
            transcript_id: transcript_id.to_string(),
            transcript_label: transcript_label.to_string(),
            transcript_feature_id,
            strand,
            contributing_exons: contributing,
            contributing_exon_nt_sum: contributions
                .iter()
                .filter(|exon| exon.coding_nt > 0)
                .map(|exon| exon.exon_nt)
                .sum(),
            untranslated_5prime_nt,
            untranslated_3prime_nt,
            translated_nt,
            translated_nt_divisible_by_3: translated_nt % 3 == 0,
            expected_aa_count,
            derived_protein_length_aa: derivation.map(|value| value.protein_length_aa).unwrap_or(0),
            derived_protein_sequence: derivation
                .map(|value| value.protein_sequence.clone())
                .unwrap_or_default(),
            uniprot_aa_count: entry.sequence_length,
            init_met_declared,
            warnings: derivation
                .map(|value| value.warnings.clone())
                .unwrap_or_default(),
        }
    }

    fn uniprot_xref_matches_transcript(
        xref: &UniprotEnsemblXref,
        normalized_transcript: &str,
    ) -> bool {
        !normalized_transcript.is_empty()
            && xref
                .transcript_id
                .as_deref()
                .map(Self::normalize_transcript_probe)
                .is_some_and(|candidate| candidate == normalized_transcript)
    }

    fn build_uniprot_link_resolution_row(
        entry: &UniprotEntry,
        transcript_projection: &UniprotTranscriptProjection,
    ) -> UniprotEnsemblLinkResolutionRow {
        let normalized_transcript =
            Self::normalize_transcript_probe(&transcript_projection.transcript_id);
        let matched = entry
            .ensembl_xrefs
            .iter()
            .filter(|xref| Self::uniprot_xref_matches_transcript(xref, &normalized_transcript))
            .cloned()
            .collect::<Vec<_>>();
        let normalized_xref_transcript_ids = matched
            .iter()
            .filter_map(|xref| xref.transcript_id.as_deref())
            .map(Self::normalize_transcript_probe)
            .filter(|value| !value.is_empty())
            .collect::<BTreeSet<_>>()
            .into_iter()
            .collect::<Vec<_>>();
        let normalized_xref_protein_ids = matched
            .iter()
            .filter_map(|xref| xref.protein_id.as_deref())
            .map(normalize_ensembl_protein_entry_id)
            .filter(|value| !value.is_empty())
            .collect::<BTreeSet<_>>()
            .into_iter()
            .collect::<Vec<_>>();
        let normalized_xref_gene_ids = matched
            .iter()
            .filter_map(|xref| xref.gene_id.as_deref())
            .map(normalize_ensembl_protein_entry_id)
            .filter(|value| !value.is_empty())
            .collect::<BTreeSet<_>>()
            .into_iter()
            .collect::<Vec<_>>();
        let matched_xrefs = matched
            .iter()
            .map(|xref| UniprotEnsemblLinkedXref {
                transcript_id: xref.transcript_id.clone(),
                protein_id: xref.protein_id.clone(),
                gene_id: xref.gene_id.clone(),
                isoform_id: xref.isoform_id.clone(),
            })
            .collect::<Vec<_>>();
        let mut diagnostics = vec![];
        let status = if matched_xrefs.is_empty() {
            let available = entry
                .ensembl_xrefs
                .iter()
                .filter_map(|xref| xref.transcript_id.clone())
                .collect::<Vec<_>>();
            if !available.is_empty() {
                diagnostics.push(format!(
                    "No UniProt Ensembl xref matched transcript '{}'; available transcript xrefs: {}",
                    transcript_projection.transcript_id,
                    available.join(", ")
                ));
            }
            "missing".to_string()
        } else if normalized_xref_protein_ids.len() > 1 || normalized_xref_gene_ids.len() > 1 {
            diagnostics.push(format!(
                "Matched UniProt Ensembl links for '{}' are ambiguous across protein/gene IDs.",
                transcript_projection.transcript_id
            ));
            "ambiguous".to_string()
        } else {
            "matched".to_string()
        };
        UniprotEnsemblLinkResolutionRow {
            transcript_id: transcript_projection.transcript_id.clone(),
            transcript_feature_id: transcript_projection.transcript_feature_id,
            matched_xrefs,
            normalized_xref_transcript_ids,
            normalized_xref_protein_ids,
            normalized_xref_gene_ids,
            status,
            diagnostics,
        }
    }

    fn resolve_ensembl_entry_for_projection_transcript(
        &self,
        explicit_entry_id: Option<&str>,
        link_row: &UniprotEnsemblLinkResolutionRow,
    ) -> Result<Option<EnsemblProteinEntry>, EngineError> {
        let store = self.read_ensembl_protein_entry_store();
        if let Some(entry_id) = explicit_entry_id
            .map(str::trim)
            .filter(|value| !value.is_empty())
        {
            return Self::get_ensembl_protein_entry_from_store(&store, entry_id)
                .map(Some)
                .ok_or_else(|| EngineError {
                    code: ErrorCode::NotFound,
                    message: format!(
                        "Ensembl protein entry '{}' not found in project metadata",
                        entry_id
                    ),

                    cause_chain: vec![],
                });
        }
        let mut candidates = store
            .entries
            .values()
            .filter(|entry| {
                let transcript_match =
                    link_row
                        .normalized_xref_transcript_ids
                        .iter()
                        .any(|candidate| {
                            Self::normalize_transcript_probe(&entry.transcript_id) == *candidate
                        });
                let protein_match = link_row
                    .normalized_xref_protein_ids
                    .iter()
                    .any(|candidate| {
                        normalize_ensembl_protein_entry_id(&entry.protein_id) == *candidate
                    });
                transcript_match || protein_match
            })
            .cloned()
            .collect::<Vec<_>>();
        candidates.sort_by(|left, right| left.entry_id.cmp(&right.entry_id));
        if candidates.len() <= 1 {
            Ok(candidates.into_iter().next())
        } else {
            Err(EngineError {
                code: ErrorCode::InvalidInput,
                message: format!(
                    "Multiple imported Ensembl protein entries match transcript '{}': {}",
                    link_row.transcript_id,
                    candidates
                        .iter()
                        .map(|entry| entry.entry_id.clone())
                        .collect::<Vec<_>>()
                        .join(", ")
                ),

                cause_chain: vec![],
            })
        }
    }

    fn build_ensembl_accounting_row(
        transcript_id: &str,
        entry: &EnsemblProteinEntry,
        uniprot_entry: &UniprotEntry,
    ) -> Option<UniprotProjectionTranscriptAccountingRow> {
        let translation = entry.transcript_translation.as_ref()?;
        let transcript_exons = entry
            .transcript_exons
            .iter()
            .map(|exon| (exon.start_1based, exon.end_1based))
            .collect::<Vec<_>>();
        let cds_range = (
            translation.genomic_start_1based?,
            translation.genomic_end_1based?,
        );
        let is_reverse = entry
            .transcript_exons
            .first()
            .map(|exon| exon.strand < 0)
            .unwrap_or(false);
        Some(Self::summarize_translation_accounting(
            transcript_id,
            entry
                .transcript_display_name
                .as_deref()
                .unwrap_or(transcript_id),
            None,
            is_reverse,
            Some(&TranscriptProteinDerivation {
                transcript_id: transcript_id.to_string(),
                transcript_label: entry
                    .transcript_display_name
                    .clone()
                    .unwrap_or_else(|| transcript_id.to_string()),
                source_seq_id: entry.entry_id.clone(),
                source_feature_id: 0,
                derivation_mode: TranscriptProteinDerivationMode::AnnotatedCds,
                cds_ranges_1based: vec![cds_range],
                cds_length_bp: if cds_range.1 >= cds_range.0 {
                    cds_range.1 - cds_range.0 + 1
                } else {
                    0
                },
                protein_sequence: entry.sequence.clone(),
                protein_length_aa: entry.sequence_length,
                translation_table: 1,
                translation_table_label: "Standard".to_string(),
                translation_table_source: TranscriptProteinTranslationTableSource::StandardDefault,
                codon_start: 1,
                organism: entry.species.clone(),
                organelle: None,
                translation_speed_profile_hint: None,
                translation_speed_profile_source: None,
                translation_speed_reference_species: None,
                terminal_stop_trimmed: false,
                warnings: vec![],
            }),
            &transcript_exons,
            None,
            uniprot_entry,
        ))
    }

    fn build_exon_compare_row(
        current: &UniprotProjectionTranscriptAccountingRow,
        ensembl_entry: Option<&EnsemblProteinEntry>,
        ensembl_accounting: Option<&UniprotProjectionTranscriptAccountingRow>,
    ) -> UniprotEnsemblExonCompareRow {
        if let (Some(entry), Some(ensembl)) = (ensembl_entry, ensembl_accounting) {
            let current_by_ordinal = current
                .contributing_exons
                .iter()
                .map(|row| (row.ordinal, row))
                .collect::<BTreeMap<_, _>>();
            let ensembl_by_ordinal = ensembl
                .contributing_exons
                .iter()
                .map(|row| (row.ordinal, row))
                .collect::<BTreeMap<_, _>>();
            let matched_exon_ordinals = current_by_ordinal
                .iter()
                .filter_map(|(ordinal, current_row)| {
                    ensembl_by_ordinal.get(ordinal).and_then(|ensembl_row| {
                        (current_row.coding_nt == ensembl_row.coding_nt).then_some(*ordinal)
                    })
                })
                .collect::<Vec<_>>();
            let missing_in_ensembl_ordinals = current_by_ordinal
                .keys()
                .filter(|ordinal| !ensembl_by_ordinal.contains_key(ordinal))
                .copied()
                .collect::<Vec<_>>();
            let excess_in_ensembl_ordinals = ensembl_by_ordinal
                .keys()
                .filter(|ordinal| !current_by_ordinal.contains_key(ordinal))
                .copied()
                .collect::<Vec<_>>();
            let mut boundary_differences = vec![];
            for ordinal in current_by_ordinal
                .keys()
                .filter(|ordinal| ensembl_by_ordinal.contains_key(ordinal))
            {
                let current_row = current_by_ordinal[ordinal];
                let ensembl_row = ensembl_by_ordinal[ordinal];
                if current_row.coding_start_1based != ensembl_row.coding_start_1based {
                    boundary_differences.push(UniprotEnsemblExonBoundaryDifference {
                        ordinal: *ordinal,
                        side: "start".to_string(),
                        current_coordinate_1based: current_row.coding_start_1based.unwrap_or(0),
                        ensembl_coordinate_1based: ensembl_row.coding_start_1based.unwrap_or(0),
                        note: "coding start differs".to_string(),
                    });
                }
                if current_row.coding_end_1based != ensembl_row.coding_end_1based {
                    boundary_differences.push(UniprotEnsemblExonBoundaryDifference {
                        ordinal: *ordinal,
                        side: "end".to_string(),
                        current_coordinate_1based: current_row.coding_end_1based.unwrap_or(0),
                        ensembl_coordinate_1based: ensembl_row.coding_end_1based.unwrap_or(0),
                        note: "coding end differs".to_string(),
                    });
                }
            }
            let status = if missing_in_ensembl_ordinals.is_empty()
                && excess_in_ensembl_ordinals.is_empty()
                && boundary_differences.is_empty()
            {
                "matched".to_string()
            } else {
                "mismatch".to_string()
            };
            UniprotEnsemblExonCompareRow {
                transcript_id: current.transcript_id.clone(),
                transcript_label: current.transcript_label.clone(),
                transcript_feature_id: current.transcript_feature_id,
                ensembl_entry_id: Some(entry.entry_id.clone()),
                ensembl_transcript_id: Some(entry.transcript_id.clone()),
                current_contributing_exons: current.contributing_exons.clone(),
                ensembl_contributing_exons: ensembl.contributing_exons.clone(),
                matched_exon_ordinals,
                missing_in_ensembl_ordinals,
                excess_in_ensembl_ordinals,
                boundary_differences,
                status,
                warnings: vec![],
            }
        } else {
            UniprotEnsemblExonCompareRow {
                transcript_id: current.transcript_id.clone(),
                transcript_label: current.transcript_label.clone(),
                transcript_feature_id: current.transcript_feature_id,
                ensembl_entry_id: ensembl_entry.map(|entry| entry.entry_id.clone()),
                ensembl_transcript_id: ensembl_entry.map(|entry| entry.transcript_id.clone()),
                current_contributing_exons: current.contributing_exons.clone(),
                ensembl_contributing_exons: vec![],
                matched_exon_ordinals: vec![],
                missing_in_ensembl_ordinals: current
                    .contributing_exons
                    .iter()
                    .map(|exon| exon.ordinal)
                    .collect(),
                excess_in_ensembl_ordinals: vec![],
                boundary_differences: vec![],
                status: "missing_ensembl_evidence".to_string(),
                warnings: vec![
                    "No imported Ensembl exon/CDS evidence was available for this transcript."
                        .to_string(),
                ],
            }
        }
    }

    fn build_peptide_compare_row(
        &self,
        current: &UniprotProjectionTranscriptAccountingRow,
        ensembl_entry: Option<&EnsemblProteinEntry>,
        entry: &UniprotEntry,
    ) -> Result<UniprotEnsemblPeptideCompareRow, EngineError> {
        let derived_sequence = current.derived_protein_sequence.clone();
        let uniprot_sequence = entry.sequence.clone();
        let ensembl_sequence = ensembl_entry.map(|value| value.sequence.clone());
        let init_met_declared = current.init_met_declared;
        let comparison_mode = if derived_sequence.len() == uniprot_sequence.len() {
            UniprotPeptideComparisonMode::DirectCompare
        } else {
            UniprotPeptideComparisonMode::GlobalAlignment
        };
        let mut direct_mismatches = vec![];
        let mut global_alignment = None;
        let mut status = "matched".to_string();
        if matches!(comparison_mode, UniprotPeptideComparisonMode::DirectCompare) {
            let ensembl_bytes = ensembl_sequence.as_ref().map(|value| value.as_bytes());
            for (idx, (derived, uniprot)) in derived_sequence
                .as_bytes()
                .iter()
                .zip(uniprot_sequence.as_bytes().iter())
                .enumerate()
            {
                if derived != uniprot {
                    direct_mismatches.push(UniprotPeptideDirectMismatch {
                        position_1based: idx + 1,
                        gentle_residue: (*derived as char).to_string(),
                        uniprot_residue: (*uniprot as char).to_string(),
                        ensembl_residue: ensembl_bytes
                            .and_then(|bytes| bytes.get(idx).copied())
                            .map(|value| (value as char).to_string()),
                    });
                }
            }
            if !direct_mismatches.is_empty() {
                status = "mismatch".to_string();
            }
        } else if !derived_sequence.is_empty() && !uniprot_sequence.is_empty() {
            let alignment = Self::compute_pairwise_alignment_report(
                &format!("{}_derived", current.transcript_id),
                &derived_sequence,
                None,
                None,
                &entry.entry_id,
                &uniprot_sequence,
                None,
                None,
                PairwiseAlignmentMode::Global,
                1,
                -1,
                -5,
                -1,
            )?
            .report;
            global_alignment = Some(alignment);
            status = "length_mismatch".to_string();
        }
        let variant_feature_evidence = entry
            .features
            .iter()
            .filter_map(|feature| {
                let feature_key = Self::normalize_uniprot_variant_feature_key(feature)?;
                let start_aa = feature.interval.start_aa;
                let end_aa = feature.interval.end_aa;
                let status = match (comparison_mode, start_aa, end_aa) {
                    (_, Some(start), Some(end)) if start == 0 || end < start => {
                        UniprotVariantFeatureEvidenceStatus::OutsideComparableCoverage
                    }
                    (UniprotPeptideComparisonMode::DirectCompare, Some(start), Some(end)) => {
                        let start_idx = start.saturating_sub(1);
                        let end_idx = end.min(derived_sequence.len());
                        if end_idx > derived_sequence.len()
                            || end_idx > uniprot_sequence.len()
                            || start_idx >= end_idx
                        {
                            UniprotVariantFeatureEvidenceStatus::OutsideComparableCoverage
                        } else {
                            let derived_slice = &derived_sequence[start_idx..end_idx];
                            let uniprot_slice = &uniprot_sequence[start_idx..end_idx];
                            let ensembl_slice = ensembl_sequence
                                .as_deref()
                                .and_then(|value| value.get(start_idx..end_idx));
                            if derived_slice != uniprot_slice
                                || ensembl_slice
                                    .map(|value| value != uniprot_slice)
                                    .unwrap_or(false)
                            {
                                UniprotVariantFeatureEvidenceStatus::Supported
                            } else {
                                UniprotVariantFeatureEvidenceStatus::Contradicted
                            }
                        }
                    }
                    (UniprotPeptideComparisonMode::GlobalAlignment, Some(start), Some(end))
                        if start <= current.derived_protein_length_aa
                            && end <= entry.sequence_length =>
                    {
                        UniprotVariantFeatureEvidenceStatus::Unaligned
                    }
                    _ => UniprotVariantFeatureEvidenceStatus::OutsideComparableCoverage,
                };
                let detail = match status {
                    UniprotVariantFeatureEvidenceStatus::Supported => {
                        "GENtle-derived or Ensembl peptide sequence differs from the UniProt reference across this feature interval.".to_string()
                    }
                    UniprotVariantFeatureEvidenceStatus::Contradicted => {
                        "GENtle-derived and available Ensembl peptide sequence match the UniProt reference across this feature interval.".to_string()
                    }
                    UniprotVariantFeatureEvidenceStatus::Unaligned => {
                        "Protein lengths differ, so this sequence-changing feature remains alignment-dependent in v1.".to_string()
                    }
                    UniprotVariantFeatureEvidenceStatus::OutsideComparableCoverage => {
                        "The annotated feature interval falls outside currently comparable peptide coverage.".to_string()
                    }
                };
                Some(UniprotVariantFeatureEvidenceRow {
                    feature_key,
                    feature_note: feature.note.clone(),
                    start_aa,
                    end_aa,
                    status,
                    detail,
                })
            })
            .collect::<Vec<_>>();
        Ok(UniprotEnsemblPeptideCompareRow {
            transcript_id: current.transcript_id.clone(),
            transcript_label: current.transcript_label.clone(),
            transcript_feature_id: current.transcript_feature_id,
            ensembl_entry_id: ensembl_entry.map(|value| value.entry_id.clone()),
            derived_protein_length_aa: current.derived_protein_length_aa,
            uniprot_protein_length_aa: entry.sequence_length,
            ensembl_protein_length_aa: ensembl_entry.map(|value| value.sequence_length),
            comparison_mode,
            init_met_declared,
            direct_mismatches,
            global_alignment,
            variant_feature_evidence,
            status,
            warnings: vec![],
        })
    }

    fn audit_row_status_from_parts(
        link_row: &UniprotEnsemblLinkResolutionRow,
        accounting: &UniprotProjectionTranscriptAccountingRow,
        exon_compare: &UniprotEnsemblExonCompareRow,
        peptide_compare: &UniprotEnsemblPeptideCompareRow,
    ) -> (UniprotProjectionAuditRowStatus, Vec<String>) {
        let mut reasons = vec![];
        if link_row.status != "matched" {
            reasons.push(format!("link_{}", link_row.status));
        }
        if !accounting.translated_nt_divisible_by_3 {
            reasons.push("translated_nt_not_divisible_by_3".to_string());
        }
        let count_matches = accounting.expected_aa_count == accounting.uniprot_aa_count
            || (accounting.init_met_declared
                && (accounting.expected_aa_count + 1 == accounting.uniprot_aa_count
                    || accounting.uniprot_aa_count + 1 == accounting.expected_aa_count));
        if !count_matches {
            reasons.push("aa_count_mismatch".to_string());
        }
        if exon_compare.status != "matched" {
            reasons.push(format!("ensembl_exon_{}", exon_compare.status));
        }
        if peptide_compare.status != "matched" {
            reasons.push(format!("peptide_{}", peptide_compare.status));
        }
        let status = if reasons.is_empty() {
            UniprotProjectionAuditRowStatus::Consistent
        } else if reasons.iter().all(|reason| {
            reason.starts_with("link_missing")
                || reason.starts_with("ensembl_exon_missing_ensembl_evidence")
        }) {
            UniprotProjectionAuditRowStatus::MissingEvidence
        } else if reasons.iter().any(|reason| {
            matches!(
                reason.as_str(),
                "translated_nt_not_divisible_by_3" | "aa_count_mismatch"
            ) || reason.starts_with("peptide_")
                || reason.starts_with("ensembl_exon_mismatch")
        }) {
            UniprotProjectionAuditRowStatus::Mismatch
        } else {
            UniprotProjectionAuditRowStatus::Warning
        };
        (status, reasons)
    }

    fn compose_uniprot_projection_audit_report(
        report_id: &str,
        projection: &UniprotGenomeProjection,
        entry: &UniprotEntry,
        ensembl_entry_id: Option<&str>,
        op_id: Option<String>,
        run_id: Option<String>,
        link_report: &UniprotEnsemblLinkReport,
        accounting_report: &UniprotProjectionTranscriptAccountingReport,
        exon_compare_report: &UniprotEnsemblExonCompareReport,
        peptide_compare_report: &UniprotEnsemblPeptideCompareReport,
    ) -> UniprotProjectionAuditReport {
        let rows = accounting_report
            .rows
            .iter()
            .map(|accounting| {
                let link_row = link_report
                    .rows
                    .iter()
                    .find(|row| row.transcript_id == accounting.transcript_id)
                    .cloned()
                    .unwrap_or_default();
                let exon_compare = exon_compare_report
                    .rows
                    .iter()
                    .find(|row| row.transcript_id == accounting.transcript_id)
                    .cloned();
                let peptide_compare = peptide_compare_report
                    .rows
                    .iter()
                    .find(|row| row.transcript_id == accounting.transcript_id)
                    .cloned();
                let fallback_exon_compare =
                    exon_compare.unwrap_or_else(|| UniprotEnsemblExonCompareRow {
                        transcript_id: accounting.transcript_id.clone(),
                        transcript_label: accounting.transcript_label.clone(),
                        transcript_feature_id: accounting.transcript_feature_id,
                        ensembl_entry_id: ensembl_entry_id.map(|value| value.to_string()),
                        ensembl_transcript_id: None,
                        current_contributing_exons: accounting.contributing_exons.clone(),
                        ensembl_contributing_exons: vec![],
                        matched_exon_ordinals: vec![],
                        missing_in_ensembl_ordinals: accounting
                            .contributing_exons
                            .iter()
                            .map(|exon| exon.ordinal)
                            .collect(),
                        excess_in_ensembl_ordinals: vec![],
                        boundary_differences: vec![],
                        status: "missing_ensembl_evidence".to_string(),
                        warnings: vec![],
                    });
                let fallback_peptide_compare =
                    peptide_compare.unwrap_or_else(|| UniprotEnsemblPeptideCompareRow {
                        transcript_id: accounting.transcript_id.clone(),
                        transcript_label: accounting.transcript_label.clone(),
                        transcript_feature_id: accounting.transcript_feature_id,
                        ensembl_entry_id: ensembl_entry_id.map(|value| value.to_string()),
                        derived_protein_length_aa: accounting.derived_protein_length_aa,
                        uniprot_protein_length_aa: entry.sequence_length,
                        ensembl_protein_length_aa: None,
                        comparison_mode: UniprotPeptideComparisonMode::Unavailable,
                        init_met_declared: accounting.init_met_declared,
                        direct_mismatches: vec![],
                        global_alignment: None,
                        variant_feature_evidence: vec![],
                        status: "missing_ensembl_evidence".to_string(),
                        warnings: vec![],
                    });
                let (status, mismatch_reasons) = Self::audit_row_status_from_parts(
                    &link_row,
                    accounting,
                    &fallback_exon_compare,
                    &fallback_peptide_compare,
                );
                UniprotProjectionAuditRow {
                    transcript_id: accounting.transcript_id.clone(),
                    transcript_label: accounting.transcript_label.clone(),
                    transcript_feature_id: accounting.transcript_feature_id,
                    status,
                    mismatch_reasons,
                    link_resolution: link_row,
                    accounting: accounting.clone(),
                    ensembl_exon_compare: Some(fallback_exon_compare),
                    peptide_compare: Some(fallback_peptide_compare),
                }
            })
            .collect::<Vec<_>>();
        let email_draft = Self::build_uniprot_projection_audit_email_draft(entry, &rows);
        let protein_isoform_inventory = Self::uniprot_protein_isoform_inventory(entry);
        UniprotProjectionAuditReport {
            schema: UNIPROT_PROJECTION_AUDIT_REPORT_SCHEMA.to_string(),
            report_id: report_id.to_string(),
            projection_id: projection.projection_id.clone(),
            entry_id: projection.entry_id.clone(),
            seq_id: projection.seq_id.clone(),
            transcript_id_filter: projection.transcript_id_filter.clone(),
            ensembl_entry_id: ensembl_entry_id
                .map(str::trim)
                .filter(|value| !value.is_empty())
                .map(|value| value.to_string()),
            generated_at_unix_ms: Self::now_unix_ms(),
            op_id,
            run_id,
            rows,
            protein_isoform_inventory,
            warnings: link_report
                .warnings
                .iter()
                .chain(accounting_report.warnings.iter())
                .chain(exon_compare_report.warnings.iter())
                .chain(peptide_compare_report.warnings.iter())
                .cloned()
                .collect(),
            maintainer_email_draft: email_draft,
        }
    }

    pub(crate) fn uniprot_protein_isoform_inventory(entry: &UniprotEntry) -> UniprotProteinIsoformInventory {
        let parsed = if entry.alternative_products == Default::default()
            && !entry.raw_swiss_prot_text.trim().is_empty()
        {
            parse_alternative_products(&entry.raw_swiss_prot_text)
        } else {
            entry.alternative_products.clone()
        };
        let mut warnings = parsed.warnings.clone();
        let mut targets = vec![];
        for isoform in &parsed.named_isoforms {
            let Some(primary_id) = isoform.isoform_ids.first().cloned() else {
                continue;
            };
            targets.push(UniprotProteinIsoformInventoryTarget {
                entry_id: entry.entry_id.clone(),
                isoform_id: primary_id,
                name: isoform.name.clone(),
                synonyms: isoform.synonyms.clone(),
                isoform_id_aliases: isoform.isoform_ids.iter().skip(1).cloned().collect(),
                is_canonical: isoform
                    .sequence_status
                    .as_deref()
                    .is_some_and(|value| value.eq_ignore_ascii_case("displayed")),
                sequence_status: isoform.sequence_status.clone(),
            });
        }
        let count_matches = parsed
            .declared_named_isoform_count
            .is_some_and(|declared| declared == parsed.named_isoforms.len());
        let unique_target_count = targets
            .iter()
            .map(|target| (target.entry_id.as_str(), target.isoform_id.as_str()))
            .collect::<BTreeSet<_>>()
            .len();
        if unique_target_count != targets.len() {
            warnings.push(
                "UniProt alternative products contain duplicate primary isoform ids.".to_string(),
            );
        }
        let status = if !parsed.named_isoforms.is_empty() {
            if count_matches && targets.len() == parsed.named_isoforms.len() && warnings.is_empty()
            {
                UniprotProteinIsoformInventoryStatus::Complete
            } else {
                UniprotProteinIsoformInventoryStatus::Incomplete
            }
        } else if parsed.declared_named_isoform_count.unwrap_or(0) == 0 && warnings.is_empty() {
            let canonical_id = if entry.accession.trim().is_empty() {
                entry.entry_id.clone()
            } else {
                entry.accession.clone()
            };
            targets.push(UniprotProteinIsoformInventoryTarget {
                entry_id: entry.entry_id.clone(),
                isoform_id: canonical_id,
                name: "Canonical UniProt protein".to_string(),
                is_canonical: true,
                sequence_status: Some("Displayed".to_string()),
                ..UniprotProteinIsoformInventoryTarget::default()
            });
            UniprotProteinIsoformInventoryStatus::CanonicalOnly
        } else {
            UniprotProteinIsoformInventoryStatus::Incomplete
        };
        if status == UniprotProteinIsoformInventoryStatus::Incomplete {
            warnings.push(
                "The UniProt alternative-product inventory is incomplete; do not derive a mandatory assay universe from this audit."
                    .to_string(),
            );
        }
        targets.sort_by(|left, right| {
            left.entry_id
                .cmp(&right.entry_id)
                .then(left.isoform_id.cmp(&right.isoform_id))
        });
        warnings.sort();
        warnings.dedup();
        UniprotProteinIsoformInventory {
            entry_id: entry.entry_id.clone(),
            declared_named_isoform_count: parsed.declared_named_isoform_count,
            status,
            targets,
            warnings,
        }
    }

    fn build_uniprot_projection_audit_email_draft(
        entry: &UniprotEntry,
        rows: &[UniprotProjectionAuditRow],
    ) -> Option<UniprotProjectionAuditEmailDraft> {
        let failing = rows
            .iter()
            .filter(|row| row.status != UniprotProjectionAuditRowStatus::Consistent)
            .collect::<Vec<_>>();
        if failing.is_empty() {
            return None;
        }
        let mut body = String::new();
        body.push_str("Dear UniProt maintainers,\n\n");
        body.push_str(&format!(
            "GENtle flagged a presumed inconsistency in the transcript-to-protein mapping for UniProt entry {} ({}) during a local cross-check against projected transcript structure and imported Ensembl evidence. This is an unsent local draft for human review.\n\n",
            entry.entry_id, entry.accession
        ));
        for row in &failing {
            let peptide_mode = row
                .peptide_compare
                .as_ref()
                .map(|value| value.comparison_mode.as_str())
                .unwrap_or("unavailable");
            body.push_str(&format!(
                "- Transcript {} ({}): exon_nt_sum={}, untranslated_5prime_nt={}, untranslated_3prime_nt={}, translated_nt={}, divisible_by_3={}, expected_aa_count={}, uniprot_aa_count={}, comparison_mode={}. Reasons: {}.\n",
                row.transcript_id,
                row.transcript_label,
                row.accounting.contributing_exon_nt_sum,
                row.accounting.untranslated_5prime_nt,
                row.accounting.untranslated_3prime_nt,
                row.accounting.translated_nt,
                row.accounting.translated_nt_divisible_by_3,
                row.accounting.expected_aa_count,
                row.accounting.uniprot_aa_count,
                peptide_mode,
                if row.mismatch_reasons.is_empty() {
                    "none".to_string()
                } else {
                    row.mismatch_reasons.join(", ")
                }
            ));
        }
        body.push_str(
            "\nThis may reflect a presumed inconsistency in transcript projection, exon/CDS selection, or associated protein annotation rather than a definite UniProt error. We are only surfacing the local comparison numbers here for review.\n",
        );
        Some(UniprotProjectionAuditEmailDraft {
            subject: format!(
                "Draft: presumed transcript/protein inconsistency for UniProt entry {}",
                entry.entry_id
            ),
            body,
            failing_transcript_ids: failing
                .iter()
                .map(|row| row.transcript_id.clone())
                .collect(),
        })
    }

    fn build_uniprot_projection_audit_parity_report(
        report_id: &str,
        direct_report: UniprotProjectionAuditReport,
        composed_report: UniprotProjectionAuditReport,
        op_id: Option<String>,
        run_id: Option<String>,
    ) -> UniprotProjectionAuditParityReport {
        let direct_rows = direct_report
            .rows
            .iter()
            .map(|row| (row.transcript_id.clone(), row))
            .collect::<BTreeMap<_, _>>();
        let composed_rows = composed_report
            .rows
            .iter()
            .map(|row| (row.transcript_id.clone(), row))
            .collect::<BTreeMap<_, _>>();
        let transcript_ids = direct_rows
            .keys()
            .chain(composed_rows.keys())
            .cloned()
            .collect::<BTreeSet<_>>();
        let rows = transcript_ids
            .into_iter()
            .map(|transcript_id| {
                let direct = direct_rows.get(&transcript_id);
                let composed = composed_rows.get(&transcript_id);
                let direct_status = direct.map(|row| row.status).unwrap_or_default();
                let composed_status = composed.map(|row| row.status).unwrap_or_default();
                let statuses_match = direct_status == composed_status;
                let accounting_match = match (direct, composed) {
                    (Some(left), Some(right)) => {
                        left.accounting.contributing_exon_nt_sum
                            == right.accounting.contributing_exon_nt_sum
                            && left.accounting.untranslated_5prime_nt
                                == right.accounting.untranslated_5prime_nt
                            && left.accounting.untranslated_3prime_nt
                                == right.accounting.untranslated_3prime_nt
                            && left.accounting.translated_nt == right.accounting.translated_nt
                            && left.accounting.expected_aa_count
                                == right.accounting.expected_aa_count
                    }
                    _ => false,
                };
                let mismatch_reason_match = match (direct, composed) {
                    (Some(left), Some(right)) => {
                        let mut left_reasons = left.mismatch_reasons.clone();
                        let mut right_reasons = right.mismatch_reasons.clone();
                        left_reasons.sort();
                        right_reasons.sort();
                        left_reasons == right_reasons
                    }
                    _ => false,
                };
                let comparison_mode_match = match (direct, composed) {
                    (Some(left), Some(right)) => {
                        left.peptide_compare
                            .as_ref()
                            .map(|value| value.comparison_mode)
                            == right
                                .peptide_compare
                                .as_ref()
                                .map(|value| value.comparison_mode)
                    }
                    _ => false,
                };
                let mut differences = vec![];
                if !statuses_match {
                    differences.push("status".to_string());
                }
                if !accounting_match {
                    differences.push("accounting".to_string());
                }
                if !mismatch_reason_match {
                    differences.push("mismatch_reasons".to_string());
                }
                if !comparison_mode_match {
                    differences.push("comparison_mode".to_string());
                }
                UniprotProjectionAuditParityRow {
                    transcript_id,
                    direct_status,
                    composed_status,
                    statuses_match,
                    accounting_match,
                    mismatch_reason_match,
                    comparison_mode_match,
                    differences,
                }
            })
            .collect::<Vec<_>>();
        let direct_failing = direct_report
            .maintainer_email_draft
            .as_ref()
            .map(|draft| {
                draft
                    .failing_transcript_ids
                    .iter()
                    .cloned()
                    .collect::<BTreeSet<_>>()
            })
            .unwrap_or_default();
        let composed_failing = composed_report
            .maintainer_email_draft
            .as_ref()
            .map(|draft| {
                draft
                    .failing_transcript_ids
                    .iter()
                    .cloned()
                    .collect::<BTreeSet<_>>()
            })
            .unwrap_or_default();
        UniprotProjectionAuditParityReport {
            schema: UNIPROT_PROJECTION_AUDIT_PARITY_REPORT_SCHEMA.to_string(),
            report_id: report_id.to_string(),
            projection_id: direct_report.projection_id.clone(),
            entry_id: direct_report.entry_id.clone(),
            seq_id: direct_report.seq_id.clone(),
            transcript_id_filter: direct_report.transcript_id_filter.clone(),
            ensembl_entry_id: direct_report.ensembl_entry_id.clone(),
            generated_at_unix_ms: Self::now_unix_ms(),
            op_id,
            run_id,
            direct_report,
            composed_report,
            rows,
            email_draft_transcripts_match: direct_failing == composed_failing,
            warnings: vec![],
        }
    }

    pub fn resolve_uniprot_ensembl_links(
        &self,
        projection_id: &str,
        transcript_id: Option<&str>,
    ) -> Result<UniprotEnsemblLinkReport, EngineError> {
        let projection = self.get_uniprot_genome_projection(projection_id)?;
        let entry = self.get_uniprot_entry(&projection.entry_id)?;
        let normalized_filter = transcript_id
            .map(Self::normalize_transcript_probe)
            .filter(|value| !value.is_empty());
        let rows = projection
            .transcript_projections
            .iter()
            .filter(|transcript| {
                normalized_filter.as_ref().is_none_or(|needle| {
                    Self::normalize_transcript_probe(&transcript.transcript_id) == *needle
                })
            })
            .map(|transcript| Self::build_uniprot_link_resolution_row(&entry, transcript))
            .collect::<Vec<_>>();
        Ok(UniprotEnsemblLinkReport {
            schema: UNIPROT_ENSEMBL_LINKS_SCHEMA.to_string(),
            projection_id: projection.projection_id,
            entry_id: projection.entry_id,
            seq_id: projection.seq_id,
            transcript_id_filter: transcript_id
                .map(str::trim)
                .filter(|value| !value.is_empty())
                .map(|value| value.to_string()),
            rows,
            warnings: projection.warnings,
        })
    }

    pub fn summarize_uniprot_projection_transcript_accounting(
        &self,
        projection_id: &str,
        transcript_id: Option<&str>,
    ) -> Result<UniprotProjectionTranscriptAccountingReport, EngineError> {
        let projection = self.get_uniprot_genome_projection(projection_id)?;
        let entry = self.get_uniprot_entry(&projection.entry_id)?;
        let normalized_filter = transcript_id
            .map(Self::normalize_transcript_probe)
            .filter(|value| !value.is_empty());
        let mut rows = vec![];
        let mut warnings = projection.warnings.clone();
        for transcript in projection
            .transcript_projections
            .iter()
            .filter(|transcript| {
                normalized_filter.as_ref().is_none_or(|needle| {
                    Self::normalize_transcript_probe(&transcript.transcript_id) == *needle
                })
            })
        {
            match self.derive_uniprot_projection_transcript_context(&projection.seq_id, transcript)
            {
                Ok(derived) => rows.push(Self::summarize_translation_accounting(
                    &derived.transcript_id,
                    &derived.transcript_label,
                    Some(derived.transcript_feature_id),
                    derived.is_reverse,
                    derived.derivation.as_ref(),
                    &derived.transcript_exons_1based,
                    Some(&derived.genomic_cds_ranges_1based),
                    &entry,
                )),
                Err(err) => warnings.push(format!(
                    "Transcript '{}' could not be prepared for accounting: {}",
                    transcript.transcript_id, err.message
                )),
            }
        }
        Ok(UniprotProjectionTranscriptAccountingReport {
            schema: UNIPROT_PROJECTION_TRANSCRIPT_ACCOUNTING_SCHEMA.to_string(),
            projection_id: projection.projection_id,
            entry_id: projection.entry_id,
            seq_id: projection.seq_id,
            transcript_id_filter: transcript_id
                .map(str::trim)
                .filter(|value| !value.is_empty())
                .map(|value| value.to_string()),
            rows,
            warnings,
        })
    }

    pub fn compare_uniprot_projection_to_ensembl_exons(
        &self,
        projection_id: &str,
        transcript_id: Option<&str>,
        ensembl_entry_id: Option<&str>,
    ) -> Result<UniprotEnsemblExonCompareReport, EngineError> {
        let projection = self.get_uniprot_genome_projection(projection_id)?;
        let entry = self.get_uniprot_entry(&projection.entry_id)?;
        let accounting =
            self.summarize_uniprot_projection_transcript_accounting(projection_id, transcript_id)?;
        let links = self.resolve_uniprot_ensembl_links(projection_id, transcript_id)?;
        let mut rows = vec![];
        let mut warnings = vec![];
        for current in &accounting.rows {
            let link_row = links
                .rows
                .iter()
                .find(|row| row.transcript_id == current.transcript_id)
                .cloned()
                .unwrap_or_default();
            let resolved_entry = match self
                .resolve_ensembl_entry_for_projection_transcript(ensembl_entry_id, &link_row)
            {
                Ok(entry) => entry,
                Err(err) => {
                    warnings.push(err.message.clone());
                    None
                }
            };
            let ensembl_accounting = resolved_entry.as_ref().and_then(|resolved| {
                Self::build_ensembl_accounting_row(&current.transcript_id, resolved, &entry)
            });
            rows.push(Self::build_exon_compare_row(
                current,
                resolved_entry.as_ref(),
                ensembl_accounting.as_ref(),
            ));
        }
        Ok(UniprotEnsemblExonCompareReport {
            schema: UNIPROT_ENSEMBL_EXON_COMPARE_SCHEMA.to_string(),
            projection_id: projection.projection_id,
            entry_id: projection.entry_id,
            seq_id: projection.seq_id,
            transcript_id_filter: transcript_id
                .map(str::trim)
                .filter(|value| !value.is_empty())
                .map(|value| value.to_string()),
            ensembl_entry_id: ensembl_entry_id
                .map(str::trim)
                .filter(|value| !value.is_empty())
                .map(|value| value.to_string()),
            rows,
            warnings,
        })
    }

    pub fn compare_uniprot_variant_features_to_ensembl_peptide(
        &self,
        projection_id: &str,
        transcript_id: Option<&str>,
        ensembl_entry_id: Option<&str>,
    ) -> Result<UniprotEnsemblPeptideCompareReport, EngineError> {
        let projection = self.get_uniprot_genome_projection(projection_id)?;
        let entry = self.get_uniprot_entry(&projection.entry_id)?;
        let accounting =
            self.summarize_uniprot_projection_transcript_accounting(projection_id, transcript_id)?;
        let links = self.resolve_uniprot_ensembl_links(projection_id, transcript_id)?;
        let mut rows = vec![];
        let mut warnings = vec![];
        for current in &accounting.rows {
            let link_row = links
                .rows
                .iter()
                .find(|row| row.transcript_id == current.transcript_id)
                .cloned()
                .unwrap_or_default();
            let resolved_entry = match self
                .resolve_ensembl_entry_for_projection_transcript(ensembl_entry_id, &link_row)
            {
                Ok(entry) => entry,
                Err(err) => {
                    warnings.push(err.message.clone());
                    None
                }
            };
            rows.push(self.build_peptide_compare_row(current, resolved_entry.as_ref(), &entry)?);
        }
        Ok(UniprotEnsemblPeptideCompareReport {
            schema: UNIPROT_ENSEMBL_PEPTIDE_COMPARE_SCHEMA.to_string(),
            projection_id: projection.projection_id,
            entry_id: projection.entry_id,
            seq_id: projection.seq_id,
            transcript_id_filter: transcript_id
                .map(str::trim)
                .filter(|value| !value.is_empty())
                .map(|value| value.to_string()),
            ensembl_entry_id: ensembl_entry_id
                .map(str::trim)
                .filter(|value| !value.is_empty())
                .map(|value| value.to_string()),
            rows,
            warnings,
        })
    }

    pub fn audit_uniprot_projection_consistency_from_primitives(
        &self,
        projection_id: &str,
        transcript_id: Option<&str>,
        report_id: &str,
        ensembl_entry_id: Option<&str>,
        op_id: Option<String>,
        run_id: Option<String>,
    ) -> Result<UniprotProjectionAuditReport, EngineError> {
        let projection = self.get_uniprot_genome_projection(projection_id)?;
        let entry = self.get_uniprot_entry(&projection.entry_id)?;
        let links = self.resolve_uniprot_ensembl_links(projection_id, transcript_id)?;
        let accounting =
            self.summarize_uniprot_projection_transcript_accounting(projection_id, transcript_id)?;
        let exon_compare = self.compare_uniprot_projection_to_ensembl_exons(
            projection_id,
            transcript_id,
            ensembl_entry_id,
        )?;
        let peptide_compare = self.compare_uniprot_variant_features_to_ensembl_peptide(
            projection_id,
            transcript_id,
            ensembl_entry_id,
        )?;
        Ok(Self::compose_uniprot_projection_audit_report(
            report_id,
            &projection,
            &entry,
            ensembl_entry_id,
            op_id,
            run_id,
            &links,
            &accounting,
            &exon_compare,
            &peptide_compare,
        ))
    }

    pub fn audit_uniprot_projection_parity_from_primitives(
        &self,
        projection_id: &str,
        transcript_id: Option<&str>,
        report_id: &str,
        ensembl_entry_id: Option<&str>,
        op_id: Option<String>,
        run_id: Option<String>,
    ) -> Result<UniprotProjectionAuditParityReport, EngineError> {
        let direct_report = self.audit_uniprot_projection_consistency_from_primitives(
            projection_id,
            transcript_id,
            report_id,
            ensembl_entry_id,
            op_id.clone(),
            run_id.clone(),
        )?;
        let projection = self.get_uniprot_genome_projection(projection_id)?;
        let entry = self.get_uniprot_entry(&projection.entry_id)?;
        let links = self.resolve_uniprot_ensembl_links(projection_id, transcript_id)?;
        let accounting =
            self.summarize_uniprot_projection_transcript_accounting(projection_id, transcript_id)?;
        let exon_compare = self.compare_uniprot_projection_to_ensembl_exons(
            projection_id,
            transcript_id,
            ensembl_entry_id,
        )?;
        let peptide_compare = self.compare_uniprot_variant_features_to_ensembl_peptide(
            projection_id,
            transcript_id,
            ensembl_entry_id,
        )?;
        let composed_report = Self::compose_uniprot_projection_audit_report(
            report_id,
            &projection,
            &entry,
            ensembl_entry_id,
            op_id.clone(),
            run_id.clone(),
            &links,
            &accounting,
            &exon_compare,
            &peptide_compare,
        );
        Ok(Self::build_uniprot_projection_audit_parity_report(
            report_id,
            direct_report,
            composed_report,
            op_id,
            run_id,
        ))
    }

    fn uniprot_feature_query_profile_species_label(
        profile: TranslationSpeedProfile,
    ) -> (&'static str, Option<&'static str>) {
        Self::translation_speed_profile_reference_species(profile)
    }

    fn build_uniprot_feature_query_optimized_dna(
        amino_acid_sequence: &str,
        profile: TranslationSpeedProfile,
    ) -> (String, Vec<String>) {
        let (species_label, profile_warning) =
            Self::uniprot_feature_query_profile_species_label(profile);
        let mut warnings = vec![];
        if let Some(warning) = profile_warning {
            warnings.push(warning.to_string());
        }
        let mut out = String::new();
        for (idx, residue) in amino_acid_sequence.chars().enumerate() {
            let aa = if residue == '*' {
                STOP_CODON
            } else {
                residue.to_ascii_uppercase()
            };
            let codon = AMINO_ACIDS
                .preferred_species_codon(aa, species_label)
                .or_else(|| AMINO_ACIDS.preferred_species_codon(aa, "Default"))
                .or_else(|| {
                    let mut candidates = AMINO_ACIDS.aa2codons(aa, Some(1));
                    candidates.sort();
                    candidates
                        .into_iter()
                        .next()
                        .map(|codon| String::from_utf8_lossy(&codon).to_string())
                })
                .unwrap_or_else(|| {
                    warnings.push(format!(
                        "Protein residue {} ('{}') has no bundled preferred codon; used 'NNN'.",
                        idx + 1,
                        residue
                    ));
                    "NNN".to_string()
                });
            out.push_str(&codon);
        }
        (out, warnings)
    }

    fn uniprot_feature_projection_match_fields(
        feature: &UniprotFeatureProjection,
        query_lower: &str,
    ) -> Vec<String> {
        let mut fields = vec![];
        if feature
            .feature_key
            .to_ascii_lowercase()
            .contains(query_lower)
        {
            fields.push("feature_key".to_string());
        }
        if feature
            .feature_note
            .as_deref()
            .map(|note| note.to_ascii_lowercase().contains(query_lower))
            .unwrap_or(false)
        {
            fields.push("feature_note".to_string());
        }
        fields
    }

    fn uniprot_feature_projection_label(feature: &UniprotFeatureProjection) -> String {
        match feature
            .feature_note
            .as_deref()
            .map(str::trim)
            .filter(|value| !value.is_empty())
        {
            Some(note) => format!(
                "{} '{}' (aa {}..{})",
                feature.feature_key, note, feature.aa_start, feature.aa_end
            ),
            None => format!(
                "{} (aa {}..{})",
                feature.feature_key, feature.aa_start, feature.aa_end
            ),
        }
    }

    fn extract_uniprot_feature_amino_acid_sequence(
        protein_sequence: &str,
        aa_start: usize,
        aa_end: usize,
    ) -> String {
        if aa_start == 0 || aa_end < aa_start {
            return String::new();
        }
        protein_sequence
            .chars()
            .skip(aa_start.saturating_sub(1))
            .take(aa_end.saturating_sub(aa_start).saturating_add(1))
            .collect()
    }

    fn resolve_uniprot_projection_transcript_feature<'a>(
        seq: &'a DNAsequence,
        projection: &UniprotTranscriptProjection,
    ) -> Option<(usize, &'a gb_io::seq::Feature)> {
        let normalized = Self::normalize_transcript_probe(&projection.transcript_id);
        if let Some(feature_id) = projection.transcript_feature_id
            && let Some(feature) = seq.features().get(feature_id)
            && Self::is_mrna_feature(feature)
            && Self::feature_transcript_match_keys(feature, feature_id)
                .iter()
                .any(|candidate| candidate == &normalized)
        {
            return Some((feature_id, feature));
        }
        seq.features()
            .iter()
            .enumerate()
            .find(|(feature_id, feature)| {
                Self::is_mrna_feature(feature)
                    && Self::feature_transcript_match_keys(feature, *feature_id)
                        .iter()
                        .any(|candidate| candidate == &normalized)
            })
    }

    fn transcript_feature_exon_ranges_1based(feature: &gb_io::seq::Feature) -> Vec<(usize, usize)> {
        let mut ranges = vec![];
        collect_location_ranges_usize(&feature.location, &mut ranges);
        ranges.sort_unstable_by(|a, b| a.0.cmp(&b.0).then(a.1.cmp(&b.1)));
        ranges
            .into_iter()
            .filter(|(start, end)| end > start)
            .map(|(start, end)| (start.saturating_add(1), end))
            .collect()
    }

    fn transcript_feature_cds_ranges_1based(feature: &gb_io::seq::Feature) -> Vec<(usize, usize)> {
        Self::feature_qualifier_ranges_0based(feature, "cds_ranges_1based")
            .into_iter()
            .map(|(start, end)| (start.saturating_add(1), end))
            .collect()
    }

    fn transcript_projection_coding_exon_ranges_1based(
        projection: &UniprotTranscriptProjection,
    ) -> Vec<(usize, usize)> {
        let mut ranges = projection
            .aa_segments
            .iter()
            .map(|segment| {
                (
                    segment.genomic_start_1based.min(segment.genomic_end_1based),
                    segment.genomic_start_1based.max(segment.genomic_end_1based),
                )
            })
            .filter(|(start, end)| *start > 0 && *end >= *start)
            .collect::<Vec<_>>();
        ranges.sort_unstable_by(|a, b| a.0.cmp(&b.0).then(a.1.cmp(&b.1)));
        ranges.dedup();
        ranges
    }

    fn order_ranges_1based_for_transcript(
        mut ranges: Vec<(usize, usize)>,
        is_reverse: bool,
    ) -> Vec<(usize, usize)> {
        ranges.sort_unstable_by(|a, b| a.0.cmp(&b.0).then(a.1.cmp(&b.1)));
        if is_reverse {
            ranges.reverse();
        }
        ranges
    }

    fn build_uniprot_feature_exon_spans(
        exon_ranges_1based: &[(usize, usize)],
        genomic_segments: &[UniprotFeatureCodingDnaSegment],
    ) -> Vec<UniprotFeatureCodingDnaExonSpan> {
        let mut by_exon: BTreeMap<usize, UniprotFeatureCodingDnaExonSpan> = BTreeMap::new();
        for segment in genomic_segments {
            let seg_start = segment.genomic_start_1based.min(segment.genomic_end_1based);
            let seg_end = segment.genomic_start_1based.max(segment.genomic_end_1based);
            for (idx, (exon_start, exon_end)) in exon_ranges_1based.iter().enumerate() {
                let overlap_start = seg_start.max(*exon_start);
                let overlap_end = seg_end.min(*exon_end);
                if overlap_end < overlap_start {
                    continue;
                }
                by_exon
                    .entry(idx + 1)
                    .and_modify(|row| {
                        row.coding_start_1based = row.coding_start_1based.min(overlap_start);
                        row.coding_end_1based = row.coding_end_1based.max(overlap_end);
                    })
                    .or_insert_with(|| UniprotFeatureCodingDnaExonSpan {
                        exon_ordinal: idx + 1,
                        exon_start_1based: *exon_start,
                        exon_end_1based: *exon_end,
                        coding_start_1based: overlap_start,
                        coding_end_1based: overlap_end,
                    });
            }
        }
        by_exon.into_values().collect()
    }

    fn build_uniprot_feature_exon_pairs(
        exon_spans: &[UniprotFeatureCodingDnaExonSpan],
    ) -> Vec<UniprotFeatureCodingDnaExonPair> {
        exon_spans
            .windows(2)
            .filter_map(|window| {
                let from = window.first()?;
                let to = window.get(1)?;
                Some(UniprotFeatureCodingDnaExonPair {
                    from_exon_ordinal: from.exon_ordinal,
                    to_exon_ordinal: to.exon_ordinal,
                })
            })
            .collect()
    }

    pub fn query_uniprot_feature_coding_dna(
        &self,
        projection_id: &str,
        feature_query: &str,
        transcript_filter: Option<&str>,
        query_mode: UniprotFeatureCodingDnaQueryMode,
        translation_speed_profile: Option<TranslationSpeedProfile>,
    ) -> Result<UniprotFeatureCodingDnaQueryReport, EngineError> {
        let projection = self.get_uniprot_genome_projection(projection_id)?;
        let entry = self.get_uniprot_entry(&projection.entry_id)?;
        let seq = self
            .state
            .sequences
            .get(&projection.seq_id)
            .ok_or_else(|| EngineError {
                code: ErrorCode::NotFound,
                message: format!("Sequence '{}' not found", projection.seq_id),

                cause_chain: vec![],
            })?;
        let feature_query = feature_query.trim();
        if feature_query.is_empty() {
            return Err(EngineError {
                code: ErrorCode::InvalidInput,
                message: "Protein feature query cannot be empty".to_string(),

                cause_chain: vec![],
            });
        }
        let transcript_filter = transcript_filter
            .map(str::trim)
            .filter(|value| !value.is_empty())
            .map(|value| value.to_string());
        let normalized_transcript_filter = transcript_filter
            .as_deref()
            .map(Self::normalize_transcript_probe)
            .filter(|value| !value.is_empty());
        let query_lower = feature_query.to_ascii_lowercase();
        let resolved_profile = match query_mode {
            UniprotFeatureCodingDnaQueryMode::GenomicAsEncoded => None,
            _ => translation_speed_profile
                .map(|profile| {
                    Self::translation_speed_profile_resolution_from_profile(
                        profile,
                        TranslationSpeedProfileSource::ExplicitRequest,
                        None,
                    )
                })
                .or_else(|| {
                    Self::infer_translation_speed_profile_from_organism(entry.organism.as_deref())
                }),
        };

        let mut warnings = projection.warnings.clone();
        if let Some(resolved_profile) = resolved_profile.as_ref() {
            warnings.extend(resolved_profile.warnings.iter().cloned());
        }
        if !matches!(
            query_mode,
            UniprotFeatureCodingDnaQueryMode::GenomicAsEncoded
        ) && resolved_profile.is_none()
        {
            warnings.push(
                "Could not resolve a translation-speed profile automatically; translation_speed_optimized_dna will be omitted unless an explicit profile is supplied."
                    .to_string(),
            );
        }

        let mut matches: Vec<UniprotFeatureCodingDnaMatch> = vec![];
        let mut available_labels = BTreeSet::new();
        for transcript in &projection.transcript_projections {
            if let Some(filter) = normalized_transcript_filter.as_deref()
                && Self::normalize_transcript_probe(&transcript.transcript_id) != filter
            {
                continue;
            }

            let transcript_feature =
                Self::resolve_uniprot_projection_transcript_feature(seq, transcript);
            let is_reverse = transcript.strand.trim() == "-";
            let ordered_exon_ranges_1based = if let Some((_, feature)) = transcript_feature {
                let transcript_exon_ranges = Self::transcript_feature_exon_ranges_1based(feature);
                let transcript_cds_ranges = Self::transcript_feature_cds_ranges_1based(feature);
                let preferred_ranges =
                    if transcript_exon_ranges.len() <= 1 && transcript_cds_ranges.len() > 1 {
                        transcript_cds_ranges
                    } else {
                        transcript_exon_ranges
                    };
                Self::order_ranges_1based_for_transcript(preferred_ranges, is_reverse)
            } else {
                Self::order_ranges_1based_for_transcript(
                    Self::transcript_projection_coding_exon_ranges_1based(transcript),
                    is_reverse,
                )
            };

            for feature in &transcript.feature_projections {
                available_labels.insert(Self::uniprot_feature_projection_label(feature));
                let matched_feature_fields =
                    Self::uniprot_feature_projection_match_fields(feature, &query_lower);
                if matched_feature_fields.is_empty() {
                    continue;
                }

                let amino_acid_sequence = Self::extract_uniprot_feature_amino_acid_sequence(
                    &entry.sequence,
                    feature.aa_start,
                    feature.aa_end,
                );
                let mut match_warnings = transcript.warnings.clone();
                if amino_acid_sequence.is_empty() {
                    match_warnings.push(format!(
                        "Feature aa span {}..{} could not be sliced from UniProt entry '{}'.",
                        feature.aa_start, feature.aa_end, entry.entry_id
                    ));
                }

                let mut genomic_segments = vec![];
                let mut genomic_coding_dna = String::new();
                for segment in &feature.genomic_segments {
                    let seg_start = segment.genomic_start_1based.min(segment.genomic_end_1based);
                    let seg_end = segment.genomic_start_1based.max(segment.genomic_end_1based);
                    let raw = Self::sequence_slice_upper(seq, seg_start.saturating_sub(1), seg_end);
                    if raw.is_empty() {
                        match_warnings.push(format!(
                            "Could not extract genomic DNA for transcript '{}' segment {}..{}.",
                            transcript.transcript_id, seg_start, seg_end
                        ));
                        continue;
                    }
                    let coding_text = if is_reverse {
                        String::from_utf8_lossy(&Self::reverse_complement_bytes(raw.as_bytes()))
                            .to_string()
                    } else {
                        raw
                    };
                    genomic_coding_dna.push_str(&coding_text);
                    genomic_segments.push(UniprotFeatureCodingDnaSegment {
                        aa_start: segment.aa_start,
                        aa_end: segment.aa_end,
                        genomic_start_1based: seg_start,
                        genomic_end_1based: seg_end,
                        strand: segment.strand.clone(),
                    });
                }

                let exon_spans = Self::build_uniprot_feature_exon_spans(
                    &ordered_exon_ranges_1based,
                    &genomic_segments,
                );
                if exon_spans.is_empty() {
                    match_warnings.push(
                        "Could not determine exon attribution for this feature span.".to_string(),
                    );
                } else if transcript_feature.is_none() {
                    match_warnings.push(
                        "Transcript feature could not be resolved back in the current sequence; exon attribution falls back to CDS segments from the stored projection."
                            .to_string(),
                    );
                }
                let exon_pairs = Self::build_uniprot_feature_exon_pairs(&exon_spans);
                let primary_exon_ordinal =
                    (exon_spans.len() == 1).then_some(exon_spans[0].exon_ordinal);
                let primary_exon_pair = (exon_spans.len() == 2)
                    .then(|| exon_pairs.first().cloned())
                    .flatten();

                let mut optimized_warnings = vec![];
                let translation_speed_optimized_dna = if !matches!(
                    query_mode,
                    UniprotFeatureCodingDnaQueryMode::GenomicAsEncoded
                ) {
                    resolved_profile.as_ref().map(|resolution| {
                        let (optimized, local_warnings) =
                            Self::build_uniprot_feature_query_optimized_dna(
                                &amino_acid_sequence,
                                resolution.profile,
                            );
                        optimized_warnings = local_warnings;
                        optimized
                    })
                } else {
                    None
                };
                match_warnings.extend(optimized_warnings);

                matches.push(UniprotFeatureCodingDnaMatch {
                    transcript_id: transcript.transcript_id.clone(),
                    transcript_feature_id: transcript.transcript_feature_id,
                    strand: transcript.strand.clone(),
                    feature_key: feature.feature_key.clone(),
                    feature_note: feature.feature_note.clone(),
                    matched_feature_fields,
                    aa_start: feature.aa_start,
                    aa_end: feature.aa_end,
                    amino_acid_sequence,
                    genomic_segments,
                    genomic_coding_dna,
                    translation_speed_optimized_dna,
                    exon_spans,
                    exon_pairs,
                    primary_exon_ordinal,
                    primary_exon_pair,
                    crosses_exon_junction: feature.genomic_segments.len() > 1,
                    warnings: match_warnings,
                });
            }
        }

        if matches.is_empty() {
            let available = available_labels
                .into_iter()
                .take(8)
                .collect::<Vec<_>>()
                .join(", ");
            let transcript_hint = transcript_filter
                .as_deref()
                .map(|value| format!(" in transcript '{}'", value))
                .unwrap_or_default();
            let suffix = if available.is_empty() {
                "Projection currently exposes no mapped UniProt feature spans.".to_string()
            } else {
                format!("Available mapped features include: {available}.")
            };
            return Err(EngineError {
                code: ErrorCode::NotFound,
                message: format!(
                    "No mapped UniProt feature matched query '{}' in projection '{}'{}; {}",
                    feature_query, projection.projection_id, transcript_hint, suffix
                ),

                cause_chain: vec![],
            });
        }

        Ok(UniprotFeatureCodingDnaQueryReport {
            schema: UNIPROT_FEATURE_CODING_DNA_QUERY_SCHEMA.to_string(),
            projection_id: projection.projection_id,
            entry_id: projection.entry_id,
            seq_id: projection.seq_id,
            feature_query: feature_query.to_string(),
            transcript_filter,
            query_mode,
            requested_translation_speed_profile: translation_speed_profile,
            resolved_translation_speed_profile: resolved_profile.as_ref().map(|r| r.profile),
            resolved_translation_speed_profile_source: resolved_profile.as_ref().map(|r| r.source),
            resolved_translation_speed_reference_species: resolved_profile
                .as_ref()
                .map(|r| r.reference_species.clone()),
            match_count: matches.len(),
            matches,
            warnings,
        })
    }

    fn ensembl_rest_base_url() -> String {
        std::env::var(ENSEMBL_REST_BASE_ENV_VAR)
            .ok()
            .map(|value| value.trim().trim_end_matches('/').to_string())
            .filter(|value| !value.is_empty())
            .unwrap_or_else(|| DEFAULT_ENSEMBL_REST_ENDPOINT.to_string())
    }

    fn fetch_ensembl_rest_text(url: &str, label: &str, query: &str) -> Result<String, EngineError> {
        if let Some(path) = url.strip_prefix("file://") {
            let path = path.split_once('?').map(|(path, _)| path).unwrap_or(path);
            return std::fs::read_to_string(path).map_err(|e| EngineError {
                code: ErrorCode::Io,
                message: format!(
                    "Could not read Ensembl {label} fixture '{}' for '{query}': {e}",
                    path
                ),

                cause_chain: vec![],
            });
        }
        let client = reqwest::blocking::Client::builder()
            .timeout(Duration::from_secs(45))
            .build()
            .map_err(|e| EngineError {
                code: ErrorCode::Io,
                message: format!("Could not create Ensembl HTTP client: {e}"),

                cause_chain: vec![],
            })?;
        let response = client.get(url).send().map_err(|e| EngineError {
            code: ErrorCode::Io,
            message: format!("Could not fetch Ensembl {label} for '{query}': {e}"),

            cause_chain: vec![],
        })?;
        if !response.status().is_success() {
            let status = response.status();
            let detail = if status == reqwest::StatusCode::NOT_FOUND {
                format!(
                    "Ensembl {label} for '{}' was not found (HTTP {}) at '{}'",
                    query, status, url
                )
            } else {
                format!(
                    "Ensembl {label} for '{}' returned HTTP status {} at '{}'",
                    query, status, url
                )
            };
            return Err(EngineError {
                code: ErrorCode::NotFound,
                message: detail,

                cause_chain: vec![],
            });
        }
        response.text().map_err(|e| EngineError {
            code: ErrorCode::Io,
            message: format!("Could not read Ensembl {label} response for '{query}': {e}"),

            cause_chain: vec![],
        })
    }

    pub(super) fn fetch_ensembl_gene_entry_from_rest(
        query: &str,
        species: Option<&str>,
        assembly: Option<&str>,
        flank_5prime_bp: usize,
        flank_3prime_bp: usize,
        entry_id_override: Option<&str>,
    ) -> Result<EnsemblGeneEntry, EngineError> {
        let query = query.trim();
        if query.is_empty() {
            return Err(EngineError {
                code: ErrorCode::InvalidInput,
                message: "Ensembl gene query cannot be empty".to_string(),

                cause_chain: vec![],
            });
        }
        let resolved_query = resolve_ensembl_gene_query(query).map_err(|e| EngineError {
            code: ErrorCode::InvalidInput,
            message: e,

            cause_chain: vec![],
        })?;
        let base_url = Self::ensembl_rest_base_url();
        let (lookup_url, lookup_label) = match resolved_query.kind {
            crate::ensembl_gene::EnsemblGeneQueryKind::StableId => (
                format!(
                    "{base_url}/lookup/id/{}?content-type=application/json;expand=1",
                    resolved_query.normalized_query
                ),
                "gene lookup",
            ),
            crate::ensembl_gene::EnsemblGeneQueryKind::GeneSymbol => {
                let species = species
                    .map(str::trim)
                    .filter(|value| !value.is_empty())
                    .ok_or_else(|| EngineError {
                        code: ErrorCode::InvalidInput,
                        message: format!(
                            "Ensembl gene symbol query '{}' requires --species (for example homo_sapiens)",
                            query
                        ),
                        cause_chain: vec![],})?;
                (
                    format!(
                        "{base_url}/lookup/symbol/{species}/{}?content-type=application/json;expand=1",
                        resolved_query.normalized_query
                    ),
                    "gene symbol lookup",
                )
            }
        };
        let lookup_json = Self::fetch_ensembl_rest_text(&lookup_url, lookup_label, query)?;
        let lookup =
            crate::ensembl_gene::parse_gene_lookup_json(&lookup_json).map_err(|e| EngineError {
                code: ErrorCode::InvalidInput,
                message: format!("Could not parse Ensembl gene lookup for '{query}': {e}"),

                cause_chain: vec![],
            })?;
        if let Some(requested_assembly) = assembly.map(str::trim).filter(|value| !value.is_empty())
        {
            let resolved_assembly = lookup
                .assembly_name
                .as_deref()
                .map(str::trim)
                .filter(|value| !value.is_empty())
                .ok_or_else(|| EngineError {
                    code: ErrorCode::InvalidInput,
                    message: format!(
                        "Ensembl did not report an assembly for gene '{}'; cannot verify requested assembly '{}'",
                        lookup.gene_id, requested_assembly
                    ),
                    cause_chain: vec![],
                })?;
            if !resolved_assembly.eq_ignore_ascii_case(requested_assembly) {
                return Err(EngineError {
                    code: ErrorCode::InvalidInput,
                    message: format!(
                        "Ensembl resolved gene '{}' on assembly '{}', not requested assembly '{}'",
                        lookup.gene_id, resolved_assembly, requested_assembly
                    ),
                    cause_chain: vec![],
                });
            }
        }
        let mut sequence_url = format!(
            "{base_url}/sequence/id/{}?content-type=application/json;type=genomic",
            lookup.gene_id
        );
        if flank_5prime_bp > 0 {
            sequence_url.push_str(&format!(";expand_5prime={flank_5prime_bp}"));
        }
        if flank_3prime_bp > 0 {
            sequence_url.push_str(&format!(";expand_3prime={flank_3prime_bp}"));
        }
        let sequence_json =
            Self::fetch_ensembl_rest_text(&sequence_url, "gene genomic sequence", query)?;
        build_ensembl_gene_entry_from_rest_payloads(
            query,
            &lookup_url,
            &lookup_json,
            &sequence_url,
            &sequence_json,
            flank_5prime_bp,
            flank_3prime_bp,
            entry_id_override,
        )
        .map_err(|e| EngineError {
            code: ErrorCode::InvalidInput,
            message: format!("Could not assemble Ensembl gene entry for '{query}': {e}"),

            cause_chain: vec![],
        })
    }

    fn validate_ensembl_region_path_token(label: &str, value: &str) -> Result<String, EngineError> {
        let trimmed = value.trim();
        if trimmed.is_empty() {
            return Err(EngineError {
                code: ErrorCode::InvalidInput,
                message: format!("Ensembl region {label} cannot be empty"),

                cause_chain: vec![],
            });
        }
        if trimmed
            .chars()
            .any(|ch| ch.is_whitespace() || matches!(ch, '/' | '?' | '#' | ';' | '&' | '='))
        {
            return Err(EngineError {
                code: ErrorCode::InvalidInput,
                message: format!(
                    "Ensembl region {label} '{trimmed}' contains unsupported URL path characters"
                ),

                cause_chain: vec![],
            });
        }
        Ok(trimmed.to_string())
    }

    pub(super) fn normalize_ensembl_region_strand(
        strand: Option<char>,
    ) -> Result<char, EngineError> {
        match strand.unwrap_or('+') {
            '+' | '1' => Ok('+'),
            '-' => Ok('-'),
            other => Err(EngineError {
                code: ErrorCode::InvalidInput,
                message: format!(
                    "Ensembl region strand '{other}' is not supported (expected '+' or '-')"
                ),

                cause_chain: vec![],
            }),
        }
    }

    pub(super) fn fetch_ensembl_region_sequence_from_rest(
        species: &str,
        chromosome: &str,
        start_1based: usize,
        end_1based: usize,
        strand: Option<char>,
        coord_system_version: Option<&str>,
    ) -> Result<EnsemblRegionSequenceEntry, EngineError> {
        if start_1based == 0 || end_1based < start_1based {
            return Err(EngineError {
                code: ErrorCode::InvalidInput,
                message: format!(
                    "Ensembl region requires 1-based bounds with end >= start (got {start_1based}..{end_1based})"
                ),

                cause_chain: vec![],
            });
        }
        let species = Self::validate_ensembl_region_path_token("species", species)?;
        let chromosome = Self::validate_ensembl_region_path_token("chromosome", chromosome)?;
        let strand = Self::normalize_ensembl_region_strand(strand)?;
        let coord_system_version = coord_system_version
            .map(str::trim)
            .filter(|value| !value.is_empty())
            .map(str::to_string);
        if let Some(version) = coord_system_version.as_deref() {
            Self::validate_ensembl_region_path_token("coord_system_version", version)?;
        }
        let strand_token = if strand == '-' { "-1" } else { "1" };
        let base_url = Self::ensembl_rest_base_url();
        let mut sequence_url = format!(
            "{base_url}/sequence/region/{species}/{chromosome}:{start_1based}..{end_1based}:{strand_token}?content-type=application/json"
        );
        if let Some(version) = coord_system_version.as_deref() {
            sequence_url.push_str(";coord_system_version=");
            sequence_url.push_str(version);
        }
        let query_label = format!("{species}:{chromosome}:{start_1based}..{end_1based}:{strand}");
        let sequence_json =
            Self::fetch_ensembl_rest_text(&sequence_url, "region sequence", &query_label)?;
        let payload =
            parse_ensembl_region_sequence_json(&sequence_json).map_err(|e| EngineError {
                code: ErrorCode::InvalidInput,
                message: format!(
                    "Could not parse Ensembl region sequence for '{query_label}': {e}"
                ),

                cause_chain: vec![],
            })?;
        let sequence = payload.sequence.to_ascii_uppercase();
        Ok(EnsemblRegionSequenceEntry {
            schema: "gentle.ensembl_region_sequence.v1".to_string(),
            species,
            chromosome,
            start_1based,
            end_1based,
            strand,
            coord_system_version,
            sequence_length: sequence.len(),
            sequence,
            source: "ensembl_rest_region".to_string(),
            sequence_source_url: sequence_url,
            raw_sequence_json: sequence_json,
            payload_id: payload.id,
            payload_description: payload.description,
            molecule: payload.molecule,
        })
    }

    pub(super) fn import_ensembl_region_sequence_entry(
        &mut self,
        result: &mut OpResult,
        entry: EnsemblRegionSequenceEntry,
        output_id: Option<&str>,
    ) -> Result<SeqId, EngineError> {
        let default_id = format!(
            "ensembl_{}_{}_{}_{}",
            Self::normalize_id_token(&entry.species),
            Self::normalize_id_token(&entry.chromosome),
            entry.start_1based,
            entry.end_1based
        );
        let base_seq_id = output_id
            .map(str::trim)
            .filter(|value| !value.is_empty())
            .map(str::to_string)
            .unwrap_or(default_id);
        let seq_id = self.unique_seq_id(&base_seq_id);
        let mut dna = DNAsequence::from_sequence(&entry.sequence).map_err(|e| EngineError {
            code: ErrorCode::Internal,
            message: format!(
                "Could not construct DNA sequence for Ensembl region {}:{}-{}: {e}",
                entry.chromosome, entry.start_1based, entry.end_1based
            ),

            cause_chain: vec![],
        })?;
        dna.set_name(format!(
            "{} {}:{}-{} ({})",
            entry.species, entry.chromosome, entry.start_1based, entry.end_1based, entry.strand
        ));
        dna.set_molecule_type("dsDNA");
        if !dna.is_empty() {
            let dna_len = dna.len() as i64;
            let mut qualifiers = vec![
                ("organism".into(), Some(entry.species.clone())),
                ("chromosome".into(), Some(entry.chromosome.clone())),
                ("seq_region_name".into(), Some(entry.chromosome.clone())),
                (
                    "genomic_start_1based".into(),
                    Some(entry.start_1based.to_string()),
                ),
                (
                    "genomic_end_1based".into(),
                    Some(entry.end_1based.to_string()),
                ),
                ("strand".into(), Some(entry.strand.to_string())),
                (
                    "sequence_length_bp".into(),
                    Some(entry.sequence_length.to_string()),
                ),
                (
                    "synthetic_origin".into(),
                    Some("ensembl_region_fetch".to_string()),
                ),
                ("source_url".into(), Some(entry.sequence_source_url.clone())),
                ("label".into(), Some(format!("{} region", entry.species))),
            ];
            if let Some(version) = entry.coord_system_version.as_ref() {
                qualifiers.push(("coord_system_version".into(), Some(version.clone())));
            }
            if let Some(payload_id) = entry.payload_id.as_ref() {
                qualifiers.push(("ensembl_payload_id".into(), Some(payload_id.clone())));
            }
            if let Some(description) = entry.payload_description.as_ref() {
                qualifiers.push(("note".into(), Some(description.clone())));
            }
            if let Some(molecule) = entry.molecule.as_ref() {
                qualifiers.push(("molecule".into(), Some(molecule.clone())));
            }
            dna.features_mut().push(gb_io::seq::Feature {
                kind: "source".into(),
                location: gb_io::seq::Location::simple_range(0, dna_len),
                qualifiers,
            });
        }
        Self::prepare_sequence(&mut dna);
        self.state.sequences.insert(seq_id.clone(), dna);
        self.add_lineage_node(
            &seq_id,
            SequenceOrigin::ImportedGenomic,
            Some(&result.op_id),
        );
        result.created_seq_ids.push(seq_id.clone());
        let expected_len = entry.end_1based - entry.start_1based + 1;
        if entry.sequence_length != expected_len {
            result.warnings.push(format!(
                "Ensembl region {}:{}-{} returned {} bp; requested interval length is {} bp",
                entry.chromosome,
                entry.start_1based,
                entry.end_1based,
                entry.sequence_length,
                expected_len
            ));
        }
        let sequence_sha1 = crate::digest_utils::sha256_prefixed_str(&entry.sequence);
        self.append_genome_extraction_provenance(GenomeExtractionProvenance {
            seq_id: seq_id.clone(),
            recorded_at_unix_ms: Self::now_unix_ms(),
            operation: "FetchEnsemblRegion".to_string(),
            genome_id: format!("ensembl:{}", entry.species),
            catalog_path: "ensembl_rest".to_string(),
            cache_dir: None,
            chromosome: Some(entry.chromosome.clone()),
            start_1based: Some(entry.start_1based),
            end_1based: Some(entry.end_1based),
            gene_query: None,
            occurrence: None,
            gene_extract_mode: None,
            transcript_id: None,
            tss_1based: None,
            promoter_upstream_bp: None,
            promoter_downstream_bp: None,
            gene_id: None,
            gene_name: None,
            strand: Some(entry.strand),
            anchor_strand: Some(entry.strand),
            anchor_verified: None,
            sequence_source_type: Some(entry.source.clone()),
            annotation_source_type: None,
            sequence_source: Some(entry.sequence_source_url.clone()),
            annotation_source: None,
            sequence_sha1: Some(sequence_sha1),
            annotation_sha1: None,
        });
        result.messages.push(format!(
            "Fetched Ensembl region '{}:{}-{}' (species '{}', strand {}) as '{}'",
            entry.chromosome,
            entry.start_1based,
            entry.end_1based,
            entry.species,
            entry.strand,
            seq_id
        ));
        Ok(seq_id)
    }

    pub(super) fn fetch_ensembl_protein_entry_from_rest(
        query: &str,
        entry_id_override: Option<&str>,
    ) -> Result<EnsemblProteinEntry, EngineError> {
        let query = query.trim();
        if query.is_empty() {
            return Err(EngineError {
                code: ErrorCode::InvalidInput,
                message: "Ensembl protein query cannot be empty".to_string(),

                cause_chain: vec![],
            });
        }
        let resolved_query = resolve_ensembl_query(query).map_err(|e| EngineError {
            code: ErrorCode::InvalidInput,
            message: e,

            cause_chain: vec![],
        })?;
        let base_url = Self::ensembl_rest_base_url();

        let (protein_lookup_source_url, protein_lookup_json, transcript_id) = match resolved_query
            .kind
        {
            crate::ensembl_protein::EnsemblProteinQueryKind::Protein => {
                let lookup_url = format!(
                    "{base_url}/lookup/id/{}?content-type=application/json",
                    resolved_query.normalized_query
                );
                let lookup_json =
                    Self::fetch_ensembl_rest_text(&lookup_url, "protein lookup", query)?;
                let lookup = crate::ensembl_protein::parse_translation_lookup_json(&lookup_json)
                    .map_err(|e| EngineError {
                        code: ErrorCode::InvalidInput,
                        message: format!(
                            "Could not parse Ensembl protein lookup for '{query}': {e}"
                        ),

                        cause_chain: vec![],
                    })?;
                (
                    Some(lookup_url),
                    Some(lookup_json),
                    lookup.transcript_id.clone(),
                )
            }
            crate::ensembl_protein::EnsemblProteinQueryKind::Transcript => {
                (None, None, resolved_query.normalized_query.clone())
            }
        };

        let transcript_lookup_source_url =
            format!("{base_url}/lookup/id/{transcript_id}?content-type=application/json;expand=1");
        let transcript_lookup_json = Self::fetch_ensembl_rest_text(
            &transcript_lookup_source_url,
            "transcript lookup",
            query,
        )?;
        let transcript_lookup = crate::ensembl_protein::parse_transcript_lookup_json(
            &transcript_lookup_json,
        )
        .map_err(|e| EngineError {
            code: ErrorCode::InvalidInput,
            message: format!("Could not parse Ensembl transcript lookup for '{query}': {e}"),

            cause_chain: vec![],
        })?;
        let protein_id = transcript_lookup
            .translation_id
            .clone()
            .ok_or_else(|| EngineError {
                code: ErrorCode::InvalidInput,
                message: format!(
                    "Transcript '{}' from Ensembl query '{}' has no translated protein stable ID",
                    transcript_lookup.transcript_id, query
                ),

                cause_chain: vec![],
            })?;

        let sequence_source_url = format!(
            "{base_url}/sequence/id/{protein_id}?type=protein;content-type=application/json"
        );
        let sequence_json =
            Self::fetch_ensembl_rest_text(&sequence_source_url, "protein sequence", query)?;
        let feature_source_url = format!(
            "{base_url}/overlap/translation/{protein_id}?feature=protein_feature;content-type=application/json"
        );
        let feature_json =
            Self::fetch_ensembl_rest_text(&feature_source_url, "protein features", query)?;

        build_entry_from_rest_payloads(
            query,
            &transcript_lookup_source_url,
            &transcript_lookup_json,
            protein_lookup_source_url.as_deref(),
            protein_lookup_json.as_deref(),
            &sequence_source_url,
            &sequence_json,
            &feature_source_url,
            &feature_json,
            entry_id_override,
        )
        .map_err(|e| EngineError {
            code: ErrorCode::InvalidInput,
            message: format!("Could not assemble Ensembl protein entry for '{query}': {e}"),

            cause_chain: vec![],
        })
    }

    fn ensembl_gene_local_range_0based(
        entry: &EnsemblGeneEntry,
        start_1based: usize,
        end_1based: usize,
    ) -> Option<(i64, i64)> {
        let sequence_start = entry
            .sequence_genomic_start_1based
            .or(entry.genomic_start_1based)?;
        let sequence_end = entry
            .sequence_genomic_end_1based
            .or(entry.genomic_end_1based)?;
        if start_1based < sequence_start || end_1based > sequence_end || end_1based < start_1based {
            return None;
        }
        let (local_start, local_end) = if entry.strand == Some(-1) {
            (
                sequence_end.checked_sub(end_1based)?,
                sequence_end.checked_sub(start_1based)?.checked_add(1)?,
            )
        } else {
            (
                start_1based.checked_sub(sequence_start)?,
                end_1based.checked_sub(sequence_start)?.checked_add(1)?,
            )
        };
        if local_end <= local_start || local_end > entry.sequence_length {
            return None;
        }
        Some((local_start as i64, local_end as i64))
    }

    fn ensembl_gene_relative_strand(
        entry: &EnsemblGeneEntry,
        feature_strand: Option<i8>,
    ) -> Option<i8> {
        let strand = feature_strand.or(entry.strand)?;
        if entry.strand == Some(-1) {
            Some(-strand)
        } else {
            Some(strand)
        }
    }

    fn ensembl_gene_feature_location(
        ranges: &[(i64, i64)],
        strand: Option<i8>,
    ) -> Option<gb_io::seq::Location> {
        let mut ranges = ranges
            .iter()
            .copied()
            .filter(|(start, end)| end > start)
            .collect::<Vec<_>>();
        ranges.sort_unstable_by(|left, right| left.0.cmp(&right.0).then(left.1.cmp(&right.1)));
        ranges.dedup();
        let location = match ranges.as_slice() {
            [] => return None,
            [(start, end)] => gb_io::seq::Location::simple_range(*start, *end),
            _ => gb_io::seq::Location::Join(
                ranges
                    .iter()
                    .map(|(start, end)| gb_io::seq::Location::simple_range(*start, *end))
                    .collect(),
            ),
        };
        if strand == Some(-1) {
            Some(gb_io::seq::Location::Complement(Box::new(location)))
        } else {
            Some(location)
        }
    }

    fn ensembl_gene_transcript_exon_ranges(
        entry: &EnsemblGeneEntry,
        transcript: &EnsemblGeneTranscriptSummary,
    ) -> Vec<(i64, i64)> {
        let mut ranges = transcript
            .exons
            .iter()
            .filter_map(|exon| {
                Self::ensembl_gene_local_range_0based(entry, exon.start_1based, exon.end_1based)
            })
            .collect::<Vec<_>>();
        if ranges.is_empty()
            && let (Some(start), Some(end)) = (transcript.start_1based, transcript.end_1based)
            && let Some(range) = Self::ensembl_gene_local_range_0based(entry, start, end)
        {
            ranges.push(range);
        }
        ranges
    }

    fn ensembl_gene_translation_ranges(
        entry: &EnsemblGeneEntry,
        transcript: &EnsemblGeneTranscriptSummary,
    ) -> Vec<(i64, i64)> {
        let Some(translation) = transcript.translation.as_ref() else {
            return vec![];
        };
        let (Some(start), Some(end)) = (
            translation.genomic_start_1based,
            translation.genomic_end_1based,
        ) else {
            return vec![];
        };
        let coding_start = start.min(end);
        let coding_end = start.max(end);
        let exon_ranges = transcript
            .exons
            .iter()
            .filter_map(|exon| {
                let start = exon.start_1based.max(coding_start);
                let end = exon.end_1based.min(coding_end);
                (end >= start).then_some((start, end))
            })
            .filter_map(|(start, end)| Self::ensembl_gene_local_range_0based(entry, start, end))
            .collect::<Vec<_>>();
        exon_ranges
    }

    fn ensembl_versioned_id(id: &str, version: Option<usize>) -> String {
        match version {
            Some(version) if !id.ends_with(&format!(".{version}")) => {
                format!("{id}.{version}")
            }
            _ => id.to_string(),
        }
    }

    fn ensembl_gene_translation_genomic_ranges(
        transcript: &EnsemblGeneTranscriptSummary,
    ) -> Vec<IsoformPanelAnnotationRange> {
        let Some(translation) = transcript.translation.as_ref() else {
            return vec![];
        };
        let (Some(start), Some(end)) = (
            translation.genomic_start_1based,
            translation.genomic_end_1based,
        ) else {
            return vec![];
        };
        let coding_start = start.min(end);
        let coding_end = start.max(end);
        let mut ranges = transcript
            .exons
            .iter()
            .filter_map(|exon| {
                let start = exon.start_1based.max(coding_start);
                let end = exon.end_1based.min(coding_end);
                (end >= start).then_some(IsoformPanelAnnotationRange {
                    start_1based: start,
                    end_1based: end,
                    exon_id: Some(exon.exon_id.clone()),
                    exon_version: exon.exon_version,
                })
            })
            .collect::<Vec<_>>();
        ranges.sort_by(|left, right| {
            left.start_1based
                .cmp(&right.start_1based)
                .then(left.end_1based.cmp(&right.end_1based))
        });
        ranges
    }

    pub(super) fn derive_ensembl_isoform_panel_resource(
        entry: &EnsemblGeneEntry,
    ) -> IsoformPanelResource {
        let gene_token = if entry.gene_id.trim().is_empty() {
            normalize_ensembl_gene_entry_id(&entry.entry_id)
        } else {
            entry.gene_id.to_ascii_lowercase()
        };
        let panel_id = match entry.gene_version {
            Some(version) => format!("ensembl_{gene_token}_v{version}"),
            None => format!("ensembl_{gene_token}"),
        };
        let mut evidence = Vec::with_capacity(entry.transcripts.len());
        let mut isoforms = Vec::with_capacity(entry.transcripts.len());
        for transcript in &entry.transcripts {
            let versioned_transcript_id = Self::ensembl_versioned_id(
                &transcript.transcript_id,
                transcript.transcript_version,
            );
            let translation_id = transcript.translation.as_ref().map(|translation| {
                Self::ensembl_versioned_id(
                    &translation.translation_id,
                    translation.translation_version,
                )
            });
            let exon_ranges = transcript
                .exons
                .iter()
                .map(|exon| IsoformPanelAnnotationRange {
                    start_1based: exon.start_1based,
                    end_1based: exon.end_1based,
                    exon_id: Some(exon.exon_id.clone()),
                    exon_version: exon.exon_version,
                })
                .collect::<Vec<_>>();
            let cds_ranges = Self::ensembl_gene_translation_genomic_ranges(transcript);
            let coding_start_status = match transcript.translation.as_ref() {
                Some(translation)
                    if translation.genomic_start_1based.is_some()
                        && translation.genomic_end_1based.is_some()
                        && !cds_ranges.is_empty() =>
                {
                    "annotation_translation_boundary".to_string()
                }
                Some(translation)
                    if translation.genomic_start_1based.is_some()
                        && translation.genomic_end_1based.is_some() =>
                {
                    "not_assessable_translation_does_not_overlap_annotated_exons".to_string()
                }
                Some(_) => "not_assessable_missing_translation_geometry".to_string(),
                None => "not_assessable_no_annotated_translation".to_string(),
            };
            let coding_completeness_status = if transcript.translation.is_some() {
                "not_reported_by_ensembl_lookup".to_string()
            } else {
                "not_applicable_or_not_annotated".to_string()
            };
            let spliced_length = exon_ranges
                .iter()
                .map(|range| {
                    range
                        .end_1based
                        .saturating_sub(range.start_1based)
                        .saturating_add(1)
                })
                .sum::<usize>();
            let cds_bounds = cds_ranges
                .first()
                .zip(cds_ranges.last())
                .map(|(first, last)| (first.start_1based, last.end_1based));
            evidence.push(IsoformPanelEvidenceRecord {
                evidence_id: format!("ensembl_transcript:{versioned_transcript_id}"),
                source_type: "ensembl_transcript_annotation".to_string(),
                accession: transcript.transcript_id.clone(),
                version: transcript.transcript_version.map(|value| value.to_string()),
                label: transcript.display_name.clone(),
                description: transcript.biotype.clone(),
                url: Some(entry.lookup_source_url.clone()),
                sequence_path: None,
                sequence_length_bp: (spliced_length > 0).then_some(spliced_length),
                sequence_sha256: None,
                cds_start_1based: cds_bounds.map(|value| value.0),
                cds_end_1based: cds_bounds.map(|value| value.1),
                retrieved_on: None,
            });
            isoforms.push(IsoformPanelIsoformSpec {
                isoform_id: versioned_transcript_id.clone(),
                label: transcript
                    .display_name
                    .clone()
                    .or_else(|| Some(versioned_transcript_id.clone())),
                transcript_ids: vec![versioned_transcript_id.clone()],
                transactivation_class: None,
                expected_length_aa: transcript
                    .translation
                    .as_ref()
                    .and_then(|translation| translation.length_aa),
                reference_start_aa: None,
                reference_end_aa: None,
                curation: Some(IsoformPanelCurationInfo {
                    source_kind: Some("public_database".to_string()),
                    source_label: Some("Ensembl REST expanded gene annotation".to_string()),
                    evidence: vec![format!(
                        "ensembl_transcript:{versioned_transcript_id}"
                    )],
                    validation_tags: vec!["annotation_derived".to_string()],
                    public_database_status: Some("annotation record".to_string()),
                    notes: vec![
                        "Transcript class and coding geometry are annotation-derived; no class was inferred from experimental signal."
                            .to_string(),
                    ],
                }),
                domains: vec![],
                annotation_transcript_id: Some(versioned_transcript_id),
                transcript_strand: transcript.strand.map(|strand| {
                    if strand < 0 { "-" } else { "+" }.to_string()
                }),
                transcript_biotype: transcript.biotype.clone(),
                annotation_is_canonical: transcript.is_canonical,
                annotation_gencode_primary: transcript.gencode_primary,
                exon_ranges_genomic_1based: exon_ranges,
                cds_ranges_genomic_1based: cds_ranges,
                annotation_translation_id: translation_id,
                coding_start_status: Some(coding_start_status),
                coding_completeness_status: Some(coding_completeness_status),
                annotation_provenance: Some(format!(
                    "Ensembl entry {}; lookup={}",
                    entry.entry_id, entry.lookup_source_url
                )),
            });
        }
        IsoformPanelResource {
            schema: ISOFORM_PANEL_RESOURCE_SCHEMA.to_string(),
            panel_id,
            gene_symbol: entry
                .gene_symbol
                .clone()
                .unwrap_or_else(|| entry.gene_id.clone()),
            transcript_geometry_mode: IsoformTranscriptGeometryMode::Exon,
            assembly: entry.assembly_name.clone(),
            source: Some(format!("Ensembl REST entry {}", entry.entry_id)),
            notes: Some(
                "Automatically derived from imported Ensembl transcript, exon, and translation annotation; coding completeness remains unknown when the lookup payload does not state it."
                    .to_string(),
            ),
            curation: Some(IsoformPanelCurationInfo {
                source_kind: Some("public_database".to_string()),
                source_label: Some("Ensembl REST".to_string()),
                evidence: vec![entry.entry_id.clone()],
                validation_tags: vec!["annotation_derived".to_string()],
                public_database_status: Some("imported annotation snapshot".to_string()),
                notes: vec![],
            }),
            evidence,
            evaluations: vec![],
            isoforms,
        }
    }

    fn push_ensembl_gene_transcript_features(dna: &mut DNAsequence, entry: &EnsemblGeneEntry) {
        for transcript in &entry.transcripts {
            let transcript_ranges = Self::ensembl_gene_transcript_exon_ranges(entry, transcript);
            let Some(transcript_location) = Self::ensembl_gene_feature_location(
                &transcript_ranges,
                Self::ensembl_gene_relative_strand(entry, transcript.strand),
            ) else {
                continue;
            };
            let transcript_label = transcript
                .display_name
                .clone()
                .unwrap_or_else(|| transcript.transcript_id.clone());
            let mut qualifiers = vec![
                (
                    "transcript_id".into(),
                    Some(transcript.transcript_id.clone()),
                ),
                ("label".into(), Some(transcript_label.clone())),
                (
                    "product".into(),
                    Some(format!(
                        "{} transcript {}",
                        entry
                            .gene_symbol
                            .as_deref()
                            .unwrap_or(entry.gene_id.as_str()),
                        transcript_label
                    )),
                ),
                (
                    "synthetic_origin".into(),
                    Some("ensembl_gene_import_transcript".to_string()),
                ),
            ];
            if let Some(version) = transcript.transcript_version {
                qualifiers.push(("transcript_version".into(), Some(version.to_string())));
                qualifiers.push((
                    "transcript_versioned_id".into(),
                    Some(Self::ensembl_versioned_id(
                        &transcript.transcript_id,
                        Some(version),
                    )),
                ));
            }
            if let Some(symbol) = entry.gene_symbol.as_ref() {
                qualifiers.push(("gene".into(), Some(symbol.clone())));
            }
            qualifiers.push(("gene_id".into(), Some(entry.gene_id.clone())));
            if let Some(biotype) = transcript.biotype.as_ref() {
                qualifiers.push(("biotype".into(), Some(biotype.clone())));
            }
            if let Some(is_canonical) = transcript.is_canonical {
                qualifiers.push(("is_canonical".into(), Some(is_canonical.to_string())));
            }
            if let Some(gencode_primary) = transcript.gencode_primary {
                qualifiers.push(("gencode_primary".into(), Some(gencode_primary.to_string())));
            }
            dna.features_mut().push(gb_io::seq::Feature {
                kind: "mRNA".into(),
                location: transcript_location,
                qualifiers,
            });

            for (exon_index, exon) in transcript.exons.iter().enumerate() {
                let Some((start, end)) = Self::ensembl_gene_local_range_0based(
                    entry,
                    exon.start_1based,
                    exon.end_1based,
                ) else {
                    continue;
                };
                let Some(exon_location) = Self::ensembl_gene_feature_location(
                    &[(start, end)],
                    Self::ensembl_gene_relative_strand(entry, exon.strand.or(transcript.strand)),
                ) else {
                    continue;
                };
                let mut qualifiers = vec![
                    ("exon_id".into(), Some(exon.exon_id.clone())),
                    ("exon_number".into(), Some((exon_index + 1).to_string())),
                    (
                        "transcript_id".into(),
                        Some(transcript.transcript_id.clone()),
                    ),
                    ("gene_id".into(), Some(entry.gene_id.clone())),
                    (
                        "synthetic_origin".into(),
                        Some("ensembl_gene_import_exon".to_string()),
                    ),
                ];
                if let Some(symbol) = entry.gene_symbol.as_ref() {
                    qualifiers.push(("gene".into(), Some(symbol.clone())));
                }
                if let Some(version) = exon.exon_version {
                    qualifiers.push(("exon_version".into(), Some(version.to_string())));
                }
                dna.features_mut().push(gb_io::seq::Feature {
                    kind: "exon".into(),
                    location: exon_location,
                    qualifiers,
                });
            }

            let coding_ranges = Self::ensembl_gene_translation_ranges(entry, transcript);
            let Some(cds_location) = Self::ensembl_gene_feature_location(
                &coding_ranges,
                Self::ensembl_gene_relative_strand(entry, transcript.strand),
            ) else {
                continue;
            };
            let Some(translation) = transcript.translation.as_ref() else {
                continue;
            };
            let mut qualifiers = vec![
                (
                    "transcript_id".into(),
                    Some(transcript.transcript_id.clone()),
                ),
                (
                    "protein_id".into(),
                    Some(translation.translation_id.clone()),
                ),
                (
                    "product".into(),
                    Some(format!(
                        "{} {} protein",
                        entry
                            .gene_symbol
                            .as_deref()
                            .unwrap_or(entry.gene_id.as_str()),
                        transcript_label
                    )),
                ),
                ("gene_id".into(), Some(entry.gene_id.clone())),
                ("codon_start".into(), Some("1".to_string())),
                (
                    "synthetic_origin".into(),
                    Some("ensembl_gene_import_cds".to_string()),
                ),
            ];
            if let Some(symbol) = entry.gene_symbol.as_ref() {
                qualifiers.push(("gene".into(), Some(symbol.clone())));
            }
            if let Some(version) = translation.translation_version {
                qualifiers.push(("protein_version".into(), Some(version.to_string())));
                qualifiers.push((
                    "protein_versioned_id".into(),
                    Some(Self::ensembl_versioned_id(
                        &translation.translation_id,
                        Some(version),
                    )),
                ));
            }
            if let Some(length) = translation.length_aa {
                qualifiers.push(("translation_length_aa".into(), Some(length.to_string())));
            }
            dna.features_mut().push(gb_io::seq::Feature {
                kind: "CDS".into(),
                location: cds_location,
                qualifiers,
            });
        }
    }

    pub(super) fn import_ensembl_gene_entry_sequence(
        &mut self,
        result: &mut OpResult,
        entry_id: &str,
        output_id: Option<&str>,
    ) -> Result<SeqId, EngineError> {
        let entry = self.get_ensembl_gene_entry(entry_id)?;
        let base_seq_id = output_id
            .map(str::trim)
            .filter(|value| !value.is_empty())
            .map(|value| value.to_string())
            .unwrap_or_else(|| {
                let normalized = normalize_ensembl_gene_entry_id(&entry.entry_id);
                if normalized.is_empty() {
                    format!(
                        "ensembl_{}",
                        normalize_ensembl_gene_entry_id(&entry.gene_id)
                    )
                } else {
                    normalized
                }
            });
        let seq_id = self.unique_seq_id(&base_seq_id);
        let mut dna = DNAsequence::from_sequence(&entry.sequence).map_err(|e| EngineError {
            code: ErrorCode::Internal,
            message: format!(
                "Could not construct DNA sequence for Ensembl gene entry '{}': {e}",
                entry.entry_id
            ),

            cause_chain: vec![],
        })?;
        dna.set_name(
            entry
                .gene_symbol
                .clone()
                .or_else(|| entry.gene_display_name.clone())
                .unwrap_or_else(|| entry.entry_id.clone()),
        );
        dna.set_molecule_type("dsDNA");
        if !dna.is_empty() {
            let mut qualifiers = vec![
                ("entry_id".into(), Some(entry.entry_id.clone())),
                ("gene_id".into(), Some(entry.gene_id.clone())),
                (
                    "sequence_length_bp".into(),
                    Some(entry.sequence_length.to_string()),
                ),
                (
                    "synthetic_origin".into(),
                    Some("ensembl_gene_import".to_string()),
                ),
            ];
            if let Some(symbol) = entry.gene_symbol.as_ref() {
                qualifiers.push(("gene".into(), Some(symbol.clone())));
                qualifiers.push(("label".into(), Some(symbol.clone())));
            } else {
                qualifiers.push(("label".into(), Some(entry.entry_id.clone())));
            }
            if let Some(display_name) = entry.gene_display_name.as_ref() {
                qualifiers.push(("note".into(), Some(display_name.clone())));
            }
            if let Some(species) = entry.species.as_ref() {
                qualifiers.push(("organism".into(), Some(species.clone())));
            }
            if let Some(seq_region_name) = entry.seq_region_name.as_ref() {
                qualifiers.push(("chromosome".into(), Some(seq_region_name.clone())));
                qualifiers.push(("seq_region_name".into(), Some(seq_region_name.clone())));
            }
            if let Some(start) = entry.genomic_start_1based {
                qualifiers.push(("genomic_start_1based".into(), Some(start.to_string())));
            }
            if let Some(end) = entry.genomic_end_1based {
                qualifiers.push(("genomic_end_1based".into(), Some(end.to_string())));
            }
            if let Some(start) = entry.sequence_genomic_start_1based {
                qualifiers.push((
                    "sequence_genomic_start_1based".into(),
                    Some(start.to_string()),
                ));
            }
            if let Some(end) = entry.sequence_genomic_end_1based {
                qualifiers.push(("sequence_genomic_end_1based".into(), Some(end.to_string())));
            }
            qualifiers.push((
                "flank_5prime_bp".into(),
                Some(entry.flank_5prime_bp.to_string()),
            ));
            qualifiers.push((
                "flank_3prime_bp".into(),
                Some(entry.flank_3prime_bp.to_string()),
            ));
            if let Some(strand) = entry.strand {
                qualifiers.push(("strand".into(), Some(strand.to_string())));
            }
            if let Some(biotype) = entry.biotype.as_ref() {
                qualifiers.push(("biotype".into(), Some(biotype.clone())));
            }
            if let Some(assembly_name) = entry.assembly_name.as_ref() {
                qualifiers.push(("assembly_name".into(), Some(assembly_name.clone())));
            }
            qualifiers.push((
                "transcript_count".into(),
                Some(entry.transcripts.len().to_string()),
            ));
            let dna_len = dna.len() as i64;
            let gene_location = entry
                .genomic_start_1based
                .zip(entry.genomic_end_1based)
                .and_then(|(start, end)| Self::ensembl_gene_local_range_0based(&entry, start, end))
                .and_then(|range| {
                    Self::ensembl_gene_feature_location(
                        &[range],
                        Self::ensembl_gene_relative_strand(&entry, entry.strand),
                    )
                })
                .unwrap_or_else(|| gb_io::seq::Location::simple_range(0, dna_len));
            dna.features_mut().push(gb_io::seq::Feature {
                kind: "gene".into(),
                location: gene_location,
                qualifiers,
            });
            Self::push_ensembl_gene_transcript_features(&mut dna, &entry);
        }
        self.state.sequences.insert(seq_id.clone(), dna);
        self.add_lineage_node(
            &seq_id,
            SequenceOrigin::ImportedGenomic,
            Some(&result.op_id),
        );
        let sequence_start = entry.sequence_genomic_start_1based;
        let sequence_end = entry.sequence_genomic_end_1based;
        let span_length = sequence_start
            .zip(sequence_end)
            .filter(|(start, end)| *start > 0 && end >= start)
            .map(|(start, end)| end - start + 1);
        let gene_bounds_consistent = entry
            .genomic_start_1based
            .zip(entry.genomic_end_1based)
            .zip(sequence_start.zip(sequence_end))
            .is_some_and(|((gene_start, gene_end), (start, end))| {
                gene_start > 0 && gene_end >= gene_start && gene_start >= start && gene_end <= end
            });
        let anchor_verified = entry
            .assembly_name
            .as_deref()
            .is_some_and(|value| !value.trim().is_empty())
            && entry
                .seq_region_name
                .as_deref()
                .is_some_and(|value| !value.trim().is_empty())
            && matches!(entry.strand, Some(-1 | 1))
            && span_length == Some(entry.sequence_length)
            && entry.sequence_length == entry.sequence.len()
            && gene_bounds_consistent;
        let anchor_strand = entry
            .strand
            .map(|strand| if strand < 0 { '-' } else { '+' });
        self.append_genome_extraction_provenance(GenomeExtractionProvenance {
            seq_id: seq_id.clone(),
            recorded_at_unix_ms: Self::now_unix_ms(),
            operation: "ImportEnsemblGeneSequence".to_string(),
            genome_id: entry
                .assembly_name
                .clone()
                .unwrap_or_else(|| "ensembl_unresolved_assembly".to_string()),
            catalog_path: "ensembl_rest".to_string(),
            cache_dir: None,
            chromosome: entry.seq_region_name.clone(),
            start_1based: sequence_start,
            end_1based: sequence_end,
            gene_query: entry.source_query.clone(),
            occurrence: None,
            gene_extract_mode: Some("ensembl_gene_with_flanks".to_string()),
            transcript_id: None,
            tss_1based: None,
            promoter_upstream_bp: None,
            promoter_downstream_bp: None,
            gene_id: Some(Self::ensembl_versioned_id(
                &entry.gene_id,
                entry.gene_version,
            )),
            gene_name: entry.gene_symbol.clone(),
            strand: anchor_strand,
            anchor_strand,
            anchor_verified: Some(anchor_verified),
            sequence_source_type: Some("ensembl_rest_gene_sequence".to_string()),
            annotation_source_type: Some("ensembl_rest_expanded_gene_lookup".to_string()),
            sequence_source: Some(entry.sequence_source_url.clone()),
            annotation_source: Some(entry.lookup_source_url.clone()),
            sequence_sha1: Some(crate::digest_utils::sha256_prefixed_str(&entry.sequence)),
            annotation_sha1: Some(crate::digest_utils::sha256_prefixed_str(
                &entry.raw_lookup_json,
            )),
        });
        if !anchor_verified {
            result.warnings.push(format!(
                "Ensembl gene '{}' was imported with an unverified genome anchor because assembly, chromosome, strand, bounds, sequence length, or gene containment evidence was incomplete or inconsistent.",
                entry.entry_id
            ));
        }
        let panel = Self::derive_ensembl_isoform_panel_resource(&entry);
        let panel_id = panel.panel_id.clone();
        self.upsert_isoform_panel_record(IsoformPanelRecord {
            seq_id: seq_id.clone(),
            panel_id: panel_id.clone(),
            imported_at_unix_ms: Self::now_unix_ms(),
            source_path: format!("ensembl:{}", entry.entry_id),
            strict: false,
            resource: panel,
        })?;
        result.changed_seq_ids.push(seq_id.clone());
        result.messages.push(format!(
            "Imported Ensembl gene '{}' into sequence '{}' with annotation-derived isoform panel '{}' and {} genome anchor",
            entry.entry_id,
            seq_id,
            panel_id,
            if anchor_verified { "verified" } else { "unverified" }
        ));
        Ok(seq_id)
    }

    pub(super) fn import_ensembl_protein_entry_sequence(
        &mut self,
        result: &mut OpResult,
        entry_id: &str,
        output_id: Option<&str>,
    ) -> Result<SeqId, EngineError> {
        let entry = self.get_ensembl_protein_entry(entry_id)?;
        let base_seq_id = output_id
            .map(str::trim)
            .filter(|value| !value.is_empty())
            .map(|value| value.to_string())
            .unwrap_or_else(|| {
                let normalized = normalize_ensembl_protein_entry_id(&entry.entry_id);
                if normalized.is_empty() {
                    format!("ensembl_{}", entry.protein_id)
                } else {
                    normalized
                }
            });
        let seq_id = self.unique_seq_id(&base_seq_id);
        let mut protein = DNAsequence::from_sequence(&entry.sequence).map_err(|e| EngineError {
            code: ErrorCode::Internal,
            message: format!(
                "Could not construct protein sequence for Ensembl protein entry '{}': {e}",
                entry.entry_id
            ),

            cause_chain: vec![],
        })?;
        protein.set_name(
            entry
                .transcript_display_name
                .clone()
                .or_else(|| entry.gene_symbol.clone())
                .unwrap_or_else(|| entry.entry_id.clone()),
        );
        protein.set_molecule_type("protein");
        if !protein.is_empty() {
            let mut protein_qualifiers = vec![
                ("entry_id".into(), Some(entry.entry_id.clone())),
                ("protein_id".into(), Some(entry.protein_id.clone())),
                ("transcript_id".into(), Some(entry.transcript_id.clone())),
                (
                    "sequence_length_aa".into(),
                    Some(entry.sequence_length.to_string()),
                ),
                (
                    "synthetic_origin".into(),
                    Some("ensembl_protein_import".to_string()),
                ),
            ];
            if let Some(gene_id) = entry.gene_id.as_ref() {
                protein_qualifiers.push(("gene_id".into(), Some(gene_id.clone())));
            }
            if let Some(gene_symbol) = entry.gene_symbol.as_ref() {
                protein_qualifiers.push(("gene".into(), Some(gene_symbol.clone())));
                protein_qualifiers.push(("label".into(), Some(gene_symbol.clone())));
            }
            if let Some(display_name) = entry.transcript_display_name.as_ref() {
                protein_qualifiers.push(("product".into(), Some(display_name.clone())));
            }
            if let Some(species) = entry.species.as_ref() {
                protein_qualifiers.push(("organism".into(), Some(species.clone())));
            }
            let protein_len = protein.len();
            protein.features_mut().push(gb_io::seq::Feature {
                kind: "Protein".into(),
                location: gb_io::seq::Location::simple_range(0, protein_len as i64),
                qualifiers: protein_qualifiers,
            });
        }
        for feature in &entry.features {
            let (Some(start_aa), Some(end_aa)) = (feature.start_aa, feature.end_aa) else {
                continue;
            };
            if start_aa == 0 || end_aa < start_aa || end_aa > protein.len() {
                continue;
            }
            let mut qualifiers = vec![
                ("label".into(), Some(feature.feature_key.clone())),
                ("feature_type".into(), Some(feature.feature_type.clone())),
                ("entry_id".into(), Some(entry.entry_id.clone())),
                ("protein_id".into(), Some(entry.protein_id.clone())),
                ("transcript_id".into(), Some(entry.transcript_id.clone())),
            ];
            if let Some(description) = feature.description.as_ref() {
                qualifiers.push(("note".into(), Some(description.clone())));
            }
            if let Some(interpro_id) = feature.interpro_id.as_ref() {
                qualifiers.push(("interpro".into(), Some(interpro_id.clone())));
            }
            for (key, value) in &feature.qualifiers {
                qualifiers.push((key.clone().into(), Some(value.clone())));
            }
            protein.features_mut().push(gb_io::seq::Feature {
                kind: feature.feature_type.clone().into(),
                location: gb_io::seq::Location::simple_range(
                    start_aa.saturating_sub(1) as i64,
                    end_aa as i64,
                ),
                qualifiers,
            });
        }
        Self::prepare_sequence(&mut protein);
        self.state.sequences.insert(seq_id.clone(), protein);
        self.add_lineage_node(&seq_id, SequenceOrigin::Derived, Some(&result.op_id));
        result.created_seq_ids.push(seq_id.clone());
        result.messages.push(format!(
            "Imported Ensembl protein '{}' (transcript '{}') as '{}' ({} aa, features={}).",
            entry.protein_id,
            entry.transcript_id,
            seq_id,
            entry.sequence_length,
            entry.features.len()
        ));
        Ok(seq_id)
    }

    pub(super) fn fetch_uniprot_swiss_prot_text(
        query: &str,
    ) -> Result<(String, String), EngineError> {
        let query = query.trim();
        if query.is_empty() {
            return Err(EngineError {
                code: ErrorCode::InvalidInput,
                message: "UniProt query cannot be empty".to_string(),

                cause_chain: vec![],
            });
        }
        let query_url = query.replace(' ', "%20");
        let url = format!("https://rest.uniprot.org/uniprotkb/{query_url}.txt");
        let client = reqwest::blocking::Client::builder()
            .timeout(Duration::from_secs(45))
            .build()
            .map_err(|e| EngineError {
                code: ErrorCode::Io,
                message: format!("Could not create UniProt HTTP client: {e}"),

                cause_chain: vec![],
            })?;
        let response = client.get(&url).send().map_err(|e| EngineError {
            code: ErrorCode::Io,
            message: format!("Could not fetch UniProt entry '{query}': {e}"),

            cause_chain: vec![],
        })?;
        if !response.status().is_success() {
            let status = response.status();
            let detail = if status == reqwest::StatusCode::NOT_FOUND {
                format!(
                    "UniProt query '{}' was not found (HTTP {}) at '{}'; verify accession/entry ID",
                    query, status, url
                )
            } else {
                format!(
                    "UniProt query '{}' returned HTTP status {} at '{}'",
                    query, status, url
                )
            };
            return Err(EngineError {
                code: ErrorCode::NotFound,
                message: detail,

                cause_chain: vec![],
            });
        }
        let text = response.text().map_err(|e| EngineError {
            code: ErrorCode::Io,
            message: format!("Could not read UniProt response body for '{query}': {e}"),

            cause_chain: vec![],
        })?;
        Ok((url, text))
    }

    pub(super) fn fetch_genbank_accession_text(
        accession: &str,
    ) -> Result<(String, String), EngineError> {
        let accession = validate_genbank_accession(accession).map_err(|e| EngineError {
            code: ErrorCode::InvalidInput,
            message: e,

            cause_chain: vec![],
        })?;
        let source_url = build_genbank_efetch_url(&accession, "gbwithparts");
        if let Some(path) = source_url.strip_prefix("file://") {
            let text = std::fs::read_to_string(path).map_err(|e| EngineError {
                code: ErrorCode::Io,
                message: format!(
                    "Could not read GenBank source file '{}' for accession '{}': {e}",
                    path, accession
                ),

                cause_chain: vec![],
            })?;
            return Ok((source_url, text));
        }
        let client = reqwest::blocking::Client::builder()
            .timeout(Duration::from_secs(45))
            .build()
            .map_err(|e| EngineError {
                code: ErrorCode::Io,
                message: format!("Could not create GenBank HTTP client: {e}"),

                cause_chain: vec![],
            })?;
        let response = client.get(&source_url).send().map_err(|e| EngineError {
            code: ErrorCode::Io,
            message: format!(
                "Could not fetch GenBank accession '{}' from '{}': {e}",
                accession, source_url
            ),

            cause_chain: vec![],
        })?;
        if !response.status().is_success() {
            let status = response.status();
            let detail = if status == reqwest::StatusCode::NOT_FOUND {
                format!(
                    "GenBank accession '{}' was not found (HTTP {}) at '{}'",
                    accession, status, source_url
                )
            } else {
                format!(
                    "GenBank accession '{}' returned HTTP status {} at '{}'",
                    accession, status, source_url
                )
            };
            return Err(EngineError {
                code: ErrorCode::NotFound,
                message: detail,

                cause_chain: vec![],
            });
        }
        let text = response.text().map_err(|e| EngineError {
            code: ErrorCode::Io,
            message: format!(
                "Could not read GenBank response body for accession '{}': {e}",
                accession
            ),

            cause_chain: vec![],
        })?;
        Ok((source_url, text))
    }

    pub(super) fn parse_uniprot_entry_text(
        text: &str,
        source: &str,
        source_query: Option<&str>,
        entry_id_override: Option<&str>,
    ) -> Result<UniprotEntry, EngineError> {
        parse_swiss_prot_text(text, source, source_query, entry_id_override).map_err(|e| {
            EngineError {
                code: ErrorCode::InvalidInput,
                message: format!("Could not parse SWISS-PROT text: {e}"),

                cause_chain: vec![],
            }
        })
    }

    pub(super) fn import_uniprot_entry_sequence(
        &mut self,
        result: &mut OpResult,
        entry_id: &str,
        output_id: Option<&str>,
    ) -> Result<SeqId, EngineError> {
        let entry = self.get_uniprot_entry(entry_id)?;
        let base_seq_id = output_id
            .map(str::trim)
            .filter(|value| !value.is_empty())
            .map(|value| value.to_string())
            .unwrap_or_else(|| {
                let normalized = crate::uniprot::normalize_entry_id(&entry.entry_id);
                if normalized.is_empty() {
                    format!("uniprot_{}", entry.primary_id)
                } else {
                    normalized
                }
            });
        let seq_id = self.unique_seq_id(&base_seq_id);
        let mut protein = DNAsequence::from_sequence(&entry.sequence).map_err(|e| EngineError {
            code: ErrorCode::Internal,
            message: format!(
                "Could not construct protein sequence for UniProt entry '{}': {e}",
                entry.entry_id
            ),

            cause_chain: vec![],
        })?;
        protein.set_name(
            entry
                .protein_name
                .clone()
                .unwrap_or_else(|| entry.entry_id.clone()),
        );
        protein.set_molecule_type("protein");
        if !protein.is_empty() {
            let mut protein_qualifiers = vec![
                ("entry_id".into(), Some(entry.entry_id.clone())),
                ("accession".into(), Some(entry.accession.clone())),
                ("primary_id".into(), Some(entry.primary_id.clone())),
                (
                    "sequence_length_aa".into(),
                    Some(entry.sequence_length.to_string()),
                ),
                (
                    "synthetic_origin".into(),
                    Some("uniprot_entry_import".to_string()),
                ),
            ];
            if let Some(reviewed) = entry.reviewed {
                protein_qualifiers.push(("reviewed".into(), Some(reviewed.to_string())));
            }
            if let Some(name) = entry.protein_name.as_ref() {
                protein_qualifiers.push(("product".into(), Some(name.clone())));
                protein_qualifiers.push(("label".into(), Some(name.clone())));
            }
            if let Some(organism) = entry.organism.as_ref() {
                protein_qualifiers.push(("organism".into(), Some(organism.clone())));
            }
            for gene_name in &entry.gene_names {
                if !gene_name.trim().is_empty() {
                    protein_qualifiers.push(("gene".into(), Some(gene_name.clone())));
                }
            }
            let protein_len = protein.len();
            protein.features_mut().push(gb_io::seq::Feature {
                kind: "Protein".into(),
                location: gb_io::seq::Location::simple_range(0, protein_len as i64),
                qualifiers: protein_qualifiers,
            });
        }
        for feature in &entry.features {
            let (Some(start_aa), Some(end_aa)) =
                (feature.interval.start_aa, feature.interval.end_aa)
            else {
                continue;
            };
            if start_aa == 0 || end_aa < start_aa || end_aa > protein.len() {
                continue;
            }
            let mut qualifiers = vec![
                ("label".into(), Some(feature.key.clone())),
                (
                    "raw_location".into(),
                    Some(feature.interval.raw_location.clone()),
                ),
                ("entry_id".into(), Some(entry.entry_id.clone())),
            ];
            if let Some(note) = feature.note.as_ref() {
                qualifiers.push(("note".into(), Some(note.clone())));
            }
            for (key, value) in &feature.qualifiers {
                qualifiers.push((key.clone().into(), Some(value.clone())));
            }
            protein.features_mut().push(gb_io::seq::Feature {
                kind: feature.key.clone().into(),
                location: gb_io::seq::Location::simple_range(
                    start_aa.saturating_sub(1) as i64,
                    end_aa as i64,
                ),
                qualifiers,
            });
        }
        Self::prepare_sequence(&mut protein);
        self.state.sequences.insert(seq_id.clone(), protein);
        self.add_lineage_node(&seq_id, SequenceOrigin::Derived, Some(&result.op_id));
        result.created_seq_ids.push(seq_id.clone());
        result.messages.push(format!(
            "Imported UniProt protein sequence '{}' as '{}' ({} aa, features={}).",
            entry.entry_id,
            seq_id,
            entry.sequence_length,
            entry.features.len()
        ));
        Ok(seq_id)
    }

    pub(super) fn aa_interval_to_genomic_segments(
        aa_start: usize,
        aa_end: usize,
        aa_segments: &[UniprotAaGenomicSegment],
        is_reverse: bool,
    ) -> Vec<UniprotAaGenomicSegment> {
        let mut out = vec![];
        for segment in aa_segments {
            if segment.aa_end < aa_start || segment.aa_start > aa_end {
                continue;
            }
            let overlap_start = aa_start.max(segment.aa_start);
            let overlap_end = aa_end.min(segment.aa_end);
            if overlap_end < overlap_start {
                continue;
            }
            let seg_nt_start = segment.genomic_start_1based.min(segment.genomic_end_1based);
            let seg_nt_end = segment.genomic_start_1based.max(segment.genomic_end_1based);
            let seg_nt_len = seg_nt_end.saturating_sub(seg_nt_start).saturating_add(1);
            let seg_aa_len = segment
                .aa_end
                .saturating_sub(segment.aa_start)
                .saturating_add(1);
            if seg_nt_len == 0 || seg_aa_len == 0 {
                continue;
            }
            let nt_start_offset = overlap_start
                .saturating_sub(segment.aa_start)
                .saturating_mul(3);
            let nt_end_offset_exclusive = overlap_end
                .saturating_sub(segment.aa_start)
                .saturating_add(1)
                .saturating_mul(3);
            let nt_start_offset = nt_start_offset.min(seg_nt_len.saturating_sub(1));
            let nt_end_offset_exclusive = nt_end_offset_exclusive.min(seg_nt_len);
            if nt_end_offset_exclusive <= nt_start_offset {
                continue;
            }
            let (genomic_start_1based, genomic_end_1based) = if is_reverse {
                let end = seg_nt_end.saturating_sub(nt_start_offset);
                let start = seg_nt_end.saturating_sub(nt_end_offset_exclusive.saturating_sub(1));
                (start.min(end), start.max(end))
            } else {
                let start = seg_nt_start.saturating_add(nt_start_offset);
                let end = seg_nt_start.saturating_add(nt_end_offset_exclusive.saturating_sub(1));
                (start.min(end), start.max(end))
            };
            out.push(UniprotAaGenomicSegment {
                aa_start: overlap_start,
                aa_end: overlap_end,
                genomic_start_1based,
                genomic_end_1based,
                strand: segment.strand.clone(),
            });
        }
        out
    }

    /// Project a 1-based inclusive amino-acid interval directly onto the
    /// transcript-ordered CDS nucleotide stream.
    ///
    /// Unlike `aa_interval_to_genomic_segments`, this helper retains the
    /// nucleotide phase across exon boundaries. A codon split between two CDS
    /// ranges therefore yields two genomic segments whose concatenated coding
    /// strands still contain exactly three bases for that amino acid.
    pub(super) fn aa_interval_to_cds_genomic_segments(
        aa_start: usize,
        aa_end: usize,
        cds_ranges: &[(usize, usize)],
        is_reverse: bool,
    ) -> Vec<UniprotAaGenomicSegment> {
        if aa_start == 0 || aa_end < aa_start {
            return vec![];
        }
        let wanted_start_nt = aa_start.saturating_sub(1).saturating_mul(3);
        let wanted_end_nt_exclusive = aa_end.saturating_mul(3);
        let ordered = Self::order_ranges_for_transcript(cds_ranges.to_vec(), is_reverse);
        let mut cumulative_nt = 0usize;
        let mut out = vec![];

        for (start_0based, end_0based_exclusive) in ordered {
            if end_0based_exclusive <= start_0based {
                continue;
            }
            let segment_nt = end_0based_exclusive - start_0based;
            let segment_start_nt = cumulative_nt;
            let segment_end_nt_exclusive = cumulative_nt.saturating_add(segment_nt);
            cumulative_nt = segment_end_nt_exclusive;

            let overlap_start_nt = wanted_start_nt.max(segment_start_nt);
            let overlap_end_nt_exclusive = wanted_end_nt_exclusive.min(segment_end_nt_exclusive);
            if overlap_end_nt_exclusive <= overlap_start_nt {
                continue;
            }

            let local_start = overlap_start_nt - segment_start_nt;
            let local_end_exclusive = overlap_end_nt_exclusive - segment_start_nt;
            let (genomic_start_1based, genomic_end_1based) = if is_reverse {
                // Transcript offset zero is the highest genomic base on the
                // reverse strand. Return ascending 1-based coordinates while
                // the caller retains transcript order in the vector.
                let genomic_start_0based = end_0based_exclusive - local_end_exclusive;
                let genomic_end_0based_exclusive = end_0based_exclusive - local_start;
                (
                    genomic_start_0based.saturating_add(1),
                    genomic_end_0based_exclusive,
                )
            } else {
                (
                    start_0based.saturating_add(local_start).saturating_add(1),
                    start_0based.saturating_add(local_end_exclusive),
                )
            };
            let contributed_aa_start = overlap_start_nt / 3 + 1;
            let contributed_aa_end = overlap_end_nt_exclusive.saturating_add(2) / 3;
            out.push(UniprotAaGenomicSegment {
                aa_start: contributed_aa_start.max(aa_start),
                aa_end: contributed_aa_end.min(aa_end),
                genomic_start_1based,
                genomic_end_1based,
                strand: if is_reverse {
                    "-".to_string()
                } else {
                    "+".to_string()
                },
            });
        }
        out
    }

    pub fn project_uniprot_to_genome(
        &self,
        seq_id: &str,
        entry_id: &str,
        projection_id: Option<&str>,
        transcript_id_filter: Option<&str>,
    ) -> Result<UniprotGenomeProjection, EngineError> {
        let seq = self
            .state
            .sequences
            .get(seq_id)
            .ok_or_else(|| EngineError {
                code: ErrorCode::NotFound,
                message: format!("Sequence '{}' not found", seq_id),

                cause_chain: vec![],
            })?;
        let entry = self.get_uniprot_entry(entry_id)?;
        let source_sequence_upper = seq.get_forward_string().to_ascii_uppercase().into_bytes();
        let mut warnings: Vec<String> = vec![];
        let mut transcripts_requested: Vec<String> = vec![];
        if let Some(filter) = transcript_id_filter
            .map(str::trim)
            .filter(|value| !value.is_empty())
        {
            transcripts_requested.push(filter.to_string());
        } else {
            for xref in &entry.ensembl_xrefs {
                if let Some(transcript_id) = xref
                    .transcript_id
                    .as_deref()
                    .map(str::trim)
                    .filter(|value| !value.is_empty())
                {
                    transcripts_requested.push(transcript_id.to_string());
                }
            }
        }

        let mut transcript_feature_keys: HashMap<String, usize> = HashMap::new();
        let features = seq.features();
        for (idx, feature) in features.iter().enumerate() {
            if !Self::is_mrna_feature(feature) {
                continue;
            }
            for key in Self::feature_transcript_match_keys(feature, idx) {
                transcript_feature_keys.entry(key).or_insert(idx);
            }
        }

        if transcripts_requested.is_empty() {
            warnings.push(
                "UniProt entry has no transcript xref; falling back to all mRNA features in sequence"
                    .to_string(),
            );
            for (idx, feature) in features.iter().enumerate() {
                if !Self::is_mrna_feature(feature) {
                    continue;
                }
                transcripts_requested.push(Self::feature_transcript_id(feature, idx));
            }
        }

        let mut transcript_projections: Vec<UniprotTranscriptProjection> = vec![];
        let mut seen_transcripts = BTreeSet::new();
        for transcript_probe in transcripts_requested {
            let normalized_probe = Self::normalize_transcript_probe(&transcript_probe);
            if normalized_probe.is_empty() || !seen_transcripts.insert(normalized_probe.clone()) {
                continue;
            }
            let Some(feature_index) = transcript_feature_keys.get(&normalized_probe).copied()
            else {
                warnings.push(format!(
                    "Transcript '{}' from UniProt entry '{}' was not found in sequence '{}'",
                    transcript_probe, entry.entry_id, seq_id
                ));
                continue;
            };
            let feature = &features[feature_index];
            let transcript_id = Self::feature_transcript_id(feature, feature_index);
            let is_reverse = feature_is_reverse(feature);
            let mut transcript_warnings: Vec<String> = vec![];
            let mut cds_ranges =
                Self::feature_qualifier_ranges_0based(feature, "cds_ranges_1based");
            if cds_ranges.is_empty() {
                if let Some(inferred_cds_ranges) =
                    Self::infer_cds_ranges_from_compatible_cds_features(features, feature)
                {
                    cds_ranges = inferred_cds_ranges;
                } else {
                    let mut fallback = vec![];
                    collect_location_ranges_usize(&feature.location, &mut fallback);
                    fallback.sort_unstable_by(|a, b| a.0.cmp(&b.0).then(a.1.cmp(&b.1)));
                    fallback.retain(|(start, end)| end > start);
                    cds_ranges = fallback;
                    transcript_warnings.push(format!(
                        "Transcript '{}' has no cds_ranges_1based qualifier or compatible CDS feature; fell back to feature exon spans",
                        transcript_id
                    ));
                }
            }
            let derived_product_length_aa = Self::build_derived_protein_expert_transcript(
                &source_sequence_upper,
                feature,
                features,
                feature_index,
                seq_id,
            )
            .ok()
            .and_then(|derived| derived.derivation.map(|value| value.protein_length_aa))
            .filter(|length| *length > 0);
            let mut cds_aa_segments =
                Self::cds_ranges_to_reference_aa_segments(cds_ranges.clone(), is_reverse, Some(1));
            if let Some(protein_length_aa) = derived_product_length_aa {
                Self::clip_cds_aa_segments_to_product_length(
                    &mut cds_aa_segments,
                    protein_length_aa,
                );
            }
            let aa_reference_segments = cds_aa_segments
                .into_iter()
                .map(|segment| UniprotAaGenomicSegment {
                    aa_start: segment.aa_start,
                    aa_end: segment.aa_end,
                    genomic_start_1based: segment.genomic_start_1based,
                    genomic_end_1based: segment.genomic_end_1based,
                    strand: if is_reverse {
                        "-".to_string()
                    } else {
                        "+".to_string()
                    },
                })
                .collect::<Vec<_>>();
            if aa_reference_segments.is_empty() {
                transcript_warnings.push(format!(
                    "Transcript '{}' has no mappable CDS amino-acid segments",
                    transcript_id
                ));
            }

            let mut feature_projections: Vec<UniprotFeatureProjection> = vec![];
            for feature in &entry.features {
                let (Some(aa_start), Some(aa_end)) =
                    (feature.interval.start_aa, feature.interval.end_aa)
                else {
                    continue;
                };
                if aa_end < aa_start {
                    continue;
                }
                let genomic_segments = Self::aa_interval_to_cds_genomic_segments(
                    aa_start,
                    aa_end,
                    &cds_ranges,
                    is_reverse,
                );
                if genomic_segments.is_empty() {
                    continue;
                }
                feature_projections.push(UniprotFeatureProjection {
                    feature_key: feature.key.clone(),
                    feature_note: feature.note.clone(),
                    aa_start,
                    aa_end,
                    genomic_segments,
                });
            }
            transcript_projections.push(UniprotTranscriptProjection {
                transcript_id,
                transcript_feature_id: Some(feature_index),
                strand: if is_reverse {
                    "-".to_string()
                } else {
                    "+".to_string()
                },
                aa_segments: aa_reference_segments,
                feature_projections,
                warnings: transcript_warnings,
            });
        }

        let projection_id = projection_id
            .map(str::trim)
            .filter(|value| !value.is_empty())
            .map(|value| value.to_string())
            .unwrap_or_else(|| format!("{}@{}", entry.entry_id, seq_id));
        let projection_id = Self::normalize_uniprot_projection_id(&projection_id)?;
        let source_sequence_sha256 =
            self.state.sequences.get(seq_id).map(|sequence| {
                crate::digest_utils::sha256_prefixed_bytes(sequence.forward_bytes())
            });
        Ok(UniprotGenomeProjection {
            schema: UNIPROT_GENOME_PROJECTION_SCHEMA.to_string(),
            projection_id,
            entry_id: entry.entry_id.clone(),
            seq_id: seq_id.to_string(),
            source_sequence_sha256,
            created_at_unix_ms: Self::now_unix_ms(),
            op_id: None,
            run_id: None,
            transcript_id_filter: transcript_id_filter
                .map(str::trim)
                .filter(|value| !value.is_empty())
                .map(|value| value.to_string()),
            transcript_projections,
            warnings,
        })
    }

    fn uniprot_feature_domain_name_from_parts(
        feature_key: &str,
        feature_note: Option<&str>,
    ) -> String {
        let key = feature_key.trim();
        let note = feature_note
            .map(str::trim)
            .filter(|value| !value.is_empty());
        match note {
            Some(note) if !note.eq_ignore_ascii_case(key) => format!("{key}: {note}"),
            _ => key.to_string(),
        }
    }

    fn projected_external_protein_feature_domain(
        feature_projection: &ExternalProteinOpinionFeatureProjection,
    ) -> Option<IsoformArchitectureProteinDomain> {
        let projected_start = feature_projection
            .genomic_segments
            .iter()
            .filter_map(|segment| {
                if segment.aa_start == 0 || segment.aa_end < segment.aa_start {
                    return None;
                }
                Some(segment.aa_start)
            })
            .min()?;
        let projected_end = feature_projection
            .genomic_segments
            .iter()
            .filter_map(|segment| {
                if segment.aa_start == 0 || segment.aa_end < segment.aa_start {
                    return None;
                }
                Some(segment.aa_end.max(segment.aa_start))
            })
            .max()?;
        if projected_end < projected_start {
            return None;
        }
        Some(IsoformArchitectureProteinDomain {
            name: Self::uniprot_feature_domain_name_from_parts(
                &feature_projection.feature_key,
                feature_projection.feature_note.as_deref(),
            ),
            start_aa: projected_start,
            end_aa: projected_end,
            color_hex: Some(Self::uniprot_feature_color_hex(
                &feature_projection.feature_key,
            )),
        })
    }

    fn uniprot_feature_hidden_by_default(feature_key: &str) -> bool {
        matches!(feature_key.trim().to_ascii_uppercase().as_str(), "CONFLICT")
    }

    fn external_protein_feature_hidden_by_default(
        source: gentle_protocol::ProteinExternalOpinionSource,
        feature_key: &str,
    ) -> bool {
        match source {
            gentle_protocol::ProteinExternalOpinionSource::Uniprot => {
                Self::uniprot_feature_hidden_by_default(feature_key)
            }
            gentle_protocol::ProteinExternalOpinionSource::Ensembl
            | gentle_protocol::ProteinExternalOpinionSource::Other => false,
        }
    }

    fn normalized_protein_feature_key(feature_key: &str) -> String {
        feature_key.trim().to_ascii_uppercase()
    }

    fn uniprot_feature_color_hex(feature_key: &str) -> String {
        let palette = [
            "#2563eb", "#9333ea", "#0f766e", "#b45309", "#dc2626", "#0891b2", "#7c3aed", "#4f46e5",
            "#16a34a", "#be123c",
        ];
        let mut hasher = std::collections::hash_map::DefaultHasher::new();
        use std::hash::{Hash, Hasher};
        feature_key.trim().to_ascii_uppercase().hash(&mut hasher);
        let idx = (hasher.finish() as usize) % palette.len();
        palette[idx].to_string()
    }

    fn local_ranges_0based_from_derivation(
        derivation: Option<&TranscriptProteinDerivation>,
    ) -> Vec<(usize, usize)> {
        derivation
            .into_iter()
            .flat_map(|derivation| derivation.cds_ranges_1based.iter().copied())
            .filter_map(|(start_1based, end_1based)| {
                if start_1based == 0 || end_1based < start_1based {
                    return None;
                }
                Some((start_1based.saturating_sub(1), end_1based))
            })
            .collect()
    }

    fn build_transcript_exon_segments_forward(
        exon_ranges_0based: &[(usize, usize)],
    ) -> Vec<(usize, usize, usize, usize)> {
        let mut segments = vec![];
        let mut local_cursor = 0usize;
        for (start_0based, end_0based_exclusive) in exon_ranges_0based {
            if *end_0based_exclusive <= *start_0based {
                continue;
            }
            let local_start = local_cursor;
            local_cursor = local_cursor.saturating_add(end_0based_exclusive - start_0based);
            segments.push((
                *start_0based,
                *end_0based_exclusive,
                local_start,
                local_cursor,
            ));
        }
        segments
    }

    fn transcript_local_position_to_source_0based(
        local_pos_0based: usize,
        exon_segments_forward: &[(usize, usize, usize, usize)],
        is_reverse: bool,
        total_len: usize,
    ) -> Option<(usize, usize)> {
        let forward_local_pos = if is_reverse {
            total_len.checked_sub(local_pos_0based.saturating_add(1))?
        } else {
            local_pos_0based
        };
        let exon_count = exon_segments_forward.len();
        for (idx, (source_start, source_end, exon_local_start, exon_local_end)) in
            exon_segments_forward.iter().enumerate()
        {
            if forward_local_pos < *exon_local_start || forward_local_pos >= *exon_local_end {
                continue;
            }
            let offset = forward_local_pos.saturating_sub(*exon_local_start);
            let source_pos = source_start.saturating_add(offset);
            if source_pos >= *source_end {
                return None;
            }
            let exon_ordinal = if is_reverse {
                exon_count.saturating_sub(idx)
            } else {
                idx.saturating_add(1)
            };
            return Some((source_pos, exon_ordinal));
        }
        None
    }

    fn transcript_feature_matches_residue_filter(
        feature: &gb_io::seq::Feature,
        feature_idx_0based: usize,
        transcript_filter: Option<&str>,
    ) -> bool {
        let Some(filter) = transcript_filter else {
            return true;
        };
        let normalized_filter = Self::normalize_transcript_probe(filter);
        if normalized_filter.is_empty() {
            return true;
        }
        let feature_id_1based = feature_idx_0based.saturating_add(1);
        if normalized_filter == feature_id_1based.to_string()
            || normalized_filter == format!("N-{feature_id_1based}")
        {
            return true;
        }
        Self::feature_transcript_match_keys(feature, feature_idx_0based)
            .iter()
            .any(|candidate| candidate == &normalized_filter)
    }

    fn local_coding_positions_from_derivation(
        derivation: &TranscriptProteinDerivation,
    ) -> Vec<usize> {
        let mut positions = vec![];
        for (start_1based, end_1based) in &derivation.cds_ranges_1based {
            if *start_1based == 0 || end_1based < start_1based {
                continue;
            }
            positions.extend(start_1based.saturating_sub(1)..*end_1based);
        }
        positions
    }

    /// Maps one inclusive one-based protein residue range back to genomic codon
    /// bases. Returned `transcript_feature_id` values stay zero-based so GUI,
    /// CLI, and reopen paths can reuse them directly with `features.get(id)`.
    pub fn query_protein_residue_genomic_coordinates(
        &self,
        seq_id: &str,
        transcript_filter: Option<&str>,
        residue_start_1based: usize,
        residue_end_1based: usize,
    ) -> Result<ProteinResidueGenomicCoordinateReport, EngineError> {
        if residue_start_1based == 0 {
            return Err(EngineError {
                code: ErrorCode::InvalidInput,
                message: "Protein residue coordinates are 1-based; start must be >= 1.".to_string(),

                cause_chain: vec![],
            });
        }
        if residue_end_1based < residue_start_1based {
            return Err(EngineError {
                code: ErrorCode::InvalidInput,
                message: format!(
                    "Protein residue end {residue_end_1based} is before start {residue_start_1based}."
                ),

                cause_chain: vec![],
            });
        }
        let seq = self
            .state
            .sequences
            .get(seq_id)
            .ok_or_else(|| EngineError {
                code: ErrorCode::NotFound,
                message: format!("Sequence '{seq_id}' not found"),

                cause_chain: vec![],
            })?;
        let transcript_filter = transcript_filter
            .map(str::trim)
            .filter(|value| !value.is_empty())
            .map(str::to_string);
        let source_sequence_upper = seq.get_forward_string().to_ascii_uppercase();
        let source_sequence_upper_bytes = source_sequence_upper.as_bytes();

        let mut available_transcripts = BTreeSet::new();
        let mut warnings = vec![];
        let mut matches = vec![];
        for (feature_idx, feature) in seq.features().iter().enumerate() {
            if !Self::is_transcript_feature_for_derivation(feature) {
                continue;
            }
            let transcript_probe = Self::feature_transcript_id(feature, feature_idx);
            available_transcripts.insert(transcript_probe.clone());
            if !Self::transcript_feature_matches_residue_filter(
                feature,
                feature_idx,
                transcript_filter.as_deref(),
            ) {
                continue;
            }

            let exon_ranges_0based = Self::feature_location_ranges_0based(feature);
            let exon_segments_forward =
                Self::build_transcript_exon_segments_forward(&exon_ranges_0based);
            let derived_result = Self::derive_transcript_sequence_from_feature(
                source_sequence_upper_bytes,
                feature,
                seq.features(),
                feature_idx,
                seq_id,
            );
            let (
                derived_transcript,
                transcript_id,
                transcript_label,
                is_reverse,
                _exon_count,
                annotated_derivation,
            ) = match derived_result {
                Ok(derived) => derived,
                Err(err) => {
                    warnings.push(format!(
                        "Transcript '{}' could not be derived: {}",
                        transcript_probe, err.message
                    ));
                    continue;
                }
            };
            let Some(derivation) = annotated_derivation else {
                warnings.push(format!(
                    "Transcript '{}' has no resolvable CDS/protein derivation.",
                    transcript_id
                ));
                continue;
            };
            if derivation.protein_length_aa == 0 {
                warnings.push(format!(
                    "Transcript '{}' produced an empty protein derivation.",
                    transcript_id
                ));
                continue;
            }
            if residue_start_1based > derivation.protein_length_aa {
                warnings.push(format!(
                    "Transcript '{}' protein length is {} aa; requested residue {} is outside it.",
                    transcript_id, derivation.protein_length_aa, residue_start_1based
                ));
                continue;
            }

            let local_coding_positions = Self::local_coding_positions_from_derivation(&derivation);
            let derived_sequence = derived_transcript.get_forward_string();
            let derived_bytes = derived_sequence.as_bytes();
            let residue_end = residue_end_1based.min(derivation.protein_length_aa);
            if residue_end < residue_end_1based {
                warnings.push(format!(
                    "Transcript '{}' protein length is {} aa; truncated requested end residue {} to {}.",
                    transcript_id, derivation.protein_length_aa, residue_end_1based, residue_end
                ));
            }
            for residue_index_1based in residue_start_1based..=residue_end {
                let coding_offset = residue_index_1based.saturating_sub(1).saturating_mul(3);
                if coding_offset.saturating_add(3) > local_coding_positions.len() {
                    warnings.push(format!(
                        "Transcript '{}' residue {} could not be mapped because its codon is outside the resolved CDS span.",
                        transcript_id, residue_index_1based
                    ));
                    continue;
                }
                let mut codon = String::new();
                let mut genomic_bases = vec![];
                for codon_offset_0based in 0..3 {
                    let local_pos = local_coding_positions[coding_offset + codon_offset_0based];
                    let base = derived_bytes
                        .get(local_pos)
                        .copied()
                        .map(char::from)
                        .unwrap_or('N');
                    codon.push(base);
                    if let Some((source_pos_0based, exon_ordinal)) =
                        Self::transcript_local_position_to_source_0based(
                            local_pos,
                            &exon_segments_forward,
                            is_reverse,
                            derived_transcript.len(),
                        )
                    {
                        genomic_bases.push(ProteinResidueGenomicCoordinateBase {
                            codon_offset_0based,
                            genomic_pos_1based: source_pos_0based.saturating_add(1),
                            base: base.to_string(),
                            exon_ordinal: Some(exon_ordinal),
                        });
                    }
                }
                if genomic_bases.len() != 3 {
                    warnings.push(format!(
                        "Transcript '{}' residue {} did not resolve all three codon bases back to the source sequence.",
                        transcript_id, residue_index_1based
                    ));
                    continue;
                }
                let genomic_start = genomic_bases
                    .iter()
                    .map(|base| base.genomic_pos_1based)
                    .min()
                    .unwrap_or_default();
                let genomic_end = genomic_bases
                    .iter()
                    .map(|base| base.genomic_pos_1based)
                    .max()
                    .unwrap_or_default();
                let exon_ordinals = genomic_bases
                    .iter()
                    .filter_map(|base| base.exon_ordinal)
                    .collect::<BTreeSet<_>>();
                let amino_acid = derivation
                    .protein_sequence
                    .chars()
                    .nth(residue_index_1based.saturating_sub(1))
                    .unwrap_or('X')
                    .to_string();
                matches.push(ProteinResidueGenomicCoordinateMatch {
                    transcript_id: transcript_id.clone(),
                    transcript_label: transcript_label.clone(),
                    transcript_feature_id: Some(feature_idx),
                    strand: if is_reverse { "-" } else { "+" }.to_string(),
                    residue_index_1based,
                    amino_acid,
                    codon,
                    genomic_codon_start_1based: genomic_start,
                    genomic_codon_end_1based: genomic_end,
                    spans_exon_junction: exon_ordinals.len() > 1,
                    genomic_bases,
                    warnings: derivation.warnings.clone(),
                });
            }
        }

        if matches.is_empty() {
            let transcript_hint = transcript_filter
                .as_deref()
                .map(|value| format!(" matching transcript '{value}'"))
                .unwrap_or_default();
            let available = available_transcripts
                .into_iter()
                .take(8)
                .collect::<Vec<_>>()
                .join(", ");
            let suffix = if available.is_empty() {
                "No transcript/mRNA features were found.".to_string()
            } else {
                format!("Available transcripts include: {available}.")
            };
            return Err(EngineError {
                code: ErrorCode::NotFound,
                message: format!(
                    "No protein residue genomic coordinates were resolved for sequence '{seq_id}'{} over residues {}..{}. {}",
                    transcript_hint, residue_start_1based, residue_end_1based, suffix
                ),

                cause_chain: vec![],
            });
        }

        Ok(ProteinResidueGenomicCoordinateReport {
            schema: PROTEIN_RESIDUE_GENOMIC_COORDINATE_SCHEMA.to_string(),
            seq_id: seq_id.to_string(),
            transcript_filter,
            residue_start_1based,
            residue_end_1based,
            match_count: matches.len(),
            matches,
            warnings,
        })
    }

    fn build_transcript_introns_from_ranges_1based(
        ranges_1based: &[(usize, usize)],
    ) -> Vec<(usize, usize)> {
        let mut ordered = ranges_1based.to_vec();
        ordered.sort_unstable_by(|a, b| a.0.cmp(&b.0).then(a.1.cmp(&b.1)));
        let mut introns = vec![];
        for pair in ordered.windows(2) {
            if pair[1].0 > pair[0].1.saturating_add(1) {
                introns.push((pair[0].1.saturating_add(1), pair[1].0.saturating_sub(1)));
            }
        }
        introns
    }

    fn build_derived_protein_expert_transcript(
        source_sequence_upper: &[u8],
        source_feature: &gb_io::seq::Feature,
        source_features: &[gb_io::seq::Feature],
        source_feature_id: usize,
        source_seq_id: &str,
    ) -> Result<DerivedProteinExpertTranscript, EngineError> {
        let exon_ranges_0based = Self::feature_location_ranges_0based(source_feature);
        let exon_segments_forward =
            Self::build_transcript_exon_segments_forward(&exon_ranges_0based);
        let transcript_exons_1based = Self::feature_location_ranges_1based(source_feature);
        let (
            derived_transcript,
            transcript_id,
            transcript_label,
            is_reverse,
            _exon_count,
            annotated_derivation,
        ) = Self::derive_transcript_sequence_from_feature(
            source_sequence_upper,
            source_feature,
            source_features,
            source_feature_id,
            source_seq_id,
        )?;
        let derivation = match annotated_derivation {
            Some(derivation) => Some(derivation),
            None => Self::infer_transcript_protein_derivation_without_annotation(
                &derived_transcript.get_forward_string(),
                source_feature,
                source_feature_id,
                source_seq_id,
                source_features,
                &transcript_id,
                &transcript_label,
            )?,
        };
        let local_cds_ranges_0based =
            Self::local_ranges_0based_from_derivation(derivation.as_ref());
        let genomic_cds_ranges_0based = if !local_cds_ranges_0based.is_empty() {
            Self::map_transcript_local_ranges_to_source_ranges_0based(
                &local_cds_ranges_0based,
                &exon_segments_forward,
                is_reverse,
                derived_transcript.len(),
            )
        } else {
            vec![]
        };
        let genomic_cds_ranges_1based = genomic_cds_ranges_0based
            .iter()
            .map(|(start_0based, end_0based_exclusive)| {
                (start_0based.saturating_add(1), *end_0based_exclusive)
            })
            .collect::<Vec<_>>();
        let mut cds_to_protein_segments = if genomic_cds_ranges_0based.is_empty() {
            vec![]
        } else {
            Self::cds_ranges_to_reference_aa_segments(
                genomic_cds_ranges_0based,
                is_reverse,
                Some(1),
            )
        };
        if let Some(protein_length_aa) = derivation
            .as_ref()
            .map(|value| value.protein_length_aa)
            .filter(|length| *length > 0)
        {
            Self::clip_cds_aa_segments_to_product_length(
                &mut cds_to_protein_segments,
                protein_length_aa,
            );
        }
        let intron_ranges_1based =
            Self::build_transcript_introns_from_ranges_1based(&genomic_cds_ranges_1based);
        Ok(DerivedProteinExpertTranscript {
            transcript_id,
            transcript_label,
            transcript_feature_id: source_feature_id,
            is_reverse,
            transcript_exons_1based,
            genomic_cds_ranges_1based,
            intron_ranges_1based,
            cds_to_protein_segments,
            derivation,
        })
    }

    fn ranges_overlap_1based(left: (usize, usize), right: (usize, usize)) -> bool {
        left.0 <= right.1 && right.0 <= left.1
    }

    fn internal_nonoverlapping_ranges_1based(
        ranges_1based: &[(usize, usize)],
        other_ranges_1based: &[(usize, usize)],
        is_reverse: bool,
    ) -> Vec<(usize, usize)> {
        let ordered = Self::order_ranges_for_transcript(
            ranges_1based
                .iter()
                .map(|(start_1based, end_1based)| (start_1based.saturating_sub(1), *end_1based))
                .collect(),
            is_reverse,
        )
        .into_iter()
        .map(|(start_0based, end_0based_exclusive)| {
            (start_0based.saturating_add(1), end_0based_exclusive)
        })
        .collect::<Vec<_>>();
        ordered
            .iter()
            .enumerate()
            .filter_map(|(idx, range)| {
                let internal = idx > 0 && idx + 1 < ordered.len();
                let overlaps_other = other_ranges_1based
                    .iter()
                    .copied()
                    .any(|other| Self::ranges_overlap_1based(*range, other));
                (internal && !overlaps_other).then_some(*range)
            })
            .collect()
    }

    fn map_genomic_range_to_local_aa_ranges(
        genomic_start_1based: usize,
        genomic_end_1based: usize,
        transcript_segments: &[IsoformArchitectureCdsAaSegment],
        is_reverse: bool,
    ) -> Vec<(usize, usize)> {
        let interval_start = genomic_start_1based.min(genomic_end_1based);
        let interval_end = genomic_start_1based.max(genomic_end_1based);
        let mut out = vec![];
        for segment in transcript_segments {
            let segment_start = segment.genomic_start_1based.min(segment.genomic_end_1based);
            let segment_end = segment.genomic_start_1based.max(segment.genomic_end_1based);
            let overlap_start = interval_start.max(segment_start);
            let overlap_end = interval_end.min(segment_end);
            if overlap_end < overlap_start {
                continue;
            }
            let local_start = if is_reverse {
                segment
                    .aa_start
                    .saturating_add(segment_end.saturating_sub(overlap_end) / 3)
            } else {
                segment
                    .aa_start
                    .saturating_add(overlap_start.saturating_sub(segment_start) / 3)
            };
            let local_end = if is_reverse {
                segment
                    .aa_start
                    .saturating_add(segment_end.saturating_sub(overlap_start).saturating_add(1) / 3)
            } else {
                segment
                    .aa_start
                    .saturating_add(overlap_end.saturating_sub(segment_start).saturating_add(1) / 3)
            }
            .saturating_sub(1);
            if local_end >= local_start {
                out.push((local_start, local_end));
            }
        }
        out
    }

    fn projected_external_protein_feature_domain_on_transcript(
        feature_projection: &ExternalProteinOpinionFeatureProjection,
        transcript_segments: &[IsoformArchitectureCdsAaSegment],
        is_reverse: bool,
    ) -> Option<IsoformArchitectureProteinDomain> {
        if transcript_segments.is_empty() {
            return Self::projected_external_protein_feature_domain(feature_projection);
        }
        let mut mapped_local_ranges = vec![];
        for genomic_segment in &feature_projection.genomic_segments {
            mapped_local_ranges.extend(Self::map_genomic_range_to_local_aa_ranges(
                genomic_segment.genomic_start_1based,
                genomic_segment.genomic_end_1based,
                transcript_segments,
                is_reverse,
            ));
        }
        let projected_start = mapped_local_ranges.iter().map(|(start, _)| *start).min()?;
        let projected_end = mapped_local_ranges.iter().map(|(_, end)| *end).max()?;
        (projected_end >= projected_start).then(|| IsoformArchitectureProteinDomain {
            name: Self::uniprot_feature_domain_name_from_parts(
                &feature_projection.feature_key,
                feature_projection.feature_note.as_deref(),
            ),
            start_aa: projected_start,
            end_aa: projected_end,
            color_hex: Some(Self::uniprot_feature_color_hex(
                &feature_projection.feature_key,
            )),
        })
    }

    fn external_protein_transcript_coding_ranges_1based(
        transcript: &ExternalProteinOpinionTranscript,
    ) -> Vec<(usize, usize)> {
        let mut ranges = transcript
            .aa_segments
            .iter()
            .map(|segment| {
                (
                    segment.genomic_start_1based.min(segment.genomic_end_1based),
                    segment.genomic_start_1based.max(segment.genomic_end_1based),
                )
            })
            .filter(|(start, end)| *start > 0 && *end >= *start)
            .collect::<Vec<_>>();
        ranges.sort_unstable_by(|a, b| a.0.cmp(&b.0).then(a.1.cmp(&b.1)));
        ranges.dedup();
        ranges
    }

    fn build_external_protein_opinion_summary(
        source: &ExternalProteinOpinionViewSource,
        transcript: &ExternalProteinOpinionTranscript,
    ) -> gentle_protocol::TranscriptProteinExternalOpinion {
        let reference_start_aa = transcript
            .aa_segments
            .iter()
            .map(|segment| segment.aa_start)
            .min();
        let reference_end_aa = transcript
            .aa_segments
            .iter()
            .map(|segment| segment.aa_end)
            .max();
        gentle_protocol::TranscriptProteinExternalOpinion {
            source: source.source,
            source_id: source.source_id.clone(),
            source_label: source.source_label.clone(),
            expected_length_aa: source.expected_length_aa,
            reference_start_aa,
            reference_end_aa,
            genomic_coding_ranges_1based: Self::external_protein_transcript_coding_ranges_1based(
                transcript,
            ),
        }
    }

    fn build_transcript_protein_comparison(
        transcript_id: &str,
        transcript_label: &str,
        is_reverse: bool,
        derivation: Option<&TranscriptProteinDerivation>,
        derived_coding_ranges_1based: &[(usize, usize)],
        external_opinion: Option<gentle_protocol::TranscriptProteinExternalOpinion>,
    ) -> gentle_protocol::TranscriptProteinComparison {
        let external_ranges_1based = external_opinion
            .as_ref()
            .map(|opinion| opinion.genomic_coding_ranges_1based.clone())
            .unwrap_or_default();
        let derived_only_internal = Self::internal_nonoverlapping_ranges_1based(
            derived_coding_ranges_1based,
            &external_ranges_1based,
            is_reverse,
        );
        let external_only_internal = Self::internal_nonoverlapping_ranges_1based(
            &external_ranges_1based,
            derived_coding_ranges_1based,
            is_reverse,
        );
        let mut mismatch_reasons = vec![];
        if !derived_only_internal.is_empty() {
            mismatch_reasons.push(format!(
                "Derived transcript translation contains internal coding exon(s) absent from the external protein opinion: {}",
                derived_only_internal
                    .iter()
                    .map(|(start, end)| format!("{start}..{end}"))
                    .collect::<Vec<_>>()
                    .join(", ")
            ));
        }
        if !external_only_internal.is_empty() {
            mismatch_reasons.push(format!(
                "External protein opinion contains internal coding exon(s) absent from the transcript-native translation: {}",
                external_only_internal
                    .iter()
                    .map(|(start, end)| format!("{start}..{end}"))
                    .collect::<Vec<_>>()
                    .join(", ")
            ));
        }
        if let (Some(derivation), Some(external_opinion)) = (derivation, external_opinion.as_ref())
            && let Some(external_length_aa) = external_opinion.expected_length_aa
            && derivation.protein_length_aa > 0
            && derivation.protein_length_aa != external_length_aa
        {
            mismatch_reasons.push(format!(
                    "Transcript-native product length is {} aa, while the external protein opinion expects {} aa.",
                    derivation.protein_length_aa, external_length_aa
                ));
        }

        let has_derived = derivation
            .map(|derivation| {
                derivation.protein_length_aa > 0 || !derivation.cds_ranges_1based.is_empty()
            })
            .unwrap_or(false);
        let has_external = external_opinion.is_some();
        let status = match (has_derived, has_external) {
            (true, false) => gentle_protocol::TranscriptProteinComparisonStatus::DerivedOnly,
            (true, true) if mismatch_reasons.is_empty() => {
                gentle_protocol::TranscriptProteinComparisonStatus::ConsistentWithExternalOpinion
            }
            (true, true) => {
                gentle_protocol::TranscriptProteinComparisonStatus::LowConfidenceExternalOpinion
            }
            (false, true) => {
                gentle_protocol::TranscriptProteinComparisonStatus::ExternalOpinionOnly
            }
            (false, false) => gentle_protocol::TranscriptProteinComparisonStatus::NoTranscriptCds,
        };

        gentle_protocol::TranscriptProteinComparison {
            transcript_id: transcript_id.to_string(),
            transcript_label: transcript_label.to_string(),
            status,
            derived: derivation.cloned(),
            external_opinion,
            mismatch_reasons,
            derived_only_exon_ranges_1based: derived_only_internal,
            external_only_exon_ranges_1based: external_only_internal,
        }
    }

    fn build_uniprot_external_protein_opinion_source(
        projection: &UniprotGenomeProjection,
        entry: &UniprotEntry,
    ) -> ExternalProteinOpinionViewSource {
        let source_label = format!("UniProt {} ({})", entry.entry_id, entry.accession);
        let gene_symbol_hint = entry
            .gene_names
            .iter()
            .find(|value| !value.trim().is_empty())
            .cloned()
            .or_else(|| {
                entry
                    .protein_name
                    .clone()
                    .filter(|value| !value.trim().is_empty())
            });
        let feature_inventory_keys = entry
            .features
            .iter()
            .filter_map(|feature| {
                let (Some(start_aa), Some(end_aa)) =
                    (feature.interval.start_aa, feature.interval.end_aa)
                else {
                    return None;
                };
                if start_aa == 0 || end_aa < start_aa || feature.key.eq_ignore_ascii_case("CHAIN") {
                    return None;
                }
                Some(Self::normalized_protein_feature_key(&feature.key))
            })
            .collect::<Vec<_>>();
        let transcripts = projection
            .transcript_projections
            .iter()
            .map(|transcript| ExternalProteinOpinionTranscript {
                transcript_id: transcript.transcript_id.clone(),
                transcript_feature_id: transcript.transcript_feature_id,
                strand: transcript.strand.clone(),
                aa_segments: transcript
                    .aa_segments
                    .iter()
                    .map(|segment| ExternalProteinOpinionAaSegment {
                        aa_start: segment.aa_start,
                        aa_end: segment.aa_end,
                        genomic_start_1based: segment.genomic_start_1based,
                        genomic_end_1based: segment.genomic_end_1based,
                    })
                    .collect(),
                feature_projections: transcript
                    .feature_projections
                    .iter()
                    .map(|feature| ExternalProteinOpinionFeatureProjection {
                        feature_key: feature.feature_key.clone(),
                        feature_note: feature.feature_note.clone(),
                        genomic_segments: feature
                            .genomic_segments
                            .iter()
                            .map(|segment| ExternalProteinOpinionAaSegment {
                                aa_start: segment.aa_start,
                                aa_end: segment.aa_end,
                                genomic_start_1based: segment.genomic_start_1based,
                                genomic_end_1based: segment.genomic_end_1based,
                            })
                            .collect(),
                    })
                    .collect(),
            })
            .collect::<Vec<_>>();

        ExternalProteinOpinionViewSource {
            source: gentle_protocol::ProteinExternalOpinionSource::Uniprot,
            source_id: projection.projection_id.clone(),
            source_label: source_label.clone(),
            panel_source_label: format!(
                "Transcript-native proteins with optional UniProt opinion {} ({})",
                entry.entry_id, entry.accession
            ),
            transcript_id_filter: projection.transcript_id_filter.clone(),
            gene_symbol_hint,
            expected_length_aa: (entry.sequence_length > 0).then_some(entry.sequence_length),
            feature_inventory_keys,
            warnings: projection.warnings.clone(),
            transcripts,
        }
    }

    fn build_ensembl_external_protein_opinion_source(
        &self,
        seq_id: &str,
        transcript_id_filter: Option<&str>,
        entry: &EnsemblProteinEntry,
    ) -> Result<ExternalProteinOpinionViewSource, EngineError> {
        let dna = self
            .state
            .sequences
            .get(seq_id)
            .ok_or_else(|| EngineError {
                code: ErrorCode::NotFound,
                message: format!("Sequence '{seq_id}' not found"),

                cause_chain: vec![],
            })?;
        let features = dna.features();
        let source_sequence_upper = dna.get_forward_string().to_ascii_uppercase().into_bytes();
        let normalized_entry_transcript = Self::normalize_transcript_probe(&entry.transcript_id);
        let normalized_filter = transcript_id_filter
            .map(Self::normalize_transcript_probe)
            .filter(|value| !value.is_empty());
        if let Some(filter) = normalized_filter.as_deref()
            && filter != normalized_entry_transcript
        {
            return Err(EngineError {
                code: ErrorCode::NotFound,
                message: format!(
                    "Ensembl protein entry '{}' belongs to transcript '{}' rather than '{}'",
                    entry.entry_id, entry.transcript_id, filter
                ),

                cause_chain: vec![],
            });
        }

        let feature_inventory_keys = entry
            .features
            .iter()
            .filter_map(|feature| {
                (feature.start_aa.is_some() && feature.end_aa.is_some())
                    .then_some(Self::normalized_protein_feature_key(&feature.feature_key))
            })
            .collect::<Vec<_>>();
        let mut warnings = vec![];
        let mut transcripts = vec![];

        for (feature_id, feature) in features.iter().enumerate() {
            if !Self::is_transcript_feature_for_derivation(feature) {
                continue;
            }
            let match_keys = Self::feature_transcript_match_keys(feature, feature_id);
            if !match_keys
                .iter()
                .any(|key| key == &normalized_entry_transcript)
            {
                continue;
            }
            match Self::build_derived_protein_expert_transcript(
                &source_sequence_upper,
                feature,
                features,
                feature_id,
                seq_id,
            ) {
                Ok(derived) => {
                    let aa_segments = derived
                        .cds_to_protein_segments
                        .iter()
                        .map(|segment| ExternalProteinOpinionAaSegment {
                            aa_start: segment.aa_start,
                            aa_end: segment.aa_end,
                            genomic_start_1based: segment.genomic_start_1based,
                            genomic_end_1based: segment.genomic_end_1based,
                        })
                        .collect::<Vec<_>>();
                    let reference_segments = derived
                        .cds_to_protein_segments
                        .iter()
                        .map(|segment| UniprotAaGenomicSegment {
                            aa_start: segment.aa_start,
                            aa_end: segment.aa_end,
                            genomic_start_1based: segment.genomic_start_1based,
                            genomic_end_1based: segment.genomic_end_1based,
                            strand: if derived.is_reverse {
                                "-".to_string()
                            } else {
                                "+".to_string()
                            },
                        })
                        .collect::<Vec<_>>();
                    let feature_projections = entry
                        .features
                        .iter()
                        .filter_map(|ensembl_feature| {
                            let (Some(aa_start), Some(aa_end)) =
                                (ensembl_feature.start_aa, ensembl_feature.end_aa)
                            else {
                                return None;
                            };
                            if aa_start == 0 || aa_end < aa_start {
                                return None;
                            }
                            let genomic_segments = Self::aa_interval_to_genomic_segments(
                                aa_start,
                                aa_end,
                                &reference_segments,
                                derived.is_reverse,
                            )
                            .into_iter()
                            .map(|segment| ExternalProteinOpinionAaSegment {
                                aa_start: segment.aa_start,
                                aa_end: segment.aa_end,
                                genomic_start_1based: segment.genomic_start_1based,
                                genomic_end_1based: segment.genomic_end_1based,
                            })
                            .collect::<Vec<_>>();
                            if genomic_segments.is_empty() {
                                return None;
                            }
                            Some(ExternalProteinOpinionFeatureProjection {
                                feature_key: ensembl_feature.feature_key.clone(),
                                feature_note: ensembl_feature
                                    .description
                                    .clone()
                                    .or_else(|| Some(ensembl_feature.feature_type.clone())),
                                genomic_segments,
                            })
                        })
                        .collect::<Vec<_>>();
                    transcripts.push(ExternalProteinOpinionTranscript {
                        transcript_id: derived.transcript_id.clone(),
                        transcript_feature_id: Some(derived.transcript_feature_id),
                        strand: if derived.is_reverse {
                            "-".to_string()
                        } else {
                            "+".to_string()
                        },
                        aa_segments,
                        feature_projections,
                    });
                }
                Err(err) => warnings.push(format!(
                    "Transcript '{}' could not be prepared for Ensembl protein comparison: {}",
                    entry.transcript_id, err.message
                )),
            }
        }

        if transcripts.is_empty() {
            return Err(EngineError {
                code: ErrorCode::NotFound,
                message: format!(
                    "Ensembl protein entry '{}' transcript '{}' was not found as a derivable transcript in sequence '{}'",
                    entry.entry_id, entry.transcript_id, seq_id
                ),

                cause_chain: vec![],
            });
        }

        Ok(ExternalProteinOpinionViewSource {
            source: gentle_protocol::ProteinExternalOpinionSource::Ensembl,
            source_id: entry.entry_id.clone(),
            source_label: format!("Ensembl {} ({})", entry.protein_id, entry.transcript_id),
            panel_source_label: format!(
                "Transcript-native proteins with optional Ensembl opinion {} ({})",
                entry.protein_id, entry.transcript_id
            ),
            transcript_id_filter: transcript_id_filter
                .map(str::trim)
                .filter(|value| !value.is_empty())
                .map(|value| value.to_string()),
            gene_symbol_hint: entry
                .gene_symbol
                .clone()
                .or_else(|| entry.transcript_display_name.clone()),
            expected_length_aa: (entry.sequence_length > 0).then_some(entry.sequence_length),
            feature_inventory_keys,
            warnings,
            transcripts,
        })
    }

    fn materialize_external_protein_opinion_provider(
        provider: Option<&ExternalProteinOpinionProvider<'_>>,
    ) -> Option<ExternalProteinOpinionViewSource> {
        match provider {
            Some(ExternalProteinOpinionProvider::Materialized(source)) => Some(source.clone()),
            Some(ExternalProteinOpinionProvider::UniprotProjection { projection, entry }) => Some(
                Self::build_uniprot_external_protein_opinion_source(projection, entry),
            ),
            None => None,
        }
    }

    fn build_external_protein_expert_view_from_source(
        &self,
        seq_id: &str,
        transcript_id_filter: Option<&str>,
        external_source: ExternalProteinOpinionViewSource,
        protein_feature_filter: &ProteinFeatureFilter,
    ) -> Result<IsoformArchitectureExpertView, EngineError> {
        let provider = ExternalProteinOpinionProvider::Materialized(external_source);
        self.build_optional_external_protein_expert_view(
            seq_id,
            transcript_id_filter,
            Some(&provider),
            protein_feature_filter,
        )
    }

    #[cfg(test)]
    pub(crate) fn build_external_protein_expert_view_for_test(
        &self,
        seq_id: &str,
        transcript_id_filter: Option<&str>,
        external_source: ExternalProteinOpinionViewSource,
        protein_feature_filter: &ProteinFeatureFilter,
    ) -> Result<IsoformArchitectureExpertView, EngineError> {
        self.build_external_protein_expert_view_from_source(
            seq_id,
            transcript_id_filter,
            external_source,
            protein_feature_filter,
        )
    }

    fn feature_location_ranges_1based(feature: &gb_io::seq::Feature) -> Vec<(usize, usize)> {
        let mut ranges = vec![];
        let mut raw_ranges = vec![];
        collect_location_ranges_usize(&feature.location, &mut raw_ranges);
        ranges.extend(
            raw_ranges
                .into_iter()
                .filter_map(|(start_0based, end_0based_exclusive)| {
                    if end_0based_exclusive <= start_0based {
                        return None;
                    }
                    Some((start_0based.saturating_add(1), end_0based_exclusive))
                }),
        );
        if ranges.is_empty()
            && let Ok((from, to)) = feature.location.find_bounds()
            && from >= 0
            && to >= 0
        {
            ranges.push((from as usize + 1, to as usize));
        }
        ranges.sort_unstable_by(|a, b| a.0.cmp(&b.0).then(a.1.cmp(&b.1)));
        ranges.retain(|(start, end)| *end >= *start);
        ranges
    }

    fn feature_location_ranges_0based(feature: &gb_io::seq::Feature) -> Vec<(usize, usize)> {
        let mut ranges = vec![];
        collect_location_ranges_usize(&feature.location, &mut ranges);
        ranges.sort_unstable_by(|a, b| a.0.cmp(&b.0).then(a.1.cmp(&b.1)));
        ranges.retain(|(start, end)| *end > *start);
        ranges
    }

    fn is_cds_feature(feature: &gb_io::seq::Feature) -> bool {
        feature.kind.eq_ignore_ascii_case("CDS")
    }

    fn ranges_fully_covered_0based(
        candidate_ranges: &[(usize, usize)],
        container_ranges: &[(usize, usize)],
    ) -> bool {
        candidate_ranges
            .iter()
            .all(|(candidate_start, candidate_end)| {
                container_ranges
                    .iter()
                    .any(|(container_start, container_end)| {
                        candidate_start >= container_start && candidate_end <= container_end
                    })
            })
    }

    fn infer_cds_ranges_from_compatible_cds_features(
        features: &[gb_io::seq::Feature],
        transcript_feature: &gb_io::seq::Feature,
    ) -> Option<Vec<(usize, usize)>> {
        let transcript_ranges = Self::feature_location_ranges_0based(transcript_feature);
        if transcript_ranges.is_empty() {
            return None;
        }
        let transcript_is_reverse = feature_is_reverse(transcript_feature);
        let mut candidates: BTreeSet<Vec<(usize, usize)>> = BTreeSet::new();
        for feature in features {
            if !Self::is_cds_feature(feature)
                || feature_is_reverse(feature) != transcript_is_reverse
            {
                continue;
            }
            let candidate_ranges = Self::feature_location_ranges_0based(feature);
            if candidate_ranges.is_empty() {
                continue;
            }
            if Self::ranges_fully_covered_0based(&candidate_ranges, &transcript_ranges) {
                candidates.insert(candidate_ranges);
            }
        }
        if candidates.is_empty() {
            return None;
        }
        let mut ranked = candidates.into_iter().collect::<Vec<_>>();
        ranked.sort_by(|left, right| {
            let left_bp = left
                .iter()
                .map(|(start, end)| end.saturating_sub(*start))
                .sum::<usize>();
            let right_bp = right
                .iter()
                .map(|(start, end)| end.saturating_sub(*start))
                .sum::<usize>();
            right_bp
                .cmp(&left_bp)
                .then(left.len().cmp(&right.len()))
                .then(left.cmp(right))
        });
        let best = ranked.first()?.clone();
        let best_bp = best
            .iter()
            .map(|(start, end)| end.saturating_sub(*start))
            .sum::<usize>();
        let competing_best = ranked.iter().skip(1).any(|ranges| {
            let bp = ranges
                .iter()
                .map(|(start, end)| end.saturating_sub(*start))
                .sum::<usize>();
            bp == best_bp && ranges != &best
        });
        if competing_best {
            return None;
        }
        Some(best)
    }

    pub(super) fn build_transcript_protein_expert_view(
        &self,
        seq_id: &str,
        transcript_id_filter: Option<&str>,
        protein_feature_filter: &ProteinFeatureFilter,
    ) -> Result<IsoformArchitectureExpertView, EngineError> {
        self.build_optional_external_protein_expert_view(
            seq_id,
            transcript_id_filter,
            None,
            protein_feature_filter,
        )
    }

    pub(super) fn build_ensembl_entry_protein_expert_view(
        &self,
        seq_id: &str,
        transcript_id_filter: Option<&str>,
        entry_id: &str,
        protein_feature_filter: &ProteinFeatureFilter,
    ) -> Result<IsoformArchitectureExpertView, EngineError> {
        let entry = self.get_ensembl_protein_entry(entry_id)?;
        let external_source = self.build_ensembl_external_protein_opinion_source(
            seq_id,
            transcript_id_filter,
            &entry,
        )?;
        self.build_external_protein_expert_view_from_source(
            seq_id,
            transcript_id_filter,
            external_source,
            protein_feature_filter,
        )
    }

    fn build_optional_external_protein_expert_view(
        &self,
        seq_id: &str,
        transcript_id_filter: Option<&str>,
        external_provider: Option<&ExternalProteinOpinionProvider<'_>>,
        protein_feature_filter: &ProteinFeatureFilter,
    ) -> Result<IsoformArchitectureExpertView, EngineError> {
        let materialized_external_source =
            Self::materialize_external_protein_opinion_provider(external_provider);
        let external_source = materialized_external_source.as_ref();
        let dna = self
            .state
            .sequences
            .get(seq_id)
            .ok_or_else(|| EngineError {
                code: ErrorCode::NotFound,
                message: format!("Sequence '{seq_id}' not found"),

                cause_chain: vec![],
            })?;
        let features = dna.features();
        let source_sequence_upper = dna.get_forward_string().to_ascii_uppercase().into_bytes();
        let normalized_filter = transcript_id_filter
            .map(Self::normalize_transcript_probe)
            .filter(|value| !value.is_empty());
        let include_feature_keys = protein_feature_filter
            .include_feature_keys
            .iter()
            .map(|value| Self::normalized_protein_feature_key(value))
            .filter(|value| !value.is_empty())
            .collect::<BTreeSet<_>>();
        let exclude_feature_keys = protein_feature_filter
            .exclude_feature_keys
            .iter()
            .map(|value| Self::normalized_protein_feature_key(value))
            .filter(|value| !value.is_empty())
            .collect::<BTreeSet<_>>();

        let mut warnings = external_source
            .map(|external_source| external_source.warnings.clone())
            .unwrap_or_default();
        if let Some(external_source) = external_source {
            let mut hidden_feature_counts: BTreeMap<String, usize> = BTreeMap::new();
            let mut explicit_filter_hidden_counts: BTreeMap<String, usize> = BTreeMap::new();
            for normalized_key in &external_source.feature_inventory_keys {
                if Self::external_protein_feature_hidden_by_default(
                    external_source.source,
                    normalized_key,
                ) && !include_feature_keys.contains(normalized_key.as_str())
                {
                    *hidden_feature_counts
                        .entry(normalized_key.clone())
                        .or_insert(0) += 1;
                    continue;
                }
                if (!include_feature_keys.is_empty()
                    && !include_feature_keys.contains(normalized_key.as_str()))
                    || exclude_feature_keys.contains(normalized_key.as_str())
                {
                    *explicit_filter_hidden_counts
                        .entry(normalized_key.clone())
                        .or_insert(0) += 1;
                }
            }
            if !hidden_feature_counts.is_empty() {
                let summary = hidden_feature_counts
                    .iter()
                    .map(|(feature_key, count)| format!("{feature_key} x{count}"))
                    .collect::<Vec<_>>()
                    .join(", ");
                warnings.push(format!(
                    "Default external protein-feature filter hid {summary}; hidden feature classes can be added back later through explicit filter controls."
                ));
            }
            if !explicit_filter_hidden_counts.is_empty() {
                let summary = explicit_filter_hidden_counts
                    .iter()
                    .map(|(feature_key, count)| format!("{feature_key} x{count}"))
                    .collect::<Vec<_>>()
                    .join(", ");
                warnings.push(format!(
                    "Protein-feature filter hid {summary} for this protein expert view."
                ));
            }
        }

        let mut derived_transcripts: Vec<DerivedProteinExpertTranscript> = vec![];
        for (feature_id, feature) in features.iter().enumerate() {
            if !Self::is_transcript_feature_for_derivation(feature) {
                continue;
            }
            let match_keys = Self::feature_transcript_match_keys(feature, feature_id);
            if let Some(filter) = normalized_filter.as_ref()
                && !match_keys.iter().any(|key| key == filter)
            {
                continue;
            }
            match Self::build_derived_protein_expert_transcript(
                &source_sequence_upper,
                feature,
                features,
                feature_id,
                seq_id,
            ) {
                Ok(derived) => derived_transcripts.push(derived),
                Err(err) => warnings.push(format!(
                    "Transcript feature n-{} could not be prepared for transcript-native protein comparison: {}",
                    feature_id + 1,
                    err.message
                )),
            }
        }

        let external_transcripts = external_source
            .map(|external_source| external_source.transcripts.clone())
            .unwrap_or_default();
        let mut external_key_index: HashMap<String, usize> = HashMap::new();
        for (idx, transcript) in external_transcripts.iter().enumerate() {
            let key = Self::normalize_transcript_probe(&transcript.transcript_id);
            if !key.is_empty() {
                external_key_index.entry(key).or_insert(idx);
            }
        }

        let mut transcript_lanes = vec![];
        let mut protein_lanes = vec![];
        let mut region_ranges_1based: Vec<(usize, usize)> = vec![];
        let mut matched_external_indices = BTreeSet::new();

        for derived in &derived_transcripts {
            let transcript_key = Self::normalize_transcript_probe(&derived.transcript_id);
            let external_transcript = external_key_index
                .get(&transcript_key)
                .and_then(|idx| external_transcripts.get(*idx));
            if let Some(external_idx) = external_key_index.get(&transcript_key) {
                matched_external_indices.insert(*external_idx);
            }

            let external_opinion = if let (Some(external_source), Some(external_transcript)) =
                (external_source, external_transcript)
            {
                Some(Self::build_external_protein_opinion_summary(
                    external_source,
                    external_transcript,
                ))
            } else {
                None
            };
            if let Some(derivation) = derived.derivation.as_ref() {
                for warning in &derivation.warnings {
                    warnings.push(format!(
                        "Transcript '{}': {}",
                        derived.transcript_id, warning
                    ));
                }
            }
            let comparison = Self::build_transcript_protein_comparison(
                &derived.transcript_id,
                &derived.transcript_label,
                derived.is_reverse,
                derived.derivation.as_ref(),
                &derived.genomic_cds_ranges_1based,
                external_opinion,
            );

            let transcript_note = match comparison.status {
                gentle_protocol::TranscriptProteinComparisonStatus::LowConfidenceExternalOpinion => {
                    Some(format!(
                        "low_confidence_external_opinion: {}",
                        comparison.mismatch_reasons.join(" | ")
                    ))
                }
                gentle_protocol::TranscriptProteinComparisonStatus::ExternalOpinionOnly => Some(
                    "Only an external protein opinion was available; transcript-native CDS translation could not be derived."
                        .to_string(),
                ),
                gentle_protocol::TranscriptProteinComparisonStatus::NoTranscriptCds => Some(
                    "Transcript-native CDS translation could not be derived for this transcript."
                        .to_string(),
                ),
                _ => None,
            };

            let domains = external_transcript
                .into_iter()
                .flat_map(|external_transcript| external_transcript.feature_projections.iter())
                .filter_map(|feature_projection| {
                    let normalized_key =
                        Self::normalized_protein_feature_key(&feature_projection.feature_key);
                    if external_source
                        .map(|external_source| {
                            Self::external_protein_feature_hidden_by_default(
                                external_source.source,
                                &normalized_key,
                            )
                        })
                        .unwrap_or(false)
                        && !include_feature_keys.contains(&normalized_key)
                    {
                        return None;
                    }
                    if (!include_feature_keys.is_empty()
                        && !include_feature_keys.contains(&normalized_key))
                        || exclude_feature_keys.contains(&normalized_key)
                    {
                        return None;
                    }
                    Self::projected_external_protein_feature_domain_on_transcript(
                        feature_projection,
                        &derived.cds_to_protein_segments,
                        derived.is_reverse,
                    )
                })
                .collect::<Vec<_>>();

            region_ranges_1based.extend(derived.transcript_exons_1based.iter().copied());
            region_ranges_1based.extend(derived.genomic_cds_ranges_1based.iter().copied());

            transcript_lanes.push(IsoformArchitectureTranscriptLane {
                isoform_id: derived.transcript_id.clone(),
                label: derived.transcript_label.clone(),
                transcript_id: Some(derived.transcript_id.clone()),
                transcript_feature_id: Some(derived.transcript_feature_id),
                strand: if derived.is_reverse {
                    "-".to_string()
                } else {
                    "+".to_string()
                },
                transcript_exons: Self::range_vec_1based_to_splicing(
                    derived.transcript_exons_1based.clone(),
                ),
                exons: Self::range_vec_1based_to_splicing(
                    derived.genomic_cds_ranges_1based.clone(),
                ),
                introns: Self::range_vec_1based_to_splicing(derived.intron_ranges_1based.clone()),
                mapped: derived
                    .derivation
                    .as_ref()
                    .map(|derivation| derivation.protein_length_aa > 0)
                    .unwrap_or(false),
                transactivation_class: None,
                cds_to_protein_segments: derived.cds_to_protein_segments.clone(),
                note: transcript_note,
            });

            protein_lanes.push(IsoformArchitectureProteinLane {
                isoform_id: derived.transcript_id.clone(),
                label: derived.transcript_label.clone(),
                transcript_id: Some(derived.transcript_id.clone()),
                expected_length_aa: derived
                    .derivation
                    .as_ref()
                    .map(|derivation| derivation.protein_length_aa)
                    .filter(|value| *value > 0)
                    .or_else(|| {
                        comparison
                            .external_opinion
                            .as_ref()
                            .and_then(|opinion| opinion.expected_length_aa)
                    }),
                reference_start_aa: comparison
                    .external_opinion
                    .as_ref()
                    .and_then(|opinion| opinion.reference_start_aa),
                reference_end_aa: comparison
                    .external_opinion
                    .as_ref()
                    .and_then(|opinion| opinion.reference_end_aa),
                domains,
                transactivation_class: None,
                comparison: Some(comparison),
            });
        }

        for (external_idx, transcript) in external_transcripts.iter().enumerate() {
            if matched_external_indices.contains(&external_idx) {
                continue;
            }
            let transcript_key = Self::normalize_transcript_probe(&transcript.transcript_id);
            if let Some(filter) = normalized_filter.as_ref()
                && &transcript_key != filter
            {
                continue;
            }
            let transcript_feature = transcript.transcript_feature_id.and_then(|feature_id| {
                features
                    .get(feature_id)
                    .map(|feature| (feature_id, feature))
            });
            let transcript_exons = transcript_feature
                .as_ref()
                .map(|(_, feature)| Self::feature_location_ranges_1based(feature))
                .unwrap_or_default();
            let transcript_label = transcript_feature
                .as_ref()
                .and_then(|(_, feature)| {
                    Self::first_nonempty_feature_qualifier(
                        feature,
                        &[
                            "label",
                            "name",
                            "standard_name",
                            "product",
                            "transcript_id",
                            "gene",
                        ],
                    )
                })
                .unwrap_or_else(|| transcript.transcript_id.clone());
            let is_reverse = transcript_feature
                .as_ref()
                .map(|(_, feature)| feature_is_reverse(feature))
                .unwrap_or_else(|| transcript.strand.trim() == "-");
            let external_ranges_1based =
                Self::external_protein_transcript_coding_ranges_1based(transcript);
            let comparison = if let Some(external_source) = external_source {
                Self::build_transcript_protein_comparison(
                    &transcript.transcript_id,
                    &transcript_label,
                    is_reverse,
                    None,
                    &[],
                    Some(Self::build_external_protein_opinion_summary(
                        external_source,
                        transcript,
                    )),
                )
            } else {
                Self::build_transcript_protein_comparison(
                    &transcript.transcript_id,
                    &transcript_label,
                    is_reverse,
                    None,
                    &[],
                    None,
                )
            };
            let mut domains = transcript
                .feature_projections
                .iter()
                .filter_map(|feature_projection| {
                    let normalized_key =
                        Self::normalized_protein_feature_key(&feature_projection.feature_key);
                    if external_source
                        .map(|external_source| {
                            Self::external_protein_feature_hidden_by_default(
                                external_source.source,
                                &normalized_key,
                            )
                        })
                        .unwrap_or(false)
                        && !include_feature_keys.contains(&normalized_key)
                    {
                        return None;
                    }
                    if (!include_feature_keys.is_empty()
                        && !include_feature_keys.contains(&normalized_key))
                        || exclude_feature_keys.contains(&normalized_key)
                    {
                        return None;
                    }
                    Self::projected_external_protein_feature_domain(feature_projection)
                })
                .collect::<Vec<_>>();
            domains.sort_by(|left, right| {
                left.start_aa
                    .cmp(&right.start_aa)
                    .then(left.end_aa.cmp(&right.end_aa))
                    .then(left.name.cmp(&right.name))
            });

            region_ranges_1based.extend(transcript_exons.iter().copied());
            region_ranges_1based.extend(external_ranges_1based.iter().copied());

            transcript_lanes.push(IsoformArchitectureTranscriptLane {
                isoform_id: transcript.transcript_id.clone(),
                label: transcript_label.clone(),
                transcript_id: Some(transcript.transcript_id.clone()),
                transcript_feature_id: transcript.transcript_feature_id,
                strand: if is_reverse {
                    "-".to_string()
                } else {
                    "+".to_string()
                },
                transcript_exons: Self::range_vec_1based_to_splicing(transcript_exons),
                exons: Self::range_vec_1based_to_splicing(external_ranges_1based.clone()),
                introns: Self::range_vec_1based_to_splicing(
                    Self::build_transcript_introns_from_ranges_1based(&external_ranges_1based),
                ),
                mapped: !transcript.aa_segments.is_empty(),
                transactivation_class: None,
                cds_to_protein_segments: transcript
                    .aa_segments
                    .iter()
                    .map(|segment| IsoformArchitectureCdsAaSegment {
                        genomic_start_1based: segment.genomic_start_1based,
                        genomic_end_1based: segment.genomic_end_1based,
                        aa_start: segment.aa_start,
                        aa_end: segment.aa_end,
                    })
                    .collect(),
                note: Some(
                    "Only an external protein opinion was available; transcript-native CDS translation could not be derived."
                        .to_string(),
                ),
            });
            protein_lanes.push(IsoformArchitectureProteinLane {
                isoform_id: transcript.transcript_id.clone(),
                label: transcript_label,
                transcript_id: Some(transcript.transcript_id.clone()),
                expected_length_aa: comparison
                    .external_opinion
                    .as_ref()
                    .and_then(|opinion| opinion.expected_length_aa),
                reference_start_aa: comparison
                    .external_opinion
                    .as_ref()
                    .and_then(|opinion| opinion.reference_start_aa),
                reference_end_aa: comparison
                    .external_opinion
                    .as_ref()
                    .and_then(|opinion| opinion.reference_end_aa),
                domains,
                transactivation_class: None,
                comparison: Some(comparison),
            });
        }

        if transcript_lanes.is_empty() {
            let descriptor = normalized_filter
                .as_deref()
                .map(|filter| format!(" matching transcript '{filter}'"))
                .unwrap_or_default();
            return Err(EngineError {
                code: ErrorCode::NotFound,
                message: format!(
                    "Sequence '{}' has no transcript/protein expert rows{}",
                    seq_id, descriptor
                ),

                cause_chain: vec![],
            });
        }

        let region_start_1based = region_ranges_1based
            .iter()
            .map(|(start, _)| *start)
            .min()
            .unwrap_or(1);
        let region_end_1based = region_ranges_1based
            .iter()
            .map(|(_, end)| *end)
            .max()
            .unwrap_or_else(|| dna.len().max(1));
        let gene_symbol = external_source
            .and_then(|external_source| external_source.gene_symbol_hint.clone())
            .or_else(|| {
                transcript_lanes.iter().find_map(|lane| {
                    lane.transcript_feature_id
                        .and_then(|feature_id| features.get(feature_id))
                        .and_then(|feature| {
                            Self::first_nonempty_feature_qualifier(
                                feature,
                                &["gene", "gene_id", "locus_tag", "standard_name", "name"],
                            )
                        })
                })
            })
            .or_else(|| {
                features.iter().find_map(|feature| {
                    Self::first_nonempty_feature_qualifier(
                        feature,
                        &["gene", "gene_id", "locus_tag", "standard_name", "name"],
                    )
                })
            })
            .unwrap_or_else(|| seq_id.to_string());
        let panel_id = external_source
            .map(|external_source| external_source.source_id.clone())
            .unwrap_or_else(|| match normalized_filter.as_deref() {
                Some(filter) => format!("protein_compare:{filter}@{seq_id}"),
                None => format!("protein_compare@{seq_id}"),
            });
        let panel_source = external_source
            .map(|external_source| external_source.panel_source_label.clone())
            .or_else(|| {
                Some(
                    "Transcript-native protein derivation (external protein opinions optional)"
                        .to_string(),
                )
            });

        Ok(IsoformArchitectureExpertView {
            seq_id: seq_id.to_string(),
            panel_id,
            gene_symbol,
            transcript_geometry_mode: IsoformTranscriptGeometryMode::Cds.as_str().to_string(),
            panel_source,
            region_start_1based: region_start_1based.max(1),
            region_end_1based: region_end_1based.max(region_start_1based.max(1)),
            instruction: ISOFORM_ARCHITECTURE_EXPERT_INSTRUCTION.to_string(),
            transcript_lanes,
            protein_lanes,
            expression_matrix: None,
            warnings,
        })
    }

    pub(super) fn build_uniprot_projection_expert_view(
        &self,
        seq_id: &str,
        projection_id: &str,
        protein_feature_filter: &ProteinFeatureFilter,
    ) -> Result<IsoformArchitectureExpertView, EngineError> {
        let projection = self.get_uniprot_genome_projection(projection_id)?;
        if projection.seq_id != seq_id {
            return Err(EngineError {
                code: ErrorCode::InvalidInput,
                message: format!(
                    "UniProt projection '{}' belongs to '{}' rather than '{}'",
                    projection_id, projection.seq_id, seq_id
                ),

                cause_chain: vec![],
            });
        }
        let entry = self.get_uniprot_entry(&projection.entry_id)?;
        let provider = ExternalProteinOpinionProvider::UniprotProjection {
            projection: &projection,
            entry: &entry,
        };
        self.build_optional_external_protein_expert_view(
            seq_id,
            provider.transcript_id_filter(),
            Some(&provider),
            protein_feature_filter,
        )
    }

    pub(super) fn upsert_uniprot_projection(
        &mut self,
        projection: UniprotGenomeProjection,
    ) -> Result<(), EngineError> {
        let mut store = self.read_uniprot_projection_store();
        store
            .projections
            .insert(projection.projection_id.clone(), projection);
        self.write_uniprot_projection_store(store)
    }

    fn trim_isoform_panel_optional_text(value: &mut Option<String>) {
        *value = value
            .take()
            .map(|entry| entry.trim().to_string())
            .filter(|entry| !entry.is_empty());
    }

    fn normalize_isoform_panel_string_vec(values: &mut Vec<String>) {
        let mut out: Vec<String> = Vec::with_capacity(values.len());
        let mut seen: BTreeSet<String> = BTreeSet::new();
        for entry in values.iter() {
            let normalized = entry.trim().to_string();
            if normalized.is_empty() {
                continue;
            }
            let key = normalized.to_ascii_uppercase();
            if seen.insert(key) {
                out.push(normalized);
            }
        }
        *values = out;
    }

    pub(super) fn load_isoform_panel_resource(
        path: &str,
        panel_id_override: Option<&str>,
    ) -> Result<IsoformPanelResource, EngineError> {
        let text = std::fs::read_to_string(path).map_err(|e| EngineError {
            code: ErrorCode::Io,
            message: format!("Could not read isoform panel file '{path}': {e}"),

            cause_chain: vec![],
        })?;
        let mut resource =
            serde_json::from_str::<IsoformPanelResource>(&text).map_err(|e| EngineError {
                code: ErrorCode::InvalidInput,
                message: format!("Could not parse isoform panel JSON in '{path}': {e}"),

                cause_chain: vec![],
            })?;
        if resource.schema.trim().is_empty() {
            resource.schema = ISOFORM_PANEL_RESOURCE_SCHEMA.to_string();
        }
        if resource.schema != ISOFORM_PANEL_RESOURCE_SCHEMA {
            return Err(EngineError {
                code: ErrorCode::InvalidInput,
                message: format!(
                    "Unsupported isoform-panel schema '{}' in '{}'; expected '{}'",
                    resource.schema, path, ISOFORM_PANEL_RESOURCE_SCHEMA
                ),

                cause_chain: vec![],
            });
        }
        if let Some(override_id) = panel_id_override.map(str::trim).filter(|v| !v.is_empty()) {
            resource.panel_id = override_id.to_string();
        }
        resource.panel_id = resource.panel_id.trim().to_string();
        if resource.panel_id.is_empty() {
            return Err(EngineError {
                code: ErrorCode::InvalidInput,
                message: format!("Isoform panel file '{}' has empty panel_id", path),

                cause_chain: vec![],
            });
        }
        resource.gene_symbol = resource.gene_symbol.trim().to_string();
        if resource.gene_symbol.is_empty() {
            return Err(EngineError {
                code: ErrorCode::InvalidInput,
                message: format!("Isoform panel file '{}' has empty gene_symbol", path),

                cause_chain: vec![],
            });
        }
        Self::normalize_isoform_panel_curation(&mut resource.curation);
        if resource.isoforms.is_empty() {
            return Err(EngineError {
                code: ErrorCode::InvalidInput,
                message: format!("Isoform panel file '{}' has no isoforms", path),

                cause_chain: vec![],
            });
        }
        Self::trim_isoform_panel_optional_text(&mut resource.assembly);
        Self::trim_isoform_panel_optional_text(&mut resource.source);
        Self::trim_isoform_panel_optional_text(&mut resource.notes);
        for evidence in &mut resource.evidence {
            evidence.evidence_id = evidence.evidence_id.trim().to_string();
            evidence.source_type = evidence.source_type.trim().to_string();
            evidence.accession = evidence.accession.trim().to_string();
            Self::trim_isoform_panel_optional_text(&mut evidence.version);
            Self::trim_isoform_panel_optional_text(&mut evidence.label);
            Self::trim_isoform_panel_optional_text(&mut evidence.description);
            Self::trim_isoform_panel_optional_text(&mut evidence.url);
            Self::trim_isoform_panel_optional_text(&mut evidence.sequence_path);
            Self::trim_isoform_panel_optional_text(&mut evidence.sequence_sha256);
            Self::trim_isoform_panel_optional_text(&mut evidence.retrieved_on);
        }
        for evaluation in &mut resource.evaluations {
            evaluation.evaluation_id = evaluation.evaluation_id.trim().to_string();
            evaluation.status = evaluation.status.trim().to_string();
            evaluation.summary = evaluation.summary.trim().to_string();
            Self::trim_isoform_panel_optional_text(&mut evaluation.title);
            Self::trim_isoform_panel_optional_text(&mut evaluation.created_on);
            Self::trim_isoform_panel_optional_text(&mut evaluation.method);
            Self::normalize_isoform_panel_string_vec(&mut evaluation.source_evidence_ids);
            Self::normalize_isoform_panel_string_vec(&mut evaluation.isoform_ids);
            for row in &mut evaluation.rows {
                Self::trim_isoform_panel_optional_text(&mut row.isoform_id);
                Self::trim_isoform_panel_optional_text(&mut row.evidence_id);
                Self::trim_isoform_panel_optional_text(&mut row.compared_to);
                row.status = row.status.trim().to_string();
                row.summary = row.summary.trim().to_string();
                for metric in &mut row.metrics {
                    metric.key = metric.key.trim().to_string();
                    metric.value = metric.value.trim().to_string();
                }
                row.metrics
                    .retain(|metric| !metric.key.is_empty() || !metric.value.is_empty());
            }
        }
        for (idx, isoform) in resource.isoforms.iter_mut().enumerate() {
            isoform.isoform_id = isoform.isoform_id.trim().to_string();
            if isoform.isoform_id.is_empty() {
                return Err(EngineError {
                    code: ErrorCode::InvalidInput,
                    message: format!(
                        "Isoform panel '{}' contains isoform with empty isoform_id at row {}",
                        resource.panel_id,
                        idx + 1
                    ),

                    cause_chain: vec![],
                });
            }
            isoform.label = isoform
                .label
                .take()
                .map(|v| v.trim().to_string())
                .filter(|v| !v.is_empty());
            let mut transcript_ids: Vec<String> = vec![];
            let mut seen_transcripts: BTreeSet<String> = BTreeSet::new();
            for entry in &isoform.transcript_ids {
                let normalized = entry.trim().to_string();
                if normalized.is_empty() {
                    continue;
                }
                let key = normalized.to_ascii_uppercase();
                if seen_transcripts.insert(key) {
                    transcript_ids.push(normalized);
                }
            }
            isoform.transcript_ids = transcript_ids;
            Self::trim_isoform_panel_optional_text(&mut isoform.annotation_transcript_id);
            Self::trim_isoform_panel_optional_text(&mut isoform.transcript_strand);
            Self::trim_isoform_panel_optional_text(&mut isoform.transcript_biotype);
            Self::trim_isoform_panel_optional_text(&mut isoform.annotation_translation_id);
            Self::trim_isoform_panel_optional_text(&mut isoform.coding_start_status);
            Self::trim_isoform_panel_optional_text(&mut isoform.coding_completeness_status);
            Self::trim_isoform_panel_optional_text(&mut isoform.annotation_provenance);
            for range in isoform
                .exon_ranges_genomic_1based
                .iter_mut()
                .chain(isoform.cds_ranges_genomic_1based.iter_mut())
            {
                Self::trim_isoform_panel_optional_text(&mut range.exon_id);
                if range.start_1based == 0 || range.end_1based < range.start_1based {
                    return Err(EngineError {
                        code: ErrorCode::InvalidInput,
                        message: format!(
                            "Isoform panel '{}' has invalid annotation range for isoform '{}': {}..{}",
                            resource.panel_id,
                            isoform.isoform_id,
                            range.start_1based,
                            range.end_1based
                        ),
                        cause_chain: vec![],
                    });
                }
            }
            Self::normalize_isoform_panel_curation(&mut isoform.curation);
            for (domain_idx, domain) in isoform.domains.iter_mut().enumerate() {
                domain.name = domain.name.trim().to_string();
                if domain.name.is_empty() {
                    domain.name = format!("domain_{}", domain_idx + 1);
                }
                if domain.start_aa == 0 || domain.end_aa == 0 || domain.end_aa < domain.start_aa {
                    return Err(EngineError {
                        code: ErrorCode::InvalidInput,
                        message: format!(
                            "Isoform panel '{}' has invalid domain range for isoform '{}' domain '{}': {}..{}",
                            resource.panel_id,
                            isoform.isoform_id,
                            domain.name,
                            domain.start_aa,
                            domain.end_aa
                        ),

                        cause_chain: vec![],
                    });
                }
                domain.color_hex = domain
                    .color_hex
                    .take()
                    .map(|v| v.trim().to_string())
                    .filter(|v| !v.is_empty());
            }
            isoform.domains.sort_by(|left, right| {
                left.start_aa
                    .cmp(&right.start_aa)
                    .then(left.end_aa.cmp(&right.end_aa))
            });
        }
        Ok(resource)
    }

    fn normalize_isoform_panel_curation(curation: &mut Option<IsoformPanelCurationInfo>) {
        let Some(info) = curation.as_mut() else {
            return;
        };
        info.source_kind = info
            .source_kind
            .take()
            .map(|v| v.trim().to_ascii_lowercase())
            .filter(|v| !v.is_empty());
        info.source_label = info
            .source_label
            .take()
            .map(|v| v.trim().to_string())
            .filter(|v| !v.is_empty());
        info.public_database_status = info
            .public_database_status
            .take()
            .map(|v| v.trim().to_string())
            .filter(|v| !v.is_empty());
        Self::normalize_isoform_panel_curation_list(&mut info.evidence);
        Self::normalize_isoform_panel_curation_list(&mut info.validation_tags);
        Self::normalize_isoform_panel_curation_list(&mut info.notes);
        if info.source_kind.is_none()
            && info.source_label.is_none()
            && info.evidence.is_empty()
            && info.validation_tags.is_empty()
            && info.public_database_status.is_none()
            && info.notes.is_empty()
        {
            *curation = None;
        }
    }

    fn normalize_isoform_panel_curation_list(values: &mut Vec<String>) {
        let mut seen: BTreeSet<String> = BTreeSet::new();
        let mut out: Vec<String> = vec![];
        for value in values.drain(..) {
            let trimmed = value.trim();
            if trimmed.is_empty() {
                continue;
            }
            let key = trimmed.to_ascii_lowercase();
            if seen.insert(key) {
                out.push(trimmed.to_string());
            }
        }
        *values = out;
    }

    pub(super) fn isoform_validation_issue(
        code: &str,
        message: String,
        isoform_id: Option<&str>,
        transcript_probe: Option<&str>,
        domain_name: Option<&str>,
    ) -> IsoformPanelValidationIssue {
        IsoformPanelValidationIssue {
            severity: "warning".to_string(),
            code: code.to_string(),
            message,
            isoform_id: isoform_id.map(|v| v.to_string()),
            transcript_probe: transcript_probe.map(|v| v.to_string()),
            domain_name: domain_name.map(|v| v.to_string()),
        }
    }

    fn validate_isoform_panel_curation(
        curation: Option<&IsoformPanelCurationInfo>,
        issues: &mut Vec<IsoformPanelValidationIssue>,
        isoform_id: Option<&str>,
    ) {
        let Some(info) = curation else {
            return;
        };
        let Some(source_kind) = info.source_kind.as_deref() else {
            return;
        };
        match source_kind {
            "public_database" | "lab_curated" | "literature_curated" | "vendor_curated"
            | "mixed" => {}
            other => issues.push(Self::isoform_validation_issue(
                "unknown_curation_source_kind",
                format!(
                    "Curation source kind '{}' is not one of public_database, lab_curated, literature_curated, vendor_curated, mixed",
                    other
                ),
                isoform_id,
                None,
                None,
            )),
        }
    }

    pub fn validate_isoform_panel_resource(
        path: &str,
        panel_id_override: Option<&str>,
    ) -> Result<IsoformPanelValidationReport, EngineError> {
        let resource = Self::load_isoform_panel_resource(path, panel_id_override)?;
        let color_hex_re = Regex::new(r"^#[0-9A-Fa-f]{6}$").map_err(|e| EngineError {
            code: ErrorCode::Internal,
            message: format!("Could not compile isoform color-hex regex: {e}"),

            cause_chain: vec![],
        })?;

        let mut issues: Vec<IsoformPanelValidationIssue> = vec![];
        let mut isoforms: Vec<IsoformPanelValidationIsoformSummary> = vec![];
        let mut transcript_probe_count = 0usize;
        let mut unique_transcript_probes: BTreeSet<String> = BTreeSet::new();
        let mut domain_count = 0usize;
        let curation_source_kind = resource
            .curation
            .as_ref()
            .and_then(|info| info.source_kind.clone());
        let mut curated_isoform_count = 0usize;
        let mut isoform_id_buckets: HashMap<String, Vec<String>> = HashMap::new();
        let mut transcript_probe_buckets: HashMap<String, BTreeSet<String>> = HashMap::new();
        let known_isoform_ids: BTreeSet<String> = resource
            .isoforms
            .iter()
            .map(|isoform| isoform.isoform_id.to_ascii_uppercase())
            .collect();
        let mut known_evidence_ids: BTreeSet<String> = BTreeSet::new();
        let mut evidence_id_buckets: HashMap<String, Vec<String>> = HashMap::new();
        let evidence_count = resource.evidence.len();
        let evaluation_count = resource.evaluations.len();
        let evaluation_row_count = resource
            .evaluations
            .iter()
            .map(|evaluation| evaluation.rows.len())
            .sum::<usize>();

        for evidence in &resource.evidence {
            let evidence_key = evidence.evidence_id.to_ascii_uppercase();
            if evidence.evidence_id.is_empty() {
                issues.push(Self::isoform_validation_issue(
                    "missing_evidence_id",
                    format!(
                        "Panel '{}' contains evidence with empty evidence_id",
                        resource.panel_id
                    ),
                    None,
                    None,
                    None,
                ));
            } else {
                known_evidence_ids.insert(evidence_key.clone());
                evidence_id_buckets
                    .entry(evidence_key)
                    .or_default()
                    .push(evidence.evidence_id.clone());
            }
            if evidence.source_type.is_empty() {
                issues.push(Self::isoform_validation_issue(
                    "missing_evidence_source_type",
                    format!("Evidence '{}' has empty source_type", evidence.evidence_id),
                    None,
                    None,
                    None,
                ));
            }
            if evidence.accession.is_empty() {
                issues.push(Self::isoform_validation_issue(
                    "missing_evidence_accession",
                    format!("Evidence '{}' has empty accession", evidence.evidence_id),
                    None,
                    None,
                    None,
                ));
            }
            if matches!(evidence.sequence_length_bp, Some(0)) {
                issues.push(Self::isoform_validation_issue(
                    "invalid_evidence_sequence_length",
                    format!(
                        "Evidence '{}' has sequence_length_bp=0",
                        evidence.evidence_id
                    ),
                    None,
                    None,
                    None,
                ));
            }
            if let (Some(start), Some(end)) = (evidence.cds_start_1based, evidence.cds_end_1based)
                && (start == 0 || end < start)
            {
                issues.push(Self::isoform_validation_issue(
                    "invalid_evidence_cds_range",
                    format!(
                        "Evidence '{}' has invalid CDS range {}..{}",
                        evidence.evidence_id, start, end
                    ),
                    None,
                    None,
                    None,
                ));
            }
        }

        for evidence_ids in evidence_id_buckets.values() {
            if evidence_ids.len() < 2 {
                continue;
            }
            let mut ids = evidence_ids.clone();
            ids.sort();
            ids.dedup();
            issues.push(Self::isoform_validation_issue(
                "duplicate_evidence_id",
                format!(
                    "Panel '{}' contains duplicate evidence_id entries: {}",
                    resource.panel_id,
                    ids.join(", ")
                ),
                None,
                None,
                None,
            ));
        }

        for evaluation in &resource.evaluations {
            if evaluation.evaluation_id.is_empty() {
                issues.push(Self::isoform_validation_issue(
                    "missing_evaluation_id",
                    format!(
                        "Panel '{}' contains evaluation with empty evaluation_id",
                        resource.panel_id
                    ),
                    None,
                    None,
                    None,
                ));
            }
            if evaluation.status.is_empty() {
                issues.push(Self::isoform_validation_issue(
                    "missing_evaluation_status",
                    format!("Evaluation '{}' has empty status", evaluation.evaluation_id),
                    None,
                    None,
                    None,
                ));
            }
            for evidence_id in &evaluation.source_evidence_ids {
                if !known_evidence_ids.contains(&evidence_id.to_ascii_uppercase()) {
                    issues.push(Self::isoform_validation_issue(
                        "unknown_evaluation_evidence",
                        format!(
                            "Evaluation '{}' references unknown evidence '{}'",
                            evaluation.evaluation_id, evidence_id
                        ),
                        None,
                        None,
                        None,
                    ));
                }
            }
            for isoform_id in &evaluation.isoform_ids {
                if !known_isoform_ids.contains(&isoform_id.to_ascii_uppercase()) {
                    issues.push(Self::isoform_validation_issue(
                        "unknown_evaluation_isoform",
                        format!(
                            "Evaluation '{}' references unknown isoform '{}'",
                            evaluation.evaluation_id, isoform_id
                        ),
                        Some(isoform_id),
                        None,
                        None,
                    ));
                }
            }
            for row in &evaluation.rows {
                if row.status.is_empty() {
                    issues.push(Self::isoform_validation_issue(
                        "missing_evaluation_row_status",
                        format!(
                            "Evaluation '{}' contains a row with empty status",
                            evaluation.evaluation_id
                        ),
                        row.isoform_id.as_deref(),
                        None,
                        None,
                    ));
                }
                if let Some(isoform_id) = row.isoform_id.as_deref()
                    && !known_isoform_ids.contains(&isoform_id.to_ascii_uppercase())
                {
                    issues.push(Self::isoform_validation_issue(
                        "unknown_evaluation_row_isoform",
                        format!(
                            "Evaluation '{}' row references unknown isoform '{}'",
                            evaluation.evaluation_id, isoform_id
                        ),
                        Some(isoform_id),
                        None,
                        None,
                    ));
                }
                if let Some(evidence_id) = row.evidence_id.as_deref()
                    && !known_evidence_ids.contains(&evidence_id.to_ascii_uppercase())
                {
                    issues.push(Self::isoform_validation_issue(
                        "unknown_evaluation_row_evidence",
                        format!(
                            "Evaluation '{}' row references unknown evidence '{}'",
                            evaluation.evaluation_id, evidence_id
                        ),
                        row.isoform_id.as_deref(),
                        None,
                        None,
                    ));
                }
            }
        }

        Self::validate_isoform_panel_curation(resource.curation.as_ref(), &mut issues, None);
        for isoform in &resource.isoforms {
            let isoform_key = isoform.isoform_id.to_ascii_uppercase();
            isoform_id_buckets
                .entry(isoform_key)
                .or_default()
                .push(isoform.isoform_id.clone());
            if isoform.curation.is_some() {
                curated_isoform_count += 1;
            }
            Self::validate_isoform_panel_curation(
                isoform.curation.as_ref(),
                &mut issues,
                Some(&isoform.isoform_id),
            );

            if isoform.transcript_ids.is_empty() {
                issues.push(Self::isoform_validation_issue(
                    "missing_transcript_probe",
                    format!(
                        "Isoform '{}' has no transcript probes; mapping can only rely on label heuristics",
                        isoform.isoform_id
                    ),
                    Some(&isoform.isoform_id),
                    None,
                    None,
                ));
            }
            for transcript_probe in &isoform.transcript_ids {
                let normalized = Self::normalize_transcript_probe(transcript_probe);
                if normalized.is_empty() {
                    continue;
                }
                transcript_probe_count += 1;
                unique_transcript_probes.insert(normalized.clone());
                transcript_probe_buckets
                    .entry(normalized)
                    .or_default()
                    .insert(isoform.isoform_id.clone());
            }

            if isoform.domains.is_empty() {
                issues.push(Self::isoform_validation_issue(
                    "missing_domains",
                    format!(
                        "Isoform '{}' has no domains; protein lane may render without functional landmarks",
                        isoform.isoform_id
                    ),
                    Some(&isoform.isoform_id),
                    None,
                    None,
                ));
            }

            domain_count += isoform.domains.len();
            let mut sorted_domains = isoform.domains.clone();
            sorted_domains.sort_by(|left, right| {
                left.start_aa
                    .cmp(&right.start_aa)
                    .then(left.end_aa.cmp(&right.end_aa))
                    .then(left.name.cmp(&right.name))
            });

            for domain in &sorted_domains {
                if let Some(color_hex) = domain.color_hex.as_deref()
                    && !color_hex_re.is_match(color_hex)
                {
                    issues.push(Self::isoform_validation_issue(
                        "invalid_color_hex",
                        format!(
                            "Isoform '{}' domain '{}' uses non-hex color '{}'; expected '#RRGGBB'",
                            isoform.isoform_id, domain.name, color_hex
                        ),
                        Some(&isoform.isoform_id),
                        None,
                        Some(&domain.name),
                    ));
                }
            }

            for pair in sorted_domains.windows(2) {
                if pair[1].start_aa <= pair[0].end_aa {
                    issues.push(Self::isoform_validation_issue(
                        "overlapping_domains",
                        format!(
                            "Isoform '{}' has overlapping domains '{}' ({}..{}) and '{}' ({}..{})",
                            isoform.isoform_id,
                            pair[0].name,
                            pair[0].start_aa,
                            pair[0].end_aa,
                            pair[1].name,
                            pair[1].start_aa,
                            pair[1].end_aa
                        ),
                        Some(&isoform.isoform_id),
                        None,
                        Some(&pair[1].name),
                    ));
                }
            }

            let max_domain_end_aa = sorted_domains.iter().map(|domain| domain.end_aa).max();
            if let (Some(reference_start), Some(reference_end)) =
                (isoform.reference_start_aa, isoform.reference_end_aa)
                && reference_end < reference_start
            {
                issues.push(Self::isoform_validation_issue(
                    "invalid_reference_range",
                    format!(
                        "Isoform '{}' reference range is invalid (start={} > end={})",
                        isoform.isoform_id, reference_start, reference_end
                    ),
                    Some(&isoform.isoform_id),
                    None,
                    None,
                ));
            }
            if let Some(reference_end) = isoform.reference_end_aa {
                if let Some(max_domain_end) = max_domain_end_aa
                    && reference_end < max_domain_end
                {
                    issues.push(Self::isoform_validation_issue(
                        "reference_end_below_domain_end",
                        format!(
                            "Isoform '{}' reference_end_aa={} is smaller than max domain end {}",
                            isoform.isoform_id, reference_end, max_domain_end
                        ),
                        Some(&isoform.isoform_id),
                        None,
                        None,
                    ));
                }
            } else if let (Some(expected), Some(max_domain_end)) =
                (isoform.expected_length_aa, max_domain_end_aa)
                && expected < max_domain_end
            {
                issues.push(Self::isoform_validation_issue(
                    "expected_length_below_domain_end",
                    format!(
                        "Isoform '{}' expected_length_aa={} is smaller than max domain end {}",
                        isoform.isoform_id, expected, max_domain_end
                    ),
                    Some(&isoform.isoform_id),
                    None,
                    None,
                ));
            }

            isoforms.push(IsoformPanelValidationIsoformSummary {
                isoform_id: isoform.isoform_id.clone(),
                label: isoform
                    .label
                    .as_deref()
                    .map(str::trim)
                    .filter(|v| !v.is_empty())
                    .unwrap_or(isoform.isoform_id.as_str())
                    .to_string(),
                transcript_probe_count: isoform.transcript_ids.len(),
                domain_count: isoform.domains.len(),
                expected_length_aa: isoform.expected_length_aa,
                max_domain_end_aa,
                curation_source_kind: isoform
                    .curation
                    .as_ref()
                    .and_then(|info| info.source_kind.clone()),
                validation_tags: isoform
                    .curation
                    .as_ref()
                    .map(|info| info.validation_tags.clone())
                    .unwrap_or_default(),
            });
        }

        for isoform_ids in isoform_id_buckets.values() {
            if isoform_ids.len() < 2 {
                continue;
            }
            let mut ids = isoform_ids.clone();
            ids.sort();
            ids.dedup();
            issues.push(Self::isoform_validation_issue(
                "duplicate_isoform_id",
                format!(
                    "Panel '{}' contains duplicate isoform_id entries: {}",
                    resource.panel_id,
                    ids.join(", ")
                ),
                ids.first().map(String::as_str),
                None,
                None,
            ));
        }

        for (normalized_probe, isoform_ids) in &transcript_probe_buckets {
            if isoform_ids.len() < 2 {
                continue;
            }
            let ids = isoform_ids.iter().cloned().collect::<Vec<_>>();
            issues.push(Self::isoform_validation_issue(
                "shared_transcript_probe",
                format!(
                    "Transcript probe '{}' is shared by multiple isoforms: {}",
                    normalized_probe,
                    ids.join(", ")
                ),
                ids.first().map(String::as_str),
                Some(normalized_probe.as_str()),
                None,
            ));
        }

        issues.sort_by(|left, right| {
            left.code
                .cmp(&right.code)
                .then(left.isoform_id.cmp(&right.isoform_id))
                .then(left.transcript_probe.cmp(&right.transcript_probe))
                .then(left.domain_name.cmp(&right.domain_name))
                .then(left.message.cmp(&right.message))
        });

        let issue_count = issues.len();
        let status = if issue_count == 0 {
            "ok".to_string()
        } else {
            "warning".to_string()
        };

        Ok(IsoformPanelValidationReport {
            schema: ISOFORM_PANEL_VALIDATION_REPORT_SCHEMA.to_string(),
            path: path.to_string(),
            panel_id: resource.panel_id,
            gene_symbol: resource.gene_symbol,
            assembly: resource.assembly,
            isoform_count: isoforms.len(),
            transcript_probe_count,
            unique_transcript_probe_count: unique_transcript_probes.len(),
            domain_count,
            curation_source_kind,
            curated_isoform_count,
            evidence_count,
            evaluation_count,
            evaluation_row_count,
            issue_count,
            status,
            isoforms,
            issues,
        })
    }

    pub(super) fn build_isoform_architecture_expert_view_from_resource(
        &self,
        seq_id: &str,
        panel_id: &str,
        resource: &IsoformPanelResource,
        strict: bool,
    ) -> Result<IsoformArchitectureExpertView, EngineError> {
        let dna = self
            .state
            .sequences
            .get(seq_id)
            .ok_or_else(|| EngineError {
                code: ErrorCode::NotFound,
                message: format!("Sequence '{seq_id}' not found"),

                cause_chain: vec![],
            })?;
        let features = dna.features();

        #[derive(Clone)]
        struct TranscriptProjection {
            feature_id: usize,
            transcript_id: String,
            is_reverse: bool,
            full_exon_ranges: Vec<(usize, usize)>,
            geometry_ranges: Vec<(usize, usize)>,
            cds_ranges: Vec<(usize, usize)>,
            intron_ranges: Vec<(usize, usize)>,
            used_cds_geometry: bool,
        }

        let mut projections: Vec<TranscriptProjection> = vec![];
        let mut projection_key_index: HashMap<String, Vec<usize>> = HashMap::new();
        let use_cds_geometry =
            resource.transcript_geometry_mode == IsoformTranscriptGeometryMode::Cds;

        let gene_probe = resource.gene_symbol.trim().to_ascii_uppercase();
        let mut has_gene_probe_match = gene_probe.is_empty();
        for (feature_id, feature) in features.iter().enumerate() {
            if !has_gene_probe_match
                && let Some(gene_name) = Self::first_nonempty_feature_qualifier(
                    feature,
                    &[
                        "gene",
                        "gene_id",
                        "locus_tag",
                        "standard_name",
                        "name",
                        "product",
                    ],
                )
            {
                has_gene_probe_match = gene_name.to_ascii_uppercase().contains(&gene_probe);
            }

            if !Self::is_mrna_feature(feature) {
                continue;
            }

            let mut exon_ranges = vec![];
            collect_location_ranges_usize(&feature.location, &mut exon_ranges);
            if exon_ranges.is_empty() {
                let (from, to) = feature.location.find_bounds().map_err(|e| EngineError {
                    code: ErrorCode::InvalidInput,
                    message: format!("Could not parse transcript range: {e}"),

                    cause_chain: vec![],
                })?;
                if from >= 0 && to >= 0 {
                    exon_ranges.push((from as usize, to as usize));
                }
            }
            exon_ranges.sort_unstable_by(|a, b| a.0.cmp(&b.0).then(a.1.cmp(&b.1)));
            exon_ranges.retain(|(start, end)| end > start);
            if exon_ranges.is_empty() {
                continue;
            }
            let cds_ranges = Self::feature_qualifier_ranges_0based(feature, "cds_ranges_1based");
            let full_exon_ranges = exon_ranges.clone();
            let (geometry_ranges, used_cds_geometry) = if use_cds_geometry && !cds_ranges.is_empty()
            {
                (cds_ranges.clone(), true)
            } else {
                (exon_ranges, false)
            };
            let mut intron_ranges = vec![];
            for pair in geometry_ranges.windows(2) {
                if pair[1].0 > pair[0].1 {
                    intron_ranges.push((pair[0].1, pair[1].0));
                }
            }
            let projection_idx = projections.len();
            let transcript_id = Self::feature_transcript_id(feature, feature_id);
            projections.push(TranscriptProjection {
                feature_id,
                transcript_id: transcript_id.clone(),
                is_reverse: feature_is_reverse(feature),
                full_exon_ranges,
                geometry_ranges,
                cds_ranges,
                intron_ranges,
                used_cds_geometry,
            });
            for key in Self::feature_transcript_match_keys(feature, feature_id) {
                projection_key_index
                    .entry(key)
                    .or_default()
                    .push(projection_idx);
            }
        }

        let mut warnings: Vec<String> = vec![];
        if projections.is_empty() {
            let message = format!(
                "No mRNA/transcript features available in sequence '{}' for isoform panel '{}'",
                seq_id, panel_id
            );
            if strict {
                return Err(EngineError {
                    code: ErrorCode::NotFound,
                    message,

                    cause_chain: vec![],
                });
            }
            warnings.push(message);
        }

        if !has_gene_probe_match {
            let message = format!(
                "No feature-gene qualifier in '{}' matched panel gene_symbol '{}'",
                seq_id, resource.gene_symbol
            );
            if strict {
                return Err(EngineError {
                    code: ErrorCode::InvalidInput,
                    message,

                    cause_chain: vec![],
                });
            }
            warnings.push(message);
        }

        let mut mapped_ranges: Vec<(usize, usize)> = vec![];
        let mut transcript_lanes: Vec<IsoformArchitectureTranscriptLane> = vec![];
        let mut protein_lanes: Vec<IsoformArchitectureProteinLane> = vec![];

        for isoform in &resource.isoforms {
            let label = isoform
                .label
                .as_deref()
                .map(str::trim)
                .filter(|v| !v.is_empty())
                .unwrap_or(isoform.isoform_id.as_str())
                .to_string();
            let probes: Vec<String> = isoform
                .transcript_ids
                .iter()
                .map(|entry| Self::normalize_transcript_probe(entry))
                .filter(|entry| !entry.is_empty())
                .collect();
            let mut matched_projection: Option<&TranscriptProjection> = None;
            for probe in &probes {
                if let Some(indices) = projection_key_index.get(probe)
                    && let Some(first) = indices.first()
                {
                    matched_projection = projections.get(*first);
                    if matched_projection.is_some() {
                        break;
                    }
                }
            }

            let (
                mapped,
                transcript_id,
                transcript_feature_id,
                strand,
                transcript_exons,
                exons,
                introns,
                note,
                cds_to_protein_segments,
            ) = if let Some(projection) = matched_projection {
                mapped_ranges.extend(projection.geometry_ranges.iter().copied());
                let geometry_note = (use_cds_geometry && !projection.used_cds_geometry)
                    .then_some("CDS geometry unavailable; fell back to exon geometry".to_string());
                let cds_to_protein_segments = Self::cds_ranges_to_reference_aa_segments(
                    projection.cds_ranges.clone(),
                    projection.is_reverse,
                    isoform.reference_start_aa,
                );
                (
                    true,
                    Some(projection.transcript_id.clone()),
                    Some(projection.feature_id),
                    if projection.is_reverse {
                        "-".to_string()
                    } else {
                        "+".to_string()
                    },
                    Self::range_vec_to_splicing(projection.full_exon_ranges.clone()),
                    Self::range_vec_to_splicing(projection.geometry_ranges.clone()),
                    Self::range_vec_to_splicing(projection.intron_ranges.clone()),
                    geometry_note,
                    cds_to_protein_segments,
                )
            } else {
                let probe_text = if isoform.transcript_ids.is_empty() {
                    "(none)".to_string()
                } else {
                    isoform.transcript_ids.join(", ")
                };
                let message = format!(
                    "Isoform '{}' has no mapped transcript in '{}' (probes: {})",
                    isoform.isoform_id, seq_id, probe_text
                );
                if strict {
                    return Err(EngineError {
                        code: ErrorCode::NotFound,
                        message,

                        cause_chain: vec![],
                    });
                }
                warnings.push(message.clone());
                (
                    false,
                    isoform.transcript_ids.first().cloned(),
                    None,
                    "?".to_string(),
                    vec![],
                    vec![],
                    vec![],
                    Some("No transcript mapping found".to_string()),
                    vec![],
                )
            };

            transcript_lanes.push(IsoformArchitectureTranscriptLane {
                isoform_id: isoform.isoform_id.clone(),
                label: label.clone(),
                transcript_id: transcript_id.clone(),
                transcript_feature_id,
                strand,
                transcript_exons,
                exons,
                introns,
                mapped,
                transactivation_class: isoform.transactivation_class.clone(),
                cds_to_protein_segments,
                note,
            });

            let mut domains = isoform
                .domains
                .iter()
                .map(|domain| IsoformArchitectureProteinDomain {
                    name: domain.name.clone(),
                    start_aa: domain.start_aa,
                    end_aa: domain.end_aa,
                    color_hex: domain.color_hex.clone(),
                })
                .collect::<Vec<_>>();
            domains.sort_by(|left, right| {
                left.start_aa
                    .cmp(&right.start_aa)
                    .then(left.end_aa.cmp(&right.end_aa))
            });
            let expected_length_aa = isoform.expected_length_aa.or_else(|| {
                domains
                    .iter()
                    .map(|domain| domain.end_aa)
                    .max()
                    .filter(|max_end| *max_end > 0)
            });
            protein_lanes.push(IsoformArchitectureProteinLane {
                isoform_id: isoform.isoform_id.clone(),
                label,
                transcript_id,
                expected_length_aa,
                reference_start_aa: isoform.reference_start_aa,
                reference_end_aa: isoform.reference_end_aa,
                domains,
                transactivation_class: isoform.transactivation_class.clone(),
                comparison: None,
            });
        }

        let (region_start_1based, region_end_1based) = if mapped_ranges.is_empty() {
            (1, dna.len().max(1))
        } else {
            let start0 = mapped_ranges
                .iter()
                .map(|(start, _)| *start)
                .min()
                .unwrap_or(0);
            let end0 = mapped_ranges
                .iter()
                .map(|(_, end)| *end)
                .max()
                .unwrap_or(start0 + 1);
            (start0 + 1, end0.max(start0 + 1))
        };

        Ok(IsoformArchitectureExpertView {
            seq_id: seq_id.to_string(),
            panel_id: panel_id.to_string(),
            gene_symbol: resource.gene_symbol.clone(),
            transcript_geometry_mode: resource.transcript_geometry_mode.as_str().to_string(),
            panel_source: resource.source.clone(),
            region_start_1based,
            region_end_1based,
            instruction: ISOFORM_ARCHITECTURE_EXPERT_INSTRUCTION.to_string(),
            transcript_lanes,
            protein_lanes,
            expression_matrix: None,
            warnings,
        })
    }

    fn isoform_expression_required_column(
        headers: &csv::StringRecord,
        name: &str,
    ) -> Result<usize, EngineError> {
        headers
            .iter()
            .position(|header| header.trim().trim_start_matches('\u{feff}') == name)
            .ok_or_else(|| EngineError {
                code: ErrorCode::InvalidInput,
                message: format!("Expression TSV is missing required '{name}' column"),

                cause_chain: vec![],
            })
    }

    fn load_isoform_expression_matrix_tsv(
        &self,
        path: &str,
        view: &IsoformArchitectureExpertView,
    ) -> Result<IsoformExpressionMatrix, EngineError> {
        let mut reader = csv::ReaderBuilder::new()
            .delimiter(b'\t')
            .trim(csv::Trim::All)
            .from_path(path)
            .map_err(|e| EngineError {
                code: ErrorCode::Io,
                message: format!("Could not open isoform expression TSV '{path}': {e}"),

                cause_chain: vec![],
            })?;
        let headers = reader.headers().map_err(|e| EngineError {
            code: ErrorCode::InvalidInput,
            message: format!("Could not read isoform expression TSV header from '{path}': {e}"),

            cause_chain: vec![],
        })?;
        let isoform_idx = Self::isoform_expression_required_column(headers, "isoform_id")?;
        let sample_idx = Self::isoform_expression_required_column(headers, "sample_label")?;
        let value_idx = Self::isoform_expression_required_column(headers, "value")?;
        let known_isoforms: BTreeSet<String> = view
            .transcript_lanes
            .iter()
            .map(|lane| lane.isoform_id.clone())
            .collect();
        let mut seen_pairs: BTreeSet<(String, String)> = BTreeSet::new();
        let mut sample_labels: Vec<String> = vec![];
        let mut sample_seen: BTreeSet<String> = BTreeSet::new();
        let mut values_by_isoform: BTreeMap<String, BTreeMap<String, f64>> = BTreeMap::new();
        let mut unknown_isoforms: BTreeSet<String> = BTreeSet::new();

        for (record_idx, result) in reader.records().enumerate() {
            let record = result.map_err(|e| EngineError {
                code: ErrorCode::InvalidInput,
                message: format!(
                    "Could not read isoform expression TSV record {} from '{path}': {e}",
                    record_idx + 2
                ),

                cause_chain: vec![],
            })?;
            let isoform_id = record.get(isoform_idx).unwrap_or("").trim().to_string();
            let sample_label = record.get(sample_idx).unwrap_or("").trim().to_string();
            let raw_value = record.get(value_idx).unwrap_or("").trim();
            if isoform_id.is_empty() {
                return Err(EngineError {
                    code: ErrorCode::InvalidInput,
                    message: format!(
                        "Expression TSV record {} has an empty isoform_id",
                        record_idx + 2
                    ),

                    cause_chain: vec![],
                });
            }
            if sample_label.is_empty() {
                return Err(EngineError {
                    code: ErrorCode::InvalidInput,
                    message: format!(
                        "Expression TSV record {} has an empty sample_label",
                        record_idx + 2
                    ),

                    cause_chain: vec![],
                });
            }
            if !seen_pairs.insert((isoform_id.clone(), sample_label.clone())) {
                return Err(EngineError {
                    code: ErrorCode::InvalidInput,
                    message: format!(
                        "Expression TSV contains duplicate value for isoform_id='{isoform_id}' sample_label='{sample_label}'"
                    ),

                    cause_chain: vec![],
                });
            }
            let value = raw_value.parse::<f64>().map_err(|e| EngineError {
                code: ErrorCode::InvalidInput,
                message: format!(
                    "Expression TSV record {} has invalid numeric value '{}': {e}",
                    record_idx + 2,
                    raw_value
                ),

                cause_chain: vec![],
            })?;
            if !value.is_finite() || value < 0.0 {
                return Err(EngineError {
                    code: ErrorCode::InvalidInput,
                    message: format!(
                        "Expression TSV record {} value must be finite and non-negative",
                        record_idx + 2
                    ),

                    cause_chain: vec![],
                });
            }
            if !known_isoforms.contains(&isoform_id) {
                unknown_isoforms.insert(isoform_id);
                continue;
            }
            if sample_seen.insert(sample_label.clone()) {
                sample_labels.push(sample_label.clone());
            }
            values_by_isoform
                .entry(isoform_id)
                .or_default()
                .insert(sample_label, value);
        }

        let mut warnings = vec![];
        if !unknown_isoforms.is_empty() {
            warnings.push(format!(
                "Ignored expression rows for unknown isoform_id(s): {}",
                unknown_isoforms.into_iter().collect::<Vec<_>>().join(", ")
            ));
        }
        let rows = view
            .transcript_lanes
            .iter()
            .map(|lane| {
                let values = sample_labels
                    .iter()
                    .map(|sample_label| {
                        values_by_isoform
                            .get(&lane.isoform_id)
                            .and_then(|by_sample| by_sample.get(sample_label))
                            .copied()
                    })
                    .collect();
                IsoformExpressionRow {
                    isoform_id: lane.isoform_id.clone(),
                    values,
                }
            })
            .collect();

        Ok(IsoformExpressionMatrix {
            sample_labels,
            rows,
            warnings,
        })
    }

    pub(super) fn build_isoform_architecture_expert_view(
        &self,
        seq_id: &str,
        panel_id: &str,
    ) -> Result<IsoformArchitectureExpertView, EngineError> {
        let record = self.get_isoform_panel_record(seq_id, panel_id)?;
        self.build_isoform_architecture_expert_view_from_resource(
            seq_id,
            &record.panel_id,
            &record.resource,
            false,
        )
    }

    pub(super) fn splice_boundary_markers_for_introns(
        dna: &DNAsequence,
        transcript_feature_id: usize,
        transcript_id: &str,
        is_reverse: bool,
        introns: &[(usize, usize)],
    ) -> Vec<SplicingBoundaryMarker> {
        let mut out = Vec::new();
        for (start, end) in introns {
            if *end <= *start || end - start < 2 {
                continue;
            }
            if is_reverse {
                let donor_raw = Self::sequence_slice_upper(dna, end.saturating_sub(2), *end);
                let acceptor_raw = Self::sequence_slice_upper(dna, *start, (start + 2).min(*end));
                let donor_rc = Self::reverse_complement_bytes(donor_raw.as_bytes());
                let acceptor_rc = Self::reverse_complement_bytes(acceptor_raw.as_bytes());
                let donor_motif = String::from_utf8_lossy(&donor_rc).to_ascii_uppercase();
                let acceptor_motif = String::from_utf8_lossy(&acceptor_rc).to_ascii_uppercase();
                let (canonical_pair, paired_motif_signature, motif_class, annotation) =
                    Self::classify_splice_boundary_pair(&donor_motif, &acceptor_motif);
                out.push(SplicingBoundaryMarker {
                    transcript_feature_id,
                    transcript_id: transcript_id.to_string(),
                    side: "donor".to_string(),
                    position_1based: *end,
                    canonical: donor_motif == "GT",
                    motif_2bp: donor_motif,
                    canonical_pair,
                    partner_position_1based: start + 1,
                    paired_motif_signature: paired_motif_signature.clone(),
                    motif_class: motif_class.to_string(),
                    annotation: annotation.to_string(),
                });
                out.push(SplicingBoundaryMarker {
                    transcript_feature_id,
                    transcript_id: transcript_id.to_string(),
                    side: "acceptor".to_string(),
                    position_1based: start + 1,
                    canonical: acceptor_motif == "AG",
                    motif_2bp: acceptor_motif,
                    canonical_pair,
                    partner_position_1based: *end,
                    paired_motif_signature,
                    motif_class: motif_class.to_string(),
                    annotation: annotation.to_string(),
                });
            } else {
                let donor_motif = Self::sequence_slice_upper(dna, *start, (start + 2).min(*end));
                let acceptor_motif = Self::sequence_slice_upper(dna, end.saturating_sub(2), *end);
                let (canonical_pair, paired_motif_signature, motif_class, annotation) =
                    Self::classify_splice_boundary_pair(&donor_motif, &acceptor_motif);
                out.push(SplicingBoundaryMarker {
                    transcript_feature_id,
                    transcript_id: transcript_id.to_string(),
                    side: "donor".to_string(),
                    position_1based: start + 1,
                    canonical: donor_motif == "GT",
                    motif_2bp: donor_motif,
                    canonical_pair,
                    partner_position_1based: *end,
                    paired_motif_signature: paired_motif_signature.clone(),
                    motif_class: motif_class.to_string(),
                    annotation: annotation.to_string(),
                });
                out.push(SplicingBoundaryMarker {
                    transcript_feature_id,
                    transcript_id: transcript_id.to_string(),
                    side: "acceptor".to_string(),
                    position_1based: *end,
                    canonical: acceptor_motif == "AG",
                    motif_2bp: acceptor_motif,
                    canonical_pair,
                    partner_position_1based: start + 1,
                    paired_motif_signature,
                    motif_class: motif_class.to_string(),
                    annotation: annotation.to_string(),
                });
            }
        }
        out
    }

    pub(crate) fn splice_intron_signals_for_introns(
        dna: &DNAsequence,
        transcript_feature_id: usize,
        transcript_id: &str,
        is_reverse: bool,
        introns: &[(usize, usize)],
    ) -> Vec<SplicingIntronSignal> {
        let mut out = Vec::new();
        for (start, end) in introns {
            if *end <= *start || end - start < 8 {
                continue;
            }
            let oriented_intron = if is_reverse {
                let raw = Self::sequence_slice_upper(dna, *start, *end);
                let rc = Self::reverse_complement_bytes(raw.as_bytes());
                String::from_utf8_lossy(&rc).to_ascii_uppercase()
            } else {
                Self::sequence_slice_upper(dna, *start, *end)
            };
            let intron_len = oriented_intron.len();
            let donor_position_1based = if is_reverse { *end } else { start + 1 };
            let acceptor_position_1based = if is_reverse { start + 1 } else { *end };
            let (
                branchpoint_position_1based,
                branchpoint_motif,
                branchpoint_score,
                branchpoint_annotation,
            ) = match Self::detect_branchpoint_like_site(&oriented_intron) {
                Some((offset_0based, motif, score, annotation)) => (
                    Some(Self::oriented_offset_to_genomic_1based(
                        *start, *end, is_reverse, offset_0based,
                    )),
                    motif,
                    score,
                    annotation.to_string(),
                ),
                None => (
                    None,
                    String::new(),
                    0.0,
                    "No strong branchpoint-like adenine was detected in the usual acceptor-proximal heuristic window.".to_string(),
                ),
            };
            let (
                polypyrimidine_start_1based,
                polypyrimidine_end_1based,
                polypyrimidine_fraction,
                polypyrimidine_annotation,
            ) = match Self::detect_polypyrimidine_tract(&oriented_intron) {
                Some((tract_start_0based, tract_end_0based, fraction, annotation)) => {
                    let start_1based = Self::oriented_offset_to_genomic_1based(
                        *start,
                        *end,
                        is_reverse,
                        tract_start_0based,
                    );
                    let end_1based = Self::oriented_range_end_to_genomic_1based(
                        *start,
                        *end,
                        is_reverse,
                        tract_end_0based,
                    );
                    (
                        Some(start_1based.min(end_1based)),
                        Some(start_1based.max(end_1based)),
                        fraction,
                        annotation.to_string(),
                    )
                }
                None => (
                    None,
                    None,
                    0.0,
                    "No clear acceptor-proximal polypyrimidine-rich tract was detected by the current heuristic.".to_string(),
                ),
            };
            out.push(SplicingIntronSignal {
                transcript_feature_id,
                transcript_id: transcript_id.to_string(),
                donor_position_1based,
                acceptor_position_1based,
                intron_length_bp: intron_len,
                branchpoint_position_1based,
                branchpoint_motif,
                branchpoint_score,
                branchpoint_annotation,
                polypyrimidine_start_1based,
                polypyrimidine_end_1based,
                polypyrimidine_fraction,
                polypyrimidine_annotation,
            });
        }
        out
    }

    pub(super) fn classify_splice_boundary_pair(
        donor_motif: &str,
        acceptor_motif: &str,
    ) -> (bool, String, &'static str, &'static str) {
        let donor = donor_motif.trim().to_ascii_uppercase();
        let acceptor = acceptor_motif.trim().to_ascii_uppercase();
        let signature = format!("{donor}-{acceptor}");
        match (donor.as_str(), acceptor.as_str()) {
            ("GT", "AG") => (
                true,
                signature,
                "gt_ag_major_canonical",
                "Canonical GT-AG intron; the dominant major/U2-type splice-site motif class.",
            ),
            ("GC", "AG") => (
                false,
                signature,
                "gc_ag_major_noncanonical",
                "GC-AG intron; a known non-canonical major/U2-type splice-site motif class.",
            ),
            ("AT", "AC") => (
                false,
                signature,
                "at_ac_minor_u12_like",
                "AT-AC intron; the classic minor/U12-type splice-site motif class.",
            ),
            ("AT", "AG") => (
                false,
                signature,
                "at_ag_minor_u12_like",
                "AT-AG intron; a known minor/U12-like splice-site motif class.",
            ),
            _ => (
                false,
                signature,
                "other_noncanonical",
                "Non-canonical splice-site motif pair; may reflect rarer biology, incomplete annotation, or sequence/assembly issues.",
            ),
        }
    }

    fn oriented_offset_to_genomic_1based(
        intron_start_0based: usize,
        intron_end_0based: usize,
        is_reverse: bool,
        offset_0based: usize,
    ) -> usize {
        if is_reverse {
            intron_end_0based.saturating_sub(offset_0based)
        } else {
            intron_start_0based + offset_0based + 1
        }
    }

    fn oriented_range_end_to_genomic_1based(
        intron_start_0based: usize,
        intron_end_0based: usize,
        is_reverse: bool,
        end_offset_exclusive_0based: usize,
    ) -> usize {
        if is_reverse {
            intron_end_0based.saturating_sub(end_offset_exclusive_0based.saturating_sub(1))
        } else {
            intron_start_0based + end_offset_exclusive_0based
        }
    }

    pub(super) fn detect_branchpoint_like_site(
        oriented_intron: &str,
    ) -> Option<(usize, String, f32, &'static str)> {
        let bases = oriented_intron.as_bytes();
        if bases.len() < 20 {
            return None;
        }
        let candidate_start = bases.len().saturating_sub(40).max(2);
        let candidate_end_exclusive = bases.len().saturating_sub(18).min(bases.len());
        if candidate_start >= candidate_end_exclusive {
            return None;
        }
        let mut best: Option<(usize, String, f32, &'static str)> = None;
        for idx in candidate_start..candidate_end_exclusive {
            let base = bases[idx].to_ascii_uppercase();
            if base != b'A' {
                continue;
            }
            let mut score = 1.5_f32;
            if idx >= 1 && Self::is_pyrimidine(bases[idx - 1]) {
                score += 1.2;
            }
            if idx >= 2 && Self::is_pyrimidine(bases[idx - 2]) {
                score += 1.0;
            }
            if idx >= 3 && Self::is_pyrimidine(bases[idx - 3]) {
                score += 0.7;
            }
            if idx + 1 < bases.len() && Self::is_purine(bases[idx + 1]) {
                score += 0.6;
            }
            if idx + 2 < bases.len() && Self::is_pyrimidine(bases[idx + 2]) {
                score += 0.4;
            }
            let motif_start = idx.saturating_sub(2);
            let motif_end = (idx + 3).min(bases.len());
            let motif = oriented_intron[motif_start..motif_end].to_string();
            let annotation = if score >= 4.3 {
                "Strong branchpoint-like adenine in the usual 18-40 nt acceptor-proximal window (heuristic, not a splice predictor)."
            } else if score >= 3.3 {
                "Moderate branchpoint-like adenine in the usual acceptor-proximal window (heuristic only)."
            } else {
                "Weak branchpoint-like adenine in the usual acceptor-proximal window; inspect manually before over-interpreting."
            };
            let replace = best
                .as_ref()
                .map(|(_, _, best_score, _)| score > *best_score)
                .unwrap_or(true);
            if replace {
                best = Some((idx, motif, score, annotation));
            }
        }
        best
    }

    pub(super) fn detect_polypyrimidine_tract(
        oriented_intron: &str,
    ) -> Option<(usize, usize, f32, &'static str)> {
        let bases = oriented_intron.as_bytes();
        if bases.len() < 12 {
            return None;
        }
        let window_lengths = [14usize, 12, 10, 8];
        let region_start = bases.len().saturating_sub(35);
        let region_end_exclusive = bases.len().saturating_sub(2);
        if region_end_exclusive <= region_start + 6 {
            return None;
        }
        let mut best: Option<(usize, usize, f32, usize, f32)> = None;
        for window_len in window_lengths {
            if window_len > region_end_exclusive.saturating_sub(region_start) {
                continue;
            }
            for start in region_start..=region_end_exclusive.saturating_sub(window_len) {
                let end = start + window_len;
                let pyrimidine_count = bases[start..end]
                    .iter()
                    .filter(|base| Self::is_pyrimidine(**base))
                    .count();
                let fraction = pyrimidine_count as f32 / window_len as f32;
                let distance_bonus =
                    (start.saturating_sub(region_start) as f32) / (bases.len().max(1) as f32);
                let effective_score = fraction + distance_bonus * 0.08;
                let replace = best
                    .as_ref()
                    .map(
                        |(_, _, best_fraction, best_window_len, best_effective_score)| {
                            effective_score > *best_effective_score
                                || (effective_score == *best_effective_score
                                    && (fraction > *best_fraction
                                        || (fraction == *best_fraction
                                            && window_len > *best_window_len)))
                        },
                    )
                    .unwrap_or(true);
                if replace {
                    best = Some((start, end, fraction, window_len, effective_score));
                }
            }
        }
        let (start, end, fraction, _window_len, _effective_score) = best?;
        let annotation = if fraction >= 0.85 {
            "Strong acceptor-proximal polypyrimidine tract by simple pyrimidine-density heuristic."
        } else if fraction >= 0.75 {
            "Moderate acceptor-proximal polypyrimidine tract by simple pyrimidine-density heuristic."
        } else if fraction >= 0.65 {
            "Weak pyrimidine-rich tract near the acceptor; review manually before treating it as strong evidence."
        } else {
            return None;
        };
        Some((start, end, fraction, annotation))
    }

    fn is_pyrimidine(base: u8) -> bool {
        matches!(base.to_ascii_uppercase(), b'C' | b'T' | b'U')
    }

    fn is_purine(base: u8) -> bool {
        matches!(base.to_ascii_uppercase(), b'A' | b'G')
    }

    pub(super) fn range_intersection_0based(
        left: (usize, usize),
        right: (usize, usize),
    ) -> Option<(usize, usize)> {
        let start = left.0.max(right.0);
        let end = left.1.min(right.1);
        (end > start).then_some((start, end))
    }

    pub(super) fn exon_cds_phases_for_transcript(
        feature: &gb_io::seq::Feature,
        exon_ranges: &[(usize, usize)],
        is_reverse: bool,
    ) -> Vec<SplicingExonCdsPhase> {
        let mut cds_ranges = Self::feature_qualifier_ranges_0based(feature, "cds_ranges_1based");
        cds_ranges.sort_unstable_by(|a, b| a.0.cmp(&b.0).then(a.1.cmp(&b.1)));
        cds_ranges.dedup();
        let phase_cues = exon_cds_phase_cues(exon_ranges, &cds_ranges, is_reverse);
        exon_ranges
            .iter()
            .zip(phase_cues)
            .map(|((start, end), phase)| SplicingExonCdsPhase {
                start_1based: start + 1,
                end_1based: *end,
                left_cds_phase: phase.left_cds_phase,
                right_cds_phase: phase.right_cds_phase,
            })
            .collect()
    }

    pub(crate) fn normalize_splicing_expert_view_fingerprint(
        view: &mut SplicingExpertView,
    ) -> Result<bool, EngineError> {
        let supplied = std::mem::take(&mut view.presentation_fingerprint_sha256);
        let fingerprint_input = match serde_json::to_vec(view) {
            Ok(bytes) => bytes,
            Err(error) => {
                view.presentation_fingerprint_sha256 = supplied;
                return Err(EngineError {
                    code: ErrorCode::Internal,
                    message: format!(
                        "Could not fingerprint Splicing Expert view for sequence '{}': {error}",
                        view.seq_id
                    ),
                    cause_chain: vec![],
                });
            }
        };
        let expected = crate::digest_utils::sha256_prefixed_bytes(&fingerprint_input);
        let matched = supplied == expected;
        view.presentation_fingerprint_sha256 = expected;
        Ok(matched)
    }

    fn splicing_uniprot_references(
        &self,
        features: &[gb_io::seq::Feature],
        transcript_feature_ids: &[usize],
        target_feature_id: usize,
    ) -> Result<BTreeMap<usize, SplicingUniprotReferenceEvidence>, EngineError> {
        // Only explicit annotation IDs are evidence. Display-label fallbacks and
        // saved projections must not establish relevance or evaluated absence.
        let transcript_ids = transcript_feature_ids
            .iter()
            .map(|id| {
                let ids = features[*id]
                    .qualifier_values("transcript_id")
                    .map(Self::normalize_transcript_probe)
                    .filter(|id| !id.is_empty())
                    .collect::<BTreeSet<_>>();
                (*id, ids)
            })
            .collect::<BTreeMap<_, _>>();
        let locus_transcript_ids = transcript_ids
            .values()
            .flat_map(|ids| ids.iter().cloned())
            .collect::<BTreeSet<_>>();
        let locus_gene_ids = transcript_feature_ids
            .iter()
            .copied()
            .chain(std::iter::once(target_feature_id))
            .flat_map(|id| features[id].qualifier_values("gene_id"))
            .filter_map(crate::genomes::ensembl_gene_stable_id)
            .map(str::to_string)
            .collect::<BTreeSet<_>>();
        // A multi-gene scope cannot select a preferred gene from symbols.
        let locus_gene_id = (locus_gene_ids.len() == 1)
            .then(|| locus_gene_ids.first().expect("one gene ID").as_str());

        let store = self.read_uniprot_entry_store();
        let mut relevant_entries = Vec::new();
        for entry in store.entries.values() {
            let matched_locus_transcript_ids = locus_transcript_ids
                .iter()
                .filter(|id| {
                    entry
                        .ensembl_xrefs
                        .iter()
                        .any(|xref| Self::uniprot_xref_matches_transcript(xref, id))
                })
                .cloned()
                .collect::<Vec<_>>();
            let matched_locus_gene_id = locus_gene_id
                .filter(|id| {
                    entry.ensembl_xrefs.iter().any(|xref| {
                        xref.gene_id
                            .as_deref()
                            .and_then(crate::genomes::ensembl_gene_stable_id)
                            == Some(*id)
                    })
                })
                .map(str::to_string);
            if matched_locus_transcript_ids.is_empty() && matched_locus_gene_id.is_none() {
                continue;
            }
            let entry_bytes = serde_json::to_vec(entry).map_err(|error| EngineError {
                code: ErrorCode::Internal,
                message: format!(
                    "Could not bind UniProt entry '{}' for splicing: {error}",
                    entry.entry_id
                ),
                cause_chain: vec![],
            })?;
            relevant_entries.push((
                entry,
                SplicingUniprotReferenceSource {
                    entry_id: entry.entry_id.clone(),
                    accession: entry.accession.clone(),
                    reviewed: entry.reviewed,
                    entry_sha256: crate::digest_utils::sha256_prefixed_bytes(&entry_bytes),
                    matched_locus_transcript_ids,
                    matched_locus_gene_id,
                    matched_transcript_xrefs: vec![],
                },
            ));
        }
        relevant_entries.sort_by(|(_, a), (_, b)| {
            a.entry_id
                .cmp(&b.entry_id)
                .then_with(|| a.accession.cmp(&b.accession))
        });

        let mut references = BTreeMap::new();
        for (feature_id, ids) in transcript_ids {
            let mut sources = Vec::new();
            for (entry, source) in &relevant_entries {
                let mut source = source.clone();
                source.matched_transcript_xrefs = entry
                    .ensembl_xrefs
                    .iter()
                    .filter(|xref| {
                        ids.iter()
                            .any(|id| Self::uniprot_xref_matches_transcript(xref, id))
                    })
                    .map(|xref| UniprotEnsemblLinkedXref {
                        transcript_id: xref.transcript_id.clone(),
                        protein_id: xref.protein_id.clone(),
                        gene_id: xref.gene_id.clone(),
                        isoform_id: xref.isoform_id.clone(),
                    })
                    .collect();
                source.matched_transcript_xrefs.sort_by(|a, b| {
                    (&a.transcript_id, &a.protein_id, &a.gene_id, &a.isoform_id).cmp(&(
                        &b.transcript_id,
                        &b.protein_id,
                        &b.gene_id,
                        &b.isoform_id,
                    ))
                });
                source.matched_transcript_xrefs.dedup();
                sources.push(source);
            }
            let status = if sources.is_empty() || ids.is_empty() {
                SplicingUniprotReferenceStatus::NotEvaluated
            } else if sources
                .iter()
                .any(|source| !source.matched_transcript_xrefs.is_empty())
            {
                SplicingUniprotReferenceStatus::Referenced
            } else {
                SplicingUniprotReferenceStatus::NotReferenced
            };
            let mut diagnostics = vec![];
            if ids.is_empty() {
                diagnostics.push(
                    "No explicit transcript_id annotation; labels do not establish transcript identity."
                        .to_string(),
                );
            }
            if locus_gene_ids.len() > 1 {
                diagnostics.push(
                    "Multiple explicit locus gene IDs; gene-only relevance was not inferred."
                        .to_string(),
                );
            }
            let matched_entry_count = sources
                .iter()
                .filter(|source| !source.matched_transcript_xrefs.is_empty())
                .count();
            if matched_entry_count > 1 {
                diagnostics.push(
                    "Multiple loaded entries have exact transcript xrefs; no preferred entry was selected."
                        .to_string(),
                );
            }
            for source in &sources {
                let protein_ids = source
                    .matched_transcript_xrefs
                    .iter()
                    .filter_map(|xref| xref.protein_id.as_deref())
                    .map(normalize_ensembl_protein_entry_id)
                    .filter(|id| !id.is_empty())
                    .collect::<BTreeSet<_>>();
                let gene_ids = source
                    .matched_transcript_xrefs
                    .iter()
                    .filter_map(|xref| xref.gene_id.as_deref())
                    .map(normalize_ensembl_protein_entry_id)
                    .filter(|id| !id.is_empty())
                    .collect::<BTreeSet<_>>();
                if protein_ids.len() > 1 || gene_ids.len() > 1 {
                    diagnostics.push(format!(
                        "Entry '{}' has ambiguous exact transcript xrefs across protein/gene IDs.",
                        source.entry_id
                    ));
                }
            }
            references.insert(
                feature_id,
                SplicingUniprotReferenceEvidence {
                    status,
                    sources,
                    diagnostics,
                },
            );
        }
        Ok(references)
    }

    pub(super) fn build_splicing_expert_view(
        &self,
        seq_id: &str,
        feature_id: usize,
        scope: SplicingScopePreset,
    ) -> Result<SplicingExpertView, EngineError> {
        let dna = self
            .state
            .sequences
            .get(seq_id)
            .ok_or_else(|| EngineError {
                code: ErrorCode::NotFound,
                message: format!("Sequence '{seq_id}' not found"),

                cause_chain: vec![],
            })?;
        let features = dna.features();
        let target_feature = features.get(feature_id).ok_or_else(|| EngineError {
            code: ErrorCode::NotFound,
            message: format!(
                "Feature id '{}' was not found in sequence '{}'",
                feature_id, seq_id
            ),

            cause_chain: vec![],
        })?;
        if !Self::is_splicing_seed_feature(target_feature) {
            return Err(EngineError {
                code: ErrorCode::InvalidInput,
                message: format!(
                    "Feature '{}' in '{}' is not an mRNA/transcript/ncRNA/misc_RNA/exon/gene/CDS feature and cannot seed a splicing view",
                    feature_id, seq_id
                ),

                cause_chain: vec![],
            });
        }
        let target_group = Self::splicing_group_label(target_feature, feature_id);
        let target_is_reverse = feature_is_reverse(target_feature);
        let restrict_to_target_group = scope.restrict_to_target_group();
        let restrict_to_target_strand = scope.restrict_to_target_strand();

        let mut roi_ranges_0based: Vec<(usize, usize)> = Vec::new();
        for (idx, feature) in features.iter().enumerate() {
            if Self::splicing_group_label(feature, idx) != target_group {
                continue;
            }
            if !Self::is_splicing_transcript_feature(feature) && !Self::is_exon_feature(feature) {
                continue;
            }
            collect_location_ranges_usize(&feature.location, &mut roi_ranges_0based);
        }
        if roi_ranges_0based.is_empty() {
            let (from, to) = target_feature
                .location
                .find_bounds()
                .map_err(|e| EngineError {
                    code: ErrorCode::InvalidInput,
                    message: format!("Could not parse target feature range: {e}"),

                    cause_chain: vec![],
                })?;
            if from >= 0 && to >= 0 {
                roi_ranges_0based.push((from as usize, to as usize));
            }
        }
        let roi_start_0based = roi_ranges_0based
            .iter()
            .map(|(start, _)| *start)
            .min()
            .unwrap_or(0);
        let roi_end_0based_exclusive = roi_ranges_0based
            .iter()
            .map(|(_, end)| *end)
            .max()
            .unwrap_or(roi_start_0based.saturating_add(1));

        #[derive(Clone)]
        struct TranscriptWork {
            feature_id: usize,
            transcript_id: String,
            label: String,
            is_reverse: bool,
            exon_ranges: Vec<(usize, usize)>,
            exon_cds_phases: Vec<SplicingExonCdsPhase>,
            intron_ranges: Vec<(usize, usize)>,
        }

        let mut transcripts: Vec<TranscriptWork> = Vec::new();
        for (idx, feature) in features.iter().enumerate() {
            if !Self::is_splicing_transcript_feature(feature) {
                continue;
            }
            if restrict_to_target_group && Self::splicing_group_label(feature, idx) != target_group
            {
                continue;
            }
            let is_reverse = feature_is_reverse(feature);
            if restrict_to_target_strand && is_reverse != target_is_reverse {
                continue;
            }
            if !restrict_to_target_group {
                let mut feature_ranges = Vec::<(usize, usize)>::new();
                collect_location_ranges_usize(&feature.location, &mut feature_ranges);
                let overlaps_roi = feature_ranges.iter().any(|(start, end)| {
                    *end > roi_start_0based && *start < roi_end_0based_exclusive
                });
                if !overlaps_roi {
                    continue;
                }
            }
            let mut exon_ranges = vec![];
            collect_location_ranges_usize(&feature.location, &mut exon_ranges);
            if exon_ranges.is_empty() {
                let (from, to) = feature.location.find_bounds().map_err(|e| EngineError {
                    code: ErrorCode::InvalidInput,
                    message: format!("Could not parse transcript range: {e}"),

                    cause_chain: vec![],
                })?;
                if from >= 0 && to >= 0 {
                    exon_ranges.push((from as usize, to as usize));
                }
            }
            exon_ranges.sort_unstable_by(|a, b| a.0.cmp(&b.0).then(a.1.cmp(&b.1)));
            exon_ranges.retain(|(start, end)| end > start);
            if exon_ranges.is_empty() {
                continue;
            }
            let mut introns: Vec<(usize, usize)> = vec![];
            for pair in exon_ranges.windows(2) {
                let left = pair[0];
                let right = pair[1];
                if right.0 > left.1 {
                    introns.push((left.1, right.0));
                }
            }
            let exon_cds_phases =
                Self::exon_cds_phases_for_transcript(feature, &exon_ranges, is_reverse);
            transcripts.push(TranscriptWork {
                feature_id: idx,
                transcript_id: Self::feature_transcript_id(feature, idx),
                label: Self::feature_transcript_display_label(feature, idx),
                is_reverse,
                exon_ranges,
                exon_cds_phases,
                intron_ranges: introns,
            });
        }

        if transcripts.is_empty() {
            return Err(EngineError {
                code: ErrorCode::NotFound,
                message: format!(
                    "No transcript-like RNA features found for splicing group '{}' in '{}'",
                    target_group, seq_id
                ),

                cause_chain: vec![],
            });
        }

        transcripts.sort_by(|a, b| a.transcript_id.cmp(&b.transcript_id));
        let mut uniprot_references = self.splicing_uniprot_references(
            features,
            &transcripts
                .iter()
                .map(|transcript| transcript.feature_id)
                .collect::<Vec<_>>(),
            feature_id,
        )?;

        let mut exon_support: HashMap<(usize, usize), HashSet<usize>> = HashMap::new();
        let mut junction_support: HashMap<(usize, usize), HashSet<usize>> = HashMap::new();
        for transcript in &transcripts {
            for exon in &transcript.exon_ranges {
                exon_support
                    .entry(*exon)
                    .or_default()
                    .insert(transcript.feature_id);
            }
            for intron in &transcript.intron_ranges {
                junction_support
                    .entry(*intron)
                    .or_default()
                    .insert(transcript.feature_id);
            }
        }

        let mut unique_exons: Vec<(usize, usize)> = exon_support.keys().copied().collect();
        unique_exons.sort_unstable_by(|a, b| a.0.cmp(&b.0).then(a.1.cmp(&b.1)));
        let region_start = unique_exons
            .iter()
            .map(|(start, _)| *start)
            .min()
            .unwrap_or(0);
        let region_end = unique_exons
            .iter()
            .map(|(_, end)| *end)
            .max()
            .unwrap_or(region_start + 1);

        let transcript_count = transcripts.len();
        let unique_exon_summaries: Vec<SplicingExonSummary> = unique_exons
            .iter()
            .map(|(start, end)| {
                let support = exon_support
                    .get(&(*start, *end))
                    .map(|set| set.len())
                    .unwrap_or(0);
                SplicingExonSummary {
                    start_1based: start + 1,
                    end_1based: *end,
                    support_transcript_count: support,
                    constitutive: support == transcript_count,
                }
            })
            .collect();

        let transcript_lanes: Vec<SplicingTranscriptLane> = transcripts
            .iter()
            .map(|transcript| SplicingTranscriptLane {
                transcript_feature_id: transcript.feature_id,
                transcript_id: transcript.transcript_id.clone(),
                label: transcript.label.clone(),
                strand: if transcript.is_reverse {
                    "-".to_string()
                } else {
                    "+".to_string()
                },
                exons: Self::range_vec_to_splicing(transcript.exon_ranges.clone()),
                exon_cds_phases: transcript.exon_cds_phases.clone(),
                introns: Self::range_vec_to_splicing(transcript.intron_ranges.clone()),
                has_target_feature: transcript.feature_id == feature_id,
            })
            .collect();

        let matrix_rows: Vec<SplicingMatrixRow> = transcripts
            .iter()
            .map(|transcript| {
                let set = transcript
                    .exon_ranges
                    .iter()
                    .copied()
                    .collect::<HashSet<(usize, usize)>>();
                SplicingMatrixRow {
                    transcript_feature_id: transcript.feature_id,
                    transcript_id: transcript.transcript_id.clone(),
                    label: transcript.label.clone(),
                    exon_presence: unique_exons.iter().map(|exon| set.contains(exon)).collect(),
                    uniprot_reference: uniprot_references
                        .remove(&transcript.feature_id)
                        .unwrap_or_default(),
                }
            })
            .collect();

        let mut boundaries = Vec::new();
        let mut intron_signals = Vec::new();
        for transcript in &transcripts {
            boundaries.extend(Self::splice_boundary_markers_for_introns(
                dna,
                transcript.feature_id,
                &transcript.transcript_id,
                transcript.is_reverse,
                &transcript.intron_ranges,
            ));
            intron_signals.extend(Self::splice_intron_signals_for_introns(
                dna,
                transcript.feature_id,
                &transcript.transcript_id,
                transcript.is_reverse,
                &transcript.intron_ranges,
            ));
        }
        boundaries.sort_by(|a, b| {
            a.position_1based
                .cmp(&b.position_1based)
                .then_with(|| a.side.cmp(&b.side))
                .then_with(|| a.transcript_feature_id.cmp(&b.transcript_feature_id))
        });
        intron_signals.sort_by(|a, b| {
            a.donor_position_1based
                .cmp(&b.donor_position_1based)
                .then_with(|| a.acceptor_position_1based.cmp(&b.acceptor_position_1based))
                .then_with(|| a.transcript_feature_id.cmp(&b.transcript_feature_id))
        });

        let mut junctions: Vec<SplicingJunctionArc> = junction_support
            .into_iter()
            .map(|((donor0, acceptor0), ids)| {
                let mut transcript_feature_ids = ids.into_iter().collect::<Vec<_>>();
                transcript_feature_ids.sort_unstable();
                SplicingJunctionArc {
                    donor_1based: donor0 + 1,
                    acceptor_1based: acceptor0,
                    support_transcript_count: transcript_feature_ids.len(),
                    transcript_feature_ids,
                }
            })
            .collect();
        junctions.sort_by(|a, b| {
            a.donor_1based
                .cmp(&b.donor_1based)
                .then(a.acceptor_1based.cmp(&b.acceptor_1based))
        });

        let mut exon_skip_details = Vec::new();
        let mut intron_retention_details = Vec::new();
        let mut alt5_details = Vec::new();
        let mut alt3_details = Vec::new();
        let mut mex_details = Vec::new();

        let exon_set_by_transcript: HashMap<usize, HashSet<(usize, usize)>> = transcripts
            .iter()
            .map(|transcript| {
                (
                    transcript.feature_id,
                    transcript.exon_ranges.iter().copied().collect(),
                )
            })
            .collect();

        let mut alt5_groups = 0usize;
        let mut alt3_groups = 0usize;
        let mut grouped_by_start: HashMap<usize, Vec<(usize, usize)>> = HashMap::new();
        let mut grouped_by_end: HashMap<usize, Vec<(usize, usize)>> = HashMap::new();
        for exon in &unique_exons {
            grouped_by_start.entry(exon.0).or_default().push(*exon);
            grouped_by_end.entry(exon.1).or_default().push(*exon);
        }
        if target_is_reverse {
            for (start, group) in grouped_by_start {
                let distinct = group
                    .iter()
                    .map(|(_, end)| *end)
                    .collect::<HashSet<_>>()
                    .len();
                if distinct > 1 {
                    alt5_groups += 1;
                    alt5_details.push(format!(
                        "shared start={} with {} alternative 5' exon end(s)",
                        start + 1,
                        distinct
                    ));
                }
            }
            for (end, group) in grouped_by_end {
                let distinct = group
                    .iter()
                    .map(|(start, _)| *start)
                    .collect::<HashSet<_>>()
                    .len();
                if distinct > 1 {
                    alt3_groups += 1;
                    alt3_details.push(format!(
                        "shared end={} with {} alternative 3' exon start(s)",
                        end, distinct
                    ));
                }
            }
        } else {
            for (start, group) in grouped_by_start {
                let distinct = group
                    .iter()
                    .map(|(_, end)| *end)
                    .collect::<HashSet<_>>()
                    .len();
                if distinct > 1 {
                    alt3_groups += 1;
                    alt3_details.push(format!(
                        "shared start={} with {} alternative 3' exon end(s)",
                        start + 1,
                        distinct
                    ));
                }
            }
            for (end, group) in grouped_by_end {
                let distinct = group
                    .iter()
                    .map(|(start, _)| *start)
                    .collect::<HashSet<_>>()
                    .len();
                if distinct > 1 {
                    alt5_groups += 1;
                    alt5_details.push(format!(
                        "shared end={} with {} alternative 5' exon start(s)",
                        end, distinct
                    ));
                }
            }
        }

        let mut exon_skip_count = 0usize;
        for transcript in &transcripts {
            for (intron_start, intron_end) in &transcript.intron_ranges {
                let skipped = unique_exons
                    .iter()
                    .filter(|(exon_start, exon_end)| {
                        *exon_start >= *intron_start
                            && *exon_end <= *intron_end
                            && !transcript
                                .exon_ranges
                                .iter()
                                .any(|own| own.0 == *exon_start && own.1 == *exon_end)
                    })
                    .count();
                if skipped > 0 {
                    exon_skip_count += skipped;
                    exon_skip_details.push(format!(
                        "{} junction {}..{} skips {} exon(s)",
                        transcript.transcript_id,
                        intron_start + 1,
                        intron_end,
                        skipped
                    ));
                }
            }
        }

        let mut intron_retention_count = 0usize;
        for transcript in &transcripts {
            for (intron_start, intron_end) in &transcript.intron_ranges {
                let retained_by = transcripts.iter().find_map(|other| {
                    if other.feature_id == transcript.feature_id {
                        return None;
                    }
                    if other.exon_ranges.iter().any(|(exon_start, exon_end)| {
                        exon_start <= intron_start && exon_end >= intron_end
                    }) {
                        Some(other.transcript_id.clone())
                    } else {
                        None
                    }
                });
                if let Some(other_id) = retained_by {
                    intron_retention_count += 1;
                    intron_retention_details.push(format!(
                        "{} intron {}..{} retained in {}",
                        transcript.transcript_id,
                        intron_start + 1,
                        intron_end,
                        other_id
                    ));
                }
            }
        }

        let mut mex_count = 0usize;
        for left_idx in 0..unique_exons.len() {
            for right_idx in (left_idx + 1)..unique_exons.len() {
                let left = unique_exons[left_idx];
                let right = unique_exons[right_idx];
                if left.1 <= right.0 || right.1 <= left.0 {
                    continue;
                }
                let left_support = exon_support.get(&left).cloned().unwrap_or_default();
                let right_support = exon_support.get(&right).cloned().unwrap_or_default();
                if left_support.is_empty()
                    || right_support.is_empty()
                    || !left_support.is_disjoint(&right_support)
                {
                    continue;
                }
                let co_occurs = transcripts.iter().any(|transcript| {
                    let set = exon_set_by_transcript
                        .get(&transcript.feature_id)
                        .cloned()
                        .unwrap_or_default();
                    set.contains(&left) && set.contains(&right)
                });
                if !co_occurs {
                    mex_count += 1;
                    mex_details.push(format!(
                        "{}..{} and {}..{} appear mutually exclusive",
                        left.0 + 1,
                        left.1,
                        right.0 + 1,
                        right.1
                    ));
                }
            }
        }

        let alt_exon_count = unique_exon_summaries
            .iter()
            .filter(|exon| !exon.constitutive)
            .count();

        // These rows originate from HashMap groups. Keep the report and its
        // presentation fingerprint stable across independent processes.
        alt5_details.sort();
        alt3_details.sort();

        let events = vec![
            SplicingEventSummary {
                event_type: "alternative_exon".to_string(),
                count: alt_exon_count,
                details: unique_exon_summaries
                    .iter()
                    .filter(|exon| !exon.constitutive)
                    .take(6)
                    .map(|exon| {
                        format!(
                            "{}..{} support={}/{}",
                            exon.start_1based,
                            exon.end_1based,
                            exon.support_transcript_count,
                            transcript_count
                        )
                    })
                    .collect(),
            },
            SplicingEventSummary {
                event_type: "alternative_5prime".to_string(),
                count: alt5_groups,
                details: alt5_details.into_iter().take(6).collect(),
            },
            SplicingEventSummary {
                event_type: "alternative_3prime".to_string(),
                count: alt3_groups,
                details: alt3_details.into_iter().take(6).collect(),
            },
            SplicingEventSummary {
                event_type: "exon_skipping".to_string(),
                count: exon_skip_count,
                details: exon_skip_details.into_iter().take(6).collect(),
            },
            SplicingEventSummary {
                event_type: "intron_retention".to_string(),
                count: intron_retention_count,
                details: intron_retention_details.into_iter().take(6).collect(),
            },
            SplicingEventSummary {
                event_type: "mutually_exclusive_exons".to_string(),
                count: mex_count,
                details: mex_details.into_iter().take(6).collect(),
            },
        ];

        let mut view = SplicingExpertView {
            seq_id: seq_id.to_string(),
            target_feature_id: feature_id,
            scope,
            group_label: target_group,
            strand: if target_is_reverse {
                "-".to_string()
            } else {
                "+".to_string()
            },
            region_start_1based: region_start + 1,
            region_end_1based: region_end,
            transcript_count,
            unique_exon_count: unique_exons.len(),
            instruction: SPLICING_EXPERT_INSTRUCTION.to_string(),
            presentation_fingerprint_sha256: String::new(),
            transcripts: transcript_lanes,
            unique_exons: unique_exon_summaries,
            matrix_rows,
            boundaries,
            intron_signals,
            junctions,
            events,
        };
        Self::normalize_splicing_expert_view_fingerprint(&mut view)?;
        Ok(view)
    }

    fn sequence_source_organism(dna: &DNAsequence) -> Option<String> {
        dna.features()
            .iter()
            .find(|feature| feature.kind.to_string().eq_ignore_ascii_case("SOURCE"))
            .and_then(|feature| {
                feature
                    .qualifier_values("organism")
                    .find(|value| !value.trim().is_empty())
                    .map(|value| value.trim().to_string())
            })
    }

    fn normalized_species_token(raw: &str) -> String {
        raw.chars()
            .map(|ch| {
                if ch.is_ascii_alphanumeric() {
                    ch.to_ascii_lowercase()
                } else {
                    ' '
                }
            })
            .collect::<String>()
            .split_whitespace()
            .collect::<Vec<_>>()
            .join(" ")
    }

    fn attract_interval_distance_bp(
        start_1based: usize,
        end_1based: usize,
        position_1based: usize,
    ) -> usize {
        if position_1based < start_1based {
            start_1based.saturating_sub(position_1based)
        } else if position_1based > end_1based {
            position_1based.saturating_sub(end_1based)
        } else {
            0
        }
    }

    fn classify_attract_region_for_interval(
        view: &SplicingExpertView,
        transcript_feature_id: usize,
        interval_start_1based: usize,
        interval_end_1based: usize,
        default_region: AttractRegionClass,
        flank_bp: usize,
    ) -> AttractRegionClass {
        let mut best: Option<(usize, AttractRegionClass)> = None;
        for boundary in view
            .boundaries
            .iter()
            .filter(|row| row.transcript_feature_id == transcript_feature_id)
        {
            let class = if boundary.side.eq_ignore_ascii_case("donor") {
                AttractRegionClass::DonorFlank
            } else if boundary.side.eq_ignore_ascii_case("acceptor") {
                AttractRegionClass::AcceptorFlank
            } else {
                continue;
            };
            let distance = Self::attract_interval_distance_bp(
                interval_start_1based,
                interval_end_1based,
                boundary.position_1based,
            );
            if distance > flank_bp {
                continue;
            }
            match best {
                Some((best_distance, _)) if best_distance <= distance => {}
                _ => best = Some((distance, class)),
            }
        }
        best.map(|(_, class)| class).unwrap_or(default_region)
    }

    fn attract_pfm_counts(pfm: &crate::attract_motifs::AttractPfmRows) -> Option<Vec<[f64; 4]>> {
        let len = pfm.a.len();
        if len == 0 || pfm.c.len() != len || pfm.g.len() != len || pfm.t.len() != len {
            return None;
        }
        Some(
            (0..len)
                .map(|idx| [pfm.a[idx], pfm.c[idx], pfm.g[idx], pfm.t[idx]])
                .collect(),
        )
    }

    fn attract_pfm_consensus_bytes(pfm: &crate::attract_motifs::AttractPfmRows) -> Option<Vec<u8>> {
        let counts = Self::attract_pfm_counts(pfm)?;
        Some(
            counts
                .into_iter()
                .map(|row| {
                    let (best_idx, _) = row
                        .iter()
                        .enumerate()
                        .max_by(|a, b| a.1.total_cmp(b.1))
                        .unwrap_or((0, &row[0]));
                    [b'A', b'C', b'G', b'T'][best_idx]
                })
                .collect(),
        )
    }

    fn attract_windowed_submatrix_for_motif(
        motif_iupac: &str,
        pfm: &crate::attract_motifs::AttractPfmRows,
    ) -> Result<Option<(usize, Vec<[f64; 4]>)>, String> {
        let counts = Self::attract_pfm_counts(pfm).ok_or_else(|| {
            "linked PWM rows were malformed and could not be converted into a scoring matrix"
                .to_string()
        })?;
        let motif_len = motif_iupac.len();
        if motif_len == 0 || counts.len() <= motif_len {
            return Ok(None);
        }
        let consensus = Self::attract_pfm_consensus_bytes(pfm).ok_or_else(|| {
            "linked PWM rows were malformed and could not be summarized into a consensus"
                .to_string()
        })?;
        let motif_bytes = motif_iupac.as_bytes();
        let compatible_offsets = (0..=(consensus.len() - motif_len))
            .filter(|offset| Self::iupac_match_at(&consensus, motif_bytes, *offset))
            .collect::<Vec<_>>();
        match compatible_offsets.as_slice() {
            [offset] => Ok(Some((
                *offset,
                counts[*offset..(*offset + motif_len)].to_vec(),
            ))),
            [] => Err(format!(
                "linked PWM could not be anchored onto motif '{}' because no consensus-compatible subwindow was found",
                motif_iupac
            )),
            offsets => Err(format!(
                "linked PWM for motif '{}' had {} consensus-compatible subwindows ({:?}); keeping consensus-only matching to preserve provenance",
                motif_iupac,
                offsets.len(),
                offsets.iter().map(|offset| offset + 1).collect::<Vec<_>>()
            )),
        }
    }

    fn scan_attract_hits_in_segment(
        &self,
        dna: &DNAsequence,
        view: &SplicingExpertView,
        transcript: &SplicingTranscriptLane,
        range: &SplicingRange,
        default_region: AttractRegionClass,
        motifs: &[crate::attract_motifs::AttractMotifRecord],
        settings: &AttractSplicingEvidenceSettings,
        exact_species_normalized: Option<&str>,
    ) -> Vec<AttractSplicingEvidenceHitRow> {
        let start_1based = range.start_1based.min(range.end_1based);
        let end_1based = range.start_1based.max(range.end_1based);
        if start_1based == 0 || end_1based < start_1based {
            return vec![];
        }
        let raw_sequence =
            Self::sequence_slice_upper(dna, start_1based.saturating_sub(1), end_1based);
        if raw_sequence.is_empty() {
            return vec![];
        }
        let oriented_bytes = if transcript.strand.trim() == "-" {
            Self::reverse_complement_bytes(raw_sequence.as_bytes())
        } else {
            raw_sequence.as_bytes().to_vec()
        };
        let mut hits = Vec::<AttractSplicingEvidenceHitRow>::new();
        for motif in motifs {
            if motif.motif_iupac.is_empty() {
                continue;
            }
            if motif.quality_score.unwrap_or(0.0) < settings.minimum_quality_score {
                continue;
            }
            let exact_species_match = exact_species_normalized
                .map(|token| Self::normalized_species_token(&motif.organism) == token)
                .unwrap_or(false);
            let consensus_pattern = motif.motif_iupac.as_bytes();
            let motif_len = motif.motif_iupac.len();
            let mut row_warnings = Vec::<String>::new();
            let (matrix_counts, match_score_kind, mapping_policy_used, pfm_subwindow) =
                match settings.pwm_mapping_policy {
                    AttractPwmMappingPolicy::StrictSameLength
                        if motif.pfm_match_status == "exact_length" =>
                    {
                        (
                            motif.pfm.as_ref().and_then(Self::attract_pfm_counts),
                            "llr_bits",
                            AttractPwmMappingPolicy::StrictSameLength
                                .as_str()
                                .to_string(),
                            None,
                        )
                    }
                    AttractPwmMappingPolicy::WindowedSubmatrix
                        if motif.pfm_match_status == "exact_length" =>
                    {
                        (
                            motif.pfm.as_ref().and_then(Self::attract_pfm_counts),
                            "llr_bits",
                            AttractPwmMappingPolicy::WindowedSubmatrix
                                .as_str()
                                .to_string(),
                            Some((1usize, motif_len)),
                        )
                    }
                    AttractPwmMappingPolicy::WindowedSubmatrix
                        if motif.pfm_match_status == "matrix_id_length_mismatch" =>
                    {
                        match motif.pfm.as_ref().map(|pfm| {
                            Self::attract_windowed_submatrix_for_motif(&motif.motif_iupac, pfm)
                        }) {
                            Some(Ok(Some((start_offset, counts)))) => (
                                Some(counts),
                                "llr_bits_windowed",
                                AttractPwmMappingPolicy::WindowedSubmatrix
                                    .as_str()
                                    .to_string(),
                                Some((start_offset + 1, start_offset + motif_len)),
                            ),
                            Some(Ok(None)) => {
                                row_warnings.push(
                                    "windowed PWM mapping was requested but the linked matrix was not longer than the motif; falling back to consensus-only matching".to_string(),
                                );
                                (
                                    None,
                                    "exact_match_bp",
                                    AttractPwmMappingPolicy::WindowedSubmatrix
                                        .as_str()
                                        .to_string(),
                                    None,
                                )
                            }
                            Some(Err(err)) => {
                                row_warnings.push(format!(
                                    "windowed PWM mapping fell back to consensus-only matching: {err}"
                                ));
                                (
                                    None,
                                    "exact_match_bp",
                                    AttractPwmMappingPolicy::WindowedSubmatrix
                                        .as_str()
                                        .to_string(),
                                    None,
                                )
                            }
                            None => (
                                None,
                                "exact_match_bp",
                                AttractPwmMappingPolicy::WindowedSubmatrix
                                    .as_str()
                                    .to_string(),
                                None,
                            ),
                        }
                    }
                    _ => (
                        None,
                        "exact_match_bp",
                        settings.pwm_mapping_policy.as_str().to_string(),
                        None,
                    ),
                };
            let scored_offsets = if let Some(matrix_counts) = matrix_counts {
                let (llr_matrix, _true_log_odds_matrix) =
                    Self::prepare_scoring_matrices(&matrix_counts);
                let motif_len = llr_matrix.len();
                if oriented_bytes.len() < motif_len {
                    vec![]
                } else {
                    let mut scores = Vec::<(usize, f64)>::new();
                    let mut all_scores = Vec::<f64>::new();
                    for offset in 0..=(oriented_bytes.len() - motif_len) {
                        let window = &oriented_bytes[offset..offset + motif_len];
                        if let Some(score) = Self::score_matrix_window(window, &llr_matrix) {
                            scores.push((offset, score));
                            all_scores.push(score);
                        }
                    }
                    all_scores.sort_by(|a, b| a.total_cmp(b));
                    scores
                        .into_iter()
                        .filter_map(|(offset, score)| {
                            let quantile = Self::empirical_quantile(&all_scores, score);
                            (Self::iupac_match_at(&oriented_bytes, consensus_pattern, offset)
                                && quantile >= settings.minimum_match_quantile)
                                .then_some((offset, motif_len, score, Some(quantile)))
                        })
                        .collect::<Vec<_>>()
                }
            } else {
                if oriented_bytes.len() < motif_len {
                    vec![]
                } else {
                    (0..=(oriented_bytes.len() - motif_len))
                        .filter(|offset| {
                            Self::iupac_match_at(&oriented_bytes, consensus_pattern, *offset)
                        })
                        .map(|offset| (offset, motif_len, motif_len as f64, None))
                        .collect::<Vec<_>>()
                }
            };
            for (offset, motif_len, match_score, match_score_quantile) in scored_offsets {
                let (genomic_start_1based, genomic_end_1based) = if transcript.strand.trim() == "-"
                {
                    let genomic_end = end_1based.saturating_sub(offset);
                    let genomic_start = genomic_end.saturating_sub(motif_len.saturating_sub(1));
                    (genomic_start, genomic_end)
                } else {
                    let genomic_start = start_1based.saturating_add(offset);
                    let genomic_end = genomic_start.saturating_add(motif_len.saturating_sub(1));
                    (genomic_start, genomic_end)
                };
                let region_class = Self::classify_attract_region_for_interval(
                    view,
                    transcript.transcript_feature_id,
                    genomic_start_1based,
                    genomic_end_1based,
                    default_region,
                    settings.boundary_flank_bp,
                );
                hits.push(AttractSplicingEvidenceHitRow {
                    transcript_feature_id: transcript.transcript_feature_id,
                    transcript_id: transcript.transcript_id.clone(),
                    transcript_label: transcript.label.clone(),
                    transcript_strand: transcript.strand.clone(),
                    gene_name: motif.gene_name.clone(),
                    organism: motif.organism.clone(),
                    matrix_id: motif.matrix_id.clone(),
                    motif_iupac: motif.motif_iupac.clone(),
                    model_kind: motif.model_kind.clone(),
                    region_class,
                    region_start_1based: genomic_start_1based,
                    region_end_1based: genomic_end_1based,
                    region_local_start_1based: offset.saturating_add(1),
                    region_local_end_1based: offset.saturating_add(motif_len),
                    matched_sequence: String::from_utf8_lossy(
                        &oriented_bytes[offset..offset + motif_len],
                    )
                    .to_string(),
                    match_score,
                    match_score_kind: match_score_kind.to_string(),
                    match_score_quantile,
                    quality_score: motif.quality_score.unwrap_or(0.0),
                    exact_species_match,
                    pwm_mapping_status: motif.pfm_match_status.clone(),
                    mapping_policy_used: mapping_policy_used.clone(),
                    pfm_subwindow_start_1based: pfm_subwindow.map(|(start, _)| start),
                    pfm_subwindow_end_1based: pfm_subwindow.map(|(_, end)| end),
                    warnings: row_warnings.clone(),
                });
            }
        }
        hits
    }

    pub fn inspect_splicing_attract_evidence(
        &self,
        seq_id: &str,
        feature_id: usize,
        settings: &AttractSplicingEvidenceSettings,
    ) -> Result<AttractSplicingEvidenceView, EngineError> {
        self.inspect_splicing_attract_evidence_internal(seq_id, feature_id, settings, true)
    }

    fn inspect_splicing_attract_evidence_internal(
        &self,
        seq_id: &str,
        feature_id: usize,
        settings: &AttractSplicingEvidenceSettings,
        allow_alternate_summary: bool,
    ) -> Result<AttractSplicingEvidenceView, EngineError> {
        let motifs = attract_motifs::all_motifs();
        if motifs.is_empty() {
            return Err(EngineError {
                code: ErrorCode::NotFound,
                message: "No ATtRACT runtime snapshot is active yet. Run `resources sync-attract ATtRACT.zip` first.".to_string(),
                cause_chain: vec![],});
        }
        let view = self.build_splicing_expert_view(seq_id, feature_id, settings.scope)?;
        let dna = self
            .state
            .sequences
            .get(seq_id)
            .ok_or_else(|| EngineError {
                code: ErrorCode::NotFound,
                message: format!("Sequence '{seq_id}' not found"),

                cause_chain: vec![],
            })?;
        let requested_organism = settings
            .requested_organism
            .as_deref()
            .map(str::trim)
            .filter(|value| !value.is_empty())
            .map(|value| value.to_string())
            .or_else(|| Self::sequence_source_organism(dna));
        let normalized_requested = requested_organism
            .as_deref()
            .map(Self::normalized_species_token)
            .filter(|value| !value.is_empty());

        let exact_species_matches = normalized_requested
            .as_deref()
            .map(|token| {
                motifs
                    .iter()
                    .filter(|motif| Self::normalized_species_token(&motif.organism) == *token)
                    .cloned()
                    .collect::<Vec<_>>()
            })
            .unwrap_or_default();
        let (motifs_for_scan, species_match_mode, mut warnings) = if !exact_species_matches
            .is_empty()
        {
            (
                exact_species_matches,
                AttractSpeciesMatchMode::ExactOrganism,
                vec![],
            )
        } else if normalized_requested.is_some() && settings.allow_species_fallback {
            (
                motifs.clone(),
                AttractSpeciesMatchMode::FallbackAllCompatible,
                vec![format!(
                    "No exact ATtRACT organism match was found for '{}'; falling back to all normalized ATtRACT entries.",
                    requested_organism.as_deref().unwrap_or("")
                )],
            )
        } else if normalized_requested.is_some() {
            (
                vec![],
                AttractSpeciesMatchMode::ExactOrganism,
                vec![format!(
                    "No exact ATtRACT organism match was found for '{}' and species fallback is disabled.",
                    requested_organism.as_deref().unwrap_or("")
                )],
            )
        } else {
            (
                motifs.clone(),
                AttractSpeciesMatchMode::ExactOrganism,
                vec![],
            )
        };

        let mut hit_rows = Vec::<AttractSplicingEvidenceHitRow>::new();
        let mut scanned_transcripts = 0usize;
        let mut scanned_windows = 0usize;
        for transcript in &view.transcripts {
            if settings.transcript_strand_only && transcript.strand.trim() != view.strand.trim() {
                continue;
            }
            scanned_transcripts += 1;
            for exon in &transcript.exons {
                scanned_windows += 1;
                hit_rows.extend(self.scan_attract_hits_in_segment(
                    dna,
                    &view,
                    transcript,
                    exon,
                    AttractRegionClass::ExonBody,
                    &motifs_for_scan,
                    settings,
                    normalized_requested.as_deref(),
                ));
            }
            for intron in &transcript.introns {
                scanned_windows += 1;
                hit_rows.extend(self.scan_attract_hits_in_segment(
                    dna,
                    &view,
                    transcript,
                    intron,
                    AttractRegionClass::IntronBody,
                    &motifs_for_scan,
                    settings,
                    normalized_requested.as_deref(),
                ));
            }
        }
        if scanned_transcripts == 0 {
            warnings.push(
                "No transcripts remained after applying the transcript-strand filter.".to_string(),
            );
        }
        hit_rows.sort_by(|a, b| {
            a.region_start_1based
                .cmp(&b.region_start_1based)
                .then_with(|| a.region_end_1based.cmp(&b.region_end_1based))
                .then_with(|| a.gene_name.cmp(&b.gene_name))
                .then_with(|| a.matrix_id.cmp(&b.matrix_id))
                .then_with(|| a.transcript_id.cmp(&b.transcript_id))
        });

        #[derive(Default)]
        struct SummaryAccum {
            gene_name: String,
            organism: String,
            matrix_id: String,
            motif_iupac: String,
            model_kind: String,
            hit_count: usize,
            strongest_score: f64,
            strongest_score_kind: String,
            strongest_score_quantile: Option<f64>,
            max_quality_score: f64,
            exon_body_hits: usize,
            donor_flank_hits: usize,
            acceptor_flank_hits: usize,
            intron_body_hits: usize,
            exact_length_pwm_hits: usize,
            windowed_pwm_hits: usize,
            consensus_only_hits: usize,
            supporting_transcript_ids: BTreeSet<String>,
        }

        let mut summary = BTreeMap::<(String, String, String), SummaryAccum>::new();
        for hit in &hit_rows {
            let key = (
                hit.gene_name.to_ascii_uppercase(),
                hit.organism.to_ascii_uppercase(),
                hit.matrix_id.to_ascii_uppercase(),
            );
            let entry = summary.entry(key).or_insert_with(|| SummaryAccum {
                gene_name: hit.gene_name.clone(),
                organism: hit.organism.clone(),
                matrix_id: hit.matrix_id.clone(),
                motif_iupac: hit.motif_iupac.clone(),
                model_kind: hit.model_kind.clone(),
                ..Default::default()
            });
            entry.hit_count += 1;
            if entry.hit_count == 1 || hit.match_score > entry.strongest_score {
                entry.strongest_score = hit.match_score;
                entry.strongest_score_kind = hit.match_score_kind.clone();
                entry.strongest_score_quantile = hit.match_score_quantile;
            }
            entry.max_quality_score = entry.max_quality_score.max(hit.quality_score);
            entry
                .supporting_transcript_ids
                .insert(hit.transcript_id.clone());
            match hit.match_score_kind.as_str() {
                "llr_bits" => entry.exact_length_pwm_hits += 1,
                "llr_bits_windowed" => entry.windowed_pwm_hits += 1,
                _ => entry.consensus_only_hits += 1,
            }
            match hit.region_class {
                AttractRegionClass::ExonBody => entry.exon_body_hits += 1,
                AttractRegionClass::DonorFlank => entry.donor_flank_hits += 1,
                AttractRegionClass::AcceptorFlank => entry.acceptor_flank_hits += 1,
                AttractRegionClass::IntronBody => entry.intron_body_hits += 1,
            }
        }
        let summary_rows = summary
            .into_values()
            .map(|row| AttractSplicingEvidenceSummaryRow {
                gene_name: row.gene_name,
                organism: row.organism,
                matrix_id: row.matrix_id,
                motif_iupac: row.motif_iupac,
                model_kind: row.model_kind,
                hit_count: row.hit_count,
                strongest_score: row.strongest_score,
                strongest_score_kind: row.strongest_score_kind,
                strongest_score_quantile: row.strongest_score_quantile,
                max_quality_score: row.max_quality_score,
                exon_body_hits: row.exon_body_hits,
                donor_flank_hits: row.donor_flank_hits,
                acceptor_flank_hits: row.acceptor_flank_hits,
                intron_body_hits: row.intron_body_hits,
                exact_length_pwm_hits: row.exact_length_pwm_hits,
                windowed_pwm_hits: row.windowed_pwm_hits,
                consensus_only_hits: row.consensus_only_hits,
                supporting_transcript_ids: row.supporting_transcript_ids.into_iter().collect(),
            })
            .collect::<Vec<_>>();
        let resource_status = crate::resource_status::resource_catalog_status();
        let pwm_scored_hit_count = hit_rows
            .iter()
            .filter(|row| {
                row.match_score_kind == "llr_bits" || row.match_score_kind == "llr_bits_windowed"
            })
            .count();
        let exact_length_pwm_hit_count = hit_rows
            .iter()
            .filter(|row| row.match_score_kind == "llr_bits")
            .count();
        let windowed_pwm_hit_count = hit_rows
            .iter()
            .filter(|row| row.match_score_kind == "llr_bits_windowed")
            .count();
        let consensus_hit_count = hit_rows.len().saturating_sub(pwm_scored_hit_count);
        let mut output = AttractSplicingEvidenceView {
            schema: ATTRACT_SPLICING_EVIDENCE_SCHEMA.to_string(),
            seq_id: seq_id.to_string(),
            target_feature_id: feature_id,
            scope: settings.scope,
            group_label: view.group_label.clone(),
            target_strand: view.strand.clone(),
            settings: settings.clone(),
            requested_organism: requested_organism.clone(),
            resolved_organism: requested_organism,
            species_match_mode,
            scanned_transcript_count: scanned_transcripts,
            scanned_window_count: scanned_windows,
            unique_rbp_count: summary_rows.len(),
            hit_count: hit_rows.len(),
            pwm_scored_hit_count,
            exact_length_pwm_hit_count,
            windowed_pwm_hit_count,
            consensus_hit_count,
            active_resource_source: resource_status.attract.active_source,
            active_resource_item_count: resource_status.attract.active_item_count,
            active_resource_pwm_row_count: resource_status.attract.active_pwm_row_count,
            active_resource_consensus_only_row_count: resource_status
                .attract
                .active_consensus_only_row_count,
            active_resource_fingerprint: resource_status.attract.active_fingerprint,
            alternate_policy_summary: None,
            summary_rows,
            hit_rows,
            warnings,
        };
        if allow_alternate_summary && settings.compare_alternate_policy {
            let alternate_policy = match settings.pwm_mapping_policy {
                AttractPwmMappingPolicy::StrictSameLength => {
                    AttractPwmMappingPolicy::WindowedSubmatrix
                }
                AttractPwmMappingPolicy::WindowedSubmatrix => {
                    AttractPwmMappingPolicy::StrictSameLength
                }
            };
            let mut alternate_settings = settings.clone();
            alternate_settings.compare_alternate_policy = false;
            alternate_settings.pwm_mapping_policy = alternate_policy;
            let alternate = self.inspect_splicing_attract_evidence_internal(
                seq_id,
                feature_id,
                &alternate_settings,
                false,
            )?;
            output.alternate_policy_summary = Some(AttractSplicingEvidencePolicySummary {
                pwm_mapping_policy: alternate.settings.pwm_mapping_policy,
                unique_rbp_count: alternate.unique_rbp_count,
                hit_count: alternate.hit_count,
                pwm_scored_hit_count: alternate.pwm_scored_hit_count,
                exact_length_pwm_hit_count: alternate.exact_length_pwm_hit_count,
                windowed_pwm_hit_count: alternate.windowed_pwm_hit_count,
                consensus_hit_count: alternate.consensus_hit_count,
            });
        }
        Ok(output)
    }

    fn isoform_evidence_id_token(raw: &str) -> String {
        let token = raw
            .trim()
            .chars()
            .map(|ch| {
                if ch.is_ascii_alphanumeric() || matches!(ch, '.' | '_' | '-') {
                    ch
                } else {
                    '_'
                }
            })
            .collect::<String>();
        if token.is_empty() {
            "unknown".to_string()
        } else {
            token
        }
    }

    fn isoform_evidence_local_position_to_report_1based(
        anchor: Option<&SequenceGenomeAnchorSummary>,
        local_1based: usize,
    ) -> usize {
        let Some(anchor) = anchor else {
            return local_1based;
        };
        if anchor.strand == Some('-') {
            anchor
                .end_1based
                .saturating_sub(local_1based.saturating_sub(1))
        } else {
            anchor
                .start_1based
                .saturating_add(local_1based.saturating_sub(1))
        }
    }

    fn isoform_evidence_local_range_to_report_1based(
        anchor: Option<&SequenceGenomeAnchorSummary>,
        local_start_1based: usize,
        local_end_1based: usize,
    ) -> (usize, usize) {
        let a = Self::isoform_evidence_local_position_to_report_1based(anchor, local_start_1based);
        let b = Self::isoform_evidence_local_position_to_report_1based(anchor, local_end_1based);
        (a.min(b), a.max(b))
    }

    fn isoform_evidence_report_strand(local_strand: &str, anchor_strand: Option<char>) -> String {
        match (local_strand.trim(), anchor_strand) {
            ("+", Some('-')) => "-".to_string(),
            ("-", Some('-')) => "+".to_string(),
            ("+", _) => "+".to_string(),
            ("-", _) => "-".to_string(),
            _ => "?".to_string(),
        }
    }

    fn isoform_evidence_specificity(
        family_ids: &[String],
        total_family_count: usize,
    ) -> (String, GeneIsoformEvidenceComponent) {
        let classification = if family_ids.is_empty() || total_family_count == 0 {
            "unassigned"
        } else if family_ids.len() == total_family_count {
            "shared"
        } else if family_ids.len() == 1 {
            "family_unique"
        } else {
            "subset_specific"
        }
        .to_string();
        let status = if family_ids.is_empty() || total_family_count == 0 {
            IsoformEvidenceAssessmentStatus::NotEvaluated
        } else {
            IsoformEvidenceAssessmentStatus::Observed
        };
        let explanation = if family_ids.is_empty() {
            "No curated family mapping is available for this geometry object.".to_string()
        } else {
            format!(
                "Annotation set operation: present in {} of {} declared family/families ({}).",
                family_ids.len(),
                total_family_count,
                family_ids.join(", ")
            )
        };
        (
            classification.clone(),
            GeneIsoformEvidenceComponent {
                status,
                classification,
                explanation,
                ..Default::default()
            },
        )
    }

    fn isoform_evidence_components(
        specificity: GeneIsoformEvidenceComponent,
    ) -> GeneIsoformEvidenceComponents {
        let not_evaluated = |dimension: &str| GeneIsoformEvidenceComponent {
            status: IsoformEvidenceAssessmentStatus::NotEvaluated,
            classification: "not_evaluated".to_string(),
            explanation: format!("No {dimension} evidence source was supplied for this object."),
            ..Default::default()
        };
        GeneIsoformEvidenceComponents {
            specificity,
            abundance: not_evaluated("abundance"),
            responsiveness: not_evaluated("responsiveness"),
            assayability: not_evaluated("assayability"),
        }
    }

    fn isoform_evidence_attach_component(
        component: &mut GeneIsoformEvidenceComponent,
        evidence_id: &str,
        status: IsoformEvidenceAssessmentStatus,
        classification: &str,
        value: Option<f64>,
        unit: Option<&str>,
        condition: Option<&str>,
        explanation: &str,
    ) {
        component.measurements.push(GeneIsoformEvidenceMeasurement {
            evidence_id: evidence_id.to_string(),
            status,
            classification: classification.to_string(),
            condition: condition.map(str::to_string),
            value,
            unit: unit.map(str::to_string),
            explanation: explanation.to_string(),
        });
    }

    fn isoform_evidence_status_priority(status: IsoformEvidenceAssessmentStatus) -> u8 {
        match status {
            IsoformEvidenceAssessmentStatus::Observed => 4,
            IsoformEvidenceAssessmentStatus::Candidate => 3,
            IsoformEvidenceAssessmentStatus::ConstraintOnly => 2,
            IsoformEvidenceAssessmentStatus::Unknown => 1,
            IsoformEvidenceAssessmentStatus::NotEvaluated => 0,
        }
    }

    fn isoform_evidence_finalize_component(
        object_id: &str,
        dimension: &str,
        component: &mut GeneIsoformEvidenceComponent,
        warnings: &mut Vec<String>,
    ) {
        if component.measurements.is_empty() {
            return;
        }
        component.measurements.sort_by(|left, right| {
            left.condition
                .cmp(&right.condition)
                .then(left.unit.cmp(&right.unit))
                .then(left.evidence_id.cmp(&right.evidence_id))
                .then(left.classification.cmp(&right.classification))
                .then_with(|| match (left.value, right.value) {
                    (Some(left), Some(right)) => left.total_cmp(&right),
                    (Some(_), None) => std::cmp::Ordering::Less,
                    (None, Some(_)) => std::cmp::Ordering::Greater,
                    (None, None) => std::cmp::Ordering::Equal,
                })
        });
        component.measurements.dedup_by(|left, right| {
            left.evidence_id == right.evidence_id
                && left.status == right.status
                && left.classification == right.classification
                && left.condition == right.condition
                && left.unit == right.unit
                && left.value.map(f64::to_bits) == right.value.map(f64::to_bits)
                && left.explanation == right.explanation
        });
        component.evidence_ids = component
            .measurements
            .iter()
            .map(|measurement| measurement.evidence_id.clone())
            .collect();
        component.evidence_ids.sort();
        component.evidence_ids.dedup();
        component.status = component
            .measurements
            .iter()
            .map(|measurement| measurement.status)
            .max_by_key(|status| Self::isoform_evidence_status_priority(*status))
            .unwrap_or(IsoformEvidenceAssessmentStatus::NotEvaluated);

        let classifications = component
            .measurements
            .iter()
            .map(|measurement| measurement.classification.clone())
            .collect::<BTreeSet<_>>();
        let units = component
            .measurements
            .iter()
            .filter(|measurement| measurement.value.is_some())
            .filter_map(|measurement| measurement.unit.clone())
            .collect::<BTreeSet<_>>();
        let valued = component
            .measurements
            .iter()
            .filter(|measurement| measurement.value.is_some())
            .collect::<Vec<_>>();

        component.classification = if units.len() > 1 {
            "incompatible_measurement_units".to_string()
        } else if classifications.len() == 1 {
            classifications.iter().next().cloned().unwrap_or_default()
        } else {
            "multiple_source_measurements".to_string()
        };
        component.value = (valued.len() == 1).then(|| valued[0].value).flatten();
        component.unit = if units.len() == 1 {
            units.iter().next().cloned()
        } else {
            None
        };
        let explanations = component
            .measurements
            .iter()
            .map(|measurement| measurement.explanation.clone())
            .collect::<BTreeSet<_>>();
        component.explanation = explanations.into_iter().collect::<Vec<_>>().join(" ");
        if units.len() > 1 {
            warnings.push(format!(
                "Evidence component '{dimension}' for '{object_id}' retains incompatible units ({}) as separate measurements; no numeric summary was inferred.",
                units.into_iter().collect::<Vec<_>>().join(", ")
            ));
        }
    }

    fn isoform_evidence_recommendation(
        specificity_class: &str,
        components: &GeneIsoformEvidenceComponents,
    ) -> GeneIsoformRecommendation {
        let evaluated = |status| {
            matches!(
                status,
                IsoformEvidenceAssessmentStatus::Observed
                    | IsoformEvidenceAssessmentStatus::Candidate
                    | IsoformEvidenceAssessmentStatus::ConstraintOnly
            )
        };
        let recommended_use = match specificity_class {
            "shared" => "routine_common_region_screen",
            "family_unique" | "subset_specific" => "isoform_discrimination",
            _ => "manual_review",
        }
        .to_string();
        let (tier, rule) = if evaluated(components.assayability.status) {
            (
                GeneIsoformRecommendationTier::AssayReady,
                "assayability evidence is available; review specificity and all source measurements before selection",
            )
        } else if evaluated(components.responsiveness.status)
            || evaluated(components.abundance.status)
        {
            (
                GeneIsoformRecommendationTier::EvidencePrioritized,
                "annotation specificity plus abundance or responsiveness evidence is available; assay design remains required",
            )
        } else if evaluated(components.specificity.status) {
            (
                GeneIsoformRecommendationTier::AnnotationCandidate,
                "annotation establishes transcript-family scope, but no experimental prioritization or assay candidate is attached",
            )
        } else {
            (
                GeneIsoformRecommendationTier::NotEvaluated,
                "insufficient annotation or evidence is available for rule-based triage",
            )
        };
        let mut evidence_ids = [
            &components.abundance,
            &components.responsiveness,
            &components.assayability,
        ]
        .into_iter()
        .flat_map(|component| component.evidence_ids.iter().cloned())
        .collect::<Vec<_>>();
        evidence_ids.sort();
        evidence_ids.dedup();
        GeneIsoformRecommendation {
            tier,
            recommended_use,
            rule: rule.to_string(),
            evidence_ids,
        }
    }

    fn isoform_evidence_parse_range(raw: &str) -> Option<(usize, usize)> {
        let normalized = raw.trim().replace('-', "..");
        let (start, end) = normalized.split_once("..")?;
        let start = start.trim().parse::<usize>().ok()?;
        let end = end.trim().parse::<usize>().ok()?;
        (start > 0 && end >= start).then_some((start, end))
    }

    fn isoform_evidence_junction_from_assay_label(raw: &str) -> Option<(usize, usize)> {
        let numbers = Regex::new(r"\d+")
            .ok()?
            .find_iter(raw)
            .filter_map(|value| value.as_str().parse::<usize>().ok())
            .collect::<Vec<_>>();
        if numbers.len() < 4 {
            return None;
        }
        let left = (numbers[0], numbers[1]);
        let right = (numbers[2], numbers[3]);
        if left.1 < right.0 {
            Some((left.1.saturating_add(1), right.0.saturating_sub(1)))
        } else if right.1 < left.0 {
            Some((right.1.saturating_add(1), left.0.saturating_sub(1)))
        } else {
            None
        }
    }

    fn isoform_evidence_file_provenance(
        source_kind: &str,
        source_id: &str,
        schema: Option<&str>,
        path: &str,
        bytes: &[u8],
    ) -> GeneIsoformEvidenceProvenanceSource {
        GeneIsoformEvidenceProvenanceSource {
            source_kind: source_kind.to_string(),
            source_id: source_id.to_string(),
            schema: schema.map(str::to_string),
            path: Some(path.to_string()),
            sha256: Some(crate::digest_utils::sha256_prefixed_bytes(bytes)),
        }
    }

    fn isoform_evidence_occupancy_lanes(
        &self,
        dna: &DNAsequence,
        local_start_1based: usize,
        local_end_1based: usize,
        anchor: Option<&SequenceGenomeAnchorSummary>,
        requested_track_names: &[String],
        warnings: &mut Vec<String>,
    ) -> Vec<GeneIsoformOccupancyLane> {
        let requested = requested_track_names
            .iter()
            .map(|value| value.trim().to_string())
            .filter(|value| !value.is_empty())
            .collect::<Vec<_>>();
        if requested.is_empty() {
            return vec![];
        }

        let include_all = requested.iter().any(|value| value == "*");
        let requested_order = requested
            .iter()
            .filter(|value| value.as_str() != "*")
            .enumerate()
            .map(|(index, value)| (value.to_ascii_lowercase(), index))
            .collect::<BTreeMap<_, _>>();
        let mut overlays = self.summarize_tfbs_score_track_overlay_tracks(
            dna,
            local_start_1based.saturating_sub(1),
            local_end_1based,
        );
        overlays.retain(|track| {
            include_all
                || requested_order.contains_key(&track.track_name.trim().to_ascii_lowercase())
        });
        overlays.sort_by(|left, right| {
            let left_order = requested_order
                .get(&left.track_name.trim().to_ascii_lowercase())
                .copied()
                .unwrap_or(usize::MAX);
            let right_order = requested_order
                .get(&right.track_name.trim().to_ascii_lowercase())
                .copied()
                .unwrap_or(usize::MAX);
            left_order
                .cmp(&right_order)
                .then(left.display_label.cmp(&right.display_label))
                .then(left.source_path.cmp(&right.source_path))
        });

        if !include_all {
            let found = overlays
                .iter()
                .map(|track| track.track_name.trim().to_ascii_lowercase())
                .collect::<BTreeSet<_>>();
            for requested_name in requested.iter().filter(|value| value.as_str() != "*") {
                if !found.contains(&requested_name.to_ascii_lowercase()) {
                    warnings.push(format!(
                        "Occupancy track '{}' has no projected BED/BigWig interval in the inspected gene span.",
                        requested_name
                    ));
                }
            }
        }

        overlays
            .into_iter()
            .map(|track| {
                let source_token = track
                    .source_file_name
                    .as_deref()
                    .unwrap_or(&track.track_name);
                let lane_identity = format!(
                    "{}\u{1f}{}",
                    track.track_name,
                    track.source_path.as_deref().unwrap_or(source_token)
                );
                let lane_digest =
                    crate::digest_utils::sha256_prefixed_bytes(lane_identity.as_bytes());
                let lane_digest_short = lane_digest
                    .rsplit(':')
                    .next()
                    .unwrap_or(&lane_digest)
                    .chars()
                    .take(12)
                    .collect::<String>();
                let lane_id = format!(
                    "OCC:{}:{}:{}",
                    Self::isoform_evidence_id_token(&track.track_name),
                    Self::isoform_evidence_id_token(source_token),
                    lane_digest_short
                );
                let mut min_score: Option<f64> = None;
                let mut max_score: Option<f64> = None;
                let intervals = track
                    .intervals
                    .into_iter()
                    .enumerate()
                    .map(|(interval_index, interval)| {
                        if let Some(score) = interval.score.filter(|value| value.is_finite()) {
                            min_score = Some(min_score.map_or(score, |current| current.min(score)));
                            max_score = Some(max_score.map_or(score, |current| current.max(score)));
                        }
                        let local_start_1based = interval.start_0based.saturating_add(1);
                        let local_end_1based = interval.end_0based_exclusive;
                        let (genomic_start_1based, genomic_end_1based) =
                            Self::isoform_evidence_local_range_to_report_1based(
                                anchor,
                                local_start_1based,
                                local_end_1based,
                            );
                        GeneIsoformOccupancyInterval {
                            interval_id: format!(
                                "{}:{}-{}:{}",
                                lane_id,
                                genomic_start_1based,
                                genomic_end_1based,
                                interval_index + 1
                            ),
                            local_start_1based,
                            local_end_1based,
                            genomic_start_1based,
                            genomic_end_1based,
                            label: interval.label,
                            score: interval.score,
                            strand: interval.strand,
                        }
                    })
                    .collect::<Vec<_>>();
                GeneIsoformOccupancyLane {
                    lane_id,
                    track_name: track.track_name,
                    display_label: track.display_label,
                    source_kind: track.source_kind,
                    source_path: track.source_path,
                    interval_count: intervals.len(),
                    min_score,
                    max_score,
                    intervals,
                }
            })
            .collect()
    }

    pub(super) fn build_gene_isoform_evidence_report(
        &self,
        seq_id: &str,
        request: &GeneIsoformEvidenceRequest,
    ) -> Result<GeneIsoformEvidenceReport, EngineError> {
        if request.panel_id.trim().is_empty() {
            return Err(EngineError {
                code: ErrorCode::InvalidInput,
                message: "isoform-evidence PANEL_ID must not be empty".to_string(),
                cause_chain: vec![],
            });
        }
        let panel_record = self.get_isoform_panel_record(seq_id, &request.panel_id)?;
        let mut architecture = self.build_isoform_architecture_expert_view_from_resource(
            seq_id,
            &panel_record.panel_id,
            &panel_record.resource,
            false,
        )?;
        let seed_feature_id = architecture
            .transcript_lanes
            .iter()
            .find_map(|lane| lane.transcript_feature_id)
            .ok_or_else(|| EngineError {
                code: ErrorCode::NotFound,
                message: format!(
                    "Isoform panel '{}' has no mapped transcript that can seed splicing geometry",
                    request.panel_id
                ),
                cause_chain: vec![],
            })?;
        let splicing = self.build_splicing_expert_view(
            seq_id,
            seed_feature_id,
            SplicingScopePreset::TargetGroupTargetStrand,
        )?;
        let anchor = self.sequence_genome_anchor_summary(seq_id).ok();
        let coordinate_frame = if anchor.is_some() {
            "genome_anchor"
        } else {
            "local_sequence"
        }
        .to_string();
        let assembly = anchor
            .as_ref()
            .map(|value| value.genome_id.clone())
            .unwrap_or_else(|| format!("local:{}", Self::isoform_evidence_id_token(seq_id)));
        let assembly_token = Self::isoform_evidence_id_token(&assembly);
        let chromosome = anchor.as_ref().map(|value| value.chromosome.clone());
        let gene_strand = Self::isoform_evidence_report_strand(
            &splicing.strand,
            anchor.as_ref().and_then(|value| value.strand),
        );
        let (region_start_1based, region_end_1based) =
            Self::isoform_evidence_local_range_to_report_1based(
                anchor.as_ref(),
                splicing.region_start_1based,
                splicing.region_end_1based,
            );

        let mut warnings = architecture.warnings.clone();
        if anchor.is_none() {
            warnings.push(
                "No genome anchor is available; EXF/JCT ids use local sequence coordinates and are not cross-sequence genomic identities."
                    .to_string(),
            );
        }
        if let (Some(panel_assembly), Some(anchor)) =
            (panel_record.resource.assembly.as_deref(), anchor.as_ref())
            && !panel_assembly.trim().is_empty()
            && !anchor
                .genome_id
                .to_ascii_lowercase()
                .contains(&panel_assembly.trim().to_ascii_lowercase())
            && !panel_assembly
                .trim()
                .to_ascii_lowercase()
                .contains(&anchor.genome_id.to_ascii_lowercase())
        {
            warnings.push(format!(
                "Panel assembly '{}' differs from sequence anchor '{}'; review coordinate provenance.",
                panel_assembly, anchor.genome_id
            ));
        }

        let mut family_ids_by_feature = BTreeMap::<usize, Vec<String>>::new();
        let mut family_ids_by_transcript = BTreeMap::<String, Vec<String>>::new();
        for lane in &architecture.transcript_lanes {
            if let Some(feature_id) = lane.transcript_feature_id {
                family_ids_by_feature
                    .entry(feature_id)
                    .or_default()
                    .push(lane.isoform_id.clone());
            }
            if let Some(transcript_id) = lane.transcript_id.as_ref() {
                family_ids_by_transcript
                    .entry(transcript_id.clone())
                    .or_default()
                    .push(lane.isoform_id.clone());
            }
        }
        for values in family_ids_by_feature.values_mut() {
            values.sort();
            values.dedup();
        }
        for values in family_ids_by_transcript.values_mut() {
            values.sort();
            values.dedup();
        }

        let mut families = panel_record
            .resource
            .isoforms
            .iter()
            .map(|isoform| GeneIsoformFamilyRow {
                family_id: isoform.isoform_id.clone(),
                label: isoform
                    .label
                    .clone()
                    .unwrap_or_else(|| isoform.isoform_id.clone()),
                transcript_ids: isoform.transcript_ids.clone(),
                aliases: vec![],
                mapped_transcript_count: architecture
                    .transcript_lanes
                    .iter()
                    .filter(|lane| lane.isoform_id == isoform.isoform_id && lane.mapped)
                    .count(),
            })
            .collect::<Vec<_>>();
        families.sort_by(|a, b| a.family_id.cmp(&b.family_id));
        let total_family_count = families.len();

        let mut exon_id_by_local_range = BTreeMap::<(usize, usize), String>::new();
        let mut exon_families = Vec::new();
        for (exon_index, exon) in splicing.unique_exons.iter().enumerate() {
            let (start_1based, end_1based) = Self::isoform_evidence_local_range_to_report_1based(
                anchor.as_ref(),
                exon.start_1based,
                exon.end_1based,
            );
            let exon_family_id = format!(
                "EXF:{}:{}-{}:{}",
                assembly_token, start_1based, end_1based, gene_strand
            );
            exon_id_by_local_range
                .insert((exon.start_1based, exon.end_1based), exon_family_id.clone());
            let mut transcript_ids = Vec::new();
            let mut family_ids = Vec::new();
            for matrix_row in &splicing.matrix_rows {
                if matrix_row
                    .exon_presence
                    .get(exon_index)
                    .copied()
                    .unwrap_or(false)
                {
                    transcript_ids.push(matrix_row.transcript_id.clone());
                    family_ids.extend(
                        family_ids_by_feature
                            .get(&matrix_row.transcript_feature_id)
                            .cloned()
                            .unwrap_or_default(),
                    );
                }
            }
            transcript_ids.sort();
            transcript_ids.dedup();
            family_ids.sort();
            family_ids.dedup();
            let (specificity_class, specificity) =
                Self::isoform_evidence_specificity(&family_ids, total_family_count);
            exon_families.push(GeneIsoformExonFamilyRow {
                exon_family_id,
                coordinate_frame: coordinate_frame.clone(),
                start_1based,
                end_1based,
                local_start_1based: exon.start_1based,
                local_end_1based: exon.end_1based,
                strand: gene_strand.clone(),
                annotation_model_count: exon.support_transcript_count,
                transcript_ids,
                family_ids,
                specificity_class,
                components: Self::isoform_evidence_components(specificity),
                recommendation: GeneIsoformRecommendation::default(),
            });
        }

        let mut transcripts = splicing
            .transcripts
            .iter()
            .map(|lane| {
                let mut exon_ids = lane
                    .exons
                    .iter()
                    .filter_map(|range| {
                        exon_id_by_local_range
                            .get(&(range.start_1based, range.end_1based))
                            .cloned()
                    })
                    .collect::<Vec<_>>();
                let mut genomic_ascending = exon_ids.clone();
                genomic_ascending.sort_by_key(|exon_id| {
                    exon_families
                        .iter()
                        .find(|exon| exon.exon_family_id == *exon_id)
                        .map(|exon| (exon.start_1based, exon.end_1based))
                        .unwrap_or((usize::MAX, usize::MAX))
                });
                if lane.strand == "-" {
                    exon_ids.reverse();
                }
                GeneIsoformTranscriptRow {
                    transcript_feature_id: lane.transcript_feature_id,
                    transcript_id: lane.transcript_id.clone(),
                    label: lane.label.clone(),
                    strand: Self::isoform_evidence_report_strand(
                        &lane.strand,
                        anchor.as_ref().and_then(|value| value.strand),
                    ),
                    family_ids: family_ids_by_feature
                        .get(&lane.transcript_feature_id)
                        .cloned()
                        .unwrap_or_default(),
                    exon_family_ids_5_to_3: exon_ids,
                    exon_family_ids_genomic_ascending: genomic_ascending,
                }
            })
            .collect::<Vec<_>>();
        transcripts.sort_by(|a, b| a.transcript_id.cmp(&b.transcript_id));

        let transcript_id_by_feature = splicing
            .transcripts
            .iter()
            .map(|lane| (lane.transcript_feature_id, lane.transcript_id.clone()))
            .collect::<BTreeMap<_, _>>();
        let mut junctions = Vec::new();
        for junction in &splicing.junctions {
            let local_low = junction.donor_1based.min(junction.acceptor_1based);
            let local_high = junction.donor_1based.max(junction.acceptor_1based);
            let (genomic_low, genomic_high) = Self::isoform_evidence_local_range_to_report_1based(
                anchor.as_ref(),
                local_low,
                local_high,
            );
            let junction_id = format!(
                "JCT:{}:{}-{}:{}",
                assembly_token, genomic_low, genomic_high, gene_strand
            );
            let mut transcript_ids = junction
                .transcript_feature_ids
                .iter()
                .filter_map(|feature_id| transcript_id_by_feature.get(feature_id).cloned())
                .collect::<Vec<_>>();
            transcript_ids.sort();
            transcript_ids.dedup();
            let mut family_ids = junction
                .transcript_feature_ids
                .iter()
                .flat_map(|feature_id| {
                    family_ids_by_feature
                        .get(feature_id)
                        .cloned()
                        .unwrap_or_default()
                })
                .collect::<Vec<_>>();
            family_ids.sort();
            family_ids.dedup();
            let transcript_donor_local = if splicing.strand == "-" {
                local_high
            } else {
                local_low
            };
            let transcript_acceptor_local = if splicing.strand == "-" {
                local_low
            } else {
                local_high
            };
            let (specificity_class, specificity) =
                Self::isoform_evidence_specificity(&family_ids, total_family_count);
            junctions.push(GeneIsoformJunctionRow {
                junction_id,
                coordinate_frame: coordinate_frame.clone(),
                genomic_low_1based: genomic_low,
                genomic_high_1based: genomic_high,
                local_low_1based: local_low,
                local_high_1based: local_high,
                transcript_donor_1based: Self::isoform_evidence_local_position_to_report_1based(
                    anchor.as_ref(),
                    transcript_donor_local,
                ),
                transcript_acceptor_1based: Self::isoform_evidence_local_position_to_report_1based(
                    anchor.as_ref(),
                    transcript_acceptor_local,
                ),
                strand: gene_strand.clone(),
                annotation_model_count: junction.support_transcript_count,
                transcript_ids,
                family_ids,
                specificity_class,
                components: Self::isoform_evidence_components(specificity),
                recommendation: GeneIsoformRecommendation::default(),
            });
        }
        junctions.sort_by(|a, b| a.junction_id.cmp(&b.junction_id));

        let dna = self
            .state
            .sequences
            .get(seq_id)
            .ok_or_else(|| EngineError {
                code: ErrorCode::NotFound,
                message: format!("Sequence '{}' not found", seq_id),
                cause_chain: vec![],
            })?;
        let (transcript_metrics, _) = self.gene_locus_transcript_metrics(
            seq_id,
            dna,
            &splicing,
            anchor.as_ref(),
            &mut warnings,
        );
        let occupancy_lanes = self.isoform_evidence_occupancy_lanes(
            dna,
            splicing.region_start_1based,
            splicing.region_end_1based,
            anchor.as_ref(),
            &request.occupancy_track_names,
            &mut warnings,
        );
        let occupancy_shared_abs_max_score = occupancy_lanes
            .iter()
            .flat_map(|lane| [lane.min_score, lane.max_score])
            .flatten()
            .map(f64::abs)
            .filter(|value| value.is_finite())
            .max_by(f64::total_cmp);

        let mut evidence_items = Vec::new();
        let mut assay_candidates = Vec::new();
        let mut provenance = vec![GeneIsoformEvidenceProvenanceSource {
            source_kind: "isoform_panel".to_string(),
            source_id: panel_record.panel_id.clone(),
            schema: Some(panel_record.resource.schema.clone()),
            path: (!panel_record.source_path.trim().is_empty())
                .then(|| panel_record.source_path.clone()),
            sha256: std::fs::read(&panel_record.source_path)
                .ok()
                .map(|bytes| crate::digest_utils::sha256_prefixed_bytes(&bytes)),
        }];
        provenance.push(GeneIsoformEvidenceProvenanceSource {
            source_kind: "sequence_annotation".to_string(),
            source_id: seq_id.to_string(),
            schema: None,
            path: None,
            sha256: None,
        });
        for lane in &occupancy_lanes {
            provenance.push(GeneIsoformEvidenceProvenanceSource {
                source_kind: "projected_occupancy_track".to_string(),
                source_id: lane.lane_id.clone(),
                schema: None,
                path: lane.source_path.clone(),
                sha256: None,
            });
            evidence_items.push(GeneIsoformEvidenceItem {
                evidence_id: lane.lane_id.clone(),
                source_kind: IsoformEvidenceSourceKind::OccupancyTrack,
                source_id: lane.track_name.clone(),
                status: IsoformEvidenceAssessmentStatus::Observed,
                support_count: Some(lane.interval_count),
                method: "Genome-anchored projected BED/BigWig intervals aligned to the transcript-model coordinate axis."
                    .to_string(),
                notes: vec![
                    "This is locus-level occupancy evidence; it is not assigned to abundance or responsiveness scores and does not identify a regulated isoform."
                        .to_string(),
                ],
                ..Default::default()
            });
        }

        let mut rna_report_ids = request.rna_read_report_ids.clone();
        rna_report_ids.sort();
        rna_report_ids.dedup();
        for report_id in rna_report_ids {
            let report = self.get_rna_read_report(&report_id)?;
            if report.seq_id != seq_id {
                warnings.push(format!(
                    "RNA-read report '{}' targets sequence '{}', not '{}'; it was not attached.",
                    report_id, report.seq_id, seq_id
                ));
                continue;
            }
            provenance.push(GeneIsoformEvidenceProvenanceSource {
                source_kind: "rna_read_report".to_string(),
                source_id: report.report_id.clone(),
                schema: Some(report.schema.clone()),
                path: Some(report.input_path.clone()),
                sha256: None,
            });
            for row in &report.exon_support_frequencies {
                if let Some(exon) = exon_families.iter_mut().find(|exon| {
                    exon.local_start_1based == row.start_1based
                        && exon.local_end_1based == row.end_1based
                }) {
                    let evidence_id = format!(
                        "rna:{}:exon:{}-{}",
                        report.report_id, row.start_1based, row.end_1based
                    );
                    evidence_items.push(GeneIsoformEvidenceItem {
                        evidence_id: evidence_id.clone(),
                        source_kind: IsoformEvidenceSourceKind::RnaRead,
                        source_id: report.report_id.clone(),
                        status: IsoformEvidenceAssessmentStatus::Observed,
                        target_ids: vec![exon.exon_family_id.clone()],
                        family_ids: exon.family_ids.clone(),
                        support_count: Some(row.support_read_count),
                        support_fraction: Some(row.support_fraction),
                        value: Some(row.support_fraction),
                        unit: Some("within_dataset_read_fraction".to_string()),
                        method: "exact exon geometry match to persisted RNA-read support row"
                            .to_string(),
                        notes: vec![
                            "Dataset-relative support; not an absolute cross-platform abundance measure."
                                .to_string(),
                        ],
                        ..Default::default()
                    });
                    Self::isoform_evidence_attach_component(
                        &mut exon.components.abundance,
                        &evidence_id,
                        IsoformEvidenceAssessmentStatus::Observed,
                        "dataset_relative_rna_read_support",
                        Some(row.support_fraction),
                        Some("read_fraction"),
                        None,
                        "Persisted RNA-read support matched this exon geometry.",
                    );
                }
            }
            for row in &report.junction_support_frequencies {
                let low = row.donor_1based.min(row.acceptor_1based);
                let high = row.donor_1based.max(row.acceptor_1based);
                if let Some(junction) = junctions.iter_mut().find(|junction| {
                    junction.local_low_1based == low && junction.local_high_1based == high
                }) {
                    let evidence_id = format!("rna:{}:junction:{}-{}", report.report_id, low, high);
                    evidence_items.push(GeneIsoformEvidenceItem {
                        evidence_id: evidence_id.clone(),
                        source_kind: IsoformEvidenceSourceKind::RnaRead,
                        source_id: report.report_id.clone(),
                        status: IsoformEvidenceAssessmentStatus::Observed,
                        target_ids: vec![junction.junction_id.clone()],
                        family_ids: junction.family_ids.clone(),
                        support_count: Some(row.support_read_count),
                        support_fraction: Some(row.support_fraction),
                        value: Some(row.support_fraction),
                        unit: Some("within_dataset_read_fraction".to_string()),
                        method: "normalized junction geometry match to persisted RNA-read support row"
                            .to_string(),
                        notes: vec![
                            "Annotation-model multiplicity is reported separately from experimental read support."
                                .to_string(),
                        ],
                        ..Default::default()
                    });
                    Self::isoform_evidence_attach_component(
                        &mut junction.components.abundance,
                        &evidence_id,
                        IsoformEvidenceAssessmentStatus::Observed,
                        "dataset_relative_rna_read_support",
                        Some(row.support_fraction),
                        Some("read_fraction"),
                        None,
                        "Persisted RNA-read support matched this junction geometry.",
                    );
                }
            }
        }

        let mut cdna_paths = request.cdna_est_resource_paths.clone();
        cdna_paths.sort();
        cdna_paths.dedup();
        let known_target_ids = exon_families
            .iter()
            .map(|row| row.exon_family_id.clone())
            .chain(junctions.iter().map(|row| row.junction_id.clone()))
            .collect::<BTreeSet<_>>();
        for path in cdna_paths {
            let bytes = std::fs::read(&path).map_err(|error| EngineError {
                code: ErrorCode::Io,
                message: format!("Could not read cDNA/EST evidence resource '{path}': {error}"),
                cause_chain: vec![],
            })?;
            let resource: CdnaEstEvidenceResource =
                serde_json::from_slice(&bytes).map_err(|error| EngineError {
                    code: ErrorCode::InvalidInput,
                    message: format!(
                        "Could not parse cDNA/EST evidence resource '{path}': {error}"
                    ),
                    cause_chain: vec![],
                })?;
            if resource.schema != CDNA_EST_EVIDENCE_RESOURCE_SCHEMA {
                return Err(EngineError {
                    code: ErrorCode::InvalidInput,
                    message: format!(
                        "cDNA/EST resource '{path}' has schema '{}', expected '{}'",
                        resource.schema, CDNA_EST_EVIDENCE_RESOURCE_SCHEMA
                    ),
                    cause_chain: vec![],
                });
            }
            provenance.push(Self::isoform_evidence_file_provenance(
                "cdna_est_resource",
                &resource.resource_id,
                Some(&resource.schema),
                &path,
                &bytes,
            ));
            warnings.extend(resource.warnings.clone());
            for record in resource.records {
                let mut coordinate_mismatches = Vec::new();
                if record
                    .assembly
                    .as_deref()
                    .is_some_and(|value| !value.trim().eq_ignore_ascii_case(&assembly))
                {
                    coordinate_mismatches.push(format!(
                        "assembly '{}' != '{}'",
                        record.assembly.as_deref().unwrap_or_default(),
                        assembly
                    ));
                }
                if let (Some(record_chromosome), Some(report_chromosome)) =
                    (record.chromosome.as_deref(), chromosome.as_deref())
                    && !record_chromosome
                        .trim()
                        .trim_start_matches("chr")
                        .eq_ignore_ascii_case(report_chromosome.trim().trim_start_matches("chr"))
                {
                    coordinate_mismatches.push(format!(
                        "chromosome '{}' != '{}'",
                        record_chromosome, report_chromosome
                    ));
                }
                if record
                    .strand
                    .as_deref()
                    .is_some_and(|value| value.trim() != gene_strand)
                {
                    coordinate_mismatches.push(format!(
                        "strand '{}' != '{}'",
                        record.strand.as_deref().unwrap_or_default(),
                        gene_strand
                    ));
                }
                let mut target_ids = record
                    .exon_family_ids
                    .iter()
                    .chain(record.junction_ids.iter())
                    .filter(|target_id| known_target_ids.contains(*target_id))
                    .cloned()
                    .collect::<Vec<_>>();
                target_ids.sort();
                target_ids.dedup();
                if !coordinate_mismatches.is_empty() {
                    warnings.push(format!(
                        "cDNA/EST evidence '{}' was not attached because its coordinate provenance differs: {}.",
                        record.evidence_id,
                        coordinate_mismatches.join(", ")
                    ));
                    target_ids.clear();
                }
                let missing = record
                    .exon_family_ids
                    .iter()
                    .chain(record.junction_ids.iter())
                    .filter(|target_id| !known_target_ids.contains(*target_id))
                    .cloned()
                    .collect::<Vec<_>>();
                if !missing.is_empty() {
                    warnings.push(format!(
                        "cDNA/EST evidence '{}' references geometry id(s) not present in this report: {}",
                        record.evidence_id,
                        missing.join(", ")
                    ));
                }
                let source_kind = match record.kind {
                    CdnaEstEvidenceKind::Cdna => IsoformEvidenceSourceKind::Cdna,
                    CdnaEstEvidenceKind::Est => IsoformEvidenceSourceKind::Est,
                    CdnaEstEvidenceKind::CuratedTranscript => {
                        IsoformEvidenceSourceKind::CuratedTranscript
                    }
                    CdnaEstEvidenceKind::Other => IsoformEvidenceSourceKind::OtherSequence,
                };
                evidence_items.push(GeneIsoformEvidenceItem {
                    evidence_id: record.evidence_id,
                    source_kind,
                    source_id: record.accession.unwrap_or(record.source),
                    status: if target_ids.is_empty() {
                        IsoformEvidenceAssessmentStatus::Unknown
                    } else {
                        IsoformEvidenceAssessmentStatus::Observed
                    },
                    target_ids,
                    support_count: Some(record.support_count),
                    method:
                        "resource-declared exon/junction support with explicit accession provenance"
                            .to_string(),
                    notes: record.notes,
                    ..Default::default()
                });
            }
        }

        let mut probe_paths = request.probe_evidence_paths.clone();
        probe_paths.sort();
        probe_paths.dedup();
        for path in probe_paths {
            let bytes = std::fs::read(&path).map_err(|error| EngineError {
                code: ErrorCode::Io,
                message: format!("Could not read probe evidence report '{path}': {error}"),
                cause_chain: vec![],
            })?;
            let report: ProbeRegionEvidenceInterpretationReport = serde_json::from_slice(&bytes)
                .map_err(|error| EngineError {
                    code: ErrorCode::InvalidInput,
                    message: format!("Could not parse probe evidence report '{path}': {error}"),
                    cause_chain: vec![],
                })?;
            if report.seq_id != seq_id {
                warnings.push(format!(
                    "Probe evidence report '{}' targets sequence '{}', not '{}'; it was not attached.",
                    path, report.seq_id, seq_id
                ));
                continue;
            }
            provenance.push(Self::isoform_evidence_file_provenance(
                "probe_evidence_report",
                &path,
                Some(&report.schema),
                &path,
                &bytes,
            ));
            warnings.extend(report.warnings.clone());
            for row in &report.evidence_rows {
                let has_junction_edges = row
                    .transcript_mappings
                    .iter()
                    .any(|mapping| !mapping.junction_spans.is_empty());
                let (probe_class, probe_classification_basis) =
                    GeneLocusProbeClass::classify(&row.level, &row.feature_id, has_junction_edges);
                let mut target_ids = Vec::new();
                for mapping in &row.transcript_mappings {
                    for span in &mapping.junction_spans {
                        let low = span.genomic_start_1based.min(span.genomic_end_1based);
                        let high = span.genomic_start_1based.max(span.genomic_end_1based);
                        target_ids.extend(
                            junctions
                                .iter()
                                .filter(|junction| {
                                    (junction.genomic_low_1based == low
                                        && junction.genomic_high_1based == high)
                                        || (span.local_start_1based
                                            == Some(junction.local_low_1based)
                                            && span.local_end_1based
                                                == Some(junction.local_high_1based))
                                })
                                .map(|junction| junction.junction_id.clone()),
                        );
                    }
                    for range in &mapping.exon_ranges_1based {
                        if let Some((start, end)) = Self::isoform_evidence_parse_range(range) {
                            target_ids.extend(
                                exon_families
                                    .iter()
                                    .filter(|exon| {
                                        (exon.start_1based == start && exon.end_1based == end)
                                            || (exon.local_start_1based == start
                                                && exon.local_end_1based == end)
                                    })
                                    .map(|exon| exon.exon_family_id.clone()),
                            );
                        }
                    }
                }
                target_ids.sort();
                target_ids.dedup();
                let mut family_ids = row
                    .overlapping_transcript_ids
                    .iter()
                    .flat_map(|transcript_id| {
                        family_ids_by_transcript
                            .get(transcript_id)
                            .cloned()
                            .unwrap_or_default()
                    })
                    .collect::<Vec<_>>();
                family_ids.sort();
                family_ids.dedup();
                let evidence_id = format!("probe:{}", row.evidence_id);
                let mut notes = vec![
                    "Array design/alignment constraint only; overlap does not establish isoform support or validation."
                        .to_string(),
                    format!("mapping_status={}", row.mapping_status),
                ];
                notes.extend(row.ambiguity_tags.clone());
                evidence_items.push(GeneIsoformEvidenceItem {
                    evidence_id: evidence_id.clone(),
                    source_kind: IsoformEvidenceSourceKind::ArrayProbe,
                    source_id: row.feature_id.clone(),
                    status: IsoformEvidenceAssessmentStatus::ConstraintOnly,
                    target_ids: target_ids.clone(),
                    family_ids,
                    value: row.logfc,
                    unit: row.logfc.map(|_| "logFC".to_string()),
                    condition: row.contrast.clone(),
                    probe_class: Some(probe_class),
                    probe_classification_basis: Some(probe_classification_basis),
                    method: "probe-region interpretation geometry mapping".to_string(),
                    notes,
                    ..Default::default()
                });
                if let Some(logfc) = row.logfc {
                    for target_id in target_ids {
                        if let Some(exon) = exon_families
                            .iter_mut()
                            .find(|exon| exon.exon_family_id == target_id)
                        {
                            Self::isoform_evidence_attach_component(
                                &mut exon.components.responsiveness,
                                &evidence_id,
                                IsoformEvidenceAssessmentStatus::Candidate,
                                "array_logfc_candidate",
                                Some(logfc),
                                Some("logFC"),
                                row.contrast.as_deref(),
                                "A projected array feature carries a contrast effect; geometry and ambiguity require review.",
                            );
                        }
                        if let Some(junction) = junctions
                            .iter_mut()
                            .find(|junction| junction.junction_id == target_id)
                        {
                            Self::isoform_evidence_attach_component(
                                &mut junction.components.responsiveness,
                                &evidence_id,
                                IsoformEvidenceAssessmentStatus::Candidate,
                                "array_logfc_candidate",
                                Some(logfc),
                                Some("logFC"),
                                row.contrast.as_deref(),
                                "A projected array feature carries a contrast effect; geometry and ambiguity require review.",
                            );
                        }
                    }
                }
            }
        }

        if let Some(path) = request
            .expression_tsv_path
            .as_deref()
            .map(str::trim)
            .filter(|value| !value.is_empty())
        {
            let bytes = std::fs::read(path).map_err(|error| EngineError {
                code: ErrorCode::Io,
                message: format!("Could not read isoform expression TSV '{path}': {error}"),
                cause_chain: vec![],
            })?;
            let matrix = self.load_isoform_expression_matrix_tsv(path, &architecture)?;
            architecture.expression_matrix = Some(matrix.clone());
            provenance.push(Self::isoform_evidence_file_provenance(
                "isoform_expression_matrix",
                path,
                None,
                path,
                &bytes,
            ));
            warnings.extend(matrix.warnings.clone());
            let digest = crate::digest_utils::sha256_hex_bytes(&bytes);
            for row in &matrix.rows {
                for (sample_index, (sample_label, value)) in matrix
                    .sample_labels
                    .iter()
                    .zip(row.values.iter())
                    .enumerate()
                {
                    let Some(value) = value else {
                        continue;
                    };
                    let evidence_id = format!(
                        "expression:{}:{}:{}",
                        &digest[..12.min(digest.len())],
                        row.isoform_id,
                        sample_index + 1
                    );
                    evidence_items.push(GeneIsoformEvidenceItem {
                        evidence_id: evidence_id.clone(),
                        source_kind: IsoformEvidenceSourceKind::Expression,
                        source_id: path.to_string(),
                        status: IsoformEvidenceAssessmentStatus::Observed,
                        family_ids: vec![row.isoform_id.clone()],
                        value: Some(*value),
                        unit: Some("input_value".to_string()),
                        condition: Some(sample_label.clone()),
                        method: "supplied isoform expression value".to_string(),
                        notes: vec![
                            "Values are comparable only within the supplied dataset unless its provenance states otherwise."
                                .to_string(),
                        ],
                        ..Default::default()
                    });
                    for exon in exon_families
                        .iter_mut()
                        .filter(|exon| exon.family_ids.contains(&row.isoform_id))
                    {
                        Self::isoform_evidence_attach_component(
                            &mut exon.components.abundance,
                            &evidence_id,
                            IsoformEvidenceAssessmentStatus::Observed,
                            "dataset_relative_expression",
                            Some(*value),
                            Some("input_value"),
                            Some(sample_label),
                            "A supplied expression value is associated through the curated isoform family.",
                        );
                    }
                    for junction in junctions
                        .iter_mut()
                        .filter(|junction| junction.family_ids.contains(&row.isoform_id))
                    {
                        Self::isoform_evidence_attach_component(
                            &mut junction.components.abundance,
                            &evidence_id,
                            IsoformEvidenceAssessmentStatus::Observed,
                            "dataset_relative_expression",
                            Some(*value),
                            Some("input_value"),
                            Some(sample_label),
                            "A supplied expression value is associated through the curated isoform family.",
                        );
                    }
                }
            }
        }

        let mut qpcr_report_ids = request.qpcr_report_ids.clone();
        qpcr_report_ids.sort();
        qpcr_report_ids.dedup();
        for report_id in qpcr_report_ids {
            let report = self.get_qpcr_design_report(&report_id)?;
            if report.template != seq_id {
                warnings.push(format!(
                    "qPCR report '{}' targets template '{}', not '{}'; it was not attached.",
                    report_id, report.template, seq_id
                ));
                continue;
            }
            provenance.push(GeneIsoformEvidenceProvenanceSource {
                source_kind: "qpcr_report".to_string(),
                source_id: report.report_id.clone(),
                schema: Some(report.schema.clone()),
                path: None,
                sha256: None,
            });
            for assay in &report.assays {
                let context = assay.transcript_context.as_ref();
                let mut target_junction_ids = context
                    .into_iter()
                    .flat_map(|context| context.covered_junction_labels.iter())
                    .filter_map(|label| Self::isoform_evidence_junction_from_assay_label(label))
                    .flat_map(|(low, high)| {
                        junctions
                            .iter()
                            .filter(move |junction| {
                                junction.local_low_1based == low
                                    && junction.local_high_1based == high
                            })
                            .map(|junction| junction.junction_id.clone())
                    })
                    .collect::<Vec<_>>();
                target_junction_ids.sort();
                target_junction_ids.dedup();
                let evidence_id = format!("qpcr:{}:assay:{}", report.report_id, assay.rank);
                let supported_transcript_ids = context
                    .map(|context| context.supported_transcript_ids.clone())
                    .unwrap_or_default();
                assay_candidates.push(GeneIsoformAssayCandidate {
                    qpcr_report_id: report.report_id.clone(),
                    assay_rank: assay.rank,
                    score: assay.score,
                    assay_class_label: context
                        .map(|context| context.assay_class_label.clone())
                        .unwrap_or_else(|| "general_qpcr_candidate".to_string()),
                    explanation: context
                        .map(|context| context.explanation.clone())
                        .unwrap_or_else(|| {
                            "Existing qPCR report candidate; no transcript-specific context was recorded."
                                .to_string()
                        }),
                    amplicon_length_bp: assay.amplicon_length_bp,
                    forward_sequence_5_to_3: assay.forward.sequence.clone(),
                    reverse_sequence_5_to_3: assay.reverse.sequence.clone(),
                    probe_sequence_5_to_3: assay.probe.sequence.clone(),
                    target_junction_ids: target_junction_ids.clone(),
                    supported_transcript_ids: supported_transcript_ids.clone(),
                    satisfies_requested_targeting: context
                        .is_some_and(|context| context.satisfies_requested_targeting),
                });
                let mut assay_family_ids = supported_transcript_ids
                    .iter()
                    .flat_map(|transcript_id| {
                        family_ids_by_transcript
                            .get(transcript_id)
                            .cloned()
                            .unwrap_or_default()
                    })
                    .collect::<Vec<_>>();
                assay_family_ids.sort();
                assay_family_ids.dedup();
                evidence_items.push(GeneIsoformEvidenceItem {
                    evidence_id: evidence_id.clone(),
                    source_kind: IsoformEvidenceSourceKind::QpcrAssay,
                    source_id: report.report_id.clone(),
                    status: IsoformEvidenceAssessmentStatus::Candidate,
                    target_ids: target_junction_ids.clone(),
                    family_ids: assay_family_ids,
                    value: Some(assay.score),
                    unit: Some("design_score".to_string()),
                    method: "thin adapter over persisted qPCR assay ranking".to_string(),
                    notes: vec![
                        "Candidate design only; wet-lab performance is not implied.".to_string(),
                    ],
                    ..Default::default()
                });
                for junction in junctions
                    .iter_mut()
                    .filter(|junction| target_junction_ids.contains(&junction.junction_id))
                {
                    Self::isoform_evidence_attach_component(
                        &mut junction.components.assayability,
                        &evidence_id,
                        IsoformEvidenceAssessmentStatus::Candidate,
                        "qpcr_candidate_available",
                        Some(assay.score),
                        Some("design_score"),
                        None,
                        "An existing qPCR report contains a candidate spanning this junction.",
                    );
                }
            }
        }

        for exon in &mut exon_families {
            Self::isoform_evidence_finalize_component(
                &exon.exon_family_id,
                "abundance",
                &mut exon.components.abundance,
                &mut warnings,
            );
            Self::isoform_evidence_finalize_component(
                &exon.exon_family_id,
                "responsiveness",
                &mut exon.components.responsiveness,
                &mut warnings,
            );
            Self::isoform_evidence_finalize_component(
                &exon.exon_family_id,
                "assayability",
                &mut exon.components.assayability,
                &mut warnings,
            );
            exon.recommendation =
                Self::isoform_evidence_recommendation(&exon.specificity_class, &exon.components);
        }
        for junction in &mut junctions {
            Self::isoform_evidence_finalize_component(
                &junction.junction_id,
                "abundance",
                &mut junction.components.abundance,
                &mut warnings,
            );
            Self::isoform_evidence_finalize_component(
                &junction.junction_id,
                "responsiveness",
                &mut junction.components.responsiveness,
                &mut warnings,
            );
            Self::isoform_evidence_finalize_component(
                &junction.junction_id,
                "assayability",
                &mut junction.components.assayability,
                &mut warnings,
            );
            junction.recommendation = Self::isoform_evidence_recommendation(
                &junction.specificity_class,
                &junction.components,
            );
        }
        warnings.sort();
        warnings.dedup();
        evidence_items.sort_by(|a, b| a.evidence_id.cmp(&b.evidence_id));
        assay_candidates.sort_by(|a, b| {
            a.qpcr_report_id
                .cmp(&b.qpcr_report_id)
                .then(a.assay_rank.cmp(&b.assay_rank))
        });
        provenance.sort_by(|a, b| {
            a.source_kind
                .cmp(&b.source_kind)
                .then(a.source_id.cmp(&b.source_id))
        });

        Ok(GeneIsoformEvidenceReport {
            schema: GENE_ISOFORM_EVIDENCE_SCHEMA.to_string(),
            seq_id: seq_id.to_string(),
            gene_symbol: panel_record.resource.gene_symbol.clone(),
            panel_id: panel_record.panel_id,
            annotation_release: request.annotation_release.clone(),
            assembly,
            chromosome,
            coordinate_frame,
            gene_strand,
            region_start_1based,
            region_end_1based,
            instruction: GENE_ISOFORM_EVIDENCE_INSTRUCTION.to_string(),
            splicing: Some(splicing),
            families,
            transcripts,
            transcript_metrics,
            exon_families,
            junctions,
            occupancy_lanes,
            occupancy_shared_abs_max_score,
            evidence_items,
            assay_candidates,
            provenance,
            warnings,
        })
    }

    fn gene_locus_score_kind(raw: &str) -> Result<TfbsScoreTrackValueKind, EngineError> {
        match raw.trim() {
            "llr_bits" => Ok(TfbsScoreTrackValueKind::LlrBits),
            "llr_quantile" => Ok(TfbsScoreTrackValueKind::LlrQuantile),
            "llr_background_quantile" => Ok(TfbsScoreTrackValueKind::LlrBackgroundQuantile),
            "llr_background_tail_log10" => Ok(TfbsScoreTrackValueKind::LlrBackgroundTailLog10),
            "true_log_odds_bits" => Ok(TfbsScoreTrackValueKind::TrueLogOddsBits),
            "true_log_odds_quantile" => Ok(TfbsScoreTrackValueKind::TrueLogOddsQuantile),
            "true_log_odds_background_quantile" => {
                Ok(TfbsScoreTrackValueKind::TrueLogOddsBackgroundQuantile)
            }
            "true_log_odds_background_tail_log10" => {
                Ok(TfbsScoreTrackValueKind::TrueLogOddsBackgroundTailLog10)
            }
            other => Err(EngineError {
                code: ErrorCode::InvalidInput,
                message: format!("Unsupported gene-locus motif score kind '{other}'"),
                cause_chain: vec![],
            }),
        }
    }

    fn gene_locus_local_span(
        splicing: &SplicingExpertView,
        sequence_length_bp: usize,
        upstream_bp: usize,
        downstream_bp: usize,
    ) -> (usize, usize) {
        if splicing.strand == "-" {
            (
                splicing
                    .region_start_1based
                    .saturating_sub(downstream_bp)
                    .max(1),
                splicing
                    .region_end_1based
                    .saturating_add(upstream_bp)
                    .min(sequence_length_bp),
            )
        } else {
            (
                splicing
                    .region_start_1based
                    .saturating_sub(upstream_bp)
                    .max(1),
                splicing
                    .region_end_1based
                    .saturating_add(downstream_bp)
                    .min(sequence_length_bp),
            )
        }
    }

    fn gene_locus_transcript_metrics(
        &self,
        seq_id: &str,
        dna: &DNAsequence,
        splicing: &SplicingExpertView,
        anchor: Option<&SequenceGenomeAnchorSummary>,
        warnings: &mut Vec<String>,
    ) -> (Vec<GeneLocusTranscriptMetrics>, Vec<GeneLocusCodonMarker>) {
        let source_sequence_upper = dna.get_forward_string().to_ascii_uppercase().into_bytes();
        let features = dna.features();
        let mut rows = Vec::new();
        let mut markers = Vec::new();

        for lane in &splicing.transcripts {
            let Some(feature) = features.get(lane.transcript_feature_id) else {
                warnings.push(format!(
                    "Transcript '{}' references missing feature n-{} while composing locus metrics.",
                    lane.transcript_id,
                    lane.transcript_feature_id + 1
                ));
                continue;
            };
            let biotype = Self::first_nonempty_feature_qualifier(
                feature,
                &["transcript_biotype", "biotype", "gene_biotype"],
            );
            let biotype_lower = biotype.as_deref().unwrap_or_default().to_ascii_lowercase();
            let qualifier_flag = |name: &str| {
                feature
                    .qualifiers
                    .iter()
                    .any(|(key, _)| key.as_ref().eq_ignore_ascii_case(name))
            };
            let retained_by_geometry = lane.exons.iter().any(|exon| {
                splicing.transcripts.iter().any(|other| {
                    other.transcript_feature_id != lane.transcript_feature_id
                        && other.introns.iter().any(|intron| {
                            exon.start_1based <= intron.start_1based
                                && exon.end_1based >= intron.end_1based
                        })
                })
            });
            let derived = match Self::build_derived_protein_expert_transcript(
                &source_sequence_upper,
                feature,
                features,
                lane.transcript_feature_id,
                seq_id,
            ) {
                Ok(value) => Some(value),
                Err(error) => {
                    warnings.push(format!(
                        "Transcript '{}' coding metrics could not be derived: {}",
                        lane.transcript_id, error.message
                    ));
                    None
                }
            };
            let derivation = derived.as_ref().and_then(|value| value.derivation.as_ref());
            let annotated_cds = derivation.is_some_and(|value| {
                value.derivation_mode
                    == gentle_protocol::TranscriptProteinDerivationMode::AnnotatedCds
            });
            let explicitly_noncoding = [
                "noncoding",
                "non_coding",
                "lncrna",
                "lincrna",
                "retained_intron",
                "processed_transcript",
                "mirna",
                "snrna",
                "snorna",
                "rrna",
                "pseudogene",
            ]
            .iter()
            .any(|token| biotype_lower.contains(token));
            let mut cds_ranges = derived
                .as_ref()
                .map(|value| value.genomic_cds_ranges_1based.clone())
                .unwrap_or_default();
            let mut cds_length_bp = derivation.map(|value| value.cds_length_bp).unwrap_or(0);
            let mut expected_peptide_length_aa = derivation
                .map(|value| value.protein_length_aa)
                .filter(|value| *value > 0);
            let protein_sequence = derivation
                .map(|value| value.protein_sequence.trim())
                .filter(|value| !value.is_empty())
                .filter(|_| !explicitly_noncoding || annotated_cds);
            if explicitly_noncoding && !annotated_cds {
                cds_ranges.clear();
                cds_length_bp = 0;
                expected_peptide_length_aa = None;
            }
            let has_start = annotated_cds
                && derivation.is_some_and(|value| value.protein_sequence.starts_with('M'));
            let has_stop =
                annotated_cds && derivation.is_some_and(|value| value.terminal_stop_trimmed);
            let frame_complete = cds_length_bp > 0 && cds_length_bp % 3 == 0;
            let complete_annotated_cds = annotated_cds && has_start && has_stop && frame_complete;
            let mut flags = Vec::new();
            let protein_identity_sha256 = protein_sequence
                .map(|sequence| crate::digest_utils::sha256_prefixed_bytes(sequence.as_bytes()));
            let mass_estimate =
                protein_sequence.map(|sequence| AMINO_ACIDS.protein_molecular_weight_kda(sequence));
            let predicted_molecular_weight_kda = mass_estimate
                .as_ref()
                .filter(|_| complete_annotated_cds)
                .and_then(|estimate| estimate.molecular_weight_kda);
            let protein_mass_basis = mass_estimate.as_ref().map(|estimate| {
                if !complete_annotated_cds {
                    "unavailable_due_to_incomplete_or_unresolved_cds".to_string()
                } else if estimate.unknown_residues.is_empty() {
                    "unmodified_residue_mass_sum_plus_terminal_water".to_string()
                } else {
                    "unavailable_due_to_ambiguous_or_unsupported_residue".to_string()
                }
            });
            if mass_estimate.is_some() && !complete_annotated_cds {
                flags.push("protein_mass_unavailable_incomplete_cds".to_string());
            }
            if let Some(estimate) = mass_estimate.as_ref()
                && !estimate.unknown_residues.is_empty()
            {
                flags.push(format!(
                    "protein_mass_unavailable_unknown_residues:{}",
                    estimate.unknown_residues.iter().collect::<String>()
                ));
            }
            if retained_by_geometry || biotype_lower.contains("retained_intron") {
                flags.push("annotated_retained_intron".to_string());
            }
            if explicitly_noncoding {
                flags.push("noncoding_transcript_annotation".to_string());
            }
            if qualifier_flag("partial")
                || qualifier_flag("5_partial")
                || (annotated_cds && !has_start)
            {
                flags.push("incomplete_5prime_cds".to_string());
            }
            if qualifier_flag("3_partial") || (annotated_cds && !has_stop) {
                flags.push("incomplete_3prime_cds".to_string());
            }
            if cds_length_bp > 0 && !frame_complete {
                flags.push("cds_length_not_multiple_of_3".to_string());
            }
            if qualifier_flag("pseudo") || biotype_lower.contains("pseudogene") {
                flags.push("pseudogene_annotation".to_string());
            }
            let coding_status = if complete_annotated_cds {
                "complete_cds"
            } else if annotated_cds {
                "partial_cds"
            } else if explicitly_noncoding {
                "noncoding_or_no_cds"
            } else if derivation.is_some() && !cds_ranges.is_empty() {
                flags.push("protein_length_inferred_not_annotated".to_string());
                "inferred_orf"
            } else if biotype_lower.contains("protein_coding") {
                "coding_annotation_unresolved"
            } else {
                "noncoding_or_no_cds"
            }
            .to_string();

            if annotated_cds && !cds_ranges.is_empty() {
                let mut transcript_order = cds_ranges.clone();
                transcript_order.sort_unstable_by_key(|range| (range.0, range.1));
                if lane.strand == "-" {
                    transcript_order.reverse();
                }
                if has_start {
                    let first = transcript_order[0];
                    let codon_offset = derivation
                        .map(|value| value.codon_start.saturating_sub(1))
                        .unwrap_or(0);
                    let local_position = if lane.strand == "-" {
                        first.1.saturating_sub(codon_offset)
                    } else {
                        first.0.saturating_add(codon_offset)
                    };
                    let local_strand = lane.strand.clone();
                    let genomic_strand = Self::isoform_evidence_report_strand(
                        &local_strand,
                        anchor.and_then(|value| value.strand),
                    );
                    markers.push(GeneLocusCodonMarker {
                        transcript_id: lane.transcript_id.clone(),
                        kind: GeneLocusCodonKind::Start,
                        local_position_1based: local_position,
                        genomic_position_1based:
                            Self::isoform_evidence_local_position_to_report_1based(
                                anchor,
                                local_position,
                            ),
                        strand: local_strand.clone(),
                        local_strand,
                        genomic_strand,
                        basis: "annotated CDS translated with initiating methionine".to_string(),
                    });
                }
                if has_stop {
                    let last = transcript_order[transcript_order.len() - 1];
                    let local_position = if lane.strand == "-" { last.0 } else { last.1 };
                    let local_strand = lane.strand.clone();
                    let genomic_strand = Self::isoform_evidence_report_strand(
                        &local_strand,
                        anchor.and_then(|value| value.strand),
                    );
                    markers.push(GeneLocusCodonMarker {
                        transcript_id: lane.transcript_id.clone(),
                        kind: GeneLocusCodonKind::Stop,
                        local_position_1based: local_position,
                        genomic_position_1based:
                            Self::isoform_evidence_local_position_to_report_1based(
                                anchor,
                                local_position,
                            ),
                        strand: local_strand.clone(),
                        local_strand,
                        genomic_strand,
                        basis: "annotated CDS translation contained a terminal stop codon"
                            .to_string(),
                    });
                }
            }

            flags.sort();
            flags.dedup();
            rows.push(GeneLocusTranscriptMetrics {
                transcript_feature_id: lane.transcript_feature_id,
                transcript_id: lane.transcript_id.clone(),
                spliced_exon_length_bp: lane
                    .exons
                    .iter()
                    .map(|range| {
                        range
                            .end_1based
                            .saturating_sub(range.start_1based)
                            .saturating_add(1)
                    })
                    .sum(),
                cds_length_bp,
                expected_peptide_length_aa,
                protein_identity_sha256,
                predicted_molecular_weight_kda,
                protein_mass_basis,
                coding_status,
                biotype,
                cds_ranges_local_1based: cds_ranges,
                flags,
            });
        }
        rows.sort_by(|left, right| left.transcript_id.cmp(&right.transcript_id));
        markers.sort_by(|left, right| {
            left.transcript_id
                .cmp(&right.transcript_id)
                .then((left.kind as u8).cmp(&(right.kind as u8)))
        });
        (rows, markers)
    }

    fn gene_locus_assay_overlays(report: &GeneIsoformEvidenceReport) -> Vec<GeneLocusAssayOverlay> {
        let mut rows = BTreeMap::<String, GeneLocusAssayOverlay>::new();
        for assay in &report.assay_candidates {
            let assay_id = format!("{}:rank{}", assay.qpcr_report_id, assay.assay_rank);
            for junction_id in &assay.target_junction_ids {
                let Some(junction) = report
                    .junctions
                    .iter()
                    .find(|row| row.junction_id == *junction_id)
                else {
                    continue;
                };
                let (local_donor, local_acceptor) = if junction.strand == "-" {
                    (junction.local_high_1based, junction.local_low_1based)
                } else {
                    (junction.local_low_1based, junction.local_high_1based)
                };
                let row =
                    rows.entry(junction_id.clone())
                        .or_insert_with(|| GeneLocusAssayOverlay {
                            junction_id: junction_id.clone(),
                            local_donor_1based: local_donor,
                            local_acceptor_1based: local_acceptor,
                            genomic_donor_1based: junction.transcript_donor_1based,
                            genomic_acceptor_1based: junction.transcript_acceptor_1based,
                            assay_ids: vec![],
                            family_ids: junction.family_ids.clone(),
                            transcript_ids: junction.transcript_ids.clone(),
                        });
                row.assay_ids.push(assay_id.clone());
                row.transcript_ids
                    .extend(assay.supported_transcript_ids.iter().cloned());
            }
        }
        let mut out = rows.into_values().collect::<Vec<_>>();
        for row in &mut out {
            row.assay_ids.sort();
            row.assay_ids.dedup();
            row.family_ids.sort();
            row.family_ids.dedup();
            row.transcript_ids.sort();
            row.transcript_ids.dedup();
        }
        out.sort_by(|left, right| left.junction_id.cmp(&right.junction_id));
        out
    }

    fn gene_locus_probe_header_index(
        headers: &csv::StringRecord,
        aliases: &[&str],
    ) -> Option<usize> {
        headers.iter().position(|header| {
            aliases
                .iter()
                .any(|alias| header.trim().eq_ignore_ascii_case(alias))
        })
    }

    fn gene_locus_probe_required_header(
        headers: &csv::StringRecord,
        aliases: &[&str],
        field: &str,
        path: &str,
    ) -> Result<usize, EngineError> {
        Self::gene_locus_probe_header_index(headers, aliases).ok_or_else(|| EngineError {
            code: ErrorCode::InvalidInput,
            message: format!(
                "Probe-effect TSV '{path}' is missing required {field} column ({})",
                aliases.join(" or ")
            ),
            cause_chain: vec![],
        })
    }

    fn gene_locus_probe_optional_usize(
        record: &csv::StringRecord,
        index: Option<usize>,
        field: &str,
        path: &str,
        row_1based: usize,
    ) -> Result<Option<usize>, EngineError> {
        let Some(raw) = index.and_then(|index| record.get(index)).map(str::trim) else {
            return Ok(None);
        };
        if raw.is_empty() {
            return Ok(None);
        }
        raw.parse::<usize>().map(Some).map_err(|error| EngineError {
            code: ErrorCode::InvalidInput,
            message: format!(
                "Probe-effect TSV '{path}' row {row_1based} has invalid {field} '{raw}': {error}"
            ),
            cause_chain: vec![],
        })
    }

    fn gene_locus_probe_class(
        raw: &str,
        feature_id: &str,
        has_junction_edges: bool,
    ) -> (GeneLocusProbeClass, String) {
        GeneLocusProbeClass::classify(raw, feature_id, has_junction_edges)
    }

    fn gene_locus_probe_contrast(column: &str) -> GeneLocusProbeEffectContrast {
        let contrast_id = column
            .trim()
            .strip_prefix("log2_")
            .unwrap_or(column.trim())
            .to_string();
        let display_label = contrast_id
            .strip_prefix("mean_")
            .unwrap_or(&contrast_id)
            .replace("_minus_", "-")
            .replace('_', " ");
        GeneLocusProbeEffectContrast {
            contrast_id,
            display_label,
            source_column: column.trim().to_string(),
        }
    }

    fn gene_locus_probe_contrast_token(raw: &str) -> String {
        raw.chars()
            .filter(|value| value.is_ascii_alphanumeric())
            .flat_map(char::to_lowercase)
            .collect()
    }

    fn gene_locus_probe_genome_token(raw: &str) -> String {
        let normalized = raw
            .chars()
            .filter(|value| value.is_ascii_alphanumeric())
            .flat_map(char::to_lowercase)
            .collect::<String>();
        if normalized == "hg38" || normalized.starts_with("grch38") {
            "grch38".to_string()
        } else if normalized == "hg19" || normalized.starts_with("grch37") {
            "grch37".to_string()
        } else {
            normalized
        }
    }

    pub(super) fn gene_locus_probe_genomic_to_local(
        anchor: &SequenceGenomeAnchorSummary,
        genomic_1based: usize,
    ) -> Option<usize> {
        if genomic_1based < anchor.start_1based || genomic_1based > anchor.end_1based {
            return None;
        }
        Some(if anchor.strand == Some('-') {
            anchor.end_1based.saturating_sub(genomic_1based) + 1
        } else {
            genomic_1based.saturating_sub(anchor.start_1based) + 1
        })
    }

    fn gene_locus_probe_effect_overlays(
        &self,
        gene_symbol: &str,
        gene_strand: &str,
        local_start_1based: usize,
        local_end_1based: usize,
        anchor: Option<&SequenceGenomeAnchorSummary>,
        request: &GeneLocusEvidenceDisplayRequest,
        provenance: &mut Vec<GeneIsoformEvidenceProvenanceSource>,
        warnings: &mut Vec<String>,
    ) -> Result<
        (
            Vec<GeneLocusProbeEffectContrast>,
            Vec<GeneLocusProbeEffectOverlay>,
            Option<f64>,
        ),
        EngineError,
    > {
        crate::gentle_gui_profile_scope!("GentleEngine::gene_locus_probe_effect_overlays");
        if request.probe_effect_table_paths.is_empty() {
            return Ok((vec![], vec![], None));
        }
        let anchor = anchor.ok_or_else(|| EngineError {
            code: ErrorCode::InvalidInput,
            message: "Gene-locus probe-effect overlays require a genome-anchored sequence"
                .to_string(),
            cause_chain: vec![],
        })?;
        let coordinate_system = request
            .probe_effect_coordinate_system
            .as_deref()
            .map(str::trim)
            .filter(|value| !value.is_empty())
            .ok_or_else(|| EngineError {
                code: ErrorCode::InvalidInput,
                message:
                    "Gene-locus probe-effect overlays require --probe-effect-coordinate-system"
                        .to_string(),
                cause_chain: vec![],
            })?;
        if Self::gene_locus_probe_genome_token(coordinate_system)
            != Self::gene_locus_probe_genome_token(&anchor.genome_id)
        {
            return Err(EngineError {
                code: ErrorCode::InvalidInput,
                message: format!(
                    "Probe-effect coordinate system '{}' does not match sequence anchor genome_id '{}'",
                    coordinate_system, anchor.genome_id
                ),
                cause_chain: vec![],
            });
        }

        let requested_contrasts = request
            .probe_effect_contrasts
            .iter()
            .map(|value| Self::gene_locus_probe_contrast_token(value))
            .filter(|value| !value.is_empty())
            .collect::<Vec<_>>();
        let anchor_chromosome = Self::normalize_genome_chromosome_token(&anchor.chromosome);
        let mut paths = request.probe_effect_table_paths.clone();
        paths.sort();
        paths.dedup();
        let mut contrasts = Vec::<GeneLocusProbeEffectContrast>::new();
        let mut overlays = Vec::new();
        let mut unavailable_requested =
            requested_contrasts.iter().cloned().collect::<BTreeSet<_>>();

        for path in paths {
            let bytes = std::fs::read(&path).map_err(|error| EngineError {
                code: ErrorCode::Io,
                message: format!("Could not read probe-effect TSV '{path}': {error}"),
                cause_chain: vec![],
            })?;
            let mut reader = csv::ReaderBuilder::new()
                .delimiter(b'\t')
                .trim(csv::Trim::All)
                .from_reader(bytes.as_slice());
            let headers = reader
                .headers()
                .map_err(|error| EngineError {
                    code: ErrorCode::InvalidInput,
                    message: format!(
                        "Could not read probe-effect TSV header from '{path}': {error}"
                    ),
                    cause_chain: vec![],
                })?
                .clone();
            let feature_idx = Self::gene_locus_probe_required_header(
                &headers,
                &["probeset_id", "feature_id", "probeset_or_region_id"],
                "feature id",
                &path,
            )?;
            let chromosome_idx = Self::gene_locus_probe_required_header(
                &headers,
                &["seqname", "chromosome", "chrom"],
                "chromosome",
                &path,
            )?;
            let strand_idx = Self::gene_locus_probe_header_index(&headers, &["strand"]);
            let type_idx = Self::gene_locus_probe_header_index(
                &headers,
                &["probeset_type", "probe_class", "level"],
            );
            let gene_idx = Self::gene_locus_probe_header_index(
                &headers,
                &["primary_gene", "gene", "gene_symbol"],
            );
            let start_idx =
                Self::gene_locus_probe_header_index(&headers, &["start", "start_1based"]);
            let end_idx =
                Self::gene_locus_probe_header_index(&headers, &["stop", "end", "end_1based"]);
            let junction_start_idx =
                Self::gene_locus_probe_header_index(&headers, &["junction_start_edge"]);
            let junction_stop_idx =
                Self::gene_locus_probe_header_index(&headers, &["junction_stop_edge"]);
            let transcript_cluster_idx = Self::gene_locus_probe_header_index(
                &headers,
                &["transcript_cluster_id", "parent_feature_id"],
            );
            let exon_idx = Self::gene_locus_probe_header_index(&headers, &["exon_id", "exon_ids"]);
            let pm_probe_count_idx =
                Self::gene_locus_probe_header_index(&headers, &["pm_probe_count"]);
            let mut table_contrasts = headers
                .iter()
                .enumerate()
                .filter(|(_, header)| {
                    let header = header.trim();
                    header.starts_with("log2_mean_")
                        || (header.starts_with("log2_") && header.contains("_minus_"))
                })
                .map(|(index, header)| (index, Self::gene_locus_probe_contrast(header)))
                .collect::<Vec<_>>();
            if !requested_contrasts.is_empty() {
                table_contrasts.retain(|(_, contrast)| {
                    let candidates = [
                        &contrast.contrast_id,
                        &contrast.display_label,
                        &contrast.source_column,
                    ];
                    let matched = candidates.iter().any(|candidate| {
                        requested_contrasts
                            .contains(&Self::gene_locus_probe_contrast_token(candidate))
                    });
                    if matched {
                        for candidate in candidates {
                            unavailable_requested
                                .remove(&Self::gene_locus_probe_contrast_token(candidate));
                        }
                    }
                    matched
                });
            }
            if table_contrasts.is_empty() {
                return Err(EngineError {
                    code: ErrorCode::InvalidInput,
                    message: format!(
                        "Probe-effect TSV '{path}' has no selected log2_mean_* abundance or log2_*_minus_* difference columns"
                    ),
                    cause_chain: vec![],
                });
            }
            for (_, contrast) in &table_contrasts {
                if !contrasts
                    .iter()
                    .any(|existing| existing.contrast_id == contrast.contrast_id)
                {
                    contrasts.push(contrast.clone());
                }
            }
            provenance.push(Self::isoform_evidence_file_provenance(
                "gene_locus_probe_effect_table",
                &path,
                None,
                &path,
                &bytes,
            ));

            let mut skipped_other_gene = 0usize;
            let mut skipped_chromosome = 0usize;
            let mut skipped_outside_locus = 0usize;
            let mut seen_features = BTreeSet::new();
            for (record_index, result) in reader.records().enumerate() {
                let row_1based = record_index + 2;
                let record = result.map_err(|error| EngineError {
                    code: ErrorCode::InvalidInput,
                    message: format!(
                        "Could not read probe-effect TSV '{path}' row {row_1based}: {error}"
                    ),
                    cause_chain: vec![],
                })?;
                if let Some(gene_idx) = gene_idx {
                    let row_gene = record.get(gene_idx).unwrap_or("").trim();
                    if !row_gene.is_empty() && !row_gene.eq_ignore_ascii_case(gene_symbol) {
                        skipped_other_gene += 1;
                        continue;
                    }
                }
                let chromosome = record.get(chromosome_idx).unwrap_or("").trim().to_string();
                if Self::normalize_genome_chromosome_token(&chromosome) != anchor_chromosome {
                    skipped_chromosome += 1;
                    continue;
                }
                let feature_id = record.get(feature_idx).unwrap_or("").trim().to_string();
                if feature_id.is_empty() {
                    return Err(EngineError {
                        code: ErrorCode::InvalidInput,
                        message: format!(
                            "Probe-effect TSV '{path}' row {row_1based} has an empty feature id"
                        ),
                        cause_chain: vec![],
                    });
                }
                if !seen_features.insert(feature_id.to_ascii_lowercase()) {
                    return Err(EngineError {
                        code: ErrorCode::InvalidInput,
                        message: format!(
                            "Probe-effect TSV '{path}' contains duplicate feature id '{feature_id}'"
                        ),
                        cause_chain: vec![],
                    });
                }
                let start = Self::gene_locus_probe_optional_usize(
                    &record, start_idx, "start", &path, row_1based,
                )?;
                let end = Self::gene_locus_probe_optional_usize(
                    &record, end_idx, "stop/end", &path, row_1based,
                )?;
                let junction_start = Self::gene_locus_probe_optional_usize(
                    &record,
                    junction_start_idx,
                    "junction_start_edge",
                    &path,
                    row_1based,
                )?;
                let junction_stop = Self::gene_locus_probe_optional_usize(
                    &record,
                    junction_stop_idx,
                    "junction_stop_edge",
                    &path,
                    row_1based,
                )?;
                let raw_type = type_idx.and_then(|index| record.get(index)).unwrap_or("");
                let (probe_class, classification_basis) = Self::gene_locus_probe_class(
                    raw_type,
                    &feature_id,
                    junction_start.is_some() && junction_stop.is_some(),
                );
                let (genomic_start, genomic_end) = match probe_class {
                    GeneLocusProbeClass::Juc => match (junction_start, junction_stop) {
                        (Some(left), Some(right)) => (left.min(right), left.max(right)),
                        _ => {
                            return Err(EngineError {
                                code: ErrorCode::InvalidInput,
                                message: format!(
                                    "Probe-effect TSV '{path}' row {row_1based} classifies '{feature_id}' as JUC but lacks junction edge coordinates"
                                ),
                                cause_chain: vec![],
                            });
                        }
                    },
                    _ => match (start, end) {
                        (Some(left), Some(right)) if right >= left => (left, right),
                        _ => {
                            return Err(EngineError {
                                code: ErrorCode::InvalidInput,
                                message: format!(
                                    "Probe-effect TSV '{path}' row {row_1based} feature '{feature_id}' lacks a valid interval"
                                ),
                                cause_chain: vec![],
                            });
                        }
                    },
                };
                if genomic_end < anchor.start_1based || genomic_start > anchor.end_1based {
                    skipped_outside_locus += 1;
                    continue;
                }
                let clipped_start = genomic_start.max(anchor.start_1based);
                let clipped_end = genomic_end.min(anchor.end_1based);
                let Some(local_a) = Self::gene_locus_probe_genomic_to_local(anchor, clipped_start)
                else {
                    skipped_outside_locus += 1;
                    continue;
                };
                let Some(local_b) = Self::gene_locus_probe_genomic_to_local(anchor, clipped_end)
                else {
                    skipped_outside_locus += 1;
                    continue;
                };
                let local_low = local_a.min(local_b);
                let local_high = local_a.max(local_b);
                if local_high < local_start_1based || local_low > local_end_1based {
                    skipped_outside_locus += 1;
                    continue;
                }
                let clipped_to_anchor =
                    genomic_start != clipped_start || genomic_end != clipped_end;
                let clipped_to_locus =
                    local_low < local_start_1based || local_high > local_end_1based;
                if probe_class == GeneLocusProbeClass::Juc
                    && (clipped_to_anchor || clipped_to_locus)
                {
                    skipped_outside_locus += 1;
                    continue;
                }
                let mut effects = Vec::new();
                for (column_index, contrast) in &table_contrasts {
                    let raw = record.get(*column_index).unwrap_or("").trim();
                    if raw.is_empty() {
                        continue;
                    }
                    let value = raw.parse::<f64>().map_err(|error| EngineError {
                        code: ErrorCode::InvalidInput,
                        message: format!(
                            "Probe-effect TSV '{path}' row {row_1based} column '{}' has invalid value '{raw}': {error}",
                            contrast.source_column
                        ),
                        cause_chain: vec![],
                    })?;
                    if !value.is_finite() {
                        return Err(EngineError {
                            code: ErrorCode::InvalidInput,
                            message: format!(
                                "Probe-effect TSV '{path}' row {row_1based} column '{}' is not finite",
                                contrast.source_column
                            ),
                            cause_chain: vec![],
                        });
                    }
                    effects.push(GeneLocusProbeEffectValue {
                        contrast_id: contrast.contrast_id.clone(),
                        display_label: contrast.display_label.clone(),
                        source_column: contrast.source_column.clone(),
                        value,
                        unit: if contrast.source_column.starts_with("log2_mean_") {
                            "log2 mean probe-set activity".to_string()
                        } else {
                            "log2 probe-set activity difference".to_string()
                        },
                    });
                }
                let transcript_cluster_id = transcript_cluster_idx
                    .and_then(|index| record.get(index))
                    .map(str::trim)
                    .filter(|value| !value.is_empty())
                    .map(str::to_string);
                let exon_ids = exon_idx
                    .and_then(|index| record.get(index))
                    .unwrap_or("")
                    .split("///")
                    .map(str::trim)
                    .filter(|value| !value.is_empty())
                    .map(str::to_string)
                    .collect::<Vec<_>>();
                let pm_probe_count = Self::gene_locus_probe_optional_usize(
                    &record,
                    pm_probe_count_idx,
                    "pm_probe_count",
                    &path,
                    row_1based,
                )?;
                let strand = strand_idx
                    .and_then(|index| record.get(index))
                    .map(str::trim)
                    .filter(|value| !value.is_empty())
                    .unwrap_or("?")
                    .to_string();
                overlays.push(GeneLocusProbeEffectOverlay {
                    feature_id,
                    parent_feature_id: transcript_cluster_id.clone(),
                    probe_class,
                    classification_basis,
                    coordinate_system: coordinate_system.to_string(),
                    chromosome,
                    genomic_start_1based: genomic_start,
                    genomic_end_1based: genomic_end,
                    local_start_1based: local_low.max(local_start_1based),
                    local_end_1based: local_high.min(local_end_1based),
                    strand,
                    transcript_cluster_id,
                    exon_ids,
                    junction_start_edge_1based: junction_start,
                    junction_stop_edge_1based: junction_stop,
                    pm_probe_count,
                    effects,
                    source_path: path.clone(),
                    source_row_1based: row_1based,
                    mapping_status: if clipped_to_anchor {
                        "clipped_to_loaded_anchor".to_string()
                    } else if clipped_to_locus {
                        "clipped_to_display_locus".to_string()
                    } else {
                        "mapped_to_locus".to_string()
                    },
                    notes: if clipped_to_anchor {
                        vec!["Feature interval was clipped to the loaded sequence anchor for display; full genomic coordinates are retained.".to_string()]
                    } else if clipped_to_locus {
                        vec!["Feature interval was clipped to the requested locus display span; full genomic coordinates are retained.".to_string()]
                    } else {
                        vec![]
                    },
                });
            }
            if skipped_other_gene > 0 {
                warnings.push(format!(
                    "Probe-effect TSV '{path}' skipped {skipped_other_gene} row(s) for other genes."
                ));
            }
            if skipped_chromosome > 0 {
                warnings.push(format!(
                    "Probe-effect TSV '{path}' skipped {skipped_chromosome} row(s) outside anchor chromosome '{}'.",
                    anchor.chromosome
                ));
            }
            if skipped_outside_locus > 0 {
                warnings.push(format!(
                    "Probe-effect TSV '{path}' skipped {skipped_outside_locus} row(s) outside the loaded locus or with incomplete junction endpoints."
                ));
            }
        }
        if !unavailable_requested.is_empty() {
            return Err(EngineError {
                code: ErrorCode::InvalidInput,
                message: format!(
                    "Requested probe-effect contrast(s) were not found: {}",
                    unavailable_requested
                        .into_iter()
                        .collect::<Vec<_>>()
                        .join(", ")
                ),
                cause_chain: vec![],
            });
        }
        if !requested_contrasts.is_empty() {
            contrasts.sort_by_key(|contrast| {
                [
                    &contrast.contrast_id,
                    &contrast.display_label,
                    &contrast.source_column,
                ]
                .iter()
                .filter_map(|candidate| {
                    let token = Self::gene_locus_probe_contrast_token(candidate);
                    requested_contrasts
                        .iter()
                        .position(|requested| requested == &token)
                })
                .min()
                .unwrap_or(usize::MAX)
            });
        }
        let mut merged_overlays = Vec::<GeneLocusProbeEffectOverlay>::new();
        let mut merged_indices = BTreeMap::<String, usize>::new();
        for mut overlay in overlays.drain(..) {
            let class_token = match overlay.probe_class {
                GeneLocusProbeClass::Psr => "psr",
                GeneLocusProbeClass::Juc => "juc",
                GeneLocusProbeClass::Other => "other",
            };
            let key = format!(
                "{}|{}|{}|{}|{}",
                overlay.feature_id.to_ascii_lowercase(),
                Self::normalize_genome_chromosome_token(&overlay.chromosome),
                overlay.genomic_start_1based,
                overlay.genomic_end_1based,
                class_token
            );
            if let Some(index) = merged_indices.get(&key).copied() {
                let existing = &mut merged_overlays[index];
                for effect in overlay.effects.drain(..) {
                    if let Some(prior) = existing
                        .effects
                        .iter()
                        .find(|prior| prior.contrast_id == effect.contrast_id)
                    {
                        if (prior.value - effect.value).abs() > 1e-12 {
                            return Err(EngineError {
                                code: ErrorCode::InvalidInput,
                                message: format!(
                                    "Probe-effect feature '{}' has conflicting values for contrast '{}' across source tables",
                                    existing.feature_id, effect.contrast_id
                                ),
                                cause_chain: vec![],
                            });
                        }
                    } else {
                        existing.effects.push(effect);
                    }
                }
                existing.exon_ids.extend(overlay.exon_ids);
                existing.exon_ids.sort();
                existing.exon_ids.dedup();
                existing.notes.push(format!(
                    "Additional effect source: {} row {}.",
                    overlay.source_path, overlay.source_row_1based
                ));
            } else {
                merged_indices.insert(key, merged_overlays.len());
                merged_overlays.push(overlay);
            }
        }
        overlays = merged_overlays;
        let contrast_order = contrasts
            .iter()
            .enumerate()
            .map(|(index, contrast)| (contrast.contrast_id.as_str(), index))
            .collect::<BTreeMap<_, _>>();
        for overlay in &mut overlays {
            overlay.effects.sort_by(|left, right| {
                contrast_order
                    .get(left.contrast_id.as_str())
                    .cmp(&contrast_order.get(right.contrast_id.as_str()))
                    .then(left.contrast_id.cmp(&right.contrast_id))
            });
        }
        let mut feature_geometries = BTreeMap::<String, BTreeSet<(usize, usize)>>::new();
        for overlay in &overlays {
            feature_geometries
                .entry(overlay.feature_id.to_ascii_lowercase())
                .or_default()
                .insert((overlay.genomic_start_1based, overlay.genomic_end_1based));
        }
        for (feature_id, geometries) in feature_geometries {
            if geometries.len() > 1 {
                warnings.push(format!(
                    "Probe-effect feature id '{feature_id}' maps to {} distinct geometries across source tables; rows remain separate.",
                    geometries.len()
                ));
            }
        }
        overlays.sort_by(|left, right| {
            let position_order = if gene_strand == "-" {
                right.genomic_end_1based.cmp(&left.genomic_end_1based)
            } else {
                left.genomic_start_1based.cmp(&right.genomic_start_1based)
            };
            position_order
                .then(left.feature_id.cmp(&right.feature_id))
                .then(left.source_path.cmp(&right.source_path))
        });
        contrasts.sort_by_key(|contrast| !contrast.source_column.starts_with("log2_mean_"));
        let shared_abs_max = overlays
            .iter()
            .flat_map(|overlay| overlay.effects.iter())
            .filter(|effect| effect.source_column.contains("_minus_"))
            .map(|effect| effect.value.abs())
            .filter(|value| value.is_finite())
            .max_by(f64::total_cmp)
            .filter(|value| *value > 0.0);
        warnings.push(
            "Clariom abundance means and activity differences are descriptive visualization inputs: signal supports assay-region prioritization, while PSR/JUC geometry flags exon or junction structure; neither proves PCR-primer binding, formal differential-expression significance, or isoform identity."
                .to_string(),
        );
        Ok((contrasts, overlays, shared_abs_max))
    }

    fn gene_locus_assembly_labels_compatible(left: &str, right: &str) -> bool {
        let normalize = |value: &str| {
            value
                .chars()
                .filter(|character| character.is_ascii_alphanumeric())
                .flat_map(char::to_lowercase)
                .collect::<String>()
        };
        let left = normalize(left);
        let right = normalize(right);
        if left == right {
            return true;
        }
        let canonical = |value: &str| {
            if value.contains("grch38") || value.contains("hg38") {
                "grch38".to_string()
            } else if value.contains("grch37") || value.contains("hg19") {
                "grch37".to_string()
            } else {
                value.to_string()
            }
        };
        canonical(&left) == canonical(&right)
    }

    fn gene_locus_requested_occupancy_lane(
        request: &GeneLocusOccupancyLaneRequest,
        state: GeneLocusOccupancyLaneState,
    ) -> GeneLocusOccupancyLane {
        let source_id = request
            .source_id
            .clone()
            .unwrap_or_else(|| request.track_name.clone());
        let identity = format!("{}\u{1f}{}", request.track_name, source_id);
        let digest = crate::digest_utils::sha256_prefixed_str(&identity);
        let short_digest = digest
            .rsplit(':')
            .next()
            .unwrap_or(&digest)
            .chars()
            .take(12)
            .collect::<String>();
        let lane_id = format!(
            "OCCREQ:{}:{}",
            Self::isoform_evidence_id_token(&request.track_name),
            short_digest
        );
        GeneLocusOccupancyLane {
            lane: GeneIsoformOccupancyLane {
                lane_id,
                track_name: request.track_name.clone(),
                display_label: request
                    .display_label
                    .clone()
                    .unwrap_or_else(|| request.track_name.clone()),
                source_kind: "requested_occupancy_source".to_string(),
                ..Default::default()
            },
            state,
            source_id,
            source_sha256: request.source_sha256.clone(),
            source_assembly: request.source_assembly.clone(),
            display_label: request.display_label.clone(),
            condition_label: request.condition_label.clone(),
            cell_line_label: request.cell_line_label.clone(),
            batch_label: request.batch_label.clone(),
            assay: request.assay.clone(),
            mark: request.mark.clone(),
            factor: request.factor.clone(),
            role: request.role,
            display_abs_max_score: 1.0,
        }
    }

    fn gene_locus_occupancy_groups(
        &self,
        dna: &DNAsequence,
        local_start_1based: usize,
        local_end_1based: usize,
        anchor: Option<&SequenceGenomeAnchorSummary>,
        request: &GeneLocusEvidenceDisplayRequest,
        warnings: &mut Vec<String>,
    ) -> Result<Vec<GeneLocusOccupancyGroup>, EngineError> {
        crate::gentle_gui_profile_scope!("GentleEngine::gene_locus_occupancy_groups");
        if (!request.occupancy_layout.groups.is_empty()
            || !request.occupancy_layout.schema.trim().is_empty())
            && request.occupancy_layout.schema != GENE_LOCUS_OCCUPANCY_LAYOUT_SCHEMA
        {
            return Err(EngineError {
                code: ErrorCode::InvalidInput,
                message: format!(
                    "Occupancy layout schema '{}' is not '{}'",
                    request.occupancy_layout.schema, GENE_LOCUS_OCCUPANCY_LAYOUT_SCHEMA
                ),
                cause_chain: vec![],
            });
        }
        let mut group_requests = request.occupancy_layout.groups.clone();
        if group_requests.is_empty() && !request.isoform_evidence.occupancy_track_names.is_empty() {
            group_requests.push(GeneLocusOccupancyGroupRequest {
                group_id: "occupancy".to_string(),
                label: "Occupancy".to_string(),
                lanes: request
                    .isoform_evidence
                    .occupancy_track_names
                    .iter()
                    .map(|track_name| GeneLocusOccupancyLaneRequest {
                        track_name: track_name.clone(),
                        ..Default::default()
                    })
                    .collect(),
                ..Default::default()
            });
        }
        let mut group_ids = BTreeSet::new();
        let mut requested_track_names = Vec::new();
        for group in &group_requests {
            if group.group_id.trim().is_empty() {
                return Err(EngineError {
                    code: ErrorCode::InvalidInput,
                    message: "Occupancy group_id must not be empty".to_string(),
                    cause_chain: vec![],
                });
            }
            if !group_ids.insert(group.group_id.to_ascii_lowercase()) {
                return Err(EngineError {
                    code: ErrorCode::InvalidInput,
                    message: format!("Duplicate occupancy group_id '{}'", group.group_id),
                    cause_chain: vec![],
                });
            }
            if group.scale_mode == GeneLocusOccupancyScaleMode::Fixed
                && !group
                    .fixed_abs_max_score
                    .is_some_and(|value| value.is_finite() && value > 0.0)
            {
                return Err(EngineError {
                    code: ErrorCode::InvalidInput,
                    message: format!(
                        "Occupancy group '{}' uses fixed scaling but has no positive finite fixed_abs_max_score",
                        group.group_id
                    ),
                    cause_chain: vec![],
                });
            }
            if group.scale_mode == GeneLocusOccupancyScaleMode::SharedAll
                && group
                    .cross_group_scale_justification
                    .as_deref()
                    .map(str::trim)
                    .filter(|value| !value.is_empty())
                    .is_none()
            {
                warnings.push(format!(
                    "Occupancy group '{}' requests shared_all scaling without a cross-group normalization/comparability rationale.",
                    group.group_id
                ));
            }
            for lane in &group.lanes {
                if lane.track_name.trim().is_empty() {
                    return Err(EngineError {
                        code: ErrorCode::InvalidInput,
                        message: format!(
                            "Occupancy group '{}' contains an empty track_name",
                            group.group_id
                        ),
                        cause_chain: vec![],
                    });
                }
                if !requested_track_names
                    .iter()
                    .any(|value: &String| value.eq_ignore_ascii_case(&lane.track_name))
                {
                    requested_track_names.push(lane.track_name.clone());
                }
                if lane
                    .source_id
                    .as_deref()
                    .is_some_and(|value| value.trim().is_empty())
                {
                    return Err(EngineError {
                        code: ErrorCode::InvalidInput,
                        message: format!(
                            "Occupancy lane '{}' has an empty source_id",
                            lane.track_name
                        ),
                        cause_chain: vec![],
                    });
                }
                if lane
                    .source_sha256
                    .as_deref()
                    .is_some_and(|value| !Self::gene_locus_is_sha256_binding(value))
                {
                    return Err(EngineError {
                        code: ErrorCode::InvalidInput,
                        message: format!(
                            "Occupancy lane '{}' source_sha256 is not a canonical sha256: binding",
                            lane.track_name
                        ),
                        cause_chain: vec![],
                    });
                }
            }
        }
        let prepared_track_names = self
            .summarize_tfbs_score_track_overlay_tracks(dna, 0, dna.len())
            .into_iter()
            .map(|track| track.track_name.trim().to_ascii_lowercase())
            .collect::<BTreeSet<_>>();
        let projected = self.isoform_evidence_occupancy_lanes(
            dna,
            local_start_1based,
            local_end_1based,
            anchor,
            &requested_track_names,
            warnings,
        );
        let global_abs_max = projected
            .iter()
            .flat_map(|lane| [lane.min_score, lane.max_score])
            .flatten()
            .map(f64::abs)
            .filter(|value| value.is_finite())
            .max_by(f64::total_cmp)
            .unwrap_or(1.0)
            .max(f64::EPSILON);
        let mut groups = Vec::new();
        for group_request in group_requests {
            let mut lanes = Vec::new();
            let mut seen_lane_ids = BTreeSet::new();
            for lane_request in &group_request.lanes {
                let lane_count_before = lanes.len();
                let assembly_mismatch = lane_request
                    .source_assembly
                    .as_deref()
                    .zip(anchor.map(|value| value.genome_id.as_str()))
                    .is_some_and(|(source, locus)| {
                        !Self::gene_locus_assembly_labels_compatible(source, locus)
                    });
                let matching = if assembly_mismatch {
                    vec![]
                } else if lane_request.track_name == "*" {
                    projected.iter().collect::<Vec<_>>()
                } else {
                    projected
                        .iter()
                        .filter(|lane| {
                            lane.track_name
                                .eq_ignore_ascii_case(&lane_request.track_name)
                        })
                        .collect::<Vec<_>>()
                };
                for lane in matching {
                    if !seen_lane_ids.insert(lane.lane_id.clone()) {
                        continue;
                    }
                    lanes.push(GeneLocusOccupancyLane {
                        lane: lane.clone(),
                        state: GeneLocusOccupancyLaneState::Available,
                        source_id: lane_request
                            .source_id
                            .clone()
                            .unwrap_or_else(|| lane.lane_id.clone()),
                        source_sha256: lane_request.source_sha256.clone(),
                        source_assembly: lane_request.source_assembly.clone(),
                        display_label: lane_request.display_label.clone(),
                        condition_label: lane_request.condition_label.clone(),
                        cell_line_label: lane_request.cell_line_label.clone(),
                        batch_label: lane_request.batch_label.clone(),
                        assay: lane_request.assay.clone(),
                        mark: lane_request.mark.clone(),
                        factor: lane_request.factor.clone(),
                        role: lane_request.role,
                        display_abs_max_score: 1.0,
                    });
                }
                if lanes.len() == lane_count_before && lane_request.track_name != "*" {
                    let state = if assembly_mismatch {
                        GeneLocusOccupancyLaneState::AssemblyMismatch
                    } else if let Some(state) = lane_request.source_state {
                        if state == GeneLocusOccupancyLaneState::Available {
                            GeneLocusOccupancyLaneState::NoCompatibleInterval
                        } else {
                            state
                        }
                    } else if prepared_track_names
                        .contains(&lane_request.track_name.trim().to_ascii_lowercase())
                    {
                        GeneLocusOccupancyLaneState::NoCompatibleInterval
                    } else {
                        GeneLocusOccupancyLaneState::NotPrepared
                    };
                    warnings.push(format!(
                        "Occupancy lane '{}' is retained as {}; no compatible interval is rendered.",
                        lane_request.track_name,
                        state.as_str()
                    ));
                    lanes.push(Self::gene_locus_requested_occupancy_lane(
                        lane_request,
                        state,
                    ));
                }
            }
            let group_abs_max = lanes
                .iter()
                .flat_map(|lane| [lane.lane.min_score, lane.lane.max_score])
                .flatten()
                .map(f64::abs)
                .filter(|value| value.is_finite())
                .max_by(f64::total_cmp)
                .unwrap_or(1.0)
                .max(f64::EPSILON);
            if group_request.scale_mode == GeneLocusOccupancyScaleMode::Fixed
                && group_request
                    .fixed_abs_max_score
                    .is_some_and(|fixed| group_abs_max > fixed)
            {
                warnings.push(format!(
                    "Occupancy group '{}' has observed |score| {:.3} above its fixed display scale; SVG bars are clipped at {:.3}.",
                    group_request.group_id,
                    group_abs_max,
                    group_request.fixed_abs_max_score.unwrap_or(group_abs_max)
                ));
            }
            for lane in &mut lanes {
                let lane_abs_max = [lane.lane.min_score, lane.lane.max_score]
                    .into_iter()
                    .flatten()
                    .map(f64::abs)
                    .filter(|value| value.is_finite())
                    .max_by(f64::total_cmp)
                    .unwrap_or(1.0)
                    .max(f64::EPSILON);
                lane.display_abs_max_score = match group_request.scale_mode {
                    GeneLocusOccupancyScaleMode::SharedGroup => group_abs_max,
                    GeneLocusOccupancyScaleMode::SharedAll => global_abs_max,
                    GeneLocusOccupancyScaleMode::Independent => lane_abs_max,
                    GeneLocusOccupancyScaleMode::Fixed => {
                        group_request.fixed_abs_max_score.unwrap_or(1.0)
                    }
                };
            }
            groups.push(GeneLocusOccupancyGroup {
                group_id: group_request.group_id,
                label: if group_request.label.trim().is_empty() {
                    "Occupancy".to_string()
                } else {
                    group_request.label
                },
                scale_mode: group_request.scale_mode,
                group_abs_max_score: group_abs_max,
                cross_group_scale_justification: group_request.cross_group_scale_justification,
                lanes,
            });
        }
        Ok(groups)
    }

    fn gene_locus_motif_tracks(
        &self,
        seq_id: &str,
        local_start_1based: usize,
        local_end_1based: usize,
        anchor: Option<&SequenceGenomeAnchorSummary>,
        request: &GeneLocusEvidenceDisplayRequest,
    ) -> Result<Vec<GeneLocusMotifTrack>, EngineError> {
        crate::gentle_gui_profile_scope!("GentleEngine::gene_locus_motif_tracks");
        if request.motifs.is_empty() {
            return Ok(vec![]);
        }
        if request
            .motif_display_threshold
            .is_some_and(|value| !value.is_finite())
        {
            return Err(EngineError {
                code: ErrorCode::InvalidInput,
                message: "motif_display_threshold must be finite".to_string(),
                cause_chain: vec![],
            });
        }
        let score_kind = Self::gene_locus_score_kind(&request.motif_score_kind)?;
        let score_report = self.summarize_tfbs_score_tracks_internal(
            SequenceScanTarget::SeqId {
                seq_id: seq_id.to_string(),
                span_start_0based: Some(local_start_1based.saturating_sub(1)),
                span_end_0based_exclusive: Some(local_end_1based),
            },
            &request.motifs,
            score_kind,
            request.motif_clip_negative,
            false,
        )?;
        Self::require_evaluated_tfbs_tracks(&score_report)?;
        let top_hit_count = request.motif_top_hit_count.min(50);
        Ok(score_report
            .tracks
            .into_iter()
            .map(|track| {
                let top_hits = track
                    .top_peaks
                    .iter()
                    .filter(|peak| {
                        request
                            .motif_display_threshold
                            .is_none_or(|threshold| peak.score > threshold)
                    })
                    .take(top_hit_count)
                    .map(|peak| {
                        let (genomic_start, genomic_end) =
                            Self::isoform_evidence_local_range_to_report_1based(
                                anchor,
                                peak.start_0based.saturating_add(1),
                                peak.end_0based_exclusive,
                            );
                        let local_strand =
                            if peak.is_reverse { "-" } else { "+" }.to_string();
                        let genomic_strand = Self::isoform_evidence_report_strand(
                            &local_strand,
                            anchor.and_then(|value| value.strand),
                        );
                        GeneLocusMotifHit {
                            rank: peak.rank,
                            local_start_0based: peak.start_0based,
                            local_end_0based_exclusive: peak.end_0based_exclusive,
                            genomic_start_1based: genomic_start,
                            genomic_end_1based: genomic_end,
                            strand: local_strand.clone(),
                            local_strand,
                            genomic_strand,
                            score: peak.score,
                        }
                    })
                    .collect::<Vec<_>>();
                GeneLocusMotifTrack {
                    motif_id: track.tf_id.clone(),
                    motif_name: track.tf_name,
                    motif_length_bp: track.motif_length_bp,
                    score_kind: score_kind.as_str().to_string(),
                    track_start_0based: track.track_start_0based,
                    max_score: track.max_score,
                    display_threshold: request.motif_display_threshold,
                    forward_scores: track.forward_scores,
                    reverse_scores: track.reverse_scores,
                    top_hits,
                    provenance: format!(
                        "active local JASPAR motif registry; matrix_id={}; score_kind={}; clip_negative={}",
                        track.tf_id,
                        score_kind.as_str(),
                        request.motif_clip_negative
                    ),
                }
            })
            .collect())
    }

    fn gene_locus_scale_bar(
        policy: &GeneLocusScaleBarPolicy,
        span_bp: usize,
    ) -> Result<GeneLocusScaleBar, EngineError> {
        let length_bp = match policy.mode {
            GeneLocusScaleBarMode::Hidden => 0,
            GeneLocusScaleBarMode::Fixed => policy
                .length_bp
                .filter(|value| *value > 0)
                .ok_or_else(|| EngineError {
                    code: ErrorCode::InvalidInput,
                    message: "A fixed gene-locus scale bar requires length_bp >= 1".to_string(),
                    cause_chain: vec![],
                })?,
            GeneLocusScaleBarMode::Auto => {
                let target = ((span_bp as f64) * 0.2).max(1.0);
                let exponent = target.log10().floor() as i32;
                let mut selected = 1usize;
                for power in (exponent - 1)..=(exponent + 1) {
                    let base = 10_f64.powi(power);
                    for factor in [1.0, 2.0, 5.0] {
                        let candidate = (factor * base).round().max(1.0) as usize;
                        if candidate as f64 <= target && candidate > selected {
                            selected = candidate;
                        }
                    }
                }
                selected.min(span_bp.max(1))
            }
        };
        if length_bp > span_bp && policy.mode != GeneLocusScaleBarMode::Hidden {
            return Err(EngineError {
                code: ErrorCode::InvalidInput,
                message: format!(
                    "Gene-locus scale bar length {length_bp} bp exceeds displayed span {span_bp} bp"
                ),
                cause_chain: vec![],
            });
        }
        let label = match policy.mode {
            GeneLocusScaleBarMode::Hidden => String::new(),
            GeneLocusScaleBarMode::Fixed => format!("{length_bp} bp"),
            GeneLocusScaleBarMode::Auto if length_bp >= 1_000 && length_bp % 1_000 == 0 => {
                format!("{} kb", length_bp / 1_000)
            }
            GeneLocusScaleBarMode::Auto => format!("{length_bp} bp"),
        };
        Ok(GeneLocusScaleBar {
            mode: policy.mode,
            length_bp,
            label,
        })
    }

    fn gene_locus_score_units(score_kind: TfbsScoreTrackValueKind) -> String {
        match score_kind {
            TfbsScoreTrackValueKind::LlrBits | TfbsScoreTrackValueKind::TrueLogOddsBits => {
                "bits (matrix-specific sequence score)".to_string()
            }
            TfbsScoreTrackValueKind::LlrQuantile
            | TfbsScoreTrackValueKind::TrueLogOddsQuantile
            | TfbsScoreTrackValueKind::LlrBackgroundQuantile
            | TfbsScoreTrackValueKind::TrueLogOddsBackgroundQuantile => {
                "unitless matrix-specific quantile".to_string()
            }
            TfbsScoreTrackValueKind::LlrBackgroundTailLog10
            | TfbsScoreTrackValueKind::TrueLogOddsBackgroundTailLog10 => {
                "-log10 modeled background-tail probability".to_string()
            }
        }
    }

    fn gene_locus_regulatory_scale_bounds(
        forward_scores: &[f64],
        reverse_scores: &[f64],
    ) -> (f64, f64) {
        let mut values = forward_scores
            .iter()
            .chain(reverse_scores.iter())
            .copied()
            .filter(|value| value.is_finite());
        let Some(first) = values.next() else {
            return (0.0, 1.0);
        };
        let mut min = first;
        let mut max = first;
        for value in values {
            min = min.min(value);
            max = max.max(value);
        }
        if (max - min).abs() <= f64::EPSILON {
            if max == 0.0 {
                (0.0, 1.0)
            } else {
                (min.min(0.0), max.max(0.0))
            }
        } else {
            (min, max)
        }
    }

    fn gene_locus_regulatory_track_id(raw: &str) -> String {
        let token = raw
            .trim()
            .chars()
            .map(|character| {
                if character.is_ascii_alphanumeric() || matches!(character, '.' | '_' | '-') {
                    character
                } else {
                    '_'
                }
            })
            .collect::<String>();
        if token.is_empty() {
            "regulatory_score_track".to_string()
        } else {
            token
        }
    }

    fn gene_locus_validate_calibration_binding(
        track_id: &str,
        state: GeneLocusRegulatoryCalibrationState,
        calibration_id: Option<&str>,
        calibration_sha256: Option<&str>,
    ) -> Result<(), EngineError> {
        let calibration_id = calibration_id
            .map(str::trim)
            .filter(|value| !value.is_empty());
        let calibration_sha256 = calibration_sha256
            .map(str::trim)
            .filter(|value| !value.is_empty());
        if calibration_id.is_some() != calibration_sha256.is_some()
            || calibration_sha256.is_some_and(|value| !Self::gene_locus_is_sha256_binding(value))
            || (state == GeneLocusRegulatoryCalibrationState::CrossSourceCalibrated
                && (calibration_id.is_none() || calibration_sha256.is_none()))
        {
            return Err(EngineError {
                code: ErrorCode::InvalidInput,
                message: format!(
                    "Regulatory score track '{track_id}' requires a non-empty calibration_id paired with canonical calibration_sha256; cross_source_calibrated requires both"
                ),
                cause_chain: vec![],
            });
        }
        Ok(())
    }

    fn gene_locus_legacy_regulatory_tracks(
        &self,
        seq_id: &str,
        dna: &DNAsequence,
        anchor: Option<&SequenceGenomeAnchorSummary>,
        motif_tracks: &[GeneLocusMotifTrack],
    ) -> Vec<GeneLocusRegulatoryScoreTrack> {
        let sequence_sha256 = crate::digest_utils::sha256_prefixed_str(&dna.get_forward_string());
        motif_tracks
            .iter()
            .enumerate()
            .map(|(index, track)| {
                let (scale_min, scale_max) = Self::gene_locus_regulatory_scale_bounds(
                    &track.forward_scores,
                    &track.reverse_scores,
                );
                GeneLocusRegulatoryScoreTrack {
                    track_id: format!(
                        "legacy_{}_{}",
                        index + 1,
                        Self::gene_locus_regulatory_track_id(&track.motif_id)
                    ),
                    label: track
                        .motif_name
                        .clone()
                        .unwrap_or_else(|| track.motif_id.clone()),
                    provider_kind: GeneLocusRegulatoryScoreProviderKind::JasparPwm,
                    provider_id: "local_jaspar_registry".to_string(),
                    provider_version: Some(track.motif_id.clone()),
                    factors: vec![GeneLocusRegulatoryFactor {
                        factor_id: track.motif_id.clone(),
                        factor_label: track.motif_name.clone(),
                    }],
                    source_ids: vec![track.motif_id.clone()],
                    input_sequence_id: seq_id.to_string(),
                    input_sequence_sha256: sequence_sha256.clone(),
                    assembly: anchor
                        .map(|value| value.genome_id.clone())
                        .unwrap_or_default(),
                    chromosome: anchor
                        .map(|value| value.chromosome.clone())
                        .unwrap_or_default(),
                    anchor_start_1based: anchor.map(|value| value.start_1based).unwrap_or(1),
                    anchor_end_1based: anchor
                        .map(|value| value.end_1based)
                        .unwrap_or(dna.len()),
                    coordinate_convention: "loaded_sequence_0based_half_open; genomic_1based_inclusive"
                        .to_string(),
                    window_length_bp: track.motif_length_bp,
                    stride_bp: 1,
                    strand_policy: GeneLocusRegulatoryScoreStrandPolicy::Both,
                    score_kind: track.score_kind.clone(),
                    score_units: Self::gene_locus_score_kind(&track.score_kind)
                        .map(Self::gene_locus_score_units)
                        .unwrap_or_else(|_| "provider-declared score units".to_string()),
                    score_directionality: "higher_is_stronger_sequence_match".to_string(),
                    theoretical_min: None,
                    theoretical_max: None,
                    calibration_status: "matrix_specific_not_cross_track_calibrated".to_string(),
                    calibration_state: GeneLocusRegulatoryCalibrationState::MatrixSpecific,
                    calibration_id: None,
                    calibration_sha256: None,
                    calibration_statement: Some(
                        "Legacy JASPAR PWM score; values are not measured affinity and are not comparable across matrices by default."
                            .to_string(),
                    ),
                    track_start_0based: track.track_start_0based,
                    forward_scores: track.forward_scores.clone(),
                    reverse_scores: track.reverse_scores.clone(),
                    sites: track
                        .top_hits
                        .iter()
                        .map(|hit| {
                            let local_strand = if hit.local_strand.is_empty() {
                                hit.strand.clone()
                            } else {
                                hit.local_strand.clone()
                            };
                            let genomic_strand = if hit.genomic_strand.is_empty() {
                                Self::isoform_evidence_report_strand(
                                    &local_strand,
                                    anchor.and_then(|value| value.strand),
                                )
                            } else {
                                hit.genomic_strand.clone()
                            };
                            GeneLocusRegulatoryScoreSite {
                                site_id: format!("legacy-{}-site-{}", index + 1, hit.rank),
                                rank: hit.rank,
                                local_start_0based: hit.local_start_0based,
                                local_end_0based_exclusive: hit.local_end_0based_exclusive,
                                genomic_start_1based: hit.genomic_start_1based,
                                genomic_end_1based: hit.genomic_end_1based,
                                strand: genomic_strand.clone(),
                                local_strand,
                                genomic_strand,
                                score: hit.score,
                                label: None,
                            }
                        })
                        .collect(),
                    display_threshold: track.display_threshold,
                    scale_mode: GeneLocusRegulatoryScoreScaleMode::Independent,
                    scale_group: None,
                    shared_scale_justification: None,
                    display_scale_min: scale_min,
                    display_scale_max: scale_max,
                    color_hint: None,
                    line_style_hint: None,
                    source_path: None,
                    source_sha256: None,
                    request_sha256: None,
                    output_sha256: None,
                    provenance: track.provenance.clone(),
                    state: GeneLocusRegulatoryScoreState::Available,
                    warnings: vec![
                        "Legacy motif request normalized with historical global score settings."
                            .to_string(),
                    ],
                }
            })
            .collect()
    }

    fn gene_locus_jaspar_regulatory_tracks(
        &self,
        seq_id: &str,
        dna: &DNAsequence,
        local_start_1based: usize,
        local_end_1based: usize,
        anchor: Option<&SequenceGenomeAnchorSummary>,
        request: &GeneLocusRegulatoryScoreTrackRequest,
    ) -> Result<Vec<GeneLocusRegulatoryScoreTrack>, EngineError> {
        if request.track_id.trim().is_empty() {
            return Err(EngineError {
                code: ErrorCode::InvalidInput,
                message: "Regulatory score track_id must not be empty".to_string(),
                cause_chain: vec![],
            });
        }
        if request.source_ids.is_empty() {
            return Err(EngineError {
                code: ErrorCode::InvalidInput,
                message: format!(
                    "JASPAR regulatory score track '{}' requires at least one source_id/motif token",
                    request.track_id
                ),
                cause_chain: vec![],
            });
        }
        if request
            .display_threshold
            .is_some_and(|value| !value.is_finite())
        {
            return Err(EngineError {
                code: ErrorCode::InvalidInput,
                message: format!(
                    "Regulatory score track '{}' has a non-finite display threshold",
                    request.track_id
                ),
                cause_chain: vec![],
            });
        }
        let score_kind = Self::gene_locus_score_kind(&request.score_kind)?;
        let report = self.summarize_tfbs_score_tracks_internal(
            SequenceScanTarget::SeqId {
                seq_id: seq_id.to_string(),
                span_start_0based: Some(local_start_1based.saturating_sub(1)),
                span_end_0based_exclusive: Some(local_end_1based),
            },
            &request.source_ids,
            score_kind,
            request.clip_negative,
            false,
        )?;
        Self::require_evaluated_tfbs_tracks(&report)?;
        let calibration_state =
            if request.calibration_state == GeneLocusRegulatoryCalibrationState::Unspecified {
                GeneLocusRegulatoryCalibrationState::MatrixSpecific
            } else {
                request.calibration_state
            };
        Self::gene_locus_validate_calibration_binding(
            &request.track_id,
            calibration_state,
            request.calibration_id.as_deref(),
            request.calibration_sha256.as_deref(),
        )?;
        let binding_matches = |source_id: &str, tf_id: &str, tf_name: Option<&str>| {
            source_id.eq_ignore_ascii_case(tf_id)
                || tf_name.is_some_and(|name| source_id.eq_ignore_ascii_case(name))
        };
        if !request.source_factor_bindings.is_empty() {
            let mut binding_ids = BTreeSet::new();
            for binding in &request.source_factor_bindings {
                if binding.source_id.trim().is_empty()
                    || binding.factors.is_empty()
                    || !binding_ids.insert(binding.source_id.to_ascii_lowercase())
                {
                    return Err(EngineError {
                        code: ErrorCode::InvalidInput,
                        message: format!(
                            "Regulatory score track '{}' requires unique, non-empty source_factor_bindings with at least one factor",
                            request.track_id
                        ),
                        cause_chain: vec![],
                    });
                }
                if !report.tracks.iter().any(|track| {
                    binding_matches(&binding.source_id, &track.tf_id, track.tf_name.as_deref())
                }) {
                    return Err(EngineError {
                        code: ErrorCode::InvalidInput,
                        message: format!(
                            "Regulatory score track '{}' has no resolved matrix/model matching source_factor_binding '{}'",
                            request.track_id, binding.source_id
                        ),
                        cause_chain: vec![],
                    });
                }
            }
            for track in &report.tracks {
                let matches = request
                    .source_factor_bindings
                    .iter()
                    .filter(|binding| {
                        binding_matches(&binding.source_id, &track.tf_id, track.tf_name.as_deref())
                    })
                    .count();
                if matches != 1 {
                    return Err(EngineError {
                        code: ErrorCode::InvalidInput,
                        message: format!(
                            "Regulatory score track '{}' requires exactly one source_factor_binding for resolved source '{}'",
                            request.track_id, track.tf_id
                        ),
                        cause_chain: vec![],
                    });
                }
            }
        }
        let multiple = report.tracks.len() > 1;
        let sequence_sha256 = crate::digest_utils::sha256_prefixed_str(&dna.get_forward_string());
        Ok(report
            .tracks
            .into_iter()
            .map(|track| {
                let mut forward_scores = track.forward_scores;
                let mut reverse_scores = track.reverse_scores;
                match request.strand_policy {
                    GeneLocusRegulatoryScoreStrandPolicy::Both => {}
                    GeneLocusRegulatoryScoreStrandPolicy::ForwardOnly => reverse_scores.clear(),
                    GeneLocusRegulatoryScoreStrandPolicy::ReverseOnly => forward_scores.clear(),
                }
                let sites = track
                    .top_peaks
                    .iter()
                    .filter(|peak| {
                        request
                            .display_threshold
                            .is_none_or(|threshold| peak.score > threshold)
                    })
                    .filter(|peak| match request.strand_policy {
                        GeneLocusRegulatoryScoreStrandPolicy::Both => true,
                        GeneLocusRegulatoryScoreStrandPolicy::ForwardOnly => !peak.is_reverse,
                        GeneLocusRegulatoryScoreStrandPolicy::ReverseOnly => peak.is_reverse,
                    })
                    .take(request.top_hit_count.min(50))
                    .map(|peak| {
                        let (genomic_start, genomic_end) =
                            Self::isoform_evidence_local_range_to_report_1based(
                                anchor,
                                peak.start_0based.saturating_add(1),
                                peak.end_0based_exclusive,
                            );
                        let local_strand =
                            if peak.is_reverse { "-" } else { "+" }.to_string();
                        let genomic_strand = Self::isoform_evidence_report_strand(
                            &local_strand,
                            anchor.and_then(|value| value.strand),
                        );
                        GeneLocusRegulatoryScoreSite {
                            site_id: format!(
                                "{}-{}-site-{}",
                                Self::gene_locus_regulatory_track_id(&request.track_id),
                                Self::gene_locus_regulatory_track_id(&track.tf_id),
                                peak.rank
                            ),
                            rank: peak.rank,
                            local_start_0based: peak.start_0based,
                            local_end_0based_exclusive: peak.end_0based_exclusive,
                            genomic_start_1based: genomic_start,
                            genomic_end_1based: genomic_end,
                            strand: genomic_strand.clone(),
                            local_strand,
                            genomic_strand,
                            score: peak.score,
                            label: track.tf_name.clone(),
                        }
                    })
                    .collect::<Vec<_>>();
                let (mut scale_min, mut scale_max) =
                    Self::gene_locus_regulatory_scale_bounds(&forward_scores, &reverse_scores);
                if request.scale_mode == GeneLocusRegulatoryScoreScaleMode::Fixed {
                    let (Some(fixed_min), Some(fixed_max)) =
                        (request.fixed_scale_min, request.fixed_scale_max)
                    else {
                        return Err(EngineError {
                            code: ErrorCode::InvalidInput,
                            message: format!(
                                "Regulatory score track '{}' uses fixed scaling without fixed_scale_min/fixed_scale_max",
                                request.track_id
                            ),
                            cause_chain: vec![],
                        });
                    };
                    if !fixed_min.is_finite() || !fixed_max.is_finite() || fixed_max <= fixed_min {
                        return Err(EngineError {
                            code: ErrorCode::InvalidInput,
                            message: format!(
                                "Regulatory score track '{}' requires finite fixed_scale_min < fixed_scale_max",
                                request.track_id
                            ),
                            cause_chain: vec![],
                        });
                    }
                    scale_min = fixed_min;
                    scale_max = fixed_max;
                }
                let normalized_id = if multiple {
                    format!(
                        "{}__{}",
                        Self::gene_locus_regulatory_track_id(&request.track_id),
                        Self::gene_locus_regulatory_track_id(&track.tf_id)
                    )
                } else {
                    Self::gene_locus_regulatory_track_id(&request.track_id)
                };
                let normalization = track.normalization_reference.as_ref();
                let default_factors = vec![GeneLocusRegulatoryFactor {
                    factor_id: track.tf_id.clone(),
                    factor_label: track.tf_name.clone(),
                }];
                let mut warnings = vec![
                    "PWM values are predicted sequence-match scores, not observed binding or biochemical affinity."
                        .to_string(),
                ];
                let factors = if !request.source_factor_bindings.is_empty() {
                    request
                        .source_factor_bindings
                        .iter()
                        .find(|binding| {
                            binding_matches(
                                &binding.source_id,
                                &track.tf_id,
                                track.tf_name.as_deref(),
                            )
                        })
                        .map(|binding| binding.factors.clone())
                        .unwrap_or_else(|| default_factors.clone())
                } else if request.factors.is_empty() {
                    default_factors.clone()
                } else if multiple {
                    let matched = request
                        .factors
                        .iter()
                        .filter(|factor| {
                            binding_matches(
                                &factor.factor_id,
                                &track.tf_id,
                                track.tf_name.as_deref(),
                            )
                        })
                        .cloned()
                        .collect::<Vec<_>>();
                    if matched.is_empty() {
                        warnings.push(
                            "A legacy request-level factor list was not copied to this matrix because no exact source match was present; the resolved matrix identity is used instead."
                                .to_string(),
                        );
                        default_factors.clone()
                    } else {
                        matched
                    }
                } else {
                    request.factors.clone()
                };
                Ok(GeneLocusRegulatoryScoreTrack {
                    track_id: normalized_id,
                    label: if request.label.trim().is_empty() {
                        track
                            .tf_name
                            .clone()
                            .unwrap_or_else(|| track.tf_id.clone())
                    } else if multiple {
                        format!(
                            "{} - {}",
                            request.label,
                            track.tf_name.as_deref().unwrap_or(track.tf_id.as_str())
                        )
                    } else {
                        request.label.clone()
                    },
                    provider_kind: GeneLocusRegulatoryScoreProviderKind::JasparPwm,
                    provider_id: "local_jaspar_registry".to_string(),
                    provider_version: Some(track.tf_id.clone()),
                    factors,
                    source_ids: vec![track.tf_id.clone()],
                    input_sequence_id: seq_id.to_string(),
                    input_sequence_sha256: sequence_sha256.clone(),
                    assembly: anchor
                        .map(|value| value.genome_id.clone())
                        .unwrap_or_default(),
                    chromosome: anchor
                        .map(|value| value.chromosome.clone())
                        .unwrap_or_default(),
                    anchor_start_1based: anchor.map(|value| value.start_1based).unwrap_or(1),
                    anchor_end_1based: anchor
                        .map(|value| value.end_1based)
                        .unwrap_or(dna.len()),
                    coordinate_convention: "loaded_sequence_0based_half_open; genomic_1based_inclusive"
                        .to_string(),
                    window_length_bp: track.motif_length_bp,
                    stride_bp: 1,
                    strand_policy: request.strand_policy,
                    score_kind: score_kind.as_str().to_string(),
                    score_units: request
                        .score_units
                        .clone()
                        .unwrap_or_else(|| Self::gene_locus_score_units(score_kind)),
                    score_directionality: "higher_is_stronger_sequence_match".to_string(),
                    theoretical_min: normalization.map(|value| value.theoretical_min_score),
                    theoretical_max: normalization.map(|value| value.theoretical_max_score),
                    calibration_status: calibration_state.as_str().to_string(),
                    calibration_state,
                    calibration_id: request.calibration_id.clone(),
                    calibration_sha256: request.calibration_sha256.clone(),
                    calibration_statement: request.calibration_statement.clone().or_else(|| {
                        Some(
                            "JASPAR PWM sequence-match prediction; not measured affinity and not cross-matrix calibrated."
                                .to_string(),
                        )
                    }),
                    track_start_0based: track.track_start_0based,
                    forward_scores,
                    reverse_scores,
                    sites,
                    display_threshold: request.display_threshold,
                    scale_mode: request.scale_mode,
                    scale_group: request.scale_group.clone(),
                    shared_scale_justification: request.shared_scale_justification.clone(),
                    display_scale_min: scale_min,
                    display_scale_max: scale_max,
                    color_hint: request.color_hint.clone(),
                    line_style_hint: request.line_style_hint.clone(),
                    source_path: None,
                    source_sha256: None,
                    request_sha256: serde_json::to_string(request)
                        .ok()
                        .map(|value| crate::digest_utils::sha256_prefixed_str(&value)),
                    output_sha256: None,
                    provenance: format!(
                        "active local JASPAR registry; matrix_id={}; score_kind={}; clip_negative={}",
                        track.tf_id,
                        score_kind.as_str(),
                        request.clip_negative
                    ),
                    state: GeneLocusRegulatoryScoreState::Available,
                    warnings,
                })
            })
            .collect::<Result<Vec<_>, EngineError>>()?)
    }

    fn gene_locus_external_score_payload_sha256(
        resource: &GeneLocusExternalRegulatoryScoreResource,
    ) -> Result<String, EngineError> {
        let payload = serde_json::to_string(&serde_json::json!({
            "track_start_0based": resource.track_start_0based,
            "forward_scores": resource.forward_scores,
            "reverse_scores": resource.reverse_scores,
            "sites": resource.sites,
        }))
        .map_err(|error| EngineError {
            code: ErrorCode::Internal,
            message: format!("Could not canonicalize external regulatory score payload: {error}"),
            cause_chain: vec![],
        })?;
        Ok(crate::digest_utils::sha256_prefixed_str(&payload))
    }

    fn gene_locus_is_sha256_binding(value: &str) -> bool {
        value.strip_prefix("sha256:").is_some_and(|digest| {
            digest.len() == 64 && digest.bytes().all(|byte| byte.is_ascii_hexdigit())
        })
    }

    fn gene_locus_external_regulatory_track(
        &self,
        seq_id: &str,
        dna: &DNAsequence,
        local_start_1based: usize,
        local_end_1based: usize,
        anchor: Option<&SequenceGenomeAnchorSummary>,
        request: &GeneLocusRegulatoryScoreTrackRequest,
    ) -> Result<GeneLocusRegulatoryScoreTrack, EngineError> {
        let path = request
            .source_path
            .as_deref()
            .map(str::trim)
            .filter(|value| !value.is_empty())
            .ok_or_else(|| EngineError {
                code: ErrorCode::InvalidInput,
                message: format!(
                    "External regulatory score track '{}' requires source_path",
                    request.track_id
                ),
                cause_chain: vec![],
            })?;
        let text = std::fs::read_to_string(path).map_err(|error| EngineError {
            code: ErrorCode::Io,
            message: format!("Could not read external regulatory score file '{path}': {error}"),
            cause_chain: vec![],
        })?;
        let resource = serde_json::from_str::<GeneLocusExternalRegulatoryScoreResource>(&text)
            .map_err(|error| EngineError {
                code: ErrorCode::InvalidInput,
                message: format!(
                    "Could not parse external regulatory score file '{path}': {error}"
                ),
                cause_chain: vec![],
            })?;
        if resource.schema != GENE_LOCUS_EXTERNAL_REGULATORY_SCORE_SCHEMA {
            return Err(EngineError {
                code: ErrorCode::InvalidInput,
                message: format!(
                    "External regulatory score file '{path}' uses schema '{}'; expected '{}'",
                    resource.schema, GENE_LOCUS_EXTERNAL_REGULATORY_SCORE_SCHEMA
                ),
                cause_chain: vec![],
            });
        }
        let anchor = anchor.ok_or_else(|| EngineError {
            code: ErrorCode::InvalidInput,
            message: format!(
                "External regulatory score track '{}' requires a canonical genome anchor",
                request.track_id
            ),
            cause_chain: vec![],
        })?;
        let sequence_sha256 = crate::digest_utils::sha256_prefixed_str(&dna.get_forward_string());
        let binding_matches = resource.input_sequence_id == seq_id
            && resource.input_sequence_sha256 == sequence_sha256
            && resource.assembly.eq_ignore_ascii_case(&anchor.genome_id)
            && Self::normalize_chromosome_alias(&resource.chromosome)
                == Self::normalize_chromosome_alias(&anchor.chromosome)
            && resource.anchor_start_1based == anchor.start_1based
            && resource.anchor_end_1based == anchor.end_1based
            && resource.coordinate_convention == "genomic_1based_inclusive";
        if !binding_matches {
            return Err(EngineError {
                code: ErrorCode::InvalidInput,
                message: format!(
                    "External regulatory score track '{}' is stale or bound to a different sequence/assembly/locus",
                    request.track_id
                ),
                cause_chain: vec![],
            });
        }
        if resource.model_id.trim().is_empty()
            || !Self::gene_locus_is_sha256_binding(&resource.request_schema_sha256)
            || !Self::gene_locus_is_sha256_binding(&resource.request_sha256)
            || resource.calibration_statement.trim().is_empty()
        {
            return Err(EngineError {
                code: ErrorCode::InvalidInput,
                message: format!(
                    "External regulatory score track '{}' lacks model, canonical SHA-256 request bindings, or calibration provenance",
                    request.track_id
                ),
                cause_chain: vec![],
            });
        }
        Self::gene_locus_validate_calibration_binding(
            &request.track_id,
            resource.calibration_state,
            resource.calibration_id.as_deref(),
            resource.calibration_sha256.as_deref(),
        )?;
        if (request.calibration_state != GeneLocusRegulatoryCalibrationState::Unspecified
            && request.calibration_state != resource.calibration_state)
            || request
                .calibration_id
                .as_deref()
                .is_some_and(|value| Some(value) != resource.calibration_id.as_deref())
            || request
                .calibration_sha256
                .as_deref()
                .is_some_and(|value| Some(value) != resource.calibration_sha256.as_deref())
        {
            return Err(EngineError {
                code: ErrorCode::InvalidInput,
                message: format!(
                    "External regulatory score track '{}' calibration binding differs from its resource",
                    request.track_id
                ),
                cause_chain: vec![],
            });
        }
        let payload_sha256 = Self::gene_locus_external_score_payload_sha256(&resource)?;
        if resource.score_payload_sha256 != payload_sha256 {
            return Err(EngineError {
                code: ErrorCode::InvalidInput,
                message: format!(
                    "External regulatory score track '{}' payload digest does not match its score values/sites",
                    request.track_id
                ),
                cause_chain: vec![],
            });
        }
        if !request.score_kind.trim().is_empty() && request.score_kind != resource.score_kind {
            return Err(EngineError {
                code: ErrorCode::InvalidInput,
                message: format!(
                    "External regulatory score track '{}' declares score_kind '{}' but resource supplies '{}'",
                    request.track_id, request.score_kind, resource.score_kind
                ),
                cause_chain: vec![],
            });
        }
        if !request.factors.is_empty() && request.factors != resource.factors {
            return Err(EngineError {
                code: ErrorCode::InvalidInput,
                message: format!(
                    "External regulatory score track '{}' factor binding differs from its resource",
                    request.track_id
                ),
                cause_chain: vec![],
            });
        }
        let source_factor_binding = if request.source_factor_bindings.is_empty() {
            None
        } else if request.source_factor_bindings.len() == 1 {
            let binding = &request.source_factor_bindings[0];
            let source_matches = binding.source_id.eq_ignore_ascii_case(&resource.model_id)
                || request
                    .source_ids
                    .iter()
                    .any(|source_id| binding.source_id.eq_ignore_ascii_case(source_id));
            if !source_matches || binding.factors != resource.factors {
                return Err(EngineError {
                    code: ErrorCode::InvalidInput,
                    message: format!(
                        "External regulatory score track '{}' source_factor_binding differs from its resource",
                        request.track_id
                    ),
                    cause_chain: vec![],
                });
            }
            Some(binding)
        } else {
            return Err(EngineError {
                code: ErrorCode::InvalidInput,
                message: format!(
                    "External regulatory score track '{}' accepts at most one source_factor_binding",
                    request.track_id
                ),
                cause_chain: vec![],
            });
        };
        if resource.window_length_bp == 0 || resource.stride_bp == 0 {
            return Err(EngineError {
                code: ErrorCode::InvalidInput,
                message: format!(
                    "External regulatory score track '{}' requires positive window_length_bp and stride_bp",
                    request.track_id
                ),
                cause_chain: vec![],
            });
        }
        if resource
            .forward_scores
            .iter()
            .chain(resource.reverse_scores.iter())
            .any(|value| !value.is_finite())
        {
            return Err(EngineError {
                code: ErrorCode::InvalidInput,
                message: format!(
                    "External regulatory score track '{}' contains non-finite values",
                    request.track_id
                ),
                cause_chain: vec![],
            });
        }
        let value_count = resource
            .forward_scores
            .len()
            .max(resource.reverse_scores.len());
        if value_count == 0 {
            return Err(EngineError {
                code: ErrorCode::InvalidInput,
                message: format!(
                    "External regulatory score track '{}' contains no continuous scores",
                    request.track_id
                ),
                cause_chain: vec![],
            });
        }
        match resource.strand_policy {
            GeneLocusRegulatoryScoreStrandPolicy::Both
                if resource.forward_scores.len() != resource.reverse_scores.len() =>
            {
                return Err(EngineError {
                    code: ErrorCode::InvalidInput,
                    message: format!(
                        "External regulatory score track '{}' has unequal forward/reverse vector lengths under strand_policy=both",
                        request.track_id
                    ),
                    cause_chain: vec![],
                });
            }
            GeneLocusRegulatoryScoreStrandPolicy::ForwardOnly
                if resource.forward_scores.is_empty() || !resource.reverse_scores.is_empty() =>
            {
                return Err(EngineError {
                    code: ErrorCode::InvalidInput,
                    message: format!(
                        "External regulatory score track '{}' declares strand_policy=forward_only without an exclusive forward score vector",
                        request.track_id
                    ),
                    cause_chain: vec![],
                });
            }
            GeneLocusRegulatoryScoreStrandPolicy::ReverseOnly
                if resource.reverse_scores.is_empty() || !resource.forward_scores.is_empty() =>
            {
                return Err(EngineError {
                    code: ErrorCode::InvalidInput,
                    message: format!(
                        "External regulatory score track '{}' declares strand_policy=reverse_only without an exclusive reverse score vector",
                        request.track_id
                    ),
                    cause_chain: vec![],
                });
            }
            _ => {}
        }
        let last_window_end = resource
            .track_start_0based
            .saturating_add(
                value_count
                    .saturating_sub(1)
                    .saturating_mul(resource.stride_bp),
            )
            .saturating_add(resource.window_length_bp);
        if last_window_end > dna.len() {
            return Err(EngineError {
                code: ErrorCode::InvalidInput,
                message: format!(
                    "External regulatory score track '{}' extends beyond the active sequence",
                    request.track_id
                ),
                cause_chain: vec![],
            });
        }
        for site in &resource.sites {
            if !site.score.is_finite()
                || site.local_end_0based_exclusive <= site.local_start_0based
                || site.local_end_0based_exclusive > dna.len()
                || !matches!(site.strand.as_str(), "+" | "-")
                || (resource.strand_policy == GeneLocusRegulatoryScoreStrandPolicy::ForwardOnly
                    && site.strand != "+")
                || (resource.strand_policy == GeneLocusRegulatoryScoreStrandPolicy::ReverseOnly
                    && site.strand != "-")
            {
                return Err(EngineError {
                    code: ErrorCode::InvalidInput,
                    message: format!(
                        "External regulatory score track '{}' contains invalid site '{}'",
                        request.track_id, site.site_id
                    ),
                    cause_chain: vec![],
                });
            }
            let expected = Self::isoform_evidence_local_range_to_report_1based(
                Some(anchor),
                site.local_start_0based + 1,
                site.local_end_0based_exclusive,
            );
            if expected != (site.genomic_start_1based, site.genomic_end_1based) {
                return Err(EngineError {
                    code: ErrorCode::InvalidInput,
                    message: format!(
                        "External regulatory score track '{}' site '{}' has stale coordinate mapping",
                        request.track_id, site.site_id
                    ),
                    cause_chain: vec![],
                });
            }
        }
        let locus_start_0based = local_start_1based.saturating_sub(1);
        let first_index = if resource.track_start_0based >= locus_start_0based {
            0
        } else {
            locus_start_0based
                .saturating_sub(resource.track_start_0based)
                .div_ceil(resource.stride_bp)
        };
        let mut end_index = first_index;
        while end_index < value_count {
            let window_start = resource
                .track_start_0based
                .saturating_add(end_index.saturating_mul(resource.stride_bp));
            if window_start >= local_end_1based {
                break;
            }
            end_index += 1;
        }
        let slice_scores = |values: &[f64]| {
            if values.is_empty() || first_index >= values.len() {
                vec![]
            } else {
                values[first_index..end_index.min(values.len())].to_vec()
            }
        };
        let mut forward_scores = slice_scores(&resource.forward_scores);
        let mut reverse_scores = slice_scores(&resource.reverse_scores);
        let effective_strand_policy = match request.strand_policy {
            GeneLocusRegulatoryScoreStrandPolicy::Both => resource.strand_policy,
            GeneLocusRegulatoryScoreStrandPolicy::ForwardOnly => {
                if forward_scores.is_empty() {
                    return Err(EngineError {
                        code: ErrorCode::InvalidInput,
                        message: format!(
                            "External regulatory score track '{}' cannot provide the requested forward-only presentation",
                            request.track_id
                        ),
                        cause_chain: vec![],
                    });
                }
                reverse_scores.clear();
                GeneLocusRegulatoryScoreStrandPolicy::ForwardOnly
            }
            GeneLocusRegulatoryScoreStrandPolicy::ReverseOnly => {
                if reverse_scores.is_empty() {
                    return Err(EngineError {
                        code: ErrorCode::InvalidInput,
                        message: format!(
                            "External regulatory score track '{}' cannot provide the requested reverse-only presentation",
                            request.track_id
                        ),
                        cause_chain: vec![],
                    });
                }
                forward_scores.clear();
                GeneLocusRegulatoryScoreStrandPolicy::ReverseOnly
            }
        };
        if forward_scores.is_empty() && reverse_scores.is_empty() {
            return Err(EngineError {
                code: ErrorCode::InvalidInput,
                message: format!(
                    "External regulatory score track '{}' has no values in the requested locus span",
                    request.track_id
                ),
                cause_chain: vec![],
            });
        }
        let mut sites = resource
            .sites
            .iter()
            .filter(|site| {
                site.local_end_0based_exclusive >= local_start_1based
                    && site.local_start_0based < local_end_1based
                    && match request.strand_policy {
                        GeneLocusRegulatoryScoreStrandPolicy::Both => true,
                        GeneLocusRegulatoryScoreStrandPolicy::ForwardOnly => site.strand == "+",
                        GeneLocusRegulatoryScoreStrandPolicy::ReverseOnly => site.strand == "-",
                    }
                    && request
                        .display_threshold
                        .is_none_or(|threshold| site.score > threshold)
            })
            .cloned()
            .collect::<Vec<_>>();
        sites.sort_by(|left, right| {
            right
                .score
                .total_cmp(&left.score)
                .then(left.local_start_0based.cmp(&right.local_start_0based))
                .then(left.site_id.cmp(&right.site_id))
        });
        sites.truncate(request.top_hit_count.min(50));
        for (index, site) in sites.iter_mut().enumerate() {
            site.rank = index + 1;
            let local_strand = if site.local_strand.is_empty() {
                site.strand.clone()
            } else {
                site.local_strand.clone()
            };
            site.local_strand = local_strand.clone();
            site.genomic_strand =
                Self::isoform_evidence_report_strand(&local_strand, anchor.strand);
        }
        let (mut scale_min, mut scale_max) =
            Self::gene_locus_regulatory_scale_bounds(&forward_scores, &reverse_scores);
        if request.scale_mode == GeneLocusRegulatoryScoreScaleMode::Fixed {
            let (Some(fixed_min), Some(fixed_max)) =
                (request.fixed_scale_min, request.fixed_scale_max)
            else {
                return Err(EngineError {
                    code: ErrorCode::InvalidInput,
                    message: format!(
                        "Regulatory score track '{}' uses fixed scaling without fixed bounds",
                        request.track_id
                    ),
                    cause_chain: vec![],
                });
            };
            if !fixed_min.is_finite() || !fixed_max.is_finite() || fixed_max <= fixed_min {
                return Err(EngineError {
                    code: ErrorCode::InvalidInput,
                    message: format!(
                        "Regulatory score track '{}' requires finite fixed_scale_min < fixed_scale_max",
                        request.track_id
                    ),
                    cause_chain: vec![],
                });
            }
            scale_min = fixed_min;
            scale_max = fixed_max;
        }
        let source_sha256 = crate::digest_utils::sha256_file_hex(std::path::Path::new(path))
            .map(|digest| format!("sha256:{digest}"))
            .map_err(|error| EngineError {
                code: ErrorCode::Io,
                message: format!(
                    "Could not digest external regulatory score file '{path}': {error}"
                ),
                cause_chain: vec![],
            })?;
        Ok(GeneLocusRegulatoryScoreTrack {
            track_id: Self::gene_locus_regulatory_track_id(&request.track_id),
            label: if request.label.trim().is_empty() {
                resource.label.clone()
            } else {
                request.label.clone()
            },
            provider_kind: GeneLocusRegulatoryScoreProviderKind::ExternalModelScores,
            provider_id: resource.model_id.clone(),
            provider_version: resource.model_version.clone(),
            factors: if let Some(binding) = source_factor_binding {
                binding.factors.clone()
            } else if request.factors.is_empty() {
                resource.factors.clone()
            } else {
                request.factors.clone()
            },
            source_ids: if request.source_ids.is_empty() {
                vec![resource.model_id.clone()]
            } else {
                request.source_ids.clone()
            },
            input_sequence_id: resource.input_sequence_id.clone(),
            input_sequence_sha256: resource.input_sequence_sha256.clone(),
            assembly: resource.assembly.clone(),
            chromosome: resource.chromosome.clone(),
            anchor_start_1based: resource.anchor_start_1based,
            anchor_end_1based: resource.anchor_end_1based,
            coordinate_convention: resource.coordinate_convention.clone(),
            window_length_bp: resource.window_length_bp,
            stride_bp: resource.stride_bp,
            strand_policy: effective_strand_policy,
            score_kind: resource.score_kind.clone(),
            score_units: resource.score_units.clone(),
            score_directionality: resource.score_directionality.clone(),
            theoretical_min: resource.theoretical_min,
            theoretical_max: resource.theoretical_max,
            calibration_status: resource.calibration_state.as_str().to_string(),
            calibration_state: resource.calibration_state,
            calibration_id: resource.calibration_id.clone(),
            calibration_sha256: resource.calibration_sha256.clone(),
            calibration_statement: Some(resource.calibration_statement.clone()),
            track_start_0based: resource
                .track_start_0based
                .saturating_add(first_index.saturating_mul(resource.stride_bp)),
            forward_scores,
            reverse_scores,
            sites,
            display_threshold: request.display_threshold,
            scale_mode: request.scale_mode,
            scale_group: request.scale_group.clone(),
            shared_scale_justification: request.shared_scale_justification.clone(),
            display_scale_min: scale_min,
            display_scale_max: scale_max,
            color_hint: request.color_hint.clone(),
            line_style_hint: request.line_style_hint.clone(),
            source_path: Some(path.to_string()),
            source_sha256: Some(source_sha256),
            request_sha256: Some(resource.request_sha256.clone()),
            output_sha256: Some(payload_sha256),
            provenance: resource.provenance.clone(),
            state: GeneLocusRegulatoryScoreState::Available,
            warnings: resource.warnings.clone(),
        })
    }

    fn gene_locus_apply_regulatory_shared_scales(
        tracks: &mut [GeneLocusRegulatoryScoreTrack],
    ) -> Result<(), EngineError> {
        let mut groups = BTreeMap::<String, Vec<usize>>::new();
        for (index, track) in tracks.iter().enumerate() {
            if track.scale_mode != GeneLocusRegulatoryScoreScaleMode::SharedGroup {
                continue;
            }
            let group = track
                .scale_group
                .as_deref()
                .map(str::trim)
                .filter(|value| !value.is_empty())
                .ok_or_else(|| EngineError {
                    code: ErrorCode::InvalidInput,
                    message: format!(
                        "Regulatory score track '{}' requests shared_group scaling without scale_group",
                        track.track_id
                    ),
                    cause_chain: vec![],
                })?;
            groups.entry(group.to_string()).or_default().push(index);
        }
        for (group, indices) in groups {
            let first = &tracks[indices[0]];
            let justification = first
                .shared_scale_justification
                .as_deref()
                .map(str::trim)
                .filter(|value| !value.is_empty())
                .ok_or_else(|| EngineError {
                    code: ErrorCode::InvalidInput,
                    message: format!(
                        "Regulatory score scale group '{group}' lacks a shared calibration/comparability justification"
                    ),
                    cause_chain: vec![],
                })?;
            for index in &indices {
                let track = &tracks[*index];
                let same_semantics = track.score_kind == first.score_kind
                    && track.score_units == first.score_units
                    && track.score_directionality == first.score_directionality;
                let same_source = track.provider_kind == first.provider_kind
                    && track.provider_id == first.provider_id
                    && track.provider_version == first.provider_version
                    && track.source_ids == first.source_ids;
                let same_source_calibration = same_source
                    && track.calibration_state == first.calibration_state
                    && track.calibration_id == first.calibration_id
                    && track.calibration_sha256 == first.calibration_sha256;
                let shared_calibration = track.calibration_state
                    == GeneLocusRegulatoryCalibrationState::CrossSourceCalibrated
                    && first.calibration_state
                        == GeneLocusRegulatoryCalibrationState::CrossSourceCalibrated
                    && track.calibration_id.is_some()
                    && track.calibration_id == first.calibration_id
                    && track.calibration_sha256.is_some()
                    && track.calibration_sha256 == first.calibration_sha256;
                let compatible = same_semantics
                    && (same_source_calibration || shared_calibration)
                    && track.shared_scale_justification.as_deref().map(str::trim)
                        == Some(justification);
                if !compatible {
                    return Err(EngineError {
                        code: ErrorCode::InvalidInput,
                        message: format!(
                            "Regulatory score scale group '{group}' mixes score semantics or source identities without one exact cross-source calibration binding"
                        ),
                        cause_chain: vec![],
                    });
                }
            }
            let scale_min = indices
                .iter()
                .map(|index| tracks[*index].display_scale_min)
                .min_by(f64::total_cmp)
                .unwrap_or(0.0);
            let scale_max = indices
                .iter()
                .map(|index| tracks[*index].display_scale_max)
                .max_by(f64::total_cmp)
                .unwrap_or(1.0);
            for index in indices {
                tracks[index].display_scale_min = scale_min;
                tracks[index].display_scale_max = scale_max;
            }
        }
        Ok(())
    }

    fn gene_locus_regulatory_score_tracks(
        &self,
        seq_id: &str,
        dna: &DNAsequence,
        local_start_1based: usize,
        local_end_1based: usize,
        anchor: Option<&SequenceGenomeAnchorSummary>,
        request: &GeneLocusEvidenceDisplayRequest,
        motif_tracks: &[GeneLocusMotifTrack],
    ) -> Result<Vec<GeneLocusRegulatoryScoreTrack>, EngineError> {
        let mut tracks =
            self.gene_locus_legacy_regulatory_tracks(seq_id, dna, anchor, motif_tracks);
        for score_request in &request.regulatory_score_tracks {
            match score_request.provider_kind {
                GeneLocusRegulatoryScoreProviderKind::JasparPwm => {
                    tracks.extend(self.gene_locus_jaspar_regulatory_tracks(
                        seq_id,
                        dna,
                        local_start_1based,
                        local_end_1based,
                        anchor,
                        score_request,
                    )?)
                }
                GeneLocusRegulatoryScoreProviderKind::ExternalModelScores => {
                    tracks.push(self.gene_locus_external_regulatory_track(
                        seq_id,
                        dna,
                        local_start_1based,
                        local_end_1based,
                        anchor,
                        score_request,
                    )?)
                }
                GeneLocusRegulatoryScoreProviderKind::Other => {
                    return Err(EngineError {
                        code: ErrorCode::InvalidInput,
                        message: format!(
                            "Regulatory score track '{}' uses provider_kind=other, for which no adapter is registered",
                            score_request.track_id
                        ),
                        cause_chain: vec![],
                    });
                }
            }
        }
        let mut ids = BTreeSet::new();
        for track in &tracks {
            if !ids.insert(track.track_id.to_ascii_lowercase()) {
                return Err(EngineError {
                    code: ErrorCode::InvalidInput,
                    message: format!(
                        "Duplicate normalized regulatory score track_id '{}'",
                        track.track_id
                    ),
                    cause_chain: vec![],
                });
            }
        }
        Self::gene_locus_apply_regulatory_shared_scales(&mut tracks)?;
        Ok(tracks)
    }

    fn gene_locus_conservation_blocks(
        &self,
        seq_id: &str,
        local_start_1based: usize,
        local_end_1based: usize,
        request: &GeneLocusEvidenceDisplayRequest,
        warnings: &mut Vec<String>,
    ) -> Result<
        (
            Vec<GeneLocusConservationBlockOverlay>,
            Vec<GeneIsoformEvidenceProvenanceSource>,
        ),
        EngineError,
    > {
        let mut rows = vec![];
        let mut sources = vec![];
        let mut seen_paths = BTreeSet::new();
        for raw_path in &request.homology_report_paths {
            let path = raw_path.trim();
            if path.is_empty() || !seen_paths.insert(path.to_string()) {
                continue;
            }
            let payload = std::fs::read(path).map_err(|error| EngineError {
                code: ErrorCode::Io,
                message: format!("Could not read homology report '{path}': {error}"),
                cause_chain: vec![],
            })?;
            let report: GenomicRegionHomologyScreenReport = serde_json::from_slice(&payload)
                .map_err(|error| EngineError {
                    code: ErrorCode::InvalidInput,
                    message: format!("Could not parse homology report '{path}': {error}"),
                    cause_chain: vec![],
                })?;
            super::region_homology::validate_genomic_region_homology_report(&report)?;
            sources.push(GeneIsoformEvidenceProvenanceSource {
                source_kind: "genomic_region_homology_report".to_string(),
                source_id: format!("{}/{}", report.query.set_id, report.query.region.region_id),
                schema: Some(report.schema.clone()),
                path: request.include_local_source_paths.then(|| path.to_string()),
                sha256: Some(report.content_sha256.clone()),
            });
            let mut incompatible = false;
            let mut outside = 0usize;
            for block in &report.conserved_blocks {
                let interval = gentle_protocol::GenomicRegionInterval {
                    reference: report.query.region.interval.reference.clone(),
                    start_0based: block.genomic_start_0based,
                    end_0based_exclusive: block.genomic_end_0based_exclusive,
                    strand: block.genomic_strand,
                    coordinate_convention:
                        gentle_protocol::GenomicRegionCoordinateConvention::ZeroBasedHalfOpen,
                };
                let projection = match self.local_projection_for_interval(seq_id, &interval) {
                    Ok(projection) => projection,
                    Err(_) => {
                        incompatible = true;
                        continue;
                    }
                };
                let block_local_start = projection.local_start_0based.saturating_add(1) as usize;
                let block_local_end = projection.local_end_0based_exclusive as usize;
                if block_local_end < local_start_1based || block_local_start > local_end_1based {
                    outside += 1;
                    continue;
                }
                rows.push(GeneLocusConservationBlockOverlay {
                    report_content_sha256: report.content_sha256.clone(),
                    block_id: block.block_id.clone(),
                    support_class: block.support_class,
                    local_start_1based: block_local_start.max(local_start_1based),
                    local_end_1based: block_local_end.min(local_end_1based),
                    genomic_start_0based: block.genomic_start_0based,
                    genomic_end_0based_exclusive: block.genomic_end_0based_exclusive,
                    support_fraction: block.support_fraction,
                    supporting_genome_ids: block.supporting_genome_ids.clone(),
                    available_genome_ids: block.available_genome_ids.clone(),
                    unavailable_genome_ids: block.unavailable_genome_ids.clone(),
                });
            }
            if incompatible {
                warnings.push(format!(
                    "Homology report '{path}' contains blocks whose assembly or contig is incompatible with locus sequence '{seq_id}'."
                ));
            }
            if outside > 0 {
                warnings.push(format!(
                    "Homology report '{path}' has {outside} block(s) outside the displayed locus."
                ));
            }
        }
        rows.sort_by(|left, right| {
            (
                left.local_start_1based,
                left.local_end_1based,
                left.support_class,
                left.block_id.as_str(),
            )
                .cmp(&(
                    right.local_start_1based,
                    right.local_end_1based,
                    right.support_class,
                    right.block_id.as_str(),
                ))
        });
        Ok((rows, sources))
    }

    pub fn build_gene_locus_evidence_display_report(
        &self,
        seq_id: &str,
        request: &GeneLocusEvidenceDisplayRequest,
    ) -> Result<GeneLocusEvidenceDisplayReport, EngineError> {
        crate::gentle_gui_profile_scope!("GentleEngine::build_gene_locus_evidence_display_report");
        let mut base_request = request.isoform_evidence.clone();
        base_request.occupancy_track_names.clear();
        let mut isoform_evidence =
            self.build_gene_isoform_evidence_report(seq_id, &base_request)?;
        let splicing = isoform_evidence
            .splicing
            .as_ref()
            .ok_or_else(|| EngineError {
                code: ErrorCode::InvalidInput,
                message: "Gene locus evidence requires transcript splicing geometry".to_string(),
                cause_chain: vec![],
            })?;
        let dna = self
            .state
            .sequences
            .get(seq_id)
            .ok_or_else(|| EngineError {
                code: ErrorCode::NotFound,
                message: format!("Sequence '{seq_id}' not found"),
                cause_chain: vec![],
            })?;
        let anchor = self.sequence_genome_anchor_summary(seq_id).ok();
        let (local_start, local_end) = Self::gene_locus_local_span(
            splicing,
            dna.len(),
            request.upstream_bp,
            request.downstream_bp,
        );
        let mut warnings = isoform_evidence.warnings.clone();
        let available_left_bp = splicing.region_start_1based.saturating_sub(1);
        let available_right_bp = dna.len().saturating_sub(splicing.region_end_1based);
        let available_upstream_bp = if splicing.strand == "-" {
            available_right_bp
        } else {
            available_left_bp
        };
        let available_downstream_bp = if splicing.strand == "-" {
            available_left_bp
        } else {
            available_right_bp
        };
        if request.upstream_bp > available_upstream_bp {
            warnings.push(
                "Requested upstream flank was clipped by the loaded sequence boundary.".to_string(),
            );
        }
        if request.downstream_bp > available_downstream_bp {
            warnings.push(
                "Requested downstream flank was clipped by the loaded sequence boundary."
                    .to_string(),
            );
        }
        let (_, codon_markers) = self.gene_locus_transcript_metrics(
            seq_id,
            dna,
            splicing,
            anchor.as_ref(),
            &mut warnings,
        );
        let transcript_metrics = isoform_evidence.transcript_metrics.clone();
        let mut occupancy_groups = self.gene_locus_occupancy_groups(
            dna,
            local_start,
            local_end,
            anchor.as_ref(),
            request,
            &mut warnings,
        )?;
        let motif_tracks =
            self.gene_locus_motif_tracks(seq_id, local_start, local_end, anchor.as_ref(), request)?;
        let mut regulatory_score_tracks = self.gene_locus_regulatory_score_tracks(
            seq_id,
            dna,
            local_start,
            local_end,
            anchor.as_ref(),
            request,
            &motif_tracks,
        )?;
        let scale_bar = Self::gene_locus_scale_bar(
            &request.scale_bar,
            local_end.saturating_sub(local_start).saturating_add(1),
        )?;
        let assay_overlays = Self::gene_locus_assay_overlays(&isoform_evidence);
        let (saved_region_overlays, saved_region_warnings) = self
            .project_genomic_region_sets_for_locus(
                seq_id,
                &request.region_set_ids,
                local_start,
                local_end,
            )?;
        warnings.extend(saved_region_warnings);
        let (conservation_blocks, conservation_sources) = self.gene_locus_conservation_blocks(
            seq_id,
            local_start,
            local_end,
            request,
            &mut warnings,
        )?;
        let mut provenance = isoform_evidence.provenance.clone();
        provenance.extend(conservation_sources);
        let (probe_effect_contrasts, mut probe_effect_overlays, probe_effect_shared_abs_max) = self
            .gene_locus_probe_effect_overlays(
                &isoform_evidence.gene_symbol,
                &isoform_evidence.gene_strand,
                local_start,
                local_end,
                anchor.as_ref(),
                request,
                &mut provenance,
                &mut warnings,
            )?;
        if !request.occupancy_layout.groups.is_empty() {
            provenance.push(GeneIsoformEvidenceProvenanceSource {
                source_kind: "occupancy_layout".to_string(),
                source_id: request
                    .occupancy_layout
                    .groups
                    .iter()
                    .map(|group| group.group_id.as_str())
                    .collect::<Vec<_>>()
                    .join(","),
                schema: Some(GENE_LOCUS_OCCUPANCY_LAYOUT_SCHEMA.to_string()),
                path: None,
                sha256: None,
            });
        }
        for group in &occupancy_groups {
            for lane in &group.lanes {
                provenance.push(GeneIsoformEvidenceProvenanceSource {
                    source_kind: if lane.state == GeneLocusOccupancyLaneState::Available {
                        "projected_occupancy_track"
                    } else {
                        "requested_occupancy_track"
                    }
                    .to_string(),
                    source_id: lane.source_id.clone(),
                    schema: None,
                    path: lane.lane.source_path.clone(),
                    sha256: lane.source_sha256.clone(),
                });
            }
        }
        for track in &motif_tracks {
            provenance.push(GeneIsoformEvidenceProvenanceSource {
                source_kind: "tfbs_motif_matrix".to_string(),
                source_id: track.motif_id.clone(),
                schema: None,
                path: None,
                sha256: None,
            });
        }
        for track in &regulatory_score_tracks {
            provenance.push(GeneIsoformEvidenceProvenanceSource {
                source_kind: match track.provider_kind {
                    GeneLocusRegulatoryScoreProviderKind::JasparPwm => {
                        "predicted_tf_score_jaspar_pwm".to_string()
                    }
                    GeneLocusRegulatoryScoreProviderKind::ExternalModelScores => {
                        "predicted_tf_score_external_model".to_string()
                    }
                    GeneLocusRegulatoryScoreProviderKind::Other => {
                        "predicted_tf_score_other".to_string()
                    }
                },
                source_id: track.provider_id.clone(),
                schema: Some(GENE_LOCUS_EVIDENCE_DISPLAY_SCHEMA.to_string()),
                path: track.source_path.clone(),
                sha256: track.source_sha256.clone(),
            });
        }
        for row in &saved_region_overlays {
            provenance.push(GeneIsoformEvidenceProvenanceSource {
                source_kind: "saved_genomic_region_set".to_string(),
                source_id: row.set_id.clone(),
                schema: Some(gentle_protocol::GENOMIC_REGION_SET_SCHEMA.to_string()),
                path: None,
                sha256: Some(row.set_content_sha256.clone()),
            });
        }
        provenance.sort_by(|left, right| {
            left.source_kind
                .cmp(&right.source_kind)
                .then(left.source_id.cmp(&right.source_id))
                .then(left.path.cmp(&right.path))
        });
        provenance.dedup_by(|left, right| {
            left.source_kind == right.source_kind
                && left.source_id == right.source_id
                && left.path == right.path
        });
        if !request.include_local_source_paths {
            for lane in &mut isoform_evidence.occupancy_lanes {
                lane.source_path = None;
            }
            for source in &mut isoform_evidence.provenance {
                source.path = None;
            }
            for group in &mut occupancy_groups {
                for lane in &mut group.lanes {
                    lane.lane.source_path = None;
                }
            }
            for track in &mut regulatory_score_tracks {
                track.source_path = None;
            }
            for overlay in &mut probe_effect_overlays {
                overlay.source_path = "redacted".to_string();
                for note in &mut overlay.notes {
                    if note.starts_with("Additional effect source:") {
                        *note =
                            "Additional effect source retained; local path redacted.".to_string();
                    }
                }
            }
            for source in &mut provenance {
                source.path = None;
            }
        }
        let (genomic_start, genomic_end) = Self::isoform_evidence_local_range_to_report_1based(
            anchor.as_ref(),
            local_start,
            local_end,
        );
        let (axis_left_local, axis_right_local) = if splicing.strand == "-" {
            (local_end, local_start)
        } else {
            (local_start, local_end)
        };
        let report = GeneLocusEvidenceDisplayReport {
            transcript_presentation: if request.transcript_annotation_sources.is_empty() {
                None
            } else {
                crate::transcript_presentation::load(
                    &request.transcript_annotation_sources,
                    std::path::Path::new("."),
                    &isoform_evidence.assembly,
                    isoform_evidence.chromosome.as_deref().unwrap_or(""),
                    &crate::digest_utils::sha256_hex_bytes(dna.get_forward_string().as_bytes()),
                )
                .map_err(|message| EngineError {
                    code: ErrorCode::InvalidInput,
                    message,
                    cause_chain: vec![],
                })?
            },
            schema: GENE_LOCUS_EVIDENCE_DISPLAY_SCHEMA.to_string(),
            seq_id: seq_id.to_string(),
            sequence_binding: Some(crate::locus_report::sequence_binding(dna, anchor.as_ref())),
            gene_symbol: isoform_evidence.gene_symbol.clone(),
            panel_id: isoform_evidence.panel_id.clone(),
            instruction: GENE_LOCUS_EVIDENCE_DISPLAY_INSTRUCTION.to_string(),
            gene_strand: isoform_evidence.gene_strand.clone(),
            local_axis_direction: if splicing.strand == "-" {
                GeneLocusLocalAxisDirection::DecreasingLeftToRight
            } else {
                GeneLocusLocalAxisDirection::IncreasingLeftToRight
            },
            upstream_bp: request.upstream_bp,
            downstream_bp: request.downstream_bp,
            locus_local_start_1based: local_start,
            locus_local_end_1based: local_end,
            locus_genomic_start_1based: genomic_start,
            locus_genomic_end_1based: genomic_end,
            axis_left_genomic_1based: Self::isoform_evidence_local_position_to_report_1based(
                anchor.as_ref(),
                axis_left_local,
            ),
            axis_right_genomic_1based: Self::isoform_evidence_local_position_to_report_1based(
                anchor.as_ref(),
                axis_right_local,
            ),
            isoform_evidence,
            transcript_metrics,
            codon_markers,
            probe_effect_contrasts,
            probe_effect_overlays,
            probe_effect_shared_abs_max,
            occupancy_groups,
            motif_tracks,
            regulatory_score_tracks,
            scale_bar,
            assay_overlays,
            ensembl_regulation: None,
            saved_region_overlays,
            conservation_blocks,
            provenance,
            warnings,
        };
        crate::transcript_presentation::validate_locus(&report).map_err(|message| EngineError {
            code: ErrorCode::InvalidInput,
            message,
            cause_chain: vec![],
        })?;
        Ok(report)
    }

    fn gene_locus_ensembl_unavailable(
        request: &GeneLocusEnsemblRegulationRequest,
        source: gentle_protocol::EnsemblRegulationSourceDescriptor,
        reason: String,
    ) -> GeneLocusEnsemblRegulationEvidence {
        GeneLocusEnsemblRegulationEvidence {
            schema: GENE_LOCUS_ENSEMBL_REGULATION_EVIDENCE_SCHEMA.to_string(),
            availability: GeneLocusEnsemblRegulationAvailability::Unavailable,
            requested_source_id: request.source_id.clone(),
            source: Some(source),
            unavailable_reason: Some(reason),
            evidence_statement: "Ensembl Regulation annotation was requested but was unavailable; no activity or absence claim is made."
                .to_string(),
            non_claims: vec![
                "Unavailable annotation is not evidence that regulatory regions are absent."
                    .to_string(),
                "No biosample activity, TF occupancy, or causal target relationship was evaluated."
                    .to_string(),
            ],
            provider_link_note: "Provider links open live Ensembl Regulation pages; plotted annotations, when available, remain bound to the recorded release and content digests."
                .to_string(),
            ..Default::default()
        }
    }

    fn gene_locus_local_interval_strand(genomic: Option<char>, anchor: Option<char>) -> String {
        let genomic = genomic.unwrap_or('.');
        let local = if anchor == Some('-') {
            match genomic {
                '+' => '-',
                '-' => '+',
                other => other,
            }
        } else {
            genomic
        };
        local.to_string()
    }

    fn gene_locus_signed_tss_distance(
        genomic_start_1based: usize,
        genomic_end_1based: usize,
        tss_1based: usize,
        gene_strand: &str,
    ) -> i64 {
        let raw = if tss_1based < genomic_start_1based {
            genomic_start_1based.saturating_sub(tss_1based) as i128
        } else if tss_1based > genomic_end_1based {
            -(tss_1based.saturating_sub(genomic_end_1based) as i128)
        } else {
            0
        };
        let transcript_oriented = if gene_strand == "-" { -raw } else { raw };
        transcript_oriented.clamp(i64::MIN as i128, i64::MAX as i128) as i64
    }

    fn gene_locus_validate_expected_digest(
        label: &str,
        expected: Option<&str>,
        observed: &str,
    ) -> Result<(), EngineError> {
        let Some(expected) = expected else {
            return Ok(());
        };
        if !Self::gene_locus_is_sha256_binding(expected) {
            return Err(EngineError {
                code: ErrorCode::InvalidInput,
                message: format!(
                    "Gene-locus Ensembl Regulation {label} lock '{expected}' is not a canonical sha256:<64 hex> binding"
                ),
                cause_chain: vec![],
            });
        }
        if expected != observed {
            return Err(EngineError {
                code: ErrorCode::InvalidInput,
                message: format!(
                    "Gene-locus Ensembl Regulation {label} digest mismatch: expected '{expected}', observed '{observed}'"
                ),
                cause_chain: vec![],
            });
        }
        Ok(())
    }

    fn gene_locus_ensembl_tss_points(
        display: &GeneLocusEvidenceDisplayReport,
        reporter: Option<&PromoterReporterArchitectureComparisonReport>,
        anchor: Option<&SequenceGenomeAnchorSummary>,
    ) -> Vec<(String, usize)> {
        let mut points = reporter
            .into_iter()
            .flat_map(|report| report.tss_classes.iter())
            .map(|row| {
                let genomic = row.representative_tss_genomic_1based.unwrap_or_else(|| {
                    Self::isoform_evidence_local_position_to_report_1based(
                        anchor,
                        row.representative_tss_local_0based.saturating_add(1),
                    )
                });
                (row.class_id.clone(), genomic)
            })
            .collect::<Vec<_>>();
        if points.is_empty()
            && let Some(splicing) = display.isoform_evidence.splicing.as_ref()
        {
            for transcript in &splicing.transcripts {
                let local_tss = if transcript.strand == "-" {
                    transcript.exons.iter().map(|exon| exon.end_1based).max()
                } else {
                    transcript.exons.iter().map(|exon| exon.start_1based).min()
                };
                if let Some(local_tss) = local_tss {
                    points.push((
                        format!("transcript:{}", transcript.transcript_id),
                        Self::isoform_evidence_local_position_to_report_1based(anchor, local_tss),
                    ));
                }
            }
        }
        points.sort();
        points.dedup();
        points
    }

    fn gene_locus_ensembl_regulation_evidence(
        &self,
        seq_id: &str,
        display: &GeneLocusEvidenceDisplayReport,
        reporter: Option<&PromoterReporterArchitectureComparisonReport>,
        request: &GeneLocusEnsemblRegulationRequest,
        include_local_source_paths: bool,
    ) -> Result<GeneLocusEnsemblRegulationEvidence, EngineError> {
        let source = crate::ensembl_regulation::source_descriptor(&request.source_id).map_err(
            |message| EngineError {
                code: ErrorCode::InvalidInput,
                message,
                cause_chain: vec![],
            },
        )?;
        if request.interval_index_path.trim().is_empty() {
            return Err(EngineError {
                code: ErrorCode::InvalidInput,
                message: "Gene-locus Ensembl Regulation evidence requires interval_index_path"
                    .to_string(),
                cause_chain: vec![],
            });
        }
        if !std::path::Path::new(&request.interval_index_path).is_file() {
            let reason = format!(
                "Ensembl Regulation interval index '{}' is not available",
                request.interval_index_path
            );
            return if request.availability_policy
                == GeneLocusEnsemblRegulationAvailabilityPolicy::Required
            {
                Err(EngineError {
                    code: ErrorCode::NotFound,
                    message: reason,
                    cause_chain: vec![],
                })
            } else {
                Ok(Self::gene_locus_ensembl_unavailable(
                    request, source, reason,
                ))
            };
        }
        let index = crate::ensembl_regulation::read_interval_index(&request.interval_index_path)
            .map_err(|message| EngineError {
                code: ErrorCode::InvalidInput,
                message,
                cause_chain: vec![],
            })?;
        if index.source.source_id != request.source_id {
            return Err(EngineError {
                code: ErrorCode::InvalidInput,
                message: format!(
                    "Gene-locus Ensembl Regulation request names source '{}', but index '{}' contains '{}'",
                    request.source_id, request.interval_index_path, index.source.source_id
                ),
                cause_chain: vec![],
            });
        }
        let observed_index_sha256 = format!(
            "sha256:{}",
            crate::digest_utils::sha256_file_hex(std::path::Path::new(
                &request.interval_index_path,
            ))
            .map_err(|error| EngineError {
                code: ErrorCode::Io,
                message: format!(
                    "Could not hash Ensembl Regulation index '{}': {error}",
                    request.interval_index_path
                ),
                cause_chain: vec![],
            })?
        );
        Self::gene_locus_validate_expected_digest(
            "index",
            request.expected_index_sha256.as_deref(),
            &observed_index_sha256,
        )?;
        Self::gene_locus_validate_expected_digest(
            "interval",
            request.expected_intervals_sha256.as_deref(),
            &index.intervals_sha256,
        )?;
        let resolved_intervals_path = match crate::ensembl_regulation::resolve_intervals_path(
            &request.interval_index_path,
            &index,
            request.intervals_path.as_deref(),
        ) {
            Ok(path) => path,
            Err(reason)
                if request.availability_policy
                    == GeneLocusEnsemblRegulationAvailabilityPolicy::RetainUnavailable =>
            {
                return Ok(Self::gene_locus_ensembl_unavailable(
                    request, source, reason,
                ));
            }
            Err(message) => {
                return Err(EngineError {
                    code: ErrorCode::NotFound,
                    message,
                    cause_chain: vec![],
                });
            }
        };
        // Identity failures remain failures even for retain_unavailable: a
        // present but different snapshot must never be presented as absence.
        crate::ensembl_regulation::validate_intervals_identity(&resolved_intervals_path, &index)
            .map_err(|message| EngineError {
                code: ErrorCode::InvalidInput,
                message,
                cause_chain: vec![],
            })?;
        let overlap = self.query_ensembl_regulation_overlaps(
            seq_id,
            &request.interval_index_path,
            Some(resolved_intervals_path.to_string_lossy().as_ref()),
            Some(display.locus_local_start_1based.saturating_sub(1)),
            Some(display.locus_local_end_1based),
            &request.feature_types,
            Some(request.max_rows),
        )?;
        let anchor = self.sequence_genome_anchor_summary(seq_id)?;
        let (query_genomic_start, query_genomic_end) = Self::ensembl_regulation_genomic_query_span(
            &anchor,
            display.locus_local_start_1based.saturating_sub(1),
            display.locus_local_end_1based,
        )?;
        let tss_points = Self::gene_locus_ensembl_tss_points(display, reporter, Some(&anchor));
        let mut rows = Vec::with_capacity(overlap.rows.len());
        for overlap_row in &overlap.rows {
            let interval = &overlap_row.interval;
            let canonical_feature_url =
                crate::ensembl_regulation::feature_page_url(&overlap.source, &interval.feature_id)
                    .map_err(|message| EngineError {
                        code: ErrorCode::InvalidInput,
                        message,
                        cause_chain: vec![],
                    })?;
            let extended_projection = interval
                .extended_start_0based
                .zip(interval.extended_end_0based_exclusive)
                .and_then(|(start, end)| {
                    let mut extended = interval.clone();
                    extended.start_0based = start;
                    extended.end_0based_exclusive = end;
                    Self::project_ensembl_regulation_interval(
                        extended,
                        &anchor,
                        query_genomic_start,
                        query_genomic_end,
                    )
                });
            let extended_clipped = extended_projection
                .as_ref()
                .is_some_and(|projection| projection.clipped);
            let genomic_start = interval.start_0based.saturating_add(1) as usize;
            let genomic_end = interval.end_0based_exclusive as usize;
            let mut tss_distances = tss_points
                .iter()
                .map(|(class_id, tss)| {
                    (
                        class_id.clone(),
                        Self::gene_locus_signed_tss_distance(
                            genomic_start,
                            genomic_end,
                            *tss,
                            &display.gene_strand,
                        ),
                    )
                })
                .collect::<Vec<_>>();
            tss_distances.sort_by(|left, right| {
                left.1
                    .unsigned_abs()
                    .cmp(&right.1.unsigned_abs())
                    .then(left.0.cmp(&right.0))
            });
            let nearest_abs = tss_distances.first().map(|row| row.1.unsigned_abs());
            let nearest_tss_class_ids = nearest_abs
                .map(|distance| {
                    tss_distances
                        .iter()
                        .take_while(|row| row.1.unsigned_abs() == distance)
                        .map(|row| row.0.clone())
                        .collect::<Vec<_>>()
                })
                .unwrap_or_default();
            let signed_distance_to_nearest_tss_bp = tss_distances.first().map(|row| row.1);
            let overlapping_tss_class_ids = tss_distances
                .iter()
                .filter(|row| row.1 == 0)
                .map(|row| row.0.clone())
                .collect::<Vec<_>>();
            let overlapping_reporter_architecture_ids = reporter
                .into_iter()
                .flat_map(|report| report.architectures.iter())
                .filter(|architecture| {
                    architecture.segments.iter().any(|segment| {
                        segment
                            .source_start_0based
                            .zip(segment.source_end_0based_exclusive)
                            .is_some_and(|(start, end)| {
                                start < overlap_row.local_end_0based_exclusive
                                    && overlap_row.local_start_0based < end
                            })
                    })
                })
                .map(|architecture| architecture.architecture_id.clone())
                .collect::<Vec<_>>();
            rows.push(GeneLocusEnsemblRegulationFeatureRow {
                source_id: overlap.source.source_id.clone(),
                provider: overlap.source.provider.clone(),
                annotation_release: overlap.source.annotation_release.clone(),
                annotation_api_version: overlap.source.annotation_api_version.clone(),
                pipeline_version: overlap.source.pipeline_version.clone(),
                assembly_name: overlap.source.assembly_name.clone(),
                assembly_accession: overlap.source.assembly_accession.clone(),
                feature_id: interval.feature_id.clone(),
                feature_type: interval.feature_type.clone(),
                core_genomic_start_1based: genomic_start,
                core_genomic_end_1based: genomic_end,
                displayed_genomic_start_1based: overlap_row
                    .genomic_start_0based
                    .saturating_add(1) as usize,
                displayed_genomic_end_1based: overlap_row.genomic_end_0based_exclusive as usize,
                displayed_local_start_1based: overlap_row.local_start_0based.saturating_add(1),
                displayed_local_end_1based: overlap_row.local_end_0based_exclusive,
                extended_genomic_start_1based: interval
                    .extended_start_0based
                    .map(|value| value.saturating_add(1) as usize),
                extended_genomic_end_1based: interval
                    .extended_end_0based_exclusive
                    .map(|value| value as usize),
                extended_local_start_1based: extended_projection
                    .as_ref()
                    .map(|row| row.local_start_0based.saturating_add(1)),
                extended_local_end_1based: extended_projection
                    .as_ref()
                    .map(|row| row.local_end_0based_exclusive),
                local_strand: Self::gene_locus_local_interval_strand(
                    interval.strand,
                    anchor.strand,
                ),
                genomic_strand: interval.strand.unwrap_or('.').to_string(),
                clipped: overlap_row.clipped || extended_clipped,
                locus_relation: if overlap_row.clipped {
                    "core_clipped_by_displayed_locus".to_string()
                } else if extended_clipped {
                    "extended_span_clipped_by_displayed_locus".to_string()
                } else {
                    "contained_in_displayed_locus".to_string()
                },
                associated_gene_ids: interval.associated_gene_ids.clone(),
                associated_gene_names: interval.associated_gene_names.clone(),
                canonical_feature_url,
                feature_url_template: overlap.source.feature_page_url_template.clone(),
                overlapping_tss_class_ids,
                nearest_tss_class_ids,
                signed_distance_to_nearest_tss_bp,
                absolute_distance_to_nearest_tss_bp: nearest_abs,
                signed_distance_basis: "negative=upstream and positive=downstream in displayed gene 5-prime-to-3-prime orientation; zero=feature contains TSS"
                    .to_string(),
                overlapping_reporter_architecture_ids,
                relationship_statement: "Geometric locus/TSS/reporter overlap only; provider-associated genes are annotations and do not establish biosample activity or causal regulation."
                    .to_string(),
            });
        }
        rows.sort_by(|left, right| {
            left.displayed_local_start_1based
                .cmp(&right.displayed_local_start_1based)
                .then(
                    left.displayed_local_end_1based
                        .cmp(&right.displayed_local_end_1based),
                )
                .then(left.feature_id.cmp(&right.feature_id))
        });
        let portable_path = |path: &str| {
            include_local_source_paths
                .then(|| path.to_string())
                .or_else(|| {
                    std::path::Path::new(path)
                        .file_name()
                        .and_then(|value| value.to_str())
                        .map(str::to_string)
                })
        };
        Ok(GeneLocusEnsemblRegulationEvidence {
            schema: GENE_LOCUS_ENSEMBL_REGULATION_EVIDENCE_SCHEMA.to_string(),
            availability: GeneLocusEnsemblRegulationAvailability::Available,
            requested_source_id: request.source_id.clone(),
            source: Some(overlap.source.clone()),
            source_binding: Some(GeneLocusEnsemblRegulationSourceBinding {
                source: overlap.source,
                overlap_report_id: overlap.report_id,
                index_sha256: overlap.index_sha256,
                intervals_sha256: overlap.intervals_sha256,
                content_identity_verified: overlap.content_identity_verified,
                assembly_match_status: overlap.assembly_match_status,
                interval_index_path: portable_path(&overlap.index_path),
                resolved_intervals_path: portable_path(&overlap.resolved_intervals_path),
                requested_feature_types: overlap.requested_feature_types,
                max_rows: overlap.max_rows,
                matched_feature_count: overlap.matched_feature_count,
                returned_feature_count: overlap.returned_feature_count,
                truncated: overlap.truncated,
            }),
            rows,
            evidence_statement: overlap.evidence_statement,
            non_claims: overlap.non_claims,
            provider_link_note: "Links open the provider's live feature pages; plotted annotation is the pinned local release identified by source and content digests."
                .to_string(),
            ..Default::default()
        })
    }

    fn gene_locus_output_artifact(
        kind: &str,
        path: &str,
    ) -> Result<GeneLocusEvidenceOutputArtifact, EngineError> {
        let metadata = std::fs::metadata(path).map_err(|error| EngineError {
            code: ErrorCode::Io,
            message: format!("Could not inspect generated {kind} artifact '{path}': {error}"),
            cause_chain: vec![],
        })?;
        let sha256 = crate::digest_utils::sha256_file_hex(std::path::Path::new(path))
            .map(|digest| format!("sha256:{digest}"))
            .map_err(|error| EngineError {
                code: ErrorCode::Io,
                message: format!("Could not digest generated {kind} artifact '{path}': {error}"),
                cause_chain: vec![],
            })?;
        Ok(GeneLocusEvidenceOutputArtifact {
            kind: kind.to_string(),
            path: path.to_string(),
            sha256,
            size_bytes: metadata.len().min(usize::MAX as u64) as usize,
        })
    }

    pub(super) fn prepare_gene_locus_evidence(
        &mut self,
        result: &mut OpResult,
        request: &GeneLocusEvidencePreparationRequest,
    ) -> Result<GeneLocusEvidencePreparationReceipt, EngineError> {
        if request.schema != GENE_LOCUS_EVIDENCE_PREPARATION_REQUEST_SCHEMA {
            return Err(EngineError {
                code: ErrorCode::InvalidInput,
                message: format!(
                    "Gene-locus preparation schema '{}' is not '{}'",
                    request.schema, GENE_LOCUS_EVIDENCE_PREPARATION_REQUEST_SCHEMA
                ),
                cause_chain: vec![],
            });
        }
        if request.gene_query.trim().is_empty()
            || request.species.trim().is_empty()
            || request.assembly.trim().is_empty()
        {
            return Err(EngineError {
                code: ErrorCode::InvalidInput,
                message: "Gene-locus preparation requires gene_query, species, and assembly"
                    .to_string(),
                cause_chain: vec![],
            });
        }
        if request.svg_path.trim().is_empty() {
            return Err(EngineError {
                code: ErrorCode::InvalidInput,
                message: "Gene-locus preparation requires svg_path".to_string(),
                cause_chain: vec![],
            });
        }
        if request.reporter_report_path.is_some() && request.reporter_architecture_request.is_none()
        {
            return Err(EngineError {
                code: ErrorCode::InvalidInput,
                message: "reporter_report_path requires reporter_architecture_request".to_string(),
                cause_chain: vec![],
            });
        }
        if request
            .reporter_architecture_request
            .as_ref()
            .is_some_and(|nested| nested.locus_evidence_request.is_some())
        {
            return Err(EngineError {
                code: ErrorCode::InvalidInput,
                message: "The nested reporter architecture request must omit locus_evidence_request; PrepareGeneLocusEvidence binds the normalized request"
                    .to_string(),
                cause_chain: vec![],
            });
        }
        if (request.png_path.is_some() || request.pdf_path.is_some())
            && !(request.png_scale.is_finite() && request.png_scale > 0.0)
        {
            return Err(EngineError {
                code: ErrorCode::InvalidInput,
                message: "Gene-locus preparation png_scale must be positive and finite".to_string(),
                cause_chain: vec![],
            });
        }
        let request_json = serde_json::to_string(request).map_err(|error| EngineError {
            code: ErrorCode::Internal,
            message: format!("Could not serialize gene-locus preparation request: {error}"),
            cause_chain: vec![],
        })?;
        let request_sha256 = crate::digest_utils::sha256_prefixed_str(&request_json);
        let offline_entry_path = request
            .ensembl_entry_path
            .as_deref()
            .map(str::trim)
            .filter(|value| !value.is_empty());
        if request.allow_ensembl_network && offline_entry_path.is_some() {
            return Err(EngineError {
                code: ErrorCode::InvalidInput,
                message: "Gene-locus preparation cannot combine allow_ensembl_network=true with ensembl_entry_path"
                    .to_string(),
                cause_chain: vec![],
            });
        }
        let mut ensembl_entry_source_path = None;
        let mut ensembl_entry_source_sha256 = None;
        let entry = if request.allow_ensembl_network {
            let fetched = Self::fetch_ensembl_gene_entry_from_rest(
                &request.gene_query,
                Some(&request.species),
                Some(&request.assembly),
                request.flank_5prime_bp,
                request.flank_3prime_bp,
                None,
            )?;
            let fetched_id = fetched.entry_id.clone();
            self.upsert_ensembl_gene_entry(fetched)?;
            self.get_ensembl_gene_entry(&fetched_id)?
        } else if let Some(path) = offline_entry_path {
            let bytes = std::fs::read(path).map_err(|error| EngineError {
                code: ErrorCode::Io,
                message: format!("Could not read offline Ensembl gene entry '{path}': {error}"),
                cause_chain: vec![],
            })?;
            let entry = serde_json::from_slice::<EnsemblGeneEntry>(&bytes).map_err(|error| {
                EngineError {
                    code: ErrorCode::InvalidInput,
                    message: format!(
                        "Could not parse offline Ensembl gene entry '{path}': {error}"
                    ),
                    cause_chain: vec![],
                }
            })?;
            if entry.schema != "gentle.ensembl_gene_entry.v1" {
                return Err(EngineError {
                    code: ErrorCode::InvalidInput,
                    message: format!(
                        "Offline Ensembl gene entry '{path}' uses schema '{}'; expected 'gentle.ensembl_gene_entry.v1'",
                        entry.schema
                    ),
                    cause_chain: vec![],
                });
            }
            if entry.sequence.is_empty()
                || entry.sequence_length != entry.sequence.len()
                || entry.entry_id.trim().is_empty()
                || entry.gene_id.trim().is_empty()
            {
                return Err(EngineError {
                    code: ErrorCode::InvalidInput,
                    message: format!(
                        "Offline Ensembl gene entry '{path}' has an empty identity/sequence or inconsistent sequence_length"
                    ),
                    cause_chain: vec![],
                });
            }
            let entry_id = entry.entry_id.clone();
            self.upsert_ensembl_gene_entry(entry)?;
            let resolved = self.get_ensembl_gene_entry(&request.gene_query).map_err(|_| {
                EngineError {
                    code: ErrorCode::InvalidInput,
                    message: format!(
                        "Offline Ensembl gene entry '{path}' ('{entry_id}') does not match gene_query '{}'",
                        request.gene_query
                    ),
                    cause_chain: vec![],
                }
            })?;
            ensembl_entry_source_sha256 = Some(format!(
                "sha256:{}",
                crate::digest_utils::sha256_hex_bytes(&bytes)
            ));
            if request.include_local_source_paths {
                ensembl_entry_source_path = Some(path.to_string());
            }
            resolved
        } else {
            self.get_ensembl_gene_entry(&request.gene_query)
                .map_err(|_| EngineError {
                    code: ErrorCode::NotFound,
                    message: format!(
                        "No stored Ensembl entry matches '{}'; set allow_ensembl_network=true for explicit REST retrieval",
                        request.gene_query
                    ),
                    cause_chain: vec![],
                })?
        };
        if !entry
            .species
            .as_deref()
            .is_some_and(|value| value.eq_ignore_ascii_case(request.species.trim()))
        {
            return Err(EngineError {
                code: ErrorCode::InvalidInput,
                message: format!(
                    "Stored/resolved Ensembl entry '{}' species {:?} does not match requested '{}'",
                    entry.entry_id, entry.species, request.species
                ),
                cause_chain: vec![],
            });
        }
        if !entry
            .assembly_name
            .as_deref()
            .is_some_and(|value| value.eq_ignore_ascii_case(request.assembly.trim()))
        {
            return Err(EngineError {
                code: ErrorCode::InvalidInput,
                message: format!(
                    "Stored/resolved Ensembl entry '{}' assembly {:?} does not match requested '{}'",
                    entry.entry_id, entry.assembly_name, request.assembly
                ),
                cause_chain: vec![],
            });
        }
        if !request.allow_ensembl_network
            && (entry.flank_5prime_bp != request.flank_5prime_bp
                || entry.flank_3prime_bp != request.flank_3prime_bp)
        {
            return Err(EngineError {
                code: ErrorCode::InvalidInput,
                message: format!(
                    "Stored Ensembl entry '{}' has flanks {}/{} bp, not requested {}/{} bp; explicitly retrieve a matching entry with allow_ensembl_network=true",
                    entry.entry_id,
                    entry.flank_5prime_bp,
                    entry.flank_3prime_bp,
                    request.flank_5prime_bp,
                    request.flank_3prime_bp
                ),
                cause_chain: vec![],
            });
        }
        let seq_id = self.import_ensembl_gene_entry_sequence(
            result,
            &entry.entry_id,
            request.output_seq_id.as_deref(),
        )?;
        let mut panel = Self::derive_ensembl_isoform_panel_resource(&entry);
        if let Some(panel_id) = request
            .output_panel_id
            .as_deref()
            .map(str::trim)
            .filter(|value| !value.is_empty())
        {
            panel.panel_id = panel_id.to_string();
            self.upsert_isoform_panel_record(IsoformPanelRecord {
                seq_id: seq_id.clone(),
                panel_id: panel.panel_id.clone(),
                imported_at_unix_ms: Self::now_unix_ms(),
                source_path: format!("ensembl:{}", entry.entry_id),
                strict: false,
                resource: panel.clone(),
            })?;
        }
        let panel_id = panel.panel_id.clone();
        let anchor = self.latest_genome_anchor_for_seq(&seq_id)?;
        if anchor.anchor_verified != Some(true) {
            return Err(EngineError {
                code: ErrorCode::InvalidInput,
                message: format!(
                    "Gene-locus preparation refuses track projection because Ensembl sequence '{}' lacks a verified canonical genome anchor",
                    seq_id
                ),
                cause_chain: vec![],
            });
        }
        let mut imported_tracks = Vec::new();
        let mut local_track_names = BTreeSet::new();
        for source in &request.local_tracks {
            if source.path.trim().is_empty() || source.track_name.trim().is_empty() {
                return Err(EngineError {
                    code: ErrorCode::InvalidInput,
                    message: "Every gene-locus local track requires path and track_name"
                        .to_string(),
                    cause_chain: vec![],
                });
            }
            if source
                .min_score
                .zip(source.max_score)
                .is_some_and(|(min, max)| min > max)
            {
                return Err(EngineError {
                    code: ErrorCode::InvalidInput,
                    message: format!(
                        "Local track '{}' requires min_score <= max_score",
                        source.track_name
                    ),
                    cause_chain: vec![],
                });
            }
            if !local_track_names.insert(source.track_name.trim().to_ascii_lowercase()) {
                return Err(EngineError {
                    code: ErrorCode::InvalidInput,
                    message: format!(
                        "Gene-locus preparation requires unique local track_name values; '{}' is duplicated",
                        source.track_name
                    ),
                    cause_chain: vec![],
                });
            }
            if source
                .source_id
                .as_deref()
                .is_some_and(|value| value.trim().is_empty())
            {
                return Err(EngineError {
                    code: ErrorCode::InvalidInput,
                    message: format!("Local track '{}' has an empty source_id", source.track_name),
                    cause_chain: vec![],
                });
            }
            let source_sha256 =
                crate::digest_utils::sha256_file_hex(std::path::Path::new(&source.path))
                    .map(|digest| format!("sha256:{digest}"))
                    .map_err(|error| EngineError {
                        code: ErrorCode::Io,
                        message: format!("Could not digest local track '{}': {error}", source.path),
                        cause_chain: vec![],
                    })?;
            let source_id = source.source_id.clone().unwrap_or_else(|| {
                let digest = source_sha256
                    .rsplit(':')
                    .next()
                    .unwrap_or(&source_sha256)
                    .chars()
                    .take(12)
                    .collect::<String>();
                format!(
                    "{}@{}",
                    Self::isoform_evidence_id_token(&source.track_name),
                    digest
                )
            });
            let assembly_mismatch = source.assembly.as_deref().is_some_and(|assembly| {
                !Self::gene_locus_assembly_labels_compatible(assembly, &request.assembly)
            });
            let import = if assembly_mismatch {
                result.warnings.push(format!(
                    "Local track '{}' declares assembly '{}' and was retained without projection against '{}'.",
                    source.track_name,
                    source.assembly.as_deref().unwrap_or(""),
                    request.assembly
                ));
                GenomeBedTrackImportReport {
                    track_name: source.track_name.clone(),
                    ..Default::default()
                }
            } else {
                let dna = self
                    .state
                    .sequences
                    .get_mut(&seq_id)
                    .ok_or_else(|| EngineError {
                        code: ErrorCode::NotFound,
                        message: format!("Sequence '{seq_id}' disappeared during preparation"),
                        cause_chain: vec![],
                    })?;
                match source.source_kind {
                    GeneLocusEvidenceTrackSourceKind::Bed => Self::import_genome_bed_track(
                        dna,
                        &anchor,
                        &source.path,
                        Some(&source.track_name),
                        source.min_score,
                        source.max_score,
                        source.clear_existing,
                        None,
                    )?,
                    GeneLocusEvidenceTrackSourceKind::BigWig => Self::import_genome_bigwig_track(
                        dna,
                        &anchor,
                        &source.path,
                        Some(&source.track_name),
                        source.min_score,
                        source.max_score,
                        source.clear_existing,
                        None,
                    )?,
                }
            };
            result.warnings.extend(import.warnings.clone());
            let state = if assembly_mismatch {
                GeneLocusOccupancyLaneState::AssemblyMismatch
            } else if import.imported_features > 0 {
                GeneLocusOccupancyLaneState::Available
            } else {
                GeneLocusOccupancyLaneState::NoCompatibleInterval
            };
            imported_tracks.push(GeneLocusEvidencePreparedTrack {
                source_kind: match source.source_kind {
                    GeneLocusEvidenceTrackSourceKind::Bed => "bed",
                    GeneLocusEvidenceTrackSourceKind::BigWig => "bigwig",
                }
                .to_string(),
                track_name: import.track_name,
                source_id,
                state,
                assembly: source
                    .assembly
                    .clone()
                    .or_else(|| Some(request.assembly.clone())),
                assay: source.assay.clone(),
                mark: source.mark.clone(),
                factor: source.factor.clone(),
                path: request
                    .include_local_source_paths
                    .then(|| source.path.clone()),
                sha256: source_sha256,
                imported_feature_count: import.imported_features,
                skipped_record_count: import.skipped_records,
            });
        }
        if !request.local_tracks.is_empty() && !result.changed_seq_ids.contains(&seq_id) {
            result.changed_seq_ids.push(seq_id.clone());
        }
        let mut occupancy_layout = request.occupancy_layout.clone();
        for group in &mut occupancy_layout.groups {
            for lane in &mut group.lanes {
                let Some(prepared) = imported_tracks
                    .iter()
                    .find(|track| track.track_name.eq_ignore_ascii_case(&lane.track_name))
                else {
                    continue;
                };
                if lane
                    .source_id
                    .as_deref()
                    .is_some_and(|value| value != prepared.source_id)
                    || lane
                        .source_sha256
                        .as_deref()
                        .is_some_and(|value| value != prepared.sha256)
                    || lane
                        .source_assembly
                        .as_deref()
                        .zip(prepared.assembly.as_deref())
                        .is_some_and(|(left, right)| {
                            !Self::gene_locus_assembly_labels_compatible(left, right)
                        })
                    || lane
                        .assay
                        .as_deref()
                        .zip(prepared.assay.as_deref())
                        .is_some_and(|(left, right)| !left.eq_ignore_ascii_case(right))
                    || lane
                        .mark
                        .as_deref()
                        .zip(prepared.mark.as_deref())
                        .is_some_and(|(left, right)| !left.eq_ignore_ascii_case(right))
                    || lane
                        .factor
                        .as_deref()
                        .zip(prepared.factor.as_deref())
                        .is_some_and(|(left, right)| !left.eq_ignore_ascii_case(right))
                {
                    return Err(EngineError {
                        code: ErrorCode::InvalidInput,
                        message: format!(
                            "Occupancy lane '{}' source identity conflicts with the prepared local track",
                            lane.track_name
                        ),
                        cause_chain: vec![],
                    });
                }
                lane.source_id = Some(prepared.source_id.clone());
                lane.source_sha256 = Some(prepared.sha256.clone());
                lane.source_assembly = prepared.assembly.clone();
                lane.source_state = Some(prepared.state);
                if lane.assay.is_none() {
                    lane.assay = prepared.assay.clone();
                }
                if lane.mark.is_none() {
                    lane.mark = prepared.mark.clone();
                }
                if lane.factor.is_none() {
                    lane.factor = prepared.factor.clone();
                }
            }
        }
        let display_request = GeneLocusEvidenceDisplayRequest {
            transcript_annotation_sources: request.transcript_annotation_sources.clone(),
            isoform_evidence: GeneIsoformEvidenceRequest {
                panel_id: panel_id.clone(),
                annotation_release: request.annotation_release.clone(),
                ..Default::default()
            },
            upstream_bp: request.display_upstream_bp,
            downstream_bp: request.display_downstream_bp,
            occupancy_layout,
            regulatory_score_tracks: request.regulatory_score_tracks.clone(),
            scale_bar: request.scale_bar.clone(),
            region_set_ids: request.region_set_ids.clone(),
            include_local_source_paths: request.include_local_source_paths,
            ..Default::default()
        };
        let mut display_report =
            self.build_gene_locus_evidence_display_report(&seq_id, &display_request)?;
        let mut artifacts = Vec::new();
        let mut reporter_report = if let Some(nested) =
            request.reporter_architecture_request.as_ref()
        {
            let mut nested = nested.clone();
            if !nested.seq_id.trim().is_empty() && nested.seq_id != seq_id {
                return Err(EngineError {
                    code: ErrorCode::InvalidInput,
                    message: format!(
                        "Nested reporter architecture seq_id '{}' does not match prepared sequence '{}'",
                        nested.seq_id, seq_id
                    ),
                    cause_chain: vec![],
                });
            }
            nested.seq_id = seq_id.clone();
            if nested
                .gene_label
                .as_deref()
                .is_none_or(|label| label.trim().is_empty())
            {
                nested.gene_label = Some(display_report.gene_symbol.clone());
            }
            nested.include_local_source_paths = request.include_local_source_paths;
            nested.locus_evidence_request = Some(display_request.clone());
            let mut report = self.compare_promoter_reporter_architectures(nested)?;
            report.locus_evidence = Some(display_report.clone());
            report.op_id = Some(result.op_id.clone());
            report.svg_path = Some(if request.include_local_source_paths {
                request.svg_path.clone()
            } else {
                std::path::Path::new(&request.svg_path)
                    .file_name()
                    .and_then(|value| value.to_str())
                    .unwrap_or("redacted.svg")
                    .to_string()
            });
            report.json_path = request.reporter_report_path.as_deref().map(|path| {
                if request.include_local_source_paths {
                    path.to_string()
                } else {
                    std::path::Path::new(path)
                        .file_name()
                        .and_then(|value| value.to_str())
                        .unwrap_or("redacted.json")
                        .to_string()
                }
            });
            Some(report)
        } else {
            None
        };
        if let Some(ensembl_request) = request.ensembl_regulation.as_ref() {
            let evidence = self.gene_locus_ensembl_regulation_evidence(
                &seq_id,
                &display_report,
                reporter_report.as_ref(),
                ensembl_request,
                request.include_local_source_paths,
            )?;
            if let Some(binding) = evidence.source_binding.as_ref() {
                display_report
                    .provenance
                    .push(GeneIsoformEvidenceProvenanceSource {
                        source_kind: "ensembl_regulation_annotation_index".to_string(),
                        source_id: binding.source.source_id.clone(),
                        schema: Some(ENSEMBL_REGULATION_OVERLAP_SCHEMA.to_string()),
                        path: request
                            .include_local_source_paths
                            .then(|| ensembl_request.interval_index_path.clone()),
                        sha256: Some(binding.index_sha256.clone()),
                    });
                display_report
                    .provenance
                    .push(GeneIsoformEvidenceProvenanceSource {
                        source_kind: "ensembl_regulation_annotation_intervals".to_string(),
                        source_id: binding.source.source_id.clone(),
                        schema: Some(GENE_LOCUS_ENSEMBL_REGULATION_EVIDENCE_SCHEMA.to_string()),
                        path: request
                            .include_local_source_paths
                            .then(|| binding.resolved_intervals_path.clone().unwrap_or_default()),
                        sha256: Some(binding.intervals_sha256.clone()),
                    });
            } else if let Some(reason) = evidence.unavailable_reason.as_ref() {
                display_report
                    .warnings
                    .push(format!("Ensembl Regulation evidence unavailable: {reason}"));
            }
            display_report.provenance.sort_by(|left, right| {
                left.source_kind
                    .cmp(&right.source_kind)
                    .then(left.source_id.cmp(&right.source_id))
                    .then(left.path.cmp(&right.path))
            });
            display_report.provenance.dedup_by(|left, right| {
                left.source_kind == right.source_kind
                    && left.source_id == right.source_id
                    && left.path == right.path
                    && left.sha256 == right.sha256
            });
            display_report.warnings.sort();
            display_report.warnings.dedup();
            display_report.ensembl_regulation = Some(evidence);
        }
        if let Some(report) = reporter_report.as_mut() {
            report.locus_evidence = Some(display_report.clone());
        }
        let display_json = serde_json::to_string(&display_report).map_err(|error| EngineError {
            code: ErrorCode::Internal,
            message: format!("Could not serialize gene-locus display report: {error}"),
            cause_chain: vec![],
        })?;
        let display_report_sha256 = crate::digest_utils::sha256_prefixed_str(&display_json);
        if let Some(path) = request.display_report_path.as_deref() {
            self.write_pretty_json_file(&display_report, path, "gene-locus evidence report")?;
            artifacts.push(Self::gene_locus_output_artifact("report_json", path)?);
        }
        if let Some(report) = reporter_report.as_ref()
            && let Some(path) = request.reporter_report_path.as_deref()
        {
            self.write_pretty_json_file(report, path, "promoter-reporter architecture comparison")?;
            artifacts.push(Self::gene_locus_output_artifact(
                "reporter_report_json",
                path,
            )?);
        }
        let rendered = if let Some(report) = reporter_report.as_ref() {
            crate::render_promoter_reporter_architecture::render_promoter_reporter_architecture_with_links(
                report,
            )
        } else {
            gentle_render::render_gene_locus_evidence_with_overlay(&display_report, None)
        };
        std::fs::write(&request.svg_path, &rendered.svg).map_err(|error| EngineError {
            code: ErrorCode::Io,
            message: format!(
                "Could not write gene-locus evidence SVG '{}': {error}",
                request.svg_path
            ),
            cause_chain: vec![],
        })?;
        artifacts.push(Self::gene_locus_output_artifact("svg", &request.svg_path)?);
        let png_options = crate::svg_png::SvgPngRenderOptions {
            scale: request.png_scale,
            drop_dotplot_metadata: false,
        };
        if let Some(path) = request.png_path.as_deref() {
            crate::svg_png::render_svg_file_to_png(
                std::path::Path::new(&request.svg_path),
                std::path::Path::new(path),
                png_options,
            )
            .map_err(|message| EngineError {
                code: ErrorCode::Io,
                message,
                cause_chain: vec![],
            })?;
            artifacts.push(Self::gene_locus_output_artifact("png", path)?);
        }
        if let Some(path) = request.pdf_path.as_deref() {
            let links = rendered
                .uri_links
                .iter()
                .map(|link| crate::svg_pdf::SvgPdfUriLink {
                    x_px: link.x_px,
                    y_px: link.y_px,
                    width_px: link.width_px,
                    height_px: link.height_px,
                    uri: link.uri.clone(),
                })
                .collect::<Vec<_>>();
            crate::svg_pdf::render_svg_file_to_pdf_with_links(
                std::path::Path::new(&request.svg_path),
                std::path::Path::new(path),
                png_options,
                &links,
                &["regulation.ensembl.org"],
            )
            .map_err(|message| EngineError {
                code: ErrorCode::Io,
                message,
                cause_chain: vec![],
            })?;
            artifacts.push(Self::gene_locus_output_artifact("pdf", path)?);
        }
        if !request.include_local_source_paths {
            for artifact in &mut artifacts {
                artifact.path = std::path::Path::new(&artifact.path)
                    .file_name()
                    .and_then(|value| value.to_str())
                    .unwrap_or("redacted")
                    .to_string();
            }
        }
        let sequence_sha256 = self
            .state
            .sequences
            .get(&seq_id)
            .map(|dna| crate::digest_utils::sha256_prefixed_str(&dna.get_forward_string()))
            .unwrap_or_default();
        let genome_anchor = self.sequence_genome_anchor_summary(&seq_id).ok();
        let transcript_ids = entry
            .transcripts
            .iter()
            .map(|transcript| {
                Self::ensembl_versioned_id(&transcript.transcript_id, transcript.transcript_version)
            })
            .collect::<Vec<_>>();
        let reporter_architecture_report_sha256 = reporter_report
            .as_ref()
            .map(|report| serde_json::to_string(report))
            .transpose()
            .map_err(|error| EngineError {
                code: ErrorCode::Internal,
                message: format!(
                    "Could not serialize composed promoter-reporter architecture report: {error}"
                ),
                cause_chain: vec![],
            })?
            .map(|payload| crate::digest_utils::sha256_prefixed_str(&payload));
        let reporter_architecture_ids = reporter_report
            .as_ref()
            .map(|report| {
                report
                    .architectures
                    .iter()
                    .map(|row| row.architecture_id.clone())
                    .collect::<Vec<_>>()
            })
            .unwrap_or_default();
        let mut warnings = result.warnings.clone();
        warnings.extend(display_report.warnings.clone());
        if let Some(report) = reporter_report.as_ref() {
            warnings.extend(report.warnings.clone());
        }
        for track in &display_report.regulatory_score_tracks {
            warnings.extend(track.warnings.clone());
        }
        warnings.sort();
        warnings.dedup();
        let receipt = GeneLocusEvidencePreparationReceipt {
            schema: GENE_LOCUS_EVIDENCE_PREPARATION_RECEIPT_SCHEMA.to_string(),
            request_schema: request.schema.clone(),
            request_sha256,
            gentle_revision: crate::about::GENTLE_GIT_COMMIT.to_string(),
            ensembl_network_used: request.allow_ensembl_network,
            ensembl_entry_source_path,
            ensembl_entry_source_sha256,
            resolved_entry_id: entry.entry_id.clone(),
            resolved_gene_id: entry.gene_id.clone(),
            resolved_gene_version: entry.gene_version,
            resolved_gene_symbol: entry
                .gene_symbol
                .clone()
                .unwrap_or_else(|| entry.gene_id.clone()),
            resolved_species: entry.species.clone().unwrap_or_default(),
            resolved_assembly: entry.assembly_name.clone().unwrap_or_default(),
            sequence_id: seq_id.clone(),
            sequence_sha256,
            panel_id,
            transcript_ids,
            genome_anchor,
            imported_tracks,
            occupancy_layout: display_request.occupancy_layout.clone(),
            regulatory_track_ids: display_report
                .regulatory_score_tracks
                .iter()
                .map(|track| track.track_id.clone())
                .collect(),
            regulatory_provider_bindings: display_report
                .regulatory_score_tracks
                .iter()
                .map(|track| {
                    let provider_kind = match track.provider_kind {
                        GeneLocusRegulatoryScoreProviderKind::JasparPwm => "jaspar_pwm",
                        GeneLocusRegulatoryScoreProviderKind::ExternalModelScores => {
                            "external_model_scores"
                        }
                        GeneLocusRegulatoryScoreProviderKind::Other => "other",
                    };
                    format!("{provider_kind}:{}", track.provider_id)
                })
                .collect(),
            regulatory_source_sha256: display_report
                .regulatory_score_tracks
                .iter()
                .filter_map(|track| track.source_sha256.clone())
                .collect(),
            regulatory_bindings: display_report
                .regulatory_score_tracks
                .iter()
                .map(|track| GeneLocusEvidenceRegulatoryBinding {
                    track_id: track.track_id.clone(),
                    provider_kind: track.provider_kind,
                    provider_id: track.provider_id.clone(),
                    provider_version: track.provider_version.clone(),
                    source_ids: track.source_ids.clone(),
                    score_kind: track.score_kind.clone(),
                    calibration_status: track.calibration_status.clone(),
                    calibration_state: track.calibration_state,
                    calibration_id: track.calibration_id.clone(),
                    calibration_sha256: track.calibration_sha256.clone(),
                    request_sha256: track.request_sha256.clone(),
                    source_sha256: track.source_sha256.clone(),
                    output_sha256: track.output_sha256.clone(),
                })
                .collect(),
            ensembl_regulation: display_report.ensembl_regulation.as_ref().map(|evidence| {
                GeneLocusEvidenceEnsemblRegulationBinding {
                    availability: evidence.availability,
                    requested_source_id: evidence.requested_source_id.clone(),
                    source: evidence.source.clone(),
                    unavailable_reason: evidence.unavailable_reason.clone(),
                    source_binding: evidence.source_binding.clone(),
                }
            }),
            scale_bar: display_report.scale_bar,
            display_report_sha256,
            reporter_architecture_report_sha256,
            reporter_architecture_ids,
            artifacts,
            warnings,
        };
        if let Some(path) = request.receipt_path.as_deref() {
            self.write_pretty_json_file(&receipt, path, "gene-locus preparation receipt")?;
        }
        let reporter_architecture_count = reporter_report
            .as_ref()
            .map(|report| report.architectures.len())
            .unwrap_or_default();
        if let Some(report) = reporter_report.take() {
            result.promoter_reporter_architecture_comparison = Some(Box::new(report));
        }
        result.messages.push(format!(
            "Prepared gene-locus evidence for '{}' as sequence '{}' / panel '{}' with {} local track(s), {} predicted score track(s), {} reporter architecture row(s), and SVG '{}'",
            entry.gene_id,
            seq_id,
            receipt.panel_id,
            receipt.imported_tracks.len(),
            receipt.regulatory_track_ids.len(),
            reporter_architecture_count,
            request.svg_path
        ));
        Ok(receipt)
    }

    pub fn inspect_feature_expert(
        &self,
        seq_id: &str,
        target: &FeatureExpertTarget,
    ) -> Result<FeatureExpertView, EngineError> {
        match target {
            FeatureExpertTarget::TfbsFeature { feature_id } => self
                .build_tfbs_expert_view(seq_id, *feature_id)
                .map(FeatureExpertView::Tfbs),
            FeatureExpertTarget::RestrictionSite {
                cut_pos_1based,
                enzyme,
                recognition_start_1based,
                recognition_end_1based,
            } => self
                .build_restriction_site_expert_view(
                    seq_id,
                    *cut_pos_1based,
                    enzyme.as_deref(),
                    *recognition_start_1based,
                    *recognition_end_1based,
                )
                .map(FeatureExpertView::RestrictionSite),
            FeatureExpertTarget::SplicingFeature { feature_id, scope } => self
                .build_splicing_expert_view(seq_id, *feature_id, *scope)
                .map(FeatureExpertView::Splicing),
            FeatureExpertTarget::IsoformArchitecture { panel_id } => self
                .build_isoform_architecture_expert_view(seq_id, panel_id)
                .map(FeatureExpertView::IsoformArchitecture),
            FeatureExpertTarget::IsoformEvidence { request } => self
                .build_gene_isoform_evidence_report(seq_id, request)
                .map(FeatureExpertView::IsoformEvidence),
            FeatureExpertTarget::GeneLocusEvidence { request } => self
                .build_gene_locus_evidence_display_report(seq_id, request)
                .map(FeatureExpertView::GeneLocusEvidence),
            FeatureExpertTarget::ProteinComparison {
                transcript_id_filter,
                protein_feature_filter,
                external_source,
                external_entry_id,
            } => {
                match (external_source, external_entry_id.as_deref()) {
                    (None, None) => self
                        .build_transcript_protein_expert_view(
                            seq_id,
                            transcript_id_filter.as_deref(),
                            protein_feature_filter,
                        )
                        .map(FeatureExpertView::IsoformArchitecture),
                    (
                        Some(gentle_protocol::ProteinExternalOpinionSource::Ensembl),
                        Some(entry_id),
                    ) => self
                        .build_ensembl_entry_protein_expert_view(
                            seq_id,
                            transcript_id_filter.as_deref(),
                            entry_id,
                            protein_feature_filter,
                        )
                        .map(FeatureExpertView::IsoformArchitecture),
                    (Some(source), Some(_)) => Err(EngineError {
                        code: ErrorCode::InvalidInput,
                        message: format!(
                            "Protein comparison external source '{}' is not implemented yet",
                            source.as_str()
                        ),
                        cause_chain: vec![],}),
                    _ => Err(EngineError {
                        code: ErrorCode::InvalidInput,
                        message:
                            "Protein comparison external_source and external_entry_id must either both be set or both be omitted"
                                .to_string(),
                        cause_chain: vec![],}),
                }
            }
            FeatureExpertTarget::UniprotProjection {
                projection_id,
                protein_feature_filter,
            } => self
                .build_uniprot_projection_expert_view(seq_id, projection_id, protein_feature_filter)
                .map(FeatureExpertView::IsoformArchitecture),
        }
    }

    pub fn render_feature_expert_svg_to_path(
        &self,
        seq_id: &str,
        target: &FeatureExpertTarget,
        path: &str,
    ) -> Result<FeatureExpertView, EngineError> {
        let view = self.inspect_feature_expert(seq_id, target)?;
        let svg = render_feature_expert_svg(&view);
        std::fs::write(path, svg).map_err(|e| EngineError {
            code: ErrorCode::Io,
            message: format!("Could not write feature-expert SVG to '{path}': {e}"),

            cause_chain: vec![],
        })?;
        Ok(view)
    }

    pub fn render_isoform_architecture_svg_to_path(
        &self,
        seq_id: &str,
        panel_id: &str,
        expression_tsv_path: Option<&str>,
        path: &str,
    ) -> Result<IsoformArchitectureExpertView, EngineError> {
        let target = FeatureExpertTarget::IsoformArchitecture {
            panel_id: panel_id.to_string(),
        };
        let mut view = match self.inspect_feature_expert(seq_id, &target)? {
            FeatureExpertView::IsoformArchitecture(isoform) => isoform,
            _ => Err(EngineError {
                code: ErrorCode::Internal,
                message: "Unexpected expert-view payload while rendering isoform architecture SVG"
                    .to_string(),

                cause_chain: vec![],
            })?,
        };
        if let Some(expression_tsv_path) = expression_tsv_path
            .map(str::trim)
            .filter(|value| !value.is_empty())
        {
            view.expression_matrix =
                Some(self.load_isoform_expression_matrix_tsv(expression_tsv_path, &view)?);
        }
        let svg = render_feature_expert_svg(&FeatureExpertView::IsoformArchitecture(view.clone()));
        std::fs::write(path, svg).map_err(|e| EngineError {
            code: ErrorCode::Io,
            message: format!("Could not write isoform architecture SVG to '{path}': {e}"),

            cause_chain: vec![],
        })?;
        Ok(view)
    }
}

#[cfg(test)]
mod gene_locus_matrix_identity_tests {
    use super::*;

    #[test]
    fn tf_query_expansion_preserves_accessions_for_exact_all_and_family_queries() {
        let _guard = crate::tf_motifs::test_registry_lock()
            .lock()
            .unwrap_or_else(|error| error.into_inner());
        crate::tf_motifs::reload_builtin_for_test();
        let ids = ["MA0524.3", "MA0814.3", "MA0815.1"].map(str::to_string);
        assert_eq!(GentleEngine::expand_tf_query_tokens(&ids).unwrap(), ids);
        for query in ["ALL", "TFAP2"] {
            let expanded = GentleEngine::expand_tf_query_tokens(&[query.into()]).unwrap();
            for id in &ids {
                assert!(expanded.contains(id), "{query} lost {id}");
            }
            for id in expanded {
                assert_eq!(
                    GentleEngine::resolve_tf_motif_for_scoring(&id).unwrap().0,
                    id
                );
            }
        }
    }

    #[test]
    fn gene_locus_tfap2c_tracks_keep_distinct_pinned_matrices_and_scores() {
        let _guard = crate::tf_motifs::test_registry_lock()
            .lock()
            .unwrap_or_else(|error| error.into_inner());
        crate::tf_motifs::reload_builtin_for_test();
        // Hand-crafted DNA, not a genomic fixture; the three PFMs are the
        // accession-pinned records in the existing bundled JASPAR registry.
        let dna =
            DNAsequence::from_sequence(&"GCCCCAGGGCATGCCTGAGGCTGCCCTGAGGGCA".repeat(3)).unwrap();
        let mut state = ProjectState::default();
        state.sequences.insert("synthetic".into(), dna.clone());
        let engine = GentleEngine::from_state(state);
        let mut tracks = Vec::new();
        for id in ["MA0524.3", "MA0814.3", "MA0815.1"] {
            let request = GeneLocusRegulatoryScoreTrackRequest {
                track_id: format!("tfap2c_{id}"),
                label: format!("TFAP2C ({id})"),
                source_ids: vec![id.into()],
                score_kind: "llr_bits".into(),
                clip_negative: false,
                ..Default::default()
            };
            let mut result = engine
                .gene_locus_jaspar_regulatory_tracks(
                    "synthetic",
                    &dna,
                    1,
                    dna.len(),
                    None,
                    &request,
                )
                .unwrap();
            assert_eq!(result.len(), 1);
            let track = result.remove(0);
            assert_eq!(track.source_ids, vec![id]);
            assert_eq!(track.provider_version.as_deref(), Some(id));
            assert_eq!(
                track.window_length_bp,
                GentleEngine::resolve_tf_motif_for_scoring(id)
                    .unwrap()
                    .3
                    .len()
            );
            tracks.push(track);
        }
        for left in 0..tracks.len() {
            for right in left + 1..tracks.len() {
                assert_ne!(tracks[left].forward_scores, tracks[right].forward_scores);
                assert_ne!(tracks[left].reverse_scores, tracks[right].reverse_scores);
            }
        }
    }
}

#[cfg(test)]
mod gene_locus_probe_effect_tests {
    use super::*;

    #[test]
    fn signed_tss_distance_is_gene_oriented_on_both_strands() {
        assert_eq!(
            GentleEngine::gene_locus_signed_tss_distance(100, 200, 250, "+"),
            -50,
            "a feature left of a plus-strand TSS is upstream"
        );
        assert_eq!(
            GentleEngine::gene_locus_signed_tss_distance(100, 200, 50, "+"),
            50,
            "a feature right of a plus-strand TSS is downstream"
        );
        assert_eq!(
            GentleEngine::gene_locus_signed_tss_distance(100, 200, 250, "-"),
            50,
            "the same genomic feature is downstream on a minus-strand gene"
        );
        assert_eq!(
            GentleEngine::gene_locus_signed_tss_distance(300, 400, 250, "-"),
            -50,
            "a feature right of a minus-strand TSS is upstream"
        );
        assert_eq!(
            GentleEngine::gene_locus_signed_tss_distance(100, 200, 150, "-"),
            0,
            "a feature containing the TSS has zero distance"
        );
    }

    #[test]
    fn expected_ensembl_regulation_digest_lock_fails_closed() {
        let observed = format!("sha256:{}", "a".repeat(64));
        GentleEngine::gene_locus_validate_expected_digest("index", None, &observed)
            .expect("an omitted optional lock accepts the observed digest");
        GentleEngine::gene_locus_validate_expected_digest("index", Some(&observed), &observed)
            .expect("an exact lock accepts the observed digest");
        let mismatch = format!("sha256:{}", "b".repeat(64));
        let error =
            GentleEngine::gene_locus_validate_expected_digest("index", Some(&mismatch), &observed)
                .expect_err("a replaced index must fail its optional content lock");
        assert_eq!(error.code, ErrorCode::InvalidInput);
        assert!(error.message.contains("digest mismatch"));
        assert!(
            GentleEngine::gene_locus_validate_expected_digest(
                "interval",
                Some("sha256:not-a-digest"),
                &observed,
            )
            .expect_err("malformed locks must not be accepted")
            .message
            .contains("not a canonical")
        );
    }

    #[test]
    fn patz1_fixture_preserves_probe_classes_contrasts_and_minus_strand_order() {
        let fixture = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join(
            "test_files/fixtures/gene_locus_evidence/patz1_probe_effects/patz1_clariom_probe_effects.tsv",
        );
        let request = GeneLocusEvidenceDisplayRequest {
            probe_effect_table_paths: vec![fixture.to_string_lossy().to_string()],
            probe_effect_contrasts: vec!["TAp73alpha-GFP".to_string(), "DNp73beta-GFP".to_string()],
            probe_effect_coordinate_system: Some("GRCh38.p14".to_string()),
            ..Default::default()
        };
        let anchor = SequenceGenomeAnchorSummary {
            seq_id: "patz1_fixture".to_string(),
            genome_id: "GRCh38.p14".to_string(),
            chromosome: "chr22".to_string(),
            start_1based: 31_325_809,
            end_1based: 31_346_263,
            strand: Some('+'),
            anchor_verified: Some(true),
        };
        let mut provenance = Vec::new();
        let mut warnings = Vec::new();
        let (contrasts, overlays, abs_max) = GentleEngine::default()
            .gene_locus_probe_effect_overlays(
                "PATZ1",
                "-",
                1,
                anchor.end_1based - anchor.start_1based + 1,
                Some(&anchor),
                &request,
                &mut provenance,
                &mut warnings,
            )
            .expect("parse committed PATZ1 probe-effect fixture");

        assert_eq!(overlays.len(), 24);
        assert_eq!(
            overlays
                .iter()
                .filter(|row| row.probe_class == GeneLocusProbeClass::Psr)
                .count(),
            17
        );
        assert_eq!(
            overlays
                .iter()
                .filter(|row| row.probe_class == GeneLocusProbeClass::Juc)
                .count(),
            7
        );
        assert_eq!(
            overlays
                .iter()
                .filter_map(|row| row.pm_probe_count)
                .sum::<usize>(),
            130
        );
        assert_eq!(
            contrasts
                .iter()
                .map(|row| row.contrast_id.as_str())
                .collect::<Vec<_>>(),
            vec!["TAp73alpha_minus_GFP", "DNp73beta_minus_GFP"]
        );
        let psr = overlays
            .iter()
            .find(|row| row.feature_id == "PSR2200160978.hg.1")
            .expect("fixture PSR overlay");
        assert_eq!(psr.genomic_start_1based, 31_325_809);
        assert_eq!(psr.coordinate_system, "GRCh38.p14");
        assert_eq!(psr.effects[0].value, -0.6899);
        assert_eq!(psr.effects[1].value, 0.2224);
        let juc = overlays
            .iter()
            .find(|row| row.feature_id == "JUC2200054818.hg.1")
            .expect("fixture JUC overlay");
        assert_eq!(juc.genomic_start_1based, 31_327_309);
        assert_eq!(juc.genomic_end_1based, 31_328_787);
        assert_eq!(juc.junction_start_edge_1based, Some(31_327_309));
        assert_eq!(juc.junction_stop_edge_1based, Some(31_328_787));
        assert!(
            overlays
                .windows(2)
                .all(|rows| rows[0].genomic_end_1based >= rows[1].genomic_end_1based),
            "minus-strand display rows should follow transcript 5' to 3' order"
        );
        assert_eq!(abs_max, Some(0.9475));
        let ta_values = overlays
            .iter()
            .filter_map(|row| {
                row.effects
                    .iter()
                    .find(|effect| effect.contrast_id == "TAp73alpha_minus_GFP")
                    .map(|effect| effect.value)
            })
            .collect::<Vec<_>>();
        let dn_values = overlays
            .iter()
            .filter_map(|row| {
                row.effects
                    .iter()
                    .find(|effect| effect.contrast_id == "DNp73beta_minus_GFP")
                    .map(|effect| effect.value)
            })
            .collect::<Vec<_>>();
        assert_eq!(ta_values.iter().filter(|value| **value < 0.0).count(), 24);
        assert_eq!(dn_values.iter().filter(|value| **value > 0.0).count(), 18);
        assert!((ta_values.iter().sum::<f64>() / 24.0 - -0.5729).abs() < 0.0001);
        assert!((dn_values.iter().sum::<f64>() / 24.0 - 0.1384).abs() < 0.0001);
        assert!(
            provenance
                .iter()
                .any(|row| row.source_kind == "gene_locus_probe_effect_table")
        );
        assert!(
            warnings
                .iter()
                .any(|warning| warning.contains("descriptive visualization inputs"))
        );
    }

    #[test]
    fn patz1_fixture_exposes_abundance_and_differential_clariom_lanes() {
        let fixture = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join(
            "test_files/fixtures/gene_locus_evidence/patz1_probe_effects/patz1_clariom_probe_effects.tsv",
        );
        let request = GeneLocusEvidenceDisplayRequest {
            probe_effect_table_paths: vec![fixture.to_string_lossy().to_string()],
            probe_effect_coordinate_system: Some("GRCh38.p14".to_string()),
            ..Default::default()
        };
        let anchor = SequenceGenomeAnchorSummary {
            seq_id: "patz1_fixture".to_string(),
            genome_id: "GRCh38.p14".to_string(),
            chromosome: "chr22".to_string(),
            start_1based: 31_325_809,
            end_1based: 31_346_263,
            strand: Some('+'),
            anchor_verified: Some(true),
        };
        let (contrasts, overlays, differential_abs_max) = GentleEngine::default()
            .gene_locus_probe_effect_overlays(
                "PATZ1",
                "-",
                1,
                anchor.end_1based - anchor.start_1based + 1,
                Some(&anchor),
                &request,
                &mut Vec::new(),
                &mut Vec::new(),
            )
            .expect("parse both Clariom evidence classes");

        assert_eq!(contrasts.len(), 6);
        assert_eq!(
            contrasts
                .iter()
                .filter(|contrast| contrast.source_column.starts_with("log2_mean_"))
                .count(),
            3
        );
        assert_eq!(
            contrasts
                .iter()
                .filter(|contrast| contrast.source_column.contains("_minus_"))
                .count(),
            3
        );
        let first = overlays
            .iter()
            .find(|overlay| overlay.feature_id == "PSR2200160978.hg.1")
            .expect("first PATZ1 PSR");
        assert_eq!(first.effects.len(), 6);
        assert_eq!(first.effects[0].unit, "log2 mean probe-set activity");
        assert_eq!(first.effects[3].unit, "log2 probe-set activity difference");
        assert_eq!(differential_abs_max, Some(1.4116));
    }

    #[test]
    fn probe_effect_overlay_rejects_coordinate_build_mismatch() {
        let request = GeneLocusEvidenceDisplayRequest {
            probe_effect_table_paths: vec!["not-read-before-anchor-check.tsv".to_string()],
            probe_effect_coordinate_system: Some("GRCh37".to_string()),
            ..Default::default()
        };
        let anchor = SequenceGenomeAnchorSummary {
            seq_id: "patz1_fixture".to_string(),
            genome_id: "GRCh38.p14".to_string(),
            chromosome: "chr22".to_string(),
            start_1based: 31_325_809,
            end_1based: 31_346_263,
            strand: Some('+'),
            anchor_verified: Some(true),
        };
        let error = GentleEngine::default()
            .gene_locus_probe_effect_overlays(
                "PATZ1",
                "-",
                1,
                20_455,
                Some(&anchor),
                &request,
                &mut Vec::new(),
                &mut Vec::new(),
            )
            .expect_err("GRCh37 table must not project onto GRCh38 anchor");
        assert!(error.message.contains("does not match"));
        assert!(error.message.contains("GRCh37"));
        assert!(error.message.contains("GRCh38.p14"));
    }

    #[test]
    fn probe_effect_overlay_clips_intervals_but_requires_complete_junctions() {
        let temp = tempfile::tempdir().expect("temporary probe-effect directory");
        let table = temp.path().join("effects.tsv");
        std::fs::write(
            &table,
            concat!(
                "primary_gene\tprobeset_id\tprobeset_type\tseqname\tstrand\tstart\tstop\tjunction_start_edge\tjunction_stop_edge\tlog2_TA_minus_GFP\n",
                "PATZ1\tPSR_partial\tmain->psr\tchr22\t-\t100\t120\t\t\t-0.5\n",
                "PATZ1\tJUC_partial\tmain->juc\tchr22\t-\t\t\t100\t120\t-0.4\n",
            ),
        )
        .expect("write temporary probe-effect table");
        let request = GeneLocusEvidenceDisplayRequest {
            probe_effect_table_paths: vec![table.to_string_lossy().to_string()],
            probe_effect_coordinate_system: Some("GRCh38".to_string()),
            ..Default::default()
        };
        let anchor = SequenceGenomeAnchorSummary {
            seq_id: "partial_locus".to_string(),
            genome_id: "GRCh38.p14".to_string(),
            chromosome: "chr22".to_string(),
            start_1based: 100,
            end_1based: 200,
            strand: Some('+'),
            anchor_verified: Some(true),
        };
        let mut warnings = Vec::new();
        let (_, overlays, _) = GentleEngine::default()
            .gene_locus_probe_effect_overlays(
                "PATZ1",
                "-",
                10,
                15,
                Some(&anchor),
                &request,
                &mut Vec::new(),
                &mut warnings,
            )
            .expect("project partial probe-effect rows");

        assert_eq!(overlays.len(), 1);
        assert_eq!(overlays[0].feature_id, "PSR_partial");
        assert_eq!(overlays[0].local_start_1based, 10);
        assert_eq!(overlays[0].local_end_1based, 15);
        assert_eq!(overlays[0].mapping_status, "clipped_to_display_locus");
        assert!(
            warnings
                .iter()
                .any(|warning| warning.contains("skipped 1 row"))
        );
    }

    #[test]
    fn isoform_evidence_component_keeps_incompatible_units_separate() {
        let mut component = GeneIsoformEvidenceComponent::default();
        GentleEngine::isoform_evidence_attach_component(
            &mut component,
            "expression_condition_a",
            IsoformEvidenceAssessmentStatus::Observed,
            "expression_measurement",
            Some(8.0),
            Some("normalized_expression"),
            Some("condition_a"),
            "Synthetic normalized expression.",
        );
        GentleEngine::isoform_evidence_attach_component(
            &mut component,
            "rna_reads_condition_a",
            IsoformEvidenceAssessmentStatus::Observed,
            "rna_read_support",
            Some(0.7),
            Some("read_fraction"),
            Some("condition_a"),
            "Synthetic RNA-read fraction.",
        );
        let mut warnings = Vec::new();

        GentleEngine::isoform_evidence_finalize_component(
            "JCT:synthetic",
            "abundance",
            &mut component,
            &mut warnings,
        );

        assert_eq!(component.measurements.len(), 2);
        assert_eq!(component.classification, "incompatible_measurement_units");
        assert_eq!(component.value, None);
        assert_eq!(component.unit, None);
        assert!(warnings.iter().any(|warning| {
            warning.contains("JCT:synthetic")
                && warning.contains("normalized_expression")
                && warning.contains("read_fraction")
        }));
    }

    #[test]
    fn gene_locus_scale_bar_resolves_deterministically_and_rejects_invalid_fixed_values() {
        let hidden = GentleEngine::gene_locus_scale_bar(
            &GeneLocusScaleBarPolicy {
                mode: GeneLocusScaleBarMode::Hidden,
                length_bp: Some(1_000),
            },
            6_000,
        )
        .expect("hidden scale bar");
        assert_eq!(hidden.length_bp, 0);
        assert!(hidden.label.is_empty());

        let automatic = GentleEngine::gene_locus_scale_bar(
            &GeneLocusScaleBarPolicy {
                mode: GeneLocusScaleBarMode::Auto,
                length_bp: None,
            },
            6_000,
        )
        .expect("automatic scale bar");
        assert_eq!(automatic.length_bp, 1_000);
        assert_eq!(automatic.label, "1 kb");

        let fixed = GentleEngine::gene_locus_scale_bar(
            &GeneLocusScaleBarPolicy {
                mode: GeneLocusScaleBarMode::Fixed,
                length_bp: Some(1_000),
            },
            6_000,
        )
        .expect("fixed scale bar");
        assert_eq!(fixed.length_bp, 1_000);
        assert_eq!(fixed.label, "1000 bp");

        for length_bp in [Some(0), Some(6_001), None] {
            let error = GentleEngine::gene_locus_scale_bar(
                &GeneLocusScaleBarPolicy {
                    mode: GeneLocusScaleBarMode::Fixed,
                    length_bp,
                },
                6_000,
            )
            .expect_err("invalid fixed scale bar must fail closed");
            assert_eq!(error.code, ErrorCode::InvalidInput);
        }
    }

    #[test]
    fn regulatory_shared_scales_require_source_identity_or_exact_calibration_binding() {
        let track =
            |track_id: &str, matrix_id: &str, scale_max: f64| GeneLocusRegulatoryScoreTrack {
                track_id: track_id.to_string(),
                provider_kind: GeneLocusRegulatoryScoreProviderKind::JasparPwm,
                provider_id: "local_jaspar_registry".to_string(),
                provider_version: Some(matrix_id.to_string()),
                source_ids: vec![matrix_id.to_string()],
                score_kind: "llr_bits".to_string(),
                score_units: "bits".to_string(),
                score_directionality: "higher_is_stronger_sequence_match".to_string(),
                calibration_state: GeneLocusRegulatoryCalibrationState::MatrixSpecific,
                calibration_status: "matrix_specific".to_string(),
                calibration_statement: Some("same descriptive prose".to_string()),
                scale_mode: GeneLocusRegulatoryScoreScaleMode::SharedGroup,
                scale_group: Some("comparison".to_string()),
                shared_scale_justification: Some("synthetic test".to_string()),
                display_scale_min: 0.0,
                display_scale_max: scale_max,
                ..Default::default()
            };

        let mut different_matrices = vec![
            track("tp73", "MA0861.2", 8.0),
            track("sp1", "MA0079.5", 12.0),
        ];
        let error =
            GentleEngine::gene_locus_apply_regulatory_shared_scales(&mut different_matrices)
                .expect_err("descriptive strings must not authorize cross-matrix scaling");
        assert!(error.message.contains("source identities"));

        let mut same_matrix = vec![
            track("tp73_a", "MA0861.2", 8.0),
            track("tp73_b", "MA0861.2", 12.0),
        ];
        GentleEngine::gene_locus_apply_regulatory_shared_scales(&mut same_matrix)
            .expect("the exact same matrix and score semantics may share a scale");
        assert!(
            same_matrix
                .iter()
                .all(|track| track.display_scale_max == 12.0)
        );

        let calibration_id = "synthetic-cross-matrix-calibration".to_string();
        let calibration_sha256 = format!("sha256:{}", "c".repeat(64));
        for track in &mut different_matrices {
            track.calibration_state = GeneLocusRegulatoryCalibrationState::CrossSourceCalibrated;
            track.calibration_status = "cross_source_calibrated".to_string();
            track.calibration_id = Some(calibration_id.clone());
            track.calibration_sha256 = Some(calibration_sha256.clone());
        }
        GentleEngine::gene_locus_apply_regulatory_shared_scales(&mut different_matrices)
            .expect("one exact typed calibration binding may authorize shared scaling");
        assert!(
            different_matrices
                .iter()
                .all(|track| track.display_scale_max == 12.0)
        );
    }

    #[test]
    fn external_regulatory_scores_require_exact_sequence_and_anchor_binding() {
        let temp = tempfile::tempdir().expect("temporary external-score directory");
        let path = temp.path().join("scores.json");
        let dna = DNAsequence::from_sequence(&"ACGT".repeat(20)).expect("synthetic sequence");
        let anchor = SequenceGenomeAnchorSummary {
            seq_id: "synthetic_locus".to_string(),
            genome_id: "GRCh38".to_string(),
            chromosome: "chr1".to_string(),
            start_1based: 1_000,
            end_1based: 1_079,
            strand: Some('+'),
            anchor_verified: Some(true),
        };
        let mut resource = GeneLocusExternalRegulatoryScoreResource {
            schema: GENE_LOCUS_EXTERNAL_REGULATORY_SCORE_SCHEMA.to_string(),
            track_id: "external_tp73".to_string(),
            label: "Synthetic TP73 model".to_string(),
            model_id: "synthetic-regulatory-model".to_string(),
            model_version: Some("fixture-v1".to_string()),
            factors: vec![GeneLocusRegulatoryFactor {
                factor_id: "TP73".to_string(),
                factor_label: Some("p73".to_string()),
            }],
            input_sequence_id: "synthetic_locus".to_string(),
            input_sequence_sha256: crate::digest_utils::sha256_prefixed_str(
                &dna.get_forward_string(),
            ),
            assembly: "GRCh38".to_string(),
            chromosome: "1".to_string(),
            anchor_start_1based: 1_000,
            anchor_end_1based: 1_079,
            coordinate_convention: "genomic_1based_inclusive".to_string(),
            window_length_bp: 8,
            stride_bp: 10,
            strand_policy: GeneLocusRegulatoryScoreStrandPolicy::Both,
            score_kind: "uncalibrated_model_score".to_string(),
            score_units: "arbitrary_units".to_string(),
            score_directionality: "higher_is_stronger_model_prediction".to_string(),
            calibration_state: GeneLocusRegulatoryCalibrationState::ProviderDeclaredUncalibrated,
            calibration_statement:
                "Uncalibrated synthetic model prediction; not measured binding or affinity."
                    .to_string(),
            track_start_0based: 0,
            forward_scores: vec![0.1, 0.8, 0.3, 0.5],
            reverse_scores: vec![0.2, 0.4, 0.9, 0.1],
            sites: vec![GeneLocusRegulatoryScoreSite {
                site_id: "site-1".to_string(),
                local_start_0based: 10,
                local_end_0based_exclusive: 18,
                genomic_start_1based: 1_010,
                genomic_end_1based: 1_017,
                strand: "-".to_string(),
                score: 0.9,
                ..Default::default()
            }],
            request_schema_sha256: format!("sha256:{}", "a".repeat(64)),
            request_sha256: format!("sha256:{}", "b".repeat(64)),
            provenance: "hand-crafted deterministic test fixture".to_string(),
            ..Default::default()
        };
        resource.score_payload_sha256 =
            GentleEngine::gene_locus_external_score_payload_sha256(&resource)
                .expect("score payload digest");
        std::fs::write(
            &path,
            serde_json::to_vec_pretty(&resource).expect("serialize external scores"),
        )
        .expect("write external scores");
        let request = GeneLocusRegulatoryScoreTrackRequest {
            track_id: "external_tp73".to_string(),
            label: "External TP73".to_string(),
            provider_kind: GeneLocusRegulatoryScoreProviderKind::ExternalModelScores,
            source_path: Some(path.to_string_lossy().to_string()),
            factors: resource.factors.clone(),
            score_kind: resource.score_kind.clone(),
            display_threshold: Some(0.5),
            top_hit_count: 3,
            ..Default::default()
        };

        let track = GentleEngine::default()
            .gene_locus_external_regulatory_track(
                "synthetic_locus",
                &dna,
                1,
                dna.len(),
                Some(&anchor),
                &request,
            )
            .expect("load exactly bound external score track");
        assert_eq!(track.provider_id, "synthetic-regulatory-model");
        assert_eq!(
            track.calibration_state,
            GeneLocusRegulatoryCalibrationState::ProviderDeclaredUncalibrated
        );
        assert_eq!(track.calibration_status, "provider_declared_uncalibrated");
        assert_eq!(track.sites.len(), 1);
        assert_eq!(track.sites[0].strand, "-");
        assert_eq!(track.sites[0].local_strand, "-");
        assert_eq!(track.sites[0].genomic_strand, "-");

        let forward_request = GeneLocusRegulatoryScoreTrackRequest {
            strand_policy: GeneLocusRegulatoryScoreStrandPolicy::ForwardOnly,
            ..request.clone()
        };
        let forward_track = GentleEngine::default()
            .gene_locus_external_regulatory_track(
                "synthetic_locus",
                &dna,
                1,
                dna.len(),
                Some(&anchor),
                &forward_request,
            )
            .expect("filter exactly bound external scores to the forward strand");
        assert!(!forward_track.forward_scores.is_empty());
        assert!(forward_track.reverse_scores.is_empty());
        assert!(forward_track.sites.is_empty());
        assert_eq!(
            forward_track.strand_policy,
            GeneLocusRegulatoryScoreStrandPolicy::ForwardOnly
        );

        let reverse_request = GeneLocusRegulatoryScoreTrackRequest {
            strand_policy: GeneLocusRegulatoryScoreStrandPolicy::ReverseOnly,
            ..request.clone()
        };
        let reverse_track = GentleEngine::default()
            .gene_locus_external_regulatory_track(
                "synthetic_locus",
                &dna,
                1,
                dna.len(),
                Some(&anchor),
                &reverse_request,
            )
            .expect("filter exactly bound external scores to the reverse strand");
        assert!(reverse_track.forward_scores.is_empty());
        assert!(!reverse_track.reverse_scores.is_empty());
        assert_eq!(reverse_track.sites.len(), 1);
        assert_eq!(
            reverse_track.strand_policy,
            GeneLocusRegulatoryScoreStrandPolicy::ReverseOnly
        );

        resource.request_schema_sha256 = "sha256:not-a-digest".to_string();
        std::fs::write(
            &path,
            serde_json::to_vec_pretty(&resource).expect("serialize invalid binding"),
        )
        .expect("write invalid external binding");
        let error = GentleEngine::default()
            .gene_locus_external_regulatory_track(
                "synthetic_locus",
                &dna,
                1,
                dna.len(),
                Some(&anchor),
                &request,
            )
            .expect_err("non-canonical request digest must fail closed");
        assert!(error.message.contains("canonical SHA-256"));

        resource.request_schema_sha256 = format!("sha256:{}", "a".repeat(64));
        resource.input_sequence_sha256 = "sha256:stale".to_string();
        std::fs::write(
            &path,
            serde_json::to_vec_pretty(&resource).expect("serialize stale external scores"),
        )
        .expect("write stale external scores");
        let error = GentleEngine::default()
            .gene_locus_external_regulatory_track(
                "synthetic_locus",
                &dna,
                1,
                dna.len(),
                Some(&anchor),
                &request,
            )
            .expect_err("stale sequence binding must fail closed");
        assert_eq!(error.code, ErrorCode::InvalidInput);
        assert!(error.message.contains("stale or bound to a different"));
    }
}
