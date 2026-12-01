//! UniProt/SWISS-PROT parsing contracts shared by engine/adapters.
//!
//! This module keeps UniProt text ingestion deterministic:
//! - parse complete SWISS-PROT text (`.txt`) into structured records,
//! - preserve raw source text for offline reproducibility,
//! - expose normalized transcript/protein cross-references used by genome mapping.

use serde::{Deserialize, Serialize};
use std::collections::BTreeMap;

/// Parsed UniProt feature location with optional uncertainty flags.
#[derive(Debug, Clone, Serialize, Deserialize, Default)]
#[serde(default)]
pub struct UniprotFeatureInterval {
    pub raw_location: String,
    pub start_aa: Option<usize>,
    pub end_aa: Option<usize>,
    pub start_uncertain: bool,
    pub end_uncertain: bool,
}

/// Parsed UniProt `FT` feature row with qualifiers preserved.
#[derive(Debug, Clone, Serialize, Deserialize, Default)]
#[serde(default)]
pub struct UniprotFeature {
    pub key: String,
    pub interval: UniprotFeatureInterval,
    pub note: Option<String>,
    pub qualifiers: BTreeMap<String, String>,
}

/// Parsed `DR   Ensembl; ...` UniProt cross-reference.
#[derive(Debug, Clone, Serialize, Deserialize, Default)]
#[serde(default)]
pub struct UniprotEnsemblXref {
    pub transcript_id: Option<String>,
    pub protein_id: Option<String>,
    pub gene_id: Option<String>,
    pub isoform_id: Option<String>,
}

/// Parsed `DR   EMBL; ...` / `DR   GenBank; ...` nucleotide cross-reference.
#[derive(Debug, Clone, Serialize, Deserialize, Default)]
#[serde(default)]
pub struct UniprotNucleotideXref {
    pub database: String,
    pub accession: String,
    pub protein_id: Option<String>,
    pub status: Option<String>,
    pub molecule_type: Option<String>,
}

/// One named isoform declared in UniProt's `ALTERNATIVE PRODUCTS` comment.
#[derive(Debug, Clone, Serialize, Deserialize, Default, PartialEq, Eq)]
#[serde(default)]
pub struct UniprotAlternativeProductIsoform {
    pub name: String,
    #[serde(default)]
    pub synonyms: Vec<String>,
    /// The first id is the primary target identity; additional ids are
    /// retained as aliases for matching database cross-references.
    #[serde(default)]
    pub isoform_ids: Vec<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub sequence_status: Option<String>,
}

/// Parsed UniProt `CC   -!- ALTERNATIVE PRODUCTS` inventory.
#[derive(Debug, Clone, Serialize, Deserialize, Default, PartialEq, Eq)]
#[serde(default)]
pub struct UniprotAlternativeProducts {
    #[serde(default)]
    pub events: Vec<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub declared_named_isoform_count: Option<usize>,
    #[serde(default)]
    pub named_isoforms: Vec<UniprotAlternativeProductIsoform>,
    #[serde(default)]
    pub warnings: Vec<String>,
}

/// Canonical parsed UniProt entry persisted in project metadata.
#[derive(Debug, Clone, Serialize, Deserialize, Default)]
#[serde(default)]
pub struct UniprotEntry {
    pub schema: String,
    pub entry_id: String,
    pub accession: String,
    pub primary_id: String,
    pub reviewed: Option<bool>,
    pub protein_name: Option<String>,
    pub organism: Option<String>,
    pub gene_names: Vec<String>,
    pub sequence: String,
    pub sequence_length: usize,
    pub features: Vec<UniprotFeature>,
    pub ensembl_xrefs: Vec<UniprotEnsemblXref>,
    pub nucleotide_xrefs: Vec<UniprotNucleotideXref>,
    #[serde(default)]
    pub alternative_products: UniprotAlternativeProducts,
    pub aliases: Vec<String>,
    pub source: String,
    pub source_query: Option<String>,
    pub imported_at_unix_ms: u128,
    pub raw_swiss_prot_text: String,
}

impl UniprotEntry {
    /// Versioned Ensembl transcript/protein pairs declared as MANE Select.
    /// The retained text also carries these links in older project files.
    pub fn mane_select_pairs(&self) -> impl Iterator<Item = (&str, &str)> + '_ {
        self.raw_swiss_prot_text.lines().filter_map(|line| {
            let mut fields = line.strip_prefix("DR   MANE-Select;")?.split(';').map(str::trim);
            let transcript = fields.next().filter(|value| !value.is_empty())?;
            let protein = fields.next().filter(|value| !value.is_empty())?;
            Some((transcript, protein))
        })
    }
}

/// Summary row for UniProt entry listing.
#[derive(Debug, Clone, Serialize, Deserialize, Default)]
#[serde(default)]
pub struct UniprotEntrySummary {
    pub entry_id: String,
    pub accession: String,
    pub primary_id: String,
    pub sequence_length: usize,
    pub feature_count: usize,
    pub ensembl_xref_count: usize,
    pub nucleotide_xref_count: usize,
    pub imported_at_unix_ms: u128,
    pub source: String,
}

/// Projected amino-acid interval onto genomic coordinates.
#[derive(Debug, Clone, Serialize, Deserialize, Default)]
#[serde(default)]
pub struct UniprotAaGenomicSegment {
    pub aa_start: usize,
    pub aa_end: usize,
    pub genomic_start_1based: usize,
    pub genomic_end_1based: usize,
    pub strand: String,
}

/// One mapped UniProt feature against a transcript/genome projection.
#[derive(Debug, Clone, Serialize, Deserialize, Default)]
#[serde(default)]
pub struct UniprotFeatureProjection {
    pub feature_key: String,
    pub feature_note: Option<String>,
    pub aa_start: usize,
    pub aa_end: usize,
    pub genomic_segments: Vec<UniprotAaGenomicSegment>,
}

/// UniProt-to-transcript projection payload.
#[derive(Debug, Clone, Serialize, Deserialize, Default)]
#[serde(default)]
pub struct UniprotTranscriptProjection {
    pub transcript_id: String,
    pub transcript_feature_id: Option<usize>,
    pub strand: String,
    pub aa_segments: Vec<UniprotAaGenomicSegment>,
    pub feature_projections: Vec<UniprotFeatureProjection>,
    pub warnings: Vec<String>,
}

/// Persisted UniProt projection against one sequence context.
#[derive(Debug, Clone, Serialize, Deserialize, Default)]
#[serde(default)]
pub struct UniprotGenomeProjection {
    pub schema: String,
    pub projection_id: String,
    pub entry_id: String,
    pub seq_id: String,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub source_sequence_sha256: Option<String>,
    pub created_at_unix_ms: u128,
    pub op_id: Option<String>,
    pub run_id: Option<String>,
    pub transcript_id_filter: Option<String>,
    pub transcript_projections: Vec<UniprotTranscriptProjection>,
    pub warnings: Vec<String>,
}

/// Summary row for stored UniProt genome projections.
#[derive(Debug, Clone, Serialize, Deserialize, Default)]
#[serde(default)]
pub struct UniprotGenomeProjectionSummary {
    pub projection_id: String,
    pub entry_id: String,
    pub seq_id: String,
    pub created_at_unix_ms: u128,
    pub op_id: Option<String>,
    pub run_id: Option<String>,
    pub transcript_id_filter: Option<String>,
    pub transcript_projection_count: usize,
}

fn normalize_organism_text(raw: &str) -> String {
    raw.trim().trim_end_matches('.').trim().to_string()
}

fn parse_numbers(raw: &str) -> Vec<usize> {
    let mut out = vec![];
    let mut current = String::new();
    for ch in raw.chars() {
        if ch.is_ascii_digit() {
            current.push(ch);
            continue;
        }
        if !current.is_empty() {
            if let Ok(value) = current.parse::<usize>() {
                out.push(value);
            }
            current.clear();
        }
    }
    if !current.is_empty()
        && let Ok(value) = current.parse::<usize>()
    {
        out.push(value);
    }
    out
}

fn parse_feature_interval(raw_location: &str) -> UniprotFeatureInterval {
    let location = raw_location.trim().to_string();
    let nums = parse_numbers(&location);
    let (start_aa, end_aa) = match nums.as_slice() {
        [] => (None, None),
        [single] => (Some(*single), Some(*single)),
        [first, second, ..] => (Some(*first), Some(*second)),
    };
    let start_uncertain = location.contains('<') || location.contains('?');
    let end_uncertain = location.contains('>') || location.contains('?');
    UniprotFeatureInterval {
        raw_location: location,
        start_aa,
        end_aa,
        start_uncertain,
        end_uncertain,
    }
}

fn parse_ensembl_xref(line: &str) -> Option<UniprotEnsemblXref> {
    if !line.starts_with("DR   Ensembl;") {
        return None;
    }
    let body = line.trim_start_matches("DR   Ensembl;").trim();
    let parts = body
        .split(';')
        .map(|value| value.trim().trim_end_matches('.').to_string())
        .filter(|value| !value.is_empty())
        .collect::<Vec<_>>();
    let transcript_id = parts.first().cloned();
    let protein_id = parts.get(1).cloned();
    let gene_id = parts.get(2).cloned();
    let mut isoform_id: Option<String> = None;
    for token in &parts {
        let Some(open) = token.find('[') else {
            continue;
        };
        let Some(close) = token[open + 1..].find(']') else {
            continue;
        };
        let candidate = token[open + 1..open + 1 + close].trim();
        if !candidate.is_empty() {
            isoform_id = Some(candidate.to_string());
            break;
        }
    }
    Some(UniprotEnsemblXref {
        transcript_id,
        protein_id,
        gene_id,
        isoform_id,
    })
}

fn parse_nucleotide_xref(line: &str) -> Option<UniprotNucleotideXref> {
    let (database, prefix) = if line.starts_with("DR   EMBL;") {
        ("EMBL", "DR   EMBL;")
    } else if line.starts_with("DR   GenBank;") {
        ("GenBank", "DR   GenBank;")
    } else {
        return None;
    };
    let body = line.trim_start_matches(prefix).trim();
    let parts = body
        .split(';')
        .map(|value| value.trim().trim_end_matches('.').to_string())
        .filter(|value| !value.is_empty())
        .collect::<Vec<_>>();
    let accession = parts.first().cloned().unwrap_or_default();
    if accession.is_empty() {
        return None;
    }
    let protein_id = parts
        .get(1)
        .cloned()
        .filter(|value| value != "-" && !value.is_empty());
    let status = parts
        .get(2)
        .cloned()
        .filter(|value| value != "-" && !value.is_empty());
    let molecule_type = parts
        .get(3)
        .cloned()
        .filter(|value| value != "-" && !value.is_empty());
    Some(UniprotNucleotideXref {
        database: database.to_string(),
        accession,
        protein_id,
        status,
        molecule_type,
    })
}

fn strip_wrapped_quotes(raw: &str) -> String {
    let trimmed = raw.trim();
    if trimmed.len() >= 2 && trimmed.starts_with('\"') && trimmed.ends_with('\"') {
        trimmed[1..trimmed.len() - 1].to_string()
    } else {
        trimmed.to_string()
    }
}

/// Parse UniProt's named alternative-product inventory without requiring the
/// rest of the SWISS-PROT record to be re-imported.
///
/// This is public so reports generated from legacy stored entries can recover
/// the inventory from their preserved `raw_swiss_prot_text`.
pub fn parse_alternative_products(text: &str) -> UniprotAlternativeProducts {
    let mut body = String::new();
    let mut in_block = false;
    for line in text.lines() {
        if line.starts_with("CC   -!- ALTERNATIVE PRODUCTS:") {
            in_block = true;
            if let Some((_, remainder)) = line.split_once("ALTERNATIVE PRODUCTS:") {
                body.push_str(remainder.trim());
                body.push(' ');
            }
            continue;
        }
        if !in_block {
            continue;
        }
        if line.starts_with("CC   -!- ") || !line.starts_with("CC   ") {
            break;
        }
        body.push_str(line.get(5..).unwrap_or_default().trim());
        body.push(' ');
    }

    if !in_block {
        return UniprotAlternativeProducts::default();
    }

    let mut result = UniprotAlternativeProducts::default();
    let mut current: Option<UniprotAlternativeProductIsoform> = None;
    let flush = |current: &mut Option<UniprotAlternativeProductIsoform>,
                 result: &mut UniprotAlternativeProducts| {
        if let Some(mut isoform) = current.take() {
            isoform.synonyms.sort();
            isoform.synonyms.dedup();
            let mut seen_isoform_ids = std::collections::BTreeSet::new();
            isoform
                .isoform_ids
                .retain(|isoform_id| seen_isoform_ids.insert(isoform_id.clone()));
            if isoform.name.is_empty() {
                result
                    .warnings
                    .push("UniProt alternative-product row has no Name field.".to_string());
            }
            if isoform.isoform_ids.is_empty() {
                result.warnings.push(format!(
                    "UniProt named isoform '{}' has no IsoId field.",
                    if isoform.name.is_empty() {
                        "<unnamed>"
                    } else {
                        &isoform.name
                    }
                ));
            }
            result.named_isoforms.push(isoform);
        }
    };

    for token in body
        .split(';')
        .map(str::trim)
        .filter(|value| !value.is_empty())
    {
        if let Some(value) = token.strip_prefix("Event=") {
            result.events.extend(
                value
                    .split(',')
                    .map(str::trim)
                    .filter(|value| !value.is_empty())
                    .map(str::to_string),
            );
        } else if let Some(value) = token.strip_prefix("Named isoforms=") {
            result.declared_named_isoform_count = value.trim().parse::<usize>().ok();
            if result.declared_named_isoform_count.is_none() {
                result.warnings.push(format!(
                    "Could not parse UniProt Named isoforms count '{}'.",
                    value.trim()
                ));
            }
        } else if let Some(value) = token.strip_prefix("Name=") {
            flush(&mut current, &mut result);
            current = Some(UniprotAlternativeProductIsoform {
                name: value.trim().to_string(),
                ..UniprotAlternativeProductIsoform::default()
            });
        } else if let Some(value) = token.strip_prefix("Synonyms=") {
            if let Some(isoform) = current.as_mut() {
                isoform.synonyms.extend(
                    value
                        .split(',')
                        .map(str::trim)
                        .filter(|value| !value.is_empty())
                        .map(str::to_string),
                );
            }
        } else if let Some(value) = token.strip_prefix("IsoId=") {
            if let Some(isoform) = current.as_mut() {
                isoform.isoform_ids.extend(
                    value
                        .split(',')
                        .map(str::trim)
                        .filter(|value| !value.is_empty())
                        .map(str::to_string),
                );
            }
        } else if let Some(value) = token.strip_prefix("Sequence=")
            && let Some(isoform) = current.as_mut()
        {
            isoform.sequence_status = Some(value.trim().to_string());
        }
    }
    flush(&mut current, &mut result);
    result.events.sort();
    result.events.dedup();
    result.named_isoforms.sort_by(|left, right| {
        left.isoform_ids
            .first()
            .cmp(&right.isoform_ids.first())
            .then(left.name.cmp(&right.name))
    });
    if let Some(declared) = result.declared_named_isoform_count
        && declared != result.named_isoforms.len()
    {
        result.warnings.push(format!(
            "UniProt declares {declared} named isoform(s), but {} complete Name rows were parsed.",
            result.named_isoforms.len()
        ));
    }
    result
}

#[derive(Debug, Default)]
struct FeatureBuilder {
    key: String,
    raw_location: String,
    qualifiers: BTreeMap<String, String>,
    pending_qualifier: Option<String>,
}

impl FeatureBuilder {
    fn commit_pending(&mut self) {
        if let Some(name) = self.pending_qualifier.take()
            && let Some(value) = self.qualifiers.get_mut(&name)
        {
            *value = strip_wrapped_quotes(value);
        }
    }

    fn into_feature(mut self) -> UniprotFeature {
        self.commit_pending();
        let interval = parse_feature_interval(&self.raw_location);
        let note = self.qualifiers.get("note").cloned();
        UniprotFeature {
            key: self.key,
            interval,
            note,
            qualifiers: self.qualifiers,
        }
    }
}

/// Normalize UniProt record IDs used as project keys.
pub fn normalize_entry_id(raw: &str) -> String {
    let mut out = String::with_capacity(raw.len());
    for ch in raw.trim().chars() {
        if ch.is_ascii_alphanumeric() || matches!(ch, '_' | '-' | '.') {
            out.push(ch.to_ascii_uppercase());
        }
    }
    out
}

/// Parse complete SWISS-PROT text into a structured UniProt entry.
pub fn parse_swiss_prot_text(
    text: &str,
    source: &str,
    source_query: Option<&str>,
    entry_id_override: Option<&str>,
) -> Result<UniprotEntry, String> {
    let alternative_products = parse_alternative_products(text);
    let mut accession: Option<String> = None;
    let mut primary_id: Option<String> = None;
    let mut reviewed: Option<bool> = None;
    let mut protein_name: Option<String> = None;
    let mut organism = String::new();
    let mut gene_names: Vec<String> = vec![];
    let mut sequence = String::new();
    let mut ensembl_xrefs: Vec<UniprotEnsemblXref> = vec![];
    let mut nucleotide_xrefs: Vec<UniprotNucleotideXref> = vec![];
    let mut features: Vec<UniprotFeature> = vec![];
    let mut current_feature: Option<FeatureBuilder> = None;
    let mut in_sequence_block = false;
    let mut saw_terminator = false;

    for line in text.lines() {
        if line.starts_with("//") {
            saw_terminator = true;
            break;
        }
        if line.starts_with("SQ   ") {
            in_sequence_block = true;
            continue;
        }
        if in_sequence_block {
            for ch in line.chars() {
                if ch.is_ascii_alphabetic() {
                    sequence.push(ch.to_ascii_uppercase());
                }
            }
            continue;
        }

        if line.starts_with("ID   ") {
            let body = line.trim_start_matches("ID   ").trim();
            if let Some(token) = body.split_whitespace().next()
                && !token.trim().is_empty()
            {
                primary_id = Some(token.trim().to_string());
            }
            if body.contains("Reviewed;") {
                reviewed = Some(true);
            } else if body.contains("Unreviewed;") {
                reviewed = Some(false);
            }
            continue;
        }
        if line.starts_with("AC   ") {
            if accession.is_none() {
                let body = line.trim_start_matches("AC   ").trim();
                for token in body.split(';') {
                    let trimmed = token.trim();
                    if !trimmed.is_empty() {
                        accession = Some(trimmed.to_string());
                        break;
                    }
                }
            }
            continue;
        }
        if line.starts_with("DE   ") {
            let body = line.trim_start_matches("DE   ").trim();
            if protein_name.is_none()
                && (body.starts_with("RecName: Full=") || body.starts_with("SubName: Full="))
                && let Some((_, value)) = body.split_once('=')
            {
                let candidate = value.trim().trim_end_matches(';').trim().to_string();
                if !candidate.is_empty() {
                    protein_name = Some(candidate);
                }
            }
            continue;
        }
        if line.starts_with("OS   ") {
            let body = line.trim_start_matches("OS   ").trim();
            if !body.is_empty() {
                if !organism.is_empty() {
                    organism.push(' ');
                }
                organism.push_str(body);
            }
            continue;
        }
        if line.starts_with("GN   ") {
            let body = line.trim_start_matches("GN   ").trim();
            for segment in body.split(';') {
                let trimmed = segment.trim();
                if let Some(value) = trimmed.strip_prefix("Name=") {
                    let token = value.trim().trim_end_matches(';').trim();
                    if !token.is_empty() {
                        gene_names.push(token.to_string());
                    }
                } else if let Some(value) = trimmed.strip_prefix("Synonyms=") {
                    for synonym in value.split(',') {
                        let token = synonym.trim().trim_end_matches(';').trim();
                        if !token.is_empty() {
                            gene_names.push(token.to_string());
                        }
                    }
                }
            }
            continue;
        }
        if line.starts_with("DR   Ensembl;") {
            if let Some(xref) = parse_ensembl_xref(line) {
                ensembl_xrefs.push(xref);
            }
            continue;
        }
        if line.starts_with("DR   EMBL;") || line.starts_with("DR   GenBank;") {
            if let Some(xref) = parse_nucleotide_xref(line) {
                nucleotide_xrefs.push(xref);
            }
            continue;
        }
        if line.starts_with("FT   ") {
            let body = line.get(5..).unwrap_or_default();
            let trimmed = body.trim_end();
            let trimmed_start = trimmed.trim_start();
            if trimmed_start.is_empty() {
                continue;
            }
            if let Some(builder) = current_feature.as_mut()
                && let Some(name) = builder.pending_qualifier.clone()
                && !trimmed_start.starts_with('/')
                && let Some(stored) = builder.qualifiers.get_mut(&name)
            {
                if !stored.is_empty() {
                    stored.push(' ');
                }
                stored.push_str(trimmed_start);
                if stored.ends_with('\"') {
                    let cleaned = strip_wrapped_quotes(stored);
                    *stored = cleaned;
                    builder.pending_qualifier = None;
                }
                continue;
            }
            if trimmed_start.starts_with('/') {
                let Some(builder) = current_feature.as_mut() else {
                    continue;
                };
                if let Some((name_raw, value_raw)) = trimmed_start[1..].split_once('=') {
                    let name = name_raw.trim().to_string();
                    if name.is_empty() {
                        continue;
                    }
                    let value = value_raw.trim().to_string();
                    builder.qualifiers.insert(name.clone(), value.clone());
                    let quoted_complete = value.starts_with('\"') && value.ends_with('\"');
                    if value.starts_with('\"') && !quoted_complete {
                        builder.pending_qualifier = Some(name);
                    } else if let Some(stored) = builder.qualifiers.get_mut(&name) {
                        *stored = strip_wrapped_quotes(stored);
                    }
                } else if let Some(name) = builder.pending_qualifier.clone()
                    && let Some(stored) = builder.qualifiers.get_mut(&name)
                {
                    if !stored.is_empty() {
                        stored.push(' ');
                    }
                    stored.push_str(trimmed_start);
                    if stored.ends_with('\"') {
                        let cleaned = strip_wrapped_quotes(stored);
                        *stored = cleaned;
                        builder.pending_qualifier = None;
                    }
                }
                continue;
            }

            if let Some(builder) = current_feature.take() {
                features.push(builder.into_feature());
            }
            let mut parts = trimmed_start.split_whitespace();
            let key = parts.next().unwrap_or_default().trim().to_string();
            let location = parts.collect::<Vec<_>>().join(" ");
            if key.is_empty() || location.trim().is_empty() {
                continue;
            }
            current_feature = Some(FeatureBuilder {
                key,
                raw_location: location.trim().to_string(),
                qualifiers: BTreeMap::new(),
                pending_qualifier: None,
            });
            continue;
        }
    }

    if let Some(builder) = current_feature.take() {
        features.push(builder.into_feature());
    }

    if !saw_terminator {
        return Err("SWISS-PROT text is incomplete: missing terminal '//' line".to_string());
    }
    let accession =
        accession.ok_or_else(|| "SWISS-PROT text is missing AC accession".to_string())?;
    let primary_id = primary_id.ok_or_else(|| "SWISS-PROT text is missing ID line".to_string())?;
    if sequence.is_empty() {
        return Err("SWISS-PROT text is missing sequence payload after SQ".to_string());
    }
    let normalized_organism = normalize_organism_text(&organism);
    let organism = (!normalized_organism.is_empty()).then_some(normalized_organism);

    gene_names.sort();
    gene_names.dedup();

    let chosen_entry_id = entry_id_override
        .and_then(|value| {
            let normalized = normalize_entry_id(value);
            (!normalized.is_empty()).then_some(normalized)
        })
        .or_else(|| {
            let normalized = normalize_entry_id(&accession);
            (!normalized.is_empty()).then_some(normalized)
        })
        .or_else(|| {
            let normalized = normalize_entry_id(&primary_id);
            (!normalized.is_empty()).then_some(normalized)
        })
        .ok_or_else(|| "Could not derive non-empty UniProt entry_id".to_string())?;

    let mut aliases = vec![];
    for raw in [
        chosen_entry_id.as_str(),
        accession.as_str(),
        primary_id.as_str(),
    ] {
        let normalized = normalize_entry_id(raw);
        if !normalized.is_empty() && !aliases.iter().any(|existing| existing == &normalized) {
            aliases.push(normalized);
        }
    }

    Ok(UniprotEntry {
        schema: "gentle.uniprot_entry.v1".to_string(),
        entry_id: chosen_entry_id,
        accession,
        primary_id,
        reviewed,
        protein_name,
        organism,
        gene_names,
        sequence_length: sequence.len(),
        sequence,
        features,
        ensembl_xrefs,
        nucleotide_xrefs,
        alternative_products,
        aliases,
        source: source.to_string(),
        source_query: source_query
            .map(str::trim)
            .filter(|value| !value.is_empty())
            .map(|value| value.to_string()),
        imported_at_unix_ms: 0,
        raw_swiss_prot_text: text.to_string(),
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    const TOY_SWISS: &str = r#"ID   TEST_HUMAN              Reviewed;         12 AA.
AC   PTEST1;
DE   RecName: Full=Toy protein;
GN   Name=TP53;
OS   Homo sapiens (Human).
DR   Ensembl; ENST000001.2; ENSP000001.2; ENSG000001.
FT   DOMAIN          2..6
FT                   /note="DNA-binding"
SQ   SEQUENCE   12 AA;  1200 MW;  0000000000000000 CRC64;
     MEEPQSDPSV EP
//
"#;

    #[test]
    fn parses_swiss_prot_text_minimal() {
        let entry =
            parse_swiss_prot_text(TOY_SWISS, "unit-test", Some("PTEST1"), None).expect("parse");
        assert_eq!(entry.accession, "PTEST1");
        assert_eq!(entry.primary_id, "TEST_HUMAN");
        assert_eq!(entry.sequence, "MEEPQSDPSVEP");
        assert_eq!(entry.sequence_length, 12);
        assert_eq!(entry.features.len(), 1);
        assert_eq!(entry.features[0].key, "DOMAIN");
        assert_eq!(entry.features[0].interval.start_aa, Some(2));
        assert_eq!(entry.features[0].interval.end_aa, Some(6));
        assert_eq!(entry.features[0].note.as_deref(), Some("DNA-binding"));
        assert_eq!(entry.ensembl_xrefs.len(), 1);
        assert_eq!(
            entry.ensembl_xrefs[0].transcript_id.as_deref(),
            Some("ENST000001.2")
        );
        assert!(entry.nucleotide_xrefs.is_empty());
    }

    #[test]
    fn rejects_incomplete_swiss_prot_text() {
        let err = parse_swiss_prot_text(
            "ID   BAD_HUMAN Reviewed;\nAC   P0BAD;\nSQ   SEQUENCE\n",
            "unit-test",
            None,
            None,
        )
        .expect_err("expected parse error");
        assert!(err.contains("missing terminal '//'"));
    }

    #[test]
    fn parses_wrapped_qualifier_without_creating_fake_feature_keys() {
        let swiss = r#"ID   WRAP_HUMAN              Reviewed;         12 AA.
AC   PWRAP1;
DE   RecName: Full=Wrapped evidence toy;
GN   Name=WRAP;
OS   Homo sapiens (Human).
FT   REGION          3..10
FT                   /evidence="ECO:0000269|PubMed:11780489,
FT                   ECO:0000269|PubMed:11780126"
SQ   SEQUENCE   12 AA;  1200 MW;  0000000000000000 CRC64;
     MEEPQSDPSVEP
//
"#;
        let entry = parse_swiss_prot_text(swiss, "unit-test", None, None).expect("parse");
        assert_eq!(entry.features.len(), 1);
        assert_eq!(entry.features[0].key, "REGION");
        let evidence = entry.features[0]
            .qualifiers
            .get("evidence")
            .expect("evidence qualifier");
        assert!(evidence.contains("ECO:0000269|PubMed:11780489"));
        assert!(evidence.contains("ECO:0000269|PubMed:11780126"));
    }

    #[test]
    fn parses_embl_nucleotide_cross_reference() {
        let swiss = r#"ID   EMBL_HUMAN              Reviewed;         12 AA.
AC   PEMBL1;
DE   RecName: Full=EMBL xref toy;
GN   Name=EMBL1;
OS   Homo sapiens (Human).
DR   EMBL; NC_000001; NP_000001.1; -; Genomic_DNA.
SQ   SEQUENCE   12 AA;  1200 MW;  0000000000000000 CRC64;
     MEEPQSDPSVEP
//
"#;
        let entry = parse_swiss_prot_text(swiss, "unit-test", None, None).expect("parse");
        assert_eq!(entry.nucleotide_xrefs.len(), 1);
        let xref = &entry.nucleotide_xrefs[0];
        assert_eq!(xref.database, "EMBL");
        assert_eq!(xref.accession, "NC_000001");
        assert_eq!(xref.protein_id.as_deref(), Some("NP_000001.1"));
        assert_eq!(xref.molecule_type.as_deref(), Some("Genomic_DNA"));
    }

    #[test]
    fn parses_complete_alternative_products_inventory() {
        let swiss = r#"ID   ISO_HUMAN               Reviewed;         12 AA.
AC   PISO1;
DE   RecName: Full=Isoform inventory toy;
GN   Name=ISO1;
OS   Homo sapiens (Human).
CC   -!- ALTERNATIVE PRODUCTS:
CC       Event=Alternative splicing; Named isoforms=2;
CC         Name=1; Synonyms=Long;
CC           IsoId=PISO1-1; Sequence=Displayed;
CC         Name=2; Synonyms=Short, Beta;
CC           IsoId=PISO1-2; Sequence=VSP_000001;
DR   Ensembl; ENST000001.2; ENSP000001.2; ENSG000001. [PISO1-1].
DR   Ensembl; ENST000002.1; ENSP000002.1; ENSG000001. [PISO1-2].
SQ   SEQUENCE   12 AA;  1200 MW;  0000000000000000 CRC64;
     MEEPQSDPSVEP
//
"#;
        let entry = parse_swiss_prot_text(swiss, "unit-test", None, None).expect("parse");
        assert_eq!(
            entry.alternative_products.declared_named_isoform_count,
            Some(2)
        );
        assert!(entry.alternative_products.warnings.is_empty());
        assert_eq!(entry.alternative_products.named_isoforms.len(), 2);
        assert_eq!(
            entry.alternative_products.named_isoforms[0].isoform_ids,
            ["PISO1-1"]
        );
        assert_eq!(
            entry.alternative_products.named_isoforms[1].synonyms,
            ["Beta", "Short"]
        );
        assert_eq!(
            entry.ensembl_xrefs[1].isoform_id.as_deref(),
            Some("PISO1-2")
        );
    }
}
