//! Bounded NCBI Datasets intake and explicit host/code/usage preparation.
//! Local inspection never fetches, writes files or modifies project content.
//! Taxonomy describes identity and genetic codes, not measured codon preference.

use super::*;
use gentle_protocol::taxonomy::*;
use serde::Deserialize;
use std::io::Read;

#[path = "codon_usage.rs"]
mod codon_usage;
#[path = "genscript_codon_usage.rs"]
mod genscript_codon_usage;

const MAX_BYTES: usize = 8 * 1024 * 1024;
const MAX_RECORDS: usize = 1024;
const MAX_TEXT: usize = 4096;
const API: &str = "https://api.ncbi.nlm.nih.gov/datasets/v2/taxonomy/taxon";

fn invalid(message: impl Into<String>) -> EngineError {
    EngineError::invalid_input(message)
}

fn text(value: &str, name: &str) -> Result<(), EngineError> {
    if value.trim().is_empty() || value.len() > MAX_TEXT || value.contains('\0') {
        return Err(invalid(format!(
            "Taxonomy {name} must be nonempty and at most {MAX_TEXT} bytes"
        )));
    }
    Ok(())
}

fn hash(bytes: &[u8]) -> String {
    crate::digest_utils::sha256_prefixed_bytes(bytes)
}

fn verify_hash(bytes: &[u8], expected: Option<&str>) -> Result<String, EngineError> {
    let actual = hash(bytes);
    if let Some(expected) = expected {
        if expected.len() != 71
            || !expected.starts_with("sha256:")
            || !expected[7..]
                .bytes()
                .all(|b| b.is_ascii_digit() || (b'a'..=b'f').contains(&b))
        {
            return Err(invalid(
                "Expected digest must be sha256: followed by 64 lowercase hexadecimal digits",
            ));
        }
        if expected != actual {
            return Err(invalid(
                "Taxonomy/codon-usage input SHA-256 mismatch; do not reuse a stale binding",
            ));
        }
    }
    Ok(actual)
}

fn read_bounded(path: &str, expected: Option<&str>) -> Result<(Vec<u8>, String), EngineError> {
    text(path, "input path")?;
    if !std::fs::metadata(path)
        .map_err(|e| invalid(format!("Could not inspect input file: {e}")))?
        .is_file()
    {
        return Err(invalid("Taxonomy/codon-usage input must be a regular file"));
    }
    let file = std::fs::File::open(path).map_err(|error| {
        invalid(format!(
            "Could not read taxonomy/codon-usage input: {error}"
        ))
    })?;
    if !file
        .metadata()
        .map_err(|e| invalid(e.to_string()))?
        .is_file()
    {
        return Err(invalid("Taxonomy/codon-usage input must be a regular file"));
    }
    let mut bytes = Vec::new();
    file.take((MAX_BYTES + 1) as u64)
        .read_to_end(&mut bytes)
        .map_err(|error| {
            invalid(format!(
                "Could not read taxonomy/codon-usage input: {error}"
            ))
        })?;
    if bytes.len() > MAX_BYTES {
        return Err(invalid(
            "Taxonomy/codon-usage input exceeds the 8 MiB limit; select a bounded snapshot",
        ));
    }
    let digest = verify_hash(&bytes, expected)?;
    Ok((bytes, digest))
}

#[derive(Deserialize)]
struct Name {
    name: String,
}

#[derive(Deserialize)]
struct RankNode {
    id: u32,
    name: String,
}

#[derive(Deserialize)]
struct RawCode {
    #[serde(default)]
    id: u32,
    #[serde(default)]
    name: String,
}

#[derive(Deserialize)]
struct RawTaxon {
    #[serde(alias = "taxId")]
    tax_id: u32,
    #[serde(alias = "currentScientificName")]
    current_scientific_name: Name,
    rank: String,
    #[serde(default, alias = "curatorCommonName")]
    curator_common_name: Option<String>,
    #[serde(default, alias = "secondaryTaxIds")]
    secondary_tax_ids: Vec<u32>,
    #[serde(default)]
    parents: Vec<u32>,
    #[serde(default)]
    classification: BTreeMap<String, RankNode>,
    #[serde(default, alias = "geneticCode")]
    genetic_code: Option<BTreeMap<String, Option<RawCode>>>,
}

fn normalize(value: serde_json::Value) -> Result<TaxonomyRecord, EngineError> {
    let raw: RawTaxon = serde_json::from_value(value)
        .map_err(|error| invalid(format!("Invalid NCBI Datasets taxonomy record: {error}")))?;
    if raw.tax_id == 0
        || raw.parents.contains(&0)
        || raw.secondary_tax_ids.contains(&0)
        || raw.parents.len() > 512
        || raw.secondary_tax_ids.len() > 1024
        || raw.classification.len() > 64
    {
        return Err(invalid(
            "Invalid/oversized NCBI taxonomy identities or lineage",
        ));
    }
    text(&raw.current_scientific_name.name, "scientific name")?;
    text(&raw.rank, "rank")?;
    let common_name = raw
        .curator_common_name
        .filter(|name| !name.trim().is_empty());
    if let Some(common) = &common_name {
        text(common, "common name")?;
    }
    let mut classification = Vec::new();
    for (rank, node) in raw.classification {
        text(&rank, "classification rank")?;
        text(&node.name, "classification name")?;
        if node.id == 0 {
            return Err(invalid("Classification TaxIds must be positive"));
        }
        classification.push(TaxonomyClassification {
            rank,
            tax_id: node.id,
            name: node.name,
        });
    }
    let mut genetic_codes = BTreeMap::new();
    for (name, code) in raw.genetic_code.unwrap_or_default() {
        let Some(code) = code else { continue };
        let compartment = match name.as_str() {
            "primary" => GeneticCodeCompartment::Primary,
            "mitochondrial" => GeneticCodeCompartment::Mitochondrial,
            "plastid" => GeneticCodeCompartment::Plastid,
            "hydrogenosome" => GeneticCodeCompartment::Hydrogenosome,
            _ => continue,
        };
        if code.name.len() > MAX_TEXT {
            return Err(invalid("Genetic-code name too long"));
        }
        if code.id != 0 {
            genetic_codes.insert(
                compartment,
                TaxonomyGeneticCode {
                    id: code.id,
                    name: code.name,
                },
            );
        }
    }
    let mut secondary_tax_ids = raw.secondary_tax_ids;
    secondary_tax_ids.sort_unstable();
    secondary_tax_ids.dedup();
    Ok(TaxonomyRecord {
        tax_id: raw.tax_id,
        scientific_name: raw.current_scientific_name.name,
        rank: raw.rank,
        common_name,
        secondary_tax_ids,
        parent_tax_ids: raw.parents,
        classification,
        genetic_codes,
    })
}

fn resolve_bytes(
    bytes: &[u8],
    query: &str,
    source: TaxonomySource,
) -> Result<TaxonomyReport, EngineError> {
    text(query, "query")?;
    if bytes.len() > MAX_BYTES {
        return Err(invalid("Taxonomy response exceeds 8 MiB"));
    }
    let documents: Vec<serde_json::Value> = serde_json::Deserializer::from_slice(bytes)
        .into_iter()
        .take(MAX_RECORDS + 1)
        .collect::<Result<_, _>>()
        .map_err(|error| invalid(format!("Invalid NCBI taxonomy JSON/JSONL: {error}")))?;
    if documents.is_empty() || documents.len() > MAX_RECORDS {
        return Err(invalid("Empty/oversized taxonomy snapshot"));
    }
    let raw_response = if documents.len() == 1 {
        documents[0].clone()
    } else {
        serde_json::Value::Array(documents.clone())
    };
    let mut records = BTreeMap::new();
    let mut partial = false;
    let mut pending = documents;
    while let Some(document) = pending.pop() {
        if let Some(rows) = document.as_array() {
            if rows.len() > MAX_RECORDS || pending.len() + rows.len() > MAX_RECORDS {
                return Err(invalid("Too many taxonomy records"));
            }
            pending.extend(rows.iter().cloned());
            continue;
        }
        if let Some(rows) = document.get("reports").and_then(|v| v.as_array()) {
            if rows.len() > MAX_RECORDS || pending.len() + rows.len() > MAX_RECORDS {
                return Err(invalid("Too many taxonomy reports"));
            }
            for name in ["next_page_token", "nextPageToken"] {
                partial |= document
                    .get(name)
                    .and_then(|v| v.as_str())
                    .is_some_and(|s| !s.is_empty());
            }
            for name in ["total_count", "totalCount"] {
                if let Some(count) = document.get(name) {
                    let count = count
                        .as_u64()
                        .ok_or_else(|| invalid("Invalid taxonomy total count"))?;
                    if count < rows.len() as u64 {
                        return Err(invalid(
                            "Taxonomy total count is smaller than the supplied report count",
                        ));
                    }
                    partial |= count > rows.len() as u64;
                }
            }
            pending.extend(rows.iter().cloned());
            continue;
        }
        let node = document
            .get("taxonomy")
            .ok_or_else(|| invalid("Expected NCBI Datasets reports or taxonomy JSONL rows"))?;
        let record = normalize(node.clone())?;
        if records.insert(record.tax_id, record).is_some() {
            return Err(invalid(
                "Duplicate primary TaxId in taxonomy snapshot; reconcile source records explicitly",
            ));
        }
        if records.len() > MAX_RECORDS {
            return Err(invalid("Too many taxonomy records"));
        }
    }
    let query = query.trim();
    let numeric = query.bytes().all(|b| b.is_ascii_digit());
    let tax_id = if numeric {
        Some(
            query
                .parse::<u32>()
                .ok()
                .filter(|id| *id > 0)
                .ok_or_else(|| invalid("TaxId must be a positive u32"))?,
        )
    } else {
        None
    };
    let mut primary = false;
    let candidates: Vec<_> = records
        .into_values()
        .filter(|record| {
            if let Some(id) = tax_id {
                primary |= id == record.tax_id;
                id == record.tax_id || record.secondary_tax_ids.contains(&id)
            } else {
                record.scientific_name.eq_ignore_ascii_case(query)
                    || record
                        .common_name
                        .as_ref()
                        .is_some_and(|name| name.eq_ignore_ascii_case(query))
            }
        })
        .collect();
    let status = match candidates.len() {
        0 => {
            if partial {
                TaxonomyMatchStatus::IncompleteSource
            } else {
                TaxonomyMatchStatus::NotFound
            }
        }
        1 if partial && (tax_id.is_none() || !primary) => TaxonomyMatchStatus::IncompleteSource,
        1 => TaxonomyMatchStatus::Resolved,
        _ => TaxonomyMatchStatus::Ambiguous,
    };
    let match_kind = (status == TaxonomyMatchStatus::Resolved).then(|| {
        if tax_id.is_none() {
            "exact_name"
        } else if primary {
            "primary_tax_id"
        } else {
            "secondary_tax_id"
        }
        .into()
    });
    Ok(TaxonomyReport {
        schema: REPORT_SCHEMA.into(), query: query.into(), source, status, match_kind,
        candidates, raw_response,
        warnings: if partial { vec!["Source is paginated/incomplete; name uniqueness and absent TaxIds are not established".into()] } else { vec![] },
        nonclaims: vec![
            "Resolution covers supplied NCBI-shaped records only; not a full taxonomy installation, sequence identification, strain equivalence or source authentication.".into(),
            "Secondary IDs are used only when explicitly declared by the record; absent IDs are not classified as deleted.".into(),
            "Parent TaxIds retain provider order; classification is a named-rank subset, not a reconstructed complete lineage.".into(),
            "Taxonomy and genetic codes do not provide measured codon usage, expression efficiency or experimental approval.".into(),
        ],
    })
}

fn fetch_record(
    tax_id: u32,
    timestamp: Option<u64>,
    fetch: impl FnOnce(&str) -> Result<Vec<u8>, EngineError>,
) -> Result<TaxonomyReport, EngineError> {
    if tax_id == 0 {
        return Err(invalid("NCBI TaxId must be positive"));
    }
    let url = format!("{API}/{tax_id}/dataset_report");
    let bytes = fetch(&url)?;
    resolve_bytes(
        &bytes,
        &tax_id.to_string(),
        TaxonomySource {
            provider: "ncbi_datasets_https".into(),
            location: url,
            snapshot_label: "live response, not a pinned release".into(),
            sha256: hash(&bytes),
            bytes: bytes.len(),
            retrieved_at_unix_ms: timestamp,
        },
    )
}

impl GentleEngine {
    pub fn resolve_ncbi_taxonomy(
        &self,
        request: TaxonomyQuery,
    ) -> Result<TaxonomyReport, EngineError> {
        if request.schema != QUERY_SCHEMA {
            return Err(invalid("Unsupported taxonomy query schema"));
        }
        text(&request.query, "query")?;
        text(&request.snapshot.snapshot_label, "snapshot label")?;
        let (bytes, sha256) = read_bounded(
            &request.snapshot.path,
            request.snapshot.expected_sha256.as_deref(),
        )?;
        let source = TaxonomySource {
            provider: "ncbi_datasets_file".into(),
            location: request.snapshot.path,
            snapshot_label: request.snapshot.snapshot_label,
            sha256,
            bytes: bytes.len(),
            retrieved_at_unix_ms: None,
        };
        resolve_bytes(&bytes, &request.query, source)
    }

    /// Fetch one explicit TaxId only. No package, descendants, cache or project write.
    pub fn fetch_ncbi_taxonomy(&self, tax_id: u32) -> Result<TaxonomyReport, EngineError> {
        if tax_id == 0 {
            return Err(invalid("NCBI TaxId must be positive"));
        }
        let client = reqwest::blocking::Client::builder()
            .timeout(std::time::Duration::from_secs(30))
            .redirect(reqwest::redirect::Policy::none())
            .user_agent("GENtle taxonomy lookup")
            .build()
            .map_err(|e| invalid(format!("Taxonomy HTTP client: {e}")))?;
        let mut report = fetch_record(tax_id, None, |url| {
            let response = client
                .get(url)
                .send()
                .and_then(|r| r.error_for_status())
                .map_err(|e| invalid(format!("NCBI taxonomy request failed: {e}")))?;
            if !response.status().is_success() {
                return Err(invalid(
                    "NCBI taxonomy HTTP response is not successful; redirects are refused",
                ));
            }
            let mut bytes = Vec::new();
            response
                .take((MAX_BYTES + 1) as u64)
                .read_to_end(&mut bytes)
                .map_err(|e| invalid(format!("NCBI taxonomy response failed: {e}")))?;
            Ok(bytes)
        })?;
        report.source.retrieved_at_unix_ms = std::time::SystemTime::now()
            .duration_since(std::time::UNIX_EPOCH)
            .ok()
            .and_then(|d| u64::try_from(d.as_millis()).ok());
        Ok(report)
    }

    pub fn prepare_codon_optimization(
        &self,
        request: CodonOptimizationPreparationRequest,
    ) -> Result<CodonOptimizationPreparation, EngineError> {
        if request.schema != PREPARE_SCHEMA {
            return Err(invalid("Unsupported codon-preparation schema"));
        }
        let host = self.resolve_ncbi_taxonomy(request.host)?;
        let mut report = CodonOptimizationPreparation {
            schema: PREPARATION_SCHEMA.into(), host, compartment: request.compartment,
            status: "needs_host_resolution".into(), genetic_code: None,
            local_genetic_code_asset_sha256: hash(include_bytes!("../../../assets/codon_tables.json")),
            elongation_mapping: vec![], elongation_mapping_sha256: None, usage: None, missing_inputs: vec![],
            optimization_performed: false, optimizer_available: false,
            nonclaims: vec![
                "Input preparation only: no DNA is generated or recoded, no existing designer is invoked, and no sequence or project content changes.".into(),
                "The expression host is explicit and may differ from the source organism; no species, strain, cell-line or organelle fallback is inferred.".into(),
                "The bundled preferred-codon catalog is not quantitative usage evidence. No CAI/tAI, expression gain, folding, initiation, recoding-exception or laboratory claim is made.".into(),
                "inputs_prepared means taxonomy/code/usage inputs are consistent, not that a codon optimiser is implemented or a design is approved.".into(),
            ],
        };
        if report.host.status != TaxonomyMatchStatus::Resolved {
            report
                .missing_inputs
                .push("unambiguous_host_taxonomy".into());
            return Ok(report);
        }
        let host = &report.host.candidates[0];
        let Some(code) = host.genetic_codes.get(&request.compartment).cloned() else {
            report.status = "genetic_code_unavailable".into();
            report
                .missing_inputs
                .push("genetic_code_for_explicit_compartment".into());
            return Ok(report);
        };
        report.genetic_code = Some(code.clone());
        if !crate::AMINO_ACIDS
            .codon_tables
            .contains_key(&(code.id as usize))
        {
            report.status = "genetic_code_unsupported".into();
            report
                .missing_inputs
                .push("local_genetic_code_mapping".into());
            return Ok(report);
        }
        for a in b"ACGT" {
            for b in b"ACGT" {
                for c in b"ACGT" {
                    let codon = [*a, *b, *c];
                    let residue = crate::AMINO_ACIDS.codon2aa(codon, Some(code.id as usize));
                    if residue == crate::amino_acids::UNKNOWN_CODON {
                        return Err(invalid(
                            "Local genetic-code mapping contains an unknown codon",
                        ));
                    }
                    report.elongation_mapping.push(HostCodon {
                        codon: String::from_utf8(codon.to_vec()).unwrap(),
                        residue: if residue == crate::amino_acids::STOP_CODON {
                            "*".into()
                        } else {
                            residue.to_string()
                        },
                    });
                }
            }
        }
        report.elongation_mapping_sha256 = Some(hash(
            &serde_json::to_vec(&report.elongation_mapping).map_err(|e| invalid(e.to_string()))?,
        ));
        let Some(input) = request.usage_profile else {
            report.status = "needs_usage_profile".into();
            report
                .missing_inputs
                .push("host_and_compartment_specific_codon_counts".into());
            return Ok(report);
        };
        let (bytes, profile_sha256) = read_bounded(&input.path, Some(&input.expected_sha256))?;
        let profile: CodonUsageProfile = match input.format {
            CodonUsageInputFormat::ProfileJson => serde_json::from_slice(&bytes)
                .map_err(|e| invalid(format!("Invalid codon-usage profile: {e}")))?,
            CodonUsageInputFormat::GenScriptHtml { snapshot_label } => {
                genscript_codon_usage::profile(
                    &bytes,
                    snapshot_label,
                    host,
                    request.compartment,
                    &code,
                    &report.elongation_mapping,
                )?
            }
        };
        if profile.schema != USAGE_SCHEMA
            || profile.tax_id != host.tax_id
            || profile.compartment != request.compartment
            || profile.genetic_code_id != code.id
        {
            return Err(invalid(
                "Codon-usage schema, primary TaxId, compartment or genetic code does not match the resolved host; no ancestor/strain fallback is allowed",
            ));
        }
        text(&profile.source, "usage source")?;
        text(&profile.version, "usage version")?;
        text(&profile.derivation, "usage derivation")?;
        if profile.counts.len() != 64
            || report
                .elongation_mapping
                .iter()
                .any(|c| !profile.counts.contains_key(&c.codon))
        {
            return Err(invalid(
                "Codon-usage counts must contain all 64 distinct uppercase A/C/G/T triplets, including stops",
            ));
        }
        let mut total_codons = 0u64;
        let mut residues = BTreeMap::<String, u64>::new();
        let mut unobserved_codons = Vec::new();
        for codon in &report.elongation_mapping {
            let count = profile.counts[&codon.codon];
            total_codons = total_codons
                .checked_add(count)
                .ok_or_else(|| invalid("Codon counts overflow u64"))?;
            let sum = residues.entry(codon.residue.clone()).or_default();
            *sum = sum
                .checked_add(count)
                .ok_or_else(|| invalid("Codon-family counts overflow u64"))?;
            if count == 0 {
                unobserved_codons.push(codon.codon.clone());
            }
        }
        let unobserved_residues: Vec<_> = residues
            .into_iter()
            .filter(|(r, n)| r != "*" && *n == 0)
            .map(|(r, _)| r)
            .collect();
        report.status = if unobserved_residues.is_empty() {
            "inputs_prepared"
        } else {
            "usage_profile_incomplete"
        }
        .into();
        if !unobserved_residues.is_empty() {
            report
                .missing_inputs
                .push("observed_counts_for_each_sense_codon_family".into());
        }
        report.usage = Some(CodonUsageAssessment {
            profile_sha256,
            profile,
            total_codons,
            unobserved_codons,
            unobserved_residues,
        });
        Ok(report)
    }
}

#[cfg(test)]
#[path = "taxonomy_tests.rs"]
mod tests;
