//! Project-independent inspection of local EPDnew Human 006 reference tables.

use super::epd::{parse_epd_bed, text_file};
use super::{EngineError, ErrorCode, GentleEngine, sha256_prefixed_str};
use gentle_protocol::promoter_references::*;
use std::collections::{BTreeMap, BTreeSet};

#[path = "promoter_locus.rs"]
mod locus;

const SOURCE_URL: &str = "https://epd.expasy.org/ftp/epdnew/H_sapiens/006/";
// Published module size, not the number of direct Ensembl mappings (see P0).
const HUMAN_006_PROMOTERS: usize = 29_598;

fn invalid(message: impl Into<String>) -> EngineError {
    EngineError::new(ErrorCode::InvalidInput, message)
}

fn valid_key(value: &str) -> bool {
    !value.is_empty() && value.len() <= 256 && value.bytes().all(|b| b.is_ascii_graphic())
}

fn gene_id(value: &str) -> bool {
    value
        .strip_prefix("ENSG")
        .is_some_and(|id| id.len() == 11 && id.bytes().all(|b| b.is_ascii_digit()))
}

fn validate_request(request: &PromoterReferenceRequest) -> Result<(), EngineError> {
    if let Some(locus) = &request.locus
        && [
            &locus.seq_id,
            &locus.gene_query,
            &locus.prepared_manifest_path,
        ]
        .iter()
        .any(|value| value.trim().is_empty() || value.trim() != value.as_str())
    {
        return Err(invalid(
            "Expected an explicit sequence ID, gene query and local preparation manifest without surrounding whitespace",
        ));
    }
    let source = &request.source;
    if source.module != "H_sapiens"
        || source.release != "006"
        || source.taxon_id != 9606
        || source.assembly != "hg38"
    {
        return Err(invalid(
            "Expected EPDnew H_sapiens release 006, taxon 9606, assembly hg38",
        ));
    }
    match &request.query {
        PromoterReferenceQuery::EnsemblGeneId(id) if !gene_id(id) => Err(invalid(
            "Expected an unversioned ENSG ID with eleven digits",
        )),
        PromoterReferenceQuery::GeneSymbol(key) | PromoterReferenceQuery::PromoterId(key)
            if !valid_key(key) =>
        {
            Err(invalid(
                "Expected a non-empty exact EPD key without whitespace",
            ))
        }
        _ => Ok(()),
    }
}

// Hash precisely the bytes decoded by the bounded reader, before splitting lines.
fn read_source(
    role: &str,
    file: Option<&PromoterReferenceFile>,
) -> Result<(ReferenceFileEvidence, Option<String>), EngineError> {
    let unavailable = |status| {
        (
            ReferenceFileEvidence {
                status,
                sha256: None,
                rows: None,
            },
            None,
        )
    };
    let Some(file) = file else {
        return Ok(unavailable(ReferenceFileStatus::NotSupplied));
    };
    if file.path.trim().is_empty() {
        return Err(invalid(format!("Missing EPD {role} file path")));
    }
    let Some(text) = text_file(&file.path)? else {
        return Ok(unavailable(ReferenceFileStatus::Missing));
    };
    let sha256 = sha256_prefixed_str(&text);
    if file
        .expected_sha256
        .as_ref()
        .is_some_and(|expected| *expected != sha256)
    {
        return Err(invalid(format!("EPD {role} SHA-256 mismatch")));
    }
    let rows = text.lines().count();
    if file.expected_rows.is_some_and(|expected| expected != rows) {
        return Err(invalid(format!("EPD {role} row count mismatch")));
    }
    if !(1..=100_000).contains(&rows) || text.contains(['\u{feff}', '\0']) {
        return Err(invalid(format!(
            "Invalid EPD {role}: expected 1..100000 rows without BOM or NUL"
        )));
    }
    let status = if file.expected_sha256.is_some() && file.expected_rows.is_some() {
        ReferenceFileStatus::Verified
    } else {
        ReferenceFileStatus::Unpinned
    };
    Ok((
        ReferenceFileEvidence {
            status,
            sha256: Some(sha256),
            rows: Some(rows),
        },
        Some(text),
    ))
}

// Unlike the legacy TATA reader, this release has exactly eight columns and no header.
fn validate_human_bed(text: &str) -> Result<(), EngineError> {
    for (i, line) in text.lines().enumerate() {
        let fields: Vec<_> = line.split_whitespace().take(9).collect();
        if fields.len() != 8
            || fields[4] != "900"
            || !valid_key(fields[3])
            || !fields[0].strip_prefix("chr").is_some_and(|c| {
                matches!(c, "X" | "Y")
                    || c.parse::<u8>()
                        .is_ok_and(|n| (1..=22).contains(&n) && n.to_string() == c)
            })
        {
            return Err(invalid(format!(
                "Invalid EPDnew Human 006 BED row {}",
                i + 1
            )));
        }
    }
    Ok(())
}

#[derive(Clone, Copy)]
enum MappingKind {
    Symbol,
    Ensembl,
}

#[derive(Default)]
struct Mapping<'a> {
    values: BTreeMap<&'a str, BTreeSet<&'a str>>,
    coverage: Option<PromoterMappingCoverage>,
}

impl<'a> Mapping<'a> {
    fn parse(
        text: Option<&'a str>,
        kind: MappingKind,
        bed_ids: &BTreeSet<&str>,
    ) -> Result<Self, EngineError> {
        let Some(text) = text else {
            return Ok(Self::default());
        };
        let mut values = BTreeMap::<_, BTreeSet<_>>::new();
        let mut repeated_pairs = 0;
        for (i, line) in text.lines().enumerate() {
            let mut fields = line.split('\t');
            let id = fields.next().unwrap_or_default();
            let value = fields.next().unwrap_or_default();
            let valid = match kind {
                // A third, possibly empty, description is not part of the key.
                MappingKind::Symbol => valid_key(value) && fields.next().is_some(),
                MappingKind::Ensembl => gene_id(value),
            };
            if !valid || !valid_key(id) || fields.next().is_some() {
                return Err(invalid(format!("Invalid EPD mapping row {}", i + 1)));
            }
            let entries = values.entry(id).or_default();
            if !entries.insert(value) {
                repeated_pairs += 1;
            }
            if matches!(kind, MappingKind::Symbol) && entries.len() > 1 {
                return Err(invalid(format!("Conflicting EPD symbols for {id}")));
            }
        }
        let orphan_ids = values.keys().filter(|id| !bed_ids.contains(**id)).count();
        let coverage = PromoterMappingCoverage {
            missing_bed_ids: bed_ids.len() - (values.len() - orphan_ids),
            orphan_ids,
            repeated_pairs,
            multi_value_ids: values.values().filter(|v| v.len() > 1).count(),
        };
        Ok(Self {
            values,
            coverage: Some(coverage),
        })
    }

    fn contains(&self, id: &str, value: &str) -> bool {
        self.values
            .get(id)
            .is_some_and(|entries| entries.contains(value))
    }
}

fn erratum(id: &str) -> Option<String> {
    matches!(id, "FAM182B_1" | "SEPT8_1" | "TXNIP_2")
        .then(|| format!("{SOURCE_URL}errata/{id}.err"))
}

impl GentleEngine {
    /// Inspect local entries and optionally compare a loaded locus without editing the project.
    pub fn inspect_promoter_references(
        &self,
        request: &PromoterReferenceRequest,
    ) -> Result<PromoterReferenceReport, EngineError> {
        validate_request(request)?;
        let source = &request.source;
        let (bed, raw_bed) = read_source("BED", Some(&source.bed))?;
        let raw_bed = raw_bed.ok_or_else(|| invalid("EPD BED file not found"))?;
        validate_human_bed(&raw_bed)?;
        let promoters = parse_epd_bed(&raw_bed)?;
        let bed_ids = promoters.iter().map(|p| p.id.as_str()).collect();
        let (symbols, raw_symbols) = read_source("symbols", source.symbols.as_ref())?;
        let (ensembl, raw_ensembl) = read_source("Ensembl", source.ensembl.as_ref())?;
        let names = Mapping::parse(raw_symbols.as_deref(), MappingKind::Symbol, &bed_ids)?;
        let genes = Mapping::parse(raw_ensembl.as_deref(), MappingKind::Ensembl, &bed_ids)?;
        let mut hits = Vec::new();
        let mut candidates = BTreeSet::new();
        let mut warnings = Vec::new();
        for p in &promoters {
            let matches = match &request.query {
                PromoterReferenceQuery::PromoterId(id) => &p.id == id,
                PromoterReferenceQuery::GeneSymbol(name) => names.contains(&p.id, name),
                PromoterReferenceQuery::EnsemblGeneId(id) => genes.contains(&p.id, id),
            };
            if !matches {
                continue;
            }
            let gene_symbol = names
                .values
                .get(p.id.as_str())
                .and_then(|v| v.first())
                .map(|s| s.to_string());
            let ensembl_gene_ids: Vec<_> = genes
                .values
                .get(p.id.as_str())
                .into_iter()
                .flatten()
                .map(|s| s.to_string())
                .collect();
            candidates.extend(ensembl_gene_ids.iter().cloned());
            let erratum_url = erratum(&p.id);
            if erratum_url.is_some() {
                warnings.push(format!(
                    "{}: EPD erratum; original entry retained, review before use",
                    p.id
                ));
            }
            hits.push(PromoterReferenceHit {
                promoter_id: p.id.clone(),
                contig: p.chromosome.clone(),
                strand: if p.reverse { '-' } else { '+' },
                window_start_0based: p.start,
                window_end_0based_exclusive: p.end,
                tss_0based: p.tss,
                tss_1based: p.tss + 1,
                gene_symbol,
                ensembl_gene_ids,
                erratum_url,
            });
        }
        hits.sort_by(|a, b| {
            (&a.contig, a.tss_0based, a.strand, &a.promoter_id).cmp(&(
                &b.contig,
                b.tss_0based,
                b.strand,
                &b.promoter_id,
            ))
        });
        if candidates.len() > 1 {
            warnings.push("Multiple directly linked gene IDs; no single gene selected".into());
        }
        let key_file = match request.query {
            PromoterReferenceQuery::PromoterId(_) => &bed,
            PromoterReferenceQuery::GeneSymbol(_) => &symbols,
            PromoterReferenceQuery::EnsemblGeneId(_) => &ensembl,
        };
        let query_files_verified = bed.status == ReferenceFileStatus::Verified
            && key_file.status == ReferenceFileStatus::Verified;
        if !query_files_verified {
            warnings.push("Required input missing or not pinned by both SHA-256 and row count; no confirmed absence".into());
        }
        for (label, coverage) in [("Symbol", &names.coverage), ("Ensembl", &genes.coverage)] {
            if let Some(c) = coverage {
                if c.missing_bed_ids != 0 || c.orphan_ids != 0 {
                    warnings.push(format!(
                        "{label} mapping: {} unmapped BED IDs, {} orphan IDs",
                        c.missing_bed_ids, c.orphan_ids
                    ));
                }
            } else {
                warnings.push(format!("{label} mapping unavailable"));
            }
        }
        let full_bed = promoters.len() == HUMAN_006_PROMOTERS;
        if !full_bed {
            warnings.push(
                "BED size differs from H_sapiens 006; do not infer module-wide absence".into(),
            );
        }
        let status = if !hits.is_empty() {
            PromoterReferenceStatus::Matches
        } else if !query_files_verified {
            PromoterReferenceStatus::NotAssessable
        } else {
            match request.query {
                PromoterReferenceQuery::PromoterId(_) if full_bed => {
                    PromoterReferenceStatus::NotListedInModule
                }
                PromoterReferenceQuery::GeneSymbol(_)
                    if full_bed
                        && names
                            .coverage
                            .as_ref()
                            .is_some_and(|c| c.missing_bed_ids == 0 && c.orphan_ids == 0) =>
                {
                    PromoterReferenceStatus::NotListedInModule
                }
                PromoterReferenceQuery::EnsemblGeneId(_)
                    if genes.coverage.as_ref().is_some_and(|c| c.orphan_ids == 0) =>
                {
                    PromoterReferenceStatus::NoDirectMapping
                }
                _ => PromoterReferenceStatus::NotAssessable,
            }
        };
        let locus_comparison = request
            .locus
            .as_ref()
            .map(|locus| locus::compare(self, locus, &hits, query_files_verified));
        if let Some(PromoterLocusComparison::Unavailable { detail, .. }) = &locus_comparison {
            warnings.push(format!("Locus comparison unavailable: {detail}"));
        }
        if request.locus.is_some() {
            warnings.push("Offsets compare independently selected positions only; proximity or equality does not assign a promoter to a gene or transcript.".into());
        }
        warnings.sort();
        Ok(PromoterReferenceReport {
            schema: PROMOTER_REFERENCE_SCHEMA.into(),
            provider: "EPDnew".into(),
            source_url: SOURCE_URL.into(),
            request: request.clone(),
            bed,
            symbols,
            ensembl,
            symbol_coverage: names.coverage,
            ensembl_coverage: genes.coverage,
            query_files_verified,
            status,
            hits,
            candidate_gene_ids: candidates.into_iter().collect(),
            locus_comparison,
            warnings,
            non_claim: concat!(
                "Declared H_sapiens 006 hg38 only. A reference TSS is not evidence of sample ",
                "activity, isoform identity or functional boundaries. Missing direct links ",
                "do not establish promoter absence."
            )
            .into(),
        })
    }
}

#[cfg(test)]
#[path = "promoter_references_tests.rs"]
pub(super) mod tests;
