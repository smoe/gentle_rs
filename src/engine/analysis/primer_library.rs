//! Portable primer libraries and bounded, read-only exact placement previews.

use super::{
    EXTERNAL_PRIMER_PAIR_BATCH_SCHEMA, EngineError, ErrorCode, ExternalPrimerPairBatch,
    ExternalPrimerPairSourceKind, GentleEngine,
};
use crate::{
    digest_utils::{
        canonical_oligo_sequence, oligo_full_id, primer_pair_full_id, sha256_hex_bytes,
    },
    primerbank::{
        PRIMERBANK_SEARCH_REPORT_SCHEMA, PrimerBankSearchReport, PrimerBankSpeciesMatchStatus,
    },
};
use gentle_protocol::primer_library::{
    MAX_PRIMER_LIBRARY_TARGETS, PRIMER_LIBRARY_PREVIEW_SCHEMA, PRIMER_LIBRARY_SCHEMA,
    PrimerLibrary, PrimerLibraryEntry, PrimerLibraryMatchStatus, PrimerLibraryOligos,
    PrimerLibraryPairRole, PrimerLibraryPlacement, PrimerLibraryPreview,
    PrimerLibraryPreviewRequest, PrimerLibraryPrimerPreview, PrimerLibrarySource,
    PrimerLibrarySourceKind, PrimerLibraryTarget, PrimerLibraryTargetMatch,
    ProductPrimerPairAmplicon, ProductPrimerPairReport, ProductPrimerPairRequest,
    PRODUCT_PRIMER_PAIR_SCHEMA,
};
use memchr::memmem::Finder;
use std::{
    collections::BTreeSet,
    fs::{self, OpenOptions},
    io::{Read, Write},
    path::Path,
};

#[path = "qprimerdb.rs"]
mod qprimerdb;

const MAX_FILE_BYTES: u64 = 512 * 1024;
const MAX_PRIMERS: usize = 256;
const MAX_OLIGO_BP: usize = 128;
const MAX_TARGET_BASES: usize = 2_000_000;
const MAX_SCAN_BUDGET: usize = 64_000_000;
const MAX_PRODUCT_PAIR_ROWS: usize = 256;

fn read_table(path: &Path) -> Result<Vec<u8>, EngineError> {
    let io = |error| EngineError::new(ErrorCode::Io, format!("Primer table input: {error}"));
    if !fs::symlink_metadata(path).map_err(io)?.is_file() {
        return Err(EngineError::invalid_input(
            "Primer table must be a regular, non-symlink file",
        ));
    }
    let mut options = OpenOptions::new();
    options.read(true);
    #[cfg(unix)]
    {
        use std::os::unix::fs::OpenOptionsExt;
        options.custom_flags(libc::O_NONBLOCK | libc::O_NOFOLLOW);
    }
    let file = options.open(path).map_err(io)?;
    let metadata = file.metadata().map_err(io)?;
    if !metadata.is_file() || metadata.len() > MAX_FILE_BYTES {
        return Err(EngineError::invalid_input(
            "Primer table must be a regular file of at most 512 KiB",
        ));
    }
    let mut bytes = Vec::new();
    file.take(MAX_FILE_BYTES + 1)
        .read_to_end(&mut bytes)
        .map_err(io)?;
    if bytes.len() as u64 > MAX_FILE_BYTES {
        return Err(EngineError::invalid_input("Primer table exceeds 512 KiB"));
    }
    Ok(bytes)
}

fn parse_table(bytes: &[u8], delimiter: u8) -> Result<Vec<PrimerLibraryEntry>, EngineError> {
    let invalid_table =
        |error| EngineError::invalid_input(format!("Invalid primer table: {error}"));
    let mut reader = csv::ReaderBuilder::new()
        .delimiter(delimiter)
        .trim(csv::Trim::All)
        .from_reader(bytes.strip_prefix(b"\xef\xbb\xbf").unwrap_or(bytes));
    let mut columns = BTreeSet::new();
    let headers: Vec<_> = reader
        .headers()
        .map_err(invalid_table)?
        .iter()
        .map(str::to_ascii_lowercase)
        .collect();
    if headers
        .iter()
        .any(|name| name.is_empty() || !columns.insert(name))
    {
        return Err(EngineError::invalid_input(
            "Primer table headers must be nonempty and unique",
        ));
    }
    let column = |name| headers.iter().position(|header| header == name);
    let (Some(name), Some(sequence)) = (column("name"), column("sequence")) else {
        return Err(EngineError::invalid_input(
            "Primer table requires Name and Sequence columns",
        ));
    };
    let description = column("description");
    let labels = column("labels");
    let mut primers = Vec::new();
    for (index, record) in reader.records().enumerate() {
        if index == MAX_PRIMERS {
            return Err(EngineError::invalid_input(format!(
                "Primer table exceeds {MAX_PRIMERS} data rows"
            )));
        }
        let record = record.map_err(invalid_table)?;
        let row = index + 1;
        let get_optional = |column: Option<usize>| {
            column
                .and_then(|column| record.get(column))
                .filter(|value| !value.is_empty())
                .map(str::to_owned)
        };
        validate_name(&record[name], &format!("Primer row {row}"))?;
        primers.push(PrimerLibraryEntry {
            name: record[name].into(),
            description: get_optional(description),
            labels: get_optional(labels),
            oligos: PrimerLibraryOligos::Single {
                sequence_5_to_3: normalize_sequence(&record[sequence], row)?,
            },
            source: PrimerLibrarySource {
                kind: PrimerLibrarySourceKind::LocalTable,
                provider: None,
                record_id: Some(row.to_string()),
                claimed_target: None,
                claimed_accession: None,
                url: None,
                input_sha256: None,
                annotations: Default::default(),
                aliases: Vec::new(),
                validation_claims: Vec::new(),
            },
        });
    }
    if primers.is_empty() {
        return Err(EngineError::invalid_input("Primer table has no data rows"));
    }
    Ok(primers)
}

fn validate_name(name: &str, subject: &str) -> Result<(), EngineError> {
    if name.trim().is_empty() || name.len() > 256 || name.chars().any(char::is_control) {
        return Err(EngineError::invalid_input(format!(
            "{subject} requires a name of 1-256 UTF-8 bytes without control characters"
        )));
    }
    Ok(())
}

fn normalize_sequence(raw: &str, row: usize) -> Result<String, EngineError> {
    let sequence = canonical_oligo_sequence(raw);
    if sequence.is_empty()
        || sequence.len() > MAX_OLIGO_BP
        || !sequence
            .bytes()
            .all(|base| matches!(base, b'A' | b'C' | b'G' | b'T'))
    {
        return Err(EngineError::invalid_input(format!(
            "Primer row {row} must contain 1-{MAX_OLIGO_BP} unambiguous DNA bases after normalization"
        )));
    }
    Ok(sequence)
}

fn nonempty(value: String) -> Option<String> {
    (!value.trim().is_empty()).then_some(value)
}

fn primerbank_species_status(status: PrimerBankSpeciesMatchStatus) -> &'static str {
    match status {
        PrimerBankSpeciesMatchStatus::Unresolved => "unresolved",
        PrimerBankSpeciesMatchStatus::NotRequested => "not_requested",
        PrimerBankSpeciesMatchStatus::Matched => "matched",
        PrimerBankSpeciesMatchStatus::Mismatch => "mismatch",
    }
}

fn parse_library_json(
    bytes: &[u8],
    input_sha256: &str,
    name: String,
) -> Result<PrimerLibrary, EngineError> {
    let invalid =
        |error| EngineError::invalid_input(format!("Invalid primer library JSON: {error}"));
    let value: serde_json::Value = serde_json::from_slice(bytes).map_err(invalid)?;
    let schema = value.get("schema").and_then(serde_json::Value::as_str);
    if schema == Some(PRIMER_LIBRARY_SCHEMA) {
        // Deserialize from bytes so repeated known fields are rejected, not coalesced.
        return serde_json::from_slice(bytes).map_err(invalid);
    }
    let entries = match schema {
        Some(PRIMERBANK_SEARCH_REPORT_SCHEMA) => {
            let report: PrimerBankSearchReport = serde_json::from_slice(bytes).map_err(invalid)?;
            let mut entries = Vec::new();
            for gene in report.genes {
                for pair in gene.primer_pairs {
                    validate_name(&pair.primerbank_id, "PrimerBank record")?;
                    let mut annotations = std::collections::BTreeMap::new();
                    for (key, value) in [
                        ("species", gene.species.clone()),
                        ("ncbi_gene_id", gene.ncbi_gene_id.clone()),
                        (
                            "requested_species",
                            Some(report.query.species.as_str().into()),
                        ),
                        (
                            "search_species_check",
                            Some(primerbank_species_status(gene.species_match_status).into()),
                        ),
                        ("query", Some(report.query.query.clone())),
                        ("search_source_kind", nonempty(report.source_kind.clone())),
                        (
                            "requested_query_kind",
                            Some(report.query.query_kind.as_str().into()),
                        ),
                        (
                            "usage_policy_url",
                            nonempty(report.usage_policy_url.clone()),
                        ),
                        (
                            "claimed_amplicon_bp",
                            pair.amplicon_size_bp.map(|length| length.to_string()),
                        ),
                    ] {
                        if let Some(value) = value {
                            annotations.insert(key.into(), value);
                        }
                    }
                    entries.push(PrimerLibraryEntry {
                        name: pair.primerbank_id.clone(),
                        description: gene.gene_description.clone(),
                        labels: None,
                        oligos: PrimerLibraryOligos::Pair {
                            forward_sequence_5_to_3: pair.forward.sequence_5_to_3,
                            reverse_sequence_5_to_3: pair.reverse.sequence_5_to_3,
                        },
                        source: PrimerLibrarySource {
                            kind: PrimerLibrarySourceKind::PublicDatabase,
                            provider: Some("PrimerBank".into()),
                            record_id: Some(pair.primerbank_id),
                            claimed_target: gene.gene_description.clone(),
                            claimed_accession: gene.genbank_accession.clone(),
                            url: nonempty(pair.detail_url)
                                .or_else(|| nonempty(report.source_url.clone())),
                            input_sha256: Some(input_sha256.into()),
                            annotations,
                            aliases: Vec::new(),
                            validation_claims: nonempty(pair.validation_status)
                                .into_iter()
                                .collect(),
                        },
                    });
                }
            }
            entries
        }
        Some(EXTERNAL_PRIMER_PAIR_BATCH_SCHEMA) => {
            let batch: ExternalPrimerPairBatch = serde_json::from_slice(bytes).map_err(invalid)?;
            batch
                .pairs
                .into_iter()
                .enumerate()
                .map(|(index, pair)| PrimerLibraryEntry {
                    name: nonempty(pair.catalogue_id.clone())
                        .unwrap_or_else(|| format!("Pair {}", index + 1)),
                    description: None,
                    labels: None,
                    oligos: PrimerLibraryOligos::Pair {
                        forward_sequence_5_to_3: pair.forward_sequence_5_to_3,
                        reverse_sequence_5_to_3: pair.reverse_sequence_5_to_3,
                    },
                    source: PrimerLibrarySource {
                        kind: match pair.source_kind {
                            ExternalPrimerPairSourceKind::External => {
                                PrimerLibrarySourceKind::External
                            }
                            ExternalPrimerPairSourceKind::CommercialCatalogue => {
                                PrimerLibrarySourceKind::CommercialCatalogue
                            }
                            ExternalPrimerPairSourceKind::Literature => {
                                PrimerLibrarySourceKind::Literature
                            }
                            ExternalPrimerPairSourceKind::Laboratory => {
                                PrimerLibrarySourceKind::Laboratory
                            }
                        },
                        provider: nonempty(pair.provider),
                        record_id: nonempty(pair.catalogue_id),
                        claimed_target: nonempty(pair.claimed_target),
                        claimed_accession: nonempty(pair.claimed_accession),
                        url: nonempty(pair.source_url),
                        input_sha256: Some(input_sha256.into()),
                        annotations: pair.annotations,
                        aliases: pair.aliases,
                        validation_claims: pair.validation_claims,
                    },
                })
                .collect()
        }
        _ => {
            return Err(EngineError::invalid_input(
                "Expected gentle.primer_library.v1, gentle.primerbank_search.v1, or gentle.external_primer_pair_batch.v1",
            ));
        }
    };
    Ok(PrimerLibrary {
        schema: PRIMER_LIBRARY_SCHEMA.into(),
        name,
        entries,
    })
}

fn prepare_library(
    library: &mut PrimerLibrary,
) -> Result<Vec<PrimerLibraryPrimerPreview>, EngineError> {
    validate_name(&library.name, "Primer library")?;
    let mut primers = Vec::new();
    for (index, entry) in library.entries.iter_mut().enumerate() {
        let row = index + 1;
        validate_name(&entry.name, &format!("Primer row {row}"))?;
        let literature_citation_status = entry.source.literature_citation_status();
        let mut push = |sequence: &str, pair_id, pair_role| {
            primers.push(PrimerLibraryPrimerPreview {
                row,
                name: entry.name.clone(),
                description: entry.description.clone(),
                labels: entry.labels.clone(),
                sequence_5_to_3: sequence.into(),
                oligo_id: oligo_full_id(sequence),
                pair_id,
                pair_role,
                literature_citation_status,
                matches: Vec::new(),
            });
        };
        match &mut entry.oligos {
            PrimerLibraryOligos::Single { sequence_5_to_3 } => {
                *sequence_5_to_3 = normalize_sequence(sequence_5_to_3, row)?;
                push(sequence_5_to_3, None, None);
            }
            PrimerLibraryOligos::Pair {
                forward_sequence_5_to_3,
                reverse_sequence_5_to_3,
            } => {
                *forward_sequence_5_to_3 = normalize_sequence(forward_sequence_5_to_3, row)?;
                *reverse_sequence_5_to_3 = normalize_sequence(reverse_sequence_5_to_3, row)?;
                let id = primer_pair_full_id(forward_sequence_5_to_3, reverse_sequence_5_to_3);
                push(
                    forward_sequence_5_to_3,
                    Some(id.clone()),
                    Some(PrimerLibraryPairRole::Forward),
                );
                push(
                    reverse_sequence_5_to_3,
                    Some(id),
                    Some(PrimerLibraryPairRole::Reverse),
                );
            }
        }
        if primers.len() > MAX_PRIMERS {
            return Err(EngineError::invalid_input(format!(
                "Primer library exceeds {MAX_PRIMERS} oligos"
            )));
        }
    }
    if primers.is_empty() {
        return Err(EngineError::invalid_input("Primer library has no entries"));
    }
    Ok(primers)
}

fn read_library(path: &Path) -> Result<(PrimerLibrary, String), EngineError> {
    let name = path
        .file_stem()
        .and_then(|name| name.to_str())
        .filter(|name| validate_name(name, "").is_ok())
        .unwrap_or("Primer library")
        .to_owned();
    let extension = path
        .extension()
        .and_then(|ext| ext.to_str())
        .unwrap_or_default();
    let delimiter = if extension.eq_ignore_ascii_case("json") {
        None
    } else if extension.eq_ignore_ascii_case("csv") {
        Some(b',')
    } else if extension.eq_ignore_ascii_case("tsv") {
        Some(b'\t')
    } else {
        return Err(EngineError::invalid_input(
            "Primer library input must be .csv, .tsv or .json",
        ));
    };
    let bytes = read_table(path)?;
    let input_sha256 = sha256_hex_bytes(&bytes);
    let library = if let Some(delimiter) = delimiter {
        let mut entries = parse_table(&bytes, delimiter)?;
        for entry in &mut entries {
            entry.source.input_sha256 = Some(input_sha256.clone());
        }
        PrimerLibrary {
            schema: PRIMER_LIBRARY_SCHEMA.into(),
            name,
            entries,
        }
    } else {
        parse_library_json(&bytes, &input_sha256, name)?
    };
    Ok((library, input_sha256))
}

fn exact_placements(
    search: &[u8],
    length: usize,
    primer: &[u8],
    limit: usize,
) -> Vec<PrimerLibraryPlacement> {
    if primer.len() > length {
        return vec![];
    }
    let reverse = bio::alphabets::dna::revcomp(primer);
    let mut placements = Vec::new();
    for (pattern, reverse) in [(primer, false), (reverse.as_slice(), true)] {
        let finder = Finder::new(pattern);
        let mut offset = 0;
        while let Some(hit) = finder.find(&search[offset..]) {
            let start = offset + hit;
            if start >= length {
                break;
            }
            placements.push(PrimerLibraryPlacement {
                start_0based: start,
                end_0based_exclusive: start + primer.len(),
                reverse,
            });
            if placements.len() == limit {
                return placements;
            }
            offset = start + 1;
        }
    }
    placements
}

impl GentleEngine {
    /// Check existing primer sequences against one loaded DNA product without
    /// creating amplicons, changing annotations or looking at other references.
    pub(crate) fn inspect_product_primer_pair(
        &self,
        request: ProductPrimerPairRequest,
    ) -> Result<ProductPrimerPairReport, EngineError> {
        let dna = self.state.sequences.get(&request.seq_id).ok_or_else(|| {
            EngineError::new(ErrorCode::NotFound, "Primer check product is not loaded")
        })?;
        if super::sequence_ops::project_sequence_kind(dna) != "dna"
            || dna.is_empty()
            || dna.len() > MAX_TARGET_BASES
        {
            return Err(EngineError::invalid_input(
                "Primer check requires a loaded DNA product of 1 to 2 million bases",
            ));
        }
        let oligo = |raw: &str| {
            let bases = canonical_oligo_sequence(raw);
            if bases.is_empty()
                || bases.len() > MAX_OLIGO_BP
                || !bases.bytes().all(|base| matches!(base, b'A' | b'C' | b'G' | b'T'))
            {
                return Err(EngineError::invalid_input(
                    "Supply two existing 5'-to-3' primers of 1 to 128 unambiguous bases each",
                ));
            }
            Ok(bases)
        };
        let forward = oligo(&request.forward_sequence_5_to_3)?;
        let reverse = oligo(&request.reverse_sequence_5_to_3)?;
        let length = dna.len();
        let circular = dna.is_circular();
        let mut search = dna.forward_bytes().to_ascii_uppercase();
        let non_acgt_bases = search.iter().filter(|base| !b"ACGT".contains(base)).count();
        if circular {
            search.extend_from_within(..(forward.len().max(reverse.len()) - 1).min(length - 1));
        }
        let find = |primer: &str| {
            let sites = exact_placements(&search, length, primer.as_bytes(), MAX_PRODUCT_PAIR_ROWS + 1);
            if sites.len() > MAX_PRODUCT_PAIR_ROWS {
                return Err(EngineError::invalid_input(
                    "More than 256 exact binding sites for one primer; no partial report is shown",
                ));
            }
            Ok(sites)
        };
        let forward_sites = find(&forward)?;
        let reverse_sites = find(&reverse)?;
        let mut amplicons = Vec::new();
        for (f_index, f) in forward_sites.iter().enumerate() {
            for (r_index, r) in reverse_sites.iter().enumerate() {
                // Identical oligos do not generate two products by swapping role labels.
                if f.reverse == r.reverse || (forward == reverse && f.reverse) {
                    continue;
                }
                let (plus, minus) = if f.reverse { (r, f) } else { (f, r) };
                let minus_start = if circular && minus.start_0based < plus.start_0based {
                    minus.start_0based + length
                } else {
                    minus.start_0based
                };
                if plus.end_0based_exclusive > minus_start {
                    continue;
                }
                let end = minus_start + (minus.end_0based_exclusive - minus.start_0based);
                let length_bp = end - plus.start_0based;
                if length_bp > length {
                    continue;
                }
                amplicons.push(ProductPrimerPairAmplicon {
                    forward_site_1based: f_index + 1,
                    reverse_site_1based: r_index + 1,
                    start_0based: plus.start_0based,
                    end_0based_exclusive: end,
                    length_bp,
                });
                if amplicons.len() > MAX_PRODUCT_PAIR_ROWS {
                    return Err(EngineError::invalid_input(
                        "More than 256 possible amplicons; no partial report is shown",
                    ));
                }
            }
        }
        amplicons.sort_unstable_by_key(|row| (
            row.start_0based, row.end_0based_exclusive, row.forward_site_1based,
            row.reverse_site_1based,
        ));
        Ok(ProductPrimerPairReport {
            schema: PRODUCT_PRIMER_PAIR_SCHEMA.into(),
            target: PrimerLibraryTarget {
                seq_id: request.seq_id,
                length_bp: length,
                circular,
                sequence_sha256: sha256_hex_bytes(dna.forward_bytes()),
            },
            forward_sequence_5_to_3: forward,
            reverse_sequence_5_to_3: reverse,
            forward_sites,
            reverse_sites,
            amplicons,
            non_acgt_bases,
        })
    }

    /// Write only portable source entries, atomically refusing to replace an existing file.
    pub fn write_primer_library(path: &Path, library: &PrimerLibrary) -> Result<(), EngineError> {
        if library.schema != PRIMER_LIBRARY_SCHEMA
            || !path
                .extension()
                .and_then(|ext| ext.to_str())
                .is_some_and(|ext| ext.eq_ignore_ascii_case("json"))
        {
            return Err(EngineError::invalid_input(
                "Save the primer library as a .json file",
            ));
        }
        let mut library = library.clone();
        prepare_library(&mut library)?;
        let bytes = serde_json::to_vec_pretty(&library).map_err(|error| {
            EngineError::invalid_input(format!("Could not encode the primer library: {error}"))
        })?;
        if bytes.len() as u64 > MAX_FILE_BYTES {
            return Err(EngineError::invalid_input(
                "Encoded primer library exceeds 512 KiB",
            ));
        }
        let parent = path
            .parent()
            .filter(|dir| !dir.as_os_str().is_empty())
            .unwrap_or(Path::new("."));
        let io = |error| {
            EngineError::new(
                ErrorCode::Io,
                format!("Could not save primer library: {error}"),
            )
        };
        let mut staged = tempfile::NamedTempFile::new_in(parent).map_err(io)?;
        staged.write_all(&bytes).map_err(io)?;
        staged
            .persist_noclobber(path)
            .map_err(|error| io(error.error))?;
        Ok(())
    }

    pub(super) fn preview_primer_library(
        &self,
        request: PrimerLibraryPreviewRequest,
    ) -> Result<PrimerLibraryPreview, EngineError> {
        if request.seq_ids.is_empty()
            || request.seq_ids.len() > MAX_PRIMER_LIBRARY_TARGETS
            || request.seq_ids.iter().collect::<BTreeSet<_>>().len() != request.seq_ids.len()
        {
            return Err(EngineError::invalid_input(format!(
                "Select 1-{MAX_PRIMER_LIBRARY_TARGETS} distinct project sequence IDs"
            )));
        }
        let picked = request
            .seq_ids
            .iter()
            .map(|id| {
                let dna = self.state.sequences.get(id).ok_or_else(|| {
                    EngineError::new(
                        ErrorCode::NotFound,
                        format!("Primer preview target '{id}' is not loaded"),
                    )
                })?;
                if dna.is_empty() || dna.is_protein_sequence() {
                    return Err(EngineError::invalid_input(format!(
                        "Primer preview target '{id}' must be a nonempty nucleotide sequence"
                    )));
                }
                Ok(dna)
            })
            .collect::<Result<Vec<_>, _>>()?;
        let total_bases = picked
            .iter()
            .fold(0usize, |total, dna| total.saturating_add(dna.len()));
        if total_bases > MAX_TARGET_BASES {
            return Err(EngineError::invalid_input(
                "Primer preview targets exceed 2 million bases in total",
            ));
        }
        let (mut library, source_sha256) = match (request.path.is_empty(), request.qprimerdb) {
            (false, None) => read_library(Path::new(&request.path))?,
            (true, Some(query)) => qprimerdb::fetch_library(query, &picked)?,
            _ => {
                return Err(EngineError::invalid_input(
                    "Specify either a local primer-library path or one qPrimerDB lookup",
                ));
            }
        };
        let mut primers = prepare_library(&mut library)?;
        if total_bases.saturating_mul(primers.len()) > MAX_SCAN_BUDGET {
            return Err(EngineError::invalid_input(
                "Primer preview exceeds the scan budget; select fewer sequences or primers",
            ));
        }
        let max_overlap = primers
            .iter()
            .map(|primer| primer.sequence_5_to_3.len() - 1)
            .max()
            .unwrap_or(0);
        let mut targets = Vec::with_capacity(picked.len());
        for (seq_id, dna) in request.seq_ids.into_iter().zip(picked) {
            let length = dna.len();
            let mut search = dna.forward_bytes().to_ascii_uppercase();
            if dna.is_circular() {
                search.extend_from_within(..max_overlap.min(length - 1));
            }
            for primer in &mut primers {
                let placements =
                    exact_placements(&search, length, primer.sequence_5_to_3.as_bytes(), 2);
                let status = match placements.len() {
                    0 => PrimerLibraryMatchStatus::Unmatched,
                    1 => PrimerLibraryMatchStatus::Unique,
                    _ => PrimerLibraryMatchStatus::Ambiguous,
                };
                primer.matches.push(PrimerLibraryTargetMatch {
                    seq_id: seq_id.clone(),
                    status,
                    placements,
                });
            }
            targets.push(PrimerLibraryTarget {
                seq_id,
                length_bp: length,
                circular: dna.is_circular(),
                sequence_sha256: sha256_hex_bytes(dna.forward_bytes()),
            });
        }
        Ok(PrimerLibraryPreview {
            schema: PRIMER_LIBRARY_PREVIEW_SCHEMA.into(),
            source_sha256,
            targets,
            primers,
            library: Some(library),
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{
        dna_sequence::DNAsequence,
        engine::{Engine, LifecycleRequest, Operation, ProjectState},
        engine_shell::{ShellCommand, execute_shell_command},
    };

    // Invented strings and table rows; no association with a real assay.
    const CSV: &[u8] = b"Name,Sequence,Description,Labels\r\nFirst,acct,\"example, note\",test\r\nAlias,A C C T,,\r\nReverse,TAGG,,\r\nRepeated,ACG,,\r\nWrap,CGACG,,\r\nAbsent,GGGG,,\r\n";

    fn product_primer_pair_request(seq_id: &str) -> ProductPrimerPairRequest {
        ProductPrimerPairRequest {
            seq_id: seq_id.into(),
            forward_sequence_5_to_3: " aa cg ".into(),
            reverse_sequence_5_to_3: "gcaa".into(),
        }
    }

    fn product_primer_pair_engine(templates: &[(&str, &str, bool)]) -> GentleEngine {
        let mut state = ProjectState::default();
        for &(id, bases, circular) in templates {
            let mut dna = DNAsequence::from_sequence(bases).unwrap();
            dna.set_circular(circular);
            state.sequences.insert(id.into(), dna);
        }
        GentleEngine::from_state(state)
    }

    #[test]
    fn product_primer_pair_is_read_only_through_the_shared_shell_operation() {
        let mut engine = product_primer_pair_engine(&[("ligation", "AACGCCCTTGC", false)]);
        let before = serde_json::to_value(engine.state()).unwrap();
        let history = engine.history_summary();
        let request = product_primer_pair_request("ligation");
        let expected = engine.inspect_product_primer_pair(request.clone()).unwrap();
        let operation = Operation::InspectProductPrimerPair { request };
        assert!(LifecycleRequest::Operation(&operation).preserves_project_content());
        assert!(GentleEngine::operation_checkpoint_kind(&operation).is_none());
        let cmd = ShellCommand::Op {
            payload: serde_json::to_string(&operation).unwrap(),
        };
        assert!(!cmd.is_state_mutating());
        let shell = execute_shell_command(&mut engine, &cmd).unwrap();
        assert!(!shell.state_changed);
        assert_eq!(
            shell.output["result"]["product_primer_pair"],
            serde_json::to_value(&expected).unwrap(),
        );
        assert_eq!(expected.forward_sequence_5_to_3, "AACG");
        assert_eq!(expected.reverse_sequence_5_to_3, "GCAA");
        assert_eq!(expected.forward_sites, [PrimerLibraryPlacement {
            start_0based: 0,
            end_0based_exclusive: 4,
            reverse: false,
        }]);
        assert_eq!(expected.reverse_sites, [PrimerLibraryPlacement {
            start_0based: 7,
            end_0based_exclusive: 11,
            reverse: true,
        }]);
        assert_eq!(expected.amplicons, [ProductPrimerPairAmplicon {
            forward_site_1based: 1,
            reverse_site_1based: 1,
            start_0based: 0,
            end_0based_exclusive: 11,
            length_bp: 11,
        }]);
        assert_eq!(serde_json::to_value(engine.state()).unwrap(), before);
        assert_eq!(engine.history_summary().undo_count, history.undo_count);
        assert_eq!(engine.history_summary().redo_count, history.redo_count);
    }

    #[test]
    fn product_primer_pair_handles_reversed_roles_and_circular_origin() {
        let engine = product_primer_pair_engine(&[
            ("reversed", "GCAAGGGCGTT", false),
            ("circle", "GCCCTTGCTTAAAC", true),
        ]);
        let reversed = engine
            .inspect_product_primer_pair(product_primer_pair_request("reversed"))
            .unwrap();
        assert!(reversed.forward_sites[0].reverse);
        assert!(!reversed.reverse_sites[0].reverse);
        assert_eq!(reversed.amplicons.len(), 1);
        assert_eq!(reversed.amplicons[0].length_bp, 11);

        let circular = engine
            .inspect_product_primer_pair(product_primer_pair_request("circle"))
            .unwrap();
        assert!(circular.target.circular);
        assert_eq!(circular.target.length_bp, 14);
        assert_eq!(circular.forward_sites, [PrimerLibraryPlacement {
            start_0based: 11,
            end_0based_exclusive: 15,
            reverse: false,
        }]);
        assert_eq!(circular.reverse_sites[0].start_0based, 4);
        assert_eq!(circular.amplicons, [ProductPrimerPairAmplicon {
            forward_site_1based: 1,
            reverse_site_1based: 1,
            start_0based: 11,
            end_0based_exclusive: 22,
            length_bp: 11,
        }]);
    }

    #[test]
    fn product_primer_pair_distinguishes_unpaired_repeated_and_ambiguous_template_sites() {
        let engine = product_primer_pair_engine(&[
            ("outward", "TTGCCCCAACG", false),
            ("repeated", "AACGTAACGCCCTTGC", false),
            ("unknown", "AACGCCCTTGN", false),
            ("same", "AACGCCCGTT", false),
        ]);
        let check = |id| engine.inspect_product_primer_pair(product_primer_pair_request(id)).unwrap();
        let outward = check("outward");
        assert_eq!(outward.forward_sites.len(), 1);
        assert_eq!(outward.reverse_sites.len(), 1);
        assert!(outward.amplicons.is_empty());
        let repeated = check("repeated");
        assert_eq!(
            repeated.amplicons.iter().map(|row| row.length_bp).collect::<Vec<_>>(),
            [16, 11],
        );
        let unknown = check("unknown");
        assert_eq!(unknown.non_acgt_bases, 1);
        assert!(unknown.reverse_sites.is_empty());
        assert!(unknown.amplicons.is_empty());

        let mut same = product_primer_pair_request("same");
        same.reverse_sequence_5_to_3 = "AACG".into();
        let same = engine.inspect_product_primer_pair(same).unwrap();
        assert_eq!(same.forward_sites, same.reverse_sites);
        assert_eq!(same.amplicons.len(), 1);
        assert_eq!(same.amplicons[0].length_bp, 10);
    }

    #[test]
    fn product_primer_pair_rejects_bad_oligos_and_excess_rows_without_a_partial_report() {
        let sites = "A".repeat(300);
        let pairs = format!("{}{}", "A".repeat(17), "T".repeat(17));
        let engine = product_primer_pair_engine(&[
            ("sites", &sites, false),
            ("pairs", &pairs, false),
        ]);
        let mut request = product_primer_pair_request("sites");
        request.forward_sequence_5_to_3 = "AANC".into();
        let error = engine.inspect_product_primer_pair(request.clone()).unwrap_err();
        assert!(error.message.contains("unambiguous"));
        request.forward_sequence_5_to_3 = "A".into();
        let error = engine.inspect_product_primer_pair(request.clone()).unwrap_err();
        assert!(error.message.contains("More than 256 exact binding sites"));
        request.seq_id = "pairs".into();
        request.reverse_sequence_5_to_3 = "A".into();
        let error = engine.inspect_product_primer_pair(request).unwrap_err();
        assert!(error.message.contains("More than 256 possible amplicons"));
    }

    #[test]
    fn primer_library_preview_reports_exact_per_target_matches_without_project_changes() {
        let root = tempfile::tempdir().unwrap();
        let path = root.path().join("lab's primers.CSV");
        fs::write(&path, CSV).unwrap();
        let mut state = ProjectState::default();
        let mut circular = DNAsequence::from_sequence("ACGACCTAACG").unwrap();
        state.sequences.insert("linear".into(), circular.clone());
        circular.set_circular(true);
        state.sequences.insert("circle".into(), circular);
        let mut engine = GentleEngine::from_state(state);
        let before = serde_json::to_value(engine.state()).unwrap();
        let history = engine.history_summary();
        let requested = Operation::PreviewPrimerLibrary {
            request: PrimerLibraryPreviewRequest {
                path: path.to_str().unwrap().into(),
                qprimerdb: None,
                seq_ids: vec!["linear".into(), "circle".into()],
            },
        };
        assert!(LifecycleRequest::Operation(&requested).preserves_project_content());
        assert!(GentleEngine::operation_checkpoint_kind(&requested).is_none());
        let result = engine
            .apply(requested.clone())
            .unwrap()
            .primer_library_preview
            .unwrap();
        let cmd = ShellCommand::Op {
            payload: serde_json::to_string(&requested).unwrap(),
        };
        let shell = execute_shell_command(&mut engine, &cmd).unwrap();
        assert!(!shell.state_changed);
        assert_eq!(
            shell.output["result"]["primer_library_preview"],
            serde_json::to_value(&result).unwrap()
        );
        assert_eq!(serde_json::to_value(engine.state()).unwrap(), before);
        assert_eq!(engine.history_summary().undo_count, history.undo_count);
        assert_eq!(engine.history_summary().redo_count, history.redo_count);
        assert_eq!(fs::read(path).unwrap(), CSV);
        assert_eq!(result.source_sha256, sha256_hex_bytes(CSV));
        assert_eq!(result.targets[0].seq_id, "linear");
        assert!(!result.targets[0].circular);
        assert!(result.targets[1].circular);
        let [first, alias, rev, repeated, wrap, absent] = result.primers.as_slice() else {
            panic!("expected six input rows")
        };
        assert_eq!(first.description.as_deref(), Some("example, note"));
        assert_eq!(first.labels.as_deref(), Some("test"));
        assert_eq!(first.sequence_5_to_3, "ACCT");
        assert_eq!(first.oligo_id, alias.oligo_id);
        assert_ne!(first.row, alias.row);
        for matched in &first.matches {
            assert_eq!(matched.status, PrimerLibraryMatchStatus::Unique);
            assert_eq!(
                matched.placements,
                [PrimerLibraryPlacement {
                    start_0based: 3,
                    end_0based_exclusive: 7,
                    reverse: false
                }]
            );
        }
        assert_eq!(rev.matches[0].status, PrimerLibraryMatchStatus::Unique);
        assert_eq!(
            rev.matches[0].placements,
            [PrimerLibraryPlacement {
                start_0based: 4,
                end_0based_exclusive: 8,
                reverse: true
            }]
        );
        assert_eq!(
            repeated.matches[0].status,
            PrimerLibraryMatchStatus::Ambiguous
        );
        assert_eq!(
            repeated.matches[0]
                .placements
                .iter()
                .map(|p| p.start_0based)
                .collect::<Vec<_>>(),
            [0, 8]
        );
        assert_eq!(wrap.matches[0].status, PrimerLibraryMatchStatus::Unmatched);
        assert_eq!(wrap.matches[1].status, PrimerLibraryMatchStatus::Unique);
        assert_eq!(
            wrap.matches[1].placements,
            [PrimerLibraryPlacement {
                start_0based: 9,
                end_0based_exclusive: 14,
                reverse: false
            }]
        );
        assert!(
            absent
                .matches
                .iter()
                .all(|hit| hit.status == PrimerLibraryMatchStatus::Unmatched
                    && hit.placements.is_empty())
        );
    }

    #[test]
    fn primer_library_parser_handles_delimiters_and_rejects_bad_rows() {
        let tsv_lf = b"\xef\xbb\xbfSequence\tNAME\nacgu\tExample\n";
        let tsv_crlf = b"\xef\xbb\xbfSequence\tNAME\r\nacgu\tExample\r\n";
        let rows = parse_table(tsv_lf, b'\t').unwrap();
        assert_eq!(rows, parse_table(tsv_crlf, b'\t').unwrap());
        assert_ne!(sha256_hex_bytes(tsv_lf), sha256_hex_bytes(tsv_crlf));
        assert_eq!(rows[0].name, "Example");
        assert_eq!(
            rows[0].oligos,
            PrimerLibraryOligos::Single {
                sequence_5_to_3: "ACGT".into()
            }
        );
        for (invalid, reason) in [
            ("Primer,Sequence\np,ACGT\n", "requires Name and Sequence"),
            ("Name,Sequence,name\na,ACGT,b\n", "nonempty and unique"),
            ("Name,Sequence\np\n", "Invalid primer table"),
            ("Name,Sequence\np,ANNT\n", "unambiguous DNA bases"),
            ("Name,Sequence\n,ACGT\n", "requires a name"),
            ("Name,Sequence\n", "no data rows"),
        ] {
            let error = parse_table(invalid.as_bytes(), b',').unwrap_err();
            assert!(error.message.contains(reason), "{}", error.message);
        }
        assert!(
            parse_table(
                format!("Name,Sequence\n{}", "p,ACGT\n".repeat(MAX_PRIMERS + 1)).as_bytes(),
                b','
            )
            .is_err()
        );
    }

    #[test]
    fn primer_library_save_reopen_preserves_evidence_and_rechecks_selected_targets() {
        let root = tempfile::tempdir().unwrap();
        let table = root.path().join("oligos.csv");
        let library_path = root.path().join("library.json");
        fs::write(&table, CSV).unwrap();
        let mut state = ProjectState::default();
        state.sequences.insert(
            "original".into(),
            DNAsequence::from_sequence("ACGACCTAACG").unwrap(),
        );
        state.sequences.insert(
            "new".into(),
            DNAsequence::from_sequence("GGGGGGGGGGG").unwrap(),
        );
        let engine = GentleEngine::from_state(state);
        let request = |path: &Path, id: &str| PrimerLibraryPreviewRequest {
            path: path.to_str().unwrap().into(),
            qprimerdb: None,
            seq_ids: vec![id.into()],
        };
        let preview = engine
            .preview_primer_library(request(&table, "original"))
            .unwrap();
        let library = preview.library.as_ref().unwrap();
        GentleEngine::write_primer_library(&library_path, library).unwrap();
        let saved = fs::read(&library_path).unwrap();
        let saved_json: serde_json::Value = serde_json::from_slice(&saved).unwrap();
        assert!(saved_json.get("targets").is_none());
        assert!(saved_json["entries"][0].get("matches").is_none());
        assert!(GentleEngine::write_primer_library(&library_path, library).is_err());
        assert_eq!(fs::read(&library_path).unwrap(), saved);
        let reopened = engine
            .preview_primer_library(request(&library_path, "new"))
            .unwrap();
        assert_eq!(reopened.library.as_ref(), Some(library));
        assert_eq!(reopened.source_sha256, sha256_hex_bytes(&saved));
        assert_eq!(reopened.primers[0].oligo_id, preview.primers[0].oligo_id);
        assert_eq!(
            preview.primers[0].matches[0].status,
            PrimerLibraryMatchStatus::Unique
        );
        assert_eq!(
            reopened.primers[0].matches[0].status,
            PrimerLibraryMatchStatus::Unmatched
        );
        assert_eq!(
            library.entries[0].source.input_sha256.as_deref(),
            Some(preview.source_sha256.as_str())
        );
    }

    #[test]
    fn primer_library_primerbank_and_literature_keep_ordered_pair_identity_and_claims() {
        // Invented source records; no provider or literature is queried.
        let primerbank = br#"{
          "schema":"gentle.primerbank_search.v1",
          "query":{"query":"invented","species":"human","query_kind":"ncbi_gene_symbol"},
          "genes":[{"species":"Mus musculus","species_match_status":"mismatch",
            "primer_pairs":[{"primerbank_id":"invented-pair", "validation_status":"catalog claim",
              "forward":{"sequence_5_to_3":"acct"},"reverse":{"sequence_5_to_3":"tagg"}}]}]
        }"#;
        let literature = br#"{
          "schema":"gentle.external_primer_pair_batch.v1",
          "batch_id":"synthetic",
          "pairs":[{"source_kind":"literature", "catalogue_id":"paper-row-3",
            "forward_sequence_5_to_3":"ACCT","reverse_sequence_5_to_3":"TAGG",
            "claimed_target":"invented target", "validation_claims":["source claim"],
            "annotations":{"locator":"Supplement, row 3","reported_by":"test agent"}}]
        }"#;
        let mut bank = parse_library_json(primerbank, "bank-digest", "bank".into()).unwrap();
        let mut paper = parse_library_json(literature, "paper-digest", "paper".into()).unwrap();
        let bank_rows = prepare_library(&mut bank).unwrap();
        let paper_rows = prepare_library(&mut paper).unwrap();
        assert_eq!(
            bank.entries[0].source.kind,
            PrimerLibrarySourceKind::PublicDatabase
        );
        assert_eq!(
            bank.entries[0].source.annotations["search_species_check"],
            "mismatch"
        );
        assert_eq!(bank.entries[0].source.validation_claims, ["catalog claim"]);
        assert_eq!(
            paper.entries[0].source.kind,
            PrimerLibrarySourceKind::Literature
        );
        assert_eq!(
            paper.entries[0].source.claimed_target.as_deref(),
            Some("invented target")
        );
        assert_eq!(
            paper.entries[0].source.annotations["locator"],
            "Supplement, row 3"
        );
        assert!(!paper.entries[0].source.annotations.contains_key("doi"));
        assert_eq!(bank_rows[0].pair_id, paper_rows[0].pair_id);
        assert_eq!(paper_rows[0].pair_id, paper_rows[1].pair_id);
        assert_eq!(
            paper_rows[0].pair_role,
            Some(PrimerLibraryPairRole::Forward)
        );
        assert_eq!(
            paper_rows[1].pair_role,
            Some(PrimerLibraryPairRole::Reverse)
        );
        assert_eq!(
            paper_rows[0].literature_citation_status,
            Some(gentle_protocol::primer_library::PrimerLibraryCitationStatus::Missing)
        );
        paper.entries[0]
            .source
            .annotations
            .insert("pmid".into(), "fixture-placeholder".into());
        assert_eq!(
            prepare_library(&mut paper).unwrap()[0].literature_citation_status,
            Some(gentle_protocol::primer_library::PrimerLibraryCitationStatus::Supplied)
        );
        assert!(paper_rows.iter().all(|row| row.matches.is_empty()));
        for invalid in [
            br#"{"schema":"gentle.primer_library.v1","schema":"gentle.primer_library.v1","name":"duplicate","entries":[]}"#.as_slice(),
            br#"{"schema":"agent_response.v1","suggested_commands":[]}"#.as_slice(),
        ] {
            assert!(parse_library_json(invalid, "", "invalid".into()).is_err());
        }
    }

    #[test]
    fn primer_library_palindromes_and_overlapping_hits_are_not_unique() {
        let palindrome = exact_placements(b"CGATATCG", 8, b"ATAT", 2);
        assert_eq!(palindrome.len(), 2);
        assert!(palindrome.iter().all(|hit| hit.start_0based == 2));
        assert!(!palindrome[0].reverse && palindrome[1].reverse);
        let overlap = exact_placements(b"AAAAAA", 6, b"AAA", 2);
        assert_eq!(overlap.len(), 2);
        assert_eq!(overlap[1].start_0based, 1);
        assert!(exact_placements(b"ACNG", 4, b"ACAG", 2).is_empty());
        assert!(exact_placements(b"AAA", 2, b"AAA", 2).is_empty());
    }

    #[test]
    fn primer_library_rejects_missing_or_duplicate_targets_before_reading_input() {
        let mut state = ProjectState::default();
        state
            .sequences
            .insert("a".into(), DNAsequence::from_sequence("ACGT").unwrap());
        let engine = GentleEngine::from_state(state);
        let request = |seq_ids| PrimerLibraryPreviewRequest {
            path: "unread.csv".into(),
            qprimerdb: None,
            seq_ids,
        };
        for ids in [vec![], vec!["a".into(), "a".into()]] {
            assert!(
                engine
                    .preview_primer_library(request(ids))
                    .unwrap_err()
                    .message
                    .contains("distinct")
            );
        }
        assert!(
            engine
                .preview_primer_library(request(vec!["missing".into()]))
                .unwrap_err()
                .message
                .contains("not loaded")
        );
    }

    #[test]
    fn primer_library_rejects_nonfiles_and_oversized_tables() {
        let root = tempfile::tempdir().unwrap();
        let directory = root.path().join("folder.csv");
        fs::create_dir(&directory).unwrap();
        assert!(
            read_table(&directory)
                .unwrap_err()
                .message
                .contains("regular")
        );
        let oversized = root.path().join("oversized.tsv");
        fs::write(&oversized, vec![b'x'; MAX_FILE_BYTES as usize + 1]).unwrap();
        assert!(
            read_table(&oversized)
                .unwrap_err()
                .message
                .contains("512 KiB")
        );
    }
}
