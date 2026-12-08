//! One explicit qPrimerDB gene lookup, bound to an assembly and exact RefSeq versions.

use super::{EngineError, ErrorCode, MAX_FILE_BYTES, MAX_PRIMERS, normalize_sequence};
use crate::{digest_utils::sha256_hex_bytes, dna_sequence::DNAsequence};
use gentle_protocol::primer_library::{
    PRIMER_LIBRARY_SCHEMA, PrimerLibrary, PrimerLibraryEntry, PrimerLibraryOligos,
    PrimerLibrarySource, PrimerLibrarySourceKind, QPrimerDbQuery,
};
use serde::Deserialize;
use std::{
    collections::{BTreeMap, BTreeSet},
    io::Read,
    time::Duration,
};

const API_URL: &str = "https://qprimerdb.biodb.org/bioapi/";
const HOME_URL: &str = "https://qprimerdb.biodb.org";
const CITATION: &str = "10.1093/nar/gkae684";
const MAX_TRANSCRIPTS: usize = 32;

struct Lookup {
    organism_key: String,
    organism: String,
    assembly: String,
    gene_id: String,
    refseq: BTreeSet<String>,
    binding: &'static str,
}

fn positive_digits(value: &str) -> bool {
    !value.is_empty()
        && value.bytes().all(|byte| byte.is_ascii_digit())
        && value.bytes().any(|byte| byte != b'0')
}

fn versioned_number(value: &str) -> bool {
    value
        .split_once('.')
        .is_some_and(|(id, version)| positive_digits(id) && positive_digits(version))
}

fn is_refseq_transcript(value: &str) -> bool {
    value.len() <= 32
        && value
            .strip_prefix("NM_")
            .or_else(|| value.strip_prefix("XM_"))
            .is_some_and(versioned_number)
}

fn annotated_refseq<'a>(dna: &'a DNAsequence, gene_id: &str) -> Option<&'a str> {
    let mut ids = dna
        .features()
        .iter()
        .filter(|feature| matches!(feature.kind.as_ref(), "gene" | "mRNA"))
        .flat_map(|feature| feature.qualifier_values("db_xref"))
        .flat_map(|xref| xref.split(','))
        .filter_map(|xref| xref.trim().strip_prefix("GeneID:"));
    (ids.next()? == gene_id && ids.all(|id| id == gene_id))
        .then(|| dna.version().or_else(|| dna.accession()))
        .flatten()
        .filter(|id| is_refseq_transcript(id))
}

impl Lookup {
    fn new(query: QPrimerDbQuery, picked: &[&DNAsequence]) -> Result<Self, EngineError> {
        let invalid_scope = || {
            EngineError::invalid_input(
                "qPrimerDB requires one exact organism/assembly key from its Organisms page (including a versioned GCF_ or GCA_ accession)",
            )
        };
        let key = query.organism_key.trim();
        if key.len() > 200
            || !key
                .bytes()
                .all(|byte| byte.is_ascii_alphanumeric() || matches!(byte, b'_' | b'.' | b'-'))
        {
            return Err(invalid_scope());
        }
        let (organism, assembly_key) = key.split_once("___").ok_or_else(invalid_scope)?;
        let (source, assembly_version_and_label) =
            assembly_key.split_once('_').ok_or_else(invalid_scope)?;
        let assembly_version = assembly_version_and_label
            .split('_')
            .next()
            .unwrap_or_default();
        if organism.split('_').count() < 2
            || organism.split('_').any(str::is_empty)
            || assembly_key.contains("___")
            || !matches!(source, "GCF" | "GCA")
            || !versioned_number(assembly_version)
        {
            return Err(invalid_scope());
        }
        if query.ncbi_gene_id == 0 {
            return Err(EngineError::invalid_input(
                "qPrimerDB requires a positive NCBI Gene ID",
            ));
        }
        let gene_id = query.ncbi_gene_id.to_string();
        let (refseq, binding) = if query.refseq_transcripts.is_empty() {
            let transcripts: BTreeSet<_> = picked
                .iter()
                .filter_map(|dna| annotated_refseq(dna, &gene_id))
                .map(str::to_owned)
                .collect();
            if transcripts.is_empty() {
                return Err(EngineError::invalid_input(
                    "No selected versioned RefSeq transcript carries that GeneID; provide the verified NM_/XM_ accession versions explicitly",
                ));
            }
            (transcripts, "selected_record_geneid_cross_reference")
        } else {
            if query.refseq_transcripts.len() > MAX_TRANSCRIPTS
                || query
                    .refseq_transcripts
                    .iter()
                    .any(|id| !is_refseq_transcript(id))
            {
                return Err(EngineError::invalid_input(
                    "Provide up to 32 exact versioned NM_/XM_ RefSeq accessions for the selected gene",
                ));
            }
            (
                query.refseq_transcripts.into_iter().collect(),
                "caller_supplied_refseq_versions",
            )
        };
        Ok(Self {
            organism_key: key.into(),
            organism: organism.replace('_', " "),
            assembly: format!("{source}_{assembly_version}"),
            gene_id,
            refseq,
            binding,
        })
    }

    fn form(&self) -> [(&str, &str); 4] {
        [
            ("database", "qprimerdb2"),
            ("method", "SearchOrgGenes"),
            ("orgKey", &self.organism_key),
            ("key", &self.gene_id),
        ]
    }
}

// The v2 web search supplies the CDS and pair identities in tuple-shaped fields.
// It does not supply a GeneID on each pair.
#[derive(Deserialize, PartialEq, Eq)]
struct ProviderPair {
    org_name: String,
    cds_id: [String; 2],
    primer_name: [String; 3],
    fp_seq: [String; 2],
    rp_seq: [String; 2],
    #[serde(default)]
    fp_tm: Option<String>,
    #[serde(default)]
    rp_tm: Option<String>,
    #[serde(default)]
    product_size: Option<String>,
}

fn convert_response(bytes: &[u8], lookup: &Lookup) -> Result<(PrimerLibrary, String), EngineError> {
    let rows: Vec<ProviderPair> = serde_json::from_slice(bytes).map_err(|error| {
        EngineError::invalid_input(format!("Unrecognized qPrimerDB v2 response: {error}"))
    })?;
    if rows.len() > MAX_PRIMERS / 2 {
        return Err(EngineError::invalid_input(
            "qPrimerDB response exceeds the preview pair limit",
        ));
    }
    let row_count = rows.len();
    let digest = sha256_hex_bytes(bytes);
    let mut entries = Vec::new();
    let mut first_pair_rows = BTreeMap::new();
    let mut other_refseq_rows = 0;
    for (index, row) in rows.iter().enumerate() {
        let [accession, cds_org_key] = &row.cds_id;
        if row.org_name != lookup.organism_key || cds_org_key != &lookup.organism_key {
            return Err(EngineError::invalid_input(
                "qPrimerDB returned a row for a different organism or assembly",
            ));
        }
        if !lookup.refseq.contains(accession) {
            other_refseq_rows += 1;
            continue;
        }
        let [pair_id, primer_accession, _] = &row.primer_name;
        let [forward_id, forward] = &row.fp_seq;
        let [reverse_id, reverse] = &row.rp_seq;
        let row_number = index + 1;
        let invalid =
            |reason| EngineError::invalid_input(format!("qPrimerDB row {row_number}: {reason}"));
        if primer_accession != accession {
            return Err(invalid(
                "primer-pair RefSeq accession differs from the CDS accession",
            ));
        }
        if !pair_id.starts_with(&format!("{accession}.")) {
            return Err(invalid(
                "primer-pair ID does not start with the exact CDS accession",
            ));
        }
        if forward_id.strip_suffix(".f") != Some(pair_id.as_str()) {
            return Err(invalid(
                "forward-primer ID does not match the pair ID and F role",
            ));
        }
        if reverse_id.strip_suffix(".r") != Some(pair_id.as_str()) {
            return Err(invalid(
                "reverse-primer ID does not match the pair ID and R role",
            ));
        }
        if let Some(&first_index) = first_pair_rows.get(pair_id.as_str()) {
            if row != &rows[first_index] {
                return Err(invalid("conflicting duplicate primer-pair ID"));
            }
            continue;
        }
        first_pair_rows.insert(pair_id.as_str(), index);
        let mut annotations = [
            ("provider_release".into(), "2.0".into()),
            ("provider_citation_doi".into(), CITATION.into()),
            ("organism".into(), lookup.organism.clone()),
            ("organism_key".into(), lookup.organism_key.clone()),
            ("assembly_accession".into(), lookup.assembly.clone()),
            ("query_ncbi_gene_id".into(), lookup.gene_id.clone()),
            ("target_binding".into(), lookup.binding.into()),
        ]
        .into_iter()
        .collect::<std::collections::BTreeMap<String, String>>();
        for (key, value) in [
            ("provider_forward_tm_c", &row.fp_tm),
            ("provider_reverse_tm_c", &row.rp_tm),
            ("claimed_amplicon_bp", &row.product_size),
        ] {
            if let Some(value) = value {
                annotations.insert(key.into(), value.clone());
            }
        }
        entries.push(PrimerLibraryEntry {
            name: pair_id.clone(),
            description: None,
            labels: None,
            oligos: PrimerLibraryOligos::Pair {
                forward_sequence_5_to_3: normalize_sequence(forward, row_number)?,
                reverse_sequence_5_to_3: normalize_sequence(reverse, row_number)?,
            },
            source: PrimerLibrarySource {
                kind: PrimerLibrarySourceKind::PublicDatabase,
                provider: Some("qPrimerDB".into()),
                record_id: Some(pair_id.clone()),
                claimed_target: None,
                claimed_accession: Some(accession.clone()),
                url: Some(format!("{HOME_URL}/browse?ok={}", lookup.organism_key)),
                input_sha256: Some(digest.clone()),
                annotations,
                aliases: Vec::new(),
                validation_claims: Vec::new(),
            },
        });
    }
    if entries.is_empty() {
        let message = if row_count == 0 {
            "qPrimerDB returned no rows for this organism/assembly and Gene ID"
        } else {
            "qPrimerDB returned rows, but none matched the selected exact RefSeq versions"
        };
        return Err(EngineError::new(ErrorCode::NotFound, message));
    }
    for entry in &mut entries {
        entry.source.annotations.insert(
            "other_refseq_rows_excluded".into(),
            other_refseq_rows.to_string(),
        );
    }
    Ok((
        PrimerLibrary {
            schema: PRIMER_LIBRARY_SCHEMA.into(),
            name: format!(
                "qPrimerDB {} {} Gene ID {}",
                lookup.organism, lookup.assembly, lookup.gene_id
            ),
            entries,
        },
        digest,
    ))
}

pub(super) fn fetch_library(
    query: QPrimerDbQuery,
    picked: &[&DNAsequence],
) -> Result<(PrimerLibrary, String), EngineError> {
    let lookup = Lookup::new(query, picked)?;
    let io = |error| EngineError::new(ErrorCode::Io, format!("qPrimerDB request failed: {error}"));
    let client = reqwest::blocking::Client::builder()
        .user_agent(concat!(
            "GENtle/",
            env!("CARGO_PKG_VERSION"),
            " qPrimerDB lookup"
        ))
        .connect_timeout(Duration::from_secs(8))
        .timeout(Duration::from_secs(20))
        .redirect(reqwest::redirect::Policy::none())
        .build()
        .map_err(io)?;
    let response = client
        .post(API_URL)
        .header(reqwest::header::ACCEPT, "application/json")
        .form(&lookup.form())
        .send()
        .map_err(io)?;
    if !response.status().is_success() {
        return Err(EngineError::new(
            ErrorCode::Io,
            format!("qPrimerDB returned HTTP {}", response.status()),
        ));
    }
    let mut bytes = Vec::new();
    response
        .take(MAX_FILE_BYTES + 1)
        .read_to_end(&mut bytes)
        .map_err(|error| {
            EngineError::new(
                ErrorCode::Io,
                format!("Could not read the qPrimerDB response: {error}"),
            )
        })?;
    if bytes.len() as u64 > MAX_FILE_BYTES {
        return Err(EngineError::invalid_input(
            "qPrimerDB response exceeds 512 KiB",
        ));
    }
    convert_response(&bytes, &lookup)
}

#[cfg(test)]
mod tests {
    use super::*;
    use gb_io::seq::{Feature, Location, Seq};
    use serde_json::json;

    // Invented identifiers and oligos in the observed provider field layout.
    const KEY: &str = "Synthetic_species___GCF_999999999.1_SyntheticAssembly";
    const REFSEQ: &str = "NM_999999.2";

    fn query() -> QPrimerDbQuery {
        QPrimerDbQuery {
            organism_key: KEY.into(),
            ncbi_gene_id: 999999,
            refseq_transcripts: vec![REFSEQ.into()],
        }
    }

    fn row(accession: &str, key: &str) -> serde_json::Value {
        let pair = format!("{accession}.P000000.123");
        json!({
            "org_name": key, "cds_id": [accession, key],
            "primer_name": [pair, accession, "123"],
            "fp_seq": [format!("{pair}.f"), "ACCT"],
            "rp_seq": [format!("{pair}.r"), "TAGG"],
            "fp_tm": "61.5", "rp_tm": "60.5", "product_size": "97"
        })
    }

    #[test]
    fn primer_library_qprimerdb_posts_one_scope_without_local_accessions_or_sequence() {
        let lookup = Lookup::new(query(), &[]).unwrap();
        assert_eq!(
            lookup.form(),
            [
                ("database", "qprimerdb2"),
                ("method", "SearchOrgGenes"),
                ("orgKey", KEY),
                ("key", "999999")
            ]
        );
        for invalid in [
            "Synthetic_species",
            "Synthetic_species___GCF_999999999",
            "a,b___GCF_9.1",
            "https://example.test/",
        ] {
            let mut request = query();
            request.organism_key = invalid.into();
            assert!(Lookup::new(request, &[]).is_err());
        }
        let mut request = query();
        request.refseq_transcripts = vec!["NM_999999".into()];
        assert!(Lookup::new(request, &[]).is_err());
    }

    #[test]
    fn primer_library_qprimerdb_only_infers_refseq_from_unambiguous_gene_cross_reference() {
        let mut seq = Seq::empty();
        seq.seq = b"ACGACCTAACG".to_vec();
        seq.version = Some(REFSEQ.into());
        seq.features.push(Feature {
            kind: "gene".into(),
            location: Location::simple_range(0, 10),
            qualifiers: vec![("db_xref".into(), Some("GeneID:999999".into()))],
        });
        let dna = DNAsequence::from_genbank_seq(seq.clone());
        let mut request = query();
        request.refseq_transcripts.clear();
        let lookup = Lookup::new(request.clone(), &[&dna]).unwrap();
        assert!(lookup.refseq.contains(REFSEQ));
        assert_eq!(lookup.binding, "selected_record_geneid_cross_reference");
        assert!(Lookup::new(request.clone(), &[]).is_err());
        seq.features[0]
            .qualifiers
            .push(("db_xref".into(), Some("GeneID:999998".into())));
        assert!(Lookup::new(request, &[&DNAsequence::from_genbank_seq(seq)]).is_err());
    }

    #[test]
    fn primer_library_qprimerdb_admits_only_exact_cds_versions_and_keeps_source_claims() {
        let lookup = Lookup::new(query(), &[]).unwrap();
        let bytes =
            serde_json::to_vec(&json!([row(REFSEQ, KEY), row("NM_999999.1", KEY)])).unwrap();
        let (library, digest) = convert_response(&bytes, &lookup).unwrap();
        assert_eq!(digest, sha256_hex_bytes(&bytes));
        assert_eq!(library.entries.len(), 1);
        let entry = &library.entries[0];
        assert_eq!(entry.source.kind, PrimerLibrarySourceKind::PublicDatabase);
        assert_eq!(entry.source.claimed_accession.as_deref(), Some(REFSEQ));
        assert_eq!(entry.source.annotations["query_ncbi_gene_id"], "999999");
        assert_eq!(
            entry.source.annotations["assembly_accession"],
            "GCF_999999999.1"
        );
        assert_eq!(entry.source.annotations["other_refseq_rows_excluded"], "1");
        assert_eq!(entry.source.annotations["provider_forward_tm_c"], "61.5");
        assert!(entry.source.validation_claims.is_empty());
        assert_eq!(
            entry.oligos,
            PrimerLibraryOligos::Pair {
                forward_sequence_5_to_3: "ACCT".into(),
                reverse_sequence_5_to_3: "TAGG".into()
            }
        );
    }

    #[test]
    fn primer_library_qprimerdb_distinguishes_empty_wrong_scope_and_malformed_replies() {
        let lookup = Lookup::new(query(), &[]).unwrap();
        let error = |value| {
            convert_response(&serde_json::to_vec(&value).unwrap(), &lookup)
                .unwrap_err()
                .message
        };
        assert!(error(json!([])).contains("no rows"));
        assert!(error(json!([row("NM_999999.1", KEY)])).contains("none matched"));
        assert!(
            error(json!([row(REFSEQ, "Other_species___GCF_2.1")])).contains("different organism")
        );
        assert!(error(json!({"error":"upstream failure"})).contains("Unrecognized"));
    }

    #[test]
    fn primer_library_qprimerdb_collapses_only_identical_pair_rows() {
        let lookup = Lookup::new(query(), &[]).unwrap();
        let first = row(REFSEQ, KEY);
        let mut second = row(REFSEQ, KEY);
        let second_id = format!("{REFSEQ}.P000001.124");
        second["primer_name"] = json!([second_id, REFSEQ, "124"]);
        second["fp_seq"][0] = json!(format!("{second_id}.f"));
        second["rp_seq"][0] = json!(format!("{second_id}.r"));
        let rows = json!([first, row("NM_999999.1", KEY), second, first]);
        let bytes = serde_json::to_vec(&rows).unwrap();
        let (library, digest) = convert_response(&bytes, &lookup).unwrap();
        assert_eq!(library.entries.len(), 2);
        assert_eq!(
            library.entries[0].name,
            first["primer_name"][0].as_str().unwrap()
        );
        assert_eq!(library.entries[1].name, second_id);
        assert_eq!(digest, sha256_hex_bytes(&bytes));
        for entry in &library.entries {
            assert_eq!(entry.source.input_sha256.as_deref(), Some(digest.as_str()));
            assert_eq!(entry.source.claimed_accession.as_deref(), Some(REFSEQ));
            assert_eq!(entry.source.annotations["organism_key"], KEY);
            assert_eq!(entry.source.annotations["other_refseq_rows_excluded"], "1");
        }

        let mut conflict = first.clone();
        conflict["rp_seq"][1] = json!("AACC");
        let bytes = serde_json::to_vec(&json!([first, conflict])).unwrap();
        let error = convert_response(&bytes, &lookup).unwrap_err();
        assert_eq!(
            error.message,
            "qPrimerDB row 2: conflicting duplicate primer-pair ID"
        );
    }

    #[test]
    fn primer_library_qprimerdb_identifies_the_exact_invalid_pair_binding() {
        let lookup = Lookup::new(query(), &[]).unwrap();
        for (field, slot, replacement, reason) in [
            (
                "primer_name",
                1,
                "NM_999999.1",
                "primer-pair RefSeq accession differs from the CDS accession",
            ),
            (
                "primer_name",
                0,
                "NM_999999.1.P000000.123",
                "primer-pair ID does not start with the exact CDS accession",
            ),
            (
                "fp_seq",
                0,
                "NM_999999.2.P000000.123.r",
                "forward-primer ID does not match the pair ID and F role",
            ),
            (
                "rp_seq",
                0,
                "NM_999999.2.P000000.123.f",
                "reverse-primer ID does not match the pair ID and R role",
            ),
        ] {
            let mut invalid = row(REFSEQ, KEY);
            invalid[field][slot] = json!(replacement);
            let bytes = serde_json::to_vec(&json!([row("NM_999999.1", KEY), invalid])).unwrap();
            let error = convert_response(&bytes, &lookup).unwrap_err();
            assert_eq!(error.message, format!("qPrimerDB row 2: {reason}"));
        }
    }
}
