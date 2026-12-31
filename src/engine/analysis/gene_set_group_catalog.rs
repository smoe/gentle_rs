//! Offline multi-list inputs for G2. Parse once and resolve against one immutable index.

use super::*;
use gentle_protocol::gene_set_background::GeneSetBackgroundSource;
use gentle_protocol::gene_set_groups::{GeneSetGroup, GeneSetGroupCatalog, GeneSetMemberKind};
use std::collections::BTreeMap;

#[derive(Default)]
struct List {
    label: Option<String>,
    members: Vec<String>,
    metadata: GeneSetDirectListCacheMetadata,
    warnings: Vec<String>,
}

fn token<'a>(s: &'a str, field: &str) -> Result<&'a str, EngineError> {
    if s.is_empty() || s.trim() != s || s.chars().any(char::is_control) {
        return Err(EngineError::invalid_input(format!(
            "Invalid or empty catalog {field}"
        )));
    }
    Ok(s)
}

fn merge(field: &str, into: &mut Option<String>, value: Option<&str>) -> Result<(), EngineError> {
    if let Some(value) = value.filter(|v| !v.trim().is_empty()) {
        let value = token(value, field)?;
        if into.as_deref().is_some_and(|existing| existing != value) {
            return Err(EngineError::invalid_input(format!(
                "Conflicting catalog {field}"
            )));
        }
        if into.is_none() {
            *into = Some(value.into());
        }
    }
    Ok(())
}

impl List {
    fn declarations(&mut self, value: &Value) -> Result<(), EngineError> {
        let m = GentleEngine::gene_set_direct_list_metadata_from_value(value, &mut self.warnings);
        let target = &mut self.metadata;
        merge(
            "provider_id",
            &mut target.provider_id,
            m.provider_id.as_deref(),
        )?;
        merge(
            "provider_version",
            &mut target.provider_version,
            m.provider_version.as_deref(),
        )?;
        merge("taxon_id", &mut target.taxon_id, m.taxon_id.as_deref())?;
        merge("organism", &mut target.organism, m.organism.as_deref())?;
        merge(
            "symbol_namespace",
            &mut target.symbol_namespace,
            m.symbol_namespace.as_deref(),
        )?;
        merge(
            "cache_version",
            &mut target.cache_version,
            m.cache_version.as_deref(),
        )?;
        target.merge_missing_from(&m);
        Ok(())
    }
}

type Lists = BTreeMap<String, List>;

fn json_lists(text: &str, column: &str) -> Result<Lists, EngineError> {
    let root: Value = serde_json::from_str(text)
        .map_err(|e| EngineError::invalid_input(format!("Invalid group catalog JSON: {e}")))?;
    if root
        .get("schema")
        .is_some_and(|s| s.as_str() != Some(GENE_SET_DIRECT_LIST_CACHE_SCHEMA))
    {
        return Err(EngineError::invalid_input(
            "Expected a direct-list catalog schema",
        ));
    }
    let rows = match root.get("lists") {
        Some(Value::Array(rows)) if root.get("members").is_none() => rows.as_slice(),
        None => std::slice::from_ref(&root),
        _ => {
            return Err(EngineError::invalid_input(
                "Expected lists[] or one named members[] list",
            ));
        }
    };
    let mut lists = Lists::new();
    for row in rows {
        let id = token(
            row.get("id")
                .or_else(|| row.get("list_id"))
                .and_then(Value::as_str)
                .unwrap_or_default(),
            "list ID",
        )?;
        let mut list = List {
            label: GentleEngine::gene_set_direct_list_string(row, &["label", "list_label"]),
            ..Default::default()
        };
        list.declarations(&root)?;
        if root.get("lists").is_some() {
            list.declarations(row)?;
        }
        let members = row
            .get("members")
            .and_then(Value::as_array)
            .ok_or_else(|| EngineError::invalid_input(format!("Missing members[] for {id}")))?;
        for member in members {
            let raw = member
                .as_str()
                .or_else(|| member.get(column).and_then(Value::as_str))
                .ok_or_else(|| {
                    EngineError::invalid_input(format!("Expected {column} strings in {id}"))
                })?;
            list.members.push(token(raw, column)?.to_owned());
        }
        if lists.insert(id.to_owned(), list).is_some() {
            return Err(EngineError::invalid_input(format!(
                "Duplicate catalog list ID: {id}"
            )));
        }
    }
    Ok(lists)
}

fn delimited_lists(text: &str, delimiter: u8, column: &str) -> Result<Lists, EngineError> {
    let invalid = |e: csv::Error| EngineError::invalid_input(format!("Invalid catalog row: {e}"));
    let mut reader = csv::ReaderBuilder::new()
        .delimiter(delimiter)
        .from_reader(text.as_bytes());
    let headers = reader.headers().map_err(invalid)?.clone();
    if headers.iter().collect::<BTreeSet<_>>().len() != headers.len() {
        return Err(EngineError::invalid_input("Duplicate catalog columns"));
    }
    let required = |key: &str| {
        headers
            .iter()
            .position(|v| v == key)
            .ok_or_else(|| EngineError::invalid_input(format!("Missing catalog column: {key}")))
    };
    let id_col = required("list_id")?;
    let member_col = required(column)?;
    let label_col = headers.iter().position(|v| v == "list_label");
    let mut lists = Lists::new();
    for row in reader.records() {
        let row = row.map_err(invalid)?;
        let id = token(&row[id_col], "list ID")?;
        let list = lists.entry(id.to_owned()).or_default();
        list.members
            .push(token(&row[member_col], column)?.to_owned());
        merge(
            "list_label",
            &mut list.label,
            label_col.and_then(|i| row.get(i)),
        )?;
        if headers.len() > 2 {
            let fields = headers
                .iter()
                .zip(row.iter())
                .map(|(key, value)| (key.to_owned(), Value::String(value.to_owned())))
                .collect();
            list.declarations(&Value::Object(fields))?;
        }
    }
    Ok(lists)
}

fn gmt_lists(text: &str) -> Result<Lists, EngineError> {
    let mut lists = Lists::new();
    for (i, line) in text.lines().enumerate() {
        if line.is_empty() {
            continue;
        }
        let mut fields = line.split('\t');
        let id = token(fields.next().unwrap_or_default(), "GMT list ID")?;
        let description = fields.next().ok_or_else(|| {
            EngineError::invalid_input(format!("Missing GMT description column on line {}", i + 1))
        })?;
        // Even a URL in column two is just a label. Never dereference it.
        let list = List {
            label: (!description.is_empty()).then(|| description.to_owned()),
            members: fields
                .map(|v| token(v, "GMT member").map(str::to_owned))
                .collect::<Result<_, _>>()?,
            ..Default::default()
        };
        if lists.insert(id.to_owned(), list).is_some() {
            return Err(EngineError::invalid_input(format!(
                "Duplicate GMT list ID: {id}"
            )));
        }
    }
    Ok(lists)
}

/// Shared with local contrast selection. Never discard a second matching locus.
pub(super) fn exact_lookup(
    genes: &[IndexedGeneRow],
    kind: GeneSetMemberKind,
) -> BTreeMap<&str, Vec<&IndexedGeneRow>> {
    let mut lookup = BTreeMap::<&str, Vec<&IndexedGeneRow>>::new();
    for gene in genes {
        let key = match kind {
            GeneSetMemberKind::Symbol => gene.record.gene_name.as_deref(),
            GeneSetMemberKind::GeneId => gene.record.gene_id.as_deref(),
        };
        if let Some(key) = key {
            lookup.entry(key).or_default().push(gene);
        }
    }
    lookup
}

impl GentleEngine {
    pub(crate) fn resolve_group_catalog(
        request: &GeneSetGroupCatalog,
    ) -> Result<Vec<GeneSetGroup>, EngineError> {
        token(&request.provider_id, "provider ID")?;
        token(&request.provider_version, "provider version")?;
        let column = match request.member_kind {
            GeneSetMemberKind::Symbol => "symbol",
            GeneSetMemberKind::GeneId => "gene_id",
        };
        if let Some(id) = &request.genome_id {
            token(id, "genome ID")?;
        } else if request.member_kind == GeneSetMemberKind::Symbol
            || request.cache_dir.is_some()
            || request.genome_catalog_path.is_some()
        {
            return Err(EngineError::invalid_input(
                "Specify a prepared genome for symbol lookup or genome options",
            ));
        }
        let path = Path::new(&request.path);
        let extension = path
            .extension()
            .and_then(|v| v.to_str())
            .unwrap_or_default()
            .to_ascii_lowercase();
        let raw = std::fs::read_to_string(path).map_err(|e| {
            EngineError::invalid_input(format!("Cannot read local group catalog: {e}"))
        })?;
        let digest = crate::digest_utils::sha256_prefixed_str(&raw);
        let text = raw.strip_prefix('\u{feff}').unwrap_or(&raw);
        let mut lists = match extension.as_str() {
            "gmt" => gmt_lists(text)?,
            "json" => json_lists(text, column)?,
            "tsv" => delimited_lists(text, b'\t', column)?,
            "csv" => delimited_lists(text, b',', column)?,
            _ => {
                return Err(EngineError::invalid_input(
                    "Expected a .gmt, .json, .tsv or .csv group catalog",
                ));
            }
        };
        if lists.is_empty() || lists.values().any(|list| list.members.is_empty()) {
            return Err(EngineError::invalid_input(
                "Empty catalog or group without members",
            ));
        }
        let selected = if request.list_ids.is_empty() {
            lists.keys().cloned().collect()
        } else {
            request.list_ids.clone()
        };
        let (reference, genes) = Self::gene_set_load_genome_genes(
            request.genome_id.as_deref(),
            request.genome_catalog_path.as_deref(),
            request.cache_dir.as_deref(),
        )?;
        let lookup = exact_lookup(&genes, request.member_kind);
        let mut groups = Vec::with_capacity(selected.len());
        for id in selected {
            let mut list = lists.remove(&id).ok_or_else(|| {
                EngineError::invalid_input(format!("Unknown or repeated catalog list ID: {id}"))
            })?;
            let m = &mut list.metadata;
            merge(
                "provider_id",
                &mut m.provider_id,
                Some(&request.provider_id),
            )?;
            merge(
                "provider_version",
                &mut m.provider_version,
                Some(&request.provider_version),
            )?;
            merge("organism", &mut m.organism, request.organism.as_deref())?;
            merge("taxon_id", &mut m.taxon_id, request.taxon_id.as_deref())?;
            merge(
                "symbol_namespace",
                &mut m.symbol_namespace,
                request.symbol_namespace.as_deref(),
            )?;
            let mut report = GeneSetResolutionReport {
                schema: GENE_SET_RESOLUTION_SCHEMA.into(),
                requested_member_count: list.members.len(),
                warnings: list.warnings,
                review_status: m.review_status.unwrap_or_default(),
                producer: Some(GeneSetProducerProvenance {
                    producer_kind: GeneSetProducerKind::DirectGeneList,
                    provider_id: request.provider_id.clone(),
                    provider_version: Some(request.provider_version.clone()),
                    provider_label: m.provider_label.clone(),
                    cache_path: Some(request.path.clone()),
                    cache_digest: Some(digest.clone()),
                    cache_version: m.cache_version.clone(),
                    cache_id: m.cache_id.clone(),
                    ..Default::default()
                }),
                query_metadata: Some(GeneSetProducerQueryMetadata {
                    query_kind: format!("local_{extension}_{column}"),
                    query_id: Some(id.clone()),
                    query_label: list.label,
                    symbol_namespace: m.symbol_namespace.clone(),
                    organism: m.organism.clone(),
                    taxon_id: m.taxon_id.clone(),
                    filters: m.filters.clone(),
                }),
                ..Default::default()
            };
            reference.attach(&mut report)?;
            merge("organism", &mut report.organism, m.organism.as_deref())?;
            merge("taxon_id", &mut report.taxon_id, m.taxon_id.as_deref())?;
            report.symbol_namespace = m.symbol_namespace.clone();
            report
                .ensure_default_biological_context()
                .map_err(|e| EngineError::invalid_input(e.to_string()))?;
            let mut seen = BTreeSet::new();
            for value in &list.members {
                if !seen.insert(value) {
                    continue;
                }
                if reference.evidence.is_none() {
                    // This path accepts only explicitly declared gene IDs, never symbols.
                    report.resolved_members.push(GeneSetResolvedMember {
                        gene_id: Some(value.clone()),
                        dedup_key: format!("gene_id:{value}"),
                        ..Default::default()
                    });
                    continue;
                }
                let matches = lookup
                    .get(value.as_str())
                    .map(Vec::as_slice)
                    .unwrap_or_default();
                if let [row] = matches {
                    report
                        .resolved_members
                        .push(Self::gene_set_member_from_indexed_gene(
                            row,
                            None,
                            None,
                            vec![],
                            vec![],
                        ));
                } else {
                    report.unresolved_members.push(GeneSetUnresolvedMember {
                        query: value.clone(),
                        reason: if matches.is_empty() {
                            format!("No exact {column} match in the prepared index")
                        } else {
                            format!("Ambiguous {column}: {} matching loci", matches.len())
                        },
                        source_kind: "direct_gene_list".into(),
                        source_id: Some(id.clone()),
                    });
                }
            }
            report.request = GeneSetRequest::ExplicitMembers {
                members: list.members,
            };
            Self::gene_set_sort_members(&mut report.resolved_members);
            report.resolved_member_count = report.resolved_members.len();
            report.unresolved_member_count = report.unresolved_members.len();
            groups.push(GeneSetGroup {
                label: id,
                source: GeneSetBackgroundSource::Report(Box::new(report)),
            });
        }
        Ok(groups)
    }
}
