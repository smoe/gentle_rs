//! Derive both comparison operands from one local, already fitted limma contrast.

use super::*;
use crate::digest_utils::sha256_prefixed_str;
use gentle_protocol::gene_set_background::GeneSetBackgroundSource as Source;
use gentle_protocol::gene_set_groups::{
    GENE_SET_LIMMA_SCHEMA, GeneSetGroupsReport, GeneSetLimmaEvidence, GeneSetLimmaRequest,
    GeneSetMemberKind, LimmaDirection, LimmaFeature, LimmaFeatureStatus as Status, LimmaGeneColumn,
};
use std::collections::BTreeMap;

#[cfg(test)]
#[path = "gene_set_limma_tests.rs"]
mod tests;

fn validate(r: &GeneSetLimmaRequest) -> Result<(), EngineError> {
    let valid = |v: &str| !v.is_empty() && v.trim() == v && !v.chars().any(char::is_control);
    if !valid(&r.contrast)
        || r.contrast_path.trim().is_empty()
        || r.annotation_path.trim().is_empty()
        || !r.min_abs_logfc.is_finite()
        || r.min_abs_logfc < 0.0
        || !(0.0..=1.0).contains(&r.max_adj_p)
    {
        return Err(EngineError::invalid_input(
            "Supply both local TSVs, a contrast name, finite min_abs_logfc >= 0 and max_adj_p in [0,1]",
        ));
    }
    if r.genome_id.as_deref().is_some_and(|s| !valid(s))
        || (r.genome_id.is_none()
            && (r.gene_column == LimmaGeneColumn::GeneSymbol
                || r.genome_catalog_path.is_some()
                || r.cache_dir.is_some()))
    {
        return Err(EngineError::invalid_input(
            "A prepared genome is required for gene_symbol or genome options",
        ));
    }
    Ok(())
}

fn read_tsv(
    path: &str,
    required: &[&str],
    mut visit: impl FnMut(&str, &csv::StringRecord, &[usize], Option<usize>) -> Result<(), EngineError>,
) -> Result<String, EngineError> {
    let raw = std::fs::read_to_string(path)
        .map_err(|e| EngineError::invalid_input(format!("Cannot read local TSV {path}: {e}")))?;
    let bad = |e: csv::Error| EngineError::invalid_input(format!("Invalid TSV {path}: {e}"));
    // probe_regions_oligo.R writes unquoted TSV with NA as an empty field.
    let mut reader = csv::ReaderBuilder::new()
        .delimiter(b'\t')
        .quoting(false)
        .from_reader(raw.trim_start_matches('\u{feff}').as_bytes());
    let header = reader.headers().map_err(bad)?;
    if header.iter().collect::<BTreeSet<_>>().len() != header.len() {
        return Err(EngineError::invalid_input(format!(
            "Duplicate column in {path}"
        )));
    }
    let column = |key: &str| {
        header
            .iter()
            .position(|v| v == key)
            .ok_or_else(|| EngineError::invalid_input(format!("Missing {key} column in {path}")))
    };
    let key = column("feature_id")?;
    let fields = required
        .iter()
        .map(|name| column(name))
        .collect::<Result<Vec<_>, _>>()?;
    let assignment = header.iter().position(|v| v == "geneassignment");
    let mut count = 0;
    for record in reader.records() {
        let row = record.map_err(bad)?;
        let id = &row[key];
        if id.is_empty() || id.trim() != id || id.chars().any(char::is_control) {
            return Err(EngineError::invalid_input(format!(
                "Invalid feature_id in {path}"
            )));
        }
        visit(id, &row, &fields, assignment)?;
        count += 1;
    }
    if count == 0 {
        return Err(EngineError::invalid_input(format!(
            "No data rows in {path}"
        )));
    }
    Ok(sha256_prefixed_str(&raw))
}

fn number(value: &str, id: &str, field: &str) -> Result<Option<f64>, EngineError> {
    if matches!(value, "" | "NA") {
        return Ok(None);
    }
    value
        .parse::<f64>()
        .ok()
        .filter(|v| v.is_finite() && (field != "adj.P.Val" || (0.0..=1.0).contains(v)))
        .map(Some)
        .ok_or_else(|| EngineError::invalid_input(format!("Invalid {field} for feature {id}")))
}

#[derive(Default)]
struct Join {
    values: Option<(Option<f64>, Option<f64>)>,
    tokens: BTreeSet<String>,
    incomplete: bool,
    multiple: bool,
}

impl Join {
    fn annotate(&mut self, value: &str, original: Option<&str>, column: LimmaGeneColumn) {
        if matches!(value, "" | "NA" | "---") {
            self.incomplete = true;
        } else {
            self.multiple |= value.contains([';', ',', '|'])
                || value.contains("//")
                || value.chars().any(char::is_whitespace);
            self.tokens.insert(value.into());
        }
        // The helper's first_gene_symbol() discards later NetAffx assignments.
        // Never promote that display shortcut to an unambiguous mapping.
        if let Some(raw) = original.filter(|s| !matches!(*s, "" | "NA" | "---")) {
            let symbols = GentleEngine::netaffx_assignment_symbols(raw);
            self.multiple |= symbols.len() > 1;
            if column == LimmaGeneColumn::GeneSymbol {
                self.tokens.extend(symbols.into_iter().map(str::to_owned));
            }
        }
    }
}

fn call(r: &GeneSetLimmaRequest, fc: f64, adj_p: f64) -> Status {
    if adj_p > r.max_adj_p || fc.abs() < r.min_abs_logfc || fc == 0.0 {
        Status::BelowThreshold
    } else if fc > 0.0 {
        Status::Up
    } else {
        Status::Down
    }
}

fn join(
    r: &GeneSetLimmaRequest,
    by_id: &BTreeMap<&str, Vec<&IndexedGeneRow>>,
    by_symbol: Option<&BTreeMap<&str, Vec<&IndexedGeneRow>>>,
) -> Result<GeneSetLimmaEvidence, EngineError> {
    let mut rows = BTreeMap::<String, Join>::new();
    let contrast_sha256 = read_tsv(
        &r.contrast_path,
        &["logFC", "adj.P.Val"],
        |id, row, fields, _| {
            let entry = rows.entry(id.into()).or_default();
            if entry.values.is_some() {
                return Err(EngineError::invalid_input(format!(
                    "Duplicate limma feature_id: {id}"
                )));
            }
            entry.values = Some((
                number(&row[fields[0]], id, "logFC")?,
                number(&row[fields[1]], id, "adj.P.Val")?,
            ));
            Ok(())
        },
    )?;
    let column = match r.gene_column {
        LimmaGeneColumn::GeneId => "gene_id",
        LimmaGeneColumn::GeneSymbol => "gene_symbol",
    };
    let annotation_sha256 = read_tsv(
        &r.annotation_path,
        &[column],
        |id, row, fields, assignment| {
            rows.entry(id.into()).or_default().annotate(
                &row[fields[0]],
                assignment.and_then(|i| row.get(i)),
                r.gene_column,
            );
            Ok(())
        },
    )?;
    let lookup = by_symbol.unwrap_or(by_id);
    let mut features = Vec::with_capacity(rows.len());
    for (feature_id, row) in rows {
        let (log_fc, adj_p) = row.values.unwrap_or_default();
        let annotations: Vec<_> = row.tokens.into_iter().collect();
        let mapping = match annotations.as_slice() {
            [] => Err(Status::MissingAnnotation),
            [token] if !row.incomplete && !row.multiple => {
                if r.genome_id.is_none() {
                    Ok(token.clone())
                } else {
                    match lookup
                        .get(token.as_str())
                        .map(Vec::as_slice)
                        .unwrap_or_default()
                    {
                        [] => Err(Status::UnknownGene),
                        [gene] => gene
                            .record
                            .gene_id
                            .clone()
                            .filter(|id| !id.trim().is_empty())
                            .ok_or(Status::UnknownGene)
                            .and_then(|id| match by_id.get(id.as_str()).map(Vec::len) {
                                Some(1) => Ok(id),
                                _ => Err(Status::AmbiguousGene),
                            }),
                        _ => Err(Status::AmbiguousGene),
                    }
                }
            }
            _ => Err(Status::AmbiguousAnnotation),
        };
        let status = match (row.values, &mapping) {
            (None, _) => Status::AnnotationOnly,
            (Some((Some(fc), Some(p))), Ok(_)) => call(r, fc, p),
            (Some((Some(_), Some(_))), Err(reason)) => *reason,
            _ => Status::MissingMeasurement,
        };
        features.push(LimmaFeature {
            feature_id,
            annotations,
            gene_id: mapping.ok(),
            log_fc,
            adj_p,
            status,
        });
    }
    Ok(GeneSetLimmaEvidence {
        schema: GENE_SET_LIMMA_SCHEMA.into(),
        request: r.clone(),
        contrast_sha256,
        annotation_sha256,
        features,
        excluded_feature_count: 0,
        multi_feature_gene_ids: vec![],
        conflicting_gene_ids: vec![],
    })
}

#[derive(Default)]
struct Decisions {
    background: Vec<String>,
    selected: Vec<String>,
    conflicts: Vec<String>,
    multiple: Vec<String>,
    excluded: usize,
    review: usize,
}

fn decisions(data: &GeneSetLimmaEvidence) -> Result<Decisions, EngineError> {
    let mut out = Decisions::default();
    let mut genes = BTreeMap::<&str, (usize, bool, bool)>::new();
    let invalid = || EngineError::invalid_input("Inconsistent limma evidence");
    for feature in &data.features {
        if feature.feature_id.trim().is_empty()
            || feature.adj_p.is_some_and(|p| !(0.0..=1.0).contains(&p))
            || feature.log_fc.is_some_and(|fc| !fc.is_finite())
        {
            return Err(invalid());
        }
        match feature.status {
            Status::Up | Status::Down | Status::BelowThreshold => {
                let id = feature.gene_id.as_deref().ok_or_else(invalid)?;
                let fc = feature.log_fc.ok_or_else(invalid)?;
                let p = feature.adj_p.ok_or_else(invalid)?;
                if call(&data.request, fc, p) != feature.status {
                    return Err(invalid());
                }
                let (count, up, down) = genes.entry(id).or_default();
                *count += 1;
                *up |= feature.status == Status::Up;
                *down |= feature.status == Status::Down;
            }
            status => {
                let complete = feature.log_fc.is_some() && feature.adj_p.is_some();
                let consistent = match status {
                    Status::MissingMeasurement => !complete,
                    Status::AnnotationOnly => feature.log_fc.is_none() && feature.adj_p.is_none(),
                    _ => complete && feature.gene_id.is_none(),
                };
                if !consistent {
                    return Err(invalid());
                }
                out.excluded += 1;
                if status != Status::MissingMeasurement {
                    out.review += 1;
                }
            }
        }
    }
    for (id, (count, up, down)) in genes {
        out.background.push(id.to_owned());
        if count > 1 {
            out.multiple.push(id.to_owned());
        }
        if up && down {
            out.conflicts.push(id.to_owned());
        } else if match data.request.direction {
            LimmaDirection::Up => up,
            LimmaDirection::Down => down,
        } {
            out.selected.push(id.to_owned());
        }
    }
    Ok(out)
}

fn input_digest(data: &GeneSetLimmaEvidence) -> Result<String, EngineError> {
    let binding = serde_json::to_string(&(
        &data.schema,
        &data.request,
        &data.contrast_sha256,
        &data.annotation_sha256,
    ))
    .map_err(|e| EngineError::invalid_input(e.to_string()))?;
    Ok(sha256_prefixed_str(&binding))
}

impl GentleEngine {
    /// Keep every NetAffx assignment when checking a displayed gene symbol.
    pub(crate) fn netaffx_assignment_symbols(raw: &str) -> BTreeSet<&str> {
        raw.split("///")
            .map(|entry| entry.split("//").nth(1).unwrap_or(entry).trim())
            .collect()
    }

    pub(crate) fn limma_operands(
        r: &GeneSetLimmaRequest,
    ) -> Result<(Source, Source, Box<GeneSetLimmaEvidence>), EngineError> {
        validate(r)?;
        let (reference, genes) = Self::gene_set_load_genome_genes(
            r.genome_id.as_deref(),
            r.genome_catalog_path.as_deref(),
            r.cache_dir.as_deref(),
        )?;
        let by_id = group_catalog::exact_lookup(&genes, GeneSetMemberKind::GeneId);
        let by_symbol = (r.gene_column == LimmaGeneColumn::GeneSymbol)
            .then(|| group_catalog::exact_lookup(&genes, GeneSetMemberKind::Symbol));
        let mut data = join(r, &by_id, by_symbol.as_ref())?;
        let result = decisions(&data)?;
        data.excluded_feature_count = result.excluded;
        data.multi_feature_gene_ids = result.multiple;
        data.conflicting_gene_ids = result.conflicts;
        let digest = input_digest(&data)?;
        let mut warnings = Vec::new();
        if result.review > 0 {
            warnings.push(format!(
                "Review {} unmatched or ambiguous limma/annotation features",
                result.review
            ));
        }
        if !data.conflicting_gene_ids.is_empty() {
            warnings.push(format!(
                "Review {} genes with opposing qualifying features",
                data.conflicting_gene_ids.len()
            ));
        }
        let operand = |role: &str, members: Vec<String>| {
            let mut report = GeneSetResolutionReport {
                schema: GENE_SET_RESOLUTION_SCHEMA.into(),
                op_id: Some(format!("limma:{role}:{digest}")),
                requested_member_count: members.len(),
                resolved_member_count: members.len(),
                resolved_members: members
                    .iter()
                    .map(|id| {
                        if let Some([gene]) = by_id.get(id.as_str()).map(Vec::as_slice) {
                            Self::gene_set_member_from_indexed_gene(
                                gene,
                                None,
                                None,
                                vec![],
                                vec![],
                            )
                        } else {
                            GeneSetResolvedMember {
                                gene_id: Some(id.clone()),
                                dedup_key: format!("gene_id:{id}"),
                                ..Default::default()
                            }
                        }
                    })
                    .collect(),
                request: GeneSetRequest::ExplicitMembers { members },
                warnings: warnings.clone(),
                ..Default::default()
            };
            reference.attach(&mut report)?;
            Ok::<_, EngineError>(Source::Report(Box::new(report)))
        };
        Ok((
            operand("selected", result.selected)?,
            operand("assayed", result.background)?,
            Box::new(data),
        ))
    }

    /// Check saved feature decisions against both lists without opening any source files.
    pub fn consistent_limma_evidence(report: &GeneSetGroupsReport) -> bool {
        let Some(data) = &report.limma else {
            return !report.groups.is_empty();
        };
        if data.schema != GENE_SET_LIMMA_SCHEMA
            || validate(&data.request).is_err()
            || data.features.is_empty()
            || !data
                .features
                .windows(2)
                .all(|pair| pair[0].feature_id < pair[1].feature_id)
        {
            return false;
        }
        let Ok(result) = decisions(data) else {
            return false;
        };
        let Ok(digest) = input_digest(data) else {
            return false;
        };
        let check = &report.background_check;
        check.foreground.resolution_id == format!("limma:selected:{digest}")
            && check.background.resolution_id == format!("limma:assayed:{digest}")
            && check.foreground.distinct_gene_id_count == result.selected.len()
            && check.background.distinct_gene_id_count == result.background.len()
            && result.background == report.background_gene_ids
            && report
                .background_check
                .id_overlap
                .as_ref()
                .is_some_and(|ids| {
                    ids.shared_gene_ids == result.selected
                        && ids.foreground_only_gene_ids.is_empty()
                })
            && result.excluded == data.excluded_feature_count
            && result.multiple == data.multi_feature_gene_ids
            && result.conflicts == data.conflicting_gene_ids
            && ((result.review == 0 && result.conflicts.is_empty())
                || (report.background_check.needs_review
                    && report.groups.iter().all(|g| g.needs_review)))
    }
}
