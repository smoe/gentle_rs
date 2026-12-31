//! Compare named gene groups with one audited foreground and background.

use super::{
    AuditedBackground, AuditedSet, EngineError, GeneSetBackgroundSource, GeneSetContextComparison,
    GentleEngine, Symbols, check_compare_policy, compare_contexts,
};
use gentle_protocol::gene_set_groups::{
    GENE_SET_GROUPS_SCHEMA, GeneSetEnrichmentMethod, GeneSetEnrichmentStatistics,
    GeneSetEnrichmentStatus, GeneSetGroup, GeneSetGroupCatalog, GeneSetGroupFormat,
    GeneSetGroupOverlap, GeneSetGroupRow, GeneSetGroupStatus, GeneSetGroupsReport,
    GeneSetLimmaEvidence, LimmaDirection,
};
use std::collections::{BTreeMap, BTreeSet};

#[path = "gene_set_enrichment.rs"]
mod enrichment;

impl GentleEngine {
    /// Accept exactly one pair of operands, either explicit or derived together from limma.
    pub(crate) fn inspect_group_request(
        &self,
        operation: &crate::engine::Operation,
    ) -> Result<GeneSetGroupsReport, EngineError> {
        let crate::engine::Operation::InspectGeneSetGroups {
            foreground,
            background,
            limma,
            groups,
            catalog,
            enrichment,
            format,
        } = operation
        else {
            return Err(EngineError::invalid_input("Expected InspectGeneSetGroups"));
        };
        match (foreground, background, limma) {
            (Some(fg), Some(bg), None) => self.compare_gene_set_groups(
                fg,
                bg,
                groups,
                catalog.as_deref(),
                *enrichment,
                *format,
            ),
            (None, None, Some(request)) => {
                if groups.is_empty()
                    && catalog.is_none()
                    && (enrichment.is_some() || *format == GeneSetGroupFormat::Tsv)
                {
                    return Err(EngineError::invalid_input(
                        "Supply groups for enrichment or group TSV output",
                    ));
                }
                let (fg, bg, evidence) = Self::limma_operands(request)?;
                self.compare_group_inputs(
                    (&fg, &bg),
                    groups,
                    catalog.as_deref(),
                    *enrichment,
                    *format,
                    Some(evidence),
                )
            }
            _ => Err(EngineError::invalid_input(
                "Choose foreground and background together, or limma alone",
            )),
        }
    }

    /// Resolve a local catalog once, then use the same G2 audit and counting rules.
    pub(crate) fn compare_gene_set_groups(
        &self,
        foreground: &GeneSetBackgroundSource,
        background: &GeneSetBackgroundSource,
        groups: &[GeneSetGroup],
        catalog: Option<&GeneSetGroupCatalog>,
        enrichment: Option<GeneSetEnrichmentMethod>,
        format: GeneSetGroupFormat,
    ) -> Result<GeneSetGroupsReport, EngineError> {
        self.compare_group_inputs(
            (foreground, background),
            groups,
            catalog,
            enrichment,
            format,
            None,
        )
    }

    fn compare_group_inputs(
        &self,
        (foreground, background): (&GeneSetBackgroundSource, &GeneSetBackgroundSource),
        groups: &[GeneSetGroup],
        catalog: Option<&GeneSetGroupCatalog>,
        enrichment: Option<GeneSetEnrichmentMethod>,
        format: GeneSetGroupFormat,
        limma: Option<Box<GeneSetLimmaEvidence>>,
    ) -> Result<GeneSetGroupsReport, EngineError> {
        check_compare_policy("InspectGeneSetGroups", GENE_SET_GROUPS_SCHEMA)?;
        let resolved;
        let groups = if let Some(request) = catalog {
            if !groups.is_empty() {
                return Err(EngineError::invalid_input(
                    "Choose explicit groups or one local catalog, not both",
                ));
            }
            resolved = Self::resolve_group_catalog(request)?;
            resolved.as_slice()
        } else {
            groups
        };
        if groups.is_empty() && limma.is_none() {
            return Err(EngineError::invalid_input(
                "Supply at least one named gene group",
            ));
        }
        let mut labels = BTreeSet::new();
        for group in groups {
            let label = group.label.as_str();
            if label.is_empty()
                || label.trim() != label
                || label.chars().any(char::is_control)
                || !labels.insert(label)
            {
                return Err(EngineError::invalid_input(
                    "Group labels must be unique, nonempty, unpadded and free of control characters",
                ));
            }
        }

        let base = self.audit_background(foreground, background)?;
        let mut rows = Vec::with_capacity(groups.len());
        for group in groups {
            let mut symbols = Symbols::new();
            let mut input = self.audit_source(&group.source, &mut symbols)?;
            if catalog.is_some() {
                // Ephemeral rows are not stored project resolutions and have no run clock.
                input.audit.resolution_id = format!("catalog:{}", input.audit.resolution_sha256);
            }
            // Report ambiguity against the same two operands for each independent group.
            symbols.retain(|name, ids| {
                if let Some(other) = base.symbols.get(name) {
                    ids.extend(other.iter().cloned());
                }
                ids.len() > 1
            });
            let (status, overlap) = membership(&base, &input);
            rows.push(GeneSetGroupRow {
                label: group.label.clone(),
                needs_review: base.report.needs_review
                    || input.needs_review()
                    || !symbols.is_empty()
                    || status != GeneSetGroupStatus::Compared,
                group: input.audit,
                query_metadata: input.query_metadata,
                ambiguous_symbols: symbols,
                status,
                overlap,
                enrichment: None,
            });
        }
        let mut report = GeneSetGroupsReport {
            schema: GENE_SET_GROUPS_SCHEMA.into(),
            needs_review: base.report.needs_review || rows.iter().any(|row| row.needs_review),
            background_check: base.report,
            limma,
            catalog: catalog.cloned(),
            background_gene_ids: base.ids.into_iter().collect(),
            groups: rows,
            enrichment: None,
            tsv: None,
        };
        if let Some(method) = enrichment {
            enrichment::annotate(&mut report, method);
        }
        if format == GeneSetGroupFormat::Tsv {
            report.tsv = Some(groups_tsv(&report)?);
        }
        Ok(report)
    }

    /// Compare only the supplied resolutions. No lookup by label, network or project writes.
    pub fn inspect_gene_set_groups(
        &self,
        foreground: &GeneSetBackgroundSource,
        background: &GeneSetBackgroundSource,
        groups: &[GeneSetGroup],
        format: GeneSetGroupFormat,
    ) -> Result<GeneSetGroupsReport, EngineError> {
        self.compare_gene_set_groups(foreground, background, groups, None, None, format)
    }
}

fn membership(
    base: &AuditedBackground,
    group: &AuditedSet,
) -> (GeneSetGroupStatus, Option<GeneSetGroupOverlap>) {
    use GeneSetGroupStatus as Status;

    let check = &base.report;
    let status = match compare_contexts(&[&check.foreground, &check.background, &group.audit]) {
        GeneSetContextComparison::Invalid => return (Status::InvalidContext, None),
        GeneSetContextComparison::Incompatible => return (Status::IncompatibleContext, None),
        GeneSetContextComparison::Incomplete => Status::IdOnly,
        GeneSetContextComparison::Matching => Status::Compared,
    };
    if base.ids.is_empty() {
        return (Status::NoUsableBackgroundIds, None);
    }
    if check.foreground.distinct_gene_id_count == 0 {
        return (Status::NoUsableForegroundIds, None);
    }
    let Some(selection) = &check.id_overlap else {
        return (Status::InvalidContext, None);
    };
    if selection.shared_gene_ids.is_empty() {
        return (Status::NoForegroundInBackground, None);
    }
    if group.ids.is_empty() {
        return (Status::NoUsableGroupIds, None);
    }

    // Both partitions start from sorted, distinct IDs. Never expand the supplied universe.
    let (hits, misses): (Vec<_>, Vec<_>) = selection
        .shared_gene_ids
        .iter()
        .cloned()
        .partition(|id| group.ids.contains(id));
    let (in_background, outside): (Vec<_>, Vec<_>) = group
        .ids
        .iter()
        .cloned()
        .partition(|id| base.ids.contains(id));
    let overlap = GeneSetGroupOverlap {
        foreground_hits: hits.len(),
        foreground_total: selection.shared_gene_ids.len(),
        background_hits: in_background.len(),
        background_total: base.ids.len(),
        foreground_hit_gene_ids: hits,
        foreground_non_hit_gene_ids: misses,
        background_hit_gene_ids: in_background,
        group_outside_background_gene_ids: outside,
    };
    (status, Some(overlap))
}

#[derive(serde::Serialize)]
struct TsvRow<'a> {
    label: String,
    status: GeneSetGroupStatus,
    needs_review: bool,
    foreground_hits: Option<usize>,
    foreground_total: Option<usize>,
    background_hits: Option<usize>,
    background_total: Option<usize>,
    foreground_hit_gene_ids_json: Option<String>,
    foreground_non_hit_gene_ids_json: Option<String>,
    background_hit_gene_ids_json: Option<String>,
    group_outside_background_gene_ids_json: Option<String>,
    foreground_outside_background_gene_ids_json: Option<&'a str>,
    foreground_unresolved: usize,
    background_unresolved: usize,
    group_unresolved: usize,
    group_resolution_id: String,
    query_id: Option<String>,
    provider_id: Option<String>,
    provider_version: Option<String>,
    cache_version: Option<String>,
    group_sha256: &'a str,
    foreground_sha256: &'a str,
    background_sha256: &'a str,
    // Omit the entire extension for G2. For G3 keep even unavailable cells in every row.
    #[serde(skip_serializing_if = "Option::is_none")]
    enrichment_method: Option<GeneSetEnrichmentMethod>,
    #[serde(skip_serializing_if = "Option::is_none")]
    family_size: Option<usize>,
    #[serde(skip_serializing_if = "Option::is_none")]
    tested_count: Option<usize>,
    #[serde(skip_serializing_if = "Option::is_none")]
    enrichment_status: Option<GeneSetEnrichmentStatus>,
    #[serde(skip_serializing_if = "Option::is_none")]
    expected_hits: Option<String>,
    #[serde(skip_serializing_if = "Option::is_none")]
    fold_enrichment: Option<String>,
    #[serde(skip_serializing_if = "Option::is_none")]
    p_value: Option<String>,
    #[serde(skip_serializing_if = "Option::is_none")]
    log10_p_value: Option<String>,
    #[serde(skip_serializing_if = "Option::is_none")]
    adjusted_p_value: Option<String>,
    #[serde(skip_serializing_if = "Option::is_none")]
    log10_adjusted_p_value: Option<String>,
    #[serde(skip_serializing_if = "Option::is_none")]
    limma_contrast: Option<String>,
    #[serde(skip_serializing_if = "Option::is_none")]
    limma_direction: Option<LimmaDirection>,
    #[serde(skip_serializing_if = "Option::is_none")]
    min_abs_logfc: Option<f64>,
    #[serde(skip_serializing_if = "Option::is_none")]
    max_adj_p: Option<f64>,
    #[serde(skip_serializing_if = "Option::is_none")]
    contrast_sha256: Option<&'a str>,
    #[serde(skip_serializing_if = "Option::is_none")]
    annotation_sha256: Option<&'a str>,
    #[serde(skip_serializing_if = "Option::is_none")]
    excluded_feature_count: Option<usize>,
    #[serde(skip_serializing_if = "Option::is_none")]
    conflicting_gene_count: Option<usize>,
}

pub(super) fn text(raw: &str) -> String {
    let mut field = raw.replace(['\r', '\n', '\t'], " ");
    if field.trim_start().starts_with(['=', '+', '-', '@']) {
        field.insert(0, '\'');
    }
    field
}

fn groups_tsv(report: &GeneSetGroupsReport) -> Result<String, EngineError> {
    fn error(error: impl std::fmt::Display) -> EngineError {
        EngineError::internal(format!("Cannot serialize gene group TSV: {error}"))
    }
    let mut writer = csv::WriterBuilder::new()
        .delimiter(b'\t')
        .from_writer(Vec::new());
    let check = &report.background_check;
    let excluded = check
        .id_overlap
        .as_ref()
        .map(|ids| serde_json::to_string(&ids.foreground_only_gene_ids))
        .transpose()
        .map_err(error)?;
    let mut exported_labels = BTreeMap::new();
    for row in &report.groups {
        let label = text(&row.label);
        if let Some(previous) = exported_labels.insert(label.clone(), &row.label) {
            return Err(EngineError::invalid_input(format!(
                "Group labels {previous:?} and {:?} collide after TSV formula protection; rename one label or use JSON",
                row.label
            )));
        }
        let counts = row.overlap.as_ref();
        let ids = |select: fn(&GeneSetGroupOverlap) -> &[String]| {
            counts
                .map(|value| serde_json::to_string(select(value)))
                .transpose()
                .map_err(error)
        };
        let producer = row.group.producer.as_ref();
        let summary = report.enrichment.as_ref();
        let limma = report.limma.as_deref();
        let number = |select: fn(&GeneSetEnrichmentStatistics) -> Option<f64>| {
            row.enrichment.as_ref().map(|test| {
                test.statistics
                    .as_ref()
                    .and_then(select)
                    .map(|value| format!("{value:?}"))
                    .unwrap_or_default()
            })
        };
        writer
            .serialize(TsvRow {
                label,
                status: row.status,
                needs_review: row.needs_review,
                foreground_hits: counts.map(|c| c.foreground_hits),
                foreground_total: counts.map(|c| c.foreground_total),
                background_hits: counts.map(|c| c.background_hits),
                background_total: counts.map(|c| c.background_total),
                foreground_hit_gene_ids_json: ids(|c| &c.foreground_hit_gene_ids)?,
                foreground_non_hit_gene_ids_json: ids(|c| &c.foreground_non_hit_gene_ids)?,
                background_hit_gene_ids_json: ids(|c| &c.background_hit_gene_ids)?,
                group_outside_background_gene_ids_json: ids(|c| {
                    &c.group_outside_background_gene_ids
                })?,
                foreground_outside_background_gene_ids_json: excluded.as_deref(),
                foreground_unresolved: check.foreground.unresolved_members.len(),
                background_unresolved: check.background.unresolved_members.len(),
                group_unresolved: row.group.unresolved_members.len(),
                group_resolution_id: text(&row.group.resolution_id),
                query_id: row
                    .query_metadata
                    .as_ref()
                    .and_then(|q| q.query_id.as_deref())
                    .map(text),
                provider_id: producer.map(|p| text(&p.provider_id)),
                provider_version: producer
                    .and_then(|p| p.provider_version.as_deref())
                    .map(text),
                cache_version: producer.and_then(|p| p.cache_version.as_deref()).map(text),
                group_sha256: &row.group.resolution_sha256,
                foreground_sha256: &check.foreground.resolution_sha256,
                background_sha256: &check.background.resolution_sha256,
                enrichment_method: summary.map(|s| s.method),
                family_size: summary.map(|s| s.family_size),
                tested_count: summary.map(|s| s.tested_count),
                enrichment_status: row.enrichment.as_ref().map(|r| r.status),
                expected_hits: number(|s| Some(s.expected_hits)),
                fold_enrichment: number(|s| Some(s.fold_enrichment)),
                p_value: number(|s| s.p_value),
                log10_p_value: number(|s| Some(s.log10_p_value)),
                adjusted_p_value: number(|s| s.adjusted_p_value),
                log10_adjusted_p_value: number(|s| Some(s.log10_adjusted_p_value)),
                limma_contrast: limma.map(|l| text(&l.request.contrast)),
                limma_direction: limma.map(|l| l.request.direction),
                min_abs_logfc: limma.map(|l| l.request.min_abs_logfc),
                max_adj_p: limma.map(|l| l.request.max_adj_p),
                contrast_sha256: limma.map(|l| l.contrast_sha256.as_str()),
                annotation_sha256: limma.map(|l| l.annotation_sha256.as_str()),
                excluded_feature_count: limma.map(|l| l.excluded_feature_count),
                conflicting_gene_count: limma.map(|l| l.conflicting_gene_ids.len()),
            })
            .map_err(error)?;
    }
    String::from_utf8(writer.into_inner().map_err(error)?).map_err(error)
}
