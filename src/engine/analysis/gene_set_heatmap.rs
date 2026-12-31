//! Validate saved group reports and align their observed memberships. No new tests of enrichment.

use super::{
    EngineError, GeneSetContextComparison, GentleEngine, audit_needs_review, compare_contexts,
};
use gentle_protocol::gene_set_background::{GENE_SET_BACKGROUND_SCHEMA, GeneSetInputAudit};
use gentle_protocol::gene_set_groups::{
    GENE_SET_GROUPS_SCHEMA, GeneSetGroupRow, GeneSetGroupStatus as Status, GeneSetGroupsReport,
};
use gentle_protocol::gene_set_heatmap::*;
use std::collections::{BTreeMap, BTreeSet};
use std::path::Path;
use std::sync::Arc;

#[path = "gene_set_heatmap_comparison.rs"]
mod comparison;
#[path = "gene_set_heatmap_display.rs"]
mod display;
#[path = "gene_heatmap.rs"]
mod genes;
#[path = "gene_set_shared_genes.rs"]
mod shared_genes;
#[cfg(test)]
#[path = "gene_set_heatmap_replay_tests.rs"]
mod replay_tests;
#[cfg(test)]
#[path = "gene_set_heatmap_tests.rs"]
mod tests;

fn valid_label(label: &str) -> bool {
    !label.is_empty() && label.trim() == label && !label.chars().any(char::is_control)
}

fn checked_scale(value: f64) -> Result<f64, EngineError> {
    if !(1.0..=1000.0).contains(&value) {
        return Err(EngineError::invalid_input(
            "Heatmap scale maximum must be between 1 and 1000",
        ));
    }
    Ok(value)
}

fn ordered(ids: &[String]) -> bool {
    ids.iter().all(|id| !id.is_empty() && id.trim() == id) && ids.windows(2).all(|p| p[0] < p[1])
}

// Counts alone cannot substantiate a claim about a shared or exclusive gene.
fn valid_partitions(report: &GeneSetGroupsReport) -> bool {
    let check = &report.background_check;
    let bg = &report.background_gene_ids;
    if !ordered(bg)
        || bg.len() != check.background.distinct_gene_id_count
        || check.context_comparison != compare_contexts(&[&check.foreground, &check.background])
        || (!check.needs_review
            && (audit_needs_review(&check.foreground)
                || audit_needs_review(&check.background)
                || !check.ambiguous_symbols.is_empty()
                || check.context_comparison != GeneSetContextComparison::Matching
                || check
                    .id_overlap
                    .as_ref()
                    .is_none_or(|o| !o.foreground_only_gene_ids.is_empty())))
    {
        return false;
    }
    let in_bg = |id: &String| bg.binary_search(id).is_ok();
    if let Some(ids) = &check.id_overlap
        && (!ordered(&ids.shared_gene_ids)
            || !ordered(&ids.foreground_only_gene_ids)
            || ids.shared_gene_ids.len() + ids.foreground_only_gene_ids.len()
                != check.foreground.distinct_gene_id_count
            || ids
                .shared_gene_ids
                .len()
                .checked_add(ids.background_only_count)
                != Some(bg.len())
            || !ids.shared_gene_ids.iter().all(in_bg)
            || ids.foreground_only_gene_ids.iter().any(in_bg))
    {
        return false;
    }
    let mut labels = BTreeSet::new();
    report.groups.iter().all(|row| {
        if !valid_label(&row.label) || !labels.insert(&row.label) {
            return false;
        }
        if !row.needs_review
            && (check.needs_review
                || audit_needs_review(&row.group)
                || !row.ambiguous_symbols.is_empty()
                || row.status != Status::Compared)
        {
            return false;
        }
        let counted = matches!(row.status, Status::Compared | Status::IdOnly);
        let Some(o) = &row.overlap else {
            return !counted;
        };
        let Some(ids) = &check.id_overlap else {
            return false;
        };
        let context = compare_contexts(&[&check.foreground, &check.background, &row.group]);
        if !matches!(
            (&row.status, context),
            (Status::Compared, GeneSetContextComparison::Matching)
                | (Status::IdOnly, GeneSetContextComparison::Incomplete)
        ) || o.foreground_total == 0
            || row.group.distinct_gene_id_count == 0
            || o.background_total != bg.len()
            || o.foreground_total != ids.shared_gene_ids.len()
            || o.foreground_hits != o.foreground_hit_gene_ids.len()
            || o.background_hits != o.background_hit_gene_ids.len()
            || o.background_hits + o.group_outside_background_gene_ids.len()
                != row.group.distinct_gene_id_count
            || !ordered(&o.background_hit_gene_ids)
            || !ordered(&o.group_outside_background_gene_ids)
            || !o.background_hit_gene_ids.iter().all(in_bg)
            || o.group_outside_background_gene_ids.iter().any(in_bg)
        {
            return false;
        }
        let mut hits = o.foreground_hit_gene_ids.iter();
        let mut misses = o.foreground_non_hit_gene_ids.iter();
        for gene in &ids.shared_gene_ids {
            let actual = if o.background_hit_gene_ids.binary_search(gene).is_ok() {
                hits.next()
            } else {
                misses.next()
            };
            if actual != Some(gene) {
                return false;
            }
        }
        hits.next().is_none() && misses.next().is_none()
    })
}

impl GentleEngine {
    /// Accept a raw report or a CLI/MCP result. Never reopen paths named inside that report.
    pub(crate) fn decode_group_report(bytes: &[u8]) -> Result<Box<GeneSetGroupsReport>, String> {
        let mut json: serde_json::Value =
            serde_json::from_slice(bytes).map_err(|e| e.to_string())?;
        let mut payload = json
            .get_mut("structuredContent")
            .map(serde_json::Value::take)
            .unwrap_or(json);
        let value = payload
            .pointer_mut("/result/gene_set_groups")
            .map(serde_json::Value::take)
            .unwrap_or(payload);
        let report: Box<GeneSetGroupsReport> =
            serde_json::from_value(value).map_err(|e| e.to_string())?;
        if report.schema != GENE_SET_GROUPS_SCHEMA
            || report.background_check.schema != GENE_SET_BACKGROUND_SCHEMA
            || !Self::consistent_limma_evidence(&report)
            || !valid_partitions(&report)
            || !Self::consistent_group_enrichment(&report)
        {
            return Err("Expected a consistent gentle.gene_set_groups.v1 report".into());
        }
        Ok(report)
    }

    // Drop the embedded bytes once the G9 loader has checked them and reconstructed G7.
    fn comparison_matrix(path: &str) -> Result<GeneSetHeatmapReport, EngineError> {
        if path.trim().is_empty() {
            return Err(EngineError::invalid_input("Expected a comparison file path"));
        }
        Self::open_heatmap_comparison(Path::new(path))
            .map(|(matrix, _)| matrix)
            .map_err(EngineError::invalid_input)
    }

    /// Read either independent group files or the frozen inputs of a G9 comparison.
    pub fn inspect_gene_set_heatmap_query(
        query: &GeneSetHeatmapQuery,
    ) -> Result<GeneSetHeatmapReport, EngineError> {
        match query {
            GeneSetHeatmapQuery::Reports(request) => Self::inspect_gene_set_heatmap(request),
            GeneSetHeatmapQuery::Comparison {
                comparison,
                view,
                metric,
                scale_max,
                format,
            } => {
                let ceiling = scale_max.map(checked_scale).transpose()?;
                let mut matrix = Self::comparison_matrix(comparison)?;
                matrix.metric = metric.unwrap_or(matrix.metric);
                matrix.scale_max = ceiling.unwrap_or(matrix.scale_max);
                Self::format_group_matrix(matrix, *view, *format)
            }
        }
    }

    /// Build a descriptive matrix from the exact bytes selected by the caller.
    pub fn inspect_gene_set_heatmap(
        request: &GeneSetHeatmapRequest,
    ) -> Result<GeneSetHeatmapReport, EngineError> {
        Self::assemble_heatmap(request, |_, input, remaining| {
            comparison::read_file(Path::new(&input.path), remaining)
        })
    }

    fn assemble_heatmap(
        request: &GeneSetHeatmapRequest,
        mut load: impl FnMut(usize, &HeatmapInput, u64) -> Result<Arc<String>, String>,
    ) -> Result<GeneSetHeatmapReport, EngineError> {
        let scale_max = checked_scale(request.scale_max.unwrap_or(4.0))?;
        let n = request.reports.len();
        if !(2..=64).contains(&n) {
            return Err(EngineError::invalid_input(
                "Choose 2 to 64 saved group reports",
            ));
        }
        let mut labels = BTreeSet::new();
        let mut digests = BTreeSet::new();
        let mut columns = Vec::with_capacity(n);
        let mut rows = Vec::<HeatmapRow>::new();
        let mut indices = BTreeMap::<String, usize>::new();
        let mut remaining = comparison::MAX_REPORT_BYTES;
        for (i, input) in request.reports.iter().enumerate() {
            if !valid_label(&input.label) || !labels.insert(&input.label) {
                return Err(EngineError::invalid_input(
                    "Heatmap column labels must be unique, nonempty and unpadded",
                ));
            }
            let error = |e: String| {
                EngineError::invalid_input(format!("Heatmap input '{}': {e}", input.label))
            };
            let raw = load(i, input, remaining).map_err(error)?;
            remaining = remaining
                .checked_sub(raw.len() as u64)
                .ok_or_else(|| error("Combined report size exceeds 256 MiB".into()))?;
            let sha256 = crate::digest_utils::sha256_prefixed_bytes(raw.as_bytes());
            if !digests.insert(sha256.clone()) {
                return Err(error("Same report bytes supplied twice".into()));
            }
            let report = Self::decode_group_report(raw.as_bytes()).map_err(error)?;
            if report.groups.is_empty() {
                return Err(error(
                    "Selection only: compare with named groups first".into(),
                ));
            }
            for group in report.groups {
                let idx = *indices
                    .entry(group.label.clone())
                    .or_insert_with(|| rows.len());
                if idx == rows.len() {
                    if (idx + 1) * n > 100_000 {
                        return Err(error("Heatmap exceeds 100000 cells".into()));
                    }
                    rows.push(HeatmapRow {
                        label: group.label.clone(),
                        common_to_all: None,
                        limitations: vec![],
                        cells: (0..n)
                            .map(|_| HeatmapCell {
                                source: None,
                                only_here: None,
                                shared_with_some: None,
                            })
                            .collect(),
                    });
                }
                rows[idx].cells[i].source = Some(Box::new(group));
            }
            columns.push(HeatmapColumn {
                input: input.clone(),
                sha256,
                background_check: report.background_check,
                background_gene_ids: report.background_gene_ids,
                catalog: report.catalog,
                enrichment: report.enrichment,
                limma: report.limma,
            });
        }
        let mut limitations = column_limits(&columns);
        let comparable = limitations.is_empty();
        for row in &mut rows {
            compare_row(row, comparable);
        }
        if columns.iter().any(|c| c.enrichment.is_some())
            && (rows.iter().any(|r| !r.limitations.is_empty())
                || columns.iter().any(|c| c.enrichment.is_none()))
        {
            limitations.push(
                "Interpret adjusted p-values only within each original set of groups.".into(),
            );
        }
        if columns.iter().all(|c| c.limma.is_none()) {
            limitations.push(
                "Selection thresholds and feature measurements are not recorded in these reports."
                    .into(),
            );
        }
        let report = GeneSetHeatmapReport {
            schema: GENE_SET_HEATMAP_SCHEMA.into(),
            metric: request.metric,
            scale_max,
            columns,
            rows,
            limitations,
            shared_genes: None,
            tsv: None,
            svg: None,
        };
        Self::format_group_matrix(report, request.view, request.format)
    }

    fn format_group_matrix(
        mut report: GeneSetHeatmapReport,
        view: GroupHeatmapView,
        format: HeatmapFormat,
    ) -> Result<GeneSetHeatmapReport, EngineError> {
        if view == GroupHeatmapView::SharedGenes {
            let overview = Self::project_shared_genes(&report)?;
            match format {
                HeatmapFormat::Json => {}
                HeatmapFormat::Tsv => report.tsv = Some(Self::shared_genes_tsv(&overview)?),
                HeatmapFormat::Svg => report.svg = Some(Self::shared_genes_svg(&overview)),
            }
            report.shared_genes = Some(Box::new(overview));
            return Ok(report);
        }
        match format {
            HeatmapFormat::Json => {}
            HeatmapFormat::Tsv => report.tsv = Some(Self::gene_set_heatmap_tsv(&report)?),
            HeatmapFormat::Svg => report.svg = Some(Self::gene_set_heatmap_svg(&report)),
        }
        Ok(report)
    }
}

fn same_catalog(a: &HeatmapColumn, b: &HeatmapColumn) -> bool {
    match (&a.catalog, &b.catalog) {
        (None, None) => true,
        (Some(a), Some(b)) => {
            a.provider_id == b.provider_id
                && a.provider_version == b.provider_version
                && a.member_kind == b.member_kind
                && a.symbol_namespace == b.symbol_namespace
                && a.organism == b.organism
                && a.taxon_id == b.taxon_id
        }
        _ => false,
    }
}

fn column_limits(cols: &[HeatmapColumn]) -> Vec<String> {
    let first = &cols[0];
    let mut reasons = Vec::new();
    let mut references = Vec::new();
    for column in cols {
        let check = &column.background_check;
        references.extend([&check.foreground, &check.background]);
    }
    if compare_contexts(&references) != GeneSetContextComparison::Matching
        || references.iter().any(|a| a.context.is_none())
        || cols
            .iter()
            .any(|c| c.background_check.context_comparison != GeneSetContextComparison::Matching)
    {
        reasons.push("References or index evidence differ or are incomplete.".into());
    }
    if cols
        .iter()
        .any(|c| c.background_gene_ids != first.background_gene_ids)
    {
        reasons.push("Background gene IDs differ.".into());
    }
    if cols.iter().any(|c| c.background_check.needs_review) {
        reasons.push("Selection or background needs review.".into());
    }
    if cols.iter().any(|c| !same_catalog(c, first)) {
        reasons.push("Group catalog declarations differ.".into());
    }
    let thresholds = |c: &HeatmapColumn| {
        c.limma.as_ref().map(|e| {
            (
                e.request.min_abs_logfc,
                e.request.max_adj_p,
                e.request.gene_column,
                e.annotation_sha256.clone(),
            )
        })
    };
    let base = thresholds(first);
    if cols.iter().any(|c| thresholds(c) != base) {
        reasons.push("limma thresholds, annotation or mapping basis differ or are missing.".into());
    }
    reasons
}

fn same_definition(a: &GeneSetGroupRow, b: &GeneSetGroupRow) -> bool {
    let producer = |audit: &GeneSetInputAudit| {
        audit.producer.clone().map(|mut p| {
            p.cache_path = None;
            p
        })
    };
    let (Some(x), Some(y)) = (&a.overlap, &b.overlap) else {
        return false;
    };
    x.background_hit_gene_ids == y.background_hit_gene_ids
        && x.group_outside_background_gene_ids == y.group_outside_background_gene_ids
        && producer(&a.group) == producer(&b.group)
        && a.query_metadata == b.query_metadata
}

fn compare_row(row: &mut HeatmapRow, comparable: bool) {
    if !comparable {
        row.limitations
            .push("Input differences prevent membership comparison.".into());
    }
    let mut first: Option<&GeneSetGroupRow> = None;
    for cell in &row.cells {
        let Some(group) = &cell.source else {
            row.limitations
                .push("Group missing in one or more reports.".into());
            break;
        };
        if group.needs_review || group.status != Status::Compared || group.overlap.is_none() {
            row.limitations
                .push("Group needs review or has no comparable counts.".into());
            break;
        }
        if let Some(base) = first {
            if !same_definition(base, group) {
                row.limitations
                    .push("Group members or catalog provenance differ.".into());
                break;
            }
        } else {
            first = Some(group);
        }
    }
    if !row.limitations.is_empty() {
        return;
    }
    let mut occurrences = BTreeMap::<String, usize>::new();
    for o in row
        .cells
        .iter()
        .filter_map(|c| c.source.as_ref()?.overlap.as_ref())
    {
        for id in &o.foreground_hit_gene_ids {
            *occurrences.entry(id.clone()).or_default() += 1;
        }
    }
    let n = row.cells.len();
    row.common_to_all = Some(
        occurrences
            .iter()
            .filter(|(_, count)| **count == n)
            .map(|(id, _)| id.clone())
            .collect(),
    );
    for cell in &mut row.cells {
        let Some(o) = cell.source.as_ref().and_then(|g| g.overlap.as_ref()) else {
            continue;
        };
        let mut only = Vec::new();
        let mut some = Vec::new();
        for id in &o.foreground_hit_gene_ids {
            match occurrences[id] {
                1 => only.push(id.clone()),
                count if count < n => some.push(id.clone()),
                _ => {}
            }
        }
        cell.only_here = Some(only);
        cell.shared_with_some = Some(some);
    }
}
