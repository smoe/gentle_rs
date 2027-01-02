//! Project saved G6 feature rows for one G7 group. No aggregation, fitting or threshold changes.

use super::{EngineError, GeneSetContextComparison, GentleEngine, compare_contexts, valid_label};
use gentle_protocol::gene_heatmap::*;
use gentle_protocol::gene_set_groups::{
    GeneSetGroupRow, GeneSetGroupStatus, GeneSetLimmaEvidence, LimmaFeature, LimmaGeneColumn,
};
use gentle_protocol::gene_set_heatmap::{
    GeneSetHeatmapReport, GeneSetHeatmapRequest, HeatmapColumn, HeatmapFormat, HeatmapMetric,
};
use std::collections::{BTreeMap, BTreeSet};

use GeneHeatmapStatus as State;

#[path = "gene_heatmap_display.rs"]
mod display;
#[path = "gene_expression_map.rs"]
mod expression_map;
#[path = "probe_transcripts.rs"]
mod probe_transcripts;
#[path = "probe_junctions.rs"]
mod probe_junctions;
#[cfg(test)]
#[path = "gene_heatmap_tests.rs"]
mod tests;

fn cell(
    column: &HeatmapColumn,
    group: Option<&GeneSetGroupRow>,
    gene: &String,
    features: Vec<LimmaFeature>,
) -> GeneHeatmapCell {
    let unavailable = |status| GeneHeatmapCell {
        status,
        selected: None,
        in_background: None,
        features: Vec::new(),
    };
    let Some(group) = group else {
        return unavailable(State::MissingGroup);
    };
    let overlap = group.overlap.as_ref();
    if let Some(o) = overlap {
        if o.background_hit_gene_ids.binary_search(gene).is_err()
            && o.group_outside_background_gene_ids
                .binary_search(gene)
                .is_err()
        {
            return unavailable(State::NotMember);
        }
    } else if group.status != GeneSetGroupStatus::NoUsableForegroundIds
        || column.background_check.foreground.distinct_gene_id_count != 0
        || column.limma.is_none()
    {
        return unavailable(State::NoCounts);
    }
    // An empty selection can withhold the group partition even though G6 still has
    // measurements for an exact ID supplied by another column. Never call it a hit.
    let in_background = column.background_gene_ids.binary_search(gene).is_ok();
    let status = match column.limma.as_deref() {
        None => State::NoMeasurements,
        Some(l) if l.conflicting_gene_ids.binary_search(gene).is_ok() => State::Conflict,
        Some(_) if features.is_empty() => State::NoProbe,
        Some(_) if features.len() > 1 => State::Multiple,
        Some(_) if !in_background => State::Incomplete,
        Some(_) => State::Measured,
    };
    GeneHeatmapCell {
        status,
        selected: overlap.map(|o| o.foreground_hit_gene_ids.binary_search(gene).is_ok()),
        in_background: Some(in_background),
        features,
    }
}

fn selected(row: &GeneHeatmapRow) -> bool {
    row.cells.iter().any(|c| c.selected == Some(true))
}

fn conflicts(row: &GeneHeatmapRow) -> bool {
    row.cells.iter().any(|c| c.status == State::Conflict)
}

fn keep(row: &GeneHeatmapRow, filter: GeneHeatmapFilter, needle: &str) -> bool {
    let matches = match filter {
        GeneHeatmapFilter::All => true,
        GeneHeatmapFilter::Selected => selected(row),
        GeneHeatmapFilter::Conflicts => conflicts(row),
        GeneHeatmapFilter::Multiple => row.cells.iter().any(|c| c.features.len() > 1),
        GeneHeatmapFilter::Missing => row.cells.iter().any(|c| {
            c.features.is_empty()
                || c.features
                    .iter()
                    .any(|f| f.log_fc.is_none() || f.adj_p.is_none())
        }),
    };
    matches
        && (needle.is_empty()
            || row.gene_id.to_lowercase().contains(needle)
            || row
                .probes
                .iter()
                .any(|p| p.feature_id.to_lowercase().contains(needle)))
}

type Features = BTreeMap<String, Vec<LimmaFeature>>;

fn valid_digest(value: &str) -> bool {
    value.strip_prefix("sha256:").is_some_and(|hex| {
        hex.len() == 64
            && hex
                .bytes()
                .all(|b| b.is_ascii_hexdigit() && !b.is_ascii_uppercase())
    })
}

pub(super) fn visit_features(
    evidence: &GeneSetLimmaEvidence,
    mut visit: impl FnMut(&LimmaFeature),
) -> Result<(), EngineError> {
    if !valid_digest(&evidence.annotation_sha256) || !valid_digest(&evidence.contrast_sha256) {
        return Err(EngineError::invalid_input("Invalid annotation or contrast digest"));
    }
    for f in &evidence.features {
        if !valid_label(&f.feature_id) {
            return Err(EngineError::invalid_input("Invalid saved feature ID"));
        }
        if let Some(gene) = &f.gene_id
            && (f.annotations.len() != 1
                || (evidence.request.gene_column == LimmaGeneColumn::GeneId
                    && f.annotations[0] != *gene))
        {
            return Err(EngineError::invalid_input("Inconsistent saved feature assignment"));
        }
        visit(f);
    }
    Ok(())
}

fn collect_column(
    column: &HeatmapColumn,
    group: Option<&GeneSetGroupRow>,
    ids: &BTreeSet<&String>,
) -> Result<(GeneHeatmapColumn, Features), EngineError> {
    let data = column.limma.as_deref();
    let mut features = Features::new();
    let mut unassigned = Vec::new();
    if let Some(l) = data {
        visit_features(l, |f| {
            if let Some(gene) = &f.gene_id {
                if ids.contains(gene) {
                    features.entry(gene.clone()).or_default().push(f.clone());
                }
            } else {
                unassigned.push(f.clone());
            }
        })?;
    }
    Ok((
        GeneHeatmapColumn {
            input: column.input.clone(),
            sha256: column.sha256.clone(),
            group_status: group.map(|g| g.status),
            limma: data.map(|l| l.request.clone()),
            contrast_sha256: data.map(|l| l.contrast_sha256.clone()),
            annotation_sha256: data.map(|l| l.annotation_sha256.clone()),
            unassigned,
        },
        features,
    ))
}

impl GentleEngine {
    /// Project the selected group from file reports or a validated comparison.
    pub fn inspect_gene_heatmap_query(
        query: &GeneHeatmapQuery,
    ) -> Result<GeneHeatmapReport, EngineError> {
        match query {
            GeneHeatmapQuery::Reports(request) => Self::inspect_gene_heatmap(request),
            GeneHeatmapQuery::Comparison {
                comparison,
                group,
                probe_audit,
                options,
                format,
            } => {
                let matrix = Self::comparison_matrix(comparison)?;
                Self::project_gene_heatmap_for_export(
                    &matrix, group, options, *format, probe_audit.as_deref(),
                )
            }
        }
    }

    /// Load the same validated local reports as the group view.
    pub fn inspect_gene_heatmap(
        request: &GeneHeatmapRequest,
    ) -> Result<GeneHeatmapReport, EngineError> {
        let matrix = Self::inspect_gene_set_heatmap(&GeneSetHeatmapRequest {
            reports: request.reports.clone(),
            view: Default::default(),
            metric: HeatmapMetric::Fold,
            scale_max: None,
            format: HeatmapFormat::Json,
        })?;
        Self::project_gene_heatmap_for_export(
            &matrix,
            &request.group,
            &request.options,
            request.format,
            request.probe_audit.as_deref(),
        )
    }

    fn project_gene_heatmap_for_export(
        matrix: &GeneSetHeatmapReport,
        group: &str,
        options: &GeneHeatmapOptions,
        format: HeatmapFormat,
        probe_audit: Option<&ProbeAnnotationRequest>,
    ) -> Result<GeneHeatmapReport, EngineError> {
        let mut report = Self::project_gene_heatmap(matrix, group, options)?;
        if let Some(request) = probe_audit {
            if format != HeatmapFormat::Json {
                return Err(EngineError::invalid_input("Probe annotation audits require JSON"));
            }
            let audit = Self::audit_gene_probes(&report, request).map_err(EngineError::invalid_input)?;
            report.probe_audit = Some(Box::new(audit));
        }
        match format {
            HeatmapFormat::Json => {}
            HeatmapFormat::Tsv => report.tsv = Some(Self::gene_heatmap_tsv(&report)?),
            HeatmapFormat::Svg => report.svg = Some(Self::gene_heatmap_svg(&report)),
        }
        Ok(report)
    }

    /// Drill into the validated G7 snapshot without reopening paths on a GUI click.
    pub(crate) fn project_gene_heatmap(
        matrix: &GeneSetHeatmapReport,
        group: &str,
        options: &GeneHeatmapOptions,
    ) -> Result<GeneHeatmapReport, EngineError> {
        let scale_max = options.scale_max.unwrap_or(2.0);
        if !(0.01..=1000.0).contains(&scale_max) || options.search.chars().any(char::is_control) {
            return Err(EngineError::invalid_input(
                "Expected a logFC colour limit from 0.01 to 1000 and plain search text",
            ));
        }
        let source = matrix
            .rows
            .iter()
            .find(|r| r.label == group)
            .ok_or_else(|| {
                EngineError::invalid_input("Unknown group: use its exact saved label")
            })?;
        let width = matrix.columns.len();
        if !matrix
            .columns
            .iter()
            .zip(&source.cells)
            .any(|(c, slot)| c.limma.is_some() && slot.source.is_some())
        {
            return Err(EngineError::invalid_input(
                "Choose a group present in at least one saved limma comparison",
            ));
        }
        let mut ids = BTreeSet::new();
        let mut references = Vec::new();
        for (c, slot) in matrix.columns.iter().zip(&source.cells) {
            references.extend([
                &c.background_check.foreground,
                &c.background_check.background,
            ]);
            if let Some(g) = slot.source.as_deref()
                && let Some(o) = &g.overlap
            {
                references.push(&g.group);
                for id in o
                    .background_hit_gene_ids
                    .iter()
                    .chain(&o.group_outside_background_gene_ids)
                {
                    if !valid_label(id) {
                        return Err(EngineError::invalid_input("Invalid group gene ID"));
                    }
                    ids.insert(id);
                    if ids.len() * width > 100_000 {
                        return Err(EngineError::invalid_input(
                            "Gene heatmap exceeds 100000 cells",
                        ));
                    }
                }
            }
        }
        if ids.is_empty() {
            return Err(EngineError::invalid_input(
                "No saved group membership partition available",
            ));
        }
        // Missing context permits an explicitly limited ID-only display, never a known mismatch.
        references.retain(|a| a.context.is_some() || a.index_evidence.is_some());
        if !references.is_empty()
            && matches!(
                compare_contexts(&references),
                GeneSetContextComparison::Incompatible | GeneSetContextComparison::Invalid
            )
        {
            return Err(EngineError::invalid_input(
                "Gene heatmap references or indexes conflict",
            ));
        }
        let (columns, mut features): (Vec<_>, Vec<_>) = matrix
            .columns
            .iter()
            .zip(&source.cells)
            .map(|(c, slot)| collect_column(c, slot.source.as_deref(), &ids))
            .collect::<Result<Vec<_>, _>>()?
            .into_iter()
            .unzip();
        let unfiltered_gene_count = ids.len();
        let mut rows = Vec::new();
        let mut expanded_cells = 0;
        let needle = options.search.trim().to_lowercase();
        for gene in ids {
            let cells: Vec<_> = matrix
                .columns
                .iter()
                .zip(&source.cells)
                .zip(&mut features)
                .map(|((col, slot), mapped)| {
                    cell(
                        col,
                        slot.source.as_deref(),
                        gene,
                        mapped.remove(gene).unwrap_or_default(),
                    )
                })
                .collect();
            let mut keys = BTreeSet::new();
            for (c, column) in cells.iter().zip(&columns) {
                if let Some(digest) = &column.annotation_sha256 {
                    for f in &c.features {
                        keys.insert(GeneHeatmapProbe {
                            feature_id: f.feature_id.clone(),
                            annotation_sha256: digest.clone(),
                        });
                    }
                }
            }
            let row = GeneHeatmapRow {
                gene_id: gene.clone(),
                cells,
                probes: keys.into_iter().collect(),
            };
            if keep(&row, options.filter, &needle) {
                expanded_cells += width
                    * (1 + if row.probes.len() > 1 {
                        row.probes.len()
                    } else {
                        0
                    });
                if expanded_cells > 100_000 {
                    return Err(EngineError::invalid_input(
                        "Expanded heatmap exceeds 100000 cells; filter the genes",
                    ));
                }
                rows.push(row);
            }
        }
        // Stable partition: retain the exact ID ordering within each section.
        match options.sort {
            GeneHeatmapSort::GeneId => {}
            GeneHeatmapSort::SelectedFirst => rows.sort_by_key(|r| !selected(r)),
            GeneHeatmapSort::ConflictsFirst => rows.sort_by_key(|r| !conflicts(r)),
        }
        let mut limitations = matrix.limitations.clone();
        limitations.extend(source.limitations.iter().cloned());
        if columns.iter().any(|c| {
            c.group_status == Some(GeneSetGroupStatus::NoUsableForegroundIds) && c.limma.is_some()
        }) {
            limitations.push("? Exact ID only: empty selection, group membership unknown.".into());
        }
        Ok(GeneHeatmapReport {
            schema: GENE_HEATMAP_SCHEMA.into(),
            group: group.to_owned(),
            options: options.clone(),
            scale_max,
            columns,
            unfiltered_gene_count,
            rows,
            limitations,
            probe_audit: None,
            tsv: None,
            svg: None,
        })
    }
}
