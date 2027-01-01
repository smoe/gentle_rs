//! Shared colour mapping, standalone SVG and spreadsheet-safe long-form TSV.

use super::super::groups::text;
use super::*;
use gentle_protocol::gene_set_groups::GeneSetEnrichmentStatus as Test;
use std::fmt::Write;

fn status(cell: &HeatmapCell) -> &'static str {
    let Some(source) = &cell.source else {
        return "missing_group";
    };
    match source.enrichment.as_ref().map(|test| test.status) {
        Some(Test::Tested) => "tested",
        Some(Test::NoCounts) => "no_counts",
        Some(Test::ReviewRequired) => "review_required",
        Some(Test::NoContrast) => "no_contrast",
        Some(Test::IdOnly) => "id_only",
        None if source.overlap.is_none() => "no_counts",
        None if source.status == Status::IdOnly => "id_only",
        None if source.needs_review => "review_required",
        None => "counts_only",
    }
}

pub(super) fn compact(v: f64) -> String {
    if v == 0.0 {
        return "0".into();
    }
    if !(0.001..10000.0).contains(&v) || (v < 1.0 && v > 0.9995) {
        return format!("{v:.3e}");
    }
    format!("{v:.3}")
        .trim_end_matches('0')
        .trim_end_matches('.')
        .into()
}

pub(super) fn escape(s: &str) -> String {
    // XML 1.0 Char excludes these even in numeric references. Keep the report intact.
    s.replace(
        |c: char| matches!(c, '\0'..='\u{8}' | '\u{b}' | '\u{c}' | '\u{e}'..='\u{1f}' | '\u{fffe}' | '\u{ffff}'),
        "\u{fffd}",
    )
    .replace('&', "&amp;")
        .replace('<', "&lt;")
        .replace('>', "&gt;")
        .replace('"', "&quot;")
        .replace('\'', "&apos;")
}

pub(super) fn label(s: &str, width: usize) -> String {
    if s.chars().count() <= width {
        return escape(s);
    }
    format!(
        "{}...",
        escape(&s.chars().take(width - 3).collect::<String>())
    )
}

pub(super) fn rgb([r, g, b]: [u8; 3]) -> String {
    format!("#{r:02x}{g:02x}{b:02x}")
}

impl GentleEngine {
    /// Linear display in fold units or the already recorded negative log10 adjusted probability.
    pub(crate) fn heatmap_color(metric: HeatmapMetric, fraction: f64) -> [u8; 3] {
        let start = [239.0, 245.0, 246.0];
        let end = match metric {
            HeatmapMetric::Fold => [0.0, 98.0, 101.0],
            HeatmapMetric::AdjustedP => [139.0, 49.0, 24.0],
        };
        std::array::from_fn(|i| {
            (start[i] + fraction.clamp(0.0, 1.0) * (end[i] - start[i])).round() as u8
        })
    }

    /// Display value, fill and text colours. Non-tested cells never use the quantitative ramp.
    pub(crate) fn heatmap_tile(
        cell: &HeatmapCell,
        metric: HeatmapMetric,
        scale_max: f64,
    ) -> (String, [u8; 3], [u8; 3]) {
        let dark = [18, 35, 48];
        let stats = cell
            .source
            .as_ref()
            .and_then(|s| s.enrichment.as_ref()?.statistics.as_ref());
        let Some(s) = stats else {
            let mut reason = status(cell).replace('_', " ");
            if let Some(o) = cell.source.as_ref().and_then(|s| s.overlap.as_ref()) {
                if reason == "review required" {
                    reason = "review".into();
                }
                reason = format!("{} | {reason}", o.foreground_hits);
            }
            return (reason, [229, 230, 232], dark);
        };
        let (caption, amount) = match metric {
            HeatmapMetric::Fold => (compact(s.fold_enrichment), s.fold_enrichment),
            HeatmapMetric::AdjustedP => (
                s.adjusted_p_value
                    .map(compact)
                    .unwrap_or_else(|| format!("10^({:.1})", s.log10_adjusted_p_value)),
                -s.log10_adjusted_p_value,
            ),
        };
        let fill = Self::heatmap_color(metric, amount / scale_max);
        let ink = if u32::from(fill[0]) * 299 + u32::from(fill[1]) * 587 + u32::from(fill[2]) * 114
            < 132000
        {
            [255, 255, 255]
        } else {
            dark
        };
        (caption, fill, ink)
    }

    /// Export exactly one row per matrix position. Missing values are empty, not zero.
    pub fn gene_set_heatmap_tsv(report: &GeneSetHeatmapReport) -> Result<String, EngineError> {
        fn error(e: impl std::fmt::Display) -> EngineError {
            EngineError::internal(format!("Cannot serialize heatmap: {e}"))
        }
        if report
            .columns
            .iter()
            .map(|c| text(&c.input.label))
            .collect::<BTreeSet<_>>()
            .len()
            != report.columns.len()
            || report
                .rows
                .iter()
                .map(|r| text(&r.label))
                .collect::<BTreeSet<_>>()
                .len()
                != report.rows.len()
        {
            return Err(error("Labels collide after spreadsheet escaping"));
        }
        let mut writer = csv::WriterBuilder::new()
            .delimiter(b'\t')
            .from_writer(Vec::new());
        writer
            .write_record([
                "group",
                "column",
                "source_sha256",
                "contrast",
                "direction",
                "status",
                "membership_status",
                "selection_hits",
                "selection_size",
                "background_hits",
                "background_size",
                "fold_enrichment",
                "adjusted_p_value",
                "log10_adjusted_p_value",
                "hit_ids_json",
                "common_to_all_json",
                "only_here_json",
                "shared_with_some_json",
                "measurements_json",
                "matrix_limits_json",
                "group_limits_json",
                "min_abs_logfc",
                "max_adj_p",
                "contrast_sha256",
                "annotation_sha256",
            ])
            .map_err(error)?;
        let matrix_limits = serde_json::to_string(&report.limitations).map_err(error)?;
        let names = |values: Option<&Vec<String>>| -> Result<String, EngineError> {
            values
                .map(serde_json::to_string)
                .transpose()
                .map(Option::unwrap_or_default)
                .map_err(error)
        };
        for (i, column) in report.columns.iter().enumerate() {
            let mut measurements = BTreeMap::<&str, Vec<_>>::new();
            if let Some(data) = &column.limma {
                for f in &data.features {
                    if let Some(id) = f.gene_id.as_deref() {
                        measurements.entry(id).or_default().push(f);
                    }
                }
            }
            for row in &report.rows {
                let cell = row
                    .cells
                    .get(i)
                    .ok_or_else(|| error("Missing matrix cell"))?;
                let group = cell.source.as_deref();
                let o = group.and_then(|g| g.overlap.as_ref());
                let s = group.and_then(|g| g.enrichment.as_ref()?.statistics.as_ref());
                let hits = o.map(|o| &o.foreground_hit_gene_ids);
                let features = if let (Some(_), Some(ids)) = (&column.limma, hits) {
                    let rows = ids
                        .iter()
                        .filter_map(|id| measurements.get(id.as_str()))
                        .flatten()
                        .collect::<Vec<_>>();
                    serde_json::to_string(&rows).map_err(error)?
                } else {
                    String::new()
                };
                let request = column.limma.as_ref().map(|l| &l.request);
                writer
                    .write_record([
                        text(&row.label),
                        text(&column.input.label),
                        column.sha256.clone(),
                        request.map(|r| text(&r.contrast)).unwrap_or_default(),
                        request
                            .map(|r| format!("{:?}", r.direction).to_lowercase())
                            .unwrap_or_default(),
                        status(cell).into(),
                        group
                            .map(|g| serde_json::to_string(&g.status))
                            .transpose()
                            .map_err(error)?
                            .unwrap_or_default()
                            .trim_matches('"')
                            .to_owned(),
                        o.map(|v| v.foreground_hits.to_string()).unwrap_or_default(),
                        o.map(|v| v.foreground_total.to_string())
                            .unwrap_or_default(),
                        o.map(|v| v.background_hits.to_string()).unwrap_or_default(),
                        o.map(|v| v.background_total.to_string())
                            .unwrap_or_default(),
                        s.map(|s| s.fold_enrichment.to_string()).unwrap_or_default(),
                        s.and_then(|s| s.adjusted_p_value)
                            .map(|p| p.to_string())
                            .unwrap_or_default(),
                        s.map(|s| s.log10_adjusted_p_value.to_string())
                            .unwrap_or_default(),
                        names(hits)?,
                        names(row.common_to_all.as_ref())?,
                        names(cell.only_here.as_ref())?,
                        names(cell.shared_with_some.as_ref())?,
                        features,
                        matrix_limits.clone(),
                        serde_json::to_string(&row.limitations).map_err(error)?,
                        request
                            .map(|r| r.min_abs_logfc.to_string())
                            .unwrap_or_default(),
                        request.map(|r| r.max_adj_p.to_string()).unwrap_or_default(),
                        column
                            .limma
                            .as_ref()
                            .map(|l| text(&l.contrast_sha256))
                            .unwrap_or_default(),
                        column
                            .limma
                            .as_ref()
                            .map(|l| text(&l.annotation_sha256))
                            .unwrap_or_default(),
                    ])
                    .map_err(error)?;
            }
        }
        String::from_utf8(writer.into_inner().map_err(error)?).map_err(error)
    }

    /// A self-contained, fixed-grid figure with visible cautions and full labels in titles.
    pub fn gene_set_heatmap_svg(report: &GeneSetHeatmapReport) -> String {
        let label_width = 278;
        let width = (label_width + report.columns.len() * 164 + 22).max(860);
        let top = 140 + 19 * report.limitations.len();
        let height = top + report.rows.len() * 36 + 32;
        let mut svg = format!(
            r##"<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}" viewBox="0 0 {width} {height}"><rect width="100%" height="100%" fill="white"/><g font-family="monospace" font-size="12" fill="#172b37">"##
        );
        let (title, scale) = match report.metric {
            HeatmapMetric::Fold => ("Observed / expected", "fold"),
            HeatmapMetric::AdjustedP => ("BH-adjusted p (within each report)", "-log10(p)"),
        };
        let _ = write!(
            svg,
            r##"<text x="20" y="27" font-size="17" font-weight="bold">Gene groups | {title}</text><text x="20" y="52">Colour: 0</text>"##
        );
        for i in 0..24 {
            let _ = write!(
                svg,
                r#"<rect x="{}" y="40" width="8" height="13" fill="{}"/>"#,
                95 + i * 8,
                rgb(Self::heatmap_color(report.metric, i as f64 / 23.0))
            );
        }
        let _ = write!(
            svg,
            r##"<text x="298" y="52">{}+ {scale} | grey: untested (hits if known) or missing</text><text x="20" y="76">! membership comparison withheld | descriptive only; no test between conditions</text>"##,
            report.scale_max
        );
        for (i, reason) in report.limitations.iter().enumerate() {
            let _ = write!(
                svg,
                r##"<text x="20" y="{}" fill="#87351d">{}</text>"##,
                96 + i * 19,
                escape(reason)
            );
        }
        for (i, col) in report.columns.iter().enumerate() {
            let x = label_width + i * 164 + 81;
            let name = &col.input.label;
            let _ = write!(
                svg,
                r#"<g><title>{} | {}</title><text x="{x}" y="{}" text-anchor="middle" font-weight="bold">{}</text>"#,
                escape(name),
                escape(&col.sha256),
                top - 25,
                label(name, 20)
            );
            if let Some(l) = &col.limma {
                let _ = write!(
                    svg,
                    r#"<text x="{x}" y="{}" text-anchor="middle">{:?}: {}</text>"#,
                    top - 8,
                    l.request.direction,
                    label(&l.request.contrast, 13)
                );
            }
            svg.push_str("</g>");
        }
        for (j, row) in report.rows.iter().enumerate() {
            let y = top + j * 36;
            let caution = if row.common_to_all.is_none() {
                "! "
            } else {
                ""
            };
            let _ = write!(
                svg,
                r#"<g><title>{}: {}</title><text x="20" y="{}">{caution}{}</text>"#,
                escape(&row.label),
                escape(&row.limitations.join(" ")),
                y + 21,
                label(&row.label, 31)
            );
            for (i, cell) in row.cells.iter().enumerate() {
                let x = label_width + i * 164;
                let (value, fill, ink) = Self::heatmap_tile(cell, report.metric, report.scale_max);
                let _ = write!(
                    svg,
                    r#"<rect x="{x}" y="{y}" width="162" height="34" rx="3" fill="{}"/><text x="{}" y="{}" text-anchor="middle" fill="{}">{}</text>"#,
                    rgb(fill),
                    x + 81,
                    y + 21,
                    rgb(ink),
                    escape(&value)
                );
            }
            svg.push_str("</g>");
        }
        svg.push_str("</g></svg>\n");
        svg
    }
}
