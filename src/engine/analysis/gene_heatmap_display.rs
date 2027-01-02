//! Signed logFC tiles and long-form exports for the gene-level view.

use super::super::super::groups::text;
use super::super::display::{compact, escape, label, rgb};
use super::*;
use std::fmt::Write;

fn number(x: Option<f64>) -> String {
    x.map(|n| n.to_string()).unwrap_or_default()
}

fn error(e: impl std::fmt::Display) -> EngineError {
    EngineError::invalid_input(format!("Cannot export gene heatmap TSV: {e}"))
}

// Keep TSV enum fields identical to the JSON contract, not Rust debug names.
pub(super) fn code(value: Option<impl serde::Serialize>) -> Result<String, EngineError> {
    match serde_json::to_value(value).map_err(error)? {
        serde_json::Value::String(name) => Ok(name),
        serde_json::Value::Null => Ok(String::new()),
        _ => Err(error("Expected a status name")),
    }
}

pub(super) fn unique_labels<'a>(ids: impl Iterator<Item = &'a str>) -> Result<(), EngineError> {
    let mut seen = BTreeMap::new();
    for id in ids {
        if seen.insert(text(id), id).is_some_and(|prev| prev != id) {
            return Err(error("Labels collide after spreadsheet escaping"));
        }
    }
    Ok(())
}

pub(crate) struct GeneTile {
    pub caption: String,
    pub fill: [u8; 3],
    pub ink: [u8; 3],
    pub detail: String,
}

fn signed(value: f64) -> String {
    if value < 0.0 {
        format!("-{}", compact(-value))
    } else {
        compact(value)
    }
}

impl GentleEngine {
    /// Blue for negative, red for positive, with an explicit neutral zero.
    pub(crate) fn gene_heatmap_color(fraction: f64) -> [u8; 3] {
        let start = [250.0, 249.0, 245.0];
        let end = if fraction < 0.0 {
            [27.0, 79.0, 151.0]
        } else {
            [167.0, 37.0, 46.0]
        };
        std::array::from_fn(|i| {
            (start[i] + fraction.abs().min(1.0) * (end[i] - start[i])).round() as u8
        })
    }

    /// The gene line has a numeric colour only for a single complete feature.
    pub(crate) fn gene_heatmap_tile(
        column: &GeneHeatmapColumn,
        cell: &GeneHeatmapCell,
        probe: Option<&GeneHeatmapProbe>,
        scale: f64,
    ) -> GeneTile {
        let feature = match probe {
            Some(p) if column.annotation_sha256.as_ref() == Some(&p.annotation_sha256) => cell
                .features
                .binary_search_by(|f| f.feature_id.cmp(&p.feature_id))
                .ok()
                .map(|i| &cell.features[i]),
            None if cell.features.len() == 1 => cell.features.first(),
            _ => None,
        };
        let mut tile = GeneTile {
            caption: String::new(),
            fill: [226, 230, 233],
            ink: [22, 37, 48],
            detail: format!(
                "{:?} | {}",
                cell.status,
                match cell.selected {
                    Some(true) => "selected gene",
                    Some(false) if cell.in_background == Some(false) =>
                        "outside the assayed background",
                    Some(false) => "not selected",
                    None if cell.status == State::NotMember =>
                        "not in this group's saved member list",
                    None => "membership not established",
                }
            ),
        };
        if let Some(f) = feature {
            let _ = write!(
                tile.detail,
                "\n{} | {:?} | logFC {} | adjusted p {}",
                f.feature_id,
                f.status,
                f.log_fc.map_or_else(|| "NA".into(), |x| x.to_string()),
                f.adj_p.map_or_else(|| "NA".into(), |x| x.to_string())
            );
            if let (Some(fc), Some(_)) = (f.log_fc, f.adj_p) {
                tile.caption = signed(fc);
                tile.fill = Self::gene_heatmap_color(fc / scale);
                if fc.abs() / scale > 0.62 {
                    tile.ink = [255; 3];
                }
            } else {
                tile.caption = f
                    .log_fc
                    .map_or_else(|| "no logFC".into(), |v| format!("{} (p NA)", signed(v)));
            }
        } else if probe.is_some() {
            tile.caption = "-".into();
            tile.detail = "No matching probe in this column".into();
            return tile;
        } else {
            tile.caption = match cell.status {
                State::MissingGroup => "no group".into(),
                State::NoCounts => "no counts".into(),
                State::NotMember => "not member".into(),
                State::NoMeasurements => "no limma".into(),
                State::NoProbe => "no probe".into(),
                State::Multiple => format!("{} probes", cell.features.len()),
                State::Conflict => format!("conflict ({})", cell.features.len()),
                State::Measured | State::Incomplete => "NA".into(),
            };
        }
        if cell.selected.is_none() && cell.in_background.is_some() {
            tile.caption.push_str(" ?");
        } else if cell.selected == Some(true) && probe.is_none() {
            tile.caption.push_str(" *");
        }
        tile
    }

    /// Each selected gene row keeps all its features. Unassigned records are column-scoped.
    pub fn gene_heatmap_tsv(report: &GeneHeatmapReport) -> Result<String, EngineError> {
        unique_labels(report.columns.iter().map(|c| c.input.label.as_str()))?;
        unique_labels(report.rows.iter().map(|r| r.gene_id.as_str()))?;
        unique_labels(
            report
                .rows
                .iter()
                .flat_map(|r| r.probes.iter().map(|p| p.feature_id.as_str()))
                .chain(
                    report
                        .columns
                        .iter()
                        .flat_map(|c| c.unassigned.iter().map(|f| f.feature_id.as_str())),
                ),
        )?;
        let mut writer = csv::WriterBuilder::new()
            .delimiter(b'\t')
            .from_writer(Vec::new());
        writer
            .write_record([
                "scope",
                "group",
                "gene_id",
                "column",
                "source_sha256",
                "contrast",
                "direction",
                "group_status",
                "cell_status",
                "selected",
                "in_background",
                "feature_id",
                "feature_status",
                "logFC",
                "adj.P.Val",
                "annotations_json",
                "min_abs_logfc",
                "max_adj_p",
                "contrast_sha256",
                "annotation_sha256",
                "limitations_json",
            ])
            .map_err(error)?;
        let warnings = serde_json::to_string(&report.limitations).map_err(error)?;
        let mut emit = |c: &GeneHeatmapColumn,
                        gene: &str,
                        cell: Option<&GeneHeatmapCell>,
                        f: Option<&LimmaFeature>|
         -> Result<(), EngineError> {
            let req = c.limma.as_ref();
            let field = |v: Option<bool>| v.map(|b| b.to_string()).unwrap_or_default();
            writer
                .write_record([
                    if cell.is_some() { "gene" } else { "unassigned" }.to_owned(),
                    if cell.is_some() {
                        text(&report.group)
                    } else {
                        String::new()
                    },
                    text(gene),
                    text(&c.input.label),
                    c.sha256.clone(),
                    req.map(|r| text(&r.contrast)).unwrap_or_default(),
                    code(req.map(|r| r.direction))?,
                    code(c.group_status)?,
                    code(cell.map(|x| x.status))?,
                    field(cell.and_then(|x| x.selected)),
                    field(cell.and_then(|x| x.in_background)),
                    f.map(|v| text(&v.feature_id)).unwrap_or_default(),
                    code(f.map(|v| v.status))?,
                    number(f.and_then(|v| v.log_fc)),
                    number(f.and_then(|v| v.adj_p)),
                    f.map(|v| serde_json::to_string(&v.annotations))
                        .transpose()
                        .map_err(error)?
                        .unwrap_or_default(),
                    number(req.map(|r| r.min_abs_logfc)),
                    number(req.map(|r| r.max_adj_p)),
                    text(c.contrast_sha256.as_deref().unwrap_or_default()),
                    text(c.annotation_sha256.as_deref().unwrap_or_default()),
                    warnings.clone(),
                ])
                .map_err(error)
        };
        for row in &report.rows {
            for (c, cell) in report.columns.iter().zip(&row.cells) {
                if cell.features.is_empty() {
                    emit(c, &row.gene_id, Some(cell), None)?;
                }
                for f in &cell.features {
                    emit(c, &row.gene_id, Some(cell), Some(f))?;
                }
            }
        }
        for c in &report.columns {
            for f in &c.unassigned {
                emit(c, "", None, Some(f))?;
            }
        }
        String::from_utf8(writer.into_inner().map_err(error)?).map_err(error)
    }

    /// Expand every multi-probe row for a standalone, noninteractive figure.
    pub fn gene_heatmap_svg(report: &GeneHeatmapReport) -> String {
        let width = (300 + report.columns.len() * 164).max(920);
        let mut y = 154 + report.limitations.len() * 19;
        let lines: usize = report
            .rows
            .iter()
            .map(|r| {
                1 + if r.probes.len() > 1 {
                    r.probes.len()
                } else {
                    0
                }
            })
            .sum();
        let height = y + lines * 32 + 24;
        let mut out = format!(
            r##"<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}" viewBox="0 0 {width} {height}"><rect width="100%" height="100%" fill="white"/><g font-family="monospace" font-size="12" fill="#162530"><title>{}</title><text x="20" y="26" font-size="17" font-weight="bold">{} | {} of {} genes</text>"##,
            escape(&report.group),
            label(&report.group, 56),
            report.rows.len(),
            report.unfiltered_gene_count
        );
        for i in 0..41 {
            let _ = write!(
                out,
                r#"<rect x="{}" y="40" width="5" height="13" fill="{}"/>"#,
                20 + i * 5,
                rgb(Self::gene_heatmap_color(i as f64 / 20.0 - 1.0))
            );
        }
        let _ = write!(
            out,
            r#"<text x="240" y="52">logFC: -{0} to +{0} | * selected gene | grey: see label | - no matching probe</text><text x="20" y="75">Saved measurements only. No probe averaging or test between columns. Unassigned probes excluded.</text>"#,
            signed(report.scale_max)
        );
        for (i, s) in report.limitations.iter().enumerate() {
            let _ = write!(
                out,
                r##"<text x="20" y="{}" fill="#883813">{}</text>"##,
                96 + i * 19,
                escape(s)
            );
        }
        for (i, c) in report.columns.iter().enumerate() {
            let x = 362 + 164 * i;
            let subtitle = c
                .limma
                .as_ref()
                .map(|r| format!("{:?}: {}", r.direction, r.contrast))
                .unwrap_or_else(|| "No limma".into());
            let _ = write!(
                out,
                r#"<g><title>{} | {} | {}</title><text x="{x}" y="{}" text-anchor="middle" font-weight="bold">{}</text><text x="{x}" y="{}" text-anchor="middle">{}</text></g>"#,
                escape(&c.input.label),
                escape(&subtitle),
                escape(&c.sha256),
                y - 27,
                label(&c.input.label, 20),
                y - 9,
                label(&subtitle, 20)
            );
        }
        for row in &report.rows {
            let keys = row.probes.iter().filter(|_| row.probes.len() > 1).map(Some);
            for key in std::iter::once(None).chain(keys) {
                let (name, x, weight) = match key {
                    Some(p) => (p.feature_id.clone(), 38, "normal"),
                    None if row.probes.len() == 1 => (
                        format!("{} / {}", row.gene_id, row.probes[0].feature_id),
                        20,
                        "bold",
                    ),
                    None => (row.gene_id.clone(), 20, "bold"),
                };
                let _ = write!(
                    out,
                    r#"<g><title>{} {}</title><text x="{x}" y="{}" font-weight="{weight}">{}</text>"#,
                    escape(&name),
                    key.map(|p| escape(&p.annotation_sha256))
                        .unwrap_or_default(),
                    y + 19,
                    label(&name, 31)
                );
                for (i, (c, cell)) in report.columns.iter().zip(&row.cells).enumerate() {
                    let tile = Self::gene_heatmap_tile(c, cell, key, report.scale_max);
                    let x = 280 + i * 164;
                    let _ = write!(
                        out,
                        r#"<g><title>{}</title><rect x="{x}" y="{y}" width="161" height="30" rx="3" fill="{}"/><text x="{}" y="{}" text-anchor="middle" fill="{}">{}</text></g>"#,
                        escape(&tile.detail),
                        rgb(tile.fill),
                        x + 80,
                        y + 19,
                        rgb(tile.ink),
                        escape(&tile.caption)
                    );
                }
                out.push_str("</g>");
                y += 32;
            }
        }
        out.push_str("</g></svg>\n");
        out
    }
}
