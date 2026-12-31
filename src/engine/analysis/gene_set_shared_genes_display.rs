//! Long-form audit table and a standalone overview of within-column recurrence.

use super::super::super::groups::text;
use super::super::display::{escape, label};
use super::*;
use std::fmt::Write;

fn error(e: impl std::fmt::Display) -> EngineError {
    EngineError::invalid_input(format!("Cannot export shared genes: {e}"))
}

fn json(value: &impl serde::Serialize) -> Result<String, EngineError> {
    serde_json::to_string(value).map_err(error)
}

#[derive(Default, serde::Serialize)]
struct Record<'a> {
    scope: &'a str,
    column: &'a str,
    source_sha256: &'a str,
    gene_id: String,
    hit_columns: Option<usize>,
    max_hit_groups: Option<usize>,
    in_background: Option<bool>,
    member_groups_json: String,
    hit_groups_json: String,
    recorded_conflict: Option<bool>,
    opposing_probes_json: String,
    group_a: String,
    group_b: String,
    shared_gene_ids_json: String,
    details_json: String,
}

fn unique<'a>(names: impl Iterator<Item = &'a str>) -> Result<(), EngineError> {
    let mut seen = BTreeMap::new();
    for name in names {
        if seen
            .insert(text(name), name)
            .is_some_and(|previous| previous != name)
        {
            return Err(error("Labels collide after spreadsheet escaping"));
        }
    }
    Ok(())
}

impl GentleEngine {
    /// Include column-level exclusions even when there are no shared hits.
    pub fn shared_genes_tsv(report: &SharedGeneOverview) -> Result<String, EngineError> {
        unique(report.columns.iter().map(|c| c.input.label.as_str()))?;
        unique(report.rows.iter().map(|r| r.gene_id.as_str()))?;
        unique(
            report
                .pairs
                .iter()
                .flat_map(|p| [p.left.as_str(), p.right.as_str()]),
        )?;
        let mut writer = csv::WriterBuilder::new()
            .delimiter(b'\t')
            .from_writer(Vec::new());
        writer
            .serialize(Record {
                scope: "overview",
                details_json: json(&report.limitations)?,
                ..Default::default()
            })
            .map_err(error)?;
        for (i, col) in report.columns.iter().enumerate() {
            let name = text(&col.input.label);
            let record = |scope: &'static str| Record {
                scope,
                column: &name,
                source_sha256: &col.sha256,
                ..Default::default()
            };
            writer
                .serialize(Record {
                    details_json: json(col)?,
                    ..record("column")
                })
                .map_err(error)?;
            for row in &report.rows {
                let cell = &row.cells[i];
                writer
                    .serialize(Record {
                        gene_id: text(&row.gene_id),
                        hit_columns: Some(row.hit_columns),
                        max_hit_groups: Some(row.max_hit_groups),
                        in_background: Some(cell.in_background),
                        member_groups_json: json(&cell.member_groups)?,
                        hit_groups_json: json(&cell.hit_groups)?,
                        recorded_conflict: cell.recorded_conflict,
                        opposing_probes_json: json(&cell.opposing_probes)?,
                        ..record("gene")
                    })
                    .map_err(error)?;
            }
            for pair in report.pairs.iter().filter(|p| p.column == col.input.label) {
                writer
                    .serialize(Record {
                        group_a: text(&pair.left),
                        group_b: text(&pair.right),
                        shared_gene_ids_json: json(&pair.gene_ids)?,
                        ..record("pair")
                    })
                    .map_err(error)?;
            }
        }
        String::from_utf8(writer.into_inner().map_err(error)?).map_err(error)
    }

    /// Show discrete group counts, never enrichment, logFC magnitude or significance.
    pub fn shared_genes_svg(report: &SharedGeneOverview) -> String {
        let width = (264 + 150 * report.columns.len()).max(930);
        let y0 = 120 + 18 * report.limitations.len();
        let pairs_y = y0 + 26 * report.rows.len() + 16;
        let height = pairs_y + 62 + 22 * report.pairs.len();
        let mut out = format!(
            r##"<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}" viewBox="0 0 {width} {height}"><rect width="100%" height="100%" fill="white"/><g font-family="monospace" font-size="12" fill="#162530"><text x="18" y="26" font-size="17" font-weight="bold">Shared genes | {} genes, {} nonempty group pairs</text><text x="18" y="49">Number = hit groups in this column. ! = opposing probes. - = no recorded membership.</text><text x="18" y="67">Counts use available partitions only. Columns are not independent replicates.</text>"##,
            report.rows.len(),
            report.pairs.len()
        );
        for (i, note) in report.limitations.iter().enumerate() {
            let _ = write!(
                out,
                r##"<text x="18" y="{}" fill="#89521c">{}</text>"##,
                86 + 18 * i,
                escape(note)
            );
        }
        for (i, col) in report.columns.iter().enumerate() {
            let _ = write!(
                out,
                r#"<g><title>{} | {} | missing: {} | uncounted: {} | conflicts without group: {}</title><text x="{}" y="{}">{}</text></g>"#,
                escape(&col.input.label),
                escape(&col.sha256),
                col.missing_groups.len(),
                col.uncounted_groups.len(),
                col.conflicts_without_group.len(),
                240 + 150 * i,
                y0 - 10,
                label(&col.input.label, 18)
            );
        }
        for (j, row) in report.rows.iter().enumerate() {
            let y = y0 + j * 26;
            let _ = write!(
                out,
                r#"<g><title>{}</title><text x="18" y="{}">{}</text></g>"#,
                escape(&row.gene_id),
                y + 16,
                label(&row.gene_id, 28)
            );
            for (i, cell) in row.cells.iter().enumerate() {
                let x = 240 + 150 * i;
                let (caption, fill) = if cell.recorded_conflict == Some(true) {
                    ("!".into(), "#ffd7b3")
                } else if cell.member_groups.is_empty() {
                    ("-".into(), "#eceff2")
                } else {
                    (
                        cell.hit_groups.len().to_string(),
                        match cell.hit_groups.len() {
                            0 => "#eff4f5",
                            1 => "#cce8e7",
                            _ => "#70c6bd",
                        },
                    )
                };
                let _ = write!(
                    out,
                    r#"<g><title>Hits: {} | Known memberships: {}</title><rect x="{x}" y="{y}" width="146" height="23" fill="{fill}"/><text x="{}" y="{}">{caption}</text></g>"#,
                    escape(&cell.hit_groups.join(", ")),
                    escape(&cell.member_groups.join(", ")),
                    x + 68,
                    y + 16
                );
            }
        }
        let _ = write!(
            out,
            r#"<text x="18" y="{pairs_y}" font-weight="bold">Shared hits within each column | only nonempty pairs</text>"#
        );
        for (j, pair) in report.pairs.iter().enumerate() {
            let line = format!(
                "{} | {} + {} | {}: {}",
                pair.column,
                pair.left,
                pair.right,
                pair.gene_ids.len(),
                pair.gene_ids.join(", ")
            );
            let _ = write!(
                out,
                r#"<g><title>{}</title><text x="18" y="{}">{}</text></g>"#,
                escape(&line),
                pairs_y + 24 + j * 22,
                label(&line, 118)
            );
        }
        out.push_str("</g></svg>");
        out
    }
}
