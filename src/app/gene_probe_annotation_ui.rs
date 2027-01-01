//! Optional, cell-bound G13 audit. Never hand supplementary positions to the G10 locator.

use super::super::group_worker;
use super::{Arc, GeneHeatmapReport, GentleEngine, Line, ScrollArea, Ui, egui};
use gentle_protocol::gene_heatmap::{
    ProbeAnnotationAudit, ProbeAnnotationRequest, ProbeAnnotationStatus as Status,
    ProbeCoordinateSystem, ProbeGeometry,
};
use std::path::Path;
use std::sync::mpsc::{Receiver, TryRecvError};

type Outcome = Result<ProbeAnnotationAudit, String>;

#[derive(Default)]
pub(super) struct AuditPanel {
    cell: Option<(usize, usize)>,
    original: String,
    coordinates: String,
    genome: String,
    confirmed: bool,
    pending: Option<Receiver<Outcome>>,
    result: Option<ProbeAnnotationAudit>,
    message: String,
}

fn select_file(ui: &mut Ui, label: &str, path: &mut String) -> bool {
    let mut changed = false;
    ui.horizontal_wrapped(|ui| {
        if ui.button(label).clicked()
            && let Some(chosen) = rfd::FileDialog::new()
                .add_filter("Annotation TSV", &["tsv", "txt"])
                .pick_file()
        {
            *path = chosen.to_str().unwrap_or_default().into();
            changed = true;
        }
        let name = Path::new(path.as_str())
            .file_name()
            .and_then(|s| s.to_str())
            .unwrap_or("No file selected");
        ui.label(name).on_hover_text(path.as_str());
    });
    changed
}

impl AuditPanel {
    fn select(&mut self, cell: Option<(usize, usize)>, report: &GeneHeatmapReport) {
        if cell == self.cell {
            return;
        }
        if cell.is_some() && self.cell.map(|(_, i)| i) == cell.map(|(_, i)| i) {
            self.cell = cell;
            self.pending = None;
            self.result = None;
            self.message.clear();
        } else {
            *self = Self {
                cell,
                genome: cell
                    .and_then(|(_, i)| report.columns[i].limma.as_ref())
                    .and_then(|l| l.genome_id.clone())
                    .unwrap_or_default(),
                ..Self::default()
            };
        }
    }

    fn poll(&mut self, ui: &mut Ui) {
        let Some(rx) = &self.pending else { return };
        match rx.try_recv() {
            Ok(Ok(result)) => self.result = Some(result),
            Ok(Err(message)) => self.message = message,
            Err(TryRecvError::Disconnected) => {
                self.message = "Annotation worker disconnected.".into()
            }
            Err(TryRecvError::Empty) => {
                ui.ctx()
                    .request_repaint_after(std::time::Duration::from_millis(100));
                return;
            }
        }
        self.pending = None;
    }

    pub(super) fn show(
        &mut self,
        ui: &mut Ui,
        report: &Arc<GeneHeatmapReport>,
        selection: Option<(Line, usize)>,
    ) {
        let cell = selection.map(|((r, _), i)| (r, i));
        self.select(cell, report);
        let Some((r, i)) = cell else { return };
        let row = &report.rows[r];
        let column = &report.columns[i];
        if row.cells[i].features.is_empty() || column.limma.is_none() {
            return;
        }
        self.poll(ui);
        ui.collapsing("Check additional probe annotation", |ui| {
            ui.label(format!(
                "{} / {} | All {} assigned features",
                row.gene_id,
                column.input.label,
                row.cells[i].features.len()
            ));
            ui.small(
                "Check a second TSV without changing the saved mapping or opening the DNA map.",
            );
            if self.pending.is_some() {
                ui.horizontal(|ui| {
                    ui.spinner();
                    if ui.button("Stop waiting").clicked() {
                        self.pending = None;
                        self.message = "Stopped waiting.".into();
                    }
                });
                return;
            }
            let original = select_file(ui, "Original G6 mapping...", &mut self.original);
            let extra = select_file(ui, "Additional coordinates...", &mut self.coordinates);
            let genome = ui
                .horizontal_wrapped(|ui| {
                    ui.label("Genome ID");
                    ui.text_edit_singleline(&mut self.genome).changed()
                })
                .inner;
            if original || extra || genome {
                self.confirmed = false;
            }
            let changed = ui
                .checkbox(
                    &mut self.confirmed,
                    "The additional coordinates are 1-based inclusive on this genome.",
                )
                .changed();
            if changed || original || extra || genome {
                self.result = None;
                self.message.clear();
            }
            let ready = self.confirmed
                && !self.genome.trim().is_empty()
                && !self.original.is_empty()
                && !self.coordinates.is_empty();
            if ui
                .add_enabled(ready, egui::Button::new("Check assignments"))
                .clicked()
            {
                let request = ProbeAnnotationRequest {
                    column: column.input.label.clone(),
                    gene_id: row.gene_id.clone(),
                    original_path: self.original.clone(),
                    coordinates_path: self.coordinates.clone(),
                    genome_id: self.genome.clone(),
                    coordinate_system: ProbeCoordinateSystem::OneBasedInclusive,
                    expected_coordinates_sha256: None,
                };
                self.result = None;
                self.message.clear();
                let snapshot = report.clone();
                match group_worker(
                    "gene-probe-audit",
                    "Check additional probe annotation",
                    move || GentleEngine::audit_gene_probes(&snapshot, &request),
                ) {
                    Ok(rx) => self.pending = Some(rx),
                    Err(e) => self.message = e.to_string(),
                }
                ui.ctx().request_repaint();
            }
            if !self.message.is_empty() {
                ui.label(&self.message);
            }
            if let Some(result) = &self.result {
                show_audit(ui, result);
            }
        });
    }
}

fn show_audit(ui: &mut Ui, report: &ProbeAnnotationAudit) {
    ui.horizontal_wrapped(|ui| {
        if ui
            .button("Copy audit JSON")
            .on_hover_text("Includes both local paths and SHA-256 digests.")
            .clicked()
            && let Ok(json) = serde_json::to_string_pretty(report)
        {
            ui.ctx().copy_text(json);
        }
        ui.small("Declared genome only. An ID-only hit does not confirm the gene.");
    });
    ui.collapsing("Annotation checksums", |ui| {
        ui.monospace(format!(
            "Original: {}\nAdditional: {}",
            report.original_sha256, report.coordinates_sha256
        ));
    });
    let height = ui.spacing().interact_size.y;
    ScrollArea::both()
        .id_salt((
            "probe_audit",
            &report.request.gene_id,
            &report.request.column,
        ))
        .max_height(165.0)
        .show_rows(ui, height, report.rows.len(), |ui, range| {
            for row in &report.rows[range] {
                let status = match row.status {
                    Status::Matched => "Matched",
                    Status::FeatureIdOnly => "Feature ID only",
                    Status::Missing => "Missing",
                    Status::Conflict => "Conflict",
                    Status::Ambiguous => "Ambiguous",
                    Status::Invalid => "Invalid",
                };
                let detail = match &row.coordinates {
                    Some(c) => {
                        let position = match c.geometry {
                            ProbeGeometry::Interval(a, b) => format!("{a}..{b}"),
                            ProbeGeometry::Junction(a, b) => format!("junction edges {a}, {b}"),
                        };
                        format!(
                            "{}:{} ({})",
                            c.chromosome,
                            position,
                            c.strand.as_deref().unwrap_or("?")
                        )
                    }
                    None => row.reason.clone(),
                };
                ui.label(format!("{} | {status} | {detail}", row.feature_id))
                    .on_hover_text(format!(
                        "{} | original rows: {}, coordinate rows: {}",
                        row.reason, row.original_rows, row.coordinate_rows
                    ));
            }
        });
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn g13_inspector_binds_results_to_gene_and_column_and_discards_late_replies() {
        let dir = tempfile::tempdir().unwrap();
        let req = GentleEngine::synthetic_probe_audit(dir.path());
        let mut report = GentleEngine::inspect_gene_heatmap(&req).unwrap();
        let mut panel = AuditPanel::default();
        panel.select(Some((2, 0)), &report);
        panel.result = report.probe_audit.take().map(|a| *a);
        panel.original = "mapping.tsv".into();
        panel.select(Some((2, 0)), &report);
        assert_eq!(panel.result.as_ref().unwrap().rows.len(), 2);
        panel.select(Some((0, 0)), &report);
        assert!(panel.result.is_none());
        assert_eq!(panel.original, "mapping.tsv");
        let (tx, rx) = std::sync::mpsc::channel();
        panel.pending = Some(rx);
        panel.confirmed = true;
        panel.select(Some((0, 1)), &report);
        assert!(tx.send(Err("late".into())).is_err());
        assert!(!panel.confirmed && panel.pending.is_none() && panel.original.is_empty());
    }
}
