//! Explicit handoff from a single G8 feature to verified DNA windows.

use super::super::group_worker;
use super::{Arc, GeneHeatmapReport, GentleEngine, Line, RwLock, ScrollArea, Ui, egui};
use crate::engine::gene_probe_navigation::{ProbeFocus, ProbeGeometry, ProbeLocation};
use gentle_protocol::gene_set_groups::LimmaFeature;
use std::path::PathBuf;
use std::sync::mpsc::{Receiver, TryRecvError};

type Selection = (Line, usize);

fn selected_probe(
    report: &GeneHeatmapReport,
    ((r, probe), col): Selection,
) -> Option<&LimmaFeature> {
    let row = report.rows.get(r)?;
    let column = report.columns.get(col)?;
    let cell = row.cells.get(col)?;
    let feature = match probe {
        Some(i) => {
            let key = row.probes.get(i)?;
            if column.annotation_sha256.as_deref()? != key.annotation_sha256.as_str() {
                return None;
            }
            cell.features
                .iter()
                .find(|f| f.feature_id == key.feature_id)?
        }
        None => {
            let [feature] = cell.features.as_slice() else {
                return None;
            };
            if !row.probes.iter().any(|key| {
                key.feature_id == feature.feature_id
                    && column.annotation_sha256.as_deref() == Some(key.annotation_sha256.as_str())
            }) {
                return None;
            }
            feature
        }
    };
    (feature.gene_id.as_ref() == Some(&row.gene_id)).then_some(feature)
}

enum Response {
    Location(ProbeLocation, PathBuf),
    Targets(Vec<ProbeFocus>),
}

#[derive(Default)]
pub(super) struct Locator {
    selected: Option<Selection>,
    last_annotation: Option<(String, PathBuf)>,
    pending: Option<Receiver<Result<Response, String>>>,
    location: Option<ProbeLocation>,
    genome: String,
    targets: Vec<ProbeFocus>,
    message: String,
}

impl Locator {
    fn select(&mut self, selection: Option<Selection>) {
        if selection != self.selected {
            // Dropping the receiver also discards late results for another cell.
            *self = Self {
                selected: selection,
                last_annotation: self.last_annotation.take(),
                ..Default::default()
            };
        }
    }

    fn start(&mut self, work: impl FnOnce() -> Result<Response, String> + Send + 'static) {
        self.message.clear();
        self.targets.clear();
        match group_worker("gene-probe-location", "Locate heatmap probe", work) {
            Ok(rx) => self.pending = Some(rx),
            Err(error) => self.message = error.to_string(),
        }
    }

    fn poll(&mut self) {
        let Some(rx) = &self.pending else { return };
        let outcome = match rx.try_recv() {
            Ok(outcome) => outcome,
            Err(TryRecvError::Disconnected) => Err("Location worker disconnected".into()),
            Err(TryRecvError::Empty) => return,
        };
        self.pending = None;
        match outcome {
            Ok(Response::Location(location, path)) => {
                self.last_annotation = Some((location.annotation_sha256.clone(), path));
                self.genome = location.genome_id.clone().unwrap_or_default();
                self.location = Some(location);
            }
            Ok(Response::Targets(targets)) => self.targets = targets,
            Err(error) => self.message = error,
        }
    }

    pub(super) fn show(
        &mut self,
        ui: &mut Ui,
        engine: &Arc<RwLock<GentleEngine>>,
        report: &Arc<GeneHeatmapReport>,
        selection: Option<Selection>,
    ) -> Option<ProbeFocus> {
        self.select(selection);
        let key = selection?;
        let Some(probe) = selected_probe(report, key) else {
            ui.small("To locate a probe, select one assigned probe line with a value or annotation in this column.");
            return None;
        };
        self.poll();
        ui.separator();
        let column = &report.columns[key.1];
        ui.strong(format!(
            "Locate {} / {}",
            probe.feature_id, column.input.label
        ));
        if self.pending.is_some() {
            ui.horizontal(|ui| {
                ui.spinner();
                if ui.button("Stop waiting").clicked() {
                    self.pending = None;
                    self.message = "Stopped waiting.".into();
                }
            });
            ui.ctx()
                .request_repaint_after(std::time::Duration::from_millis(100));
            return None;
        }
        if !self.message.is_empty() {
            ui.colored_label(ui.visuals().warn_fg_color, &self.message);
        }
        let path_hint = column
            .limma
            .as_ref()
            .map(|r| r.annotation_path.as_str())
            .unwrap_or_default();
        let path = ui
            .horizontal_wrapped(|ui| {
                if let Some((digest, path)) = &self.last_annotation
                    && column.annotation_sha256.as_ref() == Some(digest)
                    && ui
                        .button("Reuse annotation TSV")
                        .on_hover_text(path.display().to_string())
                        .clicked()
                {
                    return Some(path.clone());
                }
                if ui
                    .button("Choose original annotation TSV...")
                    .on_hover_text(format!(
                        "Match the saved SHA-256. Original path: {path_hint}"
                    ))
                    .clicked()
                {
                    return rfd::FileDialog::new()
                        .add_filter("Feature annotation", &["tsv", "txt"])
                        .pick_file();
                }
                None
            })
            .inner;
        if let Some(path) = path {
            self.location = None;
            let report = report.clone();
            self.start(move || {
                let feature = selected_probe(&report, key).ok_or("Select an assigned probe")?;
                let location = ProbeLocation::read(&path, &report.columns[key.1], feature)?;
                Ok(Response::Location(location, path))
            });
            ui.ctx().request_repaint();
            return None;
        }
        let location = self.location.as_ref()?;
        let geometry = match location.geometry {
            ProbeGeometry::Interval(a, b) => format!("{a}..{b}"),
            ProbeGeometry::Junction(a, b) => format!("junction edges {a} and {b}"),
        };
        ui.label(format!(
            "{}: {} | strand {} | annotation exon {}",
            location.chromosome,
            geometry,
            location.strand.as_deref().unwrap_or("unknown"),
            location.exon_id.as_deref().unwrap_or("not declared")
        ))
        .on_hover_text(&location.annotation_sha256);
        ui.small("Verify the TSV uses this genome and 1-based inclusive positions. Overlap does not establish an isoform or prove splicing.");
        let find = ui
            .horizontal_wrapped(|ui| {
                ui.label("Genome ID");
                if location.genome_id.is_some() {
                    ui.monospace(&self.genome);
                } else if ui
                    .add(
                        egui::TextEdit::singleline(&mut self.genome)
                            .desired_width(175.0)
                            .hint_text("Declare exact genome ID"),
                    )
                    .changed()
                {
                    self.targets.clear();
                    self.message.clear();
                }
                ui.add_enabled(
                    !self.genome.trim().is_empty(),
                    egui::Button::new("Confirm and find in project"),
                )
                .clicked()
            })
            .inner;
        if find {
            let engine = engine.clone();
            let genome = self.genome.trim().to_owned();
            let location = location.clone();
            self.start(move || {
                engine
                    .read()
                    .map_err(|_| "Cannot read project")?
                    .probe_navigation_targets(&location, &genome)
                    .map(Response::Targets)
            });
            ui.ctx().request_repaint();
            return None;
        }
        target_buttons(ui, ("probe_targets", key), &self.targets)
    }
}

pub(super) fn target_buttons(
    ui: &mut Ui,
    id: impl std::hash::Hash,
    targets: &[ProbeFocus],
) -> Option<ProbeFocus> {
    if targets.is_empty() {
        return None;
    }
    ui.small("Choose a DNA window and interval (local positions, 1-based inclusive).");
    let mut focus = None;
    let h = ui.spacing().interact_size.y;
    ScrollArea::vertical()
        .id_salt(id)
        .max_height(155.0)
        .show_rows(ui, h, targets.len(), |ui, range| {
            for target in &targets[range] {
                let text = format!(
                    "{}  |  {}  |  {}..{}",
                    target.seq_id,
                    target.description,
                    target.start + 1,
                    target.end_exclusive
                );
                if ui
                    .add(egui::Button::new(&text).truncate())
                    .on_hover_text(text)
                    .clicked()
                {
                    focus = Some(target.clone());
                }
            }
        });
    focus
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn gene_probe_navigation_inspector_requires_one_exact_feature_and_column_digest() {
        let dir = tempfile::tempdir().unwrap();
        let request = GentleEngine::synthetic_gene_heatmap(dir.path());
        let mut report = GentleEngine::inspect_gene_heatmap(&request).unwrap();
        assert!(selected_probe(&report, ((2, None), 0)).is_none());
        assert_eq!(
            selected_probe(&report, ((2, Some(1)), 0))
                .unwrap()
                .feature_id,
            "c2"
        );
        assert_eq!(
            selected_probe(&report, ((0, None), 1)).unwrap().feature_id,
            "p1"
        );
        report.columns[0].annotation_sha256 = Some("different".into());
        assert!(selected_probe(&report, ((2, Some(1)), 0)).is_none());
        assert!(selected_probe(&report, ((5, None), 0)).is_none());
    }

    #[test]
    fn gene_probe_navigation_inspector_discards_late_location_after_selection_changes() {
        let mut locator = Locator::default();
        locator.select(Some(((2, Some(0)), 1)));
        let (tx, rx) = std::sync::mpsc::channel();
        locator.pending = Some(rx);
        locator.genome = "example".into();
        locator.select(Some(((2, Some(1)), 1)));
        assert!(tx.send(Err("late location".into())).is_err());
        assert!(locator.pending.is_none() && locator.genome.is_empty());
    }
}
