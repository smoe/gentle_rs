//! G13 cell audit and explicit G14 navigation from corroborated rows only.

use super::super::group_worker;
use super::navigation::target_buttons;
use super::{Arc, GeneHeatmapReport, GentleEngine, Line, RwLock, ScrollArea, Ui, egui};
use crate::engine::gene_probe_navigation::{LiveProbeAudit, ProbeFocus};
use gentle_protocol::gene_heatmap::{
    ProbeAnnotationAudit, ProbeAnnotationRequest, ProbeAnnotationStatus as Status,
    ProbeCoordinateSystem, ProbeGeometry,
};
use std::collections::BTreeSet;
use std::path::Path;
use std::sync::mpsc::{Receiver, TryRecvError};

type Outcome = Result<LiveProbeAudit, String>;
type Selection = (Line, usize);

fn probe_line(
    report: &GeneHeatmapReport,
    ((r, _), col): Selection,
    audit: &ProbeAnnotationAudit,
    index: usize,
) -> Option<Selection> {
    let row = report.rows.get(r)?;
    let column = report.columns.get(col)?;
    let probe = audit.rows.get(index)?;
    if probe.status != Status::Matched
        || report.group != audit.group
        || row.gene_id != audit.request.gene_id
        || column.input.label != audit.request.column
        || column.sha256 != audit.report_sha256
        || column.contrast_sha256.as_ref() != Some(&audit.contrast_sha256)
        || column.annotation_sha256.as_ref() != Some(&audit.original_sha256)
    {
        return None;
    }
    let line = row.probes.iter().position(|key| {
        key.feature_id == probe.feature_id && key.annotation_sha256 == audit.original_sha256
    })?;
    Some(((r, (row.probes.len() > 1).then_some(line)), col))
}

#[derive(Default)]
pub(super) struct AuditPanel {
    selection: Option<Selection>,
    original: String,
    coordinates: String,
    genome: String,
    confirmed: bool,
    pending: Option<Receiver<Outcome>>,
    result: Option<Arc<LiveProbeAudit>>,
    track_columns: BTreeSet<usize>,
    navigation: ProbeJump,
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
    pub(super) fn take_matrix_request(&mut self) -> Option<super::super::transcripts::Source> {
        let target = self.navigation.matrix_target.take()?;
        let audit = self.result.clone()?;
        let columns = if self.track_columns.is_empty() {
            BTreeSet::from([self.selection?.1])
        } else {
            self.track_columns.clone()
        };
        Some(super::super::transcripts::Source::Heatmap {
            target,
            audit,
            columns,
        })
    }

    pub(super) fn clear_navigation(&mut self) {
        self.navigation = ProbeJump::default();
    }

    fn select(&mut self, selection: Option<Selection>, report: &GeneHeatmapReport) {
        if selection == self.selection {
            return;
        }
        self.clear_navigation();
        let previous = std::mem::replace(&mut self.selection, selection);
        if let (Some(((old, _), i)), Some(((new, _), j))) = (previous, selection)
            && i == j
        {
            // An audit covers the entire cell, but a pending jump belongs to one probe.
            if old == new {
                return;
            }
            self.pending = None;
            self.result = None;
            self.track_columns.clear();
            self.message.clear();
        } else {
            *self = Self {
                selection,
                genome: selection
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
            Ok(Ok(result)) => self.result = Some(Arc::new(result)),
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
        engine: &Arc<RwLock<GentleEngine>>,
        report: &Arc<GeneHeatmapReport>,
        selection: &mut Option<Selection>,
    ) -> Option<ProbeFocus> {
        self.select(*selection, report);
        let current @ ((r, _), i) = (*selection)?;
        let row = &report.rows[r];
        let column = &report.columns[i];
        if row.cells[i].features.is_empty() || column.limma.is_none() {
            return None;
        }
        self.poll(ui);
        let mut focus = None;
        let panel = ui.collapsing("Check additional probe annotation", |ui| {
            ui.label(format!(
                "{} / {} | All {} assigned features",
                row.gene_id,
                column.input.label,
                row.cells[i].features.len()
            ));
            ui.small(
                "Check a second TSV without changing the saved mapping. Only matched probes can be located.",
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
                self.clear_navigation();
                self.result = None;
                self.track_columns.clear();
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
                self.clear_navigation();
                self.result = None;
                self.track_columns.clear();
                self.message.clear();
                let snapshot = report.clone();
                match group_worker(
                    "gene-probe-audit",
                    "Check additional probe annotation",
                    move || LiveProbeAudit::check(&snapshot, &request),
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
                if choose_tracks(ui, report, result, &mut self.track_columns) {
                    self.navigation = ProbeJump::default();
                }
                let clicked = show_audit(ui, result.report(), &self.navigation);
                if let Some(index) = clicked {
                    let Some(line) = probe_line(report, current, result.report(), index) else {
                        self.navigation = ProbeJump::default();
                        self.message = "Probe no longer matches this cell. Check assignments again.".into();
                        return;
                    };
                    self.selection = Some(line);
                    *selection = Some(line);
                }
                focus = self.navigation.show(ui, engine, result, clicked, report, &self.track_columns);
            }
        });
        if panel.body_returned.is_none() || panel.header_response.clicked() {
            self.clear_navigation();
            return None;
        }
        focus
    }
}

fn choose_tracks(
    ui: &mut Ui,
    report: &GeneHeatmapReport,
    audit: &LiveProbeAudit,
    columns: &mut BTreeSet<usize>,
) -> bool {
    let mut changed = false;
    egui::CollapsingHeader::new(format!("Expression tracks on linear DNA ({})", columns.len()))
        .id_salt("expression_columns")
        .show(ui, |ui| {
            ui.small("Choose contrasts, then Find in DNA. Only matched probes from this cell can appear. Leave all unchecked for navigation only.");
            ScrollArea::vertical().id_salt("contrasts").max_height(136.0).show(ui, |ui| {
                for (col, source) in report.columns.iter().enumerate() {
                    let label = &source.input.label;
                    let mut selected = columns.contains(&col);
                    match audit.track_column(report, col) {
                        Ok((contrast, _)) => {
                            if ui.checkbox(&mut selected, format!("{label} / {contrast}")).changed() {
                                changed = true;
                                if selected {
                                    columns.insert(col);
                                } else {
                                    columns.remove(&col);
                                }
                            }
                        }
                        Err(reason) => {
                            ui.add_enabled(false, egui::Checkbox::new(&mut selected, label.as_str()))
                                .on_disabled_hover_text(reason);
                        }
                    }
                }
            });
        });
    changed
}

fn show_audit(ui: &mut Ui, report: &ProbeAnnotationAudit, navigation: &ProbeJump) -> Option<usize> {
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
    let mut clicked = None;
    ScrollArea::both()
        .id_salt((
            "probe_audit",
            &report.request.gene_id,
            &report.request.column,
        ))
        .max_height(165.0)
        .show_rows(ui, height, report.rows.len(), |ui, range| {
            for i in range {
                let row = &report.rows[i];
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
                let selected = navigation.row == Some(i);
                let busy = selected && navigation.pending.is_some();
                ui.horizontal(|ui| {
                    if ui
                        .add_enabled(
                            row.status == Status::Matched && !busy,
                            egui::Button::new("Find in DNA").selected(selected),
                        )
                        .on_disabled_hover_text(if busy {
                            "Checking this probe..."
                        } else {
                            row.reason.as_str()
                        })
                        .clicked()
                    {
                        clicked = Some(i);
                    }
                    ui.label(format!("{} | {status} | {detail}", row.feature_id))
                        .on_hover_text(format!(
                            "{} | original rows: {}, coordinate rows: {}",
                            row.reason, row.original_rows, row.coordinate_rows
                        ));
                });
            }
        });
    clicked
}

enum JumpReply {
    Targets(Vec<ProbeFocus>),
    Open(ProbeFocus),
}

#[derive(Default)]
struct ProbeJump {
    row: Option<usize>,
    matrix_target: Option<ProbeFocus>,
    targets: Vec<ProbeFocus>,
    pending: Option<Receiver<Result<JumpReply, String>>>,
    message: String,
}

impl ProbeJump {
    fn choose(&mut self, row: usize) {
        *self = Self {
            row: Some(row),
            ..Self::default()
        };
    }

    fn confirm(
        engine: &RwLock<GentleEngine>,
        audit: &Arc<LiveProbeAudit>,
        i: usize,
        mut target: ProbeFocus,
        tracks: Option<(&Arc<GeneHeatmapReport>, &BTreeSet<usize>)>,
    ) -> Result<JumpReply, String> {
        audit.recheck_sources()?;
        let engine = engine.read().map_err(|_| "Cannot read project")?;
        if let Some((source, columns)) = tracks {
            target.expression = Some(Arc::new(
                audit.project_expression(&engine, &target, source, columns)?,
            ));
        } else if !target.matches_loaded_sequence(&engine) {
            return Err("DNA target changed. Find the probe again.".into());
        }
        let report = audit.report();
        target.description = format!(
            "Matched on {}: {} / {} / {} | {}",
            report.request.genome_id,
            report.request.gene_id,
            report.request.column,
            report.rows[i].feature_id,
            target.description
        );
        Ok(JumpReply::Open(target))
    }

    fn start(&mut self, work: impl FnOnce() -> Result<JumpReply, String> + Send + 'static) {
        self.message.clear();
        match group_worker(
            "gene-probe-jump",
            "Check supplementary probe position",
            work,
        ) {
            Ok(rx) => self.pending = Some(rx),
            Err(error) => self.message = error.to_string(),
        }
    }

    fn stop(&mut self) {
        *self = Self {
            message: "Stopped waiting.".into(),
            ..Self::default()
        };
    }

    fn poll(&mut self) -> Option<ProbeFocus> {
        let reply = match self.pending.as_ref()?.try_recv() {
            Err(TryRecvError::Empty) => return None,
            Err(TryRecvError::Disconnected) => Err("Navigation worker disconnected.".into()),
            Ok(reply) => reply,
        };
        self.pending = None;
        match reply {
            Ok(JumpReply::Targets(targets)) => self.targets = targets,
            Ok(JumpReply::Open(target)) => return Some(target),
            Err(message) => {
                self.targets.clear();
                self.message = message;
            }
        }
        None
    }

    fn show(
        &mut self,
        ui: &mut Ui,
        engine: &Arc<RwLock<GentleEngine>>,
        audit: &Arc<LiveProbeAudit>,
        clicked: Option<usize>,
        source: &Arc<GeneHeatmapReport>,
        columns: &BTreeSet<usize>,
    ) -> Option<ProbeFocus> {
        // Discard the previous receiver before polling, even if its answer is already queued.
        if let Some(i) = clicked {
            self.choose(i);
            let id = audit.report().rows[i].feature_id.clone();
            let audit = audit.clone();
            let engine = engine.clone();
            self.start(move || {
                let location = audit.checked_location(&id)?;
                let engine = engine.read().map_err(|_| "Cannot read project")?;
                engine
                    .probe_navigation_targets(&location, &audit.report().request.genome_id)
                    .map(JumpReply::Targets)
            });
        }
        if let Some(i) = self.row {
            let report = audit.report();
            let row = &report.rows[i];
            ui.strong(format!(
                "Additional annotation: {} / {} / {} | Matched",
                row.feature_id, report.request.genome_id, report.request.column
            ))
            .on_hover_text(format!(
                "{}\n{}\nOriginal assignment: {}",
                report.request.coordinates_path, report.coordinates_sha256, row.original_token
            ));
        }
        if self.pending.is_some() {
            ui.horizontal(|ui| {
                ui.spinner();
                ui.label("Checking files and project...");
                if ui.button("Stop waiting").clicked() {
                    self.stop();
                }
            });
            if let Some(target) = self.poll() {
                return Some(target);
            }
            ui.ctx()
                .request_repaint_after(std::time::Duration::from_millis(100));
        }
        if !self.message.is_empty() {
            ui.colored_label(ui.visuals().warn_fg_color, &self.message);
        }
        if self.pending.is_none() && !self.targets.is_empty() {
            ui.small("Exon overlap is positional only. Junction edges do not prove splicing.");
            let i = self.row?;
            let row = &audit.report().rows[i];
            // G14 has separate choices for edges and exon segments. G17 uses a whole window.
            ui.horizontal_wrapped(|ui| {
                ui.strong("Compare transcripts");
                let mut seen = BTreeSet::new();
                for target in &self.targets {
                    if seen.insert(&target.seq_id)
                        && ui.button(&target.seq_id)
                            .on_hover_text("Compare all probes on this DNA window. Uses the selected expression tracks, or this contrast if none are checked.")
                            .clicked()
                    {
                        self.matrix_target = Some(target.clone());
                    }
                }
            });
            if let Some(target) =
                target_buttons(ui, ("audit_targets", &row.feature_id), &self.targets)
            {
                let engine = engine.clone();
                let audit = audit.clone();
                let source = source.clone();
                let columns = columns.clone();
                self.start(move || {
                    let tracks = (!columns.is_empty()).then_some((&source, &columns));
                    Self::confirm(&engine, &audit, i, target, tracks)
                });
                ui.ctx().request_repaint();
            }
        }
        None
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn checked(dir: &Path) -> (GeneHeatmapReport, Arc<LiveProbeAudit>) {
        let mut req = GentleEngine::synthetic_probe_audit(dir);
        let input = req.probe_audit.take().unwrap();
        let report = GentleEngine::inspect_gene_heatmap(&req).unwrap();
        let audit = LiveProbeAudit::check(&report, &input).unwrap();
        (report, Arc::new(audit))
    }

    #[test]
    fn g14_inspector_follows_the_exact_probe_line_not_its_name_or_row_number() {
        let dir = tempfile::tempdir().unwrap();
        let (mut report, audit) = checked(dir.path());
        let cell = ((2, None), 0);
        let mut other = report.rows[2].probes[0].clone();
        other.annotation_sha256 = "different annotation".into();
        report.rows[2].probes.insert(0, other);
        let first = probe_line(&report, cell, audit.report(), 0).unwrap();
        assert_eq!(first, ((2, Some(1)), 0));
        assert_eq!(
            probe_line(&report, first, audit.report(), 1),
            Some(((2, Some(2)), 0))
        );
        assert!(probe_line(&report, ((2, None), 1), audit.report(), 0).is_none());
        assert!(probe_line(&report, ((1, None), 0), audit.report(), 0).is_none());
        let mut other_group = audit.report().clone();
        other_group.group = "Another group".into();
        assert!(probe_line(&report, cell, &other_group, 0).is_none());
        let mut other_contrast = audit.report().clone();
        other_contrast.contrast_sha256 = "replaced".into();
        assert!(probe_line(&report, cell, &other_contrast, 0).is_none());
        report.columns[0].sha256 = "replaced".into();
        assert!(probe_line(&report, cell, audit.report(), 0).is_none());
    }

    #[test]
    fn g14_inspector_drops_late_jumps_on_stop_probe_and_cell_changes() {
        let dir = tempfile::tempdir().unwrap();
        let (report, audit) = checked(dir.path());
        let mut panel = AuditPanel::default();
        panel.select(Some(((2, Some(0)), 0)), &report);
        panel.result = Some(audit.clone());
        let jump = &mut panel.navigation;
        jump.choose(0);
        let (tx, rx) = std::sync::mpsc::channel();
        jump.pending = Some(rx);
        assert!(tx.send(Err("already queued".into())).is_ok());
        jump.choose(1);
        assert!(jump.poll().is_none() && jump.message.is_empty());
        let (tx, rx) = std::sync::mpsc::channel();
        jump.pending = Some(rx);
        jump.stop();
        assert!(tx.send(Err("late".into())).is_err());
        assert!(jump.row.is_none() && jump.targets.is_empty());

        let (tx, rx) = std::sync::mpsc::channel();
        jump.pending = Some(rx);
        panel.select(Some(((2, Some(1)), 0)), &report);
        assert!(tx.send(Err("late".into())).is_err());
        assert!(Arc::ptr_eq(panel.result.as_ref().unwrap(), &audit));
        let (tx, rx) = std::sync::mpsc::channel();
        panel.navigation.pending = Some(rx);
        panel.select(Some(((2, None), 1)), &report);
        assert!(tx.send(Err("late".into())).is_err());
        assert!(panel.result.is_none());
    }

    #[test]
    fn g18_heatmap_uses_current_contrast_unless_tracks_are_explicitly_checked() {
        use super::super::super::transcripts::Source;

        let dir = tempfile::tempdir().unwrap();
        let (report, audit) = checked(dir.path());
        let target = GentleEngine::synthetic_probe_project()
            .probe_navigation_targets(
                &audit.checked_location("c1").unwrap(),
                &audit.report().request.genome_id,
            )
            .unwrap()
            .remove(0);
        let mut panel = AuditPanel::default();
        panel.select(Some(((2, None), 0)), &report);
        panel.result = Some(audit.clone());
        for expected in [BTreeSet::from([0]), BTreeSet::from([0, 2])] {
            panel.navigation.matrix_target = Some(target.clone());
            let Some(Source::Heatmap { columns, audit: source, .. }) = panel.take_matrix_request()
            else {
                panic!("expected a matrix request")
            };
            assert_eq!(columns, expected);
            assert!(Arc::ptr_eq(&source, &audit));
            assert!(panel.take_matrix_request().is_none());
            panel.track_columns = BTreeSet::from([0, 2]);
        }
    }

    #[test]
    fn g15_tracks_require_explicit_columns_and_both_unchanged_sources() {
        let dir = tempfile::tempdir().unwrap();
        let (report, audit) = checked(dir.path());
        let report = Arc::new(report);
        let engine = GentleEngine::synthetic_probe_project();
        let loc = audit.checked_location("c1").unwrap();
        let request = &audit.report().request;
        let target = engine
            .probe_navigation_targets(&loc, &request.genome_id)
            .unwrap()
            .remove(0);
        let engine = RwLock::new(engine);
        let confirm = |tracks| ProbeJump::confirm(&engine, &audit, 0, target.clone(), tracks);
        let columns = BTreeSet::from([0, 1]);
        let chosen = Some((&report, &columns));
        assert!(matches!(confirm(None), Ok(JumpReply::Open(t)) if t.expression.is_none()));
        let JumpReply::Open(focus) = confirm(chosen).unwrap() else {
            panic!("Expected map")
        };
        assert_eq!(focus.expression.unwrap().lanes.len(), 2);
        for path in [&request.original_path, &request.coordinates_path] {
            let bytes = std::fs::read(path).unwrap();
            std::fs::write(path, "changed").unwrap();
            assert!(confirm(chosen).is_err());
            std::fs::write(path, bytes).unwrap();
        }
    }

    #[test]
    fn g14_inspector_rechecks_sources_and_project_before_opening_a_chosen_window() {
        let dir = tempfile::tempdir().unwrap();
        let (_, audit) = checked(dir.path());
        let engine = GentleEngine::synthetic_probe_project();
        let loc = audit.checked_location("c2").unwrap();
        let input = &audit.report().request;
        let targets = engine
            .probe_navigation_targets(&loc, &input.genome_id)
            .unwrap();
        let target = targets
            .into_iter()
            .find(|t| t.seq_id == "b" && t.start == 10)
            .unwrap();
        let dna = engine.state().sequences["b"].clone();
        let before = serde_json::to_value(engine.state()).unwrap();
        let engine = Arc::new(RwLock::new(engine));
        let JumpReply::Open(focus) =
            ProbeJump::confirm(&engine, &audit, 1, target.clone(), None).unwrap()
        else {
            panic!("Expected a verified jump")
        };
        assert!(focus.description.contains("C / Sample 0 / c2"));
        let mut window = crate::window::Window::new_dna(dna, "b".into(), engine.clone());
        window.focus_heatmap_probe(focus);
        assert_eq!(window.selection_range_0based(), Some((10, 11)));
        assert_eq!(
            serde_json::to_value(engine.read().unwrap().state()).unwrap(),
            before
        );
        let replaced = RwLock::new(GentleEngine::synthetic_probe_project());
        assert!(ProbeJump::confirm(&replaced, &audit, 1, target.clone(), None).is_err());
        std::fs::write(&input.coordinates_path, "replaced").unwrap();
        assert!(ProbeJump::confirm(&engine, &audit, 1, target, None).is_err());
    }

    #[test]
    fn g13_inspector_binds_results_to_gene_and_column_and_discards_late_replies() {
        let dir = tempfile::tempdir().unwrap();
        let (report, audit) = checked(dir.path());
        let mut panel = AuditPanel::default();
        panel.select(Some(((2, None), 0)), &report);
        panel.result = Some(audit);
        panel.original = "mapping.tsv".into();
        panel.select(Some(((2, None), 0)), &report);
        assert_eq!(panel.result.as_ref().unwrap().report().rows.len(), 2);
        panel.select(Some(((0, None), 0)), &report);
        assert!(panel.result.is_none());
        assert_eq!(panel.original, "mapping.tsv");
        let (tx, rx) = std::sync::mpsc::channel();
        panel.pending = Some(rx);
        panel.confirmed = true;
        panel.select(Some(((0, None), 1)), &report);
        assert!(tx.send(Err("late".into())).is_err());
        assert!(!panel.confirmed && panel.pending.is_none() && panel.original.is_empty());
    }
}
