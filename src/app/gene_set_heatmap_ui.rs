//! Interactive, read-only view of local group comparisons. No project data or fitting step.

use super::functional_groups::group_worker;
use crate::engine::GentleEngine;
use eframe::egui::{self, Color32, RichText, ScrollArea, Ui};
use gentle_protocol::gene_set_groups::GeneSetGroupsReport;
use gentle_protocol::gene_set_heatmap::*;
use std::path::PathBuf;
use std::sync::{Arc, RwLock, mpsc};

#[path = "gene_heatmap_ui.rs"]
mod genes;
#[path = "gene_set_shared_genes_ui.rs"]
mod shared;
#[path = "probe_transcript_ui.rs"]
mod transcripts;

enum Output {
    Matrix(Arc<GeneSetHeatmapReport>, Vec<SavedHeatmapInput>),
    Added(SavedHeatmapInput),
    Staged(tempfile::NamedTempFile, PathBuf),
    Genes(Box<genes::GeneView>),
    Transcripts(Box<transcripts::TranscriptView>),
    ProbeFocus(crate::engine::gene_probe_navigation::ProbeFocus),
    Shared(Box<shared::SharedView>),
    Clipboard(String),
}

type Outcome = Result<Output, String>;

#[derive(Default)]
pub(super) struct HeatmapView {
    pub(super) focus: Option<crate::engine::gene_probe_navigation::ProbeFocus>,
    project: Option<(u64, u64)>,
    inputs: Vec<HeatmapSource>,
    pending: Option<mpsc::Receiver<Outcome>>,
    matrix: Option<Arc<GeneSetHeatmapReport>>,
    genes: Option<Box<genes::GeneView>>,
    transcripts: Option<Box<transcripts::TranscriptView>>,
    transcript_work: bool,
    shared: Option<Box<shared::SharedView>>,
    selection: Option<(usize, usize)>,
    details: Vec<String>,
    metric: HeatmapMetric,
    ceiling: f64,
    status: String,
}

impl HeatmapView {
    pub(super) fn bind_project(&mut self, instance: u64, revision: u64) {
        if let Some((old, version)) = self.project
            && (old, version) != (instance, revision)
        {
            if old != instance {
                self.inputs.clear();
            }
            if self.pending.is_some() || self.matrix.is_some() || self.transcripts.is_some() {
                self.clear();
                self.status = "Project changed. Reload the selected reports.".into();
            }
        }
        self.project = Some((instance, revision));
    }

    fn clear(&mut self) {
        self.focus = None;
        self.pending = None;
        self.matrix = None;
        self.genes = None;
        self.transcripts = None;
        self.transcript_work = false;
        self.shared = None;
        self.selection = None;
        self.details.clear();
        self.status.clear();
    }

    pub(super) fn can_add(&self) -> bool {
        self.pending.is_none() && self.inputs.len() < 64
    }

    pub(super) fn add_report(&mut self, report: Arc<GeneSetGroupsReport>) {
        let name = report.limma.as_ref().map_or_else(
            || report.background_check.foreground.resolution_id.clone(),
            |data| format!("{} {:?}", data.request.contrast, data.request.direction),
        );
        let name = if name.trim().is_empty() {
            "Selection"
        } else {
            name.trim()
        };
        let mut label = name.to_string();
        let mut suffix = 2;
        while self.inputs.iter().any(|entry| entry.input().label == label) {
            label = format!("{name} ({suffix})");
            suffix += 1;
        }
        self.start("Adding group report...", move || {
            GentleEngine::snapshot_group_report(&report, label).map(Output::Added)
        });
    }

    fn compare(&mut self) {
        let inputs = self.inputs.clone();
        let metric = self.metric;
        let scale = (self.ceiling >= 1.0).then_some(self.ceiling);
        self.start("Reading group reports...", move || {
            let (matrix, reports) = GentleEngine::compare_heatmap_sources(&inputs, metric, scale)?;
            Ok(Output::Matrix(Arc::new(matrix), reports))
        });
    }

    fn comparison_files(&mut self, ui: &mut Ui) {
        ui.horizontal_wrapped(|ui| {
            if ui
                .button("Open comparison...")
                .on_hover_text("Replace these columns with a self-contained comparison.")
                .clicked()
                && let Some(path) = rfd::FileDialog::new()
                    .add_filter("Heatmap comparison", &["json"])
                    .pick_file()
            {
                self.start("Checking saved comparison...", move || {
                    let (matrix, reports) = GentleEngine::open_heatmap_comparison(&path)?;
                    Ok(Output::Matrix(Arc::new(matrix), reports))
                });
            }
            if ui
                .add_enabled(self.matrix.is_some(), egui::Button::new("Save comparison..."))
                .on_hover_text(
                    "Save reports, original paths, labels and colour settings in a new file. \
                     Existing files are never replaced.",
                )
                .on_disabled_hover_text("Compare at least two reports first.")
                .clicked()
                && let Some(matrix) = self.matrix.clone()
                && let Some(path) = rfd::FileDialog::new()
                    .set_file_name("comparison.gentle-heatmap.json")
                    .save_file()
            {
                let inputs = self.inputs.clone();
                let (metric, ceiling) = (self.metric, self.ceiling);
                self.start("Saving comparison...", move || {
                    let temp = GentleEngine::stage_heatmap_comparison(
                        &path, &matrix, &inputs, metric, ceiling,
                    )?;
                    Ok(Output::Staged(temp, path))
                });
            }
            ui.small(format!("{} / 64 columns", self.inputs.len()));
        });
    }

    fn start(&mut self, activity: &'static str, work: impl FnOnce() -> Outcome + Send + 'static) {
        match group_worker("gene-set-heatmap", activity, work) {
            Ok(receiver) => {
                self.pending = Some(receiver);
                self.status = activity.into();
            }
            Err(e) => self.status = e.to_string(),
        }
    }

    fn poll(&mut self, ui: &mut Ui) {
        let Some(rx) = &self.pending else { return };
        let outcome = match rx.try_recv() {
            Ok(outcome) => outcome,
            Err(mpsc::TryRecvError::Disconnected) => Err("Heatmap worker disconnected.".into()),
            Err(mpsc::TryRecvError::Empty) => return,
        };
        self.finish(ui, outcome);
    }

    fn finish(&mut self, ui: &mut Ui, outcome: Outcome) {
        self.pending = None;
        self.transcript_work = false;
        self.status.clear();
        match outcome {
            Ok(Output::Matrix(matrix, reports)) => {
                self.clear();
                self.inputs = reports.into_iter().map(HeatmapSource::Snapshot).collect();
                self.metric = matrix.metric;
                self.ceiling = matrix.scale_max;
                self.matrix = Some(matrix);
            }
            Ok(Output::Added(saved)) => {
                if let Err(message) = GentleEngine::check_heatmap_addition(&self.inputs, &saved) {
                    self.status = message;
                } else {
                    self.clear();
                    self.status = format!(
                        "Added {}. Rename the column or add another report.",
                        saved.input.label
                    );
                    self.inputs.push(HeatmapSource::Snapshot(saved));
                }
            }
            Ok(Output::Staged(temp, path)) => {
                // Only a live receiver may publish. Stopping or changing projects drops the stage.
                self.status = match temp.persist_noclobber(&path) {
                    Ok(_) => format!("Saved: {}", path.display()),
                    Err(e) if e.error.kind() == std::io::ErrorKind::AlreadyExists => {
                        "File already exists. Save under a new name.".into()
                    }
                    Err(e) => format!("Could not save file: {e}"),
                };
            }
            Ok(Output::Genes(view)) => self.genes = Some(view),
            Ok(Output::Transcripts(view)) => self.transcripts = Some(view),
            Ok(Output::ProbeFocus(target)) => self.focus = Some(target),
            Ok(Output::Shared(view)) => self.shared = Some(view),
            Ok(Output::Clipboard(data)) => {
                ui.ctx().copy_text(data);
                self.status = "Copied to clipboard.".into();
            }
            Err(message) => self.status = message,
        }
    }

    fn sources(&mut self, ui: &mut Ui) {
        let mut changed = false;
        let mut remove = None;
        let mut move_up = None;
        ScrollArea::vertical()
            .id_salt("heatmap_files")
            .max_height(122.0)
            .show(ui, |ui| {
                for (i, source) in self.inputs.iter_mut().enumerate() {
                    let (input, digest) = match source {
                        HeatmapSource::File(input) => (input, None),
                        HeatmapSource::Snapshot(saved) => (&mut saved.input, Some(&saved.sha256)),
                    };
                    ui.horizontal_wrapped(|ui| {
                        if ui.add_enabled(i > 0, egui::Button::new("Up")).clicked() {
                            move_up = Some(i);
                        }
                        if ui.button("Remove").clicked() {
                            remove = Some(i);
                        }
                        changed |= ui
                            .add(egui::TextEdit::singleline(&mut input.label).desired_width(140.0))
                            .on_hover_text("Unique label for this column")
                            .changed();
                        if let Some(digest) = digest {
                            ui.small("Snapshot").on_hover_text(format!(
                                "{}\n{digest}\nRemove and add a file again to reread it.",
                                input.path
                            ));
                        } else {
                            ui.add(egui::Label::new(&input.path).truncate())
                                .on_hover_text(&input.path);
                        }
                    });
                }
            });
        if let Some(i) = remove {
            self.inputs.remove(i);
            changed = true;
        } else if let Some(i) = move_up {
            self.inputs.swap(i - 1, i);
            changed = true;
        }
        ui.horizontal_wrapped(|ui| {
            if ui
                .add_enabled(
                    self.inputs.len() < 64,
                    egui::Button::new("Add JSON reports..."),
                )
                .clicked()
                && let Some(paths) = rfd::FileDialog::new()
                    .add_filter("Functional groups", &["json"])
                    .pick_files()
            {
                if paths.len() > 64 - self.inputs.len() {
                    self.status = "Choose at most 64 reports in total.".into();
                    return;
                }
                for path in paths {
                    let name = path.file_stem().unwrap_or_default().to_string_lossy();
                    self.inputs.push(HeatmapSource::File(HeatmapInput {
                        label: name.into_owned(),
                        path: path.display().to_string(),
                    }));
                    changed = true;
                }
            }
            if changed {
                self.clear();
            }
            if ui
                .add_enabled(
                    (2..=64).contains(&self.inputs.len()),
                    egui::Button::new("Compare reports"),
                )
                .clicked()
            {
                self.compare();
            }
            ui.small("2 to 64 local reports. Each column needs a unique label.");
        });
    }

    fn stop_waiting(&mut self) {
        self.pending = None;
        self.transcript_work = false;
        self.status = "Stopped waiting.".into();
    }

    fn progress(&mut self, ui: &mut Ui) {
        if self.pending.is_some() {
            ui.ctx()
                .request_repaint_after(std::time::Duration::from_millis(100));
            if ui
                .button("Stop waiting")
                .on_hover_text("Discard the result. A staged file will not be published.")
                .clicked()
            {
                self.stop_waiting();
            }
        }
        if !self.status.is_empty() {
            ui.label(&self.status);
        }
    }

    pub(super) fn render(&mut self, ui: &mut Ui, engine: &Arc<RwLock<GentleEngine>>) {
        if self.transcript_work {
            // A click on Stop waiting wins even if a staged file is already queued.
            self.progress(ui);
            if self.pending.is_some() {
                self.poll(ui);
                if self.pending.is_none() {
                    ui.ctx().request_repaint();
                }
            }
            return;
        }
        self.poll(ui);
        if self.transcripts.is_some() {
            self.progress(ui);
            ScrollArea::vertical()
                .id_salt("probe_transcript_page")
                .auto_shrink([false, false])
                .show(ui, |ui| self.render_transcripts(ui, engine));
            return;
        }
        if self.genes.is_some() {
            self.progress(ui);
            ScrollArea::vertical()
                .id_salt("gene_heatmap_page")
                .auto_shrink([false, false])
                .show(ui, |ui| self.render_genes(ui, engine));
            if self.pending.is_some() {
                ui.ctx()
                    .request_repaint_after(std::time::Duration::from_millis(100));
            }
            return;
        }
        if self.shared.is_some() {
            self.progress(ui);
            ScrollArea::vertical()
                .id_salt("shared_gene_page")
                .auto_shrink([false, false])
                .show(ui, |ui| self.render_shared(ui));
            if self.pending.is_some() {
                ui.ctx()
                    .request_repaint_after(std::time::Duration::from_millis(100));
            }
            return;
        }
        let busy = self.pending.is_some();
        let mut copy = None;
        ui.add_enabled_ui(!busy, |ui| {
            self.comparison_files(ui);
            egui::CollapsingHeader::new(format!("Group reports ({})", self.inputs.len()))
                .id_salt(("heatmap_sources", self.matrix.is_some()))
                .default_open(self.matrix.is_none())
                .show(ui, |ui| self.sources(ui));
            if self.matrix.is_some() {
                ui.horizontal_wrapped(|ui| {
                    if ui
                        .button("Shared genes")
                        .on_hover_text("Inspect recurring hits, overlapping groups and opposing probe calls.")
                        .clicked()
                    {
                        self.open_shared();
                    }
                    ui.selectable_value(&mut self.metric, HeatmapMetric::Fold, "Fold enrichment");
                    ui.selectable_value(&mut self.metric, HeatmapMetric::AdjustedP, "Adjusted p");
                    ui.label("Colour maximum");
                    ui.add(
                        egui::DragValue::new(&mut self.ceiling)
                            .range(1.0..=1000.0)
                            .speed(0.1),
                    )
                    .on_hover_text(
                        "Values beyond this point use the darkest colour. Numbers are unchanged.",
                    );
                    for (label, fmt) in [
                        ("Copy SVG", HeatmapFormat::Svg),
                        ("Copy TSV", HeatmapFormat::Tsv),
                        ("Copy JSON", HeatmapFormat::Json),
                    ] {
                        if ui.button(label).clicked() {
                            copy = Some(fmt);
                        }
                    }
                });
            }
        });
        // Share the loaded matrix with the export worker. A stopped worker can still own a snapshot.
        if copy.is_some()
            && let Some(matrix) = self.matrix.as_mut().and_then(Arc::get_mut)
        {
            matrix.metric = self.metric;
            matrix.scale_max = self.ceiling;
        }
        if let Some(format) = copy
            && let Some(matrix) = self.matrix.clone()
        {
            let (metric, ceiling) = (self.metric, self.ceiling);
            self.start("Preparing heatmap export...", move || {
                let mut report = matrix;
                if format != HeatmapFormat::Tsv
                    && (report.metric != metric || report.scale_max != ceiling)
                {
                    let updated = Arc::make_mut(&mut report);
                    updated.metric = metric;
                    updated.scale_max = ceiling;
                }
                let data = match format {
                    HeatmapFormat::Json => {
                        serde_json::to_string_pretty(report.as_ref()).map_err(|e| e.to_string())?
                    }
                    HeatmapFormat::Svg => GentleEngine::gene_set_heatmap_svg(&report),
                    HeatmapFormat::Tsv => {
                        GentleEngine::gene_set_heatmap_tsv(&report).map_err(|e| e.message)?
                    }
                };
                Ok(Output::Clipboard(data))
            });
        }
        self.progress(ui);
        let Some(matrix) = self.matrix.as_deref() else {
            ui.label("Choose Add to heatmap in Functional groups or add local JSON reports here.");
            ui.small("The heatmap uses recorded results only. It never reopens the original arrays or catalogs.");
            return;
        };
        legend(ui, self.metric, self.ceiling);
        if !matrix.limitations.is_empty() {
            ui.colored_label(ui.visuals().warn_fg_color, matrix.limitations.join(" "));
        }
        if let Some(cell) = grid(ui, matrix, self.metric, self.ceiling, self.selection)
            && self.pending.is_none()
        {
            self.selection = Some(cell);
            self.details = detail_lines(matrix, cell);
        }
        ui.separator();
        if let Some((r, c)) = self.selection {
            let group = &matrix.rows[r].label;
            let has_measurements = matrix
                .columns
                .iter()
                .zip(&matrix.rows[r].cells)
                .any(|(column, cell)| column.limma.is_some() && cell.source.is_some());
            let open = ui
                .horizontal_wrapped(|ui| {
                    ui.strong(format!("{} / {}", group, matrix.columns[c].input.label));
                    ui.add_enabled(
                        self.pending.is_none() && has_measurements,
                        egui::Button::new("Gene heatmap"),
                    )
                    .on_disabled_hover_text("Requires a limma result for this group.")
                    .on_hover_text(
                        "Inspect group genes across columns, including below-threshold probes.",
                    )
                    .clicked()
                })
                .inner;
            if open {
                self.open_genes(group.clone(), Default::default());
                ui.ctx().request_repaint();
                return;
            }
            let h = ui.text_style_height(&egui::TextStyle::Body);
            ScrollArea::both()
                .id_salt(("heatmap_details", r, c))
                .show_rows(ui, h, self.details.len(), |ui, range| {
                    for line in &self.details[range] {
                        ui.add(egui::Label::new(line).extend());
                    }
                });
        } else {
            ui.label("Select a cell for counts, genes and recorded feature values.");
        }
    }
}

fn color([r, g, b]: [u8; 3]) -> Color32 {
    Color32::from_rgb(r, g, b)
}

fn legend(ui: &mut Ui, metric: HeatmapMetric, ceiling: f64) {
    ui.horizontal_wrapped(|ui| {
        ui.small("0");
        let (bar,_) = ui.allocate_exact_size(egui::vec2(96.0,12.0),egui::Sense::hover());
        for i in 0..24 {
            let p = bar.min + egui::vec2(i as f32 * 4.0,0.0);
            let fill = GentleEngine::heatmap_color(metric,f64::from(i)/23.0);
            ui.painter().rect_filled(egui::Rect::from_min_size(p,egui::vec2(4.0,12.0)),0.0,color(fill));
        }
        let unit = match metric {HeatmapMetric::Fold=>"fold",HeatmapMetric::AdjustedP=>"-log10(BH p)"};
        ui.small(format!("{ceiling}+ {unit}   |   Grey: untested (hits if known) or missing   |   ! Gene comparison withheld"));
    });
    ui.small("Values belong to each report. Differences between columns have not been tested.");
}

fn grid(
    ui: &mut Ui,
    report: &GeneSetHeatmapReport,
    metric: HeatmapMetric,
    ceiling: f64,
    selected: Option<(usize, usize)>,
) -> Option<(usize, usize)> {
    let mut clicked = None;
    let height = (ui.available_height() * 0.55).clamp(72.0, 540.0);
    let row_height = ui.spacing().interact_size.y.max(28.0);
    let label_width = (ui.available_width() * 0.30).clamp(140.0, 260.0);
    let cell_width = 148.0;
    ScrollArea::horizontal()
        .id_salt("heatmap_columns")
        .show(ui, |ui| {
            ui.set_width(
                label_width
                    + (cell_width + ui.spacing().item_spacing.x) * report.columns.len() as f32
                    + 22.0,
            );
            ui.horizontal(|ui| {
                ui.add_sized(
                    [label_width, row_height],
                    egui::Label::new(RichText::new("Functional group").strong()),
                );
                for col in &report.columns {
                    let extra = col
                        .limma
                        .as_ref()
                        .map(|l| {
                            format!(
                                "\n{} / {:?} | |logFC| >= {} | adjusted p <= {}",
                                l.request.contrast,
                                l.request.direction,
                                l.request.min_abs_logfc,
                                l.request.max_adj_p
                            )
                        })
                        .unwrap_or_default();
                    ui.add_sized(
                        [cell_width, row_height],
                        egui::Label::new(RichText::new(&col.input.label).strong()).truncate(),
                    )
                    .on_hover_text(format!(
                        "{}{}\n{}\n{}",
                        col.input.label, extra, col.input.path, col.sha256
                    ));
                }
            });
            ScrollArea::vertical()
                .id_salt("heatmap_rows")
                .max_height(height)
                .show_rows(ui, row_height, report.rows.len(), |ui, range| {
                    for r in range {
                        let row = &report.rows[r];
                        ui.horizontal(|ui| {
                            let caution = if row.limitations.is_empty() { "" } else { "! " };
                            ui.add_sized(
                                [label_width, row_height],
                                egui::Label::new(format!("{caution}{}", row.label)).truncate(),
                            )
                            .on_hover_text(format!(
                                "{}\n{}",
                                row.label,
                                row.limitations.join(" ")
                            ));
                            for (c, cell) in row.cells.iter().enumerate() {
                                let (caption, fill, ink) =
                                    GentleEngine::heatmap_tile(cell, metric, ceiling);
                                let mut button =
                                    egui::Button::new(RichText::new(&caption).color(color(ink)))
                                        .fill(color(fill));
                                if selected == Some((r, c)) {
                                    button = button.stroke(egui::Stroke::new(
                                        2.0,
                                        ui.visuals().selection.stroke.color,
                                    ));
                                }
                                if ui
                                    .add_sized([cell_width, row_height], button)
                                    .on_hover_text(format!(
                                        "{} / {}: {}",
                                        row.label, report.columns[c].input.label, caption
                                    ))
                                    .clicked()
                                {
                                    clicked = Some((r, c));
                                }
                            }
                        });
                    }
                });
        });
    clicked
}

fn detail_lines(report: &GeneSetHeatmapReport, (r, c): (usize, usize)) -> Vec<String> {
    let row = &report.rows[r];
    let col = &report.columns[c];
    let cell = &row.cells[c];
    let mut lines = row.limitations.clone();
    let Some(source) = &cell.source else {
        lines.push("Group absent from this report. Not a zero hit count.".into());
        return lines;
    };
    lines.push(format!(
        "Membership: {:?} | {}",
        source.status, col.input.path
    ));
    let Some(o) = &source.overlap else {
        lines.push("No counts available.".into());
        return lines;
    };
    lines.push(format!(
        "Selection: {} of {} | background: {} of {}",
        o.foreground_hits, o.foreground_total, o.background_hits, o.background_total
    ));
    if let Some(s) = source
        .enrichment
        .as_ref()
        .and_then(|e| e.statistics.as_ref())
    {
        let adj = s
            .adjusted_p_value
            .map(|p| p.to_string())
            .unwrap_or_else(|| format!("10^({})", s.log10_adjusted_p_value));
        lines.push(format!(
            "Fold: {} | BH adjusted p: {adj}",
            s.fold_enrichment
        ));
    }
    if let Some(data) = &col.limma {
        lines.push(format!(
            "{} / {:?} | recorded measurements for hit genes",
            data.request.contrast, data.request.direction
        ));
    }
    let mut features = std::collections::BTreeMap::<&str, Vec<_>>::new();
    if let Some(data) = &col.limma {
        for f in &data.features {
            if let Some(id) = &f.gene_id
                && o.foreground_hit_gene_ids.binary_search(id).is_ok()
            {
                features.entry(id.as_str()).or_default().push(f);
            }
        }
    }
    for id in &o.foreground_hit_gene_ids {
        let scope = match &row.common_to_all {
            None => "not compared",
            Some(all) if all.binary_search(id).is_ok() => "all columns",
            _ if cell
                .only_here
                .as_ref()
                .is_some_and(|ids| ids.binary_search(id).is_ok()) =>
            {
                "only here"
            }
            _ => "some columns",
        };
        lines.push(format!("{id}  |  {scope}"));
        let value = |n: Option<f64>| n.map(|v| v.to_string()).unwrap_or_else(|| "NA".into());
        for f in features.get(id.as_str()).into_iter().flatten() {
            lines.push(format!(
                "    {}  |  logFC {}  |  adj. p {}  |  {:?}",
                f.feature_id,
                value(f.log_fc),
                value(f.adj_p),
                f.status
            ));
        }
    }
    lines
}

#[cfg(test)]
mod tests {
    use super::*;

    pub(super) fn finish_worker(view: &mut HeatmapView) {
        let response = view
            .pending
            .take()
            .unwrap()
            .recv_timeout(std::time::Duration::from_secs(30))
            .unwrap();
        let context = egui::Context::default();
        context.begin_pass(Default::default());
        crate::egui_compat::show_central_panel_for_test_context(
            &context,
            egui::CentralPanel::default(),
            |ui| view.finish(ui, response),
        );
        let _ = crate::egui_compat::end_test_pass(&context);
    }

    #[test]
    fn heatmap_comparison_inspector_transfers_once_and_keeps_matrix_on_failed_open() {
        let dir = tempfile::tempdir().unwrap();
        let request = GentleEngine::synthetic_heatmap_request(dir.path());
        let report: Arc<GeneSetGroupsReport> =
            GentleEngine::decode_group_report(&std::fs::read(&request.reports[0].path).unwrap())
                .unwrap()
                .into();
        let mut view = HeatmapView::default();
        view.add_report(report.clone());
        finish_worker(&mut view);
        assert_eq!(view.inputs.len(), 1);
        assert!(view.matrix.is_none());
        view.add_report(report);
        finish_worker(&mut view);
        assert_eq!(view.inputs.len(), 1);
        assert!(view.status.contains("already"));
        view.inputs
            .push(HeatmapSource::File(request.reports[1].clone()));
        view.compare();
        finish_worker(&mut view);
        let before = view.matrix.clone().unwrap();
        assert!(
            view.inputs
                .iter()
                .all(|i| matches!(i, HeatmapSource::Snapshot(_)))
        );
        let path = PathBuf::from(&request.reports[0].path);
        view.start("Opening", move || {
            let (matrix, reports) = GentleEngine::open_heatmap_comparison(&path)?;
            Ok(Output::Matrix(Arc::new(matrix), reports))
        });
        finish_worker(&mut view);
        assert!(!view.status.is_empty());
        assert!(Arc::ptr_eq(&before, view.matrix.as_ref().unwrap()));
    }

    #[test]
    fn heatmap_comparison_inspector_stale_save_never_publishes() {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("not published.json");
        let mut view = HeatmapView::default();
        view.bind_project(1, 1);
        let (tx, rx) = mpsc::channel();
        view.pending = Some(rx);
        let temp = tempfile::NamedTempFile::new_in(dir.path()).unwrap();
        let staging = temp.path().to_owned();
        tx.send(Ok(Output::Staged(temp, path.clone()))).unwrap();
        view.bind_project(1, 2);
        assert!(!staging.exists() && !path.exists());
        assert!(view.pending.is_none());
    }

    #[test]
    fn gene_set_heatmap_inspector_keeps_hit_measurements_and_zero_distinct_across_widths() {
        let dir = tempfile::tempdir().unwrap();
        let request = GentleEngine::synthetic_heatmap_request(dir.path());
        let matrix = Arc::new(GentleEngine::inspect_gene_set_heatmap(&request).unwrap());
        let mut view = HeatmapView {
            inputs: request
                .reports
                .into_iter()
                .map(HeatmapSource::File)
                .collect(),
            matrix: Some(matrix.clone()),
            ceiling: 4.0,
            ..Default::default()
        };
        let engine = Arc::new(RwLock::new(GentleEngine::new()));
        for width in [600.0, 1100.0] {
            let ctx = egui::Context::default();
            for col in [0, 1, 0] {
                view.selection = Some((0, col));
                view.details = detail_lines(&matrix, (0, col));
                let details = view.details.join("\n");
                assert_eq!(details.contains("not compared"), col == 0);
                assert_eq!(details.contains("p1  |  logFC 2"), col == 0);
                assert_eq!(details.contains("Selection: 0 of 1"), col == 1);
                ctx.begin_pass(egui::RawInput {
                    screen_rect: Some(egui::Rect::from_min_size(
                        egui::Pos2::ZERO,
                        egui::vec2(width, 720.0),
                    )),
                    ..Default::default()
                });
                crate::egui_compat::show_central_panel_for_test_context(
                    &ctx,
                    egui::CentralPanel::default(),
                    |ui| view.render(ui, &engine),
                );
                let mut texts = Vec::new();
                for shape in crate::egui_compat::end_test_pass(&ctx).shapes {
                    crate::app::tests::collect_rendered_text_from_shape(&shape.shape, &mut texts);
                }
                assert!(
                    texts.contains(&format!("Target / Sample {col}")),
                    "{texts:?}"
                );
                assert!(
                    texts.iter().any(|t| t.starts_with("Selection:")),
                    "{texts:?}"
                );
            }
        }
    }

    #[test]
    fn gene_set_heatmap_inspector_drops_late_results_and_clears_inputs_on_project_change() {
        let mut view = HeatmapView::default();
        view.bind_project(1, 0);
        view.inputs.push(HeatmapSource::File(HeatmapInput {
            label: "A".into(),
            path: "a.json".into(),
        }));
        let (tx, rx) = mpsc::channel();
        view.pending = Some(rx);
        view.bind_project(1, 1);
        assert!(tx.send(Ok(Output::Clipboard("stale".into()))).is_err());
        assert_eq!(view.inputs.len(), 1);
        view.bind_project(2, 0);
        assert!(view.inputs.is_empty());
    }
}
