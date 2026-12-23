//! A transient viewer with separate actions for the active record and checked imports.

use super::{
    GENtleApp, help_topics,
    native_file_picker::{
        FileSelection, FileSelectionResult, native_file_sheet_available, poll_file_selection,
    },
};
use crate::{
    dna_display::{DnaDisplay, Selection},
    dna_sequence::{DNAsequence, preview::SequenceFilePreview},
    egui_compat,
    engine::{
        Engine, EngineError, GentleEngine, OpResult, Operation, RestrictionDisplaySet,
        RestrictionEnzymeDisplayMode,
    },
    render_dna::RenderDna,
    render_sequence::RenderSequence,
};
use eframe::egui;
use gb_io::seq::Location;
use gentle_protocol::sequence_file_records::{
    ExportSequenceFileRecordRequest, ImportSequenceFileRecordsRequest, SequenceFileExportFormat,
    SequenceFileFormat, SequenceFileRecordsPreview,
};
use std::{
    collections::BTreeSet,
    path::{Path, PathBuf},
    sync::{Arc, RwLock, mpsc},
    task::Poll,
};

pub(super) const PREVIEW_TITLE: &str = "Sequence File Preview (Read-only)";

enum PreviewAction {
    Import(ImportSequenceFileRecordsRequest),
    Export(ExportChoice),
}

/// Capture the inspected row before opening the native sheet. Import checkboxes
/// and later browsing must never redirect an export.
struct ExportChoice {
    path: String,
    expected_sha256: String,
    number: usize,
    format: SequenceFileExportFormat,
    enzyme_set: Option<RestrictionDisplaySet>,
}

impl ExportChoice {
    fn request(
        self,
        mut output: PathBuf,
    ) -> Result<
        (
            ExportSequenceFileRecordRequest,
            Option<RestrictionDisplaySet>,
        ),
        String,
    > {
        if output.extension().is_none() {
            output.set_extension(self.format.extensions()[0]);
        }
        let format = output
            .extension()
            .and_then(|ext| ext.to_str())
            .and_then(SequenceFileExportFormat::from_extension);
        if format != Some(self.format) {
            return Err(format!(
                "Choose a new .{} file for this export.",
                self.format.extensions()[0]
            ));
        }
        Ok((
            ExportSequenceFileRecordRequest {
                path: self.path,
                expected_sha256: self.expected_sha256,
                record_number: self.number,
                enzyme_set: self.enzyme_set.as_ref().map(|set| set.name.clone()),
                output: output
                    .into_os_string()
                    .into_string()
                    .map_err(|_| "The export path must be valid UTF-8.")?,
            },
            self.enzyme_set,
        ))
    }
}

enum ExportTask {
    Choosing {
        choice: ExportChoice,
        picker: FileSelection,
    },
    Writing {
        number: usize,
        finished: mpsc::Receiver<Result<String, String>>,
    },
}

async fn pick_export_file(format: SequenceFileExportFormat, number: usize) -> FileSelectionResult {
    if !native_file_sheet_available() {
        return Err("Activate the main GENtle window before exporting");
    }
    let extensions = format.extensions();
    Ok(rfd::AsyncFileDialog::new()
        .set_title(format!("Export record {number} to a new file"))
        .add_filter("Export format", extensions)
        .set_file_name(format!("record-{number}.{}", extensions[0]))
        .save_file()
        .await
        .map(|file| file.path().to_path_buf()))
}

async fn pick_sequence_file(sheet_available: bool) -> FileSelectionResult {
    if !sheet_available {
        return Err("Activate the main GENtle window before opening the preview picker");
    }
    Ok(rfd::AsyncFileDialog::new()
        .set_title("Choose a sequence file to preview (read-only)")
        .add_filter(
            "SnapGene, GenBank, EMBL, or FASTA",
            SequenceFilePreview::EXTENSIONS,
        )
        .pick_file()
        .await
        .map(|file| file.path().to_path_buf()))
}

type PreviewRead = Result<SequenceFilePreview, String>;

#[derive(Default)]
enum PreviewState {
    #[default]
    Closed,
    Selecting(FileSelection),
    Loading {
        finished: mpsc::Receiver<PreviewRead>,
        visible: bool,
    },
    Ready(Box<PreviewDocument>),
    Failed(String),
}

#[derive(Default)]
pub(super) struct SequencePreview {
    state: PreviewState,
    importing: Option<mpsc::Receiver<Result<OpResult, EngineError>>>,
    import_error: Option<String>,
    export: Option<ExportTask>,
    export_status: Option<Result<String, String>>,
}

impl SequencePreview {
    #[cfg(test)]
    pub(super) fn is_active(&self) -> bool {
        !matches!(self.state, PreviewState::Closed)
    }

    fn begin(&mut self, picker: impl FnOnce() -> FileSelection) -> bool {
        if self.importing.is_some()
            || self.export.is_some()
            || !matches!(self.state, PreviewState::Closed)
        {
            return false;
        }
        self.import_error = None;
        self.export_status = None;
        self.state = PreviewState::Selecting(picker());
        true
    }

    pub(super) fn is_visible(&self) -> bool {
        matches!(
            self.state,
            PreviewState::Loading { visible: true, .. }
                | PreviewState::Ready(_)
                | PreviewState::Failed(_)
        )
    }

    fn close(&mut self) {
        if matches!(self.export, Some(ExportTask::Choosing { .. })) {
            self.export = None;
        }
        if let PreviewState::Loading { visible, .. } = &mut self.state {
            // Hold the single worker slot until the outstanding read finishes.
            *visible = false;
        } else {
            self.state = PreviewState::Closed;
        }
    }

    fn poll(&mut self, ctx: &egui::Context) {
        if let PreviewState::Selecting(selection) = &mut self.state {
            self.state = match poll_file_selection(ctx, selection) {
                Poll::Pending => return,
                Poll::Ready(Ok(Some(path))) => Self::start_read(ctx, path),
                Poll::Ready(Ok(None)) => PreviewState::Closed,
                Poll::Ready(Err(reason)) => PreviewState::Failed(reason.into()),
            };
        }
        if let PreviewState::Loading { finished, visible } = &self.state {
            let result = match finished.try_recv() {
                Ok(result) => result,
                Err(mpsc::TryRecvError::Empty) => return,
                Err(mpsc::TryRecvError::Disconnected) => {
                    Err("The preview reader stopped unexpectedly".into())
                }
            };
            self.state = match (*visible, result) {
                (true, Ok(document)) => {
                    PreviewState::Ready(Box::new(PreviewDocument::new(document)))
                }
                (true, Err(reason)) => PreviewState::Failed(reason),
                (false, _) => PreviewState::Closed,
            };
        }
    }

    fn start_read(ctx: &egui::Context, path: PathBuf) -> PreviewState {
        let (send, finished) = mpsc::channel();
        let ctx = ctx.clone();
        let worker = std::thread::Builder::new()
            .name("gentle-sequence-preview".into())
            .spawn(move || {
                let result = std::panic::catch_unwind(|| SequenceFilePreview::load(path))
                    .map_err(|_| "The preview parser stopped unexpectedly".to_string())
                    .and_then(|result| result.map_err(|error| format!("{error:#}")));
                let _ = send.send(result);
                ctx.request_repaint_of(egui::ViewportId::ROOT);
            });
        match worker {
            Ok(_) => PreviewState::Loading {
                finished,
                visible: true,
            },
            Err(error) => {
                PreviewState::Failed(format!("Could not start the preview reader: {error}"))
            }
        }
    }

    fn render(
        &mut self,
        ui: &mut egui::Ui,
        engine: &RwLock<GentleEngine>,
    ) -> (bool, Option<PreviewAction>) {
        let close = ui
            .horizontal(|ui| {
                help_topics::button(ui, help_topics::HelpTopic::SequencePreview);
                ui.label("Export the displayed record or import checked records.");
                ui.button("Close").clicked()
            })
            .inner;
        ui.separator();
        if let Some(error) = &self.import_error {
            ui.colored_label(ui.visuals().error_fg_color, error);
        }
        if let Some(status) = &self.export_status {
            match status {
                Ok(message) => ui.label(message),
                Err(reason) => ui.colored_label(ui.visuals().error_fg_color, reason),
            };
        }
        let mut action = None;
        match &mut self.state {
            PreviewState::Loading { .. } => {
                ui.horizontal(|ui| {
                    ui.spinner();
                    ui.label("Reading sequence file...");
                });
            }
            PreviewState::Ready(document) => {
                action =
                    document.render(ui, self.importing.is_some(), self.export.as_ref(), engine);
            }
            PreviewState::Failed(reason) => {
                ui.colored_label(ui.visuals().error_fg_color, reason.as_str());
            }
            PreviewState::Closed | PreviewState::Selecting(_) => {}
        }
        (close, action)
    }
}

struct MapJob {
    source: std::sync::Weak<RwLock<DNAsequence>>,
    set: RestrictionDisplaySet,
    finished: mpsc::Receiver<Result<DNAsequence, String>>,
}

struct PreviewDocument {
    source: SequenceFilePreview,
    summary: SequenceFileRecordsPreview,
    active: usize,
    selected: BTreeSet<usize>,
    view: PreviewView,
    enzyme_set: Option<RestrictionDisplaySet>,
    map_job: Option<MapJob>,
    map_error: Option<String>,
}

impl PreviewDocument {
    fn new(source: SequenceFilePreview) -> Self {
        let summary = source.summary();
        let view = PreviewView::new(&source.path, source.format, source.records[0].clone());
        Self {
            source,
            summary,
            active: 0,
            selected: BTreeSet::new(),
            view,
            enzyme_set: None,
            map_job: None,
            map_error: None,
        }
    }

    fn inspect(&mut self, index: usize) {
        if self.active != index {
            self.view = PreviewView::new(
                &self.source.path,
                self.source.format,
                self.source.records[index].clone(),
            );
            self.active = index;
            self.enzyme_set = None;
            self.map_error = None;
        }
    }

    fn import_request(&self) -> Option<ImportSequenceFileRecordsRequest> {
        if self.selected.is_empty() {
            return None;
        }
        Some(ImportSequenceFileRecordsRequest {
            path: self.source.path.to_str()?.into(),
            expected_sha256: self.summary.source_sha256.clone(),
            record_numbers: self.selected.iter().copied().collect(),
        })
    }

    fn export_choice(&self, format: SequenceFileExportFormat) -> Option<ExportChoice> {
        Some(ExportChoice {
            path: self.source.path.to_str()?.into(),
            expected_sha256: self.summary.source_sha256.clone(),
            number: self.summary.records.get(self.active)?.record_number,
            format,
            enzyme_set: if format == SequenceFileExportFormat::Svg {
                self.enzyme_set.clone()
            } else {
                None
            },
        })
    }

    fn start_map(&mut self, ctx: &egui::Context, set: RestrictionDisplaySet) {
        if self.map_job.is_some() {
            return;
        }
        self.map_error = None;
        let source = Arc::downgrade(&self.view.dna);
        let dna = self.view.dna.clone();
        let filter = set.clone();
        let (send, finished) = mpsc::channel();
        let ctx = ctx.clone();
        match std::thread::Builder::new()
            .name("gentle-preview-restriction-layer".into())
            .spawn(move || {
                let result = dna
                    .read()
                    .map(|dna| dna.clone())
                    .map_err(|_| "Preview record unavailable".to_string())
                    .and_then(|mut copy| {
                        crate::engine::prepare_file_map(&mut copy, &filter)
                            .map_err(|e| e.message)?;
                        Ok(copy)
                    });
                let _ = send.send(result);
                ctx.request_repaint_of(egui::ViewportId::ROOT);
            }) {
            Ok(_) => {
                self.map_job = Some(MapJob {
                    source,
                    set,
                    finished,
                })
            }
            Err(error) => self.map_error = Some(error.to_string()),
        }
    }

    fn poll_map(&mut self) {
        let Some(job) = self.map_job.take() else {
            return;
        };
        let result = match job.finished.try_recv() {
            Ok(result) => result,
            Err(mpsc::TryRecvError::Empty) => {
                self.map_job = Some(job);
                return;
            }
            Err(mpsc::TryRecvError::Disconnected) => Err("Map worker stopped".into()),
        };
        // Even browsing away and back to the same number creates a different view.
        if !job.source.ptr_eq(&Arc::downgrade(&self.view.dna)) {
            return;
        }
        match result {
            Ok(dna) => {
                *self.view.dna.write().unwrap() = dna;
                let mut display = self.view.display.write().unwrap();
                display.set_preferred_restriction_enzymes(job.set.enzymes.clone());
                display.set_restriction_enzyme_display_mode(
                    RestrictionEnzymeDisplayMode::PreferredOnly,
                );
                display.set_show_restriction_enzyme_sites(true);
                self.enzyme_set = Some(job.set);
            }
            Err(error) => self.map_error = Some(error),
        }
    }

    fn map_menu(&mut self, ui: &mut egui::Ui, engine: &RwLock<GentleEngine>) {
        let label = self
            .enzyme_set
            .as_ref()
            .map_or("Off", |set| set.name.as_str());
        ui.menu_button(format!("Map enzymes: {label}"), |ui| {
            ui.small("Only this preview and its SVG. Changing records clears the layer.");
            if ui
                .selectable_label(self.enzyme_set.is_none(), "Off")
                .clicked()
            {
                self.enzyme_set = None;
                self.map_error = None;
                self.view
                    .display
                    .write()
                    .unwrap()
                    .set_show_restriction_enzyme_sites(false);
                ui.close();
            }
            let Ok(guard) = engine.try_read() else {
                ui.small("Project busy");
                return;
            };
            let sets = &guard.state().display.restriction_display_sets.sets;
            if sets.is_empty() {
                ui.small("Create named sets in a DNA map's restriction menu.");
            }
            egui::ScrollArea::vertical()
                .max_height(200.0)
                .show(ui, |ui| {
                    for set in sets {
                        if ui
                            .selectable_label(self.enzyme_set.as_ref() == Some(set), &set.name)
                            .on_hover_text(set.enzymes.join(", "))
                            .clicked()
                        {
                            self.start_map(ui.ctx(), set.clone());
                            ui.close();
                        }
                    }
                });
        });
    }

    fn render(
        &mut self,
        ui: &mut egui::Ui,
        importing: bool,
        export: Option<&ExportTask>,
        engine: &RwLock<GentleEngine>,
    ) -> Option<PreviewAction> {
        self.poll_map();
        let mut action = None;
        let available = !importing
            && export.is_none()
            && self.map_job.is_none()
            && self.source.path.to_str().is_some();
        ui.horizontal_wrapped(|ui| {
            ui.strong(format!("{} records", self.summary.records.len()));
            if let Some(job) = &self.map_job {
                ui.spinner();
                ui.label(format!("Mapping {}...", job.set.name));
            } else {
                ui.add_enabled_ui(!importing && export.is_none(), |ui| {
                    self.map_menu(ui, engine)
                });
            }
            let row = &self.summary.records[self.active];
            ui.add_enabled_ui(available, |ui| {
                ui.menu_button(format!("Export record {}", row.record_number), |ui| {
                    let map = if row.circular { "Circular map (SVG)..." } else { "Linear map (SVG)..." };
                    for (label, format) in [
                        (map, SequenceFileExportFormat::Svg),
                        ("Sequence (GenBank)...", SequenceFileExportFormat::GenBank),
                        ("Sequence (EMBL)...", SequenceFileExportFormat::Embl),
                    ] {
                        if ui.button(label).clicked() {
                            action = self.export_choice(format).map(PreviewAction::Export);
                            ui.close();
                        }
                    }
                }).response.on_hover_text("Export the complete displayed record without importing it. Checkboxes apply only to import.");
            });
            let import = ui
                .add_enabled(
                    available && !self.selected.is_empty(),
                    egui::Button::new(format!("Import selected ({})", self.selected.len())),
                )
                .on_hover_text("Add checked records to the current project as one undoable step.");
            if import.clicked() {
                action = self.import_request().map(PreviewAction::Import);
            }
            if importing {
                ui.spinner();
                ui.label("Importing selected records...");
            }
            if let Some(task) = export {
                ui.spinner();
                match task {
                    ExportTask::Choosing { choice, .. } => ui.label(format!("Choose a file for record {}", choice.number)),
                    ExportTask::Writing { number, .. } => ui.label(format!("Exporting record {number}...")),
                };
            }
        });
        if let Some(error) = &self.map_error {
            ui.colored_label(ui.visuals().error_fg_color, error);
        }
        if self.source.path.to_str().is_none() {
            ui.small("This path cannot be used for import or export. Preview is still available.");
        }
        let row_height = ui.spacing().interact_size.y;
        let mut inspect = None;
        egui::ScrollArea::vertical()
            .id_salt("sequence_file_records")
            .max_height(145.0)
            .show_rows(ui, row_height, self.summary.records.len(), |ui, range| {
                for index in range {
                    let row = &self.summary.records[index];
                    let label = format!(
                        "{}. {}{} | {} bp | {} | {} features",
                        row.record_number,
                        row.name.as_deref().unwrap_or("(unnamed)"),
                        row.accession
                            .as_ref()
                            .map_or_else(String::new, |id| format!(" [{id}]")),
                        row.length_bp,
                        if row.circular { "circular" } else { "linear" },
                        row.feature_count
                    );
                    ui.horizontal(|ui| {
                        let mut checked = self.selected.contains(&row.record_number);
                        if ui
                            .add_enabled(!importing, egui::Checkbox::without_text(&mut checked))
                            .on_hover_text(format!(
                                "Include record {} in the import",
                                row.record_number
                            ))
                            .changed()
                        {
                            if checked {
                                self.selected.insert(row.record_number);
                            } else {
                                self.selected.remove(&row.record_number);
                            }
                        }
                        if ui
                            .add(
                                egui::Button::new(&label)
                                    .selected(index == self.active)
                                    .truncate(),
                            )
                            .on_hover_text(&label)
                            .clicked()
                        {
                            inspect = Some(index);
                        }
                    });
                }
            });
        if let Some(index) = inspect {
            self.inspect(index);
        }
        ui.separator();
        ui.push_id(self.active, |ui| self.view.render(ui));
        action
    }
}

struct PreviewView {
    summary: String,
    length: usize,
    dna: Arc<RwLock<DNAsequence>>,
    display: Arc<RwLock<DnaDisplay>>,
    map: RenderDna,
    bases: RenderSequence,
    feature_id: Option<usize>,
    reveal_feature_in_list: bool,
}

// Navigate a single local span, not a joined envelope or a remote location.
fn first_local_span(location: &Location, length: usize) -> Option<(usize, usize)> {
    match location {
        Location::Range((from, _), (to, _)) => {
            let from = usize::try_from(*from).ok()?;
            let to = usize::try_from(*to).ok()?;
            (from < to && to <= length).then_some((from, to))
        }
        Location::Complement(inner) => first_local_span(inner, length),
        Location::Join(parts) | Location::Order(parts) => {
            parts.iter().find_map(|part| first_local_span(part, length))
        }
        _ => None,
    }
}

impl PreviewView {
    fn new(path: &Path, format: SequenceFileFormat, dna: DNAsequence) -> Self {
        let length = dna.len();
        let topology = if dna.is_circular() {
            "circular"
        } else {
            "linear"
        };
        let filename = path
            .file_name()
            .unwrap_or(path.as_os_str())
            .to_string_lossy();
        let summary = format!(
            "{} | {} | {length} bp | {topology}",
            filename,
            SequenceFilePreview::format_label(format)
        );
        let dna = Arc::new(RwLock::new(dna));
        let mut display = DnaDisplay::default();
        display.set_show_restriction_enzyme_sites(false);
        display.set_show_gc_contents(false);
        display.set_show_tfbs(true);
        display.set_hidden_feature_kinds(Default::default());
        display.set_sequence_panel_max_text_length_bp(0);
        let display = Arc::new(RwLock::new(display));
        Self {
            summary,
            length,
            map: RenderDna::new(dna.clone(), display.clone()),
            bases: RenderSequence::new_single_sequence(dna.clone(), display.clone()),
            dna,
            display,
            feature_id: None,
            reveal_feature_in_list: false,
        }
    }

    fn focus_feature(&mut self, id: Option<usize>, from_map: bool) {
        self.feature_id = id;
        self.reveal_feature_in_list = from_map && id.is_some();
        self.map.select_feature(id);
        let range = id.and_then(|id| {
            let dna = self.dna.read().unwrap();
            first_local_span(&dna.features().get(id)?.location, self.length)
        });
        {
            let mut display = self.display.write().unwrap();
            if let Some((from, to)) = range {
                display.select(Selection::new(from, to, self.length));
                if !from_map && !self.map.is_circular() {
                    let span = (2 * (to - from)).clamp(120.min(self.length), self.length);
                    let start = from
                        .saturating_sub((span - (to - from)) / 2)
                        .min(self.length - span);
                    display.set_linear_viewport(start, span);
                }
            } else {
                display.deselect();
            }
        }
        self.bases.request_scroll_to_selection();
    }

    fn render(&mut self, ui: &mut egui::Ui) {
        ui.add(egui::Label::new(egui::RichText::new(&self.summary).strong()).truncate())
            .on_hover_text(&self.summary);
        if !self.map.is_circular() && ui.button("Full map").clicked() {
            self.display
                .write()
                .unwrap()
                .set_linear_viewport(0, self.length);
        }
        let map_size = egui::vec2(ui.available_width(), (ui.available_height() * 0.5).max(1.0));
        let response = ui
            .allocate_ui_with_layout(map_size, egui::Layout::top_down(egui::Align::Min), |ui| {
                ui.add(self.map.clone())
            })
            .inner;
        if response.clicked_by(egui::PointerButton::Primary) {
            self.map.on_click(ui.input(|input| input.pointer.clone()));
            self.focus_feature(self.map.get_selected_feature_id(), true);
            ui.ctx().request_repaint();
        }
        ui.separator();
        ui.columns(2, |columns| {
            for column in columns.iter_mut() {
                column.set_clip_rect(column.clip_rect().intersect(column.max_rect()));
            }
            columns[0].strong("Features");
            if let Some(id) = self.render_features(&mut columns[0]) {
                self.focus_feature(Some(id), false);
                columns[0].ctx().request_repaint();
            }
            columns[1].strong("Bases (first segment on feature selection)");
            self.bases.render(&mut columns[1]);
        });
    }

    fn render_features(&mut self, ui: &mut egui::Ui) -> Option<usize> {
        let dna = self.dna.read().unwrap();
        let features = dna.features();
        if features.is_empty() {
            ui.label("No annotated features");
            return None;
        }
        let row_height = ui.spacing().interact_size.y;
        let available_height = ui.available_height().max(1.0);
        let mut scroll = egui::ScrollArea::vertical()
            .id_salt("preview_features")
            .max_height(available_height);
        if std::mem::take(&mut self.reveal_feature_in_list)
            && let Some(id) = self.feature_id
        {
            let row_pitch = row_height + ui.spacing().item_spacing.y;
            scroll = scroll
                .vertical_scroll_offset((id as f32 * row_pitch - available_height / 2.0).max(0.0));
        }
        scroll
            .show_rows(ui, row_height, features.len(), |ui, rows| {
                let mut chosen = None;
                for id in rows {
                    let feature = &features[id];
                    let label = format!("{} ({})", RenderDna::feature_name(feature), feature.kind);
                    let button = egui::Button::new(&label)
                        .selected(self.feature_id == Some(id))
                        .truncate();
                    if ui
                        .add_sized([ui.available_width(), row_height], button)
                        .on_hover_ui(|ui| {
                            ui.strong(&label);
                            ui.monospace(feature.location.to_gb_format());
                        })
                        .clicked()
                    {
                        chosen = Some(id);
                    }
                }
                chosen
            })
            .inner
    }
}

impl GENtleApp {
    pub(super) fn sequence_preview_viewport_id() -> egui::ViewportId {
        egui::ViewportId::from_hash_of("gentle_sequence_preview")
    }

    pub(super) fn hosted_sequence_preview_id() -> egui::Id {
        egui::Id::unique("hosted_sequence_preview")
    }

    pub(super) fn prompt_sequence_preview(&mut self) -> String {
        if self.sequence_preview.is_visible() {
            self.queue_focus_viewport(Self::sequence_preview_viewport_id());
            return "Focused the existing sequence preview".into();
        }
        if self.pending_project_open_dialog.is_some() {
            return "Close the project file picker before opening a sequence preview".into();
        }
        if self
            .sequence_preview
            .begin(|| Box::pin(async { pick_sequence_file(native_file_sheet_available()).await }))
        {
            "Choose one file for a read-only sequence preview".into()
        } else {
            "A sequence preview, import or export is already in progress".into()
        }
    }

    pub(super) fn render_sequence_preview(&mut self, ctx: &egui::Context) {
        self.finish_selected_sequence_file_import();
        self.poll_sequence_file_export(ctx);
        let selecting = matches!(self.sequence_preview.state, PreviewState::Selecting(_));
        self.sequence_preview.poll(ctx);
        if selecting && matches!(self.sequence_preview.state, PreviewState::Closed) {
            self.app_status = "Sequence preview cancelled".into();
        }
        if !self.sequence_preview.is_visible() {
            return;
        }
        let viewport_id = Self::sequence_preview_viewport_id();
        let spec = self.hosted_window_spec_for_viewport(
            PREVIEW_TITLE,
            Self::hosted_sequence_preview_id(),
            viewport_id,
            egui::vec2(920.0, 680.0),
            egui::vec2(420.0, 320.0),
        );
        let mut open = true;
        let mut close_button = false;
        let mut action = None;
        if ctx.embed_viewports() {
            egui_compat::show_hosted_window(ctx, &spec, &mut open, |ui| {
                (close_button, action) = self.sequence_preview.render(ui, &self.engine);
            });
            self.clear_viewport_foreground_request_after_render(viewport_id);
        } else {
            let builder = egui_compat::viewport_builder_for_hosted_window(&spec);
            ctx.show_viewport_immediate(viewport_id, builder, |ui, class| {
                self.note_viewport_focus_if_active(ui.ctx(), viewport_id);
                if class == egui::ViewportClass::EmbeddedWindow {
                    egui_compat::show_hosted_window(&mut *ui, &spec, &mut open, |ui| {
                        (close_button, action) = self.sequence_preview.render(ui, &self.engine);
                    });
                } else {
                    egui_compat::show_central_panel(
                        &mut *ui,
                        egui::CentralPanel::default(),
                        |ui| {
                            (close_button, action) = self.sequence_preview.render(ui, &self.engine);
                        },
                    );
                    open &= !Self::viewport_close_requested_or_shortcut(ui.ctx());
                }
            });
        }
        if !open || close_button {
            self.sequence_preview.close();
            ctx.request_repaint();
        } else if let Some(action) = action {
            self.sequence_preview.export_status = None;
            self.sequence_preview.import_error = None;
            match action {
                PreviewAction::Import(request) => {
                    self.start_selected_sequence_file_import(ctx, request)
                }
                PreviewAction::Export(_) if self.pending_project_open_dialog.is_some() => {
                    self.sequence_preview.export_status =
                        Some(Err("Close the project file picker before exporting.".into()));
                }
                PreviewAction::Export(choice) => {
                    self.sequence_preview.export = Some(ExportTask::Choosing {
                        picker: Box::pin(pick_export_file(choice.format, choice.number)),
                        choice,
                    });
                    ctx.request_repaint();
                }
            }
        }
    }

    fn poll_sequence_file_export(&mut self, ctx: &egui::Context) {
        let Some(task) = self.sequence_preview.export.take() else {
            return;
        };
        let status = match task {
            ExportTask::Choosing { choice, mut picker } => {
                match poll_file_selection(ctx, &mut picker) {
                    Poll::Pending => {
                        self.sequence_preview.export =
                            Some(ExportTask::Choosing { choice, picker });
                        return;
                    }
                    Poll::Ready(Ok(None)) => Ok("Sequence export cancelled".to_owned()),
                    Poll::Ready(Err(reason)) => Err(reason.to_owned()),
                    Poll::Ready(Ok(Some(path))) => {
                        match choice.request(path).and_then(|(request, set)| {
                            self.start_sequence_file_export(ctx, request, set)
                        }) {
                            Ok(writing) => {
                                self.sequence_preview.export = Some(writing);
                                return;
                            }
                            Err(error) => Err(error),
                        }
                    }
                }
            }
            ExportTask::Writing { number, finished } => match finished.try_recv() {
                Ok(status) => status,
                Err(mpsc::TryRecvError::Empty) => {
                    self.sequence_preview.export = Some(ExportTask::Writing { number, finished });
                    return;
                }
                Err(mpsc::TryRecvError::Disconnected) => {
                    Err("The export worker stopped unexpectedly".into())
                }
            },
        };
        self.app_status = match &status {
            Ok(message) => message.clone(),
            Err(error) => format!("Could not export record: {error}"),
        };
        self.sequence_preview.export_status = Some(status);
    }

    fn start_sequence_file_export(
        &self,
        ctx: &egui::Context,
        request: ExportSequenceFileRecordRequest,
        enzyme_set: Option<RestrictionDisplaySet>,
    ) -> Result<ExportTask, String> {
        let number = request.record_number;
        // Keep only the protected project path and the displayed set snapshot.
        // Editing or deleting a set while the save sheet is open must not redirect it.
        let project_path = self
            .engine
            .try_read()
            .map_err(|_| "Project path unavailable; retry the export.")?
            .host_project_path()
            .map(Path::to_owned);
        let (send, finished) = mpsc::channel();
        let ctx = ctx.clone();
        std::thread::Builder::new()
            .name("gentle-export-file-record".into())
            .stack_size(16 * 1024 * 1024)
            .spawn(move || {
                let mut engine = GentleEngine::new();
                if let Some(set) = enzyme_set {
                    engine
                        .display_state_mut()
                        .restriction_display_sets
                        .sets
                        .push(set);
                }
                let result = engine
                    .set_host_project_path(project_path.as_deref())
                    .and_then(|_| {
                        engine.apply(Operation::ExportSequenceFileRecord {
                            request: Box::new(request),
                        })
                    })
                    .map_err(|error| error.message)
                    .and_then(|result| {
                        result
                            .sequence_file_record_export
                            .map(|receipt| {
                                format!(
                                    "Exported record {} to {}",
                                    receipt.record.record_number, receipt.output
                                )
                            })
                            .ok_or_else(|| "Missing export receipt".to_string())
                    });
                let _ = send.send(result);
                ctx.request_repaint_of(egui::ViewportId::ROOT);
            })
            .map_err(|error| format!("Could not start export: {error}"))?;
        Ok(ExportTask::Writing { number, finished })
    }

    fn start_selected_sequence_file_import(
        &mut self,
        ctx: &egui::Context,
        request: ImportSequenceFileRecordsRequest,
    ) {
        let Ok(engine_state) = self.engine.read() else {
            self.sequence_preview.import_error = Some("The current project is unavailable.".into());
            return;
        };
        let project_id = engine_state.instance_id();
        drop(engine_state);
        let engine = self.engine.clone();
        let ctx = ctx.clone();
        let (sender, receiver) = mpsc::channel();
        self.sequence_preview.import_error = None;
        let worker = std::thread::Builder::new()
            .name("gentle-import-file-records".into())
            .stack_size(16 * 1024 * 1024)
            .spawn(move || {
                let result =
                    crate::background_engine::execute_on_engine_snapshot(&engine, |snapshot| {
                        if snapshot.instance_id() != project_id {
                            return Err(EngineError::invalid_input(
                                "The project changed before the import started",
                            ));
                        }
                        snapshot.apply(Operation::ImportSequenceFileRecords { request })
                    });
                let _ = sender.send(result);
                ctx.request_repaint_of(egui::ViewportId::ROOT);
            });
        match worker {
            Ok(_) => self.sequence_preview.importing = Some(receiver),
            Err(error) => {
                self.sequence_preview.import_error =
                    Some(format!("Could not start import: {error}"))
            }
        }
    }

    fn finish_selected_sequence_file_import(&mut self) {
        let Some(receiver) = &self.sequence_preview.importing else {
            return;
        };
        let outcome = match receiver.try_recv() {
            Ok(result) => result.map_err(|error| error.message),
            Err(mpsc::TryRecvError::Empty) => return,
            Err(mpsc::TryRecvError::Disconnected) => {
                Err("The import worker stopped unexpectedly".into())
            }
        };
        self.sequence_preview.importing = None;
        match outcome {
            Ok(result) => {
                self.sequence_preview.close();
                self.app_status = Self::format_op_result_status(
                    "Imported selected file records",
                    &result.created_seq_ids,
                    &result.warnings,
                    &[],
                );
            }
            Err(error) => {
                let message = format!("Could not import selected records: {error}");
                self.sequence_preview.import_error = Some(message.clone());
                self.app_status = message;
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{
        engine::{Engine, Operation, ProjectState},
        engine_shell::parse_shell_line,
    };
    use std::{
        fs,
        time::{Duration, Instant},
    };

    // Same documented hand-crafted fixture as the format parity tests.
    const GENBANK: &str = include_str!("../../test_files/fixtures/import_parity/toy.small.gb");

    fn select_file(preview: &mut SequencePreview, ctx: &egui::Context, path: Option<PathBuf>) {
        assert!(preview.begin(|| Box::pin(std::future::ready(Ok(path)))));
        preview.poll(ctx);
        let deadline = Instant::now() + Duration::from_secs(10);
        while matches!(preview.state, PreviewState::Loading { .. }) {
            assert!(Instant::now() < deadline, "preview worker did not finish");
            std::thread::sleep(Duration::from_millis(1));
            preview.poll(ctx);
        }
    }

    #[test]
    fn sequence_preview_picker_is_deferred_and_has_one_selection_slot() {
        let mut app = GENtleApp::default();
        let intent = parse_shell_line("ui open sequence-preview").unwrap();
        assert!(app.try_apply_shell_ui_intent(&intent).is_some());
        assert!(matches!(
            app.sequence_preview.state,
            PreviewState::Selecting(_)
        ));
        assert!(
            !app.sequence_preview
                .begin(|| panic!("a duplicate picker would be opened"))
        );
        // Drop the unpolled native picker before testing the no-sheet refusal.
        app.sequence_preview.close();
        assert!(
            app.sequence_preview
                .begin(|| Box::pin(pick_sequence_file(false)))
        );
        app.sequence_preview.poll(&egui::Context::default());
        assert!(
            matches!(&app.sequence_preview.state, PreviewState::Failed(message) if message.contains("main GENtle window"))
        );
    }

    #[test]
    fn sequence_preview_drops_completion_after_closing_a_loading_window() {
        let mut preview = SequencePreview::default();
        let (send, finished) = mpsc::channel();
        preview.state = PreviewState::Loading {
            finished,
            visible: true,
        };
        preview.close();
        assert!(!preview.is_visible());
        assert!(!preview.begin(|| panic!("a second read would be admitted")));
        // A successful late result must not reopen the discarded preview.
        send.send(Ok(SequenceFilePreview {
            path: "synthetic.gb".into(),
            format: SequenceFileFormat::GenBank,
            source_sha256: String::new(),
            records: vec![DNAsequence::from_sequence("ACGT").unwrap()],
        }))
        .unwrap();
        let ctx = egui::Context::default();
        preview.poll(&ctx);
        assert!(matches!(preview.state, PreviewState::Closed));
        select_file(&mut preview, &ctx, None);
        assert!(matches!(preview.state, PreviewState::Closed));
    }

    #[test]
    fn sequence_preview_navigation_keeps_compound_segments_distinct() {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("circle.gb");
        let text = GENBANK
            .replace("linear", "circular")
            .replace("complement(60..90)", "complement(join(110..120,1..12))");
        fs::write(&path, text).unwrap();
        let mut view = PreviewDocument::new(SequenceFilePreview::load(path).unwrap()).view;
        assert!(view.map.is_circular());
        view.focus_feature(Some(2), false);
        assert_eq!(view.map.get_selected_feature_id(), Some(2));
        assert_eq!(
            view.display.read().unwrap().selection().unwrap().parts(),
            [(109, 120)]
        );
        view.focus_feature(Some(1), true);
        assert_eq!(view.map.get_selected_feature_id(), Some(1));
        assert!(view.reveal_feature_in_list);
        assert_eq!(
            view.display.read().unwrap().selection().unwrap().parts(),
            [(4, 30)]
        );
        view.focus_feature(None, true);
        assert!(view.display.read().unwrap().selection().is_none());
        assert_eq!(
            first_local_span(
                &Location::from_gb_format("REMOTE:1..8").unwrap(),
                view.length
            ),
            None
        );
        assert_eq!(
            first_local_span(&Location::simple_range(0, 121), view.length),
            None
        );
    }

    #[test]
    fn sequence_preview_never_changes_project_until_the_separate_import() {
        let dir = tempfile::tempdir().unwrap();
        let source = dir.path().join("toy 'quoted' \u{03b1}.gb");
        let broken = dir.path().join("truncated.gb");
        let project = dir.path().join("prior.gentle.json");
        let project_bytes = serde_json::to_vec(&ProjectState::default()).unwrap();
        let source_bytes = GENBANK
            .replace("\r\n", "\n")
            .replace('\n', "\r\n")
            .into_bytes();
        fs::write(&project, &project_bytes).unwrap();
        fs::write(&source, &source_bytes).unwrap();
        fs::write(&broken, b"LOCUS broken\n").unwrap();

        let mut app = GENtleApp::default();
        app.current_project_path = Some(project.to_str().unwrap().to_string());
        app.mark_clean_snapshot();
        {
            let mut engine = app.engine.write().unwrap();
            for id in ["existing", "redo_control"] {
                engine
                    .apply(Operation::CreateSequenceFromText {
                        sequence_text: "ACGT".into(),
                        output_id: Some(id.into()),
                        name: None,
                        circular: false,
                    })
                    .unwrap();
            }
            engine.undo_last_operation().unwrap();
            assert_eq!(engine.redo_available(), 1);
        }
        assert!(app.is_project_dirty());
        let state = |app: &GENtleApp| {
            let engine = app.engine.read().unwrap();
            (
                engine.instance_id(),
                engine.mutation_revision(),
                serde_json::to_value(engine.state()).unwrap(),
                serde_json::to_value(engine.operation_log()).unwrap(),
                serde_json::to_value(engine.history_summary()).unwrap(),
                app.current_project_path.clone(),
            )
        };
        let before = state(&app);
        let ctx = egui::Context::default();
        for path in [None, Some(broken), Some(source.clone())] {
            let should_succeed = path.as_ref() == Some(&source);
            let should_fail = path.is_some() && !should_succeed;
            select_file(&mut app.sequence_preview, &ctx, path);
            if should_succeed {
                let PreviewState::Ready(document) = &mut app.sequence_preview.state else {
                    panic!("the available sequence should open");
                };
                let view = &mut document.view;
                assert_eq!(view.length, 120);
                view.focus_feature(Some(2), false);
                assert_eq!(view.map.get_selected_feature_id(), Some(2));
                assert_eq!(
                    view.display.read().unwrap().selection().unwrap().parts(),
                    [(59, 90)]
                );
                let output = ctx.run_ui(
                    egui::RawInput {
                        screen_rect: Some(egui::Rect::from_min_size(
                            egui::Pos2::ZERO,
                            egui::vec2(1024.0, 800.0),
                        )),
                        ..Default::default()
                    },
                    |ui| app.render_sequence_preview(ui.ctx()),
                );
                assert!(!output.shapes.is_empty());
                output.drop_without_applying_deltas();
            } else if should_fail {
                assert!(
                    matches!(&app.sequence_preview.state, PreviewState::Failed(message) if message.contains("terminator"))
                );
            } else {
                assert!(matches!(app.sequence_preview.state, PreviewState::Closed));
            }
            assert_eq!(state(&app), before);
            assert!(app.is_project_dirty());
            app.sequence_preview.close();
            assert_eq!(state(&app), before);
            assert!(app.new_windows.is_empty());
            assert!(app.pending_project_action.is_none());
            assert_eq!(fs::read(&project).unwrap(), project_bytes);
            assert_eq!(fs::read(&source).unwrap(), source_bytes);
            assert_eq!(fs::read_dir(dir.path()).unwrap().count(), 3);
        }

        let imported = app
            .import_sequence_file_into_project(source.to_str().unwrap())
            .unwrap();
        assert_eq!(imported.len(), 1);
        assert_eq!(app.new_windows.len(), 1);
        let engine = app.engine.read().unwrap();
        assert_eq!(engine.state().sequences[&imported[0]].len(), 120);
        assert!(
            engine
                .state()
                .lineage
                .seq_to_node
                .contains_key(&imported[0])
        );
        assert!(
            engine
                .operation_log()
                .last()
                .is_some_and(|record| matches!(&record.op, Operation::LoadFile { .. }))
        );
        assert_eq!(engine.redo_available(), 0);
        assert_eq!(fs::read(project).unwrap(), project_bytes);
        assert_eq!(fs::read(source).unwrap(), source_bytes);
    }

    #[test]
    fn restriction_display_sets_preview_is_local_and_drops_stale_worker_results() {
        let dir = tempfile::tempdir().unwrap();
        let source = dir.path().join("two.fa");
        fs::write(&source, b">first\nAAGAATTCAAAGGATCCAAAA\n>second\nTTAA\n").unwrap();
        let mut doc = PreviewDocument::new(SequenceFilePreview::load(source).unwrap());
        let set = RestrictionDisplaySet {
            name: "Lab".into(),
            enzymes: vec!["EcoRI".into()],
        };
        let mut copy = doc.source.records[0].clone();
        crate::engine::prepare_file_map(&mut copy, &set).unwrap();
        let deliver = |doc: &mut PreviewDocument| {
            let (send, finished) = mpsc::channel();
            doc.map_job = Some(MapJob {
                source: Arc::downgrade(&doc.view.dna),
                set: set.clone(),
                finished,
            });
            send.send(Ok(copy.clone())).unwrap();
        };
        deliver(&mut doc);
        doc.poll_map();
        assert_eq!(
            doc.view
                .dna
                .read()
                .unwrap()
                .restriction_enzyme_sites()
                .len(),
            1
        );
        assert!(doc.source.records[0].restriction_enzyme_sites().is_empty());
        assert!(
            doc.view
                .display
                .read()
                .unwrap()
                .show_restriction_enzyme_sites()
        );
        let svg = doc.export_choice(SequenceFileExportFormat::Svg).unwrap();
        assert!(
            doc.export_choice(SequenceFileExportFormat::GenBank)
                .unwrap()
                .enzyme_set
                .is_none()
        );
        deliver(&mut doc);
        doc.inspect(1);
        doc.poll_map();
        assert!(doc.enzyme_set.is_none());
        assert_eq!(doc.view.dna.read().unwrap().len(), 4);
        let (request, captured) = svg.request(dir.path().join("map.svg")).unwrap();
        assert_eq!(captured, Some(set));
        assert_eq!(request.record_number, 1);
        assert_eq!(request.enzyme_set.as_deref(), Some("Lab"));
    }

    #[test]
    fn sequence_file_export_gui_uses_inspected_row_even_after_browsing_and_cancel() {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("two.fa");
        fs::write(&path, b">same\nACGT\n>same\nGGCCTTA\n").unwrap();
        let ctx = egui::Context::default();
        let mut app = GENtleApp::default();
        let before = serde_json::to_value(app.engine.read().unwrap().state()).unwrap();
        select_file(&mut app.sequence_preview, &ctx, Some(path));
        let PreviewState::Ready(document) = &mut app.sequence_preview.state else {
            panic!("expected preview");
        };
        document.selected.insert(1);
        document.inspect(1);
        let format = SequenceFileExportFormat::GenBank;
        let cancelled = document.export_choice(format).unwrap();
        let choice = document.export_choice(format).unwrap();
        assert!(
            document
                .export_choice(format)
                .unwrap()
                .request(dir.path().join("wrong.svg"))
                .is_err()
        );
        document.inspect(0);
        app.sequence_preview.export = Some(ExportTask::Choosing {
            choice: cancelled,
            picker: Box::pin(std::future::ready(Ok(None))),
        });
        app.poll_sequence_file_export(&ctx);
        assert!(app.sequence_preview.export.is_none());
        assert!(app.app_status.contains("cancelled"));
        let output = dir.path().join("selected");
        app.sequence_preview.export = Some(ExportTask::Choosing {
            choice,
            picker: Box::pin(std::future::ready(Ok(Some(output.clone())))),
        });
        let deadline = Instant::now() + Duration::from_secs(10);
        while app.sequence_preview.export.is_some() {
            assert!(Instant::now() < deadline, "export worker did not finish");
            app.poll_sequence_file_export(&ctx);
            std::thread::sleep(Duration::from_millis(1));
        }
        assert!(
            app.app_status.contains("Exported record 2"),
            "{}",
            app.app_status
        );
        let copy = SequenceFilePreview::load(output.with_extension("gb")).unwrap();
        assert_eq!(
            copy.records[0].forward_bytes().to_ascii_uppercase(),
            b"GGCCTTA"
        );
        let PreviewState::Ready(document) = &app.sequence_preview.state else {
            panic!("export must keep the preview open");
        };
        assert_eq!(document.active, 0);
        assert_eq!(document.import_request().unwrap().record_numbers, [1]);
        assert_eq!(
            serde_json::to_value(app.engine.read().unwrap().state()).unwrap(),
            before
        );
    }

    #[test]
    fn sequence_preview_review_follows_record_number_independently_of_import_selection() {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("two.fa");
        fs::write(&path, b">same\nACGT\n>same\nGGCCTTA\n").unwrap();
        let mut document = PreviewDocument::new(SequenceFilePreview::load(path.clone()).unwrap());
        assert!(document.import_request().is_none());
        assert_eq!(document.view.length, 4);
        document.selected.insert(1);
        document.inspect(1);
        assert_eq!(document.view.length, 7);
        let request = document.import_request().unwrap();
        assert_eq!(request.record_numbers, [1]);
        assert_eq!(request.expected_sha256, document.summary.source_sha256);
        assert_eq!(request.path, path.to_str().unwrap());
    }
}
