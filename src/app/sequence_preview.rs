//! A transient sequence viewer with no project handle or import actions.

use super::{
    GENtleApp, help_topics,
    native_file_picker::{
        FileSelection, FileSelectionResult, native_file_sheet_available, poll_file_selection,
    },
};
use crate::{
    dna_display::{DnaDisplay, Selection},
    dna_sequence::{
        DNAsequence,
        preview::{PreviewFormat, SequenceFilePreview},
    },
    egui_compat,
    render_dna::RenderDna,
    render_sequence::RenderSequence,
};
use eframe::egui;
use gb_io::seq::Location;
use std::{
    path::{Path, PathBuf},
    sync::{Arc, RwLock, mpsc},
    task::Poll,
};

pub(super) const PREVIEW_TITLE: &str = "Sequence File Preview (Read-only)";

async fn pick_sequence_file(sheet_available: bool) -> FileSelectionResult {
    if !sheet_available {
        return Err("Activate the main GENtle window before opening the preview picker");
    }
    Ok(rfd::AsyncFileDialog::new()
        .set_title("Choose a sequence file to preview (read-only)")
        .add_filter("SnapGene, GenBank, or EMBL", PreviewFormat::EXTENSIONS)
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
    Ready(Box<PreviewView>),
    Failed(String),
}

#[derive(Default)]
pub(super) struct SequencePreview {
    state: PreviewState,
}

impl SequencePreview {
    fn begin(&mut self, picker: impl FnOnce() -> FileSelection) -> bool {
        if !matches!(self.state, PreviewState::Closed) {
            return false;
        }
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
                (true, Ok(document)) => PreviewState::Ready(Box::new(PreviewView::new(document))),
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

    fn render(&mut self, ui: &mut egui::Ui) -> bool {
        let close = ui
            .horizontal(|ui| {
                help_topics::button(ui, help_topics::HelpTopic::SequencePreview);
                ui.label("Read-only. To import, use File > Open Sequence...");
                ui.button("Close").clicked()
            })
            .inner;
        ui.separator();
        match &mut self.state {
            PreviewState::Loading { .. } => {
                ui.horizontal(|ui| {
                    ui.spinner();
                    ui.label("Reading sequence file...");
                });
            }
            PreviewState::Ready(view) => view.render(ui),
            PreviewState::Failed(reason) => {
                ui.colored_label(ui.visuals().error_fg_color, reason.as_str());
            }
            PreviewState::Closed | PreviewState::Selecting(_) => {}
        }
        close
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
    fn new(document: SequenceFilePreview) -> Self {
        let dna = document.dna;
        let length = dna.len();
        let topology = if dna.is_circular() {
            "circular"
        } else {
            "linear"
        };
        let filename = document
            .path
            .file_name()
            .unwrap_or(document.path.as_os_str())
            .to_string_lossy();
        let summary = format!(
            "{} | {} | {length} bp | {topology}",
            filename,
            document.format.label()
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
            "A sequence preview selection or read is already in progress".into()
        }
    }

    pub(super) fn render_sequence_preview(&mut self, ctx: &egui::Context) {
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
        if ctx.embed_viewports() {
            egui_compat::show_hosted_window(ctx, &spec, &mut open, |ui| {
                close_button = self.sequence_preview.render(ui);
            });
            self.clear_viewport_foreground_request_after_render(viewport_id);
        } else {
            let builder = egui_compat::viewport_builder_for_hosted_window(&spec);
            ctx.show_viewport_immediate(viewport_id, builder, |ui, class| {
                self.note_viewport_focus_if_active(ui.ctx(), viewport_id);
                if class == egui::ViewportClass::EmbeddedWindow {
                    egui_compat::show_hosted_window(&mut *ui, &spec, &mut open, |ui| {
                        close_button = self.sequence_preview.render(ui);
                    });
                } else {
                    egui_compat::show_central_panel(
                        &mut *ui,
                        egui::CentralPanel::default(),
                        |ui| {
                            close_button = self.sequence_preview.render(ui);
                        },
                    );
                    open &= !Self::viewport_close_requested_or_shortcut(ui.ctx());
                }
            });
        }
        if !open || close_button {
            self.sequence_preview.close();
            ctx.request_repaint();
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
            format: PreviewFormat::GenBank,
            dna: DNAsequence::from_sequence("ACGT").unwrap(),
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
        let mut view = PreviewView::new(SequenceFilePreview::load(path).unwrap());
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
                let PreviewState::Ready(view) = &mut app.sequence_preview.state else {
                    panic!("the available sequence should open");
                };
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
}
