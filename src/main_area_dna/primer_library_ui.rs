//! Selection, background invocation and presentation for the read-only primer preview.

use super::MainAreaDna;
use crate::{
    app::native_file_picker::{FileSelection, native_file_sheet_available, poll_file_selection},
    background_engine::execute_read_only_operation_on_engine_snapshot,
    egui_compat::{HostedWindowSpec, show_hosted_window},
    engine::{GentleEngine, Operation},
};
use eframe::egui;
use egui_extras::{Column, TableBuilder};
use gentle_protocol::primer_library::{
    MAX_PRIMER_LIBRARY_TARGETS, PrimerLibraryMatchStatus, PrimerLibraryPreview,
    PrimerLibraryPreviewRequest, PrimerLibraryTargetMatch,
};
use std::{
    collections::BTreeSet,
    fmt,
    sync::{Arc, Mutex, RwLock, mpsc},
    task::Poll,
};

type PreviewResult = Result<Box<PrimerLibraryPreview>, String>;

fn spawn_preview_worker(
    engine: Arc<RwLock<GentleEngine>>,
    request: PrimerLibraryPreviewRequest,
    repaint: impl FnOnce() + Send + 'static,
) -> std::io::Result<mpsc::Receiver<PreviewResult>> {
    let (send, receive) = mpsc::channel();
    // Engine dispatch needs the same explicit stack as other desktop workers.
    std::thread::Builder::new()
        .name("primer-library-preview".into())
        .stack_size(16 * 1024 * 1024)
        .spawn(move || {
            let result = execute_read_only_operation_on_engine_snapshot(
                &engine,
                Operation::PreviewPrimerLibrary { request },
            )
            .map_err(|error| error.message)
            .and_then(|result| {
                result
                    .primer_library_preview
                    .ok_or_else(|| "No primer preview was returned".into())
            });
            let _ = send.send(result);
            repaint();
        })?;
    Ok(receive)
}

#[derive(Default)]
pub(super) struct PrimerLibraryUi {
    open: bool,
    available: Vec<String>,
    selected: BTreeSet<String>,
    path: String,
    picker: Option<Mutex<FileSelection>>,
    running: Option<Mutex<mpsc::Receiver<PreviewResult>>>,
    report: Option<Box<PrimerLibraryPreview>>,
    report_target: usize,
    status: String,
}

impl Clone for PrimerLibraryUi {
    fn clone(&self) -> Self {
        Self::default()
    }
}

impl fmt::Debug for PrimerLibraryUi {
    fn fmt(&self, out: &mut fmt::Formatter<'_>) -> fmt::Result {
        out.debug_struct("PrimerLibraryUi")
            .field("open", &self.open)
            .finish_non_exhaustive()
    }
}

impl PrimerLibraryUi {
    fn clear_report(&mut self) {
        self.report = None;
        self.report_target = 0;
        self.status.clear();
    }

    fn poll(&mut self, ctx: &egui::Context) {
        if let Some(picker) = &mut self.picker
            && let Poll::Ready(value) = poll_file_selection(ctx, picker.get_mut().unwrap())
        {
            self.picker = None;
            match value {
                Ok(Some(path)) => {
                    if let Some(path) = path.to_str() {
                        self.path = path.into();
                        self.clear_report();
                    } else {
                        self.status = "The selected path is not representable as UTF-8".into();
                    }
                }
                Ok(None) => {}
                Err(error) => self.status = error.into(),
            }
        }
        if let Some(running) = &mut self.running {
            match running.get_mut().unwrap().try_recv() {
                Ok(result) => {
                    self.running = None;
                    match result {
                        Ok(report) => self.report = Some(report),
                        Err(error) => self.status = error,
                    }
                }
                Err(mpsc::TryRecvError::Disconnected) => {
                    self.running = None;
                    self.status = "Primer preview ended without a result".into();
                }
                Err(mpsc::TryRecvError::Empty) => {}
            }
        }
    }

    fn render_report(&mut self, ui: &mut egui::Ui) {
        let Some(report) = &self.report else { return };
        ui.separator();
        let target_index = &mut self.report_target;
        egui::ComboBox::from_id_salt("primer_library_report_target")
            .selected_text(&report.targets[*target_index].seq_id)
            .show_ui(ui, |ui| {
                for (index, target) in report.targets.iter().enumerate() {
                    ui.selectable_value(target_index, index, &target.seq_id);
                }
            });
        let target = &report.targets[*target_index];
        let mut counts = [0; 3];
        for primer in &report.primers {
            let index = match primer.matches[*target_index].status {
                PrimerLibraryMatchStatus::Unique => 0,
                PrimerLibraryMatchStatus::Ambiguous => 1,
                PrimerLibraryMatchStatus::Unmatched => 2,
            };
            counts[index] += 1;
        }
        ui.label(format!(
            "{} unique, {} ambiguous, {} unmatched",
            counts[0], counts[1], counts[2]
        ));
        ui.small("Snapshot only. Run again after editing a target or the primer table.");
        let row_height = ui.spacing().interact_size.y.max(20.0);
        TableBuilder::new(ui)
            .id_salt(("primer_library_results", *target_index))
            .striped(true)
            .column(Column::initial(155.0).resizable(true).clip(true))
            .column(Column::initial(108.0).clip(true))
            .column(Column::remainder().clip(true))
            .header(row_height, |mut header| {
                for text in ["Primer", "Exact match", "Placement(s)"] {
                    header.col(|ui| {
                        ui.strong(text);
                    });
                }
            })
            .body(|body| {
                body.rows(row_height, report.primers.len(), |mut row| {
                    let primer = &report.primers[row.index()];
                    let hit = &primer.matches[*target_index];
                    row.col(|ui| {
                        let label = ui.add(egui::Label::new(&primer.name).truncate());
                        label.on_hover_ui(|ui| {
                            ui.label(format!(
                                "Row {} | 5'-{}-3'",
                                primer.row, primer.sequence_5_to_3
                            ));
                            if let Some(labels) = &primer.labels {
                                ui.label(labels);
                            }
                            if let Some(description) = &primer.description {
                                ui.label(description);
                            }
                        });
                    });
                    row.col(|ui| {
                        ui.label(match hit.status {
                            PrimerLibraryMatchStatus::Unique => "Unique",
                            PrimerLibraryMatchStatus::Ambiguous => "Ambiguous",
                            PrimerLibraryMatchStatus::Unmatched => "Unmatched",
                        });
                    });
                    row.col(|ui| {
                        let text = placement_label(hit, target.length_bp);
                        ui.add(egui::Label::new(&text).truncate())
                            .on_hover_text(text);
                    });
                });
            });
    }
}

fn placement_label(result: &PrimerLibraryTargetMatch, length: usize) -> String {
    if result.placements.is_empty() {
        return "No exact placement".into();
    }
    result
        .placements
        .iter()
        .map(|placement| {
            let strand = if placement.reverse {
                "reverse"
            } else {
                "forward"
            };
            let start = placement.start_0based + 1;
            let end = placement.end_0based_exclusive;
            if end > length {
                format!("{start}..{} ({strand}, crosses origin)", end - length)
            } else {
                format!("{start}..{end} ({strand})")
            }
        })
        .collect::<Vec<_>>()
        .join("; ")
}

impl MainAreaDna {
    pub(super) fn open_primer_library(&mut self) {
        if self.primer_library.open {
            return;
        }
        self.primer_library = PrimerLibraryUi {
            open: true,
            ..Default::default()
        };
        if let Some(engine) = self
            .engine
            .as_ref()
            .and_then(|engine| engine.try_read().ok())
        {
            self.primer_library.available = engine
                .state()
                .sequences
                .iter()
                .filter(|(_, dna)| !dna.is_protein_sequence() && !dna.is_empty())
                .map(|(id, _)| id.clone())
                .collect();
            self.primer_library.available.sort();
            if let Some(id) = self
                .seq_id
                .as_ref()
                .filter(|id| self.primer_library.available.contains(*id))
            {
                self.primer_library.selected.insert(id.clone());
            }
        } else {
            self.primer_library.status =
                "Cannot read the project right now. Close and reopen the preview to retry.".into();
        }
    }

    pub(super) fn render_primer_library(&mut self, ctx: &egui::Context) {
        if !self.primer_library.open {
            return;
        }
        let mut state = std::mem::take(&mut self.primer_library);
        state.poll(ctx);
        let mut open = true;
        let mut preview = false;
        let spec = HostedWindowSpec::new(
            "Preview primer library",
            egui::Id::unique(("primer_library", self.panel_scope_key())),
            egui::vec2(700.0, 550.0),
            egui::vec2(390.0, 300.0),
        );
        show_hosted_window(ctx, &spec, &mut open, |ui| {
            ui.label("Check existing primers from a CSV/TSV table (Name, Sequence, optional Description and Labels). Exact placements are not PCR validation. Nothing is added to the project.");
            let ready = state.running.is_none() && state.picker.is_none();
            ui.horizontal_wrapped(|ui| {
                if ui
                    .add_enabled(
                        ready,
                        egui::TextEdit::singleline(&mut state.path).hint_text("Primer table path"),
                    )
                    .changed()
                {
                    state.clear_report();
                }
                if ui
                    .add_enabled(ready, egui::Button::new("Browse..."))
                    .clicked()
                {
                    let pick: FileSelection = Box::pin(async {
                        if !native_file_sheet_available() {
                            return Err(
                                "Cannot open the primer table picker without a native window",
                            );
                        }
                        let selected = rfd::AsyncFileDialog::new()
                            .add_filter("Primer table", &["csv", "tsv"])
                            .pick_file()
                            .await;
                        Ok(selected.map(|file| file.path().to_path_buf()))
                    });
                    state.picker = Some(Mutex::new(pick));
                    ctx.request_repaint();
                }
            });
            let mut changed = false;
            egui::CollapsingHeader::new(format!(
                "Target sequences ({}/{MAX_PRIMER_LIBRARY_TARGETS} selected)",
                state.selected.len()
            ))
            .default_open(true)
            .show(ui, |ui| {
                let row_height = ui.spacing().interact_size.y.max(20.0);
                egui::ScrollArea::vertical().max_height(105.0).show_rows(
                    ui,
                    row_height,
                    state.available.len(),
                    |ui, range| {
                        for index in range {
                            let id = &state.available[index];
                            let mut selected = state.selected.contains(id);
                            let allowed =
                                selected || state.selected.len() < MAX_PRIMER_LIBRARY_TARGETS;
                            if ui
                                .add_enabled(
                                    ready && allowed,
                                    egui::Checkbox::new(&mut selected, id),
                                )
                                .changed()
                            {
                                if selected {
                                    state.selected.insert(id.clone());
                                } else {
                                    state.selected.remove(id);
                                }
                                changed = true;
                            }
                        }
                    },
                );
            });
            if changed {
                state.clear_report();
            }
            ui.horizontal(|ui| {
                preview = ui
                    .add_enabled(
                        ready && !state.selected.is_empty() && !state.path.trim().is_empty(),
                        egui::Button::new("Preview exact matches"),
                    )
                    .clicked();
                if state.running.is_some() {
                    ui.spinner();
                    ui.label("Checking selected sequences...");
                }
            });
            if !state.status.is_empty() {
                ui.label(&state.status);
            }
            state.render_report(ui);
        });
        if !open {
            return;
        }
        if preview && let Some(engine) = self.engine.clone() {
            state.clear_report();
            let request = PrimerLibraryPreviewRequest {
                path: state.path.trim().to_owned(),
                seq_ids: state.selected.iter().cloned().collect(),
            };
            let wake = ctx.clone();
            let viewport = ctx.viewport_id();
            match spawn_preview_worker(engine, request, move || wake.request_repaint_of(viewport)) {
                Ok(receive) => state.running = Some(Mutex::new(receive)),
                Err(error) => state.status = format!("Could not start primer preview: {error}"),
            }
        }
        self.primer_library = state;
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{dna_sequence::DNAsequence, engine::ProjectState};

    #[test]
    fn primer_library_ui_worker_dispatches_without_committing_the_snapshot() {
        // Invented local oligo and target, not a biological assay.
        let root = tempfile::tempdir().unwrap();
        let path = root.path().join("preview.csv");
        std::fs::write(&path, b"Name,Sequence\nSynthetic,ACCT\n").unwrap();
        let mut state = ProjectState::default();
        state.sequences.insert(
            "target".into(),
            DNAsequence::from_sequence("ACGACCTAACG").unwrap(),
        );
        let shared = Arc::new(RwLock::new(GentleEngine::from_state(state)));
        let before = serde_json::to_value(shared.read().unwrap().state()).unwrap();
        let request = PrimerLibraryPreviewRequest {
            path: path.to_str().unwrap().into(),
            seq_ids: vec!["target".into()],
        };
        let receiver = spawn_preview_worker(shared.clone(), request, || {}).unwrap();
        let preview = receiver
            .recv_timeout(std::time::Duration::from_secs(10))
            .unwrap()
            .unwrap();
        assert_eq!(
            preview.primers[0].matches[0].status,
            PrimerLibraryMatchStatus::Unique
        );
        let engine = shared.read().unwrap();
        assert_eq!(serde_json::to_value(engine.state()).unwrap(), before);
        assert_eq!(engine.journal_len(), 0);
    }
}
