//! Read-only catalog search and explicit adoption of one reviewed feature.

use super::MainAreaDna;
use crate::{
    app::native_file_picker::{FileSelection, native_file_sheet_available, poll_file_selection},
    egui_compat::{HostedWindowSpec, show_hosted_window},
    engine::{GentleEngine, VendorAnnotationReview, review_vendor_annotations},
};
use eframe::egui;
use std::{
    fmt,
    path::PathBuf,
    sync::{Arc, Mutex, RwLock, Weak, mpsc},
    task::Poll,
    time::Instant,
};

struct Scan {
    engine: Weak<RwLock<GentleEngine>>,
    results: Mutex<mpsc::Receiver<Result<VendorAnnotationReview, String>>>,
}

#[derive(Default)]
pub(super) struct VendorAnnotationUi {
    open: bool,
    snapshot: String,
    picker: Option<Mutex<FileSelection>>,
    running: Option<Scan>,
    review: Option<(Weak<RwLock<GentleEngine>>, VendorAnnotationReview)>,
    selected: Option<usize>,
    status: String,
}

impl Clone for VendorAnnotationUi {
    fn clone(&self) -> Self {
        Self::default()
    }
}

impl fmt::Debug for VendorAnnotationUi {
    fn fmt(&self, out: &mut fmt::Formatter<'_>) -> fmt::Result {
        out.debug_struct("VendorAnnotationUi")
            .field("open", &self.open)
            .finish_non_exhaustive()
    }
}

impl VendorAnnotationUi {
    fn clear_review(&mut self) {
        self.review = None;
        self.selected = None;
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
                        self.snapshot = path.into();
                        self.clear_review();
                    } else {
                        self.status = "The snapshot path is not representable as UTF-8".into();
                    }
                }
                Ok(None) => {}
                Err(error) => self.status = error.into(),
            }
        }
        if let Some(running) = &mut self.running {
            match running.results.get_mut().unwrap().try_recv() {
                Ok(result) => {
                    let engine = running.engine.clone();
                    self.running = None;
                    match result {
                        Ok(review) => self.review = Some((engine, review)),
                        Err(error) => self.status = error,
                    }
                }
                Err(mpsc::TryRecvError::Disconnected) => {
                    self.running = None;
                    self.status = "Catalog review ended without a result".into();
                }
                Err(mpsc::TryRecvError::Empty) => {}
            }
        }
    }
}

impl MainAreaDna {
    pub(super) fn open_vendor_annotation_workspace(&mut self) {
        self.vendor_annotation.open = true;
    }

    pub(super) fn render_vendor_annotation_workspace(&mut self, ctx: &egui::Context) {
        if !self.vendor_annotation.open {
            return;
        }
        let mut state = std::mem::take(&mut self.vendor_annotation);
        state.poll(ctx);
        let mut open = true;
        let mut scan = false;
        let mut apply = false;
        let spec = HostedWindowSpec::new(
            "Suggest catalog annotations",
            egui::Id::unique(("vendor_annotations", self.panel_scope_key())),
            egui::vec2(690.0, 510.0),
            egui::vec2(325.0, 230.0),
        );
        show_hosted_window(ctx, &spec, &mut open, |ui| {
            egui::ScrollArea::vertical().show(ui, |ui| {
                ui.label(format!("Target: {}", self.seq_id.as_deref().unwrap_or("no project sequence")));
                ui.label("Choose a staged vendor snapshot. Exact matches are proposals, not validated feature function.");
                let ready = state.running.is_none() && state.picker.is_none();
                ui.horizontal_wrapped(|ui| {
                    if ui.add_enabled(ready, egui::TextEdit::singleline(&mut state.snapshot).hint_text("Cache snapshot JSON")).changed() { state.clear_review(); }
                    if ui.add_enabled(ready, egui::Button::new("Browse...")).clicked() {
                        let pick: FileSelection = Box::pin(async {
                            if !native_file_sheet_available() { return Err("Cannot open the snapshot picker without a native window") }
                            let selected = rfd::AsyncFileDialog::new().add_filter("Vendor snapshot", &["json"]).pick_file().await;
                            Ok(selected.map(|file| file.path().to_path_buf()))
                        });
                        state.picker = Some(Mutex::new(pick));
                        ctx.request_repaint();
                    }
                });
                scan = ui.add_enabled(ready && self.seq_id.is_some() && !state.snapshot.trim().is_empty(), egui::Button::new("Scan cache snapshot")).clicked();
                if state.running.is_some() { ui.spinner(); }
                if let Some((_, report)) = &state.review {
                    ui.separator();
                    ui.label(format!("{} | snapshot {}", report.vendor, &report.snapshot_sha256[..12]));
                    ui.label(format!("{} proposals, {} ambiguous, {} unsupported, {} already annotated", report.proposals.len(), report.ambiguous, report.unsupported, report.already_annotated));
                    for (index, row) in report.proposals.iter().enumerate() {
                        let strand = if row.reverse { "reverse" } else { "forward" };
                        let title = format!("{} ({})  {}..{}  {}", row.label, row.kind, row.start + 1, row.end, strand);
                        let sources = row.sources.iter().map(|source| format!("{} / {}: {}\n{}\nSHA-256 {}", source.collection, source.id, source.name, source.page, source.sha256)).collect::<Vec<_>>().join("\n\n");
                        ui.selectable_value(&mut state.selected, Some(index), title).on_hover_text(sources);
                    }
                    let current_target = self.seq_id.as_deref() == Some(report.target_id.as_str());
                    apply = ui.add_enabled(ready && current_target && state.selected.is_some(), egui::Button::new("Add selected annotation")).clicked();
                }
                if !state.status.is_empty() { ui.label(&state.status); }
            });
        });
        if !open {
            self.vendor_annotation = VendorAnnotationUi::default();
            return;
        }
        if scan {
            state.clear_review();
            if let (Some(engine), Some(seq_id)) = (&self.engine, &self.seq_id) {
                let captured = engine
                    .try_read()
                    .ok()
                    .and_then(|guard| guard.state().sequences.get(seq_id).cloned());
                if let Some(dna) = captured {
                    let (send, receive) = mpsc::channel();
                    let id = seq_id.clone();
                    let path = PathBuf::from(state.snapshot.trim());
                    let wake = ctx.clone();
                    let viewport = ctx.viewport_id();
                    match std::thread::Builder::new()
                        .name("vendor-annotation-review".into())
                        .spawn(move || {
                            let result = review_vendor_annotations(&id, &dna, &path)
                                .map_err(|error| error.message);
                            let _ = send.send(result);
                            wake.request_repaint_of(viewport);
                        }) {
                        Ok(_) => {
                            state.running = Some(Scan {
                                engine: Arc::downgrade(engine),
                                results: Mutex::new(receive),
                            })
                        }
                        Err(error) => {
                            state.status = format!("Could not start catalog review: {error}")
                        }
                    }
                } else {
                    state.status = "Active sequence is unavailable or the project is busy".into();
                }
            }
        } else if apply
            && let Some(row) = state.selected
            && let Some((original, review)) = state.review.take()
        {
            state.selected = None;
            if let Some(engine) = self.engine.clone().filter(|current| {
                original
                    .upgrade()
                    .is_some_and(|past| Arc::ptr_eq(&past, current))
            }) {
                let started = Instant::now();
                let result = engine
                    .try_write()
                    .ok()
                    .map(|mut guard| guard.apply_vendor_annotation(&review, row));
                match result {
                    Some(Ok(result)) => {
                        self.handle_operation_success(result, started);
                        state.status =
                            "Annotation added; scan again before applying another proposal".into();
                        ctx.request_repaint_of(egui::ViewportId::ROOT);
                    }
                    Some(Err(error)) => state.status = error.message,
                    None => {
                        state.review = Some((original, review));
                        state.selected = Some(row);
                        state.status = "Project is busy; try again".into();
                    }
                }
            } else {
                state.status = "Project changed; scan again before applying any proposal".into();
            }
        }
        self.vendor_annotation = state;
    }
}
