//! Read-only catalog search and explicit adoption of reviewed feature batches.

use super::MainAreaDna;
use crate::{
    app::native_file_picker::{FileSelection, native_file_sheet_available, poll_file_selection},
    egui_compat::{HostedWindowSpec, show_hosted_window},
    engine::{
        CatalogAnnotationProposal, DetachedEngineExecution, Engine, GentleEngine,
        LocalAnnotationReferenceRequest, LocalAnnotationReview, OpResult, Operation,
        VendorAnnotationReview, inspect_local_annotation_reference, review_local_annotations,
        review_vendor_annotations,
    },
    render_dna::RenderDna,
};
use eframe::egui;
use gentle_protocol::sequence_file_records::SequenceFileRecordsPreview;
use std::{
    collections::BTreeSet,
    fmt,
    path::PathBuf,
    sync::{Arc, Mutex, RwLock, Weak, mpsc},
    task::Poll,
    time::Instant,
};

const CATALOG_ANNOTATION_APPLY_STACK_SIZE: usize = 16 * 1024 * 1024;

struct Scan {
    engine: Weak<RwLock<GentleEngine>>,
    results: Mutex<mpsc::Receiver<Result<ScanOutcome, String>>>,
}

enum AnnotationReview {
    Vendor(VendorAnnotationReview),
    Local(LocalAnnotationReview),
}

enum ScanOutcome {
    Records(SequenceFileRecordsPreview),
    Reviewed(AnnotationReview),
}

struct ApplyBatch {
    engine: Weak<RwLock<GentleEngine>>,
    seq_id: String,
    started: Instant,
    results: Mutex<mpsc::Receiver<Result<(DetachedEngineExecution, OpResult), String>>>,
}

struct AppliedAnnotationRows {
    added: Vec<String>,
    existing: Vec<String>,
}

impl AppliedAnnotationRows {
    fn from_result(result: &OpResult) -> Option<Self> {
        fn rows<S>(
            proposals: &[CatalogAnnotationProposal<S>],
            added_indices: &[usize],
            existing: &[CatalogAnnotationProposal<S>],
        ) -> AppliedAnnotationRows {
            AppliedAnnotationRows {
                added: added_indices
                    .iter()
                    .filter_map(|&index| proposals.get(index))
                    .map(row_title)
                    .collect(),
                existing: existing.iter().map(row_title).collect(),
            }
        }

        if let Some(report) = &result.vendor_annotation_review {
            Some(rows(
                &report.proposals,
                &report.added_proposal_indices,
                &report.existing_matches,
            ))
        } else {
            result.local_annotation_review.as_ref().map(|report| {
                rows(
                    &report.proposals,
                    &report.added_proposal_indices,
                    &report.existing_matches,
                )
            })
        }
    }

    fn render(&self, ui: &mut egui::Ui) {
        if !self.added.is_empty() {
            ui.collapsing("Added in last batch", |ui| {
                for row in &self.added {
                    ui.label(row);
                }
            });
        }
        if !self.existing.is_empty() {
            ui.collapsing("Already present when the batch was added", |ui| {
                for row in &self.existing {
                    ui.label(row);
                }
            });
        }
    }
}

#[derive(Default)]
pub(super) struct VendorAnnotationUi {
    open: bool,
    source_path: String,
    local_records: Option<SequenceFileRecordsPreview>,
    record_number: Option<usize>,
    picker: Option<Mutex<FileSelection>>,
    running: Option<Scan>,
    applying: Option<ApplyBatch>,
    review: Option<(Weak<RwLock<GentleEngine>>, AnnotationReview)>,
    applied_rows: Option<AppliedAnnotationRows>,
    proposal_colors: Vec<Option<egui::Color32>>,
    selected: BTreeSet<usize>,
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
    fn is_vendor_path(&self) -> bool {
        std::path::Path::new(&self.source_path)
            .extension()
            .and_then(|ext| ext.to_str())
            .is_some_and(|ext| ext.eq_ignore_ascii_case("json"))
    }

    fn clear_source(&mut self) {
        self.local_records = None;
        self.record_number = None;
        self.clear_review();
    }

    fn clear_review(&mut self) {
        self.review = None;
        self.applied_rows = None;
        self.proposal_colors.clear();
        self.selected.clear();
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
                        self.source_path = path.into();
                        self.clear_source();
                    } else {
                        self.status = "The reference path is not representable as UTF-8".into();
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
                        Ok(ScanOutcome::Records(records)) => {
                            self.record_number = (records.records.len() == 1).then_some(1);
                            self.local_records = Some(records);
                        }
                        Ok(ScanOutcome::Reviewed(review)) => {
                            self.proposal_colors = review.proposal_colors();
                            self.review = Some((engine, review));
                        }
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

    fn start_scan(
        &mut self,
        ctx: &egui::Context,
        engine: Weak<RwLock<GentleEngine>>,
        task: impl FnOnce() -> Result<ScanOutcome, String> + Send + 'static,
    ) {
        let (send, receive) = mpsc::channel();
        let wake = ctx.clone();
        let viewport = ctx.viewport_id();
        match std::thread::Builder::new()
            .name("catalog-annotation-review".into())
            .spawn(move || {
                let _ = send.send(task());
                wake.request_repaint_of(viewport);
            }) {
            Ok(_) => {
                self.running = Some(Scan {
                    engine,
                    results: Mutex::new(receive),
                })
            }
            Err(error) => self.status = format!("Could not start catalog review: {error}"),
        }
    }

    fn poll_apply(&mut self, area: &mut MainAreaDna, ctx: &egui::Context) {
        let Some(applying) = &mut self.applying else {
            return;
        };
        let outcome = match applying.results.get_mut().unwrap().try_recv() {
            Ok(outcome) => outcome,
            Err(mpsc::TryRecvError::Disconnected) => {
                Err("Annotation batch ended without a result".into())
            }
            Err(mpsc::TryRecvError::Empty) => return,
        };
        let applying = self.applying.take().unwrap();
        let (mut detached, result) = match outcome {
            Ok(batch) => batch,
            Err(error) => {
                self.status = error;
                return;
            }
        };
        let current = applying.engine.upgrade().filter(|past| {
            area.seq_id.as_deref() == Some(applying.seq_id.as_str())
                && area
                    .engine
                    .as_ref()
                    .is_some_and(|current| Arc::ptr_eq(past, current))
        });
        if let Some(engine) = current {
            let commit = engine
                .try_write()
                .ok()
                .map(|mut engine| engine.commit_detached_execution(&mut detached));
            match commit {
                Some(Ok(old)) => {
                    std::thread::spawn(move || drop(old));
                    self.clear_review();
                    self.applied_rows = AppliedAnnotationRows::from_result(&result);
                    self.status = result.messages.first().cloned().unwrap_or_default();
                    area.handle_operation_success(result, applying.started);
                    ctx.request_repaint_of(egui::ViewportId::ROOT);
                }
                Some(Err(error)) => self.status = error.message,
                None => {
                    self.status = "Project is busy; the batch was not applied. Try again.".into()
                }
            }
        } else {
            self.status = "Project or target changed; the batch was not applied.".into();
        }
        std::thread::spawn(move || drop(detached));
    }
}

fn row_title<S>(row: &CatalogAnnotationProposal<S>) -> String {
    let strand = if row.reverse { "reverse" } else { "forward" };
    let class = if let Some(class) = &row.regulatory_class {
        format!(" / {class}")
    } else if row.regulatory_class_conflict {
        " / conflicting classes, not copied".into()
    } else {
        String::new()
    };
    format!(
        "{} ({}{class})  {}..{}  {}",
        row.label,
        row.kind,
        row.start + 1,
        row.end,
        strand
    )
}

impl AnnotationReview {
    fn proposal_colors(&self) -> Vec<Option<egui::Color32>> {
        fn color(
            feature: Result<gb_io::seq::Feature, crate::engine::EngineError>,
        ) -> Option<egui::Color32> {
            feature.ok().as_ref().map(RenderDna::feature_color)
        }
        match self {
            Self::Vendor(review) => review
                .proposals
                .iter()
                .map(|row| color(review.build_proposal(row)))
                .collect(),
            Self::Local(review) => review
                .proposals
                .iter()
                .map(|row| color(review.build_proposal(row)))
                .collect(),
        }
    }

    fn target_id(&self) -> &str {
        match self {
            Self::Vendor(report) => &report.target_id,
            Self::Local(report) => &report.target_id,
        }
    }

    fn apply_operation(&self, path: String, selected: Vec<usize>) -> Operation {
        match self {
            Self::Vendor(review) => Operation::ApplyVendorPlasmidAnnotations {
                request: review.batch_request(path, selected),
            },
            Self::Local(review) => Operation::ApplyLocalReferenceAnnotations {
                request: review.batch_request(path, selected),
            },
        }
    }

    fn render(
        &self,
        ui: &mut egui::Ui,
        ready: bool,
        selected: &mut BTreeSet<usize>,
        colors: &[Option<egui::Color32>],
    ) {
        match self {
            Self::Vendor(report) => {
                ui.label(format!(
                    "{} | snapshot {}",
                    report.vendor,
                    &report.snapshot_sha256[..12]
                ));
                render_review_rows(
                    ui,
                    ready,
                    selected,
                    (&report.proposals, colors),
                    &report.existing_matches,
                    (report.ambiguous, report.unsupported),
                    |row| {
                        row.sources
                            .iter()
                            .map(|source| {
                                format!(
                                    "{} / {}: {}\n{}\nSHA-256 {}",
                                    source.collection,
                                    source.id,
                                    source.name,
                                    source.page,
                                    source.sha256
                                )
                            })
                            .collect::<Vec<_>>()
                            .join("\n\n")
                    },
                );
            }
            Self::Local(report) => {
                let reference = &report.reference;
                let heading = format!(
                    "{} | record {}",
                    reference.file_name, reference.record.record_number
                );
                let origin = format!("{heading}\n{}", reference.source_sha256);
                ui.label(heading).on_hover_text(&origin);
                render_review_rows(
                    ui,
                    ready,
                    selected,
                    (&report.proposals, colors),
                    &report.existing_matches,
                    (report.ambiguous, report.unsupported),
                    |_| origin.clone(),
                );
            }
        }
    }
}

fn render_review_rows<S>(
    ui: &mut egui::Ui,
    ready: bool,
    selection: &mut BTreeSet<usize>,
    (proposals, colors): (&[CatalogAnnotationProposal<S>], &[Option<egui::Color32>]),
    existing: &[CatalogAnnotationProposal<S>],
    (ambiguous, unsupported): (usize, usize),
    describe_source: impl Fn(&CatalogAnnotationProposal<S>) -> String,
) {
    ui.label(format!("{} proposals, {ambiguous} ambiguous, {unsupported} unsupported, {} locations already annotated", proposals.len(), existing.len()));
    ui.horizontal_wrapped(|ui| {
        if ui
            .add_enabled(
                ready && !proposals.is_empty(),
                egui::Button::new("Select all proposals"),
            )
            .clicked()
        {
            *selection = (0..proposals.len()).collect();
        }
        if ui
            .add_enabled(
                ready && !selection.is_empty(),
                egui::Button::new("Clear selection"),
            )
            .clicked()
        {
            selection.clear();
        }
    });
    for (index, row) in proposals.iter().enumerate() {
        let mut selected = selection.contains(&index);
        let changed = ui
            .horizontal_wrapped(|ui| {
                if let Some(Some(color)) = colors.get(index) {
                    let (rect, response) =
                        ui.allocate_exact_size(egui::vec2(10.0, 10.0), egui::Sense::hover());
                    ui.painter().rect_filled(rect, 1.0, *color);
                    response.on_hover_text("Preview of the DNA map color after adoption");
                }
                ui.add_enabled(ready, egui::Checkbox::new(&mut selected, row_title(row)))
                    .on_hover_text(describe_source(row))
                    .changed()
            })
            .inner;
        if changed {
            if selected {
                selection.insert(index);
            } else {
                selection.remove(&index);
            }
        }
    }
    if !existing.is_empty() {
        ui.collapsing("Already present: leave unchanged", |ui| {
            for row in existing {
                ui.label(row_title(row));
            }
        });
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
        state.poll_apply(self, ctx);
        let mut open = true;
        let mut list_records = false;
        let mut scan = false;
        let mut apply = false;
        let spec = HostedWindowSpec::new(
            "Suggest catalog annotations",
            egui::Id::unique(("vendor_annotations", self.panel_scope_key())),
            egui::vec2(690.0, 510.0),
            egui::vec2(325.0, 230.0),
        );
        show_hosted_window(ctx, &spec, &mut open, |ui| {
            crate::app::help_topics::button(ui, crate::app::help_topics::HelpTopic::CatalogAnnotations);
            egui::ScrollArea::vertical().show(ui, |ui| {
                ui.label(format!("Target: {}", self.seq_id.as_deref().unwrap_or("no project sequence")));
                ui.label("Choose a staged vendor snapshot or a local GenBank/EMBL reference. Exact matches are proposals, not validated feature function.");
                let ready = state.running.is_none() && state.applying.is_none() && state.picker.is_none();
                ui.horizontal_wrapped(|ui| {
                    if ui.add_enabled(ready, egui::TextEdit::singleline(&mut state.source_path).hint_text("Snapshot JSON or GenBank/EMBL")).changed() { state.clear_source(); }
                    if ui.add_enabled(ready, egui::Button::new("Browse...")).clicked() {
                        let pick: FileSelection = Box::pin(async {
                            if !native_file_sheet_available() { return Err("Cannot open the reference picker without a native window") }
                            let selected = rfd::AsyncFileDialog::new()
                                .add_filter("Catalog reference", &["json", "gb", "gbk", "gbff", "genbank", "embl", "emb"])
                                .pick_file().await;
                            Ok(selected.map(|file| file.path().to_path_buf()))
                        });
                        state.picker = Some(Mutex::new(pick));
                        ctx.request_repaint();
                    }
                });
                let ready_to_scan = ready && self.seq_id.is_some();
                if state.is_vendor_path() {
                    scan = ui.add_enabled(ready_to_scan, egui::Button::new("Scan cache snapshot")).clicked();
                } else {
                    list_records = ui.add_enabled(ready && !state.source_path.trim().is_empty(), egui::Button::new("List reference records")).clicked();
                    if let Some(inventory) = &state.local_records {
                        let before = state.record_number;
                        ui.add_enabled_ui(ready, |ui| {
                            egui::ComboBox::from_id_salt("local_annotation_record")
                                .selected_text(state.record_number.map_or_else(|| "Choose a record".into(), |number| format!("Record {number}")))
                                .show_ui(ui, |ui| {
                                    for record in &inventory.records {
                                        let name = record.name.as_deref().unwrap_or("(unnamed)");
                                        let accession = record.accession.as_deref().unwrap_or("no accession");
                                        ui.selectable_value(&mut state.record_number, Some(record.record_number),
                                            format!("{}: {name} | {accession} | {} bp | {} features", record.record_number, record.length_bp, record.feature_count));
                                    }
                                });
                        });
                        let changed = state.record_number != before;
                        if changed { state.clear_review(); }
                        scan = ui.add_enabled(ready_to_scan && state.record_number.is_some(), egui::Button::new("Scan selected record")).clicked();
                    }
                }
                if state.running.is_some() { ui.spinner(); }
                if state.applying.is_some() {
                    ui.spinner();
                    ui.label("Rechecking and preparing the batch. Close this window to discard a pending result.");
                }
                if let Some((_, report)) = &state.review {
                    ui.separator();
                    report.render(ui, ready, &mut state.selected, &state.proposal_colors);
                    let current_target = self.seq_id.as_deref() == Some(report.target_id());
                    ui.label(format!("Will add {} selected annotation(s). Existing annotations will not be replaced.", state.selected.len()));
                    apply = ui.add_enabled(ready && current_target && !state.selected.is_empty(), egui::Button::new("Add selected annotations")).clicked();
                }
                if !state.status.is_empty() { ui.label(&state.status); }
                if let Some(rows) = &state.applied_rows {
                    rows.render(ui);
                }
            });
        });
        if !open {
            self.vendor_annotation = VendorAnnotationUi::default();
            return;
        }
        if list_records {
            state.clear_source();
            let path = PathBuf::from(&state.source_path);
            state.start_scan(ctx, Weak::new(), move || {
                inspect_local_annotation_reference(&path)
                    .map(ScanOutcome::Records)
                    .map_err(|error| error.message)
            });
        } else if scan {
            state.clear_review();
            if let (Some(engine), Some(seq_id)) = (&self.engine, &self.seq_id) {
                let captured = engine
                    .try_read()
                    .ok()
                    .and_then(|guard| guard.state().sequences.get(seq_id).cloned());
                if let Some(dna) = captured {
                    let id = seq_id.clone();
                    let path = state.source_path.clone();
                    if state.is_vendor_path() {
                        state.start_scan(ctx, Arc::downgrade(engine), move || {
                            review_vendor_annotations(&id, &dna, std::path::Path::new(&path))
                                .map(AnnotationReview::Vendor)
                                .map(ScanOutcome::Reviewed)
                                .map_err(|error| error.message)
                        });
                    } else if let (Some(inventory), Some(number)) =
                        (&state.local_records, state.record_number)
                    {
                        let reference = LocalAnnotationReferenceRequest {
                            path,
                            expected_sha256: inventory.source_sha256.clone(),
                            record_number: Some(number),
                        };
                        state.start_scan(ctx, Arc::downgrade(engine), move || {
                            review_local_annotations(&id, &dna, &reference)
                                .map(AnnotationReview::Local)
                                .map(ScanOutcome::Reviewed)
                                .map_err(|error| error.message)
                        });
                    }
                } else {
                    state.status = "Active sequence is unavailable or the project is busy".into();
                }
            }
        } else if apply {
            self.launch_vendor_annotation_batch(&mut state, ctx);
        }
        self.vendor_annotation = state;
    }

    fn launch_vendor_annotation_batch(&self, state: &mut VendorAnnotationUi, ctx: &egui::Context) {
        let Some((original, review)) = &state.review else {
            return;
        };
        let Some(engine) = self.engine.as_ref().filter(|current| {
            original
                .upgrade()
                .is_some_and(|past| Arc::ptr_eq(&past, current))
        }) else {
            state.status = "Project changed; scan again before applying any proposal".into();
            return;
        };
        let Some(mut detached) = engine
            .try_read()
            .ok()
            .map(|engine| engine.fork_detached_execution())
        else {
            state.status = "Project is busy; try again".into();
            return;
        };
        let operation = review.apply_operation(
            state.source_path.clone(),
            state.selected.iter().copied().collect(),
        );
        let seq_id = review.target_id().to_string();
        let (send, receive) = mpsc::channel();
        let wake = ctx.clone();
        let viewport = ctx.viewport_id();
        match std::thread::Builder::new()
            .name("catalog-annotation-apply".into())
            // The shared engine dispatcher can exceed a default worker stack in debug builds.
            .stack_size(CATALOG_ANNOTATION_APPLY_STACK_SIZE)
            .spawn(move || {
                let outcome = detached
                    .engine_mut()
                    .apply(operation)
                    .map(|result| (detached, result))
                    .map_err(|error| error.message);
                let _ = send.send(outcome);
                wake.request_repaint_of(viewport);
            }) {
            Ok(_) => {
                state.status.clear();
                state.applying = Some(ApplyBatch {
                    engine: Arc::downgrade(engine),
                    seq_id,
                    started: Instant::now(),
                    results: Mutex::new(receive),
                });
            }
            Err(error) => state.status = format!("Could not start annotation batch: {error}"),
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{dna_sequence::DNAsequence, engine::ProjectState};
    use gb_io::seq::{Feature, Location, Seq};
    use std::{process::Command, time::Duration};

    #[test]
    fn catalog_annotation_apply_worker_adopts_one_undoable_batch() {
        // Cargo's stack override can mask a missing production worker stack size.
        if std::env::var_os("RUST_MIN_STACK").is_some() {
            let qualified = concat!(module_path!(), "::catalog_annotation_apply_worker_adopts_one_undoable_batch");
            let test = qualified.split_once("::").unwrap().1;
            let child = Command::new(std::env::current_exe().unwrap())
                .args(["--exact", test])
                .env_remove("RUST_MIN_STACK")
                .output()
                .expect("run catalog worker test with the default process environment");
            let stdout = String::from_utf8_lossy(&child.stdout);
            assert!(
                child.status.success() && stdout.contains("test result: ok. 1 passed;"),
                "catalog worker process exited {}\n{stdout}\n{}",
                child.status,
                String::from_utf8_lossy(&child.stderr),
            );
            return;
        }
        crate::test_support::run_heavy_test("catalog-annotation-fixture", exercise_apply_worker);
    }

    fn exercise_apply_worker() {
        const BASES: &str = "ATCGAAGTTCGTACATGTCCGCTATGCG";
        let temp = tempfile::tempdir().unwrap();
        let path = temp.path().join("synthetic annotations.gb");
        let mut reference = Seq::empty();
        reference.name = Some("SYNTHETIC".into());
        reference.seq = BASES.as_bytes().to_vec();
        for (start, end, label) in [
            (0, 14, "First marker"),
            (14, 28, "Second marker"),
            (5, 20, "Reference marker"),
        ] {
            reference.features.push(Feature {
                kind: "misc_feature".into(),
                location: Location::simple_range(start, end),
                qualifiers: vec![("label".into(), Some(label.into()))],
            });
        }
        std::fs::write(&path, crate::annotated_sequence_io::genbank_bytes(&reference).unwrap())
            .unwrap();
        let mut dna = DNAsequence::from_sequence(BASES).unwrap();
        let mut existing = reference.features[2].clone();
        existing.qualifiers = vec![("label".into(), Some("Existing project marker".into()))];
        dna.features_mut().push(existing);
        let source_path = path.to_str().unwrap().to_owned();
        let request = LocalAnnotationReferenceRequest {
            path: source_path.clone(),
            expected_sha256: inspect_local_annotation_reference(&path).unwrap().source_sha256,
            record_number: Some(1),
        };
        let review = review_local_annotations("target", &dna, &request).unwrap();
        assert_eq!(review.proposals.len(), 2);
        assert_eq!(review.existing_matches.len(), 1);

        let mut project = ProjectState::default();
        project.sequences.insert("target".into(), dna.clone());
        let engine = Arc::new(RwLock::new(GentleEngine::from_state(project)));
        let mut area = MainAreaDna::new(dna, Some("target".into()), Some(engine.clone()));
        let mut state = VendorAnnotationUi {
            source_path,
            review: Some((Arc::downgrade(&engine), AnnotationReview::Local(review))),
            selected: BTreeSet::from([0, 1]),
            ..Default::default()
        };
        let ctx = egui::Context::default();
        area.launch_vendor_annotation_batch(&mut state, &ctx);
        assert!(state.applying.is_some(), "{}", state.status);
        assert!(state.applied_rows.is_none());
        assert_eq!(engine.read().unwrap().undo_available(), 0);

        let deadline = Instant::now() + Duration::from_secs(30);
        while state.applying.is_some() && Instant::now() < deadline {
            state.poll_apply(&mut area, &ctx);
            if state.applying.is_some() {
                std::thread::sleep(Duration::from_millis(5));
            }
        }
        assert!(state.applying.is_none(), "catalog worker did not finish");
        assert!(state.review.is_none(), "batch not adopted: {}", state.status);
        let applied = state.applied_rows.as_ref().expect("committed batch receipt");
        assert_eq!(applied.added.len(), 2);
        assert!(applied.added[0].starts_with("First marker "));
        assert!(applied.added[1].starts_with("Second marker "));
        assert_eq!(applied.existing.len(), 1);
        assert!(applied.existing[0].starts_with("Existing project marker "));
        let mut engine = engine.write().unwrap();
        assert_eq!(engine.undo_available(), 1);
        assert_eq!(engine.state().sequences["target"].features().len(), 3);
        assert_eq!(area.dna.read().unwrap().features().len(), 3);
        engine.undo_last_operation().unwrap();
        assert_eq!(engine.state().sequences["target"].features().len(), 1);
        assert_eq!(engine.undo_available(), 0);
    }
}
