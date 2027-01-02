//! Search and navigate records in the loaded project without editing them.

use super::{GENtleApp, egui};
use crate::egui_compat;
use egui::{Context, Id, Ui, Vec2, ViewportClass, ViewportId};
use gentle_protocol::project_search::{
    ProjectSearchKind, ProjectSearchRequest, ProjectSearchResponse, ProjectSearchTarget,
};
use std::sync::mpsc::{self, Receiver, TryRecvError};

#[derive(Default)]
pub(super) struct ProjectSearchUi {
    pub(super) open: bool,
    project_id: Option<u64>,
    focus_input: bool,
    query: String,
    kind: Option<ProjectSearchKind>,
    results: Option<ProjectSearchResponse>,
    detail: Option<ProjectSearchResponse>,
    error: Option<String>,
    worker: Option<Receiver<Result<ProjectSearchResponse, String>>>,
    result_revision: u64,
}

enum Action {
    Request(ProjectSearchRequest),
    Open(ProjectSearchTarget),
}

const KINDS: [ProjectSearchKind; 4] = [
    ProjectSearchKind::Sequence,
    ProjectSearchKind::Feature,
    ProjectSearchKind::Primer,
    ProjectSearchKind::Report,
];

fn kind_name(kind: ProjectSearchKind) -> &'static str {
    match kind {
        ProjectSearchKind::Sequence => "Sequence",
        ProjectSearchKind::Feature => "Feature",
        ProjectSearchKind::Primer => "Primer",
        ProjectSearchKind::Report => "Report",
    }
}

impl ProjectSearchUi {
    fn poll(&mut self) {
        let Some(worker) = &self.worker else { return };
        let result = match worker.try_recv() {
            Ok(result) => result,
            Err(TryRecvError::Empty) => return,
            Err(TryRecvError::Disconnected) => Err("The search worker did not finish.".into()),
        };
        self.worker = None;
        match result {
            Ok(result @ ProjectSearchResponse::Search { .. }) => {
                self.results = Some(result);
                self.detail = None;
                self.result_revision = self.result_revision.wrapping_add(1);
            }
            Ok(result @ ProjectSearchResponse::Inspect { .. }) => self.detail = Some(result),
            Err(error) => self.error = Some(error),
        }
    }

    fn render(&mut self, ui: &mut Ui) -> Option<Action> {
        super::help_topics::button(ui, super::HelpTopic::ProjectSearch);
        let busy = self.worker.is_some();
        let search = ui
            .horizontal(|ui| {
                let input = ui.add(
                    egui::TextEdit::singleline(&mut self.query)
                        .hint_text("Name, ID, annotation or primer sequence")
                        .char_limit(256)
                        .desired_width(320.0),
                );
                if self.focus_input {
                    input.request_focus();
                    self.focus_input = false;
                }
                egui::ComboBox::from_id_salt("project_search_kind")
                    .selected_text(self.kind.map_or("All types", kind_name))
                    .show_ui(ui, |ui| {
                        ui.selectable_value(&mut self.kind, None, "All types");
                        for kind in KINDS {
                            ui.selectable_value(&mut self.kind, Some(kind), kind_name(kind));
                        }
                    });
                let ready = !busy && !self.query.trim().is_empty();
                let enter =
                    input.lost_focus() && ui.input(|input| input.key_pressed(egui::Key::Enter));
                let clicked = ui.add_enabled(ready, egui::Button::new("Search")).clicked();
                ready && (clicked || enter)
            })
            .inner;
        if search {
            return Some(Action::Request(ProjectSearchRequest::Search {
                query: self.query.clone(),
                kind: self.kind,
            }));
        }
        if busy {
            ui.horizontal(|ui| {
                ui.spinner();
                ui.label("Reading the loaded project...");
            });
        }
        if let Some(error) = &self.error {
            ui.colored_label(ui.visuals().error_fg_color, error);
        }
        ui.separator();

        if let Some(ProjectSearchResponse::Inspect { detail }) = &self.detail {
            if ui.button("Back to results").clicked() {
                self.detail = None;
                self.error = None;
                return None;
            }
            ui.heading(&detail.title);
            ui.label(&detail.source);
            if let ProjectSearchTarget::ReportPrimer { report, .. } = &detail.target
                && ui
                    .add_enabled(!busy, egui::Button::new("Open source report"))
                    .clicked()
            {
                return Some(Action::Request(ProjectSearchRequest::Inspect {
                    target: ProjectSearchTarget::Report {
                        report: report.clone(),
                    },
                }));
            }
            if detail.truncated {
                ui.label("Excerpt only: this stored record exceeds the 32 KiB preview limit.");
            }
            egui::ScrollArea::both()
                .id_salt("project_search_detail")
                .show(ui, |ui| {
                    ui.add(
                        egui::Label::new(egui::RichText::new(&detail.preview).monospace())
                            .selectable(true)
                            .wrap_mode(egui::TextWrapMode::Extend),
                    );
                });
            return None;
        }

        let Some(ProjectSearchResponse::Search {
            query,
            total_matches,
            hits,
        }) = &self.results
        else {
            ui.label("Search loaded records only. No folders or external files are read.");
            return None;
        };
        ui.label(format!(
            "{} of {total_matches} results for \"{query}\"",
            hits.len()
        ));
        ui.small("Each result shows its type, title and project source.");
        let mut action = None;
        let button_height = ui.spacing().interact_size.y;
        let source_height = ui.text_style_height(&egui::TextStyle::Small);
        let row_height = button_height + ui.spacing().item_spacing.y + source_height;
        egui::ScrollArea::vertical()
            .id_salt(("project_search_hits", self.result_revision))
            .show_rows(ui, row_height, hits.len(), |ui, range| {
                for index in range {
                    let hit = &hits[index];
                    let explanation = format!(
                        "{}: {}\n{}",
                        hit.matched_field, hit.matched_value, hit.source
                    );
                    ui.add_enabled_ui(!busy, |ui| {
                        let label = format!("{}: {}", kind_name(hit.kind), hit.title);
                        let button =
                            egui::Button::new(label).wrap_mode(egui::TextWrapMode::Truncate);
                        if ui
                            .add_sized([ui.available_width(), button_height], button)
                            .on_hover_text(explanation)
                            .clicked()
                        {
                            action = Some(Action::Open(hit.target.clone()));
                        }
                        ui.add(
                            egui::Label::new(egui::RichText::new(&hit.source).small())
                                .wrap_mode(egui::TextWrapMode::Truncate),
                        )
                        .on_hover_text(&hit.source);
                    });
                }
            });
        action
    }
}

impl GENtleApp {
    pub(super) fn open_project_search(&mut self) {
        self.project_search_ui.open = true;
        self.project_search_ui.focus_input = true;
        self.queue_focus_viewport(Self::project_search_viewport_id());
    }

    pub(super) fn project_search_viewport_id() -> ViewportId {
        ViewportId::from_hash_of("GENtle Project Search")
    }

    fn start_project_search(&mut self, ctx: &Context, request: ProjectSearchRequest) {
        let (sender, receiver) = mpsc::channel();
        let engine = self.engine.clone();
        let ctx = ctx.clone();
        let expected_project = self.project_search_ui.project_id;
        self.project_search_ui.error = None;
        let worker = std::thread::Builder::new()
            .name("gentle-project-search".into())
            .spawn(move || {
                // Borrow the project once. No detached copy, operation journal, save or external I/O.
                let result = engine
                    .read()
                    .map_err(|_| "Could not read the loaded project.".to_string())
                    .and_then(|engine| {
                        if Some(engine.instance_id()) != expected_project {
                            return Err("The loaded project has changed.".into());
                        }
                        engine
                            .project_search(request)
                            .map(|result| result.response)
                            .map_err(|error| error.message)
                    });
                let _ = sender.send(result);
                ctx.request_repaint_of(ViewportId::ROOT);
                ctx.request_repaint_of(Self::project_search_viewport_id());
            });
        match worker {
            Ok(_) => self.project_search_ui.worker = Some(receiver),
            Err(error) => self.project_search_ui.error = Some(error.to_string()),
        }
    }

    fn open_project_search_target(&mut self, ctx: &Context, target: ProjectSearchTarget) {
        match target {
            ProjectSearchTarget::Sequence { ref seq_id } => {
                let needs_inspector = self.engine.read().ok().is_none_or(|engine| {
                    !engine.state().sequences.contains_key(seq_id)
                        || engine.sequence_kind(seq_id) == Some("protein")
                });
                if needs_inspector {
                    self.start_project_search(ctx, ProjectSearchRequest::Inspect { target });
                } else {
                    self.open_sequence_window(seq_id);
                }
            }
            ProjectSearchTarget::Feature {
                ref seq_id,
                feature_index,
                ref feature_sha256,
            } => {
                if self.dna_window_protein_refusal(seq_id).is_some() {
                    self.start_project_search(ctx, ProjectSearchRequest::Inspect { target });
                    return;
                }
                self.open_sequence_window(seq_id);
                if let Some(viewport) = self.find_open_sequence_viewport_id(seq_id) {
                    if let Some(window) = self.windows.get(&viewport)
                        && let Ok(mut window) = window.write()
                    {
                        window.focus_project_search_feature(feature_index, feature_sha256.clone());
                    }
                } else if let Some(window) = self.find_pending_sequence_window_mut(seq_id) {
                    window.focus_project_search_feature(feature_index, feature_sha256.clone());
                } else {
                    self.start_project_search(ctx, ProjectSearchRequest::Inspect { target });
                }
            }
            _ => self.start_project_search(ctx, ProjectSearchRequest::Inspect { target }),
        }
    }

    pub(super) fn render_project_search(&mut self, ctx: &Context) {
        if !self.project_search_ui.open {
            return;
        }
        let project_id = self.engine.read().ok().map(|engine| engine.instance_id());
        if self.project_search_ui.project_id != project_id {
            self.project_search_ui = ProjectSearchUi {
                open: true,
                project_id,
                focus_input: true,
                ..Default::default()
            };
        }
        self.project_search_ui.poll();
        let viewport = Self::project_search_viewport_id();
        let title = self.tr("menu.edit.project_search");
        let title = title.trim_end_matches('.');
        let spec = self.hosted_window_spec_for_viewport(
            title,
            Id::unique("project_search"),
            viewport,
            Vec2::new(740.0, 500.0),
            Vec2::new(480.0, 300.0),
        );
        let mut open = true;
        let mut action = None;
        if ctx.embed_viewports() {
            egui_compat::show_hosted_window(ctx, &spec, &mut open, |ui| {
                action = self.project_search_ui.render(ui)
            });
            self.clear_viewport_foreground_request_after_render(viewport);
        } else {
            ctx.show_viewport_immediate(
                viewport,
                egui_compat::viewport_builder_for_hosted_window(&spec),
                |ctx, class| {
                    self.note_viewport_focus_if_active(ctx, viewport);
                    if class == ViewportClass::EmbeddedWindow {
                        egui_compat::show_hosted_window(ctx, &spec, &mut open, |ui| {
                            action = self.project_search_ui.render(ui)
                        });
                    } else {
                        egui_compat::show_central_panel(
                            &mut *ctx,
                            egui::CentralPanel::default(),
                            |ui| {
                                action = self.project_search_ui.render(ui);
                            },
                        );
                        if Self::viewport_close_requested_or_shortcut(ctx) {
                            open = false;
                        }
                    }
                },
            );
        }
        if !open {
            self.project_search_ui.open = false;
            self.project_search_ui.worker = None;
        } else {
            match action {
                Some(Action::Request(request)) => self.start_project_search(ctx, request),
                Some(Action::Open(target)) => self.open_project_search_target(ctx, target),
                None => {}
            }
        }
    }
}
