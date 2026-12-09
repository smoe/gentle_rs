//! Renders the project operation journal and forwards Undo/Redo to the app.

use super::*;
use crate::egui_compat::{
    HostedWindowSpec, show_hosted_window, viewport_builder_for_hosted_window,
};
use std::sync::Weak;

#[derive(Clone, Debug, Default)]
pub(super) struct HistoryUiState {
    pub(super) show_panel: bool,
    native_event: Arc<Mutex<Option<NativeHistoryEvent>>>,
}

#[derive(Clone, Copy, Debug)]
enum HistoryTransition {
    Undo,
    Redo,
}

#[derive(Debug)]
enum NativeHistoryEvent {
    Close,
    Transition {
        transition: HistoryTransition,
        engine: Weak<RwLock<GentleEngine>>,
        revision: u64,
    },
}

type HistoryRows = Vec<(String, String, String)>;

fn render_history_contents(
    ui: &mut Ui,
    history: &EngineHistorySummary,
    rows: &HistoryRows,
) -> Option<HistoryTransition> {
    let mut transition = None;
    help_topics::button(ui, HelpTopic::History);
    crate::agent_help::render_agent_help_button(
        ui,
        "Operation History",
        "window.operation_history",
    );
    ui.separator();
    ui.label("Operation-level history with multi-level undo/redo");
    ui.horizontal(|ui| {
        if ui
            .add_enabled(
                history.undo_count > 0,
                egui::Button::new(match &history.next_undo {
                    Some(next) => format!("Undo {}", next.operation),
                    None => "Undo".to_string(),
                }),
            )
            .on_hover_text("Undo the most recent operation-level state transition")
            .clicked()
        {
            transition = Some(HistoryTransition::Undo);
        }
        if ui
            .add_enabled(
                history.redo_count > 0,
                egui::Button::new(match &history.next_redo {
                    Some(next) => format!("Redo {}", next.operation),
                    None => "Redo".to_string(),
                }),
            )
            .on_hover_text("Redo the most recently undone operation-level transition")
            .clicked()
        {
            transition = Some(HistoryTransition::Redo);
        }
        ui.small(format!(
            "undo available: {} | redo available: {} | limit: {}",
            history.undo_count, history.redo_count, history.history_limit
        ));
    });
    ui.small(format!(
        "journal rows: {} | history is session-local and not saved in project files",
        history.operation_log_count
    ));
    ui.separator();
    if rows.is_empty() {
        ui.small("No operations recorded yet.");
    } else {
        egui::ScrollArea::vertical()
            .id_salt(OPERATION_HISTORY_SCROLL_ID)
            .show(ui, |ui| {
                scroll_input_policy::apply_scrollarea_keyboard_navigation(
                    ui,
                    scroll_input_policy::DEFAULT_SCROLLAREA_KEYBOARD_STEP,
                );
                for (op_id, run_id, summary) in rows {
                    ui.monospace(format!("[{op_id}] run={run_id}"));
                    ui.small(summary);
                    ui.separator();
                }
            });
    }
    transition
}

impl GENtleApp {
    fn apply_history_transition(&mut self, transition: HistoryTransition) {
        match transition {
            HistoryTransition::Undo => self.undo_last_operation(),
            HistoryTransition::Redo => self.redo_last_operation(),
        };
    }

    pub(super) fn render_history_panel(&mut self, ctx: &egui::Context) {
        let event = self
            .history_ui
            .native_event
            .lock()
            .ok()
            .and_then(|mut slot| slot.take());
        if !self.history_ui.show_panel {
            return;
        }
        match event {
            Some(NativeHistoryEvent::Close) => {
                self.history_ui.show_panel = false;
                return;
            }
            Some(NativeHistoryEvent::Transition {
                transition,
                engine,
                revision,
            }) => {
                if Weak::ptr_eq(&engine, &Arc::downgrade(&self.engine))
                    && self
                        .engine
                        .read()
                        .is_ok_and(|engine| engine.execution_revision() == revision)
                {
                    self.apply_history_transition(transition);
                } else {
                    self.app_status =
                        "Operation History changed; review the current entries and try again"
                            .into();
                }
            }
            None => {}
        }

        let (history, rows, revision) = match self.engine.read() {
            Ok(engine) => {
                let rows = engine
                    .operation_log()
                    .iter()
                    .rev()
                    .take(120)
                    .map(|record| {
                        (
                            record.result.op_id.clone(),
                            record.run_id.clone(),
                            Self::summarize_operation(&record.op),
                        )
                    })
                    .collect();
                (
                    engine.history_summary(),
                    rows,
                    Some(engine.execution_revision()),
                )
            }
            Err(_) => {
                self.app_status = "Operation History unavailable: engine lock poisoned".into();
                (EngineHistorySummary::default(), Vec::new(), None)
            }
        };
        let viewport_id = Self::history_viewport_id();
        let spec = HostedWindowSpec::new(
            "Operation History",
            egui::Id::unique("Operation History"),
            Vec2::new(820.0, 520.0),
            Vec2::new(560.0, 320.0),
        )
        .foreground(self.viewport_foreground_requested(viewport_id));

        let mut open = true;
        let action = if ctx.embed_viewports() {
            let response = show_hosted_window(ctx, &spec, &mut open, |ui| {
                render_history_contents(ui, &history, &rows)
            });
            self.clear_viewport_foreground_request_after_render(viewport_id);
            response.and_then(|response| response.inner.flatten())
        } else if cfg!(target_os = "macos") {
            let native_event = self.history_ui.native_event.clone();
            let engine = Arc::downgrade(&self.engine);
            // Let the macOS history viewport paint independently of the root frame.
            ctx.show_viewport_deferred(
                viewport_id,
                viewport_builder_for_hosted_window(&spec),
                move |ui, _| {
                    if ui.input(|input| input.viewport().focused.unwrap_or(false)) {
                        report_active_viewport_from_ui(viewport_id);
                    }
                    let event = if Self::viewport_close_requested_or_shortcut(ui.ctx()) {
                        Some(NativeHistoryEvent::Close)
                    } else {
                        egui::CentralPanel::default()
                            .show(ui, |ui| render_history_contents(ui, &history, &rows))
                            .inner
                            .zip(revision)
                            .map(|(transition, revision)| NativeHistoryEvent::Transition {
                                transition,
                                engine: engine.clone(),
                                revision,
                            })
                    };
                    if let Some(event) = event
                        && let Ok(mut slot) = native_event.lock()
                    {
                        if slot.is_none() || matches!(event, NativeHistoryEvent::Close) {
                            *slot = Some(event);
                        }
                        ui.ctx().request_repaint_of(ViewportId::ROOT);
                    }
                },
            );
            ctx.request_repaint_of(viewport_id);
            return;
        } else {
            ctx.show_viewport_immediate(
                viewport_id,
                viewport_builder_for_hosted_window(&spec),
                |ui, class| {
                    self.note_viewport_focus_if_active(ui.ctx(), viewport_id);
                    if class == egui::ViewportClass::EmbeddedWindow {
                        show_hosted_window(ui, &spec, &mut open, |ui| {
                            render_history_contents(ui, &history, &rows)
                        })
                        .and_then(|response| response.inner.flatten())
                    } else {
                        let action = egui::CentralPanel::default()
                            .show(ui, |ui| render_history_contents(ui, &history, &rows))
                            .inner;
                        if Self::viewport_close_requested_or_shortcut(ui.ctx()) {
                            open = false;
                        }
                        action
                    }
                },
            )
        };
        self.history_ui.show_panel = open;
        if let Some(action) = action {
            self.apply_history_transition(action);
        }
    }
}

#[cfg(all(test, target_os = "macos"))]
mod tests {
    use super::*;

    #[test]
    fn macos_history_child_paints_journal_and_handles_native_close() {
        crate::test_support::run_heavy_test("macos-history-child", || {
            let mut app = GENtleApp::default();
            app.engine
                .write()
                .unwrap()
                .apply(Operation::CreateSequenceFromText {
                    sequence_text: "ACGT".into(),
                    output_id: Some("history-toy".into()),
                    name: None,
                    circular: false,
                })
                .unwrap();
            app.history_ui.show_panel = true;
            let ctx = egui::Context::default();
            ctx.set_embed_viewports(false);
            let mut root = ctx.run_ui(egui::RawInput::default(), |ui| {
                app.render_history_panel(ui.ctx())
            });
            root.textures_delta.clear();
            let id = GENtleApp::history_viewport_id();
            let viewport = &root.viewport_output[&id];
            assert!(matches!(viewport.class, egui::ViewportClass::Deferred));
            let paint = viewport.viewport_ui_cb.as_ref().unwrap();
            let mut input = egui::RawInput {
                viewport_id: id,
                screen_rect: Some(egui::Rect::from_min_size(
                    egui::Pos2::ZERO,
                    egui::vec2(820.0, 520.0),
                )),
                ..Default::default()
            };
            input.viewports.insert(
                id,
                egui::ViewportInfo {
                    parent: Some(ViewportId::ROOT),
                    ..Default::default()
                },
            );
            let mut child = ctx.run_ui(input.clone(), |ui| paint(ui));
            child.textures_delta.clear();
            let text: Vec<_> = child
                .shapes
                .iter()
                .filter_map(|shape| match &shape.shape {
                    egui::Shape::Text(text) => Some(text.galley.text()),
                    _ => None,
                })
                .collect();
            assert!(
                text.iter().any(|text| text.contains("undo available: 1")),
                "{text:?}"
            );
            assert!(
                text.iter().any(|text| text.contains("journal rows: 1")),
                "{text:?}"
            );
            assert!(
                text.iter().any(|text| text.contains("history-toy")),
                "{text:?}"
            );

            input
                .viewports
                .get_mut(&id)
                .unwrap()
                .events
                .push(egui::ViewportEvent::Close);
            ctx.run_ui(input, |ui| paint(ui)).textures_delta.clear();
            ctx.run_ui(egui::RawInput::default(), |ui| {
                app.render_history_panel(ui.ctx())
            })
            .textures_delta
            .clear();
            assert!(!app.history_ui.show_panel);
            assert_eq!(app.engine.read().unwrap().undo_available(), 1);
        });
    }
}
