//! Read-only exact 5′-resection geometry preview.

use super::*;
use gentle_protocol::duplex_resection::{
    FivePrimeResectionPreviewReport, FivePrimeResectionPreviewRequest, ResectionEndpointModel,
};

#[derive(Clone)]
pub(super) struct DuplexResectionPreviewState {
    pub(super) open: bool,
    sequence_id: String,
    left_nt: String,
    right_nt: String,
    last_inputs: Option<(String, String, String, u64)>,
    report: Option<FivePrimeResectionPreviewReport>,
    status: String,
    error: Option<String>,
}

impl Default for DuplexResectionPreviewState {
    fn default() -> Self {
        Self {
            open: false,
            sequence_id: String::new(),
            left_nt: "20".into(),
            right_nt: "20".into(),
            last_inputs: None,
            report: None,
            status: String::new(),
            error: None,
        }
    }
}

impl DuplexResectionPreviewState {
    fn clear_result(&mut self) {
        self.last_inputs = None;
        self.report = None;
        self.status.clear();
        self.error = None;
    }

    fn invalidate_if_changed(&mut self, revision: Option<u64>) {
        if self
            .last_inputs
            .as_ref()
            .is_some_and(|(id, left, right, rev)| {
                id != &self.sequence_id
                    || left != &self.left_nt
                    || right != &self.right_nt
                    || Some(*rev) != revision
            })
        {
            self.clear_result();
        }
    }
}

impl GENtleApp {
    pub(super) fn open_duplex_resection_preview(&mut self) {
        let was_open = self.duplex_resection_preview.open;
        self.duplex_resection_preview.open = true;
        self.mark_window_open_or_focus(Self::duplex_resection_viewport_id(), was_open);
    }

    pub(super) fn render_duplex_resection_preview(&mut self, ctx: &egui::Context) {
        if !self.duplex_resection_preview.open {
            return;
        }
        let mut open = true;
        let viewport_id = Self::duplex_resection_viewport_id();
        let spec = self.hosted_window_spec_for_viewport(
            "5′-End Resection Preview",
            Self::hosted_duplex_resection_window_id(),
            viewport_id,
            Vec2::new(1220.0, 850.0),
            Vec2::new(760.0, 560.0),
        );
        crate::egui_compat::show_hosted_window(ctx, &spec, &mut open, |ui| {
            self.render_duplex_resection_preview_contents(ui);
        });
        self.clear_viewport_foreground_request_after_render(viewport_id);
        self.finalize_viewport_open_probe(viewport_id, "5′-End Resection Preview");
        self.duplex_resection_preview.open &= open;
    }

    fn render_duplex_resection_preview_contents(&mut self, ui: &mut Ui) {
        window_backdrop::paint_window_backdrop(
            ui,
            WindowBackdropKind::Sequence,
            &self.window_backdrops,
        );
        with_window_content_inset(ui, |ui| {
            if self.render_specialist_window_nav_with_close(
                ui,
                HelpTopic::DuplexResection,
                Some(("Close", "Close 5′-end resection preview")),
            ) {
                self.duplex_resection_preview.open = false;
            }
            ui.horizontal_wrapped(|ui| {
                ui.heading("5′-End Resection Preview");
                ui.label(egui::RichText::new("read-only · exact idealised geometry").small().strong());
            });
            ui.label("Choose one loaded linear blunt dsDNA sequence explicitly. The preview removes the requested number of nucleotides from each 5′ end and retains source coordinates.");
            ui.colored_label(
                egui::Color32::from_rgb(127, 75, 13),
                "A real exonuclease can produce heterogeneous endpoints. This view does not execute a reaction, create a product, or establish assembly success.",
            );
            ui.separator();
            self.render_duplex_resection_controls(ui);
            if let Some(error) = &self.duplex_resection_preview.error {
                ui.colored_label(egui::Color32::from_rgb(183, 28, 28), error);
            }
            if !self.duplex_resection_preview.status.is_empty() {
                ui.small(self.duplex_resection_preview.status.as_str());
            }
            if let Some(report) = self.duplex_resection_preview.report.clone() {
                ui.separator();
                self.render_duplex_resection_report(ui, &report);
            }
        });
    }

    fn render_duplex_resection_controls(&mut self, ui: &mut Ui) {
        let (choices, revision) = self
            .engine
            .read()
            .map(|engine| {
                let mut rows = engine
                    .state()
                    .sequences
                    .iter()
                    .map(|(id, sequence)| {
                        let name = sequence.name().as_deref().unwrap_or("unnamed");
                        (
                            id.clone(),
                            format!(
                                "{name} — {id} ({} bp, {})",
                                sequence.len(),
                                if sequence.is_circular() { "circular" } else { "linear" }
                            ),
                        )
                    })
                    .collect::<Vec<_>>();
                rows.sort_by(|left, right| left.1.cmp(&right.1));
                (rows, Some(engine.mutation_revision()))
            })
            .unwrap_or_default();
        let selected = choices
            .iter()
            .find(|(id, _)| id == &self.duplex_resection_preview.sequence_id)
            .map(|(_, label)| label.as_str())
            .unwrap_or("Choose a project sequence explicitly…");
        ui.horizontal_wrapped(|ui| {
            ui.label("Input sequence");
            egui::ComboBox::from_id_salt("duplex_resection_sequence")
                .selected_text(selected)
                .width(460.0)
                .show_ui(ui, |ui| {
                    ui.selectable_value(
                        &mut self.duplex_resection_preview.sequence_id,
                        String::new(),
                        "Choose a project sequence explicitly…",
                    );
                    for (id, label) in &choices {
                        ui.selectable_value(
                            &mut self.duplex_resection_preview.sequence_id,
                            id.clone(),
                            label,
                        );
                    }
                });
            ui.label("left 5′ removal");
            ui.add(
                egui::TextEdit::singleline(&mut self.duplex_resection_preview.left_nt)
                    .desired_width(65.0),
            );
            ui.label("nt");
            ui.label("right 5′ removal");
            ui.add(
                egui::TextEdit::singleline(&mut self.duplex_resection_preview.right_nt)
                    .desired_width(65.0),
            );
            ui.label("nt");
            self.duplex_resection_preview.invalidate_if_changed(revision);
            if ui
                .add_enabled(
                    !self.duplex_resection_preview.sequence_id.is_empty(),
                    egui::Button::new("Preview"),
                )
                .clicked()
            {
                self.run_duplex_resection_preview();
            }
            if ui.button("Clear").clicked() {
                self.duplex_resection_preview.clear_result();
            }
        });
        if self.duplex_resection_preview.sequence_id.is_empty() {
            ui.small(
                "No project sequence is selected automatically, even when only one is loaded.",
            );
        }
    }

    fn run_duplex_resection_preview(&mut self) {
        self.duplex_resection_preview.clear_result();
        let parse = |raw: &str, name: &str| {
            raw.trim()
                .parse::<usize>()
                .map_err(|_| format!("{name} must be a non-negative integer"))
        };
        let result = (|| {
            let mut engine = self
                .engine
                .write()
                .map_err(|_| "Could not lock project engine".to_string())?;
            let form = &mut self.duplex_resection_preview;
            form.last_inputs = Some((
                form.sequence_id.clone(),
                form.left_nt.clone(),
                form.right_nt.clone(),
                engine.mutation_revision(),
            ));
            let left = parse(&self.duplex_resection_preview.left_nt, "Left removal")?;
            let right = parse(&self.duplex_resection_preview.right_nt, "Right removal")?;
            let operation = Operation::PreviewFivePrimeResection {
                request: Box::new(FivePrimeResectionPreviewRequest {
                    seq_id: self.duplex_resection_preview.sequence_id.clone(),
                    left_5prime_resection_nt: left,
                    right_5prime_resection_nt: right,
                    endpoint_model: ResectionEndpointModel::ExactIdealised,
                }),
            };
            let result = engine.apply(operation).map_err(|error| error.to_string())?;
            result
                .five_prime_resection_preview
                .map(|report| *report)
                .ok_or_else(|| "Engine returned no resection preview report".to_string())
        })();
        match result {
            Ok(report) => {
                self.duplex_resection_preview.status = format!(
                    "Preview {} · paired core {} bp · report {}",
                    report.transformation.event_id,
                    report.paired_core_length_bp,
                    report.report_sha256
                );
                self.duplex_resection_preview.report = Some(report);
            }
            Err(error) => {
                self.duplex_resection_preview.report = None;
                self.duplex_resection_preview.error = Some(error);
            }
        }
    }

    fn render_duplex_resection_report(
        &mut self,
        ui: &mut Ui,
        report: &FivePrimeResectionPreviewReport,
    ) {
        match gentle_render::duplex_resection::render_five_prime_resection_preview_svg(report) {
            Ok(svg) => {
                ui.small("The SVG carries stable event, molecule-state, strand and segment identities. Colours and positions are presentation only; interactive navigation is a later shared design step.");
                egui::ScrollArea::both()
                    .id_salt("duplex_resection_preview_scroll")
                    .max_height(620.0)
                    .show(ui, |ui| {
                        ui.add(
                            egui::Image::from_bytes(
                                format!(
                                    "bytes://gentle-duplex-resection-{}.svg",
                                    report.report_sha256
                                ),
                                svg.clone().into_bytes(),
                            )
                            .fit_to_exact_size(egui::vec2(1120.0, 610.0)),
                        );
                    });
                ui.horizontal_wrapped(|ui| {
                    if ui.button("Copy SVG").clicked() {
                        ui.ctx().copy_text(svg.clone());
                    }
                    if ui.button("Copy report JSON").clicked()
                        && let Ok(json) = serde_json::to_string_pretty(report)
                    {
                        ui.ctx().copy_text(json);
                    }
                    ui.label(format!("Source sequence SHA-256: {}", report.source.sequence_sha256));
                });
            }
            Err(error) => {
                ui.colored_label(
                    egui::Color32::from_rgb(183, 28, 28),
                    format!("Could not render validated preview: {error}"),
                );
            }
        }
        ui.collapsing("Interpretation and boundaries", |ui| {
            ui.label(report.interpretation.as_str());
            for boundary in &report.non_claims {
                ui.label(format!("• {boundary}"));
            }
        });
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn gui_preview_requires_explicit_selection_and_does_not_change_project() {
        let mut app = GENtleApp::default();
        app.engine
            .write()
            .unwrap()
            .apply(Operation::CreateSequenceFromText {
                sequence_text: "AACCGGTTAA".into(),
                output_id: Some("fragment".into()),
                name: Some("fragment".into()),
                circular: false,
            })
            .unwrap();
        assert!(app.duplex_resection_preview.sequence_id.is_empty());
        let before = serde_json::to_value(app.engine.read().unwrap().state()).unwrap();
        app.duplex_resection_preview.sequence_id = "fragment".into();
        app.duplex_resection_preview.left_nt = "3".into();
        app.duplex_resection_preview.right_nt = "2".into();
        app.run_duplex_resection_preview();
        assert!(app.duplex_resection_preview.error.is_none());
        assert_eq!(
            app.duplex_resection_preview
                .report
                .as_ref()
                .unwrap()
                .paired_core_length_bp,
            5
        );
        assert_eq!(
            serde_json::to_value(app.engine.read().unwrap().state()).unwrap(),
            before
        );
    }

    #[test]
    fn gui_preview_drops_stale_report_and_copy_source_before_painting() {
        let mut app = GENtleApp::default();
        app.engine
            .write()
            .unwrap()
            .apply(Operation::CreateSequenceFromText {
                sequence_text: "AACCGGTTAA".into(),
                output_id: Some("fragment".into()),
                name: None,
                circular: false,
            })
            .unwrap();
        let ctx = egui::Context::default();
        let paint = |app: &mut GENtleApp| {
            ctx.run_ui(Default::default(), |ui| {
                app.render_duplex_resection_controls(ui)
            })
            .drop_without_applying_deltas();
        };
        for change in ["left", "right", "sequence", "project"] {
            app.duplex_resection_preview.sequence_id = "fragment".into();
            app.duplex_resection_preview.left_nt = "3".into();
            app.duplex_resection_preview.right_nt = "2".into();
            app.run_duplex_resection_preview();
            paint(&mut app);
            assert!(app.duplex_resection_preview.report.is_some());
            match change {
                "left" => app.duplex_resection_preview.left_nt.clear(),
                "right" => app.duplex_resection_preview.right_nt = "1".into(),
                "sequence" => app.duplex_resection_preview.sequence_id.clear(),
                _ => {
                    app.engine.write().unwrap().undo_last_operation().unwrap();
                }
            }
            paint(&mut app);
            assert!(app.duplex_resection_preview.report.is_none(), "{change}");
            assert!(app.duplex_resection_preview.status.is_empty());
        }
        app.duplex_resection_preview.left_nt.clear();
        app.run_duplex_resection_preview();
        assert!(app.duplex_resection_preview.error.is_some());
        app.duplex_resection_preview.left_nt = "2".into();
        paint(&mut app);
        assert!(app.duplex_resection_preview.error.is_none());
    }

    #[test]
    fn gui_report_paints_the_shared_svg_without_project_mutation() {
        let mut app = GENtleApp::default();
        app.engine
            .write()
            .unwrap()
            .apply(Operation::CreateSequenceFromText {
                sequence_text: "AACCGGTTAA".into(),
                output_id: Some("fragment".into()),
                name: Some("fragment".into()),
                circular: false,
            })
            .unwrap();
        app.duplex_resection_preview.sequence_id = "fragment".into();
        app.duplex_resection_preview.left_nt = "3".into();
        app.duplex_resection_preview.right_nt = "2".into();
        app.run_duplex_resection_preview();
        let report = app.duplex_resection_preview.report.clone().unwrap();
        let before = serde_json::to_value(app.engine.read().unwrap().state()).unwrap();
        let ctx = egui::Context::default();
        let mut output = ctx.run_ui(
            egui::RawInput {
                screen_rect: Some(egui::Rect::from_min_size(
                    egui::Pos2::ZERO,
                    egui::vec2(1220.0, 850.0),
                )),
                ..Default::default()
            },
            |ui| app.render_duplex_resection_report(ui, &report),
        );
        assert!(!output.shapes.is_empty());
        output.textures_delta.clear();
        assert_eq!(
            serde_json::to_value(app.engine.read().unwrap().state()).unwrap(),
            before
        );
    }
}
