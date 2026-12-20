//! Native specialist for QuikChange-style single-base plasmid mutagenesis.

use super::*;
use crate::engine::{
    MethylationApplicability, Operation, SiteDirectedMutagenesisConstraints,
    SiteDirectedMutagenesisReport,
};

#[derive(Clone, Debug)]
pub(super) struct SiteDirectedMutagenesisUiState {
    pub(super) open: bool,
    template_seq_id: String,
    position_1based: String,
    reference_base: Option<char>,
    desired_base: char,
    constraints: SiteDirectedMutagenesisConstraints,
    diagnostic_enzymes: String,
    output_id: String,
    preview: Option<SiteDirectedMutagenesisReport>,
    preview_signature: Option<String>,
    status: String,
    applied_signature: Option<String>,
    return_viewport: Option<ViewportId>,
}

fn capture_mutagenesis(
    _response: &egui::Response,
    _id: &str,
    _subject: Option<&str>,
    _kind: &str,
    _selected: bool,
    _outcome: Option<&str>,
) {
    #[cfg(feature = "gui-test-support")]
    {
        let kind = match _kind {
            "text" => crate::gui_test_support::GuiTestWidgetKind::TextInput,
            "radio" => crate::gui_test_support::GuiTestWidgetKind::Checkbox,
            "status" => crate::gui_test_support::GuiTestWidgetKind::Status,
            _ => crate::gui_test_support::GuiTestWidgetKind::Button,
        };
        crate::gui_test_support::register_response_with_outcome(
            _response,
            _id,
            "window.site_directed_mutagenesis",
            _subject,
            kind,
            _selected,
            _outcome,
        );
    }
}

impl Default for SiteDirectedMutagenesisUiState {
    fn default() -> Self {
        Self {
            open: false,
            template_seq_id: String::new(),
            position_1based: String::new(),
            reference_base: None,
            desired_base: 'A',
            constraints: SiteDirectedMutagenesisConstraints::default(),
            diagnostic_enzymes: String::new(),
            output_id: String::new(),
            preview: None,
            preview_signature: None,
            status: String::new(),
            applied_signature: None,
            return_viewport: None,
        }
    }
}

impl SiteDirectedMutagenesisUiState {
    fn diagnostic_names(&self) -> Vec<String> {
        self.diagnostic_enzymes
            .split([',', ';', '\n'])
            .map(str::trim)
            .filter(|value| !value.is_empty())
            .map(str::to_string)
            .collect()
    }

    fn position_0based(&self, sequence_len: usize) -> Result<usize, String> {
        let position = self
            .position_1based
            .trim()
            .parse::<usize>()
            .map_err(|_| "Enter a whole-number position using the displayed 1-based forward-sequence coordinate".to_string())?;
        if position == 0 || position > sequence_len {
            return Err(format!(
                "Position must be between 1 and {sequence_len}; position 1 is engine coordinate 0 at the circular origin"
            ));
        }
        Ok(position - 1)
    }

    fn signature(&self) -> String {
        format!(
            "{}|{}|{}|{}|{}|{}|{}|{}|{}|{}|{}",
            self.template_seq_id,
            self.position_1based.trim(),
            self.desired_base,
            self.constraints.min_primer_length_bp,
            self.constraints.max_primer_length_bp,
            self.constraints.target_tm_c,
            self.constraints.min_gc_fraction,
            self.constraints.max_gc_fraction,
            self.constraints.candidate_limit,
            self.diagnostic_enzymes,
            self.output_id
        )
    }

    fn invalidate_if_edited(&mut self, before: &str) {
        if self.signature() != before {
            self.preview = None;
            self.preview_signature = None;
            self.applied_signature = None;
            self.status =
                "Inputs changed; run Preview again before creating a derived sequence.".into();
        }
    }
}

impl GENtleApp {
    pub(super) fn site_directed_mutagenesis_viewport_id() -> ViewportId {
        ViewportId::from_hash_of("GENtle QuikChange-style Mutagenesis Viewport")
    }

    pub(super) fn open_site_directed_mutagenesis_dialog(&mut self) {
        if self.site_directed_mutagenesis_ui.open {
            self.mark_window_open_or_focus(Self::site_directed_mutagenesis_viewport_id(), true);
            return;
        }
        let Ok((seq_id, selection)) = self.selected_sequence_context(true) else {
            self.app_status = "Cannot open QuikChange-style plasmid mutagenesis: focus a circular DNA sequence and select one base".into();
            return;
        };
        let Ok(engine) = self.engine.read() else {
            self.app_status = "Cannot open mutagenesis specialist while the project is busy".into();
            return;
        };
        let Some(dna) = engine.state().sequences.get(&seq_id) else {
            self.app_status =
                format!("Cannot open mutagenesis specialist: sequence '{seq_id}' was not found");
            return;
        };
        if !dna.is_circular() {
            self.app_status =
                "QuikChange-style whole-plasmid mutagenesis requires a circular DNA construct"
                    .into();
            return;
        }
        let selected_base = selection.and_then(|(start, end)| (end == start + 1).then_some(start));
        let sequence = dna.get_forward_string().to_ascii_uppercase();
        drop(engine);
        let return_viewport = self
            .find_open_sequence_viewport_id(&seq_id)
            .unwrap_or(ViewportId::ROOT);

        if self.site_directed_mutagenesis_ui.template_seq_id == seq_id
            && !self
                .site_directed_mutagenesis_ui
                .position_1based
                .trim()
                .is_empty()
        {
            self.site_directed_mutagenesis_ui.open = true;
            self.site_directed_mutagenesis_ui.return_viewport = Some(return_viewport);
            self.mark_window_open_or_focus(Self::site_directed_mutagenesis_viewport_id(), false);
            return;
        }

        let ui_state = &mut self.site_directed_mutagenesis_ui;
        ui_state.template_seq_id = seq_id.clone();
        ui_state.open = true;
        ui_state.return_viewport = Some(return_viewport);
        ui_state.preview = None;
        ui_state.preview_signature = None;
        ui_state.applied_signature = None;
        if let Some(position) = selected_base.filter(|position| *position < sequence.len()) {
            ui_state.position_1based = (position + 1).to_string();
            ui_state.reference_base = sequence.as_bytes().get(position).map(|base| *base as char);
            ui_state.desired_base = ['A', 'C', 'G', 'T']
                .into_iter()
                .find(|base| Some(*base) != ui_state.reference_base)
                .unwrap_or('A');
            ui_state.status = format!(
                "Selected forward-sequence coordinate {} (engine coordinate {position}); choose the desired forward-sequence base.",
                position + 1
            );
        } else {
            ui_state.position_1based.clear();
            ui_state.reference_base = None;
            ui_state.status = "No single-base selection was available. Enter an explicit 1-based coordinate on the stored forward sequence; reverse-complement display does not reinterpret coordinates or alleles.".into();
        }
        ui_state.output_id = format!("{seq_id}_corrected");
        self.mark_window_open_or_focus(Self::site_directed_mutagenesis_viewport_id(), false);
    }

    fn mutagenesis_preview(&mut self) {
        let state = &self.site_directed_mutagenesis_ui;
        let Ok(engine) = self.engine.read() else {
            self.site_directed_mutagenesis_ui.status =
                "Project is busy; preview was not run".into();
            return;
        };
        let Some(dna) = engine.state().sequences.get(&state.template_seq_id) else {
            drop(engine);
            self.site_directed_mutagenesis_ui.status = "Template no longer exists".into();
            return;
        };
        let position = match state.position_0based(dna.len()) {
            Ok(value) => value,
            Err(error) => {
                drop(engine);
                self.site_directed_mutagenesis_ui.status = error;
                return;
            }
        };
        let diagnostics = state.diagnostic_names();
        let result = engine.preview_quikchange_style_plasmid_mutagenesis(
            &state.template_seq_id,
            position,
            state.desired_base,
            &state.constraints,
            &diagnostics,
        );
        drop(engine);
        match result {
            Ok((report, _)) => {
                let signature = self.site_directed_mutagenesis_ui.signature();
                let state = &mut self.site_directed_mutagenesis_ui;
                state.reference_base = Some(report.reference_base);
                state.preview = Some(report);
                state.preview_signature = Some(signature);
                state.status = "Read-only preview ready; project data, dirty state, journal and undo history were not changed.".into();
            }
            Err(error) => {
                self.site_directed_mutagenesis_ui.preview = None;
                self.site_directed_mutagenesis_ui.preview_signature = None;
                self.site_directed_mutagenesis_ui.status = error.message;
            }
        }
    }

    fn apply_mutagenesis_design(&mut self) {
        let signature = self.site_directed_mutagenesis_ui.signature();
        if self
            .site_directed_mutagenesis_ui
            .preview_signature
            .as_deref()
            != Some(&signature)
        {
            self.site_directed_mutagenesis_ui.status =
                "Run a current read-only preview before creating a derived sequence.".into();
            return;
        }
        if self
            .site_directed_mutagenesis_ui
            .applied_signature
            .as_deref()
            == Some(&signature)
        {
            self.site_directed_mutagenesis_ui.status = "This preview was already submitted; change inputs or undo before creating another design.".into();
            return;
        }
        let state = &self.site_directed_mutagenesis_ui;
        let sequence_len = self.engine.read().ok().and_then(|engine| {
            engine
                .state()
                .sequences
                .get(&state.template_seq_id)
                .map(|dna| dna.len())
        });
        let Some(sequence_len) = sequence_len else {
            self.site_directed_mutagenesis_ui.status = "Template no longer exists".into();
            return;
        };
        let Ok(position_0based) = state.position_0based(sequence_len) else {
            self.site_directed_mutagenesis_ui.status = "Position is no longer valid".into();
            return;
        };
        let op = Operation::QuikChangeStylePlasmidMutagenesis {
            template: state.template_seq_id.clone(),
            position_0based,
            desired_base: state.desired_base,
            constraints: state.constraints.clone(),
            diagnostic_enzyme_names: state.diagnostic_names(),
            output_id: Some(state.output_id.trim().to_string()).filter(|value| !value.is_empty()),
        };
        let result = self
            .engine
            .write()
            .ok()
            .and_then(|mut engine| engine.apply(op).ok());
        match result {
            Some(result) => {
                let output = result.created_seq_ids.first().cloned().unwrap_or_default();
                self.site_directed_mutagenesis_ui.preview =
                    result.site_directed_mutagenesis.map(|report| *report);
                self.site_directed_mutagenesis_ui.applied_signature = Some(signature);
                self.site_directed_mutagenesis_ui.status = format!(
                    "Created derived sequence-equivalent design '{output}'. Parent data were preserved; normal From/To lineage and one undo checkpoint were added."
                );
                self.refresh_root_engine_summary_cache();
            }
            None => {
                self.site_directed_mutagenesis_ui.status =
                    "Could not create the derived sequence; project state was left unchanged."
                        .into();
            }
        }
    }

    fn render_mutagenesis_report(ui: &mut Ui, report: &SiteDirectedMutagenesisReport) {
        ui.heading("Read-only prediction");
        ui.label(format!(
            "Substitution: position {} (forward sequence; engine coordinate {}) {}>{}",
            report.position_0based + 1,
            report.position_0based,
            report.reference_base,
            report.desired_base
        ));
        ui.strong(format!(
            "Predicted PCR product: {}",
            report.predicted_pcr_product_form
        ));
        ui.small("A materialized output is a sequence-equivalent design, not proof of an isolated or covalently closed plasmid.");

        ui.collapsing("Candidate overlapping primer pairs (5′→3′)", |ui| {
            for candidate in &report.candidates {
                ui.group(|ui| {
                    ui.strong(format!("Rank {} · score {:.2}", candidate.rank, candidate.score));
                    ui.monospace(format!("Forward  5′-{}-3′", candidate.forward_sequence_5_to_3));
                    ui.monospace(format!("Reverse  5′-{}-3′", candidate.reverse_sequence_5_to_3));
                    ui.label(format!("Length {} bp · mutation offset {} (0-based within primer) · Tm {:.2} °C · GC {:.1}%", candidate.length_bp, candidate.mutation_offset_0based, candidate.tm_c, candidate.gc_fraction * 100.0));
                    for warning in &candidate.warnings { ui.colored_label(egui::Color32::YELLOW, format!("Warning: {warning}")); }
                });
            }
        });

        ui.collapsing("CDS consequences", |ui| {
            if report.cds_consequences.is_empty() && report.unresolved_cds_features.is_empty() {
                ui.label("No overlapping CDS consequence was reported.");
            }
            for row in &report.cds_consequences {
                let display = match row.consequence.as_str() {
                    "stop_gained" => "nonsense (stop gained)",
                    "stop_lost" => "stop lost",
                    other => other,
                };
                ui.label(format!(
                    "{} · {} strand · codon {}: {}→{}, {}→{} · {display}",
                    row.feature_label,
                    row.strand,
                    row.codon_number_1based,
                    row.reference_codon,
                    row.alternate_codon,
                    row.reference_amino_acid,
                    row.alternate_amino_acid
                ));
            }
            for label in &report.unresolved_cds_features {
                ui.colored_label(
                    egui::Color32::YELLOW,
                    format!("Unresolved overlapping CDS: {label}"),
                );
            }
        });

        ui.group(|ui| {
            ui.heading("DpnI parental-template-removal protocol step");
            let applicability = match report
                .dpni_parent_template_removal
                .methylation_applicability
            {
                MethylationApplicability::Applicable => "applicable",
                MethylationApplicability::NotApplicable => "not applicable",
                MethylationApplicability::Unknown => "unknown (default)",
            };
            ui.strong(format!(
                "Methylation-dependent applicability: {applicability}"
            ));
            ui.label(&report.dpni_parent_template_removal.applicability_basis);
            ui.label(&report.dpni_parent_template_removal.target);
            ui.small(&report.dpni_parent_template_removal.limitation);
        });

        ui.collapsing("Optional diagnostic restriction screening", |ui| {
            if report.diagnostic_restriction_changes.is_empty() { ui.label("No site-count change was reported for the selected diagnostic enzymes."); }
            for change in &report.diagnostic_restriction_changes {
                ui.label(format!("{} ({}): parent {} site(s) → predicted corrected design {} site(s)", change.enzyme, change.recognition_sequence, change.parent_site_count, change.corrected_site_count));
                ui.small(&change.interpretation);
            }
            ui.strong("A diagnostic screen neither performs nor proves the correction. DpnI is not a diagnostic-screen enzyme here.");
        });

        ui.group(|ui| {
            ui.heading("Sequencing verification required");
            ui.strong(&report.sequencing_verification.statement);
        });
        for warning in &report.warnings {
            ui.colored_label(egui::Color32::YELLOW, format!("Warning: {warning}"));
        }
        ui.collapsing("Scientific nonclaims", |ui| {
            for item in &report.nonclaims {
                ui.label(format!("• {item}"));
            }
        });
    }

    fn render_site_directed_mutagenesis_contents(&mut self, ui: &mut Ui) {
        #[cfg(feature = "gui-test-support")]
        let subject_scope = crate::gui_test_support::pseudonymous_subject_scope(&[self
            .site_directed_mutagenesis_ui
            .template_seq_id
            .as_str()]);
        #[cfg(not(feature = "gui-test-support"))]
        let subject_scope = String::new();
        #[cfg(feature = "gui-test-support")]
        crate::gui_test_support::register_rect(
            ui.ctx().clone(),
            "window.site_directed_mutagenesis",
            "window.site_directed_mutagenesis",
            Some(&subject_scope),
            crate::gui_test_support::GuiTestWidgetKind::Window,
            ui.max_rect(),
            true,
            true,
            true,
            Some(if self.site_directed_mutagenesis_ui.preview.is_some() {
                "ready"
            } else {
                "draft"
            }),
        );
        ui.horizontal_wrapped(|ui| {
            ui.heading("QuikChange-style plasmid SNP mutagenesis");
            if ui.button("Close").clicked() {
                self.site_directed_mutagenesis_ui.open = false;
            }
        });
        ui.label("Correct one nucleotide in a circular plasmid/construct with complementary overlapping primers. This is in-silico construct design, not genomic correction in cells.");
        ui.small("Coordinates and alleles always refer to the stored forward sequence. Position 1 is engine coordinate 0 at the circular origin. Showing a reverse-complement strand does not reinterpret either value.");
        ui.separator();

        let before = self.site_directed_mutagenesis_ui.signature();
        let state = &mut self.site_directed_mutagenesis_ui;
        ui.label(format!(
            "Template: {} (circular DNA)",
            state.template_seq_id
        ));
        ui.horizontal_wrapped(|ui| {
            ui.label("Position (1-based, forward sequence)");
            let position =
                ui.add(egui::TextEdit::singleline(&mut state.position_1based).desired_width(90.0));
            capture_mutagenesis(
                &position,
                "mutagenesis.position_1based",
                Some(&subject_scope),
                "text",
                false,
                None,
            );
            ui.label(format!(
                "Reference: {}",
                state
                    .reference_base
                    .map(|base| base.to_string())
                    .unwrap_or_else(|| "preview to resolve".into())
            ));
            ui.label("Desired forward-sequence base");
            for base in ['A', 'C', 'G', 'T'] {
                let response = ui.radio_value(&mut state.desired_base, base, base.to_string());
                let id = format!("mutagenesis.desired_base.{}", base.to_ascii_lowercase());
                capture_mutagenesis(
                    &response,
                    &id,
                    Some(&subject_scope),
                    "radio",
                    state.desired_base == base,
                    None,
                );
            }
        });
        ui.collapsing("Engine-owned primer constraints", |ui| {
            ui.horizontal_wrapped(|ui| {
                ui.label("Length min/max (bp)");
                ui.add(egui::DragValue::new(&mut state.constraints.min_primer_length_bp).range(3..=10_000));
                ui.add(egui::DragValue::new(&mut state.constraints.max_primer_length_bp).range(3..=10_000));
                ui.label("Target Tm (°C)");
                ui.add(egui::DragValue::new(&mut state.constraints.target_tm_c).speed(0.1));
            });
            ui.horizontal_wrapped(|ui| {
                ui.label("GC fraction min/max");
                ui.add(egui::DragValue::new(&mut state.constraints.min_gc_fraction).range(0.0..=1.0).speed(0.01));
                ui.add(egui::DragValue::new(&mut state.constraints.max_gc_fraction).range(0.0..=1.0).speed(0.01));
                ui.label("Candidate limit");
                ui.add(egui::DragValue::new(&mut state.constraints.candidate_limit).range(1..=100));
            });
            ui.small("Defaults: 25–45 bp, target 78 °C, GC 0.30–0.70, five candidates. The shared engine validates and scores them.");
        });
        ui.label("Diagnostic restriction enzymes (optional; comma-separated; DpnI is rejected)");
        let diagnostics = ui.add(
            egui::TextEdit::singleline(&mut state.diagnostic_enzymes).desired_width(f32::INFINITY),
        );
        capture_mutagenesis(
            &diagnostics,
            "mutagenesis.diagnostic_enzymes",
            Some(&subject_scope),
            "text",
            false,
            None,
        );
        ui.label("Derived sequence ID (optional hint)");
        let output =
            ui.add(egui::TextEdit::singleline(&mut state.output_id).desired_width(f32::INFINITY));
        capture_mutagenesis(
            &output,
            "mutagenesis.output_id",
            Some(&subject_scope),
            "text",
            false,
            None,
        );
        state.invalidate_if_edited(&before);

        ui.horizontal_wrapped(|ui| {
            let preview = ui.button("Preview (read-only)");
            capture_mutagenesis(
                &preview,
                "mutagenesis.preview",
                Some(&subject_scope),
                "button",
                false,
                None,
            );
            if preview.clicked() { self.mutagenesis_preview(); }
            let signature = self.site_directed_mutagenesis_ui.signature();
            let enabled = self.site_directed_mutagenesis_ui.preview_signature.as_deref() == Some(&signature)
                && self.site_directed_mutagenesis_ui.applied_signature.as_deref() != Some(&signature);
            let apply = ui.add_enabled(enabled, egui::Button::new("Create derived sequence")).on_hover_text("The only action in this specialist that executes the mutating engine operation");
            capture_mutagenesis(
                &apply,
                "mutagenesis.apply",
                Some(&subject_scope),
                "button",
                false,
                Some(if enabled { "ready" } else { "blocked" }),
            );
            if apply.clicked() { self.apply_mutagenesis_design(); }
        });
        let status = ui.label(&self.site_directed_mutagenesis_ui.status);
        capture_mutagenesis(
            &status,
            "mutagenesis.status",
            Some(&subject_scope),
            "status",
            false,
            None,
        );
        if let Some(report) = self.site_directed_mutagenesis_ui.preview.as_ref() {
            Self::render_mutagenesis_report(ui, report);
        }
    }

    pub(super) fn render_site_directed_mutagenesis_dialog(&mut self, ctx: &egui::Context) {
        if !self.site_directed_mutagenesis_ui.open {
            return;
        }
        let was_open = self.site_directed_mutagenesis_ui.open;
        let mut open = true;
        let viewport_id = Self::site_directed_mutagenesis_viewport_id();
        let spec = self.hosted_window_spec_for_viewport(
            "QuikChange-style plasmid mutagenesis",
            egui::Id::unique(("hosted_site_directed_mutagenesis_window", viewport_id)),
            viewport_id,
            Vec2::new(900.0, 700.0),
            Vec2::new(520.0, 360.0),
        );
        if ctx.embed_viewports() {
            crate::egui_compat::show_hosted_window(ctx, &spec, &mut open, |ui| {
                egui::ScrollArea::vertical()
                    .id_salt("mutagenesis_embedded_scroll")
                    .show(ui, |ui| self.render_site_directed_mutagenesis_contents(ui));
            });
        } else {
            let builder = crate::egui_compat::viewport_builder_for_hosted_window(&spec);
            ctx.show_viewport_immediate(viewport_id, builder, |ctx, class| {
                self.note_viewport_focus_if_active(ctx, viewport_id);
                if class == egui::ViewportClass::EmbeddedWindow {
                    crate::egui_compat::show_hosted_window(&mut *ctx, &spec, &mut open, |ui| {
                        egui::ScrollArea::vertical()
                            .id_salt("mutagenesis_embedded_scroll")
                            .show(ui, |ui| self.render_site_directed_mutagenesis_contents(ui));
                    });
                } else {
                    crate::egui_compat::show_central_panel(
                        &mut *ctx,
                        egui::CentralPanel::default(),
                        |ui| {
                            egui::ScrollArea::vertical()
                                .id_salt("mutagenesis_viewport_scroll")
                                .show(ui, |ui| self.render_site_directed_mutagenesis_contents(ui));
                        },
                    );
                    if Self::viewport_close_requested_or_shortcut(ctx) {
                        open = false;
                    }
                }
            });
        }
        self.clear_viewport_foreground_request_after_render(viewport_id);
        if ctx.input(|input| input.key_pressed(Key::Escape)) {
            open = false;
        }
        self.site_directed_mutagenesis_ui.open &= open;
        if was_open
            && !self.site_directed_mutagenesis_ui.open
            && let Some(viewport_id) = self.site_directed_mutagenesis_ui.return_viewport
        {
            self.queue_focus_viewport(viewport_id);
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn visible_origin_position_maps_to_engine_coordinate_zero() {
        let mut state = SiteDirectedMutagenesisUiState::default();
        state.position_1based = "1".into();
        assert_eq!(state.position_0based(100).unwrap(), 0);
        state.position_1based = "0".into();
        assert!(state.position_0based(100).is_err());
    }

    #[test]
    fn diagnostic_input_preserves_names_for_shared_engine_validation() {
        let mut state = SiteDirectedMutagenesisUiState::default();
        state.diagnostic_enzymes = "EcoRI, BamHI\nDpnI".into();
        assert_eq!(state.diagnostic_names(), ["EcoRI", "BamHI", "DpnI"]);
    }

    fn plasmid_app(sequence: &str) -> (GENtleApp, ViewportId) {
        let mut dna = DNAsequence::from_sequence(sequence).expect("DNA");
        dna.set_circular(true);
        let mut project = ProjectState::default();
        project.sequences.insert("plasmid".into(), dna.clone());
        let engine = Arc::new(RwLock::new(GentleEngine::from_state(project)));
        let viewport = ViewportId::from_hash_of("quikchange-test-plasmid");
        let mut window = crate::window::Window::new_dna(dna, "plasmid".into(), engine.clone());
        window.set_selection_range_0based(0, 1).expect("selection");
        let mut app = GENtleApp {
            engine,
            ..Default::default()
        };
        app.windows.insert(viewport, Arc::new(RwLock::new(window)));
        let key = GENtleApp::native_menu_key_for_viewport(viewport);
        app.native_window_key_to_viewport.insert(key, viewport);
        app.active_window_menu_key = Some(key);
        (app, viewport)
    }

    fn engine_snapshot(app: &GENtleApp) -> (serde_json::Value, u64, usize, usize, usize) {
        let engine = app.engine.read().unwrap();
        (
            serde_json::to_value(engine.state()).unwrap(),
            engine.mutation_revision(),
            engine.undo_available(),
            engine.redo_available(),
            engine.operation_log().len(),
        )
    }

    fn render_one_frame(app: &mut GENtleApp) {
        let ctx = egui::Context::default();
        ctx.begin_pass(egui::RawInput::default());
        crate::egui_compat::show_central_panel_for_test_context(
            &ctx,
            egui::CentralPanel::default(),
            |ui| app.render_site_directed_mutagenesis_contents(ui),
        );
        let mut output = ctx.end_pass();
        output.textures_delta.clear();
    }

    #[test]
    fn opening_from_selected_origin_uses_forward_coordinate_and_is_read_only() {
        let (mut app, viewport) = plasmid_app(&"AACCGGTT".repeat(10));
        let before = engine_snapshot(&app);
        app.open_site_directed_mutagenesis_dialog();
        assert!(app.site_directed_mutagenesis_ui.open);
        assert_eq!(
            app.site_directed_mutagenesis_ui.return_viewport,
            Some(viewport)
        );
        assert_eq!(app.site_directed_mutagenesis_ui.position_1based, "1");
        assert_eq!(app.site_directed_mutagenesis_ui.reference_base, Some('A'));
        assert!(
            app.site_directed_mutagenesis_ui
                .status
                .contains("engine coordinate 0")
        );
        assert_eq!(engine_snapshot(&app), before);
    }

    #[test]
    fn close_and_reopen_same_subject_preserves_draft_and_preview() {
        let (mut app, _) = plasmid_app(&"AACCGGTT".repeat(10));
        app.open_site_directed_mutagenesis_dialog();
        app.site_directed_mutagenesis_ui.desired_base = 'T';
        app.mutagenesis_preview();
        let signature = app.site_directed_mutagenesis_ui.preview_signature.clone();
        let preview = app.site_directed_mutagenesis_ui.preview.clone();
        app.site_directed_mutagenesis_ui.open = false;
        app.open_site_directed_mutagenesis_dialog();
        assert!(app.site_directed_mutagenesis_ui.open);
        assert_eq!(
            app.site_directed_mutagenesis_ui.preview_signature,
            signature
        );
        assert_eq!(app.site_directed_mutagenesis_ui.preview, preview);
    }

    #[test]
    fn preview_and_one_render_frame_leave_project_revision_dirty_and_history_unchanged() {
        let (mut app, _) = plasmid_app(&"AACCGGTT".repeat(10));
        app.open_site_directed_mutagenesis_dialog();
        app.site_directed_mutagenesis_ui.desired_base = 'T';
        app.site_directed_mutagenesis_ui
            .constraints
            .min_primer_length_bp = 25;
        app.site_directed_mutagenesis_ui
            .constraints
            .max_primer_length_bp = 25;
        app.site_directed_mutagenesis_ui.constraints.candidate_limit = 2;
        let before = engine_snapshot(&app);
        let dirty_before = app.is_project_dirty();
        app.mutagenesis_preview();
        let report = app
            .site_directed_mutagenesis_ui
            .preview
            .as_ref()
            .expect("preview");
        assert_eq!(report.position_0based, 0);
        assert_eq!(
            report
                .dpni_parent_template_removal
                .methylation_applicability,
            MethylationApplicability::Unknown
        );
        assert!(
            report
                .predicted_pcr_product_form
                .contains("nicked circular")
        );
        assert!(report.sequencing_verification.required);
        assert!(!report.nonclaims.is_empty());
        assert_eq!(engine_snapshot(&app), before);
        assert_eq!(app.is_project_dirty(), dirty_before);

        render_one_frame(&mut app);
        assert_eq!(engine_snapshot(&app), before);
        assert_eq!(app.is_project_dirty(), dirty_before);
    }

    #[test]
    fn ordinary_locus_preview_shows_cds_consequence_and_diagnostic_change() {
        let sequence = "AAAAGAATTTAAAACCCCGGGG".repeat(3);
        let (mut app, _) = plasmid_app(&sequence);
        app.engine
            .write()
            .unwrap()
            .state_mut()
            .sequences
            .get_mut("plasmid")
            .unwrap()
            .features_mut()
            .push(gb_io::seq::Feature {
                kind: "CDS".into(),
                location: gb_io::seq::Location::simple_range(0, 21),
                qualifiers: vec![("label".into(), Some("ordinary CDS".into()))],
            });
        app.open_site_directed_mutagenesis_dialog();
        app.site_directed_mutagenesis_ui.position_1based = "10".into();
        app.site_directed_mutagenesis_ui.desired_base = 'C';
        app.site_directed_mutagenesis_ui.diagnostic_enzymes = "EcoRI".into();
        app.site_directed_mutagenesis_ui
            .constraints
            .min_primer_length_bp = 25;
        app.site_directed_mutagenesis_ui
            .constraints
            .max_primer_length_bp = 25;
        let before = engine_snapshot(&app);
        app.mutagenesis_preview();
        let report = app
            .site_directed_mutagenesis_ui
            .preview
            .as_ref()
            .expect("preview");
        assert!(
            report
                .cds_consequences
                .iter()
                .any(|row| row.feature_label == "ordinary CDS" && row.consequence == "stop_lost")
        );
        assert!(
            report
                .diagnostic_restriction_changes
                .iter()
                .any(|row| row.enzyme == "EcoRI"
                    && row.parent_site_count == 0
                    && row.corrected_site_count == 1)
        );
        assert!(report.sequencing_verification.required);
        render_one_frame(&mut app);
        assert_eq!(engine_snapshot(&app), before);
    }

    #[test]
    fn dpni_diagnostic_is_rejected_without_state_change() {
        let (mut app, _) = plasmid_app(&"AACCGGTT".repeat(10));
        app.open_site_directed_mutagenesis_dialog();
        app.site_directed_mutagenesis_ui.desired_base = 'T';
        app.site_directed_mutagenesis_ui.diagnostic_enzymes = "DpnI".into();
        let before = engine_snapshot(&app);
        app.mutagenesis_preview();
        assert!(app.site_directed_mutagenesis_ui.preview.is_none());
        assert!(
            app.site_directed_mutagenesis_ui
                .status
                .contains("methylation context")
        );
        assert_eq!(engine_snapshot(&app), before);
    }

    #[test]
    fn explicit_create_adds_derived_lineage_and_supports_undo_redo() {
        let (mut app, _) = plasmid_app(&"AACCGGTT".repeat(10));
        app.open_site_directed_mutagenesis_dialog();
        app.site_directed_mutagenesis_ui.desired_base = 'T';
        app.site_directed_mutagenesis_ui.output_id = "corrected".into();
        app.mutagenesis_preview();
        let before = engine_snapshot(&app);
        app.apply_mutagenesis_design();
        let engine = app.engine.read().unwrap();
        assert_eq!(
            engine.state().sequences["plasmid"]
                .get_forward_string()
                .as_bytes()[0],
            b'A'
        );
        assert_eq!(
            engine.state().sequences["corrected"]
                .get_forward_string()
                .as_bytes()[0],
            b'T'
        );
        assert!(engine.mutation_revision() > before.1);
        assert_eq!(engine.undo_available(), before.2 + 1);
        let parent_node = &engine.state().lineage.seq_to_node["plasmid"];
        let child_node = &engine.state().lineage.seq_to_node["corrected"];
        assert!(
            engine
                .state()
                .lineage
                .edges
                .iter()
                .any(|edge| &edge.from_node_id == parent_node && &edge.to_node_id == child_node)
        );
        let report = app.site_directed_mutagenesis_ui.preview.as_ref().unwrap();
        assert_eq!(report.output_seq_id.as_deref(), Some("corrected"));
        drop(engine);

        app.engine.write().unwrap().undo_last_operation().unwrap();
        assert!(
            !app.engine
                .read()
                .unwrap()
                .state()
                .sequences
                .contains_key("corrected")
        );
        app.engine.write().unwrap().redo_last_operation().unwrap();
        assert_eq!(
            app.engine.read().unwrap().state().sequences["corrected"]
                .get_forward_string()
                .as_bytes()[0],
            b'T'
        );
    }
}
