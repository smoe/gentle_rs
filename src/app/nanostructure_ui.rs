//! DNA nanostructure inspection and approval-bound scaffold association view.

use super::*;
use gentle_protocol::nanostructure::{
    NanostructureCompleteness, NanostructureDesignReport, NanostructureDomain,
    NanostructureFormatHint, NanostructureInspectionRequest, NanostructureScaffoldBindingRequest,
    NanostructureScaffoldBindingStatus,
    NanostructureScaffoldOrientation, NanostructureScaffoldSegmentStatus,
    NanostructureStrandRole, PersistNanostructureScaffoldAssociationRequest,
};

#[derive(Clone)]
pub(super) struct NanostructureInspectorState {
    pub(super) open: bool,
    path: String,
    format: NanostructureFormatHint,
    report: Option<NanostructureDesignReport>,
    reference: Option<NanostructureDesignReport>,
    status: String,
    error: Option<String>,
    show_recipe_context: bool,
    preview_scaffold_binding: bool,
    scaffold_sequence_id: String,
    scaffold_orientation: NanostructureScaffoldOrientation,
    scaffold_start_offset_0based: String,
    association_id: String,
    approve_current_preview: bool,
    last_check: Option<(String, String)>,
}

impl Default for NanostructureInspectorState {
    fn default() -> Self {
        Self {
            open: false,
            path: String::new(),
            format: NanostructureFormatHint::Auto,
            report: None,
            reference: None,
            status: String::new(),
            error: None,
            show_recipe_context: true,
            preview_scaffold_binding: false,
            scaffold_sequence_id: String::new(),
            scaffold_orientation: NanostructureScaffoldOrientation::Forward,
            scaffold_start_offset_0based: String::new(),
            association_id: String::new(),
            approve_current_preview: false,
            last_check: None,
        }
    }
}

impl GENtleApp {
    pub(super) fn open_nanostructure_inspector(&mut self) {
        let was_open = self.nanostructure_inspector.open;
        self.nanostructure_inspector.open = true;
        self.mark_window_open_or_focus(Self::nanostructure_viewport_id(), was_open);
    }

    pub(super) fn render_nanostructure_inspector(&mut self, ctx: &egui::Context) {
        if !self.nanostructure_inspector.open {
            return;
        }
        let mut open = true;
        let viewport_id = Self::nanostructure_viewport_id();
        let spec = self.hosted_window_spec_for_viewport(
            "DNA Nanostructure Inspector",
            Self::hosted_nanostructure_window_id(),
            viewport_id,
            Vec2::new(1180.0, 820.0),
            Vec2::new(760.0, 560.0),
        );
        crate::egui_compat::show_hosted_window(ctx, &spec, &mut open, |ui| {
            self.render_nanostructure_inspector_contents(ui);
        });
        self.clear_viewport_foreground_request_after_render(viewport_id);
        self.finalize_viewport_open_probe(viewport_id, "DNA Nanostructure Inspector");
        self.nanostructure_inspector.open &= open;
    }

    fn render_nanostructure_inspector_contents(&mut self, ui: &mut Ui) {
        window_backdrop::paint_window_backdrop(
            ui,
            WindowBackdropKind::SyntheticBiology,
            &self.window_backdrops,
        );
        with_window_content_inset(ui, |ui| {
            self.render_nanostructure_inspector_inner(ui);
        });
    }

    fn render_nanostructure_inspector_inner(&mut self, ui: &mut Ui) {
        if self.render_specialist_window_nav_with_close(
            ui,
            HelpTopic::Nanostructure,
            Some(("Close", "Close DNA Nanostructure Inspector")),
        ) {
            self.nanostructure_inspector.open = false;
        }
        ui.horizontal_wrapped(|ui| {
            ui.heading("DNA Nanostructure Inspector");
            ui.label(
                egui::RichText::new("read-only preview · explicit persistence")
                    .small()
                    .strong(),
            );
            if ui.button("Open primer").clicked() {
                let _ = self.open_help_tutorial_path(
                    "docs/tutorial/11-01_dna_origami_primer.md",
                    "DNA origami: scaffold, staples, and design logic",
                    "Beginner primer followed by the two-helix inspection exercise",
                );
            }
        });
        ui.label(
            "Inspect routing and format losses. This view does not predict folding, stability, yield, kinetics, or experimental safety.",
        );
        ui.separator();
        self.render_review_history(ui);
        self.render_nanostructure_file_controls(ui);
        self.render_nanostructure_scaffold_controls(ui);

        if let Some(error) = &self.nanostructure_inspector.error {
            ui.colored_label(egui::Color32::RED, error);
        }
        if !self.nanostructure_inspector.status.is_empty() {
            ui.small(self.nanostructure_inspector.status.as_str());
        }

        let report = self.nanostructure_inspector.report.clone();
        if let Some(report) = report {
            ui.separator();
            egui::ScrollArea::vertical().show(ui, |ui| {
                self.render_nanostructure_summary(ui, &report);
                let reference = &mut self.nanostructure_inspector.reference;
                if let Some(first) = reference.as_ref() {
                    render_comparison(ui, first, &report);
                    if ui.button("Unpin reference").clicked() {
                        *reference = None;
                    }
                } else if ui.button("Pin reference").clicked() {
                    *reference = Some(report.clone());
                }
                if let Some(preview) = &report.scaffold_binding_preview {
                    ui.add_space(6.0);
                    render_nanostructure_scaffold_binding(ui, preview);
                    ui.add_space(6.0);
                    self.render_nanostructure_association_controls(ui, &report);
                }
                ui.add_space(6.0);
                render_nanostructure_diagram(ui, &report);
                ui.add_space(8.0);
                render_nanostructure_strands(ui, &report);
                self.render_nanostructure_interpretation(ui, &report);
                self.render_nanostructure_recipe_context(ui);
                Self::render_nanostructure_diagnostics(ui, &report);
            });
        } else {
            ui.add_space(8.0);
            ui.group(|ui| {
                ui.strong("Start here");
                ui.label("Open a scadnano .sc or cadnano-v2 .json design. For the tutorial, use the repository's synthetic two-helix fixture.");
                ui.label("The fixture is deliberately tiny: it exercises routing, crossovers, one insertion, one deletion, one open scaffold nick, and format-loss reporting. It is not proposed as a useful finished object.");
            });
            self.render_nanostructure_recipe_context(ui);
        }
    }

    fn render_nanostructure_file_controls(&mut self, ui: &mut Ui) {
        ui.horizontal_wrapped(|ui| {
            ui.label("Design file");
            ui.add(
                egui::TextEdit::singleline(&mut self.nanostructure_inspector.path)
                    .desired_width(520.0)
                    .hint_text("design.sc or design.json"),
            );
            if ui.button("Choose...").clicked()
                && let Some(path) = rfd::FileDialog::new()
                    .add_filter("DNA nanostructure", &["sc", "json"])
                    .pick_file()
            {
                self.nanostructure_inspector.path = path.to_string_lossy().to_string();
            }
            egui::ComboBox::from_id_salt("nanostructure_format")
                .selected_text(format_hint_label(self.nanostructure_inspector.format))
                .show_ui(ui, |ui| {
                    for format in [
                        NanostructureFormatHint::Auto,
                        NanostructureFormatHint::Scadnano,
                        NanostructureFormatHint::CadnanoV2,
                    ] {
                        ui.selectable_value(
                            &mut self.nanostructure_inspector.format,
                            format,
                            format_hint_label(format),
                        );
                    }
                });
            if ui.button("Inspect").clicked() {
                self.inspect_nanostructure_from_panel();
            }
            if ui.button("Clear").clicked() {
                self.nanostructure_inspector.reference = None;
                self.nanostructure_inspector.report = None;
                self.nanostructure_inspector.error = None;
                self.nanostructure_inspector.status.clear();
            }
        });
    }

    fn render_nanostructure_scaffold_controls(&mut self, ui: &mut Ui) {
        let sequence_choices = self
            .engine
            .read()
            .map(|engine| {
                let mut rows = engine
                    .state()
                    .sequences
                    .iter()
                    .map(|(seq_id, sequence)| {
                        let name = sequence.name().as_deref().unwrap_or("unnamed");
                        (
                            seq_id.clone(),
                            format!(
                                "{name} — {seq_id} ({} nt, {})",
                                sequence.len(),
                                if sequence.is_circular() {
                                    "circular"
                                } else {
                                    "linear"
                                }
                            ),
                            sequence.is_circular(),
                        )
                    })
                    .collect::<Vec<_>>();
                rows.sort_by(|left, right| left.1.cmp(&right.1));
                rows
            })
            .unwrap_or_default();
        let selected = sequence_choices
            .iter()
            .find(|(seq_id, _, _)| seq_id == &self.nanostructure_inspector.scaffold_sequence_id);
        let selected_label = selected
            .map(|(_, label, _)| label.as_str())
            .unwrap_or("Choose a project sequence explicitly…");
        let selected_is_circular = selected.map(|(_, _, circular)| *circular).unwrap_or(false);

        ui.group(|ui| {
            ui.checkbox(
                &mut self.nanostructure_inspector.preview_scaffold_binding,
                "Preview binding to a project scaffold sequence",
            );
            if !self.nanostructure_inspector.preview_scaffold_binding {
                ui.small("Optional and read-only. No sequence is selected automatically.");
                return;
            }
            ui.horizontal_wrapped(|ui| {
                ui.label("Project scaffold");
                egui::ComboBox::from_id_salt("nanostructure_project_scaffold")
                    .selected_text(selected_label)
                    .width(460.0)
                    .show_ui(ui, |ui| {
                        ui.selectable_value(
                            &mut self.nanostructure_inspector.scaffold_sequence_id,
                            String::new(),
                            "Choose a project sequence explicitly…",
                        );
                        for (seq_id, label, _) in &sequence_choices {
                            ui.selectable_value(
                                &mut self.nanostructure_inspector.scaffold_sequence_id,
                                seq_id.clone(),
                                label,
                            );
                        }
                    });
                ui.label("Orientation");
                egui::ComboBox::from_id_salt("nanostructure_scaffold_orientation")
                    .selected_text(scaffold_orientation_label(
                        self.nanostructure_inspector.scaffold_orientation,
                    ))
                    .show_ui(ui, |ui| {
                        for orientation in [
                            NanostructureScaffoldOrientation::Forward,
                            NanostructureScaffoldOrientation::ReverseComplement,
                        ] {
                            ui.selectable_value(
                                &mut self.nanostructure_inspector.scaffold_orientation,
                                orientation,
                                scaffold_orientation_label(orientation),
                            );
                        }
                    });
            });
            if selected_is_circular {
                ui.horizontal_wrapped(|ui| {
                    ui.label("Circular start (0-based, required)");
                    ui.add(
                        egui::TextEdit::singleline(
                            &mut self.nanostructure_inspector.scaffold_start_offset_0based,
                        )
                        .desired_width(90.0)
                        .hint_text("e.g. 0"),
                    );
                    ui.small("Measured after applying the selected orientation.");
                });
            } else {
                self.nanostructure_inspector.scaffold_start_offset_0based.clear();
            }
            ui.small("The preview records exact project identity and checksums; it does not derive staples or claim folding.");
        });
    }

    fn inspect_nanostructure_from_panel(&mut self) {
        let Some(request) = self.nanostructure_inspection_request_from_panel() else {
            return;
        };
        let result = self
            .engine
            .write()
            .map_err(|_| "Nanostructure engine unavailable".to_string())
            .and_then(|mut engine| {
                engine
                    .apply(Operation::InspectNanostructureDesign {
                        request: Box::new(request),
                    })
                    .map_err(|error| error.message)
            });
        match result {
            Ok(result) => {
                if let Some(report) = result.nanostructure_design.map(|report| *report) {
                    self.nanostructure_inspector.status = format!(
                        "Inspected {} helices, {} strands and {} crossovers; project state unchanged.",
                        report.summary.helix_count,
                        report.summary.strand_count,
                        report.summary.crossover_count
                    );
                    self.nanostructure_inspector.report = Some(report);
                    self.nanostructure_inspector.approve_current_preview = false;
                    self.nanostructure_inspector.error = None;
                } else {
                    self.nanostructure_inspector.error =
                        Some("Inspection returned no nanostructure report.".into());
                }
            }
            Err(error) => {
                self.nanostructure_inspector.report = None;
                self.nanostructure_inspector.approve_current_preview = false;
                self.nanostructure_inspector.error = Some(error);
            }
        }
    }

    fn nanostructure_inspection_request_from_panel(
        &mut self,
    ) -> Option<NanostructureInspectionRequest> {
        let path = self.nanostructure_inspector.path.trim().to_string();
        if path.is_empty() {
            self.nanostructure_inspector.error = Some("Choose a design file first.".into());
            return None;
        }
        let scaffold_binding = if self.nanostructure_inspector.preview_scaffold_binding {
            let project_sequence_id = self
                .nanostructure_inspector
                .scaffold_sequence_id
                .trim()
                .to_string();
            if project_sequence_id.is_empty() {
                self.nanostructure_inspector.error =
                    Some("Choose the project scaffold sequence explicitly.".into());
                return None;
            }
            let circular = self
                .engine
                .read()
                .ok()
                .and_then(|engine| {
                    engine
                        .state()
                        .sequences
                        .get(&project_sequence_id)
                        .map(|sequence| sequence.is_circular())
                })
                .unwrap_or(false);
            let start_offset_0based = if circular {
                let raw = self
                    .nanostructure_inspector
                    .scaffold_start_offset_0based
                    .trim();
                match raw.parse::<usize>() {
                    Ok(value) => Some(value),
                    Err(_) => {
                        self.nanostructure_inspector.error = Some(
                            "A circular scaffold requires an explicit non-negative 0-based start."
                                .into(),
                        );
                        return None;
                    }
                }
            } else {
                None
            };
            Some(NanostructureScaffoldBindingRequest {
                project_sequence_id,
                orientation: self.nanostructure_inspector.scaffold_orientation,
                start_offset_0based,
            })
        } else {
            None
        };
        Some(NanostructureInspectionRequest {
            path,
            format: self.nanostructure_inspector.format,
            scaffold_binding,
        })
    }

    fn render_nanostructure_association_controls(
        &mut self,
        ui: &mut Ui,
        report: &NanostructureDesignReport,
    ) {
        let Some(preview) = report.scaffold_binding_preview.as_ref() else {
            return;
        };
        ui.group(|ui| {
            ui.strong("Store reviewed scaffold association");
            ui.label("This records the exact design report and selected project scaffold. It does not claim physical assembly, folding or performance.");
            ui.horizontal_wrapped(|ui| {
                ui.label("Association id");
                ui.add(
                    egui::TextEdit::singleline(&mut self.nanostructure_inspector.association_id)
                        .desired_width(240.0)
                        .hint_text("e.g. two-helix-scaffold-v1"),
                );
            });
            ui.checkbox(
                &mut self.nanostructure_inspector.approve_current_preview,
                "I approve this exact reviewed preview for project persistence",
            );
            ui.monospace(format!("preview SHA-256 {}", preview.report_sha256));
            let can_store = self.nanostructure_inspector.approve_current_preview
                && !self.nanostructure_inspector.association_id.trim().is_empty();
            if ui
                .add_enabled(can_store, egui::Button::new("Approve and store association"))
                .clicked()
            {
                self.persist_nanostructure_scaffold_association(preview.report_sha256.clone());
            }
        });
    }

    fn persist_nanostructure_scaffold_association(&mut self, approved_preview_sha256: String) {
        let Some(inspection) = self.nanostructure_inspection_request_from_panel() else {
            return;
        };
        let request = PersistNanostructureScaffoldAssociationRequest {
            association_id: self.nanostructure_inspector.association_id.trim().into(),
            inspection,
            approved_preview_sha256,
        };
        let result = self
            .engine
            .write()
            .map_err(|_| "Nanostructure engine unavailable".to_string())
            .and_then(|mut engine| {
                engine
                    .apply(Operation::PersistNanostructureScaffoldAssociation {
                        request: Box::new(request),
                    })
                    .map_err(|error| error.message)
            });
        match result {
            Ok(result) => {
                self.nanostructure_inspector.status = result
                    .messages
                    .first()
                    .cloned()
                    .unwrap_or_else(|| "Stored reviewed scaffold association.".into());
                self.nanostructure_inspector.approve_current_preview = false;
                    self.nanostructure_inspector.error = None;
            }
            Err(error) => {
                self.nanostructure_inspector.error = Some(error);
            }
        }
    }

    fn render_review_history(&mut self, ui: &mut Ui) {
        let Ok(engine) = self.engine.read() else {
            ui.label("Approval history unavailable");
            return;
        };
        let stored = match engine.nanostructure_scaffold_association_report(None) {
            Ok(report) => report.associations,
            Err(error) => {
                ui.label(error.message);
                return;
            }
        };
        let last = &mut self.nanostructure_inspector.last_check;
        if last
            .as_ref()
            .is_some_and(|(key, _)| !stored.iter().any(|r| r.association_sha256 == *key))
        {
            *last = None;
        }
        ui.label(format!("Stored associations: {}", stored.len()));
        egui::ScrollArea::vertical().id_salt("review_history").max_height(240.0).show(ui, |ui| {
        for record in stored {
            ui.push_id(&record.association_id, |ui| {
                ui.group(|ui| {
                    ui.label(format!("Reviewed: {}", record.association_id));
                    ui.monospace(format!("Approved preview: {}", record.approved_preview_sha256));
                    ui.monospace(format!("Stored record: {}", record.association_sha256));
                    if let Some(p) = &record.design_report.scaffold_binding_preview {
                        ui.label(format!("Scaffold: {} · {:?} · start {} (0-based)",
                            p.source.project_sequence_id, p.orientation, p.start_offset_0based));
                    }
                    ui.label(format!("Design: {}", record.design_report.source.path));
                    if ui.button("Check sources").on_hover_text("Read the listed file and compare the project scaffold. Does not renew approval.").clicked() {
                        let outcome = match engine.check_reviewed_sources(&record) {
                            Ok(true) => "Match — same reviewed preview".to_string(),
                            Ok(false) => "Stale — sources changed".to_string(),
                            Err(reason) => format!("Not verifiable — {reason}"),
                        };
                        *last = Some((record.association_sha256.clone(), outcome));
                    }
                    let message = last.as_ref().filter(|(key, _)| key == &record.association_sha256)
                        .map_or("Not checked", |(_, result)| result.as_str());
                    ui.label(egui::RichText::new(format!("Last check: {message}")).strong().color(egui::Color32::BLACK).background_color(egui::Color32::from_rgb(255, 239, 177)));
                    ui.push_id(&record.association_sha256, |ui| {
                        ui.collapsing("Reviewed strand inventory", |ui| {
                            Self::render_reviewed_inventory(ui, &record.design_report);
                        });
                    });
                });
            });
        }
        });
    }

    fn render_nanostructure_summary(&self, ui: &mut Ui, report: &NanostructureDesignReport) {
        ui.horizontal_wrapped(|ui| {
            summary_badge(ui, format!("{} helices", report.summary.helix_count));
            summary_badge(ui, format!("{} strands", report.summary.strand_count));
            summary_badge(ui, format!("{} crossovers", report.summary.crossover_count));
            summary_badge(ui, format!("{} insertions", report.summary.insertion_count));
            summary_badge(ui, format!("{} deletions", report.summary.deletion_count));
            summary_badge(
                ui,
                format!(
                    "{} assigned sequences",
                    report.summary.assigned_sequence_count
                ),
            );
            let completeness = match report.completeness {
                NanostructureCompleteness::Complete => "complete supported view",
                NanostructureCompleteness::PartialUnsupported => "explicit partial view",
            };
            summary_badge(ui, completeness);
        });
    }

    fn render_nanostructure_interpretation(&self, ui: &mut Ui, report: &NanostructureDesignReport) {
        ui.group(|ui| {
            ui.strong("How to read this drawing");
            ui.label("Each horizontal rail is a design helix. Coloured paths are DNA strands in 5′→3′ domain order; bridges between rails are crossovers.");
            ui.label("A scaffold is the long routing strand. Staples are shorter strands that bind selected scaffold regions and hold the intended topology together.");
            ui.label("A +n insertion adds nucleotide(s) relative to the helix-coordinate span; a deletion omits nucleotide(s). Designers use these deliberate deviations from the ideal lattice to alter local helical phase, redistribute strain, or bias bending. In this fixture both strands are adjusted together, so these are added or omitted complementary base pairs, not Watson-Crick mismatches. The symbols record that intent; they do not predict the resulting 3D deformation.");
            ui.label("An open circle is a physical strand end. Two adjacent ends at the same helix position form a nick: the backbone is not covalently continuous, but no base is necessarily missing and local pairing may remain.");
            ui.label(format!("This file states topology and available sequences. {}", report.interpretation_limit));
        });
    }

    fn render_nanostructure_recipe_context(&mut self, ui: &mut Ui) {
        egui::CollapsingHeader::new("Recipes, alternatives, and who decides")
            .default_open(self.nanostructure_inspector.show_recipe_context)
            .show(ui, |ui| {
                ui.columns(3, |columns| {
                    columns[0].strong("A. Scaffolded origami");
                    columns[0].label("One long scaffold is routed through many helices; many staples lock neighbouring domains together.");
                    columns[0].small("Human: target shape, scaffold source, assay constraints. AI/software: propose routing, crossover spacing, staple partitioning, checks.");

                    columns[1].strong("B. Tile / brick assembly");
                    columns[1].label("Many similarly sized oligos form repeated tiles or bricks; there may be no distinguished long scaffold.");
                    columns[1].small("Human: assembly concept and acceptable component count. AI/software: sequence assignment, symmetry checks, alternative tilings.");

                    columns[2].strong("C. Wireframe / free-form");
                    columns[2].label("Helices follow edges, curves, bundles, or mesh-like geometry rather than a simple parallel lattice.");
                    columns[2].small("Human: geometry and functional sites. AI/software: discretisation, routing candidates, strain and collision screening.");
                });
                ui.separator();
                ui.strong("Still needs judgement or evidence");
                ui.label("Sequence choice, salt/temperature assumptions, synthesis constraints, unwanted complementarity, mechanical strain, assembly protocol, purification and experimental validation. oxView can show a 3D model; oxDNA can simulate one under declared assumptions. Neither turns a design into experimental proof.");
            });
    }

    fn render_reviewed_inventory(ui: &mut Ui, report: &NanostructureDesignReport) {
        ui.label("Historical design only — not a source check, stock or assembly evidence.");
        ui.label(format!("Report completeness: {:?}", report.completeness));
        Self::render_nanostructure_diagnostics(ui, report);
        egui::ScrollArea::horizontal()
            .id_salt("reviewed_strands")
            .show(ui, |ui| render_nanostructure_strands(ui, report));
    }

    fn render_nanostructure_diagnostics(ui: &mut Ui, report: &NanostructureDesignReport) {
        egui::CollapsingHeader::new("Provenance, losses, and unsupported features")
            .default_open(!report.losses.is_empty() || !report.unsupported_features.is_empty())
            .show(ui, |ui| {
                ui.monospace(format!("source SHA-256  {}", report.source.raw_sha256));
                ui.monospace(format!("semantic SHA-256 {}", report.semantic_sha256));
                ui.monospace(format!("topology SHA-256 {}", report.topology_sha256));
                ui.monospace(format!(
                    "geometry SHA-256 {}",
                    report
                        .geometry_sha256
                        .as_deref()
                        .unwrap_or("not comparable")
                ));
                for (title, rows) in [
                    ("Conversion losses", &report.losses),
                    ("Unsupported features", &report.unsupported_features),
                    ("Warnings", &report.warnings),
                ] {
                    if !rows.is_empty() {
                        ui.strong(title);
                        for row in rows {
                            ui.label(format!("• {} — {} ({})", row.code, row.detail, row.path));
                        }
                    }
                }
                if report.losses.is_empty()
                    && report.unsupported_features.is_empty()
                    && report.warnings.is_empty()
                {
                    ui.label("No losses, unsupported features, or warnings were reported.");
                }
            });
    }
}

fn format_hint_label(format: NanostructureFormatHint) -> &'static str {
    match format {
        NanostructureFormatHint::Auto => "auto-detect",
        NanostructureFormatHint::Scadnano => "scadnano",
        NanostructureFormatHint::CadnanoV2 => "cadnano v2",
    }
}

fn scaffold_orientation_label(orientation: NanostructureScaffoldOrientation) -> &'static str {
    match orientation {
        NanostructureScaffoldOrientation::Forward => "forward",
        NanostructureScaffoldOrientation::ReverseComplement => "reverse complement",
    }
}

fn scaffold_binding_status_label(status: NanostructureScaffoldBindingStatus) -> &'static str {
    match status {
        NanostructureScaffoldBindingStatus::Compatible => "compatible",
        NanostructureScaffoldBindingStatus::LengthMismatch => "length mismatch",
        NanostructureScaffoldBindingStatus::SequenceMismatch => "sequence mismatch",
        NanostructureScaffoldBindingStatus::AmbiguousSequence => "ambiguous sequence",
        NanostructureScaffoldBindingStatus::UnverifiableDesignSequence => {
            "design sequence unavailable"
        }
        NanostructureScaffoldBindingStatus::IncompleteRoute => "incomplete route",
    }
}

fn scaffold_segment_status_label(status: NanostructureScaffoldSegmentStatus) -> &'static str {
    match status {
        NanostructureScaffoldSegmentStatus::Matched => "matched",
        NanostructureScaffoldSegmentStatus::Mismatched => "mismatched",
        NanostructureScaffoldSegmentStatus::Ambiguous => "ambiguous",
        NanostructureScaffoldSegmentStatus::Unverifiable => "unverifiable",
        NanostructureScaffoldSegmentStatus::Unmapped => "unmapped",
    }
}

fn render_nanostructure_scaffold_binding(
    ui: &mut Ui,
    preview: &gentle_protocol::nanostructure::NanostructureScaffoldBindingPreview,
) {
    ui.group(|ui| {
        ui.horizontal_wrapped(|ui| {
            ui.strong("Scaffold-binding preview");
            summary_badge(ui, scaffold_binding_status_label(preview.status));
        });
        ui.label(format!(
            "Project sequence: {}{} — {} nt, {}",
            preview.source.project_sequence_id,
            preview
                .source
                .name
                .as_deref()
                .map(|name| format!(" ({name})"))
                .unwrap_or_default(),
            preview.source.length_nt,
            if preview.source.circular {
                "circular"
            } else {
                "linear"
            }
        ));
        ui.label(format!(
            "Orientation: {}; start: {} (0-based in the oriented sequence)",
            scaffold_orientation_label(preview.orientation),
            preview.start_offset_0based
        ));
        ui.monospace(format!(
            "project sequence SHA-256 {}",
            preview.source.sequence_sha256
        ));
        ui.monospace(format!(
            "oriented sequence SHA-256 {}",
            preview.oriented_sequence_sha256
        ));
        ui.horizontal_wrapped(|ui| {
            summary_badge(ui, format!("{} matched nt", preview.matched_nt));
            summary_badge(ui, format!("{} mismatched nt", preview.mismatched_nt));
            summary_badge(ui, format!("{} ambiguous nt", preview.ambiguous_nt));
            summary_badge(ui, format!("{} unverifiable nt", preview.unverifiable_nt));
        });
        if !preview.segments.is_empty() {
            egui::Grid::new("nanostructure_scaffold_binding_segments")
                .striped(true)
                .show(ui, |ui| {
                    ui.strong("Domain");
                    ui.strong("Helix span");
                    ui.strong("Scaffold span");
                    ui.strong("Result");
                    ui.end_row();
                    for segment in &preview.segments {
                        ui.label((segment.domain_ordinal + 1).to_string());
                        ui.monospace(format!(
                            "H{}:{}..{} {}",
                            segment.helix,
                            segment.design_start_0based,
                            segment.design_end_0based_exclusive,
                            if segment.forward { "→" } else { "←" }
                        ));
                        ui.monospace(format!(
                            "{}..{}",
                            segment.scaffold_start_0based, segment.scaffold_end_0based_exclusive
                        ));
                        ui.label(scaffold_segment_status_label(segment.status));
                        ui.end_row();
                    }
                });
        }
        for issue in &preview.issues {
            ui.label(format!(
                "• {} — {} ({})",
                issue.code, issue.detail, issue.path
            ));
        }
        ui.monospace(format!("preview SHA-256 {}", preview.report_sha256));
        ui.small(&preview.interpretation_limit);
    });
}

fn geometry_match(a: &NanostructureDesignReport, b: &NanostructureDesignReport) -> &'static str {
    match (&a.geometry_sha256, &b.geometry_sha256) {
        (Some(x), Some(y)) if x == y => "same",
        (Some(_), Some(_)) => "different",
        _ => "not comparable",
    }
}

fn render_comparison(ui: &mut Ui, a: &NanostructureDesignReport, b: &NanostructureDesignReport) {
    ui.strong("Report snapshots — not a source check or approval");
    let compare = |x: &str, y: &str| if x == y { "same" } else { "different" };
    ui.label(format!(
        "Topology: {} · Geometry: {} · Semantic digest: {}",
        compare(&a.topology_sha256, &b.topology_sha256),
        geometry_match(a, b),
        compare(&a.semantic_sha256, &b.semantic_sha256),
    ));
    ui.columns(2, |cols| {
        for (ui, (title, report)) in cols.iter_mut().zip([("Reference", a), ("Inspected", b)]) {
            ui.strong(title);
            ui.label(&report.source.path);
            ui.small(&report.source.raw_sha256);
            let named = report.strands.iter().filter(|s| {
                s.source_name.as_deref().is_some_and(|name| !name.trim().is_empty())
            }).count();
            ui.label(format!("Source names: {named}/{}", report.strands.len()));
            ui.label(format!("Assigned sequences: {}/{}",
                report.summary.assigned_sequence_count, report.strands.len()));
            ui.label(format!("Reported losses: {}", report.losses.len()));
            for issue in &report.losses {
                ui.label(format!("{}: {}", issue.code, issue.detail));
            }
        }
    });
}

fn summary_badge(ui: &mut Ui, text: impl ToString) {
    ui.label(egui::RichText::new(text.to_string()).small().strong());
}

fn render_nanostructure_strands(ui: &mut Ui, report: &NanostructureDesignReport) {
    egui::CollapsingHeader::new("Strand inventory")
        .default_open(true)
        .show(ui, |ui| {
            egui::Grid::new("nanostructure_strand_inventory")
                .striped(true)
                .show(ui, |ui| {
                    ui.strong("Strand");
                    ui.strong("Role");
                    ui.strong("Length");
                    ui.strong("Sequence");
                    ui.strong("Ends");
                    ui.strong("Crossovers");
                    ui.end_row();
                    for strand in &report.strands {
                        ui.monospace(
                            strand
                                .source_name
                                .as_deref()
                                .unwrap_or(strand.strand_id.as_str()),
                        );
                        ui.label(match strand.role {
                            NanostructureStrandRole::Scaffold => "scaffold",
                            NanostructureStrandRole::Staple => "staple",
                        });
                        ui.label(format!("{} nt", strand.geometry_length_nt));
                        ui.label(match strand.sequence_state {
                            gentle_protocol::nanostructure::NanostructureSequenceState::Assigned => {
                                "assigned"
                            }
                            gentle_protocol::nanostructure::NanostructureSequenceState::Partial => {
                                "partial"
                            }
                            gentle_protocol::nanostructure::NanostructureSequenceState::Unassigned => {
                                "unassigned"
                            }
                        });
                        ui.label(if strand.circular { "circular" } else { "open" });
                        ui.label(strand.crossover_count.to_string());
                        ui.end_row();
                    }
                });
        });
}

fn strand_color(role: NanostructureStrandRole, ordinal: usize) -> egui::Color32 {
    if role == NanostructureStrandRole::Scaffold {
        egui::Color32::from_rgb(39, 104, 190)
    } else {
        const STAPLES: [egui::Color32; 5] = [
            egui::Color32::from_rgb(224, 120, 35),
            egui::Color32::from_rgb(55, 150, 92),
            egui::Color32::from_rgb(151, 92, 178),
            egui::Color32::from_rgb(201, 72, 92),
            egui::Color32::from_rgb(34, 151, 162),
        ];
        STAPLES[ordinal % STAPLES.len()]
    }
}

fn domain_traversal_offsets(domain: &NanostructureDomain) -> (i64, i64) {
    if domain.forward {
        (domain.start_0based, domain.end_0based_exclusive)
    } else {
        (domain.end_0based_exclusive, domain.start_0based)
    }
}

fn render_nanostructure_diagram(ui: &mut Ui, report: &NanostructureDesignReport) {
    let rows = report.helices.len().max(1);
    let height = 92.0 + rows as f32 * 74.0;
    let width = ui.available_width().max(680.0);
    let (rect, _) = ui.allocate_exact_size(Vec2::new(width, height), egui::Sense::hover());
    let painter = ui.painter_at(rect);
    painter.rect_filled(rect, 8.0, ui.visuals().extreme_bg_color);

    let left = rect.left() + 76.0;
    let right = rect.right() - 28.0;
    let top = rect.top() + 56.0;
    let min_offset = report
        .helices
        .iter()
        .map(|helix| helix.min_offset_0based)
        .min()
        .unwrap_or(0);
    let max_offset = report
        .helices
        .iter()
        .map(|helix| helix.max_offset_0based_exclusive)
        .max()
        .unwrap_or(min_offset + 1)
        .max(min_offset + 1);
    let x = |offset: i64| {
        left + (offset - min_offset) as f32 / (max_offset - min_offset) as f32 * (right - left)
    };

    let mut helices = report.helices.iter().collect::<Vec<_>>();
    helices.sort_by_key(|helix| (helix.grid_position, helix.helix_id));
    let row_for = helices
        .iter()
        .enumerate()
        .map(|(row, helix)| (helix.helix_id, row))
        .collect::<BTreeMap<_, _>>();
    let y = |helix_id: i64| top + row_for.get(&helix_id).copied().unwrap_or(0) as f32 * 74.0;

    painter.text(
        Pos2::new(left, rect.top() + 18.0),
        egui::Align2::LEFT_CENTER,
        format!("offset {min_offset}"),
        egui::FontId::monospace(11.0),
        ui.visuals().weak_text_color(),
    );
    painter.text(
        Pos2::new(right, rect.top() + 18.0),
        egui::Align2::RIGHT_CENTER,
        format!("offset {max_offset}"),
        egui::FontId::monospace(11.0),
        ui.visuals().weak_text_color(),
    );
    for helix in &helices {
        let row_y = y(helix.helix_id);
        painter.line_segment(
            [Pos2::new(left, row_y), Pos2::new(right, row_y)],
            egui::Stroke::new(1.0, ui.visuals().widgets.noninteractive.bg_stroke.color),
        );
        painter.text(
            Pos2::new(left - 12.0, row_y),
            egui::Align2::RIGHT_CENTER,
            format!("H{}", helix.helix_id),
            egui::FontId::monospace(13.0),
            ui.visuals().text_color(),
        );
    }

    for strand in &report.strands {
        let color = strand_color(strand.role, strand.source_ordinal);
        let strand_y = |helix_id: i64| {
            y(helix_id)
                + if strand.role == NanostructureStrandRole::Scaffold {
                    -5.0
                } else {
                    5.0
                }
        };
        let stroke = egui::Stroke::new(
            if strand.role == NanostructureStrandRole::Scaffold {
                4.0
            } else {
                3.0
            },
            color,
        );
        let mut previous_end: Option<Pos2> = None;
        for domain in &strand.domains_5prime_to_3prime {
            let (start, end) = domain_traversal_offsets(domain);
            let start_pos = Pos2::new(x(start), strand_y(domain.helix));
            let end_pos = Pos2::new(x(end), strand_y(domain.helix));
            if let Some(previous) = previous_end {
                let bend_x = (previous.x + start_pos.x) / 2.0;
                painter.add(egui::Shape::line(
                    vec![
                        previous,
                        Pos2::new(bend_x, previous.y),
                        Pos2::new(bend_x, start_pos.y),
                        start_pos,
                    ],
                    stroke,
                ));
            }
            painter.line_segment([start_pos, end_pos], stroke);
            for deletion in &domain.deletions_0based {
                let marker = Pos2::new(x(*deletion), strand_y(domain.helix));
                painter.line_segment(
                    [marker + Vec2::new(-4.0, -5.0), marker + Vec2::new(4.0, 5.0)],
                    egui::Stroke::new(2.0, egui::Color32::from_rgb(190, 55, 55)),
                );
                painter.line_segment(
                    [marker + Vec2::new(-4.0, 5.0), marker + Vec2::new(4.0, -5.0)],
                    egui::Stroke::new(2.0, egui::Color32::from_rgb(190, 55, 55)),
                );
            }
            for insertion in &domain.insertions {
                let marker = Pos2::new(x(insertion.offset_0based), strand_y(domain.helix) - 9.0);
                painter.circle_filled(marker, 4.0, egui::Color32::from_rgb(40, 155, 115));
                painter.text(
                    marker + Vec2::new(0.0, -8.0),
                    egui::Align2::CENTER_BOTTOM,
                    format!("+{}", insertion.length),
                    egui::FontId::monospace(10.0),
                    egui::Color32::from_rgb(40, 155, 115),
                );
            }
            previous_end = Some(end_pos);
        }
        if !strand.circular
            && let (Some(first), Some(last)) = (
                strand.domains_5prime_to_3prime.first(),
                strand.domains_5prime_to_3prime.last(),
            )
        {
            let (first_start, _) = domain_traversal_offsets(first);
            let (_, last_end) = domain_traversal_offsets(last);
            let five_prime = Pos2::new(x(first_start), strand_y(first.helix));
            let three_prime = Pos2::new(x(last_end), strand_y(last.helix));
            painter.circle_filled(five_prime, 5.0, ui.visuals().extreme_bg_color);
            painter.circle_stroke(five_prime, 5.0, egui::Stroke::new(2.0, color));
            painter.circle_filled(three_prime, 5.0, ui.visuals().extreme_bg_color);
            painter.circle_stroke(three_prime, 5.0, egui::Stroke::new(2.0, color));
            painter.text(
                five_prime + Vec2::new(0.0, -8.0),
                egui::Align2::CENTER_BOTTOM,
                "5′",
                egui::FontId::monospace(10.0),
                color,
            );
            painter.text(
                three_prime + Vec2::new(0.0, 8.0),
                egui::Align2::CENTER_TOP,
                "3′",
                egui::FontId::monospace(10.0),
                color,
            );
        }
    }

    let legend_y = rect.bottom() - 24.0;
    painter.text(
        Pos2::new(left, legend_y),
        egui::Align2::LEFT_CENTER,
        "blue: scaffold   other: staples   bridge: crossover   ○: strand end   ×: omitted design base   +n: extra nt",
        egui::FontId::proportional(11.0),
        ui.visuals().weak_text_color(),
    );
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn domain_traversal_respects_five_prime_direction() {
        let mut domain = NanostructureDomain {
            helix: 0,
            forward: true,
            start_0based: 3,
            end_0based_exclusive: 11,
            deletions_0based: vec![],
            insertions: vec![],
        };
        assert_eq!(domain_traversal_offsets(&domain), (3, 11));
        domain.forward = false;
        assert_eq!(domain_traversal_offsets(&domain), (11, 3));
    }

    #[test]
    fn scaffold_and_staples_are_visually_distinct() {
        assert_ne!(
            strand_color(NanostructureStrandRole::Scaffold, 0),
            strand_color(NanostructureStrandRole::Staple, 0)
        );
        assert_ne!(
            strand_color(NanostructureStrandRole::Staple, 0),
            strand_color(NanostructureStrandRole::Staple, 1)
        );
    }

    #[test]
    fn sequence_state_type_remains_available_to_the_view_contract() {
        assert_ne!(
            gentle_protocol::nanostructure::NanostructureSequenceState::Assigned,
            gentle_protocol::nanostructure::NanostructureSequenceState::Unassigned
        );
    }

    #[test]
    fn pinned_comparison_exposes_missing_assignments_and_unknown_geometry() {
        let mut app = GENtleApp::default();
        let before = serde_json::to_value(app.engine.read().unwrap().state()).unwrap();
        let mut inspect = |name: &str| {
            app.nanostructure_inspector.path = format!(
                "{}/test_files/fixtures/nanostructures/two_helix/{name}",
                env!("CARGO_MANIFEST_DIR")
            );
            app.inspect_nanostructure_from_panel();
            app.nanostructure_inspector.report.clone().unwrap()
        };
        let mut a = inspect("two-helix.sc");
        let mut b = inspect("two-helix.cadnano-v2.json");
        let output = egui::Context::default().run_ui(egui::RawInput::default(), |ui| {
            render_comparison(ui, &a, &b);
        });
        let labels = output.shapes.iter().filter_map(|s| match &s.shape {
            egui::Shape::Text(t) => Some(t.galley.job.text.clone()),
            _ => None,
        }).collect::<Vec<_>>().join(" ");
        output.drop_without_applying_deltas();
        for expected in ["Geometry: same", "Assigned sequences: 3/3", "Assigned sequences: 0/3",
            "cadnano_v2_sequences_unavailable", "cadnano_v2_strand_names_unavailable"] {
            assert!(labels.contains(expected), "{expected}: {labels}");
        }
        a.geometry_sha256 = None;
        b.geometry_sha256 = None;
        assert_eq!(geometry_match(&a, &b), "not comparable");
        assert_eq!(before, serde_json::to_value(app.engine.read().unwrap().state()).unwrap());
    }

    #[test]
    fn fixture_inspection_renders_without_mutating_project_state() {
        let mut app = GENtleApp::default();
        app.engine.write().unwrap().state_mut().sequences.insert(
            "explicit-scaffold".into(),
            crate::dna_sequence::DNAsequence::from_sequence(
                "ACGTTGCAAGTCACGTTGCAAGTCACGTTGCAAGTCACGTTGCAAGTCACGTTGCAAGTCACGT",
            )
            .unwrap(),
        );
        let before = serde_json::to_value(app.engine.read().unwrap().state()).unwrap();
        app.nanostructure_inspector.path = format!(
            "{}/test_files/fixtures/nanostructures/two_helix/two-helix.sc",
            env!("CARGO_MANIFEST_DIR")
        );
        app.nanostructure_inspector.preview_scaffold_binding = true;
        app.nanostructure_inspector.scaffold_sequence_id = "explicit-scaffold".into();
        app.nanostructure_inspector.scaffold_orientation =
            NanostructureScaffoldOrientation::Forward;
        app.inspect_nanostructure_from_panel();
        let report = app
            .nanostructure_inspector
            .report
            .as_ref()
            .expect("fixture report");
        assert_eq!(report.summary.helix_count, 2);
        assert_eq!(report.summary.strand_count, 3);
        assert_eq!(report.summary.crossover_count, 4);
        let preview = report.scaffold_binding_preview.as_ref().unwrap();
        assert_eq!(
            preview.status,
            NanostructureScaffoldBindingStatus::Compatible
        );
        assert_eq!(preview.matched_nt, 64);
        assert_eq!(
            before,
            serde_json::to_value(app.engine.read().unwrap().state()).unwrap()
        );

        let ctx = egui::Context::default();
        let output = ctx.run_ui(
            egui::RawInput {
                screen_rect: Some(egui::Rect::from_min_size(
                    Pos2::ZERO,
                    Vec2::new(1200.0, 1000.0),
                )),
                ..Default::default()
            },
            |ui| app.render_nanostructure_inspector_contents(ui),
        );
        assert!(!output.shapes.is_empty());
        output.drop_without_applying_deltas();
    }

    #[test]
    fn review_history_tracks_undo_redo_and_source_checks() {
        fn labels(app: &mut GENtleApp) -> String {
            let output = egui::Context::default().run_ui(egui::RawInput::default(), |ui| {
                app.render_review_history(ui)
            });
            let text = output
                .shapes
                .iter()
                .filter_map(|s| match &s.shape {
                    egui::Shape::Text(t) => Some(t.galley.job.text.clone()),
                    _ => None,
                })
                .collect::<Vec<_>>()
                .join(" ");
            output.drop_without_applying_deltas();
            text
        }
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("review source.sc");
        let bytes =
            include_bytes!("../../test_files/fixtures/nanostructures/two_helix/two-helix.sc");
        std::fs::write(&path, bytes).unwrap();
        let mut app = GENtleApp::default();
        app.engine.write().unwrap().state_mut().sequences.insert(
            "selected".into(),
            crate::dna_sequence::DNAsequence::from_sequence(
                "ACGTTGCAAGTCACGTTGCAAGTCACGTTGCAAGTCACGTTGCAAGTCACGTTGCAAGTCACGT",
            )
            .unwrap(),
        );
        let panel = &mut app.nanostructure_inspector;
        panel.path = path.to_str().unwrap().into();
        panel.preview_scaffold_binding = true;
        panel.scaffold_sequence_id = "selected".into();
        panel.scaffold_orientation = NanostructureScaffoldOrientation::Forward;
        panel.association_id = "review-test".into();
        app.inspect_nanostructure_from_panel();
        let hash = app
            .nanostructure_inspector
            .report
            .as_ref()
            .unwrap()
            .scaffold_binding_preview
            .as_ref()
            .unwrap()
            .report_sha256
            .clone();
        app.nanostructure_inspector.approve_current_preview = true;
        app.persist_nanostructure_scaffold_association(hash.clone());
        assert!(labels(&mut app).contains(&hash));
        assert!(app.undo_last_operation());
        let undone = labels(&mut app);
        assert!(undone.contains("Stored associations: 0") && !undone.contains(&hash));
        assert!(app.redo_last_operation());
        assert!(labels(&mut app).contains(&hash));
        let record = app
            .engine
            .read()
            .unwrap()
            .nanostructure_scaffold_association_report(None)
            .unwrap()
            .associations
            .remove(0);
        let check = || app.engine.read().unwrap().check_reviewed_sources(&record);
        assert_eq!(check(), Ok(true));
        std::fs::write(&path, [&bytes[..], b"\n"].concat()).unwrap();
        assert_eq!(check(), Ok(false));
        std::fs::write(&path, b"invalid").unwrap();
        assert_eq!(check(), Ok(false));
        std::fs::rename(&path, dir.path().join("away")).unwrap();
        assert!(check().is_err());
        app.inspect_nanostructure_from_panel();
        let before = serde_json::to_value(app.engine.read().unwrap().state()).unwrap();
        let output = egui::Context::default().run_ui(egui::RawInput::default(), |ui| {
            GENtleApp::render_reviewed_inventory(ui, &record.design_report);
        });
        let visible = output.shapes.iter().filter_map(|s| match &s.shape {
            egui::Shape::Text(t) => Some(t.galley.job.text.clone()),
            _ => None,
        }).collect::<Vec<_>>().join(" ");
        output.drop_without_applying_deltas();
        assert!(visible.contains("Historical design only"));
        assert!(visible.contains("staple-left") && visible.contains("staple-right"));
        assert_eq!(before, serde_json::to_value(app.engine.read().unwrap().state()).unwrap());
        assert!(labels(&mut app).contains(&hash));
    }

    #[test]
    fn scaffold_binding_never_selects_the_only_project_sequence_implicitly() {
        let mut app = GENtleApp::default();
        app.engine.write().unwrap().state_mut().sequences.insert(
            "only-sequence".into(),
            crate::dna_sequence::DNAsequence::from_sequence(
                "ACGTTGCAAGTCACGTTGCAAGTCACGTTGCAAGTCACGTTGCAAGTCACGTTGCAAGTCACGT",
            )
            .unwrap(),
        );
        let before = serde_json::to_value(app.engine.read().unwrap().state()).unwrap();
        app.nanostructure_inspector.path = format!(
            "{}/test_files/fixtures/nanostructures/two_helix/two-helix.sc",
            env!("CARGO_MANIFEST_DIR")
        );
        app.nanostructure_inspector.preview_scaffold_binding = true;

        app.inspect_nanostructure_from_panel();

        assert!(app.nanostructure_inspector.report.is_none());
        assert_eq!(
            app.nanostructure_inspector.error.as_deref(),
            Some("Choose the project scaffold sequence explicitly.")
        );
        assert!(app.nanostructure_inspector.scaffold_sequence_id.is_empty());
        assert_eq!(
            before,
            serde_json::to_value(app.engine.read().unwrap().state()).unwrap()
        );
    }

    #[test]
    fn command_palette_opens_nanostructure_inspector_without_loading_a_file() {
        let mut app = GENtleApp::default();
        let action = app
            .collect_command_palette_entries()
            .into_iter()
            .find(|entry| entry.title == "DNA Nanostructure Inspector")
            .expect("inspector palette entry")
            .action;

        app.execute_command_palette_action(&egui::Context::default(), action);

        assert!(app.nanostructure_inspector.open);
        assert!(app.nanostructure_inspector.path.is_empty());
        assert!(app.nanostructure_inspector.report.is_none());
        assert!(app.nanostructure_inspector.error.is_none());
        assert!(!app.is_project_dirty());
    }

    #[test]
    fn inspector_registers_as_a_focusable_specialist_window() {
        let mut app = GENtleApp::default();
        app.open_nanostructure_inspector();
        assert!(app.nanostructure_inspector.open);
        let viewport_id = GENtleApp::nanostructure_viewport_id();
        let entry = app
            .collect_open_window_entries()
            .into_iter()
            .find(|entry| entry.viewport_id == viewport_id)
            .expect("nanostructure window registry entry");
        assert_eq!(entry.title, "DNA Nanostructure Inspector");
        assert!(
            app.embedded_window_layer_id_for_viewport(viewport_id)
                .is_some()
        );
    }
}
