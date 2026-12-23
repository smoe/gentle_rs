//! Native authoring surface for desired-construct intent contracts.

use super::*;
use crate::desired_construct::{
    ChoiceAuthority, ComponentKnowledge, ComponentOrientation, DesiredComponent,
    DesiredConstructPlan, DesiredConstructTarget, GibsonAssemblyHint, JunctionConstraint,
    MotifConstraint, PlanReadiness,
};
use gentle_render::desired_construct_cartoon::render_desired_construct_cartoon_svg;

mod preview;

pub(super) struct DesiredConstructUiState {
    pub(super) open: bool,
    draft: DesiredConstructTarget,
    preview: Option<preview::ComponentPreview>,
    status: String,
    applied_fingerprint: Option<String>,
}

impl Default for DesiredConstructUiState {
    fn default() -> Self {
        let component = |id: &str, label: &str, kind: &str, requirement: &str| DesiredComponent {
            id: id.into(),
            label: label.into(),
            feature_kind: kind.into(),
            knowledge: ComponentKnowledge::SemanticRequirement {
                requirement: requirement.into(),
            },
            authority: ChoiceAuthority::ExactUserChoice,
            ..Default::default()
        };
        let mut state = Self {
            open: false,
            draft: DesiredConstructTarget {
                id: "desired.construct.1".into(),
                title: "Desired circular construct".into(),
                components: vec![
                    component("promoter", "Promoter", "promoter", "promoter"),
                    component("cds", "CDS", "CDS", "coding sequence"),
                    component("terminator", "Terminator", "terminator", "terminator"),
                    component(
                        "marker_origin",
                        "Marker + origin",
                        "selectable_marker_and_origin",
                        "selectable marker and bacterial origin",
                    ),
                ],
                ..Default::default()
            },
            status: "Draft only — no project state has changed.".into(),
            preview: None,
            applied_fingerprint: None,
        };
        state.rebuild_junctions();
        state
    }
}

fn render_constraint_rows(
    ui: &mut egui::Ui,
    title: &str,
    id_prefix: &str,
    constraints: &mut Vec<MotifConstraint>,
) {
    ui.collapsing(title, |ui| {
        let mut remove = None;
        for (index, constraint) in constraints.iter_mut().enumerate() {
            ui.horizontal_wrapped(|ui| {
                ui.label(&constraint.id);
                ui.label("DNA motif");
                ui.text_edit_singleline(&mut constraint.motif);
                ui.label("Feature kind");
                ui.text_edit_singleline(&mut constraint.feature_kind);
                if ui.small_button("Remove").clicked() {
                    remove = Some(index);
                }
            });
        }
        if let Some(index) = remove {
            constraints.remove(index);
        }
        if ui.small_button(format!("Add {title}")).clicked() {
            let mut suffix = constraints.len() + 1;
            let id = loop {
                let candidate = format!("{id_prefix}.{suffix}");
                if !constraints.iter().any(|row| row.id == candidate) {
                    break candidate;
                }
                suffix += 1;
            };
            constraints.push(MotifConstraint {
                id,
                ..Default::default()
            });
        }
    });
}

impl DesiredConstructUiState {
    fn rebuild_junctions(&mut self) {
        self.draft.junctions = if self.draft.components.len() < 2 {
            vec![]
        } else {
            (0..self.draft.components.len())
                .map(|index| {
                    let left = &self.draft.components[index].id;
                    let right =
                        &self.draft.components[(index + 1) % self.draft.components.len()].id;
                    JunctionConstraint {
                        id: format!("junction:{left}:{right}"),
                        left_component_id: left.clone(),
                        right_component_id: right.clone(),
                        authority: ChoiceAuthority::ExactUserChoice,
                        ..Default::default()
                    }
                })
                .collect()
        };
    }

    fn knowledge_label(knowledge: &ComponentKnowledge) -> &'static str {
        match knowledge {
            ComponentKnowledge::ExactSequence { .. } => "Exact sequence",
            ComponentKnowledge::ProjectSequence { .. } => "Project sequence",
            ComponentKnowledge::SemanticRequirement { .. } => "Semantic requirement",
            ComponentKnowledge::UnknownPlaceholder { .. } => "Unknown placeholder",
        }
    }

    fn saved_fingerprint(engine: &GentleEngine, target_id: &str) -> Option<String> {
        engine
            .desired_construct_targets()
            .ok()?
            .targets
            .get(target_id)?
            .fingerprint()
            .ok()
    }

    fn save(&mut self, engine: &Arc<RwLock<GentleEngine>>, fingerprint: &str) {
        let target_json = match serde_json::to_string(&self.draft) {
            Ok(value) => value,
            Err(error) => {
                self.status = format!("Save blocked: {error}");
                return;
            }
        };
        let expected = engine
            .read()
            .ok()
            .and_then(|guard| Self::saved_fingerprint(&guard, &self.draft.id));
        let outcome = engine
            .write()
            .map_err(|_| "Engine lock poisoned".to_string())
            .and_then(|mut guard| {
                guard
                    .apply(Operation::SaveDesiredConstructTarget {
                        target_json,
                        expected_existing_fingerprint: expected,
                    })
                    .map_err(|error| error.message)
            });
        self.status = match outcome {
            Ok(_) => format!("Saved one target artifact at {fingerprint}."),
            Err(error) => format!("Save blocked: {error}"),
        };
    }

    fn apply_plan(&mut self, engine: &Arc<RwLock<GentleEngine>>, plan: &DesiredConstructPlan) {
        if self.applied_fingerprint.as_deref() == Some(&plan.target_fingerprint) {
            self.status = "Apply blocked: this exact target was already submitted.".into();
            return;
        }
        let saved = engine
            .read()
            .ok()
            .and_then(|guard| Self::saved_fingerprint(&guard, &self.draft.id));
        if saved.as_deref() != Some(&plan.target_fingerprint) {
            self.status = "Apply blocked: save this exact target fingerprint first.".into();
            return;
        }
        if !plan.strategies.iter().any(|row| {
            row.strategy_class == "gibson_assembly" && row.readiness == PlanReadiness::Executable
        }) {
            self.status = "Apply blocked: no executable strategy is currently validated.".into();
            return;
        }
        let outcome = engine
            .write()
            .map_err(|_| "Engine lock poisoned".to_string())
            .and_then(|mut guard| {
                guard
                    .apply(Operation::ApplyDesiredConstructPlan {
                        target_id: self.draft.id.clone(),
                        expected_target_fingerprint: plan.target_fingerprint.clone(),
                    })
                    .map_err(|error| error.message)
            });
        self.status = match outcome {
            Ok(result) => {
                self.applied_fingerprint = Some(plan.target_fingerprint.clone());
                format!(
                    "Applied validated Gibson plan; created {} project sequence(s).",
                    result.created_seq_ids.len()
                )
            }
            Err(error) => format!("Apply blocked: {error}"),
        };
    }

    fn render(&mut self, ui: &mut egui::Ui, engine: &Arc<RwLock<GentleEngine>>) {
        ui.heading("Desired Construct Cartoon");
        ui.label("Intent cartoon → constraint contract → candidate plan. A complete-looking cartoon is not evidence or execution readiness.");
        ui.separator();
        ui.horizontal(|ui| {
            ui.label("Target id");
            ui.text_edit_singleline(&mut self.draft.id);
            ui.label("Title");
            ui.text_edit_singleline(&mut self.draft.title);
        });
        ui.label("Output topology: circular (the only supported mode in this slice)");
        let cartoon_spec =
            crate::desired_construct_cartoon::desired_construct_cartoon_spec(&self.draft);
        let cartoon_svg = render_desired_construct_cartoon_svg(&cartoon_spec);
        ui.collapsing("Target cartoon preview", |ui| {
            ui.small("Schematic constraint projection; component sizes are not to scale.");
            super::molecular_navigation_ui::show_molecular_diagram(
                ui,
                "desired_construct_cartoon_preview",
                &cartoon_svg,
                440.0,
            );
        });

        let sequence_ids = engine
            .read()
            .map(|guard| {
                let mut ids = guard.state().sequences.keys().cloned().collect::<Vec<_>>();
                ids.sort();
                ids
            })
            .unwrap_or_default();
        let mut move_up = None;
        let mut move_down = None;
        let mut remove = None;
        for (index, component) in self.draft.components.iter_mut().enumerate() {
            ui.push_id(("desired-component", component.id.clone()), |ui| {
                ui.group(|ui| {
                    ui.horizontal_wrapped(|ui| {
                        ui.strong(format!("{} · {}", index + 1, component.id));
                        ui.text_edit_singleline(&mut component.label);
                        if ui.small_button("↑").clicked() {
                            move_up = Some(index);
                        }
                        if ui.small_button("↓").clicked() {
                            move_down = Some(index);
                        }
                        if ui.small_button("Remove").clicked() {
                            remove = Some(index);
                        }
                    });
                    ui.horizontal_wrapped(|ui| {
                        ui.label("Feature");
                        ui.text_edit_singleline(&mut component.feature_kind);
                        egui::ComboBox::from_id_salt(("orientation", component.id.clone()))
                            .selected_text(match component.orientation {
                                ComponentOrientation::Forward => "Forward",
                                ComponentOrientation::Reverse => "Reverse",
                            })
                            .show_ui(ui, |ui| {
                                ui.selectable_value(
                                    &mut component.orientation,
                                    ComponentOrientation::Forward,
                                    "Forward",
                                );
                                ui.selectable_value(
                                    &mut component.orientation,
                                    ComponentOrientation::Reverse,
                                    "Reverse",
                                );
                            });
                        egui::ComboBox::from_id_salt(("authority", component.id.clone()))
                            .selected_text(match component.authority {
                                ChoiceAuthority::ExactUserChoice => "User-fixed",
                                ChoiceAuthority::PlannerFlexible => "Planner-flexible",
                            })
                            .show_ui(ui, |ui| {
                                ui.selectable_value(
                                    &mut component.authority,
                                    ChoiceAuthority::ExactUserChoice,
                                    "User-fixed",
                                );
                                ui.selectable_value(
                                    &mut component.authority,
                                    ChoiceAuthority::PlannerFlexible,
                                    "Planner-flexible",
                                );
                            });
                        egui::ComboBox::from_id_salt(("knowledge", component.id.clone()))
                            .selected_text(Self::knowledge_label(&component.knowledge))
                            .show_ui(ui, |ui| {
                                if ui.button("Semantic requirement").clicked() {
                                    component.knowledge = ComponentKnowledge::SemanticRequirement {
                                        requirement: component.feature_kind.clone(),
                                    };
                                }
                                if ui.button("Unknown placeholder").clicked() {
                                    component.knowledge = ComponentKnowledge::UnknownPlaceholder {
                                        length_bp: None,
                                        length_range_bp: None,
                                    };
                                }
                                if ui.button("Exact sequence").clicked() {
                                    component.knowledge = ComponentKnowledge::ExactSequence {
                                        sequence: String::new(),
                                    };
                                }
                                if ui.button("Project sequence").clicked() {
                                    component.knowledge = ComponentKnowledge::ProjectSequence {
                                        seq_id: String::new(),
                                    };
                                }
                            });
                    });
                    match &mut component.knowledge {
                        ComponentKnowledge::ExactSequence { sequence } => {
                            ui.text_edit_multiline(sequence);
                        }
                        ComponentKnowledge::ProjectSequence { seq_id } => {
                            egui::ComboBox::from_id_salt(("binding", component.id.clone()))
                                .selected_text(if seq_id.is_empty() {
                                    "Choose project sequence"
                                } else {
                                    seq_id.as_str()
                                })
                                .show_ui(ui, |ui| {
                                    for id in &sequence_ids {
                                        ui.selectable_value(seq_id, id.clone(), id);
                                    }
                                });
                            if ui.small_button("Unbind").clicked() {
                                *seq_id = String::new();
                            }
                        }
                        ComponentKnowledge::SemanticRequirement { requirement } => {
                            ui.text_edit_singleline(requirement);
                        }
                        ComponentKnowledge::UnknownPlaceholder { length_bp, .. } => {
                            ui.horizontal(|ui| {
                                ui.label("Optional length (bp)");
                                let mut value = length_bp.unwrap_or(0);
                                if ui.add(egui::DragValue::new(&mut value)).changed() {
                                    *length_bp = (value > 0).then_some(value);
                                }
                            });
                        }
                    }
                    preview::show(ui, component, engine, &mut self.preview);
                });
            });
        }
        if let Some(index) = move_up.filter(|index| *index > 0) {
            self.draft.components.swap(index, index - 1);
            self.rebuild_junctions();
        }
        if let Some(index) = move_down.filter(|index| index + 1 < self.draft.components.len()) {
            self.draft.components.swap(index, index + 1);
            self.rebuild_junctions();
        }
        if let Some(index) = remove {
            let removed = self.draft.components.remove(index);
            if self.preview.as_ref().is_some_and(|p| p.id == removed.id) {
                self.preview = None;
            }
            self.rebuild_junctions();
        }
        if ui.button("Add component").clicked() {
            let mut suffix = self.draft.components.len() + 1;
            let id = loop {
                let candidate = format!("component.{suffix}");
                if !self
                    .draft
                    .components
                    .iter()
                    .any(|component| component.id == candidate)
                {
                    break candidate;
                }
                suffix += 1;
            };
            self.draft.components.push(DesiredComponent {
                id,
                label: "New component".into(),
                feature_kind: "misc_feature".into(),
                ..Default::default()
            });
            self.rebuild_junctions();
        }

        ui.separator();
        render_constraint_rows(
            ui,
            "required motif/feature constraint",
            "required",
            &mut self.draft.required,
        );
        render_constraint_rows(
            ui,
            "forbidden motif/feature constraint",
            "forbidden",
            &mut self.draft.forbidden,
        );
        ui.collapsing("Gibson route constraints", |ui| {
            let hint = self
                .draft
                .gibson
                .get_or_insert_with(GibsonAssemblyHint::default);
            egui::ComboBox::from_id_salt("desired-destination")
                .selected_text(if hint.destination_component_id.is_empty() {
                    "Choose destination component"
                } else {
                    &hint.destination_component_id
                })
                .show_ui(ui, |ui| {
                    for component in &self.draft.components {
                        ui.selectable_value(
                            &mut hint.destination_component_id,
                            component.id.clone(),
                            &component.label,
                        );
                    }
                });
            ui.horizontal(|ui| {
                ui.label("Opening edges (0-based)");
                let mut start = hint.opening_start_0based.unwrap_or(0);
                let mut end = hint.opening_end_0based_exclusive.unwrap_or(0);
                if ui.add(egui::DragValue::new(&mut start)).changed() {
                    hint.opening_start_0based = Some(start);
                }
                if ui.add(egui::DragValue::new(&mut end)).changed() {
                    hint.opening_end_0based_exclusive = Some(end);
                }
                ui.label("Output id");
                ui.text_edit_singleline(&mut hint.output_id_hint);
            });
        });

        let plan = engine
            .read()
            .ok()
            .and_then(|guard| guard.plan_desired_construct(&self.draft).ok());
        ui.separator();
        if let Some(plan) = &plan {
            ui.strong(if plan.validation.satisfiable {
                "Constraint contract: valid intent"
            } else {
                "Constraint contract: contradictory"
            });
            for finding in &plan.validation.findings {
                ui.label(format!("{:?}: {}", finding.severity, finding.message));
            }
            for strategy in &plan.strategies {
                ui.group(|ui| {
                    ui.strong(format!(
                        "{} · {:?}",
                        strategy.strategy_class, strategy.readiness
                    ));
                    ui.label(&strategy.summary);
                    for missing in &strategy.required_bindings {
                        ui.label(format!("Missing: {missing}"));
                    }
                    for nonclaim in &strategy.nonclaims {
                        ui.small(format!("Nonclaim: {nonclaim}"));
                    }
                });
            }
            ui.horizontal(|ui| {
                let save_enabled = plan.validation.satisfiable;
                if ui
                    .add_enabled(save_enabled, egui::Button::new("Save target contract"))
                    .clicked()
                {
                    self.save(engine, &plan.target_fingerprint);
                }
                let executable = plan
                    .strategies
                    .iter()
                    .any(|row| row.readiness == PlanReadiness::Executable);
                if ui
                    .add_enabled(
                        executable,
                        egui::Button::new("Apply executable Gibson plan"),
                    )
                    .clicked()
                {
                    self.apply_plan(engine, plan);
                }
            });
        } else {
            ui.label("Planner unavailable while the engine is busy.");
        }
        ui.separator();
        ui.label(&self.status);
    }
}

impl GENtleApp {
    pub(super) fn open_desired_construct_dialog(&mut self) {
        self.desired_construct_ui.open = true;
    }
    pub(super) fn render_desired_construct_dialog(&mut self, ctx: &egui::Context) {
        if !self.desired_construct_ui.open {
            return;
        }
        let engine = Arc::clone(&self.engine);
        let state = &mut self.desired_construct_ui;
        let mut open = state.open;
        let spec = crate::egui_compat::HostedWindowSpec::new(
            "Desired Construct Cartoon",
            egui::Id::unique("desired_construct_cartoon_window"),
            egui::vec2(760.0, 540.0),
            egui::vec2(520.0, 360.0),
        )
        .collapsible(false)
        .resizable(true)
        .cleanup_legacy_title_layer(true);
        crate::egui_compat::show_hosted_window(ctx, &spec, &mut open, |ui| {
            egui::ScrollArea::vertical()
                .id_salt("desired_construct_scroll")
                .show(ui, |ui| state.render(ui, &engine));
        });
        state.open = open;
        if !open {
            state.preview = None;
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn draft_edit_and_native_render_are_project_read_only_at_compact_and_large_sizes() {
        let engine = Arc::new(RwLock::new(GentleEngine::default()));
        let before_state = serde_json::to_value(engine.read().unwrap().state()).unwrap();
        let before_revision = engine.read().unwrap().mutation_revision();
        let before_undo = engine.read().unwrap().undo_available();
        let mut state = DesiredConstructUiState::default();
        state.draft.components.swap(0, 1);
        state.draft.components[0].orientation = ComponentOrientation::Reverse;
        state.rebuild_junctions();
        for index in 0..8 {
            state.draft.components.push(DesiredComponent {
                id: format!("extra.{index}"),
                label: format!("Extra {index}"),
                feature_kind: "misc_feature".into(),
                ..Default::default()
            });
        }
        state.rebuild_junctions();

        for size in [[800.0, 600.0], [1280.0, 900.0]] {
            let context = egui::Context::default();
            context.begin_pass(egui::RawInput {
                screen_rect: Some(egui::Rect::from_min_size(
                    egui::Pos2::ZERO,
                    egui::vec2(size[0], size[1]),
                )),
                ..Default::default()
            });
            crate::egui_compat::show_central_panel_for_test_context(
                &context,
                egui::CentralPanel::default(),
                |ui| state.render(ui, &engine),
            );
            let output = crate::egui_compat::end_test_pass(&context);
            assert!(!output.shapes.is_empty());
        }

        assert_eq!(
            serde_json::to_value(engine.read().unwrap().state()).unwrap(),
            before_state
        );
        assert_eq!(engine.read().unwrap().mutation_revision(), before_revision);
        assert_eq!(engine.read().unwrap().undo_available(), before_undo);
    }
}
