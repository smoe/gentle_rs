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
    project_instance: Option<u64>,
    loaded_target: Option<(String, String)>,
    // Inactive text belongs to this editor draft, never to the saved target or plan.
    semantic_drafts: HashMap<String, String>,
    library_inputs: HashMap<String, String>,
    candidates: HashMap<String, String>,
    candidate_revision: Option<(u64, u64)>,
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
        Self {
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
            project_instance: None,
            loaded_target: None,
            semantic_drafts: HashMap::new(),
            library_inputs: HashMap::new(),
            candidates: HashMap::new(),
            candidate_revision: None,
            preview: None,
            applied_fingerprint: None,
        }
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
    fn bind_project(&mut self, engine: &GentleEngine) {
        if self.project_instance == Some(engine.instance_id()) {
            return;
        }
        *self = Self {
            open: self.open,
            project_instance: Some(engine.instance_id()),
            ..Self::default()
        };
        self.load_target(engine, false);
    }

    fn load_target(&mut self, engine: &GentleEngine, explicit: bool) {
        let id = &self.draft.id;
        let mut store = match engine.desired_construct_targets() {
            Ok(store) => store,
            Err(error) => {
                self.status = format!("Load blocked: {}", error.message);
                return;
            }
        };
        let Some(target) = store.targets.remove(id) else {
            if explicit {
                self.status = format!("No saved target '{id}'. Draft unchanged.");
            }
            return;
        };
        if target.id != *id {
            self.status = "Load blocked: saved target ID does not match its key.".into();
            return;
        }
        let fingerprint = match target.fingerprint() {
            Ok(value) => value,
            Err(error) => {
                self.status = format!("Load blocked: {}", error.message);
                return;
            }
        };
        self.status = format!("Loaded saved target '{id}' at {fingerprint}.");
        self.loaded_target = Some((id.clone(), fingerprint));
        self.draft = target;
        self.semantic_drafts.clear();
        self.library_inputs.clear();
        self.candidates.clear();
        self.preview = None;
        self.applied_fingerprint = None;
    }

    // A wording aid only: no parsing of arbitrary requirements into planner rules.
    fn append_library_intent(requirement: &mut String, name: &str) {
        let name = name.trim();
        if name.is_empty() || name.chars().any(char::is_control) {
            return;
        }
        let clause = format!("One member of library “{name}”; identity intentionally open.");
        if requirement.trim_end().ends_with(&clause) {
            return;
        }
        if requirement.trim().is_empty() {
            requirement.clear();
        } else {
            requirement.push_str(" — ");
        }
        requirement.push_str(&clause);
    }

    fn sync_candidates(&mut self, revision: (u64, u64)) {
        if self.candidate_revision != Some(revision) {
            self.candidates.clear();
            self.candidate_revision = Some(revision);
        }
    }

    fn candidate_preview(component: &DesiredComponent, id: &str) -> DesiredComponent {
        DesiredComponent {
            knowledge: ComponentKnowledge::ProjectSequence { seq_id: id.to_owned() },
            ..component.clone()
        }
    }

    fn reorder_component(&mut self, from: usize, to: usize) {
        self.draft.components.swap(from, to);
    }

    fn remove_component(&mut self, index: usize) {
        let removed = self.draft.components.remove(index);
        self.library_inputs.remove(&removed.id);
        self.semantic_drafts.remove(&removed.id);
        self.candidates.remove(&removed.id);
        if self.preview.as_ref().is_some_and(|p| p.id == removed.id) {
            self.preview = None;
        }
        let mut dropped = Vec::new();
        self.draft.junctions.retain(|j| {
            if j.left_component_id == removed.id || j.right_component_id == removed.id {
                dropped.push(format!(
                    "{} ({} → {})",
                    j.id, j.left_component_id, j.right_component_id
                ));
                false
            } else {
                true
            }
        });
        self.status = format!("Removed component {}.", removed.id);
        if !dropped.is_empty() {
            self.status.push_str(&format!(
                " Dropped constraints naming it: {}",
                dropped.join(", ")
            ));
        }
    }

    fn edit_boundaries(&mut self, ui: &mut egui::Ui) {
        let mut add = None;
        for (left, right) in self.draft.boundary_pairs() {
            if ui.button(format!("Add constraint: {left} → {right}")).clicked() {
                add = Some((left.to_owned(), right.to_owned()));
            }
        }
        if let Some((left, right)) = add {
            let base = format!("junction:{left}:{right}");
            let mut id = base.clone();
            let mut suffix = 1;
            while self.draft.junctions.iter().any(|j| j.id == id) {
                id = format!("{base}:{suffix}");
                suffix += 1;
            }
            self.draft.junctions.push(JunctionConstraint {
                id,
                left_component_id: left,
                right_component_id: right,
                ..Default::default()
            });
        }
        let mut retire = None;
        for (i, j) in self.draft.junctions.iter_mut().enumerate() {
            ui.push_id(("boundary", j.id.clone()), |ui| {
                ui.label(format!(
                    "{}: {} → {}",
                    j.id, j.left_component_id, j.right_component_id
                ));
                ui.horizontal_wrapped(|ui| {
                    let mut specified = j.required_overlap_bp.is_some();
                    if ui
                        .checkbox(&mut specified, "Require overlap (bp)")
                        .changed()
                    {
                        j.required_overlap_bp = specified.then_some(20);
                    }
                    if let Some(bp) = &mut j.required_overlap_bp {
                        ui.add(egui::DragValue::new(bp).range(1..=usize::MAX));
                    }
                    ui.selectable_value(
                        &mut j.authority,
                        ChoiceAuthority::ExactUserChoice,
                        "User-fixed",
                    );
                    ui.selectable_value(
                        &mut j.authority,
                        ChoiceAuthority::PlannerFlexible,
                        "Planner-flexible",
                    );
                    if ui.button("Retire constraint").clicked() {
                        retire = Some(i);
                    }
                });
                ui.label("Note");
                ui.text_edit_singleline(&mut j.note);
            });
        }
        if let Some(i) = retire {
            self.draft.junctions.remove(i);
        }
    }

    fn select_project_sequence(
        component: &mut DesiredComponent,
        semantic_drafts: &mut HashMap<String, String>,
    ) {
        Self::select_alternative(
            component,
            semantic_drafts,
            ComponentKnowledge::ProjectSequence { seq_id: String::new() },
        );
    }

    fn select_alternative(
        component: &mut DesiredComponent,
        semantic_drafts: &mut HashMap<String, String>,
        next: ComponentKnowledge,
    ) {
        if std::mem::discriminant(&component.knowledge) == std::mem::discriminant(&next) {
            return;
        }
        if let ComponentKnowledge::SemanticRequirement { requirement } =
            std::mem::replace(&mut component.knowledge, next)
        {
            semantic_drafts.insert(component.id.clone(), requirement);
        }
    }

    fn select_semantic_requirement(
        component: &mut DesiredComponent,
        semantic_drafts: &mut HashMap<String, String>,
    ) {
        if let ComponentKnowledge::SemanticRequirement { .. } = &component.knowledge {
            return;
        }
        component.knowledge = ComponentKnowledge::SemanticRequirement {
            requirement: semantic_drafts
                .remove(&component.id)
                .unwrap_or_else(|| component.feature_kind.clone()),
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
        // Only the revision actually reviewed in this draft may be replaced.
        let expected = self
            .loaded_target
            .as_ref()
            .filter(|(id, _)| id == &self.draft.id)
            .map(|(_, fingerprint)| fingerprint.clone());
        let outcome = engine
            .write()
            .map_err(|_| "Engine lock poisoned".to_string())
            .and_then(|mut guard| {
                if self.project_instance != Some(guard.instance_id()) {
                    return Err("Project changed; reopen the target.".to_string());
                }
                guard
                    .apply(Operation::SaveDesiredConstructTarget {
                        target_json,
                        expected_existing_fingerprint: expected,
                    })
                    .map_err(|error| error.message)
            });
        self.status = match outcome {
            Ok(_) => {
                self.loaded_target = Some((self.draft.id.clone(), fingerprint.to_owned()));
                format!("Saved one target artifact at {fingerprint}.")
            }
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
        ui.horizontal_wrapped(|ui| {
            ui.heading("Desired Construct Cartoon");
            help_topics::button(ui, HelpTopic::DesiredConstruct);
        });
        ui.label("Intent cartoon → constraint contract → candidate plan. A complete-looking cartoon is not evidence or execution readiness.");
        ui.separator();
        ui.horizontal_wrapped(|ui| {
            ui.label("Target id");
            ui.text_edit_singleline(&mut self.draft.id);
            if ui
                .button("Load saved target")
                .on_hover_text("Replace this draft with the saved target for this exact ID.")
                .clicked()
                && let Ok(guard) = engine.read()
            {
                self.load_target(&guard, true);
            }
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
                self.sync_candidates((guard.instance_id(), guard.structural_revision()));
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
                                    Self::select_semantic_requirement(
                                        component,
                                        &mut self.semantic_drafts,
                                    );
                                }
                                if ui.button("Unknown placeholder").clicked() {
                                    Self::select_alternative(
                                        component,
                                        &mut self.semantic_drafts,
                                        ComponentKnowledge::UnknownPlaceholder {
                                            length_bp: None,
                                            length_range_bp: None,
                                        },
                                    );
                                }
                                if ui.button("Exact sequence").clicked() {
                                    Self::select_alternative(
                                        component,
                                        &mut self.semantic_drafts,
                                        ComponentKnowledge::ExactSequence {
                                            sequence: String::new(),
                                        },
                                    );
                                }
                                if ui.button("Project sequence").clicked() {
                                    Self::select_project_sequence(
                                        component,
                                        &mut self.semantic_drafts,
                                    );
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
                            ui.collapsing("Leave library member open", |ui| {
                                let name = self.library_inputs.entry(component.id.clone()).or_default();
                                ui.horizontal_wrapped(|ui| {
                                    ui.label("Library");
                                    ui.text_edit_singleline(name);
                                    let valid = !name.trim().is_empty() && !name.chars().any(char::is_control);
                                    if ui.add_enabled(valid, egui::Button::new("Append to requirement")).clicked() {
                                        Self::append_library_intent(requirement, name);
                                        name.clear();
                                    }
                                });
                                ui.small("Only the requirement above is saved. No sampling or membership check.");
                            });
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
                    if !matches!(component.knowledge, ComponentKnowledge::SemanticRequirement { .. }) {
                        self.library_inputs.remove(&component.id);
                    }
                    if let Some(text) = self.semantic_drafts.get(&component.id)
                        && !text.trim().is_empty()
                    {
                        ui.small(format!("Inactive requirement (draft only, not saved or enforced): {text}"));
                    }
                    if matches!(component.knowledge, ComponentKnowledge::SemanticRequirement { .. }) {
                        let id = self.candidates.entry(component.id.clone()).or_default();
                        ui.horizontal_wrapped(|ui| {
                            egui::ComboBox::from_id_salt("inspect_candidate")
                                .selected_text(if id.is_empty() { "Inspect candidate…" } else { id.as_str() })
                                .show_ui(ui, |ui| {
                                    for source in &sequence_ids {
                                        ui.selectable_value(id, source.clone(), source);
                                    }
                                });
                            if !id.is_empty() && ui.small_button("Clear candidate").clicked() {
                                id.clear();
                            }
                        });
                        if !id.is_empty() && sequence_ids.contains(id) {
                            ui.small("Preview only: not bound, saved or checked against the requirement.");
                            let source = Self::candidate_preview(component, id);
                            preview::show(ui, &source, engine, &mut self.preview);
                        } else {
                            preview::show(ui, component, engine, &mut self.preview);
                        }
                    } else {
                        self.candidates.remove(&component.id);
                        preview::show(ui, component, engine, &mut self.preview);
                    }
                });
            });
        }
        if let Some(index) = move_up.filter(|index| *index > 0) {
            self.reorder_component(index, index - 1);
        }
        if let Some(index) = move_down.filter(|index| index + 1 < self.draft.components.len()) {
            self.reorder_component(index, index + 1);
        }
        if let Some(index) = remove {
            self.remove_component(index);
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
        }

        ui.collapsing("Boundary constraints", |ui| self.edit_boundaries(ui));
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
                    for warning in &strategy.warnings {
                        ui.label(format!("Warning: {warning}"));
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
        if let Ok(guard) = engine.read() {
            state.bind_project(&guard);
        }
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
            state.library_inputs.clear();
            state.candidates.clear();
            state.preview = None;
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use gentle_render::desired_construct_cartoon::{
        DESIRED_CONSTRUCT_CARTOON_FEATURE_TRACK_SCHEMA, DesiredConstructCartoonFeatureTrack,
        DesiredConstructCartoonOrientation, DesiredConstructCartoonSegmentRole,
        DesiredConstructCartoonTrackFeature,
        render_desired_construct_cartoon_svg_with_feature_track,
    };
    use serde::Deserialize;

    #[derive(Deserialize)]
    struct M13ModuleFixture {
        schema: String,
        reference_accession: String,
        reference_path: String,
        genbank_sha256: String,
        sequence_sha256: String,
        normalized_sequence_sha256: String,
        topology: String,
        sequence_length_bp: usize,
        rotation_start_1based: usize,
        modules: Vec<M13Module>,
        features: Vec<M13Feature>,
        nonclaims: Vec<String>,
    }

    #[derive(Deserialize)]
    struct M13Module {
        id: String,
        label: String,
        feature_kind: String,
        ranges_1based_inclusive: Vec<[usize; 2]>,
        summary: String,
    }

    #[derive(Deserialize)]
    struct M13Feature {
        id: String,
        label: String,
        feature_kind: String,
        parent_module_id: String,
        start_offset_bp: usize,
        length_bp: usize,
        orientation: String,
        ranges_1based_inclusive: Vec<[usize; 2]>,
    }

    fn m13_fixture() -> M13ModuleFixture {
        serde_json::from_str(include_str!(
            "../../test_files/fixtures/m13/NC_003287.2.module_model.json"
        ))
        .unwrap()
    }

    fn m13_reference_module_target() -> DesiredConstructTarget {
        let fixture = m13_fixture();
        assert_eq!(
            fixture.schema,
            "gentle.desired_construct_reference_module_fixture.v1"
        );
        assert_eq!(fixture.reference_accession, "NC_003287.2");
        assert_eq!(fixture.topology, "circular");
        assert_eq!(fixture.rotation_start_1based, 5501);
        assert_eq!(
            crate::digest_utils::sha256_file_hex(std::path::Path::new(&fixture.reference_path))
                .unwrap(),
            fixture.genbank_sha256
        );
        let reference = crate::dna_sequence::load_from_file(&fixture.reference_path).unwrap();
        assert_eq!(reference.accession(), Some("NC_003287"));
        assert_eq!(reference.version(), Some("NC_003287.2"));
        assert!(reference.is_circular());
        assert_eq!(reference.len(), fixture.sequence_length_bp);
        let sequence = reference.get_forward_string();
        assert_eq!(
            crate::digest_utils::sha256_hex_str(&sequence),
            fixture.sequence_sha256
        );
        assert_eq!(
            crate::digest_utils::sha256_hex_str(&sequence.to_ascii_uppercase()),
            fixture.normalized_sequence_sha256
        );

        let components = fixture
            .modules
            .into_iter()
            .map(|module| {
                let mut exact = String::new();
                for [start, end] in &module.ranges_1based_inclusive {
                    assert!(*start > 0 && start <= end && *end <= sequence.len());
                    exact.push_str(&sequence[start - 1..*end]);
                }
                DesiredComponent {
                    id: module.id,
                    label: module.label,
                    feature_kind: module.feature_kind,
                    orientation: ComponentOrientation::Forward,
                    knowledge: ComponentKnowledge::ExactSequence { sequence: exact },
                    authority: ChoiceAuthority::ExactUserChoice,
                    provenance: vec![
                        format!("GenBank:{}", fixture.reference_accession),
                        module.summary,
                    ],
                    nonclaims: vec![
                        "Module boundaries summarize overlapping reference annotations.".into(),
                    ],
                }
            })
            .collect::<Vec<_>>();
        let junctions = components
            .iter()
            .enumerate()
            .map(|(index, component)| {
                let right = &components[(index + 1) % components.len()];
                JunctionConstraint {
                    id: format!("junction:{}:{}", component.id, right.id),
                    left_component_id: component.id.clone(),
                    right_component_id: right.id.clone(),
                    authority: ChoiceAuthority::ExactUserChoice,
                    ..Default::default()
                }
            })
            .collect();
        DesiredConstructTarget {
            id: "reference.m13.nc_003287_2.modules".into(),
            title: "M13 reference module and gene projection".into(),
            components,
            junctions,
            provenance: vec![
                format!("GenBank:{}", fixture.reference_accession),
                format!("sequence_sha256:{}", fixture.sequence_sha256),
            ],
            nonclaims: fixture.nonclaims,
            ..Default::default()
        }
    }

    fn m13_reference_gene_track() -> DesiredConstructCartoonFeatureTrack {
        let fixture = m13_fixture();
        let reference = crate::dna_sequence::load_from_file(&fixture.reference_path).unwrap();
        let annotated_genes = reference
            .features()
            .iter()
            .filter(|feature| feature.kind == "gene")
            .map(|feature| {
                (
                    feature
                        .qualifier_values("gene")
                        .next()
                        .expect("M13 gene qualifier")
                        .to_string(),
                    feature.location.to_gb_format(),
                )
            })
            .collect::<std::collections::BTreeMap<_, _>>();
        let features = fixture
            .features
            .into_iter()
            .map(|feature| {
                let expected_location = if feature.ranges_1based_inclusive.len() == 1 {
                    let [start, end] = feature.ranges_1based_inclusive[0];
                    format!("{start}..{end}")
                } else {
                    format!(
                        "join({})",
                        feature
                            .ranges_1based_inclusive
                            .iter()
                            .map(|[start, end]| format!("{start}..{end}"))
                            .collect::<Vec<_>>()
                            .join(",")
                    )
                };
                assert_eq!(
                    annotated_genes.get(&feature.label),
                    Some(&expected_location),
                    "manifest coordinates for gene {}",
                    feature.label
                );
                assert_eq!(
                    feature
                        .ranges_1based_inclusive
                        .iter()
                        .map(|[start, end]| end - start + 1)
                        .sum::<usize>(),
                    feature.length_bp
                );
                DesiredConstructCartoonTrackFeature {
                    id: feature.id,
                    label: feature.label,
                    feature_kind: feature.feature_kind,
                    parent_segment_id: feature.parent_module_id,
                    start_offset_bp: feature.start_offset_bp,
                    length_bp: feature.length_bp,
                    orientation: match feature.orientation.as_str() {
                        "forward" => DesiredConstructCartoonOrientation::Forward,
                        "reverse" => DesiredConstructCartoonOrientation::Reverse,
                        value => panic!("unsupported M13 feature orientation {value}"),
                    },
                }
            })
            .collect();
        DesiredConstructCartoonFeatureTrack {
            schema: DESIRED_CONSTRUCT_CARTOON_FEATURE_TRACK_SCHEMA.into(),
            id: "m13.annotated_genes".into(),
            label: "Annotated M13 genes".into(),
            features,
        }
    }

    fn m13_reference_module_svg() -> String {
        let target = m13_reference_module_target();
        let validation = target.validate(&ProjectState::default());
        assert!(validation.satisfiable);
        assert!(validation.exact_sequence_available);
        let spec = crate::desired_construct_cartoon::desired_construct_cartoon_spec(&target);
        assert_eq!(
            spec.segments
                .iter()
                .map(|segment| segment.length_hint_bp.unwrap())
                .collect::<Vec<_>>(),
            [505, 1508, 2089, 2305]
        );
        assert_eq!(
            spec.segments
                .iter()
                .map(|segment| segment.length_hint_bp.unwrap())
                .sum::<usize>(),
            6407
        );
        assert_eq!(
            spec.segments[0].role,
            DesiredConstructCartoonSegmentRole::Infrastructure
        );
        assert!(
            spec.segments[1..]
                .iter()
                .all(|segment| segment.role == DesiredConstructCartoonSegmentRole::Functional)
        );
        assert!(spec.boundaries.iter().all(|boundary| {
            boundary.glyph
                == gentle_render::desired_construct_cartoon::DesiredConstructBoundaryGlyph::Junction
        }));
        let track = m13_reference_gene_track();
        assert_eq!(track.features.len(), 10);
        let svg = render_desired_construct_cartoon_svg_with_feature_track(&spec, &track);
        assert_eq!(svg.matches("data-direction-tip=\"forward\"").count(), 10);
        assert_eq!(svg.matches("data-feature-id=").count(), 10);
        assert_eq!(svg.matches("data-lane=\"1\"").count(), 3);
        assert!(svg.contains("data-dna-backbone=\"true\""));
        assert!(svg.contains("data-feature-id=\"m13.gene_X\""));
        assert!(svg.contains("data-feature-id=\"m13.gene_IX\""));
        assert!(svg.contains("data-feature-id=\"m13.gene_IV\""));
        assert!(!svg.contains("data-boundary-glyph=\"transcription_start\""));
        assert!(!svg.contains(">TSS</text>"));
        svg
    }

    fn shape_contains_texture(shape: &egui::epaint::Shape) -> bool {
        match shape {
            egui::epaint::Shape::Mesh(_) => true,
            egui::epaint::Shape::Rect(rect) => rect.brush.is_some(),
            egui::epaint::Shape::Vec(children) => children.iter().any(shape_contains_texture),
            _ => false,
        }
    }

    #[test]
    fn m13_reference_modules_render_deterministically_in_compact_and_large_native_views() {
        let svg = m13_reference_module_svg();
        assert_eq!(
            format!("{svg}\n"),
            include_str!(
                "../../test_files/fixtures/m13/NC_003287.2.module_model.schematic_default_v1.svg"
            )
        );
        for size in [[520.0, 360.0], [1280.0, 900.0]] {
            let context = egui::Context::default();
            let frame = || {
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
                    |ui| {
                        super::super::molecular_navigation_ui::show_molecular_diagram(
                            ui,
                            "m13_reference_module_cartoon_test",
                            &svg,
                            size[1] - 24.0,
                        );
                    },
                );
                crate::egui_compat::end_test_pass(&context)
            };
            frame().drop_without_applying_deltas();
            let output = frame();
            assert!(
                output
                    .shapes
                    .iter()
                    .any(|shape| shape_contains_texture(&shape.shape))
            );
            assert!(output.shapes.iter().all(|shape| {
                shape.clip_rect.left() >= 0.0
                    && shape.clip_rect.top() >= 0.0
                    && shape.clip_rect.right() <= size[0]
                    && shape.clip_rect.bottom() <= size[1]
            }));
        }
    }

    #[test]
    #[cfg(feature = "snapshot-tests")]
    #[ignore = "regenerates the accession-bound M13 module cartoon snapshot"]
    fn write_m13_reference_module_snapshot() {
        std::fs::write(
            "test_files/fixtures/m13/NC_003287.2.module_model.schematic_default_v1.svg",
            format!("{}\n", m13_reference_module_svg()),
        )
        .unwrap();
    }

    #[test]
    fn library_intent_second_click_preserves_fingerprint_and_reopens_unbound() {
        let engine = Arc::new(RwLock::new(GentleEngine::new()));
        let mut panel = DesiredConstructUiState::default();
        panel.bind_project(&engine.read().unwrap());
        let original = "Keep the original annotation";
        let clause = "One member of library “L”; identity intentionally open.";
        let expected = format!("{original} — {clause}");
        let key = panel.draft.components[2].id.clone();
        panel.draft.components[2].knowledge = ComponentKnowledge::SemanticRequirement {
            requirement: original.into(),
        };
        panel.candidates.insert(key, "preview-only".into());
        let mut fingerprints = Vec::new();
        for _ in 0..2 {
            let ComponentKnowledge::SemanticRequirement { requirement } =
                &mut panel.draft.components[2].knowledge
            else {
                panic!("Unexpected binding");
            };
            DesiredConstructUiState::append_library_intent(requirement, "L");
            assert_eq!(requirement.as_str(), expected);
            assert_eq!(requirement.matches(clause).count(), 1);
            fingerprints.push(panel.draft.fingerprint().unwrap());
        }
        assert_eq!(fingerprints[0], fingerprints[1]);
        panel.save(&engine, &fingerprints[1]);
        assert!(panel.status.starts_with("Saved"), "{}", panel.status);
        let dir = tempfile::tempdir().unwrap();
        let file = dir.path().join("library.gentle.json");
        let path = file.to_str().unwrap();
        engine.read().unwrap().state().save_to_path(path).unwrap();
        assert!(!std::fs::read_to_string(path).unwrap().contains("preview-only"));
        let state = crate::engine::ProjectState::load_from_path(path).unwrap();
        let reopened = GentleEngine::from_state(state);
        let mut editor = DesiredConstructUiState::default();
        editor.bind_project(&reopened);
        assert!(editor.candidates.is_empty());
        assert_eq!(editor.draft.fingerprint().unwrap(), fingerprints[0]);
        assert_eq!(editor.draft.components[2].knowledge,
            ComponentKnowledge::SemanticRequirement { requirement: expected });
    }

    #[test]
    fn library_intent_round_trips_as_text_without_binding_the_candidate() {
        let engine = Arc::new(RwLock::new(GentleEngine::new()));
        let mut panel = DesiredConstructUiState::default();
        panel.bind_project(&engine.read().unwrap());
        let mut text = "Keep label".to_string();
        for name in [" ", "bad\nname", " L ", "L"] {
            DesiredConstructUiState::append_library_intent(&mut text, name);
        }
        assert_eq!(text, "Keep label — One member of library “L”; identity intentionally open.");
        panel.draft.components[2].knowledge = ComponentKnowledge::SemanticRequirement {
            requirement: text.clone(),
        };
        let key = panel.draft.components[2].id.clone();
        panel.candidates.insert(key.clone(), "preview-only".into());
        panel.library_inputs.insert(key, "not appended".into());
        let expected = panel.draft.clone();
        panel.save(&engine, &expected.fingerprint().unwrap());
        assert!(panel.status.starts_with("Saved"), "{}", panel.status);
        panel.draft.components[2].knowledge = ComponentKnowledge::default();
        panel.load_target(&engine.read().unwrap(), true);
        assert_eq!(panel.draft, expected);
        assert!(panel.candidates.is_empty() && panel.library_inputs.is_empty());
    }

    #[test]
    fn candidate_is_not_a_binding_and_follows_the_slot_only_in_this_revision() {
        let mut panel = DesiredConstructUiState::default();
        panel.draft.components[2].knowledge = ComponentKnowledge::SemanticRequirement {
            requirement: "library L only".into(),
        };
        let key = panel.draft.components[2].id.clone();
        let fingerprint = panel.draft.fingerprint().unwrap();
        panel.sync_candidates((1, 1));
        panel.candidates.insert(key.clone(), "C".into());
        let source = DesiredConstructUiState::candidate_preview(
            &panel.draft.components[2], &panel.candidates[&key],
        );
        assert!(matches!(source.knowledge, ComponentKnowledge::ProjectSequence { seq_id } if seq_id == "C"));
        assert_eq!(fingerprint, panel.draft.fingerprint().unwrap());
        panel.reorder_component(2, 1);
        assert_eq!(panel.candidates[&panel.draft.components[1].id], "C");
        panel.sync_candidates((1, 2));
        assert!(panel.candidates.is_empty());
        panel.candidates.insert(key, "C".into());
        panel.remove_component(1);
        assert!(panel.candidates.is_empty());
    }

    #[test]
    fn semantic_drafts_survive_placeholder_and_exact_modes() {
        let mut panel = DesiredConstructUiState::default();
        let component = &mut panel.draft.components[3];
        component.knowledge = ComponentKnowledge::SemanticRequirement {
            requirement: "library L only".into(),
        };
        let before = component.clone();
        for next in [
            ComponentKnowledge::UnknownPlaceholder { length_bp: Some(12), length_range_bp: None },
            ComponentKnowledge::ExactSequence { sequence: "AC".into() },
        ] {
            DesiredConstructUiState::select_alternative(component, &mut panel.semantic_drafts, next);
            assert_eq!(panel.semantic_drafts[&component.id], "library L only");
            DesiredConstructUiState::select_semantic_requirement(component, &mut panel.semantic_drafts);
            assert_eq!(*component, before);
            assert!(panel.semantic_drafts.is_empty());
        }
    }

    #[test]
    fn semantic_requirement_survives_project_sequence_with_or_without_unbind() {
        let mut panel = DesiredConstructUiState::default();
        let component = &mut panel.draft.components[3];
        component.feature_kind = "fragment".into();
        for (text, unbind) in [
            ("library L only", true),
            ("  library M only  ", false),
            ("", true),
        ] {
            component.knowledge = ComponentKnowledge::SemanticRequirement {
                requirement: text.into(),
            };
            let before = component.clone();
            DesiredConstructUiState::select_semantic_requirement(
                component,
                &mut panel.semantic_drafts,
            );
            DesiredConstructUiState::select_project_sequence(component, &mut panel.semantic_drafts);
            let ComponentKnowledge::ProjectSequence { seq_id } = &mut component.knowledge else {
                panic!("expected an unbound project sequence");
            };
            assert!(seq_id.is_empty(), "never restore a previous source binding");
            *seq_id = "region-C".into();
            if unbind {
                seq_id.clear();
            }
            DesiredConstructUiState::select_semantic_requirement(
                component,
                &mut panel.semantic_drafts,
            );
            assert_eq!(*component, before);
        }
    }

    #[test]
    fn semantic_drafts_follow_component_ids_and_do_not_survive_removal_or_reload() {
        let engine = Arc::new(RwLock::new(GentleEngine::new()));
        let mut panel = DesiredConstructUiState::default();
        panel.bind_project(&engine.read().unwrap());
        let original = panel.draft.clone();
        panel.save(&engine, &original.fingerprint().unwrap());
        assert!(panel.status.starts_with("Saved"), "{}", panel.status);
        let revision = engine.read().unwrap().mutation_revision();

        for component in &mut panel.draft.components[..2] {
            DesiredConstructUiState::select_project_sequence(component, &mut panel.semantic_drafts);
        }
        panel.reorder_component(0, 1);
        DesiredConstructUiState::select_semantic_requirement(
            &mut panel.draft.components[0],
            &mut panel.semantic_drafts,
        );
        assert_eq!(panel.draft.components[0], original.components[1]);
        panel.remove_component(1);
        assert!(panel.semantic_drafts.is_empty());

        DesiredConstructUiState::select_project_sequence(
            &mut panel.draft.components[0],
            &mut panel.semantic_drafts,
        );
        assert!(!panel.semantic_drafts.is_empty());
        panel.load_target(&engine.read().unwrap(), true);
        assert_eq!(panel.draft, original);
        assert!(panel.semantic_drafts.is_empty());
        assert_eq!(engine.read().unwrap().mutation_revision(), revision);
    }

    #[test]
    fn saved_rules_reopen_in_fresh_editor_and_stale_draft_cannot_replace_them() {
        let engine = Arc::new(RwLock::new(GentleEngine::new()));
        let mut panel = DesiredConstructUiState::default();
        panel.bind_project(&engine.read().unwrap());
        for n in 1..=2 {
            panel.draft.junctions.push(JunctionConstraint {
                id: format!("note{n}"),
                left_component_id: "promoter".into(),
                right_component_id: "cds".into(),
                note: format!("comment {n}"),
                authority: ChoiceAuthority::PlannerFlexible,
                ..Default::default()
            });
        }
        panel.reorder_component(1, 2);
        panel.save(&engine, &panel.draft.fingerprint().unwrap());
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("target.gentle.json");
        let path = path.to_str().unwrap();
        engine.read().unwrap().state().save_to_path(path).unwrap();
        let state = crate::engine::ProjectState::load_from_path(path).unwrap();
        let reopened = Arc::new(RwLock::new(GentleEngine::from_state(state)));
        let revision = reopened.read().unwrap().mutation_revision();
        let mut editor = DesiredConstructUiState::default();
        editor.bind_project(&reopened.read().unwrap());
        assert_eq!(editor.draft, panel.draft);
        assert_eq!(reopened.read().unwrap().mutation_revision(), revision);

        let mut stale = DesiredConstructUiState::default();
        stale.bind_project(&reopened.read().unwrap());
        editor.reorder_component(1, 2);
        editor.bind_project(&reopened.read().unwrap());
        assert_eq!(editor.draft.components[1].id, "cds");
        assert_eq!(editor.draft.junctions, panel.draft.junctions);
        editor.save(&reopened, &editor.draft.fingerprint().unwrap());
        assert!(editor.status.starts_with("Saved"), "{}", editor.status);
        let revision = reopened.read().unwrap().mutation_revision();
        stale.draft.junctions.clear();
        stale.save(&reopened, &stale.draft.fingerprint().unwrap());
        assert!(stale.status.contains("stale"), "{}", stale.status);
        assert_eq!(reopened.read().unwrap().mutation_revision(), revision);
        stale.load_target(&reopened.read().unwrap(), true);
        assert_eq!(stale.draft, editor.draft);

        editor.bind_project(&engine.read().unwrap());
        assert_eq!(editor.draft, panel.draft);
    }

    #[test]
    fn reorder_keeps_overlap_note_and_authority() {
        let mut panel = DesiredConstructUiState::default();
        assert!(panel.draft.junctions.is_empty());
        let rule = JunctionConstraint {
            id: "keep".into(),
            left_component_id: "promoter".into(),
            right_component_id: "cds".into(),
            required_overlap_bp: Some(24),
            note: "review me".into(),
            authority: ChoiceAuthority::PlannerFlexible,
        };
        panel.draft.junctions.push(rule.clone());
        panel.reorder_component(1, 2);
        assert_eq!(panel.draft.junctions, vec![rule]);
        assert!(
            panel.draft.validate(GentleEngine::new().state()).satisfiable
        );
    }

    #[test]
    fn removal_reports_only_incident_rules_in_rendered_text() {
        let mut panel = DesiredConstructUiState::default();
        let rule = |a: &str, b: &str| JunctionConstraint {
            id: format!("{a}-{b}"),
            left_component_id: a.into(),
            right_component_id: b.into(),
            ..Default::default()
        };
        let keep = rule("terminator", "marker_origin");
        panel.draft.junctions = vec![
            rule("promoter", "cds"),
            rule("cds", "terminator"),
            keep.clone(),
        ];
        panel.remove_component(1);
        assert_eq!(panel.draft.junctions, vec![keep]);
        let engine = Arc::new(RwLock::new(GentleEngine::default()));
        let ctx = egui::Context::default();
        let output = ctx.run_ui(
            egui::RawInput {
                screen_rect: Some(egui::Rect::from_min_size(
                    egui::Pos2::ZERO,
                    egui::vec2(1500., 3000.),
                )),
                ..Default::default()
            },
            |ui| panel.render(ui, &engine),
        );
        assert!(output.shapes.iter().any(|s| matches!(&s.shape,egui::Shape::Text(t)
            if t.galley.text().contains("Removed component cds. Dropped constraints naming it: promoter-cds (promoter → cds), cds-terminator (cds → terminator)"))));
        output.drop_without_applying_deltas();
    }

    #[test]
    fn draft_edit_and_native_render_are_project_read_only_at_compact_and_large_sizes() {
        let engine = Arc::new(RwLock::new(GentleEngine::default()));
        let before_state = serde_json::to_value(engine.read().unwrap().state()).unwrap();
        let before_revision = engine.read().unwrap().mutation_revision();
        let before_undo = engine.read().unwrap().undo_available();
        let mut state = DesiredConstructUiState::default();
        state.draft.components.swap(0, 1);
        state.draft.components[0].orientation = ComponentOrientation::Reverse;
        for index in 0..8 {
            state.draft.components.push(DesiredComponent {
                id: format!("extra.{index}"),
                label: format!("Extra {index}"),
                feature_kind: "misc_feature".into(),
                ..Default::default()
            });
        }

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
