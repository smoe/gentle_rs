//! Bounded desktop workspace for reviewing two stored fragments.

use super::MainAreaDna;
use crate::{
    egui_compat::{HostedWindowSpec, show_hosted_window},
    engine::{
        FragmentGibsonReview, FragmentLigationReview, FragmentOverlapReview, GentleEngine,
        LigationPairStatus, LigationProtocol,
    },
};
use eframe::egui;
use std::{
    sync::{Arc, RwLock, Weak},
    time::Instant,
};

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
enum FragmentMode {
    #[default]
    Ligation,
    Gibson,
    Infusion,
}

#[derive(Clone, Debug)]
enum FragmentReview {
    Ligation(FragmentLigationReview),
    Gibson(Box<FragmentGibsonReview>),
    Infusion(FragmentOverlapReview),
}

#[derive(Clone, Debug, Default)]
pub(super) struct FragmentLigationUi {
    open: bool,
    selection: [String; 2],
    mode: FragmentMode,
    sticky: bool,
    circularize: bool,
    reverse_insert: bool,
    overlap_bp: usize,
    reviewed: Option<(Weak<RwLock<GentleEngine>>, u64, FragmentReview)>,
    status: String,
}

impl MainAreaDna {
    pub(super) fn open_fragment_ligation_workspace(&mut self) {
        if self.fragment_ligation.open {
            return;
        }
        self.fragment_ligation = FragmentLigationUi {
            open: true,
            selection: [self.seq_id.clone().unwrap_or_default(), String::new()],
            sticky: self.ligation_protocol_sticky,
            overlap_bp: 15,
            ..Default::default()
        };
    }

    pub(super) fn render_fragment_ligation_workspace(&mut self, ctx: &egui::Context) {
        if !self.fragment_ligation.open {
            return;
        }
        let Some(engine) = self.engine.clone() else {
            self.fragment_ligation = FragmentLigationUi::default();
            self.op_status = "No project engine attached".into();
            return;
        };
        let choices = engine.try_read().ok().map(|guard| {
            let mut ids = guard
                .state()
                .sequences
                .iter()
                .filter_map(|(id, dna)| {
                    (!dna.is_empty() && !dna.is_circular() && !dna.is_protein_sequence())
                        .then(|| id.clone())
                })
                .collect::<Vec<_>>();
            ids.sort();
            (ids, guard.mutation_revision())
        });
        let mut state = std::mem::take(&mut self.fragment_ligation);
        if let Some((_, revision)) = &choices
            && state
                .reviewed
                .as_ref()
                .is_some_and(|(reviewed_engine, reviewed_revision, _)| {
                    !reviewed_engine.ptr_eq(&Arc::downgrade(&engine))
                        || reviewed_revision != revision
                })
        {
            state.reviewed = None;
            state.status = "Project changed. Review the current fragments again.".into();
        }
        let mut open = true;
        let mut apply = false;
        let spec = HostedWindowSpec::new(
            "Two-fragment cloning workspace",
            egui::Id::unique(("fragment_ligation", self.panel_scope_key())),
            egui::vec2(545.0, 405.0),
            egui::vec2(280.0, 190.0),
        );
        show_hosted_window(ctx, &spec, &mut open, |ui| {
            crate::app::help_topics::button(ui, crate::app::help_topics::HelpTopic::TwoFragments);
            egui::ScrollArea::vertical().show(ui, |ui| {
                ui.label("Select two stored linear DNA fragments. Review does not edit the project.");
                let mut changed = false;
                ui.horizontal_wrapped(|ui| {
                    for (mode, title) in [
                        (FragmentMode::Ligation, "Direct ligation"),
                        (FragmentMode::Gibson, "Gibson"),
                        (FragmentMode::Infusion, "In-Fusion preflight"),
                    ] {
                        changed |= ui.selectable_value(&mut state.mode, mode, title).changed();
                    }
                });
                let labels = match state.mode {
                    FragmentMode::Ligation => ["Fragment 1", "Fragment 2"],
                    FragmentMode::Gibson => ["Linear destination", "Insert"],
                    FragmentMode::Infusion => ["Left fragment", "Right fragment"],
                };
                if let Some((choices, _)) = &choices {
                    for (index, selected) in state.selection.iter_mut().enumerate() {
                        ui.horizontal(|ui| {
                            ui.label(labels[index]);
                            let label = if selected.is_empty() { "Choose a fragment" } else { selected.as_str() };
                            egui::ComboBox::from_id_salt(("fragment", index))
                                .selected_text(label.to_owned())
                                .show_ui(ui, |ui| {
                                    for id in choices {
                                        changed |= ui.selectable_value(selected, id.clone(), id).changed();
                                    }
                                });
                        });
                    }
                } else {
                    ui.label("Project is busy. Review is temporarily unavailable.");
                }
                let review_action = match state.mode {
                    FragmentMode::Ligation => {
                        ui.horizontal_wrapped(|ui| {
                            changed |= ui.checkbox(&mut state.sticky, "Sticky ends (otherwise blunt)").changed();
                            changed |= ui.checkbox(&mut state.circularize, "Close a compatible circle").changed();
                        });
                        "Review both ligation orders"
                    }
                    FragmentMode::Gibson => {
                        changed |= ui.checkbox(&mut state.reverse_insert, "Reverse-complement insert").changed();
                        ui.label("Uses existing destination termini and the Gibson planner's default design targets. Apply creates simulated outputs, not a physical assembly.");
                        "Preview Gibson plan"
                    }
                    FragmentMode::Infusion => {
                        ui.horizontal(|ui| {
                            ui.label("Overlap (bp)");
                            changed |= ui.add(egui::DragValue::new(&mut state.overlap_bp).range(1..=100_000)).changed();
                        });
                        ui.label("Checks the left suffix against the right prefix in the selected order. No product is generated.");
                        "Check existing overlap"
                    }
                };
                if changed {
                    state.reviewed = None;
                    state.status.clear();
                }
                let ready = choices.as_ref().is_some_and(|(ids, _)| {
                    state.selection[0] != state.selection[1]
                        && state.selection.iter().all(|id| ids.contains(id))
                });
                if ui.add_enabled(ready, egui::Button::new(review_action)).clicked() {
                    state.reviewed = None;
                    state.status.clear();
                    if let Ok(guard) = engine.try_read() {
                        let inputs = state.selection.each_ref().map(String::as_str);
                        let result = match state.mode {
                            FragmentMode::Ligation => {
                                let protocol = if state.sticky { LigationProtocol::Sticky } else { LigationProtocol::Blunt };
                                guard.fragment_ligation_review(inputs, protocol, state.circularize)
                                    .map(FragmentReview::Ligation)
                            }
                            FragmentMode::Gibson => guard.fragment_gibson_review(inputs, state.reverse_insert)
                                .map(|report| FragmentReview::Gibson(Box::new(report))),
                            FragmentMode::Infusion => guard.fragment_infusion_review(inputs, state.overlap_bp)
                                .map(FragmentReview::Infusion),
                        };
                        match result {
                            Ok(reviewed) => state.reviewed = Some((Arc::downgrade(&engine), guard.mutation_revision(), reviewed)),
                            Err(error) => state.status = error.message,
                        }
                    } else {
                        state.status = "Project is busy. Try reviewing again.".into();
                    }
                }
                if let Some((_, _, FragmentReview::Ligation(reviewed))) = &state.reviewed {
                    ui.separator();
                    egui::Grid::new("fragment_ends").striped(true).show(ui, |ui| {
                        ui.strong("Fragment");
                        ui.strong("Left end");
                        ui.strong("Right end");
                        ui.end_row();
                        for fragment in &reviewed.fragments {
                            ui.label(format!("{} ({} bp)", fragment.id, fragment.length_bp));
                            ui.label(fragment.left);
                            ui.label(fragment.right);
                            ui.end_row();
                        }
                    });
                    egui::Grid::new("fragment_orders").striped(true).show(ui, |ui| {
                        ui.strong("Order");
                        ui.strong("Predicted result");
                        ui.end_row();
                        for row in &reviewed.orders {
                            ui.label(format!("{} to {}", row.left_id, row.right_id));
                            match row.status {
                                LigationPairStatus::Incompatible => { ui.label("Incompatible ends"); }
                                LigationPairStatus::EquivalentCircularProduct => { ui.label("Same circular product by rotation"); }
                                LigationPairStatus::Product { length_bp, circular } => {
                                    let topology = if circular { "circular" } else { "linear" };
                                    ui.label(format!("{length_bp} bp, {topology}"));
                                }
                            }
                            ui.end_row();
                        }
                    });
                    let count = reviewed.product_count;
                    apply = ui.add_enabled(ready && count != 0, egui::Button::new(format!("Create {count} reviewed product(s)"))).clicked();
                }
                if let Some((_, _, FragmentReview::Gibson(reviewed))) = &state.reviewed {
                    ui.separator();
                    let preview = &reviewed.preview;
                    ui.strong(&preview.title);
                    ui.label(format!(
                        "{} ({} bp) + {} ({} bp, {})",
                        preview.destination.seq_id, preview.destination.length_bp,
                        preview.insert.seq_id, preview.insert.length_bp, preview.insert.orientation,
                    ));
                    for junction in &preview.resolved_junctions {
                        ui.label(format!("{}: {} bp overlap", junction.junction_id, junction.overlap_bp));
                    }
                    for message in &preview.errors {
                        ui.label(format!("Blocked: {message}"));
                    }
                    for message in &preview.warnings {
                        ui.label(format!("Advisory: {message}"));
                    }
                    if preview.can_execute {
                        ui.label(format!("Simulated linear product and {} designed primer record(s)", preview.primer_suggestions.len()));
                    }
                    apply = ui.add_enabled(ready && preview.can_execute, egui::Button::new("Apply reviewed Gibson plan")).clicked();
                }
                if let Some((_, _, FragmentReview::Infusion(reviewed))) = &state.reviewed {
                    ui.separator();
                    if reviewed.errors.is_empty() {
                        ui.strong("Selected ends match at the requested overlap length");
                    }
                    for message in &reviewed.errors {
                        ui.label(format!("Blocked: {message}"));
                    }
                    for message in &reviewed.warnings {
                        ui.label(format!("Advisory: {message}"));
                    }
                }
                if !state.status.is_empty() {
                    ui.label(&state.status);
                }
            });
        });
        if !open {
            self.fragment_ligation = FragmentLigationUi::default();
            return;
        }
        if apply && let Some((reviewed_engine, revision, reviewed)) = state.reviewed.take() {
            if !reviewed_engine
                .upgrade()
                .is_some_and(|original| Arc::ptr_eq(&original, &engine))
            {
                state.status = "Project changed. Review again before creating products.".into();
            } else {
                let started = Instant::now();
                let outcome = engine.try_write().ok().map(|mut guard| match &reviewed {
                    FragmentReview::Ligation(review) => {
                        guard.apply_fragment_ligation_review(review)
                    }
                    FragmentReview::Gibson(review) => guard.apply_fragment_gibson_review(review),
                    FragmentReview::Infusion(_) => Err(crate::engine::EngineError::invalid_input(
                        "In-Fusion preflight cannot create a product",
                    )),
                });
                match outcome {
                    Some(Ok(result)) => {
                        state.status = format!("Created: {}", result.created_seq_ids.join(", "));
                        self.handle_operation_success(result, started);
                        ctx.request_repaint_of(egui::ViewportId::ROOT);
                    }
                    Some(Err(error)) => state.status = error.message,
                    None => {
                        state.reviewed = Some((reviewed_engine, revision, reviewed));
                        state.status = "Project is busy. Try creating products again.".into();
                    }
                }
            }
        }
        self.fragment_ligation = state;
    }
}
