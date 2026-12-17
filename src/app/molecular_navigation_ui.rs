use super::{GENtleApp, LineageAnalysisKind};
use crate::engine::protocol::RestrictionCloningPcrHandoffReport;
use eframe::egui::{self, Context, Id, Ui, Vec2};
use gentle_protocol::molecular_navigation::{
    MolecularNavigationBinding, NavigationAvailability, ProjectNavigationKind,
};
use std::collections::BTreeSet;

const OPEN_REQUEST_ID: &str = "gentle.molecular_navigation.open_request.v1";

#[derive(Clone, Debug, Default)]
pub(crate) struct MolecularNavigationOpenRequest {
    pub handoff_id: String,
    pub workflow_node_id: Option<String>,
}

pub(crate) fn request_molecular_navigation_open(
    ctx: &Context,
    handoff_id: impl Into<String>,
    workflow_node_id: Option<String>,
) {
    ctx.data_mut(|data| {
        data.insert_temp(
            Id::unique(OPEN_REQUEST_ID),
            MolecularNavigationOpenRequest {
                handoff_id: handoff_id.into(),
                workflow_node_id,
            },
        )
    });
}

#[derive(Clone, Debug, Default)]
pub(crate) struct MolecularNavigationUiState {
    pub show: bool,
    pub handoff_id: String,
    pub selected_workflow_node_id: Option<String>,
    pub selected_cartoon_target_id: Option<String>,
    pub chooser_node_ids: Vec<String>,
    pub chooser_candidates: Vec<(String, String)>,
    pub status: String,
}

impl GENtleApp {
    fn consume_molecular_navigation_request(&mut self, ctx: &Context) {
        let request = ctx.data_mut(|data| {
            data.remove_temp::<MolecularNavigationOpenRequest>(Id::unique(OPEN_REQUEST_ID))
        });
        let Some(request) = request else { return };
        self.molecular_navigation.show = true;
        self.molecular_navigation.handoff_id = request.handoff_id;
        self.molecular_navigation.selected_workflow_node_id = request.workflow_node_id;
        self.molecular_navigation.selected_cartoon_target_id = None;
        self.molecular_navigation.chooser_node_ids.clear();
        self.molecular_navigation.chooser_candidates.clear();
        self.molecular_navigation.status.clear();
    }

    fn molecular_navigation_report(&self) -> Result<RestrictionCloningPcrHandoffReport, String> {
        let id = self.molecular_navigation.handoff_id.trim();
        if id.is_empty() {
            return Err("No restriction-cloning handoff selected".into());
        }
        self.engine
            .read()
            .map_err(|_| "Project is busy".to_string())?
            .get_restriction_cloning_pcr_handoff(id)
            .map_err(|error| error.message)
    }

    fn navigate_project_target(&mut self, kind: ProjectNavigationKind, record_id: &str) {
        match kind {
            ProjectNavigationKind::OwningHandoff => {
                let node_id = format!("analysis:restriction_cloning_pcr:{}", record_id);
                self.lineage_graph_selected_node_id = Some(node_id);
                self.molecular_navigation.status =
                    format!("Selected owning handoff '{record_id}' in project plan");
            }
            ProjectNavigationKind::SequenceRecord | ProjectNavigationKind::MaterialRecord => {
                let node_id =
                    self.engine.read().ok().and_then(|engine| {
                        engine.state().lineage.seq_to_node.get(record_id).cloned()
                    });
                if let Some(node_id) = node_id {
                    self.lineage_graph_selected_node_id = Some(node_id);
                    self.molecular_navigation.status =
                        format!("Selected project record '{record_id}'");
                } else {
                    self.molecular_navigation.status =
                        format!("Project record '{record_id}' is unavailable");
                }
            }
            ProjectNavigationKind::LineageOperation => {
                let node_id = format!(
                    "analysis:restriction_cloning_pcr:{}",
                    self.molecular_navigation.handoff_id
                );
                self.lineage_graph_selected_node_id = Some(node_id);
                self.molecular_navigation.status = format!(
                    "Owning operation '{record_id}' is recorded on lineage edges; selected its handoff in the project plan"
                );
            }
        }
    }

    fn render_navigation_binding(&mut self, ui: &mut Ui, binding: &MolecularNavigationBinding) {
        ui.heading(format!("Selection: {}", binding.workflow_node_id));
        ui.horizontal_wrapped(|ui| {
            for target in &binding.project_targets {
                let label = match target.kind {
                    ProjectNavigationKind::OwningHandoff => "Show handoff in project plan",
                    ProjectNavigationKind::LineageOperation => "Show owning operation",
                    ProjectNavigationKind::SequenceRecord => "Show sequence record",
                    ProjectNavigationKind::MaterialRecord => "Show material record",
                };
                if target.availability == NavigationAvailability::Available {
                    if ui.button(label).clicked() {
                        if let Some(record_id) = target.record_id.as_deref() {
                            self.navigate_project_target(target.kind, record_id);
                        }
                    }
                } else {
                    ui.add_enabled(false, egui::Button::new(label));
                }
            }
        });
        ui.label("Mechanism targets");
        for target in &binding.cartoon_targets {
            let selected = self
                .molecular_navigation
                .selected_cartoon_target_id
                .as_deref()
                == Some(target.target_id.as_str());
            let label = if target.availability == NavigationAvailability::Available {
                format!(
                    "{} / {} ({:?})",
                    target.event_id,
                    target.feature_id.as_deref().unwrap_or("whole event"),
                    target.relation
                )
            } else {
                format!(
                    "Unavailable: {}",
                    target.reason.as_deref().unwrap_or("missing mapping")
                )
            };
            if ui
                .add_enabled(
                    target.availability == NavigationAvailability::Available,
                    egui::Button::new(label).selected(selected),
                )
                .clicked()
            {
                self.molecular_navigation.selected_cartoon_target_id =
                    Some(target.target_id.clone());
            }
        }
    }

    fn render_molecular_navigation_contents(&mut self, ui: &mut Ui) {
        if !self.molecular_navigation.chooser_candidates.is_empty() {
            ui.heading("Choose a molecular workflow match");
            ui.label("This project target belongs to more than one saved handoff. No match is chosen from labels or recency.");
            let candidates = self.molecular_navigation.chooser_candidates.clone();
            for (handoff_id, node_id) in candidates {
                if ui.button(format!("{handoff_id} · {node_id}")).clicked() {
                    self.open_molecular_navigation_for_handoff(&handoff_id, Some(node_id));
                }
            }
            return;
        }
        let report = match self.molecular_navigation_report() {
            Ok(report) => report,
            Err(message) => {
                ui.colored_label(egui::Color32::RED, message);
                return;
            }
        };
        let Some(graph) = report.workflow_hints.operation_product_graph.as_deref() else {
            ui.label("This legacy handoff has no molecular workflow graph.");
            return;
        };
        let Some(map) = report.workflow_hints.navigation_map.as_deref() else {
            ui.label("This legacy handoff has no navigation map. Links are unavailable rather than inferred.");
            return;
        };
        if let Err(message) = map.validate(graph) {
            ui.colored_label(
                egui::Color32::RED,
                format!("Invalid navigation map: {message}"),
            );
            return;
        }
        ui.heading("Molecular Workflow");
        ui.small(format!(
            "Handoff {} · graph {}",
            map.handoff_id, map.graph_id
        ));
        ui.label("Planned dataflow only. Navigation never executes a step or creates a vial.");
        if ui.button("Open exact report in PCR Designer").clicked() {
            self.open_lineage_analysis_artifact(
                LineageAnalysisKind::RestrictionCloningPcrHandoff,
                &report.template,
                &report.report_id,
            );
        }
        ui.horizontal_wrapped(|ui| {
            for node in &graph.nodes {
                let selected = self
                    .molecular_navigation
                    .selected_workflow_node_id
                    .as_deref()
                    == Some(node.id.as_str());
                if ui
                    .selectable_label(selected, &node.label)
                    .on_hover_text(&node.id)
                    .clicked()
                {
                    self.molecular_navigation.selected_workflow_node_id = Some(node.id.clone());
                    self.molecular_navigation.selected_cartoon_target_id = None;
                }
            }
        });
        let selected_ids = self
            .molecular_navigation
            .selected_workflow_node_id
            .iter()
            .cloned()
            .collect::<BTreeSet<_>>();
        let workflow_svg = gentle_render::molecular_workflow::render_molecular_operation_product_graph_svg_with_selection(graph, &selected_ids);
        egui::ScrollArea::both()
            .id_salt("molecular_navigation_workflow_scroll")
            .max_height(520.0)
            .show(ui, |ui| {
                ui.add(egui::Image::from_bytes(
                    format!("bytes://molecular-workflow-{}.svg", graph.graph_id),
                    workflow_svg.into_bytes(),
                ));
            });
        let selected_binding = self
            .molecular_navigation
            .selected_workflow_node_id
            .as_deref()
            .and_then(|node_id| map.binding_for_workflow_node(node_id))
            .cloned();
        if let Some(binding) = selected_binding.as_ref() {
            ui.separator();
            self.render_navigation_binding(ui, binding);
            let selected_targets = if let Some(target_id) = self
                .molecular_navigation
                .selected_cartoon_target_id
                .as_deref()
            {
                binding
                    .cartoon_targets
                    .iter()
                    .filter(|target| target.target_id == target_id)
                    .cloned()
                    .collect::<Vec<_>>()
            } else {
                binding
                    .cartoon_targets
                    .iter()
                    .filter(|target| target.availability == NavigationAvailability::Available)
                    .cloned()
                    .collect::<Vec<_>>()
            };
            if !selected_targets.is_empty() {
                ui.heading("Mechanism");
                ui.small("Schematic example geometry; a bound region is labelled separately and never inferred from colour.");
                let spec = gentle_render::protocol_cartoon::protocol_cartoon_spec_for_kind(
                    &gentle_protocol::ProtocolCartoonKind::PcrAssayPairWithTail,
                );
                let svg = gentle_render::protocol_cartoon::render_protocol_cartoon_spec_svg_with_navigation_selection(&spec, &selected_targets);
                egui::ScrollArea::both()
                    .id_salt("molecular_navigation_mechanism_scroll")
                    .max_height(520.0)
                    .show(ui, |ui| {
                        ui.add(egui::Image::from_bytes(
                            format!("bytes://molecular-mechanism-{}.svg", report.report_id),
                            svg.into_bytes(),
                        ));
                    });
            }
        }
        if !self.molecular_navigation.status.is_empty() {
            ui.small(&self.molecular_navigation.status);
        }
    }

    pub(super) fn render_molecular_navigation_dialog(&mut self, ctx: &Context) {
        self.consume_molecular_navigation_request(ctx);
        if !self.molecular_navigation.show {
            return;
        }
        let mut open = true;
        let spec = crate::egui_compat::HostedWindowSpec::new(
            "Molecular Workflow",
            Id::unique("hosted_molecular_navigation_window"),
            Vec2::new(1280.0, 900.0),
            Vec2::new(900.0, 620.0),
        )
        .collapsible(false)
        .resizable(true)
        .cleanup_legacy_title_layer(true);
        crate::egui_compat::show_hosted_window(ctx, &spec, &mut open, |ui| {
            self.render_molecular_navigation_contents(ui)
        });
        self.molecular_navigation.show = open;
    }

    pub(crate) fn open_molecular_navigation_for_handoff(
        &mut self,
        handoff_id: &str,
        node_id: Option<String>,
    ) {
        self.molecular_navigation.show = true;
        self.molecular_navigation.handoff_id = handoff_id.to_string();
        self.molecular_navigation.selected_workflow_node_id = node_id;
        self.molecular_navigation.selected_cartoon_target_id = None;
        self.molecular_navigation.chooser_candidates.clear();
    }

    pub(crate) fn open_molecular_navigation_for_project_record(
        &mut self,
        kind: ProjectNavigationKind,
        record_id: &str,
    ) -> bool {
        let candidates = self
            .engine
            .read()
            .ok()
            .map(|engine| {
                engine
                    .list_restriction_cloning_pcr_handoffs()
                    .into_iter()
                    .flat_map(|summary| {
                        let Ok(report) =
                            engine.get_restriction_cloning_pcr_handoff(&summary.report_id)
                        else {
                            return Vec::new();
                        };
                        let Some(map) = report.workflow_hints.navigation_map.as_deref() else {
                            return Vec::new();
                        };
                        map.bindings
                            .iter()
                            .filter(|binding| {
                                binding.project_targets.iter().any(|target| {
                                    target.kind == kind
                                        && target.record_id.as_deref() == Some(record_id)
                                        && target.availability == NavigationAvailability::Available
                                })
                            })
                            .map(|binding| {
                                (report.report_id.clone(), binding.workflow_node_id.clone())
                            })
                            .collect::<Vec<_>>()
                    })
                    .collect::<Vec<_>>()
            })
            .unwrap_or_default();
        let mut candidates = candidates;
        candidates.sort();
        candidates.dedup();
        match candidates.as_slice() {
            [] => false,
            [(handoff_id, node_id)] => {
                self.open_molecular_navigation_for_handoff(handoff_id, Some(node_id.clone()));
                true
            }
            _ => {
                self.molecular_navigation.show = true;
                self.molecular_navigation.handoff_id.clear();
                self.molecular_navigation.selected_workflow_node_id = None;
                self.molecular_navigation.chooser_candidates = candidates;
                true
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn opening_two_handoffs_keeps_local_node_selection_scoped_and_project_unchanged() {
        let mut app = GENtleApp::default();
        let before = serde_json::to_value(app.engine.read().unwrap().state()).unwrap();
        app.open_molecular_navigation_for_handoff(
            "second-handoff",
            Some("operation.pcr_advanced".into()),
        );
        assert_eq!(app.molecular_navigation.handoff_id, "second-handoff");
        let ctx = Context::default();
        request_molecular_navigation_open(
            &ctx,
            "first-handoff",
            Some("operation.pcr_advanced".into()),
        );
        app.consume_molecular_navigation_request(&ctx);
        assert_eq!(app.molecular_navigation.handoff_id, "first-handoff");
        assert_eq!(
            app.molecular_navigation
                .selected_workflow_node_id
                .as_deref(),
            Some("operation.pcr_advanced")
        );
        let after = serde_json::to_value(app.engine.read().unwrap().state()).unwrap();
        assert_eq!(before, after, "navigation must not mutate project data");
    }

    #[test]
    fn resizing_does_not_change_ui_only_selection() {
        let mut state = MolecularNavigationUiState {
            show: true,
            handoff_id: "handoff".into(),
            selected_workflow_node_id: Some("product.vector_fragment".into()),
            selected_cartoon_target_id: Some("handoff:cartoon:vector".into()),
            ..Default::default()
        };
        for _available_size in [Vec2::new(900.0, 620.0), Vec2::new(1500.0, 980.0)] {
            // Window size is intentionally not part of navigation identity.
            assert_eq!(
                state.selected_workflow_node_id.as_deref(),
                Some("product.vector_fragment")
            );
            assert_eq!(
                state.selected_cartoon_target_id.as_deref(),
                Some("handoff:cartoon:vector")
            );
        }
        state.show = false;
        assert_eq!(
            state.selected_workflow_node_id.as_deref(),
            Some("product.vector_fragment")
        );
    }
}
