//! Read-only links between a saved handoff, its project records and its diagrams.

use super::{GENtleApp, LineageAnalysisKind};
use crate::engine::protocol::RestrictionCloningPcrHandoffReport;
use eframe::egui::{self, Context, Id, Ui, Vec2};
use gentle_protocol::molecular_navigation::{
    MolecularNavigationBinding, NavigationAvailability, ProjectNavigationKind,
};
use resvg::{tiny_skia, usvg};
use std::collections::BTreeSet;

const OPEN_REQUEST_ID: &str = "gentle.molecular_navigation.open_request.v1";

fn diagram_texture(ui: &Ui, slot: &'static str, svg: &str) -> Result<egui::TextureHandle, String> {
    // Keep only the current raster per panel. A selection changes the drawing,
    // not the graph or report ID. Resolve text with the native preview fonts.
    let key = ui.make_persistent_id(slot);
    let hash = crate::digest_utils::sha256_hex_bytes(svg.as_bytes());
    if let Some((previous, texture)) = ui
        .ctx()
        .data(|data| data.get_temp::<(String, egui::TextureHandle)>(key))
        && hash == previous
    {
        return Ok(texture);
    }
    let tree = crate::svg_png::parse_preview_svg(svg, &usvg::Options::default())
        .map_err(|error| error.to_string())?;
    let size = tree.size().to_int_size();
    let dimensions = [size.width() as usize, size.height() as usize];
    let limit = ui.ctx().input(|input| input.max_texture_side);
    if dimensions.iter().any(|side| *side > limit) {
        return Err(format!(
            "Diagram exceeds the {limit} px texture limit. Copy the SVG instead."
        ));
    }
    let mut pixels = tiny_skia::Pixmap::new(size.width(), size.height())
        .ok_or("Cannot allocate the diagram preview")?;
    resvg::render(&tree, tiny_skia::Transform::default(), &mut pixels.as_mut());
    let image = egui::ColorImage::from_rgba_premultiplied(dimensions, pixels.data());
    let texture = ui
        .ctx()
        .load_texture(slot, image, egui::TextureOptions::LINEAR);
    ui.ctx()
        .data_mut(|data| data.insert_temp(key, (hash, texture.clone())));
    Ok(texture)
}

/// Show the same native-sized drawing in the Designer and workflow views.
pub(crate) fn show_molecular_diagram(ui: &mut Ui, slot: &'static str, svg: &str, height: f32) {
    match diagram_texture(ui, slot, svg) {
        Ok(texture) => {
            egui::ScrollArea::both()
                .id_salt(slot)
                .max_height(height)
                .auto_shrink([false, true])
                .show(ui, |ui| {
                    ui.add(egui::Image::new(&texture).fit_to_exact_size(texture.resolution_vec2()));
                });
        }
        Err(message) => {
            ui.colored_label(ui.visuals().error_fg_color, message);
        }
    }
}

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
                let owner = self
                    .molecular_navigation_report()
                    .is_ok_and(|report| report.op_id.as_deref() == Some(record_id));
                self.molecular_navigation.status = if owner
                    && self.focus_history_operation(record_id)
                {
                    format!("Showing owning operation '{record_id}' in Operation History")
                } else {
                    format!(
                        "Owning operation '{record_id}' is unavailable in this session's Operation History"
                    )
                };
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
        let height = (ui.ctx().content_rect().height() * 0.38).clamp(180.0, 520.0);
        show_molecular_diagram(
            ui,
            "molecular_navigation_workflow_scroll",
            &workflow_svg,
            height,
        );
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
                show_molecular_diagram(ui, "molecular_navigation_mechanism_scroll", &svg, height);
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
            Vec2::new(480.0, 360.0),
        )
        .collapsible(false)
        .resizable(true)
        .cleanup_legacy_title_layer(true);
        crate::egui_compat::show_hosted_window(ctx, &spec, &mut open, |ui| {
            self.render_molecular_navigation_page(ui);
        });
        self.molecular_navigation.show = open;
    }

    fn render_molecular_navigation_page(&mut self, ui: &mut Ui) {
        egui::ScrollArea::vertical()
            .id_salt("molecular_navigation_page")
            .auto_shrink([false, false])
            .show(ui, |ui| self.render_molecular_navigation_contents(ui));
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
        self.molecular_navigation.status.clear();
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

    fn workflow_app() -> (GENtleApp, String) {
        let (mut app, owner) = super::super::tests::app_with_restriction_cloning_handoff();
        let id = app
            .engine
            .read()
            .unwrap()
            .list_restriction_cloning_pcr_handoffs()[0]
            .report_id
            .clone();
        app.open_molecular_navigation_for_handoff(&id, Some("product.forward_primer".into()));
        (app, owner)
    }

    #[test]
    fn workflow_export_retains_both_directed_ends_and_separates_parallel_captions() {
        let (app, _) = workflow_app();
        let report = app.molecular_navigation_report().unwrap();
        let graph = report
            .workflow_hints
            .operation_product_graph
            .as_ref()
            .unwrap();
        let svg =
            gentle_render::molecular_workflow::render_molecular_operation_product_graph_svg(graph);
        for (id, left, right) in [
            ("product.insert_fragment", "EcoRI", "HindIII"),
            ("product.vector_fragment", "HindIII", "EcoRI"),
        ] {
            let group = svg
                .split_once(&format!("data-node-id=\"{id}\""))
                .unwrap()
                .1
                .split_once("</g>")
                .unwrap()
                .0;
            assert!(
                group.contains(&format!(">left: {left}: 5&apos; overhang (4 bp)</text>")),
                "{group}"
            );
            assert!(
                group.contains(&format!(">right: {right}: 5&apos; overhang (4 bp)</text>")),
                "{group}"
            );
        }
        let positions: BTreeSet<_> = svg
            .split("<text class=\"mw-edge-label\" ")
            .skip(1)
            .map(|s| s.split_once('>').unwrap().0)
            .collect();
        assert_eq!(positions.len(), graph.edges.len());
        assert!(svg.contains(">sequence-equivalent preview</text>"));
        assert!(svg.contains(">select retained backbone</text>"));
    }

    #[test]
    fn owning_operation_opens_exact_history_entry_not_the_handoff() {
        let (mut app, owner) = workflow_app();
        let before = serde_json::to_value(app.engine.read().unwrap().state()).unwrap();
        let previous = app.lineage_graph_selected_node_id.clone();
        app.navigate_project_target(ProjectNavigationKind::LineageOperation, "wrong-id");
        assert!(!app.history_ui.show_panel);
        assert!(app.molecular_navigation.status.contains("unavailable"));
        app.navigate_project_target(ProjectNavigationKind::LineageOperation, &owner);
        assert!(app.history_ui.show_panel);
        assert_eq!(
            app.history_ui.focused_operation.as_deref(),
            Some(owner.as_str())
        );
        assert_eq!(app.lineage_graph_selected_node_id, previous);
        assert_eq!(
            serde_json::to_value(app.engine.read().unwrap().state()).unwrap(),
            before
        );
        app.engine.write().unwrap().undo_last_operation().unwrap();
        let ctx = Context::default();
        ctx.run_ui(Default::default(), |ui| app.render_history_panel(ui.ctx()))
            .drop_without_applying_deltas();
        assert!(app.history_ui.focused_operation.is_none());
    }

    type Uploads = Vec<(egui::TextureId, std::sync::Arc<egui::ColorImage>)>;

    fn paint(
        ctx: &Context,
        app: &mut GENtleApp,
        size: Vec2,
        events: Vec<egui::Event>,
    ) -> (egui::FullOutput, Uploads) {
        let mut output = ctx.run_ui(
            egui::RawInput {
                screen_rect: Some(egui::Rect::from_min_size(egui::Pos2::ZERO, size)),
                max_texture_side: Some(8192),
                events,
                ..Default::default()
            },
            |ui| app.render_molecular_navigation_page(ui),
        );
        let mut uploads: Uploads = output
            .textures_delta
            .set
            .iter()
            .filter_map(|(id, deltas)| {
                let egui::ImageData::Color(image) = &deltas.last()?.image;
                (*id != egui::TextureId::default()).then(|| (*id, image.clone()))
            })
            .collect();
        output.textures_delta.clear();
        uploads.sort_by_key(|(id, _)| *id);
        (output, uploads)
    }

    fn image_rect(output: &egui::FullOutput, id: egui::TextureId) -> egui::Rect {
        output
            .shapes
            .iter()
            .find(|item| item.shape.texture_id() == id)
            .expect("diagram painted")
            .shape
            .visual_bounding_rect()
    }

    #[test]
    fn workflow_resize_and_selection_paint_current_native_scale_diagrams() {
        let (mut app, _) = workflow_app();
        let before = serde_json::to_value(app.engine.read().unwrap().state()).unwrap();
        let report = app.molecular_navigation_report().unwrap();
        let graph = report
            .workflow_hints
            .operation_product_graph
            .as_ref()
            .unwrap();
        let reverse = graph
            .nodes
            .iter()
            .find(|node| node.id == "product.reverse_primer")
            .unwrap();
        let ctx = Context::default();
        let small = Vec2::new(800.0, 600.0);
        let large = Vec2::new(1500.0, 980.0);
        let (first, initial) = paint(&ctx, &mut app, large, vec![]);
        assert_eq!(initial.len(), 2, "workflow and mechanism textures");
        let (workflow, ref pixels) = initial[0];
        let original = image_rect(&first, workflow);
        assert!(original.width() > large.x && original.height() > small.y);
        assert_eq!(original.width(), pixels.width() as f32);
        assert!(
            pixels
                .pixels()
                .contains(&egui::Color32::from_rgb(255, 140, 0))
        );
        let (resized, cached) = paint(&ctx, &mut app, small, vec![]);
        assert_eq!(image_rect(&resized, workflow).size(), original.size());
        assert!(cached.is_empty(), "unchanged drawing should be reused");
        assert_eq!(
            app.molecular_navigation
                .selected_workflow_node_id
                .as_deref(),
            Some("product.forward_primer")
        );

        let (wide, _) = paint(&ctx, &mut app, large, vec![]);
        let pos = wide
            .shapes
            .iter()
            .find_map(|s| match &s.shape {
                egui::Shape::Text(t) if t.galley.text() == reverse.label => {
                    Some(t.visual_bounding_rect().center())
                }
                _ => None,
            })
            .expect("reverse primer selector");
        let click = |pressed| egui::Event::PointerButton {
            pos,
            button: egui::PointerButton::Primary,
            pressed,
            modifiers: Default::default(),
        };
        let _ = paint(
            &ctx,
            &mut app,
            large,
            vec![egui::Event::PointerMoved(pos), click(true)],
        );
        let (_, updated) = paint(&ctx, &mut app, large, vec![click(false)]);
        assert_eq!(
            app.molecular_navigation
                .selected_workflow_node_id
                .as_deref(),
            Some(reverse.id.as_str())
        );
        assert_eq!(updated.len(), 2);
        for ((old_id, old), (new_id, new)) in initial.iter().zip(&updated) {
            assert_ne!(old_id, new_id);
            assert!(
                old.pixels() != new.pixels(),
                "selection must change the actual raster"
            );
        }
        let id = updated[0].0;
        let (rest, _) = paint(&ctx, &mut app, small, vec![]);
        let rect = image_rect(&rest, id);
        let pointer = rect.min + egui::vec2(80.0, 60.0);
        let _ = paint(
            &ctx,
            &mut app,
            small,
            vec![egui::Event::PointerMoved(pointer)],
        );
        let _ = paint(
            &ctx,
            &mut app,
            small,
            vec![egui::Event::MouseWheel {
                unit: egui::MouseWheelUnit::Point,
                delta: egui::vec2(-40.0, -30.0),
                phase: egui::TouchPhase::Move,
                source: egui::MouseWheelSource::Trackpad,
                modifiers: Default::default(),
            }],
        );
        let (scrolled, _) = paint(&ctx, &mut app, small, vec![]);
        let moved = image_rect(&scrolled, id);
        assert!(
            moved.left() < rect.left() && moved.top() < rect.top(),
            "{rect:?} -> {moved:?}"
        );
        assert_eq!(
            serde_json::to_value(app.engine.read().unwrap().state()).unwrap(),
            before
        );
    }
}
