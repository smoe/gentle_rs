//! Read-only links between a saved handoff, its project records and its diagrams.

use super::{GENtleApp, LineageAnalysisKind};
use crate::engine::protocol::RestrictionCloningPcrHandoffReport;
use eframe::egui::{self, Context, Id, Ui, Vec2};
use gentle_protocol::cartoon_instance::{
    CartoonInstanceDescriptor, CartoonInstanceResolution, CartoonInstanceResolutionStatus,
};
use gentle_protocol::molecular_navigation::{
    CartoonNavigationTarget, CartoonRelation, CartoonStrand, MolecularFocusAddress,
    MolecularFocusElement, MolecularFocusRuntime, MolecularFocusTargetState,
    MolecularNavigationBinding, MolecularNavigationMap, MolecularSpecialistRow,
    MolecularSpecialistView, NavigationAvailability, ProjectNavigationKind, resolve_focus_address,
};
use gentle_protocol::molecular_workflow::MolecularOperationProductGraph;
use gentle_render::protocol_cartoon::{CartoonRegion, render_cartoon_with_regions};
use resvg::{tiny_skia, usvg};
use std::collections::BTreeSet;

#[path = "molecular_navigation_ui/diagram.rs"]
mod diagram;
use diagram::{Diagram, Hit};

const OPEN_REQUEST_ID: &str = "gentle.molecular_navigation.open_request.v1";
pub(super) const LINK_COLOR: egui::Color32 = egui::Color32::from_rgb(0, 110, 150);

fn take_navigation_escape(ui: &Ui) -> bool {
    let ctx = ui.ctx();
    if !ui.is_enabled()
        || !ui.input(|i| i.focused && i.key_pressed(egui::Key::Escape))
        || egui::Popup::is_any_open(ctx)
    {
        return false;
    }
    // Hosted windows share input. Don't intercept Escape from a dialog above
    // us, even when the pointer is over an exposed part of this window.
    let layer = ui.layer_id();
    let pointer = ctx.pointer_hover_pos();
    let active = ctx.memory(|m| {
        m.layer_ids()
            .filter(|id| {
                matches!(id.order, egui::Order::Middle | egui::Order::Foreground)
                    && m.areas().is_visible(id)
            })
            .last()
            == Some(layer)
            && pointer.is_none_or(|pos| m.layer_id_at(pos) == Some(layer))
    });
    active && ui.input_mut(|i| i.consume_key(egui::Modifiers::NONE, egui::Key::Escape))
}

fn cartoon_target_label(target: &CartoonNavigationTarget) -> String {
    let name = target
        .feature_id
        .as_ref()
        .or(target.molecule_id.as_ref())
        .unwrap_or(&target.event_id)
        .replace('_', " ");
    let strand = match target.strand {
        Some(CartoonStrand::Top) => "top strand: ",
        Some(CartoonStrand::Bottom) => "bottom strand: ",
        _ => "",
    };
    let relation = match target.relation {
        CartoonRelation::Schematic => "schematic",
        CartoonRelation::BoundRegion => "bound region",
        // Legacy v1 sites did not distinguish the two strand relationships.
        CartoonRelation::Similarity | CartoonRelation::Complementarity if strand.is_empty() => {
            "strand relationship unspecified"
        }
        CartoonRelation::Similarity => "similar sequence",
        CartoonRelation::Complementarity => "complementary sequence",
    };
    format!("{name} · {strand}{relation}")
}

pub(crate) fn diagram_texture(
    ui: &Ui,
    slot: &'static str,
    svg: &str,
) -> Result<egui::TextureHandle, String> {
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
    pub focus: MolecularFocusAddress,
    pub instance: Option<CartoonInstanceDescriptor>,
}

pub(crate) fn request_molecular_navigation_focus(
    ctx: &Context,
    focus: MolecularFocusAddress,
    instance: Option<CartoonInstanceDescriptor>,
) {
    ctx.data_mut(|data| {
        data.insert_temp(
            Id::unique(OPEN_REQUEST_ID),
            MolecularNavigationOpenRequest { focus, instance },
        )
    });
    ctx.request_repaint_of(egui::ViewportId::ROOT);
}

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
enum MolecularViewKind {
    #[default]
    Workflow,
    Specialist,
}

#[derive(Clone, Debug, PartialEq, Eq)]
struct MolecularViewFocus {
    address: MolecularFocusAddress,
    instance: Option<CartoonInstanceDescriptor>,
    active_view: MolecularViewKind,
}

#[derive(Clone, Debug, PartialEq, Eq)]
struct Pick {
    node: String,
    target: Option<String>,
    strand: Option<CartoonStrand>,
}

impl Pick {
    fn node(id: &str) -> Self {
        Self {
            node: id.into(),
            target: None,
            strand: None,
        }
    }

    fn covers(&self, link: &Pick) -> bool {
        self.node == link.node
            && (self.target.is_none()
                || link.target.is_none()
                || (self.target == link.target
                    && (self.strand.is_none() || self.strand == link.strand)))
    }
}

#[derive(Clone, Debug, Default, PartialEq, Eq)]
struct Visit {
    handoff: String,
    picks: Vec<Pick>,
    focus: Option<MolecularViewFocus>,
}

#[derive(Clone, Debug, Default)]
pub(crate) struct MolecularNavigationUiState {
    pub show: bool,
    current: Visit,
    back: Vec<Visit>,
    forward: Vec<Visit>,
    chooser_candidates: Vec<(String, String)>,
    alternatives: Vec<Pick>,
    hover: Vec<Pick>,
    pub(super) project_hover: Option<String>,
    pub(super) hovered_rows: BTreeSet<String>,
    pub(super) linked_rows: BTreeSet<String>,
    menu: Option<(Diagram, Hit)>,
    zoom: Option<f32>,
    show_details: bool,
    center_workflow: bool,
    center_cartoon: bool,
    reveal: Option<Diagram>,
    status: String,
}

impl MolecularNavigationUiState {
    fn show_adjacent_steps(
        &mut self,
        ui: &mut Ui,
        graph: &MolecularOperationProductGraph,
        map: &MolecularNavigationMap,
        selected: &str,
    ) {
        // Only follow edges in the already validated, currently displayed graph.
        // The workflow may have an adjacent step but no mechanism for it.
        ui.horizontal_wrapped(|ui| {
            for edge in &graph.edges {
                let (direction, id) = if edge.to == selected {
                    ("From", &edge.from)
                } else if edge.from == selected {
                    ("To", &edge.to)
                } else {
                    continue;
                };
                let Some(node) = graph.nodes.iter().find(|node| node.id == *id) else {
                    continue;
                };
                let linked = map.binding_for_workflow_node(id).is_some();
                if ui.add_enabled(linked, egui::Button::new(format!("{direction}: {}", node.label)))
                    .on_hover_text(format!("{} · {id}", edge.label))
                    .clicked()
                {
                    self.select(Pick::node(id), ui.input(|input| input.modifiers.shift));
                    self.reveal = Some(Diagram::Workflow);
                }
            }
        });
    }

    fn visit(&mut self, next: Visit) {
        if self.current != next {
            if !self.current.handoff.is_empty() {
                if self.back.len() >= 80 {
                    self.back.remove(0);
                }
                self.back.push(std::mem::take(&mut self.current));
            }
            self.forward.clear();
            self.current = next;
        }
        self.reset_links();
    }

    fn reset_links(&mut self) {
        self.chooser_candidates.clear();
        self.alternatives.clear();
        self.hover.clear();
        self.hovered_rows.clear();
        self.linked_rows.clear();
        self.status.clear();
        self.menu = None;
        self.center_workflow = true;
        self.center_cartoon = true;
        self.reveal = None;
    }

    fn travel(&mut self, forward: bool) {
        let (from, to) = if forward {
            (&mut self.forward, &mut self.back)
        } else {
            (&mut self.back, &mut self.forward)
        };
        if let Some(next) = from.pop() {
            to.push(std::mem::replace(&mut self.current, next));
            self.reset_links();
        }
    }

    fn select(&mut self, pick: Pick, extend: bool) {
        let mut next = self.current.clone();
        next.focus = None;
        if extend {
            if let Some(i) = next.picks.iter().position(|p| p == &pick) {
                next.picks.remove(i);
            } else {
                next.picks.insert(0, pick);
            }
        } else {
            next.picks = vec![pick];
        }
        self.visit(next);
    }

    fn clear(&mut self) {
        self.visit(Visit {
            handoff: self.current.handoff.clone(),
            picks: vec![],
            focus: None,
        });
    }

    fn follow(&mut self, hits: &[Pick], extend: bool) {
        match hits {
            [] => self.status = "Schematic only: no explicit link to a project object.".into(),
            [one] => self.select(one.clone(), extend),
            many => self.alternatives = many.to_vec(),
        }
    }
}

struct EngineMolecularFocusRuntime<'a>(&'a crate::engine::GentleEngine);

impl MolecularFocusRuntime for EngineMolecularFocusRuntime<'_> {
    fn resolve_specialist_row(
        &self,
        address: &MolecularFocusAddress,
        _view: MolecularSpecialistView,
        _row: &MolecularSpecialistRow,
    ) -> MolecularFocusTargetState {
        self.0.resolve_molecular_specialist_row(address)
    }
}

pub(crate) fn restriction_cloning_primer_focus(
    report: &RestrictionCloningPcrHandoffReport,
) -> Option<MolecularFocusAddress> {
    let map = report.workflow_hints.navigation_map.as_deref()?;
    let binding = map.binding_for_workflow_node("operation.pcr_advanced")?;
    Some(MolecularFocusAddress {
        handoff_id: report.report_id.clone(),
        graph_id: map.graph_id.clone(),
        binding_id: binding.binding_id.clone(),
        element: MolecularFocusElement::SpecialistRow {
            view: MolecularSpecialistView::PcrDesigner,
            row: MolecularSpecialistRow::PrimerPair {
                primer_report_id: report.primer_report_id.clone(),
                pair_index: report.pair_index,
            },
        },
        ..MolecularFocusAddress::default()
    })
}

impl GENtleApp {
    fn consume_molecular_navigation_request(&mut self, ctx: &Context) -> bool {
        let request = ctx.data_mut(|data| {
            data.remove_temp::<MolecularNavigationOpenRequest>(Id::unique(OPEN_REQUEST_ID))
        });
        if let Some(request) = request {
            self.open_molecular_navigation_for_focus(request.focus, request.instance);
            // The workflow is hosted in Main, not in the native PCR viewport.
            self.prioritize_focus_viewport(egui::ViewportId::ROOT);
            return true;
        }
        false
    }

    fn open_molecular_navigation_for_focus(
        &mut self,
        focus: MolecularFocusAddress,
        instance: Option<CartoonInstanceDescriptor>,
    ) {
        let resolved = self.engine.read().ok().and_then(|engine| {
            let report = engine
                .get_restriction_cloning_pcr_handoff(&focus.handoff_id)
                .ok()?;
            let graph = report.workflow_hints.operation_product_graph.as_deref()?;
            let map = report.workflow_hints.navigation_map.as_deref()?;
            let focus_resolution =
                resolve_focus_address(map, graph, &focus, &EngineMolecularFocusRuntime(&engine))
                    .ok()?;
            let instance_resolution = engine
                .resolve_restriction_cloning_cartoon_instance(&focus.handoff_id, instance.as_ref());
            Some((focus_resolution, instance_resolution))
        });
        let handoff_id = focus.handoff_id.clone();
        match resolved {
            Some((resolution, instance_resolution))
                if resolution.availability == NavigationAvailability::Available
                    && instance_resolution.status == CartoonInstanceResolutionStatus::Exact =>
            {
                self.molecular_navigation.show = true;
                self.molecular_navigation.visit(Visit {
                    handoff: handoff_id,
                    picks: vec![Pick::node(&resolution.workflow_node_id)],
                    focus: Some(MolecularViewFocus {
                        address: focus,
                        instance,
                        active_view: MolecularViewKind::Workflow,
                    }),
                });
            }
            Some((resolution, instance_resolution)) => {
                self.open_molecular_navigation_for_handoff(&handoff_id, None);
                self.molecular_navigation.status =
                    if resolution.availability != NavigationAvailability::Available {
                        resolution.reason.unwrap_or_else(|| {
                            "The addressed molecular view is unavailable.".into()
                        })
                    } else {
                        instance_resolution.reason
                    };
            }
            None => {
                self.open_molecular_navigation_for_handoff(&handoff_id, None);
                self.molecular_navigation.status =
                    "The addressed handoff, workflow graph or navigation map is unavailable."
                        .into();
            }
        }
    }

    fn open_molecular_specialist_focus(
        &mut self,
        focus: MolecularFocusAddress,
        instance: CartoonInstanceDescriptor,
    ) {
        let mut next = self.molecular_navigation.current.clone();
        next.focus = Some(MolecularViewFocus {
            address: focus,
            instance: Some(instance),
            active_view: MolecularViewKind::Specialist,
        });
        self.molecular_navigation.visit(next);
        self.activate_current_molecular_view();
    }

    fn travel_molecular_navigation(&mut self, forward: bool) {
        self.molecular_navigation.travel(forward);
        self.activate_current_molecular_view();
    }

    fn activate_current_molecular_view(&mut self) {
        let Some(focus) = self.molecular_navigation.current.focus.clone() else {
            return;
        };
        match focus.active_view {
            MolecularViewKind::Workflow => self.molecular_navigation.show = true,
            MolecularViewKind::Specialist => {
                let report = self.engine.read().ok().and_then(|engine| {
                    let instance = engine.resolve_restriction_cloning_cartoon_instance(
                        &focus.address.handoff_id,
                        focus.instance.as_ref(),
                    );
                    (instance.status == CartoonInstanceResolutionStatus::Exact
                        && engine
                            .resolve_molecular_specialist_row(&focus.address)
                            .availability
                            == NavigationAvailability::Available)
                        .then(|| {
                            engine
                                .get_restriction_cloning_pcr_handoff(&focus.address.handoff_id)
                                .ok()
                        })
                        .flatten()
                });
                if let Some(report) = report {
                    self.open_lineage_analysis_artifact(
                        LineageAnalysisKind::RestrictionCloningPcrHandoff,
                        &report.template,
                        &report.report_id,
                    );
                } else {
                    self.molecular_navigation.status =
                        "The saved PCR Designer row or its cartoon instance is unavailable, stale or unverifiable."
                            .into();
                }
            }
        }
    }

    fn molecular_cartoon_instance_resolution(
        &self,
        report_id: &str,
        expected: Option<&CartoonInstanceDescriptor>,
    ) -> CartoonInstanceResolution {
        self.engine.read().map_or_else(
            |_| CartoonInstanceResolution {
                status: CartoonInstanceResolutionStatus::Unavailable,
                reason: "Project is busy; cartoon identity cannot be resolved.".into(),
                rendered_artifact_matches: None,
            },
            |engine| engine.resolve_restriction_cloning_cartoon_instance(report_id, expected),
        )
    }

    fn molecular_navigation_report(&self) -> Result<RestrictionCloningPcrHandoffReport, String> {
        let id = self.molecular_navigation.current.handoff.trim();
        if id.is_empty() {
            return Err("No restriction-cloning handoff selected".into());
        }
        self.engine
            .read()
            .map_err(|_| "Project is busy".to_string())?
            .get_restriction_cloning_pcr_handoff(id)
            .map_err(|error| error.message)
    }

    fn molecular_operation_navigation_bundle(
        &self,
        op_id: &str,
    ) -> Option<(MolecularOperationProductGraph, MolecularNavigationMap)> {
        self.engine.read().ok()?.operation_log_since(0).find_map(|record| {
            (record.result.op_id == op_id).then(|| {
                Some((
                    record
                        .result
                        .molecular_operation_product_graph
                        .as_deref()?
                        .clone(),
                    record.result.molecular_navigation_map.as_deref()?.clone(),
                ))
            })?
        })
    }

    fn navigate_project_target(&mut self, kind: ProjectNavigationKind, record_id: &str) {
        match kind {
            ProjectNavigationKind::OwningHandoff => {
                let node_id = format!("analysis:restriction_cloning_pcr:{}", record_id);
                self.lineage_graph_selected_node_id = Some(node_id);
                self.molecular_navigation.status =
                    format!("Selected owning handoff '{record_id}' in project plan");
            }
            ProjectNavigationKind::SequenceRecord => {
                let node_id = self.engine.read().ok().and_then(|engine| {
                    let state = engine.state();
                    state.sequences.get(record_id)?;
                    state.lineage.seq_to_node.get(record_id).cloned()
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
            ProjectNavigationKind::MaterialRecord => {
                self.molecular_navigation.status =
                    "Material navigation is unavailable for this schematic.".into();
            }
            ProjectNavigationKind::LineageOperation => {
                let owner = self
                    .molecular_navigation_report()
                    .is_ok_and(|report| report.op_id.as_deref() == Some(record_id))
                    || (self.molecular_navigation.current.handoff == record_id
                        && self
                            .molecular_operation_navigation_bundle(record_id)
                            .is_some());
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

    fn render_navigation_binding(
        &mut self,
        ui: &mut Ui,
        binding: &MolecularNavigationBinding,
        pick: &Pick,
    ) {
        ui.small(&binding.workflow_node_id);
        ui.horizontal_wrapped(|ui| {
            for target in &binding.project_targets {
                let label = match target.kind {
                    ProjectNavigationKind::OwningHandoff => "Show handoff in project plan",
                    ProjectNavigationKind::LineageOperation => "Show owning operation",
                    ProjectNavigationKind::SequenceRecord => "Show sequence record",
                    ProjectNavigationKind::MaterialRecord => "Show material record",
                };
                if target.availability == NavigationAvailability::Available
                    && let Some(id) = target.record_id.as_deref()
                {
                    if ui.button(label).on_hover_text(id).clicked() {
                        self.navigate_project_target(target.kind, id);
                    }
                    if target.kind == ProjectNavigationKind::SequenceRecord {
                        ui.monospace(id);
                    }
                } else {
                    ui.add_enabled(false, egui::Button::new(label));
                }
            }
        });
        ui.horizontal_wrapped(|ui| {
            for target in &binding.cartoon_targets {
                if target.availability != NavigationAvailability::Available {
                    ui.small(format!(
                        "Mechanism unavailable: {}",
                        target.reason.as_deref().unwrap_or("missing link")
                    ));
                    continue;
                }
                let selected = pick.target.as_ref() == Some(&target.target_id);
                let label = cartoon_target_label(target);
                if ui.selectable_label(selected, label).clicked() {
                    self.molecular_navigation.select(
                        Pick {
                            node: pick.node.clone(),
                            target: Some(target.target_id.clone()),
                            strand: if selected {
                                pick.strand.or(target.strand)
                            } else {
                                target.strand
                            },
                        },
                        ui.input(|input| input.modifiers.shift),
                    );
                }
                if selected {
                    ui.small(format!(
                        "Event: {} · molecule: {} · strand: {}",
                        target.event_id,
                        target.molecule_id.as_deref().unwrap_or("not specified"),
                        match pick.strand.or(target.strand) {
                            Some(CartoonStrand::Top) => "top",
                            Some(CartoonStrand::Bottom) => "bottom",
                            Some(CartoonStrand::Both) => "both",
                            None => "not specified",
                        }
                    ));
                }
            }
        });
    }

    fn sync_molecular_selection(
        &mut self,
        map: &MolecularNavigationMap,
        hovered: Vec<Pick>,
        ctx: &Context,
    ) {
        let nav = &mut self.molecular_navigation;
        let Ok(engine) = self.engine.read() else {
            return;
        };
        let row_for = |pick: &Pick| {
            let binding = map.binding_for_workflow_node(&pick.node)?;
            let available = |kind| {
                binding
                    .project_targets
                    .iter()
                    .find(|t| t.kind == kind && t.availability == NavigationAvailability::Available)
                    .and_then(|t| t.record_id.as_ref())
            };
            if let Some(id) = available(ProjectNavigationKind::SequenceRecord) {
                if !engine.state().sequences.contains_key(id) {
                    return None;
                }
                return engine.state().lineage.seq_to_node.get(id).cloned();
            }
            available(ProjectNavigationKind::OwningHandoff)
                .filter(|id| *id == &map.handoff_id)
                .map(|id| format!("analysis:restriction_cloning_pcr:{id}"))
        };
        let mut hover = hovered;
        if let Some(row) = nav.project_hover.as_ref() {
            for binding in &map.bindings {
                let pick = Pick::node(&binding.workflow_node_id);
                if row_for(&pick).as_ref() == Some(row) {
                    hover.push(pick);
                }
            }
        }
        if nav.hover != hover {
            nav.hover = hover;
            nav.hovered_rows = nav.hover.iter().filter_map(row_for).collect();
            ctx.request_repaint();
        }
        // A linked row is a preview, not the subject of the next project action.
        let linked_rows = nav.current.picks.iter().filter_map(row_for).collect();
        if nav.linked_rows != linked_rows {
            nav.linked_rows = linked_rows;
            ctx.request_repaint();
        }
    }

    fn navigation_toolbar(&mut self, ui: &mut Ui) {
        let mut travel = None;
        {
            let nav = &mut self.molecular_navigation;
            ui.horizontal_wrapped(|ui| {
                if ui
                    .add_enabled(!nav.back.is_empty(), egui::Button::new("Back"))
                    .clicked()
                {
                    travel = Some(false);
                }
                if ui
                    .add_enabled(!nav.forward.is_empty(), egui::Button::new("Forward"))
                    .clicked()
                {
                    travel = Some(true);
                }
                if ui.button("Clear selection").clicked()
                    || (!nav.current.picks.is_empty() && take_navigation_escape(ui))
                {
                    nav.clear();
                }
                let old_zoom = nav.zoom;
                let mut pct = nav.zoom.unwrap_or(1.0) * 100.0;
                if ui
                    .add(
                        egui::Slider::new(&mut pct, 60.0..=250.0)
                            .suffix("%")
                            .text("Diagram zoom"),
                    )
                    .changed()
                {
                    nav.zoom = Some(pct / 100.0);
                }
                if ui.button("100%").clicked() {
                    nav.zoom = None;
                }
                if old_zoom != nav.zoom {
                    nav.center_workflow = true;
                    nav.center_cartoon = true;
                }
            });
        }
        if let Some(forward) = travel {
            self.travel_molecular_navigation(forward);
        }
    }

    fn render_molecular_navigation_contents(&mut self, ui: &mut Ui, page_height: f32) {
        if !self.molecular_navigation.chooser_candidates.is_empty() {
            ui.heading("Choose a molecular workflow match");
            ui.label("This project target belongs to more than one saved handoff. No match is chosen from labels or recency.");
            let candidates = self.molecular_navigation.chooser_candidates.clone();
            if !self.molecular_navigation.current.handoff.is_empty()
                && ui.button("Cancel").clicked()
            {
                self.molecular_navigation.reset_links();
                return;
            }
            for (handoff_id, node_id) in candidates {
                if ui.button(format!("{handoff_id} · {node_id}")).clicked() {
                    self.open_molecular_navigation_for_handoff(&handoff_id, Some(node_id));
                }
            }
            return;
        }
        let current_id = self.molecular_navigation.current.handoff.clone();
        if let Some((graph, map)) = self.molecular_operation_navigation_bundle(&current_id) {
            self.render_operation_navigation_contents(ui, page_height, &graph, &map);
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
        if map.handoff_id != report.report_id
            || map.handoff_id != self.molecular_navigation.current.handoff
            || map
                .bindings
                .iter()
                .flat_map(|b| &b.project_targets)
                .any(|t| {
                    t.kind == ProjectNavigationKind::OwningHandoff
                        && t.availability == NavigationAvailability::Available
                        && t.record_id.as_ref() != Some(&report.report_id)
                })
        {
            ui.label("The navigation map belongs to a different handoff. Links unavailable.");
            return;
        }
        if let Err(message) = map.validate(graph) {
            ui.colored_label(
                egui::Color32::RED,
                format!("Invalid navigation map: {message}"),
            );
            return;
        }
        if self.molecular_navigation.current.picks.iter().any(|pick| {
            map.binding_for_workflow_node(&pick.node)
                .is_none_or(|binding| {
                    pick.target.as_ref().is_some_and(|id| {
                        !binding.cartoon_targets.iter().any(|t| {
                            &t.target_id == id
                                && t.availability == NavigationAvailability::Available
                        })
                    })
                })
        }) {
            self.molecular_navigation.current.picks.clear();
            self.molecular_navigation.reset_links();
            self.molecular_navigation.status = "The saved selection is no longer available.".into();
        }
        let specialist_focus = restriction_cloning_primer_focus(&report);
        let expected_instance = self
            .molecular_navigation
            .current
            .focus
            .as_ref()
            .and_then(|focus| focus.instance.as_ref());
        let current_instance = self.engine.read().ok().and_then(|engine| {
            engine
                .restriction_cloning_cartoon_instance_descriptor(&report.report_id)
                .ok()
        });
        let instance_resolution = self.molecular_cartoon_instance_resolution(
            &report.report_id,
            expected_instance.or(current_instance.as_ref()),
        );
        let instance_for_transition = (instance_resolution.status
            == CartoonInstanceResolutionStatus::Exact)
            .then(|| expected_instance.cloned().or(current_instance.clone()))
            .flatten();
        let instance_status = match instance_resolution.status {
            CartoonInstanceResolutionStatus::Exact => "Exact",
            CartoonInstanceResolutionStatus::Stale => "Stale",
            CartoonInstanceResolutionStatus::Unavailable => "Unavailable",
            CartoonInstanceResolutionStatus::LegacyUnverifiable => "Legacy/unverifiable",
            CartoonInstanceResolutionStatus::Ambiguous => "Ambiguous",
        };
        let specialist_available = specialist_focus.as_ref().is_some_and(|focus| {
            instance_for_transition.is_some()
                && self.engine.read().is_ok_and(|engine| {
                    engine.resolve_molecular_specialist_row(focus).availability
                        == NavigationAvailability::Available
                })
        });
        let compact = page_height < 700.0 || ui.available_width() < 900.0;
        let open_specialist = ui.horizontal_wrapped(|ui| {
            if compact {
                ui.toggle_value(&mut self.molecular_navigation.show_details, "Nodes & details");
            }
            let open = ui
                .add_enabled(
                    specialist_available,
                    egui::Button::new("Open saved PCR handoff"),
                )
                .on_hover_text(
                    "Open the exact stored primer-pair row in PCR Designer; never substitute a newer preview",
                )
                .clicked();
            ui.small("Plan only").on_hover_text(
                "Navigation never executes a step or creates a vial.",
            );
            ui.small(format!("Cartoon instance: {instance_status}"))
                .on_hover_text(&instance_resolution.reason);
            open
        }).inner;
        if instance_for_transition.is_none() {
            ui.small(&instance_resolution.reason);
        }
        if open_specialist {
            let focus = specialist_focus.expect("enabled only for a resolved specialist focus");
            let instance = instance_for_transition
                .expect("enabled only for an exact cartoon instance");
            self.open_molecular_specialist_focus(focus, instance);
        }
        let nav = &mut self.molecular_navigation;
        let mut hovered = Vec::new();
        if !compact || nav.show_details {
            ui.small(format!("Handoff {} · graph {}", map.handoff_id, map.graph_id));
            ui.horizontal_wrapped(|ui| {
                for node in &graph.nodes {
                    let selected = nav.current.picks.iter().any(|pick| pick.node == node.id);
                    let response = ui
                        .selectable_label(selected, &node.label)
                        .on_hover_text(&node.id);
                    if response.hovered() {
                        hovered.push(Pick::node(&node.id));
                    }
                    if response.clicked() {
                        nav.select(
                            Pick::node(&node.id),
                            ui.input(|input| input.modifiers.shift),
                        );
                    }
                }
            });
        }
        let (workflow_height, cartoon_height) = if compact {
            (
                (page_height * 0.34).clamp(126.0, 260.0),
                (page_height * 0.49).clamp(190.0, 420.0),
            )
        } else {
            ((page_height * 0.32).min(480.0), (page_height * 0.40).min(560.0))
        };
        let selected_ids = nav.current.picks.iter().map(|p| p.node.clone()).collect();
        let (workflow, boxes) =
            gentle_render::molecular_workflow::render_workflow_with_regions(graph, &selected_ids);
        let nodes: Vec<_> = graph
            .nodes
            .iter()
            .map(|node| Hit {
                bounds: boxes[&node.id],
                feature: false,
                label: node.label.clone(),
                links: vec![Pick::node(&node.id)],
                linked_parent: None,
            })
            .collect();
        Diagram::Workflow.show(ui, nav, &workflow, &nodes, workflow_height, &mut hovered);

        let spec = gentle_render::protocol_cartoon::protocol_cartoon_spec_for_kind(
            &gentle_protocol::ProtocolCartoonKind::PcrAssayPairWithTail,
        );
        let mut targets = Vec::new();
        for pick in &nav.current.picks {
            if let Some(binding) = map.binding_for_workflow_node(&pick.node) {
                for target in &binding.cartoon_targets {
                    if target.availability == NavigationAvailability::Available
                        && target.cartoon_id == spec.id
                        && pick
                            .target
                            .as_ref()
                            .is_none_or(|id| *id == target.target_id)
                    {
                        let mut target = target.clone();
                        target.strand = pick.strand.or(target.strand);
                        targets.push(target);
                    }
                }
            }
        }
        if nav.current.picks.is_empty() || !targets.is_empty() {
            ui.horizontal_wrapped(|ui| {
                ui.heading("PCR mechanism");
                ui.small(
                    "Schematic · Example lengths, not project coordinates. Shift-click to compare.",
                );
            });
            let (svg, regions) = render_cartoon_with_regions(&spec, &targets);
            let hits = Hit::cartoon_regions(&regions, &spec.id, map);
            if targets
                .iter()
                .any(|t| !regions.iter().any(|r| r.matches(&spec.id, t)))
            {
                ui.label("The selected target has no exact region in this schematic.");
            }
            Diagram::Mechanism.show(ui, nav, &svg, &hits, cartoon_height, &mut hovered);
        } else {
            ui.small("No linked PCR illustration for this selection. Clear selection to browse the schematic.");
        }
        if !nav.alternatives.is_empty() {
            ui.strong("Choose a workflow link");
            for link in nav.alternatives.clone() {
                if ui
                    .button(format!(
                        "{} · {}",
                        link.node,
                        link.target.as_deref().unwrap_or_default()
                    ))
                    .clicked()
                {
                    nav.select(link, false);
                }
            }
        }
        let picks = nav.current.picks.clone();
        self.sync_molecular_selection(map, hovered, ui.ctx());
        if !picks.is_empty() {
            ui.separator();
            ui.heading("Selection inspector");
            if self.molecular_navigation.linked_rows.is_empty() {
                ui.small("No linked project row is available for this selection.");
            }
        }
        for pick in picks {
            if let Some(binding) = map.binding_for_workflow_node(&pick.node) {
                ui.push_id(
                    (&pick.node, &pick.target, format!("{:?}", pick.strand)),
                    |ui| {
                        if let Some(node) = graph.nodes.iter().find(|n| n.id == pick.node) {
                            ui.strong(format!("{} · {}", node.label, node.claim_status.label()));
                            if let Some(product) = &node.product {
                                ui.small(product.binding_status.label());
                            }
                        }
                        self.molecular_navigation.show_adjacent_steps(ui, graph, map, &pick.node);
                        self.render_navigation_binding(ui, binding, &pick);
                    },
                );
            }
        }
    }

    fn render_operation_navigation_contents(
        &mut self,
        ui: &mut Ui,
        page_height: f32,
        graph: &MolecularOperationProductGraph,
        map: &MolecularNavigationMap,
    ) {
        if map.handoff_id != self.molecular_navigation.current.handoff {
            ui.label("The navigation map belongs to a different operation. Links unavailable.");
            return;
        }
        if let Err(message) = map.validate(graph) {
            ui.colored_label(
                egui::Color32::RED,
                format!("Invalid navigation map: {message}"),
            );
            return;
        }
        if self.molecular_navigation.current.picks.iter().any(|pick| {
            map.binding_for_workflow_node(&pick.node).is_none()
                || pick.target.as_ref().is_some_and(|id| {
                    map.binding_for_workflow_node(&pick.node).is_none_or(|binding| {
                        !binding.cartoon_targets.iter().any(|target| {
                            target.target_id == *id
                                && target.availability == NavigationAvailability::Available
                        })
                    })
                })
        }) {
            self.molecular_navigation.current.picks.clear();
            self.molecular_navigation.reset_links();
            self.molecular_navigation.status = "The saved selection is no longer available.".into();
        }

        ui.horizontal_wrapped(|ui| {
            ui.heading(&graph.title);
            ui.small("Stored operation DAG · sequence records, not physical material");
        });
        ui.small(&graph.summary);
        let nav = &mut self.molecular_navigation;
        let mut hovered = Vec::new();
        ui.small(format!("Operation {} · graph {}", map.handoff_id, map.graph_id));
        ui.horizontal_wrapped(|ui| {
            for node in &graph.nodes {
                let selected = nav.current.picks.iter().any(|pick| pick.node == node.id);
                let response = ui
                    .selectable_label(selected, &node.label)
                    .on_hover_text(&node.id);
                if response.hovered() {
                    hovered.push(Pick::node(&node.id));
                }
                if response.clicked() {
                    nav.select(
                        Pick::node(&node.id),
                        ui.input(|input| input.modifiers.shift),
                    );
                }
            }
        });
        let selected_ids = nav.current.picks.iter().map(|pick| pick.node.clone()).collect();
        let (workflow, boxes) =
            gentle_render::molecular_workflow::render_workflow_with_regions(graph, &selected_ids);
        let nodes: Vec<_> = graph
            .nodes
            .iter()
            .map(|node| Hit {
                bounds: boxes[&node.id],
                feature: false,
                label: node.label.clone(),
                links: vec![Pick::node(&node.id)],
                linked_parent: None,
            })
            .collect();
        Diagram::Workflow.show(
            ui,
            nav,
            &workflow,
            &nodes,
            (page_height * 0.58).clamp(240.0, 620.0),
            &mut hovered,
        );
        ui.small("No persisted node-to-mechanism-region binding is available for this executed Gibson operation; links are unavailable rather than inferred.");
        if !nav.alternatives.is_empty() {
            ui.strong("Choose a workflow link");
            for link in nav.alternatives.clone() {
                if ui.button(&link.node).clicked() {
                    nav.select(link, false);
                }
            }
        }
        let picks = nav.current.picks.clone();
        self.sync_molecular_selection(map, hovered, ui.ctx());
        if !picks.is_empty() {
            ui.separator();
            ui.heading("Selection inspector");
        }
        for pick in picks {
            if let Some(binding) = map.binding_for_workflow_node(&pick.node) {
                ui.push_id(&pick.node, |ui| {
                    if let Some(node) = graph.nodes.iter().find(|node| node.id == pick.node) {
                        ui.strong(format!("{} · {}", node.label, node.claim_status.label()));
                        ui.small(&node.description);
                        if let Some(product) = &node.product {
                            ui.small(product.binding_status.label());
                        }
                    }
                    self.molecular_navigation
                        .show_adjacent_steps(ui, graph, map, &pick.node);
                    self.render_navigation_binding(ui, binding, &pick);
                });
            }
        }
    }

    pub(super) fn render_molecular_navigation_dialog(&mut self, ctx: &Context) {
        let requested = self.consume_molecular_navigation_request(ctx);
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
        if requested {
            ctx.move_to_top(egui::LayerId::new(egui::Order::Middle, spec.stable_id));
        }
        crate::egui_compat::show_hosted_window(ctx, &spec, &mut open, |ui| {
            self.render_molecular_navigation_page(ui, requested);
        });
        self.molecular_navigation.show = open;
    }

    fn render_molecular_navigation_page(&mut self, ui: &mut Ui, requested: bool) {
        super::help_topics::button(ui, super::HelpTopic::MolecularWorkflow);
        self.navigation_toolbar(ui);
        if !self.molecular_navigation.status.is_empty() {
            ui.small(&self.molecular_navigation.status);
        }
        let page_height = ui.available_height();
        let mut page = egui::ScrollArea::vertical()
            .id_salt("molecular_navigation_page")
            .auto_shrink([false, false]);
        if requested {
            page = page.vertical_scroll_offset(0.0);
        }
        page.show(ui, |ui| self.render_molecular_navigation_contents(ui, page_height));
    }

    pub(super) fn follow_molecular_lineage_row(&mut self, row: &super::LineageRow) {
        if !self.molecular_navigation.show {
            return;
        }
        if let Some((LineageAnalysisKind::RestrictionCloningPcrHandoff, _, id)) =
            Self::lineage_analysis_open_payload(row)
        {
            self.open_molecular_navigation_for_handoff(&id, None);
        } else if row.kind == super::LineageNodeKind::Sequence {
            self.open_molecular_navigation_for_project_record(
                ProjectNavigationKind::SequenceRecord,
                &row.seq_id,
            );
        }
    }

    pub(crate) fn open_molecular_navigation_for_handoff(
        &mut self,
        handoff_id: &str,
        node_id: Option<String>,
    ) {
        self.molecular_navigation.show = true;
        self.molecular_navigation.visit(Visit {
            handoff: handoff_id.to_owned(),
            picks: node_id.as_deref().map(Pick::node).into_iter().collect(),
            focus: None,
        });
    }

    pub(crate) fn open_molecular_navigation_for_operation(
        &mut self,
        op_id: &str,
        node_id: Option<String>,
    ) -> bool {
        if self.molecular_operation_navigation_bundle(op_id).is_none() {
            return false;
        }
        self.molecular_navigation.show = true;
        self.molecular_navigation.visit(Visit {
            handoff: op_id.to_owned(),
            picks: node_id.as_deref().map(Pick::node).into_iter().collect(),
            focus: None,
        });
        true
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
                        let (Some(map), Some(graph)) = (
                            report.workflow_hints.navigation_map.as_deref(),
                            report.workflow_hints.operation_product_graph.as_deref(),
                        ) else {
                            return Vec::new();
                        };
                        if map.handoff_id != summary.report_id || map.validate(graph).is_err() {
                            return Vec::new();
                        }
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
                self.molecular_navigation.reset_links();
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
    fn exact_saved_focus_opens_pcr_node_and_history_restores_the_same_address() {
        let (mut app, _) = workflow_app();
        let report = app.molecular_navigation_report().unwrap();
        let focus = restriction_cloning_primer_focus(&report).unwrap();
        let snapshot = |app: &GENtleApp| {
            let engine = app.engine.read().unwrap();
            serde_json::to_value((
                engine.state(),
                engine.history_summary(),
                engine.operation_log(),
                engine.mutation_revision(),
                engine.execution_revision(),
            ))
            .unwrap()
        };
        let before = snapshot(&app);
        let previous_subject = app.capture_palette_subject().context;
        let ctx = Context::default();
        let instance = app
            .engine
            .read()
            .unwrap()
            .restriction_cloning_cartoon_instance_descriptor(&report.report_id)
            .unwrap();
        request_molecular_navigation_focus(&ctx, focus.clone(), Some(instance.clone()));
        app.consume_molecular_navigation_request(&ctx);
        assert_eq!(app.molecular_navigation.current.handoff, report.report_id);
        assert_eq!(
            app.molecular_navigation
                .current
                .picks
                .first()
                .map(|p| p.node.as_str()),
            Some("operation.pcr_advanced")
        );
        assert_eq!(
            app.molecular_navigation
                .current
                .focus
                .as_ref()
                .map(|value| (&value.address, value.instance.as_ref(), value.active_view)),
            Some((&focus, Some(&instance), MolecularViewKind::Workflow))
        );
        app.molecular_navigation
            .select(Pick::node("product.template"), false);
        assert!(app.molecular_navigation.current.focus.is_none());
        app.molecular_navigation.travel(false);
        assert_eq!(
            app.molecular_navigation
                .current
                .focus
                .as_ref()
                .map(|value| &value.address),
            Some(&focus)
        );
        app.open_molecular_specialist_focus(focus.clone(), instance.clone());
        assert_eq!(
            app.molecular_navigation
                .current
                .focus
                .as_ref()
                .map(|value| (&value.address, value.instance.as_ref(), value.active_view)),
            Some((&focus, Some(&instance), MolecularViewKind::Specialist))
        );
        app.travel_molecular_navigation(false);
        assert_eq!(
            app.molecular_navigation
                .current
                .focus
                .as_ref()
                .map(|value| (&value.address, value.instance.as_ref(), value.active_view)),
            Some((&focus, Some(&instance), MolecularViewKind::Workflow))
        );
        app.travel_molecular_navigation(true);
        assert_eq!(
            app.molecular_navigation
                .current
                .focus
                .as_ref()
                .map(|value| (&value.address, value.instance.as_ref(), value.active_view)),
            Some((&focus, Some(&instance), MolecularViewKind::Specialist))
        );
        assert_eq!(app.capture_palette_subject().context, previous_subject);
        let after = snapshot(&app);
        assert_eq!(before, after, "navigation must not mutate project data");
    }

    #[test]
    fn stale_saved_focus_fails_closed_without_selecting_a_nearby_row() {
        let (mut app, _) = workflow_app();
        let report = app.molecular_navigation_report().unwrap();
        let mut focus = restriction_cloning_primer_focus(&report).unwrap();
        let MolecularFocusElement::SpecialistRow {
            row: MolecularSpecialistRow::PrimerPair { pair_index, .. },
            ..
        } = &mut focus.element
        else {
            unreachable!()
        };
        *pair_index += 1;
        let ctx = Context::default();
        let instance = app
            .engine
            .read()
            .unwrap()
            .restriction_cloning_cartoon_instance_descriptor(&report.report_id)
            .unwrap();
        request_molecular_navigation_focus(&ctx, focus, Some(instance));
        app.consume_molecular_navigation_request(&ctx);
        assert!(app.molecular_navigation.current.picks.is_empty());
        assert!(app.molecular_navigation.current.focus.is_none());
        assert!(
            app.molecular_navigation
                .status
                .contains("no longer matches")
        );
    }

    #[test]
    fn legacy_focus_without_instance_descriptor_is_unverifiable_and_does_not_link() {
        let (mut app, _) = workflow_app();
        let report = app.molecular_navigation_report().unwrap();
        let focus = restriction_cloning_primer_focus(&report).unwrap();
        let before = serde_json::to_value(app.engine.read().unwrap().state()).unwrap();
        let ctx = Context::default();
        request_molecular_navigation_focus(&ctx, focus, None);
        app.consume_molecular_navigation_request(&ctx);
        assert!(app.molecular_navigation.current.picks.is_empty());
        assert!(app.molecular_navigation.current.focus.is_none());
        assert!(
            app.molecular_navigation
                .status
                .contains("versioned cartoon instance")
        );
        assert_eq!(
            serde_json::to_value(app.engine.read().unwrap().state()).unwrap(),
            before
        );
    }

    #[test]
    fn stale_cartoon_instance_descriptor_never_opens_a_nearby_view() {
        let (mut app, _) = workflow_app();
        let report = app.molecular_navigation_report().unwrap();
        let focus = restriction_cloning_primer_focus(&report).unwrap();
        let mut instance = app
            .engine
            .read()
            .unwrap()
            .restriction_cloning_cartoon_instance_descriptor(&report.report_id)
            .unwrap();
        instance.semantic_fingerprint_sha256 = format!("sha256:{}", "0".repeat(64));
        let before = serde_json::to_value(app.engine.read().unwrap().state()).unwrap();
        assert_eq!(
            app.engine
                .read()
                .unwrap()
                .resolve_restriction_cloning_cartoon_instance(
                    &report.report_id,
                    Some(&instance),
                )
                .status,
            CartoonInstanceResolutionStatus::Stale
        );
        let ctx = Context::default();
        request_molecular_navigation_focus(&ctx, focus, Some(instance));
        app.consume_molecular_navigation_request(&ctx);
        assert!(app.molecular_navigation.current.picks.is_empty());
        assert!(app.molecular_navigation.current.focus.is_none());
        assert!(app.molecular_navigation.status.contains("addressed instance"));
        assert_eq!(
            serde_json::to_value(app.engine.read().unwrap().state()).unwrap(),
            before
        );
    }

    pub(super) fn workflow_app() -> (GENtleApp, String) {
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
    fn workflow_adjacent_steps_follow_both_saved_branches_without_inventing_a_cartoon() {
        let (mut app, _) = workflow_app();
        let report = app.molecular_navigation_report().unwrap();
        let graph = report.workflow_hints.operation_product_graph.as_deref().unwrap();
        let map = report.workflow_hints.navigation_map.as_deref().unwrap();
        let revision = app.engine.read().unwrap().mutation_revision();
        let nav = &mut app.molecular_navigation;
        let ctx = Context::default();
        let click = |nav: &mut MolecularNavigationUiState, direction: &str, target: &str| {
            let from = nav.current.picks[0].node.clone();
            let label = &graph.nodes.iter().find(|n| n.id == target).unwrap().label;
            let wanted = format!("{direction}: {label}");
            let mut frame = |events| ctx.run_ui(egui::RawInput {
                events, ..Default::default()
            }, |ui| nav.show_adjacent_steps(ui, graph, map, &from));
            let output = frame(vec![]);
            let pos = output.shapes.iter().find_map(|s| match &s.shape {
                egui::Shape::Text(t) if t.galley.text() == wanted => Some(t.visual_bounding_rect().center()),
                _ => None,
            }).unwrap_or_else(|| panic!("missing {wanted} from {from}"));
            output.drop_without_applying_deltas();
            let button = |pressed| egui::Event::PointerButton {
                pos, pressed, button: egui::PointerButton::Primary, modifiers: Default::default(),
            };
            frame(vec![egui::Event::PointerMoved(pos), button(true)]).drop_without_applying_deltas();
            frame(vec![button(false)]).drop_without_applying_deltas();
            assert_eq!(nav.current.picks, [Pick::node(target)]);
        };
        for (input, digest, fragment) in [
            ("product.tailed_amplicon", "operation.digest_insert", "product.insert_fragment"),
            ("product.destination_vector", "operation.digest_vector", "product.vector_fragment"),
        ] {
            nav.select(Pick::node(input), false);
            click(nav, "To", digest);
            assert!(map.binding_for_workflow_node(digest).unwrap().cartoon_targets.iter()
                .all(|t| t.availability == NavigationAvailability::Unavailable));
            click(nav, "To", fragment);
            click(nav, "To", "operation.ligation");
            click(nav, "From", fragment);
            click(nav, "From", digest);
            nav.travel(false);
            assert_eq!(nav.current.picks, [Pick::node(fragment)]);
            nav.travel(true);
            assert_eq!(nav.current.picks, [Pick::node(digest)]);
        }
        assert_eq!(app.engine.read().unwrap().mutation_revision(), revision);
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

    #[test]
    fn escape_belongs_to_the_active_window_and_never_clears_the_project_subject() {
        use crate::egui_compat::{HostedWindowSpec, show_hosted_window};

        for other_open in [true, false] {
            let (mut app, _) = workflow_app();
            app.lineage_graph_selected_node_id = Some("n_tpl".into());
            let ctx = Context::default();
            let mut other_received_escape = false;
            let other = HostedWindowSpec::new(
                "Second dialog",
                Id::unique("second_dialog"),
                Vec2::new(300., 200.),
                Vec2::new(160., 120.),
            )
            .foreground(true);
            for press in [false, false, true] {
                let mut input = egui::RawInput {
                    screen_rect: Some(egui::Rect::from_min_size(
                        egui::Pos2::ZERO,
                        Vec2::new(1500., 1200.),
                    )),
                    ..Default::default()
                };
                if press {
                    input.events.push(egui::Event::Key {
                        key: egui::Key::Escape,
                        physical_key: None,
                        pressed: true,
                        repeat: false,
                        modifiers: Default::default(),
                    });
                }
                ctx.run_ui(input, |ui| {
                    app.render_molecular_navigation_dialog(ui.ctx());
                    if other_open {
                        let mut open = true;
                        show_hosted_window(ui.ctx(), &other, &mut open, |ui| {
                            other_received_escape |= ui.input_mut(|i| {
                                i.consume_key(egui::Modifiers::NONE, egui::Key::Escape)
                            });
                        });
                    }
                })
                .drop_without_applying_deltas();
            }
            assert_eq!(other_received_escape, other_open);
            assert_eq!(
                app.molecular_navigation.current.picks.is_empty(),
                !other_open
            );
            assert_eq!(app.lineage_graph_selected_node_id.as_deref(), Some("n_tpl"));
        }
    }

    #[test]
    fn following_a_handoff_or_clearing_its_preview_preserves_the_clicked_lineage_row() {
        let (mut app, _) = workflow_app();
        app.refresh_lineage_cache_if_needed();
        let row = app
            .lineage_rows
            .iter()
            .find(|row| row.origin == "RestrictionCloningPcrHandoff")
            .unwrap()
            .clone();
        let report = app.molecular_navigation_report().unwrap();
        let map = report.workflow_hints.navigation_map.as_deref().unwrap();
        let ctx = Context::default();
        app.lineage_graph_selected_node_id = Some(row.node_id.clone());
        app.follow_molecular_lineage_row(&row);
        app.sync_molecular_selection(map, vec![], &ctx);
        assert_eq!(app.molecular_navigation.current.handoff, report.report_id);
        assert!(app.molecular_navigation.current.picks.is_empty());
        assert_eq!(
            app.lineage_graph_selected_node_id.as_ref(),
            Some(&row.node_id)
        );
        app.molecular_navigation.travel(false);
        app.sync_molecular_selection(map, vec![], &ctx);
        assert!(!app.molecular_navigation.linked_rows.is_empty());
        assert_eq!(
            app.lineage_graph_selected_node_id.as_ref(),
            Some(&row.node_id)
        );
        app.molecular_navigation.clear();
        app.sync_molecular_selection(map, vec![], &ctx);
        assert!(app.molecular_navigation.linked_rows.is_empty());
        assert_eq!(app.lineage_graph_selected_node_id, Some(row.node_id));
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
            |ui| app.render_molecular_navigation_page(ui, false),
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
    fn designer_return_raises_main_once_and_keeps_both_diagrams_visible() {
        let (mut app, _) = workflow_app();
        let report = app.molecular_navigation_report().unwrap();
        let focus = restriction_cloning_primer_focus(&report).unwrap();
        let instance = app.engine.read().unwrap()
            .restriction_cloning_cartoon_instance_descriptor(&report.report_id)
            .unwrap();
        let ctx = Context::default();
        let frame = |app: &mut GENtleApp| {
            ctx.run_ui(
                egui::RawInput {
                    screen_rect: Some(egui::Rect::from_min_size(
                        egui::Pos2::ZERO, Vec2::new(800.0, 600.0),
                    )),
                    max_texture_side: Some(8192),
                    ..Default::default()
                },
                |ui| app.render_molecular_navigation_dialog(ui.ctx()),
            )
        };
        app.molecular_navigation.zoom = Some(0.6);
        for already_open in [false, true] {
            app.molecular_navigation.show = already_open;
            app.pending_focus_viewports.clear();
            app.queue_focus_viewport(GENtleApp::pcr_design_viewport_id());
            request_molecular_navigation_focus(&ctx, focus.clone(), Some(instance.clone()));
            frame(&mut app).drop_without_applying_deltas();
            assert!(app.molecular_navigation.show);
            assert_eq!(app.pending_focus_viewports.last(), Some(&egui::ViewportId::ROOT));
            app.pending_focus_viewports.clear();
            let output = frame(&mut app);
            assert!(app.pending_focus_viewports.is_empty(), "ordinary repaint stole focus");
            let panes: Vec<_> = output.shapes.iter().filter_map(|s| {
                (s.shape.texture_id() != egui::TextureId::default())
                    .then(|| s.shape.visual_bounding_rect().intersect(s.clip_rect))
            }).collect();
            assert_eq!(panes.len(), 2, "{panes:?}");
            assert!(panes[0].height() >= 125.0, "{panes:?}");
            assert!(panes[1].height() >= 185.0, "cartoon collapsed: {panes:?}");
            assert!(panes[0].bottom() <= panes[1].top(), "{panes:?}");
        }
    }

    #[test]
    fn workflow_box_click_selects_the_vector_without_inventing_a_mechanism() {
        let (mut app, _) = workflow_app();
        app.molecular_navigation.clear();
        let report = app.molecular_navigation_report().unwrap();
        let graph = report
            .workflow_hints
            .operation_product_graph
            .as_deref()
            .unwrap();
        let (_, boxes) = gentle_render::molecular_workflow::render_workflow_with_regions(
            graph,
            &BTreeSet::new(),
        );
        let [x, y, w, h] = boxes["product.destination_vector"];
        let ctx = Context::default();
        let size = Vec2::new(1500.0, 1200.0);
        let (_, uploads) = paint(&ctx, &mut app, size, vec![]);
        let (frame, _) = paint(&ctx, &mut app, size, vec![]);
        let pos = image_rect(&frame, uploads[0].0).min + Vec2::new(x + w * 0.5, y + h * 0.5);
        let button = |pressed| egui::Event::PointerButton {
            pos,
            button: egui::PointerButton::Primary,
            pressed,
            modifiers: Default::default(),
        };
        let _ = paint(
            &ctx,
            &mut app,
            size,
            vec![egui::Event::PointerMoved(pos), button(true)],
        );
        let (frame, _) = paint(&ctx, &mut app, size, vec![button(false)]);
        assert_eq!(
            app.molecular_navigation.current.picks,
            vec![Pick::node("product.destination_vector")]
        );
        assert!(
            frame
                .shapes
                .iter()
                .any(|s| matches!(&s.shape, egui::Shape::Text(t)
            if t.galley.text().starts_with("No linked PCR illustration")))
        );
    }

    #[test]
    fn cartoon_preview_preserves_text_and_panel_geometry_at_sixty_percent() {
        let spec = gentle_render::protocol_cartoon::protocol_cartoon_spec_for_kind(
            &gentle_protocol::ProtocolCartoonKind::PcrAssayPairWithTail,
        );
        let (svg, regions) = render_cartoon_with_regions(&spec, &[]);
        let tree = crate::svg_png::parse_preview_svg(&svg, &usvg::Options::default()).unwrap();
        let [x, y, w, h] = regions.iter()
            .find(|r| r.event_id == "primers_tails" && r.molecule_id.is_none())
            .unwrap().bounds;
        assert!(svg.contains("class=\"pc_panel_title\">Primers + Shift</text>"));
        assert!(svg.contains("class=\"pc_panel_title\">Compensation</text>"));
        assert!(svg.contains("inserted-product outcome."));
        let scale = 0.6;
        assert!(x >= 0.0 && y >= 0.0);
        assert!((x + w) * scale <= tree.size().width() * scale);
        assert!((y + h) * scale <= tree.size().height() * scale);
    }

    #[test]
    fn cartoon_click_at_zoom_links_but_does_not_retarget_the_project_without_explicit_action() {
        let (mut app, _) = workflow_app();
        app.refresh_lineage_cache_if_needed();
        app.lineage_graph_selected_node_id = Some("n_tpl".into());
        let snapshot = |app: &GENtleApp| {
            let engine = app.engine.read().unwrap();
            serde_json::to_value((
                engine.state(),
                engine.history_summary(),
                engine.operation_log(),
                engine.mutation_revision(),
                engine.execution_revision(),
            ))
            .unwrap()
        };
        let before = snapshot(&app);
        let report = app.molecular_navigation_report().unwrap();
        let spec = gentle_render::protocol_cartoon::protocol_cartoon_spec_for_kind(
            &gentle_protocol::ProtocolCartoonKind::PcrAssayPairWithTail,
        );
        let (_, regions) = render_cartoon_with_regions(&spec, &[]);
        let site = regions
            .iter()
            .find(|r| {
                r.feature_id.as_deref() == Some("forward_primer_site")
                    && r.strand == Some(CartoonStrand::Bottom)
                    && r.event_id == "primers_tails"
            })
            .unwrap();
        let ctx = Context::default();
        let size = Vec2::new(1550.0, 1300.0);
        app.molecular_navigation.zoom = Some(1.35);
        let (_, uploads) = paint(&ctx, &mut app, size, vec![]);
        let (frame, _) = paint(&ctx, &mut app, size, vec![]);
        let (id, raster) = &uploads[1];
        let image = image_rect(&frame, *id);
        let [x, y, w, h] = site.bounds;
        let pos = image.min
            + Vec2::new(
                (x + 0.5 * w) * image.width() / raster.width() as f32,
                (y + 0.5 * h) * image.height() / raster.height() as f32,
            );
        let button = |pressed| egui::Event::PointerButton {
            pos,
            button: egui::PointerButton::Primary,
            pressed,
            modifiers: Default::default(),
        };
        let original = app.molecular_navigation.current.clone();
        let _ = paint(&ctx, &mut app, size, vec![egui::Event::PointerMoved(pos)]);
        assert_eq!(app.molecular_navigation.current, original);
        assert_eq!(app.molecular_navigation.hover.len(), 1);
        let _ = paint(&ctx, &mut app, size, vec![button(true)]);
        let _ = paint(&ctx, &mut app, size, vec![button(false)]);
        let selected = app.molecular_navigation.current.clone();
        let pick = &selected.picks[0];
        assert_eq!(pick.node, "product.forward_primer");
        assert_eq!(pick.strand, Some(CartoonStrand::Bottom));
        assert!(pick.target.as_deref().unwrap().ends_with(":forward-site"));
        let row_id = app.engine.read().unwrap().state().lineage.seq_to_node
            [&report.extended_forward_seq_id]
            .clone();
        assert!(app.molecular_navigation.linked_rows.contains(&row_id));
        assert_eq!(app.lineage_graph_selected_node_id.as_deref(), Some("n_tpl"));
        let template = app
            .lineage_rows
            .iter()
            .find(|row| row.node_id == "n_tpl")
            .unwrap()
            .clone();
        app.follow_molecular_lineage_row(&template);
        let _ = paint(&ctx, &mut app, size, vec![egui::Event::PointerGone]);
        assert_eq!(
            app.molecular_navigation.current.picks,
            vec![Pick::node("product.template")]
        );
        assert_eq!(app.lineage_graph_selected_node_id.as_deref(), Some("n_tpl"));
        app.molecular_navigation.travel(false);
        let _ = paint(&ctx, &mut app, size, vec![]);
        assert_eq!(app.molecular_navigation.current, selected);
        assert!(app.molecular_navigation.linked_rows.contains(&row_id));
        assert_eq!(app.lineage_graph_selected_node_id.as_deref(), Some("n_tpl"));
        assert_eq!(app.capture_palette_subject().context.unwrap().0, "tpl");
        app.navigate_project_target(
            ProjectNavigationKind::SequenceRecord,
            &report.extended_forward_seq_id,
        );
        app.molecular_navigation.travel(true);
        let _ = paint(&ctx, &mut app, size, vec![]);
        assert!(app.molecular_navigation.linked_rows.contains("n_tpl"));
        assert_eq!(app.lineage_graph_selected_node_id, Some(row_id));
        assert_eq!(
            app.capture_palette_subject().context.unwrap().0,
            report.extended_forward_seq_id
        );
        assert_eq!(snapshot(&app), before);
    }

    #[test]
    fn mixed_selection_and_history_remain_handoff_scoped_and_never_guess() {
        let mut nav = MolecularNavigationUiState::default();
        let first = Pick::node("product.forward_primer");
        let second = Pick::node("product.reverse_primer");
        nav.visit(Visit {
            handoff: "one".into(),
            picks: vec![first.clone()],
            focus: None,
        });
        nav.follow(&[first.clone(), second.clone()], false);
        assert_eq!(nav.alternatives.len(), 2);
        assert_eq!(nav.current.picks, vec![first.clone()]);
        nav.select(second.clone(), true);
        let both = nav.current.clone();
        assert_eq!(both.picks.len(), 2);
        nav.visit(Visit {
            handoff: "two".into(),
            picks: vec![first.clone()],
            focus: None,
        });
        nav.travel(false);
        assert_eq!(nav.current, both);
        nav.travel(true);
        assert_eq!(nav.current.handoff, "two");
        nav.travel(false);
        nav.select(second, true);
        assert_eq!(nav.current.picks, vec![first]);
        assert!(nav.forward.is_empty());
        nav.follow(&[], false);
        assert!(nav.status.contains("no explicit link"));
        nav.clear();
        assert!(nav.current.picks.is_empty());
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
                .current
                .picks
                .first()
                .map(|p| p.node.as_str()),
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
                .current
                .picks
                .first()
                .map(|p| p.node.as_str()),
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
        let clip = rest
            .shapes
            .iter()
            .find(|item| item.shape.texture_id() == id)
            .unwrap()
            .clip_rect;
        let pointer = rect.intersect(clip).center();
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
