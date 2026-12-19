//! Responsive PCR specialist workspace. Pane and illustration choices are view-local.

use super::{MainAreaDna, PcrDesignerMode, ProtocolCartoonKind};
use crate::app::molecular_navigation_ui::{
    diagram_texture, request_molecular_navigation_focus, restriction_cloning_primer_focus,
};
use eframe::egui;
use gentle_protocol::cartoon_instance::{
    CartoonInstanceDescriptor, CartoonInstanceResolutionStatus,
};
use gentle_protocol::molecular_navigation::{MolecularFocusAddress, NavigationAvailability};
use gentle_render::protocol_cartoon::{
    CartoonRegion, protocol_cartoon_spec_for_kind, render_cartoon_with_regions,
};

#[derive(Clone, Copy, PartialEq, Eq)]
enum Pane {
    Map,
    Cartoon,
    Design,
}

impl MainAreaDna {
    pub fn render_pcr_designer_specialist(&mut self, ui: &mut egui::Ui, ctx: &egui::Context) {
        // The parent DNA viewport may be occluded, even when the form isn't visible.
        self.poll_primer_design_task(ctx);
        let mode = self.pcr_designer_mode;
        if matches!(
            mode,
            PcrDesignerMode::GeneAssayStudy | PcrDesignerMode::TerminalExonRtPool
        ) {
            egui::ScrollArea::both()
                .id_salt(("pcr_study", mode.label()))
                .auto_shrink([false, false])
                .show(ui, |ui| match mode {
                    PcrDesignerMode::GeneAssayStudy => self.render_gene_assay_study(ui),
                    _ => self.render_terminal_exon_rt_primer_pool_designer(ui),
                });
            return;
        }

        let saved = mode == PcrDesignerMode::PrimerPairs
            && !self
                .primer_design_ui
                .restriction_cloning
                .selected_saved_report_id
                .trim()
                .is_empty();
        // The handoff ID is editable inside Design. Typing must not switch panes.
        let key = ui.make_persistent_id(("pcr_pane", &self.seq_id, mode.label()));
        let default_pane = if saved { Pane::Cartoon } else { Pane::Map };
        let mut pane = ui.data(|d| d.get_temp::<Pane>(key)).unwrap_or(default_pane);
        let split = ui.available_width() >= 900.0;
        if split && pane == Pane::Design {
            pane = default_pane;
        }
        ui.horizontal_wrapped(|ui| {
            self.render_pcr_mode_choices(ui);
            if split && mode == PcrDesignerMode::TranscriptPanels {
                return;
            }
            if split {
                ui.separator();
            } else {
                ui.end_row();
            }
            ui.selectable_value(&mut pane, Pane::Map, "Map");
            if mode != PcrDesignerMode::TranscriptPanels {
                ui.selectable_value(&mut pane, Pane::Cartoon, "Cartoon");
            }
            if !split {
                ui.selectable_value(&mut pane, Pane::Design, "Design & results");
            }
        });
        if self.pcr_designer_mode != mode {
            ctx.request_repaint();
            return;
        }
        ui.data_mut(|d| d.insert_temp(key, pane));
        ui.separator();

        if split {
            let width = (ui.available_width() * 0.4).clamp(360.0, 560.0);
            ui.horizontal_top(|ui| {
                ui.vertical(|ui| {
                    ui.set_width(width);
                    self.render_designer_pane(ui, ctx, pane, key);
                });
                ui.separator();
                ui.vertical(|ui| self.render_designer_pane(ui, ctx, Pane::Design, key));
            });
        } else {
            self.render_designer_pane(ui, ctx, pane, key);
        }
        self.render_product_primer_pair(ctx);
    }

    fn render_designer_pane(
        &mut self,
        ui: &mut egui::Ui,
        ctx: &egui::Context,
        pane: Pane,
        key: egui::Id,
    ) {
        let slot = match pane {
            Pane::Map => "map",
            Pane::Cartoon => "cartoon",
            Pane::Design => "design",
        };
        egui::ScrollArea::both()
            .id_salt(key.with(slot))
            .auto_shrink([false, false])
            .show(ui, |ui| match pane {
                Pane::Map => self.render_designer_map(ui, ctx),
                Pane::Design => self.render_primer_design_ops(ui, false),
                Pane::Cartoon => {
                    if let Err(message) = self.render_designer_cartoon(ui, key) {
                        ui.label(message);
                    }
                }
            });
    }

    fn saved_cartoon_focus(
        &self,
        handoff: &str,
        cartoon_id: &str,
        regions: &[CartoonRegion],
    ) -> Option<(
        MolecularFocusAddress,
        CartoonInstanceDescriptor,
        String,
        usize,
    )> {
        let engine = self.engine.as_ref()?.read().ok()?;
        let report = engine.get_restriction_cloning_pcr_handoff(handoff).ok()?;
        if report.report_id != handoff || Some(&report.template) != self.seq_id.as_ref() {
            return None;
        }
        let focus = restriction_cloning_primer_focus(&report)?;
        if engine.resolve_molecular_specialist_row(&focus).availability
            != NavigationAvailability::Available
        {
            return None;
        }
        let instance = engine
            .restriction_cloning_cartoon_instance_descriptor(handoff)
            .ok()?;
        if engine
            .resolve_restriction_cloning_cartoon_instance(handoff, Some(&instance))
            .status
            != CartoonInstanceResolutionStatus::Exact
        {
            return None;
        }
        let map = report.workflow_hints.navigation_map.as_deref()?;
        let binding = map
            .bindings
            .iter()
            .find(|b| b.binding_id == focus.binding_id)?;
        // The operation also links to the product event. Open the bound
        // primer layout, independently of the order of those two links.
        let mut layouts = binding
            .cartoon_targets
            .iter()
            .filter(|target| target.molecule_id.is_some() && target.feature_id.is_none());
        let target = layouts.next()?;
        if layouts.next().is_some() {
            return None;
        }
        if !regions
            .iter()
            .any(|region| region.matches(cartoon_id, target))
        {
            return None;
        }
        Some((focus, instance, target.event_id.clone(), report.pair_index))
    }

    fn render_designer_cartoon(&self, ui: &mut egui::Ui, key: egui::Id) -> Result<(), String> {
        let handoff = self
            .primer_design_ui
            .restriction_cloning
            .selected_saved_report_id
            .trim();
        let saved = self.pcr_designer_mode == PcrDesignerMode::PrimerPairs && !handoff.is_empty();
        let painted = self.painted_pair_geometry_bp();
        let (spec, painted_preview) = if saved {
            (
                protocol_cartoon_spec_for_kind(&ProtocolCartoonKind::PcrAssayPairWithTail),
                false,
            )
        } else if self.pcr_designer_mode == PcrDesignerMode::QpcrAssays {
            (
                protocol_cartoon_spec_for_kind(&ProtocolCartoonKind::PcrAssayQpcr),
                false,
            )
        } else if let Some((roi, upstream, downstream)) = painted {
            (
                super::pcr_assay_pair_spec_with_geometry(roi, upstream, downstream)?,
                true,
            )
        } else {
            (
                protocol_cartoon_spec_for_kind(&ProtocolCartoonKind::PcrAssayPair),
                false,
            )
        };
        let (svg, regions) = render_cartoon_with_regions(&spec, &[]);
        let panels: Vec<_> = regions.iter().filter(|r| r.molecule_id.is_none()).collect();
        let first = if saved {
            let (focus, instance, event, index) = self.saved_cartoon_focus(handoff, &spec.id, &regions)
                .ok_or("Cartoon unavailable: the saved pair or its mechanism link is missing or stale.")?;
            let start = panels
                .iter()
                .position(|p| p.event_id == event)
                .ok_or("The linked event has no illustrated panel.")?;
            ui.horizontal_wrapped(|ui| {
                ui.strong(format!("Saved pair #{}", index + 1))
                    .on_hover_text(handoff);
                if ui.button("Show in workflow and mechanism").clicked() {
                    request_molecular_navigation_focus(ui.ctx(), focus, Some(instance));
                }
            });
            start
        } else {
            0
        };
        if painted_preview {
            ui.small("Schematic based on painted windows and ROI. Not to scale.");
        } else {
            ui.small("Schematic only. Example lengths, not template coordinates or a result.");
        }
        let step_key = key.with(("step", handoff));
        let mut step = ui.data(|d| d.get_temp::<usize>(step_key)).unwrap_or(first);
        ui.horizontal_wrapped(|ui| {
            for (i, panel) in panels.iter().enumerate() {
                ui.selectable_value(&mut step, i, format!("Step {}", i + 1))
                    .on_hover_text(panel.label.as_str());
            }
        });
        ui.data_mut(|d| d.insert_temp(step_key, step));
        let panel = panels.get(step).ok_or("Illustration unavailable.")?;

        // The aspect ratio is the panel's, not the full texture's.
        let texture = diagram_texture(ui, "pcr_designer_cartoon", &svg)?;
        let native = texture.resolution_vec2();
        let [x, y, w, h] = panel.bounds;
        let rect = egui::Rect::from_min_size(egui::pos2(x, y), egui::vec2(w, h)).expand(3.0);
        let uv = egui::Rect::from_min_max(
            (rect.min.to_vec2() / native).to_pos2(),
            (rect.max.to_vec2() / native).to_pos2(),
        );
        let scale = (ui.available_width() / rect.width())
            .min((ui.available_height() / rect.height()).clamp(0.9, 1.25));
        ui.vertical_centered(|ui| {
            ui.add(
                egui::Image::new(&texture)
                    .uv(uv)
                    .maintain_aspect_ratio(false)
                    .fit_to_exact_size(rect.size() * scale),
            )
            .on_hover_text(panel.label.as_str());
        });
        Ok(())
    }
}
