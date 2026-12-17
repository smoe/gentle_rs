//! Pointer navigation over the renderer's native coordinate system.

use super::*;
use egui::{Color32, Pos2, Rect, Sense, Stroke, StrokeKind};

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(super) enum Diagram {
    Workflow,
    Mechanism,
}

#[derive(Clone, Debug)]
pub(super) struct Hit {
    pub bounds: [f32; 4],
    pub label: String,
    pub links: Vec<Pick>,
}

impl Hit {
    pub fn cartoon(region: &CartoonRegion, cartoon: &str, map: &MolecularNavigationMap) -> Self {
        let mut links = Vec::new();
        for binding in &map.bindings {
            for target in &binding.cartoon_targets {
                if region.matches(cartoon, target) {
                    links.push(Pick {
                        node: binding.workflow_node_id.clone(),
                        target: Some(target.target_id.clone()),
                        strand: region.strand,
                    });
                }
            }
        }
        let mut label = region.label.clone();
        if let Some(strand) = region.strand {
            label.push_str(&format!(" · {strand:?} strand"));
        }
        Self {
            bounds: region.bounds,
            label,
            links,
        }
    }

    fn rect(&self, image: Rect, scale: Vec2) -> Rect {
        let [x, y, w, h] = self.bounds;
        Rect::from_min_size(image.min + Vec2::new(x, y) * scale, Vec2::new(w, h) * scale)
    }
}

fn hit_at(hits: &[Hit], image: Rect, scale: Vec2, clip: Rect, point: Pos2) -> Option<&Hit> {
    if !clip.intersect(image).contains(point) {
        return None;
    }
    // The paint order is panel, molecule, segments, primer glyphs.
    hits.iter()
        .rev()
        .find(|hit| hit.rect(image, scale).contains(point))
}

impl Diagram {
    pub fn show(
        self,
        ui: &mut Ui,
        nav: &mut MolecularNavigationUiState,
        svg: &str,
        hits: &[Hit],
        height: f32,
        hovered: &mut Vec<Pick>,
    ) {
        let slot = match self {
            Self::Workflow => "molecular_navigation_workflow_scroll",
            Self::Mechanism => "molecular_navigation_mechanism_scroll",
        };
        let texture = match diagram_texture(ui, slot, svg) {
            Ok(texture) => texture,
            Err(message) => {
                ui.colored_label(ui.visuals().error_fg_color, message);
                return;
            }
        };
        let native = texture.resolution_vec2();
        let size = native * nav.zoom.unwrap_or(1.0);
        let mut area = egui::ScrollArea::both()
            .id_salt(slot)
            .max_height(height)
            .auto_shrink([false, true]);
        let center = match self {
            Self::Workflow => std::mem::take(&mut nav.center_workflow),
            Self::Mechanism => std::mem::take(&mut nav.center_cartoon),
        };
        if center
            && let Some(pick) = nav.current.picks.first()
            && let Some(hit) = hits
                .iter()
                .find(|h| h.links.iter().any(|link| pick.covers(link)))
        {
            // Only explicit navigation may reposition a diagram; hovering never scrolls.
            let center = hit
                .rect(Rect::from_min_size(Pos2::ZERO, size), size / native)
                .center();
            let view = Vec2::new(ui.available_width(), height);
            area = area.scroll_offset((center.to_vec2() - view * 0.5).max(Vec2::ZERO));
        }
        let output = area.show(ui, |ui| {
            let response = ui.add(
                egui::Image::new(&texture)
                    .fit_to_exact_size(size)
                    .sense(Sense::click()),
            );
            let image = response.rect;
            let scale = image.size() / native;
            let under = response
                .hover_pos()
                .and_then(|pos| hit_at(hits, image, scale, ui.clip_rect(), pos));
            for hit in hits {
                if under.is_some_and(|h| std::ptr::eq(h, hit))
                    || hit
                        .links
                        .iter()
                        .any(|link| nav.hover.iter().any(|p| p.covers(link)))
                {
                    ui.painter().rect_stroke(
                        hit.rect(image, scale).expand(1.5),
                        3.0,
                        Stroke::new(1.8, Color32::from_rgb(0, 110, 150)),
                        StrokeKind::Outside,
                    );
                }
            }
            if let Some(hit) = under {
                hovered.clone_from(&hit.links);
                let hint = if hit.links.is_empty() {
                    "No explicit workflow link".to_owned()
                } else {
                    ui.ctx().set_cursor_icon(egui::CursorIcon::PointingHand);
                    hit.links
                        .iter()
                        .map(|p| p.node.as_str())
                        .collect::<Vec<_>>()
                        .join(", ")
                };
                response
                    .clone()
                    .on_hover_text_at_pointer(format!("{}\n{hint}", hit.label));
                if response.clicked() {
                    nav.follow(&hit.links, ui.input(|input| input.modifiers.shift));
                    match self {
                        Self::Workflow => nav.center_workflow = false,
                        Self::Mechanism => nav.center_cartoon = false,
                    }
                    if response.double_clicked() && hit.links.len() == 1 {
                        nav.reveal = Some(match self {
                            Self::Workflow => Self::Mechanism,
                            Self::Mechanism => Self::Workflow,
                        });
                    }
                    ui.ctx().request_repaint();
                }
            }
            if response.secondary_clicked() {
                nav.menu = under.cloned().map(|hit| (self, hit));
            }
            response.context_menu(|ui| {
                if let Some((kind, hit)) = nav.menu.clone()
                    && kind == self
                {
                    ui.strong(hit.label);
                    if hit.links.is_empty() {
                        ui.label("No explicit workflow link");
                    }
                    for link in hit.links {
                        if ui.button(format!("Inspect {}", link.node)).clicked() {
                            nav.select(link, false);
                            ui.close();
                        }
                    }
                }
                if ui.button("Clear selection").clicked() {
                    nav.clear();
                    ui.close();
                }
            });
        });
        if nav.reveal == Some(self) {
            ui.scroll_to_rect(output.inner_rect, Some(egui::Align::Center));
            nav.reveal = None;
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn clipped_and_scrolled_hit_test_uses_paint_order_not_colour() {
        let image = Rect::from_min_size(egui::pos2(-140.0, -30.0), Vec2::splat(500.0));
        let clip = Rect::from_min_size(Pos2::ZERO, Vec2::splat(220.0));
        let hits = [
            Hit {
                bounds: [0., 0., 250., 250.],
                label: "event".into(),
                links: vec![],
            },
            Hit {
                bounds: [60., 40., 25., 10.],
                label: "segment".into(),
                links: vec![],
            },
        ];
        let at = |x, y| hit_at(&hits, image, Vec2::splat(2.0), clip, egui::pos2(x, y));
        assert_eq!(at(10., 55.).unwrap().label, "segment");
        assert_eq!(at(10., 95.).unwrap().label, "event");
        assert!(at(-10., 55.).is_none());
    }
}
