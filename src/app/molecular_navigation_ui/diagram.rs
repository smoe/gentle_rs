//! Pointer navigation over the renderer's native coordinate system.

use super::*;
use egui::{Pos2, Rect, Sense, Stroke, StrokeKind};

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(super) enum Diagram {
    Workflow,
    Mechanism,
}

#[derive(Clone, Debug)]
pub(super) struct Hit {
    pub bounds: [f32; 4],
    pub feature: bool,
    pub label: String,
    pub links: Vec<Pick>,
    pub linked_parent: Option<usize>,
}

impl Hit {
    pub fn cartoon_regions(
        regions: &[CartoonRegion],
        cartoon: &str,
        map: &MolecularNavigationMap,
    ) -> Vec<Self> {
        regions
            .iter()
            .map(|region| Self::cartoon(region, regions, cartoon, map))
            .collect()
    }

    fn cartoon(
        region: &CartoonRegion,
        regions: &[CartoonRegion],
        cartoon: &str,
        map: &MolecularNavigationMap,
    ) -> Self {
        let mut links = Vec::new();
        let mut feature_declared = false;
        for binding in &map.bindings {
            for target in &binding.cartoon_targets {
                feature_declared |= target.cartoon_id == cartoon
                    && target.event_id == region.event_id
                    && target.molecule_id == region.molecule_id
                    && target.feature_id == region.feature_id;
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
            label.push_str(match strand {
                CartoonStrand::Top => " · top strand",
                CartoonStrand::Bottom => " · bottom strand",
                CartoonStrand::Both => " · both strands",
            });
        }
        // Only a genuinely unbound segment may delegate a click. A stale,
        // range-specific or opposite-strand binding must not broaden silently.
        let linked_parent = if region.feature_id.is_some() && !feature_declared {
            let mut parents = regions.iter().enumerate().filter(|(_, parent)| {
                parent.molecule_id.is_some()
                    && parent.event_id == region.event_id
                    && parent.molecule_id == region.molecule_id
                    && parent.feature_id.is_none()
            });
            match (parents.next(), parents.next()) {
                (Some((index, _)), None) => Some(index),
                _ => None,
            }
        } else {
            None
        };
        Self {
            bounds: region.bounds,
            feature: region.feature_id.is_some(),
            label,
            links,
            linked_parent,
        }
    }

    fn resolve<'a>(&'a self, hits: &'a [Self]) -> &'a Self {
        self.linked_parent
            .and_then(|i| hits.get(i))
            .filter(|parent| !parent.links.is_empty())
            .unwrap_or(self)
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
    let exact = hits.iter()
        .rev()
        .find(|hit| hit.rect(image, scale).contains(point))?;
    if exact.feature {
        return Some(exact);
    }
    // At 60% a strand is only 4.8 points tall. Resolve misses to the
    // nearest visible site, never through an exact (even stale) feature.
    let visible = clip.intersect(image).intersect(exact.rect(image, scale));
    hits.iter().rev()
        .filter(|hit| hit.feature && !hit.links.is_empty())
        .filter_map(|hit| {
            let rect = hit.rect(image, scale).intersect(visible);
            if !rect.is_positive() {
                return None;
            }
            let distance = rect.distance_sq_to_pos(point);
            (distance <= 4.0 * 4.0).then_some((distance, hit))
        })
        .min_by(|a, b| a.0.total_cmp(&b.0))
        .map(|(_, hit)| hit)
        .or(Some(exact))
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
            // Reserve the pane even below the fold. The outer page scrolls to the inspector.
            .min_scrolled_height(height.min(size.y))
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
            let painted = response
                .hover_pos()
                .and_then(|pos| hit_at(hits, image, scale, ui.clip_rect(), pos));
            let under = painted.map(|hit| hit.resolve(hits));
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
                        Stroke::new(1.8, LINK_COLOR),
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
                let label = match painted {
                    Some(child) if !std::ptr::eq(child, hit) => {
                        format!("{}\nPart of {}", child.label, hit.label)
                    }
                    _ => hit.label.clone(),
                };
                response
                    .clone()
                    .on_hover_text_at_pointer(format!("{label}\n{hint}"));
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
    use super::super::tests::workflow_app;
    use super::*;

    fn clicked<'a>(hits: &'a [Hit], region: &CartoonRegion) -> &'a Hit {
        let canvas = Rect::from_min_size(Pos2::ZERO, Vec2::splat(4096.));
        let [x, y, w, h] = region.bounds;
        let pos = egui::pos2(x + w * 0.5, y + h * 0.5);
        hit_at(hits, canvas, Vec2::splat(1.), canvas, pos)
            .expect("painted segment")
            .resolve(hits)
    }

    #[test]
    fn unbound_segments_delegate_only_to_their_explicitly_linked_molecule() {
        let (app, _) = workflow_app();
        let report = app.molecular_navigation_report().unwrap();
        let mut map = *report.workflow_hints.navigation_map.unwrap();
        let spec = gentle_render::protocol_cartoon::protocol_cartoon_spec_for_kind(
            &gentle_protocol::ProtocolCartoonKind::PcrAssayPairWithTail,
        );
        let (_, regions) = render_cartoon_with_regions(&spec, &[]);
        let hits = Hit::cartoon_regions(&regions, &spec.id, &map);
        let roi = regions
            .iter()
            .find(|r| r.event_id == "product" && r.feature_id.as_deref() == Some("amplicon_roi"))
            .unwrap();
        let intent = regions
            .iter()
            .find(|r| r.event_id == "insertion_intent" && r.feature_id.is_some())
            .unwrap();
        for (region, node) in [
            (roi, "product.tailed_amplicon"),
            (intent, "product.template"),
        ] {
            let hit = clicked(&hits, region);
            assert_eq!(hit.links.len(), 1);
            assert_eq!(hit.links[0].node, node);
            assert_eq!(hit.links[0].strand, None, "only the parent is linked");
        }

        let binding = map
            .bindings
            .iter_mut()
            .find(|b| b.workflow_node_id == "product.tailed_amplicon")
            .unwrap();
        let mut stale = binding.cartoon_targets[0].clone();
        stale.target_id.push_str(":stale-roi");
        stale.feature_id = roi.feature_id.clone();
        stale.availability = NavigationAvailability::Stale;
        stale.reason = Some("old site".into());
        binding.cartoon_targets.push(stale);
        let hits = Hit::cartoon_regions(&regions, &spec.id, &map);
        assert!(clicked(&hits, roi).links.is_empty());
    }

    #[test]
    fn primer_site_clicks_resolve_both_strands_before_the_layout_and_label_legacy_sites_honestly() {
        use CartoonRelation::{Complementarity, Similarity};
        use CartoonStrand::{Bottom, Top};

        let (app, _) = workflow_app();
        let report = app.molecular_navigation_report().unwrap();
        let map = report.workflow_hints.navigation_map.as_deref().unwrap();
        let spec = gentle_render::protocol_cartoon::protocol_cartoon_spec_for_kind(
            &gentle_protocol::ProtocolCartoonKind::PcrAssayPairWithTail,
        );
        let (_, regions) = render_cartoon_with_regions(&spec, &[]);
        let hits = Hit::cartoon_regions(&regions, &spec.id, map);
        let mut ids = BTreeSet::new();
        for (direction, strand, relation) in [
            ("forward", Top, Similarity),
            ("forward", Bottom, Complementarity),
            ("reverse", Top, Complementarity),
            ("reverse", Bottom, Similarity),
        ] {
            let site = format!("{direction}_primer_site");
            let region = regions
                .iter()
                .find(|r| {
                    r.event_id == "primers_tails"
                        && r.feature_id.as_ref() == Some(&site)
                        && r.strand == Some(strand)
                })
                .unwrap();
            let hit = clicked(&hits, region);
            assert_eq!(hit.links.len(), 1);
            let pick = &hit.links[0];
            let image = Rect::from_min_size(egui::pos2(-140., -30.), Vec2::splat(900.));
            let [x, y, w, h] = region.bounds;
            let scale = Vec2::splat(0.6);
            let side = if strand == Top { -1.0 } else { 1.0 };
            let point = image.min + scale * Vec2::new(x + w * 0.5, y + h * 0.5)
                + Vec2::new(0.0, side * (h * 0.3 + 2.0));
            let near = hit_at(&hits, image, scale, image, point).unwrap();
            assert_eq!(near.links, hit.links);
            let mut clip = image;
            clip.set_top(point.y + 1.0);
            assert!(hit_at(&hits, image, scale, clip, point).is_none());
            assert_eq!(pick.node, format!("product.{direction}_primer"));
            assert_eq!(pick.strand, Some(strand));
            let target = map
                .binding_for_workflow_node(&pick.node)
                .unwrap()
                .cartoon_targets
                .iter()
                .find(|t| Some(&t.target_id) == pick.target.as_ref())
                .unwrap();
            assert!(ids.insert(&target.target_id));
            assert_eq!(target.strand, Some(strand));
            assert_eq!(target.relation, relation);
            let label = cartoon_target_label(target);
            assert!(label.contains(if strand == Top {
                "top strand"
            } else {
                "bottom strand"
            }));
            assert!(label.contains(if relation == Similarity {
                "similar sequence"
            } else {
                "complementary sequence"
            }));
            let mut legacy = target.clone();
            legacy.strand = None;
            assert!(cartoon_target_label(&legacy).contains("strand relationship unspecified"));
        }
    }

    #[test]
    fn clipped_and_scrolled_hit_test_uses_paint_order_not_colour() {
        let image = Rect::from_min_size(egui::pos2(-140.0, -30.0), Vec2::splat(500.0));
        let clip = Rect::from_min_size(Pos2::ZERO, Vec2::splat(220.0));
        let hits = [
            Hit {
                bounds: [0., 0., 250., 250.],
                feature: false,
                label: "event".into(),
                links: vec![],
                linked_parent: None,
            },
            Hit {
                bounds: [60., 40., 25., 10.],
                feature: true,
                label: "segment".into(),
                links: vec![],
                linked_parent: None,
            },
        ];
        let at = |x, y| hit_at(&hits, image, Vec2::splat(2.0), clip, egui::pos2(x, y));
        assert_eq!(at(10., 55.).unwrap().label, "segment");
        assert_eq!(at(10., 95.).unwrap().label, "event");
        assert!(at(-10., 55.).is_none());
    }
}
