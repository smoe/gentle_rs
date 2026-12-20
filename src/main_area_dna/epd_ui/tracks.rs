//! Project the two independent sets of starts onto the visible DNA interval.

use super::*;

type Marker = (usize, Target);

fn visible(markers: &[Marker], start: usize, end: usize) -> &[Marker] {
    &markers[markers.partition_point(|m| m.0 < start)..markers.partition_point(|m| m.0 < end)]
}

fn cluster_len(markers: &[Marker], pixels_per_bp: f32) -> usize {
    markers.partition_point(|m| (m.0 - markers[0].0) as f32 * pixels_per_bp < 14.0)
}

impl MainAreaDna {
    pub(in crate::main_area_dna) fn render_epd_tracks(
        &mut self,
        ui: &mut egui::Ui,
        left: f32,
        right: f32,
    ) {
        if self.epd_ui.hide_tracks {
            return;
        }
        let Some(result) = self.current_epd() else {
            return;
        };
        if let Some(target) = self.paint_epd_lanes(ui, &result, left, right, false) {
            self.focus_epd(target);
        }
    }

    pub(super) fn paint_epd_lanes(
        &mut self,
        ui: &mut egui::Ui,
        result: &Comparison,
        left: f32,
        right: f32,
        overview: bool,
    ) -> Option<Target> {
        if (result.references.is_empty() && result.annotations.is_empty())
            || right <= left
            || !(right - left).is_finite()
        {
            return None;
        }
        let (start, span, length) = self.current_linear_viewport();
        let (start, span) = if overview { (0, length) } else { (start, span) };
        if span == 0 {
            return None;
        }
        let references = visible(&result.references, start, start + span);
        let annotations = visible(&result.annotations, start, start + span);
        let (reference_color, annotation_color) = if ui.visuals().dark_mode {
            (
                egui::Color32::from_rgb(79, 212, 186),
                egui::Color32::from_rgb(138, 187, 255),
            )
        } else {
            (
                egui::Color32::from_rgb(0, 112, 93),
                egui::Color32::from_rgb(38, 89, 169),
            )
        };
        ui.horizontal_wrapped(|ui| {
            if overview {
                ui.strong(format!("Whole locus | {length} bp"));
            } else if ui.small_button(format!("EPDnew {}...", result.report.request.source.release))
                .on_hover_text("Inspect all promoters and annotated starts, including those outside this view.").clicked()
            {
                self.epd_ui.cluster.clear();
                self.open_epd();
            }
            ui.colored_label(reference_color, format!("EPD {}/{}", references.len(), result.references.len()))
                .on_hover_text("Upper row: EPD reference starts visible / mapped");
            ui.colored_label(annotation_color, format!("Annotation {}/{}", annotations.len(), result.annotations.len()))
                .on_hover_text("Lower row: annotated starts visible / mapped");
            if !overview && let Some(selected) = self.epd_ui.selected {
                ui.add(egui::Label::new(result.label(selected)).truncate()).on_hover_ui(|ui| result.hover(ui, selected));
            }
        });
        let width = right - left;
        let scale = width / span as f32;
        let (space, _) =
            ui.allocate_exact_size(egui::vec2(ui.available_width(), 36.0), egui::Sense::hover());
        for (lane, (mut remaining, color)) in [
            (references, reference_color),
            (annotations, annotation_color),
        ]
        .into_iter()
        .enumerate()
        {
            let y = space.top() + 9.0 + lane as f32 * 18.0;
            ui.painter().line_segment(
                [egui::pos2(left, y), egui::pos2(right, y)],
                (1.0, color.gamma_multiply(0.5)),
            );
            while !remaining.is_empty() {
                let (group, tail) = remaining.split_at(cluster_len(remaining, scale));
                remaining = tail;
                let x = left + (group[0].0 - start) as f32 * scale;
                let center = egui::pos2(x, y);
                let rect = egui::Rect::from_center_size(center, egui::vec2(14.0, 16.0));
                let response = ui
                    .interact(
                        rect,
                        ui.make_persistent_id(("epd_tracks", overview, lane, group[0].0)),
                        egui::Sense::click(),
                    )
                    .on_hover_ui(|ui| {
                        for (_, target) in group.iter().take(3) {
                            result.hover(ui, *target);
                        }
                        if group.len() > 1 {
                            ui.label(format!("Click to choose from {} starts", group.len()));
                        } else {
                            ui.label("Click to select this base on the DNA map");
                        }
                    });
                let radius = if response.hovered()
                    || self
                        .epd_ui
                        .selected
                        .is_some_and(|s| group.iter().any(|m| m.1 == s))
                {
                    7.0
                } else {
                    5.0
                };
                if lane == 0 {
                    ui.painter().circle_filled(center, radius, color);
                } else {
                    ui.painter().rect_filled(
                        egui::Rect::from_center_size(center, egui::Vec2::splat(1.7 * radius)),
                        1.0,
                        color,
                    );
                }
                if group.len() > 1 {
                    ui.painter().text(
                        center,
                        egui::Align2::CENTER_CENTER,
                        "+",
                        egui::FontId::monospace(11.0),
                        ui.visuals().panel_fill,
                    );
                }
                if response.clicked() {
                    ui.ctx().request_repaint();
                    if group.len() == 1 {
                        return Some(group[0].1);
                    } else {
                        self.epd_ui.cluster = group.iter().map(|m| m.1).collect();
                        self.epd_ui.selected = None;
                        self.open_epd();
                    }
                }
            }
        }
        None
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn epd_tracks_clip_half_open_and_never_resolve_overlapping_ids_by_order() {
        let markers = [8, 9, 9, 10, 23, 24]
            .into_iter()
            .enumerate()
            .map(|(i, at)| (at, Target::Reference(i)))
            .collect::<Vec<_>>();
        let slice = visible(&markers, 9, 24);
        assert_eq!(slice, &markers[1..5]);
        assert_eq!(cluster_len(slice, 1.0), 3);
        assert_eq!(cluster_len(slice, 14.0), 2);
        assert!(visible(&markers, 10, 10).is_empty());
    }
}
