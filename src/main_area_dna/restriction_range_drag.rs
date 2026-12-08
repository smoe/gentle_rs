//! Read-only cut-to-cut selection using the rendered restriction label hit areas.

use super::MainAreaDna;
use crate::{
    dna_display::Selection, render_dna_circular::CircularMapRotation,
    restriction_enzyme::RestrictionEnzymeKey, scroll_input_policy,
};
use eframe::egui::{self, PointerButton, Pos2};

#[derive(Clone, Debug)]
pub(super) struct RestrictionRangeDrag {
    canvas: egui::Id,
    start_cut: usize,
    sequence_length: usize,
    restriction_generation: u64,
    sweep: Option<RingSweep>,
}

#[derive(Clone, Debug)]
struct RingSweep {
    first: f64,
    last: f64,
    turns: f64,
}

impl RingSweep {
    fn new(first: f64) -> Self {
        Self {
            first,
            last: first,
            turns: 0.0,
        }
    }

    fn track(&mut self, turn: f64) {
        self.turns += short_delta(self.last, turn);
        self.last = turn;
    }

    fn clockwise(&self, start_cut: f64, end_cut: f64) -> bool {
        // Labels may be displaced from their cut ticks to avoid overlap.
        self.turns + short_delta(self.last, end_cut) - short_delta(self.first, start_cut) > 0.0
    }
}

fn short_delta(from: f64, to: f64) -> f64 {
    (to - from + 0.5).rem_euclid(1.0) - 0.5
}

fn pointer_turn(pos: Pos2, center: Pos2, rotation: CircularMapRotation) -> Option<f64> {
    let delta = pos - center;
    (delta.length_sq() >= 64.0 && delta.is_finite()).then(|| rotation.reference_turn(delta))
}

fn cut_boundary(key: &RestrictionEnzymeKey, length: usize, circular: bool) -> Option<usize> {
    let length = isize::try_from(length).ok().filter(|&length| length > 0)?;
    if circular {
        Some(key.pos().rem_euclid(length) as usize)
    } else {
        (0..=length)
            .contains(&key.pos())
            .then_some(key.pos() as usize)
    }
}

impl RestrictionRangeDrag {
    fn range_to(&self, target: &RestrictionEnzymeKey) -> Option<Selection> {
        let length = self.sequence_length;
        let start = self.start_cut;
        let end = cut_boundary(target, length, self.sweep.is_some())?;
        if start == end {
            return None;
        }
        let start_first = match &self.sweep {
            None => start < end,
            Some(sweep) => {
                sweep.clockwise(start as f64 / length as f64, end as f64 / length as f64)
            }
        };
        let (from, to) = if start_first {
            (start, end)
        } else {
            (end, start)
        };
        Some(Selection::new(from, to, length))
    }
}

impl MainAreaDna {
    pub(super) fn clear_restriction_range_drag(&mut self) {
        if self.restriction_range_drag.take().is_some() {
            self.set_cut_selection_preview(None);
        }
    }

    fn set_cut_selection_preview(&self, selection: Option<Selection>) -> bool {
        self.dna_display
            .write()
            .expect("DNA display lock poisoned")
            .set_map_selection_preview(selection)
    }

    pub(super) fn handle_restriction_range_drag(
        &mut self,
        response: &egui::Response,
        ui: &egui::Ui,
    ) -> bool {
        let map = self.map_dna.clone();
        self.handle_cut_selection_input(response, ui, |pos| map.restriction_label_at(pos))
    }

    fn handle_cut_selection_input(
        &mut self,
        response: &egui::Response,
        ui: &egui::Ui,
        label_at: impl Fn(Pos2) -> Option<RestrictionEnzymeKey>,
    ) -> bool {
        let ctx = &response.ctx;
        let primary = PointerButton::Primary;
        let started = response.drag_started_by(primary);
        if !started && self.restriction_range_drag.is_none() {
            return false;
        }

        let (length, circular, generation) = {
            let dna = self.dna.read().expect("DNA lock poisoned");
            (
                dna.len(),
                dna.is_circular(),
                dna.restriction_enzyme_group_generation(),
            )
        };
        let from_global = ctx.layer_transform_from_global(response.layer_id);
        let local = |pos| from_global.map_or(pos, |transform| transform * pos);
        let visible_label = |pos| {
            response
                .interact_rect
                .contains(pos)
                .then(|| label_at(pos))
                .flatten()
        };
        let center = response.rect.center();
        let rotation = self.map_dna.circular_rotation().unwrap_or_default();
        let (origin, option_pan, cancel) = ctx.input(|i| {
            (
                i.pointer.press_origin().map(&local),
                scroll_input_policy::option_pan_modifier_active(i.modifiers),
                !i.focused || i.key_pressed(egui::Key::Escape),
            )
        });

        if started && self.restriction_range_drag.is_none() {
            let Some(origin) = origin.filter(|_| !option_pan) else {
                return false;
            };
            let Some(key) = visible_label(origin) else {
                return false;
            };
            // A label-origin gesture must not fall through to linear PCR painting.
            self.linear_drag_selection_anchor_bp = None;
            self.linear_selection_resize_drag = None;
            self.linear_pan_drag_origin_bp = None;
            self.pcr_paint_drag_interval = None;
            let Some(start_cut) = cut_boundary(&key, length, circular) else {
                return true;
            };
            self.restriction_range_drag = Some(RestrictionRangeDrag {
                canvas: response.id,
                start_cut,
                sequence_length: length,
                restriction_generation: generation,
                sweep: circular.then(|| {
                    RingSweep::new(
                        pointer_turn(origin, center, rotation)
                            .unwrap_or(start_cut as f64 / length as f64),
                    )
                }),
            });
        }

        let stopped = response.drag_stopped_by(primary);
        let Some(drag) = self.restriction_range_drag.as_mut() else {
            return false;
        };
        if cancel
            || !response.enabled()
            || drag.canvas != response.id
            || drag.sequence_length != length
            || drag.restriction_generation != generation
            || drag.sweep.is_some() != circular
            || (!started && !stopped && !response.dragged_by(primary))
        {
            self.clear_restriction_range_drag();
            ctx.request_repaint();
            return true;
        }

        let pos = response.interact_pointer_pos();
        if let Some(sweep) = &mut drag.sweep {
            ctx.input(|i| {
                let mut events = i.events.iter();
                if started && i.pointer.button_pressed(primary) {
                    // Ignore movement before the initiating press in this frame.
                    for event in events.by_ref() {
                        if matches!(event, egui::Event::PointerButton { button, pressed: true, .. } if *button == primary) {
                            break;
                        }
                    }
                }
                for event in events {
                    match event {
                        egui::Event::PointerMoved(pos) => {
                            if let Some(turn) = pointer_turn(local(*pos), center, rotation) {
                                sweep.track(turn);
                            }
                        }
                        egui::Event::PointerButton { button, pressed: false, .. }
                            if *button == primary => break,
                        _ => {}
                    }
                }
            });
            if let Some(turn) = pos.and_then(|pos| pointer_turn(pos, center, rotation)) {
                sweep.track(turn);
            }
        }
        let selection = pos
            .and_then(visible_label)
            .and_then(|key| drag.range_to(&key));
        if stopped {
            self.clear_restriction_range_drag();
            if let Some(selection) = selection {
                let (from, to) = (selection.from(), selection.to());
                self.op_status = format!(
                    "Cut-to-cut selection: {} bp{}",
                    selection.length_bp(),
                    if from > to && to > 0 {
                        " (across position 1)"
                    } else {
                        ""
                    },
                );
                self.clear_feature_focus();
                self.dna_display
                    .write()
                    .expect("DNA display lock poisoned")
                    .select(selection);
                self.sync_selection_formula_text_to_range(from, to);
                self.map_sequence.request_scroll_to_selection();
            }
            ctx.request_repaint();
        } else {
            if let Some(selection) = &selection {
                paint_length(ui, response, selection.length_bp());
            }
            if self.set_cut_selection_preview(selection) {
                ctx.request_repaint();
            }
            ctx.set_cursor_icon(egui::CursorIcon::Crosshair);
        }
        true
    }
}

fn paint_length(ui: &egui::Ui, response: &egui::Response, bp: usize) {
    let rect = response.interact_rect;
    let painter = ui.painter_at(rect);
    let color = ui.visuals().text_color();
    let galley = painter.layout_no_wrap(format!("{bp} bp"), egui::FontId::default(), color);
    let pos = rect.right_bottom() - galley.size() - egui::vec2(12.0, 10.0);
    painter.rect_filled(
        egui::Rect::from_min_size(pos, galley.size()).expand(4.0),
        4.0,
        ui.visuals().extreme_bg_color,
    );
    painter.galley(pos, galley, color);
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{dna_sequence::DNAsequence, engine::GentleEngine};
    use std::sync::{Arc, RwLock};

    fn key(cut: isize) -> RestrictionEnzymeKey {
        RestrictionEnzymeKey::new(cut, cut + 4, 4, 1, cut - 2, cut + 6)
    }

    fn drag(start_cut: usize, turns: &[f64]) -> RestrictionRangeDrag {
        let sweep = turns.split_first().map(|(&first, rest)| {
            let mut sweep = RingSweep::new(first);
            for &turn in rest {
                sweep.track(turn);
            }
            sweep
        });
        RestrictionRangeDrag {
            canvas: egui::Id::unique("cut_to_cut_geometry_fixture"),
            start_cut,
            sequence_length: 100,
            restriction_generation: 0,
            sweep,
        }
    }

    #[test]
    fn cut_to_cut_linear_uses_reference_boundaries_without_an_inclusive_extra_base() {
        let range = drag(35, &[]).range_to(&key(12)).expect("range");
        assert_eq!(range.parts(), vec![(12, 35)]);
        assert_eq!(range.length_bp(), 23);
        assert!(range.contains(12));
        assert!(!range.contains(35));
        assert_eq!(drag(0, &[]).range_to(&key(100)).unwrap().length_bp(), 100);
        assert!(drag(35, &[]).range_to(&key(35)).is_none());
        assert!(drag(35, &[]).range_to(&key(-1)).is_none());
    }

    #[test]
    fn cut_to_cut_ring_follows_drag_direction_and_normalizes_type_iis_cuts() {
        for (start, end, path) in [
            (90, 110, [0.87, 0.96, 0.02, 0.12]),
            (10, -10, [0.12, 0.02, 0.96, 0.87]),
        ] {
            let range = drag(start, &path).range_to(&key(end)).expect("range");
            assert_eq!(range.parts(), vec![(90, 100), (0, 10)]);
            assert_eq!(range.length_bp(), 20);
            assert!(range.contains(99) && range.contains(0));
            assert!(!range.contains(50) && !range.contains(10));
        }
        let other_arc = drag(90, &[0.87, 0.65, 0.35, 0.12])
            .range_to(&key(10))
            .unwrap();
        assert_eq!(other_arc.parts(), vec![(10, 90)]);
        assert_eq!(other_arc.length_bp(), 80);
        assert!(
            drag(90, &[0.9, 0.1, 0.4, 0.7, 0.9])
                .range_to(&key(-10))
                .is_none()
        );
    }

    #[test]
    fn cut_to_cut_mouse_preview_and_release_are_view_only() {
        assert_cut_to_cut_mouse_preview_and_release(false);
    }

    #[test]
    fn circular_rotation_keeps_cut_to_cut_mouse_selection_in_reference_coordinates() {
        assert_cut_to_cut_mouse_preview_and_release(true);
    }

    fn assert_cut_to_cut_mouse_preview_and_release(rotated: bool) {
        for commit_selection in [false, true] {
            let mut dna = DNAsequence::from_sequence(&"ACGT".repeat(25)).unwrap();
            dna.set_circular(true);
            let engine = Arc::new(RwLock::new(GentleEngine::new()));
            let mut area = MainAreaDna::new(dna, None, Some(Arc::clone(&engine)));
            let before = engine.read().unwrap().mutation_revision();
            let old = Selection::new(30, 40, 100);
            area.dna_display.write().unwrap().select(old.clone());

            let ctx = egui::Context::default();
            let map = egui::Rect::from_min_max(egui::pos2(40.0, 40.0), egui::pos2(360.0, 360.0));
            if rotated {
                assert!(area.set_circular_map_rotation(CircularMapRotation::new(180)));
                assert_eq!(
                    area.dna_display.read().unwrap().selection(),
                    Some(old.clone())
                );
            }
            let rotate_point = |pos: Pos2| {
                if rotated {
                    map.center() - (pos - map.center())
                } else {
                    pos
                }
            };
            let start = rotate_point(egui::pos2(132.0, 104.0));
            let target = rotate_point(egui::pos2(268.0, 104.0));
            let label_at = |pos: Pos2| {
                if pos.distance(start) <= 5.0 {
                    Some(key(90))
                } else if pos.distance(target) <= 5.0 {
                    Some(key(10))
                } else {
                    None
                }
            };
            let button = |pos, pressed| egui::Event::PointerButton {
                pos,
                button: PointerButton::Primary,
                pressed,
                modifiers: egui::Modifiers::NONE,
            };
            let mut frame = |events: Vec<egui::Event>| {
                ctx.begin_pass(egui::RawInput {
                    events,
                    ..Default::default()
                });
                crate::egui_compat::show_central_panel_for_test_context(
                    &ctx,
                    egui::CentralPanel::default(),
                    |ui| {
                        let response = ui.interact(
                            map,
                            ui.make_persistent_id("cut_to_cut_map"),
                            egui::Sense::click_and_drag(),
                        );
                        area.handle_cut_selection_input(&response, ui, label_at);
                    },
                );
                crate::egui_compat::discard_test_pass_output(&ctx);
                let display = area.dna_display.read().unwrap();
                (display.selection(), display.map_selection())
            };
            frame(vec![]);
            frame(vec![egui::Event::PointerMoved(start), button(start, true)]);
            let wrapped = Selection::new(90, 10, 100);
            assert_eq!(
                frame(vec![egui::Event::PointerMoved(target)]),
                (Some(old.clone()), Some(wrapped.clone()))
            );
            let release = if commit_selection {
                target
            } else {
                map.center_top()
            };
            let (selected, visible) = frame(vec![
                egui::Event::PointerMoved(release),
                button(release, false),
            ]);
            let expected = if commit_selection { wrapped } else { old };
            assert_eq!(
                (selected, visible),
                (Some(expected.clone()), Some(expected.clone()))
            );
            if rotated {
                assert!(area.set_circular_map_rotation(CircularMapRotation::default()));
                assert_eq!(area.dna_display.read().unwrap().selection(), Some(expected));
            }
            assert!(area.restriction_range_drag.is_none());
            assert!(area.pcr_paint_drag_interval.is_none());
            assert_eq!(engine.read().unwrap().mutation_revision(), before);
            assert_eq!(
                area.dna.read().unwrap().get_forward_string(),
                "ACGT".repeat(25)
            );
            if commit_selection {
                assert_eq!(
                    area.op_status,
                    "Cut-to-cut selection: 20 bp (across position 1)"
                );
            }
        }
    }
}
