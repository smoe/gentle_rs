//! Restriction-enzyme sequence-row renderer implementation.
//!
//! This module implements the `RowRestrictionEnzymes` renderer for displaying restriction
//! enzyme cut sites as a row aligned with the DNA base sequence. It shows enzyme
//! recognition sequences inline with the DNA, enabling users to see cut sites in
//! sequence context.
//!
//! ## Core Responsibilities
//!
//! - **Cut Site Display**: Renders restriction enzyme recognition sequences at their
//!   exact positions within the DNA sequence, using a distinct visual style (typically
//!   a different color or underline) to distinguish them from regular bases.
//!
//! - **Position Alignment**: Ensures cut sites are horizontally aligned with their
//!   corresponding positions in the DNA base row above, maintaining visual correlation.
//!
//! - **Batch Rendering**: Like `RowDna`, uses batching (default 10) to optimize
//!   rendering of dense restriction site regions.
//!
//! - **Block Virtualization**: Only renders restriction sites within visible blocks,
//!   matching the virtualization strategy of the DNA base row.
//!
//! - **Visual Distinction**: Uses color coding and styling to make restriction sites
//!   visually distinct from regular DNA bases while maintaining readability.
//!
//! ## Design Principles
//!
//! - **Contextual Display**: Shows restriction sites inline with sequence bases to
//!   provide immediate context. This is different from the separate restriction site
//!   lane in the main DNA map view.
//!
//! - **Shared Layout**: Matches the block and batch layout of `RowDna` to ensure
//!   perfect horizontal alignment between the DNA row and restriction enzyme row.
//!
//! - **Performance Parity**: Uses the same optimization strategies as `RowDna`
//!   (batching, virtualization) to maintain performance with long sequences.
//!
//! - **Thread Safety**: Holds `Arc<RwLock<...>>` references to shared state.
//!
//! ## Invariants
//!
//! - Restriction sites are always displayed at their correct sequence positions
//! - Block dimensions match those of the aligned DNA row
//! - Batch size is always positive (default 10)
//! - Only enzymes with valid recognition sequences are displayed
//!
//! ## Failure Modes
//!
//! - Empty sequences render as empty row (no panic)
//! - Sequences with no restriction sites render as empty row
//! - Invalid enzyme definitions are skipped during rendering
//! - Overlapping restriction sites are all displayed (no deduplication)
//!
//! ## Relationship to Other Modules
//!
//! - **`sequence_rows`**: Defines the row enum that includes this renderer
//! - **`render_sequence`**: Orchestrates multiple rows including this one
//! - **`dna_sequence`**: Provides the underlying DNA sequence data
//! - **`restriction_enzyme`**: Provides restriction enzyme definitions and recognition sequences
//! - **`dna_display`**: Provides display configuration

use crate::{
    dna_display::DnaDisplay, dna_sequence::DNAsequence, restriction_enzyme::RestrictionEnzymeKey,
};
use eframe::egui::{Align2, FontFamily, FontId, Painter, Pos2, Rect, Stroke, Vec2};
use std::sync::{Arc, RwLock};

#[derive(Clone, Debug)]
pub struct RowRestrictionEnzymes {
    dna: Arc<RwLock<DNAsequence>>,
    display: Arc<RwLock<DnaDisplay>>,
    blocks: usize,
    number_offset: f32,
    line_height: f32,
    char_width: f32,
    block_height: f32,
    block_offset: f32,
    batch_bases: usize,
    bases_per_line: usize,
}

impl RowRestrictionEnzymes {
    pub fn new(dna: Arc<RwLock<DNAsequence>>, display: Arc<RwLock<DnaDisplay>>) -> Self {
        Self {
            dna,
            display,
            blocks: 0,
            line_height: 0.0,
            char_width: 0.0,
            number_offset: 0.0,
            block_height: 0.0,
            block_offset: 0.0,
            batch_bases: 10,
            bases_per_line: 0,
        }
    }

    #[inline(always)]
    fn sequence_position_length(&self) -> usize {
        // TODO more elegant way to get the length of the sequence
        format!("{}", self.seq_len()).len()
    }

    #[inline(always)]
    fn seq_len(&self) -> usize {
        self.dna.read().map(|d| d.len()).unwrap_or(0)
    }

    fn window(&self) -> (usize, usize) {
        let Ok(dna) = self.dna.read() else {
            return (0, 0);
        };
        let seq_len = dna.len();
        if seq_len == 0 {
            return (0, 0);
        }
        let sequence_panel_limit_bp = self
            .display
            .read()
            .map(|display| display.sequence_panel_max_text_length_bp())
            .unwrap_or(200_000);
        if sequence_panel_limit_bp == 0 {
            (0, seq_len)
        } else {
            (0, seq_len.min(sequence_panel_limit_bp))
        }
    }

    pub fn layout(&mut self, block_offset: f32, block_height: f32, area: &Rect) {
        self.block_height = block_height;
        self.block_offset = block_offset;
        self.number_offset = self.sequence_position_length() as f32 * self.char_width;
        let block_width = area.width() - self.number_offset;
        let batches_per_line =
            (block_width / (self.char_width * (self.batch_bases + 1) as f32)) as usize;
        let batches_per_line = batches_per_line.max(1);
        self.bases_per_line = batches_per_line * self.batch_bases;
        let (_, span) = self.window();
        self.blocks = if span == 0 {
            0
        } else {
            span.div_ceil(self.bases_per_line)
        };
    }

    fn restriction_site_overlaps_block(
        key: &RestrictionEnzymeKey,
        start: usize,
        end_exclusive: usize,
    ) -> bool {
        if start >= end_exclusive || key.to() < 0 {
            return false;
        }
        let start = start as isize;
        let end_exclusive = end_exclusive as isize;
        key.to() >= start && key.from() < end_exclusive
    }

    fn x_for_sequence_position(&self, rect: &Rect, seq_offset: usize, position: usize) -> f32 {
        let offset = position.saturating_sub(seq_offset);
        let batch_bases = self.batch_bases.max(1);
        rect.left()
            + self.number_offset
            + self.char_width * 2.0
            + self.char_width * offset as f32
            + self.char_width * (offset / batch_bases) as f32
    }

    fn draw_recognition_span(
        &self,
        painter: &Painter,
        rect: &Rect,
        seq_offset: usize,
        from: usize,
        to_inclusive: usize,
        y: f32,
        stroke: Stroke,
    ) {
        if to_inclusive < from {
            return;
        }
        let batch_bases = self.batch_bases.max(1);
        let mut segment_start = from;
        while segment_start <= to_inclusive {
            let offset = segment_start.saturating_sub(seq_offset);
            let remaining_in_batch = batch_bases - (offset % batch_bases);
            let segment_end = to_inclusive.min(
                segment_start
                    .saturating_add(remaining_in_batch)
                    .saturating_sub(1),
            );
            let x1 =
                self.x_for_sequence_position(rect, seq_offset, segment_start) - self.char_width;
            let x2 = self.x_for_sequence_position(rect, seq_offset, segment_end);
            painter.line_segment([Pos2::new(x1, y), Pos2::new(x2, y)], stroke);
            if segment_end == usize::MAX {
                break;
            }
            segment_start = segment_end.saturating_add(1);
        }
    }

    pub fn render(&self, _row_num: usize, block_num: usize, painter: &Painter, rect: &Rect) {
        if self.line_height() <= 0.0 || self.char_width <= 0.0 {
            return;
        }
        let (window_start, window_span) = self.window();
        if window_span == 0 || block_num >= self.blocks {
            return;
        }
        let seq_offset = window_start + block_num * self.bases_per_line;
        let pos = Pos2 {
            x: rect.left() + self.number_offset,
            y: rect.top() + self.block_offset,
        };
        let line_height = self.line_height();
        let (seq_end_exclusive, visible_groups, circular) = {
            let Ok(dna) = self.dna.read() else {
                return;
            };
            let window_end_exclusive = window_start.saturating_add(window_span).min(dna.len());
            let seq_end_exclusive = (seq_offset + self.bases_per_line).min(window_end_exclusive);
            if seq_end_exclusive <= seq_offset {
                return;
            }
            let circular = dna.is_circular();
            let circular_display = if circular {
                let Ok(display) = self.display.read() else {
                    return;
                };
                if !display.show_restriction_enzyme_sites() {
                    return;
                }
                Some(display)
            } else {
                None
            };
            let visible_groups = dna
                .restriction_enzyme_groups()
                .iter()
                .filter(|(re, names)| {
                    Self::restriction_site_overlaps_block(re, seq_offset, seq_end_exclusive)
                        && circular_display.as_ref().is_none_or(|display| {
                            DnaDisplay::restriction_group_matches_mode(
                                display.restriction_enzyme_display_mode(),
                                display.preferred_restriction_enzymes(),
                                re,
                                names,
                            )
                        })
                })
                .map(|(re, label)| (re.clone(), label.clone()))
                .collect::<Vec<_>>();
            (seq_end_exclusive, visible_groups, circular)
        };
        let base_y = pos.y;
        let tick_height = if circular { line_height } else { self.line_height } / 2.0;
        let mut occupied = Vec::<Rect>::new();
        let label_bounds = rect.intersect(painter.clip_rect());
        for (re, label) in visible_groups {
            let start = seq_offset as isize;
            let end_exclusive = seq_end_exclusive as isize;
            let visible_from = re.from().max(start) as usize;
            let visible_to = re.to().min(end_exclusive.saturating_sub(1)) as usize;
            let lane = re.number_of_cuts().saturating_sub(1);
            let y = base_y + (if circular { lane.min(3) } else { lane }) as f32;
            let label_color = DnaDisplay::restriction_enzyme_group_color(re.number_of_cuts());
            let cut_color = DnaDisplay::restriction_enzyme_geometry_color(re.cut_geometry());
            self.draw_recognition_span(
                painter,
                rect,
                seq_offset,
                visible_from,
                visible_to,
                y,
                Stroke::new(1.0_f32, label_color),
            );
            if re.to() >= start && re.to() < end_exclusive {
                let x = self.x_for_sequence_position(rect, seq_offset, re.to() as usize);
                let font = FontId::new(9.0, FontFamily::Proportional);
                if circular {
                    let galley = painter.layout_no_wrap(label.join(","), font, label_color);
                    let anchor = Pos2::new(x, base_y + 4.0);
                    let area = Align2::RIGHT_TOP.anchor_size(anchor, galley.size());
                    if area.left() >= pos.x
                        && label_bounds.contains_rect(area)
                        && !occupied.iter().any(|other| other.intersects(area))
                    {
                        painter.galley(area.min, galley, label_color);
                        occupied.push(area.expand(2.0));
                    }
                } else {
                    painter.text(Pos2::new(x, y), Align2::RIGHT_TOP, label.join(","), font, label_color);
                }
            }
            if re.pos() >= start && re.pos() < end_exclusive {
                let x = self.x_for_sequence_position(rect, seq_offset, re.pos() as usize);
                painter.line_segment(
                    [Pos2::new(x, y - tick_height), Pos2::new(x, y)],
                    Stroke::new(1.0_f32, cut_color),
                );
            }
            if re.mate_pos() >= start && re.mate_pos() < end_exclusive {
                let x = self.x_for_sequence_position(rect, seq_offset, re.mate_pos() as usize);
                painter.line_segment(
                    [Pos2::new(x, y + tick_height), Pos2::new(x, y)],
                    Stroke::new(1.0_f32, cut_color),
                );
            }
        }
    }

    #[inline(always)]
    pub fn blocks(&self) -> usize {
        if self.line_height() <= 0.0 {
            return 0;
        }
        self.blocks
    }

    pub fn compute_line_height(&mut self, size: &Vec2) {
        self.char_width = size.x;
        self.line_height = size.y;
    }

    pub fn line_height(&self) -> f32 {
        if self
            .display
            .read()
            .map(|d| d.show_reverse_complement())
            .unwrap_or(false)
        {
            if self.line_height > 0.0 && self.dna.read().is_ok_and(|dna| dna.is_circular()) {
                (self.line_height / 2.0).max(16.0)
            } else {
                self.line_height / 2.0
            }
        } else {
            0.0
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn circular_text_keeps_cuts_without_overlapping_labels() {
        use eframe::egui;

        let mut dna = DNAsequence::from_sequence(&"GAATTC".repeat(16)).unwrap();
        dna.set_circular(true);
        *dna.restriction_enzymes_mut() =
            crate::enzymes::Enzymes::default().restriction_enzymes_by_name(&["EcoRI"]);
        dna.update_computed_features();
        let count = dna.restriction_enzyme_groups().len();
        let display = Arc::new(RwLock::new(DnaDisplay::default()));
        {
            let mut display = display.write().unwrap();
            display.set_show_reverse_complement(true);
            display.set_show_restriction_enzyme_sites(true);
            display.set_restriction_enzyme_display_mode(crate::engine::RestrictionEnzymeDisplayMode::AllInView);
        }
        let mut row = RowRestrictionEnzymes::new(Arc::new(RwLock::new(dna)), display);
        let area = Rect::from_min_size(Pos2::new(20.0, 40.0), Vec2::new(300.0, 36.0));
        row.compute_line_height(&Vec2::new(2.0, 14.0));
        row.layout(0.0, 36.0, &area);
        let context = egui::Context::default();
        let mut output = context.run_ui(egui::RawInput::default(), |ui| {
            row.render(1, 0, ui.painter(), &area);
        });
        output.textures_delta.clear();
        let mut labels = Vec::<Rect>::new();
        let mut ticks = 0;
        for clipped in &output.shapes {
            match &clipped.shape {
                egui::Shape::Text(text) => {
                    let label = Rect::from_min_size(text.pos, text.galley.size());
                    assert!(area.contains_rect(label));
                    assert!(!labels.iter().any(|other| other.intersects(label)));
                    labels.push(label);
                }
                egui::Shape::LineSegment { points, .. } if points[0].x == points[1].x => ticks += 1,
                _ => {}
            }
        }
        assert!(labels.len() > 1 && labels.len() < count);
        assert_eq!(ticks, count * 2);
    }

    #[test]
    fn hidden_restriction_row_reports_no_blocks() {
        let dna = Arc::new(RwLock::new(
            DNAsequence::from_sequence(&"A".repeat(5_000)).expect("sequence"),
        ));
        let display = Arc::new(RwLock::new(DnaDisplay::default()));
        display
            .write()
            .expect("display")
            .set_show_reverse_complement(false);
        let mut row = RowRestrictionEnzymes::new(dna, display);
        row.compute_line_height(&Vec2::new(10.0, 12.0));
        row.layout(
            0.0,
            12.0,
            &Rect::from_min_size(Pos2::ZERO, Vec2::new(500.0, 100.0)),
        );
        assert_eq!(row.line_height(), 0.0);
        assert_eq!(row.blocks(), 0);
    }

    #[test]
    fn restriction_site_overlap_uses_current_text_block() {
        let site = RestrictionEnzymeKey::new(100, 100, 0, 1, 95, 105);
        assert!(RowRestrictionEnzymes::restriction_site_overlaps_block(
            &site, 90, 96
        ));
        assert!(RowRestrictionEnzymes::restriction_site_overlaps_block(
            &site, 100, 110
        ));
        assert!(!RowRestrictionEnzymes::restriction_site_overlaps_block(
            &site, 0, 95
        ));
        assert!(!RowRestrictionEnzymes::restriction_site_overlaps_block(
            &site, 106, 120
        ));
    }
}
