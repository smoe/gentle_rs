//! Window-local selection and presentation for a read-only comparison of DNA maps.

use super::{MainAreaDna, egui};
use crate::egui_compat::{HostedWindowSpec, show_hosted_window};
use gentle_protocol::{
    PairwiseAlignmentMode,
    sequence_map_comparison::{
        ComparedSequenceMapSpan, SequenceMapComparison, SequenceMapComparisonRequest,
        SequenceMapSpan,
    },
};
use std::sync::{Arc, Mutex, mpsc};

#[derive(Clone, Debug)]
struct MapChoice {
    id: String,
    len: usize,
    circular: bool,
}

#[derive(Clone, Debug, Default)]
struct SpanDraft {
    id: String,
    first: usize,
    last: usize,
    reverse: bool,
}

impl SpanDraft {
    fn request(&self, choice: &MapChoice) -> Result<SequenceMapSpan, String> {
        if !(1..=choice.len).contains(&self.first) || !(1..=choice.len).contains(&self.last) {
            return Err(format!(
                "Choose positions from 1 to {} on '{}'",
                choice.len, choice.id
            ));
        }
        let end = if self.last < self.first {
            if !choice.circular {
                return Err("Only a circular map can wrap from its end to position 1".into());
            }
            choice
                .len
                .checked_add(self.last)
                .ok_or("Coordinate too large")?
        } else {
            self.last
        };
        Ok(SequenceMapSpan {
            seq_id: choice.id.clone(),
            start_0based: self.first - 1,
            end_0based_exclusive: end,
            reverse: self.reverse,
        })
    }

    fn controls(&mut self, ui: &mut egui::Ui, choice: &MapChoice) -> bool {
        ui.horizontal_wrapped(|ui| {
            let first = ui
                .add(
                    egui::DragValue::new(&mut self.first)
                        .range(1..=choice.len)
                        .prefix("From "),
                )
                .changed();
            let last = ui
                .add(
                    egui::DragValue::new(&mut self.last)
                        .range(1..=choice.len)
                        .prefix("through "),
                )
                .changed();
            let reverse = ui
                .checkbox(&mut self.reverse, "Reverse complement")
                .changed();
            first || last || reverse
        })
        .inner
    }
}

const COLUMNS_PER_ROW: usize = 48;

#[derive(Debug)]
struct ComparisonView {
    report: SequenceMapComparison,
    blocks: Vec<(Option<(usize, usize)>, Option<(usize, usize)>)>,
}

type PendingComparison = Mutex<mpsc::Receiver<Result<ComparisonView, String>>>;

impl ComparisonView {
    fn new(report: SequenceMapComparison) -> Self {
        let mut a = report.alignment.aligned_query_start_0based;
        let mut b = report.alignment.aligned_target_start_0based;
        let positions = |span: &ComparedSequenceMapSpan, bytes: &[u8], offset: &mut usize| {
            let n = bytes.iter().filter(|&&base| base != b'-').count();
            if n == 0 {
                return None;
            }
            let first = *offset;
            *offset += n;
            Some((
                span.stored_position_1based(first)?,
                span.stored_position_1based(*offset - 1)?,
            ))
        };
        let blocks = report
            .left_aligned
            .as_bytes()
            .chunks(COLUMNS_PER_ROW)
            .zip(report.right_aligned.as_bytes().chunks(COLUMNS_PER_ROW))
            .map(|(left, right)| {
                (
                    positions(&report.left, left, &mut a),
                    positions(&report.right, right, &mut b),
                )
            })
            .collect();
        Self { report, blocks }
    }
}

#[derive(Debug, Default)]
pub(super) struct SequenceMapComparisonUi {
    open: bool,
    revision: Option<(u64, u64)>,
    choices: Vec<MapChoice>,
    left: SpanDraft,
    right: SpanDraft,
    mode: PairwiseAlignmentMode,
    pending: Option<PendingComparison>,
    discard_pending: bool,
    outcome: Option<Result<Arc<ComparisonView>, String>>,
}

impl Clone for SequenceMapComparisonUi {
    fn clone(&self) -> Self {
        Self {
            open: self.open,
            revision: self.revision,
            choices: self.choices.clone(),
            left: self.left.clone(),
            right: self.right.clone(),
            mode: self.mode,
            pending: None,
            discard_pending: false,
            outcome: self.outcome.clone(),
        }
    }
}

impl MainAreaDna {
    pub(super) fn open_sequence_map_comparison(&mut self) {
        let Some(id) = self.seq_id.clone() else {
            return;
        };
        let len = self.dna.read().map(|dna| dna.len()).unwrap_or_default();
        let parts = self
            .dna_display
            .read()
            .ok()
            .and_then(|display| display.selection())
            .map_or_else(Vec::new, |selection| selection.parts());
        let left = SpanDraft {
            id,
            first: parts.first().map_or(1, |(start, _)| start + 1),
            last: parts.last().map_or(len, |(_, end)| *end),
            reverse: false,
        };
        self.sequence_map_comparison = SequenceMapComparisonUi {
            open: true,
            left,
            ..Default::default()
        };
    }

    pub(super) fn render_sequence_map_comparison(&mut self, ctx: &egui::Context) {
        if !self.sequence_map_comparison.open {
            return;
        }
        let spec = HostedWindowSpec::new(
            "Compare DNA map spans",
            egui::Id::unique(("sequence_map_comparison", self.panel_scope_key())),
            egui::vec2(740.0, 490.0),
            egui::vec2(315.0, 235.0),
        );
        let view = &mut self.sequence_map_comparison;
        if self.seq_id.as_deref() != Some(view.left.id.as_str()) {
            view.open = false;
            view.pending = None;
            return;
        }
        let Some(engine) = self.engine.as_ref() else {
            view.open = false;
            return;
        };
        let project_readable = if let Ok(engine) = engine.try_read() {
            let revision = (engine.instance_id(), engine.structural_revision());
            if view.revision != Some(revision) {
                if view.revision.is_some() {
                    view.pending = None;
                    view.discard_pending = false;
                    view.outcome = Some(Err(
                        "Project changed. Review the spans and compare again.".into(),
                    ));
                }
                view.revision = Some(revision);
                view.choices = engine
                    .state()
                    .sequences
                    .iter()
                    .filter_map(|(id, dna)| {
                        (!dna.is_empty() && engine.sequence_kind(id) == Some("dna")).then(|| {
                            MapChoice {
                                id: id.clone(),
                                len: dna.len(),
                                circular: dna.is_circular(),
                            }
                        })
                    })
                    .collect();
                view.choices.sort_unstable_by(|a, b| a.id.cmp(&b.id));
            }
            true
        } else {
            false
        };
        if let Some(pending) = &mut view.pending {
            match pending.get_mut().unwrap().try_recv() {
                Ok(result) => {
                    if !view.discard_pending {
                        view.outcome = Some(result.map(Arc::new));
                    }
                    view.pending = None;
                    view.discard_pending = false;
                }
                Err(mpsc::TryRecvError::Disconnected) => {
                    view.pending = None;
                    view.discard_pending = false;
                    view.outcome = Some(Err("The comparison worker stopped".into()));
                }
                Err(mpsc::TryRecvError::Empty) => {}
            }
        }
        let mut open = true;
        show_hosted_window(ctx, &spec, &mut open, |ui| {
            crate::app::help_topics::button(ui, crate::app::help_topics::HelpTopic::MapComparison);
            if !project_readable {
                ui.label(
                    "The project is busy. Comparison results are hidden until it is readable.",
                );
                return;
            }
            ui.small("Positions count from 1, inclusive. On a circle, an end before the start wraps past position 1.");
            ui.small("Compare up to 4096 bases per side and 4 million alignment cells. This does not edit the project.");
            if view.pending.is_some() {
                ui.horizontal(|ui| {
                    ui.spinner();
                    ui.label(if view.discard_pending {
                        "Finishing without showing a result"
                    } else {
                        "Comparing selected spans"
                    });
                    if !view.discard_pending
                        && ui
                            .button("Stop waiting")
                            .on_hover_text("Ignore the result; the bounded computation may finish")
                            .clicked()
                    {
                        view.discard_pending = true;
                    }
                });
                return;
            }
            let left_choice = view.choices.iter().find(|row| row.id == view.left.id);
            ui.strong(format!("A: {}", view.left.id));
            let mut changed = left_choice.is_some_and(|choice| view.left.controls(ui, choice));
            if left_choice.is_none() {
                ui.label("The active source DNA is no longer available.");
            }
            let mut selected = None;
            egui::ComboBox::from_id_salt("comparison_target")
                .selected_text(if view.right.id.is_empty() {
                    "Choose second DNA map"
                } else {
                    &view.right.id
                })
                .show_ui(ui, |ui| {
                    for row in &view.choices {
                        if row.id != view.left.id
                            && ui
                                .selectable_label(row.id == view.right.id, &row.id)
                                .clicked()
                        {
                            selected = Some(row);
                        }
                    }
                });
            if let Some(row) = selected {
                view.right = SpanDraft {
                    id: row.id.clone(),
                    first: 1,
                    last: row.len,
                    reverse: false,
                };
                changed = true;
            }
            let right_choice = view.choices.iter().find(|row| row.id == view.right.id);
            changed |= right_choice.is_some_and(|choice| view.right.controls(ui, choice));
            ui.horizontal_wrapped(|ui| {
                changed |= ui
                    .radio_value(
                        &mut view.mode,
                        PairwiseAlignmentMode::Global,
                        "Global: both full spans",
                    )
                    .changed();
                changed |= ui
                    .radio_value(
                        &mut view.mode,
                        PairwiseAlignmentMode::Local,
                        "Local: best matching subspans",
                    )
                    .changed();
            });
            if changed {
                view.outcome = None;
            }
            if let Some((a, b)) = left_choice.zip(right_choice) {
                if ui.button("Compare selected spans").clicked() {
                    let launch = || {
                        let request = SequenceMapComparisonRequest {
                            left: view.left.request(a)?,
                            right: view.right.request(b)?,
                            mode: view.mode,
                        };
                        let prepared = {
                            let engine = engine.try_read().map_err(|_| "Project is busy")?;
                            if view.revision
                                != Some((engine.instance_id(), engine.structural_revision()))
                            {
                                return Err(
                                    "Project changed. Review the spans and compare again.".into()
                                );
                            }
                            engine
                                .prepare_sequence_map_comparison(request)
                                .map_err(|err| err.message)?
                        };
                        let (tx, rx) = mpsc::channel();
                        let ctx = ctx.clone();
                        let viewport = ctx.viewport_id();
                        std::thread::Builder::new()
                            .name("map-span-comparison".into())
                            .spawn(move || {
                                let result = prepared
                                    .align()
                                    .map(ComparisonView::new)
                                    .map_err(|err| err.message);
                                let _ = tx.send(result);
                                ctx.request_repaint_of(viewport);
                            })
                            .map_err(|err| err.to_string())?;
                        Ok::<_, String>(rx)
                    };
                    view.outcome = None;
                    match launch() {
                        Ok(rx) => {
                            view.pending = Some(Mutex::new(rx));
                            ctx.request_repaint();
                        }
                        Err(error) => view.outcome = Some(Err(error)),
                    }
                }
            }
            ui.separator();
            match &view.outcome {
                Some(Ok(render)) => render_comparison(ui, render),
                Some(Err(error)) => {
                    ui.label(error);
                }
                None => {}
            }
        });
        view.open = open;
        if !open {
            view.pending = None;
        }
    }
}

fn render_map(ui: &mut egui::Ui, role: &str, span: &ComparedSequenceMapSpan, color: egui::Color32) {
    let selection = &span.selection;
    let len = span.sequence_length_bp;
    let start = selection.start_0based;
    let end = selection.end_0based_exclusive;
    ui.label(format!(
        "{role}: {} | {len} bp | {} | {}",
        selection.seq_id,
        if span.circular { "circular" } else { "linear" },
        if selection.reverse {
            "reverse complement"
        } else {
            "forward"
        },
    ));
    let (rect, _) =
        ui.allocate_exact_size(egui::vec2(ui.available_width(), 9.0), egui::Sense::hover());
    ui.painter()
        .rect_filled(rect, 2.0, ui.visuals().widgets.inactive.bg_fill);
    let paint = |a: usize, b: usize| {
        let x = |bp| rect.left() + rect.width() * bp as f32 / len as f32;
        let segment = egui::Rect::from_min_max(
            egui::pos2(x(a), rect.top()),
            egui::pos2(x(b), rect.bottom()),
        );
        ui.painter().rect_filled(segment, 2.0, color);
    };
    paint(start, end.min(len));
    if end > len {
        paint(0, end - len);
    }
}

fn render_comparison(ui: &mut egui::Ui, view: &ComparisonView) {
    let report = &view.report;
    render_map(ui, "A", &report.left, egui::Color32::from_rgb(0, 121, 112));
    render_map(ui, "B", &report.right, egui::Color32::from_rgb(52, 94, 171));
    ui.small(
        "Each bar shows its own full sequence in stored order; color highlights the selected span.",
    );
    let stats = &report.alignment;
    if stats.aligned_columns == 0 {
        ui.label("No aligned columns for these spans in the selected mode.");
        return;
    }
    ui.label(format!(
        "{:.1}% letter identity across {} columns | {} matches | {} differences | {} gap columns",
        stats.identity_fraction * 100.0,
        stats.aligned_columns,
        stats.matches,
        stats.mismatches,
        stats.insertions + stats.deletions,
    ));
    ui.label(format!(
        "Coverage of selected spans: A {:.1}% | B {:.1}%",
        stats.query_coverage_fraction * 100.0,
        stats.target_coverage_fraction * 100.0,
    ));
    ui.small(
        "| same letter; . different; - gap. Identical ambiguous letters are not verified bases.",
    );
    let row_height = ui.text_style_height(&egui::TextStyle::Monospace) * 3.0;
    egui::ScrollArea::both().show_rows(ui, row_height, view.blocks.len(), |ui, rows| {
        for row in rows {
            let start = row * COLUMNS_PER_ROW;
            let end = (start + COLUMNS_PER_ROW).min(report.left_aligned.len());
            let a = &report.left_aligned[start..end];
            let b = &report.right_aligned[start..end];
            let marks: String = a
                .bytes()
                .zip(b.bytes())
                .map(|(a, b)| {
                    if a == b {
                        '|'
                    } else if a == b'-' || b == b'-' {
                        ' '
                    } else {
                        '.'
                    }
                })
                .collect();
            let format_position = |p: Option<(usize, usize)>| {
                p.map_or_else(
                    || ("-".into(), "-".into()),
                    |(from, to)| (from.to_string(), to.to_string()),
                )
            };
            let (a1, a2) = format_position(view.blocks[row].0);
            let (b1, b2) = format_position(view.blocks[row].1);
            ui.add(
                egui::Label::new(
                    egui::RichText::new(format!(
                        "A {a1:>9}  {a:<48}  {a2}\n             {marks}\nB {b1:>9}  {b:<48}  {b2}",
                    ))
                    .monospace(),
                )
                .extend(),
            );
        }
    });
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{
        dna_sequence::DNAsequence,
        engine::{GentleEngine, ProjectState},
    };

    #[test]
    fn sequence_map_comparison_draft_preserves_inclusive_wrap_and_orientation() {
        let mut choice = MapChoice {
            id: "ring".into(),
            len: 20,
            circular: true,
        };
        let draft = SpanDraft {
            id: "ring".into(),
            first: 18,
            last: 2,
            reverse: true,
        };
        let span = draft.request(&choice).unwrap();
        assert_eq!((span.start_0based, span.end_0based_exclusive), (17, 22));
        assert!(span.reverse);
        choice.circular = false;
        assert!(
            draft
                .request(&choice)
                .unwrap_err()
                .contains("Only a circular map")
        );
    }

    #[test]
    fn sequence_map_comparison_paints_both_spans_and_keeps_stored_coordinates() {
        let mut state = ProjectState::default();
        let mut ring = DNAsequence::from_sequence("AGTCCG").unwrap();
        ring.set_circular(true);
        state.sequences.insert("ring".into(), ring);
        state.sequences.insert(
            "other".into(),
            DNAsequence::from_sequence("ACTCGT").unwrap(),
        );
        let report = GentleEngine::from_state(state)
            .prepare_sequence_map_comparison(SequenceMapComparisonRequest {
                left: SequenceMapSpan {
                    seq_id: "ring".into(),
                    start_0based: 4,
                    end_0based_exclusive: 8,
                    reverse: true,
                },
                right: SequenceMapSpan {
                    seq_id: "other".into(),
                    start_0based: 1,
                    end_0based_exclusive: 5,
                    reverse: false,
                },
                mode: PairwiseAlignmentMode::Global,
            })
            .unwrap()
            .align()
            .unwrap();
        let view = ComparisonView::new(report);
        assert_eq!(view.blocks, [(Some((2, 5)), Some((2, 5)))]);
        let context = egui::Context::default();
        let mut output = context.run_ui(
            egui::RawInput {
                screen_rect: Some(egui::Rect::from_min_size(
                    egui::Pos2::ZERO,
                    egui::vec2(740.0, 490.0),
                )),
                ..Default::default()
            },
            |ui| render_comparison(ui, &view),
        );
        output.textures_delta.clear();
        let span_pieces =
            |color| {
                output.shapes.iter().filter(|shape| {
            matches!(&shape.shape, egui::Shape::Rect(rect) if rect.fill == color)
        }).count()
            };
        assert_eq!(span_pieces(egui::Color32::from_rgb(0, 121, 112)), 2);
        assert_eq!(span_pieces(egui::Color32::from_rgb(52, 94, 171)), 1);
    }
}
