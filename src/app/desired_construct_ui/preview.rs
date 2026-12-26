//! Transient inspection of one component's source, never the constructed sequence.

use super::{ComponentKnowledge, ComponentOrientation, DesiredComponent};
use crate::engine::{
    DotplotPreviewRequest, DotplotPreviewSource, FlexibilityPreviewOptions, FlexibilityTrack,
    GentleEngine, InlineSequenceTopology, SequenceScanTarget,
};
use eframe::egui::{self, Color32, Ui};
use std::sync::{Arc, RwLock, Weak};

mod screen;

#[cfg(test)]
mod tests;

// Bound both the input copy and the worst-case number of cells per click.
const MAX_SOURCE_BYTES: usize = 1_048_576;
const MAX_AXIS: usize = 384;

#[derive(Clone, Copy, PartialEq, Eq)]
enum Kind {
    Dotplot,
    Composition,
}

pub(super) struct ComponentPreview {
    pub(super) id: String,
    orientation: ComponentOrientation,
    knowledge: ComponentKnowledge,
    project: Weak<RwLock<GentleEngine>>,
    instance: u64,
    revision: u64,
    content: Content,
}

enum Content {
    Chart(Kind, Box<Result<(DotplotPreviewSource, Chart), String>>),
    Screen(screen::Panel),
}

enum Chart {
    Dotplot {
        texture: egui::TextureHandle,
        word: usize,
        step: usize,
        matches: usize,
        truncated: bool,
    },
    Composition(FlexibilityTrack),
}

fn inspect(
    ctx: &egui::Context,
    engine: &GentleEngine,
    component: &DesiredComponent,
    kind: Kind,
) -> Result<(DotplotPreviewSource, Chart), String> {
    let (target, len) = match &component.knowledge {
        ComponentKnowledge::ExactSequence { sequence } => {
            let len = sequence
                .bytes()
                .filter(|b| !b.is_ascii_whitespace())
                .count();
            (
                SequenceScanTarget::InlineSequence {
                    sequence_text: sequence.clone(),
                    topology: InlineSequenceTopology::Linear,
                    id_hint: Some(component.id.clone()),
                    span_start_0based: None,
                    span_end_0based_exclusive: None,
                },
                len,
            )
        }
        ComponentKnowledge::ProjectSequence { seq_id } => {
            // The shared scan resolver trims shell input. A picker ID must match literally.
            if seq_id.trim() != seq_id {
                return Err(
                    "Cannot inspect a project ID with leading or trailing whitespace.".into(),
                );
            }
            let dna = engine
                .state()
                .sequences
                .get(seq_id)
                .ok_or("Project sequence is unavailable. Select a current record.")?;
            (
                SequenceScanTarget::SeqId {
                    seq_id: seq_id.clone(),
                    span_start_0based: None,
                    span_end_0based_exclusive: None,
                },
                dna.len(),
            )
        }
        _ => return Err("No sequence is available for this component.".into()),
    };
    if len == 0 || len > MAX_SOURCE_BYTES {
        return Err("Choose a nonempty source up to 1 MiB for an interactive preview.".into());
    }

    match kind {
        Kind::Dotplot => {
            let word = len.min(6);
            let step = (len - word + 1).div_ceil(MAX_AXIS);
            let report = engine
                .inspect_dotplot(DotplotPreviewRequest {
                    query: target,
                    reference: None,
                    mode: None,
                    word_size: word,
                    step_bp: step,
                    max_mismatches: 0,
                    tile_bp: None,
                    flex: None,
                })
                .map_err(|e| e.to_string())?;
            let side = (len - word) / step + 1;
            let mut pixels = egui::ColorImage::filled([side; 2], Color32::from_rgb(240, 246, 249));
            for hit in &report.view.points {
                pixels[(hit.x_0based / step, hit.y_0based / step)] = Color32::from_rgb(24, 76, 128);
            }
            let texture = ctx.load_texture(
                "component_self_dotplot",
                pixels,
                egui::TextureOptions::NEAREST,
            );
            Ok((
                report.query,
                Chart::Dotplot {
                    texture,
                    word,
                    step,
                    matches: report.view.point_count,
                    truncated: report.truncated,
                },
            ))
        }
        Kind::Composition => {
            let report = engine
                .inspect_flexibility_track(
                    target,
                    FlexibilityPreviewOptions {
                        bin_bp: len.div_ceil(96),
                        ..Default::default()
                    },
                )
                .map_err(|e| e.to_string())?;
            Ok((report.source, Chart::Composition(report.track)))
        }
    }
}

pub(super) fn show(
    ui: &mut Ui,
    component: &DesiredComponent,
    engine: &Arc<RwLock<GentleEngine>>,
    active: &mut Option<ComponentPreview>,
) {
    let selected = active.as_ref().is_some_and(|p| p.id == component.id);
    let available = match &component.knowledge {
        ComponentKnowledge::ExactSequence { sequence } => {
            if sequence.len() > MAX_SOURCE_BYTES {
                ui.small("Interactive previews accept up to 1 MiB of pasted text.");
            }
            sequence.len() <= MAX_SOURCE_BYTES && !sequence.trim().is_empty()
        }
        ComponentKnowledge::ProjectSequence { seq_id } => !seq_id.is_empty(),
        _ => false,
    };
    if !available {
        if selected {
            *active = None;
        }
        return;
    }
    let Ok(guard) = engine.try_read() else {
        ui.small("Preview unavailable while the project is busy.");
        return;
    };
    if selected
        && active.as_ref().is_some_and(|p| {
            p.knowledge != component.knowledge
                || p.orientation != component.orientation
                || p.instance != guard.instance_id()
                || p.revision != guard.structural_revision()
                || !p.project.ptr_eq(&Arc::downgrade(engine))
        })
    {
        *active = None;
    }
    let open = |content| ComponentPreview {
        id: component.id.clone(),
        orientation: component.orientation,
        knowledge: component.knowledge.clone(),
        project: Arc::downgrade(engine),
        instance: guard.instance_id(),
        revision: guard.structural_revision(),
        content,
    };
    ui.horizontal_wrapped(|ui| {
        ui.label("Preview");
        for (kind, label) in [
            (Kind::Dotplot, "Dotplot"),
            (Kind::Composition, "Composition"),
        ] {
            let current = active.as_ref().is_some_and(|p| {
                p.id == component.id && matches!(&p.content, Content::Chart(k, _) if *k == kind)
            });
            if ui.selectable_label(current, label).clicked() {
                *active = (!current).then(|| {
                    open(Content::Chart(
                        kind,
                        Box::new(inspect(ui.ctx(), &guard, component, kind)),
                    ))
                });
            }
        }
        let current = active.as_ref().is_some_and(|p| {
            p.id == component.id && matches!(&p.content, Content::Screen(_))
        });
        if ui
            .selectable_label(current, "Screen source")
            .on_hover_text("Check this source against your own negative-design policy. No changes to the draft.")
            .clicked()
        {
            *active = (!current).then(|| open(Content::Screen(screen::Panel::default())));
        }
    });
    let Some(preview) = active.as_mut().filter(|p| p.id == component.id) else {
        return;
    };
    let result = match &mut preview.content {
        Content::Screen(panel) => return panel.show(ui, component, &guard),
        Content::Chart(_, result) => result.as_ref(),
    };
    drop(guard);
    match result {
        Ok((source, chart)) => {
            let origin = source
                .seq_id
                .as_ref()
                .map_or_else(|| "Inline DNA".into(), |id| format!("Project: {id}"));
            ui.small(format!(
                "{origin} | {} bp | Forward source, read-only",
                source.length_bp
            ))
            .on_hover_text(&source.span_sha256);
            chart.render(ui);
        }
        Err(message) => {
            ui.colored_label(ui.visuals().error_fg_color, message);
        }
    }
}

impl Chart {
    fn render(&self, ui: &mut Ui) {
        match self {
            Self::Dotplot {
                texture,
                word,
                step,
                matches,
                truncated,
            } => {
                let side = ui.available_width().min(288.0);
                let cells = texture.resolution()[0];
                let last = (cells - 1) * step + 1;
                ui.label(format!(
                    "Self dotplot | {word} bp words | Step {step} bp | {matches} matches"
                ));
                if *truncated {
                    ui.colored_label(
                        ui.visuals().warn_fg_color,
                        "Point limit reached; partial plot.",
                    );
                }
                let response =
                    ui.add(egui::Image::new(texture).fit_to_exact_size(egui::Vec2::splat(side)));
                if let Some(pos) = response.hover_pos() {
                    let cell = |offset: f32| {
                        ((offset / side * cells as f32) as usize).min(cells - 1) * step + 1
                    };
                    let delta = pos - response.rect.min;
                    response.on_hover_text(format!(
                        "Word starts: X {} bp, Y {} bp",
                        cell(delta.x),
                        cell(delta.y)
                    ));
                }
                ui.small(format!(
                    "Word starts 1..{last} bp, increasing right and down."
                ));
            }
            Self::Composition(track) => {
                ui.label(format!("AT content | {} bp bins | 0 to 100%", track.bin_bp));
                let (rect, response) = ui.allocate_exact_size(
                    egui::vec2(ui.available_width(), 96.0),
                    egui::Sense::hover(),
                );
                let painter = ui.painter_at(rect);
                painter.rect_filled(rect, 0, Color32::from_rgb(240, 246, 249));
                let scale = rect.width() / track.span_end_0based as f32;
                for bin in &track.bins {
                    let x1 = rect.left() + bin.start_0based as f32 * scale;
                    let x2 = rect.left() + bin.end_0based_exclusive as f32 * scale;
                    let y = rect.bottom() - rect.height() * bin.score as f32;
                    let bar =
                        egui::Rect::from_min_max(egui::pos2(x1, y), egui::pos2(x2, rect.bottom()));
                    let hover = response
                        .hover_pos()
                        .is_some_and(|pos| pos.x >= x1 && pos.x < x2);
                    let color = if hover {
                        Color32::from_rgb(26, 82, 122)
                    } else {
                        Color32::from_rgb(0, 119, 105)
                    };
                    painter.rect_filled(bar, 0, color);
                    if hover {
                        response.clone().on_hover_text(format!(
                            "{}..{} bp: {:.1}% AT",
                            bin.start_0based + 1,
                            bin.end_0based_exclusive,
                            bin.score * 100.0
                        ));
                    }
                }
                painter.hline(
                    rect.x_range(),
                    rect.center().y,
                    (1.0, Color32::from_black_alpha(65)),
                );
                ui.small(format!(
                    "1..{} bp | Midline 50% | Hover for bin values",
                    track.span_end_0based
                ));
            }
        }
    }
}
