//! Optional G15 panel for a single linear DNA viewport. Never part of ordinary exports.

use super::{Circle, Line, LinearExportViewport, Rectangle, Text, linear_svg};
use crate::engine::{GentleEngine, gene_probe_navigation::expression::ExpressionTracks};
use svg::node::element::{Group, Title};

/// Render a checked snapshot. The caller rechecks both local files before taking the engine lock.
pub fn export_expression_svg(
    engine: &GentleEngine,
    tracks: &ExpressionTracks,
    scale: f64,
    start: usize,
    span: usize,
) -> Result<String, String> {
    let dna = engine
        .state()
        .sequences
        .get(&tracks.seq_id)
        .ok_or("DNA not loaded")?;
    if !tracks.current(engine, &tracks.seq_id)
        || !tracks.matches_bases(dna.forward_bytes())
        || dna.is_circular()
        || dna.is_protein_sequence()
    {
        return Err("DNA target changed. Find the probe again.".into());
    }
    if !scale.is_finite() || scale <= 0.0 || span == 0 || start.saturating_add(span) > dna.len() {
        return Err("Invalid expression scale or DNA viewport".into());
    }
    let mut display = engine.state().display.clone();
    display.linear_view_start_bp = start;
    display.linear_view_span_bp = span;
    Ok(linear_svg(dna, &display, Some((tracks, scale))))
}

// The svg crate escapes markup; remove characters forbidden in XML 1.0.
fn clean(label: &str) -> String {
    label
        .chars()
        .filter(|&ch| {
            matches!(ch, '\t' | '\n' | '\r')
                || (ch >= ' ' && !matches!(ch, '\u{fffe}' | '\u{ffff}'))
        })
        .collect()
}

fn label(text: &str, x: f32, y: f32) -> Text {
    let full = clean(text);
    let mut short: String = full.chars().take(105).collect();
    if short.len() < full.len() {
        short.push_str("...");
    }
    Text::new(short)
        .set("x", x)
        .set("y", y)
        .set("font-size", 13)
        .set("fill", "#20364a")
        .add(Title::new(full))
}

fn cross(x: f32, y: f32) -> Group {
    let mut group = Group::new();
    for offset in [-3.0, 3.0] {
        group = group.add(
            Line::new()
                .set("x1", x - 3.0)
                .set("x2", x + 3.0)
                .set("y1", y - offset)
                .set("y2", y + offset)
                .set("stroke", "#334155"),
        );
    }
    group
}

pub(super) fn panel(
    tracks: &ExpressionTracks,
    scale: f64,
    viewport: LinearExportViewport,
    left: f32,
    right: f32,
    top: f32,
) -> (Group, f32) {
    let mut group = Group::new().set("data-gentle-role", "expression-tracks")
        .set("font-family", "monospace")
        .add(label(&format!("{} | {} | {} | saved logFC, colour limit +/-{}", tracks.gene, tracks.genome, tracks.seq_id, scale), left, top+18.0))
        .add(label("Blue: negative   White: zero   Red: positive   X: incomplete   Circles: junction edges, not splice calls", left, top+38.0));
    let mut y = top + 50.0;
    for band in tracks.layout(viewport.start_bp, viewport.span_bp, right - left) {
        let lane = &tracks.lanes[band.lane];
        if band.first {
            group = group.add(label(&lane.caption(), left, y + 14.0));
            y += 22.0;
        }
        let mid = y + 9.0;
        group = group.add(
            Line::new()
                .set("x1", left)
                .set("x2", right)
                .set("y1", mid)
                .set("y2", mid)
                .set("stroke", "#d9e2e8"),
        );
        for glyph in band.glyphs {
            let mark = &lane.marks[glyph.mark];
            let color = mark.color(scale);
            let [r, g, b] = color.unwrap_or([226, 230, 233]);
            let mut item = Group::new()
                .set("data-gentle-role", "expression-probe")
                .set("stroke", "#475569")
                .set("fill", format!("#{r:02x}{g:02x}{b:02x}"))
                .add(Title::new(clean(&tracks.tooltip(lane, mark))));
            if glyph.edges == [None; 2] {
                item = item.add(
                    Rectangle::new()
                        .set("x", left + glyph.x.0)
                        .set("y", y + 2.0)
                        .set("width", glyph.x.1 - glyph.x.0)
                        .set("height", 14),
                );
                if color.is_none() {
                    item = item.add(cross(left + (glyph.x.0 + glyph.x.1) * 0.5, mid));
                }
            } else {
                if let [Some(a), Some(b)] = glyph.edges {
                    item = item.add(
                        Line::new()
                            .set("x1", left + a)
                            .set("x2", left + b)
                            .set("y1", mid)
                            .set("y2", mid)
                            .set("stroke-dasharray", "3,3"),
                    );
                }
                for x in glyph.edges.into_iter().flatten() {
                    item = item.add(Circle::new().set("cx", left + x).set("cy", mid).set("r", 4));
                    if color.is_none() {
                        item = item.add(cross(left + x, mid));
                    }
                }
            }
            group = group.add(item);
        }
        y += 20.0;
    }
    (group, y + 12.0)
}
