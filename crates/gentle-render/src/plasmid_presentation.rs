//! Presentation-only SVG projection of explicitly selected circular-map geometry.

use std::f64::consts::{FRAC_PI_2, TAU};
use svg::Document;
use svg::node::element::{Circle, Group, Line, Path, Polyline, Rectangle, Text, Title};

pub const MAX_REGIONS: usize = 8;
pub const MAX_LABEL_CHARS: usize = 96;
pub const LABEL_FONT_PX: std::ops::RangeInclusive<u16> = 16..=48;
pub const MAX_COMPARISON_MAPS: usize = 3;
pub const MAX_RESTRICTION_SITES: usize = 512;

/// Default colors for presentation regions, in selection order.
pub const REGION_PALETTE: [[u8; 3]; MAX_REGIONS] = [
    [0, 121, 112],
    [179, 72, 43],
    [52, 94, 171],
    [130, 77, 146],
    [157, 101, 9],
    [63, 117, 56],
    [160, 62, 103],
    [73, 99, 123],
];

const INK: &str = "#152836";
const FONT: &str = "Aptos, Helvetica Neue, DejaVu Sans, sans-serif";
const TRACK_GAP: f64 = 20.0;
const BAND_WIDTH: f64 = 14.0;
const COMPARISON_RADIUS: f64 = 190.0;
const COMPARISON_LEADER_WIDTH: f64 = 4.0;
const CUT_INK: &str = "#ab0046";

/// One selected annotation or user-selected span, in 0-based half-open coordinates.
#[derive(Clone, Debug)]
pub struct Region {
    pub label: String,
    pub rgb: [u8; 3],
    pub spans: Vec<(usize, usize)>,
}

/// A circular figure request. The coordinate marker never changes region geometry.
pub struct Map<'a> {
    pub title: &'a str,
    pub len: usize,
    pub regions: &'a [Region],
    pub show_position_one: bool,
}

/// Coincident cuts on the reference strand share one tick and list each enzyme.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct RestrictionSite {
    /// Boundary after this one-based base; the circular origin is `map.len`.
    pub after_base: usize,
    pub enzymes: Vec<String>,
}

/// Optional export-only overlay, in stored reference-strand coordinates.
#[derive(Clone, Copy)]
pub struct RestrictionLayer<'a> {
    pub sites: &'a [RestrictionSite],
    pub label_font_px: u16,
}

/// Paint only the canvas; map geometry and styles are independent of this choice.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum Background {
    #[default]
    White,
    Transparent,
}

/// Same-scale vector scenes for individual map exports and the assembled slide.
pub struct Comparison {
    pub cards: Vec<String>,
    pub slide: String,
}

fn point(bp: f64, len: usize, radius: f64) -> (f64, f64) {
    let theta = bp / len as f64 * TAU - FRAC_PI_2;
    (radius * theta.cos(), radius * theta.sin())
}

fn text(value: &str, x: f64, y: f64, size: f64, anchor: &str) -> Text {
    Text::new(value)
        .set("x", x)
        .set("y", y)
        .set("fill", INK)
        .set("font-family", FONT)
        .set("font-size", size)
        .set("text-anchor", anchor)
}

fn valid_label(label: &str) -> bool {
    !label.trim().is_empty()
        && label.chars().count() <= MAX_LABEL_CHARS
        && !label
            .chars()
            .any(|c| c.is_control() || matches!(c, '\u{fffe}' | '\u{ffff}'))
}

fn overlaps(a: &Region, b: &Region) -> bool {
    a.spans.iter().any(|&(from, to)| {
        b.spans
            .iter()
            .any(|&(other_from, other_to)| from < other_to && other_from < to)
    })
}

struct Placement {
    lane: usize,
    anchor_bp: f64,
    right: bool,
    label_y: f64,
}

struct Scene {
    map: Group,
    left: f64,
    right: f64,
    top: f64,
    bottom: f64,
}

fn text_width(label: &str, font: f64) -> f64 {
    label.chars().count() as f64 * font * 1.15
}

fn leader_points(
    (x0, y0): (f64, f64), (x1, y1): (f64, f64), sign: f64,
    outer: f64, x: f64, y: f64, fan: bool,
) -> String {
    use std::fmt::Write as _;

    let mut points = format!("{x0:.3},{y0:.3} {x1:.3},{y1:.3}");
    let elbow = x.abs() - 21.0;
    if fan {
        let shoulder = outer + 24.0;
        // Move ordered rows outwards from a semicircle to a common column.
        // At fixed y, each intermediate boundary is farther out than the last.
        // This spreads nearby leaders immediately, even near either pole.
        for i in 1..16 {
            let t = (f64::from(i) / 16.0).powi(2);
            let row = y1 + (y - y1) * t;
            let edge = (shoulder * shoulder - row * row).max(0.0).sqrt();
            let column = sign * (edge + (elbow - edge) * t);
            write!(points, " {column:.3},{row:.3}").unwrap();
        }
    }
    write!(points, " {:.3},{y:.3} {:.3},{y:.3}", sign * elbow, x - sign * 8.0).unwrap();
    points
}

fn restriction_legend(sites: &[RestrictionSite], font: f64, top: f64) -> (Group, f64, f64) {
    let mut entries = Vec::new();
    for site in sites {
        let mut row = format!("{}: ", site.after_base);
        for (index, enzyme) in site.enzymes.iter().enumerate() {
            if index > 0 {
                if row.chars().count() + enzyme.chars().count() + 2 > 32 {
                    entries.push(row);
                    row = format!("{}: ", site.after_base);
                } else {
                    row.push_str(", ");
                }
            }
            row.push_str(enzyme);
        }
        entries.push(row);
    }
    let columns = entries.len().div_ceil(16).clamp(1, 4);
    let rows = entries.len().div_ceil(columns);
    let cell_width = entries.iter().map(|line| text_width(line, font)).fold(0.0, f64::max) + 32.0;
    let caption = "Restriction cuts | after reference base, clockwise from position 1";
    let caption_font = font.min(20.0);
    let width = (cell_width * columns as f64).max(text_width(caption, caption_font)) + 36.0;
    let left = -cell_width * columns as f64 / 2.0 + 8.0;
    let gap = font * 1.4;
    let mut legend = Group::new().set("data-gentle-role", "restriction-legend")
        .add(text(caption, 0.0, top + font, caption_font, "middle").set("font-weight", 600));
    for (index, row) in entries.iter().enumerate() {
        legend = legend.add(text(row, left + cell_width * (index / rows) as f64,
            top + font + gap * (1 + index % rows) as f64, font, "start")
            .set("fill", CUT_INK).set("data-gentle-role", "restriction-legend-row"));
    }
    (legend, width, top + font + gap * (rows + 1) as f64)
}

fn document(
    title: &str,
    width: f64,
    height: f64,
    contents: Group,
    background: Background,
) -> String {
    let mut document = Document::new()
        .set("viewBox", (0.0, 0.0, width, height))
        .set("width", width)
        .set("height", height)
        .add(Title::new(title));
    if background == Background::White {
        document = document.add(
            Rectangle::new()
                .set("width", width)
                .set("height", height)
                .set("fill", "#ffffff"),
        );
    }
    document.add(contents).to_string()
}

/// Render a self-contained SVG. Coordinates, names and colors come only from the caller.
pub fn render(
    title: &str,
    len: usize,
    label_font_px: u16,
    regions: &[Region],
) -> Result<String, String> {
    render_single(
        &Map {
            title,
            len,
            regions,
            show_position_one: false,
        },
        label_font_px,
        Background::White,
    )
}

/// Render one presentation map with the caller's coordinate marker preference.
pub fn render_single(
    map: &Map<'_>,
    label_font_px: u16,
    background: Background,
) -> Result<String, String> {
    render_single_with_restrictions(map, label_font_px, background, None)
}

/// Render one map with optional restriction cuts, preserving the original layout when off.
pub fn render_single_with_restrictions(
    map: &Map<'_>,
    label_font_px: u16,
    background: Background,
    restriction: Option<RestrictionLayer<'_>>,
) -> Result<String, String> {
    let scene = layout(map, label_font_px, false, restriction)?;
    Ok(scene_document(map, scene, background))
}

fn scene_document(map: &Map<'_>, scene: Scene, background: Background) -> String {
    document(
        &format!("{} | circular map | {} bp", map.title, map.len),
        scene.left + scene.right,
        scene.top + scene.bottom,
        scene.map.set(
            "transform",
            format!("translate({} {})", scene.left, scene.top),
        ),
        background,
    )
}

/// Use a common ring radius and drawing style, even when titles have different lengths.
pub fn render_comparison(
    maps: &[Map<'_>],
    label_font_px: u16,
    background: Background,
) -> Result<Comparison, String> {
    render_comparison_with_restrictions(maps, label_font_px, background, &[])
}

/// Apply the same overlay to comparison cards and their common-scale slide.
pub fn render_comparison_with_restrictions(
    maps: &[Map<'_>],
    label_font_px: u16,
    background: Background,
    restrictions: &[Option<RestrictionLayer<'_>>],
) -> Result<Comparison, String> {
    if !(2..=MAX_COMPARISON_MAPS).contains(&maps.len()) {
        return Err(format!(
            "Select 2-{MAX_COMPARISON_MAPS} maps for comparison"
        ));
    }
    if !restrictions.is_empty() && restrictions.len() != maps.len() {
        return Err("Supply one restriction setting per map".into());
    }
    let scenes = maps
        .iter()
        .enumerate()
        .map(|(i, map)| layout(map, label_font_px, true, restrictions.get(i).copied().flatten()))
        .collect::<Result<Vec<_>, _>>()?;
    let width = 1920.0;
    let height = 1080.0;
    let column = width / maps.len() as f64;
    let horizontal = scenes
        .iter()
        .map(|s| s.left.max(s.right))
        .fold(0.0, f64::max);
    let vertical = scenes
        .iter()
        .map(|s| s.top.max(s.bottom))
        .fold(0.0, f64::max);
    let scale = ((column - 16.0) / (2.0 * horizontal))
        .min((height - 24.0) / (2.0 * vertical))
        .min(1.0);
    // Keep the 4-unit leaders at least 1.8 pixels wide on the 1920-pixel slide.
    if scale < 0.45 {
        return Err(
            "The comparison is too dense for one slide. Shorten labels or select fewer regions."
                .into(),
        );
    }
    let mut slide = Group::new().set("data-gentle-role", "plasmid-comparison");
    let mut cards = Vec::new();
    for (index, (map, scene)) in maps.iter().zip(scenes).enumerate() {
        let x = column * (index as f64 + 0.5);
        slide = slide.add(scene.map.clone().set(
            "transform",
            format!("translate({x} {}) scale({scale})", height / 2.0),
        ));
        cards.push(scene_document(map, scene, background));
    }
    Ok(Comparison {
        cards,
        slide: document("Circular map comparison", width, height, slide, background),
    })
}

fn layout(
    map: &Map<'_>,
    label_font_px: u16,
    comparison: bool,
    restriction: Option<RestrictionLayer<'_>>,
) -> Result<Scene, String> {
    let Map {
        title,
        len,
        regions,
        show_position_one,
    } = *map;
    if len == 0 || !valid_label(title) {
        return Err(format!(
            "Enter a map title of 1-{MAX_LABEL_CHARS} characters and use a nonempty circular sequence"
        ));
    }
    if !LABEL_FONT_PX.contains(&label_font_px) || regions.is_empty() || regions.len() > MAX_REGIONS
    {
        return Err(format!(
            "Select 1-{MAX_REGIONS} regions and use a label size of 16-48 px"
        ));
    }
    for region in regions {
        if !valid_label(&region.label) {
            return Err(format!(
                "Export labels must contain 1-{MAX_LABEL_CHARS} characters"
            ));
        }
        if region.spans.is_empty()
            || region
                .spans
                .iter()
                .any(|&(from, to)| from >= to || to > len)
        {
            return Err(format!(
                "Region '{}' has no valid span within the map",
                region.label
            ));
        }
    }

    let (sites, cut_font) = if let Some(layer) = restriction {
        if !LABEL_FONT_PX.contains(&layer.label_font_px) {
            return Err("Use a restriction label size of 16-48 px".into());
        }
        if layer.sites.len() > MAX_RESTRICTION_SITES
            || layer.sites.iter().any(|site| !(1..=len).contains(&site.after_base)
                || site.enzymes.is_empty() || site.enzymes.iter().any(|name| !valid_label(name)))
        {
            return Err(format!("Use at most {MAX_RESTRICTION_SITES} valid restriction sites"));
        }
        (layer.sites, f64::from(layer.label_font_px))
    } else {
        (&[][..], 0.0)
    };
    let cut_labels = sites.iter().map(|site| {
        format!("{} {}", site.enzymes.join(" / "), site.after_base)
    }).collect::<Vec<_>>();
    let inline_cuts = !sites.is_empty() && sites.len() <= 24
        && cut_labels.iter().all(|label| label.chars().count() <= 36);
    let mut cut_placements = if inline_cuts {
        sites.iter().map(|site| {
            let anchor_bp = (site.after_base % len) as f64;
            let (x, y) = point(anchor_bp, len, 1.0);
            Placement { lane: 0, anchor_bp, right: x >= 0.0, label_y: y }
        }).collect::<Vec<_>>()
    } else {
        Vec::new()
    };
    let font = f64::from(label_font_px);
    let (title_size, ring, title_lines) = if comparison {
        let letters: Vec<_> = title.chars().collect();
        if letters.len() > 48 {
            return Err("Shorten the comparison title to at most 48 characters".into());
        }
        let lines = letters
            .chunks(12)
            .map(|row| row.iter().collect())
            .collect::<Vec<String>>();
        (26.0, COMPARISON_RADIUS, lines)
    } else {
        let size = (font + 14.0).clamp(34.0, 52.0);
        (
            size,
            // With an overlay, fit the title within the diameter rather than
            // shrinking the cut labels relative to an oversized backbone.
            (title.chars().count() as f64 * size * if sites.is_empty() { 0.58 } else { 0.34 }
                + 36.0).max(190.0),
            vec![title.to_string()],
        )
    };
    let mut placements: Vec<Placement> = Vec::with_capacity(regions.len());
    for (index, region) in regions.iter().enumerate() {
        let lane = (0..=index)
            .find(|&lane| {
                placements.iter().enumerate().all(|(other, placement)| {
                    placement.lane != lane || !overlaps(region, &regions[other])
                })
            })
            .expect("one new lane is always available");
        let &(from, to) = region
            .spans
            .iter()
            .max_by_key(|&&(from, to)| to - from)
            .unwrap();
        let anchor_bp = from as f64 + (to - from) as f64 * 0.5;
        let (x, y) = point(anchor_bp, len, 1.0);
        placements.push(Placement {
            lane,
            anchor_bp,
            right: x >= 0.0,
            label_y: y,
        });
    }

    let outer = ring + TRACK_GAP * placements.iter().map(|p| p.lane).max().unwrap_or(0) as f64;
    let label_x = outer + if inline_cuts { 112.0 } else if comparison { 40.0 } else { 64.0 };
    let mut label_width = regions
        .iter()
        .map(|region| region.label.chars().count())
        .max()
        .unwrap_or(0) as f64
        * font
        * 1.15;
    if inline_cuts {
        label_width = label_width.max(cut_labels.iter().map(|label| text_width(label, cut_font)).fold(0.0, f64::max));
    }
    let half_width = (label_x + label_width + 40.0).ceil().max(480.0);
    let row_font = if inline_cuts { font.max(cut_font) } else { font };
    let row_gap = row_font * 1.55;
    let rows = if inline_cuts {
        let all = placements.iter().chain(&cut_placements);
        let right = all.clone().filter(|placement| placement.right).count();
        right.max(all.count() - right)
    } else {
        regions.len()
    };
    let half_height = (outer + 70.0)
        .max(row_gap * rows as f64 * 0.5 + row_font + 28.0)
        .ceil()
        .max(280.0);

    // Keep connector order on each side, then pack the text without touching adjacent rows.
    for right in [false, true] {
        let mut side: Vec<_> = placements
            .iter_mut()
            .chain(&mut cut_placements)
            .filter(|placement| placement.right == right)
            .collect();
        side.sort_by(|a, b| a.label_y.total_cmp(&b.label_y));
        let mut next = -half_height + row_font + 24.0;
        for placement in &mut side {
            placement.label_y = (placement.label_y * (outer + 24.0)).max(next);
            next = placement.label_y + row_gap;
        }
        let mut next = half_height - row_font - 24.0;
        for placement in side.into_iter().rev() {
            placement.label_y = placement.label_y.min(next);
            next = placement.label_y - row_gap;
        }
    }

    let mut map = Group::new().set("data-gentle-role", "plasmid-map").add(
        Circle::new()
            .set("cx", 0)
            .set("cy", 0)
            .set("r", ring)
            .set("fill", "none")
            .set("stroke", "#8495a4")
            .set("stroke-width", 3)
            .set("data-gentle-role", "plasmid-backbone"),
    );
    let title_shift = (title_lines.len() - 1) as f64 * title_size * 0.56;
    for (index, line) in title_lines.iter().enumerate() {
        map = map.add(
            text(
                line,
                0.0,
                -8.0 - title_shift + index as f64 * title_size * 1.12,
                title_size,
                "middle",
            )
            .set("font-weight", 700)
            .set("data-gentle-role", "plasmid-name"),
        );
    }
    map = map.add(
        text(
            &format!("{len} bp"),
            0.0,
            title_size * 0.67 + title_shift,
            (font * 0.85).max(20.0),
            "middle",
        )
        .set("fill", "#405563")
        .set("data-gentle-role", "plasmid-length"),
    );

    let mut left = outer + BAND_WIDTH / 2.0;
    let mut right = left;
    let mut bottom = left;
    let mut top = if show_position_one {
        outer + 47.0
    } else {
        left
    };
    for (region, placement) in regions.iter().zip(placements) {
        let [red, green, blue] = region.rgb;
        let color = format!("#{red:02x}{green:02x}{blue:02x}");
        let radius = ring + placement.lane as f64 * TRACK_GAP;
        let mut glyph = Group::new()
            .set("data-gentle-role", "selected-region")
            .add(Title::new(region.label.as_str()));
        for &(from, to) in &region.spans {
            let span = Group::new()
                .set("fill", "none")
                .set("stroke", color.as_str())
                .set("stroke-width", BAND_WIDTH)
                .set("data-gentle-role", "region-span")
                .set("data-start-0based", from)
                .set("data-end-exclusive", to);
            glyph = glyph.add(if to - from == len {
                span.add(Circle::new().set("r", radius))
            } else {
                let (x0, y0) = point(from as f64, len, radius);
                let (x1, y1) = point(to as f64, len, radius);
                let large = u8::from(to - from > len / 2);
                span.add(Path::new().set(
                    "d",
                    format!("M {x0:.4} {y0:.4} A {radius} {radius} 0 {large} 1 {x1:.4} {y1:.4}"),
                ))
            });
        }
        let (x0, y0) = point(placement.anchor_bp, len, radius);
        let (x1, y1) = point(placement.anchor_bp, len, outer + 24.0);
        let sign = if placement.right { 1.0 } else { -1.0 };
        let y = placement.label_y;
        let x = sign * label_x;
        let extent = label_x + region.label.chars().count() as f64 * font * 1.15;
        if placement.right {
            right = right.max(extent);
        } else {
            left = left.max(extent);
        }
        top = top.max(-y + font * 0.75);
        bottom = bottom.max(y + font * 0.75);
        glyph = glyph
            .add(
                Polyline::new()
                    .set("points", leader_points((x0, y0), (x1, y1), sign, outer, x, y, inline_cuts))
                    .set("fill", "none")
                    .set("stroke", "#536775")
                    .set(
                        "stroke-width",
                        if comparison {
                            COMPARISON_LEADER_WIDTH
                        } else {
                            1.8
                        },
                    )
                    .set("data-gentle-role", "region-leader"),
            )
            .add(
                Circle::new()
                    .set("cx", x0)
                    .set("cy", y0)
                    .set("r", 2.7)
                    .set("fill", INK),
            )
            .add(
                text(
                    region.label.as_str(),
                    x,
                    y + font * 0.34,
                    font,
                    if placement.right { "start" } else { "end" },
                )
                .set("font-weight", 600)
                .set("data-gentle-role", "region-label"),
            );
        map = map.add(glyph);
    }
    let mut legend = None;
    for (index, site) in sites.iter().enumerate() {
        let bp = (site.after_base % len) as f64;
        let (x0, y0) = point(bp, len, ring - 10.0);
        let (x1, y1) = point(bp, len, ring + 13.0);
        let mut tick = Group::new()
            .set("data-gentle-role", "restriction-site")
            .set("data-cut-after-base", site.after_base)
            .add(Title::new(cut_labels[index].as_str()))
            .add(Line::new().set("x1", x0).set("y1", y0).set("x2", x1).set("y2", y1)
                .set("stroke", CUT_INK).set("stroke-width", 4));
        if let Some(placement) = cut_placements.get(index) {
            let sign = if placement.right { 1.0 } else { -1.0 };
            let x = sign * label_x;
            let y = placement.label_y;
            let extent = label_x + text_width(&cut_labels[index], cut_font);
            if placement.right { right = right.max(extent); } else { left = left.max(extent); }
            top = top.max(-y + cut_font * 0.75);
            bottom = bottom.max(y + cut_font * 0.75);
            tick = tick.add(Polyline::new()
                    .set("points", leader_points((x1, y1), point(bp, len, outer + 24.0), sign, outer, x, y, true))
                    .set("data-gentle-role", "restriction-leader")
                    .set("fill", "none").set("stroke", CUT_INK)
                    .set("stroke-width", if comparison { 3.2 } else { 1.7 }))
                .add(text(&cut_labels[index], x, y + cut_font * 0.34, cut_font,
                    if placement.right { "start" } else { "end" })
                    .set("data-gentle-role", "restriction-label")
                    .set("fill", CUT_INK).set("font-weight", 600));
        }
        map = map.add(tick);
    }
    if !sites.is_empty() && !inline_cuts {
        legend = Some(restriction_legend(sites, cut_font, if comparison { bottom + 30.0 } else { half_height }));
    }
    if show_position_one {
        let shift = if sites.iter().any(|site| site.after_base == len) { 22.0 } else { 0.0 };
        let y = -outer - BAND_WIDTH / 2.0 - 3.0 - shift;
        top = top.max(-y + 32.0);
        map = map.add(
            Group::new()
                .set("data-gentle-role", "coordinate-start")
                .set("data-position-1based", 1)
                .add(Title::new("Position 1 of the stored sequence"))
                .add(
                    Line::new()
                        .set("x1", 0)
                        .set("x2", 0)
                        .set("y1", y)
                        .set("y2", y - 10.0)
                        .set("stroke", "#6e7680")
                        .set("stroke-width", 2),
                )
                .add(text("1", 0.0, y - 16.0, 16.0, "middle").set("fill", "#6e7680")),
        );
    }
    let (extra_width, extra_bottom) = if let Some((group, width, end)) = legend {
        map = map.add(group);
        (width / 2.0, end)
    } else { (0.0, 0.0) };
    if comparison {
        let padded = |extent: f64| (extent + 18.0).ceil();
        Ok(Scene {
            map,
            left: padded(left.max(extra_width)),
            right: padded(right.max(extra_width)),
            top: padded(top),
            bottom: padded(bottom.max(extra_bottom)),
        })
    } else {
        Ok(Scene {
            map,
            left: half_width.max(extra_width.ceil()),
            right: half_width.max(extra_width.ceil()),
            top: half_height,
            bottom: half_height.max(extra_bottom.ceil()),
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use svg::node::Attributes;
    use svg::parser::Event;

    fn elements(svg: &str, role: &str) -> Vec<Attributes> {
        svg::read(svg)
            .unwrap()
            .filter_map(|event| match event {
                Event::Error(err) => panic!("Invalid SVG: {err}"),
                Event::Tag(_, _, attrs)
                    if attrs
                        .get("data-gentle-role")
                        .is_some_and(|value| &**value == role) =>
                {
                    Some(attrs)
                }
                _ => None,
            })
            .collect()
    }

    fn fixture(name: &str, rgb: [u8; 3], spans: &[(usize, usize)]) -> Region {
        Region {
            label: name.into(),
            rgb,
            spans: spans.to_vec(),
        }
    }

    #[test]
    fn plasmid_presentation_puc19_preserves_geometry_and_selected_styles() {
        // Geometry only; no DNA bases. The public NEB pUC19 map (L09137)
        // gives ori 867..1455, bla 1626..2486 and MCS 397..454 (1-based inclusive).
        // Source: https://media.neb.com/m/bd28765a734dba9/original/us_neb_catalog_technicalreference_2025_26.pdf#page=382
        let regions = [
            fixture("ori", [0, 121, 112], &[(866, 1455)]),
            fixture("bla", [179, 72, 43], &[(1625, 2486)]),
            fixture("MCS", [52, 94, 171], &[(396, 454)]),
        ];
        let svg = render("pUC19", 2686, 32, &regions).unwrap();
        assert_eq!(render("pUC19", 2686, 32, &regions).unwrap(), svg);
        assert!(elements(&svg, "coordinate-start").is_empty());
        let marked = render_single(
            &Map {
                title: "pUC19",
                len: 2686,
                regions: &regions,
                show_position_one: true,
            },
            32,
            Background::White,
        )
        .unwrap();
        let marks = elements(&marked, "coordinate-start");
        assert_eq!(marks.len(), 1);
        assert_eq!(&*marks[0]["data-position-1based"], "1");
        assert!(marked.lines().any(|line| line.trim() == "1"));
        assert_eq!(
            elements(&marked, "region-span"),
            elements(&svg, "region-span")
        );
        for (role, label) in [("plasmid-name", "pUC19"), ("plasmid-length", "2686 bp")] {
            let labels = elements(&svg, role);
            assert_eq!(labels.len(), 1);
            assert_eq!(&*labels[0]["x"], "0");
            assert_eq!(&*labels[0]["text-anchor"], "middle");
            assert!(svg.lines().any(|line| line.trim() == label));
        }
        let spans = elements(&svg, "region-span");
        assert_eq!(spans.len(), 3);
        for ((attributes, region), color) in spans
            .iter()
            .zip(&regions)
            .zip(["#007970", "#b3482b", "#345eab"])
        {
            assert_eq!(&*attributes["stroke"], color);
            assert_eq!(
                attributes["data-start-0based"].parse::<usize>().unwrap(),
                region.spans[0].0
            );
            assert_eq!(
                attributes["data-end-exclusive"].parse::<usize>().unwrap(),
                region.spans[0].1
            );
            assert!(svg.lines().any(|line| line.trim() == region.label));
        }
        for font_px in [16, 32, 48] {
            let resized = render("pUC19", 2686, font_px, &regions).unwrap();
            let labels = elements(&resized, "region-label");
            assert_eq!(labels.len(), 3);
            assert!(
                labels
                    .iter()
                    .all(|attrs| attrs["font-size"].parse::<u16>().unwrap() == font_px)
            );
        }
    }

    #[test]
    fn plasmid_comparison_preserves_equal_geometry_and_the_short_pgl3_mcs() {
        // Published 1-based inclusive map ranges, converted to half-open spans.
        // AF025846.2 (GenBank), Thermo Fisher COL115538, and Promega TM033 Fig. 1.
        let prl = [fixture("Rluc", [179, 72, 43], &[(1033, 1969)])];
        let pcdna = [fixture("MCS", [52, 94, 171], &[(894, 1010)])];
        let pgl = [fixture("MCS", [52, 94, 171], &[(0, 58)])];
        let maps = [
            Map {
                title: "pRL-TK",
                len: 4045,
                regions: &prl,
                show_position_one: false,
            },
            Map {
                title: "pcDNA3.1(+)",
                len: 5428,
                regions: &pcdna,
                show_position_one: true,
            },
            Map {
                title: "pGL3-Basic",
                len: 4818,
                regions: &pgl,
                show_position_one: false,
            },
        ];
        let comparison = render_comparison(&maps, 30, Background::White).unwrap();
        assert_eq!(comparison.cards.len(), 3);
        assert!(comparison.slide.contains("viewBox=\"0 0 1920 1080\""));
        let placements = elements(&comparison.slide, "plasmid-map");
        let projected_scale: Vec<f64> = placements
            .iter()
            .map(|attrs| {
                attrs["transform"]
                    .split_once("scale(")
                    .unwrap()
                    .1
                    .trim_end_matches(')')
                    .parse()
                    .unwrap()
            })
            .collect();
        assert_eq!(placements.len(), 3);
        assert!(projected_scale.iter().all(|&scale| scale == projected_scale[0] && scale * COMPARISON_LEADER_WIDTH >= 1.8));
        for card in &comparison.cards {
            assert_eq!(&*elements(card, "plasmid-backbone")[0]["r"], "190");
            assert_eq!(&*elements(card, "plasmid-name")[0]["font-size"], "26");
            assert_eq!(&*elements(card, "region-label")[0]["font-size"], "30");
            assert_eq!(&*elements(card, "region-span")[0]["stroke-width"], "14");
            assert_eq!(&*elements(card, "region-leader")[0]["stroke-width"], "4");
            assert!(
                !card.contains("width=\"960\""),
                "comparison cards use tight bounds"
            );
        }
        assert_eq!(elements(&comparison.slide, "coordinate-start").len(), 1);
        let mcs = &elements(&comparison.cards[2], "region-span")[0];
        assert_eq!(&*mcs["data-start-0based"], "0");
        assert_eq!(&*mcs["data-end-exclusive"], "58");
        assert!(comparison.cards[2].contains("<path d=\"M 0.0000 -190.0000 A 190 190"));
    }

    #[test]
    fn plasmid_transparent_exports_only_remove_canvas_paint() {
        // Promega TM033 Fig. 1: the pGL3-Basic multiple cloning region is bases 1..58.
        let regions = [fixture("MCS", [52, 94, 171], &[(0, 58)])];
        let maps = [
            Map {
                title: "pGL3-Basic",
                len: 4818,
                regions: &regions,
                show_position_one: true,
            },
            Map {
                title: "Synthetic control",
                len: 4800,
                regions: &regions,
                show_position_one: false,
            },
        ];
        let compare = |white: &str, transparent: &str| {
            let canvas =
                |line: &str| line.starts_with("<rect ") && line.contains("fill=\"#ffffff\"");
            assert_eq!(white.lines().filter(|line| canvas(line)).count(), 1);
            assert!(!transparent.lines().any(canvas));
            assert!(
                white
                    .lines()
                    .filter(|line| !canvas(line))
                    .eq(transparent.lines())
            );
            for role in ["region-span", "region-label", "region-leader"] {
                assert!(!elements(transparent, role).is_empty());
            }
        };
        compare(
            &render_single(&maps[0], 30, Background::White).unwrap(),
            &render_single(&maps[0], 30, Background::Transparent).unwrap(),
        );
        let white = render_comparison(&maps, 30, Background::White).unwrap();
        let transparent = render_comparison(&maps, 30, Background::Transparent).unwrap();
        compare(&white.slide, &transparent.slide);
        assert_eq!(white.cards.len(), transparent.cards.len());
        for (white, transparent) in white.cards.iter().zip(&transparent.cards) {
            compare(white, transparent);
        }
    }

    #[test]
    fn plasmid_presentation_keeps_overlaps_origin_splits_and_labels_distinct() {
        let regions: Vec<_> = (0..MAX_REGIONS)
            .map(|i| {
                fixture(
                    &format!("Region {i} & <control>"),
                    [7, 22, 111],
                    &[(90 + i, 100), (0, 10)],
                )
            })
            .collect();
        let svg = render("Toy", 100, 48, &regions).unwrap();
        assert_eq!(elements(&svg, "region-span").len(), 2 * MAX_REGIONS);
        assert!(svg.contains("&amp; &lt;control&gt;"));
        assert_eq!(svg.matches("stroke=\"#07166f\"").count(), 2 * MAX_REGIONS);
        for radius in (190..=330).step_by(20) {
            // Distinct radial bands for mutually overlapping selections.
            assert!(svg.contains(&format!(" A {radius} {radius} ")));
        }
        let mut ys: Vec<_> = elements(&svg, "region-label")
            .iter()
            .map(|attrs| attrs["y"].parse::<f64>().unwrap())
            .collect();
        ys.sort_by(f64::total_cmp);
        assert!(ys.windows(2).all(|pair| pair[1] - pair[0] > 48.0));
    }

    #[test]
    fn plasmid_presentation_fans_clustered_cuts_and_region_labels_in_order() {
        let regions = [fixture("MCS", [52, 94, 171], &[(395, 452)])];
        let map = Map { title: "Test", len: 2686, regions: &regions, show_position_one: true };
        let sites = (400..410).map(|after_base| RestrictionSite {
            after_base,
            enzymes: vec!["ToyCut".into()],
        }).collect::<Vec<_>>();
        let scene = layout(&map, 32, false, Some(RestrictionLayer { sites: &sites, label_font_px: 28 })).unwrap();
        let (right, top, bottom) = (scene.right, scene.top, scene.bottom);
        let svg = scene_document(&map, scene, Background::Transparent);
        assert_eq!(elements(&svg, "restriction-site").len(), 10);
        assert!(elements(&svg, "restriction-legend").is_empty());
        let mut rows = elements(&svg, "restriction-label");
        rows.extend(elements(&svg, "region-label"));
        let number = |attr: &Attributes, key: &str| attr[key].parse::<f64>().unwrap();
        let mut ys = Vec::new();
        for row in &rows {
            let (x, y, font) = (number(row, "x"), number(row, "y"), number(row, "font-size"));
            let label = if &*row["data-gentle-role"] == "region-label" { "MCS" } else { "ToyCut 409" };
            assert!(x > 0.0 && x + text_width(label, font) < right);
            assert!(y - font > -top && y < bottom);
            ys.push(y);
        }
        ys.sort_by(f64::total_cmp);
        assert!(ys.windows(2).all(|pair| pair[1] - pair[0] > 32.0));

        let mut leaders = elements(&svg, "restriction-leader");
        leaders.extend(elements(&svg, "region-leader"));
        let mut fan: Vec<_> = leaders.iter().map(|leader| {
            let ys: Vec<_> = leader["points"].split_whitespace().map(|point| {
                point.split_once(',').unwrap().1.parse::<f64>().unwrap()
            }).collect();
            (ys[1], *ys.last().unwrap())
        }).collect();
        fan.sort_by(|a, b| a.0.total_cmp(&b.0));
        assert!(fan.windows(2).all(|pair| pair[0].0 < pair[1].0 && pair[0].1 < pair[1].1));
    }

    #[test]
    fn plasmid_presentation_fans_near_origin_without_a_shared_horizontal_rail() {
        let regions = [fixture("MCS", [52, 94, 171], &[(0, 58)])];
        let map = Map { title: "Test", len: 4818, regions: &regions, show_position_one: true };
        let sites = [5, 11, 28, 32, 36, 53].map(|after_base| RestrictionSite {
            after_base,
            enzymes: vec!["ToyCut".into()],
        });
        let svg = render_single_with_restrictions(
            &map, 32, Background::White,
            Some(RestrictionLayer { sites: &sites, label_font_px: 28 }),
        ).unwrap();
        let mut ys: Vec<_> = elements(&svg, "restriction-leader").iter().map(|leader| {
            leader["points"].split_whitespace().nth(9).unwrap()
                .split_once(',').unwrap().1.parse::<f64>().unwrap()
        }).collect();
        ys.sort_by(f64::total_cmp);
        assert_eq!(ys.len(), 6);
        assert!(ys.windows(2).all(|pair| pair[1] - pair[0] > 4.0));
    }

    #[test]
    fn plasmid_presentation_legend_keeps_all_ticks_and_the_origin() {
        let regions = [fixture("MCS", [52, 94, 171], &[(0, 40)])];
        let map = Map { title: "Test", len: 100, regions: &regions, show_position_one: true };
        let sites = (75..=100).map(|after_base| RestrictionSite {
            after_base,
            enzymes: vec!["ToyCut".into()],
        }).collect::<Vec<_>>();
        let layer = Some(RestrictionLayer { sites: &sites, label_font_px: 26 });
        let svg = render_single_with_restrictions(&map, 30, Background::Transparent, layer).unwrap();
        assert_eq!(elements(&svg, "restriction-site").len(), sites.len());
        assert_eq!(elements(&svg, "restriction-legend-row").len(), sites.len());
        assert_eq!(elements(&svg, "coordinate-start").len(), 1);
        assert!(svg.contains("data-cut-after-base=\"100\""));
        assert!(svg.contains("100: ToyCut"));
        assert!(elements(&svg, "restriction-leader").is_empty());
        assert_eq!(
            render_single_with_restrictions(&map, 30, Background::Transparent,
                Some(RestrictionLayer { sites: &[], label_font_px: 48 })).unwrap(),
            render_single(&map, 30, Background::Transparent).unwrap(),
        );
    }

    #[test]
    fn plasmid_presentation_refuses_invalid_regions_and_sizes() {
        let whole = fixture("Whole map", [20, 50, 90], &[(0, 100)]);
        assert!(
            render("Toy", 100, 32, std::slice::from_ref(&whole))
                .unwrap()
                .contains("<circle r=\"190\"/>")
        );
        assert!(render("Toy", 100, 49, std::slice::from_ref(&whole)).is_err());
        assert!(render("Toy", 100, 32, &[]).is_err());
        let bad = fixture("Out of bounds", [20, 50, 90], &[(90, 101)]);
        assert!(render("Toy", 100, 32, &[bad]).is_err());
    }
}
