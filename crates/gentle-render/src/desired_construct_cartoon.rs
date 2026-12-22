//! Deterministic desired-construct SVGs from an explicit presentation spec.
//!
//! This module deliberately knows nothing about genes, promoters, TSS inference
//! or project state. Callers project their domain contract into stable segment
//! and boundary identities. Presentation changes can then be made here without
//! changing biological intent or persistence.

use std::collections::BTreeSet;
use std::f32::consts::PI;

/// Presentation schema for one desired-construct diagram.
pub const DESIRED_CONSTRUCT_CARTOON_SPEC_SCHEMA: &str = "gentle.desired_construct_cartoon_spec.v1";

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum DesiredConstructCartoonTopology {
    Circular,
    Linear,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum DesiredConstructCartoonOrientation {
    Forward,
    Reverse,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum DesiredConstructCartoonKnowledge {
    ExactSequence,
    ProjectSequence,
    SemanticRequirement,
    UnknownPlaceholder,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum DesiredConstructCartoonAuthority {
    UserFixed,
    PlannerFlexible,
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct DesiredConstructCartoonSegment {
    pub id: String,
    pub label: String,
    pub feature_kind: String,
    pub orientation: DesiredConstructCartoonOrientation,
    pub knowledge: DesiredConstructCartoonKnowledge,
    pub authority: DesiredConstructCartoonAuthority,
    /// Optional factual length hint. The default renderer remains schematic.
    pub length_hint_bp: Option<usize>,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum DesiredConstructBoundaryGlyph {
    Junction,
    TranscriptionStart,
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct DesiredConstructCartoonBoundary {
    pub id: String,
    /// Stable segment identity immediately before this boundary in display order.
    pub after_segment_id: String,
    pub glyph: DesiredConstructBoundaryGlyph,
    pub label: String,
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct DesiredConstructCartoonSpec {
    pub schema: String,
    pub id: String,
    pub title: String,
    pub topology: DesiredConstructCartoonTopology,
    pub segments: Vec<DesiredConstructCartoonSegment>,
    pub boundaries: Vec<DesiredConstructCartoonBoundary>,
    pub disclosures: Vec<String>,
}

impl DesiredConstructCartoonSpec {
    pub fn validate(&self) -> Result<(), String> {
        if self.schema != DESIRED_CONSTRUCT_CARTOON_SPEC_SCHEMA {
            return Err(format!(
                "Unsupported desired-construct cartoon schema '{}'",
                self.schema
            ));
        }
        if self.id.trim().is_empty() || self.title.trim().is_empty() {
            return Err("Cartoon id and title are required".into());
        }
        if self.topology != DesiredConstructCartoonTopology::Circular {
            return Err("Only circular desired-construct cartoons are supported".into());
        }
        if self.segments.is_empty() {
            return Err("At least one cartoon segment is required".into());
        }
        let mut ids = BTreeSet::new();
        for segment in &self.segments {
            if segment.id.trim().is_empty()
                || segment.label.trim().is_empty()
                || !ids.insert(segment.id.as_str())
            {
                return Err(format!("Invalid or duplicate segment id '{}'", segment.id));
            }
        }
        let mut boundary_ids = BTreeSet::new();
        for boundary in &self.boundaries {
            if boundary.id.trim().is_empty()
                || !boundary_ids.insert(boundary.id.as_str())
                || !ids.contains(boundary.after_segment_id.as_str())
            {
                return Err(format!("Invalid cartoon boundary '{}'", boundary.id));
            }
        }
        Ok(())
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum DesiredConstructLabelLayout {
    /// All text remains horizontal; leader lines bind labels to segments.
    HorizontalCallouts,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct DesiredConstructCartoonStyle {
    pub label_layout: DesiredConstructLabelLayout,
    /// Show plain segment junctions. Semantic glyphs such as an explicitly
    /// supplied TSS remain visible independently of this presentation choice.
    pub show_junction_markers: bool,
    pub show_legend: bool,
    pub show_disclosures: bool,
}

impl Default for DesiredConstructCartoonStyle {
    fn default() -> Self {
        Self {
            label_layout: DesiredConstructLabelLayout::HorizontalCallouts,
            show_junction_markers: false,
            show_legend: true,
            show_disclosures: true,
        }
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum DesiredConstructCartoonRegionKind {
    Segment,
    Boundary,
}

/// Stable hit region in SVG viewBox coordinates.
#[derive(Clone, Debug, PartialEq)]
pub struct DesiredConstructCartoonRegion {
    pub id: String,
    pub kind: DesiredConstructCartoonRegionKind,
    pub bounds: [f32; 4],
}

#[derive(Clone, Copy)]
struct Layout {
    width: f32,
    height: f32,
    center_x: f32,
    center_y: f32,
    outer_radius: f32,
    inner_radius: f32,
    label_width: f32,
    label_height: f32,
    left_label_x: f32,
    right_label_x: f32,
}

fn layout_for(spec: &DesiredConstructCartoonSpec) -> Layout {
    let right = spec.segments.len().div_ceil(2);
    let left = spec.segments.len() - right;
    let lanes = left.max(right).max(3) as f32;
    let height = (230.0 + lanes * 76.0).max(620.0);
    Layout {
        width: 1120.0,
        height,
        center_x: 560.0,
        center_y: height * 0.48,
        outer_radius: 190.0,
        inner_radius: 116.0,
        label_width: 270.0,
        label_height: 62.0,
        left_label_x: 38.0,
        right_label_x: 812.0,
    }
}

fn polar(cx: f32, cy: f32, radius: f32, angle_degrees: f32) -> (f32, f32) {
    let radians = (angle_degrees - 90.0) * PI / 180.0;
    (cx + radius * radians.cos(), cy + radius * radians.sin())
}

fn segment_path(layout: Layout, start: f32, end: f32) -> String {
    let (outer_start_x, outer_start_y) =
        polar(layout.center_x, layout.center_y, layout.outer_radius, start);
    let (outer_end_x, outer_end_y) =
        polar(layout.center_x, layout.center_y, layout.outer_radius, end);
    let (inner_end_x, inner_end_y) =
        polar(layout.center_x, layout.center_y, layout.inner_radius, end);
    let (inner_start_x, inner_start_y) =
        polar(layout.center_x, layout.center_y, layout.inner_radius, start);
    let large_arc = i32::from(end - start > 180.0);
    format!(
        "M {outer_start_x:.1} {outer_start_y:.1} A {outer:.1} {outer:.1} 0 {large_arc} 1 {outer_end_x:.1} {outer_end_y:.1} L {inner_end_x:.1} {inner_end_y:.1} A {inner:.1} {inner:.1} 0 {large_arc} 0 {inner_start_x:.1} {inner_start_y:.1} Z",
        outer = layout.outer_radius,
        inner = layout.inner_radius,
    )
}

fn escape_xml(value: &str) -> String {
    value
        .replace('&', "&amp;")
        .replace('<', "&lt;")
        .replace('>', "&gt;")
        .replace('"', "&quot;")
        .replace('\'', "&apos;")
}

fn knowledge_label(value: DesiredConstructCartoonKnowledge) -> &'static str {
    match value {
        DesiredConstructCartoonKnowledge::ExactSequence => "exact sequence",
        DesiredConstructCartoonKnowledge::ProjectSequence => "project-bound sequence",
        DesiredConstructCartoonKnowledge::SemanticRequirement => "semantic requirement",
        DesiredConstructCartoonKnowledge::UnknownPlaceholder => "unknown sequence",
    }
}

fn orientation_label(value: DesiredConstructCartoonOrientation) -> &'static str {
    match value {
        DesiredConstructCartoonOrientation::Forward => "forward",
        DesiredConstructCartoonOrientation::Reverse => "reverse",
    }
}

fn authority_label(value: DesiredConstructCartoonAuthority) -> &'static str {
    match value {
        DesiredConstructCartoonAuthority::UserFixed => "user-fixed",
        DesiredConstructCartoonAuthority::PlannerFlexible => "planner-flexible",
    }
}

fn fill_for(value: DesiredConstructCartoonKnowledge) -> &'static str {
    match value {
        DesiredConstructCartoonKnowledge::ExactSequence => "#f2c94c",
        DesiredConstructCartoonKnowledge::ProjectSequence => "#56ccf2",
        DesiredConstructCartoonKnowledge::SemanticRequirement => "#6fcf97",
        DesiredConstructCartoonKnowledge::UnknownPlaceholder => "url(#dc_unknown)",
    }
}

fn evenly_spaced_y(index: usize, count: usize, layout: Layout) -> f32 {
    let top = 128.0;
    let bottom = layout.height - 132.0 - layout.label_height;
    if count <= 1 {
        return (top + bottom) * 0.5;
    }
    top + (bottom - top) * index as f32 / (count - 1) as f32
}

fn render_invalid(spec: &DesiredConstructCartoonSpec, message: &str) -> String {
    format!(
        "<svg xmlns=\"http://www.w3.org/2000/svg\" width=\"720\" height=\"180\" viewBox=\"0 0 720 180\" role=\"img\" data-desired-construct-id=\"{}\"><rect width=\"720\" height=\"180\" fill=\"#fff8f6\"/><text x=\"30\" y=\"55\" font-family=\"sans-serif\" font-size=\"24\" font-weight=\"700\" fill=\"#7d2c20\">Invalid desired-construct cartoon</text><text x=\"30\" y=\"98\" font-family=\"sans-serif\" font-size=\"16\" fill=\"#593b36\">{}</text></svg>",
        escape_xml(&spec.id),
        escape_xml(message)
    )
}

/// Render one presentation spec with the default style.
pub fn render_desired_construct_cartoon_svg(spec: &DesiredConstructCartoonSpec) -> String {
    render_desired_construct_cartoon_svg_with_style(spec, DesiredConstructCartoonStyle::default())
}

/// Render one presentation spec with an explicit, non-persisted visual style.
pub fn render_desired_construct_cartoon_svg_with_style(
    spec: &DesiredConstructCartoonSpec,
    style: DesiredConstructCartoonStyle,
) -> String {
    render_desired_construct_cartoon_with_regions(spec, style).0
}

/// Render SVG and stable hit regions from the same geometry.
pub fn render_desired_construct_cartoon_with_regions(
    spec: &DesiredConstructCartoonSpec,
    style: DesiredConstructCartoonStyle,
) -> (String, Vec<DesiredConstructCartoonRegion>) {
    if let Err(message) = spec.validate() {
        return (render_invalid(spec, &message), vec![]);
    }
    let layout = layout_for(spec);
    let count = spec.segments.len();
    let sweep = 360.0 / count as f32;
    let gap = 2.2_f32.min(sweep * 0.12);
    let mut sides = vec![false; count];
    let mut left = vec![];
    let mut right = vec![];
    for index in 0..count {
        let middle = index as f32 * sweep + sweep * 0.5;
        let (x, y) = polar(
            layout.center_x,
            layout.center_y,
            layout.outer_radius,
            middle,
        );
        if x < layout.center_x {
            sides[index] = false;
            left.push((index, y));
        } else {
            sides[index] = true;
            right.push((index, y));
        }
    }
    left.sort_by(|a, b| a.1.total_cmp(&b.1));
    right.sort_by(|a, b| a.1.total_cmp(&b.1));
    let mut label_y = vec![0.0; count];
    for (lane, (index, _)) in left.iter().enumerate() {
        label_y[*index] = evenly_spaced_y(lane, left.len(), layout);
    }
    for (lane, (index, _)) in right.iter().enumerate() {
        label_y[*index] = evenly_spaced_y(lane, right.len(), layout);
    }

    let mut regions = vec![];
    let mut svg = format!(
        "<svg xmlns=\"http://www.w3.org/2000/svg\" width=\"{:.0}\" height=\"{:.0}\" viewBox=\"0 0 {:.0} {:.0}\" role=\"img\" aria-labelledby=\"dc_title dc_desc\" data-desired-construct-id=\"{}\" data-label-layout=\"horizontal_callouts\">",
        layout.width,
        layout.height,
        layout.width,
        layout.height,
        escape_xml(&spec.id)
    );
    svg.push_str(&format!(
        "<title id=\"dc_title\">{}</title><desc id=\"dc_desc\">Schematic desired-construct constraint diagram; segment sizes are not to scale.</desc>",
        escape_xml(&spec.title)
    ));
    svg.push_str("<defs><pattern id=\"dc_unknown\" width=\"12\" height=\"12\" patternUnits=\"userSpaceOnUse\"><rect width=\"12\" height=\"12\" fill=\"#e7ebee\"/><path d=\"M-3 3 L3 -3 M0 12 L12 0 M9 15 L15 9\" stroke=\"#9aa7ad\" stroke-width=\"3\"/></pattern><marker id=\"dc_tss_arrow\" markerWidth=\"10\" markerHeight=\"10\" refX=\"8\" refY=\"5\" orient=\"auto\"><path d=\"M0 0 L10 5 L0 10 Z\" fill=\"#0f5966\"/></marker></defs>");
    svg.push_str(&format!(
        "<rect width=\"{:.0}\" height=\"{:.0}\" fill=\"#f8fbfa\"/><text x=\"38\" y=\"50\" font-family=\"sans-serif\" font-size=\"28\" font-weight=\"700\" fill=\"#123746\">{}</text><text x=\"38\" y=\"78\" font-family=\"sans-serif\" font-size=\"14\" fill=\"#45636c\">Target intent · schematic geometry · not evidence of material or function</text>",
        layout.width,
        layout.height,
        escape_xml(&spec.title)
    ));

    for (index, segment) in spec.segments.iter().enumerate() {
        let start = index as f32 * sweep + gap * 0.5;
        let end = (index + 1) as f32 * sweep - gap * 0.5;
        let middle = (start + end) * 0.5;
        let path = segment_path(layout, start, end);
        let dash = matches!(
            segment.authority,
            DesiredConstructCartoonAuthority::PlannerFlexible
        )
        .then_some(" stroke-dasharray=\"10 7\"")
        .unwrap_or("");
        svg.push_str(&format!(
            "<path d=\"{path}\" fill=\"{}\" stroke=\"#173f4a\" stroke-width=\"3\"{dash} data-segment-id=\"{}\" data-feature-kind=\"{}\" data-knowledge=\"{}\" data-authority=\"{}\" data-orientation=\"{}\"/>",
            fill_for(segment.knowledge),
            escape_xml(&segment.id),
            escape_xml(&segment.feature_kind),
            knowledge_label(segment.knowledge).replace(' ', "_"),
            authority_label(segment.authority).replace('-', "_"),
            orientation_label(segment.orientation),
        ));
        let (anchor_x, anchor_y) = polar(
            layout.center_x,
            layout.center_y,
            layout.outer_radius + 4.0,
            middle,
        );
        let right_side = sides[index];
        let box_x = if right_side {
            layout.right_label_x
        } else {
            layout.left_label_x
        };
        let box_y = label_y[index];
        let edge_x = if right_side {
            box_x
        } else {
            box_x + layout.label_width
        };
        let elbow_x = if right_side {
            anchor_x + 34.0
        } else {
            anchor_x - 34.0
        };
        let target_y = box_y + layout.label_height * 0.5;
        svg.push_str(&format!(
            "<path d=\"M {anchor_x:.1} {anchor_y:.1} L {elbow_x:.1} {target_y:.1} L {edge_x:.1} {target_y:.1}\" fill=\"none\" stroke=\"#56727a\" stroke-width=\"2\"/><rect x=\"{box_x:.1}\" y=\"{box_y:.1}\" width=\"{:.1}\" height=\"{:.1}\" rx=\"10\" fill=\"#ffffff\" stroke=\"#bfd0d4\" data-label-for=\"{}\"/><text x=\"{:.1}\" y=\"{:.1}\" font-family=\"sans-serif\" font-size=\"17\" font-weight=\"700\" fill=\"#123746\">{}</text><text x=\"{:.1}\" y=\"{:.1}\" font-family=\"sans-serif\" font-size=\"12\" fill=\"#45636c\">{} · {} · {}</text>",
            layout.label_width,
            layout.label_height,
            escape_xml(&segment.id),
            box_x + 14.0,
            box_y + 24.0,
            escape_xml(&segment.label),
            box_x + 14.0,
            box_y + 46.0,
            escape_xml(knowledge_label(segment.knowledge)),
            escape_xml(authority_label(segment.authority)),
            escape_xml(orientation_label(segment.orientation)),
        ));
        regions.push(DesiredConstructCartoonRegion {
            id: segment.id.clone(),
            kind: DesiredConstructCartoonRegionKind::Segment,
            bounds: [box_x, box_y, layout.label_width, layout.label_height],
        });
    }

    for boundary in &spec.boundaries {
        let index = spec
            .segments
            .iter()
            .position(|segment| segment.id == boundary.after_segment_id)
            .expect("validated boundary segment");
        let angle = (index + 1) as f32 * sweep;
        let (x1, y1) = polar(
            layout.center_x,
            layout.center_y,
            layout.outer_radius + 10.0,
            angle - 7.0,
        );
        let (x2, y2) = polar(
            layout.center_x,
            layout.center_y,
            layout.outer_radius + 10.0,
            angle + 7.0,
        );
        match boundary.glyph {
            DesiredConstructBoundaryGlyph::Junction => {
                if style.show_junction_markers {
                    svg.push_str(&format!(
                        "<circle cx=\"{x2:.1}\" cy=\"{y2:.1}\" r=\"5\" fill=\"#ffffff\" stroke=\"#0f5966\" stroke-width=\"2\" data-boundary-id=\"{}\" data-boundary-glyph=\"junction\"/>",
                        escape_xml(&boundary.id)
                    ));
                }
            }
            DesiredConstructBoundaryGlyph::TranscriptionStart => {
                svg.push_str(&format!(
                    "<path d=\"M {x1:.1} {y1:.1} Q {:.1} {:.1} {x2:.1} {y2:.1}\" fill=\"none\" stroke=\"#0f5966\" stroke-width=\"4\" marker-end=\"url(#dc_tss_arrow)\" data-boundary-id=\"{}\" data-boundary-glyph=\"transcription_start\"/><text x=\"{:.1}\" y=\"{:.1}\" font-family=\"sans-serif\" font-size=\"13\" font-weight=\"700\" fill=\"#0f5966\">{}</text>",
                    (x1 + x2) * 0.5,
                    (y1 + y2) * 0.5 - 16.0,
                    escape_xml(&boundary.id),
                    x2 + 8.0,
                    y2 - 8.0,
                    escape_xml(if boundary.label.trim().is_empty() { "TSS" } else { &boundary.label }),
                ));
            }
        }
        if boundary.glyph == DesiredConstructBoundaryGlyph::TranscriptionStart
            || style.show_junction_markers
        {
            regions.push(DesiredConstructCartoonRegion {
                id: boundary.id.clone(),
                kind: DesiredConstructCartoonRegionKind::Boundary,
                bounds: [
                    x1.min(x2) - 8.0,
                    y1.min(y2) - 18.0,
                    (x1 - x2).abs() + 30.0,
                    (y1 - y2).abs() + 30.0,
                ],
            });
        }
    }

    svg.push_str(&format!(
        "<text x=\"{:.1}\" y=\"{:.1}\" text-anchor=\"middle\" font-family=\"sans-serif\" font-size=\"22\" font-weight=\"700\" fill=\"#123746\">Desired</text><text x=\"{:.1}\" y=\"{:.1}\" text-anchor=\"middle\" font-family=\"sans-serif\" font-size=\"22\" font-weight=\"700\" fill=\"#123746\">Construct</text><text x=\"{:.1}\" y=\"{:.1}\" text-anchor=\"middle\" font-family=\"sans-serif\" font-size=\"12\" fill=\"#587179\">not to scale</text>",
        layout.center_x,
        layout.center_y - 10.0,
        layout.center_x,
        layout.center_y + 18.0,
        layout.center_x,
        layout.center_y + 42.0,
    ));
    if style.show_legend {
        let legend_y = layout.height - 76.0;
        svg.push_str(&format!(
            "<g data-cartoon-legend=\"knowledge\"><text x=\"38\" y=\"{legend_y:.1}\" font-family=\"sans-serif\" font-size=\"12\" font-weight=\"700\" fill=\"#45636c\">Knowledge:</text><rect x=\"122\" y=\"{:.1}\" width=\"18\" height=\"12\" fill=\"#f2c94c\"/><text x=\"146\" y=\"{legend_y:.1}\" font-family=\"sans-serif\" font-size=\"12\">exact</text><rect x=\"202\" y=\"{:.1}\" width=\"18\" height=\"12\" fill=\"#56ccf2\"/><text x=\"226\" y=\"{legend_y:.1}\" font-family=\"sans-serif\" font-size=\"12\">project-bound</text><rect x=\"330\" y=\"{:.1}\" width=\"18\" height=\"12\" fill=\"#6fcf97\"/><text x=\"354\" y=\"{legend_y:.1}\" font-family=\"sans-serif\" font-size=\"12\">semantic</text><rect x=\"430\" y=\"{:.1}\" width=\"18\" height=\"12\" fill=\"url(#dc_unknown)\"/><text x=\"454\" y=\"{legend_y:.1}\" font-family=\"sans-serif\" font-size=\"12\">unknown</text></g>",
            legend_y - 11.0,
            legend_y - 11.0,
            legend_y - 11.0,
            legend_y - 11.0,
        ));
    }
    if style.show_disclosures {
        let disclosure = spec
            .disclosures
            .first()
            .map(String::as_str)
            .unwrap_or("Cartoon = constraint contract, not evidence of a built construct");
        svg.push_str(&format!(
            "<text x=\"{:.1}\" y=\"{:.1}\" text-anchor=\"end\" font-family=\"sans-serif\" font-size=\"12\" font-style=\"italic\" fill=\"#587179\">{}</text>",
            layout.width - 38.0,
            layout.height - 34.0,
            escape_xml(disclosure)
        ));
    }
    svg.push_str("</svg>");
    (svg, regions)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn spec() -> DesiredConstructCartoonSpec {
        DesiredConstructCartoonSpec {
            schema: DESIRED_CONSTRUCT_CARTOON_SPEC_SCHEMA.into(),
            id: "target.demo".into(),
            title: "Desired demo construct".into(),
            topology: DesiredConstructCartoonTopology::Circular,
            segments: vec![
                DesiredConstructCartoonSegment {
                    id: "promoter".into(),
                    label: "Promoter".into(),
                    feature_kind: "promoter".into(),
                    orientation: DesiredConstructCartoonOrientation::Forward,
                    knowledge: DesiredConstructCartoonKnowledge::UnknownPlaceholder,
                    authority: DesiredConstructCartoonAuthority::UserFixed,
                    length_hint_bp: None,
                },
                DesiredConstructCartoonSegment {
                    id: "cds".into(),
                    label: "CDS".into(),
                    feature_kind: "CDS".into(),
                    orientation: DesiredConstructCartoonOrientation::Forward,
                    knowledge: DesiredConstructCartoonKnowledge::ExactSequence,
                    authority: DesiredConstructCartoonAuthority::PlannerFlexible,
                    length_hint_bp: Some(12),
                },
            ],
            boundaries: vec![],
            disclosures: vec!["Intent only".into()],
        }
    }

    #[test]
    fn horizontal_callouts_keep_semantics_separate_from_layout() {
        let (svg, regions) = render_desired_construct_cartoon_with_regions(
            &spec(),
            DesiredConstructCartoonStyle::default(),
        );
        assert!(svg.contains("data-label-layout=\"horizontal_callouts\""));
        assert!(svg.contains("data-segment-id=\"promoter\""));
        assert!(svg.contains("data-knowledge=\"unknown_sequence\""));
        assert!(svg.contains("data-authority=\"planner_flexible\""));
        assert!(!svg.contains("data-direction-arrow"));
        assert_eq!(regions.len(), 2);
        assert_eq!(regions[0].id, "promoter");
    }

    #[test]
    fn tss_arrow_requires_an_explicit_boundary_glyph() {
        let without = render_desired_construct_cartoon_svg(&spec());
        assert!(!without.contains("data-boundary-glyph=\"transcription_start\""));
        let mut with = spec();
        with.boundaries.push(DesiredConstructCartoonBoundary {
            id: "tss.primary".into(),
            after_segment_id: "promoter".into(),
            glyph: DesiredConstructBoundaryGlyph::TranscriptionStart,
            label: "TSS".into(),
        });
        let (svg, regions) = render_desired_construct_cartoon_with_regions(
            &with,
            DesiredConstructCartoonStyle::default(),
        );
        assert!(svg.contains("data-boundary-id=\"tss.primary\""));
        assert!(svg.contains("data-boundary-glyph=\"transcription_start\""));
        assert!(svg.contains(">TSS</text>"));
        assert!(regions.iter().any(|region| {
            region.id == "tss.primary" && region.kind == DesiredConstructCartoonRegionKind::Boundary
        }));
    }

    #[test]
    fn plain_junctions_are_semantic_but_hidden_by_default() {
        let mut with_junction = spec();
        with_junction
            .boundaries
            .push(DesiredConstructCartoonBoundary {
                id: "junction.promoter.cds".into(),
                after_segment_id: "promoter".into(),
                glyph: DesiredConstructBoundaryGlyph::Junction,
                label: String::new(),
            });
        let (default_svg, default_regions) = render_desired_construct_cartoon_with_regions(
            &with_junction,
            DesiredConstructCartoonStyle::default(),
        );
        assert!(!default_svg.contains("data-boundary-glyph=\"junction\""));
        assert!(
            default_regions
                .iter()
                .all(|region| region.id != "junction.promoter.cds")
        );

        let (explicit_svg, explicit_regions) = render_desired_construct_cartoon_with_regions(
            &with_junction,
            DesiredConstructCartoonStyle {
                show_junction_markers: true,
                ..DesiredConstructCartoonStyle::default()
            },
        );
        assert!(explicit_svg.contains("data-boundary-glyph=\"junction\""));
        assert!(
            explicit_regions
                .iter()
                .any(|region| region.id == "junction.promoter.cds")
        );
    }

    #[test]
    fn rendering_is_deterministic_and_invalid_specs_fail_closed() {
        let first = render_desired_construct_cartoon_svg(&spec());
        let second = render_desired_construct_cartoon_svg(&spec());
        assert_eq!(first, second);
        let mut invalid = spec();
        invalid.segments[1].id = "promoter".into();
        let (svg, regions) = render_desired_construct_cartoon_with_regions(
            &invalid,
            DesiredConstructCartoonStyle::default(),
        );
        assert!(svg.contains("Invalid desired-construct cartoon"));
        assert!(regions.is_empty());
    }
}
