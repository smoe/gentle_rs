//! Deterministic desired-construct SVGs from an explicit presentation spec.
//!
//! This module deliberately knows nothing about genes, promoters, TSS inference
//! or project state. Callers project their domain contract into stable segment
//! and boundary identities. Presentation changes can then be made here without
//! changing biological intent or persistence.

use std::collections::{BTreeMap, BTreeSet};
use std::f32::consts::PI;

/// Presentation schema for one desired-construct diagram.
pub const DESIRED_CONSTRUCT_CARTOON_SPEC_SCHEMA: &str = "gentle.desired_construct_cartoon_spec.v1";
pub const DESIRED_CONSTRUCT_CARTOON_FEATURE_TRACK_SCHEMA: &str =
    "gentle.desired_construct_cartoon_feature_track.v1";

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

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum DesiredConstructCartoonSegmentRole {
    /// A biological or user-defined functional region. Functional segments use
    /// the wide annular track and may carry a subtle reading-direction tip.
    Functional,
    /// Vector/backbone infrastructure with an explicit assigned role. It is a
    /// feature on the same annular track as other assigned regions.
    Infrastructure,
    /// Unassigned intervening DNA. This is compressed into a short neutral
    /// line arc; it is not claimed to be random or function-free.
    Unassigned,
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct DesiredConstructCartoonSegment {
    pub id: String,
    pub label: String,
    pub feature_kind: String,
    pub orientation: DesiredConstructCartoonOrientation,
    pub knowledge: DesiredConstructCartoonKnowledge,
    pub authority: DesiredConstructCartoonAuthority,
    /// Presentation role supplied by the adapter; never inferred by the
    /// renderer from labels, feature names or colors.
    pub role: DesiredConstructCartoonSegmentRole,
    /// Stable group identity for segments that form one directional function.
    /// Only the terminal segment in reading direction receives a subtle tip.
    pub function_group_id: Option<String>,
    /// Optional factual length hint. Functional segments with lengths are
    /// drawn proportionally to one another; missing lengths use a disclosed
    /// schematic fallback and infrastructure is always compressed.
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

/// One factual annotation shown on a separate, non-persisted inner track.
/// Coordinates are zero-based offsets within an explicitly named parent
/// segment; the renderer never infers parentage from labels or overlap.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct DesiredConstructCartoonTrackFeature {
    pub id: String,
    pub label: String,
    pub feature_kind: String,
    pub parent_segment_id: String,
    pub start_offset_bp: usize,
    pub length_bp: usize,
    pub orientation: DesiredConstructCartoonOrientation,
}

/// Optional presentation-only feature track. This deliberately does not alter
/// the persisted desired-construct target or its v1 presentation spec.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct DesiredConstructCartoonFeatureTrack {
    pub schema: String,
    pub id: String,
    pub label: String,
    pub features: Vec<DesiredConstructCartoonTrackFeature>,
}

impl DesiredConstructCartoonFeatureTrack {
    fn validate(&self, spec: &DesiredConstructCartoonSpec) -> Result<(), String> {
        if self.schema != DESIRED_CONSTRUCT_CARTOON_FEATURE_TRACK_SCHEMA {
            return Err(format!(
                "Unsupported cartoon feature-track schema '{}'",
                self.schema
            ));
        }
        if self.id.trim().is_empty() || self.label.trim().is_empty() || self.features.is_empty() {
            return Err("Feature-track id, label and at least one feature are required".into());
        }
        let mut ids = BTreeSet::new();
        for feature in &self.features {
            if feature.id.trim().is_empty()
                || feature.label.trim().is_empty()
                || !ids.insert(feature.id.as_str())
                || feature.length_bp == 0
            {
                return Err(format!(
                    "Invalid or duplicate track feature '{}'",
                    feature.id
                ));
            }
            let parent = spec
                .segments
                .iter()
                .find(|segment| segment.id == feature.parent_segment_id)
                .ok_or_else(|| {
                    format!(
                        "Track feature '{}' names unknown parent segment '{}'",
                        feature.id, feature.parent_segment_id
                    )
                })?;
            let parent_length = parent
                .length_hint_bp
                .filter(|length| *length > 0)
                .ok_or_else(|| {
                    format!(
                        "Track feature '{}' requires a factual parent length",
                        feature.id
                    )
                })?;
            let end = feature
                .start_offset_bp
                .checked_add(feature.length_bp)
                .ok_or_else(|| format!("Track feature '{}' coordinate overflow", feature.id))?;
            if end > parent_length {
                return Err(format!(
                    "Track feature '{}' exceeds parent '{}' ({} > {})",
                    feature.id, feature.parent_segment_id, end, parent_length
                ));
            }
        }
        Ok(())
    }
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
            if segment
                .function_group_id
                .as_ref()
                .is_some_and(|group| group.trim().is_empty())
            {
                return Err(format!(
                    "Invalid empty function group for segment '{}'",
                    segment.id
                ));
            }
            if segment.role != DesiredConstructCartoonSegmentRole::Functional
                && segment.function_group_id.is_some()
            {
                return Err(format!(
                    "Non-functional segment '{}' cannot belong to a functional group",
                    segment.id
                ));
            }
        }
        let mut group_orientations = BTreeMap::new();
        for segment in &self.segments {
            let Some(group) = segment.function_group_id.as_deref() else {
                continue;
            };
            if let Some(previous) = group_orientations.insert(group, segment.orientation)
                && previous != segment.orientation
            {
                return Err(format!(
                    "Function group '{}' mixes reading orientations",
                    group
                ));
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
pub enum DesiredConstructCartoonStyleProfile {
    /// Neutral, high-contrast schematic baseline. Presentation-only changes may
    /// revise or add profiles without migrating desired-construct contracts.
    SchematicDefaultV1,
}

impl DesiredConstructCartoonStyleProfile {
    pub const fn id(self) -> &'static str {
        match self {
            Self::SchematicDefaultV1 => "schematic_default_v1",
        }
    }

    pub const fn palette(self) -> DesiredConstructCartoonPalette {
        match self {
            Self::SchematicDefaultV1 => DesiredConstructCartoonPalette {
                canvas: "#f8fbfa",
                panel: "#ffffff",
                text_primary: "#123746",
                text_secondary: "#45636c",
                text_muted: "#587179",
                segment_outline: "#173f4a",
                leader: "#56727a",
                panel_outline: "#bfd0d4",
                semantic_glyph: "#0f5966",
                exact_sequence: "#f2c94c",
                project_sequence: "#56ccf2",
                semantic_requirement: "#6fcf97",
                unknown_background: "#e7ebee",
                unknown_stroke: "#9aa7ad",
                feature_track_primary: "#9fd6df",
                feature_track_secondary: "#d2ebef",
                error_background: "#fff8f6",
                error_primary: "#7d2c20",
                error_secondary: "#593b36",
            },
        }
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct DesiredConstructCartoonPalette {
    pub canvas: &'static str,
    pub panel: &'static str,
    pub text_primary: &'static str,
    pub text_secondary: &'static str,
    pub text_muted: &'static str,
    pub segment_outline: &'static str,
    pub leader: &'static str,
    pub panel_outline: &'static str,
    pub semantic_glyph: &'static str,
    pub exact_sequence: &'static str,
    pub project_sequence: &'static str,
    pub semantic_requirement: &'static str,
    pub unknown_background: &'static str,
    pub unknown_stroke: &'static str,
    pub feature_track_primary: &'static str,
    pub feature_track_secondary: &'static str,
    pub error_background: &'static str,
    pub error_primary: &'static str,
    pub error_secondary: &'static str,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct DesiredConstructCartoonStyle {
    pub profile: DesiredConstructCartoonStyleProfile,
    pub label_layout: DesiredConstructLabelLayout,
    /// Show plain segment junctions. Semantic glyphs such as an explicitly
    /// supplied TSS remain visible independently of this presentation choice.
    pub show_junction_markers: bool,
    /// Label compressed unassigned arcs. They remain present in the SVG as
    /// semantic segments, but the default diagram leaves them unannotated.
    pub show_unassigned_labels: bool,
    /// Label explicit transcription-start glyphs. The boundary identity and
    /// arrow remain present when this presentation-only label is hidden.
    pub show_transcription_start_labels: bool,
    pub show_legend: bool,
    pub show_disclosures: bool,
}

impl Default for DesiredConstructCartoonStyle {
    fn default() -> Self {
        Self {
            profile: DesiredConstructCartoonStyleProfile::SchematicDefaultV1,
            label_layout: DesiredConstructLabelLayout::HorizontalCallouts,
            show_junction_markers: false,
            show_unassigned_labels: false,
            show_transcription_start_labels: false,
            show_legend: true,
            show_disclosures: true,
        }
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum DesiredConstructCartoonRegionKind {
    Segment,
    Boundary,
    TrackFeature,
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

fn point_to_segment_distance(point: (f32, f32), start: (f32, f32), end: (f32, f32)) -> f32 {
    let delta = (end.0 - start.0, end.1 - start.1);
    let length_squared = delta.0 * delta.0 + delta.1 * delta.1;
    if length_squared == 0.0 {
        return ((point.0 - start.0).powi(2) + (point.1 - start.1).powi(2)).sqrt();
    }
    let projection = (((point.0 - start.0) * delta.0 + (point.1 - start.1) * delta.1)
        / length_squared)
        .clamp(0.0, 1.0);
    let nearest = (
        start.0 + projection * delta.0,
        start.1 + projection * delta.1,
    );
    ((point.0 - nearest.0).powi(2) + (point.1 - nearest.1).powi(2)).sqrt()
}

fn annular_segment_path(
    layout: Layout,
    start: f32,
    end: f32,
    tip: Option<DesiredConstructCartoonOrientation>,
) -> String {
    let sweep = end - start;
    let tip_sweep = (sweep * 0.065).clamp(2.0, 4.5);
    let (body_start, body_end, tip_angle) = match tip {
        Some(DesiredConstructCartoonOrientation::Forward) => (start, end - tip_sweep, Some(end)),
        Some(DesiredConstructCartoonOrientation::Reverse) => (start + tip_sweep, end, Some(start)),
        None => (start, end, None),
    };
    let (outer_start_x, outer_start_y) = polar(
        layout.center_x,
        layout.center_y,
        layout.outer_radius,
        body_start,
    );
    let (outer_end_x, outer_end_y) = polar(
        layout.center_x,
        layout.center_y,
        layout.outer_radius,
        body_end,
    );
    let (inner_end_x, inner_end_y) = polar(
        layout.center_x,
        layout.center_y,
        layout.inner_radius,
        body_end,
    );
    let (inner_start_x, inner_start_y) = polar(
        layout.center_x,
        layout.center_y,
        layout.inner_radius,
        body_start,
    );
    let large_arc = i32::from(body_end - body_start > 180.0);
    match (tip, tip_angle) {
        (Some(DesiredConstructCartoonOrientation::Forward), Some(tip_angle)) => {
            let (tip_x, tip_y) = polar(
                layout.center_x,
                layout.center_y,
                (layout.outer_radius + layout.inner_radius) * 0.5,
                tip_angle,
            );
            format!(
                "M {outer_start_x:.1} {outer_start_y:.1} A {outer:.1} {outer:.1} 0 {large_arc} 1 {outer_end_x:.1} {outer_end_y:.1} L {tip_x:.1} {tip_y:.1} L {inner_end_x:.1} {inner_end_y:.1} A {inner:.1} {inner:.1} 0 {large_arc} 0 {inner_start_x:.1} {inner_start_y:.1} Z",
                outer = layout.outer_radius,
                inner = layout.inner_radius,
            )
        }
        (Some(DesiredConstructCartoonOrientation::Reverse), Some(tip_angle)) => {
            let (tip_x, tip_y) = polar(
                layout.center_x,
                layout.center_y,
                (layout.outer_radius + layout.inner_radius) * 0.5,
                tip_angle,
            );
            format!(
                "M {tip_x:.1} {tip_y:.1} L {outer_start_x:.1} {outer_start_y:.1} A {outer:.1} {outer:.1} 0 {large_arc} 1 {outer_end_x:.1} {outer_end_y:.1} L {inner_end_x:.1} {inner_end_y:.1} A {inner:.1} {inner:.1} 0 {large_arc} 0 {inner_start_x:.1} {inner_start_y:.1} Z",
                outer = layout.outer_radius,
                inner = layout.inner_radius,
            )
        }
        _ => format!(
            "M {outer_start_x:.1} {outer_start_y:.1} A {outer:.1} {outer:.1} 0 {large_arc} 1 {outer_end_x:.1} {outer_end_y:.1} L {inner_end_x:.1} {inner_end_y:.1} A {inner:.1} {inner:.1} 0 {large_arc} 0 {inner_start_x:.1} {inner_start_y:.1} Z",
            outer = layout.outer_radius,
            inner = layout.inner_radius,
        ),
    }
}

fn annular_band_path(
    layout: Layout,
    start: f32,
    end: f32,
    outer_radius: f32,
    inner_radius: f32,
    tip: DesiredConstructCartoonOrientation,
) -> String {
    let sweep = end - start;
    let tip_sweep = (sweep * 0.11).clamp(0.7, 2.8).min(sweep * 0.4);
    let (body_start, body_end, tip_angle) = match tip {
        DesiredConstructCartoonOrientation::Forward => (start, end - tip_sweep, end),
        DesiredConstructCartoonOrientation::Reverse => (start + tip_sweep, end, start),
    };
    let (outer_start_x, outer_start_y) =
        polar(layout.center_x, layout.center_y, outer_radius, body_start);
    let (outer_end_x, outer_end_y) =
        polar(layout.center_x, layout.center_y, outer_radius, body_end);
    let (inner_end_x, inner_end_y) =
        polar(layout.center_x, layout.center_y, inner_radius, body_end);
    let (inner_start_x, inner_start_y) =
        polar(layout.center_x, layout.center_y, inner_radius, body_start);
    let (tip_x, tip_y) = polar(
        layout.center_x,
        layout.center_y,
        (outer_radius + inner_radius) * 0.5,
        tip_angle,
    );
    let large_arc = i32::from(body_end - body_start > 180.0);
    match tip {
        DesiredConstructCartoonOrientation::Forward => format!(
            "M {outer_start_x:.1} {outer_start_y:.1} A {outer_radius:.1} {outer_radius:.1} 0 {large_arc} 1 {outer_end_x:.1} {outer_end_y:.1} L {tip_x:.1} {tip_y:.1} L {inner_end_x:.1} {inner_end_y:.1} A {inner_radius:.1} {inner_radius:.1} 0 {large_arc} 0 {inner_start_x:.1} {inner_start_y:.1} Z"
        ),
        DesiredConstructCartoonOrientation::Reverse => format!(
            "M {tip_x:.1} {tip_y:.1} L {outer_start_x:.1} {outer_start_y:.1} A {outer_radius:.1} {outer_radius:.1} 0 {large_arc} 1 {outer_end_x:.1} {outer_end_y:.1} L {inner_end_x:.1} {inner_end_y:.1} A {inner_radius:.1} {inner_radius:.1} 0 {large_arc} 0 {inner_start_x:.1} {inner_start_y:.1} Z"
        ),
    }
}

fn unassigned_path(layout: Layout, start: f32, end: f32) -> String {
    let radius = (layout.outer_radius + layout.inner_radius) * 0.5;
    let (start_x, start_y) = polar(layout.center_x, layout.center_y, radius, start);
    let (end_x, end_y) = polar(layout.center_x, layout.center_y, radius, end);
    let large_arc = i32::from(end - start > 180.0);
    format!(
        "M {start_x:.1} {start_y:.1} A {radius:.1} {radius:.1} 0 {large_arc} 1 {end_x:.1} {end_y:.1}"
    )
}

#[derive(Clone, Copy, Debug)]
struct SegmentGeometry {
    start: f32,
    end: f32,
    schematic_length: bool,
}

fn segment_geometries(spec: &DesiredConstructCartoonSpec) -> Vec<SegmentGeometry> {
    const GAP_DEGREES: f32 = 2.2;
    const UNASSIGNED_TOTAL_SWEEP_DEGREES: f32 = 30.0;

    let unassigned_count = spec
        .segments
        .iter()
        .filter(|segment| segment.role == DesiredConstructCartoonSegmentRole::Unassigned)
        .count();
    let assigned: Vec<&DesiredConstructCartoonSegment> = spec
        .segments
        .iter()
        .filter(|segment| segment.role != DesiredConstructCartoonSegmentRole::Unassigned)
        .collect();
    let mut known_lengths: Vec<f32> = assigned
        .iter()
        .filter_map(|segment| segment.length_hint_bp.filter(|length| *length > 0))
        .map(|length| length as f32)
        .collect();
    known_lengths.sort_by(f32::total_cmp);
    let fallback_weight = if known_lengths.is_empty() {
        1.0
    } else {
        let middle = known_lengths.len() / 2;
        if known_lengths.len() % 2 == 0 {
            (known_lengths[middle - 1] + known_lengths[middle]) * 0.5
        } else {
            known_lengths[middle]
        }
    };
    let assigned_weight: f32 = assigned
        .iter()
        .map(|segment| {
            segment
                .length_hint_bp
                .filter(|length| *length > 0)
                .map(|length| length as f32)
                .unwrap_or(fallback_weight)
        })
        .sum();
    let total_gap = GAP_DEGREES * spec.segments.len() as f32;
    let unassigned_total = if unassigned_count == 0 {
        0.0
    } else {
        UNASSIGNED_TOTAL_SWEEP_DEGREES
    };
    let unassigned_sweep = unassigned_total / unassigned_count.max(1) as f32;
    let assigned_total = (360.0 - total_gap - unassigned_total).max(1.0);

    let mut cursor = 0.0;
    spec.segments
        .iter()
        .map(|segment| {
            let sweep = match segment.role {
                DesiredConstructCartoonSegmentRole::Unassigned => unassigned_sweep,
                DesiredConstructCartoonSegmentRole::Functional
                | DesiredConstructCartoonSegmentRole::Infrastructure => {
                    let weight = segment
                        .length_hint_bp
                        .filter(|length| *length > 0)
                        .map(|length| length as f32)
                        .unwrap_or(fallback_weight);
                    if assigned_weight > 0.0 {
                        assigned_total * weight / assigned_weight
                    } else {
                        assigned_total / assigned.len().max(1) as f32
                    }
                }
            };
            let start = cursor + GAP_DEGREES * 0.5;
            let end = cursor + sweep + GAP_DEGREES * 0.5;
            cursor += sweep + GAP_DEGREES;
            SegmentGeometry {
                start,
                end,
                schematic_length: segment.role == DesiredConstructCartoonSegmentRole::Unassigned
                    || segment.length_hint_bp.is_none()
                    || segment.length_hint_bp == Some(0),
            }
        })
        .collect()
}

fn direction_tip_for(
    spec: &DesiredConstructCartoonSpec,
    index: usize,
) -> Option<DesiredConstructCartoonOrientation> {
    let segment = &spec.segments[index];
    if segment.role != DesiredConstructCartoonSegmentRole::Functional {
        return None;
    }
    let group = segment.function_group_id.as_deref()?;
    let group_indices: Vec<usize> = spec
        .segments
        .iter()
        .enumerate()
        .filter_map(|(candidate_index, candidate)| {
            (candidate.function_group_id.as_deref() == Some(group)).then_some(candidate_index)
        })
        .collect();
    let is_terminal = match segment.orientation {
        DesiredConstructCartoonOrientation::Forward => group_indices.last() == Some(&index),
        DesiredConstructCartoonOrientation::Reverse => group_indices.first() == Some(&index),
    };
    is_terminal.then_some(segment.orientation)
}

fn feature_track_lanes(track: &DesiredConstructCartoonFeatureTrack) -> Vec<usize> {
    let mut lanes = vec![0; track.features.len()];
    let mut parents = BTreeSet::new();
    parents.extend(
        track
            .features
            .iter()
            .map(|feature| feature.parent_segment_id.as_str()),
    );
    for parent in parents {
        let mut indices = track
            .features
            .iter()
            .enumerate()
            .filter_map(|(index, feature)| (feature.parent_segment_id == parent).then_some(index))
            .collect::<Vec<_>>();
        indices.sort_by(|left, right| {
            let left = &track.features[*left];
            let right = &track.features[*right];
            left.start_offset_bp
                .cmp(&right.start_offset_bp)
                .then_with(|| left.length_bp.cmp(&right.length_bp))
                .then_with(|| left.id.cmp(&right.id))
        });
        let mut lane_ends = Vec::<usize>::new();
        for index in indices {
            let feature = &track.features[index];
            let lane = lane_ends
                .iter()
                .position(|end| *end <= feature.start_offset_bp)
                .unwrap_or(lane_ends.len());
            let end = feature.start_offset_bp + feature.length_bp;
            if lane == lane_ends.len() {
                lane_ends.push(end);
            } else {
                lane_ends[lane] = end;
            }
            lanes[index] = lane;
        }
    }
    lanes
}

fn boundary_angle(geometries: &[SegmentGeometry], index: usize) -> f32 {
    let next_start = if index + 1 < geometries.len() {
        geometries[index + 1].start
    } else {
        geometries[0].start + 360.0
    };
    (geometries[index].end + next_start) * 0.5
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

fn fill_for(
    value: DesiredConstructCartoonKnowledge,
    palette: DesiredConstructCartoonPalette,
) -> &'static str {
    match value {
        DesiredConstructCartoonKnowledge::ExactSequence => palette.exact_sequence,
        DesiredConstructCartoonKnowledge::ProjectSequence => palette.project_sequence,
        DesiredConstructCartoonKnowledge::SemanticRequirement => palette.semantic_requirement,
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

fn render_invalid(
    spec: &DesiredConstructCartoonSpec,
    message: &str,
    style: DesiredConstructCartoonStyle,
) -> String {
    let palette = style.profile.palette();
    format!(
        "<svg xmlns=\"http://www.w3.org/2000/svg\" width=\"720\" height=\"180\" viewBox=\"0 0 720 180\" role=\"img\" data-desired-construct-id=\"{}\" data-style-profile=\"{}\"><rect width=\"720\" height=\"180\" fill=\"{}\"/><text x=\"30\" y=\"55\" font-family=\"sans-serif\" font-size=\"24\" font-weight=\"700\" fill=\"{}\">Invalid desired-construct cartoon</text><text x=\"30\" y=\"98\" font-family=\"sans-serif\" font-size=\"16\" fill=\"{}\">{}</text></svg>",
        escape_xml(&spec.id),
        style.profile.id(),
        palette.error_background,
        palette.error_primary,
        palette.error_secondary,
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

/// Render a second, presentation-only inner feature track while leaving the
/// persisted desired-construct target and outer module geometry unchanged.
pub fn render_desired_construct_cartoon_svg_with_feature_track(
    spec: &DesiredConstructCartoonSpec,
    track: &DesiredConstructCartoonFeatureTrack,
) -> String {
    render_desired_construct_cartoon_with_regions_impl(
        spec,
        DesiredConstructCartoonStyle::default(),
        Some(track),
    )
    .0
}

/// Render SVG and stable hit regions from the same geometry.
pub fn render_desired_construct_cartoon_with_regions(
    spec: &DesiredConstructCartoonSpec,
    style: DesiredConstructCartoonStyle,
) -> (String, Vec<DesiredConstructCartoonRegion>) {
    render_desired_construct_cartoon_with_regions_impl(spec, style, None)
}

fn render_desired_construct_cartoon_with_regions_impl(
    spec: &DesiredConstructCartoonSpec,
    style: DesiredConstructCartoonStyle,
    feature_track: Option<&DesiredConstructCartoonFeatureTrack>,
) -> (String, Vec<DesiredConstructCartoonRegion>) {
    if let Err(message) = spec.validate() {
        return (render_invalid(spec, &message, style), vec![]);
    }
    if let Some(track) = feature_track
        && let Err(message) = track.validate(spec)
    {
        return (render_invalid(spec, &message, style), vec![]);
    }
    let palette = style.profile.palette();
    let layout = layout_for(spec);
    let count = spec.segments.len();
    let geometries = segment_geometries(spec);
    let mut sides = vec![false; count];
    let mut left = vec![];
    let mut right = vec![];
    for index in 0..count {
        if spec.segments[index].role == DesiredConstructCartoonSegmentRole::Unassigned
            && !style.show_unassigned_labels
        {
            continue;
        }
        let middle = (geometries[index].start + geometries[index].end) * 0.5;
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
        "<svg xmlns=\"http://www.w3.org/2000/svg\" width=\"{:.0}\" height=\"{:.0}\" viewBox=\"0 0 {:.0} {:.0}\" role=\"img\" aria-labelledby=\"dc_title dc_desc\" data-desired-construct-id=\"{}\" data-style-profile=\"{}\" data-label-layout=\"horizontal_callouts\">",
        layout.width,
        layout.height,
        layout.width,
        layout.height,
        escape_xml(&spec.id),
        style.profile.id()
    );
    svg.push_str(&format!(
        "<title id=\"dc_title\">{}</title><desc id=\"dc_desc\">Schematic desired-construct constraint diagram; assigned features with known lengths are proportional, while missing lengths are schematic and unassigned flanks are compressed.</desc>",
        escape_xml(&spec.title)
    ));
    svg.push_str(&format!(
        "<defs><pattern id=\"dc_unknown\" width=\"12\" height=\"12\" patternUnits=\"userSpaceOnUse\"><rect width=\"12\" height=\"12\" fill=\"{}\"/><path d=\"M-3 3 L3 -3 M0 12 L12 0 M9 15 L15 9\" stroke=\"{}\" stroke-width=\"3\"/></pattern><marker id=\"dc_tss_arrow\" markerWidth=\"10\" markerHeight=\"10\" refX=\"8\" refY=\"5\" orient=\"auto\"><path d=\"M0 0 L10 5 L0 10 Z\" fill=\"{}\"/></marker></defs>",
        palette.unknown_background, palette.unknown_stroke, palette.semantic_glyph
    ));
    svg.push_str(&format!(
        "<rect width=\"{:.0}\" height=\"{:.0}\" fill=\"{}\"/><text x=\"38\" y=\"50\" font-family=\"sans-serif\" font-size=\"28\" font-weight=\"700\" fill=\"{}\">{}</text><text x=\"38\" y=\"78\" font-family=\"sans-serif\" font-size=\"14\" fill=\"{}\">Target intent · schematic geometry · not evidence of material or function</text>",
        layout.width,
        layout.height,
        palette.canvas,
        palette.text_primary,
        escape_xml(&spec.title),
        palette.text_secondary
    ));

    let aggregate_layout = if feature_track.is_some() {
        Layout {
            outer_radius: 216.0,
            inner_radius: 206.0,
            ..layout
        }
    } else {
        layout
    };
    for (index, segment) in spec.segments.iter().enumerate() {
        let geometry = geometries[index];
        let start = geometry.start;
        let end = geometry.end;
        let middle = (start + end) * 0.5;
        let direction_tip = feature_track
            .is_none()
            .then(|| direction_tip_for(spec, index))
            .flatten();
        let path = match segment.role {
            DesiredConstructCartoonSegmentRole::Functional
            | DesiredConstructCartoonSegmentRole::Infrastructure => {
                annular_segment_path(aggregate_layout, start, end, direction_tip)
            }
            DesiredConstructCartoonSegmentRole::Unassigned => {
                unassigned_path(aggregate_layout, start, end)
            }
        };
        let dash = if segment.role == DesiredConstructCartoonSegmentRole::Unassigned {
            " stroke-dasharray=\"3 7\""
        } else if matches!(
            segment.authority,
            DesiredConstructCartoonAuthority::PlannerFlexible
        ) {
            " stroke-dasharray=\"10 7\""
        } else {
            ""
        };
        let role = match segment.role {
            DesiredConstructCartoonSegmentRole::Functional => "functional",
            DesiredConstructCartoonSegmentRole::Infrastructure => "infrastructure",
            DesiredConstructCartoonSegmentRole::Unassigned => "unassigned",
        };
        let length_basis = if segment.role == DesiredConstructCartoonSegmentRole::Unassigned {
            "compressed"
        } else if geometry.schematic_length {
            "schematic_fallback"
        } else {
            "proportional"
        };
        let length_attribute = segment
            .length_hint_bp
            .map(|length| format!(" data-length-bp=\"{length}\""))
            .unwrap_or_default();
        let group_attribute = segment
            .function_group_id
            .as_ref()
            .map(|group| format!(" data-function-group=\"{}\"", escape_xml(group)))
            .unwrap_or_default();
        let tip_attribute = direction_tip
            .map(|orientation| {
                format!(" data-direction-tip=\"{}\"", orientation_label(orientation))
            })
            .unwrap_or_default();
        let (fill, stroke, stroke_width) = match segment.role {
            DesiredConstructCartoonSegmentRole::Functional
            | DesiredConstructCartoonSegmentRole::Infrastructure => (
                fill_for(segment.knowledge, palette),
                palette.segment_outline,
                3.0,
            ),
            DesiredConstructCartoonSegmentRole::Unassigned => ("none", palette.unknown_stroke, 5.0),
        };
        svg.push_str(&format!(
            "<path d=\"{path}\" fill=\"{fill}\" stroke=\"{}\" stroke-width=\"{stroke_width:.1}\" stroke-linecap=\"round\"{dash} data-segment-id=\"{}\" data-feature-kind=\"{}\" data-knowledge=\"{}\" data-authority=\"{}\" data-orientation=\"{}\" data-segment-role=\"{role}\" data-length-basis=\"{length_basis}\"{length_attribute}{group_attribute}{tip_attribute}/>",
            stroke,
            escape_xml(&segment.id),
            escape_xml(&segment.feature_kind),
            knowledge_label(segment.knowledge).replace(' ', "_"),
            authority_label(segment.authority).replace('-', "_"),
            orientation_label(segment.orientation),
        ));
        if segment.role == DesiredConstructCartoonSegmentRole::Unassigned
            && !style.show_unassigned_labels
        {
            continue;
        }
        let anchor_radius = match segment.role {
            DesiredConstructCartoonSegmentRole::Functional
            | DesiredConstructCartoonSegmentRole::Infrastructure => {
                aggregate_layout.outer_radius + 4.0
            }
            DesiredConstructCartoonSegmentRole::Unassigned => {
                (aggregate_layout.outer_radius + aggregate_layout.inner_radius) * 0.5
            }
        };
        let (anchor_x, anchor_y) = polar(layout.center_x, layout.center_y, anchor_radius, middle);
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
        let target_y = box_y + layout.label_height * 0.5;
        let leader_path = if feature_track.is_some() {
            let (outside_x, outside_y) = polar(
                layout.center_x,
                layout.center_y,
                aggregate_layout.outer_radius + 22.0,
                middle,
            );
            let rail_x = if right_side {
                layout.right_label_x - 18.0
            } else {
                layout.left_label_x + layout.label_width + 18.0
            };
            if point_to_segment_distance(
                (layout.center_x, layout.center_y),
                (outside_x, outside_y),
                (edge_x, target_y),
            ) >= aggregate_layout.outer_radius + 4.0
            {
                format!(
                    "M {anchor_x:.1} {anchor_y:.1} L {outside_x:.1} {outside_y:.1} L {edge_x:.1} {target_y:.1}"
                )
            } else {
                format!(
                    "M {anchor_x:.1} {anchor_y:.1} L {outside_x:.1} {outside_y:.1} L {rail_x:.1} {outside_y:.1} L {rail_x:.1} {target_y:.1} L {edge_x:.1} {target_y:.1}"
                )
            }
        } else {
            let elbow_x = if right_side {
                anchor_x + 34.0
            } else {
                anchor_x - 34.0
            };
            format!(
                "M {anchor_x:.1} {anchor_y:.1} L {elbow_x:.1} {target_y:.1} L {edge_x:.1} {target_y:.1}"
            )
        };
        svg.push_str(&format!(
            "<path d=\"{leader_path}\" fill=\"none\" stroke=\"{}\" stroke-width=\"2\"/><rect x=\"{box_x:.1}\" y=\"{box_y:.1}\" width=\"{:.1}\" height=\"{:.1}\" rx=\"10\" fill=\"{}\" stroke=\"{}\" data-label-for=\"{}\"/><text x=\"{:.1}\" y=\"{:.1}\" font-family=\"sans-serif\" font-size=\"17\" font-weight=\"700\" fill=\"{}\">{}</text><text x=\"{:.1}\" y=\"{:.1}\" font-family=\"sans-serif\" font-size=\"12\" fill=\"{}\">{} · {} · {}</text>",
            palette.leader,
            layout.label_width,
            layout.label_height,
            palette.panel,
            palette.panel_outline,
            escape_xml(&segment.id),
            box_x + 14.0,
            box_y + 24.0,
            palette.text_primary,
            escape_xml(&segment.label),
            box_x + 14.0,
            box_y + 46.0,
            palette.text_secondary,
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

    if let Some(track) = feature_track {
        let lanes = feature_track_lanes(track);
        let max_lane = lanes.iter().copied().max().unwrap_or(0);
        let dna_radius = (layout.outer_radius + layout.inner_radius) * 0.5;
        svg.push_str(&format!(
            "<g data-cartoon-feature-track=\"{}\" data-track-label=\"{}\" data-track-lanes=\"{}\">",
            escape_xml(&track.id),
            escape_xml(&track.label),
            max_lane + 1,
        ));
        svg.push_str(&format!(
            "<circle cx=\"{:.1}\" cy=\"{:.1}\" r=\"{dna_radius:.1}\" fill=\"none\" stroke=\"{}\" stroke-width=\"3\" data-dna-backbone=\"true\" data-dna-radius=\"{dna_radius:.1}\"/>",
            layout.center_x,
            layout.center_y,
            palette.leader,
        ));
        for (feature_index, feature) in track.features.iter().enumerate() {
            let parent_index = spec
                .segments
                .iter()
                .position(|segment| segment.id == feature.parent_segment_id)
                .expect("validated feature parent");
            let parent = &spec.segments[parent_index];
            let parent_length = parent.length_hint_bp.expect("validated parent length") as f32;
            let parent_geometry = geometries[parent_index];
            let parent_sweep = parent_geometry.end - parent_geometry.start;
            let start = parent_geometry.start
                + parent_sweep * feature.start_offset_bp as f32 / parent_length;
            let end = parent_geometry.start
                + parent_sweep * (feature.start_offset_bp + feature.length_bp) as f32
                    / parent_length;
            let lane = lanes[feature_index];
            let (outer_radius, inner_radius) = if lane == 0 {
                (dna_radius + 13.0, dna_radius - 13.0)
            } else {
                match feature.orientation {
                    DesiredConstructCartoonOrientation::Forward => {
                        let inner = dna_radius + 17.0 + (lane - 1) as f32 * 18.0;
                        (inner + 14.0, inner)
                    }
                    DesiredConstructCartoonOrientation::Reverse => {
                        let outer = dna_radius - 17.0 - (lane - 1) as f32 * 18.0;
                        (outer, outer - 14.0)
                    }
                }
            };
            let path = annular_band_path(
                layout,
                start,
                end,
                outer_radius,
                inner_radius,
                feature.orientation,
            );
            let fill = if lane % 2 == 0 {
                palette.feature_track_primary
            } else {
                palette.feature_track_secondary
            };
            svg.push_str(&format!(
                "<path d=\"{path}\" fill=\"{fill}\" stroke=\"{}\" stroke-width=\"1.5\" data-feature-track=\"{}\" data-feature-id=\"{}\" data-feature-kind=\"{}\" data-parent-segment=\"{}\" data-start-offset-bp=\"{}\" data-length-bp=\"{}\" data-lane=\"{}\" data-orientation=\"{}\" data-direction-tip=\"{}\"><title>{}: {}</title></path>",
                palette.segment_outline,
                escape_xml(&track.id),
                escape_xml(&feature.id),
                escape_xml(&feature.feature_kind),
                escape_xml(&feature.parent_segment_id),
                feature.start_offset_bp,
                feature.length_bp,
                lane,
                orientation_label(feature.orientation),
                orientation_label(feature.orientation),
                escape_xml(&feature.label),
                escape_xml(&feature.feature_kind),
            ));
            let middle = (start + end) * 0.5;
            let label_radius = (outer_radius + inner_radius) * 0.5;
            let (label_x, label_y) = polar(layout.center_x, layout.center_y, label_radius, middle);
            if end - start >= 8.0 {
                svg.push_str(&format!(
                    "<text x=\"{label_x:.1}\" y=\"{label_y:.1}\" text-anchor=\"middle\" dominant-baseline=\"central\" font-family=\"sans-serif\" font-size=\"9\" font-weight=\"700\" fill=\"{}\" data-feature-label-for=\"{}\">{}</text>",
                    palette.text_primary,
                    escape_xml(&feature.id),
                    escape_xml(&feature.label),
                ));
            }
            regions.push(DesiredConstructCartoonRegion {
                id: feature.id.clone(),
                kind: DesiredConstructCartoonRegionKind::TrackFeature,
                bounds: [label_x - 12.0, label_y - 9.0, 24.0, 18.0],
            });
        }
        svg.push_str("</g>");
    }

    for boundary in &spec.boundaries {
        let index = spec
            .segments
            .iter()
            .position(|segment| segment.id == boundary.after_segment_id)
            .expect("validated boundary segment");
        let angle = boundary_angle(&geometries, index);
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
        let mut region_points = (x1, y1, x2, y2);
        match boundary.glyph {
            DesiredConstructBoundaryGlyph::Junction => {
                if style.show_junction_markers {
                    svg.push_str(&format!(
                        "<circle cx=\"{x2:.1}\" cy=\"{y2:.1}\" r=\"5\" fill=\"{}\" stroke=\"{}\" stroke-width=\"2\" data-boundary-id=\"{}\" data-boundary-glyph=\"junction\"/>",
                        palette.panel,
                        palette.semantic_glyph,
                        escape_xml(&boundary.id)
                    ));
                }
            }
            DesiredConstructBoundaryGlyph::TranscriptionStart => {
                let radius = layout.outer_radius + 34.0;
                let next_index = (index + 1) % geometries.len();
                let start_angle = geometries[next_index].start;
                let (touch_x, touch_y) = polar(
                    layout.center_x,
                    layout.center_y,
                    layout.outer_radius,
                    start_angle,
                );
                let (kink_x, kink_y) = polar(layout.center_x, layout.center_y, radius, start_angle);
                let (arrow_end_x, arrow_end_y) =
                    polar(layout.center_x, layout.center_y, radius, start_angle + 18.0);
                let (label_x, label_y) = polar(
                    layout.center_x,
                    layout.center_y,
                    radius + 30.0,
                    start_angle + 8.0,
                );
                region_points = (touch_x, touch_y, arrow_end_x, arrow_end_y);
                svg.push_str(&format!(
                    "<path d=\"M {touch_x:.1} {touch_y:.1} L {kink_x:.1} {kink_y:.1} A {radius:.1} {radius:.1} 0 0 1 {arrow_end_x:.1} {arrow_end_y:.1}\" fill=\"none\" stroke=\"{}\" stroke-width=\"4\" stroke-linejoin=\"round\" marker-end=\"url(#dc_tss_arrow)\" data-boundary-id=\"{}\" data-boundary-glyph=\"transcription_start\" data-starts-at-segment=\"{}\"/>",
                    palette.semantic_glyph,
                    escape_xml(&boundary.id),
                    escape_xml(&spec.segments[next_index].id),
                ));
                if style.show_transcription_start_labels {
                    svg.push_str(&format!(
                        "<text x=\"{label_x:.1}\" y=\"{label_y:.1}\" text-anchor=\"middle\" font-family=\"sans-serif\" font-size=\"14\" font-weight=\"700\" fill=\"{}\">{}</text>",
                        palette.semantic_glyph,
                        escape_xml(if boundary.label.trim().is_empty() {
                            "TSS"
                        } else {
                            &boundary.label
                        }),
                    ));
                }
            }
        }
        if boundary.glyph == DesiredConstructBoundaryGlyph::TranscriptionStart
            || style.show_junction_markers
        {
            let (region_x1, region_y1, region_x2, region_y2) = region_points;
            regions.push(DesiredConstructCartoonRegion {
                id: boundary.id.clone(),
                kind: DesiredConstructCartoonRegionKind::Boundary,
                bounds: [
                    region_x1.min(region_x2) - 12.0,
                    region_y1.min(region_y2) - 24.0,
                    (region_x1 - region_x2).abs() + 36.0,
                    (region_y1 - region_y2).abs() + 42.0,
                ],
            });
        }
    }

    if feature_track.is_some() {
        svg.push_str(&format!(
            "<text x=\"{:.1}\" y=\"{:.1}\" text-anchor=\"middle\" font-family=\"sans-serif\" font-size=\"18\" font-weight=\"700\" fill=\"{}\">Desired</text><text x=\"{:.1}\" y=\"{:.1}\" text-anchor=\"middle\" font-family=\"sans-serif\" font-size=\"18\" font-weight=\"700\" fill=\"{}\">Construct</text><text x=\"{:.1}\" y=\"{:.1}\" text-anchor=\"middle\" font-family=\"sans-serif\" font-size=\"10\" fill=\"{}\">DNA-centred genes · outer modules</text>",
            layout.center_x,
            layout.center_y - 8.0,
            palette.text_primary,
            layout.center_x,
            layout.center_y + 12.0,
            palette.text_primary,
            layout.center_x,
            layout.center_y + 30.0,
            palette.text_muted,
        ));
    } else {
        svg.push_str(&format!(
            "<text x=\"{:.1}\" y=\"{:.1}\" text-anchor=\"middle\" font-family=\"sans-serif\" font-size=\"22\" font-weight=\"700\" fill=\"{}\">Desired</text><text x=\"{:.1}\" y=\"{:.1}\" text-anchor=\"middle\" font-family=\"sans-serif\" font-size=\"22\" font-weight=\"700\" fill=\"{}\">Construct</text><text x=\"{:.1}\" y=\"{:.1}\" text-anchor=\"middle\" font-family=\"sans-serif\" font-size=\"12\" fill=\"{}\">known lengths proportional</text>",
            layout.center_x,
            layout.center_y - 10.0,
            palette.text_primary,
            layout.center_x,
            layout.center_y + 18.0,
            palette.text_primary,
            layout.center_x,
            layout.center_y + 42.0,
            palette.text_muted,
        ));
    }
    if style.show_legend {
        let legend_y = layout.height - 76.0;
        svg.push_str(&format!(
            "<g data-cartoon-legend=\"knowledge\"><text x=\"38\" y=\"{legend_y:.1}\" font-family=\"sans-serif\" font-size=\"12\" font-weight=\"700\" fill=\"{}\">Knowledge:</text><rect x=\"122\" y=\"{:.1}\" width=\"18\" height=\"12\" fill=\"{}\"/><text x=\"146\" y=\"{legend_y:.1}\" font-family=\"sans-serif\" font-size=\"12\">exact</text><rect x=\"202\" y=\"{:.1}\" width=\"18\" height=\"12\" fill=\"{}\"/><text x=\"226\" y=\"{legend_y:.1}\" font-family=\"sans-serif\" font-size=\"12\">project-bound</text><rect x=\"330\" y=\"{:.1}\" width=\"18\" height=\"12\" fill=\"{}\"/><text x=\"354\" y=\"{legend_y:.1}\" font-family=\"sans-serif\" font-size=\"12\">semantic</text><rect x=\"430\" y=\"{:.1}\" width=\"18\" height=\"12\" fill=\"url(#dc_unknown)\"/><text x=\"454\" y=\"{legend_y:.1}\" font-family=\"sans-serif\" font-size=\"12\">unknown</text></g>",
            palette.text_secondary,
            legend_y - 11.0,
            palette.exact_sequence,
            legend_y - 11.0,
            palette.project_sequence,
            legend_y - 11.0,
            palette.semantic_requirement,
            legend_y - 11.0,
        ));
        if let Some(track) = feature_track {
            let labels = track
                .features
                .iter()
                .map(|feature| feature.label.as_str())
                .collect::<Vec<_>>()
                .join(" · ");
            svg.push_str(&format!(
                "<g data-cartoon-legend=\"feature-track\"><rect x=\"570\" y=\"{:.1}\" width=\"18\" height=\"12\" fill=\"{}\" stroke=\"{}\"/><text x=\"594\" y=\"{legend_y:.1}\" font-family=\"sans-serif\" font-size=\"11\" fill=\"{}\">DNA / genes: {}</text></g>",
                legend_y - 11.0,
                palette.feature_track_primary,
                palette.segment_outline,
                palette.text_secondary,
                escape_xml(&labels),
            ));
        }
    }
    if style.show_disclosures {
        let disclosure = spec
            .disclosures
            .first()
            .map(String::as_str)
            .unwrap_or("Cartoon = constraint contract, not evidence of a built construct");
        svg.push_str(&format!(
            "<text x=\"{:.1}\" y=\"{:.1}\" text-anchor=\"end\" font-family=\"sans-serif\" font-size=\"12\" font-style=\"italic\" fill=\"{}\">{}</text>",
            layout.width - 38.0,
            layout.height - 34.0,
            palette.text_muted,
            escape_xml(disclosure)
        ));
    }
    svg.push_str("</svg>");
    (svg, regions)
}

#[cfg(test)]
mod tests {
    use super::*;
    #[cfg(feature = "snapshot-tests")]
    use std::fs;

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
                    role: DesiredConstructCartoonSegmentRole::Functional,
                    function_group_id: Some("promoter".into()),
                    length_hint_bp: None,
                },
                DesiredConstructCartoonSegment {
                    id: "cds".into(),
                    label: "CDS".into(),
                    feature_kind: "CDS".into(),
                    orientation: DesiredConstructCartoonOrientation::Forward,
                    knowledge: DesiredConstructCartoonKnowledge::ExactSequence,
                    authority: DesiredConstructCartoonAuthority::PlannerFlexible,
                    role: DesiredConstructCartoonSegmentRole::Functional,
                    function_group_id: Some("cds".into()),
                    length_hint_bp: Some(12),
                },
            ],
            boundaries: vec![],
            disclosures: vec!["Intent only".into()],
        }
    }

    fn golden_spec() -> DesiredConstructCartoonSpec {
        DesiredConstructCartoonSpec {
            schema: DESIRED_CONSTRUCT_CARTOON_SPEC_SCHEMA.into(),
            id: "target.synthetic_style_fixture".into(),
            title: "Synthetic desired construct".into(),
            topology: DesiredConstructCartoonTopology::Circular,
            segments: vec![
                DesiredConstructCartoonSegment {
                    id: "promoter".into(),
                    label: "Promoter requirement".into(),
                    feature_kind: "promoter".into(),
                    orientation: DesiredConstructCartoonOrientation::Forward,
                    knowledge: DesiredConstructCartoonKnowledge::SemanticRequirement,
                    authority: DesiredConstructCartoonAuthority::UserFixed,
                    role: DesiredConstructCartoonSegmentRole::Functional,
                    function_group_id: Some("expression_unit".into()),
                    length_hint_bp: Some(180),
                },
                DesiredConstructCartoonSegment {
                    id: "unresolved_5prime".into(),
                    label: "Unresolved 5′ region".into(),
                    feature_kind: "unresolved_region".into(),
                    orientation: DesiredConstructCartoonOrientation::Forward,
                    knowledge: DesiredConstructCartoonKnowledge::UnknownPlaceholder,
                    authority: DesiredConstructCartoonAuthority::PlannerFlexible,
                    role: DesiredConstructCartoonSegmentRole::Functional,
                    function_group_id: Some("expression_unit".into()),
                    length_hint_bp: Some(24),
                },
                DesiredConstructCartoonSegment {
                    id: "cds".into(),
                    label: "Exact CDS".into(),
                    feature_kind: "CDS".into(),
                    orientation: DesiredConstructCartoonOrientation::Forward,
                    knowledge: DesiredConstructCartoonKnowledge::ExactSequence,
                    authority: DesiredConstructCartoonAuthority::UserFixed,
                    role: DesiredConstructCartoonSegmentRole::Functional,
                    function_group_id: Some("expression_unit".into()),
                    length_hint_bp: Some(720),
                },
                DesiredConstructCartoonSegment {
                    id: "infrastructure_flank_left".into(),
                    label: "Unassigned flank A".into(),
                    feature_kind: "unassigned_spacer".into(),
                    orientation: DesiredConstructCartoonOrientation::Forward,
                    knowledge: DesiredConstructCartoonKnowledge::UnknownPlaceholder,
                    authority: DesiredConstructCartoonAuthority::PlannerFlexible,
                    role: DesiredConstructCartoonSegmentRole::Unassigned,
                    function_group_id: None,
                    length_hint_bp: None,
                },
                DesiredConstructCartoonSegment {
                    id: "backbone".into(),
                    label: "Replication infrastructure".into(),
                    feature_kind: "backbone".into(),
                    orientation: DesiredConstructCartoonOrientation::Forward,
                    knowledge: DesiredConstructCartoonKnowledge::ProjectSequence,
                    authority: DesiredConstructCartoonAuthority::UserFixed,
                    role: DesiredConstructCartoonSegmentRole::Infrastructure,
                    function_group_id: None,
                    length_hint_bp: Some(360),
                },
                DesiredConstructCartoonSegment {
                    id: "infrastructure_flank_right".into(),
                    label: "Unassigned flank B".into(),
                    feature_kind: "unassigned_spacer".into(),
                    orientation: DesiredConstructCartoonOrientation::Forward,
                    knowledge: DesiredConstructCartoonKnowledge::UnknownPlaceholder,
                    authority: DesiredConstructCartoonAuthority::PlannerFlexible,
                    role: DesiredConstructCartoonSegmentRole::Unassigned,
                    function_group_id: None,
                    length_hint_bp: None,
                },
            ],
            boundaries: vec![DesiredConstructCartoonBoundary {
                id: "tss.primary".into(),
                after_segment_id: "unresolved_5prime".into(),
                glyph: DesiredConstructBoundaryGlyph::TranscriptionStart,
                label: "TSS".into(),
            }],
            disclosures: vec![
                "Synthetic style fixture; no biological function or material is asserted.".into(),
            ],
        }
    }

    #[test]
    fn horizontal_callouts_keep_semantics_separate_from_layout() {
        let (svg, regions) = render_desired_construct_cartoon_with_regions(
            &spec(),
            DesiredConstructCartoonStyle::default(),
        );
        assert!(svg.contains("data-label-layout=\"horizontal_callouts\""));
        assert!(svg.contains("data-style-profile=\"schematic_default_v1\""));
        assert!(svg.contains("data-segment-id=\"promoter\""));
        assert!(svg.contains("data-knowledge=\"unknown_sequence\""));
        assert!(svg.contains("data-authority=\"planner_flexible\""));
        assert!(!svg.contains("data-direction-arrow"));
        assert_eq!(regions.len(), 2);
        assert_eq!(regions[0].id, "promoter");
    }

    #[test]
    fn feature_track_assigns_overlaps_to_inner_lanes_and_rejects_parent_overflow() {
        let fixture = spec();
        let mut track = DesiredConstructCartoonFeatureTrack {
            schema: DESIRED_CONSTRUCT_CARTOON_FEATURE_TRACK_SCHEMA.into(),
            id: "genes".into(),
            label: "Annotated genes".into(),
            features: vec![
                DesiredConstructCartoonTrackFeature {
                    id: "gene.a".into(),
                    label: "A".into(),
                    feature_kind: "gene".into(),
                    parent_segment_id: "cds".into(),
                    start_offset_bp: 0,
                    length_bp: 8,
                    orientation: DesiredConstructCartoonOrientation::Forward,
                },
                DesiredConstructCartoonTrackFeature {
                    id: "gene.b".into(),
                    label: "B".into(),
                    feature_kind: "gene".into(),
                    parent_segment_id: "cds".into(),
                    start_offset_bp: 4,
                    length_bp: 4,
                    orientation: DesiredConstructCartoonOrientation::Reverse,
                },
            ],
        };
        let svg = render_desired_construct_cartoon_svg_with_feature_track(&fixture, &track);
        assert!(svg.contains("data-cartoon-feature-track=\"genes\""));
        assert!(svg.contains("data-track-lanes=\"2\""));
        assert!(svg.contains("data-dna-backbone=\"true\""));
        assert!(svg.contains("data-feature-id=\"gene.a\""));
        assert!(svg.contains("data-feature-id=\"gene.b\""));
        assert_eq!(svg.matches("data-lane=\"0\"").count(), 1);
        assert_eq!(svg.matches("data-lane=\"1\"").count(), 1);
        assert!(svg.contains("data-orientation=\"reverse\""));

        track.features[1].start_offset_bp = 10;
        let invalid = render_desired_construct_cartoon_svg_with_feature_track(&fixture, &track);
        assert!(invalid.contains("Invalid desired-construct cartoon"));
        assert!(invalid.contains("exceeds parent"));
    }

    #[test]
    fn assigned_lengths_are_proportional_and_unassigned_flanks_are_compressed() {
        let fixture = golden_spec();
        let geometries = segment_geometries(&fixture);
        let unresolved_sweep = geometries[1].end - geometries[1].start;
        let cds_sweep = geometries[2].end - geometries[2].start;
        let left_flank_sweep = geometries[3].end - geometries[3].start;
        let backbone_sweep = geometries[4].end - geometries[4].start;
        let right_flank_sweep = geometries[5].end - geometries[5].start;
        assert!((unresolved_sweep / cds_sweep - 24.0 / 720.0).abs() < 0.001);
        assert!((backbone_sweep / cds_sweep - 360.0 / 720.0).abs() < 0.001);
        assert!((left_flank_sweep - 15.0).abs() < 0.001);
        assert!((right_flank_sweep - 15.0).abs() < 0.001);

        let svg = render_desired_construct_cartoon_svg(&fixture);
        assert!(svg.contains("data-segment-id=\"backbone\" data-feature-kind=\"backbone\""));
        assert!(svg.contains("data-segment-role=\"infrastructure\""));
        assert!(svg.contains("data-length-bp=\"360\""));
        assert!(svg.contains("fill=\"#56ccf2\" stroke=\"#173f4a\""));
        assert_eq!(svg.matches("data-segment-role=\"unassigned\"").count(), 2);
        assert!(svg.contains("fill=\"none\" stroke=\"#9aa7ad\" stroke-width=\"5.0\""));
        assert!(svg.contains("data-length-bp=\"24\""));
        assert!(svg.contains("data-length-basis=\"proportional\""));
        assert!(svg.contains("data-length-basis=\"compressed\""));
        assert!(!svg.contains("Unassigned flank A"));
        assert!(!svg.contains("Unassigned flank B"));

        let annotated = render_desired_construct_cartoon_svg_with_style(
            &fixture,
            DesiredConstructCartoonStyle {
                show_unassigned_labels: true,
                ..DesiredConstructCartoonStyle::default()
            },
        );
        assert!(annotated.contains("Unassigned flank A"));
        assert!(annotated.contains("Unassigned flank B"));
    }

    #[test]
    fn only_the_terminal_segment_of_a_function_group_carries_a_direction_tip() {
        let forward = render_desired_construct_cartoon_svg(&golden_spec());
        assert_eq!(forward.matches("data-direction-tip=\"forward\"").count(), 1);
        assert!(forward.contains(
            "data-segment-id=\"cds\" data-feature-kind=\"CDS\" data-knowledge=\"exact_sequence\" data-authority=\"user_fixed\" data-orientation=\"forward\" data-segment-role=\"functional\" data-length-basis=\"proportional\" data-length-bp=\"720\" data-function-group=\"expression_unit\" data-direction-tip=\"forward\""
        ));

        let mut reverse = spec();
        for segment in &mut reverse.segments {
            segment.orientation = DesiredConstructCartoonOrientation::Reverse;
            segment.function_group_id = Some("reverse_unit".into());
        }
        let reverse_svg = render_desired_construct_cartoon_svg(&reverse);
        assert_eq!(
            reverse_svg
                .matches("data-direction-tip=\"reverse\"")
                .count(),
            1
        );
        let promoter_start = reverse_svg
            .find("data-segment-id=\"promoter\"")
            .expect("promoter segment");
        let promoter_end = reverse_svg[promoter_start..]
            .find("/>")
            .map(|offset| promoter_start + offset)
            .expect("promoter path end");
        assert!(
            reverse_svg[promoter_start..promoter_end].contains("data-direction-tip=\"reverse\"")
        );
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
        assert!(svg.contains("data-starts-at-segment=\"cds\""));
        assert!(svg.contains(" L "));
        assert!(svg.contains("A 224.0 224.0 0 0 1"));
        assert!(!svg.contains(">TSS</text>"));
        let labelled = render_desired_construct_cartoon_svg_with_style(
            &with,
            DesiredConstructCartoonStyle {
                show_transcription_start_labels: true,
                ..DesiredConstructCartoonStyle::default()
            },
        );
        assert!(labelled.contains(">TSS</text>"));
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

    #[test]
    fn schematic_default_v1_matches_the_committed_golden_svg() {
        let svg = format!("{}\n", render_desired_construct_cartoon_svg(&golden_spec()));
        let expected =
            include_str!("../tests/snapshots/desired_construct_cartoon/schematic_default_v1.svg");
        assert_eq!(svg, expected);
    }

    #[test]
    #[cfg(feature = "snapshot-tests")]
    #[ignore = "regenerates the synthetic desired-construct style snapshot"]
    fn write_schematic_default_v1_snapshot() {
        let output = "tests/snapshots/desired_construct_cartoon/schematic_default_v1.svg";
        fs::create_dir_all("tests/snapshots/desired_construct_cartoon").unwrap();
        fs::write(
            output,
            format!("{}\n", render_desired_construct_cartoon_svg(&golden_spec())),
        )
        .unwrap();
    }
}
