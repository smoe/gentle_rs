//! Circular-map DNA renderer implementation.
//!
//! This module implements the concrete renderer for circular (closed) DNA sequences
//! such as plasmids, viral genomes, and circular chromosomes. It visualizes the
//! sequence as a rotatable circular map, with features as radial
//! segments, and analysis overlays as concentric rings.
//!
//! ## Core Responsibilities
//!
//! - **Circular Coordinate System**: Manages the transformation between linear
//!   sequence coordinates and angular positions (0-360 degrees) on the circle.
//!   Drawing and hit testing use the same view rotation without changing
//!   reference coordinates.
//!
//! - **Radial Feature Layout**: Renders features as arc segments at different radii
//!   based on feature type and hierarchy. Inner features (e.g., CDS within genes) are
//!   drawn at smaller radii than their parent features.
//!
//! - **Circular Feature Geometry**: Computes angular spans and radial positions for
//!   features that may cross the origin (position 0). These features are "unrolled"
//!   and split into two segments if necessary to maintain visual continuity.
//!
//! - **Multiple Cloning Site (MCS) Visualization**: Provides specialized rendering
//!   for MCS regions with clear labels and directional indicators.
//!
//! - **Construct Reasoning Overlays**: Displays construct-reasoning evidence
//!   (similarity, homology) as concentric rings with configurable thickness and
//!   gap factors.
//!
//! - **ORF Color Coding**: Uses a consistent color scheme for open reading frames
//!   across all circular views: frame -1/-2/-3 in light colors, frame +1/+2/+3
//!   in dark colors for quick visual identification.
//!
//! - **Restriction Site Marks**: Shows restriction enzyme cut sites as ticks or
//!   labels around the circle perimeter.
//!
//! - **GC Content Visualization**: Renders GC content as a continuous ring with
//!   color-coded regions.
//!
//! ## Design Principles
//!
//! - **Origin at Top by Default**: Position 0 is rendered at 12 o'clock unless
//!   the view has been rotated.
//!
//! - **Clockwise Layout**: Sequence positions increase in clockwise direction,
//!   consistent with standard circular genome representations.
//!
//! - **Hierarchical Radii**: Parent features (e.g., genes) occupy outer rings,
//!   while child features (e.g., CDS, exons) occupy inner rings, preventing
//!   visual overlap and making hierarchy visually apparent.
//!
//! - **Origin-Crossing Handling**: Features that span the origin are split into
//!   two segments: one from start to end-of-sequence, and one from start-of-sequence
//!   to end. Both segments are rendered with the same styling.
//!
//! - **Thread Safety**: Internal state is protected by `RwLock`; the module expects
//!   to be wrapped in `Arc<RwLock<RenderDnaCircular>>` by callers.
//!
//! ## Invariants
//!
//! - All angular calculations use the circular sequence length as the full 360-degree range
//! - Features are always rendered within the circle bounds, never extending beyond
//! - Origin-crossing features are split into at most two segments
//! - MCS features are rendered with distinct styling for easy identification
//!
//! ## Failure Modes
//!
//! - Zero-length sequences are not supported (caller must ensure non-zero length)
//! - Invalid angular ranges (NaN, infinite) are clamped to valid values
//! - Extremely small circles skip feature rendering to avoid visual clutter
//! - Panics during rendering are caught by the caller (`RenderDna::render`)
//!
//! ## Relationship to Other Modules
//!
//! - **`render_dna`**: The parent facade that holds and manages this renderer
//! - **`dna_display`**: Provides display configuration and visibility settings
//! - **`gc_contents`**: Provides GC content calculations for circular GC ring
//! - **`feature_location`**: Provides utilities for normalizing and unwrapping feature ranges
//!
//! ## Constants Reference
//!
//! - `MCS_CIRCULAR_LABEL_*` constants control MCS label positioning
//! - `CONSTRUCT_REASONING_CIRCULAR_*` constants control overlay ring appearance
//! - `ORF_COLORS` provides the frame-to-color mapping for ORF visualization

use crate::{
    dna_display::{
        ConstructReasoningOverlay, DnaDisplay, Selection, TfbsDisplayCriteria, VcfDisplayCriteria,
    },
    dna_sequence::DNAsequence,
    engine::{ConstructRole, EvidenceClass, RestrictionEnzymeDisplayMode},
    feature_location::{feature_ranges_sorted_i64, normalize_range, unwrap_ranges_monotonic},
    gc_contents::GcContents,
    render_dna::RenderDna,
    render_dna::RestrictionEnzymePosition,
    render_dna::kozak::{KozakStartCache, MARKER_COLOR},
    restriction_enzyme::RestrictionEnzymeKey,
};
use eframe::egui::{
    self, Align2, Color32, FontFamily, FontId, PointerState, Pos2, Rect, Shape, Stroke, StrokeKind,
    Vec2,
};
use gb_io::seq::Feature;
use std::{
    collections::{BTreeSet, HashMap},
    sync::{Arc, LazyLock, RwLock},
};

// Defines static stroke styles (BLACK_1, GRAY_1) and a color map (ORF_COLORS) for Open Reading Frames (ORFs).
pub static BLACK_1: LazyLock<Stroke> = LazyLock::new(|| Stroke {
    width: 1.0,
    color: Color32::BLACK,
});
pub static GRAY_1: LazyLock<Stroke> = LazyLock::new(|| Stroke {
    width: 1.0,
    color: Color32::GRAY,
});
const MCS_CIRCULAR_LABEL_FONT_SIZE: f32 = 11.5;
const MCS_CIRCULAR_LABEL_PAD_X: f32 = 12.0;

struct CircularRestrictionLabel {
    key: RestrictionEnzymeKey,
    tick: Pos2,
    galley: Arc<egui::Galley>,
    color: Color32,
    selected: bool,
    hovered: bool,
}
const MCS_CIRCULAR_LABEL_PAD_Y: f32 = 5.0;
const CONSTRUCT_REASONING_CIRCULAR_THICKNESS_FACTOR: f32 = 0.45;
const CONSTRUCT_REASONING_CIRCULAR_GAP_FACTOR: f32 = 0.45;
static ORF_COLORS: LazyLock<HashMap<i32, Color32>> = LazyLock::new(|| {
    let mut m = HashMap::new();
    m.insert(-1, Color32::LIGHT_RED);
    m.insert(-2, Color32::LIGHT_GREEN);
    m.insert(-3, Color32::LIGHT_BLUE);
    m.insert(1, Color32::DARK_RED);
    m.insert(2, Color32::DARK_GREEN);
    m.insert(3, Color32::DARK_BLUE);
    m
});

/// Represents the position and attributes of a feature (e.g., gene, CDS) on the circular DNA.
#[derive(Debug, Clone)]
struct FeatureSegmentPosition {
    /// 0-based start boundary, unrolled across the origin where necessary.
    from: i64,
    /// Exclusive end boundary; may equal or exceed the molecule length.
    to: i64,
    to_90: i64,
}

/// Represents the position and attributes of a feature (e.g., gene, CDS) on the circular DNA.
#[derive(Debug, Clone)]
struct FeaturePosition {
    feature_number: usize,
    /// 0-based start boundary of the segment envelope, used for radial packing.
    from: i64,
    /// Exclusive end of the unrolled envelope, not a 1-based base index.
    to: i64,
    /// Minimal distance to center of circular feature
    inner: f32,
    /// Maximal distance to center of circular feature
    outer: f32,
    /// Directed features shall end with an arrow-like indication of the direction.
    is_pointy: bool,
    is_mcs: bool,
    color: Color32,
    band: f32,
    label: String,
    segments: Vec<FeatureSegmentPosition>,
    intron_arches: Vec<(i64, i64)>,
    intron_arch_color: Color32,
    intron_arch_width: f32,
    intron_arch_lift_factor: f32,
}

#[derive(Debug, Clone)]
struct ConstructReasoningOverlayBand {
    evidence_id: String,
    start_0based: usize,
    end_0based_exclusive: usize,
    inner: f32,
    outer: f32,
    role: ConstructRole,
    evidence_class: EvidenceClass,
    editable_status: crate::engine::EditableStatus,
}

impl FeaturePosition {
    fn contains_bp_distance(&self, bp: f64, distance: f32, length: f64) -> bool {
        if self.inner > distance || self.outer < distance {
            return false;
        }
        self.segments.iter().any(|segment| {
            (bp - segment.from as f64).rem_euclid(length) < (segment.to_90 - segment.from) as f64
        })
    }

    fn contains_base(&self, bp: i64, length: i64) -> bool {
        (0..length).contains(&bp)
            && self
                .segments
                .iter()
                .any(|segment| (bp - segment.from).rem_euclid(length) < segment.to - segment.from)
    }
}

/// Window-local rotation, measured clockwise from the normal top orientation.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub(crate) struct CircularMapRotation(u16);

impl CircularMapRotation {
    pub(crate) fn new(degrees: u16) -> Self {
        Self(degrees % 360)
    }

    pub(crate) fn degrees(self) -> u16 {
        self.0
    }

    fn turns(self) -> f64 {
        f64::from(self.0) / 360.0
    }

    fn screen_turn(self, reference_turn: f64) -> f64 {
        (reference_turn + self.turns()).rem_euclid(1.0)
    }

    pub(crate) fn reference_turn(self, delta: Vec2) -> f64 {
        (f64::from(delta.y).atan2(f64::from(delta.x)) / std::f64::consts::TAU + 0.25 - self.turns())
            .rem_euclid(1.0)
    }
}

/// Manages the rendering of circular DNA, including features, enzyme sites, and user interactions.
#[derive(Debug, Clone)]
pub struct RenderDnaCircular {
    dna: Arc<RwLock<DNAsequence>>,
    display: Arc<RwLock<DnaDisplay>>,
    sequence_length: i64,
    rotation: CircularMapRotation,
    zoom_percent: u16,
    area: Rect,
    center: Pos2,
    radius: f32,
    features: Vec<FeaturePosition>,
    kozak_starts: KozakStartCache,
    restriction_enzyme_sites: Vec<RestrictionEnzymePosition>,
    selected_feature_number: Option<usize>,
    selected_enzyme: Option<RestrictionEnzymePosition>,
    selected_reasoning_evidence_id: Option<String>,
    hovered_feature_number: Option<usize>,
    hover_enzyme: Option<RestrictionEnzymePosition>,
    hovered_reasoning_evidence_id: Option<String>,
    gc_cache_key: Option<(u64, usize, usize)>,
    gc_cache: GcContents,
    gc_cache_hits: u64,
    gc_cache_misses: u64,
}

impl RenderDnaCircular {
    /// Initializes a new RenderDnaCircular instance.
    pub fn new(dna: Arc<RwLock<DNAsequence>>, display: Arc<RwLock<DnaDisplay>>) -> Self {
        Self {
            dna,
            sequence_length: 0,
            rotation: CircularMapRotation::default(),
            zoom_percent: 100,
            display,
            area: Rect::NOTHING,
            center: Pos2::ZERO,
            radius: 0.0,
            features: vec![],
            kozak_starts: KozakStartCache::default(),
            restriction_enzyme_sites: vec![],
            selected_feature_number: None,
            selected_enzyme: None,
            selected_reasoning_evidence_id: None,
            hovered_feature_number: None,
            hover_enzyme: None,
            hovered_reasoning_evidence_id: None,
            gc_cache_key: None,
            gc_cache: GcContents::default(),
            gc_cache_hits: 0,
            gc_cache_misses: 0,
        }
    }

    pub(crate) fn rotation(&self) -> CircularMapRotation {
        self.rotation
    }

    pub(crate) fn set_rotation(&mut self, rotation: CircularMapRotation) -> bool {
        if self.rotation == rotation {
            return false;
        }
        self.rotation = rotation;
        self.clear_hover_geometry();
        true
    }

    pub(crate) const MIN_ZOOM_PERCENT: u16 = 50;
    pub(crate) const MAX_ZOOM_PERCENT: u16 = 125;

    pub(crate) fn zoom_percent(&self) -> u16 {
        self.zoom_percent
    }

    pub(crate) fn set_zoom_percent(&mut self, zoom: u16) -> bool {
        let zoom = zoom.clamp(Self::MIN_ZOOM_PERCENT, Self::MAX_ZOOM_PERCENT);
        if self.zoom_percent == zoom {
            return false;
        }
        self.zoom_percent = zoom;
        self.clear_hover_geometry();
        true
    }

    fn clear_hover_geometry(&mut self) {
        self.hovered_feature_number = None;
        self.hovered_reasoning_evidence_id = None;
        self.hover_enzyme = None;
        self.restriction_enzyme_sites.clear();
    }

    pub fn invalidate_sequence_derived_caches(&mut self) {
        self.kozak_starts = KozakStartCache::default();
        self.gc_cache_key = None;
        self.gc_cache = GcContents::default();
    }

    pub fn area(&self) -> &Rect {
        &self.area
    }

    fn is_rect_usable(rect: Rect) -> bool {
        rect.min.x.is_finite()
            && rect.min.y.is_finite()
            && rect.max.x.is_finite()
            && rect.max.y.is_finite()
            && rect.width() > 0.0
            && rect.height() > 0.0
    }

    /// Handles click events to select features.
    pub fn on_click(&mut self, pointer_state: PointerState) {
        if let Some(pos) = pointer_state.latest_pos() {
            if let Some(feature) = self.get_clicked_feature(pos) {
                self.selected_feature_number = Some(feature.feature_number);
                self.selected_enzyme = None;
                self.selected_reasoning_evidence_id = None;
            } else if let Some((evidence_id, _, _)) = self
                .get_clicked_construct_reasoning_overlay(pos)
                .map(|band| {
                    (
                        band.evidence_id,
                        band.start_0based,
                        band.end_0based_exclusive,
                    )
                })
            {
                self.selected_feature_number = None;
                self.selected_enzyme = None;
                self.selected_reasoning_evidence_id = Some(evidence_id);
            } else {
                self.selected_feature_number = None;
                self.selected_reasoning_evidence_id = None;
                self.selected_enzyme = self.get_re_site_for_positon(pos);
            }
        } else {
            println!("I RenderDnaCircular::on_click: Could not select any feature.");
        }
    }

    /// Handles hover events to highlight features and enzyme sites.
    pub fn on_hover(&mut self, pointer_state: PointerState) {
        if let Some(pos) = pointer_state.latest_pos() {
            self.hovered_feature_number = self.get_clicked_feature(pos).map(|f| f.feature_number);
            self.hovered_reasoning_evidence_id = if self.hovered_feature_number.is_none() {
                self.get_clicked_construct_reasoning_overlay(pos)
                    .map(|band| band.evidence_id)
            } else {
                None
            };
            self.hover_enzyme = if self.hovered_feature_number.is_none()
                && self.hovered_reasoning_evidence_id.is_none()
            {
                self.get_re_site_for_positon(pos)
            } else {
                None
            };
        } else {
            println!("I RenderDnaCircular::on_hover: Could not select any feature.");
        }
    }

    /// Handles double-click events to select features or enzyme sites.
    pub fn on_double_click(&mut self, pointer_state: PointerState) {
        self.display.write().unwrap().deselect();
        if let Some(pos) = pointer_state.latest_pos() {
            if let Some((feature_number, feature_from, feature_to)) = self
                .get_clicked_feature(pos)
                .map(|feature| (feature.feature_number, feature.from, feature.to))
            {
                self.selected_feature_number = Some(feature_number);
                self.selected_enzyme = None;
                self.selected_reasoning_evidence_id = None;
                // println!("Double-clicked {:?}", feature);
                let selection = Selection::new(
                    feature_from as usize,
                    feature_to as usize,
                    self.sequence_length as usize,
                );
                self.display.write().unwrap().select(selection);
            } else if let Some(band) = self.get_clicked_construct_reasoning_overlay(pos) {
                self.selected_feature_number = None;
                self.selected_enzyme = None;
                self.selected_reasoning_evidence_id = Some(band.evidence_id);
                let selection = Selection::new(
                    band.start_0based,
                    band.end_0based_exclusive,
                    self.sequence_length as usize,
                );
                self.display.write().unwrap().select(selection);
            } else if let Some(re_pos) = self.get_re_site_for_positon(pos) {
                self.selected_feature_number = None;
                self.selected_reasoning_evidence_id = None;
                self.selected_enzyme = Some(re_pos.clone());
                println!("Double-clicked {re_pos:?}");
                let selection = Selection::new(
                    re_pos.key().from() as usize,
                    re_pos.key().to() as usize,
                    self.sequence_length as usize,
                );
                self.display.write().unwrap().select(selection);
            } else {
                println!(
                    "I RenderDnaCircular::on_double_click: Could not select any feature or RestrictionEnzyme."
                );
            }
        }
    }

    /// Finds the restriction enzyme site at a given position.
    fn get_re_site_for_positon(&self, pos: Pos2) -> Option<RestrictionEnzymePosition> {
        self.restriction_enzyme_sites
            .iter()
            .find(|rep| rep.contains(pos))
            .cloned()
    }

    pub(super) fn restriction_label_at(&self, pos: Pos2) -> Option<RestrictionEnzymeKey> {
        self.restriction_enzyme_sites
            .iter()
            .rev()
            .find(|site| site.label_contains(pos))
            .map(|site| site.key().clone())
    }

    /// Finds the feature at a given position.
    fn get_clicked_feature(&self, pos: Pos2) -> Option<&FeaturePosition> {
        let bp = self.reference_bp_at(pos)?;
        let distance = pos.distance(self.center);
        self.features
            .iter()
            .find(|feature| feature.contains_bp_distance(bp, distance, self.sequence_length as f64))
    }

    fn get_clicked_construct_reasoning_overlay(
        &self,
        pos: Pos2,
    ) -> Option<ConstructReasoningOverlayBand> {
        let bp = self.reference_bp_at(pos)?;
        let distance = pos.distance(self.center);
        self.construct_reasoning_overlay_bands()
            .into_iter()
            .find(|band| {
                distance >= band.inner
                    && distance <= band.outer
                    && (band.start_0based as f64..band.end_0based_exclusive as f64).contains(&bp)
            })
    }

    pub fn set_area(&mut self, area: Rect) {
        self.area = area;
        self.center = self.area.center();
    }

    pub fn selected_feature_number(&self) -> Option<usize> {
        self.selected_feature_number.to_owned()
    }

    pub fn hovered_feature_number(&self) -> Option<usize> {
        self.hovered_feature_number
    }

    pub fn selected_restriction_enzyme(&self) -> Option<RestrictionEnzymePosition> {
        self.selected_enzyme.clone()
    }

    pub fn hovered_restriction_enzyme(&self) -> Option<RestrictionEnzymePosition> {
        self.hover_enzyme.clone()
    }

    pub fn selected_reasoning_evidence_id(&self) -> Option<String> {
        self.selected_reasoning_evidence_id.clone()
    }

    pub fn hovered_reasoning_evidence_id(&self) -> Option<String> {
        self.hovered_reasoning_evidence_id.clone()
    }

    pub fn select_restriction_enzyme(&mut self, selected: Option<RestrictionEnzymePosition>) {
        let has_selected = selected.is_some();
        self.selected_enzyme = selected;
        if has_selected {
            self.selected_feature_number = None;
            self.selected_reasoning_evidence_id = None;
        }
    }

    pub fn select_feature(&mut self, feature_number: Option<usize>) {
        self.selected_feature_number = feature_number;
        if feature_number.is_some() {
            self.selected_enzyme = None;
            self.selected_reasoning_evidence_id = None;
        }
    }

    pub fn select_reasoning_evidence(&mut self, evidence_id: Option<String>) {
        let has_selected = evidence_id.is_some();
        self.selected_reasoning_evidence_id = evidence_id;
        if has_selected {
            self.selected_feature_number = None;
            self.selected_enzyme = None;
        }
    }

    fn layout_needs_recomputing(&self) -> bool {
        self.display
            .read()
            .map(|d| d.update_layout().update_map_dna())
            .unwrap_or(false)
    }

    fn layout_was_updated(&self) {
        self.display
            .write()
            .unwrap()
            .update_layout_mut()
            .map_dna_updated();
    }

    /// Renders the circular DNA visualization
    pub(crate) fn paint_gibson_origin_bands(
        &self,
        painter: &egui::Painter,
        pointer: Option<Pos2>,
        bands: &[crate::render_dna::GibsonOriginBand],
    ) -> Option<usize> {
        if self.radius < 12.0 || self.sequence_length <= 0 {
            return None;
        }
        let radius = self.radius + 5.0;
        let pointer_bp = pointer.and_then(|pos| {
            let delta = pos - self.center;
            if (delta.length() - radius).abs() > 5.0 {
                return None;
            }
            self.reference_bp_at(pos)
        });
        for band in bands {
            let arc = self.generate_arc_bp(radius, band.start as i64, band.end as i64);
            if arc.len() > 1 {
                painter.add(Shape::line(arc, Stroke::new(4.0, band.color)));
            }
        }
        let bp = pointer_bp?;
        bands
            .iter()
            .position(|band| (band.start as f64..band.end as f64).contains(&bp))
    }

    pub fn render(&mut self, ui: &mut egui::Ui, area: Rect) {
        let radius =
            area.width().min(area.height()) * 0.35 * (f32::from(self.zoom_percent) / 100.0);
        let geometry_changed = self.area != area || self.radius != radius;
        self.area = area;
        self.radius = radius;
        self.center = self.area.center();
        self.sequence_length = self.dna.read().expect("DNA lock poisoned").len() as i64;
        if !Self::is_rect_usable(self.area) {
            return;
        }
        let painter = ui.painter_at(self.area);

        if self.sequence_length <= 0 {
            self.draw_main_label(&painter);
            self.draw_bp(&painter);
            return;
        }

        if geometry_changed || self.layout_needs_recomputing() {
            self.layout_features();
            self.layout_was_updated();
        }

        self.draw_selection(&painter);
        self.draw_backbone(&painter);
        self.draw_kozak_contexts(&painter);
        self.draw_gc_contents(&painter);
        self.draw_methylation_sites(&painter);
        self.draw_construct_reasoning_overlay(&painter);
        self.draw_main_label(&painter);
        self.draw_bp(&painter);
        self.draw_open_reading_frames(&painter);
        self.draw_restriction_enzyme_sites(&painter);
        self.draw_features(&painter);
        self.draw_hovered_feature(&painter);
    }

    fn draw_kozak_contexts(&mut self, painter: &egui::Painter) {
        if !self.kozak_starts.refresh(&self.dna, &self.display) {
            return;
        }
        let stroke = Stroke::new(2.0, MARKER_COLOR);
        let offset = (self.radius * 0.1).min(5.0);
        for site in self.kozak_starts.in_span(0, self.sequence_length as usize) {
            let radius = self.radius + if site.reverse { -offset } else { offset };
            let arc = (site.context_start..=site.context_end)
                .map(|bp| self.pos2xy(bp as i64, radius))
                .collect();
            painter.add(Shape::line(arc, stroke));
            let entry = site.entry_boundary as i64;
            painter.line_segment(
                [self.pos2xy(entry, self.radius), self.pos2xy(entry, radius)],
                stroke,
            );
        }
    }

    /// Draws a filled circular section
    fn draw_circle_section(&self, start: u64, end: u64, color: Color32, painter: &egui::Painter) {
        let length = self.sequence_length.max(1) as f64;
        let span = end.saturating_sub(start) as f64;
        // A sector wider than a semicircle is not a convex polygon.
        let pieces = (span * 2.0 / length).ceil() as usize;
        for piece in 0..pieces {
            let points = std::iter::once(self.center).chain((0..=64).map(|step| {
                let bp = start as f64 + span * (piece as f64 + step as f64 / 64.0) / pieces as f64;
                self.position_on_ring(bp, self.radius)
            }));
            painter.add(Shape::convex_polygon(points.collect(), color, Stroke::NONE));
        }
    }

    /// Draws the selected region on the circular DNA
    fn draw_selection(&self, painter: &egui::Painter) {
        let selection = match self.display.read().unwrap().map_selection() {
            Some(selection) => selection,
            None => return,
        };
        let parts = selection.parts();
        for part in parts {
            self.draw_circle_section(part.0 as u64, part.1 as u64, Color32::LIGHT_GRAY, painter);
        }
    }

    /// Displays information about the hovered feature
    fn draw_hovered_feature(&self, painter: &egui::Painter) {
        let Some(feature_id) = self.hovered_feature_number else {
            return;
        };
        let Some(fp) = self
            .features
            .iter()
            .find(|feature| feature.feature_number == feature_id)
        else {
            return;
        };
        let feature = self
            .dna
            .read()
            .unwrap()
            .features()
            .get(fp.feature_number)
            .cloned();
        if let Some(feature) = feature
            && let Ok((from, to)) = feature.location.find_bounds()
        {
            let text = Self::feature_hover_text(&fp.label, from, to);
            let font = FontId {
                size: 12.0,
                family: FontFamily::Monospace,
            };
            painter.text(
                self.area.left_bottom(),
                Align2::LEFT_BOTTOM,
                text,
                font.to_owned(),
                Color32::DARK_GRAY,
            );
        }
    }

    fn feature_hover_text(label: &str, from: i64, to: i64) -> String {
        format!("{label}: {}-{to} bp", from.saturating_add(1))
    }

    fn reference_bp_at(&self, pos: Pos2) -> Option<f64> {
        let delta = pos - self.center;
        (self.sequence_length > 0 && delta.is_finite() && delta != Vec2::ZERO)
            .then(|| self.rotation.reference_turn(delta) * self.sequence_length as f64)
    }

    /// Draws an arc with an arrow indicating direction
    fn draw_pointed_arc(
        &self,
        from: i64,
        to: i64,
        radius: f32,
        is_reverse: bool,
        stroke: Stroke,
        painter: &egui::Painter,
    ) {
        if from >= to {
            return;
        }
        let span = to - from;
        let steps = ((span + 9) / 10).clamp(1, 720);
        let (start, tip) = if is_reverse { (to, from) } else { (from, to) };
        let mut previous = self.pos2xy(start, radius);
        painter.circle_filled(previous, radius / 75.0, stroke.color);
        for step in 1..=steps {
            let pos = start + (tip - start) * step / steps;
            let point = self.pos2xy(pos, radius);
            painter.line_segment([previous, point], stroke);
            previous = point;
        }
        let tail = if is_reverse {
            tip + span.min(20)
        } else {
            tip - span.min(20)
        };
        for factor in [0.98, 1.02] {
            painter.line_segment(
                [self.pos2xy(tail, radius * factor), self.pos2xy(tip, radius)],
                stroke,
            );
        }
    }

    /// Draws Open Reading Frames (ORFs) on the circular DNA
    fn draw_open_reading_frames(&self, painter: &egui::Painter) {
        if !self
            .display
            .read()
            .unwrap()
            .show_open_reading_frames_effective()
        {
            return;
        }
        let orfs = self.dna.read().unwrap().open_reading_frames().to_owned();
        for orf in orfs {
            let color = match ORF_COLORS.get(&orf.frame()) {
                Some(color) => color.to_owned(),
                None => continue,
            };
            let radius = self.radius * 1.1 + self.radius * 0.05 * (orf.frame() as f32);
            let stroke = Stroke::new(1.0_f32, color);
            let Some((from, end)) =
                orf.unrolled_bounds_0based(self.sequence_length.max(0) as usize)
            else {
                continue;
            };
            self.draw_pointed_arc(
                from as i64,
                end as i64,
                radius,
                orf.is_reverse(),
                stroke,
                painter,
            );
        }
    }

    /// Draws methylation sites on the circular DNA
    fn draw_methylation_sites(&self, painter: &egui::Painter) {
        if !self.display.read().unwrap().show_methylation_sites() {
            return;
        }
        let radius_lower = self.radius * 0.97;
        let stroke = Stroke::new(1.0_f32, Color32::DARK_RED);
        let methylation_sites = self.dna.read().unwrap().methylation_sites().to_owned();
        for site in methylation_sites.sites() {
            let point1 = self.pos2xy(*site as i64, self.radius);
            let point2 = self.pos2xy(*site as i64, radius_lower);
            painter.line_segment([point1, point2], stroke.to_owned());
        }
    }

    /// Draws GC content regions on the circular DNA.
    fn draw_gc_contents(&mut self, painter: &egui::Painter) {
        crate::gentle_gui_profile_scope!("RenderDnaCircular::gc_contents");
        let (show_gc, gc_content_bin_size_bp) = self
            .display
            .read()
            .map(|display| (display.show_gc_contents(), display.gc_content_bin_size_bp()))
            .unwrap_or((false, 100));
        if !show_gc {
            return;
        }
        if let Ok(dna) = self.dna.read() {
            let key = (dna.feature_generation(), dna.len(), gc_content_bin_size_bp);
            if self.gc_cache_key == Some(key) {
                self.gc_cache_hits = self.gc_cache_hits.saturating_add(1);
            } else {
                self.gc_cache = GcContents::new_from_sequence_with_bin_size(
                    dna.forward_bytes(),
                    gc_content_bin_size_bp,
                );
                self.gc_cache_key = Some(key);
                self.gc_cache_misses = self.gc_cache_misses.saturating_add(1);
            }
        }
        let mesh = self.gc_ring_mesh(painter.pixels_per_point());
        if !mesh.is_empty() {
            painter.add(Shape::mesh(mesh));
        }
    }

    fn gc_ring_mesh(&self, pixels_per_point: f32) -> egui::Mesh {
        let mut mesh = egui::Mesh::default();
        let radius = self.radius * 2.0 / 3.0;
        if radius <= 0.0 || self.sequence_length <= 0 {
            return mesh;
        }
        let half_width = 5.0_f32.min(radius * 0.5);
        let feather = (0.5 / pixels_per_point).min(half_width);
        let inner = radius - half_width;
        let outer = radius + half_width;
        // Keep the arc's chord error below a quarter of a physical pixel.
        let max_angle = (2.0 / f64::from((outer + feather) * pixels_per_point))
            .sqrt()
            .min(std::f64::consts::FRAC_PI_8);
        let length = self.sequence_length as f64;
        for region in self.gc_cache.regions() {
            let from = region.from() as f64;
            let span = (region.to() - region.from()) as f64;
            let segments = ((span / length * std::f64::consts::TAU) / max_angle)
                .ceil()
                .max(1.0) as usize;
            let gc = (region.gc() * 255.0) as u8;
            let color = Color32::from_rgb(255 - gc, gc, 0);
            for step in 0..=segments {
                let bp = (from + span * step as f64 / segments as f64) % length;
                let first = mesh.vertices.len() as u32;
                // Feather only the circular edges; adjacent bins share their radial edge.
                for (edge, tint) in [
                    (inner - feather, Color32::TRANSPARENT),
                    (inner, color),
                    (outer, color),
                    (outer + feather, Color32::TRANSPARENT),
                ] {
                    mesh.colored_vertex(self.position_on_ring(bp, edge), tint);
                }
                if step != 0 {
                    for lane in 0..3 {
                        let before = first - 4 + lane;
                        let after = first + lane;
                        mesh.add_triangle(before, before + 1, after);
                        mesh.add_triangle(before + 1, after + 1, after);
                    }
                }
            }
        }
        mesh
    }

    /// Draws the backbone of the circular DNA with tick marks
    fn draw_backbone(&mut self, painter: &egui::Painter) {
        painter.circle_stroke(self.center.to_owned(), self.radius, BLACK_1.to_owned());
        let mut tick: i64 = 1;
        while tick * 10 < self.sequence_length {
            tick *= 10;
        }

        let font_tick = FontId {
            size: 9.0,
            family: FontFamily::Monospace,
        };

        let mut pos = tick; // Skip 0 point
        while pos < self.sequence_length {
            let p1 = self.pos2xy(pos, self.radius);
            let p2 = self.pos2xy(pos, self.radius * 0.87);
            let p3 = self.pos2xy(pos, self.radius * 0.85);
            painter.line_segment([p1, p2], BLACK_1.to_owned());

            let align = if self.on_right_half(pos) {
                Align2::RIGHT_CENTER
            } else {
                Align2::LEFT_CENTER
            };
            painter.text(
                p3,
                align,
                format!("{pos}"),
                font_tick.to_owned(),
                Color32::BLACK,
            );

            pos += tick;
        }
        if self.rotation != CircularMapRotation::default() && self.sequence_length > 0 {
            painter.line_segment(
                [
                    self.pos2xy(0, self.radius),
                    self.pos2xy(0, self.radius * 0.81),
                ],
                Stroke::new(1.5, Color32::BLACK),
            );
            painter.text(
                self.pos2xy(0, self.radius * 0.74),
                Align2::CENTER_CENTER,
                "Start (1)",
                font_tick,
                Color32::BLACK,
            );
        }
    }

    /// Lays out features on the circular DNA
    fn layout_features(&mut self) {
        self.features.clear();
        let (
            show_cds_features,
            show_gene_features,
            show_mrna_features,
            show_repeat_features,
            show_contextual_transcript_features,
            show_tfbs,
            tfbs_display_criteria,
            vcf_display_criteria,
            hidden_feature_kinds,
        ) = {
            let display = self.display.read().expect("Display lock poisoned");
            (
                display.show_cds_features_effective(),
                display.show_gene_features(),
                display.show_mrna_features(),
                display.show_repeat_features(),
                display.show_contextual_transcript_features(),
                display.show_tfbs(),
                display.tfbs_display_criteria(),
                display.vcf_display_criteria(),
                display.hidden_feature_kinds().clone(),
            )
        };
        {
            let dna = self.dna.read().expect("DNA lock poisoned");
            for (feature_number, feature) in dna.features().iter().enumerate() {
                let fp_opt = self.layout_feature_from_location(
                    feature,
                    show_cds_features,
                    show_gene_features,
                    show_mrna_features,
                    show_repeat_features,
                    show_contextual_transcript_features,
                    show_tfbs,
                    tfbs_display_criteria,
                    &vcf_display_criteria,
                    &hidden_feature_kinds,
                );
                if let Some(mut fp) = fp_opt {
                    fp.feature_number = feature_number;
                    self.features.push(fp);
                }
            }
        }
        self.compact_feature_bands();
    }

    fn normalized_feature_range(&self, from: i64, to: i64) -> Option<(i64, i64)> {
        normalize_range(self.sequence_length, from, to)
    }

    fn compact_feature_bands(&mut self) {
        if self.features.is_empty() || self.sequence_length <= 0 {
            return;
        }

        let thickness = self.feature_thickness().max(1.0);
        let lane_gap = (thickness * 0.35).max(1.0);
        let base_offset = (thickness * 0.15).max(0.5);
        let overlap_padding_bp = ((self.sequence_length as f32) * 0.002).ceil() as i64;

        #[derive(Clone)]
        struct Seed {
            feature_index: usize,
            start: i64,
            end: i64,
            span: i64,
        }

        let mut seeds: Vec<Seed> = self
            .features
            .iter()
            .enumerate()
            .filter_map(|(idx, feature)| {
                let (start, end) = self.normalized_feature_range(feature.from, feature.to)?;
                Some(Seed {
                    feature_index: idx,
                    start,
                    end,
                    span: end.saturating_sub(start).max(1),
                })
            })
            .collect();

        seeds.sort_by(|a, b| b.span.cmp(&a.span).then_with(|| a.start.cmp(&b.start)));

        let mut lane_ends: Vec<Vec<(i64, i64)>> = Vec::new();
        let mut lane_for_feature: Vec<usize> = vec![0; self.features.len()];

        'seed_loop: for seed in seeds {
            for (lane_idx, lane_ranges) in lane_ends.iter_mut().enumerate() {
                let collides = lane_ranges.iter().any(|(other_start, other_end)| {
                    !(seed.end + overlap_padding_bp < *other_start
                        || seed.start > *other_end + overlap_padding_bp)
                });
                if !collides {
                    lane_ranges.push((seed.start, seed.end));
                    lane_for_feature[seed.feature_index] = lane_idx;
                    continue 'seed_loop;
                }
            }
            lane_ends.push(vec![(seed.start, seed.end)]);
            lane_for_feature[seed.feature_index] = lane_ends.len() - 1;
        }

        for (feature_idx, feature) in self.features.iter_mut().enumerate() {
            let lane = lane_for_feature.get(feature_idx).copied().unwrap_or(0) as f32;
            let inner = self.radius + base_offset + lane * (thickness + lane_gap);
            feature.inner = inner;
            feature.outer = inner + thickness;
            feature.band = lane + 1.0;
        }
    }

    fn feature_thickness(&self) -> f32 {
        self.radius / 20.0
    }

    fn construct_reasoning_role_color(role: ConstructRole) -> Color32 {
        match role {
            ConstructRole::Promoter => Color32::from_rgb(234, 88, 12),
            ConstructRole::Enhancer => Color32::from_rgb(217, 119, 6),
            ConstructRole::Gene => Color32::from_rgb(37, 99, 235),
            ConstructRole::Transcript => Color32::from_rgb(8, 145, 178),
            ConstructRole::Exon => Color32::from_rgb(34, 197, 94),
            ConstructRole::Utr5Prime | ConstructRole::Utr3Prime => Color32::from_rgb(16, 185, 129),
            ConstructRole::Cds => Color32::from_rgb(79, 70, 229),
            ConstructRole::Terminator => Color32::from_rgb(220, 38, 38),
            ConstructRole::Variant => Color32::from_rgb(236, 72, 153),
            ConstructRole::SignalPeptide | ConstructRole::LocalizationSignal => {
                Color32::from_rgb(236, 72, 153)
            }
            ConstructRole::HomologyArm | ConstructRole::FusionBoundary => {
                Color32::from_rgb(124, 58, 237)
            }
            ConstructRole::RepeatRegion => Color32::from_rgb(71, 85, 105),
            ConstructRole::MobileElement => Color32::from_rgb(168, 85, 247),
            ConstructRole::RestrictionSite => Color32::from_rgb(185, 28, 28),
            ConstructRole::SpliceBoundary => Color32::from_rgb(202, 138, 4),
            ConstructRole::Tfbs => Color32::from_rgb(190, 24, 93),
            ConstructRole::Linker | ConstructRole::Tag => Color32::from_rgb(20, 184, 166),
            ConstructRole::ContextBaggage | ConstructRole::Other => {
                Color32::from_rgb(100, 116, 139)
            }
        }
    }

    fn construct_reasoning_overlay_fill(
        role: ConstructRole,
        evidence_class: EvidenceClass,
        editable_status: crate::engine::EditableStatus,
    ) -> Color32 {
        let base = Self::construct_reasoning_role_color(role);
        let alpha = match evidence_class {
            EvidenceClass::HardFact => 180,
            EvidenceClass::ReliableAnnotation => 145,
            EvidenceClass::ContextEvidence => 120,
            EvidenceClass::SoftHypothesis => 95,
            EvidenceClass::UserOverride => 210,
        };
        let alpha = match editable_status {
            crate::engine::EditableStatus::Draft => alpha,
            crate::engine::EditableStatus::Accepted => (alpha + 30).min(230),
            crate::engine::EditableStatus::Rejected => (alpha / 3).max(42),
            crate::engine::EditableStatus::Locked => (alpha + 12).min(220),
        };
        Color32::from_rgba_unmultiplied(base.r(), base.g(), base.b(), alpha)
    }

    fn construct_reasoning_overlay_stroke(
        role: ConstructRole,
        evidence_class: EvidenceClass,
        editable_status: crate::engine::EditableStatus,
    ) -> Stroke {
        let width: f32 = match evidence_class {
            EvidenceClass::HardFact | EvidenceClass::UserOverride => 1.2_f32,
            EvidenceClass::ReliableAnnotation => 1.0_f32,
            EvidenceClass::ContextEvidence => 0.9_f32,
            EvidenceClass::SoftHypothesis => 0.8_f32,
        };
        match editable_status {
            crate::engine::EditableStatus::Draft => Stroke::new(
                width,
                Self::construct_reasoning_role_color(role).gamma_multiply(0.75),
            ),
            crate::engine::EditableStatus::Accepted => {
                Stroke::new(width.max(1.4_f32), Color32::from_rgb(22, 163, 74))
            }
            crate::engine::EditableStatus::Rejected => {
                Stroke::new(width.max(1.0_f32), Color32::from_gray(116))
            }
            crate::engine::EditableStatus::Locked => {
                Stroke::new(width.max(1.2_f32), Color32::from_rgb(14, 116, 144))
            }
        }
    }

    fn construct_reasoning_overlay_bands(&self) -> Vec<ConstructReasoningOverlayBand> {
        let (
            show_overlay,
            overlay,
            hidden_construct_reasoning_roles,
            hidden_construct_reasoning_evidence_classes,
        ) = self
            .display
            .read()
            .map(|display| {
                (
                    display.show_construct_reasoning_overlay(),
                    display.construct_reasoning_overlay().cloned(),
                    display.hidden_construct_reasoning_roles().clone(),
                    display
                        .hidden_construct_reasoning_evidence_classes()
                        .clone(),
                )
            })
            .unwrap_or((false, None, BTreeSet::new(), BTreeSet::new()));
        if !show_overlay || self.sequence_length <= 0 {
            return vec![];
        }
        let Some(ConstructReasoningOverlay { evidence, .. }) = overlay else {
            return vec![];
        };
        let thickness =
            (self.feature_thickness() * CONSTRUCT_REASONING_CIRCULAR_THICKNESS_FACTOR).max(2.0);
        let gap = (thickness * CONSTRUCT_REASONING_CIRCULAR_GAP_FACTOR).max(1.0);
        let overlap_padding_bp = ((self.sequence_length as f32) * 0.002).ceil() as i64;
        let mut outer_ranges: Vec<Vec<(i64, i64)>> = vec![];
        let mut inner_ranges: Vec<Vec<(i64, i64)>> = vec![];
        let mut bands = vec![];

        let mut seeds = evidence
            .into_iter()
            .filter_map(|span| {
                if hidden_construct_reasoning_roles.contains(&span.role)
                    || hidden_construct_reasoning_evidence_classes.contains(&span.evidence_class)
                {
                    return None;
                }
                let start = span.start_0based.min(self.sequence_length as usize) as i64;
                let end = span.end_0based_exclusive.min(self.sequence_length as usize) as i64;
                if end <= start {
                    return None;
                }
                Some((span, start, end))
            })
            .collect::<Vec<_>>();
        seeds.sort_by(|left, right| {
            let left_span = left.2.saturating_sub(left.1);
            let right_span = right.2.saturating_sub(right.1);
            right_span
                .cmp(&left_span)
                .then_with(|| left.1.cmp(&right.1))
        });

        for (span, start, end) in seeds {
            let place_outer = !matches!(span.strand.as_deref(), Some("-"));
            let lane_ranges = if place_outer {
                &mut outer_ranges
            } else {
                &mut inner_ranges
            };
            let mut lane = None;
            for (lane_idx, ranges) in lane_ranges.iter_mut().enumerate() {
                let collides = ranges.iter().any(|(other_start, other_end)| {
                    !(end + overlap_padding_bp < *other_start
                        || start > *other_end + overlap_padding_bp)
                });
                if !collides {
                    ranges.push((start, end));
                    lane = Some(lane_idx);
                    break;
                }
            }
            let lane = lane.unwrap_or_else(|| {
                lane_ranges.push(vec![(start, end)]);
                lane_ranges.len() - 1
            }) as f32;

            let (inner, outer) = if place_outer {
                let inner = self.radius + 10.0 + lane * (thickness + gap);
                (inner, inner + thickness)
            } else {
                let outer = self.radius - 10.0 - lane * (thickness + gap);
                (outer - thickness, outer)
            };
            if inner <= 2.0 || outer <= inner {
                continue;
            }
            bands.push(ConstructReasoningOverlayBand {
                evidence_id: span.evidence_id,
                start_0based: start as usize,
                end_0based_exclusive: end as usize,
                inner,
                outer,
                role: span.role,
                evidence_class: span.evidence_class,
                editable_status: span.editable_status,
            });
        }
        bands
    }

    fn draw_construct_reasoning_overlay(&self, painter: &egui::Painter) {
        for band in self.construct_reasoning_overlay_bands() {
            let mut points = self.generate_arc_bp(
                band.outer,
                band.start_0based as i64,
                band.end_0based_exclusive as i64,
            );
            let mut inner_points = self.generate_arc_bp(
                band.inner,
                band.start_0based as i64,
                band.end_0based_exclusive as i64,
            );
            if points.len() < 2 || inner_points.len() < 2 {
                continue;
            }
            inner_points.reverse();
            points.extend(inner_points);
            let stroke = if self.selected_reasoning_evidence_id.as_deref()
                == Some(band.evidence_id.as_str())
            {
                Stroke::new(2.0_f32, Color32::YELLOW)
            } else if self.hovered_reasoning_evidence_id.as_deref()
                == Some(band.evidence_id.as_str())
            {
                Stroke::new(1.6_f32, Color32::WHITE)
            } else {
                Self::construct_reasoning_overlay_stroke(
                    band.role,
                    band.evidence_class,
                    band.editable_status,
                )
            };
            painter.add(Shape::convex_polygon(
                points,
                Self::construct_reasoning_overlay_fill(
                    band.role,
                    band.evidence_class,
                    band.editable_status,
                ),
                stroke,
            ));
        }
    }

    fn intron_arch_style(feature: &Feature, base_color: Color32) -> (Color32, f32, f32) {
        if RenderDna::is_mrna_feature(feature) {
            // mRNA gets stronger intron arches because exon/intron structure is central here.
            return (Color32::from_rgb(120, 60, 20), 1.8, 1.05);
        }
        if RenderDna::is_cds_feature(feature) || RenderDna::is_gene_feature(feature) {
            return (base_color.gamma_multiply(0.8), 1.25, 0.75);
        }
        if RenderDna::is_regulatory_feature(feature) {
            return (base_color.gamma_multiply(0.85), 1.1, 0.65);
        }
        (Color32::DARK_GRAY, 1.0, 0.6)
    }

    fn layout_feature_from_location(
        &self,
        feature: &Feature,
        show_cds_features: bool,
        show_gene_features: bool,
        show_mrna_features: bool,
        show_repeat_features: bool,
        show_contextual_transcript_features: bool,
        show_tfbs: bool,
        tfbs_display_criteria: TfbsDisplayCriteria,
        vcf_display_criteria: &VcfDisplayCriteria,
        hidden_feature_kinds: &BTreeSet<String>,
    ) -> Option<FeaturePosition> {
        if !Self::draw_feature(
            feature,
            show_cds_features,
            show_gene_features,
            show_mrna_features,
            show_repeat_features,
            show_contextual_transcript_features,
            show_tfbs,
            tfbs_display_criteria,
            vcf_display_criteria,
            hidden_feature_kinds,
        ) {
            return None;
        }
        let seq_len = self.sequence_length;
        if seq_len <= 0 {
            return None;
        }
        let location_ranges = feature_ranges_sorted_i64(feature);
        if location_ranges.is_empty() {
            return None;
        }
        let ranges = unwrap_ranges_monotonic(seq_len, &location_ranges);
        if ranges.is_empty() {
            return None;
        }

        let feature_from = ranges.first()?.0;
        let feature_to = ranges.last()?.1;

        let feature_color = RenderDna::feature_color(feature);
        let (intron_arch_color, intron_arch_width, intron_arch_lift_factor) =
            Self::intron_arch_style(feature, feature_color);
        let mut ret: FeaturePosition = FeaturePosition {
            feature_number: 0,
            from: feature_from,
            to: feature_to,
            inner: 0.0,
            outer: 0.0,
            is_pointy: RenderDna::is_feature_pointy(feature),
            is_mcs: RenderDna::is_mcs_feature(feature),
            color: feature_color,
            band: 0.0,
            label: RenderDna::feature_name(feature),
            segments: vec![],
            intron_arches: vec![],
            intron_arch_color,
            intron_arch_width,
            intron_arch_lift_factor,
        };
        // Actual radial packing is computed later for currently visible features.
        ret.inner = self.radius - self.feature_thickness() / 2.0;
        ret.outer = self.radius + self.feature_thickness() / 2.0;
        if ret.inner > ret.outer {
            std::mem::swap(&mut ret.inner, &mut ret.outer);
        }
        ret.segments = ranges
            .iter()
            .enumerate()
            .map(|(idx, (range_start, range_end))| {
                let is_last_segment = idx + 1 == ranges.len();
                let to_90 = if ret.is_pointy && is_last_segment {
                    range_end - (range_end - range_start) / 20
                } else {
                    *range_end
                };
                FeatureSegmentPosition {
                    from: *range_start,
                    to: *range_end,
                    to_90,
                }
            })
            .collect();
        ret.intron_arches = ranges
            .windows(2)
            .filter_map(|pair| {
                let (_left_start, left_end) = pair[0];
                let (right_start, _right_end) = pair[1];
                if right_start > left_end + 1 {
                    Some((left_end, right_start))
                } else {
                    None
                }
            })
            .collect();
        Some(ret)
    }

    fn draw_features(&mut self, painter: &egui::Painter) {
        let (show_features, linked_base) = {
            let display = self.display.read().expect("Display lock poisoned");
            (
                display.show_features(),
                display.sequence_text_selected_base(),
            )
        };
        if !show_features {
            return;
        }
        let mut occupied_label_rects: Vec<Rect> = self
            .restriction_enzyme_sites
            .iter()
            .map(|site| site.area)
            .collect();
        for feature in &self.features {
            let linked = linked_base
                .is_some_and(|bp| feature.contains_base(bp as i64, self.sequence_length));
            self.draw_feature_from_range(painter, feature, &mut occupied_label_rects, linked);
        }
    }

    /// Draws a feature from a given range
    fn draw_feature_from_range(
        &self,
        painter: &egui::Painter,
        ret: &FeaturePosition,
        occupied_label_rects: &mut Vec<Rect>,
        linked: bool,
    ) {
        let selected = self.selected_feature_number == Some(ret.feature_number);
        let hovered = self.hovered_feature_number == Some(ret.feature_number);
        let feature_stroke_width = if selected || linked {
            1.7
        } else if hovered {
            1.3
        } else {
            1.0
        } + if ret.is_mcs { 0.35 } else { 0.0 };

        for (segment_idx, segment) in ret.segments.iter().enumerate() {
            let mut feature_points: Vec<Pos2> = vec![];
            feature_points.push(self.pos2xy(segment.from, ret.outer));
            feature_points.push(self.pos2xy(segment.from, ret.inner));

            let points = self.generate_arc_bp(ret.inner, segment.from, segment.to_90);
            feature_points.extend(points);

            let is_last_segment = segment_idx + 1 == ret.segments.len();
            if ret.is_pointy && is_last_segment {
                feature_points.push(self.pos2xy(segment.to, (ret.outer + ret.inner) / 2.0));
            }

            feature_points.push(self.pos2xy(segment.to_90, ret.outer));

            let points = self.generate_arc_bp(ret.outer, segment.from, segment.to_90);
            feature_points.extend(points.into_iter().rev());

            let stroke = Stroke {
                width: feature_stroke_width,
                color: if linked { Color32::YELLOW } else { ret.color },
            };
            let line = Shape::closed_line(feature_points, stroke);
            painter.add(line);
        }

        let mut connector_radius =
            ret.outer + self.feature_thickness() * ret.intron_arch_lift_factor;
        if selected {
            connector_radius += self.feature_thickness() * 0.15;
        } else if hovered {
            connector_radius += self.feature_thickness() * 0.08;
        }
        let mut connector_color = ret.intron_arch_color;
        let mut connector_width = ret.intron_arch_width;
        if hovered {
            connector_color = connector_color.gamma_multiply(1.15);
            connector_width += 0.2;
        }
        if selected {
            connector_color = Color32::YELLOW;
            connector_width += 0.5;
        }
        for (from, to) in &ret.intron_arches {
            self.draw_intron_arch(
                painter,
                *from,
                *to,
                ret.outer,
                connector_radius,
                connector_color,
                connector_width,
            );
        }

        let font_feature = FontId {
            size: if ret.is_mcs {
                MCS_CIRCULAR_LABEL_FONT_SIZE
            } else {
                10.0
            },
            family: FontFamily::Monospace,
        };

        // Draw feature label
        if !ret.label.trim().is_empty() {
            let text_size = painter
                .layout_no_wrap(ret.label.to_owned(), font_feature.to_owned(), ret.color)
                .size();
            if let Some((point, align, rect)) =
                self.find_feature_label_placement(ret, text_size, occupied_label_rects)
            {
                if ret.is_mcs {
                    painter.rect_filled(rect, 5.0, Self::mcs_badge_fill(ret.color));
                    painter.rect_stroke(
                        rect,
                        5.0,
                        Stroke::new(1.4_f32, ret.color.gamma_multiply(0.85)),
                        StrokeKind::Inside,
                    );
                    painter.text(
                        rect.center(),
                        Align2::CENTER_CENTER,
                        ret.label.to_owned(),
                        font_feature,
                        Color32::from_rgb(24, 24, 24),
                    );
                } else {
                    painter.text(point, align, ret.label.to_owned(), font_feature, ret.color);
                }
                occupied_label_rects.push(rect);
            }
        }
    }

    fn label_rect_from_anchor(point: Pos2, align: Align2, text_size: Vec2) -> Rect {
        let h2 = text_size.y * 0.5;
        match align {
            Align2::LEFT_CENTER => Rect::from_min_size(Pos2::new(point.x, point.y - h2), text_size),
            Align2::RIGHT_CENTER => {
                Rect::from_min_size(Pos2::new(point.x - text_size.x, point.y - h2), text_size)
            }
            _ => Rect::from_center_size(point, text_size),
        }
    }

    fn mcs_label_badge_size(text_size: Vec2) -> Vec2 {
        Vec2::new(
            text_size.x + MCS_CIRCULAR_LABEL_PAD_X,
            text_size.y + MCS_CIRCULAR_LABEL_PAD_Y,
        )
    }

    fn mcs_badge_fill(fill: Color32) -> Color32 {
        let mix = |component: u8| -> u8 { (((component as u16) * 18 + 255 * 82) / 100) as u8 };
        Color32::from_rgba_unmultiplied(mix(fill.r()), mix(fill.g()), mix(fill.b()), 236)
    }

    fn segment_midpoint(segment: &FeatureSegmentPosition) -> i64 {
        segment.from + (segment.to.saturating_sub(segment.from) / 2)
    }

    fn segment_candidate_offsets(max_shift: i64, step_bp: i64) -> Vec<i64> {
        let mut offsets = vec![0];
        if max_shift <= 0 {
            return offsets;
        }
        let step = step_bp.max(1);
        let mut shift = step;
        while shift <= max_shift {
            offsets.push(shift);
            offsets.push(-shift);
            shift = shift.saturating_add(step);
        }
        offsets
    }

    fn find_feature_label_placement(
        &self,
        feature: &FeaturePosition,
        text_size: Vec2,
        occupied_label_rects: &[Rect],
    ) -> Option<(Pos2, Align2, Rect)> {
        if self.sequence_length <= 0 || text_size.x <= 0.0 || text_size.y <= 0.0 {
            return None;
        }

        let occupied_size = if feature.is_mcs {
            Self::mcs_label_badge_size(text_size)
        } else {
            text_size
        };
        let label_radius = feature.outer + self.feature_thickness() * 0.35;
        let seq_len = self.sequence_length.max(1) as f32;
        let circumference_px = std::f32::consts::TAU * label_radius.max(1.0);
        let bp_per_px = (self.sequence_length.max(1) as f32) / circumference_px.max(1.0);
        let step_bp = (bp_per_px * 8.0).ceil().max(1.0) as i64;

        let mut segment_refs = feature.segments.iter().collect::<Vec<_>>();
        segment_refs.sort_by(|a, b| {
            let span_a = a.to.saturating_sub(a.from);
            let span_b = b.to.saturating_sub(b.from);
            let mid_a = Self::segment_midpoint(a);
            let mid_b = Self::segment_midpoint(b);
            let feature_mid = feature.from + (feature.to.saturating_sub(feature.from) / 2);
            let dist_a = (mid_a - feature_mid).abs();
            let dist_b = (mid_b - feature_mid).abs();
            span_b.cmp(&span_a).then_with(|| dist_a.cmp(&dist_b))
        });

        for segment in segment_refs {
            let span = segment.to.saturating_sub(segment.from);
            if span <= 0 {
                continue;
            }
            let arc_px = (span as f32 / seq_len) * circumference_px;
            if arc_px < occupied_size.x {
                continue;
            }

            let middle = Self::segment_midpoint(segment);
            let max_shift = span / 2;
            for offset in Self::segment_candidate_offsets(max_shift, step_bp) {
                let candidate_bp = (middle + offset).clamp(segment.from, segment.to);
                let point = self.pos2xy(candidate_bp, label_radius);
                let align = if self.on_right_half(candidate_bp) {
                    Align2::LEFT_CENTER
                } else {
                    Align2::RIGHT_CENTER
                };
                let rect = Self::label_rect_from_anchor(point, align, occupied_size).expand(2.0);
                if occupied_label_rects
                    .iter()
                    .any(|occupied| occupied.intersects(rect))
                {
                    continue;
                }
                return Some((point, align, rect));
            }
        }
        None
    }

    fn draw_intron_arch(
        &self,
        painter: &egui::Painter,
        from: i64,
        to: i64,
        base_radius: f32,
        arch_radius: f32,
        color: Color32,
        stroke_width: f32,
    ) {
        if self.sequence_length <= 0 || to <= from {
            return;
        }
        let stroke = Stroke::new(stroke_width, color);
        let start_base = self.pos2xy(from, base_radius);
        let start_arch = self.pos2xy(from, arch_radius);
        let end_base = self.pos2xy(to, base_radius);
        let end_arch = self.pos2xy(to, arch_radius);
        painter.line_segment([start_base, start_arch], stroke.to_owned());
        painter.line_segment([end_base, end_arch], stroke.to_owned());

        let arch_points = self.generate_arc_bp(arch_radius, from, to);
        if arch_points.len() >= 2 {
            painter.add(Shape::line(arch_points, stroke));
        }
    }

    fn generate_arc_bp(&self, radius: f32, start_bp: i64, end_bp: i64) -> Vec<Pos2> {
        if self.sequence_length <= 0 || end_bp <= start_bp {
            return vec![];
        }
        let span = end_bp - start_bp;
        let mut n = ((span as f32 / self.sequence_length as f32) * 180.0).ceil() as i64;
        n = n.clamp(8, 180);

        let mut points = Vec::with_capacity((n + 1) as usize);
        for i in 0..=n {
            let pos = start_bp as f64 + span as f64 * i as f64 / n as f64;
            points.push(self.position_on_ring(pos, radius));
        }
        points
    }

    /// Draws the main label (name) of the DNA sequence
    fn draw_main_label(&self, painter: &egui::Painter) {
        let font_label = FontId {
            size: 20.0,
            family: FontFamily::Proportional,
        };

        let name = match self
            .dna
            .read()
            .expect("DNA lock poisoned")
            .name()
            .as_ref()
            .map(|s| s.to_owned())
        {
            Some(name) => name,
            None => "<no name>".to_string(),
        };

        painter.text(
            self.center.to_owned(),
            Align2::CENTER_BOTTOM,
            name,
            font_label,
            Color32::BLACK,
        );
    }

    /// Draws restriction enzyme sites on the circular DNA.
    fn draw_restriction_enzyme_sites(&mut self, painter: &egui::Painter) {
        self.restriction_enzyme_sites.clear();
        if !self.display.read().unwrap().show_restriction_enzyme_sites() {
            return;
        }
        let font_tick = FontId {
            size: 9.0,
            family: FontFamily::Proportional,
        };

        let (display_mode, preferred_restriction_enzymes) = self
            .display
            .read()
            .map(|display| {
                (
                    display.restriction_enzyme_display_mode(),
                    display.preferred_restriction_enzymes().to_vec(),
                )
            })
            .unwrap_or((RestrictionEnzymeDisplayMode::default(), vec![]));
        let (all_group_count, visible_groups) = self
            .dna
            .read()
            .map(|dna| {
                let groups = dna.restriction_enzyme_groups();
                let mut visible_groups = groups
                    .iter()
                    .filter_map(|(key, names)| {
                        DnaDisplay::restriction_group_matches_mode(
                            display_mode,
                            &preferred_restriction_enzymes,
                            key,
                            names,
                        )
                        .then(|| (key.clone(), names.clone()))
                    })
                    .collect::<Vec<_>>();
                visible_groups.sort_by(|(left, _), (right, _)| {
                    self.screen_turn_at(left.pos() as f64)
                        .total_cmp(&self.screen_turn_at(right.pos() as f64))
                        .then_with(|| left.cmp(right))
                });
                (groups.len(), visible_groups)
            })
            .unwrap_or_default();
        if visible_groups.is_empty() {
            let message = if all_group_count == 0
                || matches!(display_mode, RestrictionEnzymeDisplayMode::AllInView)
            {
                RestrictionEnzymeDisplayMode::AllInView
                    .empty_state_label()
                    .to_string()
            } else {
                format!(
                    "{} {} total cut sites hidden by the current filter.",
                    display_mode.empty_state_label(),
                    all_group_count
                )
            };
            painter.text(
                Pos2::new(self.center.x, self.center.y + self.radius * 0.78),
                Align2::CENTER_CENTER,
                message,
                FontId {
                    size: 10.0,
                    family: FontFamily::Monospace,
                },
                Color32::DARK_GRAY,
            );
            return;
        }
        let label_bounds = self.area.intersect(painter.clip_rect()).shrink(4.0);
        let tick_radius = self.radius + (self.radius * 0.15).min(10.0);
        let label_offset = tick_radius + 5.0;
        let label_edges = [self.center.x - label_offset, self.center.x + label_offset];
        let mut columns = [Vec::new(), Vec::new()];
        for (restriction_enzyme_key, names) in visible_groups {
            let pos = restriction_enzyme_key.pos() as i64;
            let right_half = self.on_right_half(pos);
            let cuts = restriction_enzyme_key.number_of_cuts();
            let mut font_color = DnaDisplay::restriction_enzyme_group_color(cuts);
            let mut cut_color = DnaDisplay::restriction_enzyme_geometry_color(
                restriction_enzyme_key.cut_geometry(),
            );
            let selected_here = self
                .selected_enzyme
                .as_ref()
                .map(|selected| selected.key == restriction_enzyme_key)
                .unwrap_or(false);
            if selected_here {
                font_color = Color32::BLACK;
                cut_color = Color32::BLACK;
            }

            let p1 = self.pos2xy(pos, self.radius);
            let tick = self.pos2xy(pos, tick_radius);
            painter.line_segment(
                [p1, tick],
                Stroke::new(if selected_here { 2.0 } else { 1.2 }, cut_color),
            );

            let side = usize::from(right_half);
            let width = if right_half {
                label_bounds.right() - label_edges[side]
            } else {
                label_edges[side] - label_bounds.left()
            };
            if width <= 0.0 || label_bounds.height() <= 0.0 {
                continue;
            }
            let layout = |text| painter.layout_no_wrap(text, font_tick.clone(), font_color);
            let names_text = names.join(", ");
            let mut galley = layout(if right_half {
                format!("{pos} {names_text}")
            } else {
                format!("{names_text} {pos}")
            });
            if galley.size().x > width {
                galley = layout(names_text);
            }
            if galley.size().x > width && names.len() > 1 {
                galley = layout(format!("{}+", names[0]));
            }
            if galley.size().x <= width {
                let hovered = self.hover_enzyme.as_ref().is_some_and(|site| {
                    site.key == restriction_enzyme_key
                });
                columns[side].push(CircularRestrictionLabel {
                    key: restriction_enzyme_key,
                    tick,
                    galley,
                    color: font_color,
                    selected: selected_here,
                    hovered,
                });
            }
        }

        for (side, mut labels) in columns.into_iter().enumerate() {
            let row_height = labels.iter()
                .map(|label| label.galley.size().y)
                .fold(0.0, f32::max);
            let step = row_height + 3.0;
            let slots = ((label_bounds.height() + 3.0) / step).floor().max(0.0) as usize;
            if labels.len() > slots {
                labels.sort_by_key(|label| {
                    (!label.selected, !label.hovered, label.key.number_of_cuts())
                });
                labels.truncate(slots);
            }
            labels.sort_by(|left, right| {
                left.tick.y.total_cmp(&right.tick.y).then_with(|| left.key.cmp(&right.key))
            });
            let mut next_slot = 0;
            let label_count = labels.len();
            for (index, label) in labels.into_iter().enumerate() {
                let desired = ((label.tick.y - label_bounds.top() - row_height * 0.5) / step)
                    .round().max(0.0) as usize;
                // Reserve enough slots below for all remaining labels in screen order.
                let slot = desired.clamp(next_slot, slots - (label_count - index));
                next_slot = slot + 1;
                let size = label.galley.size();
                let x = label_edges[side] - if side == 0 { size.x } else { 0.0 };
                let y = label_bounds.top() + slot as f32 * step + (row_height - size.y) * 0.5;
                let area = Rect::from_min_size(Pos2::new(x, y), size);
                let leader_x = label_edges[side] + if side == 0 { 3.0 } else { -3.0 };
                painter.line_segment([label.tick, Pos2::new(leader_x, area.center().y)], *GRAY_1);
                if label.hovered {
                    painter.rect_filled(area, 0.0, Color32::LIGHT_YELLOW);
                }
                painter.galley(area.min, label.galley, label.color);
                let site = RestrictionEnzymePosition::new(area, label.key).with_label_area(area);
                if label.selected {
                    self.selected_enzyme = Some(site.clone());
                }
                self.restriction_enzyme_sites.push(site);
            }
        }
    }

    /// Displays the length of the DNA sequence in base pairs (bp).
    fn draw_bp(&self, painter: &egui::Painter) {
        let font_label = FontId {
            size: 12.0,
            family: FontFamily::Monospace,
        };
        painter.text(
            self.center.to_owned(),
            Align2::CENTER_TOP,
            format!("{} bp", self.sequence_length),
            font_label,
            Color32::BLACK,
        );
    }

    /// Determines if a feature should be drawn, true for all features that are not of kind
    /// "SOURCE"
    fn draw_feature(
        feature: &Feature,
        show_cds_features: bool,
        show_gene_features: bool,
        show_mrna_features: bool,
        show_repeat_features: bool,
        show_contextual_transcript_features: bool,
        show_tfbs: bool,
        tfbs_display_criteria: TfbsDisplayCriteria,
        vcf_display_criteria: &VcfDisplayCriteria,
        hidden_feature_kinds: &BTreeSet<String>,
    ) -> bool {
        if RenderDna::is_source_feature(feature) {
            return false;
        }
        let is_mcs = RenderDna::is_mcs_feature(feature);
        let feature_kind = feature.kind.to_string().to_ascii_uppercase();
        if hidden_feature_kinds.contains(&feature_kind) && !is_mcs {
            return false;
        }
        if !RenderDna::feature_passes_kind_filter(
            feature,
            show_cds_features,
            show_gene_features,
            show_mrna_features,
        ) {
            return false;
        }
        if !show_contextual_transcript_features
            && RenderDna::is_contextual_transcript_feature(feature)
        {
            return false;
        }
        if !show_repeat_features && RenderDna::is_repeat_feature(feature) {
            return false;
        }
        if RenderDna::is_tfbs_feature(feature) {
            if !show_tfbs {
                return false;
            }
            return RenderDna::tfbs_feature_passes_display_filter(feature, tfbs_display_criteria);
        }
        if RenderDna::is_vcf_track_feature(feature) {
            return RenderDna::vcf_feature_passes_display_filter(feature, vcf_display_criteria);
        }
        true
    }

    fn screen_turn_at(&self, bp: f64) -> f64 {
        self.rotation
            .screen_turn(bp / self.sequence_length.max(1) as f64)
    }

    fn on_right_half(&self, bp: i64) -> bool {
        self.screen_turn_at(bp as f64) <= 0.5
    }

    fn position_on_ring(&self, bp: f64, radius: f32) -> Pos2 {
        let angle = (self.screen_turn_at(bp) - 0.25) * std::f64::consts::TAU;
        let (sin, cos) = angle.sin_cos();
        self.center + Vec2::new(cos as f32, sin as f32) * radius
    }

    /// Converts a position to Cartesian coordinates.
    fn pos2xy(&self, pos: i64, radius: f32) -> Pos2 {
        self.position_on_ring(pos as f64, radius)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use gb_io::seq::Location;

    fn make_test_feature(location: Location) -> Feature {
        Feature {
            kind: "mRNA".into(),
            location,
            qualifiers: vec![("label".into(), Some("tp73 isoform".to_string()))],
        }
    }

    fn test_renderer_with_feature(feature: Feature, sequence_len: usize) -> RenderDnaCircular {
        let mut dna = DNAsequence::from_sequence(&"A".repeat(sequence_len)).expect("valid DNA");
        dna.features_mut().push(feature);
        let dna = Arc::new(RwLock::new(dna));
        let display = Arc::new(RwLock::new(DnaDisplay::default()));
        let mut renderer = RenderDnaCircular::new(dna, display);
        renderer.area = Rect::from_min_max(Pos2::new(0.0, 0.0), Pos2::new(1200.0, 900.0));
        renderer.center = renderer.area.center();
        renderer.radius = 220.0;
        renderer.sequence_length = sequence_len as i64;
        renderer
    }

    #[test]
    fn circular_zoom_rebuilds_hit_geometry_at_unchanged_panel_size() {
        let feature = make_test_feature(Location::simple_range(220, 280));
        let mut renderer = test_renderer_with_feature(feature, 1000);
        let ctx = egui::Context::default();
        let area = renderer.area;
        let mut first = ctx.run_ui(egui::RawInput::default(), |ui| renderer.render(ui, area));
        first.textures_delta.clear();
        let before_radius = renderer.radius;
        let lane = &renderer.features[0];
        let old_position = renderer.pos2xy(250, (lane.inner + lane.outer) * 0.5);
        assert_eq!(
            renderer
                .get_clicked_feature(old_position)
                .unwrap()
                .feature_number,
            0
        );

        assert!(renderer.set_zoom_percent(50));
        let mut second = ctx.run_ui(egui::RawInput::default(), |ui| renderer.render(ui, area));
        second.textures_delta.clear();
        assert_eq!(renderer.radius, before_radius * 0.5);
        assert!(renderer.get_clicked_feature(old_position).is_none());
        let lane = &renderer.features[0];
        let new_position = renderer.pos2xy(250, (lane.inner + lane.outer) * 0.5);
        assert_eq!(
            renderer
                .get_clicked_feature(new_position)
                .unwrap()
                .feature_number,
            0
        );
        assert!(!renderer.set_zoom_percent(0));
        assert_eq!(renderer.zoom_percent(), RenderDnaCircular::MIN_ZOOM_PERCENT);
    }

    #[test]
    fn circular_text_link_uses_feature_segments_across_the_origin() {
        let feature = make_test_feature(Location::Join(vec![
            Location::simple_range(900, 1000),
            Location::simple_range(0, 40),
        ]));
        let mut renderer = test_renderer_with_feature(feature, 1000);
        renderer.layout_features();
        let feature = &renderer.features[0];
        for (bp, inside) in [
            (0, true),
            (39, true),
            (40, false),
            (899, false),
            (900, true),
            (999, true),
            (1000, false),
        ] {
            assert_eq!(feature.contains_base(bp, 1000), inside, "base {bp}");
        }
    }

    #[test]
    fn circular_rotation_moves_feature_shapes_and_hits_together_across_the_screen_seam() {
        let feature = make_test_feature(Location::simple_range(220, 280));
        let mut renderer = test_renderer_with_feature(feature, 1000);
        renderer.layout_features();
        let mid_radius = (renderer.features[0].inner + renderer.features[0].outer) * 0.5;
        let original = renderer.center + Vec2::new(mid_radius, 0.0);
        assert_eq!(
            renderer
                .get_clicked_feature(original)
                .unwrap()
                .feature_number,
            0
        );

        assert!(renderer.set_rotation(CircularMapRotation::new(270)));
        assert_eq!(
            renderer.pos2xy(0, renderer.radius),
            renderer.center - Vec2::new(renderer.radius, 0.0)
        );
        let top = renderer.center - Vec2::new(0.0, mid_radius);
        assert!(renderer.get_clicked_feature(original).is_none());
        assert_eq!(renderer.get_clicked_feature(top).unwrap().feature_number, 0);
        for bp in [225, 275] {
            let hit = renderer.pos2xy(bp, mid_radius);
            assert!(renderer.get_clicked_feature(hit).is_some());
        }

        let ctx = egui::Context::default();
        let mut output = ctx.run_ui(egui::RawInput::default(), |ui| {
            renderer.draw_features(ui.painter());
            renderer.draw_circle_section(220, 280, Color32::LIGHT_GRAY, ui.painter());
        });
        output.textures_delta.clear();
        let mut feature_shape = false;
        let mut selection_shape = false;
        for clipped in &output.shapes {
            if let Shape::Path(path) = &clipped.shape {
                if path.closed && path.fill == Color32::TRANSPARENT {
                    feature_shape = true;
                    assert!(path.points.iter().all(|p| p.y < renderer.center.y));
                } else if path.fill == Color32::LIGHT_GRAY {
                    selection_shape = true;
                    assert_eq!(path.points[0], renderer.center);
                    assert!(path.points[1..].iter().all(|p| p.y < renderer.center.y));
                }
            }
        }
        assert!(feature_shape && selection_shape);
        assert!(renderer.set_rotation(CircularMapRotation::default()));
        assert!(renderer.get_clicked_feature(top).is_none());
        assert!(renderer.get_clicked_feature(original).is_some());
    }

    #[test]
    fn circular_rotation_keeps_gibson_band_hover_bound_to_its_fragment() {
        use crate::render_dna::GibsonOriginBand;

        let mut renderer =
            test_renderer_with_feature(make_test_feature(Location::simple_range(0, 1)), 1000);
        let bands = [
            GibsonOriginBand {
                start: 5,
                end: 15,
                color: Color32::GREEN,
            },
            GibsonOriginBand {
                start: 255,
                end: 265,
                color: Color32::RED,
            },
        ];
        let pointer = renderer.pos2xy(260, renderer.radius + 5.0);
        let ctx = egui::Context::default();
        let mut output = ctx.run_ui(egui::RawInput::default(), |ui| {
            assert_eq!(
                renderer.paint_gibson_origin_bands(ui.painter(), Some(pointer), &bands),
                Some(1)
            );
            assert!(renderer.set_rotation(CircularMapRotation::new(90)));
            assert_eq!(
                renderer.paint_gibson_origin_bands(ui.painter(), Some(pointer), &bands),
                Some(0)
            );
        });
        output.textures_delta.clear();
    }

    #[test]
    fn circular_restriction_labels_fit_disjoint_columns_under_density_and_rotation() {
        let mut renderer = test_renderer_with_feature(make_test_feature(Location::simple_range(0, 1)), 1200);
        let mut dna = DNAsequence::from_sequence(&"GAATTCCCCC".repeat(120)).unwrap();
        dna.set_circular(true);
        *dna.restriction_enzymes_mut() =
            crate::enzymes::Enzymes::default().restriction_enzymes_by_name(&["EcoRI"]);
        dna.update_computed_features();
        let count = dna.restriction_enzyme_groups().len();
        *renderer.dna.write().unwrap() = dna;
        {
            let mut display = renderer.display.write().unwrap();
            display.set_show_restriction_enzyme_sites(true);
            display.set_restriction_enzyme_display_mode(RestrictionEnzymeDisplayMode::AllInView);
        }
        let context = egui::Context::default();
        let mut output = context.run_ui(egui::RawInput::default(), |ui| {
            for size in [Vec2::new(380.0, 250.0), Vec2::new(310.0, 600.0)] {
                let area = Rect::from_min_size(Pos2::new(140.0, 100.0), size);
                for angle in [0, 137] {
                    renderer.set_rotation(CircularMapRotation::new(angle));
                    renderer.render(ui, area);
                    let sites = &renderer.restriction_enzyme_sites;
                    assert!(sites.len() > 2 && sites.len() < count);
                    assert!(sites.iter().any(|site| site.area.right() < area.center().x));
                    assert!(sites.iter().any(|site| site.area.left() > area.center().x));
                    for (index, site) in sites.iter().enumerate() {
                        assert!(area.contains_rect(site.area));
                        assert_eq!(renderer.restriction_label_at(site.area.center()), Some(site.key.clone()));
                        assert!(!sites[..index].iter().any(|other| other.area.intersects(site.area)));
                    }
                }
            }
        });
        output.textures_delta.clear();
    }

    #[test]
    fn circular_rotation_rebuilds_restriction_label_hit_rects_without_losing_selection() {
        let mut renderer =
            test_renderer_with_feature(make_test_feature(Location::simple_range(10, 20)), 1000);
        let mut dna =
            DNAsequence::from_sequence(&format!("{}GAATTC{}", "C".repeat(249), "C".repeat(745)))
                .unwrap();
        dna.set_circular(true);
        *dna.restriction_enzymes_mut() =
            crate::enzymes::Enzymes::default().restriction_enzymes_by_name(&["EcoRI"]);
        dna.update_computed_features();
        *renderer.dna.write().unwrap() = dna;
        {
            let mut display = renderer.display.write().unwrap();
            display.set_show_restriction_enzyme_sites(true);
            display.set_restriction_enzyme_display_mode(RestrictionEnzymeDisplayMode::AllInView);
        }
        let ctx = egui::Context::default();
        let mut output = ctx.run_ui(egui::RawInput::default(), |ui| {
            renderer.draw_restriction_enzyme_sites(ui.painter());
            assert_eq!(renderer.restriction_enzyme_sites.len(), 1);
            let old = renderer.restriction_enzyme_sites[0].clone();
            assert!(old.area.center().x > renderer.center.x);
            assert_eq!(
                renderer.restriction_label_at(old.area.center()),
                Some(old.key.clone())
            );
            renderer.select_restriction_enzyme(Some(old.clone()));

            assert!(renderer.set_rotation(CircularMapRotation::new(180)));
            renderer.draw_restriction_enzyme_sites(ui.painter());
            let rotated = &renderer.restriction_enzyme_sites[0];
            assert!(rotated.area.center().x < renderer.center.x);
            assert_eq!(renderer.restriction_label_at(old.area.center()), None);
            assert_eq!(
                renderer.restriction_label_at(rotated.area.center()),
                Some(old.key)
            );
            assert_eq!(
                renderer.selected_restriction_enzyme().as_ref(),
                Some(rotated)
            );
        });
        output.textures_delta.clear();
    }

    #[test]
    fn circular_features_preserve_zero_based_half_open_terminal_bounds() {
        for (start, end) in [(0, 1), (999, 1000), (0, 1000), (900, 1000)] {
            let feature = make_test_feature(Location::simple_range(start, end));
            let mut renderer = test_renderer_with_feature(feature, 1000);
            renderer.layout_features();
            let feature = &renderer.features[0];
            assert_eq!((feature.from, feature.to), (start, end));
            assert_eq!(
                (feature.segments[0].from, feature.segments[0].to),
                (start, end)
            );
            assert_eq!(
                renderer.normalized_feature_range(feature.from, feature.to),
                Some((start, end))
            );
        }
        assert_eq!(
            RenderDnaCircular::feature_hover_text("feature", 0, 1),
            "feature: 1-1 bp"
        );
        assert_eq!(
            RenderDnaCircular::feature_hover_text("feature", 999, 1000),
            "feature: 1000-1000 bp"
        );
    }

    #[test]
    fn circular_orf_arc_crosses_origin_instead_of_drawing_the_complement() {
        let renderer =
            test_renderer_with_feature(make_test_feature(Location::simple_range(0, 1)), 1000);
        for reverse in [false, true] {
            let context = egui::Context::default();
            let mut output = context.run_ui(egui::RawInput::default(), |ui| {
                renderer.draw_pointed_arc(
                    990,
                    1010,
                    renderer.radius,
                    reverse,
                    Stroke::new(1.0, Color32::RED),
                    ui.painter(),
                );
            });
            let lines: Vec<_> = output
                .shapes
                .iter()
                .filter_map(|shape| match &shape.shape {
                    Shape::LineSegment { points, .. } => Some(points),
                    _ => None,
                })
                .collect();
            assert!(lines.len() >= 4);
            assert!(
                lines
                    .iter()
                    .flat_map(|points| points.iter())
                    .all(|p| p.y < renderer.center.y - 200.0)
            );
            output.textures_delta.clear();
        }
    }

    #[test]
    fn multipart_join_builds_segments_and_arches() {
        let feature = make_test_feature(Location::Join(vec![
            Location::simple_range(100, 150),
            Location::simple_range(210, 250),
            Location::simple_range(300, 340),
        ]));
        let mut renderer = test_renderer_with_feature(feature, 1000);
        renderer.layout_features();
        assert_eq!(renderer.features.len(), 1);
        let fp = &renderer.features[0];
        assert_eq!(fp.segments.len(), 3);
        assert_eq!(fp.intron_arches.len(), 2);
        assert_eq!(fp.intron_arches[0], (150, 210));
    }

    #[test]
    fn layout_features_handles_complement_join_without_dropping_feature() {
        let feature = make_test_feature(Location::Complement(Box::new(Location::Join(vec![
            Location::simple_range(920, 980),
            Location::simple_range(20, 70),
            Location::simple_range(130, 170),
        ]))));
        let mut renderer = test_renderer_with_feature(feature, 1000);
        renderer.layout_features();
        assert_eq!(renderer.features.len(), 1);
        let fp = &renderer.features[0];
        assert_eq!(fp.segments.len(), 3);
        assert_eq!(fp.intron_arches.len(), 2);
        assert!(fp.outer > fp.inner);
    }

    #[test]
    fn feature_label_offsets_start_at_center_then_expand() {
        let offsets = RenderDnaCircular::segment_candidate_offsets(10, 3);
        assert_eq!(offsets.first().copied(), Some(0));
        assert_eq!(offsets.get(1).copied(), Some(3));
        assert_eq!(offsets.get(2).copied(), Some(-3));
    }

    #[test]
    fn mcs_label_badge_size_adds_padding() {
        let text_size = Vec2::new(52.0, 11.0);
        let badge_size = RenderDnaCircular::mcs_label_badge_size(text_size);
        assert!(badge_size.x > text_size.x);
        assert!(badge_size.y > text_size.y);
    }

    #[test]
    fn circular_gc_ring_preserves_colors_and_closes_at_each_bin_boundary() {
        let mut renderer = test_renderer_with_feature(make_test_feature(Location::simple_range(0, 1)), 125);
        renderer.set_rotation(CircularMapRotation::new(137));
        let sequence = format!("{}{}", "G".repeat(100), "A".repeat(25));
        for bin_size in [125, 100] {
            renderer.gc_cache = GcContents::new_from_sequence_with_bin_size(sequence.as_bytes(), bin_size);
            let mesh = renderer.gc_ring_mesh(2.0);
            assert!(mesh.is_valid());
            let samples: Vec<_> = mesh.vertices.chunks_exact(4).collect();
            assert!(samples.len() > 30, "a full or partial bin must be a smooth arc");
            let first = samples[0];
            let last = samples.last().unwrap();
            for (start, end) in first.iter().zip(*last) {
                assert_eq!(start.pos, end.pos, "the ring must close at the origin");
            }
            for sample in &samples {
                assert_eq!(sample[0].color, Color32::TRANSPARENT);
                assert_eq!(sample[3].color, Color32::TRANSPARENT);
            }
            if bin_size == 100 {
                let boundary = samples.windows(2)
                    .find(|pair| pair[0][1].color != pair[1][1].color)
                    .expect("color change at the short final bin");
                assert_eq!(boundary[0][1].color, Color32::from_rgb(0, 255, 0));
                assert_eq!(boundary[1][1].color, Color32::from_rgb(255, 0, 0));
                for (left, right) in boundary[0].iter().zip(boundary[1]) {
                    assert_eq!(left.pos, right.pos, "bins must meet without a seam");
                }
            }
        }
    }

    #[test]
    fn custom_gc_bins_are_cached_between_circular_render_passes() {
        let feature = make_test_feature(Location::simple_range(10, 30));
        let mut renderer = test_renderer_with_feature(feature, 240);
        {
            let mut display = renderer.display.write().expect("display");
            display.set_show_gc_contents(true);
            display.set_gc_content_bin_size_bp(17);
        }
        let ctx = egui::Context::default();
        for _ in 0..2 {
            ctx.begin_pass(egui::RawInput::default());
            crate::egui_compat::show_central_panel_for_test_context(
                &ctx,
                egui::CentralPanel::default(),
                |ui| renderer.draw_gc_contents(ui.painter()),
            );
            crate::egui_compat::discard_test_pass_output(&ctx);
        }
        assert_eq!(renderer.gc_cache_misses, 1);
        assert!(renderer.gc_cache_hits >= 1);
    }

    #[test]
    fn find_feature_label_placement_avoids_occupied_center_rect() {
        let feature = make_test_feature(Location::simple_range(100, 260));
        let mut renderer = test_renderer_with_feature(feature, 1000);
        renderer.layout_features();
        assert_eq!(renderer.features.len(), 1);
        let fp = renderer.features[0].to_owned();
        let text_size = Vec2::new(58.0, 12.0);
        let middle = fp.segments[0].from + (fp.segments[0].to - fp.segments[0].from) / 2;
        let label_radius = fp.outer + renderer.feature_thickness() * 0.35;
        let center_point = renderer.pos2xy(middle, label_radius);
        let center_align =
            if middle.rem_euclid(renderer.sequence_length.max(1)) > renderer.sequence_length / 2 {
                Align2::RIGHT_CENTER
            } else {
                Align2::LEFT_CENTER
            };
        let occupied_center =
            RenderDnaCircular::label_rect_from_anchor(center_point, center_align, text_size)
                .expand(2.0);
        let placement = renderer
            .find_feature_label_placement(&fp, text_size, &[occupied_center])
            .expect("placement should shift away from occupied center");
        let placed_rect = placement.2;
        assert!(!placed_rect.intersects(occupied_center));
    }
}
