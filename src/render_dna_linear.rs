//! Linear-map DNA renderer implementation.
//!
//! This module implements the concrete renderer for linear (non-circular) DNA sequences.
//! It handles all aspects of visualizing linear sequences: base-letter rendering,
//! feature lanes, restriction enzyme sites, GC content tracks, ORFs, regulatory
//! element overlays, and construct reasoning evidence overlays.
//!
//! ## Core Responsibilities
//!
//! - **Base-letter Rendering**: Draws individual DNA bases using the adaptive routing
//!   logic from `linear_base_routing`. Supports standard, helical, and condensed modes.
//!
//! - **Feature Lanes**: Renders annotation features (genes, CDS, exons, promoters,
//!   etc.) as horizontal lanes with appropriate colors, labels, and geometries.
//!   Feature visibility is controlled by `DnaDisplay` configuration.
//!
//! - **Restriction Enzyme Sites**: Displays restriction enzyme cut sites as vertical
//!   ticks or labeled markers. Sites can be selected, hovered, and queried.
//!
//! - **Analysis Overlays**: Renders GC content tracks, open reading frames,
//!   methylation sites, and other analysis-derived visualizations.
//!
//! - **Construct Reasoning Overlays**: Visualizes construct-reasoning evidence
//!   (e.g., similarity regions, assembly anchors) as semi-transparent spans over
//!   the sequence.
//!
//! - **Regulatory Element Tracks**: Displays regulatory features (enhancers,
//!   silencers, promoters) with distinct styling from coding features.
//!
//! - **Interactive Selection**: Manages feature and position selection states,
//!   hover detection, and visual feedback for user interactions.
//!
//! - **Coordinate System**: Maintains viewport coordinate mapping between sequence
//!   positions and screen pixels, enabling precise hit-testing and rendering.
//!
//! ## Design Principles
//!
//! - **Density-Adaptive**: Automatically adjusts detail level based on zoom. At high
//!   zoom levels, individual bases are visible; at low zoom, features collapse to
//!   summary representations.
//!
//! - **Layered Rendering**: Features are drawn in specific layers to ensure proper
//!   occlusion: construct reasoning overlays at bottom, then regulatory elements,
//!   then coding features, then restriction sites, then base letters at top.
//!
//! - **Consistent Metrics**: All vertical dimensions use a consistent set of constants
//!   (`FEATURE_HEIGHT`, `FEATURE_GAP`, `BASELINE_MARGIN`, etc.) defined at the module
//!   level for easy tuning and consistency.
//!
//! - **Performance Optimization**: Uses incremental rendering and visible-region
//!   culling. Only features within or near the viewport are processed for rendering.
//!
//! - **Thread Safety**: Internal state is protected by `RwLock`; the module expects
//!   to be wrapped in `Arc<RwLock<RenderDnaLinear>>` by callers.
//!
//! ## Invariants
//!
//! - The renderer always reflects the current `DNAsequence` and `DnaDisplay` state
//! - Feature coordinates are mapped from sequence positions to screen positions
//!   using the current viewport and zoom level
//! - Selection and hover states are always consistent with the current mouse position
//! - Base-letter rendering mode is recomputed whenever viewport or sequence changes
//!
//! ## Failure Modes
//!
//! - Zero-length sequences render as empty (no panic)
//! - Extremely large sequences use culling to avoid performance issues
//! - Invalid viewport dimensions (zero width/height) skip rendering gracefully
//! - Panics during rendering are caught by the caller (`RenderDna::render`)
//!
//! ## Relationship to Other Modules
//!
//! - **`linear_base_routing`**: Provides the adaptive base-letter mode selection
//! - **`dna_display`**: Provides display configuration and visibility settings
//! - **`render_dna`**: The parent facade that holds and manages this renderer
//! - **`gc_contents`**: Provides GC content calculations for the GC track
//! - **`open_reading_frame`**: Provides ORF detection for ORF track rendering
//!
//! ## Constants Reference
//!
//! The module defines numerous `const` values for sizing and spacing:
//! - `BASELINE_*` constants control the central sequence baseline layout
//! - `FEATURE_*` constants control feature lane dimensions
//! - `*_MAX_BP_PER_PX` constants control when detail features are visible
//! - `REGULATORY_*` constants control regulatory track dimensions

use crate::{
    dna_display::{
        ConstructReasoningOverlay, ConstructReasoningOverlaySpan, DnaDisplay, Selection,
        TfbsDisplayCriteria, VcfDisplayCriteria,
    },
    dna_sequence::DNAsequence,
    engine::{
        ConstructRole, EvidenceClass, LinearSequenceLetterLayoutMode, RestrictionEnzymeDisplayMode,
    },
    exon_frame::ExonLengthFrameCue,
    feature_location::{collect_location_ranges_usize, feature_is_reverse},
    gc_contents::{DEFAULT_SECTION_SIZE_BP, GcContents},
    iupac_code::IupacCode,
    linear_base_routing::{
        AUTO_HELICAL_MAX_DENSITY, AUTO_STANDARD_MAX_DENSITY,
        LinearBaseRenderMode as RoutingBaseRenderMode, LinearBaseRoutingDecision,
        LinearBaseRoutingInput, decide_linear_base_routing, mode_setting_label,
    },
    open_reading_frame::OpenReadingFrame,
    render_dna::RenderDna,
    render_dna::kozak::{KozakStartCache, MARKER_COLOR},
    render_dna::{HoveredExonFrameCue, RestrictionEnzymePosition},
    restriction_enzyme::RestrictionEnzymeKey,
};
use eframe::egui::{
    self, Align2, Color32, FontFamily, FontId, PointerState, Pos2, Rect, Stroke, StrokeKind, Vec2,
};
use gb_io::seq::Feature;
use std::collections::BTreeSet;
use std::sync::{Arc, RwLock};

const BASELINE_STROKE: f32 = 2.0;
const FEATURE_HEIGHT: f32 = 12.0;
const FEATURE_GAP: f32 = 14.0;
const BASELINE_MARGIN: f32 = 24.0;
const MIN_FEATURE_HEIGHT: f32 = 6.0;
const MIN_FEATURE_GAP: f32 = 4.0;
const MIN_BASELINE_MARGIN: f32 = 8.0;
const BASELINE_TOP_PADDING: f32 = 26.0;
const BASELINE_BOTTOM_PADDING: f32 = 24.0;
const BASELINE_VISIBILITY_MARGIN: f32 = 10.0;
const BASELINE_SIDE_MIN_EXTENT: f32 = 20.0;
const LABEL_ROW_HEIGHT: f32 = 12.0;
const LABEL_CHAR_WIDTH: f32 = 6.5;
const ORF_HEIGHT: f32 = 6.0;
const GC_STRIP_HEIGHT: f32 = 6.0;
const METHYLATION_TICK: f32 = 10.0;
const RE_LABEL_BASE_OFFSET: f32 = 76.0;
const RE_SITE_MAX_BP_PER_PX: f32 = 200.0;
const RE_LABEL_MAX_BP_PER_PX: f32 = 30.0;
const FEATURE_LABEL_MAX_BP_PER_PX: f32 = 120.0;
const METHYLATION_MAX_BP_PER_PX: f32 = 40.0;
const ORF_MAX_BP_PER_PX: f32 = 18.0;
const SEQUENCE_BASE_TEXT_MIN_FONT_SIZE: f32 = 8.0;
const SEQUENCE_BASE_TEXT_MAX_FONT_SIZE: f32 = 14.0;
const REGULATORY_BASELINE_MARGIN: f32 = 5.0;
const REGULATORY_FEATURE_GAP: f32 = 6.0;
const REGULATORY_FEATURE_HEIGHT: f32 = 6.0;
const REGULATORY_GROUP_GAP: f32 = 5.0;
const MIN_REGULATORY_BASELINE_MARGIN: f32 = 2.0;
const MIN_REGULATORY_FEATURE_GAP: f32 = 3.0;
const MIN_REGULATORY_FEATURE_HEIGHT: f32 = 4.0;
const FEATURE_LANE_PADDING: f32 = 5.0;
const REGULATORY_LANE_PADDING: f32 = 2.0;
const HELICAL_MIN_COLUMN_RATIO: f32 = 0.5;
const HELICAL_MIN_INTRA_COLUMN_SPREAD: f32 = 0.35;
const HELICAL_MAX_Y_PHASE_SCALE: f32 = 0.8;
const HELICAL_MIN_Y_PHASE_SCALE: f32 = 0.35;
const HELICAL_MIN_VISUAL_PROGRESS: f32 = 0.35;
const HELICAL_TWO_ROW_BLEND_START: f32 = 0.72;
const HELICAL_MIN_ARC_DX_RATIO: f32 = 0.15;
const CONDENSED_HELICAL_ROW_SPACING_SCALE: f32 = 1.05;
const CONDENSED_HELICAL_ROW_COUNT: usize = 10;
const CONDENSED_HELICAL_SINGLE_ROW_MIN_STEP: f32 = 12.0;
const CONDENSED_HELICAL_STRAND_GAP: f32 = 6.0;
const SEQUENCE_BASE_FEATURE_CLEARANCE_PADDING: f32 = 8.0;
#[cfg(test)]
const CONDENSED_FEATURE_CLEARANCE_PADDING: f32 = SEQUENCE_BASE_FEATURE_CLEARANCE_PADDING;
const FEATURE_INLINE_LABEL_FONT_SIZE: f32 = 10.0;
const FEATURE_EXTERNAL_LABEL_FONT_SIZE: f32 = 11.0;
const FEATURE_EXTERNAL_LABEL_HEIGHT: f32 = 16.0;
const MCS_INLINE_LABEL_FONT_SIZE: f32 = 11.0;
const MCS_EXTERNAL_LABEL_EXTRA_FONT_SIZE: f32 = 1.0;
const MCS_INLINE_BADGE_PAD_X: f32 = 10.0;
const MCS_INLINE_BADGE_PAD_Y: f32 = 3.0;
const VARIATION_MIN_WIDTH_PX: f32 = 7.0;
const VARIATION_MARKER_STROKE_WIDTH: f32 = 2.0;
const VARIATION_MARKER_OVERSHOOT_PX: f32 = 5.0;
const JUNCTION_ARRAY_PROBE_ARM_BP: usize = 25;
const CONSTRUCT_REASONING_TRACK_HEIGHT: f32 = 6.0;
const CONSTRUCT_REASONING_TRACK_MARGIN: f32 = 14.0;
const CONSTRUCT_REASONING_TRACK_GAP: f32 = 10.0;
const CONSTRUCT_REASONING_LABEL_FONT_SIZE: f32 = 8.5;
const CONSTRUCT_REASONING_LABEL_MAX_BP_PER_PX: f32 = 20.0;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
struct LinearViewport {
    start: usize,
    end: usize,
    span: usize,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
struct LinearDetailLevel {
    show_feature_labels: bool,
    show_restriction_sites: bool,
    show_restriction_labels: bool,
    show_methylation_sites: bool,
    show_open_reading_frames: bool,
}

#[derive(Debug, Clone, Copy)]
struct IntronConnectorSeed {
    start_bp: usize,
    end_bp: usize,
    visible_x1: f32,
    visible_x2: f32,
}

#[derive(Debug, Clone, Copy)]
struct IntronConnectorPosition {
    points: [Pos2; 3],
    point_count: usize,
}

impl IntronConnectorPosition {
    fn line(start: Pos2, end: Pos2) -> Self {
        Self {
            points: [start, end, end],
            point_count: 2,
        }
    }

    fn wedge(start: Pos2, apex: Pos2, end: Pos2) -> Self {
        Self {
            points: [start, apex, end],
            point_count: 3,
        }
    }

    fn points(&self) -> &[Pos2] {
        &self.points[..self.point_count]
    }
}

#[derive(Debug, Clone)]
struct FeaturePosition {
    feature_number: usize,
    from: usize,
    to: usize,
    label: String,
    kind_upper: String,
    color: Color32,
    is_regulatory: bool,
    is_array_track: bool,
    is_junction_array_probe: bool,
    array_stroke: Option<Stroke>,
    is_mcs: bool,
    is_variation: bool,
    is_pointy: bool,
    is_reverse: bool,
    rect: Rect,
    exon_rects: Vec<Rect>,
    exon_ranges: Vec<(usize, usize)>,
    exon_length_mod3_cues: Vec<Option<u8>>,
    intron_connectors: Vec<IntronConnectorPosition>,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
struct FeatureIntervalIndexEntry {
    start: usize,
    end: usize,
    feature_idx: usize,
}

#[derive(Debug, Clone)]
struct FeatureIntervalIndexNode {
    center: usize,
    overlaps_by_start: Vec<FeatureIntervalIndexEntry>,
    overlaps_by_end_desc: Vec<FeatureIntervalIndexEntry>,
    left: Option<Box<FeatureIntervalIndexNode>>,
    right: Option<Box<FeatureIntervalIndexNode>>,
}

#[derive(Debug, Clone, Default)]
struct FeatureIntervalIndex {
    generation: Option<u64>,
    root: Option<Box<FeatureIntervalIndexNode>>,
}

impl FeatureIntervalIndex {
    fn rebuild(&mut self, generation: u64, mut entries: Vec<FeatureIntervalIndexEntry>) {
        entries.sort_unstable_by(|left, right| {
            left.start
                .cmp(&right.start)
                .then(left.end.cmp(&right.end))
                .then(left.feature_idx.cmp(&right.feature_idx))
        });
        self.root = Self::build_node(entries);
        self.generation = Some(generation);
    }

    fn build_node(
        entries: Vec<FeatureIntervalIndexEntry>,
    ) -> Option<Box<FeatureIntervalIndexNode>> {
        if entries.is_empty() {
            return None;
        }
        let mut midpoints = entries
            .iter()
            .map(|entry| entry.start.saturating_add(entry.end) / 2)
            .collect::<Vec<_>>();
        midpoints.sort_unstable();
        let center = midpoints[midpoints.len() / 2];
        let mut left = Vec::new();
        let mut right = Vec::new();
        let mut overlaps = Vec::new();
        for entry in entries {
            if entry.end <= center {
                left.push(entry);
            } else if entry.start > center {
                right.push(entry);
            } else {
                overlaps.push(entry);
            }
        }
        let mut overlaps_by_start = overlaps.clone();
        overlaps_by_start.sort_unstable_by(|left, right| {
            left.start
                .cmp(&right.start)
                .then(left.end.cmp(&right.end))
                .then(left.feature_idx.cmp(&right.feature_idx))
        });
        let mut overlaps_by_end_desc = overlaps;
        overlaps_by_end_desc.sort_unstable_by(|left, right| {
            right
                .end
                .cmp(&left.end)
                .then(left.start.cmp(&right.start))
                .then(left.feature_idx.cmp(&right.feature_idx))
        });
        Some(Box::new(FeatureIntervalIndexNode {
            center,
            overlaps_by_start,
            overlaps_by_end_desc,
            left: Self::build_node(left),
            right: Self::build_node(right),
        }))
    }

    fn query(&self, start: usize, end: usize) -> Vec<usize> {
        if end <= start {
            return Vec::new();
        }
        let mut out = Vec::new();
        if let Some(root) = &self.root {
            root.query(start, end, &mut out);
        }
        out.sort_unstable();
        out.dedup();
        out
    }
}

impl FeatureIntervalIndexNode {
    fn query(&self, start: usize, end: usize, out: &mut Vec<usize>) {
        if end <= self.center {
            for entry in &self.overlaps_by_start {
                if entry.start >= end {
                    break;
                }
                if entry.end > start {
                    out.push(entry.feature_idx);
                }
            }
            if let Some(left) = &self.left {
                left.query(start, end, out);
            }
        } else if start > self.center {
            for entry in &self.overlaps_by_end_desc {
                if entry.end <= start {
                    break;
                }
                if entry.start < end {
                    out.push(entry.feature_idx);
                }
            }
            if let Some(right) = &self.right {
                right.query(start, end, out);
            }
        } else {
            out.extend(self.overlaps_by_start.iter().map(|entry| entry.feature_idx));
            if let Some(left) = &self.left {
                left.query(start, end, out);
            }
            if let Some(right) = &self.right {
                right.query(start, end, out);
            }
        }
    }
}

#[derive(Debug, Clone)]
struct RestrictionGroupIndexEntry {
    pos: usize,
    key: RestrictionEnzymeKey,
    names: Vec<String>,
}

#[derive(Debug, Clone, PartialEq)]
struct ConstructReasoningOverlayPresentationCacheKey {
    viewport: LinearViewport,
    area: Rect,
    baseline_y_bits: u32,
    sequence_length: usize,
    display_revision: u64,
    overlay_graph_id: Option<String>,
    overlay_evidence_count: usize,
}

impl ConstructReasoningOverlayPresentationCacheKey {
    fn matches(
        &self,
        viewport: LinearViewport,
        area: Rect,
        baseline_y: f32,
        sequence_length: usize,
        display_revision: u64,
        overlay_graph_id: Option<&str>,
        overlay_evidence_count: usize,
    ) -> bool {
        self.viewport == viewport
            && self.area == area
            && self.baseline_y_bits == baseline_y.to_bits()
            && self.sequence_length == sequence_length
            && self.display_revision == display_revision
            && self.overlay_graph_id.as_deref() == overlay_graph_id
            && self.overlay_evidence_count == overlay_evidence_count
    }
}

#[derive(Debug, Clone, PartialEq)]
struct RestrictionSitePresentationCacheKey {
    viewport: LinearViewport,
    area: Rect,
    baseline_y_bits: u32,
    detail: LinearDetailLevel,
    restriction_generation: u64,
    sequence_length: usize,
    display_revision: u64,
}

#[derive(Debug, Clone)]
struct RestrictionSiteLabelPresentation {
    rect: Rect,
    galley: Arc<egui::Galley>,
}

#[derive(Debug, Clone)]
struct RestrictionSitePresentation {
    top_x: f32,
    bottom_x: f32,
    y: f32,
    group_color: Color32,
    cut_color: Color32,
    label: Option<RestrictionSiteLabelPresentation>,
}

impl FeaturePosition {
    fn contains(&self, pos: Pos2) -> bool {
        self.exon_rects.iter().any(|rect| rect.contains(pos))
    }

    fn contains_base(&self, bp: usize) -> bool {
        self.exon_ranges
            .iter()
            .any(|&(from, to)| from <= bp && bp < to)
    }

    fn exon_frame_cue_at(&self, pos: Pos2) -> Option<HoveredExonFrameCue> {
        for (idx, (rect, cue)) in self
            .exon_rects
            .iter()
            .zip(self.exon_length_mod3_cues.iter())
            .enumerate()
        {
            if !rect.contains(pos) {
                continue;
            }
            let length_mod3 = (*cue)? as usize;
            return Some(HoveredExonFrameCue {
                exon_number: idx + 1,
                length_mod3: length_mod3 as u8,
                skip_frame_hint: ExonLengthFrameCue::from_length(length_mod3).skip_frame_hint(true),
            });
        }
        None
    }
}

#[derive(Debug, Clone)]
struct ConstructReasoningOverlayPosition {
    evidence_id: String,
    rect: Rect,
    fill: Color32,
    base_stroke: Stroke,
    label: String,
    start_0based: usize,
    end_0based_exclusive: usize,
}

#[derive(Debug, Clone, Copy)]
struct SideLaneStyle {
    margin: f32,
    gap: f32,
    height: f32,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum SequenceBaseRenderMode {
    Off,
    StandardLinear,
    ContinuousHelical,
    Condensed10Row,
}

#[derive(Debug, Clone)]
struct SequenceBaseRenderStatus {
    active_mode: SequenceBaseRenderMode,
    mode_setting: LinearSequenceLetterLayoutMode,
    sequence_bases_enabled: bool,
    helical_enabled: bool,
    helical_parallel_strands: bool,
    reverse_strand_opacity: f32,
    hide_backbone_when_letters_visible: bool,
    routing: LinearBaseRoutingDecision,
}

impl SequenceBaseRenderStatus {
    fn bases_visible(&self) -> bool {
        self.active_mode != SequenceBaseRenderMode::Off
    }

    fn active_mode_label(&self) -> &'static str {
        match self.active_mode {
            SequenceBaseRenderMode::Off => "OFF",
            SequenceBaseRenderMode::StandardLinear => "STANDARD",
            SequenceBaseRenderMode::ContinuousHelical => "HELICAL",
            SequenceBaseRenderMode::Condensed10Row => "CONDENSED-10",
        }
    }

    fn mode_setting_label(&self) -> &'static str {
        mode_setting_label(self.mode_setting)
    }

    fn route_policy_label(&self) -> &'static str {
        self.routing.route_policy.label()
    }

    fn decision_reason_text(&self) -> &str {
        &self.routing.decision_reason
    }

    fn density_ratio(&self) -> f32 {
        self.routing.density_ratio
    }

    fn columns_fit(&self) -> f32 {
        self.routing.columns_fit
    }

    fn glyph_width_px(&self) -> f32 {
        self.routing.glyph_width_px
    }

    fn helical_projection_progress_from_density(&self) -> f32 {
        if self.active_mode != SequenceBaseRenderMode::ContinuousHelical {
            return 0.0;
        }
        ((self.routing.density_ratio - AUTO_STANDARD_MAX_DENSITY)
            / (AUTO_HELICAL_MAX_DENSITY - AUTO_STANDARD_MAX_DENSITY))
            .clamp(0.0, 1.0)
    }
}

#[derive(Debug, Clone)]
pub struct RenderDnaLinear {
    dna: Arc<RwLock<DNAsequence>>,
    display: Arc<RwLock<DnaDisplay>>,
    sequence_length: usize,
    area: Rect,
    baseline_y: f32,
    features: Vec<FeaturePosition>,
    feature_interval_index: FeatureIntervalIndex,
    kozak_starts: KozakStartCache,
    restriction_enzyme_sites: Vec<RestrictionEnzymePosition>,
    restriction_group_index: Vec<RestrictionGroupIndexEntry>,
    restriction_group_index_generation: Option<u64>,
    restriction_site_presentations: Vec<RestrictionSitePresentation>,
    restriction_site_presentation_message: Option<String>,
    restriction_site_presentation_cache_key: Option<RestrictionSitePresentationCacheKey>,
    restriction_site_presentation_cache_hits: u64,
    restriction_site_presentation_cache_misses: u64,
    selected_feature_number: Option<usize>,
    selected_enzyme: Option<RestrictionEnzymePosition>,
    selected_reasoning_evidence_id: Option<String>,
    hovered_feature_number: Option<usize>,
    hovered_exon_frame_cue: Option<HoveredExonFrameCue>,
    hover_enzyme: Option<RestrictionEnzymePosition>,
    hovered_reasoning_evidence_id: Option<String>,
    external_labeled_feature_numbers: BTreeSet<usize>,
    cached_construct_reasoning_overlay_positions: Vec<ConstructReasoningOverlayPosition>,
    construct_reasoning_overlay_presentation_cache_key:
        Option<ConstructReasoningOverlayPresentationCacheKey>,
    construct_reasoning_overlay_presentation_cache_hits: u64,
    construct_reasoning_overlay_presentation_cache_misses: u64,
    last_hover_probe_pos: Option<Pos2>,
    last_hover_probe_viewport: Option<LinearViewport>,
    gc_cache_key: Option<(u64, usize, usize)>,
    gc_cache: GcContents,
    gc_cache_hits: u64,
    gc_cache_misses: u64,
    layout_builds: u64,
    interval_index_builds: u64,
}

impl RenderDnaLinear {
    fn render_mode_from_routing(
        mode: crate::linear_base_routing::LinearBaseRenderMode,
    ) -> SequenceBaseRenderMode {
        match mode {
            crate::linear_base_routing::LinearBaseRenderMode::Off => SequenceBaseRenderMode::Off,
            crate::linear_base_routing::LinearBaseRenderMode::StandardLinear => {
                SequenceBaseRenderMode::StandardLinear
            }
            crate::linear_base_routing::LinearBaseRenderMode::ContinuousHelical => {
                SequenceBaseRenderMode::ContinuousHelical
            }
            crate::linear_base_routing::LinearBaseRenderMode::Condensed10Row => {
                SequenceBaseRenderMode::Condensed10Row
            }
        }
    }

    fn sequence_base_render_status(&self, viewport: LinearViewport) -> SequenceBaseRenderStatus {
        let (
            mode_setting,
            sequence_bases_enabled,
            helical_enabled,
            helical_parallel_strands,
            reverse_strand_opacity,
            hide_backbone_when_letters_visible,
        ) = self
            .display
            .read()
            .map(|display| {
                (
                    display.linear_sequence_letter_layout_mode(),
                    display.linear_show_sequence_bases(),
                    display.linear_sequence_helical_letters_enabled(),
                    display.linear_helical_parallel_strands(),
                    display.reverse_strand_visual_opacity(),
                    display.linear_hide_backbone_when_sequence_bases_visible(),
                )
            })
            .unwrap_or((
                LinearSequenceLetterLayoutMode::AutoAdaptive,
                true,
                true,
                true,
                0.55,
                false,
            ));
        let mut routing = decide_linear_base_routing(LinearBaseRoutingInput {
            span_bp: viewport.span,
            viewport_width_px: self.area.width(),
            compression_enabled: helical_enabled,
            mode_setting,
            font_scale: 0.85,
            min_font_size_px: SEQUENCE_BASE_TEXT_MIN_FONT_SIZE,
            max_font_size_px: SEQUENCE_BASE_TEXT_MAX_FONT_SIZE,
        });
        if !sequence_bases_enabled {
            routing.active_mode = RoutingBaseRenderMode::Off;
            routing.decision_reason =
                "inactive: DNA sequence letters disabled by display setting".to_string();
        }
        let active_mode = Self::render_mode_from_routing(routing.active_mode);
        SequenceBaseRenderStatus {
            active_mode,
            mode_setting,
            sequence_bases_enabled,
            helical_enabled,
            helical_parallel_strands,
            reverse_strand_opacity,
            hide_backbone_when_letters_visible,
            routing,
        }
    }

    pub fn new(dna: Arc<RwLock<DNAsequence>>, display: Arc<RwLock<DnaDisplay>>) -> Self {
        let sequence_length = dna.read().map(|d| d.len()).unwrap_or(0);
        Self {
            dna,
            display,
            sequence_length,
            area: Rect::NOTHING,
            baseline_y: 0.0,
            features: vec![],
            feature_interval_index: FeatureIntervalIndex::default(),
            kozak_starts: KozakStartCache::default(),
            restriction_enzyme_sites: vec![],
            restriction_group_index: vec![],
            restriction_group_index_generation: None,
            restriction_site_presentations: vec![],
            restriction_site_presentation_message: None,
            restriction_site_presentation_cache_key: None,
            restriction_site_presentation_cache_hits: 0,
            restriction_site_presentation_cache_misses: 0,
            selected_feature_number: None,
            selected_enzyme: None,
            selected_reasoning_evidence_id: None,
            hovered_feature_number: None,
            hovered_exon_frame_cue: None,
            hover_enzyme: None,
            hovered_reasoning_evidence_id: None,
            external_labeled_feature_numbers: BTreeSet::new(),
            cached_construct_reasoning_overlay_positions: Vec::new(),
            construct_reasoning_overlay_presentation_cache_key: None,
            construct_reasoning_overlay_presentation_cache_hits: 0,
            construct_reasoning_overlay_presentation_cache_misses: 0,
            last_hover_probe_pos: None,
            last_hover_probe_viewport: None,
            gc_cache_key: None,
            gc_cache: GcContents::default(),
            gc_cache_hits: 0,
            gc_cache_misses: 0,
            layout_builds: 0,
            interval_index_builds: 0,
        }
    }

    pub fn invalidate_sequence_derived_caches(&mut self) {
        self.feature_interval_index = FeatureIntervalIndex::default();
        self.kozak_starts = KozakStartCache::default();
        self.restriction_group_index.clear();
        self.restriction_group_index_generation = None;
        self.restriction_enzyme_sites.clear();
        self.restriction_site_presentations.clear();
        self.restriction_site_presentation_message = None;
        self.restriction_site_presentation_cache_key = None;
        self.cached_construct_reasoning_overlay_positions.clear();
        self.construct_reasoning_overlay_presentation_cache_key = None;
        self.gc_cache_key = None;
        self.gc_cache = GcContents::default();
    }

    pub fn area(&self) -> &Rect {
        &self.area
    }

    pub(crate) fn cache_diagnostics(&self) -> crate::gui_profiler::LinearCacheDiagnostics {
        crate::gui_profiler::LinearCacheDiagnostics {
            layouts: self.layout_builds,
            interval_index_builds: self.interval_index_builds,
            restriction_hits: self.restriction_site_presentation_cache_hits,
            restriction_builds: self.restriction_site_presentation_cache_misses,
            overlay_hits: self.construct_reasoning_overlay_presentation_cache_hits,
            overlay_builds: self.construct_reasoning_overlay_presentation_cache_misses,
            gc_hits: self.gc_cache_hits,
            gc_builds: self.gc_cache_misses,
        }
    }

    fn refresh_feature_interval_index(&mut self, dna: &DNAsequence) {
        let generation = dna.feature_generation();
        if self.feature_interval_index.generation == Some(generation) {
            return;
        }
        crate::gentle_gui_profile_scope!("RenderDnaLinear::build_feature_interval_index");
        self.interval_index_builds = self.interval_index_builds.saturating_add(1);
        let mut entries = Vec::with_capacity(dna.features().len());
        for (feature_idx, feature) in dna.features().iter().enumerate() {
            let Ok((raw_from, raw_to)) = feature.location.find_bounds() else {
                continue;
            };
            if raw_from < 0 || raw_to < 0 {
                continue;
            }
            let mut start = raw_from as usize;
            let mut end = raw_to as usize;
            if end < start {
                std::mem::swap(&mut start, &mut end);
            }
            if start >= self.sequence_length {
                continue;
            }
            end = end.min(self.sequence_length);
            if end <= start {
                continue;
            }
            entries.push(FeatureIntervalIndexEntry {
                start,
                end,
                feature_idx,
            });
        }
        self.feature_interval_index.rebuild(generation, entries);
    }

    fn feature_indices_overlapping_viewport(&self, viewport: LinearViewport) -> Vec<usize> {
        self.feature_interval_index
            .query(viewport.start, viewport.end)
    }

    fn refresh_restriction_group_index(&mut self, dna: &DNAsequence) {
        let generation = dna.restriction_enzyme_group_generation();
        if self.restriction_group_index_generation == Some(generation) {
            return;
        }
        self.restriction_group_index = dna
            .restriction_enzyme_groups()
            .iter()
            .filter_map(|(key, names)| {
                let pos = self.normalize_pos(key.pos());
                (pos < self.sequence_length).then(|| RestrictionGroupIndexEntry {
                    pos,
                    key: key.clone(),
                    names: names.clone(),
                })
            })
            .collect();
        self.restriction_group_index
            .sort_by(|left, right| left.pos.cmp(&right.pos).then(left.key.cmp(&right.key)));
        self.restriction_group_index_generation = Some(generation);
    }

    fn restriction_group_index_range(
        &self,
        viewport: LinearViewport,
    ) -> &[RestrictionGroupIndexEntry] {
        if viewport.end <= viewport.start {
            return &self.restriction_group_index[..0];
        }
        let start = self
            .restriction_group_index
            .partition_point(|entry| entry.pos < viewport.start);
        let end = self
            .restriction_group_index
            .partition_point(|entry| entry.pos < viewport.end);
        &self.restriction_group_index[start..end]
    }

    pub fn visible_feature_bounds_y(&self) -> Option<(f32, f32)> {
        if !Self::is_rect_usable(self.area) {
            return None;
        }
        let mut min_y = f32::INFINITY;
        let mut max_y = f32::NEG_INFINITY;
        let mut include_span = |top: f32, bottom: f32| {
            if top.is_finite() && bottom.is_finite() {
                min_y = min_y.min(top);
                max_y = max_y.max(bottom);
            }
        };

        include_span(self.baseline_y() - 1.0, self.baseline_y() + 1.0);
        for feature in &self.features {
            include_span(feature.rect.top(), feature.rect.bottom());
            for exon_rect in &feature.exon_rects {
                include_span(exon_rect.top(), exon_rect.bottom());
            }
            for connector in &feature.intron_connectors {
                for point in connector.points() {
                    include_span(point.y, point.y);
                }
            }
        }
        for restriction_site in &self.restriction_enzyme_sites {
            include_span(restriction_site.area.top(), restriction_site.area.bottom());
        }

        let viewport = self.viewport();
        let detail = self.detail_level(viewport);
        let show_orfs = self
            .display
            .read()
            .map(|display| display.show_open_reading_frames_effective())
            .unwrap_or(false);
        if show_orfs && detail.show_open_reading_frames {
            let orfs = self
                .dna
                .read()
                .map(|dna| dna.open_reading_frames().clone())
                .unwrap_or_default();
            for orf in &orfs {
                if !orf.spans_0based(self.sequence_length).any(|(start, end)| {
                    Self::range_overlap(start, end, viewport.start, viewport.end).is_some()
                }) {
                    continue;
                }
                let frame_abs = orf.frame().unsigned_abs() as f32;
                let y = if orf.is_reverse() {
                    self.baseline_y() + 10.0 + frame_abs * 7.0
                } else {
                    self.baseline_y() - 10.0 - frame_abs * 7.0
                };
                include_span(y - ORF_HEIGHT * 0.5, y + ORF_HEIGHT * 0.5);
            }
        }
        for overlay in self.compute_construct_reasoning_overlay_positions(viewport) {
            include_span(overlay.rect.top(), overlay.rect.bottom());
        }

        if min_y.is_finite() && max_y.is_finite() && min_y <= max_y {
            Some((min_y, max_y))
        } else {
            None
        }
    }

    pub fn feature_bounds_y(&self, feature_number: usize) -> Option<(f32, f32)> {
        if !Self::is_rect_usable(self.area) {
            return None;
        }
        let feature = self
            .features
            .iter()
            .find(|feature| feature.feature_number == feature_number)?;
        let mut min_y = f32::INFINITY;
        let mut max_y = f32::NEG_INFINITY;
        let mut include_span = |top: f32, bottom: f32| {
            if top.is_finite() && bottom.is_finite() {
                min_y = min_y.min(top);
                max_y = max_y.max(bottom);
            }
        };

        include_span(feature.rect.top(), feature.rect.bottom());
        for exon_rect in &feature.exon_rects {
            include_span(exon_rect.top(), exon_rect.bottom());
        }
        for connector in &feature.intron_connectors {
            for point in connector.points() {
                include_span(point.y, point.y);
            }
        }

        if min_y.is_finite() && max_y.is_finite() && min_y <= max_y {
            Some((min_y, max_y))
        } else {
            None
        }
    }

    fn is_rect_usable(rect: Rect) -> bool {
        rect.min.x.is_finite()
            && rect.min.y.is_finite()
            && rect.max.x.is_finite()
            && rect.max.y.is_finite()
            && rect.width() > 0.0
            && rect.height() > 0.0
    }

    fn layout_needs_recomputing(&self) -> bool {
        self.display
            .read()
            .map(|d| d.update_layout().update_map_dna())
            .unwrap_or(false)
    }

    fn layout_was_updated(&self) {
        if let Ok(mut display) = self.display.write() {
            display.update_layout_mut().map_dna_updated();
        }
    }

    fn baseline_y(&self) -> f32 {
        if self.baseline_y.is_finite() && self.baseline_y > 0.0 {
            self.baseline_y
        } else {
            self.area.center().y
        }
    }

    fn linear_view_vertical_offset_px(&self) -> f32 {
        self.display
            .read()
            .map(|display| display.linear_view_vertical_offset_px())
            .unwrap_or(0.0)
    }

    fn viewport(&self) -> LinearViewport {
        if self.sequence_length == 0 {
            return LinearViewport {
                start: 0,
                end: 0,
                span: 0,
            };
        }
        let (start_bp, span_bp) = self
            .display
            .read()
            .map(|display| {
                (
                    display.linear_view_start_bp(),
                    display.linear_view_span_bp(),
                )
            })
            .unwrap_or((0, self.sequence_length));
        let span = if span_bp == 0 || span_bp > self.sequence_length {
            self.sequence_length
        } else {
            span_bp
        };
        let max_start = self.sequence_length.saturating_sub(span);
        let start = start_bp.min(max_start);
        let end = start.saturating_add(span).min(self.sequence_length);
        LinearViewport { start, end, span }
    }

    fn bp_to_x(&self, bp: usize, viewport: LinearViewport) -> f32 {
        if viewport.span == 0 {
            return self.area.left();
        }
        let frac = (bp.saturating_sub(viewport.start)) as f32 / viewport.span as f32;
        self.area.left() + frac * self.area.width()
    }

    fn fractional_bp_to_x(&self, bp: f64, viewport: LinearViewport) -> f32 {
        if viewport.span == 0 {
            return self.area.left();
        }
        let frac = (bp - viewport.start as f64) / viewport.span as f64;
        (self.area.left() as f64 + frac * self.area.width() as f64) as f32
    }

    fn visible_intron_connector(
        &self,
        intron_start: usize,
        intron_end: usize,
        viewport: LinearViewport,
        center_y: f32,
        apex_y: f32,
    ) -> Option<IntronConnectorPosition> {
        let (visible_start, visible_end) =
            Self::range_overlap(intron_start, intron_end, viewport.start, viewport.end)?;
        let intron_start = intron_start as f64;
        let intron_end = intron_end as f64;
        let midpoint = (intron_start + intron_end) * 0.5;
        let point_at = |bp: f64| {
            let lift = if bp <= midpoint {
                (bp - intron_start) / (midpoint - intron_start)
            } else {
                (intron_end - bp) / (intron_end - midpoint)
            }
            .clamp(0.0, 1.0) as f32;
            Pos2::new(
                self.fractional_bp_to_x(bp, viewport)
                    .clamp(self.area.left(), self.area.right()),
                center_y + (apex_y - center_y) * lift,
            )
        };

        let visible_start = visible_start as f64;
        let visible_end = visible_end as f64;
        let start = point_at(visible_start);
        let end = point_at(visible_end);
        if end.x <= start.x {
            return None;
        }
        if midpoint > visible_start && midpoint < visible_end {
            Some(IntronConnectorPosition::wedge(
                start,
                point_at(midpoint),
                end,
            ))
        } else {
            Some(IntronConnectorPosition::line(start, end))
        }
    }

    fn x_to_bp(&self, x: f32, viewport: LinearViewport) -> usize {
        if viewport.span == 0 {
            return 0;
        }
        let frac = ((x - self.area.left()) / self.area.width().max(1.0)).clamp(0.0, 1.0);
        let bp = viewport.start + (frac * viewport.span as f32).floor() as usize;
        bp.min(viewport.end.saturating_sub(1))
    }

    fn normalize_pos(&self, pos: isize) -> usize {
        if self.sequence_length == 0 {
            return 0;
        }
        let len = self.sequence_length as isize;
        (((pos % len) + len) % len) as usize
    }

    fn range_overlap(
        a_start: usize,
        a_end_exclusive: usize,
        b_start: usize,
        b_end_exclusive: usize,
    ) -> Option<(usize, usize)> {
        let start = a_start.max(b_start);
        let end = a_end_exclusive.min(b_end_exclusive);
        (start < end).then_some((start, end))
    }

    fn bp_per_px(&self, viewport: LinearViewport) -> f32 {
        if viewport.span == 0 {
            return 0.0;
        }
        viewport.span as f32 / self.area.width().max(1.0)
    }

    fn detail_level(&self, viewport: LinearViewport) -> LinearDetailLevel {
        let bp_per_px = self.bp_per_px(viewport);
        LinearDetailLevel {
            show_feature_labels: bp_per_px <= FEATURE_LABEL_MAX_BP_PER_PX,
            show_restriction_sites: bp_per_px <= RE_SITE_MAX_BP_PER_PX,
            show_restriction_labels: bp_per_px <= RE_LABEL_MAX_BP_PER_PX,
            show_methylation_sites: bp_per_px <= METHYLATION_MAX_BP_PER_PX,
            show_open_reading_frames: bp_per_px <= ORF_MAX_BP_PER_PX,
        }
    }

    fn low_value_feature_min_width_px(bp_per_px: f32) -> f32 {
        if bp_per_px <= 4.0 {
            1.5
        } else if bp_per_px <= 10.0 {
            2.5
        } else if bp_per_px <= 20.0 {
            4.0
        } else {
            7.0
        }
    }

    fn feature_label_color(fill: Color32) -> Color32 {
        let luminance = 0.299 * fill.r() as f32 + 0.587 * fill.g() as f32 + 0.114 * fill.b() as f32;
        if luminance < 145.0 {
            Color32::WHITE
        } else {
            Color32::BLACK
        }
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

    fn construct_reasoning_overlay_min_width_px(bp_per_px: f32) -> f32 {
        if bp_per_px <= 2.0 {
            2.0
        } else if bp_per_px <= 8.0 {
            3.0
        } else {
            4.5
        }
    }

    fn construct_reasoning_overlay_label(span: &ConstructReasoningOverlaySpan) -> String {
        let raw = if span.label.trim().is_empty() {
            span.role.as_str()
        } else {
            span.label.trim()
        };
        Self::truncate_label(raw, 32)
    }

    fn compute_construct_reasoning_overlay_positions(
        &self,
        viewport: LinearViewport,
    ) -> Vec<ConstructReasoningOverlayPosition> {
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
        if !show_overlay {
            return vec![];
        }
        let Some(ConstructReasoningOverlay {
            seq_id: _,
            evidence,
            ..
        }) = overlay
        else {
            return vec![];
        };
        let mut top_lanes: Vec<f32> = vec![];
        let mut bottom_lanes: Vec<f32> = vec![];
        let min_width = Self::construct_reasoning_overlay_min_width_px(self.bp_per_px(viewport));
        let mut positions = vec![];
        for span in evidence {
            if hidden_construct_reasoning_roles.contains(&span.role)
                || hidden_construct_reasoning_evidence_classes.contains(&span.evidence_class)
            {
                continue;
            }
            let end = span.end_0based_exclusive.min(self.sequence_length);
            let Some((draw_start, draw_end)) = Self::range_overlap(
                span.start_0based.min(end),
                end,
                viewport.start,
                viewport.end,
            ) else {
                continue;
            };
            let x1 = self
                .bp_to_x(draw_start, viewport)
                .clamp(self.area.left(), self.area.right());
            let x2 = self
                .bp_to_x(draw_end, viewport)
                .clamp(self.area.left(), self.area.right())
                .max((x1 + min_width).min(self.area.right()));
            let place_top = !matches!(span.strand.as_deref(), Some("-"));
            let lane = if place_top {
                Self::allocate_lane(&mut top_lanes, x1, x2, 3.0)
            } else {
                Self::allocate_lane(&mut bottom_lanes, x1, x2, 3.0)
            };
            let center_y = if place_top {
                self.baseline_y()
                    - CONSTRUCT_REASONING_TRACK_MARGIN
                    - CONSTRUCT_REASONING_TRACK_GAP * lane as f32
            } else {
                self.baseline_y()
                    + CONSTRUCT_REASONING_TRACK_MARGIN
                    + CONSTRUCT_REASONING_TRACK_GAP * lane as f32
            };
            positions.push(ConstructReasoningOverlayPosition {
                evidence_id: span.evidence_id.clone(),
                rect: Rect::from_min_max(
                    Pos2::new(x1, center_y - CONSTRUCT_REASONING_TRACK_HEIGHT * 0.5),
                    Pos2::new(x2, center_y + CONSTRUCT_REASONING_TRACK_HEIGHT * 0.5),
                ),
                fill: Self::construct_reasoning_overlay_fill(
                    span.role,
                    span.evidence_class,
                    span.editable_status,
                ),
                base_stroke: Self::construct_reasoning_overlay_stroke(
                    span.role,
                    span.evidence_class,
                    span.editable_status,
                ),
                label: Self::construct_reasoning_overlay_label(&span),
                start_0based: span.start_0based,
                end_0based_exclusive: span.end_0based_exclusive,
            });
        }
        positions
    }

    fn refresh_construct_reasoning_overlay_positions(&mut self, viewport: LinearViewport) {
        let display = Arc::clone(&self.display);
        let Ok(display) = display.read() else {
            self.cached_construct_reasoning_overlay_positions.clear();
            self.construct_reasoning_overlay_presentation_cache_key = None;
            return;
        };
        let display_revision = display.revision();
        let overlay_graph_id = display
            .construct_reasoning_overlay()
            .map(|overlay| overlay.graph_id.as_str());
        let overlay_evidence_count = display
            .construct_reasoning_overlay()
            .map(|overlay| overlay.evidence.len())
            .unwrap_or_default();
        let baseline_y = self.baseline_y();
        if self
            .construct_reasoning_overlay_presentation_cache_key
            .as_ref()
            .is_some_and(|key| {
                key.matches(
                    viewport,
                    self.area,
                    baseline_y,
                    self.sequence_length,
                    display_revision,
                    overlay_graph_id,
                    overlay_evidence_count,
                )
            })
        {
            self.construct_reasoning_overlay_presentation_cache_hits = self
                .construct_reasoning_overlay_presentation_cache_hits
                .saturating_add(1);
            return;
        }
        let overlay_graph_id = overlay_graph_id.map(str::to_owned);
        drop(display);

        crate::gentle_gui_profile_scope!(
            "RenderDnaLinear::construct_reasoning_overlay_presentation_cache_miss"
        );
        self.construct_reasoning_overlay_presentation_cache_misses = self
            .construct_reasoning_overlay_presentation_cache_misses
            .saturating_add(1);
        self.cached_construct_reasoning_overlay_positions =
            self.compute_construct_reasoning_overlay_positions(viewport);
        self.construct_reasoning_overlay_presentation_cache_key =
            Some(ConstructReasoningOverlayPresentationCacheKey {
                viewport,
                area: self.area,
                baseline_y_bits: baseline_y.to_bits(),
                sequence_length: self.sequence_length,
                display_revision,
                overlay_graph_id,
                overlay_evidence_count,
            });
    }

    fn feature_external_label_fill(fill: Color32, alpha: u8, emphasize: bool) -> Color32 {
        if !emphasize {
            return Color32::from_rgba_unmultiplied(252, 252, 252, alpha);
        }
        let mix = |component: u8| -> u8 { (((component as u16) * 18 + 255 * 82) / 100) as u8 };
        Color32::from_rgba_unmultiplied(mix(fill.r()), mix(fill.g()), mix(fill.b()), alpha)
    }

    fn mcs_badge_fill(fill: Color32) -> Color32 {
        Self::feature_external_label_fill(fill, 236, true)
    }

    fn mcs_badge_stroke(fill: Color32) -> Stroke {
        Stroke::new(1.4_f32, fill.gamma_multiply(0.85))
    }

    fn mcs_inline_badge_rect(label_rect: Rect, text_size: Vec2) -> Rect {
        let desired = Vec2::new(
            (text_size.x + MCS_INLINE_BADGE_PAD_X).min((label_rect.width() - 4.0).max(8.0)),
            (text_size.y + MCS_INLINE_BADGE_PAD_Y).min((label_rect.height() - 2.0).max(8.0)),
        );
        Rect::from_center_size(label_rect.center(), desired)
    }

    fn should_render_feature_label(
        detail: LinearDetailLevel,
        kind_upper: &str,
        is_mcs: bool,
    ) -> bool {
        detail.show_feature_labels || kind_upper.eq_ignore_ascii_case("GENE") || is_mcs
    }

    fn draw_feature(
        feature: &Feature,
        show_cds_features: bool,
        show_gene_features: bool,
        show_mrna_features: bool,
        show_repeat_features: bool,
        show_array_features: bool,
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
        if !show_array_features && RenderDna::is_array_track_feature(feature) {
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

    fn estimate_label_width(label: &str) -> f32 {
        let chars = label.chars().count().max(1) as f32;
        chars * LABEL_CHAR_WIDTH
    }

    fn truncate_label(label: &str, max_chars: usize) -> String {
        if max_chars == 0 {
            return String::new();
        }
        let total = label.chars().count();
        if total <= max_chars {
            return label.to_string();
        }
        let keep = max_chars.saturating_sub(1);
        let mut out = label.chars().take(keep).collect::<String>();
        out.push('…');
        out
    }

    fn allocate_lane(lane_ends: &mut Vec<f32>, start: f32, end: f32, padding: f32) -> usize {
        for (i, lane_end) in lane_ends.iter_mut().enumerate() {
            if start >= *lane_end + padding {
                *lane_end = end;
                return i;
            }
        }
        lane_ends.push(end);
        lane_ends.len() - 1
    }

    fn tick_step(span: usize) -> usize {
        if span <= 1 {
            return 1;
        }
        let raw = (span as f64 / 8.0).max(1.0);
        let base = 10_f64.powf(raw.log10().floor());
        for scale in [1.0, 2.0, 5.0, 10.0] {
            let step = (base * scale).round() as usize;
            if (step as f64) >= raw {
                return step.max(1);
            }
        }
        span.max(1)
    }

    fn side_extent(lane_count: usize, style: SideLaneStyle) -> f32 {
        if lane_count == 0 {
            return 0.0;
        }
        style.margin + (lane_count.saturating_sub(1) as f32) * style.gap + style.height * 0.5
    }

    fn fit_side_style(lane_count: usize, target_extent: f32) -> SideLaneStyle {
        Self::fit_lane_style(
            lane_count,
            target_extent,
            SideLaneStyle {
                margin: BASELINE_MARGIN,
                gap: FEATURE_GAP,
                height: FEATURE_HEIGHT,
            },
            MIN_BASELINE_MARGIN,
            MIN_FEATURE_GAP,
            MIN_FEATURE_HEIGHT,
        )
    }

    fn fit_lane_style(
        lane_count: usize,
        target_extent: f32,
        default: SideLaneStyle,
        min_margin: f32,
        min_gap: f32,
        min_height: f32,
    ) -> SideLaneStyle {
        if lane_count == 0 {
            return default;
        }
        let natural = Self::side_extent(lane_count, default);
        if natural <= 0.0 || target_extent <= 0.0 || natural <= target_extent {
            return default;
        }
        let scale = (target_extent / natural).clamp(0.1, 1.0);
        SideLaneStyle {
            margin: (default.margin * scale).max(min_margin),
            gap: (default.gap * scale).max(min_gap),
            height: (default.height * scale).max(min_height),
        }
    }

    fn feature_qualifier_text(feature: &Feature, key: &str) -> Option<String> {
        feature
            .qualifier_values(key)
            .map(|value| value.split_whitespace().collect::<Vec<_>>().join(" "))
            .map(|value| value.trim().to_string())
            .find(|value| !value.is_empty() && value != "---")
    }

    fn feature_qualifier_usize(feature: &Feature, key: &str) -> Option<usize> {
        Self::feature_qualifier_text(feature, key).and_then(|value| value.parse::<usize>().ok())
    }

    fn is_junction_array_probe_feature(feature: &Feature) -> bool {
        if !RenderDna::is_array_track_feature(feature) {
            return false;
        }
        let has_edges = Self::feature_qualifier_usize(feature, "junction_start_edge").is_some()
            && Self::feature_qualifier_usize(feature, "junction_stop_edge").is_some();
        let probe_type_is_junction =
            Self::feature_qualifier_text(feature, "gentle_array_probe_type")
                .or_else(|| Self::feature_qualifier_text(feature, "probe_type"))
                .map(|value| value.to_ascii_lowercase().contains("junction"))
                .unwrap_or(false);
        has_edges || probe_type_is_junction
    }

    fn genomic_probe_edge_to_local_0based(
        feature: &Feature,
        genomic_1based: usize,
        feature_from: usize,
        sequence_len: usize,
    ) -> Option<usize> {
        if let (Some(anchor_start), Some(anchor_end)) = (
            Self::feature_qualifier_usize(feature, "gentle_array_anchor_start_1based"),
            Self::feature_qualifier_usize(feature, "gentle_array_anchor_end_1based"),
        ) {
            if genomic_1based < anchor_start || genomic_1based > anchor_end {
                return None;
            }
            let anchor_strand = Self::feature_qualifier_text(feature, "gentle_array_anchor_strand")
                .and_then(|value| value.chars().next())
                .unwrap_or('+');
            let local = if anchor_strand == '-' {
                anchor_end.saturating_sub(genomic_1based)
            } else {
                genomic_1based.saturating_sub(anchor_start)
            };
            return (local < sequence_len).then_some(local);
        }

        if let Some(genomic_start) = Self::feature_qualifier_usize(feature, "genomic_start_1based")
            .or_else(|| Self::feature_qualifier_usize(feature, "start_1based"))
        {
            let local = if genomic_1based >= genomic_start {
                feature_from.saturating_add(genomic_1based - genomic_start)
            } else {
                feature_from.checked_sub(genomic_start - genomic_1based)?
            };
            return (local < sequence_len).then_some(local);
        }

        (genomic_1based > 0 && genomic_1based <= sequence_len).then_some(genomic_1based - 1)
    }

    fn junction_array_probe_edge_ranges(
        feature: &Feature,
        feature_from: usize,
        sequence_len: usize,
    ) -> Option<Vec<(usize, usize)>> {
        let start_edge = Self::feature_qualifier_usize(feature, "junction_start_edge")?;
        let stop_edge = Self::feature_qualifier_usize(feature, "junction_stop_edge")?;
        let left_base = Self::genomic_probe_edge_to_local_0based(
            feature,
            start_edge,
            feature_from,
            sequence_len,
        )?;
        let right_base = Self::genomic_probe_edge_to_local_0based(
            feature,
            stop_edge,
            feature_from,
            sequence_len,
        )?;
        let (left_base, right_base) = if left_base <= right_base {
            (left_base, right_base)
        } else {
            (right_base, left_base)
        };
        if right_base <= left_base.saturating_add(1) {
            return None;
        }

        let left_end = left_base.saturating_add(1).min(sequence_len);
        let left_start = left_end.saturating_sub(JUNCTION_ARRAY_PROBE_ARM_BP);
        let right_start = right_base.min(sequence_len);
        let right_end = right_start
            .saturating_add(JUNCTION_ARRAY_PROBE_ARM_BP)
            .min(sequence_len);
        if left_start < left_end && right_start < right_end && left_end <= right_start {
            Some(vec![(left_start, left_end), (right_start, right_end)])
        } else {
            None
        }
    }

    fn junction_array_probe_fallback_ranges(
        feature_from: usize,
        feature_to: usize,
    ) -> Vec<(usize, usize)> {
        let len = feature_to.saturating_sub(feature_from);
        if len < 6 {
            return vec![(feature_from, feature_to)];
        }
        let gap = (len / 3).clamp(2, 20);
        let arm_len = ((len - gap) / 2).max(1);
        let left = (feature_from, feature_from + arm_len);
        let right = (feature_to.saturating_sub(arm_len), feature_to);
        if left.1 < right.0 {
            vec![left, right]
        } else {
            vec![(feature_from, feature_to)]
        }
    }

    fn junction_array_probe_visual_ranges(
        feature: &Feature,
        feature_from: usize,
        feature_to: usize,
        sequence_len: usize,
    ) -> Option<Vec<(usize, usize)>> {
        if !Self::is_junction_array_probe_feature(feature) {
            return None;
        }
        Self::junction_array_probe_edge_ranges(feature, feature_from, sequence_len).or_else(|| {
            Some(Self::junction_array_probe_fallback_ranges(
                feature_from,
                feature_to,
            ))
        })
    }

    fn condensed_row_step(font_size: f32, _show_double_strand: bool) -> f32 {
        (font_size * CONDENSED_HELICAL_ROW_SPACING_SCALE).max(CONDENSED_HELICAL_SINGLE_ROW_MIN_STEP)
    }

    fn sequence_base_text_half_extent(&self, viewport: LinearViewport) -> Option<f32> {
        let status = self.sequence_base_render_status(viewport);
        if status.active_mode == SequenceBaseRenderMode::Off {
            return None;
        }
        let show_double_strand = self
            .display
            .read()
            .map(|display| display.linear_show_double_strand_bases())
            .unwrap_or(true);
        let px_per_bp = self.area.width().max(1.0) / viewport.span.max(1) as f32;
        let font_size = (px_per_bp * 0.85).clamp(
            SEQUENCE_BASE_TEXT_MIN_FONT_SIZE,
            SEQUENCE_BASE_TEXT_MAX_FONT_SIZE,
        );
        let strand_half_gap = if show_double_strand {
            CONDENSED_HELICAL_STRAND_GAP * 0.5
        } else {
            0.0
        };
        let mode_extra = match status.active_mode {
            SequenceBaseRenderMode::Off => return None,
            SequenceBaseRenderMode::StandardLinear => 0.0,
            SequenceBaseRenderMode::ContinuousHelical => font_size,
            SequenceBaseRenderMode::Condensed10Row => {
                let row_step = Self::condensed_row_step(font_size, show_double_strand);
                row_step * CONDENSED_HELICAL_ROW_COUNT.saturating_sub(1) as f32
            }
        };
        Some(font_size + strand_half_gap + mode_extra)
    }

    #[cfg(test)]
    fn condensed_helical_text_half_extent(&self, viewport: LinearViewport) -> Option<f32> {
        let status = self.sequence_base_render_status(viewport);
        if status.active_mode != SequenceBaseRenderMode::Condensed10Row {
            return None;
        }
        self.sequence_base_text_half_extent(viewport)
    }

    fn layout_features(&mut self, viewport: LinearViewport) {
        crate::gentle_gui_profile_scope!("RenderDnaLinear::layout_features");
        self.layout_builds = self.layout_builds.saturating_add(1);
        self.features.clear();
        self.baseline_y = self.area.center().y;
        if self.sequence_length == 0 {
            return;
        }
        let vertical_offset_px = self.linear_view_vertical_offset_px();
        let bp_per_px = self.bp_per_px(viewport);
        let low_value_feature_min_width_px = Self::low_value_feature_min_width_px(bp_per_px);

        #[derive(Clone)]
        struct Seed {
            feature_number: usize,
            from: usize,
            to: usize,
            exon_segments: Vec<(f32, f32)>,
            exon_ranges: Vec<(usize, usize)>,
            exon_length_mod3_cues: Vec<Option<u8>>,
            connector_segments: Vec<IntronConnectorSeed>,
            x1: f32,
            x2: f32,
            label: String,
            kind_upper: String,
            color: Color32,
            is_pointy: bool,
            is_reverse: bool,
            is_regulatory: bool,
            is_array_track: bool,
            is_junction_array_probe: bool,
            array_stroke: Option<Stroke>,
            is_mcs: bool,
            is_variation: bool,
        }

        #[derive(Clone)]
        struct PositionedSeed {
            seed: Seed,
            feature_lane: usize,
            lane_side: LaneSide,
        }

        #[derive(Clone, Copy)]
        enum LaneSide {
            Top,
            Bottom,
            RegulatoryTop,
            RegulatoryNearBaseline,
        }

        let mut seeds: Vec<Seed> = Vec::new();
        let (
            show_cds_features,
            show_gene_features,
            show_mrna_features,
            show_repeat_features,
            show_array_features,
            show_contextual_transcript_features,
            show_tfbs,
            tfbs_display_criteria,
            vcf_display_criteria,
            regulatory_tracks_near_baseline,
            regulatory_feature_max_view_span_bp,
            hidden_feature_kinds,
            show_restriction_enzyme_sites,
        ) = self
            .display
            .read()
            .map(|display| {
                (
                    display.show_cds_features_effective(),
                    display.show_gene_features(),
                    display.show_mrna_features(),
                    display.show_repeat_features(),
                    display.show_array_features(),
                    display.show_contextual_transcript_features(),
                    display.show_tfbs(),
                    display.tfbs_display_criteria(),
                    display.vcf_display_criteria(),
                    display.regulatory_tracks_near_baseline(),
                    display.regulatory_feature_max_view_span_bp(),
                    display.hidden_feature_kinds().clone(),
                    display.show_restriction_enzyme_sites(),
                )
            })
            .unwrap_or((
                true,
                true,
                true,
                true,
                true,
                true,
                false,
                TfbsDisplayCriteria::default(),
                VcfDisplayCriteria::default(),
                false,
                50_000,
                BTreeSet::new(),
                false,
            ));
        let mut has_restriction_sites = false;
        let dna = Arc::clone(&self.dna);
        if let Ok(dna) = dna.read() {
            self.refresh_feature_interval_index(&dna);
            has_restriction_sites =
                show_restriction_enzyme_sites && !dna.restriction_enzyme_groups().is_empty();
            let feature_indices = self.feature_indices_overlapping_viewport(viewport);
            for feature_number in feature_indices {
                let Some(feature) = dna.features().get(feature_number) else {
                    continue;
                };
                if !Self::draw_feature(
                    feature,
                    show_cds_features,
                    show_gene_features,
                    show_mrna_features,
                    show_repeat_features,
                    show_array_features,
                    show_contextual_transcript_features,
                    show_tfbs,
                    tfbs_display_criteria,
                    &vcf_display_criteria,
                    &hidden_feature_kinds,
                ) {
                    continue;
                }
                if !RenderDna::feature_visible_for_view_span(
                    feature,
                    viewport.span,
                    regulatory_feature_max_view_span_bp,
                ) {
                    continue;
                }

                let (raw_from, raw_to) = match feature.location.find_bounds() {
                    Ok(bounds) => bounds,
                    Err(_) => continue,
                };
                if raw_from < 0 || raw_to < 0 {
                    continue;
                }

                let mut from = raw_from as usize;
                let mut to = raw_to as usize;
                if to < from {
                    std::mem::swap(&mut to, &mut from);
                }
                if from >= self.sequence_length {
                    continue;
                }
                if to > self.sequence_length {
                    to = self.sequence_length;
                }
                if to <= from {
                    continue;
                }

                let label = RenderDna::feature_name(feature);
                let is_mcs = RenderDna::is_mcs_feature(feature);
                let is_variation = RenderDna::is_variation_feature(feature);
                let show_exon_length_cues = RenderDna::is_exon_length_frame_cue_feature(feature);
                let is_array_track = RenderDna::is_array_track_feature(feature);
                let is_junction_array_probe = Self::is_junction_array_probe_feature(feature);
                let mut exon_ranges: Vec<(usize, usize)> = vec![];
                collect_location_ranges_usize(&feature.location, &mut exon_ranges);
                if let Some(junction_ranges) = Self::junction_array_probe_visual_ranges(
                    feature,
                    from,
                    to,
                    self.sequence_length,
                ) {
                    exon_ranges = junction_ranges;
                }
                if exon_ranges.is_empty() {
                    exon_ranges.push((from, to));
                }
                exon_ranges.sort_unstable_by(|a, b| a.0.cmp(&b.0).then(a.1.cmp(&b.1)));
                let visual_from = exon_ranges
                    .iter()
                    .map(|(start, _)| *start)
                    .min()
                    .unwrap_or(from);
                let visual_to = exon_ranges.iter().map(|(_, end)| *end).max().unwrap_or(to);

                let mut exon_segments: Vec<(f32, f32)> = Vec::new();
                let mut exon_length_mod3_cues: Vec<Option<u8>> = Vec::new();
                for (exon_start, exon_end_exclusive) in exon_ranges.iter().copied() {
                    if exon_start >= self.sequence_length {
                        continue;
                    }
                    let exon_end_exclusive = exon_end_exclusive.min(self.sequence_length);
                    if exon_end_exclusive <= exon_start {
                        continue;
                    }
                    let Some((visible_start, visible_end)) = Self::range_overlap(
                        exon_start,
                        exon_end_exclusive,
                        viewport.start,
                        viewport.end,
                    ) else {
                        continue;
                    };
                    let seg_x1 = self.bp_to_x(visible_start, viewport).max(self.area.left());
                    let seg_x2 = self
                        .bp_to_x(visible_end, viewport)
                        .max(seg_x1 + 1.0)
                        .min(self.area.right());
                    exon_segments.push((seg_x1, seg_x2));
                    exon_length_mod3_cues.push(show_exon_length_cues.then(|| {
                        RenderDna::exon_length_mod3_for_range(exon_start, exon_end_exclusive)
                    }));
                }
                let mut exon_segments_with_cues: Vec<((f32, f32), Option<u8>)> = exon_segments
                    .into_iter()
                    .zip(exon_length_mod3_cues)
                    .collect();
                exon_segments_with_cues.sort_by(|left, right| {
                    let ((left_x1, left_x2), _) = left;
                    let ((right_x1, right_x2), _) = right;
                    left_x1
                        .total_cmp(right_x1)
                        .then(left_x2.total_cmp(right_x2))
                });
                let (mut exon_segments, exon_length_mod3_cues): (Vec<_>, Vec<_>) =
                    exon_segments_with_cues.into_iter().unzip();

                let mut connector_segments: Vec<IntronConnectorSeed> = Vec::new();
                for exon_idx in 0..exon_ranges.len().saturating_sub(1) {
                    let (left_start, left_end_exclusive) = exon_ranges[exon_idx];
                    let (right_start, _right_end_exclusive) = exon_ranges[exon_idx + 1];
                    if left_start >= self.sequence_length {
                        continue;
                    }
                    let intron_start = left_end_exclusive.min(self.sequence_length);
                    let intron_end = right_start.min(self.sequence_length);
                    if intron_end <= intron_start {
                        continue;
                    }
                    let Some((visible_start, visible_end)) =
                        Self::range_overlap(intron_start, intron_end, viewport.start, viewport.end)
                    else {
                        continue;
                    };
                    let visible_x1 = self
                        .bp_to_x(visible_start, viewport)
                        .clamp(self.area.left(), self.area.right());
                    let visible_x2 = self
                        .bp_to_x(visible_end, viewport)
                        .clamp(self.area.left(), self.area.right());
                    if visible_x2 <= visible_x1 {
                        continue;
                    }
                    connector_segments.push(IntronConnectorSeed {
                        start_bp: intron_start,
                        end_bp: intron_end,
                        visible_x1,
                        visible_x2,
                    });
                }
                if exon_segments.is_empty() && connector_segments.is_empty() {
                    continue;
                }

                let mut x1 = exon_segments
                    .iter()
                    .map(|(sx1, _)| *sx1)
                    .chain(
                        connector_segments
                            .iter()
                            .map(|connector| connector.visible_x1),
                    )
                    .fold(f32::INFINITY, f32::min);
                let mut x2 = exon_segments
                    .iter()
                    .map(|(_, sx2)| *sx2)
                    .chain(
                        connector_segments
                            .iter()
                            .map(|connector| connector.visible_x2),
                    )
                    .fold(f32::NEG_INFINITY, f32::max);
                if !x1.is_finite() || !x2.is_finite() {
                    continue;
                }
                if is_variation && connector_segments.is_empty() && !exon_segments.is_empty() {
                    let center_x = (x1 + x2) * 0.5;
                    let half_width = (VARIATION_MIN_WIDTH_PX * 0.5).max((x2 - x1) * 0.5);
                    let expanded_left = (center_x - half_width).max(self.area.left());
                    let expanded_right = (center_x + half_width).min(self.area.right());
                    if let Some(first_segment) = exon_segments.first_mut() {
                        *first_segment = (expanded_left, expanded_right.max(expanded_left + 1.0));
                    }
                    x1 = expanded_left;
                    x2 = expanded_right.max(expanded_left + 1.0);
                }
                let kind = feature.kind.to_string().to_ascii_uppercase();
                let is_high_priority_feature = is_mcs
                    || is_variation
                    || is_array_track
                    || matches!(kind.as_str(), "CDS" | "GENE" | "MRNA");
                if !is_high_priority_feature && (x2 - x1) < low_value_feature_min_width_px {
                    continue;
                }

                seeds.push(Seed {
                    feature_number,
                    from: visual_from,
                    to: visual_to,
                    exon_segments,
                    exon_ranges,
                    exon_length_mod3_cues,
                    connector_segments,
                    x1,
                    x2,
                    label,
                    kind_upper: kind.clone(),
                    color: RenderDna::feature_color(feature),
                    is_pointy: RenderDna::is_feature_pointy(feature),
                    is_reverse: feature_is_reverse(feature),
                    // Array projections are evidence tracks, not regulatory annotations. Keep
                    // them in the coordinate-aligned feature stack instead of the detached
                    // regulatory band at the top of the canvas.
                    is_regulatory: RenderDna::is_regulatory_feature(feature) && !is_array_track,
                    is_array_track,
                    is_junction_array_probe,
                    array_stroke: RenderDna::array_feature_confidence_stroke(feature),
                    is_mcs,
                    is_variation,
                });
            }
        }

        let mut feature_lanes_top: Vec<f32> = vec![];
        let mut feature_lanes_bottom: Vec<f32> = vec![];
        let mut feature_lanes_regulatory_top: Vec<f32> = vec![];
        let has_regulatory_features = seeds.iter().any(|seed| seed.is_regulatory);
        let compact_feature_spacing = !has_regulatory_features && !has_restriction_sites;
        let mut lane_seed: Vec<PositionedSeed> = Vec::with_capacity(seeds.len());
        let mut lane_order = seeds.clone();
        lane_order.sort_by(|a, b| {
            a.is_regulatory
                .cmp(&b.is_regulatory)
                .then_with(|| a.is_array_track.cmp(&b.is_array_track))
                .then_with(|| a.x1.total_cmp(&b.x1))
                .then_with(|| (b.x2 - b.x1).total_cmp(&(a.x2 - a.x1)))
                .then_with(|| a.feature_number.cmp(&b.feature_number))
        });

        for seed in lane_order {
            let lane_padding = if seed.is_regulatory || seed.is_array_track {
                REGULATORY_LANE_PADDING
            } else {
                FEATURE_LANE_PADDING
            };
            let (lane_side, feature_lane) = if seed.is_array_track {
                (
                    LaneSide::Top,
                    Self::allocate_lane(&mut feature_lanes_top, seed.x1, seed.x2, lane_padding),
                )
            } else if seed.is_regulatory {
                if regulatory_tracks_near_baseline {
                    (LaneSide::RegulatoryNearBaseline, 0)
                } else {
                    (
                        LaneSide::RegulatoryTop,
                        Self::allocate_lane(
                            &mut feature_lanes_regulatory_top,
                            seed.x1,
                            seed.x2,
                            lane_padding,
                        ),
                    )
                }
            } else if seed.is_reverse {
                (
                    LaneSide::Bottom,
                    Self::allocate_lane(&mut feature_lanes_bottom, seed.x1, seed.x2, lane_padding),
                )
            } else {
                (
                    LaneSide::Top,
                    Self::allocate_lane(&mut feature_lanes_top, seed.x1, seed.x2, lane_padding),
                )
            };
            lane_seed.push(PositionedSeed {
                seed,
                feature_lane,
                lane_side,
            });
        }

        let top_lane_count = feature_lanes_top.len();
        let bottom_lane_count = feature_lanes_bottom.len();
        let regulatory_top_lane_count = feature_lanes_regulatory_top.len();
        let default_style = SideLaneStyle {
            margin: if compact_feature_spacing {
                MIN_BASELINE_MARGIN
            } else {
                BASELINE_MARGIN
            },
            gap: FEATURE_GAP,
            height: FEATURE_HEIGHT,
        };
        let regulatory_top_default_style = SideLaneStyle {
            margin: REGULATORY_BASELINE_MARGIN,
            gap: REGULATORY_FEATURE_GAP,
            height: REGULATORY_FEATURE_HEIGHT,
        };
        let top_regular_natural_extent = Self::side_extent(top_lane_count, default_style);
        let regulatory_top_natural_extent =
            Self::side_extent(regulatory_top_lane_count, regulatory_top_default_style);
        let regulatory_group_gap_natural = if !regulatory_tracks_near_baseline
            && top_lane_count > 0
            && regulatory_top_lane_count > 0
        {
            REGULATORY_GROUP_GAP
        } else {
            0.0
        };
        let top_natural_extent = if regulatory_tracks_near_baseline {
            top_regular_natural_extent.max(BASELINE_SIDE_MIN_EXTENT)
        } else {
            (top_regular_natural_extent
                + regulatory_group_gap_natural
                + regulatory_top_natural_extent)
                .max(BASELINE_SIDE_MIN_EXTENT)
        };
        let bottom_natural_extent =
            Self::side_extent(bottom_lane_count, default_style).max(BASELINE_SIDE_MIN_EXTENT);
        let natural_total = (top_natural_extent + bottom_natural_extent).max(1.0);
        let sequence_text_half_extent = self.sequence_base_text_half_extent(viewport);
        let sequence_text_band_total = sequence_text_half_extent.unwrap_or(0.0) * 2.0;
        let available_total = (self.area.height()
            - BASELINE_TOP_PADDING
            - BASELINE_BOTTOM_PADDING
            - sequence_text_band_total)
            .max(40.0);
        let top_target_extent = available_total * (top_natural_extent / natural_total);
        let bottom_target_extent = available_total * (bottom_natural_extent / natural_total);

        let reserved_half = sequence_text_half_extent.unwrap_or(0.0);
        let baseline = self.area.top() + BASELINE_TOP_PADDING + reserved_half + top_target_extent;
        let baseline_min = self.area.top() + BASELINE_TOP_PADDING + reserved_half;
        let baseline_max = self.area.bottom() - BASELINE_BOTTOM_PADDING - reserved_half;
        let baseline_without_offset = if baseline_min <= baseline_max {
            baseline.clamp(baseline_min, baseline_max)
        } else {
            self.area.center().y
        };
        let visible_top = self.plot_rect().top() + BASELINE_VISIBILITY_MARGIN;
        let visible_bottom = self.area.bottom() - BASELINE_VISIBILITY_MARGIN;
        let effective_vertical_offset_px = if visible_top.is_finite()
            && visible_bottom.is_finite()
            && visible_top <= visible_bottom
        {
            vertical_offset_px.clamp(
                visible_top - baseline_without_offset,
                visible_bottom - baseline_without_offset,
            )
        } else {
            vertical_offset_px
        };
        self.baseline_y = baseline_without_offset + effective_vertical_offset_px;

        let top_scale = if top_natural_extent > 0.0 {
            (top_target_extent / top_natural_extent).clamp(0.1, 1.0)
        } else {
            1.0
        };
        let top_target_regular_extent = if regulatory_tracks_near_baseline {
            top_target_extent
        } else {
            top_regular_natural_extent * top_scale
        };
        let top_target_regulatory_extent = if regulatory_tracks_near_baseline {
            top_target_extent
        } else {
            regulatory_top_natural_extent * top_scale
        };
        let regulatory_group_gap = regulatory_group_gap_natural * top_scale;

        let mut top_style = Self::fit_side_style(top_lane_count, top_target_regular_extent);
        let mut bottom_style = Self::fit_side_style(bottom_lane_count, bottom_target_extent);
        let mut regulatory_top_style = Self::fit_lane_style(
            regulatory_top_lane_count,
            top_target_regulatory_extent,
            regulatory_top_default_style,
            MIN_REGULATORY_BASELINE_MARGIN,
            MIN_REGULATORY_FEATURE_GAP,
            MIN_REGULATORY_FEATURE_HEIGHT,
        );
        let sequence_feature_clearance = self
            .sequence_base_text_half_extent(viewport)
            .map(|half_extent| half_extent + SEQUENCE_BASE_FEATURE_CLEARANCE_PADDING);
        if let Some(min_clearance) = sequence_feature_clearance {
            top_style.margin = top_style.margin.max(min_clearance + top_style.height * 0.5);
            bottom_style.margin = bottom_style
                .margin
                .max(min_clearance + bottom_style.height * 0.5);
            regulatory_top_style.margin = regulatory_top_style
                .margin
                .max(min_clearance + regulatory_top_style.height * 0.5);
        }
        let regulatory_near_baseline_margin = sequence_feature_clearance
            .map(|min_clearance| {
                (min_clearance + REGULATORY_FEATURE_HEIGHT * 0.5).max(REGULATORY_BASELINE_MARGIN)
            })
            .unwrap_or(REGULATORY_BASELINE_MARGIN);
        let top_regular_extent = Self::side_extent(top_lane_count, top_style);

        lane_seed.sort_by(|a, b| {
            a.seed
                .x1
                .total_cmp(&b.seed.x1)
                .then_with(|| a.seed.feature_number.cmp(&b.seed.feature_number))
        });

        for item in lane_seed {
            let seed = item.seed;
            let feature_lane = item.feature_lane;
            let side_style = match item.lane_side {
                LaneSide::Top => top_style,
                LaneSide::Bottom => bottom_style,
                LaneSide::RegulatoryTop => regulatory_top_style,
                LaneSide::RegulatoryNearBaseline => SideLaneStyle {
                    margin: regulatory_near_baseline_margin,
                    gap: 0.0,
                    height: REGULATORY_FEATURE_HEIGHT,
                },
            };
            let center_y = match item.lane_side {
                LaneSide::Top => {
                    let mut required_clearance =
                        if regulatory_tracks_near_baseline && has_regulatory_features {
                            let regulatory_outer =
                                REGULATORY_BASELINE_MARGIN + REGULATORY_FEATURE_HEIGHT * 0.5;
                            regulatory_outer + side_style.height * 0.5 + 1.0
                        } else {
                            0.0
                        };
                    if let Some(min_clearance) = sequence_feature_clearance {
                        required_clearance =
                            required_clearance.max(min_clearance + side_style.height * 0.5);
                    }
                    self.baseline_y()
                        - side_style.margin.max(required_clearance)
                        - side_style.gap * feature_lane as f32
                }
                LaneSide::Bottom => {
                    self.baseline_y() + side_style.margin + side_style.gap * feature_lane as f32
                }
                LaneSide::RegulatoryTop => {
                    let regulatory_origin = if regulatory_tracks_near_baseline {
                        self.baseline_y()
                    } else {
                        self.baseline_y() - top_regular_extent - regulatory_group_gap
                    };
                    regulatory_origin - side_style.margin - side_style.gap * feature_lane as f32
                }
                LaneSide::RegulatoryNearBaseline => self.baseline_y() - side_style.margin,
            };
            let lane_is_bottom_side = matches!(item.lane_side, LaneSide::Bottom);
            let suppress_introns = !seed.is_junction_array_probe
                && (seed.is_array_track
                    || matches!(item.lane_side, LaneSide::RegulatoryNearBaseline));
            let exon_rects: Vec<Rect> = seed
                .exon_segments
                .iter()
                .map(|(x1, x2)| {
                    Rect::from_min_max(
                        Pos2::new(*x1, center_y - side_style.height / 2.0),
                        Pos2::new(*x2, center_y + side_style.height / 2.0),
                    )
                })
                .collect();
            let exon_length_mod3_cues = seed.exon_length_mod3_cues.clone();
            let rect = if exon_rects.is_empty() {
                let (min_x, max_x) = seed.connector_segments.iter().fold(
                    (f32::INFINITY, f32::NEG_INFINITY),
                    |(min_x, max_x), connector| {
                        (
                            min_x.min(connector.visible_x1),
                            max_x.max(connector.visible_x2),
                        )
                    },
                );
                if !min_x.is_finite() || !max_x.is_finite() || max_x <= min_x {
                    continue;
                }
                let half_h = (side_style.height * 0.2).max(1.5);
                Rect::from_min_max(
                    Pos2::new(min_x, center_y - half_h),
                    Pos2::new(max_x, center_y + half_h),
                )
            } else {
                let mut rect = exon_rects[0];
                for exon_rect in exon_rects.iter().skip(1) {
                    rect = rect.union(*exon_rect);
                }
                rect
            };
            let connector_delta = (side_style.height * 0.42).max(3.0);
            let connector_apex_y = if lane_is_bottom_side {
                center_y + connector_delta
            } else {
                center_y - connector_delta
            };
            let mut intron_connectors: Vec<IntronConnectorPosition> = Vec::new();
            if !suppress_introns {
                for connector in &seed.connector_segments {
                    if let Some(position) = self.visible_intron_connector(
                        connector.start_bp,
                        connector.end_bp,
                        viewport,
                        center_y,
                        connector_apex_y,
                    ) {
                        intron_connectors.push(position);
                    }
                }
            }

            self.features.push(FeaturePosition {
                feature_number: seed.feature_number,
                from: seed.from,
                to: seed.to,
                label: seed.label,
                kind_upper: seed.kind_upper,
                color: seed.color,
                is_regulatory: seed.is_regulatory,
                is_array_track: seed.is_array_track,
                is_junction_array_probe: seed.is_junction_array_probe,
                array_stroke: seed.array_stroke,
                is_mcs: seed.is_mcs,
                is_variation: seed.is_variation,
                is_pointy: seed.is_pointy && !seed.is_regulatory,
                is_reverse: seed.is_reverse,
                rect,
                exon_rects,
                exon_ranges: seed.exon_ranges,
                exon_length_mod3_cues,
                intron_connectors,
            });
        }
    }

    fn get_re_site_for_positon(&self, pos: Pos2) -> Option<RestrictionEnzymePosition> {
        if pos.y < self.plot_rect().top() {
            return None;
        }
        self.restriction_enzyme_sites
            .iter()
            .find(|site| site.contains(pos))
            .cloned()
    }

    pub(super) fn restriction_label_at(&self, pos: Pos2) -> Option<RestrictionEnzymeKey> {
        if pos.y < self.plot_rect().top() {
            return None;
        }
        self.restriction_enzyme_sites
            .iter()
            .rev()
            .find(|site| site.label_contains(pos))
            .map(|site| site.key().clone())
    }

    fn get_clicked_feature(&self, pos: Pos2) -> Option<&FeaturePosition> {
        if pos.y < self.plot_rect().top() {
            return None;
        }
        self.features.iter().find(|feature| feature.contains(pos))
    }

    fn get_clicked_construct_reasoning_overlay(
        &self,
        pos: Pos2,
    ) -> Option<ConstructReasoningOverlayPosition> {
        if pos.y < self.plot_rect().top() {
            return None;
        }
        self.cached_construct_reasoning_overlay_positions
            .iter()
            .cloned()
            .into_iter()
            .find(|overlay| overlay.rect.contains(pos))
    }

    pub fn selected_feature_number(&self) -> Option<usize> {
        self.selected_feature_number
    }

    pub fn hovered_feature_number(&self) -> Option<usize> {
        self.hovered_feature_number
    }

    pub fn hovered_exon_frame_cue(&self) -> Option<HoveredExonFrameCue> {
        self.hovered_exon_frame_cue.clone()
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

    pub fn set_external_labeled_feature_numbers(&mut self, feature_numbers: BTreeSet<usize>) {
        self.external_labeled_feature_numbers = feature_numbers;
    }

    pub fn coordinate_to_basepair(&self, x: f32) -> Result<i64, String> {
        if !self.area.contains(Pos2::new(x, self.baseline_y())) {
            return Err("Coordinate is outside the DNA visualization area.".to_string());
        }
        Ok(self.x_to_bp(x, self.viewport()) as i64)
    }

    pub fn on_hover(&mut self, pointer_state: PointerState) {
        if let Some(pos) = pointer_state.latest_pos() {
            let viewport = self.viewport();
            if self.last_hover_probe_viewport == Some(viewport)
                && self
                    .last_hover_probe_pos
                    .map(|last| {
                        let dx = last.x - pos.x;
                        let dy = last.y - pos.y;
                        dx * dx + dy * dy <= 0.01
                    })
                    .unwrap_or(false)
            {
                return;
            }
            self.last_hover_probe_pos = Some(pos);
            self.last_hover_probe_viewport = Some(viewport);
            let (hovered_feature_number, hovered_exon_frame_cue) =
                if let Some(feature) = self.get_clicked_feature(pos) {
                    (Some(feature.feature_number), feature.exon_frame_cue_at(pos))
                } else {
                    (None, None)
                };
            self.hovered_feature_number = hovered_feature_number;
            self.hovered_exon_frame_cue = hovered_exon_frame_cue;
            self.hovered_reasoning_evidence_id = if self.hovered_feature_number.is_none() {
                self.get_clicked_construct_reasoning_overlay(pos)
                    .map(|overlay| overlay.evidence_id)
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
            self.hovered_feature_number = None;
            self.hovered_exon_frame_cue = None;
            self.hovered_reasoning_evidence_id = None;
            self.hover_enzyme = None;
        }
    }

    pub fn on_click(&mut self, pointer_state: PointerState) {
        if let Some(pos) = pointer_state.latest_pos() {
            if let Some(feature) = self.get_clicked_feature(pos) {
                self.selected_feature_number = Some(feature.feature_number);
                self.selected_enzyme = None;
                self.selected_reasoning_evidence_id = None;
            } else if let Some(overlay) = self.get_clicked_construct_reasoning_overlay(pos) {
                self.selected_feature_number = None;
                self.selected_enzyme = None;
                self.selected_reasoning_evidence_id = Some(overlay.evidence_id);
            } else {
                self.selected_feature_number = None;
                self.selected_reasoning_evidence_id = None;
                self.selected_enzyme = self.get_re_site_for_positon(pos);
            }
        }
    }

    pub fn on_double_click(&mut self, pointer_state: PointerState) {
        if let Ok(mut display) = self.display.write() {
            display.deselect();
        }

        if let Some(pos) = pointer_state.latest_pos() {
            if let Some((feature_number, feature_from, feature_to)) = self
                .get_clicked_feature(pos)
                .map(|feature| (feature.feature_number, feature.from, feature.to))
            {
                self.selected_feature_number = Some(feature_number);
                self.selected_enzyme = None;
                self.selected_reasoning_evidence_id = None;
                let selection = Selection::new(feature_from, feature_to, self.sequence_length);
                if let Ok(mut display) = self.display.write() {
                    display.select(selection);
                }
            } else if let Some(overlay) = self.get_clicked_construct_reasoning_overlay(pos) {
                self.selected_feature_number = None;
                self.selected_enzyme = None;
                self.selected_reasoning_evidence_id = Some(overlay.evidence_id);
                let selection = Selection::new(
                    overlay.start_0based,
                    overlay.end_0based_exclusive,
                    self.sequence_length,
                );
                if let Ok(mut display) = self.display.write() {
                    display.select(selection);
                }
            } else if let Some(re_pos) = self.get_re_site_for_positon(pos) {
                self.selected_feature_number = None;
                self.selected_reasoning_evidence_id = None;
                self.selected_enzyme = Some(re_pos.clone());
                let selection = Selection::new(
                    re_pos.key().from() as usize,
                    re_pos.key().to() as usize,
                    self.sequence_length,
                );
                if let Ok(mut display) = self.display.write() {
                    display.select(selection);
                }
            }
        }
    }

    fn should_draw_backbone(&self, viewport: LinearViewport) -> bool {
        let status = self.sequence_base_render_status(viewport);
        if status.active_mode == SequenceBaseRenderMode::Condensed10Row {
            return false;
        }
        if status.hide_backbone_when_letters_visible && status.bases_visible() {
            return false;
        }
        true
    }

    fn draw_backbone(&self, painter: &egui::Painter, viewport: LinearViewport) {
        if !self.should_draw_backbone(viewport) {
            return;
        }
        let y = self.baseline_y();
        painter.line_segment(
            [
                Pos2::new(self.area.left(), y),
                Pos2::new(self.area.right(), y),
            ],
            Stroke::new(BASELINE_STROKE, Color32::BLACK),
        );
    }

    fn draw_bp_ticks(&self, painter: &egui::Painter, viewport: LinearViewport) {
        if viewport.span == 0 {
            return;
        }
        let show_sequence_bases = self.should_draw_sequence_bases(viewport);
        let draw_tick_marks = !show_sequence_bases || self.should_draw_backbone(viewport);
        let y = self.baseline_y();
        let tick = Self::tick_step(viewport.span);
        let font = FontId {
            size: 9.0,
            family: FontFamily::Monospace,
        };

        let mut pos = if viewport.start == 0 {
            0
        } else {
            ((viewport.start / tick) + 1) * tick
        };
        while pos < viewport.end {
            let x = self.bp_to_x(pos, viewport);
            if draw_tick_marks {
                painter.line_segment(
                    [Pos2::new(x, y - 4.0), Pos2::new(x, y + 4.0)],
                    Stroke::new(1.0_f32, Color32::DARK_GRAY),
                );
            }
            if !show_sequence_bases {
                painter.text(
                    Pos2::new(x, y + 7.0),
                    Align2::CENTER_TOP,
                    pos.to_string(),
                    font.clone(),
                    Color32::DARK_GRAY,
                );
            }
            pos += tick;
        }
    }

    fn should_draw_sequence_bases(&self, viewport: LinearViewport) -> bool {
        self.sequence_base_render_status(viewport).bases_visible()
    }

    fn sequence_base_color(base: u8) -> Color32 {
        match base.to_ascii_uppercase() {
            b'A' => Color32::from_rgb(20, 120, 40),
            b'C' => Color32::from_rgb(20, 80, 170),
            b'G' => Color32::from_rgb(160, 95, 20),
            b'T' | b'U' => Color32::from_rgb(170, 30, 30),
            _ => Color32::DARK_GRAY,
        }
    }

    fn sequence_base_galley_index(base: u8) -> usize {
        match base.to_ascii_uppercase() {
            b'A' => 0,
            b'C' => 1,
            b'G' => 2,
            b'T' | b'U' => 3,
            _ => 4,
        }
    }

    fn draw_base_galley_center_top(
        painter: &egui::Painter,
        x_center: f32,
        y_top: f32,
        galley: Arc<egui::Galley>,
        color: Color32,
    ) {
        let size = galley.size();
        painter.galley(Pos2::new(x_center - size.x * 0.5, y_top), galley, color);
    }

    fn draw_rotated_base_galley(
        painter: &egui::Painter,
        x_center: f32,
        y_top: f32,
        galley: Arc<egui::Galley>,
        color: Color32,
    ) {
        let size = galley.size();
        // Rotate the full glyph box (not symbol substitution) to preserve font fidelity.
        let pivot = Pos2::new(x_center + size.x * 0.5, y_top + size.y);
        painter.add(
            egui::epaint::TextShape::new(pivot, galley, color).with_angle(std::f32::consts::PI),
        );
    }

    fn draw_sequence_bases(&self, painter: &egui::Painter, viewport: LinearViewport) {
        let render_status = self.sequence_base_render_status(viewport);
        if !render_status.bases_visible() {
            return;
        }
        let Some(seq) = self.dna.read().ok().and_then(|dna| {
            dna.get_inclusive_range_safe(viewport.start..=viewport.end.saturating_sub(1))
        }) else {
            return;
        };
        let (
            selection,
            show_double_strand,
            helical_parallel_strands,
            reverse_strand_opacity,
            reverse_strand_upside_down,
            helical_phase_offset_bp,
        ) = self
            .display
            .read()
            .map(|display| {
                (
                    display.map_selection(),
                    display.linear_show_double_strand_bases(),
                    display.linear_helical_parallel_strands(),
                    display.reverse_strand_visual_opacity(),
                    display.linear_reverse_strand_use_upside_down_letters(),
                    display.linear_sequence_helical_phase_offset_bp(),
                )
            })
            .unwrap_or((None, true, true, 0.55, true, 0));
        let use_condensed_helical =
            render_status.active_mode == SequenceBaseRenderMode::Condensed10Row;
        let helical_t = render_status.helical_projection_progress_from_density();
        let helical_visual_t =
            if render_status.active_mode == SequenceBaseRenderMode::ContinuousHelical {
                helical_t.max(HELICAL_MIN_VISUAL_PROGRESS)
            } else {
                0.0
            };
        let px_per_bp = self.area.width().max(1.0) / viewport.span.max(1) as f32;
        let font_size = (px_per_bp * 0.85).clamp(
            SEQUENCE_BASE_TEXT_MIN_FONT_SIZE,
            SEQUENCE_BASE_TEXT_MAX_FONT_SIZE,
        );
        let font = FontId {
            size: font_size,
            family: FontFamily::Monospace,
        };
        let base_galleys = [
            painter.layout_no_wrap("A".to_owned(), font.clone(), Color32::PLACEHOLDER),
            painter.layout_no_wrap("C".to_owned(), font.clone(), Color32::PLACEHOLDER),
            painter.layout_no_wrap("G".to_owned(), font.clone(), Color32::PLACEHOLDER),
            painter.layout_no_wrap("T".to_owned(), font.clone(), Color32::PLACEHOLDER),
            painter.layout_no_wrap("N".to_owned(), font.clone(), Color32::PLACEHOLDER),
        ];
        let baseline = self.baseline_y();
        let strand_half_gap = if show_double_strand {
            CONDENSED_HELICAL_STRAND_GAP * 0.5
        } else {
            0.0
        };
        let forward_y = baseline - font_size - strand_half_gap;
        let reverse_y = baseline + strand_half_gap;
        let condensed_row_step = Self::condensed_row_step(font_size, show_double_strand);
        let condensed_row_top_index = CONDENSED_HELICAL_ROW_COUNT.saturating_sub(1);
        let helical_phase_scale = Self::helical_projection_y_phase_scale(helical_visual_t);
        let continuous_arc_x_offsets = if helical_visual_t > 0.0 && !use_condensed_helical {
            let phase_y_offsets =
                Self::continuous_helical_phase_offsets(font_size, helical_t, helical_phase_scale);
            let representative_bp = viewport.start + viewport.span.saturating_sub(1) / 2;
            let left = Self::sequence_base_boundary_x(
                &self.area,
                viewport,
                representative_bp,
                render_status.active_mode,
                helical_t,
            );
            let right = Self::sequence_base_boundary_x(
                &self.area,
                viewport,
                representative_bp.saturating_add(1),
                render_status.active_mode,
                helical_t,
            );
            let nominal_step = (right - left).abs().max(0.01);
            Self::continuous_helical_arc_x_offsets(nominal_step, &phase_y_offsets)
        } else {
            [0.0; CONDENSED_HELICAL_ROW_COUNT]
        };
        for (offset, base) in seq.iter().enumerate() {
            let bp = viewport.start + offset;
            let x1_projected = Self::sequence_base_boundary_x(
                &self.area,
                viewport,
                bp,
                render_status.active_mode,
                helical_t,
            );
            let x2_projected = Self::sequence_base_boundary_x(
                &self.area,
                viewport,
                bp.saturating_add(1),
                render_status.active_mode,
                helical_t,
            );
            let mut x_center = (x1_projected + x2_projected) * 0.5;
            let (forward_y_bp, reverse_y_bp) = if use_condensed_helical {
                let row_from_bottom =
                    Self::helical_phase_row_from_bottom(bp, helical_phase_offset_bp);
                let row_from_top = condensed_row_top_index.saturating_sub(row_from_bottom);
                let row_offset = row_from_top as f32 * condensed_row_step;
                (forward_y - row_offset, reverse_y + row_offset)
            } else if helical_visual_t > 0.0 {
                let phase_index = Self::continuous_helical_phase_index(bp, helical_phase_offset_bp);
                let phase_angle = Self::continuous_helical_phase_angle(phase_index);
                let pin_endpoint = bp == viewport.start || bp.saturating_add(1) >= viewport.end;
                if !pin_endpoint {
                    x_center += continuous_arc_x_offsets[phase_index];
                }
                let helical_phase = Self::continuous_helical_phase(
                    phase_index,
                    phase_angle,
                    font_size,
                    helical_t,
                    helical_phase_scale,
                );
                Self::continuous_helical_phase_pair(
                    forward_y,
                    reverse_y,
                    helical_phase,
                    helical_parallel_strands,
                )
            } else {
                (forward_y, reverse_y)
            };
            let selection_min_y = forward_y_bp.min(reverse_y_bp) - 1.0;
            let selection_max_y = if show_double_strand {
                forward_y_bp.max(reverse_y_bp) + font_size + 1.0
            } else {
                forward_y_bp + font_size + 1.0
            };
            if let Some(selection) = &selection
                && selection.contains(bp)
            {
                let left = x1_projected.min(x2_projected);
                let right = x1_projected.max(x2_projected).max(left + 1.0);
                painter.rect_filled(
                    Rect::from_min_max(
                        Pos2::new(left, selection_min_y),
                        Pos2::new(right, selection_max_y),
                    ),
                    0.0,
                    Color32::from_gray(230),
                );
            }
            let forward_color = Self::sequence_base_color(*base);
            let forward_galley = base_galleys[Self::sequence_base_galley_index(*base)].clone();
            Self::draw_base_galley_center_top(
                painter,
                x_center,
                forward_y_bp,
                forward_galley,
                forward_color,
            );
            if show_double_strand {
                let complemented_byte = IupacCode::letter_complement(*base).to_ascii_uppercase();
                let reverse_color = Self::sequence_base_color(complemented_byte)
                    .gamma_multiply(reverse_strand_opacity.clamp(0.2, 1.0));
                let reverse_galley =
                    base_galleys[Self::sequence_base_galley_index(complemented_byte)].clone();
                if reverse_strand_upside_down {
                    Self::draw_rotated_base_galley(
                        painter,
                        x_center,
                        reverse_y_bp,
                        reverse_galley,
                        reverse_color,
                    );
                } else {
                    Self::draw_base_galley_center_top(
                        painter,
                        x_center,
                        reverse_y_bp,
                        reverse_galley,
                        reverse_color,
                    );
                }
            }
        }
    }

    fn helical_projection_column_count(span_bp: usize, progress: f32) -> usize {
        if span_bp == 0 {
            return 0;
        }
        let progress = progress.clamp(0.0, 1.0);
        let column_ratio = 1.0 - (1.0 - HELICAL_MIN_COLUMN_RATIO) * progress;
        (span_bp as f32 * column_ratio)
            .ceil()
            .max(1.0)
            .min(span_bp as f32) as usize
    }

    fn continuous_helical_intra_column_spread(progress: f32) -> f32 {
        (1.0 - 0.65 * progress.clamp(0.0, 1.0)).clamp(HELICAL_MIN_INTRA_COLUMN_SPREAD, 1.0)
    }

    fn sequence_base_boundary_x(
        area: &Rect,
        viewport: LinearViewport,
        boundary_bp: usize,
        render_mode: SequenceBaseRenderMode,
        helical_t: f32,
    ) -> f32 {
        if viewport.span == 0 {
            return area.left();
        }
        let bp_offset = boundary_bp
            .saturating_sub(viewport.start)
            .min(viewport.span);
        if render_mode != SequenceBaseRenderMode::ContinuousHelical {
            let frac = bp_offset as f32 / viewport.span as f32;
            return area.left() + frac * area.width();
        }
        let columns = Self::helical_projection_column_count(viewport.span, helical_t);
        if columns == 0 {
            return area.left();
        }
        // Endpoint-anchored compression with sub-column interpolation:
        // avoids hard plateaus where several consecutive bases collapse into the
        // same x-position (which looks crowded and breaks curve smoothness).
        let scaled = bp_offset.saturating_mul(columns);
        let column_boundary = (scaled / viewport.span).min(columns);
        let column_remainder = scaled % viewport.span;
        let remainder_norm = column_remainder as f32 / viewport.span as f32;
        let intra_column_spread = Self::continuous_helical_intra_column_spread(helical_t);
        let smoothed_boundary =
            (column_boundary as f32 + remainder_norm * intra_column_spread).min(columns as f32);
        let frac = smoothed_boundary / columns as f32;
        area.left() + frac * area.width()
    }

    fn helical_phase_row_from_bottom(bp: usize, offset_bp: usize) -> usize {
        bp.wrapping_add(offset_bp) % CONDENSED_HELICAL_ROW_COUNT
    }

    fn continuous_helical_phase_index(bp: usize, offset_bp: usize) -> usize {
        bp.wrapping_add(offset_bp) % CONDENSED_HELICAL_ROW_COUNT
    }

    fn continuous_helical_phase_angle(phase_index: usize) -> f32 {
        (phase_index as f32 / CONDENSED_HELICAL_ROW_COUNT as f32) * std::f32::consts::TAU
    }

    fn helical_projection_y_phase_scale(progress: f32) -> f32 {
        progress.clamp(0.0, 1.0) * HELICAL_MAX_Y_PHASE_SCALE
    }

    fn continuous_helical_phase_offsets(
        font_size: f32,
        helical_t: f32,
        phase_scale: f32,
    ) -> [f32; CONDENSED_HELICAL_ROW_COUNT] {
        let mut ret = [0.0; CONDENSED_HELICAL_ROW_COUNT];
        for (phase_index, slot) in ret.iter_mut().enumerate() {
            let phase_angle = Self::continuous_helical_phase_angle(phase_index);
            *slot = Self::continuous_helical_phase(
                phase_index,
                phase_angle,
                font_size,
                helical_t,
                phase_scale,
            );
        }
        ret
    }

    fn continuous_helical_arc_x_offsets(
        nominal_step: f32,
        phase_y_offsets: &[f32; CONDENSED_HELICAL_ROW_COUNT],
    ) -> [f32; CONDENSED_HELICAL_ROW_COUNT] {
        let mut cumulative = [0.0; CONDENSED_HELICAL_ROW_COUNT + 1];
        let min_dx = (nominal_step * HELICAL_MIN_ARC_DX_RATIO).max(0.01);
        let mut target_distance: f32 = 0.0;
        let mut max_abs_dy: f32 = 0.0;
        for phase_index in 0..CONDENSED_HELICAL_ROW_COUNT {
            let next = (phase_index + 1) % CONDENSED_HELICAL_ROW_COUNT;
            let dy = (phase_y_offsets[next] - phase_y_offsets[phase_index]).abs();
            max_abs_dy = max_abs_dy.max(dy);
            target_distance += (nominal_step * nominal_step + dy * dy).sqrt();
        }
        target_distance /= CONDENSED_HELICAL_ROW_COUNT as f32;
        target_distance = target_distance.max(max_abs_dy + 0.001);

        for phase_index in 0..CONDENSED_HELICAL_ROW_COUNT {
            let next = (phase_index + 1) % CONDENSED_HELICAL_ROW_COUNT;
            let dy = phase_y_offsets[next] - phase_y_offsets[phase_index];
            let dx_sq = (target_distance * target_distance - dy * dy).max(min_dx * min_dx);
            let dx = dx_sq.sqrt();
            cumulative[phase_index + 1] = cumulative[phase_index] + (dx - nominal_step);
        }

        let total_drift = cumulative[CONDENSED_HELICAL_ROW_COUNT];
        let mut offsets = [0.0; CONDENSED_HELICAL_ROW_COUNT];
        for phase_index in 0..CONDENSED_HELICAL_ROW_COUNT {
            let trend = total_drift * (phase_index as f32 / CONDENSED_HELICAL_ROW_COUNT as f32);
            offsets[phase_index] = cumulative[phase_index] - trend;
        }
        let mean = offsets.iter().sum::<f32>() / CONDENSED_HELICAL_ROW_COUNT as f32;
        for offset in offsets.iter_mut() {
            *offset -= mean;
        }
        offsets
    }

    fn continuous_helical_phase_pair(
        forward_y: f32,
        reverse_y: f32,
        helical_phase: f32,
        parallel_strands: bool,
    ) -> (f32, f32) {
        let reverse_phase = if parallel_strands {
            helical_phase
        } else {
            -helical_phase
        };
        (forward_y + helical_phase, reverse_y + reverse_phase)
    }

    fn continuous_helical_phase(
        phase_index: usize,
        phase_angle: f32,
        font_size: f32,
        helical_t: f32,
        phase_scale: f32,
    ) -> f32 {
        // Keep a true oscillating helix for most of the continuous range, then
        // blend late toward a 2-row split as density nears 2x capacity.
        let sine_amp = font_size * phase_scale.max(HELICAL_MIN_Y_PHASE_SCALE);
        let sine_component = phase_angle.sin() * sine_amp;
        let two_row_amp = font_size * (0.55 + 0.45 * helical_t.clamp(0.0, 1.0));
        let two_row_component = if phase_index.is_multiple_of(2) {
            -two_row_amp
        } else {
            two_row_amp
        };
        let blend_to_two_row = ((helical_t.clamp(0.0, 1.0) - HELICAL_TWO_ROW_BLEND_START)
            / (1.0 - HELICAL_TWO_ROW_BLEND_START))
            .clamp(0.0, 1.0)
            .powf(1.25);
        sine_component * (1.0 - blend_to_two_row) + two_row_component * blend_to_two_row
    }

    fn plot_rect(&self) -> Rect {
        let mut plot = self.area;
        if plot.height() >= 2.0 * BASELINE_TOP_PADDING {
            plot.min.y += BASELINE_TOP_PADDING;
        }
        plot
    }

    fn draw_name_and_length(&self, ui: &mut egui::Ui, viewport: LinearViewport) {
        let header = Rect::from_min_max(self.area.min, self.plot_rect().right_top());
        if header.height() == 0.0 || header.width() < 24.0 {
            return;
        }
        let name = self
            .dna
            .read()
            .ok()
            .and_then(|dna| dna.name().clone())
            .unwrap_or_else(|| "<no name>".to_string());
        let length = format!("{} bp", self.sequence_length);
        let range = if viewport.span > 0 && viewport.span < self.sequence_length {
            format!(
                "view {}..{} ({} bp) of {length}",
                viewport.start.saturating_add(1),
                viewport.end,
                viewport.span
            )
        } else {
            length.clone()
        };
        let status = self.sequence_base_render_status(viewport);
        let status_color = match status.active_mode {
            SequenceBaseRenderMode::Condensed10Row => Color32::from_rgb(10, 115, 56),
            SequenceBaseRenderMode::ContinuousHelical => Color32::from_rgb(14, 98, 150),
            SequenceBaseRenderMode::StandardLinear => Color32::from_rgb(80, 80, 80),
            SequenceBaseRenderMode::Off => Color32::from_rgb(150, 30, 30),
        };
        let painter = ui.painter_at(header);
        let row = header.shrink(6.0);
        let mode = format!("DNA MODE: {}", status.active_mode_label());
        let measure = |text: &str| {
            painter.layout_no_wrap(text.to_owned(), FontId::monospace(11.0), Color32::DARK_GRAY)
        };
        // Budget from the right. Keep the length before the mode and elide only the name.
        const GAP: f32 = 12.0;
        const MIN_NAME: f32 = 48.0;
        let mut span = measure(&range);
        if span.size().x + GAP + MIN_NAME > row.width() {
            span = measure(&length);
        }
        let mut right = row.right();
        if span.size().x <= row.width() {
            right -= span.size().x;
            painter.galley(
                Pos2::new(right, row.center().y - span.size().y * 0.5),
                span,
                Color32::DARK_GRAY,
            );
            right -= GAP;
        }
        let badge = painter.layout_no_wrap(mode.clone(), FontId::monospace(10.0), status_color);
        if badge.size().x + GAP + MIN_NAME <= right - row.left() {
            right -= badge.size().x;
            painter.galley(
                Pos2::new(right, row.center().y - badge.size().y * 0.5),
                badge,
                status_color,
            );
            right -= GAP;
        }
        if right - row.left() >= 16.0 {
            let mut job = egui::text::LayoutJob::simple_singleline(
                name.clone(),
                FontId::proportional(13.0),
                Color32::BLACK,
            );
            job.wrap = egui::text::TextWrapping::truncate_at_width(right - row.left());
            let title = painter.layout_job(job);
            painter.galley(
                Pos2::new(row.left(), row.center().y - title.size().y * 0.5),
                title,
                Color32::BLACK,
            );
        }
        ui.interact(
            header,
            ui.next_auto_id().with("linear_map_header"),
            egui::Sense::hover(),
        )
        .on_hover_ui(|ui| {
            ui.strong(name);
            ui.label(range);
            ui.label(format!(
                "{mode} ({}, {})",
                status.route_policy_label(),
                status.mode_setting_label()
            ));
            ui.label(format!(
                "Letters: {} | Compression: {} | Parallel: {}",
                status.sequence_bases_enabled,
                status.helical_enabled,
                status.helical_parallel_strands,
            ));
            ui.label(format!(
                "Reverse opacity: {:.2} | Hide backbone: {} | Backbone: {}",
                status.reverse_strand_opacity,
                status.hide_backbone_when_letters_visible,
                if self.should_draw_backbone(viewport) {
                    "on"
                } else {
                    "off"
                }
            ));
            ui.label(format!(
                "Density: {:.2} | Columns: {:.0} | Glyph: {:.2} px",
                status.density_ratio(),
                status.columns_fit(),
                status.glyph_width_px()
            ));
            ui.label(status.decision_reason_text());
        });
    }

    fn draw_array_color_legend(&self, painter: &egui::Painter) {
        if !self.features.iter().any(|feature| feature.is_array_track) {
            return;
        }
        let origin = Pos2::new(self.area.left() + 6.0, self.area.top() + 26.0);
        let panel = Rect::from_min_size(origin, Vec2::new(422.0, 32.0));
        painter.rect_filled(
            panel,
            4.0,
            Color32::from_rgba_unmultiplied(255, 255, 255, 210),
        );
        painter.rect_stroke(
            panel,
            4.0,
            Stroke::new(0.6_f32, Color32::from_rgba_unmultiplied(80, 80, 80, 70)),
            StrokeKind::Outside,
        );
        painter.text(
            origin + Vec2::new(7.0, 5.0),
            Align2::LEFT_TOP,
            "Array: logFC",
            FontId {
                size: 9.5,
                family: FontFamily::Monospace,
            },
            Color32::from_gray(55),
        );
        let swatches = [
            (Color32::from_rgb(220, 38, 38), "+"),
            (Color32::from_rgb(150, 150, 150), "~0"),
            (Color32::from_rgb(37, 99, 235), "-"),
        ];
        let mut x = origin.x + 92.0;
        for (color, label) in swatches {
            let rect = Rect::from_min_size(Pos2::new(x, origin.y + 7.0), Vec2::new(15.0, 10.0));
            painter.rect_filled(rect, 1.5, color);
            painter.text(
                Pos2::new(x + 19.0, origin.y + 4.0),
                Align2::LEFT_TOP,
                label,
                FontId {
                    size: 9.0,
                    family: FontFamily::Monospace,
                },
                Color32::from_gray(55),
            );
            x += if label == "~0" { 45.0 } else { 32.0 };
        }
        painter.text(
            Pos2::new(origin.x + 218.0, origin.y + 5.0),
            Align2::LEFT_TOP,
            "darker/outlined = stronger or adj.P.Val<=0.05",
            FontId {
                size: 9.0,
                family: FontFamily::Monospace,
            },
            Color32::from_gray(65),
        );
    }

    fn orf_color(frame: i32) -> Option<Color32> {
        match frame {
            -1 => Some(Color32::LIGHT_RED),
            -2 => Some(Color32::LIGHT_GREEN),
            -3 => Some(Color32::LIGHT_BLUE),
            1 => Some(Color32::DARK_RED),
            2 => Some(Color32::DARK_GREEN),
            3 => Some(Color32::DARK_BLUE),
            _ => None,
        }
    }

    fn draw_orf(
        &self,
        painter: &egui::Painter,
        orf: &OpenReadingFrame,
        color: Color32,
        viewport: LinearViewport,
    ) {
        for (start, end_exclusive) in orf.spans_0based(self.sequence_length) {
            let Some((draw_start, draw_end)) =
                Self::range_overlap(start, end_exclusive, viewport.start, viewport.end)
            else {
                continue;
            };

            let x1 = self.bp_to_x(draw_start, viewport);
            let x2 = self.bp_to_x(draw_end, viewport).max(x1 + 1.0);
            let frame_abs = orf.frame().unsigned_abs() as f32;
            let y = if orf.is_reverse() {
                self.baseline_y() + 10.0 + frame_abs * 7.0
            } else {
                self.baseline_y() - 10.0 - frame_abs * 7.0
            };

            let rect = Rect::from_min_max(
                Pos2::new(x1, y - ORF_HEIGHT / 2.0),
                Pos2::new(x2, y + ORF_HEIGHT / 2.0),
            );
            painter.rect_filled(rect, 1.0, color);

            let tip = if orf.is_reverse() {
                Pos2::new(x1 - 5.0, y)
            } else {
                Pos2::new(x2 + 5.0, y)
            };
            let base_x = if orf.is_reverse() { x1 } else { x2 };
            // Do not put a stop-direction arrow at a clipped or split-origin edge.
            let terminal = if orf.is_reverse() {
                draw_start == orf.from() as usize
            } else {
                draw_end == orf.to() as usize + 1
            };
            if terminal {
                painter.add(egui::Shape::convex_polygon(
                    vec![
                        Pos2::new(base_x, y - ORF_HEIGHT / 2.0),
                        tip,
                        Pos2::new(base_x, y + ORF_HEIGHT / 2.0),
                    ],
                    color,
                    Stroke::NONE,
                ));
            }

            let label = format!("ORF {}", orf.frame());
            let label_width = Self::estimate_label_width(&label);
            if (x2 - x1) >= label_width + 6.0 {
                let label_pos = Pos2::new((x1 + x2) / 2.0, y);
                painter.text(
                    label_pos,
                    Align2::CENTER_CENTER,
                    label,
                    FontId {
                        size: 8.0,
                        family: FontFamily::Monospace,
                    },
                    Color32::BLACK,
                );
            }
        }
    }

    fn draw_open_reading_frames(
        &self,
        painter: &egui::Painter,
        viewport: LinearViewport,
        detail: LinearDetailLevel,
    ) {
        if !detail.show_open_reading_frames {
            return;
        }
        let show_orfs = self
            .display
            .read()
            .map(|display| display.show_open_reading_frames_effective())
            .unwrap_or(false);
        if !show_orfs {
            return;
        }
        let Ok(dna) = self.dna.read() else {
            return;
        };
        for orf in dna.open_reading_frames() {
            if let Some(color) = Self::orf_color(orf.frame()) {
                self.draw_orf(painter, orf, color, viewport);
            }
        }
    }

    fn draw_gc_contents(&mut self, painter: &egui::Painter, viewport: LinearViewport) {
        crate::gentle_gui_profile_scope!("RenderDnaLinear::gc_contents");
        let (show_gc, gc_content_bin_size_bp) = self
            .display
            .read()
            .map(|display| (display.show_gc_contents(), display.gc_content_bin_size_bp()))
            .unwrap_or((false, 100));
        if !show_gc {
            return;
        }
        let y1 = self.baseline_y() - 4.0;
        let y2 = y1 + GC_STRIP_HEIGHT;
        let Ok(dna) = self.dna.read() else {
            return;
        };
        let cached_gc_regions = dna.gc_content().regions();
        if Self::can_reuse_cached_gc_contents(
            gc_content_bin_size_bp,
            cached_gc_regions.is_empty(),
            dna.is_empty(),
        ) {
            self.gc_cache_key = None;
        } else {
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
        let gc_regions = if self.gc_cache_key.is_some() {
            self.gc_cache.regions()
        } else {
            cached_gc_regions
        };
        for region in gc_regions {
            let region_end_exclusive = region.to().saturating_add(1).min(self.sequence_length);
            let Some((draw_start, draw_end)) = Self::range_overlap(
                region.from(),
                region_end_exclusive,
                viewport.start,
                viewport.end,
            ) else {
                continue;
            };
            let x1 = self.bp_to_x(draw_start, viewport);
            let x2 = self.bp_to_x(draw_end, viewport).max(x1 + 1.0);
            let color = Color32::from_rgb(
                255 - (region.gc() * 255.0) as u8,
                (region.gc() * 255.0) as u8,
                0,
            );
            painter.rect_filled(
                Rect::from_min_max(Pos2::new(x1, y1), Pos2::new(x2, y2)),
                0.0,
                color,
            );
        }
    }

    fn can_reuse_cached_gc_contents(
        gc_content_bin_size_bp: usize,
        cached_regions_empty: bool,
        sequence_empty: bool,
    ) -> bool {
        gc_content_bin_size_bp == DEFAULT_SECTION_SIZE_BP
            && (!cached_regions_empty || sequence_empty)
    }

    fn draw_methylation_sites(
        &self,
        painter: &egui::Painter,
        viewport: LinearViewport,
        detail: LinearDetailLevel,
    ) {
        let show_methylation = self
            .display
            .read()
            .map(|display| display.show_methylation_sites())
            .unwrap_or(false);
        if !show_methylation {
            return;
        }
        if !detail.show_methylation_sites {
            return;
        }
        let y = self.baseline_y();
        let sites = self
            .dna
            .read()
            .map(|dna| dna.methylation_sites().clone())
            .unwrap_or_default();
        for site in sites.sites() {
            if *site < viewport.start || *site >= viewport.end {
                continue;
            }
            let x = self.bp_to_x(*site, viewport);
            painter.line_segment(
                [Pos2::new(x, y - METHYLATION_TICK), Pos2::new(x, y - 1.0)],
                Stroke::new(1.0_f32, Color32::DARK_RED),
            );
        }
    }

    fn draw_construct_reasoning_overlay(&self, painter: &egui::Painter, viewport: LinearViewport) {
        let show_labels = self.bp_per_px(viewport) <= CONSTRUCT_REASONING_LABEL_MAX_BP_PER_PX;
        for overlay in &self.cached_construct_reasoning_overlay_positions {
            let stroke = if self.selected_reasoning_evidence_id.as_deref()
                == Some(overlay.evidence_id.as_str())
            {
                Stroke::new(2.0_f32, Color32::YELLOW)
            } else if self.hovered_reasoning_evidence_id.as_deref()
                == Some(overlay.evidence_id.as_str())
            {
                Stroke::new(1.6_f32, Color32::WHITE)
            } else {
                overlay.base_stroke
            };
            painter.rect_filled(overlay.rect, 2.5, overlay.fill);
            painter.rect_stroke(overlay.rect, 2.5, stroke, StrokeKind::Inside);
            if !show_labels || overlay.label.is_empty() {
                continue;
            }
            let label_width = Self::estimate_label_width(&overlay.label);
            if overlay.rect.width() + 4.0 < label_width {
                continue;
            }
            painter.text(
                overlay.rect.center(),
                Align2::CENTER_CENTER,
                &overlay.label,
                FontId {
                    size: CONSTRUCT_REASONING_LABEL_FONT_SIZE,
                    family: FontFamily::Monospace,
                },
                Self::feature_label_color(overlay.fill),
            );
        }
    }

    fn draw_features(
        &self,
        painter: &egui::Painter,
        detail: LinearDetailLevel,
        viewport: LinearViewport,
    ) {
        crate::gentle_gui_profile_scope!("RenderDnaLinear::draw_features");
        let (show_features, external_font_size, external_bg_opacity, linked_base) = self
            .display
            .read()
            .map(|display| {
                (
                    display.show_features(),
                    display.linear_external_feature_label_font_size(),
                    display.linear_external_feature_label_background_opacity(),
                    display.sequence_text_selected_base(),
                )
            })
            .unwrap_or((false, FEATURE_EXTERNAL_LABEL_FONT_SIZE, 0.9, None));
        if !show_features {
            return;
        }
        let external_label_height =
            (external_font_size + 5.0).clamp(FEATURE_EXTERNAL_LABEL_HEIGHT, 28.0);
        let external_label_lane_step = (external_font_size + 2.0).clamp(LABEL_ROW_HEIGHT, 24.0);
        let external_bg_alpha = (external_bg_opacity.clamp(0.0, 1.0) * 255.0).round() as u8;

        let mut top_label_lanes: Vec<f32> = vec![];
        let mut bottom_label_lanes: Vec<f32> = vec![];
        let linked_base = linked_base.filter(|bp| (viewport.start..viewport.end).contains(bp));

        for feature in &self.features {
            let selected = self.selected_feature_number == Some(feature.feature_number);
            let hovered = self.hovered_feature_number == Some(feature.feature_number);
            let linked = linked_base.is_some_and(|bp| feature.contains_base(bp));

            for exon_rect in &feature.exon_rects {
                painter.rect_filled(*exon_rect, 1.5, feature.color);
                if let Some(stroke) = feature.array_stroke.filter(|_| feature.is_array_track) {
                    painter.rect_stroke(*exon_rect, 1.5, stroke, StrokeKind::Inside);
                }
            }
            if !feature.is_array_track {
                for (exon_rect, mod3) in feature
                    .exon_rects
                    .iter()
                    .zip(feature.exon_length_mod3_cues.iter())
                {
                    let Some(mod3) = mod3 else {
                        continue;
                    };
                    let stripe_h = (exon_rect.height() * 0.22).clamp(1.5, 3.0);
                    let stripe = Rect::from_min_max(
                        exon_rect.left_top(),
                        Pos2::new(exon_rect.right(), exon_rect.top() + stripe_h),
                    );
                    let cue_color = RenderDna::exon_length_mod3_color(*mod3);
                    painter.rect_filled(stripe, 0.0, cue_color);
                    if *mod3 != 0 && exon_rect.width() >= 8.0 {
                        let slash_x = if *mod3 == 1 {
                            exon_rect.left() + exon_rect.width() * 0.5
                        } else {
                            exon_rect.right() - exon_rect.width().min(12.0) * 0.5
                        };
                        painter.line_segment(
                            [
                                Pos2::new(slash_x - 2.5, exon_rect.bottom() - 1.0),
                                Pos2::new(slash_x + 2.5, exon_rect.top() + 1.0),
                            ],
                            Stroke::new(1.0_f32, cue_color),
                        );
                    }
                }
            }
            if feature.is_mcs && !selected && !hovered {
                let halo_fill = Color32::from_rgba_unmultiplied(
                    feature.color.r(),
                    feature.color.g(),
                    feature.color.b(),
                    28,
                );
                for exon_rect in &feature.exon_rects {
                    painter.rect_filled(exon_rect.expand(2.0), 3.0, halo_fill);
                }
                let stroke = Stroke::new(1.1_f32, feature.color.gamma_multiply(0.75));
                for exon_rect in &feature.exon_rects {
                    painter.rect_stroke(exon_rect.expand(0.5), 2.0, stroke, StrokeKind::Inside);
                }
            }

            if feature.is_pointy {
                let tip_target = if feature.is_reverse {
                    feature.exon_rects.first().copied().unwrap_or(feature.rect)
                } else {
                    feature.exon_rects.last().copied().unwrap_or(feature.rect)
                };
                let tip_x = if feature.is_reverse {
                    tip_target.left()
                } else {
                    tip_target.right()
                };
                let y = tip_target.center().y;
                let h = tip_target.height() / 2.0;
                let tip = if feature.is_reverse {
                    Pos2::new(tip_x - 6.0, y)
                } else {
                    Pos2::new(tip_x + 6.0, y)
                };
                painter.add(egui::Shape::convex_polygon(
                    vec![Pos2::new(tip_x, y - h), tip, Pos2::new(tip_x, y + h)],
                    feature.color,
                    Stroke::NONE,
                ));
            }
            if feature.is_variation {
                let x = feature.rect.center().x;
                let marker_top = feature.rect.top() - VARIATION_MARKER_OVERSHOOT_PX;
                let marker_bottom = feature.rect.bottom() + VARIATION_MARKER_OVERSHOOT_PX;
                painter.line_segment(
                    [Pos2::new(x, marker_top), Pos2::new(x, marker_bottom)],
                    Stroke::new(VARIATION_MARKER_STROKE_WIDTH, feature.color),
                );
                painter.circle_filled(Pos2::new(x, feature.rect.center().y), 2.5, Color32::WHITE);
                painter.circle_stroke(
                    Pos2::new(x, feature.rect.center().y),
                    2.5,
                    Stroke::new(1.5_f32, feature.color),
                );
            }
            let connector_stroke = if feature.is_junction_array_probe {
                Stroke::new(1.3_f32, Color32::from_rgb(124, 58, 237))
            } else {
                Stroke::new(1.0_f32, Color32::DARK_GRAY)
            };
            for connector in &feature.intron_connectors {
                for segment in connector.points().windows(2) {
                    painter.line_segment([segment[0], segment[1]], connector_stroke);
                }
            }

            if selected || linked || hovered {
                let stroke = if selected || linked {
                    Stroke::new(2.0_f32, Color32::YELLOW)
                } else {
                    Stroke::new(1.5_f32, Color32::WHITE)
                };
                for exon_rect in &feature.exon_rects {
                    painter.rect_stroke(exon_rect.expand(1.0), 2.0, stroke, StrokeKind::Inside);
                }
            }

            let is_gene_feature = feature.kind_upper.as_str() == "GENE";
            if feature.is_array_track {
                continue;
            }
            if !Self::should_render_feature_label(detail, &feature.kind_upper, feature.is_mcs) {
                continue;
            }
            if feature.label.trim().is_empty() {
                continue;
            }
            if matches!(feature.kind_upper.as_str(), "MRNA" | "EXON") {
                continue;
            }
            let label_rect = feature
                .exon_rects
                .iter()
                .copied()
                .max_by(|a, b| a.width().total_cmp(&b.width()))
                .unwrap_or(feature.rect);
            if is_gene_feature {
                let text_painter = painter.with_clip_rect(label_rect.shrink2(Vec2::new(1.0, 1.0)));
                text_painter.text(
                    label_rect.center(),
                    Align2::CENTER_CENTER,
                    Self::truncate_label(feature.label.trim(), 128),
                    FontId {
                        size: FEATURE_INLINE_LABEL_FONT_SIZE,
                        family: FontFamily::Monospace,
                    },
                    Self::feature_label_color(feature.color),
                );
                continue;
            }
            let label =
                Self::truncate_label(feature.label.trim(), if feature.is_mcs { 72 } else { 56 });
            if label.is_empty() {
                continue;
            }
            let label_width = Self::estimate_label_width(&label);
            let inline_possible = !feature.is_regulatory
                && label_rect.height()
                    >= if feature.is_mcs {
                        MCS_INLINE_LABEL_FONT_SIZE + 2.0
                    } else {
                        FEATURE_INLINE_LABEL_FONT_SIZE + 2.0
                    }
                && label_rect.width() >= label_width + 4.0;
            let force_external = selected
                || hovered
                || self
                    .external_labeled_feature_numbers
                    .contains(&feature.feature_number)
                || (feature.is_mcs && !inline_possible);
            // Keep gene names visible whenever there is room inside the feature box,
            // even when generic feature labels are suppressed by zoom/detail heuristics.
            if inline_possible && (!force_external || is_gene_feature) {
                let font_size = if feature.is_mcs {
                    MCS_INLINE_LABEL_FONT_SIZE
                } else {
                    FEATURE_INLINE_LABEL_FONT_SIZE
                };
                if feature.is_mcs {
                    let text_size = painter
                        .layout_no_wrap(
                            label.clone(),
                            FontId {
                                size: font_size,
                                family: FontFamily::Monospace,
                            },
                            Color32::from_rgb(24, 24, 24),
                        )
                        .size();
                    let badge_rect = Self::mcs_inline_badge_rect(label_rect, text_size);
                    painter.rect_filled(badge_rect, 5.0, Self::mcs_badge_fill(feature.color));
                    painter.rect_stroke(
                        badge_rect,
                        5.0,
                        Self::mcs_badge_stroke(feature.color),
                        StrokeKind::Inside,
                    );
                }
                let text_painter = painter.with_clip_rect(label_rect.shrink2(Vec2::new(1.0, 1.0)));
                text_painter.text(
                    label_rect.center(),
                    Align2::CENTER_CENTER,
                    &label,
                    FontId {
                        size: font_size,
                        family: FontFamily::Monospace,
                    },
                    if feature.is_mcs {
                        Color32::from_rgb(24, 24, 24)
                    } else {
                        Self::feature_label_color(feature.color)
                    },
                );
                continue;
            }
            if is_gene_feature {
                continue;
            }
            if !force_external {
                continue;
            }

            let place_top = label_rect.center().y <= self.baseline_y();
            let max_width = (self.area.width() - 8.0).max(44.0);
            let label_width = label_width.max(42.0).min(max_width);
            let left_bound = self.area.left() + 2.0;
            let right_bound = self.area.right() - 2.0;
            let mut label_left = label_rect.center().x - label_width * 0.5;
            if label_left < left_bound {
                label_left = left_bound;
            }
            if label_left + label_width > right_bound {
                label_left = (right_bound - label_width).max(left_bound);
            }
            let label_right = (label_left + label_width).min(right_bound);
            let lane = if place_top {
                Self::allocate_lane(&mut top_label_lanes, label_left, label_right, 6.0)
            } else {
                Self::allocate_lane(&mut bottom_label_lanes, label_left, label_right, 6.0)
            };
            let mut label_center_y = if place_top {
                label_rect.top() - 4.0 - external_label_lane_step * lane as f32
            } else {
                label_rect.bottom() + 4.0 + external_label_lane_step * lane as f32
            };
            let min_y = self.area.top() + external_label_height * 0.5;
            let max_y = self.area.bottom() - external_label_height * 0.5;
            label_center_y = label_center_y.clamp(min_y, max_y);
            let label_bg = Rect::from_center_size(
                Pos2::new((label_left + label_right) * 0.5, label_center_y),
                Vec2::new(
                    (label_right - label_left).max(8.0) + 6.0,
                    external_label_height,
                ),
            );
            let connector_x = label_rect
                .center()
                .x
                .clamp(label_bg.left() + 2.0, label_bg.right() - 2.0);
            let connector_from = Pos2::new(
                connector_x,
                if place_top {
                    label_rect.top()
                } else {
                    label_rect.bottom()
                },
            );
            let connector_to = Pos2::new(
                connector_x,
                if place_top {
                    label_bg.bottom()
                } else {
                    label_bg.top()
                },
            );
            painter.line_segment(
                [connector_from, connector_to],
                Stroke::new(
                    if feature.is_mcs { 1.1_f32 } else { 0.8_f32 },
                    feature.color.gamma_multiply(0.75),
                ),
            );
            painter.rect_filled(
                label_bg,
                if feature.is_mcs { 5.0 } else { 2.0 },
                if feature.is_mcs {
                    Self::mcs_badge_fill(feature.color)
                } else {
                    Self::feature_external_label_fill(feature.color, external_bg_alpha, false)
                },
            );
            painter.rect_stroke(
                label_bg,
                if feature.is_mcs { 5.0 } else { 2.0 },
                if feature.is_mcs {
                    Self::mcs_badge_stroke(feature.color)
                } else {
                    Stroke::new(1.0_f32, feature.color.gamma_multiply(0.75))
                },
                StrokeKind::Inside,
            );
            painter.text(
                label_bg.center(),
                Align2::CENTER_CENTER,
                label,
                FontId {
                    size: if feature.is_mcs {
                        external_font_size + MCS_EXTERNAL_LABEL_EXTRA_FONT_SIZE
                    } else {
                        external_font_size
                    },
                    family: FontFamily::Monospace,
                },
                Color32::from_rgb(24, 24, 24),
            );
        }
    }

    fn refresh_restriction_site_presentations(
        &mut self,
        painter: &egui::Painter,
        viewport: LinearViewport,
        detail: LinearDetailLevel,
    ) {
        let display = Arc::clone(&self.display);
        let Ok(display) = display.read() else {
            self.restriction_enzyme_sites.clear();
            self.restriction_site_presentations.clear();
            self.restriction_site_presentation_message = None;
            self.restriction_site_presentation_cache_key = None;
            return;
        };
        let dna = Arc::clone(&self.dna);
        let Ok(dna) = dna.read() else {
            self.restriction_enzyme_sites.clear();
            self.restriction_site_presentations.clear();
            self.restriction_site_presentation_message = None;
            self.restriction_site_presentation_cache_key = None;
            return;
        };
        let cache_key = RestrictionSitePresentationCacheKey {
            viewport,
            area: self.area,
            baseline_y_bits: self.baseline_y().to_bits(),
            detail,
            restriction_generation: dna.restriction_enzyme_group_generation(),
            sequence_length: self.sequence_length,
            display_revision: display.revision(),
        };
        if self.restriction_site_presentation_cache_key.as_ref() == Some(&cache_key) {
            self.restriction_site_presentation_cache_hits = self
                .restriction_site_presentation_cache_hits
                .saturating_add(1);
            return;
        }

        let show_restriction_enzyme_sites = display.show_restriction_enzyme_sites();
        let display_mode = display.restriction_enzyme_display_mode();
        let preferred_restriction_enzymes = display.preferred_restriction_enzymes().to_vec();
        drop(display);

        crate::gentle_gui_profile_scope!(
            "RenderDnaLinear::restriction_site_presentation_cache_miss"
        );
        self.restriction_site_presentation_cache_misses = self
            .restriction_site_presentation_cache_misses
            .saturating_add(1);
        self.restriction_enzyme_sites.clear();
        self.restriction_site_presentations.clear();
        self.restriction_site_presentation_message = None;
        self.restriction_site_presentation_cache_key = Some(cache_key);

        if !show_restriction_enzyme_sites {
            return;
        }
        if !detail.show_restriction_sites {
            self.restriction_site_presentation_message = Some(
                "Restriction sites hidden at this zoom; zoom in to inspect cut sites.".to_string(),
            );
            return;
        }

        let mut visible_groups: Vec<_> = Vec::new();
        let mut total_groups_in_view = 0usize;
        self.refresh_restriction_group_index(&dna);
        drop(dna);
        for entry in self.restriction_group_index_range(viewport) {
            total_groups_in_view = total_groups_in_view.saturating_add(1);
            if DnaDisplay::restriction_group_matches_mode(
                display_mode,
                &preferred_restriction_enzymes,
                &entry.key,
                &entry.names,
            ) {
                visible_groups.push((entry.key.clone(), entry.names.clone()));
            }
        }
        visible_groups.sort_by(|(left, _), (right, _)| left.cmp(right));
        if visible_groups.is_empty() {
            self.restriction_site_presentation_message = Some(
                if total_groups_in_view == 0
                    || matches!(display_mode, RestrictionEnzymeDisplayMode::AllInView)
                {
                    RestrictionEnzymeDisplayMode::AllInView
                        .empty_state_label()
                        .to_string()
                } else {
                    format!(
                        "{} {} total cut sites hidden by the current filter.",
                        display_mode.empty_state_label(),
                        total_groups_in_view
                    )
                },
            );
            return;
        }
        let mut top_label_lanes: Vec<f32> = vec![];
        let mut bottom_label_lanes: Vec<f32> = vec![];

        for (idx, (key, names)) in visible_groups.iter().enumerate() {
            let top_x = self.bp_to_x(self.normalize_pos(key.pos()), viewport);
            let bottom_x = self.bp_to_x(self.normalize_pos(key.mate_pos()), viewport);
            let center_x = (top_x + bottom_x) * 0.5;
            let y = self.baseline_y();
            let group_color = DnaDisplay::restriction_enzyme_group_color(key.number_of_cuts());
            let cut_color = DnaDisplay::restriction_enzyme_geometry_color(key.cut_geometry());
            let tick_rect = Rect::from_min_max(
                Pos2::new(top_x.min(bottom_x) - 3.0, y - 9.0),
                Pos2::new(top_x.max(bottom_x) + 3.0, y + 9.0),
            );
            let (area, hit_areas, label) = if detail.show_restriction_labels {
                let label = names.join(",");
                let label_width = Self::estimate_label_width(&label);
                let label_left = center_x - label_width / 2.0;
                let label_right = center_x + label_width / 2.0;
                let place_top = idx % 2 == 0;
                let label_lane = if place_top {
                    Self::allocate_lane(&mut top_label_lanes, label_left, label_right, 6.0)
                } else {
                    Self::allocate_lane(&mut bottom_label_lanes, label_left, label_right, 6.0)
                };
                let label_y = if place_top {
                    y - RE_LABEL_BASE_OFFSET - LABEL_ROW_HEIGHT * label_lane as f32
                } else {
                    y + RE_LABEL_BASE_OFFSET + LABEL_ROW_HEIGHT * label_lane as f32
                };
                let align = if place_top {
                    Align2::CENTER_BOTTOM
                } else {
                    Align2::CENTER_TOP
                };
                let galley = painter.layout_no_wrap(
                    label,
                    FontId {
                        size: 9.0,
                        family: FontFamily::Monospace,
                    },
                    Color32::PLACEHOLDER,
                );
                let text_rect = align.anchor_size(Pos2::new(center_x, label_y), galley.size());
                let label_rect = text_rect.expand(2.0);
                (
                    label_rect.union(tick_rect),
                    vec![tick_rect, label_rect],
                    Some(RestrictionSiteLabelPresentation {
                        rect: text_rect,
                        galley,
                    }),
                )
            } else {
                (tick_rect, vec![tick_rect], None)
            };
            let mut site = RestrictionEnzymePosition::with_hit_areas(area, key.clone(), hit_areas);
            if let Some(label) = &label {
                site = site.with_label_area(label.rect.expand(2.0));
            }
            self.restriction_enzyme_sites.push(site);
            self.restriction_site_presentations
                .push(RestrictionSitePresentation {
                    top_x,
                    bottom_x,
                    y,
                    group_color,
                    cut_color,
                    label,
                });
        }
    }

    fn draw_restriction_enzyme_sites(
        &mut self,
        painter: &egui::Painter,
        viewport: LinearViewport,
        detail: LinearDetailLevel,
    ) {
        self.refresh_restriction_site_presentations(painter, viewport, detail);

        if let Some(message) = &self.restriction_site_presentation_message {
            painter.text(
                Pos2::new(self.area.left() + 6.0, self.area.bottom() - 6.0),
                Align2::LEFT_BOTTOM,
                message,
                FontId {
                    size: 10.0,
                    family: FontFamily::Monospace,
                },
                Color32::DARK_GRAY,
            );
            return;
        }

        for (site, presentation) in self
            .restriction_enzyme_sites
            .iter()
            .zip(&self.restriction_site_presentations)
        {
            let selected_here = self
                .selected_enzyme
                .as_ref()
                .is_some_and(|selected| selected.key == site.key);
            let cut_color = if selected_here {
                Color32::BLACK
            } else {
                presentation.cut_color
            };
            let stroke_width = if selected_here { 2.0_f32 } else { 1.0_f32 };
            if (presentation.top_x - presentation.bottom_x).abs() < 0.5 {
                painter.line_segment(
                    [
                        Pos2::new(presentation.top_x, presentation.y - 8.0),
                        Pos2::new(presentation.top_x, presentation.y + 8.0),
                    ],
                    Stroke::new(stroke_width, cut_color),
                );
            } else {
                painter.line_segment(
                    [
                        Pos2::new(presentation.top_x, presentation.y - 8.0),
                        Pos2::new(presentation.top_x, presentation.y),
                    ],
                    Stroke::new(stroke_width, cut_color),
                );
                painter.line_segment(
                    [
                        Pos2::new(presentation.top_x, presentation.y),
                        Pos2::new(presentation.bottom_x, presentation.y),
                    ],
                    Stroke::new(stroke_width, cut_color),
                );
                painter.line_segment(
                    [
                        Pos2::new(presentation.bottom_x, presentation.y),
                        Pos2::new(presentation.bottom_x, presentation.y + 8.0),
                    ],
                    Stroke::new(stroke_width, cut_color),
                );
            }

            if self
                .hover_enzyme
                .as_ref()
                .is_some_and(|hovered| hovered.key == site.key)
            {
                painter.rect_filled(site.area, 1.0, Color32::LIGHT_YELLOW);
            }
            if let Some(label) = &presentation.label {
                let label_color = if selected_here {
                    Color32::BLACK
                } else {
                    presentation.group_color
                };
                painter.galley(label.rect.min, Arc::clone(&label.galley), label_color);
            }
        }
    }

    fn draw_kozak_contexts(&mut self, painter: &egui::Painter, viewport: LinearViewport) {
        if viewport.span == 0 || !self.kozak_starts.refresh(&self.dna, &self.display) {
            return;
        }
        let stroke = Stroke::new(2.0, MARKER_COLOR);
        for site in self.kozak_starts.in_span(viewport.start, viewport.end) {
            let y = self.baseline_y() + if site.reverse { 5.0 } else { -5.0 };
            let left = self.bp_to_x(site.context_start.max(viewport.start), viewport);
            let right = self.bp_to_x(site.context_end.min(viewport.end), viewport);
            painter.line_segment([Pos2::new(left, y), Pos2::new(right, y)], stroke);
            if (viewport.start..=viewport.end).contains(&site.entry_boundary) {
                let x = self.bp_to_x(site.entry_boundary, viewport);
                painter.line_segment([Pos2::new(x, y), Pos2::new(x, self.baseline_y())], stroke);
            }
        }
    }

    pub(crate) fn paint_gibson_origin_bands(
        &self,
        painter: &egui::Painter,
        pointer: Option<Pos2>,
        bands: &[crate::render_dna::GibsonOriginBand],
    ) -> Option<usize> {
        if !Self::is_rect_usable(self.area) || self.area.height() < 36.0 {
            return None;
        }
        let viewport = self.viewport();
        let y = self.area.top() + 26.0;
        let mut hovered = None;
        for (index, band) in bands.iter().enumerate() {
            let Some((start, end)) = band.intersection(viewport.start, viewport.end) else { continue };
            let left = self.bp_to_x(start, viewport);
            let right = self.bp_to_x(end, viewport);
            painter.line_segment([Pos2::new(left, y), Pos2::new(right, y)], Stroke::new(4.0, band.color));
            if pointer.is_some_and(|p| (p.y - y).abs() <= 5.0 && left <= p.x && p.x < right) {
                hovered = Some(index);
            }
        }
        hovered
    }

    pub fn render(&mut self, ui: &mut egui::Ui, area: Rect) {
        self.sequence_length = self.dna.read().map(|dna| dna.len()).unwrap_or(0);
        let area_changed = self.area != area;
        self.area = area;
        let viewport = self.viewport();
        let detail = self.detail_level(viewport);
        let layout_needs_recomputing = self.layout_needs_recomputing();

        if (area_changed || layout_needs_recomputing) && Self::is_rect_usable(self.area) {
            self.layout_features(viewport);
            self.layout_was_updated();
            self.last_hover_probe_pos = None;
            self.last_hover_probe_viewport = None;
        }
        if !Self::is_rect_usable(self.area) {
            return;
        }
        self.refresh_construct_reasoning_overlay_positions(viewport);

        self.draw_name_and_length(ui, viewport);
        let painter = ui.painter_at(self.plot_rect());
        self.draw_array_color_legend(&painter);
        self.draw_gc_contents(&painter, viewport);
        self.draw_methylation_sites(&painter, viewport, detail);
        if !self.sequence_base_render_status(viewport).bases_visible()
            && let Some(selection) = self.display.read().ok().and_then(|d| d.map_selection())
        {
            for (from, to) in selection.parts() {
                let from = from.max(viewport.start);
                let to = to.min(viewport.end);
                if from < to {
                    painter.rect_filled(
                        Rect::from_min_max(
                            Pos2::new(self.bp_to_x(from, viewport), self.baseline_y() - 5.0),
                            Pos2::new(self.bp_to_x(to, viewport), self.baseline_y() + 5.0),
                        ),
                        0.0,
                        Color32::LIGHT_GRAY,
                    );
                }
            }
        }
        self.draw_backbone(&painter, viewport);
        self.draw_kozak_contexts(&painter, viewport);
        self.draw_bp_ticks(&painter, viewport);
        self.draw_sequence_bases(&painter, viewport);
        self.draw_open_reading_frames(&painter, viewport, detail);
        self.draw_construct_reasoning_overlay(&painter, viewport);
        self.draw_features(&painter, detail, viewport);
        self.draw_restriction_enzyme_sites(&painter, viewport, detail);
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::enzymes::active_restriction_enzymes;
    use gb_io::seq::Location;

    fn make_test_feature(location: Location) -> Feature {
        make_test_feature_with_kind("mRNA", location)
    }

    fn make_test_feature_with_kind(kind: &str, location: Location) -> Feature {
        Feature {
            kind: kind.to_string().into(),
            location,
            qualifiers: vec![("label".into(), Some("tp73 transcript".to_string()))],
        }
    }

    fn make_array_junction_feature(
        location: Location,
        extra_qualifiers: Vec<(&str, &str)>,
    ) -> Feature {
        let mut qualifiers = vec![
            ("label".into(), Some("junction probe".to_string())),
            ("gentle_track_source".into(), Some("Array".to_string())),
            (
                "gentle_generated".into(),
                Some("microarray_track_projection".to_string()),
            ),
            (
                "gentle_array_probe_type".into(),
                Some("junction".to_string()),
            ),
        ];
        qualifiers.extend(
            extra_qualifiers
                .into_iter()
                .map(|(key, value)| (key.to_string().into(), Some(value.to_string()))),
        );
        Feature {
            kind: "track".into(),
            location,
            qualifiers,
        }
    }

    fn make_array_feature(location: Location) -> Feature {
        Feature {
            kind: "track".into(),
            location,
            qualifiers: vec![
                ("label".into(), Some("array interval".to_string())),
                ("gentle_track_source".into(), Some("Array".to_string())),
                (
                    "gentle_generated".into(),
                    Some("microarray_track_projection".to_string()),
                ),
                ("logFC".into(), Some("1.5".to_string())),
            ],
        }
    }

    fn test_renderer_with_feature(feature: Feature, sequence_len: usize) -> RenderDnaLinear {
        test_renderer_with_features(vec![feature], sequence_len)
    }

    fn test_renderer_with_features(features: Vec<Feature>, sequence_len: usize) -> RenderDnaLinear {
        let mut dna = DNAsequence::from_sequence(&"A".repeat(sequence_len)).expect("valid DNA");
        dna.features_mut().extend(features);
        let dna = Arc::new(RwLock::new(dna));
        let display = Arc::new(RwLock::new(DnaDisplay::default()));
        let mut renderer = RenderDnaLinear::new(dna, display);
        renderer.area = Rect::from_min_max(Pos2::new(0.0, 0.0), Pos2::new(1200.0, 600.0));
        renderer
    }

    fn test_renderer(sequence_len: usize) -> RenderDnaLinear {
        let dna = Arc::new(RwLock::new(
            DNAsequence::from_sequence(&"A".repeat(sequence_len)).expect("valid DNA"),
        ));
        let display = Arc::new(RwLock::new(DnaDisplay::default()));
        let mut renderer = RenderDnaLinear::new(dna, display);
        renderer.area = Rect::from_min_max(Pos2::new(0.0, 0.0), Pos2::new(1200.0, 600.0));
        renderer
    }

    fn test_construct_reasoning_overlay(
        graph_id: &str,
        evidence_id: &str,
        start_0based: usize,
    ) -> ConstructReasoningOverlay {
        ConstructReasoningOverlay {
            graph_id: graph_id.to_string(),
            seq_id: "seq1".to_string(),
            objective_title: "Inspect construct".to_string(),
            objective_goal: "Cache overlay presentation".to_string(),
            evidence: vec![ConstructReasoningOverlaySpan {
                annotation_id: format!("annotation_{evidence_id}"),
                evidence_id: evidence_id.to_string(),
                summary_id: format!("summary_{evidence_id}"),
                summary_title: "Promoter".to_string(),
                summary_subtitle: "Promoter candidate".to_string(),
                summary_candidate_count: 1,
                summary_review_status: "draft".to_string(),
                start_0based,
                end_0based_exclusive: start_0based + 80,
                strand: Some("+".to_string()),
                role: ConstructRole::Promoter,
                evidence_class: EvidenceClass::ReliableAnnotation,
                label: "Promoter".to_string(),
                rationale: String::new(),
                score: None,
                confidence: None,
                context_tags: vec![],
                provenance_kind: String::new(),
                provenance_refs: vec![],
                source_kind: "generated_annotation".to_string(),
                supporting_fact_labels: vec![],
                supporting_decision_titles: vec![],
                transcript_context_status: None,
                effect_tags: vec![],
                editable_status: crate::engine::EditableStatus::Draft,
                warnings: vec![],
                notes: vec![],
            }],
        }
    }

    fn render_test_pass(ctx: &egui::Context, renderer: &mut RenderDnaLinear) {
        ctx.begin_pass(egui::RawInput::default());
        crate::egui_compat::show_central_panel_for_test_context(
            ctx,
            egui::CentralPanel::default(),
            |ui| renderer.render(ui, renderer.area),
        );
        crate::egui_compat::discard_test_pass_output(ctx);
    }

    fn refresh_test_feature_index(renderer: &mut RenderDnaLinear) {
        let dna = Arc::clone(&renderer.dna);
        let dna = dna.read().expect("read test dna");
        renderer.refresh_feature_interval_index(&dna);
    }

    fn refresh_test_restriction_group_index(renderer: &mut RenderDnaLinear) {
        let dna = Arc::clone(&renderer.dna);
        let dna = dna.read().expect("read test dna");
        renderer.refresh_restriction_group_index(&dna);
    }

    #[derive(Debug)]
    struct DeterministicLcg(u64);

    impl DeterministicLcg {
        fn new(seed: u64) -> Self {
            Self(seed)
        }

        fn next_u64(&mut self) -> u64 {
            self.0 = self
                .0
                .wrapping_mul(6_364_136_223_846_793_005)
                .wrapping_add(1_442_695_040_888_963_407);
            self.0
        }

        fn below(&mut self, upper_exclusive: usize) -> usize {
            assert!(upper_exclusive > 0);
            (self.next_u64() % upper_exclusive as u64) as usize
        }
    }

    fn random_non_empty_range(rng: &mut DeterministicLcg, sequence_len: usize) -> (usize, usize) {
        let start = rng.below(sequence_len);
        let end = start + 1 + rng.below(sequence_len - start);
        (start, end)
    }

    fn random_feature_location(
        rng: &mut DeterministicLcg,
        sequence_len: usize,
        ordinal: usize,
    ) -> Location {
        match ordinal % 9 {
            0 => {
                let (start, end) = random_non_empty_range(rng, sequence_len);
                Location::simple_range(start as i64, end as i64)
            }
            1 | 2 => {
                let mut ranges = (0..3)
                    .map(|_| random_non_empty_range(rng, sequence_len))
                    .collect::<Vec<_>>();
                ranges.sort_unstable();
                let joined = Location::Join(
                    ranges
                        .into_iter()
                        .map(|(start, end)| Location::simple_range(start as i64, end as i64))
                        .collect(),
                );
                if ordinal % 9 == 2 {
                    Location::Complement(Box::new(joined))
                } else {
                    joined
                }
            }
            3 => {
                let (start, end) = random_non_empty_range(rng, sequence_len);
                Location::simple_range(end as i64, start as i64)
            }
            4 => {
                let pos = rng.below(sequence_len + 1);
                Location::simple_range(pos as i64, pos as i64)
            }
            5 => Location::simple_range(-(rng.below(32) as i64) - 1, rng.below(32) as i64),
            6 => {
                let start = if ordinal.is_multiple_of(2) {
                    sequence_len.saturating_sub(16)
                } else {
                    sequence_len + rng.below(32)
                };
                Location::simple_range(start as i64, (sequence_len + 1 + rng.below(64)) as i64)
            }
            7 => Location::simple_range(0, (sequence_len + rng.below(64)) as i64),
            _ => Location::Join(Vec::new()),
        }
    }

    fn normalized_feature_bounds(feature: &Feature, sequence_len: usize) -> Option<(usize, usize)> {
        let (raw_start, raw_end) = feature.location.find_bounds().ok()?;
        if raw_start < 0 || raw_end < 0 {
            return None;
        }
        let mut start = raw_start as usize;
        let mut end = raw_end as usize;
        if end < start {
            std::mem::swap(&mut start, &mut end);
        }
        if start >= sequence_len {
            return None;
        }
        end = end.min(sequence_len);
        (end > start).then_some((start, end))
    }

    fn brute_force_feature_overlaps(
        features: &[Feature],
        sequence_len: usize,
        viewport: LinearViewport,
    ) -> Vec<usize> {
        if viewport.end <= viewport.start {
            return Vec::new();
        }
        features
            .iter()
            .enumerate()
            .filter_map(|(feature_idx, feature)| {
                let (start, end) = normalized_feature_bounds(feature, sequence_len)?;
                (start < viewport.end && end > viewport.start).then_some(feature_idx)
            })
            .collect()
    }

    fn test_viewport(start: usize, end: usize) -> LinearViewport {
        LinearViewport {
            start,
            end,
            span: end.saturating_sub(start),
        }
    }

    fn restriction_ready_renderer(sequence: &str) -> RenderDnaLinear {
        let mut dna = DNAsequence::from_sequence(sequence).expect("valid DNA");
        *dna.restriction_enzymes_mut() = active_restriction_enzymes();
        dna.set_max_restriction_enzyme_sites(None);
        dna.update_computed_features();
        let dna = Arc::new(RwLock::new(dna));
        let display = Arc::new(RwLock::new(DnaDisplay::default()));
        let mut renderer = RenderDnaLinear::new(dna, display);
        renderer.area = Rect::from_min_max(Pos2::new(0.0, 0.0), Pos2::new(1200.0, 600.0));
        renderer
    }

    #[test]
    fn feature_interval_index_returns_exact_overlaps_for_viewport() {
        let features = vec![
            make_test_feature(Location::simple_range(10, 20)),
            make_test_feature(Location::simple_range(80, 200)),
            make_test_feature(Location::simple_range(110, 120)),
            make_test_feature(Location::simple_range(150, 180)),
            make_test_feature(Location::Join(vec![
                Location::simple_range(40, 60),
                Location::simple_range(220, 240),
            ])),
            make_test_feature(Location::Complement(Box::new(Location::Join(vec![
                Location::simple_range(300, 320),
                Location::simple_range(360, 380),
            ])))),
        ];
        let mut renderer = test_renderer_with_features(features, 500);
        refresh_test_feature_index(&mut renderer);

        let hits = renderer.feature_indices_overlapping_viewport(LinearViewport {
            start: 100,
            end: 150,
            span: 50,
        });
        assert_eq!(hits, vec![1, 2, 4]);

        let complement_join_hits = renderer.feature_indices_overlapping_viewport(LinearViewport {
            start: 340,
            end: 350,
            span: 10,
        });
        assert_eq!(complement_join_hits, vec![5]);
    }

    #[test]
    fn feature_interval_index_matches_brute_force_oracle() {
        const SEQUENCE_LEN: usize = 1_000;
        const FEATURE_SET_COUNT: usize = 32;
        const RANDOM_FEATURE_COUNT: usize = 72;
        const RANDOM_VIEWPORT_COUNT: usize = 96;

        let mut rng = DeterministicLcg::new(0x5eed_fea7_1a7e_2026);
        let fixed_viewports = [
            test_viewport(0, 0),
            test_viewport(0, 1),
            test_viewport(0, SEQUENCE_LEN),
            test_viewport(SEQUENCE_LEN - 1, SEQUENCE_LEN),
            test_viewport(SEQUENCE_LEN, SEQUENCE_LEN),
            test_viewport(SEQUENCE_LEN, SEQUENCE_LEN + 1),
            test_viewport(50, 100),
            test_viewport(100, 200),
            test_viewport(150, 160),
            test_viewport(199, 201),
            test_viewport(200, 300),
            test_viewport(300, 200),
            test_viewport(50, 350),
        ];

        for feature_set in 0..FEATURE_SET_COUNT {
            let mut features = vec![
                make_test_feature(Location::simple_range(0, SEQUENCE_LEN as i64)),
                make_test_feature(Location::simple_range(0, 1)),
                make_test_feature(Location::simple_range(100, 300)),
                make_test_feature(Location::Join(vec![
                    Location::simple_range(25, 75),
                    Location::simple_range(225, 275),
                ])),
                make_test_feature(Location::Complement(Box::new(Location::Join(vec![
                    Location::simple_range(400, 450),
                    Location::simple_range(600, 650),
                ])))),
                make_test_feature(Location::simple_range(700, 700)),
                make_test_feature(Location::simple_range(-10, 10)),
                make_test_feature(Location::simple_range(
                    SEQUENCE_LEN as i64,
                    SEQUENCE_LEN as i64 + 20,
                )),
            ];
            features.extend((0..RANDOM_FEATURE_COUNT).map(|ordinal| {
                make_test_feature(random_feature_location(
                    &mut rng,
                    SEQUENCE_LEN,
                    feature_set * RANDOM_FEATURE_COUNT + ordinal,
                ))
            }));

            let mut renderer = test_renderer_with_features(features.clone(), SEQUENCE_LEN);
            refresh_test_feature_index(&mut renderer);

            for viewport in fixed_viewports
                .into_iter()
                .chain((0..RANDOM_VIEWPORT_COUNT).map(|_| {
                    let first = rng.below(SEQUENCE_LEN + 101);
                    let second = rng.below(SEQUENCE_LEN + 101);
                    if rng.below(5) == 0 {
                        test_viewport(first, second)
                    } else {
                        test_viewport(first.min(second), first.max(second))
                    }
                }))
            {
                let expected = brute_force_feature_overlaps(&features, SEQUENCE_LEN, viewport);
                let actual = renderer.feature_indices_overlapping_viewport(viewport);
                assert_eq!(
                    actual, expected,
                    "feature-set {feature_set}, viewport [{}, {})",
                    viewport.start, viewport.end
                );
            }
        }
    }

    #[test]
    fn feature_interval_index_obeys_half_open_edges_and_empty_queries() {
        let mut empty_renderer = test_renderer(100);
        refresh_test_feature_index(&mut empty_renderer);
        assert!(
            empty_renderer
                .feature_indices_overlapping_viewport(test_viewport(20, 40))
                .is_empty()
        );
        assert!(
            empty_renderer
                .feature_indices_overlapping_viewport(test_viewport(40, 20))
                .is_empty()
        );

        let mut renderer = test_renderer_with_features(
            vec![make_test_feature(Location::simple_range(10, 20))],
            100,
        );
        refresh_test_feature_index(&mut renderer);
        assert!(
            renderer
                .feature_indices_overlapping_viewport(test_viewport(0, 10))
                .is_empty(),
            "touching the feature start has no overlapping base"
        );
        assert!(
            renderer
                .feature_indices_overlapping_viewport(test_viewport(20, 30))
                .is_empty(),
            "touching the feature end has no overlapping base"
        );
        assert_eq!(
            renderer.feature_indices_overlapping_viewport(test_viewport(9, 11)),
            vec![0]
        );
        assert_eq!(
            renderer.feature_indices_overlapping_viewport(test_viewport(19, 21)),
            vec![0]
        );
    }

    #[test]
    fn feature_mutation_generation_rebuilds_interval_index() {
        let mut renderer = test_renderer_with_features(
            vec![make_test_feature(Location::simple_range(10, 20))],
            200,
        );
        refresh_test_feature_index(&mut renderer);
        let initial_generation = renderer.feature_interval_index.generation;
        assert_eq!(
            renderer.feature_indices_overlapping_viewport(LinearViewport {
                start: 100,
                end: 120,
                span: 20,
            }),
            Vec::<usize>::new()
        );

        {
            let mut dna = renderer.dna.write().expect("write test dna");
            let before = dna.feature_generation();
            dna.features_mut()
                .push(make_test_feature(Location::simple_range(105, 115)));
            assert_ne!(dna.feature_generation(), before);
        }
        refresh_test_feature_index(&mut renderer);

        assert_ne!(
            renderer.feature_interval_index.generation,
            initial_generation
        );
        assert_eq!(
            renderer.feature_indices_overlapping_viewport(LinearViewport {
                start: 100,
                end: 120,
                span: 20,
            }),
            vec![1]
        );
    }

    #[test]
    fn restriction_group_index_ranges_match_viewport_and_generation() {
        let mut renderer = restriction_ready_renderer("AAAAAGAATTCTTTTTTTTTTTTTGAATTC");
        refresh_test_restriction_group_index(&mut renderer);
        assert!(
            !renderer.restriction_group_index.is_empty(),
            "test sequence should have restriction groups"
        );
        let initial_generation = renderer.restriction_group_index_generation;
        let first_pos = renderer.restriction_group_index[0].pos;
        let viewport = LinearViewport {
            start: first_pos,
            end: first_pos.saturating_add(1),
            span: 1,
        };
        let expected = renderer
            .restriction_group_index
            .iter()
            .filter(|entry| entry.pos >= viewport.start && entry.pos < viewport.end)
            .map(|entry| entry.key.clone())
            .collect::<Vec<_>>();
        let hits = renderer
            .restriction_group_index_range(viewport)
            .iter()
            .map(|entry| entry.key.clone())
            .collect::<Vec<_>>();
        assert_eq!(hits, expected);

        {
            let mut dna = renderer.dna.write().expect("write test dna");
            let before = dna.restriction_enzyme_group_generation();
            dna.restriction_enzymes_mut().clear();
            dna.update_computed_features();
            assert_ne!(dna.restriction_enzyme_group_generation(), before);
        }
        refresh_test_restriction_group_index(&mut renderer);
        assert_ne!(
            renderer.restriction_group_index_generation,
            initial_generation
        );
        assert!(renderer.restriction_group_index.is_empty());
    }

    #[test]
    fn restriction_group_index_range_matches_brute_force_oracle() {
        const SEQUENCE_LEN: usize = 1_000;
        const INDEX_COUNT: usize = 32;
        const RANDOM_ENTRY_COUNT: usize = 160;
        const RANDOM_VIEWPORT_COUNT: usize = 128;

        let mut rng = DeterministicLcg::new(0xc011_ec7e_57a7_2026);
        for index_number in 0..INDEX_COUNT {
            let mut renderer = test_renderer(SEQUENCE_LEN);
            renderer.restriction_group_index = (0..RANDOM_ENTRY_COUNT)
                .map(|ordinal| {
                    let pos = match ordinal {
                        0 => 0,
                        1 => SEQUENCE_LEN - 1,
                        _ => rng.below(SEQUENCE_LEN),
                    };
                    RestrictionGroupIndexEntry {
                        pos,
                        key: RestrictionEnzymeKey::new(
                            pos as isize,
                            pos as isize + (ordinal % 3) as isize,
                            ordinal as isize,
                            1,
                            ordinal as isize,
                            ordinal as isize + 1,
                        ),
                        names: vec![format!("enzyme_{ordinal}")],
                    }
                })
                .collect();
            renderer
                .restriction_group_index
                .sort_by(|left, right| left.pos.cmp(&right.pos).then(left.key.cmp(&right.key)));

            let fixed_viewports = [
                test_viewport(0, 0),
                test_viewport(0, 1),
                test_viewport(0, SEQUENCE_LEN),
                test_viewport(SEQUENCE_LEN - 1, SEQUENCE_LEN),
                test_viewport(SEQUENCE_LEN, SEQUENCE_LEN),
                test_viewport(SEQUENCE_LEN, SEQUENCE_LEN + 1),
                test_viewport(250, 250),
                test_viewport(750, 250),
            ];
            for viewport in fixed_viewports
                .into_iter()
                .chain((0..RANDOM_VIEWPORT_COUNT).map(|_| {
                    let first = rng.below(SEQUENCE_LEN + 101);
                    let second = rng.below(SEQUENCE_LEN + 101);
                    if rng.below(5) == 0 {
                        test_viewport(first, second)
                    } else {
                        test_viewport(first.min(second), first.max(second))
                    }
                }))
            {
                let expected = if viewport.end <= viewport.start {
                    Vec::new()
                } else {
                    renderer
                        .restriction_group_index
                        .iter()
                        .filter(|entry| entry.pos >= viewport.start && entry.pos < viewport.end)
                        .map(|entry| (entry.pos, entry.key.clone(), entry.names.clone()))
                        .collect::<Vec<_>>()
                };
                let actual = renderer
                    .restriction_group_index_range(viewport)
                    .iter()
                    .map(|entry| (entry.pos, entry.key.clone(), entry.names.clone()))
                    .collect::<Vec<_>>();
                assert_eq!(
                    actual, expected,
                    "restriction index {index_number}, viewport [{}, {})",
                    viewport.start, viewport.end
                );
            }
        }

        let renderer = test_renderer(SEQUENCE_LEN);
        assert!(
            renderer
                .restriction_group_index_range(test_viewport(0, SEQUENCE_LEN))
                .is_empty()
        );
        assert!(
            renderer
                .restriction_group_index_range(test_viewport(100, 10))
                .is_empty()
        );
    }

    #[test]
    fn restriction_site_presentation_cache_hits_and_invalidates() {
        let mut renderer = restriction_ready_renderer("AAAAAGAATTCTTTTTTTTTTTTTGAATTC");
        let ctx = egui::Context::default();

        render_test_pass(&ctx, &mut renderer);
        assert_eq!(renderer.restriction_site_presentation_cache_misses, 1);
        assert_eq!(renderer.restriction_site_presentation_cache_hits, 0);
        assert!(!renderer.restriction_enzyme_sites.is_empty());
        let initial_sites = renderer.restriction_enzyme_sites.clone();
        let initial_label_galley = renderer
            .restriction_site_presentations
            .iter()
            .find_map(|presentation| presentation.label.as_ref())
            .map(|label| Arc::clone(&label.galley))
            .expect("restriction label galley");

        render_test_pass(&ctx, &mut renderer);
        assert_eq!(renderer.restriction_site_presentation_cache_misses, 1);
        assert_eq!(renderer.restriction_site_presentation_cache_hits, 1);
        assert_eq!(renderer.restriction_enzyme_sites, initial_sites);
        let cached_label_galley = renderer
            .restriction_site_presentations
            .iter()
            .find_map(|presentation| presentation.label.as_ref())
            .map(|label| Arc::clone(&label.galley))
            .expect("cached restriction label galley");
        assert!(Arc::ptr_eq(&initial_label_galley, &cached_label_galley));

        renderer.select_restriction_enzyme(initial_sites.first().cloned());
        render_test_pass(&ctx, &mut renderer);
        assert_eq!(
            renderer.restriction_site_presentation_cache_misses, 1,
            "selection styling must not rebuild restriction geometry"
        );
        assert_eq!(renderer.restriction_site_presentation_cache_hits, 2);

        renderer.area = Rect::from_min_max(Pos2::new(5.0, 5.0), Pos2::new(1205.0, 605.0));
        render_test_pass(&ctx, &mut renderer);
        assert_eq!(renderer.restriction_site_presentation_cache_misses, 2);

        renderer
            .display
            .write()
            .expect("display")
            .set_linear_viewport(1, 20);
        render_test_pass(&ctx, &mut renderer);
        assert_eq!(renderer.restriction_site_presentation_cache_misses, 3);

        renderer
            .display
            .write()
            .expect("display")
            .set_restriction_enzyme_display_mode(RestrictionEnzymeDisplayMode::AllInView);
        render_test_pass(&ctx, &mut renderer);
        assert_eq!(renderer.restriction_site_presentation_cache_misses, 4);

        {
            let mut dna = renderer.dna.write().expect("write test dna");
            let before = dna.restriction_enzyme_group_generation();
            dna.restriction_enzymes_mut().clear();
            dna.update_computed_features();
            assert_ne!(dna.restriction_enzyme_group_generation(), before);
        }
        render_test_pass(&ctx, &mut renderer);
        assert_eq!(renderer.restriction_site_presentation_cache_misses, 5);
        assert!(renderer.restriction_enzyme_sites.is_empty());

        renderer.invalidate_sequence_derived_caches();
        assert!(renderer.restriction_site_presentation_cache_key.is_none());
        render_test_pass(&ctx, &mut renderer);
        assert_eq!(renderer.restriction_site_presentation_cache_misses, 6);
    }

    #[test]
    fn orf_color_uses_static_palette_without_allocation() {
        assert_eq!(RenderDnaLinear::orf_color(-1), Some(Color32::LIGHT_RED));
        assert_eq!(RenderDnaLinear::orf_color(-2), Some(Color32::LIGHT_GREEN));
        assert_eq!(RenderDnaLinear::orf_color(-3), Some(Color32::LIGHT_BLUE));
        assert_eq!(RenderDnaLinear::orf_color(1), Some(Color32::DARK_RED));
        assert_eq!(RenderDnaLinear::orf_color(2), Some(Color32::DARK_GREEN));
        assert_eq!(RenderDnaLinear::orf_color(3), Some(Color32::DARK_BLUE));
        assert_eq!(RenderDnaLinear::orf_color(0), None);
    }

    #[test]
    fn default_gc_bin_can_reuse_precomputed_sequence_gc_content() {
        let mut dna = DNAsequence::from_sequence("AAAAGGGGTTTTCCCC").expect("valid DNA");
        dna.update_computed_features();
        let expected = GcContents::new_from_sequence_with_bin_size(
            dna.forward_bytes(),
            DEFAULT_SECTION_SIZE_BP,
        );

        assert_eq!(dna.gc_content().regions(), expected.regions());
        assert!(RenderDnaLinear::can_reuse_cached_gc_contents(
            DEFAULT_SECTION_SIZE_BP,
            dna.gc_content().regions().is_empty(),
            dna.is_empty(),
        ));
        assert!(!RenderDnaLinear::can_reuse_cached_gc_contents(
            DEFAULT_SECTION_SIZE_BP + 1,
            dna.gc_content().regions().is_empty(),
            dna.is_empty(),
        ));
        assert!(!RenderDnaLinear::can_reuse_cached_gc_contents(
            DEFAULT_SECTION_SIZE_BP,
            true,
            false,
        ));
    }

    #[test]
    fn baseline_respects_linear_vertical_offset() {
        let mut base_renderer = test_renderer(1200);
        let mut shifted_renderer = test_renderer(1200);
        {
            let mut display = shifted_renderer.display.write().expect("display");
            display.set_linear_view_vertical_offset_px(48.0);
        }
        let viewport = LinearViewport {
            start: 0,
            end: 1200,
            span: 1200,
        };
        base_renderer.layout_features(viewport);
        shifted_renderer.layout_features(viewport);
        let delta = shifted_renderer.baseline_y() - base_renderer.baseline_y();
        assert!((delta - 48.0).abs() < 0.01);
    }

    #[test]
    fn baseline_clamps_extreme_vertical_offset_to_keep_dna_visible() {
        let mut renderer = test_renderer(1200);
        {
            let mut display = renderer.display.write().expect("display");
            display.set_linear_view_vertical_offset_px(10_000.0);
        }
        renderer.layout_features(LinearViewport {
            start: 0,
            end: 1200,
            span: 1200,
        });
        let baseline_y = renderer.baseline_y();
        let area = renderer.area;
        assert!(
            baseline_y >= area.top() + BASELINE_VISIBILITY_MARGIN - 0.01,
            "baseline_y={baseline_y} area_top={}",
            area.top()
        );
        assert!(
            baseline_y <= area.bottom() - BASELINE_VISIBILITY_MARGIN + 0.01,
            "baseline_y={baseline_y} area_bottom={}",
            area.bottom()
        );
    }

    #[test]
    fn visible_feature_bounds_are_available_after_layout() {
        let feature = make_test_feature(Location::simple_range(150, 280));
        let mut renderer = test_renderer_with_feature(feature, 1000);
        renderer.layout_features(LinearViewport {
            start: 0,
            end: 1000,
            span: 1000,
        });
        let bounds = renderer.visible_feature_bounds_y();
        assert!(bounds.is_some());
        let (top, bottom) = bounds.expect("bounds");
        assert!(top < bottom);
        assert!(top.is_finite());
        assert!(bottom.is_finite());
    }

    #[test]
    fn selected_feature_bounds_are_available_after_layout() {
        let feature = make_test_feature(Location::simple_range(150, 280));
        let mut renderer = test_renderer_with_feature(feature, 1000);
        renderer.layout_features(LinearViewport {
            start: 0,
            end: 1000,
            span: 1000,
        });
        let bounds = renderer.feature_bounds_y(0);
        assert!(bounds.is_some());
        let (top, bottom) = bounds.expect("feature bounds");
        assert!(top < bottom);
        assert!(top.is_finite());
        assert!(bottom.is_finite());
        assert!(renderer.feature_bounds_y(1).is_none());
    }

    #[test]
    fn construct_reasoning_overlay_positions_follow_strand_near_baseline() {
        let mut renderer = test_renderer(1000);
        {
            let mut display = renderer.display.write().expect("display");
            display.set_construct_reasoning_overlay(Some(ConstructReasoningOverlay {
                graph_id: "graph1".to_string(),
                seq_id: "seq1".to_string(),
                objective_title: "Inspect construct".to_string(),
                objective_goal: "Place spans on-sequence".to_string(),
                evidence: vec![
                    ConstructReasoningOverlaySpan {
                        annotation_id: "annotation_forward_promoter".to_string(),
                        evidence_id: "forward_promoter".to_string(),
                        summary_id: "summary_forward_promoter".to_string(),
                        summary_title: "Promoter".to_string(),
                        summary_subtitle: "Promoter candidate".to_string(),
                        summary_candidate_count: 1,
                        summary_review_status: "draft".to_string(),
                        start_0based: 120,
                        end_0based_exclusive: 210,
                        strand: Some("+".to_string()),
                        role: ConstructRole::Promoter,
                        evidence_class: EvidenceClass::ReliableAnnotation,
                        label: "Promoter".to_string(),
                        rationale: "forward".to_string(),
                        score: None,
                        confidence: Some(0.9),
                        context_tags: vec![],
                        provenance_kind: String::new(),
                        provenance_refs: vec![],
                        source_kind: "generated_annotation".to_string(),
                        supporting_fact_labels: vec![],
                        supporting_decision_titles: vec![],
                        transcript_context_status: None,
                        effect_tags: vec![],
                        editable_status: crate::engine::EditableStatus::Draft,
                        warnings: vec![],
                        notes: vec![],
                    },
                    ConstructReasoningOverlaySpan {
                        annotation_id: "annotation_reverse_tfbs".to_string(),
                        evidence_id: "reverse_tfbs".to_string(),
                        summary_id: "summary_reverse_tfbs".to_string(),
                        summary_title: "TFBS".to_string(),
                        summary_subtitle: "TFBS candidate".to_string(),
                        summary_candidate_count: 1,
                        summary_review_status: "draft".to_string(),
                        start_0based: 360,
                        end_0based_exclusive: 390,
                        strand: Some("-".to_string()),
                        role: ConstructRole::Tfbs,
                        evidence_class: EvidenceClass::SoftHypothesis,
                        label: "TFBS".to_string(),
                        rationale: "reverse".to_string(),
                        score: None,
                        confidence: Some(0.5),
                        context_tags: vec![],
                        provenance_kind: String::new(),
                        provenance_refs: vec![],
                        source_kind: "supporting_annotation".to_string(),
                        supporting_fact_labels: vec![],
                        supporting_decision_titles: vec![],
                        transcript_context_status: None,
                        effect_tags: vec![],
                        editable_status: crate::engine::EditableStatus::Draft,
                        warnings: vec![],
                        notes: vec![],
                    },
                ],
            }));
            display.set_show_construct_reasoning_overlay(true);
        }
        let viewport = LinearViewport {
            start: 0,
            end: 1000,
            span: 1000,
        };
        renderer.layout_features(viewport);
        let positions = renderer.compute_construct_reasoning_overlay_positions(viewport);
        assert_eq!(positions.len(), 2);
        let baseline = renderer.baseline_y();
        let forward = positions
            .iter()
            .find(|position| position.label == "Promoter")
            .expect("forward overlay");
        let reverse = positions
            .iter()
            .find(|position| position.label == "TFBS")
            .expect("reverse overlay");
        assert!(forward.rect.center().y < baseline);
        assert!(reverse.rect.center().y > baseline);
    }

    #[test]
    fn construct_reasoning_overlay_positions_respect_role_and_class_filters() {
        let mut renderer = test_renderer(1000);
        {
            let mut display = renderer.display.write().expect("display");
            display.set_construct_reasoning_overlay(Some(ConstructReasoningOverlay {
                graph_id: "graph1".to_string(),
                seq_id: "seq1".to_string(),
                objective_title: "Inspect construct".to_string(),
                objective_goal: "Filter spans".to_string(),
                evidence: vec![
                    ConstructReasoningOverlaySpan {
                        annotation_id: "annotation_promoter".to_string(),
                        evidence_id: "promoter".to_string(),
                        summary_id: "summary_promoter".to_string(),
                        summary_title: "Promoter".to_string(),
                        summary_subtitle: "Promoter candidate".to_string(),
                        summary_candidate_count: 1,
                        summary_review_status: "draft".to_string(),
                        start_0based: 100,
                        end_0based_exclusive: 160,
                        strand: Some("+".to_string()),
                        role: ConstructRole::Promoter,
                        evidence_class: EvidenceClass::ReliableAnnotation,
                        label: "Promoter".to_string(),
                        rationale: String::new(),
                        score: None,
                        confidence: None,
                        context_tags: vec![],
                        provenance_kind: String::new(),
                        provenance_refs: vec![],
                        source_kind: "generated_annotation".to_string(),
                        supporting_fact_labels: vec![],
                        supporting_decision_titles: vec![],
                        transcript_context_status: None,
                        effect_tags: vec![],
                        editable_status: crate::engine::EditableStatus::Draft,
                        warnings: vec![],
                        notes: vec![],
                    },
                    ConstructReasoningOverlaySpan {
                        annotation_id: "annotation_tfbs".to_string(),
                        evidence_id: "tfbs".to_string(),
                        summary_id: "summary_tfbs".to_string(),
                        summary_title: "TFBS".to_string(),
                        summary_subtitle: "TFBS candidate".to_string(),
                        summary_candidate_count: 1,
                        summary_review_status: "draft".to_string(),
                        start_0based: 220,
                        end_0based_exclusive: 250,
                        strand: Some("+".to_string()),
                        role: ConstructRole::Tfbs,
                        evidence_class: EvidenceClass::SoftHypothesis,
                        label: "TFBS".to_string(),
                        rationale: String::new(),
                        score: None,
                        confidence: None,
                        context_tags: vec![],
                        provenance_kind: String::new(),
                        provenance_refs: vec![],
                        source_kind: "supporting_annotation".to_string(),
                        supporting_fact_labels: vec![],
                        supporting_decision_titles: vec![],
                        transcript_context_status: None,
                        effect_tags: vec![],
                        editable_status: crate::engine::EditableStatus::Draft,
                        warnings: vec![],
                        notes: vec![],
                    },
                ],
            }));
            display.set_show_construct_reasoning_overlay(true);
            display.set_construct_reasoning_role_visible(ConstructRole::Promoter, false);
            display.set_construct_reasoning_evidence_class_visible(
                EvidenceClass::SoftHypothesis,
                false,
            );
        }
        let viewport = LinearViewport {
            start: 0,
            end: 1000,
            span: 1000,
        };
        renderer.layout_features(viewport);
        let positions = renderer.compute_construct_reasoning_overlay_positions(viewport);
        assert!(positions.is_empty());
    }

    #[test]
    fn cached_construct_reasoning_overlay_hit_test_uses_rendered_geometry() {
        let mut renderer = test_renderer(1000);
        {
            let mut display = renderer.display.write().expect("display");
            display.set_construct_reasoning_overlay(Some(ConstructReasoningOverlay {
                graph_id: "graph1".to_string(),
                seq_id: "seq1".to_string(),
                objective_title: "Inspect construct".to_string(),
                objective_goal: "Hit test cached overlay".to_string(),
                evidence: vec![ConstructReasoningOverlaySpan {
                    annotation_id: "annotation_promoter".to_string(),
                    evidence_id: "promoter".to_string(),
                    summary_id: "summary_promoter".to_string(),
                    summary_title: "Promoter".to_string(),
                    summary_subtitle: "Promoter candidate".to_string(),
                    summary_candidate_count: 1,
                    summary_review_status: "draft".to_string(),
                    start_0based: 100,
                    end_0based_exclusive: 180,
                    strand: Some("+".to_string()),
                    role: ConstructRole::Promoter,
                    evidence_class: EvidenceClass::ReliableAnnotation,
                    label: "Promoter".to_string(),
                    rationale: String::new(),
                    score: None,
                    confidence: None,
                    context_tags: vec![],
                    provenance_kind: String::new(),
                    provenance_refs: vec![],
                    source_kind: "generated_annotation".to_string(),
                    supporting_fact_labels: vec![],
                    supporting_decision_titles: vec![],
                    transcript_context_status: None,
                    effect_tags: vec![],
                    editable_status: crate::engine::EditableStatus::Draft,
                    warnings: vec![],
                    notes: vec![],
                }],
            }));
            display.set_show_construct_reasoning_overlay(true);
        }
        let viewport = LinearViewport {
            start: 0,
            end: 1000,
            span: 1000,
        };
        renderer.layout_features(viewport);
        renderer.refresh_construct_reasoning_overlay_positions(viewport);
        let overlay = renderer
            .cached_construct_reasoning_overlay_positions
            .first()
            .cloned()
            .expect("cached overlay");
        let hit = renderer
            .get_clicked_construct_reasoning_overlay(overlay.rect.center())
            .expect("cached hit");
        assert_eq!(hit.evidence_id, "promoter");
    }

    #[test]
    fn construct_reasoning_overlay_presentation_cache_hits_and_invalidates() {
        let mut renderer = test_renderer(1000);
        renderer
            .display
            .write()
            .expect("display")
            .set_construct_reasoning_overlay(Some(test_construct_reasoning_overlay(
                "graph1", "promoter", 100,
            )));
        let viewport = LinearViewport {
            start: 0,
            end: 1000,
            span: 1000,
        };
        renderer.layout_features(viewport);

        renderer.refresh_construct_reasoning_overlay_positions(viewport);
        assert_eq!(
            renderer.construct_reasoning_overlay_presentation_cache_misses,
            1
        );
        assert_eq!(
            renderer.construct_reasoning_overlay_presentation_cache_hits,
            0
        );
        let initial_positions = renderer
            .cached_construct_reasoning_overlay_positions
            .clone();

        renderer.refresh_construct_reasoning_overlay_positions(viewport);
        assert_eq!(
            renderer.construct_reasoning_overlay_presentation_cache_misses,
            1
        );
        assert_eq!(
            renderer.construct_reasoning_overlay_presentation_cache_hits,
            1
        );
        assert_eq!(
            renderer.cached_construct_reasoning_overlay_positions.len(),
            initial_positions.len()
        );

        renderer.select_reasoning_evidence(Some("promoter".to_string()));
        renderer.refresh_construct_reasoning_overlay_positions(viewport);
        assert_eq!(
            renderer.construct_reasoning_overlay_presentation_cache_misses, 1,
            "selection styling must not rebuild overlay geometry"
        );
        assert_eq!(
            renderer.construct_reasoning_overlay_presentation_cache_hits,
            2
        );

        let moved_viewport = LinearViewport {
            start: 50,
            end: 950,
            span: 900,
        };
        renderer.refresh_construct_reasoning_overlay_positions(moved_viewport);
        assert_eq!(
            renderer.construct_reasoning_overlay_presentation_cache_misses,
            2
        );

        renderer.area = Rect::from_min_max(Pos2::new(10.0, 5.0), Pos2::new(1210.0, 605.0));
        renderer.refresh_construct_reasoning_overlay_positions(moved_viewport);
        assert_eq!(
            renderer.construct_reasoning_overlay_presentation_cache_misses,
            3
        );

        renderer
            .display
            .write()
            .expect("display")
            .set_construct_reasoning_overlay(Some(test_construct_reasoning_overlay(
                "graph2",
                "promoter2",
                200,
            )));
        renderer.refresh_construct_reasoning_overlay_positions(moved_viewport);
        assert_eq!(
            renderer.construct_reasoning_overlay_presentation_cache_misses,
            4
        );
        assert_eq!(
            renderer
                .construct_reasoning_overlay_presentation_cache_key
                .as_ref()
                .and_then(|key| key.overlay_graph_id.as_deref()),
            Some("graph2")
        );

        renderer.invalidate_sequence_derived_caches();
        assert!(
            renderer
                .construct_reasoning_overlay_presentation_cache_key
                .is_none()
        );
        renderer.refresh_construct_reasoning_overlay_positions(moved_viewport);
        assert_eq!(
            renderer.construct_reasoning_overlay_presentation_cache_misses,
            5
        );
    }

    #[test]
    fn multipart_join_creates_exon_rects_and_intron_connectors() {
        let feature = make_test_feature(Location::Join(vec![
            Location::simple_range(100, 160),
            Location::simple_range(220, 280),
            Location::simple_range(360, 410),
        ]));
        let mut renderer = test_renderer_with_feature(feature, 1000);
        renderer.layout_features(LinearViewport {
            start: 0,
            end: 1000,
            span: 1000,
        });
        assert_eq!(renderer.features.len(), 1);
        let fp = &renderer.features[0];
        assert_eq!(fp.exon_rects.len(), 3);
        assert_eq!(fp.intron_connectors.len(), 2);
        assert!(fp.exon_rects[0].width() > 0.0);
        assert!(fp.exon_rects[1].left() > fp.exon_rects[0].right());
        for (bp, inside) in [(99, false), (100, true), (159, true), (160, false), (220, true)] {
            assert_eq!(fp.contains_base(bp), inside, "base {bp}");
        }
    }

    #[test]
    fn array_junction_probe_edges_create_split_arms_and_connector() {
        let feature = make_array_junction_feature(
            Location::simple_range(534, 610),
            vec![
                ("junction_start_edge", "3653049"),
                ("junction_stop_edge", "3653126"),
                ("gentle_array_anchor_start_1based", "3652516"),
                ("gentle_array_anchor_end_1based", "3653515"),
                ("gentle_array_anchor_strand", "+"),
            ],
        );
        let mut renderer = test_renderer_with_feature(feature, 1000);
        renderer.layout_features(LinearViewport {
            start: 480,
            end: 660,
            span: 180,
        });

        assert_eq!(renderer.features.len(), 1);
        let fp = &renderer.features[0];
        assert!(fp.is_array_track);
        assert!(fp.is_junction_array_probe);
        assert_eq!(fp.exon_rects.len(), 2);
        assert_eq!(fp.intron_connectors.len(), 1);
        assert_eq!(fp.from, 509);
        assert_eq!(fp.to, 635);
        assert!(fp.exon_rects[0].right() < fp.exon_rects[1].left());
        let connector = &fp.intron_connectors[0];
        let points = connector.points();
        assert!((points[0].x - fp.exon_rects[0].right()).abs() < 0.01);
        assert!((points[2].x - fp.exon_rects[1].left()).abs() < 0.01);
    }

    #[test]
    fn array_junction_probe_without_edges_uses_split_interval_fallback() {
        let feature = make_array_junction_feature(Location::simple_range(200, 260), vec![]);
        let mut renderer = test_renderer_with_feature(feature, 1000);
        renderer.layout_features(LinearViewport {
            start: 150,
            end: 300,
            span: 150,
        });

        assert_eq!(renderer.features.len(), 1);
        let fp = &renderer.features[0];
        assert!(fp.is_array_track);
        assert!(fp.is_junction_array_probe);
        assert_eq!(fp.exon_rects.len(), 2);
        assert_eq!(fp.intron_connectors.len(), 1);
        assert_eq!(fp.from, 200);
        assert_eq!(fp.to, 260);
        assert!(fp.exon_rects[0].right() < fp.exon_rects[1].left());
    }

    #[test]
    fn array_track_joins_coordinate_feature_stack_instead_of_regulatory_ceiling() {
        let transcript = make_test_feature(Location::simple_range(100, 900));
        let array = make_array_feature(Location::simple_range(220, 320));
        let mut renderer = test_renderer_with_features(vec![transcript, array], 1000);
        renderer
            .display
            .write()
            .expect("display")
            .set_linear_show_sequence_bases(false);
        renderer.layout_features(LinearViewport {
            start: 0,
            end: 1000,
            span: 1000,
        });

        let transcript = renderer
            .features
            .iter()
            .find(|feature| feature.kind_upper == "MRNA")
            .expect("transcript feature");
        let array = renderer
            .features
            .iter()
            .find(|feature| feature.is_array_track)
            .expect("array feature");
        assert!(!array.is_regulatory);
        assert!(array.rect.center().y < transcript.rect.center().y);
        let lane_separation = transcript.rect.center().y - array.rect.center().y;
        assert!(
            (MIN_FEATURE_GAP - 0.01..=FEATURE_GAP + 0.01).contains(&lane_separation),
            "array and transcript should occupy adjacent lanes in one stack, separation={lane_separation}"
        );
    }

    #[test]
    fn coding_exon_length_mod3_cues_follow_visible_exon_segments() {
        let feature = make_test_feature(Location::Join(vec![
            Location::simple_range(100, 160),
            Location::simple_range(220, 281),
            Location::simple_range(360, 422),
        ]));
        let mut renderer = test_renderer_with_feature(feature, 1000);
        renderer.layout_features(LinearViewport {
            start: 0,
            end: 1000,
            span: 1000,
        });

        let fp = &renderer.features[0];
        assert_eq!(fp.exon_rects.len(), 3);
        assert_eq!(fp.exon_length_mod3_cues, vec![Some(0), Some(1), Some(2)]);
        let cue = fp
            .exon_frame_cue_at(fp.exon_rects[1].center())
            .expect("hover cue");
        assert_eq!(cue.exon_number, 2);
        assert_eq!(cue.length_mod3, 1);
        assert!(cue.skip_frame_hint.contains("changes coding-frame length"));
    }

    #[test]
    fn non_exon_feature_segments_do_not_get_length_mod3_cues() {
        let feature = make_test_feature_with_kind(
            "gene",
            Location::Join(vec![
                Location::simple_range(100, 160),
                Location::simple_range(220, 281),
            ]),
        );
        let mut renderer = test_renderer_with_feature(feature, 1000);
        renderer.layout_features(LinearViewport {
            start: 0,
            end: 1000,
            span: 1000,
        });

        let fp = &renderer.features[0];
        assert_eq!(fp.exon_length_mod3_cues, vec![None, None]);
    }

    #[test]
    fn complementary_multipart_feature_is_positioned_on_reverse_lane() {
        let feature = make_test_feature(Location::Complement(Box::new(Location::Join(vec![
            Location::simple_range(120, 180),
            Location::simple_range(240, 310),
        ]))));
        let mut renderer = test_renderer_with_feature(feature, 1000);
        renderer.layout_features(LinearViewport {
            start: 0,
            end: 1000,
            span: 1000,
        });
        assert_eq!(renderer.features.len(), 1);
        let fp = &renderer.features[0];
        assert!(fp.is_reverse);
        assert_eq!(fp.exon_rects.len(), 2);
        assert_eq!(fp.intron_connectors.len(), 1);
        let baseline = renderer.baseline_y();
        assert!(fp.rect.center().y > baseline);
    }

    #[test]
    fn reverse_gene_and_mrna_stack_below_baseline_with_gene_nearer_dna() {
        let gene = Feature {
            kind: "gene".into(),
            location: Location::simple_range(120, 310),
            qualifiers: vec![
                ("label".into(), Some("NEG1".to_string())),
                ("strand".into(), Some("-".to_string())),
            ],
        };
        let mrna = Feature {
            kind: "mRNA".into(),
            location: Location::Complement(Box::new(Location::Join(vec![
                Location::simple_range(120, 180),
                Location::simple_range(240, 310),
            ]))),
            qualifiers: vec![("label".into(), Some("TX_NEG".to_string()))],
        };
        let mut renderer = test_renderer_with_features(vec![gene, mrna], 1000);
        renderer.layout_features(LinearViewport {
            start: 0,
            end: 1000,
            span: 1000,
        });
        let baseline = renderer.baseline_y();
        let gene_fp = renderer
            .features
            .iter()
            .find(|feature| feature.kind_upper == "GENE")
            .expect("gene feature");
        let mrna_fp = renderer
            .features
            .iter()
            .find(|feature| feature.kind_upper == "MRNA")
            .expect("mRNA feature");
        assert!(gene_fp.is_reverse);
        assert!(mrna_fp.is_reverse);
        assert!(gene_fp.rect.center().y > baseline);
        assert!(mrna_fp.rect.center().y > baseline);
        assert!(mrna_fp.rect.center().y > gene_fp.rect.center().y);
    }

    #[test]
    fn intron_connector_preserves_true_slope_when_right_exon_is_offscreen() {
        let feature = make_test_feature(Location::Join(vec![
            Location::simple_range(100, 160),
            Location::simple_range(520, 580),
        ]));
        let mut renderer = test_renderer_with_feature(feature, 1000);
        renderer.layout_features(LinearViewport {
            start: 90,
            end: 250,
            span: 160,
        });
        assert_eq!(renderer.features.len(), 1);
        let fp = &renderer.features[0];
        assert_eq!(fp.exon_rects.len(), 1);
        assert_eq!(fp.intron_connectors.len(), 1);
        let connector = &fp.intron_connectors[0];
        let points = connector.points();
        assert_eq!(points.len(), 2, "the true intron midpoint is off-screen");
        assert!((points[0].x - fp.exon_rects[0].right()).abs() < 0.01);
        assert!((points[1].x - renderer.area.right()).abs() < 0.01);
        assert!((points[0].y - fp.exon_rects[0].center().y).abs() < 0.01);
        assert!(
            points[1].y < points[0].y,
            "the visible connector must keep rising toward its off-screen true midpoint"
        );
    }

    #[test]
    fn intron_connector_remains_visible_when_no_exon_is_in_view() {
        let feature = make_test_feature(Location::Join(vec![
            Location::simple_range(100, 160),
            Location::simple_range(840, 900),
        ]));
        let mut renderer = test_renderer_with_feature(feature, 1200);
        renderer.layout_features(LinearViewport {
            start: 300,
            end: 700,
            span: 400,
        });
        assert_eq!(renderer.features.len(), 1);
        let fp = &renderer.features[0];
        assert!(fp.exon_rects.is_empty());
        assert_eq!(fp.intron_connectors.len(), 1);
        let connector = &fp.intron_connectors[0];
        let points = connector.points();
        assert_eq!(points.len(), 3, "the true intron midpoint is visible");
        assert!((points[0].x - renderer.area.left()).abs() < 0.01);
        assert!((points[2].x - renderer.area.right()).abs() < 0.01);
        assert!(points[0].x < points[1].x && points[1].x < points[2].x);
        assert!(points[1].y < points[0].y && points[1].y < points[2].y);
        assert!(
            points[0].y < fp.rect.center().y && points[2].y < fp.rect.center().y,
            "clipped intron endpoints must retain their interpolated lift"
        );
    }

    #[test]
    fn intron_connector_preserves_true_slope_when_left_exon_is_offscreen() {
        let feature = make_test_feature(Location::Join(vec![
            Location::simple_range(100, 160),
            Location::simple_range(520, 580),
        ]));
        let mut renderer = test_renderer_with_feature(feature, 1000);
        renderer.layout_features(LinearViewport {
            start: 450,
            end: 590,
            span: 140,
        });

        let fp = &renderer.features[0];
        assert_eq!(fp.exon_rects.len(), 1);
        let points = fp.intron_connectors[0].points();
        assert_eq!(points.len(), 2, "the true intron midpoint is off-screen");
        assert!((points[0].x - renderer.area.left()).abs() < 0.01);
        assert!((points[1].x - fp.exon_rects[0].left()).abs() < 0.01);
        assert!(points[0].y < points[1].y);
        assert!((points[1].y - fp.exon_rects[0].center().y).abs() < 0.01);
    }

    #[test]
    fn farther_offscreen_exon_produces_shallower_connector_slope() {
        let edge_lift = |next_exon_start: i64| {
            let feature = make_test_feature(Location::Join(vec![
                Location::simple_range(100, 160),
                Location::simple_range(next_exon_start, next_exon_start + 60),
            ]));
            let mut renderer = test_renderer_with_feature(feature, 1200);
            renderer.layout_features(LinearViewport {
                start: 90,
                end: 250,
                span: 160,
            });
            let fp = &renderer.features[0];
            let points = fp.intron_connectors[0].points();
            (fp.exon_rects[0].center().y - points[1].y).abs()
        };

        let near_lift = edge_lift(520);
        let far_lift = edge_lift(920);
        assert!(
            near_lift > far_lift,
            "nearer exon should produce a steeper visible slope ({near_lift} <= {far_lift})"
        );
    }

    #[test]
    fn intron_connector_height_is_continuous_across_pan_boundary() {
        let feature = make_test_feature(Location::Join(vec![
            Location::simple_range(100, 160),
            Location::simple_range(840, 900),
        ]));
        let mut renderer = test_renderer_with_feature(feature, 1200);
        renderer.layout_features(LinearViewport {
            start: 300,
            end: 500,
            span: 200,
        });
        let left_edge_y = *renderer.features[0].intron_connectors[0]
            .points()
            .last()
            .expect("left viewport connector endpoint");

        renderer.layout_features(LinearViewport {
            start: 500,
            end: 700,
            span: 200,
        });
        let right_edge_y = renderer.features[0].intron_connectors[0].points()[0];
        assert!(
            (left_edge_y.y - right_edge_y.y).abs() < 0.01,
            "the true apex height must not jump while panning"
        );
    }

    #[test]
    fn sequence_base_track_auto_mode_switches_with_density() {
        let renderer = test_renderer(1000);
        assert!(renderer.should_draw_sequence_bases(LinearViewport {
            start: 0,
            end: 100,
            span: 100,
        }));
        assert!(renderer.should_draw_sequence_bases(LinearViewport {
            start: 0,
            end: 300,
            span: 300,
        }));
        assert!(renderer.should_draw_sequence_bases(LinearViewport {
            start: 0,
            end: 1000,
            span: 1000,
        }));
        assert!(!renderer.should_draw_sequence_bases(LinearViewport {
            start: 0,
            end: 3000,
            span: 3000,
        }));
    }

    #[test]
    fn sequence_base_track_auto_mode_turns_off_dense_views_when_compression_disabled() {
        let renderer = test_renderer(1000);
        {
            let mut display = renderer.display.write().expect("display");
            display.set_linear_sequence_helical_letters_enabled(false);
            display.set_linear_sequence_letter_layout_mode(
                LinearSequenceLetterLayoutMode::AutoAdaptive,
            );
        }
        assert!(renderer.should_draw_sequence_bases(LinearViewport {
            start: 0,
            end: 100,
            span: 100,
        }));
        assert!(!renderer.should_draw_sequence_bases(LinearViewport {
            start: 0,
            end: 500,
            span: 500,
        }));
    }

    #[test]
    fn sequence_base_track_force_modes_override_auto_policy() {
        let renderer = test_renderer(5000);
        {
            let mut display = renderer.display.write().expect("display");
            display.set_linear_sequence_helical_letters_enabled(false);
            display.set_linear_sequence_letter_layout_mode(
                LinearSequenceLetterLayoutMode::ContinuousHelical,
            );
        }
        assert!(renderer.should_draw_sequence_bases(LinearViewport {
            start: 0,
            end: 3000,
            span: 3000,
        }));
        {
            let mut display = renderer.display.write().expect("display");
            display.set_linear_sequence_letter_layout_mode(
                LinearSequenceLetterLayoutMode::Condensed10Row,
            );
        }
        assert!(renderer.should_draw_sequence_bases(LinearViewport {
            start: 0,
            end: 5000,
            span: 5000,
        }));
    }

    #[test]
    fn sequence_base_track_visibility_flag_overrides_forced_modes() {
        let renderer = test_renderer(5000);
        {
            let mut display = renderer.display.write().expect("display");
            display.set_linear_show_sequence_bases(false);
            display.set_linear_sequence_letter_layout_mode(
                LinearSequenceLetterLayoutMode::Condensed10Row,
            );
        }
        let viewport = LinearViewport {
            start: 0,
            end: 5000,
            span: 5000,
        };
        let status = renderer.sequence_base_render_status(viewport);
        assert!(!status.bases_visible());
        assert!(status.decision_reason_text().contains("disabled"));
        assert!(renderer.should_draw_backbone(viewport));
    }

    #[test]
    fn linear_map_header_omits_build_diagnostics() {
        let renderer = test_renderer(200);
        let ctx = egui::Context::default();
        ctx.begin_pass(egui::RawInput {
            screen_rect: Some(renderer.area),
            ..Default::default()
        });
        crate::egui_compat::show_central_panel_for_test_context(
            &ctx,
            egui::CentralPanel::default(),
            |ui| renderer.draw_name_and_length(ui, test_viewport(0, 200)),
        );
        let output = crate::egui_compat::end_test_pass(&ctx);
        let labels = output
            .shapes
            .iter()
            .filter_map(|shape| match &shape.shape {
                egui::Shape::Text(text) => Some(text.galley.job.text.as_str()),
                _ => None,
            })
            .collect::<Vec<_>>();
        assert!(labels.iter().any(|label| label.contains("200 bp")));
        assert!(labels.iter().any(|label| label.starts_with("DNA MODE:")));
        assert!(labels.iter().all(|label| !label.contains("tiers:")));
    }

    #[test]
    fn linear_map_header_fits_above_both_strands_in_a_short_pane() {
        for (width, span, name) in [
            (468.0, 125, "Synthetic test template"),
            (
                160.0,
                30,
                "Long template name that cannot fit next to the length",
            ),
        ] {
            let mut renderer = test_renderer(125);
            renderer.dna.write().unwrap().set_name(name);
            renderer
                .display
                .write()
                .unwrap()
                .set_linear_viewport(0, span);
            let area = Rect::from_min_size(egui::pos2(16.0, 16.0), egui::vec2(width, 100.0));
            let ctx = egui::Context::default();
            let mut output = ctx.run_ui(egui::RawInput::default(), |ui| renderer.render(ui, area));
            output.textures_delta.clear();
            let mut header = Vec::new();
            let mut bases = Vec::new();
            for item in &output.shapes {
                let egui::Shape::Text(text) = &item.shape else {
                    continue;
                };
                let label = text.galley.job.text.as_str();
                let bounds = text.visual_bounding_rect();
                if label == "A" || label == "T" {
                    bases.push(bounds);
                } else if label == name || label == "125 bp" || label.starts_with("DNA MODE:") {
                    assert!(
                        area.contains_rect(bounds),
                        "{label} outside {area:?}: {bounds:?}"
                    );
                    if label == name {
                        assert_eq!(text.galley.elided, width < 200.0);
                    }
                    header.push(bounds);
                }
                assert!(
                    !label.starts_with("route:")
                        && !label.starts_with("density=")
                        && !label.starts_with("reason:")
                );
            }
            assert_eq!(bases.len(), 2 * span);
            assert_eq!(header.len(), if width < 200.0 { 2 } else { 3 });
            for (index, rect) in header.iter().enumerate() {
                assert!(header[..index].iter().all(|other| !rect.intersects(*other)));
                assert!(bases.iter().all(|base| rect.bottom() < base.top()));
            }
        }
    }

    #[test]
    fn sequence_base_status_exposes_adaptive_routing_metrics() {
        let renderer = test_renderer(2000);
        let status = renderer.sequence_base_render_status(LinearViewport {
            start: 0,
            end: 600,
            span: 600,
        });
        assert_eq!(status.route_policy_label(), "auto");
        assert_eq!(status.mode_setting_label(), "auto-adaptive");
        assert!(status.density_ratio().is_finite());
        assert!(status.columns_fit().is_finite());
        assert!(status.glyph_width_px().is_finite());
        assert!(!status.decision_reason_text().is_empty());
    }

    #[test]
    fn gene_labels_bypass_generic_feature_label_detail_gate() {
        let detail_labels_hidden = LinearDetailLevel {
            show_feature_labels: false,
            show_restriction_sites: true,
            show_restriction_labels: true,
            show_methylation_sites: true,
            show_open_reading_frames: true,
        };
        assert!(RenderDnaLinear::should_render_feature_label(
            detail_labels_hidden,
            "GENE",
            false,
        ));
        assert!(!RenderDnaLinear::should_render_feature_label(
            detail_labels_hidden,
            "CDS",
            false,
        ));
        let detail_labels_shown = LinearDetailLevel {
            show_feature_labels: true,
            ..detail_labels_hidden
        };
        assert!(RenderDnaLinear::should_render_feature_label(
            detail_labels_shown,
            "CDS",
            false,
        ));
    }

    #[test]
    fn mcs_labels_bypass_generic_feature_label_detail_gate() {
        let detail_labels_hidden = LinearDetailLevel {
            show_feature_labels: false,
            show_restriction_sites: true,
            show_restriction_labels: true,
            show_methylation_sites: true,
            show_open_reading_frames: true,
        };
        assert!(RenderDnaLinear::should_render_feature_label(
            detail_labels_hidden,
            "MISC_FEATURE",
            true,
        ));
    }

    #[test]
    fn mcs_inline_badge_rect_is_padded_but_stays_within_feature_box() {
        let label_rect = Rect::from_center_size(Pos2::new(100.0, 50.0), Vec2::new(120.0, 18.0));
        let text_size = Vec2::new(48.0, 10.0);
        let badge = RenderDnaLinear::mcs_inline_badge_rect(label_rect, text_size);
        assert!(badge.width() > text_size.x);
        assert!(badge.height() > text_size.y);
        assert!(label_rect.contains(badge.min));
        assert!(label_rect.contains(badge.max));
    }

    #[test]
    fn narrow_mcs_misc_feature_survives_overview_pruning() {
        let mcs_feature = Feature {
            kind: "misc_feature".into(),
            location: Location::simple_range(1_000, 1_020),
            qualifiers: vec![
                ("label".into(), Some("MCS (pUC19)".to_string())),
                ("mcs_expected_sites".into(), Some("EcoRI,BamHI".to_string())),
            ],
        };
        let generic_misc_feature = Feature {
            kind: "misc_feature".into(),
            location: Location::simple_range(2_000, 2_020),
            qualifiers: vec![("label".into(), Some("generic misc feature".to_string()))],
        };
        let mut renderer =
            test_renderer_with_features(vec![mcs_feature, generic_misc_feature], 50_000);
        renderer.layout_features(LinearViewport {
            start: 0,
            end: 50_000,
            span: 50_000,
        });
        assert_eq!(renderer.features.len(), 1);
        let feature = &renderer.features[0];
        assert!(feature.is_mcs);
        assert_eq!(feature.label, "MCS (pUC19)");
    }

    #[test]
    fn single_base_variation_gets_visible_minimum_width_in_overview() {
        let viewport = LinearViewport {
            start: 0,
            end: 6_001,
            span: 6_001,
        };
        let feature =
            make_test_feature_with_kind("variation", Location::simple_range(3_000, 3_001));
        let mut renderer = test_renderer_with_feature(feature, 6_001);
        renderer.layout_features(viewport);
        assert_eq!(renderer.features.len(), 1);
        let feature = &renderer.features[0];
        assert!(feature.is_variation);
        assert!(feature.rect.width() >= VARIATION_MIN_WIDTH_PX - 0.25);
        let expected_x = renderer.bp_to_x(3_000, viewport);
        assert!((feature.rect.center().x - expected_x).abs() <= VARIATION_MIN_WIDTH_PX);
    }

    #[test]
    fn restriction_label_hover_hit_area_excludes_gap_between_label_and_tick() {
        let mut renderer = restriction_ready_renderer("AAAAAGAATTCTTTTTTTTTTTTT");
        let ctx = egui::Context::default();
        ctx.begin_pass(egui::RawInput::default());
        crate::egui_compat::show_central_panel_for_test_context(
            &ctx,
            egui::CentralPanel::default(),
            |ui| {
                renderer.render(ui, renderer.area);
            },
        );
        crate::egui_compat::discard_test_pass_output(&ctx);

        let site = renderer
            .restriction_enzyme_sites
            .first()
            .expect("restriction site")
            .clone();
        assert_eq!(site.hit_areas.len(), 2);
        assert_eq!(
            renderer
                .restriction_label_at(site.hit_areas[1].center())
                .as_ref(),
            Some(site.key())
        );
        assert!(!site.label_contains(site.hit_areas[0].center()));
        let mut hit_areas = site.hit_areas.clone();
        hit_areas.sort_by(|left, right| left.center().y.total_cmp(&right.center().y));
        let top = hit_areas[0];
        let bottom = hit_areas[1];
        assert!(top.bottom() < bottom.top(), "expected a vertical gap");
        let gap_point = Pos2::new(top.center().x, (top.bottom() + bottom.top()) * 0.5);
        assert!(
            site.area.contains(gap_point),
            "legacy union area should span the gap"
        );
        assert!(
            !site.contains(gap_point),
            "separate restriction hit areas should not treat the inter-label gap as hovered"
        );
        assert!(!site.label_contains(gap_point));
    }

    #[test]
    fn latency_counters_separate_relayout_from_feature_index_rebuild() {
        let mut renderer = test_renderer_with_features(
            vec![make_test_feature(Location::simple_range(10, 20))],
            200,
        );
        renderer
            .display
            .write()
            .unwrap()
            .update_layout_mut()
            .update_all();
        let ctx = egui::Context::default();
        render_test_pass(&ctx, &mut renderer);
        let first = renderer.cache_diagnostics();
        assert_eq!(first.layouts, 1);
        assert_eq!(first.interval_index_builds, 1);
        render_test_pass(&ctx, &mut renderer);
        assert_eq!(renderer.cache_diagnostics().layouts, first.layouts);
        assert_eq!(
            renderer.cache_diagnostics().interval_index_builds,
            first.interval_index_builds
        );

        let resized = renderer.area.shrink2(egui::vec2(20.0, 10.0));
        ctx.begin_pass(egui::RawInput::default());
        crate::egui_compat::show_central_panel_for_test_context(
            &ctx,
            egui::CentralPanel::default(),
            |ui| renderer.render(ui, resized),
        );
        crate::egui_compat::discard_test_pass_output(&ctx);
        assert_eq!(renderer.cache_diagnostics().layouts, first.layouts + 1);
        assert_eq!(
            renderer.cache_diagnostics().interval_index_builds,
            first.interval_index_builds
        );

        renderer
            .dna
            .write()
            .unwrap()
            .features_mut()
            .push(make_test_feature(Location::simple_range(30, 40)));
        renderer
            .display
            .write()
            .unwrap()
            .update_layout_mut()
            .update_all();
        render_test_pass(&ctx, &mut renderer);
        assert_eq!(renderer.cache_diagnostics().layouts, first.layouts + 2);
        assert_eq!(
            renderer.cache_diagnostics().interval_index_builds,
            first.interval_index_builds + 1
        );
    }

    #[test]
    fn custom_gc_bins_are_cached_between_render_passes() {
        let mut renderer = test_renderer(240);
        renderer
            .display
            .write()
            .expect("display")
            .set_gc_content_bin_size_bp(17);
        let ctx = egui::Context::default();
        for _ in 0..2 {
            ctx.begin_pass(egui::RawInput::default());
            crate::egui_compat::show_central_panel_for_test_context(
                &ctx,
                egui::CentralPanel::default(),
                |ui| renderer.render(ui, renderer.area),
            );
            crate::egui_compat::discard_test_pass_output(&ctx);
        }
        assert_eq!(renderer.gc_cache_misses, 1);
        assert!(renderer.gc_cache_hits >= 1);
    }

    #[test]
    fn backbone_can_be_hidden_when_sequence_letters_are_visible() {
        let renderer = test_renderer(5000);
        let viewport = LinearViewport {
            start: 0,
            end: 500,
            span: 500,
        };
        {
            let mut display = renderer.display.write().expect("display");
            display.set_linear_sequence_letter_layout_mode(
                LinearSequenceLetterLayoutMode::StandardLinear,
            );
        }
        assert!(renderer.should_draw_backbone(viewport));
        {
            let mut display = renderer.display.write().expect("display");
            display.set_linear_sequence_base_text_max_view_span_bp(500);
            display.set_linear_hide_backbone_when_sequence_bases_visible(true);
        }
        assert!(!renderer.should_draw_backbone(viewport));
        let wide_viewport = LinearViewport {
            start: 0,
            end: 3000,
            span: 3000,
        };
        {
            let mut display = renderer.display.write().expect("display");
            display.set_linear_sequence_letter_layout_mode(
                LinearSequenceLetterLayoutMode::AutoAdaptive,
            );
            display.set_linear_sequence_helical_letters_enabled(false);
        }
        assert!(renderer.should_draw_backbone(wide_viewport));
    }

    #[test]
    fn helical_projection_column_capacity_scales_to_two_row_target() {
        assert_eq!(
            RenderDnaLinear::helical_projection_column_count(10, 0.0),
            10
        );
        assert_eq!(RenderDnaLinear::helical_projection_column_count(10, 0.5), 8);
        assert_eq!(RenderDnaLinear::helical_projection_column_count(10, 1.0), 5);
        assert!((RenderDnaLinear::helical_projection_y_phase_scale(0.0) - 0.0).abs() < 0.001);
        assert!((RenderDnaLinear::helical_projection_y_phase_scale(1.0) - 0.8).abs() < 0.001);
    }

    #[test]
    fn continuous_helical_projection_keeps_endpoints_at_viewport_edges() {
        let area = Rect::from_min_max(Pos2::new(100.0, 50.0), Pos2::new(900.0, 250.0));
        let viewport = LinearViewport {
            start: 1000,
            end: 1400,
            span: 400,
        };
        let left = RenderDnaLinear::sequence_base_boundary_x(
            &area,
            viewport,
            viewport.start,
            SequenceBaseRenderMode::ContinuousHelical,
            1.0,
        );
        let right = RenderDnaLinear::sequence_base_boundary_x(
            &area,
            viewport,
            viewport.end,
            SequenceBaseRenderMode::ContinuousHelical,
            1.0,
        );
        assert!((left - area.left()).abs() < 0.001);
        assert!((right - area.right()).abs() < 0.001);
    }

    #[test]
    fn continuous_helical_projection_uses_fewer_columns_than_standard() {
        let area = Rect::from_min_max(Pos2::new(0.0, 0.0), Pos2::new(1000.0, 200.0));
        let viewport = LinearViewport {
            start: 0,
            end: 100,
            span: 100,
        };
        let x_std_40 = RenderDnaLinear::sequence_base_boundary_x(
            &area,
            viewport,
            40,
            SequenceBaseRenderMode::StandardLinear,
            1.0,
        );
        let x_hel_40 = RenderDnaLinear::sequence_base_boundary_x(
            &area,
            viewport,
            40,
            SequenceBaseRenderMode::ContinuousHelical,
            1.0,
        );
        let x_std_41 = RenderDnaLinear::sequence_base_boundary_x(
            &area,
            viewport,
            41,
            SequenceBaseRenderMode::StandardLinear,
            1.0,
        );
        let x_hel_41 = RenderDnaLinear::sequence_base_boundary_x(
            &area,
            viewport,
            41,
            SequenceBaseRenderMode::ContinuousHelical,
            1.0,
        );
        assert!(x_hel_40 <= x_std_40);
        assert!((x_hel_41 - x_hel_40) <= (x_std_41 - x_std_40));
    }

    #[test]
    fn continuous_helical_projection_avoids_zero_width_plateaus() {
        let area = Rect::from_min_max(Pos2::new(0.0, 0.0), Pos2::new(1200.0, 300.0));
        let viewport = LinearViewport {
            start: 0,
            end: 326,
            span: 326,
        };
        let helical_t = 0.24;
        let mut zero_or_negative_steps = 0usize;
        for bp in 0..viewport.span {
            let left = RenderDnaLinear::sequence_base_boundary_x(
                &area,
                viewport,
                bp,
                SequenceBaseRenderMode::ContinuousHelical,
                helical_t,
            );
            let right = RenderDnaLinear::sequence_base_boundary_x(
                &area,
                viewport,
                bp + 1,
                SequenceBaseRenderMode::ContinuousHelical,
                helical_t,
            );
            if right <= left {
                zero_or_negative_steps += 1;
            }
        }
        assert_eq!(zero_or_negative_steps, 0);
    }

    #[test]
    fn continuous_helical_phase_pair_supports_parallel_or_mirrored_strands() {
        let (f_parallel, r_parallel) =
            RenderDnaLinear::continuous_helical_phase_pair(10.0, 20.0, 2.5, true);
        assert!((f_parallel - 12.5).abs() < 0.001);
        assert!((r_parallel - 22.5).abs() < 0.001);

        let (f_mirrored, r_mirrored) =
            RenderDnaLinear::continuous_helical_phase_pair(10.0, 20.0, 2.5, false);
        assert!((f_mirrored - 12.5).abs() < 0.001);
        assert!((r_mirrored - 17.5).abs() < 0.001);
    }

    #[test]
    fn continuous_helical_phase_oscillates_and_grows_with_density() {
        let low_index = RenderDnaLinear::continuous_helical_phase_index(0, 0);
        let low_angle = RenderDnaLinear::continuous_helical_phase_angle(low_index);
        let low = RenderDnaLinear::continuous_helical_phase(low_index, low_angle, 12.0, 0.1, 0.3);
        let high_index = RenderDnaLinear::continuous_helical_phase_index(1, 0);
        let high_angle = RenderDnaLinear::continuous_helical_phase_angle(high_index);
        let high =
            RenderDnaLinear::continuous_helical_phase(high_index, high_angle, 12.0, 1.0, 0.8);
        let high_alt_index = RenderDnaLinear::continuous_helical_phase_index(2, 0);
        let high_alt_angle = RenderDnaLinear::continuous_helical_phase_angle(high_alt_index);
        let high_alt = RenderDnaLinear::continuous_helical_phase(
            high_alt_index,
            high_alt_angle,
            12.0,
            1.0,
            0.8,
        );
        assert!(high.abs() > low.abs());
        assert!(high.signum() != high_alt.signum());
    }

    #[test]
    fn continuous_helical_phase_is_not_monotonic_ramp() {
        let values: Vec<f32> = (0..CONDENSED_HELICAL_ROW_COUNT)
            .map(|idx| {
                let angle = RenderDnaLinear::continuous_helical_phase_angle(idx);
                RenderDnaLinear::continuous_helical_phase(idx, angle, 12.0, 0.45, 0.45)
            })
            .collect();
        let monotonic_non_decreasing = values.windows(2).all(|pair| pair[1] >= pair[0]);
        let monotonic_non_increasing = values.windows(2).all(|pair| pair[1] <= pair[0]);
        assert!(!monotonic_non_decreasing);
        assert!(!monotonic_non_increasing);
        assert!(values.iter().any(|value| *value > 0.5));
        assert!(values.iter().any(|value| *value < -0.5));
    }

    #[test]
    fn continuous_helical_arc_offsets_reduce_per_step_distance_variation() {
        let y_offsets = RenderDnaLinear::continuous_helical_phase_offsets(12.0, 0.35, 0.45);
        let nominal_step = 3.2;
        let arc_offsets =
            RenderDnaLinear::continuous_helical_arc_x_offsets(nominal_step, &y_offsets);
        let mut uncorrected_min = f32::MAX;
        let mut uncorrected_max = f32::MIN;
        let mut corrected_min = f32::MAX;
        let mut corrected_max = f32::MIN;
        for phase_index in 0..CONDENSED_HELICAL_ROW_COUNT {
            let next = (phase_index + 1) % CONDENSED_HELICAL_ROW_COUNT;
            let dy = y_offsets[next] - y_offsets[phase_index];
            let dist_uncorrected = (nominal_step * nominal_step + dy * dy).sqrt();
            uncorrected_min = uncorrected_min.min(dist_uncorrected);
            uncorrected_max = uncorrected_max.max(dist_uncorrected);
            let corrected_dx = nominal_step + arc_offsets[next] - arc_offsets[phase_index];
            let dist_corrected = (corrected_dx * corrected_dx + dy * dy).sqrt();
            corrected_min = corrected_min.min(dist_corrected);
            corrected_max = corrected_max.max(dist_corrected);
        }
        let uncorrected_spread = uncorrected_max - uncorrected_min;
        let corrected_spread = corrected_max - corrected_min;
        assert!(corrected_spread < uncorrected_spread * 0.8);
        assert!(arc_offsets.iter().all(|offset| offset.is_finite()));
    }

    #[test]
    fn helical_phase_row_mapping_applies_offset_mod_10() {
        assert_eq!(
            RenderDnaLinear::helical_phase_row_from_bottom(CONDENSED_HELICAL_ROW_COUNT, 0),
            0
        );
        assert_eq!(
            RenderDnaLinear::helical_phase_row_from_bottom(CONDENSED_HELICAL_ROW_COUNT, 3),
            3
        );
        assert_eq!(
            RenderDnaLinear::helical_phase_row_from_bottom(CONDENSED_HELICAL_ROW_COUNT, 9),
            9
        );
        assert_eq!(RenderDnaLinear::helical_phase_row_from_bottom(12, 9), 1);
    }

    #[test]
    fn helical_phase_offset_shifts_seam_without_reordering_rows() {
        let rows_offset_0: Vec<usize> = (0..20)
            .map(|bp| RenderDnaLinear::helical_phase_row_from_bottom(bp, 0))
            .collect();
        let rows_offset_3: Vec<usize> = (0..20)
            .map(|bp| RenderDnaLinear::helical_phase_row_from_bottom(bp, 3))
            .collect();
        let rows_offset_9: Vec<usize> = (0..20)
            .map(|bp| RenderDnaLinear::helical_phase_row_from_bottom(bp, 9))
            .collect();

        assert_eq!(
            rows_offset_0,
            vec![0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 0, 1, 2, 3, 4, 5, 6, 7, 8, 9]
        );
        assert_eq!(rows_offset_3[7], 0);
        assert_eq!(rows_offset_9[1], 0);
        for ((base, shifted_3), shifted_9) in rows_offset_0
            .iter()
            .zip(rows_offset_3.iter())
            .zip(rows_offset_9.iter())
        {
            assert_eq!(*shifted_3, (*base + 3) % CONDENSED_HELICAL_ROW_COUNT);
            assert_eq!(*shifted_9, (*base + 9) % CONDENSED_HELICAL_ROW_COUNT);
        }
    }

    #[test]
    fn condensed_helical_rows_scale_step_with_font_size() {
        let row_step = RenderDnaLinear::condensed_row_step(SEQUENCE_BASE_TEXT_MAX_FONT_SIZE, true);
        assert!(row_step >= SEQUENCE_BASE_TEXT_MAX_FONT_SIZE * CONDENSED_HELICAL_ROW_SPACING_SCALE);
    }

    #[test]
    fn condensed_single_strand_uses_minimum_row_step() {
        let row_step = RenderDnaLinear::condensed_row_step(SEQUENCE_BASE_TEXT_MIN_FONT_SIZE, false);
        assert!(row_step >= CONDENSED_HELICAL_SINGLE_ROW_MIN_STEP);
    }

    #[test]
    fn condensed_layout_reserves_vertical_band_around_baseline() {
        let mut renderer = test_renderer(5000);
        renderer.area = Rect::from_min_max(Pos2::new(0.0, 0.0), Pos2::new(1200.0, 220.0));
        let viewport = LinearViewport {
            start: 0,
            end: 1500,
            span: 1500,
        };
        {
            let mut display = renderer.display.write().expect("display");
            display.set_linear_sequence_base_text_max_view_span_bp(500);
            display.set_linear_sequence_helical_letters_enabled(true);
            display.set_linear_sequence_helical_max_view_span_bp(2000);
            display.set_linear_sequence_letter_layout_mode(
                LinearSequenceLetterLayoutMode::Condensed10Row,
            );
        }
        renderer.layout_features(viewport);
        let half_extent = renderer
            .condensed_helical_text_half_extent(viewport)
            .expect("condensed extent");
        let baseline = renderer.baseline_y();
        let baseline_min = renderer.area.top() + BASELINE_TOP_PADDING + half_extent;
        let baseline_max = renderer.area.bottom() - BASELINE_BOTTOM_PADDING - half_extent;
        if baseline_min <= baseline_max {
            assert!(baseline >= baseline_min - 0.5);
            assert!(baseline <= baseline_max + 0.5);
        } else {
            assert!((baseline - renderer.area.center().y).abs() <= 0.5);
        }
    }

    #[test]
    fn helical_base_letters_reserve_clearance_for_promoter_lane() {
        let feature = make_test_feature_with_kind("promoter", Location::simple_range(120, 260));
        let mut renderer = test_renderer_with_feature(feature, 5000);
        let viewport = LinearViewport {
            start: 0,
            end: 1500,
            span: 1500,
        };
        {
            let mut display = renderer.display.write().expect("display");
            display.set_linear_sequence_base_text_max_view_span_bp(500);
            display.set_linear_sequence_helical_letters_enabled(true);
            display.set_linear_sequence_helical_max_view_span_bp(2000);
            display.set_linear_sequence_letter_layout_mode(
                LinearSequenceLetterLayoutMode::ContinuousHelical,
            );
        }
        renderer.layout_features(viewport);

        assert_eq!(renderer.features.len(), 1);
        let half_extent = renderer
            .sequence_base_text_half_extent(viewport)
            .expect("helical sequence base extent");
        let clearance = renderer.baseline_y() - renderer.features[0].rect.bottom();
        assert!(
            clearance >= half_extent + SEQUENCE_BASE_FEATURE_CLEARANCE_PADDING - 0.5,
            "feature clearance {clearance:.2} should reserve base-letter half extent {half_extent:.2}"
        );
    }

    #[test]
    fn condensed_layout_keeps_reverse_strand_ordered_below_forward_strand() {
        let font_size = SEQUENCE_BASE_TEXT_MAX_FONT_SIZE;
        let strand_half_gap = CONDENSED_HELICAL_STRAND_GAP * 0.5;
        let forward_y = -font_size - strand_half_gap;
        let reverse_y = strand_half_gap;
        let row_step = RenderDnaLinear::condensed_row_step(font_size, true);
        let mut previous_forward: Option<f32> = None;
        let mut previous_reverse: Option<f32> = None;
        for row_from_top in 0..CONDENSED_HELICAL_ROW_COUNT {
            let row_offset = row_from_top as f32 * row_step;
            let forward = forward_y - row_offset;
            let reverse = reverse_y + row_offset;
            assert!(reverse > forward);
            if row_from_top == 0 {
                assert!(
                    (reverse - forward - (font_size + CONDENSED_HELICAL_STRAND_GAP)).abs() < 0.001
                );
            }
            if let Some(prev_forward) = previous_forward {
                assert!((prev_forward - forward - row_step).abs() < 0.001);
            }
            if let Some(prev_reverse) = previous_reverse {
                assert!((reverse - prev_reverse - row_step).abs() < 0.001);
            }
            previous_forward = Some(forward);
            previous_reverse = Some(reverse);
        }
    }

    #[test]
    fn condensed_layout_single_strand_reserves_full_text_band() {
        let feature = make_test_feature(Location::simple_range(120, 260));
        let mut renderer = test_renderer_with_feature(feature, 5000);
        renderer.area = Rect::from_min_max(Pos2::new(0.0, 0.0), Pos2::new(1200.0, 260.0));
        let viewport = LinearViewport {
            start: 0,
            end: 1500,
            span: 1500,
        };
        {
            let mut display = renderer.display.write().expect("display");
            display.set_linear_show_double_strand_bases(false);
            display.set_linear_sequence_base_text_max_view_span_bp(500);
            display.set_linear_sequence_helical_letters_enabled(true);
            display.set_linear_sequence_condensed_max_view_span_bp(2000);
            display.set_linear_sequence_letter_layout_mode(
                LinearSequenceLetterLayoutMode::Condensed10Row,
            );
        }
        renderer.layout_features(viewport);
        let half_extent = renderer
            .condensed_helical_text_half_extent(viewport)
            .expect("condensed extent");
        let minimum_half_extent = (CONDENSED_HELICAL_ROW_COUNT.saturating_sub(1) as f32
            * CONDENSED_HELICAL_SINGLE_ROW_MIN_STEP)
            + SEQUENCE_BASE_TEXT_MIN_FONT_SIZE;
        assert!(half_extent >= minimum_half_extent - 0.5);
        assert_eq!(renderer.features.len(), 1);
        let clearance = renderer.baseline_y() - renderer.features[0].rect.bottom();
        assert!(clearance >= half_extent + CONDENSED_FEATURE_CLEARANCE_PADDING - 0.5);
    }

    #[test]
    fn condensed_helical_layout_replaces_backbone_line_when_bases_are_visible() {
        let renderer = test_renderer(5000);
        let viewport = LinearViewport {
            start: 0,
            end: 1500,
            span: 1500,
        };
        {
            let mut display = renderer.display.write().expect("display");
            display.set_linear_sequence_base_text_max_view_span_bp(500);
            display.set_linear_sequence_helical_letters_enabled(true);
            display.set_linear_sequence_helical_max_view_span_bp(2000);
            display.set_linear_sequence_letter_layout_mode(
                LinearSequenceLetterLayoutMode::Condensed10Row,
            );
            display.set_linear_hide_backbone_when_sequence_bases_visible(false);
        }
        assert!(renderer.should_draw_sequence_bases(viewport));
        assert!(!renderer.should_draw_backbone(viewport));
    }

    #[test]
    fn condensed_layout_pushes_feature_lanes_outward() {
        let feature = make_test_feature(Location::simple_range(120, 260));
        let mut renderer = test_renderer_with_feature(feature, 5000);
        let viewport = LinearViewport {
            start: 0,
            end: 1500,
            span: 1500,
        };
        {
            let mut display = renderer.display.write().expect("display");
            display.set_linear_sequence_base_text_max_view_span_bp(500);
            display.set_linear_sequence_helical_letters_enabled(true);
            display.set_linear_sequence_helical_max_view_span_bp(2000);
            display.set_linear_sequence_letter_layout_mode(
                LinearSequenceLetterLayoutMode::ContinuousHelical,
            );
        }
        renderer.layout_features(viewport);
        assert_eq!(renderer.features.len(), 1);
        let continuous_baseline = renderer.baseline_y();
        let continuous_clearance = continuous_baseline - renderer.features[0].rect.bottom();

        {
            let mut display = renderer.display.write().expect("display");
            display.set_linear_sequence_letter_layout_mode(
                LinearSequenceLetterLayoutMode::Condensed10Row,
            );
        }
        renderer.layout_features(viewport);
        assert_eq!(renderer.features.len(), 1);
        let condensed_baseline = renderer.baseline_y();
        let condensed_clearance = condensed_baseline - renderer.features[0].rect.bottom();

        assert!(condensed_clearance > continuous_clearance);
        assert!(condensed_clearance >= 20.0);
    }

    #[test]
    fn condensed_layout_pushes_reverse_feature_lanes_outward() {
        let feature = make_test_feature(Location::Complement(Box::new(Location::simple_range(
            120, 260,
        ))));
        let mut renderer = test_renderer_with_feature(feature, 5000);
        let viewport = LinearViewport {
            start: 0,
            end: 1500,
            span: 1500,
        };
        {
            let mut display = renderer.display.write().expect("display");
            display.set_linear_sequence_base_text_max_view_span_bp(500);
            display.set_linear_sequence_helical_letters_enabled(true);
            display.set_linear_sequence_helical_max_view_span_bp(2000);
            display.set_linear_sequence_letter_layout_mode(
                LinearSequenceLetterLayoutMode::ContinuousHelical,
            );
        }
        renderer.layout_features(viewport);
        assert_eq!(renderer.features.len(), 1);
        assert!(renderer.features[0].is_reverse);
        let continuous_baseline = renderer.baseline_y();
        let continuous_clearance = renderer.features[0].rect.top() - continuous_baseline;

        {
            let mut display = renderer.display.write().expect("display");
            display.set_linear_sequence_letter_layout_mode(
                LinearSequenceLetterLayoutMode::Condensed10Row,
            );
        }
        renderer.layout_features(viewport);
        assert_eq!(renderer.features.len(), 1);
        let condensed_baseline = renderer.baseline_y();
        let condensed_clearance = renderer.features[0].rect.top() - condensed_baseline;

        assert!(condensed_clearance > continuous_clearance);
        assert!(condensed_clearance >= 20.0);
    }

    #[test]
    fn condensed_layout_pushes_regulatory_near_baseline_lane_outward() {
        let feature =
            make_test_feature_with_kind("regulatory_region", Location::simple_range(120, 260));
        let mut renderer = test_renderer_with_feature(feature, 5000);
        let viewport = LinearViewport {
            start: 0,
            end: 1500,
            span: 1500,
        };
        {
            let mut display = renderer.display.write().expect("display");
            display.set_regulatory_tracks_near_baseline(true);
            display.set_linear_sequence_base_text_max_view_span_bp(500);
            display.set_linear_sequence_helical_letters_enabled(true);
            display.set_linear_sequence_helical_max_view_span_bp(2000);
            display.set_linear_sequence_letter_layout_mode(
                LinearSequenceLetterLayoutMode::ContinuousHelical,
            );
        }
        renderer.layout_features(viewport);
        assert_eq!(renderer.features.len(), 1);
        assert!(renderer.features[0].is_regulatory);
        let continuous_baseline = renderer.baseline_y();
        let continuous_clearance = continuous_baseline - renderer.features[0].rect.bottom();

        {
            let mut display = renderer.display.write().expect("display");
            display.set_linear_sequence_letter_layout_mode(
                LinearSequenceLetterLayoutMode::Condensed10Row,
            );
        }
        renderer.layout_features(viewport);
        assert_eq!(renderer.features.len(), 1);
        let condensed_baseline = renderer.baseline_y();
        let condensed_clearance = condensed_baseline - renderer.features[0].rect.bottom();

        assert!(condensed_clearance > continuous_clearance);
        assert!(condensed_clearance >= 12.0);
    }
}
