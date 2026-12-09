//! Shared DNA rendering entry points and unified renderer facade.
//!
//! This module provides the central `RenderDna` enum that serves as the primary
//! interface for rendering DNA sequences in GENtle's GUI. It abstracts over the
//! concrete renderer implementations (`RenderDnaLinear` and `RenderDnaCircular`)
//! to provide a unified API for sequence visualization, interaction, and state queries.
//!
//! ## Core Responsibilities
//!
//! - **Renderer Dispatch**: Automatically selects between linear and circular renderer
//!   based on the underlying `DNAsequence` topology. The `RenderDna::new()` constructor
//!   inspects `dna.is_circular()` and instantiates the appropriate variant.
//!
//! - **Unified Interaction API**: Provides a single interface for mouse/pointer events
//!   (`on_click`, `on_hover`, `on_double_click`) that delegates to the active renderer.
//!   This ensures consistent interaction behavior regardless of sequence topology.
//!
//! - **Selection and Hover Queries**: Exposes methods to query current selections
//!   and hover states for features, restriction sites, and reasoning evidence overlays.
//!   These queries are topology-aware and return `None` for operations not supported
//!   by a given topology (e.g., exon frame cues only for linear sequences).
//!
//! - **Cache Invalidation**: Centralizes cache invalidation for sequence-derived
//!   data (e.g., GC content, ORFs, feature layouts) so changes to the underlying
//!   sequence or display settings propagate correctly to both renderers.
//!
//! - **Utility Functions**: Provides shared helper functions for feature classification
//!   (`is_feature_pointy`, `is_variation_feature`, etc.), color assignments, and
//!   exon frame cue calculations used by both renderers.
//!
//! ## Design Principles
//!
//! - **Topology Transparency**: Callers use `RenderDna` without needing to know whether
//!   the sequence is circular or linear. The enum dispatch handles this internally.
//!
//! - **Thread Safety**: Uses `Arc<RwLock<...>>` for shared ownership of renderer state,
//!   allowing concurrent read access during rendering while supporting exclusive write
//!   access for state mutations. All public methods handle lock acquisition internally.
//!
//! - **Panic Recovery**: The `render()` method uses `catch_unwind` to recover from
//!   rendering panics gracefully, logging the error and continuing UI updates.
//!
//! - **Adapter-Neutral**: While primarily used by the GUI, the same renderer logic
//!   and state can be exercised through CLI and MCP routes via the shared shell.
//!
//! ## Invariants
//!
//! - A `RenderDna` instance always matches its underlying sequence's circularity
//! - Selection states are cleared when incompatible selections are made (e.g.,
//!   selecting a feature clears restriction site selection and vice versa)
//! - Only linear sequences support exon frame cues; circular sequences return `None`
//! - All renderer state mutations are guarded by `RwLock` writes
//!
//! ## Failure Modes
//!
//! - If renderer lock acquisition fails, methods return early with `None` or no-op
//! - Rendering panics are caught and logged, but do not crash the application
//! - Empty or zero-length sequences render as empty views without errors
//!
//! ## Relationship to Other Modules
//!
//! - **`dna_display`**: Provides the shared `DnaDisplay` configuration state
//! - **`render_dna_linear`**: Handles linear sequence rendering implementation
//! - **`render_dna_circular`**: Handles circular sequence rendering implementation
//! - **`linear_base_routing`**: Determines base-letter display mode for linear renderer
//! - **`repeat_features`**: Classifies and displays repeat element features
//! - **`restriction_enzyme`**: Provides restriction enzyme site data and keys

pub(crate) mod kozak;

use crate::{
    dna_display::{DnaDisplay, TfbsDisplayCriteria, VcfDisplayCriteria},
    dna_sequence::DNAsequence,
    exon_frame::ExonLengthFrameCue,
    feature_location::collect_location_ranges_usize,
    render_dna_circular::{CircularMapRotation, RenderDnaCircular},
    render_dna_linear::RenderDnaLinear,
    repeat_features::{is_repeat_feature, repeat_feature_display},
    restriction_enzyme::RestrictionEnzymeKey,
};
use eframe::egui::{
    self, Color32, PointerState, Pos2, Rect, Response, Sense, Stroke, Ui, Vec2, Widget,
};
use gb_io::seq::Feature;
use std::{
    collections::BTreeSet,
    fmt::Debug,
    panic::{AssertUnwindSafe, catch_unwind},
    path::Path,
    sync::{Arc, RwLock},
};

#[derive(Debug, Clone, PartialEq)]
pub struct RestrictionEnzymePosition {
    pub area: Rect,
    pub hit_areas: Vec<Rect>,
    pub key: RestrictionEnzymeKey,
    label_area: Option<Rect>,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct HoveredExonFrameCue {
    pub exon_number: usize,
    pub length_mod3: u8,
    pub skip_frame_hint: &'static str,
}

impl RestrictionEnzymePosition {
    pub fn new(area: Rect, key: RestrictionEnzymeKey) -> Self {
        Self {
            area,
            hit_areas: vec![area],
            key,
            label_area: None,
        }
    }

    pub fn with_hit_areas(area: Rect, key: RestrictionEnzymeKey, hit_areas: Vec<Rect>) -> Self {
        let hit_areas = if hit_areas.is_empty() {
            vec![area]
        } else {
            hit_areas
        };
        Self {
            area,
            hit_areas,
            key,
            label_area: None,
        }
    }

    pub(crate) fn with_label_area(mut self, area: Rect) -> Self {
        self.label_area = Some(area);
        self
    }

    pub(crate) fn label_contains(&self, pos: Pos2) -> bool {
        self.label_area.is_some_and(|area| area.contains(pos))
    }

    pub fn key(&self) -> &RestrictionEnzymeKey {
        &self.key
    }
    pub fn area(&self) -> Rect {
        self.area
    }
    pub fn contains(&self, pos: egui::Pos2) -> bool {
        self.hit_areas.iter().any(|rect| rect.contains(pos))
    }
}

#[derive(Debug, Clone)]
pub enum RenderDna {
    Circular(Arc<RwLock<RenderDnaCircular>>),
    Linear(Arc<RwLock<RenderDnaLinear>>),
}

#[derive(Debug)]
pub(crate) struct GibsonOriginBand {
    pub(crate) start: usize,
    pub(crate) end: usize,
    pub(crate) color: egui::Color32,
}

impl GibsonOriginBand {
    pub(crate) fn intersection(&self, start: usize, end: usize) -> Option<(usize, usize)> {
        let left = self.start.max(start);
        let right = self.end.min(end);
        (left < right).then_some((left, right))
    }
}

impl RenderDna {
    pub fn new(dna: Arc<RwLock<DNAsequence>>, display: Arc<RwLock<DnaDisplay>>) -> Self {
        let is_circular = dna.read().map(|d| d.is_circular()).unwrap_or(true);
        match is_circular {
            true => {
                RenderDna::Circular(Arc::new(RwLock::new(RenderDnaCircular::new(dna, display))))
            }
            false => RenderDna::Linear(Arc::new(RwLock::new(RenderDnaLinear::new(dna, display)))),
        }
    }

    pub fn is_circular(&self) -> bool {
        match self {
            RenderDna::Circular(_) => true,
            RenderDna::Linear(_) => false,
        }
    }

    pub(crate) fn circular_rotation(&self) -> Option<CircularMapRotation> {
        let Self::Circular(renderer) = self else {
            return None;
        };
        Some(renderer.read().ok()?.rotation())
    }

    pub(crate) fn set_circular_rotation(&self, rotation: CircularMapRotation) -> bool {
        let Self::Circular(renderer) = self else {
            return false;
        };
        renderer
            .write()
            .is_ok_and(|mut renderer| renderer.set_rotation(rotation))
    }

    pub(crate) fn circular_zoom_percent(&self) -> Option<u16> {
        let Self::Circular(renderer) = self else {
            return None;
        };
        Some(renderer.read().ok()?.zoom_percent())
    }

    pub(crate) fn set_circular_zoom_percent(&self, zoom: u16) -> bool {
        let Self::Circular(renderer) = self else {
            return false;
        };
        renderer
            .write()
            .is_ok_and(|mut renderer| renderer.set_zoom_percent(zoom))
    }

    pub(crate) fn paint_gibson_origin_bands(
        &self,
        ui: &Ui,
        response: &Response,
        bands: &[GibsonOriginBand],
    ) -> Option<usize> {
        let painter = ui.painter_at(response.rect);
        let pointer = response.hover_pos();
        match self {
            Self::Circular(renderer) => renderer.read().ok()?.paint_gibson_origin_bands(&painter, pointer, bands),
            Self::Linear(renderer) => renderer.read().ok()?.paint_gibson_origin_bands(&painter, pointer, bands),
        }
    }

    pub fn invalidate_sequence_derived_caches(&self) {
        match self {
            RenderDna::Circular(renderer) => {
                if let Ok(mut renderer) = renderer.write() {
                    renderer.invalidate_sequence_derived_caches();
                }
            }
            RenderDna::Linear(renderer) => {
                if let Ok(mut renderer) = renderer.write() {
                    renderer.invalidate_sequence_derived_caches();
                }
            }
        }
    }

    pub fn on_click(&self, pointer_state: PointerState) {
        match self {
            RenderDna::Circular(renderer) => {
                if let Ok(mut renderer) = renderer.write() {
                    renderer.on_click(pointer_state);
                }
            }
            RenderDna::Linear(renderer) => {
                if let Ok(mut renderer) = renderer.write() {
                    renderer.on_click(pointer_state);
                }
            }
        }
    }

    pub fn on_hover(&self, pointer_state: PointerState) {
        match self {
            RenderDna::Circular(renderer) => {
                if let Ok(mut renderer) = renderer.write() {
                    renderer.on_hover(pointer_state);
                }
            }
            RenderDna::Linear(renderer) => {
                if let Ok(mut renderer) = renderer.write() {
                    renderer.on_hover(pointer_state);
                }
            }
        }
    }

    pub fn on_double_click(&self, pointer_state: PointerState) {
        match self {
            RenderDna::Circular(renderer) => {
                if let Ok(mut renderer) = renderer.write() {
                    renderer.on_double_click(pointer_state);
                }
            }
            RenderDna::Linear(renderer) => {
                if let Ok(mut renderer) = renderer.write() {
                    renderer.on_double_click(pointer_state);
                }
            }
        }
    }

    pub fn get_selected_feature_id(&self) -> Option<usize> {
        match self {
            RenderDna::Circular(renderer) => renderer
                .read()
                .ok()
                .and_then(|r| r.selected_feature_number()),
            RenderDna::Linear(renderer) => renderer
                .read()
                .ok()
                .and_then(|r| r.selected_feature_number()),
        }
    }

    pub fn get_selected_restriction_site(&self) -> Option<RestrictionEnzymePosition> {
        match self {
            RenderDna::Circular(renderer) => renderer
                .read()
                .ok()
                .and_then(|r| r.selected_restriction_enzyme()),
            RenderDna::Linear(renderer) => renderer
                .read()
                .ok()
                .and_then(|r| r.selected_restriction_enzyme()),
        }
    }

    pub fn get_hovered_restriction_site(&self) -> Option<RestrictionEnzymePosition> {
        match self {
            RenderDna::Circular(renderer) => renderer
                .read()
                .ok()
                .and_then(|r| r.hovered_restriction_enzyme()),
            RenderDna::Linear(renderer) => renderer
                .read()
                .ok()
                .and_then(|r| r.hovered_restriction_enzyme()),
        }
    }

    pub(crate) fn restriction_label_at(&self, pos: Pos2) -> Option<RestrictionEnzymeKey> {
        match self {
            Self::Circular(renderer) => renderer.read().ok()?.restriction_label_at(pos),
            Self::Linear(renderer) => renderer.read().ok()?.restriction_label_at(pos),
        }
    }

    pub fn get_selected_reasoning_evidence_id(&self) -> Option<String> {
        match self {
            RenderDna::Circular(renderer) => renderer
                .read()
                .ok()
                .and_then(|r| r.selected_reasoning_evidence_id()),
            RenderDna::Linear(renderer) => renderer
                .read()
                .ok()
                .and_then(|r| r.selected_reasoning_evidence_id()),
        }
    }

    pub fn get_hovered_feature_id(&self) -> Option<usize> {
        match self {
            RenderDna::Circular(renderer) => renderer
                .read()
                .ok()
                .and_then(|r| r.hovered_feature_number()),
            RenderDna::Linear(renderer) => renderer
                .read()
                .ok()
                .and_then(|r| r.hovered_feature_number()),
        }
    }

    pub fn get_hovered_exon_frame_cue(&self) -> Option<HoveredExonFrameCue> {
        match self {
            RenderDna::Circular(_) => None,
            RenderDna::Linear(renderer) => renderer
                .read()
                .ok()
                .and_then(|r| r.hovered_exon_frame_cue()),
        }
    }

    pub fn get_hovered_reasoning_evidence_id(&self) -> Option<String> {
        match self {
            RenderDna::Circular(renderer) => renderer
                .read()
                .ok()
                .and_then(|r| r.hovered_reasoning_evidence_id()),
            RenderDna::Linear(renderer) => renderer
                .read()
                .ok()
                .and_then(|r| r.hovered_reasoning_evidence_id()),
        }
    }

    pub fn select_feature(&self, feature_number: Option<usize>) {
        match self {
            RenderDna::Circular(renderer) => {
                if let Ok(mut renderer) = renderer.write() {
                    renderer.select_feature(feature_number);
                    renderer.select_restriction_enzyme(None);
                    if feature_number.is_some() {
                        renderer.select_reasoning_evidence(None);
                    }
                }
            }
            RenderDna::Linear(renderer) => {
                if let Ok(mut renderer) = renderer.write() {
                    renderer.select_feature(feature_number);
                    renderer.select_restriction_enzyme(None);
                    if feature_number.is_some() {
                        renderer.select_reasoning_evidence(None);
                    }
                }
            }
        }
    }

    pub fn set_linear_external_labeled_feature_numbers(&self, feature_numbers: BTreeSet<usize>) {
        if let RenderDna::Linear(renderer) = self
            && let Ok(mut renderer) = renderer.write()
        {
            renderer.set_external_labeled_feature_numbers(feature_numbers);
        }
    }

    pub fn select_restriction_site(&self, site: Option<RestrictionEnzymePosition>) {
        match self {
            RenderDna::Circular(renderer) => {
                if let Ok(mut renderer) = renderer.write() {
                    renderer.select_restriction_enzyme(site.clone());
                    renderer.select_feature(None);
                    if site.is_some() {
                        renderer.select_reasoning_evidence(None);
                    }
                }
            }
            RenderDna::Linear(renderer) => {
                if let Ok(mut renderer) = renderer.write() {
                    renderer.select_restriction_enzyme(site);
                    renderer.select_feature(None);
                    if renderer.selected_restriction_enzyme().is_some() {
                        renderer.select_reasoning_evidence(None);
                    }
                }
            }
        }
    }

    pub fn select_reasoning_evidence(&self, evidence_id: Option<String>) {
        match self {
            RenderDna::Circular(renderer) => {
                if let Ok(mut renderer) = renderer.write() {
                    renderer.select_reasoning_evidence(evidence_id);
                    if renderer.selected_reasoning_evidence_id().is_some() {
                        renderer.select_feature(None);
                        renderer.select_restriction_enzyme(None);
                    }
                }
            }
            RenderDna::Linear(renderer) => {
                if let Ok(mut renderer) = renderer.write() {
                    renderer.select_reasoning_evidence(evidence_id);
                    if renderer.selected_reasoning_evidence_id().is_some() {
                        renderer.select_feature(None);
                        renderer.select_restriction_enzyme(None);
                    }
                }
            }
        }
    }

    pub fn linear_visible_vertical_bounds(&self) -> Option<(f32, f32, f32, f32)> {
        let RenderDna::Linear(renderer) = self else {
            return None;
        };
        let renderer = renderer.read().ok()?;
        let (content_top, content_bottom) = renderer.visible_feature_bounds_y()?;
        let area = renderer.area();
        Some((area.top(), area.bottom(), content_top, content_bottom))
    }

    pub fn linear_feature_vertical_bounds(
        &self,
        feature_id: usize,
    ) -> Option<(f32, f32, f32, f32)> {
        let RenderDna::Linear(renderer) = self else {
            return None;
        };
        let renderer = renderer.read().ok()?;
        let (content_top, content_bottom) = renderer.feature_bounds_y(feature_id)?;
        let area = renderer.area();
        Some((area.top(), area.bottom(), content_top, content_bottom))
    }

    fn render(&self, ui: &mut egui::Ui, area: Rect) {
        crate::gentle_gui_profile_scope!("RenderDna::render");
        let result = catch_unwind(AssertUnwindSafe(|| match self {
            RenderDna::Circular(renderer) => {
                if let Ok(mut renderer) = renderer.write() {
                    renderer.render(ui, area);
                }
            }
            RenderDna::Linear(renderer) => {
                if let Ok(mut renderer) = renderer.write() {
                    renderer.render(ui, area);
                }
            }
        }));
        if result.is_err() {
            eprintln!("W RenderDna: recovered from panic while rendering map");
        }
    }

    fn interaction_id(&self, ui: &Ui) -> egui::Id {
        ui.make_persistent_id(("render_dna_map", self.interaction_id_salt()))
    }

    fn interaction_id_salt(&self) -> usize {
        match self {
            RenderDna::Circular(renderer) => Arc::as_ptr(renderer) as usize,
            RenderDna::Linear(renderer) => Arc::as_ptr(renderer) as usize,
        }
    }

    pub fn is_feature_pointy(feature: &Feature) -> bool {
        matches!(
            feature.kind.to_string().to_ascii_uppercase().as_str(),
            "CDS" | "GENE"
        )
    }

    pub fn is_variation_feature(feature: &Feature) -> bool {
        feature.kind.to_string().eq_ignore_ascii_case("VARIATION")
    }

    pub fn is_exon_length_frame_cue_feature(feature: &Feature) -> bool {
        matches!(
            feature.kind.to_string().to_ascii_uppercase().as_str(),
            "MRNA" | "TRANSCRIPT" | "EXON" | "CDS"
        )
    }

    pub fn exon_length_mod3_for_range(start_0based: usize, end_0based_exclusive: usize) -> u8 {
        ExonLengthFrameCue::from_range(start_0based, end_0based_exclusive).length_mod3 as u8
    }

    pub fn exon_length_mod3_color(mod3: u8) -> Color32 {
        match mod3 % 3 {
            0 => Color32::from_rgb(30, 64, 175),
            1 => Color32::from_rgb(217, 119, 6),
            _ => Color32::from_rgb(225, 29, 72),
        }
    }

    pub fn exon_length_mod3_color_label(mod3: u8) -> &'static str {
        match mod3 % 3 {
            0 => "blue",
            1 => "amber",
            _ => "rose",
        }
    }

    pub fn feature_color(feature: &Feature) -> Color32 {
        if Self::is_array_track_feature(feature) {
            return Self::array_feature_color(feature);
        }
        if Self::is_vcf_track_feature(feature) {
            let class = Self::vcf_variant_class(feature)
                .unwrap_or_else(|| "OTHER".to_string())
                .to_ascii_uppercase();
            return match class.as_str() {
                "SNP" => Color32::from_rgb(225, 127, 15),
                "INS" => Color32::from_rgb(35, 140, 100),
                "DEL" => Color32::from_rgb(180, 45, 45),
                "SV" => Color32::from_rgb(90, 90, 30),
                _ => Color32::from_rgb(90, 90, 90),
            };
        }
        if Self::is_mcs_feature(feature) {
            return Color32::from_rgb(0, 136, 156);
        }
        if let Some(repeat) = repeat_feature_display(feature) {
            let (r, g, b) = repeat.class.color_rgb();
            return Color32::from_rgb(r, g, b);
        }
        if Self::is_regulatory_feature(feature)
            && let Some(reg_class) = Self::regulatory_class(feature)
        {
            if reg_class.contains("silencer") || reg_class.contains("repressor") {
                return Color32::from_rgb(190, 50, 50);
            }
            if reg_class.contains("enhancer") || reg_class.contains("activator") {
                return Color32::from_rgb(45, 150, 65);
            }
        }
        match feature.kind.to_string().to_ascii_uppercase().as_str() {
            "CDS" => Color32::RED,
            "GENE" => Color32::BLUE,
            "MRNA" => Color32::from_rgb(180, 100, 10),
            "PROMOTER" => {
                if feature.qualifier_values("gentle_generated").any(|value| {
                    value
                        .trim()
                        .eq_ignore_ascii_case("annotate_promoter_windows")
                }) {
                    Color32::from_rgb(0, 146, 170)
                } else {
                    Color32::from_rgb(55, 132, 86)
                }
            }
            "VARIATION" => Color32::from_rgb(225, 127, 15),
            "TFBS" | "TF_BINDING_SITE" | "PROTEIN_BIND" => Color32::from_rgb(35, 120, 35),
            "TRACK" => Color32::from_rgb(85, 85, 85),
            _ => Color32::GRAY,
        }
    }

    pub fn is_cds_feature(feature: &Feature) -> bool {
        feature.kind.to_string().eq_ignore_ascii_case("CDS")
    }

    pub fn is_gene_feature(feature: &Feature) -> bool {
        feature.kind.to_string().eq_ignore_ascii_case("GENE")
    }

    pub fn is_mrna_feature(feature: &Feature) -> bool {
        feature.kind.to_string().eq_ignore_ascii_case("MRNA")
    }

    pub fn is_contextual_transcript_feature(feature: &Feature) -> bool {
        let kind = feature.kind.to_string().to_ascii_uppercase();
        let transcript_like = matches!(kind.as_str(), "MRNA" | "EXON" | "CDS");
        if !transcript_like {
            return false;
        }
        if Self::feature_has_qualifier_value(
            feature,
            "gentle_context_layer",
            "contextual_transcript",
        ) {
            return true;
        }
        if Self::feature_has_qualifier_value(
            feature,
            "gentle_generated",
            "genome_annotation_projection",
        ) {
            return true;
        }
        // Backward-compatible heuristic for older projects created before
        // contextual transcript qualifiers were introduced.
        if kind == "MRNA"
            && Self::feature_has_qualifier(feature, "chromosome")
            && Self::feature_has_qualifier(feature, "genomic_start_1based")
            && Self::feature_has_qualifier(feature, "genomic_end_1based")
            && !Self::feature_has_qualifier(feature, "synthetic_origin")
        {
            return true;
        }
        false
    }

    pub fn feature_passes_kind_filter(
        feature: &Feature,
        show_cds_features: bool,
        show_gene_features: bool,
        show_mrna_features: bool,
    ) -> bool {
        if Self::is_cds_feature(feature) && !show_cds_features {
            return false;
        }
        if Self::is_gene_feature(feature) && !show_gene_features {
            return false;
        }
        if Self::is_mrna_feature(feature) && !show_mrna_features {
            return false;
        }
        true
    }

    pub fn is_tfbs_feature(feature: &Feature) -> bool {
        matches!(
            feature.kind.to_string().to_ascii_uppercase().as_str(),
            "TFBS" | "TF_BINDING_SITE" | "PROTEIN_BIND"
        )
    }

    pub fn is_track_feature(feature: &Feature) -> bool {
        feature.qualifier_values("gentle_generated").any(|value| {
            matches!(
                value.trim().to_ascii_lowercase().as_str(),
                "genome_bed_track"
                    | "genome_bigwig_track"
                    | "genome_vcf_track"
                    | "blast_hit_track"
                    | "microarray_track_projection"
            )
        })
    }

    pub fn is_array_track_feature(feature: &Feature) -> bool {
        feature
            .qualifier_values("gentle_track_source")
            .any(|value| value.trim().eq_ignore_ascii_case("Array"))
            || feature.qualifier_values("gentle_generated").any(|value| {
                value
                    .trim()
                    .eq_ignore_ascii_case("microarray_track_projection")
            })
    }

    pub fn is_vcf_track_feature(feature: &Feature) -> bool {
        feature
            .qualifier_values("gentle_generated")
            .any(|value| value.trim().eq_ignore_ascii_case("genome_vcf_track"))
    }

    fn has_regulatory_hint(feature: &Feature) -> bool {
        for key in [
            "regulatory_class",
            "regulation",
            "function",
            "note",
            "label",
        ] {
            for value in feature.qualifier_values(key) {
                let lower = value.to_ascii_lowercase();
                if lower.contains("regulatory")
                    || lower.contains("enhancer")
                    || lower.contains("promoter")
                    || lower.contains("silencer")
                    || lower.contains("insulator")
                    || lower.contains("atac")
                    || lower.contains("chip")
                {
                    return true;
                }
            }
        }
        false
    }

    pub fn is_regulatory_feature(feature: &Feature) -> bool {
        if Self::is_repeat_feature(feature) {
            return false;
        }
        let kind = feature.kind.to_string().to_ascii_uppercase();
        Self::is_tfbs_feature(feature)
            || kind.contains("REGULATORY")
            || (kind == "MISC_FEATURE" && Self::has_regulatory_hint(feature))
            || Self::is_track_feature(feature)
    }

    fn text_mentions_mcs(text: &str) -> bool {
        let lower = text.trim().to_ascii_lowercase();
        lower.contains("multiple cloning site")
            || lower == "mcs"
            || lower.contains(" mcs ")
            || lower.starts_with("mcs ")
            || lower.ends_with(" mcs")
            || lower.contains("(mcs)")
    }

    fn compact_mcs_label(text: &str) -> String {
        let short = text.split([';', '\n']).next().unwrap_or(text);
        let normalized = short.split_whitespace().collect::<Vec<_>>().join(" ");
        let normalized = normalized.trim();
        if normalized.is_empty() {
            "MCS".to_string()
        } else {
            normalized.to_string()
        }
    }

    fn feature_qualifier_text(feature: &Feature, key: &str) -> Option<String> {
        feature
            .qualifier_values(key)
            .map(|value| value.split_whitespace().collect::<Vec<_>>().join(" "))
            .map(|value| value.trim().to_string())
            .find(|value| !value.is_empty())
    }

    fn feature_has_qualifier(feature: &Feature, key: &str) -> bool {
        feature
            .qualifier_values(key)
            .map(|value| value.trim())
            .any(|value| !value.is_empty())
    }

    fn feature_has_qualifier_value(feature: &Feature, key: &str, expected: &str) -> bool {
        feature
            .qualifier_values(key)
            .any(|value| value.trim().eq_ignore_ascii_case(expected))
    }

    fn regulatory_class(feature: &Feature) -> Option<String> {
        Self::feature_qualifier_text(feature, "regulatory_class").map(|v| v.to_ascii_lowercase())
    }

    fn first_nonempty_qualifier(feature: &Feature, keys: &[&str]) -> Option<String> {
        for key in keys {
            if let Some(value) = Self::feature_qualifier_text(feature, key) {
                return Some(value);
            }
        }
        None
    }

    fn push_repeat_detail_once(
        lines: &mut Vec<String>,
        seen: &mut BTreeSet<String>,
        key: &str,
        value: String,
    ) {
        let value = value.split_whitespace().collect::<Vec<_>>().join(" ");
        let value = value.trim();
        if value.is_empty() {
            return;
        }
        let line = format!("{key}: {value}");
        if seen.insert(line.clone()) {
            lines.push(line);
        }
    }

    fn push_repeat_qualifier_detail(
        lines: &mut Vec<String>,
        seen: &mut BTreeSet<String>,
        label: &str,
        feature: &Feature,
        keys: &[&str],
    ) -> bool {
        if let Some(value) = Self::first_nonempty_qualifier(feature, keys) {
            Self::push_repeat_detail_once(lines, seen, label, value);
            true
        } else {
            false
        }
    }

    fn repeat_divergence_percent_from_milli_div(feature: &Feature) -> Option<String> {
        let milli_div = Self::first_nonempty_qualifier(feature, &["milliDiv"])?;
        let value = milli_div.trim().parse::<f64>().ok()?;
        let percent = value / 10.0;
        percent.is_finite().then(|| format!("{percent:.1}"))
    }

    fn repeat_genomic_interval_text(feature: &Feature) -> Option<String> {
        let chromosome = Self::first_nonempty_qualifier(feature, &["chromosome"])?;
        let start = Self::first_nonempty_qualifier(feature, &["genomic_start_1based"])?;
        let end = Self::first_nonempty_qualifier(feature, &["genomic_end_1based"])?;
        Some(format!("{chromosome}:{start}..{end}"))
    }

    fn repeat_ucsc_genomic_interval_text(feature: &Feature) -> Option<String> {
        let chromosome = Self::first_nonempty_qualifier(feature, &["genoName"])?;
        let start_0based = Self::first_nonempty_qualifier(feature, &["genoStart"])?
            .trim()
            .parse::<u64>()
            .ok()?;
        let end_1based = Self::first_nonempty_qualifier(feature, &["genoEnd"])?;
        Some(format!(
            "{chromosome}:{}..{end_1based}",
            start_0based.saturating_add(1)
        ))
    }

    fn repeat_consensus_interval_text(feature: &Feature) -> Option<String> {
        let start = Self::first_nonempty_qualifier(feature, &["repStart"])?;
        let end = Self::first_nonempty_qualifier(feature, &["repEnd"])?;
        match Self::first_nonempty_qualifier(feature, &["repLeft"]) {
            Some(left) => Some(format!("{start}..{end} (left {left})")),
            None => Some(format!("{start}..{end}")),
        }
    }

    fn repeat_feature_detail_lines(feature: &Feature) -> Vec<String> {
        let mut lines = Vec::new();
        let mut seen = BTreeSet::new();
        let repeat_display = repeat_feature_display(feature);

        let source =
            Self::first_nonempty_qualifier(feature, &["gentle_feature_source", "gentle_generated"]);
        if source
            .as_deref()
            .is_some_and(|value| value.eq_ignore_ascii_case("ucsc_rmsk"))
        {
            Self::push_repeat_detail_once(
                &mut lines,
                &mut seen,
                "repeat_source",
                "UCSC rmsk".to_string(),
            );
        } else if Self::first_nonempty_qualifier(feature, &["rmsk_name", "rmsk_class"]).is_some() {
            Self::push_repeat_detail_once(
                &mut lines,
                &mut seen,
                "repeat_source",
                "RepeatMasker/UCSC rmsk".to_string(),
            );
        } else if Self::first_nonempty_qualifier(feature, &["genoName", "genoStart", "genoEnd"])
            .is_some()
        {
            Self::push_repeat_detail_once(
                &mut lines,
                &mut seen,
                "repeat_source",
                "UCSC rmsk".to_string(),
            );
        } else if Self::first_nonempty_qualifier(feature, &["repName", "repClass", "repFamily"])
            .is_some()
        {
            Self::push_repeat_detail_once(
                &mut lines,
                &mut seen,
                "repeat_source",
                "RepeatMasker".to_string(),
            );
        }

        if let Some(repeat) = repeat_display.as_ref() {
            Self::push_repeat_detail_once(
                &mut lines,
                &mut seen,
                "repeat_summary",
                repeat.display_label(),
            );
        }
        let repeat_name = Self::first_nonempty_qualifier(
            feature,
            &[
                "rmsk_name",
                "repName",
                "repeat_name",
                "rpt_name",
                "repeat_id",
            ],
        );
        let repeat_class = Self::first_nonempty_qualifier(
            feature,
            &[
                "rmsk_class",
                "repClass",
                "repeat_class",
                "rpt_class",
                "rpt_type",
                "mobile_element_type",
            ],
        );
        let repeat_family = Self::first_nonempty_qualifier(
            feature,
            &[
                "rmsk_family",
                "repFamily",
                "repeat_family",
                "rpt_family",
                "repeat_subfamily",
                "subfamily",
            ],
        );
        let has_repeat_class = repeat_class.is_some();
        if let Some(name) = repeat_display
            .as_ref()
            .and_then(|repeat| repeat.name.clone())
            .or(repeat_name)
        {
            Self::push_repeat_detail_once(&mut lines, &mut seen, "repeat_name", name);
        }
        if let Some(class) = repeat_display
            .as_ref()
            .and_then(|repeat| {
                if has_repeat_class || !repeat.class_label.eq_ignore_ascii_case("Repeat") {
                    Some(repeat.class_label.clone())
                } else {
                    None
                }
            })
            .or(repeat_class)
        {
            Self::push_repeat_detail_once(&mut lines, &mut seen, "repeat_class", class);
        }
        if let Some(family) = repeat_display
            .as_ref()
            .and_then(|repeat| repeat.family.clone())
            .or(repeat_family)
        {
            Self::push_repeat_detail_once(&mut lines, &mut seen, "repeat_family", family);
        }
        Self::push_repeat_qualifier_detail(
            &mut lines,
            &mut seen,
            "repeat_alias",
            feature,
            &["repeat_alias"],
        );

        Self::push_repeat_qualifier_detail(
            &mut lines,
            &mut seen,
            "local_strand",
            feature,
            &["strand"],
        );
        Self::push_repeat_qualifier_detail(
            &mut lines,
            &mut seen,
            "genomic_strand",
            feature,
            &["rmsk_genomic_strand"],
        );
        if let Some(interval) = Self::repeat_genomic_interval_text(feature)
            .or_else(|| Self::repeat_ucsc_genomic_interval_text(feature))
        {
            Self::push_repeat_detail_once(&mut lines, &mut seen, "genomic_interval", interval);
        } else {
            Self::push_repeat_qualifier_detail(
                &mut lines,
                &mut seen,
                "chromosome",
                feature,
                &["chromosome", "genoName"],
            );
            Self::push_repeat_qualifier_detail(
                &mut lines,
                &mut seen,
                "genomic_start_1based",
                feature,
                &["genomic_start_1based"],
            );
            Self::push_repeat_qualifier_detail(
                &mut lines,
                &mut seen,
                "genomic_end_1based",
                feature,
                &["genomic_end_1based"],
            );
        }
        if let Some(interval) = Self::repeat_consensus_interval_text(feature) {
            Self::push_repeat_detail_once(
                &mut lines,
                &mut seen,
                "repeat_consensus_interval",
                interval,
            );
        }

        Self::push_repeat_qualifier_detail(
            &mut lines,
            &mut seen,
            "score",
            feature,
            &["swScore", "score"],
        );
        if !Self::push_repeat_qualifier_detail(
            &mut lines,
            &mut seen,
            "divergence_percent",
            feature,
            &["rmsk_divergence_percent"],
        ) && let Some(value) = Self::repeat_divergence_percent_from_milli_div(feature)
        {
            Self::push_repeat_detail_once(&mut lines, &mut seen, "divergence_percent", value);
        }
        Self::push_repeat_qualifier_detail(
            &mut lines,
            &mut seen,
            "milli_div",
            feature,
            &["milliDiv"],
        );
        Self::push_repeat_qualifier_detail(
            &mut lines,
            &mut seen,
            "milli_del",
            feature,
            &["milliDel"],
        );
        Self::push_repeat_qualifier_detail(
            &mut lines,
            &mut seen,
            "milli_ins",
            feature,
            &["milliIns"],
        );
        Self::push_repeat_qualifier_detail(
            &mut lines,
            &mut seen,
            "clipped_to_sequence",
            feature,
            &["rmsk_clipped"],
        );

        for (label, keys) in [
            ("rmsk_annotation_id", &["rmsk_annotation_id"][..]),
            ("rmsk_row_offset", &["rmsk_row_offset"][..]),
            ("rmsk_bin", &["rmsk_bin"][..]),
            ("rmsk_index_path", &["rmsk_index_path"][..]),
            ("rmsk_table_id", &["id"][..]),
            ("geno_left", &["genoLeft"][..]),
            ("note", &["note"][..]),
            ("db_xref", &["db_xref"][..]),
        ] {
            Self::push_repeat_qualifier_detail(&mut lines, &mut seen, label, feature, keys);
        }

        lines
    }

    fn push_first_feature_detail_line(
        lines: &mut Vec<String>,
        seen: &mut BTreeSet<String>,
        feature: &Feature,
        label: &str,
        keys: &[&str],
    ) {
        for key in keys {
            if let Some(value) = Self::feature_qualifier_text(feature, key) {
                let line = format!("{label}: {value}");
                if seen.insert(line.clone()) {
                    lines.push(line);
                }
                break;
            }
        }
    }

    fn array_feature_detail_lines(feature: &Feature) -> Vec<String> {
        let mut lines = Vec::new();
        let mut seen = BTreeSet::new();
        for (label, keys) in [
            ("array_dataset", &["gentle_array_dataset"][..]),
            ("array_platform", &["gentle_array_platform"][..]),
            (
                "array_coordinate_system",
                &["gentle_array_coordinate_system"][..],
            ),
            (
                "array_supported_genomes",
                &["gentle_array_supported_genome_ids"][..],
            ),
            (
                "sequence_anchor_genome",
                &["gentle_array_anchor_genome_id"][..],
            ),
            ("assembly_check", &["gentle_array_assembly_check"][..]),
            ("projection_method", &["gentle_array_projection_method"][..]),
            ("projection_status", &["gentle_array_projection_status"][..]),
            ("contrast", &["gentle_array_contrast"][..]),
            ("level", &["gentle_array_level"][..]),
            ("feature_id", &["feature_id", "gentle_array_feature_id"][..]),
            ("transcript_cluster", &["transcript_cluster_id"][..]),
            ("exon_id", &["exon_id"][..]),
            ("probe_type", &["gentle_array_probe_type"][..]),
            ("logFC", &["logFC"][..]),
            ("adj.P.Val", &["adj_P_Val"][..]),
            ("AveExpr", &["AveExpr"][..]),
            ("P.Value", &["P_Value"][..]),
            ("all_contrast_values", &["gentle_array_value_summary"][..]),
            ("gene", &["gene", "gene_symbol"][..]),
            ("junction_start_edge", &["junction_start_edge"][..]),
            ("junction_stop_edge", &["junction_stop_edge"][..]),
            ("junction_sequence", &["junction_sequence"][..]),
            ("has_cds", &["has_cds"][..]),
        ] {
            Self::push_first_feature_detail_line(&mut lines, &mut seen, feature, label, keys);
        }
        let chrom = Self::feature_qualifier_text(feature, "chromosome");
        let start = Self::feature_qualifier_text(feature, "start_1based")
            .or_else(|| Self::feature_qualifier_text(feature, "genomic_start_1based"));
        let end = Self::feature_qualifier_text(feature, "end_1based")
            .or_else(|| Self::feature_qualifier_text(feature, "genomic_end_1based"));
        if let (Some(chrom), Some(start), Some(end)) = (chrom, start, end) {
            let line = format!("genomic_interval: {chrom}:{start}..{end}");
            if seen.insert(line.clone()) {
                lines.push(line);
            }
        }
        let native_chrom = Self::feature_qualifier_text(feature, "gentle_array_native_chromosome");
        let native_start =
            Self::feature_qualifier_text(feature, "gentle_array_native_start_1based");
        let native_end = Self::feature_qualifier_text(feature, "gentle_array_native_end_1based");
        if let (Some(chrom), Some(start), Some(end)) = (native_chrom, native_start, native_end) {
            let line = format!("native_array_interval: {chrom}:{start}..{end}");
            if seen.insert(line.clone()) {
                lines.push(line);
            }
        }
        let anchor_chrom = Self::feature_qualifier_text(feature, "gentle_array_anchor_chromosome");
        let anchor_start =
            Self::feature_qualifier_text(feature, "gentle_array_anchor_start_1based");
        let anchor_end = Self::feature_qualifier_text(feature, "gentle_array_anchor_end_1based");
        let anchor_strand = Self::feature_qualifier_text(feature, "gentle_array_anchor_strand")
            .unwrap_or_else(|| "+".to_string());
        if let (Some(chrom), Some(start), Some(end)) = (anchor_chrom, anchor_start, anchor_end) {
            let line = format!("sequence_anchor_interval: {chrom}:{start}..{end} {anchor_strand}");
            if seen.insert(line.clone()) {
                lines.push(line);
            }
        }
        for (label, keys) in [
            ("local_strand", &["strand"][..]),
            ("array_strand", &["array_strand"][..]),
            ("track_file", &["gentle_track_file"][..]),
            ("note", &["note"][..]),
        ] {
            Self::push_first_feature_detail_line(&mut lines, &mut seen, feature, label, keys);
        }
        for line in [
            "array_value_interpretation: logFC is the selected contrast effect size; adj.P.Val is the multiple-testing adjusted p-value",
            "array_projection_note: visible array rows are imported/projection records, not all expression measurements for the source dataset",
            "array_level_note: level describes array-row granularity, not expression magnitude",
        ] {
            if seen.insert(line.to_string()) {
                lines.push(line.to_string());
            }
        }
        lines
    }

    fn genome_track_feature_detail_lines(feature: &Feature) -> Vec<String> {
        let mut lines = Vec::new();
        let mut seen = BTreeSet::new();
        for (label, keys) in [
            ("track_source", &["gentle_track_source"][..]),
            ("track_name", &["gentle_track_name"][..]),
            ("track_file", &["gentle_track_file"][..]),
            ("track_kind", &["gentle_generated"][..]),
            ("label", &["label", "name"][..]),
        ] {
            Self::push_first_feature_detail_line(&mut lines, &mut seen, feature, label, keys);
        }

        let chrom = Self::feature_qualifier_text(feature, "chromosome")
            .or_else(|| Self::feature_qualifier_text(feature, "chrom"));
        let start = Self::feature_qualifier_text(feature, "genomic_start_1based")
            .or_else(|| Self::feature_qualifier_text(feature, "start_1based"))
            .or_else(|| Self::feature_qualifier_text(feature, "vcf_pos_1based"))
            .or_else(|| {
                Self::feature_qualifier_text(feature, "bed_start_0based")
                    .and_then(|value| value.trim().parse::<usize>().ok())
                    .map(|start| start.saturating_add(1).to_string())
            });
        let end = Self::feature_qualifier_text(feature, "genomic_end_1based")
            .or_else(|| Self::feature_qualifier_text(feature, "end_1based"))
            .or_else(|| Self::feature_qualifier_text(feature, "vcf_pos_1based"))
            .or_else(|| Self::feature_qualifier_text(feature, "bed_end_0based"));
        if let (Some(chrom), Some(start), Some(end)) = (chrom, start, end) {
            let line = format!("genomic_interval: {chrom}:{start}..{end}");
            if seen.insert(line.clone()) {
                lines.push(line);
            }
        }

        if let Ok((from, to)) = feature.location.find_bounds()
            && to > from
        {
            let line = format!("local_interval: {}..{}", from + 1, to);
            if seen.insert(line.clone()) {
                lines.push(line);
            }
        }

        for (label, keys) in [
            ("local_strand", &["strand"][..]),
            ("bed_strand", &["bed_strand"][..]),
            ("score", &["score", "bed_score"][..]),
            ("bed_start_0based", &["bed_start_0based"][..]),
            ("bed_end_0based", &["bed_end_0based"][..]),
            ("vcf_id", &["vcf_id"][..]),
            ("vcf_ref", &["vcf_ref"][..]),
            ("vcf_alt", &["vcf_alt"][..]),
            ("variant_class", &["vcf_variant_class"][..]),
            ("experiment", &["experiment"][..]),
            ("note", &["note"][..]),
            ("db_xref", &["db_xref"][..]),
        ] {
            Self::push_first_feature_detail_line(&mut lines, &mut seen, feature, label, keys);
        }
        lines
    }

    fn exon_length_frame_detail_lines(feature: &Feature) -> Vec<String> {
        if !Self::is_exon_length_frame_cue_feature(feature) {
            return vec![];
        }
        let mut exon_ranges = Vec::new();
        collect_location_ranges_usize(&feature.location, &mut exon_ranges);
        if exon_ranges.is_empty() {
            let Ok((from, to)) = feature.location.find_bounds() else {
                return vec![];
            };
            if from < 0 || to <= from {
                return vec![];
            }
            exon_ranges.push((from as usize, to as usize));
        }
        exon_ranges.sort_unstable_by(|left, right| left.0.cmp(&right.0).then(left.1.cmp(&right.1)));
        exon_ranges.retain(|(start, end)| end > start);
        if exon_ranges.is_empty() {
            return vec![];
        }

        let mut mod_counts = [0usize; 3];
        let mut parts = Vec::new();
        for (idx, (start, end)) in exon_ranges.iter().copied().enumerate() {
            let cue = ExonLengthFrameCue::from_range(start, end);
            mod_counts[cue.length_mod3] = mod_counts[cue.length_mod3].saturating_add(1);
            if idx < 12 {
                parts.push(format!("{}bp->{}", cue.length_bp, cue.length_mod3));
            }
        }
        if exon_ranges.len() > parts.len() {
            parts.push(format!("+{} more", exon_ranges.len() - parts.len()));
        }

        let mut lines = Vec::new();
        lines.push(format!("exon_count: {}", exon_ranges.len()));
        lines.push(format!(
            "exon_length_mod3_counts: 0={} 1={} 2={}",
            mod_counts[0], mod_counts[1], mod_counts[2]
        ));
        lines.push(format!("exon_length_mod3_segments: {}", parts.join(", ")));
        if exon_ranges.len() == 1 {
            let cue = ExonLengthFrameCue::from_range(exon_ranges[0].0, exon_ranges[0].1);
            lines.push(format!(
                "exon_skip_frame_hint: {}",
                cue.skip_frame_hint(true)
            ));
        }
        lines
    }

    pub fn is_mcs_feature(feature: &Feature) -> bool {
        if Self::feature_has_qualifier_value(feature, "gentle_generated", "helper_mcs") {
            return true;
        }
        if Self::feature_has_qualifier(feature, "mcs_expected_sites")
            || Self::feature_has_qualifier(feature, "mcs_preset")
        {
            return true;
        }
        if !feature
            .kind
            .to_string()
            .eq_ignore_ascii_case("misc_feature")
        {
            return false;
        }
        ["label", "note", "gene", "name", "standard_name"]
            .into_iter()
            .filter_map(|key| Self::feature_qualifier_text(feature, key))
            .any(|value| Self::text_mentions_mcs(&value))
    }

    pub fn tfbs_group_label(feature: &Feature) -> Option<String> {
        if !Self::is_tfbs_feature(feature) {
            return None;
        }
        let tf_id = Self::feature_qualifier_text(feature, "tf_id");
        let tf_name = Self::first_nonempty_qualifier(
            feature,
            &["bound_moiety", "standard_name", "gene", "name"],
        );
        match (tf_name, tf_id) {
            (Some(name), Some(id)) => {
                if name.eq_ignore_ascii_case(&id) {
                    Some(name)
                } else {
                    Some(format!("{name} ({id})"))
                }
            }
            (Some(name), None) => Some(name),
            (None, Some(id)) => Some(id),
            (None, None) => {
                let fallback = Self::feature_name(feature);
                if fallback.trim().is_empty() {
                    Some("TFBS".to_string())
                } else {
                    Some(fallback)
                }
            }
        }
    }

    pub fn is_restriction_site_feature(feature: &Feature) -> bool {
        let kind = feature.kind.to_string().to_ascii_uppercase();
        if kind == "RESTRICTION_SITE" || kind.contains("RESTRICTION") {
            return true;
        }
        for key in [
            "enzyme",
            "restriction_enzyme",
            "enzyme_name",
            "rebase_enzyme",
        ] {
            if feature.qualifier_values(key).next().is_some() {
                return true;
            }
        }
        false
    }

    pub fn restriction_site_group_label(feature: &Feature) -> Option<String> {
        if !Self::is_restriction_site_feature(feature) {
            return None;
        }
        Self::first_nonempty_qualifier(
            feature,
            &[
                "enzyme",
                "restriction_enzyme",
                "enzyme_name",
                "rebase_enzyme",
                "label",
                "name",
            ],
        )
        .or_else(|| {
            let fallback = Self::feature_name(feature);
            if fallback.trim().is_empty() {
                Some("Restriction site".to_string())
            } else {
                Some(fallback)
            }
        })
    }

    pub fn is_repeat_feature(feature: &Feature) -> bool {
        is_repeat_feature(feature)
    }

    pub fn repeat_group_label(feature: &Feature) -> Option<String> {
        repeat_feature_display(feature).map(|repeat| repeat.group_label())
    }

    pub fn track_group_label(feature: &Feature) -> Option<String> {
        if !Self::is_track_feature(feature) {
            return None;
        }
        if Self::is_array_track_feature(feature) {
            return Self::array_group_label(feature);
        }
        let source = Self::feature_qualifier_text(feature, "gentle_track_source");
        let file_name = Self::feature_qualifier_text(feature, "gentle_track_file").and_then(|v| {
            Path::new(v.trim())
                .file_name()
                .map(|name| name.to_string_lossy().to_string())
        });
        let track_name = Self::first_nonempty_qualifier(feature, &["gentle_track_name", "name"]);
        let label = Self::feature_qualifier_text(feature, "label");

        match (source, file_name, track_name, label) {
            (Some(source), Some(file_name), Some(track_name), _) => {
                Some(format!("{source}: {file_name} ({track_name})"))
            }
            (Some(source), Some(file_name), None, _) => Some(format!("{source}: {file_name}")),
            (Some(source), None, Some(track_name), _) => Some(format!("{source}: {track_name}")),
            (None, Some(file_name), Some(track_name), _) => {
                Some(format!("{file_name} ({track_name})"))
            }
            (None, Some(file_name), None, _) => Some(file_name),
            (_, _, Some(track_name), _) => Some(track_name),
            (_, _, None, Some(label)) => Some(label),
            _ => Some("Unnamed track".to_string()),
        }
    }

    pub fn array_group_label(feature: &Feature) -> Option<String> {
        if !Self::is_array_track_feature(feature) {
            return None;
        }
        let platform = Self::feature_qualifier_text(feature, "gentle_array_platform")
            .or_else(|| Self::feature_qualifier_text(feature, "gentle_track_name"))
            .unwrap_or_else(|| "microarray".to_string());
        let dataset = Self::feature_qualifier_text(feature, "gentle_array_dataset");
        let source_label = match dataset {
            Some(dataset) if dataset.eq_ignore_ascii_case("probe_region_output") => {
                format!("Probe-region output / {platform}")
            }
            Some(dataset) if !dataset.eq_ignore_ascii_case(&platform) => {
                format!("{dataset} / {platform}")
            }
            _ => platform,
        };
        let contrast = Self::feature_qualifier_text(feature, "gentle_array_contrast");
        match contrast {
            Some(contrast) => Some(format!("Array: {source_label} ({contrast})")),
            None => Some(format!("Array: {source_label}")),
        }
    }

    pub fn vcf_variant_class(feature: &Feature) -> Option<String> {
        if !Self::is_vcf_track_feature(feature) {
            return None;
        }
        Self::feature_qualifier_text(feature, "vcf_variant_class").or_else(|| {
            let reference = Self::feature_qualifier_text(feature, "vcf_ref")?;
            let alt = Self::feature_qualifier_text(feature, "vcf_alt")?;
            let ref_len = reference.trim().len().max(1);
            let alt_trimmed = alt.trim();
            if alt_trimmed.starts_with('<')
                || alt_trimmed.ends_with('>')
                || alt_trimmed.contains('[')
                || alt_trimmed.contains(']')
                || alt_trimmed == "*"
            {
                return Some("SV".to_string());
            }
            let alt_len = alt_trimmed.len().max(1);
            if ref_len == 1 && alt_len == 1 {
                Some("SNP".to_string())
            } else if alt_len > ref_len {
                Some("INS".to_string())
            } else if alt_len < ref_len {
                Some("DEL".to_string())
            } else {
                Some("OTHER".to_string())
            }
        })
    }

    fn feature_qualifier_f64(feature: &Feature, key: &str) -> Option<f64> {
        feature
            .qualifier_values(key)
            .next()
            .and_then(|v| v.trim().parse::<f64>().ok())
    }

    pub fn array_feature_color(feature: &Feature) -> Color32 {
        let logfc = Self::feature_qualifier_f64(feature, "logFC").unwrap_or(0.0);
        let adj_p = Self::feature_qualifier_f64(feature, "adj_P_Val");
        let strength = (logfc.abs() / 3.0).clamp(0.0, 1.0);
        let alpha = match adj_p {
            Some(value) if value <= 0.01 => 235,
            Some(value) if value <= 0.05 => 205,
            Some(value) if value <= 0.10 => 170,
            Some(_) => 115,
            None => 135,
        };
        let neutral = (1.0 - strength) * 158.0;
        if logfc > 0.05 {
            Color32::from_rgba_unmultiplied(
                (neutral + strength * 220.0).round() as u8,
                (neutral + strength * 38.0).round() as u8,
                (neutral + strength * 38.0).round() as u8,
                alpha,
            )
        } else if logfc < -0.05 {
            Color32::from_rgba_unmultiplied(
                (neutral + strength * 37.0).round() as u8,
                (neutral + strength * 99.0).round() as u8,
                (neutral + strength * 235.0).round() as u8,
                alpha,
            )
        } else {
            Color32::from_rgba_unmultiplied(150, 150, 150, alpha)
        }
    }

    pub fn array_feature_confidence_stroke(feature: &Feature) -> Option<Stroke> {
        let adj_p = Self::feature_qualifier_f64(feature, "adj_P_Val")?;
        let color = if adj_p <= 0.05 {
            Color32::from_rgba_unmultiplied(20, 20, 20, 210)
        } else {
            Color32::from_rgba_unmultiplied(20, 20, 20, 90)
        };
        Some(Stroke::new(
            if adj_p <= 0.05 { 1.2_f32 } else { 0.6_f32 },
            color,
        ))
    }

    pub fn vcf_feature_passes_display_filter(
        feature: &Feature,
        criteria: &VcfDisplayCriteria,
    ) -> bool {
        if !Self::is_vcf_track_feature(feature) {
            return true;
        }
        let class = Self::vcf_variant_class(feature)
            .unwrap_or_else(|| "OTHER".to_string())
            .to_ascii_uppercase();
        let class_ok = match class.as_str() {
            "SNP" => criteria.show_snp,
            "INS" => criteria.show_ins,
            "DEL" => criteria.show_del,
            "SV" => criteria.show_sv,
            _ => criteria.show_other,
        };
        if !class_ok {
            return false;
        }
        if criteria.pass_only {
            let filter = Self::feature_qualifier_text(feature, "vcf_filter")
                .unwrap_or_default()
                .trim()
                .to_ascii_uppercase();
            if filter != "PASS" {
                return false;
            }
        }
        if criteria.use_min_qual || criteria.use_max_qual {
            let qual = Self::feature_qualifier_f64(feature, "vcf_qual")
                .or_else(|| Self::feature_qualifier_f64(feature, "score"));
            let Some(qual) = qual else {
                return false;
            };
            if criteria.use_min_qual && qual < criteria.min_qual {
                return false;
            }
            if criteria.use_max_qual && qual > criteria.max_qual {
                return false;
            }
        }
        if !criteria.required_info_keys.is_empty() {
            let info = Self::feature_qualifier_text(feature, "vcf_info").unwrap_or_default();
            let info_keys = info
                .split(';')
                .map(str::trim)
                .filter(|entry| !entry.is_empty())
                .map(|entry| {
                    entry
                        .split_once('=')
                        .map(|(key, _)| key.trim().to_ascii_uppercase())
                        .unwrap_or_else(|| entry.to_ascii_uppercase())
                })
                .collect::<std::collections::HashSet<_>>();
            if criteria
                .required_info_keys
                .iter()
                .map(|key| key.trim().to_ascii_uppercase())
                .any(|key| !info_keys.contains(&key))
            {
                return false;
            }
        }
        true
    }

    pub fn tfbs_feature_passes_display_filter(
        feature: &Feature,
        criteria: TfbsDisplayCriteria,
    ) -> bool {
        if !Self::is_tfbs_feature(feature) {
            return true;
        }
        if criteria.use_llr_bits {
            let Some(value) = Self::feature_qualifier_f64(feature, "llr_bits") else {
                return false;
            };
            if value < criteria.min_llr_bits {
                return false;
            }
        }
        if criteria.use_llr_quantile {
            let Some(value) = Self::feature_qualifier_f64(feature, "llr_quantile") else {
                return false;
            };
            if value < criteria.min_llr_quantile {
                return false;
            }
        }
        if criteria.use_true_log_odds_bits {
            let value = Self::feature_qualifier_f64(feature, "true_log_odds_bits")
                .or_else(|| Self::feature_qualifier_f64(feature, "log_odds_ratio_bits"));
            let Some(value) = value else {
                return false;
            };
            if value < criteria.min_true_log_odds_bits {
                return false;
            }
        }
        if criteria.use_true_log_odds_quantile {
            let value = Self::feature_qualifier_f64(feature, "true_log_odds_quantile")
                .or_else(|| Self::feature_qualifier_f64(feature, "log_odds_ratio_quantile"));
            let Some(value) = value else {
                return false;
            };
            if value < criteria.min_true_log_odds_quantile {
                return false;
            }
        }
        true
    }

    pub fn is_source_feature(feature: &Feature) -> bool {
        feature.kind.to_string().eq_ignore_ascii_case("SOURCE")
    }

    pub fn feature_name(feature: &Feature) -> String {
        let kind = feature.kind.to_string().to_ascii_uppercase();
        if let Some(repeat) = repeat_feature_display(feature) {
            return repeat.display_label();
        }
        if Self::is_regulatory_feature(feature)
            && let Some(reg_class) = Self::feature_qualifier_text(feature, "regulatory_class")
        {
            let note = Self::feature_qualifier_text(feature, "note");
            return if let Some(note) = note {
                format!("{reg_class}: {note}")
            } else {
                reg_class
            };
        }
        if Self::is_mcs_feature(feature) {
            for key in ["label", "standard_name", "name", "gene", "note"] {
                if let Some(value) = Self::feature_qualifier_text(feature, key)
                    && Self::text_mentions_mcs(&value)
                {
                    return Self::compact_mcs_label(&value);
                }
            }
            if let Some(value) = Self::first_nonempty_qualifier(
                feature,
                &["label", "standard_name", "name", "gene", "note"],
            ) {
                return Self::compact_mcs_label(&value);
            }
            return "MCS".to_string();
        }
        if kind == "MRNA"
            && let Some(name) = Self::first_nonempty_qualifier(
                feature,
                &[
                    "transcript_id",
                    "standard_name",
                    "product",
                    "label",
                    "name",
                    "gene",
                    "locus_tag",
                ],
            )
        {
            return name;
        }
        if kind == "GENE"
            && let Some(name) = Self::first_nonempty_qualifier(
                feature,
                &[
                    "gene",
                    "locus_tag",
                    "gene_synonym",
                    "label",
                    "name",
                    "standard_name",
                ],
            )
        {
            return name;
        }
        if Self::is_tfbs_feature(feature)
            && let Some(name) = Self::first_nonempty_qualifier(
                feature,
                &["bound_moiety", "standard_name", "name", "tf_id", "label"],
            )
        {
            return name;
        }
        for k in [
            "label",
            "name",
            "standard_name",
            "gene",
            "protein_id",
            "product",
            "region_name",
            "bound_moiety",
        ] {
            let label_text = match feature.qualifier_values(k).next() {
                Some(s) => s.to_owned(),
                None => continue,
            };
            if !label_text.trim().is_empty() {
                return label_text;
            }
        }

        match feature.location.find_bounds() {
            Ok((from, to)) => format!("{from}..{to}"),
            Err(_) => String::new(),
        }
    }

    pub fn feature_detail_lines(feature: &Feature) -> Vec<String> {
        if Self::is_array_track_feature(feature) {
            return Self::array_feature_detail_lines(feature);
        }
        if Self::is_repeat_feature(feature) {
            return Self::repeat_feature_detail_lines(feature);
        }
        if Self::is_track_feature(feature) {
            return Self::genome_track_feature_detail_lines(feature);
        }

        let mut lines = Self::exon_length_frame_detail_lines(feature);
        let kind = feature.kind.to_string().to_ascii_uppercase();
        let keys = if Self::is_regulatory_feature(feature) {
            vec![
                "regulatory_class",
                "standard_name",
                "function",
                "note",
                "experiment",
                "db_xref",
            ]
        } else if kind == "MRNA" {
            vec![
                "transcript_id",
                "product",
                "gene",
                "gene_synonym",
                "locus_tag",
                "note",
                "function",
                "experiment",
                "db_xref",
            ]
        } else if kind == "GENE" {
            vec![
                "gene",
                "gene_synonym",
                "locus_tag",
                "standard_name",
                "mcs_expected_sites",
                "note",
                "function",
                "experiment",
                "db_xref",
            ]
        } else {
            vec![
                "label",
                "product",
                "gene",
                "mcs_expected_sites",
                "note",
                "experiment",
                "db_xref",
            ]
        };
        for key in keys {
            for value in feature.qualifier_values(key) {
                let normalized = value.split_whitespace().collect::<Vec<_>>().join(" ");
                let normalized = normalized.trim();
                if !normalized.is_empty() {
                    lines.push(format!("{key}: {normalized}"));
                }
            }
        }
        lines
    }

    fn prioritized_detail_lines(
        details: &[String],
        prefixes: &[&str],
        fallback_take: usize,
        max_lines: usize,
    ) -> Vec<String> {
        let mut lines = Vec::new();
        let mut seen = BTreeSet::new();
        for prefix in prefixes {
            if let Some(line) = details.iter().find(|line| line.starts_with(prefix))
                && seen.insert(line.clone())
            {
                lines.push(line.clone());
            }
        }
        for line in details.iter().take(fallback_take) {
            if lines.len() >= max_lines {
                break;
            }
            if seen.insert(line.clone()) {
                lines.push(line.clone());
            }
        }
        lines.truncate(max_lines);
        lines
    }

    pub fn feature_tooltip_detail_lines(feature: &Feature) -> Vec<String> {
        let details = Self::feature_detail_lines(feature);
        if Self::is_array_track_feature(feature) {
            return Self::prioritized_detail_lines(
                &details,
                &[
                    "contrast:",
                    "logFC:",
                    "adj.P.Val:",
                    "feature_id:",
                    "transcript_cluster:",
                    "exon_id:",
                    "projection_status:",
                    "genomic_interval:",
                    "array_value_interpretation:",
                ],
                4,
                9,
            );
        }
        if Self::is_repeat_feature(feature) {
            return Self::prioritized_detail_lines(
                &details,
                &[
                    "repeat_name:",
                    "repeat_class:",
                    "repeat_family:",
                    "score:",
                    "divergence_percent:",
                    "genomic_interval:",
                ],
                4,
                8,
            );
        }
        if Self::is_track_feature(feature) {
            return Self::prioritized_detail_lines(
                &details,
                &[
                    "track_source:",
                    "track_name:",
                    "track_file:",
                    "genomic_interval:",
                    "score:",
                    "bed_strand:",
                    "local_strand:",
                    "note:",
                ],
                4,
                8,
            );
        }
        details.into_iter().take(4).collect()
    }

    pub fn feature_max_view_span_bp(
        feature: &Feature,
        regulatory_max_view_span_bp: usize,
    ) -> usize {
        if Self::is_source_feature(feature) {
            return 0;
        }
        if Self::is_repeat_feature(feature) {
            return 250_000;
        }
        if Self::is_regulatory_feature(feature) {
            return regulatory_max_view_span_bp;
        }
        match feature.kind.to_string().to_ascii_uppercase().as_str() {
            "CDS" | "GENE" | "MRNA" => 2_000_000,
            "TFBS" | "TF_BINDING_SITE" | "PROTEIN_BIND" => 200_000,
            "TRACK" => 250_000,
            "RESTRICTION_SITE" => 100_000,
            _ => 500_000,
        }
    }

    pub fn feature_visible_for_view_span(
        feature: &Feature,
        view_span_bp: usize,
        regulatory_max_view_span_bp: usize,
    ) -> bool {
        let max_span = Self::feature_max_view_span_bp(feature, regulatory_max_view_span_bp);
        max_span == 0 || view_span_bp <= max_span
    }

    pub fn feature_range_text(feature: &Feature) -> String {
        let Ok((from, to_exclusive)) = feature.location.find_bounds() else {
            return String::new();
        };
        if from < 0 || to_exclusive < 0 {
            return String::new();
        }
        let len = to_exclusive.saturating_sub(from);
        let start_1based = from.saturating_add(1);
        format!("{start_1based}..{to_exclusive} ({len} bp)")
    }
}

impl Widget for RenderDna {
    fn ui(self, ui: &mut Ui) -> Response {
        let available = ui.available_size_before_wrap();
        let safe_size = if available.x.is_finite()
            && available.y.is_finite()
            && available.x > 0.0
            && available.y > 0.0
        {
            Vec2::new(available.x, available.y)
        } else {
            Vec2::splat(1.0)
        };
        let interaction_id = self.interaction_id(ui);
        let (rect, _) = ui.allocate_exact_size(safe_size, Sense::hover());
        let response = ui.interact(rect, interaction_id, Sense::click_and_drag());
        self.render(ui, rect);
        response
    }
}

#[cfg(test)]
mod tests {
    use super::{GibsonOriginBand, RenderDna, kozak::MARKER_COLOR};
    use crate::{dna_display::DnaDisplay, dna_sequence::DNAsequence};
    use eframe::egui::{self, Color32, Sense, Widget};
    use gb_io::seq::{Feature, Location};
    use std::sync::{Arc, RwLock};

    fn make_feature(kind: &str, qualifiers: &[(&str, &str)]) -> Feature {
        Feature {
            kind: kind.to_string().into(),
            location: Location::simple_range(0, 10),
            qualifiers: qualifiers
                .iter()
                .map(|(k, v)| ((*k).to_string().into(), Some((*v).to_string())))
                .collect(),
        }
    }

    fn make_render_dna() -> RenderDna {
        let mut dna = DNAsequence::from_sequence("ACGTACGTACGT").expect("test sequence");
        dna.set_circular(false);
        RenderDna::new(
            Arc::new(RwLock::new(dna)),
            Arc::new(RwLock::new(DnaDisplay::default())),
        )
    }

    fn render_map_after_spacer(
        ctx: &egui::Context,
        render_dna: RenderDna,
        spacer_height: f32,
    ) -> egui::Response {
        let mut response = None;
        crate::egui_compat::show_central_panel_for_test_context(
            ctx,
            egui::CentralPanel::default(),
            |ui| {
                ui.allocate_exact_size(egui::vec2(10.0, spacer_height), Sense::hover());
                response = Some(render_dna.ui(ui));
            },
        );
        response.expect("map response")
    }

    #[test]
    fn gibson_product_origins_paint_both_topologies_and_clip_to_linear_viewport() {
        let visible = Color32::from_rgb(70, 116, 131);
        let offscreen = Color32::from_rgb(152, 100, 177);
        for circular in [false, true] {
            let mut dna = DNAsequence::from_sequence(&"ACGT".repeat(50)).unwrap();
            dna.set_circular(circular);
            let display = Arc::new(RwLock::new(DnaDisplay::default()));
            display.write().unwrap().set_linear_viewport(20, 30);
            let map = RenderDna::new(Arc::new(RwLock::new(dna)), display);
            let bands = [
                GibsonOriginBand { start: 10, end: 40, color: visible },
                GibsonOriginBand { start: 80, end: 150, color: offscreen },
            ];
            let ctx = egui::Context::default();
            ctx.begin_pass(egui::RawInput {
                screen_rect: Some(egui::Rect::from_min_size(egui::Pos2::ZERO, egui::vec2(640.0, 360.0))),
                ..Default::default()
            });
            crate::egui_compat::show_central_panel_for_test_context(
                &ctx, egui::CentralPanel::default(), |ui| {
                    let response = map.clone().ui(ui);
                    assert!(map.paint_gibson_origin_bands(ui, &response, &bands).is_none());
                },
            );
            let output = crate::egui_compat::end_test_pass(&ctx);
            let painted = |color| output.shapes.iter().any(|entry| match &entry.shape {
                egui::Shape::LineSegment { stroke, .. } => stroke.color == color,
                egui::Shape::Path(path) => path.stroke.color == egui::epaint::ColorMode::Solid(color),
                _ => false,
            });
            assert!(painted(visible));
            assert_eq!(painted(offscreen), circular);
        }
    }

    #[test]
    fn kozak_markers_are_opt_in_and_track_cds_edits_without_mutating_dna() {
        let sequence = "CCCCCCATGCCCCCCCCCCCCATGCCC";
        for circular in [false, true] {
            let mut dna = DNAsequence::from_sequence(sequence).expect("synthetic DNA");
            dna.set_circular(circular);
            let mut feature = make_feature("CDS", &[]);
            feature.location = Location::simple_range(6, 15);
            let expected_features = [feature.clone(), feature];
            dna.features_mut().extend(expected_features.iter().cloned());
            let generation = dna.feature_generation();
            let dna = Arc::new(RwLock::new(dna));
            let display = Arc::new(RwLock::new(DnaDisplay::default()));
            let renderer = RenderDna::new(Arc::clone(&dna), Arc::clone(&display));
            let ctx = egui::Context::default();
            let painted_markers = || {
                ctx.begin_pass(egui::RawInput {
                    screen_rect: Some(egui::Rect::from_min_size(
                        egui::Pos2::ZERO,
                        egui::vec2(640.0, 360.0),
                    )),
                    ..Default::default()
                });
                render_map_after_spacer(&ctx, renderer.clone(), 10.0);
                crate::egui_compat::end_test_pass(&ctx)
                    .shapes
                    .iter()
                    .filter(|clipped| match &clipped.shape {
                        egui::Shape::LineSegment { stroke, .. } => stroke.color == MARKER_COLOR,
                        egui::Shape::Path(path) => {
                            path.stroke.color == egui::epaint::ColorMode::Solid(MARKER_COLOR)
                        }
                        _ => false,
                    })
                    .count()
            };
            assert_eq!(painted_markers(), 0);
            display.write().unwrap().set_show_kozak_context(true);
            assert_eq!(
                painted_markers(),
                2,
                "one context and one tick; circular={circular}"
            );
            assert_eq!(renderer.get_selected_feature_id(), None);
            {
                let dna = dna.read().unwrap();
                assert_eq!(dna.features().as_slice(), &expected_features[..]);
                assert_eq!(dna.forward_bytes(), sequence.as_bytes());
                assert_eq!(dna.feature_generation(), generation);
            }
            if !circular {
                display.write().unwrap().set_linear_viewport(8, 12);
                assert_eq!(painted_markers(), 1, "clip the context to the viewport");
                display.write().unwrap().set_linear_viewport(10, 16);
                assert_eq!(painted_markers(), 0, "do not mark unannotated ATGs");
                display.write().unwrap().set_linear_viewport(0, 0);
                assert_eq!(painted_markers(), 2);
            }
            dna.write().unwrap().features_mut().clear();
            assert_eq!(
                painted_markers(),
                0,
                "do not draw stale marks after CDS removal"
            );
        }
    }

    #[test]
    fn render_dna_stable_id_does_not_steal_drag_after_layout_shift() {
        let ctx = egui::Context::default();
        let screen_rect = egui::Rect::from_min_size(egui::Pos2::ZERO, egui::vec2(300.0, 200.0));
        let render_dna = make_render_dna();
        let press_pos = egui::pos2(10.0, 15.0);

        ctx.begin_pass(egui::RawInput {
            screen_rect: Some(screen_rect),
            events: vec![
                egui::Event::PointerMoved(press_pos),
                egui::Event::PointerButton {
                    pos: press_pos,
                    button: egui::PointerButton::Primary,
                    pressed: true,
                    modifiers: egui::Modifiers::default(),
                },
            ],
            ..Default::default()
        });
        let first_response = render_map_after_spacer(&ctx, render_dna.clone(), 20.0);
        assert!(!first_response.rect.contains(press_pos));
        crate::egui_compat::discard_test_pass_output(&ctx);

        let move_pos = egui::pos2(10.0, 70.0);
        ctx.begin_pass(egui::RawInput {
            screen_rect: Some(screen_rect),
            events: vec![egui::Event::PointerMoved(move_pos)],
            ..Default::default()
        });
        let shifted_response = render_map_after_spacer(&ctx, render_dna, 40.0);

        assert!(shifted_response.rect.contains(move_pos));
        assert!(!shifted_response.drag_started());
        assert_ne!(ctx.dragged_id(), Some(shifted_response.id));
        crate::egui_compat::discard_test_pass_output(&ctx);
    }

    #[test]
    fn render_dna_bounds_transient_zero_available_size_to_minimal_rect() {
        let ctx = egui::Context::default();
        let screen_rect = egui::Rect::from_min_size(egui::Pos2::ZERO, egui::vec2(300.0, 200.0));

        ctx.begin_pass(egui::RawInput {
            screen_rect: Some(screen_rect),
            ..Default::default()
        });
        crate::egui_compat::show_central_panel_for_test_context(
            &ctx,
            egui::CentralPanel::default(),
            |ui| {
                let rect = egui::Rect::from_min_size(ui.min_rect().min, egui::Vec2::ZERO);
                let mut child =
                    ui.new_child(egui::UiBuilder::new().max_rect(rect).layout(*ui.layout()));
                let response = make_render_dna().ui(&mut child);

                assert!(response.rect.width() <= 1.0);
                assert!(response.rect.height() <= 1.0);
            },
        );
        crate::egui_compat::discard_test_pass_output(&ctx);
    }

    #[test]
    fn contextual_transcript_feature_detects_qualifier_tags() {
        let feature = make_feature(
            "mRNA",
            &[
                ("gentle_generated", "genome_annotation_projection"),
                ("gentle_context_layer", "contextual_transcript"),
            ],
        );
        assert!(RenderDna::is_contextual_transcript_feature(&feature));
    }

    #[test]
    fn contextual_transcript_feature_detects_legacy_projected_mrna_shape() {
        let feature = make_feature(
            "mRNA",
            &[
                ("chromosome", "1"),
                ("genomic_start_1based", "100"),
                ("genomic_end_1based", "200"),
            ],
        );
        assert!(RenderDna::is_contextual_transcript_feature(&feature));
    }

    #[test]
    fn contextual_transcript_feature_skips_synthetic_intrinsic_transcript() {
        let feature = make_feature(
            "mRNA",
            &[
                ("chromosome", "1"),
                ("genomic_start_1based", "100"),
                ("genomic_end_1based", "200"),
                ("synthetic_origin", "mrna_transcript_derived"),
            ],
        );
        assert!(!RenderDna::is_contextual_transcript_feature(&feature));
    }

    #[test]
    fn mcs_feature_detection_requires_explicit_mcs_hints() {
        let helper_feature = make_feature("misc_feature", &[("gentle_generated", "helper_mcs")]);
        assert!(RenderDna::is_mcs_feature(&helper_feature));

        let text_hint_feature = make_feature(
            "misc_feature",
            &[(
                "note",
                "Multiple Cloning Site (MCS); contains BamHI and EcoR I",
            )],
        );
        assert!(RenderDna::is_mcs_feature(&text_hint_feature));

        let gene_named_mcs = make_feature("gene", &[("gene", "MCS")]);
        assert!(!RenderDna::is_mcs_feature(&gene_named_mcs));
    }

    #[test]
    fn mcs_feature_name_prefers_compact_mcs_label() {
        let feature = make_feature(
            "misc_feature",
            &[(
                "note",
                "Multiple Cloning Site (MCS); contains BamHI and EcoR I",
            )],
        );
        assert_eq!(
            RenderDna::feature_name(&feature),
            "Multiple Cloning Site (MCS)"
        );
        assert_eq!(
            RenderDna::feature_color(&feature),
            Color32::from_rgb(0, 136, 156)
        );
    }

    #[test]
    fn variation_feature_uses_snp_accent_color() {
        let feature = make_feature("variation", &[("gentle_generated", "dbsnp_variant_marker")]);
        assert_eq!(
            RenderDna::feature_color(&feature),
            Color32::from_rgb(225, 127, 15)
        );
    }

    #[test]
    fn variation_feature_detection_is_kind_based() {
        let feature = make_feature("variation", &[("label", "rs9923231")]);
        assert!(RenderDna::is_variation_feature(&feature));
    }

    #[test]
    fn tfbs_feature_name_prefers_bound_moiety() {
        let feature = make_feature(
            "TFBS",
            &[
                ("label", "TFBS MA0079.5"),
                ("tf_id", "MA0079.5"),
                ("bound_moiety", "SP1"),
            ],
        );
        assert_eq!(RenderDna::feature_name(&feature), "SP1");
    }

    #[test]
    fn repeatmasker_feature_name_group_and_color_reflect_repeat_class() {
        let feature = make_feature(
            "repeat_region",
            &[
                ("repName", "AluY"),
                ("repClass", "SINE"),
                ("repFamily", "Alu"),
            ],
        );

        assert_eq!(RenderDna::feature_name(&feature), "AluY (SINE / Alu)");
        assert_eq!(
            RenderDna::repeat_group_label(&feature).as_deref(),
            Some("SINE / Alu")
        );
        assert_eq!(
            RenderDna::feature_color(&feature),
            Color32::from_rgb(14, 116, 144)
        );
    }

    #[test]
    fn exon_feature_details_include_length_mod3_frame_hint() {
        let feature = make_feature("exon", &[("label", "exon 2")]);

        assert_eq!(
            RenderDna::feature_detail_lines(&feature),
            vec![
                "exon_count: 1",
                "exon_length_mod3_counts: 0=0 1=1 2=0",
                "exon_length_mod3_segments: 10bp->1",
                "exon_skip_frame_hint: whole-exon omission changes coding-frame length",
                "label: exon 2",
            ]
        );
    }

    #[test]
    fn repeatmasker_feature_details_split_class_family_and_derive_divergence() {
        let feature = make_feature(
            "repeat_region",
            &[
                ("repName", "L1PA2"),
                ("repClass", "LINE/L1"),
                ("milliDiv", "32"),
            ],
        );

        let details = RenderDna::feature_detail_lines(&feature);
        assert_eq!(
            details,
            vec![
                "repeat_source: RepeatMasker",
                "repeat_summary: L1PA2 (LINE / L1)",
                "repeat_name: L1PA2",
                "repeat_class: LINE",
                "repeat_family: L1",
                "divergence_percent: 3.2",
                "milli_div: 32",
            ]
        );
    }

    #[test]
    fn repeatmasker_feature_details_accept_raw_ucsc_table_fields() {
        let feature = make_feature(
            "repeat_region",
            &[
                ("bin", "585"),
                ("swScore", "800"),
                ("milliDiv", "45"),
                ("milliDel", "3"),
                ("milliIns", "1"),
                ("genoName", "chr7"),
                ("genoStart", "55000000"),
                ("genoEnd", "55000120"),
                ("genoLeft", "-104000000"),
                ("strand", "+"),
                ("repName", "MER20"),
                ("repClass", "DNA/hAT-Charlie"),
                ("repFamily", "MER20"),
                ("repStart", "12"),
                ("repEnd", "132"),
                ("repLeft", "0"),
                ("id", "12345"),
            ],
        );

        let details = RenderDna::feature_detail_lines(&feature);
        assert_eq!(
            details,
            vec![
                "repeat_source: UCSC rmsk",
                "repeat_summary: MER20 (DNA transposon / MER20)",
                "repeat_name: MER20",
                "repeat_class: DNA transposon",
                "repeat_family: MER20",
                "local_strand: +",
                "genomic_interval: chr7:55000001..55000120",
                "repeat_consensus_interval: 12..132 (left 0)",
                "score: 800",
                "divergence_percent: 4.5",
                "milli_div: 45",
                "milli_del: 3",
                "milli_ins: 1",
                "rmsk_table_id: 12345",
                "geno_left: -104000000",
            ]
        );
    }

    #[test]
    fn repeatmasker_feature_details_summarize_ucsc_rmsk_qualifiers() {
        let feature = make_feature(
            "repeat_region",
            &[
                ("gentle_generated", "ucsc_rmsk"),
                (
                    "rmsk_index_path",
                    "data/resources/ucsc.rmsk.hg38.interval-index.json",
                ),
                ("rmsk_annotation_id", "chr1:100-200:AluY:42"),
                ("rmsk_row_offset", "41"),
                ("rmsk_bin", "585"),
                ("repName", "AluY"),
                ("rmsk_name", "AluY"),
                ("repClass", "SINE"),
                ("rmsk_class", "SINE"),
                ("repFamily", "Alu"),
                ("rmsk_family", "Alu"),
                ("repeat_alias", "SINE/Alu/AluY"),
                ("strand", "+"),
                ("rmsk_genomic_strand", "-"),
                ("chromosome", "chr1"),
                ("genomic_start_1based", "101"),
                ("genomic_end_1based", "200"),
                ("score", "1234"),
                ("swScore", "1234"),
                ("milliDiv", "18"),
                ("milliDel", "2"),
                ("milliIns", "0"),
                ("rmsk_divergence_percent", "1.8"),
                ("rmsk_clipped", "false"),
                ("note", "UCSC RepeatMasker rmsk interval"),
            ],
        );

        let details = RenderDna::feature_detail_lines(&feature);
        assert_eq!(
            details,
            vec![
                "repeat_source: UCSC rmsk",
                "repeat_summary: AluY (SINE / Alu)",
                "repeat_name: AluY",
                "repeat_class: SINE",
                "repeat_family: Alu",
                "repeat_alias: SINE/Alu/AluY",
                "local_strand: +",
                "genomic_strand: -",
                "genomic_interval: chr1:101..200",
                "score: 1234",
                "divergence_percent: 1.8",
                "milli_div: 18",
                "milli_del: 2",
                "milli_ins: 0",
                "clipped_to_sequence: false",
                "rmsk_annotation_id: chr1:100-200:AluY:42",
                "rmsk_row_offset: 41",
                "rmsk_bin: 585",
                "rmsk_index_path: data/resources/ucsc.rmsk.hg38.interval-index.json",
                "note: UCSC RepeatMasker rmsk interval",
            ]
        );
        assert!(!details.iter().any(|line| line.starts_with("repName:")));
        assert!(!details.iter().any(|line| line.starts_with("rmsk_name:")));
        let tooltip = RenderDna::feature_tooltip_detail_lines(&feature);
        assert!(tooltip.contains(&"repeat_name: AluY".to_string()));
        assert!(tooltip.contains(&"score: 1234".to_string()));
        assert!(tooltip.contains(&"divergence_percent: 1.8".to_string()));
    }

    #[test]
    fn array_feature_details_include_values_and_probe_metadata() {
        let feature = make_feature(
            "track",
            &[
                ("gentle_generated", "microarray_track_projection"),
                ("gentle_track_source", "Array"),
                ("gentle_array_dataset", "E-MTAB-14704"),
                ("gentle_array_platform", "Clariom D human"),
                ("gentle_array_coordinate_system", "hg19"),
                ("gentle_array_supported_genome_ids", "hg19,GRCh37"),
                ("gentle_array_anchor_genome_id", "Human GRCh37"),
                ("gentle_array_anchor_chromosome", "chr1"),
                ("gentle_array_anchor_start_1based", "1001"),
                ("gentle_array_anchor_end_1based", "1100"),
                ("gentle_array_anchor_strand", "+"),
                (
                    "gentle_array_assembly_check",
                    "supported_genome_id_alias_matches_anchor",
                ),
                ("gentle_array_projection_method", "synthetic_interval_map"),
                (
                    "gentle_array_projection_status",
                    "mapped_unique_interval_block",
                ),
                ("gentle_array_native_chromosome", "chr1"),
                ("gentle_array_native_start_1based", "1010"),
                ("gentle_array_native_end_1based", "1020"),
                ("gentle_array_contrast", "AdTAp73alpha-AdGFP"),
                ("gentle_array_level", "probeset"),
                ("feature_id", "PSR0001"),
                ("transcript_cluster_id", "TC0001"),
                ("exon_id", "EX0001"),
                ("gentle_array_probe_type", "main"),
                ("logFC", "1.500000"),
                ("adj_P_Val", "0.020000"),
                ("AveExpr", "8.250000"),
                (
                    "gentle_array_value_summary",
                    "AdTAp73alpha-AdGFP logFC=1.500000 adj.P.Val=0.020000; AdTAp73beta-AdGFP logFC=-0.750000 adj.P.Val=0.120000",
                ),
            ],
        );
        assert!(RenderDna::is_array_track_feature(&feature));
        assert_eq!(
            RenderDna::array_group_label(&feature).as_deref(),
            Some("Array: E-MTAB-14704 / Clariom D human (AdTAp73alpha-AdGFP)")
        );
        let details = RenderDna::feature_detail_lines(&feature);
        assert!(details.contains(&"array_dataset: E-MTAB-14704".to_string()));
        assert!(details.contains(&"array_coordinate_system: hg19".to_string()));
        assert!(details.contains(&"array_supported_genomes: hg19,GRCh37".to_string()));
        assert!(details.contains(&"sequence_anchor_genome: Human GRCh37".to_string()));
        assert!(
            details
                .contains(&"assembly_check: supported_genome_id_alias_matches_anchor".to_string())
        );
        assert!(details.contains(&"projection_method: synthetic_interval_map".to_string()));
        assert!(details.contains(&"projection_status: mapped_unique_interval_block".to_string()));
        assert!(details.contains(&"native_array_interval: chr1:1010..1020".to_string()));
        assert!(details.contains(&"sequence_anchor_interval: chr1:1001..1100 +".to_string()));
        assert!(details.contains(&"contrast: AdTAp73alpha-AdGFP".to_string()));
        assert!(details.contains(&"logFC: 1.500000".to_string()));
        assert!(details.contains(&"adj.P.Val: 0.020000".to_string()));
        assert!(details.contains(&"feature_id: PSR0001".to_string()));
        assert!(details.contains(&"transcript_cluster: TC0001".to_string()));
        assert!(details.contains(&"exon_id: EX0001".to_string()));
        assert!(details.iter().any(|line| {
            line.starts_with("array_value_interpretation:")
                && line.contains("logFC is the selected contrast effect size")
        }));
        assert!(
            details
                .iter()
                .any(|line| line.starts_with("array_projection_note:"))
        );
        assert!(
            details
                .iter()
                .any(|line| line.starts_with("array_level_note:"))
        );
        assert!(details.iter().any(|line| {
            line.starts_with("all_contrast_values:")
                && line.contains("AdTAp73beta-AdGFP logFC=-0.750000")
        }));
        let tooltip = RenderDna::feature_tooltip_detail_lines(&feature);
        assert!(tooltip.contains(&"contrast: AdTAp73alpha-AdGFP".to_string()));
        assert!(tooltip.contains(&"logFC: 1.500000".to_string()));
        assert!(tooltip.contains(&"adj.P.Val: 0.020000".to_string()));
        assert!(tooltip.contains(&"feature_id: PSR0001".to_string()));
        assert!(tooltip.contains(&"transcript_cluster: TC0001".to_string()));
        assert!(tooltip.contains(&"exon_id: EX0001".to_string()));
        assert!(tooltip.iter().any(|line| {
            line.starts_with("array_value_interpretation:")
                && line.contains("adj.P.Val is the multiple-testing adjusted p-value")
        }));
    }

    #[test]
    fn genome_track_feature_details_include_provenance_and_coordinates() {
        let feature = make_feature(
            "track",
            &[
                ("label", "tp73_cutrun_tap73alpha_peak"),
                ("gentle_generated", "genome_bed_track"),
                ("gentle_track_source", "BED"),
                ("gentle_track_name", "TP73 CUT&RUN proof BED"),
                (
                    "gentle_track_file",
                    "test_files/fixtures/evidence_viewer/tp73_cutrun_demo.bed",
                ),
                ("chromosome", "chr1"),
                ("bed_start_0based", "3652700"),
                ("bed_end_0based", "3652900"),
                ("score", "650.000000"),
                ("bed_strand", "+"),
                ("strand", "+"),
                (
                    "note",
                    "BED track 'TP73 CUT&RUN proof BED' from proof fixture",
                ),
            ],
        );

        assert_eq!(
            RenderDna::track_group_label(&feature).as_deref(),
            Some("BED: tp73_cutrun_demo.bed (TP73 CUT&RUN proof BED)")
        );
        let details = RenderDna::feature_detail_lines(&feature);
        assert!(details.contains(&"track_source: BED".to_string()));
        assert!(details.contains(&"track_name: TP73 CUT&RUN proof BED".to_string()));
        assert!(details.contains(&"track_kind: genome_bed_track".to_string()));
        assert!(details.contains(&"genomic_interval: chr1:3652701..3652900".to_string()));
        assert!(details.contains(&"local_interval: 1..10".to_string()));
        assert!(details.contains(&"score: 650.000000".to_string()));
        assert!(details.contains(&"bed_strand: +".to_string()));
        assert!(
            details
                .iter()
                .any(|line| line.contains("TP73 CUT&RUN proof BED"))
        );
        let tooltip = RenderDna::feature_tooltip_detail_lines(&feature);
        assert!(tooltip.contains(&"track_source: BED".to_string()));
        assert!(tooltip.contains(&"track_name: TP73 CUT&RUN proof BED".to_string()));
        assert!(tooltip.contains(&"score: 650.000000".to_string()));
        assert!(tooltip.contains(&"bed_strand: +".to_string()));
    }
}
