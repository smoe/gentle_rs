//! Shared export surfaces for headless SVG rendering and snapshot generation.
//!
//! This module provides adapter-neutral SVG export functionality that allows
//! GENtle to generate publication-quality vector graphics without requiring a
//! running GUI. The same rendering logic used for interactive display is reused
//! here to ensure visual consistency between screen and export.
//!
//! ## Core Responsibilities
//!
//! - **Linear Sequence Exports**: Renders linear DNA maps as SVG with configurable
//!   dimensions, including all feature lanes, restriction sites, and analysis overlays.
//!   Supports both standard and compact layouts.
//!
//! - **Circular Sequence Exports**: Renders circular DNA maps (plasmids) as SVG
//!   with the origin at top, radial feature layout, and circular coordinate system.
//!
//! - **Feature Label Deduplication**: Intelligently avoids overlapping labels by
//!   tracking rendered label positions and skipping duplicates within a threshold.
//!
//! - **Sizing and Layout Constants**: Defines all SVG-specific dimensions at module
//!   level for consistency across exports. Constants are grouped by feature type
//!   (linear vs circular, feature vs regulatory vs variation).
//!
//! - **Text Measurement**: Provides accurate text bounding box calculations for
//!   SVG text elements, accounting for font metrics and monospace character widths.
//!
//! ## Design Principles
//!
//! - **Adapter-Neutral**: This module is used by CLI export commands, GUI export
//!   actions, MCP tool invocations, and automated workflows. All produce identical
//!   SVG output for identical inputs.
//!
//! - **Deterministic Output**: Given the same sequence, display settings, and
//!   export parameters, the generated SVG is byte-identical across runs and platforms.
//!
//! - **Publication-Ready**: SVG output uses appropriate defaults for publication
//!   (1200x700px for linear, with clear margins, readable fonts, and color schemes
//!   that work in both color and grayscale printing).
//!
//! - **Progressive Enhancement**: SVG includes semantic grouping (`<g>` elements)
//!   and metadata where applicable, making it amenable to post-processing.
//!
//! - **No External Dependencies**: SVG generation uses the pure-Rust `svg` crate
//!   and produces standalone SVG files without requiring external libraries.
//!
//! ## Invariants
//!
//! - Export dimensions are always positive (caller validates parameters)
//! - Empty sequences produce minimal valid SVG (not empty files)
//! - Label deduplication prevents visual overlap in dense regions
//! - All coordinates in SVG are non-negative
//!
//! ## Failure Modes
//!
//! - Invalid dimensions (zero or negative) are rejected before rendering
//! - Missing features are omitted from output without error
//! - Extremely long labels are truncated to prevent layout breakage
//! - Unicode in labels is preserved in SVG text elements
//!
//! ## Usage Examples
//!
//! CLI export:
//! ```bash
//! gentle_cli export sequence --format svg --output my_plasmid.svg
//! ```
//!
//! GUI export: `File -> Export -> SVG`
//!
//! MCP: `tools call gentle.export_sequence_svg`
//!
//! ## Constants Reference
//!
//! - `W`, `H`: Default SVG canvas dimensions (1200x700)
//! - `LINEAR_SVG_*`: Linear-specific padding and header dimensions
//! - `CIRCULAR_*`: Circular-specific sizing for labels and markers
//! - `*_DEDUP_DISTANCE_PX`: Minimum pixel separation for label deduplication

use crate::{
    dna_sequence::DNAsequence,
    engine::DisplaySettings,
    feature_location::{collect_location_ranges_usize, feature_is_reverse},
    gc_contents::GcContents,
    repeat_features::{is_repeat_feature, repeat_feature_display},
    restriction_enzyme::{RestrictionEnzymeKey, restriction_group_matches_display_mode},
};
use gb_io::seq::Feature;
use std::collections::{BTreeMap, HashMap, HashSet};
use svg::Document;
use svg::node::element::path::Data;
use svg::node::element::{Circle, Line, Path, Rectangle, Text};

mod expression;
pub use expression::export_expression_svg;

const W: f32 = 1200.0;
const H: f32 = 700.0;
const RE_LABEL_BASE_OFFSET: f32 = 76.0;
const RE_LABEL_ROW_HEIGHT: f32 = 12.0;
const FEATURE_SIDE_MARGIN: f32 = 22.0;
const FEATURE_LANE_GAP: f32 = 13.0;
const FEATURE_BLOCK_HEIGHT: f32 = 10.0;
const REGULATORY_SIDE_MARGIN: f32 = 5.0;
const REGULATORY_LANE_GAP: f32 = 6.0;
const REGULATORY_BLOCK_HEIGHT: f32 = 6.0;
const REGULATORY_GROUP_GAP: f32 = 5.0;
const FEATURE_LANE_PADDING: f32 = 5.0;
const REGULATORY_LANE_PADDING: f32 = 2.0;
const LINEAR_SVG_HEADER_HEIGHT: f32 = 44.0;
const LINEAR_SVG_BOTTOM_PADDING: f32 = 28.0;
const LINEAR_SVG_MIN_HEIGHT: f32 = 180.0;
const LINEAR_SVG_LEGEND_TOP_PADDING: f32 = 22.0;
const LINEAR_SVG_LEGEND_BOTTOM_PADDING: f32 = 18.0;
const LINEAR_SVG_LEGEND_LINE_HEIGHT: f32 = 14.0;
const LINEAR_SVG_LEGEND_MAX_CHARS: usize = 158;
const SVG_TEXT_ASCENT: f32 = 10.0;
const SVG_TEXT_DESCENT: f32 = 4.0;
const VARIATION_MARKER_STROKE_WIDTH: f32 = 2.0;
const VARIATION_MARKER_OVERSHOOT_PX: f32 = 5.0;
const VARIATION_MARKER_RADIUS: f32 = 2.5;
const LINEAR_TSS_TICK_HALF_HEIGHT: f32 = 8.0;
const LINEAR_TSS_ARROW_LENGTH: f32 = 14.0;
const LINEAR_TSS_ARROW_HALF_HEIGHT: f32 = 4.5;
const REGULATORY_LABEL_DEDUP_DISTANCE_PX: f32 = 18.0;
const FEATURE_LABEL_DEDUP_DISTANCE_PX: f32 = 26.0;
const CIRCULAR_FEATURE_STROKE_WIDTH: f32 = 6.0;
const CIRCULAR_VARIATION_MARKER_STROKE_WIDTH: f32 = 2.5;
const CIRCULAR_VARIATION_MARKER_RADIUS: f32 = 4.0;
const CIRCULAR_VARIATION_MARKER_LABEL_OFFSET: f32 = 22.0;
const CIRCULAR_TSS_STEM_LENGTH: f32 = 10.0;
const CIRCULAR_TSS_ARROW_LENGTH: f32 = 12.0;
const CIRCULAR_TSS_ARROW_HALF_WIDTH: f32 = 4.0;
const CIRCULAR_TITLE_FONT_SIZE: usize = 18;
const CIRCULAR_SUBTITLE_FONT_SIZE: usize = 14;
const CIRCULAR_FEATURE_LABEL_FONT_SIZE: usize = 12;
const CIRCULAR_RESTRICTION_LABEL_FONT_SIZE: f32 = 9.0;
const CIRCULAR_FEATURE_LABEL_SHIFT_STEP: f32 = 14.0;
const CIRCULAR_FEATURE_LABEL_SHIFT_ATTEMPTS: usize = 4;
const SVG_MONOSPACE_CHAR_WIDTH_FACTOR: f32 = 0.61;
const SVG_LABEL_COLLISION_PADDING: f32 = 6.0;
const CIRCULAR_FEATURE_LABEL_SIDE_GAP: f32 = 10.0;
const CIRCULAR_FUNCTIONAL_ANNOTATION_HOST_GAP: f32 = 10.0;
const CIRCULAR_FUNCTIONAL_ANNOTATION_LABEL_GAP: f32 = 18.0;

#[derive(Clone, Debug)]
struct FeatureVm {
    from: usize,
    to: usize,
    label: String,
    legend_line: Option<String>,
    color: String,
    kind_attr: String,
    kind_role: FeatureKindRole,
    is_gene: bool,
    is_promoter: bool,
    is_reverse: bool,
    is_pointy: bool,
    is_tfbs: bool,
    is_repeat: bool,
    is_track: bool,
    is_array_track: bool,
    is_regulatory: bool,
    is_variation: bool,
    has_transcription_direction: bool,
    is_fallback_label: bool,
    prefers_functional_host_anchor: bool,
    evidence_group_label: Option<String>,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
enum FeatureKindRole {
    Other,
    Regulatory,
    Cds,
    Mrna,
    Gene,
}

#[derive(Clone, Debug)]
struct LinearSvgFeatureLayout {
    features: Vec<FeatureVm>,
    lane_top_by_idx: Vec<usize>,
    lane_bottom_by_idx: Vec<usize>,
    lane_regulatory_top_by_idx: Vec<usize>,
    top_regular_extent: f32,
    regulatory_group_gap: f32,
    top_extent: f32,
    bottom_extent: f32,
}

#[derive(Clone, Debug)]
struct LinearSvgLegend {
    lines: Vec<String>,
}

#[derive(Clone, Copy, Debug)]
struct LinearExportViewport {
    start_bp: usize,
    end_bp_exclusive: usize,
    span_bp: usize,
}

#[derive(Clone, Copy, Debug)]
struct SvgRect {
    left: f32,
    top: f32,
    right: f32,
    bottom: f32,
}

impl SvgRect {
    fn intersects(&self, other: &Self) -> bool {
        self.left < other.right
            && self.right > other.left
            && self.top < other.bottom
            && self.bottom > other.top
    }

    fn expand(self, padding: f32) -> Self {
        Self {
            left: self.left - padding,
            top: self.top - padding,
            right: self.right + padding,
            bottom: self.bottom + padding,
        }
    }
}

#[derive(Clone, Debug)]
struct CircularTextPlacement {
    x: f32,
    y: f32,
    text_anchor: &'static str,
    occupied_rect: SvgRect,
}

#[derive(Clone, Debug)]
struct CircularRestrictionLabelPlacement {
    x1: f32,
    y1: f32,
    x2: f32,
    y2: f32,
    x3: f32,
    y3: f32,
    x4: f32,
    y4: f32,
    text_anchor: &'static str,
    label: String,
    font_color: &'static str,
    occupied_rect: SvgRect,
}

impl FeatureKindRole {
    fn dedupe_priority(self) -> u8 {
        match self {
            Self::Gene => 4,
            Self::Mrna => 3,
            Self::Cds => 2,
            Self::Regulatory => 1,
            Self::Other => 0,
        }
    }

    fn functional_host_priority(self) -> u8 {
        match self {
            Self::Cds => 3,
            Self::Mrna => 2,
            Self::Gene => 1,
            Self::Regulatory | Self::Other => 0,
        }
    }
}

fn feature_kind_role(feature: &Feature) -> FeatureKindRole {
    match feature.kind.to_string().to_ascii_uppercase().as_str() {
        "GENE" => FeatureKindRole::Gene,
        "MRNA" => FeatureKindRole::Mrna,
        "CDS" => FeatureKindRole::Cds,
        "PROMOTER" | "REGULATORY" => FeatureKindRole::Regulatory,
        _ => FeatureKindRole::Other,
    }
}

fn svg_attr_token(value: &str) -> String {
    let token = value
        .chars()
        .map(|c| {
            if c.is_ascii_alphanumeric() {
                c.to_ascii_lowercase()
            } else {
                '_'
            }
        })
        .collect::<String>()
        .trim_matches('_')
        .to_string();
    if token.is_empty() {
        "unknown".to_string()
    } else {
        token
    }
}

fn feature_prefers_functional_host_anchor(feature: &Feature) -> bool {
    if !feature
        .kind
        .to_string()
        .eq_ignore_ascii_case("MISC_FEATURE")
    {
        return false;
    }
    let Some(note) = feature_qualifier_text(feature, "note") else {
        return false;
    };
    let normalized = note.to_ascii_lowercase();
    (normalized.contains("factor xa") || normalized.contains("protease"))
        && (normalized.contains("recognition site") || normalized.contains("cleavage site"))
}

fn feature_name(feature: &Feature) -> (String, bool) {
    let kind = feature.kind.to_string().to_ascii_uppercase();
    if let Some(repeat) = repeat_feature_display(feature) {
        return (repeat.display_label(), false);
    }
    if is_regulatory_feature(feature)
        && let Some(reg_class) = feature_qualifier_text(feature, "regulatory_class")
    {
        let reg_class = reg_class.to_ascii_lowercase();
        if let Some(named_context) = first_nonempty_qualifier_text(
            feature,
            &["standard_name", "gene", "gene_name", "name", "label"],
        ) {
            if named_context.to_ascii_lowercase().contains(&reg_class) {
                return (named_context, false);
            }
            return (format!("{named_context} {reg_class}"), false);
        }
        if let Some(note) = feature_qualifier_text(feature, "note") {
            return (format!("{reg_class}: {note}"), false);
        }
        return (reg_class, false);
    }
    if is_tfbs_feature(feature) {
        for key in ["bound_moiety", "standard_name", "name", "tf_id", "label"] {
            if let Some(value) = feature_qualifier_text(feature, key) {
                return (value, false);
            }
        }
    }
    if matches!(kind.as_str(), "GENE" | "MRNA" | "CDS") {
        for key in ["gene", "gene_name", "standard_name", "name", "locus_tag"] {
            if let Some(value) = feature_qualifier_text(feature, key) {
                return (value, false);
            }
        }
        if kind == "CDS"
            && let Some(product) = feature_qualifier_text(feature, "product")
        {
            return (compact_product_label(&product), false);
        }
    }
    if kind == "MISC_FEATURE"
        && let Some(note) = feature_qualifier_text(feature, "note")
        && let Some(compact) = compact_misc_feature_label_from_note(&note)
    {
        return (compact, false);
    }
    for k in [
        "label",
        "name",
        "standard_name",
        "gene",
        "gene_name",
        "product",
        "protein_id",
        "region_name",
        "bound_moiety",
    ] {
        if let Some(s) = feature.qualifier_values(k).next() {
            let label_text = s.to_string();
            if !label_text.trim().is_empty() {
                if matches!(kind.as_str(), "GENE" | "MRNA" | "CDS")
                    && looks_like_accession_label(&label_text)
                {
                    return (String::new(), false);
                }
                return (label_text, false);
            }
        }
    }
    (
        match feature.location.find_bounds() {
            Ok((from, to)) => format!("{from}..{to}"),
            Err(_) => String::new(),
        },
        true,
    )
}

fn compact_product_label(product: &str) -> String {
    let compact = product.split_whitespace().collect::<Vec<_>>().join(" ");
    let compact = compact.trim();
    let lower = compact.to_ascii_lowercase();
    if lower.contains("glutathione s-transferase") {
        return "GST".to_string();
    }
    compact.to_string()
}

fn compact_misc_feature_label_from_note(note: &str) -> Option<String> {
    let compact = note.split_whitespace().collect::<Vec<_>>().join(" ");
    let compact = compact.trim();
    let lower = compact.to_ascii_lowercase();
    if lower.contains("multiple cloning site") || lower.contains("(mcs)") {
        return Some("MCS".to_string());
    }
    if lower.contains("factor xa") {
        return Some("factor Xa".to_string());
    }
    None
}

fn clean_note_summary(note: &str) -> String {
    note.split_whitespace().collect::<Vec<_>>().join(" ")
}

fn feature_legend_line(feature: &Feature, visible_label: &str) -> Option<String> {
    if visible_label.trim().is_empty() {
        return None;
    }
    let kind = feature.kind.to_string().to_ascii_uppercase();
    if let Some(repeat) = repeat_feature_display(feature) {
        return Some(format!("{}: {}", visible_label, repeat.group_label()));
    }
    if is_regulatory_feature(feature) {
        let note = feature_qualifier_text(feature, "note").unwrap_or_default();
        let note_lower = note.to_ascii_lowercase();
        let label_lower = visible_label.to_ascii_lowercase();
        if label_lower == "tac promoter" || note_lower.contains("inducible expression") {
            return Some(
                "tac promoter: inducible promoter for the fusion-expression cassette".to_string(),
            );
        }
        if label_lower == "bla promoter" {
            return Some("bla promoter: promoter for the beta-lactamase cassette".to_string());
        }
        if !note.trim().is_empty() {
            return Some(format!("{visible_label}: {}", clean_note_summary(&note)));
        }
    }
    if matches!(kind.as_str(), "GENE" | "MRNA" | "CDS")
        && let Some(product) = feature_qualifier_text(feature, "product")
    {
        let lower = product.to_ascii_lowercase();
        if lower.contains("glutathione s-transferase") {
            return Some(
                "Glutathione S-transferase (GST): fusion partner for tagged expression".to_string(),
            );
        }
        if lower.contains("beta-lactamase") {
            return Some("Beta-lactamase (bla): ampicillin resistance cassette".to_string());
        }
        if lower.contains("lac repressor") {
            return Some(
                "Lac repressor (lacIq): tighter repression of inducible expression".to_string(),
            );
        }
        return Some(format!("{product} ({visible_label})"));
    }
    if kind == "MISC_FEATURE"
        && let Some(note) = feature_qualifier_text(feature, "note")
    {
        let lower = note.to_ascii_lowercase();
        if lower.contains("multiple cloning site") || lower.contains("(mcs)") {
            return Some(
                "Multiple cloning site (MCS): unique cloning sites for insert design".to_string(),
            );
        }
        if lower.contains("factor xa") {
            return Some(
                "Factor Xa recognition site: protease cleavage site between tag and insert"
                    .to_string(),
            );
        }
        return Some(format!("{visible_label}: {}", clean_note_summary(&note)));
    }
    None
}

fn feature_has_visible_export_label(feature: &FeatureVm) -> bool {
    !feature.label.trim().is_empty() && !feature.is_fallback_label
}

fn should_plot_linear_feature_label(feature: &FeatureVm, x1: f32, x2: f32) -> bool {
    if !feature_has_visible_export_label(feature) {
        return false;
    }
    if feature.is_gene {
        return true;
    }
    if feature.is_tfbs {
        return false;
    }
    if feature.is_track {
        return false;
    }
    if feature.is_regulatory {
        let label_width = estimate_text_width(&feature.label);
        return label_width <= (x2 - x1).max(100.0) + 18.0;
    }
    true
}

fn should_skip_nearby_repeated_label(
    placed_labels: &[(String, f32)],
    label: &str,
    x: f32,
    distance_px: f32,
) -> bool {
    placed_labels.iter().any(|(placed_label, placed_x)| {
        placed_label == label && (placed_x - x).abs() <= distance_px
    })
}

fn looks_like_accession_label(label: &str) -> bool {
    let trimmed = label.trim();
    if trimmed.is_empty() {
        return false;
    }
    let upper = trimmed.to_ascii_uppercase();
    [
        "ENST", "ENSG", "ENSP", "ENSE", "NM_", "NR_", "XM_", "XR_", "NP_", "XP_", "YP_", "WP_",
        "NC_", "NG_", "NT_", "NW_", "AP_",
    ]
    .iter()
    .any(|prefix| upper.starts_with(prefix))
}

fn looks_like_compact_accession_or_locus(label: &str) -> bool {
    let trimmed = label.trim();
    if trimmed.is_empty() || trimmed.chars().any(|c| c.is_whitespace()) {
        return false;
    }
    if looks_like_accession_label(trimmed) {
        return true;
    }
    if trimmed.len() < 5 || trimmed.len() > 16 {
        return false;
    }
    let has_digit = trimmed.chars().any(|c| c.is_ascii_digit());
    let has_alpha = trimmed.chars().any(|c| c.is_ascii_alphabetic());
    let alnumish = trimmed
        .chars()
        .all(|c| c.is_ascii_alphanumeric() || c == '.' || c == '_');
    let uppercase_alpha = trimmed
        .chars()
        .filter(|c| c.is_ascii_alphabetic())
        .all(|c| c.is_ascii_uppercase());
    alnumish && has_digit && has_alpha && uppercase_alpha
}

fn compact_definition_title(definition: &str) -> Option<String> {
    let mut title = definition
        .split(['.', ';', ','])
        .next()
        .map(str::trim)
        .unwrap_or_default()
        .to_string();
    for suffix in [
        " cloning vector",
        " expression vector",
        " vector",
        " plasmid",
        " complete sequence",
        " complete cds",
    ] {
        if title.to_ascii_lowercase().ends_with(suffix) {
            let new_len = title.len().saturating_sub(suffix.len());
            title.truncate(new_len);
            title = title.trim().to_string();
        }
    }
    (!title.is_empty()).then_some(title)
}

pub(crate) fn circular_title_text(dna: &DNAsequence) -> String {
    let name = dna.name().clone().unwrap_or_default();
    let accession = dna
        .version()
        .or_else(|| dna.accession())
        .map(str::trim)
        .filter(|value| !value.is_empty())
        .map(ToString::to_string);
    let definition_title = dna.definition().and_then(compact_definition_title);

    let bench_name = if !name.trim().is_empty() && !looks_like_compact_accession_or_locus(&name) {
        Some(name.trim().to_string())
    } else {
        definition_title.or_else(|| (!name.trim().is_empty()).then_some(name.trim().to_string()))
    };

    match (bench_name, accession) {
        (Some(name), Some(accession)) if !name.contains(&accession) => {
            format!("{name} ({accession})")
        }
        (Some(name), _) => name,
        (None, Some(accession)) => accession,
        (None, None) => "<no name>".to_string(),
    }
}

pub(crate) fn presentation_annotation(
    feature: &Feature,
    len: usize,
) -> Option<(String, Vec<(usize, usize)>)> {
    use gb_io::seq::Location;

    fn is_exact_local(location: &Location, len: usize) -> bool {
        match location {
            Location::Range((from, before), (to, after)) => {
                !before.0
                    && !after.0
                    && *from >= 0
                    && from < to
                    && usize::try_from(*to).is_ok_and(|end| end <= len)
            }
            Location::Complement(inner) => is_exact_local(inner, len),
            Location::Join(parts) => {
                !parts.is_empty() && parts.iter().all(|part| is_exact_local(part, len))
            }
            _ => false,
        }
    }
    // Validate before unsigned conversion, so a bad joined part cannot silently disappear.
    if feature.kind.eq_ignore_ascii_case("source") || !is_exact_local(&feature.location, len) {
        return None;
    }
    let mut spans = Vec::new();
    collect_location_ranges_usize(&feature.location, &mut spans);
    let (label, fallback) = feature_name(feature);
    let label = if fallback && feature.kind.eq_ignore_ascii_case("rep_origin") {
        "ori".to_string()
    } else if fallback || label.trim().is_empty() {
        feature.kind.to_string()
    } else {
        label
    };
    Some((label, spans))
}

/// Collect cleavable reference-strand boundaries, independently of live view caches.
pub(crate) fn presentation_restriction_sites(
    dna: &DNAsequence,
    catalog: &HashMap<String, crate::restriction_enzyme::RestrictionEnzyme>,
    preferred: &[String],
    selection: &gentle_protocol::PlasmidRestrictionSelection,
) -> Result<Vec<gentle_render::plasmid_presentation::RestrictionSite>, String> {
    use crate::restriction_enzyme::{normalize_restriction_enzyme_name, restriction_display_mode_includes};
    use gentle_protocol::{PlasmidRestrictionSelection, RestrictionEnzymeDisplayMode};
    use gentle_render::plasmid_presentation::{MAX_RESTRICTION_SITES, RestrictionSite};
    use std::collections::BTreeSet;

    if dna.is_empty() || !dna.is_circular() {
        return Err("Restriction overlays require a nonempty circular sequence".into());
    }
    let preferred: HashSet<_> = preferred.iter().map(|name| normalize_restriction_enzyme_name(name)).collect();
    let (mut enzymes, mode) = match selection {
        PlasmidRestrictionSelection::Mode(mode) => (catalog.values().filter(|enzyme| {
            *mode != RestrictionEnzymeDisplayMode::PreferredOnly
                || preferred.contains(&normalize_restriction_enzyme_name(&enzyme.name))
        }).collect::<Vec<_>>(), *mode),
        PlasmidRestrictionSelection::Explicit { enzymes } => {
            if enzymes.is_empty() {
                return Err("Select at least one restriction enzyme".into());
            }
            let mut selected = Vec::new();
            for name in enzymes {
                let name = name.trim();
                let enzyme = if let Some(exact) = catalog.get(name) {
                    exact
                } else {
                    let mut matches = catalog.values().filter(|enzyme| enzyme.name.eq_ignore_ascii_case(name));
                    let enzyme = matches.next().ok_or_else(|| format!("Unknown restriction enzyme '{name}'"))?;
                    if matches.next().is_some() {
                        return Err(format!("Ambiguous restriction enzyme '{name}'; use its exact name"));
                    }
                    enzyme
                };
                selected.push(enzyme);
            }
            (selected, RestrictionEnzymeDisplayMode::AllInView)
        }
    };
    enzymes.sort_unstable_by(|a, b| a.name.cmp(&b.name));
    enzymes.dedup_by(|a, b| a.name == b.name);
    if dna.len().saturating_mul(enzymes.len()) > 25_000_000 {
        return Err("Too many sequence positions to scan; select fewer enzymes for the figure".into());
    }
    let len = dna.len();
    let normalize = |boundary: isize| boundary.rem_euclid(len as isize) as usize;
    let mut groups = BTreeMap::<usize, Vec<String>>::new();
    for enzyme in enzymes {
        let boundaries: BTreeSet<_> = enzyme.get_sites(dna, None).into_iter()
            .filter(|site| site.can_cleave(len, true))
            .filter_map(|site| site.strand_cut_positions_unwrapped())
            .map(|(forward, reverse)| (normalize(forward), normalize(reverse)))
            .collect();
        if !restriction_display_mode_includes(mode,
            preferred.contains(&normalize_restriction_enzyme_name(&enzyme.name)), boundaries.len() == 1)
        {
            continue;
        }
        for (forward, _) in boundaries {
            let names = groups.entry(if forward == 0 { len } else { forward }).or_default();
            if names.last() != Some(&enzyme.name) {
                names.push(enzyme.name.clone());
            }
            if groups.len() > MAX_RESTRICTION_SITES {
                return Err(format!("More than {MAX_RESTRICTION_SITES} cut positions; select fewer enzymes for the figure"));
            }
        }
    }
    Ok(groups.into_iter().map(|(after_base, enzymes)| RestrictionSite { after_base, enzymes }).collect())
}

#[cfg(test)]
#[test]
fn plasmid_figure_filters_cleavable_sites_and_coalesces_the_origin() {
    use gentle_protocol::{PlasmidRestrictionSelection as Select, RestrictionEnzymeDisplayMode::*};

    // Invented circle: two staggered EcoRI motifs; the first crosses position 1.
    let mut dna = DNAsequence::from_sequence("AATTCAACCCGGGGAATTCTTGCGG").unwrap();
    dna.set_circular(true);
    let mut catalog = crate::restriction_enzyme::restriction_enzyme_catalog([&dna]);
    catalog.retain(|name, _| name == "EcoRI" || name == "SmaI");
    let preferred = vec!["ecori".into()];
    let get = |mode| presentation_restriction_sites(&dna, &catalog, &preferred, &Select::Mode(mode)).unwrap();
    let preferred_sites = get(PreferredOnly);
    assert_eq!(preferred_sites.len(), 2);
    assert_eq!(preferred_sites.last().unwrap().after_base, dna.len());
    assert!(preferred_sites.iter().all(|site| site.enzymes == ["EcoRI"]));
    let unique = get(UniqueOnly);
    assert_eq!(unique.len(), 1);
    assert_eq!(unique[0].enzymes, ["SmaI"]);
    assert_eq!(get(PreferredAndUnique), get(AllInView));
    assert_eq!(get(AllInView).len(), 3);

    let mut twin = catalog["EcoRI"].clone();
    twin.name = "ToyTwin".into();
    catalog.insert(twin.name.clone(), twin);
    let selected = presentation_restriction_sites(
        &dna, &catalog, &preferred,
        &Select::Explicit { enzymes: vec!["ToyTwin".into(), "EcoRI".into()] },
    ).unwrap();
    assert_eq!(selected.len(), 2);
    for (site, previous) in selected.iter().zip(preferred_sites) {
        assert_eq!(site.after_base, previous.after_base);
        assert_eq!(site.enzymes, ["EcoRI", "ToyTwin"]);
    }
}

/// Render selected stored annotations through the existing presentation renderer.
pub(crate) fn render_plasmid_figure_svg(
    dna: &DNAsequence,
    feature_indices: &[usize],
    title: Option<&str>,
    style: gentle_protocol::PlasmidFigureStyle,
    sites: &[gentle_render::plasmid_presentation::RestrictionSite],
) -> Result<String, String> {
    use gentle_render::plasmid_presentation::{
        Background, MAX_REGIONS, Map, REGION_PALETTE, Region, RestrictionLayer,
        render_single_with_restrictions,
    };

    if !(1..=MAX_REGIONS).contains(&feature_indices.len()) {
        return Err(format!("Select 1-{MAX_REGIONS} distinct feature indices"));
    }
    let len = dna.len();
    let mut seen = HashSet::new();
    let mut regions = Vec::with_capacity(feature_indices.len());
    for (order, &index) in feature_indices.iter().enumerate() {
        if !seen.insert(index) {
            return Err(format!("Duplicate feature index {index}"));
        }
        let feature = dna
            .features()
            .get(index)
            .ok_or_else(|| format!("Feature index {index} is not in this sequence"))?;
        let (label, spans) = presentation_annotation(feature, len)
            .ok_or_else(|| format!("Feature index {index} has no eligible exact local spans"))?;
        regions.push(Region {
            label,
            rgb: REGION_PALETTE[order],
            spans,
        });
    }
    let default_title;
    let title = match title {
        Some(title) => title.trim(),
        None => {
            default_title = circular_title_text(dna);
            &default_title
        }
    };
    render_single_with_restrictions(
        &Map {
            title,
            len,
            regions: &regions,
            show_position_one: style.show_position_one,
        },
        style.label_font_px,
        if style.transparent_background {
            Background::Transparent
        } else {
            Background::White
        },
        style.restriction_sites.map(|layer| RestrictionLayer { sites, label_font_px: layer.label_font_px }),
    )
}

/// Render two or three circular maps with one shared scale. Labels and colors
/// are export-only overrides and never modify the stored annotations.
pub(crate) fn render_plasmid_comparison_svgs(
    inputs: &[(&DNAsequence, &gentle_protocol::PlasmidComparisonMap)],
    label_font_px: u16,
    transparent_background: bool,
    sites: &[Vec<gentle_render::plasmid_presentation::RestrictionSite>],
) -> Result<gentle_render::plasmid_presentation::Comparison, String> {
    use gentle_render::plasmid_presentation::{
        Background, MAX_LABEL_CHARS, MAX_REGIONS, Map, REGION_PALETTE, Region, RestrictionLayer,
        render_comparison_with_restrictions,
    };

    if sites.len() != inputs.len() {
        return Err("Supply one restriction-site collection per map".into());
    }
    let mut titles = Vec::with_capacity(inputs.len());
    let mut region_sets = Vec::with_capacity(inputs.len());
    for (dna, request) in inputs {
        if !(1..=MAX_REGIONS).contains(&request.regions.len()) {
            return Err(format!(
                "{}: select 1-{MAX_REGIONS} regions",
                request.seq_id
            ));
        }
        let mut seen = HashSet::new();
        let mut regions = Vec::with_capacity(request.regions.len());
        for (order, selected) in request.regions.iter().enumerate() {
            if !seen.insert(selected.feature_index) {
                return Err(format!(
                    "{}: duplicate feature index {}",
                    request.seq_id, selected.feature_index
                ));
            }
            let feature = dna.features().get(selected.feature_index).ok_or_else(|| {
                format!(
                    "{}: feature index {} is not in this sequence",
                    request.seq_id, selected.feature_index
                )
            })?;
            let (default_label, spans) =
                presentation_annotation(feature, dna.len()).ok_or_else(|| {
                    format!(
                        "{}: feature index {} has no eligible exact local spans",
                        request.seq_id, selected.feature_index
                    )
                })?;
            let label = selected
                .label
                .as_deref()
                .unwrap_or(&default_label)
                .trim()
                .to_string();
            if label.is_empty()
                || label.chars().count() > MAX_LABEL_CHARS
                || label.chars().any(char::is_control)
            {
                return Err(format!(
                    "{}: region labels must contain 1-{MAX_LABEL_CHARS} printable characters",
                    request.seq_id
                ));
            }
            regions.push(Region {
                label,
                rgb: selected.rgb.unwrap_or(REGION_PALETTE[order]),
                spans,
            });
        }
        titles.push(
            request
                .title
                .as_deref()
                .map(str::trim)
                .filter(|title| !title.is_empty())
                .map(ToOwned::to_owned)
                .unwrap_or_else(|| circular_title_text(dna)),
        );
        region_sets.push(regions);
    }
    let maps = inputs
        .iter()
        .enumerate()
        .map(|(index, (dna, request))| Map {
            title: titles[index].as_str(),
            len: dna.len(),
            regions: &region_sets[index],
            show_position_one: request.show_position_one,
        })
        .collect::<Vec<_>>();
    let layers = inputs
        .iter()
        .enumerate()
        .map(|(index, (_, request))| {
            request
                .restriction_sites
                .as_ref()
                .map(|style| RestrictionLayer {
                    sites: sites[index].as_slice(),
                    label_font_px: style.label_font_px,
                })
        })
        .collect::<Vec<_>>();
    render_comparison_with_restrictions(
        &maps,
        label_font_px,
        if transparent_background {
            Background::Transparent
        } else {
            Background::White
        },
        &layers,
    )
}

fn feature_color(feature: &Feature) -> String {
    if is_array_track_feature(feature) {
        return array_feature_color(feature);
    }
    if is_vcf_track_feature(feature) {
        let class = vcf_variant_class(feature)
            .unwrap_or_else(|| "OTHER".to_string())
            .to_ascii_uppercase();
        return match class.as_str() {
            "SNP" => "#e17f0f",
            "INS" => "#238c64",
            "DEL" => "#b42d2d",
            "SV" => "#5a5a1e",
            _ => "#5a5a5a",
        }
        .to_string();
    }
    if let Some(repeat) = repeat_feature_display(feature) {
        return repeat.class.color_hex().to_string();
    }
    if is_regulatory_feature(feature) {
        let regulatory_class = feature_qualifier_text(feature, "regulatory_class")
            .unwrap_or_default()
            .to_ascii_lowercase();
        if regulatory_class.contains("silencer") || regulatory_class.contains("repressor") {
            return "#be3232".to_string();
        }
        if regulatory_class.contains("enhancer") || regulatory_class.contains("activator") {
            return "#2d9641".to_string();
        }
    }
    match feature.kind.to_string().to_ascii_uppercase().as_str() {
        "CDS" => "#1f4fcc",
        "GENE" => "#1f4fcc",
        "MRNA" => "#b4640a",
        "PROMOTER" => "#43aaa1",
        "VARIATION" => "#e17f0f",
        "TFBS" | "TF_BINDING_SITE" | "PROTEIN_BIND" => "#238023",
        _ => "#6e6e6e",
    }
    .to_string()
}

fn rgb_hex(r: u8, g: u8, b: u8) -> String {
    format!("#{r:02x}{g:02x}{b:02x}")
}

fn array_feature_color(feature: &Feature) -> String {
    let logfc = feature_qualifier_f64(feature, "logFC").unwrap_or(0.0);
    let strength = (logfc.abs() / 3.0).clamp(0.0, 1.0);
    let neutral = (1.0 - strength) * 158.0;
    if logfc > 0.05 {
        rgb_hex(
            (neutral + strength * 220.0).round() as u8,
            (neutral + strength * 38.0).round() as u8,
            (neutral + strength * 38.0).round() as u8,
        )
    } else if logfc < -0.05 {
        rgb_hex(
            (neutral + strength * 37.0).round() as u8,
            (neutral + strength * 99.0).round() as u8,
            (neutral + strength * 235.0).round() as u8,
        )
    } else {
        "#969696".to_string()
    }
}

fn feature_pointy(feature: &Feature) -> bool {
    matches!(
        feature.kind.to_string().to_ascii_uppercase().as_str(),
        "CDS" | "GENE" | "MRNA" | "PROMOTER"
    )
}

fn has_transcription_direction(feature: &Feature) -> bool {
    matches!(
        feature.kind.to_string().to_ascii_uppercase().as_str(),
        "CDS" | "GENE" | "MRNA" | "PROMOTER"
    )
}

fn suppress_transcription_direction_marker(feature: &Feature) -> bool {
    for key in ["gentle_export_tss_marker", "gentle_hide_tss_marker"] {
        for value in feature.qualifier_values(key) {
            let normalized = value.trim().to_ascii_lowercase();
            if matches!(
                normalized.as_str(),
                "none" | "hide" | "hidden" | "off" | "false"
            ) {
                return true;
            }
        }
    }
    false
}

fn is_tfbs_feature(feature: &Feature) -> bool {
    matches!(
        feature.kind.to_string().to_ascii_uppercase().as_str(),
        "TFBS" | "TF_BINDING_SITE" | "PROTEIN_BIND"
    )
}

fn is_variation_feature(feature: &Feature) -> bool {
    feature.kind.to_string().eq_ignore_ascii_case("VARIATION")
}

fn is_promoter_feature(feature: &Feature) -> bool {
    feature.kind.to_string().eq_ignore_ascii_case("PROMOTER")
}

fn is_track_feature(feature: &Feature) -> bool {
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

fn is_array_track_feature(feature: &Feature) -> bool {
    feature
        .qualifier_values("gentle_track_source")
        .any(|value| value.trim().eq_ignore_ascii_case("Array"))
        || feature.qualifier_values("gentle_generated").any(|value| {
            value
                .trim()
                .eq_ignore_ascii_case("microarray_track_projection")
        })
}

fn is_track_like_feature(feature: &Feature) -> bool {
    is_track_feature(feature)
        || is_array_track_feature(feature)
        || feature
            .qualifier_values("gentle_track_source")
            .any(|value| !value.trim().is_empty())
}

fn is_vcf_track_feature(feature: &Feature) -> bool {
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

fn is_regulatory_feature(feature: &Feature) -> bool {
    if is_repeat_feature(feature) {
        return false;
    }
    let kind = feature.kind.to_string().to_ascii_uppercase();
    is_tfbs_feature(feature)
        || kind.contains("REGULATORY")
        || (kind == "MISC_FEATURE" && has_regulatory_hint(feature))
        || is_track_feature(feature)
}

fn feature_qualifier_f64(feature: &Feature, key: &str) -> Option<f64> {
    feature
        .qualifier_values(key)
        .next()
        .and_then(|v| v.trim().parse::<f64>().ok())
}

fn feature_qualifier_text(feature: &Feature, key: &str) -> Option<String> {
    feature
        .qualifier_values(key)
        .map(|value| value.split_whitespace().collect::<Vec<_>>().join(" "))
        .map(|value| value.trim().to_string())
        .find(|value| !value.is_empty())
}

fn first_nonempty_qualifier_text(feature: &Feature, keys: &[&str]) -> Option<String> {
    for key in keys {
        if let Some(value) = feature_qualifier_text(feature, key) {
            return Some(value);
        }
    }
    None
}

fn vcf_variant_class(feature: &Feature) -> Option<String> {
    if !is_vcf_track_feature(feature) {
        return None;
    }
    feature_qualifier_text(feature, "vcf_variant_class").or_else(|| {
        let reference = feature_qualifier_text(feature, "vcf_ref")?;
        let alt = feature_qualifier_text(feature, "vcf_alt")?;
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

fn tfbs_feature_passes_display_filter(feature: &Feature, display: &DisplaySettings) -> bool {
    if !is_tfbs_feature(feature) {
        return true;
    }
    if display.tfbs_display_use_llr_bits {
        let Some(value) = feature_qualifier_f64(feature, "llr_bits") else {
            return false;
        };
        if value < display.tfbs_display_min_llr_bits {
            return false;
        }
    }
    if display.tfbs_display_use_llr_quantile {
        let Some(value) = feature_qualifier_f64(feature, "llr_quantile") else {
            return false;
        };
        if value < display.tfbs_display_min_llr_quantile {
            return false;
        }
    }
    if display.tfbs_display_use_true_log_odds_bits {
        let value = feature_qualifier_f64(feature, "true_log_odds_bits")
            .or_else(|| feature_qualifier_f64(feature, "log_odds_ratio_bits"));
        let Some(value) = value else {
            return false;
        };
        if value < display.tfbs_display_min_true_log_odds_bits {
            return false;
        }
    }
    if display.tfbs_display_use_true_log_odds_quantile {
        let value = feature_qualifier_f64(feature, "true_log_odds_quantile")
            .or_else(|| feature_qualifier_f64(feature, "log_odds_ratio_quantile"));
        let Some(value) = value else {
            return false;
        };
        if value < display.tfbs_display_min_true_log_odds_quantile {
            return false;
        }
    }
    true
}

fn vcf_feature_passes_display_filter(feature: &Feature, display: &DisplaySettings) -> bool {
    if !is_vcf_track_feature(feature) {
        return true;
    }
    let class = vcf_variant_class(feature)
        .unwrap_or_else(|| "OTHER".to_string())
        .to_ascii_uppercase();
    let class_ok = match class.as_str() {
        "SNP" => display.vcf_display_show_snp,
        "INS" => display.vcf_display_show_ins,
        "DEL" => display.vcf_display_show_del,
        "SV" => display.vcf_display_show_sv,
        _ => display.vcf_display_show_other,
    };
    if !class_ok {
        return false;
    }
    if display.vcf_display_pass_only {
        let filter = feature_qualifier_text(feature, "vcf_filter")
            .unwrap_or_default()
            .trim()
            .to_ascii_uppercase();
        if filter != "PASS" {
            return false;
        }
    }
    if display.vcf_display_use_min_qual || display.vcf_display_use_max_qual {
        let qual = feature_qualifier_f64(feature, "vcf_qual")
            .or_else(|| feature_qualifier_f64(feature, "score"));
        let Some(qual) = qual else {
            return false;
        };
        if display.vcf_display_use_min_qual && qual < display.vcf_display_min_qual {
            return false;
        }
        if display.vcf_display_use_max_qual && qual > display.vcf_display_max_qual {
            return false;
        }
    }
    if !display.vcf_display_required_info_keys.is_empty() {
        let info = feature_qualifier_text(feature, "vcf_info").unwrap_or_default();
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
            .collect::<HashSet<_>>();
        if display
            .vcf_display_required_info_keys
            .iter()
            .map(|key| key.trim().to_ascii_uppercase())
            .any(|key| !info_keys.contains(&key))
        {
            return false;
        }
    }
    true
}

fn basename_for_legend(path: &str) -> String {
    path.rsplit(['/', '\\'])
        .next()
        .unwrap_or(path)
        .trim()
        .to_string()
}

fn track_evidence_group_label(feature: &Feature) -> Option<String> {
    if !is_track_like_feature(feature) {
        return None;
    }
    let source = feature_qualifier_text(feature, "gentle_track_source")
        .unwrap_or_else(|| "Track".to_string());
    if source.eq_ignore_ascii_case("Array") {
        let contrast = feature_qualifier_text(feature, "gentle_array_contrast")
            .or_else(|| feature_qualifier_text(feature, "gentle_track_name"));
        let dataset = feature_qualifier_text(feature, "gentle_array_dataset");
        return Some(match (contrast, dataset) {
            (Some(contrast), Some(dataset)) => format!("Array {dataset} {contrast}"),
            (Some(contrast), None) => format!("Array {contrast}"),
            (None, Some(dataset)) => format!("Array {dataset}"),
            (None, None) => "Array projection".to_string(),
        });
    }
    let track_name = feature_qualifier_text(feature, "gentle_track_name")
        .or_else(|| feature_qualifier_text(feature, "name"))
        .or_else(|| feature_qualifier_text(feature, "label"));
    let file_name =
        feature_qualifier_text(feature, "gentle_track_file").map(|path| basename_for_legend(&path));
    Some(match (track_name, file_name) {
        (Some(track), Some(file)) => format!("{source} {track} ({file})"),
        (Some(track), None) => format!("{source} {track}"),
        (None, Some(file)) => format!("{source} {file}"),
        (None, None) => source,
    })
}

fn compact_count_summary(counts: &BTreeMap<String, usize>, max_items: usize) -> String {
    let mut parts = counts
        .iter()
        .take(max_items)
        .map(|(label, count)| {
            if *count == 1 {
                label.clone()
            } else {
                format!("{label} x{count}")
            }
        })
        .collect::<Vec<_>>();
    let omitted = counts.len().saturating_sub(max_items);
    if omitted > 0 {
        parts.push(format!("... {omitted} more"));
    }
    parts.join(", ")
}

fn wrap_legend_line(line: &str) -> Vec<String> {
    if line.chars().count() <= LINEAR_SVG_LEGEND_MAX_CHARS {
        return vec![line.to_string()];
    }
    let mut ret = Vec::new();
    let mut current = String::new();
    for word in line.split_whitespace() {
        let next_len = current
            .chars()
            .count()
            .saturating_add(word.chars().count())
            .saturating_add(usize::from(!current.is_empty()));
        if next_len > LINEAR_SVG_LEGEND_MAX_CHARS && !current.is_empty() {
            ret.push(current);
            current = String::from("  ");
        }
        if !current.trim().is_empty() {
            current.push(' ');
        }
        current.push_str(word);
    }
    if !current.trim().is_empty() {
        ret.push(current);
    }
    ret
}

fn linear_svg_provenance_line(
    dna: &DNAsequence,
    viewport: LinearExportViewport,
    len: usize,
) -> String {
    let sequence_name = dna
        .name()
        .as_deref()
        .filter(|value| !value.trim().is_empty())
        .unwrap_or("<no name>");
    let accession = dna
        .version()
        .or_else(|| dna.accession())
        .map(str::trim)
        .filter(|value| !value.is_empty());
    let source = match accession {
        Some(accession) if accession != sequence_name => {
            format!("{sequence_name} / {accession}")
        }
        _ => sequence_name.to_string(),
    };
    format!(
        "Provenance: sequence {source}; local view {}..{} ({} bp of {} bp).",
        viewport.start_bp.saturating_add(1),
        viewport.end_bp_exclusive,
        viewport.span_bp,
        len
    )
}

fn build_linear_svg_legend(
    dna: &DNAsequence,
    display: &DisplaySettings,
    viewport: LinearExportViewport,
    features: &[FeatureVm],
) -> LinearSvgLegend {
    let mut tfbs_counts: BTreeMap<String, usize> = BTreeMap::new();
    let mut track_counts: BTreeMap<String, usize> = BTreeMap::new();
    let mut repeat_counts: BTreeMap<String, usize> = BTreeMap::new();
    let mut regulatory_counts: BTreeMap<String, usize> = BTreeMap::new();
    let mut has_gene_or_cds = false;
    let mut has_transcript = false;
    let mut has_tss = false;
    let mut has_variation = false;

    for feature in features {
        has_gene_or_cds |= matches!(
            feature.kind_role,
            FeatureKindRole::Gene | FeatureKindRole::Cds
        );
        has_transcript |= matches!(feature.kind_role, FeatureKindRole::Mrna)
            || feature.is_promoter
            || feature.kind_attr == "promoter";
        has_tss |= feature.has_transcription_direction;
        has_variation |= feature.is_variation;
        if feature.is_tfbs {
            if feature_has_visible_export_label(feature) {
                *tfbs_counts.entry(feature.label.clone()).or_insert(0) += 1;
            }
        } else if feature.is_track {
            let label = feature
                .evidence_group_label
                .clone()
                .filter(|value| !value.trim().is_empty())
                .unwrap_or_else(|| "external track".to_string());
            *track_counts.entry(label).or_insert(0) += 1;
        } else if feature.is_repeat {
            if feature_has_visible_export_label(feature) {
                *repeat_counts.entry(feature.label.clone()).or_insert(0) += 1;
            }
        } else if feature.is_regulatory && feature_has_visible_export_label(feature) {
            *regulatory_counts.entry(feature.label.clone()).or_insert(0) += 1;
        }
    }

    let mut lines = vec![
        "Legend: blue gene/CDS span; orange transcript/promoter span; kinked arrow marks transcription start site and strand direction; black baseline is local DNA coordinate axis.".to_string(),
    ];
    if display.show_gc_contents {
        lines.push("GC strip: green-to-brown band below/above the axis summarizes local GC content in fixed bins.".to_string());
    }
    if display.show_restriction_enzymes {
        lines.push(
            "Restriction sites: vertical ticks cross the axis; labels name the enzymes passing the current display filter.".to_string(),
        );
    }
    if !tfbs_counts.is_empty() {
        lines.push(format!(
            "TFBS motif hits: thin green blocks; motif labels are summarized here to avoid collisions: {}.",
            compact_count_summary(&tfbs_counts, 10)
        ));
    }
    if !track_counts.is_empty() {
        lines.push(format!(
            "External evidence tracks: BED/other imported evidence is grey; array projections use logFC color (red positive, blue negative, grey near zero; stronger color for larger absolute logFC). Grouped provenance: {}.",
            compact_count_summary(&track_counts, 8)
        ));
    }
    if !repeat_counts.is_empty() {
        lines.push(format!(
            "Repeats: colored repeat blocks summarize RepeatMasker-style annotations: {}.",
            compact_count_summary(&repeat_counts, 8)
        ));
    }
    if !regulatory_counts.is_empty() {
        lines.push(format!(
            "Regulatory annotations: red/green/teal bars indicate annotated regulatory regions: {}.",
            compact_count_summary(&regulatory_counts, 6)
        ));
    }
    if has_variation {
        lines.push(
            "Variants: orange baseline lollipops mark sequence variants in the current view."
                .to_string(),
        );
    }
    if !has_gene_or_cds && !has_transcript && !has_tss {
        lines.push(
            "No gene, transcript, or transcription-start annotations are visible in this view."
                .to_string(),
        );
    }
    lines.push(linear_svg_provenance_line(dna, viewport, dna.len()));

    let wrapped = lines
        .into_iter()
        .flat_map(|line| wrap_legend_line(&line))
        .collect::<Vec<_>>();
    LinearSvgLegend { lines: wrapped }
}

fn linear_svg_legend_height(legend: &LinearSvgLegend) -> f32 {
    if legend.lines.is_empty() {
        0.0
    } else {
        LINEAR_SVG_LEGEND_TOP_PADDING
            + LINEAR_SVG_LEGEND_BOTTOM_PADDING
            + LINEAR_SVG_LEGEND_LINE_HEIGHT * legend.lines.len() as f32
    }
}

fn append_linear_svg_legend(
    mut doc: Document,
    legend: &LinearSvgLegend,
    legend_top: f32,
    canvas_height: f32,
) -> Document {
    if legend.lines.is_empty() {
        return doc;
    }
    let panel_x = 18.0;
    let panel_y = legend_top;
    let panel_w = W - 36.0;
    let panel_h = (canvas_height - legend_top - 8.0).max(0.0);
    doc = doc.add(
        Rectangle::new()
            .set("x", panel_x)
            .set("y", panel_y)
            .set("width", panel_w)
            .set("height", panel_h)
            .set("rx", 8)
            .set("ry", 8)
            .set("fill", "#f8fafc")
            .set("stroke", "#cbd5e1")
            .set("stroke-width", 1)
            .set("data-gentle-role", "linear-evidence-legend-panel"),
    );
    doc = doc.add(
        Text::new("Figure legend")
            .set("x", panel_x + 14.0)
            .set("y", panel_y + 18.0)
            .set("font-family", "monospace")
            .set("font-size", 12)
            .set("font-weight", "bold")
            .set("fill", "#111827")
            .set("data-gentle-role", "linear-evidence-legend-title"),
    );
    for (idx, line) in legend.lines.iter().enumerate() {
        doc = doc.add(
            Text::new(line.clone())
                .set("x", panel_x + 14.0)
                .set(
                    "y",
                    panel_y + 36.0 + LINEAR_SVG_LEGEND_LINE_HEIGHT * idx as f32,
                )
                .set("font-family", "monospace")
                .set("font-size", 10)
                .set("fill", "#334155")
                .set("data-gentle-role", "linear-evidence-legend-line"),
        );
    }
    doc
}

fn feature_max_view_span_bp(feature: &Feature, regulatory_max_view_span_bp: usize) -> usize {
    let kind = feature.kind.to_string().to_ascii_uppercase();
    if kind == "SOURCE" {
        return 0;
    }
    if is_repeat_feature(feature) {
        return 250_000;
    }
    if is_regulatory_feature(feature) {
        return regulatory_max_view_span_bp;
    }
    match kind.as_str() {
        "CDS" | "GENE" | "MRNA" => 2_000_000,
        "TFBS" | "TF_BINDING_SITE" | "PROTEIN_BIND" => 200_000,
        "TRACK" => 250_000,
        "RESTRICTION_SITE" => 100_000,
        _ => 500_000,
    }
}

fn normalize_linear_export_viewport(
    dna: &DNAsequence,
    display: &DisplaySettings,
) -> LinearExportViewport {
    let seq_len = dna.len();
    if seq_len == 0 || dna.is_circular() {
        return LinearExportViewport {
            start_bp: 0,
            end_bp_exclusive: seq_len,
            span_bp: seq_len.max(1),
        };
    }
    let requested_span = display.linear_view_span_bp;
    let span_bp = if requested_span == 0 || requested_span > seq_len {
        seq_len
    } else {
        requested_span
    };
    let max_start = seq_len.saturating_sub(span_bp);
    let start_bp = display.linear_view_start_bp.min(max_start);
    let end_bp_exclusive = start_bp.saturating_add(span_bp).min(seq_len);
    LinearExportViewport {
        start_bp,
        end_bp_exclusive,
        span_bp: end_bp_exclusive.saturating_sub(start_bp).max(1),
    }
}

fn absolute_bp_to_view_x(
    absolute_bp: usize,
    viewport: LinearExportViewport,
    left: f32,
    right: f32,
) -> f32 {
    let local_bp = absolute_bp.saturating_sub(viewport.start_bp);
    bp_to_x(local_bp, viewport.span_bp, left, right)
}

fn clip_linear_bounds_to_viewport(
    from: usize,
    to: usize,
    sequence_length: usize,
    viewport: LinearExportViewport,
) -> Option<(usize, usize)> {
    if sequence_length == 0 || viewport.end_bp_exclusive <= viewport.start_bp {
        return None;
    }
    let mut from = from;
    let mut to = to;
    if to < from {
        std::mem::swap(&mut from, &mut to);
    }
    if from >= sequence_length {
        return None;
    }
    let to = to.min(sequence_length.saturating_sub(1));
    if to < from {
        return None;
    }
    let clip_from = from.max(viewport.start_bp);
    let clip_to = to.min(viewport.end_bp_exclusive.saturating_sub(1));
    (clip_to >= clip_from).then_some((clip_from, clip_to))
}

fn feature_bounds_in_viewport(
    feature: &Feature,
    sequence_length: usize,
    viewport: LinearExportViewport,
) -> Option<(usize, usize)> {
    let mut ranges = Vec::new();
    collect_location_ranges_usize(&feature.location, &mut ranges);
    if ranges.is_empty()
        && let Ok((raw_from, raw_to)) = feature.location.find_bounds()
        && raw_from >= 0
        && raw_to >= 0
    {
        ranges.push((raw_from as usize, raw_to as usize));
    }
    let mut clipped_start: Option<usize> = None;
    let mut clipped_end: usize = 0;
    for (from, to) in ranges {
        let Some((clip_from, clip_to)) =
            clip_linear_bounds_to_viewport(from, to, sequence_length, viewport)
        else {
            continue;
        };
        clipped_start = Some(clipped_start.map_or(clip_from, |value| value.min(clip_from)));
        clipped_end = clipped_end.max(clip_to);
    }
    clipped_start.map(|start| (start, clipped_end))
}

fn orf_bounds_in_viewport(
    from: usize,
    to: usize,
    sequence_length: usize,
    viewport: LinearExportViewport,
) -> Option<(usize, usize)> {
    let start = from.max(viewport.start_bp);
    let end = to.min(sequence_length).min(viewport.end_bp_exclusive);
    (start < end).then_some((start, end))
}

fn collect_features(
    dna: &DNAsequence,
    display: &DisplaySettings,
    view_span_bp: usize,
    viewport: LinearExportViewport,
) -> Vec<FeatureVm> {
    let mut ret = Vec::new();
    let sequence_length = dna.len();
    for feature in dna.features() {
        if feature.kind.to_string().eq_ignore_ascii_case("SOURCE") {
            continue;
        }
        let max_view_span =
            feature_max_view_span_bp(feature, display.regulatory_feature_max_view_span_bp);
        if max_view_span > 0 && view_span_bp > max_view_span {
            continue;
        }
        let kind = feature.kind.to_string().to_ascii_uppercase();
        if kind == "CDS" && !display.show_cds_features {
            continue;
        }
        if kind == "GENE" && !display.show_gene_features {
            continue;
        }
        if kind == "MRNA" && !display.show_mrna_features {
            continue;
        }
        if is_repeat_feature(feature) && !display.show_repeat_features {
            continue;
        }
        if is_array_track_feature(feature) && !display.show_array_features {
            continue;
        }
        if is_tfbs_feature(feature) {
            if !display.show_tfbs {
                continue;
            }
            if !tfbs_feature_passes_display_filter(feature, display) {
                continue;
            }
        }
        if is_vcf_track_feature(feature) && !vcf_feature_passes_display_filter(feature, display) {
            continue;
        }
        let Some((from, to)) = feature_bounds_in_viewport(feature, sequence_length, viewport)
        else {
            continue;
        };
        let is_variation = is_variation_feature(feature);
        let is_tfbs = is_tfbs_feature(feature);
        let is_repeat = is_repeat_feature(feature);
        let is_track = is_track_like_feature(feature);
        let is_array_track = is_array_track_feature(feature);
        let (label, is_fallback_label) = feature_name(feature);
        let legend_line = feature_legend_line(feature, &label);
        let evidence_group_label = track_evidence_group_label(feature);
        ret.push(FeatureVm {
            from,
            to,
            label,
            legend_line,
            color: feature_color(feature),
            kind_attr: svg_attr_token(&kind),
            kind_role: feature_kind_role(feature),
            is_gene: kind == "GENE",
            is_promoter: is_promoter_feature(feature),
            is_reverse: feature_is_reverse(feature),
            is_pointy: feature_pointy(feature),
            is_tfbs,
            is_repeat,
            is_track,
            is_array_track,
            is_regulatory: is_regulatory_feature(feature) && !is_array_track,
            is_variation,
            has_transcription_direction: has_transcription_direction(feature)
                && !suppress_transcription_direction_marker(feature),
            is_fallback_label,
            prefers_functional_host_anchor: feature_prefers_functional_host_anchor(feature),
            evidence_group_label,
        });
    }
    ret.sort_by(|a, b| {
        a.from
            .cmp(&b.from)
            .then(a.to.cmp(&b.to))
            .then(a.label.cmp(&b.label))
            .then(
                b.kind_role
                    .dedupe_priority()
                    .cmp(&a.kind_role.dedupe_priority()),
            )
    });
    dedupe_equivalent_features(ret)
}

fn merge_equivalent_features(preferred: FeatureVm, other: &FeatureVm) -> FeatureVm {
    FeatureVm {
        from: preferred.from,
        to: preferred.to,
        label: preferred.label,
        legend_line: preferred.legend_line.or_else(|| other.legend_line.clone()),
        color: preferred.color,
        kind_attr: preferred.kind_attr,
        kind_role: preferred.kind_role,
        is_gene: preferred.is_gene || other.is_gene,
        is_promoter: preferred.is_promoter || other.is_promoter,
        is_reverse: preferred.is_reverse,
        is_pointy: preferred.is_pointy || other.is_pointy,
        is_tfbs: preferred.is_tfbs || other.is_tfbs,
        is_repeat: preferred.is_repeat || other.is_repeat,
        is_track: preferred.is_track || other.is_track,
        is_array_track: preferred.is_array_track || other.is_array_track,
        is_regulatory: preferred.is_regulatory || other.is_regulatory,
        is_variation: preferred.is_variation || other.is_variation,
        has_transcription_direction: preferred.has_transcription_direction
            || other.has_transcription_direction,
        is_fallback_label: preferred.is_fallback_label && other.is_fallback_label,
        prefers_functional_host_anchor: preferred.prefers_functional_host_anchor
            || other.prefers_functional_host_anchor,
        evidence_group_label: preferred
            .evidence_group_label
            .or_else(|| other.evidence_group_label.clone()),
    }
}

fn dedupe_equivalent_features(features: Vec<FeatureVm>) -> Vec<FeatureVm> {
    let mut deduped: Vec<FeatureVm> = Vec::with_capacity(features.len());
    for feature in features {
        if let Some(existing) = deduped.last_mut() {
            let same_label =
                existing.label == feature.label && existing.is_reverse == feature.is_reverse;
            let exact_match = existing.from == feature.from && existing.to == feature.to;
            let gene_cds_pair = same_label
                && matches!(
                    (existing.kind_role, feature.kind_role),
                    (FeatureKindRole::Gene, FeatureKindRole::Cds)
                        | (FeatureKindRole::Cds, FeatureKindRole::Gene)
                );
            let gene_contains_cds = gene_cds_pair
                && ((existing.from <= feature.from && existing.to >= feature.to)
                    || (feature.from <= existing.from && feature.to >= existing.to));
            if (exact_match && same_label) || gene_contains_cds {
                let keep_new = if gene_cds_pair {
                    feature.kind_role == FeatureKindRole::Cds
                } else {
                    feature.kind_role.dedupe_priority() > existing.kind_role.dedupe_priority()
                };
                let preferred = if keep_new {
                    feature.clone()
                } else {
                    existing.clone()
                };
                let other = if keep_new {
                    existing.clone()
                } else {
                    feature.clone()
                };
                *existing = merge_equivalent_features(preferred, &other);
                continue;
            }
        }
        deduped.push(feature);
    }
    deduped
}

fn bp_to_x(bp: usize, len: usize, left: f32, right: f32) -> f32 {
    if len == 0 {
        return left;
    }
    let frac = bp as f32 / len as f32;
    left + (right - left) * frac
}

fn lane_allocate(lanes: &mut Vec<f32>, start: f32, end: f32, padding: f32) -> usize {
    for (idx, lane_end) in lanes.iter_mut().enumerate() {
        if start >= *lane_end + padding {
            *lane_end = end;
            return idx;
        }
    }
    lanes.push(end);
    lanes.len() - 1
}

fn linear_transcription_direction_glyph(
    feature: &FeatureVm,
    viewport: LinearExportViewport,
    left: f32,
    right: f32,
    y: f32,
) -> (Path, Path, Path) {
    let tss_pos = if feature.is_promoter {
        if feature.is_reverse {
            feature.from
        } else {
            feature.to
        }
    } else {
        if feature.is_reverse {
            feature.to
        } else {
            feature.from
        }
    };
    let x = absolute_bp_to_view_x(tss_pos, viewport, left, right);
    let stem_y = if feature.is_reverse {
        y + LINEAR_TSS_TICK_HALF_HEIGHT
    } else {
        y - LINEAR_TSS_TICK_HALF_HEIGHT
    };
    let hook_y = if feature.is_reverse {
        stem_y + LINEAR_TSS_ARROW_HALF_HEIGHT * 1.3
    } else {
        stem_y - LINEAR_TSS_ARROW_HALF_HEIGHT * 1.3
    };
    let elbow_x = if feature.is_reverse {
        x - LINEAR_TSS_ARROW_LENGTH * 0.22
    } else {
        x + LINEAR_TSS_ARROW_LENGTH * 0.22
    };
    let tip_x = if feature.is_reverse {
        x - LINEAR_TSS_ARROW_LENGTH
    } else {
        x + LINEAR_TSS_ARROW_LENGTH
    };
    let shaft = Data::new()
        .move_to((x, y))
        .line_to((x, stem_y))
        .quadratic_curve_to((x, hook_y, elbow_x, hook_y))
        .line_to((tip_x, hook_y));
    let halo = Path::new()
        .set("d", shaft.clone())
        .set("fill", "none")
        .set("stroke", "#ffffff")
        .set("stroke-width", 5)
        .set("stroke-linecap", "round")
        .set("stroke-linejoin", "round")
        .set("data-gentle-role", "linear-transcription-start-halo")
        .set("data-gentle-feature-kind", feature.kind_attr.as_str());
    let tick = Path::new()
        .set("d", shaft)
        .set("fill", "none")
        .set("stroke", feature.color.as_str())
        .set("stroke-width", 2)
        .set("stroke-linecap", "round")
        .set("stroke-linejoin", "round")
        .set("data-gentle-role", "linear-transcription-start-tick")
        .set("data-gentle-feature-kind", feature.kind_attr.as_str());
    let (head_tip_x, base_x) = if feature.is_reverse {
        (
            tip_x - LINEAR_TSS_ARROW_LENGTH * 0.14,
            tip_x + LINEAR_TSS_ARROW_LENGTH * 0.18,
        )
    } else {
        (
            tip_x + LINEAR_TSS_ARROW_LENGTH * 0.14,
            tip_x - LINEAR_TSS_ARROW_LENGTH * 0.18,
        )
    };
    let tri = Data::new()
        .move_to((head_tip_x, hook_y))
        .line_to((base_x, hook_y - LINEAR_TSS_ARROW_HALF_HEIGHT))
        .line_to((base_x, hook_y + LINEAR_TSS_ARROW_HALF_HEIGHT))
        .close();
    let arrow = Path::new()
        .set("d", tri)
        .set("fill", feature.color.as_str())
        .set("stroke", "#ffffff")
        .set("stroke-width", 1.2)
        .set("paint-order", "stroke")
        .set("data-gentle-role", "linear-transcription-start-arrow")
        .set("data-gentle-feature-kind", feature.kind_attr.as_str());
    (halo, tick, arrow)
}

fn estimate_text_width(label: &str) -> f32 {
    (label.chars().count().max(1) as f32) * 6.5
}

fn truncate_label_to_chars(label: &str, max_chars: usize) -> String {
    if max_chars == 0 {
        return String::new();
    }
    let total = label.chars().count();
    if total <= max_chars {
        return label.to_string();
    }
    if max_chars == 1 {
        return "…".to_string();
    }
    let mut out = label
        .chars()
        .take(max_chars.saturating_sub(1))
        .collect::<String>();
    out.push('…');
    out
}

fn re_color(key: &RestrictionEnzymeKey) -> &'static str {
    match key.number_of_cuts() {
        1 => "#8b0000",
        2 => "#00008b",
        3 => "#006400",
        _ => "#000000",
    }
}

fn compute_linear_svg_feature_layout(
    dna: &DNAsequence,
    display: &DisplaySettings,
    viewport: LinearExportViewport,
    left: f32,
    right: f32,
) -> LinearSvgFeatureLayout {
    let regulatory_tracks_near_baseline = display.regulatory_tracks_near_baseline;
    let features = collect_features(dna, display, viewport.span_bp, viewport);
    let mut lane_top_by_idx: Vec<usize> = vec![0; features.len()];
    let mut lane_bottom_by_idx: Vec<usize> = vec![0; features.len()];
    let mut lane_regulatory_top_by_idx: Vec<usize> = vec![0; features.len()];
    let mut top_lane_ends: Vec<f32> = vec![];
    let mut bottom_lane_ends: Vec<f32> = vec![];
    let mut regulatory_top_lane_ends: Vec<f32> = vec![];

    let mut top_order: Vec<usize> = features
        .iter()
        .enumerate()
        .filter_map(|(idx, f)| {
            if (!f.is_reverse || f.is_array_track) && !f.is_regulatory && !f.is_variation {
                Some(idx)
            } else {
                None
            }
        })
        .collect();
    top_order.sort_by(|a, b| {
        let fa = &features[*a];
        let fb = &features[*b];
        let span_a = fa.to.saturating_sub(fa.from).saturating_add(1);
        let span_b = fb.to.saturating_sub(fb.from).saturating_add(1);
        fa.is_array_track
            .cmp(&fb.is_array_track)
            .then(fa.from.cmp(&fb.from))
            .then(span_b.cmp(&span_a))
    });
    for idx in top_order {
        let f = &features[idx];
        let x1 = absolute_bp_to_view_x(f.from, viewport, left, right);
        let x2 = absolute_bp_to_view_x(f.to, viewport, left, right).max(x1 + 1.0);
        lane_top_by_idx[idx] = lane_allocate(&mut top_lane_ends, x1, x2, FEATURE_LANE_PADDING);
    }

    let mut bottom_order: Vec<usize> = features
        .iter()
        .enumerate()
        .filter_map(|(idx, f)| {
            if f.is_reverse && !f.is_array_track && !f.is_regulatory && !f.is_variation {
                Some(idx)
            } else {
                None
            }
        })
        .collect();
    bottom_order.sort_by(|a, b| {
        let fa = &features[*a];
        let fb = &features[*b];
        let span_a = fa.to.saturating_sub(fa.from).saturating_add(1);
        let span_b = fb.to.saturating_sub(fb.from).saturating_add(1);
        fa.from.cmp(&fb.from).then(span_b.cmp(&span_a))
    });
    for idx in bottom_order {
        let f = &features[idx];
        let x1 = absolute_bp_to_view_x(f.from, viewport, left, right);
        let x2 = absolute_bp_to_view_x(f.to, viewport, left, right).max(x1 + 1.0);
        lane_bottom_by_idx[idx] =
            lane_allocate(&mut bottom_lane_ends, x1, x2, FEATURE_LANE_PADDING);
    }

    let mut regulatory_top_order: Vec<usize> = features
        .iter()
        .enumerate()
        .filter_map(|(idx, f)| if f.is_regulatory { Some(idx) } else { None })
        .collect();
    regulatory_top_order.sort_by(|a, b| {
        let fa = &features[*a];
        let fb = &features[*b];
        let span_a = fa.to.saturating_sub(fa.from).saturating_add(1);
        let span_b = fb.to.saturating_sub(fb.from).saturating_add(1);
        fa.from.cmp(&fb.from).then(span_b.cmp(&span_a))
    });
    for idx in regulatory_top_order {
        let f = &features[idx];
        if regulatory_tracks_near_baseline {
            lane_regulatory_top_by_idx[idx] = 0;
        } else {
            let x1 = absolute_bp_to_view_x(f.from, viewport, left, right);
            let x2 = absolute_bp_to_view_x(f.to, viewport, left, right).max(x1 + 1.0);
            lane_regulatory_top_by_idx[idx] = lane_allocate(
                &mut regulatory_top_lane_ends,
                x1,
                x2,
                REGULATORY_LANE_PADDING,
            );
        }
    }

    let top_regular_extent = if top_lane_ends.is_empty() {
        0.0
    } else {
        FEATURE_SIDE_MARGIN
            + (top_lane_ends.len().saturating_sub(1) as f32) * FEATURE_LANE_GAP
            + FEATURE_BLOCK_HEIGHT * 0.5
    };
    let regulatory_group_gap = if !regulatory_tracks_near_baseline
        && !top_lane_ends.is_empty()
        && !regulatory_top_lane_ends.is_empty()
    {
        REGULATORY_GROUP_GAP
    } else {
        0.0
    };
    let top_regular_margin = if regulatory_tracks_near_baseline {
        FEATURE_SIDE_MARGIN.max(
            REGULATORY_SIDE_MARGIN
                + REGULATORY_BLOCK_HEIGHT * 0.5
                + FEATURE_BLOCK_HEIGHT * 0.5
                + 1.0,
        )
    } else {
        FEATURE_SIDE_MARGIN
    };

    let mut top_extent = 0.0f32;
    let mut bottom_extent = 0.0f32;
    for (idx, f) in features.iter().enumerate() {
        if f.is_variation {
            if !f.label.trim().is_empty() {
                top_extent = top_extent.max(12.0 + SVG_TEXT_ASCENT);
            }
        } else if f.is_regulatory {
            let lane = lane_regulatory_top_by_idx[idx] as f32;
            let center_offset = if regulatory_tracks_near_baseline {
                REGULATORY_SIDE_MARGIN
            } else {
                top_regular_extent
                    + regulatory_group_gap
                    + REGULATORY_SIDE_MARGIN
                    + lane * REGULATORY_LANE_GAP
            };
            top_extent = top_extent.max(center_offset + REGULATORY_BLOCK_HEIGHT * 0.5);
            if !f.label.trim().is_empty() {
                top_extent = top_extent
                    .max(center_offset + REGULATORY_BLOCK_HEIGHT * 0.5 + 2.0 + SVG_TEXT_ASCENT);
            }
        } else if f.is_reverse {
            let lane = lane_bottom_by_idx[idx] as f32;
            let center_offset = FEATURE_SIDE_MARGIN + lane * FEATURE_LANE_GAP;
            bottom_extent = bottom_extent.max(center_offset + FEATURE_BLOCK_HEIGHT * 0.5);
            if !f.label.trim().is_empty() && !f.is_gene {
                bottom_extent = bottom_extent.max(center_offset + 16.0 + SVG_TEXT_DESCENT);
            }
        } else {
            let lane = lane_top_by_idx[idx] as f32;
            let center_offset = top_regular_margin + lane * FEATURE_LANE_GAP;
            top_extent = top_extent.max(center_offset + FEATURE_BLOCK_HEIGHT * 0.5);
            if !f.label.trim().is_empty() && !f.is_gene {
                top_extent = top_extent.max(center_offset + 10.0 + SVG_TEXT_ASCENT);
            }
        }
    }

    LinearSvgFeatureLayout {
        features,
        lane_top_by_idx,
        lane_bottom_by_idx,
        lane_regulatory_top_by_idx,
        top_regular_extent,
        regulatory_group_gap,
        top_extent,
        bottom_extent,
    }
}

fn compute_linear_svg_re_label_extents(
    dna: &DNAsequence,
    display: &DisplaySettings,
    viewport: LinearExportViewport,
    left: f32,
    right: f32,
) -> (f32, f32) {
    if !display.show_restriction_enzymes {
        return (0.0, 0.0);
    }
    let mut keys: Vec<RestrictionEnzymeKey> = dna
        .restriction_enzyme_groups()
        .iter()
        .filter_map(|(key, names)| {
            restriction_group_matches_display_mode(
                display.restriction_enzyme_display_mode,
                display.map_restriction_enzymes(),
                key,
                names,
            )
            .then_some(key.clone())
        })
        .collect();
    keys.sort();
    let mut top_label_lanes: Vec<f32> = vec![];
    let mut bottom_label_lanes: Vec<f32> = vec![];
    for (i, key) in keys.iter().enumerate() {
        let Some(pos) = usize::try_from(key.pos().max(0)).ok() else {
            continue;
        };
        let Some(mate_pos) = usize::try_from(key.mate_pos().max(0)).ok() else {
            continue;
        };
        let in_view = (pos >= viewport.start_bp && pos < viewport.end_bp_exclusive)
            || (mate_pos >= viewport.start_bp && mate_pos < viewport.end_bp_exclusive);
        if !in_view {
            continue;
        }
        let x = absolute_bp_to_view_x(pos, viewport, left, right);
        if let Some(names) = dna.restriction_enzyme_groups().get(key) {
            let label = names.join(",");
            let label_width = estimate_text_width(&label);
            let label_left = x - label_width / 2.0;
            let label_right = x + label_width / 2.0;
            if i % 2 == 0 {
                let _ = lane_allocate(&mut top_label_lanes, label_left, label_right, 6.0);
            } else {
                let _ = lane_allocate(&mut bottom_label_lanes, label_left, label_right, 6.0);
            }
        }
    }
    let top_extent = if top_label_lanes.is_empty() {
        0.0
    } else {
        RE_LABEL_BASE_OFFSET
            + (top_label_lanes.len().saturating_sub(1) as f32) * RE_LABEL_ROW_HEIGHT
            + SVG_TEXT_ASCENT
    };
    let bottom_extent = if bottom_label_lanes.is_empty() {
        0.0
    } else {
        RE_LABEL_BASE_OFFSET
            + (bottom_label_lanes.len().saturating_sub(1) as f32) * RE_LABEL_ROW_HEIGHT
            + SVG_TEXT_DESCENT
    };
    (top_extent, bottom_extent)
}

pub fn export_linear_svg(dna: &DNAsequence, display: &DisplaySettings) -> String {
    linear_svg(dna, display, None)
}

fn linear_svg(
    dna: &DNAsequence,
    display: &DisplaySettings,
    tracks: Option<(&crate::engine::gene_probe_navigation::expression::ExpressionTracks, f64)>,
) -> String {
    let len = dna.len();
    let left = 60.0;
    let right = W - 60.0;
    let viewport = normalize_linear_export_viewport(dna, display);
    let feature_layout = display
        .show_features
        .then(|| compute_linear_svg_feature_layout(dna, display, viewport, left, right));
    let (re_top_extent, re_bottom_extent) =
        compute_linear_svg_re_label_extents(dna, display, viewport, left, right);
    let mut top_extent = 0.0f32;
    let mut bottom_extent = 0.0f32;
    if display.show_gc_contents {
        top_extent = top_extent.max(8.0);
    }
    if display.show_methylation_sites {
        top_extent = top_extent.max(12.0);
    }
    if display.show_open_reading_frames {
        let mut top_orf_extent = 0.0f32;
        let mut bottom_orf_extent = 0.0f32;
        for orf in dna.open_reading_frames() {
            let level = (orf.frame().unsigned_abs()) as f32;
            let extent = 12.5 + 7.0 * level;
            if orf.is_reverse() {
                bottom_orf_extent = bottom_orf_extent.max(extent);
            } else {
                top_orf_extent = top_orf_extent.max(extent);
            }
        }
        top_extent = top_extent.max(top_orf_extent);
        bottom_extent = bottom_extent.max(bottom_orf_extent);
    }
    if let Some(layout) = &feature_layout {
        top_extent = top_extent.max(layout.top_extent);
        bottom_extent = bottom_extent.max(layout.bottom_extent);
    }
    top_extent = top_extent.max(re_top_extent);
    bottom_extent = bottom_extent.max(re_bottom_extent);

    let baseline = LINEAR_SVG_HEADER_HEIGHT + top_extent;
    let legend = build_linear_svg_legend(
        dna,
        display,
        viewport,
        feature_layout
            .as_ref()
            .map(|layout| layout.features.as_slice())
            .unwrap_or(&[]),
    );
    let legend_height = linear_svg_legend_height(&legend);
    let legend_top = baseline + bottom_extent + LINEAR_SVG_BOTTOM_PADDING * 0.65;
    let canvas_height = (baseline + bottom_extent + LINEAR_SVG_BOTTOM_PADDING + legend_height)
        .max(LINEAR_SVG_MIN_HEIGHT)
        .ceil();

    let panel = tracks.map(|(tracks, scale)| {
        expression::panel(tracks, scale, viewport, left, right, canvas_height)
    });
    let full_height = panel.as_ref().map_or(canvas_height, |(_, height)| *height);
    let mut doc = Document::new()
        .set("viewBox", (0, 0, W, full_height))
        .set("width", W)
        .set("height", full_height)
        .add(
            Rectangle::new()
                .set("x", 0)
                .set("y", 0)
                .set("width", W)
                .set("height", full_height)
                .set("fill", "#ffffff"),
        );
    let mut labels: Vec<Text> = vec![];

    if display.show_gc_contents {
        let gc_contents = GcContents::new_from_sequence_with_bin_size(
            dna.forward_bytes(),
            display.gc_content_bin_size_bp,
        );
        for region in gc_contents.regions() {
            let Some((from, to)) =
                clip_linear_bounds_to_viewport(region.from(), region.to(), len, viewport)
            else {
                continue;
            };
            let x1 = absolute_bp_to_view_x(from, viewport, left, right);
            let x2 = absolute_bp_to_view_x(to, viewport, left, right).max(x1 + 1.0);
            let g = (region.gc() * 255.0).round() as u8;
            let r = 255u8.saturating_sub(g);
            let color = format!("#{:02x}{:02x}00", r, g);
            doc = doc.add(
                Rectangle::new()
                    .set("x", x1)
                    .set("y", baseline - 8.0)
                    .set("width", x2 - x1)
                    .set("height", 6.0)
                    .set("fill", color),
            );
        }
    }

    if display.show_methylation_sites {
        for site in dna.methylation_sites().sites() {
            if *site < viewport.start_bp || *site >= viewport.end_bp_exclusive {
                continue;
            }
            let x = absolute_bp_to_view_x(*site, viewport, left, right);
            doc = doc.add(
                Line::new()
                    .set("x1", x)
                    .set("y1", baseline - 12.0)
                    .set("x2", x)
                    .set("y2", baseline - 2.0)
                    .set("stroke", "#8b0000")
                    .set("stroke-width", 1),
            );
        }
    }

    doc = doc.add(
        Line::new()
            .set("x1", left)
            .set("y1", baseline)
            .set("x2", right)
            .set("y2", baseline)
            .set("stroke", "#000000")
            .set("stroke-width", 2),
    );

    if display.show_open_reading_frames {
        for orf in dna.open_reading_frames() {
            for (start, end) in orf.spans_0based(len) {
                let Some((view_start, view_end)) =
                    orf_bounds_in_viewport(start, end, len, viewport)
                else {
                    continue;
                };
                let x1 = absolute_bp_to_view_x(view_start, viewport, left, right);
                let x2 = absolute_bp_to_view_x(view_end, viewport, left, right).max(x1 + 1.0);
                let level = (orf.frame().unsigned_abs()) as f32;
                let y = if orf.is_reverse() {
                    baseline + 10.0 + 7.0 * level
                } else {
                    baseline - 10.0 - 7.0 * level
                };
                let color = match orf.frame() {
                    -1 => "#ff7777",
                    -2 => "#77cc77",
                    -3 => "#7777ff",
                    1 => "#8b0000",
                    2 => "#006400",
                    3 => "#00008b",
                    _ => "#444444",
                };
                doc = doc.add(
                    Rectangle::new()
                        .set("x", x1)
                        .set("y", y - 2.5)
                        .set("width", x2 - x1)
                        .set("height", 5.0)
                        .set("data-gentle-role", "orf")
                        .set("data-start-0based", view_start)
                        .set("data-end-0based-exclusive", view_end)
                        .set("data-frame", orf.frame())
                        .set("fill", color),
                );
                let label = format!("ORF {}", orf.frame());
                if (x2 - x1) >= estimate_text_width(&label) + 6.0 {
                    labels.push(
                        Text::new(label)
                            .set("x", (x1 + x2) / 2.0)
                            .set("y", y + 3.0)
                            .set("text-anchor", "middle")
                            .set("font-family", "monospace")
                            .set("font-size", 8)
                            .set("fill", "#111111"),
                    );
                }
            }
        }
    }

    if display.show_features
        && let Some(layout) = &feature_layout
    {
        let regulatory_tracks_near_baseline = display.regulatory_tracks_near_baseline;
        let features = &layout.features;
        let lane_top_by_idx = &layout.lane_top_by_idx;
        let lane_bottom_by_idx = &layout.lane_bottom_by_idx;
        let lane_regulatory_top_by_idx = &layout.lane_regulatory_top_by_idx;
        let top_regular_extent = layout.top_regular_extent;
        let regulatory_group_gap = layout.regulatory_group_gap;
        let mut placed_regulatory_labels: Vec<(String, f32)> = Vec::new();
        let mut placed_top_feature_labels: Vec<(String, f32)> = Vec::new();
        let mut placed_bottom_feature_labels: Vec<(String, f32)> = Vec::new();

        for (idx, f) in features.iter().enumerate() {
            let x1 = absolute_bp_to_view_x(f.from, viewport, left, right);
            let x2 = absolute_bp_to_view_x(f.to, viewport, left, right).max(x1 + 1.0);
            if f.is_variation {
                let x = (x1 + x2) * 0.5;
                doc = doc.add(
                    Line::new()
                        .set("x1", x)
                        .set("y1", baseline - VARIATION_MARKER_OVERSHOOT_PX)
                        .set("x2", x)
                        .set("y2", baseline + VARIATION_MARKER_OVERSHOOT_PX)
                        .set("stroke", f.color.as_str())
                        .set("stroke-width", VARIATION_MARKER_STROKE_WIDTH)
                        .set("data-gentle-role", "variation-marker-line")
                        .set("data-gentle-feature-kind", f.kind_attr.as_str()),
                );
                doc = doc.add(
                    Circle::new()
                        .set("cx", x)
                        .set("cy", baseline)
                        .set("r", VARIATION_MARKER_RADIUS)
                        .set("fill", "#ffffff")
                        .set("stroke", f.color.as_str())
                        .set("stroke-width", 1.5)
                        .set("data-gentle-role", "variation-marker-dot")
                        .set("data-gentle-feature-kind", f.kind_attr.as_str()),
                );
                if feature_has_visible_export_label(f) {
                    labels.push(
                        Text::new(f.label.clone())
                            .set("x", x)
                            .set("y", baseline - 10.0)
                            .set("text-anchor", "middle")
                            .set("font-family", "monospace")
                            .set("font-size", 9)
                            .set("fill", "#111111")
                            .set("data-gentle-role", "feature-label")
                            .set("data-gentle-feature-kind", f.kind_attr.as_str()),
                    );
                }
                continue;
            }
            let (y, block_height) = if f.is_regulatory {
                let y = if regulatory_tracks_near_baseline {
                    baseline - REGULATORY_SIDE_MARGIN
                } else {
                    let lane = lane_regulatory_top_by_idx[idx];
                    baseline
                        - top_regular_extent
                        - regulatory_group_gap
                        - REGULATORY_SIDE_MARGIN
                        - lane as f32 * REGULATORY_LANE_GAP
                };
                (y, REGULATORY_BLOCK_HEIGHT)
            } else if f.is_reverse {
                let lane = lane_bottom_by_idx[idx];
                let y = baseline + FEATURE_SIDE_MARGIN + lane as f32 * FEATURE_LANE_GAP;
                (y, FEATURE_BLOCK_HEIGHT)
            } else {
                let lane = lane_top_by_idx[idx];
                let required_margin = if regulatory_tracks_near_baseline {
                    REGULATORY_SIDE_MARGIN
                        + REGULATORY_BLOCK_HEIGHT * 0.5
                        + FEATURE_BLOCK_HEIGHT * 0.5
                        + 1.0
                } else {
                    FEATURE_SIDE_MARGIN
                };
                let y = baseline
                    - required_margin.max(FEATURE_SIDE_MARGIN)
                    - lane as f32 * FEATURE_LANE_GAP;
                (y, FEATURE_BLOCK_HEIGHT)
            };
            let half_height = block_height * 0.5;
            let mut feature_rect = Rectangle::new()
                .set("x", x1)
                .set("y", y - half_height)
                .set("width", x2 - x1)
                .set("height", block_height)
                .set("fill", f.color.as_str())
                .set("data-gentle-role", "feature-block")
                .set("data-gentle-feature-kind", f.kind_attr.as_str());
            if f.is_tfbs {
                feature_rect = feature_rect
                    .set("stroke", "#145214")
                    .set("stroke-width", 0.8);
            }
            doc = doc.add(feature_rect);

            if f.is_pointy {
                let arrow_dx = 6.0;
                let data = if f.is_reverse {
                    Data::new()
                        .move_to((x1, y - half_height))
                        .line_to((x1 - arrow_dx, y))
                        .line_to((x1, y + half_height))
                        .close()
                } else {
                    Data::new()
                        .move_to((x2, y - half_height))
                        .line_to((x2 + arrow_dx, y))
                        .line_to((x2, y + half_height))
                        .close()
                };
                doc = doc.add(
                    Path::new()
                        .set("d", data)
                        .set("fill", f.color.as_str())
                        .set("data-gentle-role", "feature-direction-head")
                        .set("data-gentle-feature-kind", f.kind_attr.as_str()),
                );
            }

            if f.has_transcription_direction {
                let (halo, tick, arrow) =
                    linear_transcription_direction_glyph(f, viewport, left, right, y);
                doc = doc.add(halo);
                doc = doc.add(tick);
                doc = doc.add(arrow);
            }

            if !should_plot_linear_feature_label(f, x1, x2) {
                continue;
            }
            if f.is_gene {
                let inline_chars = (((x2 - x1) - 4.0).max(0.0) / 6.5).floor() as usize;
                let inline_label = truncate_label_to_chars(f.label.trim(), inline_chars.max(1));
                labels.push(
                    Text::new(inline_label)
                        .set("x", (x1 + x2) * 0.5)
                        .set("y", y + 3.0)
                        .set("text-anchor", "middle")
                        .set("font-family", "monospace")
                        .set("font-size", 10)
                        .set("fill", "#f8f8f8")
                        .set("data-gentle-role", "feature-label")
                        .set("data-gentle-feature-kind", f.kind_attr.as_str()),
                );
                continue;
            }
            let (text_y, anchor) = if f.is_regulatory {
                (y - half_height - 2.0, "start")
            } else if f.is_reverse {
                (y + 16.0, "start")
            } else {
                (y - 10.0, "start")
            };
            if f.is_regulatory
                && should_skip_nearby_repeated_label(
                    &placed_regulatory_labels,
                    &f.label,
                    x1,
                    REGULATORY_LABEL_DEDUP_DISTANCE_PX,
                )
            {
                continue;
            }
            if !f.is_regulatory
                && !f.is_gene
                && should_skip_nearby_repeated_label(
                    if f.is_reverse {
                        &placed_bottom_feature_labels
                    } else {
                        &placed_top_feature_labels
                    },
                    &f.label,
                    x1,
                    FEATURE_LABEL_DEDUP_DISTANCE_PX,
                )
            {
                continue;
            }
            labels.push(
                Text::new(f.label.clone())
                    .set("x", x1)
                    .set("y", text_y)
                    .set("text-anchor", anchor)
                    .set("font-family", "monospace")
                    .set("font-size", 10)
                    .set("fill", "#111111")
                    .set("data-gentle-role", "feature-label")
                    .set("data-gentle-feature-kind", f.kind_attr.as_str()),
            );
            if f.is_regulatory {
                placed_regulatory_labels.push((f.label.clone(), x1));
            } else if !f.is_gene {
                if f.is_reverse {
                    placed_bottom_feature_labels.push((f.label.clone(), x1));
                } else {
                    placed_top_feature_labels.push((f.label.clone(), x1));
                }
            }
        }
    }

    if display.show_restriction_enzymes {
        let mut keys: Vec<RestrictionEnzymeKey> = dna
            .restriction_enzyme_groups()
            .iter()
            .filter_map(|(key, names)| {
                restriction_group_matches_display_mode(
                    display.restriction_enzyme_display_mode,
                    display.map_restriction_enzymes(),
                    key,
                    names,
                )
                .then_some(key.clone())
            })
            .collect();
        keys.sort();
        let mut top_label_lanes: Vec<f32> = vec![];
        let mut bottom_label_lanes: Vec<f32> = vec![];

        for (i, key) in keys.iter().enumerate() {
            let Some(pos) = usize::try_from(key.pos().max(0)).ok() else {
                continue;
            };
            let Some(mate_pos) = usize::try_from(key.mate_pos().max(0)).ok() else {
                continue;
            };
            let in_view = (pos >= viewport.start_bp && pos < viewport.end_bp_exclusive)
                || (mate_pos >= viewport.start_bp && mate_pos < viewport.end_bp_exclusive);
            if !in_view {
                continue;
            }
            let x = absolute_bp_to_view_x(pos, viewport, left, right);
            let color = re_color(key);
            doc = doc.add(
                Line::new()
                    .set("x1", x)
                    .set("y1", baseline - 8.0)
                    .set("x2", x)
                    .set("y2", baseline + 8.0)
                    .set("stroke", color)
                    .set("stroke-width", 1)
                    .set("data-gentle-role", "restriction-site-tick")
                    .set("data-gentle-feature-kind", "restriction_site"),
            );
            if let Some(names) = dna.restriction_enzyme_groups().get(key) {
                let label = names.join(",");
                let label_width = estimate_text_width(&label);
                let label_left = x - label_width / 2.0;
                let label_right = x + label_width / 2.0;
                let place_top = i % 2 == 0;
                let lane = if place_top {
                    lane_allocate(&mut top_label_lanes, label_left, label_right, 6.0)
                } else {
                    lane_allocate(&mut bottom_label_lanes, label_left, label_right, 6.0)
                };
                let y = if place_top {
                    baseline - RE_LABEL_BASE_OFFSET - RE_LABEL_ROW_HEIGHT * lane as f32
                } else {
                    baseline + RE_LABEL_BASE_OFFSET + RE_LABEL_ROW_HEIGHT * lane as f32
                };
                labels.push(
                    Text::new(label)
                        .set("x", x)
                        .set("y", y)
                        .set("text-anchor", "middle")
                        .set("font-family", "monospace")
                        .set("font-size", 9)
                        .set("fill", color)
                        .set("data-gentle-role", "restriction-label")
                        .set("data-gentle-feature-kind", "restriction_site"),
                );
            }
        }
    }

    labels.push(
        Text::new(
            dna.name()
                .clone()
                .unwrap_or_else(|| "<no name>".to_string()),
        )
        .set("x", 12)
        .set("y", 24)
        .set("font-family", "monospace")
        .set("font-size", 16)
        .set("fill", "#111111"),
    );
    labels.push(
        Text::new(
            if viewport.start_bp == 0 && viewport.end_bp_exclusive >= len {
                format!("{} bp", len)
            } else {
                format!(
                    "{}..{} ({} bp view of {} bp)",
                    viewport.start_bp.saturating_add(1),
                    viewport.end_bp_exclusive,
                    viewport.span_bp,
                    len
                )
            },
        )
        .set("x", W - 12.0)
        .set("y", 24)
        .set("text-anchor", "end")
        .set("font-family", "monospace")
        .set("font-size", 14)
        .set("fill", "#444444"),
    );
    for label in labels {
        doc = doc.add(label);
    }
    doc = append_linear_svg_legend(doc, &legend, legend_top, canvas_height);
    if let Some((group, _)) = panel {
        doc = doc.add(group);
    }

    doc.to_string()
}

fn pos2xy(pos: usize, len: usize, cx: f32, cy: f32, r: f32) -> (f32, f32) {
    if len == 0 {
        return (cx, cy);
    }
    let angle =
        2.0 * std::f32::consts::PI * (pos as f32 / len as f32) - std::f32::consts::FRAC_PI_2;
    (cx + r * angle.cos(), cy + r * angle.sin())
}

fn circular_feature_band_radius(base_radius: f32, feature: &FeatureVm, seq_len: usize) -> f32 {
    let span = feature.to.saturating_sub(feature.from).saturating_add(1);
    let length_fraction = if seq_len == 0 {
        0.0
    } else {
        (span as f32 / seq_len as f32).clamp(0.0, 1.0)
    };
    let offset = (0.14 * (1.0 - 0.6 * length_fraction)).clamp(0.05, 0.14);
    let band = if feature.is_reverse {
        1.0 - offset
    } else {
        1.0 + offset
    };
    base_radius * band
}

fn circular_hosted_functional_band_radius(
    base_radius: f32,
    host: &FeatureVm,
    seq_len: usize,
) -> f32 {
    let host_radius = circular_feature_band_radius(base_radius, host, seq_len);
    if host.is_reverse {
        (host_radius - CIRCULAR_FUNCTIONAL_ANNOTATION_HOST_GAP).max(0.0)
    } else {
        host_radius + CIRCULAR_FUNCTIONAL_ANNOTATION_HOST_GAP
    }
}

fn circular_feature_label_radius(band_radius: f32, is_reverse: bool) -> f32 {
    if is_reverse {
        band_radius - CIRCULAR_FUNCTIONAL_ANNOTATION_LABEL_GAP
    } else {
        band_radius + CIRCULAR_FUNCTIONAL_ANNOTATION_LABEL_GAP
    }
}

fn containing_functional_host<'a>(
    features: &'a [FeatureVm],
    feature: &FeatureVm,
) -> Option<&'a FeatureVm> {
    features
        .iter()
        .filter(|candidate| {
            candidate.has_transcription_direction
                && candidate.kind_role.functional_host_priority() > 0
                && candidate.from <= feature.from
                && candidate.to >= feature.to
                && (candidate.from != feature.from
                    || candidate.to != feature.to
                    || candidate.label != feature.label)
        })
        .min_by(|a, b| {
            let a_span = a.to.saturating_sub(a.from);
            let b_span = b.to.saturating_sub(b.from);
            a_span.cmp(&b_span).then(
                b.kind_role
                    .functional_host_priority()
                    .cmp(&a.kind_role.functional_host_priority()),
            )
        })
}

fn circular_feature_tss_pos(feature: &FeatureVm, len: usize) -> usize {
    if len == 0 {
        return 0;
    }
    let pos = if feature.is_promoter {
        if feature.is_reverse {
            feature.from
        } else {
            feature.to
        }
    } else if feature.is_reverse {
        feature.to
    } else {
        feature.from
    };
    pos.min(len.saturating_sub(1))
}

fn circular_tangent_unit_vector(
    pos: usize,
    is_reverse: bool,
    len: usize,
    cx: f32,
    cy: f32,
    r: f32,
) -> (f32, f32) {
    if len == 0 {
        return (1.0, 0.0);
    }
    let next_pos = if is_reverse {
        pos.checked_sub(1).unwrap_or(len.saturating_sub(1))
    } else {
        (pos + 1) % len
    };
    let (x1, y1) = pos2xy(pos, len, cx, cy, r);
    let (x2, y2) = pos2xy(next_pos, len, cx, cy, r);
    let dx = x2 - x1;
    let dy = y2 - y1;
    let norm = (dx * dx + dy * dy).sqrt();
    if norm <= f32::EPSILON {
        (1.0, 0.0)
    } else {
        (dx / norm, dy / norm)
    }
}

fn circular_radial_unit_vector(pos: usize, len: usize, cx: f32, cy: f32, r: f32) -> (f32, f32) {
    let (x, y) = pos2xy(pos, len, cx, cy, r);
    let dx = x - cx;
    let dy = y - cy;
    let norm = (dx * dx + dy * dy).sqrt();
    if norm <= f32::EPSILON {
        (0.0, -1.0)
    } else {
        (dx / norm, dy / norm)
    }
}

fn circular_arc_path(
    from: usize,
    to: usize,
    len: usize,
    cx: f32,
    cy: f32,
    r: f32,
) -> Option<String> {
    if len == 0 {
        return None;
    }
    let mut delta = if to >= from {
        to - from
    } else {
        (len - from) + to
    };
    if delta == 0 {
        return None;
    }
    if delta >= len {
        delta %= len;
        if delta == 0 {
            return None;
        }
    }
    let large_arc = if delta as f32 > (len as f32 / 2.0) {
        1
    } else {
        0
    };
    let sweep = 1;
    let (x1, y1) = pos2xy(from, len, cx, cy, r);
    let (x2, y2) = pos2xy(to, len, cx, cy, r);
    Some(format!(
        "M {x1:.3} {y1:.3} A {r:.3} {r:.3} 0 {large_arc} {sweep} {x2:.3} {y2:.3}"
    ))
}

fn estimate_svg_monospace_text_width(text: &str, font_size: f32) -> f32 {
    text.chars().count() as f32 * font_size * SVG_MONOSPACE_CHAR_WIDTH_FACTOR
}

fn svg_text_rect(
    x: f32,
    y: f32,
    text_anchor: &str,
    text: &str,
    font_size: f32,
    dominant_baseline_middle: bool,
) -> SvgRect {
    let width = estimate_svg_monospace_text_width(text, font_size);
    let (left, right) = match text_anchor {
        "start" => (x, x + width),
        "end" => (x - width, x),
        _ => (x - width * 0.5, x + width * 0.5),
    };
    let (top, bottom) = if dominant_baseline_middle {
        let half_height = font_size * 0.6;
        (y - half_height, y + half_height)
    } else {
        (y - font_size * 0.82, y + font_size * 0.28)
    };
    SvgRect {
        left,
        top,
        right,
        bottom,
    }
}

fn circular_text_anchor_for_position(x: f32, cx: f32) -> &'static str {
    if x > cx + 6.0 {
        "start"
    } else if x < cx - 6.0 {
        "end"
    } else {
        "middle"
    }
}

fn circular_feature_label_x_with_side_gap(x: f32, text_anchor: &str) -> f32 {
    match text_anchor {
        "start" => x + CIRCULAR_FEATURE_LABEL_SIDE_GAP,
        "end" => x - CIRCULAR_FEATURE_LABEL_SIDE_GAP,
        _ => x,
    }
}

fn circular_restriction_label_layout(
    dna: &DNAsequence,
    display: &DisplaySettings,
    len: usize,
    cx: f32,
    cy: f32,
    r: f32,
) -> Vec<CircularRestrictionLabelPlacement> {
    let mut keys: Vec<RestrictionEnzymeKey> = dna
        .restriction_enzyme_groups()
        .iter()
        .filter_map(|(key, names)| {
            restriction_group_matches_display_mode(
                display.restriction_enzyme_display_mode,
                display.map_restriction_enzymes(),
                key,
                names,
            )
            .then_some(key.clone())
        })
        .collect();
    keys.sort();

    let mut placements = Vec::with_capacity(keys.len());
    let mut last_right_y = -1e9f32;
    let mut last_left_y = 1e9f32;

    for key in &keys {
        let pos = key.pos().max(0) as usize;
        let font_color = re_color(key);
        let raw_label = match dna.restriction_enzyme_groups().get(key) {
            Some(names) => names.join(", "),
            None => continue,
        };
        let right_side = pos < len / 2;
        let label = if right_side {
            format!("{pos} {raw_label}")
        } else {
            format!("{raw_label} {pos}")
        };

        let (x1, y1) = pos2xy(pos, len, cx, cy, r);
        let (x2, y2) = pos2xy(pos, len, cx, cy, r * 1.15);
        let (mut x3, _) = pos2xy(pos, len, cx, cy, r * 1.25);
        let mut y3 = y2;
        if right_side {
            y3 = y3.max(last_right_y + 11.0).min(H - 10.0);
            last_right_y = y3;
        } else {
            y3 = y3.min(last_left_y - 11.0).max(10.0);
            last_left_y = y3;
        }
        let (mut x4, _) = pos2xy(pos, len, cx, cy, r * 1.28);
        x3 = x3.max(0.0).min(W);
        y3 = y3.max(0.0).min(H);
        x4 = x4.max(0.0).min(W);
        let y4 = y3;
        let text_anchor = if right_side { "start" } else { "end" };
        let occupied_rect = svg_text_rect(
            x4,
            y4,
            text_anchor,
            &label,
            CIRCULAR_RESTRICTION_LABEL_FONT_SIZE,
            true,
        )
        .expand(SVG_LABEL_COLLISION_PADDING);

        placements.push(CircularRestrictionLabelPlacement {
            x1,
            y1,
            x2,
            y2,
            x3,
            y3,
            x4,
            y4,
            text_anchor,
            label,
            font_color,
            occupied_rect,
        });
    }

    placements
}

fn circular_feature_label_candidate_radii(base_radius: f32, is_reverse: bool) -> Vec<f32> {
    let direction = if is_reverse { -1.0 } else { 1.0 };
    let mut radii = vec![base_radius.max(0.0)];
    for step in 1..=CIRCULAR_FEATURE_LABEL_SHIFT_ATTEMPTS {
        radii.push(
            (base_radius + direction * CIRCULAR_FEATURE_LABEL_SHIFT_STEP * step as f32).max(0.0),
        );
    }
    for step in 1..=2 {
        radii.push(
            (base_radius - direction * CIRCULAR_FEATURE_LABEL_SHIFT_STEP * step as f32).max(0.0),
        );
    }
    radii
}

fn circular_feature_label_placement(
    pos: usize,
    len: usize,
    cx: f32,
    cy: f32,
    base_radius: f32,
    is_reverse: bool,
    label: &str,
    occupied_rects: &[SvgRect],
) -> CircularTextPlacement {
    let mut fallback: Option<CircularTextPlacement> = None;

    for radius in circular_feature_label_candidate_radii(base_radius, is_reverse) {
        let (raw_x, y) = pos2xy(pos, len, cx, cy, radius);
        let text_anchor = circular_text_anchor_for_position(raw_x, cx);
        let x = circular_feature_label_x_with_side_gap(raw_x, text_anchor);
        let occupied_rect = svg_text_rect(
            x,
            y,
            text_anchor,
            label,
            CIRCULAR_FEATURE_LABEL_FONT_SIZE as f32,
            false,
        )
        .expand(SVG_LABEL_COLLISION_PADDING);
        let in_bounds = occupied_rect.left >= 4.0
            && occupied_rect.right <= W - 4.0
            && occupied_rect.top >= 4.0
            && occupied_rect.bottom <= H - 4.0;
        let collides = occupied_rects
            .iter()
            .any(|occupied| occupied.intersects(&occupied_rect));
        let placement = CircularTextPlacement {
            x,
            y,
            text_anchor,
            occupied_rect,
        };
        if fallback.is_none() {
            fallback = Some(placement.clone());
        }
        if in_bounds && !collides {
            return placement;
        }
    }

    let placement = fallback.unwrap_or_else(|| {
        let (raw_x, y) = pos2xy(pos, len, cx, cy, base_radius.max(0.0));
        let text_anchor = circular_text_anchor_for_position(raw_x, cx);
        let x = circular_feature_label_x_with_side_gap(raw_x, text_anchor);
        CircularTextPlacement {
            x,
            y,
            text_anchor,
            occupied_rect: svg_text_rect(
                x,
                y,
                text_anchor,
                label,
                CIRCULAR_FEATURE_LABEL_FONT_SIZE as f32,
                false,
            )
            .expand(SVG_LABEL_COLLISION_PADDING),
        }
    });

    circular_side_shifted_label_placement(placement, label, occupied_rects)
}

fn circular_side_shifted_label_placement(
    mut placement: CircularTextPlacement,
    label: &str,
    occupied_rects: &[SvgRect],
) -> CircularTextPlacement {
    if placement.text_anchor == "middle" {
        return placement;
    }
    for _ in 0..4 {
        let colliding: Vec<_> = occupied_rects
            .iter()
            .filter(|occupied| occupied.intersects(&placement.occupied_rect))
            .copied()
            .collect();
        if colliding.is_empty() {
            break;
        }
        let target_x = match placement.text_anchor {
            "start" => {
                colliding
                    .iter()
                    .map(|occupied| occupied.right)
                    .fold(placement.x, f32::max)
                    + SVG_LABEL_COLLISION_PADDING
            }
            "end" => {
                colliding
                    .iter()
                    .map(|occupied| occupied.left)
                    .fold(placement.x, f32::min)
                    - SVG_LABEL_COLLISION_PADDING
            }
            _ => placement.x,
        };
        if (target_x - placement.x).abs() <= 0.5 {
            break;
        }
        let candidate_rect = svg_text_rect(
            target_x,
            placement.y,
            placement.text_anchor,
            label,
            CIRCULAR_FEATURE_LABEL_FONT_SIZE as f32,
            false,
        )
        .expand(SVG_LABEL_COLLISION_PADDING);
        if candidate_rect.left < 4.0 || candidate_rect.right > W - 4.0 {
            break;
        }
        placement.x = target_x;
        placement.occupied_rect = candidate_rect;
    }
    placement
}

fn wrap_svg_text_words(text: &str, max_chars: usize) -> Vec<String> {
    let mut lines = Vec::new();
    let mut current = String::new();
    for word in text.split_whitespace() {
        let candidate_len = if current.is_empty() {
            word.len()
        } else {
            current.len() + 1 + word.len()
        };
        if !current.is_empty() && candidate_len > max_chars {
            lines.push(current);
            current = word.to_string();
        } else {
            if !current.is_empty() {
                current.push(' ');
            }
            current.push_str(word);
        }
    }
    if !current.is_empty() {
        lines.push(current);
    }
    lines
}

fn circular_legend_features(features: &[FeatureVm]) -> Vec<&FeatureVm> {
    let mut seen = HashSet::new();
    let mut items = Vec::new();
    for feature in features {
        let Some(line) = &feature.legend_line else {
            continue;
        };
        if seen.insert(line.clone()) {
            items.push(feature);
        }
    }
    items
}

fn append_circular_narrative_legend(mut doc: Document, features: &[FeatureVm]) -> Document {
    let legend_items = circular_legend_features(features);
    if legend_items.is_empty() {
        return doc;
    }
    let legend_x = 20.0;
    let text_x = legend_x + 18.0;
    let mut y = 92.0;
    doc = doc.add(
        Text::new("Annotated parts")
            .set("x", legend_x)
            .set("y", y)
            .set("font-family", "monospace")
            .set("font-size", 13)
            .set("fill", "#222222"),
    );
    y += 18.0;
    for feature in legend_items {
        let Some(line) = &feature.legend_line else {
            continue;
        };
        let wrapped = wrap_svg_text_words(line, 34);
        doc = doc.add(
            Rectangle::new()
                .set("x", legend_x)
                .set("y", y - 9.0)
                .set("width", 10)
                .set("height", 10)
                .set("fill", feature.color.as_str()),
        );
        for (idx, chunk) in wrapped.iter().enumerate() {
            doc = doc.add(
                Text::new(chunk.clone())
                    .set("x", text_x)
                    .set("y", y + idx as f32 * 14.0)
                    .set("font-family", "monospace")
                    .set("font-size", 11)
                    .set("fill", "#222222"),
            );
        }
        y += wrapped.len() as f32 * 14.0 + 8.0;
    }
    doc
}

pub fn export_circular_svg(dna: &DNAsequence, display: &DisplaySettings) -> String {
    let len = dna.len();
    let cx = W * 0.56;
    let cy = H * 0.52;
    let r = H.min(W) * 0.33;

    let mut doc = Document::new()
        .set("viewBox", (0, 0, W, H))
        .set("width", W)
        .set("height", H);

    doc = doc.add(
        Text::new(circular_title_text(dna))
            .set("x", 20)
            .set("y", 34)
            .set("font-family", "monospace")
            .set("font-size", CIRCULAR_TITLE_FONT_SIZE)
            .set("fill", "#111111"),
    );
    doc = doc.add(
        Text::new(format!("{} bp", len))
            .set("x", 20)
            .set("y", 54)
            .set("font-family", "monospace")
            .set("font-size", CIRCULAR_SUBTITLE_FONT_SIZE)
            .set("fill", "#444444"),
    );

    doc = doc.add(
        Circle::new()
            .set("cx", cx)
            .set("cy", cy)
            .set("r", r)
            .set("fill", "none")
            .set("stroke", "#000000")
            .set("stroke-width", 2),
    );

    let restriction_label_layout = if display.show_restriction_enzymes {
        circular_restriction_label_layout(dna, display, len, cx, cy, r)
    } else {
        Vec::new()
    };
    let features = if display.show_features {
        collect_features(
            dna,
            display,
            len,
            normalize_linear_export_viewport(dna, display),
        )
    } else {
        Vec::new()
    };
    let mut occupied_feature_label_rects: Vec<SvgRect> = restriction_label_layout
        .iter()
        .map(|placement| placement.occupied_rect)
        .collect();

    if display.show_gc_contents {
        let gc_contents = GcContents::new_from_sequence_with_bin_size(
            dna.forward_bytes(),
            display.gc_content_bin_size_bp,
        );
        for region in gc_contents.regions() {
            let (x1, y1) = pos2xy(region.from(), len, cx, cy, r * 0.72);
            let (x2, y2) = pos2xy(region.to(), len, cx, cy, r * 0.72);
            let g = (region.gc() * 255.0).round() as u8;
            let rr = 255u8.saturating_sub(g);
            let color = format!("#{:02x}{:02x}00", rr, g);
            doc = doc.add(
                Line::new()
                    .set("x1", x1)
                    .set("y1", y1)
                    .set("x2", x2)
                    .set("y2", y2)
                    .set("stroke", color)
                    .set("stroke-width", 6),
            );
        }
    }

    if display.show_methylation_sites {
        for site in dna.methylation_sites().sites() {
            let (x1, y1) = pos2xy(*site, len, cx, cy, r);
            let (x2, y2) = pos2xy(*site, len, cx, cy, r * 0.9);
            doc = doc.add(
                Line::new()
                    .set("x1", x1)
                    .set("y1", y1)
                    .set("x2", x2)
                    .set("y2", y2)
                    .set("stroke", "#8b0000")
                    .set("stroke-width", 1),
            );
        }
    }

    if display.show_features {
        for f in &features {
            let functional_host = if f.prefers_functional_host_anchor {
                containing_functional_host(&features, f)
            } else {
                None
            };
            let anchor_is_reverse = functional_host
                .map(|host| host.is_reverse)
                .unwrap_or(f.is_reverse);
            let band_radius = functional_host
                .map(|host| circular_hosted_functional_band_radius(r, host, len))
                .unwrap_or_else(|| circular_feature_band_radius(r, f, len));
            let mid = (f.from + f.to) / 2;
            if f.is_variation {
                let marker_pos = mid.min(len.saturating_sub(1));
                let (inner_x, inner_y) = pos2xy(marker_pos, len, cx, cy, r * 0.94);
                let (outer_x, outer_y) = pos2xy(marker_pos, len, cx, cy, r * 1.08);
                let (label_x, label_y) = pos2xy(
                    marker_pos,
                    len,
                    cx,
                    cy,
                    r * 1.08 + CIRCULAR_VARIATION_MARKER_LABEL_OFFSET,
                );
                doc = doc.add(
                    Line::new()
                        .set("x1", inner_x)
                        .set("y1", inner_y)
                        .set("x2", outer_x)
                        .set("y2", outer_y)
                        .set("stroke", f.color.as_str())
                        .set("stroke-width", CIRCULAR_VARIATION_MARKER_STROKE_WIDTH)
                        .set("data-gentle-role", "variation-marker-line")
                        .set("data-gentle-feature-kind", f.kind_attr.as_str()),
                );
                doc = doc.add(
                    Circle::new()
                        .set("cx", outer_x)
                        .set("cy", outer_y)
                        .set("r", CIRCULAR_VARIATION_MARKER_RADIUS)
                        .set("fill", "#ffffff")
                        .set("stroke", f.color.as_str())
                        .set("stroke-width", 2)
                        .set("data-gentle-role", "variation-marker-dot")
                        .set("data-gentle-feature-kind", f.kind_attr.as_str()),
                );
                if feature_has_visible_export_label(f) {
                    doc = doc.add(
                        Text::new(f.label.clone())
                            .set("x", label_x)
                            .set("y", label_y)
                            .set("text-anchor", "middle")
                            .set("font-family", "monospace")
                            .set("font-size", CIRCULAR_FEATURE_LABEL_FONT_SIZE)
                            .set("fill", "#111111")
                            .set("data-gentle-role", "feature-label")
                            .set("data-gentle-feature-kind", f.kind_attr.as_str()),
                    );
                }
                continue;
            }
            if let Some(path_d) = circular_arc_path(f.from, f.to, len, cx, cy, band_radius) {
                doc = doc.add(
                    Path::new()
                        .set("d", path_d)
                        .set("fill", "none")
                        .set("stroke", f.color.as_str())
                        .set("stroke-width", CIRCULAR_FEATURE_STROKE_WIDTH)
                        .set("data-gentle-role", "feature-block")
                        .set("data-gentle-feature-kind", f.kind_attr.as_str()),
                );
            }
            if f.has_transcription_direction {
                let tss_pos = circular_feature_tss_pos(f, len);
                let (tick_dx, tick_dy) = circular_radial_unit_vector(tss_pos, len, cx, cy, r);
                let (tick_x, tick_y) = pos2xy(tss_pos, len, cx, cy, band_radius);
                let (dir_x, dir_y) =
                    circular_tangent_unit_vector(tss_pos, f.is_reverse, len, cx, cy, band_radius);
                let stem_x = tick_x + tick_dx * CIRCULAR_TSS_STEM_LENGTH;
                let stem_y = tick_y + tick_dy * CIRCULAR_TSS_STEM_LENGTH;
                let shaft_tip_x = stem_x + dir_x * (CIRCULAR_TSS_ARROW_LENGTH * 0.55);
                let shaft_tip_y = stem_y + dir_y * (CIRCULAR_TSS_ARROW_LENGTH * 0.55);
                let shaft = Data::new()
                    .move_to((tick_x, tick_y))
                    .line_to((stem_x, stem_y))
                    .line_to((shaft_tip_x, shaft_tip_y));
                doc = doc.add(
                    Path::new()
                        .set("d", shaft)
                        .set("fill", "none")
                        .set("stroke", f.color.as_str())
                        .set("stroke-width", 2)
                        .set("stroke-linecap", "round")
                        .set("stroke-linejoin", "round")
                        .set("data-gentle-role", "transcription-start-arrow-shaft")
                        .set("data-gentle-feature-kind", f.kind_attr.as_str()),
                );
                let tip_x = stem_x + dir_x * (CIRCULAR_TSS_ARROW_LENGTH * 0.7);
                let tip_y = stem_y + dir_y * (CIRCULAR_TSS_ARROW_LENGTH * 0.7);
                let back_x = stem_x + dir_x * (CIRCULAR_TSS_ARROW_LENGTH * 0.1);
                let back_y = stem_y + dir_y * (CIRCULAR_TSS_ARROW_LENGTH * 0.1);
                let tri = Data::new()
                    .move_to((tip_x, tip_y))
                    .line_to((
                        back_x + tick_dx * CIRCULAR_TSS_ARROW_HALF_WIDTH,
                        back_y + tick_dy * CIRCULAR_TSS_ARROW_HALF_WIDTH,
                    ))
                    .line_to((
                        back_x - tick_dx * CIRCULAR_TSS_ARROW_HALF_WIDTH,
                        back_y - tick_dy * CIRCULAR_TSS_ARROW_HALF_WIDTH,
                    ))
                    .close();
                doc = doc.add(
                    Path::new()
                        .set("d", tri)
                        .set("fill", f.color.as_str())
                        .set("stroke", "none")
                        .set("data-gentle-role", "transcription-start-arrow")
                        .set("data-gentle-feature-kind", f.kind_attr.as_str()),
                );
            }
            let label_radius = circular_feature_label_radius(band_radius, anchor_is_reverse);
            if feature_has_visible_export_label(f) {
                if functional_host.is_some() {
                    let (leader_start_x, leader_start_y) = pos2xy(mid, len, cx, cy, band_radius);
                    let leader_end_radius = if anchor_is_reverse {
                        label_radius + 2.0
                    } else {
                        (label_radius - 2.0).max(0.0)
                    };
                    let (leader_end_x, leader_end_y) = pos2xy(mid, len, cx, cy, leader_end_radius);
                    doc = doc.add(
                        Line::new()
                            .set("x1", leader_start_x)
                            .set("y1", leader_start_y)
                            .set("x2", leader_end_x)
                            .set("y2", leader_end_y)
                            .set("stroke", f.color.as_str())
                            .set("stroke-width", 2)
                            .set("data-gentle-role", "functional-annotation-leader")
                            .set("data-gentle-feature-kind", f.kind_attr.as_str()),
                    );
                }
                let placement = circular_feature_label_placement(
                    mid,
                    len,
                    cx,
                    cy,
                    label_radius.max(0.0),
                    anchor_is_reverse,
                    &f.label,
                    &occupied_feature_label_rects,
                );
                occupied_feature_label_rects.push(placement.occupied_rect);
                doc = doc.add(
                    Text::new(f.label.clone())
                        .set("x", placement.x)
                        .set("y", placement.y)
                        .set("text-anchor", placement.text_anchor)
                        .set("font-family", "monospace")
                        .set("font-size", CIRCULAR_FEATURE_LABEL_FONT_SIZE)
                        .set("fill", "#111111")
                        .set("data-gentle-role", "feature-label")
                        .set("data-gentle-feature-kind", f.kind_attr.as_str()),
                );
            }
        }
    }

    if display.show_open_reading_frames {
        for orf in dna.open_reading_frames() {
            let Some((start, end)) = orf.unrolled_bounds_0based(len) else {
                continue;
            };
            let frame = orf.frame().unsigned_abs() as f32;
            let rr = if orf.is_reverse() {
                r * (0.92 - 0.03 * frame)
            } else {
                r * (1.08 + 0.03 * frame)
            };
            let color = match orf.frame() {
                -1 => "#ff7777",
                -2 => "#77cc77",
                -3 => "#7777ff",
                1 => "#8b0000",
                2 => "#006400",
                3 => "#00008b",
                _ => "#444444",
            };
            // SVG needs two arcs for a full lap whose endpoints coincide.
            let parts = if end - start == len {
                [Some((start, start + len / 2)), Some((start + len / 2, end))]
            } else {
                [Some((start, end)), None]
            };
            for (part_start, part_end) in parts.into_iter().flatten() {
                if let Some(path_d) = circular_arc_path(part_start, part_end, len, cx, cy, rr) {
                    doc = doc.add(
                        Path::new()
                            .set("d", path_d)
                            .set("data-gentle-role", "orf")
                            .set("data-start-0based", start)
                            .set("data-end-0based-exclusive", end)
                            .set("data-frame", orf.frame())
                            .set("fill", "none")
                            .set("stroke", color)
                            .set("stroke-width", 2),
                    );
                }
            }
        }
    }

    if display.show_restriction_enzymes {
        for placement in &restriction_label_layout {
            doc = doc.add(
                Line::new()
                    .set("x1", placement.x1)
                    .set("y1", placement.y1)
                    .set("x2", placement.x2)
                    .set("y2", placement.y2)
                    .set("stroke", "#808080")
                    .set("stroke-width", 1)
                    .set("data-gentle-role", "restriction-site-leader")
                    .set("data-gentle-feature-kind", "restriction_site"),
            );
            doc = doc.add(
                Line::new()
                    .set("x1", placement.x2)
                    .set("y1", placement.y2)
                    .set("x2", placement.x3)
                    .set("y2", placement.y3)
                    .set("stroke", "#808080")
                    .set("stroke-width", 1)
                    .set("data-gentle-role", "restriction-site-leader")
                    .set("data-gentle-feature-kind", "restriction_site"),
            );
            doc = doc.add(
                Text::new(placement.label.clone())
                    .set("x", placement.x4)
                    .set("y", placement.y4)
                    .set("text-anchor", placement.text_anchor)
                    .set("dominant-baseline", "middle")
                    .set("font-family", "monospace")
                    .set("font-size", 9)
                    .set("fill", placement.font_color)
                    .set("data-gentle-role", "restriction-label")
                    .set("data-gentle-feature-kind", "restriction_site"),
            );
        }
    }

    doc = append_circular_narrative_legend(doc, &features);

    doc.to_string()
}

pub fn export_svg_pair(
    dna: &DNAsequence,
    display: &DisplaySettings,
) -> HashMap<&'static str, String> {
    let mut out = HashMap::new();
    out.insert("linear", export_linear_svg(dna, display));
    out.insert("circular", export_circular_svg(dna, display));
    out
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{
        engine::{DisplaySettings, RestrictionEnzymeDisplayMode},
        enzymes::active_restriction_enzymes,
        test_support::{assert_visual_svg_lint, dense_plasmid_visual_benchmark_state},
    };
    use gb_io::seq::Location;
    #[cfg(feature = "snapshot-tests")]
    use std::fs;

    #[test]
    fn circular_orf_svg_and_linear_projection_keep_origin_crossings() {
        let mut sequence = format!("ATG{}TAACCCCCC", "CCC".repeat(105)).into_bytes();
        sequence.rotate_left(10);
        for reverse in [false, true] {
            let sequence: String = if reverse {
                sequence
                    .iter()
                    .rev()
                    .map(|base| match base {
                        b'A' => 'T',
                        b'T' => 'A',
                        b'C' => 'G',
                        b'G' => 'C',
                        _ => 'N',
                    })
                    .collect()
            } else {
                String::from_utf8(sequence.clone()).expect("ASCII fixture")
            };
            let mut dna = DNAsequence::from_sequence(&sequence).expect("synthetic DNA");
            dna.set_circular(true);
            dna.update_computed_features();
            assert_eq!(dna.open_reading_frames().len(), 1);
            let display = DisplaySettings {
                show_open_reading_frames: true,
                ..Default::default()
            };
            let before = dna.forward_bytes().to_vec();
            let svg = export_circular_svg(&dna, &display);
            let rows: Vec<_> = svg
                .lines()
                .filter(|line| line.contains("data-gentle-role=\"orf\""))
                .collect();
            assert_eq!(rows.len(), 1);
            let (start, end) = if reverse { (16, 337) } else { (317, 638) };
            assert!(rows[0].contains(&format!("data-start-0based=\"{start}\"")));
            assert!(rows[0].contains(&format!("data-end-0based-exclusive=\"{end}\"")));
            let linear = export_linear_svg(&dna, &display);
            let rows: Vec<_> = linear
                .lines()
                .filter(|line| line.contains("data-gentle-role=\"orf\""))
                .collect();
            assert_eq!(rows.len(), 2);
            assert!(rows[0].contains(&format!("data-start-0based=\"{start}\"")));
            assert!(rows[0].contains("data-end-0based-exclusive=\"327\""));
            assert!(rows[1].contains("data-start-0based=\"0\""));
            assert!(rows[1].contains(&format!("data-end-0based-exclusive=\"{}\"", end - 327)));
            assert_eq!(dna.forward_bytes(), before.as_slice());
            assert_eq!(export_circular_svg(&dna, &display), svg);
        }
    }

    #[test]
    fn circular_orf_svg_renders_a_full_lap_as_two_arcs() {
        let mut dna = DNAsequence::from_sequence(&format!("ATG{}TAA", "CCC".repeat(105)))
            .expect("synthetic DNA");
        dna.set_circular(true);
        dna.update_computed_features();
        let svg = export_circular_svg(
            &dna,
            &DisplaySettings {
                show_open_reading_frames: true,
                ..Default::default()
            },
        );
        assert_eq!(svg.matches("data-gentle-role=\"orf\"").count(), 2);
    }

    fn push_tfbs_feature(
        dna: &mut DNAsequence,
        label: &str,
        start: usize,
        end: usize,
        llr_bits: f64,
    ) {
        dna.features_mut().push(gb_io::seq::Feature {
            kind: "TFBS".into(),
            location: Location::simple_range(start as i64, end as i64),
            qualifiers: vec![
                ("label".into(), Some(label.to_string())),
                ("llr_bits".into(), Some(format!("{llr_bits:.3}"))),
                ("llr_quantile".into(), Some("1.000".to_string())),
                ("true_log_odds_bits".into(), Some("1.000".to_string())),
                ("true_log_odds_quantile".into(), Some("1.000".to_string())),
            ],
        });
    }

    fn push_variation_feature(dna: &mut DNAsequence, label: &str, start: usize, end: usize) {
        dna.features_mut().push(gb_io::seq::Feature {
            kind: "variation".into(),
            location: Location::simple_range(start as i64, end as i64),
            qualifiers: vec![("label".into(), Some(label.to_string()))],
        });
    }

    fn push_vcf_track_feature(
        dna: &mut DNAsequence,
        label: &str,
        start: usize,
        end: usize,
        class: &str,
        filter: &str,
        qual: f64,
        info: &str,
    ) {
        dna.features_mut().push(gb_io::seq::Feature {
            kind: "track".into(),
            location: Location::simple_range(start as i64, end as i64),
            qualifiers: vec![
                ("label".into(), Some(label.to_string())),
                (
                    "gentle_generated".into(),
                    Some("genome_vcf_track".to_string()),
                ),
                ("vcf_variant_class".into(), Some(class.to_string())),
                ("vcf_filter".into(), Some(filter.to_string())),
                ("vcf_qual".into(), Some(format!("{qual:.3}"))),
                ("vcf_info".into(), Some(info.to_string())),
            ],
        });
    }

    #[test]
    #[cfg(feature = "snapshot-tests")]
    fn snapshot_linear_svg() {
        let mut dna = DNAsequence::from_sequence(&"ATGC".repeat(80)).unwrap();
        dna.update_computed_features();
        let svg = export_linear_svg(&dna, &DisplaySettings::default());
        let expected = include_str!("../tests/snapshots/linear/minimal.svg");
        assert_eq!(svg, expected);
    }

    #[test]
    #[cfg(feature = "snapshot-tests")]
    fn snapshot_circular_svg() {
        let mut dna = DNAsequence::from_sequence(&"ATGC".repeat(80)).unwrap();
        dna.set_circular(true);
        dna.update_computed_features();
        let svg = export_circular_svg(&dna, &DisplaySettings::default());
        let expected = include_str!("../tests/snapshots/circular/minimal.svg");
        assert_eq!(svg, expected);
    }

    #[test]
    fn tfbs_display_filter_applies_to_svg_export() {
        let mut dna_linear = DNAsequence::from_sequence(&"ATGC".repeat(80)).unwrap();
        dna_linear.update_computed_features();
        push_tfbs_feature(&mut dna_linear, "TFBS low", 10, 20, -2.0);
        push_tfbs_feature(&mut dna_linear, "TFBS high", 30, 40, 2.0);

        let mut display = DisplaySettings::default();
        display.show_tfbs = true;
        display.tfbs_display_use_llr_bits = true;
        display.tfbs_display_min_llr_bits = 0.0;
        display.tfbs_display_use_llr_quantile = false;
        display.tfbs_display_use_true_log_odds_bits = false;
        display.tfbs_display_use_true_log_odds_quantile = false;

        let linear_svg = export_linear_svg(&dna_linear, &display);
        assert!(linear_svg.contains("TFBS high"));
        assert!(!linear_svg.contains("TFBS low"));

        let mut dna_circular = dna_linear.clone();
        dna_circular.set_circular(true);
        let circular_svg = export_circular_svg(&dna_circular, &display);
        assert!(circular_svg.contains("TFBS high"));
        assert!(!circular_svg.contains("TFBS low"));
    }

    #[test]
    fn restriction_display_mode_applies_to_svg_export() {
        let mut dna = DNAsequence::from_sequence("GAATTCAAAAGAATTCAAAAGGATCCAAA").unwrap();
        *dna.restriction_enzymes_mut() = active_restriction_enzymes();
        dna.set_max_restriction_enzyme_sites(None);
        dna.update_computed_features();

        let mut display = DisplaySettings::default();
        display.show_restriction_enzymes = true;
        display.restriction_enzyme_display_mode = RestrictionEnzymeDisplayMode::PreferredOnly;
        display.preferred_restriction_enzymes = vec!["EcoRI".to_string()];

        let preferred_svg = export_linear_svg(&dna, &display);
        assert!(preferred_svg.contains("EcoRI"));
        assert!(!preferred_svg.contains("BamHI"));

        display.restriction_enzyme_display_mode = RestrictionEnzymeDisplayMode::AllInView;
        let all_svg = export_linear_svg(&dna, &display);
        assert!(all_svg.contains("EcoRI"));
        assert!(all_svg.contains("BamHI"));
    }

    #[test]
    fn visual_benchmark_dense_plasmid_map_exports_labels_and_re_sites() {
        let state = dense_plasmid_visual_benchmark_state();
        let dna = state
            .sequences
            .get("dense_plasmid")
            .expect("dense plasmid fixture");
        let mut display = DisplaySettings::default();
        display.restriction_enzyme_display_mode = RestrictionEnzymeDisplayMode::AllInView;

        let linear_svg = export_linear_svg(dna, &display);
        let circular_svg = export_circular_svg(dna, &display);
        assert_visual_svg_lint(
            &linear_svg,
            &[
                ("feature-block", 5),
                ("feature-label", 5),
                ("restriction-label", 9),
                ("restriction-site-tick", 9),
            ],
        );
        assert_visual_svg_lint(
            &circular_svg,
            &[
                ("feature-block", 5),
                ("feature-label", 5),
                ("restriction-label", 9),
                ("restriction-site-leader", 9),
            ],
        );

        for label in ["lac promoter", "AmpR", "TetR", "ori", "MCS"] {
            assert!(
                linear_svg.contains(label),
                "linear benchmark SVG should include feature label {label}"
            );
            assert!(
                circular_svg.contains(label),
                "circular benchmark SVG should include feature label {label}"
            );
        }
        for enzyme in [
            "EcoRI", "HindIII", "BamHI", "PstI", "SalI", "SmaI", "XbaI", "SacI", "KpnI",
        ] {
            assert!(
                linear_svg.contains(enzyme),
                "linear benchmark SVG should include restriction site {enzyme}"
            );
            assert!(
                circular_svg.contains(enzyme),
                "circular benchmark SVG should include restriction site {enzyme}"
            );
        }
        assert!(linear_svg.contains("dense synthetic plasmid benchmark"));
        assert!(linear_svg.contains("361 bp"));
        assert!(circular_svg.contains("dense synthetic plasmid benchmark"));
        assert!(
            linear_svg
                .matches("data-gentle-role=\"feature-label\"")
                .count()
                >= 5
        );
        assert!(
            circular_svg
                .matches("data-gentle-role=\"feature-label\"")
                .count()
                >= 5
        );
        assert_eq!(
            linear_svg
                .matches("data-gentle-role=\"restriction-label\"")
                .count(),
            9
        );
        assert_eq!(
            circular_svg
                .matches("data-gentle-role=\"restriction-label\"")
                .count(),
            9
        );
        assert!(linear_svg.contains("data-gentle-feature-kind=\"cds\""));
        assert!(circular_svg.contains("data-gentle-feature-kind=\"cds\""));
        assert!(linear_svg.contains("data-gentle-feature-kind=\"restriction_site\""));
        assert!(circular_svg.contains("data-gentle-feature-kind=\"restriction_site\""));
        assert!(!linear_svg.contains("NaN"));
        assert!(!circular_svg.contains("NaN"));
    }

    #[test]
    fn vcf_display_filter_applies_to_svg_export() {
        let mut dna_linear = DNAsequence::from_sequence(&"ATGC".repeat(80)).unwrap();
        dna_linear.update_computed_features();
        push_vcf_track_feature(
            &mut dna_linear,
            "VCF keep",
            10,
            20,
            "SNP",
            "PASS",
            40.0,
            "AC=1;AN=2",
        );
        push_vcf_track_feature(
            &mut dna_linear,
            "VCF drop",
            30,
            40,
            "DEL",
            "q10",
            10.0,
            "AN=2",
        );

        let mut display = DisplaySettings::default();
        display.vcf_display_show_snp = true;
        display.vcf_display_show_ins = false;
        display.vcf_display_show_del = false;
        display.vcf_display_show_sv = false;
        display.vcf_display_show_other = false;
        display.vcf_display_pass_only = true;
        display.vcf_display_use_min_qual = true;
        display.vcf_display_min_qual = 20.0;
        display.vcf_display_required_info_keys = vec!["AC".to_string()];

        let linear_svg = export_linear_svg(&dna_linear, &display);
        assert!(linear_svg.contains("VCF keep"));
        assert!(!linear_svg.contains("VCF drop"));
        assert!(linear_svg.contains("#e17f0f"));

        let mut dna_circular = dna_linear.clone();
        dna_circular.set_circular(true);
        let circular_svg = export_circular_svg(&dna_circular, &display);
        assert!(circular_svg.contains("VCF keep"));
        assert!(!circular_svg.contains("VCF drop"));
    }

    #[test]
    fn linear_svg_export_sizes_height_to_content() {
        let dna = DNAsequence::from_sequence("ATGCATGCATGCATGC").expect("sequence");
        let svg = export_linear_svg(&dna, &DisplaySettings::default());
        let height_marker = "height=\"";
        let height_start =
            svg.find(height_marker).expect("svg height attribute") + height_marker.len();
        let height_rest = &svg[height_start..];
        let height_end = height_rest.find('"').expect("svg height terminator");
        let height_value = height_rest[..height_end]
            .parse::<f32>()
            .expect("svg height parses");
        assert!(
            height_value < H,
            "content-sized linear export should be shorter than fixed 700px canvas, got {height_value}"
        );
        assert!(
            height_value >= LINEAR_SVG_MIN_HEIGHT,
            "content-sized linear export should respect minimum height, got {height_value}"
        );
    }

    #[test]
    fn linear_svg_export_honors_active_viewport_and_clips_features() {
        let mut dna = DNAsequence::from_sequence(&"ATGC".repeat(250)).expect("sequence");
        dna.features_mut().push(gb_io::seq::Feature {
            kind: "mRNA".into(),
            location: Location::simple_range(390, 420),
            qualifiers: vec![("label".into(), Some("visible_tx".to_string()))],
        });
        dna.features_mut().push(gb_io::seq::Feature {
            kind: "mRNA".into(),
            location: Location::simple_range(10, 20),
            qualifiers: vec![("label".into(), Some("hidden_tx".to_string()))],
        });

        let mut display = DisplaySettings::default();
        display.show_gene_features = false;
        display.show_restriction_enzymes = false;
        display.show_gc_contents = false;
        display.linear_view_start_bp = 400;
        display.linear_view_span_bp = 100;

        let svg = export_linear_svg(&dna, &display);
        assert!(svg.contains("401..500 (100 bp view of 1000 bp)"));
        assert!(svg.contains("visible_tx"));
        assert!(!svg.contains("hidden_tx"));
    }

    #[test]
    fn linear_svg_export_renders_variation_as_baseline_marker() {
        let mut dna = DNAsequence::from_sequence(&"ATGC".repeat(80)).expect("sequence");
        push_variation_feature(&mut dna, "rs9923231", 120, 121);

        let svg = export_linear_svg(&dna, &DisplaySettings::default());
        assert!(svg.contains("rs9923231"));
        assert!(svg.contains("<circle"));
        assert!(svg.contains("stroke=\"#e17f0f\""));
        assert!(!svg.contains("<rect fill=\"#e17f0f\""));
    }

    #[test]
    fn linear_svg_export_marks_transcription_start_and_direction() {
        let mut dna = DNAsequence::from_sequence(&"ATGC".repeat(200)).expect("sequence");
        dna.features_mut().push(gb_io::seq::Feature {
            kind: "CDS".into(),
            location: Location::simple_range(20, 80),
            qualifiers: vec![("label".into(), Some("luc2".to_string()))],
        });
        dna.features_mut().push(gb_io::seq::Feature {
            kind: "mRNA".into(),
            location: Location::Complement(Box::new(Location::simple_range(120, 180))),
            qualifiers: vec![("label".into(), Some("VKORC1".to_string()))],
        });

        let svg = export_linear_svg(&dna, &DisplaySettings::default());
        assert!(
            svg.matches("data-gentle-role=\"linear-transcription-start-tick\"")
                .count()
                >= 2
        );
        assert!(
            svg.matches("data-gentle-role=\"linear-transcription-start-halo\"")
                .count()
                >= 2
        );
        assert!(
            svg.matches("data-gentle-role=\"linear-transcription-start-arrow\"")
                .count()
                >= 2
        );
    }

    #[test]
    fn linear_svg_export_hides_fallback_coordinate_labels_and_compacts_nearby_tfbs_names() {
        let mut dna = DNAsequence::from_sequence(&"ATGC".repeat(120)).expect("sequence");
        dna.features_mut().push(gb_io::seq::Feature {
            kind: "mRNA".into(),
            location: Location::simple_range(30, 90),
            qualifiers: vec![],
        });
        push_tfbs_feature(&mut dna, "HNF4A", 40, 45, 2.0);
        push_tfbs_feature(&mut dna, "HNF4A", 42, 47, 2.0);

        let mut display = DisplaySettings::default();
        display.show_tfbs = true;
        let svg = export_linear_svg(&dna, &display);
        assert!(!svg.contains("30..90"));
        assert_eq!(svg.matches("HNF4A").count(), 1);
        let hnf4a_element = svg_text_element_for_label(
            &svg,
            "TFBS motif hits: thin green blocks; motif labels are summarized here to avoid collisions: HNF4A x2.",
        );
        assert!(hnf4a_element.contains("data-gentle-role=\"linear-evidence-legend-line\""));
    }

    #[test]
    fn linear_svg_export_adds_evidence_legend_and_declutters_track_labels() {
        let mut dna = DNAsequence::from_sequence(&"ATGC".repeat(400)).expect("sequence");
        dna.set_name("NC_000001");
        dna.features_mut().push(gb_io::seq::Feature {
            kind: "gene".into(),
            location: Location::simple_range(10, 300),
            qualifiers: vec![("gene".into(), Some("TP73".to_string()))],
        });
        dna.features_mut().push(gb_io::seq::Feature {
            kind: "track".into(),
            location: Location::simple_range(80, 140),
            qualifiers: vec![
                (
                    "label".into(),
                    Some("AdTAp73alpha-AdGFP PSR_TP73_0001".to_string()),
                ),
                (
                    "gentle_generated".into(),
                    Some("microarray_track_projection".to_string()),
                ),
                ("gentle_track_source".into(), Some("Array".to_string())),
                (
                    "gentle_array_dataset".into(),
                    Some("E-MTAB-14704".to_string()),
                ),
                (
                    "gentle_array_contrast".into(),
                    Some("AdTAp73alpha-AdGFP".to_string()),
                ),
                ("logFC".into(), Some("1.5".to_string())),
                ("adj_P_Val".into(), Some("0.02".to_string())),
            ],
        });
        push_tfbs_feature(&mut dna, "TP73", 95, 105, 2.0);
        push_tfbs_feature(&mut dna, "TP73", 110, 120, 2.0);

        let mut display = DisplaySettings::default();
        display.show_tfbs = true;
        display.show_array_features = true;
        display.linear_view_start_bp = 0;
        display.linear_view_span_bp = 240;

        let viewport = normalize_linear_export_viewport(&dna, &display);
        let layout = compute_linear_svg_feature_layout(&dna, &display, viewport, 60.0, W - 60.0);
        let gene_idx = layout
            .features
            .iter()
            .position(|feature| feature.is_gene)
            .expect("gene feature");
        let array_idx = layout
            .features
            .iter()
            .position(|feature| feature.is_array_track)
            .expect("array feature");
        assert!(!layout.features[array_idx].is_regulatory);
        assert_eq!(layout.lane_top_by_idx[gene_idx], 0);
        assert_eq!(layout.lane_top_by_idx[array_idx], 1);

        let svg = export_linear_svg(&dna, &display);
        assert!(svg.contains("data-gentle-role=\"linear-evidence-legend-panel\""));
        assert!(svg.contains("Figure legend"));
        assert!(svg.contains("kinked arrow marks transcription start site"));
        assert!(svg.contains("TFBS motif hits: thin green blocks"));
        assert!(svg.contains("TP73 x2"));
        assert!(svg.contains("array projections use logFC color"));
        assert!(svg.contains("#bd6262"));
        assert!(svg.contains("Array E-MTAB-14704 AdTAp73alpha-AdGFP"));
        assert!(svg.contains("Provenance: sequence NC_000001; local view 1..240"));
        assert!(!svg.contains("AdTAp73alpha-AdGFP PSR_TP73_0001"));
    }

    #[test]
    fn linear_svg_export_prefers_gene_symbols_over_accession_like_transcript_labels() {
        let mut dna = DNAsequence::from_sequence(&"ATGC".repeat(160)).expect("sequence");
        dna.features_mut().push(gb_io::seq::Feature {
            kind: "mRNA".into(),
            location: Location::Complement(Box::new(Location::simple_range(40, 120))),
            qualifiers: vec![
                ("label".into(), Some("ENST00000498155".to_string())),
                ("transcript_id".into(), Some("ENST00000498155".to_string())),
                ("gene".into(), Some("VKORC1".to_string())),
            ],
        });
        dna.features_mut().push(gb_io::seq::Feature {
            kind: "mRNA".into(),
            location: Location::Complement(Box::new(Location::simple_range(44, 118))),
            qualifiers: vec![
                ("label".into(), Some("ENST00000420057".to_string())),
                ("transcript_id".into(), Some("ENST00000420057".to_string())),
                ("gene".into(), Some("VKORC1".to_string())),
            ],
        });
        dna.features_mut().push(gb_io::seq::Feature {
            kind: "mRNA".into(),
            location: Location::simple_range(10, 70),
            qualifiers: vec![
                ("label".into(), Some("ENST00000624508".to_string())),
                ("transcript_id".into(), Some("ENST00000624508".to_string())),
            ],
        });

        let svg = export_linear_svg(&dna, &DisplaySettings::default());
        assert_eq!(svg.matches("VKORC1").count(), 1);
        assert!(!svg.contains("ENST00000498155"));
        assert!(!svg.contains("ENST00000420057"));
        assert!(!svg.contains("ENST00000624508"));
    }

    #[test]
    fn mrna_features_are_rendered_with_directional_pointed_bars() {
        let mrna = gb_io::seq::Feature {
            kind: "mRNA".into(),
            location: Location::simple_range(20, 80),
            qualifiers: vec![],
        };
        assert!(feature_pointy(&mrna));
    }

    #[test]
    fn promoter_features_are_rendered_with_directional_pointed_bars() {
        let promoter = gb_io::seq::Feature {
            kind: "promoter".into(),
            location: Location::simple_range(20, 80),
            qualifiers: vec![],
        };
        assert!(feature_pointy(&promoter));
        assert!(has_transcription_direction(&promoter));
    }

    #[test]
    fn promoter_can_hide_export_tss_marker_via_qualifier() {
        let mut dna = DNAsequence::from_sequence(&"ATGC".repeat(200)).expect("sequence");
        dna.features_mut().push(gb_io::seq::Feature {
            kind: "promoter".into(),
            location: Location::simple_range(20, 80),
            qualifiers: vec![
                ("label".into(), Some("insert".to_string())),
                ("gentle_export_tss_marker".into(), Some("none".to_string())),
            ],
        });
        dna.set_circular(true);

        let svg = export_circular_svg(&dna, &DisplaySettings::default());
        assert!(!svg.contains("data-gentle-role=\"transcription-start-arrow-shaft\""));
        assert!(!svg.contains("data-gentle-role=\"transcription-start-arrow\""));
        assert!(svg.contains("insert"));
    }

    #[test]
    fn circular_svg_export_uses_transparent_background_and_marks_variation_and_tss() {
        let mut dna = DNAsequence::from_sequence(&"ATGC".repeat(200)).expect("sequence");
        dna.features_mut().push(gb_io::seq::Feature {
            kind: "CDS".into(),
            location: Location::simple_range(20, 80),
            qualifiers: vec![("label".into(), Some("luc2".to_string()))],
        });
        dna.features_mut().push(gb_io::seq::Feature {
            kind: "CDS".into(),
            location: Location::Complement(Box::new(Location::simple_range(120, 180))),
            qualifiers: vec![("label".into(), Some("bla".to_string()))],
        });
        push_variation_feature(&mut dna, "rs9923231", 130, 131);
        dna.set_circular(true);

        let svg = export_circular_svg(&dna, &DisplaySettings::default());
        assert!(!svg.contains("<rect fill=\"#ffffff\""));
        assert!(svg.contains("data-gentle-role=\"variation-marker-line\""));
        assert!(svg.contains("data-gentle-role=\"variation-marker-dot\""));
        assert!(svg.contains("rs9923231"));
        assert!(
            svg.matches("data-gentle-role=\"transcription-start-arrow\"")
                .count()
                >= 2
        );
        assert!(
            svg.matches("data-gentle-role=\"transcription-start-arrow-shaft\"")
                .count()
                >= 2
        );
    }

    fn svg_text_element_for_label<'a>(svg: &'a str, label: &str) -> &'a str {
        let needle = format!(">\n{label}\n</text>");
        let text_end = svg.find(&needle).expect("label text present");
        let text_start = svg[..text_end].rfind("<text ").expect("text element start");
        let element_end = svg[text_end..]
            .find("</text>")
            .map(|idx| text_end + idx + "</text>".len())
            .expect("text element end");
        &svg[text_start..element_end]
    }

    #[test]
    fn regulatory_feature_name_prefers_standard_name_or_gene_context() {
        let tac = gb_io::seq::Feature {
            kind: "regulatory".into(),
            location: Location::simple_range(20, 40),
            qualifiers: vec![
                ("regulatory_class".into(), Some("promoter".to_string())),
                ("standard_name".into(), Some("tac".to_string())),
                (
                    "note".into(),
                    Some("tac promoter for inducible expression".to_string()),
                ),
            ],
        };
        let bla = gb_io::seq::Feature {
            kind: "regulatory".into(),
            location: Location::simple_range(100, 120),
            qualifiers: vec![
                ("regulatory_class".into(), Some("promoter".to_string())),
                ("gene".into(), Some("bla".to_string())),
            ],
        };

        assert_eq!(feature_name(&tac).0, "tac promoter");
        assert_eq!(feature_name(&bla).0, "bla promoter");
    }

    #[test]
    fn feature_name_prefers_compact_product_and_misc_feature_note_labels() {
        let gst = gb_io::seq::Feature {
            kind: "CDS".into(),
            location: Location::simple_range(20, 60),
            qualifiers: vec![
                ("protein_id".into(), Some("AAA57095.1".to_string())),
                (
                    "product".into(),
                    Some("glutathione S-transferase".to_string()),
                ),
            ],
        };
        let factor_xa = gb_io::seq::Feature {
            kind: "misc_feature".into(),
            location: Location::simple_range(61, 72),
            qualifiers: vec![(
                "note".into(),
                Some("encodes factor Xa recognition site".to_string()),
            )],
        };
        let mcs = gb_io::seq::Feature {
            kind: "misc_feature".into(),
            location: Location::simple_range(73, 90),
            qualifiers: vec![(
                "note".into(),
                Some("Multiple Cloning Site (MCS); contains BamHI, SmaI and EcoRI".to_string()),
            )],
        };

        assert_eq!(feature_name(&gst).0, "GST");
        assert_eq!(feature_name(&factor_xa).0, "factor Xa");
        assert_eq!(feature_name(&mcs).0, "MCS");
    }

    #[test]
    fn feature_legend_line_prefers_full_name_and_function_for_common_vector_parts() {
        let gst = gb_io::seq::Feature {
            kind: "CDS".into(),
            location: Location::simple_range(20, 60),
            qualifiers: vec![(
                "product".into(),
                Some("glutathione S-transferase".to_string()),
            )],
        };
        let laciq = gb_io::seq::Feature {
            kind: "CDS".into(),
            location: Location::simple_range(80, 140),
            qualifiers: vec![("product".into(), Some("lac repressor".to_string()))],
        };
        let mcs = gb_io::seq::Feature {
            kind: "misc_feature".into(),
            location: Location::simple_range(141, 160),
            qualifiers: vec![(
                "note".into(),
                Some("Multiple Cloning Site (MCS); contains BamHI, SmaI and EcoRI".to_string()),
            )],
        };

        assert_eq!(
            feature_legend_line(&gst, "GST").as_deref(),
            Some("Glutathione S-transferase (GST): fusion partner for tagged expression")
        );
        assert_eq!(
            feature_legend_line(&laciq, "lacIq").as_deref(),
            Some("Lac repressor (lacIq): tighter repression of inducible expression")
        );
        assert_eq!(
            feature_legend_line(&mcs, "MCS").as_deref(),
            Some("Multiple cloning site (MCS): unique cloning sites for insert design")
        );
    }

    #[test]
    fn circular_title_prefers_definition_and_accession_for_cryptic_names() {
        let mut dna = DNAsequence::from_sequence(&"ATGC".repeat(40)).expect("sequence");
        dna.set_name("XXU13852");
        let mut seq_value = serde_json::to_value(&dna).expect("serialize dna");
        seq_value["seq"]["definition"] =
            serde_json::json!("pGEX-3X cloning vector, complete sequence.");
        seq_value["seq"]["accession"] = serde_json::json!("U13852");
        seq_value["seq"]["version"] = serde_json::json!("U13852.1");
        let dna: DNAsequence = serde_json::from_value(seq_value).expect("deserialize dna");

        assert_eq!(circular_title_text(&dna), "pGEX-3X (U13852.1)");
    }

    #[test]
    fn collect_features_prefers_gene_over_equivalent_cds() {
        let mut dna = DNAsequence::from_sequence(&"ATGC".repeat(120)).expect("sequence");
        dna.features_mut().push(gb_io::seq::Feature {
            kind: "gene".into(),
            location: Location::simple_range(40, 120),
            qualifiers: vec![("gene".into(), Some("lacIq".to_string()))],
        });
        dna.features_mut().push(gb_io::seq::Feature {
            kind: "CDS".into(),
            location: Location::simple_range(40, 120),
            qualifiers: vec![("gene".into(), Some("lacIq".to_string()))],
        });
        dna.features_mut().push(gb_io::seq::Feature {
            kind: "gene".into(),
            location: Location::simple_range(180, 300),
            qualifiers: vec![("gene".into(), Some("bla".to_string()))],
        });
        dna.features_mut().push(gb_io::seq::Feature {
            kind: "CDS".into(),
            location: Location::simple_range(200, 300),
            qualifiers: vec![("gene".into(), Some("bla".to_string()))],
        });

        let display = DisplaySettings::default();
        let features = collect_features(
            &dna,
            &display,
            dna.len(),
            normalize_linear_export_viewport(&dna, &display),
        );
        let laciq: Vec<_> = features
            .iter()
            .filter(|feature| feature.label == "lacIq")
            .collect();

        assert_eq!(laciq.len(), 1);
        assert_eq!(laciq[0].kind_role, FeatureKindRole::Cds);
        assert_eq!(laciq[0].color, "#1f4fcc");
        assert_eq!(laciq[0].from, 40);
        assert_eq!(laciq[0].to, 120);

        let bla: Vec<_> = features
            .iter()
            .filter(|feature| feature.label == "bla")
            .collect();
        assert_eq!(bla.len(), 1);
        assert_eq!(bla[0].kind_role, FeatureKindRole::Cds);
        assert_eq!(bla[0].from, 200);
        assert_eq!(bla[0].to, 300);
    }

    #[test]
    fn circular_svg_functional_misc_feature_uses_host_anchor_leader() {
        let mut dna = DNAsequence::from_sequence(&"ATGC".repeat(200)).expect("sequence");
        dna.features_mut().push(gb_io::seq::Feature {
            kind: "CDS".into(),
            location: Location::simple_range(20, 120),
            qualifiers: vec![(
                "product".into(),
                Some("glutathione S-transferase".to_string()),
            )],
        });
        dna.features_mut().push(gb_io::seq::Feature {
            kind: "misc_feature".into(),
            location: Location::simple_range(92, 104),
            qualifiers: vec![(
                "note".into(),
                Some("encodes factor Xa recognition site".to_string()),
            )],
        });
        dna.set_circular(true);

        let svg = export_circular_svg(&dna, &DisplaySettings::default());
        assert!(svg.contains("factor Xa"));
        assert!(svg.contains("data-gentle-role=\"functional-annotation-leader\""));
    }

    #[test]
    fn circular_feature_label_placement_nudges_away_from_occupied_rects() {
        let len = 1000;
        let cx = W * 0.56;
        let cy = H * 0.52;
        let pos = 700;
        let base_radius = H.min(W) * 0.33 * 1.1;
        let label = "lacIq";

        let base =
            circular_feature_label_placement(pos, len, cx, cy, base_radius, false, label, &[]);
        let nudged = circular_feature_label_placement(
            pos,
            len,
            cx,
            cy,
            base_radius,
            false,
            label,
            &[base.occupied_rect],
        );

        assert!(!nudged.occupied_rect.intersects(&base.occupied_rect));
        assert!(
            (nudged.x - base.x).abs() > 0.5 || (nudged.y - base.y).abs() > 0.5,
            "expected nudged placement to move away from occupied rect"
        );
    }

    #[test]
    fn circular_svg_feature_labels_anchor_outward_by_side() {
        let mut dna = DNAsequence::from_sequence(&"ATGC".repeat(200)).expect("sequence");
        dna.features_mut().push(gb_io::seq::Feature {
            kind: "CDS".into(),
            location: Location::simple_range(20, 80),
            qualifiers: vec![("gene".into(), Some("right_gene".to_string()))],
        });
        dna.features_mut().push(gb_io::seq::Feature {
            kind: "CDS".into(),
            location: Location::simple_range(520, 580),
            qualifiers: vec![("gene".into(), Some("left_gene".to_string()))],
        });
        dna.set_circular(true);

        let svg = export_circular_svg(&dna, &DisplaySettings::default());
        let right_element = svg_text_element_for_label(&svg, "right_gene");
        let left_element = svg_text_element_for_label(&svg, "left_gene");

        assert!(right_element.contains("text-anchor=\"start\""));
        assert!(left_element.contains("text-anchor=\"end\""));
    }

    #[test]
    fn circular_svg_includes_narrative_legend_for_common_vector_parts() {
        let mut dna = DNAsequence::from_sequence(&"ATGC".repeat(200)).expect("sequence");
        dna.features_mut().push(gb_io::seq::Feature {
            kind: "CDS".into(),
            location: Location::simple_range(20, 80),
            qualifiers: vec![(
                "product".into(),
                Some("glutathione S-transferase".to_string()),
            )],
        });
        dna.features_mut().push(gb_io::seq::Feature {
            kind: "misc_feature".into(),
            location: Location::simple_range(81, 92),
            qualifiers: vec![(
                "note".into(),
                Some("encodes factor Xa recognition site".to_string()),
            )],
        });
        dna.set_circular(true);

        let svg = export_circular_svg(&dna, &DisplaySettings::default());
        assert!(svg.contains("Annotated parts"));
        assert!(svg.contains("Glutathione S-transferase (GST):"));
        assert!(svg.contains("Factor Xa recognition site:"));
    }

    #[test]
    fn linear_svg_export_prefers_tfbs_bound_moiety_label() {
        let mut dna = DNAsequence::from_sequence(&"ATGC".repeat(80)).expect("sequence");
        dna.features_mut().push(gb_io::seq::Feature {
            kind: "TFBS".into(),
            location: Location::simple_range(40, 49),
            qualifiers: vec![
                ("label".into(), Some("TFBS MA0079.5".to_string())),
                ("tf_id".into(), Some("MA0079.5".to_string())),
                ("bound_moiety".into(), Some("SP1".to_string())),
                ("llr_bits".into(), Some("12.5".to_string())),
                ("llr_quantile".into(), Some("0.999".to_string())),
                ("true_log_odds_quantile".into(), Some("0.999".to_string())),
            ],
        });

        let mut display = DisplaySettings::default();
        display.show_tfbs = true;
        let svg = export_linear_svg(&dna, &display);
        assert!(svg.contains("SP1"));
        assert!(!svg.contains("TFBS MA0079.5"));
    }

    #[test]
    fn linear_svg_export_colors_and_labels_rmsk_repeat_subtypes() {
        let mut dna = DNAsequence::from_sequence(&"ATGC".repeat(120)).expect("sequence");
        dna.features_mut().push(gb_io::seq::Feature {
            kind: "repeat_region".into(),
            location: Location::simple_range(80, 180),
            qualifiers: vec![
                ("repName".into(), Some("L1PA2".to_string())),
                ("repClass".into(), Some("LINE".to_string())),
                ("repFamily".into(), Some("L1".to_string())),
            ],
        });

        let svg = export_linear_svg(&dna, &DisplaySettings::default());
        assert!(svg.contains("L1PA2 (LINE / L1)"));
        assert!(svg.contains("#2563eb"));
    }

    #[test]
    fn linear_svg_export_honors_repeat_feature_visibility() {
        let mut dna = DNAsequence::from_sequence(&"ATGC".repeat(120)).expect("sequence");
        dna.features_mut().push(gb_io::seq::Feature {
            kind: "repeat_region".into(),
            location: Location::simple_range(80, 180),
            qualifiers: vec![
                ("repName".into(), Some("AluY".to_string())),
                ("repClass".into(), Some("SINE".to_string())),
                ("repFamily".into(), Some("Alu".to_string())),
            ],
        });

        let mut display = DisplaySettings::default();
        display.show_repeat_features = false;
        let svg = export_linear_svg(&dna, &display);
        assert!(!svg.contains("AluY"));
        assert!(!svg.contains("SINE / Alu"));
    }

    #[test]
    #[cfg(feature = "snapshot-tests")]
    #[ignore = "regenerates SVG snapshot fixtures; run manually"]
    fn write_snapshots() {
        let mut dna_linear = DNAsequence::from_sequence(&"ATGC".repeat(80)).unwrap();
        dna_linear.update_computed_features();
        let linear = export_linear_svg(&dna_linear, &DisplaySettings::default());
        fs::write("tests/snapshots/linear/minimal.svg", linear).unwrap();

        let mut dna_circular = DNAsequence::from_sequence(&"ATGC".repeat(80)).unwrap();
        dna_circular.set_circular(true);
        dna_circular.update_computed_features();
        let circular = export_circular_svg(&dna_circular, &DisplaySettings::default());
        fs::write("tests/snapshots/circular/minimal.svg", circular).unwrap();
    }
}
