//! Portable restriction digest preview, fragment origins and reviewed selection.

use serde::{Deserialize, Serialize};

use crate::{GelRunConditions, GelTopologyForm, SeqId};

pub const RESTRICTION_DIGEST_GEL_SCHEMA: &str = "gentle.restriction_digest_gel.v1";

/// Amount of starting template in the final digest volume, not gel loading data.
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct RestrictionDigestQuantity {
    pub template_pmol: f64,
    pub final_digest_volume_ul: f64,
}

/// Review an existing sequence without materializing fragments.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct RestrictionDigestGelRequest {
    pub seq_id: SeqId,
    pub enzymes: Vec<String>,
    #[serde(default)]
    pub ladders: Vec<String>,
    #[serde(default)]
    pub conditions: GelRunConditions,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub quantity: Option<RestrictionDigestQuantity>,
    #[serde(default)]
    pub include_svg: bool,
    /// Optional one-based position in the report's fragment list.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub map_fragment_1based: Option<usize>,
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct RestrictionDigestGelFragment {
    /// Preview-local key, never a project sequence ID.
    pub label: String,
    /// Reference-strand length between cuts (or template ends) for the gel.
    /// The retained duplex core can be shorter; see `origin.forward_spans`.
    pub length_bp: usize,
    pub topology: GelTopologyForm,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub origin: Option<RestrictionDigestFragmentOrigin>,
}

/// One forward-strand span of the template, in fragment traversal order.
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub struct RestrictionDigestOriginSpan {
    pub start_0based: usize,
    pub end_0based_exclusive: usize,
}

/// Cut boundaries in template coordinates, counted between bases.
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub struct RestrictionDigestEndCut {
    pub enzyme: String,
    pub forward_boundary_0based: usize,
    pub reverse_boundary_0based: usize,
}

/// Origin of the fragment core, excluding separately stored overhangs.
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub struct RestrictionDigestFragmentOrigin {
    pub forward_spans: Vec<RestrictionDigestOriginSpan>,
    pub left_cut: Option<RestrictionDigestEndCut>,
    pub right_cut: Option<RestrictionDigestEndCut>,
}

/// A selection from one reviewed preview, never a request to create all fragments.
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct RestrictionDigestSelection {
    pub expected_preview_sha256: String,
    pub fragment_numbers_1based: Vec<usize>,
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct RestrictionDigestGelBand {
    pub apparent_bp: usize,
    pub min_bp: usize,
    pub max_bp: usize,
    pub fragment_labels: Vec<String>,
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct RestrictionDigestGelReport {
    pub schema: String,
    pub request: RestrictionDigestGelRequest,
    pub effective_enzymes: Vec<String>,
    pub selected_ladders: Vec<String>,
    pub effective_conditions: GelRunConditions,
    pub fragments: Vec<RestrictionDigestGelFragment>,
    /// Locks the template, enzyme definitions and ordered fragment table.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub preview_sha256: Option<String>,
    pub bands: Vec<RestrictionDigestGelBand>,
    /// Per fragment instance, not per band. Assumes complete digestion, no loss
    /// and one copy of each predicted fragment per template molecule.
    pub theoretical_molarity_per_fragment_um: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub svg: Option<String>,
    /// Predicted product map for the requested list entry, not a template interval.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub fragment_map_svg: Option<String>,
}
