//! Portable inputs and outputs for a read-only restriction digest gel simulation.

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
    pub length_bp: usize,
    pub topology: GelTopologyForm,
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
