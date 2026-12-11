//! Portable restriction digest preview, fragment origins and reviewed selection.

use serde::{Deserialize, Serialize};
use std::collections::{BTreeMap, BTreeSet};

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

#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum RestrictionDigestAssemblySpanKind {
    Destination,
    Insert,
    EngineeredOverlap,
}

/// A historical source interval in its own stored forward coordinates.
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub struct RestrictionDigestAssemblySource {
    pub seq_id: SeqId,
    pub span: RestrictionDigestOriginSpan,
    pub reverse: bool,
}

/// The intersection of one recorded assembly span with a retained duplex core.
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub struct RestrictionDigestAssemblyContribution {
    pub kind: RestrictionDigestAssemblySpanKind,
    pub product_span: RestrictionDigestOriginSpan,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub fragment_id: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub source: Option<RestrictionDigestAssemblySource>,
}

/// Product-bound assembly history, not verification of the currently loaded sources.
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(tag = "status", rename_all = "snake_case")]
pub enum RestrictionDigestAssemblyOrigins {
    RecordedGibson {
        plan_id: String,
        op_id: String,
        product_sequence_sha256: String,
        /// Preview-local fragment labels map to retained spans in traversal order.
        fragments: BTreeMap<String, Vec<RestrictionDigestAssemblyContribution>>,
    },
    LegacyGibson,
    Unreadable,
    ProductChanged,
}

impl RestrictionDigestAssemblyOrigins {
    /// Compact human labels without changing fragment identity or band membership.
    pub fn fragment_summary(&self, label: &str) -> Option<String> {
        let Self::RecordedGibson { fragments, .. } = self else {
            return None;
        };
        let rows = fragments.get(label)?;
        let mut seen = BTreeSet::new();
        let labels = rows
            .iter()
            .filter_map(|row| {
                let name = match &row.kind {
                    RestrictionDigestAssemblySpanKind::EngineeredOverlap => "junction (unassigned)",
                    RestrictionDigestAssemblySpanKind::Destination
                    | RestrictionDigestAssemblySpanKind::Insert => row
                        .fragment_id
                        .as_deref()
                        .or_else(|| row.source.as_ref().map(|source| source.seq_id.as_str()))?,
                };
                seen.insert(name).then_some(name)
            })
            .collect::<Vec<_>>();
        (!labels.is_empty()).then(|| labels.join(" + "))
    }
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
    /// Absent for older previews or when no assembly-origin record is available.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub assembly_origins: Option<RestrictionDigestAssemblyOrigins>,
    /// Per fragment instance, not per band. Assumes complete digestion, no loss
    /// and one copy of each predicted fragment per template molecule.
    pub theoretical_molarity_per_fragment_um: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub svg: Option<String>,
    /// Predicted product map for the requested list entry, not a template interval.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub fragment_map_svg: Option<String>,
}

impl RestrictionDigestGelReport {
    /// Resolve a zero-based sample band to exact fragment ordinals in report order.
    /// The apparent size is not an identity: bands can contain multiple fragments.
    pub fn band_fragment_numbers(&self, band_index: usize) -> Option<Vec<usize>> {
        let band = self.bands.get(band_index)?;
        let labels: BTreeSet<_> = band.fragment_labels.iter().map(String::as_str).collect();
        if labels.is_empty() || labels.len() != band.fragment_labels.len() {
            return None;
        }
        let mut matched = BTreeSet::new();
        let mut numbers = Vec::with_capacity(labels.len());
        for (index, fragment) in self.fragments.iter().enumerate() {
            let label = fragment.label.as_str();
            if labels.contains(label) {
                if !matched.insert(label) {
                    return None;
                }
                numbers.push(index + 1);
            }
        }
        (matched == labels).then_some(numbers)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn restriction_digest_band_numbers_are_bound_to_labels_not_size() {
        let mut report: RestrictionDigestGelReport = serde_json::from_value(serde_json::json!({
            "schema": RESTRICTION_DIGEST_GEL_SCHEMA,
            "request": {"seq_id": "toy", "enzymes": ["EcoRI"]},
            "effective_enzymes": ["EcoRI"], "selected_ladders": [],
            "effective_conditions": GelRunConditions::default(),
            "fragments": [
                {"label": "Fragment 1", "length_bp": 37, "topology": GelTopologyForm::Linear},
                {"label": "Fragment 2", "length_bp": 37, "topology": GelTopologyForm::Linear},
                {"label": "Fragment 3", "length_bp": 40, "topology": GelTopologyForm::Linear}
            ],
            "bands": [
                {"apparent_bp": 38, "min_bp": 37, "max_bp": 40,
                 "fragment_labels": ["Fragment 3", "Fragment 1"]},
                {"apparent_bp": 38, "min_bp": 37, "max_bp": 37, "fragment_labels": ["Fragment 2"]}
            ],
            "theoretical_molarity_per_fragment_um": null
        }))
        .unwrap();
        assert_eq!(report.band_fragment_numbers(0), Some(vec![1, 3]));
        assert_eq!(report.band_fragment_numbers(1), Some(vec![2]));
        assert_eq!(report.band_fragment_numbers(2), None);
        report.fragments[1].label = "Fragment 1".into();
        assert_eq!(report.band_fragment_numbers(0), None);
        assert_eq!(report.band_fragment_numbers(1), None);
    }
}
