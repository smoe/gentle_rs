//! Transient epistemic presentation for one explicitly addressed element.
//!
//! This contract labels how GENtle may present an existing typed element. It
//! is not a claim ontology, evidence validator, persistence record or
//! execution authority. Classification must cite explicit stored fields.

use crate::molecular_navigation::{
    MOLECULAR_FOCUS_ADDRESS_SCHEMA, MolecularFocusAddress, MolecularFocusElement,
};
use serde::{Deserialize, Serialize};
use std::collections::BTreeSet;

pub const PRESENTATION_DESCRIPTOR_SCHEMA: &str = "gentle.presentation_descriptor.v1";
pub const PRESENTATION_ADDRESS_SCHEMA: &str = "gentle.presentation_element_address.v1";

/// Presentation role, not an outcome, confidence level or execution status.
#[derive(
    Debug, Clone, Copy, Serialize, Deserialize, PartialEq, Eq, PartialOrd, Ord, Hash, Default,
)]
#[serde(rename_all = "snake_case")]
pub enum PresentationBadge {
    Record,
    Plan,
    Computed,
    Observation,
    Assessment,
    Decision,
    Export,
    #[default]
    Unknown,
}

impl PresentationBadge {
    pub fn label(self) -> &'static str {
        match self {
            Self::Record => "Record",
            Self::Plan => "Plan",
            Self::Computed => "Computed",
            Self::Observation => "Observation",
            Self::Assessment => "Assessment",
            Self::Decision => "Decision",
            Self::Export => "Export",
            Self::Unknown => "Unknown",
        }
    }
}

/// Explicit source family for one currently supported presentation element.
///
/// New families require a reviewed enum variant and classification rule; an
/// arbitrary report name or ID prefix cannot become scientific semantics.
#[derive(Debug, Clone, Copy, Serialize, Deserialize, PartialEq, Eq, PartialOrd, Ord, Hash)]
#[serde(rename_all = "snake_case")]
pub enum PresentationElementKind {
    SequenceRecord,
    LineageNode,
    Container,
    Arrangement,
    OperationRecord,
    MacroInstance,
    RestrictionCloningHandoff,
    MolecularWorkflowNode,
    Dotplot,
    SequenceAlignment,
    GenomicMotifEvidence,
    SequencingTrace,
    SequencingConfirmationTargetSpec,
    SequencingConfirmationRead,
    SequencingConfirmationTargetAssessment,
    SequencingConfirmationVariantAssessment,
    SequencingConfirmationReport,
    GelImage,
    GelBandSizeEstimate,
    GelAnalysis,
    ConstructDesignEvidence,
    ConstructDesignFact,
    ConstructDecision,
    ConstructCandidate,
    ConstructReasoningGraph,
    FeatureBedExport,
    Unsupported,
}

/// Stable address for one record or one component within a mixed report.
///
/// `record_id` identifies the owning record/graph. `component_id` identifies
/// an independently classified child. A molecular focus may be attached when
/// the same element is already projected through workflow, cartoon and
/// specialist views; it remains transient and must be resolved at runtime.
#[derive(Debug, Clone, Serialize, Deserialize, PartialEq, Eq, PartialOrd, Ord, Hash)]
#[serde(deny_unknown_fields)]
pub struct PresentationElementAddress {
    pub schema: String,
    pub kind: PresentationElementKind,
    pub record_id: String,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub component_id: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub molecular_focus: Option<MolecularFocusAddress>,
}

impl PresentationElementAddress {
    pub fn record(kind: PresentationElementKind, record_id: impl Into<String>) -> Self {
        Self {
            schema: PRESENTATION_ADDRESS_SCHEMA.into(),
            kind,
            record_id: record_id.into(),
            component_id: None,
            molecular_focus: None,
        }
    }

    pub fn component(
        kind: PresentationElementKind,
        record_id: impl Into<String>,
        component_id: impl Into<String>,
    ) -> Self {
        Self {
            component_id: Some(component_id.into()),
            ..Self::record(kind, record_id)
        }
    }

    pub fn with_molecular_focus(mut self, focus: MolecularFocusAddress) -> Self {
        self.molecular_focus = Some(focus);
        self
    }

    pub fn validate(&self) -> Result<(), String> {
        if self.schema != PRESENTATION_ADDRESS_SCHEMA {
            return Err(format!(
                "Unsupported presentation address schema '{}'",
                self.schema
            ));
        }
        if self.record_id.trim().is_empty()
            || self
                .component_id
                .as_deref()
                .is_some_and(|id| id.trim().is_empty())
        {
            return Err("Presentation addresses require non-empty record/component IDs".into());
        }
        if let Some(focus) = &self.molecular_focus {
            if focus.schema != MOLECULAR_FOCUS_ADDRESS_SCHEMA
                || focus.handoff_id.trim().is_empty()
                || focus.graph_id.trim().is_empty()
                || focus.binding_id.trim().is_empty()
                || matches!(focus.element, MolecularFocusElement::Unknown)
            {
                return Err("Attached molecular focus is incomplete or unsupported".into());
            }
        }
        Ok(())
    }
}

/// Auditable reason why one badge was selected.
#[derive(Debug, Clone, Serialize, Deserialize, PartialEq, Eq)]
#[serde(deny_unknown_fields)]
pub struct PresentationClassificationBasis {
    pub rule_id: String,
    pub source_kind: PresentationElementKind,
    pub explicit_fields: Vec<String>,
}

impl PresentationClassificationBasis {
    pub fn validate(&self) -> Result<(), String> {
        if self.rule_id.trim().is_empty() || self.explicit_fields.is_empty() {
            return Err("Presentation basis requires a rule ID and explicit fields".into());
        }
        let mut fields = BTreeSet::new();
        for field in &self.explicit_fields {
            let normalized = field.trim().to_ascii_lowercase();
            if normalized.is_empty() || !fields.insert(normalized.clone()) {
                return Err("Presentation basis fields must be non-empty and unique".into());
            }
            let forbidden = [
                "label",
                "name",
                "path",
                "filename",
                "file_name",
                "colour",
                "color",
                "graph_position",
                "screen_position",
                "sequence_similarity",
            ];
            if forbidden.iter().any(|value| normalized == *value) {
                return Err(format!(
                    "Presentation classification cannot use heuristic field '{field}'"
                ));
            }
        }
        Ok(())
    }
}

/// Serializable, non-persisted explanation for one addressed element.
#[derive(Debug, Clone, Serialize, Deserialize, PartialEq, Eq)]
#[serde(deny_unknown_fields)]
pub struct PresentationDescriptor {
    pub schema: String,
    pub address: PresentationElementAddress,
    pub badge: PresentationBadge,
    pub establishes: String,
    pub must_not_imply: String,
    pub basis: PresentationClassificationBasis,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub native_status: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub native_evidence_class: Option<String>,
}

impl PresentationDescriptor {
    pub fn validate(&self) -> Result<(), String> {
        if self.schema != PRESENTATION_DESCRIPTOR_SCHEMA {
            return Err(format!(
                "Unsupported presentation descriptor schema '{}'",
                self.schema
            ));
        }
        self.address.validate()?;
        self.basis.validate()?;
        if self.address.kind != self.basis.source_kind {
            return Err("Presentation address and classification source kind disagree".into());
        }
        if self.establishes.trim().is_empty() || self.must_not_imply.trim().is_empty() {
            return Err("Presentation descriptor requires explicit scope and non-claim".into());
        }
        if self
            .native_status
            .as_deref()
            .is_some_and(|value| value.trim().is_empty())
            || self
                .native_evidence_class
                .as_deref()
                .is_some_and(|value| value.trim().is_empty())
        {
            return Err("Native status/evidence class cannot be blank".into());
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::molecular_navigation::{MOLECULAR_FOCUS_ADDRESS_SCHEMA, MolecularFocusElement};

    fn descriptor() -> PresentationDescriptor {
        PresentationDescriptor {
            schema: PRESENTATION_DESCRIPTOR_SCHEMA.into(),
            address: PresentationElementAddress::component(
                PresentationElementKind::SequencingConfirmationRead,
                "confirmation-1",
                "read-1",
            ),
            badge: PresentationBadge::Computed,
            establishes: "Stored alignment calculation.".into(),
            must_not_imply: "Experimental acquisition.".into(),
            basis: PresentationClassificationBasis {
                rule_id: "sequencing_confirmation.read_alignment.v1".into(),
                source_kind: PresentationElementKind::SequencingConfirmationRead,
                explicit_fields: vec![
                    "schema".into(),
                    "evidence_kind".into(),
                    "evidence_id".into(),
                    "best_alignment.schema".into(),
                ],
            },
            native_status: Some("usable".into()),
            native_evidence_class: None,
        }
    }

    #[test]
    fn descriptor_round_trips_strictly_and_lists_all_badges() {
        let value = descriptor();
        value.validate().unwrap();
        let json = serde_json::to_value(&value).unwrap();
        assert_eq!(
            serde_json::from_value::<PresentationDescriptor>(json.clone()).unwrap(),
            value
        );
        let mut unknown = json;
        unknown
            .as_object_mut()
            .unwrap()
            .insert("future".into(), true.into());
        assert!(serde_json::from_value::<PresentationDescriptor>(unknown).is_err());
        assert_eq!(
            [
                PresentationBadge::Record,
                PresentationBadge::Plan,
                PresentationBadge::Computed,
                PresentationBadge::Observation,
                PresentationBadge::Assessment,
                PresentationBadge::Decision,
                PresentationBadge::Export,
                PresentationBadge::Unknown,
            ]
            .map(PresentationBadge::label),
            [
                "Record",
                "Plan",
                "Computed",
                "Observation",
                "Assessment",
                "Decision",
                "Export",
                "Unknown"
            ]
        );
    }

    #[test]
    fn one_report_can_address_distinct_epistemic_components() {
        let read = PresentationElementAddress::component(
            PresentationElementKind::SequencingConfirmationRead,
            "report",
            "read",
        );
        let verdict = PresentationElementAddress::component(
            PresentationElementKind::SequencingConfirmationTargetAssessment,
            "report",
            "target",
        );
        assert_ne!(read, verdict);
        read.validate().unwrap();
        verdict.validate().unwrap();
    }

    #[test]
    fn molecular_focus_is_reused_not_reconstructed_from_display_data() {
        let focus = MolecularFocusAddress {
            schema: MOLECULAR_FOCUS_ADDRESS_SCHEMA.into(),
            handoff_id: "handoff".into(),
            graph_id: "graph".into(),
            binding_id: "binding".into(),
            element: MolecularFocusElement::WorkflowNode {
                node_id: "pcr".into(),
            },
        };
        let address = PresentationElementAddress::component(
            PresentationElementKind::MolecularWorkflowNode,
            "graph",
            "pcr",
        )
        .with_molecular_focus(focus.clone());
        address.validate().unwrap();
        assert_eq!(address.molecular_focus, Some(focus));
    }

    #[test]
    fn incomplete_focus_and_heuristic_bases_fail_closed() {
        let mut value = descriptor();
        value.basis.explicit_fields = vec!["label".into()];
        assert!(value.validate().is_err());
        value.basis.explicit_fields = vec!["sequence_similarity".into()];
        assert!(value.validate().is_err());
        value.basis.explicit_fields = vec!["schema".into()];
        value.address.molecular_focus = Some(MolecularFocusAddress::default());
        assert!(value.validate().is_err());
    }

    #[test]
    fn source_kind_and_address_kind_cannot_drift() {
        let mut value = descriptor();
        value.basis.source_kind = PresentationElementKind::SequencingTrace;
        assert!(value.validate().is_err());
        value.basis.source_kind = value.address.kind;
        value.address.component_id = Some(" ".into());
        assert!(value.validate().is_err());
    }
}
