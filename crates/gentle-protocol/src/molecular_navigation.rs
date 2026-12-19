//! Stable, portable links between one saved molecular workflow and its views.
//!
//! Navigation is deliberately identity-based. Labels, colours, sequence
//! equality, SVG coordinates and the most recently rendered preview are never
//! used to resolve a target.

use crate::molecular_workflow::MolecularOperationProductGraph;
use serde::{Deserialize, Serialize};
use std::collections::{BTreeMap, BTreeSet};

pub const MOLECULAR_NAVIGATION_MAP_SCHEMA: &str = "gentle.molecular_navigation_map.v1";
pub const MOLECULAR_FOCUS_ADDRESS_SCHEMA: &str = "gentle.molecular_focus_address.v1";

#[derive(
    Debug, Clone, Copy, Serialize, Deserialize, PartialEq, Eq, PartialOrd, Ord, Hash, Default,
)]
#[serde(rename_all = "snake_case")]
pub enum NavigationAvailability {
    #[default]
    Available,
    Unavailable,
    Stale,
    Ambiguous,
}

#[derive(Debug, Clone, Copy, Serialize, Deserialize, PartialEq, Eq, Default)]
#[serde(rename_all = "snake_case")]
pub enum ProjectNavigationKind {
    #[default]
    OwningHandoff,
    LineageOperation,
    SequenceRecord,
    MaterialRecord,
}

#[derive(Debug, Clone, Serialize, Deserialize, PartialEq, Eq, Default)]
#[serde(default)]
pub struct ProjectNavigationTarget {
    pub target_id: String,
    pub kind: ProjectNavigationKind,
    pub record_id: Option<String>,
    pub availability: NavigationAvailability,
    pub reason: Option<String>,
}

#[derive(
    Debug, Clone, Copy, Serialize, Deserialize, PartialEq, Eq, PartialOrd, Ord, Hash, Default,
)]
#[serde(rename_all = "snake_case")]
pub enum CartoonStrand {
    Top,
    Bottom,
    #[default]
    Both,
}

#[derive(
    Debug, Clone, Copy, Serialize, Deserialize, PartialEq, Eq, PartialOrd, Ord, Hash, Default,
)]
#[serde(rename_all = "snake_case")]
pub enum CartoonRelation {
    #[default]
    Schematic,
    BoundRegion,
    Similarity,
    Complementarity,
}

#[derive(Debug, Clone, Serialize, Deserialize, PartialEq, Eq, Default)]
#[serde(default)]
pub struct CartoonNavigationTarget {
    pub target_id: String,
    pub cartoon_id: String,
    pub event_id: String,
    pub molecule_id: Option<String>,
    pub feature_id: Option<String>,
    pub strand: Option<CartoonStrand>,
    pub start_0based: Option<usize>,
    pub end_0based_exclusive: Option<usize>,
    pub relation: CartoonRelation,
    pub availability: NavigationAvailability,
    pub reason: Option<String>,
}

#[derive(Debug, Clone, Serialize, Deserialize, PartialEq, Eq, Default)]
#[serde(default)]
pub struct MolecularNavigationBinding {
    pub binding_id: String,
    pub workflow_node_id: String,
    pub project_targets: Vec<ProjectNavigationTarget>,
    pub cartoon_targets: Vec<CartoonNavigationTarget>,
}

#[derive(Debug, Clone, Serialize, Deserialize, PartialEq, Eq, Default)]
#[serde(default)]
pub struct MolecularNavigationMap {
    pub schema: String,
    pub handoff_id: String,
    pub graph_id: String,
    pub bindings: Vec<MolecularNavigationBinding>,
}

/// A portable address for one semantic subject projected across molecular views.
///
/// The address is transient but serializable. It identifies a subject; it does
/// not assert that the referenced project record, rendered region or specialist
/// row still exists. Call [`resolve_focus_address`] with current runtime evidence
/// before offering an active navigation link.
#[derive(Debug, Clone, Serialize, Deserialize, PartialEq, Eq, PartialOrd, Ord, Hash)]
#[serde(deny_unknown_fields)]
pub struct MolecularFocusAddress {
    pub schema: String,
    pub handoff_id: String,
    pub graph_id: String,
    pub binding_id: String,
    pub element: MolecularFocusElement,
}

impl Default for MolecularFocusAddress {
    fn default() -> Self {
        Self {
            schema: MOLECULAR_FOCUS_ADDRESS_SCHEMA.into(),
            handoff_id: String::new(),
            graph_id: String::new(),
            binding_id: String::new(),
            element: MolecularFocusElement::default(),
        }
    }
}

#[derive(Debug, Clone, Serialize, Deserialize, PartialEq, Eq, PartialOrd, Ord, Hash, Default)]
#[serde(tag = "kind", rename_all = "snake_case", deny_unknown_fields)]
pub enum MolecularFocusElement {
    #[default]
    Unknown,
    WorkflowNode {
        node_id: String,
    },
    ProjectTarget {
        target_id: String,
    },
    CartoonTarget {
        target_id: String,
        #[serde(default, skip_serializing_if = "Option::is_none")]
        strand: Option<CartoonStrand>,
    },
    SpecialistRow {
        view: MolecularSpecialistView,
        row: MolecularSpecialistRow,
    },
}

#[derive(
    Debug, Clone, Copy, Serialize, Deserialize, PartialEq, Eq, PartialOrd, Ord, Hash, Default,
)]
#[serde(rename_all = "snake_case")]
pub enum MolecularSpecialistView {
    #[default]
    PcrDesigner,
}

#[derive(Debug, Clone, Serialize, Deserialize, PartialEq, Eq, PartialOrd, Ord, Hash)]
#[serde(tag = "kind", rename_all = "snake_case", deny_unknown_fields)]
pub enum MolecularSpecialistRow {
    PrimerPair {
        primer_report_id: String,
        pair_index: usize,
    },
}

impl Default for MolecularSpecialistRow {
    fn default() -> Self {
        Self::PrimerPair {
            primer_report_id: String::new(),
            pair_index: 0,
        }
    }
}

#[derive(Debug, Clone, Serialize, Deserialize, PartialEq, Eq)]
pub struct MolecularFocusResolution {
    pub availability: NavigationAvailability,
    pub reason: Option<String>,
    pub binding_id: String,
    pub workflow_node_id: String,
}

#[derive(Debug, Clone, Serialize, Deserialize, PartialEq, Eq)]
pub struct MolecularFocusTargetState {
    pub availability: NavigationAvailability,
    pub reason: Option<String>,
}

impl MolecularFocusTargetState {
    pub fn available() -> Self {
        Self {
            availability: NavigationAvailability::Available,
            reason: None,
        }
    }

    pub fn unavailable(availability: NavigationAvailability, reason: impl Into<String>) -> Self {
        assert_ne!(availability, NavigationAvailability::Available);
        Self {
            availability,
            reason: Some(reason.into()),
        }
    }
}

impl MolecularFocusResolution {
    fn available(binding: &MolecularNavigationBinding) -> Self {
        Self {
            availability: NavigationAvailability::Available,
            reason: None,
            binding_id: binding.binding_id.clone(),
            workflow_node_id: binding.workflow_node_id.clone(),
        }
    }

    fn unavailable(
        availability: NavigationAvailability,
        reason: impl Into<String>,
        binding: Option<&MolecularNavigationBinding>,
    ) -> Self {
        debug_assert_ne!(availability, NavigationAvailability::Available);
        Self {
            availability,
            reason: Some(reason.into()),
            binding_id: binding.map_or_else(String::new, |value| value.binding_id.clone()),
            workflow_node_id: binding
                .map_or_else(String::new, |value| value.workflow_node_id.clone()),
        }
    }
}

/// Runtime evidence required to activate targets outside the portable graph.
///
/// Implementations must resolve exact stored identities. Sequence equality,
/// labels, colours, paths, screen geometry and the most recent preview are not
/// valid substitutes.
pub trait MolecularFocusRuntime {
    fn resolve_project_target(
        &self,
        _address: &MolecularFocusAddress,
        _target: &ProjectNavigationTarget,
    ) -> MolecularFocusTargetState {
        MolecularFocusTargetState::unavailable(
            NavigationAvailability::Unavailable,
            "Project target was not resolved against current project state.",
        )
    }

    fn resolve_cartoon_target(
        &self,
        _address: &MolecularFocusAddress,
        _target: &CartoonNavigationTarget,
    ) -> MolecularFocusTargetState {
        MolecularFocusTargetState::unavailable(
            NavigationAvailability::Unavailable,
            "Cartoon target was not resolved against current rendered regions.",
        )
    }

    fn resolve_specialist_row(
        &self,
        _address: &MolecularFocusAddress,
        _view: MolecularSpecialistView,
        _row: &MolecularSpecialistRow,
    ) -> MolecularFocusTargetState {
        MolecularFocusTargetState::unavailable(
            NavigationAvailability::Unavailable,
            "Specialist row was not resolved against its stored report.",
        )
    }
}

#[derive(Debug, Clone, Copy, Default)]
pub struct NoMolecularFocusRuntime;

impl MolecularFocusRuntime for NoMolecularFocusRuntime {}

impl MolecularNavigationMap {
    pub fn validate(&self, graph: &MolecularOperationProductGraph) -> Result<(), String> {
        if self.schema != MOLECULAR_NAVIGATION_MAP_SCHEMA {
            return Err(format!(
                "Unsupported molecular navigation schema '{}'",
                self.schema
            ));
        }
        graph.validate()?;
        if self.handoff_id.trim().is_empty() || self.graph_id.trim().is_empty() {
            return Err("Navigation map requires non-empty handoff_id and graph_id".into());
        }
        if self.graph_id != graph.graph_id {
            return Err(format!(
                "Navigation graph_id '{}' does not match workflow graph '{}'",
                self.graph_id, graph.graph_id
            ));
        }
        let graph_nodes = graph
            .nodes
            .iter()
            .map(|node| node.id.as_str())
            .collect::<BTreeSet<_>>();
        let mut binding_ids = BTreeSet::new();
        let mut workflow_nodes = BTreeSet::new();
        for binding in &self.bindings {
            if binding.binding_id.trim().is_empty() || binding.workflow_node_id.trim().is_empty() {
                return Err(
                    "Navigation bindings require non-empty binding and workflow node IDs".into(),
                );
            }
            if !binding_ids.insert(binding.binding_id.as_str()) {
                return Err(format!(
                    "Duplicate navigation binding_id '{}'",
                    binding.binding_id
                ));
            }
            if !workflow_nodes.insert(binding.workflow_node_id.as_str()) {
                return Err(format!(
                    "Workflow node '{}' has more than one navigation binding",
                    binding.workflow_node_id
                ));
            }
            if !graph_nodes.contains(binding.workflow_node_id.as_str()) {
                return Err(format!(
                    "Navigation references unknown workflow node '{}'",
                    binding.workflow_node_id
                ));
            }
            let mut project_target_ids = BTreeSet::new();
            for target in &binding.project_targets {
                validate_project_target(target)?;
                if !project_target_ids.insert(target.target_id.as_str()) {
                    return Err(format!(
                        "Binding '{}' repeats project target_id '{}'",
                        binding.binding_id, target.target_id
                    ));
                }
            }
            let mut cartoon_target_ids = BTreeSet::new();
            for target in &binding.cartoon_targets {
                validate_cartoon_target(target)?;
                if !cartoon_target_ids.insert(target.target_id.as_str()) {
                    return Err(format!(
                        "Binding '{}' repeats cartoon target_id '{}'",
                        binding.binding_id, target.target_id
                    ));
                }
            }
        }
        Ok(())
    }

    pub fn binding_for_workflow_node(&self, node_id: &str) -> Option<&MolecularNavigationBinding> {
        self.bindings
            .iter()
            .find(|binding| binding.workflow_node_id == node_id)
    }

    pub fn bindings_for_project_target(&self, target_id: &str) -> Vec<&MolecularNavigationBinding> {
        self.bindings
            .iter()
            .filter(|binding| {
                binding
                    .project_targets
                    .iter()
                    .any(|target| target.target_id == target_id)
            })
            .collect()
    }

    pub fn bindings_for_cartoon_target(&self, target_id: &str) -> Vec<&MolecularNavigationBinding> {
        self.bindings
            .iter()
            .filter(|binding| {
                binding
                    .cartoon_targets
                    .iter()
                    .any(|target| target.target_id == target_id)
            })
            .collect()
    }

    pub fn workflow_bindings(&self) -> BTreeMap<&str, &MolecularNavigationBinding> {
        self.bindings
            .iter()
            .map(|binding| (binding.workflow_node_id.as_str(), binding))
            .collect()
    }
}

/// Resolve one focus address against the validated map and current view state.
///
/// Stored target availability is an upper bound. Targets declared unavailable,
/// stale or ambiguous retain that state. Targets declared (or legacy-defaulted)
/// available become active only when the runtime resolver confirms the exact
/// current target.
pub fn resolve_focus_address(
    map: &MolecularNavigationMap,
    graph: &MolecularOperationProductGraph,
    address: &MolecularFocusAddress,
    runtime: &impl MolecularFocusRuntime,
) -> Result<MolecularFocusResolution, String> {
    map.validate(graph)?;
    validate_focus_address(address)?;
    if address.handoff_id != map.handoff_id || address.graph_id != map.graph_id {
        return Ok(MolecularFocusResolution::unavailable(
            NavigationAvailability::Unavailable,
            "Focus address belongs to a different handoff or workflow graph.",
            None,
        ));
    }
    let Some(binding) = map
        .bindings
        .iter()
        .find(|binding| binding.binding_id == address.binding_id)
    else {
        return Ok(MolecularFocusResolution::unavailable(
            NavigationAvailability::Unavailable,
            "Focus address references an unknown navigation binding.",
            None,
        ));
    };

    let runtime_result = match &address.element {
        MolecularFocusElement::Unknown => {
            return Ok(MolecularFocusResolution::unavailable(
                NavigationAvailability::Unavailable,
                "Unknown focus elements cannot be navigated.",
                Some(binding),
            ));
        }
        MolecularFocusElement::WorkflowNode { node_id } => {
            return Ok(if node_id == &binding.workflow_node_id {
                MolecularFocusResolution::available(binding)
            } else {
                MolecularFocusResolution::unavailable(
                    NavigationAvailability::Unavailable,
                    "Workflow node does not belong to the addressed navigation binding.",
                    Some(binding),
                )
            });
        }
        MolecularFocusElement::ProjectTarget { target_id } => {
            let Some(target) = binding
                .project_targets
                .iter()
                .find(|target| target.target_id == *target_id)
            else {
                return Ok(MolecularFocusResolution::unavailable(
                    NavigationAvailability::Unavailable,
                    "Project target does not belong to the addressed navigation binding.",
                    Some(binding),
                ));
            };
            if target.availability != NavigationAvailability::Available {
                return Ok(MolecularFocusResolution::unavailable(
                    target.availability,
                    target
                        .reason
                        .as_deref()
                        .unwrap_or("Stored project target is not available."),
                    Some(binding),
                ));
            }
            runtime.resolve_project_target(address, target)
        }
        MolecularFocusElement::CartoonTarget { target_id, strand } => {
            let Some(target) = binding
                .cartoon_targets
                .iter()
                .find(|target| target.target_id == *target_id)
            else {
                return Ok(MolecularFocusResolution::unavailable(
                    NavigationAvailability::Unavailable,
                    "Cartoon target does not belong to the addressed navigation binding.",
                    Some(binding),
                ));
            };
            if strand.is_some() && strand != &target.strand {
                return Ok(MolecularFocusResolution::unavailable(
                    NavigationAvailability::Stale,
                    "Cartoon strand no longer matches the stored target.",
                    Some(binding),
                ));
            } else if target.availability != NavigationAvailability::Available {
                return Ok(MolecularFocusResolution::unavailable(
                    target.availability,
                    target
                        .reason
                        .as_deref()
                        .unwrap_or("Stored cartoon target is not available."),
                    Some(binding),
                ));
            }
            runtime.resolve_cartoon_target(address, target)
        }
        MolecularFocusElement::SpecialistRow { view, row } => {
            runtime.resolve_specialist_row(address, *view, row)
        }
    };
    Ok(bind_runtime_state(runtime_result, binding))
}

fn bind_runtime_state(
    state: MolecularFocusTargetState,
    binding: &MolecularNavigationBinding,
) -> MolecularFocusResolution {
    MolecularFocusResolution {
        availability: state.availability,
        reason: if state.availability == NavigationAvailability::Available {
            None
        } else {
            state
                .reason
                .filter(|reason| !reason.is_empty())
                .or_else(|| Some("Current target resolution failed closed.".into()))
        },
        binding_id: binding.binding_id.clone(),
        workflow_node_id: binding.workflow_node_id.clone(),
    }
}

fn validate_focus_address(address: &MolecularFocusAddress) -> Result<(), String> {
    if address.schema != MOLECULAR_FOCUS_ADDRESS_SCHEMA {
        return Err(format!(
            "Unsupported molecular focus address schema '{}'",
            address.schema
        ));
    }
    if address.handoff_id.trim().is_empty()
        || address.graph_id.trim().is_empty()
        || address.binding_id.trim().is_empty()
    {
        return Err("Molecular focus addresses require handoff_id, graph_id and binding_id".into());
    }
    let require_id = |value: &str, label: &str| {
        if value.trim().is_empty() {
            Err(format!("Molecular focus {label} must be non-empty"))
        } else {
            Ok(())
        }
    };
    match &address.element {
        MolecularFocusElement::Unknown => Ok(()),
        MolecularFocusElement::WorkflowNode { node_id } => require_id(node_id, "node_id"),
        MolecularFocusElement::ProjectTarget { target_id }
        | MolecularFocusElement::CartoonTarget { target_id, .. } => {
            require_id(target_id, "target_id")
        }
        MolecularFocusElement::SpecialistRow {
            row:
                MolecularSpecialistRow::PrimerPair {
                    primer_report_id, ..
                },
            ..
        } => require_id(primer_report_id, "primer_report_id"),
    }
}

fn validate_project_target(target: &ProjectNavigationTarget) -> Result<(), String> {
    if target.target_id.trim().is_empty() {
        return Err("Project navigation target_id must be non-empty".into());
    }
    match target.availability {
        NavigationAvailability::Available => {
            if target
                .record_id
                .as_deref()
                .is_none_or(|value| value.trim().is_empty())
            {
                return Err(format!(
                    "Available project target '{}' requires record_id",
                    target.target_id
                ));
            }
        }
        _ => {
            if target
                .reason
                .as_deref()
                .is_none_or(|value| value.trim().is_empty())
            {
                return Err(format!(
                    "Unavailable project target '{}' requires a reason",
                    target.target_id
                ));
            }
        }
    }
    Ok(())
}

fn validate_cartoon_target(target: &CartoonNavigationTarget) -> Result<(), String> {
    if target.target_id.trim().is_empty()
        || target.cartoon_id.trim().is_empty()
        || target.event_id.trim().is_empty()
    {
        return Err("Cartoon navigation targets require target_id, cartoon_id and event_id".into());
    }
    if target.feature_id.is_some() && target.molecule_id.is_none() {
        return Err(format!(
            "Cartoon feature target '{}' requires molecule_id",
            target.target_id
        ));
    }
    if target.strand.is_some() && target.feature_id.is_none() {
        return Err(format!(
            "Cartoon strand target '{}' requires feature_id",
            target.target_id
        ));
    }
    match (target.start_0based, target.end_0based_exclusive) {
        (None, None) => {}
        (Some(start), Some(end)) if start < end && target.feature_id.is_some() => {}
        _ => {
            return Err(format!(
                "Cartoon target '{}' has invalid or incomplete feature range",
                target.target_id
            ));
        }
    }
    if target.availability != NavigationAvailability::Available
        && target
            .reason
            .as_deref()
            .is_none_or(|value| value.trim().is_empty())
    {
        return Err(format!(
            "Unavailable cartoon target '{}' requires a reason",
            target.target_id
        ));
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::molecular_workflow::{
        MOLECULAR_OPERATION_PRODUCT_GRAPH_SCHEMA, MolecularGraphClaimStatus,
        MolecularGraphNodeKind, MolecularOperationProductNode,
    };

    fn graph() -> MolecularOperationProductGraph {
        MolecularOperationProductGraph {
            schema: MOLECULAR_OPERATION_PRODUCT_GRAPH_SCHEMA.into(),
            graph_id: "handoff.graph".into(),
            title: "Graph".into(),
            nodes: vec![MolecularOperationProductNode {
                id: "operation.pcr".into(),
                kind: MolecularGraphNodeKind::Operation,
                label: "PCR".into(),
                claim_status: MolecularGraphClaimStatus::PlannedOperation,
                ..Default::default()
            }],
            ..Default::default()
        }
    }

    fn navigation_map() -> MolecularNavigationMap {
        MolecularNavigationMap {
            schema: MOLECULAR_NAVIGATION_MAP_SCHEMA.into(),
            handoff_id: "handoff".into(),
            graph_id: "handoff.graph".into(),
            bindings: vec![MolecularNavigationBinding {
                binding_id: "handoff:operation.pcr".into(),
                workflow_node_id: "operation.pcr".into(),
                project_targets: vec![ProjectNavigationTarget {
                    target_id: "handoff:owner".into(),
                    record_id: Some("handoff".into()),
                    ..Default::default()
                }],
                cartoon_targets: vec![CartoonNavigationTarget {
                    target_id: "handoff:pcr:forward:top".into(),
                    cartoon_id: "pcr_assay_pair_with_tail".into(),
                    event_id: "anneal".into(),
                    molecule_id: Some("template".into()),
                    feature_id: Some("forward_primer".into()),
                    strand: Some(CartoonStrand::Top),
                    ..Default::default()
                }],
            }],
        }
    }

    fn focus(element: MolecularFocusElement) -> MolecularFocusAddress {
        MolecularFocusAddress {
            handoff_id: "handoff".into(),
            graph_id: "handoff.graph".into(),
            binding_id: "handoff:operation.pcr".into(),
            element,
            ..Default::default()
        }
    }

    #[derive(Default)]
    struct RuntimeTargets {
        project: bool,
        cartoon: bool,
        primer_report_id: Option<String>,
        pair_index: Option<usize>,
    }

    fn runtime_result(
        availability: NavigationAvailability,
        reason: Option<&str>,
    ) -> MolecularFocusTargetState {
        MolecularFocusTargetState {
            availability,
            reason: reason.map(str::to_string),
        }
    }

    impl MolecularFocusRuntime for RuntimeTargets {
        fn resolve_project_target(
            &self,
            _address: &MolecularFocusAddress,
            _target: &ProjectNavigationTarget,
        ) -> MolecularFocusTargetState {
            if self.project {
                runtime_result(NavigationAvailability::Available, None)
            } else {
                runtime_result(
                    NavigationAvailability::Unavailable,
                    Some("Project record is missing."),
                )
            }
        }

        fn resolve_cartoon_target(
            &self,
            _address: &MolecularFocusAddress,
            _target: &CartoonNavigationTarget,
        ) -> MolecularFocusTargetState {
            if self.cartoon {
                runtime_result(NavigationAvailability::Available, None)
            } else {
                runtime_result(
                    NavigationAvailability::Unavailable,
                    Some("Rendered region is missing."),
                )
            }
        }

        fn resolve_specialist_row(
            &self,
            _address: &MolecularFocusAddress,
            _view: MolecularSpecialistView,
            row: &MolecularSpecialistRow,
        ) -> MolecularFocusTargetState {
            let MolecularSpecialistRow::PrimerPair {
                primer_report_id,
                pair_index,
            } = row;
            match (&self.primer_report_id, self.pair_index) {
                (Some(current_report), Some(current_index))
                    if current_report == primer_report_id && current_index == *pair_index =>
                {
                    runtime_result(NavigationAvailability::Available, None)
                }
                (Some(current_report), _) if current_report == primer_report_id => runtime_result(
                    NavigationAvailability::Stale,
                    Some("Stored primer-pair row changed or was removed."),
                ),
                _ => runtime_result(
                    NavigationAvailability::Unavailable,
                    Some("Stored primer report is missing."),
                ),
            }
        }
    }

    #[test]
    fn resolves_the_same_binding_in_both_directions() {
        let map = navigation_map();
        map.validate(&graph()).unwrap();
        assert_eq!(
            map.binding_for_workflow_node("operation.pcr")
                .unwrap()
                .binding_id,
            "handoff:operation.pcr"
        );
        assert_eq!(
            map.bindings_for_project_target("handoff:owner")[0].workflow_node_id,
            "operation.pcr"
        );
        assert_eq!(
            map.bindings_for_cartoon_target("handoff:pcr:forward:top")[0].workflow_node_id,
            "operation.pcr"
        );
    }

    #[test]
    fn focus_address_round_trips_without_losing_scope_or_strand() {
        let address = focus(MolecularFocusElement::CartoonTarget {
            target_id: "handoff:pcr:forward:top".into(),
            strand: Some(CartoonStrand::Top),
        });
        let json = serde_json::to_string(&address).unwrap();
        let decoded: MolecularFocusAddress = serde_json::from_str(&json).unwrap();
        assert_eq!(decoded, address);
        let mut unknown = serde_json::to_value(&address).unwrap();
        unknown["screen_x"] = serde_json::json!(42);
        assert!(serde_json::from_value::<MolecularFocusAddress>(unknown).is_err());
        let mut missing_schema = serde_json::to_value(&address).unwrap();
        missing_schema.as_object_mut().unwrap().remove("schema");
        assert!(serde_json::from_value::<MolecularFocusAddress>(missing_schema).is_err());
        let resolved = resolve_focus_address(
            &navigation_map(),
            &graph(),
            &decoded,
            &RuntimeTargets {
                cartoon: true,
                ..Default::default()
            },
        )
        .unwrap();
        assert_eq!(resolved.availability, NavigationAvailability::Available);
        assert_eq!(resolved.binding_id, "handoff:operation.pcr");
        assert_eq!(resolved.workflow_node_id, "operation.pcr");
    }

    #[test]
    fn focus_address_never_mixes_handoffs_with_the_same_local_node_names() {
        let mut address = focus(MolecularFocusElement::WorkflowNode {
            node_id: "operation.pcr".into(),
        });
        address.handoff_id = "other-handoff".into();
        let resolved = resolve_focus_address(
            &navigation_map(),
            &graph(),
            &address,
            &NoMolecularFocusRuntime,
        )
        .unwrap();
        assert_eq!(resolved.availability, NavigationAvailability::Unavailable);
        assert!(resolved.binding_id.is_empty());
    }

    #[test]
    fn legacy_available_target_still_requires_current_runtime_evidence() {
        let mut json = serde_json::to_value(navigation_map()).unwrap();
        json["bindings"][0]["project_targets"][0]
            .as_object_mut()
            .unwrap()
            .remove("availability");
        let legacy: MolecularNavigationMap = serde_json::from_value(json).unwrap();
        assert_eq!(
            legacy.bindings[0].project_targets[0].availability,
            NavigationAvailability::Available
        );
        let address = focus(MolecularFocusElement::ProjectTarget {
            target_id: "handoff:owner".into(),
        });
        let unresolved =
            resolve_focus_address(&legacy, &graph(), &address, &NoMolecularFocusRuntime).unwrap();
        assert_eq!(unresolved.availability, NavigationAvailability::Unavailable);
        let resolved = resolve_focus_address(
            &legacy,
            &graph(),
            &address,
            &RuntimeTargets {
                project: true,
                ..Default::default()
            },
        )
        .unwrap();
        assert_eq!(resolved.availability, NavigationAvailability::Available);
    }

    #[test]
    fn stored_unavailability_is_an_upper_bound_on_runtime_resolution() {
        let mut map = navigation_map();
        let target = &mut map.bindings[0].cartoon_targets[0];
        target.availability = NavigationAvailability::Stale;
        target.reason = Some("Legacy map lacks a current cartoon instance.".into());
        let target_id = target.target_id.clone();
        let strand = target.strand;
        let resolved = resolve_focus_address(
            &map,
            &graph(),
            &focus(MolecularFocusElement::CartoonTarget { target_id, strand }),
            &RuntimeTargets {
                cartoon: true,
                ..Default::default()
            },
        )
        .unwrap();
        assert_eq!(resolved.availability, NavigationAvailability::Stale);
        assert_eq!(
            resolved.reason.as_deref(),
            Some("Legacy map lacks a current cartoon instance.")
        );
    }

    #[test]
    fn specialist_pair_is_exact_and_changed_or_deleted_rows_fail_closed() {
        let address = focus(MolecularFocusElement::SpecialistRow {
            view: MolecularSpecialistView::PcrDesigner,
            row: MolecularSpecialistRow::PrimerPair {
                primer_report_id: "primer-report".into(),
                pair_index: 2,
            },
        });
        let current = RuntimeTargets {
            primer_report_id: Some("primer-report".into()),
            pair_index: Some(2),
            ..Default::default()
        };
        assert_eq!(
            resolve_focus_address(&navigation_map(), &graph(), &address, &current)
                .unwrap()
                .availability,
            NavigationAvailability::Available
        );
        let changed = RuntimeTargets {
            primer_report_id: Some("primer-report".into()),
            pair_index: Some(1),
            ..Default::default()
        };
        assert_eq!(
            resolve_focus_address(&navigation_map(), &graph(), &address, &changed)
                .unwrap()
                .availability,
            NavigationAvailability::Stale
        );
        assert_eq!(
            resolve_focus_address(
                &navigation_map(),
                &graph(),
                &address,
                &RuntimeTargets::default()
            )
            .unwrap()
            .availability,
            NavigationAvailability::Unavailable
        );
    }

    #[test]
    fn cartoon_strand_mismatch_is_stale_even_when_region_exists() {
        let address = focus(MolecularFocusElement::CartoonTarget {
            target_id: "handoff:pcr:forward:top".into(),
            strand: Some(CartoonStrand::Bottom),
        });
        let resolved = resolve_focus_address(
            &navigation_map(),
            &graph(),
            &address,
            &RuntimeTargets {
                cartoon: true,
                ..Default::default()
            },
        )
        .unwrap();
        assert_eq!(resolved.availability, NavigationAvailability::Stale);
    }

    #[test]
    fn runtime_ambiguity_is_preserved_instead_of_choosing_a_target() {
        struct Ambiguous;
        impl MolecularFocusRuntime for Ambiguous {
            fn resolve_cartoon_target(
                &self,
                _address: &MolecularFocusAddress,
                _target: &CartoonNavigationTarget,
            ) -> MolecularFocusTargetState {
                MolecularFocusTargetState::unavailable(
                    NavigationAvailability::Ambiguous,
                    "Two rendered regions carry the exact declared target.",
                )
            }
        }
        let address = focus(MolecularFocusElement::CartoonTarget {
            target_id: "handoff:pcr:forward:top".into(),
            strand: Some(CartoonStrand::Top),
        });
        let resolved =
            resolve_focus_address(&navigation_map(), &graph(), &address, &Ambiguous).unwrap();
        assert_eq!(resolved.availability, NavigationAvailability::Ambiguous);
        assert!(resolved.reason.unwrap().contains("Two rendered regions"));
    }

    #[test]
    fn rejects_screen_or_label_free_but_unknown_graph_identity() {
        let mut map = MolecularNavigationMap {
            schema: MOLECULAR_NAVIGATION_MAP_SCHEMA.into(),
            handoff_id: "handoff".into(),
            graph_id: "handoff.graph".into(),
            bindings: vec![MolecularNavigationBinding {
                binding_id: "binding".into(),
                workflow_node_id: "same_local_name_other_handoff".into(),
                ..Default::default()
            }],
        };
        assert!(
            map.validate(&graph())
                .unwrap_err()
                .contains("unknown workflow node")
        );
        map.graph_id = "other.graph".into();
        assert!(
            map.validate(&graph())
                .unwrap_err()
                .contains("does not match")
        );
    }
}
