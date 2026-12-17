//! Stable, portable links between one saved molecular workflow and its views.
//!
//! Navigation is deliberately identity-based. Labels, colours, sequence
//! equality, SVG coordinates and the most recently rendered preview are never
//! used to resolve a target.

use crate::molecular_workflow::MolecularOperationProductGraph;
use serde::{Deserialize, Serialize};
use std::collections::{BTreeMap, BTreeSet};

pub const MOLECULAR_NAVIGATION_MAP_SCHEMA: &str = "gentle.molecular_navigation_map.v1";

#[derive(Debug, Clone, Copy, Serialize, Deserialize, PartialEq, Eq, Default)]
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

#[derive(Debug, Clone, Copy, Serialize, Deserialize, PartialEq, Eq, Default)]
#[serde(rename_all = "snake_case")]
pub enum CartoonStrand {
    Top,
    Bottom,
    #[default]
    Both,
}

#[derive(Debug, Clone, Copy, Serialize, Deserialize, PartialEq, Eq, Default)]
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

    #[test]
    fn resolves_the_same_binding_in_both_directions() {
        let map = MolecularNavigationMap {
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
                    target_id: "handoff:pcr:product".into(),
                    cartoon_id: "pcr_assay_pair_with_tail".into(),
                    event_id: "product".into(),
                    ..Default::default()
                }],
            }],
        };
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
            map.bindings_for_cartoon_target("handoff:pcr:product")[0].workflow_node_id,
            "operation.pcr"
        );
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
