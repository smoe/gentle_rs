//! Portable operation/product DAG records for molecular sequence workflows.
//!
//! These records describe dataflow and claim scope. They do not schedule work,
//! imply physical material, or turn planned mechanism steps into observations.

use serde::{Deserialize, Serialize};
use serde_json::Value;
use std::collections::{BTreeMap, BTreeSet};

pub const MOLECULAR_OPERATION_PRODUCT_GRAPH_SCHEMA: &str =
    "gentle.molecular_operation_product_graph.v1";

#[derive(Debug, Clone, Copy, Serialize, Deserialize, PartialEq, Eq, Default)]
#[serde(rename_all = "snake_case")]
pub enum MolecularGraphNodeKind {
    #[default]
    Product,
    Operation,
}

#[derive(Debug, Clone, Copy, Serialize, Deserialize, PartialEq, Eq, Default)]
#[serde(rename_all = "snake_case")]
pub enum MolecularGraphClaimStatus {
    #[default]
    ProjectRecord,
    IdealisedComputedState,
    PlannedOperation,
    ExecutedOperation,
    PlannedMechanismStep,
    ExperimentalObservation,
}

impl MolecularGraphClaimStatus {
    pub fn label(self) -> &'static str {
        match self {
            Self::ProjectRecord => "project record",
            Self::IdealisedComputedState => "idealised computed state",
            Self::PlannedOperation => "planned operation",
            Self::ExecutedOperation => "executed operation",
            Self::PlannedMechanismStep => "planned mechanism step",
            Self::ExperimentalObservation => "experimental observation",
        }
    }
}

#[derive(Debug, Clone, Copy, Serialize, Deserialize, PartialEq, Eq, Default)]
#[serde(rename_all = "snake_case")]
pub enum MolecularProductBindingStatus {
    DirectProjectRecord,
    SequenceEquivalentPreview,
    #[default]
    PlannedPlaceholder,
}

impl MolecularProductBindingStatus {
    pub fn label(self) -> &'static str {
        match self {
            Self::DirectProjectRecord => "direct project record",
            Self::SequenceEquivalentPreview => "sequence-equivalent preview",
            Self::PlannedPlaceholder => "planned placeholder",
        }
    }
}

#[derive(Debug, Clone, Serialize, Deserialize, PartialEq, Eq, Default)]
#[serde(default)]
pub struct MolecularProductDescriptor {
    pub record_id: Option<String>,
    pub binding_status: MolecularProductBindingStatus,
    pub topology: Option<String>,
    pub length_bp: Option<usize>,
    pub left_end: Option<String>,
    pub right_end: Option<String>,
    pub coordinate_summary: Option<String>,
}

#[derive(Debug, Clone, Serialize, Deserialize, PartialEq, Default)]
#[serde(default)]
pub struct MolecularOperationProductNode {
    pub id: String,
    pub kind: MolecularGraphNodeKind,
    pub label: String,
    pub claim_status: MolecularGraphClaimStatus,
    pub description: String,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub operation_payload: Option<Value>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub product: Option<MolecularProductDescriptor>,
}

#[derive(Debug, Clone, Serialize, Deserialize, PartialEq, Eq, Default)]
#[serde(default)]
pub struct MolecularOperationProductEdge {
    pub from: String,
    pub to: String,
    pub label: String,
}

#[derive(Debug, Clone, Serialize, Deserialize, PartialEq, Default)]
#[serde(default)]
pub struct MolecularOperationProductGraph {
    pub schema: String,
    pub graph_id: String,
    pub recipe_id: Option<String>,
    pub title: String,
    pub summary: String,
    pub nodes: Vec<MolecularOperationProductNode>,
    pub edges: Vec<MolecularOperationProductEdge>,
    pub non_claims: Vec<String>,
}

impl MolecularOperationProductGraph {
    pub fn validate(&self) -> Result<(), String> {
        if self.schema != MOLECULAR_OPERATION_PRODUCT_GRAPH_SCHEMA {
            return Err(format!(
                "Unsupported molecular graph schema '{}'",
                self.schema
            ));
        }
        if self.graph_id.trim().is_empty() || self.title.trim().is_empty() {
            return Err("Molecular graph requires non-empty graph_id and title".to_string());
        }
        if self.nodes.is_empty() {
            return Err("Molecular graph requires at least one node".to_string());
        }

        let mut by_id = BTreeMap::new();
        for node in &self.nodes {
            if node.id.trim().is_empty() || node.label.trim().is_empty() {
                return Err("Molecular graph nodes require non-empty id and label".to_string());
            }
            if by_id.insert(node.id.as_str(), node).is_some() {
                return Err(format!("Duplicate molecular graph node id '{}'", node.id));
            }
            match node.kind {
                MolecularGraphNodeKind::Operation => {
                    if node.product.is_some() {
                        return Err(format!(
                            "Operation node '{}' cannot carry a product descriptor",
                            node.id
                        ));
                    }
                    if !matches!(
                        node.claim_status,
                        MolecularGraphClaimStatus::PlannedOperation
                            | MolecularGraphClaimStatus::ExecutedOperation
                            | MolecularGraphClaimStatus::PlannedMechanismStep
                    ) {
                        return Err(format!(
                            "Operation node '{}' has incompatible claim status",
                            node.id
                        ));
                    }
                }
                MolecularGraphNodeKind::Product => {
                    if node.operation_payload.is_some() || node.product.is_none() {
                        return Err(format!(
                            "Product node '{}' requires product geometry and no operation payload",
                            node.id
                        ));
                    }
                    if matches!(
                        node.claim_status,
                        MolecularGraphClaimStatus::PlannedOperation
                            | MolecularGraphClaimStatus::ExecutedOperation
                            | MolecularGraphClaimStatus::PlannedMechanismStep
                    ) {
                        return Err(format!(
                            "Product node '{}' has incompatible claim status",
                            node.id
                        ));
                    }
                    let product = node.product.as_ref().expect("checked product descriptor");
                    let binding_matches_claim = matches!(
                        (node.claim_status, product.binding_status),
                        (
                            MolecularGraphClaimStatus::ProjectRecord
                                | MolecularGraphClaimStatus::ExperimentalObservation,
                            MolecularProductBindingStatus::DirectProjectRecord
                        ) | (
                            MolecularGraphClaimStatus::IdealisedComputedState,
                            MolecularProductBindingStatus::SequenceEquivalentPreview
                                | MolecularProductBindingStatus::PlannedPlaceholder
                        )
                    );
                    if !binding_matches_claim {
                        return Err(format!(
                            "Product node '{}' has incompatible claim and binding status",
                            node.id
                        ));
                    }
                    match product.binding_status {
                        MolecularProductBindingStatus::DirectProjectRecord
                        | MolecularProductBindingStatus::SequenceEquivalentPreview => {
                            if product
                                .record_id
                                .as_deref()
                                .is_none_or(|record_id| record_id.trim().is_empty())
                            {
                                return Err(format!(
                                    "Bound product node '{}' requires a record_id",
                                    node.id
                                ));
                            }
                        }
                        MolecularProductBindingStatus::PlannedPlaceholder => {
                            if product.record_id.is_some() {
                                return Err(format!(
                                    "Planned placeholder node '{}' cannot bind a record_id",
                                    node.id
                                ));
                            }
                        }
                    }
                }
            }
        }

        let mut outgoing: BTreeMap<&str, Vec<&str>> = BTreeMap::new();
        let mut indegree: BTreeMap<&str, usize> = by_id.keys().map(|id| (*id, 0usize)).collect();
        let mut edge_ids = BTreeSet::new();
        for edge in &self.edges {
            let from = by_id
                .get(edge.from.as_str())
                .ok_or_else(|| format!("Graph edge references unknown source '{}'", edge.from))?;
            let to = by_id
                .get(edge.to.as_str())
                .ok_or_else(|| format!("Graph edge references unknown target '{}'", edge.to))?;
            if from.kind == to.kind {
                return Err(format!(
                    "Graph edge '{} -> {}' must connect an operation and a product",
                    edge.from, edge.to
                ));
            }
            if !edge_ids.insert((edge.from.as_str(), edge.to.as_str(), edge.label.as_str())) {
                return Err(format!(
                    "Duplicate graph edge '{} -> {}'",
                    edge.from, edge.to
                ));
            }
            outgoing
                .entry(edge.from.as_str())
                .or_default()
                .push(edge.to.as_str());
            *indegree.get_mut(edge.to.as_str()).expect("known target") += 1;
        }

        let mut ready: BTreeSet<&str> = indegree
            .iter()
            .filter_map(|(id, count)| (*count == 0).then_some(*id))
            .collect();
        let mut visited = 0usize;
        while let Some(id) = ready.pop_first() {
            visited += 1;
            for target in outgoing.get(id).into_iter().flatten() {
                let count = indegree.get_mut(target).expect("known target");
                *count -= 1;
                if *count == 0 {
                    ready.insert(target);
                }
            }
        }
        if visited != self.nodes.len() {
            return Err("Molecular operation/product graph must be acyclic".to_string());
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn product(id: &str) -> MolecularOperationProductNode {
        MolecularOperationProductNode {
            id: id.into(),
            label: id.into(),
            claim_status: MolecularGraphClaimStatus::IdealisedComputedState,
            product: Some(MolecularProductDescriptor::default()),
            ..Default::default()
        }
    }

    fn operation(id: &str) -> MolecularOperationProductNode {
        MolecularOperationProductNode {
            id: id.into(),
            kind: MolecularGraphNodeKind::Operation,
            label: id.into(),
            claim_status: MolecularGraphClaimStatus::PlannedOperation,
            ..Default::default()
        }
    }

    #[test]
    fn validates_parallel_then_joined_operation_product_dag() {
        let graph = MolecularOperationProductGraph {
            schema: MOLECULAR_OPERATION_PRODUCT_GRAPH_SCHEMA.into(),
            graph_id: "parallel_join".into(),
            title: "Parallel then joined".into(),
            nodes: vec![
                product("insert"),
                product("vector"),
                operation("digest_insert"),
                operation("digest_vector"),
                product("insert_fragment"),
                product("vector_fragment"),
                operation("ligate"),
                product("clone"),
            ],
            edges: vec![
                ("insert", "digest_insert"),
                ("digest_insert", "insert_fragment"),
                ("vector", "digest_vector"),
                ("digest_vector", "vector_fragment"),
                ("insert_fragment", "ligate"),
                ("vector_fragment", "ligate"),
                ("ligate", "clone"),
            ]
            .into_iter()
            .map(|(from, to)| MolecularOperationProductEdge {
                from: from.into(),
                to: to.into(),
                label: String::new(),
            })
            .collect(),
            ..Default::default()
        };
        graph.validate().expect("valid graph");
    }

    #[test]
    fn rejects_cycles_and_product_to_product_edges() {
        let mut graph = MolecularOperationProductGraph {
            schema: MOLECULAR_OPERATION_PRODUCT_GRAPH_SCHEMA.into(),
            graph_id: "bad".into(),
            title: "Bad".into(),
            nodes: vec![product("a"), product("b"), operation("op")],
            edges: vec![MolecularOperationProductEdge {
                from: "a".into(),
                to: "b".into(),
                label: String::new(),
            }],
            ..Default::default()
        };
        assert!(
            graph
                .validate()
                .unwrap_err()
                .contains("operation and a product")
        );
        graph.edges = vec![
            MolecularOperationProductEdge {
                from: "a".into(),
                to: "op".into(),
                label: String::new(),
            },
            MolecularOperationProductEdge {
                from: "op".into(),
                to: "a".into(),
                label: String::new(),
            },
        ];
        assert!(graph.validate().unwrap_err().contains("acyclic"));
    }

    #[test]
    fn rejects_product_claim_and_binding_mismatches() {
        let mut node = product("preview");
        node.claim_status = MolecularGraphClaimStatus::ProjectRecord;
        let mut graph = MolecularOperationProductGraph {
            schema: MOLECULAR_OPERATION_PRODUCT_GRAPH_SCHEMA.into(),
            graph_id: "mismatch".into(),
            title: "Mismatch".into(),
            nodes: vec![node],
            ..Default::default()
        };
        assert!(
            graph
                .validate()
                .unwrap_err()
                .contains("incompatible claim and binding")
        );

        graph.nodes[0].claim_status = MolecularGraphClaimStatus::IdealisedComputedState;
        graph.nodes[0]
            .product
            .as_mut()
            .expect("product")
            .binding_status = MolecularProductBindingStatus::SequenceEquivalentPreview;
        assert!(
            graph
                .validate()
                .unwrap_err()
                .contains("requires a record_id")
        );
    }
}
