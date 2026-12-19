//! Read-only construction and resolution of bound protocol-cartoon instances.

use super::*;
use gentle_protocol::cartoon_instance::{
    CARTOON_INSTANCE_DESCRIPTOR_SCHEMA, CARTOON_INSTANCE_SEMANTIC_FINGERPRINT_ALGORITHM,
    CartoonBoundRecordFingerprint, CartoonBoundRecordKind, CartoonInstanceDescriptor,
    CartoonInstanceResolution, CartoonInstanceResolutionStatus, CartoonInstanceRoleBinding,
    CartoonInstanceSemanticPayload, CartoonRenderedArtifact, CartoonTemplateIdentity,
    resolve_cartoon_instance,
};
use gentle_protocol::molecular_navigation::{
    MOLECULAR_FOCUS_ADDRESS_SCHEMA, MolecularFocusAddress, MolecularFocusElement,
    MolecularSpecialistRow, MolecularSpecialistView, NavigationAvailability,
};
use serde::Serialize;

const BUILTIN_PROTOCOL_CARTOON_TEMPLATE_VERSION: &str = "1";
const PROTOCOL_CARTOON_SVG_RENDERER_ID: &str = "gentle-render.protocol_cartoon.svg";
const PROTOCOL_CARTOON_SVG_RENDERER_VERSION: &str = "1";

fn fingerprint<T: Serialize>(value: &T, label: &str) -> Result<String, EngineError> {
    let canonical = canonical_json_string(value).map_err(|error| EngineError {
        code: ErrorCode::Internal,
        message: format!("Could not canonicalize {label} for fingerprinting: {error}"),
        cause_chain: vec![],
    })?;
    Ok(sha256_prefixed_str(&canonical))
}

fn resolution(
    status: CartoonInstanceResolutionStatus,
    reason: impl Into<String>,
) -> CartoonInstanceResolution {
    CartoonInstanceResolution {
        status,
        reason: reason.into(),
        rendered_artifact_matches: None,
    }
}

impl GentleEngine {
    /// Build the current, selection-free PCR cartoon instance for one saved
    /// restriction-cloning handoff.
    ///
    /// This method is read-only. It refuses legacy/incomplete maps, changed
    /// specialist rows and missing project records rather than reconstructing
    /// identity from labels, sequence equality or the latest preview.
    pub fn restriction_cloning_cartoon_instance_descriptor(
        &self,
        report_id: &str,
    ) -> Result<CartoonInstanceDescriptor, EngineError> {
        let report = self.get_restriction_cloning_pcr_handoff(report_id)?;
        let graph = report
            .workflow_hints
            .operation_product_graph
            .as_deref()
            .ok_or_else(|| EngineError {
                code: ErrorCode::InvalidInput,
                message: "The saved handoff has no operation/product graph for cartoon identity."
                    .into(),
                cause_chain: vec![],
            })?;
        let map = report
            .workflow_hints
            .navigation_map
            .as_deref()
            .ok_or_else(|| EngineError {
                code: ErrorCode::InvalidInput,
                message: "The saved handoff has no molecular navigation map for cartoon identity."
                    .into(),
                cause_chain: vec![],
            })?;
        map.validate(graph).map_err(|message| EngineError {
            code: ErrorCode::InvalidInput,
            message: format!("The saved molecular navigation map is stale: {message}"),
            cause_chain: vec![],
        })?;
        if map.handoff_id != report.report_id || map.graph_id != graph.graph_id {
            return Err(EngineError {
                code: ErrorCode::InvalidInput,
                message: "The saved handoff, graph and navigation-map scope no longer agree."
                    .into(),
                cause_chain: vec![],
            });
        }

        let pcr_binding = map
            .binding_for_workflow_node("operation.pcr_advanced")
            .ok_or_else(|| EngineError {
                code: ErrorCode::InvalidInput,
                message: "The saved navigation map has no tailed-PCR operation binding.".into(),
                cause_chain: vec![],
            })?;
        let specialist_address = MolecularFocusAddress {
            schema: MOLECULAR_FOCUS_ADDRESS_SCHEMA.into(),
            handoff_id: report.report_id.clone(),
            graph_id: graph.graph_id.clone(),
            binding_id: pcr_binding.binding_id.clone(),
            element: MolecularFocusElement::SpecialistRow {
                view: MolecularSpecialistView::PcrDesigner,
                row: MolecularSpecialistRow::PrimerPair {
                    primer_report_id: report.primer_report_id.clone(),
                    pair_index: report.pair_index,
                },
            },
        };
        let specialist = self.resolve_molecular_specialist_row(&specialist_address);
        if specialist.availability != NavigationAvailability::Available {
            return Err(EngineError {
                code: match specialist.availability {
                    NavigationAvailability::Unavailable => ErrorCode::NotFound,
                    _ => ErrorCode::InvalidInput,
                },
                message: specialist.reason.unwrap_or_else(|| {
                    "The saved primer-pair row cannot establish cartoon identity.".into()
                }),
                cause_chain: vec![],
            });
        }

        let kind = crate::protocol_cartoon::ProtocolCartoonKind::PcrAssayPairWithTail;
        let template = crate::protocol_cartoon::protocol_cartoon_template_for_kind(&kind);
        let template_id = template.id.clone();
        let mut role_bindings = map
            .bindings
            .iter()
            .flat_map(|binding| {
                binding.cartoon_targets.iter().filter_map(|target| {
                    (target.availability == NavigationAvailability::Available
                        && target.cartoon_id == template_id)
                        .then(|| CartoonInstanceRoleBinding {
                            binding_id: binding.binding_id.clone(),
                            workflow_node_id: binding.workflow_node_id.clone(),
                            target_id: target.target_id.clone(),
                            event_id: target.event_id.clone(),
                            molecule_id: target.molecule_id.clone(),
                            feature_id: target.feature_id.clone(),
                            strand: target.strand,
                            relation: target.relation,
                        })
                })
            })
            .collect::<Vec<_>>();
        role_bindings.sort();
        if role_bindings.is_empty() {
            return Err(EngineError {
                code: ErrorCode::InvalidInput,
                message: "The saved navigation map has no explicit available targets for the tailed-PCR cartoon."
                    .into(),
                cause_chain: vec![],
            });
        }

        let cartoon_node_ids = role_bindings
            .iter()
            .map(|role| role.workflow_node_id.as_str())
            .collect::<BTreeSet<_>>();
        let mut bound_records = Vec::new();
        for node in &graph.nodes {
            if !cartoon_node_ids.contains(node.id.as_str()) {
                continue;
            }
            let Some(record_id) = node
                .product
                .as_ref()
                .and_then(|product| product.record_id.as_ref())
            else {
                continue;
            };
            let record = self
                .state
                .sequences
                .get(record_id)
                .ok_or_else(|| EngineError {
                    code: ErrorCode::NotFound,
                    message: format!(
                        "Cartoon-bound sequence record '{record_id}' for '{}' is missing.",
                        node.id
                    ),
                    cause_chain: vec![],
                })?;
            bound_records.push(CartoonBoundRecordFingerprint {
                role_id: node.id.clone(),
                record_kind: CartoonBoundRecordKind::SequenceRecord,
                record_id: record_id.clone(),
                content_sha256: fingerprint(record, "cartoon-bound sequence record")?,
            });
        }
        let primer_report = self.get_primer_design_report(&report.primer_report_id)?;
        let pair = primer_report
            .pairs
            .get(report.pair_index)
            .ok_or_else(|| EngineError {
                code: ErrorCode::NotFound,
                message: "The exact cartoon-bound primer-pair row is missing.".into(),
                cause_chain: vec![],
            })?;
        bound_records.push(CartoonBoundRecordFingerprint {
            role_id: "specialist.pcr_designer.primer_pair".into(),
            record_kind: CartoonBoundRecordKind::PrimerPairRow,
            record_id: format!("{}#{}", report.primer_report_id, report.pair_index),
            content_sha256: fingerprint(pair, "cartoon-bound primer-pair row")?,
        });
        bound_records.sort();

        let semantic = CartoonInstanceSemanticPayload {
            instance_id: format!("{}:{}:{}", report.report_id, graph.graph_id, template_id),
            handoff_id: report.report_id.clone(),
            graph_id: graph.graph_id.clone(),
            template: CartoonTemplateIdentity {
                template_id,
                template_version: BUILTIN_PROTOCOL_CARTOON_TEMPLATE_VERSION.into(),
                template_sha256: fingerprint(&template, "protocol-cartoon template")?,
            },
            role_bindings,
            bound_records,
        }
        .canonicalized();
        let semantic_fingerprint_sha256 =
            fingerprint(&semantic, "cartoon instance semantic payload")?;
        let svg = crate::protocol_cartoon::render_protocol_cartoon_template_svg(&template);
        let descriptor = CartoonInstanceDescriptor {
            schema: CARTOON_INSTANCE_DESCRIPTOR_SCHEMA.into(),
            fingerprint_algorithm: CARTOON_INSTANCE_SEMANTIC_FINGERPRINT_ALGORITHM.into(),
            semantic,
            semantic_fingerprint_sha256,
            rendered_artifact: Some(CartoonRenderedArtifact {
                renderer_id: PROTOCOL_CARTOON_SVG_RENDERER_ID.into(),
                renderer_version: PROTOCOL_CARTOON_SVG_RENDERER_VERSION.into(),
                svg_sha256: sha256_prefixed_str(&svg),
            }),
        };
        descriptor.validate().map_err(|message| EngineError {
            code: ErrorCode::Internal,
            message: format!("Built an invalid cartoon instance descriptor: {message}"),
            cause_chain: vec![],
        })?;
        Ok(descriptor)
    }

    /// Resolve an earlier transient descriptor against current project state.
    pub fn resolve_restriction_cloning_cartoon_instance(
        &self,
        report_id: &str,
        expected: Option<&CartoonInstanceDescriptor>,
    ) -> CartoonInstanceResolution {
        let Some(expected) = expected else {
            return resolve_cartoon_instance(None, &[]);
        };
        match self.restriction_cloning_cartoon_instance_descriptor(report_id) {
            Ok(current) => resolve_cartoon_instance(Some(expected), &[current]),
            Err(error) => resolution(
                if error.code == ErrorCode::NotFound {
                    CartoonInstanceResolutionStatus::Unavailable
                } else {
                    CartoonInstanceResolutionStatus::Stale
                },
                error.message,
            ),
        }
    }
}
