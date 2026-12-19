//! Portable identity for one bound protocol-cartoon instance.
//!
//! An instance is not a rendered window. It binds one versioned cartoon
//! template to an owning handoff/workflow and to explicit navigation roles.
//! Layout, zoom, raster scale, selection and colours are not identity.

use crate::molecular_navigation::{CartoonRelation, CartoonStrand};
use serde::{Deserialize, Serialize};
use std::collections::BTreeSet;

pub const CARTOON_INSTANCE_DESCRIPTOR_SCHEMA: &str = "gentle.cartoon_instance_descriptor.v1";
pub const CARTOON_INSTANCE_SEMANTIC_FINGERPRINT_ALGORITHM: &str =
    "sha256:canonical-json:gentle.cartoon_instance.semantic.v1";

#[derive(Debug, Clone, Serialize, Deserialize, PartialEq, Eq, PartialOrd, Ord, Hash)]
#[serde(deny_unknown_fields)]
pub struct CartoonTemplateIdentity {
    pub template_id: String,
    pub template_version: String,
    pub template_sha256: String,
}

#[derive(Debug, Clone, Serialize, Deserialize, PartialEq, Eq, PartialOrd, Ord, Hash)]
#[serde(deny_unknown_fields)]
pub struct CartoonInstanceRoleBinding {
    pub binding_id: String,
    pub workflow_node_id: String,
    pub target_id: String,
    pub event_id: String,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub molecule_id: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub feature_id: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub strand: Option<CartoonStrand>,
    pub relation: CartoonRelation,
}

#[derive(Debug, Clone, Copy, Serialize, Deserialize, PartialEq, Eq, PartialOrd, Ord, Hash)]
#[serde(rename_all = "snake_case")]
pub enum CartoonBoundRecordKind {
    SequenceRecord,
    PrimerPairRow,
}

#[derive(Debug, Clone, Serialize, Deserialize, PartialEq, Eq, PartialOrd, Ord, Hash)]
#[serde(deny_unknown_fields)]
pub struct CartoonBoundRecordFingerprint {
    pub role_id: String,
    pub record_kind: CartoonBoundRecordKind,
    pub record_id: String,
    pub content_sha256: String,
}

#[derive(Debug, Clone, Serialize, Deserialize, PartialEq, Eq)]
#[serde(deny_unknown_fields)]
pub struct CartoonRenderedArtifact {
    pub renderer_id: String,
    pub renderer_version: String,
    pub svg_sha256: String,
}

/// Hash input for semantic identity.
///
/// The rendered artifact is deliberately absent. Call [`canonicalized`] before
/// canonical-JSON serialization so producer iteration order cannot change the
/// semantic digest.
#[derive(Debug, Clone, Serialize, Deserialize, PartialEq, Eq)]
#[serde(deny_unknown_fields)]
pub struct CartoonInstanceSemanticPayload {
    pub instance_id: String,
    pub handoff_id: String,
    pub graph_id: String,
    pub template: CartoonTemplateIdentity,
    pub role_bindings: Vec<CartoonInstanceRoleBinding>,
    pub bound_records: Vec<CartoonBoundRecordFingerprint>,
}

impl CartoonInstanceSemanticPayload {
    pub fn canonicalized(mut self) -> Self {
        self.role_bindings.sort();
        self.bound_records.sort();
        self
    }
}

#[derive(Debug, Clone, Serialize, Deserialize, PartialEq, Eq)]
#[serde(deny_unknown_fields)]
pub struct CartoonInstanceDescriptor {
    pub schema: String,
    pub fingerprint_algorithm: String,
    pub semantic: CartoonInstanceSemanticPayload,
    pub semantic_fingerprint_sha256: String,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub rendered_artifact: Option<CartoonRenderedArtifact>,
}

impl CartoonInstanceDescriptor {
    pub fn validate(&self) -> Result<(), String> {
        if self.schema != CARTOON_INSTANCE_DESCRIPTOR_SCHEMA {
            return Err(format!(
                "Unsupported cartoon instance schema '{}'",
                self.schema
            ));
        }
        if self.fingerprint_algorithm != CARTOON_INSTANCE_SEMANTIC_FINGERPRINT_ALGORITHM {
            return Err(format!(
                "Unsupported cartoon instance fingerprint algorithm '{}'",
                self.fingerprint_algorithm
            ));
        }
        for (label, value) in [
            ("instance_id", self.semantic.instance_id.as_str()),
            ("handoff_id", self.semantic.handoff_id.as_str()),
            ("graph_id", self.semantic.graph_id.as_str()),
            ("template_id", self.semantic.template.template_id.as_str()),
            (
                "template_version",
                self.semantic.template.template_version.as_str(),
            ),
        ] {
            if value.trim().is_empty() {
                return Err(format!("Cartoon instance {label} must be non-empty"));
            }
        }
        require_sha256(&self.semantic.template.template_sha256, "template_sha256")?;
        require_sha256(
            &self.semantic_fingerprint_sha256,
            "semantic_fingerprint_sha256",
        )?;
        if self.semantic.role_bindings.is_empty() {
            return Err("Cartoon instance requires at least one explicit role binding".into());
        }
        if self.semantic.bound_records.is_empty() {
            return Err("Cartoon instance requires at least one bound record fingerprint".into());
        }

        let canonical = self.semantic.clone().canonicalized();
        if canonical.role_bindings != self.semantic.role_bindings
            || canonical.bound_records != self.semantic.bound_records
        {
            return Err("Cartoon instance roles and records must use canonical ordering".into());
        }
        let mut target_ids = BTreeSet::new();
        for role in &self.semantic.role_bindings {
            for (label, value) in [
                ("binding_id", role.binding_id.as_str()),
                ("workflow_node_id", role.workflow_node_id.as_str()),
                ("target_id", role.target_id.as_str()),
                ("event_id", role.event_id.as_str()),
            ] {
                if value.trim().is_empty() {
                    return Err(format!("Cartoon instance role {label} must be non-empty"));
                }
            }
            if !target_ids.insert(role.target_id.as_str()) {
                return Err(format!(
                    "Cartoon instance repeats target_id '{}'",
                    role.target_id
                ));
            }
        }
        let mut record_role_ids = BTreeSet::new();
        for record in &self.semantic.bound_records {
            if record.role_id.trim().is_empty() || record.record_id.trim().is_empty() {
                return Err("Cartoon bound records require non-empty role_id and record_id".into());
            }
            if !record_role_ids.insert(record.role_id.as_str()) {
                return Err(format!(
                    "Cartoon instance repeats bound-record role_id '{}'",
                    record.role_id
                ));
            }
            require_sha256(&record.content_sha256, "bound record content_sha256")?;
        }
        if let Some(rendered) = &self.rendered_artifact {
            if rendered.renderer_id.trim().is_empty() || rendered.renderer_version.trim().is_empty()
            {
                return Err(
                    "Rendered cartoon artifacts require renderer_id and renderer_version".into(),
                );
            }
            require_sha256(&rendered.svg_sha256, "rendered SVG sha256")?;
        }
        Ok(())
    }
}

#[derive(Debug, Clone, Copy, Serialize, Deserialize, PartialEq, Eq)]
#[serde(rename_all = "snake_case")]
pub enum CartoonInstanceResolutionStatus {
    Exact,
    Stale,
    Unavailable,
    LegacyUnverifiable,
    Ambiguous,
}

#[derive(Debug, Clone, Serialize, Deserialize, PartialEq, Eq)]
#[serde(deny_unknown_fields)]
pub struct CartoonInstanceResolution {
    pub status: CartoonInstanceResolutionStatus,
    pub reason: String,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub rendered_artifact_matches: Option<bool>,
}

/// Resolve one expected instance against current explicit candidates.
///
/// Rendered SVG drift is reported separately and never changes semantic
/// identity. Missing legacy descriptors remain unverifiable rather than being
/// reconstructed from labels, colours, sequence equality or recency.
pub fn resolve_cartoon_instance(
    expected: Option<&CartoonInstanceDescriptor>,
    current: &[CartoonInstanceDescriptor],
) -> CartoonInstanceResolution {
    let Some(expected) = expected else {
        return resolution(
            CartoonInstanceResolutionStatus::LegacyUnverifiable,
            "No versioned cartoon instance descriptor is available.",
            None,
        );
    };
    if let Err(message) = expected.validate() {
        return resolution(
            CartoonInstanceResolutionStatus::LegacyUnverifiable,
            format!("Expected cartoon instance descriptor is invalid: {message}"),
            None,
        );
    }
    let matching = current
        .iter()
        .filter(|candidate| {
            candidate.semantic.instance_id == expected.semantic.instance_id
                && candidate.semantic.handoff_id == expected.semantic.handoff_id
                && candidate.semantic.graph_id == expected.semantic.graph_id
        })
        .collect::<Vec<_>>();
    let [candidate] = matching.as_slice() else {
        return if matching.is_empty() {
            resolution(
                CartoonInstanceResolutionStatus::Unavailable,
                "The addressed cartoon instance is not available in current state.",
                None,
            )
        } else {
            resolution(
                CartoonInstanceResolutionStatus::Ambiguous,
                "More than one current cartoon instance has the addressed scope.",
                None,
            )
        };
    };
    if let Err(message) = candidate.validate() {
        return resolution(
            CartoonInstanceResolutionStatus::Stale,
            format!("Current cartoon instance descriptor is invalid: {message}"),
            None,
        );
    }
    let artifact_match = match (
        expected.rendered_artifact.as_ref(),
        candidate.rendered_artifact.as_ref(),
    ) {
        (Some(left), Some(right)) => Some(left == right),
        _ => None,
    };
    if candidate.semantic != expected.semantic
        || candidate.semantic_fingerprint_sha256 != expected.semantic_fingerprint_sha256
    {
        return resolution(
            CartoonInstanceResolutionStatus::Stale,
            "The current template, role bindings or bound records differ from the addressed instance.",
            artifact_match,
        );
    }
    resolution(
        CartoonInstanceResolutionStatus::Exact,
        "The current semantic cartoon instance matches exactly.",
        artifact_match,
    )
}

fn resolution(
    status: CartoonInstanceResolutionStatus,
    reason: impl Into<String>,
    rendered_artifact_matches: Option<bool>,
) -> CartoonInstanceResolution {
    CartoonInstanceResolution {
        status,
        reason: reason.into(),
        rendered_artifact_matches,
    }
}

fn require_sha256(value: &str, label: &str) -> Result<(), String> {
    let Some(hex) = value.strip_prefix("sha256:") else {
        return Err(format!(
            "Cartoon instance {label} must use a sha256: prefix"
        ));
    };
    if hex.len() != 64
        || !hex
            .bytes()
            .all(|byte| byte.is_ascii_digit() || (b'a'..=b'f').contains(&byte))
    {
        return Err(format!(
            "Cartoon instance {label} must contain 64 lowercase hexadecimal digits"
        ));
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    fn hash(ch: char) -> String {
        format!("sha256:{}", ch.to_string().repeat(64))
    }

    fn descriptor() -> CartoonInstanceDescriptor {
        CartoonInstanceDescriptor {
            schema: CARTOON_INSTANCE_DESCRIPTOR_SCHEMA.into(),
            fingerprint_algorithm: CARTOON_INSTANCE_SEMANTIC_FINGERPRINT_ALGORITHM.into(),
            semantic: CartoonInstanceSemanticPayload {
                instance_id: "handoff:cartoon:pcr".into(),
                handoff_id: "handoff".into(),
                graph_id: "graph".into(),
                template: CartoonTemplateIdentity {
                    template_id: "pcr.assay.pair.with_tail".into(),
                    template_version: "1".into(),
                    template_sha256: hash('a'),
                },
                role_bindings: vec![CartoonInstanceRoleBinding {
                    binding_id: "binding".into(),
                    workflow_node_id: "operation.pcr_advanced".into(),
                    target_id: "target".into(),
                    event_id: "primers_tails".into(),
                    molecule_id: Some("tailed_primer_layout".into()),
                    feature_id: None,
                    strand: Some(CartoonStrand::Both),
                    relation: CartoonRelation::Schematic,
                }],
                bound_records: vec![CartoonBoundRecordFingerprint {
                    role_id: "template.sequence".into(),
                    record_kind: CartoonBoundRecordKind::SequenceRecord,
                    record_id: "template".into(),
                    content_sha256: hash('b'),
                }],
            },
            semantic_fingerprint_sha256: hash('c'),
            rendered_artifact: Some(CartoonRenderedArtifact {
                renderer_id: "gentle-render.protocol_cartoon.svg".into(),
                renderer_version: "1".into(),
                svg_sha256: hash('d'),
            }),
        }
    }

    #[test]
    fn descriptor_round_trips_strictly_and_requires_canonical_order() {
        let descriptor = descriptor();
        descriptor.validate().unwrap();
        let json = serde_json::to_string(&descriptor).unwrap();
        assert_eq!(
            serde_json::from_str::<CartoonInstanceDescriptor>(&json).unwrap(),
            descriptor
        );
        let mut unknown: serde_json::Value = serde_json::from_str(&json).unwrap();
        unknown["unexpected"] = serde_json::json!(true);
        assert!(serde_json::from_value::<CartoonInstanceDescriptor>(unknown).is_err());

        let mut unsorted = descriptor.clone();
        let mut second = unsorted.semantic.role_bindings[0].clone();
        second.target_id = "aaa".into();
        unsorted.semantic.role_bindings.push(second);
        assert!(unsorted
            .validate()
            .unwrap_err()
            .contains("canonical ordering"));
    }

    #[test]
    fn artifact_drift_does_not_change_semantic_identity() {
        let expected = descriptor();
        let mut current = expected.clone();
        current.rendered_artifact.as_mut().unwrap().svg_sha256 = hash('e');
        assert_eq!(
            resolve_cartoon_instance(Some(&expected), &[current]),
            CartoonInstanceResolution {
                status: CartoonInstanceResolutionStatus::Exact,
                reason: "The current semantic cartoon instance matches exactly.".into(),
                rendered_artifact_matches: Some(false),
            }
        );
    }

    #[test]
    fn semantic_drift_missing_legacy_and_ambiguity_fail_closed() {
        let expected = descriptor();
        assert_eq!(
            resolve_cartoon_instance(None, &[]).status,
            CartoonInstanceResolutionStatus::LegacyUnverifiable
        );
        assert_eq!(
            resolve_cartoon_instance(Some(&expected), &[]).status,
            CartoonInstanceResolutionStatus::Unavailable
        );
        assert_eq!(
            resolve_cartoon_instance(Some(&expected), &[expected.clone(), expected.clone()]).status,
            CartoonInstanceResolutionStatus::Ambiguous
        );
        let mut changed = expected.clone();
        changed.semantic.template.template_version = "2".into();
        changed.semantic_fingerprint_sha256 = hash('e');
        assert_eq!(
            resolve_cartoon_instance(Some(&expected), &[changed]).status,
            CartoonInstanceResolutionStatus::Stale
        );
    }

    #[test]
    fn duplicate_roles_and_malformed_digests_are_rejected() {
        let mut duplicate_target = descriptor();
        let mut second = duplicate_target.semantic.role_bindings[0].clone();
        second.binding_id = "other-binding".into();
        duplicate_target.semantic.role_bindings.push(second);
        duplicate_target.semantic.role_bindings.sort();
        assert!(duplicate_target
            .validate()
            .unwrap_err()
            .contains("repeats target_id"));

        let mut duplicate_record_role = descriptor();
        let mut second = duplicate_record_role.semantic.bound_records[0].clone();
        second.record_id = "other-template".into();
        duplicate_record_role.semantic.bound_records.push(second);
        duplicate_record_role.semantic.bound_records.sort();
        assert!(duplicate_record_role
            .validate()
            .unwrap_err()
            .contains("repeats bound-record role_id"));

        let mut malformed = descriptor();
        malformed.semantic_fingerprint_sha256 = "sha256:ABC".into();
        assert!(malformed
            .validate()
            .unwrap_err()
            .contains("64 lowercase hexadecimal digits"));
    }
}
