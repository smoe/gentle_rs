//! Versioned intent contracts for desired DNA constructs.
//!
//! These records describe user intent, not observed sequences, verified materials,
//! executable protocols, or successful constructs. Planning remains conditional
//! until existing engine validators accept every bound source and precondition.

use crate::{
    digest_utils::{canonical_json_string, sha256_prefixed_str},
    engine::{EngineError, GentleEngine, ProjectState},
    gibson_planning::{
        GIBSON_ASSEMBLY_PLAN_SCHEMA, GibsonAssemblyPlan, GibsonPlanAssemblyMember,
        GibsonPlanDesignTargets, GibsonPlanDestination, GibsonPlanEndStrategy, GibsonPlanFragment,
        GibsonPlanJunction, GibsonPlanOpening, GibsonPlanOverlapPartition, GibsonPlanProduct,
        GibsonPlanUniquenessChecks, GibsonPlanValidationPolicy,
    },
};
use serde::{Deserialize, Serialize};
use std::collections::{BTreeMap, BTreeSet};

pub const TARGET_CONTRACT_SCHEMA: &str = "gentle.desired_construct_target.v1";
pub const TARGET_PLAN_SCHEMA: &str = "gentle.desired_construct_plan.v1";
pub const TARGET_STORE_SCHEMA: &str = "gentle.desired_construct_target_store.v1";
pub const TARGET_STORE_METADATA_KEY: &str = "desired_construct_targets";
pub const TARGET_APPLIED_METADATA_KEY: &str = "desired_construct_applied_fingerprints";

#[derive(Debug, Clone, Copy, Serialize, Deserialize, PartialEq, Eq, Default)]
#[serde(rename_all = "snake_case")]
pub enum TargetTopology {
    #[default]
    Circular,
    Linear,
}

#[derive(Debug, Clone, Copy, Serialize, Deserialize, PartialEq, Eq, Default)]
#[serde(rename_all = "snake_case")]
pub enum ComponentOrientation {
    #[default]
    Forward,
    Reverse,
}

#[derive(Debug, Clone, Copy, Serialize, Deserialize, PartialEq, Eq, Default)]
#[serde(rename_all = "snake_case")]
pub enum ChoiceAuthority {
    #[default]
    ExactUserChoice,
    PlannerFlexible,
}

#[derive(Debug, Clone, Serialize, Deserialize, PartialEq, Eq)]
#[serde(tag = "state", rename_all = "snake_case")]
pub enum ComponentKnowledge {
    ExactSequence {
        sequence: String,
    },
    ProjectSequence {
        seq_id: String,
    },
    SemanticRequirement {
        requirement: String,
    },
    UnknownPlaceholder {
        #[serde(default, skip_serializing_if = "Option::is_none")]
        length_bp: Option<usize>,
        #[serde(default, skip_serializing_if = "Option::is_none")]
        length_range_bp: Option<[usize; 2]>,
    },
}
impl Default for ComponentKnowledge {
    fn default() -> Self {
        Self::UnknownPlaceholder {
            length_bp: None,
            length_range_bp: None,
        }
    }
}

#[derive(Debug, Clone, Serialize, Deserialize, PartialEq, Eq, Default)]
#[serde(default)]
pub struct DesiredComponent {
    /// Stable semantic identity; list order is independent of this value.
    pub id: String,
    pub label: String,
    pub feature_kind: String,
    pub orientation: ComponentOrientation,
    pub knowledge: ComponentKnowledge,
    pub authority: ChoiceAuthority,
    pub provenance: Vec<String>,
    pub nonclaims: Vec<String>,
}

#[derive(Debug, Clone, Serialize, Deserialize, PartialEq, Eq, Default)]
#[serde(default)]
pub struct JunctionConstraint {
    pub id: String,
    pub left_component_id: String,
    pub right_component_id: String,
    pub authority: ChoiceAuthority,
    pub required_overlap_bp: Option<usize>,
    pub note: String,
}

#[derive(Debug, Clone, Serialize, Deserialize, PartialEq, Eq, Default)]
#[serde(default)]
pub struct MotifConstraint {
    pub id: String,
    pub motif: String,
    pub feature_kind: String,
}

#[derive(Debug, Clone, Serialize, Deserialize, PartialEq, Eq, Default)]
#[serde(default)]
pub struct GibsonAssemblyHint {
    pub destination_component_id: String,
    pub opening_start_0based: Option<usize>,
    pub opening_end_0based_exclusive: Option<usize>,
    pub output_id_hint: String,
}

#[derive(Debug, Clone, Serialize, Deserialize, PartialEq, Eq)]
#[serde(default)]
pub struct DesiredConstructTarget {
    pub schema: String,
    pub id: String,
    pub title: String,
    pub topology: TargetTopology,
    pub components: Vec<DesiredComponent>,
    pub junctions: Vec<JunctionConstraint>,
    pub required: Vec<MotifConstraint>,
    pub forbidden: Vec<MotifConstraint>,
    pub gibson: Option<GibsonAssemblyHint>,
    pub assumptions: Vec<String>,
    pub provenance: Vec<String>,
    pub nonclaims: Vec<String>,
}
impl Default for DesiredConstructTarget {
    fn default() -> Self {
        Self {
            schema: TARGET_CONTRACT_SCHEMA.into(), id: String::new(), title: String::new(),
            topology: TargetTopology::Circular, components: vec![], junctions: vec![],
            required: vec![], forbidden: vec![], gibson: None, assumptions: vec![],
            provenance: vec![], nonclaims: vec![
                "This target is user-authored intent, not an observed sequence or verified material.".into(),
                "Planning does not claim assembly success or experimental verification.".into(),
            ],
        }
    }
}

#[derive(Debug, Clone, Copy, Serialize, Deserialize, PartialEq, Eq)]
#[serde(rename_all = "snake_case")]
pub enum FindingSeverity {
    Error,
    Warning,
    Information,
    Unassessed,
}

#[derive(Debug, Clone, Serialize, Deserialize, PartialEq, Eq)]
pub struct TargetFinding {
    pub code: String,
    pub severity: FindingSeverity,
    pub message: String,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub subject_id: Option<String>,
}

#[derive(Debug, Clone, Serialize, Deserialize, PartialEq, Eq)]
pub struct TargetValidation {
    pub satisfiable: bool,
    pub exact_sequence_available: bool,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub exact_sequence_sha256: Option<String>,
    pub findings: Vec<TargetFinding>,
}

#[derive(Debug, Clone, Copy, Serialize, Deserialize, PartialEq, Eq)]
#[serde(rename_all = "snake_case")]
pub enum PlanReadiness {
    Conceptual,
    Conditional,
    Executable,
}

#[derive(Debug, Clone, Serialize, Deserialize, PartialEq)]
pub struct CandidateStrategy {
    pub id: String,
    pub strategy_class: String,
    pub readiness: PlanReadiness,
    pub summary: String,
    pub required_bindings: Vec<String>,
    pub preconditions: Vec<String>,
    pub warnings: Vec<String>,
    pub nonclaims: Vec<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub operation: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub operation_input: Option<serde_json::Value>,
}

#[derive(Debug, Clone, Serialize, Deserialize, PartialEq)]
pub struct DesiredConstructPlan {
    pub schema: String,
    pub target_id: String,
    pub target_fingerprint: String,
    pub validation: TargetValidation,
    pub strategies: Vec<CandidateStrategy>,
    pub unresolved_assumptions: Vec<String>,
}

#[derive(Debug, Clone, Serialize, Deserialize, PartialEq, Default)]
#[serde(default)]
pub struct DesiredConstructTargetStore {
    pub schema: String,
    pub targets: BTreeMap<String, DesiredConstructTarget>,
}

impl DesiredConstructTarget {
    pub fn fingerprint(&self) -> Result<String, EngineError> {
        let value = serde_json::to_value(self).map_err(|e| {
            EngineError::invalid_input(format!("Could not serialize target contract: {e}"))
        })?;
        let canonical = canonical_json_string(&value)
            .map_err(|error| EngineError::invalid_input(error.to_string()))?;
        Ok(sha256_prefixed_str(&canonical))
    }

    fn exact_sequence(&self, state: &ProjectState) -> Option<String> {
        let mut output = String::new();
        for component in &self.components {
            let raw = match &component.knowledge {
                ComponentKnowledge::ExactSequence { sequence } => sequence.clone(),
                ComponentKnowledge::ProjectSequence { seq_id } => {
                    state.sequences.get(seq_id)?.get_forward_string()
                }
                ComponentKnowledge::SemanticRequirement { .. }
                | ComponentKnowledge::UnknownPlaceholder { .. } => return None,
            };
            let sequence = normalize_dna(&raw)?;
            if component.orientation == ComponentOrientation::Reverse {
                output.push_str(&reverse_complement(&sequence)?);
            } else {
                output.push_str(&sequence);
            }
        }
        Some(output)
    }

    /// Directed boundaries in display order, independent of stored requirements.
    pub(crate) fn boundary_pairs(&self) -> impl Iterator<Item = (&str, &str)> {
        let ids = self.components.iter().map(|c| c.id.as_str());
        let closure = self.components.first()
            .filter(|_| self.topology == TargetTopology::Circular)
            .map(|c| c.id.as_str());
        ids.clone().zip(ids.skip(1).chain(closure))
    }

    pub fn validate(&self, state: &ProjectState) -> TargetValidation {
        let mut findings = vec![];
        if self.schema != TARGET_CONTRACT_SCHEMA {
            push_error(
                &mut findings,
                "unsupported_schema",
                format!("Unsupported target schema '{}'", self.schema),
                None,
            );
        }
        if self.id.trim().is_empty() {
            push_error(
                &mut findings,
                "missing_target_id",
                "Target id is required".into(),
                None,
            );
        }
        if self.topology != TargetTopology::Circular {
            push_error(
                &mut findings,
                "unsupported_topology",
                "Only circular desired constructs are supported in this slice".into(),
                None,
            );
        }
        if self.components.is_empty() {
            push_error(
                &mut findings,
                "missing_components",
                "At least one desired component is required".into(),
                None,
            );
        }
        let mut ids = BTreeSet::new();
        for component in &self.components {
            if component.id.trim().is_empty() || !ids.insert(component.id.clone()) {
                push_error(
                    &mut findings,
                    "invalid_component_id",
                    format!("Component id '{}' is empty or duplicated", component.id),
                    Some(component.id.clone()),
                );
            }
            match &component.knowledge {
                ComponentKnowledge::ExactSequence { sequence }
                    if normalize_dna(sequence).is_none() =>
                {
                    push_error(
                        &mut findings,
                        "invalid_exact_sequence",
                        "Exact sequence must contain only A/C/G/T and must not be empty".into(),
                        Some(component.id.clone()),
                    )
                }
                ComponentKnowledge::ProjectSequence { seq_id } if seq_id.trim().is_empty() => {
                    push_error(
                        &mut findings,
                        "missing_project_sequence_id",
                        "Project binding requires seq_id".into(),
                        Some(component.id.clone()),
                    )
                }
                ComponentKnowledge::ProjectSequence { seq_id }
                    if !state.sequences.contains_key(seq_id) =>
                {
                    findings.push(TargetFinding {
                        code: "unresolved_project_sequence".into(),
                        severity: FindingSeverity::Warning,
                        message: format!("Project sequence '{seq_id}' is not currently loaded"),
                        subject_id: Some(component.id.clone()),
                    })
                }
                ComponentKnowledge::SemanticRequirement { requirement }
                    if requirement.trim().is_empty() =>
                {
                    push_error(
                        &mut findings,
                        "missing_semantic_requirement",
                        "Semantic requirement text is required".into(),
                        Some(component.id.clone()),
                    )
                }
                ComponentKnowledge::UnknownPlaceholder {
                    length_bp,
                    length_range_bp,
                } if *length_bp == Some(0)
                    || length_range_bp.is_some_and(|r| r[0] == 0 || r[0] > r[1]) =>
                {
                    push_error(
                        &mut findings,
                        "invalid_placeholder_length",
                        "Placeholder lengths must be positive and ranges ordered".into(),
                        Some(component.id.clone()),
                    )
                }
                _ => {}
            }
        }
        let adjacent = self.boundary_pairs().collect::<BTreeSet<_>>();
        let mut rule_ids = BTreeSet::new();
        let mut lengths = BTreeMap::new();
        for junction in &self.junctions {
            if junction.id.trim().is_empty()
                || !ids.contains(&junction.left_component_id)
                || !ids.contains(&junction.right_component_id)
            {
                push_error(
                    &mut findings,
                    "invalid_junction_reference",
                    format!(
                        "Junction '{}' must reference existing components",
                        junction.id
                    ),
                    Some(junction.id.clone()),
                );
                continue;
            }
            let left = junction.left_component_id.as_str();
            let right = junction.right_component_id.as_str();
            if !rule_ids.insert(&junction.id) {
                push_error(
                    &mut findings,
                    "junction_id_duplicated",
                    format!("Repeated constraint ID '{}'", junction.id),
                    Some(junction.id.clone()),
                );
            }
            if !adjacent.contains(&(left, right)) {
                let flexible = junction.authority == ChoiceAuthority::PlannerFlexible;
                findings.push(TargetFinding {
                    code: "junction_adjacency_absent".into(),
                    severity: if flexible {
                        FindingSeverity::Warning
                    } else {
                        FindingSeverity::Error
                    },
                    message: format!(
                        "Junction '{}': {left} → {right} are no longer adjacent. {}",
                        junction.id,
                        if flexible {
                            "Flexible rule retained but inactive."
                        } else {
                            "Restore adjacency or retire this fixed rule before saving."
                        }
                    ),
                    subject_id: Some(junction.id.clone()),
                });
                continue;
            }
            if let Some(bp) = junction.required_overlap_bp {
                let (prior, id) = *lengths
                    .entry((left, right))
                    .or_insert((bp, junction.id.as_str()));
                if prior != bp {
                    push_error(
                        &mut findings,
                        "junction_overlap_conflict",
                        format!(
                            "{left} → {right}: '{id}' requires {prior} bp but '{}' requires {bp} bp",
                            junction.id
                        ),
                        Some(junction.id.clone()),
                    );
                }
            }
        }
        let exact = self.exact_sequence(state);
        for constraint in &self.required {
            validate_feature_constraint(constraint, &self.components, true, &mut findings);
            validate_motif(constraint, &exact, true, &mut findings);
        }
        for constraint in &self.forbidden {
            validate_feature_constraint(constraint, &self.components, false, &mut findings);
            validate_motif(constraint, &exact, false, &mut findings);
        }
        TargetValidation {
            satisfiable: !findings
                .iter()
                .any(|f| f.severity == FindingSeverity::Error),
            exact_sequence_available: exact.is_some(),
            exact_sequence_sha256: exact.as_deref().map(sha256_prefixed_str),
            findings,
        }
    }
}

fn push_error(
    findings: &mut Vec<TargetFinding>,
    code: &str,
    message: String,
    subject_id: Option<String>,
) {
    findings.push(TargetFinding {
        code: code.into(),
        severity: FindingSeverity::Error,
        message,
        subject_id,
    });
}

fn validate_feature_constraint(
    constraint: &MotifConstraint,
    components: &[DesiredComponent],
    required: bool,
    findings: &mut Vec<TargetFinding>,
) {
    if constraint.feature_kind.trim().is_empty() {
        return;
    }
    let present = components.iter().any(|component| {
        component
            .feature_kind
            .eq_ignore_ascii_case(constraint.feature_kind.trim())
    });
    if (required && !present) || (!required && present) {
        push_error(
            findings,
            if required {
                "required_feature_missing"
            } else {
                "forbidden_feature_present"
            },
            format!(
                "{} feature '{}' {} in the desired component list",
                if required { "Required" } else { "Forbidden" },
                constraint.feature_kind,
                if present { "is present" } else { "is absent" }
            ),
            Some(constraint.id.clone()),
        );
    }
}

fn validate_motif(
    motif: &MotifConstraint,
    exact: &Option<String>,
    required: bool,
    findings: &mut Vec<TargetFinding>,
) {
    if motif.motif.trim().is_empty() {
        return;
    }
    let Some(value) = normalize_dna(&motif.motif) else {
        push_error(
            findings,
            "invalid_motif",
            format!("Motif '{}' must contain only A/C/G/T", motif.id),
            Some(motif.id.clone()),
        );
        return;
    };
    let Some(sequence) = exact else {
        findings.push(TargetFinding {
            code: "motif_unassessed".into(),
            severity: FindingSeverity::Unassessed,
            message: format!(
                "{} motif '{}' cannot be assessed until exact sequence is available",
                if required { "Required" } else { "Forbidden" },
                motif.id
            ),
            subject_id: Some(motif.id.clone()),
        });
        return;
    };
    let present = circular_contains(sequence, &value);
    if (required && !present) || (!required && present) {
        push_error(
            findings,
            if required {
                "required_motif_missing"
            } else {
                "forbidden_motif_present"
            },
            format!(
                "{} motif '{}' {} in the exact circular target sequence",
                if required { "Required" } else { "Forbidden" },
                motif.id,
                if present { "is present" } else { "is absent" }
            ),
            Some(motif.id.clone()),
        );
    }
}

impl GentleEngine {
    pub fn plan_desired_construct(
        &self,
        target: &DesiredConstructTarget,
    ) -> Result<DesiredConstructPlan, EngineError> {
        let validation = target.validate(self.state());
        let mut strategies = vec![];
        if validation.exact_sequence_available {
            strategies.push(CandidateStrategy {
                id: format!("{}:synthesis", target.id), strategy_class: "commercial_dna_synthesis".into(), readiness: PlanReadiness::Conditional,
                summary: "An exact target sequence can support procurement, but GENtle has no executable synthesis operation.".into(),
                required_bindings: vec!["provider quote/order and delivered material identity".into()], preconditions: vec!["Review exact sequence and provider-specific synthesis constraints".into()], warnings: vec![],
                nonclaims: vec!["No synthesis protocol, provider acceptance, delivery, or material availability is inferred.".into()], operation: None, operation_input: None,
            });
        }
        let mut gibson = self.compile_gibson_strategy(target, &validation);
        if validation.satisfiable && target.components.len() >= 2 {
            for (left, right) in target.boundary_pairs() {
                if !target.junctions.iter().any(|j| {
                    j.left_component_id == left && j.right_component_id == right
                        && j.required_overlap_bp.is_some()
                }) {
                    gibson.warnings.push(format!(
                        "{left} → {right}: overlap unspecified; 20 bp is the Gibson planner default, not a target requirement."
                    ));
                }
            }
        }
        strategies.push(gibson);
        Ok(DesiredConstructPlan {
            schema: TARGET_PLAN_SCHEMA.into(),
            target_id: target.id.clone(),
            target_fingerprint: target.fingerprint()?,
            validation,
            strategies,
            unresolved_assumptions: target.assumptions.clone(),
        })
    }

    fn compile_gibson_strategy(
        &self,
        target: &DesiredConstructTarget,
        validation: &TargetValidation,
    ) -> CandidateStrategy {
        if !validation.satisfiable {
            return conditional_gibson(target, vec!["resolve target validation errors".into()]);
        }
        let Some(hint) = &target.gibson else {
            return conditional_gibson(
                target,
                vec!["choose a destination component and an unambiguous opening span".into()],
            );
        };
        let Some(destination) = target
            .components
            .iter()
            .find(|c| c.id == hint.destination_component_id)
        else {
            return conditional_gibson(
                target,
                vec!["bind the declared destination component".into()],
            );
        };
        let mut missing = vec![];
        let destination_id = project_binding(destination);
        if destination_id.is_none() {
            missing.push(format!(
                "project sequence/material binding for destination component '{}'",
                destination.id
            ));
        }
        if hint.opening_start_0based.is_none() || hint.opening_end_0based_exclusive.is_none() {
            missing.push("unambiguous destination opening coordinates".into());
        }
        let destination_index = target
            .components
            .iter()
            .position(|component| component.id == hint.destination_component_id)
            .expect("destination was resolved above");
        let inserts = (1..target.components.len())
            .map(|offset| {
                &target.components[(destination_index + offset) % target.components.len()]
            })
            .collect::<Vec<_>>();
        if inserts.is_empty() {
            missing.push("at least one non-destination insert component".into());
        }
        for component in &inserts {
            if project_binding(component).is_none() {
                missing.push(format!(
                    "project sequence/material binding for insert component '{}'",
                    component.id
                ));
            }
        }
        if !missing.is_empty() {
            return conditional_gibson(target, missing);
        }
        let plan = build_gibson_plan(target, hint, destination_id.expect("checked"), &inserts);
        match self.preview_gibson_assembly_plan(&plan) {
            Ok(preview) if preview.can_execute => CandidateStrategy {
                id: format!("{}:gibson", target.id), strategy_class: "gibson_assembly".into(), readiness: PlanReadiness::Executable,
                summary: "All source bindings are present and the existing Gibson planner accepted the operation inputs.".into(), required_bindings: vec![],
                preconditions: vec!["Apply only this exact target fingerprint after explicit review".into()], warnings: preview.warnings,
                nonclaims: vec!["Executable means engine preconditions are validated; it does not claim experimental success.".into()], operation: Some("ApplyGibsonAssemblyPlan".into()), operation_input: serde_json::to_value(plan).ok(),
            },
            Ok(preview) => { let mut requirements = preview.errors; requirements.extend(preview.warnings); conditional_gibson(target, requirements) }
            Err(error) => conditional_gibson(target, vec![error.message]),
        }
    }

    pub fn desired_construct_targets(&self) -> Result<DesiredConstructTargetStore, EngineError> {
        let Some(value) = self.state().metadata.get(TARGET_STORE_METADATA_KEY) else {
            return Ok(DesiredConstructTargetStore {
                schema: TARGET_STORE_SCHEMA.into(),
                targets: BTreeMap::new(),
            });
        };
        let store: DesiredConstructTargetStore =
            serde_json::from_value(value.clone()).map_err(|e| {
                EngineError::invalid_input(format!("Could not decode desired-construct store: {e}"))
            })?;
        if store.schema != TARGET_STORE_SCHEMA {
            return Err(EngineError::invalid_input(format!(
                "Unsupported desired-construct store schema '{}'",
                store.schema
            )));
        }
        Ok(store)
    }
}

fn conditional_gibson(
    target: &DesiredConstructTarget,
    required_bindings: Vec<String>,
) -> CandidateStrategy {
    CandidateStrategy { id: format!("{}:gibson", target.id), strategy_class: "gibson_assembly".into(), readiness: PlanReadiness::Conditional,
        summary: "A destination-first Gibson route is identified, but required source or operation facts are missing.".into(), required_bindings,
        preconditions: vec!["Recompute readiness after binding project sequences/materials".into()], warnings: vec![],
        nonclaims: vec!["No bases, overlaps, primer feasibility, or assembly success are inferred for missing sources.".into()], operation: None, operation_input: None }
}

fn project_binding(component: &DesiredComponent) -> Option<&str> {
    match &component.knowledge {
        ComponentKnowledge::ProjectSequence { seq_id } if !seq_id.trim().is_empty() => Some(seq_id),
        _ => None,
    }
}

fn build_gibson_plan(
    target: &DesiredConstructTarget,
    hint: &GibsonAssemblyHint,
    destination_id: &str,
    inserts: &[&DesiredComponent],
) -> GibsonAssemblyPlan {
    let left = format!("{}:destination_left", target.id);
    let right = format!("{}:destination_right", target.id);
    let fragment_ids = inserts
        .iter()
        .map(|c| format!("{}:fragment", c.id))
        .collect::<Vec<_>>();
    let mut order = vec![GibsonPlanAssemblyMember {
        kind: "destination_end".into(),
        id: left.clone(),
    }];
    order.extend(fragment_ids.iter().map(|id| GibsonPlanAssemblyMember {
        kind: "fragment".into(),
        id: id.clone(),
    }));
    order.push(GibsonPlanAssemblyMember {
        kind: "destination_end".into(),
        id: right.clone(),
    });
    let component_cycle = std::iter::once(
        target
            .components
            .iter()
            .find(|component| component.id == hint.destination_component_id)
            .expect("destination was resolved before plan construction"),
    )
    .chain(inserts.iter().copied())
    .collect::<Vec<_>>();
    let junctions = order
        .windows(2)
        .enumerate()
        .map(|(i, pair)| {
            let terminal_left = i == 0;
            let terminal_right = i + 2 == order.len();
            let component_left = component_cycle[i];
            let component_right = component_cycle[(i + 1) % component_cycle.len()];
            let required_overlap_bp = target
                .junctions
                .iter()
                .filter(|constraint| {
                    constraint.left_component_id == component_left.id
                        && constraint.right_component_id == component_right.id
                })
                .find_map(|constraint| constraint.required_overlap_bp)
                .unwrap_or(20);
            let left_partition_bp = if terminal_left {
                required_overlap_bp
            } else if terminal_right {
                0
            } else {
                required_overlap_bp / 2
            };
            GibsonPlanJunction {
                id: format!("{}:junction:{}", target.id, i + 1),
                left_member: pair[0].clone(),
                right_member: pair[1].clone(),
                required_overlap_bp: Some(required_overlap_bp),
                overlap_partition: Some(GibsonPlanOverlapPartition {
                    left_member_bp: left_partition_bp,
                    right_member_bp: required_overlap_bp - left_partition_bp,
                }),
                overlap_source: if terminal_left {
                    "derive_from_destination_left_flank"
                } else if terminal_right {
                    "derive_from_destination_right_flank"
                } else {
                    "designed_bridge_sequence"
                }
                .into(),
                distinct_from: vec![],
            }
        })
        .collect::<Vec<_>>();
    let fragments = inserts
        .iter()
        .enumerate()
        .map(|(i, c)| GibsonPlanFragment {
            id: fragment_ids[i].clone(),
            seq_id: project_binding(c).unwrap_or_default().into(),
            role: c.feature_kind.clone(),
            orientation: if c.orientation == ComponentOrientation::Forward {
                "forward"
            } else {
                "reverse"
            }
            .into(),
            left_end_strategy: Some(GibsonPlanEndStrategy {
                mode: "primer_added_overlap".into(),
                target_junction_id: junctions[i].id.clone(),
            }),
            right_end_strategy: Some(GibsonPlanEndStrategy {
                mode: "primer_added_overlap".into(),
                target_junction_id: junctions[i + 1].id.clone(),
            }),
            source_span_1based: None,
        })
        .collect();
    GibsonAssemblyPlan { schema: GIBSON_ASSEMBLY_PLAN_SCHEMA.into(), id: format!("{}:gibson", target.id), title: target.title.clone(), summary: "Compiled from a desired-construct intent contract; facts are revalidated by the Gibson planner.".into(),
        destination: GibsonPlanDestination { seq_id: destination_id.into(), topology_before_opening: "circular".into(), opening: GibsonPlanOpening { mode: "defined_site".into(), label: "target-contract opening".into(), start_0based: hint.opening_start_0based, end_0based_exclusive: hint.opening_end_0based_exclusive, left_end_id: left, right_end_id: right, uniqueness_requirement: "must_be_unambiguous".into() } },
        product: GibsonPlanProduct { topology: "circular".into(), output_id_hint: hint.output_id_hint.clone() }, fragments, assembly_order: order, junctions,
        validation_policy: GibsonPlanValidationPolicy {
            require_unambiguous_destination_opening: true,
            require_distinct_terminal_junctions: true,
            adjacency_overlap_mismatch: "error".into(),
            design_targets: GibsonPlanDesignTargets {
                overlap_bp_min: 18,
                overlap_bp_max: 24,
                minimum_overlap_tm_celsius: 48.0,
                priming_segment_tm_min_celsius: 48.0,
                priming_segment_tm_max_celsius: 70.0,
                priming_segment_min_length_bp: 18,
                priming_segment_max_length_bp: 30,
                max_anneal_hits: 4,
            },
            uniqueness_checks: GibsonPlanUniquenessChecks {
                destination_context: "warn".into(),
                participating_fragments: "warn".into(),
                reference_contexts: vec![],
            },
            ..Default::default()
        },
        derived_design: Some(serde_json::json!({"target_id": target.id, "target_fingerprint": target.fingerprint().ok()})) }
}

/// Render deterministic, selection-free headless evidence for an intent target.
///
/// The SVG contains contract labels and readiness only. It never projects an
/// unknown component as bases or a planned target as an observed molecule.
pub fn render_desired_construct_svg(
    target: &DesiredConstructTarget,
    plan: &DesiredConstructPlan,
) -> String {
    let width = 900;
    let height = 220 + target.components.len() * 34;
    let readiness = plan
        .strategies
        .iter()
        .map(|row| format!("{}:{:?}", row.strategy_class, row.readiness))
        .collect::<Vec<_>>()
        .join(" · ");
    let mut svg = format!(
        "<svg xmlns=\"http://www.w3.org/2000/svg\" width=\"{width}\" height=\"{height}\" viewBox=\"0 0 {width} {height}\"><title>{}</title><desc>Intent only; not observed material or experimental success.</desc><rect width=\"100%\" height=\"100%\" fill=\"#ffffff\"/><circle cx=\"120\" cy=\"115\" r=\"72\" fill=\"none\" stroke=\"#394b59\" stroke-width=\"14\"/><text x=\"120\" y=\"111\" text-anchor=\"middle\" font-family=\"sans-serif\" font-size=\"13\">desired</text><text x=\"120\" y=\"129\" text-anchor=\"middle\" font-family=\"sans-serif\" font-size=\"13\">circular target</text><text x=\"220\" y=\"38\" font-family=\"sans-serif\" font-size=\"20\" font-weight=\"bold\">{}</text><text x=\"220\" y=\"62\" font-family=\"sans-serif\" font-size=\"12\">{}</text>",
        xml_escape(&target.title),
        xml_escape(&target.title),
        xml_escape(&readiness)
    );
    for (index, component) in target.components.iter().enumerate() {
        let y = 96 + index * 34;
        let knowledge = match &component.knowledge {
            ComponentKnowledge::ExactSequence { sequence } => format!(
                "exact sequence · {} bp",
                normalize_dna(sequence).map_or(0, |row| row.len())
            ),
            ComponentKnowledge::ProjectSequence { seq_id } => format!("project binding · {seq_id}"),
            ComponentKnowledge::SemanticRequirement { requirement } => {
                format!("semantic requirement · {requirement}")
            }
            ComponentKnowledge::UnknownPlaceholder {
                length_bp,
                length_range_bp,
            } => match (length_bp, length_range_bp) {
                (Some(length), _) => format!("unknown sequence · {length} bp placeholder"),
                (_, Some(range)) => format!(
                    "unknown sequence · {}..{} bp placeholder",
                    range[0], range[1]
                ),
                _ => "unknown sequence · unspecified length".into(),
            },
        };
        svg.push_str(&format!(
            "<g data-semantic-id=\"{}\"><rect x=\"220\" y=\"{}\" width=\"650\" height=\"27\" rx=\"5\" fill=\"#edf2f7\" stroke=\"#627d98\"/><text x=\"232\" y=\"{}\" font-family=\"sans-serif\" font-size=\"13\">{}. {} [{}] · {:?} · {}</text></g>",
            xml_escape(&component.id), y, y + 18, index + 1,
            xml_escape(&component.label), xml_escape(&component.feature_kind),
            component.orientation, xml_escape(&knowledge)
        ));
    }
    let mut disclosure_y = 120 + target.components.len() * 34;
    for nonclaim in &target.nonclaims {
        svg.push_str(&format!("<text x=\"220\" y=\"{disclosure_y}\" font-family=\"sans-serif\" font-size=\"11\" fill=\"#52606d\">Nonclaim: {}</text>", xml_escape(nonclaim)));
        disclosure_y += 16;
    }
    svg.push_str("</svg>");
    svg
}

fn xml_escape(raw: &str) -> String {
    raw.replace('&', "&amp;")
        .replace('<', "&lt;")
        .replace('>', "&gt;")
        .replace('"', "&quot;")
        .replace('\'', "&apos;")
}

fn normalize_dna(raw: &str) -> Option<String> {
    let sequence = raw
        .chars()
        .filter(|c| !c.is_ascii_whitespace())
        .map(|c| c.to_ascii_uppercase())
        .collect::<String>();
    (!sequence.is_empty()
        && sequence
            .bytes()
            .all(|b| matches!(b, b'A' | b'C' | b'G' | b'T')))
    .then_some(sequence)
}
fn reverse_complement(sequence: &str) -> Option<String> {
    sequence
        .bytes()
        .rev()
        .map(|b| match b {
            b'A' => Some('T'),
            b'C' => Some('G'),
            b'G' => Some('C'),
            b'T' => Some('A'),
            _ => None,
        })
        .collect()
}
fn circular_contains(sequence: &str, motif: &str) -> bool {
    if motif.len() > sequence.len() || sequence.is_empty() {
        false
    } else {
        format!("{}{}", sequence, &sequence[..motif.len().saturating_sub(1)]).contains(motif)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{
        dna_sequence::DNAsequence,
        engine::{Engine, Operation, ProjectState},
    };
    fn component(id: &str, kind: &str, knowledge: ComponentKnowledge) -> DesiredComponent {
        DesiredComponent {
            id: id.into(),
            label: id.into(),
            feature_kind: kind.into(),
            knowledge,
            ..Default::default()
        }
    }
    fn intent_target() -> DesiredConstructTarget {
        DesiredConstructTarget {
            id: "target.demo".into(),
            title: "Desired reporter plasmid".into(),
            components: vec![
                component(
                    "promoter",
                    "promoter",
                    ComponentKnowledge::SemanticRequirement {
                        requirement: "constitutive promoter".into(),
                    },
                ),
                component(
                    "cds",
                    "CDS",
                    ComponentKnowledge::UnknownPlaceholder {
                        length_bp: None,
                        length_range_bp: Some([600, 900]),
                    },
                ),
                component(
                    "terminator",
                    "terminator",
                    ComponentKnowledge::SemanticRequirement {
                        requirement: "transcription terminator".into(),
                    },
                ),
                component(
                    "marker_origin",
                    "selectable_marker_and_origin",
                    ComponentKnowledge::SemanticRequirement {
                        requirement: "bacterial marker and origin".into(),
                    },
                ),
            ],
            junctions: vec![
                JunctionConstraint {
                    id: "j1".into(),
                    left_component_id: "promoter".into(),
                    right_component_id: "cds".into(),
                    ..Default::default()
                },
                JunctionConstraint {
                    id: "j2".into(),
                    left_component_id: "cds".into(),
                    right_component_id: "terminator".into(),
                    ..Default::default()
                },
                JunctionConstraint {
                    id: "j3".into(),
                    left_component_id: "terminator".into(),
                    right_component_id: "marker_origin".into(),
                    ..Default::default()
                },
                JunctionConstraint {
                    id: "j4".into(),
                    left_component_id: "marker_origin".into(),
                    right_component_id: "promoter".into(),
                    ..Default::default()
                },
            ],
            ..Default::default()
        }
    }
    #[test]
    fn no_parent_intent_is_valid_and_conditional_with_exact_requirements() {
        let plan = GentleEngine::default()
            .plan_desired_construct(&intent_target())
            .unwrap();
        assert!(plan.validation.satisfiable);
        assert!(!plan.validation.exact_sequence_available);
        let row = plan
            .strategies
            .iter()
            .find(|r| r.strategy_class == "gibson_assembly")
            .unwrap();
        assert_eq!(row.readiness, PlanReadiness::Conditional);
        assert_eq!(
            row.required_bindings,
            ["choose a destination component and an unambiguous opening span"]
        );
    }
    #[test]
    fn partial_bindings_reduce_requirements_without_becoming_executable() {
        let mut engine = GentleEngine::default();
        engine.state_mut().sequences.insert(
            "vector".into(),
            DNAsequence::from_sequence("ACGTACGTACGTACGTACGTACGTACGTACGTACGTACGT").unwrap(),
        );
        let mut target = intent_target();
        target.components[3].knowledge = ComponentKnowledge::ProjectSequence {
            seq_id: "vector".into(),
        };
        target.gibson = Some(GibsonAssemblyHint {
            destination_component_id: "marker_origin".into(),
            opening_start_0based: Some(8),
            opening_end_0based_exclusive: Some(12),
            output_id_hint: "planned".into(),
        });
        let row = engine
            .plan_desired_construct(&target)
            .unwrap()
            .strategies
            .into_iter()
            .find(|r| r.strategy_class == "gibson_assembly")
            .unwrap();
        assert_eq!(row.readiness, PlanReadiness::Conditional);
        assert_eq!(row.required_bindings.len(), 3);
        assert!(
            row.required_bindings
                .iter()
                .all(|r| r.contains("insert component"))
        );
    }
    #[test]
    fn exact_target_adds_only_conditional_procurement_and_never_invents_unknowns() {
        let engine = GentleEngine::default();
        let mut target = DesiredConstructTarget {
            id: "exact".into(),
            components: vec![component(
                "whole",
                "construct",
                ComponentKnowledge::ExactSequence {
                    sequence: "ACGTACGT".into(),
                },
            )],
            ..Default::default()
        };
        let plan = engine.plan_desired_construct(&target).unwrap();
        let synthesis = plan
            .strategies
            .iter()
            .find(|r| r.strategy_class == "commercial_dna_synthesis")
            .unwrap();
        assert_eq!(synthesis.readiness, PlanReadiness::Conditional);
        assert!(synthesis.operation.is_none());
        target.components[0].knowledge = ComponentKnowledge::UnknownPlaceholder {
            length_bp: Some(8),
            length_range_bp: None,
        };
        assert!(
            !serde_json::to_string(&engine.plan_desired_construct(&target).unwrap())
                .unwrap()
                .contains("ACGTACGT")
        );
    }
    #[test]
    fn inline_exact_preview_is_transient_and_identity_disjoint_from_target_and_project() {
        use crate::engine::{
            DotplotMode, DotplotPreviewRequest, FlexibilityPreviewOptions, InlineSequenceTopology,
            SequenceScanTarget,
        };

        let mut engine = GentleEngine::new();
        let project_sequence = DNAsequence::from_sequence("TTTTCCCCAAAAGGGG").unwrap();
        engine
            .state_mut()
            .sequences
            .insert("shared".into(), project_sequence);
        let target = DesiredConstructTarget {
            id: "target.inline-preview".into(),
            components: vec![component(
                "shared",
                "CDS",
                ComponentKnowledge::ExactSequence {
                    sequence: "ACGTACGTACGTACGT".into(),
                },
            )],
            ..Default::default()
        };
        let exact_bases = match &target.components[0].knowledge {
            ComponentKnowledge::ExactSequence { sequence } => sequence.clone(),
            _ => unreachable!("fixture uses exact sequence knowledge"),
        };
        let inline = || SequenceScanTarget::InlineSequence {
            sequence_text: exact_bases.clone(),
            topology: InlineSequenceTopology::Circular,
            // Deliberately collides with both a target semantic ID and a project seq_id.
            id_hint: Some("shared".into()),
            span_start_0based: None,
            span_end_0based_exclusive: None,
        };
        let target_before = target.clone();
        let state_before = serde_json::to_value(engine.state()).unwrap();
        let revisions_before = (engine.mutation_revision(), engine.structural_revision());
        let history_before = (engine.undo_available(), engine.redo_available());

        let dotplot = engine
            .apply(Operation::PreviewDotplot {
                request: Box::new(DotplotPreviewRequest {
                    query: inline(),
                    reference: None,
                    mode: Some(DotplotMode::SelfForward),
                    word_size: 4,
                    step_bp: 1,
                    max_mismatches: 0,
                    tile_bp: None,
                    flex: Some(FlexibilityPreviewOptions::default()),
                }),
                path: None,
            })
            .unwrap()
            .dotplot_preview
            .unwrap();
        assert_eq!(dotplot.query.seq_id, None);
        assert_eq!(dotplot.view.seq_id, "shared");
        assert!(dotplot.view.reference_annotation.is_none());
        assert!(dotplot.flex_track.is_some());

        let flex = engine
            .apply(Operation::PreviewFlexibilityTrack {
                target: Box::new(inline()),
                options: FlexibilityPreviewOptions::default(),
                path: None,
            })
            .unwrap()
            .flex_preview
            .unwrap();
        assert_eq!(flex.source.seq_id, None);
        assert!(flex.track.track_id.is_empty());
        assert_eq!(target, target_before);
        assert_eq!(serde_json::to_value(engine.state()).unwrap(), state_before);
        assert_eq!(
            (engine.mutation_revision(), engine.structural_revision()),
            revisions_before
        );
        assert_eq!(
            (engine.undo_available(), engine.redo_available()),
            history_before
        );

        engine
            .apply(Operation::SaveDesiredConstructTarget {
                target_json: serde_json::to_string(&target).unwrap(),
                expected_existing_fingerprint: None,
            })
            .unwrap();
        assert_eq!(engine.state().sequences.len(), 1);
        assert_eq!(
            engine
                .state()
                .sequences
                .get("shared")
                .unwrap()
                .get_forward_string(),
            "TTTTCCCCAAAAGGGG"
        );
        assert_eq!(
            engine.desired_construct_targets().unwrap().targets[&target.id],
            target
        );
    }


    fn ring(ids: &[&str]) -> DesiredConstructTarget {
        DesiredConstructTarget {
            id: "ring".into(),
            title: "Ring".into(),
            components: ids
                .iter()
                .map(|&id| {
                    component(
                        id,
                        "part",
                        ComponentKnowledge::ProjectSequence { seq_id: id.into() },
                    )
                })
                .collect(),
            ..Default::default()
        }
    }

    fn edge(a: &str, b: &str, bp: usize) -> JunctionConstraint {
        JunctionConstraint {
            id: format!("junction:{a}:{b}"),
            left_component_id: a.into(),
            right_component_id: b.into(),
            required_overlap_bp: Some(bp),
            ..Default::default()
        }
    }

    #[test]
    fn closure_only_saves_through_serialized_operation() {
        let mut engine = GentleEngine::new();
        let mut target = ring(&["a", "b"]);
        target.junctions.push(edge("b", "a", 24));
        assert!(target.validate(engine.state()).satisfiable);
        let op = Operation::SaveDesiredConstructTarget {
            target_json: serde_json::to_string(&target).unwrap(),
            expected_existing_fingerprint: None,
        };
        engine
            .apply(serde_json::from_value(serde_json::to_value(op).unwrap()).unwrap())
            .unwrap();
        assert_eq!(
            engine.desired_construct_targets().unwrap().targets["ring"],
            target
        );
        target.topology = TargetTopology::Linear;
        let v = target.validate(engine.state());
        assert!(v.findings.iter().any(|f| f.code == "unsupported_topology"));
        assert!(
            v.findings
                .iter()
                .any(|f| f.code == "junction_adjacency_absent")
        );
    }

    #[test]
    fn sparse_and_shuffled_rules_agree_with_gibson_by_directed_pair() {
        let mut target = ring(&["a", "b", "c"]);
        let hint = GibsonAssemblyHint {
            destination_component_id: "a".into(),
            ..Default::default()
        };
        for rules in [
            vec![edge("b", "c", 24)],
            vec![edge("c", "a", 21), edge("a", "b", 22), edge("b", "c", 23)],
        ] {
            target.junctions = rules;
            assert!(target.validate(&ProjectState::default()).satisfiable);
            let plan = build_gibson_plan(
                &target,
                &hint,
                "a",
                &[&target.components[1], &target.components[2]],
            );
            assert_eq!(plan.junctions.len(), 3);
            let mut matched = 0;
            for j in &plan.junctions {
                let member = |id: &str| match id {
                    "ring:destination_left" | "ring:destination_right" => "a",
                    "b:fragment" => "b",
                    "c:fragment" => "c",
                    _ => panic!("unexpected member {id}"),
                };
                let pair = (member(&j.left_member.id), member(&j.right_member.id));
                let rule = target.junctions.iter().find(|r| {
                    (r.left_component_id.as_str(), r.right_component_id.as_str()) == pair
                });
                if rule.is_some() {
                    matched += 1;
                }
                assert_eq!(
                    j.required_overlap_bp,
                    Some(rule.and_then(|r| r.required_overlap_bp).unwrap_or(20))
                );
            }
            assert_eq!(matched, target.junctions.len());
        }
    }

    #[test]
    fn stale_pair_is_named_not_migrated_or_drawn() {
        for authority in [
            ChoiceAuthority::ExactUserChoice,
            ChoiceAuthority::PlannerFlexible,
        ] {
            let mut t = ring(&["a", "b", "c"]);
            let mut rule = edge("a", "b", 24);
            rule.authority = authority;
            t.junctions.push(rule.clone());
            t.components.swap(1, 2);
            let v = t.validate(&ProjectState::default());
            assert_eq!(v.satisfiable, authority == ChoiceAuthority::PlannerFlexible);
            let absent = v
                .findings
                .iter()
                .filter(|f| f.code == "junction_adjacency_absent")
                .collect::<Vec<_>>();
            assert_eq!(absent.len(), 1);
            if authority == ChoiceAuthority::PlannerFlexible {
                assert_eq!(absent[0].severity, FindingSeverity::Warning);
                let mut engine = GentleEngine::new();
                engine
                    .apply(Operation::SaveDesiredConstructTarget {
                        target_json: serde_json::to_string(&t).unwrap(),
                        expected_existing_fingerprint: None,
                    })
                    .unwrap();
                assert_eq!(
                    engine.desired_construct_targets().unwrap().targets["ring"],
                    t
                );
            } else {
                assert_eq!(absent[0].severity, FindingSeverity::Error);
            }
            assert!(absent[0].message.contains("a → b"));
            assert!(!v.findings.iter().any(|f| f.message.contains("a → c")));
            assert_eq!(t.junctions, vec![rule]);
            assert!(
                crate::desired_construct_cartoon::desired_construct_cartoon_spec(&t)
                    .boundaries
                    .is_empty()
            );
        }
    }

    #[test]
    fn multiple_rules_share_one_boundary_without_list_precedence() {
        let mut t = ring(&["a", "b"]);
        let mut note = edge("a", "b", 24);
        note.id = "note".into();
        note.required_overlap_bp = None;
        note.note = "first".into();
        let mut length = edge("a", "b", 24);
        length.note = "second".into();
        t.junctions = vec![note, length];
        let hint = GibsonAssemblyHint {
            destination_component_id: "a".into(),
            ..Default::default()
        };
        for _ in 0..2 {
            assert!(t.validate(&ProjectState::default()).satisfiable);
            let plan = build_gibson_plan(&t, &hint, "a", &[&t.components[1]]);
            assert_eq!(plan.junctions[0].required_overlap_bp, Some(24));
            let spec = crate::desired_construct_cartoon::desired_construct_cartoon_spec(&t);
            assert_eq!(spec.boundaries.len(), 1);
            assert!(spec.boundaries[0].label.contains("first"));
            assert!(spec.boundaries[0].label.contains("second"));
            t.junctions.reverse();
        }
        t.junctions[0].id = t.junctions[1].id.clone();
        assert!(
            t.validate(&ProjectState::default())
                .findings
                .iter()
                .any(|f| f.code == "junction_id_duplicated")
        );
    }

    #[test]
    fn conflicting_lengths_block_an_otherwise_executable_plan() {
        let (engine, mut t) = executable_target_engine();
        let (a, b) = t.boundary_pairs().next().unwrap();
        let first = edge(a, b, 24);
        let mut second = edge(a, b, 25);
        second.id = "second".into();
        t.junctions = vec![first, second];
        let plan = engine.plan_desired_construct(&t).unwrap();
        assert!(!plan.validation.satisfiable);
        assert!(
            plan.validation
                .findings
                .iter()
                .any(|f| f.code == "junction_overlap_conflict")
        );
        assert!(plan.strategies.iter().all(|s| s.operation_input.is_none()));
    }

    #[test]
    fn overlap_default_warning_is_not_a_target_requirement() {
        let mut t = ring(&["a", "b"]);
        let warnings = |t: &DesiredConstructTarget| {
            GentleEngine::new()
                .plan_desired_construct(t)
                .unwrap()
                .strategies
                .into_iter()
                .find(|s| s.strategy_class == "gibson_assembly")
                .unwrap()
                .warnings
        };
        assert_eq!(
            warnings(&t),
            vec![
                "a → b: overlap unspecified; 20 bp is the Gibson planner default, not a target requirement.",
                "b → a: overlap unspecified; 20 bp is the Gibson planner default, not a target requirement."
            ]
        );
        t.junctions = vec![edge("a", "b", 20), edge("b", "a", 24)];
        assert!(warnings(&t).is_empty());
    }

    #[test]
    fn legacy_full_junction_list_preserves_v1_fingerprint() {
        // Synthetic legacy wire input, independent of current struct defaults.
        let t: DesiredConstructTarget = serde_json::from_str(
            r#"{
  "schema": "gentle.desired_construct_target.v1",
  "id": "legacy",
  "title": "Legacy",
  "topology": "circular",
  "components": [
    {
      "id": "a",
      "label": "a",
      "feature_kind": "part",
      "orientation": "forward",
      "knowledge": {
        "state": "project_sequence",
        "seq_id": "a"
      },
      "authority": "exact_user_choice",
      "provenance": [],
      "nonclaims": []
    },
    {
      "id": "b",
      "label": "b",
      "feature_kind": "part",
      "orientation": "forward",
      "knowledge": {
        "state": "project_sequence",
        "seq_id": "b"
      },
      "authority": "exact_user_choice",
      "provenance": [],
      "nonclaims": []
    }
  ],
  "junctions": [
    {
      "id": "junction:a:b",
      "left_component_id": "a",
      "right_component_id": "b",
      "authority": "exact_user_choice",
      "required_overlap_bp": null,
      "note": ""
    },
    {
      "id": "junction:b:a",
      "left_component_id": "b",
      "right_component_id": "a",
      "authority": "exact_user_choice",
      "required_overlap_bp": null,
      "note": ""
    }
  ],
  "required": [],
  "forbidden": [],
  "gibson": null,
  "assumptions": [],
  "provenance": [],
  "nonclaims": []
}"#,
        )
        .unwrap();
        assert!(t.validate(&ProjectState::default()).satisfiable);
        assert_eq!(
            t.fingerprint().unwrap(),
            "sha256:747161cc4375606ae866bfa2aba7b0aeb3a6660cbb57b78cf4c74e92e671417e"
        );
    }

    #[test]
    fn order_orientation_junction_and_motif_contradictions_fail_closed() {
        let engine = GentleEngine::default();
        let target = DesiredConstructTarget {
            id: "constraints".into(),
            components: vec![
                component(
                    "a",
                    "promoter",
                    ComponentKnowledge::ExactSequence {
                        sequence: "AAAACCCC".into(),
                    },
                ),
                DesiredComponent {
                    orientation: ComponentOrientation::Reverse,
                    ..component(
                        "b",
                        "CDS",
                        ComponentKnowledge::ExactSequence {
                            sequence: "GGGGTTTT".into(),
                        },
                    )
                },
            ],
            junctions: vec![JunctionConstraint {
                id: "bad".into(),
                left_component_id: "b".into(),
                right_component_id: "a".into(),
                ..Default::default()
            }],
            required: vec![MotifConstraint {
                id: "required".into(),
                motif: "ACAC".into(),
                ..Default::default()
            }],
            forbidden: vec![MotifConstraint {
                id: "forbidden".into(),
                motif: "AAAA".into(),
                ..Default::default()
            }],
            ..Default::default()
        };
        let v = target.validate(engine.state());
        assert!(!v.satisfiable);
        let codes = v
            .findings
            .iter()
            .map(|f| f.code.as_str())
            .collect::<BTreeSet<_>>();
        assert!(!codes.contains("junction_adjacency_absent"));
        assert!(codes.contains("required_motif_missing"));
        assert!(codes.contains("forbidden_motif_present"));
        let mut clean = target;
        clean.junctions.clear();
        clean.required.clear();
        clean.forbidden.clear();
        assert_eq!(
            clean.exact_sequence(engine.state()).unwrap(),
            "AAAACCCCAAAACCCC"
        );
    }
    #[test]
    fn feature_constraints_and_rotated_gibson_order_are_preserved() {
        let engine = GentleEngine::default();
        let target = DesiredConstructTarget {
            id: "rotated".into(),
            components: vec![
                component(
                    "a",
                    "promoter",
                    ComponentKnowledge::ProjectSequence {
                        seq_id: "seq-a".into(),
                    },
                ),
                component(
                    "b",
                    "vector_backbone",
                    ComponentKnowledge::ProjectSequence {
                        seq_id: "seq-b".into(),
                    },
                ),
                component(
                    "c",
                    "CDS",
                    ComponentKnowledge::ProjectSequence {
                        seq_id: "seq-c".into(),
                    },
                ),
            ],
            junctions: vec![
                JunctionConstraint {
                    id: "b-c".into(),
                    left_component_id: "b".into(),
                    right_component_id: "c".into(),
                    required_overlap_bp: Some(21),
                    ..Default::default()
                },
                JunctionConstraint {
                    id: "c-a".into(),
                    left_component_id: "c".into(),
                    right_component_id: "a".into(),
                    required_overlap_bp: Some(22),
                    ..Default::default()
                },
                JunctionConstraint {
                    id: "a-b".into(),
                    left_component_id: "a".into(),
                    right_component_id: "b".into(),
                    required_overlap_bp: Some(23),
                    ..Default::default()
                },
            ],
            required: vec![MotifConstraint {
                id: "needs-cds".into(),
                feature_kind: "CDS".into(),
                ..Default::default()
            }],
            forbidden: vec![MotifConstraint {
                id: "no-promoter".into(),
                feature_kind: "promoter".into(),
                ..Default::default()
            }],
            ..Default::default()
        };
        let validation = target.validate(engine.state());
        assert!(
            validation
                .findings
                .iter()
                .any(|finding| finding.code == "forbidden_feature_present")
        );
        assert!(
            !validation
                .findings
                .iter()
                .any(|finding| finding.code == "required_feature_missing")
        );

        let hint = GibsonAssemblyHint {
            destination_component_id: "b".into(),
            opening_start_0based: Some(1),
            opening_end_0based_exclusive: Some(2),
            output_id_hint: "product".into(),
        };
        let inserts = vec![&target.components[2], &target.components[0]];
        let plan = build_gibson_plan(&target, &hint, "seq-b", &inserts);
        assert_eq!(
            plan.fragments
                .iter()
                .map(|fragment| fragment.seq_id.as_str())
                .collect::<Vec<_>>(),
            vec!["seq-c", "seq-a"]
        );
        assert_eq!(
            plan.junctions
                .iter()
                .map(|junction| junction.required_overlap_bp)
                .collect::<Vec<_>>(),
            vec![Some(21), Some(22), Some(23)]
        );
    }

    #[test]
    fn stable_ids_survive_reorder_and_serialization() {
        let mut target = intent_target();
        let ids = target
            .components
            .iter()
            .map(|r| r.id.clone())
            .collect::<BTreeSet<_>>();
        target.components.rotate_left(2);
        let reopened: DesiredConstructTarget =
            serde_json::from_str(&serde_json::to_string(&target).unwrap()).unwrap();
        assert_eq!(
            ids,
            reopened.components.iter().map(|r| r.id.clone()).collect()
        );
    }

    fn executable_target_engine() -> (GentleEngine, DesiredConstructTarget) {
        let mut engine = GentleEngine::new();
        let mut destination =
            DNAsequence::from_sequence("AAACCCGGGTTTAAACCCGGGTTTAAACCCGGGTTTAAACCCGGGTTT").unwrap();
        destination.set_circular(true);
        let insert =
            DNAsequence::from_sequence("ATGCGTACGTTAGCGTACGATCGTACGTAGCTAGCTAGCATCGATCGA").unwrap();
        engine
            .state_mut()
            .sequences
            .insert("destination_vector".into(), destination);
        engine
            .state_mut()
            .sequences
            .insert("insert_x_amplicon".into(), insert);
        engine.state_mut().display = ProjectState::default().display;
        let target = DesiredConstructTarget {
            id: "target.executable".into(),
            title: "Bound Gibson target".into(),
            components: vec![
                component(
                    "backbone",
                    "vector_backbone",
                    ComponentKnowledge::ProjectSequence {
                        seq_id: "destination_vector".into(),
                    },
                ),
                component(
                    "insert",
                    "CDS",
                    ComponentKnowledge::ProjectSequence {
                        seq_id: "insert_x_amplicon".into(),
                    },
                ),
            ],
            gibson: Some(GibsonAssemblyHint {
                destination_component_id: "backbone".into(),
                opening_start_0based: Some(12),
                opening_end_0based_exclusive: Some(18),
                output_id_hint: "target_product".into(),
            }),
            ..Default::default()
        };
        (engine, target)
    }

    #[test]
    fn fully_bound_sources_reach_executable_only_through_gibson_validation() {
        let (engine, target) = executable_target_engine();
        let plan = engine.plan_desired_construct(&target).unwrap();
        let gibson = plan
            .strategies
            .iter()
            .find(|row| row.strategy_class == "gibson_assembly")
            .unwrap();
        assert_eq!(gibson.readiness, PlanReadiness::Executable);
        assert_eq!(gibson.operation.as_deref(), Some("ApplyGibsonAssemblyPlan"));
        assert!(gibson.operation_input.is_some());
    }

    #[test]
    fn explicit_save_is_single_artifact_stale_guarded_and_undoable() {
        let (mut engine, target) = executable_target_engine();
        let before_state = serde_json::to_value(engine.state()).unwrap();
        let before_revision = engine.mutation_revision();
        let draft_plan = engine.plan_desired_construct(&target).unwrap();
        assert_eq!(serde_json::to_value(engine.state()).unwrap(), before_state);
        assert_eq!(engine.mutation_revision(), before_revision);
        assert_eq!(engine.undo_available(), 0);

        engine
            .apply(Operation::SaveDesiredConstructTarget {
                target_json: serde_json::to_string(&target).unwrap(),
                expected_existing_fingerprint: None,
            })
            .unwrap();
        let saved = engine.desired_construct_targets().unwrap();
        assert_eq!(saved.targets.len(), 1);
        assert_eq!(saved.targets[&target.id], target);
        let directory = tempfile::tempdir().unwrap();
        let project_path = directory.path().join("target.project.gentle.json");
        engine
            .state()
            .save_to_path(project_path.to_str().unwrap())
            .unwrap();
        let reopened = GentleEngine::from_state(
            ProjectState::load_from_path(project_path.to_str().unwrap()).unwrap(),
        );
        assert_eq!(
            reopened.desired_construct_targets().unwrap().targets[&target.id],
            target
        );
        assert_eq!(engine.undo_available(), 1);
        let duplicate = engine
            .apply(Operation::SaveDesiredConstructTarget {
                target_json: serde_json::to_string(&target).unwrap(),
                expected_existing_fingerprint: Some(draft_plan.target_fingerprint.clone()),
            })
            .unwrap_err();
        assert!(duplicate.message.contains("already saved"));
        let mut edited = target.clone();
        edited.title = "Edited".into();
        let stale = engine
            .apply(Operation::SaveDesiredConstructTarget {
                target_json: serde_json::to_string(&edited).unwrap(),
                expected_existing_fingerprint: Some("sha256:stale".into()),
            })
            .unwrap_err();
        assert!(stale.message.contains("became stale"));
        engine.undo_last_operation().unwrap();
        assert!(
            engine
                .desired_construct_targets()
                .unwrap()
                .targets
                .is_empty()
        );
        engine.redo_last_operation().unwrap();
        assert_eq!(engine.desired_construct_targets().unwrap().targets.len(), 1);
    }

    #[test]
    fn guarded_apply_rejects_incomplete_stale_and_double_submission() {
        let mut incomplete_engine = GentleEngine::default();
        let incomplete = intent_target();
        let incomplete_fingerprint = incomplete.fingerprint().unwrap();
        incomplete_engine
            .apply(Operation::SaveDesiredConstructTarget {
                target_json: serde_json::to_string(&incomplete).unwrap(),
                expected_existing_fingerprint: None,
            })
            .unwrap();
        let before = serde_json::to_value(incomplete_engine.state()).unwrap();
        let error = incomplete_engine
            .apply(Operation::ApplyDesiredConstructPlan {
                target_id: incomplete.id.clone(),
                expected_target_fingerprint: incomplete_fingerprint,
            })
            .unwrap_err();
        assert!(error.message.contains("not executable"));
        assert_eq!(
            serde_json::to_value(incomplete_engine.state()).unwrap(),
            before
        );

        let (mut engine, target) = executable_target_engine();
        let fingerprint = target.fingerprint().unwrap();
        engine
            .apply(Operation::SaveDesiredConstructTarget {
                target_json: serde_json::to_string(&target).unwrap(),
                expected_existing_fingerprint: None,
            })
            .unwrap();
        let stale = engine
            .apply(Operation::ApplyDesiredConstructPlan {
                target_id: target.id.clone(),
                expected_target_fingerprint: "sha256:stale".into(),
            })
            .unwrap_err();
        assert!(stale.message.contains("became stale"));
        let result = engine
            .apply(Operation::ApplyDesiredConstructPlan {
                target_id: target.id.clone(),
                expected_target_fingerprint: fingerprint.clone(),
            })
            .unwrap();
        assert!(!result.created_seq_ids.is_empty());
        let duplicate = engine
            .apply(Operation::ApplyDesiredConstructPlan {
                target_id: target.id,
                expected_target_fingerprint: fingerprint,
            })
            .unwrap_err();
        assert!(duplicate.message.contains("already applied"));
    }

    #[test]
    fn deterministic_svg_preserves_ids_unknowns_and_nonclaims_without_bases() {
        let engine = GentleEngine::default();
        let target = intent_target();
        let plan = engine.plan_desired_construct(&target).unwrap();
        let first = render_desired_construct_svg(&target, &plan);
        let second = render_desired_construct_svg(&target, &plan);
        assert_eq!(first, second);
        assert!(first.contains("data-semantic-id=\"promoter\""));
        assert!(first.contains("unknown sequence · 600..900 bp placeholder"));
        assert!(first.contains("Nonclaim:"));
        assert!(!first.contains("NNNN"));
        assert!(first.contains("not an observed sequence"));
    }
}
