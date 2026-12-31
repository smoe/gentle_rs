//! Pure desired-construct intent to cartoon-spec projection.
//!
//! The projection uses only explicit contract fields. In particular it never
//! infers a TSS, transcription unit or biological relationship from labels,
//! feature names, colors or component adjacency.

use crate::desired_construct::{
    ChoiceAuthority, ComponentKnowledge, ComponentOrientation, DesiredConstructTarget,
    TargetTopology,
};
use gentle_render::desired_construct_cartoon::{
    DESIRED_CONSTRUCT_CARTOON_SPEC_SCHEMA, DesiredConstructBoundaryGlyph,
    DesiredConstructCartoonAuthority, DesiredConstructCartoonBoundary,
    DesiredConstructCartoonKnowledge, DesiredConstructCartoonOrientation,
    DesiredConstructCartoonSegment, DesiredConstructCartoonSegmentRole,
    DesiredConstructCartoonSpec, DesiredConstructCartoonTopology,
};

/// Project a persisted or draft intent contract into a render-only descriptor.
pub fn desired_construct_cartoon_spec(
    target: &DesiredConstructTarget,
) -> DesiredConstructCartoonSpec {
    let segments = target
        .components
        .iter()
        .map(|component| {
            let (knowledge, length_hint_bp) = match &component.knowledge {
                ComponentKnowledge::ExactSequence { sequence } => (
                    DesiredConstructCartoonKnowledge::ExactSequence,
                    Some(
                        sequence
                            .chars()
                            .filter(|base| !base.is_whitespace())
                            .count(),
                    ),
                ),
                ComponentKnowledge::ProjectSequence { .. } => {
                    (DesiredConstructCartoonKnowledge::ProjectSequence, None)
                }
                ComponentKnowledge::SemanticRequirement { .. } => {
                    (DesiredConstructCartoonKnowledge::SemanticRequirement, None)
                }
                ComponentKnowledge::UnknownPlaceholder { length_bp, .. } => (
                    DesiredConstructCartoonKnowledge::UnknownPlaceholder,
                    *length_bp,
                ),
            };
            // Exact adapter mapping from a user-authored kind; the renderer
            // never guesses infrastructure from labels, colors or adjacency.
            let role = if component.feature_kind.eq_ignore_ascii_case("backbone") {
                DesiredConstructCartoonSegmentRole::Infrastructure
            } else if component.feature_kind.eq_ignore_ascii_case("unassigned")
                || component
                    .feature_kind
                    .eq_ignore_ascii_case("unassigned_spacer")
            {
                DesiredConstructCartoonSegmentRole::Unassigned
            } else {
                DesiredConstructCartoonSegmentRole::Functional
            };
            DesiredConstructCartoonSegment {
                id: component.id.clone(),
                label: component.label.clone(),
                feature_kind: component.feature_kind.clone(),
                orientation: match component.orientation {
                    ComponentOrientation::Forward => DesiredConstructCartoonOrientation::Forward,
                    ComponentOrientation::Reverse => DesiredConstructCartoonOrientation::Reverse,
                },
                knowledge,
                authority: match component.authority {
                    ChoiceAuthority::ExactUserChoice => DesiredConstructCartoonAuthority::UserFixed,
                    ChoiceAuthority::PlannerFlexible => {
                        DesiredConstructCartoonAuthority::PlannerFlexible
                    }
                },
                role,
                function_group_id: (role == DesiredConstructCartoonSegmentRole::Functional)
                    .then(|| component.id.clone()),
                length_hint_bp,
            }
        })
        .collect();
    // A left-only glyph must not misrepresent a stale A → B as A → C.
    let boundaries = target
        .boundary_pairs()
        .filter_map(|(left, right)| {
            let mut rules = target
                .junctions
                .iter()
                .filter(|j| j.left_component_id == left && j.right_component_id == right)
                .collect::<Vec<_>>();
            rules.sort_by(|a, b| a.id.cmp(&b.id));
            let first = rules.first()?;
            let label = rules
                .iter()
                .map(|j| j.note.as_str())
                .filter(|note| !note.is_empty())
                .collect::<Vec<_>>()
                .join(" · ");
            Some(DesiredConstructCartoonBoundary {
                id: first.id.clone(),
                after_segment_id: left.into(),
                glyph: DesiredConstructBoundaryGlyph::Junction,
                label,
            })
        })
        .collect();
    DesiredConstructCartoonSpec {
        schema: DESIRED_CONSTRUCT_CARTOON_SPEC_SCHEMA.into(),
        id: target.id.clone(),
        title: target.title.clone(),
        topology: match target.topology {
            TargetTopology::Circular => DesiredConstructCartoonTopology::Circular,
            TargetTopology::Linear => DesiredConstructCartoonTopology::Linear,
        },
        segments,
        boundaries,
        disclosures: target.nonclaims.clone(),
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::desired_construct::{DesiredComponent, JunctionConstraint};

    #[test]
    fn projection_preserves_explicit_identity_order_and_knowledge_without_tss_inference() {
        let target = DesiredConstructTarget {
            id: "target.demo".into(),
            title: "Demo".into(),
            components: vec![
                DesiredComponent {
                    id: "promoter".into(),
                    label: "Promoter".into(),
                    feature_kind: "promoter".into(),
                    knowledge: ComponentKnowledge::UnknownPlaceholder {
                        length_bp: Some(40),
                        length_range_bp: None,
                    },
                    ..Default::default()
                },
                DesiredComponent {
                    id: "cds".into(),
                    label: "CDS".into(),
                    feature_kind: "CDS".into(),
                    orientation: ComponentOrientation::Reverse,
                    knowledge: ComponentKnowledge::ExactSequence {
                        sequence: "ATG AAA TAA".into(),
                    },
                    authority: ChoiceAuthority::PlannerFlexible,
                    ..Default::default()
                },
                DesiredComponent {
                    id: "vector".into(),
                    label: "Vector backbone".into(),
                    feature_kind: "backbone".into(),
                    knowledge: ComponentKnowledge::ProjectSequence {
                        seq_id: "vector.seq".into(),
                    },
                    ..Default::default()
                },
                DesiredComponent {
                    id: "vector-flank".into(),
                    label: "Unassigned flank".into(),
                    feature_kind: "unassigned_spacer".into(),
                    ..Default::default()
                },
            ],
            junctions: vec![JunctionConstraint {
                id: "junction:promoter:cds".into(),
                left_component_id: "promoter".into(),
                right_component_id: "cds".into(),
                ..Default::default()
            }],
            ..Default::default()
        };
        let spec = desired_construct_cartoon_spec(&target);
        assert_eq!(spec.id, target.id);
        assert_eq!(spec.segments[0].id, "promoter");
        assert_eq!(spec.segments[0].length_hint_bp, Some(40));
        assert_eq!(
            spec.segments[0].role,
            DesiredConstructCartoonSegmentRole::Functional
        );
        assert_eq!(
            spec.segments[0].function_group_id.as_deref(),
            Some("promoter")
        );
        assert_eq!(spec.segments[1].id, "cds");
        assert_eq!(spec.segments[1].length_hint_bp, Some(9));
        assert_eq!(
            spec.segments[1].orientation,
            DesiredConstructCartoonOrientation::Reverse
        );
        assert_eq!(
            spec.segments[1].authority,
            DesiredConstructCartoonAuthority::PlannerFlexible
        );
        assert_eq!(
            spec.segments[2].role,
            DesiredConstructCartoonSegmentRole::Infrastructure
        );
        assert_eq!(spec.segments[2].function_group_id, None);
        assert_eq!(
            spec.segments[3].role,
            DesiredConstructCartoonSegmentRole::Unassigned
        );
        assert_eq!(spec.segments[3].function_group_id, None);
        assert!(
            spec.boundaries
                .iter()
                .all(|boundary| boundary.glyph == DesiredConstructBoundaryGlyph::Junction)
        );
    }
}
