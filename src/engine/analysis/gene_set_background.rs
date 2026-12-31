//! Check two explicit resolutions without resolving again, guessing aliases or changing the project.

use super::{EngineError, GentleEngine, canonical_json_string, sha256_prefixed_str};
use gentle_protocol::{
    BiologicalContext, CapabilitySource, CollectionContextRequirement, CollectionLiftSupport,
    CollectionLiftingMode, CollectionSubjectKind, collection_lift_policy,
    gene_set_background::{
        GENE_SET_BACKGROUND_SCHEMA, GeneSetBackgroundReport, GeneSetBackgroundSource,
        GeneSetContextComparison, GeneSetIdOverlap, GeneSetInputAudit, GeneSetInputIssue,
    },
    gene_sets::{
        GENE_SET_RESOLUTION_SCHEMA, GeneSetProducerQueryMetadata, GeneSetRequest,
        GeneSetResolutionReport,
    },
};
use std::collections::{BTreeMap, BTreeSet};

#[cfg(test)]
#[path = "gene_set_groups_tests.rs"]
mod group_tests;
#[path = "gene_set_groups.rs"]
mod groups;
#[path = "gene_set_heatmap.rs"]
mod heatmap;

type Symbols = BTreeMap<String, BTreeSet<String>>;

struct AuditedSet {
    audit: GeneSetInputAudit,
    ids: BTreeSet<String>,
    query_metadata: Option<GeneSetProducerQueryMetadata>,
}

struct AuditedBackground {
    report: GeneSetBackgroundReport,
    ids: BTreeSet<String>,
    symbols: Symbols,
}

impl AuditedSet {
    fn needs_review(&self) -> bool {
        audit_needs_review(&self.audit)
    }
}

fn audit_needs_review(a: &GeneSetInputAudit) -> bool {
    !a.issues.is_empty()
        || !a.unresolved_members.is_empty()
        || !a.duplicate_gene_ids.is_empty()
        || !a.duplicate_queries.is_empty()
        || !a.warnings.is_empty()
}

fn same_context(a: Option<&BiologicalContext>, b: Option<&BiologicalContext>) -> bool {
    match (a, b) {
        (Some(a), Some(b)) => a.semantically_matches(b),
        (None, None) => true,
        _ => false,
    }
}

fn audit_context(
    report: &GeneSetResolutionReport,
    issues: &mut Vec<GeneSetInputIssue>,
) -> Option<BiologicalContext> {
    let mut context = None;
    let mut seen = BTreeSet::new();
    // Resolve each distinct reference once. An empty set still has a report default.
    let empty = Default::default();
    let rows = report
        .resolved_members
        .iter()
        .chain(report.resolved_members.is_empty().then_some(&empty));
    for (index, member) in rows.enumerate() {
        if !seen.insert(member.context_id.as_deref()) {
            continue;
        }
        match report.effective_biological_context(member) {
            Err(error) => {
                issues.push(GeneSetInputIssue::InvalidContext {
                    row: (!report.resolved_members.is_empty()).then_some(index + 1),
                    reason: error.to_string(),
                });
                return None;
            }
            Ok(value) if index == 0 => context = value,
            Ok(value) if !same_context(context.as_ref(), value.as_ref()) => {
                issues.push(GeneSetInputIssue::MixedContexts { row: index + 1 });
                return None;
            }
            Ok(_) => {}
        }
    }
    let present = |value: &Option<String>| value.as_deref().is_some_and(|s| !s.trim().is_empty());
    let c = context.clone().unwrap_or_default();
    if let Some(index) = &report.index_evidence {
        let digest = &index.gene_index_sha256;
        if c.genome_id.as_ref() != Some(&index.genome_id)
            || !digest.strip_prefix("sha256:").is_some_and(|hex| {
                hex.len() == 64 && hex.bytes().all(|byte| byte.is_ascii_hexdigit())
            })
            || index
                .build_gene_index_sha256
                .as_ref()
                .is_some_and(|hash| hash != digest)
        {
            issues.push(GeneSetInputIssue::InvalidContext {
                row: None,
                reason: "Gene index identity conflicts with the resolution or build manifest"
                    .into(),
            });
        } else if index.build_gene_index_sha256.is_none() {
            issues.push(GeneSetInputIssue::MissingContextField {
                field: "build_gene_index_sha256".into(),
            });
        }
    }
    for (field, available) in [
        (
            "taxon_id_or_organism",
            present(&c.taxon_id) || present(&c.organism),
        ),
        (
            "genome_id_or_assembly_accession",
            present(&c.genome_id) || present(&c.assembly_accession),
        ),
        ("annotation_source", present(&c.annotation_source)),
        ("annotation_release", present(&c.annotation_release)),
    ] {
        if !available {
            issues.push(GeneSetInputIssue::MissingContextField {
                field: field.into(),
            });
        }
    }
    context
}

fn audit_resolution(
    report: &GeneSetResolutionReport,
    symbols: &mut Symbols,
) -> Result<AuditedSet, EngineError> {
    if report.schema != GENE_SET_RESOLUTION_SCHEMA {
        return Err(EngineError::invalid_input(format!(
            "Expected {GENE_SET_RESOLUTION_SCHEMA}"
        )));
    }
    let mut issues = Vec::new();
    let context = audit_context(report, &mut issues);
    let mut queries = BTreeMap::new();
    if let GeneSetRequest::ExplicitMembers { members } = &report.request {
        for token in members.iter().map(|s| s.trim()).filter(|s| !s.is_empty()) {
            *queries.entry(token.to_owned()).or_insert(0usize) += 1;
        }
        let observed = queries.values().sum::<usize>();
        if observed != report.requested_member_count {
            issues.push(GeneSetInputIssue::CountMismatch {
                field: "requested_member_count".into(),
                declared: report.requested_member_count,
                observed,
            });
        }
    }
    queries.retain(|_, count| *count > 1);
    for (field, declared, observed) in [
        (
            "resolved_member_count",
            report.resolved_member_count,
            report.resolved_members.len(),
        ),
        (
            "unresolved_member_count",
            report.unresolved_member_count,
            report.unresolved_members.len(),
        ),
    ] {
        if declared != observed {
            issues.push(GeneSetInputIssue::CountMismatch {
                field: field.into(),
                declared,
                observed,
            });
        }
    }
    let retained = report.resolved_members.len() + report.unresolved_members.len();
    if report.requested_member_count != retained {
        issues.push(GeneSetInputIssue::RequestRowDifference {
            requested: report.requested_member_count,
            retained,
        });
    }
    let mut counts = BTreeMap::new();
    for (index, member) in report.resolved_members.iter().enumerate() {
        let Some(id) = member.gene_id.as_deref().filter(|s| !s.trim().is_empty()) else {
            issues.push(GeneSetInputIssue::MissingGeneId {
                row: index + 1,
                symbol: member.symbol.clone(),
            });
            continue;
        };
        if id.trim() != id {
            issues.push(GeneSetInputIssue::InvalidGeneId {
                row: index + 1,
                value: id.into(),
            });
            continue;
        }
        *counts.entry(id.to_owned()).or_insert(0usize) += 1;
        if !member.symbol.trim().is_empty() {
            symbols
                .entry(member.symbol.clone())
                .or_default()
                .insert(id.to_owned());
        }
    }
    if counts.is_empty() {
        issues.push(GeneSetInputIssue::NoUsableGeneIds);
    }
    let ids: BTreeSet<_> = counts.keys().cloned().collect();
    counts.retain(|_, count| *count > 1);
    let canonical = canonical_json_string(report)
        .map_err(|e| EngineError::invalid_input(format!("Cannot fingerprint gene set: {e}")))?;
    Ok(AuditedSet {
        audit: GeneSetInputAudit {
            resolution_id: GentleEngine::gene_set_resolution_artifact_id(report),
            resolution_sha256: sha256_prefixed_str(&canonical),
            source_kind: report.request.source_kind_label().into(),
            producer: report.producer.clone(),
            review_status: report.review_status,
            context,
            index_evidence: report.index_evidence.clone(),
            requested_member_count: report.requested_member_count,
            resolved_row_count: report.resolved_members.len(),
            distinct_gene_id_count: ids.len(),
            duplicate_queries: queries,
            duplicate_gene_ids: counts,
            unresolved_members: report.unresolved_members.clone(),
            warnings: report.warnings.clone(),
            issues,
        },
        ids,
        query_metadata: report.query_metadata.clone(),
    })
}

fn check_compare_policy(operation: &str, schema: &str) -> Result<(), EngineError> {
    let policy = collection_lift_policy(
        CapabilitySource::EngineOperation,
        operation,
        CollectionSubjectKind::GeneSetResolution,
    );
    if !policy.is_some_and(|p| {
        p.context_requirement == CollectionContextRequirement::Homogeneous
            && matches!(&p.support, CollectionLiftSupport::Supported {
                mode: CollectionLiftingMode::Compare,
                result_payload_kind
            } if result_payload_kind == schema)
    }) {
        return Err(EngineError::internal(
            "Gene-set background comparison policy missing or inconsistent",
        ));
    }
    Ok(())
}

fn compare_contexts(inputs: &[&GeneSetInputAudit]) -> GeneSetContextComparison {
    let mut issues = inputs.iter().flat_map(|input| &input.issues);
    // The requested aliases may differ. The bytes actually used may not.
    let indexes = inputs
        .iter()
        .filter_map(|input| input.index_evidence.as_ref());
    fn conflicts<'a>(mut values: impl Iterator<Item = &'a str>) -> bool {
        values
            .next()
            .is_some_and(|first| values.any(|value| value != first))
    }
    if issues.clone().any(|issue| {
        matches!(
            issue,
            GeneSetInputIssue::InvalidContext { .. } | GeneSetInputIssue::MixedContexts { .. }
        )
    }) {
        GeneSetContextComparison::Invalid
    } else if conflicts(indexes.clone().map(|i| i.gene_index_sha256.as_str()))
        || conflicts(indexes.clone().filter_map(|i| i.annotation_sha1.as_deref()))
        || conflicts(indexes.clone().filter_map(|i| i.sequence_sha1.as_deref()))
        || inputs
            .iter()
            .skip(1)
            .any(|input| !same_context(inputs[0].context.as_ref(), input.context.as_ref()))
    {
        GeneSetContextComparison::Incompatible
    } else if issues.any(|issue| matches!(issue, GeneSetInputIssue::MissingContextField { .. }))
        || (indexes.clone().next().is_some() && indexes.count() != inputs.len())
    {
        GeneSetContextComparison::Incomplete
    } else {
        GeneSetContextComparison::Matching
    }
}

impl GentleEngine {
    /// Compare exact identifiers in two saved resolutions. No implicit project-wide universe.
    pub fn inspect_gene_set_background(
        &self,
        foreground: &GeneSetBackgroundSource,
        background: &GeneSetBackgroundSource,
    ) -> Result<GeneSetBackgroundReport, EngineError> {
        Ok(self.audit_background(foreground, background)?.report)
    }

    fn audit_source(
        &self,
        source: &GeneSetBackgroundSource,
        symbols: &mut Symbols,
    ) -> Result<AuditedSet, EngineError> {
        match source {
            GeneSetBackgroundSource::ResolutionId(id) => {
                audit_resolution(&self.get_gene_set_resolution_artifact(id)?, symbols)
            }
            GeneSetBackgroundSource::Report(report) => audit_resolution(report, symbols),
        }
    }

    fn audit_background(
        &self,
        foreground: &GeneSetBackgroundSource,
        background: &GeneSetBackgroundSource,
    ) -> Result<AuditedBackground, EngineError> {
        check_compare_policy("InspectGeneSetBackground", GENE_SET_BACKGROUND_SCHEMA)?;
        let mut symbols = Symbols::new();
        let fg = self.audit_source(foreground, &mut symbols)?;
        let bg = self.audit_source(background, &mut symbols)?;
        let ambiguous_symbols: Symbols = symbols
            .iter()
            .filter(|(_, ids)| ids.len() > 1)
            .map(|(name, ids)| (name.clone(), ids.clone()))
            .collect();
        let context_comparison = compare_contexts(&[&fg.audit, &bg.audit]);
        let id_overlap = matches!(
            context_comparison,
            GeneSetContextComparison::Matching | GeneSetContextComparison::Incomplete
        )
        .then(|| GeneSetIdOverlap {
            shared_gene_ids: fg.ids.intersection(&bg.ids).cloned().collect(),
            foreground_only_gene_ids: fg.ids.difference(&bg.ids).cloned().collect(),
            background_only_count: bg.ids.difference(&fg.ids).count(),
        });
        let needs_review = context_comparison != GeneSetContextComparison::Matching
            || fg.needs_review()
            || bg.needs_review()
            || !ambiguous_symbols.is_empty()
            || id_overlap
                .as_ref()
                .is_none_or(|ids| !ids.foreground_only_gene_ids.is_empty());
        Ok(AuditedBackground {
            report: GeneSetBackgroundReport {
                schema: GENE_SET_BACKGROUND_SCHEMA.into(),
                foreground: fg.audit,
                background: bg.audit,
                context_comparison,
                ambiguous_symbols,
                id_overlap,
                needs_review,
            },
            ids: bg.ids,
            symbols,
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::engine::{Engine, Operation};
    use gentle_protocol::gene_sets::{GeneSetResolvedMember, GeneSetUnresolvedMember};

    // Synthetic, report-local context IDs deliberately differ between panels.
    pub(super) fn panel(name: &str, ids: &[&str]) -> GeneSetResolutionReport {
        let mut report = GeneSetResolutionReport {
            schema: GENE_SET_RESOLUTION_SCHEMA.into(),
            op_id: Some(name.into()),
            request: GeneSetRequest::ExplicitMembers {
                members: ids.iter().map(|id| id.to_string()).collect(),
            },
            requested_member_count: ids.len(),
            resolved_member_count: ids.len(),
            resolved_members: ids
                .iter()
                .map(|id| GeneSetResolvedMember {
                    gene_id: Some(id.to_string()),
                    symbol: format!("S_{id}"),
                    dedup_key: format!("gene_id:{id}"),
                    ..Default::default()
                })
                .collect(),
            ..Default::default()
        };
        report.biological_contexts.contexts.push(BiologicalContext {
            context_id: name.into(),
            taxon_id: Some("9606".into()),
            assembly_accession: Some("test-assembly.1".into()),
            annotation_source: Some("test".into()),
            annotation_release: Some("1".into()),
            ..Default::default()
        });
        report.biological_contexts.default_context_id = Some(name.into());
        report
    }

    fn inspect(
        fg: GeneSetResolutionReport,
        bg: GeneSetResolutionReport,
    ) -> GeneSetBackgroundReport {
        GentleEngine::new()
            .inspect_gene_set_background(
                &GeneSetBackgroundSource::Report(Box::new(fg)),
                &GeneSetBackgroundSource::Report(Box::new(bg)),
            )
            .unwrap()
    }

    #[test]
    fn gene_set_background_exact_subset_is_stable_across_project_and_embedded_operands() {
        let mut engine = GentleEngine::new();
        let fg = panel("list", &["B", "A"]);
        let bg = panel("all", &["A", "B", "C"]);
        engine
            .upsert_gene_set_resolution_artifact(fg.clone())
            .unwrap();
        engine
            .upsert_gene_set_resolution_artifact(bg.clone())
            .unwrap();
        let before = serde_json::to_value(engine.state()).unwrap();
        let expected = inspect(fg, bg);
        assert_eq!(
            expected.context_comparison,
            GeneSetContextComparison::Matching
        );
        assert!(!expected.needs_review);
        let ids = expected.id_overlap.as_ref().unwrap();
        assert_eq!(ids.shared_gene_ids, ["A", "B"]);
        assert_eq!(ids.background_only_count, 1);
        assert!(ids.foreground_only_gene_ids.is_empty());
        let op = Operation::InspectGeneSetBackground {
            foreground: GeneSetBackgroundSource::ResolutionId("list".into()),
            background: GeneSetBackgroundSource::ResolutionId("all".into()),
        };
        let result = engine.apply(op).unwrap();
        assert_eq!(*result.gene_set_background.unwrap(), expected);
        assert_eq!(serde_json::to_value(engine.state()).unwrap(), before);
        assert_eq!(engine.history_summary().undo_count, 0);
    }

    #[test]
    fn gene_set_background_explains_lost_rows_without_inventing_aliases() {
        let mut fg = panel("list", &["A"]);
        fg.request = GeneSetRequest::ExplicitMembers {
            members: vec!["A".into(), "B".into()],
        };
        fg.requested_member_count = 2;
        let report = inspect(fg, panel("all", &["A"]));
        assert!(report.needs_review);
        assert!(report.foreground.duplicate_queries.is_empty());
        assert!(report.foreground.duplicate_gene_ids.is_empty());
        assert_eq!(
            report.foreground.issues,
            [GeneSetInputIssue::RequestRowDifference {
                requested: 2,
                retained: 1
            }]
        );
        let invalid = inspect(panel("list", &[" A"]), panel("all", &["A"]));
        assert!(invalid.id_overlap.unwrap().shared_gene_ids.is_empty());
        assert!(matches!(
            invalid.foreground.issues[0],
            GeneSetInputIssue::InvalidGeneId { row: 1, .. }
        ));
    }

    #[test]
    fn gene_set_background_retains_unresolved_missing_and_duplicate_evidence_on_both_sides() {
        let mut fg = panel("list", &["A", "B.2", "b.1", "NO_ID"]);
        fg.resolved_members[1].symbol = "same".into();
        fg.resolved_members[3].gene_id = None;
        fg.resolved_members[3].symbol = "C".into();
        let GeneSetRequest::ExplicitMembers { members } = &mut fg.request else {
            unreachable!()
        };
        members.extend([" A ".into(), "ambiguous".into()]);
        fg.requested_member_count += 2;
        fg.unresolved_members.push(GeneSetUnresolvedMember {
            query: "ambiguous".into(),
            reason: "two possible loci".into(),
            ..Default::default()
        });
        fg.unresolved_member_count = 1;
        let mut bg = panel("all", &["A", "A", "B.1", "C"]);
        bg.resolved_members[2].symbol = "same".into();
        bg.warnings.push("source warning".into());
        let report = inspect(fg, bg);
        assert!(report.needs_review);
        assert_eq!(report.foreground.duplicate_queries["A"], 2);
        assert!(report.foreground.duplicate_gene_ids.is_empty());
        assert_eq!(report.background.duplicate_gene_ids["A"], 2);
        assert_eq!(report.background.warnings, ["source warning"]);
        assert_eq!(
            report.foreground.unresolved_members[0].reason,
            "two possible loci"
        );
        assert!(
            report
                .foreground
                .issues
                .iter()
                .any(|issue| matches!(issue, GeneSetInputIssue::MissingGeneId { row: 4, .. }))
        );
        assert_eq!(report.ambiguous_symbols["same"].len(), 2);
        let overlap = report.id_overlap.unwrap();
        assert_eq!(overlap.shared_gene_ids, ["A"]);
        assert_eq!(overlap.foreground_only_gene_ids, ["B.2", "b.1"]);
        assert_eq!(overlap.background_only_count, 2);
    }

    #[test]
    fn gene_set_background_never_equates_conflicting_mixed_or_unknown_references() {
        let fg = panel("list", &["A"]);
        let bg = panel("all", &["A", "B"]);
        let digest = inspect(fg.clone(), bg.clone()).background.resolution_sha256;
        for field in [
            "taxon_id",
            "annotation_release",
            "assembly_accession",
            "symbol_namespace",
        ] {
            let mut other = bg.clone();
            let context = &mut other.biological_contexts.contexts[0];
            match field {
                "taxon_id" => context.taxon_id = Some("10090".into()),
                "annotation_release" => context.annotation_release = Some("2".into()),
                "assembly_accession" => context.assembly_accession = Some("test-assembly.2".into()),
                _ => context.symbol_namespace = Some("other".into()),
            }
            let checked = inspect(fg.clone(), other);
            assert_ne!(checked.background.resolution_sha256, digest);
            assert_eq!(
                checked.context_comparison,
                GeneSetContextComparison::Incompatible
            );
            assert!(checked.id_overlap.is_none() && checked.needs_review);
        }
        let mut mixed = bg.clone();
        mixed.biological_contexts.default_context_id = None;
        mixed.resolved_members[0].context_id = Some("all".into());
        mixed.resolved_members[1].context_id = Some("other".into());
        let unknown = inspect(fg.clone(), mixed.clone());
        assert!(matches!(
            unknown.background.issues[0],
            GeneSetInputIssue::InvalidContext { .. }
        ));
        assert!(unknown.id_overlap.is_none());
        mixed.biological_contexts.contexts.push(BiologicalContext {
            context_id: "other".into(),
            taxon_id: Some("10090".into()),
            ..Default::default()
        });
        let checked = inspect(fg, mixed);
        assert!(matches!(
            checked.background.issues[0],
            GeneSetInputIssue::MixedContexts { row: 2 }
        ));
        assert!(checked.id_overlap.is_none() && checked.needs_review);
    }

    #[test]
    fn gene_set_background_distinguishes_incomplete_context_empty_inputs_and_invalid_schema() {
        let mut fg = panel("list", &["A"]);
        fg.biological_contexts = Default::default();
        fg.genome_id = Some("catalog-only".into());
        let partial = inspect(fg.clone(), fg.clone());
        assert_eq!(
            partial.context_comparison,
            GeneSetContextComparison::Incomplete
        );
        assert_eq!(partial.id_overlap.unwrap().shared_gene_ids, ["A"]);
        assert!(partial.needs_review);
        let mut empty = panel("all", &[]);
        empty.resolved_member_count = 1;
        let invalid = inspect(panel("list", &["A"]), empty);
        assert!(invalid.needs_review);
        assert!(
            invalid
                .background
                .issues
                .contains(&GeneSetInputIssue::NoUsableGeneIds)
        );
        assert!(invalid.background.issues.iter().any(|i| matches!(
            i,
            GeneSetInputIssue::CountMismatch {
                declared: 1,
                observed: 0,
                ..
            }
        )));
        fg.schema = "wrong".into();
        let source = GeneSetBackgroundSource::Report(Box::new(fg));
        assert!(
            GentleEngine::new()
                .inspect_gene_set_background(&source, &source)
                .is_err()
        );
    }
}
