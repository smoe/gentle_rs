//! Shared presentation labels for existing project records and report components.
//!
//! This is not a wire contract, evidence validator or claim inference engine.
//! Callers supply the resolved typed record, not navigation labels or paths.

use super::{
    Arrangement, ConstructCandidate, ConstructReasoningGraph, Container, DesignDecisionNode,
    DesignEvidence, DesignFact, DotplotView, LineageMacroInstance, LineageNode,
    MacroInstanceStatus, OperationRecord, RestrictionCloningPcrHandoffReport,
    SequenceAlignmentReport, SequenceFeatureBedExportReport, SequencingConfirmationEvidenceKind,
    SequencingConfirmationReadResult, SequencingConfirmationReport, SequencingConfirmationStatus,
    SequencingConfirmationTargetResult, SequencingConfirmationTargetSpec,
    SequencingConfirmationVariantRow, SequencingTraceRecord, CONSTRUCT_CANDIDATE_SCHEMA,
    DESIGN_DECISION_NODE_SCHEMA, DESIGN_EVIDENCE_SCHEMA, DESIGN_FACT_SCHEMA, DOTPLOT_VIEW_SCHEMA,
    FEATURE_BED_EXPORT_REPORT_SCHEMA, RESTRICTION_CLONING_PCR_HANDOFF_REPORT_SCHEMA,
    SEQUENCE_ALIGNMENT_REPORT_SCHEMA, SEQUENCING_CONFIRMATION_REPORT_SCHEMA,
    SEQUENCING_TRACE_RECORD_SCHEMA,
};
use crate::dna_sequence::DNAsequence;
use gentle_protocol::{
    gel_image::{
        GelBandSizeEstimate, GelBandSizingStatus, GelImageAnalysisReport, GelImageRecord,
        GEL_IMAGE_ANALYSIS_SCHEMA, GEL_IMAGE_SCHEMA,
    },
    genomic_motif_evidence::{
        GenomicMotifEvidenceAvailability, GenomicMotifEvidenceReport, GENOMIC_MOTIF_EVIDENCE_SCHEMA,
    },
    molecular_navigation::MolecularFocusAddress,
    molecular_workflow::{
        MolecularGraphClaimStatus, MolecularOperationProductGraph, MolecularProductBindingStatus,
    },
    PRESENTATION_DESCRIPTOR_SCHEMA,
};
pub use gentle_protocol::{
    PresentationBadge, PresentationClassificationBasis, PresentationDescriptor,
    PresentationElementAddress, PresentationElementKind,
};

/// Explicitly resolved inputs. Unknown also covers unsupported record families,
/// unresolved legacy navigation rows and missing mappings.
pub enum PresentationSubject<'a> {
    Sequence {
        record_id: &'a str,
        record: &'a DNAsequence,
    },
    LineageNode(&'a LineageNode),
    Container(&'a Container),
    Arrangement(&'a Arrangement),
    Operation(&'a OperationRecord),
    Macro(&'a LineageMacroInstance),
    RestrictionCloningHandoff(&'a RestrictionCloningPcrHandoffReport),
    MolecularNode {
        graph: &'a MolecularOperationProductGraph,
        node_id: &'a str,
        focus: Option<&'a MolecularFocusAddress>,
    },
    Dotplot(&'a DotplotView),
    Alignment(&'a SequenceAlignmentReport),
    GenomicMotifEvidence(&'a GenomicMotifEvidenceReport),
    Trace(&'a SequencingTraceRecord),
    ConfirmationTargetSpec {
        report_id: &'a str,
        target: &'a SequencingConfirmationTargetSpec,
    },
    ConfirmationTargetPlan {
        report_id: &'a str,
        target: &'a SequencingConfirmationTargetResult,
    },
    ConfirmationRead {
        report_id: &'a str,
        read: &'a SequencingConfirmationReadResult,
    },
    ConfirmationTarget {
        report_id: &'a str,
        target: &'a SequencingConfirmationTargetResult,
    },
    ConfirmationVariant {
        report_id: &'a str,
        variant: &'a SequencingConfirmationVariantRow,
    },
    ConfirmationReport(&'a SequencingConfirmationReport),
    GelImage(&'a GelImageRecord),
    GelBand {
        report_id: &'a str,
        band: &'a GelBandSizeEstimate,
    },
    GelAnalysis(&'a GelImageAnalysisReport),
    DesignEvidence {
        graph_id: &'a str,
        evidence: &'a DesignEvidence,
    },
    DesignFact {
        graph_id: &'a str,
        fact: &'a DesignFact,
    },
    DesignDecision {
        graph_id: &'a str,
        decision: &'a DesignDecisionNode,
    },
    ConstructCandidate {
        graph_id: &'a str,
        candidate: &'a ConstructCandidate,
    },
    ConstructReasoning(&'a ConstructReasoningGraph),
    FeatureBedExport(&'a SequenceFeatureBedExportReport),
    Unknown,
}

fn identified(id: &str) -> bool {
    !id.trim().is_empty()
}

fn address(kind: PresentationElementKind, record_id: &str) -> PresentationElementAddress {
    PresentationElementAddress::record(
        kind,
        if identified(record_id) {
            record_id
        } else {
            "unresolved"
        },
    )
}

fn component_address(
    kind: PresentationElementKind,
    record_id: &str,
    component_id: &str,
) -> PresentationElementAddress {
    let owner = if identified(record_id) {
        record_id
    } else {
        "unresolved"
    };
    if identified(component_id) {
        PresentationElementAddress::component(kind, owner, component_id)
    } else {
        PresentationElementAddress::record(kind, owner)
    }
}

fn descriptor(
    address: PresentationElementAddress,
    badge: PresentationBadge,
    rule_id: &str,
    explicit_fields: &[&str],
    establishes: &str,
    must_not_imply: &str,
) -> PresentationDescriptor {
    let source_kind = address.kind;
    let value = PresentationDescriptor {
        schema: PRESENTATION_DESCRIPTOR_SCHEMA.into(),
        address,
        badge,
        establishes: establishes.into(),
        must_not_imply: must_not_imply.into(),
        basis: PresentationClassificationBasis {
            rule_id: rule_id.into(),
            source_kind,
            explicit_fields: explicit_fields
                .iter()
                .map(|field| (*field).into())
                .collect(),
        },
        native_status: None,
        native_evidence_class: None,
    };
    debug_assert!(value.validate().is_ok());
    value
}

fn unknown(
    address: PresentationElementAddress,
    rule_id: &str,
    explicit_fields: &[&str],
    reason: &str,
) -> PresentationDescriptor {
    descriptor(
        address,
        PresentationBadge::Unknown,
        rule_id,
        explicit_fields,
        reason,
        "Experimental evidence, validation or execution.",
    )
}

fn with_status(mut descriptor: PresentationDescriptor, status: &str) -> PresentationDescriptor {
    descriptor.native_status = Some(status.into());
    descriptor
}

/// Classify a resolved object without mutating state, loading files, running
/// biology or using a navigation heuristic. Required identity/binding fields
/// gate specific labels, but this does not revalidate the underlying evidence.
pub fn describe(subject: PresentationSubject<'_>) -> PresentationDescriptor {
    use PresentationBadge::*;
    use PresentationElementKind as Kind;

    match subject {
        PresentationSubject::Sequence { record_id, record: _ } if identified(record_id) => descriptor(
            address(Kind::SequenceRecord, record_id), Record,
            "sequence_record.typed.v1", &["record_id", "sequence"],
            "Digital sequence record.", "Physical sample or verified clone.",
        ),
        PresentationSubject::LineageNode(node) if identified(&node.node_id) && identified(&node.seq_id) => descriptor(
            address(Kind::LineageNode, &node.node_id), Record,
            "lineage_node.explicit_ids.v1", &["node_id", "seq_id"],
            "Digital sequence provenance.", "Wet-lab transformation or success.",
        ),
        PresentationSubject::Container(value) if identified(&value.container_id) => descriptor(
            address(Kind::Container, &value.container_id), Record,
            "container.typed_record.v1", &["container_id", "members"],
            "Declared container membership.", "Measured contents or physical co-location.",
        ),
        PresentationSubject::Arrangement(value) if identified(&value.arrangement_id) => descriptor(
            address(Kind::Arrangement, &value.arrangement_id), Record,
            "arrangement.typed_record.v1", &["arrangement_id", "placements"],
            "Declared arrangement layout.", "Physical placement or sample identity.",
        ),
        PresentationSubject::Operation(value) if identified(&value.result.op_id) && identified(&value.run_id) => descriptor(
            address(Kind::OperationRecord, &value.result.op_id), Record,
            "operation_journal.explicit_ids.v1", &["result.op_id", "run_id"],
            "Software operation journal entry.", "Experimental execution or success.",
        ),
        PresentationSubject::Macro(value) if identified(&value.macro_instance_id) && identified(&value.run_id) => with_status(
            descriptor(address(Kind::MacroInstance, &value.macro_instance_id), Record,
                "macro_instance.explicit_ids.v1", &["macro_instance_id", "run_id", "status"],
                "Recorded software macro execution attempt.", "Laboratory protocol execution."),
            match value.status { MacroInstanceStatus::Ok => "ok", MacroInstanceStatus::Failed => "failed", MacroInstanceStatus::Cancelled => "cancelled" },
        ),
        PresentationSubject::RestrictionCloningHandoff(report)
            if report.schema == RESTRICTION_CLONING_PCR_HANDOFF_REPORT_SCHEMA && identified(&report.report_id) => descriptor(
                address(Kind::RestrictionCloningHandoff, &report.report_id), Plan,
                "restriction_cloning.saved_handoff.v1", &["schema", "report_id", "workflow_hints"],
                "Saved restriction-cloning handoff.", "Performed PCR or ligation.",
            ),
        PresentationSubject::MolecularNode { graph, node_id, focus } => describe_molecular_node(graph, node_id, focus),
        PresentationSubject::Dotplot(report) if report.schema == DOTPLOT_VIEW_SCHEMA && identified(&report.dotplot_id) => descriptor(
            address(Kind::Dotplot, &report.dotplot_id), Computed,
            "dotplot.stored_calculation.v1", &["schema", "dotplot_id", "payload"],
            "Stored sequence similarity calculation.", "Experimental observation or functional identity.",
        ),
        PresentationSubject::Alignment(report) if report.schema == SEQUENCE_ALIGNMENT_REPORT_SCHEMA
            && identified(&report.query_seq_id) && identified(&report.target_seq_id) => descriptor(
                component_address(Kind::SequenceAlignment, &report.target_seq_id, &report.query_seq_id), Computed,
                "sequence_alignment.explicit_inputs.v1", &["schema", "query_seq_id", "target_seq_id"],
                "Sequence alignment calculation.", "Measured sequence or experimental sample identity.",
            ),
        PresentationSubject::GenomicMotifEvidence(report)
            if report.schema == GENOMIC_MOTIF_EVIDENCE_SCHEMA && identified(&report.report_id) => {
                let a=address(Kind::GenomicMotifEvidence, &report.report_id);
                with_status(if report.availability != GenomicMotifEvidenceAvailability::Available {
                    unknown(a, "genomic_motif.availability.v1", &["schema", "report_id", "availability"], "The computed motif evidence source is unavailable.")
                } else {
                    descriptor(a, Computed, "genomic_motif.computed_query.v1",
                        &["schema", "report_id", "availability", "query_complete", "truncated"],
                        if report.query_complete && !report.truncated { "Computed motif query result." } else { "Incomplete or truncated computed motif query result." },
                        "In-vivo binding, regulation or absence outside the evaluated scope.")
                }, report.availability.as_str())
            }
        PresentationSubject::Trace(trace) if trace.schema == SEQUENCING_TRACE_RECORD_SCHEMA
            && identified(&trace.trace_id) && !trace.called_bases.is_empty() => descriptor(
                address(Kind::SequencingTrace, &trace.trace_id), Observation,
                "sequencing_trace.retained_source.v1", &["schema", "trace_id", "called_bases"],
                "Retained sequencing-trace source record.",
                "Verified acquisition, physical sample identity or construct confirmation.",
            ),
        PresentationSubject::ConfirmationTargetSpec { report_id, target } if identified(report_id) && identified(&target.target_id) => descriptor(
            component_address(Kind::SequencingConfirmationTargetSpec, report_id, &target.target_id), Plan,
            "sequencing_confirmation.target_spec.v1", &["report_id", "target_id", "target_kind"],
            "Requested confirmation target.", "Presence of the expected target.",
        ),
        PresentationSubject::ConfirmationTargetPlan { report_id, target } if identified(report_id) && identified(&target.target_id) => descriptor(
            component_address(Kind::SequencingConfirmationTargetSpec, report_id, &target.target_id), Plan,
            "sequencing_confirmation.stored_target_definition.v1",
            &["report_id", "target_id", "kind", "start_0based", "end_0based_exclusive", "junction_left_end_0based", "expected_bases", "baseline_bases", "required"],
            "Stored expected confirmation target.",
            "Presence of the target or a successful construct assessment.",
        ),
        PresentationSubject::ConfirmationRead { report_id, read } => describe_confirmation_read(report_id, read),
        PresentationSubject::ConfirmationTarget { report_id, target } => describe_confirmation_target(report_id, target),
        PresentationSubject::ConfirmationVariant { report_id, variant } => describe_confirmation_variant(report_id, variant),
        PresentationSubject::ConfirmationReport(report) if report.schema == SEQUENCING_CONFIRMATION_REPORT_SCHEMA
            && identified(&report.report_id) && identified(&report.expected_seq_id) && !report.targets.is_empty() => with_status(
                descriptor(address(Kind::SequencingConfirmationReport, &report.report_id), Assessment,
                    "sequencing_confirmation.overall_assessment.v1", &["schema", "report_id", "expected_seq_id", "targets", "overall_status"],
                    "Overall assessment of the declared confirmation targets.",
                    "Physical sample identity or confirmation beyond the reported targets."),
                report.overall_status.as_str(),
            ),
        PresentationSubject::GelImage(image) if image.descriptor.schema == GEL_IMAGE_SCHEMA
            && identified(&image.descriptor.image_id) && identified(&image.descriptor.sha256)
            && image.descriptor.byte_count > 0 && !image.original_base64.is_empty() => descriptor(
                address(Kind::GelImage, &image.descriptor.image_id), Observation,
                "gel_image.retained_bytes.v1", &["descriptor.schema", "descriptor.image_id", "descriptor.sha256", "descriptor.byte_count", "original_base64"],
                "Image-source record with retained bytes and a declared digest.",
                "Verified bytes, acquisition, calibration or band identity.",
            ),
        PresentationSubject::GelBand { report_id, band } => describe_gel_band(report_id, band),
        PresentationSubject::GelAnalysis(report) if report.schema == GEL_IMAGE_ANALYSIS_SCHEMA
            && identified(&report.request.report_id) && report.image.schema == GEL_IMAGE_SCHEMA
            && identified(&report.image.image_id) && identified(&report.image.sha256)
            && report.request.image_id == report.image.image_id && report.request.image_sha256 == report.image.sha256 => descriptor(
                address(Kind::GelAnalysis, &report.request.report_id), Assessment,
                "gel_analysis.calibration_bound.v1", &["schema", "request.report_id", "request.image_id", "request.image_sha256", "image.image_id", "image.sha256"],
                "Stored calibration-bound band sizing assessment.",
                "Construct identity or size beyond calibrated resolution.",
            ),
        PresentationSubject::DesignEvidence { graph_id, evidence } if identified(graph_id)
            && evidence.schema == DESIGN_EVIDENCE_SCHEMA && identified(&evidence.evidence_id) => {
                let mut d=with_status(descriptor(component_address(Kind::ConstructDesignEvidence, graph_id, &evidence.evidence_id), Record,
                    "construct_reasoning.evidence_input.v1", &["graph_id", "schema", "evidence_id", "evidence_class", "editable_status"],
                    "Input to construct reasoning in its recorded evidence class.",
                    "Direct experimental observation or independent scientific validation."), evidence.editable_status.as_str());
                d.native_evidence_class=Some(evidence.evidence_class.as_str().into()); d
            }
        PresentationSubject::DesignFact { graph_id, fact } if identified(graph_id)
            && fact.schema == DESIGN_FACT_SCHEMA && identified(&fact.fact_id) => with_status(
                descriptor(component_address(Kind::ConstructDesignFact, graph_id, &fact.fact_id), Computed,
                    "construct_reasoning.derived_fact.v1", &["graph_id", "schema", "fact_id", "based_on_evidence_ids", "editable_status"],
                    if fact.based_on_evidence_ids.is_empty() { "Derived reasoning fact without recorded supporting evidence IDs." } else { "Derived reasoning fact with recorded supporting evidence IDs." },
                    "Direct observation or independent validation."), fact.editable_status.as_str()),
        PresentationSubject::DesignDecision { graph_id, decision } if identified(graph_id)
            && decision.schema == DESIGN_DECISION_NODE_SCHEMA && identified(&decision.decision_id) => with_status(
                descriptor(component_address(Kind::ConstructDecision, graph_id, &decision.decision_id), Decision,
                    "construct_reasoning.decision.v1", &["graph_id", "schema", "decision_id", "editable_status"],
                    "Recorded reasoning step.", "Execution or acceptance of the proposed construct."), decision.editable_status.as_str()),
        PresentationSubject::ConstructCandidate { graph_id, candidate } if identified(graph_id)
            && candidate.schema == CONSTRUCT_CANDIDATE_SCHEMA && identified(&candidate.candidate_id) => descriptor(
                component_address(Kind::ConstructCandidate, graph_id, &candidate.candidate_id), Plan,
                "construct_reasoning.candidate.v1", &["graph_id", "schema", "candidate_id"],
                "Construct design candidate.", "Materialized or experimentally confirmed construct.",
            ),
        PresentationSubject::ConstructReasoning(graph) => unknown(
            address(Kind::ConstructReasoningGraph, &graph.graph_id), "construct_reasoning.mixed_graph.v1",
            &["graph_id", "evidence", "facts", "decisions", "candidates"],
            "Mixed reasoning graph; classify its evidence, facts, decisions and candidates separately."),
        PresentationSubject::FeatureBedExport(report) if report.schema == FEATURE_BED_EXPORT_REPORT_SCHEMA && identified(&report.seq_id) => descriptor(
            component_address(Kind::FeatureBedExport, &report.seq_id, "feature_bed_export"), Export,
            "feature_bed_export.report.v1", &["schema", "seq_id"],
            "Sequence-feature BED export report.", "Current file availability or new scientific evidence.",
        ),
        PresentationSubject::Unknown => unknown(
            address(Kind::Unsupported, "unresolved"), "unsupported_or_unresolved.v1", &["resolved_subject"],
            "No resolved typed record has been classified."),
        other => unknown(
            fallback_address(&other), "typed_subject.incomplete.v1", &["resolved_subject", "required_identity", "supported_schema", "source_binding"],
            "Required record identity, supported schema or source binding is missing."),
    }
}

fn fallback_address(subject: &PresentationSubject<'_>) -> PresentationElementAddress {
    use PresentationElementKind as Kind;
    match subject {
        PresentationSubject::Sequence { record_id, .. } => address(Kind::SequenceRecord, record_id),
        PresentationSubject::LineageNode(v) => address(Kind::LineageNode, &v.node_id),
        PresentationSubject::Container(v) => address(Kind::Container, &v.container_id),
        PresentationSubject::Arrangement(v) => address(Kind::Arrangement, &v.arrangement_id),
        PresentationSubject::Operation(v) => address(Kind::OperationRecord, &v.result.op_id),
        PresentationSubject::Macro(v) => address(Kind::MacroInstance, &v.macro_instance_id),
        PresentationSubject::RestrictionCloningHandoff(v) => {
            address(Kind::RestrictionCloningHandoff, &v.report_id)
        }
        PresentationSubject::MolecularNode {
            graph,
            node_id,
            focus,
        } => {
            let mut a = component_address(Kind::MolecularWorkflowNode, &graph.graph_id, node_id);
            if let Some(f) = focus {
                a = a.with_molecular_focus((*f).clone());
            }
            a
        }
        PresentationSubject::Dotplot(v) => address(Kind::Dotplot, &v.dotplot_id),
        PresentationSubject::Alignment(v) => {
            component_address(Kind::SequenceAlignment, &v.target_seq_id, &v.query_seq_id)
        }
        PresentationSubject::GenomicMotifEvidence(v) => {
            address(Kind::GenomicMotifEvidence, &v.report_id)
        }
        PresentationSubject::Trace(v) => address(Kind::SequencingTrace, &v.trace_id),
        PresentationSubject::ConfirmationTargetSpec { report_id, target } => component_address(
            Kind::SequencingConfirmationTargetSpec,
            report_id,
            &target.target_id,
        ),
        PresentationSubject::ConfirmationTargetPlan { report_id, target } => component_address(
            Kind::SequencingConfirmationTargetSpec,
            report_id,
            &target.target_id,
        ),
        PresentationSubject::ConfirmationRead { report_id, read } => component_address(
            Kind::SequencingConfirmationRead,
            report_id,
            &read.read_seq_id,
        ),
        PresentationSubject::ConfirmationTarget { report_id, target } => component_address(
            Kind::SequencingConfirmationTargetAssessment,
            report_id,
            &target.target_id,
        ),
        PresentationSubject::ConfirmationVariant { report_id, variant } => component_address(
            Kind::SequencingConfirmationVariantAssessment,
            report_id,
            &variant.variant_id,
        ),
        PresentationSubject::ConfirmationReport(v) => {
            address(Kind::SequencingConfirmationReport, &v.report_id)
        }
        PresentationSubject::GelImage(v) => address(Kind::GelImage, &v.descriptor.image_id),
        PresentationSubject::GelBand { report_id, band } => {
            component_address(Kind::GelBandSizeEstimate, report_id, &band.band_id)
        }
        PresentationSubject::GelAnalysis(v) => address(Kind::GelAnalysis, &v.request.report_id),
        PresentationSubject::DesignEvidence { graph_id, evidence } => component_address(
            Kind::ConstructDesignEvidence,
            graph_id,
            &evidence.evidence_id,
        ),
        PresentationSubject::DesignFact { graph_id, fact } => {
            component_address(Kind::ConstructDesignFact, graph_id, &fact.fact_id)
        }
        PresentationSubject::DesignDecision { graph_id, decision } => {
            component_address(Kind::ConstructDecision, graph_id, &decision.decision_id)
        }
        PresentationSubject::ConstructCandidate {
            graph_id,
            candidate,
        } => component_address(Kind::ConstructCandidate, graph_id, &candidate.candidate_id),
        PresentationSubject::ConstructReasoning(v) => {
            address(Kind::ConstructReasoningGraph, &v.graph_id)
        }
        PresentationSubject::FeatureBedExport(v) => {
            component_address(Kind::FeatureBedExport, &v.seq_id, "feature_bed_export")
        }
        PresentationSubject::Unknown => address(Kind::Unsupported, "unresolved"),
    }
}

fn describe_molecular_node(
    graph: &MolecularOperationProductGraph,
    node_id: &str,
    focus: Option<&MolecularFocusAddress>,
) -> PresentationDescriptor {
    use PresentationBadge::*;
    use PresentationElementKind as Kind;
    let mut a = component_address(Kind::MolecularWorkflowNode, &graph.graph_id, node_id);
    if let Some(value) = focus {
        a = a.with_molecular_focus(value.clone());
    }
    let fields = &[
        "graph.schema",
        "graph.graph_id",
        "node.id",
        "node.claim_status",
        "node.product.binding_status",
    ];
    if graph.validate().is_err() {
        return unknown(
            a,
            "molecular_workflow.invalid_graph.v1",
            fields,
            "The molecular workflow graph is invalid.",
        );
    }
    let Some(node) = graph.nodes.iter().find(|node| node.id == node_id) else {
        return unknown(
            a,
            "molecular_workflow.missing_node.v1",
            fields,
            "The requested molecular workflow node is unavailable.",
        );
    };
    let d = match node.claim_status {
        MolecularGraphClaimStatus::ProjectRecord => descriptor(a, Record,
            "molecular_workflow.project_record.v1", fields,
            "Declared project-record binding.", "Current record availability or material identity."),
        MolecularGraphClaimStatus::PlannedOperation | MolecularGraphClaimStatus::PlannedMechanismStep => descriptor(a, Plan,
            "molecular_workflow.planned_node.v1", fields,
            "Planned operation or schematic mechanism step.", "Software or wet-lab execution."),
        MolecularGraphClaimStatus::IdealisedComputedState
            if node.product.as_ref().is_some_and(|product| product.binding_status == MolecularProductBindingStatus::PlannedPlaceholder) => descriptor(a, Plan,
                "molecular_workflow.planned_placeholder.v1", fields,
                "Planned product placeholder without a computed product binding.",
                "Computed product, physical material or experimental observation."),
        MolecularGraphClaimStatus::IdealisedComputedState => descriptor(a, Computed,
            "molecular_workflow.computed_state.v1", fields,
            "Idealised or sequence-equivalent predicted state.", "Physical product or experimental observation."),
        MolecularGraphClaimStatus::ExecutedOperation => descriptor(a, Record,
            "molecular_workflow.executed_marker.v1", fields,
            "Workflow node marked as executed.", "Verified journal entry or experimental occurrence."),
        MolecularGraphClaimStatus::ExperimentalObservation => unknown(a,
            "molecular_workflow.unbound_observation.v1", fields,
            "Observation is declared, but the graph alone does not bind an observation-source record."),
    };
    with_status(d, node.claim_status.label())
}

fn describe_confirmation_read(
    report_id: &str,
    read: &SequencingConfirmationReadResult,
) -> PresentationDescriptor {
    use PresentationElementKind as Kind;
    let a = component_address(
        Kind::SequencingConfirmationRead,
        report_id,
        &read.read_seq_id,
    );
    let fields = &[
        "report_id",
        "read_seq_id",
        "evidence_kind",
        "evidence_id",
        "trace_id",
        "best_alignment.schema",
        "best_alignment.query_seq_id",
        "best_alignment.target_seq_id",
        "usable",
    ];
    if !identified(report_id)
        || !identified(&read.read_seq_id)
        || !confirmation_evidence_bound(
            read.evidence_kind,
            &read.evidence_id,
            read.trace_id.as_deref(),
        )
        || read.best_alignment.schema != SEQUENCE_ALIGNMENT_REPORT_SCHEMA
        || read.best_alignment.query_seq_id != read.evidence_id
        || !identified(&read.best_alignment.target_seq_id)
    {
        return unknown(
            a,
            "sequencing_confirmation.inconsistent_read_binding.v1",
            fields,
            "The confirmation read has no consistent stored alignment/evidence binding.",
        );
    }
    with_status(
        descriptor(
            a,
            PresentationBadge::Computed,
            "sequencing_confirmation.bound_alignment.v1",
            fields,
            "Alignment and discrepancy calculation for a bound sequence or trace.",
            "Experimental acquisition or a construct-level verdict.",
        ),
        if read.usable { "usable" } else { "unusable" },
    )
}

pub(crate) fn confirmation_evidence_bound(
    kind: SequencingConfirmationEvidenceKind,
    evidence_id: &str,
    trace_id: Option<&str>,
) -> bool {
    identified(evidence_id)
        && match kind {
            SequencingConfirmationEvidenceKind::Sequence => trace_id.is_none(),
            SequencingConfirmationEvidenceKind::Trace => trace_id == Some(evidence_id),
        }
}

fn describe_confirmation_target(
    report_id: &str,
    target: &SequencingConfirmationTargetResult,
) -> PresentationDescriptor {
    use PresentationElementKind as Kind;
    use SequencingConfirmationStatus::*;
    let a = component_address(
        Kind::SequencingConfirmationTargetAssessment,
        report_id,
        &target.target_id,
    );
    let fields = &[
        "report_id",
        "target_id",
        "status",
        "support_read_ids",
        "contradicting_read_ids",
    ];
    if !identified(report_id) || !identified(&target.target_id) {
        return unknown(
            a,
            "sequencing_confirmation.missing_target_identity.v1",
            fields,
            "The confirmation target identity is missing.",
        );
    }
    let has_required_ids = match target.status {
        Confirmed => target.support_read_ids.iter().any(|id| identified(id)),
        Contradicted => target
            .contradicting_read_ids
            .iter()
            .any(|id| identified(id)),
        InsufficientEvidence => true,
    };
    let d = if has_required_ids {
        descriptor(
            a,
            PresentationBadge::Assessment,
            "sequencing_confirmation.target_assessment.v1",
            fields,
            "Stored assessment of one requested target.",
            "Whole-construct or physical sample validation.",
        )
    } else {
        unknown(
            a,
            "sequencing_confirmation.unbound_target_outcome.v1",
            fields,
            "The recorded target outcome lacks the corresponding evidence IDs.",
        )
    };
    with_status(d, target.status.as_str())
}

fn describe_confirmation_variant(
    report_id: &str,
    variant: &SequencingConfirmationVariantRow,
) -> PresentationDescriptor {
    use PresentationElementKind as Kind;
    let a = component_address(
        Kind::SequencingConfirmationVariantAssessment,
        report_id,
        &variant.variant_id,
    );
    let fields = &[
        "report_id",
        "variant_id",
        "status",
        "read_seq_id",
        "evidence_kind",
        "evidence_id",
        "trace_id",
    ];
    if !identified(report_id) || !identified(&variant.variant_id) {
        return unknown(
            a,
            "sequencing_confirmation.missing_variant_identity.v1",
            fields,
            "The confirmation variant identity is missing.",
        );
    }
    let d = if identified(&variant.read_seq_id)
        && confirmation_evidence_bound(
            variant.evidence_kind,
            &variant.evidence_id,
            variant.trace_id.as_deref(),
        ) {
        descriptor(
            a,
            PresentationBadge::Assessment,
            "sequencing_confirmation.bound_variant_assessment.v1",
            fields,
            "Stored interpretation of one sequence difference.",
            "Unqualified validation of the construct.",
        )
    } else if variant.status == SequencingConfirmationStatus::InsufficientEvidence
        && variant.evidence_id.is_empty()
        && variant.trace_id.is_none()
    {
        descriptor(
            a,
            PresentationBadge::Assessment,
            "sequencing_confirmation.insufficient_variant_evidence.v1",
            fields,
            "Stored insufficient-evidence assessment without a supporting observation ID.",
            "Absence of the expected variant or validation of the construct.",
        )
    } else {
        unknown(
            a,
            "sequencing_confirmation.inconsistent_variant_binding.v1",
            fields,
            "The recorded variant outcome lacks a consistent evidence binding.",
        )
    };
    with_status(d, variant.status.as_str())
}

fn describe_gel_band(report_id: &str, band: &GelBandSizeEstimate) -> PresentationDescriptor {
    use PresentationElementKind as Kind;
    let a = component_address(Kind::GelBandSizeEstimate, report_id, &band.band_id);
    let fields = &[
        "report_id",
        "band_id",
        "lane_id",
        "status",
        "estimated_size",
    ];
    if !identified(report_id) || !identified(&band.band_id) || !identified(&band.lane_id) {
        return unknown(
            a,
            "gel_band.missing_identity.v1",
            fields,
            "The band or lane identity is missing.",
        );
    }
    let status = match (band.status, band.estimated_size) {
        (GelBandSizingStatus::Interpolated, Some(size)) if size.is_finite() && size > 0.0 => {
            "interpolated"
        }
        (GelBandSizingStatus::OutsideCalibratedRange, None) => "outside_calibrated_range",
        _ => {
            return unknown(
                a,
                "gel_band.inconsistent_sizing.v1",
                fields,
                "The sizing status and stored estimate disagree.",
            )
        }
    };
    with_status(
        descriptor(
            a,
            PresentationBadge::Assessment,
            "gel_band.sizing_assessment.v1",
            fields,
            "Stored band sizing assessment; size may be unavailable.",
            "Band molecular identity or construct validation.",
        ),
        status,
    )
}

#[cfg(test)]
mod tests;
