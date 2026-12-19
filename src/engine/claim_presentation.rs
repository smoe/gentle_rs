//! Shared presentation labels for existing project records and report components.
//!
//! This is not a wire contract, evidence validator or claim inference engine.
//! Callers supply the resolved typed record, not navigation labels or paths.

use super::{
    Arrangement, CONSTRUCT_CANDIDATE_SCHEMA, ConstructCandidate, ConstructReasoningGraph,
    Container, DESIGN_DECISION_NODE_SCHEMA, DESIGN_EVIDENCE_SCHEMA, DESIGN_FACT_SCHEMA,
    DOTPLOT_VIEW_SCHEMA, DesignDecisionNode, DesignEvidence, DesignFact, DotplotView,
    FEATURE_BED_EXPORT_REPORT_SCHEMA, LineageMacroInstance, LineageNode, MacroInstanceStatus,
    OperationRecord, RESTRICTION_CLONING_PCR_HANDOFF_REPORT_SCHEMA,
    RestrictionCloningPcrHandoffReport, SEQUENCE_ALIGNMENT_REPORT_SCHEMA,
    SEQUENCING_CONFIRMATION_REPORT_SCHEMA, SEQUENCING_TRACE_RECORD_SCHEMA, SequenceAlignmentReport,
    SequenceFeatureBedExportReport, SequencingConfirmationEvidenceKind,
    SequencingConfirmationReadResult, SequencingConfirmationReport, SequencingConfirmationStatus,
    SequencingConfirmationTargetResult, SequencingConfirmationTargetSpec,
    SequencingConfirmationVariantRow, SequencingTraceRecord,
};
use crate::dna_sequence::DNAsequence;
use gentle_protocol::{
    gel_image::{
        GEL_IMAGE_ANALYSIS_SCHEMA, GEL_IMAGE_SCHEMA, GelBandSizeEstimate, GelBandSizingStatus,
        GelImageAnalysisReport, GelImageRecord,
    },
    genomic_motif_evidence::{
        GENOMIC_MOTIF_EVIDENCE_SCHEMA, GenomicMotifEvidenceAvailability, GenomicMotifEvidenceReport,
    },
    molecular_workflow::{
        MolecularGraphClaimStatus, MolecularOperationProductGraph, MolecularProductBindingStatus,
    },
};

/// Presentation role, not an outcome, confidence level or execution authority.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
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
    /// Short neutral label for future presentation consumers.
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

/// A transient explanation of a record's role and the limits of that role.
/// Native statuses are kept separate from the badge; no status is inferred
/// from the absence of one. Record IDs and supporting evidence stay with the
/// supplied typed record for a later inspector.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct PresentationDescriptor {
    pub badge: PresentationBadge,
    pub establishes: &'static str,
    pub must_not_imply: &'static str,
    pub native_status: Option<&'static str>,
    pub native_evidence_class: Option<&'static str>,
}

impl PresentationDescriptor {
    fn new(
        badge: PresentationBadge,
        establishes: &'static str,
        must_not_imply: &'static str,
    ) -> Self {
        Self {
            badge,
            establishes,
            must_not_imply,
            native_status: None,
            native_evidence_class: None,
        }
    }

    fn unknown(reason: &'static str) -> Self {
        Self::new(
            PresentationBadge::Unknown,
            reason,
            "Experimental evidence, validation or execution.",
        )
    }

    fn with_status(mut self, status: &'static str) -> Self {
        self.native_status = Some(status);
        self
    }
}

impl Default for PresentationDescriptor {
    fn default() -> Self {
        Self::unknown("No resolved typed record has been classified.")
    }
}

/// Explicitly resolved inputs. Unknown also covers unsupported record families,
/// unresolved legacy navigation rows and missing mappings.
pub enum PresentationSubject<'a> {
    Sequence(&'a DNAsequence),
    LineageNode(&'a LineageNode),
    Container(&'a Container),
    Arrangement(&'a Arrangement),
    Operation(&'a OperationRecord),
    Macro(&'a LineageMacroInstance),
    RestrictionCloningHandoff(&'a RestrictionCloningPcrHandoffReport),
    MolecularNode {
        graph: &'a MolecularOperationProductGraph,
        node_id: &'a str,
    },
    Dotplot(&'a DotplotView),
    Alignment(&'a SequenceAlignmentReport),
    GenomicMotifEvidence(&'a GenomicMotifEvidenceReport),
    Trace(&'a SequencingTraceRecord),
    ConfirmationTargetSpec(&'a SequencingConfirmationTargetSpec),
    ConfirmationRead(&'a SequencingConfirmationReadResult),
    ConfirmationTarget(&'a SequencingConfirmationTargetResult),
    ConfirmationVariant(&'a SequencingConfirmationVariantRow),
    ConfirmationReport(&'a SequencingConfirmationReport),
    GelImage(&'a GelImageRecord),
    GelBand(&'a GelBandSizeEstimate),
    GelAnalysis(&'a GelImageAnalysisReport),
    DesignEvidence(&'a DesignEvidence),
    DesignFact(&'a DesignFact),
    DesignDecision(&'a DesignDecisionNode),
    ConstructCandidate(&'a ConstructCandidate),
    ConstructReasoning(&'a ConstructReasoningGraph),
    FeatureBedExport(&'a SequenceFeatureBedExportReport),
    Unknown,
}

fn identified(id: &str) -> bool {
    !id.trim().is_empty()
}

/// Classify a resolved object without mutating state, loading files, running
/// biology or using a navigation heuristic. Required identity/binding fields
/// gate specific labels, but this does not revalidate the underlying evidence.
pub fn describe(subject: PresentationSubject<'_>) -> PresentationDescriptor {
    use PresentationBadge::*;
    use PresentationDescriptor as Descriptor;

    match subject {
        PresentationSubject::Sequence(_) => Descriptor::new(
            Record,
            "Digital sequence record.",
            "Physical sample or verified clone.",
        ),
        PresentationSubject::LineageNode(node)
            if identified(&node.node_id) && identified(&node.seq_id) =>
        {
            Descriptor::new(
                Record,
                "Digital sequence provenance.",
                "Wet-lab transformation or success.",
            )
        }
        PresentationSubject::Container(container) if identified(&container.container_id) => {
            Descriptor::new(
                Record,
                "Declared container membership.",
                "Measured contents or physical co-location.",
            )
        }
        PresentationSubject::Arrangement(arrangement)
            if identified(&arrangement.arrangement_id) =>
        {
            Descriptor::new(
                Record,
                "Declared arrangement layout.",
                "Physical placement or sample identity.",
            )
        }
        PresentationSubject::Operation(record)
            if identified(&record.result.op_id) && identified(&record.run_id) =>
        {
            Descriptor::new(
                Record,
                "Software operation journal entry.",
                "Experimental execution or success.",
            )
        }
        PresentationSubject::Macro(record)
            if identified(&record.macro_instance_id) && identified(&record.run_id) =>
        {
            Descriptor::new(
                Record,
                "Recorded software macro execution attempt.",
                "Laboratory protocol execution.",
            )
            .with_status(match record.status {
                MacroInstanceStatus::Ok => "ok",
                MacroInstanceStatus::Failed => "failed",
                MacroInstanceStatus::Cancelled => "cancelled",
            })
        }
        PresentationSubject::RestrictionCloningHandoff(report)
            if report.schema == RESTRICTION_CLONING_PCR_HANDOFF_REPORT_SCHEMA
                && identified(&report.report_id) =>
        {
            Descriptor::new(
                Plan,
                "Saved restriction-cloning handoff.",
                "Performed PCR or ligation.",
            )
        }
        PresentationSubject::MolecularNode { graph, node_id } => {
            describe_molecular_node(graph, node_id)
        }
        PresentationSubject::Dotplot(report)
            if report.schema == DOTPLOT_VIEW_SCHEMA && identified(&report.dotplot_id) =>
        {
            Descriptor::new(
                Computed,
                "Stored sequence similarity calculation.",
                "Experimental observation or functional identity.",
            )
        }
        PresentationSubject::Alignment(report)
            if report.schema == SEQUENCE_ALIGNMENT_REPORT_SCHEMA
                && identified(&report.query_seq_id)
                && identified(&report.target_seq_id) =>
        {
            Descriptor::new(
                Computed,
                "Sequence alignment calculation.",
                "Measured sequence or experimental sample identity.",
            )
        }
        PresentationSubject::GenomicMotifEvidence(report)
            if report.schema == GENOMIC_MOTIF_EVIDENCE_SCHEMA && identified(&report.report_id) =>
        {
            let descriptor = if report.availability != GenomicMotifEvidenceAvailability::Available {
                Descriptor::unknown("The computed motif evidence source is unavailable.")
            } else {
                Descriptor::new(
                    Computed,
                    if report.query_complete && !report.truncated {
                        "Computed motif query result."
                    } else {
                        "Incomplete or truncated computed motif query result."
                    },
                    "In-vivo binding, regulation or absence outside the evaluated scope.",
                )
            };
            descriptor.with_status(report.availability.as_str())
        }
        PresentationSubject::Trace(trace)
            if trace.schema == SEQUENCING_TRACE_RECORD_SCHEMA
                && identified(&trace.trace_id)
                && !trace.called_bases.is_empty() =>
        {
            Descriptor::new(
                Observation,
                "Retained sequencing-trace source record.",
                "Verified acquisition, physical sample identity or construct confirmation.",
            )
        }
        PresentationSubject::ConfirmationTargetSpec(target) if identified(&target.target_id) => {
            Descriptor::new(
                Plan,
                "Requested confirmation target.",
                "Presence of the expected target.",
            )
        }
        PresentationSubject::ConfirmationRead(read) => describe_confirmation_read(read),
        PresentationSubject::ConfirmationTarget(target) => describe_confirmation_target(target),
        PresentationSubject::ConfirmationVariant(variant) => describe_confirmation_variant(variant),
        PresentationSubject::ConfirmationReport(report)
            if report.schema == SEQUENCING_CONFIRMATION_REPORT_SCHEMA
                && identified(&report.report_id)
                && identified(&report.expected_seq_id)
                && !report.targets.is_empty() =>
        {
            Descriptor::new(
                Assessment,
                "Overall assessment of the declared confirmation targets.",
                "Physical sample identity or confirmation beyond the reported targets.",
            )
            .with_status(report.overall_status.as_str())
        }
        PresentationSubject::GelImage(image)
            if image.descriptor.schema == GEL_IMAGE_SCHEMA
                && identified(&image.descriptor.image_id)
                && identified(&image.descriptor.sha256)
                && image.descriptor.byte_count > 0
                && !image.original_base64.is_empty() =>
        {
            Descriptor::new(
                Observation,
                "Image-source record with retained bytes and a declared digest.",
                "Verified bytes, acquisition, calibration or band identity.",
            )
        }
        PresentationSubject::GelBand(band) => describe_gel_band(band),
        PresentationSubject::GelAnalysis(report)
            if report.schema == GEL_IMAGE_ANALYSIS_SCHEMA
                && identified(&report.request.report_id)
                && report.image.schema == GEL_IMAGE_SCHEMA
                && identified(&report.image.image_id)
                && identified(&report.image.sha256)
                && report.request.image_id == report.image.image_id
                && report.request.image_sha256 == report.image.sha256 =>
        {
            Descriptor::new(
                Assessment,
                "Stored calibration-bound band sizing assessment.",
                "Construct identity or size beyond calibrated resolution.",
            )
        }
        PresentationSubject::DesignEvidence(evidence)
            if evidence.schema == DESIGN_EVIDENCE_SCHEMA && identified(&evidence.evidence_id) =>
        {
            let mut descriptor = Descriptor::new(
                Record,
                "Input to construct reasoning in its recorded evidence class.",
                "Direct experimental observation or independent scientific validation.",
            )
            .with_status(evidence.editable_status.as_str());
            descriptor.native_evidence_class = Some(evidence.evidence_class.as_str());
            descriptor
        }
        PresentationSubject::DesignFact(fact)
            if fact.schema == DESIGN_FACT_SCHEMA && identified(&fact.fact_id) =>
        {
            Descriptor::new(
                Computed,
                if fact.based_on_evidence_ids.is_empty() {
                    "Derived reasoning fact without recorded supporting evidence IDs."
                } else {
                    "Derived reasoning fact with recorded supporting evidence IDs."
                },
                "Direct observation or independent validation.",
            )
            .with_status(fact.editable_status.as_str())
        }
        PresentationSubject::DesignDecision(decision)
            if decision.schema == DESIGN_DECISION_NODE_SCHEMA
                && identified(&decision.decision_id) =>
        {
            Descriptor::new(
                Decision,
                "Recorded reasoning step.",
                "Execution or acceptance of the proposed construct.",
            )
            .with_status(decision.editable_status.as_str())
        }
        PresentationSubject::ConstructCandidate(candidate)
            if candidate.schema == CONSTRUCT_CANDIDATE_SCHEMA
                && identified(&candidate.candidate_id) =>
        {
            Descriptor::new(
                Plan,
                "Construct design candidate.",
                "Materialized or experimentally confirmed construct.",
            )
        }
        PresentationSubject::ConstructReasoning(_) => Descriptor::unknown(
            "Mixed reasoning graph; classify its evidence, facts, decisions and candidates separately.",
        ),
        PresentationSubject::FeatureBedExport(report)
            if report.schema == FEATURE_BED_EXPORT_REPORT_SCHEMA && identified(&report.seq_id) =>
        {
            Descriptor::new(
                Export,
                "Sequence-feature BED export report.",
                "Current file availability or new scientific evidence.",
            )
        }
        PresentationSubject::Unknown => Descriptor::default(),
        _ => Descriptor::unknown(
            "Required record identity, supported schema or source binding is missing.",
        ),
    }
}

fn describe_molecular_node(
    graph: &MolecularOperationProductGraph,
    node_id: &str,
) -> PresentationDescriptor {
    use PresentationBadge::*;
    use PresentationDescriptor as Descriptor;
    if graph.validate().is_err() {
        return Descriptor::unknown("The molecular workflow graph is invalid.");
    }
    let Some(node) = graph.nodes.iter().find(|node| node.id == node_id) else {
        return Descriptor::unknown("The requested molecular workflow node is unavailable.");
    };
    match node.claim_status {
        MolecularGraphClaimStatus::ProjectRecord => Descriptor::new(
            Record, "Declared project-record binding.", "Current record availability or material identity.",
        ),
        MolecularGraphClaimStatus::PlannedOperation | MolecularGraphClaimStatus::PlannedMechanismStep => Descriptor::new(
            Plan, "Planned operation or schematic mechanism step.", "Software or wet-lab execution.",
        ),
        MolecularGraphClaimStatus::IdealisedComputedState
            if node.product.as_ref().is_some_and(|product|
                product.binding_status == MolecularProductBindingStatus::PlannedPlaceholder) =>
        {
            Descriptor::new(
                Plan,
                "Planned product placeholder without a computed product binding.",
                "Computed product, physical material or experimental observation.",
            )
        }
        MolecularGraphClaimStatus::IdealisedComputedState => Descriptor::new(
            Computed, "Idealised or sequence-equivalent predicted state.", "Physical product or experimental observation.",
        ),
        MolecularGraphClaimStatus::ExecutedOperation => Descriptor::new(
            Record, "Workflow node marked as executed.", "Verified journal entry or experimental occurrence.",
        ),
        MolecularGraphClaimStatus::ExperimentalObservation => Descriptor::unknown(
            "Observation is declared, but the graph alone does not bind an observation-source record.",
        ),
    }.with_status(node.claim_status.label())
}

fn describe_confirmation_read(read: &SequencingConfirmationReadResult) -> PresentationDescriptor {
    // Trace-backed alignments are still computations, not the trace source itself.
    if !identified(&read.read_seq_id)
        || !confirmation_evidence_bound(
            read.evidence_kind,
            &read.evidence_id,
            read.trace_id.as_deref(),
        )
        || read.best_alignment.schema != SEQUENCE_ALIGNMENT_REPORT_SCHEMA
        || read.best_alignment.query_seq_id != read.evidence_id
        || !identified(&read.best_alignment.target_seq_id)
    {
        return PresentationDescriptor::unknown(
            "The confirmation read has no consistent stored alignment/evidence binding.",
        );
    }
    PresentationDescriptor::new(
        PresentationBadge::Computed,
        "Alignment and discrepancy calculation for a bound sequence or trace.",
        "Experimental acquisition or a construct-level verdict.",
    )
    .with_status(if read.usable { "usable" } else { "unusable" })
}

fn confirmation_evidence_bound(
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
    target: &SequencingConfirmationTargetResult,
) -> PresentationDescriptor {
    use SequencingConfirmationStatus::*;
    if !identified(&target.target_id) {
        return PresentationDescriptor::unknown("The confirmation target identity is missing.");
    }
    let has_required_ids = match target.status {
        Confirmed => target.support_read_ids.iter().any(|id| identified(id)),
        Contradicted => target
            .contradicting_read_ids
            .iter()
            .any(|id| identified(id)),
        InsufficientEvidence => true,
    };
    let descriptor = if has_required_ids {
        PresentationDescriptor::new(
            PresentationBadge::Assessment,
            "Stored assessment of one requested target.",
            "Whole-construct or physical sample validation.",
        )
    } else {
        PresentationDescriptor::unknown(
            "The recorded target outcome lacks the corresponding evidence IDs.",
        )
    };
    descriptor.with_status(target.status.as_str())
}

fn describe_confirmation_variant(
    variant: &SequencingConfirmationVariantRow,
) -> PresentationDescriptor {
    if !identified(&variant.variant_id) {
        return PresentationDescriptor::unknown("The confirmation variant identity is missing.");
    }
    let descriptor = if identified(&variant.read_seq_id)
        && confirmation_evidence_bound(
            variant.evidence_kind,
            &variant.evidence_id,
            variant.trace_id.as_deref(),
        ) {
        PresentationDescriptor::new(
            PresentationBadge::Assessment,
            "Stored interpretation of one sequence difference.",
            "Unqualified validation of the construct.",
        )
    } else if variant.status == SequencingConfirmationStatus::InsufficientEvidence
        && variant.evidence_id.is_empty()
        && variant.trace_id.is_none()
    {
        PresentationDescriptor::new(
            PresentationBadge::Assessment,
            "Stored insufficient-evidence assessment without a supporting observation ID.",
            "Absence of the expected variant or validation of the construct.",
        )
    } else {
        PresentationDescriptor::unknown(
            "The recorded variant outcome lacks a consistent evidence binding.",
        )
    };
    descriptor.with_status(variant.status.as_str())
}

fn describe_gel_band(band: &GelBandSizeEstimate) -> PresentationDescriptor {
    if !identified(&band.band_id) || !identified(&band.lane_id) {
        return PresentationDescriptor::unknown("The band or lane identity is missing.");
    }
    let status = match (band.status, band.estimated_size) {
        (GelBandSizingStatus::Interpolated, Some(size)) if size.is_finite() && size > 0.0 => {
            "interpolated"
        }
        (GelBandSizingStatus::OutsideCalibratedRange, None) => "outside_calibrated_range",
        _ => {
            return PresentationDescriptor::unknown(
                "The sizing status and stored estimate disagree.",
            );
        }
    };
    PresentationDescriptor::new(
        PresentationBadge::Assessment,
        "Stored band sizing assessment; size may be unavailable.",
        "Band molecular identity or construct validation.",
    )
    .with_status(status)
}

#[cfg(test)]
mod tests;
