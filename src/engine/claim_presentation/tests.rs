//! Synthetic regressions for typed, non-authorizing presentation labels.

use super::*;
use crate::engine::{
    EditableStatus, EvidenceClass, GentleEngine, ProjectState, SequencingConfirmationStatus,
};
use gentle_protocol::{
    gel_image::GelImagePoint,
    molecular_navigation::{
        MolecularFocusAddress, MolecularFocusElement, MOLECULAR_FOCUS_ADDRESS_SCHEMA,
    },
    molecular_workflow::{
        MolecularGraphNodeKind, MolecularOperationProductNode, MolecularProductBindingStatus,
        MolecularProductDescriptor, MOLECULAR_OPERATION_PRODUCT_GRAPH_SCHEMA,
    },
};

#[test]
fn claim_presentation_unknown_is_the_default_and_labels_are_distinct() {
    use PresentationBadge::*;
    assert_eq!(PresentationBadge::default(), Unknown);
    let unknown = describe(PresentationSubject::Unknown);
    assert_eq!(unknown.badge, Unknown);
    assert_eq!(unknown.address.kind, PresentationElementKind::Unsupported);
    unknown.validate().unwrap();
    assert_eq!(
        [
            Record,
            Plan,
            Computed,
            Observation,
            Assessment,
            Decision,
            Export,
            Unknown
        ]
        .map(PresentationBadge::label),
        [
            "Record",
            "Plan",
            "Computed",
            "Observation",
            "Assessment",
            "Decision",
            "Export",
            "Unknown"
        ]
    );
    assert_eq!(
        describe(PresentationSubject::Macro(&LineageMacroInstance::default())).badge,
        Unknown
    );
}

#[test]
fn claim_presentation_software_receipts_and_handoffs_do_not_imply_wet_lab_execution() {
    let record = LineageMacroInstance {
        macro_instance_id: "native-run".into(),
        run_id: "run".into(),
        status: MacroInstanceStatus::Cancelled,
        ..Default::default()
    };
    let descriptor = describe(PresentationSubject::Macro(&record));
    assert_eq!(descriptor.badge, PresentationBadge::Record);
    assert_eq!(descriptor.native_status, Some("cancelled".into()));
    let handoff = RestrictionCloningPcrHandoffReport {
        schema: RESTRICTION_CLONING_PCR_HANDOFF_REPORT_SCHEMA.into(),
        report_id: "performed-pcr".into(),
        workflow_hints: Default::default(),
        ..Default::default()
    };
    assert_eq!(
        describe(PresentationSubject::RestrictionCloningHandoff(&handoff)).badge,
        PresentationBadge::Plan
    );
    let dotplot = DotplotView {
        schema: DOTPLOT_VIEW_SCHEMA.into(),
        dotplot_id: "experimental".into(),
        ..Default::default()
    };
    assert_eq!(
        describe(PresentationSubject::Dotplot(&dotplot)).badge,
        PresentationBadge::Computed
    );
}

fn molecular_graph() -> MolecularOperationProductGraph {
    use MolecularGraphClaimStatus::*;
    use MolecularGraphNodeKind::*;
    use MolecularProductBindingStatus::*;
    let node = |id: &str, kind, claim_status, product| MolecularOperationProductNode {
        id: id.into(),
        label: "Experiment confirmed".into(),
        kind,
        claim_status,
        product,
        ..Default::default()
    };
    let product = |binding_status, id: &str| {
        Some(MolecularProductDescriptor {
            binding_status,
            record_id: Some(id.into()),
            ..Default::default()
        })
    };
    MolecularOperationProductGraph {
        schema: MOLECULAR_OPERATION_PRODUCT_GRAPH_SCHEMA.into(),
        graph_id: "synthetic-handoff".into(),
        title: "Synthetic navigation example".into(),
        nodes: vec![
            node(
                "observation-looking-plan",
                Operation,
                PlannedOperation,
                None,
            ),
            node("schematic", Operation, PlannedMechanismStep, None),
            node("executed", Operation, ExecutedOperation, None),
            node(
                "product-template",
                Product,
                ProjectRecord,
                product(DirectProjectRecord, "tpl"),
            ),
            node(
                "product-preview",
                Product,
                IdealisedComputedState,
                product(SequenceEquivalentPreview, "amplicon"),
            ),
            node(
                "declared-observation",
                Product,
                ExperimentalObservation,
                product(DirectProjectRecord, "claimed"),
            ),
            node(
                "planned-fragment",
                Product,
                IdealisedComputedState,
                Some(MolecularProductDescriptor {
                    binding_status: PlannedPlaceholder,
                    ..Default::default()
                }),
            ),
        ],
        ..Default::default()
    }
}

#[test]
fn claim_presentation_resolves_workflow_nodes_without_inheriting_names_or_claims() {
    use PresentationBadge::*;
    let mut graph = molecular_graph();
    assert!(graph.validate().is_ok());
    for (node_id, badge) in [
        ("observation-looking-plan", Plan),
        ("schematic", Plan),
        ("executed", Record),
        ("product-template", Record),
        ("product-preview", Computed),
        ("planned-fragment", Plan),
        ("declared-observation", Unknown),
        ("analysis:sequencing_confirmation:missing", Unknown),
    ] {
        let descriptor = describe(PresentationSubject::MolecularNode {
            graph: &graph,
            node_id,
            focus: None,
        });
        assert_eq!(descriptor.badge, badge, "{node_id}");
    }
    let before = describe(PresentationSubject::MolecularNode {
        graph: &graph,
        node_id: "product-preview",
        focus: None,
    });
    graph.nodes[4].label = "Observed and confirmed physical product".into();
    graph.nodes.reverse();
    assert_eq!(
        describe(PresentationSubject::MolecularNode {
            graph: &graph,
            node_id: "product-preview",
            focus: None,
        }),
        before
    );
    // A missing declared binding must not acquire a badge.
    graph
        .nodes
        .iter_mut()
        .find(|node| node.id == "product-preview")
        .unwrap()
        .product
        .as_mut()
        .unwrap()
        .record_id = None;
    assert_eq!(
        describe(PresentationSubject::MolecularNode {
            graph: &graph,
            node_id: "product-preview",
            focus: None,
        })
        .badge,
        Unknown
    );
}

#[test]
fn claim_presentation_reuses_the_verified_molecular_focus_address() {
    let graph = molecular_graph();
    let focus = MolecularFocusAddress {
        schema: MOLECULAR_FOCUS_ADDRESS_SCHEMA.into(),
        handoff_id: "handoff-1".into(),
        graph_id: graph.graph_id.clone(),
        binding_id: "binding-1".into(),
        element: MolecularFocusElement::WorkflowNode {
            node_id: "product-preview".into(),
        },
    };
    let descriptor = describe(PresentationSubject::MolecularNode {
        graph: &graph,
        node_id: "product-preview",
        focus: Some(&focus),
    });
    assert_eq!(descriptor.badge, PresentationBadge::Computed);
    assert_eq!(descriptor.address.molecular_focus.as_ref(), Some(&focus));
    assert_eq!(
        descriptor.address.component_id.as_deref(),
        Some("product-preview")
    );
    descriptor.validate().unwrap();
}

#[test]
fn claim_presentation_legacy_default_does_not_create_an_observation() {
    let mut graph = molecular_graph();
    let mut legacy = serde_json::to_value(&graph.nodes[3]).unwrap();
    legacy.as_object_mut().unwrap().remove("claim_status");
    graph.nodes[3] = serde_json::from_value(legacy).unwrap();
    let result = describe(PresentationSubject::MolecularNode {
        graph: &graph,
        node_id: "product-template",
        focus: None,
    });
    assert_eq!(result.badge, PresentationBadge::Record);
    assert!(result.must_not_imply.contains("material identity"));
}

#[test]
fn claim_presentation_separates_confirmation_targets_computations_sources_and_verdicts() {
    use PresentationBadge::*;
    let spec = SequencingConfirmationTargetSpec {
        target_id: "junction".into(),
        label: "Confirmed".into(),
        ..Default::default()
    };
    let mut read = SequencingConfirmationReadResult {
        evidence_kind: SequencingConfirmationEvidenceKind::Sequence,
        evidence_id: "synthetic".into(),
        read_seq_id: "synthetic".into(),
        usable: true,
        best_alignment: SequenceAlignmentReport {
            schema: SEQUENCE_ALIGNMENT_REPORT_SCHEMA.into(),
            query_seq_id: "synthetic".into(),
            target_seq_id: "expected".into(),
            ..Default::default()
        },
        confirmed_target_ids: vec![spec.target_id.clone()],
        ..Default::default()
    };
    let target = SequencingConfirmationTargetResult {
        target_id: spec.target_id.clone(),
        status: SequencingConfirmationStatus::InsufficientEvidence,
        ..Default::default()
    };
    let report = SequencingConfirmationReport {
        schema: SEQUENCING_CONFIRMATION_REPORT_SCHEMA.into(),
        report_id: "synthetic-report".into(),
        expected_seq_id: "expected".into(),
        overall_status: SequencingConfirmationStatus::InsufficientEvidence,
        target_count: 1,
        targets: vec![target],
        reads: vec![read.clone()],
        ..Default::default()
    };
    assert_eq!(
        describe(PresentationSubject::ConfirmationTargetSpec {
            report_id: &report.report_id,
            target: &spec
        })
        .badge,
        Plan
    );
    assert_eq!(
        describe(PresentationSubject::ConfirmationRead {
            report_id: &report.report_id,
            read: &report.reads[0]
        })
        .badge,
        Computed
    );
    let target_plan = describe(PresentationSubject::ConfirmationTargetPlan {
        report_id: &report.report_id,
        target: &report.targets[0],
    });
    let target_assessment = describe(PresentationSubject::ConfirmationTarget {
        report_id: &report.report_id,
        target: &report.targets[0],
    });
    assert_eq!(target_plan.badge, Plan);
    assert_eq!(target_assessment.badge, Assessment);
    assert_ne!(target_plan.address.kind, target_assessment.address.kind);
    for descriptor in [
        describe(PresentationSubject::ConfirmationReport(&report)),
        target_assessment,
    ] {
        assert_eq!(descriptor.badge, Assessment);
        assert_eq!(
            descriptor.native_status,
            Some("insufficient_evidence".into())
        );
        descriptor.validate().unwrap();
    }
    let trace = SequencingTraceRecord {
        schema: SEQUENCING_TRACE_RECORD_SCHEMA.into(),
        trace_id: "trace".into(),
        called_bases: "ACGT".into(),
        source_path: "synthetic.ab1".into(),
        ..Default::default()
    };
    assert_eq!(
        describe(PresentationSubject::Trace(&trace)).badge,
        Observation
    );
    assert_eq!(
        describe(PresentationSubject::Alignment(&read.best_alignment)).badge,
        Computed
    );
    read.evidence_kind = SequencingConfirmationEvidenceKind::Trace;
    read.evidence_id = trace.trace_id.clone();
    // Declaring a trace kind without a trace binding does not establish evidence.
    assert_eq!(
        describe(PresentationSubject::ConfirmationRead {
            report_id: "synthetic-report",
            read: &read
        })
        .badge,
        Unknown
    );
    read.trace_id = Some(trace.trace_id);
    read.best_alignment.query_seq_id = read.evidence_id.clone();
    read.usable = false;
    let descriptor = describe(PresentationSubject::ConfirmationRead {
        report_id: "synthetic-report",
        read: &read,
    });
    assert_eq!(descriptor.badge, Computed);
    assert_eq!(descriptor.native_status, Some("unusable".into()));
    read.best_alignment.schema.clear();
    assert_eq!(
        describe(PresentationSubject::ConfirmationRead {
            report_id: "synthetic-report",
            read: &read
        })
        .badge,
        Unknown
    );
    assert_eq!(
        describe(PresentationSubject::Trace(&SequencingTraceRecord::default())).badge,
        Unknown
    );
}

#[test]
fn claim_presentation_missing_evidence_is_not_a_positive_or_negative_verdict() {
    use PresentationBadge::*;
    use SequencingConfirmationStatus::*;
    let mut target = SequencingConfirmationTargetResult {
        target_id: "target".into(),
        status: Confirmed,
        ..Default::default()
    };
    assert_eq!(
        describe(PresentationSubject::ConfirmationTarget {
            report_id: "target-report",
            target: &target
        })
        .badge,
        Unknown
    );
    target.support_read_ids.push("read".into());
    assert_eq!(
        describe(PresentationSubject::ConfirmationTarget {
            report_id: "target-report",
            target: &target
        })
        .badge,
        Assessment
    );
    target.status = Contradicted;
    assert_eq!(
        describe(PresentationSubject::ConfirmationTarget {
            report_id: "target-report",
            target: &target
        })
        .badge,
        Unknown
    );

    let mut variant = SequencingConfirmationVariantRow {
        variant_id: "expected-edit".into(),
        status: InsufficientEvidence,
        ..Default::default()
    };
    let missing = describe(PresentationSubject::ConfirmationVariant {
        report_id: "variant-report",
        variant: &variant,
    });
    assert_eq!(missing.badge, Assessment);
    assert_eq!(missing.native_status, Some("insufficient_evidence".into()));
    variant.status = Confirmed;
    assert_eq!(
        describe(PresentationSubject::ConfirmationVariant {
            report_id: "variant-report",
            variant: &variant
        })
        .badge,
        Unknown
    );
    variant.evidence_id = "synthetic".into();
    variant.read_seq_id = "synthetic".into();
    assert_eq!(
        describe(PresentationSubject::ConfirmationVariant {
            report_id: "variant-report",
            variant: &variant
        })
        .badge,
        Assessment
    );
}

#[test]
fn claim_presentation_gel_source_is_distinct_from_sizing_assessment() {
    let mut png = std::io::Cursor::new(Vec::new());
    image::DynamicImage::new_luma8(2, 2)
        .write_to(&mut png, image::ImageFormat::Png)
        .unwrap();
    let mut source =
        crate::gel_image::import_gel_image_bytes("synthetic", "fixture.png", png.get_ref(), None)
            .unwrap();
    assert_eq!(
        describe(PresentationSubject::GelImage(&source)).badge,
        PresentationBadge::Observation
    );
    let mut band = GelBandSizeEstimate {
        band_id: "band".into(),
        lane_id: "lane".into(),
        label: "Confirmed construct".into(),
        center: GelImagePoint { x: 0.0, y: 1.0 },
        status: GelBandSizingStatus::OutsideCalibratedRange,
        estimated_size: None,
        reference_band_ids: vec![],
        localization_size_bounds: None,
        warnings: vec![],
    };
    let descriptor = describe(PresentationSubject::GelBand {
        report_id: "gel-report",
        band: &band,
    });
    assert_eq!(descriptor.badge, PresentationBadge::Assessment);
    assert_eq!(
        descriptor.native_status,
        Some("outside_calibrated_range".into())
    );
    band.estimated_size = Some(25.0);
    assert_eq!(
        describe(PresentationSubject::GelBand {
            report_id: "gel-report",
            band: &band
        })
        .badge,
        PresentationBadge::Unknown
    );
    source.original_base64.clear();
    assert_eq!(
        describe(PresentationSubject::GelImage(&source)).badge,
        PresentationBadge::Unknown
    );
}

#[test]
fn claim_presentation_reasoning_preserves_local_roles_and_editorial_status() {
    use PresentationBadge::*;
    let mut reasoning = ConstructReasoningGraph {
        graph_id: "confirmed".into(),
        evidence: vec![DesignEvidence {
            evidence_id: "observed".into(),
            label: "Experimentally verified".into(),
            evidence_class: EvidenceClass::UserOverride,
            editable_status: EditableStatus::Accepted,
            ..Default::default()
        }],
        facts: vec![DesignFact {
            fact_id: "validated".into(),
            based_on_evidence_ids: vec!["observed".into()],
            ..Default::default()
        }],
        decisions: vec![DesignDecisionNode {
            decision_id: "performed".into(),
            editable_status: EditableStatus::Accepted,
            ..Default::default()
        }],
        candidates: vec![ConstructCandidate {
            candidate_id: "material".into(),
            title: "Confirmed clone".into(),
            ..Default::default()
        }],
        ..Default::default()
    };
    assert_eq!(
        describe(PresentationSubject::ConstructReasoning(&reasoning)).badge,
        Unknown
    );
    let evidence = describe(PresentationSubject::DesignEvidence {
        graph_id: &reasoning.graph_id,
        evidence: &reasoning.evidence[0],
    });
    assert_eq!(evidence.badge, Record);
    assert_eq!(evidence.native_status, Some("accepted".into()));
    assert_eq!(evidence.native_evidence_class, Some("user_override".into()));
    assert_eq!(evidence.address.record_id, reasoning.graph_id);
    assert_eq!(evidence.address.component_id.as_deref(), Some("observed"));
    evidence.validate().unwrap();
    reasoning.evidence[0].evidence_class = EvidenceClass::HardFact;
    assert_eq!(
        describe(PresentationSubject::DesignEvidence {
            graph_id: &reasoning.graph_id,
            evidence: &reasoning.evidence[0]
        })
        .badge,
        Record
    );
    let fact = describe(PresentationSubject::DesignFact {
        graph_id: &reasoning.graph_id,
        fact: &reasoning.facts[0],
    });
    let decision = describe(PresentationSubject::DesignDecision {
        graph_id: &reasoning.graph_id,
        decision: &reasoning.decisions[0],
    });
    assert_eq!(fact.badge, Computed);
    assert_eq!(decision.badge, Decision);
    assert_ne!(evidence.address, fact.address);
    assert_ne!(fact.address, decision.address);
    fact.validate().unwrap();
    decision.validate().unwrap();
    assert_eq!(
        describe(PresentationSubject::ConstructCandidate {
            graph_id: &reasoning.graph_id,
            candidate: &reasoning.candidates[0]
        })
        .badge,
        Plan
    );
    reasoning.candidates[0].schema = "future.unknown".into();
    assert_eq!(
        describe(PresentationSubject::ConstructCandidate {
            graph_id: &reasoning.graph_id,
            candidate: &reasoning.candidates[0]
        })
        .badge,
        Unknown
    );
}

#[test]
fn claim_presentation_handles_unavailable_queries_and_export_reports_without_accessing_files() {
    use PresentationBadge::*;
    let mut motif = GenomicMotifEvidenceReport {
        schema: GENOMIC_MOTIF_EVIDENCE_SCHEMA.into(),
        report_id: "observed binding".into(),
        ..Default::default()
    };
    let unavailable = describe(PresentationSubject::GenomicMotifEvidence(&motif));
    assert_eq!(unavailable.badge, Unknown);
    assert_eq!(
        unavailable.native_status,
        Some("package_not_configured".into())
    );
    motif.availability = GenomicMotifEvidenceAvailability::Available;
    motif.truncated = true;
    let partial = describe(PresentationSubject::GenomicMotifEvidence(&motif));
    assert_eq!(partial.badge, Computed);
    assert!(partial.establishes.contains("truncated"));
    let mut export = SequenceFeatureBedExportReport {
        schema: FEATURE_BED_EXPORT_REPORT_SCHEMA.into(),
        seq_id: "synthetic".into(),
        path: "not-a-real-experimental-observation.ab1".into(),
        ..Default::default()
    };
    let before = describe(PresentationSubject::FeatureBedExport(&export));
    assert_eq!(before.badge, Export);
    export.path = "not-a-real-plan.svg".into();
    assert_eq!(
        describe(PresentationSubject::FeatureBedExport(&export)),
        before
    );
}

#[test]
fn claim_presentation_inspection_preserves_project_revisions_and_history() {
    let mut state = ProjectState::default();
    state.sequences.insert(
        "analysis:sequencing_confirmation:synthetic".into(),
        DNAsequence::from_sequence("ACGT").unwrap(),
    );
    let engine = GentleEngine::from_state(state);
    let snapshot = serde_json::to_value(engine.state()).unwrap();
    let revisions = (
        engine.execution_revision(),
        engine.mutation_revision(),
        engine.structural_revision(),
    );
    let history = serde_json::to_value(engine.history_summary()).unwrap();
    for (record_id, dna) in &engine.state().sequences {
        assert_eq!(
            describe(PresentationSubject::Sequence {
                record_id,
                record: dna
            })
            .badge,
            PresentationBadge::Record
        );
    }
    assert_eq!(serde_json::to_value(engine.state()).unwrap(), snapshot);
    assert_eq!(
        (
            engine.execution_revision(),
            engine.mutation_revision(),
            engine.structural_revision()
        ),
        revisions
    );
    assert_eq!(
        serde_json::to_value(engine.history_summary()).unwrap(),
        history
    );
}
