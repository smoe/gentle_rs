//! Regression tests for approval-bound nanostructure scaffold associations.

use super::*;
use gentle_protocol::nanostructure::{
    InspectNanostructureScaffoldAssociationsRequest, NanostructureFormatHint,
    NanostructureInspectionRequest, NanostructureScaffoldBindingRequest,
    NanostructureScaffoldBindingStatus, NanostructureScaffoldOrientation,
    PersistNanostructureScaffoldAssociationRequest,
};

const FIXTURE_SCAFFOLD: &str =
    "ACGTTGCAAGTCACGTTGCAAGTCACGTTGCAAGTCACGTTGCAAGTCACGTTGCAAGTCACGT";

fn fixture(name: &str) -> String {
    format!(
        "{}/test_files/fixtures/nanostructures/two_helix/{name}",
        env!("CARGO_MANIFEST_DIR")
    )
}

fn state_with_scaffold(sequence: &str) -> ProjectState {
    let mut state = ProjectState::default();
    state.sequences.insert(
        "selected-scaffold".into(),
        DNAsequence::from_sequence(sequence).unwrap(),
    );
    state
}

fn inspection(path: String) -> NanostructureInspectionRequest {
    NanostructureInspectionRequest {
        path,
        format: NanostructureFormatHint::Auto,
        scaffold_binding: Some(NanostructureScaffoldBindingRequest {
            project_sequence_id: "selected-scaffold".into(),
            orientation: NanostructureScaffoldOrientation::Forward,
            start_offset_0based: None,
        }),
    }
}

fn preview_hash(
    engine: &mut GentleEngine,
    request: NanostructureInspectionRequest,
) -> String {
    engine
        .apply(Operation::InspectNanostructureDesign {
            request: Box::new(request),
        })
        .unwrap()
        .nanostructure_design
        .unwrap()
        .scaffold_binding_preview
        .unwrap()
        .report_sha256
}

fn persist(
    engine: &mut GentleEngine,
    id: &str,
    request: NanostructureInspectionRequest,
    approved_preview_sha256: String,
) -> Result<OpResult, EngineError> {
    engine.apply(Operation::PersistNanostructureScaffoldAssociation {
        request: Box::new(PersistNanostructureScaffoldAssociationRequest {
            association_id: id.into(),
            inspection: request,
            approved_preview_sha256,
        }),
    })
}

fn inspect_stored(engine: &mut GentleEngine) -> Vec<
    gentle_protocol::nanostructure::NanostructureScaffoldAssociation,
> {
    engine
        .apply(Operation::InspectNanostructureScaffoldAssociations {
            request: Box::new(InspectNanostructureScaffoldAssociationsRequest::default()),
        })
        .unwrap()
        .nanostructure_scaffold_associations
        .unwrap()
        .associations
}

#[test]
fn approved_nanostructure_association_persists_reopens_and_round_trips_history() {
    let request = inspection(fixture("two-helix.sc"));
    let mut engine = GentleEngine::from_state(state_with_scaffold(FIXTURE_SCAFFOLD));
    let approved = preview_hash(&mut engine, request.clone());
    assert_eq!(engine.undo_available(), 0, "preview remains read-only");

    let result = persist(&mut engine, "two-helix-v1", request, approved.clone()).unwrap();
    let association = &result
        .nanostructure_scaffold_associations
        .as_ref()
        .unwrap()
        .associations[0];
    assert_eq!(association.approved_preview_sha256, approved);
    assert_eq!(association.design_report.losses.len(), 0);
    assert!(association.interpretation_limit.contains("not evidence"));
    assert_eq!(engine.undo_available(), 1);

    engine.undo_last_operation().unwrap();
    assert!(inspect_stored(&mut engine).is_empty());
    engine.redo_last_operation().unwrap();
    let restored = inspect_stored(&mut engine);
    assert_eq!(restored.len(), 1);
    assert_eq!(restored[0].association_id, "two-helix-v1");

    let saved = serde_json::to_string(engine.state()).unwrap();
    let reopened_state: ProjectState = serde_json::from_str(&saved).unwrap();
    let mut reopened = GentleEngine::from_state(reopened_state);
    assert_eq!(inspect_stored(&mut reopened), restored);
}

#[test]
fn nanostructure_association_rejects_changed_sequence_design_and_missing_reference() {
    let source_request = inspection(fixture("two-helix.sc"));
    let mut source = GentleEngine::from_state(state_with_scaffold(FIXTURE_SCAFFOLD));
    let approved = preview_hash(&mut source, source_request.clone());

    let mut changed_sequence = FIXTURE_SCAFFOLD.as_bytes().to_vec();
    changed_sequence[9] = if changed_sequence[9] == b'A' { b'C' } else { b'A' };
    let mut changed = GentleEngine::from_state(state_with_scaffold(
        std::str::from_utf8(&changed_sequence).unwrap(),
    ));
    let error = persist(
        &mut changed,
        "changed-sequence",
        source_request.clone(),
        approved.clone(),
    )
    .unwrap_err();
    assert!(error.message.contains("Stale nanostructure scaffold approval"));
    assert!(changed
        .state()
        .metadata
        .get(NANOSTRUCTURE_SCAFFOLD_ASSOCIATIONS_METADATA_KEY)
        .is_none());

    let dir = tempfile::tempdir().unwrap();
    let copied = dir.path().join("changed.sc");
    std::fs::copy(fixture("two-helix.sc"), &copied).unwrap();
    let copied_request = inspection(copied.display().to_string());
    let copied_approved = preview_hash(&mut source, copied_request.clone());
    let mut bytes = std::fs::read(&copied).unwrap();
    bytes.push(b'\n');
    std::fs::write(&copied, bytes).unwrap();
    let error = persist(
        &mut source,
        "changed-design",
        copied_request,
        copied_approved,
    )
    .unwrap_err();
    assert!(error.message.contains("Stale nanostructure scaffold approval"));

    let mut missing = GentleEngine::from_state(ProjectState::default());
    let error = persist(
        &mut missing,
        "missing-reference",
        source_request,
        approved,
    )
    .unwrap_err();
    assert!(error.message.contains("was not found"));
    assert_eq!(missing.undo_available(), 0);
}

#[test]
fn incomplete_nanostructure_evidence_is_preserved_without_becoming_a_claim() {
    let request = inspection(fixture("two-helix.cadnano-v2.json"));
    let mut engine = GentleEngine::from_state(state_with_scaffold(FIXTURE_SCAFFOLD));
    let approved = preview_hash(&mut engine, request.clone());
    let result = persist(&mut engine, "cadnano-lossy", request, approved).unwrap();
    let report = result
        .nanostructure_scaffold_associations
        .unwrap();
    let association = &report.associations[0];
    let preview = association
        .design_report
        .scaffold_binding_preview
        .as_ref()
        .unwrap();
    assert_eq!(
        preview.status,
        NanostructureScaffoldBindingStatus::UnverifiableDesignSequence
    );
    assert!(!association.design_report.losses.is_empty());
    assert!(preview.unverifiable_nt > 0);
    assert!(association.interpretation_limit.contains("not evidence"));

    let duplicate = persist(
        &mut engine,
        "cadnano-lossy",
        inspection(fixture("two-helix.cadnano-v2.json")),
        preview.report_sha256.clone(),
    )
    .unwrap_err();
    assert!(duplicate.message.contains("already exists"));
}

#[test]
fn nanostructure_reverse_circular_selection_is_part_of_approval() {
    // Independent fixture: reverse, complement and then offset the stored circle.
    let mut stored: Vec<u8> = FIXTURE_SCAFFOLD.bytes().rev().map(|b| match b {
        b'A' => b'T', b'T' => b'A', b'C' => b'G', b'G' => b'C', _ => unreachable!(),
    }).collect();
    stored.rotate_left(7);
    let mut state = state_with_scaffold(std::str::from_utf8(&stored).unwrap());
    state.sequences.get_mut("selected-scaffold").unwrap().set_circular(true);
    state.sequences.insert("M13".into(), DNAsequence::from_sequence(FIXTURE_SCAFFOLD).unwrap());
    let mut engine = GentleEngine::from_state(state);
    let mut request = inspection(fixture("two-helix.sc"));
    let binding = request.scaffold_binding.as_mut().unwrap();
    binding.orientation = NanostructureScaffoldOrientation::ReverseComplement;
    binding.start_offset_0based = Some(7);
    let approved = preview_hash(&mut engine, request.clone());
    eprintln!("reverse circular reviewed preview: {approved}");
    for (offset, orientation) in [
        (Some(6), NanostructureScaffoldOrientation::ReverseComplement),
        (Some(7), NanostructureScaffoldOrientation::Forward),
        (None, NanostructureScaffoldOrientation::ReverseComplement),
        (Some(FIXTURE_SCAFFOLD.len()), NanostructureScaffoldOrientation::ReverseComplement),
    ] {
        let mut changed = request.clone();
        let other = changed.scaffold_binding.as_mut().unwrap();
        other.start_offset_0based = offset;
        other.orientation = orientation;
        assert!(persist(&mut engine, "circle", changed, approved.clone()).is_err());
        assert_eq!(engine.undo_available(), 0);
        assert!(inspect_stored(&mut engine).is_empty());
    }
    persist(&mut engine, "circle", request, approved.clone()).unwrap();
    let associations = inspect_stored(&mut engine);
    let preview = associations[0].design_report.scaffold_binding_preview.as_ref().unwrap();
    assert_eq!(preview.source.project_sequence_id, "selected-scaffold");
    assert_eq!(preview.matched_nt, FIXTURE_SCAFFOLD.len());
    assert_eq!(preview.report_sha256, approved);
    let dir = tempfile::tempdir().unwrap();
    let file = dir.path().join("project.json");
    engine.state().save_to_path(file.to_str().unwrap()).unwrap();
    drop(engine);
    let reopened = ProjectState::load_from_path(file.to_str().unwrap()).unwrap();
    assert_eq!(inspect_stored(&mut GentleEngine::from_state(reopened)), associations);
}
