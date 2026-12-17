//! Deterministic journal sharing and detached execution regressions.

use super::CHUNK_RECORDS;
use crate::engine::{Engine, GentleEngine, Operation};
use gentle_protocol::project_search::ProjectSearchRequest;
use std::sync::Arc;

const BASE_LEN: usize = 2 * CHUNK_RECORDS + 3;

fn search(query: &str) -> Operation {
    Operation::SearchProject {
        request: ProjectSearchRequest::Search {
            query: query.into(),
            kind: None,
        },
    }
}

fn create_sequence(id: &str) -> Operation {
    Operation::CreateSequenceFromText {
        sequence_text: "ACGT".into(),
        output_id: Some(id.into()),
        name: None,
        circular: false,
    }
}

fn long_journal() -> GentleEngine {
    let mut engine = GentleEngine::new();
    for _ in 0..BASE_LEN {
        engine.apply(search("journal fixture")).unwrap();
    }
    engine
}

fn journal_ids(engine: &GentleEngine) -> Vec<String> {
    engine
        .operation_log_since(0)
        .map(|record| record.result.op_id.clone())
        .collect()
}

#[test]
fn journal_snapshot_shares_payloads_across_first_append_and_rollover() {
    let mut live = long_journal();
    let mut detached = live.fork_detached_execution();
    assert!(Arc::ptr_eq(
        live.journal.tail.as_ref().unwrap(),
        detached.engine().journal.tail.as_ref().unwrap(),
    ));
    let original_ids = journal_ids(&live);
    detached
        .engine_mut()
        .apply(search("detached suffix"))
        .unwrap();
    assert_eq!(journal_ids(&live), original_ids);
    for _ in 1..=CHUNK_RECORDS {
        detached
            .engine_mut()
            .apply(search("detached rollover"))
            .unwrap();
    }
    live.apply(search("live suffix")).unwrap();

    assert_eq!(live.journal_len(), BASE_LEN + 1);
    assert_eq!(
        detached.engine().journal_len(),
        BASE_LEN + CHUNK_RECORDS + 1
    );
    assert!(
        live.operation_log_since(0)
            .zip(detached.engine().operation_log_since(0))
            .take(BASE_LEN)
            .all(|(a, b)| std::ptr::eq(a, b)),
        "neither branch may copy the shared record payloads when appending"
    );
    let query_at_fork = |engine: &GentleEngine| {
        let record = engine.operation_log_since(BASE_LEN).next().unwrap();
        let Operation::SearchProject {
            request: ProjectSearchRequest::Search { query, .. },
        } = &record.op
        else {
            panic!("expected a search suffix");
        };
        query.clone()
    };
    assert_eq!(query_at_fork(&live), "live suffix");
    assert_eq!(query_at_fork(detached.engine()), "detached suffix");
}

#[test]
fn journal_keeps_flat_checkpoint_json_and_legacy_slice_after_appending() {
    let mut live = long_journal();
    let encoded = serde_json::to_value(&live).unwrap();
    assert_eq!(
        encoded["journal"],
        serde_json::to_value(live.operation_log()).unwrap()
    );
    assert_eq!(encoded["journal"].as_array().unwrap().len(), BASE_LEN);
    let restored: GentleEngine = serde_json::from_value(encoded.clone()).unwrap();
    assert_eq!(serde_json::to_value(&restored).unwrap(), encoded);
    let expected = journal_ids(&live);
    let start = CHUNK_RECORDS - 2;
    assert_eq!(
        restored
            .operation_log_since(start)
            .map(|r| r.result.op_id.clone())
            .collect::<Vec<_>>(),
        expected[start..].to_vec(),
    );
    assert_eq!(
        restored
            .operation_log_newest_first()
            .map(|r| r.result.op_id.clone())
            .collect::<Vec<_>>(),
        expected.iter().rev().cloned().collect::<Vec<_>>(),
    );
    assert!(restored.operation_log_since(BASE_LEN + 1).next().is_none());

    let old = live.clone_without_history();
    let result = live.apply(search("after slice materialization")).unwrap();
    assert_eq!(live.operation_log().len(), BASE_LEN + 1);
    assert_eq!(
        live.operation_log().last().unwrap().result.op_id,
        result.op_id
    );
    assert_eq!(old.operation_log().len(), BASE_LEN);
    assert_eq!(
        serde_json::to_value(old.operation_log()).unwrap(),
        encoded["journal"]
    );
}

#[test]
fn journal_detached_commit_undo_and_redo_restore_exact_versions() {
    let mut live = long_journal();
    let baseline = journal_ids(&live);
    assert_eq!(live.undo_available(), 0);
    let mut detached = live.fork_detached_execution();
    let result = detached
        .engine_mut()
        .apply(create_sequence("product"))
        .unwrap();
    drop(live.commit_detached_execution(&mut detached).unwrap());

    let after_commit = journal_ids(&live);
    assert_eq!(&after_commit[..BASE_LEN], baseline.as_slice());
    assert_eq!(after_commit.last(), Some(&result.op_id));
    assert_eq!(live.history_summary().operation_log_count, BASE_LEN + 1);
    assert_eq!(live.undo_available(), 1);
    live.undo_last_operation().unwrap();
    assert_eq!(journal_ids(&live), baseline);
    assert!(!live.state().sequences.contains_key("product"));
    assert_eq!(
        live.history_summary().next_redo.unwrap().op_id,
        result.op_id
    );
    live.redo_last_operation().unwrap();
    assert_eq!(journal_ids(&live), after_commit);
    assert!(live.state().sequences.contains_key("product"));
}

#[test]
fn journal_only_live_append_still_rejects_stale_detached_results() {
    let mut live = long_journal();
    let before = live.structural_revision();
    let mut detached = live.fork_detached_execution();
    detached
        .engine_mut()
        .apply(create_sequence("stale"))
        .unwrap();
    live.apply(search("intervening journal entry")).unwrap();
    assert_eq!(live.structural_revision(), before);
    let live_ids = journal_ids(&live);

    let error = live.commit_detached_execution(&mut detached).unwrap_err();
    assert!(error.message.contains("operation history changed"));
    assert_eq!(journal_ids(&live), live_ids);
    assert!(!live.state().sequences.contains_key("stale"));
    assert_eq!(live.undo_available(), 0);
}

#[test]
#[cfg(feature = "desktop-gui")]
fn journal_cancelled_background_work_does_not_publish_its_suffix() {
    use crate::background_engine::execute_on_engine_snapshot;
    use crate::engine::{OperationProgress, Workflow};
    use std::sync::RwLock;

    let live = long_journal();
    let baseline = journal_ids(&live);
    let shared = Arc::new(RwLock::new(live));
    let error = execute_on_engine_snapshot(&shared, |snapshot| {
        let result = snapshot.apply_workflow_with_progress(
            Workflow {
                run_id: "cancelled".into(),
                ops: vec![create_sequence("first"), create_sequence("second")],
            },
            |progress| !matches!(progress, OperationProgress::Workflow { completed: 1, .. }),
        );
        assert_eq!(snapshot.journal_len(), BASE_LEN + 1);
        assert!(snapshot.state().sequences.contains_key("first"));
        result
    })
    .unwrap_err();
    assert!(error.message.contains("cancelled after 1 of 2"));
    let live = shared.read().unwrap();
    assert_eq!(journal_ids(&live), baseline);
    assert!(live.state().sequences.is_empty());
    assert_eq!(live.undo_available(), 0);
}
