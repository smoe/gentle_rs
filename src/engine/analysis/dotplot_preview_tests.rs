//! Synthetic DNA and a hand-written exon for transient/stored dotplot comparisons.

use super::*;
use serde_json::to_value;

const QUERY: &str = "TTACGTACGTACGTGG";
const REFERENCE: &str = "GACGTACGTACGTCC";

fn project() -> GentleEngine {
    let mut state = ProjectState::default();
    for (id, bases, start) in [("query", QUERY, 2), ("ref", REFERENCE, 1)] {
        let mut dna = DNAsequence::from_sequence(bases).unwrap();
        dna.features_mut().push(gb_io::seq::Feature {
            kind: "exon".into(),
            location: gb_io::seq::Location::simple_range(start, start + 5),
            qualifiers: vec![("label".into(), Some("stored exon".into()))],
        });
        state.sequences.insert(id.into(), dna);
    }
    GentleEngine::from_state(state)
}

fn operand(id: &str, inline: bool) -> SequenceScanTarget {
    let (bases, start) = if id == "query" {
        (QUERY, 2)
    } else {
        (REFERENCE, 1)
    };
    if inline {
        SequenceScanTarget::InlineSequence {
            sequence_text: format!(" {}\n{} ", &bases[..4], bases[4..].to_lowercase()),
            topology: InlineSequenceTopology::Linear,
            // Deliberate collision: a display hint is not a feature source.
            id_hint: Some(id.into()),
            span_start_0based: Some(start),
            span_end_0based_exclusive: Some(start + 12),
        }
    } else {
        SequenceScanTarget::SeqId {
            seq_id: id.into(),
            span_start_0based: Some(start),
            span_end_0based_exclusive: Some(start + 12),
        }
    }
}

fn stored(mode: DotplotMode, pair: bool, max_mismatches: usize) -> Operation {
    Operation::ComputeDotplot {
        seq_id: "query".into(),
        reference_seq_id: pair.then(|| "ref".into()),
        span_start_0based: Some(2),
        span_end_0based: Some(14),
        reference_span_start_0based: pair.then_some(1),
        reference_span_end_0based: pair.then_some(13),
        mode,
        word_size: 4,
        step_bp: 2,
        max_mismatches,
        tile_bp: Some(5),
        store_as: Some("saved".into()),
        inspection_provenance: None,
    }
}

#[test]
fn dotplot_preview_matches_stored_all_modes_and_operand_combinations() {
    use DotplotMode::*;
    for (mode, pair, max_mismatches) in [
        (SelfForward, false, 0),
        (SelfReverseComplement, false, 1),
        (PairForward, true, 1),
        (PairReverseComplement, true, 0),
    ] {
        let mut engine = project();
        engine.apply(stored(mode, pair, max_mismatches)).unwrap();
        let saved = engine.get_dotplot_view("saved").unwrap();
        assert!(saved.reference_annotation.is_some());
        assert!(saved.point_count > 0);
        let before = to_value(engine.state()).unwrap();
        for inline_query in [false, true] {
            for inline_ref in [false, true] {
                if !pair && inline_ref {
                    continue;
                }
                let request = DotplotPreviewRequest {
                    query: operand("query", inline_query),
                    reference: pair.then(|| operand("ref", inline_ref)),
                    mode: Some(mode),
                    word_size: 4,
                    step_bp: 2,
                    max_mismatches,
                    tile_bp: Some(5),
                    flex: None,
                };
                let preview = engine.preview_dotplot(request, None).unwrap();
                let y_inline = if pair { inline_ref } else { inline_query };
                assert_eq!(preview.query.seq_id.is_none(), inline_query);
                assert_eq!(preview.reference.seq_id.is_none(), y_inline);
                assert_eq!(
                    preview.query.span_sha256,
                    sha256_prefixed_str("ACGTACGTACGT")
                );
                assert_eq!(preview.reference.span_sha256, preview.query.span_sha256);
                assert!(!preview.truncated);
                let view = preview.view;
                assert!(
                    view.dotplot_id.is_empty() && view.op_id.is_none() && view.run_id.is_none()
                );
                assert_eq!(view.span_start_0based, 2);
                assert_eq!(view.reference_span_start_0based, if pair { 1 } else { 2 });
                assert_eq!(view.reference_seq_id, saved.reference_seq_id);
                assert_eq!(
                    to_value(&view.points).unwrap(),
                    to_value(&saved.points).unwrap()
                );
                assert_eq!(
                    to_value(&view.boxplot_bins).unwrap(),
                    to_value(&saved.boxplot_bins).unwrap()
                );
                assert_eq!(view.reference_annotation.is_none(), y_inline);
                if !y_inline {
                    assert_eq!(
                        to_value(&view.reference_annotation).unwrap(),
                        to_value(&saved.reference_annotation).unwrap()
                    );
                }
            }
        }
        assert_eq!(to_value(engine.state()).unwrap(), before);
    }
}

#[test]
fn dotplot_preview_does_not_consume_redo_or_add_lineage() {
    let mut engine = project();
    engine
        .apply(stored(DotplotMode::SelfForward, false, 0))
        .unwrap();
    engine.undo_last_operation().unwrap();
    let before = to_value(engine.state()).unwrap();
    let revisions = (engine.mutation_revision(), engine.structural_revision());
    let op = Operation::PreviewDotplot {
        request: Box::new(DotplotPreviewRequest {
            query: operand("query", true),
            reference: Some(operand("ref", false)),
            mode: None,
            word_size: 4,
            step_bp: 1,
            max_mismatches: 0,
            tile_bp: None,
            flex: None,
        }),
        path: None,
    };
    assert!(LifecycleRequest::Operation(&op).preserves_project_content());
    let journal = engine.journal_len();
    let result = engine.apply(op).unwrap();
    assert!(result.created_seq_ids.is_empty() && result.changed_seq_ids.is_empty());
    assert_eq!(
        result.dotplot_preview.unwrap().view.mode,
        DotplotMode::PairForward
    );
    assert_eq!(engine.journal_len(), journal + 1);
    assert_eq!(
        (engine.mutation_revision(), engine.structural_revision()),
        revisions
    );
    assert_eq!((engine.undo_available(), engine.redo_available()), (0, 1));
    assert_eq!(to_value(engine.state()).unwrap(), before);
    engine.redo_last_operation().unwrap();
    assert!(engine.get_dotplot_view("saved").is_ok());
}

#[test]
fn dotplot_preview_reports_point_limit_and_rejects_excessive_word_index() {
    let request = |length, word_size| DotplotPreviewRequest {
        query: SequenceScanTarget::InlineSequence {
            sequence_text: "A".repeat(length),
            topology: InlineSequenceTopology::Linear,
            id_hint: None,
            span_start_0based: None,
            span_end_0based_exclusive: None,
        },
        reference: None,
        mode: None,
        word_size,
        step_bp: 1,
        max_mismatches: 0,
        tile_bp: None,
        flex: None,
    };
    let engine = GentleEngine::new();
    let result = engine.preview_dotplot(request(510, 1), None).unwrap();
    assert!(result.truncated);
    assert_eq!(result.view.point_count, MAX_DOTPLOT_POINTS);
    assert!(
        engine
            .preview_dotplot(request(20_000, 10_000), None)
            .unwrap_err()
            .message
            .contains("sampling budget")
    );
}
