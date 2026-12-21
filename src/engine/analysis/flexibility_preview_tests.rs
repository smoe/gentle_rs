//! Synthetic profile tests. The selected bases are AAAA | CGNN | TTTT | AT.

use super::*;
use serde_json::to_value;

const DNA: &str = "CCAAAACGNNTTTTATGG";

fn project() -> GentleEngine {
    let mut state = ProjectState::default();
    state
        .sequences
        .insert("query".into(), DNAsequence::from_sequence(DNA).unwrap());
    GentleEngine::from_state(state)
}

fn inline(text: &str) -> SequenceScanTarget {
    SequenceScanTarget::InlineSequence {
        sequence_text: text.into(),
        topology: InlineSequenceTopology::Linear,
        id_hint: None,
        span_start_0based: None,
        span_end_0based_exclusive: None,
    }
}

fn target(pasted: bool) -> SequenceScanTarget {
    if pasted {
        SequenceScanTarget::InlineSequence {
            sequence_text: "cc aaAa\ncgnn TTTT\tat gg".into(),
            topology: InlineSequenceTopology::Linear,
            id_hint: Some("query".into()),
            span_start_0based: Some(2),
            span_end_0based_exclusive: Some(16),
        }
    } else {
        SequenceScanTarget::SeqId {
            seq_id: "query".into(),
            span_start_0based: Some(2),
            span_end_0based_exclusive: Some(16),
        }
    }
}

fn stored(model: FlexibilityModel, smoothing_bp: Option<usize>) -> Operation {
    Operation::ComputeFlexibilityTrack {
        seq_id: "query".into(),
        span_start_0based: Some(2),
        span_end_0based: Some(16),
        model,
        bin_bp: 4,
        smoothing_bp,
        store_as: Some("stored".into()),
    }
}

#[test]
fn flex_preview_matches_manual_bins_and_stored_tracks() {
    use FlexibilityModel::*;
    for (model, smoothing_bp, expected) in [
        (AtRichness, None, [1.0, 0.0, 1.0, 1.0]),
        (AtSkew, None, [1.0, 0.0, -1.0, 0.0]),
        (AtRichness, Some(8), [0.5, 2.0 / 3.0, 2.0 / 3.0, 1.0]),
        (AtSkew, Some(8), [0.5, 0.0, -1.0 / 3.0, -0.5]),
    ] {
        let mut engine = project();
        engine.apply(stored(model, smoothing_bp)).unwrap();
        let mut saved = engine.get_flexibility_track("stored").unwrap();
        assert_eq!(saved.track_id, "stored");
        saved.track_id.clear();
        saved.generated_at_unix_ms = 0;
        let before = to_value(engine.state()).unwrap();
        for pasted in [false, true] {
            let options = FlexibilityPreviewOptions {
                model,
                bin_bp: 4,
                smoothing_bp,
            };
            let report = engine
                .preview_flexibility_track(target(pasted), options, None)
                .unwrap();
            assert_eq!(report.schema, "gentle.flexibility_preview.v1");
            assert_eq!(report.source.seq_id.is_none(), pasted);
            assert_eq!(report.source.length_bp, DNA.len());
            assert_eq!(
                report.source.span_sha256,
                sha256_prefixed_str("AAAACGNNTTTTAT")
            );
            assert_eq!(to_value(&report.track).unwrap(), to_value(&saved).unwrap());
            assert_eq!(report.track.bins.len(), expected.len());
            for (i, bin) in report.track.bins.iter().enumerate() {
                assert_eq!(bin.start_0based, 2 + i * 4);
                assert_eq!(bin.end_0based_exclusive, (6 + i * 4).min(16));
                assert!((bin.score - expected[i]).abs() < 1e-12);
            }
        }
        assert_eq!(to_value(engine.state()).unwrap(), before);
    }
}

#[test]
fn flex_preview_dotplot_always_uses_the_forward_query_span() {
    let engine = project();
    let options = FlexibilityPreviewOptions {
        model: FlexibilityModel::AtSkew,
        bin_bp: 4,
        smoothing_bp: Some(8),
    };
    for pasted in [false, true] {
        let standalone = engine
            .preview_flexibility_track(target(pasted), options, None)
            .unwrap();
        for mode in [
            DotplotMode::SelfForward,
            DotplotMode::SelfReverseComplement,
            DotplotMode::PairForward,
            DotplotMode::PairReverseComplement,
        ] {
            let pair = matches!(
                mode,
                DotplotMode::PairForward | DotplotMode::PairReverseComplement
            );
            let mut request = DotplotPreviewRequest {
                query: target(pasted),
                reference: pair.then(|| inline("TTAAC")),
                mode: Some(mode),
                word_size: 2,
                step_bp: 1,
                max_mismatches: 0,
                tile_bp: None,
                flex: None,
            };
            let plain = engine.preview_dotplot(request.clone(), None).unwrap();
            assert!(to_value(&plain).unwrap().get("flex_track").is_none());
            request.flex = Some(options);
            let combined = engine.preview_dotplot(request, None).unwrap();
            assert_eq!(
                to_value(&plain.view).unwrap(),
                to_value(&combined.view).unwrap()
            );
            assert_eq!(combined.query.span_sha256, standalone.source.span_sha256);
            assert_eq!(
                to_value(combined.flex_track.unwrap()).unwrap(),
                to_value(&standalone.track).unwrap()
            );
        }
    }
}

#[test]
fn flex_preview_leaves_project_and_redo_intact() {
    let mut engine = project();
    engine
        .apply(stored(FlexibilityModel::AtSkew, None))
        .unwrap();
    engine.undo_last_operation().unwrap();
    let before = to_value(engine.state()).unwrap();
    let revisions = (engine.mutation_revision(), engine.structural_revision());
    let op = Operation::PreviewFlexibilityTrack {
        target: Box::new(target(false)),
        options: FlexibilityPreviewOptions::default(),
        path: None,
    };
    assert!(LifecycleRequest::Operation(&op).preserves_project_content());
    let result = engine.apply(op).unwrap();
    assert!(result.created_seq_ids.is_empty() && result.changed_seq_ids.is_empty());
    let track = result.flex_preview.unwrap().track;
    assert_eq!(track.bin_bp, 25);
    assert_eq!(track.model, FlexibilityModel::AtRichness);
    assert_eq!(track.bins.len(), 1);
    assert!(track.track_id.is_empty());
    assert!(engine.list_flexibility_tracks(None).is_empty());
    assert_eq!(to_value(engine.state()).unwrap(), before);
    assert_eq!(
        (engine.mutation_revision(), engine.structural_revision()),
        revisions
    );
    assert_eq!((engine.undo_available(), engine.redo_available()), (0, 1));
    engine.redo_last_operation().unwrap();
    assert!(engine.get_flexibility_track("stored").is_ok());
}

#[test]
fn flex_preview_svg_handles_a_single_bin_and_escapes_the_label() {
    let engine = GentleEngine::new();
    let mut query = inline("G");
    if let SequenceScanTarget::InlineSequence { id_hint, .. } = &mut query {
        *id_hint = Some("A<&B".into());
    }
    let report = engine
        .preview_flexibility_track(query, Default::default(), None)
        .unwrap();
    let svg = GentleEngine::flexibility_preview_svg(&report.track);
    assert!(svg.contains("A&lt;&amp;B"));
    assert!(svg.contains("M76 260.00H1156.00"));
    assert!(!svg.contains("NaN"));
}

#[test]
fn flex_preview_keeps_dotplot_input_errors_specific_to_the_command() {
    let engine = GentleEngine::new();
    for (text, message) in [
        (" \n", "Dotplot preview requires nonempty DNA"),
        ("AU", "Dotplot preview requires ungapped IUPAC DNA"),
    ] {
        let err = DOTPLOT
            .resolve(&engine, inline(text), "inline_query")
            .err()
            .unwrap();
        assert_eq!(err.message, message);
    }
    let err = DOTPLOT.output(&engine, Some("invalid.png")).err().unwrap();
    assert_eq!(
        err.message,
        "Choose a new .svg or .json file for the dotplot preview"
    );
}

#[test]
fn flex_preview_bounds_bins_and_smoothing_before_computation() {
    let engine = GentleEngine::new();
    for (length, smoothing_bp) in [(100_001, None), (10_000, Some(usize::MAX))] {
        let options = FlexibilityPreviewOptions {
            bin_bp: 1,
            smoothing_bp,
            ..Default::default()
        };
        let err = engine
            .preview_flexibility_track(inline(&"A".repeat(length)), options, None)
            .unwrap_err();
        assert!(err.message.contains("budget"));
    }
}
