//! Temporary G13 inputs and G17's three hand-written competitors. No file dialogs or network.

use super::super::tests::finish_worker;
use super::*;
use gentle_protocol::gene_expression_map::GeneExpressionMapRequest;
use gentle_protocol::gene_set_heatmap::{GeneSetHeatmapRequest, HeatmapMetric};
use std::fs;
use std::sync::mpsc;

struct Fixture {
    dir: tempfile::TempDir,
    engine: Arc<RwLock<GentleEngine>>,
    view: HeatmapView,
    req: GeneExpressionMapRequest,
}

impl Fixture {
    fn new() -> Self {
        let dir = tempfile::tempdir().unwrap();
        let req = GentleEngine::synthetic_probe_audit(dir.path());
        let engine = GentleEngine::synthetic_probe_transcript_project();
        let mut view = HeatmapView::default();
        view.bind_project(engine.instance_id(), engine.execution_revision());
        view.matrix = Some(Arc::new(
            GentleEngine::inspect_gene_set_heatmap(&GeneSetHeatmapRequest {
                reports: req.reports.clone(),
                view: Default::default(),
                metric: HeatmapMetric::Fold,
                scale_max: None,
                format: HeatmapFormat::Json,
            })
            .unwrap(),
        ));
        view.open_genes(req.group.clone(), req.options);
        finish_worker(&mut view);
        let source = view.genes.as_mut().unwrap().matrix_source().unwrap();
        let input = *req.probe_audit.unwrap();
        let audit = Arc::new(LiveProbeAudit::check(&source, &input).unwrap());
        let target = engine
            .probe_navigation_targets(&audit.checked_location("c1").unwrap(), &input.genome_id)
            .unwrap()
            .into_iter()
            .find(|t| t.seq_id == "a")
            .unwrap();
        let engine = Arc::new(RwLock::new(engine));
        view.open_transcripts(
            &engine,
            Source::Heatmap {
                target,
                audit,
                columns: BTreeSet::from([0, 2]),
            },
        );
        finish_worker(&mut view);
        assert!(view.transcripts.is_some(), "{}", view.status);
        Self {
            dir,
            engine,
            view,
            req: GeneExpressionMapRequest {
                reports: Some(req.reports),
                comparison: None,
                group: req.group,
                probe_audit: input,
                columns: vec!["Sample 0".into(), "Sample 2".into()],
                scale_max: None,
                range_1based: None,
                format: HeatmapFormat::Json,
            },
        }
    }

    fn data(&self) -> Arc<MatrixData> {
        self.view.transcripts.as_ref().unwrap().data.clone()
    }

    fn draw(&mut self, width: f32, height: f32) -> Vec<String> {
        let ctx = egui::Context::default();
        ctx.begin_pass(egui::RawInput {
            screen_rect: Some(egui::Rect::from_min_size(
                egui::Pos2::ZERO,
                egui::vec2(width, height),
            )),
            ..Default::default()
        });
        crate::egui_compat::show_central_panel_for_test_context(
            &ctx,
            egui::CentralPanel::default(),
            |ui| self.view.render(ui, &self.engine),
        );
        let mut texts = vec![];
        let output = crate::egui_compat::end_test_pass(&ctx);
        for shape in &output.shapes {
            crate::app::tests::collect_rendered_text_from_shape(&shape.shape, &mut texts);
        }
        texts
    }

    fn queue(&mut self, result: Outcome) {
        let (tx, rx) = mpsc::channel();
        self.view.pending = Some(rx);
        self.view.transcript_work = true;
        assert!(tx.send(result).is_ok());
    }
}

#[test]
fn g18_both_entries_reuse_the_full_g17_report_and_preserve_project_data() {
    let mut f = Fixture::new();
    let data = f.data();
    let before = serde_json::to_value(f.engine.read().unwrap().state()).unwrap();
    let expected = f
        .engine
        .read()
        .unwrap()
        .inspect_probe_transcript_matrix("a", &f.req)
        .unwrap();
    assert_eq!(data.report, expected);
    // Source reports can disappear after loading. The GUI must not reopen these paths.
    for file in f.req.reports.as_ref().unwrap() {
        fs::remove_file(&file.path).unwrap();
    }
    f.view
        .compare_track_transcripts(&f.engine, data.tracks.clone(), 4.5);
    finish_worker(&mut f.view);
    let from_map = f.data();
    assert_eq!(from_map.report.source.scale_max, 4.5);
    assert_eq!(from_map.report.rows, expected.rows);
    assert_eq!(from_map.report.source.lanes, expected.source.lanes);
    assert_eq!(
        before,
        serde_json::to_value(f.engine.read().unwrap().state()).unwrap()
    );
}

#[test]
fn g18_same_names_and_hashes_do_not_substitute_for_the_original_heatmap() {
    let mut f = Fixture::new();
    let data = f.data();
    let source = data.tracks.source.upgrade().unwrap();
    let copy = Arc::new((*source).clone());
    assert!(
        Source::Map(data.tracks.clone(), 2.0)
            .open(&f.engine, &copy)
            .is_err()
    );
    f.view.open_genes(f.req.group.clone(), Default::default());
    finish_worker(&mut f.view);
    f.view
        .compare_track_transcripts(&f.engine, data.tracks.clone(), 2.0);
    finish_worker(&mut f.view);
    assert!(f.view.transcripts.is_none());
    assert!(f.view.status.contains("original heatmap"));
}

#[test]
fn g18_filter_preserves_competing_models_and_excludes_single_or_unresolved() {
    let mut f = Fixture::new();
    let v = f.view.transcripts.as_mut().unwrap();
    v.selected = Some((0, Column::Model(0)));
    v.distinguishing = true;
    v.filter();
    assert_eq!(v.visible, [1]);
    assert!(v.selected.is_none());
    assert_eq!(v.data.report.rows[1].cells.len(), 3);
    v.search = "C1".into();
    v.filter();
    assert!(v.visible.is_empty());
    v.search.clear();
    for scope in [ProbeModelScope::SingleModel, ProbeModelScope::Unresolved] {
        Arc::get_mut(&mut v.data).unwrap().report.rows[1].scope = scope;
        v.filter();
        assert!(v.visible.is_empty());
    }
}

#[test]
fn g18_model_click_follows_probe_interval_or_individual_edges_not_the_intron() {
    let mut f = Fixture::new();
    let view = f.view.transcripts.as_mut().unwrap();
    assert!(matches!(
        view.select(1, Column::Model(0)),
        Some(Action::Location(1, false))
    ));
    let data = f.data();
    for (row, second, expected) in [
        (0, false, (3, 6)),
        (1, false, (89, 90)),
        (1, true, (10, 11)),
    ] {
        let Output::ProbeFocus(target) = data.navigate(&f.engine, row, second).unwrap() else {
            panic!()
        };
        assert_eq!((target.start, target.end_exclusive), expected);
        assert!(target.matches_loaded_sequence(&f.engine.read().unwrap()));
        assert!(Arc::ptr_eq(
            target.expression.as_ref().unwrap(),
            &data.tracks
        ));
    }
    assert!(data.navigate(&f.engine, 0, true).is_err());
}

#[test]
fn g18_measurement_returns_to_exact_expanded_probe_in_nonconsecutive_column() {
    let mut f = Fixture::new();
    assert!(matches!(
        f.view
            .transcripts
            .as_mut()
            .unwrap()
            .select(1, Column::Lane(1)),
        Some(Action::Measurement(1, 1))
    ));
    f.view.follow_measurement(1, 1);
    assert!(f.view.transcripts.is_none());
    let texts = f.draw(1100., 720.);
    assert!(texts.iter().any(|t| t == "C / Sample 2"), "{texts:?}");
    assert!(
        texts
            .iter()
            .any(|t| t.contains("c2 | BelowThreshold | logFC -2")),
        "{texts:?}"
    );
}

#[test]
fn g18_unplaced_inconsistent_and_absent_probes_never_borrow_a_lane_or_zero() {
    let f = Fixture::new();
    let data = f.data();
    let mut report = data.report.clone();
    report.source.lanes[1].probes.remove(0);
    report.source.lanes[1].probes[0].local_1based = None;
    report.source.lanes[0].probes[0].log_fc = Some(0.);
    report.source.lanes[0].probes[1].log_fc = None;
    let mut v = TranscriptView::new(MatrixData::new(
        report,
        data.tracks.clone(),
        data.generation,
    ));
    assert_eq!(v.data.measurement(1, 1).unwrap().feature_id, "c2");
    assert!(v.select(0, Column::Lane(1)).is_none());
    assert!(v.select(1, Column::Model(0)).is_none());
    assert!(v.data.navigate(&f.engine, 1, false).is_err());
    for (row, lane, text) in [(0, 1, "absent"), (0, 0, "0"), (1, 0, "NA")] {
        assert_eq!(
            GentleEngine::probe_transcript_measurement(v.data.measurement(row, lane), 2.0).2,
            text
        );
    }
}

#[test]
fn g18_full_exports_match_g17_despite_filter_and_never_replace_a_file() {
    let mut f = Fixture::new();
    let v = f.view.transcripts.as_mut().unwrap();
    v.distinguishing = true;
    v.filter();
    let data = f.data();
    for format in [HeatmapFormat::Json, HeatmapFormat::Tsv, HeatmapFormat::Svg] {
        f.req.format = format;
        let expected = f
            .engine
            .read()
            .unwrap()
            .inspect_probe_transcript_matrix("a", &f.req)
            .unwrap();
        let path = f.dir.path().join(format!("saved matrix {format:?}"));
        let result = data.stage(&f.engine, format, path.clone());
        assert!(!path.exists());
        f.queue(result);
        finish_worker(&mut f.view);
        let saved = fs::read_to_string(&path).unwrap();
        match format {
            HeatmapFormat::Json => assert_eq!(
                serde_json::from_str::<ProbeTranscriptMatrixReport>(&saved).unwrap(),
                expected
            ),
            HeatmapFormat::Tsv => assert_eq!(saved, expected.tsv.unwrap()),
            HeatmapFormat::Svg => assert_eq!(saved, expected.svg.unwrap()),
        }
        let result = data.stage(&f.engine, format, path.clone());
        fs::write(&path, "existing file").unwrap();
        f.queue(result);
        finish_worker(&mut f.view);
        assert_eq!(fs::read_to_string(path).unwrap(), "existing file");
        assert!(f.view.status.contains("already exists"));
    }
}

#[test]
fn g18_changed_local_annotation_files_block_navigation_and_publication() {
    let f = Fixture::new();
    let data = f.data();
    for path in [
        &f.req.probe_audit.coordinates_path,
        &f.req.probe_audit.original_path,
    ] {
        let bytes = fs::read(path).unwrap();
        fs::write(path, "changed").unwrap();
        let dest = f.dir.path().join("not published.svg");
        assert!(data.navigate(&f.engine, 0, false).is_err());
        assert!(
            data.stage(&f.engine, HeatmapFormat::Svg, dest.clone())
                .is_err()
        );
        assert!(!dest.exists());
        fs::write(path, bytes).unwrap();
    }
}

#[test]
fn g18_stop_waiting_or_changed_project_discards_staged_files_and_late_jumps() {
    let mut f = Fixture::new();
    let data = f.data();
    let file = f.dir.path().join("discarded.json");
    f.queue(data.stage(&f.engine, HeatmapFormat::Json, file.clone()));
    f.view.stop_transcript_work();
    assert!(!file.exists() && f.view.pending.is_none());
    f.queue(data.navigate(&f.engine, 0, false));
    let mut engine = f.engine.write().unwrap();
    engine
        .state_mut()
        .sequences
        .get_mut("a")
        .unwrap()
        .features_mut()
        .clear();
    f.view
        .bind_project(engine.instance_id(), engine.execution_revision());
    drop(engine);
    assert!(f.view.pending.is_none() && f.view.transcripts.is_none() && f.view.focus.is_none());
    assert!(data.navigate(&f.engine, 0, false).is_err());
    assert!(
        data.stage(&f.engine, HeatmapFormat::Json, file.clone())
            .is_err()
    );
    assert!(!file.exists());
}

#[test]
fn g18_grid_virtualizes_both_axes_and_shows_model_and_measurement_cues() {
    assert_eq!(grid::visible(1000., 200., 50., 50000), 20..24);
    assert_eq!(grid::visible(1002., 200., 50., 23), 20..23);
    let mut f = Fixture::new();
    for width in [680., 1280.] {
        let labels = f.draw(width, 640.);
        for label in [
            "Back to gene heatmap",
            "E1 > E2",
            "not adjacent",
            "partial E1",
        ] {
            assert!(
                labels.iter().any(|t| t.contains(label)),
                "{label}: {labels:?}"
            );
        }
        if width > 1000. {
            assert!(
                labels.iter().any(|t| t.contains("logFC / Sample 2")),
                "{labels:?}"
            );
        }
    }
}
