//! Synthetic locus and prepared-file fixtures shared with P2; no external data.

use super::*;
use tempfile::tempdir;

fn window(dir: &Path, reverse: bool) -> (MainAreaDna, PromoterReferenceRequest) {
    let (engine, request) = crate::engine::synthetic_epd_case(dir, reverse);
    let dna = engine.state().sequences["locus"].clone();
    let area = MainAreaDna::new(
        dna,
        Some("locus".into()),
        Some(Arc::new(RwLock::new(engine))),
    );
    (area, request)
}

fn queued(area: &mut MainAreaDna, request: PromoterReferenceRequest) {
    let stamp = area.epd_stamp().unwrap();
    let result = inspect(
        area.engine.as_ref().unwrap(),
        &area.dna,
        &stamp,
        Box::new(request.clone()),
    )
    .unwrap();
    let (tx, rx) = mpsc::channel();
    tx.send(Ok(Outcome::Compared(result))).unwrap();
    area.epd_ui.draft = Some(Box::new(request));
    area.epd_ui.pending = Some(Arc::new(Mutex::new(rx)));
    area.epd_ui.stamp = Some(stamp);
}

fn reference(result: &Comparison, id: &str) -> Target {
    Target::Reference(
        result
            .report
            .hits
            .iter()
            .position(|hit| hit.promoter_id == id)
            .unwrap(),
    )
}

#[test]
fn epd_navigation_uses_both_orientations_all_offsets_and_no_project_writes() {
    for reverse in [false, true] {
        let dir = tempdir().unwrap();
        let (mut area, request) = window(dir.path(), reverse);
        let engine = area.engine.clone().unwrap();
        let before = serde_json::to_value(engine.read().unwrap().state()).unwrap();
        let journal = engine.read().unwrap().journal_len();
        let ctx = egui::Context::default();
        queued(&mut area, request);
        area.poll_epd(&ctx);
        let result = area.current_epd().unwrap();
        assert_eq!((result.references.len(), result.annotations.len()), (3, 2));
        assert_eq!(result.report.hits.len(), 5);
        for id in ["D", "E"] {
            assert!(!area.focus_epd(reference(&result, id)));
            assert_eq!(area.selection_range_0based(), None);
        }
        let tied = reference(&result, if reverse { "C" } else { "B" });
        assert!(area.focus_epd(tied));
        assert_eq!(area.selection_range_0based(), Some((350, 351)));
        assert_eq!(area.current_linear_viewport(), (100, 500, 1000));
        let Target::Reference(i) = tied else {
            unreachable!()
        };
        let offsets = &result.row(i).unwrap().offsets;
        assert_eq!(offsets.len(), 2);
        let expected = if reverse {
            [(400, "-50 bp upstream"), (300, "+50 bp downstream")]
        } else {
            [(300, "+50 bp downstream"), (400, "-50 bp upstream")]
        };
        for (offset, (base, text)) in offsets.iter().zip(expected) {
            assert_eq!(inspector::distance(offset.offset_bp), text);
            assert!(result.label(tied).contains(text));
            let annotation = Target::Annotation(result.by_id[&offset.tss_id]);
            assert!(area.focus_epd(annotation));
            assert_eq!(area.selection_range_0based(), Some((base, base + 1)));
        }
        let opposite = reference(&result, if reverse { "B" } else { "C" });
        assert!(result.label(opposite).contains("no start on this strand"));
        assert!(area.focus_epd(opposite));
        assert_eq!(area.selection_range_0based(), Some((649, 650)));
        assert_eq!(inspector::distance(0), "0 bp (same position)");
        area.open_epd();
        area.epd_ui.selected = Some(tied);
        let mut output = ctx.run_ui(egui::RawInput::default(), |ui| {
            area.render_epd_tracks(ui, 30.0, 420.0);
            assert!(!area.render_epd_inspector(ui));
        });
        output.textures_delta.clear();
        assert_eq!(engine.read().unwrap().journal_len(), journal);
        assert_eq!(
            serde_json::to_value(engine.read().unwrap().state()).unwrap(),
            before
        );
    }
}

#[test]
fn epd_unverified_lookups_keep_hits_without_map_links() {
    let dir = tempdir().unwrap();
    let (mut area, mut request) = window(dir.path(), false);
    request.source.bed.expected_sha256 = None;
    request.source.bed.expected_rows = None;
    queued(&mut area, request);
    area.poll_epd(&egui::Context::default());
    let result = area.current_epd().unwrap();
    assert_eq!(result.report.hits.len(), 5);
    assert!(result.references.is_empty() && result.annotations.is_empty());
    assert!(!area.focus_epd(reference(&result, "A")));
    assert_eq!(area.selection_range_0based(), None);
}

#[test]
fn epd_late_results_and_changed_display_are_not_navigable() {
    let dir = tempdir().unwrap();
    let (mut area, request) = window(dir.path(), false);
    let ctx = egui::Context::default();
    queued(&mut area, request.clone());
    area.epd_ui.invalidate("Stopped waiting");
    area.poll_epd(&ctx);
    assert!(area.current_epd().is_none());
    queued(&mut area, request.clone());
    let engine = area.engine.clone().unwrap();
    let same_state = engine.read().unwrap().state().clone();
    *engine.write().unwrap() = GentleEngine::from_state(same_state);
    area.poll_epd(&ctx);
    assert!(area.current_epd().is_none());
    assert!(area.epd_ui.message.contains("changed"));
    queued(&mut area, request.clone());
    area.poll_epd(&ctx);
    let selected = reference(&area.current_epd().unwrap(), "A");
    {
        let _busy = engine.write().unwrap();
        assert!(!area.focus_epd(selected));
    }
    assert!(area.current_epd().is_some());
    area.dna.write().unwrap().features_mut().clear();
    assert!(!area.focus_epd(selected));
    area.poll_epd(&ctx);
    assert!(area.epd_ui.comparison.is_none());
    let error = inspect(
        &engine,
        &area.dna,
        &area.epd_stamp().unwrap(),
        Box::new(request),
    )
    .unwrap_err();
    assert!(error.contains("Displayed locus differs"));
}

#[test]
fn epd_load_accepts_only_requests_for_the_displayed_sequence() {
    let dir = tempdir().unwrap();
    let (area, mut request) = window(dir.path(), false);
    let path = dir.path().join("request with spaces.json");
    std::fs::write(&path, serde_json::to_vec(&request).unwrap()).unwrap();
    assert_eq!(*load_request(&path, "locus").unwrap(), request);
    assert!(load_request(&path, "different").is_err());
    let report = area
        .engine
        .as_ref()
        .unwrap()
        .read()
        .unwrap()
        .inspect_promoter_references(&request)
        .unwrap();
    std::fs::write(&path, serde_json::to_vec(&report).unwrap()).unwrap();
    assert!(load_request(&path, "locus").is_err());
    request.locus = None;
    std::fs::write(&path, serde_json::to_vec(&request).unwrap()).unwrap();
    let draft = load_request(&path, "locus").unwrap();
    let locus = draft.locus.as_ref().unwrap();
    assert_eq!(locus.seq_id, "locus");
    assert!(locus.gene_query.is_empty() && locus.prepared_manifest_path.is_empty());
}

#[test]
fn epd_folder_preserves_independent_selectors_and_lookup_never_maps() {
    let dir = tempdir().unwrap();
    let (area, mut request) = window(dir.path(), false);
    let draft = from_directory(dir.path(), "locus").unwrap();
    assert_eq!(
        draft.query,
        PromoterReferenceQuery::GeneSymbol(String::new())
    );
    assert_eq!(draft.source.release, "006");
    let locus = draft.locus.unwrap();
    assert_eq!(locus.seq_id, "locus");
    assert!(locus.gene_query.is_empty() && locus.prepared_manifest_path.is_empty());
    request.locus = None;
    let result = inspect(
        area.engine.as_ref().unwrap(),
        &area.dna,
        &area.epd_stamp().unwrap(),
        Box::new(request),
    )
    .unwrap();
    assert_eq!(result.report.hits.len(), 5);
    assert!(result.report.locus_comparison.is_none());
    assert!(result.report.marker(1).is_none());
    assert!(result.references.is_empty() && result.annotations.is_empty());
}

#[test]
fn epd_marker_worker_waits_for_current_view_before_committing() {
    let dir = tempdir().unwrap();
    let (mut area, request) = window(dir.path(), true);
    let engine = area.engine.clone().unwrap();
    let ctx = egui::Context::default();
    let original = area.dna.read().unwrap().features().len();
    for action in ["stop", "changed", "accept"] {
        queued(&mut area, request.clone());
        area.poll_epd(&ctx);
        let result = area.current_epd().unwrap();
        let outcome = prepare_markers(
            &engine,
            &area.epd_stamp().unwrap(),
            &result.report,
            vec!["C".into()],
        )
        .unwrap();
        let (tx, rx) = mpsc::channel();
        area.epd_ui.pending = Some(Arc::new(Mutex::new(rx)));
        tx.send(Ok(outcome)).unwrap();
        assert_eq!(engine.read().unwrap().undo_available(), 0);
        match action {
            "stop" => area.epd_ui.invalidate("Stopped waiting"),
            "changed" => {
                let mut dna = area.dna.write().unwrap();
                let _ = dna.features_mut();
            }
            _ => {}
        }
        area.poll_epd(&ctx);
        let added = usize::from(action == "accept");
        assert!(!area.epd_ui.active_tab);
        assert_eq!(engine.read().unwrap().undo_available(), added);
        assert_eq!(
            engine.read().unwrap().state().sequences["locus"]
                .features()
                .len(),
            original + added
        );
        assert_eq!(area.dna.read().unwrap().features().len(), original + added);
        assert!(area.current_epd().is_none());
    }
}
