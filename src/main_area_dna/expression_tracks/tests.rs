//! Synthetic overlays on the G14 project; no native file dialog or external data.

use super::*;
use crate::engine::gene_probe_navigation::LiveProbeAudit;
use std::collections::BTreeSet;
use std::path::Path;

fn window(dir: &Path) -> MainAreaDna {
    let mut req = GentleEngine::synthetic_probe_audit(dir);
    let input = req.probe_audit.take().unwrap();
    let report = Arc::new(GentleEngine::inspect_gene_heatmap(&req).unwrap());
    let audit = Arc::new(LiveProbeAudit::check(&report, &input).unwrap());
    let engine = GentleEngine::synthetic_probe_project();
    let dna = engine.state().sequences["a"].clone();
    let engine = Arc::new(RwLock::new(engine));
    let mut area = MainAreaDna::new(dna, Some("a".into()), Some(engine.clone()));
    let before = serde_json::to_value(engine.read().unwrap().state()).unwrap();
    let mut target = engine
        .read()
        .unwrap()
        .probe_navigation_targets(&audit.checked_location("c1").unwrap(), &input.genome_id)
        .unwrap()
        .remove(0);
    let tracks = audit
        .project_expression(
            &engine.read().unwrap(),
            &target,
            &report,
            &BTreeSet::from([0, 1]),
        )
        .unwrap();
    target.expression = Some(Arc::new(tracks));
    area.focus_heatmap_probe(&target).unwrap();
    assert_eq!(area.selection_range_0based(), Some((3, 6)));
    assert_eq!(
        before,
        serde_json::to_value(engine.read().unwrap().state()).unwrap()
    );
    area
}

#[test]
fn g18_map_handoff_and_probe_return_keep_the_local_colour_scale() {
    let dir = tempfile::tempdir().unwrap();
    let mut area = window(dir.path());
    let ctx = egui::Context::default();
    let view = area.expression_tracks.as_mut().unwrap();
    view.scale = 4.5;
    ExpressionAction::Transcripts(view.tracks.clone(), view.scale).send(&ctx);
    let Some(ExpressionAction::Transcripts(tracks, scale)) = ExpressionAction::take(&ctx) else {
        panic!("missing matrix handoff")
    };
    assert!(ExpressionAction::take(&ctx).is_none());
    assert_eq!(scale, 4.5);
    let target = tracks
        .probe_focus(&area.engine.as_ref().unwrap().read().unwrap(), "c2", true)
        .unwrap();
    area.focus_heatmap_probe(&target).unwrap();
    assert_eq!(area.selection_range_0based(), Some((10, 11)));
    assert_eq!(area.expression_tracks.as_ref().unwrap().scale, 4.5);
}

#[test]
fn g15_local_pan_and_redraw_use_the_visible_range_without_writing_the_project() {
    let dir = tempfile::tempdir().unwrap();
    let mut area = window(dir.path());
    let engine = area.engine.clone().unwrap();
    let before = serde_json::to_value(engine.read().unwrap().state()).unwrap();
    let revision = engine.read().unwrap().execution_revision();
    area.set_linear_viewport(10, 10);
    let ctx = egui::Context::default();
    let mut output = ctx.run_ui(egui::RawInput::default(), |ui| {
        area.render_expression_tracks(ui, 30.0, 430.0, 500.0);
    });
    output.textures_delta.clear();
    let view = area.expression_tracks.as_ref().unwrap();
    assert_eq!(view.geometry, Some((10, 10, 400.0_f32.to_bits())));
    assert_eq!(view.bands.len(), 2);
    assert_eq!(view.bands[0].glyphs[0].edges, [None, Some(20.0)]);
    assert_eq!(
        before,
        serde_json::to_value(engine.read().unwrap().state()).unwrap()
    );
    assert_eq!(revision, engine.read().unwrap().execution_revision());
    engine.write().unwrap().state_mut().sequences.remove("b");
    let mut output = ctx.run_ui(egui::RawInput::default(), |ui| {
        area.render_expression_tracks(ui, 30.0, 430.0, 500.0);
    });
    output.textures_delta.clear();
    assert!(area.expression_tracks.is_none());
}

#[test]
fn g15_stopping_discards_staged_svg_and_existing_destinations_are_protected() {
    let dir = tempfile::tempdir().unwrap();
    let mut area = window(dir.path());
    let view = area.expression_tracks.as_mut().unwrap();
    let ctx = egui::Context::default();
    let path = dir.path().join("my map.svg");
    let stage = |view: &mut TrackView| {
        let file = tempfile::NamedTempFile::new_in(dir.path()).unwrap();
        let staged = file.path().to_owned();
        let (tx, rx) = mpsc::channel();
        view.pending = Some(Mutex::new(rx));
        tx.send(Ok((file, path.clone()))).unwrap();
        staged
    };
    let staged = stage(view);
    view.scale = 7.5;
    let copy = view.clone();
    assert!(Arc::ptr_eq(&copy.tracks, &view.tracks));
    assert_eq!(copy.scale, 7.5);
    assert!(copy.pending.is_none());
    assert!(view.pending.is_some() && staged.exists());
    view.stop_waiting();
    assert!(!path.exists() && !staged.exists());
    std::fs::write(&path, "keep").unwrap();
    let staged = stage(view);
    let mut output = ctx.run_ui(egui::RawInput::default(), |ui| view.poll(ui));
    output.textures_delta.clear();
    assert_eq!(std::fs::read_to_string(&path).unwrap(), "keep");
    assert!(!staged.exists());
    assert!(view.status.contains("Choose a new SVG"));
}
