//! Synthetic inspector inputs exercise G1 and the actual G2 catalog worker offline.

use super::super::{GeneSetMemberKind, GeneSetResolveFormState};
use super::*;
use gentle_protocol::gene_sets::GeneSetResolutionReport;
use serde_json::json;
use std::{fs, time::Duration};

fn report(name: &str, ids: &[&str]) -> GeneSetResolutionReport {
    serde_json::from_value(json!({
        "schema":"gentle.gene_set_resolution.v1",
        "op_id":name,
        "request":{"source_kind":"explicit_members","members":ids},
        "requested_member_count":ids.len(),"resolved_member_count":ids.len(),
        "resolved_members":ids.iter().map(|id|json!({"gene_id":id})).collect::<Vec<_>>(),
    }))
    .unwrap()
}

fn project(engine: &Arc<RwLock<GentleEngine>>, report: GeneSetResolutionReport) -> Choice {
    let id = GentleEngine::gene_set_resolution_artifact_id(&report);
    engine
        .write()
        .unwrap()
        .upsert_gene_set_resolution_artifact(report)
        .unwrap();
    Choice { id, path: None }
}

fn file(path: PathBuf, value: serde_json::Value) -> Choice {
    fs::write(
        &path,
        serde_json::to_string_pretty(&value)
            .unwrap()
            .replace('\n', "\r\n"),
    )
    .unwrap();
    Choice {
        path: Some(path),
        ..Default::default()
    }
}

fn run_check(view: &mut GroupView, engine: &Arc<RwLock<GentleEngine>>) {
    view.check.start(engine.clone());
    let result = view
        .check
        .pending
        .take()
        .unwrap()
        .recv_timeout(Duration::from_secs(30))
        .unwrap();
    view.check.finish(result);
    assert!(view.check.pair.is_some(), "{}", view.check.status);
}

fn catalog(view: &mut GroupView, dir: &Path) {
    let path = dir.join("two groups.gmt");
    fs::write(&path, "Hit\tna\tA\r\nOther\tna\tB\r\n").unwrap();
    view.inputs.path = path.display().to_string();
    view.inputs.provider = "lab".into();
    view.inputs.version = "v1".into();
    view.inputs.kind = Some(GeneSetMemberKind::GeneId);
}

#[test]
fn gene_set_background_inspector_mixed_handoff_keeps_both_inputs_and_project_unchanged() {
    let dir = tempfile::tempdir().unwrap();
    let engine = Arc::new(RwLock::new(GentleEngine::new()));
    let mut view = GroupView::default();
    let path = dir.path().join("lab's selected genes.json");
    view.check.choices = [
        file(
            path.clone(),
            json!({"result":{"gene_set_resolution":report("selected",&["A","outside"])}}),
        ),
        project(&engine, report("assayed", &["A", "B"])),
    ];
    let before = serde_json::to_value(engine.read().unwrap().state()).unwrap();
    let revision = engine.read().unwrap().execution_revision();
    view.inputs.limma.active = true;
    view.inputs.enrichment = true;
    run_check(&mut view, &engine);
    let checked = view.check.pair.clone().unwrap();
    assert_eq!(checked.report.context_comparison, Context::Incomplete);
    assert_eq!(
        checked
            .report
            .id_overlap
            .as_ref()
            .unwrap()
            .foreground_only_gene_ids,
        ["outside"]
    );
    assert!(view.adopt_checked());
    assert!(!view.inputs.limma.active && !view.inputs.enrichment);
    assert!(view.pending.is_none() && view.report.is_none());
    fs::write(&path, b"not JSON anymore").unwrap();
    catalog(&mut view, dir.path());
    view.start_from_form(engine.clone(), &GeneSetResolveFormState::default());
    let comparison = view
        .pending
        .take()
        .unwrap()
        .recv_timeout(Duration::from_secs(30))
        .unwrap()
        .unwrap();
    assert_eq!(comparison.background_check, *checked.report);
    assert!(comparison.limma.is_none() && comparison.enrichment.is_none());
    let hits = comparison
        .groups
        .iter()
        .find(|g| g.label == "Hit")
        .unwrap()
        .overlap
        .as_ref()
        .unwrap();
    assert_eq!(
        (
            hits.foreground_hits,
            hits.foreground_total,
            hits.background_total
        ),
        (1, 1, 2)
    );
    let live = engine.read().unwrap();
    assert_eq!(live.execution_revision(), revision);
    assert_eq!(serde_json::to_value(live.state()).unwrap(), before);
}

#[test]
fn gene_set_background_inspector_rejects_replaced_project_resolution_under_same_id() {
    let dir = tempfile::tempdir().unwrap();
    let engine = Arc::new(RwLock::new(GentleEngine::new()));
    let mut view = GroupView::default();
    view.check.choices = [
        project(&engine, report("list", &["A"])),
        project(&engine, report("universe", &["A", "B"])),
    ];
    run_check(&mut view, &engine);
    assert!(view.adopt_checked());
    catalog(&mut view, dir.path());
    // Simulate a replacement after dispatch but before snapshot acquisition.
    project(&engine, report("list", &["B"]));
    view.start_from_form(engine, &GeneSetResolveFormState::default());
    let error = view
        .pending
        .take()
        .unwrap()
        .recv_timeout(Duration::from_secs(30))
        .unwrap()
        .unwrap_err();
    assert!(error.contains("inputs changed"), "{error}");
}

#[test]
fn gene_set_background_inspector_two_files_report_duplicates_ambiguity_and_missing_ids() {
    let dir = tempfile::tempdir().unwrap();
    let engine = Arc::new(RwLock::new(GentleEngine::new()));
    let mut selected = report("selected", &["A", "A", "unmapped"]);
    selected.resolved_members[0].symbol = "S".into();
    selected.resolved_members[2].gene_id = None;
    let mut background = report("background", &["A", "B"]);
    background.resolved_members[1].symbol = "S".into();
    let mut view = GroupView::default();
    view.check.choices = [
        file(dir.path().join("one.json"), json!(selected)),
        file(
            dir.path().join("two.json"),
            json!({"structuredContent":{"result":{"gene_set_resolution":background}}}),
        ),
    ];
    run_check(&mut view, &engine);
    let checked = view.check.pair.as_ref().unwrap();
    assert_eq!(
        checked.report.id_overlap.as_ref().unwrap().shared_gene_ids,
        ["A"]
    );
    let lines = checked.diagnostics.join("\n");
    for token in [
        "duplicate ID A",
        "repeated query A",
        "Row 3: missing gene ID",
        "Ambiguous symbol S: A, B",
    ] {
        assert!(lines.contains(token), "{lines}");
    }
    assert!(view.adopt_checked());
    assert!(matches!(
        view.inputs.checked.as_ref().unwrap().operands(),
        (Some(Source::Report(_)), Some(Source::Report(_)))
    ));
}

#[test]
fn gene_set_background_inspector_distinguishes_matching_zero_incompatible_and_invalid() {
    let dir = tempfile::tempdir().unwrap();
    let mut view = GroupView::default();
    let engine = Arc::new(RwLock::new(GentleEngine::new()));
    let annotated = |name: &str, gene: &str, release: &str| {
        let mut r = json!(report(name, &[gene]));
        r["contexts"] = json!([{"context_id":"ref","annotation_source":"synthetic",
            "annotation_release":release,"assembly_accession":"example.1","organism":"synthetic"}]);
        r["default_context_id"] = json!("ref");
        r
    };
    view.check.choices[0] = file(dir.path().join("one.json"), annotated("list", "A", "1"));
    for (gene, release, expected, usable) in [
        ("A", "1", Context::Matching, true),
        ("B", "1", Context::Matching, false),
        ("A", "2", Context::Incompatible, false),
        ("A", "1", Context::Invalid, false),
    ] {
        let mut r = annotated("universe", gene, release);
        if expected == Context::Invalid {
            r["default_context_id"] = json!("missing");
        }
        view.check.choices[1] = file(dir.path().join("two.json"), r);
        run_check(&mut view, &engine);
        let pair = view.check.pair.as_ref().unwrap();
        assert_eq!(pair.report.context_comparison, expected);
        assert_eq!(
            pair.report.id_overlap.is_some(),
            expected == Context::Matching
        );
        assert_eq!(pair.usable(), usable);
    }
    assert!(!view.adopt_checked());
}

#[test]
fn gene_set_background_inspector_refuses_wrong_files_and_unknown_project_ids() {
    let dir = tempfile::tempdir().unwrap();
    let bad = file(
        dir.path().join("group report.json"),
        json!({"schema":"gentle.gene_set_groups.v1"}),
    );
    assert!(bad.source().unwrap_err().contains("gene_set_resolution.v1"));
    let engine = Arc::new(RwLock::new(GentleEngine::new()));
    let mut view = GroupView::default();
    view.check.choices = [
        project(&engine, report("selection", &["A"])),
        project(&engine, report("base", &["A"])),
    ];
    run_check(&mut view, &engine);
    view.check.choices[1].id = "unknown".into();
    view.check.start(engine);
    assert!(view.check.pair.is_none());
    let error = view
        .check
        .pending
        .take()
        .unwrap()
        .recv_timeout(Duration::from_secs(30))
        .unwrap()
        .unwrap_err();
    assert!(error.contains("unknown"), "{error}");
}

#[test]
fn gene_set_background_inspector_ignores_stopped_or_stale_workers_and_clears_handoff() {
    let mut view = GroupView::default();
    view.bind_project(1, 1);
    let engine = Arc::new(RwLock::new(GentleEngine::new()));
    view.check.choices = [
        project(&engine, report("a", &["A"])),
        project(&engine, report("b", &["A"])),
    ];
    run_check(&mut view, &engine);
    assert!(view.adopt_checked());
    view.bind_project(1, 2);
    assert!(view.inputs.checked.is_none() && view.check.pair.is_none());
    assert!(view.status.contains("Check both lists again"));
    assert!(view.check.choices[0].ready());
    let (tx, rx) = mpsc::channel();
    view.check.pending = Some(rx);
    view.check.reset("Stopped waiting.");
    assert!(tx.send(Err("late".into())).is_err());
    let (tx, rx) = mpsc::channel();
    view.check.pending = Some(rx);
    view.bind_project(2, 1);
    assert!(tx.send(Err("stale".into())).is_err());
    assert!(!view.check.choices[0].ready());
}

#[test]
fn gene_set_background_inspector_renders_without_project_lists_or_catalog_at_two_widths() {
    let dir = tempfile::tempdir().unwrap();
    let mut view = GroupView::default();
    let engine = Arc::new(RwLock::new(GentleEngine::new()));
    view.check.choices = [
        file(
            dir.path().join("list.json"),
            json!(report("list", &["A", "C"])),
        ),
        file(
            dir.path().join("background.json"),
            json!(report("base", &["A", "B"])),
        ),
    ];
    run_check(&mut view, &engine);
    assert!(view.inputs.path.is_empty());
    for width in [600.0, 1100.0] {
        let ctx = egui::Context::default();
        ctx.begin_pass(egui::RawInput {
            screen_rect: Some(egui::Rect::from_min_size(
                egui::Pos2::ZERO,
                egui::vec2(width, 720.0),
            )),
            ..Default::default()
        });
        crate::egui_compat::show_central_panel_for_test_context(
            &ctx,
            egui::CentralPanel::default(),
            |ui| {
                assert!(!view.background_page(ui, &[], &engine));
            },
        );
        let mut text = Vec::new();
        for shape in crate::egui_compat::end_test_pass(&ctx).shapes {
            crate::app::tests::collect_rendered_text_from_shape(&shape.shape, &mut text);
        }
        let joined = text.join("\n");
        for expected in [
            "Check background",
            "1 of 2 distinct selected IDs",
            "Use lists in Functional groups",
            "Incomplete references",
        ] {
            assert!(joined.contains(expected), "{joined}");
        }
    }
    assert!(view.adopt_checked());
    let ctx = egui::Context::default();
    ctx.begin_pass(Default::default());
    crate::egui_compat::show_central_panel_for_test_context(
        &ctx,
        egui::CentralPanel::default(),
        |ui| {
            assert!(!super::super::catalog_form(
                ui,
                &mut view.inputs,
                &[],
                &GeneSetResolveFormState::default(),
            ));
        },
    );
    let _ = crate::egui_compat::end_test_pass(&ctx);
    assert!(view.inputs.checked.is_some());
    assert!(!view.inputs.limma.active);
}
