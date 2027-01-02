//! Sequence-window controller regressions, including in-memory GUI history fixtures.

#[test]
fn synonymous_restriction_form_requires_explicit_inputs_and_valid_bounds() {
    use super::SynonymousRestrictionInputs;
    use gentle_protocol::synonymous_restriction::SiteChange;

    let dna = DNAsequence::from_sequence("ACGT").unwrap();
    let engine = Arc::new(RwLock::new(GentleEngine::default()));
    let mut area = MainAreaDna::new(dna, Some("demo".into()), Some(engine));
    let initial = &area.synonymous_restriction_inputs;
    assert!(initial.cds_start.is_empty() && initial.cds_end.is_empty());
    assert!(initial.protein.is_empty() && initial.enzyme.is_empty());
    assert_eq!(initial.digest_candidate, 0);
    assert!(area.build_synonymous_restriction_operation().is_err());

    let filled = SynonymousRestrictionInputs {
        cds_start: " 1 ".into(),
        cds_end: "4".into(),
        protein: " X ".into(),
        enzyme: " placeholder ".into(),
        create: false,
        max_edits: 1,
        max_candidates: 7,
        digest_candidate: 2,
    };
    area.update_synonymous_restriction_inputs(filled.clone());
    let Operation::PlanSynonymousRestriction { request } =
        area.build_synonymous_restriction_operation().unwrap()
    else {
        panic!("expected shared preview operation");
    };
    assert_eq!(request.source_sequence, "demo");
    assert!(!request.inline_source);
    assert_eq!(request.cds.start_0based, 1);
    assert_eq!(request.cds.end_0based_exclusive, 4);
    assert_eq!(request.protein, "X");
    assert_eq!(request.enzyme_name, "placeholder");
    assert_eq!(request.change, SiteChange::Destroy);
    assert_eq!((request.max_edits, request.max_candidates), (1, 7));
    assert_eq!(request.digest_candidate_1based, Some(2));

    let invalid: [fn(&mut SynonymousRestrictionInputs); 8] = [
        |i| i.cds_start.clear(),
        |i| i.cds_end = "x".into(),
        |i| i.cds_start = "-1".into(),
        |i| i.cds_end = "1".into(),
        |i| i.cds_end = "5".into(),
        |i| i.protein = " ".into(),
        |i| i.enzyme.clear(),
        |i| i.digest_candidate = 8,
    ];
    for invalidate in invalid {
        let mut inputs = filled.clone();
        invalidate(&mut inputs);
        area.update_synonymous_restriction_inputs(inputs);
        assert!(area.build_synonymous_restriction_operation().is_err());
    }
    area.update_synonymous_restriction_inputs(filled);
    area.seq_id = None;
    assert!(area.build_synonymous_restriction_operation().is_err());
    area.seq_id = Some("demo".into());
    area.engine = None;
    assert!(area.build_synonymous_restriction_operation().is_err());
}

#[test]
fn synonymous_restriction_panel_labels_report_context_and_visible_caveats() {
    use super::{SynonymousRestrictionInputs, SynonymousRestrictionPreview};
    use gentle_protocol::synonymous_restriction::{
        CodonEdit, RestrictionSiteCandidate, SiteChange, SynonymousRestrictionReport,
        SynonymousRestrictionSearchLimit,
    };

    let dna = DNAsequence::from_sequence("ACGTACGTACGT").unwrap();
    let engine = Arc::new(RwLock::new(GentleEngine::default()));
    let mut area = MainAreaDna::new(dna, Some("demo".into()), Some(engine));
    for (change, heading, outcome, position_change) in [
        (SiteChange::Create, "Create", "present", "new"),
        (SiteChange::Destroy, "Destroy", "absent", "removed"),
    ] {
        area.update_synonymous_restriction_inputs(SynonymousRestrictionInputs {
            cds_start: "3".into(),
            cds_end: "9".into(),
            protein: "XX".into(),
            enzyme: "placeholder".into(),
            create: change == SiteChange::Create,
            ..Default::default()
        });
        // Distinct display tokens make a swapped coordinate or duplicate codon visible.
        let mut report = SynonymousRestrictionReport::empty("SOURCE", "MOTIF", change);
        report.has_solutions = true;
        report.candidates.push(RestrictionSiteCandidate {
            edit_count: 1,
            edits: vec![CodonEdit {
                cds_position_0based: 5,
                before: 'A',
                after: 'B',
                codon_index: 1,
                original_codon: "OLD".into(),
                modified_codon: "NEW".into(),
                amino_acid: 'X',
            }],
            modified_cds: "RESULT".into(),
            site_position_0based: Some(7),
            site_present: true,
        });
        report
            .search_limits
            .push(SynonymousRestrictionSearchLimit::CandidateLimit { limit: 1 });
        let caveats = report.nonclaims.clone();
        area.synonymous_restriction_preview = Some(SynonymousRestrictionPreview {
            seq_id: "demo".into(),
            project_stamp: area.synonymous_restriction_project_stamp().unwrap(),
            report: Box::new(report),
        });

        let ctx = egui::Context::default();
        ctx.begin_pass(egui::RawInput {
            screen_rect: Some(egui::Rect::from_min_size(
                egui::Pos2::ZERO,
                egui::vec2(1600.0, 1000.0),
            )),
            ..Default::default()
        });
        crate::egui_compat::show_central_panel_for_test_context(
            &ctx,
            egui::CentralPanel::default(),
            |ui| area.render_synonymous_restriction_ui(ui),
        );
        let texts = collect_pass_texts(&ctx);
        assert!(texts.contains(&format!("{heading} motif: MOTIF")));
        assert!(texts.contains(&format!("Motif {outcome} in the modified CDS.")));
        assert!(texts.contains(&format!(
            "First {position_change} motif start (0-based in full sequence): 7"
        )));
        for label in [
            "Original CDS: SOURCE",
            "Modified CDS: RESULT",
            "Candidate limit reached (max 1)",
            "Within CDS (0-based): base 5: A -> B; codon 1: OLD -> NEW; original amino acid: X",
        ] {
            assert!(texts.iter().any(|text| text == label), "{label}: {texts:?}");
        }
        assert!(caveats.iter().all(|note| texts.contains(note)));
        assert!(!texts.iter().any(|text| text.starts_with("Site present:")));

        // The synthetic template is not in this engine. A rejected request must clear the report.
        let op = area.build_synonymous_restriction_operation().unwrap();
        area.search_synonymous_restriction(op);
        assert!(area.synonymous_restriction_preview.is_none());
    }
}

#[test]
fn synonymous_restriction_digest_stays_current_without_an_undo_step() {
    use super::SynonymousRestrictionInputs;

    // Same inline synthetic template as the engine and CLI/MCP regressions.
    let dna = DNAsequence::from_sequence("ATGGAGTTCCCATAA").unwrap();
    let mut state = ProjectState::default();
    state.sequences.insert("demo".into(), dna.clone());
    let engine = Arc::new(RwLock::new(GentleEngine::from_state(state)));
    let mut area = MainAreaDna::new(dna, Some("demo".into()), Some(engine.clone()));
    let stamp = area.synonymous_restriction_project_stamp();
    let undo_count = engine.read().unwrap().history_summary().undo_count;
    area.update_synonymous_restriction_inputs(SynonymousRestrictionInputs {
        cds_start: "0".into(),
        cds_end: "12".into(),
        protein: "MEFP".into(),
        enzyme: "EcoRI".into(),
        digest_candidate: 1,
        ..Default::default()
    });
    let operation = area.build_synonymous_restriction_operation().unwrap();
    area.search_synonymous_restriction(operation);

    let report = area.current_synonymous_restriction_report().unwrap();
    let digest = report.digest_verification.as_ref().unwrap();
    assert_eq!(digest.candidate_1based, Some(1));
    assert!(digest.verified);
    assert_eq!(digest.original_fragment_lengths_bp, [15]);
    assert_eq!(digest.modified_fragment_lengths_bp, [4, 11]);
    assert_eq!(area.synonymous_restriction_project_stamp(), stamp);
    assert_eq!(engine.read().unwrap().history_summary().undo_count, undo_count);
}

#[test]
fn synonymous_restriction_preview_is_discarded_when_any_input_changes() {
    use super::{SynonymousRestrictionInputs, SynonymousRestrictionPreview};
    use gentle_protocol::synonymous_restriction::{SiteChange, SynonymousRestrictionReport};

    let dna = DNAsequence::from_sequence("ATG").expect("synthetic template");
    let engine = Arc::new(RwLock::new(GentleEngine::default()));
    let mut area = MainAreaDna::new(dna, Some("demo".into()), Some(engine));
    let baseline = area.synonymous_restriction_inputs.clone();
    let cases: [fn(&mut SynonymousRestrictionInputs); 8] = [
        |inputs| inputs.cds_start = "3".into(),
        |inputs| inputs.cds_end = "invalid".into(),
        |inputs| inputs.protein = "M".into(),
        |inputs| inputs.enzyme = "other".into(),
        |inputs| inputs.create = !inputs.create,
        |inputs| inputs.max_edits += 1,
        |inputs| inputs.max_candidates += 1,
        |inputs| inputs.digest_candidate = 1,
    ];
    for edit in cases {
        area.synonymous_restriction_preview = Some(SynonymousRestrictionPreview {
            seq_id: "demo".into(),
            project_stamp: area.synonymous_restriction_project_stamp().unwrap(),
            report: Box::new(SynonymousRestrictionReport::empty(
                "",
                "",
                SiteChange::Create,
            )),
        });
        area.update_synonymous_restriction_inputs(baseline.clone());
        assert!(area.current_synonymous_restriction_report().is_some());
        let mut changed = baseline.clone();
        edit(&mut changed);
        area.update_synonymous_restriction_inputs(changed);
        assert!(area.current_synonymous_restriction_report().is_none());
        area.update_synonymous_restriction_inputs(baseline.clone());
        assert!(area.current_synonymous_restriction_report().is_none());
    }
}

#[test]
fn synonymous_restriction_report_text_preserves_limits_with_and_without_hits() {
    use gentle_protocol::synonymous_restriction::{
        RestrictionSiteCandidate, SiteChange, SynonymousRestrictionReport,
        SynonymousRestrictionSearchLimit,
    };

    let mut report = SynonymousRestrictionReport::empty("", "", SiteChange::Create);
    let (summary, limits) = MainAreaDna::synonymous_restriction_report_text(&report);
    assert_eq!(summary, "No candidates found (scanned 0 codons)");
    assert!(limits.is_empty());

    report.search_limits = vec![
        SynonymousRestrictionSearchLimit::CombinationLimit {
            edit_count: 2,
            limit: 10_000,
        },
        SynonymousRestrictionSearchLimit::CandidateLimit { limit: 1 },
    ];
    let (summary, limited_without_hits) = MainAreaDna::synonymous_restriction_report_text(&report);
    assert!(summary.starts_with("No candidates found within the search limits"));
    report.candidates.push(RestrictionSiteCandidate {
        edit_count: 0,
        edits: vec![],
        modified_cds: String::new(),
        site_position_0based: None,
        site_present: true,
    });
    report.has_solutions = true;
    let (summary, limited_with_hits) = MainAreaDna::synonymous_restriction_report_text(&report);
    assert_eq!(summary, "Found 1 candidate(s), scanned 0 codons");
    assert_eq!(limited_with_hits, limited_without_hits);
    assert_eq!(
        limited_with_hits,
        [
            "Combination limit reached for 2 edits (max 10000)",
            "Candidate limit reached (max 1)",
        ]
    );
}

#[test]
fn restriction_digest_gel_preview_follows_the_current_template_and_controls() {
    let dna = DNAsequence::from_sequence("AAGAATTCCCGG").expect("synthetic template");
    let mut state = ProjectState::default();
    state.sequences.insert("template".to_string(), dna.clone());
    let engine = Arc::new(RwLock::new(GentleEngine::from_state(state)));
    let mut area = MainAreaDna::new(dna, Some("template".to_string()), Some(engine.clone()));
    area.digest_enzymes_text = " EcoRI ".to_string();
    area.preview_restriction_digest_gel("template");
    let preview = area.current_restriction_digest_gel_preview().unwrap();
    assert!(preview.output.is_ok());

    area.digest_enzymes_text = "BamHI".to_string();
    assert!(area.current_restriction_digest_gel_preview().is_none());
    area.digest_enzymes_text = " EcoRI ".to_string();
    area.pool_gel_ladders = "NEB 1kb DNA Ladder".to_string();
    assert!(area.current_restriction_digest_gel_preview().is_none());
    area.pool_gel_ladders.clear();
    area.restriction_digest_gel_buffer = gentle_protocol::GelBufferModel::Tbe;
    assert!(area.current_restriction_digest_gel_preview().is_none());
    area.preview_restriction_digest_gel("template");
    let (report, _) = area
        .current_restriction_digest_gel_preview()
        .unwrap()
        .output
        .as_ref()
        .unwrap();
    assert_eq!(
        report.effective_conditions.buffer_model,
        gentle_protocol::GelBufferModel::Tbe
    );
    area.seq_id = Some("different_template".to_string());
    assert!(area.current_restriction_digest_gel_preview().is_none());
    area.seq_id = Some("template".to_string());
    assert!(area.current_restriction_digest_gel_preview().is_some());

    engine
        .write()
        .unwrap()
        .apply(Operation::Digest {
            input: "template".to_string(),
            enzymes: vec!["EcoRI".to_string()],
            output_prefix: None,
            selection: None,
        })
        .unwrap();
    assert!(area.current_restriction_digest_gel_preview().is_none());
}

#[test]
fn restriction_digest_gel_svg_copy_matches_shared_export() {
    let dna = DNAsequence::from_sequence("AAGAATTCCCGG").expect("synthetic template");
    let mut state = ProjectState::default();
    state.sequences.insert("template".into(), dna.clone());
    let engine = Arc::new(RwLock::new(GentleEngine::from_state(state)));
    let revision = engine.read().unwrap().mutation_revision();
    let mut area = MainAreaDna::new(dna, Some("template".into()), Some(engine.clone()));
    assert!(area.current_restriction_digest_gel_svg().is_none());
    area.digest_enzymes_text = " EcoRI ".into();
    area.preview_restriction_digest_gel("template");
    let (preview_report, layout) = area
        .current_restriction_digest_gel_preview()
        .unwrap()
        .output
        .as_ref()
        .unwrap();
    assert!(preview_report.svg.is_none(), "render SVG only on request");
    let sample = layout.lanes.iter().find(|lane| !lane.is_ladder).unwrap();
    assert_eq!(sample.name, "Predicted digest (EcoRI)");

    let mut request = preview_report.request.clone();
    request.include_svg = true;
    let (shared_report, _) = engine
        .read()
        .unwrap()
        .preview_restriction_digest_gel(request)
        .unwrap();
    let copied = area.current_restriction_digest_gel_svg().unwrap();
    assert_eq!(Some(&copied), shared_report.svg.as_ref());
    assert!(copied.contains("Predicted digest"));
    assert!(copied.contains("EcoRI"));

    area.digest_enzymes_text = "BamHI".into();
    assert!(area.current_restriction_digest_gel_svg().is_none());
    area.restriction_digest_quantity_inputs.template_pmol = "2".into();
    area.preview_restriction_digest_gel("template");
    assert!(
        area.current_restriction_digest_gel_preview()
            .unwrap()
            .output
            .is_err()
    );
    assert!(area.current_restriction_digest_gel_svg().is_none());
    assert_eq!(engine.read().unwrap().mutation_revision(), revision);
    assert_eq!(engine.read().unwrap().undo_available(), 0);
}

#[test]
fn restriction_digest_fragment_map_tracks_the_requested_fragment() {
    let dna = DNAsequence::from_sequence("AAGAATTCCCGG").expect("synthetic template");
    let mut state = ProjectState::default();
    state.sequences.insert("template".into(), dna.clone());
    let engine = Arc::new(RwLock::new(GentleEngine::from_state(state)));
    let mut area = MainAreaDna::new(dna, Some("template".into()), Some(engine.clone()));
    area.digest_enzymes_text = "EcoRI".into();

    area.preview_restriction_digest_gel("template");
    assert!(area.current_restriction_digest_fragment_map_svg().is_none());
    area.restriction_digest_map_fragment = 2;
    assert!(area.current_restriction_digest_gel_preview().is_none());
    area.preview_restriction_digest_gel("template");
    let map = area.current_restriction_digest_fragment_map_svg().unwrap();
    assert!(map.contains("Predicted digest: Fragment 2"));
    let (report, _) = area
        .current_restriction_digest_gel_preview()
        .unwrap()
        .output
        .as_ref()
        .unwrap();
    assert_eq!(report.request.map_fragment_1based, Some(2));
    assert_eq!(report.fragments[1].length_bp, 9);
    assert!(map.contains("duplex core"));
    assert!(map.contains("5 bp"));

    area.restriction_digest_map_fragment = 3;
    assert!(area.current_restriction_digest_fragment_map_svg().is_none());
    area.preview_restriction_digest_gel("template");
    assert!(area.current_restriction_digest_fragment_map_svg().is_none());
    assert_eq!(engine.read().unwrap().undo_available(), 0);
    assert_eq!(engine.read().unwrap().state().sequences.len(), 1);
}

#[test]
fn restriction_digest_band_drilldown_keeps_merged_members_distinct() {
    let mut dna = DNAsequence::from_sequence("AAAGAATTCTCCAAAGAATTCTCC").unwrap();
    dna.set_circular(true);
    let mut state = ProjectState::default();
    state.sequences.insert("ring".into(), dna.clone());
    let engine = Arc::new(RwLock::new(GentleEngine::from_state(state)));
    let mut area = MainAreaDna::new(dna, Some("ring".into()), Some(engine.clone()));
    area.digest_enzymes_text = "EcoRI".into();
    area.preview_restriction_digest_gel("ring");
    let (report, layout) = area.current_restriction_digest_gel_preview()
        .unwrap().output.as_ref().unwrap();
    assert_eq!(report.fragments.len(), 2);
    assert_eq!(report.bands.len(), 1);
    assert_eq!(report.band_fragment_numbers(0), Some(vec![1, 2]));

    let context = egui::Context::default();
    let mut focused = None;
    let input = |events| egui::RawInput {
        screen_rect: Some(egui::Rect::from_min_size(egui::Pos2::ZERO, egui::vec2(820.0, 620.0))),
        events,
        ..Default::default()
    };
    let mut output = context.run_ui(input(vec![]), |ui| {
        MainAreaDna::paint_pool_gel_preview(ui, layout, Some(&mut focused));
    });
    output.textures_delta.clear();
    let band_position = output.shapes.iter().find_map(|shape| match &shape.shape {
        egui::Shape::Rect(rect) if rect.fill == egui::Color32::from_rgb(245, 158, 11) => {
            Some(rect.rect.center())
        }
        _ => None,
    }).unwrap();
    for pressed in [true, false] {
        let mut output = context.run_ui(input(vec![
            egui::Event::PointerMoved(band_position),
            egui::Event::PointerButton {
                pos: band_position, button: egui::PointerButton::Primary, pressed,
                modifiers: egui::Modifiers::NONE,
            },
        ]), |ui| MainAreaDna::paint_pool_gel_preview(ui, layout, Some(&mut focused)));
        output.textures_delta.clear();
    }
    assert_eq!(focused, Some(0));
    assert!(area.selected_restriction_digest_operation().is_none());

    let engine = engine.read().unwrap();
    let before = serde_json::to_value(engine.state()).unwrap();
    let prepared = engine.prepare_digest_fragment_map(report, 2).unwrap();
    let from_band = prepared.render().unwrap();
    let mut request = report.request.clone();
    request.map_fragment_1based = Some(2);
    let (shared, _) = engine.preview_restriction_digest_gel(request).unwrap();
    assert_eq!(Some(&from_band), shared.fragment_map_svg.as_ref());
    let mut stale = report.clone();
    stale.preview_sha256 = Some("wrong preview".into());
    let refused = engine.prepare_digest_fragment_map(&stale, 2).unwrap().render().unwrap_err();
    assert!(refused.message.contains("no longer matches"));
    assert_eq!(serde_json::to_value(engine.state()).unwrap(), before);
    assert_eq!(engine.undo_available(), 0);
    drop(engine);
    area.restriction_digest_drilldown.band = focused;
    area.restriction_digest_selected.insert(2);
    let Some(Operation::Digest { selection: Some(selection), .. }) =
        area.selected_restriction_digest_operation()
    else { panic!("expected an explicitly selected fragment"); };
    assert_eq!(selection.fragment_numbers_1based, [2]);
}

#[test]
fn restriction_digest_fragment_table_selection_is_bound_to_current_preview() {
    let dna = DNAsequence::from_sequence("AAGAATTCCCGG").unwrap();
    let mut state = ProjectState::default();
    state.sequences.insert("template".into(), dna.clone());
    let engine = Arc::new(RwLock::new(GentleEngine::from_state(state)));
    let mut area = MainAreaDna::new(dna, Some("template".into()), Some(engine.clone()));
    area.digest_enzymes_text = "EcoRI".into();
    area.preview_restriction_digest_gel("template");
    assert!(area.selected_restriction_digest_operation().is_none());
    area.restriction_digest_selected.insert(2);
    let Some(Operation::Digest { selection: Some(selection), .. }) =
        area.selected_restriction_digest_operation()
    else { panic!("expected a reviewed fragment selection"); };
    assert_eq!(selection.fragment_numbers_1based, [2]);
    area.digest_enzymes_text = "EcoRV".into();
    assert!(area.selected_restriction_digest_operation().is_none());
    area.digest_enzymes_text = "EcoRI".into();
    area.preview_restriction_digest_gel("template");
    assert!(area.restriction_digest_selected.is_empty());
    assert_eq!(engine.read().unwrap().undo_available(), 0);
    assert_eq!(engine.read().unwrap().state().sequences.len(), 1);
}

#[test]
fn restriction_digest_gel_preview_forwards_optional_quantity_without_project_changes() {
    use gentle_protocol::restriction_digest_gel::RestrictionDigestQuantity;

    let dna = DNAsequence::from_sequence("AAGAATTCCCGG").expect("synthetic template");
    let mut state = ProjectState::default();
    state.sequences.insert("template".to_string(), dna.clone());
    let engine = Arc::new(RwLock::new(GentleEngine::from_state(state)));
    let mut area = MainAreaDna::new(dna, Some("template".into()), Some(engine.clone()));
    area.digest_enzymes_text = "EcoRI".into();
    let before = serde_json::to_value(engine.read().unwrap().state()).unwrap();

    area.preview_restriction_digest_gel("template");
    let (report, _) = area.current_restriction_digest_gel_preview().unwrap().output.as_ref().unwrap();
    assert_eq!(report.request.quantity, None);
    assert_eq!(report.theoretical_molarity_per_fragment_um, None);

    area.restriction_digest_quantity_inputs.template_pmol = " 2 ".into();
    assert!(area.current_restriction_digest_gel_preview().is_none());
    area.preview_restriction_digest_gel("template");
    assert!(area.current_restriction_digest_gel_preview().unwrap().output.as_ref().unwrap_err().contains("both"));

    area.restriction_digest_quantity_inputs.volume_ul = "40".into();
    assert!(area.current_restriction_digest_gel_preview().is_none());
    area.preview_restriction_digest_gel("template");
    let (report, _) = area.current_restriction_digest_gel_preview().unwrap().output.as_ref().unwrap();
    assert_eq!(report.request.quantity, Some(RestrictionDigestQuantity {
        template_pmol: 2.0,
        final_digest_volume_ul: 40.0,
    }));
    assert_eq!(report.theoretical_molarity_per_fragment_um, Some(0.05));

    area.restriction_digest_quantity_inputs.volume_ul = "0".into();
    assert!(area.current_restriction_digest_gel_preview().is_none());
    area.preview_restriction_digest_gel("template");
    assert!(area.current_restriction_digest_gel_preview().unwrap().output.as_ref().unwrap_err().contains("must be positive"));
    let engine = engine.read().unwrap();
    assert_eq!(serde_json::to_value(engine.state()).unwrap(), before);
    assert_eq!(engine.undo_available(), 0);
}

#[test]
fn linear_map_uses_remaining_pane_height_below_comparison_controls() {
    let mut dna = DNAsequence::from_sequence(&"A".repeat(125)).unwrap();
    dna.set_name("Synthetic test template");
    dna.set_circular(false);
    let mut viewer = MainAreaDna::new(dna, Some("tpl".into()), None);
    let ctx = egui::Context::default();
    let screen = egui::Rect::from_min_size(egui::Pos2::ZERO, egui::vec2(864.0, 288.0));
    let mut output = ctx.run_ui(
        egui::RawInput {
            screen_rect: Some(screen),
            ..Default::default()
        },
        |ui| viewer.render_middle_with_auxiliary_windows(&ctx, ui, false),
    );
    output.textures_delta.clear();
    let crate::render_dna::RenderDna::Linear(renderer) = &viewer.map_dna else {
        panic!("expected linear map")
    };
    let area = *renderer.read().unwrap().area();
    assert!(
        screen.contains_rect(area),
        "map extends past the pane: {area:?}"
    );
    assert!(
        area.height() > screen.height() * 0.7,
        "collapsed map: {area:?}"
    );
    assert!(
        !output
            .shapes
            .iter()
            .any(|s| matches!(&s.shape, egui::Shape::Text(t)
        if t.galley.text() == "+0.0 px"))
    );
}

#[test]
fn circular_map_uses_available_canvas_with_and_without_split() {
    for (width, split) in [(1200.0, false), (1200.0, true), (760.0, true)] {
        let mut dna = DNAsequence::from_sequence(&"ACGT".repeat(300)).unwrap();
        dna.set_circular(true);
        let mut viewer = MainAreaDna::new(dna, Some("circle".into()), None);
        viewer.show_map = true;
        viewer.set_split_sequence_view(split);
        let context = egui::Context::default();
        let mut output = context.run_ui(
            egui::RawInput {
                screen_rect: Some(egui::Rect::from_min_size(egui::Pos2::ZERO, egui::vec2(width, 800.0))),
                ..Default::default()
            },
            |ui| viewer.render_inside_without_auxiliary_windows(ui),
        );
        output.textures_delta.clear();
        let backbone = output.shapes.iter().find_map(|clipped| match &clipped.shape {
            egui::Shape::Circle(circle) if circle.stroke == *crate::render_dna_circular::BLACK_1 => {
                Some((circle, clipped.clip_rect))
            }
            _ => None,
        });
        let (circle, clip) = backbone.expect("circular map backbone");
        let canvas_side = clip.width().min(clip.height());
        let row_height = context.global_style().spacing.interact_size.y;
        assert!(
            canvas_side.is_finite() && canvas_side > 2.0 * row_height,
            "map canvas collapsed to controls at width {width}, split {split}: {clip:?}"
        );
        // Fit uses 70% of the shorter canvas side as the backbone diameter.
        let diameter_fraction = 2.0 * circle.radius / canvas_side;
        assert!(
            (diameter_fraction - 0.70).abs() <= 0.01,
            "map used {:.1}% of the canvas at width {width}, split {split}",
            100.0 * diameter_fraction
        );
        assert!(
            clip.contains_rect(circle.visual_bounding_rect()),
            "map backbone was clipped at width {width}, split {split}: {clip:?}"
        );
    }
}

#[test]
fn split_sequence_view_reuses_selection_without_persisting_navigation() {
    let mut dna = DNAsequence::from_sequence(&"A".repeat(1000)).unwrap();
    dna.set_circular(false);
    let mut state = ProjectState::default();
    state.sequences.insert("split".to_string(), dna.clone());
    let engine = Arc::new(RwLock::new(GentleEngine::from_state(state)));
    let mut area = MainAreaDna::new(dna, Some("split".to_string()), Some(engine.clone()));
    area.set_linear_viewport(80, 200);
    area.refresh_from_engine_settings();
    let before = serde_json::to_value(engine.read().unwrap().state()).unwrap();

    assert!(!area.sequence_view_docks_right(1200.0));
    area.set_split_sequence_view(true);
    assert!(area.sequence_view_docks_right(1200.0));
    assert!(!area.sequence_view_docks_right(600.0));
    assert!(area.split_sequence_view.unwrap().follow_selection);
    let wide_dock = area.sequence_dock_panel("text", "window", 1200.0, 800.0).0;
    let narrow_dock = area.sequence_dock_panel("text", "window", 600.0, 800.0).0;
    assert_ne!(wide_dock, narrow_dock);
    area.set_linear_viewport(550, 100);
    area.set_linear_vertical_offset_px(35.0);
    area.select_base_from_sequence_text(200);
    area.refresh_from_engine_settings();
    assert_eq!(area.current_linear_viewport(), (550, 100, 1000));
    assert_eq!(area.current_linear_vertical_offset_px(), 35.0);
    assert_eq!(area.current_selection_range_0based(), Some((200, 201)));
    assert_eq!(area.dna_display.read().unwrap().sequence_text_selected_base(), Some(200));
    assert_eq!(area.get_selected_feature_id(), None);

    area.set_split_sequence_view(false);
    assert_eq!(area.current_linear_viewport(), (80, 200, 1000));
    assert_eq!(area.current_selection_range_0based(), Some((200, 201)));
    assert_eq!(area.dna_display.read().unwrap().sequence_text_selected_base(), None);
    assert_eq!(serde_json::to_value(engine.read().unwrap().state()).unwrap(), before);
    area.set_split_sequence_view(true);
    assert_ne!(wide_dock, area.sequence_dock_panel("text", "window", 1200.0, 800.0).0);
}

#[test]
fn split_sequence_text_link_yields_to_a_map_selection() {
    let mut display = crate::dna_display::DnaDisplay::default();
    display.select_base_from_sequence_text(200, 1000);
    let drag_preview = Selection::new(380, 420, 1000);
    assert!(display.set_map_selection_preview(Some(drag_preview.clone())));
    assert_eq!(display.sequence_text_selected_base(), None);
    assert_eq!(display.map_selection(), Some(drag_preview.clone()));
    assert!(display.set_map_selection_preview(None));
    assert_eq!(display.sequence_text_selected_base(), Some(200));
    display.select(drag_preview);
    assert_eq!(display.sequence_text_selected_base(), None);
}

#[test]
fn annotated_format_parity_gui_export_extension_selection() {
    use crate::engine::ExportFormat;
    for path in ["sequence.embl", "sequence.emb", "sequence.EMBL"] {
        assert!(matches!(
            MainAreaDna::infer_export_format(path),
            ExportFormat::Embl
        ));
    }
    assert!(matches!(
        MainAreaDna::infer_export_format("sequence.gb"),
        ExportFormat::GenBank
    ));
    assert!(matches!(
        MainAreaDna::infer_export_format("sequence.fasta"),
        ExportFormat::Fasta
    ));
}

use super::{
    CrypticSplicingStrand, DnaPresentationMode, FEATURE_TREE_DEFERRED_AUTO_LOAD_MAX_FEATURES,
    FeatureCopyPayloadKind, LINEAR_TOPOLOGY_SWITCH_MAX_INITIAL_SPAN_BP, MainAreaDna,
    PcrDesignerMode, PcrPaintRole, PrimaryMapMode, QpcrTranscriptIntentUiMode,
    RnaReadConcatemerSubsetMode, RnaReadInterpretOpsUiState, RnaReadTask, RnaReadTaskMessage,
    RnaReadTaskOutcome, SPLICING_ATTRACT_EAGER_BOUNDARY_THRESHOLD,
    SequencingConfirmationOverviewSelection, SequencingConfirmationPresentationFocus,
    SequencingConfirmationReviewFocusKind,
    SplicingIntronSignalKey, SplicingIntronSignalRow, SplicingLaneCanvasStyle,
    ViewSvgExportProfile,
    auxiliary_workspaces::LocusEvidenceResourceReadiness,
    feature_location_editor_ui::{FeatureEditorMode, FeatureRecordQualifierUiRow},
};

#[test]
fn dna_toolbar_panel_starts_tall_enough_for_action_rows_and_remains_resizable() {
    assert_eq!(
        MainAreaDna::top_panel_height_range(240.0),
        (108.0, 100.0, 108.0)
    );
    assert_eq!(
        MainAreaDna::top_panel_height_range(600.0),
        (180.0, 100.0, 270.0)
    );
    assert_eq!(
        MainAreaDna::top_panel_height_range(860.0),
        (258.0, 100.0, 387.0)
    );
    assert_eq!(
        MainAreaDna::top_panel_height_range(1200.0),
        (360.0, 100.0, 420.0)
    );
}
use crate::{
    dna_display::{ConstructReasoningOverlay, ConstructReasoningOverlaySpan, Selection},
    dna_sequence::DNAsequence,
    engine::{
        AlternativePromoterComparisonRow, AnnotationCandidateSummary, AttractRegionClass,
        AttractSpeciesMatchMode, AttractSplicingEvidenceHitRow, AttractSplicingEvidenceSettings,
        AttractSplicingEvidenceView, ConstructReasoningInspectionAction, ConstructRole,
        CutRunAlignConfig, CutRunInputFormat, CutRunReadLayout,
        CutRunRegulatoryTfbsConfirmationStatus, CutRunSeedFilterConfig, DotplotMode,
        DotplotOverlayAnchorExonRef, DotplotOverlayXAxisMode, DotplotView, EditableStatus, Engine,
        EngineError, ErrorCode, EvidenceClass, FeatureLocationEditStrand,
        FeatureRecordCurationOutcome, FlexibilityModel, FlexibilityTrack,
        GeneIsoformEvidenceReport, GenomicMotifEvidenceReport, GentleEngine,
        LinearSequenceLetterLayoutMode, OpResult, Operation, PairwiseAlignmentMode,
        Primer3Progress, PrimerDesignBackend, PrimerDesignPairConstraint, PrimerDesignProgress,
        PrimerDesignSideConstraint, ProbeRegionEvidenceInterpretationReport,
        ProbeRegionEvidenceMappingRow, ProjectState, PromoterExpressionEvidenceInput,
        PromoterReporterCandidateSet, ProtocolCartoonPreviewTelemetry,
        QpcrTranscriptSpecificityEvidence, QpcrTranscriptTargeting, QpcrTranscriptTargetingMode,
        RestrictionCloningPcrHandoffMode, RestrictionEnzymeDisplayMode, RnaReadAlignmentEffect,
        RnaReadAlignmentInspection, RnaReadAlignmentInspectionRow, RnaReadHitSelection,
        RnaReadInputFormat, RnaReadInterpretProgress, RnaReadInterpretationHit,
        RnaReadInterpretationProfile, RnaReadInterpretationReport,
        RnaReadInterpretationReportSummary, RnaReadIsoformSupportRow, RnaReadIsoformTriageBin,
        RnaReadMappingHit, RnaReadOriginMode, RnaReadReportMode, RnaReadScoreDensityVariant,
        RnaReadSeedFilterConfig, RnaReadSeedHistogramBin, RnaReadTopHitPreview,
        RnaSeedHashCatalogEntry, RnaSeedHashTemplateAuditEntry,
        SEQUENCING_CONFIRMATION_REPORT_SCHEMA, SEQUENCING_TRACE_RECORD_SCHEMA,
        SequenceAlignmentReport, SequenceGenomeAnchorSummary, SequencingConfirmationEvidenceKind,
        SequencingConfirmationReadResult,
        SequencingConfirmationReport, SequencingConfirmationStatus,
        SequencingConfirmationTargetKind, SequencingConfirmationTargetResult,
        SequencingConfirmationVariantRow, SequencingPrimerOrientation,
        SequencingPrimerOverlayReport, SequencingPrimerOverlaySuggestion,
        SequencingPrimerProblemKind, SequencingPrimerProposalRow, SequencingTraceChannelData,
        SequencingTraceFormat, SequencingTraceImportReport, SequencingTraceRecord,
        SplicingScopePreset, TfbsScoreTrackReport, TfbsScoreTrackValueKind,
        TfbsTrackSimilarityRankingMetric, TfbsTrackSimilarityReport, VariantPromoterContextReport,
        parse_required_usize_or_formula_text_on_sequence,
    },
    engine_shell::{ShellCommand, parse_shell_line},
    enzymes::active_restriction_enzymes,
    feature_expert::{
        FeatureExpertView, GeneLocusEvidenceDisplayReport, GeneLocusScaleBarMode,
        IsoformArchitectureExpertView, RestrictionSiteExpertView, SplicingBoundaryMarker,
        SplicingExonSummary, SplicingExpertView, SplicingIntronSignal, SplicingJunctionArc,
        SplicingMatrixRow, SplicingRange, SplicingTranscriptLane,
    },
    linear_base_routing::{LinearBaseRenderMode, LinearBaseRoutePolicy},
    protocol_cartoon::pcr_oe_substitution_geometry_bindings,
};
use eframe::egui;
use gb_io::seq::{Feature, Location};
use serde_json::json;
use std::{
    collections::{BTreeMap, BTreeSet},
    fs,
    path::Path,
    sync::{Arc, Mutex, RwLock, atomic::AtomicBool, mpsc},
    time::{Duration, Instant},
};
use tempfile::{TempDir, tempdir};

fn gui_shell_history_area() -> (MainAreaDna, Arc<RwLock<GentleEngine>>) {
    // Hand-crafted in-memory sequence; no biological reference or filesystem I/O.
    let dna = DNAsequence::from_sequence("ACGTACGTACGT").expect("synthetic sequence");
    let mut state = ProjectState::default();
    state.sequences.insert("toy".to_string(), dna.clone());
    let engine = Arc::new(RwLock::new(GentleEngine::from_state(state)));
    let mut area = MainAreaDna::new(dna, Some("toy".to_string()), Some(Arc::clone(&engine)));
    area.shell_command_text = "help".to_string();
    area.save_engine_ops_state();
    (area, engine)
}

#[test]
fn gui_shell_history_undo_redo_preserves_redo_and_saved_prompt() {
    for (undo, redo) in [("history undo", "history redo"), ("/undo", "/redo")] {
        let (mut area, engine) = gui_shell_history_area();
        let key = area.engine_ops_state_key();
        let saved = engine.read().expect("engine").state().metadata[&key].clone();
        area.shell_command_text = "display hide features".to_string();
        area.run_shell_command();
        assert!(
            area.op_status.starts_with("shell ok:"),
            "{}",
            area.op_status
        );
        assert!(!engine.read().expect("engine").state().display.show_features);

        area.shell_command_text = undo.to_string();
        area.run_shell_command();
        {
            let guard = engine.read().expect("engine");
            assert!(
                area.op_status.starts_with("shell ok:"),
                "{}",
                area.op_status
            );
            assert!(guard.state().display.show_features);
            assert_eq!(guard.history_summary().redo_count, 1);
            assert_eq!(guard.state().metadata[&key], saved);
        }

        area.shell_command_text = redo.to_string();
        area.run_shell_command();
        let guard = engine.read().expect("engine");
        assert!(
            area.op_status.starts_with("shell ok:"),
            "{}",
            area.op_status
        );
        assert!(!guard.state().display.show_features);
        assert_eq!(guard.history_summary().undo_count, 1);
        assert_eq!(guard.history_summary().redo_count, 0);
        assert_eq!(guard.state().metadata[&key], saved);
    }
}

#[test]
fn gui_shell_history_inspection_between_undo_and_redo_keeps_redo() {
    let (mut area, engine) = gui_shell_history_area();
    let key = area.engine_ops_state_key();
    let saved = engine.read().expect("engine").state().metadata[&key].clone();
    for command in ["display hide features", "history undo"] {
        area.shell_command_text = command.to_string();
        area.run_shell_command();
        assert!(
            area.op_status.starts_with("shell ok:"),
            "{}",
            area.op_status
        );
    }
    for command in [
        "state-summary",
        "features query toy",
        "history status",
        "help",
    ] {
        area.shell_command_text = command.to_string();
        area.run_shell_command();
        let guard = engine.read().expect("engine");
        assert!(
            area.op_status.starts_with("shell ok:"),
            "{}",
            area.op_status
        );
        assert_eq!(guard.history_summary().redo_count, 1, "{command}");
        assert_eq!(guard.state().metadata[&key], saved, "{command}");
    }
    area.shell_command_text = "history redo".to_string();
    area.run_shell_command();
    assert!(
        area.op_status.starts_with("shell ok:"),
        "{}",
        area.op_status
    );
    assert!(!engine.read().expect("engine").state().display.show_features);
}

#[test]
fn gui_shell_history_failed_commands_do_not_discard_redo() {
    let (mut area, engine) = gui_shell_history_area();
    for command in ["display hide features", "history undo"] {
        area.shell_command_text = command.to_string();
        area.run_shell_command();
        assert!(
            area.op_status.starts_with("shell ok:"),
            "{}",
            area.op_status
        );
    }
    for (command, expected_status) in [
        ("history not-a-command", "shell parse error:"),
        ("op '{}'", "shell error:"),
    ] {
        area.shell_command_text = command.to_string();
        area.run_shell_command();
        assert!(
            area.op_status.starts_with(expected_status),
            "{}",
            area.op_status
        );
        assert_eq!(
            engine.read().expect("engine").history_summary().redo_count,
            1
        );
    }
    area.shell_command_text = "history redo".to_string();
    area.run_shell_command();
    assert!(
        area.op_status.starts_with("shell ok:"),
        "{}",
        area.op_status
    );
    assert!(!engine.read().expect("engine").state().display.show_features);
}

#[test]
fn gui_shell_history_new_operation_still_discards_redo() {
    let (mut area, engine) = gui_shell_history_area();
    for command in ["display hide features", "history undo", "display show tfbs"] {
        area.shell_command_text = command.to_string();
        area.run_shell_command();
        assert!(
            area.op_status.starts_with("shell ok:"),
            "{}",
            area.op_status
        );
    }
    let guard = engine.read().expect("engine");
    assert!(guard.state().display.show_features);
    assert!(guard.state().display.show_tfbs);
    assert_eq!(guard.history_summary().redo_count, 0);
    drop(guard);
    area.shell_command_text = "history redo".to_string();
    area.run_shell_command();
    assert!(
        area.shell_output_text
            .ends_with("ERROR: No operation to redo\n")
    );
}

#[test]
fn gui_shell_history_explicit_ui_side_edit_still_discards_redo() {
    let (mut area, engine) = gui_shell_history_area();
    for command in ["display hide features", "history undo"] {
        area.shell_command_text = command.to_string();
        area.run_shell_command();
        assert!(
            area.op_status.starts_with("shell ok:"),
            "{}",
            area.op_status
        );
    }
    assert_eq!(
        engine.read().expect("engine").history_summary().redo_count,
        1
    );
    area.digest_enzymes_text = "EcoRI".to_string();
    area.save_engine_ops_state();
    let key = area.engine_ops_state_key();
    let guard = engine.read().expect("engine");
    assert_eq!(guard.history_summary().redo_count, 0);
    assert_eq!(guard.state().metadata[&key]["digest_enzymes_text"], "EcoRI");
}

#[test]
fn cutrun_tfbs_confirmation_label_covers_occupancy_support_statuses() {
    assert_eq!(
        MainAreaDna::cutrun_tfbs_confirmation_label(
            CutRunRegulatoryTfbsConfirmationStatus::Confirmed
        ),
        "confirmed"
    );
    assert_eq!(
        MainAreaDna::cutrun_tfbs_confirmation_label(CutRunRegulatoryTfbsConfirmationStatus::Nearby),
        "nearby"
    );
    assert_eq!(
        MainAreaDna::cutrun_tfbs_confirmation_label(CutRunRegulatoryTfbsConfirmationStatus::Absent),
        "absent"
    );
    assert_eq!(
        MainAreaDna::cutrun_tfbs_confirmation_label(
            CutRunRegulatoryTfbsConfirmationStatus::MotifPoor
        ),
        "motif-poor"
    );
    assert_eq!(
        MainAreaDna::cutrun_tfbs_confirmation_label(
            CutRunRegulatoryTfbsConfirmationStatus::Unconfirmed
        ),
        "unconfirmed"
    );
}

#[test]
fn cryptic_splicing_gui_builds_one_typed_source_request() {
    let dna = DNAsequence::from_sequence(&"A".repeat(200)).expect("sequence");
    let mut area = MainAreaDna::new(dna, Some("screen_source".to_string()), None);
    area.cryptic_splicing_start_1based = "11".to_string();
    area.cryptic_splicing_end_1based = "180".to_string();
    area.cryptic_splicing_reverse = true;
    area.cryptic_splicing_insert_start_1based = "21".to_string();
    area.cryptic_splicing_insert_end_1based = "170".to_string();
    area.cryptic_splicing_cds_feature_id = "3".to_string();
    area.cryptic_splicing_min_intron_bp = "40".to_string();
    area.cryptic_splicing_max_intron_bp = "120".to_string();
    area.cryptic_splicing_max_candidates = "75".to_string();
    area.cryptic_splicing_use_maxent = true;
    area.cryptic_splicing_expected_model_fingerprint = "sha256:expected".to_string();

    let request = area
        .cryptic_splicing_request_from_controls()
        .expect("typed request");
    assert_eq!(request.seq_id, "screen_source");
    assert_eq!((request.start_1based, request.end_1based), (11, 180));
    assert_eq!(request.strand, CrypticSplicingStrand::Reverse);
    assert_eq!(
        request
            .insert_span
            .map(|span| (span.start_1based, span.end_1based)),
        Some((21, 170))
    );
    assert_eq!(request.cds_feature_id, Some(3));
    assert_eq!(
        (request.min_pseudo_intron_bp, request.max_pseudo_intron_bp),
        (40, 120)
    );
    assert_eq!(request.max_candidate_pairs, 75);
    assert_eq!(
        request.model_policy,
        gentle_protocol::CrypticSplicingModelPolicy::UseActiveMaxent
    );
    assert_eq!(
        request.expected_model_fingerprint_sha256.as_deref(),
        Some("sha256:expected")
    );
}

#[test]
fn cryptic_splicing_gui_worker_is_read_only_and_caches_content_identity() {
    let dna = DNAsequence::from_sequence(
        "AAAGTCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCAGAAA",
    )
    .expect("sequence");
    let mut state = ProjectState::default();
    state
        .sequences
        .insert("screen_source".to_string(), dna.clone());
    let engine = Arc::new(RwLock::new(GentleEngine::from_state(state)));
    let revision_before = engine.read().expect("engine").mutation_revision();
    let mut area = MainAreaDna::new(
        dna,
        Some("screen_source".to_string()),
        Some(Arc::clone(&engine)),
    );
    area.cryptic_splicing_min_intron_bp = "20".to_string();
    area.cryptic_splicing_max_intron_bp = "100".to_string();
    area.start_cryptic_splicing_screen();
    assert!(area.cryptic_splicing_task.is_some());

    let ctx = egui::Context::default();
    for _ in 0..100 {
        area.poll_cryptic_splicing_task(&ctx);
        if area.cryptic_splicing_task.is_none() {
            break;
        }
        std::thread::sleep(Duration::from_millis(5));
    }
    let report = area
        .cryptic_splicing_report
        .as_ref()
        .expect("cached report");
    let cache_key = area
        .cryptic_splicing_cache_key
        .as_ref()
        .expect("content cache key");
    assert_eq!(
        cache_key.effective_input_sha256,
        report.effective_input_sha256
    );
    assert!(report.op_id.is_some());
    assert_eq!(
        engine.read().expect("engine").mutation_revision(),
        revision_before
    );
}

fn make_feature(kind: &str, qualifiers: Vec<(&str, &str)>) -> Feature {
    Feature {
        kind: kind.to_string().into(),
        location: Location::simple_range(0, 10),
        qualifiers: qualifiers
            .into_iter()
            .map(|(key, value)| (key.to_string().into(), Some(value.to_string())))
            .collect(),
    }
}

fn primary_press_input(pos: egui::Pos2, pressed: bool) -> egui::RawInput {
    egui::RawInput {
        events: vec![
            egui::Event::PointerMoved(pos),
            egui::Event::PointerButton {
                pos,
                button: egui::PointerButton::Primary,
                pressed,
                modifiers: egui::Modifiers::default(),
            },
        ],
        ..Default::default()
    }
}

fn with_linear_map_response(
    ctx: &egui::Context,
    raw_input: egui::RawInput,
    rect: egui::Rect,
    inspect: impl FnOnce(&egui::Response),
) {
    ctx.begin_pass(raw_input);
    crate::egui_compat::show_central_panel_for_test_context(
        ctx,
        egui::CentralPanel::default(),
        |ui| {
            let response = ui.interact(
                rect,
                ui.make_persistent_id("linear_map_drag_origin_guard_test"),
                egui::Sense::click_and_drag(),
            );
            inspect(&response);
        },
    );
    crate::egui_compat::discard_test_pass_output(&ctx);
}

fn probe_region_validation_fixture_dir() -> String {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("test_files/fixtures/probe_region_outputs/clariom_e_mtab_14704_tp73_validation")
        .to_string_lossy()
        .to_string()
}

fn add_tp73_probe_region_validation_transcripts(dna: &mut DNAsequence) {
    dna.features_mut().push(Feature {
        kind: "mRNA".into(),
        location: Location::Join(vec![
            Location::simple_range(4, 43),
            Location::simple_range(54, 80),
            Location::simple_range(104, 135),
        ]),
        qualifiers: vec![
            ("gene".into(), Some("TP73".to_string())),
            ("transcript_id".into(), Some("TP73-201".to_string())),
            ("label".into(), Some("TP73-201".to_string())),
            ("strand".into(), Some("+".to_string())),
        ],
    });
    dna.features_mut().push(Feature {
        kind: "mRNA".into(),
        location: Location::Join(vec![
            Location::simple_range(4, 43),
            Location::simple_range(74, 100),
            Location::simple_range(144, 175),
        ]),
        qualifiers: vec![
            ("gene".into(), Some("TP73".to_string())),
            ("transcript_id".into(), Some("TP73-202".to_string())),
            ("label".into(), Some("TP73-202".to_string())),
            ("strand".into(), Some("+".to_string())),
        ],
    });
}

fn make_tp73_probe_region_validation_engine() -> GentleEngine {
    let mut dna =
        DNAsequence::from_sequence(&"A".repeat(256)).expect("valid TP73 validation sequence");
    add_tp73_probe_region_validation_transcripts(&mut dna);
    let mut state = ProjectState::default();
    state.sequences.insert("array_slice".to_string(), dna);
    state.metadata.insert(
        "provenance".to_string(),
        json!({
            "genome_extractions": [
                {
                    "seq_id": "array_slice",
                    "genome_id": "hg38",
                    "chromosome": "chr1",
                    "start_1based": 3652516,
                    "end_1based": 3736201,
                    "anchor_strand": "+",
                    "anchor_verified": true,
                    "recorded_at_unix_ms": 123
                }
            ]
        }),
    );
    GentleEngine::from_state(state)
}

fn make_tp73_probe_region_validation_area() -> MainAreaDna {
    let engine = make_tp73_probe_region_validation_engine();
    let dna = engine
        .state()
        .sequences
        .get("array_slice")
        .expect("array slice")
        .clone();
    let mut area = MainAreaDna::new(dna, Some("array_slice".to_string()), None);
    area.engine = Some(Arc::new(RwLock::new(engine)));
    area.probe_region_output_dir = probe_region_validation_fixture_dir();
    area.probe_region_projection_seq_id = "array_slice".to_string();
    area
}

fn make_tp73_probe_region_validation_area_with_splicing_view_and_report() -> (
    MainAreaDna,
    SplicingExpertView,
    ProbeRegionEvidenceInterpretationReport,
) {
    let mut area = make_tp73_probe_region_validation_area();
    area.probe_region_projection_contrasts = "AdTAp73alpha-AdGFP".to_string();
    area.probe_region_projection_level = "pm_probe".to_string();
    area.probe_region_projection_min_abs_logfc = "0.5".to_string();
    area.probe_region_projection_max_features = "20".to_string();
    area.probe_region_projection_clear_existing = true;
    area.project_probe_region_output_for_current_path();

    area.probe_region_interpretation_gene_label = "TP73".to_string();
    area.probe_region_interpretation_level = "pm_probe".to_string();
    area.probe_region_interpretation_min_abs_logfc = "0.5".to_string();
    area.probe_region_interpretation_output_path.clear();
    area.interpret_probe_region_evidence_for_current_sequence();
    let report = area
        .cached_probe_region_interpretation
        .as_ref()
        .expect("cached probe-region interpretation")
        .clone();

    area.focus_feature(0);
    area.refresh_description_cache();
    let view = match area.description_cache_expert_view.as_ref() {
        Some(FeatureExpertView::Splicing(view)) => view.clone(),
        other => panic!("expected splicing view, got {other:?}"),
    };

    (area, view, report)
}

#[test]
fn linear_map_drag_handler_rejects_press_origin_outside_map() {
    let mut dna = DNAsequence::from_sequence(&"ACGT".repeat(64)).expect("sequence");
    dna.set_circular(false);
    let mut area = MainAreaDna::new(dna, None, None);
    let ctx = egui::Context::default();
    let map_rect = egui::Rect::from_min_size(egui::pos2(40.0, 40.0), egui::vec2(240.0, 96.0));
    let outside_press = egui::pos2(12.0, 70.0);
    let inside_drag = egui::pos2(80.0, 70.0);

    with_linear_map_response(
        &ctx,
        primary_press_input(outside_press, true),
        map_rect,
        |_| {},
    );
    area.linear_drag_selection_anchor_bp = Some(3);
    area.linear_pan_drag_origin_bp = Some((5, 7.0));
    area.pcr_paint_drag_interval = Some((PcrPaintRole::Roi, 3, 4));

    with_linear_map_response(
        &ctx,
        egui::RawInput {
            events: vec![egui::Event::PointerMoved(inside_drag)],
            ..Default::default()
        },
        map_rect,
        |response| {
            assert!(response.rect.contains(inside_drag));
            area.handle_linear_map_drag_for_pcr_paint(response, &ctx);
        },
    );

    assert_eq!(area.linear_drag_selection_anchor_bp, None);
    assert_eq!(area.linear_pan_drag_origin_bp, None);
    assert_eq!(area.pcr_paint_drag_interval, None);
}

#[test]
fn linear_map_drag_handler_rejects_drag_owned_by_other_widget() {
    let mut dna = DNAsequence::from_sequence(&"ACGT".repeat(64)).expect("sequence");
    dna.set_circular(false);
    let mut area = MainAreaDna::new(dna, None, None);
    let ctx = egui::Context::default();
    let map_rect = egui::Rect::from_min_size(egui::pos2(40.0, 40.0), egui::vec2(240.0, 96.0));
    let press_inside_map = egui::pos2(80.0, 70.0);

    with_linear_map_response(
        &ctx,
        primary_press_input(press_inside_map, true),
        map_rect,
        |response| {
            assert!(response.rect.contains(press_inside_map));
            ctx.set_dragged_id(egui::Id::unique("hosted_window_resize_drag_owner"));
            area.linear_drag_selection_anchor_bp = Some(3);
            area.linear_pan_drag_origin_bp = Some((5, 7.0));
            area.pcr_paint_drag_interval = Some((PcrPaintRole::Roi, 3, 4));
            area.handle_linear_map_drag_for_pcr_paint(response, &ctx);
        },
    );

    assert_eq!(area.linear_drag_selection_anchor_bp, None);
    assert_eq!(area.linear_pan_drag_origin_bp, None);
    assert_eq!(area.pcr_paint_drag_interval, None);
}

#[test]
fn sequence_description_panel_text_unwraps_prose_but_keeps_metadata_rows() {
    let lines = vec![
        "REFSEQ INFORMATION: The reference sequence is identical to".to_string(),
        "CM000663.2.".to_string(),
        String::new(),
        "The DNA sequence is composed of genomic sequence, primarily".to_string(),
        "finished clones that were sequenced as part of the Human Genome".to_string(),
        "Project.".to_string(),
        String::new(),
        "##Genome-Annotation-Data-START##".to_string(),
        "Annotation Pipeline         :: NCBI eukaryotic genome annotation".to_string(),
        "pipeline".to_string(),
        "Annotation Method           :: Best-placed RefSeq; Gnomon;".to_string(),
        "RefSeqFE; cmsearch; tRNAscan-SE".to_string(),
        "##Genome-Annotation-Data-END##".to_string(),
    ];

    let text = MainAreaDna::sequence_description_panel_text(&lines);

    assert!(text.contains("identical to CM000663.2."));
    assert!(
        text.contains(
            "The DNA sequence is composed of genomic sequence, primarily finished clones"
        )
    );
    assert!(
        text.contains("Annotation Pipeline         :: NCBI eukaryotic genome annotation pipeline")
    );
    assert!(text.contains(
        "Annotation Method           :: Best-placed RefSeq; Gnomon; RefSeqFE; cmsearch; tRNAscan-SE"
    ));
    assert!(!text.contains("identical to\nCM000663.2."));
}

#[test]
fn feature_copy_identifier_prefers_transcript_id() {
    let feature = make_feature(
        "mRNA",
        vec![
            ("gene", "TP73"),
            ("transcript_id", "NM_005427.4"),
            ("product", "tumor protein p73, transcript variant 1"),
        ],
    );

    assert_eq!(
        MainAreaDna::feature_copy_payload(&feature, FeatureCopyPayloadKind::Identifier),
        "NM_005427.4"
    );
}

#[test]
fn feature_copy_description_prefers_product_text() {
    let feature = make_feature(
        "mRNA",
        vec![
            ("transcript_id", "NM_005427.4"),
            ("product", "tumor protein p73, transcript variant 1"),
        ],
    );

    assert_eq!(
        MainAreaDna::feature_copy_payload(&feature, FeatureCopyPayloadKind::Description),
        "tumor protein p73, transcript variant 1"
    );
}

#[test]
fn feature_copy_popup_text_includes_title_range_and_details() {
    let feature = make_feature(
        "mRNA",
        vec![
            ("transcript_id", "NM_005427.4"),
            ("product", "tumor protein p73, transcript variant 1"),
            ("gene", "TP73"),
        ],
    );

    let text = MainAreaDna::feature_copy_payload(&feature, FeatureCopyPayloadKind::PopupText);

    assert!(text.contains("NM_005427.4"));
    assert!(text.contains("1..10 (10 bp)"));
    assert!(text.contains("product: tumor protein p73, transcript variant 1"));
    assert!(text.contains("gene: TP73"));
}

#[test]
fn restriction_site_copy_payloads_use_tooltip_lines_and_shared_json() {
    let view = RestrictionSiteExpertView {
        seq_id: "pBR322".to_string(),
        cut_pos_1based: 410,
        paired_cut_pos_1based: 416,
        recognition_start_1based: 410,
        recognition_end_1based: 417,
        cut_index_0based: 1,
        paired_cut_index_0based: 7,
        end_geometry: "5prime_overhang".to_string(),
        number_of_cuts_for_enzyme: 1,
        selected_enzyme: Some("SgrAI".to_string()),
        enzyme_names: vec!["SgrAI".to_string()],
        recognition_iupac: Some("CRCCGGYG".to_string()),
        site_sequence: "CACCGGTG".to_string(),
        site_sequence_complement: "GTGGCCAC".to_string(),
        enzyme_cut_offset_0based: Some(1),
        overlap_bp: Some(6),
        enzyme_note: Some("Efficient cleavage requires two copies.".to_string()),
        rebase_url: Some("https://rebase.neb.com/rebase/enz/SgrAI.html".to_string()),
        tooltip_lines: vec![
            "SgrAI | 1 site | 5' overhang (6 bp)".to_string(),
            "pBR322:410..417 | cuts 410|416".to_string(),
            "5' C^ACCGGTG 3'".to_string(),
            "3' GTGGCCA^C 5'".to_string(),
        ],
        instruction: "Inspect restriction-site cleavage geometry.".to_string(),
    };

    let summary = MainAreaDna::restriction_site_copy_summary_text(&view);
    assert!(summary.contains("SgrAI | 1 site | 5' overhang (6 bp)"));
    assert!(summary.contains("5' C^ACCGGTG 3'"));

    let json = MainAreaDna::restriction_site_copy_json_text(&view);
    assert!(json.contains("\"kind\": \"restriction_site\""));
    assert!(json.contains("\"tooltip_lines\""));
    assert!(json.contains("\"selected_enzyme\": \"SgrAI\""));

    assert_eq!(
        MainAreaDna::restriction_site_context_menu_title(&view),
        "Restriction site: SgrAI at 410 bp"
    );
}

fn sanitize_for_path_for_test(s: &str) -> String {
    let mut out = String::new();
    for c in s.chars() {
        if c.is_ascii_alphanumeric() {
            out.push(c.to_ascii_lowercase());
        } else if matches!(c, ' ' | '-' | '_' | '.') && !out.ends_with('_') {
            out.push('_');
        }
    }
    let trimmed = out.trim_matches('_');
    if trimmed.is_empty() {
        "genome".to_string()
    } else {
        trimmed.to_string()
    }
}

fn restriction_ready_dna(sequence: &str) -> DNAsequence {
    let mut dna = DNAsequence::from_sequence(sequence).expect("sequence");
    *dna.restriction_enzymes_mut() = active_restriction_enzymes();
    dna.set_max_restriction_enzyme_sites(None);
    dna.update_computed_features();
    dna
}

fn transcript_derivation_test_sequence() -> DNAsequence {
    let mut bases = vec![b'A'; 40];
    for (idx, base) in [
        (8usize, b'G'),
        (9, b'T'),
        (10, b'A'),
        (11, b'G'),
        (14, b'A'),
        (15, b'G'),
        (20, b'G'),
        (21, b'T'),
        (24, b'A'),
        (25, b'G'),
    ] {
        bases[idx] = base;
    }
    let sequence = String::from_utf8(bases).expect("valid ASCII DNA");
    let mut dna = DNAsequence::from_sequence(&sequence).expect("valid DNA sequence");
    dna.features_mut().push(Feature {
        kind: "mRNA".into(),
        location: Location::Join(vec![
            Location::simple_range(2, 8),
            Location::simple_range(12, 20),
            Location::simple_range(26, 34),
        ]),
        qualifiers: vec![
            ("gene".into(), Some("GENE1".to_string())),
            ("transcript_id".into(), Some("NM_TEST_1".to_string())),
            ("label".into(), Some("NM_TEST_1".to_string())),
        ],
    });
    dna.features_mut().push(Feature {
        kind: "mRNA".into(),
        location: Location::Join(vec![
            Location::simple_range(2, 8),
            Location::simple_range(16, 20),
            Location::simple_range(26, 34),
        ]),
        qualifiers: vec![
            ("gene".into(), Some("GENE1".to_string())),
            ("transcript_id".into(), Some("NM_TEST_2".to_string())),
            ("label".into(), Some("NM_TEST_2".to_string())),
        ],
    });
    dna
}

fn write_single_line_fasta_index(path: &Path, sequence_len: usize) {
    let line = format!(
        "chr1\t{}\t6\t{}\t{}\n",
        sequence_len,
        sequence_len,
        sequence_len + 1
    );
    fs::write(path, line).expect("write fasta index");
}

fn collect_rendered_text_from_shape(shape: &egui::epaint::Shape, out: &mut Vec<String>) {
    match shape {
        egui::epaint::Shape::Text(text) => {
            let raw = text.galley.job.text.trim();
            if !raw.is_empty() {
                out.push(raw.to_string());
            }
        }
        egui::epaint::Shape::Vec(shapes) => {
            for shape in shapes {
                collect_rendered_text_from_shape(shape, out);
            }
        }
        _ => {}
    }
}

fn collect_rendered_text_rects_from_shape(
    shape: &egui::epaint::Shape,
    out: &mut Vec<(String, egui::Rect)>,
) {
    match shape {
        egui::epaint::Shape::Text(text) => {
            let raw = text.galley.job.text.trim();
            if !raw.is_empty() {
                out.push((raw.to_string(), text.visual_bounding_rect()));
            }
        }
        egui::epaint::Shape::Vec(shapes) => {
            for shape in shapes {
                collect_rendered_text_rects_from_shape(shape, out);
            }
        }
        _ => {}
    }
}

fn collect_pass_texts(ctx: &egui::Context) -> Vec<String> {
    let full_output = crate::egui_compat::end_test_pass(&ctx);
    let mut texts = Vec::new();
    for clipped in full_output.shapes {
        collect_rendered_text_from_shape(&clipped.shape, &mut texts);
    }
    texts
}

fn render_selection_formula_control_pass(
    ctx: &egui::Context,
    area: &mut MainAreaDna,
    raw_input: egui::RawInput,
) -> Vec<(String, egui::Rect)> {
    ctx.begin_pass(raw_input);
    crate::egui_compat::show_central_panel_for_test_context(
        ctx,
        egui::CentralPanel::default(),
        |ui| {
            area.render_selection_formula_inline_controls(ui, 420.0);
        },
    );
    let full_output = crate::egui_compat::end_test_pass(&ctx);
    let mut rects = Vec::new();
    for clipped in full_output.shapes {
        collect_rendered_text_rects_from_shape(&clipped.shape, &mut rects);
    }
    rects
}

fn render_feature_tree_pass(
    ctx: &egui::Context,
    area: &mut MainAreaDna,
    raw_input: egui::RawInput,
) -> Vec<(String, egui::Rect)> {
    ctx.begin_pass(raw_input);
    crate::egui_compat::show_central_panel_for_test_context(
        ctx,
        egui::CentralPanel::default(),
        |ui| {
            area.render_features(ui);
        },
    );
    let full_output = crate::egui_compat::end_test_pass(&ctx);
    let mut rects = Vec::new();
    for clipped in full_output.shapes {
        collect_rendered_text_rects_from_shape(&clipped.shape, &mut rects);
    }
    rects
}

fn center_of_rendered_text(rects: &[(String, egui::Rect)], needle: &str) -> Option<egui::Pos2> {
    rects
        .iter()
        .find_map(|(text, rect)| (text == needle).then_some(rect.center()))
}

fn make_area_with_unique_compatible_anchor(
    fallback_policy: &str,
) -> (MainAreaDna, TempDir, String, String) {
    let td = tempdir().expect("tempdir");
    let root = td.path();
    let fasta = root.join("grch38.fa");
    let gtf = root.join("grch38.gtf");
    fs::write(&fasta, ">chr1\nACGTACGTACGT\n").expect("write fasta");
    fs::write(
        &gtf,
        "chr1\tsrc\tgene\t1\t12\t.\t+\t.\tgene_id \"GENE1\"; gene_name \"GENE1\";\n",
    )
    .expect("write gtf");

    let cache_dir = root.join("cache");
    fs::create_dir_all(&cache_dir).expect("create cache dir");

    let prepared_genome_id = "Human GRCh38 Ensembl 116".to_string();
    let alias_catalog_key = "Human GRCh38 NCBI RefSeq GCF_000001405.40";
    let requested_alias = "GRCh38.p14".to_string();
    let seq_id = "alias_slice".to_string();

    // Seed one prepared install deterministically (without requiring external tools).
    let install_dir = cache_dir.join(sanitize_for_path_for_test(&prepared_genome_id));
    fs::create_dir_all(&install_dir).expect("create install dir");
    let installed_sequence = install_dir.join("sequence.fa");
    let installed_annotation = install_dir.join("annotation.gtf");
    let installed_fai = install_dir.join("sequence.fa.fai");
    fs::copy(&fasta, &installed_sequence).expect("copy sequence");
    fs::copy(&gtf, &installed_annotation).expect("copy annotation");
    write_single_line_fasta_index(&installed_fai, 12);
    let manifest = json!({
        "genome_id": prepared_genome_id,
        "sequence_source": installed_sequence.to_string_lossy(),
        "annotation_source": installed_annotation.to_string_lossy(),
        "sequence_source_type": "local",
        "annotation_source_type": "local",
        "sequence_sha1": null,
        "annotation_sha1": null,
        "sequence_path": installed_sequence.to_string_lossy(),
        "annotation_path": installed_annotation.to_string_lossy(),
        "fasta_index_path": installed_fai.to_string_lossy(),
        "gene_index_path": null,
        "blast_db_prefix": null,
        "blast_index_executable": null,
        "blast_indexed_at_unix_ms": null,
        "installed_at_unix_ms": 1
    });
    fs::write(
        install_dir.join("manifest.json"),
        serde_json::to_string_pretty(&manifest).expect("serialize manifest"),
    )
    .expect("write manifest");

    let catalog_path = root.join("catalog.json");
    let catalog_json = json!({
        prepared_genome_id.clone(): {
            "ncbi_taxonomy_id": 9606,
            "ncbi_assembly_accession": "GCF_000001405.40",
            "ncbi_assembly_name": "GRCh38",
            "sequence_local": fasta.to_string_lossy(),
            "annotations_local": gtf.to_string_lossy(),
            "cache_dir": cache_dir.to_string_lossy()
        },
        alias_catalog_key: {
            "ncbi_taxonomy_id": 9606,
            "ncbi_assembly_accession": "GCF_000001405.40",
            "ncbi_assembly_name": "GRCh38.p14",
            "sequence_local": fasta.to_string_lossy(),
            "annotations_local": gtf.to_string_lossy(),
            "cache_dir": cache_dir.to_string_lossy()
        }
    });
    fs::write(
        &catalog_path,
        serde_json::to_string_pretty(&catalog_json).expect("serialize catalog"),
    )
    .expect("write catalog");
    let catalog_path_str = catalog_path.to_string_lossy().to_string();

    let mut engine = GentleEngine::new();
    engine
        .apply(Operation::ExtractGenomeRegion {
            genome_id: requested_alias.clone(),
            chromosome: "chr1".to_string(),
            start_1based: 3,
            end_1based: 10,
            output_id: Some(seq_id.clone()),
            annotation_scope: None,
            max_annotation_features: None,
            include_genomic_annotation: None,
            catalog_path: Some(catalog_path_str),
            cache_dir: None,
        })
        .expect("extract region through compatibility fallback");
    engine
        .apply(Operation::SetParameter {
            name: "genome_anchor_prepared_fallback_policy".to_string(),
            value: json!(fallback_policy),
        })
        .expect("set fallback policy");
    let dna = engine
        .state()
        .sequences
        .get(&seq_id)
        .cloned()
        .expect("sequence created by extract");
    let engine = Arc::new(RwLock::new(engine));
    (
        MainAreaDna::new(dna, Some(seq_id.clone()), Some(engine)),
        td,
        seq_id,
        prepared_genome_id,
    )
}

#[test]
fn feature_tree_count_label_shows_visible_over_total_for_linear_view() {
    assert_eq!(
        MainAreaDna::format_feature_tree_count_label("mRNA", 3, 7, true),
        "mRNA (3/7)"
    );
}

#[test]
fn feature_tree_count_label_uses_total_when_all_visible() {
    assert_eq!(
        MainAreaDna::format_feature_tree_count_label("mRNA", 4, 4, true),
        "mRNA (4)"
    );
}

#[test]
fn feature_tree_count_label_uses_total_for_non_linear_scope() {
    assert_eq!(
        MainAreaDna::format_feature_tree_count_label("mRNA", 3, 7, false),
        "mRNA (7)"
    );
}

#[test]
fn feature_tree_filter_terms_parse_scoped_and_free_terms() {
    assert_eq!(
        MainAreaDna::parse_feature_tree_filter_terms("kind:mrna TP73 range:1..10"),
        vec![
            (Some("kind".to_string()), "mrna".to_string()),
            (None, "tp73".to_string()),
            (Some("range".to_string()), "1..10".to_string()),
        ]
    );
}

#[test]
fn feature_tree_filter_term_presence_is_case_insensitive() {
    assert!(MainAreaDna::filter_term_present(
        "kind:tracks source:bed",
        "SOURCE:BED"
    ));
    assert!(!MainAreaDna::filter_term_present(
        "kind:tracks source:bed",
        "source:vcf"
    ));
}

#[test]
fn feature_tree_filter_term_add_remove_and_toggle_roundtrip() {
    let mut filter = "kind:tracks source:bed".to_string();
    MainAreaDna::set_filter_term_enabled(&mut filter, "source:vcf", true);
    assert!(MainAreaDna::filter_term_present(&filter, "source:vcf"));

    MainAreaDna::set_filter_term_enabled(&mut filter, "SOURCE:BED", false);
    assert!(!MainAreaDna::filter_term_present(&filter, "source:bed"));
    assert!(MainAreaDna::filter_term_present(&filter, "kind:tracks"));
    assert!(MainAreaDna::filter_term_present(&filter, "source:vcf"));
}

#[test]
fn feature_tree_filter_matches_array_scopes() {
    let feature = make_feature(
        "track",
        vec![
            ("gentle_track_source", "Array"),
            ("gentle_array_platform", "Clariom D human"),
            ("gentle_array_contrast", "AdTAp73alpha-AdGFP"),
            ("gene", "TP73"),
            ("feature_id", "PSR0001"),
        ],
    );
    assert!(MainAreaDna::feature_tree_matches_filter(
        &feature,
        "source:array track:Clariom contrast:AdTAp73alpha-AdGFP gene:TP73",
        "array",
        "AdTAp73alpha-AdGFP PSR0001",
        "10..20",
    ));
    assert!(!MainAreaDna::feature_tree_matches_filter(
        &feature,
        "contrast:missing",
        "array",
        "AdTAp73alpha-AdGFP PSR0001",
        "10..20",
    ));
}

#[test]
fn feature_tree_filter_matches_focus_terms_for_dense_layers() {
    let regulatory = make_feature(
        "regulatory",
        vec![
            ("regulatory_class", "enhancer"),
            ("note", "H3K27ac active region"),
        ],
    );
    assert!(MainAreaDna::feature_tree_matches_filter(
        &regulatory,
        "regulatory",
        "regulatory",
        "enhancer: H3K27ac active region",
        "1..10",
    ));
    assert!(MainAreaDna::feature_tree_matches_filter(
        &regulatory,
        "regulatory:enhancer",
        "regulatory",
        "enhancer: H3K27ac active region",
        "1..10",
    ));

    let repeat = make_feature(
        "repeat_region",
        vec![
            ("repName", "L1PA2"),
            ("repClass", "LINE"),
            ("repFamily", "L1"),
        ],
    );
    assert!(MainAreaDna::feature_tree_matches_filter(
        &repeat,
        "repeat",
        "repeat_region",
        "L1PA2 (LINE / L1)",
        "1..10",
    ));

    let track = make_feature(
        "track",
        vec![
            ("gentle_generated", "genome_bed_track"),
            ("gentle_track_source", "BED"),
            ("gentle_track_name", "H3K27ac"),
            ("gentle_track_file", "/tmp/peaks.bed"),
            ("label", "peak 1"),
        ],
    );
    assert!(MainAreaDna::feature_tree_matches_filter(
        &track, "track", "tracks", "peak 1", "1..10",
    ));
}

#[test]
fn feature_tree_focus_preset_sets_filter_and_grouping() {
    let dna = DNAsequence::from_sequence("AAAAAAAAAA").expect("sequence");
    let mut area = MainAreaDna::new(dna, Some("feature_tree_focus".to_string()), None);

    area.apply_feature_tree_focus_preset(super::FeatureTreeFocusPreset::Regulatory);
    assert_eq!(area.feature_tree_filter, "regulatory");
    assert_eq!(
        area.feature_tree_grouping_mode,
        super::FeatureTreeGroupingMode::Always
    );

    area.apply_feature_tree_focus_preset(super::FeatureTreeFocusPreset::Cloning);
    assert!(area.feature_tree_filter.is_empty());
    assert_eq!(
        area.feature_tree_grouping_mode,
        super::FeatureTreeGroupingMode::Auto
    );
}

#[test]
fn parse_positive_usize_text_accepts_positive_integer() {
    assert_eq!(
        MainAreaDna::parse_positive_usize_text("250", "extension length").unwrap(),
        250
    );
}

#[test]
fn build_sequencing_confirmation_targets_includes_full_span_and_junctions() {
    let dna = DNAsequence::from_sequence(&"ACGT".repeat(50)).expect("sequence");
    let mut area = MainAreaDna::new(dna, Some("seq1".to_string()), None);
    area.sequencing_confirmation_ui.include_full_span_target = true;
    area.sequencing_confirmation_ui.junction_positions_0based = "25,60".to_string();
    area.sequencing_confirmation_ui.junction_flank_bp = "12".to_string();

    let targets = area
        .build_sequencing_confirmation_targets()
        .expect("targets should build");

    assert_eq!(targets.len(), 3);
    assert_eq!(targets[0].kind, SequencingConfirmationTargetKind::FullSpan);
    assert_eq!(targets[0].start_0based, 0);
    assert_eq!(targets[0].end_0based_exclusive, 200);
    assert_eq!(targets[1].kind, SequencingConfirmationTargetKind::Junction);
    assert_eq!(targets[1].junction_left_end_0based, Some(25));
    assert_eq!(targets[1].start_0based, 13);
    assert_eq!(targets[1].end_0based_exclusive, 37);
    assert_eq!(targets[2].junction_left_end_0based, Some(60));
}

#[test]
fn build_confirm_construct_reads_operation_uses_gui_state() {
    let dna = DNAsequence::from_sequence(&"ACGT".repeat(40)).expect("sequence");
    let mut area = MainAreaDna::new(dna, Some("expected_seq".to_string()), None);
    area.sequencing_confirmation_ui.baseline_seq_id_text = "baseline_seq".to_string();
    area.sequencing_confirmation_ui.read_seq_ids_text = "read_a,read_b".to_string();
    area.sequencing_confirmation_ui.trace_ids_text = "trace_a,trace_b".to_string();
    area.sequencing_confirmation_ui.report_id = String::new();
    area.sequencing_confirmation_ui.include_full_span_target = false;
    area.sequencing_confirmation_ui.junction_positions_0based = "40".to_string();
    area.sequencing_confirmation_ui.junction_flank_bp = "10".to_string();
    area.sequencing_confirmation_ui.allow_reverse_complement = false;
    area.sequencing_confirmation_ui.alignment_mode = PairwiseAlignmentMode::Global;
    area.sequencing_confirmation_ui.match_score = "3".to_string();
    area.sequencing_confirmation_ui.mismatch_score = "-4".to_string();
    area.sequencing_confirmation_ui.gap_open = "-6".to_string();
    area.sequencing_confirmation_ui.gap_extend = "-2".to_string();
    area.sequencing_confirmation_ui.min_identity_fraction = "0.90".to_string();
    area.sequencing_confirmation_ui.min_target_coverage_fraction = "0.75".to_string();

    let (report_id, op) = area
        .build_confirm_construct_reads_operation()
        .expect("operation should build");

    assert_eq!(report_id, "expected_seq_seq_confirm");
    match op {
        Operation::ConfirmConstructReads {
            expected_seq_id,
            baseline_seq_id,
            read_seq_ids,
            trace_ids,
            targets,
            alignment_mode,
            match_score,
            mismatch_score,
            gap_open,
            gap_extend,
            min_identity_fraction,
            min_target_coverage_fraction,
            allow_reverse_complement,
            report_id,
        } => {
            assert_eq!(expected_seq_id, "expected_seq");
            assert_eq!(baseline_seq_id, Some("baseline_seq".to_string()));
            assert_eq!(
                read_seq_ids,
                vec!["read_a".to_string(), "read_b".to_string()]
            );
            assert_eq!(
                trace_ids,
                vec!["trace_a".to_string(), "trace_b".to_string()]
            );
            assert_eq!(targets.len(), 1);
            assert_eq!(targets[0].junction_left_end_0based, Some(40));
            assert_eq!(alignment_mode, PairwiseAlignmentMode::Global);
            assert_eq!(match_score, 3);
            assert_eq!(mismatch_score, -4);
            assert_eq!(gap_open, -6);
            assert_eq!(gap_extend, -2);
            assert_eq!(min_identity_fraction, 0.90);
            assert_eq!(min_target_coverage_fraction, 0.75);
            assert!(!allow_reverse_complement);
            assert_eq!(report_id, Some("expected_seq_seq_confirm".to_string()));
        }
        other => panic!("unexpected operation: {other:?}"),
    }
}

#[test]
fn build_confirm_construct_reads_operation_allows_trace_only_gui_state() {
    let dna = DNAsequence::from_sequence(&"ACGT".repeat(24)).expect("sequence");
    let mut area = MainAreaDna::new(dna, Some("expected_seq".to_string()), None);
    area.sequencing_confirmation_ui.read_seq_ids_text.clear();
    area.sequencing_confirmation_ui.trace_ids_text = "trace_only".to_string();
    area.sequencing_confirmation_ui.include_full_span_target = true;

    let (_report_id, op) = area
        .build_confirm_construct_reads_operation()
        .expect("trace-only GUI operation should build");

    match op {
        Operation::ConfirmConstructReads {
            baseline_seq_id,
            read_seq_ids,
            trace_ids,
            ..
        } => {
            assert_eq!(baseline_seq_id, None);
            assert!(read_seq_ids.is_empty());
            assert_eq!(trace_ids, vec!["trace_only".to_string()]);
        }
        other => panic!("unexpected operation: {other:?}"),
    }
}

#[test]
fn build_import_sequencing_trace_operation_uses_gui_state() {
    let dna = DNAsequence::from_sequence(&"ACGT".repeat(24)).expect("sequence");
    let mut area = MainAreaDna::new(dna, Some("expected_seq".to_string()), None);
    area.sequencing_confirmation_ui.trace_import_path = "/tmp/demo_trace.ab1".to_string();
    area.sequencing_confirmation_ui.trace_import_id = "trace_demo".to_string();
    area.sequencing_confirmation_ui
        .trace_import_associate_with_expected_seq = true;

    let op = area
        .build_import_sequencing_trace_operation()
        .expect("trace import operation should build");

    match op {
        Operation::ImportSequencingTrace {
            path,
            trace_id,
            seq_id,
        } => {
            assert_eq!(path, "/tmp/demo_trace.ab1");
            assert_eq!(trace_id, Some("trace_demo".to_string()));
            assert_eq!(seq_id, Some("expected_seq".to_string()));
        }
        other => panic!("unexpected operation: {other:?}"),
    }
}

#[test]
fn handle_imported_sequencing_trace_result_selects_trace_and_appends_to_run() {
    let dna = DNAsequence::from_sequence(&"ACGT".repeat(24)).expect("sequence");
    let mut area = MainAreaDna::new(dna, Some("expected_seq".to_string()), None);
    area.sequencing_confirmation_ui.trace_ids_text = "trace_a".to_string();
    area.sequencing_confirmation_ui.trace_import_add_to_run = true;

    area.handle_imported_sequencing_trace_result(&OpResult {
        site_directed_mutagenesis: None,
        guide_off_target_report: None,
        rna_primer_panel: None,
        rt_primer_assessment: None,
        cdna_allele_comparison: None,
        coding_transcript_models: None,
        cdna_allele_interpretation: None,
        rt_primer_comparison: None,
        rt_primer_redesign: None,
        rna_primer_trace: None,
        primer_payload_queries: None,
        primer_payload_alignments: None,
        primer_payload_inspection: None,
        primer_payload_junctions: None,
        observed_transcript_structures: None,
        observed_sam_structures: None,
        rna_read_ends: None,
        observed_sam_inspection: None,
        observed_transcript_structures_inspection: None,
        observed_transcript_annotation: None,
        observed_splice_junctions: None,
        observed_splice_junction_inspection: None,
        rna_primer_trace_inspection: None,
        genome_edit_intent: None,
        tube_profiles: None,
        rack_equipment: None,
        rack_equipment_validation: None,
        rna_read_panel: None,
        rna_read_panel_screen: None,
        rna_read_panel_inspection: None,
        rna_read_panel_summary: None,
        rna_read_panel_verification: None,
        dna_sequence_design: None,
        negative_design_preview: None,
        synonymous_restriction: None,
        ncbi_taxonomy: None,
        codon_optimization_preparation: None,
        codon_usage_assessment: None,
        genomic_codon_profile: None,
        bench_calculation: None,
        restriction_digest_gel: None,
        product_primer_pair: None,
        sequence_map_comparison: None,
        dna_sequence_design_receipt: None,
        primer_group_target_design: None,
        cryptic_splicing_screen: None,
        flex_preview: None,
        dotplot_preview: None,
        promoter_references: None,
        tata_box_screen: None,
        transcription_termination_screen: None,
        cryptic_splicing_evidence_overlay: None,
        cryptic_splicing_protein_projection: None,
        gene_locus_evidence_preparation: None,
        experimental_assay_handoff: None,
        regulatory_partner_screen: None,
        genomic_region_operation: None,
        op_id: "op-import-trace".to_string(),
        created_seq_ids: vec![],
        changed_seq_ids: vec![],
        warnings: vec![],
        messages: vec![],
        protocol_cartoon_preview: None,
        genome_annotation_projection: None,
        sequence_alignment: None,
        protein_derivation_report: None,
        reverse_translation_report: None,
        protease_digest_report: None,
        protein_residue_genomic_coordinates: None,
        exon_skip_selection_plan: None,
        exon_skip_materialization: None,
        cdna_assay_test_report: None,
        cdna_assay_product_materialization: None,
        primerbank_search_report: None,
        transcript_qpcr_panel: None,
        transcript_assay_panel: None,
        transcript_assay_fallback_execution: None,
        transcript_assay_cdna_similarity_map: None,
        transcript_assay_specificity_redesign: None,
        gene_isoform_assay_study_plan: None,
        gene_transcript_assay_routine: None,
        primer_specificity_handoff: None,
        primer_specificity_multi_handoff: None,
        primer_specificity_multi_summary: None,
        primer_specificity_multi_summaries: vec![],
        transcript_assay_specificity_matrix: None,
        transcript_assay_panel_multi_handoff: None,
        transcript_assay_panel_multi_summary: None,
        transcript_assay_panel_multi_summaries: vec![],
        primer_specificity_report: None,
        external_primer_pair_import_report: None,
        terminal_exon_rt_primer_pool: None,
        transcript_capture_pool: None,
        primer_variant_screen: None,
        construct_reasoning_graph: None,
        molecular_operation_product_graph: None,
        molecular_navigation_map: None,
        sequencing_confirmation_report: None,
        sequencing_trace_import_report: Some(SequencingTraceImportReport {
            schema: "gentle.sequencing_trace_import_report.v2".to_string(),
            trace_id: "trace_b".to_string(),
            format: SequencingTraceFormat::AbiAb1,
            source_path: "/tmp/demo_trace.ab1".to_string(),
            imported_at_unix_ms: 1,
            seq_id: Some("expected_seq".to_string()),
            sample_name: None,
            run_name: None,
            called_base_count: 4,
            confidence_value_count: 4,
            peak_location_count: 4,
            has_curve_data: true,
            channel_count: 4,
            warnings: vec![],
        }),
        sequencing_trace_record: None,
        sequencing_trace_summaries: None,
        sequencing_primer_overlay_report: None,
        cutrun_dataset_list: None,
        cutrun_dataset_status: None,
        cutrun_dataset_projection: None,
        cutrun_read_report: None,
        cutrun_read_report_summaries: None,
        cutrun_read_coverage_export: None,
        cutrun_regulatory_support: None,
        gene_set_resolution: None,
        gene_set_background: None,
        gene_set_groups: None,
        gene_set_heatmap: None,
        gene_heatmap: None,
        gene_expression_map: None,
        probe_transcript_matrix: None,
        probe_junctions: None,
        gene_set_promoter_cohort: None,
        collection_operation: None,
        collection_restriction_site_scan: None,
        collection_construct_reasoning_inspection: None,
        collection_tfbs_hit_scan: None,
        collection_digest: None,
        collection_pool_export: None,
        gene_set_pool_creation: None,
        gene_set_cutrun_regulatory_support: None,
        ortholog_promoter_cohort: None,
        ortholog_promoter_comparison: None,
        read_acquisition_report: None,
        microarray_projection: None,
        probe_region_evidence_interpretation: None,
        genome_coordinate_projection: None,
        rna_read_gene_support_summary: None,
        rna_read_gene_support_audit: None,
        rna_read_target_quality_export: None,
        rna_read_batch_map_report: None,
        rna_read_isoform_preflight: None,
        rna_read_dexseq_verification: None,
        tfbs_region_summary: None,
        tfbs_score_tracks: None,
        tfbs_track_similarity: None,
        multi_gene_promoter_tfbs: None,
        promoter_cohort_comparison: None,
        repeat_annotation_query: None,
        sequence_repeat_overlaps: None,
        repeat_feature_materialization: None,
        encode_ccre_overlaps: None,
        encode_ccre_materialization: None,
        ensembl_regulation_overlaps: None,
        ensembl_regulation_materialization: None,
        repeat_environment_cohort: None,
        window_cohort_tfbs: None,
        tfbs_hit_scan: None,
        genomic_motif_evidence: None,
        promoter_cofactors: None,
        restriction_site_scan: None,
        jaspar_remote_metadata_snapshot: None,
        jaspar_catalog_report: None,
        tf_query_resolution_report: None,
        jaspar_entry_expert_view: None,
        jaspar_registry_benchmark: None,
        jaspar_entry_presentation: None,
        sequence_context_view: None,
        sequence_context_bundle: None,
        alternative_promoter_comparison: None,
        promoter_reporter_architecture_comparison: None,
        variant_promoter_context: None,
        promoter_evidence_matrix: None,
        isoform_promoter_comparison: None,
        promoter_expression_evidence: None,
        promoter_artifact_manifest: None,
        promoter_reporter_candidates: None,
        reporter_catalog: None,
        reporter_recommendation: None,
        reporter_corpus_export: None,
        reporter_construct_handoff: None,
        reporter_vector_validation: None,
        promoter_reporter_panel_proposal: None,
        regulatory_reporter_study: None,
        reporter_fragment_selection: None,
        tss_window_geometry: None,
        regulatory_fragment_panel_plan: None,
        regulatory_fragment_materialization_proposal: None,
        regulatory_fragment_materialization_receipt: None,
        promoter_reporter_panel_readiness: None,
        promoter_reporter_panel_receipt: None,
        uniprot_projection_audit: None,
        uniprot_linked_transcript_inventory: None,
        uniprot_projection_audit_parity: None,
        lab_assistant_instructions: None,
        genomic_region_homology: None,
        promoter_module_assessment: None,
        feature_location_edit_report: None,
        feature_record_curation_report: None,
        primer_inventory: None,
        primer_library_preview: None,
        project_search: None,
        sequence_file_records_preview: None,
        sequence_file_record_export: None,
        restriction_display_sets: None,
            nanostructure_design: None,
            nanostructure_scaffold_associations: None,
            five_prime_resection_preview: None,
        vendor_annotation_review: None,
        local_annotation_review: None,
        tss_inventory: None,
        tss_collection: None,
        tss_collection_list: None,
        tss_view_svg_export: None,
        plasmid_comparison_export: None,
        tss_tfbs_profiles: None,
        tss_tfbs_profile_receipt: None,
        gel_image: None,
        gel_image_analysis: None,
        gel_workbench: None,
    });

    assert_eq!(area.sequencing_confirmation_ui.selected_trace_id, "trace_b");
    assert_eq!(
        area.sequencing_confirmation_ui.trace_ids_text,
        "trace_a,trace_b"
    );
}

#[test]
fn build_suggest_sequencing_primers_operation_uses_gui_state() {
    let dna = DNAsequence::from_sequence(&"ACGT".repeat(24)).expect("sequence");
    let mut area = MainAreaDna::new(dna, Some("expected_seq".to_string()), None);
    area.sequencing_confirmation_ui.primer_seq_ids_text = "primer_a,primer_b".to_string();
    area.sequencing_confirmation_ui.selected_report_id = "confirm_report".to_string();
    area.sequencing_confirmation_ui.primer_min_3prime_anneal_bp = "20".to_string();
    area.sequencing_confirmation_ui
        .primer_predicted_read_length_bp = "650".to_string();

    let op = area
        .build_suggest_sequencing_primers_operation()
        .expect("sequencing-primer overlay operation should build");

    match op {
        Operation::SuggestSequencingPrimers {
            expected_seq_id,
            primer_seq_ids,
            confirmation_report_id,
            min_3prime_anneal_bp,
            predicted_read_length_bp,
        } => {
            assert_eq!(expected_seq_id, "expected_seq");
            assert_eq!(
                primer_seq_ids,
                vec!["primer_a".to_string(), "primer_b".to_string()]
            );
            assert_eq!(confirmation_report_id, Some("confirm_report".to_string()));
            assert_eq!(min_3prime_anneal_bp, 20);
            assert_eq!(predicted_read_length_bp, 650);
        }
        other => panic!("unexpected operation: {other:?}"),
    }
}

#[test]
fn build_suggest_sequencing_primers_operation_allows_report_only_gui_state() {
    let dna = DNAsequence::from_sequence(&"ACGT".repeat(24)).expect("sequence");
    let mut area = MainAreaDna::new(dna, Some("expected_seq".to_string()), None);
    area.sequencing_confirmation_ui.primer_seq_ids_text.clear();
    area.sequencing_confirmation_ui.selected_report_id = "confirm_report".to_string();

    let op = area
        .build_suggest_sequencing_primers_operation()
        .expect("report-only sequencing-primer overlay operation should build");

    match op {
        Operation::SuggestSequencingPrimers {
            expected_seq_id,
            primer_seq_ids,
            confirmation_report_id,
            ..
        } => {
            assert_eq!(expected_seq_id, "expected_seq");
            assert!(primer_seq_ids.is_empty());
            assert_eq!(confirmation_report_id, Some("confirm_report".to_string()));
        }
        other => panic!("unexpected operation: {other:?}"),
    }
}

#[test]
fn sequencing_confirmation_unresolved_summary_markdown_uses_matching_primer_overlay() {
    let dna = DNAsequence::from_sequence(&"ACGT".repeat(24)).expect("sequence");
    let mut area = MainAreaDna::new(dna, Some("expected_seq".to_string()), None);
    let report = SequencingConfirmationReport {
        report_id: "confirm_report".to_string(),
        expected_seq_id: "expected_seq".to_string(),
        overall_status: SequencingConfirmationStatus::InsufficientEvidence,
        targets: vec![SequencingConfirmationTargetResult {
            target_id: "junction_1".to_string(),
            label: "Insert junction".to_string(),
            kind: SequencingConfirmationTargetKind::Junction,
            start_0based: 8,
            end_0based_exclusive: 12,
            required: true,
            status: SequencingConfirmationStatus::InsufficientEvidence,
            covered_bp: 0,
            target_length_bp: 4,
            reason: "Coverage stops before the junction.".to_string(),
            ..Default::default()
        }],
        ..Default::default()
    };
    let mut state = ProjectState::default();
    state.metadata.insert(
        crate::engine::SEQUENCING_CONFIRMATION_REPORTS_METADATA_KEY.to_string(),
        serde_json::json!({
            "schema": "gentle.sequencing_confirmation_reports.v1",
            "updated_at_unix_ms": 0,
            "reports": {
                "confirm_report": serde_json::to_value(&report)
                    .expect("serialize confirmation report")
            }
        }),
    );
    area.engine = Some(Arc::new(RwLock::new(GentleEngine::from_state(state))));
    area.sequencing_confirmation_ui.primer_overlay_report = Some(SequencingPrimerOverlayReport {
        schema: "gentle.sequencing_primer_overlay_report.v1".to_string(),
        expected_seq_id: "expected_seq".to_string(),
        confirmation_report_id: Some("confirm_report".to_string()),
        min_3prime_anneal_bp: 20,
        predicted_read_length_bp: 650,
        primer_seq_ids: vec!["primer_a".to_string()],
        problem_guidance_count: 1,
        problem_guidance: vec![crate::engine::SequencingPrimerProblemGuidanceRow {
            problem_id: "junction_1".to_string(),
            problem_kind: SequencingPrimerProblemKind::Target,
            problem_label: "Insert junction".to_string(),
            problem_summary: "No retained evidence row spans the junction yet.".to_string(),
            recommended_primer_seq_id: Some("primer_a".to_string()),
            recommended_orientation: Some(SequencingPrimerOrientation::ForwardRead),
            recommended_three_prime_distance_bp: Some(42),
            candidate_count: 1,
            reason: "Closest existing sequencing primer covers the unresolved junction."
                .to_string(),
            ..Default::default()
        }],
        proposal_count: 1,
        proposals: vec![SequencingPrimerProposalRow {
            proposal_id: "proposal_a".to_string(),
            problem_id: "junction_1".to_string(),
            problem_kind: SequencingPrimerProblemKind::Target,
            problem_label: "Insert junction".to_string(),
            problem_summary: "No retained evidence row spans the junction yet.".to_string(),
            orientation: SequencingPrimerOrientation::ForwardRead,
            primer_sequence: "ACGTACGTACGTACGTACGT".to_string(),
            anneal_sequence: "ACGTACGTACGTACGTACGT".to_string(),
            anneal_start_0based: 0,
            anneal_end_0based_exclusive: 20,
            three_prime_position_0based: 19,
            predicted_read_span_start_0based: 0,
            predicted_read_span_end_0based_exclusive: 120,
            three_prime_distance_bp: 19,
            tm_c: 61.5,
            gc_fraction: 0.5,
            anneal_hits: 1,
            reason: "Fresh primer would cover the unresolved junction directly.".to_string(),
            ..Default::default()
        }],
        ..Default::default()
    });

    let (_report, text) = area
        .build_sequencing_confirmation_unresolved_summary_markdown("confirm_report")
        .expect("build unresolved summary markdown");

    assert!(text.contains("## Primer Guidance"));
    assert!(text.contains("primer=`primer_a`"));
    assert!(text.contains("Fresh Primer Proposals"));
    assert!(text.contains("ACGTACGTACGTACGTACGT"));
}

#[test]
fn sequencing_trace_curve_unavailable_message_guides_reimport_for_legacy_trace() {
    let trace = SequencingTraceRecord {
        schema: "gentle.sequencing_trace_record.v1".to_string(),
        trace_id: "legacy_trace".to_string(),
        format: SequencingTraceFormat::AbiAb1,
        source_path: "legacy.ab1".to_string(),
        imported_at_unix_ms: 1,
        seq_id: None,
        sample_name: None,
        sample_well: None,
        run_name: None,
        machine_name: None,
        machine_model: None,
        called_bases: "ACGT".to_string(),
        called_base_confidence_values: vec![40, 40, 40, 40],
        peak_locations: vec![10, 20, 30, 40],
        channel_data: vec![],
        channel_summaries: vec![],
        clip_start_base_index: None,
        clip_end_base_index_exclusive: None,
        comments_text: None,
    };

    assert_eq!(
        MainAreaDna::sequencing_trace_curve_unavailable_message(&trace),
        Some("curve data unavailable; re-import this trace to inspect chromatogram curves")
    );
}

#[test]
fn sequencing_trace_base_index_for_variant_uses_nearest_peak() {
    let trace = SequencingTraceRecord {
        schema: "gentle.sequencing_trace_record.v2".to_string(),
        trace_id: "trace_demo".to_string(),
        format: SequencingTraceFormat::AbiAb1,
        source_path: "trace.ab1".to_string(),
        imported_at_unix_ms: 1,
        seq_id: None,
        sample_name: None,
        sample_well: None,
        run_name: None,
        machine_name: None,
        machine_model: None,
        called_bases: "ACGT".to_string(),
        called_base_confidence_values: vec![40, 41, 42, 43],
        peak_locations: vec![10, 20, 30, 40],
        channel_data: vec![SequencingTraceChannelData {
            channel: "A".to_string(),
            trace_set: "DATA9".to_string(),
            points: vec![0; 64],
        }],
        channel_summaries: vec![],
        clip_start_base_index: Some(1),
        clip_end_base_index_exclusive: Some(4),
        comments_text: None,
    };
    let variant = SequencingConfirmationVariantRow {
        variant_id: "var-1".to_string(),
        label: "edit".to_string(),
        peak_center: Some(27),
        ..Default::default()
    };

    assert_eq!(
        MainAreaDna::sequencing_trace_base_index_for_variant(&trace, &variant),
        Some(2)
    );
}

#[test]
fn sequencing_trace_sample_window_uses_trace_browser_base_index() {
    let trace = SequencingTraceRecord {
        schema: "gentle.sequencing_trace_record.v2".to_string(),
        trace_id: "trace_demo".to_string(),
        format: SequencingTraceFormat::AbiAb1,
        source_path: "trace.ab1".to_string(),
        imported_at_unix_ms: 1,
        seq_id: None,
        sample_name: None,
        sample_well: None,
        run_name: None,
        machine_name: None,
        machine_model: None,
        called_bases: "ACGTN".to_string(),
        called_base_confidence_values: vec![35, 36, 37, 38, 39],
        peak_locations: vec![10, 20, 30, 40, 50],
        channel_data: vec![SequencingTraceChannelData {
            channel: "A".to_string(),
            trace_set: "DATA9".to_string(),
            points: vec![0; 80],
        }],
        channel_summaries: vec![],
        clip_start_base_index: None,
        clip_end_base_index_exclusive: None,
        comments_text: None,
    };

    assert_eq!(
        MainAreaDna::sequencing_trace_sample_window(&trace, None, Some(3), 1),
        Some((12, 68))
    );
}

#[test]
fn splicing_boundary_motif_rows_pair_donor_and_acceptor_markers() {
    let view = SplicingExpertView {
        seq_id: "seq".to_string(),
        target_feature_id: 1,
        scope: SplicingScopePreset::AllOverlappingAnyStrand,
        group_label: "GENE1".to_string(),
        strand: "+".to_string(),
        region_start_1based: 1,
        region_end_1based: 40,
        transcript_count: 1,
        unique_exon_count: 2,
        instruction: String::new(),
        presentation_fingerprint_sha256: String::new(),
        transcripts: vec![SplicingTranscriptLane {
            transcript_feature_id: 11,
            transcript_id: "tx1".to_string(),
            label: "tx1".to_string(),
            strand: "+".to_string(),
            exons: vec![],
            exon_cds_phases: vec![],
            introns: vec![],
            has_target_feature: true,
        }],
        unique_exons: vec![],
        matrix_rows: vec![],
        boundaries: vec![
            SplicingBoundaryMarker {
                transcript_feature_id: 11,
                transcript_id: "tx1".to_string(),
                side: "donor".to_string(),
                position_1based: 10,
                motif_2bp: "GC".to_string(),
                canonical: false,
                canonical_pair: false,
                partner_position_1based: 20,
                paired_motif_signature: "GC-AG".to_string(),
                motif_class: "gc_ag_major_noncanonical".to_string(),
                annotation:
                    "GC-AG intron; a known non-canonical major/U2-type splice-site motif class."
                        .to_string(),
            },
            SplicingBoundaryMarker {
                transcript_feature_id: 11,
                transcript_id: "tx1".to_string(),
                side: "acceptor".to_string(),
                position_1based: 20,
                motif_2bp: "AG".to_string(),
                canonical: true,
                canonical_pair: false,
                partner_position_1based: 10,
                paired_motif_signature: "GC-AG".to_string(),
                motif_class: "gc_ag_major_noncanonical".to_string(),
                annotation:
                    "GC-AG intron; a known non-canonical major/U2-type splice-site motif class."
                        .to_string(),
            },
        ],
        intron_signals: vec![],
        junctions: vec![],
        events: vec![],
    };

    let rows = MainAreaDna::splicing_boundary_motif_rows(&view);
    assert_eq!(rows.len(), 1);
    assert_eq!(rows[0].transcript_feature_id, 11);
    assert_eq!(rows[0].donor_position_1based, 10);
    assert_eq!(rows[0].donor_motif_2bp, "GC");
    assert_eq!(rows[0].acceptor_position_1based, 20);
    assert_eq!(rows[0].acceptor_motif_2bp, "AG");
    assert_eq!(rows[0].paired_motif_signature, "GC-AG");
    assert_eq!(rows[0].motif_class, "gc_ag_major_noncanonical");
}

#[test]
fn splicing_intron_signal_rows_preserve_branchpoint_and_polyy_metadata() {
    let view = SplicingExpertView {
        seq_id: "seq".to_string(),
        target_feature_id: 1,
        scope: SplicingScopePreset::AllOverlappingAnyStrand,
        group_label: "GENE1".to_string(),
        strand: "+".to_string(),
        region_start_1based: 1,
        region_end_1based: 80,
        transcript_count: 1,
        unique_exon_count: 2,
        instruction: String::new(),
        presentation_fingerprint_sha256: String::new(),
        transcripts: vec![],
        unique_exons: vec![],
        matrix_rows: vec![],
        boundaries: vec![],
        intron_signals: vec![SplicingIntronSignal {
            transcript_feature_id: 11,
            transcript_id: "tx1".to_string(),
            donor_position_1based: 10,
            acceptor_position_1based: 40,
            intron_length_bp: 31,
            branchpoint_position_1based: Some(18),
            branchpoint_motif: "CTAAC".to_string(),
            branchpoint_score: 4.1,
            branchpoint_annotation:
                "Strong branchpoint-like adenine in the usual 18-40 nt acceptor-proximal window (heuristic, not a splice predictor)."
                    .to_string(),
            polypyrimidine_start_1based: Some(28),
            polypyrimidine_end_1based: Some(37),
            polypyrimidine_fraction: 0.9,
            polypyrimidine_annotation:
                "Strong acceptor-proximal polypyrimidine tract by simple pyrimidine-density heuristic."
                    .to_string(),
        }],
        junctions: vec![],
        events: vec![],
    };

    let rows = MainAreaDna::splicing_intron_signal_rows(&view);
    assert_eq!(rows.len(), 1);
    assert_eq!(rows[0].branchpoint_position_1based, Some(18));
    assert_eq!(rows[0].branchpoint_motif, "CTAAC");
    assert_eq!(rows[0].polypyrimidine_start_1based, Some(28));
    assert_eq!(rows[0].polypyrimidine_end_1based, Some(37));
    assert_eq!(rows[0].polypyrimidine_fraction_percent, 90);
}

#[test]
fn splicing_selected_intron_signal_key_falls_back_and_preserves_valid_selection() {
    let dna = DNAsequence::from_sequence("ACGTACGTACGT").expect("dna");
    let mut area = MainAreaDna::new(dna, Some("seq".to_string()), None);
    let view = SplicingExpertView {
        seq_id: "seq".to_string(),
        target_feature_id: 1,
        scope: SplicingScopePreset::AllOverlappingAnyStrand,
        group_label: "GENE1".to_string(),
        strand: "+".to_string(),
        region_start_1based: 1,
        region_end_1based: 80,
        transcript_count: 1,
        unique_exon_count: 2,
        instruction: String::new(),
        presentation_fingerprint_sha256: String::new(),
        transcripts: vec![],
        unique_exons: vec![],
        matrix_rows: vec![],
        boundaries: vec![],
        intron_signals: vec![
            SplicingIntronSignal {
                transcript_feature_id: 11,
                transcript_id: "tx1".to_string(),
                donor_position_1based: 10,
                acceptor_position_1based: 40,
                intron_length_bp: 31,
                branchpoint_position_1based: Some(18),
                branchpoint_motif: "CTAAC".to_string(),
                branchpoint_score: 4.1,
                branchpoint_annotation: "branchpoint note".to_string(),
                polypyrimidine_start_1based: Some(28),
                polypyrimidine_end_1based: Some(37),
                polypyrimidine_fraction: 0.9,
                polypyrimidine_annotation: "polyY note".to_string(),
            },
            SplicingIntronSignal {
                transcript_feature_id: 12,
                transcript_id: "tx2".to_string(),
                donor_position_1based: 20,
                acceptor_position_1based: 60,
                intron_length_bp: 41,
                branchpoint_position_1based: None,
                branchpoint_motif: String::new(),
                branchpoint_score: 0.0,
                branchpoint_annotation: "none".to_string(),
                polypyrimidine_start_1based: None,
                polypyrimidine_end_1based: None,
                polypyrimidine_fraction: 0.0,
                polypyrimidine_annotation: "none".to_string(),
            },
        ],
        junctions: vec![],
        events: vec![],
    };

    let fallback = area
        .splicing_selected_intron_signal_key(&view)
        .expect("fallback signal");
    assert_eq!(fallback.transcript_feature_id, 11);
    assert_eq!(fallback.donor_position_1based, 10);
    assert_eq!(fallback.acceptor_position_1based, 40);

    area.splicing_expert_selected_intron_signal_key = Some(SplicingIntronSignalKey {
        transcript_feature_id: 12,
        donor_position_1based: 20,
        acceptor_position_1based: 60,
    });
    let preserved = area
        .splicing_selected_intron_signal_key(&view)
        .expect("preserved selection");
    assert_eq!(preserved.transcript_feature_id, 12);
    assert_eq!(preserved.donor_position_1based, 20);
    assert_eq!(preserved.acceptor_position_1based, 60);
}

#[test]
fn splicing_selected_intron_signal_row_recovers_when_previous_selection_is_missing() {
    let dna = DNAsequence::from_sequence("ACGTACGTACGT").expect("dna");
    let mut area = MainAreaDna::new(dna, Some("seq".to_string()), None);
    area.splicing_expert_selected_intron_signal_key = Some(SplicingIntronSignalKey {
        transcript_feature_id: 99,
        donor_position_1based: 1,
        acceptor_position_1based: 2,
    });
    let view = SplicingExpertView {
        seq_id: "seq".to_string(),
        target_feature_id: 1,
        scope: SplicingScopePreset::AllOverlappingAnyStrand,
        group_label: "GENE1".to_string(),
        strand: "+".to_string(),
        region_start_1based: 1,
        region_end_1based: 80,
        transcript_count: 1,
        unique_exon_count: 2,
        instruction: String::new(),
        presentation_fingerprint_sha256: String::new(),
        transcripts: vec![],
        unique_exons: vec![],
        matrix_rows: vec![],
        boundaries: vec![],
        intron_signals: vec![SplicingIntronSignal {
            transcript_feature_id: 11,
            transcript_id: "tx1".to_string(),
            donor_position_1based: 10,
            acceptor_position_1based: 40,
            intron_length_bp: 31,
            branchpoint_position_1based: Some(18),
            branchpoint_motif: "CTAAC".to_string(),
            branchpoint_score: 4.1,
            branchpoint_annotation: "branchpoint note".to_string(),
            polypyrimidine_start_1based: Some(28),
            polypyrimidine_end_1based: Some(37),
            polypyrimidine_fraction: 0.9,
            polypyrimidine_annotation: "polyY note".to_string(),
        }],
        junctions: vec![],
        events: vec![],
    };

    let selected = area
        .splicing_selected_intron_signal_row(&view)
        .expect("selected row");
    assert_eq!(selected.transcript_feature_id, 11);
    assert_eq!(selected.branchpoint_motif, "CTAAC");
    assert_eq!(
        area.splicing_expert_selected_intron_signal_key,
        Some(SplicingIntronSignalKey {
            transcript_feature_id: 11,
            donor_position_1based: 10,
            acceptor_position_1based: 40,
        })
    );
}

#[test]
fn splicing_intron_signal_description_reports_detected_sites_and_fallbacks() {
    let detected = SplicingIntronSignalRow {
        transcript_feature_id: 11,
        transcript_id: "tx1".to_string(),
        donor_position_1based: 10,
        acceptor_position_1based: 40,
        intron_length_bp: 31,
        branchpoint_position_1based: Some(18),
        branchpoint_motif: "CTAAC".to_string(),
        branchpoint_annotation: "branchpoint note".to_string(),
        polypyrimidine_start_1based: Some(28),
        polypyrimidine_end_1based: Some(37),
        polypyrimidine_fraction_percent: 90,
        polypyrimidine_annotation: "polyY note".to_string(),
    };
    assert_eq!(
        MainAreaDna::splicing_intron_signal_branchpoint_summary(&detected),
        "18 (CTAAC)"
    );
    assert_eq!(
        MainAreaDna::splicing_intron_signal_polypyrimidine_summary(&detected),
        "28..37 (90% pyrimidines)"
    );
    let detected_description = MainAreaDna::splicing_intron_signal_description_text(&detected);
    assert!(detected_description.contains("31 bp intron is now highlighted"));
    assert!(detected_description.contains("18 (CTAAC)"));
    assert!(detected_description.contains("28..37 (90% pyrimidines)"));

    let missing = SplicingIntronSignalRow {
        branchpoint_position_1based: None,
        polypyrimidine_start_1based: None,
        polypyrimidine_end_1based: None,
        ..detected
    };
    assert_eq!(
        MainAreaDna::splicing_intron_signal_branchpoint_summary(&missing),
        "not detected above the current heuristic"
    );
    assert_eq!(
        MainAreaDna::splicing_intron_signal_polypyrimidine_summary(&missing),
        "not detected above the current heuristic"
    );
    let missing_description = MainAreaDna::splicing_intron_signal_description_text(&missing);
    assert!(missing_description.contains("not detected above the current heuristic"));
}

#[test]
fn sequencing_trace_selected_base_summary_reports_clip_status() {
    let trace = SequencingTraceRecord {
        schema: "gentle.sequencing_trace_record.v2".to_string(),
        trace_id: "trace_demo".to_string(),
        format: SequencingTraceFormat::AbiAb1,
        source_path: "trace.ab1".to_string(),
        imported_at_unix_ms: 1,
        seq_id: None,
        sample_name: None,
        sample_well: None,
        run_name: None,
        machine_name: None,
        machine_model: None,
        called_bases: "ACGT".to_string(),
        called_base_confidence_values: vec![40, 41, 42, 43],
        peak_locations: vec![10, 20, 30, 40],
        channel_data: vec![SequencingTraceChannelData {
            channel: "A".to_string(),
            trace_set: "DATA9".to_string(),
            points: vec![0; 64],
        }],
        channel_summaries: vec![],
        clip_start_base_index: Some(1),
        clip_end_base_index_exclusive: Some(3),
        comments_text: None,
    };

    let summary =
        MainAreaDna::sequencing_trace_selected_base_summary(&trace, 2).expect("base summary");
    assert!(summary.contains("base 3 / 4"));
    assert!(summary.contains("'G'"));
    assert!(summary.contains("inside clip"));
}

#[test]
fn sequencing_confirmation_selected_read_falls_back_to_first_row() {
    let report = SequencingConfirmationReport {
        reads: vec![
            SequencingConfirmationReadResult {
                evidence_id: "evidence_a".to_string(),
                read_seq_id: "read_a".to_string(),
                ..Default::default()
            },
            SequencingConfirmationReadResult {
                evidence_id: "evidence_b".to_string(),
                read_seq_id: "read_b".to_string(),
                ..Default::default()
            },
        ],
        ..Default::default()
    };

    let selected = MainAreaDna::sequencing_confirmation_selected_read(&report, "missing_evidence")
        .expect("fallback read");
    assert_eq!(selected.evidence_id, "evidence_a");
}

#[test]
fn sequencing_confirmation_selected_evidence_id_prefers_matching_row() {
    let report = SequencingConfirmationReport {
        reads: vec![
            SequencingConfirmationReadResult {
                evidence_id: "evidence_a".to_string(),
                read_seq_id: "read_a".to_string(),
                ..Default::default()
            },
            SequencingConfirmationReadResult {
                evidence_id: "evidence_b".to_string(),
                read_seq_id: "read_b".to_string(),
                ..Default::default()
            },
        ],
        ..Default::default()
    };

    let selected = MainAreaDna::sequencing_confirmation_selected_evidence_id(&report, "EVIDENCE_B")
        .expect("selected evidence id");
    assert_eq!(selected, "evidence_b");
}

#[test]
fn sequencing_confirmation_selected_target_id_prefers_unresolved_rows_when_requested() {
    let report = SequencingConfirmationReport {
        targets: vec![
            SequencingConfirmationTargetResult {
                target_id: "confirmed_target".to_string(),
                label: "Confirmed".to_string(),
                status: SequencingConfirmationStatus::Confirmed,
                start_0based: 0,
                end_0based_exclusive: 10,
                ..Default::default()
            },
            SequencingConfirmationTargetResult {
                target_id: "insufficient_target".to_string(),
                label: "Insufficient".to_string(),
                status: SequencingConfirmationStatus::InsufficientEvidence,
                start_0based: 10,
                end_0based_exclusive: 20,
                ..Default::default()
            },
        ],
        ..Default::default()
    };

    let selected = MainAreaDna::sequencing_confirmation_selected_target_id(&report, "", true)
        .expect("selected target id");
    assert_eq!(selected, "insufficient_target");
}

fn sequencing_confirmation_presentation_test_report() -> SequencingConfirmationReport {
    SequencingConfirmationReport {
        report_id: "confirm_large".to_string(),
        generated_at_unix_ms: 42,
        targets: vec![
            SequencingConfirmationTargetResult {
                target_id: "confirmed_target".to_string(),
                label: "Confirmed".to_string(),
                status: SequencingConfirmationStatus::Confirmed,
                start_0based: 0,
                end_0based_exclusive: 10,
                ..Default::default()
            },
            SequencingConfirmationTargetResult {
                target_id: "insufficient_target".to_string(),
                label: "Insufficient".to_string(),
                status: SequencingConfirmationStatus::InsufficientEvidence,
                start_0based: 10,
                end_0based_exclusive: 20,
                ..Default::default()
            },
            SequencingConfirmationTargetResult {
                target_id: "contradicted_target".to_string(),
                label: "Contradicted".to_string(),
                status: SequencingConfirmationStatus::Contradicted,
                start_0based: 20,
                end_0based_exclusive: 30,
                ..Default::default()
            },
        ],
        reads: vec![
            SequencingConfirmationReadResult {
                evidence_id: "evidence_a".to_string(),
                read_seq_id: "read_a".to_string(),
                ..Default::default()
            },
            SequencingConfirmationReadResult {
                evidence_id: "evidence_b".to_string(),
                read_seq_id: "read_b".to_string(),
                ..Default::default()
            },
        ],
        ..Default::default()
    }
}

fn sequencing_confirmation_mixed_presentation_test_report() -> SequencingConfirmationReport {
    SequencingConfirmationReport {
        schema: SEQUENCING_CONFIRMATION_REPORT_SCHEMA.to_string(),
        report_id: "confirm_large".to_string(),
        expected_seq_id: "expected_seq".to_string(),
        generated_at_unix_ms: 42,
        overall_status: SequencingConfirmationStatus::InsufficientEvidence,
        target_count: 3,
        targets: vec![
            SequencingConfirmationTargetResult {
                target_id: "confirmed_target".to_string(),
                label: "Confirmed".to_string(),
                kind: SequencingConfirmationTargetKind::FullSpan,
                status: SequencingConfirmationStatus::Confirmed,
                start_0based: 0,
                end_0based_exclusive: 10,
                target_length_bp: 10,
                covered_bp: 10,
                required: true,
                support_read_ids: vec!["trace_a".to_string()],
                ..Default::default()
            },
            SequencingConfirmationTargetResult {
                target_id: "insufficient_target".to_string(),
                label: "Insufficient".to_string(),
                kind: SequencingConfirmationTargetKind::FullSpan,
                status: SequencingConfirmationStatus::InsufficientEvidence,
                start_0based: 10,
                end_0based_exclusive: 20,
                target_length_bp: 10,
                required: true,
                ..Default::default()
            },
            SequencingConfirmationTargetResult {
                target_id: "contradicted_target".to_string(),
                label: "Contradicted".to_string(),
                kind: SequencingConfirmationTargetKind::Junction,
                status: SequencingConfirmationStatus::Contradicted,
                start_0based: 20,
                end_0based_exclusive: 30,
                target_length_bp: 10,
                covered_bp: 10,
                required: true,
                contradicting_read_ids: vec!["evidence_b".to_string()],
                ..Default::default()
            },
        ],
        reads: vec![
            SequencingConfirmationReadResult {
                evidence_kind: SequencingConfirmationEvidenceKind::Trace,
                evidence_id: "trace_a".to_string(),
                read_seq_id: "trace_a".to_string(),
                trace_id: Some("trace_a".to_string()),
                usable: true,
                best_alignment: SequenceAlignmentReport {
                    schema: "gentle.sequence_alignment_report.v1".to_string(),
                    query_seq_id: "trace_a".to_string(),
                    target_seq_id: "expected_seq".to_string(),
                    ..Default::default()
                },
                confirmed_target_ids: vec!["confirmed_target".to_string()],
                ..Default::default()
            },
            SequencingConfirmationReadResult {
                evidence_kind: SequencingConfirmationEvidenceKind::Sequence,
                evidence_id: "evidence_b".to_string(),
                read_seq_id: "evidence_b".to_string(),
                usable: true,
                best_alignment: SequenceAlignmentReport {
                    schema: "gentle.sequence_alignment_report.v1".to_string(),
                    query_seq_id: "evidence_b".to_string(),
                    target_seq_id: "expected_seq".to_string(),
                    ..Default::default()
                },
                contradicted_target_ids: vec!["contradicted_target".to_string()],
                ..Default::default()
            },
        ],
        variants: vec![SequencingConfirmationVariantRow {
            variant_id: "variant_a".to_string(),
            label: "Expected edit".to_string(),
            target_id: Some("confirmed_target".to_string()),
            status: SequencingConfirmationStatus::Confirmed,
            evidence_kind: SequencingConfirmationEvidenceKind::Trace,
            evidence_id: "trace_a".to_string(),
            trace_id: Some("trace_a".to_string()),
            read_seq_id: "trace_a".to_string(),
            ..Default::default()
        }],
        trace_ids: vec!["trace_a".to_string()],
        ..Default::default()
    }
}

#[test]
fn sequencing_confirmation_presentation_options_keep_mixed_roles_element_scoped() {
    use crate::engine::claim_presentation::PresentationBadge;

    let report = sequencing_confirmation_mixed_presentation_test_report();
    let trace = SequencingTraceRecord {
        schema: SEQUENCING_TRACE_RECORD_SCHEMA.to_string(),
        trace_id: "trace_a".to_string(),
        called_bases: "ACGT".to_string(),
        ..Default::default()
    };
    let options = MainAreaDna::sequencing_confirmation_presentation_options(
        &report,
        report.targets.first(),
        report.reads.first(),
        Some(&trace),
        report.variants.first(),
        false,
    );
    assert_eq!(
        options
            .iter()
            .map(|option| (option.focus, option.descriptor.badge))
            .collect::<Vec<_>>(),
        vec![
            (
                SequencingConfirmationPresentationFocus::OverallAssessment,
                PresentationBadge::Assessment,
            ),
            (
                SequencingConfirmationPresentationFocus::TargetPlan,
                PresentationBadge::Plan,
            ),
            (
                SequencingConfirmationPresentationFocus::TargetAssessment,
                PresentationBadge::Assessment,
            ),
            (
                SequencingConfirmationPresentationFocus::TraceObservation,
                PresentationBadge::Observation,
            ),
            (
                SequencingConfirmationPresentationFocus::ReadComputation,
                PresentationBadge::Computed,
            ),
            (
                SequencingConfirmationPresentationFocus::VariantAssessment,
                PresentationBadge::Assessment,
            ),
        ]
    );
    for option in &options {
        option.descriptor.validate().unwrap();
    }
    assert_ne!(
        options[1].descriptor.address.kind,
        options[2].descriptor.address.kind
    );
    assert_eq!(
        options[1].descriptor.address.component_id.as_deref(),
        Some("confirmed_target")
    );
}

#[test]
fn sequencing_confirmation_inspector_follows_read_without_reusing_a_variant_trace() {
    let mut report = sequencing_confirmation_mixed_presentation_test_report();
    let mut other = report.reads[0].clone();
    other.evidence_id = "trace_c".into();
    other.read_seq_id = "trace_c".into();
    other.trace_id = Some("trace_c".into());
    other.best_alignment.query_seq_id = "trace_c".into();
    report.reads.push(other);
    report.trace_ids.push("trace_c".into());

    let mut state = ProjectState::default();
    let dna = DNAsequence::from_sequence(&"ACGT".repeat(8)).unwrap();
    state
        .sequences
        .insert(report.expected_seq_id.clone(), dna.clone());
    let traces: BTreeMap<_, _> = report
        .trace_ids
        .iter()
        .map(|id| {
            let trace = SequencingTraceRecord {
                schema: SEQUENCING_TRACE_RECORD_SCHEMA.into(),
                trace_id: id.clone(),
                called_bases: "ACGT".into(),
                ..Default::default()
            };
            (id.clone(), trace)
        })
        .collect();
    state.metadata.insert(
        crate::engine::SEQUENCING_TRACES_METADATA_KEY.into(),
        json!({ "traces": traces }),
    );
    state.metadata.insert(
        crate::engine::SEQUENCING_CONFIRMATION_REPORTS_METADATA_KEY.into(),
        json!({ "reports": { (report.report_id.clone()): report } }),
    );
    let engine = Arc::new(RwLock::new(GentleEngine::from_state(state)));
    let mut area = MainAreaDna::new(dna, Some(report.expected_seq_id.clone()), Some(engine));
    area.sequencing_confirmation_ui.selected_report_id = report.report_id.clone();
    let ctx = egui::Context::default();
    let render = |area: &mut MainAreaDna| {
        let output = ctx.run_ui(egui::RawInput::default(), |ui| {
            area.render_sequencing_confirmation_specialist(ui, &ctx);
        });
        let mut labels = Vec::new();
        for clipped in &output.shapes {
            collect_rendered_text_from_shape(&clipped.shape, &mut labels);
        }
        output.drop_without_applying_deltas();
        labels
    };

    area.sequencing_confirmation_sync_evidence_selection(&report, "trace_a");
    render(&mut area);
    assert!(render(&mut area).iter().any(|s| s.starts_with("Trace source ")));
    assert_eq!(area.sequencing_confirmation_ui.selected_variant_id, "variant_a");

    area.sequencing_confirmation_sync_evidence_selection(&report, "evidence_b");
    for _ in 0..2 {
        let labels = render(&mut area);
        assert!(labels.iter().any(|s| s == "Computed alignment: evidence_b"));
        assert!(!labels.iter().any(|s| s.starts_with("Trace source ")));
        assert!(area.sequencing_confirmation_ui.selected_variant_id.is_empty());
    }

    area.sequencing_confirmation_sync_evidence_selection(&report, "trace_c");
    // Independent trace browsing and a stale variant ID cannot override read C.
    area.sequencing_confirmation_ui.selected_trace_id = "trace_a".into();
    area.sequencing_confirmation_ui.selected_variant_id = "variant_a".into();
    area.sequencing_confirmation_ui.presentation_focus =
        SequencingConfirmationPresentationFocus::TraceObservation;
    let labels = render(&mut area);
    assert!(labels.iter().any(|s| s == "Sequencing trace source: trace_c"));
    assert!(area.sequencing_confirmation_ui.selected_variant_id.is_empty());
    assert_eq!(area.sequencing_confirmation_ui.selected_trace_id, "trace_a");
}

#[test]
fn sequencing_confirmation_presentation_options_fail_closed_and_never_reuse_old_components() {
    use crate::engine::claim_presentation::PresentationBadge;

    let report = sequencing_confirmation_mixed_presentation_test_report();
    let first = MainAreaDna::sequencing_confirmation_presentation_options(
        &report,
        report.targets.first(),
        report.reads.first(),
        None,
        None,
        false,
    );
    let second = MainAreaDna::sequencing_confirmation_presentation_options(
        &report,
        report.targets.get(1),
        report.reads.get(1),
        None,
        None,
        false,
    );
    assert_ne!(first[1].descriptor.address, second[1].descriptor.address);
    assert_ne!(first[3].descriptor.address, second[3].descriptor.address);

    let mut broken = report.clone();
    broken.reads[0].best_alignment.schema.clear();
    let unrelated = SequencingTraceRecord {
        schema: SEQUENCING_TRACE_RECORD_SCHEMA.into(),
        trace_id: "trace_b".into(),
        called_bases: "ACGT".into(),
        ..Default::default()
    };
    let broken_options = MainAreaDna::sequencing_confirmation_presentation_options(
        &broken,
        broken.targets.first(),
        broken.reads.first(),
        Some(&unrelated),
        None,
        true,
    );
    assert!(!broken_options.iter().any(|option| {
        option.focus == SequencingConfirmationPresentationFocus::TraceObservation
    }));
    let read = broken_options
        .iter()
        .find(|option| option.focus == SequencingConfirmationPresentationFocus::ReadComputation)
        .unwrap();
    let gap = broken_options
        .iter()
        .find(|option| option.focus == SequencingConfirmationPresentationFocus::Unknown)
        .unwrap();
    assert_eq!(read.descriptor.badge, PresentationBadge::Unknown);
    assert_eq!(gap.descriptor.badge, PresentationBadge::Unknown);
}

#[test]
fn sequencing_confirmation_presentation_inspector_renders_at_small_and_large_sizes() {
    let report = sequencing_confirmation_mixed_presentation_test_report();
    let options = MainAreaDna::sequencing_confirmation_presentation_options(
        &report,
        report.targets.first(),
        report.reads.first(),
        None,
        report.variants.first(),
        false,
    );
    for size in [egui::vec2(800.0, 600.0), egui::vec2(1400.0, 900.0)] {
        let context = egui::Context::default();
        for (mut focus, expected, absent) in [
            (
                SequencingConfirmationPresentationFocus::TargetPlan,
                "Stored expected confirmation target.",
                "Alignment and discrepancy calculation for a bound sequence or trace.",
            ),
            (
                SequencingConfirmationPresentationFocus::ReadComputation,
                "Alignment and discrepancy calculation for a bound sequence or trace.",
                "Stored expected confirmation target.",
            ),
        ] {
            context.begin_pass(egui::RawInput {
                screen_rect: Some(egui::Rect::from_min_size(egui::Pos2::ZERO, size)),
                ..Default::default()
            });
            crate::egui_compat::show_central_panel_for_test_context(
                &context,
                egui::CentralPanel::default(),
                |ui| {
                    MainAreaDna::sequencing_confirmation_render_presentation_inspector(
                        ui, &options, &mut focus,
                    );
                },
            );
            let texts = collect_pass_texts(&context);
            assert!(texts.iter().any(|text| text == expected), "{texts:?}");
            assert!(!texts.iter().any(|text| text == absent), "{texts:?}");
        }
    }
}

#[test]
fn sequencing_confirmation_presentation_navigation_is_project_state_neutral() {
    let dna = DNAsequence::from_sequence("ACGTACGTACGT").unwrap();
    let mut state = ProjectState::default();
    state.sequences.insert("expected_seq".into(), dna.clone());
    let engine = Arc::new(RwLock::new(GentleEngine::from_state(state)));
    let mut area = MainAreaDna::new(dna, Some("expected_seq".to_string()), Some(engine.clone()));
    let report = sequencing_confirmation_mixed_presentation_test_report();
    let before = {
        let guard = engine.read().unwrap();
        (
            serde_json::to_value(guard.state()).unwrap(),
            serde_json::to_value(guard.history_summary()).unwrap(),
            guard.execution_revision(),
            guard.mutation_revision(),
            guard.structural_revision(),
        )
    };
    let subject_before = area.seq_id.clone();

    area.sequencing_confirmation_sync_target_selection(&report, "confirmed_target");
    area.sequencing_confirmation_sync_evidence_selection(&report, "trace_a");
    area.sequencing_confirmation_sync_variant_selection(&report, "variant_a");
    let options = MainAreaDna::sequencing_confirmation_presentation_options(
        &report,
        report.targets.first(),
        report.reads.first(),
        None,
        report.variants.first(),
        false,
    );
    let context = egui::Context::default();
    let mut focus = SequencingConfirmationPresentationFocus::ReadComputation;
    let mut output = context.run_ui(egui::RawInput::default(), |ui| {
        MainAreaDna::sequencing_confirmation_render_presentation_inspector(
            ui, &options, &mut focus,
        );
    });
    output.textures_delta.clear();

    let after = {
        let guard = engine.read().unwrap();
        (
            serde_json::to_value(guard.state()).unwrap(),
            serde_json::to_value(guard.history_summary()).unwrap(),
            guard.execution_revision(),
            guard.mutation_revision(),
            guard.structural_revision(),
        )
    };
    assert_eq!(after, before);
    assert_eq!(area.seq_id, subject_before);
}

#[test]
fn sequencing_confirmation_first_render_preserves_clean_project_state() {
    let dna = DNAsequence::from_sequence(&"ACGT".repeat(24)).expect("sequence");
    let mut report = sequencing_confirmation_presentation_test_report();
    report.expected_seq_id = "expected_seq".to_string();
    let mut state = ProjectState::default();
    state
        .sequences
        .insert("expected_seq".to_string(), dna.clone());
    state.metadata.insert(
        crate::engine::SEQUENCING_CONFIRMATION_REPORTS_METADATA_KEY.to_string(),
        serde_json::json!({
            "schema": "gentle.sequencing_confirmation_reports.v1",
            "updated_at_unix_ms": 42,
            "reports": {
                report.report_id.clone(): serde_json::to_value(&report)
                    .expect("serialize confirmation report")
            }
        }),
    );
    let engine = Arc::new(RwLock::new(GentleEngine::from_state(state)));
    let baseline = {
        let guard = engine.read().expect("engine");
        (
            guard.mutation_revision(),
            guard.state().metadata.clone(),
            guard.journal_len(),
            guard.undo_available(),
            guard.redo_available(),
        )
    };

    let mut area = MainAreaDna::new(
        dna,
        Some("expected_seq".to_string()),
        Some(engine.clone()),
    );
    let after_construction = {
        let guard = engine.read().expect("engine");
        (
            guard.mutation_revision(),
            guard.state().metadata.clone(),
            guard.journal_len(),
            guard.undo_available(),
            guard.redo_available(),
        )
    };
    assert_eq!(
        after_construction, baseline,
        "constructing the view must be read-only"
    );

    let ctx = egui::Context::default();
    ctx.run_ui(
        egui::RawInput {
            screen_rect: Some(egui::Rect::from_min_size(
                egui::Pos2::ZERO,
                egui::vec2(800.0, 600.0),
            )),
            ..Default::default()
        },
        |ui| area.render_sequencing_confirmation_specialist(ui, &ctx),
    )
    .drop_without_applying_deltas();

    let after_render = {
        let guard = engine.read().expect("engine");
        (
            guard.mutation_revision(),
            guard.state().metadata.clone(),
            guard.journal_len(),
            guard.undo_available(),
            guard.redo_available(),
        )
    };
    assert_eq!(
        after_render, baseline,
        "opening and rendering the specialist must be read-only"
    );
}

#[test]
fn sequence_view_projects_an_existing_construct_reasoning_graph_read_only() {
    let dna = DNAsequence::from_sequence(&"ACGT".repeat(24)).expect("sequence");
    let mut state = ProjectState::default();
    state
        .sequences
        .insert("expected_seq".to_string(), dna.clone());
    let engine = Arc::new(RwLock::new(GentleEngine::from_state(state)));
    engine
        .write()
        .expect("engine")
        .refresh_construct_reasoning_graph_for_seq_id("expected_seq")
        .expect("reasoning graph");
    let baseline = serde_json::to_value(engine.read().unwrap().state()).unwrap();

    let area = MainAreaDna::new(
        dna,
        Some("expected_seq".to_string()),
        Some(engine.clone()),
    );

    assert!(
        area.dna_display
            .read()
            .expect("display")
            .construct_reasoning_overlay()
            .is_some()
    );
    assert_eq!(
        serde_json::to_value(engine.read().unwrap().state()).unwrap(),
        baseline
    );
}

#[test]
fn sequencing_confirmation_target_review_order_cache_reuses_indices_and_tracks_sort_mode() {
    let dna = DNAsequence::from_sequence("ACGT").expect("dna");
    let mut area = MainAreaDna::new(dna, Some("expected_seq".to_string()), None);
    let report = sequencing_confirmation_presentation_test_report();

    let unresolved_first = area.sequencing_confirmation_cached_target_review_indices(&report, true);
    assert_eq!(unresolved_first.as_slice(), &[2, 1, 0]);
    let reused = area.sequencing_confirmation_cached_target_review_indices(&report, true);
    assert!(Arc::ptr_eq(&unresolved_first, &reused));
    assert_eq!(
        area.sequencing_confirmation_ui
            .target_review_order_cache_misses,
        1
    );
    assert_eq!(
        area.sequencing_confirmation_ui
            .target_review_order_cache_hits,
        1
    );

    let report_order = area.sequencing_confirmation_cached_target_review_indices(&report, false);
    assert_eq!(report_order.as_slice(), &[0, 1, 2]);
    assert_eq!(
        area.sequencing_confirmation_ui
            .target_review_order_cache_misses,
        2
    );

    let mut revised_report = report.clone();
    revised_report.generated_at_unix_ms = 43;
    let revised = area.sequencing_confirmation_cached_target_review_indices(&revised_report, true);
    assert!(!Arc::ptr_eq(&unresolved_first, &revised));
    assert_eq!(
        area.sequencing_confirmation_ui
            .target_review_order_cache_misses,
        3
    );
}

#[test]
fn sequencing_confirmation_table_scroll_requests_follow_programmatic_selection() {
    let dna = DNAsequence::from_sequence("ACGT").expect("dna");
    let mut area = MainAreaDna::new(dna, Some("expected_seq".to_string()), None);
    let report = sequencing_confirmation_presentation_test_report();
    area.sequencing_confirmation_ui.review_unresolved_first = true;
    area.sequencing_confirmation_ui.selected_target_id = "confirmed_target".to_string();
    area.sequencing_confirmation_ui.selected_evidence_id = "evidence_b".to_string();
    let target_order = area.sequencing_confirmation_cached_target_review_indices(&report, true);

    assert_eq!(
        area.sequencing_confirmation_target_scroll_request(&report, &target_order),
        Some(2)
    );
    assert_eq!(
        area.sequencing_confirmation_read_scroll_request(&report),
        Some(1)
    );
    assert_eq!(
        area.sequencing_confirmation_target_scroll_request(&report, &target_order),
        None
    );
    assert_eq!(
        area.sequencing_confirmation_read_scroll_request(&report),
        None
    );

    area.sequencing_confirmation_ui.selected_target_id = "contradicted_target".to_string();
    assert_eq!(
        area.sequencing_confirmation_target_scroll_request(&report, &target_order),
        Some(0)
    );
    area.sequencing_confirmation_ui.review_unresolved_first = false;
    let report_order = area.sequencing_confirmation_cached_target_review_indices(&report, false);
    assert_eq!(
        area.sequencing_confirmation_target_scroll_request(&report, &report_order),
        Some(2)
    );

    area.sequencing_confirmation_ui.selected_evidence_id = "evidence_a".to_string();
    assert_eq!(
        area.sequencing_confirmation_read_scroll_request(&report),
        Some(0)
    );
}

#[test]
fn sequencing_confirmation_virtual_table_height_bounds_visible_rows() {
    assert_eq!(
        MainAreaDna::sequencing_confirmation_virtual_table_height(3, 20.0, 220.0),
        60.0
    );
    let target_height = MainAreaDna::sequencing_confirmation_virtual_table_height(100, 20.0, 220.0);
    let read_height = MainAreaDna::sequencing_confirmation_virtual_table_height(100, 20.0, 280.0);
    assert_eq!(target_height, 220.0);
    assert_eq!(read_height, 280.0);
    assert_eq!((target_height / 20.0) as usize, 11);
    assert_eq!((read_height / 20.0) as usize, 14);
}

#[test]
fn sequencing_confirmation_sync_target_selection_updates_linked_rows() {
    let dna = DNAsequence::from_sequence("ACGTACGTACGTACGTACGT").expect("dna");
    let mut area = MainAreaDna::new(dna, Some("expected_seq".to_string()), None);
    let report = SequencingConfirmationReport {
        targets: vec![SequencingConfirmationTargetResult {
            target_id: "target_b".to_string(),
            label: "Target B".to_string(),
            status: SequencingConfirmationStatus::Contradicted,
            start_0based: 4,
            end_0based_exclusive: 12,
            contradicting_read_ids: vec!["evidence_b".to_string()],
            ..Default::default()
        }],
        reads: vec![SequencingConfirmationReadResult {
            evidence_id: "evidence_b".to_string(),
            read_seq_id: "read_b".to_string(),
            trace_id: Some("trace_b".to_string()),
            contradicted_target_ids: vec!["target_b".to_string()],
            covered_target_ids: vec!["target_b".to_string()],
            ..Default::default()
        }],
        variants: vec![SequencingConfirmationVariantRow {
            variant_id: "variant_b".to_string(),
            label: "Variant B".to_string(),
            target_id: Some("target_b".to_string()),
            evidence_id: "evidence_b".to_string(),
            trace_id: Some("trace_b".to_string()),
            start_0based: 6,
            end_0based_exclusive: 7,
            ..Default::default()
        }],
        ..Default::default()
    };

    area.sequencing_confirmation_sync_target_selection(&report, "target_b");

    assert_eq!(
        area.sequencing_confirmation_ui.selected_target_id,
        "target_b"
    );
    assert_eq!(
        area.sequencing_confirmation_ui.selected_evidence_id,
        "evidence_b"
    );
    assert_eq!(
        area.sequencing_confirmation_ui.selected_variant_id,
        "variant_b"
    );
    assert_eq!(area.sequencing_confirmation_ui.selected_trace_id, "trace_b");
}

#[test]
fn sequencing_confirmation_apply_overview_selection_coverage_gap_selects_gap_target() {
    let dna = DNAsequence::from_sequence("ACGTACGTACGTACGTACGT").expect("dna");
    let mut area = MainAreaDna::new(dna, Some("expected_seq".to_string()), None);
    let report = SequencingConfirmationReport {
        targets: vec![
            SequencingConfirmationTargetResult {
                target_id: "confirmed_target".to_string(),
                label: "Confirmed".to_string(),
                status: SequencingConfirmationStatus::Confirmed,
                start_0based: 0,
                end_0based_exclusive: 8,
                ..Default::default()
            },
            SequencingConfirmationTargetResult {
                target_id: "gap_target".to_string(),
                label: "Gap target".to_string(),
                status: SequencingConfirmationStatus::InsufficientEvidence,
                start_0based: 10,
                end_0based_exclusive: 18,
                ..Default::default()
            },
        ],
        ..Default::default()
    };

    let applied = area.sequencing_confirmation_apply_overview_selection(
        &report,
        SequencingConfirmationOverviewSelection::CoverageGap(11, 16),
    );

    assert!(applied);
    assert_eq!(
        area.sequencing_confirmation_ui.selected_target_id,
        "gap_target"
    );
    assert_eq!(
        area.sequencing_confirmation_ui.selected_gap_start_0based,
        Some(11)
    );
    assert_eq!(
        area.sequencing_confirmation_ui
            .selected_gap_end_0based_exclusive,
        Some(16)
    );
}

#[test]
fn sequencing_confirmation_apply_overview_selection_coverage_gap_without_target_keeps_gap_focus() {
    let dna = DNAsequence::from_sequence("ACGTACGTACGTACGTACGT").expect("dna");
    let mut area = MainAreaDna::new(dna, Some("expected_seq".to_string()), None);
    let report = SequencingConfirmationReport::default();

    let applied = area.sequencing_confirmation_apply_overview_selection(
        &report,
        SequencingConfirmationOverviewSelection::CoverageGap(4, 12),
    );

    assert!(applied);
    assert!(
        area.sequencing_confirmation_ui
            .selected_target_id
            .is_empty()
    );
    assert_eq!(
        area.sequencing_confirmation_ui.selected_gap_start_0based,
        Some(4)
    );
    assert_eq!(
        area.sequencing_confirmation_ui
            .selected_gap_end_0based_exclusive,
        Some(12)
    );
}

#[test]
fn sequencing_confirmation_gap_flanking_reads_pick_nearest_edges() {
    let report = SequencingConfirmationReport {
        reads: vec![
            SequencingConfirmationReadResult {
                evidence_id: "left_far".to_string(),
                best_alignment: SequenceAlignmentReport {
                    aligned_target_start_0based: 0,
                    aligned_target_end_0based_exclusive: 8,
                    identity_fraction: 0.90,
                    ..Default::default()
                },
                ..Default::default()
            },
            SequencingConfirmationReadResult {
                evidence_id: "left_near".to_string(),
                best_alignment: SequenceAlignmentReport {
                    aligned_target_start_0based: 3,
                    aligned_target_end_0based_exclusive: 11,
                    identity_fraction: 0.95,
                    ..Default::default()
                },
                ..Default::default()
            },
            SequencingConfirmationReadResult {
                evidence_id: "right_near".to_string(),
                best_alignment: SequenceAlignmentReport {
                    aligned_target_start_0based: 18,
                    aligned_target_end_0based_exclusive: 24,
                    identity_fraction: 0.91,
                    ..Default::default()
                },
                ..Default::default()
            },
            SequencingConfirmationReadResult {
                evidence_id: "right_far".to_string(),
                best_alignment: SequenceAlignmentReport {
                    aligned_target_start_0based: 24,
                    aligned_target_end_0based_exclusive: 30,
                    identity_fraction: 0.99,
                    ..Default::default()
                },
                ..Default::default()
            },
        ],
        ..Default::default()
    };

    let (left, right) = MainAreaDna::sequencing_confirmation_gap_flanking_reads(&report, 12, 18);

    assert_eq!(left.expect("left flank").evidence_id, "left_near");
    assert_eq!(right.expect("right flank").evidence_id, "right_near");
}

#[test]
fn sequencing_confirmation_gap_primer_suggestions_prioritize_covering_spans() {
    let overlay = SequencingPrimerOverlayReport {
        suggestions: vec![
            SequencingPrimerOverlaySuggestion {
                primer_seq_id: "primer_overlap".to_string(),
                orientation: SequencingPrimerOrientation::ForwardRead,
                three_prime_position_0based: 9,
                predicted_read_span_start_0based: 8,
                predicted_read_span_end_0based_exclusive: 20,
                ..Default::default()
            },
            SequencingPrimerOverlaySuggestion {
                primer_seq_id: "primer_miss".to_string(),
                orientation: SequencingPrimerOrientation::ReverseRead,
                three_prime_position_0based: 2,
                predicted_read_span_start_0based: 0,
                predicted_read_span_end_0based_exclusive: 6,
                ..Default::default()
            },
        ],
        ..Default::default()
    };

    let ranked = MainAreaDna::sequencing_confirmation_gap_primer_suggestions(&overlay, 10, 14);

    assert_eq!(ranked[0].primer_seq_id, "primer_overlap");
}

#[test]
fn sequencing_confirmation_unresolved_review_queue_tracks_targets_variants_and_gaps() {
    let report = SequencingConfirmationReport {
        targets: vec![SequencingConfirmationTargetResult {
            target_id: "target_a".to_string(),
            label: "Target A".to_string(),
            status: SequencingConfirmationStatus::Contradicted,
            start_0based: 2,
            end_0based_exclusive: 8,
            ..Default::default()
        }],
        reads: vec![SequencingConfirmationReadResult {
            evidence_id: "evidence_a".to_string(),
            best_alignment: SequenceAlignmentReport {
                aligned_target_start_0based: 0,
                aligned_target_end_0based_exclusive: 6,
                ..Default::default()
            },
            ..Default::default()
        }],
        variants: vec![SequencingConfirmationVariantRow {
            variant_id: "variant_a".to_string(),
            label: "Variant A".to_string(),
            status: SequencingConfirmationStatus::InsufficientEvidence,
            start_0based: 10,
            end_0based_exclusive: 11,
            ..Default::default()
        }],
        ..Default::default()
    };

    let queue = MainAreaDna::sequencing_confirmation_unresolved_review_queue(&report, 20);

    assert_eq!(
        queue,
        vec![
            SequencingConfirmationOverviewSelection::Target("target_a".to_string()),
            SequencingConfirmationOverviewSelection::Variant("variant_a".to_string()),
            SequencingConfirmationOverviewSelection::CoverageGap(6, 20),
        ]
    );
}

#[test]
fn sequencing_confirmation_step_unresolved_focus_advances_from_target_to_variant() {
    let dna = DNAsequence::from_sequence("ACGTACGTACGTACGTACGT").expect("dna");
    let mut area = MainAreaDna::new(dna, Some("expected_seq".to_string()), None);
    let report = SequencingConfirmationReport {
        targets: vec![SequencingConfirmationTargetResult {
            target_id: "target_a".to_string(),
            label: "Target A".to_string(),
            status: SequencingConfirmationStatus::Contradicted,
            start_0based: 2,
            end_0based_exclusive: 8,
            contradicting_read_ids: vec!["evidence_a".to_string()],
            ..Default::default()
        }],
        reads: vec![SequencingConfirmationReadResult {
            evidence_id: "evidence_a".to_string(),
            covered_target_ids: vec!["target_a".to_string()],
            best_alignment: SequenceAlignmentReport {
                aligned_target_start_0based: 0,
                aligned_target_end_0based_exclusive: 6,
                ..Default::default()
            },
            ..Default::default()
        }],
        variants: vec![SequencingConfirmationVariantRow {
            variant_id: "variant_a".to_string(),
            label: "Variant A".to_string(),
            status: SequencingConfirmationStatus::InsufficientEvidence,
            target_id: Some("target_a".to_string()),
            evidence_id: "evidence_a".to_string(),
            start_0based: 10,
            end_0based_exclusive: 11,
            ..Default::default()
        }],
        ..Default::default()
    };

    area.sequencing_confirmation_sync_target_selection(&report, "target_a");

    let moved = area.sequencing_confirmation_step_unresolved_focus(&report, 20, 1);

    assert!(moved);
    assert_eq!(
        area.sequencing_confirmation_ui.selected_review_focus_kind,
        Some(SequencingConfirmationReviewFocusKind::Variant)
    );
    assert_eq!(
        area.sequencing_confirmation_ui.selected_variant_id,
        "variant_a"
    );
}

#[test]
fn extract_rebase_enzyme_names_from_text_handles_ecor_i_spacing() {
    let lookup = MainAreaDna::rebase_name_lookup_by_normalized();
    let names = MainAreaDna::extract_rebase_enzyme_names_from_text(
        "Multiple Cloning Site (MCS); contains BamHI, SmaI and EcoR I",
        &lookup,
    );
    assert!(names.iter().any(|name| name == "BamHI"));
    assert!(names.iter().any(|name| name == "SmaI"));
    assert!(names.iter().any(|name| name == "EcoRI"));
}

#[test]
fn restriction_display_sets_mode_switch_never_copies_map_preferences_into_analysis() {
    use crate::engine::RestrictionDisplayRequest as Request;
    let engine = Arc::new(RwLock::new(GentleEngine::new()));
    let dna = restriction_ready_dna("AAGAATTCAAAGGATCCAAAA");
    let mut area = MainAreaDna::new(dna, Some("map".into()), Some(engine.clone()));
    {
        let mut guard = engine.write().unwrap();
        guard.display_state_mut().preferred_restriction_enzymes = vec!["EcoRI".into()];
        for request in [
            Request::Create {
                name: "Lab".into(),
                enzymes: vec!["BamHI".into()],
            },
            Request::Select { name: "Lab".into() },
        ] {
            guard
                .apply(Operation::RestrictionDisplaySets {
                    request: Box::new(request),
                })
                .unwrap();
        }
    }
    area.sync_from_engine_display();
    assert_eq!(
        area.dna_display
            .read()
            .unwrap()
            .preferred_restriction_enzymes(),
        ["BamHI"]
    );
    for mode in [
        RestrictionEnzymeDisplayMode::AllInView,
        RestrictionEnzymeDisplayMode::PreferredOnly,
    ] {
        area.set_restriction_display_mode(mode);
        area.sync_from_engine_display();
        let guard = engine.read().unwrap();
        assert_eq!(
            guard.state().display.preferred_restriction_enzymes,
            ["EcoRI"]
        );
        assert_eq!(guard.state().display.map_restriction_enzymes(), ["BamHI"]);
    }
}

#[test]
fn use_mcs_enzymes_prefills_digest_from_mcs_feature() {
    let mut dna = restriction_ready_dna("TTTGAATTCTTTGGATCCTTT");
    dna.features_mut().push(Feature {
        kind: "misc_feature".into(),
        location: Location::simple_range(1, 5),
        qualifiers: vec![
            (
                "label".into(),
                Some("Multiple Cloning Site (MCS)".to_string()),
            ),
            (
                "note".into(),
                Some("contains BamHI, SmaI and EcoR I".to_string()),
            ),
        ],
    });
    let mut area = MainAreaDna::new(dna, Some("s".to_string()), None);
    area.set_digest_enzymes_from_mcs();
    let selected = MainAreaDna::parse_ids(&area.digest_enzymes_text);
    assert!(selected.iter().any(|name| name == "BamHI"));
    assert!(selected.iter().any(|name| name == "EcoRI"));
    assert!(!selected.iter().any(|name| name == "SmaI"));
    assert!(area.op_status.contains("MCS-linked enzyme"));
}

#[test]
fn single_cutter_cds_filter_excludes_non_cds_single_cutters() {
    let mut dna = restriction_ready_dna(&format!(
        "{}{}{}{}",
        "GAATTC",
        "A".repeat(16),
        "GGATCC",
        "A".repeat(20)
    ));
    dna.features_mut().push(Feature {
        kind: "CDS".into(),
        location: Location::simple_range(20, 30),
        qualifiers: vec![("label".into(), Some("coding".to_string()))],
    });
    let mut area = MainAreaDna::new(dna, Some("s".to_string()), None);
    area.set_digest_enzymes_single_cutters(false);
    let all_single = MainAreaDna::parse_ids(&area.digest_enzymes_text);
    assert!(all_single.iter().any(|name| name == "EcoRI"));
    assert!(all_single.iter().any(|name| name == "BamHI"));

    area.set_digest_enzymes_single_cutters(true);
    let cds_single = MainAreaDna::parse_ids(&area.digest_enzymes_text);
    assert!(cds_single.iter().any(|name| name == "BamHI"));
    assert!(!cds_single.iter().any(|name| name == "EcoRI"));
}

#[test]
fn restriction_layer_counts_respect_display_mode_and_total_sites() {
    let mut dna = DNAsequence::from_sequence("GAATTCAAAAGAATTCAAAAGGATCCAAA").expect("seq");
    *dna.restriction_enzymes_mut() = active_restriction_enzymes()
        .into_iter()
        .filter(|enzyme| matches!(enzyme.name.as_str(), "EcoRI" | "BamHI"))
        .collect();
    dna.set_max_restriction_enzyme_sites(None);
    dna.update_computed_features();
    let mut area = MainAreaDna::new(dna, Some("s".to_string()), None);
    {
        let mut display = area.dna_display.write().expect("display");
        display.set_restriction_enzyme_display_mode(RestrictionEnzymeDisplayMode::PreferredOnly);
        display.set_preferred_restriction_enzymes(vec!["EcoRI".to_string()]);
    }
    let preferred_counts = area.compute_layer_visibility_counts();
    assert_eq!(preferred_counts.restriction_site_total_count, 3);
    assert_eq!(preferred_counts.restriction_site_preferred_count, 2);
    assert_eq!(preferred_counts.restriction_site_unique_count, 1);
    assert_eq!(preferred_counts.restriction_site_count, 2);

    area.dna_display
        .write()
        .expect("display")
        .set_restriction_enzyme_display_mode(RestrictionEnzymeDisplayMode::PreferredAndUnique);
    let preferred_and_unique_counts = area.compute_layer_visibility_counts();
    assert_eq!(preferred_and_unique_counts.restriction_site_count, 3);

    area.dna_display
        .write()
        .expect("display")
        .set_restriction_enzyme_display_mode(RestrictionEnzymeDisplayMode::AllInView);
    let all_counts = area.compute_layer_visibility_counts();
    assert_eq!(all_counts.restriction_site_count, 3);
}

#[test]
fn array_layer_button_label_distinguishes_setup_view_and_total_counts() {
    assert_eq!(
        MainAreaDna::array_layer_button_label(0, 0),
        "Array setup..."
    );
    assert_eq!(MainAreaDna::array_layer_button_label(0, 2), "Array (0/2)");
    assert_eq!(MainAreaDna::array_layer_button_label(1, 2), "Array (1/2)");
    assert_eq!(MainAreaDna::array_layer_button_label(2, 2), "Array (2)");
}

#[test]
fn array_setup_opens_sequence_tools_and_requests_probe_region_focus() {
    let dna = DNAsequence::from_sequence("ACGTACGT").expect("sequence");
    let mut area = MainAreaDna::new(dna, Some("array-setup".to_string()), None);
    area.probe_region_apt_platform.clear();
    area.probe_region_apt_normalization.clear();
    area.probe_region_apt_coordinate_system.clear();
    area.probe_region_apt_genome_build.clear();

    area.open_array_setup();

    assert!(area.show_engine_ops);
    assert!(area.probe_region_setup_requested);
    assert_eq!(area.probe_region_apt_platform, "Clariom_D_Human");
    assert_eq!(area.probe_region_apt_normalization, "rma-sketch");
    assert_eq!(area.probe_region_apt_coordinate_system, "hg38");
    assert_eq!(area.probe_region_apt_genome_build, "GRCh38");
    assert!(area.op_status.contains("Clariom D"));
}

#[test]
fn local_tp73_array_preflight_suggestion_uses_shared_shell_contract() {
    let line = MainAreaDna::local_tp73_probe_region_preflight_command("/tmp/gentle probe regions");
    let parsed = parse_shell_line(&line).expect("suggested command should parse");

    let ShellCommand::ArraysProbeRegions {
        dataset,
        genes,
        platform,
        output_dir,
        dry_run,
        ..
    } = parsed
    else {
        panic!("expected arrays probe-regions command");
    };
    assert_eq!(dataset.as_deref(), Some("E-MTAB-14704"));
    assert_eq!(genes, vec!["TP73"]);
    assert_eq!(platform.as_deref(), Some("Clariom_D_Human"));
    assert_eq!(output_dir.as_deref(), Some("/tmp/gentle probe regions"));
    assert!(dry_run);
}

#[test]
fn array_layer_counts_distinguish_visible_and_full_sequence_features() {
    let mut dna = DNAsequence::from_sequence(&"ACGT".repeat(75)).expect("sequence");
    for (start, end, label) in [(20, 30, "visible-array"), (220, 230, "distant-array")] {
        dna.features_mut().push(Feature {
            kind: "track".into(),
            location: Location::simple_range(start, end),
            qualifiers: vec![
                ("label".into(), Some(label.to_string())),
                (
                    "gentle_generated".into(),
                    Some("microarray_track_projection".to_string()),
                ),
            ],
        });
    }
    let mut area = MainAreaDna::new(dna, Some("array-locus".to_string()), None);
    area.set_linear_viewport(0, 100);

    let counts = area.compute_layer_visibility_counts();
    assert_eq!(counts.array_count(), 1);
    assert_eq!(counts.array_total_count(), 2);
}

#[test]
fn nearest_array_navigation_uses_shared_feature_query_for_both_projection_tags() {
    let mut dna = DNAsequence::from_sequence(&"ACGT".repeat(75)).expect("sequence");
    dna.features_mut().push(Feature {
        kind: "track".into(),
        location: Location::simple_range(20, 30),
        qualifiers: vec![
            ("label".into(), Some("track-source-array".to_string())),
            ("gentle_track_source".into(), Some("Array".to_string())),
        ],
    });
    dna.features_mut().push(Feature {
        kind: "track".into(),
        location: Location::simple_range(80, 90),
        qualifiers: vec![
            ("label".into(), Some("generated-array".to_string())),
            (
                "gentle_generated".into(),
                Some("microarray_track_projection".to_string()),
            ),
        ],
    });
    let mut state = ProjectState::default();
    state
        .sequences
        .insert("array-locus".to_string(), dna.clone());
    let engine = Arc::new(RwLock::new(GentleEngine::from_state(state)));
    let area = MainAreaDna::new(dna, Some("array-locus".to_string()), Some(engine));

    let nearest = area
        .query_nearest_array_feature(75)
        .expect("shared nearest-array query")
        .expect("nearest array feature");

    assert_eq!(nearest.0, 1);
    assert_eq!(nearest.1, 5);
    assert_eq!(nearest.2, "generated-array");
}

#[test]
fn open_array_setup_restores_missing_clariom_d_defaults() {
    let dna = DNAsequence::from_sequence("ACGT").expect("sequence");
    let mut area = MainAreaDna::new(dna, Some("array-locus".to_string()), None);
    area.probe_region_apt_platform.clear();
    area.probe_region_apt_normalization.clear();
    area.probe_region_apt_coordinate_system.clear();
    area.probe_region_apt_genome_build.clear();
    area.probe_region_output_dir.clear();
    area.probe_region_projection_seq_id.clear();

    area.open_array_setup();

    assert!(area.show_engine_ops);
    assert!(area.probe_region_setup_requested);
    assert_eq!(area.probe_region_apt_platform, "Clariom_D_Human");
    assert_eq!(area.probe_region_apt_normalization, "rma-sketch");
    assert_eq!(area.probe_region_apt_coordinate_system, "hg38");
    assert_eq!(area.probe_region_apt_genome_build, "GRCh38");
    assert_eq!(area.probe_region_output_dir, "analysis/probe_regions");
    assert_eq!(area.probe_region_projection_seq_id, "array-locus");
}

#[test]
fn layer_visibility_counts_reuse_cache_until_display_changes() {
    let dna = DNAsequence::from_sequence("ATGCGCGCATGC").expect("seq");
    let mut area = MainAreaDna::new(dna, Some("s".to_string()), None);

    let first = area.compute_layer_visibility_counts();
    let second = area.compute_layer_visibility_counts();
    assert_eq!(first.gc_region_count, second.gc_region_count);
    assert_eq!(area.layer_visibility_cache_misses, 1);
    assert_eq!(area.layer_visibility_cache_hits, 1);

    area.dna_display
        .write()
        .expect("display")
        .set_gc_content_bin_size_bp(3);
    let _ = area.compute_layer_visibility_counts();
    assert_eq!(area.layer_visibility_cache_misses, 2);
}

#[test]
fn window_title_reuses_lineage_lookup_cache() {
    let dna = DNAsequence::from_sequence("ATGC").expect("seq");
    let engine = Arc::new(RwLock::new(GentleEngine::new()));
    let area = MainAreaDna::new(dna, Some("seq".to_string()), Some(engine.clone()));
    assert_eq!(area.window_title(), "seq (seq)");
    engine
        .write()
        .expect("engine")
        .display_state_mut()
        .linear_view_start_bp = 25;
    assert_eq!(area.window_title(), "seq (seq)");
    let write_guard = engine.write().expect("engine");
    assert_eq!(area.window_title(), "seq (seq)");
    drop(write_guard);
    let cache = area.window_title_cache.lock().expect("title cache");
    assert_eq!(cache.misses, 1);
    assert_eq!(cache.hits, 2);
}

#[test]
fn collect_tfbs_scan_settings_merges_and_sorts_per_tf_thresholds() {
    let dna = DNAsequence::from_sequence("TTTTATAAAGGGTATAAATTT").expect("sequence");
    let mut area = MainAreaDna::new(dna, Some("seq1".to_string()), None);
    area.tfbs_motifs = "TP73,SP1".to_string();
    area.tfbs_min_llr_bits = "1.5".to_string();
    area.tfbs_min_llr_quantile = "0.8".to_string();
    area.tfbs_per_tf_min_llr_bits = "TP73=0.5,SP1=1.25".to_string();
    area.tfbs_per_tf_min_llr_quantile = "TP73=0.95".to_string();

    let (motifs, min_bits, min_quantile, overrides) = area
        .collect_tfbs_scan_settings()
        .expect("tfbs scan settings");

    assert_eq!(motifs, vec!["TP73".to_string(), "SP1".to_string()]);
    assert_eq!(min_bits, Some(1.5));
    assert_eq!(min_quantile, Some(0.8));
    assert_eq!(overrides.len(), 2);
    assert_eq!(overrides[0].tf, "SP1");
    assert_eq!(overrides[0].min_llr_bits, Some(1.25));
    assert_eq!(overrides[0].min_llr_quantile, None);
    assert_eq!(overrides[1].tf, "TP73");
    assert_eq!(overrides[1].min_llr_bits, Some(0.5));
    assert_eq!(overrides[1].min_llr_quantile, Some(0.95));
}

#[test]
fn collect_tfbs_scan_settings_requires_motif_selection() {
    let dna = DNAsequence::from_sequence("TTTTATAAAGGGTATAAATTT").expect("sequence");
    let area = MainAreaDna::new(dna, Some("seq1".to_string()), None);

    let err = area
        .collect_tfbs_scan_settings()
        .expect_err("missing motif selection should fail");

    assert!(err.contains("Provide at least one TF motif"));
}

#[test]
fn current_engine_ops_state_records_tfbs_score_track_controls() {
    let dna = DNAsequence::from_sequence("TTTTATAAAGGGTATAAATTT").expect("sequence");
    let mut area = MainAreaDna::new(dna, Some("seq1".to_string()), None);
    area.tfbs_score_track_value_kind = TfbsScoreTrackValueKind::TrueLogOddsBackgroundTailLog10;
    area.tfbs_score_track_clip_negative = false;

    let state = area.current_engine_ops_state();

    assert_eq!(
        state.tfbs_score_track_value_kind,
        TfbsScoreTrackValueKind::TrueLogOddsBackgroundTailLog10
    );
    assert!(!state.tfbs_score_track_clip_negative);
}

#[test]
fn current_engine_ops_state_records_tfbs_track_similarity_controls() {
    let dna = DNAsequence::from_sequence("TTTTATAAAGGGTATAAATTT").expect("sequence");
    let mut area = MainAreaDna::new(dna, Some("seq1".to_string()), None);
    area.tfbs_track_similarity_anchor_motif = "TP53".to_string();
    area.tfbs_track_similarity_all_candidates = false;
    area.tfbs_track_similarity_candidate_motifs = "TP63,TP73".to_string();
    area.tfbs_track_similarity_species_filters = "human,mouse".to_string();
    area.tfbs_track_similarity_include_remote_metadata = true;
    area.tfbs_track_similarity_limit = "15".to_string();
    area.tfbs_track_similarity_ranking_metric = TfbsTrackSimilarityRankingMetric::SmoothedPearson;

    let state = area.current_engine_ops_state();

    assert_eq!(state.tfbs_track_similarity_anchor_motif, "TP53");
    assert!(!state.tfbs_track_similarity_all_candidates);
    assert_eq!(state.tfbs_track_similarity_candidate_motifs, "TP63,TP73");
    assert_eq!(state.tfbs_track_similarity_species_filters, "human,mouse");
    assert!(state.tfbs_track_similarity_include_remote_metadata);
    assert_eq!(state.tfbs_track_similarity_limit, "15");
    assert_eq!(
        state.tfbs_track_similarity_ranking_metric,
        TfbsTrackSimilarityRankingMetric::SmoothedPearson
    );
}

#[test]
fn tfbs_score_track_controls_default_when_missing_in_serialized_engine_ops_state() {
    let dna = DNAsequence::from_sequence("ACGT").unwrap();
    let area = MainAreaDna::new(dna, None, None);
    let mut value = serde_json::to_value(area.current_engine_ops_state()).unwrap();
    value
        .as_object_mut()
        .unwrap()
        .remove("tfbs_score_track_value_kind");
    value
        .as_object_mut()
        .unwrap()
        .remove("tfbs_score_track_clip_negative");

    let decoded: super::EngineOpsUiState = serde_json::from_value(value).unwrap();

    assert_eq!(
        decoded.tfbs_score_track_value_kind,
        TfbsScoreTrackValueKind::LlrBits
    );
    assert!(decoded.tfbs_score_track_clip_negative);
}

#[test]
fn tfbs_track_similarity_controls_default_when_missing_in_serialized_engine_ops_state() {
    let dna = DNAsequence::from_sequence("ACGT").unwrap();
    let area = MainAreaDna::new(dna, None, None);
    let mut value = serde_json::to_value(area.current_engine_ops_state()).unwrap();
    let object = value.as_object_mut().unwrap();
    object.remove("tfbs_track_similarity_anchor_motif");
    object.remove("tfbs_track_similarity_all_candidates");
    object.remove("tfbs_track_similarity_candidate_motifs");
    object.remove("tfbs_track_similarity_species_filters");
    object.remove("tfbs_track_similarity_include_remote_metadata");
    object.remove("tfbs_track_similarity_limit");
    object.remove("tfbs_track_similarity_ranking_metric");

    let decoded: super::EngineOpsUiState = serde_json::from_value(value).unwrap();

    assert!(decoded.tfbs_track_similarity_anchor_motif.is_empty());
    assert!(decoded.tfbs_track_similarity_all_candidates);
    assert!(decoded.tfbs_track_similarity_candidate_motifs.is_empty());
    assert!(decoded.tfbs_track_similarity_species_filters.is_empty());
    assert!(!decoded.tfbs_track_similarity_include_remote_metadata);
    assert!(decoded.tfbs_track_similarity_limit.is_empty());
    assert_eq!(
        decoded.tfbs_track_similarity_ranking_metric,
        TfbsTrackSimilarityRankingMetric::SmoothedSpearman
    );
}

#[test]
fn whole_sequence_tfbs_scan_uses_shared_engine_report_path() {
    let dna = DNAsequence::from_sequence("TTTTATAAAGGGTATAAATTT").expect("sequence");
    let mut state = ProjectState::default();
    state.sequences.insert("seq1".to_string(), dna.clone());
    let engine = Arc::new(RwLock::new(GentleEngine::from_state(state)));
    let mut area = MainAreaDna::new(dna, Some("seq1".to_string()), Some(engine));
    area.tfbs_motifs = "TATAAA".to_string();

    area.scan_whole_sequence_for_tfbs_hits();

    assert!(area.op_status.contains("TFBS scan for whole sequence"));
    assert!(area.op_status.contains("matched"));
    assert!(area.op_status.contains("TATAAA@3+"));
    let report = area
        .cached_tfbs_hit_scan
        .as_ref()
        .expect("cached TFBS hit scan");
    assert_eq!(report.scan_start_0based, 0);
    assert_eq!(report.scan_end_0based_exclusive, 21);
    assert_eq!(report.motifs_requested, vec!["TATAAA".to_string()]);
    assert!(!report.rows.is_empty());
    assert!(
        report
            .rows
            .iter()
            .any(|row| row.source_match_start_0based == 3 && row.forward_strand)
    );
}

#[test]
fn whole_sequence_restriction_site_scan_caches_shared_engine_report() {
    let dna = DNAsequence::from_sequence("GAATTCCCGGGATCC").expect("sequence");
    let mut state = ProjectState::default();
    state.sequences.insert("seq1".to_string(), dna.clone());
    let engine = Arc::new(RwLock::new(GentleEngine::from_state(state)));
    let mut area = MainAreaDna::new(dna, Some("seq1".to_string()), Some(engine));

    area.scan_whole_sequence_for_restriction_sites();

    assert!(
        area.op_status
            .contains("Restriction-site scan for whole sequence")
    );
    let report = area
        .cached_restriction_site_scan
        .as_ref()
        .expect("cached restriction-site scan");
    assert_eq!(report.scan_start_0based, 0);
    assert_eq!(report.scan_end_0based_exclusive, 15);
    assert!(
        report.rows.iter().any(|row| row.enzyme_name == "EcoRI"),
        "EcoRI should be present in the cached scan report"
    );
    assert!(
        report.rows.iter().any(|row| row.enzyme_name == "SmaI"),
        "SmaI should be present in the cached scan report"
    );
}

#[test]
fn whole_sequence_tfbs_score_tracks_use_shared_engine_report_path() {
    let dna = DNAsequence::from_sequence("TTTTATAAAGGGTATAAATTT").expect("sequence");
    let mut state = ProjectState::default();
    state.sequences.insert("seq1".to_string(), dna.clone());
    let engine = Arc::new(RwLock::new(GentleEngine::from_state(state)));
    let mut area = MainAreaDna::new(dna, Some("seq1".to_string()), Some(engine));
    area.tfbs_motifs = "TATAAA".to_string();

    area.show_whole_sequence_tfbs_score_tracks();
    assert!(area.tfbs_task.is_some());

    let ctx = eframe::egui::Context::default();
    let wait_started = Instant::now();
    while area.tfbs_task.is_some() && wait_started.elapsed() < Duration::from_secs(15) {
        area.poll_tfbs_task(&ctx);
        std::thread::sleep(Duration::from_millis(2));
    }
    if area.tfbs_task.is_some() {
        area.poll_tfbs_task(&ctx);
    }
    assert!(
        area.tfbs_task.is_none(),
        "tfbs score-track task should finish"
    );
    assert!(
        area.op_status
            .contains("TFBS score tracks for whole sequence")
    );
    assert!(area.op_status.contains("0..21"));
    let report = area
        .cached_tfbs_score_tracks
        .as_ref()
        .expect("cached TFBS score tracks");
    assert_eq!(report.view_start_0based, 0);
    assert_eq!(report.view_end_0based_exclusive, 21);
    assert_eq!(report.motifs_requested, vec!["TATAAA".to_string()]);
}

#[test]
fn whole_sequence_tfbs_track_similarity_uses_shared_engine_report_path() {
    let dna = DNAsequence::from_sequence(&"ACGT".repeat(16)).expect("sequence");
    let mut state = ProjectState::default();
    state.sequences.insert("seq1".to_string(), dna.clone());
    let engine = Arc::new(RwLock::new(GentleEngine::from_state(state)));
    let mut area = MainAreaDna::new(dna, Some("seq1".to_string()), Some(engine));
    area.tfbs_track_similarity_anchor_motif = "ACGT".to_string();
    area.tfbs_track_similarity_all_candidates = false;
    area.tfbs_track_similarity_candidate_motifs = "CGTA,TACG".to_string();

    area.show_whole_sequence_tfbs_track_similarity();
    assert!(area.tfbs_task.is_some());

    let ctx = eframe::egui::Context::default();
    let wait_started = Instant::now();
    while area.tfbs_task.is_some() && wait_started.elapsed() < Duration::from_secs(15) {
        area.poll_tfbs_task(&ctx);
        std::thread::sleep(Duration::from_millis(2));
    }
    if area.tfbs_task.is_some() {
        area.poll_tfbs_task(&ctx);
    }
    assert!(
        area.tfbs_task.is_none(),
        "tfbs similarity task should finish"
    );
    assert!(
        area.op_status
            .contains("TFBS similarity for whole sequence")
    );
    let report = area
        .cached_tfbs_track_similarity
        .as_ref()
        .expect("cached TFBS similarity report");
    assert_eq!(report.view_start_0based, 0);
    assert_eq!(report.view_end_0based_exclusive, 64);
    assert_eq!(report.anchor_requested, "ACGT");
    assert_eq!(
        report.candidates_requested,
        vec!["CGTA".to_string(), "TACG".to_string()]
    );
    assert_eq!(
        report.ranking_metric,
        TfbsTrackSimilarityRankingMetric::SmoothedSpearman
    );
    assert!(!report.rows.is_empty());
}

#[test]
fn cutrun_regulatory_support_gui_uses_shared_engine_report_path() {
    let _motif_registry_guard = crate::tf_motifs::test_registry_lock()
        .lock()
        .unwrap_or_else(|error| error.into_inner());
    let td = tempdir().expect("tempdir");
    let root = td.path();
    let sp1_consensus = "TATAAA";
    let supported_prefix = "TTGACCAA";
    let sequence = format!("{supported_prefix}{sp1_consensus}AACCGGTT");
    let fasta = root.join("toy.fa");
    let gtf = root.join("toy.gtf");
    fs::write(&fasta, format!(">chr1\n{sequence}\n")).expect("write FASTA");
    fs::write(
        &gtf,
        format!(
            "chr1\tsrc\tgene\t1\t{}\t.\t+\t.\tgene_id \"GENE1\"; gene_name \"GENE1\";\n",
            sequence.len()
        ),
    )
    .expect("write GTF");
    let catalog_path = root.join("catalog.json");
    let cache_dir = root.join("cache");
    fs::write(
        &catalog_path,
        serde_json::to_string_pretty(&json!({
            "ToyGenome": {
                "sequence_local": fasta.to_string_lossy(),
                "annotations_local": gtf.to_string_lossy(),
                "cache_dir": cache_dir.to_string_lossy()
            }
        }))
        .expect("serialize catalog"),
    )
    .expect("write catalog");
    let mut engine_value = GentleEngine::new();
    engine_value
        .apply(Operation::PrepareGenome {
            genome_id: "ToyGenome".to_string(),
            catalog_path: Some(catalog_path.to_string_lossy().to_string()),
            cache_dir: None,
            timeout_seconds: None,
        })
        .expect("prepare toy genome");
    engine_value
        .apply(Operation::ExtractGenomeRegion {
            genome_id: "ToyGenome".to_string(),
            chromosome: "chr1".to_string(),
            start_1based: 1,
            end_1based: sequence.len(),
            output_id: Some("seq1".to_string()),
            annotation_scope: None,
            max_annotation_features: None,
            include_genomic_annotation: None,
            catalog_path: Some(catalog_path.to_string_lossy().to_string()),
            cache_dir: None,
        })
        .expect("extract anchored toy ROI");
    let dna = {
        let dna = engine_value
            .state_mut()
            .sequences
            .get_mut("seq1")
            .expect("extracted sequence");
        dna.features_mut().push(Feature {
            kind: "TFBS".into(),
            location: Location::simple_range(
                supported_prefix.len() as i64,
                (supported_prefix.len() + sp1_consensus.len()) as i64,
            ),
            qualifiers: vec![
                ("label".into(), Some("TATAAA".to_string())),
                ("bound_moiety".into(), Some("TATAAA".to_string())),
            ],
        });
        dna.clone()
    };
    let engine = Arc::new(RwLock::new(engine_value));
    let reads_path = root.join("cutrun_reads.fa");
    fs::write(
        &reads_path,
        format!(
            ">support_a\n{supported_prefix}{sp1_consensus}\n>support_b\n{supported_prefix}{sp1_consensus}\n"
        ),
    )
    .expect("write CUT&RUN reads");
    engine
        .write()
        .expect("engine lock")
        .apply(Operation::InterpretCutRunReads {
            seq_id: "seq1".to_string(),
            input_r1_path: Some(reads_path.to_string_lossy().to_string()),
            input_r2_path: None,
            dataset_id: None,
            catalog_path: None,
            cache_dir: None,
            input_format: CutRunInputFormat::Fasta,
            read_layout: CutRunReadLayout::SingleEnd,
            roi_flank_bp: 0,
            seed_filter: CutRunSeedFilterConfig {
                kmer_len: 4,
                min_seed_matches: 1,
            },
            align_config: CutRunAlignConfig {
                max_mismatches: 0,
                min_identity_fraction: 1.0,
                max_fragment_span_bp: 64,
            },
            deduplicate_fragments: false,
            report_id: Some("gui_cutrun_reads".to_string()),
            checkpoint_path: None,
            checkpoint_every_reads: 10,
        })
        .expect("interpret CUT&RUN reads");

    let mut area = MainAreaDna::new(dna, Some("seq1".to_string()), Some(engine));
    area.cutrun_regulatory_read_report_ids = "gui_cutrun_reads".to_string();

    area.inspect_cutrun_regulatory_support_for_active_sequence();

    assert!(
        area.op_status
            .contains("CUT&RUN regulatory support for 'seq1'"),
        "expected CUT&RUN summary status, got: {}",
        area.op_status
    );
    assert!(
        area.op_status.contains("merged 1 source(s)"),
        "expected merged-source count in status, got: {}",
        area.op_status
    );
    let report = area
        .cached_cutrun_regulatory_support
        .as_ref()
        .expect("cached CUT&RUN regulatory-support report");
    assert_eq!(report.seq_id, "seq1");
    assert_eq!(report.evidence_sources.len(), 1);
    assert!(!report.support_windows.is_empty());
    assert_eq!(report.confirmed_tfbs_rows.len(), 1);
    assert_eq!(
        report.confirmed_tfbs_rows[0].motif_label.as_deref(),
        Some("TATAAA")
    );
}

#[test]
fn whole_sequence_tfbs_score_tracks_can_be_cancelled() {
    let dna = DNAsequence::from_sequence("TTTTATAAAGGGTATAAATTT").expect("sequence");
    let mut state = ProjectState::default();
    state.sequences.insert("seq1".to_string(), dna.clone());
    let engine = Arc::new(RwLock::new(GentleEngine::from_state(state)));
    let mut area = MainAreaDna::new(dna, Some("seq1".to_string()), Some(engine));
    area.tfbs_motifs = "TATAAA".to_string();

    area.show_whole_sequence_tfbs_score_tracks();
    let task = area.tfbs_task.as_ref().expect("tfbs task started");
    task.cancel_requested
        .store(true, std::sync::atomic::Ordering::Relaxed);

    let ctx = eframe::egui::Context::default();
    for _ in 0..300 {
        area.poll_tfbs_task(&ctx);
        if area.tfbs_task.is_none() {
            break;
        }
        std::thread::sleep(Duration::from_millis(2));
    }
    assert!(
        area.tfbs_task.is_none(),
        "cancelled tfbs score-track task should stop"
    );
    assert!(area.cached_tfbs_score_tracks.is_none());
    assert!(area.op_status.to_ascii_lowercase().contains("cancelled"));
}

#[test]
fn parse_positive_usize_text_rejects_zero_and_non_integer() {
    assert!(
        MainAreaDna::parse_positive_usize_text("0", "extension length")
            .unwrap_err()
            .contains(">= 1")
    );
    assert!(
        MainAreaDna::parse_positive_usize_text("abc", "extension length")
            .unwrap_err()
            .contains("expected an integer")
    );
}

#[test]
fn dotplot_window_count_respects_word_and_step() {
    assert_eq!(MainAreaDna::dotplot_window_count(1001, 11, 11), 91);
    assert_eq!(MainAreaDna::dotplot_window_count(1001, 9, 4), 249);
    assert_eq!(MainAreaDna::dotplot_window_count(8, 9, 1), 0);
    assert_eq!(MainAreaDna::dotplot_window_count(100, 0, 1), 0);
}

#[test]
fn dotplot_svg_default_filename_mentions_parameters() {
    let dna = DNAsequence::from_sequence("ACGTACGTACGTACGT").expect("sequence");
    let area = MainAreaDna::new(dna, Some("seq1".to_string()), None);
    let mut view = DotplotView::default();
    view.dotplot_id = "tp73.dotplot.primary".to_string();
    view.seq_id = "tp73.ncbi".to_string();
    view.reference_seq_id = Some("NC_000001".to_string());
    view.span_start_0based = 3_652_306;
    view.span_end_0based = 3_736_201;
    view.reference_span_start_0based = 3_652_306;
    view.reference_span_end_0based = 3_736_201;
    view.mode = DotplotMode::PairForward;
    view.word_size = 9;
    view.step_bp = 4;
    view.max_mismatches = 1;
    view.tile_bp = Some(250);
    let mut track = FlexibilityTrack::default();
    track.track_id = "tp73.flex.track".to_string();
    track.model = FlexibilityModel::AtRichness;
    track.bin_bp = 50;
    track.smoothing_bp = Some(150);
    let file_name = area.default_dotplot_svg_file_name(
        &view,
        Some(&track),
        0.35,
        1.75,
        DotplotOverlayXAxisMode::PercentLength,
        None,
    );
    assert!(file_name.ends_with(".svg"));
    assert!(file_name.contains("pair_forward"));
    assert!(file_name.contains("_w9_s4_mm1_tile250_"));
    assert!(file_name.contains("_th35_gain175"));
    assert!(file_name.contains("_fx-tp73_flex_track_at_richness_b50_sm150"));
}

#[test]
fn dotplot_svg_export_document_contains_summary_and_cells() {
    let mut view = DotplotView::default();
    view.dotplot_id = "toy_plot".to_string();
    view.seq_id = "q1".to_string();
    view.reference_seq_id = Some("r1".to_string());
    view.mode = DotplotMode::SelfForward;
    view.span_start_0based = 0;
    view.span_end_0based = 200;
    view.reference_span_start_0based = 0;
    view.reference_span_end_0based = 200;
    view.word_size = 7;
    view.step_bp = 1;
    view.max_mismatches = 1;
    view.point_count = 3;
    view.points = vec![
        crate::engine::DotplotMatchPoint {
            x_0based: 10,
            y_0based: 10,
            mismatches: 0,
        },
        crate::engine::DotplotMatchPoint {
            x_0based: 30,
            y_0based: 35,
            mismatches: 1,
        },
        crate::engine::DotplotMatchPoint {
            x_0based: 150,
            y_0based: 151,
            mismatches: 0,
        },
    ];
    let svg = MainAreaDna::build_dotplot_svg_document(&view, None, 0.10, 1.50, Some((25, 26)));
    assert!(svg.starts_with("<svg "));
    assert!(svg.contains("Dotplot workspace export: toy_plot"));
    assert!(svg.contains("mode=self_forward"));
    assert!(svg.contains("threshold=0.10 gain=1.50"));
    assert!(svg.contains("overlap by 6 bp"));
    assert!(svg.contains("7 consecutive ordered windows"));
    assert!(svg.contains("GENtle dotplot SVG export"));
    assert!(svg.contains("<rect "));
}

#[test]
fn dotplot_svg_default_filename_mentions_overlay_owner_and_series_count() {
    let dna = DNAsequence::from_sequence("ACGTACGTACGTACGT").expect("sequence");
    let area = MainAreaDna::new(dna, Some("ref".to_string()), None);
    let mut view = DotplotView::default();
    view.dotplot_id = "tp53.overlay".to_string();
    view.owner_seq_id = "tp53_genomic".to_string();
    view.seq_id = "tp53_201".to_string();
    view.reference_seq_id = Some("tp53_genomic".to_string());
    view.reference_span_start_0based = 7_661_778;
    view.reference_span_end_0based = 7_687_546;
    view.mode = DotplotMode::PairForward;
    view.word_size = 7;
    view.step_bp = 1;
    view.max_mismatches = 0;
    view.series_count = 2;
    view.query_series = vec![
        crate::engine::DotplotQuerySeries {
            series_id: "tp53.overlay.series1".to_string(),
            seq_id: "tp53_201".to_string(),
            label: "TP53-201".to_string(),
            transcript_feature_id: None,
            query_anchor_0based: None,
            query_anchor_label: None,
            color_rgb: [29, 78, 216],
            mode: DotplotMode::PairForward,
            span_start_0based: 0,
            span_end_0based: 1_234,
            point_count: 0,
            points: vec![],
            boxplot_bin_count: 0,
            boxplot_bins: vec![],
        },
        crate::engine::DotplotQuerySeries {
            series_id: "tp53.overlay.series2".to_string(),
            seq_id: "tp53_202".to_string(),
            label: "TP53-202".to_string(),
            transcript_feature_id: None,
            query_anchor_0based: None,
            query_anchor_label: None,
            color_rgb: [220, 38, 38],
            mode: DotplotMode::PairForward,
            span_start_0based: 0,
            span_end_0based: 1_118,
            point_count: 0,
            points: vec![],
            boxplot_bin_count: 0,
            boxplot_bins: vec![],
        },
    ];
    let file_name = area.default_dotplot_svg_file_name(
        &view,
        None,
        0.20,
        1.25,
        DotplotOverlayXAxisMode::RightAlignedBp,
        None,
    );
    assert!(file_name.ends_with(".svg"));
    assert!(file_name.contains("owner-tp53_genomic"));
    assert!(file_name.contains("overlay2_series"));
    assert!(file_name.contains("pair_forward"));
    assert!(file_name.contains("x-right_aligned_bp"));
}

#[test]
fn dotplot_svg_default_filename_mentions_shared_exon_anchor() {
    let dna = DNAsequence::from_sequence("ACGTACGTACGTACGT").expect("sequence");
    let area = MainAreaDna::new(dna, Some("ref".to_string()), None);
    let mut view = DotplotView::default();
    view.dotplot_id = "toy.anchor.overlay".to_string();
    view.owner_seq_id = "toy_anchor_locus".to_string();
    view.seq_id = "toy_anchor_tx1".to_string();
    view.reference_seq_id = Some("toy_anchor_locus".to_string());
    view.reference_span_start_0based = 0;
    view.reference_span_end_0based = 240;
    view.mode = DotplotMode::PairForward;
    view.word_size = 7;
    view.step_bp = 1;
    view.max_mismatches = 0;
    view.series_count = 3;
    view.query_series = vec![
        crate::engine::DotplotQuerySeries {
            series_id: "s1".to_string(),
            seq_id: "toy_anchor_tx1".to_string(),
            label: "toy-1".to_string(),
            color_rgb: [29, 78, 216],
            transcript_feature_id: Some(0),
            query_anchor_0based: None,
            query_anchor_label: None,
            mode: DotplotMode::PairForward,
            span_start_0based: 0,
            span_end_0based: 120,
            point_count: 0,
            points: vec![],
            boxplot_bin_count: 0,
            boxplot_bins: vec![],
        },
        crate::engine::DotplotQuerySeries {
            series_id: "s2".to_string(),
            seq_id: "toy_anchor_tx2".to_string(),
            label: "toy-2".to_string(),
            color_rgb: [220, 38, 38],
            transcript_feature_id: Some(1),
            query_anchor_0based: None,
            query_anchor_label: None,
            mode: DotplotMode::PairForward,
            span_start_0based: 0,
            span_end_0based: 132,
            point_count: 0,
            points: vec![],
            boxplot_bin_count: 0,
            boxplot_bins: vec![],
        },
        crate::engine::DotplotQuerySeries {
            series_id: "s3".to_string(),
            seq_id: "toy_anchor_tx3".to_string(),
            label: "toy-3".to_string(),
            color_rgb: [5, 150, 105],
            transcript_feature_id: Some(2),
            query_anchor_0based: None,
            query_anchor_label: None,
            mode: DotplotMode::PairForward,
            span_start_0based: 0,
            span_end_0based: 140,
            point_count: 0,
            points: vec![],
            boxplot_bin_count: 0,
            boxplot_bins: vec![],
        },
    ];
    let file_name = area.default_dotplot_svg_file_name(
        &view,
        None,
        0.08,
        2.80,
        DotplotOverlayXAxisMode::SharedExonAnchor,
        Some(&DotplotOverlayAnchorExonRef {
            start_1based: 181,
            end_1based: 215,
        }),
    );
    assert!(file_name.contains("x-shared_exon_anchor"));
    assert!(file_name.contains("anchor-181_215"));
}

#[test]
fn dotplot_svg_default_filename_mentions_query_anchor_label() {
    let dna = DNAsequence::from_sequence("ACGTACGTACGTACGT").expect("sequence");
    let area = MainAreaDna::new(dna, Some("ref".to_string()), None);
    let mut view = DotplotView::default();
    view.dotplot_id = "p53.family.overlay".to_string();
    view.owner_seq_id = "tp73_family_ref".to_string();
    view.seq_id = "tp73_family_ref".to_string();
    view.reference_seq_id = Some("tp73_family_ref".to_string());
    view.reference_span_start_0based = 0;
    view.reference_span_end_0based = 5192;
    view.mode = DotplotMode::PairForward;
    view.word_size = 9;
    view.step_bp = 2;
    view.max_mismatches = 0;
    view.series_count = 3;
    view.query_series = vec![
        crate::engine::DotplotQuerySeries {
            series_id: "tp73".to_string(),
            seq_id: "tp73_family_ref".to_string(),
            label: "TP73".to_string(),
            color_rgb: [29, 78, 216],
            transcript_feature_id: None,
            query_anchor_0based: Some(926),
            query_anchor_label: Some("shared core motif".to_string()),
            mode: DotplotMode::PairForward,
            span_start_0based: 0,
            span_end_0based: 5192,
            point_count: 0,
            points: vec![],
            boxplot_bin_count: 0,
            boxplot_bins: vec![],
        },
        crate::engine::DotplotQuerySeries {
            series_id: "tp63".to_string(),
            seq_id: "tp63_family_query".to_string(),
            label: "TP63".to_string(),
            color_rgb: [220, 38, 38],
            transcript_feature_id: None,
            query_anchor_0based: Some(1044),
            query_anchor_label: Some("shared core motif".to_string()),
            mode: DotplotMode::PairForward,
            span_start_0based: 0,
            span_end_0based: 4944,
            point_count: 0,
            points: vec![],
            boxplot_bin_count: 0,
            boxplot_bins: vec![],
        },
        crate::engine::DotplotQuerySeries {
            series_id: "tp53".to_string(),
            seq_id: "tp53_family_query".to_string(),
            label: "TP53".to_string(),
            color_rgb: [5, 150, 105],
            transcript_feature_id: None,
            query_anchor_0based: Some(707),
            query_anchor_label: Some("shared core motif".to_string()),
            mode: DotplotMode::PairForward,
            span_start_0based: 0,
            span_end_0based: 1018,
            point_count: 0,
            points: vec![],
            boxplot_bin_count: 0,
            boxplot_bins: vec![],
        },
    ];
    let file_name = area.default_dotplot_svg_file_name(
        &view,
        None,
        0.08,
        2.20,
        DotplotOverlayXAxisMode::QueryAnchorBp,
        None,
    );
    assert!(file_name.contains("x-query_anchor_bp"));
    assert!(file_name.contains("anchor-shared_core_motif"));
}

#[test]
fn dotplot_query_context_prefers_override_sequence() {
    let dna = DNAsequence::from_sequence("ACGTACGT").expect("sequence");
    let mut area = MainAreaDna::new(dna, Some("seq1".to_string()), None);
    assert_eq!(area.current_dotplot_query_seq_id().as_deref(), Some("seq1"));
    assert!(!area.using_dotplot_query_override());
    area.dotplot_query_override_seq_id = "read_query".to_string();
    area.dotplot_query_override_source_label = "RNA-read #7".to_string();
    assert_eq!(
        area.current_dotplot_query_seq_id().as_deref(),
        Some("read_query")
    );
    assert!(area.using_dotplot_query_override());
    assert!(area.current_dotplot_query_label().contains("RNA-read #7"));
}

#[test]
fn dotplot_selection_sync_is_disabled_for_query_override_views() {
    let dna = DNAsequence::from_sequence("ACGTACGT").expect("sequence");
    let mut area = MainAreaDna::new(dna, Some("seq1".to_string()), None);
    let mut view = DotplotView::default();
    view.seq_id = "seq1".to_string();
    assert!(area.dotplot_selection_sync_enabled_for_view(&view));
    area.dotplot_query_override_seq_id = "read_query".to_string();
    view.seq_id = "read_query".to_string();
    assert!(!area.dotplot_selection_sync_enabled_for_view(&view));
}

#[test]
fn dotplot_selection_sync_is_disabled_for_overlay_views() {
    let dna = DNAsequence::from_sequence("ACGTACGT").expect("sequence");
    let area = MainAreaDna::new(dna, Some("ref".to_string()), None);
    let mut view = DotplotView::default();
    view.seq_id = "iso_a".to_string();
    view.series_count = 2;
    view.query_series = vec![
        crate::engine::DotplotQuerySeries {
            series_id: "overlay.series1".to_string(),
            seq_id: "iso_a".to_string(),
            label: "Isoform A".to_string(),
            transcript_feature_id: None,
            query_anchor_0based: None,
            query_anchor_label: None,
            color_rgb: [29, 78, 216],
            mode: DotplotMode::PairForward,
            span_start_0based: 0,
            span_end_0based: 10,
            point_count: 0,
            points: vec![],
            boxplot_bin_count: 0,
            boxplot_bins: vec![],
        },
        crate::engine::DotplotQuerySeries {
            series_id: "overlay.series2".to_string(),
            seq_id: "iso_b".to_string(),
            label: "Isoform B".to_string(),
            transcript_feature_id: None,
            query_anchor_0based: None,
            query_anchor_label: None,
            color_rgb: [220, 38, 38],
            mode: DotplotMode::PairForward,
            span_start_0based: 0,
            span_end_0based: 10,
            point_count: 0,
            points: vec![],
            boxplot_bin_count: 0,
            boxplot_bins: vec![],
        },
    ];
    assert!(!area.dotplot_selection_sync_enabled_for_view(&view));
}

#[test]
fn dotplot_reference_normalization_replaces_stale_genomic_span_for_short_query_reference() {
    let dna = DNAsequence::from_sequence("ACGTACGTACGT").expect("sequence");
    let mut state = ProjectState::default();
    state.sequences.insert("seq1".to_string(), dna.clone());
    state.sequences.insert(
        "read_query".to_string(),
        DNAsequence::from_sequence("ACGTTTAA").expect("read"),
    );
    let engine = Arc::new(RwLock::new(GentleEngine::from_state(state)));
    let mut area = MainAreaDna::new(dna, Some("seq1".to_string()), Some(engine));
    area.dotplot_query_override_seq_id = "read_query".to_string();
    area.dotplot_ui.reference_seq_id = "read_query".to_string();
    area.dotplot_ui.reference_span_start_0based = "0".to_string();
    area.dotplot_ui.reference_span_end_0based = "25768".to_string();

    assert!(area.maybe_normalize_dotplot_reference_from_current_input());
    assert_eq!(area.dotplot_ui.reference_span_start_0based, "0");
    assert_eq!(area.dotplot_ui.reference_span_end_0based, "8");
}

#[test]
fn dotplot_transcript_reference_choices_follow_active_mapping_locus() {
    let dna = DNAsequence::from_sequence("ACGTACGT").expect("sequence");
    let mut area = MainAreaDna::new(dna, Some("seq1".to_string()), None);
    area.rna_read_mapping_window_view = Some(Arc::new(SplicingExpertView {
        seq_id: "seq1".to_string(),
        target_feature_id: 17,
        scope: SplicingScopePreset::AllOverlappingAnyStrand,
        group_label: "TP73".to_string(),
        strand: "+".to_string(),
        region_start_1based: 1,
        region_end_1based: 8,
        transcript_count: 1,
        unique_exon_count: 0,
        instruction: "mapping".to_string(),
        presentation_fingerprint_sha256: String::new(),
        transcripts: vec![SplicingTranscriptLane {
            transcript_feature_id: 4,
            transcript_id: "NM_005427.4".to_string(),
            label: "TP73".to_string(),
            strand: "+".to_string(),
            exons: vec![],
            exon_cds_phases: vec![],
            introns: vec![],
            has_target_feature: true,
        }],
        unique_exons: vec![],
        matrix_rows: vec![],
        boundaries: vec![],
        intron_signals: vec![],
        junctions: vec![],
        events: vec![],
    }));

    let choices = area.dotplot_transcript_reference_choices();
    assert_eq!(choices.len(), 1);
    assert_eq!(choices[0].0, 4);
    assert!(choices[0].1.contains("TP73"));
}

#[test]
fn dotplot_can_derive_annotated_transcript_reference_without_switching_query_window() {
    let dna = transcript_derivation_test_sequence();
    let mut state = ProjectState::default();
    state.sequences.insert("seq1".to_string(), dna.clone());
    let engine = Arc::new(RwLock::new(GentleEngine::from_state(state)));
    let mut area = MainAreaDna::new(dna, Some("seq1".to_string()), Some(engine.clone()));
    area.rna_read_mapping_window_view = Some(Arc::new(SplicingExpertView {
        seq_id: "seq1".to_string(),
        target_feature_id: 0,
        scope: SplicingScopePreset::AllOverlappingAnyStrand,
        group_label: "GENE1".to_string(),
        strand: "+".to_string(),
        region_start_1based: 1,
        region_end_1based: 40,
        transcript_count: 2,
        unique_exon_count: 0,
        instruction: "mapping".to_string(),
        presentation_fingerprint_sha256: String::new(),
        transcripts: vec![
            SplicingTranscriptLane {
                transcript_feature_id: 0,
                transcript_id: "NM_TEST_1".to_string(),
                label: "NM_TEST_1".to_string(),
                strand: "+".to_string(),
                exons: vec![],
                exon_cds_phases: vec![],
                introns: vec![],
                has_target_feature: true,
            },
            SplicingTranscriptLane {
                transcript_feature_id: 1,
                transcript_id: "NM_TEST_2".to_string(),
                label: "NM_TEST_2".to_string(),
                strand: "+".to_string(),
                exons: vec![],
                exon_cds_phases: vec![],
                introns: vec![],
                has_target_feature: false,
            },
        ],
        unique_exons: vec![],
        matrix_rows: vec![],
        boundaries: vec![],
        intron_signals: vec![],
        junctions: vec![],
        events: vec![],
    }));

    area.use_annotated_transcript_as_dotplot_reference(0)
        .expect("derive transcript reference");

    assert_eq!(area.seq_id.as_deref(), Some("seq1"));
    assert_eq!(area.dotplot_ui.mode, DotplotMode::PairForward);
    assert_eq!(
        area.dotplot_ui.reference_seq_id,
        "seq1__mrna__f1__nm_test_1"
    );
    assert_eq!(area.dotplot_ui.reference_span_start_0based, "0");
    let guard = engine.read().expect("engine");
    let derived_len = guard
        .state()
        .sequences
        .get("seq1__mrna__f1__nm_test_1")
        .map(|dna| dna.len())
        .expect("derived transcript sequence");
    assert_eq!(
        area.dotplot_ui.reference_span_end_0based,
        derived_len.to_string()
    );
}

#[test]
fn rna_read_dotplot_svg_default_filename_mentions_parameters() {
    let hit = RnaReadInterpretationHit {
        record_index: 6,
        header_id: "read alpha".to_string(),
        ..RnaReadInterpretationHit::default()
    };
    let file_name = MainAreaDna::default_rna_read_sequence_dotplot_svg_file_name(
        "cdna_report",
        &hit,
        9,
        1,
        1,
        None,
    );
    assert!(file_name.ends_with(".svg"));
    assert!(file_name.contains("r7"));
    assert!(file_name.contains("_w9_s1_mm1_tileauto"));
}

fn test_rna_read_progress_snapshot(reads_processed: usize) -> RnaReadInterpretProgress {
    RnaReadInterpretProgress {
        seq_id: "seq1".to_string(),
        reads_processed,
        reads_total: 10,
        read_bases_processed: reads_processed as u64 * 100,
        mean_read_length_bp: 100.0,
        median_read_length_bp: 100,
        p95_read_length_bp: 120,
        input_bytes_processed: reads_processed as u64 * 128,
        input_bytes_total: 1280,
        seed_passed: reads_processed,
        aligned: 0,
        tested_kmers: reads_processed * 4,
        matched_kmers: reads_processed * 2,
        seed_compute_ms: 0.0,
        align_compute_ms: 0.0,
        io_read_ms: 0.0,
        fasta_parse_ms: 0.0,
        normalize_compute_ms: 0.0,
        inference_compute_ms: 0.0,
        progress_emit_ms: 0.0,
        update_every_reads: 1,
        done: false,
        bins: vec![RnaReadSeedHistogramBin {
            start_1based: 1,
            end_1based: 25,
            confirmed_plus: reads_processed as u64,
            confirmed_minus: reads_processed.saturating_sub(1) as u64,
        }],
        score_density_bins: vec![],
        seed_pass_score_density_bins: vec![],
        top_hits_preview: vec![RnaReadTopHitPreview {
            record_index: 0,
            header_id: "read0".to_string(),
            sequence: "ACGT".to_string(),
            sequence_preview: "ACGT".to_string(),
            ..RnaReadTopHitPreview::default()
        }],
        transition_support_rows: vec![],
        isoform_support_rows: vec![],
        mapped_exon_support_frequencies: vec![],
        mapped_junction_support_frequencies: vec![],
        mapped_isoform_support_rows: vec![],
        reads_with_transition_support: 0,
        transition_confirmations: 0,
        junction_crossing_seed_bits_indexed: 0,
        origin_class_counts: BTreeMap::new(),
    }
}

#[test]
fn rna_seed_histogram_cache_separates_biological_and_pixel_rebuilds() {
    let dna = DNAsequence::from_sequence("ACGTACGTACGTACGTACGTACGTACGT").expect("sequence");
    let mut area = MainAreaDna::new(dna, Some("seq1".to_string()), None);
    area.rna_reads_ui.report_id = "rna_report".to_string();
    area.rna_reads_ui.kmer_len = "3".to_string();
    area.rna_reads_ui.seed_stride_bp = "1".to_string();
    area.rna_seed_highlight_record_index = Some(0);
    area.rna_seed_catalog_preview = vec![
        RnaSeedHashCatalogEntry {
            seed_bits: MainAreaDna::encode_rna_seed_bits(b"ACG").expect("ACG bits"),
            kmer_sequence: "ACG".to_string(),
            transcript_feature_id: 11,
            transcript_id: "TX1".to_string(),
            transcript_label: "TX1".to_string(),
            strand: "+".to_string(),
            template_offset_0based: 0,
            genomic_pos_1based: 3,
        },
        RnaSeedHashCatalogEntry {
            seed_bits: MainAreaDna::encode_rna_seed_bits(b"CGT").expect("CGT bits"),
            kmer_sequence: "CGT".to_string(),
            transcript_feature_id: 11,
            transcript_id: "TX1".to_string(),
            transcript_label: "TX1".to_string(),
            strand: "-".to_string(),
            template_offset_0based: 1,
            genomic_pos_1based: 18,
        },
    ];
    area.rna_seed_template_audit_preview = vec![RnaSeedHashTemplateAuditEntry {
        transcript_feature_id: 11,
        transcript_id: "TX1".to_string(),
        transcript_label: "TX1".to_string(),
        strand: "+".to_string(),
        template_sequence: "ACGT".to_string(),
        template_length_bp: 4,
        template_first_genomic_pos_1based: 1,
        template_last_genomic_pos_1based: 25,
        reverse_complemented_from_genome: false,
    }];
    let mut view = SplicingExpertView {
        seq_id: "seq1".to_string(),
        target_feature_id: 7,
        scope: SplicingScopePreset::AllOverlappingAnyStrand,
        group_label: "GENE1".to_string(),
        strand: "+".to_string(),
        region_start_1based: 1,
        region_end_1based: 25,
        transcript_count: 1,
        unique_exon_count: 2,
        instruction: String::new(),
        presentation_fingerprint_sha256: String::new(),
        transcripts: vec![],
        unique_exons: vec![
            SplicingExonSummary {
                start_1based: 1,
                end_1based: 10,
                support_transcript_count: 1,
                constitutive: true,
            },
            SplicingExonSummary {
                start_1based: 15,
                end_1based: 25,
                support_transcript_count: 1,
                constitutive: true,
            },
        ],
        matrix_rows: vec![],
        boundaries: vec![],
        intron_signals: vec![],
        junctions: vec![],
        events: vec![],
    };
    let progress = test_rna_read_progress_snapshot(1);

    area.refresh_rna_read_seed_histogram_cache(&progress, &view, true, true, false, 400.0);
    assert_eq!(area.rna_read_seed_histogram_cache_misses, 1);
    assert_eq!(area.rna_read_seed_histogram_pixel_cache_misses, 1);
    let cached = area
        .cached_rna_read_seed_histogram
        .as_ref()
        .expect("histogram cache");
    assert_eq!(cached.model.selected_supported_positions, 2);
    assert_eq!(cached.model.plus_unique_positions, 1);
    assert_eq!(cached.model.minus_unique_positions, 1);
    let model_points_ptr = cached.model.points.as_ptr();

    area.refresh_rna_read_seed_histogram_cache(&progress, &view, true, true, false, 400.0);
    assert_eq!(area.rna_read_seed_histogram_cache_hits, 1);
    assert_eq!(area.rna_read_seed_histogram_pixel_cache_hits, 1);
    assert_eq!(
        area.cached_rna_read_seed_histogram
            .as_ref()
            .expect("stable cache")
            .model
            .points
            .as_ptr(),
        model_points_ptr
    );

    area.refresh_rna_read_seed_histogram_cache(&progress, &view, true, true, false, 520.0);
    assert_eq!(area.rna_read_seed_histogram_cache_hits, 2);
    assert_eq!(area.rna_read_seed_histogram_pixel_cache_misses, 2);
    assert_eq!(
        area.cached_rna_read_seed_histogram
            .as_ref()
            .expect("width-only refresh")
            .model
            .points
            .as_ptr(),
        model_points_ptr,
        "width changes must retain the biological presentation model"
    );

    area.rna_seed_highlight_record_index = None;
    area.refresh_rna_read_seed_histogram_cache(&progress, &view, true, true, false, 520.0);
    assert_eq!(area.rna_read_seed_histogram_cache_misses, 2);
    assert_eq!(
        area.cached_rna_read_seed_histogram
            .as_ref()
            .expect("selection refresh")
            .model
            .selected_supported_positions,
        0
    );

    let misses_before_geometry_change = area.rna_read_seed_histogram_cache_misses;
    let previous_exon_end_fraction = area
        .cached_rna_read_seed_histogram
        .as_ref()
        .expect("pre-geometry-change cache")
        .model
        .exon_guides[0]
        .end_fraction;
    view.unique_exons[0].end_1based = 8;
    area.refresh_rna_read_seed_histogram_cache(&progress, &view, true, true, false, 520.0);
    assert_eq!(
        area.rna_read_seed_histogram_cache_misses,
        misses_before_geometry_change + 1,
        "in-place-equivalent view storage with changed exon geometry must invalidate the biological presentation",
    );
    let revised = area
        .cached_rna_read_seed_histogram
        .as_ref()
        .expect("geometry-refreshed cache");
    assert_ne!(
        revised.model.exon_guides[0].end_fraction, previous_exon_end_fraction,
        "refreshed exon guides must reflect the revised geometry",
    );
}

#[test]
fn rna_seed_histogram_key_uses_revision_instead_of_vector_address() {
    let dna = DNAsequence::from_sequence("ACGTACGT").expect("sequence");
    let mut area = MainAreaDna::new(dna, Some("seq1".to_string()), None);
    area.rna_seed_catalog_preview = vec![RnaSeedHashCatalogEntry {
        seed_bits: MainAreaDna::encode_rna_seed_bits(b"ACG").expect("ACG bits"),
        kmer_sequence: "ACG".to_string(),
        transcript_feature_id: 11,
        transcript_id: "TX1".to_string(),
        transcript_label: "TX1".to_string(),
        strand: "+".to_string(),
        template_offset_0based: 0,
        genomic_pos_1based: 3,
    }];
    let progress = test_rna_read_progress_snapshot(1);
    let view = splicing_expert_presentation_test_view();
    let original_address = area.rna_seed_catalog_preview.as_ptr();
    let first =
        area.rna_read_seed_histogram_presentation_key(&progress, &view, true, true, false, 3, 1);

    area.rna_seed_catalog_preview[0].genomic_pos_1based = 5;
    assert_eq!(
        area.rna_seed_catalog_preview.as_ptr(),
        original_address,
        "the regression must retain the vector allocation"
    );
    area.invalidate_rna_read_seed_histogram_cache();
    let second =
        area.rna_read_seed_histogram_presentation_key(&progress, &view, true, true, false, 3, 1);

    assert_ne!(first, second);
    assert_eq!(second.data_revision, first.data_revision + 1);
}

#[test]
fn rna_read_progress_coalescing_keeps_latest_snapshot_and_terminal_message() {
    let (tx, rx) = mpsc::channel::<RnaReadTaskMessage>();
    for reads_processed in 1..=3 {
        tx.send(RnaReadTaskMessage::Progress(
            test_rna_read_progress_snapshot(reads_processed),
        ))
        .expect("send progress");
    }
    tx.send(RnaReadTaskMessage::Done(Err(EngineError {
        code: ErrorCode::InvalidInput,
        message: "terminal mapping error".to_string(),
        cause_chain: vec![],
    })))
    .expect("send terminal message");

    let batch = MainAreaDna::coalesce_rna_read_task_messages(&rx, 16);
    assert_eq!(batch.progress_messages_drained, 3);
    assert_eq!(
        batch
            .latest_progress
            .as_ref()
            .map(|progress| progress.reads_processed),
        Some(3)
    );
    assert!(!batch.hit_message_cap);
    assert_eq!(
        batch
            .done
            .expect("terminal outcome")
            .expect_err("terminal error")
            .message,
        "terminal mapping error"
    );

    let (tx, rx) = mpsc::channel::<RnaReadTaskMessage>();
    for reads_processed in 4..=6 {
        tx.send(RnaReadTaskMessage::Progress(
            test_rna_read_progress_snapshot(reads_processed),
        ))
        .expect("send capped progress");
    }
    tx.send(RnaReadTaskMessage::Done(Err(EngineError {
        code: ErrorCode::InvalidInput,
        message: "cancelled".to_string(),
        cause_chain: vec![],
    })))
    .expect("send cancellation");
    let first = MainAreaDna::coalesce_rna_read_task_messages(&rx, 2);
    assert_eq!(first.progress_messages_drained, 2);
    assert_eq!(
        first
            .latest_progress
            .map(|progress| progress.reads_processed),
        Some(5)
    );
    assert!(first.done.is_none());
    assert!(first.hit_message_cap);

    let second = MainAreaDna::coalesce_rna_read_task_messages(&rx, 2);
    assert_eq!(second.progress_messages_drained, 1);
    assert_eq!(
        second
            .latest_progress
            .map(|progress| progress.reads_processed),
        Some(6)
    );
    assert_eq!(
        second
            .done
            .expect("cancellation terminal")
            .expect_err("cancellation error")
            .message,
        "cancelled"
    );
    assert!(!second.hit_message_cap);
}

#[test]
fn async_task_repaint_delay_scales_with_queue_pressure() {
    assert_eq!(
        MainAreaDna::async_task_repaint_delay(0, false),
        Duration::from_millis(700)
    );
    assert_eq!(
        MainAreaDna::async_task_repaint_delay(3, false),
        Duration::from_millis(120)
    );
    assert_eq!(
        MainAreaDna::async_task_repaint_delay(512, true),
        Duration::from_millis(20)
    );
}

#[test]
fn poll_rna_read_task_keeps_live_progress_out_of_dna_window_status() {
    let dna = DNAsequence::from_sequence("ACGTACGT").expect("sequence");
    let mut area = MainAreaDna::new(dna, Some("seq1".to_string()), None);
    let (tx, rx) = mpsc::channel::<RnaReadTaskMessage>();
    area.show_rna_read_mapping_window = true;
    area.op_status = "keep this status in the DNA window".to_string();
    area.rna_read_progress = Some(RnaReadInterpretProgress {
        seq_id: "seq1".to_string(),
        reads_processed: 8,
        reads_total: 16,
        read_bases_processed: 3200,
        mean_read_length_bp: 400.0,
        median_read_length_bp: 400,
        p95_read_length_bp: 500,
        input_bytes_processed: 1024,
        input_bytes_total: 4096,
        seed_passed: 5,
        aligned: 1,
        tested_kmers: 64,
        matched_kmers: 18,
        seed_compute_ms: 0.0,
        align_compute_ms: 0.0,
        io_read_ms: 0.0,
        fasta_parse_ms: 0.0,
        normalize_compute_ms: 0.0,
        inference_compute_ms: 0.0,
        progress_emit_ms: 0.0,
        update_every_reads: 1000,
        done: false,
        bins: vec![],
        score_density_bins: vec![],
        seed_pass_score_density_bins: vec![],
        top_hits_preview: vec![],
        transition_support_rows: vec![],
        isoform_support_rows: vec![],
        mapped_exon_support_frequencies: vec![],
        mapped_junction_support_frequencies: vec![],
        mapped_isoform_support_rows: vec![],
        reads_with_transition_support: 0,
        transition_confirmations: 0,
        junction_crossing_seed_bits_indexed: 0,
        origin_class_counts: BTreeMap::new(),
    });
    area.rna_read_task = Some(RnaReadTask {
        started: Instant::now(),
        seq_id: "seq1".to_string(),
        seed_feature_id: 0,
        report_id_hint: Some("rna_report".to_string()),
        input_path: "reads.fa.gz".to_string(),
        operation_label: "Nanopore interpretation".to_string(),
        cancel_requested: Arc::new(AtomicBool::new(false)),
        receiver: Arc::new(Mutex::new(rx)),
    });
    tx.send(RnaReadTaskMessage::Progress(
        test_rna_read_progress_snapshot(9),
    ))
    .expect("send progress");

    area.poll_rna_read_task(&egui::Context::default());

    assert_eq!(area.op_status, "keep this status in the DNA window");
    assert_eq!(area.rna_read_task_repaint_delay, Duration::from_millis(120));

    area.poll_rna_read_task(&egui::Context::default());
    assert_eq!(
        area.rna_read_task_repaint_delay,
        Duration::from_millis(700),
        "an open mapping workspace should back off when no new progress arrived"
    );
}

#[test]
fn completed_rna_read_task_routes_final_status_to_mapping_workspace() {
    let dna = DNAsequence::from_sequence("ACGTACGT").expect("sequence");
    let mut state = ProjectState::default();
    state.sequences.insert("seq1".to_string(), dna.clone());
    let engine = Arc::new(RwLock::new(GentleEngine::from_state(state)));
    let mut area = MainAreaDna::new(dna, Some("seq1".to_string()), Some(engine));
    area.show_rna_read_mapping_window = true;
    area.rna_read_mapping_window_view = Some(Arc::new(SplicingExpertView {
        seq_id: "seq1".to_string(),
        target_feature_id: 9,
        scope: SplicingScopePreset::AllOverlappingAnyStrand,
        group_label: "TP73".to_string(),
        strand: "+".to_string(),
        region_start_1based: 1,
        region_end_1based: 8,
        transcript_count: 1,
        unique_exon_count: 0,
        instruction: String::new(),
        presentation_fingerprint_sha256: String::new(),
        transcripts: vec![],
        unique_exons: vec![],
        matrix_rows: vec![],
        boundaries: vec![],
        intron_signals: vec![],
        junctions: vec![],
        events: vec![],
    }));
    area.op_status = "keep this status in the DNA window".to_string();
    let (tx, rx) = mpsc::channel::<RnaReadTaskMessage>();
    area.rna_read_task = Some(RnaReadTask {
        started: Instant::now(),
        seq_id: "seq1".to_string(),
        seed_feature_id: 9,
        report_id_hint: Some("rna_report".to_string()),
        input_path: "reads.fa.gz".to_string(),
        operation_label: "Nanopore interpretation".to_string(),
        cancel_requested: Arc::new(AtomicBool::new(false)),
        receiver: Arc::new(Mutex::new(rx)),
    });
    tx.send(RnaReadTaskMessage::Done(Ok(RnaReadTaskOutcome::Interpret(
        RnaReadInterpretationReport {
            report_id: "rna_report".to_string(),
            seq_id: "seq1".to_string(),
            input_path: "reads.fa.gz".to_string(),
            read_count_total: 1,
            ..RnaReadInterpretationReport::default()
        },
    ))))
    .expect("send outcome");

    area.poll_rna_read_task(&egui::Context::default());

    assert_eq!(area.op_status, "keep this status in the DNA window");
    assert!(
        area.rna_read_mapping_status
            .contains("RNA-read report 'rna_report'")
    );
}

#[test]
fn commit_completed_rna_read_task_outcome_persists_report_on_ui_thread() {
    let dna = DNAsequence::from_sequence("ACGTACGT").expect("sequence");
    let mut state = ProjectState::default();
    state.sequences.insert("seq1".to_string(), dna.clone());
    let engine = Arc::new(RwLock::new(GentleEngine::from_state(state)));
    let mut area = MainAreaDna::new(dna, Some("seq1".to_string()), Some(engine.clone()));
    let report = RnaReadInterpretationReport {
        report_id: "rna_ui_commit".to_string(),
        seq_id: "seq1".to_string(),
        input_path: "reads.fa".to_string(),
        read_count_total: 1,
        ..RnaReadInterpretationReport::default()
    };
    let result = area
        .commit_completed_rna_read_task_outcome(RnaReadTaskOutcome::Interpret(report.clone()))
        .expect("commit outcome");
    assert!(
        result
            .messages
            .iter()
            .any(|msg| msg.contains("rna_ui_commit"))
    );
    let stored = engine
        .read()
        .expect("engine")
        .get_rna_read_report("rna_ui_commit")
        .expect("stored report");
    assert_eq!(stored.report_id, report.report_id);
    assert_eq!(stored.seq_id, "seq1");
}

#[test]
fn defer_feature_tree_until_interaction_sets_runtime_flag() {
    let dna = DNAsequence::from_sequence("ACGT").expect("sequence");
    let mut area = MainAreaDna::new(dna, Some("seq1".to_string()), None);
    assert!(!area.feature_tree_deferred_until_interaction);
    area.defer_feature_tree_until_interaction();
    assert!(area.feature_tree_deferred_until_interaction);
}

#[test]
fn auto_enable_deferred_feature_tree_flips_flag_once() {
    let dna = DNAsequence::from_sequence("ACGT").expect("sequence");
    let mut area = MainAreaDna::new(dna, Some("seq1".to_string()), None);
    area.defer_feature_tree_until_interaction();
    assert!(area.maybe_auto_enable_deferred_feature_tree());
    assert!(!area.feature_tree_deferred_until_interaction);
    assert!(!area.maybe_auto_enable_deferred_feature_tree());
}

#[test]
fn annotation_rich_deferred_feature_tree_requires_explicit_load() {
    assert!(!MainAreaDna::deferred_feature_tree_requires_explicit_load(
        FEATURE_TREE_DEFERRED_AUTO_LOAD_MAX_FEATURES
    ));
    assert!(MainAreaDna::deferred_feature_tree_requires_explicit_load(
        FEATURE_TREE_DEFERRED_AUTO_LOAD_MAX_FEATURES + 1
    ));
}

#[test]
fn replace_loaded_sequence_replaces_active_sequence_content() {
    let dna = DNAsequence::from_sequence("ACGT").expect("sequence");
    let mut area = MainAreaDna::new(dna, Some("seq1".to_string()), None);
    let replacement = DNAsequence::from_sequence("TTTT").expect("replacement sequence");
    area.replace_loaded_sequence(replacement);
    let loaded = area.dna().read().expect("dna lock").get_forward_string();
    assert_eq!(loaded, "TTTT");
}

#[test]
fn support_ratio_percent_handles_zero_total() {
    assert_eq!(MainAreaDna::support_ratio_percent(5, 0), 0.0);
}

#[test]
fn format_support_fraction_formats_percent() {
    assert_eq!(MainAreaDna::format_support_fraction(3, 8), "3/8 (37.5%)");
}

#[test]
fn prepared_genome_choice_dialog_opens_for_verify_when_always_explicit() {
    let (mut area, _td, seq_id, prepared_genome_id) =
        make_area_with_unique_compatible_anchor("always_explicit");
    let opened = area
        .maybe_prompt_prepared_genome_choice(super::PendingGenomeAnchorAction::Verify { seq_id });
    assert!(
        opened,
        "always_explicit should force explicit prepared choice"
    );
    let dialog = area
        .anchor_prepared_choice_dialog
        .as_ref()
        .expect("prepared-choice dialog should exist");
    assert_eq!(dialog.options, vec![prepared_genome_id]);
    assert_eq!(dialog.selected_index, 0);
}

#[test]
fn prepared_genome_choice_dialog_stays_closed_for_verify_when_single_compatible() {
    let (mut area, _td, seq_id, _prepared_genome_id) =
        make_area_with_unique_compatible_anchor("single_compatible");
    let opened = area
        .maybe_prompt_prepared_genome_choice(super::PendingGenomeAnchorAction::Verify { seq_id });
    assert!(
        !opened,
        "single_compatible should auto-resolve unique compatible prepared genome"
    );
    assert!(area.anchor_prepared_choice_dialog.is_none());
}

#[test]
fn parse_primer_locked_positions_accepts_offset_base_entries() {
    let locks = MainAreaDna::parse_primer_locked_positions("0:A,3:R,10:T", "locks")
        .expect("locked positions");
    assert_eq!(locks.len(), 3);
    assert_eq!(locks[0].offset_0based, 0);
    assert_eq!(locks[0].base, "A");
    assert_eq!(locks[1].offset_0based, 3);
    assert_eq!(locks[1].base, "R");
    assert_eq!(locks[2].offset_0based, 10);
    assert_eq!(locks[2].base, "T");
}

#[test]
fn parse_primer_locked_positions_rejects_duplicate_offsets() {
    let err = MainAreaDna::parse_primer_locked_positions("2:A,2:G", "locks")
        .expect_err("duplicate offsets should fail");
    assert!(err.contains("duplicate offset"));
}

#[test]
fn seed_primer_roi_updates_both_primer_and_qpcr_forms() {
    let dna = DNAsequence::from_sequence(&"ACGT".repeat(100)).expect("sequence");
    let mut area = MainAreaDna::new(dna, Some("seq1".to_string()), None);
    assert!(!area.show_engine_ops);
    area.seed_primer_design_roi_0based(25, 150, "test");
    assert_eq!(area.primer_design_ui.roi_start_0based, "25");
    assert_eq!(area.primer_design_ui.roi_end_0based, "150");
    assert_eq!(area.qpcr_design_ui.roi_start_0based, "25");
    assert_eq!(area.qpcr_design_ui.roi_end_0based, "150");
    assert!(!area.show_engine_ops);
}

#[test]
fn queue_current_selection_adds_pcr_region() {
    let dna = DNAsequence::from_sequence(&"ACGT".repeat(100)).expect("sequence");
    let mut area = MainAreaDna::new(dna, Some("seq1".to_string()), None);
    area.dna_display
        .write()
        .expect("display lock")
        .select(Selection::new(15, 75, 400));

    area.queue_current_selection_for_pcr();

    assert_eq!(area.pcr_queued_regions_ui.len(), 1);
    let queued = &area.pcr_queued_regions_ui[0];
    assert_eq!(queued.template, "seq1");
    assert_eq!(queued.source_label, "current sequence selection");
    assert_eq!(queued.start_0based, 15);
    assert_eq!(queued.end_0based_exclusive, 75);
    assert_eq!(area.primer_design_ui.roi_start_0based, "0");
    assert_eq!(area.primer_design_ui.roi_end_0based, "0");
    assert!(!area.show_engine_ops);
}

#[test]
fn set_primer_roi_from_current_selection_updates_forms() {
    let dna = DNAsequence::from_sequence(&"ACGT".repeat(100)).expect("sequence");
    let mut area = MainAreaDna::new(dna, Some("seq1".to_string()), None);
    area.dna_display
        .write()
        .expect("display lock")
        .select(Selection::new(25, 145, 400));

    area.set_primer_design_roi_from_current_selection("test selection")
        .expect("selection should seed ROI");

    assert_eq!(area.primer_design_ui.roi_start_0based, "25");
    assert_eq!(area.primer_design_ui.roi_end_0based, "145");
    assert_eq!(area.qpcr_design_ui.roi_start_0based, "25");
    assert_eq!(area.qpcr_design_ui.roi_end_0based, "145");
}

#[test]
fn seed_primer_design_roi_from_current_selection_updates_forms_without_engine_ops() {
    let dna = DNAsequence::from_sequence(&"ACGT".repeat(100)).expect("sequence");
    let mut area = MainAreaDna::new(dna, Some("seq1".to_string()), None);
    area.dna_display
        .write()
        .expect("display lock")
        .select(Selection::new(25, 145, 400));

    area.seed_primer_design_roi_from_active_region()
        .expect("selection should seed PCR ROI");

    assert_eq!(area.primer_design_ui.roi_start_0based, "25");
    assert_eq!(area.primer_design_ui.roi_end_0based, "145");
    assert_eq!(area.qpcr_design_ui.roi_start_0based, "25");
    assert_eq!(area.qpcr_design_ui.roi_end_0based, "145");
    assert!(!area.show_engine_ops);
    assert!(
        area.op_status
            .contains("Seeded primer/qPCR ROI from current sequence selection")
    );
    assert!(area.op_status.contains("open PCR Designer"));
}

#[test]
fn seed_primer_design_roi_from_painted_roi_interval_updates_forms_without_engine_ops() {
    let dna = DNAsequence::from_sequence(&"ACGT".repeat(100)).expect("sequence");
    let mut area = MainAreaDna::new(dna, Some("seq1".to_string()), None);
    area.apply_pcr_painted_interval_0based(PcrPaintRole::Roi, 41, 92, false);

    area.seed_primer_design_roi_from_active_region()
        .expect("painted ROI should seed PCR ROI");

    assert_eq!(area.primer_design_ui.roi_start_0based, "41");
    assert_eq!(area.primer_design_ui.roi_end_0based, "92");
    assert_eq!(area.qpcr_design_ui.roi_start_0based, "41");
    assert_eq!(area.qpcr_design_ui.roi_end_0based, "92");
    assert!(!area.show_engine_ops);
    assert!(
        area.op_status
            .contains("Seeded primer/qPCR ROI from painted ROI interval")
    );
    assert!(area.op_status.contains("open PCR Designer"));
}

#[test]
fn apply_restriction_cloning_single_site_recommendation_sets_mode_and_clears_saved_handoff() {
    let dna = DNAsequence::from_sequence(&"ACGT".repeat(100)).expect("sequence");
    let mut area = MainAreaDna::new(dna, Some("seq1".to_string()), None);
    area.primer_design_ui
        .restriction_cloning
        .destination_vector_seq_id = "vec1".to_string();
    area.primer_design_ui
        .restriction_cloning
        .selected_saved_report_id = "handoff_old".to_string();
    area.primer_design_ui.restriction_cloning.mode = RestrictionCloningPcrHandoffMode::DirectedPair;
    area.primer_design_ui.restriction_cloning.reverse_enzyme = "HindIII".to_string();

    area.apply_restriction_cloning_single_site_recommendation("EcoRI");

    assert_eq!(
        area.primer_design_ui.restriction_cloning.mode,
        RestrictionCloningPcrHandoffMode::SingleSite
    );
    assert_eq!(
        area.primer_design_ui.restriction_cloning.forward_enzyme,
        "EcoRI"
    );
    assert_eq!(
        area.primer_design_ui.restriction_cloning.reverse_enzyme,
        "EcoRI"
    );
    assert!(
        area.primer_design_ui
            .restriction_cloning
            .selected_saved_report_id
            .is_empty()
    );
    assert!(
        area.op_status
            .contains("single-site recommendation 'EcoRI'")
    );
    assert!(area.op_status.contains("vec1"));
}

#[test]
fn apply_restriction_cloning_directed_pair_recommendation_sets_mode_and_order() {
    let dna = DNAsequence::from_sequence(&"ACGT".repeat(100)).expect("sequence");
    let mut area = MainAreaDna::new(dna, Some("seq1".to_string()), None);
    area.primer_design_ui
        .restriction_cloning
        .destination_vector_seq_id = "vec1".to_string();
    area.primer_design_ui
        .restriction_cloning
        .selected_saved_report_id = "handoff_old".to_string();

    area.apply_restriction_cloning_directed_pair_recommendation(
        "EcoRI",
        "HindIII",
        "mcs_expected_sites",
    );

    assert_eq!(
        area.primer_design_ui.restriction_cloning.mode,
        RestrictionCloningPcrHandoffMode::DirectedPair
    );
    assert_eq!(
        area.primer_design_ui.restriction_cloning.forward_enzyme,
        "EcoRI"
    );
    assert_eq!(
        area.primer_design_ui.restriction_cloning.reverse_enzyme,
        "HindIII"
    );
    assert!(
        area.primer_design_ui
            .restriction_cloning
            .selected_saved_report_id
            .is_empty()
    );
    assert!(area.op_status.contains("EcoRI -> HindIII"));
    assert!(area.op_status.contains("mcs_expected_sites"));
    assert!(area.op_status.contains("vec1"));
}

#[test]
fn seed_simple_pcr_roi_sets_flanking_and_min_amplicon() {
    let dna = DNAsequence::from_sequence(&"ACGT".repeat(100)).expect("sequence");
    let mut area = MainAreaDna::new(dna, Some("seq1".to_string()), None);

    let seeded = area
        .seed_simple_pcr_roi_0based(25, 145, "test selection")
        .expect("seed simple pcr");

    assert_eq!(seeded, (25, 145));
    assert_eq!(area.primer_design_ui.roi_start_0based, "25");
    assert_eq!(area.primer_design_ui.roi_end_0based, "145");
    assert!(area.primer_design_ui.pair_constraints.require_roi_flanking);
    assert_eq!(area.primer_design_ui.min_amplicon_bp, "120");
}

#[test]
fn apply_simple_pcr_flank_windows_uses_roi_and_distance() {
    let dna = DNAsequence::from_sequence(&"ACGT".repeat(100)).expect("sequence");
    let mut area = MainAreaDna::new(dna, Some("seq1".to_string()), None);
    area.primer_design_ui.roi_start_0based = "25".to_string();
    area.primer_design_ui.roi_end_0based = "145".to_string();
    area.simple_pcr_max_primer_distance_bp = "40".to_string();

    area.apply_simple_pcr_flank_windows_from_roi()
        .expect("apply simple pcr windows");

    assert_eq!(area.primer_design_ui.forward.start_0based, "0");
    assert_eq!(area.primer_design_ui.forward.end_0based, "25");
    assert_eq!(area.primer_design_ui.reverse.start_0based, "145");
    assert_eq!(area.primer_design_ui.reverse.end_0based, "185");
    assert!(area.primer_design_ui.pair_constraints.require_roi_flanking);
}

#[test]
fn open_simple_pcr_from_current_selection_seeds_roi_and_windows() {
    let dna = DNAsequence::from_sequence(&"ACGT".repeat(100)).expect("sequence");
    let mut area = MainAreaDna::new(dna, Some("seq1".to_string()), None);
    area.simple_pcr_max_primer_distance_bp = "30".to_string();
    area.dna_display
        .write()
        .expect("display lock")
        .select(Selection::new(25, 145, 400));

    area.open_simple_pcr_designer_from_current_selection();

    assert_eq!(area.primer_design_ui.roi_start_0based, "25");
    assert_eq!(area.primer_design_ui.roi_end_0based, "145");
    assert_eq!(area.primer_design_ui.min_amplicon_bp, "120");
    assert_eq!(area.primer_design_ui.forward.start_0based, "0");
    assert_eq!(area.primer_design_ui.forward.end_0based, "25");
    assert_eq!(area.primer_design_ui.reverse.start_0based, "145");
    assert_eq!(area.primer_design_ui.reverse.end_0based, "175");
    assert!(area.primer_design_ui.pair_constraints.require_roi_flanking);
}

#[test]
fn roi_coordinate_formula_resolves_feature_boundary_and_offset() {
    let mut dna = DNAsequence::from_sequence(&"ACGT".repeat(100)).expect("sequence");
    dna.features_mut().push(Feature {
        kind: "CDS".into(),
        location: Location::simple_range(20, 80),
        qualifiers: vec![("label".into(), Some("CDS_A".to_string()))],
    });
    let area = MainAreaDna::new(dna, Some("seq1".to_string()), None);

    let dna = area.dna.read().expect("dna");
    let start = parse_required_usize_or_formula_text_on_sequence(
        &dna,
        "=CDS.start+10",
        "primer_design.roi_start_0based",
    )
    .expect("formula start");
    let end = parse_required_usize_or_formula_text_on_sequence(
        &dna,
        "=CDS.end-5",
        "primer_design.roi_end_0based",
    )
    .expect("formula end");

    assert_eq!(start, 30);
    assert_eq!(end, 75);
}

#[test]
fn roi_range_formula_in_start_field_resolves_both_coordinates() {
    let mut dna = DNAsequence::from_sequence(&"ACGT".repeat(100)).expect("sequence");
    dna.features_mut().push(Feature {
        kind: "CDS".into(),
        location: Location::simple_range(20, 80),
        qualifiers: vec![("label".into(), Some("CDS_A".to_string()))],
    });
    let area = MainAreaDna::new(dna, Some("seq1".to_string()), None);

    let (start, end) = area
        .resolve_roi_range_inputs_0based("=CDS.start+10 .. CDS.end-5", "0", "primer_design")
        .expect("range formula");

    assert_eq!((start, end), (30, 75));
}

#[test]
fn queue_current_primer_roi_fields_supports_range_formula() {
    let mut dna = DNAsequence::from_sequence(&"ACGT".repeat(100)).expect("sequence");
    dna.features_mut().push(Feature {
        kind: "CDS".into(),
        location: Location::simple_range(20, 80),
        qualifiers: vec![("label".into(), Some("CDS_A".to_string()))],
    });
    let mut area = MainAreaDna::new(dna, Some("seq1".to_string()), None);
    area.primer_design_ui.roi_start_0based = "=CDS.start+10 .. CDS.end-5".to_string();
    area.primer_design_ui.roi_end_0based = "0".to_string();

    area.queue_current_primer_roi_fields_for_pcr();

    assert_eq!(area.pcr_queued_regions_ui.len(), 1);
    let queued = &area.pcr_queued_regions_ui[0];
    assert_eq!(queued.template, "seq1");
    assert_eq!(queued.start_0based, 30);
    assert_eq!(queued.end_0based_exclusive, 75);
    assert_eq!(area.primer_design_ui.roi_start_0based, "30");
    assert_eq!(area.primer_design_ui.roi_end_0based, "75");
}

#[test]
fn selection_formula_applies_current_selection_range() {
    let mut dna = DNAsequence::from_sequence(&"ACGT".repeat(120)).expect("sequence");
    dna.features_mut().push(Feature {
        kind: "CDS".into(),
        location: Location::simple_range(20, 100),
        qualifiers: vec![("label".into(), Some("CDS_A".to_string()))],
    });
    let mut area = MainAreaDna::new(dna, Some("seq1".to_string()), None);
    area.selection_formula_text = "=CDS.start+10 .. CDS.end-5".to_string();

    area.apply_selection_formula();

    assert_eq!(area.current_selection_range_0based(), Some((30, 95)));
}

#[test]
fn selection_formula_inline_controls_apply_button_resolves_formula() {
    let _language = crate::i18n::TestLanguageGuard::new(crate::i18n::UiLanguage::EnGb);
    let mut dna = DNAsequence::from_sequence(&"ACGT".repeat(120)).expect("sequence");
    dna.features_mut().push(Feature {
        kind: "CDS".into(),
        location: Location::simple_range(20, 100),
        qualifiers: vec![("label".into(), Some("CDS_A".to_string()))],
    });
    let mut area = MainAreaDna::new(dna, Some("seq1".to_string()), None);
    area.selection_formula_text = "=CDS.start+10 .. CDS.end-5".to_string();

    let ctx = egui::Context::default();
    let screen_rect = egui::Rect::from_min_size(egui::Pos2::ZERO, egui::vec2(720.0, 180.0));
    let rects = render_selection_formula_control_pass(
        &ctx,
        &mut area,
        egui::RawInput {
            screen_rect: Some(screen_rect),
            ..Default::default()
        },
    );
    assert!(
        rects.iter().any(|(text, _)| text == "Selection formula"),
        "inline control should render its label: {rects:?}"
    );
    let apply_center = rects
        .iter()
        .find_map(|(text, rect)| (text == "Apply Sel").then_some(rect.center()))
        .expect("Apply Sel button text should render");

    render_selection_formula_control_pass(
        &ctx,
        &mut area,
        egui::RawInput {
            screen_rect: Some(screen_rect),
            events: vec![
                egui::Event::PointerMoved(apply_center),
                egui::Event::PointerButton {
                    pos: apply_center,
                    button: egui::PointerButton::Primary,
                    pressed: true,
                    modifiers: egui::Modifiers::default(),
                },
            ],
            ..Default::default()
        },
    );
    render_selection_formula_control_pass(
        &ctx,
        &mut area,
        egui::RawInput {
            screen_rect: Some(screen_rect),
            events: vec![
                egui::Event::PointerMoved(apply_center),
                egui::Event::PointerButton {
                    pos: apply_center,
                    button: egui::PointerButton::Primary,
                    pressed: false,
                    modifiers: egui::Modifiers::default(),
                },
            ],
            ..Default::default()
        },
    );

    assert_eq!(area.current_selection_range_0based(), Some((30, 95)));
    assert!(area.op_status.contains("Selected region from formula"));
}

#[test]
fn selection_formula_inline_controls_enter_key_resolves_typed_formula() {
    let mut dna = DNAsequence::from_sequence(&"ACGT".repeat(120)).expect("sequence");
    dna.features_mut().push(Feature {
        kind: "CDS".into(),
        location: Location::simple_range(20, 100),
        qualifiers: vec![("label".into(), Some("CDS_A".to_string()))],
    });
    let mut area = MainAreaDna::new(dna, Some("seq1".to_string()), None);

    let ctx = egui::Context::default();
    let screen_rect = egui::Rect::from_min_size(egui::Pos2::ZERO, egui::vec2(720.0, 180.0));
    let rects = render_selection_formula_control_pass(
        &ctx,
        &mut area,
        egui::RawInput {
            screen_rect: Some(screen_rect),
            ..Default::default()
        },
    );
    let formula_field_center = rects
        .iter()
        .find_map(|(text, rect)| {
            text.starts_with("=CDS.start+10")
                .then_some(rect.center() + egui::vec2(8.0, 0.0))
        })
        .expect("formula hint text should render inside the text field");

    for pressed in [true, false] {
        render_selection_formula_control_pass(
            &ctx,
            &mut area,
            egui::RawInput {
                screen_rect: Some(screen_rect),
                events: vec![
                    egui::Event::PointerMoved(formula_field_center),
                    egui::Event::PointerButton {
                        pos: formula_field_center,
                        button: egui::PointerButton::Primary,
                        pressed,
                        modifiers: egui::Modifiers::default(),
                    },
                ],
                ..Default::default()
            },
        );
    }

    render_selection_formula_control_pass(
        &ctx,
        &mut area,
        egui::RawInput {
            screen_rect: Some(screen_rect),
            events: vec![egui::Event::Text("=CDS.start+10 .. CDS.end-5".to_string())],
            ..Default::default()
        },
    );
    assert_eq!(area.selection_formula_text, "=CDS.start+10 .. CDS.end-5");

    render_selection_formula_control_pass(
        &ctx,
        &mut area,
        egui::RawInput {
            screen_rect: Some(screen_rect),
            events: vec![egui::Event::Key {
                key: egui::Key::Enter,
                physical_key: Some(egui::Key::Enter),
                pressed: true,
                repeat: false,
                modifiers: egui::Modifiers::default(),
            }],
            ..Default::default()
        },
    );

    assert_eq!(area.current_selection_range_0based(), Some((30, 95)));
    assert!(area.op_status.contains("Selected region from formula"));
}

#[test]
fn selection_formula_inline_controls_enter_key_preserves_selection_on_invalid_formula() {
    let mut dna = DNAsequence::from_sequence(&"ACGT".repeat(120)).expect("sequence");
    dna.features_mut().push(Feature {
        kind: "CDS".into(),
        location: Location::simple_range(20, 100),
        qualifiers: vec![("label".into(), Some("CDS_A".to_string()))],
    });
    let mut area = MainAreaDna::new(dna, Some("seq1".to_string()), None);
    area.set_selection_range_0based(5, 15)
        .expect("initial selection");

    let ctx = egui::Context::default();
    let screen_rect = egui::Rect::from_min_size(egui::Pos2::ZERO, egui::vec2(720.0, 180.0));
    let rects = render_selection_formula_control_pass(
        &ctx,
        &mut area,
        egui::RawInput {
            screen_rect: Some(screen_rect),
            ..Default::default()
        },
    );
    let formula_field_center = rects
        .iter()
        .find_map(|(text, rect)| {
            text.starts_with("=CDS.start+10")
                .then_some(rect.center() + egui::vec2(8.0, 0.0))
        })
        .expect("formula hint text should render inside the text field");

    for pressed in [true, false] {
        render_selection_formula_control_pass(
            &ctx,
            &mut area,
            egui::RawInput {
                screen_rect: Some(screen_rect),
                events: vec![
                    egui::Event::PointerMoved(formula_field_center),
                    egui::Event::PointerButton {
                        pos: formula_field_center,
                        button: egui::PointerButton::Primary,
                        pressed,
                        modifiers: egui::Modifiers::default(),
                    },
                ],
                ..Default::default()
            },
        );
    }

    render_selection_formula_control_pass(
        &ctx,
        &mut area,
        egui::RawInput {
            screen_rect: Some(screen_rect),
            events: vec![egui::Event::Text("=CDS.sideways .. CDS.end".to_string())],
            ..Default::default()
        },
    );
    assert_eq!(area.selection_formula_text, "=CDS.sideways .. CDS.end");

    render_selection_formula_control_pass(
        &ctx,
        &mut area,
        egui::RawInput {
            screen_rect: Some(screen_rect),
            events: vec![egui::Event::Key {
                key: egui::Key::Enter,
                physical_key: Some(egui::Key::Enter),
                pressed: true,
                repeat: false,
                modifiers: egui::Modifiers::default(),
            }],
            ..Default::default()
        },
    );

    assert_eq!(area.current_selection_range_0based(), Some((5, 15)));
    assert!(area.op_status.contains("unknown boundary 'sideways'"));
}

#[test]
fn selection_formula_supports_label_filter_and_occurrence() {
    let mut dna = DNAsequence::from_sequence(&"ACGT".repeat(200)).expect("sequence");
    dna.features_mut().push(Feature {
        kind: "gene".into(),
        location: Location::simple_range(10, 40),
        qualifiers: vec![("label".into(), Some("TP73".to_string()))],
    });
    dna.features_mut().push(Feature {
        kind: "gene".into(),
        location: Location::simple_range(80, 140),
        qualifiers: vec![("label".into(), Some("TP73".to_string()))],
    });
    let area = MainAreaDna::new(dna, Some("seq1".to_string()), None);

    let dna = area.dna.read().expect("dna");
    let start = parse_required_usize_or_formula_text_on_sequence(
        &dna,
        "=gene[label=TP73].start",
        "primer_design.roi_start_0based",
    )
    .expect("label formula");
    let second_end = parse_required_usize_or_formula_text_on_sequence(
        &dna,
        "=gene[2].end",
        "primer_design.roi_end_0based",
    )
    .expect("occurrence formula");

    assert_eq!(start, 10);
    assert_eq!(second_end, 140);
}

#[test]
fn painted_role_interval_updates_selected_role_only() {
    let dna = DNAsequence::from_sequence(&"ACGT".repeat(100)).expect("sequence");
    let mut area = MainAreaDna::new(dna, Some("seq1".to_string()), None);

    area.apply_pcr_painted_interval_0based(PcrPaintRole::Roi, 20, 90, false);
    area.apply_pcr_painted_interval_0based(PcrPaintRole::UpstreamPrimerWindow, 5, 30, false);
    area.apply_pcr_painted_interval_0based(PcrPaintRole::DownstreamPrimerWindow, 90, 130, false);

    assert_eq!(area.pcr_paint_intervals.roi, Some((20, 90)));
    assert_eq!(area.pcr_paint_intervals.upstream_window, Some((5, 30)));
    assert_eq!(area.pcr_paint_intervals.downstream_window, Some((90, 130)));
}

#[test]
fn shift_drag_roi_behavior_queues_region_immediately() {
    let dna = DNAsequence::from_sequence(&"ACGT".repeat(100)).expect("sequence");
    let mut area = MainAreaDna::new(dna, Some("seq1".to_string()), None);
    area.pcr_paint_role = PcrPaintRole::Roi;

    area.finalize_pcr_map_drag_paint(PcrPaintRole::Roi, 25, 80, true);

    assert_eq!(area.pcr_queued_regions_ui.len(), 1);
    let queued = &area.pcr_queued_regions_ui[0];
    assert_eq!(queued.template, "seq1");
    assert_eq!(queued.start_0based, 25);
    assert_eq!(queued.end_0based_exclusive, 81);
    assert_eq!(queued.source_label, "painted ROI (shift+drag)");
}

#[test]
fn painted_interval_editor_applies_typed_coordinates() {
    let dna = DNAsequence::from_sequence(&"ACGT".repeat(100)).expect("sequence");
    let mut area = MainAreaDna::new(dna, Some("seq1".to_string()), None);
    area.apply_pcr_painted_interval_0based(PcrPaintRole::Roi, 20, 90, false);
    area.pcr_paint_last_drag_start_text = "31".to_string();
    area.pcr_paint_last_drag_end_text = "101".to_string();

    area.apply_pcr_post_drag_interval_editor_fields(PcrPaintRole::Roi);

    assert_eq!(area.pcr_paint_intervals.roi, Some((31, 101)));
    assert_eq!(
        area.pcr_paint_last_drag_interval,
        Some((PcrPaintRole::Roi, 31, 101))
    );
}

#[test]
fn painted_pair_geometry_requires_all_three_regions() {
    let dna = DNAsequence::from_sequence(&"ACGT".repeat(100)).expect("sequence");
    let mut area = MainAreaDna::new(dna, Some("seq1".to_string()), None);
    area.apply_pcr_painted_interval_0based(PcrPaintRole::Roi, 20, 90, false);
    area.apply_pcr_painted_interval_0based(PcrPaintRole::UpstreamPrimerWindow, 5, 30, false);
    assert!(area.painted_pair_geometry_bp().is_none());
    area.apply_pcr_painted_interval_0based(PcrPaintRole::DownstreamPrimerWindow, 90, 120, false);
    assert_eq!(area.painted_pair_geometry_bp(), Some((70, 25, 30)));
}

#[derive(Default)]
struct DesignerFrame {
    labels: Vec<(String, egui::Rect)>,
    // Display bounds and the part of the cartoon texture actually painted.
    panel: Option<(egui::Rect, egui::Rect)>,
}

impl DesignerFrame {
    fn label(&self, name: &str) -> egui::Rect {
        self.labels
            .iter()
            .find(|(text, _)| text == name)
            .unwrap_or_else(|| panic!("missing PCR Designer control: {name}"))
            .1
    }

    fn render(
        area: &mut MainAreaDna,
        ctx: &egui::Context,
        size: egui::Vec2,
        events: Vec<egui::Event>,
    ) -> Self {
        let output = ctx.run_ui(
            egui::RawInput {
                screen_rect: Some(egui::Rect::from_min_size(egui::Pos2::ZERO, size)),
                events,
                ..Default::default()
            },
            |ui| area.render_pcr_designer_specialist(ui, ctx),
        );
        let mut frame = Self::default();
        for clipped in &output.shapes {
            collect_rendered_text_rects_from_shape(&clipped.shape, &mut frame.labels);
            if let egui::epaint::Shape::Rect(rect) = &clipped.shape
                && let Some(brush) = &rect.brush
                && brush.uv.width() < 1.0
            {
                frame.panel = Some((rect.rect, brush.uv));
            }
        }
        output.drop_without_applying_deltas();
        frame
    }

    fn click(
        &self,
        area: &mut MainAreaDna,
        ctx: &egui::Context,
        size: egui::Vec2,
        name: &str,
    ) -> Self {
        let pos = self.label(name).center();
        let button = |pressed| egui::Event::PointerButton {
            pos,
            button: egui::PointerButton::Primary,
            pressed,
            modifiers: Default::default(),
        };
        Self::render(area, ctx, size, vec![egui::Event::PointerMoved(pos), button(true)]);
        Self::render(area, ctx, size, vec![button(false)]);
        Self::render(area, ctx, size, vec![])
    }
}

#[test]
fn pcr_designer_reflows_without_losing_map_cartoon_or_form() {
    let mut area = make_primer_batch_area();
    let ctx = egui::Context::default();
    let wide = egui::vec2(1120.0, 600.0);
    DesignerFrame::render(&mut area, &ctx, wide, vec![]);
    let frame = DesignerFrame::render(&mut area, &ctx, wide, vec![]);
    let paint = frame.label("PCR paint role:");
    assert!((frame.label("Pair PCR").center().y - frame.label("Cartoon").center().y).abs() < 4.0);
    assert!((paint.center().y - frame.label("Downstream").center().y).abs() < 4.0);
    assert!(frame.label("Design primer pairs").left() > paint.right());
    assert!(!frame.labels.iter().any(|(s, _)| s.contains("No preview payload")));

    let small = egui::vec2(420.0, 500.0);
    let frame = DesignerFrame::render(&mut area, &ctx, small, vec![]);
    let frame = frame.click(&mut area, &ctx, small, "Design & results");
    assert!(frame.label("Design primer pairs").bottom() < small.y);
    area.primer_design_ui
        .restriction_cloning
        .selected_saved_report_id = "partial".into();
    let frame = DesignerFrame::render(&mut area, &ctx, small, vec![]);
    assert!(frame.label("Design primer pairs").bottom() < small.y);
    area.primer_design_ui
        .restriction_cloning
        .selected_saved_report_id
        .clear();
    let frame = frame.click(&mut area, &ctx, small, "Cartoon");
    assert!(frame.labels.iter().any(|(s, _)| s.contains("Example lengths")));
    let (rect, uv) = frame.panel.expect("one visible PCR panel");
    assert!(rect.width() > 250.0 && rect.height() > 240.0);
    assert!(rect.right() <= small.x && rect.bottom() <= small.y);
    assert!(uv.width() < 0.4, "do not shrink the entire strip");
    let frame = frame.click(&mut area, &ctx, small, "Map");
    assert!(frame.label("PCR paint role:").bottom() < small.y);
    area.apply_pcr_painted_interval_0based(PcrPaintRole::Roi, 20, 90, false);
    area.apply_pcr_painted_interval_0based(PcrPaintRole::UpstreamPrimerWindow, 0, 20, false);
    area.apply_pcr_painted_interval_0based(PcrPaintRole::DownstreamPrimerWindow, 90, 120, false);
    let frame = frame.click(&mut area, &ctx, small, "Cartoon");
    assert!(frame.labels.iter().any(|(s, _)| s.contains("painted window")));
    assert!(frame.panel.is_some());
    let frame = frame.click(&mut area, &ctx, small, "qPCR");
    let frame = frame.click(&mut area, &ctx, small, "Cartoon");
    assert!(frame.labels.iter().any(|(s, _)| s.contains("Example lengths")));
    assert!(frame.panel.is_some());
}

#[test]
fn queue_current_primer_roi_fields_adds_region_spec() {
    let dna = DNAsequence::from_sequence(&"ACGT".repeat(100)).expect("sequence");
    let mut area = MainAreaDna::new(dna, Some("seq1".to_string()), None);
    area.primer_design_ui.roi_start_0based = "25".to_string();
    area.primer_design_ui.roi_end_0based = "125".to_string();

    area.queue_current_primer_roi_fields_for_pcr();

    assert_eq!(area.pcr_queued_regions_ui.len(), 1);
    let queued = &area.pcr_queued_regions_ui[0];
    assert_eq!(queued.template, "seq1");
    assert_eq!(queued.source_label, "primer ROI form");
    assert_eq!(queued.start_0based, 25);
    assert_eq!(queued.end_0based_exclusive, 125);
    assert!(area.op_status.contains("queue stores region specs"));
}

#[test]
fn build_design_primer_pairs_operation_rejects_min_amplicon_larger_than_roi() {
    let dna = DNAsequence::from_sequence(&"ACGT".repeat(100)).expect("sequence");
    let mut area = MainAreaDna::new(dna, Some("seq1".to_string()), None);
    area.primer_design_ui.roi_start_0based = "25".to_string();
    area.primer_design_ui.roi_end_0based = "75".to_string();
    area.primer_design_ui.min_amplicon_bp = "60".to_string();
    area.primer_design_ui.max_amplicon_bp = "120".to_string();

    let err = area
        .build_design_primer_pairs_operation("seq1")
        .expect_err("min amplicon larger than ROI should be rejected");

    assert!(err.contains("must be <= ROI length (50)"));
}

#[test]
fn prepare_primer_pair_design_batch_inputs_rejects_min_amplicon_larger_than_queued_roi() {
    let dna = DNAsequence::from_sequence(&"ACGT".repeat(100)).expect("sequence");
    let mut area = MainAreaDna::new(dna, Some("seq1".to_string()), None);
    area.pcr_queued_regions_ui = vec![super::PcrQueuedRegionUiState {
        template: "seq1".to_string(),
        source_label: "short_roi".to_string(),
        start_0based: 30,
        end_0based_exclusive: 70,
    }];
    area.primer_design_ui.min_amplicon_bp = "50".to_string();
    area.primer_design_ui.max_amplicon_bp = "120".to_string();

    let err = area
        .prepare_primer_pair_design_batch_inputs()
        .expect_err("queued ROI shorter than min amplicon should fail");

    assert!(err.contains("Queued PCR region #01 'short_roi' is 40 bp long"));
    assert!(err.contains("must be <= ROI length"));
}

#[test]
fn queue_selected_features_adds_multiple_regions() {
    let mut dna = DNAsequence::from_sequence(&"A".repeat(500)).expect("sequence");
    dna.features_mut().push(Feature {
        kind: "gene".into(),
        location: Location::simple_range(25, 120),
        qualifiers: vec![("label".into(), Some("f1".to_string()))],
    });
    dna.features_mut().push(Feature {
        kind: "gene".into(),
        location: Location::simple_range(180, 260),
        qualifiers: vec![("label".into(), Some("f2".to_string()))],
    });
    let mut area = MainAreaDna::new(dna, Some("seq1".to_string()), None);
    area.focus_feature(0);
    area.toggle_feature_multi_select(1);

    area.queue_selected_features_for_pcr();

    assert_eq!(area.pcr_queued_regions_ui.len(), 2);
    assert_eq!(area.pcr_queued_regions_ui[0].template, "seq1");
    assert_eq!(
        area.pcr_queued_regions_ui[0].source_label,
        "feature n-0".to_string()
    );
    assert_eq!(area.pcr_queued_regions_ui[0].start_0based, 25);
    assert_eq!(area.pcr_queued_regions_ui[0].end_0based_exclusive, 120);
    assert_eq!(
        area.pcr_queued_regions_ui[1].source_label,
        "feature n-1".to_string()
    );
    assert_eq!(area.pcr_queued_regions_ui[1].start_0based, 180);
    assert_eq!(area.pcr_queued_regions_ui[1].end_0based_exclusive, 260);
    assert_eq!(area.primer_design_ui.roi_start_0based, "0");
    assert_eq!(area.primer_design_ui.roi_end_0based, "0");
}

#[test]
fn apply_linear_viewport_from_input_fields_sets_requested_range() {
    let dna = DNAsequence::from_sequence(&"ACGT".repeat(100)).expect("sequence");
    let mut area = MainAreaDna::new(dna, Some("seq1".to_string()), None);
    area.linear_view_start_1based_input = "51".to_string();
    area.linear_view_end_1based_input = "150".to_string();

    area.apply_linear_viewport_from_input_fields();

    let (start, span, seq_len) = area.current_linear_viewport();
    assert_eq!(seq_len, 400);
    assert_eq!(start, 50);
    assert_eq!(span, 100);
    assert!(area.op_status.contains("Set linear map view to 51..150"));
}

#[test]
fn select_current_visible_span_promotes_viewport_to_selection() {
    let dna = DNAsequence::from_sequence(&"ACGT".repeat(100)).expect("sequence");
    let mut area = MainAreaDna::new(dna, Some("seq1".to_string()), None);
    area.set_linear_viewport(40, 75);

    area.select_current_visible_span();

    assert_eq!(area.current_selection_range_0based(), Some((40, 115)));
    assert!(area.op_status.contains("Selected visible span: 40..115"));
}

#[test]
fn inspect_sequence_span_selects_and_centers_linear_view() {
    let dna = DNAsequence::from_sequence(&"ACGT".repeat(100)).expect("sequence");
    let mut area = MainAreaDna::new(dna, Some("seq1".to_string()), None);
    area.set_linear_viewport(0, 100);

    area.inspect_sequence_span_0based(220, 240, "demo site")
        .expect("inspect span");

    assert_eq!(area.current_selection_range_0based(), Some((220, 240)));
    let (start, span, seq_len) = area.current_linear_viewport();
    assert_eq!(seq_len, 400);
    assert_eq!(span, 100);
    assert_eq!(start, 180);
    assert!(area.op_status.contains("Focused demo site: 220..240"));
}

#[test]
fn inspect_sequence_span_supports_wrapped_circular_selection() {
    let mut dna = DNAsequence::from_sequence(&"ACGT".repeat(25)).expect("sequence");
    dna.set_circular(true);
    let mut area = MainAreaDna::new(dna, Some("seq1".to_string()), None);

    area.inspect_sequence_span_0based(90, 10, "wrapped site")
        .expect("inspect wrapped span");

    let selection = area
        .dna_display
        .read()
        .expect("display lock")
        .selection()
        .expect("selection");
    assert_eq!(selection.from(), 90);
    assert_eq!(selection.to(), 10);
    assert!(area.op_status.contains("wrapped span 90..10"));
}

#[test]
fn linear_drag_selection_updates_selection_formula_text() {
    let dna = DNAsequence::from_sequence(&"ACGT".repeat(100)).expect("sequence");
    let mut area = MainAreaDna::new(dna, Some("seq1".to_string()), None);

    area.update_linear_drag_selection(40, 74);

    assert_eq!(area.current_selection_range_0based(), Some((40, 75)));
    assert_eq!(area.selection_formula_text, "=40 .. 75");
}

#[test]
fn linear_selection_resize_edge_detection_tracks_visible_edges() {
    let dna = DNAsequence::from_sequence(&"ACGT".repeat(100)).expect("sequence");
    let area = MainAreaDna::new(dna, Some("seq1".to_string()), None);
    area.set_linear_viewport(0, 100);
    area.dna_display
        .write()
        .expect("display lock")
        .select(Selection::new(20, 60, 400));
    let rect = egui::Rect::from_min_size(egui::pos2(0.0, 0.0), egui::vec2(1000.0, 60.0));

    assert_eq!(
        area.linear_selection_resize_edge_at_pos(rect, egui::pos2(202.0, 20.0)),
        Some(super::LinearSelectionResizeEdge::Start)
    );
    assert_eq!(
        area.linear_selection_resize_edge_at_pos(rect, egui::pos2(598.0, 20.0)),
        Some(super::LinearSelectionResizeEdge::End)
    );
    assert_eq!(
        area.linear_selection_resize_edge_at_pos(rect, egui::pos2(400.0, 20.0)),
        None
    );
}

#[test]
fn linear_selection_resize_drag_updates_selection_formula_text() {
    let dna = DNAsequence::from_sequence(&"ACGT".repeat(100)).expect("sequence");
    let mut area = MainAreaDna::new(dna, Some("seq1".to_string()), None);
    area.dna_display
        .write()
        .expect("display lock")
        .select(Selection::new(40, 80, 400));

    area.apply_linear_selection_resize_drag_bp(
        super::LinearSelectionResizeDrag {
            edge: super::LinearSelectionResizeEdge::Start,
            fixed_start: 40,
            fixed_end_exclusive: 80,
        },
        55,
    );
    assert_eq!(area.current_selection_range_0based(), Some((55, 80)));
    assert_eq!(area.selection_formula_text, "=55 .. 80");

    area.dna_display
        .write()
        .expect("display lock")
        .select(Selection::new(40, 80, 400));
    area.apply_linear_selection_resize_drag_bp(
        super::LinearSelectionResizeDrag {
            edge: super::LinearSelectionResizeEdge::End,
            fixed_start: 40,
            fixed_end_exclusive: 80,
        },
        89,
    );
    assert_eq!(area.current_selection_range_0based(), Some((40, 90)));
    assert_eq!(area.selection_formula_text, "=40 .. 90");
}

#[test]
fn primer_design_async_worker_completes_and_applies_operation() {
    let mut area = make_primer_batch_area();
    let op = Operation::SetParameter {
        name: "max_fragments_per_container".to_string(),
        value: json!(12345),
    };
    area.start_primer_design_operation(op, "Primer-pair design");
    assert!(area.primer_design_task.is_some());

    let ctx = eframe::egui::Context::default();
    for _ in 0..300 {
        area.poll_primer_design_task(&ctx);
        if area.primer_design_task.is_none() {
            break;
        }
        std::thread::sleep(Duration::from_millis(2));
    }
    assert!(
        area.primer_design_task.is_none(),
        "primer task should finish"
    );
    let engine = area.engine.as_ref().expect("engine");
    let max_fragments = engine
        .read()
        .expect("engine lock")
        .state()
        .parameters
        .max_fragments_per_container;
    assert_eq!(max_fragments, 12345);
}

#[test]
fn pcr_designer_specialist_polls_and_applies_completed_worker() {
    let mut area = make_primer_batch_area();
    let op = Operation::SetParameter {
        name: "max_fragments_per_container".to_string(),
        value: json!(23456),
    };
    area.start_primer_design_operation(op, "Primer-pair design");
    assert!(area.primer_design_task.is_some());

    // Let the worker finish without polling through the parent DNA viewport.
    for _ in 0..300 {
        if area
            .engine
            .as_ref()
            .expect("engine")
            .read()
            .expect("engine lock")
            .state()
            .parameters
            .max_fragments_per_container
            == 23456
        {
            break;
        }
        std::thread::sleep(Duration::from_millis(2));
    }

    let ctx = egui::Context::default();
    for _ in 0..300 {
        ctx.begin_pass(egui::RawInput::default());
        egui::Area::new(egui::Id::unique("pcr_designer_worker_poll")).show(
            &ctx,
            |ui| {
                ui.set_width(1000.0);
                area.render_pcr_designer_specialist(ui, &ctx);
            },
        );
        crate::egui_compat::discard_test_pass_output(&ctx);
        if area.primer_design_task.is_none() {
            break;
        }
        std::thread::sleep(Duration::from_millis(2));
    }

    assert!(
        area.primer_design_task.is_none(),
        "specialist viewport should publish the completed worker"
    );
    assert_eq!(
        area.engine
            .as_ref()
            .expect("engine")
            .read()
            .expect("engine lock")
            .state()
            .parameters
            .max_fragments_per_container,
        23456
    );
}

#[test]
fn protocol_cartoon_preview_svg_render_resolves_bound_oe_geometry() {
    let preview = ProtocolCartoonPreviewTelemetry {
        protocol: "pcr.oe.substitution".to_string(),
        flank_bp: 80,
        overlap_bp: 11,
        insert_bp: 72,
        bindings: pcr_oe_substitution_geometry_bindings(80, 11, 72),
    };
    let svg = MainAreaDna::render_protocol_cartoon_preview_svg(&preview)
        .expect("render protocol cartoon preview svg");
    assert!(svg.starts_with("<svg"));
    assert!(!svg.contains("Invalid protocol cartoon"));
}

#[test]
fn handle_operation_success_captures_protocol_cartoon_preview_payload() {
    let mut area = make_primer_batch_area();
    let preview = ProtocolCartoonPreviewTelemetry {
        protocol: "pcr.oe.substitution".to_string(),
        flank_bp: 64,
        overlap_bp: 29,
        insert_bp: 6,
        bindings: pcr_oe_substitution_geometry_bindings(64, 29, 6),
    };
    let interpretation = ProbeRegionEvidenceInterpretationReport {
        schema: "gentle.probe_region_evidence_interpretation.v2".to_string(),
        seq_id: "array_slice".to_string(),
        gene_label: Some("PATZ1".to_string()),
        level: "pm_probe".to_string(),
        coordinate_frame: "sequence_local_1based".to_string(),
        array_feature_count: 1,
        transcript_count: 2,
        ..Default::default()
    };
    area.handle_operation_success(
        super::OpResult {
            site_directed_mutagenesis: None,
            guide_off_target_report: None,
            rna_primer_panel: None,
            rt_primer_assessment: None,
            cdna_allele_comparison: None,
            coding_transcript_models: None,
            cdna_allele_interpretation: None,
            rt_primer_comparison: None,
            rt_primer_redesign: None,
            rna_primer_trace: None,
            primer_payload_queries: None,
            primer_payload_alignments: None,
            primer_payload_inspection: None,
            primer_payload_junctions: None,
            observed_transcript_structures: None,
            observed_sam_structures: None,
            rna_read_ends: None,
            observed_sam_inspection: None,
            observed_transcript_structures_inspection: None,
            observed_transcript_annotation: None,
            observed_splice_junctions: None,
            observed_splice_junction_inspection: None,
            rna_primer_trace_inspection: None,
            genome_edit_intent: None,
            tube_profiles: None,
            rack_equipment: None,
            rack_equipment_validation: None,
            rna_read_panel: None,
            rna_read_panel_screen: None,
            rna_read_panel_inspection: None,
            rna_read_panel_summary: None,
            rna_read_panel_verification: None,
            dna_sequence_design: None,
            negative_design_preview: None,
            synonymous_restriction: None,
            ncbi_taxonomy: None,
            codon_optimization_preparation: None,
            codon_usage_assessment: None,
            genomic_codon_profile: None,
            bench_calculation: None,
            restriction_digest_gel: None,
            product_primer_pair: None,
            sequence_map_comparison: None,
            dna_sequence_design_receipt: None,
            primer_group_target_design: None,
            cryptic_splicing_screen: None,
            flex_preview: None,
            dotplot_preview: None,
            promoter_references: None,
            tata_box_screen: None,
            transcription_termination_screen: None,
            cryptic_splicing_evidence_overlay: None,
            cryptic_splicing_protein_projection: None,
            gene_locus_evidence_preparation: None,
            experimental_assay_handoff: None,
            regulatory_partner_screen: None,
            genomic_region_operation: None,
            op_id: "op-preview".to_string(),
            created_seq_ids: vec![],
            changed_seq_ids: vec![],
            warnings: vec![],
            messages: vec!["preview attached".to_string()],
            protocol_cartoon_preview: Some(preview.clone()),
            genome_annotation_projection: None,
            sequence_alignment: None,
            protein_derivation_report: None,
            reverse_translation_report: None,
            protease_digest_report: None,
            protein_residue_genomic_coordinates: None,
            exon_skip_selection_plan: None,
            exon_skip_materialization: None,
            cdna_assay_test_report: None,
            cdna_assay_product_materialization: None,
            primerbank_search_report: None,
            transcript_qpcr_panel: None,
            transcript_assay_panel: None,
            transcript_assay_fallback_execution: None,
            transcript_assay_cdna_similarity_map: None,
            transcript_assay_specificity_redesign: None,
            gene_isoform_assay_study_plan: None,
            gene_transcript_assay_routine: None,
            primer_specificity_handoff: None,
            primer_specificity_multi_handoff: None,
            primer_specificity_multi_summary: None,
            primer_specificity_multi_summaries: vec![],
            transcript_assay_specificity_matrix: None,
            transcript_assay_panel_multi_handoff: None,
            transcript_assay_panel_multi_summary: None,
            transcript_assay_panel_multi_summaries: vec![],
            primer_specificity_report: None,
            external_primer_pair_import_report: None,
            terminal_exon_rt_primer_pool: None,
            transcript_capture_pool: None,
            primer_variant_screen: None,
            construct_reasoning_graph: None,
            molecular_operation_product_graph: None,
            molecular_navigation_map: None,
            sequencing_confirmation_report: None,
            sequencing_primer_overlay_report: None,
            sequencing_trace_import_report: None,
            sequencing_trace_record: None,
            sequencing_trace_summaries: None,
            cutrun_dataset_list: None,
            cutrun_dataset_status: None,
            cutrun_dataset_projection: None,
            cutrun_read_report: None,
            cutrun_read_report_summaries: None,
            cutrun_read_coverage_export: None,
            cutrun_regulatory_support: None,
            gene_set_resolution: None,
            gene_set_background: None,
            gene_set_groups: None,
            gene_set_heatmap: None,
            gene_heatmap: None,
            gene_expression_map: None,
            probe_transcript_matrix: None,
            probe_junctions: None,
            gene_set_promoter_cohort: None,
            collection_operation: None,
            collection_restriction_site_scan: None,
            collection_construct_reasoning_inspection: None,
            collection_tfbs_hit_scan: None,
            collection_digest: None,
            collection_pool_export: None,
            gene_set_pool_creation: None,
            gene_set_cutrun_regulatory_support: None,
            ortholog_promoter_cohort: None,
            ortholog_promoter_comparison: None,
            read_acquisition_report: None,
            microarray_projection: None,
            probe_region_evidence_interpretation: Some(interpretation.clone()),
            genome_coordinate_projection: None,
            rna_read_gene_support_summary: None,
            rna_read_gene_support_audit: None,
            rna_read_target_quality_export: None,
            rna_read_batch_map_report: None,
            rna_read_isoform_preflight: None,
            rna_read_dexseq_verification: None,
            tfbs_region_summary: None,
            tfbs_score_tracks: None,
            tfbs_track_similarity: None,
            multi_gene_promoter_tfbs: None,
            promoter_cohort_comparison: None,
            repeat_annotation_query: None,
            sequence_repeat_overlaps: None,
            repeat_feature_materialization: None,
            encode_ccre_overlaps: None,
            encode_ccre_materialization: None,
            ensembl_regulation_overlaps: None,
            ensembl_regulation_materialization: None,
            repeat_environment_cohort: None,
            window_cohort_tfbs: None,
            tfbs_hit_scan: None,
            genomic_motif_evidence: None,
            promoter_cofactors: None,
            restriction_site_scan: None,
            jaspar_remote_metadata_snapshot: None,
            jaspar_catalog_report: None,
            tf_query_resolution_report: None,
            jaspar_entry_expert_view: None,
            jaspar_registry_benchmark: None,
            jaspar_entry_presentation: None,
            sequence_context_view: None,
            sequence_context_bundle: None,
            alternative_promoter_comparison: None,
            promoter_reporter_architecture_comparison: None,
            variant_promoter_context: None,
            promoter_evidence_matrix: None,
            isoform_promoter_comparison: None,
            promoter_expression_evidence: None,
            promoter_artifact_manifest: None,
            promoter_reporter_candidates: None,
            reporter_catalog: None,
            reporter_recommendation: None,
            reporter_corpus_export: None,
            reporter_construct_handoff: None,
            reporter_vector_validation: None,
            promoter_reporter_panel_proposal: None,
            regulatory_reporter_study: None,
            reporter_fragment_selection: None,
            tss_window_geometry: None,
            regulatory_fragment_panel_plan: None,
            regulatory_fragment_materialization_proposal: None,
            regulatory_fragment_materialization_receipt: None,
            promoter_reporter_panel_readiness: None,
            promoter_reporter_panel_receipt: None,
            uniprot_projection_audit: None,
            uniprot_linked_transcript_inventory: None,
            uniprot_projection_audit_parity: None,
            lab_assistant_instructions: None,
            genomic_region_homology: None,
            promoter_module_assessment: None,
            feature_location_edit_report: None,
            feature_record_curation_report: None,
            primer_inventory: None,
            primer_library_preview: None,
            project_search: None,
            sequence_file_records_preview: None,
            sequence_file_record_export: None,
            restriction_display_sets: None,
            nanostructure_design: None,
            nanostructure_scaffold_associations: None,
            five_prime_resection_preview: None,
            vendor_annotation_review: None,
            local_annotation_review: None,
            tss_inventory: None,
            tss_collection: None,
            tss_collection_list: None,
            tss_view_svg_export: None,
            plasmid_comparison_export: None,
            tss_tfbs_profiles: None,
            tss_tfbs_profile_receipt: None,
            gel_image: None,
            gel_image_analysis: None,
            gel_workbench: None,
        },
        Instant::now(),
    );
    assert_eq!(area.last_protocol_cartoon_preview_op_id, "op-preview");
    assert_eq!(
        area.last_protocol_cartoon_preview
            .as_ref()
            .map(|row| row.protocol.as_str()),
        Some("pcr.oe.substitution")
    );
    let captured = area
        .last_protocol_cartoon_preview
        .as_ref()
        .expect("captured preview");
    assert_eq!(captured.flank_bp, 64);
    assert_eq!(captured.overlap_bp, 29);
    assert_eq!(captured.insert_bp, 6);
    let cached = area
        .cached_probe_region_interpretation
        .as_ref()
        .expect("cached probe-region interpretation");
    assert_eq!(cached.seq_id, "array_slice");
    assert_eq!(cached.gene_label.as_deref(), Some("PATZ1"));
    assert_eq!(cached.level, "pm_probe");
}

#[test]
fn main_area_dna_projects_probe_region_output_through_shared_shell_capability() {
    let mut area = make_tp73_probe_region_validation_area();
    area.probe_region_projection_contrasts = "AdTAp73alpha-AdGFP".to_string();
    area.probe_region_projection_level = "pm_probe".to_string();
    area.probe_region_projection_min_abs_logfc = "0.5".to_string();
    area.probe_region_projection_max_features = "20".to_string();
    area.probe_region_projection_clear_existing = true;

    area.project_probe_region_output_for_current_path();

    let report = area
        .cached_probe_region_projection
        .as_ref()
        .expect("cached projection report");
    assert_eq!(report.schema, "gentle.microarray_projection_report.v1");
    assert_eq!(report.seq_id, "array_slice");
    assert_eq!(report.level, "pm_probe");
    assert_eq!(
        report.projected_contrasts.as_slice(),
        ["AdTAp73alpha-AdGFP"]
    );
    assert_eq!(report.parsed_rows, 14);
    assert_eq!(report.imported_features, 14);
    assert!(area.cached_probe_region_interpretation.is_none());
    assert!(
        area.op_status
            .contains("Probe-region projection imported 14 feature(s)")
    );
    assert!(area.op_status.contains("contrasts=AdTAp73alpha-AdGFP"));
}

#[test]
fn main_area_dna_builds_probe_region_backend_run_through_shared_shell_capability() {
    let temp = tempdir().expect("tempdir");
    let plan_path = temp.path().join("plan.json");
    let mut area = make_tp73_probe_region_validation_area();
    area.probe_region_backend_plan_path = plan_path.to_string_lossy().to_string();
    area.probe_region_backend_name = "r_oligo".to_string();
    area.probe_region_backend_allow_external_execution = true;

    let command = area
        .build_probe_region_backend_run_command_for_current_path()
        .expect("build backend run shell command");
    match command {
        ShellCommand::ArraysRunProbeRegionBackend {
            plan,
            backend,
            allow_external_execution,
        } => {
            assert_eq!(plan, plan_path.to_string_lossy().to_string());
            assert_eq!(backend.as_deref(), Some("r_oligo"));
            assert!(allow_external_execution);
        }
        other => panic!("unexpected command: {other:?}"),
    }

    area.probe_region_backend_allow_external_execution = false;
    area.run_probe_region_backend_for_current_plan();
    assert!(area.op_status.contains("requires explicit confirmation"));
}

#[test]
fn main_area_dna_interprets_probe_region_evidence_through_shared_shell_capability() {
    let temp = tempdir().expect("tempdir");
    let report_path = temp.path().join("tp73_probe_region_interpretation.json");
    let mut area = make_tp73_probe_region_validation_area();
    area.probe_region_projection_contrasts = "AdTAp73alpha-AdGFP".to_string();
    area.probe_region_projection_level = "pm_probe".to_string();
    area.probe_region_projection_min_abs_logfc = "0.5".to_string();
    area.probe_region_projection_max_features = "20".to_string();
    area.probe_region_projection_clear_existing = true;
    area.project_probe_region_output_for_current_path();
    assert!(
        area.cached_probe_region_projection.is_some(),
        "projection must populate features before interpretation"
    );

    area.probe_region_interpretation_gene_label = "TP73".to_string();
    area.probe_region_interpretation_level = "pm_probe".to_string();
    area.probe_region_interpretation_min_abs_logfc = "0.5".to_string();
    area.probe_region_interpretation_output_path = report_path.to_string_lossy().to_string();

    area.interpret_probe_region_evidence_for_current_sequence();

    assert!(report_path.exists());
    let report = area
        .cached_probe_region_interpretation
        .as_ref()
        .expect("cached interpretation report");
    assert_eq!(
        report.schema,
        "gentle.probe_region_evidence_interpretation.v2"
    );
    assert_eq!(report.seq_id, "array_slice");
    assert_eq!(report.gene_label.as_deref(), Some("TP73"));
    assert_eq!(report.level, "pm_probe");
    assert_eq!(report.array_feature_count, 14);
    assert_eq!(report.transcript_count, 2);
    assert_eq!(report.evidence_rows.len(), 14);
    assert!(report.evidence_rows.iter().any(|row| {
        row.feature_id == "342828"
            && row.parent_feature_id.as_deref() == Some("PSR0100145780.hg.1")
            && row.start_1based == Some(3652576)
            && row.end_1based == Some(3652586)
    }));
    assert!(report.evidence_rows.iter().all(|row| {
        row.ambiguity_tags
            .iter()
            .any(|tag| tag == "multi_hit_not_assessed")
            && row
                .ambiguity_tags
                .iter()
                .any(|tag| tag == "isoform_support_not_inferred")
    }));
    assert!(area.op_status.contains("Probe-region evidence interpreted"));
    assert!(
        area.op_status
            .contains("14 array feature(s), 2 transcript model(s), 14 evidence row(s)")
    );
}

#[test]
fn main_area_dna_exports_probe_region_evidence_svg_through_shared_shell_capability() {
    let temp = tempdir().expect("tempdir");
    let report_path = temp.path().join("tp73_probe_region_interpretation.json");
    let svg_path = temp.path().join("tp73_probe_region_evidence.svg");
    let mut area = make_tp73_probe_region_validation_area();
    area.probe_region_projection_contrasts = "AdTAp73alpha-AdGFP".to_string();
    area.probe_region_projection_level = "pm_probe".to_string();
    area.probe_region_projection_min_abs_logfc = "0.5".to_string();
    area.probe_region_projection_max_features = "20".to_string();
    area.probe_region_projection_clear_existing = true;
    area.project_probe_region_output_for_current_path();

    area.probe_region_interpretation_gene_label = "TP73".to_string();
    area.probe_region_interpretation_level = "pm_probe".to_string();
    area.probe_region_interpretation_min_abs_logfc = "0.5".to_string();
    area.probe_region_interpretation_output_path = report_path.to_string_lossy().to_string();
    area.interpret_probe_region_evidence_for_current_sequence();
    assert!(report_path.exists());
    assert!(area.cached_probe_region_interpretation.is_some());
    let expected_junction_span_count = area
        .cached_probe_region_interpretation
        .as_ref()
        .expect("cached interpretation")
        .evidence_rows
        .iter()
        .flat_map(|row| &row.transcript_mappings)
        .map(|mapping| mapping.junction_spans.len())
        .sum::<usize>();

    area.probe_region_evidence_svg_output_path = svg_path.to_string_lossy().to_string();
    let command = area
        .build_probe_region_evidence_svg_command_for_current_path()
        .expect("build evidence SVG shell command");
    match command {
        ShellCommand::ArraysRenderProbeRegionEvidenceSvg { report, output } => {
            assert_eq!(report, report_path.to_string_lossy().to_string());
            assert_eq!(output, svg_path.to_string_lossy().to_string());
        }
        other => panic!("unexpected command: {other:?}"),
    }

    area.export_probe_region_evidence_svg_for_current_path();

    assert!(svg_path.exists());
    let svg = fs::read_to_string(&svg_path).expect("read evidence svg");
    assert!(svg.contains("gentle.probe_region_evidence_svg_export.v1"));
    assert!(svg.contains("class=\"junction-span\""));
    assert!(svg.contains("class=\"transcript\""));
    assert!(
        area.op_status
            .contains("Probe-region evidence SVG exported")
    );
    assert!(area.op_status.contains("14 evidence row(s)"));
    assert!(
        area.op_status
            .contains(&format!("{expected_junction_span_count} junction span(s)"))
    );
}

#[test]
fn main_area_dna_exports_probe_region_evidence_svg_after_cache_only_interpretation() {
    let temp = tempdir().expect("tempdir");
    let report_path = temp.path().join("cache_only_interpretation.json");
    let svg_path = temp.path().join("cache_only_evidence.svg");
    let mut area = make_tp73_probe_region_validation_area();
    area.probe_region_projection_contrasts = "AdTAp73alpha-AdGFP".to_string();
    area.probe_region_projection_level = "pm_probe".to_string();
    area.probe_region_projection_min_abs_logfc = "0.5".to_string();
    area.probe_region_projection_max_features = "20".to_string();
    area.probe_region_projection_clear_existing = true;
    area.project_probe_region_output_for_current_path();

    area.probe_region_interpretation_gene_label = "TP73".to_string();
    area.probe_region_interpretation_level = "pm_probe".to_string();
    area.probe_region_interpretation_min_abs_logfc = "0.5".to_string();
    area.probe_region_interpretation_output_path.clear();
    area.interpret_probe_region_evidence_for_current_sequence();
    assert!(area.cached_probe_region_interpretation.is_some());
    assert!(!report_path.exists());

    area.probe_region_interpretation_output_path = report_path.to_string_lossy().to_string();
    area.probe_region_evidence_svg_output_path = svg_path.to_string_lossy().to_string();
    area.export_probe_region_evidence_svg_for_current_path();

    assert!(report_path.exists());
    let report: ProbeRegionEvidenceInterpretationReport =
        serde_json::from_str(&fs::read_to_string(&report_path).expect("read materialized report"))
            .expect("parse materialized report");
    assert_eq!(
        report.schema,
        "gentle.probe_region_evidence_interpretation.v2"
    );
    assert!(svg_path.exists());
    let svg = fs::read_to_string(&svg_path).expect("read evidence svg");
    assert!(svg.contains("gentle.probe_region_evidence_svg_export.v1"));
    assert!(svg.contains("class=\"junction-span\""));
    assert!(svg.contains("class=\"transcript\""));
    assert!(
        area.op_status
            .contains("Probe-region evidence SVG exported")
    );

    let default_report_path = temp.path().join("defaulted/report.json");
    let mut default_area = make_tp73_probe_region_validation_area();
    default_area.cached_probe_region_interpretation = Some(report);
    default_area.probe_region_interpretation_output_path.clear();
    default_area
        .ensure_probe_region_interpretation_report_materialized_with_default(
            default_report_path.to_string_lossy().to_string(),
        )
        .expect("materialize report at test default path");
    assert_eq!(
        default_area.probe_region_interpretation_output_path,
        default_report_path.to_string_lossy().to_string()
    );
    assert!(default_report_path.exists());
}

#[test]
fn splicing_expert_array_probe_geometry_rows_include_exon_overlap_probes() {
    let (_area, view, report) =
        make_tp73_probe_region_validation_area_with_splicing_view_and_report();

    let rows = MainAreaDna::array_probe_geometry_rows_for_splicing_view(&report, &view);

    assert!(!rows.is_empty());
    let exon_row = rows
        .iter()
        .find(|row| {
            row.intensity_source == "probe_level_input"
                && row.exon_labels.iter().any(|label| label.contains("exon 1"))
                && row.junction_labels.is_empty()
        })
        .expect("exon-overlap PM probe row");
    assert!(exon_row.tooltip.contains("probe overlaps exon 1"));
    assert_eq!(exon_row.level, "pm_probe");
    assert_eq!(exon_row.evidence_kind, "exon-overlap probe");
    assert_ne!(exon_row.parent_feature_id, exon_row.feature_id);
}

#[test]
fn splicing_expert_array_probe_geometry_rows_include_junction_probe_labels() {
    let (_area, view, report) =
        make_tp73_probe_region_validation_area_with_splicing_view_and_report();

    let rows = MainAreaDna::array_probe_geometry_rows_for_splicing_view(&report, &view);

    let junction_row = rows
        .iter()
        .find(|row| {
            row.junction_labels
                .iter()
                .any(|label| label.contains("exon 1-exon 2 junction"))
        })
        .expect("junction-spanning PM probe row");
    assert_eq!(junction_row.evidence_kind, "junction-spanning probe");
    assert!(
        junction_row
            .tooltip
            .contains("probe spans exon 1-exon 2 junction")
    );
    assert!(
        junction_row
            .tooltip
            .contains("junction-spanning array probe")
    );
    assert!(junction_row.parent_mixes_transcript_features);
    assert!(
        junction_row
            .tooltip
            .contains("parent probeset contains probes across multiple transcript features")
    );
}

#[test]
fn splicing_expert_array_probe_geometry_summary_counts_junction_rows() {
    let (_area, view, report) =
        make_tp73_probe_region_validation_area_with_splicing_view_and_report();

    let rows = MainAreaDna::array_probe_geometry_rows_for_splicing_view(&report, &view);
    let summary = MainAreaDna::array_probe_geometry_summary_text(&rows);

    assert!(summary.contains("junction-spanning row(s)"));
    assert!(summary.contains("exon-overlap/other row(s)"));
    assert!(
        rows.iter()
            .any(|row| row.evidence_kind == "junction-spanning probe")
    );
}

#[test]
fn splicing_expert_array_probe_geometry_rows_surface_ambiguity_and_unresolved_mapping() {
    let (_area, view, mut report) =
        make_tp73_probe_region_validation_area_with_splicing_view_and_report();
    report.evidence_rows.push(ProbeRegionEvidenceMappingRow {
        evidence_id: "unresolved-row".to_string(),
        level: "pm_probe".to_string(),
        feature_id: "unresolved-probe".to_string(),
        parent_feature_id: Some("unresolved-parent".to_string()),
        intensity_source: Some("probe_level_input".to_string()),
        chromosome: Some("chr1".to_string()),
        start_1based: Some(3653000),
        end_1based: Some(3653024),
        strand: Some("+".to_string()),
        overlapping_transcript_ids: vec!["TP73-201".to_string(), "TP73-202".to_string()],
        mapping_status: "unresolved_feature_mapping".to_string(),
        ambiguity_tags: vec!["shared_transcript_mapping".to_string()],
        relationship: "review_only_constraint".to_string(),
        ..Default::default()
    });

    let rows = MainAreaDna::array_probe_geometry_rows_for_splicing_view(&report, &view);

    assert!(rows.iter().any(|row| {
        row.ambiguity_tags
            .iter()
            .any(|tag| tag == "multi_hit_not_assessed" || tag == "shared_transcript_mapping")
    }));
    let unresolved = rows
        .iter()
        .find(|row| row.feature_id == "unresolved-probe")
        .expect("unresolved probe row");
    assert!(
        unresolved
            .unresolved_tags
            .iter()
            .any(|tag| tag == "ambiguous transcript mapping")
    );
    assert!(
        unresolved
            .unresolved_tags
            .iter()
            .any(|tag| tag == "unresolved feature mapping")
    );
    assert!(unresolved.tooltip.contains("ambiguous transcript mapping"));
    assert!(unresolved.tooltip.contains("unresolved feature mapping"));
}

#[test]
fn splicing_expert_array_probe_geometry_has_quiet_no_evidence_state() {
    let mut area = make_tp73_probe_region_validation_area();
    area.focus_feature(0);
    area.refresh_description_cache();
    let view = match area.description_cache_expert_view.as_ref() {
        Some(FeatureExpertView::Splicing(view)) => view.clone(),
        other => panic!("expected splicing view, got {other:?}"),
    };

    assert!(
        area.cached_array_probe_geometry_report_for_splicing_view(&view)
            .is_none()
    );
    assert!(
        MainAreaDna::array_probe_geometry_empty_state_text()
            .contains("No array probe geometry evidence")
    );
}

#[test]
fn queued_primer_batch_async_worker_completes_and_populates_results() {
    let mut area = make_primer_batch_area();
    area.primer_design_ui.report_id = "batch_async".to_string();
    area.pcr_queued_regions_ui = vec![
        super::PcrQueuedRegionUiState {
            template: "missing_template_a".to_string(),
            source_label: "missing_a".to_string(),
            start_0based: 20,
            end_0based_exclusive: 90,
        },
        super::PcrQueuedRegionUiState {
            template: "missing_template_b".to_string(),
            source_label: "missing_b".to_string(),
            start_0based: 30,
            end_0based_exclusive: 100,
        },
    ];

    area.start_queued_primer_pair_design_batch();
    assert!(area.primer_design_task.is_some());

    let ctx = eframe::egui::Context::default();
    for _ in 0..1_500 {
        area.poll_primer_design_task(&ctx);
        if area.primer_design_task.is_none() {
            break;
        }
        std::thread::sleep(Duration::from_millis(2));
    }

    assert!(
        area.primer_design_task.is_none(),
        "queued primer batch task should finish"
    );
    assert_eq!(area.pcr_batch_results_ui.len(), 2);
    assert!(
        area.op_status
            .contains("2 queued region(s), 0 succeeded, 2 failed")
    );
    let engine = area.engine.as_ref().expect("engine");
    let reports = engine
        .read()
        .expect("engine lock")
        .list_primer_design_reports()
        .into_iter()
        .map(|row| row.report_id)
        .collect::<Vec<_>>();
    assert!(reports.is_empty());
}

#[test]
fn execute_primer_batch_reports_progress_for_each_region() {
    let mut area = make_primer_batch_area();
    area.primer_design_ui.report_id = "batch_progress".to_string();
    area.pcr_queued_regions_ui = vec![
        super::PcrQueuedRegionUiState {
            template: "missing_template_a".to_string(),
            source_label: "missing_a".to_string(),
            start_0based: 20,
            end_0based_exclusive: 90,
        },
        super::PcrQueuedRegionUiState {
            template: "missing_template_b".to_string(),
            source_label: "missing_b".to_string(),
            start_0based: 30,
            end_0based_exclusive: 100,
        },
    ];
    let prepared = area
        .prepare_primer_pair_design_batch_inputs()
        .expect("prepared batch");
    let engine = area.engine.as_ref().expect("engine");
    let mut progress_rows: Vec<(usize, usize, String)> = vec![];
    {
        let mut guard = engine.write().expect("engine lock");
        let _outcome = MainAreaDna::execute_primer_pair_design_batch(
            &mut guard,
            &prepared.queued_regions,
            &prepared.spec,
            &prepared.report_base,
            prepared.create_copies,
            |progress| {
                progress_rows.push((
                    progress.region_index_1based,
                    progress.region_count,
                    progress.template,
                ));
            },
        );
    }
    assert_eq!(progress_rows.len(), 2);
    assert_eq!(progress_rows[0], (1, 2, "missing_template_a".to_string()));
    assert_eq!(progress_rows[1], (2, 2, "missing_template_b".to_string()));
}

fn make_primer_batch_area() -> MainAreaDna {
    let mut state = ProjectState::default();
    state.parameters.primer_design_backend = PrimerDesignBackend::Internal;
    state.sequences.insert(
        "tpl".to_string(),
        DNAsequence::from_sequence(
            "ACGTTGCATGTCAGTACGATCGTACGTAGCTAGTCGATCGTACGATCGTAGCTAGCATCGATGCTAGCTAGTACGTAGCATCGATCGTAGCTAGCATGCTAGCTAGTCGATCGATCGTACGATCG",
        )
        .expect("sequence"),
    );
    let engine = Arc::new(RwLock::new(GentleEngine::from_state(state)));
    let dna = engine
        .read()
        .expect("engine lock")
        .state()
        .sequences
        .get("tpl")
        .cloned()
        .expect("template sequence");
    let mut area = MainAreaDna::new(dna, Some("tpl".to_string()), Some(engine));
    area.primer_design_ui.forward.min_tm_c = "0".to_string();
    area.primer_design_ui.forward.max_tm_c = "100".to_string();
    area.primer_design_ui.forward.min_gc_fraction = "0.0".to_string();
    area.primer_design_ui.forward.max_gc_fraction = "1.0".to_string();
    area.primer_design_ui.forward.max_anneal_hits = "1000".to_string();
    area.primer_design_ui.reverse.min_tm_c = "0".to_string();
    area.primer_design_ui.reverse.max_tm_c = "100".to_string();
    area.primer_design_ui.reverse.min_gc_fraction = "0.0".to_string();
    area.primer_design_ui.reverse.max_gc_fraction = "1.0".to_string();
    area.primer_design_ui.reverse.max_anneal_hits = "1000".to_string();
    area.primer_design_ui.min_amplicon_bp = "40".to_string();
    area.primer_design_ui.max_amplicon_bp = "140".to_string();
    area.primer_design_ui.max_tm_delta_c = "100.0".to_string();
    area.primer_design_ui.max_pairs = "5".to_string();
    area
}

#[test]
fn queued_primer_batch_creates_one_report_per_region_with_deterministic_suffixes() {
    let mut area = make_primer_batch_area();
    area.primer_design_ui.report_id = "batch_gui".to_string();
    area.pcr_queued_regions_ui = vec![
        super::PcrQueuedRegionUiState {
            template: "tpl".to_string(),
            source_label: "feature n-0".to_string(),
            start_0based: 20,
            end_0based_exclusive: 90,
        },
        super::PcrQueuedRegionUiState {
            template: "tpl".to_string(),
            source_label: "feature n-1".to_string(),
            start_0based: 30,
            end_0based_exclusive: 100,
        },
    ];

    area.run_queued_primer_pair_design_batch();

    let engine = area.engine.as_ref().expect("engine");
    let reports = engine
        .read()
        .expect("engine lock")
        .list_primer_design_reports()
        .into_iter()
        .map(|row| row.report_id)
        .collect::<Vec<_>>();
    assert_eq!(reports, vec!["batch_gui_r01", "batch_gui_r02"]);
    assert!(
        area.op_status
            .contains("2 queued region(s), 2 succeeded, 0 failed")
    );
}

#[test]
fn queued_primer_batch_copy_mode_emits_extract_region_artifacts() {
    let mut area = make_primer_batch_area();
    area.primer_design_ui.report_id = "batch_copy".to_string();
    area.pcr_batch_create_extract_copies = true;
    area.pcr_queued_regions_ui = vec![super::PcrQueuedRegionUiState {
        template: "tpl".to_string(),
        source_label: "selection".to_string(),
        start_0based: 25,
        end_0based_exclusive: 95,
    }];

    area.run_queued_primer_pair_design_batch();

    let engine = area.engine.as_ref().expect("engine");
    let guard = engine.read().expect("engine lock");
    assert!(guard.state().sequences.contains_key("tpl_pcr_roi_1"));
    assert_eq!(
        guard
            .list_primer_design_reports()
            .into_iter()
            .map(|row| row.report_id)
            .collect::<Vec<_>>(),
        vec!["batch_copy_r01".to_string()]
    );
    assert!(
        area.op_status
            .contains("Extracted region copies: 1 succeeded, 0 failed")
    );
    assert_eq!(area.pcr_batch_results_ui.len(), 1);
    assert_eq!(area.pcr_batch_results_ui[0].report_id, "batch_copy_r01");
    assert_eq!(
        area.pcr_batch_results_ui[0].copy_seq_id.as_deref(),
        Some("tpl_pcr_roi_1")
    );
}

#[test]
fn queued_primer_batch_populates_result_rows_with_failure_details() {
    let mut area = make_primer_batch_area();
    area.primer_design_ui.report_id = "batch_result".to_string();
    area.pcr_batch_create_extract_copies = true;
    area.pcr_queued_regions_ui = vec![
        super::PcrQueuedRegionUiState {
            template: "tpl".to_string(),
            source_label: "selection".to_string(),
            start_0based: 20,
            end_0based_exclusive: 90,
        },
        super::PcrQueuedRegionUiState {
            template: "missing_template".to_string(),
            source_label: "missing".to_string(),
            start_0based: 30,
            end_0based_exclusive: 80,
        },
    ];

    area.run_queued_primer_pair_design_batch();

    assert_eq!(area.pcr_batch_results_ui.len(), 2);
    let first = &area.pcr_batch_results_ui[0];
    assert_eq!(first.region_index_1based, 1);
    assert_eq!(first.report_id, "batch_result_r01");
    assert!(first.report_error.is_none());
    assert_eq!(first.copy_seq_id.as_deref(), Some("tpl_pcr_roi_1"));
    let second = &area.pcr_batch_results_ui[1];
    assert_eq!(second.region_index_1based, 2);
    assert_eq!(second.report_id, "batch_result_r02");
    assert!(second.report_error.is_some());
    assert!(second.copy_error.is_some());
}

#[test]
fn queued_primer_batch_marks_zero_pair_reports_as_empty() {
    let mut area = make_primer_batch_area();
    area.primer_design_ui.report_id = "batch_empty".to_string();
    area.primer_design_ui.forward.fixed_5prime = "AAAAAAAAAAAAAAAAAAAA".to_string();
    area.primer_design_ui.reverse.fixed_5prime = "AAAAAAAAAAAAAAAAAAAA".to_string();
    area.pcr_queued_regions_ui = vec![super::PcrQueuedRegionUiState {
        template: "tpl".to_string(),
        source_label: "selection".to_string(),
        start_0based: 20,
        end_0based_exclusive: 90,
    }];

    area.run_queued_primer_pair_design_batch();

    assert_eq!(area.pcr_batch_results_ui.len(), 1);
    let row = &area.pcr_batch_results_ui[0];
    assert_eq!(row.report_status_label(), "report:empty");
    assert_eq!(row.report_pair_count, Some(0));
    assert!(row.report_error.is_none());
    assert!(
        row.report_note
            .as_deref()
            .unwrap_or_default()
            .contains("no accepted primer pairs")
    );
    assert!(
        area.op_status
            .contains("Reports with no accepted primer pairs: 1")
    );
}

#[test]
fn open_sequence_by_id_switches_active_sequence_from_batch_copy() {
    let mut area = make_primer_batch_area();
    area.primer_design_ui.report_id = "batch_open".to_string();
    area.pcr_batch_create_extract_copies = true;
    area.pcr_queued_regions_ui = vec![super::PcrQueuedRegionUiState {
        template: "tpl".to_string(),
        source_label: "selection".to_string(),
        start_0based: 25,
        end_0based_exclusive: 95,
    }];
    area.run_queued_primer_pair_design_batch();
    assert!(area.open_sequence_by_id("tpl_pcr_roi_1").is_ok());
    assert_eq!(area.seq_id.as_deref(), Some("tpl_pcr_roi_1"));
    assert_eq!(area.dna.read().expect("dna lock").len(), 70);
}

#[test]
fn queued_primer_batch_reports_partial_failures_deterministically() {
    let mut area = make_primer_batch_area();
    area.primer_design_ui.report_id = "batch_partial".to_string();
    area.pcr_queued_regions_ui = vec![
        super::PcrQueuedRegionUiState {
            template: "tpl".to_string(),
            source_label: "selection".to_string(),
            start_0based: 20,
            end_0based_exclusive: 90,
        },
        super::PcrQueuedRegionUiState {
            template: "missing_template".to_string(),
            source_label: "bad".to_string(),
            start_0based: 30,
            end_0based_exclusive: 80,
        },
    ];

    area.run_queued_primer_pair_design_batch();

    let engine = area.engine.as_ref().expect("engine");
    let reports = engine
        .read()
        .expect("engine lock")
        .list_primer_design_reports()
        .into_iter()
        .map(|row| row.report_id)
        .collect::<Vec<_>>();
    assert_eq!(reports, vec!["batch_partial_r01"]);
    assert!(
        area.op_status
            .contains("2 queued region(s), 1 succeeded, 1 failed")
    );
    assert!(area.op_status.contains("r02 missing_template"));
}

#[test]
fn splicing_group_roi_range_converts_to_zero_based_end_exclusive() {
    let view = SplicingExpertView {
        seq_id: "seq1".to_string(),
        target_feature_id: 7,
        scope: SplicingScopePreset::AllOverlappingAnyStrand,
        group_label: "TP73".to_string(),
        strand: "+".to_string(),
        region_start_1based: 101,
        region_end_1based: 640,
        transcript_count: 0,
        unique_exon_count: 0,
        instruction: String::new(),
        presentation_fingerprint_sha256: String::new(),
        transcripts: vec![],
        unique_exons: vec![],
        matrix_rows: vec![],
        boundaries: vec![],
        intron_signals: vec![],
        junctions: vec![],
        events: vec![],
    };
    assert_eq!(
        MainAreaDna::splicing_group_roi_range_0based(&view),
        Some((100, 640))
    );
}

#[test]
fn transcript_derivation_compact_feedback_summarizes_multi_transcript_results() {
    let dna = transcript_derivation_test_sequence();
    let mut state = ProjectState::default();
    state.sequences.insert("seq1".to_string(), dna.clone());
    let engine = Arc::new(RwLock::new(GentleEngine::from_state(state)));
    let mut area = MainAreaDna::new(dna, Some("seq1".to_string()), Some(engine));

    let result = area
        .derive_transcript_sequences_with_compact_feedback(
            "seq1".to_string(),
            vec![],
            None,
            "all transcript features on 'seq1'",
        )
        .expect("derive transcripts");

    assert_eq!(result.created_seq_ids.len(), 2);
    assert_eq!(area.last_created_seq_ids.len(), 2);
    assert!(area.op_status.contains("Derived 2 transcript sequence(s)"));
    assert!(
        area.op_status
            .contains("Engine Ops pool/export targets now point to this set")
    );
    assert!(
        area.op_status
            .contains("created: seq1__mrna__f1__nm_test_1")
    );
    assert!(!area.op_status.contains("messages:"));
    assert!(
        !area
            .op_status
            .contains("Derived transcript 'seq1__mrna__f1__nm_test_1' from mRNA feature")
    );
}

#[test]
fn transcript_derivation_compact_feedback_preserves_single_result_window_switch() {
    let dna = transcript_derivation_test_sequence();
    let mut state = ProjectState::default();
    state.sequences.insert("seq1".to_string(), dna.clone());
    let engine = Arc::new(RwLock::new(GentleEngine::from_state(state)));
    let mut area = MainAreaDna::new(dna, Some("seq1".to_string()), Some(engine));

    let result = area
        .derive_transcript_sequences_with_compact_feedback(
            "seq1".to_string(),
            vec![0],
            None,
            "selected transcript lane n-1",
        )
        .expect("derive one transcript");

    let derived_seq_id = result
        .created_seq_ids
        .first()
        .cloned()
        .expect("created sequence");
    assert_eq!(area.seq_id.as_deref(), Some(derived_seq_id.as_str()));
    assert!(
        area.op_status
            .contains(&format!("Derived transcript '{derived_seq_id}'"))
    );
    assert!(
        area.op_status
            .contains("switched this window to the new cDNA sequence")
    );
    assert!(!area.op_status.contains("messages:"));
}

#[test]
fn recommend_pair_dotplot_step_respects_pair_evaluation_limit() {
    let step = MainAreaDna::recommend_pair_dotplot_step(5000, 83686, 7, 1);
    let query_windows = MainAreaDna::dotplot_window_count(5000, 7, step);
    let reference_windows = MainAreaDna::dotplot_window_count(83686, 7, step);
    assert!(
        query_windows.saturating_mul(reference_windows)
            <= crate::engine::MAX_DOTPLOT_PAIR_EVALUATIONS
    );
    assert!(step >= 1);
}

#[test]
fn splicing_transcript_dotplot_mode_uses_transcript_lane_strand() {
    let view = SplicingExpertView {
        seq_id: "seq1".to_string(),
        target_feature_id: 3,
        scope: SplicingScopePreset::AllOverlappingAnyStrand,
        group_label: "GENE1".to_string(),
        strand: "+".to_string(),
        region_start_1based: 10,
        region_end_1based: 90,
        transcript_count: 2,
        unique_exon_count: 0,
        instruction: String::new(),
        presentation_fingerprint_sha256: String::new(),
        transcripts: vec![
            SplicingTranscriptLane {
                transcript_feature_id: 11,
                transcript_id: "TX_PLUS".to_string(),
                label: "TX_PLUS".to_string(),
                strand: "+".to_string(),
                exons: vec![SplicingRange {
                    start_1based: 10,
                    end_1based: 20,
                }],
                exon_cds_phases: vec![],
                introns: vec![],
                has_target_feature: false,
            },
            SplicingTranscriptLane {
                transcript_feature_id: 12,
                transcript_id: "TX_MINUS".to_string(),
                label: "TX_MINUS".to_string(),
                strand: "-".to_string(),
                exons: vec![SplicingRange {
                    start_1based: 30,
                    end_1based: 40,
                }],
                exon_cds_phases: vec![],
                introns: vec![],
                has_target_feature: false,
            },
        ],
        unique_exons: vec![],
        matrix_rows: vec![],
        boundaries: vec![],
        intron_signals: vec![],
        junctions: vec![],
        events: vec![],
    };
    assert_eq!(
        MainAreaDna::splicing_transcript_dotplot_mode(&view, 11),
        DotplotMode::PairForward
    );
    assert_eq!(
        MainAreaDna::splicing_transcript_dotplot_mode(&view, 12),
        DotplotMode::PairReverseComplement
    );
}

#[test]
fn list_primer_design_reports_updates_status_line() {
    let mut state = ProjectState::default();
    state.sequences.insert(
        "tpl".to_string(),
        DNAsequence::from_sequence(
            "ACGTTGCATGTCAGTACGATCGTACGTAGCTAGTCGATCGTACGATCGTAGCTAGCATCGATGCTAGCTAGTACGTAGCATCGATCGTAGCTAGCATGCTAGCTAGTCGATCGATCGTACGATCG",
        )
        .expect("sequence"),
    );
    let mut engine = GentleEngine::from_state(state);
    engine.state_mut().parameters.primer_design_backend = PrimerDesignBackend::Internal;
    engine
        .apply(Operation::DesignPrimerPairs {
            template: "tpl".to_string(),
            roi_start_0based: 30,
            roi_end_0based: 70,
            forward: PrimerDesignSideConstraint {
                min_length: 20,
                max_length: 20,
                location_0based: Some(5),
                start_0based: None,
                end_0based: None,
                min_tm_c: 40.0,
                max_tm_c: 90.0,
                min_gc_fraction: 0.0,
                max_gc_fraction: 1.0,
                max_anneal_hits: 10,
                ..Default::default()
            },
            reverse: PrimerDesignSideConstraint {
                min_length: 20,
                max_length: 20,
                location_0based: Some(90),
                start_0based: None,
                end_0based: None,
                min_tm_c: 40.0,
                max_tm_c: 90.0,
                min_gc_fraction: 0.0,
                max_gc_fraction: 1.0,
                max_anneal_hits: 10,
                ..Default::default()
            },
            pair_constraints: PrimerDesignPairConstraint::default(),
            min_amplicon_bp: 40,
            max_amplicon_bp: 130,
            max_tm_delta_c: Some(50.0),
            max_pairs: Some(10),
            report_id: Some("primer_ui_test".to_string()),
        })
        .expect("design primer pairs");
    let dna = engine
        .state()
        .sequences
        .get("tpl")
        .cloned()
        .expect("template sequence");
    let engine = Arc::new(RwLock::new(engine));
    let mut area = MainAreaDna::new(dna, Some("tpl".to_string()), Some(engine));
    area.list_primer_design_reports();
    assert!(area.op_status.contains("Primer reports: 1 total"));
    assert!(area.op_status.contains("primer_ui_test"));
}

#[test]
fn primer_pair_core_geometry_reports_distances_and_overlap() {
    let report = crate::engine::PrimerDesignReport {
        roi_start_0based: 30,
        roi_end_0based: 70,
        ..Default::default()
    };
    let flanking_pair = crate::engine::PrimerDesignPairRecord {
        forward: crate::engine::PrimerDesignPrimerRecord {
            end_0based_exclusive: 24,
            ..Default::default()
        },
        reverse: crate::engine::PrimerDesignPrimerRecord {
            start_0based: 79,
            ..Default::default()
        },
        ..Default::default()
    };
    let overlapping_pair = crate::engine::PrimerDesignPairRecord {
        forward: crate::engine::PrimerDesignPrimerRecord {
            end_0based_exclusive: 35,
            ..Default::default()
        },
        reverse: crate::engine::PrimerDesignPrimerRecord {
            start_0based: 63,
            ..Default::default()
        },
        ..Default::default()
    };

    let flanking = report.pair_core_geometry(&flanking_pair);
    assert_eq!(flanking.left_distance_from_core_bp, 6);
    assert_eq!(flanking.right_distance_from_core_bp, 9);
    assert_eq!(flanking.left_overlap_into_core_bp, 0);
    assert_eq!(flanking.right_overlap_into_core_bp, 0);
    assert!(flanking.flanks_core_cleanly());
    assert_eq!(flanking.left_label(), "6 bp");
    assert_eq!(flanking.right_label(), "9 bp");

    let overlapping = report.pair_core_geometry(&overlapping_pair);
    assert_eq!(overlapping.left_distance_from_core_bp, 0);
    assert_eq!(overlapping.right_distance_from_core_bp, 0);
    assert_eq!(overlapping.left_overlap_into_core_bp, 5);
    assert_eq!(overlapping.right_overlap_into_core_bp, 7);
    assert!(!overlapping.flanks_core_cleanly());
    assert_eq!(overlapping.left_label(), "overlap 5 bp");
    assert_eq!(overlapping.right_label(), "overlap 7 bp");
}

#[test]
fn show_primer_design_report_includes_core_distances() {
    let mut state = ProjectState::default();
    state.sequences.insert(
        "tpl".to_string(),
        DNAsequence::from_sequence(
            "ACGTTGCATGTCAGTACGATCGTACGTAGCTAGTCGATCGTACGATCGTAGCTAGCATCGATGCTAGCTAGTACGTAGCATCGATCGTAGCTAGCATGCTAGCTAGTCGATCGATCGTACGATCG",
        )
        .expect("sequence"),
    );
    let mut engine = GentleEngine::from_state(state);
    engine.state_mut().parameters.primer_design_backend = PrimerDesignBackend::Internal;
    engine
        .apply(Operation::DesignPrimerPairs {
            template: "tpl".to_string(),
            roi_start_0based: 30,
            roi_end_0based: 70,
            forward: PrimerDesignSideConstraint {
                min_length: 20,
                max_length: 20,
                location_0based: Some(5),
                start_0based: None,
                end_0based: None,
                min_tm_c: 40.0,
                max_tm_c: 90.0,
                min_gc_fraction: 0.0,
                max_gc_fraction: 1.0,
                max_anneal_hits: 10,
                ..Default::default()
            },
            reverse: PrimerDesignSideConstraint {
                min_length: 20,
                max_length: 20,
                location_0based: Some(90),
                start_0based: None,
                end_0based: None,
                min_tm_c: 40.0,
                max_tm_c: 90.0,
                min_gc_fraction: 0.0,
                max_gc_fraction: 1.0,
                max_anneal_hits: 10,
                ..Default::default()
            },
            pair_constraints: PrimerDesignPairConstraint::default(),
            min_amplicon_bp: 40,
            max_amplicon_bp: 150,
            max_tm_delta_c: Some(100.0),
            max_pairs: Some(10),
            report_id: Some("primer_ui_distances".to_string()),
        })
        .expect("design primer pairs");
    let dna = engine
        .state()
        .sequences
        .get("tpl")
        .cloned()
        .expect("template sequence");
    let engine = Arc::new(RwLock::new(engine));
    let mut area = MainAreaDna::new(dna, Some("tpl".to_string()), Some(engine));

    area.show_primer_design_report("primer_ui_distances");

    assert!(area.op_status.contains("left_to_core="));
    assert!(area.op_status.contains("right_to_core="));
    assert!(area.op_status.contains("flanks_core=true"));
}

#[test]
fn show_qpcr_design_report_updates_status_line() {
    let mut state = ProjectState::default();
    state.sequences.insert(
        "tpl".to_string(),
        DNAsequence::from_sequence(
            "GGGGGGGGGGGGGGGGGGGGCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCAAAAAAAAAAAAAAAAAAAATTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTT",
        )
        .expect("sequence"),
    );
    let mut engine = GentleEngine::from_state(state);
    engine
        .apply(Operation::DesignQpcrAssays {
            template: "tpl".to_string(),
            roi_start_0based: 30,
            roi_end_0based: 70,
            forward: PrimerDesignSideConstraint {
                min_length: 20,
                max_length: 20,
                location_0based: Some(5),
                start_0based: None,
                end_0based: None,
                min_tm_c: 40.0,
                max_tm_c: 90.0,
                min_gc_fraction: 0.0,
                max_gc_fraction: 1.0,
                max_anneal_hits: 100,
                ..Default::default()
            },
            reverse: PrimerDesignSideConstraint {
                min_length: 20,
                max_length: 20,
                location_0based: Some(60),
                start_0based: None,
                end_0based: None,
                min_tm_c: 40.0,
                max_tm_c: 90.0,
                min_gc_fraction: 0.0,
                max_gc_fraction: 1.0,
                max_anneal_hits: 100,
                ..Default::default()
            },
            probe: PrimerDesignSideConstraint {
                min_length: 20,
                max_length: 20,
                location_0based: Some(35),
                start_0based: None,
                end_0based: None,
                min_tm_c: 40.0,
                max_tm_c: 90.0,
                min_gc_fraction: 0.0,
                max_gc_fraction: 1.0,
                max_anneal_hits: 100,
                ..Default::default()
            },
            pair_constraints: PrimerDesignPairConstraint::default(),
            min_amplicon_bp: 40,
            max_amplicon_bp: 130,
            max_tm_delta_c: Some(50.0),
            max_probe_tm_delta_c: Some(50.0),
            max_assays: Some(10),
            transcript_targeting: None,
            report_id: Some("qpcr_ui_test".to_string()),
        })
        .expect("design qpcr assays");
    let dna = engine
        .state()
        .sequences
        .get("tpl")
        .cloned()
        .expect("template sequence");
    let engine = Arc::new(RwLock::new(engine));
    let mut area = MainAreaDna::new(dna, Some("tpl".to_string()), Some(engine));
    area.show_qpcr_design_report("qpcr_ui_test");
    assert!(area.op_status.contains("qPCR report 'qpcr_ui_test'"));
    assert!(area.op_status.contains("assays="));
}

#[test]
fn build_design_qpcr_operation_genomic_mode_emits_no_transcript_targeting() {
    let dna = DNAsequence::from_sequence(&"ACGT".repeat(80)).expect("sequence");
    let mut area = MainAreaDna::new(dna, Some("tpl".to_string()), None);
    area.qpcr_design_ui.roi_start_0based = "20".to_string();
    area.qpcr_design_ui.roi_end_0based = "120".to_string();

    let op = area
        .build_design_qpcr_operation("tpl")
        .expect("build genomic qPCR op");

    match op {
        Operation::DesignQpcrAssays {
            transcript_targeting,
            ..
        } => assert!(transcript_targeting.is_none()),
        other => panic!("unexpected operation: {other:?}"),
    }
}

#[test]
fn build_design_qpcr_operation_shared_mode_uses_attached_splicing_context() {
    let dna = DNAsequence::from_sequence(&"ACGT".repeat(80)).expect("sequence");
    let mut area = MainAreaDna::new(dna, Some("tpl".to_string()), None);
    area.qpcr_design_ui.roi_start_0based = "20".to_string();
    area.qpcr_design_ui.roi_end_0based = "120".to_string();
    area.qpcr_design_ui.transcript_targeting.assay_intent =
        QpcrTranscriptIntentUiMode::SharedAcrossTranscripts;
    area.qpcr_design_ui.transcript_targeting.source_seq_id = "tpl".to_string();
    area.qpcr_design_ui.transcript_targeting.source_feature_id = Some(17);
    area.qpcr_design_ui.transcript_targeting.group_label = "TP73-AS3".to_string();
    area.qpcr_design_ui.transcript_targeting.transcript_count = 3;
    area.qpcr_design_ui.transcript_targeting.strand = "-".to_string();

    let op = area
        .build_design_qpcr_operation("tpl")
        .expect("build shared-transcript qPCR op");

    match op {
        Operation::DesignQpcrAssays {
            transcript_targeting,
            ..
        } => {
            let targeting = transcript_targeting.expect("shared transcript targeting");
            assert_eq!(targeting.source_feature_id, 17);
            assert_eq!(targeting.mode, QpcrTranscriptTargetingMode::SharedGene);
            assert!(targeting.transcript_id.is_none());
            assert!(targeting.specificity_evidence.is_none());
        }
        other => panic!("unexpected operation: {other:?}"),
    }
}

#[test]
fn build_design_qpcr_operation_specific_mode_emits_specificity_evidence() {
    let dna = DNAsequence::from_sequence(&"ACGT".repeat(80)).expect("sequence");
    let mut area = MainAreaDna::new(dna, Some("tpl".to_string()), None);
    area.qpcr_design_ui.roi_start_0based = "20".to_string();
    area.qpcr_design_ui.roi_end_0based = "120".to_string();
    area.qpcr_design_ui.transcript_targeting.assay_intent =
        QpcrTranscriptIntentUiMode::SpecificTranscript;
    area.qpcr_design_ui.transcript_targeting.source_seq_id = "tpl".to_string();
    area.qpcr_design_ui.transcript_targeting.source_feature_id = Some(17);
    area.qpcr_design_ui.transcript_targeting.group_label = "TP73-AS3".to_string();
    area.qpcr_design_ui.transcript_targeting.transcript_count = 3;
    area.qpcr_design_ui.transcript_targeting.strand = "-".to_string();
    area.qpcr_design_ui
        .transcript_targeting
        .selected_transcript_id = "NR_187362.1".to_string();
    area.qpcr_design_ui
        .transcript_targeting
        .selected_transcript_label = "TP73 antisense RNA 3, transcript variant 1".to_string();
    area.qpcr_design_ui
        .transcript_targeting
        .specificity_evidence = QpcrTranscriptSpecificityEvidence::UniqueExonOrChain;

    let op = area
        .build_design_qpcr_operation("tpl")
        .expect("build transcript-specific qPCR op");

    match op {
        Operation::DesignQpcrAssays {
            transcript_targeting,
            ..
        } => {
            let targeting = transcript_targeting.expect("specific transcript targeting");
            assert_eq!(targeting.source_feature_id, 17);
            assert_eq!(
                targeting.mode,
                QpcrTranscriptTargetingMode::DistinguishTranscript
            );
            assert_eq!(targeting.transcript_id.as_deref(), Some("NR_187362.1"));
            assert_eq!(
                targeting.specificity_evidence,
                Some(QpcrTranscriptSpecificityEvidence::UniqueExonOrChain)
            );
        }
        other => panic!("unexpected operation: {other:?}"),
    }
}

#[test]
fn validate_qpcr_transcript_targeting_requires_attached_splicing_context() {
    let dna = DNAsequence::from_sequence(&"ACGT".repeat(80)).expect("sequence");
    let mut area = MainAreaDna::new(dna, Some("tpl".to_string()), None);
    area.qpcr_design_ui.transcript_targeting.assay_intent =
        QpcrTranscriptIntentUiMode::SharedAcrossTranscripts;

    let err = area
        .validate_qpcr_transcript_targeting_ui("tpl")
        .expect_err("missing splicing context should fail");

    assert!(err.contains("splicing overview"));
}

#[test]
fn validate_qpcr_transcript_targeting_requires_selected_transcript() {
    let dna = DNAsequence::from_sequence(&"ACGT".repeat(80)).expect("sequence");
    let mut area = MainAreaDna::new(dna, Some("tpl".to_string()), None);
    area.qpcr_design_ui.transcript_targeting.assay_intent =
        QpcrTranscriptIntentUiMode::SpecificTranscript;
    area.qpcr_design_ui.transcript_targeting.source_seq_id = "tpl".to_string();
    area.qpcr_design_ui.transcript_targeting.source_feature_id = Some(17);
    area.qpcr_design_ui.transcript_targeting.group_label = "TP73-AS3".to_string();
    area.qpcr_design_ui.transcript_targeting.transcript_count = 3;
    area.qpcr_design_ui.transcript_targeting.strand = "-".to_string();

    let err = area
        .validate_qpcr_transcript_targeting_ui("tpl")
        .expect_err("missing transcript selection should fail");

    assert!(err.contains("Select a transcript"));
}

#[test]
fn qpcr_report_targeting_summary_and_ui_sync_preserve_specificity_details() {
    let dna = DNAsequence::from_sequence("ACGT").expect("dna");
    let mut area = MainAreaDna::new(dna, Some("tp73".to_string()), None);
    let report = crate::engine::QpcrDesignReport {
        report_id: "qpcr_targeting".to_string(),
        template: "tp73".to_string(),
        transcript_targeting: Some(QpcrTranscriptTargeting {
            source_feature_id: 17,
            mode: QpcrTranscriptTargetingMode::DistinguishTranscript,
            transcript_id: Some("NR_187362.1".to_string()),
            specificity_evidence: Some(QpcrTranscriptSpecificityEvidence::EitherPreferJunction),
        }),
        transcript_targeting_result: Some(crate::engine::QpcrTranscriptTargetingResult {
            source_feature_id: 17,
            mode: QpcrTranscriptTargetingMode::DistinguishTranscript,
            group_label: "TP73-AS3".to_string(),
            strand: "-".to_string(),
            transcript_count_considered: 3,
            transcript_id: Some("NR_187362.1".to_string()),
            transcript_label: Some("TP73 antisense RNA 3, transcript variant 1".to_string()),
            realized_specificity_evidence: Some(QpcrTranscriptSpecificityEvidence::JunctionOnly),
            selected_support_transcript_count: 1,
            selected_support_transcript_fraction: 1.0 / 3.0,
            used_shared_support_fallback: false,
            warnings: vec![],
        }),
        ..Default::default()
    };

    let summary = MainAreaDna::qpcr_report_targeting_summary(&report).expect("targeting summary");
    assert!(summary.contains("requested=specific transcript"));
    assert!(summary.contains("requested evidence=Either (prefer junction)"));
    assert!(summary.contains("realized evidence=Junction only"));

    area.sync_qpcr_transcript_targeting_ui_from_report(&report);
    assert_eq!(
        area.qpcr_design_ui.transcript_targeting.assay_intent,
        QpcrTranscriptIntentUiMode::SpecificTranscript
    );
    assert_eq!(
        area.qpcr_design_ui
            .transcript_targeting
            .selected_transcript_id,
        "NR_187362.1"
    );
    assert_eq!(
        area.qpcr_design_ui
            .transcript_targeting
            .specificity_evidence,
        QpcrTranscriptSpecificityEvidence::EitherPreferJunction
    );
    assert_eq!(
        area.qpcr_design_ui.transcript_targeting.group_label,
        "TP73-AS3"
    );
}

#[test]
fn qpcr_preview_geometry_from_assay_tracks_top_assay_lengths() {
    let report = crate::engine::QpcrDesignReport {
        report_id: "qpcr_preview_geometry".to_string(),
        template: "tpl".to_string(),
        roi_start_0based: 30,
        roi_end_0based: 70,
        assay_count: 1,
        assays: vec![crate::engine::QpcrAssayRecord {
            rank: 1,
            score: 97.2,
            score_terms: vec![],
            forward: crate::engine::PrimerDesignPrimerRecord {
                start_0based: 8,
                end_0based_exclusive: 28,
                length_bp: 20,
                ..Default::default()
            },
            reverse: crate::engine::PrimerDesignPrimerRecord {
                start_0based: 76,
                end_0based_exclusive: 98,
                length_bp: 22,
                ..Default::default()
            },
            probe: crate::engine::PrimerDesignPrimerRecord {
                start_0based: 42,
                end_0based_exclusive: 60,
                length_bp: 18,
                ..Default::default()
            },
            amplicon_start_0based: 8,
            amplicon_end_0based_exclusive: 98,
            amplicon_length_bp: 90,
            primer_tm_delta_c: 0.8,
            probe_tm_delta_c: 4.3,
            transcript_context: None,
            rule_flags: Default::default(),
        }],
        ..Default::default()
    };
    let top = report.assays.first().expect("top assay");

    let geometry = MainAreaDna::qpcr_preview_geometry_from_assay(&report, top)
        .expect("preview geometry from assay");

    assert!(geometry.source_label.contains("qpcr_preview_geometry"));
    assert_eq!(geometry.forward_primer_site_bp, top.forward.length_bp);
    assert_eq!(geometry.reverse_primer_site_bp, top.reverse.length_bp);
    assert_eq!(geometry.probe_site_bp, top.probe.length_bp);
    assert!(geometry.bindings_feature_override_count() > 0);
}

#[test]
fn selected_qpcr_assay_rank_defaults_to_first_for_invalid_rank() {
    let dna = DNAsequence::from_sequence("ACGTACGTACGT").expect("dna");
    let mut area = MainAreaDna::new(dna, Some("tpl".to_string()), None);
    area.qpcr_design_ui.selected_assay_rank_1based = "99".to_string();
    let report = crate::engine::QpcrDesignReport {
        report_id: "qpcr_preview_geometry".to_string(),
        template: "tpl".to_string(),
        assays: vec![
            crate::engine::QpcrAssayRecord {
                rank: 1,
                ..Default::default()
            },
            crate::engine::QpcrAssayRecord {
                rank: 2,
                ..Default::default()
            },
        ],
        ..Default::default()
    };

    let rank = area
        .selected_qpcr_assay_rank_1based_for_report(&report)
        .expect("normalized selected assay rank");

    assert_eq!(rank, 1);
    assert_eq!(area.qpcr_design_ui.selected_assay_rank_1based, "1");
}

#[test]
fn primer_designer_report_cache_reuses_preview_and_explicit_reopen_refreshes_revision() {
    let dna = DNAsequence::from_sequence(&"ACGT".repeat(40)).expect("dna");
    let mut state = ProjectState::default();
    state.sequences.insert("tpl".to_string(), dna.clone());
    let primer_report = crate::engine::PrimerDesignReport {
        schema: "gentle.primer_design_report.v1".to_string(),
        report_id: "primer_cache".to_string(),
        template: "tpl".to_string(),
        generated_at_unix_ms: 11,
        ..Default::default()
    };
    let qpcr_report = crate::engine::QpcrDesignReport {
        schema: "gentle.qpcr_design_report.v1".to_string(),
        report_id: "qpcr_cache".to_string(),
        template: "tpl".to_string(),
        generated_at_unix_ms: 21,
        ..Default::default()
    };
    state.metadata.insert(
        crate::engine::PRIMER_DESIGN_REPORTS_METADATA_KEY.to_string(),
        serde_json::json!({
            "schema": "gentle.primer_design_reports.v1",
            "reports": {
                "primer_cache": primer_report,
            },
            "qpcr_reports": {
                "qpcr_cache": qpcr_report,
            },
        }),
    );
    let engine = GentleEngine::from_state(state);
    let engine = Arc::new(RwLock::new(engine));
    let mut area = MainAreaDna::new(dna, Some("tpl".to_string()), Some(Arc::clone(&engine)));

    assert_eq!(
        area.load_primer_design_report("primer_cache")
            .expect("load primer report")
            .generated_at_unix_ms,
        11
    );
    assert_eq!(
        area.load_qpcr_design_report("qpcr_cache")
            .expect("load qPCR report")
            .generated_at_unix_ms,
        21
    );
    assert_eq!(
        area.cached_primer_design_report.as_deref().map(|report| (
            report.schema.as_str(),
            report.report_id.as_str(),
            report.generated_at_unix_ms,
        )),
        Some(("gentle.primer_design_report.v1", "primer_cache", 11))
    );
    assert_eq!(
        area.cached_qpcr_design_report.as_deref().map(|report| (
            report.schema.as_str(),
            report.report_id.as_str(),
            report.generated_at_unix_ms,
        )),
        Some(("gentle.qpcr_design_report.v1", "qpcr_cache", 21))
    );

    {
        let mut engine = engine.write().expect("engine write");
        let store = engine
            .state_mut()
            .metadata
            .get_mut(crate::engine::PRIMER_DESIGN_REPORTS_METADATA_KEY)
            .expect("primer-design metadata");
        store["reports"]["primer_cache"]["generated_at_unix_ms"] = serde_json::json!(12);
        store["qpcr_reports"]["qpcr_cache"]["generated_at_unix_ms"] = serde_json::json!(22);
    }

    assert_eq!(
        area.load_primer_design_report("primer_cache")
            .expect("reuse cached primer report")
            .generated_at_unix_ms,
        11
    );
    assert_eq!(
        area.load_qpcr_design_report("qpcr_cache")
            .expect("reuse cached qPCR report")
            .generated_at_unix_ms,
        21
    );

    area.show_primer_design_report("primer_cache");
    area.show_qpcr_design_report("qpcr_cache");
    assert_eq!(
        area.cached_primer_design_report
            .as_deref()
            .map(|report| report.generated_at_unix_ms),
        Some(12)
    );
    assert_eq!(
        area.cached_qpcr_design_report
            .as_deref()
            .map(|report| report.generated_at_unix_ms),
        Some(22)
    );
}

#[test]
fn qpcr_splicing_context_summary_flags_junction_crossing_probe() {
    let view = SplicingExpertView {
        seq_id: "seq".to_string(),
        target_feature_id: 1,
        scope: SplicingScopePreset::AllOverlappingAnyStrand,
        group_label: "GENE1".to_string(),
        strand: "+".to_string(),
        region_start_1based: 1,
        region_end_1based: 80,
        transcript_count: 1,
        unique_exon_count: 2,
        instruction: String::new(),
        presentation_fingerprint_sha256: String::new(),
        transcripts: vec![],
        unique_exons: vec![
            SplicingExonSummary {
                start_1based: 1,
                end_1based: 20,
                support_transcript_count: 1,
                constitutive: true,
            },
            SplicingExonSummary {
                start_1based: 31,
                end_1based: 60,
                support_transcript_count: 1,
                constitutive: true,
            },
        ],
        matrix_rows: vec![],
        boundaries: vec![],
        intron_signals: vec![],
        junctions: vec![SplicingJunctionArc {
            donor_1based: 20,
            acceptor_1based: 31,
            support_transcript_count: 1,
            transcript_feature_ids: vec![11],
        }],
        events: vec![],
    };
    let assay = crate::engine::QpcrAssayRecord {
        rank: 1,
        forward: crate::engine::PrimerDesignPrimerRecord {
            start_0based: 5,
            end_0based_exclusive: 15,
            length_bp: 10,
            ..Default::default()
        },
        probe: crate::engine::PrimerDesignPrimerRecord {
            start_0based: 17,
            end_0based_exclusive: 31,
            length_bp: 14,
            ..Default::default()
        },
        reverse: crate::engine::PrimerDesignPrimerRecord {
            start_0based: 40,
            end_0based_exclusive: 50,
            length_bp: 10,
            ..Default::default()
        },
        amplicon_start_0based: 5,
        amplicon_end_0based_exclusive: 50,
        amplicon_length_bp: 45,
        ..Default::default()
    };

    let summary = MainAreaDna::qpcr_splicing_context_summary(&view, &assay)
        .expect("splicing-aware qPCR summary");

    assert_eq!(summary.assay_class_label, "junction-crossing probe");
    assert!(
        summary
            .explanation
            .contains("probe overlaps a modeled exon junction")
    );
    assert_eq!(summary.covered_junction_labels, vec!["20→31".to_string()]);
}

#[test]
fn qpcr_persisted_context_summary_preserves_transcript_aware_details() {
    let assay = crate::engine::QpcrAssayRecord {
        rank: 1,
        transcript_context: Some(crate::engine::QpcrTranscriptAssayContext {
            assay_class_label: "distinguishing junction primer".to_string(),
            explanation: "Forward primer spans a transcript-specific exon junction.".to_string(),
            probe_placement: "inside_shared_exon".to_string(),
            design_transcript_feature_id: 11,
            design_transcript_id: "NR_187362.1".to_string(),
            design_transcript_label: "TP73-AS3 variant 1".to_string(),
            support_transcript_count: 1,
            support_transcript_fraction: 1.0 / 3.0,
            supported_transcript_ids: vec!["NR_187362.1".to_string()],
            forward_source_ranges_0based: vec![],
            reverse_source_ranges_0based: vec![],
            probe_source_ranges_0based: vec![],
            amplicon_source_ranges_0based: vec![],
            covered_junction_labels: vec!["120→241".to_string()],
            forward_spans_junction: true,
            reverse_spans_junction: false,
            probe_spans_junction: false,
            genomic_equivalent_start_0based: None,
            genomic_equivalent_end_0based_exclusive: None,
            genomic_equivalent_length_bp: None,
            genomic_carryover_risk: "low".to_string(),
            genomic_carryover_rationale: "Forward primer spans a junction.".to_string(),
            transcript_distinguishing_primer: Some("forward".to_string()),
            realized_specificity_evidence: Some(QpcrTranscriptSpecificityEvidence::JunctionOnly),
            satisfies_requested_targeting: true,
        }),
        ..Default::default()
    };

    let summary = MainAreaDna::qpcr_persisted_context_summary(&assay)
        .expect("persisted transcript-aware summary");

    assert_eq!(summary.assay_class_label, "distinguishing junction primer");
    assert!(
        summary
            .explanation
            .contains("Forward primer spans a transcript-specific exon junction.")
    );
    assert!(
        summary
            .explanation
            .contains("Genomic-DNA carryover risk: low.")
    );
    assert!(
        summary
            .explanation
            .contains("Supported transcripts: 1 (33% of considered set).")
    );
    assert!(
        summary
            .explanation
            .contains("Design transcript: NR_187362.1.")
    );
    assert!(
        summary
            .explanation
            .contains("Distinguishing primer(s): forward.")
    );
    assert!(
        summary
            .explanation
            .contains("Realized specificity evidence: Junction only.")
    );
    assert_eq!(summary.covered_junction_labels, vec!["120→241".to_string()]);
}

#[test]
fn qpcr_preview_geometry_from_ui_reflects_current_lengths() {
    let dna = DNAsequence::from_sequence(
        "GGGGGGGGGGGGGGGGGGGGCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCAAAAAAAAAAAAAAAAAAAATTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTT",
    )
    .expect("sequence");
    let mut area = MainAreaDna::new(dna, Some("tpl".to_string()), None);
    area.qpcr_design_ui.roi_start_0based = "25".to_string();
    area.qpcr_design_ui.roi_end_0based = "95".to_string();
    area.qpcr_design_ui.forward.min_length = "19".to_string();
    area.qpcr_design_ui.reverse.min_length = "21".to_string();
    area.qpcr_design_ui.probe.min_length = "17".to_string();

    let geometry = area
        .qpcr_preview_geometry_from_ui()
        .expect("preview geometry from ui");

    assert_eq!(geometry.forward_primer_site_bp, 19);
    assert_eq!(geometry.reverse_primer_site_bp, 21);
    assert_eq!(geometry.probe_site_bp, 17);
    assert!(geometry.total_roi_bp() >= 17);
}

#[test]
fn focus_primer_design_report_selects_report_and_shows_engine_ops() {
    let mut state = ProjectState::default();
    state.sequences.insert(
        "tpl".to_string(),
        DNAsequence::from_sequence(
            "GGGGGGGGGGGGGGGGGGGGCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCAAAAAAAAAAAAAAAAAAAATTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTT",
        )
        .expect("sequence"),
    );
    let mut engine = GentleEngine::from_state(state);
    engine
        .apply(Operation::DesignPrimerPairs {
            template: "tpl".to_string(),
            roi_start_0based: 30,
            roi_end_0based: 70,
            forward: PrimerDesignSideConstraint {
                min_length: 20,
                max_length: 20,
                location_0based: Some(5),
                start_0based: None,
                end_0based: None,
                min_tm_c: 40.0,
                max_tm_c: 90.0,
                min_gc_fraction: 0.0,
                max_gc_fraction: 1.0,
                max_anneal_hits: 10,
                ..Default::default()
            },
            reverse: PrimerDesignSideConstraint {
                min_length: 20,
                max_length: 20,
                location_0based: Some(60),
                start_0based: None,
                end_0based: None,
                min_tm_c: 40.0,
                max_tm_c: 90.0,
                min_gc_fraction: 0.0,
                max_gc_fraction: 1.0,
                max_anneal_hits: 10,
                ..Default::default()
            },
            pair_constraints: PrimerDesignPairConstraint::default(),
            min_amplicon_bp: 40,
            max_amplicon_bp: 130,
            max_tm_delta_c: Some(50.0),
            max_pairs: Some(10),
            report_id: Some("primer_ui_focus".to_string()),
        })
        .expect("design primer pairs");
    let dna = engine
        .state()
        .sequences
        .get("tpl")
        .cloned()
        .expect("template sequence");
    let engine = Arc::new(RwLock::new(engine));
    let mut area = MainAreaDna::new(dna, Some("tpl".to_string()), Some(engine));

    area.focus_primer_design_report("primer_ui_focus");

    assert!(area.show_engine_ops);
    assert_eq!(area.primer_design_ui.report_id, "primer_ui_focus");
    assert_eq!(area.pcr_designer_mode, PcrDesignerMode::PrimerPairs);
    assert!(area.op_status.contains("Primer report 'primer_ui_focus'"));
}

#[test]
fn focus_qpcr_design_report_selects_report_and_shows_engine_ops() {
    let mut state = ProjectState::default();
    state.sequences.insert(
        "tpl".to_string(),
        DNAsequence::from_sequence(
            "GGGGGGGGGGGGGGGGGGGGCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCAAAAAAAAAAAAAAAAAAAATTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTT",
        )
        .expect("sequence"),
    );
    let mut engine = GentleEngine::from_state(state);
    engine
        .apply(Operation::DesignQpcrAssays {
            template: "tpl".to_string(),
            roi_start_0based: 30,
            roi_end_0based: 70,
            forward: PrimerDesignSideConstraint {
                min_length: 20,
                max_length: 20,
                location_0based: Some(5),
                start_0based: None,
                end_0based: None,
                min_tm_c: 40.0,
                max_tm_c: 90.0,
                min_gc_fraction: 0.0,
                max_gc_fraction: 1.0,
                max_anneal_hits: 100,
                ..Default::default()
            },
            reverse: PrimerDesignSideConstraint {
                min_length: 20,
                max_length: 20,
                location_0based: Some(60),
                start_0based: None,
                end_0based: None,
                min_tm_c: 40.0,
                max_tm_c: 90.0,
                min_gc_fraction: 0.0,
                max_gc_fraction: 1.0,
                max_anneal_hits: 100,
                ..Default::default()
            },
            probe: PrimerDesignSideConstraint {
                min_length: 20,
                max_length: 20,
                location_0based: Some(35),
                start_0based: None,
                end_0based: None,
                min_tm_c: 40.0,
                max_tm_c: 90.0,
                min_gc_fraction: 0.0,
                max_gc_fraction: 1.0,
                max_anneal_hits: 100,
                ..Default::default()
            },
            pair_constraints: PrimerDesignPairConstraint::default(),
            min_amplicon_bp: 40,
            max_amplicon_bp: 130,
            max_tm_delta_c: Some(50.0),
            max_probe_tm_delta_c: Some(50.0),
            max_assays: Some(10),
            transcript_targeting: None,
            report_id: Some("qpcr_ui_focus".to_string()),
        })
        .expect("design qpcr assays");
    let dna = engine
        .state()
        .sequences
        .get("tpl")
        .cloned()
        .expect("template sequence");
    let engine = Arc::new(RwLock::new(engine));
    let mut area = MainAreaDna::new(dna, Some("tpl".to_string()), Some(engine));
    area.qpcr_design_ui.selected_assay_rank_1based = "7".to_string();

    area.focus_qpcr_design_report("qpcr_ui_focus");

    assert!(area.show_engine_ops);
    assert_eq!(area.qpcr_design_ui.report_id, "qpcr_ui_focus");
    assert_eq!(area.qpcr_design_ui.selected_assay_rank_1based, "1");
    assert_eq!(area.pcr_designer_mode, PcrDesignerMode::QpcrAssays);
    assert!(area.op_status.contains("qPCR report 'qpcr_ui_focus'"));
}

#[test]
fn focus_restriction_cloning_handoff_report_selects_saved_handoff_and_updates_pcr_designer() {
    let mut state = ProjectState::default();
    state.sequences.insert(
        "tpl".to_string(),
        DNAsequence::from_sequence(
            "ACGTTGCATGTCAGTACGATCGTACGTAGCTAGTCGATCGTACGATCGTAGCTAGCATCGATGCTAGCTAGTACGTAGCATCGATCGTAGCTAGCATGCTAGCTAGTCGATCGATCGTACGATCG",
        )
        .expect("sequence"),
    );
    let mut vector = DNAsequence::from_sequence("AAAAGAATTCGGGGGAAGCTTTTTT").expect("vector");
    *vector.restriction_enzymes_mut() = active_restriction_enzymes();
    let vector_len_i64 = vector.len().try_into().unwrap();
    vector.features_mut().push(gb_io::seq::Feature {
        kind: "misc_feature".into(),
        location: gb_io::seq::Location::simple_range(0, vector_len_i64),
        qualifiers: vec![
            ("label".into(), Some("MCS".to_string())),
            (
                "mcs_expected_sites".into(),
                Some("EcoRI,HindIII".to_string()),
            ),
        ],
    });
    vector.update_computed_features();
    state.sequences.insert("vec".to_string(), vector);
    let mut engine = GentleEngine::from_state(state);
    engine.state_mut().parameters.primer_design_backend = PrimerDesignBackend::Internal;
    engine
        .apply(Operation::DesignPrimerPairs {
            template: "tpl".to_string(),
            roi_start_0based: 40,
            roi_end_0based: 80,
            forward: PrimerDesignSideConstraint {
                min_length: 20,
                max_length: 20,
                location_0based: Some(5),
                start_0based: None,
                end_0based: None,
                min_tm_c: 0.0,
                max_tm_c: 100.0,
                min_gc_fraction: 0.0,
                max_gc_fraction: 1.0,
                max_anneal_hits: 1000,
                ..Default::default()
            },
            reverse: PrimerDesignSideConstraint {
                min_length: 20,
                max_length: 20,
                location_0based: Some(90),
                start_0based: None,
                end_0based: None,
                min_tm_c: 0.0,
                max_tm_c: 100.0,
                min_gc_fraction: 0.0,
                max_gc_fraction: 1.0,
                max_anneal_hits: 1000,
                ..Default::default()
            },
            pair_constraints: PrimerDesignPairConstraint::default(),
            min_amplicon_bp: 40,
            max_amplicon_bp: 150,
            max_tm_delta_c: Some(100.0),
            max_pairs: Some(10),
            report_id: Some("primer_ui_handoff".to_string()),
        })
        .expect("design primer pairs");
    engine
        .apply(Operation::PrepareRestrictionCloningPcrHandoff {
            template: "tpl".to_string(),
            primer_report_id: "primer_ui_handoff".to_string(),
            pair_index: 0,
            destination_vector_seq_id: "vec".to_string(),
            mode: RestrictionCloningPcrHandoffMode::DirectedPair,
            forward_enzyme: "EcoRI".to_string(),
            reverse_enzyme: Some("HindIII".to_string()),
            forward_leader_5prime: Some("GC".to_string()),
            reverse_leader_5prime: Some("AT".to_string()),
        })
        .expect("prepare restriction-cloning handoff");
    let handoff_id = engine
        .list_restriction_cloning_pcr_handoffs()
        .into_iter()
        .find(|row| row.primer_report_id == "primer_ui_handoff")
        .expect("handoff summary")
        .report_id;
    let dna = engine
        .state()
        .sequences
        .get("tpl")
        .cloned()
        .expect("template sequence");
    let engine = Arc::new(RwLock::new(engine));
    // Reopen a template with an existing persisted form. Browsing a report
    // must not replace that form or write its display filters to the project.
    MainAreaDna::new(dna.clone(), Some("tpl".into()), Some(engine.clone()))
        .save_engine_ops_state();
    let before = engine.read().unwrap().mutation_revision();
    let mut area = MainAreaDna::new(dna, Some("tpl".into()), Some(engine.clone()));

    area.focus_restriction_cloning_handoff_report(&handoff_id);

    assert_eq!(engine.read().unwrap().mutation_revision(), before);
    assert!(area.show_engine_ops);
    assert_eq!(area.primer_design_ui.report_id, "primer_ui_handoff");
    assert_eq!(
        area.primer_design_ui
            .restriction_cloning
            .selected_pair_rank_1based,
        "1"
    );
    assert_eq!(
        area.primer_design_ui
            .restriction_cloning
            .destination_vector_seq_id,
        "vec"
    );
    assert_eq!(
        area.primer_design_ui.restriction_cloning.mode,
        RestrictionCloningPcrHandoffMode::DirectedPair
    );
    assert_eq!(
        area.primer_design_ui.restriction_cloning.forward_enzyme,
        "EcoRI"
    );
    assert_eq!(
        area.primer_design_ui.restriction_cloning.reverse_enzyme,
        "HindIII"
    );
    assert_eq!(
        area.primer_design_ui
            .restriction_cloning
            .selected_saved_report_id,
        handoff_id
    );
    assert!(area.op_status.contains("Restriction-cloning handoff"));

    let report = area
        .load_restriction_cloning_pcr_handoff_report(&handoff_id)
        .expect("load focused handoff report");
    let svg = MainAreaDna::restriction_cloning_operation_product_graph_svg(&report)
        .expect("render cloning graph through GUI helper");
    let second_svg = MainAreaDna::restriction_cloning_operation_product_graph_svg(&report)
        .expect("render cloning graph deterministically");
    assert_eq!(svg, second_svg);
    assert!(svg::read(&svg).is_ok(), "graph must be valid SVG XML");
    assert!(svg.contains("data-node-id=\"operation.digest_insert\""));
    assert!(svg.contains("data-node-id=\"operation.digest_vector\""));
    assert!(svg.contains(
        "data-from=\"product.insert_fragment\" data-to=\"operation.ligation\""
    ));
    assert!(svg.contains(
        "data-from=\"product.vector_fragment\" data-to=\"operation.ligation\""
    ));
    assert!(svg.contains("sequence-equivalent preview"));
    assert!(svg.contains("not evidence that PCR occurred"));
    assert!(svg.contains("5′ GCGAATTC"));
    assert!(svg.contains("EcoRI: 5&apos; overhang (4 bp)"));
    assert!(svg.contains("HindIII: 5&apos; overhang (4 bp)"));

    let context = egui::Context::default();
    egui_extras::install_image_loaders(&context);
    // Click the real control but inspect egui's output before it reaches the OS.
    let mut frame = |events| {
        context.run_ui(
            egui::RawInput {
                screen_rect: Some(egui::Rect::from_min_size(
                    egui::Pos2::ZERO,
                    egui::vec2(1280.0, 5000.0),
                )),
                events,
                ..Default::default()
            },
            |ui| area.render_restriction_cloning_handoff_section(ui, "tpl"),
        )
    };
    frame(vec![]).drop_without_applying_deltas();
    let output = frame(vec![]);
    let mut labels = Vec::new();
    for clipped in &output.shapes {
        collect_rendered_text_rects_from_shape(&clipped.shape, &mut labels);
    }
    let workflow_pos = labels
        .iter()
        .find(|(label, _)| label == "Show in workflow and mechanism")
        .expect("verified molecular navigation action on saved handoff")
        .1
        .center();
    let pos = labels.iter()
        .find(|(label, _)| label == "Copy cloning graph SVG")
        .expect("copy action on saved handoff").1.center();
    output.drop_without_applying_deltas();
    let button = |pressed| egui::Event::PointerButton {
        pos,
        button: egui::PointerButton::Primary,
        pressed,
        modifiers: Default::default(),
    };
    frame(vec![
        egui::Event::PointerMoved(workflow_pos),
        egui::Event::PointerButton {
            pos: workflow_pos,
            button: egui::PointerButton::Primary,
            pressed: true,
            modifiers: Default::default(),
        },
    ])
    .drop_without_applying_deltas();
    frame(vec![egui::Event::PointerButton {
        pos: workflow_pos,
        button: egui::PointerButton::Primary,
        pressed: false,
        modifiers: Default::default(),
    }])
    .drop_without_applying_deltas();
    let request = context.data(|data| {
        data.get_temp::<crate::app::molecular_navigation_ui::MolecularNavigationOpenRequest>(
            egui::Id::unique("gentle.molecular_navigation.open_request.v1"),
        )
    });
    let request = request.expect("queued molecular navigation request");
    assert_eq!(request.focus.handoff_id, handoff_id);
    let instance = request.instance.expect("versioned cartoon instance");
    assert_eq!(instance.semantic.handoff_id, handoff_id);
    assert_eq!(instance.semantic.graph_id, request.focus.graph_id);
    instance.validate().expect("valid cartoon instance descriptor");
    frame(vec![egui::Event::PointerMoved(pos), button(true)]).drop_without_applying_deltas();
    let output = frame(vec![button(false)]);
    let copied: Vec<_> = output.platform_output.commands.iter().filter_map(|command| {
        if let egui::OutputCommand::CopyText(text) = command {
            Some(text.as_str())
        } else {
            None
        }
    }).collect();
    assert_eq!(copied, [svg.as_str()]);
    output.drop_without_applying_deltas();

    let ctx = egui::Context::default();
    let small = egui::vec2(800.0, 520.0);
    DesignerFrame::render(&mut area, &ctx, small, vec![]);
    let frame = DesignerFrame::render(&mut area, &ctx, small, vec![]);
    assert!(frame.label("Saved pair #1").bottom() < small.y);
    assert!(frame.label("Show in workflow and mechanism").right() <= small.x);
    let (_, linked) = frame.panel.expect("linked tailed-primer step");
    assert!(linked.left() >= 0.5 && linked.right() < 0.8);
    let frame = frame.click(&mut area, &ctx, small, "Step 4");
    let (_, product) = frame.panel.expect("product step");
    assert!(product.left() > linked.right());
    assert_eq!(engine.read().unwrap().mutation_revision(), before);

    area.primer_design_ui
        .restriction_cloning
        .selected_saved_report_id = "missing".into();
    let frame = DesignerFrame::render(&mut area, &ctx, small, vec![]);
    assert!(frame.panel.is_none());
    assert!(frame.labels.iter().any(|(s, _)| s.contains("Cartoon unavailable")));
    assert_eq!(engine.read().unwrap().mutation_revision(), before);
}

#[test]
fn seed_restriction_cloning_handoff_ui_uses_engine_recommendation_when_enzymes_blank() {
    let mut state = ProjectState::default();
    state.sequences.insert(
        "tpl".to_string(),
        DNAsequence::from_sequence(
            "ACGTTGCATGTCAGTACGATCGTACGTAGCTAGTCGATCGTACGATCGTAGCTAGCATCGATGCTAGCTAGTACGTAGCATCGATCGTAGCTAGCATGCTAGCTAGTCGATCGATCGTACGATCG",
        )
        .expect("sequence"),
    );
    let mut vector =
        DNAsequence::from_sequence("AAAAGAATTCGGGGGAAGCTTTTTTGCGGCCGCTTTT").expect("vector");
    *vector.restriction_enzymes_mut() = active_restriction_enzymes();
    let vector_len_i64 = vector.len().try_into().unwrap();
    vector.features_mut().push(gb_io::seq::Feature {
        kind: "misc_feature".into(),
        location: gb_io::seq::Location::simple_range(0, vector_len_i64),
        qualifiers: vec![
            ("label".into(), Some("MCS".to_string())),
            (
                "mcs_expected_sites".into(),
                Some("EcoRI,HindIII".to_string()),
            ),
        ],
    });
    vector.update_computed_features();
    state.sequences.insert("vec".to_string(), vector);
    let mut engine = GentleEngine::from_state(state);
    engine.state_mut().parameters.primer_design_backend = PrimerDesignBackend::Internal;
    engine
        .apply(Operation::DesignPrimerPairs {
            template: "tpl".to_string(),
            roi_start_0based: 40,
            roi_end_0based: 80,
            forward: PrimerDesignSideConstraint {
                min_length: 20,
                max_length: 20,
                location_0based: Some(5),
                start_0based: None,
                end_0based: None,
                min_tm_c: 0.0,
                max_tm_c: 100.0,
                min_gc_fraction: 0.0,
                max_gc_fraction: 1.0,
                max_anneal_hits: 1000,
                ..Default::default()
            },
            reverse: PrimerDesignSideConstraint {
                min_length: 20,
                max_length: 20,
                location_0based: Some(90),
                start_0based: None,
                end_0based: None,
                min_tm_c: 0.0,
                max_tm_c: 100.0,
                min_gc_fraction: 0.0,
                max_gc_fraction: 1.0,
                max_anneal_hits: 1000,
                ..Default::default()
            },
            pair_constraints: PrimerDesignPairConstraint::default(),
            min_amplicon_bp: 40,
            max_amplicon_bp: 150,
            max_tm_delta_c: Some(100.0),
            max_pairs: Some(10),
            report_id: Some("primer_ui_seed".to_string()),
        })
        .expect("design primer pairs");
    let dna = engine
        .state()
        .sequences
        .get("tpl")
        .cloned()
        .expect("template sequence");
    let engine = Arc::new(RwLock::new(engine));
    let mut area = MainAreaDna::new(dna, Some("tpl".to_string()), Some(engine));
    area.primer_design_ui.report_id = "primer_ui_seed".to_string();
    area.primer_design_ui
        .restriction_cloning
        .selected_pair_rank_1based = "1".to_string();
    area.primer_design_ui
        .restriction_cloning
        .destination_vector_seq_id = "vec".to_string();
    area.primer_design_ui.restriction_cloning.mode = RestrictionCloningPcrHandoffMode::SingleSite;
    area.primer_design_ui
        .restriction_cloning
        .forward_enzyme
        .clear();
    area.primer_design_ui
        .restriction_cloning
        .reverse_enzyme
        .clear();

    let seeded = area
        .seed_restriction_cloning_pcr_handoff_request()
        .expect("seed restriction-cloning request");

    assert_eq!(seeded.selection_source, "recommended_single_site");
    assert_eq!(seeded.forward_enzyme, "EcoRI");
    assert_eq!(seeded.reverse_enzyme, "EcoRI");
    match seeded.operation {
        Operation::PrepareRestrictionCloningPcrHandoff {
            forward_enzyme,
            reverse_enzyme,
            ..
        } => {
            assert_eq!(forward_enzyme, "EcoRI");
            assert_eq!(reverse_enzyme.as_deref(), Some("EcoRI"));
        }
        other => panic!("unexpected seeded operation: {other:?}"),
    }
}

#[test]
fn seed_restriction_cloning_handoff_ui_surfaces_engine_order_validation() {
    let mut state = ProjectState::default();
    state.sequences.insert(
        "tpl".to_string(),
        DNAsequence::from_sequence(
            "ACGTTGCATGTCAGTACGATCGTACGTAGCTAGTCGATCGTACGATCGTAGCTAGCATCGATGCTAGCTAGTACGTAGCATCGATCGTAGCTAGCATGCTAGCTAGTCGATCGATCGTACGATCG",
        )
        .expect("sequence"),
    );
    let mut vector =
        DNAsequence::from_sequence("AAAAGAATTCGGGGGAAGCTTTTTTGCGGCCGCTTTT").expect("vector");
    *vector.restriction_enzymes_mut() = active_restriction_enzymes();
    let vector_len_i64 = vector.len().try_into().unwrap();
    vector.features_mut().push(gb_io::seq::Feature {
        kind: "misc_feature".into(),
        location: gb_io::seq::Location::simple_range(0, vector_len_i64),
        qualifiers: vec![
            ("label".into(), Some("MCS".to_string())),
            (
                "mcs_expected_sites".into(),
                Some("EcoRI,HindIII".to_string()),
            ),
        ],
    });
    vector.update_computed_features();
    state.sequences.insert("vec".to_string(), vector);
    let mut engine = GentleEngine::from_state(state);
    engine.state_mut().parameters.primer_design_backend = PrimerDesignBackend::Internal;
    engine
        .apply(Operation::DesignPrimerPairs {
            template: "tpl".to_string(),
            roi_start_0based: 40,
            roi_end_0based: 80,
            forward: PrimerDesignSideConstraint {
                min_length: 20,
                max_length: 20,
                location_0based: Some(5),
                start_0based: None,
                end_0based: None,
                min_tm_c: 0.0,
                max_tm_c: 100.0,
                min_gc_fraction: 0.0,
                max_gc_fraction: 1.0,
                max_anneal_hits: 1000,
                ..Default::default()
            },
            reverse: PrimerDesignSideConstraint {
                min_length: 20,
                max_length: 20,
                location_0based: Some(90),
                start_0based: None,
                end_0based: None,
                min_tm_c: 0.0,
                max_tm_c: 100.0,
                min_gc_fraction: 0.0,
                max_gc_fraction: 1.0,
                max_anneal_hits: 1000,
                ..Default::default()
            },
            pair_constraints: PrimerDesignPairConstraint::default(),
            min_amplicon_bp: 40,
            max_amplicon_bp: 150,
            max_tm_delta_c: Some(100.0),
            max_pairs: Some(10),
            report_id: Some("primer_ui_seed_bad_order".to_string()),
        })
        .expect("design primer pairs");
    let dna = engine
        .state()
        .sequences
        .get("tpl")
        .cloned()
        .expect("template sequence");
    let engine = Arc::new(RwLock::new(engine));
    let mut area = MainAreaDna::new(dna, Some("tpl".to_string()), Some(engine));
    area.primer_design_ui.report_id = "primer_ui_seed_bad_order".to_string();
    area.primer_design_ui
        .restriction_cloning
        .selected_pair_rank_1based = "1".to_string();
    area.primer_design_ui
        .restriction_cloning
        .destination_vector_seq_id = "vec".to_string();
    area.primer_design_ui.restriction_cloning.mode = RestrictionCloningPcrHandoffMode::DirectedPair;
    area.primer_design_ui.restriction_cloning.forward_enzyme = "HindIII".to_string();
    area.primer_design_ui.restriction_cloning.reverse_enzyme = "EcoRI".to_string();

    let err = area
        .seed_restriction_cloning_pcr_handoff_request()
        .expect_err("reverse order should be rejected by engine seed helper");

    assert!(err.contains("does not match the valid order"));
    assert!(err.contains("HindIII -> EcoRI"));
}

#[test]
fn feature_tree_matches_filter_scoped_terms() {
    let feature = make_feature("gene", vec![("label", "TP53")]);
    assert!(MainAreaDna::feature_tree_matches_filter(
        &feature,
        "kind:gene label:tp53",
        "gene",
        "TP53",
        "1..10"
    ));
    assert!(!MainAreaDna::feature_tree_matches_filter(
        &feature,
        "kind:mrna",
        "gene",
        "TP53",
        "1..10"
    ));
}

#[test]
fn feature_tree_matches_filter_scoped_track_source_and_path_terms() {
    let feature = make_feature(
        "track",
        vec![
            ("gentle_track_source", "BED"),
            ("gentle_track_name", "chip_signal_tp73"),
            ("gentle_track_file", "/tmp/tracks/tp73_peaks.bed"),
            ("label", "TP73 peaks"),
            ("note", "enhancer-like signal"),
        ],
    );
    assert!(MainAreaDna::feature_tree_matches_filter(
        &feature,
        "source:bed track:chip path:tp73_peaks.bed",
        "tracks",
        "TP73 peaks",
        "1..10"
    ));
    assert!(MainAreaDna::feature_tree_matches_filter(
        &feature,
        "file:tp73_peaks.bed note:enhancer",
        "tracks",
        "TP73 peaks",
        "1..10"
    ));
    assert!(!MainAreaDna::feature_tree_matches_filter(
        &feature,
        "path:missing.bed",
        "tracks",
        "TP73 peaks",
        "1..10"
    ));
}

#[test]
fn feature_tree_matches_filter_scoped_range_terms() {
    let feature = make_feature("gene", vec![("label", "TP73")]);
    assert!(MainAreaDna::feature_tree_matches_filter(
        &feature,
        "range:6128..16430",
        "gene",
        "TP73",
        "6128..16430"
    ));
    assert!(!MainAreaDna::feature_tree_matches_filter(
        &feature,
        "range:7000..8000",
        "gene",
        "TP73",
        "6128..16430"
    ));
}

#[test]
fn feature_tree_should_group_respects_grouping_mode() {
    assert!(!MainAreaDna::feature_tree_should_group(
        super::FeatureTreeGroupingMode::Off,
        8
    ));
    assert!(!MainAreaDna::feature_tree_should_group(
        super::FeatureTreeGroupingMode::Auto,
        1
    ));
    assert!(MainAreaDna::feature_tree_should_group(
        super::FeatureTreeGroupingMode::Auto,
        2
    ));
    assert!(MainAreaDna::feature_tree_should_group(
        super::FeatureTreeGroupingMode::Always,
        1
    ));
}

#[test]
fn feature_tree_display_label_disambiguates_rna_by_transcript_id() {
    let feature = make_feature(
        "mRNA",
        vec![("label", "TP73-AS3"), ("transcript_id", "NM_001126112.3")],
    );
    assert_eq!(
        MainAreaDna::feature_tree_display_label(&feature, "TP73-AS3", "6128..16430"),
        "TP73-AS3 [NM_001126112.3]"
    );
}

#[test]
fn feature_tree_display_label_disambiguates_rna_by_range_fallback() {
    let feature = make_feature("ncRNA", vec![("label", "TP73-AS3")]);
    assert_eq!(
        MainAreaDna::feature_tree_display_label(&feature, "TP73-AS3", "6128..16430"),
        "TP73-AS3 [6128..16430]"
    );
}

#[test]
fn feature_tree_transcript_summary_reports_spliced_length_and_name() {
    let feature = gb_io::seq::Feature {
        kind: "mRNA".into(),
        location: gb_io::seq::Location::Join(vec![
            gb_io::seq::Location::simple_range(10, 30),
            gb_io::seq::Location::simple_range(100, 135),
        ]),
        qualifiers: vec![
            ("transcript_id".into(), Some("NM_TEST.1".to_string())),
            ("transcript_name".into(), Some("TAp73alpha".to_string())),
        ],
    };

    assert_eq!(
        MainAreaDna::feature_tree_transcript_summary(&feature).as_deref(),
        Some("55 nt · TAp73alpha")
    );
}

#[test]
fn feature_tree_transcript_summary_ignores_non_transcript_features() {
    let feature = gb_io::seq::Feature {
        kind: "gene".into(),
        location: gb_io::seq::Location::simple_range(10, 30),
        qualifiers: vec![("name".into(), Some("TP73".to_string()))],
    };

    assert_eq!(MainAreaDna::feature_tree_transcript_summary(&feature), None);
}

#[test]
fn feature_tree_subgroup_label_does_not_group_gene_features() {
    let feature = make_feature("gene", vec![("gene", "TP73")]);
    assert_eq!(
        MainAreaDna::feature_tree_subgroup_label(
            &feature,
            "TP73",
            super::FeatureTreeGroupingMode::Always
        ),
        None
    );
}

#[test]
fn feature_tree_model_keeps_gene_rows_splicing_action_capable() {
    let mut dna = DNAsequence::from_sequence("AAAAAAAAAAAAAAAAAAAA").expect("sequence");
    dna.features_mut().push(make_feature(
        "gene",
        vec![("gene", "TP73"), ("label", "TP73")],
    ));
    let mut area = MainAreaDna::new(dna, Some("seq_gene".to_string()), None);
    area.feature_tree_grouping_mode = super::FeatureTreeGroupingMode::Always;

    let key = area.current_feature_tree_cache_key();
    let model = area.build_feature_tree_model(&key, None);
    let gene_group = model
        .groups
        .iter()
        .find(|group| group.kind.eq_ignore_ascii_case("gene"))
        .expect("gene group");

    assert_eq!(gene_group.ungrouped_entry_indices, vec![0]);
    let entry = &gene_group.entries[gene_group.ungrouped_entry_indices[0]];
    assert!(entry.disable_grouping);
    assert!(entry.supports_splicing_expert);
}

#[test]
fn feature_tree_model_groups_dense_regulatory_repeat_track_and_array_surfaces() {
    let mut dna = DNAsequence::from_sequence("A".repeat(240).as_str()).expect("sequence");
    dna.features_mut().push(Feature {
        kind: "regulatory".into(),
        location: Location::simple_range(10, 30),
        qualifiers: vec![
            ("regulatory_class".into(), Some("enhancer".to_string())),
            (
                "note".into(),
                Some("H3K4me1 active enhancer one".to_string()),
            ),
        ],
    });
    dna.features_mut().push(Feature {
        kind: "regulatory".into(),
        location: Location::simple_range(40, 60),
        qualifiers: vec![
            ("regulatory_class".into(), Some("enhancer".to_string())),
            (
                "note".into(),
                Some("H3K4me1 active enhancer two".to_string()),
            ),
        ],
    });
    dna.features_mut().push(Feature {
        kind: "repeat_region".into(),
        location: Location::simple_range(70, 90),
        qualifiers: vec![
            ("repName".into(), Some("L1PA2".to_string())),
            ("repClass".into(), Some("LINE".to_string())),
            ("repFamily".into(), Some("L1".to_string())),
        ],
    });
    dna.features_mut().push(Feature {
        kind: "track".into(),
        location: Location::simple_range(100, 120),
        qualifiers: vec![
            (
                "gentle_generated".into(),
                Some("genome_bed_track".to_string()),
            ),
            ("gentle_track_source".into(), Some("BED".to_string())),
            ("gentle_track_name".into(), Some("H3K27ac".to_string())),
            (
                "gentle_track_file".into(),
                Some("/tmp/peaks.bed".to_string()),
            ),
            ("label".into(), Some("peak one".to_string())),
        ],
    });
    dna.features_mut().push(Feature {
        kind: "track".into(),
        location: Location::simple_range(130, 150),
        qualifiers: vec![
            (
                "gentle_generated".into(),
                Some("microarray_track_projection".to_string()),
            ),
            ("gentle_track_source".into(), Some("Array".to_string())),
            (
                "gentle_array_platform".into(),
                Some("Clariom D".to_string()),
            ),
            (
                "gentle_array_dataset".into(),
                Some("probe_region_output".to_string()),
            ),
            (
                "gentle_array_contrast".into(),
                Some("AdTAp73alpha-AdGFP".to_string()),
            ),
            ("feature_id".into(), Some("PSR0001".to_string())),
        ],
    });
    let mut area = MainAreaDna::new(dna, Some("dense_tree".to_string()), None);
    area.feature_tree_grouping_mode = super::FeatureTreeGroupingMode::Always;

    let key = area.current_feature_tree_cache_key();
    let model = area.build_feature_tree_model(&key, None);

    let regulatory_group = model
        .groups
        .iter()
        .find(|group| group.kind.eq_ignore_ascii_case("regulatory"))
        .expect("regulatory group");
    let enhancer_group = regulatory_group
        .regulatory_primary_groups
        .iter()
        .find(|group| group.label == "enhancer")
        .expect("enhancer primary group");
    assert_eq!(enhancer_group.entry_indices.len(), 2);
    assert_eq!(enhancer_group.secondary_groups[0].label, "H3K4me1");

    let repeat_group = model
        .groups
        .iter()
        .find(|group| group.kind.eq_ignore_ascii_case("repeat_region"))
        .expect("repeat group");
    assert_eq!(repeat_group.grouped_entries[0].label, "LINE / L1");

    let track_group = model
        .groups
        .iter()
        .find(|group| group.kind.eq_ignore_ascii_case("tracks"))
        .expect("generic track group");
    assert_eq!(
        track_group.grouped_entries[0].label,
        "BED: peaks.bed (H3K27ac)"
    );

    let array_group = model
        .groups
        .iter()
        .find(|group| group.kind.eq_ignore_ascii_case("array"))
        .expect("array group");
    assert_eq!(
        array_group.grouped_entries[0].label,
        "Array: Probe-region output / Clariom D (AdTAp73alpha-AdGFP)"
    );
}

#[test]
fn feature_tree_layer_summary_labels_count_current_model_categories() {
    let mut dna = DNAsequence::from_sequence("A".repeat(240).as_str()).expect("sequence");
    dna.features_mut()
        .push(make_feature("gene", vec![("gene", "TP73")]));
    dna.features_mut().push(make_feature(
        "mRNA",
        vec![("gene", "TP73"), ("transcript_id", "TX1")],
    ));
    dna.features_mut().push(make_feature(
        "regulatory",
        vec![("regulatory_class", "enhancer"), ("note", "H3K27ac")],
    ));
    dna.features_mut().push(make_feature(
        "repeat_region",
        vec![
            ("repName", "AluY"),
            ("repClass", "SINE"),
            ("repFamily", "Alu"),
        ],
    ));
    dna.features_mut().push(make_feature(
        "track",
        vec![
            ("gentle_generated", "genome_bed_track"),
            ("gentle_track_source", "BED"),
            ("gentle_track_name", "H3K27ac"),
            ("gentle_track_file", "/tmp/peaks.bed"),
        ],
    ));
    dna.features_mut().push(make_feature(
        "track",
        vec![
            ("gentle_generated", "microarray_track_projection"),
            ("gentle_track_source", "Array"),
            ("gentle_array_platform", "Clariom D"),
            ("gentle_array_contrast", "AdTAp73alpha-AdGFP"),
        ],
    ));
    let area = MainAreaDna::new(dna, Some("summary_tree".to_string()), None);
    let key = area.current_feature_tree_cache_key();
    let model = area.build_feature_tree_model(&key, None);

    let labels = MainAreaDna::feature_tree_layer_summary_labels(&model, false);

    assert!(labels.contains(&"core (2)".to_string()));
    assert!(labels.contains(&"regulatory (1)".to_string()));
    assert!(labels.contains(&"repeats (1)".to_string()));
    assert!(labels.contains(&"tracks (1)".to_string()));
    assert!(labels.contains(&"array (1)".to_string()));
}

#[test]
fn feature_tree_ui_opens_group_and_subgroup_before_rendering_rows() {
    let mut dna = DNAsequence::from_sequence("A".repeat(200).as_str()).expect("sequence");
    dna.features_mut().push(Feature {
        kind: "mRNA".into(),
        location: Location::simple_range(10, 70),
        qualifiers: vec![
            ("gene".into(), Some("TP73".to_string())),
            ("label".into(), Some("TP73-201".to_string())),
            ("transcript_id".into(), Some("TX1".to_string())),
        ],
    });
    dna.features_mut().push(Feature {
        kind: "mRNA".into(),
        location: Location::simple_range(90, 150),
        qualifiers: vec![
            ("gene".into(), Some("TP73".to_string())),
            ("label".into(), Some("TP73-202".to_string())),
            ("transcript_id".into(), Some("TX2".to_string())),
        ],
    });
    let mut area = MainAreaDna::new(dna, Some("feature_tree_ui".to_string()), None);
    area.feature_tree_grouping_mode = super::FeatureTreeGroupingMode::Always;

    let ctx = egui::Context::default();
    let screen_rect = egui::Rect::from_min_size(egui::Pos2::ZERO, egui::vec2(720.0, 520.0));
    let rects = render_feature_tree_pass(
        &ctx,
        &mut area,
        egui::RawInput {
            screen_rect: Some(screen_rect),
            ..Default::default()
        },
    );
    let mrna_center =
        center_of_rendered_text(&rects, "mRNA (2)").expect("mRNA group header should render");
    assert!(
        center_of_rendered_text(&rects, "TP73 (2)").is_none(),
        "subgroup should stay hidden while the kind group is collapsed: {rects:?}"
    );

    for pressed in [true, false] {
        render_feature_tree_pass(
            &ctx,
            &mut area,
            egui::RawInput {
                screen_rect: Some(screen_rect),
                events: vec![
                    egui::Event::PointerMoved(mrna_center),
                    egui::Event::PointerButton {
                        pos: mrna_center,
                        button: egui::PointerButton::Primary,
                        pressed,
                        modifiers: egui::Modifiers::default(),
                    },
                ],
                ..Default::default()
            },
        );
    }

    // Advance test time so the first collapsing animation has a drawable body
    // before the nested subgroup header is targeted.
    let rects = render_feature_tree_pass(
        &ctx,
        &mut area,
        egui::RawInput {
            screen_rect: Some(screen_rect),
            time: Some(1.0),
            ..Default::default()
        },
    );
    let subgroup_center = center_of_rendered_text(&rects, "TP73 (2)")
        .expect("TP73 subgroup header should render after opening mRNA group");
    let subgroup_toggle_center = subgroup_center - egui::vec2(20.0, 0.0);
    assert!(
        center_of_rendered_text(&rects, "TX1").is_none(),
        "transcript rows should stay hidden while the subgroup is collapsed: {rects:?}"
    );

    render_feature_tree_pass(
        &ctx,
        &mut area,
        egui::RawInput {
            screen_rect: Some(screen_rect),
            events: vec![egui::Event::PointerMoved(subgroup_toggle_center)],
            ..Default::default()
        },
    );
    render_feature_tree_pass(
        &ctx,
        &mut area,
        egui::RawInput {
            screen_rect: Some(screen_rect),
            events: vec![
                egui::Event::PointerMoved(subgroup_toggle_center),
                egui::Event::PointerButton {
                    pos: subgroup_toggle_center,
                    button: egui::PointerButton::Primary,
                    pressed: true,
                    modifiers: egui::Modifiers::default(),
                },
                egui::Event::PointerButton {
                    pos: subgroup_toggle_center,
                    button: egui::PointerButton::Primary,
                    pressed: false,
                    modifiers: egui::Modifiers::default(),
                },
            ],
            ..Default::default()
        },
    );

    let rects = render_feature_tree_pass(
        &ctx,
        &mut area,
        egui::RawInput {
            screen_rect: Some(screen_rect),
            ..Default::default()
        },
    );
    assert!(
        center_of_rendered_text(&rects, "TX1").is_some(),
        "first transcript row should render after opening the subgroup: {rects:?}"
    );
}

#[test]
fn feature_tree_ui_auto_opens_selected_regulatory_nested_group() {
    let mut dna = DNAsequence::from_sequence("A".repeat(200).as_str()).expect("sequence");
    dna.features_mut().push(Feature {
        kind: "regulatory".into(),
        location: Location::simple_range(10, 30),
        qualifiers: vec![
            ("regulatory_class".into(), Some("enhancer".to_string())),
            (
                "note".into(),
                Some("H3K4me1 active enhancer one".to_string()),
            ),
        ],
    });
    dna.features_mut().push(Feature {
        kind: "regulatory".into(),
        location: Location::simple_range(40, 60),
        qualifiers: vec![
            ("regulatory_class".into(), Some("enhancer".to_string())),
            (
                "note".into(),
                Some("H3K4me1 active enhancer two".to_string()),
            ),
        ],
    });
    let mut area = MainAreaDna::new(dna, Some("regulatory_tree_ui".to_string()), None);
    area.feature_tree_grouping_mode = super::FeatureTreeGroupingMode::Always;
    area.focus_feature(0);

    let ctx = egui::Context::default();
    let rects = render_feature_tree_pass(
        &ctx,
        &mut area,
        egui::RawInput {
            screen_rect: Some(egui::Rect::from_min_size(
                egui::Pos2::ZERO,
                egui::vec2(720.0, 520.0),
            )),
            ..Default::default()
        },
    );

    assert!(center_of_rendered_text(&rects, "enhancer (2)").is_some());
    assert!(center_of_rendered_text(&rects, "H3K4me1 (2)").is_some());
    assert!(
        center_of_rendered_text(&rects, "active enhancer one").is_some(),
        "selected nested regulatory row should render after parent groups auto-open: {rects:?}"
    );
}

#[test]
fn feature_tree_ui_auto_opens_selected_repeat_group() {
    let mut dna = DNAsequence::from_sequence("A".repeat(200).as_str()).expect("sequence");
    dna.features_mut().push(Feature {
        kind: "repeat_region".into(),
        location: Location::simple_range(10, 20),
        qualifiers: vec![
            ("repName".into(), Some("L1PA2".to_string())),
            ("repClass".into(), Some("LINE".to_string())),
            ("repFamily".into(), Some("L1".to_string())),
        ],
    });
    dna.features_mut().push(Feature {
        kind: "repeat_region".into(),
        location: Location::simple_range(40, 55),
        qualifiers: vec![
            ("repName".into(), Some("L1PA3".to_string())),
            ("repClass".into(), Some("LINE".to_string())),
            ("repFamily".into(), Some("L1".to_string())),
        ],
    });
    let mut area = MainAreaDna::new(dna, Some("repeat_tree_ui".to_string()), None);
    area.feature_tree_grouping_mode = super::FeatureTreeGroupingMode::Always;
    area.focus_feature(0);

    let ctx = egui::Context::default();
    let rects = render_feature_tree_pass(
        &ctx,
        &mut area,
        egui::RawInput {
            screen_rect: Some(egui::Rect::from_min_size(
                egui::Pos2::ZERO,
                egui::vec2(720.0, 520.0),
            )),
            ..Default::default()
        },
    );

    assert!(center_of_rendered_text(&rects, "repeat_region (2)").is_some());
    assert!(center_of_rendered_text(&rects, "LINE / L1 (2)").is_some());
    assert!(
        center_of_rendered_text(&rects, "11..20 (10 bp)").is_some(),
        "selected repeat row should render after parent group auto-opens: {rects:?}"
    );
}

#[test]
fn derive_regulatory_feature_grouping_groups_enhancers_by_marker_and_strips_prefix() {
    let feature = make_feature(
        "regulatory",
        vec![
            ("regulatory_class", "enhancer"),
            (
                "note",
                "H3K4me1 hESC enhancer chr1:3600129-3600889 (GRCh37/hg19 assembly coordinates)",
            ),
        ],
    );
    let grouped = MainAreaDna::derive_regulatory_feature_grouping(
        &feature,
        "enhancer: H3K4me1 hESC enhancer chr1:3600129-3600889 (GRCh37/hg19 assembly coordinates)",
    )
    .expect("expected regulatory grouping");
    assert_eq!(grouped.primary_key, "enhancer");
    assert_eq!(grouped.secondary_label.as_deref(), Some("H3K4me1"));
    assert!(
        !grouped
            .display_label
            .to_ascii_lowercase()
            .starts_with("enhancer")
    );
    assert!(grouped.display_label.contains("chr1:"));
}

#[test]
fn derive_regulatory_feature_grouping_uses_active_region_secondary_group() {
    let feature = make_feature(
        "regulatory",
        vec![
            ("regulatory_class", "silencer"),
            ("note", "active region_65"),
        ],
    );
    let grouped =
        MainAreaDna::derive_regulatory_feature_grouping(&feature, "silencer: active region_65")
            .expect("expected regulatory grouping");
    assert_eq!(grouped.primary_key, "silencer");
    assert_eq!(grouped.secondary_key.as_deref(), Some("active_region"));
    assert_eq!(grouped.secondary_label.as_deref(), Some("active region"));
    assert!(
        !grouped
            .display_label
            .to_ascii_lowercase()
            .starts_with("active region")
    );
}

#[test]
fn derive_regulatory_feature_grouping_accepts_active_region_colon_prefix_variant() {
    let feature = make_feature(
        "regulatory",
        vec![
            ("regulatory_class", "silencer"),
            ("note", "active region: 122"),
        ],
    );
    let grouped =
        MainAreaDna::derive_regulatory_feature_grouping(&feature, "silencer: active region: 122")
            .expect("expected active-region grouping");
    assert_eq!(grouped.primary_key, "silencer");
    assert_eq!(grouped.secondary_key.as_deref(), Some("active_region"));
    assert_eq!(grouped.secondary_label.as_deref(), Some("active region"));
    assert_eq!(grouped.display_label, "122");
}

#[test]
fn derive_regulatory_feature_grouping_groups_enhancers_by_non_histone_marker() {
    let feature = make_feature(
        "regulatory",
        vec![
            ("regulatory_class", "enhancer"),
            (
                "note",
                "CTCF-bound enhancer chr1:3650019-3650807 (GRCh37/hg19 assembly coordinates)",
            ),
        ],
    );
    let grouped = MainAreaDna::derive_regulatory_feature_grouping(
        &feature,
        "enhancer: CTCF-bound enhancer chr1:3650019-3650807 (GRCh37/hg19 assembly coordinates)",
    )
    .expect("expected marker grouping");
    assert_eq!(grouped.primary_key, "enhancer");
    assert_eq!(grouped.secondary_label.as_deref(), Some("CTCF"));
    assert_eq!(grouped.secondary_key.as_deref(), Some("marker:ctcf"));
    assert!(
        grouped
            .display_label
            .to_ascii_lowercase()
            .starts_with("bound enhancer chr1:")
    );
}

#[test]
fn derive_regulatory_feature_grouping_falls_back_to_label_prefix_when_class_missing() {
    let feature = make_feature(
        "regulatory",
        vec![(
            "note",
            "fragment chr1:3596796-3596963 (GRCh37/hg19 assembly coordinates)",
        )],
    );
    let grouped = MainAreaDna::derive_regulatory_feature_grouping(
        &feature,
        "silencer: fragment chr1:3596796-3596963 (GRCh37/hg19 assembly coordinates)",
    )
    .expect("expected fallback grouping");
    assert_eq!(grouped.primary_key, "silencer");
    assert!(grouped.secondary_key.is_none());
    assert!(
        !grouped
            .display_label
            .to_ascii_lowercase()
            .starts_with("silencer")
    );
}

#[test]
fn derive_regulatory_feature_grouping_routes_non_enhancer_silencer_classes_to_other() {
    let feature = make_feature(
        "regulatory",
        vec![
            ("regulatory_class", "promoter"),
            ("note", "promoter: TATA-rich region chr1:3650019-3650101"),
        ],
    );
    let grouped = MainAreaDna::derive_regulatory_feature_grouping(
        &feature,
        "promoter: TATA-rich region chr1:3650019-3650101",
    )
    .expect("expected other-group routing");
    assert_eq!(grouped.primary_key, "other");
    assert_eq!(grouped.primary_label, "other");
    assert!(grouped.secondary_key.is_none());
    assert!(
        grouped
            .display_label
            .to_ascii_lowercase()
            .starts_with("promoter")
    );
}

#[test]
fn derive_regulatory_feature_grouping_routes_unclassified_labels_to_other() {
    let feature = make_feature("regulatory", vec![("note", "candidate boundary region")]);
    let grouped =
        MainAreaDna::derive_regulatory_feature_grouping(&feature, "candidate boundary region")
            .expect("expected other-group routing");
    assert_eq!(grouped.primary_key, "other");
    assert_eq!(grouped.primary_label, "other");
    assert!(grouped.secondary_key.is_none());
}

#[test]
fn feature_tree_subgroup_label_groups_mrna_by_gene() {
    let feature = make_feature(
        "mRNA",
        vec![
            ("label", "NM_001126112.3"),
            ("gene", "TP73"),
            ("transcript_id", "NM_001126112.3"),
        ],
    );
    assert_eq!(
        MainAreaDna::feature_tree_subgroup_label(
            &feature,
            "NM_001126112.3",
            super::FeatureTreeGroupingMode::Auto
        ),
        Some("TP73".to_string())
    );
}

#[test]
fn feature_tree_subgroup_label_groups_rmsk_repeats_by_class_and_family() {
    let feature = make_feature(
        "repeat_region",
        vec![
            ("repName", "L1PA2"),
            ("repClass", "LINE"),
            ("repFamily", "L1"),
        ],
    );

    assert_eq!(
        MainAreaDna::feature_tree_subgroup_label(
            &feature,
            "L1PA2 (LINE / L1)",
            super::FeatureTreeGroupingMode::Always,
        ),
        Some("LINE / L1".to_string())
    );
    assert!(MainAreaDna::feature_tree_matches_filter(
        &feature,
        "repeat_class:line repfamily:l1",
        "repeat_region",
        "L1PA2 (LINE / L1)",
        "1..10"
    ));
}

#[test]
fn seed_anchored_promoter_from_forward_mrna_feature_uses_start_and_upstream() {
    let mut dna = DNAsequence::from_sequence("A".repeat(200).as_str()).expect("sequence");
    dna.features_mut().push(Feature {
        kind: "mRNA".into(),
        location: Location::simple_range(10, 40),
        qualifiers: vec![("gene".into(), Some("TP73".to_string()))],
    });
    let mut area = MainAreaDna::new(dna, None, None);

    area.seed_anchored_promoter_from_feature_id(0);

    assert!(area.anchored_mode_feature);
    assert_eq!(area.anchored_feature_kind, "mRNA");
    assert_eq!(area.anchored_feature_label, "TP73");
    assert!(area.anchored_feature_boundary_start);
    assert!(area.anchored_direction_upstream);
    assert_eq!(area.anchored_output_prefix, "promoter_tp73");
}

#[test]
fn seed_anchored_promoter_from_reverse_mrna_feature_uses_end_and_downstream() {
    let mut dna = DNAsequence::from_sequence("A".repeat(200).as_str()).expect("sequence");
    dna.features_mut().push(Feature {
        kind: "mRNA".into(),
        location: Location::Complement(Box::new(Location::simple_range(10, 40))),
        qualifiers: vec![("gene".into(), Some("TP73".to_string()))],
    });
    let mut area = MainAreaDna::new(dna, None, None);

    area.seed_anchored_promoter_from_feature_id(0);

    assert_eq!(area.anchored_feature_kind, "mRNA");
    assert_eq!(area.anchored_feature_label, "TP73");
    assert!(!area.anchored_feature_boundary_start);
    assert!(!area.anchored_direction_upstream);
    assert_eq!(area.anchored_output_prefix, "promoter_tp73");
}

#[test]
fn refresh_from_engine_sequence_state_reloads_open_sequence() {
    let initial_dna = DNAsequence::from_sequence("AAAA").expect("sequence");
    let mut updated_dna = DNAsequence::from_sequence("AAAA").expect("sequence");
    updated_dna
        .features_mut()
        .push(make_feature("gene", vec![("label", "TP53")]));

    let mut state = ProjectState::default();
    state.sequences.insert("seq1".to_string(), updated_dna);
    let engine = Arc::new(RwLock::new(GentleEngine::from_state(state)));
    let mut area = MainAreaDna::new(initial_dna, Some("seq1".to_string()), Some(engine));

    area.refresh_from_engine_sequence_state();

    let dna = area.dna().read().expect("DNA lock poisoned");
    assert_eq!(dna.features().len(), 1);
}

#[test]
fn linear_sequence_window_hides_text_panel_by_default() {
    let dna = DNAsequence::from_sequence("AAAA").expect("sequence");
    let area = MainAreaDna::new(dna, None, None);

    assert!(!area.show_sequence);
}

#[test]
fn circular_sequence_window_keeps_text_panel_by_default() {
    let mut dna = DNAsequence::from_sequence("AAAA").expect("sequence");
    dna.set_circular(true);
    let area = MainAreaDna::new(dna, None, None);

    assert!(area.show_sequence);
}

#[test]
fn engine_backed_linear_sequence_window_uses_linear_text_panel_default() {
    let dna = DNAsequence::from_sequence("AAAA").expect("sequence");
    let mut state = ProjectState::default();
    state.sequences.insert("seq1".to_string(), dna.clone());
    let engine = Arc::new(RwLock::new(GentleEngine::from_state(state)));
    let area = MainAreaDna::new(dna, Some("seq1".to_string()), Some(engine));

    assert!(!area.show_sequence);
}

#[test]
fn engine_backed_circular_sequence_window_uses_circular_text_panel_default() {
    let mut dna = DNAsequence::from_sequence("AAAA").expect("sequence");
    dna.set_circular(true);
    let mut state = ProjectState::default();
    state.sequences.insert("seq1".to_string(), dna.clone());
    let engine = Arc::new(RwLock::new(GentleEngine::from_state(state)));
    let area = MainAreaDna::new(dna, Some("seq1".to_string()), Some(engine));

    assert!(area.show_sequence);
}

#[test]
fn compact_lane_layout_hides_sequence_panel_without_changing_shared_display_default() {
    let dna = DNAsequence::from_sequence("AAAA").expect("sequence");
    let mut state = ProjectState::default();
    state.sequences.insert("seq1".to_string(), dna.clone());
    state.display.show_sequence_panel = true;
    state.display.show_map_panel = true;
    let engine = Arc::new(RwLock::new(GentleEngine::from_state(state)));
    let mut area = MainAreaDna::new(dna, Some("seq1".to_string()), Some(engine.clone()));

    area.enable_compact_lane_layout();
    area.refresh_from_engine_settings();

    assert!(!area.show_sequence);
    assert!(area.show_map);
    assert!(
        engine
            .read()
            .expect("engine lock")
            .state()
            .display
            .show_sequence_panel,
        "compact lane windows should not flip the shared display default"
    );
}

#[test]
fn replace_active_dna_marks_layout_dirty_and_expands_full_view_on_growth() {
    let initial_dna = DNAsequence::from_sequence("A".repeat(100).as_str()).expect("sequence");
    let mut area = MainAreaDna::new(initial_dna, None, None);
    area.set_linear_viewport(0, 100);

    let grown_dna = DNAsequence::from_sequence("A".repeat(180).as_str()).expect("sequence");
    area.replace_active_dna(grown_dna, true);

    let (start, span, seq_len) = area.current_linear_viewport();
    assert_eq!(start, 0);
    assert_eq!(span, 180);
    assert_eq!(seq_len, 180);
    let display = area.dna_display.read().expect("display lock");
    assert!(display.update_layout().update_map_dna());
    assert!(display.update_layout().update_map_sequence());
}

#[test]
fn replace_active_dna_preserves_non_full_linear_viewport_on_growth() {
    let initial_dna = DNAsequence::from_sequence("A".repeat(200).as_str()).expect("sequence");
    let mut area = MainAreaDna::new(initial_dna, None, None);
    area.set_linear_viewport(40, 60);

    let grown_dna = DNAsequence::from_sequence("A".repeat(320).as_str()).expect("sequence");
    area.replace_active_dna(grown_dna, true);

    let (start, span, seq_len) = area.current_linear_viewport();
    assert_eq!(start, 40);
    assert_eq!(span, 60);
    assert_eq!(seq_len, 320);
}

#[test]
fn replace_active_dna_limits_initial_linear_view_after_circular_topology_switch() {
    let mut initial_dna =
        DNAsequence::from_sequence("A".repeat(120_000).as_str()).expect("sequence");
    initial_dna.set_circular(true);
    let mut area = MainAreaDna::new(initial_dna, None, None);

    let mut linear_dna =
        DNAsequence::from_sequence("A".repeat(120_000).as_str()).expect("sequence");
    linear_dna.set_circular(false);
    area.replace_active_dna(linear_dna, true);

    let (start, span, seq_len) = area.current_linear_viewport();
    assert_eq!(start, 0);
    assert_eq!(span, LINEAR_TOPOLOGY_SWITCH_MAX_INITIAL_SPAN_BP);
    assert_eq!(seq_len, 120_000);
    assert!(!area.map_dna.is_circular());
}

#[test]
fn replace_active_dna_invalidates_feature_tree_cache() {
    let mut initial_dna = DNAsequence::from_sequence("A".repeat(100).as_str()).expect("sequence");
    initial_dna
        .features_mut()
        .push(make_feature("gene", vec![("label", "TP53")]));
    let mut area = MainAreaDna::new(initial_dna, None, None);

    area.ensure_feature_tree_cache_current(None);
    assert!(area.feature_tree_cache.is_some());

    let mut replacement_dna =
        DNAsequence::from_sequence("A".repeat(120).as_str()).expect("sequence");
    replacement_dna
        .features_mut()
        .push(make_feature("gene", vec![("label", "TP73")]));
    area.replace_active_dna(replacement_dna, true);

    assert!(area.feature_tree_cache.is_none());
}

#[test]
fn replace_active_dna_invalidates_transient_genomic_motif_evidence() {
    let initial_dna = DNAsequence::from_sequence("ACGTACGT").expect("sequence");
    let mut area = MainAreaDna::new(initial_dna, Some("initial".to_string()), None);
    area.cached_genomic_motif_evidence = Some(GenomicMotifEvidenceReport::default());

    area.replace_active_dna(
        DNAsequence::from_sequence("TGCATGCA").expect("replacement sequence"),
        true,
    );

    assert!(area.cached_genomic_motif_evidence.is_none());
}

#[test]
fn feature_tree_cache_rebuilds_when_filter_changes() {
    let mut dna = DNAsequence::from_sequence("A".repeat(100).as_str()).expect("sequence");
    dna.features_mut()
        .push(make_feature("gene", vec![("label", "TP53")]));
    dna.features_mut().push(make_feature(
        "mRNA",
        vec![("gene", "TP53"), ("label", "TP53-201")],
    ));
    let mut area = MainAreaDna::new(dna, None, None);

    area.ensure_feature_tree_cache_current(None);
    let initial_entry_count: usize = area
        .feature_tree_cache
        .as_ref()
        .expect("feature tree cache")
        .model
        .groups
        .iter()
        .map(|group| group.entries.len())
        .sum();
    assert_eq!(initial_entry_count, 2);

    area.feature_tree_filter = "label:missing".to_string();
    area.ensure_feature_tree_cache_current(None);

    let cache = area
        .feature_tree_cache
        .as_ref()
        .expect("feature tree cache after filter change");
    assert_eq!(cache.key.feature_filter_text, "label:missing");
    assert_eq!(cache.model.filter_total_count, 2);
    assert_eq!(cache.model.filter_matched_count, 0);
    assert!(cache.model.groups.is_empty());
}

// Hand-crafted synthetic geometry; no external annotation or biological claim.
fn feature_tree_pan_fixture() -> MainAreaDna {
    let mut dna = DNAsequence::from_sequence(&"ACGT".repeat(50)).unwrap();
    dna.features_mut().push(make_feature("source", vec![]));
    for reverse in [false, true] {
        let mut transcript =
            make_feature("mRNA", vec![("gene", "synthetic"), ("label", "isoform")]);
        let exons = Location::Join(vec![
            Location::simple_range(10, 20),
            Location::simple_range(80, 100),
        ]);
        transcript.location = if reverse {
            Location::Complement(Box::new(exons))
        } else {
            exons
        };
        dna.features_mut().push(transcript);
    }
    for start in [10, 80] {
        for (kind, qualifiers) in [
            (
                "regulatory",
                vec![
                    ("regulatory_class", "enhancer"),
                    ("note", "H3K4me1 active enhancer"),
                ],
            ),
            (
                "regulatory",
                vec![("regulatory_class", "silencer"), ("label", "silencer")],
            ),
            (
                "repeat_region",
                vec![("repClass", "LINE"), ("repFamily", "L1")],
            ),
            (
                "track",
                vec![
                    ("gentle_generated", "genome_bed_track"),
                    ("gentle_track_name", "synthetic"),
                ],
            ),
            (
                "track",
                vec![
                    ("gentle_generated", "microarray_track_projection"),
                    ("gentle_track_source", "Array"),
                ],
            ),
            ("CDS", vec![("label", "coding")]),
            ("gene", vec![("gene", "synthetic")]),
            ("TFBS", vec![("label", "synthetic motif")]),
        ] {
            let mut feature = make_feature(kind, qualifiers);
            feature.location = Location::simple_range(start, start + 10);
            dna.features_mut().push(feature);
        }
    }
    let area = MainAreaDna::new(dna, None, None);
    {
        let mut display = area.dna_display.write().unwrap();
        display.set_show_mrna_features(true);
        display.set_show_cds_features(true);
        display.set_show_gene_features(true);
        display.set_show_contextual_transcript_features(true);
        display.set_show_repeat_features(true);
        display.set_show_array_features(true);
        display.set_show_tfbs(true);
    }
    area
}

fn assert_feature_tree_matches_full_rebuild(area: &MainAreaDna, viewport: Option<(usize, usize)>) {
    let expected = area.build_feature_tree_model(&area.current_feature_tree_cache_key(), viewport);
    let cache = area.feature_tree_cache.as_ref().unwrap();
    assert_eq!(cache.viewport, viewport);
    assert_eq!(cache.model, expected);
    assert_eq!(
        MainAreaDna::feature_tree_layer_summary(&cache.model),
        MainAreaDna::feature_tree_layer_summary(&expected),
    );
}

#[test]
fn feature_tree_pan_recounts_every_group_like_full_rebuild_without_changing_content() {
    let mut area = feature_tree_pan_fixture();
    let before = serde_json::to_value(&*area.dna.read().unwrap()).unwrap();
    for grouping in [
        super::FeatureTreeGroupingMode::Off,
        super::FeatureTreeGroupingMode::Auto,
        super::FeatureTreeGroupingMode::Always,
    ] {
        area.feature_tree_grouping_mode = grouping;
        for filter in ["", "kind:mrna", "regulatory", "track", "label:absent"] {
            area.feature_tree_filter = filter.to_string();
            area.ensure_feature_tree_cache_current(None);
            let builds = area.feature_tree_cache_misses;
            for viewport in [
                Some((0, 10)),
                Some((10, 11)),
                Some((20, 80)),
                Some((80, 81)),
                Some((100, 200)),
                None,
            ] {
                area.ensure_feature_tree_cache_current(viewport);
                assert_feature_tree_matches_full_rebuild(&area, viewport);
                assert_eq!(area.feature_tree_cache_misses, builds);
                let updates = area.feature_tree_viewport_updates;
                area.ensure_feature_tree_cache_current(viewport);
                assert_eq!(area.feature_tree_viewport_updates, updates);
            }
        }
    }
    assert_eq!(
        serde_json::to_value(&*area.dna.read().unwrap()).unwrap(),
        before
    );
}

#[test]
fn feature_tree_pan_keeps_both_strand_introns_and_half_open_edges_invisible() {
    let mut area = feature_tree_pan_fixture();
    area.feature_tree_grouping_mode = super::FeatureTreeGroupingMode::Always;
    area.feature_tree_filter = "kind:mrna".to_string();
    for (viewport, expected) in [
        (None, 2),
        (Some((20, 80)), 0),
        (Some((19, 20)), 2),
        (Some((80, 81)), 2),
        (Some((100, 110)), 0),
        (None, 2),
    ] {
        area.ensure_feature_tree_cache_current(viewport);
        let model = &area.feature_tree_cache.as_ref().unwrap().model;
        let group = model
            .groups
            .iter()
            .find(|group| group.kind.eq_ignore_ascii_case("mrna"))
            .unwrap();
        assert_eq!(group.entries.len(), 2);
        assert_eq!(group.visible_count, expected);
        assert_eq!(group.grouped_entries[0].visible_count, expected);
        assert_eq!(
            group
                .entries
                .iter()
                .filter(|entry| entry.visible_in_view)
                .count(),
            expected
        );
    }
    assert_eq!(area.feature_tree_cache_misses, 1);
}

#[test]
fn feature_tree_pan_rebuilds_on_annotation_settings_and_topology_changes() {
    let mut area = feature_tree_pan_fixture();
    let viewport = Some((10, 20));
    area.ensure_feature_tree_cache_current(viewport);
    let changes: &[fn(&mut MainAreaDna)] = &[
        |area| {
            area.dna.write().unwrap().features_mut()[1].location = Location::simple_range(110, 130)
        },
        |area| {
            area.dna.write().unwrap().features_mut()[2]
                .qualifiers
                .push(("transcript_id".into(), Some("synthetic-renamed".into())))
        },
        |area| area.dna.write().unwrap().features_mut().swap(1, 2),
        |area| area.dna.write().unwrap().set_circular(true),
        |area| {
            area.dna_display
                .write()
                .unwrap()
                .set_show_mrna_features(false)
        },
        |area| {
            area.dna_display
                .write()
                .unwrap()
                .set_show_cds_features(false)
        },
        |area| {
            area.dna_display
                .write()
                .unwrap()
                .set_show_gene_features(false)
        },
        |area| {
            area.dna_display
                .write()
                .unwrap()
                .set_show_repeat_features(false)
        },
        |area| {
            area.dna_display
                .write()
                .unwrap()
                .set_show_array_features(false)
        },
        |area| {
            area.dna_display
                .write()
                .unwrap()
                .set_show_contextual_transcript_features(false)
        },
        |area| area.dna_display.write().unwrap().set_show_tfbs(false),
        |area| {
            let mut display = area.dna_display.write().unwrap();
            let mut criteria = display.tfbs_display_criteria();
            criteria.min_llr_bits += 1.0;
            display.set_tfbs_display_criteria(criteria);
        },
        |area| {
            let mut display = area.dna_display.write().unwrap();
            let mut criteria = display.vcf_display_criteria();
            criteria.pass_only = !criteria.pass_only;
            display.set_vcf_display_criteria(criteria);
        },
        |area| {
            area.dna_display
                .write()
                .unwrap()
                .set_feature_kind_visible("regulatory", false)
        },
        |area| area.feature_tree_grouping_mode = super::FeatureTreeGroupingMode::Always,
        |area| area.feature_tree_filter = "kind:track".to_string(),
    ];
    for change in changes {
        let builds = area.feature_tree_cache_misses;
        change(&mut area);
        area.ensure_feature_tree_cache_current(viewport);
        assert_eq!(area.feature_tree_cache_misses, builds + 1);
        assert_feature_tree_matches_full_rebuild(&area, viewport);
        area.ensure_feature_tree_cache_current(Some((80, 81)));
        assert_eq!(area.feature_tree_cache_misses, builds + 1);
        assert_feature_tree_matches_full_rebuild(&area, Some((80, 81)));
    }
}

#[test]
fn ensure_local_restriction_site_catalog_current_invalidates_feature_tree_cache() {
    let dna = restriction_ready_dna("GAATTCGAATTC");
    let mut area = MainAreaDna::new(dna, None, None);

    area.ensure_feature_tree_cache_current(None);
    assert!(area.feature_tree_cache.is_some());

    area.ensure_local_restriction_site_catalog_current();

    assert!(area.feature_tree_cache.is_none());
}

#[test]
fn feature_multi_select_toggle_adds_and_removes_ids() {
    let mut dna = DNAsequence::from_sequence("A".repeat(200).as_str()).expect("sequence");
    dna.features_mut()
        .push(make_feature("gene", vec![("label", "gene_1")]));
    dna.features_mut()
        .push(make_feature("gene", vec![("label", "gene_2")]));
    let mut area = MainAreaDna::new(dna, None, None);

    area.focus_feature(0);
    area.toggle_feature_multi_select(1);
    assert_eq!(
        area.multi_selected_feature_ids,
        BTreeSet::from([0usize, 1usize])
    );
    assert_eq!(area.get_selected_feature_id(), Some(1));

    area.toggle_feature_multi_select(1);
    assert_eq!(area.multi_selected_feature_ids, BTreeSet::from([0usize]));
    assert_eq!(area.get_selected_feature_id(), Some(0));
}

#[test]
fn project_search_focus_selects_the_exact_annotation_without_persisting_display() {
    let mut dna = DNAsequence::from_sequence(&"ACGT".repeat(100)).unwrap();
    let feature = Feature {
        kind: "misc_feature".into(),
        location: Location::simple_range(290, 315),
        qualifiers: vec![("label".into(), Some("synthetic marker".into()))],
    };
    let sha256 = crate::feature_location::feature_fingerprint_sha256(&feature).unwrap();
    dna.features_mut().push(feature);
    let mut state = ProjectState::default();
    state.sequences.insert("map".into(), dna.clone());
    let engine = Arc::new(RwLock::new(GentleEngine::from_state(state)));
    let mut area = MainAreaDna::new(dna, Some("map".into()), Some(engine.clone()));
    area.set_linear_viewport(0, 40);
    let before = serde_json::to_value(engine.read().unwrap().state()).unwrap();

    assert!(area.focus_project_search_feature(0, "sha256:stale").is_err());
    assert_eq!(area.get_selected_feature_id(), None);
    area.focus_project_search_feature(0, &sha256).unwrap();
    assert_eq!(area.get_selected_feature_id(), Some(0));
    assert_eq!(area.pending_feature_tree_scroll_to, Some(0));
    assert_eq!(area.pending_linear_vertical_fit_feature_id, None);
    assert_eq!(area.current_linear_viewport(), (282, 40, 400));
    assert_eq!(
        serde_json::to_value(engine.read().unwrap().state()).unwrap(),
        before
    );
}

#[test]
fn feature_multi_select_toggle_clears_when_last_feature_is_removed() {
    let mut dna = DNAsequence::from_sequence("A".repeat(120).as_str()).expect("sequence");
    dna.features_mut()
        .push(make_feature("gene", vec![("label", "gene_1")]));
    let mut area = MainAreaDna::new(dna, None, None);

    area.focus_feature(0);
    area.toggle_feature_multi_select(0);
    assert!(area.multi_selected_feature_ids.is_empty());
    assert_eq!(area.get_selected_feature_id(), None);
    assert_eq!(area.focused_feature_id, None);
}

#[test]
fn clear_multi_select_keeps_primary_feature_selected() {
    let mut dna = DNAsequence::from_sequence("A".repeat(240).as_str()).expect("sequence");
    dna.features_mut()
        .push(make_feature("gene", vec![("label", "gene_1")]));
    dna.features_mut()
        .push(make_feature("gene", vec![("label", "gene_2")]));
    dna.features_mut()
        .push(make_feature("gene", vec![("label", "gene_3")]));
    let mut area = MainAreaDna::new(dna, None, None);

    area.focus_feature(0);
    area.toggle_feature_multi_select(1);
    area.toggle_feature_multi_select(2);
    assert_eq!(
        area.multi_selected_feature_ids,
        BTreeSet::from([0usize, 1usize, 2usize])
    );
    assert_eq!(area.focused_feature_id, Some(2));

    area.clear_multi_select_keep_primary();
    assert_eq!(area.multi_selected_feature_ids, BTreeSet::from([2usize]));
    assert_eq!(area.focused_feature_id, Some(2));
    assert_eq!(area.get_selected_feature_id(), Some(2));
}

#[test]
fn linear_base_status_and_auto_hide_follow_shared_adaptive_routing() {
    let dna = DNAsequence::from_sequence("A".repeat(5000).as_str()).expect("sequence");
    let mut area = MainAreaDna::new(dna, None, None);
    area.last_linear_map_width_px = 1000.0;
    area.show_map = true;
    area.show_sequence = true;
    {
        let mut display = area.dna_display.write().expect("display lock");
        display.set_linear_viewport(0, 300);
        display.set_linear_sequence_helical_letters_enabled(true);
        display
            .set_linear_sequence_letter_layout_mode(LinearSequenceLetterLayoutMode::AutoAdaptive);
        display.set_auto_hide_sequence_panel_when_linear_bases_visible(true);
    }

    let decision = area.linear_base_routing_decision();
    assert_eq!(decision.route_policy, LinearBaseRoutePolicy::Auto);
    assert_ne!(decision.active_mode, LinearBaseRenderMode::Off);
    assert!(area.linear_map_sequence_bases_visible());
    assert!(area.should_auto_hide_sequence_panel());
}

#[test]
fn linear_base_visibility_flag_prevents_auto_hide_sequence_panel() {
    let dna = DNAsequence::from_sequence("A".repeat(5000).as_str()).expect("sequence");
    let mut area = MainAreaDna::new(dna, None, None);
    area.last_linear_map_width_px = 1000.0;
    area.show_map = true;
    area.show_sequence = true;
    {
        let mut display = area.dna_display.write().expect("display lock");
        display.set_linear_viewport(0, 300);
        display.set_linear_show_sequence_bases(false);
        display.set_linear_sequence_helical_letters_enabled(true);
        display
            .set_linear_sequence_letter_layout_mode(LinearSequenceLetterLayoutMode::AutoAdaptive);
        display.set_auto_hide_sequence_panel_when_linear_bases_visible(true);
    }

    let decision = area.linear_base_routing_decision();
    assert_eq!(decision.active_mode, LinearBaseRenderMode::Off);
    assert!(decision.decision_reason.contains("disabled"));
    assert!(!area.linear_map_sequence_bases_visible());
    assert!(!area.should_auto_hide_sequence_panel());
}

#[test]
fn sequence_panel_layout_config_keeps_visible_panel_resizable() {
    let config = MainAreaDna::sequence_panel_layout_config(800.0, true);
    assert!(config.resizable);
    assert_eq!(config.exact_height_px, None);
    assert_eq!(config.default_height_px, 400.0);
    assert_eq!(config.min_height_px, 200.0);
    assert_eq!(config.max_height_px, 400.0);
}

#[test]
fn sequence_panel_layout_config_collapses_hidden_panel() {
    let config = MainAreaDna::sequence_panel_layout_config(800.0, false);
    assert!(!config.resizable);
    assert_eq!(config.exact_height_px, Some(0.0));
    assert_eq!(config.default_height_px, 0.0);
    assert_eq!(config.min_height_px, 0.0);
    assert_eq!(config.max_height_px, 0.0);
}

#[test]
fn linear_base_auto_hide_uses_width_cache_fallback() {
    let dna = DNAsequence::from_sequence("A".repeat(5000).as_str()).expect("sequence");
    let mut area = MainAreaDna::new(dna, None, None);
    area.last_linear_map_width_px = 0.0;
    area.show_map = true;
    area.show_sequence = true;
    {
        let mut display = area.dna_display.write().expect("display lock");
        display.set_linear_viewport(0, 3000);
        display.set_linear_sequence_helical_letters_enabled(true);
        display
            .set_linear_sequence_letter_layout_mode(LinearSequenceLetterLayoutMode::AutoAdaptive);
        display.set_auto_hide_sequence_panel_when_linear_bases_visible(true);
    }

    let decision = area.linear_base_routing_decision();
    assert_eq!(decision.active_mode, LinearBaseRenderMode::Off);
    assert!(!area.linear_map_sequence_bases_visible());
    assert!(!area.should_auto_hide_sequence_panel());
}

#[test]
fn linear_vertical_pan_is_independent_from_horizontal_viewport() {
    let dna = DNAsequence::from_sequence("A".repeat(5000).as_str()).expect("sequence");
    let area = MainAreaDna::new(dna, None, None);
    area.set_linear_viewport(120, 640);
    area.pan_linear_vertical_viewport(72.0);

    let (start, span, _) = area.current_linear_viewport();
    assert_eq!(start, 120);
    assert_eq!(span, 640);
    assert!((area.current_linear_vertical_offset_px() - 72.0).abs() < 0.001);
}

#[test]
fn linear_vertical_pan_offset_is_clamped() {
    let dna = DNAsequence::from_sequence("A".repeat(400).as_str()).expect("sequence");
    let area = MainAreaDna::new(dna, None, None);
    area.set_linear_vertical_offset_px(50_000.0);
    assert_eq!(area.current_linear_vertical_offset_px(), 10_000.0);
    area.set_linear_vertical_offset_px(-50_000.0);
    assert_eq!(area.current_linear_vertical_offset_px(), -10_000.0);
}

#[test]
fn linear_vertical_fit_delta_centers_content_with_margin() {
    let delta = MainAreaDna::linear_vertical_fit_delta(0.0, 400.0, 80.0, 240.0, 20.0);
    // Viewport center is 200.0, content center is 160.0.
    assert!((delta - 40.0).abs() < 0.001);
}

#[test]
fn linear_vertical_fit_delta_rejects_invalid_ranges() {
    assert_eq!(
        MainAreaDna::linear_vertical_fit_delta(0.0, 0.0, 10.0, 20.0, 10.0),
        0.0
    );
    assert_eq!(
        MainAreaDna::linear_vertical_fit_delta(0.0, 200.0, 20.0, 10.0, 10.0),
        0.0
    );
}

#[test]
fn linear_vertical_fit_delta_clamp_limits_extreme_pan() {
    assert_eq!(
        MainAreaDna::clamp_linear_vertical_fit_delta(12_000.0, 0.0, 400.0),
        800.0
    );
    assert_eq!(
        MainAreaDna::clamp_linear_vertical_fit_delta(-12_000.0, 0.0, 400.0),
        -800.0
    );
}

#[test]
fn view_svg_exports_omit_build_diagnostics() {
    let dna = DNAsequence::from_sequence(&"ACGT".repeat(50)).expect("synthetic sequence");
    let mut state = ProjectState::default();
    state
        .sequences
        .insert("profile_parity".to_string(), dna.clone());
    let engine = Arc::new(RwLock::new(GentleEngine::from_state(state)));
    let mut area = MainAreaDna::new(dna, Some("profile_parity".to_string()), Some(engine));
    area.primary_map_mode = PrimaryMapMode::Standard;
    area.show_map = true;
    area.show_sequence = true;
    area.last_linear_map_width_px = 1280.0;
    area.set_linear_viewport(0, 200);

    for profile in [
        ViewSvgExportProfile::Screen,
        ViewSvgExportProfile::WideContext,
        ViewSvgExportProfile::PrintA3Landscape,
    ] {
        let svg = area
            .compose_active_view_svg(profile)
            .expect("compose view SVG");
        assert!(svg.contains("profile_parity"));
        assert!(svg.contains("map=linear"));
        assert!(svg.contains("linear view 1..200"));
        assert!(svg.contains("GENtle view export"));
        assert!(!svg.contains("debug tiers"), "{}", profile.label());
        assert!(!svg.contains("standard&lt;="), "{}", profile.label());
        assert_eq!(
            svg,
            area.compose_active_view_svg(profile)
                .expect("repeat export")
        );
    }
}

#[test]
fn view_svg_export_profiles_scale_canvas_and_context() {
    let screen =
        MainAreaDna::view_svg_export_layout(ViewSvgExportProfile::Screen, 1280.0, true, true);
    let wide =
        MainAreaDna::view_svg_export_layout(ViewSvgExportProfile::WideContext, 1280.0, true, true);
    let print = MainAreaDna::view_svg_export_layout(
        ViewSvgExportProfile::PrintA3Landscape,
        1280.0,
        true,
        true,
    );

    assert!(wide.canvas_width_px > screen.canvas_width_px);
    assert!(print.canvas_width_px > wide.canvas_width_px);
    assert!(wide.viewport_span_multiplier > screen.viewport_span_multiplier);
    assert!(print.viewport_span_multiplier > wide.viewport_span_multiplier);
    assert_eq!(print.print_size_mm, Some((420.0, 297.0)));
}

#[test]
fn expand_linear_export_window_expands_and_clamps_to_bounds() {
    assert_eq!(
        MainAreaDna::expand_linear_export_window(100, 200, 1000, 2.0),
        (0, 400)
    );
    assert_eq!(
        MainAreaDna::expand_linear_export_window(850, 200, 1000, 2.0),
        (600, 400)
    );
    assert_eq!(
        MainAreaDna::expand_linear_export_window(10, 0, 0, 4.0),
        (0, 0)
    );
}

#[test]
fn splicing_expert_viewport_id_is_stable_and_feature_scoped() {
    let baseline = MainAreaDna::splicing_expert_viewport_id("seq1", 7);
    assert_eq!(
        baseline,
        MainAreaDna::splicing_expert_viewport_id("seq1", 7)
    );
    assert_ne!(
        baseline,
        MainAreaDna::splicing_expert_viewport_id("seq1", 8)
    );
    assert_ne!(
        baseline,
        MainAreaDna::splicing_expert_viewport_id("seq2", 7)
    );
}

#[test]
fn splicing_expert_window_content_is_wider_than_default_viewport() {
    let default_size = MainAreaDna::splicing_expert_window_default_size();
    let min_size = MainAreaDna::splicing_expert_window_min_size();
    let content_min_size = MainAreaDna::splicing_expert_window_content_min_size();
    assert!(default_size.x < content_min_size.x);
    assert!(min_size.x < content_min_size.x);
    assert!(default_size.x >= min_size.x);
}

#[test]
fn splicing_isoform_evidence_request_normalizes_gui_source_lists() {
    let dna = DNAsequence::from_sequence("ACGT").expect("sequence");
    let mut area = MainAreaDna::new(dna, Some("seq1".to_string()), None);
    assert!(area.splicing_isoform_evidence_request().is_err());

    area.splicing_isoform_evidence_panel_id = " patz1_panel ".to_string();
    area.splicing_isoform_evidence_annotation_release = " Ensembl 116 ".to_string();
    area.splicing_isoform_evidence_rna_report_ids = "rna-b, rna-a\nrna-b".to_string();
    area.splicing_isoform_evidence_qpcr_report_ids = "qpcr-1".to_string();
    area.splicing_isoform_evidence_probe_paths = "b.json,a.json".to_string();
    area.splicing_isoform_evidence_cdna_est_paths = "support.json".to_string();
    area.splicing_isoform_evidence_expression_path = " expression.tsv ".to_string();
    area.splicing_isoform_evidence_occupancy_tracks = "SAOS-2 TA,SAOS-2 DN\nSAOS-2 TA".to_string();

    let request = area
        .splicing_isoform_evidence_request()
        .expect("GUI request");
    assert_eq!(request.panel_id, "patz1_panel");
    assert_eq!(request.annotation_release.as_deref(), Some("Ensembl 116"));
    assert_eq!(request.rna_read_report_ids, vec!["rna-a", "rna-b"]);
    assert_eq!(request.qpcr_report_ids, vec!["qpcr-1"]);
    assert_eq!(request.probe_evidence_paths, vec!["a.json", "b.json"]);
    assert_eq!(request.cdna_est_resource_paths, vec!["support.json"]);
    assert_eq!(
        request.expression_tsv_path.as_deref(),
        Some("expression.tsv")
    );
    assert_eq!(
        request.occupancy_track_names,
        vec!["SAOS-2 TA", "SAOS-2 DN"]
    );
}

#[test]
fn splicing_locus_evidence_request_reuses_isoform_inputs_and_parses_layout() {
    let temp = tempfile::tempdir().expect("temporary locus UI fixture");
    let layout_path = temp.path().join("occupancy.json");
    std::fs::write(
        &layout_path,
        r#"{
          "schema":"gentle.gene_locus_occupancy_layout.v1",
          "groups":[{
            "group_id":"saos2",
            "label":"Saos-2",
            "scale_mode":"shared_group",
            "lanes":[{"track_name":"SAOS-2 TA","role":"experimental"}]
          }]
        }"#,
    )
    .expect("write occupancy layout");
    let regulatory_path = temp.path().join("regulatory_scores.json");
    std::fs::write(
        &regulatory_path,
        r#"{"tracks":[{"track_id":"tp73_pwm","label":"TP73 PWM","provider_kind":"jaspar_pwm","source_ids":["TP73"],"score_kind":"llr_bits","top_hit_count":3,"scale_mode":"independent"}]}"#,
    )
    .expect("write regulatory-score requests");
    let dna = DNAsequence::from_sequence("ACGT").expect("sequence");
    let mut area = MainAreaDna::new(dna, Some("seq1".to_string()), None);
    area.splicing_isoform_evidence_panel_id = " patz1_panel ".to_string();
    area.splicing_isoform_evidence_probe_paths = "probe-b.json,probe-a.json".to_string();
    area.splicing_isoform_evidence_occupancy_tracks = "ignored direct track".to_string();
    area.splicing_locus_upstream_bp = "2500".to_string();
    area.splicing_locus_downstream_bp = "750".to_string();
    area.splicing_locus_probe_effect_paths = "effects-b.tsv,effects-a.tsv".to_string();
    area.splicing_locus_probe_effect_contrasts =
        "TAp73alpha-GFP,DNp73beta-GFP,TAp73alpha-GFP".to_string();
    area.splicing_locus_probe_effect_coordinate_system = "GRCh38.p14".to_string();
    area.splicing_locus_occupancy_layout_path = layout_path.to_string_lossy().to_string();
    area.splicing_locus_motifs = "TP73,SP1,TP73".to_string();
    area.splicing_locus_motif_score_kind = "llr_bits".to_string();
    area.splicing_locus_motif_threshold = "2.5".to_string();
    area.splicing_locus_motif_top_hits = "7".to_string();
    area.splicing_locus_motif_clip_negative = false;
    area.splicing_locus_regulatory_tracks_path = regulatory_path.to_string_lossy().to_string();
    area.splicing_locus_scale_bar_mode = "fixed".to_string();
    area.splicing_locus_scale_bar_bp = "1000".to_string();

    let request = area
        .splicing_locus_evidence_request()
        .expect("locus GUI request");
    assert_eq!(request.isoform_evidence.panel_id, "patz1_panel");
    assert_eq!(
        request.isoform_evidence.probe_evidence_paths,
        vec!["probe-a.json", "probe-b.json"]
    );
    assert!(request.isoform_evidence.occupancy_track_names.is_empty());
    assert_eq!(request.upstream_bp, 2500);
    assert_eq!(request.downstream_bp, 750);
    assert_eq!(
        request.probe_effect_table_paths,
        vec!["effects-a.tsv", "effects-b.tsv"]
    );
    assert_eq!(
        request.probe_effect_contrasts,
        vec!["TAp73alpha-GFP", "DNp73beta-GFP"]
    );
    assert_eq!(request.occupancy_layout.groups.len(), 1);
    assert_eq!(request.motifs, vec!["TP73", "SP1"]);
    assert_eq!(request.motif_display_threshold, Some(2.5));
    assert_eq!(request.motif_top_hit_count, 7);
    assert!(!request.motif_clip_negative);
    assert_eq!(request.regulatory_score_tracks.len(), 1);
    assert_eq!(request.regulatory_score_tracks[0].track_id, "tp73_pwm");
    assert_eq!(request.scale_bar.mode, GeneLocusScaleBarMode::Fixed);
    assert_eq!(request.scale_bar.length_bp, Some(1_000));
}

#[test]
fn splicing_locus_resource_rows_distinguish_ready_and_relocated_files() {
    let fixture = "test_files/fixtures/isoform_evidence/patz1";
    let mut engine = GentleEngine::default();
    engine
        .apply(Operation::LoadFile {
            path: format!("{fixture}/patz1_minus_strand.gb"),
            as_id: Some("patz1_ui".to_string()),
        })
        .expect("load anchored PATZ1 fixture");
    engine
        .apply(Operation::ImportIsoformPanel {
            seq_id: "patz1_ui".to_string(),
            panel_path: format!("{fixture}/patz1_isoform_panel.json"),
            panel_id: Some("patz1_synthetic_v1".to_string()),
            strict: false,
        })
        .expect("import PATZ1 panel");
    let dna = engine
        .state()
        .sequences
        .get("patz1_ui")
        .expect("loaded sequence")
        .clone();
    let mut area = MainAreaDna::new(
        dna,
        Some("patz1_ui".to_string()),
        Some(Arc::new(RwLock::new(engine))),
    );
    assert_eq!(area.isoform_panel_id, "tp53_isoforms_v1");
    assert_eq!(
        area.splicing_isoform_evidence_panel_id, "patz1_synthetic_v1",
        "the unique panel imported for PATZ1 must win over the unrelated panel-editor default"
    );
    assert_eq!(
        area.splicing_locus_evidence_request()
            .expect("PATZ1 locus request without manual panel replacement")
            .isoform_evidence
            .panel_id,
        "patz1_synthetic_v1"
    );
    area.inspect_splicing_locus_evidence();
    assert!(
        area.splicing_locus_report.is_some(),
        "Compose and preview should reach the shared report with the unique imported panel: {}",
        area.splicing_locus_status
    );
    area.splicing_isoform_evidence_cdna_est_paths = format!("{fixture}/patz1_cdna_est.json");
    area.splicing_locus_probe_effect_paths = "missing/relocated-effects.tsv".to_string();

    let rows = area.splicing_locus_resource_rows();
    assert!(rows.iter().any(|row| {
        row.kind == "genome anchor"
            && row.readiness == LocusEvidenceResourceReadiness::Ready
            && row.reference.contains("GRCh38.p14")
    }));
    assert!(rows.iter().any(|row| {
        row.kind == "cDNA/EST evidence" && row.readiness == LocusEvidenceResourceReadiness::Ready
    }));
    assert!(rows.iter().any(|row| {
        row.kind == "isoform panel"
            && row.readiness == LocusEvidenceResourceReadiness::EngineValidated
    }));
    assert!(rows.iter().any(|row| {
        row.kind == "probe-effect table"
            && row.readiness == LocusEvidenceResourceReadiness::Missing
            && row.detail.contains("relocated copy")
    }));
}

#[test]
fn splicing_locus_interactive_inspector_renders_score_sequence_and_saved_region() {
    let dna = DNAsequence::from_sequence(&"ACGT".repeat(40)).expect("sequence");
    let mut area = MainAreaDna::new(dna, Some("interactive_locus".to_string()), None);
    let report = GeneLocusEvidenceDisplayReport {
        seq_id: "interactive_locus".to_string(),
        sequence_binding: Some(crate::locus_report::sequence_binding(
            &area.dna.read().unwrap(),
            None,
        )),
        gene_symbol: "DEMO".to_string(),
        locus_local_start_1based: 1,
        locus_local_end_1based: 160,
        local_axis_direction: gentle_protocol::GeneLocusLocalAxisDirection::IncreasingLeftToRight,
        regulatory_score_tracks: vec![gentle_protocol::GeneLocusRegulatoryScoreTrack {
            track_id: "demo_tf".to_string(),
            label: "DEMO TF".to_string(),
            track_start_0based: 0,
            stride_bp: 1,
            display_scale_min: 0.0,
            display_scale_max: 1.0,
            forward_scores: vec![0.0, 0.5, 1.0, 0.2],
            reverse_scores: vec![0.1, 0.4, 0.8, 0.3],
            ..Default::default()
        }],
        saved_region_overlays: vec![gentle_protocol::GeneLocusSavedRegionOverlayRow {
            set_id: "reporter_regions".to_string(),
            region_id: "candidate_a".to_string(),
            local_start_1based: 10,
            local_end_1based: 40,
            display_color_hex: Some("#336699".to_string()),
            ..Default::default()
        }],
        ..Default::default()
    };
    area.reset_splicing_locus_inspector(&report);
    area.splicing_locus_inspector_start_1based = 1;
    area.splicing_locus_inspector_end_1based = 40;

    let ctx = egui::Context::default();
    ctx.begin_pass(egui::RawInput::default());
    egui::Area::new(egui::Id::unique("locus_inspector_test")).show(&ctx, |ui| {
        ui.set_width(800.0);
        area.render_splicing_locus_interactive_inspector(ui, &report);
    });
    crate::egui_compat::discard_test_pass_output(&ctx);
    assert_eq!(area.splicing_locus_inspector_start_1based, 1);
    assert_eq!(area.splicing_locus_inspector_end_1based, 40);
    assert!(area.verify_splicing_locus_binding(&report).is_ok());
    assert_eq!(
        MainAreaDna::locus_inspector_color(Some("#336699"), egui::Color32::BLACK),
        egui::Color32::from_rgb(0x33, 0x66, 0x99)
    );
}

#[test]
fn splicing_locus_multiple_imported_panels_require_and_persist_explicit_selection() {
    let fixture = "test_files/fixtures/isoform_evidence/patz1";
    let mut engine = GentleEngine::default();
    engine
        .apply(Operation::LoadFile {
            path: format!("{fixture}/patz1_minus_strand.gb"),
            as_id: Some("patz1_multi".to_string()),
        })
        .expect("load PATZ1 fixture");
    for panel_id in ["patz1_panel_a", "patz1_panel_b"] {
        engine
            .apply(Operation::ImportIsoformPanel {
                seq_id: "patz1_multi".to_string(),
                panel_path: format!("{fixture}/patz1_isoform_panel.json"),
                panel_id: Some(panel_id.to_string()),
                strict: false,
            })
            .expect("import compatible PATZ1 panel");
    }
    assert_eq!(
        engine.isoform_panel_ids_for_sequence("patz1_multi"),
        vec!["patz1_panel_a".to_string(), "patz1_panel_b".to_string()]
    );
    let dna = engine.state().sequences["patz1_multi"].clone();
    let shared_engine = Arc::new(RwLock::new(engine));
    let mut area = MainAreaDna::new(
        dna.clone(),
        Some("patz1_multi".to_string()),
        Some(Arc::clone(&shared_engine)),
    );
    assert!(
        area.splicing_isoform_evidence_panel_id.is_empty(),
        "multiple compatible panels must not be selected implicitly"
    );
    assert!(area.splicing_isoform_evidence_request().is_err());
    area.select_splicing_isoform_panel("patz1_panel_b")
        .expect("select imported panel explicitly");
    assert_eq!(area.splicing_isoform_evidence_panel_id, "patz1_panel_b");
    assert_eq!(
        shared_engine
            .read()
            .expect("engine")
            .splicing_locus_panel_selection("patz1_multi")
            .as_deref(),
        Some("patz1_panel_b")
    );

    let project = tempfile::NamedTempFile::new()
        .expect("saved project")
        .into_temp_path();
    shared_engine
        .read()
        .expect("engine")
        .state()
        .save_to_path(&project.to_string_lossy())
        .expect("save project with explicit panel selection");
    let reopened_state =
        ProjectState::load_from_path(&project.to_string_lossy()).expect("reopen saved project");
    let reopened_engine = GentleEngine::from_state(reopened_state);
    let reopened = MainAreaDna::new(
        dna,
        Some("patz1_multi".to_string()),
        Some(Arc::new(RwLock::new(reopened_engine))),
    );
    assert_eq!(
        reopened.splicing_isoform_evidence_panel_id, "patz1_panel_b",
        "the user's explicit sequence-scoped choice must survive save/reopen"
    );
}

#[test]
fn splicing_locus_without_imported_panels_stays_blank_and_blocked() {
    let dna = DNAsequence::from_sequence("ACGTACGT").expect("sequence");
    let mut state = ProjectState::default();
    state.sequences.insert("no_panel".to_string(), dna.clone());
    let area = MainAreaDna::new(
        dna,
        Some("no_panel".to_string()),
        Some(Arc::new(RwLock::new(GentleEngine::from_state(state)))),
    );
    assert!(area.splicing_isoform_evidence_panel_id.is_empty());
    assert!(area.splicing_compatible_isoform_panel_ids().is_empty());
    assert!(
        area.splicing_isoform_evidence_request()
            .expect_err("no-panel request should stay blocked")
            .contains("Select an imported isoform panel")
    );
}

#[test]
fn opening_a_splicing_group_clears_cached_isoform_evidence() {
    let dna = DNAsequence::from_sequence("ACGT").expect("sequence");
    let mut area = MainAreaDna::new(dna, Some("seq1".to_string()), None);
    area.seed_splicing_expert_window_for_tests("seq1", 17, "PATZ1");
    let view = area
        .splicing_expert_window_view
        .as_ref()
        .expect("seeded view")
        .as_ref()
        .clone();
    area.splicing_isoform_evidence_report = Some(Arc::new(GeneIsoformEvidenceReport::default()));
    area.splicing_isoform_evidence_status = "stale".to_string();
    area.splicing_locus_report = Some(Arc::new(GeneLocusEvidenceDisplayReport::default()));
    area.splicing_locus_preview_png = Some(Arc::from([1_u8, 2, 3]));
    area.splicing_locus_status = "stale locus".to_string();

    area.open_splicing_expert_window_for_view(&view);

    assert!(area.splicing_isoform_evidence_report.is_none());
    assert!(area.splicing_isoform_evidence_status.is_empty());
    assert!(area.splicing_locus_report.is_none());
    assert!(area.splicing_locus_preview_png.is_none());
    assert!(area.splicing_locus_status.is_empty());
}

#[test]
fn collect_open_auxiliary_window_entries_includes_splicing_and_isoform_windows() {
    let dna = DNAsequence::from_sequence("ACGT").expect("sequence");
    let mut area = MainAreaDna::new(dna, Some("seq1".to_string()), None);
    area.show_splicing_expert_window = true;
    area.splicing_expert_window_view = Some(Arc::new(SplicingExpertView {
        seq_id: "seq1".to_string(),
        target_feature_id: 17,
        scope: SplicingScopePreset::AllOverlappingAnyStrand,
        group_label: "TP73".to_string(),
        strand: "+".to_string(),
        region_start_1based: 1,
        region_end_1based: 4,
        transcript_count: 0,
        unique_exon_count: 0,
        instruction: "splicing".to_string(),
        presentation_fingerprint_sha256: String::new(),
        transcripts: vec![],
        unique_exons: vec![],
        matrix_rows: vec![],
        boundaries: vec![],
        intron_signals: vec![],
        junctions: vec![],
        events: vec![],
    }));
    area.show_isoform_expert_window = true;
    area.isoform_expert_window_panel_id = Some("TA".to_string());
    area.isoform_expert_window_view = Some(Arc::new(IsoformArchitectureExpertView {
        seq_id: "seq1".to_string(),
        panel_id: "TA".to_string(),
        gene_symbol: "TP73".to_string(),
        transcript_geometry_mode: "exon".to_string(),
        panel_source: None,
        region_start_1based: 1,
        region_end_1based: 4,
        instruction: "isoform".to_string(),
        transcript_lanes: vec![],
        protein_lanes: vec![],
        expression_matrix: None,
        warnings: vec![],
    }));

    let entries = area.collect_open_auxiliary_window_entries();
    assert_eq!(entries.len(), 2);
    let help_entries = area.collect_open_auxiliary_window_entries_with_help();
    assert_eq!(
        help_entries.iter().map(|(id, title, detail, _)| (*id, title.clone(), detail.clone())).collect::<Vec<_>>(),
        entries
    );
    assert_eq!(help_entries[0].3, crate::app::help_topics::HelpTopic::Splicing);
    assert_eq!(help_entries[1].3, crate::app::help_topics::HelpTopic::Isoforms);
    assert!(
        entries
            .iter()
            .any(|(_, title, _)| title.contains("Splicing Expert - TP73 (seq1)"))
    );
    assert!(
        entries
            .iter()
            .any(|(_, title, _)| title.contains("Isoform Expert - TA (seq1)"))
    );
}

mod isoform_protein_length_tests {
    use super::*;
    use gentle_protocol::{
        IsoformArchitectureProteinLane, TranscriptProteinComparison,
        TranscriptProteinComparisonStatus, TranscriptProteinExternalOpinion,
    };

    // Synthetic presentation records, not CD44 sequence or translation evidence.
    fn lane(
        derived_length: Option<usize>,
        expected_length: Option<usize>,
    ) -> IsoformArchitectureProteinLane {
        let derived = derived_length.map(|length| {
            serde_json::from_value(serde_json::json!({
                "transcript_id": "synthetic_transcript",
                "transcript_label": "synthetic product",
                "source_seq_id": "seq1",
                "source_feature_id": 0,
                "cds_length_bp": length * 3 + 3,
                "protein_sequence": "A".repeat(length),
                "protein_length_aa": length,
                "translation_table": 1,
                "translation_table_label": "Standard",
                "codon_start": 1,
                "terminal_stop_trimmed": true
            }))
            .unwrap()
        });
        IsoformArchitectureProteinLane {
            isoform_id: "synthetic_product".to_string(),
            label: "synthetic product".to_string(),
            transcript_id: Some("synthetic_transcript".to_string()),
            expected_length_aa: expected_length,
            reference_start_aa: None,
            reference_end_aa: None,
            domains: vec![],
            transactivation_class: None,
            comparison: Some(TranscriptProteinComparison {
                status: match (derived_length, expected_length) {
                    (Some(_), Some(_)) => {
                        TranscriptProteinComparisonStatus::LowConfidenceExternalOpinion
                    }
                    (Some(_), None) => TranscriptProteinComparisonStatus::DerivedOnly,
                    (None, Some(_)) => TranscriptProteinComparisonStatus::ExternalOpinionOnly,
                    (None, None) => TranscriptProteinComparisonStatus::NoTranscriptCds,
                },
                derived,
                external_opinion: expected_length.map(|length| TranscriptProteinExternalOpinion {
                    source: gentle_protocol::ProteinExternalOpinionSource::Other,
                    source_id: "synthetic_reference".to_string(),
                    source_label: "Synthetic external reference".to_string(),
                    expected_length_aa: Some(length),
                    ..Default::default()
                }),
                ..Default::default()
            }),
        }
    }

    #[test]
    fn isoform_protein_length_external_only_never_becomes_derived() {
        let lane = lane(None, Some(742));
        assert_eq!(
            MainAreaDna::isoform_protein_length_labels(&lane),
            (
                "unavailable".to_string(),
                "Synthetic external reference; expected 742 aa".to_string()
            )
        );
    }

    #[test]
    fn isoform_protein_length_derived_keeps_its_own_length() {
        for length in [742, 139] {
            let lane = lane(Some(length), Some(999));
            let before = serde_json::to_value(&lane).unwrap();
            assert_eq!(
                MainAreaDna::isoform_protein_length_labels(&lane),
                (
                    length.to_string(),
                    "Synthetic external reference; expected 999 aa".to_string()
                )
            );
            assert_eq!(serde_json::to_value(&lane).unwrap(), before);
        }
    }

    #[test]
    fn isoform_protein_length_unknown_and_zero_remain_distinct() {
        assert_eq!(
            MainAreaDna::isoform_protein_length_labels(&lane(None, None)).0,
            "unavailable"
        );
        assert_eq!(
            MainAreaDna::isoform_protein_length_labels(&lane(Some(0), Some(742))).0,
            "0"
        );
        let mut legacy = lane(None, Some(139));
        legacy.comparison = None;
        assert_eq!(
            MainAreaDna::isoform_protein_length_labels(&legacy),
            (
                "unavailable".to_string(),
                "reference expectation 139 aa (source not recorded)".to_string()
            )
        );
        let mut external = lane(None, Some(139));
        let opinion = external
            .comparison
            .as_mut()
            .unwrap()
            .external_opinion
            .as_mut()
            .unwrap();
        opinion.source_label.clear();
        opinion.expected_length_aa = None;
        assert_eq!(
            MainAreaDna::isoform_protein_length_labels(&external),
            (
                "unavailable".to_string(),
                "external opinion (source not recorded); expected length unavailable".to_string()
            )
        );
    }

    #[test]
    fn isoform_protein_length_table_paints_external_expectation_separately() {
        let view = IsoformArchitectureExpertView {
            seq_id: "seq1".to_string(),
            panel_id: "synthetic_panel".to_string(),
            gene_symbol: "SYNTHETIC".to_string(),
            transcript_geometry_mode: "cds".to_string(),
            panel_source: None,
            region_start_1based: 1,
            region_end_1based: 4,
            instruction: "synthetic presentation control".to_string(),
            transcript_lanes: vec![],
            protein_lanes: vec![
                lane(None, Some(999)),
                lane(Some(742), None),
                lane(Some(139), None),
            ],
            expression_matrix: None,
            warnings: vec![],
        };
        let before = serde_json::to_value(&view).unwrap();
        let area = MainAreaDna::new(
            DNAsequence::from_sequence("ACGT").unwrap(),
            Some("seq1".to_string()),
            None,
        );
        let ctx = egui::Context::default();
        let mut texts = Vec::new();
        for _ in 0..2 {
            ctx.begin_pass(egui::RawInput {
                screen_rect: Some(egui::Rect::from_min_size(
                    egui::Pos2::ZERO,
                    egui::vec2(3000.0, 900.0),
                )),
                ..Default::default()
            });
            crate::egui_compat::show_central_panel_for_test_context(
                &ctx,
                egui::CentralPanel::default(),
                |ui| area.render_isoform_architecture_expert_view_ui(ui, &view),
            );
            texts = collect_pass_texts(&ctx);
        }
        for label in [
            "derived aa",
            "unavailable",
            "742",
            "139",
            "Synthetic external reference; expected 999 aa",
        ] {
            assert!(texts.iter().any(|text| text == label), "{label}: {texts:?}");
        }
        assert!(!texts.iter().any(|text| text == "999"));
        assert_eq!(serde_json::to_value(&view).unwrap(), before);
    }
}

#[test]
fn isoform_expert_window_title_uses_protein_expert_for_transcript_native_source() {
    let view = IsoformArchitectureExpertView {
        seq_id: "seq1".to_string(),
        panel_id: "protein_compare@seq1".to_string(),
        gene_symbol: "TP73".to_string(),
        transcript_geometry_mode: "cds".to_string(),
        panel_source: Some(
            "Transcript-native protein derivation (external protein opinions optional)".to_string(),
        ),
        region_start_1based: 1,
        region_end_1based: 4,
        instruction: "protein".to_string(),
        transcript_lanes: vec![],
        protein_lanes: vec![],
        expression_matrix: None,
        warnings: vec![],
    };
    assert_eq!(
        MainAreaDna::isoform_expert_window_title("protein_compare@seq1", "seq1", &view),
        "Protein Expert - TP73 (seq1)"
    );
}

#[test]
fn isoform_expert_window_title_uses_protein_expert_for_ensembl_backed_source() {
    let view = IsoformArchitectureExpertView {
        seq_id: "seq1".to_string(),
        panel_id: "ENSP00000362111".to_string(),
        gene_symbol: "TP73".to_string(),
        transcript_geometry_mode: "cds".to_string(),
        panel_source: Some(
            "Transcript-native proteins with optional Ensembl opinion ENSP00000362111 (ENST00000378295)"
                .to_string(),
        ),
        region_start_1based: 1,
        region_end_1based: 4,
        instruction: "protein".to_string(),
        transcript_lanes: vec![],
        protein_lanes: vec![],
        expression_matrix: None,
        warnings: vec![],
    };
    assert_eq!(
        MainAreaDna::isoform_expert_window_title("ENSP00000362111", "seq1", &view),
        "Protein Expert - TP73 (seq1)"
    );
}

#[test]
fn collect_open_auxiliary_window_entries_describes_transcript_first_panel_as_protein_expert() {
    let dna = DNAsequence::from_sequence("ACGT").expect("sequence");
    let mut area = MainAreaDna::new(dna, Some("seq1".to_string()), None);
    area.show_isoform_expert_window = true;
    area.isoform_expert_window_panel_id = Some("ENSP00000362111".to_string());
    area.isoform_expert_window_view = Some(Arc::new(IsoformArchitectureExpertView {
        seq_id: "seq1".to_string(),
        panel_id: "ENSP00000362111".to_string(),
        gene_symbol: "TP73".to_string(),
        transcript_geometry_mode: "cds".to_string(),
        panel_source: Some(
            "Transcript-native proteins with optional Ensembl opinion ENSP00000362111 (ENST00000378295)"
                .to_string(),
        ),
        region_start_1based: 1,
        region_end_1based: 4,
        instruction: "protein".to_string(),
        transcript_lanes: vec![],
        protein_lanes: vec![],
        expression_matrix: None,
        warnings: vec![],
    }));

    let entries = area.collect_open_auxiliary_window_entries();
    assert!(
        entries.iter().any(|(_, title, description)| {
            title == "Protein Expert - TP73 (seq1)"
                && description == "Protein Expert 'ENSP00000362111' on 'seq1'"
        }),
        "expected transcript-first protein panel to be described as Protein Expert"
    );
    let help_entries = area.collect_open_auxiliary_window_entries_with_help();
    assert_eq!(help_entries.len(), 1);
    assert_eq!(help_entries[0].3, crate::app::help_topics::HelpTopic::ProteinExpert);
}

#[test]
fn isoform_expert_embed_mode_uses_single_hosted_shell_without_viewport_title_layer() {
    let ctx = egui::Context::default();
    ctx.set_embed_viewports(true);
    let dna = DNAsequence::from_sequence("ACGT").expect("sequence");
    let mut area = MainAreaDna::new(dna, Some("seq1".to_string()), None);
    let view = IsoformArchitectureExpertView {
        seq_id: "seq1".to_string(),
        panel_id: "ENSP00000362111".to_string(),
        gene_symbol: "TP73".to_string(),
        transcript_geometry_mode: "cds".to_string(),
        panel_source: Some(
            "Transcript-native proteins with optional Ensembl opinion ENSP00000362111".to_string(),
        ),
        region_start_1based: 1,
        region_end_1based: 4,
        instruction: "protein".to_string(),
        transcript_lanes: vec![],
        protein_lanes: vec![],
        expression_matrix: None,
        warnings: vec![],
    };
    area.show_isoform_expert_window = true;
    area.isoform_expert_window_panel_id = Some("ENSP00000362111".to_string());
    area.isoform_expert_window_view = Some(Arc::new(view));
    let hosted_layer_id = egui::LayerId::new(
        egui::Order::Middle,
        egui::Id::unique("isoform_expert_window_embedded_seq1_ENSP00000362111"),
    );
    let stale_viewport_layer_id = egui::LayerId::new(
        egui::Order::Middle,
        egui::Id::unique(MainAreaDna::isoform_expert_viewport_id(
            "seq1",
            "ENSP00000362111",
        )),
    );

    ctx.begin_pass(egui::RawInput::default());
    area.render_isoform_expert_window(&ctx);

    assert!(ctx.memory(|mem| mem.areas().is_visible(&hosted_layer_id)));
    assert!(!ctx.memory(|mem| mem.areas().is_visible(&stale_viewport_layer_id)));
    crate::egui_compat::discard_test_pass_output(&ctx);
}

#[test]
fn collect_open_auxiliary_window_entries_includes_rna_read_mapping_window() {
    let dna = DNAsequence::from_sequence("ACGT").expect("sequence");
    let mut area = MainAreaDna::new(dna, Some("seq1".to_string()), None);
    area.show_rna_read_mapping_window = true;
    area.rna_read_mapping_window_view = Some(Arc::new(SplicingExpertView {
        seq_id: "seq1".to_string(),
        target_feature_id: 17,
        scope: SplicingScopePreset::AllOverlappingAnyStrand,
        group_label: "TP73".to_string(),
        strand: "+".to_string(),
        region_start_1based: 1,
        region_end_1based: 4,
        transcript_count: 0,
        unique_exon_count: 0,
        instruction: "mapping".to_string(),
        presentation_fingerprint_sha256: String::new(),
        transcripts: vec![],
        unique_exons: vec![],
        matrix_rows: vec![],
        boundaries: vec![],
        intron_signals: vec![],
        junctions: vec![],
        events: vec![],
    }));

    let entries = area.collect_open_auxiliary_window_entries();
    assert_eq!(entries.len(), 1);
    assert!(
        entries
            .iter()
            .any(|(_, title, _)| title.contains("RNA-read Mapping - TP73 (seq1)"))
    );
}

#[test]
fn rna_read_mapping_embedded_window_registers_visible_window_area() {
    let ctx = egui::Context::default();
    let dna = DNAsequence::from_sequence("ACGT").expect("sequence");
    let mut area = MainAreaDna::new(dna, Some("seq1".to_string()), None);
    let view = SplicingExpertView {
        seq_id: "seq1".to_string(),
        target_feature_id: 17,
        scope: SplicingScopePreset::AllOverlappingAnyStrand,
        group_label: "TP73".to_string(),
        strand: "+".to_string(),
        region_start_1based: 1,
        region_end_1based: 4,
        transcript_count: 0,
        unique_exon_count: 0,
        instruction: "mapping".to_string(),
        presentation_fingerprint_sha256: String::new(),
        transcripts: vec![],
        unique_exons: vec![],
        matrix_rows: vec![],
        boundaries: vec![],
        intron_signals: vec![],
        junctions: vec![],
        events: vec![],
    };
    let layer_id = egui::LayerId::new(
        egui::Order::Middle,
        MainAreaDna::rna_read_mapping_embedded_window_id(&view),
    );

    ctx.begin_pass(egui::RawInput::default());
    area.show_rna_read_mapping_window = true;
    area.render_rna_read_mapping_embedded_window_shell(
        &ctx,
        &MainAreaDna::rna_read_mapping_window_title(&view),
        &view,
        MainAreaDna::rna_read_mapping_window_default_size(),
        MainAreaDna::rna_read_mapping_window_content_min_size(),
        false,
        false,
    );
    assert!(ctx.memory(|mem| mem.areas().is_visible(&layer_id)));
    crate::egui_compat::discard_test_pass_output(&ctx);
}

#[test]
fn rna_read_mapping_embedded_window_focus_request_uses_foreground_order() {
    let ctx = egui::Context::default();
    let dna = DNAsequence::from_sequence("ACGT").expect("sequence");
    let mut area = MainAreaDna::new(dna, Some("seq1".to_string()), None);
    let view = SplicingExpertView {
        seq_id: "seq1".to_string(),
        target_feature_id: 17,
        scope: SplicingScopePreset::AllOverlappingAnyStrand,
        group_label: "TP73".to_string(),
        strand: "+".to_string(),
        region_start_1based: 1,
        region_end_1based: 4,
        transcript_count: 0,
        unique_exon_count: 0,
        instruction: "mapping".to_string(),
        presentation_fingerprint_sha256: String::new(),
        transcripts: vec![],
        unique_exons: vec![],
        matrix_rows: vec![],
        boundaries: vec![],
        intron_signals: vec![],
        junctions: vec![],
        events: vec![],
    };
    let layer_id = egui::LayerId::new(
        egui::Order::Foreground,
        MainAreaDna::rna_read_mapping_embedded_window_id(&view),
    );

    ctx.begin_pass(egui::RawInput::default());
    area.show_rna_read_mapping_window = true;
    area.render_rna_read_mapping_embedded_window_shell(
        &ctx,
        &MainAreaDna::rna_read_mapping_window_title(&view),
        &view,
        MainAreaDna::rna_read_mapping_window_default_size(),
        MainAreaDna::rna_read_mapping_window_content_min_size(),
        false,
        true,
    );
    assert!(ctx.memory(|mem| mem.areas().is_visible(&layer_id)));
    crate::egui_compat::discard_test_pass_output(&ctx);
}

#[test]
fn rna_read_mapping_embedded_window_clears_legacy_title_bar_area() {
    let ctx = egui::Context::default();
    let dna = DNAsequence::from_sequence("ACGT").expect("sequence");
    let mut area = MainAreaDna::new(dna, Some("seq1".to_string()), None);
    let view = SplicingExpertView {
        seq_id: "seq1".to_string(),
        target_feature_id: 17,
        scope: SplicingScopePreset::AllOverlappingAnyStrand,
        group_label: "TP73".to_string(),
        strand: "+".to_string(),
        region_start_1based: 1,
        region_end_1based: 4,
        transcript_count: 0,
        unique_exon_count: 0,
        instruction: "mapping".to_string(),
        presentation_fingerprint_sha256: String::new(),
        transcripts: vec![],
        unique_exons: vec![],
        matrix_rows: vec![],
        boundaries: vec![],
        intron_signals: vec![],
        junctions: vec![],
        events: vec![],
    };
    let title = MainAreaDna::rna_read_mapping_window_title(&view);
    let hosted_layer_id = egui::LayerId::new(
        egui::Order::Middle,
        MainAreaDna::rna_read_mapping_embedded_window_id(&view),
    );
    let stale_title_layer_id = MainAreaDna::stale_auxiliary_window_title_layer_id(&title);

    ctx.begin_pass(egui::RawInput::default());
    crate::egui_compat::show_legacy_layer_for_tests(&ctx, stale_title_layer_id, |ui| {
        ui.label("legacy mapping title shell");
    });
    assert!(ctx.memory(|mem| mem.areas().is_visible(&stale_title_layer_id)));
    crate::egui_compat::discard_test_pass_output(&ctx);

    ctx.begin_pass(egui::RawInput::default());
    area.show_rna_read_mapping_window = true;
    area.render_rna_read_mapping_embedded_window_shell(
        &ctx,
        &title,
        &view,
        MainAreaDna::rna_read_mapping_window_default_size(),
        MainAreaDna::rna_read_mapping_window_content_min_size(),
        false,
        false,
    );
    assert!(ctx.memory(|mem| mem.areas().is_visible(&hosted_layer_id)));
    crate::egui_compat::discard_test_pass_output(&ctx);
    assert!(!ctx.memory(|mem| mem.areas().is_visible(&stale_title_layer_id)));
}

#[test]
fn rna_read_mapping_embed_mode_uses_single_hosted_shell_without_viewport_title_layer() {
    let ctx = egui::Context::default();
    ctx.set_embed_viewports(true);
    let dna = DNAsequence::from_sequence("ACGT").expect("sequence");
    let mut area = MainAreaDna::new(dna, Some("seq1".to_string()), None);
    area.seed_rna_read_mapping_window_for_tests("seq1", 17, "TP73");
    let view = area
        .rna_read_mapping_window_view
        .as_deref()
        .expect("seeded RNA-read Mapping view")
        .clone();
    let title = MainAreaDna::rna_read_mapping_window_title(&view);
    let hosted_layer_id = egui::LayerId::new(
        egui::Order::Middle,
        MainAreaDna::rna_read_mapping_embedded_window_id(&view),
    );
    let stale_viewport_layer_id = egui::LayerId::new(
        egui::Order::Middle,
        egui::Id::unique(MainAreaDna::rna_read_mapping_viewport_id(
            &view.seq_id,
            view.target_feature_id,
        )),
    );
    let stale_title_layer_id = MainAreaDna::stale_auxiliary_window_title_layer_id(&title);

    ctx.begin_pass(egui::RawInput::default());
    area.render_rna_read_mapping_window(&ctx);

    assert!(ctx.memory(|mem| mem.areas().is_visible(&hosted_layer_id)));
    assert!(!ctx.memory(|mem| mem.areas().is_visible(&stale_viewport_layer_id)));
    assert!(!ctx.memory(|mem| mem.areas().is_visible(&stale_title_layer_id)));
    crate::egui_compat::discard_test_pass_output(&ctx);
}

#[test]
fn splicing_expert_embed_mode_uses_single_hosted_shell_without_viewport_title_layer() {
    let ctx = egui::Context::default();
    ctx.set_embed_viewports(true);
    let dna = DNAsequence::from_sequence("ACGT").expect("sequence");
    let mut area = MainAreaDna::new(dna, Some("seq1".to_string()), None);
    area.seed_splicing_expert_window_for_tests("seq1", 17, "TP73");
    let view = area
        .splicing_expert_window_view
        .as_deref()
        .expect("seeded Splicing Expert view")
        .clone();
    let title = MainAreaDna::splicing_expert_window_title(&view);
    let hosted_layer_id = egui::LayerId::new(
        egui::Order::Middle,
        MainAreaDna::splicing_expert_embedded_window_id(&view),
    );
    let stale_viewport_layer_id = egui::LayerId::new(
        egui::Order::Middle,
        egui::Id::unique(MainAreaDna::splicing_expert_viewport_id(
            &view.seq_id,
            view.target_feature_id,
        )),
    );
    let stale_title_layer_id = MainAreaDna::stale_auxiliary_window_title_layer_id(&title);

    ctx.begin_pass(egui::RawInput::default());
    area.render_splicing_expert_window(&ctx);

    assert!(ctx.memory(|mem| mem.areas().is_visible(&hosted_layer_id)));
    assert!(!ctx.memory(|mem| mem.areas().is_visible(&stale_viewport_layer_id)));
    assert!(!ctx.memory(|mem| mem.areas().is_visible(&stale_title_layer_id)));
    crate::egui_compat::discard_test_pass_output(&ctx);
}

#[test]
fn rna_read_mapping_embedded_window_renders_intro_only_once() {
    let ctx = egui::Context::default();
    let dna = DNAsequence::from_sequence("ACGT").expect("sequence");
    let mut area = MainAreaDna::new(dna, Some("seq1".to_string()), None);
    let view = SplicingExpertView {
        seq_id: "seq1".to_string(),
        target_feature_id: 17,
        scope: SplicingScopePreset::AllOverlappingAnyStrand,
        group_label: "TP73".to_string(),
        strand: "+".to_string(),
        region_start_1based: 1,
        region_end_1based: 4,
        transcript_count: 0,
        unique_exon_count: 0,
        instruction: "mapping".to_string(),
        presentation_fingerprint_sha256: String::new(),
        transcripts: vec![],
        unique_exons: vec![],
        matrix_rows: vec![],
        boundaries: vec![],
        intron_signals: vec![],
        junctions: vec![],
        events: vec![],
    };
    let intro_summary = format!(
        "Locus: {} | feature n-{} | group '{}' | transcripts={}",
        view.seq_id, view.target_feature_id, view.group_label, view.transcript_count
    );

    ctx.begin_pass(egui::RawInput::default());
    crate::egui_compat::show_central_panel_for_test_context(
        &ctx,
        egui::CentralPanel::default(),
        |ui| {
            area.render_rna_read_mapping_window_body(&ctx, ui, &view, false);
        },
    );
    let texts = collect_pass_texts(&ctx);
    assert_eq!(
        texts
            .iter()
            .filter(|text| text.contains("Workspace guide"))
            .count(),
        1
    );
    assert_eq!(
        texts
            .iter()
            .filter(|text| text.contains(&intro_summary))
            .count(),
        1
    );
}

#[test]
fn rna_read_preview_table_row_budget_grows_for_short_lists() {
    assert_eq!(MainAreaDna::target_rna_read_preview_body_rows(0), 12);
    assert_eq!(MainAreaDna::target_rna_read_preview_body_rows(12), 12);
    assert_eq!(MainAreaDna::target_rna_read_preview_body_rows(13), 13);
    assert_eq!(MainAreaDna::target_rna_read_preview_body_rows(16), 16);
    assert_eq!(MainAreaDna::target_rna_read_preview_body_rows(24), 16);
}

#[test]
fn collect_open_auxiliary_window_entries_includes_dotplot_window() {
    let dna = DNAsequence::from_sequence("ACGT").expect("sequence");
    let mut area = MainAreaDna::new(dna, Some("seq1".to_string()), None);
    area.show_dotplot_window = true;
    let entries = area.collect_open_auxiliary_window_entries();
    assert_eq!(entries.len(), 1);
    assert_eq!(
        entries[0].0,
        MainAreaDna::dotplot_viewport_id("seq1"),
        "dotplot viewport id should be deterministic for sequence scope"
    );
    assert!(
        entries[0].1.contains("Dotplot - seq1"),
        "dotplot title should be listed in auxiliary windows"
    );
}

#[test]
fn dotplot_auxiliary_focus_preserves_the_selected_primary_map() {
    let dna = DNAsequence::from_sequence("ACGT").expect("sequence");
    let mut area = MainAreaDna::new(dna, Some("auxiliary_focus".to_string()), None);
    for mode in [
        PrimaryMapMode::Standard,
        PrimaryMapMode::Splicing,
        PrimaryMapMode::Dotplot,
        PrimaryMapMode::Tss,
    ] {
        area.primary_map_mode = mode;
        area.show_dotplot_window = false;
        area.focus_dotplot_analysis("synthetic_dotplot");
        assert_eq!(area.primary_map_mode, mode);
        assert!(area.show_dotplot_window);
        assert_eq!(area.dotplot_ui.dotplot_id, "synthetic_dotplot");

        area.show_dotplot_window = false;
        area.focus_flexibility_track_analysis("synthetic_flexibility");
        assert_eq!(area.primary_map_mode, mode);
        assert!(area.show_dotplot_window);
        assert!(area.dotplot_ui.show_flexibility_track);
        assert_eq!(area.dotplot_ui.flex_track_id, "synthetic_flexibility");
    }
}

#[test]
fn dotplot_primary_launcher_fills_height_and_stays_inside_narrow_resized_body() {
    let ctx = egui::Context::default();
    let dna = DNAsequence::from_sequence("ACGT").expect("sequence");
    let mut area = MainAreaDna::new(dna, Some("launcher_geometry".to_string()), None);
    for size in [
        egui::vec2(1000.0, 720.0),
        egui::vec2(360.0, 180.0),
        egui::vec2(780.0, 940.0),
    ] {
        for _ in 0..2 {
            let body = egui::Rect::from_min_size(egui::pos2(24.0, 40.0), size);
            let mut actual = egui::Rect::NOTHING;
            let mut output = ctx.run_ui(
                egui::RawInput {
                    screen_rect: Some(egui::Rect::from_min_size(
                        egui::Pos2::ZERO,
                        size + egui::vec2(48.0, 80.0),
                    )),
                    ..Default::default()
                },
                |ui| {
                    let mut child = ui.new_child(
                        egui::UiBuilder::new()
                            .id_salt("dotplot_launcher_geometry")
                            .max_rect(body)
                            .layout(egui::Layout::top_down(egui::Align::Min)),
                    );
                    child.set_clip_rect(body);
                    area.render_primary_dotplot_map_ui(&mut child);
                    actual = child.min_rect();
                },
            );
            output.textures_delta.clear();
            assert!(actual.is_finite(), "{actual:?}");
            assert!((actual.top() - body.top()).abs() <= 1.0, "{actual:?}");
            assert!(
                (actual.bottom() - body.bottom()).abs() <= 1.0,
                "launcher must fill the client height: {actual:?} vs {body:?}"
            );
            assert!(
                actual.right() <= body.right() + 1.0,
                "controls must scroll within the body: {actual:?} vs {body:?}"
            );
        }
    }
}

#[test]
fn dotplot_embed_mode_uses_single_hosted_shell_without_viewport_title_layer() {
    let ctx = egui::Context::default();
    ctx.set_embed_viewports(true);
    let dna = DNAsequence::from_sequence("ACGT").expect("sequence");
    let mut area = MainAreaDna::new(dna, Some("seq1".to_string()), None);
    area.show_dotplot_window = true;
    let hosted_layer_id = egui::LayerId::new(
        egui::Order::Middle,
        egui::Id::unique("dotplot_window_embedded_seq1"),
    );
    let stale_viewport_layer_id = egui::LayerId::new(
        egui::Order::Middle,
        egui::Id::unique(MainAreaDna::dotplot_viewport_id("seq1")),
    );

    ctx.begin_pass(egui::RawInput::default());
    area.render_dotplot_window(&ctx);

    assert!(ctx.memory(|mem| mem.areas().is_visible(&hosted_layer_id)));
    assert!(!ctx.memory(|mem| mem.areas().is_visible(&stale_viewport_layer_id)));
    crate::egui_compat::discard_test_pass_output(&ctx);
}

#[test]
fn variant_followup_embed_mode_uses_single_hosted_shell_without_viewport_title_layer() {
    let ctx = egui::Context::default();
    ctx.set_embed_viewports(true);
    let dna = DNAsequence::from_sequence("ACGT").expect("sequence");
    let mut area = MainAreaDna::new(dna, Some("seq1".to_string()), None);
    area.show_variant_followup_window = true;
    area.variant_followup_window_pending_initial_render = false;
    area.variant_followup_ui.source_seq_id = "seq1".to_string();
    area.variant_followup_ui.source_feature_id = Some(17);
    area.variant_followup_ui.gene_label = "TP73".to_string();
    let hosted_layer_id = egui::LayerId::new(
        egui::Order::Middle,
        egui::Id::unique("variant_followup_window_embedded_seq1_17"),
    );
    let stale_viewport_layer_id = egui::LayerId::new(
        egui::Order::Middle,
        egui::Id::unique(egui::ViewportId::from_hash_of((
            "variant_followup_viewport",
            "seq1",
            17usize,
        ))),
    );

    ctx.begin_pass(egui::RawInput::default());
    area.render_variant_followup_window(&ctx);

    assert!(ctx.memory(|mem| mem.areas().is_visible(&hosted_layer_id)));
    assert!(!ctx.memory(|mem| mem.areas().is_visible(&stale_viewport_layer_id)));
    crate::egui_compat::discard_test_pass_output(&ctx);
}

#[test]
fn dotplot_window_uses_compact_layout_without_loaded_payload() {
    let compact_default = MainAreaDna::dotplot_window_default_size(false);
    let loaded_default = MainAreaDna::dotplot_window_default_size(true);
    let compact_min = MainAreaDna::dotplot_window_min_size(false);
    let loaded_min = MainAreaDna::dotplot_window_min_size(true);
    let compact_content = MainAreaDna::dotplot_window_content_min_size(false);
    let loaded_content = MainAreaDna::dotplot_window_content_min_size(true);

    assert_eq!(compact_default.x, loaded_default.x);
    assert!(compact_default.y < loaded_default.y);
    assert!(compact_min.y < loaded_min.y);
    assert_eq!(compact_content.x, loaded_content.x);
    assert_eq!(compact_content.y, 0.0);
    assert!(compact_content.y < loaded_content.y);
}

#[test]
fn current_engine_ops_state_records_primary_map_mode() {
    let dna = DNAsequence::from_sequence("ACGT").unwrap();
    let mut area = MainAreaDna::new(dna, None, None);
    area.primary_map_mode = PrimaryMapMode::Splicing;
    let state = area.current_engine_ops_state();
    assert_eq!(state.primary_map_mode, PrimaryMapMode::Splicing);
}

#[test]
fn current_engine_ops_state_records_dna_presentation_mode() {
    let dna = DNAsequence::from_sequence("ACGT").unwrap();
    let mut area = MainAreaDna::new(dna, None, None);
    area.dna_presentation_mode = DnaPresentationMode::Cdna;
    let state = area.current_engine_ops_state();
    assert_eq!(state.dna_presentation_mode, DnaPresentationMode::Cdna);
}

#[test]
fn current_engine_ops_state_records_contextual_transcript_toggle() {
    let dna = DNAsequence::from_sequence("ACGT").unwrap();
    let mut area = MainAreaDna::new(dna, None, None);
    area.show_all_contextual_transcripts = true;
    let state = area.current_engine_ops_state();
    assert!(state.show_all_contextual_transcripts);
}

#[test]
fn current_engine_ops_state_records_extended_top_panel_height() {
    let dna = DNAsequence::from_sequence("ACGT").unwrap();
    let mut area = MainAreaDna::new(dna, None, None);
    area.extended_top_panel_height_px = 512.0;
    let state = area.current_engine_ops_state();
    assert!((state.extended_top_panel_height_px - 512.0).abs() <= f32::EPSILON);
}

#[test]
fn current_engine_ops_state_records_pcr_designer_mode() {
    let dna = DNAsequence::from_sequence("ACGT").unwrap();
    let mut area = MainAreaDna::new(dna, None, None);
    area.pcr_designer_mode = PcrDesignerMode::QpcrAssays;
    let state = area.current_engine_ops_state();
    assert_eq!(state.pcr_designer_mode, PcrDesignerMode::QpcrAssays);
}

#[test]
fn terminal_exon_rt_primer_pool_gui_state_round_trips() {
    let dna = DNAsequence::from_sequence("ACGT").unwrap();
    let mut area = MainAreaDna::new(dna, Some("seq1".to_string()), None);
    area.pcr_designer_mode = PcrDesignerMode::TerminalExonRtPool;
    area.primer_design_ui.terminal_exon_rt_pool.targets_tsv =
        "seq1\tn-3\tNM_TEST.1\tTEST".to_string();
    area.primer_design_ui
        .terminal_exon_rt_pool
        .splicing_transcript_id = "NM_TEST.1".to_string();

    let encoded = serde_json::to_value(area.current_engine_ops_state()).unwrap();
    let decoded: super::EngineOpsUiState = serde_json::from_value(encoded).unwrap();

    assert_eq!(
        decoded.pcr_designer_mode,
        PcrDesignerMode::TerminalExonRtPool
    );
    assert_eq!(
        decoded.primer_design_ui.terminal_exon_rt_pool.targets_tsv,
        "seq1\tn-3\tNM_TEST.1\tTEST"
    );
    assert_eq!(
        decoded
            .primer_design_ui
            .terminal_exon_rt_pool
            .splicing_transcript_id,
        "NM_TEST.1"
    );
}

#[test]
fn terminal_exon_rt_primer_pool_gui_preserves_target_priority_and_feature_id_conventions() {
    let targets = MainAreaDna::parse_terminal_exon_rt_primer_targets(
        "seq_tp73\tn-7\tTP73-201\tTP73\nseq_patz1\t12\tPATZ1-201\tPATZ1",
    )
    .expect("parse ordered terminal-exon RT-primer targets");

    assert_eq!(targets.len(), 2);
    assert_eq!(targets[0].seq_id, "seq_tp73");
    assert_eq!(targets[0].source_feature_id, 6);
    assert_eq!(targets[0].transcript_id.as_deref(), Some("TP73-201"));
    assert_eq!(targets[0].label.as_deref(), Some("TP73"));
    assert_eq!(targets[1].seq_id, "seq_patz1");
    assert_eq!(targets[1].source_feature_id, 12);
    assert_eq!(targets[1].transcript_id.as_deref(), Some("PATZ1-201"));

    let error = MainAreaDna::parse_terminal_exon_rt_primer_targets("seq\tn-0\tTX")
        .expect_err("GUI feature label n-0 must be rejected");
    assert!(error.contains("1-based GUI feature label"));
}

#[test]
fn primary_map_mode_defaults_when_missing_in_serialized_engine_ops_state() {
    let dna = DNAsequence::from_sequence("ACGT").unwrap();
    let area = MainAreaDna::new(dna, None, None);
    let mut value = serde_json::to_value(area.current_engine_ops_state()).unwrap();
    value.as_object_mut().unwrap().remove("primary_map_mode");
    let decoded: super::EngineOpsUiState = serde_json::from_value(value).unwrap();
    assert_eq!(decoded.primary_map_mode, PrimaryMapMode::Standard);
}

#[test]
fn dna_presentation_mode_defaults_when_missing_in_serialized_engine_ops_state() {
    let dna = DNAsequence::from_sequence("ACGT").unwrap();
    let area = MainAreaDna::new(dna, None, None);
    let mut value = serde_json::to_value(area.current_engine_ops_state()).unwrap();
    value
        .as_object_mut()
        .unwrap()
        .remove("dna_presentation_mode");
    let decoded: super::EngineOpsUiState = serde_json::from_value(value).unwrap();
    assert_eq!(decoded.dna_presentation_mode, DnaPresentationMode::Region);
}

#[test]
fn pcr_designer_mode_defaults_when_missing_in_serialized_engine_ops_state() {
    let dna = DNAsequence::from_sequence("ACGT").unwrap();
    let area = MainAreaDna::new(dna, None, None);
    let mut value = serde_json::to_value(area.current_engine_ops_state()).unwrap();
    value.as_object_mut().unwrap().remove("pcr_designer_mode");
    let decoded: super::EngineOpsUiState = serde_json::from_value(value).unwrap();
    assert_eq!(decoded.pcr_designer_mode, PcrDesignerMode::PrimerPairs);
}

#[test]
fn transcript_assay_panel_gui_defaults_to_strict_endpoint_oligo_dt_design() {
    let dna = DNAsequence::from_sequence("ACGT").unwrap();
    let area = MainAreaDna::new(dna, Some("seq1".to_string()), None);

    assert_eq!(
        area.transcript_assay_panel_ui.assay_kind,
        crate::engine::TranscriptAssayKind::EndpointRtPcr
    );
    assert_eq!(
        area.transcript_assay_panel_ui.objective,
        crate::engine::TranscriptAssayPanelObjective::IsoformEndMatrix
    );
    assert_eq!(
        area.transcript_assay_panel_ui.coverage_policy,
        crate::engine::TranscriptAssayCoveragePolicy::RequireAll
    );
    assert_eq!(
        area.transcript_assay_panel_ui.cdna_synthesis,
        crate::engine::TranscriptAssayCdnaSynthesis::OligoDt
    );
    assert_eq!(area.transcript_assay_panel_ui.max_amplicon_bp, "10000");
    assert_eq!(
        area.transcript_assay_panel_ui.assay_tier,
        crate::engine::TranscriptAssayUseTier::Unspecified
    );
    assert!(
        area.transcript_assay_panel_ui
            .preferred_min_amplicon_bp
            .is_empty()
    );
    assert!(
        area.transcript_assay_panel_ui
            .preferred_max_amplicon_bp
            .is_empty()
    );
    assert!(
        area.transcript_assay_panel_ui
            .oligo_dt_5prime_risk_threshold_bp
            .is_empty()
    );
}

#[test]
fn transcript_assay_panel_gui_builds_default_experimental_handoff_operation() {
    let operation = MainAreaDna::build_experimental_assay_handoff_operation("panel_gui_test");
    let Operation::BuildExperimentalAssayHandoff {
        panel_report_id,
        policy,
        variant_evidence_paths,
        order_form_id,
        path,
        order_table_path,
        virtual_gel_svg_path,
        virtual_gel_ladders,
        virtual_gel_render_options,
    } = operation
    else {
        panic!("expected BuildExperimentalAssayHandoff");
    };
    assert_eq!(panel_report_id, "panel_gui_test");
    assert!(policy.require_critical_qc_pass);
    assert!(policy.require_specificity_pass);
    assert!(!policy.require_assay_test);
    assert!(!policy.require_variant_evaluation);
    assert!(variant_evidence_paths.is_empty());
    assert!(order_form_id.is_none());
    assert!(path.is_none());
    assert!(order_table_path.is_none());
    assert!(virtual_gel_svg_path.is_none());
    assert!(virtual_gel_ladders.is_empty());
    assert_eq!(virtual_gel_render_options, Default::default());
}

#[test]
fn transcript_assay_panel_gui_builds_shared_sybr_operation_with_junction_evidence() {
    let dna = DNAsequence::from_sequence(&"ACGT".repeat(100)).unwrap();
    let mut area = MainAreaDna::new(dna, Some("seq1".to_string()), None);
    area.transcript_assay_panel_ui.source_feature_id = "7".to_string();
    area.transcript_assay_panel_ui.assay_kind = crate::engine::TranscriptAssayKind::SybrQpcr;
    area.transcript_assay_panel_ui.objective =
        crate::engine::TranscriptAssayPanelObjective::OnePerClass;
    area.transcript_assay_panel_ui.assay_tier =
        crate::engine::TranscriptAssayUseTier::IsoformDiscrimination;
    area.transcript_assay_panel_ui.min_amplicon_bp = "70".to_string();
    area.transcript_assay_panel_ui.max_amplicon_bp = "250".to_string();
    area.transcript_assay_panel_ui.preferred_min_amplicon_bp = "80".to_string();
    area.transcript_assay_panel_ui.preferred_max_amplicon_bp = "160".to_string();
    area.transcript_assay_panel_ui
        .oligo_dt_5prime_risk_threshold_bp = "1800".to_string();
    area.transcript_assay_panel_ui.junction_evidence_paths =
        "first.json\nsecond.json\n".to_string();
    area.transcript_assay_panel_ui.explicit_junctions_json =
        r#"[{"junction_id":"JUC:test","transcript_local_position_0based":42}]"#.to_string();
    area.transcript_assay_panel_ui.report_id = "panel_gui_test".to_string();

    let operation = area
        .build_design_transcript_assay_panel_operation("seq1")
        .expect("operation");
    let Operation::DesignTranscriptAssayPanel {
        seq_id,
        source_feature_id,
        assay_kind,
        objective,
        coverage_policy,
        assay_tier,
        practicality,
        probe,
        oligo_dt_5prime_risk_threshold_bp,
        junctions,
        junction_evidence_paths,
        report_id,
        ..
    } = operation
    else {
        panic!("expected DesignTranscriptAssayPanel");
    };
    assert_eq!(seq_id, "seq1");
    assert_eq!(source_feature_id, 7);
    assert_eq!(assay_kind, crate::engine::TranscriptAssayKind::SybrQpcr);
    assert_eq!(
        objective,
        crate::engine::TranscriptAssayPanelObjective::OnePerClass
    );
    assert_eq!(
        coverage_policy,
        crate::engine::TranscriptAssayCoveragePolicy::RequireAll
    );
    assert_eq!(
        assay_tier,
        crate::engine::TranscriptAssayUseTier::IsoformDiscrimination
    );
    assert_eq!(
        practicality
            .and_then(|policy| policy.preferred_amplicon_bp)
            .map(|range| (range.min_bp, range.max_bp)),
        Some((80, 160))
    );
    assert_eq!(
        serde_json::to_value(probe).unwrap(),
        serde_json::to_value(PrimerDesignSideConstraint::default()).unwrap()
    );
    assert_eq!(oligo_dt_5prime_risk_threshold_bp, Some(1800));
    assert_eq!(junctions.len(), 1);
    assert_eq!(junctions[0].junction_id, "JUC:test");
    assert_eq!(junction_evidence_paths, vec!["first.json", "second.json"]);
    assert_eq!(report_id.as_deref(), Some("panel_gui_test"));
}

#[test]
fn transcript_assay_panel_gui_builds_exact_preapproved_fallback_wrapper() {
    let dna = DNAsequence::from_sequence(&"ACGT".repeat(100)).unwrap();
    let mut area = MainAreaDna::new(dna, Some("seq1".to_string()), None);
    area.transcript_assay_panel_ui.source_feature_id = "7".to_string();
    area.transcript_assay_panel_ui.assay_kind = crate::engine::TranscriptAssayKind::SybrQpcr;
    area.transcript_assay_panel_ui.objective =
        crate::engine::TranscriptAssayPanelObjective::OnePerClass;
    area.transcript_assay_panel_ui.coverage_policy =
        crate::engine::TranscriptAssayCoveragePolicy::RequireAll;
    area.transcript_assay_panel_ui.report_id = "strict_gui_panel".to_string();
    area.transcript_assay_panel_ui
        .preapprove_informative_fallback = true;
    area.transcript_assay_panel_ui.fallback_max_assays = "3".to_string();
    area.transcript_assay_panel_ui
        .fallback_min_resolvable_size_difference_bp = "25".to_string();

    let operation = area
        .build_design_transcript_assay_panel_operation("seq1")
        .expect("pre-approved GUI operation");
    let Operation::DesignTranscriptAssayPanelWithFallback {
        strict_operation,
        fallback_submission,
        path,
    } = operation
    else {
        panic!("expected approval-bound fallback wrapper");
    };
    assert!(matches!(
        strict_operation.as_ref(),
        Operation::DesignTranscriptAssayPanel {
            coverage_policy: crate::engine::TranscriptAssayCoveragePolicy::RequireAll,
            objective: crate::engine::TranscriptAssayPanelObjective::OnePerClass,
            report_id: Some(report_id),
            ..
        } if report_id == "strict_gui_panel"
    ));
    assert_eq!(
        fallback_submission.mode,
        crate::engine::TranscriptAssayFallbackSubmissionMode::PreapprovedInformativePartial
    );
    assert_eq!(
        fallback_submission.fallback_report_id,
        "strict_gui_panel_informative_partial"
    );
    assert_eq!(fallback_submission.informative_selection.max_assays, 3);
    assert_eq!(
        fallback_submission
            .informative_selection
            .minimum_resolvable_size_difference_bp,
        25
    );
    assert!(
        fallback_submission
            .informative_selection
            .require_nonzero_incremental_value
    );
    assert!(path.is_none());
}

#[test]
fn transcript_assay_panel_gui_requires_both_preferred_range_bounds() {
    let dna = DNAsequence::from_sequence(&"ACGT".repeat(100)).unwrap();
    let mut area = MainAreaDna::new(dna, Some("seq1".to_string()), None);
    area.transcript_assay_panel_ui.source_feature_id = "7".to_string();
    area.transcript_assay_panel_ui.preferred_min_amplicon_bp = "80".to_string();

    let error = area
        .build_design_transcript_assay_panel_operation("seq1")
        .expect_err("one-sided preferred range must be rejected");
    assert!(error.contains("minimum and maximum must be supplied together"));
}

#[test]
fn transcript_assay_panel_gui_splicing_handoff_selects_group_and_mode() {
    let dna = DNAsequence::from_sequence(&"ACGT".repeat(20)).unwrap();
    let mut area = MainAreaDna::new(dna, Some("seq1".to_string()), None);
    let view = splicing_expert_presentation_test_view();

    area.seed_transcript_assay_panel_from_splicing_view(&view);

    assert_eq!(area.pcr_designer_mode, PcrDesignerMode::TranscriptPanels);
    assert_eq!(area.transcript_assay_panel_ui.source_feature_id, "7");
    assert_eq!(
        area.transcript_assay_panel_ui.report_id,
        "TEST_transcript_panel"
    );
}

#[test]
fn transcript_assay_panel_gui_reach_labels_keep_structural_absence_separate_from_rt_risk() {
    assert_eq!(
        MainAreaDna::transcript_assay_reach_short_label(
            crate::engine::TranscriptAssayOligoDtReachStatus::StructuralTargetAbsent,
        ),
        "target absent"
    );
    assert_eq!(
        MainAreaDna::transcript_assay_reach_short_label(
            crate::engine::TranscriptAssayOligoDtReachStatus::Elevated5PrimeRisk,
        ),
        "RT risk"
    );
    assert_eq!(
        MainAreaDna::transcript_assay_detection_label(
            crate::engine::TranscriptAssayDetectionStatus::SingleProduct,
            &[873],
        ),
        "873 bp"
    );
}

#[test]
fn transcript_assay_panel_gui_state_round_trips_without_cached_report() {
    let dna = DNAsequence::from_sequence("ACGT").unwrap();
    let mut area = MainAreaDna::new(dna, Some("seq1".to_string()), None);
    area.transcript_assay_panel_ui.source_feature_id = "9".to_string();
    area.pcr_designer_mode = PcrDesignerMode::TranscriptPanels;

    let encoded = serde_json::to_value(area.current_engine_ops_state()).unwrap();
    let decoded: super::EngineOpsUiState = serde_json::from_value(encoded).unwrap();

    assert_eq!(decoded.pcr_designer_mode, PcrDesignerMode::TranscriptPanels);
    assert_eq!(decoded.transcript_assay_panel_ui.source_feature_id, "9");
}

#[test]
fn transcript_assay_panel_gui_state_defaults_when_missing_from_saved_window_state() {
    let dna = DNAsequence::from_sequence("ACGT").unwrap();
    let area = MainAreaDna::new(dna, Some("seq1".to_string()), None);
    let mut value = serde_json::to_value(area.current_engine_ops_state()).unwrap();
    value
        .as_object_mut()
        .unwrap()
        .remove("transcript_assay_panel_ui");

    let decoded: super::EngineOpsUiState = serde_json::from_value(value).unwrap();

    assert_eq!(
        decoded.transcript_assay_panel_ui.assay_kind,
        crate::engine::TranscriptAssayKind::EndpointRtPcr
    );
    assert_eq!(
        decoded.transcript_assay_panel_ui.coverage_policy,
        crate::engine::TranscriptAssayCoveragePolicy::RequireAll
    );
    assert!(
        !decoded
            .transcript_assay_panel_ui
            .preapprove_informative_fallback
    );
}

#[test]
fn contextual_transcript_toggle_defaults_when_missing_in_serialized_engine_ops_state() {
    let dna = DNAsequence::from_sequence("ACGT").unwrap();
    let area = MainAreaDna::new(dna, None, None);
    let mut value = serde_json::to_value(area.current_engine_ops_state()).unwrap();
    value
        .as_object_mut()
        .unwrap()
        .remove("show_all_contextual_transcripts");
    let decoded: super::EngineOpsUiState = serde_json::from_value(value).unwrap();
    assert!(!decoded.show_all_contextual_transcripts);
}

#[test]
fn extended_top_panel_height_defaults_when_missing_in_serialized_engine_ops_state() {
    let dna = DNAsequence::from_sequence("ACGT").unwrap();
    let area = MainAreaDna::new(dna, None, None);
    let mut value = serde_json::to_value(area.current_engine_ops_state()).unwrap();
    value
        .as_object_mut()
        .unwrap()
        .remove("extended_top_panel_height_px");
    let decoded: super::EngineOpsUiState = serde_json::from_value(value).unwrap();
    assert!(
        (decoded.extended_top_panel_height_px - super::default_extended_top_panel_height_px())
            .abs()
            <= f32::EPSILON
    );
}

#[test]
fn simple_pcr_distance_defaults_when_missing_in_serialized_engine_ops_state() {
    let dna = DNAsequence::from_sequence("ACGT").unwrap();
    let area = MainAreaDna::new(dna, None, None);
    let mut value = serde_json::to_value(area.current_engine_ops_state()).unwrap();
    value
        .as_object_mut()
        .unwrap()
        .remove("simple_pcr_max_primer_distance_bp");
    let decoded: super::EngineOpsUiState = serde_json::from_value(value).unwrap();
    assert_eq!(
        decoded.simple_pcr_max_primer_distance_bp,
        super::default_simple_pcr_max_primer_distance_bp()
    );
}

#[test]
fn rmsk_materialization_controls_default_when_missing_in_serialized_engine_ops_state() {
    let dna = DNAsequence::from_sequence("ACGT").unwrap();
    let area = MainAreaDna::new(dna, None, None);
    let mut value = serde_json::to_value(area.current_engine_ops_state()).unwrap();
    let object = value.as_object_mut().unwrap();
    object.remove("rmsk_index_path");
    object.remove("rmsk_max_features");
    object.remove("rmsk_append_features");
    let decoded: super::EngineOpsUiState = serde_json::from_value(value).unwrap();
    assert_eq!(
        decoded.rmsk_index_path,
        crate::ucsc_rmsk::DEFAULT_UCSC_RMSK_INDEX_PATH
    );
    assert_eq!(decoded.rmsk_max_features, "5000");
    assert!(!decoded.rmsk_append_features);
}

#[test]
fn sync_contextual_transcript_visibility_filter_is_mode_aware() {
    let dna = DNAsequence::from_sequence("ACGT").unwrap();
    let mut area = MainAreaDna::new(dna, None, None);

    area.dna_presentation_mode = DnaPresentationMode::Region;
    area.show_all_contextual_transcripts = false;
    area.sync_contextual_transcript_visibility_filter();
    assert!(
        area.dna_display
            .read()
            .expect("DNA display lock poisoned")
            .show_contextual_transcript_features()
    );

    area.dna_presentation_mode = DnaPresentationMode::Cdna;
    area.show_all_contextual_transcripts = false;
    area.sync_contextual_transcript_visibility_filter();
    assert!(
        !area
            .dna_display
            .read()
            .expect("DNA display lock poisoned")
            .show_contextual_transcript_features()
    );

    area.show_all_contextual_transcripts = true;
    area.sync_contextual_transcript_visibility_filter();
    assert!(
        area.dna_display
            .read()
            .expect("DNA display lock poisoned")
            .show_contextual_transcript_features()
    );
}

#[test]
fn dna_presentation_mode_policy_gates_toolbar_groups() {
    assert!(!DnaPresentationMode::Genome.allows_roi_tools());
    assert!(!DnaPresentationMode::Genome.allows_derivation_tools());
    assert!(!DnaPresentationMode::Genome.allows_engine_shell_panels());

    assert!(DnaPresentationMode::Chromosomal.allows_roi_tools());
    assert!(!DnaPresentationMode::Chromosomal.allows_derivation_tools());
    assert!(!DnaPresentationMode::Chromosomal.allows_engine_shell_panels());

    assert!(DnaPresentationMode::Region.allows_roi_tools());
    assert!(DnaPresentationMode::Region.allows_derivation_tools());
    assert!(DnaPresentationMode::Region.allows_engine_shell_panels());

    assert!(DnaPresentationMode::Gene.allows_roi_tools());
    assert!(DnaPresentationMode::Gene.allows_derivation_tools());
    assert!(DnaPresentationMode::Gene.allows_engine_shell_panels());

    assert!(DnaPresentationMode::Cdna.allows_roi_tools());
    assert!(DnaPresentationMode::Cdna.allows_derivation_tools());
    assert!(DnaPresentationMode::Cdna.allows_engine_shell_panels());
}

#[test]
fn dotplot_ui_defaults_when_missing_in_serialized_engine_ops_state() {
    let dna = DNAsequence::from_sequence("ACGT").unwrap();
    let area = MainAreaDna::new(dna, None, None);
    let mut value = serde_json::to_value(area.current_engine_ops_state()).unwrap();
    value.as_object_mut().unwrap().remove("dotplot_ui");
    let decoded: super::EngineOpsUiState = serde_json::from_value(value).unwrap();
    assert_eq!(decoded.dotplot_ui.half_window_bp, "");
    assert_eq!(decoded.dotplot_ui.word_size, "7");
    assert_eq!(decoded.dotplot_ui.step_bp, "1");
    assert_eq!(decoded.dotplot_ui.max_mismatches, "0");
    assert_eq!(
        decoded.dotplot_ui.mode,
        crate::engine::DotplotMode::SelfReverseComplement
    );
}

#[test]
fn dotplot_half_window_default_normalizes_to_active_sequence_length() {
    let dna = DNAsequence::from_sequence("ACGTAC").unwrap();
    let mut area = MainAreaDna::new(dna, Some("seq1".to_string()), None);
    area.dotplot_ui.half_window_bp.clear();
    assert_eq!(area.dotplot_ui.half_window_bp, "");
    assert!(area.normalize_dotplot_half_window_default_if_needed());
    assert_eq!(area.dotplot_ui.half_window_bp, "6");
    assert!(!area.normalize_dotplot_half_window_default_if_needed());
}

#[test]
fn dotplot_half_window_manual_legacy_like_value_is_preserved() {
    let dna = DNAsequence::from_sequence("ACGTAC").unwrap();
    let mut area = MainAreaDna::new(dna, None, None);
    area.dotplot_ui.half_window_bp = "500".to_string();
    assert!(!area.normalize_dotplot_half_window_default_if_needed());
    assert_eq!(area.dotplot_ui.half_window_bp, "500");
}

#[test]
fn rna_reads_ui_defaults_when_missing_in_serialized_engine_ops_state() {
    let dna = DNAsequence::from_sequence("ACGT").unwrap();
    let area = MainAreaDna::new(dna, None, None);
    let mut value = serde_json::to_value(area.current_engine_ops_state()).unwrap();
    value.as_object_mut().unwrap().remove("rna_reads_ui");
    let decoded: super::EngineOpsUiState = serde_json::from_value(value).unwrap();
    assert_eq!(decoded.rna_reads_ui.kmer_len, "10");
    assert_eq!(decoded.rna_reads_ui.seed_stride_bp, "1");
    assert_eq!(decoded.rna_reads_ui.min_seed_hit_fraction, "0.30");
    assert_eq!(decoded.rna_reads_ui.min_unique_matched_kmers, "12");
    assert_eq!(decoded.rna_reads_ui.min_chain_consistency_fraction, "0.40");
    assert_eq!(decoded.rna_reads_ui.max_median_transcript_gap, "4.0");
    assert_eq!(decoded.rna_reads_ui.min_confirmed_exon_transitions, "1");
    assert_eq!(decoded.rna_reads_ui.min_transition_support_fraction, "0.05");
    assert_eq!(
        decoded.rna_reads_ui.origin_mode,
        crate::engine::RnaReadOriginMode::SingleGene
    );
    assert!(decoded.rna_reads_ui.target_gene_ids.is_empty());
    assert!(!decoded.rna_reads_ui.roi_seed_capture_enabled);
    assert_eq!(
        decoded.rna_reads_ui.scope,
        SplicingScopePreset::AllOverlappingAnyStrand
    );
    assert_eq!(
        decoded.rna_reads_ui.report_mode,
        crate::engine::RnaReadReportMode::Full
    );
    assert!(decoded.rna_reads_ui.checkpoint_path.is_empty());
    assert_eq!(decoded.rna_reads_ui.checkpoint_every_reads, "10000");
    assert!(!decoded.rna_reads_ui.resume_from_checkpoint);
}

#[test]
fn rna_read_evidence_ui_defaults_when_missing_in_serialized_engine_ops_state() {
    let dna = DNAsequence::from_sequence("ACGT").unwrap();
    let area = MainAreaDna::new(dna, None, None);
    let mut value = serde_json::to_value(area.current_engine_ops_state()).unwrap();
    value
        .as_object_mut()
        .unwrap()
        .remove("rna_read_evidence_ui");
    let decoded: super::EngineOpsUiState = serde_json::from_value(value).unwrap();
    assert!(decoded.rna_read_evidence_ui.selected_report_id.is_empty());
    assert!(decoded.rna_read_evidence_ui.score_density_use_log_scale);
}

#[test]
fn rna_read_concatemer_ui_defaults_when_missing_in_serialized_engine_ops_state() {
    let dna = DNAsequence::from_sequence("ACGT").unwrap();
    let area = MainAreaDna::new(dna, None, None);
    let mut value = serde_json::to_value(area.current_engine_ops_state()).unwrap();
    value
        .as_object_mut()
        .unwrap()
        .remove("rna_read_concatemer_ui");
    let decoded: super::EngineOpsUiState = serde_json::from_value(value).unwrap();
    assert_eq!(
        decoded.rna_read_concatemer_ui.selection,
        RnaReadHitSelection::Aligned
    );
    assert_eq!(
        decoded.rna_read_concatemer_ui.subset_mode,
        RnaReadConcatemerSubsetMode::AllMatchingRows
    );
    assert_eq!(decoded.rna_read_concatemer_ui.limit, "50");
}

#[test]
fn current_rna_read_concatemer_request_uses_selected_rows_and_multiline_paths() {
    let dna = DNAsequence::from_sequence("ACGT").unwrap();
    let mut area = MainAreaDna::new(dna, None, None);
    area.rna_read_concatemer_ui.selection = RnaReadHitSelection::Aligned;
    area.rna_read_concatemer_ui.subset_mode = RnaReadConcatemerSubsetMode::SelectedRowsOnly;
    area.rna_read_concatemer_ui.limit = "25".to_string();
    area.rna_read_concatemer_ui.adapter_fasta_path = "/tmp/adapters.fa".to_string();
    area.rna_read_concatemer_ui.transcript_fasta_paths_text =
        "/tmp/cdna.fa.gz\n\n/tmp/ncrna.fa.gz".to_string();
    area.rna_read_concatemer_ui.transcript_index_paths_text =
        "/tmp/human.index.json\n/tmp/extra.index.json".to_string();
    area.rna_read_concatemer_ui.fragment_max_parts = "0".to_string();
    area.rna_seed_selected_record_indices = [8usize, 2usize].into_iter().collect();

    let (selection, limit, selected_record_indices, settings) =
        area.current_rna_read_concatemer_request().unwrap();

    assert_eq!(selection, RnaReadHitSelection::Aligned);
    assert_eq!(limit, 25);
    assert_eq!(selected_record_indices, vec![2, 8]);
    assert_eq!(
        settings.adapter_fasta_path.as_deref(),
        Some("/tmp/adapters.fa")
    );
    assert_eq!(
        settings.transcript_fasta_paths,
        vec![
            "/tmp/cdna.fa.gz".to_string(),
            "/tmp/ncrna.fa.gz".to_string()
        ]
    );
    assert_eq!(
        settings.transcript_index_paths,
        vec![
            "/tmp/human.index.json".to_string(),
            "/tmp/extra.index.json".to_string()
        ]
    );
    assert_eq!(settings.fragment_max_parts, 0);
}

#[test]
fn rna_reads_ui_checkpoint_defaults_when_missing_from_partial_state() {
    let dna = DNAsequence::from_sequence("ACGT").unwrap();
    let area = MainAreaDna::new(dna, None, None);
    let mut value = serde_json::to_value(area.current_engine_ops_state()).unwrap();
    let rna = value
        .as_object_mut()
        .unwrap()
        .get_mut("rna_reads_ui")
        .and_then(|v| v.as_object_mut())
        .expect("rna_reads_ui object");
    rna.remove("seed_stride_bp");
    rna.remove("report_mode");
    rna.remove("checkpoint_path");
    rna.remove("checkpoint_every_reads");
    rna.remove("resume_from_checkpoint");
    let decoded: super::EngineOpsUiState = serde_json::from_value(value).unwrap();
    assert_eq!(decoded.rna_reads_ui.seed_stride_bp, "1");
    assert_eq!(
        decoded.rna_reads_ui.report_mode,
        crate::engine::RnaReadReportMode::Full
    );
    assert!(decoded.rna_reads_ui.checkpoint_path.is_empty());
    assert_eq!(decoded.rna_reads_ui.checkpoint_every_reads, "10000");
    assert!(!decoded.rna_reads_ui.resume_from_checkpoint);
}

#[test]
fn parse_rna_target_gene_ids_splits_and_deduplicates_case_insensitive() {
    let genes = MainAreaDna::parse_rna_target_gene_ids("TP73, tp53 TP73;  tp63");
    assert_eq!(
        genes,
        vec!["TP73".to_string(), "tp53".to_string(), "tp63".to_string()]
    );
}

#[test]
fn rna_read_scope_selection_label_mentions_target_gene_when_applicable() {
    let view = SplicingExpertView {
        seq_id: "seq1".to_string(),
        target_feature_id: 17,
        scope: SplicingScopePreset::AllOverlappingAnyStrand,
        group_label: "TP73".to_string(),
        strand: "+".to_string(),
        region_start_1based: 1,
        region_end_1based: 4,
        transcript_count: 0,
        unique_exon_count: 0,
        instruction: String::new(),
        presentation_fingerprint_sha256: String::new(),
        transcripts: vec![],
        unique_exons: vec![],
        matrix_rows: vec![],
        boundaries: vec![],
        intron_signals: vec![],
        junctions: vec![],
        events: vec![],
    };
    assert_eq!(
        MainAreaDna::rna_read_scope_selection_label(
            &view,
            SplicingScopePreset::TargetGroupTargetStrand
        ),
        "Target gene/group TP73 (target-gene strand)"
    );
    assert_eq!(
        MainAreaDna::rna_read_scope_selection_label(
            &view,
            SplicingScopePreset::AllOverlappingAnyStrand
        ),
        "All overlapping genes incl. antisense (any strand)"
    );
}

#[test]
fn rna_read_mapping_button_hover_text_guides_when_no_feature_is_selected() {
    let hover = MainAreaDna::rna_read_mapping_button_hover_text(None);
    assert!(hover.contains("Select an mRNA"));
    assert!(hover.contains("feature first"));
}

#[test]
fn rna_read_scope_cell_included_matches_scope_flags() {
    assert!(MainAreaDna::rna_read_scope_cell_included(
        SplicingScopePreset::AllOverlappingAnyStrand,
        false,
        false,
    ));
    assert!(!MainAreaDna::rna_read_scope_cell_included(
        SplicingScopePreset::TargetGroupAnyStrand,
        false,
        true,
    ));
    assert!(!MainAreaDna::rna_read_scope_cell_included(
        SplicingScopePreset::AllOverlappingTargetStrand,
        true,
        false,
    ));
    assert!(MainAreaDna::rna_read_scope_cell_included(
        SplicingScopePreset::TargetGroupTargetStrand,
        true,
        true,
    ));
}

#[test]
fn rna_read_gene_scope_summary_mentions_explicit_sparse_gene_list() {
    let view = SplicingExpertView {
        seq_id: "seq1".to_string(),
        target_feature_id: 17,
        scope: SplicingScopePreset::AllOverlappingAnyStrand,
        group_label: "TP73".to_string(),
        strand: "+".to_string(),
        region_start_1based: 10,
        region_end_1based: 50,
        transcript_count: 0,
        unique_exon_count: 0,
        instruction: String::new(),
        presentation_fingerprint_sha256: String::new(),
        transcripts: vec![],
        unique_exons: vec![],
        matrix_rows: vec![],
        boundaries: vec![],
        intron_signals: vec![],
        junctions: vec![],
        events: vec![],
    };
    let (summary, _color) = MainAreaDna::rna_read_gene_scope_summary(
        &view,
        SplicingScopePreset::AllOverlappingTargetStrand,
        RnaReadOriginMode::MultiGeneSparse,
        "TP73, TP53",
    );
    assert!(
        summary
            .contains("all genes overlapping seq1:10..50 on the selected target gene/group strand")
    );
    assert!(summary.contains("TP73, TP53"));
}

#[test]
fn latest_matching_rna_read_report_id_prefers_most_recent_summary() {
    let summaries = vec![
        RnaReadInterpretationReportSummary {
            report_id: "older".to_string(),
            generated_at_unix_ms: 10,
            ..RnaReadInterpretationReportSummary {
                report_id: String::new(),
                generated_at_unix_ms: 0,
                report_mode: RnaReadReportMode::Full,
                seq_id: "seq1".to_string(),
                op_id: None,
                run_id: None,
                profile: RnaReadInterpretationProfile::NanoporeCdnaV1,
                input_path: String::new(),
                input_format: RnaReadInputFormat::Fasta,
                seed_feature_id: 7,
                scope: SplicingScopePreset::TargetGroupTargetStrand,
                origin_mode: RnaReadOriginMode::SingleGene,
                input_orientation_mode: "cdna_oriented".to_string(),
                input_orientation_label: "cDNA-oriented".to_string(),
                target_gene_count: 0,
                roi_seed_capture_enabled: false,
                read_count_total: 0,
                read_count_seed_passed: 0,
                read_count_aligned: 0,
                retained_count_msa_eligible: 0,
            }
        },
        RnaReadInterpretationReportSummary {
            report_id: "newer".to_string(),
            generated_at_unix_ms: 20,
            ..RnaReadInterpretationReportSummary {
                report_id: String::new(),
                generated_at_unix_ms: 0,
                report_mode: RnaReadReportMode::Full,
                seq_id: "seq1".to_string(),
                op_id: None,
                run_id: None,
                profile: RnaReadInterpretationProfile::NanoporeCdnaV1,
                input_path: String::new(),
                input_format: RnaReadInputFormat::Fasta,
                seed_feature_id: 7,
                scope: SplicingScopePreset::TargetGroupTargetStrand,
                origin_mode: RnaReadOriginMode::SingleGene,
                input_orientation_mode: "cdna_oriented".to_string(),
                input_orientation_label: "cDNA-oriented".to_string(),
                target_gene_count: 0,
                roi_seed_capture_enabled: false,
                read_count_total: 0,
                read_count_seed_passed: 0,
                read_count_aligned: 0,
                retained_count_msa_eligible: 0,
            }
        },
    ];
    assert_eq!(
        MainAreaDna::latest_matching_rna_read_report_id(&summaries).as_deref(),
        Some("older"),
        "summaries are expected newest-first before selection"
    );
}

#[test]
fn open_rna_read_mapping_workspace_seeds_report_id_from_selected_evidence_report() {
    let dna = DNAsequence::from_sequence("ACGT").unwrap();
    let mut area = MainAreaDna::new(dna, Some("seq1".to_string()), None);
    area.rna_read_evidence_ui.selected_report_id = "tp73_saved".to_string();
    let view = SplicingExpertView {
        seq_id: "seq1".to_string(),
        target_feature_id: 17,
        scope: SplicingScopePreset::AllOverlappingAnyStrand,
        group_label: "TP73".to_string(),
        strand: "+".to_string(),
        region_start_1based: 1,
        region_end_1based: 4,
        transcript_count: 0,
        unique_exon_count: 0,
        instruction: String::new(),
        presentation_fingerprint_sha256: String::new(),
        transcripts: vec![],
        unique_exons: vec![],
        matrix_rows: vec![],
        boundaries: vec![],
        intron_signals: vec![],
        junctions: vec![],
        events: vec![],
    };

    area.open_rna_read_mapping_workspace_for_view(&view);
    assert!(area.show_rna_read_mapping_window);
    assert!(area.rna_read_mapping_window_pending_initial_render);
    assert!(area.rna_read_mapping_window_focus_requested);
    assert_eq!(area.rna_read_mapping_window_feature_id, Some(17));
    assert_eq!(area.rna_reads_ui.report_id, "tp73_saved");
}

#[test]
fn open_rna_read_mapping_workspace_replaces_stale_report_id_with_matching_report() {
    let dna = DNAsequence::from_sequence("ACGT").unwrap();
    let mut state = ProjectState::default();
    state.sequences.insert("seq1".to_string(), dna.clone());
    let engine = Arc::new(RwLock::new(GentleEngine::from_state(state)));
    engine
        .write()
        .expect("engine")
        .commit_rna_read_report(RnaReadInterpretationReport {
            report_id: "other_locus".to_string(),
            seq_id: "seq1".to_string(),
            seed_feature_id: 9,
            generated_at_unix_ms: 2,
            ..RnaReadInterpretationReport::default()
        })
        .expect("commit stale report");
    engine
        .write()
        .expect("engine")
        .commit_rna_read_report(RnaReadInterpretationReport {
            report_id: "tp73_saved".to_string(),
            seq_id: "seq1".to_string(),
            seed_feature_id: 17,
            generated_at_unix_ms: 1,
            ..RnaReadInterpretationReport::default()
        })
        .expect("commit matching report");
    let mut area = MainAreaDna::new(dna, Some("seq1".to_string()), Some(engine));
    area.rna_read_evidence_ui.selected_report_id = "other_locus".to_string();
    area.rna_reads_ui.report_id = "other_locus".to_string();
    let view = SplicingExpertView {
        seq_id: "seq1".to_string(),
        target_feature_id: 17,
        scope: SplicingScopePreset::AllOverlappingAnyStrand,
        group_label: "TP73".to_string(),
        strand: "+".to_string(),
        region_start_1based: 1,
        region_end_1based: 4,
        transcript_count: 0,
        unique_exon_count: 0,
        instruction: String::new(),
        presentation_fingerprint_sha256: String::new(),
        transcripts: vec![],
        unique_exons: vec![],
        matrix_rows: vec![],
        boundaries: vec![],
        intron_signals: vec![],
        junctions: vec![],
        events: vec![],
    };

    area.open_rna_read_mapping_workspace_for_view(&view);

    assert_eq!(area.rna_reads_ui.report_id, "tp73_saved");
}

#[test]
fn open_current_rna_read_mapping_workspace_uses_selected_splicing_feature() {
    let mut dna =
        DNAsequence::from_sequence("AAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAA").expect("sequence");
    dna.features_mut().push(Feature {
        kind: "mRNA".into(),
        location: Location::Join(vec![
            Location::simple_range(2, 8),
            Location::simple_range(12, 20),
            Location::simple_range(26, 34),
        ]),
        qualifiers: vec![
            ("gene".into(), Some("GENE1".to_string())),
            ("transcript_id".into(), Some("NM_TEST_1".to_string())),
            ("label".into(), Some("NM_TEST_1".to_string())),
        ],
    });
    let mut state = ProjectState::default();
    state.sequences.insert("seq_gene".to_string(), dna.clone());
    let engine = Arc::new(RwLock::new(GentleEngine::from_state(state)));
    let mut area = MainAreaDna::new(dna, Some("seq_gene".to_string()), Some(engine));

    area.focus_feature(0);

    let view = area
        .open_current_rna_read_mapping_workspace()
        .expect("open RNA-read Mapping from current selection");

    assert!(area.show_rna_read_mapping_window);
    assert!(area.rna_read_mapping_window_focus_requested);
    assert_eq!(view.seq_id, "seq_gene");
    assert_eq!(view.target_feature_id, 0);
    assert_eq!(view.group_label, "GENE1");
    assert_eq!(area.rna_read_mapping_window_feature_id, Some(0));
}

#[test]
fn open_current_rna_read_mapping_workspace_falls_back_when_description_cache_is_empty() {
    let mut dna =
        DNAsequence::from_sequence("AAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAA").expect("sequence");
    dna.features_mut().push(Feature {
        kind: "mRNA".into(),
        location: Location::Join(vec![
            Location::simple_range(2, 8),
            Location::simple_range(12, 20),
            Location::simple_range(26, 34),
        ]),
        qualifiers: vec![
            ("gene".into(), Some("GENE1".to_string())),
            ("transcript_id".into(), Some("NM_TEST_1".to_string())),
            ("label".into(), Some("NM_TEST_1".to_string())),
        ],
    });
    let mut state = ProjectState::default();
    state.sequences.insert("seq_gene".to_string(), dna.clone());
    let engine = Arc::new(RwLock::new(GentleEngine::from_state(state)));
    let mut area = MainAreaDna::new(dna, Some("seq_gene".to_string()), Some(engine));

    area.focus_feature(0);
    area.description_cache_expert_view = None;
    area.description_cache_expert_error = None;

    let view = area
        .open_current_rna_read_mapping_workspace()
        .expect("open RNA-read Mapping from current selection without cached expert view");

    assert!(area.show_rna_read_mapping_window);
    assert!(area.rna_read_mapping_window_focus_requested);
    assert_eq!(view.seq_id, "seq_gene");
    assert_eq!(view.target_feature_id, 0);
    assert_eq!(view.group_label, "GENE1");
}

#[test]
fn open_rna_read_mapping_for_feature_opens_workspace_on_explicit_request() {
    let mut dna =
        DNAsequence::from_sequence("AAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAA").expect("sequence");
    dna.features_mut().push(Feature {
        kind: "gene".into(),
        location: Location::simple_range(2, 34),
        qualifiers: vec![
            ("gene".into(), Some("GENE1".to_string())),
            ("label".into(), Some("GENE1".to_string())),
        ],
    });
    dna.features_mut().push(Feature {
        kind: "mRNA".into(),
        location: Location::Join(vec![
            Location::simple_range(2, 8),
            Location::simple_range(12, 20),
            Location::simple_range(26, 34),
        ]),
        qualifiers: vec![
            ("gene".into(), Some("GENE1".to_string())),
            ("transcript_id".into(), Some("NM_TEST_1".to_string())),
            ("label".into(), Some("NM_TEST_1".to_string())),
        ],
    });
    let mut state = ProjectState::default();
    state.sequences.insert("seq_gene".to_string(), dna.clone());
    let engine = Arc::new(RwLock::new(GentleEngine::from_state(state)));
    let mut area = MainAreaDna::new(dna, Some("seq_gene".to_string()), Some(engine));

    let opened = area.open_rna_read_mapping_for_feature(0, "test");

    assert!(opened);
    assert!(area.show_rna_read_mapping_window);
    assert_eq!(area.rna_read_mapping_window_feature_id, Some(0));
    match area.description_cache_expert_view.as_ref() {
        Some(FeatureExpertView::Splicing(view)) => {
            assert_eq!(view.target_feature_id, 0);
            assert_eq!(view.group_label, "GENE1");
        }
        other => panic!("expected splicing expert view for mapping action, got {other:?}"),
    }
}

#[test]
fn open_variant_followup_for_feature_seeds_window_from_variation_feature() {
    let mut dna =
        DNAsequence::from_sequence("AAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAA").expect("sequence");
    dna.features_mut().push(Feature {
        kind: "variation".into(),
        location: Location::simple_range(10, 11),
        qualifiers: vec![
            ("label".into(), Some("rs9923231".to_string())),
            ("db_xref".into(), Some("dbSNP:rs9923231".to_string())),
            ("gene".into(), Some("VKORC1".to_string())),
            ("vcf_ref".into(), Some("C".to_string())),
            ("vcf_alt".into(), Some("A,G,T".to_string())),
        ],
    });
    let mut area = MainAreaDna::new(dna, Some("vkorc1_context".to_string()), None);

    let opened = area.open_variant_followup_for_feature(0, "test");

    assert!(opened);
    assert!(area.show_variant_followup_window);
    assert!(area.variant_followup_window_pending_initial_render);
    assert!(area.variant_followup_window_focus_requested);
    assert_eq!(area.variant_followup_ui.source_seq_id, "vkorc1_context");
    assert_eq!(area.variant_followup_ui.source_feature_id, Some(0));
    assert_eq!(area.variant_followup_ui.variant_label_or_id, "rs9923231");
    assert_eq!(area.variant_followup_ui.gene_label, "VKORC1");
    assert_eq!(
        area.variant_followup_ui.fragment_output_id,
        "vkorc1_rs9923231_promoter_fragment"
    );
    assert_eq!(
        area.variant_followup_ui.reference_output_id,
        "vkorc1_rs9923231_promoter_reference"
    );
    assert_eq!(
        area.variant_followup_ui.alternate_output_id,
        "vkorc1_rs9923231_promoter_alternate"
    );
    assert_eq!(area.variant_followup_ui.alternate_allele, "");
    assert_eq!(area.variant_followup_ui.score_track_motifs, "SP1");
    assert_eq!(
        area.variant_followup_ui.score_track_value_kind,
        TfbsScoreTrackValueKind::LlrBits
    );
    assert!(area.variant_followup_ui.score_track_clip_negative);
    assert_eq!(
        area.variant_followup_ui.tfbs_track_similarity_anchor_motif,
        ""
    );
    assert!(
        area.variant_followup_ui
            .tfbs_track_similarity_all_candidates
    );
    assert_eq!(area.variant_followup_ui.tfbs_track_similarity_limit, "25");
    assert_eq!(
        area.variant_followup_ui
            .tfbs_track_similarity_ranking_metric,
        TfbsTrackSimilarityRankingMetric::SmoothedSpearman
    );
    assert!(
        !area
            .variant_followup_ui
            .tfbs_track_similarity_include_remote_metadata
    );
    assert!(
        area.variant_followup_ui
            .cached_tfbs_track_similarity
            .is_none()
    );
    assert!(
        area.variant_followup_ui
            .cached_alternative_promoter_comparison
            .is_none()
    );
}

fn synthetic_multiallelic_promoter_pair_area() -> (MainAreaDna, Arc<RwLock<GentleEngine>>) {
    // Hand-crafted adapter regression, not a human VKORC1 sequence or assay claim.
    let mut dna = DNAsequence::from_sequence("AAAAAACAAAAAAAAAAAAA").unwrap();
    dna.features_mut().push(Feature {
        kind: "variation".into(),
        location: Location::simple_range(6, 7),
        qualifiers: vec![
            ("label".into(), Some("rs9923231".into())),
            ("gene".into(), Some("VKORC1".into())),
            ("vcf_ref".into(), Some("C".into())),
            ("vcf_alt".into(), Some("A,G,T".into())),
        ],
    });
    let input = "vkorc1_rs9923231_promoter_fragment";
    let mut state = ProjectState::default();
    state.sequences.insert(input.into(), dna.clone());
    let engine = Arc::new(RwLock::new(GentleEngine::from_state(state)));
    let mut area = MainAreaDna::new(dna, Some(input.into()), Some(engine.clone()));
    assert!(area.open_variant_followup_for_feature(0, "synthetic pair regression"));
    area.variant_followup_ui.reference_output_id = "reviewed_reference".into();
    area.variant_followup_ui.alternate_output_id = "reviewed_alternate".into();
    (area, engine)
}

#[test]
fn promoter_pair_multiallelic_refusal_preserves_project_and_history() {
    let (mut area, engine) = synthetic_multiallelic_promoter_pair_area();
    let before = serde_json::to_value(engine.read().unwrap().state()).unwrap();
    let journal_before = engine.read().unwrap().journal_len();
    let active_before = area.seq_id.clone();
    area.materialize_variant_followup_alleles();
    assert!(
        area.op_status.contains("choose one explicitly"),
        "{}",
        area.op_status
    );
    assert_eq!(
        serde_json::to_value(engine.read().unwrap().state()).unwrap(),
        before
    );
    assert_eq!(engine.read().unwrap().journal_len(), journal_before);
    assert_eq!(area.seq_id, active_before);
    assert!(area.last_created_seq_ids.is_empty());
}

#[test]
fn promoter_pair_explicit_t_matches_shared_engine_and_differs_at_one_base() {
    let (mut area, engine) = synthetic_multiallelic_promoter_pair_area();
    let before = engine.read().unwrap().state().clone();
    let mut oracle = GentleEngine::from_state(before.clone());
    for (allele, output_id, alternate_allele) in [
        (
            crate::engine::VariantAlleleChoice::Reference,
            "reviewed_reference",
            None,
        ),
        (
            crate::engine::VariantAlleleChoice::Alternate,
            "reviewed_alternate",
            Some("T".into()),
        ),
    ] {
        oracle
            .apply(Operation::MaterializeVariantAllele {
                input: "vkorc1_rs9923231_promoter_fragment".into(),
                variant_label_or_id: Some("rs9923231".into()),
                allele,
                alternate_allele,
                output_id: Some(output_id.into()),
            })
            .unwrap();
    }
    area.variant_followup_ui.alternate_allele = "T".into();
    area.materialize_variant_followup_alleles();
    let guard = engine.read().unwrap();
    assert_eq!(guard.journal_len(), 2);
    let reference = &guard.state().sequences["reviewed_reference"];
    let alternate = &guard.state().sequences["reviewed_alternate"];
    let differences: Vec<_> = reference
        .forward_bytes()
        .iter()
        .zip(alternate.forward_bytes())
        .enumerate()
        .filter_map(|(index, (left, right))| (left != right).then_some((index, *left, *right)))
        .collect();
    assert_eq!(reference.len(), alternate.len());
    assert_eq!(differences, vec![(6, b'C', b'T')]);
    for id in ["reviewed_reference", "reviewed_alternate"] {
        assert_eq!(
            guard.state().sequences[id].forward_bytes(),
            oracle.state().sequences[id].forward_bytes()
        );
        assert_eq!(
            guard.state().sequences[id].features(),
            oracle.state().sequences[id].features()
        );
    }
    assert_eq!(
        guard.state().sequences["vkorc1_rs9923231_promoter_fragment"].forward_bytes(),
        before.sequences["vkorc1_rs9923231_promoter_fragment"].forward_bytes()
    );
    assert_eq!(
        area.last_created_seq_ids,
        vec!["reviewed_reference", "reviewed_alternate"]
    );
}

#[test]
fn promoter_pair_invalid_explicit_allele_rolls_back_reference() {
    let (mut area, engine) = synthetic_multiallelic_promoter_pair_area();
    let before = serde_json::to_value(engine.read().unwrap().state()).unwrap();
    area.variant_followup_ui.alternate_allele = "C".into();
    area.materialize_variant_followup_alleles();
    assert!(
        area.op_status.contains("not present in vcf_alt"),
        "{}",
        area.op_status
    );
    assert_eq!(
        serde_json::to_value(engine.read().unwrap().state()).unwrap(),
        before
    );
    assert_eq!(engine.read().unwrap().journal_len(), 0);
}

#[cfg(feature = "gui-test-support")]
#[test]
fn promoter_pair_button_is_reachable_without_horizontal_scrolling() {
    let (mut area, engine) = synthetic_multiallelic_promoter_pair_area();
    area.variant_followup_ui.alternate_allele = "T".into();
    let ctx = egui::Context::default();
    ctx.set_embed_viewports(true);
    let screen_rect = egui::Rect::from_min_size(egui::Pos2::ZERO, egui::vec2(1600.0, 1000.0));
    let mut pointer = egui::Pos2::ZERO;
    let mut reachable = false;
    for frame in 0..64 {
        ctx.begin_pass(egui::RawInput {
            screen_rect: Some(screen_rect),
            time: Some(frame as f64 * 0.1),
            events: vec![
                egui::Event::PointerMoved(pointer),
                egui::Event::MouseWheel {
                    unit: egui::MouseWheelUnit::Point,
                    source: egui::MouseWheelSource::Unknown,
                    delta: egui::vec2(0.0, -120.0),
                    phase: egui::TouchPhase::Move,
                    modifiers: egui::Modifiers::default(),
                },
            ],
            ..Default::default()
        });
        crate::gui_test_support::begin_frame(&ctx);
        area.render_variant_followup_window(&ctx);
        let _ = crate::egui_compat::end_test_pass(&ctx);
        let snapshot = crate::gui_test_support::snapshot(&ctx);
        if snapshot.items.iter().any(|item| {
            item.semantic_id == crate::tutorial_gui_semantics::PROMOTER_MATERIALIZE_PAIR
                && item.state.visible
                && item.state.enabled
                && item.rect_logical_points.max_x - item.rect_logical_points.min_x > 100.0
        }) {
            reachable = true;
            break;
        }
        if let Some(panel) = snapshot
            .items
            .iter()
            .find(|item| item.semantic_id == crate::tutorial_gui_semantics::PROMOTER_PANEL)
        {
            let rect = panel.rect_logical_points;
            pointer = egui::pos2(rect.min_x + 12.0, (rect.min_y + rect.max_y) * 0.5);
        }
    }
    assert!(
        reachable,
        "pair action must not require horizontal scrolling"
    );
    assert_eq!(engine.read().unwrap().state().sequences.len(), 1);
    assert_eq!(engine.read().unwrap().journal_len(), 0);
}

#[test]
fn promoter_action_rows_wrap_to_viewport_after_wide_grid() {
    // Hand-crafted egui geometry, not a native screenshot or biological fixture.
    for width in [760.0, 980.0] {
        for bounded in [false, true] {
            let ctx = egui::Context::default();
            let mut rects = Vec::new();
            let mut clip = egui::Rect::NOTHING;
            for frame in 0..3 {
                ctx.begin_pass(egui::RawInput {
                    screen_rect: Some(egui::Rect::from_min_size(
                        egui::Pos2::ZERO,
                        egui::vec2(width, 520.0),
                    )),
                    time: Some(frame as f64 * 0.1),
                    ..Default::default()
                });
                crate::egui_compat::show_central_panel_for_test_context(
                    &ctx,
                    egui::CentralPanel::default(),
                    |ui| {
                        egui::ScrollArea::both().show(ui, |ui| {
                            egui::Grid::new("wide_promoter_parameters").show(ui, |ui| {
                                ui.allocate_space(egui::vec2(2300.0, 20.0));
                                ui.end_row();
                            });
                            clip = ui.clip_rect();
                            assert!(ui.available_width() > clip.width() * 2.0);
                            let actions = |ui: &mut egui::Ui| {
                                (0..8)
                                    .map(|index| {
                                        ui.add_sized(
                                            [250.0, 24.0],
                                            egui::Button::new(format!("Action {index}")),
                                        )
                                        .rect
                                    })
                                    .collect::<Vec<_>>()
                            };
                            rects = if bounded {
                                MainAreaDna::promoter_viewport_action_row(ui, actions).inner
                            } else {
                                ui.horizontal_wrapped(actions).inner
                            };
                        });
                    },
                );
                crate::egui_compat::discard_test_pass_output(&ctx);
            }
            assert_eq!(rects.len(), 8);
            if bounded {
                assert!(rects.iter().all(|rect| {
                    rect.left() >= clip.left() - 0.5 && rect.right() <= clip.right() + 0.5
                }));
                assert!(rects.last().unwrap().top() > rects[0].top());
            } else {
                assert!(
                    rects.iter().any(|rect| rect.right() > clip.right()),
                    "the fixture must reproduce content-width wrapping"
                );
            }
        }
    }
}

#[cfg(feature = "gui-test-support")]
#[test]
fn promoter_action_rows_are_readable_without_horizontal_scrolling() {
    let expected = BTreeSet::from([
        "Show TF score tracks",
        "Show TFBS similarity ranking",
        "Export TF score tracks SVG...",
        "Export TF correlation SVG...",
        "Export TFBS similarity JSON...",
        "Annotate promoter windows",
        "Compare alternative promoters",
        "Compare isoform evidence",
        "Build evidence matrix",
        "Summarize expression evidence",
        "Resolve ortholog cohort",
        "Compare ortholog promoters",
        "Summarize promoter context",
        "Propose reporter fragment",
        "Export promoter comparison JSON...",
        "Export evidence matrix JSON...",
        "Export expression JSON...",
        "Export isoform comparison JSON...",
        "Export ortholog cohort JSON...",
        "Export ortholog comparison JSON...",
        "Extract recommended fragment",
        "Preview luciferase pair",
        "Export handoff bundle",
    ]);
    for screen_width in [1000.0, 1600.0] {
        let (mut area, engine) = synthetic_multiallelic_promoter_pair_area();
        area.variant_followup_ui.alternate_allele = "T".into();
        let before = serde_json::to_value(engine.read().unwrap().state()).unwrap();
        let ctx = egui::Context::default();
        ctx.set_embed_viewports(true);
        let mut pointer = egui::Pos2::ZERO;
        let mut seen = BTreeSet::new();
        for frame in 0..64 {
            ctx.begin_pass(egui::RawInput {
                screen_rect: Some(egui::Rect::from_min_size(
                    egui::Pos2::ZERO,
                    egui::vec2(screen_width, 1000.0),
                )),
                time: Some(frame as f64 * 0.1),
                events: vec![
                    egui::Event::PointerMoved(pointer),
                    egui::Event::MouseWheel {
                        unit: egui::MouseWheelUnit::Point,
                        source: egui::MouseWheelSource::Unknown,
                        delta: egui::vec2(0.0, -120.0),
                        phase: egui::TouchPhase::Move,
                        modifiers: egui::Modifiers::default(),
                    },
                ],
                ..Default::default()
            });
            crate::gui_test_support::begin_frame(&ctx);
            area.render_variant_followup_window(&ctx);
            let output = crate::egui_compat::end_test_pass(&ctx);
            for clipped in output.shapes {
                let mut texts = Vec::new();
                collect_rendered_text_rects_from_shape(&clipped.shape, &mut texts);
                for (text, rect) in texts {
                    if expected.contains(text.as_str())
                        && clipped.clip_rect.expand(0.5).contains_rect(rect)
                    {
                        seen.insert(text);
                    }
                }
            }
            let snapshot = crate::gui_test_support::snapshot(&ctx);
            if let Some(panel) = snapshot
                .items
                .iter()
                .find(|item| item.semantic_id == crate::tutorial_gui_semantics::PROMOTER_PANEL)
            {
                let rect = panel.rect_logical_points;
                pointer = egui::pos2(rect.min_x + 12.0, (rect.min_y + rect.max_y) * 0.5);
            }
            if seen.len() == expected.len() {
                break;
            }
        }
        let missing: Vec<_> = expected
            .iter()
            .copied()
            .filter(|label| !seen.contains(*label))
            .collect();
        assert!(missing.is_empty(), "width {screen_width}: {missing:?}");
        assert_eq!(
            serde_json::to_value(engine.read().unwrap().state()).unwrap(),
            before
        );
        assert_eq!(engine.read().unwrap().journal_len(), 0);
    }
}

#[test]
fn variant_followup_allele_pair_preflights_before_creation_and_retries_without_orphans() {
    crate::test_support::run_heavy_test(
        "variant_followup_allele_pair_preflights_before_creation_and_retries_without_orphans",
        variant_followup_allele_pair_preflights_before_creation_and_retries_without_orphans_on_fixture_stack,
    );
}

fn variant_followup_allele_pair_preflights_before_creation_and_retries_without_orphans_on_fixture_stack()
 {
    // Hand-crafted multi-allelic SNV; not a real locus or biological assertion.
    let mut dna = DNAsequence::from_sequence("ACCGT").expect("synthetic DNA");
    dna.features_mut().push(Feature {
        kind: "variation".into(),
        location: Location::simple_range(2, 3),
        qualifiers: vec![
            ("label".into(), Some("rsSynthetic".to_string())),
            ("vcf_ref".into(), Some("C".to_string())),
            ("vcf_alt".into(), Some("A,G,T".to_string())),
        ],
    });
    let mut state = ProjectState::default();
    state.sequences.insert("fragment".to_string(), dna.clone());
    let engine = Arc::new(RwLock::new(GentleEngine::from_state(state)));
    let mut area = MainAreaDna::new(dna, Some("fragment".to_string()), Some(engine.clone()));
    area.variant_followup_ui.fragment_output_id = "fragment".to_string();
    area.variant_followup_ui.reference_output_id = "pair_reference".to_string();
    area.variant_followup_ui.alternate_output_id = "pair_alternate".to_string();
    area.variant_followup_ui.variant_label_or_id = "rsSynthetic".to_string();
    let before = serde_json::to_value(engine.read().unwrap().state()).unwrap();
    let journal_before = engine.read().unwrap().journal_len();
    let view_before = serde_json::to_value(&*area.dna.read().unwrap()).unwrap();
    let seq_id_before = area.seq_id.clone();

    for alternate in ["", "N", "C", "TT"] {
        area.variant_followup_ui.alternate_allele = alternate.to_string();
        area.materialize_variant_followup_alleles();
        assert!(area.op_status.contains("preflight failed"), "{alternate}");
        assert!(area.op_error_popup.is_some());
        assert_eq!(
            serde_json::to_value(engine.read().unwrap().state()).unwrap(),
            before
        );
        assert_eq!(engine.read().unwrap().journal_len(), journal_before);
        assert_eq!(
            serde_json::to_value(&*area.dna.read().unwrap()).unwrap(),
            view_before
        );
        assert_eq!(area.seq_id, seq_id_before);
        assert_eq!(
            area.variant_followup_ui.reference_output_id,
            "pair_reference"
        );
        assert_eq!(
            area.variant_followup_ui.alternate_output_id,
            "pair_alternate"
        );
        assert!(area.last_created_seq_ids.is_empty());
    }

    area.variant_followup_ui.alternate_allele = "T".to_string();
    area.materialize_variant_followup_alleles();
    let guard = engine.read().unwrap();
    assert_eq!(guard.state().sequences.len(), 3);
    assert_eq!(guard.journal_len(), journal_before + 2);
    assert_eq!(
        guard.state().sequences["pair_reference"].get_forward_string(),
        "ACCGT"
    );
    assert_eq!(
        guard.state().sequences["pair_alternate"].get_forward_string(),
        "ACTGT"
    );
    assert_eq!(
        area.variant_followup_ui.reference_output_id,
        "pair_reference"
    );
    assert_eq!(
        area.variant_followup_ui.alternate_output_id,
        "pair_alternate"
    );
    assert_eq!(
        area.last_created_seq_ids,
        ["pair_reference", "pair_alternate"]
    );
    assert!(area.op_error_popup.is_none());
}

#[test]
fn variant_followup_allele_pair_rolls_back_late_refusal_and_preserves_history() {
    crate::test_support::run_heavy_test(
        "variant_followup_allele_pair_rolls_back_late_refusal_and_preserves_history",
        variant_followup_allele_pair_rolls_back_late_refusal_and_preserves_history_on_fixture_stack,
    );
}

fn variant_followup_allele_pair_rolls_back_late_refusal_and_preserves_history_on_fixture_stack() {
    // Hand-crafted multi-allelic SNV; direct execution exercises a late operation refusal.
    let mut dna = DNAsequence::from_sequence("ACCGT").expect("synthetic DNA");
    dna.features_mut().push(Feature {
        kind: "variation".into(),
        location: Location::simple_range(2, 3),
        qualifiers: vec![
            ("label".into(), Some("rsSynthetic".to_string())),
            ("vcf_ref".into(), Some("C".to_string())),
            ("vcf_alt".into(), Some("A,G,T".to_string())),
        ],
    });
    let mut state = ProjectState::default();
    state.sequences.insert("fragment".to_string(), dna);
    let mut engine = GentleEngine::from_state(state);
    for output_id in ["kept_branch", "redo_branch"] {
        engine
            .apply(Operation::Branch {
                input: "fragment".to_string(),
                output_id: Some(output_id.to_string()),
            })
            .expect("seed history");
    }
    engine.undo_last_operation().expect("seed a redo entry");
    let before = serde_json::to_value(engine.state()).unwrap();
    let history_before = serde_json::to_value(engine.history_summary()).unwrap();
    assert_eq!(engine.undo_available(), 1);
    assert_eq!(engine.redo_available(), 1);

    for alternate in [None, Some("C"), Some("N"), Some("TT")] {
        let execution_before = engine.execution_revision();
        let mutation_before = engine.mutation_revision();
        let structural_before = engine.structural_revision();
        MainAreaDna::apply_variant_followup_allele_pair(
            &mut engine,
            "fragment",
            Some("rsSynthetic"),
            alternate,
            Some("pair_reference"),
            Some("pair_alternate"),
        )
        .expect_err("alternate refusal must roll back the successful reference operation");
        assert_eq!(serde_json::to_value(engine.state()).unwrap(), before);
        assert_eq!(
            serde_json::to_value(engine.history_summary()).unwrap(),
            history_before
        );
        assert!(engine.execution_revision() > execution_before);
        assert!(engine.mutation_revision() > mutation_before);
        assert!(engine.structural_revision() > structural_before);
    }
    engine
        .redo_last_operation()
        .expect("older redo survives pair rollback");
    assert!(engine.state().sequences.contains_key("redo_branch"));
    engine
        .undo_last_operation()
        .expect("restore retry baseline");
    let (reference, alternate) = MainAreaDna::apply_variant_followup_allele_pair(
        &mut engine,
        "fragment",
        Some("rsSynthetic"),
        Some("T"),
        Some("pair_reference"),
        Some("pair_alternate"),
    )
    .expect("corrected retry succeeds without suffixed orphan names");
    assert_eq!(reference.created_seq_ids, ["pair_reference"]);
    assert_eq!(alternate.created_seq_ids, ["pair_alternate"]);
    assert_eq!(engine.state().sequences.len(), 4);
    assert_eq!(
        engine.state().sequences["fragment"].get_forward_string(),
        "ACCGT"
    );
    assert_eq!(
        engine.state().sequences["pair_reference"].get_forward_string(),
        "ACCGT"
    );
    assert_eq!(
        engine.state().sequences["pair_alternate"].get_forward_string(),
        "ACTGT"
    );
    assert_eq!(engine.undo_available(), 3);
    assert_eq!(engine.redo_available(), 0);
}

#[test]
fn feature_supports_variant_followup_accepts_gene_mrna_promoter_and_variation() {
    let mut dna =
        DNAsequence::from_sequence("AAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAA").expect("sequence");
    dna.features_mut().push(Feature {
        kind: "variation".into(),
        location: Location::simple_range(10, 11),
        qualifiers: vec![("label".into(), Some("rs9923231".to_string()))],
    });
    dna.features_mut().push(Feature {
        kind: "gene".into(),
        location: Location::simple_range(2, 20),
        qualifiers: vec![("label".into(), Some("VKORC1".to_string()))],
    });
    dna.features_mut().push(Feature {
        kind: "mRNA".into(),
        location: Location::simple_range(2, 20),
        qualifiers: vec![("label".into(), Some("NM_VKORC1_1".to_string()))],
    });
    dna.features_mut().push(Feature {
        kind: "promoter".into(),
        location: Location::simple_range(0, 12),
        qualifiers: vec![("label".into(), Some("VKORC1 promoter".to_string()))],
    });
    let area = MainAreaDna::new(dna, Some("seq1".to_string()), None);

    assert!(area.feature_supports_variant_followup(0));
    assert!(area.feature_supports_variant_followup(1));
    assert!(area.feature_supports_variant_followup(2));
    assert!(area.feature_supports_variant_followup(3));
}

#[test]
fn open_variant_followup_for_gene_feature_seeds_promoter_design_presets() {
    let mut dna =
        DNAsequence::from_sequence("AAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAA").expect("sequence");
    dna.features_mut().push(Feature {
        kind: "gene".into(),
        location: Location::simple_range(2, 20),
        qualifiers: vec![("label".into(), Some("TP73".to_string()))],
    });
    let mut area = MainAreaDna::new(dna, Some("tp73_context".to_string()), None);

    let opened = area.open_variant_followup_for_feature(0, "test");

    assert!(opened);
    assert!(area.show_variant_followup_window);
    assert!(area.variant_followup_window_pending_initial_render);
    assert_eq!(area.variant_followup_ui.source_seq_id, "tp73_context");
    assert_eq!(area.variant_followup_ui.source_feature_id, Some(0));
    assert_eq!(area.variant_followup_ui.variant_label_or_id, "");
    assert_eq!(area.variant_followup_ui.gene_label, "TP73");
    assert_eq!(
        area.variant_followup_ui.score_track_motifs,
        "TP73,SP1,BACH2,PATZ1"
    );
    assert_eq!(area.variant_followup_ui.score_track_start_0based, "0");
    assert_eq!(
        area.variant_followup_ui.score_track_end_0based_exclusive,
        "40"
    );
    assert_eq!(
        area.variant_followup_ui.score_track_value_kind,
        TfbsScoreTrackValueKind::LlrBits
    );
    assert!(area.variant_followup_ui.score_track_clip_negative);
}

#[test]
fn open_variant_followup_for_reasoning_promoter_span_resolves_transcript_feature() {
    let mut dna = DNAsequence::from_sequence(&"A".repeat(4000)).expect("sequence");
    dna.features_mut().push(Feature {
        kind: "mRNA".into(),
        location: Location::simple_range(1200, 1800),
        qualifiers: vec![
            ("gene".into(), Some("TP73".to_string())),
            ("transcript_id".into(), Some("ENSTTP73A".to_string())),
            ("label".into(), Some("TP73-201".to_string())),
        ],
    });
    let mut state = ProjectState::default();
    state
        .sequences
        .insert("tp73_reasoning_ui".to_string(), dna.clone());
    let mut engine = GentleEngine::from_state(state);
    let graph = engine
        .build_construct_reasoning_graph("tp73_reasoning_ui", None, Some("graph_tp73_ui"))
        .expect("graph");
    let promoter_evidence_id = graph
        .evidence
        .iter()
        .find(|row| row.role == ConstructRole::Promoter)
        .map(|row| row.evidence_id.clone())
        .expect("promoter evidence");
    let engine = Arc::new(RwLock::new(engine));
    let mut area = MainAreaDna::new(dna, Some("tp73_reasoning_ui".to_string()), Some(engine));
    area.focus_construct_reasoning_graph("graph_tp73_ui");

    let opened =
        area.open_variant_followup_for_reasoning_span(promoter_evidence_id.as_str(), "test");

    assert!(opened);
    assert!(area.show_variant_followup_window);
    assert_eq!(area.variant_followup_ui.source_feature_id, Some(0));
    assert_eq!(area.variant_followup_ui.gene_label, "TP73");
    assert_eq!(area.variant_followup_ui.transcript_id, "ENSTTP73A");
}

#[test]
fn use_variant_followup_alternative_promoter_row_retargets_promoter_design_span() {
    let dna = DNAsequence::from_sequence(&"A".repeat(4000)).expect("sequence");
    let mut area = MainAreaDna::new(dna, Some("tp73_context".to_string()), None);
    area.variant_followup_ui.cached_score_tracks = Some(TfbsScoreTrackReport::default());
    area.variant_followup_ui.cached_tfbs_track_similarity =
        Some(TfbsTrackSimilarityReport::default());
    area.variant_followup_ui.cached_report = Some(VariantPromoterContextReport::default());
    area.variant_followup_ui.cached_candidates = Some(PromoterReporterCandidateSet::default());

    let row = AlternativePromoterComparisonRow {
        label: "TP73 promoter window (2 tx)".to_string(),
        gene_label: Some("TP73".to_string()),
        gene_id: None,
        representative_transcript_id: Some("ENSTTP73A".to_string()),
        representative_transcript_label: Some("TP73-201".to_string()),
        representative_transcript_feature_id: Some(7),
        transcript_count: 2,
        transcript_ids: vec!["ENSTTP73A".to_string(), "ENSTTP73B".to_string()],
        transcript_labels: vec!["TP73-201".to_string(), "TP73-202".to_string()],
        strand: "+".to_string(),
        representative_tss_local_0based: 1200,
        start_0based: 200,
        end_0based_exclusive: 1400,
        upstream_bp: 1000,
        downstream_bp: 200,
        source: "transcript_tss".to_string(),
    };

    area.use_variant_followup_alternative_promoter_row(&row);

    assert_eq!(area.variant_followup_ui.transcript_id, "ENSTTP73A");
    assert_eq!(area.variant_followup_ui.gene_label, "TP73");
    assert_eq!(area.variant_followup_ui.promoter_upstream_bp, "1000");
    assert_eq!(area.variant_followup_ui.promoter_downstream_bp, "200");
    assert_eq!(area.variant_followup_ui.score_track_start_0based, "200");
    assert_eq!(
        area.variant_followup_ui.score_track_end_0based_exclusive,
        "1400"
    );
    assert!(area.variant_followup_ui.cached_score_tracks.is_none());
    assert!(
        area.variant_followup_ui
            .cached_tfbs_track_similarity
            .is_none()
    );
    assert!(area.variant_followup_ui.cached_report.is_none());
    assert!(area.variant_followup_ui.cached_candidates.is_none());
    assert!(
        area.op_status.contains("ENSTTP73A"),
        "status was: {}",
        area.op_status
    );
}

#[test]
fn use_variant_followup_isoform_promoter_group_retargets_promoter_design_span() {
    let dna = DNAsequence::from_sequence(&"A".repeat(4000)).expect("sequence");
    let mut area = MainAreaDna::new(dna, Some("tp73_context".to_string()), None);
    area.variant_followup_ui.cached_score_tracks = Some(TfbsScoreTrackReport::default());
    area.variant_followup_ui.cached_tfbs_track_similarity =
        Some(TfbsTrackSimilarityReport::default());
    area.variant_followup_ui.cached_report = Some(VariantPromoterContextReport::default());
    area.variant_followup_ui.cached_candidates = Some(PromoterReporterCandidateSet::default());
    area.variant_followup_ui.cached_promoter_evidence_matrix =
        Some(crate::engine::PromoterEvidenceMatrixReport::default());
    area.variant_followup_ui.cached_isoform_promoter_comparison =
        Some(crate::engine::IsoformPromoterComparisonReport::default());

    let group = crate::engine::IsoformPromoterComparisonGroup {
        group_id: "promoter_group_1".to_string(),
        label: "TP73 promoter group 1".to_string(),
        gene_label: Some("TP73".to_string()),
        strand: "+".to_string(),
        start_0based: 500,
        end_0based_exclusive: 1700,
        transcript_count: 2,
        transcript_ids: vec!["ENSTTP73A".to_string(), "ENSTTP73B".to_string()],
        transcript_labels: vec!["TP73-201".to_string(), "TP73-202".to_string()],
        ..crate::engine::IsoformPromoterComparisonGroup::default()
    };

    area.use_variant_followup_isoform_promoter_group(&group, 1000, 200);

    assert_eq!(area.variant_followup_ui.transcript_id, "ENSTTP73A");
    assert_eq!(area.variant_followup_ui.gene_label, "TP73");
    assert_eq!(area.variant_followup_ui.promoter_upstream_bp, "1000");
    assert_eq!(area.variant_followup_ui.promoter_downstream_bp, "200");
    assert_eq!(area.variant_followup_ui.score_track_start_0based, "500");
    assert_eq!(
        area.variant_followup_ui.score_track_end_0based_exclusive,
        "1700"
    );
    assert!(area.variant_followup_ui.cached_score_tracks.is_none());
    assert!(
        area.variant_followup_ui
            .cached_tfbs_track_similarity
            .is_none()
    );
    assert!(area.variant_followup_ui.cached_report.is_none());
    assert!(area.variant_followup_ui.cached_candidates.is_none());
    assert!(
        area.variant_followup_ui
            .cached_promoter_evidence_matrix
            .is_none()
    );
    assert!(
        area.variant_followup_ui
            .cached_isoform_promoter_comparison
            .is_some()
    );
    assert!(
        area.op_status.contains("TP73 promoter group 1"),
        "status was: {}",
        area.op_status
    );
}

#[test]
fn variant_followup_promoter_expression_evidence_runs_shared_op_and_caches_report() {
    let mut dna = DNAsequence::from_sequence(&"A".repeat(2500)).expect("sequence");
    for (transcript_id, transcript_label, start) in [
        ("ENSTTP73A", "TP73-201", 1200_i64),
        ("ENSTTP73B", "TP73-202", 1200_i64),
    ] {
        dna.features_mut().push(Feature {
            kind: "mRNA".into(),
            location: Location::simple_range(start, start + 500),
            qualifiers: vec![
                ("gene".into(), Some("TP73".to_string())),
                ("transcript_id".into(), Some(transcript_id.to_string())),
                ("label".into(), Some(transcript_label.to_string())),
            ],
        });
    }

    let mut state = ProjectState::default();
    state
        .sequences
        .insert("tp73_expression_gui".to_string(), dna.clone());
    let engine = Arc::new(RwLock::new(GentleEngine::from_state(state)));
    let mut area = MainAreaDna::new(dna, Some("tp73_expression_gui".to_string()), Some(engine));
    area.variant_followup_ui.source_seq_id = "tp73_expression_gui".to_string();
    area.variant_followup_ui.gene_label = "TP73".to_string();
    area.variant_followup_ui.promoter_upstream_bp = "200".to_string();
    area.variant_followup_ui.promoter_downstream_bp = "50".to_string();
    area.variant_followup_ui.promoter_expression_source_label =
        "synthetic expression table".to_string();
    area.variant_followup_ui.promoter_expression_rows_json = serde_json::to_string(&vec![
        PromoterExpressionEvidenceInput {
            transcript_id: Some("ENSTTP73A".to_string()),
            sample_id: Some("case_1".to_string()),
            condition: Some("case".to_string()),
            value: 10.0,
            unit: Some("TPM".to_string()),
            source: Some("synthetic RNA-seq".to_string()),
            ..PromoterExpressionEvidenceInput::default()
        },
        PromoterExpressionEvidenceInput {
            transcript_id: Some("ENSTUNRELATED".to_string()),
            value: 99.0,
            unit: Some("TPM".to_string()),
            ..PromoterExpressionEvidenceInput::default()
        },
    ])
    .expect("serialize expression rows");

    area.summarize_variant_followup_promoter_expression_evidence();

    let report = area
        .variant_followup_ui
        .cached_promoter_expression_evidence
        .as_ref()
        .expect("cached promoter expression evidence report");
    assert_eq!(report.schema, "gentle.promoter_expression_evidence.v1");
    assert_eq!(report.seq_id, "tp73_expression_gui");
    assert_eq!(report.promoter_group_count, 1);
    assert_eq!(report.supplied_expression_record_count, 2);
    assert_eq!(report.assigned_expression_record_count, 1);
    assert_eq!(report.unassigned_expression_records.len(), 1);
    assert_eq!(report.expression_source_label, "synthetic expression table");
    assert!(
        report
            .warnings
            .iter()
            .any(|warning| warning.contains("could not be assigned")),
        "warnings were: {:?}",
        report.warnings
    );
    let row = report.rows.first().expect("promoter expression row");
    assert_eq!(row.expression_record_count, 1);
    assert_eq!(row.mean_value, Some(10.0));
    assert_eq!(row.max_value, Some(10.0));
    assert_eq!(row.unit.as_deref(), Some("TPM"));
    assert_eq!(row.records[0].matched_by, vec!["transcript_id"]);
    assert_eq!(row.records[0].source, "synthetic RNA-seq");
}

#[test]
fn variant_followup_promoter_reporter_panel_runs_shared_plan_and_caches_proposal() {
    std::thread::Builder::new()
        .name("promoter-reporter-panel-gui-test".to_string())
        .stack_size(16 * 1024 * 1024)
        .spawn(variant_followup_promoter_reporter_panel_runs_on_expanded_stack)
        .expect("spawn promoter panel GUI test")
        .join()
        .expect("promoter panel GUI test thread");
}

#[test]
fn variant_followup_regulatory_fragment_panel_runs_shared_plan_and_caches_report() {
    std::thread::Builder::new()
        .name("regulatory-fragment-panel-gui-test".to_string())
        .stack_size(16 * 1024 * 1024)
        .spawn(variant_followup_regulatory_fragment_panel_runs_on_expanded_stack)
        .expect("spawn regulatory panel GUI test")
        .join()
        .expect("regulatory panel GUI test thread");
}

#[test]
fn variant_followup_promoter_architecture_builder_preserves_shared_request_and_exports() {
    let dna = DNAsequence::from_sequence(&"A".repeat(120)).expect("sequence");
    let mut area = MainAreaDna::new(dna, Some("serpine1_gui".to_string()), None);
    let request = crate::engine::PromoterReporterArchitectureComparisonRequest {
        seq_id: "serpine1_gui".to_string(),
        gene_label: Some("SERPINE1".to_string()),
        transcript_ids: vec!["ENST00000223095.5".to_string()],
        ..Default::default()
    };
    area.variant_followup_ui
        .promoter_reporter_architecture_request_json =
        serde_json::to_string(&request).expect("architecture request JSON");
    area.variant_followup_ui
        .promoter_reporter_architecture_json_path = "analysis/serpine1.json".to_string();
    area.variant_followup_ui
        .promoter_reporter_architecture_svg_path = "analysis/serpine1.svg".to_string();

    let operation = area
        .variant_followup_promoter_architecture_operation()
        .expect("build shared architecture operation");
    match operation {
        Operation::ComparePromoterReporterArchitectures {
            request,
            path,
            svg_path,
        } => {
            assert_eq!(request.seq_id, "serpine1_gui");
            assert_eq!(request.gene_label.as_deref(), Some("SERPINE1"));
            assert_eq!(path.as_deref(), Some("analysis/serpine1.json"));
            assert_eq!(svg_path.as_deref(), Some("analysis/serpine1.svg"));
        }
        other => panic!("unexpected architecture operation: {other:?}"),
    }
}

#[test]
fn variant_followup_promoter_architecture_builder_attaches_configured_locus_evidence() {
    let dna = DNAsequence::from_sequence(&"A".repeat(120)).expect("sequence");
    let mut area = MainAreaDna::new(dna, Some("serpine1_gui".to_string()), None);
    area.variant_followup_ui.source_seq_id = "serpine1_gui".to_string();
    area.variant_followup_ui.gene_label = "SERPINE1".to_string();
    area.splicing_isoform_evidence_panel_id = "serpine1_panel".to_string();

    area.prepare_variant_followup_promoter_architecture_request();

    let request: crate::engine::PromoterReporterArchitectureComparisonRequest =
        serde_json::from_str(
            &area
                .variant_followup_ui
                .promoter_reporter_architecture_request_json,
        )
        .expect("prepared architecture request");
    let locus = request
        .locus_evidence_request
        .expect("configured locus evidence request");
    assert_eq!(locus.isoform_evidence.panel_id, "serpine1_panel");
    assert!(area.op_status.contains("with the configured Locus figure"));
}

#[test]
fn variant_followup_promoter_architecture_builder_rejects_invalid_configured_locus_evidence() {
    let dna = DNAsequence::from_sequence(&"A".repeat(120)).expect("sequence");
    let mut area = MainAreaDna::new(dna, Some("serpine1_gui".to_string()), None);
    area.variant_followup_ui.source_seq_id = "serpine1_gui".to_string();
    area.splicing_isoform_evidence_panel_id = "serpine1_panel".to_string();
    area.splicing_locus_occupancy_layout_path = "missing-occupancy-layout.json".to_string();

    area.prepare_variant_followup_promoter_architecture_request();

    assert!(
        area.op_status
            .contains("Could not attach the configured Locus figure")
    );
    assert!(area.op_status.contains("missing-occupancy-layout.json"));
}

fn variant_followup_promoter_reporter_panel_runs_on_expanded_stack() {
    let temp = tempdir().expect("panel GUI tempdir");
    let repo_root = Path::new(env!("CARGO_MANIFEST_DIR"));
    let vector_path = repo_root
        .join("test_files/fixtures/reporter_vectors/synthetic_mcs_backbone.gb")
        .to_string_lossy()
        .to_string();
    let source_path = repo_root
        .join("docs/examples/assets/promoter_reporter_panel_demo_source.fasta")
        .to_string_lossy()
        .to_string();
    let mut panel_engine = GentleEngine::default();
    panel_engine
        .apply(Operation::LoadFile {
            path: vector_path,
            as_id: Some("synthetic_panel_vector".to_string()),
        })
        .expect("load panel vector through shared operation");
    panel_engine
        .apply(Operation::LoadFile {
            path: source_path,
            as_id: Some("synthetic_panel_source".to_string()),
        })
        .expect("load panel source through shared operation");
    let source = panel_engine
        .state()
        .sequences
        .get("synthetic_panel_source")
        .expect("loaded panel source")
        .clone();
    let engine = Arc::new(RwLock::new(panel_engine));
    let mut area = MainAreaDna::new(
        source,
        Some("synthetic_panel_source".to_string()),
        Some(engine.clone()),
    );
    let mut request = serde_json::from_str::<crate::engine::PromoterReporterPanelRequest>(
        include_str!("../../docs/examples/assets/promoter_reporter_panel_demo_request.json"),
    )
    .expect("panel request");
    request.helper_catalog_path = Some(
        repo_root
            .join("docs/examples/assets/promoter_reporter_panel_demo_helper_vectors.json")
            .to_string_lossy()
            .to_string(),
    );
    request.members[0].candidate_set_path = repo_root
        .join("docs/examples/assets/promoter_reporter_panel_demo_candidates.json")
        .to_string_lossy()
        .to_string();
    request.output_dir = temp
        .path()
        .join("gui_panel_products")
        .to_string_lossy()
        .to_string();
    area.variant_followup_ui
        .promoter_reporter_panel_request_json =
        serde_json::to_string(&request).expect("request JSON");
    area.variant_followup_ui
        .promoter_reporter_panel_approval_digest = "stale prior digest".to_string();

    area.plan_variant_followup_promoter_reporter_panel();

    let proposal = area
        .variant_followup_ui
        .cached_promoter_reporter_panel_proposal
        .as_ref()
        .expect("cached promoter panel proposal");
    assert_eq!(
        proposal.schema,
        crate::engine::PROMOTER_REPORTER_PANEL_PROPOSAL_SCHEMA
    );
    assert_eq!(proposal.products.len(), 2);
    assert!(proposal.proposal_digest.starts_with("sha256:"));
    assert!(
        proposal
            .products
            .iter()
            .all(|product| product.circular && product.luc2_annotation_preserved)
    );
    assert!(
        area.variant_followup_ui
            .promoter_reporter_panel_approval_digest
            .is_empty()
    );
    assert!(
        area.variant_followup_ui
            .cached_promoter_reporter_panel_receipt
            .is_none()
    );
    assert_eq!(
        engine.read().expect("engine read").state().sequences.len(),
        2,
        "read-only planning must not materialize simulated panel sequences"
    );
    assert!(!Path::new(&proposal.request.output_dir).exists());
}

fn regulatory_fragment_gui_fixture() -> MainAreaDna {
    fn add_anchored_sequence(
        engine: &mut GentleEngine,
        seq_id: &str,
        sequence: &str,
        start_1based: u64,
    ) {
        engine.state_mut().sequences.insert(
            seq_id.to_string(),
            DNAsequence::from_sequence(sequence).expect("synthetic regulatory DNA"),
        );
        let provenance = engine
            .state_mut()
            .metadata
            .entry("provenance".to_string())
            .or_insert_with(|| serde_json::json!({"genome_extractions": []}));
        provenance["genome_extractions"]
            .as_array_mut()
            .expect("genome extraction array")
            .push(serde_json::json!({
                "seq_id": seq_id,
                "genome_id": "GRCh38",
                "chromosome": "chr7",
                "start_1based": start_1based,
                "end_1based": start_1based + sequence.len() as u64 - 1,
                "anchor_strand": "+",
                "anchor_verified": true,
                "recorded_at_unix_ms": 1_706_000_000_000_u128
            }));
    }

    fn capture_region(
        engine: &mut GentleEngine,
        set_id: &str,
        seq_id: &str,
        region_id: &str,
        purpose: gentle_protocol::GenomicRegionPurpose,
    ) {
        let length = engine
            .state()
            .sequences
            .get(seq_id)
            .expect("source sequence")
            .len();
        engine
            .apply(Operation::CaptureGenomicRegion {
                request: gentle_protocol::GenomicRegionCaptureRequest {
                    set_id: set_id.to_string(),
                    region_id: Some(region_id.to_string()),
                    label: Some(region_id.to_string()),
                    purpose,
                    source: gentle_protocol::GenomicRegionCaptureSource::SequenceSelection {
                        seq_id: seq_id.to_string(),
                        local_start_0based: 0,
                        local_end_0based_exclusive: length as u64,
                        strand: gentle_protocol::GenomicRegionStrand::Plus,
                        reference_override: Some(gentle_protocol::GenomicRegionReference {
                            assembly_name: "GRCh38".to_string(),
                            contig_name: "chr7".to_string(),
                            ..gentle_protocol::GenomicRegionReference::default()
                        }),
                    },
                    created_at_unix_ms: Some(1_706_000_000_000),
                    collision_policy: gentle_protocol::GenomicRegionCollisionPolicy::Reject,
                    ..gentle_protocol::GenomicRegionCaptureRequest::default()
                },
            })
            .expect("capture regulatory panel ROI");
    }

    let repo_root = Path::new(env!("CARGO_MANIFEST_DIR"));
    let vector_path = repo_root
        .join("test_files/fixtures/reporter_vectors/synthetic_mcs_backbone.gb")
        .to_string_lossy()
        .to_string();
    let helper_catalog_path = repo_root
        .join("docs/examples/assets/promoter_reporter_panel_demo_helper_vectors.json")
        .to_string_lossy()
        .to_string();
    let mut panel_engine = GentleEngine::default();
    panel_engine
        .apply(Operation::LoadFile {
            path: vector_path,
            as_id: Some("synthetic_panel_vector".to_string()),
        })
        .expect("load exact regulatory panel vector");
    add_anchored_sequence(
        &mut panel_engine,
        "candidate_source",
        "ACGTTGCAAGTCCTGATCGATGCTAGCATCGTACGATTCGGAATCCGTCAGTACGA",
        1_001,
    );
    add_anchored_sequence(
        &mut panel_engine,
        "partner_source",
        "TTGACCGTATGGCATTCGACTAGGCTAACGTTCGATGACCTAGGTCATCGTACCTGA",
        2_001,
    );
    add_anchored_sequence(
        &mut panel_engine,
        "minimal_source",
        "GGGCGGCGCTATAAAAGGCCGCCAGCTGCTGACCATGATTACGCCAAGCTCGAAATTA",
        3_001,
    );
    capture_region(
        &mut panel_engine,
        "candidate_regions",
        "candidate_source",
        "candidate_roi",
        gentle_protocol::GenomicRegionPurpose::ReporterCandidate,
    );
    capture_region(
        &mut panel_engine,
        "partner_regions",
        "partner_source",
        "partner_roi",
        gentle_protocol::GenomicRegionPurpose::CandidateCisRegulatoryRegion,
    );
    capture_region(
        &mut panel_engine,
        "minimal_regions",
        "minimal_source",
        "minimal_roi",
        gentle_protocol::GenomicRegionPurpose::PromoterRegion,
    );

    let source = panel_engine
        .state()
        .sequences
        .get("candidate_source")
        .expect("candidate sequence")
        .clone();
    let engine = Arc::new(RwLock::new(panel_engine));
    let mut area = MainAreaDna::new(
        source,
        Some("candidate_source".to_string()),
        Some(engine.clone()),
    );
    area.variant_followup_ui.regulatory_fragment_plan_id = "gui_regulatory_panel".to_string();
    area.variant_followup_ui.regulatory_fragment_candidate_roi =
        "candidate_regions::candidate_roi".to_string();
    area.variant_followup_ui.regulatory_fragment_partner_roi =
        "partner_regions::partner_roi".to_string();
    area.variant_followup_ui
        .regulatory_fragment_minimal_promoter_roi = "minimal_regions::minimal_roi".to_string();
    area.variant_followup_ui
        .regulatory_fragment_reference_release = "Ensembl 116".to_string();
    area.variant_followup_ui.regulatory_fragment_vector_seq_id =
        "synthetic_panel_vector".to_string();
    area.variant_followup_ui
        .regulatory_fragment_vector_catalog_id = "Synthetic panel vector".to_string();
    area.variant_followup_ui
        .regulatory_fragment_helper_catalog_path = helper_catalog_path;
    area.variant_followup_ui
        .regulatory_fragment_partner_dependence = true;
    area.variant_followup_ui.regulatory_fragment_approval_digest = "stale prior digest".to_string();

    area
}

fn variant_followup_regulatory_fragment_panel_runs_on_expanded_stack() {
    let mut area = regulatory_fragment_gui_fixture();
    let engine = area.engine.clone().expect("engine");

    let operation = area
        .variant_followup_regulatory_fragment_panel_plan_operation(Some(
            "/tmp/gui_regulatory_panel.json".to_string(),
        ))
        .expect("build shared regulatory panel operation");
    match operation {
        Operation::PlanRegulatoryFragmentPanel { request, path } => {
            assert_eq!(request.plan_id, "gui_regulatory_panel");
            assert_eq!(request.fragments.len(), 3);
            assert_eq!(
                request.fragments[0].region_set_content_sha256,
                engine
                    .read()
                    .expect("engine read")
                    .genomic_region_store_snapshot()
                    .expect("region store")
                    .sets
                    .iter()
                    .find(|set| set.set_id == "candidate_regions")
                    .expect("candidate region set")
                    .content_sha256
            );
            assert_eq!(path.as_deref(), Some("/tmp/gui_regulatory_panel.json"));
        }
        other => panic!("unexpected regulatory panel operation: {other:?}"),
    }

    let initial_sequence_count = engine.read().expect("engine read").state().sequences.len();
    area.plan_variant_followup_regulatory_fragment_panel();

    let plan = area
        .variant_followup_ui
        .cached_regulatory_fragment_panel_plan
        .as_ref()
        .expect("cached exact regulatory-fragment panel plan");
    assert_eq!(
        plan.schema,
        crate::engine::REGULATORY_FRAGMENT_PANEL_PLAN_SCHEMA
    );
    assert_eq!(plan.plan_id, "gui_regulatory_panel");
    assert!(plan.proposal_digest.starts_with("sha256:"));
    assert!(plan.materialization_supported);
    assert!(
        plan.evidence_dimensions
            .iter()
            .any(|dimension| !dimension.observations.is_empty())
    );
    assert!(
        area.variant_followup_ui
            .regulatory_fragment_approval_digest
            .is_empty()
    );
    assert_eq!(
        engine.read().expect("engine read").state().sequences.len(),
        initial_sequence_count,
        "GUI planning must remain read-only"
    );
}

fn with_regulatory_product_gui(test: impl FnOnce(&mut MainAreaDna) + Send + 'static) {
    std::thread::Builder::new()
        .name("regulatory-product-gui-test".to_string())
        .stack_size(16 * 1024 * 1024)
        .spawn(move || {
            let mut area = regulatory_fragment_gui_fixture();
            area.plan_variant_followup_regulatory_fragment_panel();
            assert!(
                area.variant_followup_ui
                    .cached_regulatory_fragment_panel_plan
                    .is_some(),
                "{}",
                area.op_status
            );
            area.variant_followup_ui.regulatory_fragment_product_prefix =
                "gui_products".to_string();
            test(&mut area);
        })
        .expect("spawn product GUI test")
        .join()
        .expect("product GUI test");
}

#[test]
fn variant_followup_regulatory_products_use_shared_ops_and_create_exact_undoable_products() {
    with_regulatory_product_gui(|area| {
        let engine = area.engine.clone().expect("engine");
        let before = serde_json::to_value(engine.read().unwrap().snapshot()).unwrap();
        area.plan_variant_followup_regulatory_products();
        let proposal = area
            .variant_followup_ui
            .cached_regulatory_fragment_products
            .clone()
            .expect("products");
        assert!(!proposal.products.is_empty());
        assert_eq!(
            serde_json::to_value(engine.read().unwrap().snapshot()).unwrap(),
            before
        );
        assert!(
            area.variant_followup_ui
                .regulatory_fragment_product_approval_digest
                .is_empty()
        );
        area.variant_followup_ui
            .regulatory_fragment_product_approval_digest = proposal.proposal_digest.clone();
        match area
            .variant_followup_regulatory_product_materialization_operation()
            .expect("shared operation")
        {
            Operation::MaterializeRegulatoryFragmentPanel {
                proposal: bound,
                approval_digest,
            } => {
                assert_eq!(
                    serde_json::to_value(bound).unwrap(),
                    serde_json::to_value(&proposal).unwrap()
                );
                assert_eq!(approval_digest, proposal.proposal_digest);
            }
            other => panic!("unexpected operation: {other:?}"),
        }
        area.materialize_variant_followup_regulatory_products();
        let receipt = area
            .variant_followup_ui
            .cached_regulatory_fragment_receipt
            .as_ref()
            .expect("receipt");
        assert_eq!(receipt.created_seq_ids.len(), proposal.products.len());
        assert_eq!(
            receipt.final_product_audit_state,
            crate::engine::RegulatoryFragmentFinalProductAuditState::NotEvaluated
        );
        assert_eq!(area.last_created_seq_ids, receipt.created_seq_ids);
        for product in &proposal.products {
            let guard = engine.read().unwrap();
            let actual = &guard.state().sequences[&product.output_seq_id];
            assert_eq!(
                actual.get_forward_string(),
                product.sequence_5prime_to_3prime
            );
            assert_eq!(actual.is_circular(), product.circular);
            assert_eq!(actual.features(), &product.features);
        }
        assert!(
            area.variant_followup_ui
                .regulatory_fragment_product_approval_digest
                .is_empty()
        );
        assert!(
            area.variant_followup_regulatory_product_materialization_operation()
                .is_err()
        );
        engine
            .write()
            .unwrap()
            .undo_last_operation()
            .expect("one undo");
        assert_eq!(
            serde_json::to_value(engine.read().unwrap().snapshot()).unwrap(),
            before
        );
    });
}

#[test]
fn variant_followup_regulatory_products_buttons_dispatch_only_after_product_approval() {
    fn frame(
        area: &mut MainAreaDna,
        ctx: &egui::Context,
        events: Vec<egui::Event>,
    ) -> Vec<(String, egui::Rect)> {
        ctx.begin_pass(egui::RawInput {
            screen_rect: Some(egui::Rect::from_min_size(
                egui::Pos2::ZERO,
                egui::vec2(900.0, 1800.0),
            )),
            events,
            ..Default::default()
        });
        crate::egui_compat::show_central_panel_for_test_context(
            ctx,
            egui::CentralPanel::default(),
            |ui| {
                area.render_variant_followup_regulatory_products(ui);
            },
        );
        let output = crate::egui_compat::end_test_pass(ctx);
        let mut rects = vec![];
        for clipped in output.shapes {
            collect_rendered_text_rects_from_shape(&clipped.shape, &mut rects);
        }
        rects
    }
    fn click(
        area: &mut MainAreaDna,
        ctx: &egui::Context,
        rects: &[(String, egui::Rect)],
        label: &str,
    ) {
        let pos = rects
            .iter()
            .find(|(text, _)| text == label)
            .expect("button label")
            .1
            .center();
        for pressed in [true, false] {
            frame(
                area,
                ctx,
                vec![
                    egui::Event::PointerMoved(pos),
                    egui::Event::PointerButton {
                        pos,
                        button: egui::PointerButton::Primary,
                        pressed,
                        modifiers: Default::default(),
                    },
                ],
            );
        }
    }
    with_regulatory_product_gui(|area| {
        let engine = area.engine.clone().unwrap();
        let before = engine.read().unwrap().state().sequences.len();
        let ctx = egui::Context::default();
        let rects = frame(area, &ctx, vec![]);
        click(area, &ctx, &rects, "Prepare exact products");
        let proposal = area
            .variant_followup_ui
            .cached_regulatory_fragment_products
            .clone()
            .expect("button prepared products");
        assert_eq!(engine.read().unwrap().state().sequences.len(), before);
        let rects = frame(area, &ctx, vec![]);
        click(area, &ctx, &rects, "Create approved design products");
        assert!(
            area.variant_followup_ui
                .cached_regulatory_fragment_receipt
                .is_none()
        );
        assert_eq!(engine.read().unwrap().state().sequences.len(), before);
        area.variant_followup_ui
            .regulatory_fragment_product_approval_digest = proposal.proposal_digest;
        let rects = frame(area, &ctx, vec![]);
        click(area, &ctx, &rects, "Create approved design products");
        let receipt = area
            .variant_followup_ui
            .cached_regulatory_fragment_receipt
            .as_ref()
            .expect("button created products");
        assert_eq!(receipt.created_seq_ids.len(), proposal.products.len());
        assert_eq!(
            engine.read().unwrap().state().sequences.len(),
            before + proposal.products.len()
        );
        let rects = frame(area, &ctx, vec![]);
        assert!(
            rects
                .iter()
                .any(|(text, _)| text == "Final-product audit: NotEvaluated")
        );
    });
}

#[test]
fn variant_followup_regulatory_products_require_the_product_digest_and_current_prefix() {
    with_regulatory_product_gui(|area| {
        let engine = area.engine.clone().unwrap();
        area.plan_variant_followup_regulatory_products();
        let proposal = area
            .variant_followup_ui
            .cached_regulatory_fragment_products
            .clone()
            .unwrap();
        let before = serde_json::to_value(engine.read().unwrap().snapshot()).unwrap();
        for wrong in [
            String::new(),
            "wrong".to_string(),
            proposal.plan.proposal_digest.clone(),
        ] {
            area.variant_followup_ui
                .regulatory_fragment_product_approval_digest = wrong;
            area.materialize_variant_followup_regulatory_products();
            assert!(area.op_status.contains("does not exactly match"));
            assert_eq!(
                serde_json::to_value(engine.read().unwrap().snapshot()).unwrap(),
                before
            );
        }
        area.variant_followup_ui
            .regulatory_fragment_product_approval_digest = proposal.proposal_digest;
        area.variant_followup_ui.regulatory_fragment_product_prefix = "changed_prefix".into();
        area.materialize_variant_followup_regulatory_products();
        assert!(area.op_status.contains("prefix changed"));
        assert_eq!(
            serde_json::to_value(engine.read().unwrap().snapshot()).unwrap(),
            before
        );
        assert!(
            area.variant_followup_ui
                .cached_regulatory_fragment_receipt
                .is_none()
        );
    });
}

#[test]
fn variant_followup_regulatory_products_clear_review_on_input_change_and_failed_replanning() {
    with_regulatory_product_gui(|area| {
        area.plan_variant_followup_regulatory_products();
        let digest = area
            .variant_followup_ui
            .cached_regulatory_fragment_products
            .as_ref()
            .unwrap()
            .proposal_digest
            .clone();
        area.variant_followup_ui
            .regulatory_fragment_product_approval_digest = digest.clone();
        area.invalidate_variant_followup_regulatory_products();
        assert!(
            area.variant_followup_ui
                .cached_regulatory_fragment_products
                .is_none()
        );
        assert!(
            area.variant_followup_ui
                .regulatory_fragment_product_approval_digest
                .is_empty()
        );
        assert!(
            area.variant_followup_ui
                .cached_regulatory_fragment_panel_plan
                .is_some()
        );
        area.plan_variant_followup_regulatory_products();
        area.variant_followup_ui
            .regulatory_fragment_product_approval_digest = digest.clone();
        area.plan_variant_followup_regulatory_products();
        assert!(
            area.variant_followup_ui
                .regulatory_fragment_product_approval_digest
                .is_empty()
        );
        area.variant_followup_ui
            .regulatory_fragment_product_approval_digest = digest;
        area.variant_followup_ui
            .regulatory_fragment_max_panel_members = "invalid".into();
        area.plan_variant_followup_regulatory_fragment_panel();
        assert!(
            area.variant_followup_ui
                .cached_regulatory_fragment_panel_plan
                .is_none()
        );
        assert!(
            area.variant_followup_ui
                .cached_regulatory_fragment_products
                .is_none()
        );
        assert!(
            area.variant_followup_ui
                .regulatory_fragment_product_approval_digest
                .is_empty()
        );
        assert!(
            area.variant_followup_ui
                .regulatory_fragment_approval_digest
                .is_empty()
        );
    });
}

#[test]
fn variant_followup_regulatory_products_reject_source_drift_without_partial_creation() {
    with_regulatory_product_gui(|area| {
        area.plan_variant_followup_regulatory_products();
        let proposal = area
            .variant_followup_ui
            .cached_regulatory_fragment_products
            .clone()
            .unwrap();
        area.variant_followup_ui
            .regulatory_fragment_product_approval_digest = proposal.proposal_digest;
        let engine = area.engine.clone().unwrap();
        engine.write().unwrap().state_mut().sequences.insert(
            "candidate_source".into(),
            DNAsequence::from_sequence(&"A".repeat(55)).unwrap(),
        );
        let before = serde_json::to_value(engine.read().unwrap().snapshot()).unwrap();
        area.materialize_variant_followup_regulatory_products();
        assert_eq!(
            serde_json::to_value(engine.read().unwrap().snapshot()).unwrap(),
            before
        );
        assert!(
            area.variant_followup_ui
                .cached_regulatory_fragment_products
                .is_none()
        );
        assert!(
            area.variant_followup_ui
                .cached_regulatory_fragment_receipt
                .is_none()
        );
        assert!(
            area.variant_followup_ui
                .regulatory_fragment_product_approval_digest
                .is_empty()
        );
        assert!(area.op_error_popup.is_some(), "{}", area.op_status);
    });
}

#[test]
fn variant_followup_regulatory_products_reject_output_collisions_without_partial_creation() {
    with_regulatory_product_gui(|area| {
        area.plan_variant_followup_regulatory_products();
        let proposal = area
            .variant_followup_ui
            .cached_regulatory_fragment_products
            .clone()
            .unwrap();
        area.variant_followup_ui
            .regulatory_fragment_product_approval_digest = proposal.proposal_digest.clone();
        let engine = area.engine.clone().unwrap();
        engine
            .write()
            .unwrap()
            .apply(Operation::CreateSequenceFromText {
                name: Some("collision".into()),
                sequence_text: "ACGT".into(),
                circular: false,
                output_id: Some(proposal.products.last().unwrap().output_seq_id.clone()),
            })
            .expect("normalized collision state");
        let before = serde_json::to_value(engine.read().unwrap().snapshot()).unwrap();
        area.materialize_variant_followup_regulatory_products();
        assert_eq!(
            serde_json::to_value(engine.read().unwrap().snapshot()).unwrap(),
            before
        );
        assert!(
            area.variant_followup_ui
                .cached_regulatory_fragment_products
                .is_none()
        );
        assert!(
            area.variant_followup_ui
                .cached_regulatory_fragment_receipt
                .is_none()
        );
        assert!(
            area.op_status.contains("output_id_exists"),
            "{}",
            area.op_status
        );
    });
}

#[test]
fn variant_followup_ortholog_promoter_comparison_runs_shared_op_and_caches_report() {
    let dna = DNAsequence::from_sequence(&"A".repeat(120)).expect("sequence");
    let engine = Arc::new(RwLock::new(GentleEngine::from_state(
        ProjectState::default(),
    )));
    let mut area = MainAreaDna::new(dna, Some("ortholog_gui".to_string()), Some(engine));
    area.variant_followup_ui.score_track_motifs = "SP1".to_string();
    area.variant_followup_ui.score_track_value_kind = TfbsScoreTrackValueKind::LlrBits;
    area.variant_followup_ui.score_track_clip_negative = true;
    area.variant_followup_ui.ortholog_relationship =
        gentle_protocol::GeneSetCohortRelationship::CoRegulated;
    let promoter_sequence = format!("{}GGGCGGGGCGGGG{}", "A".repeat(48), "C".repeat(48));
    area.variant_followup_ui.cached_ortholog_promoter_cohort =
        Some(gentle_protocol::OrthologPromoterCohortReport {
            schema: gentle_protocol::ORTHOLOG_PROMOTER_COHORT_SCHEMA.to_string(),
            request: gentle_protocol::OrthologPromoterCohortRequest {
                anchor_species: "Homo sapiens".to_string(),
                anchor_genome_id: "HumanToy".to_string(),
                anchor_gene_query: "TP73".to_string(),
                target_species: vec!["Mus musculus".to_string()],
                relationship: gentle_protocol::GeneSetCohortRelationship::CoRegulated,
                ..gentle_protocol::OrthologPromoterCohortRequest::default()
            },
            resolved_promoter_count: 2,
            rows: vec![
                gentle_protocol::OrthologPromoterRow {
                    species: "Homo sapiens".to_string(),
                    genome_id: "HumanToy".to_string(),
                    role: gentle_protocol::OrthologPromoterRole::Anchor,
                    gene_query: "TP73".to_string(),
                    gene_symbol: Some("TP73".to_string()),
                    transcript_id: "TX_HUMAN_TP73".to_string(),
                    display_label: "TP73".to_string(),
                    chromosome: "chr1".to_string(),
                    strand: "+".to_string(),
                    promoter_start_1based: 1000,
                    promoter_end_1based: 1109,
                    promoter_length_bp: promoter_sequence.len(),
                    tss_1based: 1050,
                    tss_position_0based: 50,
                    sequence_orientation: "transcription_aligned".to_string(),
                    promoter_sequence: Some(promoter_sequence.clone()),
                    ..gentle_protocol::OrthologPromoterRow::default()
                },
                gentle_protocol::OrthologPromoterRow {
                    species: "Mus musculus".to_string(),
                    genome_id: "MouseToy".to_string(),
                    role: gentle_protocol::OrthologPromoterRole::Target,
                    gene_query: "Trp73".to_string(),
                    gene_symbol: Some("Trp73".to_string()),
                    transcript_id: "TX_MOUSE_TRP73".to_string(),
                    display_label: "Trp73".to_string(),
                    chromosome: "chr1".to_string(),
                    strand: "-".to_string(),
                    promoter_start_1based: 2000,
                    promoter_end_1based: 2109,
                    promoter_length_bp: promoter_sequence.len(),
                    tss_1based: 2059,
                    tss_position_0based: 50,
                    sequence_orientation: "transcription_aligned".to_string(),
                    promoter_sequence: Some(promoter_sequence),
                    ..gentle_protocol::OrthologPromoterRow::default()
                },
            ],
            relationship: gentle_protocol::GeneSetCohortRelationship::CoRegulated,
            ..gentle_protocol::OrthologPromoterCohortReport::default()
        });

    area.summarize_variant_followup_ortholog_promoter_comparison();

    let report = area
        .variant_followup_ui
        .cached_ortholog_promoter_comparison
        .as_ref()
        .expect("cached ortholog promoter comparison");
    assert_eq!(
        report.schema,
        gentle_protocol::ORTHOLOG_PROMOTER_COMPARISON_SCHEMA
    );
    assert_eq!(report.motifs_requested, vec!["SP1".to_string()]);
    assert_eq!(report.cohort.resolved_promoter_count, 2);
    assert_eq!(
        report.relationship,
        gentle_protocol::GeneSetCohortRelationship::CoRegulated
    );
    assert!(!report.promoter_summaries.is_empty());
}

#[test]
fn variant_followup_ortholog_builders_preserve_policy_export_path_and_normalization() {
    let dna = DNAsequence::from_sequence(&"A".repeat(120)).expect("sequence");
    let mut area = MainAreaDna::new(dna, Some("ortholog_gui".to_string()), None);
    area.variant_followup_ui.gene_label = "TP73".to_string();
    area.variant_followup_ui.ortholog_anchor_species = "Homo sapiens".to_string();
    area.variant_followup_ui.ortholog_anchor_genome_id = "HumanToy".to_string();
    area.variant_followup_ui.ortholog_target_species = "Mus musculus".to_string();
    area.variant_followup_ui.ortholog_target_genome_ids = "Mus musculus=MouseToy".to_string();
    area.variant_followup_ui.ortholog_resource_path = "orthologs.json".to_string();
    area.variant_followup_ui.promoter_upstream_bp = "1000".to_string();
    area.variant_followup_ui.promoter_downstream_bp = "200".to_string();
    area.variant_followup_ui.ortholog_ambiguity_policy =
        gentle_protocol::OrthologAmbiguityPolicy::Preserve;

    let cohort_op = area
        .variant_followup_ortholog_promoter_cohort_operation(Some(
            "ortholog_cohort.json".to_string(),
        ))
        .expect("build cohort operation");
    match cohort_op {
        Operation::ResolveOrthologPromoterCohort {
            ambiguity_policy,
            path,
            ..
        } => {
            assert_eq!(
                ambiguity_policy,
                gentle_protocol::OrthologAmbiguityPolicy::Preserve
            );
            assert_eq!(path.as_deref(), Some("ortholog_cohort.json"));
        }
        other => panic!("unexpected cohort operation: {other:?}"),
    }

    area.variant_followup_ui.score_track_motifs = "SP1".to_string();
    area.variant_followup_ui.ortholog_cutrun_dataset_ids = "human_cutrun, mouse_cutrun".to_string();
    area.variant_followup_ui.ortholog_cutrun_normalization_json = serde_json::json!({
        "normalization_method": "spike_in_scaled_cpm",
        "unit": "normalized_fragments_per_million",
        "comparison_reference": "shared_batch_1",
        "provenance": "synthetic GUI operation-builder test",
        "values": []
    })
    .to_string();
    area.variant_followup_ui.cached_ortholog_promoter_cohort =
        Some(gentle_protocol::OrthologPromoterCohortReport {
            schema: gentle_protocol::ORTHOLOG_PROMOTER_COHORT_SCHEMA.to_string(),
            request: gentle_protocol::OrthologPromoterCohortRequest {
                anchor_species: "Homo sapiens".to_string(),
                anchor_genome_id: "HumanToy".to_string(),
                anchor_gene_query: "TP73".to_string(),
                ..gentle_protocol::OrthologPromoterCohortRequest::default()
            },
            ..gentle_protocol::OrthologPromoterCohortReport::default()
        });

    let comparison_op = area
        .variant_followup_ortholog_promoter_comparison_operation(Some(
            "ortholog_comparison.json".to_string(),
        ))
        .expect("build comparison operation");
    match comparison_op {
        Operation::SummarizeOrthologPromoterComparison {
            cutrun_normalization,
            path,
            ..
        } => {
            let normalization = cutrun_normalization.expect("normalization input");
            assert_eq!(normalization.normalization_method, "spike_in_scaled_cpm");
            assert_eq!(normalization.comparison_reference, "shared_batch_1");
            assert_eq!(path.as_deref(), Some("ortholog_comparison.json"));
        }
        other => panic!("unexpected comparison operation: {other:?}"),
    }
}

#[test]
fn splicing_intron_regulatory_rows_merge_cached_attract_hits_with_intron_signals() {
    let view = SplicingExpertView {
        seq_id: "tp73".to_string(),
        target_feature_id: 1,
        scope: SplicingScopePreset::TargetGroupTargetStrand,
        group_label: "TP73".to_string(),
        strand: "+".to_string(),
        region_start_1based: 1,
        region_end_1based: 30,
        transcript_count: 1,
        unique_exon_count: 2,
        instruction: String::new(),
        presentation_fingerprint_sha256: String::new(),
        transcripts: vec![SplicingTranscriptLane {
            transcript_feature_id: 1,
            transcript_id: "ENSTTP73A".to_string(),
            label: "TP73-201".to_string(),
            strand: "+".to_string(),
            exons: vec![
                SplicingRange {
                    start_1based: 1,
                    end_1based: 10,
                },
                SplicingRange {
                    start_1based: 21,
                    end_1based: 30,
                },
            ],
            exon_cds_phases: vec![],
            introns: vec![SplicingRange {
                start_1based: 11,
                end_1based: 20,
            }],
            has_target_feature: true,
        }],
        unique_exons: vec![
            SplicingExonSummary {
                start_1based: 1,
                end_1based: 10,
                support_transcript_count: 1,
                constitutive: true,
            },
            SplicingExonSummary {
                start_1based: 21,
                end_1based: 30,
                support_transcript_count: 1,
                constitutive: true,
            },
        ],
        matrix_rows: vec![],
        boundaries: vec![],
        intron_signals: vec![SplicingIntronSignal {
            transcript_feature_id: 1,
            transcript_id: "ENSTTP73A".to_string(),
            donor_position_1based: 10,
            acceptor_position_1based: 21,
            intron_length_bp: 10,
            branchpoint_position_1based: Some(17),
            branchpoint_motif: "TACTAAC".to_string(),
            branchpoint_score: 9.5,
            branchpoint_annotation: "heuristic".to_string(),
            polypyrimidine_start_1based: Some(18),
            polypyrimidine_end_1based: Some(20),
            polypyrimidine_fraction: 0.91,
            polypyrimidine_annotation: "tract".to_string(),
        }],
        junctions: vec![],
        events: vec![],
    };
    let evidence = AttractSplicingEvidenceView {
        schema: "gentle.attract_splicing_evidence.v1".to_string(),
        seq_id: "tp73".to_string(),
        target_feature_id: 1,
        scope: SplicingScopePreset::TargetGroupTargetStrand,
        group_label: "TP73".to_string(),
        target_strand: "+".to_string(),
        settings: AttractSplicingEvidenceSettings::default(),
        requested_organism: Some("Homo sapiens".to_string()),
        resolved_organism: Some("Homo sapiens".to_string()),
        species_match_mode: AttractSpeciesMatchMode::ExactOrganism,
        scanned_transcript_count: 1,
        scanned_window_count: 3,
        unique_rbp_count: 3,
        hit_count: 4,
        pwm_scored_hit_count: 0,
        exact_length_pwm_hit_count: 0,
        windowed_pwm_hit_count: 0,
        consensus_hit_count: 4,
        active_resource_source: "synthetic".to_string(),
        active_resource_item_count: 4,
        active_resource_pwm_row_count: 0,
        active_resource_consensus_only_row_count: 4,
        active_resource_fingerprint: None,
        alternate_policy_summary: None,
        summary_rows: vec![],
        hit_rows: vec![
            AttractSplicingEvidenceHitRow {
                transcript_feature_id: 1,
                transcript_id: "ENSTTP73A".to_string(),
                transcript_label: "TP73-201".to_string(),
                transcript_strand: "+".to_string(),
                gene_name: "SRSF1".to_string(),
                organism: "Homo sapiens".to_string(),
                matrix_id: "M001".to_string(),
                motif_iupac: "GAAGAA".to_string(),
                model_kind: "consensus_iupac".to_string(),
                region_class: AttractRegionClass::DonorFlank,
                region_start_1based: 9,
                region_end_1based: 11,
                region_local_start_1based: 1,
                region_local_end_1based: 3,
                matched_sequence: "GAA".to_string(),
                match_score: 1.0,
                match_score_kind: "llr_bits".to_string(),
                match_score_quantile: None,
                quality_score: 3.0,
                exact_species_match: true,
                pwm_mapping_status: "none".to_string(),
                mapping_policy_used: "strict".to_string(),
                pfm_subwindow_start_1based: None,
                pfm_subwindow_end_1based: None,
                warnings: vec![],
            },
            AttractSplicingEvidenceHitRow {
                transcript_feature_id: 1,
                transcript_id: "ENSTTP73A".to_string(),
                transcript_label: "TP73-201".to_string(),
                transcript_strand: "+".to_string(),
                gene_name: "PTBP1".to_string(),
                organism: "Homo sapiens".to_string(),
                matrix_id: "M002".to_string(),
                motif_iupac: "TCTT".to_string(),
                model_kind: "consensus_iupac".to_string(),
                region_class: AttractRegionClass::AcceptorFlank,
                region_start_1based: 20,
                region_end_1based: 22,
                region_local_start_1based: 1,
                region_local_end_1based: 3,
                matched_sequence: "TCT".to_string(),
                match_score: 1.0,
                match_score_kind: "llr_bits".to_string(),
                match_score_quantile: None,
                quality_score: 3.0,
                exact_species_match: true,
                pwm_mapping_status: "none".to_string(),
                mapping_policy_used: "strict".to_string(),
                pfm_subwindow_start_1based: None,
                pfm_subwindow_end_1based: None,
                warnings: vec![],
            },
            AttractSplicingEvidenceHitRow {
                transcript_feature_id: 1,
                transcript_id: "ENSTTP73A".to_string(),
                transcript_label: "TP73-201".to_string(),
                transcript_strand: "+".to_string(),
                gene_name: "RBM5".to_string(),
                organism: "Homo sapiens".to_string(),
                matrix_id: "M003".to_string(),
                motif_iupac: "UGCAUG".to_string(),
                model_kind: "consensus_iupac".to_string(),
                region_class: AttractRegionClass::IntronBody,
                region_start_1based: 12,
                region_end_1based: 18,
                region_local_start_1based: 1,
                region_local_end_1based: 7,
                matched_sequence: "TGCATG".to_string(),
                match_score: 1.0,
                match_score_kind: "llr_bits".to_string(),
                match_score_quantile: None,
                quality_score: 3.0,
                exact_species_match: true,
                pwm_mapping_status: "none".to_string(),
                mapping_policy_used: "strict".to_string(),
                pfm_subwindow_start_1based: None,
                pfm_subwindow_end_1based: None,
                warnings: vec![],
            },
            AttractSplicingEvidenceHitRow {
                transcript_feature_id: 99,
                transcript_id: "OTHER".to_string(),
                transcript_label: "OTHER".to_string(),
                transcript_strand: "+".to_string(),
                gene_name: "IGNORE".to_string(),
                organism: "Homo sapiens".to_string(),
                matrix_id: "M004".to_string(),
                motif_iupac: "AAAA".to_string(),
                model_kind: "consensus_iupac".to_string(),
                region_class: AttractRegionClass::IntronBody,
                region_start_1based: 12,
                region_end_1based: 18,
                region_local_start_1based: 1,
                region_local_end_1based: 7,
                matched_sequence: "AAAA".to_string(),
                match_score: 1.0,
                match_score_kind: "llr_bits".to_string(),
                match_score_quantile: None,
                quality_score: 3.0,
                exact_species_match: true,
                pwm_mapping_status: "none".to_string(),
                mapping_policy_used: "strict".to_string(),
                pfm_subwindow_start_1based: None,
                pfm_subwindow_end_1based: None,
                warnings: vec![],
            },
        ],
        warnings: vec![],
    };

    let rows = MainAreaDna::splicing_intron_regulatory_rows(&view, Some(&evidence));

    assert_eq!(rows.len(), 1);
    assert_eq!(rows[0].donor_flank_hit_count, 1);
    assert_eq!(rows[0].acceptor_flank_hit_count, 1);
    assert_eq!(rows[0].intron_body_hit_count, 1);
    assert_eq!(rows[0].unique_rbp_count, 3);
    assert_eq!(rows[0].top_rbps, vec!["SRSF1", "PTBP1", "RBM5"]);
    let summary = MainAreaDna::splicing_intron_regulatory_summary_text(&rows[0]);
    assert!(summary.contains("branchpoint-like @ 17"));
    assert!(summary.contains("polyY tract 18..20"));
    assert!(summary.contains("3 unique RBP(s): SRSF1, PTBP1, RBM5"));
}

#[test]
fn variant_followup_handoff_result_uses_bundle_relative_artifacts() {
    let dna =
        DNAsequence::from_sequence("AAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAA").expect("sequence");
    let mut area = MainAreaDna::new(dna, Some("vkorc1_context".to_string()), None);
    area.variant_followup_ui.source_seq_id = "vkorc1_context".to_string();
    area.variant_followup_ui.variant_label_or_id = "rs9923231".to_string();
    area.variant_followup_ui.gene_label = "VKORC1".to_string();
    area.variant_followup_ui.fragment_output_id = "vkorc1_fragment".to_string();
    area.variant_followup_ui.reference_output_id = "vkorc1_reference".to_string();
    area.variant_followup_ui.alternate_output_id = "vkorc1_alternate".to_string();
    area.variant_followup_ui.reporter_backbone_seq_id =
        "gentle_mammalian_luciferase_backbone_v1".to_string();
    area.variant_followup_ui.reporter_backbone_path =
        "data/tutorial_inputs/gentle_mammalian_luciferase_backbone_v1.gb".to_string();
    let artifacts = area.variant_followup_bundle_artifacts(
        "vkorc1_reporter_reference",
        "vkorc1_reporter_alternate",
    );
    let report = VariantPromoterContextReport {
        schema: "gentle.variant_promoter_context.v1".to_string(),
        seq_id: "vkorc1_context".to_string(),
        sequence_length_bp: 6001,
        generated_at_unix_ms: 0,
        op_id: None,
        run_id: None,
        variant_label: "rs9923231".to_string(),
        variant_feature_id: Some(0),
        variant_start_0based: 3000,
        variant_end_0based_exclusive: 3001,
        variant_class: Some("snv".to_string()),
        genomic_ref: Some("C".to_string()),
        genomic_alt: Some("T".to_string()),
        genome_anchor: Some(SequenceGenomeAnchorSummary {
            seq_id: "vkorc1_context".to_string(),
            genome_id: "Human GRCh38 Ensembl 116".to_string(),
            chromosome: "16".to_string(),
            start_1based: 31093368,
            end_1based: 31099368,
            strand: Some('+'),
            anchor_verified: Some(true),
        }),
        chosen_gene_label: Some("VKORC1".to_string()),
        chosen_transcript_id: Some("ENST_TEST".to_string()),
        chosen_transcript_label: Some("VKORC1-201".to_string()),
        transcript_ambiguity_status: "resolved".to_string(),
        promoter_upstream_bp: 1000,
        promoter_downstream_bp: 200,
        promoter_overlap: true,
        signed_tss_distance_bp: Some(-88),
        overlapping_gene_labels: vec!["VKORC1".to_string()],
        overlapping_transcript_labels: vec!["VKORC1-201".to_string()],
        overlapping_promoter_labels: vec!["VKORC1 promoter".to_string()],
        overlapping_tfbs_labels: vec!["SP1".to_string()],
        overlapping_evidence: vec![],
        promoter_windows_considered: vec![],
        effect_tags: vec!["promoter_variant_candidate".to_string()],
        suggested_assay_ids: vec!["allele_paired_promoter_luciferase_reporter".to_string()],
        tfbs_focus_half_window_bp: 100,
        tfbs_near_variant_status: "annotations_present".to_string(),
        tfbs_region_summary: None,
        rationale: "Variant falls into the derived promoter window.".to_string(),
    };
    let candidates = PromoterReporterCandidateSet {
        schema: "gentle.promoter_reporter_candidates.v1".to_string(),
        seq_id: "vkorc1_context".to_string(),
        sequence_length_bp: 6001,
        generated_at_unix_ms: 0,
        op_id: None,
        run_id: None,
        anchor: None,
        fragment_policy: Default::default(),
        variant_label: "rs9923231".to_string(),
        chosen_gene_label: Some("VKORC1".to_string()),
        chosen_transcript_id: Some("ENST_TEST".to_string()),
        chosen_transcript_label: Some("VKORC1-201".to_string()),
        transcript_ambiguity_status: "resolved".to_string(),
        retain_downstream_from_tss_bp: 200,
        retain_upstream_beyond_variant_bp: 500,
        max_candidates: 5,
        recommended_candidate_id: "cand-1".to_string(),
        suggested_assay_ids: vec!["allele_paired_promoter_luciferase_reporter".to_string()],
        candidates: vec![],
        rejected_candidates: vec![],
    };
    let recommended = crate::engine::PromoterReporterFragmentCandidate {
        candidate_id: "cand-1".to_string(),
        gene_label: Some("VKORC1".to_string()),
        transcript_id: "ENST_TEST".to_string(),
        transcript_label: "VKORC1-201".to_string(),
        strand: "-".to_string(),
        tss_local_0based: 2412,
        promoter_class_id: None,
        transcript_count: None,
        transcript_ids: vec![],
        grouping_reason: None,
        anchor: None,
        evidence: vec![],
        variant_start_0based: 3000,
        variant_end_0based_exclusive: 3001,
        start_0based: 2412,
        end_0based_exclusive: 3501,
        length_bp: 1089,
        retain_downstream_from_tss_bp: 200,
        retain_upstream_beyond_variant_bp: 500,
        promoter_overlap: true,
        signed_tss_distance_bp: -88,
        rank: 1,
        recommended: true,
        rationale: "Top-ranked reverse-strand promoter fragment".to_string(),
    };

    let result = area.build_variant_followup_handoff_result_json(
        &artifacts,
        &report,
        &candidates,
        &recommended,
        "vkorc1_reporter_reference",
        "vkorc1_reporter_alternate",
    );

    assert_eq!(result["schema"].as_str(), Some("gentle.clawbio_handoff.v2"));
    assert_eq!(
        result["artifacts"]["promoter_context_svg"].as_str(),
        Some(artifacts.promoter_context_svg.as_str())
    );
    assert_eq!(
        result["design"]["construct_previews"]["reference"]["svg_path"].as_str(),
        Some(artifacts.reference_reporter_svg.as_str())
    );
    assert_eq!(
        result["design"]["construct_previews"]["alternate"]["svg_path"].as_str(),
        Some(artifacts.alternate_reporter_svg.as_str())
    );
}

#[test]
fn variant_followup_handoff_commands_render_svg_paths_expand_bundle_dir() {
    let dna =
        DNAsequence::from_sequence("AAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAA").expect("sequence");
    let mut area = MainAreaDna::new(dna, Some("vkorc1_context".to_string()), None);
    area.variant_followup_ui.source_seq_id = "vkorc1_context".to_string();
    area.variant_followup_ui.variant_label_or_id = "rs9923231".to_string();
    area.variant_followup_ui.gene_label = "VKORC1".to_string();
    area.variant_followup_ui.fragment_output_id = "vkorc1_fragment".to_string();
    area.variant_followup_ui.reference_output_id = "vkorc1_reference".to_string();
    area.variant_followup_ui.alternate_output_id = "vkorc1_alternate".to_string();
    area.variant_followup_ui.reporter_backbone_seq_id =
        "gentle_mammalian_luciferase_backbone_v1".to_string();
    area.variant_followup_ui.reporter_backbone_path =
        "data/tutorial_inputs/gentle_mammalian_luciferase_backbone_v1.gb".to_string();
    let artifacts =
        area.variant_followup_bundle_artifacts("rs9923231_reference", "rs9923231_alternate");
    let report = VariantPromoterContextReport {
        schema: "gentle.variant_promoter_context.v1".to_string(),
        seq_id: "vkorc1_context".to_string(),
        sequence_length_bp: 6001,
        generated_at_unix_ms: 0,
        op_id: None,
        run_id: None,
        variant_label: "rs9923231".to_string(),
        variant_feature_id: Some(0),
        variant_start_0based: 3000,
        variant_end_0based_exclusive: 3001,
        variant_class: Some("snv".to_string()),
        genomic_ref: Some("C".to_string()),
        genomic_alt: Some("T".to_string()),
        genome_anchor: Some(SequenceGenomeAnchorSummary {
            seq_id: "vkorc1_context".to_string(),
            genome_id: "Human GRCh38 Ensembl 116".to_string(),
            chromosome: "16".to_string(),
            start_1based: 31093368,
            end_1based: 31099368,
            strand: Some('+'),
            anchor_verified: Some(true),
        }),
        chosen_gene_label: Some("VKORC1".to_string()),
        chosen_transcript_id: Some("ENST_TEST".to_string()),
        chosen_transcript_label: Some("VKORC1-201".to_string()),
        transcript_ambiguity_status: "resolved".to_string(),
        promoter_upstream_bp: 1000,
        promoter_downstream_bp: 200,
        promoter_overlap: true,
        signed_tss_distance_bp: Some(-88),
        overlapping_gene_labels: vec!["VKORC1".to_string()],
        overlapping_transcript_labels: vec!["VKORC1-201".to_string()],
        overlapping_promoter_labels: vec!["VKORC1 promoter".to_string()],
        overlapping_tfbs_labels: vec!["SP1".to_string()],
        overlapping_evidence: vec![],
        promoter_windows_considered: vec![],
        effect_tags: vec!["promoter_variant_candidate".to_string()],
        suggested_assay_ids: vec!["allele_paired_promoter_luciferase_reporter".to_string()],
        tfbs_focus_half_window_bp: 100,
        tfbs_near_variant_status: "annotations_present".to_string(),
        tfbs_region_summary: None,
        rationale: "Variant falls into the derived promoter window.".to_string(),
    };
    let recommended = crate::engine::PromoterReporterFragmentCandidate {
        candidate_id: "cand-1".to_string(),
        gene_label: Some("VKORC1".to_string()),
        transcript_id: "ENST_TEST".to_string(),
        transcript_label: "VKORC1-201".to_string(),
        strand: "-".to_string(),
        tss_local_0based: 2412,
        promoter_class_id: None,
        transcript_count: None,
        transcript_ids: vec![],
        grouping_reason: None,
        anchor: None,
        evidence: vec![],
        variant_start_0based: 3000,
        variant_end_0based_exclusive: 3001,
        start_0based: 2412,
        end_0based_exclusive: 3501,
        length_bp: 1089,
        retain_downstream_from_tss_bp: 200,
        retain_upstream_beyond_variant_bp: 500,
        promoter_overlap: true,
        signed_tss_distance_bp: -88,
        rank: 1,
        recommended: true,
        rationale: "Top-ranked reverse-strand promoter fragment".to_string(),
    };

    let commands = area.build_variant_followup_handoff_commands(&artifacts, &report, &recommended);

    assert!(commands.contains("render-svg vkorc1_context linear \"$BUNDLE_DIR/"));
    assert!(commands.contains("render-svg rs9923231_reference circular \"$BUNDLE_DIR/"));
    assert!(commands.contains("render-svg rs9923231_alternate circular \"$BUNDLE_DIR/"));
    assert!(!commands.contains(
        "RenderSequenceSvg\":{\"seq_id\":\"vkorc1_context\",\"mode\":\"Linear\",\"path\":\"$BUNDLE_DIR/"
    ));
    assert!(commands.contains("--alternate-base 'REVIEW_REQUIRED'"));
    area.variant_followup_ui.alternate_allele = "T; echo 'not-a-command'".to_string();
    let quoted = area.build_variant_followup_handoff_commands(&artifacts, &report, &recommended);
    assert!(quoted.contains("--alternate-base 'T; echo '\\''not-a-command'\\'''"));
    assert!(!quoted.contains("--alternate-base T; echo"));
}

#[test]
fn open_dotplot_for_feature_opens_transcript_dotplot_on_explicit_request() {
    let mut dna =
        DNAsequence::from_sequence("AAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAA").expect("sequence");
    dna.features_mut().push(Feature {
        kind: "gene".into(),
        location: Location::simple_range(2, 34),
        qualifiers: vec![
            ("gene".into(), Some("GENE1".to_string())),
            ("label".into(), Some("GENE1".to_string())),
        ],
    });
    dna.features_mut().push(Feature {
        kind: "mRNA".into(),
        location: Location::Join(vec![
            Location::simple_range(2, 8),
            Location::simple_range(12, 20),
            Location::simple_range(26, 34),
        ]),
        qualifiers: vec![
            ("gene".into(), Some("GENE1".to_string())),
            ("transcript_id".into(), Some("NM_TEST_1".to_string())),
            ("label".into(), Some("NM_TEST_1".to_string())),
        ],
    });
    let mut state = ProjectState::default();
    state.sequences.insert("seq_gene".to_string(), dna.clone());
    let engine = Arc::new(RwLock::new(GentleEngine::from_state(state)));
    let mut area = MainAreaDna::new(dna, Some("seq_gene".to_string()), Some(engine));

    area.primary_map_mode = PrimaryMapMode::Splicing;
    let opened = area.open_dotplot_for_feature(0, "test");

    assert!(opened);
    assert!(area.show_dotplot_window);
    assert_eq!(area.primary_map_mode, PrimaryMapMode::Splicing);
    assert_eq!(area.dotplot_ui.reference_seq_id, "seq_gene");
    match area.description_cache_expert_view.as_ref() {
        Some(FeatureExpertView::Splicing(view)) => {
            assert_eq!(view.target_feature_id, 0);
            assert_eq!(view.group_label, "GENE1");
        }
        other => panic!("expected splicing expert view for dotplot action, got {other:?}"),
    }
}

#[test]
fn show_splicing_expert_for_rna_read_mapping_view_selects_current_mapping_report() {
    let dna = DNAsequence::from_sequence("ACGT").unwrap();
    let mut area = MainAreaDna::new(dna, Some("seq1".to_string()), None);
    area.rna_reads_ui.report_id = "tp73_run".to_string();
    area.rna_read_mapping_window_view = Some(Arc::new(SplicingExpertView {
        seq_id: "seq1".to_string(),
        target_feature_id: 17,
        scope: SplicingScopePreset::AllOverlappingAnyStrand,
        group_label: "TP73".to_string(),
        strand: "+".to_string(),
        region_start_1based: 1,
        region_end_1based: 4,
        transcript_count: 0,
        unique_exon_count: 0,
        instruction: String::new(),
        presentation_fingerprint_sha256: String::new(),
        transcripts: vec![],
        unique_exons: vec![],
        matrix_rows: vec![],
        boundaries: vec![],
        intron_signals: vec![],
        junctions: vec![],
        events: vec![],
    }));

    area.show_splicing_expert_for_rna_read_mapping_view();
    assert!(area.show_splicing_expert_window);
    assert_eq!(area.rna_read_evidence_ui.selected_report_id, "tp73_run");
}

#[test]
fn sanitize_workflow_run_id_component_normalizes_symbols_and_case() {
    assert_eq!(
        MainAreaDna::sanitize_workflow_run_id_component("TP73 (tp73.ncbi)/RNA"),
        "tp73_tp73_ncbi_rna"
    );
    assert_eq!(MainAreaDna::sanitize_workflow_run_id_component("___"), "");
}

#[test]
fn default_rna_read_workflow_run_id_uses_sanitized_components() {
    assert_eq!(
        MainAreaDna::default_rna_read_workflow_run_id("TP73.ncbi", "cdna SRR32957124"),
        "workflow_rna_reads_tp73_ncbi_cdna_srr32957124"
    );
    assert_eq!(
        MainAreaDna::default_rna_read_workflow_run_id("", ""),
        "workflow_rna_reads_seq_cdna"
    );
}

#[test]
fn default_rna_read_report_id_tracks_scope_origin_and_target_genes() {
    let view = SplicingExpertView {
        seq_id: "TP73.ncbi".to_string(),
        target_feature_id: 42,
        scope: SplicingScopePreset::TargetGroupTargetStrand,
        group_label: "TP73".to_string(),
        strand: "+".to_string(),
        region_start_1based: 1,
        region_end_1based: 8,
        transcript_count: 0,
        unique_exon_count: 0,
        instruction: String::new(),
        presentation_fingerprint_sha256: String::new(),
        transcripts: vec![],
        unique_exons: vec![],
        matrix_rows: vec![],
        boundaries: vec![],
        intron_signals: vec![],
        junctions: vec![],
        events: vec![],
    };
    let mut ui_state = RnaReadInterpretOpsUiState::default();
    ui_state.input_path = "/tmp/SRR32957124.fasta.gz".to_string();
    ui_state.scope = SplicingScopePreset::TargetGroupTargetStrand;
    ui_state.origin_mode = RnaReadOriginMode::MultiGeneSparse;
    ui_state.target_gene_ids = "TP53 TP63".to_string();

    assert_eq!(
        MainAreaDna::default_rna_read_report_id(&view, &ui_state),
        "rna_tp73_srr32957124_ncdna_tgts_mgs_tg_tp53_tp63"
    );
}

#[test]
fn build_splicing_rna_read_workflow_uses_interpret_payload_and_autorunid() {
    let dna = DNAsequence::from_sequence("ACGTACGT").expect("sequence");
    let mut area = MainAreaDna::new(dna, Some("TP73.ncbi".to_string()), None);
    area.rna_reads_ui.input_path = "/tmp/SRR32957124.fasta.gz".to_string();
    area.rna_reads_ui.seed_stride_bp = "3".to_string();
    area.rna_reads_ui.report_id.clear();
    area.workflow_run_id.clear();
    let view = SplicingExpertView {
        seq_id: "TP73.ncbi".to_string(),
        target_feature_id: 42,
        scope: SplicingScopePreset::AllOverlappingAnyStrand,
        group_label: "TP73".to_string(),
        strand: "+".to_string(),
        region_start_1based: 1,
        region_end_1based: 8,
        transcript_count: 0,
        unique_exon_count: 0,
        instruction: String::new(),
        presentation_fingerprint_sha256: String::new(),
        transcripts: vec![],
        unique_exons: vec![],
        matrix_rows: vec![],
        boundaries: vec![],
        intron_signals: vec![],
        junctions: vec![],
        events: vec![],
    };

    let workflow = area
        .build_splicing_rna_read_workflow(&view)
        .expect("workflow");
    assert_eq!(
        workflow.run_id,
        "workflow_rna_reads_tp73_ncbi_rna_tp73_srr32957124_ncdna_aoas_sg"
    );
    assert_eq!(workflow.ops.len(), 1);
    match &workflow.ops[0] {
        Operation::InterpretRnaReads {
            seq_id,
            seed_feature_id,
            input_path,
            seed_filter,
            report_id,
            ..
        } => {
            assert_eq!(seq_id, "TP73.ncbi");
            assert_eq!(*seed_feature_id, 42);
            assert_eq!(input_path, "/tmp/SRR32957124.fasta.gz");
            assert_eq!(seed_filter.seed_stride_bp, 3);
            assert_eq!(
                report_id.as_deref(),
                Some("rna_tp73_srr32957124_ncdna_aoas_sg")
            );
        }
        other => panic!("unexpected workflow op: {other:?}"),
    }
    assert_eq!(
        area.rna_reads_ui.report_id,
        "rna_tp73_srr32957124_ncdna_aoas_sg"
    );
}

#[test]
fn build_splicing_rna_read_workflow_keeps_manual_report_id_override() {
    let dna = DNAsequence::from_sequence("ACGTACGT").expect("sequence");
    let mut area = MainAreaDna::new(dna, Some("TP73.ncbi".to_string()), None);
    area.rna_reads_ui.input_path = "/tmp/SRR32957124.fasta.gz".to_string();
    area.rna_reads_ui.report_id = "tp73_manual_review".to_string();
    area.rna_reads_ui.report_id_auto_sync = false;
    area.workflow_run_id.clear();
    let view = SplicingExpertView {
        seq_id: "TP73.ncbi".to_string(),
        target_feature_id: 42,
        scope: SplicingScopePreset::AllOverlappingAnyStrand,
        group_label: "TP73".to_string(),
        strand: "+".to_string(),
        region_start_1based: 1,
        region_end_1based: 8,
        transcript_count: 0,
        unique_exon_count: 0,
        instruction: String::new(),
        presentation_fingerprint_sha256: String::new(),
        transcripts: vec![],
        unique_exons: vec![],
        matrix_rows: vec![],
        boundaries: vec![],
        intron_signals: vec![],
        junctions: vec![],
        events: vec![],
    };

    let workflow = area
        .build_splicing_rna_read_workflow(&view)
        .expect("workflow");
    assert_eq!(
        workflow.run_id,
        "workflow_rna_reads_tp73_ncbi_tp73_manual_review"
    );
    match &workflow.ops[0] {
        Operation::InterpretRnaReads { report_id, .. } => {
            assert_eq!(report_id.as_deref(), Some("tp73_manual_review"));
        }
        other => panic!("unexpected workflow op: {other:?}"),
    }
    assert_eq!(area.rna_reads_ui.report_id, "tp73_manual_review");
}

#[test]
fn legacy_rna_read_ui_state_keeps_manual_report_id_after_load() {
    let legacy_json = serde_json::json!({
        "input_path": "/tmp/SRR32957124.fasta.gz",
        "report_id": "tp73_manual_review"
    });
    let mut loaded =
        serde_json::from_value::<RnaReadInterpretOpsUiState>(legacy_json).expect("legacy ui");
    assert!(
        loaded.report_id_auto_sync,
        "legacy default still deserializes as auto"
    );
    assert!(
        !loaded.report_id_auto_sync_explicit,
        "legacy state should not carry the explicit auto/manual marker"
    );
    loaded.normalize_loaded_state();
    assert!(
        !loaded.report_id_auto_sync,
        "legacy manual report IDs should stay manual after normalization"
    );
    assert!(loaded.report_id_auto_sync_explicit);

    let dna = DNAsequence::from_sequence("ACGTACGT").expect("sequence");
    let mut area = MainAreaDna::new(dna, Some("TP73.ncbi".to_string()), None);
    area.rna_reads_ui = loaded;
    area.workflow_run_id.clear();
    let view = SplicingExpertView {
        seq_id: "TP73.ncbi".to_string(),
        target_feature_id: 42,
        scope: SplicingScopePreset::AllOverlappingAnyStrand,
        group_label: "TP73".to_string(),
        strand: "+".to_string(),
        region_start_1based: 1,
        region_end_1based: 8,
        transcript_count: 0,
        unique_exon_count: 0,
        instruction: String::new(),
        presentation_fingerprint_sha256: String::new(),
        transcripts: vec![],
        unique_exons: vec![],
        matrix_rows: vec![],
        boundaries: vec![],
        intron_signals: vec![],
        junctions: vec![],
        events: vec![],
    };

    let workflow = area
        .build_splicing_rna_read_workflow(&view)
        .expect("workflow");
    assert_eq!(
        workflow.run_id,
        "workflow_rna_reads_tp73_ncbi_tp73_manual_review"
    );
    match &workflow.ops[0] {
        Operation::InterpretRnaReads { report_id, .. } => {
            assert_eq!(report_id.as_deref(), Some("tp73_manual_review"));
        }
        other => panic!("unexpected workflow op: {other:?}"),
    }
    assert_eq!(area.rna_reads_ui.report_id, "tp73_manual_review");
}

#[test]
fn explicit_auto_rna_read_ui_state_stays_auto_after_load() {
    let mut ui_state = RnaReadInterpretOpsUiState::default();
    ui_state.input_path = "/tmp/SRR32957124.fasta.gz".to_string();
    ui_state.report_id = "rna_tp73_srr32957124_ncdna_aoas_sg".to_string();
    let serialized = serde_json::to_value(&ui_state).expect("serialize ui");
    let mut loaded =
        serde_json::from_value::<RnaReadInterpretOpsUiState>(serialized).expect("reload ui");
    loaded.normalize_loaded_state();
    assert!(loaded.report_id_auto_sync);
    assert!(loaded.report_id_auto_sync_explicit);
}

#[test]
fn apply_rna_reads_demo_specificity_preset_sets_expected_seed_gates() {
    let dna = DNAsequence::from_sequence("ACGT").unwrap();
    let mut area = MainAreaDna::new(dna, None, None);
    area.apply_rna_reads_demo_specificity_preset();
    assert_eq!(
        area.rna_reads_ui.scope,
        SplicingScopePreset::TargetGroupTargetStrand
    );
    assert_eq!(area.rna_reads_ui.kmer_len, "10");
    assert_eq!(area.rna_reads_ui.seed_stride_bp, "1");
    assert!(area.rna_reads_ui.cdna_poly_t_flip_enabled);
    assert_eq!(area.rna_reads_ui.min_seed_hit_fraction, "0.30");
    assert_eq!(area.rna_reads_ui.min_weighted_seed_hit_fraction, "0.07");
    assert_eq!(area.rna_reads_ui.min_unique_matched_kmers, "16");
    assert_eq!(area.rna_reads_ui.min_chain_consistency_fraction, "0.60");
    assert_eq!(area.rna_reads_ui.max_median_transcript_gap, "3.0");
    assert_eq!(area.rna_reads_ui.min_confirmed_exon_transitions, "1");
    assert_eq!(area.rna_reads_ui.min_transition_support_fraction, "0.10");
    assert!(area.rna_reads_ui.show_advanced);
}

#[test]
fn apply_rna_read_dense_similarity_preset_sets_hash_and_dotplot_knobs() {
    let dna = DNAsequence::from_sequence("ACGT").unwrap();
    let mut area = MainAreaDna::new(dna, None, None);
    area.apply_rna_read_dense_similarity_preset();
    assert_eq!(area.rna_reads_ui.kmer_len, "9");
    assert_eq!(area.rna_reads_ui.seed_stride_bp, "1");
    assert_eq!(area.dotplot_ui.word_size, "9");
    assert_eq!(area.dotplot_ui.step_bp, "1");
    assert_eq!(area.dotplot_ui.max_mismatches, "0");
    assert!(area.dotplot_ui.tile_bp.is_empty());
    assert!(area.rna_reads_ui.show_advanced);
}

#[test]
fn rna_read_overlap_summaries_state_overlap_and_order_depth() {
    let dna = DNAsequence::from_sequence("ACGT").unwrap();
    let mut area = MainAreaDna::new(dna, None, None);
    area.rna_reads_ui.kmer_len = "9".to_string();
    area.rna_reads_ui.seed_stride_bp = "1".to_string();
    area.dotplot_ui.word_size = "9".to_string();
    area.dotplot_ui.step_bp = "3".to_string();
    let hash = area.rna_read_hash_parameter_summary();
    let dotplot = area.rna_read_dotplot_parameter_summary();
    assert!(hash.contains("overlap by 8 bp"));
    assert!(hash.contains("9 consecutive ordered windows"));
    assert!(dotplot.contains("overlap by 6 bp"));
    assert!(dotplot.contains("up to 3 consecutive ordered windows"));
}

#[test]
fn rna_read_statistics_tab_defaults_to_thresholded_cdna() {
    let dna = DNAsequence::from_sequence("ACGT").unwrap();
    let area = MainAreaDna::new(dna, None, None);
    assert_eq!(
        area.rna_read_statistics_tab,
        super::RnaReadEvidenceSourceTab::ThresholdedCdna
    );
}

#[test]
fn rna_read_mapped_cdna_subview_defaults_to_read_effects() {
    let dna = DNAsequence::from_sequence("ACGT").unwrap();
    let area = MainAreaDna::new(dna, None, None);
    assert_eq!(
        area.rna_read_mapped_cdna_subview,
        super::RnaReadMappedCdnaSubview::ReadEffects
    );
}

#[test]
fn rna_read_alignment_effect_controls_default_to_all_rank_no_search() {
    let dna = DNAsequence::from_sequence("ACGT").unwrap();
    let area = MainAreaDna::new(dna, None, None);
    assert_eq!(
        area.rna_read_alignment_effect_filter,
        super::RnaReadAlignmentEffectFilter::AllAligned
    );
    assert_eq!(
        area.rna_read_alignment_effect_sort_key,
        super::RnaReadAlignmentEffectSortKey::Rank
    );
    assert!(area.rna_read_alignment_effect_search.is_empty());
    assert_eq!(area.rna_read_alignment_effect_score_bin_index, None);
}

#[test]
fn saved_rna_read_report_payloads_are_cached_and_invalidated_on_commit() {
    let dna = DNAsequence::from_sequence("ACGTACGT").expect("sequence");
    let mut state = ProjectState::default();
    state.sequences.insert("seq1".to_string(), dna.clone());
    let engine = Arc::new(RwLock::new(GentleEngine::from_state(state)));
    let report = RnaReadInterpretationReport {
        report_id: "rna_cache_demo".to_string(),
        seq_id: "seq1".to_string(),
        seed_feature_id: 9,
        read_count_total: 1,
        read_count_seed_passed: 1,
        read_count_aligned: 1,
        score_density_bins: vec![0; 40],
        hits: vec![RnaReadInterpretationHit {
            record_index: 0,
            header_id: "read0".to_string(),
            sequence: "ACGTACGT".to_string(),
            read_length_bp: 8,
            tested_kmers: 8,
            matched_kmers: 8,
            seed_hit_fraction: 1.0,
            passed_seed_filter: true,
            best_mapping: Some(RnaReadMappingHit {
                transcript_feature_id: 9,
                transcript_id: "TX1".to_string(),
                transcript_label: "TX1".to_string(),
                strand: "+".to_string(),
                query_end_0based_exclusive: 8,
                target_start_1based: 1,
                target_end_1based: 8,
                target_end_offset_0based_exclusive: 8,
                matches: 8,
                score: 16,
                identity_fraction: 1.0,
                query_coverage_fraction: 1.0,
                ..RnaReadMappingHit::default()
            }),
            ..RnaReadInterpretationHit::default()
        }],
        ..RnaReadInterpretationReport::default()
    };
    engine
        .write()
        .expect("engine")
        .commit_rna_read_report(report.clone())
        .expect("commit report");
    let mut area = MainAreaDna::new(dna, Some("seq1".to_string()), Some(engine));
    area.rna_read_evidence_ui.selected_report_id = report.report_id.clone();
    let view = SplicingExpertView {
        seq_id: "seq1".to_string(),
        target_feature_id: 9,
        scope: SplicingScopePreset::AllOverlappingAnyStrand,
        group_label: "demo".to_string(),
        strand: "+".to_string(),
        region_start_1based: 1,
        region_end_1based: 8,
        transcript_count: 1,
        unique_exon_count: 0,
        instruction: String::new(),
        presentation_fingerprint_sha256: String::new(),
        transcripts: vec![],
        unique_exons: vec![],
        matrix_rows: vec![],
        boundaries: vec![],
        intron_signals: vec![],
        junctions: vec![],
        events: vec![],
    };

    let summaries_a = area.matching_rna_read_report_summaries_for_splicing_view(&view);
    let summaries_b = area.matching_rna_read_report_summaries_for_splicing_view(&view);
    assert!(Arc::ptr_eq(&summaries_a, &summaries_b));

    let saved_report_a = area.current_saved_rna_read_report().expect("saved report");
    let saved_report_b = area
        .current_saved_rna_read_report()
        .expect("saved report cache");
    assert!(Arc::ptr_eq(&saved_report_a, &saved_report_b));

    let progress_a = area
        .current_rna_read_evidence_progress_for_view(&view, Some(saved_report_a.as_ref()))
        .expect("cached progress");
    let progress_b = area
        .current_rna_read_evidence_progress_for_view(&view, Some(saved_report_a.as_ref()))
        .expect("cached progress");
    assert!(Arc::ptr_eq(&progress_a, &progress_b));

    let inspection_a = area
        .current_saved_rna_read_alignment_inspection(saved_report_a.hits.len(), None)
        .expect("inspection");
    let inspection_b = area
        .current_saved_rna_read_alignment_inspection(saved_report_a.hits.len(), None)
        .expect("inspection cache");
    assert!(Arc::ptr_eq(&inspection_a, &inspection_b));

    let mut updated_report = report.clone();
    updated_report.read_count_total = 2;
    updated_report.read_count_seed_passed = 2;
    updated_report.hits.push(RnaReadInterpretationHit {
        record_index: 1,
        header_id: "read1".to_string(),
        sequence: "ACGTACGA".to_string(),
        read_length_bp: 8,
        tested_kmers: 8,
        matched_kmers: 7,
        seed_hit_fraction: 0.875,
        passed_seed_filter: true,
        ..RnaReadInterpretationHit::default()
    });
    area.commit_completed_rna_read_task_outcome(RnaReadTaskOutcome::Interpret(updated_report))
        .expect("commit updated report");

    let summaries_c = area.matching_rna_read_report_summaries_for_splicing_view(&view);
    assert!(!Arc::ptr_eq(&summaries_a, &summaries_c));
    let saved_report_c = area
        .current_saved_rna_read_report()
        .expect("refreshed saved report");
    assert!(!Arc::ptr_eq(&saved_report_a, &saved_report_c));
    let progress_c = area
        .current_rna_read_evidence_progress_for_view(&view, Some(saved_report_c.as_ref()))
        .expect("refreshed progress");
    assert!(!Arc::ptr_eq(&progress_a, &progress_c));
    assert_eq!(progress_c.reads_processed, 2);
}

#[test]
fn mapping_workspace_uses_saved_report_progress_without_evidence_selection() {
    let dna = DNAsequence::from_sequence("ACGTACGT").expect("sequence");
    let mut state = ProjectState::default();
    state.sequences.insert("seq1".to_string(), dna.clone());
    let engine = Arc::new(RwLock::new(GentleEngine::from_state(state)));
    let report = RnaReadInterpretationReport {
        report_id: "rna_workspace_demo".to_string(),
        seq_id: "seq1".to_string(),
        seed_feature_id: 9,
        read_count_total: 1,
        read_count_seed_passed: 1,
        read_count_aligned: 1,
        score_density_bins: {
            let mut bins = vec![0; 40];
            bins[39] = 1;
            bins
        },
        hits: vec![RnaReadInterpretationHit {
            record_index: 0,
            header_id: "read0".to_string(),
            sequence: "ACGTACGT".to_string(),
            read_length_bp: 8,
            tested_kmers: 8,
            matched_kmers: 8,
            seed_hit_fraction: 1.0,
            weighted_seed_hit_fraction: 1.0,
            passed_seed_filter: true,
            best_mapping: Some(RnaReadMappingHit {
                transcript_feature_id: 9,
                transcript_id: "TX1".to_string(),
                transcript_label: "TX1".to_string(),
                strand: "+".to_string(),
                query_end_0based_exclusive: 8,
                target_start_1based: 1,
                target_end_1based: 8,
                target_end_offset_0based_exclusive: 8,
                matches: 8,
                score: 16,
                identity_fraction: 1.0,
                query_coverage_fraction: 1.0,
                ..RnaReadMappingHit::default()
            }),
            ..RnaReadInterpretationHit::default()
        }],
        ..RnaReadInterpretationReport::default()
    };
    engine
        .write()
        .expect("engine")
        .commit_rna_read_report(report)
        .expect("commit report");
    let mut area = MainAreaDna::new(dna, Some("seq1".to_string()), Some(engine));
    area.rna_reads_ui.report_id = "rna_workspace_demo".to_string();
    area.rna_read_evidence_ui.selected_report_id.clear();
    let view = SplicingExpertView {
        seq_id: "seq1".to_string(),
        target_feature_id: 9,
        scope: SplicingScopePreset::AllOverlappingAnyStrand,
        group_label: "demo".to_string(),
        strand: "+".to_string(),
        region_start_1based: 1,
        region_end_1based: 8,
        transcript_count: 1,
        unique_exon_count: 0,
        instruction: String::new(),
        presentation_fingerprint_sha256: String::new(),
        transcripts: vec![],
        unique_exons: vec![],
        matrix_rows: vec![],
        boundaries: vec![],
        intron_signals: vec![],
        junctions: vec![],
        events: vec![],
    };

    area.sync_rna_read_evidence_selection_to_mapping_report();
    assert_eq!(
        area.rna_read_evidence_ui.selected_report_id,
        "rna_workspace_demo"
    );

    let progress = area
        .current_rna_read_mapping_progress_for_view(&view)
        .expect("workspace progress");
    assert_eq!(progress.reads_processed, 1);
    assert_eq!(progress.aligned, 1);
    assert_eq!(progress.score_density_bins[39], 1);
    assert_eq!(progress.top_hits_preview.len(), 1);
}

#[test]
fn sync_rna_read_evidence_selection_to_mapping_report_clears_report_scoped_row_state() {
    let dna = DNAsequence::from_sequence("ACGTACGT").expect("sequence");
    let mut area = MainAreaDna::new(dna, Some("seq1".to_string()), None);
    area.rna_read_evidence_ui.selected_report_id = "old_report".to_string();
    area.rna_reads_ui.report_id = "new_report".to_string();
    area.rna_seed_selected_record_indices = BTreeSet::from([2usize, 7usize]);
    area.rna_seed_highlight_record_index = Some(7);
    area.rna_read_alignment_effect_score_bin_index = Some(39);
    area.rna_read_alignment_detail_visible_key = Some("old_report|7".to_string());

    area.sync_rna_read_evidence_selection_to_mapping_report();

    assert_eq!(area.rna_read_evidence_ui.selected_report_id, "new_report");
    assert!(area.rna_seed_selected_record_indices.is_empty());
    assert_eq!(area.rna_seed_highlight_record_index, None);
    assert_eq!(area.rna_read_alignment_effect_score_bin_index, None);
    assert_eq!(area.rna_read_alignment_detail_visible_key, None);
}

#[test]
fn mapping_workspace_ignores_saved_report_progress_for_other_splicing_view() {
    let dna = DNAsequence::from_sequence("ACGTACGT").expect("sequence");
    let mut state = ProjectState::default();
    state.sequences.insert("seq1".to_string(), dna.clone());
    let engine = Arc::new(RwLock::new(GentleEngine::from_state(state)));
    engine
        .write()
        .expect("engine")
        .commit_rna_read_report(RnaReadInterpretationReport {
            report_id: "other_locus".to_string(),
            seq_id: "seq1".to_string(),
            seed_feature_id: 7,
            read_count_total: 1,
            read_count_seed_passed: 1,
            hits: vec![RnaReadInterpretationHit {
                record_index: 0,
                header_id: "read0".to_string(),
                sequence: "ACGTACGT".to_string(),
                read_length_bp: 8,
                tested_kmers: 8,
                matched_kmers: 8,
                seed_hit_fraction: 1.0,
                passed_seed_filter: true,
                ..RnaReadInterpretationHit::default()
            }],
            ..RnaReadInterpretationReport::default()
        })
        .expect("commit report");
    let mut area = MainAreaDna::new(dna, Some("seq1".to_string()), Some(engine));
    area.rna_reads_ui.report_id = "other_locus".to_string();
    area.rna_reads_ui.report_id_auto_sync = false;
    area.rna_reads_ui.input_path = "/tmp/reads.fa".to_string();
    let view = SplicingExpertView {
        seq_id: "seq1".to_string(),
        target_feature_id: 9,
        scope: SplicingScopePreset::AllOverlappingAnyStrand,
        group_label: "demo".to_string(),
        strand: "+".to_string(),
        region_start_1based: 1,
        region_end_1based: 8,
        transcript_count: 1,
        unique_exon_count: 0,
        instruction: String::new(),
        presentation_fingerprint_sha256: String::new(),
        transcripts: vec![],
        unique_exons: vec![],
        matrix_rows: vec![],
        boundaries: vec![],
        intron_signals: vec![],
        junctions: vec![],
        events: vec![],
    };

    assert!(
        area.current_rna_read_mapping_progress_for_view(&view)
            .is_none()
    );
    let align_error = area
        .build_splicing_rna_read_align_operation(&view, None)
        .expect_err("stale report id should not align from this workspace");
    assert!(align_error.contains("belongs to seq1 feature n-7"));
    let interpret_error = area
        .build_splicing_rna_read_interpret_operation(&view)
        .expect_err("stale report id should not be overwritten from this workspace");
    assert!(interpret_error.contains("belongs to seq1 feature n-7"));
}

#[test]
fn unaligned_saved_report_progress_skips_alignment_inspection() {
    let dna = DNAsequence::from_sequence("ACGTACGT").expect("sequence");
    let mut state = ProjectState::default();
    state.sequences.insert("seq1".to_string(), dna.clone());
    let engine = Arc::new(RwLock::new(GentleEngine::from_state(state)));
    let report = RnaReadInterpretationReport {
        report_id: "rna_unaligned_demo".to_string(),
        seq_id: "seq1".to_string(),
        seed_feature_id: 9,
        read_count_total: 1,
        read_count_seed_passed: 1,
        hits: vec![RnaReadInterpretationHit {
            record_index: 0,
            header_id: "read0".to_string(),
            sequence: "ACGTACGT".to_string(),
            read_length_bp: 8,
            tested_kmers: 8,
            matched_kmers: 8,
            seed_hit_fraction: 1.0,
            passed_seed_filter: true,
            ..RnaReadInterpretationHit::default()
        }],
        ..RnaReadInterpretationReport::default()
    };
    engine
        .write()
        .expect("engine")
        .commit_rna_read_report(report.clone())
        .expect("commit report");
    let mut area = MainAreaDna::new(dna, Some("seq1".to_string()), Some(engine));
    area.rna_read_evidence_ui.selected_report_id = report.report_id.clone();
    let view = SplicingExpertView {
        seq_id: "seq1".to_string(),
        target_feature_id: 9,
        scope: SplicingScopePreset::AllOverlappingAnyStrand,
        group_label: "demo".to_string(),
        strand: "+".to_string(),
        region_start_1based: 1,
        region_end_1based: 8,
        transcript_count: 1,
        unique_exon_count: 0,
        instruction: String::new(),
        presentation_fingerprint_sha256: String::new(),
        transcripts: vec![],
        unique_exons: vec![],
        matrix_rows: vec![],
        boundaries: vec![],
        intron_signals: vec![],
        junctions: vec![],
        events: vec![],
    };

    let saved_report = area.current_saved_rna_read_report().expect("saved report");
    let progress = area
        .current_rna_read_evidence_progress_for_view(&view, Some(saved_report.as_ref()))
        .expect("saved progress");

    assert!(progress.mapped_exon_support_frequencies.is_empty());
    assert!(progress.mapped_junction_support_frequencies.is_empty());
    assert!(area.cached_rna_read_alignment_inspections.is_empty());
}

#[test]
fn rna_read_alignment_inspection_errors_are_cached() {
    let dna = DNAsequence::from_sequence("ACGT").expect("sequence");
    let mut state = ProjectState::default();
    state.sequences.insert("seq1".to_string(), dna.clone());
    let engine = Arc::new(RwLock::new(GentleEngine::from_state(state)));
    let mut area = MainAreaDna::new(dna, Some("seq1".to_string()), Some(engine));

    let err_a = area
        .saved_rna_read_alignment_inspection_for_report_id("missing_report", 1, None)
        .expect_err("missing report should fail");
    assert_eq!(area.cached_rna_read_alignment_inspections.len(), 1);
    match &area.cached_rna_read_alignment_inspections[0].result {
        Err(cached) => assert_eq!(cached, &err_a),
        Ok(_) => panic!("expected cached alignment inspection error"),
    }

    let err_b = area
        .saved_rna_read_alignment_inspection_for_report_id("missing_report", 1, None)
        .expect_err("missing report should still fail");
    assert_eq!(err_a, err_b);
    assert_eq!(area.cached_rna_read_alignment_inspections.len(), 1);
}

#[test]
fn rna_read_alignment_display_errors_are_cached() {
    let dna = DNAsequence::from_sequence("ACGTACGT").expect("sequence");
    let mut state = ProjectState::default();
    state.sequences.insert("seq1".to_string(), dna.clone());
    let engine = Arc::new(RwLock::new(GentleEngine::from_state(state)));
    let report = RnaReadInterpretationReport {
        report_id: "rna_alignment_display_err".to_string(),
        seq_id: "seq1".to_string(),
        seed_feature_id: 9,
        read_count_total: 1,
        read_count_seed_passed: 1,
        hits: vec![RnaReadInterpretationHit {
            record_index: 0,
            header_id: "read0".to_string(),
            sequence: "ACGTACGT".to_string(),
            read_length_bp: 8,
            tested_kmers: 8,
            matched_kmers: 8,
            seed_hit_fraction: 1.0,
            passed_seed_filter: true,
            ..RnaReadInterpretationHit::default()
        }],
        ..RnaReadInterpretationReport::default()
    };
    engine
        .write()
        .expect("engine")
        .commit_rna_read_report(report.clone())
        .expect("commit report");
    let mut area = MainAreaDna::new(dna, Some("seq1".to_string()), Some(engine));
    area.rna_read_evidence_ui.selected_report_id = report.report_id.clone();

    let err_a = area
        .current_rna_read_alignment_display(0)
        .expect_err("unaligned row should not have a pairwise display");
    let cached = area
        .cached_rna_read_alignment_display
        .as_ref()
        .expect("alignment display error should be cached");
    assert_eq!(
        cached.cache_key,
        MainAreaDna::rna_read_alignment_display_cache_key(&report.report_id, 0)
    );
    match &cached.result {
        Err(cached_err) => assert_eq!(cached_err, &err_a),
        Ok(_) => panic!("expected cached alignment display error"),
    }

    let err_b = area
        .current_rna_read_alignment_display(0)
        .expect_err("unaligned row should still not have a pairwise display");
    assert_eq!(err_a, err_b);
}

#[test]
fn select_rna_read_report_score_bin_record_indices_matches_requested_bin() {
    let report = RnaReadInterpretationReport {
        hits: vec![
            RnaReadInterpretationHit {
                record_index: 1,
                seed_hit_fraction: 0.12,
                ..RnaReadInterpretationHit::default()
            },
            RnaReadInterpretationHit {
                record_index: 4,
                seed_hit_fraction: 0.88,
                ..RnaReadInterpretationHit::default()
            },
            RnaReadInterpretationHit {
                record_index: 7,
                seed_hit_fraction: 0.89,
                ..RnaReadInterpretationHit::default()
            },
        ],
        score_density_bins: vec![0; 40],
        ..RnaReadInterpretationReport::default()
    };
    assert_eq!(
        MainAreaDna::select_rna_read_report_score_bin_record_indices(
            &report,
            35,
            40,
            RnaReadScoreDensityVariant::AllScored,
            None,
        ),
        vec![4, 7]
    );
}

#[test]
fn select_rna_read_report_score_bin_record_indices_composite_gate_respects_passed_seed_filter() {
    let report = RnaReadInterpretationReport {
        hits: vec![
            RnaReadInterpretationHit {
                record_index: 4,
                seed_hit_fraction: 0.88,
                passed_seed_filter: false,
                ..RnaReadInterpretationHit::default()
            },
            RnaReadInterpretationHit {
                record_index: 7,
                seed_hit_fraction: 0.89,
                passed_seed_filter: true,
                ..RnaReadInterpretationHit::default()
            },
        ],
        score_density_bins: vec![0; 40],
        seed_pass_score_density_bins: vec![0; 40],
        ..RnaReadInterpretationReport::default()
    };
    assert_eq!(
        MainAreaDna::select_rna_read_report_score_bin_record_indices(
            &report,
            35,
            40,
            RnaReadScoreDensityVariant::CompositeSeedGate,
            None,
        ),
        vec![7]
    );
}

#[test]
fn select_rna_read_report_score_bin_record_indices_retained_replay_respects_override() {
    let replay_filter = RnaReadSeedFilterConfig {
        min_seed_hit_fraction: 0.80,
        min_weighted_seed_hit_fraction: 0.80,
        min_unique_matched_kmers: 10,
        min_chain_consistency_fraction: 0.50,
        max_median_transcript_gap: 4.0,
        min_confirmed_exon_transitions: 1,
        min_transition_support_fraction: 0.50,
        ..RnaReadSeedFilterConfig::default()
    };
    let report = RnaReadInterpretationReport {
        hits: vec![
            RnaReadInterpretationHit {
                record_index: 4,
                seed_hit_fraction: 0.88,
                weighted_seed_hit_fraction: 0.88,
                tested_kmers: 12,
                matched_kmers: 12,
                seed_chain_support_fraction: 1.0,
                seed_median_transcript_gap: 1.0,
                seed_transcript_gap_count: 1,
                exon_transitions_confirmed: 1,
                exon_transitions_total: 1,
                ..RnaReadInterpretationHit::default()
            },
            RnaReadInterpretationHit {
                record_index: 7,
                seed_hit_fraction: 0.89,
                weighted_seed_hit_fraction: 0.89,
                tested_kmers: 12,
                matched_kmers: 12,
                seed_chain_support_fraction: 0.05,
                seed_median_transcript_gap: 1.0,
                seed_transcript_gap_count: 1,
                exon_transitions_confirmed: 1,
                exon_transitions_total: 1,
                ..RnaReadInterpretationHit::default()
            },
        ],
        score_density_bins: vec![0; 40],
        ..RnaReadInterpretationReport::default()
    };
    assert_eq!(
        MainAreaDna::select_rna_read_report_score_bin_record_indices(
            &report,
            35,
            40,
            RnaReadScoreDensityVariant::RetainedReplayCurrentControls,
            Some(&replay_filter),
        ),
        vec![4]
    );
}

#[test]
fn rna_read_alignment_selection_summary_explains_all_vs_seed_passed_counts() {
    let report = RnaReadInterpretationReport {
        hits: vec![
            RnaReadInterpretationHit {
                record_index: 1,
                seed_hit_fraction: 0.12,
                passed_seed_filter: false,
                ..RnaReadInterpretationHit::default()
            },
            RnaReadInterpretationHit {
                record_index: 4,
                seed_hit_fraction: 0.31,
                passed_seed_filter: false,
                ..RnaReadInterpretationHit::default()
            },
            RnaReadInterpretationHit {
                record_index: 7,
                seed_hit_fraction: 0.88,
                passed_seed_filter: true,
                ..RnaReadInterpretationHit::default()
            },
        ],
        seed_filter: RnaReadSeedFilterConfig {
            min_seed_hit_fraction: 0.30,
            ..RnaReadSeedFilterConfig::default()
        },
        ..RnaReadInterpretationReport::default()
    };

    let summary_all =
        MainAreaDna::format_rna_read_alignment_selection_summary(&report, RnaReadHitSelection::All);
    assert!(summary_all.contains("aligns all retained saved-report rows (3)"));
    assert!(
        summary_all.contains("1 currently pass the composite seed gate recorded for this report")
    );
    assert!(summary_all.contains("2 are at or above raw min_hit=0.30"));
    assert!(summary_all.contains("The red histogram line marks only that raw min_hit component"));

    let summary_seed_passed = MainAreaDna::format_rna_read_alignment_selection_summary(
        &report,
        RnaReadHitSelection::SeedPassed,
    );
    assert!(
        summary_seed_passed.contains("aligns the retained saved-report rows that currently pass")
    );
    assert!(summary_seed_passed.contains("(1)"));
    assert!(summary_seed_passed.contains("passed_seed_filter=yes"));
}

#[test]
fn rna_read_support_and_preview_tables_reserve_practical_minimum_heights() {
    let ctx = egui::Context::default();
    ctx.begin_pass(egui::RawInput::default());
    egui::Area::new(egui::Id::unique("rna_read_table_height_probe")).show(&ctx, |ui| {
        let support_height = MainAreaDna::default_rna_read_support_table_height(ui);
        let preview_height = MainAreaDna::default_rna_read_preview_table_height_for_rows(ui, 12);

        assert!(
            support_height >= 170.0,
            "support tables should reserve about eight visible rows"
        );
        assert!(
            preview_height > support_height,
            "preview table should reserve at least as much space as the support tables"
        );
    });
    crate::egui_compat::discard_test_pass_output(&ctx);
}

#[test]
fn collect_rna_read_top_hit_previews_for_score_bin_uses_all_saved_report_rows() {
    let report = RnaReadInterpretationReport {
        hits: vec![
            RnaReadInterpretationHit {
                record_index: 1,
                header_id: "r1".to_string(),
                seed_hit_fraction: 0.12,
                ..RnaReadInterpretationHit::default()
            },
            RnaReadInterpretationHit {
                record_index: 4,
                header_id: "r4".to_string(),
                seed_hit_fraction: 0.88,
                ..RnaReadInterpretationHit::default()
            },
            RnaReadInterpretationHit {
                record_index: 7,
                header_id: "r7".to_string(),
                seed_hit_fraction: 0.89,
                ..RnaReadInterpretationHit::default()
            },
        ],
        score_density_bins: vec![0; 40],
        ..RnaReadInterpretationReport::default()
    };
    let rows = MainAreaDna::collect_rna_read_top_hit_previews_for_score_bin(
        &report,
        35,
        40,
        RnaReadScoreDensityVariant::AllScored,
        None,
    );
    assert_eq!(
        rows.iter().map(|row| row.record_index).collect::<Vec<_>>(),
        vec![7, 4]
    );
}

#[test]
fn rna_read_selected_export_operations_preserve_exact_record_indices() {
    let selected_record_indices = vec![2usize, 5usize, 9usize];

    let exon_paths = super::RnaReadSelectedExportKind::ExonPathsTsv.build_operation(
        "report1".to_string(),
        "/tmp/paths.tsv".to_string(),
        selected_record_indices.clone(),
        Some("filter=disagreement only | sort=score | search=tp53".to_string()),
    );
    match exon_paths {
        Operation::ExportRnaReadExonPathsTsv {
            report_id,
            path,
            selection,
            selected_record_indices,
            subset_spec,
        } => {
            assert_eq!(report_id, "report1");
            assert_eq!(path, "/tmp/paths.tsv");
            assert_eq!(selection, RnaReadHitSelection::Aligned);
            assert_eq!(selected_record_indices, vec![2, 5, 9]);
            assert_eq!(
                subset_spec.as_deref(),
                Some("filter=disagreement only | sort=score | search=tp53")
            );
        }
        other => panic!("unexpected operation: {other:?}"),
    }

    let abundance = super::RnaReadSelectedExportKind::ExonAbundanceTsv.build_operation(
        "report2".to_string(),
        "/tmp/abundance.tsv".to_string(),
        selected_record_indices,
        None,
    );
    match abundance {
        Operation::ExportRnaReadExonAbundanceTsv {
            report_id,
            path,
            selection,
            selected_record_indices,
            subset_spec,
        } => {
            assert_eq!(report_id, "report2");
            assert_eq!(path, "/tmp/abundance.tsv");
            assert_eq!(selection, RnaReadHitSelection::Aligned);
            assert_eq!(selected_record_indices, vec![2, 5, 9]);
            assert!(subset_spec.is_none());
        }
        other => panic!("unexpected operation: {other:?}"),
    }
}

#[test]
fn build_splicing_rna_read_align_operation_uses_explicit_sorted_subset() {
    let dna = DNAsequence::from_sequence("ACGT").expect("sequence");
    let mut area = MainAreaDna::new(dna, None, None);
    area.rna_reads_ui.report_id = "report1".to_string();
    area.rna_reads_ui.align_phase_selection = RnaReadHitSelection::All;
    let view = SplicingExpertView {
        seq_id: "seq1".to_string(),
        target_feature_id: 9,
        scope: SplicingScopePreset::AllOverlappingAnyStrand,
        group_label: "demo".to_string(),
        strand: "+".to_string(),
        region_start_1based: 1,
        region_end_1based: 4,
        transcript_count: 1,
        unique_exon_count: 0,
        instruction: String::new(),
        presentation_fingerprint_sha256: String::new(),
        transcripts: vec![],
        unique_exons: vec![],
        matrix_rows: vec![],
        boundaries: vec![],
        intron_signals: vec![],
        junctions: vec![],
        events: vec![],
    };

    let op = area
        .build_splicing_rna_read_align_operation(&view, Some(vec![9, 2, 9, 5]))
        .expect("build align op");

    match op {
        Operation::AlignRnaReadReport {
            report_id,
            selection,
            align_config_override,
            selected_record_indices,
        } => {
            assert_eq!(report_id, "report1");
            assert_eq!(selection, RnaReadHitSelection::All);
            assert_eq!(selected_record_indices, vec![2, 5, 9]);
            assert_eq!(
                align_config_override.expect("align config").band_width_bp,
                24
            );
        }
        other => panic!("unexpected operation: {other:?}"),
    }
}

#[test]
fn summarize_rna_read_alignment_effects_counts_each_category() {
    let report = RnaReadInterpretationReport {
        report_id: "rna_effects".to_string(),
        hits: vec![
            RnaReadInterpretationHit {
                record_index: 0,
                passed_seed_filter: true,
                best_mapping: Some(RnaReadMappingHit::default()),
                ..RnaReadInterpretationHit::default()
            },
            RnaReadInterpretationHit {
                record_index: 1,
                passed_seed_filter: true,
                best_mapping: Some(RnaReadMappingHit::default()),
                ..RnaReadInterpretationHit::default()
            },
            RnaReadInterpretationHit {
                record_index: 2,
                passed_seed_filter: true,
                best_mapping: Some(RnaReadMappingHit::default()),
                ..RnaReadInterpretationHit::default()
            },
            RnaReadInterpretationHit {
                record_index: 3,
                passed_seed_filter: true,
                best_mapping: None,
                ..RnaReadInterpretationHit::default()
            },
        ],
        ..RnaReadInterpretationReport::default()
    };
    let inspection = RnaReadAlignmentInspection {
        aligned_count: 3,
        rows: vec![
            RnaReadAlignmentInspectionRow {
                alignment_effect: RnaReadAlignmentEffect::ConfirmedAssignment,
                ..RnaReadAlignmentInspectionRow::default()
            },
            RnaReadAlignmentInspectionRow {
                alignment_effect: RnaReadAlignmentEffect::ReassignedTranscript,
                ..RnaReadAlignmentInspectionRow::default()
            },
            RnaReadAlignmentInspectionRow {
                alignment_effect: RnaReadAlignmentEffect::AlignedWithoutPhase1Assignment,
                ..RnaReadAlignmentInspectionRow::default()
            },
        ],
        ..RnaReadAlignmentInspection::default()
    };

    let summary = MainAreaDna::summarize_rna_read_alignment_effects(&report, &inspection);
    assert_eq!(summary.aligned_rows, 3);
    assert_eq!(summary.confirmed_assignments, 1);
    assert_eq!(summary.reassigned_transcripts, 1);
    assert_eq!(summary.aligned_without_phase1_assignment, 1);
    assert_eq!(summary.seed_passed_but_unaligned, 1);
}

#[test]
fn collect_visible_rna_read_alignment_effect_rows_filters_sorts_and_searches() {
    let inspection = RnaReadAlignmentInspection {
        rows: vec![
            RnaReadAlignmentInspectionRow {
                record_index: 0,
                rank: 3,
                header_id: "read_confirmed".to_string(),
                phase1_primary_transcript_id: "TXA".to_string(),
                transcript_id: "TXA".to_string(),
                transcript_label: "TXA".to_string(),
                identity_fraction: 0.81,
                query_coverage_fraction: 0.91,
                score: 120,
                alignment_effect: RnaReadAlignmentEffect::ConfirmedAssignment,
                ..RnaReadAlignmentInspectionRow::default()
            },
            RnaReadAlignmentInspectionRow {
                record_index: 1,
                rank: 1,
                header_id: "read_reassigned".to_string(),
                phase1_primary_transcript_id: "TX_seed".to_string(),
                transcript_id: "TXB".to_string(),
                transcript_label: "TP53-201".to_string(),
                identity_fraction: 0.95,
                query_coverage_fraction: 0.62,
                score: 310,
                alignment_effect: RnaReadAlignmentEffect::ReassignedTranscript,
                ..RnaReadAlignmentInspectionRow::default()
            },
            RnaReadAlignmentInspectionRow {
                record_index: 2,
                rank: 2,
                header_id: "orphan_aligned".to_string(),
                transcript_id: "TXC".to_string(),
                transcript_label: "GFOD3P".to_string(),
                identity_fraction: 0.89,
                query_coverage_fraction: 0.99,
                score: 205,
                alignment_effect: RnaReadAlignmentEffect::AlignedWithoutPhase1Assignment,
                ..RnaReadAlignmentInspectionRow::default()
            },
        ],
        ..RnaReadAlignmentInspection::default()
    };
    let selected = BTreeSet::from([2usize]);

    let by_score = MainAreaDna::collect_visible_rna_read_alignment_effect_rows(
        &inspection,
        super::RnaReadAlignmentEffectFilter::AllAligned,
        "",
        &selected,
        super::RnaReadAlignmentEffectSortKey::Score,
    );
    assert_eq!(
        by_score
            .iter()
            .map(|row| row.record_index)
            .collect::<Vec<_>>(),
        vec![1, 2, 0]
    );

    let confirmed_only = MainAreaDna::collect_visible_rna_read_alignment_effect_rows(
        &inspection,
        super::RnaReadAlignmentEffectFilter::ConfirmedOnly,
        "",
        &selected,
        super::RnaReadAlignmentEffectSortKey::Rank,
    );
    assert_eq!(
        confirmed_only
            .iter()
            .map(|row| row.record_index)
            .collect::<Vec<_>>(),
        vec![0]
    );

    let disagreements = MainAreaDna::collect_visible_rna_read_alignment_effect_rows(
        &inspection,
        super::RnaReadAlignmentEffectFilter::DisagreementOnly,
        "",
        &selected,
        super::RnaReadAlignmentEffectSortKey::Score,
    );
    assert_eq!(
        disagreements
            .iter()
            .map(|row| row.record_index)
            .collect::<Vec<_>>(),
        vec![1, 2]
    );

    let selected_only = MainAreaDna::collect_visible_rna_read_alignment_effect_rows(
        &inspection,
        super::RnaReadAlignmentEffectFilter::SelectedOnly,
        "",
        &selected,
        super::RnaReadAlignmentEffectSortKey::Rank,
    );
    assert_eq!(
        selected_only
            .iter()
            .map(|row| row.record_index)
            .collect::<Vec<_>>(),
        vec![2]
    );

    let transcript_search = MainAreaDna::collect_visible_rna_read_alignment_effect_rows(
        &inspection,
        super::RnaReadAlignmentEffectFilter::AllAligned,
        "tp53",
        &selected,
        super::RnaReadAlignmentEffectSortKey::Rank,
    );
    assert_eq!(
        transcript_search
            .iter()
            .map(|row| row.record_index)
            .collect::<Vec<_>>(),
        vec![1]
    );
}

#[test]
fn collect_rna_read_alignment_effect_record_indices_preserves_display_order() {
    let inspection = RnaReadAlignmentInspection {
        rows: vec![
            RnaReadAlignmentInspectionRow {
                record_index: 7,
                ..RnaReadAlignmentInspectionRow::default()
            },
            RnaReadAlignmentInspectionRow {
                record_index: 2,
                ..RnaReadAlignmentInspectionRow::default()
            },
            RnaReadAlignmentInspectionRow {
                record_index: 11,
                ..RnaReadAlignmentInspectionRow::default()
            },
        ],
        ..RnaReadAlignmentInspection::default()
    };
    let rows = inspection.rows.iter().collect::<Vec<_>>();
    assert_eq!(
        MainAreaDna::collect_rna_read_alignment_effect_record_indices(&rows),
        vec![7, 2, 11]
    );
}

#[test]
fn rna_read_record_indices_all_selected_requires_full_non_empty_coverage() {
    let dna = DNAsequence::from_sequence("ACGT").expect("sequence");
    let mut area = MainAreaDna::new(dna, None, None);
    area.rna_seed_selected_record_indices = [2usize, 7usize].into_iter().collect();

    assert!(area.rna_read_record_indices_all_selected([2, 7]));
    assert!(!area.rna_read_record_indices_all_selected([2, 7, 11]));
    assert!(!area.rna_read_record_indices_all_selected(std::iter::empty()));
}

#[test]
fn set_rna_read_record_indices_selected_only_changes_requested_rows() {
    let dna = DNAsequence::from_sequence("ACGT").expect("sequence");
    let mut area = MainAreaDna::new(dna, None, None);
    area.rna_seed_selected_record_indices = [2usize, 11usize].into_iter().collect();

    let affected = area.set_rna_read_record_indices_selected([7, 13], true);
    assert_eq!(affected, 2);
    assert_eq!(
        area.selected_rna_record_indices(),
        vec![2, 7, 11, 13],
        "selecting listed rows should preserve hidden selections",
    );

    let affected = area.set_rna_read_record_indices_selected([7, 13], false);
    assert_eq!(affected, 2);
    assert_eq!(
        area.selected_rna_record_indices(),
        vec![2, 11],
        "clearing listed rows should leave hidden selections intact",
    );
}

#[test]
fn rna_read_alignment_effect_subset_spec_is_formal_and_stable() {
    assert_eq!(
        MainAreaDna::rna_read_alignment_effect_subset_spec(
            super::RnaReadAlignmentEffectFilter::DisagreementOnly,
            "tp53",
            super::RnaReadAlignmentEffectSortKey::Score,
            RnaReadScoreDensityVariant::AllScored,
            Some(39),
            40,
        ),
        "filter=disagreement only | histogram=all scored | score_bin=39/40 [0.975,1.000) | sort=score | search=tp53"
    );
    assert_eq!(
        MainAreaDna::rna_read_alignment_effect_subset_spec(
            super::RnaReadAlignmentEffectFilter::AllAligned,
            "   ",
            super::RnaReadAlignmentEffectSortKey::Rank,
            RnaReadScoreDensityVariant::CompositeSeedGate,
            None,
            40,
        ),
        "filter=all aligned | histogram=composite gate | score_bin=<none> | sort=rank | search=<none>"
    );
}

#[test]
fn rna_read_alignment_effect_subset_struct_maps_to_engine_contract() {
    let selected = BTreeSet::from([9usize, 2usize, 2usize]);
    let subset = MainAreaDna::rna_read_alignment_effect_subset_struct(
        super::RnaReadAlignmentEffectFilter::SelectedOnly,
        " tp53 ",
        super::RnaReadAlignmentEffectSortKey::Score,
        &selected,
        RnaReadScoreDensityVariant::CompositeSeedGate,
        None,
        Some(7),
        40,
    );
    assert_eq!(
        subset.effect_filter,
        crate::engine::RnaReadAlignmentInspectionEffectFilter::SelectedOnly
    );
    assert_eq!(
        subset.sort_key,
        crate::engine::RnaReadAlignmentInspectionSortKey::Score
    );
    assert_eq!(subset.search, "tp53");
    assert_eq!(subset.selected_record_indices, vec![2, 9]);
    assert_eq!(
        subset.score_density_variant,
        crate::engine::RnaReadScoreDensityVariant::CompositeSeedGate
    );
    assert!(subset.score_density_seed_filter_override.is_none());
    assert_eq!(subset.score_bin_index, Some(7));
    assert_eq!(subset.score_bin_count, 40);
}

#[test]
fn collect_rna_read_mapped_support_contributors_tracks_record_indices() {
    let inspection = RnaReadAlignmentInspection {
        rows: vec![
            RnaReadAlignmentInspectionRow {
                record_index: 0,
                transcript_id: "TXA".to_string(),
                mapped_exon_support: vec![crate::engine::RnaReadMappedSupportExonAttribution {
                    start_1based: 10,
                    end_1based: 20,
                }],
                mapped_junction_support: vec![
                    crate::engine::RnaReadMappedSupportJunctionAttribution {
                        donor_1based: 20,
                        acceptor_1based: 30,
                    },
                ],
                ..RnaReadAlignmentInspectionRow::default()
            },
            RnaReadAlignmentInspectionRow {
                record_index: 2,
                transcript_id: "TXA".to_string(),
                mapped_exon_support: vec![crate::engine::RnaReadMappedSupportExonAttribution {
                    start_1based: 10,
                    end_1based: 20,
                }],
                mapped_junction_support: vec![
                    crate::engine::RnaReadMappedSupportJunctionAttribution {
                        donor_1based: 20,
                        acceptor_1based: 30,
                    },
                ],
                ..RnaReadAlignmentInspectionRow::default()
            },
        ],
        ..RnaReadAlignmentInspection::default()
    };

    let exon = MainAreaDna::collect_rna_read_mapped_exon_contributors(&inspection);
    let junction = MainAreaDna::collect_rna_read_mapped_junction_contributors(&inspection);
    let isoform = MainAreaDna::collect_rna_read_mapped_isoform_contributors(&inspection);

    assert_eq!(exon.get(&(10, 20)).cloned().unwrap_or_default(), vec![0, 2]);
    assert_eq!(
        junction.get(&(20, 30)).cloned().unwrap_or_default(),
        vec![0, 2]
    );
    assert_eq!(isoform.get("TXA").cloned().unwrap_or_default(), vec![0, 2]);

    let dna = DNAsequence::from_sequence("ACGT").expect("sequence");
    let mut area = MainAreaDna::new(dna, None, None);
    area.focus_rna_read_alignment_effect_record_indices(
        isoform.get("TXA").cloned().unwrap_or_default(),
        "mapped isoform TXA",
    );
    assert_eq!(area.selected_rna_record_indices(), vec![0, 2]);
    assert_eq!(
        area.rna_read_alignment_effect_filter,
        super::RnaReadAlignmentEffectFilter::SelectedOnly
    );
    assert_eq!(
        area.rna_read_mapped_cdna_subview,
        super::RnaReadMappedCdnaSubview::ReadEffects
    );
}

#[test]
fn rna_read_isoform_triage_labels_and_colors_are_categorical() {
    assert_eq!(
        MainAreaDna::rna_read_isoform_triage_bin_label(Some(
            RnaReadIsoformTriageBin::KnownIsoformConfirmed
        )),
        "confirmed"
    );
    assert_eq!(
        MainAreaDna::rna_read_isoform_triage_bin_label(Some(
            RnaReadIsoformTriageBin::KnownIsoformAmbiguous
        )),
        "ambiguous"
    );
    assert_eq!(
        MainAreaDna::rna_read_isoform_triage_bin_label(None),
        "no triage"
    );
    assert_ne!(
        MainAreaDna::rna_read_isoform_triage_bin_color(Some(
            RnaReadIsoformTriageBin::KnownIsoformConfirmed
        )),
        MainAreaDna::rna_read_isoform_triage_bin_color(Some(
            RnaReadIsoformTriageBin::KnownIsoformAmbiguous
        ))
    );
}

#[test]
fn rna_read_isoform_triage_segment_fractions_follow_priority_order() {
    let counts = BTreeMap::from([
        (
            RnaReadIsoformTriageBin::KnownIsoformAmbiguous
                .as_str()
                .to_string(),
            2usize,
        ),
        (
            RnaReadIsoformTriageBin::KnownIsoformConfirmed
                .as_str()
                .to_string(),
            1usize,
        ),
        (
            RnaReadIsoformTriageBin::OffTargetOrBadSeed
                .as_str()
                .to_string(),
            1usize,
        ),
    ]);
    let segments = MainAreaDna::rna_read_isoform_triage_segment_fractions(&counts, 4);
    assert_eq!(
        segments
            .iter()
            .map(|(bin, count, _fraction)| (*bin, *count))
            .collect::<Vec<_>>(),
        vec![
            (RnaReadIsoformTriageBin::KnownIsoformConfirmed, 1),
            (RnaReadIsoformTriageBin::KnownIsoformAmbiguous, 2),
            (RnaReadIsoformTriageBin::OffTargetOrBadSeed, 1),
        ]
    );
    assert!((segments[1].2 - 0.5).abs() < 0.001);
}

#[test]
fn splicing_isoform_read_support_empty_text_distinguishes_missing_inputs() {
    assert_eq!(
        MainAreaDna::splicing_isoform_read_support_empty_text(false, false),
        "Select a saved RNA-read report to inspect isoform-level read support."
    );
    assert_eq!(
        MainAreaDna::splicing_isoform_read_support_empty_text(true, false),
        "No mapped isoform support rows are available yet; run or rerun phase-2 alignment in RNA-read Mapping."
    );
    assert_eq!(
        MainAreaDna::splicing_isoform_read_support_empty_text(true, true),
        ""
    );
}

#[test]
fn thresholded_cdna_exon_support_rows_follow_seed_passed_isoform_assignments() {
    let view = SplicingExpertView {
        seq_id: "seq1".to_string(),
        target_feature_id: 0,
        scope: SplicingScopePreset::AllOverlappingAnyStrand,
        group_label: "GENE1".to_string(),
        strand: "+".to_string(),
        region_start_1based: 1,
        region_end_1based: 60,
        transcript_count: 2,
        unique_exon_count: 3,
        instruction: String::new(),
        presentation_fingerprint_sha256: String::new(),
        transcripts: vec![
            SplicingTranscriptLane {
                transcript_feature_id: 11,
                transcript_id: "TX1".to_string(),
                label: "TX1".to_string(),
                strand: "+".to_string(),
                exons: vec![
                    SplicingRange {
                        start_1based: 1,
                        end_1based: 10,
                    },
                    SplicingRange {
                        start_1based: 21,
                        end_1based: 30,
                    },
                ],
                exon_cds_phases: vec![],
                introns: vec![],
                has_target_feature: true,
            },
            SplicingTranscriptLane {
                transcript_feature_id: 12,
                transcript_id: "TX2".to_string(),
                label: "TX2".to_string(),
                strand: "+".to_string(),
                exons: vec![
                    SplicingRange {
                        start_1based: 1,
                        end_1based: 10,
                    },
                    SplicingRange {
                        start_1based: 41,
                        end_1based: 50,
                    },
                ],
                exon_cds_phases: vec![],
                introns: vec![],
                has_target_feature: false,
            },
        ],
        unique_exons: vec![
            SplicingExonSummary {
                start_1based: 1,
                end_1based: 10,
                support_transcript_count: 2,
                constitutive: true,
            },
            SplicingExonSummary {
                start_1based: 21,
                end_1based: 30,
                support_transcript_count: 1,
                constitutive: false,
            },
            SplicingExonSummary {
                start_1based: 41,
                end_1based: 50,
                support_transcript_count: 1,
                constitutive: false,
            },
        ],
        matrix_rows: vec![],
        boundaries: vec![],
        intron_signals: vec![],
        junctions: vec![SplicingJunctionArc {
            donor_1based: 10,
            acceptor_1based: 21,
            support_transcript_count: 1,
            transcript_feature_ids: vec![11],
        }],
        events: vec![],
    };
    let progress = RnaReadInterpretProgress {
        seq_id: "seq1".to_string(),
        reads_processed: 5,
        reads_total: 5,
        read_bases_processed: 0,
        mean_read_length_bp: 0.0,
        median_read_length_bp: 0,
        p95_read_length_bp: 0,
        input_bytes_processed: 0,
        input_bytes_total: 0,
        seed_passed: 5,
        aligned: 0,
        tested_kmers: 0,
        matched_kmers: 0,
        seed_compute_ms: 0.0,
        align_compute_ms: 0.0,
        io_read_ms: 0.0,
        fasta_parse_ms: 0.0,
        normalize_compute_ms: 0.0,
        inference_compute_ms: 0.0,
        progress_emit_ms: 0.0,
        update_every_reads: 1000,
        done: true,
        bins: vec![],
        score_density_bins: vec![],
        seed_pass_score_density_bins: vec![],
        top_hits_preview: vec![],
        transition_support_rows: vec![],
        isoform_support_rows: vec![
            RnaReadIsoformSupportRow {
                transcript_feature_id: 11,
                transcript_id: "TX1".to_string(),
                transcript_label: "TX1".to_string(),
                strand: "+".to_string(),
                exon_count: 2,
                expected_transition_count: 1,
                reads_assigned: 3,
                reads_seed_passed: 3,
                ..Default::default()
            },
            RnaReadIsoformSupportRow {
                transcript_feature_id: 12,
                transcript_id: "TX2".to_string(),
                transcript_label: "TX2".to_string(),
                strand: "+".to_string(),
                exon_count: 2,
                expected_transition_count: 1,
                reads_assigned: 2,
                reads_seed_passed: 2,
                ..Default::default()
            },
        ],
        mapped_exon_support_frequencies: vec![],
        mapped_junction_support_frequencies: vec![],
        mapped_isoform_support_rows: vec![],
        reads_with_transition_support: 0,
        transition_confirmations: 0,
        junction_crossing_seed_bits_indexed: 0,
        origin_class_counts: std::collections::BTreeMap::new(),
    };

    let rows = MainAreaDna::collect_thresholded_cdna_exon_support_rows(
        &view,
        &progress.isoform_support_rows,
        progress.seed_passed,
    );
    assert_eq!(rows.len(), 3);
    assert_eq!(rows[0].support_read_count, 5);
    assert_eq!(rows[1].support_read_count, 3);
    assert_eq!(rows[2].support_read_count, 2);
    assert!((rows[0].support_fraction - 1.0).abs() < f64::EPSILON);
    assert!((rows[1].support_fraction - 0.6).abs() < 1e-9);
    assert!((rows[2].support_fraction - 0.4).abs() < 1e-9);
}

#[test]
fn select_rna_read_report_max_score_record_indices_returns_all_ties() {
    let report = RnaReadInterpretationReport {
        report_id: "rna_reads_top".to_string(),
        hits: vec![
            RnaReadInterpretationHit {
                record_index: 0,
                seed_hit_fraction: 0.95,
                ..RnaReadInterpretationHit::default()
            },
            RnaReadInterpretationHit {
                record_index: 3,
                seed_hit_fraction: 1.0,
                ..RnaReadInterpretationHit::default()
            },
            RnaReadInterpretationHit {
                record_index: 8,
                seed_hit_fraction: 1.0,
                ..RnaReadInterpretationHit::default()
            },
        ],
        ..RnaReadInterpretationReport::default()
    };
    let indices = MainAreaDna::select_rna_read_report_max_score_record_indices(&report);
    assert_eq!(indices, vec![3, 8]);
}

#[test]
fn select_rna_read_report_rightmost_score_bin_record_indices_uses_saved_report_hits() {
    let report = RnaReadInterpretationReport {
        report_id: "rna_reads_bins".to_string(),
        score_density_bins: vec![0; 40],
        hits: vec![
            RnaReadInterpretationHit {
                record_index: 1,
                seed_hit_fraction: 0.32,
                ..RnaReadInterpretationHit::default()
            },
            RnaReadInterpretationHit {
                record_index: 5,
                seed_hit_fraction: 0.98,
                ..RnaReadInterpretationHit::default()
            },
            RnaReadInterpretationHit {
                record_index: 7,
                seed_hit_fraction: 0.99,
                ..RnaReadInterpretationHit::default()
            },
        ],
        ..RnaReadInterpretationReport::default()
    };
    let indices = MainAreaDna::select_rna_read_report_rightmost_score_bin_record_indices(
        &report,
        RnaReadScoreDensityVariant::AllScored,
        None,
    );
    assert_eq!(indices, vec![5, 7]);
}

#[test]
fn primer_backend_controls_default_when_missing_in_serialized_engine_ops_state() {
    let dna = DNAsequence::from_sequence("ACGT").unwrap();
    let area = MainAreaDna::new(dna, None, None);
    let mut value = serde_json::to_value(area.current_engine_ops_state()).unwrap();
    value.as_object_mut().unwrap().remove("primer_backend");
    value.as_object_mut().unwrap().remove("primer3_executable");
    let decoded: super::EngineOpsUiState = serde_json::from_value(value).unwrap();
    assert_eq!(decoded.primer_backend, PrimerDesignBackend::Auto);
    assert_eq!(decoded.primer3_executable, "primer3_core");
}

#[test]
fn apply_engine_ops_state_migrates_legacy_off_grouping_to_auto() {
    let dna = DNAsequence::from_sequence("ACGT").unwrap();
    let mut area = MainAreaDna::new(dna, None, None);
    let mut value = serde_json::to_value(area.current_engine_ops_state()).unwrap();
    value.as_object_mut().unwrap().insert(
        "feature_tree_grouping_mode".to_string(),
        serde_json::json!("off"),
    );
    value.as_object_mut().unwrap().insert(
        "feature_tree_second_level_grouping".to_string(),
        serde_json::json!(false),
    );
    value
        .as_object_mut()
        .unwrap()
        .remove("feature_tree_grouping_mode_explicit");
    let decoded: super::EngineOpsUiState = serde_json::from_value(value).unwrap();
    area.apply_engine_ops_state(decoded);
    assert_eq!(
        area.feature_tree_grouping_mode,
        super::FeatureTreeGroupingMode::Auto
    );
}

#[test]
fn apply_engine_ops_state_preserves_explicit_off_grouping() {
    let dna = DNAsequence::from_sequence("ACGT").unwrap();
    let mut area = MainAreaDna::new(dna, None, None);
    let mut value = serde_json::to_value(area.current_engine_ops_state()).unwrap();
    value.as_object_mut().unwrap().insert(
        "feature_tree_grouping_mode".to_string(),
        serde_json::json!("off"),
    );
    value.as_object_mut().unwrap().insert(
        "feature_tree_grouping_mode_explicit".to_string(),
        serde_json::json!(true),
    );
    let decoded: super::EngineOpsUiState = serde_json::from_value(value).unwrap();
    area.apply_engine_ops_state(decoded);
    assert_eq!(
        area.feature_tree_grouping_mode,
        super::FeatureTreeGroupingMode::Off
    );
}

#[test]
fn new_area_syncs_primer_backend_controls_from_engine_parameters() {
    let mut state = ProjectState::default();
    state.sequences.insert(
        "tpl".to_string(),
        DNAsequence::from_sequence("ACGTACGT").unwrap(),
    );
    let mut engine = GentleEngine::from_state(state);
    engine.state_mut().parameters.primer_design_backend = PrimerDesignBackend::Primer3;
    engine.state_mut().parameters.primer3_executable = "/tmp/fake_primer3_core".to_string();
    let engine = Arc::new(RwLock::new(engine));

    let area = MainAreaDna::new(
        DNAsequence::from_sequence("ACGTACGT").unwrap(),
        Some("tpl".to_string()),
        Some(engine),
    );
    assert_eq!(area.primer_backend, PrimerDesignBackend::Primer3);
    assert_eq!(area.primer3_executable, "/tmp/fake_primer3_core");
}

#[test]
fn primer_backend_help_summary_explains_auto_fallback_and_primer3_requirement() {
    let dna = DNAsequence::from_sequence("ACGT").unwrap();
    let mut area = MainAreaDna::new(dna, None, None);

    area.primer_backend = PrimerDesignBackend::Auto;
    assert!(area.primer_backend_help_summary().contains("falls back"));

    area.primer_backend = PrimerDesignBackend::Internal;
    assert!(
        area.primer_backend_help_summary()
            .contains("does not require Primer3")
    );

    area.primer_backend = PrimerDesignBackend::Primer3;
    assert!(
        area.primer_backend_help_summary()
            .contains("design requests fail")
    );
}

#[test]
fn primer3_preflight_gui_settings_match_shell_and_survive_project_reload() {
    let missing = crate::test_support::MissingToolFixture::new(
        "GENTLE_TEST_PRIMER3_PREFLIGHT",
        "primer3 missing",
    );
    let engine = Arc::new(RwLock::new(GentleEngine::from_state(
        ProjectState::default(),
    )));
    let mut area = MainAreaDna::new(
        DNAsequence::from_sequence("ACGT").unwrap(),
        None,
        Some(engine.clone()),
    );
    area.primer_backend = PrimerDesignBackend::Primer3;
    area.primer3_executable = missing.executable().into();
    area.apply_primer_backend_settings();
    assert!(area.op_error_popup.is_none());
    let mut shell = GentleEngine::from_state(ProjectState::default());
    for (name, value) in [
        ("primer_design_backend", serde_json::json!("primer3")),
        (
            "primer3_executable",
            serde_json::json!(missing.executable()),
        ),
    ] {
        let line = format!(
            "set-param {name} {}",
            crate::engine_shell::quote_shell_arg(&value.to_string())
        );
        crate::engine_shell::execute_shell_command(
            &mut shell,
            &crate::engine_shell::parse_shell_line(&line).unwrap(),
        )
        .unwrap();
    }
    assert_eq!(
        serde_json::to_value(&engine.read().unwrap().state().parameters).unwrap(),
        serde_json::to_value(&shell.state().parameters).unwrap()
    );
    let directory = tempfile::tempdir().unwrap();
    let path = directory.path().join("primer project.json");
    engine
        .read()
        .unwrap()
        .state()
        .save_to_path(path.to_str().unwrap())
        .unwrap();
    let reloaded = ProjectState::load_from_path(path.to_str().unwrap()).unwrap();
    assert_eq!(reloaded.parameters.primer3_executable, missing.executable());
    assert_eq!(
        reloaded.parameters.primer_design_backend,
        PrimerDesignBackend::Primer3
    );
    let before = serde_json::to_value(engine.read().unwrap().state()).unwrap();
    area.run_primer3_preflight_probe();
    assert!(
        area.primer3_preflight_status
            .contains("reachable=false version_probe_ok=false")
    );
    assert!(area.primer3_preflight_status.contains(missing.executable()));
    assert_eq!(
        serde_json::to_value(engine.read().unwrap().state()).unwrap(),
        before
    );
}

#[test]
fn primer_design_progress_summary_mentions_pair_evaluation_counts() {
    let summary = MainAreaDna::primer_design_progress_summary(&PrimerDesignProgress {
        seq_id: "tpl".to_string(),
        design_kind: "primer_pairs".to_string(),
        backend_requested: "internal".to_string(),
        backend_used: "internal".to_string(),
        stage: "pair_search".to_string(),
        detail: "Evaluated 42 pair candidate combination(s)".to_string(),
        roi_start_0based: 40,
        roi_end_0based_exclusive: 80,
        forward_candidate_count: Some(8),
        reverse_candidate_count: Some(7),
        probe_candidate_count: None,
        pair_candidate_combinations: Some(56),
        pair_evaluated: Some(42),
        pair_evaluation_limit: Some(100),
        pair_evaluation_limited: Some(false),
        accepted_pair_count: Some(3),
        assay_candidate_combinations: None,
        assays_evaluated: None,
        accepted_assay_count: None,
        primer3_progress: None,
        max_output: 10,
        done: false,
    });

    assert!(summary.contains("checked 42/100 pair combinations"));
    assert!(summary.contains("accepted 3 candidate pairs"));
}

#[test]
fn primer_design_progress_summary_mentions_qpcr_probe_evaluation_counts() {
    let summary = MainAreaDna::primer_design_progress_summary(&PrimerDesignProgress {
        seq_id: "tpl".to_string(),
        design_kind: "qpcr_assays".to_string(),
        backend_requested: "internal".to_string(),
        backend_used: "internal".to_string(),
        stage: "assay_search".to_string(),
        detail: "Evaluated 12 assay combination(s)".to_string(),
        roi_start_0based: 40,
        roi_end_0based_exclusive: 120,
        forward_candidate_count: Some(6),
        reverse_candidate_count: Some(4),
        probe_candidate_count: Some(4),
        pair_candidate_combinations: Some(24),
        pair_evaluated: Some(6),
        pair_evaluation_limit: Some(40),
        pair_evaluation_limited: Some(false),
        accepted_pair_count: Some(6),
        assay_candidate_combinations: Some(24),
        assays_evaluated: Some(12),
        accepted_assay_count: Some(2),
        primer3_progress: None,
        max_output: 5,
        done: false,
    });

    assert!(summary.contains("screened 12/24 probe placements"));
    assert!(summary.contains("accepted 2 assays"));
}

#[test]
fn primer_design_progress_summary_reports_primer3_bounded_work() {
    let summary = MainAreaDna::primer_design_progress_summary(&PrimerDesignProgress {
        seq_id: "tpl".to_string(),
        design_kind: "primer_pairs".to_string(),
        backend_requested: "primer3".to_string(),
        backend_used: "primer3".to_string(),
        stage: "primer3_search".to_string(),
        detail: "Primer3 bounded search".to_string(),
        roi_start_0based: 40,
        roi_end_0based_exclusive: 80,
        forward_candidate_count: None,
        reverse_candidate_count: None,
        probe_candidate_count: None,
        pair_candidate_combinations: None,
        pair_evaluated: None,
        pair_evaluation_limit: None,
        pair_evaluation_limited: None,
        accepted_pair_count: None,
        assay_candidate_combinations: None,
        assays_evaluated: None,
        accepted_assay_count: None,
        primer3_progress: Some(Primer3Progress {
            record: 1,
            completed: 25,
            bound: 100,
            bounded_record_ordinal: Some(2),
            bounded_record_count: Some(7),
            projected_total_ms: Some(600_000),
            runtime_assessment: Some("suspicious_runtime_projection".to_string()),
            ..Primer3Progress::default()
        }),
        max_output: 10,
        done: false,
    });

    assert!(summary.contains("Primer3 record 1 bounded work 25/100 (25.0%)"));
    assert!(summary.contains("bounded record 2/7"));
    assert!(summary.contains("uncertain projection 10.0 min"));
    assert!(summary.contains("suspicious_runtime_projection"));
}

#[test]
fn bounded_center_window_keeps_requested_span_near_edges() {
    let window = MainAreaDna::bounded_center_window(80_000, 120, 500).expect("window");
    assert_eq!(window, (0, 1001));
    let window = MainAreaDna::bounded_center_window(80_000, 79_900, 500).expect("window");
    assert_eq!(window, (78_999, 80_000));
}

#[test]
fn bounded_center_window_returns_none_for_empty_sequence() {
    assert!(MainAreaDna::bounded_center_window(0, 0, 500).is_none());
}

#[test]
fn dotplot_crosshair_selection_bounds_spans_inclusive_interval() {
    assert_eq!(
        MainAreaDna::dotplot_crosshair_selection_bounds(12, 20, 100),
        Some((12, 21))
    );
    assert_eq!(
        MainAreaDna::dotplot_crosshair_selection_bounds(20, 12, 100),
        Some((12, 21))
    );
    assert_eq!(
        MainAreaDna::dotplot_crosshair_selection_bounds(99, 99, 100),
        Some((99, 100))
    );
}

#[test]
fn dotplot_crosshair_selection_bounds_handles_empty_sequence() {
    assert_eq!(
        MainAreaDna::dotplot_crosshair_selection_bounds(0, 0, 0),
        None
    );
}

#[test]
fn dotplot_crosshair_selection_bounds_for_pair_mode_uses_query_axis() {
    assert_eq!(
        MainAreaDna::dotplot_crosshair_selection_bounds_for_mode(
            DotplotMode::PairForward,
            12,
            80,
            100,
        ),
        Some((12, 13))
    );
    assert_eq!(
        MainAreaDna::dotplot_crosshair_selection_bounds_for_mode(
            DotplotMode::PairReverseComplement,
            99,
            1,
            100,
        ),
        Some((99, 100))
    );
}

#[test]
fn dotplot_reference_hit_envelope_applies_padding_and_clamp() {
    let mut view = DotplotView::default();
    view.reference_span_start_0based = 1_000;
    view.reference_span_end_0based = 2_000;
    view.points = vec![
        crate::engine::DotplotMatchPoint {
            x_0based: 20,
            y_0based: 1_120,
            mismatches: 0,
        },
        crate::engine::DotplotMatchPoint {
            x_0based: 40,
            y_0based: 1_360,
            mismatches: 1,
        },
    ];
    assert_eq!(
        MainAreaDna::dotplot_reference_hit_envelope(&view, 50),
        Some((1_070, 1_411))
    );
}

#[test]
fn dotplot_reference_hit_envelope_uses_all_overlay_series_points() {
    let mut view = DotplotView::default();
    view.reference_span_start_0based = 1_000;
    view.reference_span_end_0based = 2_000;
    view.series_count = 2;
    view.query_series = vec![
        crate::engine::DotplotQuerySeries {
            series_id: "overlay.series1".to_string(),
            seq_id: "iso_a".to_string(),
            label: "Isoform A".to_string(),
            transcript_feature_id: None,
            query_anchor_0based: None,
            query_anchor_label: None,
            color_rgb: [29, 78, 216],
            mode: DotplotMode::PairForward,
            span_start_0based: 0,
            span_end_0based: 200,
            point_count: 1,
            points: vec![crate::engine::DotplotMatchPoint {
                x_0based: 20,
                y_0based: 1_120,
                mismatches: 0,
            }],
            boxplot_bin_count: 0,
            boxplot_bins: vec![],
        },
        crate::engine::DotplotQuerySeries {
            series_id: "overlay.series2".to_string(),
            seq_id: "iso_b".to_string(),
            label: "Isoform B".to_string(),
            transcript_feature_id: None,
            query_anchor_0based: None,
            query_anchor_label: None,
            color_rgb: [220, 38, 38],
            mode: DotplotMode::PairForward,
            span_start_0based: 0,
            span_end_0based: 200,
            point_count: 1,
            points: vec![crate::engine::DotplotMatchPoint {
                x_0based: 40,
                y_0based: 1_360,
                mismatches: 0,
            }],
            boxplot_bin_count: 0,
            boxplot_bins: vec![],
        },
    ];
    assert_eq!(
        MainAreaDna::dotplot_reference_hit_envelope(&view, 50),
        Some((1_070, 1_411))
    );
}

#[test]
fn dotplot_reference_hit_envelope_returns_none_without_points() {
    let mut view = DotplotView::default();
    view.reference_span_start_0based = 1_000;
    view.reference_span_end_0based = 2_000;
    assert_eq!(
        MainAreaDna::dotplot_reference_hit_envelope(&view, 100),
        None
    );
}

#[test]
fn auto_fit_reference_span_for_view_if_requested_returns_fit_span() {
    let mut view = DotplotView::default();
    view.mode = DotplotMode::PairForward;
    view.reference_span_start_0based = 1_000;
    view.reference_span_end_0based = 2_000;
    view.points = vec![
        crate::engine::DotplotMatchPoint {
            x_0based: 20,
            y_0based: 1_120,
            mismatches: 0,
        },
        crate::engine::DotplotMatchPoint {
            x_0based: 40,
            y_0based: 1_360,
            mismatches: 0,
        },
    ];
    assert_eq!(
        MainAreaDna::auto_fit_reference_span_for_view_if_requested(true, &view, 50),
        Some((1_070, 1_411))
    );
}

#[test]
fn auto_fit_reference_span_for_view_if_requested_skips_without_request() {
    let mut view = DotplotView::default();
    view.mode = DotplotMode::PairForward;
    view.reference_span_start_0based = 1_000;
    view.reference_span_end_0based = 2_000;
    view.points = vec![crate::engine::DotplotMatchPoint {
        x_0based: 20,
        y_0based: 1_120,
        mismatches: 0,
    }];
    assert_eq!(
        MainAreaDna::auto_fit_reference_span_for_view_if_requested(false, &view, 50),
        None
    );
}

#[test]
fn large_splicing_matrix_defaults_to_collapsed_section() {
    assert!(!MainAreaDna::splicing_matrix_should_default_collapsed(
        20, 200
    ));
    assert!(MainAreaDna::splicing_matrix_should_default_collapsed(
        100, 200
    ));
}

#[test]
fn large_splicing_transition_matrix_defaults_to_collapsed_section() {
    assert!(!MainAreaDna::splicing_transition_should_default_collapsed(
        80
    ));
    assert!(MainAreaDna::splicing_transition_should_default_collapsed(
        81
    ));
}

fn splicing_expert_presentation_test_view() -> SplicingExpertView {
    SplicingExpertView {
        seq_id: "seq1".to_string(),
        target_feature_id: 7,
        scope: SplicingScopePreset::AllOverlappingAnyStrand,
        group_label: "TEST".to_string(),
        strand: "+".to_string(),
        region_start_1based: 1,
        region_end_1based: 40,
        transcript_count: 2,
        unique_exon_count: 2,
        instruction: "test".to_string(),
        presentation_fingerprint_sha256: String::new(),
        transcripts: vec![
            SplicingTranscriptLane {
                transcript_feature_id: 11,
                transcript_id: "tx1".to_string(),
                label: "tx1".to_string(),
                strand: "+".to_string(),
                exons: vec![
                    SplicingRange {
                        start_1based: 1,
                        end_1based: 10,
                    },
                    SplicingRange {
                        start_1based: 21,
                        end_1based: 30,
                    },
                ],
                exon_cds_phases: vec![],
                introns: vec![SplicingRange {
                    start_1based: 11,
                    end_1based: 20,
                }],
                has_target_feature: true,
            },
            SplicingTranscriptLane {
                transcript_feature_id: 12,
                transcript_id: "tx2".to_string(),
                label: "tx2".to_string(),
                strand: "+".to_string(),
                exons: vec![SplicingRange {
                    start_1based: 1,
                    end_1based: 10,
                }],
                exon_cds_phases: vec![],
                introns: vec![],
                has_target_feature: false,
            },
        ],
        unique_exons: vec![
            SplicingExonSummary {
                start_1based: 1,
                end_1based: 10,
                support_transcript_count: 2,
                constitutive: true,
            },
            SplicingExonSummary {
                start_1based: 21,
                end_1based: 30,
                support_transcript_count: 1,
                constitutive: false,
            },
        ],
        matrix_rows: vec![
            SplicingMatrixRow {
                transcript_feature_id: 11,
                transcript_id: "tx1".to_string(),
                label: "tx1".to_string(),
                exon_presence: vec![true, true],
                uniprot_reference: Default::default(),
            },
            SplicingMatrixRow {
                transcript_feature_id: 12,
                transcript_id: "tx2".to_string(),
                label: "tx2".to_string(),
                exon_presence: vec![true, false],
                uniprot_reference: Default::default(),
            },
        ],
        boundaries: vec![],
        intron_signals: vec![],
        junctions: vec![
            SplicingJunctionArc {
                donor_1based: 10,
                acceptor_1based: 21,
                support_transcript_count: 1,
                transcript_feature_ids: vec![11],
            },
            SplicingJunctionArc {
                donor_1based: 30,
                acceptor_1based: 41,
                support_transcript_count: 2,
                transcript_feature_ids: vec![11, 12],
            },
        ],
        events: vec![],
    }
}

#[test]
fn splicing_canvas_keeps_compact_legacy_rows_and_expands_evaluated_groups() {
    let mut view = splicing_expert_presentation_test_view();
    let legacy = view.uniprot_presentation_layout();
    for style in [
        SplicingLaneCanvasStyle::expert(),
        SplicingLaneCanvasStyle::primary_map(),
    ] {
        let height = style.lane_height_for_layout(&legacy);
        assert_eq!(height, style.lane_height_px);
        let canvas = legacy.canvas(height, 24.0);
        assert_eq!(canvas.height, view.transcripts.len() as f32 * height);
        assert_eq!(canvas.lane_at_y(height * 0.5), Some(0));
        assert_eq!(canvas.lane_at_y(height * 1.5), Some(1));
    }
    view.matrix_rows[0].uniprot_reference.status =
        gentle_protocol::SplicingUniprotReferenceStatus::Referenced;
    let grouped = view.uniprot_presentation_layout();
    let height = SplicingLaneCanvasStyle::expert().lane_height_for_layout(&grouped);
    assert_eq!(height, 36.0);
    let canvas = grouped.canvas(height, 24.0);
    assert_eq!(canvas.height, 120.0);
    assert_eq!(canvas.lane_at_y(12.0), None);
    assert_eq!(canvas.lane_at_y(42.0), Some(0));
}

#[test]
fn splicing_junction_arc_labels_are_collision_filtered_in_the_real_canvas() {
    // Coincident synthetic arcs retain all geometry but must not repaint overlapping numbers.
    let mut view = splicing_expert_presentation_test_view();
    view.junctions = vec![
        SplicingJunctionArc {
            donor_1based: 10,
            acceptor_1based: 21,
            support_transcript_count: 3,
            transcript_feature_ids: vec![11, 12],
        };
        6
    ];
    let before = serde_json::to_value(&view).unwrap();
    let dna = DNAsequence::from_sequence(&"ACGT".repeat(20)).unwrap();
    let mut area = MainAreaDna::new(dna, Some("seq1".to_string()), None);
    let ctx = egui::Context::default();
    ctx.begin_pass(egui::RawInput {
        screen_rect: Some(egui::Rect::from_min_size(
            egui::Pos2::ZERO,
            egui::vec2(980.0, 480.0),
        )),
        ..Default::default()
    });
    crate::egui_compat::show_central_panel_for_test_context(
        &ctx,
        egui::CentralPanel::default(),
        |ui| {
            area.render_splicing_lane_canvas_ui(
                ui,
                &view,
                SplicingLaneCanvasStyle::expert(),
                false,
                "arc-label-regression",
            );
        },
    );
    let texts = collect_pass_texts(&ctx);
    assert_eq!(
        texts.iter().filter(|text| text.as_str() == "3").count(),
        1,
        "{texts:?}"
    );
    assert_eq!(serde_json::to_value(&view).unwrap(), before);
}

#[test]
fn splicing_boundary_summary_text_is_cached_and_rebound_after_ingress() {
    // Hand-crafted markers, with no real locus or fetched evidence.
    let mut view = splicing_expert_presentation_test_view();
    view.boundaries = vec![SplicingBoundaryMarker {
        transcript_feature_id: 11,
        transcript_id: "tx1".to_string(),
        side: "donor".to_string(),
        position_1based: 10,
        motif_2bp: "GT".to_string(),
        canonical: true,
        canonical_pair: false,
        partner_position_1based: 21,
        paired_motif_signature: "GT-TT".to_string(),
        motif_class: "other_noncanonical".to_string(),
        annotation: "synthetic source note".to_string(),
    }];
    let before = serde_json::to_value(&view).unwrap();
    let mut area = MainAreaDna::new(
        DNAsequence::from_sequence("ACGT").unwrap(),
        Some("seq1".into()),
        None,
    );
    area.open_splicing_expert_window_for_view(&view);
    let stored = area.splicing_expert_window_view.clone().unwrap();
    let first = area.splicing_expert_presentation_for_view(&stored);
    let second = area.splicing_expert_presentation_for_view(&stored);
    assert!(Arc::ptr_eq(&first, &second));
    assert_eq!(
        first.boundary_rows,
        gentle_protocol::splicing_presentation::boundary_presentation_rows(&view)
    );
    assert_eq!(
        first.boundary_rows[0].hover_text,
        "n-11 tx1: synthetic source note"
    );
    assert!(first.boundary_rows[0].exceptional);
    assert_eq!(first.boundary_rows.as_ptr(), second.boundary_rows.as_ptr());
    assert_eq!(
        first.boundary_rows[0].hover_text.as_ptr(),
        second.boundary_rows[0].hover_text.as_ptr()
    );
    assert_eq!(first.boundary_motif_rows.len(), 1);
    assert_eq!(first.boundary_motif_class_counts["other_noncanonical"], 1);
    assert_eq!(serde_json::to_value(&view).unwrap(), before);

    view.boundaries[0].annotation = "changed synthetic source note".into();
    area.open_splicing_expert_window_for_view(&view);
    let replaced = area.splicing_expert_window_view.clone().unwrap();
    assert_ne!(
        stored.presentation_fingerprint_sha256,
        replaced.presentation_fingerprint_sha256
    );
    let third = area.splicing_expert_presentation_for_view(&replaced);
    assert!(!Arc::ptr_eq(&second, &third));
    assert_eq!(
        third.boundary_rows[0].hover_text,
        "n-11 tx1: changed synthetic source note"
    );
    assert_eq!(
        first.boundary_rows[0].hover_text,
        "n-11 tx1: synthetic source note"
    );
}

#[test]
fn splicing_boundary_fallback_cache_rebinds_without_a_valid_fingerprint() {
    // Hand-crafted boundary records deliberately bypass engine fingerprint normalization.
    use super::auxiliary_workspaces::SplicingExpertPresentationKey;
    let mutations: [(&str, fn(&mut SplicingBoundaryMarker)); 11] = [
        ("feature identity", |marker| {
            marker.transcript_feature_id = 12
        }),
        ("transcript identity", |marker| {
            marker.transcript_id = "tx2".into()
        }),
        ("side", |marker| marker.side = "acceptor".into()),
        ("position", |marker| marker.position_1based = 9),
        ("motif", |marker| marker.motif_2bp = "GC".into()),
        ("canonical", |marker| marker.canonical = false),
        ("canonical pair", |marker| marker.canonical_pair = false),
        ("partner position", |marker| {
            marker.partner_position_1based = 22
        }),
        ("paired signature", |marker| {
            marker.paired_motif_signature = "GT-TT".into()
        }),
        ("motif class", |marker| {
            marker.motif_class = "other_noncanonical".into()
        }),
        ("annotation", |marker| {
            marker.annotation = "changed source note".into()
        }),
    ];
    for fingerprint in [String::new(), format!("sha256:{}", "zz".repeat(32))] {
        let mut view = splicing_expert_presentation_test_view();
        view.presentation_fingerprint_sha256 = fingerprint;
        view.boundaries = vec![SplicingBoundaryMarker {
            transcript_feature_id: 11,
            transcript_id: "tx1".into(),
            side: "donor".into(),
            position_1based: 10,
            motif_2bp: "GT".into(),
            canonical: true,
            canonical_pair: true,
            partner_position_1based: 21,
            paired_motif_signature: "GT-AG".into(),
            motif_class: "major_canonical".into(),
            annotation: "original source note".into(),
        }];
        let before = serde_json::to_value(&view).unwrap();
        let key = SplicingExpertPresentationKey::from_view(&view);
        for (field, mutate) in mutations {
            let mut changed = view.clone();
            mutate(&mut changed.boundaries[0]);
            assert_ne!(
                key,
                SplicingExpertPresentationKey::from_view(&changed),
                "{field}"
            );
        }
        let mut removed = view.clone();
        removed.boundaries.clear();
        assert_ne!(key, SplicingExpertPresentationKey::from_view(&removed));
        let mut added = view.clone();
        added.boundaries.push(view.boundaries[0].clone());
        assert_ne!(key, SplicingExpertPresentationKey::from_view(&added));

        let mut area = MainAreaDna::new(
            DNAsequence::from_sequence("ACGT").unwrap(),
            Some("seq1".into()),
            None,
        );
        let first = area.splicing_expert_presentation_for_view(&view);
        let repeated = area.splicing_expert_presentation_for_view(&view);
        assert!(Arc::ptr_eq(&first, &repeated));
        let mut changed = view.clone();
        changed.boundaries[0].annotation = "changed source note".into();
        let refreshed = area.splicing_expert_presentation_for_view(&changed);
        assert!(!Arc::ptr_eq(&first, &refreshed));
        assert_eq!(
            first.boundary_rows[0].hover_text,
            "n-11 tx1: original source note"
        );
        assert_eq!(
            refreshed.boundary_rows[0].hover_text,
            "n-11 tx1: changed source note"
        );
        assert_eq!(
            refreshed.boundary_motif_rows[0].annotation,
            "changed source note"
        );
        assert_eq!(area.splicing_expert_presentation_cache_hits, 1);
        assert_eq!(area.splicing_expert_presentation_cache_misses, 2);
        assert_eq!(serde_json::to_value(&view).unwrap(), before);
    }
}

#[test]
fn splicing_grouped_canvas_keeps_header_clicks_inert_and_selects_reordered_introns() {
    // Synthetic annotation from the existing presentation fixture, not PATZ1/FLNA.
    let mut view = splicing_expert_presentation_test_view();
    view.matrix_rows[0].uniprot_reference.status =
        gentle_protocol::SplicingUniprotReferenceStatus::NotReferenced;
    view.matrix_rows[1].uniprot_reference.status =
        gentle_protocol::SplicingUniprotReferenceStatus::Referenced;
    view.transcripts[1].introns = view.transcripts[0].introns.clone();
    let before = serde_json::to_value(&view).unwrap();
    let dna = DNAsequence::from_sequence(&"ACGT".repeat(20)).unwrap();
    let mut area = MainAreaDna::new(dna, Some("seq1".to_string()), None);
    let ctx = egui::Context::default();
    let screen = egui::Rect::from_min_size(egui::Pos2::ZERO, egui::vec2(980.0, 480.0));
    let mut time = 0.0;
    let mut pass = |area: &mut MainAreaDna, events: Vec<egui::Event>| {
        time += 1.0 / 60.0;
        ctx.begin_pass(egui::RawInput {
            screen_rect: Some(screen),
            time: Some(time),
            events,
            ..Default::default()
        });
        let mut origin = egui::Pos2::ZERO;
        let mut width = 0.0;
        let mut clicked = None;
        crate::egui_compat::show_central_panel_for_test_context(
            &ctx,
            egui::CentralPanel::default(),
            |ui| {
                origin = ui.cursor().min;
                width = ui.available_width().max(920.0);
                clicked = area.render_splicing_lane_canvas_ui(
                    ui,
                    &view,
                    super::SplicingLaneCanvasStyle::expert(),
                    true,
                    "grouped-regression",
                );
            },
        );
        (origin, width, clicked, collect_pass_texts(&ctx))
    };
    let (origin, width, _, _) = pass(&mut area, Vec::new());
    let canvas = view.uniprot_presentation_layout().canvas(36.0, 24.0);
    let top = origin.y + 74.0; // Same measured axis padding/offset for this two-support fixture.
    let click = |area: &mut MainAreaDna,
                 pos: egui::Pos2,
                 pass: &mut dyn FnMut(
        &mut MainAreaDna,
        Vec<egui::Event>,
    ) -> (egui::Pos2, f32, Option<usize>, Vec<String>)| {
        let event = |pressed| egui::Event::PointerButton {
            pos,
            button: egui::PointerButton::Primary,
            pressed,
            modifiers: egui::Modifiers::default(),
        };
        pass(area, vec![egui::Event::PointerMoved(pos), event(true)]);
        pass(area, vec![egui::Event::PointerMoved(pos), event(false)]).2
    };
    assert_eq!(
        click(
            &mut area,
            egui::pos2(origin.x + 10.0, top + 12.0),
            &mut pass
        ),
        None
    );
    let y = top + canvas.centre_for_lane(1).unwrap();
    assert_eq!(
        click(&mut area, egui::pos2(origin.x + 10.0, y), &mut pass),
        Some(12)
    );
    let intron_x = origin.x + 220.0 + (15.0 - 1.0) / 39.0 * (width - 240.0);
    let intron_pos = egui::pos2(intron_x, y);
    assert_eq!(click(&mut area, intron_pos, &mut pass), None);
    assert_eq!(
        area.splicing_expert_selected_intron_signal_key
            .as_ref()
            .unwrap()
            .transcript_feature_id,
        12
    );
    assert_eq!(area.splicing_expert_selected_intron_keys.len(), 1);
    for _ in 0..10 {
        pass(&mut area, Vec::new());
    }
    pass(
        &mut area,
        vec![egui::Event::PointerMoved(intron_pos + egui::vec2(1.0, 0.0))],
    );
    let mut hover_texts = Vec::new();
    for _ in 0..60 {
        hover_texts = pass(&mut area, Vec::new()).3;
    }
    assert!(hover_texts.iter().any(|text| text == "n-12 tx2"));
    assert!(
        hover_texts
            .iter()
            .any(|text| text == "intron 11..20  len=10 bp"),
        "reordered intron hover: {hover_texts:?}"
    );
    pass(&mut area, vec![egui::Event::PointerGone]);
    pass(&mut area, vec![egui::Event::PointerMoved(intron_pos)]);
    for pressed in [true, false] {
        pass(
            &mut area,
            vec![egui::Event::PointerButton {
                pos: intron_pos,
                button: egui::PointerButton::Secondary,
                pressed,
                modifiers: egui::Modifiers::default(),
            }],
        );
    }
    let menu_texts = pass(&mut area, Vec::new()).3;
    assert!(menu_texts.iter().any(|text| text == "n-12 tx2"));
    assert!(
        menu_texts
            .iter()
            .any(|text| text == "Intron 11..20  len=10 bp"),
        "reordered intron context menu: {menu_texts:?}"
    );
    assert!(
        menu_texts
            .iter()
            .any(|text| text == "Select only this intron")
    );
    assert_eq!(serde_json::to_value(&view).unwrap(), before);
    let presentation = area.splicing_expert_presentation_for_view(&view);
    assert!(presentation.transcript_rows[0].is_header);
    assert_eq!(presentation.transcript_rows[1].label, "n-12 tx2");
}

#[test]
fn splicing_expert_presentation_reuses_immutable_view_and_invalidates_on_replacement() {
    let dna = DNAsequence::from_sequence("ACGT").expect("sequence");
    let mut area = MainAreaDna::new(dna, Some("seq1".to_string()), None);
    let mut view = splicing_expert_presentation_test_view();

    let first = area.splicing_expert_presentation_for_view(&view);
    let second = area.splicing_expert_presentation_for_view(&view);
    assert!(Arc::ptr_eq(&first, &second));
    assert_eq!(area.splicing_expert_presentation_cache_misses, 1);
    assert_eq!(area.splicing_expert_presentation_cache_hits, 1);
    assert_eq!(first.exons[0].support_label, "2/2 (100.0%) const");
    assert_eq!(first.transition_rows[0].cells.len(), 1);
    assert_eq!(first.transition_rows[0].cells[0].to_exon_index, 1);
    assert_eq!(first.transition_rows[0].cells[0].marker, "1");
    assert_eq!(
        first.transition_rows[0].cells[0].transcript_feature_ids,
        vec![11]
    );
    assert_eq!(first.junction_rows[0].donor_label, "30");

    view.matrix_rows[0].transcript_id = "tx1_revised".to_string();
    let third = area.splicing_expert_presentation_for_view(&view);
    assert!(!Arc::ptr_eq(&first, &third));
    assert_eq!(area.splicing_expert_presentation_cache_misses, 2);
    assert_eq!(
        third.transcript_rows[0].label, first.transcript_rows[0].label,
        "display identity comes from the lane, not a divergent saved matrix label"
    );

    area.invalidate_splicing_expert_presentation_cache();
    let fourth = area.splicing_expert_presentation_for_view(&view);
    assert!(!Arc::ptr_eq(&third, &fourth));
    assert_eq!(area.splicing_expert_presentation_cache_misses, 3);
}

#[test]
fn splicing_expert_window_validates_fingerprint_once_before_cached_rendering() {
    let dna = DNAsequence::from_sequence("ACGT").expect("sequence");
    let mut area = MainAreaDna::new(dna, Some("seq1".to_string()), None);
    let mut view = splicing_expert_presentation_test_view();
    let stale_fingerprint = format!("sha256:{}", "ab".repeat(32));
    view.presentation_fingerprint_sha256 = stale_fingerprint.clone();

    area.open_splicing_expert_window_for_view(&view);
    let stored = area
        .splicing_expert_window_view
        .clone()
        .expect("validated splicing view");
    assert_ne!(
        stored.presentation_fingerprint_sha256, stale_fingerprint,
        "wire fingerprints must not be trusted without checking view content"
    );

    let first = area.splicing_expert_presentation_for_view(stored.as_ref());
    let second = area.splicing_expert_presentation_for_view(stored.as_ref());

    assert!(Arc::ptr_eq(&first, &second));
    assert_eq!(area.splicing_expert_presentation_cache_misses, 1);
    assert_eq!(area.splicing_expert_presentation_cache_hits, 1);

    view.presentation_fingerprint_sha256 = stored.presentation_fingerprint_sha256.clone();
    view.matrix_rows[0].transcript_id = "content_revised_before_ingress".to_string();
    area.open_splicing_expert_window_for_view(&view);
    let revised = area
        .splicing_expert_window_view
        .clone()
        .expect("revalidated splicing view");
    assert_ne!(
        revised.presentation_fingerprint_sha256,
        stored.presentation_fingerprint_sha256
    );
    let revised_presentation = area.splicing_expert_presentation_for_view(revised.as_ref());
    assert_eq!(
        revised_presentation.transcript_rows[0].label,
        format!("n-11 {}", view.transcripts[0].transcript_id)
    );
}

#[test]
fn splicing_uniprot_reference_presentation_revalidates_changed_evidence() {
    let dna = DNAsequence::from_sequence("ACGT").expect("synthetic sequence");
    let mut area = MainAreaDna::new(dna, Some("seq1".to_string()), None);
    let mut view = splicing_expert_presentation_test_view();
    area.open_splicing_expert_window_for_view(&view);
    let stored = area.splicing_expert_window_view.clone().unwrap();
    let first = area.splicing_expert_presentation_for_view(&stored);
    assert!(
        first.transcript_rows[0]
            .uniprot_tooltip
            .contains("not evaluated")
    );
    view.presentation_fingerprint_sha256 = stored.presentation_fingerprint_sha256.clone();
    view.matrix_rows[0].uniprot_reference = gentle_protocol::SplicingUniprotReferenceEvidence {
        status: gentle_protocol::SplicingUniprotReferenceStatus::NotReferenced,
        sources: vec![gentle_protocol::SplicingUniprotReferenceSource {
            entry_id: "synthetic_entry".to_string(),
            accession: "SYNTHETIC_ACCESSION".to_string(),
            reviewed: Some(false),
            entry_sha256: format!("sha256:{}", "ab".repeat(32)),
            matched_locus_gene_id: Some("ENSG00000900001".to_string()),
            ..Default::default()
        }],
        ..Default::default()
    };
    area.open_splicing_expert_window_for_view(&view);
    let revised = area.splicing_expert_window_view.clone().unwrap();
    assert_ne!(
        revised.presentation_fingerprint_sha256,
        stored.presentation_fingerprint_sha256
    );
    let second = area.splicing_expert_presentation_for_view(&revised);
    assert!(!Arc::ptr_eq(&first, &second));
    assert!(second.transcript_rows[0].is_header);
    let second_row = second
        .transcript_rows
        .iter()
        .find(|row| !row.is_header)
        .unwrap();
    assert_eq!(
        second_row.uniprot_tooltip,
        view.matrix_rows[0]
            .uniprot_reference
            .summary_lines()
            .join("\n")
    );
    assert!(second_row.uniprot_tooltip.contains("unreviewed"));
    assert!(
        second_row
            .uniprot_tooltip
            .contains("not a global absence claim")
    );
    assert_eq!(second_row.label, first.transcript_rows[0].label);
    assert_eq!(
        second_row.exon_presence,
        first.transcript_rows[0].exon_presence
    );
}

#[test]
fn splicing_expert_presentation_transition_storage_is_sparse() {
    let dna = DNAsequence::from_sequence("ACGT").expect("sequence");
    let mut area = MainAreaDna::new(dna, Some("seq1".to_string()), None);
    let mut view = splicing_expert_presentation_test_view();
    let exon_count = 200usize;
    view.unique_exons = (0..exon_count)
        .map(|index| {
            let start_1based = index * 20 + 1;
            SplicingExonSummary {
                start_1based,
                end_1based: start_1based + 9,
                support_transcript_count: 1,
                constitutive: false,
            }
        })
        .collect();
    view.unique_exon_count = exon_count;
    view.transcript_count = 1;
    view.region_end_1based = exon_count * 20;
    view.transcripts.truncate(1);
    view.transcripts[0].exons = vec![
        SplicingRange {
            start_1based: 1,
            end_1based: 10,
        },
        SplicingRange {
            start_1based: (exon_count - 1) * 20 + 1,
            end_1based: (exon_count - 1) * 20 + 10,
        },
    ];

    let presentation = area.splicing_expert_presentation_for_view(&view);
    let stored_transition_cells = presentation
        .transition_rows
        .iter()
        .map(|row| row.cells.len())
        .sum::<usize>();

    assert_eq!(presentation.transition_rows.len(), exon_count);
    assert_eq!(stored_transition_cells, 1);
    assert_eq!(
        presentation.transition_rows[0].cells[0].to_exon_index,
        exon_count - 1
    );
}

#[test]
fn large_splicing_attract_section_defaults_to_collapsed() {
    let small_view = SplicingExpertView {
        seq_id: "seq1".to_string(),
        target_feature_id: 1,
        scope: SplicingScopePreset::AllOverlappingAnyStrand,
        group_label: "TP73".to_string(),
        strand: "+".to_string(),
        region_start_1based: 1,
        region_end_1based: 100,
        transcript_count: 0,
        unique_exon_count: 0,
        instruction: String::new(),
        presentation_fingerprint_sha256: String::new(),
        transcripts: vec![],
        unique_exons: vec![],
        matrix_rows: vec![],
        boundaries: vec![],
        intron_signals: vec![],
        junctions: vec![],
        events: vec![],
    };
    let mut large_view = small_view.clone();
    large_view.boundaries = (0..(SPLICING_ATTRACT_EAGER_BOUNDARY_THRESHOLD + 1))
        .map(|idx| SplicingBoundaryMarker {
            transcript_feature_id: idx,
            transcript_id: format!("tx{idx}"),
            side: "donor".to_string(),
            position_1based: idx + 1,
            motif_2bp: "GT".to_string(),
            canonical: true,
            canonical_pair: true,
            partner_position_1based: idx + 2,
            paired_motif_signature: "GT-AG".to_string(),
            motif_class: "gt_ag_major_canonical".to_string(),
            annotation: String::new(),
        })
        .collect();

    assert!(!MainAreaDna::splicing_attract_should_default_collapsed(
        &small_view
    ));
    assert!(MainAreaDna::splicing_attract_should_default_collapsed(
        &large_view
    ));
}

#[test]
fn splicing_map_placeholder_svg_mentions_selected_sequence() {
    let svg = MainAreaDna::render_splicing_map_placeholder_svg("tp53.seq");
    assert!(svg.contains("tp53.seq"));
    assert!(svg.contains("No splicing-seed feature is selected"));
    assert!(svg.contains("<svg"));
}

#[test]
fn refresh_description_cache_builds_splicing_view_for_gene_seed_feature() {
    let mut dna =
        DNAsequence::from_sequence("AAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAA").expect("sequence");
    dna.features_mut().push(Feature {
        kind: "mRNA".into(),
        location: Location::Join(vec![
            Location::simple_range(2, 8),
            Location::simple_range(12, 20),
            Location::simple_range(26, 34),
        ]),
        qualifiers: vec![
            ("gene".into(), Some("GENE1".to_string())),
            ("transcript_id".into(), Some("NM_TEST_1".to_string())),
            ("label".into(), Some("NM_TEST_1".to_string())),
        ],
    });
    dna.features_mut().push(Feature {
        kind: "gene".into(),
        location: Location::simple_range(2, 34),
        qualifiers: vec![
            ("gene".into(), Some("GENE1".to_string())),
            ("label".into(), Some("GENE1".to_string())),
        ],
    });
    let mut state = ProjectState::default();
    state.sequences.insert("seq_gene".to_string(), dna.clone());
    let engine = Arc::new(RwLock::new(GentleEngine::from_state(state)));
    let mut area = MainAreaDna::new(dna, Some("seq_gene".to_string()), Some(engine));

    area.focus_feature(1);
    area.refresh_description_cache();

    match area.description_cache_expert_view.as_ref() {
        Some(FeatureExpertView::Splicing(view)) => {
            assert_eq!(view.target_feature_id, 1);
            assert_eq!(view.group_label, "GENE1");
            assert_eq!(view.transcript_count, 1);
        }
        other => panic!("expected splicing expert view for gene seed, got {other:?}"),
    }
}

#[test]
fn refresh_description_cache_builds_splicing_view_for_misc_rna_seed_feature() {
    let mut dna =
        DNAsequence::from_sequence("AAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAA").expect("sequence");
    dna.features_mut().push(Feature {
        kind: "misc_RNA".into(),
        location: Location::Join(vec![
            Location::simple_range(2, 8),
            Location::simple_range(12, 20),
            Location::simple_range(26, 34),
        ]),
        qualifiers: vec![
            ("gene".into(), Some("GFOD3P".to_string())),
            ("transcript_id".into(), Some("NR_TEST_MISC_1".to_string())),
            ("label".into(), Some("GFOD3P misc_RNA".to_string())),
        ],
    });
    let mut state = ProjectState::default();
    state.sequences.insert("seq_misc".to_string(), dna.clone());
    let engine = Arc::new(RwLock::new(GentleEngine::from_state(state)));
    let mut area = MainAreaDna::new(dna, Some("seq_misc".to_string()), Some(engine));

    area.focus_feature(0);
    area.refresh_description_cache();

    match area.description_cache_expert_view.as_ref() {
        Some(FeatureExpertView::Splicing(view)) => {
            assert_eq!(view.target_feature_id, 0);
            assert_eq!(view.group_label, "GFOD3P");
            assert_eq!(view.transcript_count, 1);
        }
        other => panic!("expected splicing expert view for misc_RNA seed, got {other:?}"),
    }
}

#[test]
fn refresh_description_cache_does_not_auto_open_splicing_window() {
    let mut dna =
        DNAsequence::from_sequence("AAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAA").expect("sequence");
    dna.features_mut().push(Feature {
        kind: "mRNA".into(),
        location: Location::Join(vec![
            Location::simple_range(2, 8),
            Location::simple_range(12, 20),
            Location::simple_range(26, 34),
        ]),
        qualifiers: vec![
            ("gene".into(), Some("GENE1".to_string())),
            ("transcript_id".into(), Some("NM_TEST_1".to_string())),
            ("label".into(), Some("NM_TEST_1".to_string())),
        ],
    });
    let mut state = ProjectState::default();
    state.sequences.insert("seq_gene".to_string(), dna.clone());
    let engine = Arc::new(RwLock::new(GentleEngine::from_state(state)));
    let mut area = MainAreaDna::new(dna, Some("seq_gene".to_string()), Some(engine));
    area.focus_feature(0);

    area.refresh_description_cache();

    assert!(
        !area.show_splicing_expert_window,
        "single-click/selection should not auto-open Splicing Expert"
    );
}

#[test]
fn refresh_description_cache_uses_construct_reasoning_selection_details() {
    let dna = DNAsequence::from_sequence("ACGTACGTACGTACGTACGT").expect("sequence");
    let mut area = MainAreaDna::new(dna, Some("seq_reasoning".to_string()), None);
    area.dna_display
        .write()
        .expect("display")
        .set_construct_reasoning_overlay(Some(ConstructReasoningOverlay {
            graph_id: "graph_reasoning".to_string(),
            seq_id: "seq_reasoning".to_string(),
            objective_title: "Assemble promoter cassette".to_string(),
            objective_goal: "Inspect promoter evidence".to_string(),
            evidence: vec![ConstructReasoningOverlaySpan {
                annotation_id: "annotation_promoter".to_string(),
                evidence_id: "ev_promoter".to_string(),
                summary_id: "summary_promoter".to_string(),
                summary_title: "Promoter candidate".to_string(),
                summary_subtitle: "Transcript interpretations disagree".to_string(),
                summary_candidate_count: 2,
                summary_review_status: "draft".to_string(),
                start_0based: 3,
                end_0based_exclusive: 12,
                strand: Some("+".to_string()),
                role: ConstructRole::Promoter,
                evidence_class: EvidenceClass::ReliableAnnotation,
                label: "Promoter candidate".to_string(),
                rationale: "Annotation and restriction context agree".to_string(),
                score: Some(0.75),
                confidence: Some(0.91),
                context_tags: vec!["cassette".to_string(), "5prime".to_string()],
                provenance_kind: "annotation_projection".to_string(),
                provenance_refs: vec!["gene:TP73".to_string()],
                source_kind: "supporting_annotation".to_string(),
                supporting_fact_labels: vec!["Variant effect candidates derived".to_string()],
                supporting_decision_titles: vec!["Evaluate Variant Effect Context".to_string()],
                transcript_context_status: Some("multi_transcript_ambiguous".to_string()),
                effect_tags: vec![
                    "promoter_variant_candidate".to_string(),
                    "transcript_context_ambiguous".to_string(),
                ],
                editable_status: EditableStatus::Draft,
                warnings: vec![],
                notes: vec!["inspect upstream fusion".to_string()],
            }],
        }));
    area.map_dna
        .select_reasoning_evidence(Some("ev_promoter".to_string()));

    area.refresh_description_cache();

    assert_eq!(area.description_cache_title, "Promoter candidate");
    assert_eq!(
        area.description_cache_range.as_deref(),
        Some("4..12 (9 bp, strand +)")
    );
    assert!(
        area.description_cache_details
            .iter()
            .any(|line| line.contains("role: Promoter"))
    );
    assert!(
        area.description_cache_details
            .iter()
            .any(|line| line.contains("why: Annotation and restriction context agree"))
    );
    assert!(
        area.description_cache_details
            .iter()
            .any(|line| line.contains("supports_facts: Variant effect candidates derived"))
    );
    assert!(
        area.description_cache_details
            .iter()
            .any(|line| line.contains("transcript_context: multi_transcript_ambiguous"))
    );
    assert!(
        area.description_cache_details
            .iter()
            .any(|line| line.contains("summary: Transcript interpretations disagree"))
    );
    assert!(area.description_cache_expert_view.is_none());
}

#[test]
fn refresh_description_cache_includes_non_sequence_construct_reasoning_context() {
    let dna = DNAsequence::from_sequence("ATGCGTATGCGTATGCGTATGCGT").expect("sequence");
    let mut state = ProjectState::default();
    state
        .sequences
        .insert("seq_reasoning_context".to_string(), dna.clone());
    let mut engine = GentleEngine::from_state(state);
    let objective = engine
        .upsert_construct_objective(crate::engine::ConstructObjective {
            title: "GUI reasoning".to_string(),
            goal: "Show host/helper/growth context in the inspector".to_string(),
            propagation_host_profile_id: Some("ecoli_k12".to_string()),
            expression_host_profile_id: Some("ecoli_k12".to_string()),
            helper_profile_id: Some("pUC19".to_string()),
            medium_conditions: vec!["ampicillin".to_string()],
            ..crate::engine::ConstructObjective::default()
        })
        .expect("objective");
    engine
        .build_construct_reasoning_graph(
            "seq_reasoning_context",
            Some(&objective.objective_id),
            None,
        )
        .expect("build graph");
    let engine = Arc::new(RwLock::new(engine));
    let mut area = MainAreaDna::new(dna, Some("seq_reasoning_context".to_string()), Some(engine));

    area.refresh_description_cache();

    let reasoning = area
        .description_cache_construct_reasoning
        .as_ref()
        .expect("construct reasoning cache");
    assert_eq!(reasoning.objective_title, "GUI reasoning");
    assert!(
        reasoning
            .fact_entries
            .iter()
            .any(|entry| entry.title == "Selection/complementation context supported")
    );
    assert!(reasoning.fact_entries.iter().any(|entry| {
        entry
            .detail_lines
            .iter()
            .any(|line| line.contains("ampicillin_selection"))
    }));
    assert!(
        reasoning
            .decision_entries
            .iter()
            .any(|entry| entry.title == "Evaluate Selection/Complementation Fit")
    );
}

#[test]
fn refresh_description_cache_includes_annotation_summary_entries() {
    let mut dna = DNAsequence::from_sequence("ATGCGTATGCGT").expect("sequence");
    dna.features_mut().push(gb_io::seq::Feature {
        kind: "exon".into(),
        location: gb_io::seq::Location::simple_range(0, 10),
        qualifiers: vec![
            ("label".into(), Some("TP73 exon 1".to_string())),
            ("note".into(), Some("confirmed by cDNA mapping".to_string())),
        ],
    });
    dna.features_mut().push(gb_io::seq::Feature {
        kind: "exon".into(),
        location: gb_io::seq::Location::simple_range(2, 12),
        qualifiers: vec![
            ("label".into(), Some("TP73 exon 1 alt".to_string())),
            ("evidence".into(), Some("supported by cDNA".to_string())),
        ],
    });
    dna.update_computed_features();
    let mut state = ProjectState::default();
    state
        .sequences
        .insert("seq_reasoning_summary".to_string(), dna.clone());
    let mut engine = GentleEngine::from_state(state);
    let graph = engine
        .build_construct_reasoning_graph("seq_reasoning_summary", None, None)
        .expect("build graph");
    assert!(
        graph.annotation_candidate_summaries.iter().any(|summary| {
            summary.role == ConstructRole::Exon
                && summary.candidate_count >= 2
                && summary.subtitle.contains("overlapping")
        }),
        "graph summaries: {:?}",
        graph.annotation_candidate_summaries
    );
    let engine = Arc::new(RwLock::new(engine));
    let mut area = MainAreaDna::new(dna, Some("seq_reasoning_summary".to_string()), Some(engine));

    area.focus_construct_reasoning_graph(&graph.graph_id);
    area.refresh_description_cache();

    let reasoning = area
        .description_cache_construct_reasoning
        .as_ref()
        .expect("construct reasoning cache");
    assert!(
        reasoning.annotation_summary_entries.iter().any(|entry| {
            entry.title.contains("Exon")
                && entry
                    .detail_lines
                    .iter()
                    .any(|line| line.contains("collapsed_candidates: 2"))
                && entry
                    .detail_lines
                    .iter()
                    .any(|line| line.contains("overlapping exon candidates"))
        }),
        "summary entries: {:?}",
        reasoning.annotation_summary_entries
    );
}

#[test]
fn construct_reasoning_summary_entries_use_stable_ids_not_titles() {
    let graph = crate::engine::ConstructReasoningGraph::default();
    let first = MainAreaDna::construct_reasoning_inspector_entry_for_annotation_summary(
        &graph,
        &AnnotationCandidateSummary {
            summary_id: "summary-1".to_string(),
            title: "Inverted repeat cluster".to_string(),
            ..AnnotationCandidateSummary::default()
        },
    );
    let second = MainAreaDna::construct_reasoning_inspector_entry_for_annotation_summary(
        &graph,
        &AnnotationCandidateSummary {
            summary_id: "summary-2".to_string(),
            title: "Inverted repeat cluster".to_string(),
            ..AnnotationCandidateSummary::default()
        },
    );

    assert_eq!(first.title, second.title);
    assert_ne!(first.stable_id, second.stable_id);
    assert_eq!(first.stable_id, "summary-1");
    assert_eq!(second.stable_id, "summary-2");
}

#[test]
fn refresh_description_cache_includes_similarity_reasoning_facts() {
    let sequence = format!(
        "{}{}{}{}{}",
        "ACGT".repeat(12),
        "AAAAAAAAAAAAAA",
        "ATATATATATATATATATAT",
        "GATTACAGATTACCCGGGGATTACAGATTA",
        "GCGTACGCTATTTTTAGCGTACGC"
    );
    let dna = DNAsequence::from_sequence(&sequence).expect("sequence");
    let mut state = ProjectState::default();
    state
        .sequences
        .insert("seq_reasoning_similarity".to_string(), dna.clone());
    let mut engine = GentleEngine::from_state(state);
    let graph = engine
        .build_construct_reasoning_graph("seq_reasoning_similarity", None, None)
        .expect("build graph");
    let engine = Arc::new(RwLock::new(engine));
    let mut area = MainAreaDna::new(
        dna,
        Some("seq_reasoning_similarity".to_string()),
        Some(engine),
    );

    area.focus_construct_reasoning_graph(&graph.graph_id);
    area.refresh_description_cache();

    let reasoning = area
        .description_cache_construct_reasoning
        .as_ref()
        .expect("construct reasoning cache");
    assert!(reasoning.fact_entries.iter().any(|entry| {
        entry.title == "Low-complexity / tandem-repeat context detected"
            || entry.title == "Low-complexity context detected"
    }));
    assert!(
        reasoning
            .fact_entries
            .iter()
            .any(|entry| entry.title == "Similarity/low-complexity operational risks detected")
    );
    assert!(
        reasoning
            .fact_entries
            .iter()
            .any(|entry| entry.title == "PCR/amplification review suggested")
    );
    assert!(
        reasoning
            .fact_entries
            .iter()
            .any(|entry| entry.title == "Nanopore/direct-sequencing review suggested")
    );
    assert!(
        reasoning
            .fact_entries
            .iter()
            .any(|entry| entry.title == "Repeat-driven mapping review suggested")
    );
    assert!(
        reasoning
            .fact_entries
            .iter()
            .any(|entry| entry.title == "Cloning stability review suggested")
    );
}

#[test]
fn construct_reasoning_similarity_fact_entries_offer_dotplot_actions() {
    let sequence = format!(
        "{}{}{}{}{}",
        "ACGT".repeat(12),
        "AAAAAAAAAAAAAA",
        "ATATATATATATATATATAT",
        "GATTACAGATTACCCGGGGATTACAGATTA",
        "GCGTACGCTATTTTTAGCGTACGC"
    );
    let dna = DNAsequence::from_sequence(&sequence).expect("sequence");
    let mut state = ProjectState::default();
    state
        .sequences
        .insert("seq_reasoning_similarity".to_string(), dna.clone());
    let mut engine = GentleEngine::from_state(state);
    let graph = engine
        .build_construct_reasoning_graph("seq_reasoning_similarity", None, None)
        .expect("build graph");

    let cache = MainAreaDna::build_construct_reasoning_inspector_cache(&graph);

    let pcr_entry = cache
        .fact_entries
        .iter()
        .find(|entry| entry.title == "PCR/amplification review suggested")
        .expect("pcr reasoning entry");
    assert!(
        pcr_entry
            .detail_lines
            .iter()
            .any(|line| line.contains("task_severity: pcr=")),
        "pcr entry details: {:?}",
        pcr_entry.detail_lines
    );
    assert!(
        pcr_entry.detail_lines.iter().any(|line| {
            line.contains("effective_score=")
                && line.contains("base_score=")
                && line.contains("applicability=unknown")
                && line.contains("applicability_basis=unspecified")
        }),
        "task severity details should distinguish intrinsic concern from objective priority: {:?}",
        pcr_entry.detail_lines
    );
    assert!(
        pcr_entry
            .dotplot_actions
            .iter()
            .any(|action| action.mode == DotplotMode::SelfForward),
        "pcr entry actions: {:?}",
        pcr_entry.dotplot_actions
    );
    assert!(
        pcr_entry
            .detail_lines
            .iter()
            .any(|line| line.contains("inspection_action: Dotplot [self_forward]")),
        "pcr entry details: {:?}",
        pcr_entry.detail_lines
    );

    let cloning_entry = cache
        .fact_entries
        .iter()
        .find(|entry| entry.title == "Cloning stability review suggested")
        .expect("cloning reasoning entry");
    assert!(
        cloning_entry
            .detail_lines
            .iter()
            .any(|line| line.contains("task_severity: cloning_stability=")),
        "cloning entry details: {:?}",
        cloning_entry.detail_lines
    );
    assert!(
        cloning_entry
            .dotplot_actions
            .iter()
            .any(|action| action.mode == DotplotMode::SelfReverseComplement),
        "cloning entry actions: {:?}",
        cloning_entry.dotplot_actions
    );
    let revcomp_action = cloning_entry
        .dotplot_actions
        .iter()
        .find(|action| action.mode == DotplotMode::SelfReverseComplement)
        .expect("revcomp action");
    assert!(
        !revcomp_action.rationale.trim().is_empty(),
        "revcomp action has rationale: {:?}",
        revcomp_action
    );
    assert!(
        cloning_entry
            .detail_lines
            .iter()
            .any(|line| line
                .contains("inspection_action: RevComp Dotplot [self_reverse_complement]")),
        "cloning entry details: {:?}",
        cloning_entry.detail_lines
    );
    assert!(
        cloning_entry
            .detail_lines
            .iter()
            .any(|line| line.starts_with("inspection_action_rationale: ")),
        "cloning entry details: {:?}",
        cloning_entry.detail_lines
    );
    assert!(
        cloning_entry
            .detail_lines
            .iter()
            .any(|line| line.starts_with("inspection_action_evidence: ")),
        "cloning entry details: {:?}",
        cloning_entry.detail_lines
    );
    assert_eq!(
        cache.annotation_entries.len(),
        graph.annotation_candidates.len(),
        "task severity summaries should not multiply map annotation rows"
    );
    assert!(
        cache.annotation_entries.iter().all(|entry| {
            entry
                .detail_lines
                .iter()
                .all(|line| !line.contains("task_severity:"))
        }),
        "task severities should stay grouped under fact rows"
    );
}

#[test]
fn open_construct_reasoning_dotplot_action_focuses_repeat_region() {
    let sequence = format!(
        "{}{}{}{}{}",
        "ACGT".repeat(12),
        "AAAAAAAAAAAAAA",
        "ATATATATATATATATATAT",
        "GATTACAGATTACCCGGGGATTACAGATTA",
        "GCGTACGCTATTTTTAGCGTACGC"
    );
    let dna = DNAsequence::from_sequence(&sequence).expect("sequence");
    let mut state = ProjectState::default();
    state
        .sequences
        .insert("seq_reasoning_similarity".to_string(), dna.clone());
    let mut engine = GentleEngine::from_state(state);
    let graph = engine
        .build_construct_reasoning_graph("seq_reasoning_similarity", None, None)
        .expect("build graph");
    let engine = Arc::new(RwLock::new(engine));
    let mut area = MainAreaDna::new(
        dna,
        Some("seq_reasoning_similarity".to_string()),
        Some(engine),
    );
    let cache = MainAreaDna::build_construct_reasoning_inspector_cache(&graph);
    let action = cache
        .fact_entries
        .iter()
        .find(|entry| entry.title == "Cloning stability review suggested")
        .and_then(|entry| {
            entry
                .dotplot_actions
                .iter()
                .find(|action| action.mode == DotplotMode::SelfReverseComplement)
        })
        .cloned()
        .expect("cloning revcomp dotplot action");

    area.open_construct_reasoning_dotplot_action(&action)
        .expect("open reasoning-guided dotplot");

    assert!(area.show_dotplot_window);
    assert_eq!(area.primary_map_mode, PrimaryMapMode::Standard);
    assert_eq!(area.dotplot_ui.mode, DotplotMode::SelfReverseComplement);
    assert!(!area.dotplot_ui.dotplot_id.trim().is_empty());
    let view = area
        .dotplot_cached_view
        .as_ref()
        .expect("cached reasoning-guided dotplot");
    let focus_midpoint_0based = action.focus_start_0based.saturating_add(
        action
            .focus_end_0based_exclusive
            .saturating_sub(action.focus_start_0based)
            / 2,
    );
    assert!(view.span_start_0based <= focus_midpoint_0based);
    assert!(view.span_end_0based > focus_midpoint_0based);
    let citation = view
        .inspection_provenance
        .as_ref()
        .expect("reasoning-guided dotplot citation");
    assert_eq!(
        citation.status,
        crate::engine::DotplotInspectionProvenanceStatus::Pass
    );
    assert_eq!(citation.graph_id, graph.graph_id);
    assert_eq!(citation.action_id, action.action_id);
    assert_eq!(citation.rationale, action.rationale);
    assert_eq!(citation.driving_evidence_ids, action.driving_evidence_ids);
}

#[test]
fn construct_reasoning_dotplot_action_rejects_stale_graph_snapshot() {
    let sequence = format!(
        "{}{}{}{}{}",
        "ACGT".repeat(12),
        "AAAAAAAAAAAAAA",
        "ATATATATATATATATATAT",
        "GATTACAGATTACCCGGGGATTACAGATTA",
        "GCGTACGCTATTTTTAGCGTACGC"
    );
    let dna = DNAsequence::from_sequence(&sequence).expect("sequence");
    let mut state = ProjectState::default();
    state
        .sequences
        .insert("seq_reasoning_stale".to_string(), dna.clone());
    let mut engine = GentleEngine::from_state(state);
    let graph = engine
        .build_construct_reasoning_graph("seq_reasoning_stale", None, None)
        .expect("graph");
    let action = graph
        .inspection_actions
        .first()
        .cloned()
        .expect("inspection action");
    let engine = Arc::new(RwLock::new(engine));
    let mut area = MainAreaDna::new(
        dna,
        Some("seq_reasoning_stale".to_string()),
        Some(engine.clone()),
    );
    area.focused_construct_reasoning_graph_id = Some(graph.graph_id.clone());
    engine
        .write()
        .expect("engine write")
        .state_mut()
        .sequences
        .get_mut("seq_reasoning_stale")
        .expect("sequence")
        .features_mut()
        .push(gb_io::seq::Feature {
            kind: "misc_feature".into(),
            location: gb_io::seq::Location::simple_range(0, 4),
            qualifiers: vec![],
        });

    let error = area
        .open_construct_reasoning_dotplot_action(&action)
        .expect_err("stale graph action should be blocked");
    assert!(error.contains("stale") && error.contains("refresh"));
    assert!(!area.show_dotplot_window);
}

#[test]
fn construct_reasoning_action_details_show_all_repeat_family_provenance() {
    let action = ConstructReasoningInspectionAction {
        repeat_family_provenances: vec![
            crate::engine::ConstructReasoningRepeatFamilyProvenance {
                source_kind: "ucsc_rmsk".to_string(),
                repeat_name: Some("AluY".to_string()),
                repeat_class: Some("SINE".to_string()),
                repeat_family: Some("Alu".to_string()),
                family_name: Some("Alu".to_string()),
                agreement: crate::engine::ConstructReasoningRepeatFamilyAgreement::Family,
                confidence: Some(0.95),
                ..crate::engine::ConstructReasoningRepeatFamilyProvenance::default()
            },
            crate::engine::ConstructReasoningRepeatFamilyProvenance {
                source_kind: "ucsc_rmsk".to_string(),
                repeat_name: Some("L1PA2".to_string()),
                repeat_class: Some("LINE".to_string()),
                repeat_family: Some("L1".to_string()),
                family_name: Some("L1".to_string()),
                agreement:
                    crate::engine::ConstructReasoningRepeatFamilyAgreement::CuratedAnnotation,
                confidence: Some(0.8),
                ..crate::engine::ConstructReasoningRepeatFamilyProvenance::default()
            },
        ],
        ..ConstructReasoningInspectionAction::default()
    };

    let lines = MainAreaDna::construct_reasoning_dotplot_action_detail_lines(&[action]);
    let provenance_lines = lines
        .iter()
        .filter(|line| line.starts_with("inspection_action_repeat_family:"))
        .collect::<Vec<_>>();
    assert_eq!(provenance_lines.len(), 2);
    assert!(provenance_lines.iter().any(|line| {
        line.contains("repeat_family=Alu")
            && line.contains("agreement=family")
            && line.contains("confidence=0.95")
    }));
    assert!(provenance_lines.iter().any(|line| {
        line.contains("repeat_family=L1")
            && line.contains("agreement=curated_annotation")
            && line.contains("confidence=0.80")
    }));
}

#[test]
fn construct_reasoning_action_provenance_prefers_plural_and_falls_back_to_legacy() {
    let legacy = crate::engine::ConstructReasoningRepeatFamilyProvenance {
        source_kind: "legacy".to_string(),
        family_name: Some("Legacy family".to_string()),
        ..crate::engine::ConstructReasoningRepeatFamilyProvenance::default()
    };
    let plural = crate::engine::ConstructReasoningRepeatFamilyProvenance {
        source_kind: "plural".to_string(),
        family_name: Some("Current family".to_string()),
        ..crate::engine::ConstructReasoningRepeatFamilyProvenance::default()
    };
    let action = ConstructReasoningInspectionAction {
        repeat_family_provenance: Some(legacy.clone()),
        repeat_family_provenances: vec![plural.clone()],
        ..ConstructReasoningInspectionAction::default()
    };

    let preferred = MainAreaDna::construct_reasoning_repeat_family_provenances(&action);
    assert_eq!(preferred, vec![&plural]);

    let legacy_only = ConstructReasoningInspectionAction {
        repeat_family_provenance: Some(legacy.clone()),
        ..ConstructReasoningInspectionAction::default()
    };
    let fallback = MainAreaDna::construct_reasoning_repeat_family_provenances(&legacy_only);
    assert_eq!(fallback, vec![&legacy]);
}

#[test]
fn construct_reasoning_task_severity_pane_omits_absent_optional_fields() {
    let severity = crate::engine::ConstructReasoningTaskSeverity::default();

    let fields = MainAreaDna::construct_reasoning_task_severity_pane_fields(&severity);
    let labels = fields.iter().map(|(label, _)| *label).collect::<Vec<_>>();

    assert!(!labels.contains(&"Effective score"));
    assert!(!labels.contains(&"Base score"));
    assert!(!labels.contains(&"Objective adjustment"));
    assert!(!labels.contains(&"Base severity"));
    assert!(!labels.contains(&"Rationale"));
    assert!(fields.iter().all(|(_, value)| !value.contains("None")));
}

#[test]
fn construct_reasoning_stale_snapshot_disables_inspection_actions() {
    assert!(!MainAreaDna::construct_reasoning_actions_enabled(
        crate::engine::ConstructReasoningGraphFreshness::Stale
    ));
    assert!(MainAreaDna::construct_reasoning_actions_enabled(
        crate::engine::ConstructReasoningGraphFreshness::Current
    ));
    assert!(MainAreaDna::construct_reasoning_actions_enabled(
        crate::engine::ConstructReasoningGraphFreshness::Unknown
    ));
}

#[test]
fn focus_construct_reasoning_graph_prefers_requested_graph() {
    let dna = DNAsequence::from_sequence("ATGCGTATGCGTATGCGTATGCGT").expect("sequence");
    let mut state = ProjectState::default();
    state
        .sequences
        .insert("seq_reasoning_focus".to_string(), dna.clone());
    let mut engine = GentleEngine::from_state(state);
    let objective_one = engine
        .upsert_construct_objective(crate::engine::ConstructObjective {
            objective_id: "obj_reasoning_one".to_string(),
            title: "Reasoning One".to_string(),
            goal: "Inspect first graph".to_string(),
            ..crate::engine::ConstructObjective::default()
        })
        .expect("objective one");
    let objective_two = engine
        .upsert_construct_objective(crate::engine::ConstructObjective {
            objective_id: "obj_reasoning_two".to_string(),
            title: "Reasoning Two".to_string(),
            goal: "Inspect second graph".to_string(),
            ..crate::engine::ConstructObjective::default()
        })
        .expect("objective two");
    engine
        .build_construct_reasoning_graph(
            "seq_reasoning_focus",
            Some(&objective_one.objective_id),
            Some("graph_reasoning_one"),
        )
        .expect("build graph one");
    engine
        .build_construct_reasoning_graph(
            "seq_reasoning_focus",
            Some(&objective_two.objective_id),
            Some("graph_reasoning_two"),
        )
        .expect("build graph two");
    let engine = Arc::new(RwLock::new(engine));
    let mut area = MainAreaDna::new(dna, Some("seq_reasoning_focus".to_string()), Some(engine));

    area.focus_construct_reasoning_graph("graph_reasoning_one");
    area.refresh_description_cache();

    let reasoning = area
        .description_cache_construct_reasoning
        .as_ref()
        .expect("construct reasoning cache");
    assert_eq!(reasoning.graph_id, "graph_reasoning_one");
    assert_eq!(reasoning.objective_title, "Reasoning One");

    area.focus_construct_reasoning_graph("graph_reasoning_two");
    area.refresh_description_cache();

    let reasoning = area
        .description_cache_construct_reasoning
        .as_ref()
        .expect("construct reasoning cache");
    assert_eq!(reasoning.graph_id, "graph_reasoning_two");
    assert_eq!(reasoning.objective_title, "Reasoning Two");
}

#[test]
fn set_construct_reasoning_annotation_candidate_status_refreshes_overlay_and_details() {
    let mut dna = DNAsequence::from_sequence("ATGCGTATGCGT").expect("sequence");
    dna.features_mut().push(Feature {
        kind: "exon".into(),
        location: Location::simple_range(2, 10),
        qualifiers: vec![
            ("label".into(), Some("Confirmed exon".to_string())),
            ("evidence".into(), Some("supported by cDNA".to_string())),
        ],
    });
    dna.update_computed_features();

    let mut state = ProjectState::default();
    state
        .sequences
        .insert("seq_reasoning_status".to_string(), dna.clone());
    let mut engine = GentleEngine::from_state(state);
    let graph = engine
        .build_construct_reasoning_graph(
            "seq_reasoning_status",
            None,
            Some("graph_reasoning_status"),
        )
        .expect("build graph");
    let candidate = graph
        .annotation_candidates
        .iter()
        .find(|candidate| candidate.role == ConstructRole::Exon)
        .expect("annotation candidate");
    let engine = Arc::new(RwLock::new(engine));
    let mut area = MainAreaDna::new(dna, Some("seq_reasoning_status".to_string()), Some(engine));

    area.focus_construct_reasoning_graph("graph_reasoning_status");
    area.map_dna
        .select_reasoning_evidence(Some(candidate.evidence_id.clone()));
    area.refresh_description_cache();

    area.set_construct_reasoning_annotation_candidate_status(
        "graph_reasoning_status",
        &candidate.annotation_id,
        EditableStatus::Accepted,
    );

    let (_, span) = area
        .find_construct_reasoning_span(&candidate.evidence_id)
        .expect("updated reasoning span");
    assert_eq!(span.editable_status, EditableStatus::Accepted);
    assert!(
        area.description_cache_details
            .iter()
            .any(|line| line.contains("editable_status: accepted"))
    );
    let reasoning = area
        .description_cache_construct_reasoning
        .as_ref()
        .expect("construct reasoning cache");
    assert!(reasoning.annotation_entries.iter().any(|entry| {
        entry.annotation_id.as_deref() == Some(candidate.annotation_id.as_str())
            && entry
                .detail_lines
                .iter()
                .any(|line| line.contains("status: accepted"))
    }));
}

#[test]
fn write_back_construct_reasoning_annotation_candidate_refreshes_sequence_and_status() {
    let mut dna = DNAsequence::from_sequence(&"A".repeat(6001)).expect("sequence");
    dna.features_mut().push(Feature {
        kind: "mRNA".into(),
        location: Location::Complement(Box::new(Location::simple_range(2000, 2613))),
        qualifiers: vec![
            ("gene".into(), Some("VKORC1".to_string())),
            ("transcript_id".into(), Some("ENSTVKORC1".to_string())),
            ("label".into(), Some("VKORC1-201".to_string())),
        ],
    });
    dna.update_computed_features();

    let mut state = ProjectState::default();
    state
        .sequences
        .insert("seq_reasoning_writeback".to_string(), dna.clone());
    let mut engine = GentleEngine::from_state(state);
    let graph = engine
        .build_construct_reasoning_graph(
            "seq_reasoning_writeback",
            None,
            Some("graph_reasoning_writeback"),
        )
        .expect("build graph");
    let candidate = graph
        .annotation_candidates
        .iter()
        .find(|candidate| candidate.role == ConstructRole::Promoter)
        .cloned()
        .expect("generated promoter annotation candidate");
    engine
        .set_construct_reasoning_annotation_candidate_status(
            &graph.graph_id,
            &candidate.annotation_id,
            EditableStatus::Accepted,
        )
        .expect("accept annotation candidate");
    let engine = Arc::new(RwLock::new(engine));
    let mut area = MainAreaDna::new(
        dna,
        Some("seq_reasoning_writeback".to_string()),
        Some(engine.clone()),
    );

    area.focus_construct_reasoning_graph("graph_reasoning_writeback");
    area.refresh_description_cache();
    area.write_back_construct_reasoning_annotation_candidate(
        "graph_reasoning_writeback",
        &candidate.annotation_id,
    );

    let stored_dna = engine
        .read()
        .expect("engine")
        .state()
        .sequences
        .get("seq_reasoning_writeback")
        .cloned()
        .expect("stored sequence");
    assert!(stored_dna.features().iter().any(|feature| {
        feature
            .qualifier_values("construct_reasoning_annotation_id")
            .any(|value| value == candidate.annotation_id.as_str())
    }));
    assert!(area.op_status.contains("Wrote back annotation candidate"));
    let reasoning = area
        .description_cache_construct_reasoning
        .as_ref()
        .expect("construct reasoning cache");
    assert!(reasoning.annotation_entries.iter().any(|entry| {
        entry
            .detail_lines
            .iter()
            .any(|line| line.contains("status: accepted"))
    }));
}

#[test]
fn sync_from_engine_display_does_not_rebuild_construct_reasoning_overlay_each_frame() {
    let dna = DNAsequence::from_sequence("ATGCGTATGCGTATGCGTATGCGT").expect("sequence");
    let mut state = ProjectState::default();
    state
        .sequences
        .insert("seq_reasoning_sync".to_string(), dna.clone());
    let engine = Arc::new(RwLock::new(GentleEngine::from_state(state)));
    engine
        .write()
        .expect("engine")
        .refresh_construct_reasoning_graph_for_seq_id("seq_reasoning_sync")
        .expect("explicit reasoning graph build");
    let mut area = MainAreaDna::new(
        dna,
        Some("seq_reasoning_sync".to_string()),
        Some(engine.clone()),
    );

    let initial_generated_at = engine
        .read()
        .expect("engine")
        .construct_reasoning_graph_for_seq_id("seq_reasoning_sync")
        .expect("explicit graph projected during initial sync")
        .generated_at_unix_ms;
    std::thread::sleep(Duration::from_millis(2));

    area.sync_from_engine_display();

    let repeated_generated_at = engine
        .read()
        .expect("engine")
        .construct_reasoning_graph_for_seq_id("seq_reasoning_sync")
        .expect("graph still present")
        .generated_at_unix_ms;

    assert_eq!(
        repeated_generated_at, initial_generated_at,
        "ordinary repaint sync should reuse the current construct-reasoning overlay instead of rebuilding it"
    );
}

#[test]
fn sync_from_engine_display_reuses_unchanged_key_and_honors_forced_refreshes() {
    let dna = DNAsequence::from_sequence("ATGCGTATGCGT").expect("sequence");
    let mut state = ProjectState::default();
    state.sequences.insert("seq_sync".to_string(), dna.clone());
    let engine = Arc::new(RwLock::new(GentleEngine::from_state(state)));
    let mut area = MainAreaDna::new(dna, Some("seq_sync".to_string()), Some(engine));

    assert_eq!(area.engine_display_sync_apply_count, 1);
    assert_eq!(area.engine_display_sync_cache_misses, 1);
    let initial_hits = area.engine_display_sync_cache_hits;

    area.sync_from_engine_display();
    area.sync_from_engine_display();

    assert_eq!(area.engine_display_sync_apply_count, 1);
    assert_eq!(area.engine_display_sync_cache_misses, 1);
    assert_eq!(area.engine_display_sync_cache_hits, initial_hits + 2);

    area.refresh_from_engine_settings();
    assert_eq!(area.engine_display_sync_apply_count, 2);
    assert_eq!(area.engine_display_sync_cache_misses, 2);

    let replacement = DNAsequence::from_sequence("ATGCGTATGCGT").expect("replacement");
    area.replace_active_dna(replacement, false);
    assert!(area.engine_display_sync_key.is_none());
    area.sync_from_engine_display();
    assert_eq!(area.engine_display_sync_apply_count, 3);
    assert_eq!(area.engine_display_sync_cache_misses, 3);
}

#[test]
fn sync_from_engine_display_key_covers_display_structure_features_and_presentation() {
    let dna = DNAsequence::from_sequence("ATGCGTATGCGTATGCGTATGCGT").expect("sequence");
    let mut state = ProjectState::default();
    state.sequences.insert("seq_sync".to_string(), dna.clone());
    let engine = Arc::new(RwLock::new(GentleEngine::from_state(state)));
    let mut area = MainAreaDna::new(dna, Some("seq_sync".to_string()), Some(engine.clone()));
    let mut expected_apply_count = area.engine_display_sync_apply_count;

    let next_show_tfbs = !engine.read().expect("engine").state().display.show_tfbs;
    {
        let mut guard = engine.write().expect("engine");
        let display = guard.display_state_mut();
        display.show_tfbs = next_show_tfbs;
        display.linear_view_start_bp = 4;
        display.linear_view_span_bp = 8;
    }
    area.sync_from_engine_display();
    expected_apply_count += 1;
    assert_eq!(area.engine_display_sync_apply_count, expected_apply_count);
    assert_eq!(
        area.dna_display.read().expect("display").show_tfbs(),
        next_show_tfbs
    );
    assert_eq!(area.current_linear_viewport(), (4, 8, 24));

    area.dna
        .write()
        .expect("DNA")
        .features_mut()
        .push(make_feature("gene", vec![("gene", "SYNC1")]));
    area.sync_from_engine_display();
    expected_apply_count += 1;
    assert_eq!(area.engine_display_sync_apply_count, expected_apply_count);
    assert!(
        area.dna_display
            .read()
            .expect("display")
            .suppress_cds_features_for_gene_annotations()
    );

    engine.write().expect("engine").state_mut().metadata.insert(
        "provenance".to_string(),
        json!({
            "genome_extractions": [{
                "seq_id": "seq_sync",
                "genome_id": "synthetic_genome",
                "chromosome": "chrSynthetic",
                "start_1based": 1,
                "end_1based": 24,
                "recorded_at_unix_ms": 1
            }]
        }),
    );
    area.sync_from_engine_display();
    expected_apply_count += 1;
    assert_eq!(area.engine_display_sync_apply_count, expected_apply_count);
    assert!(
        area.dna_display
            .read()
            .expect("display")
            .suppress_open_reading_frames_for_genome_anchor()
    );

    area.dna.write().expect("DNA").set_circular(true);
    area.sync_from_engine_display();
    expected_apply_count += 1;
    assert_eq!(area.engine_display_sync_apply_count, expected_apply_count);

    area.dna_presentation_mode = DnaPresentationMode::Cdna;
    area.sync_from_engine_display();
    expected_apply_count += 1;
    assert_eq!(area.engine_display_sync_apply_count, expected_apply_count);
    assert!(
        !area
            .dna_display
            .read()
            .expect("display")
            .show_contextual_transcript_features()
    );

    area.show_all_contextual_transcripts = true;
    area.sync_from_engine_display();
    expected_apply_count += 1;
    assert_eq!(area.engine_display_sync_apply_count, expected_apply_count);
    assert!(
        area.dna_display
            .read()
            .expect("display")
            .show_contextual_transcript_features()
    );

    area.enable_compact_lane_layout();
    area.sync_from_engine_display();
    expected_apply_count += 1;
    assert_eq!(area.engine_display_sync_apply_count, expected_apply_count);
    assert!(!area.show_sequence);
    assert!(area.show_map);
}

#[test]
fn refresh_description_cache_includes_variant_reasoning_context() {
    let mut dna = DNAsequence::from_sequence("ATGGAATTTACGTACGT").expect("sequence");
    dna.features_mut().push(Feature {
        kind: "transcript".into(),
        location: Location::simple_range(0, 9),
        qualifiers: vec![("label".into(), Some("Demo transcript".to_string()))],
    });
    dna.features_mut().push(Feature {
        kind: "CDS".into(),
        location: Location::simple_range(0, 9),
        qualifiers: vec![("label".into(), Some("Demo CDS".to_string()))],
    });
    dna.features_mut().push(Feature {
        kind: "variation".into(),
        location: Location::simple_range(3, 4),
        qualifiers: vec![
            ("label".into(), Some("rsGui".to_string())),
            (
                "gentle_generated".into(),
                Some("genome_vcf_track".to_string()),
            ),
            ("vcf_ref".into(), Some("G".to_string())),
            ("vcf_alt".into(), Some("A".to_string())),
        ],
    });
    dna.update_computed_features();

    let mut state = ProjectState::default();
    state
        .sequences
        .insert("seq_reasoning_variant".to_string(), dna.clone());
    let mut engine = GentleEngine::from_state(state);
    engine
        .build_construct_reasoning_graph("seq_reasoning_variant", None, None)
        .expect("build graph");
    let engine = Arc::new(RwLock::new(engine));
    let mut area = MainAreaDna::new(dna, Some("seq_reasoning_variant".to_string()), Some(engine));

    area.refresh_description_cache();

    let reasoning = area
        .description_cache_construct_reasoning
        .as_ref()
        .expect("construct reasoning cache");
    assert!(reasoning.fact_entries.iter().any(|entry| {
        entry.title == "Variant effect candidates derived"
            && entry
                .detail_lines
                .iter()
                .any(|line| line.contains("coding_variant_candidate"))
            && entry
                .detail_lines
                .iter()
                .any(|line| line.contains("transcript_context"))
    }));
    assert!(reasoning.fact_entries.iter().any(|entry| {
        entry.title == "Promoter-design assays suggested"
            && entry
                .detail_lines
                .iter()
                .any(|line| line.contains("allele_paired_expression_compare"))
            && entry
                .detail_lines
                .iter()
                .any(|line| line.contains("per_variant"))
    }));
}

#[test]
fn splicing_expert_intent_reuses_inspection_and_closes_only_bound_feature() {
    use crate::engine_shell::UiIntentAction;
    // Hand-crafted transcript geometry; no biological performance claim.
    for reverse in [false, true] {
        let mut dna = DNAsequence::from_sequence(&"ACGT".repeat(10)).unwrap();
        let location = Location::Join(vec![
            Location::simple_range(2, 8),
            Location::simple_range(12, 20),
        ]);
        dna.features_mut().push(Feature {
            kind: "mRNA".into(),
            location: if reverse {
                Location::Complement(Box::new(location))
            } else {
                location
            },
            qualifiers: vec![
                ("gene".into(), Some("SYNTHETIC".into())),
                ("transcript_id".into(), Some("TX1".into())),
            ],
        });
        let mut state = ProjectState::default();
        state.sequences.insert("locus".into(), dna.clone());
        let engine = Arc::new(RwLock::new(GentleEngine::from_state(state)));
        let mut area = MainAreaDna::new(dna, Some("locus".into()), Some(engine.clone()));
        // Viewer initialization populates the reasoning cache; expert intents must not change it.
        let before = serde_json::to_value(engine.read().unwrap().state()).unwrap();
        area.apply_splicing_expert_intent(UiIntentAction::Open, 0)
            .unwrap();
        let view = area.splicing_expert_window_view.clone().unwrap();
        assert_eq!(view.strand, if reverse { "-" } else { "+" });
        area.splicing_locus_status = "Keep reviewed evidence".into();
        for action in [UiIntentAction::Open, UiIntentAction::Focus] {
            area.apply_splicing_expert_intent(action, 0).unwrap();
            assert!(Arc::ptr_eq(
                &view,
                area.splicing_expert_window_view.as_ref().unwrap()
            ));
            assert_eq!(area.splicing_locus_status, "Keep reviewed evidence");
        }
        assert!(
            area.apply_splicing_expert_intent(UiIntentAction::Open, 999)
                .is_err()
        );
        area.apply_splicing_expert_intent(UiIntentAction::Close, 999)
            .unwrap();
        assert!(area.show_splicing_expert_window);
        area.apply_splicing_expert_intent(UiIntentAction::Close, 0)
            .unwrap();
        assert!(!area.show_splicing_expert_window);
        assert!(!area.splicing_expert_window_focus_requested);
        assert_eq!(
            serde_json::to_value(engine.read().unwrap().state()).unwrap(),
            before
        );
    }
}

#[test]
fn open_splicing_expert_for_feature_opens_window_on_explicit_request() {
    let mut dna =
        DNAsequence::from_sequence("AAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAA").expect("sequence");
    dna.features_mut().push(Feature {
        kind: "mRNA".into(),
        location: Location::Join(vec![
            Location::simple_range(2, 8),
            Location::simple_range(12, 20),
            Location::simple_range(26, 34),
        ]),
        qualifiers: vec![
            ("gene".into(), Some("GENE1".to_string())),
            ("transcript_id".into(), Some("NM_TEST_1".to_string())),
            ("label".into(), Some("NM_TEST_1".to_string())),
        ],
    });
    let mut state = ProjectState::default();
    state.sequences.insert("seq_gene".to_string(), dna.clone());
    let engine = Arc::new(RwLock::new(GentleEngine::from_state(state)));
    let mut area = MainAreaDna::new(dna, Some("seq_gene".to_string()), Some(engine));

    let opened = area.open_splicing_expert_for_feature(0, "test");

    assert!(opened);
    assert!(area.show_splicing_expert_window);
    assert!(area.splicing_expert_window_pending_initial_render);
    assert_eq!(area.splicing_expert_window_feature_id, Some(0));
}

#[test]
fn open_splicing_expert_window_marks_initial_render_pending() {
    let dna = DNAsequence::from_sequence("ACGT").expect("sequence");
    let mut area = MainAreaDna::new(dna, Some("seq1".to_string()), None);
    let view = SplicingExpertView {
        seq_id: "seq1".to_string(),
        target_feature_id: 17,
        scope: SplicingScopePreset::AllOverlappingAnyStrand,
        group_label: "TP73".to_string(),
        strand: "+".to_string(),
        region_start_1based: 1,
        region_end_1based: 4,
        transcript_count: 0,
        unique_exon_count: 0,
        instruction: String::new(),
        presentation_fingerprint_sha256: String::new(),
        transcripts: vec![],
        unique_exons: vec![],
        matrix_rows: vec![],
        boundaries: vec![],
        intron_signals: vec![],
        junctions: vec![],
        events: vec![],
    };

    area.open_splicing_expert_window_for_view(&view);

    assert!(area.show_splicing_expert_window);
    assert!(area.splicing_expert_window_pending_initial_render);
    assert_eq!(area.splicing_expert_window_feature_id, Some(17));
}

#[test]
fn tooltip_help_splicing_expert_window_mentions_transcripts_and_rna_reads() {
    let help = MainAreaDna::splicing_expert_window_help_text();
    assert!(help.contains("transcript"));
    assert!(help.contains("primer/qPCR"));
    assert!(help.contains("RNA-read evidence"));
    assert!(help.contains("junction-spanning array probe"));
}

#[test]
fn tooltip_help_nanopore_cdna_panel_mentions_two_phase_report_flow() {
    let help = MainAreaDna::splicing_nanopore_cdna_panel_help_text();
    assert!(help.contains("two-phase"));
    assert!(help.contains("shared across mapping profiles"));
    assert!(help.contains("InterpretRnaReads"));
    assert!(help.contains("AlignRnaReadReport"));
    assert!(help.contains("Report ID"));
    assert!(help.contains("whole-genome mapper"));
}

#[test]
fn rna_read_mapping_labels_are_profile_generic() {
    assert_eq!(
        MainAreaDna::rna_read_mapping_parameter_section_title(),
        "RNA-read mapping parameters"
    );
    assert_eq!(
        MainAreaDna::rna_read_mapping_run_button_label(),
        "Run RNA-read interpretation"
    );
    assert!(!MainAreaDna::rna_read_mapping_parameter_section_title().contains("Nanopore"));
    assert!(!MainAreaDna::rna_read_mapping_run_button_label().contains("Nanopore"));
}

#[test]
fn default_rna_align_selection_prefers_seed_passed_rows() {
    assert_eq!(
        super::default_rna_align_selection(),
        RnaReadHitSelection::SeedPassed
    );
    assert_eq!(
        super::RnaReadInterpretOpsUiState::default().align_phase_selection,
        RnaReadHitSelection::SeedPassed
    );
}

#[test]
fn rna_read_align_selection_ui_labels_are_distinct_and_explicit() {
    assert_eq!(
        super::MainAreaDna::rna_read_align_selection_ui_label(RnaReadHitSelection::SeedPassed),
        "seed_passed"
    );
    assert_eq!(
        super::MainAreaDna::rna_read_align_selection_ui_label(RnaReadHitSelection::All),
        "all retained"
    );
    assert_eq!(
        super::MainAreaDna::rna_read_align_selection_ui_label(RnaReadHitSelection::Aligned),
        "already_aligned"
    );
}

#[test]
fn rna_read_progress_eta_text_reports_remaining_time_for_known_working_set() {
    assert_eq!(
        super::MainAreaDna::format_rna_read_progress_eta(25, 100, 10.0).as_deref(),
        Some("ETA: 30s")
    );
    assert_eq!(
        super::MainAreaDna::format_rna_read_progress_eta(0, 100, 10.0),
        None
    );
    assert_eq!(
        super::MainAreaDna::format_rna_read_progress_eta(100, 100, 10.0),
        Some("ETA: 0s".to_string())
    );
}

#[test]
fn feature_location_editor_uses_shared_preview_operation() {
    let mut dna = DNAsequence::from_sequence(&"A".repeat(50)).expect("sequence");
    dna.features_mut().push(Feature {
        kind: "gene".into(),
        location: Location::simple_range(5, 20),
        qualifiers: vec![("gene".into(), Some("TEST".to_string()))],
    });
    let mut state = ProjectState::default();
    state.sequences.insert("seq".to_string(), dna.clone());
    let engine = Arc::new(RwLock::new(GentleEngine::from_state(state)));
    let mut area = MainAreaDna::new(dna, Some("seq".to_string()), Some(engine));
    area.focus_feature_location_editor(Some(0));
    assert!(area.feature_location_editor_is_open());
    assert_eq!(
        area.feature_location_editor_ui.selected_feature_index,
        Some(0)
    );
    assert_eq!(area.feature_location_editor_ui.start_1based, "6");
    area.feature_location_editor_ui.start_1based = "7".to_string();
    area.feature_location_editor_ui.end_1based_inclusive = "24".to_string();
    area.run_feature_location_preview();
    let preview = area
        .feature_location_editor_ui
        .preview
        .as_ref()
        .expect("preview");
    assert_eq!(preview.after.start_1based, 7);
    assert_eq!(preview.after.end_1based_inclusive, 24);
}

#[test]
fn feature_location_editor_selects_compound_segments_and_invalidates_preview() {
    let mut dna = DNAsequence::from_sequence(&"A".repeat(80)).expect("sequence");
    dna.features_mut().push(Feature {
        kind: "mRNA".into(),
        location: Location::Complement(Box::new(Location::Join(vec![
            Location::simple_range(5, 20),
            Location::simple_range(30, 45),
        ]))),
        qualifiers: vec![("transcript_id".into(), Some("TX1".to_string()))],
    });
    let mut state = ProjectState::default();
    state.sequences.insert("seq".to_string(), dna.clone());
    let engine = Arc::new(RwLock::new(GentleEngine::from_state(state)));
    let mut area = MainAreaDna::new(dna, Some("seq".to_string()), Some(engine));
    area.focus_feature_location_editor(Some(0));
    assert_eq!(
        area.feature_location_editor_ui.selected_segment_index,
        Some(0)
    );
    assert_eq!(area.feature_location_editor_ui.segment_options.len(), 2);
    assert!(
        area.feature_location_editor_ui.segment_options[0]
            .label
            .contains("biological 2")
    );
    area.run_feature_location_preview();
    assert!(
        area.feature_location_editor_ui.preview.is_some(),
        "first segment preview"
    );

    area.select_feature_location_editor_segment(1);
    assert!(area.feature_location_editor_ui.preview.is_none());
    assert_eq!(
        area.feature_location_editor_ui.selected_segment_index,
        Some(1)
    );
    assert_eq!(area.feature_location_editor_ui.start_1based, "31");
    area.run_feature_location_preview();
    let preview = area
        .feature_location_editor_ui
        .preview
        .as_ref()
        .expect("second segment preview");
    assert_eq!(
        preview
            .compound_context
            .as_ref()
            .expect("context")
            .biological_segment_number,
        1
    );
}

#[test]
fn feature_editor_create_mode_uses_shared_preview_apply_and_preserves_qualifiers() {
    let dna = DNAsequence::from_sequence(&"A".repeat(50)).expect("sequence");
    let mut state = ProjectState::default();
    state.sequences.insert("seq".to_string(), dna.clone());
    let engine = Arc::new(RwLock::new(GentleEngine::from_state(state)));
    let mut area = MainAreaDna::new(dna, Some("seq".to_string()), Some(engine.clone()));
    area.focus_feature_record_create_editor(Some((9, 20)));
    assert!(area.feature_location_editor_is_open());
    assert_eq!(
        area.feature_location_editor_ui.record.mode,
        FeatureEditorMode::Create
    );
    area.feature_location_editor_ui.record.create_feature_kind = "exon".to_string();
    area.feature_location_editor_ui.record.create_strand = FeatureLocationEditStrand::Reverse;
    area.feature_location_editor_ui.record.create_qualifiers = vec![
        FeatureRecordQualifierUiRow {
            key: "gene".to_string(),
            value: "TEST".to_string(),
            has_value: true,
        },
        FeatureRecordQualifierUiRow {
            key: "pseudo".to_string(),
            value: String::new(),
            has_value: false,
        },
    ];
    area.run_feature_record_preview();
    let preview = area
        .feature_location_editor_ui
        .record
        .preview
        .as_ref()
        .expect("preview");
    assert!(matches!(
        preview.outcome,
        FeatureRecordCurationOutcome::Create {
            created_feature_index: None,
            ..
        }
    ));
    assert!(
        engine.read().expect("engine").state().sequences["seq"]
            .features()
            .is_empty()
    );

    area.run_feature_record_apply();
    let guard = engine.read().expect("engine");
    let created = &guard.state().sequences["seq"].features()[0];
    assert_eq!(
        created.location,
        Location::Complement(Box::new(Location::simple_range(9, 20)))
    );
    assert_eq!(
        created.qualifiers,
        vec![
            ("gene".into(), Some("TEST".to_string())),
            ("pseudo".into(), None),
        ]
    );
}

#[test]
fn feature_editor_delete_mode_accepts_compound_feature_and_invalidates_preview() {
    let mut dna = DNAsequence::from_sequence(&"A".repeat(50)).expect("sequence");
    dna.features_mut().push(Feature {
        kind: "mRNA".into(),
        location: Location::Join(vec![
            Location::simple_range(5, 15),
            Location::simple_range(25, 35),
        ]),
        qualifiers: vec![("transcript_id".into(), Some("TX1".to_string()))],
    });
    let mut state = ProjectState::default();
    state.sequences.insert("seq".to_string(), dna.clone());
    let engine = Arc::new(RwLock::new(GentleEngine::from_state(state)));
    let mut area = MainAreaDna::new(dna, Some("seq".to_string()), Some(engine.clone()));
    area.focus_feature_record_delete_editor(Some(0));
    assert_eq!(
        area.feature_location_editor_ui.record.mode,
        FeatureEditorMode::Delete
    );
    area.run_feature_record_preview();
    assert!(area.feature_location_editor_ui.record.preview.is_some());
    area.feature_location_editor_ui.record.delete_feature_index = None;
    area.invalidate_feature_record_preview();
    assert!(area.feature_location_editor_ui.record.preview.is_none());
    area.feature_location_editor_ui.record.delete_feature_index = Some(0);
    area.run_feature_record_preview();
    area.run_feature_record_apply();
    assert!(
        engine.read().expect("engine").state().sequences["seq"]
            .features()
            .is_empty()
    );
}

#[test]
fn feature_editor_split_and_merge_modes_use_shared_preview_apply_contract() {
    let mut dna = DNAsequence::from_sequence(&"A".repeat(50)).expect("sequence");
    dna.features_mut().push(Feature {
        kind: "exon".into(),
        location: Location::simple_range(5, 25),
        qualifiers: vec![("gene".into(), Some("TEST".to_string()))],
    });
    let mut state = ProjectState::default();
    state.sequences.insert("seq".to_string(), dna.clone());
    let engine = Arc::new(RwLock::new(GentleEngine::from_state(state)));
    let mut area = MainAreaDna::new(dna, Some("seq".to_string()), Some(engine.clone()));

    area.feature_location_editor_ui.record.mode = FeatureEditorMode::Split;
    area.feature_location_editor_ui.record.split_feature_index = Some(0);
    area.feature_location_editor_ui.record.split_before_1based = "16".to_string();
    area.run_feature_record_preview();
    assert!(matches!(
        area.feature_location_editor_ui
            .record
            .preview
            .as_ref()
            .map(|preview| &preview.outcome),
        Some(FeatureRecordCurationOutcome::Split {
            resulting_feature_indices: [0, 1],
            ..
        })
    ));
    area.run_feature_record_apply();
    assert_eq!(
        engine.read().expect("engine").state().sequences["seq"]
            .features()
            .len(),
        2
    );

    area.feature_location_editor_ui.record.mode = FeatureEditorMode::Merge;
    area.feature_location_editor_ui
        .record
        .merge_first_feature_index = Some(0);
    area.feature_location_editor_ui
        .record
        .merge_second_feature_index = Some(1);
    area.run_feature_record_preview();
    assert!(matches!(
        area.feature_location_editor_ui
            .record
            .preview
            .as_ref()
            .map(|preview| &preview.outcome),
        Some(FeatureRecordCurationOutcome::Merge {
            resulting_feature_index: 0,
            ..
        })
    ));
    area.run_feature_record_apply();
    let guard = engine.read().expect("engine");
    assert_eq!(guard.state().sequences["seq"].features().len(), 1);
    assert_eq!(
        guard.state().sequences["seq"].features()[0].location,
        Location::simple_range(5, 25)
    );
}

#[cfg(test)]
mod embedded_scope_tests {
    use super::MainAreaDna;
    use crate::dna_sequence::DNAsequence;

    #[test]
    fn panel_scope_key_uses_window_scope_id_when_present() {
        let dna = DNAsequence::from_sequence("ACGT").expect("valid DNA");
        let mut area = MainAreaDna::new(dna, Some("seq1".to_string()), None);
        assert_eq!(area.panel_scope_key(), "seq1");
        area.set_window_scope_id("viewport-42");
        assert_eq!(area.panel_scope_key(), "seq1::viewport-42");
    }
}
