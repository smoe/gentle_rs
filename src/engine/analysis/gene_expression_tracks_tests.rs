//! Synthetic G15 comparisons using G13's hand-authored TSVs and G14's project windows.

use super::expression::{ExpressionTracks, LocalMark};
use super::*;
use crate::render_export::{export_expression_svg, export_linear_svg};
use gentle_protocol::gene_set_groups::LimmaFeatureStatus;
use std::sync::Arc;

fn audited(dir: &Path) -> (Arc<GeneHeatmapReport>, Arc<LiveProbeAudit>) {
    let (report, input) = supplementary(dir);
    let audit = LiveProbeAudit::check(&report, &input).unwrap();
    (Arc::new(report), Arc::new(audit))
}

fn focus(engine: &GentleEngine, audit: &LiveProbeAudit, seq: &str) -> ProbeFocus {
    let probe = audit.checked_location("c1").unwrap();
    engine
        .probe_navigation_targets(&probe, &audit.report().request.genome_id)
        .unwrap()
        .into_iter()
        .find(|t| t.seq_id == seq)
        .unwrap()
}

fn projected(dir: &Path, engine: &GentleEngine) -> ExpressionTracks {
    let (report, audit) = audited(dir);
    let target = focus(engine, &audit, "a");
    audit
        .project_expression(engine, &target, &report, &BTreeSet::from([0]))
        .unwrap()
}

#[test]
fn g15_keeps_contrasts_and_signed_measurements_separate_on_both_strands() {
    let dir = tempfile::tempdir().unwrap();
    let (report, audit) = audited(dir.path());
    let engine = anchored();
    let before = json!(engine.state());
    let revision = engine.execution_revision();
    for (id, interval, junction) in [
        ("a", LocalMark::Interval(3, 6), LocalMark::Junction(89, 10)),
        (
            "b",
            LocalMark::Interval(94, 97),
            LocalMark::Junction(10, 89),
        ),
    ] {
        let target = focus(&engine, &audit, id);
        let tracks = audit
            .project_expression(&engine, &target, &report, &BTreeSet::from([2, 0]))
            .unwrap();
        assert_eq!(tracks.scale, report.scale_max);
        assert_eq!(tracks.lanes.len(), 2);
        for (lane, col) in tracks.lanes.iter().zip([0, 2]) {
            assert_eq!(lane.column, col);
            assert_eq!(lane.contrast, format!("time {col}"));
            assert_eq!(lane.report_sha256, report.columns[col].sha256);
            assert_eq!(lane.omitted, 0);
            assert_eq!(lane.marks.len(), 2);
            assert_eq!(lane.marks[0].local, interval);
            assert_eq!(lane.marks[1].local, junction);
            let cell = &report.rows[2].cells[col];
            for (mark, saved) in lane.marks.iter().zip(&cell.features) {
                assert_eq!(mark.feature_id, saved.feature_id);
                assert_eq!(mark.log_fc, saved.log_fc);
                assert_eq!(mark.adj_p, saved.adj_p);
                assert_eq!(mark.call, saved.status);
                let text = tracks.tooltip(lane, mark);
                assert!(text.contains(&lane.contrast_sha256));
                assert!(text.contains(&audit.report().coordinates_sha256));
                assert!(text.contains(&audit.report().original_sha256));
            }
            assert_eq!(lane.marks[0].color(2.0), Some([167, 37, 46]));
            assert_eq!(lane.marks[1].color(2.0), Some([27, 79, 151]));
        }
    }
    assert_eq!(json!(engine.state()), before);
    assert_eq!(engine.execution_revision(), revision);
    assert_eq!(engine.history_summary().undo_count, 0);
}

#[test]
fn g15_rejects_mismatched_mappings_gene_keys_genomes_and_stale_targets() {
    let dir = tempfile::tempdir().unwrap();
    let (report, audit) = audited(dir.path());
    let engine = anchored();
    let target = focus(&engine, &audit, "a");
    let cols = BTreeSet::from([0, 1]);
    let project = |r: &Arc<GeneHeatmapReport>| audit.project_expression(&engine, &target, r, &cols);
    assert!(
        audit
            .project_expression(&engine, &target, &report, &BTreeSet::new())
            .is_err()
    );
    assert!(
        audit
            .project_expression(&anchored(), &target, &report, &cols)
            .is_err()
    );
    let mut other = (*report).clone();
    other.columns[1].annotation_sha256 = Some("different".into());
    assert!(project(&Arc::new(other)).is_err());
    let mut other = (*report).clone();
    other.columns[1].limma.as_mut().unwrap().gene_column = LimmaGeneColumn::GeneSymbol;
    assert!(project(&Arc::new(other)).is_err());
    let mut other = (*report).clone();
    other.columns[1].limma.as_mut().unwrap().genome_id = Some("assembly.2".into());
    assert!(project(&Arc::new(other)).is_err());
    let mut other = (*report).clone();
    other.columns[0].sha256.push('0');
    assert!(project(&Arc::new(other)).is_err());
}

#[test]
fn g15_omits_unconfirmed_ids_and_partial_windows_instead_of_guessing() {
    let dir = tempfile::tempdir().unwrap();
    let (report, input) = supplementary(dir.path());
    for tail in [
        "c2\tOther\t7\t104\t106\n",
        "c2\tC\t7\t99\t106\n",
        "c2\tC\t7\t104\t106\nc2\tC\t7\t140\t141\n",
    ] {
        fs::write(
            &input.coordinates_path,
            format!("feature_id\tgene_id\tchrom\tstart\tstop\nc1\tC\t7\t104\t106\n{tail}"),
        )
        .unwrap();
        let audit = Arc::new(LiveProbeAudit::check(&report, &input).unwrap());
        let engine = anchored();
        let tracks = audit
            .project_expression(
                &engine,
                &focus(&engine, &audit, "a"),
                &Arc::new(report.clone()),
                &BTreeSet::from([0]),
            )
            .unwrap();
        assert_eq!(tracks.lanes[0].omitted, 1);
        assert_eq!(tracks.lanes[0].marks.len(), 1);
        assert_eq!(tracks.lanes[0].marks[0].feature_id, "c1");
    }
}

#[test]
fn g15_does_not_turn_partial_values_into_measured_zero_or_mix_overlapping_probes() {
    let dir = tempfile::tempdir().unwrap();
    let engine = anchored();
    let mut tracks = projected(dir.path(), &engine);
    let marks = &mut tracks.lanes[0].marks;
    marks[0].log_fc = Some(0.0);
    marks[0].call = LimmaFeatureStatus::BelowThreshold;
    assert_eq!(marks[0].color(2.0), Some([250, 249, 245]));
    marks[1].local = LocalMark::Interval(3, 6);
    marks[1].adj_p = None;
    marks[1].call = LimmaFeatureStatus::MissingMeasurement;
    assert_eq!(marks[1].color(2.0), None);
    assert!(marks[1].detail().contains("adjusted p NA"));
    marks[1].adj_p = Some(0.04);
    marks[1].log_fc = None;
    assert_eq!(marks[1].color(2.0), None);
    let bands = tracks.layout(0, 100, 1000.0);
    assert_eq!(bands.len(), 2);
    assert_eq!(bands[0].glyphs[0].mark, 0);
    assert_eq!(bands[1].glyphs[0].mark, 1);
    assert_eq!(bands[0].glyphs[0].x, bands[1].glyphs[0].x);
}

#[test]
fn g15_clips_intervals_and_never_extends_a_junction_to_the_viewport_edge() {
    let dir = tempfile::tempdir().unwrap();
    let tracks = projected(dir.path(), &anchored());
    assert!(tracks.layout(0, 3, 200.0)[0].glyphs.is_empty());
    assert!(tracks.layout(6, 4, 200.0)[0].glyphs.is_empty());
    assert_eq!(tracks.layout(4, 4, 200.0)[0].glyphs[0].x, (0.0, 100.0));
    assert!(tracks.layout(11, 78, 200.0)[0].glyphs.is_empty());
    assert_eq!(
        tracks.layout(10, 10, 200.0)[0].glyphs[0].edges,
        [None, Some(10.0)]
    );
    assert_eq!(
        tracks.layout(80, 10, 200.0)[0].glyphs[0].edges,
        [Some(190.0), None]
    );
    assert!(tracks.layout(0, 0, 200.0).is_empty());
}

#[test]
fn g15_svg_exports_only_the_selected_view_with_escaped_labels_and_digests() {
    let dir = tempfile::tempdir().unwrap();
    let engine = anchored();
    let before = json!(engine.state());
    let mut tracks = projected(dir.path(), &engine);
    tracks.lanes[0].label = "A & B <test>".into();
    let document = export_expression_svg(&engine, &tracks, 2.0, 0, 100).unwrap();
    assert_eq!(
        document,
        export_expression_svg(&engine, &tracks, 2.0, 0, 100).unwrap()
    );
    assert!(document.contains("A &amp; B &lt;test&gt;"));
    assert!(document.contains(&tracks.audit.report().coordinates_sha256));
    assert!(document.contains(&tracks.lanes[0].report_sha256));
    assert!(document.contains("logFC -2 | adjusted p 0.04"));
    assert!(document.contains("#1b4f97"));
    assert!(document.contains("#a7252e"));
    assert_eq!(document.matches("expression-probe").count(), 2);
    let crop = export_expression_svg(&engine, &tracks, 4.0, 10, 10).unwrap();
    assert!(crop.contains("11..20 (10 bp view of 100 bp)"));
    assert_eq!(crop.matches("expression-probe").count(), 1);
    assert!(!crop.contains("stroke-dasharray=\"3,3\""));
    assert!(!crop.contains("#1b4f97"));
    let plain = export_linear_svg(&engine.state().sequences["a"], &engine.state().display);
    assert!(!plain.contains("expression-tracks"));
    assert_eq!(json!(engine.state()), before);
}

#[test]
fn g15_svg_refuses_changed_project_dna_and_invalid_view_settings() {
    let dir = tempfile::tempdir().unwrap();
    let mut engine = anchored();
    let tracks = projected(dir.path(), &engine);
    assert!(!tracks.matches_bases(b"other"));
    assert!(export_expression_svg(&anchored(), &tracks, 2.0, 0, 100).is_err());
    assert!(export_expression_svg(&engine, &tracks, 0.0, 0, 100).is_err());
    assert!(export_expression_svg(&engine, &tracks, 2.0, 50, 80).is_err());
    engine.state_mut().sequences.remove("b");
    assert!(!tracks.current(&engine, "a"));
    assert!(export_expression_svg(&engine, &tracks, 2.0, 0, 100).is_err());
}
