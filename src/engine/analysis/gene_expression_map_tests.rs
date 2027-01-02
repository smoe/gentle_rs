//! G16 reuses the temporary G13 probe tables and G14 forward/reverse windows.
use super::*;
use crate::engine::{Engine, Operation};
use gentle_protocol::gene_expression_map::*;
use gentle_protocol::gene_set_heatmap::HeatmapFormat;
use std::sync::Arc;

pub(super) fn request(dir: &Path) -> GeneExpressionMapRequest {
    let source = GentleEngine::synthetic_probe_audit(dir);
    GeneExpressionMapRequest {
        reports: Some(source.reports),
        comparison: None,
        group: source.group,
        probe_audit: *source.probe_audit.unwrap(),
        columns: vec!["Sample 2".into(), "Sample 0".into()],
        range_1based: None,
        scale_max: None,
        format: HeatmapFormat::Json,
    }
}

#[test]
fn g16_operation_preserves_project_and_returns_contrasts_in_source_order() {
    let dir = tempfile::tempdir().unwrap();
    let mut engine = anchored();
    engine.state_mut().display.linear_view_span_bp = 9;
    let before = json!(engine.state());
    let revision = engine.mutation_revision();
    let req = request(dir.path());
    let op = Operation::InspectGeneExpressionMap {
        seq_id: "a".into(),
        request: Box::new(req.clone()),
    };
    let report = engine.apply(op).unwrap().gene_expression_map.unwrap();
    assert_eq!(report.schema, GENE_EXPRESSION_MAP_SCHEMA);
    assert_eq!(report.range_1based, [1, 100]);
    assert_eq!(report.anchor_1based, [101, 200]);
    assert_eq!(report.anchor_strand, '+');
    assert_eq!(report.scale_max, 2.0);
    assert_eq!(report.lanes.len(), 2);
    assert_eq!(report.lanes[0].column, "Sample 0");
    assert_eq!(report.lanes[1].column, "Sample 2");
    assert_eq!(report.lanes[0].report_sha256, report.audit_report_sha256);
    assert_ne!(
        report.lanes[0].contrast_sha256,
        report.lanes[1].contrast_sha256
    );
    assert_ne!(report.original_sha256, report.coordinates_sha256);
    assert_eq!(report.lanes[0].probes[0].log_fc, Some(2.0));
    assert_eq!(report.lanes[0].probes[1].log_fc, Some(-2.0));
    assert_eq!(report.lanes[0].probes[1].adj_p, Some(0.04));
    assert!(report.svg.is_none() && report.tsv.is_none());
    assert_eq!(
        *report,
        engine.inspect_gene_expression_map("a", &req).unwrap()
    );
    assert_eq!(json!(engine.state()), before);
    assert_eq!(engine.mutation_revision(), revision);
    assert_eq!(engine.history_summary().undo_count, 0);
}

#[test]
fn g16_saved_comparison_replays_without_source_reports_and_with_independent_scale() {
    let dir = tempfile::tempdir().unwrap();
    let engine = anchored();
    let mut req = request(dir.path());
    req.scale_max = Some(3.0);
    let direct = engine.inspect_gene_expression_map("b", &req).unwrap();
    let file = GentleEngine::freeze_test_heatmap(dir.path(), &req.reports.take().unwrap());
    req.comparison = Some(file.display().to_string());
    let replay = engine.inspect_gene_expression_map("b", &req).unwrap();
    assert_eq!(replay.scale_max, 3.0);
    assert_eq!(replay.lanes, direct.lanes);
    assert_eq!(replay.dna_sha256, direct.dna_sha256);
    assert_eq!(replay.coordinates_sha256, direct.coordinates_sha256);
    fs::write(file, b"{}").unwrap();
    assert!(engine.inspect_gene_expression_map("b", &req).is_err());
}

#[test]
fn g16_local_and_genomic_coordinates_keep_junction_source_order_on_either_strand() {
    use ProbeGeometry::*;
    use ProbePlacement::*;
    let dir = tempfile::tempdir().unwrap();
    let engine = anchored();
    let mut req = request(dir.path());
    for (id, interval, edges, single, clip) in [
        (
            "a",
            Interval(4, 6),
            Junction(90, 11),
            SecondEdgeOnly,
            [6, 6],
        ),
        (
            "b",
            Interval(95, 97),
            Junction(11, 90),
            FirstEdgeOnly,
            [95, 95],
        ),
    ] {
        req.range_1based = Some([11, 11]);
        let report = engine.inspect_gene_expression_map(id, &req).unwrap();
        let probes = &report.lanes[0].probes;
        assert_eq!(probes[0].local_1based, Some(interval));
        assert_eq!(probes[0].placement, OutsideView);
        assert_eq!(
            probes[1].genomic.as_ref().unwrap().geometry,
            Junction(190, 111)
        );
        assert_eq!(probes[1].local_1based, Some(edges));
        assert_eq!(probes[1].placement, single);
        req.range_1based = Some(clip);
        let clipped = engine.inspect_gene_expression_map(id, &req).unwrap();
        assert_eq!(clipped.lanes[0].probes[0].placement, ClippedInterval);
        assert_eq!(clipped.lanes[0].probes[1].placement, OutsideView);
    }
}

#[test]
fn g16_svg_matches_g15_projection_for_the_same_view_and_scale() {
    let dir = tempfile::tempdir().unwrap();
    let engine = anchored();
    let mut source = GentleEngine::synthetic_probe_audit(dir.path());
    let input = *source.probe_audit.take().unwrap();
    let report = Arc::new(GentleEngine::inspect_gene_heatmap(&source).unwrap());
    let audit = Arc::new(LiveProbeAudit::check(&report, &input).unwrap());
    let loc = audit.checked_location("c1").unwrap();
    let focus = engine
        .probe_navigation_targets(&loc, &input.genome_id)
        .unwrap()
        .into_iter()
        .find(|t| t.seq_id == "b")
        .unwrap();
    let tracks = audit
        .project_expression(&engine, &focus, &report, &BTreeSet::from([0, 2]))
        .unwrap();
    let expected =
        crate::render_export::export_expression_svg(&engine, &tracks, 4.0, 10, 86).unwrap();
    let req = GeneExpressionMapRequest {
        reports: Some(source.reports),
        comparison: None,
        group: source.group,
        probe_audit: input,
        columns: vec!["Sample 0".into(), "Sample 2".into()],
        range_1based: Some([11, 96]),
        scale_max: Some(4.0),
        format: HeatmapFormat::Svg,
    };
    let map = engine.inspect_gene_expression_map("b", &req).unwrap();
    assert_eq!(map.svg.as_deref(), Some(expected.as_str()));
    assert!(map.tsv.is_none());
}

#[test]
fn g16_keeps_omissions_in_tables_without_drawing_unverified_positions() {
    let dir = tempfile::tempdir().unwrap();
    let engine = anchored();
    let mut req = request(dir.path());
    fs::write(
        &req.probe_audit.coordinates_path,
        "feature_id\tgene_id\tchrom\tstart\tstop\nc1\tC\t7\t99\t109\nc2\tOther\t7\t144\t145\n",
    )
    .unwrap();
    let map = engine.inspect_gene_expression_map("a", &req).unwrap();
    let probes = &map.lanes[0].probes;
    assert_eq!(probes[0].placement, ProbePlacement::OutsideSequence);
    assert!(probes[0].genomic.is_some() && probes[0].local_1based.is_none());
    assert_eq!(probes[1].placement, ProbePlacement::NotCorroborated);
    assert_eq!(
        probes[1].audit_status,
        Some(ProbeAnnotationStatus::Conflict)
    );
    assert!(probes[1].genomic.is_none() && probes[1].local_1based.is_none());
    req.format = HeatmapFormat::Tsv;
    let tsv = engine
        .inspect_gene_expression_map("a", &req)
        .unwrap()
        .tsv
        .unwrap();
    assert_eq!(tsv.lines().count(), 5);
    assert!(tsv.contains("\tmatched\toutside_sequence\t"));
    assert!(tsv.contains("\tconflict\tnot_corroborated\t"));
    req.format = HeatmapFormat::Svg;
    assert!(engine.inspect_gene_expression_map("a", &req).is_err());
}

#[test]
fn g16_tsv_keeps_true_zero_distinct_from_missing_adjusted_p() {
    let dir = tempfile::tempdir().unwrap();
    let engine = anchored();
    let mut req = request(dir.path());
    fs::write(
        &req.probe_audit.coordinates_path,
        "feature_id\tgene_id\tchrom\tstart\tstop\np2\tB\t7\t102\t103\nd\tD\t7\t104\t105\n",
    )
    .unwrap();
    req.format = HeatmapFormat::Tsv;
    req.columns = vec!["Sample 1".into()];
    for (gene, id, fc, p) in [("B", "p2", "0", "0.01"), ("D", "d", "0.5", "")] {
        req.probe_audit.gene_id = gene.into();
        let map = engine.inspect_gene_expression_map("b", &req).unwrap();
        let tsv = map.tsv.as_deref().unwrap();
        let mut reader = csv::ReaderBuilder::new()
            .delimiter(b'\t')
            .from_reader(tsv.as_bytes());
        let header = reader.headers().unwrap().clone();
        let row = reader.records().next().unwrap().unwrap();
        for (field, expected) in [
            ("feature_id", id),
            ("log_fc", fc),
            ("adj_p", p),
            ("placement", "visible"),
            ("dna_sha256", map.dna_sha256.as_str()),
        ] {
            let index = header.iter().position(|h| h == field).unwrap();
            assert_eq!(row.get(index), Some(expected));
        }
    }
}

#[test]
fn g16_rejects_unknown_unverified_or_incompatible_windows_and_stale_annotations() {
    let dir = tempfile::tempdir().unwrap();
    let engine = anchored();
    let mut req = request(dir.path());
    for id in ["missing", "c"] {
        assert!(engine.inspect_gene_expression_map(id, &req).is_err());
    }
    req.probe_audit.genome_id = "assembly.2".into();
    assert!(engine.inspect_gene_expression_map("a", &req).is_err());
    req.probe_audit.genome_id = "assembly.1".into();
    let checked = engine.inspect_gene_expression_map("a", &req).unwrap();
    req.probe_audit.expected_coordinates_sha256 = Some(checked.coordinates_sha256);
    let path = &req.probe_audit.coordinates_path;
    let bytes = fs::read(path).unwrap();
    fs::write(path, [bytes.as_slice(), b"\n"].concat()).unwrap();
    assert!(engine.inspect_gene_expression_map("a", &req).is_err());
    fs::write(path, bytes).unwrap();
    fs::write(
        &req.probe_audit.original_path,
        "feature_id\tgene_id\nc1\tC\n",
    )
    .unwrap();
    assert!(engine.inspect_gene_expression_map("a", &req).is_err());
}

#[test]
fn g16_rejects_ambiguous_sources_columns_and_invalid_display_parameters_at_engine_boundary() {
    let dir = tempfile::tempdir().unwrap();
    let engine = anchored();
    let req = request(dir.path());
    let reject =
        |q: &GeneExpressionMapRequest| assert!(engine.inspect_gene_expression_map("a", q).is_err());
    reject(&GeneExpressionMapRequest {
        comparison: Some("other.json".into()),
        ..req.clone()
    });
    reject(&GeneExpressionMapRequest {
        reports: None,
        ..req.clone()
    });
    for columns in [
        vec![],
        vec!["sample 0".into()],
        vec!["Sample 0".into(), "Sample 0".into()],
    ] {
        reject(&GeneExpressionMapRequest {
            columns,
            ..req.clone()
        });
    }
    for range in [[0, 1], [9, 8], [1, 101]] {
        reject(&GeneExpressionMapRequest {
            range_1based: Some(range),
            ..req.clone()
        });
    }
    reject(&GeneExpressionMapRequest {
        scale_max: Some(0.0),
        ..req
    });
}
