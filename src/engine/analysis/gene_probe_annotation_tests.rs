//! Handwritten G13 tables created in temporary directories, using the synthetic G6/G8 reports.

use super::*;
use crate::engine::{Engine, Operation};
use gentle_protocol::gene_heatmap::{GeneHeatmapQuery, GeneHeatmapRequest, ProbeCoordinateSystem};
use gentle_protocol::gene_set_groups::LimmaFeatureStatus;
use gentle_protocol::gene_set_heatmap::HeatmapFormat;
use serde_json::json;
use std::fs;

const POSITIONS: &str = "feature_id\tgene_id\tchrom\tstart\tstop\tjunction_start_edge\tjunction_stop_edge\tgenome_id\r\nc2\tC\tchr7\tNA\tNA\t190\t111\tassembly.1\r\nc1\tC\t7\t104\t106\tNA\tNA\tassembly.1\r\n";

impl GentleEngine {
    pub(crate) fn synthetic_probe_audit(dir: &Path) -> GeneHeatmapRequest {
        let mut req = Self::synthetic_gene_heatmap(dir);
        // Restore the original under a different name. The saved source path stays absent.
        let original = dir.join("old map.tsv");
        let extra = dir.join("Lab's locations.tsv");
        fs::write(&original, Self::SYNTHETIC_GENE_MAP).unwrap();
        fs::write(&extra, POSITIONS).unwrap();
        req.probe_audit = Some(Box::new(ProbeAnnotationRequest {
            column: "Sample 0".into(),
            gene_id: "C".into(),
            original_path: original.display().to_string(),
            coordinates_path: extra.display().to_string(),
            genome_id: "assembly.1".into(),
            coordinate_system: ProbeCoordinateSystem::OneBasedInclusive,
            expected_coordinates_sha256: None,
        }));
        req
    }
}

fn audit(req: &GeneHeatmapRequest) -> Box<ProbeAnnotationAudit> {
    GentleEngine::inspect_gene_heatmap(req)
        .unwrap()
        .probe_audit
        .unwrap()
}

#[test]
fn g13_replays_all_assigned_probes_without_replacing_the_mapping_or_mutating_state() {
    let dir = tempfile::tempdir().unwrap();
    let req = GentleEngine::synthetic_probe_audit(dir.path());
    let original = GentleEngine::inspect_gene_heatmap(&req).unwrap();
    let a = original.probe_audit.as_ref().unwrap();
    assert_eq!(a.schema, PROBE_ANNOTATION_SCHEMA);
    assert_eq!(
        a.original_sha256,
        sha256_prefixed_bytes(GentleEngine::SYNTHETIC_GENE_MAP.as_bytes())
    );
    assert_eq!(
        a.coordinates_sha256,
        sha256_prefixed_bytes(POSITIONS.as_bytes())
    );
    assert_eq!(a.report_sha256, original.columns[0].sha256);
    assert_eq!(a.rows.len(), 2);
    assert!(a.rows.iter().all(|r| r.status == Status::Matched));
    assert_eq!(a.rows[0].feature_id, "c1");
    assert_eq!(a.rows[0].saved_call, LimmaFeatureStatus::Up);
    assert_eq!(a.rows[1].saved_call, LimmaFeatureStatus::Down);
    assert_eq!(
        a.rows[0].coordinates.as_ref().unwrap().geometry,
        ProbeGeometry::Interval(104, 106)
    );
    let junction = a.rows[1].coordinates.as_ref().unwrap();
    assert_eq!(junction.chromosome, "7");
    assert_eq!(junction.geometry, ProbeGeometry::Junction(190, 111));
    // G10 must still reject the supplementary file as an original.
    let cell = &original
        .rows
        .iter()
        .find(|r| r.gene_id == "C")
        .unwrap()
        .cells[0];
    assert!(
        super::super::ProbeLocation::read(
            Path::new(&a.request.coordinates_path),
            &original.columns[0],
            &cell.features[0]
        )
        .unwrap_err()
        .contains("checksum")
    );

    let file = GentleEngine::freeze_test_heatmap(dir.path(), &req.reports);
    let bytes = fs::read(&file).unwrap();
    let mut engine = GentleEngine::new();
    let before = json!(engine.state());
    let revision = engine.mutation_revision();
    let result = engine
        .apply(Operation::InspectGeneHeatmap {
            request: Box::new(GeneHeatmapQuery::Comparison {
                comparison: file.display().to_string(),
                group: req.group,
                probe_audit: req.probe_audit,
                options: req.options,
                format: HeatmapFormat::Json,
            }),
        })
        .unwrap()
        .gene_heatmap
        .unwrap();
    assert_eq!(*result, original);
    assert_eq!(engine.mutation_revision(), revision);
    assert_eq!(engine.history_summary().undo_count, 0);
    assert_eq!(json!(engine.state()), before);
    assert_eq!(fs::read(file).unwrap(), bytes);
    assert_eq!(
        fs::read(&a.request.coordinates_path).unwrap(),
        POSITIONS.as_bytes()
    );
}

#[test]
fn g13_keeps_feature_only_evidence_separate_and_never_joins_by_parent_or_name() {
    let dir = tempfile::tempdir().unwrap();
    let req = GentleEngine::synthetic_probe_audit(dir.path());
    fs::write(&req.probe_audit.as_ref().unwrap().coordinates_path,
        "feature_id\ttranscript_cluster_id\tgene_symbol\tseqname\tstart_1based\tend_1based\nc1\ttc\tOther\tchr1\t100\t100\nC2\tc2\tC\t1\t101\t109\n").unwrap();
    let a = audit(&req);
    assert_eq!(a.rows[0].status, Status::FeatureIdOnly);
    assert_eq!(
        a.rows[0].coordinates.as_ref().unwrap().geometry,
        ProbeGeometry::Interval(100, 100)
    );
    assert_eq!(a.rows[1].status, Status::Missing);
    assert_eq!(a.rows[1].coordinate_rows, 0);
    assert!(a.rows[1].coordinates.is_none());
}

#[test]
fn g13_duplicate_rows_must_agree_and_never_pick_the_first_position() {
    let dir = tempfile::tempdir().unwrap();
    let req = GentleEngine::synthetic_probe_audit(dir.path());
    let path = &req.probe_audit.as_ref().unwrap().coordinates_path;
    let header = "feature_id\tgene_id\tchrom\tstart\tstop\n";
    let x = "c1\tC\t7\t100\t120\n";
    let y = "c1\tC\t7\t101\t120\n";
    fs::write(path, format!("{header}{x}{x}")).unwrap();
    let r = audit(&req);
    assert_eq!(r.rows[0].status, Status::Matched);
    assert_eq!(r.rows[0].coordinate_rows, 2);
    for rows in [format!("{x}{y}"), format!("{y}{x}")] {
        fs::write(path, format!("{header}{rows}")).unwrap();
        let r = audit(&req);
        assert_eq!(r.rows[0].status, Status::Ambiguous);
        assert!(r.rows[0].coordinates.is_none());
    }
}

#[test]
fn g13_wrong_gene_genome_or_partial_geometry_never_yields_positions() {
    let dir = tempfile::tempdir().unwrap();
    let req = GentleEngine::synthetic_probe_audit(dir.path());
    let path = &req.probe_audit.as_ref().unwrap().coordinates_path;
    for (from, to, i, expected) in [
        ("c1\tC", "c1\tAnother", 0, Status::Conflict),
        ("assembly.1", "assembly.2", 1, Status::Conflict),
        ("104\t106", "106\t104", 0, Status::Invalid),
        ("104\t106", "0\t106", 0, Status::Invalid),
        ("190\t111", "190\tNA", 1, Status::Invalid),
        ("190\t111", "111\t111", 1, Status::Invalid),
    ] {
        fs::write(path, POSITIONS.replacen(from, to, 1)).unwrap();
        let r = audit(&req);
        assert_eq!(r.rows[i].status, expected, "{to}");
        assert!(r.rows[i].coordinates.is_none());
        assert_eq!(r.rows[1 - i].status, Status::Matched);
    }
}

#[test]
fn g13_checks_both_byte_digests_and_refuses_malformed_tables() {
    let dir = tempfile::tempdir().unwrap();
    let mut req = GentleEngine::synthetic_probe_audit(dir.path());
    let mut input = req.probe_audit.take().unwrap();
    let view = GentleEngine::inspect_gene_heatmap(&req).unwrap();
    let check = |input: &ProbeAnnotationRequest| GentleEngine::audit_gene_probes(&view, input);
    let digest = check(&input).unwrap().coordinates_sha256;
    input.expected_coordinates_sha256 = Some(digest);
    assert!(check(&input).is_ok());
    fs::write(&input.coordinates_path, POSITIONS.replace("\r\n", "\n")).unwrap();
    assert!(check(&input).unwrap_err().contains("checksum"));
    input.expected_coordinates_sha256 = None;
    for bad in [
        "feature_id\tfeature_id\nc1\tc1\n",
        "gene_id\nC\n",
        "feature_id\tchrom\nc1\n",
        "feature_id\n",
        GentleEngine::SYNTHETIC_GENE_MAP,
    ] {
        fs::write(&input.coordinates_path, bad).unwrap();
        assert!(check(&input).is_err());
    }
    fs::write(&input.coordinates_path, POSITIONS).unwrap();
    fs::write(
        &input.original_path,
        GentleEngine::SYNTHETIC_GENE_MAP.replace('\n', "\r\n"),
    )
    .unwrap();
    assert!(
        check(&input)
            .unwrap_err()
            .contains("Original annotation checksum")
    );
}

#[test]
fn g13_does_not_override_original_locus_or_accept_ambiguous_netaffx_assignments() {
    let dir = tempfile::tempdir().unwrap();
    let mut req = GentleEngine::synthetic_probe_audit(dir.path());
    let input = req.probe_audit.take().unwrap();
    let mut view = GentleEngine::inspect_gene_heatmap(&req).unwrap();
    // Simulate a G6 mapping that already declares the chromosome.
    let raw = "feature_id\tgene_id\tchrom\nc1\tC\t8\nc2\tC\tchr7\n";
    fs::write(&input.original_path, raw).unwrap();
    view.columns[0].annotation_sha256 = Some(sha256_prefixed_bytes(raw.as_bytes()));
    let result = GentleEngine::audit_gene_probes(&view, &input).unwrap();
    assert_eq!(result.rows[0].status, Status::Conflict);
    assert!(result.rows[0].coordinates.is_none());
    assert_eq!(result.rows[1].status, Status::Matched);
    fs::write(
        &input.coordinates_path,
        "feature_id\tgeneassignment\tchrom\tstart\tend\nc2\tid // C /// id2 // B\t7\t22\t33\n",
    )
    .unwrap();
    let result = GentleEngine::audit_gene_probes(&view, &input).unwrap();
    assert_eq!(result.rows[1].status, Status::Invalid);
    assert!(result.rows[1].coordinates.is_none());
}

#[test]
fn g13_symbol_mappings_require_the_saved_token_not_a_new_symbol_lookup() {
    let dir = tempfile::tempdir().unwrap();
    let mut req = GentleEngine::synthetic_probe_audit(dir.path());
    let input = req.probe_audit.take().unwrap();
    let mut view = GentleEngine::inspect_gene_heatmap(&req).unwrap();
    // Model an already-resolved symbol without creating a genome or querying an index.
    let original =
        "feature_id\tgene_symbol\tgeneassignment\nc1\tSYM\tid // SYM\nc2\tSYM\tid // SYM\n";
    fs::write(&input.original_path, original).unwrap();
    view.columns[0].annotation_sha256 = Some(sha256_prefixed_bytes(original.as_bytes()));
    let source = view.columns[0].limma.as_mut().unwrap();
    source.gene_column = LimmaGeneColumn::GeneSymbol;
    source.genome_id = Some(input.genome_id.clone());
    let c = view
        .rows
        .iter_mut()
        .find(|r| r.gene_id == input.gene_id)
        .unwrap();
    for f in &mut c.cells[0].features {
        f.annotations = vec!["SYM".into()];
    }
    fs::write(
        &input.coordinates_path,
        "feature_id\tgene_symbol\tchrom\tstart\tstop\nc1\tSYM\t1\t10\t15\nc2\tSym\t1\t20\t25\n",
    )
    .unwrap();
    let result = GentleEngine::audit_gene_probes(&view, &input).unwrap();
    assert_eq!(result.rows[0].original_token, "SYM");
    assert_eq!(result.rows[0].status, Status::Matched);
    assert_eq!(result.rows[1].status, Status::Conflict);
    assert!(result.rows[1].coordinates.is_none());
}

#[test]
fn g13_requires_exact_cell_json_only_and_preserves_ordinary_requests() {
    let dir = tempfile::tempdir().unwrap();
    let mut req = GentleEngine::synthetic_probe_audit(dir.path());
    let mut input = req.probe_audit.take().unwrap();
    let mut view = GentleEngine::inspect_gene_heatmap(&req).unwrap();
    assert!(json!(req).get("probe_audit").is_none());
    assert!(json!(view).get("probe_audit").is_none());
    input.column = "sample 0".into();
    assert!(GentleEngine::audit_gene_probes(&view, &input).is_err());
    input.column = "Sample 0".into();
    input.gene_id = "c".into();
    assert!(GentleEngine::audit_gene_probes(&view, &input).is_err());
    input.gene_id = "C".into();
    for missing in ["", "NA", "---"] {
        input.genome_id = missing.into();
        assert!(
            GentleEngine::audit_gene_probes(&view, &input)
                .unwrap_err()
                .contains("Declare the genome ID")
        );
    }
    input.genome_id = "assembly.1".into();
    view.columns[0].limma.as_mut().unwrap().genome_id = Some("different".into());
    assert!(GentleEngine::audit_gene_probes(&view, &input).is_err());
    req.probe_audit = Some(input);
    for format in [HeatmapFormat::Tsv, HeatmapFormat::Svg] {
        req.format = format;
        assert!(GentleEngine::inspect_gene_heatmap(&req).is_err());
    }
}
