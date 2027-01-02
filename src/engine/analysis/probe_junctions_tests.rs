//! Handwritten array tables for the existing synthetic S1/J1 five-base skip.
//! All files are generated in a private directory. No real data, aligner or network.
use super::*;
use crate::dna_sequence::DNAsequence;
use crate::engine::{Engine, Operation, PROVENANCE_METADATA_KEY};
use gb_io::seq::{Feature, Location};
use gentle_protocol::gene_set_heatmap::HeatmapInput;
use serde_json::json;
use std::{fs, path::Path};

impl GentleEngine {
    pub(crate) fn synthetic_probe_junctions(
        dir: &Path,
    ) -> (Self, GeneExpressionMapRequest, String, String) {
        let (source, req) = Self::observed_junctions_test_fixture(dir);
        let path = Path::new(&req.output_dir).join("report.json");
        let result = source
            .assess_observed_splice_junctions(req, &mut |_| true)
            .unwrap();
        assert_eq!(result.status, "completed");
        let fasta = dir.join("synthetic reference.fa");
        let reference = fs::read_to_string(&fasta).unwrap();
        let contig = reference.lines().last().unwrap();
        // The toy contig has a ten-base prefix. The synthetic PAF skips
        // five bases after half the payload, starting its alignment at zero.
        let left = (contig.len() - 10) / 2;
        let right = left + 6;
        let window = &contig[2..contig.len() - 2];
        let mut engine = Self::new();
        let mut anchors = Vec::new();
        for (id, strand) in [("forward", "+"), ("reverse", "-")] {
            let bases = if strand == "+" {
                window.into()
            } else {
                String::from_utf8(bio::alphabets::dna::revcomp(window.as_bytes())).unwrap()
            };
            let mut dna = DNAsequence::from_sequence(&bases).unwrap();
            let (a, b) = if strand == "+" {
                (left - 2, right - 3)
            } else {
                (window.len() - (right - 3), window.len() - (left - 2))
            };
            dna.features_mut().push(Feature {
                kind: "mRNA".into(),
                location: Location::Join(vec![
                    Location::simple_range(0, a as i64),
                    Location::simple_range(b as i64, window.len() as i64),
                ]),
                qualifiers: vec![
                    ("transcript_id".into(), Some("T&1".into())),
                    ("gene_id".into(), Some("foreign_gene".into())),
                ],
            });
            engine.state_mut().sequences.insert(id.into(), dna);
            anchors.push(json!({"seq_id":id,"anchor_strand":strand,"anchor_verified":true,
                "genome_id":"invented_assembly","chromosome":"toy_foreign","start_1based":3,"end_1based":contig.len()-2}));
        }
        engine.state_mut().metadata.insert(
            PROVENANCE_METADATA_KEY.into(),
            json!({"genome_extractions":anchors}),
        );
        let original = dir.join("original map.tsv");
        let coords = dir.join("supplement.tsv");
        let fit = dir.join("saved measurements.tsv");
        let catalog = dir.join("test.gmt");
        fs::write(&catalog, "Target\tna\tforeign_gene\tother\n").unwrap();
        let mut map = String::from("feature_id\tgene_id\n");
        let mut values = String::from("feature_id\tlogFC\tadj.P.Val\n");
        let mut locations = String::from(
            "feature_id\tgene_id\tchrom\tstart\tstop\tjunction_start_edge\tjunction_stop_edge\tgenome_id\n",
        );
        for (id, a, b, x, y) in [
            ("exact", 0, 0, right, left),
            ("repeat", 0, 0, left, right),
            ("shifted", 0, 0, left + 1, right),
            ("interval", 4, 6, 0, 0),
            ("outside", 1, 2, 0, 0),
        ] {
            let field = |n: usize| {
                if n == 0 {
                    "NA".to_string()
                } else {
                    n.to_string()
                }
            };
            map.push_str(&format!("{id}\tforeign_gene\n"));
            values.push_str(&format!("{id}\t-2\t0.01\n"));
            locations.push_str(&format!(
                "{id}\tforeign_gene\ttoy_foreign\t{}\t{}\t{}\t{}\tinvented_assembly\n",
                field(a),
                field(b),
                field(x),
                field(y)
            ));
        }
        fs::write(&original, format!("{map}p\tother\n")).unwrap();
        fs::write(&coords, locations).unwrap();
        let mut reports = Vec::new();
        for (label, v) in [("A", 2), ("B", 3)] {
            fs::write(&fit, format!("{values}p\t{v}\t0.02\n")).unwrap();
            let op = serde_json::from_value(json!({
                "InspectGeneSetGroups": {
                    "limma": {
                        "contrast_path": fit, "annotation_path": original, "contrast": label,
                        "gene_column": "gene_id", "direction": "up",
                        "min_abs_logfc": 1, "max_adj_p": 0.05
                    },
                    "catalog": {
                        "path": catalog, "member_kind": "gene_id",
                        "provider_id": "lab", "provider_version": "1"
                    }
                }
            }))
            .unwrap();
            let result = engine.inspect_group_request(&op).unwrap();
            let file = dir.join(format!("saved {label}.json"));
            fs::write(&file, serde_json::to_vec(&result).unwrap()).unwrap();
            reports.push(HeatmapInput {
                label: label.into(),
                path: file.display().to_string(),
            });
        }
        let request = serde_json::from_value(json!({
            "reports": reports, "group": "Target", "columns": ["B", "A"],
            "probe_audit": {
                "column": "A", "gene_id": "foreign_gene", "original_path": original,
                "coordinates_path": coords, "genome_id": "invented_assembly",
                "coordinate_system": "one_based_inclusive"
            }
        }))
        .unwrap();
        (
            engine,
            request,
            path.display().to_string(),
            fasta.display().to_string(),
        )
    }
}

fn saved(path: &str) -> crate::engine::ObservedJunctionAssessmentData {
    serde_json::from_slice(
        &fs::read(
            Path::new(path)
                .parent()
                .unwrap()
                .join("artifacts/assessment.json"),
        )
        .unwrap(),
    )
    .unwrap()
}

#[test]
fn g19_operation_keeps_g17_and_j1_evidence_separate_and_project_unchanged() {
    let dir = tempfile::tempdir().unwrap();
    let (mut engine, request, junction_report, reference_fasta) =
        GentleEngine::synthetic_probe_junctions(dir.path());
    let original = engine
        .inspect_probe_transcript_matrix("forward", &request)
        .unwrap();
    let data = saved(&junction_report);
    let obs = &data.junctions[0];
    let before = json!(engine.state());
    let revision = engine.mutation_revision();
    let undo = engine.history_summary().undo_count;
    let r = engine
        .apply(Operation::InspectProbeJunctions {
            seq_id: "forward".into(),
            request: Box::new(request),
            junction_report,
            reference_fasta,
        })
        .unwrap()
        .probe_junctions
        .unwrap();
    assert_eq!(r.schema, PROBE_JUNCTION_SCHEMA);
    assert_eq!(r.matrix, original);
    assert_eq!(r.evidence.len(), 1);
    let ev = &r.evidence[&obs.junction_id];
    assert_eq!(ev.support, obs.support);
    assert_eq!(json!(ev.grouped_support), json!(obs.grouped_support));
    assert_ne!(ev.support, Default::default());
    assert_eq!(json!(engine.state()), before);
    assert_eq!(engine.mutation_revision(), revision);
    assert_eq!(engine.history_summary().undo_count, undo);
}

#[test]
fn g19_both_anchor_directions_and_edge_orders_use_the_same_physical_skip() {
    let dir = tempfile::tempdir().unwrap();
    let (engine, req, path, fasta) = GentleEngine::synthetic_probe_junctions(dir.path());
    let data = saved(&path);
    let (lo, end) = data.junctions[0].skipped_interval;
    for seq in ["forward", "reverse"] {
        let r = engine
            .inspect_probe_junctions(seq, &req, &path, &fasta)
            .unwrap();
        let rows: BTreeMap<_, _> = r.rows.iter().map(|p| (p.feature_id.as_str(), p)).collect();
        for id in ["exact", "repeat"] {
            assert_eq!(rows[id].exon_edges_1based, Some([lo, end + 1]));
            assert_eq!(rows[id].skipped_interval_0based, Some([lo, end]));
            assert_eq!(rows[id].status, Status::Exact);
            assert_eq!(
                rows[id].junction_id.as_ref(),
                Some(&data.junctions[0].junction_id)
            );
        }
        assert_eq!(rows["shifted"].status, Status::NotObservedInReport);
        assert_eq!(rows["interval"].status, Status::NotJunction);
        assert_eq!(rows["outside"].status, Status::NotAssessable);
        assert_eq!(rows.values().filter(|r| r.junction_id.is_some()).count(), 2);
    }
}

#[test]
fn g19_same_coordinates_without_bound_gene_or_contig_cannot_claim_support() {
    let dir = tempfile::tempdir().unwrap();
    let (engine, req, path, _) = GentleEngine::synthetic_probe_junctions(dir.path());
    let map = engine.inspect_gene_expression_map("forward", &req).unwrap();
    let mut data = saved(&path);
    for failure in ["gene", "unresolved", "contig", "records"] {
        let mut row = data.junctions[0].clone();
        match failure {
            "gene" => row.sources[0].gene_id = Some("other".into()),
            "unresolved" => row.sources[0].relation = "not_assessable".into(),
            "contig" => row.contig = "chrtoy_foreign".into(),
            _ => row.records.clear(),
        }
        let (rows, evidence) = compare(&map, &[row]);
        assert!(evidence.is_empty());
        assert_eq!(
            rows.iter()
                .find(|r| r.feature_id == "exact")
                .unwrap()
                .status,
            Status::NotAssessable
        );
    }
    // The J1 relation describes its annotation, not concordance with the array.
    data.junctions[0].sources[0].relation = "near".into();
    let (rows, evidence) = compare(&map, &data.junctions);
    assert_eq!(
        rows.iter()
            .find(|r| r.feature_id == "exact")
            .unwrap()
            .status,
        Status::Exact
    );
    let obs = &data.junctions[0];
    assert_eq!(
        evidence[&obs.junction_id].source_relations[&obs.sources[0].source_id],
        "near"
    );
}

#[test]
fn g19_possible_only_is_not_definite_and_conflicting_lanes_do_not_borrow_evidence() {
    let dir = tempfile::tempdir().unwrap();
    let (engine, req, path, _) = GentleEngine::synthetic_probe_junctions(dir.path());
    let mut map = engine.inspect_gene_expression_map("forward", &req).unwrap();
    let mut data = saved(&path);
    // Exercise projection independently of the fixture's original certainty.
    let obs = &mut data.junctions[0];
    obs.records.truncate(1);
    obs.records[0].certainty = "possible".into();
    obs.records[0].qualification = "insufficient_only".into();
    obs.support = Default::default();
    obs.support.possible_only.insufficient_only = 1;
    obs.grouped_support.clear();
    let id = obs.junction_id.clone();
    map.lanes[1]
        .probes
        .iter_mut()
        .find(|p| p.feature_id == "repeat")
        .unwrap()
        .local_1based = None;
    let (rows, evidence) = compare(&map, &data.junctions);
    let exact = rows.iter().find(|r| r.feature_id == "exact").unwrap();
    let conflict = rows.iter().find(|r| r.feature_id == "repeat").unwrap();
    assert_eq!(exact.status, Status::Exact);
    assert_eq!(conflict.status, Status::NotAssessable);
    assert!(conflict.junction_id.is_none());
    assert_eq!(evidence[&id].support.definite, Default::default());
    assert_eq!(evidence[&id].support.possible_only.insufficient_only, 1);
}

#[test]
fn g19_reference_identity_requires_the_window_and_the_full_fasta() {
    let dir = tempfile::tempdir().unwrap();
    let (engine, req, path, fasta) = GentleEngine::synthetic_probe_junctions(dir.path());
    let original = fs::read_to_string(&fasta).unwrap();
    for (from, to, reason) in [
        ("AGTCCG", "AGTACG", "window_mismatch"),
        ("CCCC", "CCCA", "binding_mismatch"),
    ] {
        fs::write(&fasta, original.replacen(from, to, 1)).unwrap();
        let err = engine
            .inspect_probe_junctions("forward", &req, &path, &fasta)
            .unwrap_err();
        assert!(err.message.contains(reason), "{err}");
    }
    fs::write(&fasta, format!("{original}>toy_foreign\nA\n")).unwrap();
    assert!(
        engine
            .inspect_probe_junctions("forward", &req, &path, &fasta)
            .is_err()
    );
    fs::write(&fasta, original).unwrap();
    let mut map = engine.inspect_gene_expression_map("forward", &req).unwrap();
    map.genome_id = "another assembly".into();
    assert!(GentleEngine::verified_probe_evidence(&path, &fasta, &map).is_err());
}

#[test]
fn g19_changed_assessment_or_unselected_table_invalidates_whole_bundle() {
    let dir = tempfile::tempdir().unwrap();
    let (engine, req, path, fasta) = GentleEngine::synthetic_probe_junctions(dir.path());
    for name in [
        "artifacts/assessment.json",
        "artifacts/unavailable.tsv",
        "report.json",
    ] {
        let file = Path::new(&path).parent().unwrap().join(name);
        let mut bytes = fs::read(&file).unwrap();
        let original = bytes.clone();
        bytes[0] ^= 1;
        fs::write(&file, bytes).unwrap();
        assert!(
            engine
                .inspect_probe_junctions("forward", &req, &path, &fasta)
                .is_err(),
            "{name}"
        );
        fs::write(file, original).unwrap();
    }
}

#[test]
fn g19_tsv_preserves_saved_logfc_and_blanks_unmatched_counts() {
    let dir = tempfile::tempdir().unwrap();
    let (engine, mut req, path, fasta) = GentleEngine::synthetic_probe_junctions(dir.path());
    req.format = HeatmapFormat::Tsv;
    let r = engine
        .inspect_probe_junctions("forward", &req, &path, &fasta)
        .unwrap();
    let mut csv = csv::ReaderBuilder::new()
        .delimiter(b'\t')
        .from_reader(r.tsv.as_ref().unwrap().as_bytes());
    let header = csv.headers().unwrap().clone();
    let col = |name: &str| header.iter().position(|v| v == name).unwrap();
    let rows = csv.records().collect::<Result<Vec<_>, _>>().unwrap();
    assert_eq!(rows.len(), 10);
    for row in rows {
        assert_eq!(&row[col("log_fc")], "-2");
        if &row[col("status")] == "exact" {
            assert!(!row[col("junction_id")].is_empty());
            assert_eq!(&row[col("exact_junction_models")], "T&1#0");
            assert!(!row[col("possible_only_mixed")].is_empty());
        } else {
            assert!(row[col("junction_id")].is_empty());
            assert!(row[col("definite_qualified_only")].is_empty());
            assert!(row[col("possible_only_mixed")].is_empty());
        }
    }
}

#[test]
fn g19_svg_escapes_models_and_distinguishes_record_classes_and_missing_values() {
    let dir = tempfile::tempdir().unwrap();
    let (engine, mut req, path, fasta) = GentleEngine::synthetic_probe_junctions(dir.path());
    req.format = HeatmapFormat::Svg;
    let r = engine
        .inspect_probe_junctions("forward", &req, &path, &fasta)
        .unwrap();
    let svg = r.svg.unwrap();
    for marker in [
        "T&amp;1#0",
        "DEFINITE",
        "POSSIBLE ONLY",
        "not_observed_in_report",
        "not_assessable",
        ">NA</text>",
        &r.assessment_sha256,
    ] {
        assert!(svg.contains(marker), "{marker}");
    }
    assert!(svg.ends_with("</svg>"));
}
