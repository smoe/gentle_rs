//! Hand-written local G6 inputs exercise saved evidence only, not a new array analysis.

use super::*;
use crate::engine::{Engine, Operation};
use gentle_protocol::gene_set_groups::LimmaFeatureStatus as Probe;
use gentle_protocol::gene_set_heatmap::HeatmapInput;
use serde_json::json;
use std::{fs, path::Path};

impl GentleEngine {
    pub(crate) const SYNTHETIC_GENE_MAP: &str =
        "feature_id\tgene_id\np1\tA\np2\tB\nc1\tC\nc2\tC\nd\tD\ne\tE\namb\tA\namb\tB\nother\tX\n";

    pub(crate) fn synthetic_gene_heatmap(dir: &Path) -> GeneHeatmapRequest {
        Self::synthetic_gene_heatmap_with_outside_log_fc(dir, 2)
    }

    pub(crate) fn synthetic_gene_heatmap_with_outside_log_fc(
        dir: &Path,
        outside_log_fc: i32,
    ) -> GeneHeatmapRequest {
        let fit = dir.join("saved values.tsv");
        let map = dir.join("annotations.tsv");
        let catalog = dir.join("lists.gmt");
        fs::write(&catalog, "Target\tna\tA\tB\tC\tD\tE\tF\n").unwrap();
        fs::write(&map, Self::SYNTHETIC_GENE_MAP).unwrap();
        let mut reports = Vec::new();
        for (i, (a, b, threshold)) in [("2", "-3", 1), ("0.125", "0", 1), ("0.25", "-0.1", 9)]
            .into_iter()
            .enumerate()
        {
            fs::write(&fit,format!("feature_id\tlogFC\tadj.P.Val\r\np1\t{a}\t0.01\r\np2\t{b}\t0.01\r\nc1\t2\t0.01\r\nc2\t-2\t0.04\r\nd\t0.5\tNA\r\namb\t4\t0.01\r\norphan\t1\t0.02\r\nother\t{outside_log_fc}\t0.01\r\n")).unwrap();
            let op=serde_json::from_value(json!({"InspectGeneSetGroups":{
                "limma":{"contrast_path":fit,"annotation_path":map,"contrast":format!("time {i}"),
                    "gene_column":"gene_id","direction":"up","min_abs_logfc":threshold,"max_adj_p":0.05},
                "catalog":{"path":catalog,"member_kind":"gene_id","provider_id":"lab","provider_version":"1"}
            }})).unwrap();
            let source = Self::new().inspect_group_request(&op).unwrap();
            let payload = match i {
                0 => json!(source),
                1 => json!({"result":{"gene_set_groups":source}}),
                _ => json!({"structuredContent":{"result":{"gene_set_groups":source}}}),
            };
            let path = dir.join(format!("Result {i}.json"));
            fs::write(&path, serde_json::to_vec(&payload).unwrap()).unwrap();
            reports.push(HeatmapInput {
                label: format!("Sample {i}"),
                path: path.display().to_string(),
            });
        }
        for path in [fit, map, catalog] {
            fs::remove_file(path).unwrap();
        }
        GeneHeatmapRequest {
            reports,
            group: "Target".into(),
            probe_audit: None,
            options: Default::default(),
            format: HeatmapFormat::Json,
        }
    }
}

fn matrix(req: &GeneHeatmapRequest) -> GeneSetHeatmapReport {
    GentleEngine::inspect_gene_set_heatmap(&GeneSetHeatmapRequest {
        reports: req.reports.clone(),
        view: Default::default(),
        metric: HeatmapMetric::Fold,
        scale_max: None,
        format: HeatmapFormat::Json,
    })
    .unwrap()
}

#[test]
fn gene_heatmap_retains_unselected_zero_and_empty_selection_without_mutation() {
    let dir = tempfile::tempdir().unwrap();
    let req = GentleEngine::synthetic_gene_heatmap(dir.path());
    let mut engine = GentleEngine::new();
    let before = serde_json::to_value(engine.state()).unwrap();
    let rev = engine.mutation_revision();
    let r = engine
        .apply(Operation::InspectGeneHeatmap {
            request: Box::new(GeneHeatmapQuery::Reports(req.clone())),
        })
        .unwrap()
        .gene_heatmap
        .unwrap();
    assert_eq!(before, serde_json::to_value(engine.state()).unwrap());
    assert_eq!(rev, engine.mutation_revision());
    assert_eq!(engine.history_summary().undo_count, 0);
    assert_eq!(r.schema, GENE_HEATMAP_SCHEMA);
    assert_eq!(*r, GentleEngine::inspect_gene_heatmap(&req).unwrap());
    assert_eq!(r.rows.len(), 6);
    let a = &r.rows[0].cells;
    assert_eq!(a[0].selected, Some(true));
    assert_eq!(a[1].features[0].status, Probe::BelowThreshold);
    assert_eq!(a[1].features[0].log_fc, Some(0.125));
    assert_eq!(a[1].selected, Some(false));
    assert_eq!(r.rows[1].cells[1].features[0].log_fc, Some(0.0));
    assert_eq!(a[2].features[0].log_fc, Some(0.25));
    assert_eq!(a[2].selected, None);
    assert!(r.limitations.iter().any(|s| s.contains("empty selection")));
    assert_eq!(r.rows[3].cells[0].status, State::Incomplete);
    assert_eq!(r.rows[3].cells[0].features[0].adj_p, None);
    assert_eq!(r.rows[4].cells[0].features[0].status, Probe::AnnotationOnly);
    assert_eq!(r.rows[5].cells[0].status, State::NoProbe);
}

#[test]
fn gene_heatmap_conflict_has_no_summary_value_and_ambiguous_probes_are_not_members() {
    let dir = tempfile::tempdir().unwrap();
    let req = GentleEngine::synthetic_gene_heatmap(dir.path());
    let r = GentleEngine::inspect_gene_heatmap(&req).unwrap();
    let c = &r.rows[2];
    let col = &r.columns[0];
    assert_eq!(c.probes.len(), 2);
    assert_eq!(c.cells[0].status, State::Conflict);
    assert_eq!(c.cells[0].selected, Some(false));
    let tile = |probe| GentleEngine::gene_heatmap_tile(col, &c.cells[0], probe, r.scale_max);
    assert_eq!(tile(None).caption, "conflict (2)");
    assert_ne!(tile(None).fill, GentleEngine::gene_heatmap_color(0.0));
    assert_eq!(
        tile(Some(&c.probes[0])).fill,
        GentleEngine::gene_heatmap_color(1.0)
    );
    assert_eq!(
        tile(Some(&c.probes[1])).fill,
        GentleEngine::gene_heatmap_color(-1.0)
    );
    assert_eq!(col.unassigned[0].status, Probe::AmbiguousAnnotation);
    assert_eq!(col.unassigned[0].annotations, ["A", "B"]);
    assert_eq!(col.unassigned[1].status, Probe::MissingAnnotation);
    assert!(
        r.rows
            .iter()
            .flat_map(|row| &row.probes)
            .all(|p| p.feature_id != "amb")
    );
}

#[test]
fn gene_heatmap_filters_keep_whole_rows_and_sort_without_changing_values() {
    let dir = tempfile::tempdir().unwrap();
    let mut req = GentleEngine::synthetic_gene_heatmap(dir.path());
    req.options.sort = GeneHeatmapSort::ConflictsFirst;
    req.options.scale_max = Some(0.5);
    let r = GentleEngine::inspect_gene_heatmap(&req).unwrap();
    assert_eq!(r.rows[0].gene_id, "C");
    assert_eq!(r.rows[1].gene_id, "A");
    assert_eq!(r.rows[1].cells[0].features[0].log_fc, Some(2.0));
    for (filter, expected) in [
        (GeneHeatmapFilter::Selected, vec!["A"]),
        (GeneHeatmapFilter::Multiple, vec!["C"]),
        (GeneHeatmapFilter::Missing, vec!["D", "E", "F"]),
        (GeneHeatmapFilter::Conflicts, vec!["C"]),
    ] {
        req.options.filter = filter;
        let filtered = GentleEngine::inspect_gene_heatmap(&req).unwrap();
        assert_eq!(filtered.unfiltered_gene_count, 6);
        assert_eq!(
            filtered
                .rows
                .iter()
                .map(|r| r.gene_id.as_str())
                .collect::<Vec<_>>(),
            expected
        );
        assert!(filtered.rows.iter().all(|row| r.rows.contains(row)));
    }
    req.options.search = "C2".into();
    let filtered = GentleEngine::inspect_gene_heatmap(&req).unwrap();
    assert_eq!(filtered.rows[0].cells[0].features.len(), 2);
    req.options.search = "unknown".into();
    assert!(
        GentleEngine::inspect_gene_heatmap(&req)
            .unwrap()
            .rows
            .is_empty()
    );
}

#[test]
fn gene_heatmap_scopes_feature_keys_to_annotation_and_preserves_missing_columns() {
    let dir = tempfile::tempdir().unwrap();
    let req = GentleEngine::synthetic_gene_heatmap(dir.path());
    let mut m = matrix(&req);
    let other = crate::digest_utils::sha256_prefixed_str("second annotation");
    m.columns[1].limma.as_mut().unwrap().annotation_sha256 = other.clone();
    m.rows[0].cells[2].source = None;
    let r = GentleEngine::project_gene_heatmap(&m, "Target", &req.options).unwrap();
    assert_eq!(r.rows[0].probes.len(), 2);
    assert_eq!(r.rows[0].cells[2].status, State::MissingGroup);
    assert!(r.rows[0].cells[2].features.is_empty());
    let key = r.rows[0]
        .probes
        .iter()
        .find(|p| p.annotation_sha256 == other)
        .unwrap();
    assert_eq!(
        GentleEngine::gene_heatmap_tile(&r.columns[0], &r.rows[0].cells[0], Some(key), 2.0).caption,
        "-"
    );
    m.columns[1].limma = None;
    let r = GentleEngine::project_gene_heatmap(&m, "Target", &req.options).unwrap();
    assert_eq!(r.rows[0].cells[1].status, State::NoMeasurements);
    for c in &mut m.columns {
        c.limma = None;
    }
    assert!(GentleEngine::project_gene_heatmap(&m, "Target", &req.options).is_err());
}

#[test]
fn gene_heatmap_refuses_known_reference_conflicts_even_with_a_third_unbound_column() {
    use gentle_protocol::biological_context::BiologicalContext;

    let dir = tempfile::tempdir().unwrap();
    let req = GentleEngine::synthetic_gene_heatmap(dir.path());
    let mut m = matrix(&req);
    for (column, taxon) in m.columns.iter_mut().zip(["9606", "10090"]) {
        column.background_check.background.context = Some(BiologicalContext {
            context_id: "host".into(),
            taxon_id: Some(taxon.into()),
            ..Default::default()
        });
    }
    let error = GentleEngine::project_gene_heatmap(&m, "Target", &req.options).unwrap_err();
    assert!(error.message.contains("references or indexes conflict"));
}

#[test]
fn gene_heatmap_exports_escape_labels_and_preserve_unrounded_long_form_evidence() {
    let dir = tempfile::tempdir().unwrap();
    let mut req = GentleEngine::synthetic_gene_heatmap(dir.path());
    req.reports[0].label = "=A<&>".into();
    req.format = HeatmapFormat::Svg;
    let svg = GentleEngine::inspect_gene_heatmap(&req).unwrap();
    let drawing = svg.svg.as_ref().unwrap();
    for token in [
        "=A&lt;&amp;&gt;",
        "conflict (2)",
        "c1",
        "c2",
        "0.125",
        "0.25 ?",
        "no probe",
        "no logFC",
    ] {
        assert!(drawing.contains(token), "{token}");
    }
    req.format = HeatmapFormat::Tsv;
    let tsv = GentleEngine::inspect_gene_heatmap(&req).unwrap();
    assert_eq!(tsv.rows, svg.rows);
    let text = tsv.tsv.as_ref().unwrap();
    assert!(text.contains("\t'=A<&>\t"));
    assert!(text.contains("\tp1\tbelow_threshold\t0.125\t0.01\t"));
    assert!(text.contains("\td\tmissing_measurement\t0.5\t\t"));
    assert!(
        text.lines()
            .any(|l| l.starts_with("unassigned\t\t\t")
                && l.contains("\tamb\tambiguous_annotation\t"))
    );
    let roundtrip: GeneHeatmapReport =
        serde_json::from_slice(&serde_json::to_vec(&tsv).unwrap()).unwrap();
    assert_eq!(tsv, roundtrip);
}

#[test]
fn gene_heatmap_refuses_missing_group_bad_scale_and_inconsistent_annotations() {
    let dir = tempfile::tempdir().unwrap();
    let req = GentleEngine::synthetic_gene_heatmap(dir.path());
    let mut m = matrix(&req);
    assert!(GentleEngine::project_gene_heatmap(&m, "target", &req.options).is_err());
    for x in [0.0, 1001.0, f64::NAN] {
        let opt = GeneHeatmapOptions {
            scale_max: Some(x),
            ..Default::default()
        };
        assert!(GentleEngine::project_gene_heatmap(&m, "Target", &opt).is_err());
    }
    m.columns[0]
        .limma
        .as_mut()
        .unwrap()
        .features
        .iter_mut()
        .find(|f| f.feature_id == "p1")
        .unwrap()
        .annotations
        .push("B".into());
    assert!(GentleEngine::project_gene_heatmap(&m, "Target", &req.options).is_err());
}
