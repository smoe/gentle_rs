//! Handwritten synthetic feature sets. No array backend, downloaded reference or fitted model.

use super::*;
use crate::engine::{Engine, Operation};
use serde_json::json;
use std::fs;

fn request(root: &Path, contrast: &str, annotation: &str) -> Value {
    let a = root.join("fold changes.tsv");
    let b = root.join("probe annotation.tsv");
    fs::write(&a, contrast).unwrap();
    fs::write(&b, annotation).unwrap();
    json!({"contrast_path":a,"annotation_path":b,"contrast":"A-B",
           "direction":"up","min_abs_logfc":1.0,"max_adj_p":0.05,"gene_column":"gene_id"})
}

fn inspect(r: &Value) -> Result<Box<GeneSetGroupsReport>, EngineError> {
    let mut engine = GentleEngine::new();
    let before = serde_json::to_value(engine.state()).unwrap();
    let result = engine.apply(
        serde_json::from_value::<Operation>(json!({
            "InspectGeneSetGroups":{"limma":r}
        }))
        .unwrap(),
    );
    assert_eq!(before, serde_json::to_value(engine.state()).unwrap());
    assert_eq!(engine.history_summary().undo_count, 0);
    Ok(result?.gene_set_groups.unwrap())
}

#[test]
fn gene_set_groups_limma_joins_by_id_and_counts_each_eligible_gene_once() {
    let dir = tempfile::tempdir().unwrap();
    let fit = concat!(
        "feature_id\tlogFC\tadj.P.Val\n",
        "p6\t-1\t0.05\np1\t1\t0.05\np2\t1.1\t0.001\np3\t2\t0.3\n",
        "p4\t-1.5\t0.001\np5\t2\t0.05\np7\t0.9\t0.001\np8\t0\t0\np9\tNA\t0.01\n"
    );
    let annotations = concat!(
        "gene_id\tfeature_id\n",
        "A\tp1\nA\tp2\nB\tp3\nC\tp4\nC\tp5\nD\tp6\nE\tp7\nF\tp8\nG\tp9\n"
    );
    let mut r = request(dir.path(), fit, annotations);
    let up = inspect(&r).unwrap();
    assert_eq!(up, inspect(&r).unwrap());
    assert!(up.groups.is_empty() && up.tsv.is_none());
    assert_eq!(up.background_gene_ids, ["A", "B", "C", "D", "E", "F"]);
    assert_eq!(
        up.background_check
            .id_overlap
            .as_ref()
            .unwrap()
            .shared_gene_ids,
        ["A"]
    );
    let evidence = up.limma.as_ref().unwrap();
    assert_eq!(evidence.excluded_feature_count, 1);
    assert_eq!(evidence.multi_feature_gene_ids, ["A", "C"]);
    assert_eq!(evidence.conflicting_gene_ids, ["C"]);
    assert_eq!(evidence.features[8].status, Status::MissingMeasurement);
    assert_eq!(evidence.features[0].feature_id, "p1");
    assert_eq!(evidence.features[0].adj_p, Some(0.05));
    assert_eq!(evidence.contrast_sha256, sha256_prefixed_str(fit));
    assert_eq!(evidence.annotation_sha256, sha256_prefixed_str(annotations));
    assert!(GentleEngine::consistent_limma_evidence(&up));
    r["direction"] = json!("down");
    let down = inspect(&r).unwrap();
    assert_eq!(down.background_gene_ids, up.background_gene_ids);
    assert_eq!(
        down.background_check
            .id_overlap
            .as_ref()
            .unwrap()
            .shared_gene_ids,
        ["D"]
    );
    assert_ne!(
        down.background_check.foreground.resolution_sha256,
        up.background_check.foreground.resolution_sha256
    );
    r["min_abs_logfc"] = json!(0);
    r["direction"] = json!("up");
    let relaxed = inspect(&r).unwrap();
    assert_eq!(
        relaxed
            .background_check
            .id_overlap
            .as_ref()
            .unwrap()
            .shared_gene_ids,
        ["A", "E"]
    );
    r["min_abs_logfc"] = json!(30);
    let empty = inspect(&r).unwrap();
    assert_eq!(empty.background_gene_ids, up.background_gene_ids);
    assert_eq!(empty.background_check.foreground.distinct_gene_id_count, 0);
}

#[test]
fn gene_set_groups_limma_reports_unmatched_features_ambiguities_and_raw_source_digests() {
    let temp = tempfile::tempdir().unwrap();
    let fit =
        "feature_id\tlogFC\tadj.P.Val\n1\t3\t0.01\n2\t2\t0.04\n3\t-2\t0.01\n4\t1\t\n5\t2\t0\n";
    let annotation = "feature_id\tgene_id\n1\tA.1\n2\tB\n2\tC\n4\tD\n5\tX /// Y\n6\tF\n";
    let mut previous = None;
    for sep in ["\n", "\r\n"] {
        let fit = fit.replace('\n', sep);
        let annotation = annotation.replace('\n', sep);
        let r = request(temp.path(), &fit, &annotation);
        let report = inspect(&r).unwrap();
        assert_eq!(report.background_gene_ids, ["A.1"]);
        let e = report.limma.unwrap();
        assert_eq!(
            e.features.iter().map(|f| f.status).collect::<Vec<_>>(),
            [
                Status::Up,
                Status::AmbiguousAnnotation,
                Status::MissingAnnotation,
                Status::MissingMeasurement,
                Status::AmbiguousAnnotation,
                Status::AnnotationOnly,
            ]
        );
        assert_eq!(e.features[1].annotations, ["B", "C"]);
        assert_eq!(e.excluded_feature_count, 5);
        assert_eq!(e.contrast_sha256, sha256_prefixed_str(&fit));
        assert_eq!(e.annotation_sha256, sha256_prefixed_str(&annotation));
        if let Some(old) = previous.replace(e.contrast_sha256.clone()) {
            assert_ne!(old, e.contrast_sha256);
        }
    }
}

#[test]
fn gene_set_groups_limma_refuses_invalid_or_incomplete_requests() {
    let temp = tempfile::tempdir().unwrap();
    let header = "feature_id\tlogFC\tadj.P.Val\n";
    let anno = "feature_id\tgene_id\n1\tA\n";
    for bad in [
        "1\t2\t0.1\n1\t-2\t0.03\n",
        "1\tNaN\t0.1\n",
        "1\t2\t-1\n",
        "1\t2\t1.1\n",
        "1\t2\tInf\n",
        "\t2\t0.1\n",
        "1\t2\n",
        "",
    ] {
        let r = request(temp.path(), &format!("{header}{bad}"), anno);
        assert!(inspect(&r).is_err(), "{bad}");
    }
    let fit = format!("{header}1\t2\t0.03\n");
    for bad in [
        "feature_id\tgene_id\tgene_id\n1\tA\tB\n",
        "feature_id\tgene_symbol\n1\tA\n",
    ] {
        let r = request(temp.path(), &fit, bad);
        assert!(inspect(&r).is_err());
    }
    let r = request(temp.path(), &fit, anno);
    for (field, value) in [
        ("min_abs_logfc", json!(-1)),
        ("max_adj_p", json!(1.001)),
        ("contrast", json!("")),
        ("gene_column", json!("gene_symbol")),
    ] {
        let mut bad = r.clone();
        bad[field] = value;
        assert!(inspect(&bad).is_err());
    }
    for field in [
        "min_abs_logfc",
        "max_adj_p",
        "direction",
        "gene_column",
        "contrast",
    ] {
        let mut bad = r.clone();
        bad.as_object_mut().unwrap().remove(field);
        assert!(serde_json::from_value::<GeneSetLimmaRequest>(bad).is_err());
    }
    for args in [
        json!({"limma":r,"foreground":{"resolution_id":"extra"}}),
        json!({"limma":r,"format":"tsv"}),
        json!({"limma":r,"enrichment":"hypergeometric_bh"}),
    ] {
        let op = serde_json::from_value(json!({"InspectGeneSetGroups":args})).unwrap();
        assert!(GentleEngine::new().inspect_group_request(&op).is_err());
    }
}
