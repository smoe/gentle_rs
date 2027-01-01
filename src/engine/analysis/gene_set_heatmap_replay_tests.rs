//! G11: replay synthetic G6 results after removing the individual report files.

use super::*;
use crate::engine::{Engine, Operation};
use gentle_protocol::gene_heatmap::{GeneHeatmapFilter, GeneHeatmapOptions, GeneHeatmapQuery};
use serde_json::json;
use std::{fs, path::PathBuf};

impl GentleEngine {
    /// Only call with reports generated in the current test's private directory.
    pub(crate) fn freeze_test_heatmap(dir: &Path, inputs: &[HeatmapInput]) -> PathBuf {
        let files = inputs
            .iter()
            .cloned()
            .map(HeatmapSource::File)
            .collect::<Vec<_>>();
        let (matrix, saved) =
            Self::compare_heatmap_sources(&files, HeatmapMetric::AdjustedP, Some(5.5)).unwrap();
        let snapshots = saved
            .into_iter()
            .map(HeatmapSource::Snapshot)
            .collect::<Vec<_>>();
        let path = dir.join("Lab's saved comparison.json");
        Self::stage_heatmap_comparison(&path, &matrix, &snapshots, matrix.metric, matrix.scale_max)
            .unwrap()
            .persist_noclobber(&path)
            .unwrap();
        for input in inputs {
            assert_eq!(Path::new(&input.path).parent(), Some(dir));
            fs::remove_file(&input.path).unwrap();
        }
        path
    }
}

#[test]
fn g11_group_replay_preserves_all_formats_and_overrides_only_requested_colours() {
    let dir = tempfile::tempdir().unwrap();
    let mut request = GentleEngine::synthetic_heatmap_request(dir.path());
    request.metric = HeatmapMetric::AdjustedP;
    request.scale_max = Some(5.5);
    let expected = [HeatmapFormat::Json, HeatmapFormat::Tsv, HeatmapFormat::Svg].map(|format| {
        request.format = format;
        (
            format,
            GentleEngine::inspect_gene_set_heatmap(&request).unwrap(),
        )
    });
    let path = GentleEngine::freeze_test_heatmap(dir.path(), &request.reports);
    let bytes = fs::read(&path).unwrap();
    let query = |metric, scale_max, format| GeneSetHeatmapQuery::Comparison {
        comparison: path.to_str().unwrap().into(),
        view: GroupHeatmapView::Groups,
        metric,
        scale_max,
        format,
    };
    for (format, original) in expected {
        let result =
            GentleEngine::inspect_gene_set_heatmap_query(&query(None, None, format)).unwrap();
        assert_eq!(result, original);
    }
    let inspect = |metric, scale| {
        GentleEngine::inspect_gene_set_heatmap_query(&query(metric, scale, HeatmapFormat::Json))
    };
    let fold = inspect(Some(HeatmapMetric::Fold), None).unwrap();
    assert_eq!((fold.metric, fold.scale_max), (HeatmapMetric::Fold, 5.5));
    let scaled = inspect(None, Some(8.0)).unwrap();
    assert_eq!(
        (scaled.metric, scaled.scale_max),
        (HeatmapMetric::AdjustedP, 8.0)
    );
    assert_eq!(fold.rows, scaled.rows);
    assert!(inspect(None, Some(0.5)).is_err());
    assert_eq!(fs::read(path).unwrap(), bytes);
}

#[test]
fn g11_gene_replay_retains_filters_missingness_and_independent_logfc_scale() {
    let dir = tempfile::tempdir().unwrap();
    let mut req = GentleEngine::synthetic_gene_heatmap(dir.path());
    let expected = [
        (GeneHeatmapFilter::All, HeatmapFormat::Json),
        (GeneHeatmapFilter::Selected, HeatmapFormat::Json),
        (GeneHeatmapFilter::Multiple, HeatmapFormat::Tsv),
        (GeneHeatmapFilter::Conflicts, HeatmapFormat::Svg),
        (GeneHeatmapFilter::Missing, HeatmapFormat::Tsv),
    ]
    .map(|(filter, format)| {
        req.options.filter = filter;
        req.format = format;
        (
            filter,
            format,
            GentleEngine::inspect_gene_heatmap(&req).unwrap(),
        )
    });
    let path = GentleEngine::freeze_test_heatmap(dir.path(), &req.reports);
    let mut engine = GentleEngine::new();
    let before = serde_json::to_value(engine.state()).unwrap();
    let revision = engine.mutation_revision();
    for (filter, format, original) in expected {
        let query = GeneHeatmapQuery::Comparison {
            comparison: path.to_str().unwrap().into(),
            group: req.group.clone(),
            probe_audit: None,
            options: GeneHeatmapOptions {
                filter,
                ..Default::default()
            },
            format,
        };
        let report = engine
            .apply(Operation::InspectGeneHeatmap {
                request: Box::new(query),
            })
            .unwrap()
            .gene_heatmap
            .unwrap();
        assert_eq!(*report, original);
        assert_eq!(report.scale_max, 2.0);
        assert!(!report.rows.is_empty());
    }
    assert_eq!(engine.mutation_revision(), revision);
    assert_eq!(serde_json::to_value(engine.state()).unwrap(), before);
}

#[test]
fn g11_replay_rejects_projection_unknown_group_and_tampered_snapshot() {
    let dir = tempfile::tempdir().unwrap();
    let req = GentleEngine::synthetic_gene_heatmap(dir.path());
    let path = GentleEngine::freeze_test_heatmap(dir.path(), &req.reports);
    let genes = |group: &str| {
        GentleEngine::inspect_gene_heatmap_query(&GeneHeatmapQuery::Comparison {
            comparison: path.to_str().unwrap().into(),
            group: group.into(),
            probe_audit: None,
            options: Default::default(),
            format: HeatmapFormat::Json,
        })
    };
    let groups = || {
        GentleEngine::inspect_gene_set_heatmap_query(&GeneSetHeatmapQuery::Comparison {
            comparison: path.to_str().unwrap().into(),
            view: GroupHeatmapView::Groups,
            metric: None,
            scale_max: None,
            format: HeatmapFormat::Json,
        })
    };
    assert!(
        genes("target")
            .unwrap_err()
            .message
            .contains("Unknown group")
    );
    let projected = groups().unwrap();
    let mut saved: HeatmapComparison = serde_json::from_slice(&fs::read(&path).unwrap()).unwrap();
    Arc::make_mut(&mut saved.reports[1].report_json).push(' ');
    fs::write(&path, serde_json::to_vec(&saved).unwrap()).unwrap();
    assert!(groups().unwrap_err().message.contains("checksum"));
    assert!(genes("Target").unwrap_err().message.contains("checksum"));
    fs::write(&path, serde_json::to_vec(&projected).unwrap()).unwrap();
    assert!(groups().is_err());
    assert!(genes("Target").is_err());
}

#[test]
fn g11_operation_json_requires_one_source_and_preserves_legacy_wire_shape() {
    for (name, mut request) in [
        (
            "InspectGeneSetHeatmap",
            json!({"metric":"fold","scale_max":null,"format":"json"}),
        ),
        (
            "InspectGeneHeatmap",
            json!({"group":"Target","format":"json",
            "options":{"filter":"all","sort":"gene_id","search":"","scale_max":null}}),
        ),
    ] {
        let op = |r: &serde_json::Value| json!({(name):{"request":r}});
        let parse = |r: &serde_json::Value| serde_json::from_value::<Operation>(op(r));
        assert!(parse(&request).is_err());
        request["reports"] = json!([{"label":"A","path":"a"},{"label":"B","path":"b"}]);
        assert_eq!(
            serde_json::to_value(parse(&request).unwrap()).unwrap(),
            op(&request)
        );
        request["comparison"] = json!("local.json");
        let error = parse(&request).unwrap_err().to_string();
        assert!(
            error.contains("reports") && error.contains("comparison"),
            "{error}"
        );
        request["reports"] = json!([]);
        assert!(parse(&request).is_err());
        request.as_object_mut().unwrap().remove("reports");
        assert!(parse(&request).is_ok());
        request["unknown"] = json!(1);
        assert!(parse(&request).is_err());
    }
}
