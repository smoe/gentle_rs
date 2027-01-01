//! Hand-written G6 inputs for within-column hit intersections. No array fit or remote files.

use super::*;
use serde_json::json;
use std::fs;

impl GentleEngine {
    pub(crate) fn synthetic_shared_genes(dir: &Path) -> GeneSetHeatmapRequest {
        let fit = dir.join("saved values.tsv");
        let map = dir.join("map.tsv");
        let catalog = dir.join("groups.gmt");
        fs::write(&map, "feature_id\tgene_id\na1\tA\na2\tA\nb1\tB\nb2\tB\nc1\tC\nc2\tC\nd\tD\ne\tE\nx1\tX\nx2\tX\n").unwrap();
        fs::write(&fit, "feature_id\tlogFC\tadj.P.Val\na1\t2\t0.01\na2\t3\t0.02\nb1\t2\t0.01\nb2\t-0.1\t0.01\nc1\t2\t0.01\nc2\t-2\t0.03\nd\t-3\t0.01\ne\t2\t0.01\nx1\t2\t0.01\nx2\t-3\t0.01\n").unwrap();
        let mut reports = Vec::new();
        for (i, groups) in [
            "Beta\tna\tC\tA\nAlpha\tna\tA\tB\tC\tD\tE\n",
            "Alpha\tna\tA\tD\nGamma\tna\tB\tE\n",
        ]
        .into_iter()
        .enumerate()
        {
            fs::write(&catalog, groups).unwrap();
            let op = serde_json::from_value(json!({"InspectGeneSetGroups":{
                "limma":{"contrast_path":fit,"annotation_path":map,"contrast":format!("time {i}"),
                    "gene_column":"gene_id","direction":"up","min_abs_logfc":1,"max_adj_p":0.05},
                "catalog":{"path":catalog,"member_kind":"gene_id","provider_id":"lab","provider_version":"1"}
            }})).unwrap();
            let source = Self::new().inspect_group_request(&op).unwrap();
            let path = dir.join(format!("Report {i}.json"));
            fs::write(&path, serde_json::to_vec(&source).unwrap()).unwrap();
            reports.push(HeatmapInput {
                label: format!("Time {i}"),
                path: path.display().to_string(),
            });
        }
        for path in [fit, map, catalog] {
            fs::remove_file(path).unwrap();
        }
        GeneSetHeatmapRequest {
            reports,
            view: GroupHeatmapView::SharedGenes,
            metric: HeatmapMetric::Fold,
            scale_max: None,
            format: HeatmapFormat::Json,
        }
    }
}

fn overview() -> Box<SharedGeneOverview> {
    let dir = tempfile::tempdir().unwrap();
    let request = GentleEngine::synthetic_shared_genes(dir.path());
    GentleEngine::inspect_gene_set_heatmap(&request)
        .unwrap()
        .shared_genes
        .unwrap()
}

#[test]
fn g12_counts_unique_hit_groups_and_never_forms_pairs_across_columns() {
    let r = overview();
    assert_eq!(r.schema, SHARED_GENES_SCHEMA);
    let ids: Vec<_> = r.rows.iter().map(|row| row.gene_id.as_str()).collect();
    assert_eq!(ids, ["A", "B", "E", "C"]);
    let a = &r.rows[0];
    assert_eq!((a.max_hit_groups, a.hit_columns), (2, 2));
    assert_eq!(a.cells[0].hit_groups, ["Alpha", "Beta"]);
    assert_eq!(a.cells[1].hit_groups, ["Alpha"]);
    let b = &r.rows[1];
    assert_eq!((b.max_hit_groups, b.hit_columns), (1, 2));
    assert_eq!(b.cells[1].hit_groups, ["Gamma"]);
    assert_eq!(r.pairs.len(), 1);
    let p = &r.pairs[0];
    assert_eq!(
        (p.column.as_str(), p.left.as_str(), p.right.as_str()),
        ("Time 0", "Alpha", "Beta")
    );
    assert_eq!(p.gene_ids, ["A"]);
    assert_eq!(r.columns[0].missing_groups, ["Gamma"]);
    assert_eq!(r.columns[1].missing_groups, ["Beta"]);
    assert!(r.limitations.iter().any(|s| s.contains("ID-only")));
}

#[test]
fn g12_retains_qualifying_probe_conflicts_without_promoting_them_to_hits() {
    let r = overview();
    let c = r.rows.iter().find(|row| row.gene_id == "C").unwrap();
    assert_eq!((c.max_hit_groups, c.hit_columns), (0, 0));
    let cell = &c.cells[0];
    assert_eq!(cell.member_groups, ["Alpha", "Beta"]);
    assert!(cell.hit_groups.is_empty() && cell.in_background);
    assert_eq!(cell.recorded_conflict, Some(true));
    let probes: Vec<_> = cell
        .opposing_probes
        .iter()
        .map(|f| (f.feature_id.as_str(), f.log_fc))
        .collect();
    assert_eq!(probes, [("c1", Some(2.0)), ("c2", Some(-2.0))]);
    assert!(c.cells[1].member_groups.is_empty());
    assert_eq!(r.columns[0].conflicts_without_group, ["X"]);
    assert_eq!(r.columns[1].conflicts_without_group, ["C", "X"]);
    // A negative value below the saved threshold is not an opposing call.
    let b = r.rows.iter().find(|row| row.gene_id == "B").unwrap();
    assert_eq!(b.cells[0].recorded_conflict, Some(false));
    assert!(b.cells[0].opposing_probes.is_empty());
}

#[test]
fn g12_empty_selection_withholds_membership_but_keeps_saved_conflict_evidence() {
    let dir = tempfile::tempdir().unwrap();
    // A selected X outside Target would make this a counted zero, not an empty foreground.
    let source = GentleEngine::synthetic_gene_heatmap_with_outside_log_fc(dir.path(), 0);
    let matrix = GentleEngine::inspect_gene_set_heatmap(&GeneSetHeatmapRequest {
        reports: source.reports,
        view: GroupHeatmapView::SharedGenes,
        metric: HeatmapMetric::Fold,
        scale_max: None,
        format: HeatmapFormat::Json,
    })
    .unwrap();
    let foreground = &matrix.columns[1].background_check.foreground;
    assert_eq!(foreground.distinct_gene_id_count, 0);
    let overview = matrix.shared_genes.unwrap();
    assert!(overview.pairs.is_empty());
    assert_eq!(overview.columns[1].uncounted_groups, ["Target"]);
    assert!(overview.columns[1].missing_groups.is_empty());
    let row = overview.rows.iter().find(|row| row.gene_id == "C").unwrap();
    assert_eq!(row.cells[0].member_groups, ["Target"]);
    assert!(row.cells[1].member_groups.is_empty());
    assert_eq!(row.cells[1].recorded_conflict, Some(true));
    assert_eq!(overview.columns[1].conflicts_without_group, ["C"]);
    assert_eq!(row.cells[2].recorded_conflict, Some(false));
}

#[test]
fn g12_replays_frozen_inputs_and_leaves_default_group_output_unchanged() {
    let dir = tempfile::tempdir().unwrap();
    let mut request = GentleEngine::synthetic_shared_genes(dir.path());
    let expected = GentleEngine::inspect_gene_set_heatmap(&request).unwrap();
    request.view = GroupHeatmapView::Groups;
    let original = GentleEngine::inspect_gene_set_heatmap(&request).unwrap();
    assert!(json!(request).get("view").is_none());
    assert!(json!(original).get("shared_genes").is_none());
    assert_eq!(original.rows, expected.rows);
    let path = GentleEngine::freeze_test_heatmap(dir.path(), &request.reports);
    let replay = GentleEngine::inspect_gene_set_heatmap_query(&GeneSetHeatmapQuery::Comparison {
        comparison: path.display().to_string(),
        view: GroupHeatmapView::SharedGenes,
        metric: None,
        scale_max: None,
        format: HeatmapFormat::Json,
    })
    .unwrap();
    assert_eq!(replay.shared_genes, expected.shared_genes);
}

#[test]
fn g12_exports_preserve_sources_conflicts_and_nonempty_pairs() {
    let mut r = overview();
    r.columns[1].input.label = "Lab's <&>".into();
    let svg = GentleEngine::shared_genes_svg(&r);
    assert!(svg.contains("Lab&apos;s &lt;&amp;&gt;") && svg.contains(">!</text>"));
    assert!(svg.contains("Alpha + Beta | 1: A"));
    assert!(svg.contains(&r.columns[0].sha256));
    let tsv = GentleEngine::shared_genes_tsv(&r).unwrap();
    let mut reader = csv::ReaderBuilder::new()
        .delimiter(b'\t')
        .from_reader(tsv.as_bytes());
    let rows = reader
        .deserialize::<BTreeMap<String, String>>()
        .collect::<Result<Vec<_>, _>>()
        .unwrap();
    assert_eq!(rows.len(), 1 + 2 + 8 + 1);
    let pair = rows.iter().find(|r| r["scope"] == "pair").unwrap();
    assert_eq!(pair["shared_gene_ids_json"], r#"["A"]"#);
    assert_eq!(pair["source_sha256"], r.columns[0].sha256);
    let c = rows
        .iter()
        .find(|r| r["gene_id"] == "C" && r["column"] == "Time 0")
        .unwrap();
    assert_eq!(c["recorded_conflict"], "true");
    assert_eq!(c["hit_groups_json"], "[]");
    assert!(c["opposing_probes_json"].contains("c2"));
}

#[test]
fn g12_refuses_excess_pair_fanout_instead_of_truncating() {
    let mut r = overview();
    r.rows[0].cells[0].hit_groups = (0..449).map(|i| format!("Group {i}")).collect();
    let mut budget = usize::MAX;
    assert!(collect_pairs(&r.columns, &r.rows, &mut budget).is_err());
    assert_eq!(budget, usize::MAX);
}
