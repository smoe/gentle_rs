//! Synthetic reports generated through the G2/G3/G6 paths, never from downloaded arrays.

use super::super::{GeneSetBackgroundSource as Source, tests::panel};
use super::*;
use crate::engine::{Engine, Operation};
use gentle_protocol::gene_set_groups::{GeneSetEnrichmentMethod, GeneSetGroup, GeneSetGroupFormat};
use serde_json::json;
use std::fs;

fn report(fg: &[&str], bg: &[&str], groups: &[(&str, &[&str])]) -> GeneSetGroupsReport {
    let source = |name: &str, ids: &[&str]| Source::Report(Box::new(panel(name, ids)));
    let groups = groups
        .iter()
        .map(|(label, ids)| GeneSetGroup {
            label: label.to_string(),
            source: source(label, ids),
        })
        .collect::<Vec<_>>();
    GentleEngine::new()
        .compare_gene_set_groups(
            &source("list", fg),
            &source("background", bg),
            &groups,
            None,
            Some(GeneSetEnrichmentMethod::HypergeometricBh),
            GeneSetGroupFormat::Json,
        )
        .unwrap()
}

fn files(dir: &Path, sources: &[GeneSetGroupsReport]) -> GeneSetHeatmapRequest {
    let reports = sources
        .iter()
        .enumerate()
        .map(|(i, source)| {
            let path = dir.join(format!("R {i}.json"));
            let payload = match i {
                0 => json!(source),
                1 => json!({"result":{"gene_set_groups":source}}),
                _ => json!({"structuredContent":{"result":{"gene_set_groups":source}}}),
            };
            fs::write(&path, serde_json::to_vec(&payload).unwrap()).unwrap();
            HeatmapInput {
                label: format!("Sample {i}"),
                path: path.display().to_string(),
            }
        })
        .collect();
    GeneSetHeatmapRequest {
        reports,
        view: GroupHeatmapView::Groups,
        metric: HeatmapMetric::Fold,
        scale_max: None,
        format: HeatmapFormat::Json,
    }
}

const BACKGROUND: &[&str] = &["A", "B", "C", "D", "E", "F"];
const GROUPS: &[(&str, &[&str])] = &[("Z <&>", &["A", "B", "C", "D"]), ("=alpha", &["F"])];

#[test]
fn gene_set_heatmap_aligns_by_name_and_partitions_three_columns_without_mutation() {
    let dir = tempfile::tempdir().unwrap();
    let mut reversed = GROUPS.to_vec();
    reversed.reverse();
    let request = files(
        dir.path(),
        &[
            report(&["A", "B", "C"], BACKGROUND, GROUPS),
            report(&["A", "B", "D"], BACKGROUND, &reversed),
            report(&["A", "F"], BACKGROUND, GROUPS),
        ],
    );
    let mut engine = GentleEngine::new();
    let before = serde_json::to_value(engine.state()).unwrap();
    let revision = engine.mutation_revision();
    let result = engine
        .apply(Operation::InspectGeneSetHeatmap {
            request: Box::new(GeneSetHeatmapQuery::Reports(request.clone())),
        })
        .unwrap()
        .gene_set_heatmap
        .unwrap();
    assert_eq!(before, serde_json::to_value(engine.state()).unwrap());
    assert_eq!(revision, engine.mutation_revision());
    assert_eq!(engine.history_summary().undo_count, 0);
    assert_eq!(result.schema, GENE_SET_HEATMAP_SCHEMA);
    assert_eq!(
        *result,
        GentleEngine::inspect_gene_set_heatmap(&request).unwrap()
    );
    assert_eq!(result.rows.len(), 2);
    let row = &result.rows[0];
    assert_eq!(row.label, "Z <&>");
    assert_eq!(row.common_to_all.as_ref().unwrap(), &["A"]);
    assert_eq!(row.cells[0].only_here.as_ref().unwrap(), &["C"]);
    assert_eq!(row.cells[1].only_here.as_ref().unwrap(), &["D"]);
    assert_eq!(row.cells[1].shared_with_some.as_ref().unwrap(), &["B"]);
    assert!(row.cells[2].shared_with_some.as_ref().unwrap().is_empty());
    assert_eq!(
        result.columns[0].sha256,
        crate::digest_utils::sha256_prefixed_bytes(&fs::read(&request.reports[0].path).unwrap())
    );
}

#[test]
fn gene_set_heatmap_preserves_tested_zero_missing_and_counts_only_across_exports() {
    let dir = tempfile::tempdir().unwrap();
    let mut second = report(&["A"], BACKGROUND, &GROUPS[..1]);
    second.enrichment = None;
    second.groups[0].enrichment = None;
    let mut request = files(dir.path(), &[report(&["B"], BACKGROUND, GROUPS), second]);
    request.reports[0].label = "+A & B".into();
    request.format = HeatmapFormat::Svg;
    let svg_report = GentleEngine::inspect_gene_set_heatmap(&request).unwrap();
    let row = &svg_report.rows[1];
    let zero = GentleEngine::heatmap_tile(&row.cells[0], HeatmapMetric::Fold, 4.0);
    let missing = GentleEngine::heatmap_tile(&row.cells[1], HeatmapMetric::Fold, 4.0);
    assert_eq!(
        (zero.0.as_str(), missing.0.as_str()),
        ("0", "missing group")
    );
    assert_ne!(zero.1, missing.1);
    assert!(row.common_to_all.is_none());
    let svg = svg_report.svg.as_deref().unwrap();
    for token in [
        "Z &lt;&amp;&gt;",
        "+A &amp; B",
        "counts only",
        "missing group",
        ">0</text>",
    ] {
        assert!(svg.contains(token), "{token}");
    }
    request.format = HeatmapFormat::Tsv;
    request.metric = HeatmapMetric::AdjustedP;
    request.scale_max = Some(2.0);
    let data = GentleEngine::inspect_gene_set_heatmap(&request).unwrap();
    assert_eq!(data.rows, svg_report.rows);
    let tsv = data.tsv.as_deref().unwrap();
    let records = csv::ReaderBuilder::new()
        .delimiter(b'\t')
        .from_reader(tsv.as_bytes())
        .records()
        .collect::<Result<Vec<_>, _>>()
        .unwrap();
    assert_eq!(records.len(), 4);
    assert_eq!(&records[1][0], "'=alpha");
    assert_eq!(&records[1][1], "'+A & B");
    assert_eq!(&records[1][7], "0");
    assert_eq!(&records[1][11], "0");
    assert_eq!(&records[2][5], "counts_only");
    assert_eq!(&records[3][5], "missing_group");
    assert_eq!(&records[3][7], "");
    assert_eq!(&records[3][15], "");
    assert!(GentleEngine::gene_set_heatmap_svg(&data).contains("-log10(p)"));
}

#[test]
fn gene_set_heatmap_colour_ceiling_never_changes_values_or_turns_underflow_into_zero() {
    let dir = tempfile::tempdir().unwrap();
    let request = files(
        dir.path(),
        &[
            report(&["F"], BACKGROUND, GROUPS),
            report(&["B"], BACKGROUND, GROUPS),
        ],
    );
    let mut matrix = GentleEngine::inspect_gene_set_heatmap(&request).unwrap();
    let cell = &mut matrix.rows[1].cells[0];
    let (caption, saturated, _) = GentleEngine::heatmap_tile(cell, HeatmapMetric::Fold, 2.0);
    let (other, unsaturated, _) = GentleEngine::heatmap_tile(cell, HeatmapMetric::Fold, 12.0);
    assert_eq!(caption, "6");
    assert_eq!(caption, other);
    assert_ne!(saturated, unsaturated);
    let (p, colour, _) = GentleEngine::heatmap_tile(cell, HeatmapMetric::AdjustedP, 4.0);
    assert_ne!(caption, p);
    // Only the renderer is under test here. The G3 replay validator rejects edited reports.
    let stats = cell
        .source
        .as_mut()
        .unwrap()
        .enrichment
        .as_mut()
        .unwrap()
        .statistics
        .as_mut()
        .unwrap();
    stats.adjusted_p_value = None;
    stats.log10_adjusted_p_value = -401.0;
    let (p, underflow, _) = GentleEngine::heatmap_tile(cell, HeatmapMetric::AdjustedP, 4.0);
    assert_eq!(p, "10^(-401.0)");
    assert_ne!(colour, underflow);
}

#[test]
fn g12_distinguishes_absent_probe_data_from_no_conflict_and_refuses_mixed_releases() {
    let dir = tempfile::tempdir().unwrap();
    let a = report(&["A"], BACKGROUND, GROUPS);
    let mut b = report(&["B"], BACKGROUND, GROUPS);
    let mut request = files(dir.path(), &[a.clone(), b.clone()]);
    request.view = GroupHeatmapView::SharedGenes;
    let shared = GentleEngine::inspect_gene_set_heatmap(&request)
        .unwrap()
        .shared_genes
        .unwrap();
    let cell = &shared.rows[0].cells[1];
    assert_eq!(cell.member_groups, ["Z <&>"]);
    assert!(cell.hit_groups.is_empty() && cell.recorded_conflict.is_none());
    assert!(shared.pairs.is_empty());

    for audit in [
        &mut b.background_check.foreground,
        &mut b.background_check.background,
    ] {
        audit.context.as_mut().unwrap().annotation_release = Some("other".into());
    }
    for row in &mut b.groups {
        row.group.context.as_mut().unwrap().annotation_release = Some("other".into());
    }
    let mut request = files(dir.path(), &[a, b]);
    assert!(GentleEngine::inspect_gene_set_heatmap(&request).is_ok());
    request.view = GroupHeatmapView::SharedGenes;
    let error = GentleEngine::inspect_gene_set_heatmap(&request).unwrap_err();
    assert!(error.message.contains("references or indexes conflict"));
}

#[test]
fn gene_set_heatmap_withholds_shared_claims_for_changed_background_reference_or_definition() {
    let dir = tempfile::tempdir().unwrap();
    let a = report(&["A"], BACKGROUND, GROUPS);
    let mut other = report(&["B"], BACKGROUND, GROUPS);
    for audit in [
        &mut other.background_check.foreground,
        &mut other.background_check.background,
    ] {
        audit.context.as_mut().unwrap().annotation_release = Some("other".into());
    }
    for row in &mut other.groups {
        row.group.context.as_mut().unwrap().annotation_release = Some("other".into());
    }
    for (b, reason) in [
        (other, "References"),
        (
            report(&["B"], &["A", "B", "C", "D", "X", "F"], GROUPS),
            "Background",
        ),
    ] {
        let matrix =
            GentleEngine::inspect_gene_set_heatmap(&files(dir.path(), &[a.clone(), b])).unwrap();
        assert!(matrix.limitations.iter().any(|s| s.starts_with(reason)));
        assert!(matrix.rows.iter().all(|r| {
            r.common_to_all.is_none()
                && r.cells
                    .iter()
                    .all(|c| c.source.is_some() && c.only_here.is_none())
        }));
    }
    let b = report(
        &["B"],
        BACKGROUND,
        &[("Z <&>", &["A", "B", "C", "E"]), GROUPS[1]],
    );
    let matrix = GentleEngine::inspect_gene_set_heatmap(&files(dir.path(), &[a, b])).unwrap();
    assert!(matrix.rows[0].common_to_all.is_none());
    assert!(matrix.rows[1].common_to_all.as_ref().unwrap().is_empty());
}

#[test]
fn gene_set_heatmap_rejects_bad_partitions_statistics_duplicate_inputs_and_invalid_scale() {
    let dir = tempfile::tempdir().unwrap();
    let a = report(&["A", "F"], BACKGROUND, GROUPS);
    let b = report(&["B"], BACKGROUND, GROUPS);
    let mut bad = a.clone();
    bad.groups[0]
        .overlap
        .as_mut()
        .unwrap()
        .foreground_hit_gene_ids = vec!["B".into()];
    assert!(GentleEngine::inspect_gene_set_heatmap(&files(dir.path(), &[bad, b.clone()])).is_err());
    let mut bad = a.clone();
    bad.groups[0]
        .enrichment
        .as_mut()
        .unwrap()
        .statistics
        .as_mut()
        .unwrap()
        .adjusted_p_value = Some(0.0);
    assert!(GentleEngine::inspect_gene_set_heatmap(&files(dir.path(), &[bad, b.clone()])).is_err());
    let request = files(dir.path(), &[a, b]);
    let mut bad = request.clone();
    bad.reports[1].path = request.reports[0].path.clone();
    assert!(GentleEngine::inspect_gene_set_heatmap(&bad).is_err());
    let mut bad = request.clone();
    bad.reports[1].label = request.reports[0].label.clone();
    assert!(GentleEngine::inspect_gene_set_heatmap(&bad).is_err());
    for max in [0.0, 1001.0, f64::NAN] {
        let mut bad = request.clone();
        bad.scale_max = Some(max);
        assert!(GentleEngine::inspect_gene_set_heatmap(&bad).is_err());
    }
}

// Reuse the same synthetic G6 records in the inspector and MCP transport tests.
impl GentleEngine {
    pub(crate) fn synthetic_heatmap_request(dir: &Path) -> GeneSetHeatmapRequest {
        let fit = dir.join("fit.tsv");
        let map = dir.join("map.tsv");
        let catalog = dir.join("groups.gmt");
        fs::write(
            &fit,
            "feature_id\tlogFC\tadj.P.Val\r\np1\t2\t0.01\r\np2\t-2\t0.01\r\n",
        )
        .unwrap();
        fs::write(&map, "feature_id\tgene_id\np1\tA\np2\tB\n").unwrap();
        fs::write(&catalog, "Target\tna\tA\n").unwrap();
        let generate = |direction: &str, threshold: f64| {
            let op = serde_json::from_value(json!({"InspectGeneSetGroups":{
                "limma":{"contrast_path":fit,"annotation_path":map,"contrast":"T-C",
                    "gene_column":"gene_id","direction":direction,"min_abs_logfc":threshold,"max_adj_p":0.05},
                "catalog":{"path":catalog,"member_kind":"gene_id","provider_id":"lab","provider_version":"v1"},
                "enrichment":"hypergeometric_bh"
            }})).unwrap();
            Self::new().inspect_group_request(&op).unwrap()
        };
        let request = files(dir, &[generate("up", 1.0), generate("down", 1.5)]);
        for path in [fit, map, catalog] {
            fs::remove_file(path).unwrap();
        }
        request
    }
}

#[test]
fn gene_set_heatmap_limma_reopens_without_inputs_and_preserves_thresholds_and_id_only_status() {
    let dir = tempfile::tempdir().unwrap();
    let request = GentleEngine::synthetic_heatmap_request(dir.path());
    let matrix = GentleEngine::inspect_gene_set_heatmap(&request).unwrap();
    assert!(matrix.limitations.iter().any(|s| s.contains("thresholds")));
    assert!(matrix.rows[0].common_to_all.is_none());
    assert_eq!(
        matrix.columns[0].limma.as_ref().unwrap().features[0].log_fc,
        Some(2.0)
    );
    let tsv = GentleEngine::gene_set_heatmap_tsv(&matrix).unwrap();
    assert!(tsv.contains("\tid_only\tid_only\t1\t1\t1\t2\t"));
    assert!(tsv.contains("p1"));
}

#[test]
fn heatmap_svg_replaces_xml_forbidden_scalars_without_changing_report() {
    let dir = tempfile::tempdir().unwrap();
    let mut request = files(
        dir.path(),
        &[
            report(&["A", "B"], BACKGROUND, GROUPS),
            report(&["A", "D"], BACKGROUND, GROUPS),
        ],
    );
    let original = "A\u{fffe}B\u{ffff}C";
    request.reports[0].label = original.into();
    let result = GentleEngine::inspect_gene_set_heatmap(&request).unwrap();
    let svg = GentleEngine::gene_set_heatmap_svg(&result);
    assert!(svg.contains("A\u{fffd}B\u{fffd}C"));
    assert!(!svg.contains('\u{fffe}') && !svg.contains('\u{ffff}'));
    assert_eq!(result.columns[0].input.label, original);
    assert_eq!(display::escape("α&<\t\n\r\0"), "α&amp;&lt;\t\n\r\u{fffd}");
}
