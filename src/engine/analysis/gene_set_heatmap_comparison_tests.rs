//! Synthetic G6 contrasts exercise G9 composition without any original array files.

use super::*;
use std::fs;

fn comparison(dir: &Path) -> (GeneSetHeatmapReport, Vec<HeatmapSource>) {
    let request = GentleEngine::synthetic_gene_heatmap(dir);
    let mut inputs = request.reports.into_iter();
    let first = inputs.next().unwrap();
    let report = GentleEngine::decode_group_report(&fs::read(first.path).unwrap()).unwrap();
    let direct = GentleEngine::snapshot_group_report(&report, "From inspector".into()).unwrap();
    let second = inputs.next().unwrap();
    // Preserve the exact CRLF bytes of the CLI envelope, not a parsed and rewritten copy.
    let mut bytes = fs::read(&second.path).unwrap();
    bytes.extend_from_slice(b"\r\n");
    fs::write(&second.path, &bytes).unwrap();
    let sources = vec![
        HeatmapSource::File(second),
        HeatmapSource::Snapshot(direct),
        HeatmapSource::File(inputs.next().unwrap()),
    ];
    let (matrix, saved) =
        GentleEngine::compare_heatmap_sources(&sources, HeatmapMetric::Fold, None).unwrap();
    assert_eq!(saved[0].report_json.as_bytes(), bytes);
    assert_eq!(saved[0].sha256, sha256_prefixed_bytes(&bytes));
    assert_eq!(matrix.columns[1].input.label, "From inspector");
    for source in sources {
        if let HeatmapSource::File(file) = source {
            fs::remove_file(file.path).unwrap();
        }
    }
    (
        matrix,
        saved.into_iter().map(HeatmapSource::Snapshot).collect(),
    )
}

#[test]
fn heatmap_comparison_round_trip_preserves_order_settings_and_gene_evidence_without_files() {
    let dir = tempfile::tempdir().unwrap();
    let (mut matrix, sources) = comparison(dir.path());
    let path = dir.path().join("lab's comparison.json");
    let staged = GentleEngine::stage_heatmap_comparison(
        &path,
        &matrix,
        &sources,
        HeatmapMetric::AdjustedP,
        5.5,
    )
    .unwrap();
    assert!(!path.exists());
    staged.persist_noclobber(&path).unwrap();
    let (restored, saved) = GentleEngine::open_heatmap_comparison(&path).unwrap();
    matrix.metric = HeatmapMetric::AdjustedP;
    matrix.scale_max = 5.5;
    assert_eq!(restored, matrix);
    assert_eq!(saved[0].input.label, "Sample 1");
    assert_eq!(saved[1].input.label, "From inspector");
    let genes = |m| GentleEngine::project_gene_heatmap(m, "Target", &Default::default()).unwrap();
    assert_eq!(genes(&restored), genes(&matrix));
    assert_eq!(genes(&restored).rows[2].cells[0].features.len(), 2);
}

#[test]
fn heatmap_comparison_rejects_relabelled_reordered_or_replaced_inputs() {
    let dir = tempfile::tempdir().unwrap();
    let (matrix, sources) = comparison(dir.path());
    let path = dir.path().join("compare.json");
    GentleEngine::stage_heatmap_comparison(
        &path,
        &matrix,
        &sources,
        matrix.metric,
        matrix.scale_max,
    )
    .unwrap()
    .persist_noclobber(&path)
    .unwrap();
    let saved: HeatmapComparison = serde_json::from_slice(&fs::read(&path).unwrap()).unwrap();
    let refused = |changed: HeatmapComparison, reason: &str| {
        fs::write(&path, serde_json::to_vec(&changed).unwrap()).unwrap();
        let err = GentleEngine::open_heatmap_comparison(&path).unwrap_err();
        assert!(err.contains(reason), "{err}");
    };
    let mut changed = saved.clone();
    changed.reports[0].input.label = "another".into();
    refused(changed, "manifest");
    let mut changed = saved.clone();
    changed.reports.reverse();
    refused(changed, "manifest");
    let mut changed = saved.clone();
    Arc::make_mut(&mut changed.reports[0].report_json).push(' ');
    refused(changed, "checksum");
    let mut changed = saved;
    changed.reports[0].report_json = Arc::new("{}".into());
    changed.reports[0].sha256 = sha256_prefixed_bytes(b"{}");
    changed.manifest_sha256 = manifest_digest(&changed).unwrap();
    refused(changed, "Heatmap input");
}

#[test]
fn heatmap_comparison_requires_unique_labels_bytes_and_a_current_matrix() {
    let dir = tempfile::tempdir().unwrap();
    let (matrix, mut sources) = comparison(dir.path());
    let path = dir.path().join("out.json");
    let compare =
        |s: &[HeatmapSource]| GentleEngine::compare_heatmap_sources(s, HeatmapMetric::Fold, None);
    assert!(compare(&sources[..1]).is_err());
    let mut duplicate = sources[0].clone();
    assert!(
        compare(&[sources[0].clone(), duplicate.clone()])
            .unwrap_err()
            .contains("labels")
    );
    let HeatmapSource::Snapshot(ref mut entry) = duplicate else {
        panic!()
    };
    entry.input.label = "New name".into();
    assert!(
        compare(&[sources[0].clone(), duplicate])
            .unwrap_err()
            .contains("twice")
    );
    sources.swap(0, 1);
    assert!(
        GentleEngine::stage_heatmap_comparison(
            &path,
            &matrix,
            &sources,
            matrix.metric,
            matrix.scale_max
        )
        .is_err()
    );
    assert!(!path.exists());
}

#[test]
fn heatmap_comparison_matches_file_only_g7_and_never_overwrites() {
    let dir = tempfile::tempdir().unwrap();
    let request = GentleEngine::synthetic_heatmap_request(dir.path());
    let expected = GentleEngine::inspect_gene_set_heatmap(&request).unwrap();
    let sources = request
        .reports
        .into_iter()
        .map(HeatmapSource::File)
        .collect::<Vec<_>>();
    let (matrix, saved) =
        GentleEngine::compare_heatmap_sources(&sources, request.metric, request.scale_max).unwrap();
    assert_eq!(matrix, expected);
    let frozen = saved
        .into_iter()
        .map(HeatmapSource::Snapshot)
        .collect::<Vec<_>>();
    let path = dir.path().join("old.json");
    fs::write(&path, b"previous").unwrap();
    let stage = GentleEngine::stage_heatmap_comparison(
        &path,
        &matrix,
        &frozen,
        matrix.metric,
        matrix.scale_max,
    )
    .unwrap();
    assert!(stage.persist_noclobber(&path).is_err());
    assert_eq!(fs::read(path).unwrap(), b"previous");
}
