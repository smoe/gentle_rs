//! Synthetic feature tables and anchored project DNA; no reference cache or live lookup.

use super::*;
use crate::engine::PROVENANCE_METADATA_KEY;
use gb_io::seq::{Feature, Location};
use gentle_protocol::gene_set_heatmap::{HeatmapMetric, HeatmapSource};
use serde_json::json;
use std::fs;

fn annotated(dir: &Path, rows: &str) -> (GeneHeatmapColumn, LimmaFeature) {
    let path = dir.join("features with spaces.tsv");
    fs::write(&path, format!(
        "feature_id\tgene_id\tchrom\tstart\tstop\tstrand\texon_id\tjunction_start_edge\tjunction_stop_edge\tgenome_id\r\n{rows}"
    )).unwrap();
    let fit = dir.join("values.tsv");
    fs::write(
        &fit,
        "feature_id\tlogFC\tadj.P.Val\np1\t2\t0.01\np2\t-2\t0.01\n",
    )
    .unwrap();
    let catalog = dir.join("groups.gmt");
    fs::write(&catalog, "Target\tna\tA\tB\n").unwrap();
    let mut sources = Vec::new();
    for direction in ["up", "down"] {
        let op = serde_json::from_value(json!({"InspectGeneSetGroups":{
            "limma":{"contrast_path":fit,"annotation_path":path,"contrast":"T-C",
                "gene_column":"gene_id","direction":direction,"min_abs_logfc":1,"max_adj_p":0.05},
            "catalog":{"path":catalog,"member_kind":"gene_id","provider_id":"lab","provider_version":"1"}
        }})).unwrap();
        let report = GentleEngine::new().inspect_group_request(&op).unwrap();
        let snapshot = GentleEngine::snapshot_group_report(&report, direction.into()).unwrap();
        sources.push(HeatmapSource::Snapshot(snapshot));
    }
    let (matrix, _) =
        GentleEngine::compare_heatmap_sources(&sources, HeatmapMetric::Fold, None).unwrap();
    let genes = GentleEngine::project_gene_heatmap(&matrix, "Target", &Default::default()).unwrap();
    (
        genes.columns[0].clone(),
        genes.rows[0].cells[0].features[0].clone(),
    )
}

fn anchored() -> GentleEngine {
    let mut engine = GentleEngine::new();
    let mut anchors = Vec::new();
    for (id, strand, verified) in [("a", "+", true), ("b", "-", true), ("c", "+", false)] {
        let mut dna = DNAsequence::from_sequence(&"ACGT".repeat(25)).unwrap();
        dna.features_mut().push(Feature {
            kind: "exon".into(),
            location: Location::Join(vec![
                Location::simple_range(0, 8),
                Location::simple_range(21, 32),
            ]),
            qualifiers: vec![("exon_id".into(), Some("EX1".into()))],
        });
        engine.state_mut().sequences.insert(id.into(), dna);
        anchors.push(
            json!({"seq_id":id,"anchor_strand":strand,"anchor_verified":verified,
            "genome_id":"assembly.1","chromosome":"chr7","start_1based":101,"end_1based":200}),
        );
    }
    engine.state_mut().metadata.insert(
        PROVENANCE_METADATA_KEY.into(),
        json!({"genome_extractions":anchors}),
    );
    engine
}

const INTERVAL: &str = "p1\tA\t7\t104\t106\t+\tEX1\tNA\tNA\tassembly.1\r\np2\tB\t7\t160\t170\t-\tEX2\tNA\tNA\tassembly.1\r\n";

fn location() -> ProbeLocation {
    ProbeLocation {
        feature_id: "p1".into(),
        annotation_sha256: "synthetic".into(),
        chromosome: "7".into(),
        strand: None,
        exon_id: None,
        genome_id: Some("assembly.1".into()),
        geometry: ProbeGeometry::Interval(104, 106),
    }
}

#[test]
fn gene_probe_navigation_preserves_original_annotation_bytes_across_g6_to_g9() {
    let dir = tempfile::tempdir().unwrap();
    let (column, probe) = annotated(dir.path(), INTERVAL);
    let path = dir.path().join("features with spaces.tsv");
    let found = ProbeLocation::read(&path, &column, &probe).unwrap();
    assert_eq!(found.feature_id, "p1");
    assert_eq!(found.exon_id.as_deref(), Some("EX1"));
    assert_eq!(found.geometry, ProbeGeometry::Interval(104, 106));
    let original = fs::read_to_string(&path).unwrap();
    fs::write(&path, original.replace("\r\n", "\n")).unwrap();
    assert!(
        ProbeLocation::read(&path, &column, &probe)
            .unwrap_err()
            .contains("checksum")
    );
}

#[test]
fn gene_probe_navigation_refuses_conflicting_locations_wrong_ids_and_partial_junctions() {
    let dir = tempfile::tempdir().unwrap();
    let path = dir.path().join("features with spaces.tsv");
    let rows = format!("{INTERVAL}p1\tA\t7\t104\t107\t+\tEX1\tNA\tNA\tassembly.1\r\n");
    let (column, mut probe) = annotated(dir.path(), &rows);
    assert!(
        ProbeLocation::read(&path, &column, &probe)
            .unwrap_err()
            .contains("Multiple locations")
    );
    probe.feature_id = "P1".into();
    assert!(ProbeLocation::read(&path, &column, &probe).is_err());
    let partial = INTERVAL.replace("EX1\tNA\tNA", "EX1\t104\tNA");
    let (column, probe) = annotated(dir.path(), &partial);
    assert!(
        ProbeLocation::read(&path, &column, &probe)
            .unwrap_err()
            .contains("junction_stop_edge")
    );
    let (mut column, mut probe) = annotated(dir.path(), INTERVAL);
    column.limma.as_mut().unwrap().genome_id = Some("assembly.2".into());
    assert!(
        ProbeLocation::read(&path, &column, &probe)
            .unwrap_err()
            .contains("genome IDs")
    );
    probe.gene_id = None;
    assert!(ProbeLocation::read(&path, &column, &probe).is_err());
}

#[test]
fn gene_probe_navigation_keeps_all_anchors_and_only_overlapping_exon_segments() {
    let engine = anchored();
    let before = serde_json::to_value(engine.state()).unwrap();
    let mut loc = location();
    let targets = engine.probe_navigation_targets(&loc, "assembly.1").unwrap();
    let ranges = |list: &[ProbeFocus]| {
        list.iter()
            .map(|t| (t.seq_id.clone(), t.start, t.end_exclusive))
            .collect::<Vec<_>>()
    };
    assert_eq!(
        ranges(&targets),
        [
            ("a".to_string(), 3, 6),
            ("a".into(), 0, 8),
            ("b".into(), 94, 97)
        ]
    );
    assert!(targets[1].description.contains("EX1"));
    loc.geometry = ProbeGeometry::Interval(109, 121);
    assert!(
        engine
            .probe_navigation_targets(&loc, "assembly.1")
            .unwrap()
            .iter()
            .all(|t| t.exon.is_none())
    );
    assert_eq!(before, serde_json::to_value(engine.state()).unwrap());
}

#[test]
fn gene_probe_navigation_junction_selects_individual_edges_in_both_orientations() {
    let dir = tempfile::tempdir().unwrap();
    let (column, probe) = annotated(
        dir.path(),
        &INTERVAL.replace("EX1\tNA\tNA", "EX1\t190\t111"),
    );
    let loc = ProbeLocation::read(
        &dir.path().join("features with spaces.tsv"),
        &column,
        &probe,
    )
    .unwrap();
    assert_eq!(loc.geometry, ProbeGeometry::Junction(190, 111));
    let targets = anchored()
        .probe_navigation_targets(&loc, "assembly.1")
        .unwrap();
    assert_eq!(
        targets
            .iter()
            .map(|t| (t.start, t.end_exclusive))
            .collect::<Vec<_>>(),
        [(89, 90), (10, 11), (10, 11), (89, 90)]
    );
}

#[test]
fn gene_probe_navigation_refuses_truncation_wrong_reference_and_stale_sequence() {
    let mut engine = anchored();
    let mut loc = location();
    assert!(engine.probe_navigation_targets(&loc, "assembly.2").is_err());
    loc.geometry = ProbeGeometry::Junction(100, 109);
    assert!(engine.probe_navigation_targets(&loc, "assembly.1").is_err());
    loc.geometry = ProbeGeometry::Interval(101, 200);
    let target = engine
        .probe_navigation_targets(&loc, "assembly.1")
        .unwrap()
        .remove(0);
    assert_eq!((target.start, target.end_exclusive), (0, 100));
    let dna = engine.state().sequences["a"].clone();
    assert!(target.matches(&engine, "a", &dna));
    assert!(!target.matches(&engine, "b", &dna));
    assert!(!target.matches(
        &engine,
        "a",
        &DNAsequence::from_sequence(&"T".repeat(100)).unwrap()
    ));
    engine.state_mut().sequences.remove("a");
    assert!(!target.matches(&engine, "a", &dna));
}

#[cfg(feature = "desktop-gui")]
#[test]
fn gene_probe_navigation_focus_selects_local_interval_without_changing_project() {
    use std::sync::{Arc, RwLock};
    let engine = anchored();
    let focus = engine
        .probe_navigation_targets(&location(), "assembly.1")
        .unwrap()
        .remove(0);
    let before = serde_json::to_value(engine.state()).unwrap();
    let dna = engine.state().sequences["a"].clone();
    let engine = Arc::new(RwLock::new(engine));
    let mut window = crate::window::Window::new_dna(dna, "a".into(), engine.clone());
    let mut stale = focus.clone();
    stale.seq_id = "b".into();
    let selection = window.selection_range_0based();
    window.focus_heatmap_probe(stale);
    assert_eq!(window.sequence_open_error(), None);
    assert_eq!(window.selection_range_0based(), selection);
    window.focus_heatmap_probe(focus);
    assert_eq!(window.selection_range_0based(), Some((3, 6)));
    assert_eq!(
        before,
        serde_json::to_value(engine.read().unwrap().state()).unwrap()
    );
}
