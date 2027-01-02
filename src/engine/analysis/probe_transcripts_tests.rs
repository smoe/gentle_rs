//! Handwritten competitors for the G13 temporary probes and G14 anchored windows.
//! c1 covers local 4..6; the two c2 edges are at 90 and 11 on window a.
use super::maps::request;
use super::*;
use crate::engine::{Engine, Operation};
use gentle_protocol::gene_set_heatmap::HeatmapFormat;
use gentle_protocol::probe_transcripts::{
    PROBE_TRANSCRIPT_MATRIX_SCHEMA, ProbeModelScope as Scope, ProbeTranscriptMatch as Hit,
};

fn transcript(id: &str, ranges: &[(i64, i64)]) -> Feature {
    let mut parts: Vec<_> = ranges
        .iter()
        .map(|&(a, b)| Location::simple_range(a - 1, b))
        .collect();
    Feature {
        kind: "mRNA".into(),
        location: if parts.len() == 1 {
            parts.remove(0)
        } else {
            Location::Join(parts)
        },
        qualifiers: vec![
            ("transcript_id".into(), Some(id.into())),
            ("gene_id".into(), Some("C".into())),
        ],
    }
}

fn features(engine: &mut GentleEngine) -> &mut Vec<Feature> {
    engine
        .state_mut()
        .sequences
        .get_mut("a")
        .unwrap()
        .features_mut()
}

impl GentleEngine {
    pub(crate) fn synthetic_probe_transcript_project() -> Self {
        let mut engine = anchored();
        features(&mut engine).extend([
            transcript("T3", &[(1, 5), (80, 100)]),
            transcript("T1", &[(1, 11), (90, 100)]),
            transcript("T2", &[(1, 11), (30, 40), (90, 100)]),
        ]);
        engine
    }
}

#[test]
fn g17_intervals_and_adjacent_edges_are_separate_from_saved_expression() {
    let dir = tempfile::tempdir().unwrap();
    let mut engine = GentleEngine::synthetic_probe_transcript_project();
    let req = request(dir.path());
    let saved = engine.inspect_gene_expression_map("a", &req).unwrap();
    let before = json!(engine.state());
    let revision = engine.mutation_revision();
    let report = engine
        .apply(Operation::InspectProbeTranscriptMatrix {
            seq_id: "a".into(),
            request: Box::new(req),
        })
        .unwrap()
        .probe_transcript_matrix
        .unwrap();
    assert_eq!(report.schema, PROBE_TRANSCRIPT_MATRIX_SCHEMA);
    assert_eq!(report.source, saved);
    assert_eq!(report.rows.len(), 2);
    assert_eq!(
        report
            .transcripts
            .iter()
            .map(|t| t.transcript_id.as_deref().unwrap())
            .collect::<Vec<_>>(),
        ["T1", "T2", "T3"]
    );
    let interval = &report.rows[0];
    assert_eq!(interval.feature_id, "c1");
    assert_eq!(interval.scope, Scope::SharedSubset);
    assert_eq!(interval.cells[0].kind, Hit::FullExon);
    assert_eq!(interval.cells[0].overlap_bp, Some(3));
    assert_eq!(interval.cells[2].kind, Hit::PartialExon);
    assert_eq!(interval.cells[2].overlap_bp, Some(2));
    let j = &report.rows[1];
    assert_eq!(j.scope, Scope::OneOfMany);
    assert_eq!(j.cells[0].kind, Hit::ExactJunction);
    assert_eq!(j.cells[0].exon_ordinals, [1, 2]);
    assert_eq!(j.cells[0].overlap_bp, None);
    assert_eq!(j.cells[1].kind, Hit::NonAdjacentEdges);
    assert_eq!(j.cells[1].exon_ordinals, [1, 3]);
    assert_eq!(j.cells[2].kind, Hit::NoMatch);
    assert_eq!(json!(engine.state()), before);
    assert_eq!(engine.mutation_revision(), revision);
    assert_eq!(engine.history_summary().undo_count, 0);
}

#[test]
fn g17_reverse_anchor_and_complement_preserve_exon_order_and_edge_coordinates() {
    let dir = tempfile::tempdir().unwrap();
    let mut engine = anchored();
    let mut tx = transcript("reverse", &[(1, 11), (90, 100)]);
    tx.location = Location::Complement(Box::new(tx.location));
    engine
        .state_mut()
        .sequences
        .get_mut("b")
        .unwrap()
        .features_mut()
        .push(tx);
    let r = engine
        .inspect_probe_transcript_matrix("b", &request(dir.path()))
        .unwrap();
    assert_eq!(r.transcripts[0].local_strand, Some('-'));
    assert_eq!(r.transcripts[0].exons_1based, [[90, 100], [1, 11]]);
    assert_eq!(
        r.source.lanes[0].probes[1].local_1based,
        Some(ProbeGeometry::Junction(11, 90))
    );
    assert_eq!(r.rows[0].cells[0].exon_ordinals, [1]);
    assert_eq!(r.rows[1].cells[0].kind, Hit::ExactJunction);
    assert_eq!(r.rows[1].scope, Scope::SingleModel);
}

#[test]
fn g17_bare_span_is_not_an_exon_and_exact_child_links_restore_a_model() {
    let dir = tempfile::tempdir().unwrap();
    let mut engine = anchored();
    let req = request(dir.path());
    features(&mut engine).extend([
        transcript("a", &[(1, 11), (90, 100)]),
        transcript("b", &[(1, 100)]),
    ]);
    let first = engine.inspect_probe_transcript_matrix("a", &req).unwrap();
    assert_eq!(
        first.transcripts[1].issue.as_deref(),
        Some("span_without_exons")
    );
    assert_eq!(first.rows[1].cells[1].kind, Hit::Unknown);
    assert_eq!(first.rows[1].scope, Scope::Unresolved);
    for range in [(1, 11), (90, 100)] {
        let mut exon = transcript("b", &[range]);
        exon.kind = "exon".into();
        exon.qualifiers[0].0 = "Parent".into();
        features(&mut engine).push(exon);
    }
    let linked = engine.inspect_probe_transcript_matrix("a", &req).unwrap();
    assert_ne!(linked.annotation_sha256, first.annotation_sha256);
    assert_eq!(linked.source.dna_sha256, first.source.dna_sha256);
    assert_eq!(linked.rows[1].scope, Scope::AllModels);
    assert_eq!(linked.rows[1].cells[1].kind, Hit::ExactJunction);
}

#[test]
fn g17_no_gene_substrings_label_fallback_or_silent_duplicate_selection() {
    let dir = tempfile::tempdir().unwrap();
    let req = request(dir.path());
    let mut engine = anchored();
    let mut other = transcript("C", &[(1, 11), (90, 100)]);
    other.qualifiers[1].1 = Some("C2".into());
    other.qualifiers.push(("label".into(), Some("C".into())));
    features(&mut engine).push(other);
    assert!(engine.inspect_probe_transcript_matrix("a", &req).is_err());
    features(&mut engine).extend([
        transcript("T", &[(1, 11), (90, 100)]),
        transcript("T", &[(1, 12), (90, 100)]),
    ]);
    let r = engine.inspect_probe_transcript_matrix("a", &req).unwrap();
    assert_eq!(r.transcripts.len(), 2);
    assert!(
        r.transcripts
            .iter()
            .all(|t| t.issue.as_deref() == Some("duplicate_transcript_id"))
    );
    assert!(r.rows.iter().all(|row| row.scope == Scope::Unresolved));
}

#[test]
fn g17_invalid_and_inconsistent_exon_chains_cannot_make_a_probe_distinguishing() {
    let dir = tempfile::tempdir().unwrap();
    let mut engine = GentleEngine::synthetic_probe_transcript_project();
    let mut exon = transcript("T1", &[(1, 10)]);
    exon.kind = "exon".into();
    let mut mixed = transcript("T4", &[(1, 11), (90, 100)]);
    mixed.location = Location::Join(vec![
        Location::simple_range(0, 11),
        Location::Complement(Box::new(Location::simple_range(89, 100))),
    ]);
    features(&mut engine).extend([exon, mixed, transcript("T5", &[(1, 11), (12, 30)])]);
    let r = engine
        .inspect_probe_transcript_matrix("a", &request(dir.path()))
        .unwrap();
    assert_eq!(
        r.transcripts[0].issue.as_deref(),
        Some("inconsistent_exon_chain")
    );
    assert_eq!(
        r.transcripts[3].issue.as_deref(),
        Some("mixed_or_unknown_strand")
    );
    assert_eq!(
        r.transcripts[4].issue.as_deref(),
        Some("overlapping_or_touching_exons")
    );
    assert_eq!(r.rows[1].scope, Scope::Unresolved);
    assert_eq!(r.rows[1].cells[1].kind, Hit::NonAdjacentEdges);
}

#[test]
fn g17_interval_across_gap_and_shifted_edges_do_not_count_as_junctions() {
    let dir = tempfile::tempdir().unwrap();
    let engine = GentleEngine::synthetic_probe_transcript_project();
    let req = request(dir.path());
    fs::write(&req.probe_audit.coordinates_path,
        "feature_id\tgene_id\tchrom\tstart\tstop\tjunction_start_edge\tjunction_stop_edge\nc1\tC\t7\t110\t191\tNA\tNA\nc2\tC\t7\tNA\tNA\t111\t191\n").unwrap();
    let r = engine.inspect_probe_transcript_matrix("a", &req).unwrap();
    let a = &r.rows[0].cells[0];
    assert_eq!(a.kind, Hit::PartialExon);
    assert_eq!(a.exon_ordinals, [1, 2]);
    assert_eq!(a.overlap_bp, Some(4));
    assert_eq!(r.rows[1].cells[0].kind, Hit::UnpairedEdge);
    assert_eq!(r.rows[1].scope, Scope::NoExactMatch);
}

#[test]
fn g17_unconfirmed_coordinates_are_unknown_and_changed_sources_are_refused() {
    let dir = tempfile::tempdir().unwrap();
    let engine = GentleEngine::synthetic_probe_transcript_project();
    let mut req = request(dir.path());
    fs::write(
        &req.probe_audit.coordinates_path,
        "feature_id\tgene_id\tchrom\tstart\tstop\nc1\tNA\t7\t104\t106\nc2\tC\t8\t104\t106\n",
    )
    .unwrap();
    let r = engine.inspect_probe_transcript_matrix("a", &req).unwrap();
    assert_eq!(
        r.source.lanes[0].probes[0].audit_status,
        Some(ProbeAnnotationStatus::FeatureIdOnly)
    );
    assert!(
        r.rows.iter().all(|row| row.scope == Scope::Unresolved
            && row.cells.iter().all(|c| c.kind == Hit::Unknown))
    );
    req.probe_audit.expected_coordinates_sha256 = Some(r.source.coordinates_sha256);
    fs::write(
        &req.probe_audit.coordinates_path,
        "feature_id\tgene_id\nc1\tC\n",
    )
    .unwrap();
    assert!(engine.inspect_probe_transcript_matrix("a", &req).is_err());
    req.probe_audit.expected_coordinates_sha256 = None;
    fs::write(&req.probe_audit.original_path, "changed").unwrap();
    assert!(engine.inspect_probe_transcript_matrix("a", &req).is_err());
}

#[test]
fn g17_tsv_and_svg_replay_frozen_sources_without_reclassifying_or_losing_ids() {
    let dir = tempfile::tempdir().unwrap();
    let mut engine = GentleEngine::synthetic_probe_transcript_project();
    features(&mut engine).push(transcript("=T<&>", &[(1, 11), (90, 100)]));
    let mut req = request(dir.path());
    let initial = engine.inspect_probe_transcript_matrix("a", &req).unwrap();
    let path = GentleEngine::freeze_test_heatmap(dir.path(), &req.reports.take().unwrap());
    req.comparison = Some(path.display().to_string());
    req.format = HeatmapFormat::Tsv;
    let table = engine.inspect_probe_transcript_matrix("a", &req).unwrap();
    assert_eq!(initial.rows, table.rows);
    let tsv = table.tsv.unwrap();
    assert_eq!(tsv.lines().count(), 1 + 2 * 4 * 2);
    let mut reader = csv::ReaderBuilder::new()
        .delimiter(b'\t')
        .from_reader(tsv.as_bytes());
    let header = reader.headers().unwrap().clone();
    let column = |name: &str| header.iter().position(|v| v == name).unwrap();
    for record in reader.records() {
        let record = record.unwrap();
        assert_eq!(&record[column("probe_present")], "true");
        let expected = if &record[column("feature_id")] == "c1" {
            "2"
        } else {
            "-2"
        };
        assert_eq!(&record[column("log_fc")], expected);
    }
    assert!(tsv.contains("\t'=T<&>\t"));
    assert!(tsv.contains("\texact_junction\t1,2\t\t"));
    assert!(tsv.contains(&initial.annotation_sha256));
    req.format = HeatmapFormat::Svg;
    let fig = engine.inspect_probe_transcript_matrix("a", &req).unwrap();
    assert_eq!(fig.rows, initial.rows);
    let svg = fig.svg.unwrap();
    for token in [
        "=T&lt;&amp;&gt;",
        "E1 &gt; E2",
        "partial E1",
        "not adjacent",
        "Sample 0",
        "Sample 2",
        "+2",
        "-2",
    ] {
        assert!(svg.contains(token), "{token}");
    }
    assert!(!svg.contains("=T<&>"));
    assert!(svg.contains(&initial.annotation_sha256));
}
