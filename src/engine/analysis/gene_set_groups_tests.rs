//! Synthetic group comparisons using the same hand-written resolution builder as G1.

use super::{
    GeneSetBackgroundSource as Source, GeneSetResolutionReport, GentleEngine, tests::panel,
};
use crate::engine::{Engine, Operation};
use gentle_protocol::gene_set_groups::{
    GENE_SET_GROUPS_SCHEMA, GeneSetEnrichmentMethod, GeneSetEnrichmentStatus as TestStatus,
    GeneSetGroup, GeneSetGroupFormat as Format, GeneSetGroupStatus as Status, GeneSetGroupsReport,
};
use gentle_protocol::gene_sets::{
    GeneSetProducerKind, GeneSetProducerProvenance, GeneSetProducerQueryMetadata,
    GeneSetUnresolvedMember,
};

fn embedded(report: GeneSetResolutionReport) -> Source {
    Source::Report(Box::new(report))
}

fn named(label: &str, report: GeneSetResolutionReport) -> GeneSetGroup {
    GeneSetGroup {
        label: label.into(),
        source: embedded(report),
    }
}

#[test]
fn gene_set_groups_index_evidence_is_optional_but_conflicts_never_count() {
    let engine = GentleEngine::new();
    let original = panel("old", &["A"]);
    let old = serde_json::to_value(&original).unwrap();
    assert!(old.get("index_evidence").is_none());
    let old: GeneSetResolutionReport = serde_json::from_value(old).unwrap();
    assert_eq!(old, original);
    let mut current = original;
    current.biological_contexts.contexts[0].genome_id = Some("local".into());
    let hash = crate::digest_utils::sha256_prefixed_str("test-index");
    current.index_evidence = Some(gentle_protocol::gene_sets::GeneSetIndexEvidence {
        requested_genome_id: "alias".into(),
        genome_id: "local".into(),
        gene_index_sha256: hash.clone(),
        build_gene_index_sha256: Some(hash),
        sequence_sha1: None,
        annotation_sha1: None,
    });
    let source = embedded(current.clone());
    let mut same_declaration = current.clone();
    same_declaration.index_evidence = None;
    let mixed = engine
        .inspect_gene_set_background(&source, &embedded(same_declaration))
        .unwrap();
    assert!(mixed.needs_review);
    assert_eq!(
        mixed.context_comparison,
        gentle_protocol::gene_set_background::GeneSetContextComparison::Incomplete
    );
    assert_eq!(mixed.id_overlap.unwrap().shared_gene_ids, ["A"]);
    let mut partial = current.clone();
    partial
        .index_evidence
        .as_mut()
        .unwrap()
        .build_gene_index_sha256 = None;
    let mut other = current.clone();
    let evidence = other.index_evidence.as_mut().unwrap();
    evidence.gene_index_sha256 = crate::digest_utils::sha256_prefixed_str("different");
    let invalid = other.clone();
    let evidence = other.index_evidence.as_mut().unwrap();
    evidence.build_gene_index_sha256 = Some(evidence.gene_index_sha256.clone());
    let result = engine
        .inspect_gene_set_groups(
            &source,
            &source,
            &[
                named("ok", current),
                named("partial", partial),
                named("other", other),
                named("invalid", invalid),
                named("older", old),
            ],
            Format::Json,
        )
        .unwrap();
    assert_eq!(result.groups[0].status, Status::Compared);
    assert_eq!(result.groups[1].status, Status::IdOnly);
    assert!(result.groups[1].needs_review);
    assert_eq!(result.groups[2].status, Status::IncompatibleContext);
    assert_eq!(result.groups[3].status, Status::InvalidContext);
    assert_eq!(result.groups[4].status, Status::IncompatibleContext);
    assert!(result.groups[2..].iter().all(|row| row.overlap.is_none()));
}

#[test]
fn gene_set_groups_local_catalog_formats_keep_ids_provenance_and_selection() {
    use gentle_protocol::gene_set_groups::GeneSetGroupCatalog;
    let dir = tempfile::tempdir().unwrap();
    let mut engine = GentleEngine::new();
    let before = serde_json::to_value(engine.state()).unwrap();
    let source = |ids: &[&str]| {
        let mut report = panel("example", ids);
        report.biological_contexts = Default::default();
        embedded(report)
    };
    for (ext, data) in [
        ("gmt", "A\tdescription\tB.1\tB.1\tD\nZ\tna\tb.1\n"),
        ("tsv", "list_id\tgene_id\nA\tB.1\nA\tB.1\nA\tD\nZ\tb.1\n"),
        (
            "csv",
            "list_id,gene_id,list_label\r\nA,B.1,\"one, two\"\r\nA,B.1,\r\nA,D,\r\nZ,b.1,\r\n",
        ),
        (
            "json",
            r#"{"lists":[{"id":"A","members":["B.1",{"gene_id":"B.1"},"D"]},{"id":"Z","members":["b.1"]}]}"#,
        ),
    ] {
        let path = dir.path().join(format!("catalog's groups.{ext}"));
        std::fs::write(&path, data).unwrap();
        let catalog: GeneSetGroupCatalog = serde_json::from_value(serde_json::json!({
            "path":path, "member_kind":"gene_id", "provider_id":"lab", "provider_version":"1",
            "list_ids":["Z","A"]
        }))
        .unwrap();
        let op = Operation::InspectGeneSetGroups {
            foreground: Some(source(&["B.1", "C", "X"])),
            background: Some(source(&["B.1", "B", "C"])),
            limma: None,
            groups: vec![],
            catalog: Some(Box::new(catalog.clone())),
            enrichment: None,
            format: Format::Tsv,
        };
        let first = engine.apply(op.clone()).unwrap().gene_set_groups.unwrap();
        assert_eq!(first.catalog.as_ref(), Some(&catalog));
        assert_eq!(
            engine.apply(op).unwrap().gene_set_groups.as_ref(),
            Some(&first)
        );
        assert_eq!(first.groups[0].label, "Z");
        assert_eq!(first.groups[0].overlap.as_ref().unwrap().foreground_hits, 0);
        let group = &first.groups[1];
        assert_eq!(group.status, Status::IdOnly);
        assert_eq!(group.group.duplicate_queries["B.1"], 2);
        let overlap = group.overlap.as_ref().unwrap();
        assert_eq!(overlap.foreground_hit_gene_ids, ["B.1"]);
        assert_eq!((overlap.foreground_total, overlap.background_total), (2, 3));
        assert_eq!(overlap.group_outside_background_gene_ids, ["D"]);
        let producer = group.group.producer.as_ref().unwrap();
        assert_eq!(
            producer.cache_digest,
            Some(crate::digest_utils::sha256_prefixed_str(data))
        );
        assert_eq!(producer.provider_version.as_deref(), Some("1"));
        assert_ne!(
            first.groups[0].group.resolution_id,
            group.group.resolution_id
        );
        assert!(
            first
                .tsv
                .unwrap()
                .contains("\nA\tid_only\ttrue\t1\t2\t1\t3\t")
        );
        assert_eq!(std::fs::read_to_string(path).unwrap(), data);
    }
    assert_eq!(serde_json::to_value(engine.state()).unwrap(), before);
}

#[test]
fn gene_set_groups_catalog_rejects_ambiguous_or_malformed_input() {
    let dir = tempfile::tempdir().unwrap();
    for (ext, data, kind, ids) in [
        ("gmt", "A\tna\tB\nA\tna\tC", "gene_id", vec![]),
        ("gmt", "A\tna", "gene_id", vec![]),
        ("gmt", "A\tna\tB", "gene_id", vec!["missing"]),
        ("gmt", "A\tna\tB", "gene_id", vec!["A", "A"]),
        ("gmt", "A\tna\tB", "symbol", vec![]),
        ("tsv", "list_id\tsymbol\nA\tB", "gene_id", vec![]),
        ("csv", "list_id,gene_id\nA, B", "gene_id", vec![]),
        (
            "json",
            r#"{"provider_version":"2","id":"A","members":["B"]}"#,
            "gene_id",
            vec![],
        ),
        (
            "json",
            r#"{"id":"A","members":[{"symbol":"B"}]}"#,
            "gene_id",
            vec![],
        ),
    ] {
        let path = dir.path().join(format!("bad.{ext}"));
        std::fs::write(&path, data).unwrap();
        let catalog = serde_json::from_value(serde_json::json!({
            "path":path, "member_kind":kind, "provider_id":"lab", "provider_version":"1","list_ids":ids
        })).unwrap();
        assert!(
            GentleEngine::resolve_group_catalog(&catalog).is_err(),
            "{data}"
        );
    }
}

#[test]
fn gene_set_groups_preserve_g1_and_compare_stored_and_embedded_groups_in_order() {
    let mut engine = GentleEngine::new();
    let foreground = embedded(panel("chosen", &["B", "A"]));
    let background = embedded(panel("assayed", &["C", "B", "A"]));
    let mut go = panel("go", &["D", "C", "B"]);
    go.producer = Some(GeneSetProducerProvenance {
        producer_kind: GeneSetProducerKind::OntologyAssignment,
        provider_id: "synthetic".into(),
        provider_version: Some("v1".into()),
        cache_version: Some("cache-2".into()),
        ..Default::default()
    });
    go.query_metadata = Some(GeneSetProducerQueryMetadata {
        query_id: Some("GO:synthetic".into()),
        ..Default::default()
    });
    engine
        .upsert_gene_set_resolution_artifact(go.clone())
        .unwrap();
    let mut groups = vec![named("Term", go), named("Custom", panel("ours", &["D"]))];
    let before = serde_json::to_value(engine.state()).unwrap();
    let expected = engine
        .inspect_gene_set_groups(&foreground, &background, &groups, Format::Json)
        .unwrap();
    assert_eq!(expected.schema, GENE_SET_GROUPS_SCHEMA);
    assert_eq!(
        expected.background_check,
        engine
            .inspect_gene_set_background(&foreground, &background)
            .unwrap()
    );
    assert_eq!(expected.background_gene_ids, ["A", "B", "C"]);
    assert!(!expected.needs_review);
    assert!(expected.tsv.is_none());
    let term = &expected.groups[0];
    assert_eq!(term.label, "Term");
    assert_eq!(term.status, Status::Compared);
    assert_eq!(
        term.group
            .producer
            .as_ref()
            .unwrap()
            .provider_version
            .as_deref(),
        Some("v1")
    );
    assert_eq!(
        term.query_metadata.as_ref().unwrap().query_id.as_deref(),
        Some("GO:synthetic")
    );
    let counts = term.overlap.as_ref().unwrap();
    assert_eq!((counts.foreground_hits, counts.foreground_total), (1, 2));
    assert_eq!((counts.background_hits, counts.background_total), (2, 3));
    assert_eq!(counts.foreground_hit_gene_ids, ["B"]);
    assert_eq!(counts.foreground_non_hit_gene_ids, ["A"]);
    assert_eq!(counts.background_hit_gene_ids, ["B", "C"]);
    assert_eq!(counts.group_outside_background_gene_ids, ["D"]);
    let custom = expected.groups[1].overlap.as_ref().unwrap();
    assert_eq!((custom.foreground_hits, custom.background_hits), (0, 0));
    assert_eq!(custom.foreground_non_hit_gene_ids, ["A", "B"]);

    groups[0].source = Source::ResolutionId("go".into());
    let result = engine
        .apply(Operation::InspectGeneSetGroups {
            foreground: Some(foreground),
            background: Some(background),
            limma: None,
            groups,
            catalog: None,
            enrichment: None,
            format: Format::Json,
        })
        .unwrap();
    assert_eq!(*result.gene_set_groups.unwrap(), expected);
    assert_eq!(serde_json::to_value(engine.state()).unwrap(), before);
    assert_eq!(engine.history_summary().undo_count, 0);
    let saved = serde_json::to_value(&expected).unwrap();
    assert!(saved.get("tsv").is_none());
    assert!(saved.get("enrichment").is_none());
    assert!(saved["groups"][0].get("enrichment").is_none());
    assert_eq!(
        serde_json::from_value::<GeneSetGroupsReport>(saved).unwrap(),
        expected
    );
}

#[test]
fn gene_set_groups_enrichment_corrects_the_declared_family_and_keeps_request_order() {
    let fg = embedded(panel("chosen", &["A", "B", "C"]));
    let bg = embedded(panel(
        "universe",
        &["A", "B", "C", "D", "E", "F", "G", "H", "I", "J"],
    ));
    let mut other = panel("other", &["A"]);
    other.biological_contexts.contexts[0].annotation_release = Some("2".into());
    let groups = vec![
        named("withheld", other),
        named("two", panel("two", &["A", "B", "D"])),
        named("three", panel("three", &["A", "B", "C", "outside"])),
        named("zero", panel("zero", &["D", "E", "F"])),
        named("tie", panel("tie", &["A", "B", "C"])),
    ];
    let mut engine = GentleEngine::new();
    let before = serde_json::to_value(engine.state()).unwrap();
    let descriptive = engine
        .inspect_gene_set_groups(&fg, &bg, &groups, Format::Tsv)
        .unwrap();
    assert!(!descriptive.tsv.as_ref().unwrap().contains("p_value"));
    let report = engine
        .apply(Operation::InspectGeneSetGroups {
            foreground: Some(fg),
            background: Some(bg),
            limma: None,
            groups,
            catalog: None,
            enrichment: Some(GeneSetEnrichmentMethod::HypergeometricBh),
            format: Format::Tsv,
        })
        .unwrap()
        .gene_set_groups
        .unwrap();
    assert_eq!(serde_json::to_value(engine.state()).unwrap(), before);
    assert_eq!(engine.history_summary().undo_count, 0);
    let summary = report.enrichment.as_ref().unwrap();
    assert_eq!((summary.family_size, summary.tested_count), (5, 4));
    for (row, old) in report.groups.iter().zip(&descriptive.groups) {
        assert_eq!(row.label, old.label);
        assert_eq!(row.overlap, old.overlap);
    }
    let unavailable = report.groups[0].enrichment.as_ref().unwrap();
    assert_eq!(unavailable.status, TestStatus::NoCounts);
    assert!(unavailable.statistics.is_none());
    let stats = |i: usize| {
        report.groups[i]
            .enrichment
            .as_ref()
            .unwrap()
            .statistics
            .as_ref()
            .unwrap()
    };
    let close = |x: f64, y: f64| assert!((x - y).abs() < 1e-12, "{x} vs {y}");
    // Of the 120 three-element subsets, 21 have two hits and one has all three.
    close(stats(1).expected_hits, 0.9);
    close(stats(1).fold_enrichment, 2.0 / 0.9);
    close(stats(1).p_value.unwrap(), 22.0 / 120.0);
    close(stats(1).adjusted_p_value.unwrap(), 22.0 / 120.0 * 5.0 / 3.0);
    close(stats(2).p_value.unwrap(), 1.0 / 120.0);
    close(stats(2).adjusted_p_value.unwrap(), 5.0 / 240.0);
    assert_eq!(stats(2), stats(4));
    assert_eq!(stats(3).fold_enrichment, 0.0);
    assert_eq!(stats(3).p_value, Some(1.0));
    assert_eq!(stats(3).adjusted_p_value, Some(1.0));
    let mut reader = csv::ReaderBuilder::new()
        .delimiter(b'\t')
        .from_reader(report.tsv.as_ref().unwrap().as_bytes());
    let records = reader
        .deserialize::<std::collections::BTreeMap<String, String>>()
        .collect::<Result<Vec<_>, _>>()
        .unwrap();
    assert_eq!(records.len(), 5);
    assert_eq!(records[0]["enrichment_status"], "no_counts");
    assert_eq!(records[0]["p_value"], "");
    assert_eq!(records[3]["enrichment_status"], "tested");
    close(records[3]["p_value"].parse().unwrap(), 1.0);
    close(records[2]["adjusted_p_value"].parse().unwrap(), 5.0 / 240.0);
    let mut saved: GeneSetGroupsReport =
        serde_json::from_slice(&serde_json::to_vec(&report).unwrap()).unwrap();
    assert!(GentleEngine::consistent_group_enrichment(&saved));
    saved.groups[1]
        .enrichment
        .as_mut()
        .unwrap()
        .statistics
        .as_mut()
        .unwrap()
        .adjusted_p_value = Some(0.5);
    assert!(!GentleEngine::consistent_group_enrichment(&saved));
}

#[test]
fn gene_set_groups_enrichment_withholds_results_without_a_clean_contrast() {
    let engine = GentleEngine::new();
    let bg = panel("all", &["A", "B", "C"]);
    let compare = |fg, bg, group| {
        let report = engine
            .compare_gene_set_groups(
                &embedded(fg),
                &embedded(bg),
                &[named("test", group)],
                None,
                Some(GeneSetEnrichmentMethod::HypergeometricBh),
                Format::Json,
            )
            .unwrap();
        assert_eq!(report.enrichment.unwrap().tested_count, 0);
        let row = &report.groups[0];
        assert!(row.overlap.is_some());
        let test = row.enrichment.as_ref().unwrap();
        assert!(test.statistics.is_none());
        test.status
    };
    let fg = panel("fg", &["A"]);
    assert_eq!(
        compare(fg.clone(), bg.clone(), panel("group", &["D"])),
        TestStatus::NoContrast
    );
    assert_eq!(
        compare(fg.clone(), bg.clone(), bg.clone()),
        TestStatus::NoContrast
    );
    assert_eq!(
        compare(bg.clone(), bg.clone(), fg.clone()),
        TestStatus::NoContrast
    );
    assert_eq!(
        compare(panel("outside", &["A", "X"]), bg.clone(), fg.clone()),
        TestStatus::ReviewRequired
    );
    assert_eq!(
        compare(fg.clone(), bg.clone(), panel("duplicates", &["A", "A"])),
        TestStatus::ReviewRequired
    );
    let incomplete = |mut report: GeneSetResolutionReport| {
        report.biological_contexts.contexts[0].annotation_release = None;
        report
    };
    assert_eq!(
        compare(incomplete(fg.clone()), incomplete(bg), incomplete(fg)),
        TestStatus::IdOnly
    );
}

#[test]
fn gene_set_groups_count_unique_ids_within_background_and_keep_mapping_evidence() {
    let foreground = embedded(panel("chosen", &["B.2", "A", "A", "X"]));
    let background = embedded(panel("all", &["B.2", "A", "C", "C"]));
    let mut term = panel("term", &["B.1", "a", "C", "C", "X"]);
    term.resolved_members[0].symbol = "S_B.2".into();
    term.unresolved_members.push(GeneSetUnresolvedMember {
        query: "unknown".into(),
        reason: "not resolved".into(),
        ..Default::default()
    });
    term.unresolved_member_count = 1;
    let report = GentleEngine::new()
        .inspect_gene_set_groups(
            &foreground,
            &background,
            &[named("partial", term)],
            Format::Json,
        )
        .unwrap();
    let row = &report.groups[0];
    assert!(row.needs_review && report.needs_review);
    assert_eq!(row.group.duplicate_gene_ids["C"], 2);
    assert_eq!(row.group.unresolved_members[0].reason, "not resolved");
    assert_eq!(row.ambiguous_symbols["S_B.2"].len(), 2);
    assert_eq!(
        report
            .background_check
            .id_overlap
            .unwrap()
            .foreground_only_gene_ids,
        ["X"]
    );
    let counts = row.overlap.as_ref().unwrap();
    assert_eq!((counts.foreground_hits, counts.foreground_total), (0, 2));
    assert_eq!((counts.background_hits, counts.background_total), (1, 3));
    assert_eq!(counts.foreground_non_hit_gene_ids, ["A", "B.2"]);
    assert_eq!(counts.group_outside_background_gene_ids, ["B.1", "X", "a"]);
}

#[test]
fn gene_set_groups_isolate_incompatible_and_unresolved_rows_and_project_tsv() {
    let mut other = panel("other", &["A"]);
    other.biological_contexts.contexts[0].annotation_release = Some("2".into());
    let mut broken = panel("broken", &["A"]);
    broken.resolved_members[0].context_id = Some("missing".into());
    let mut unresolved = panel("empty", &[]);
    unresolved.requested_member_count = 1;
    unresolved.unresolved_member_count = 1;
    unresolved.unresolved_members.push(GeneSetUnresolvedMember {
        query: "unassigned".into(),
        reason: "no assigned genes".into(),
        ..Default::default()
    });
    let groups = [
        named("wrong release", other),
        named("unknown context", broken),
        named("no IDs", unresolved),
        named("=quoted \"label\"", panel("valid", &["A\tB"])),
    ];
    let foreground = embedded(panel("chosen", &["A\tB"]));
    let background = embedded(panel("all", &["A\tB", "C"]));
    let engine = GentleEngine::new();
    let mut report = engine
        .inspect_gene_set_groups(&foreground, &background, &groups, Format::Tsv)
        .unwrap();
    let tsv = report.tsv.take().unwrap();
    assert_eq!(
        report,
        engine
            .inspect_gene_set_groups(&foreground, &background, &groups, Format::Json)
            .unwrap()
    );
    assert!(report.needs_review);
    for (row, status) in report.groups.iter().zip([
        Status::IncompatibleContext,
        Status::InvalidContext,
        Status::NoUsableGroupIds,
        Status::Compared,
    ]) {
        assert_eq!(row.status, status);
        assert_eq!(row.overlap.is_some(), status == Status::Compared);
        assert_eq!(row.needs_review, status != Status::Compared);
    }
    let mut reader = csv::ReaderBuilder::new()
        .delimiter(b'\t')
        .from_reader(tsv.as_bytes());
    let headers = reader.headers().unwrap().clone();
    let column = |key: &str| headers.iter().position(|name| name == key).unwrap();
    let rows = reader.records().collect::<Result<Vec<_>, _>>().unwrap();
    assert_eq!(rows.len(), 4);
    assert_eq!(&rows[0][column("status")], "incompatible_context");
    assert_eq!(&rows[2][column("group_unresolved")], "1");
    for row in &rows[..3] {
        assert_eq!(&row[column("foreground_hits")], "");
        assert_eq!(&row[column("background_total")], "");
    }
    assert_eq!(&rows[3][column("label")], "'=quoted \"label\"");
    assert_eq!(&rows[3][column("foreground_hits")], "1");
    assert_eq!(
        &rows[3][column("foreground_hit_gene_ids_json")],
        r#"["A\tB"]"#
    );
    assert_eq!(
        &rows[3][column("group_sha256")],
        report.groups[3].group.resolution_sha256
    );
}

#[test]
fn gene_set_groups_reject_tsv_label_collisions_but_preserve_json_labels() {
    let engine = GentleEngine::new();
    let source = embedded(panel("set", &["A"]));
    for labels in [["=X", "'=X"], ["'=X", "=X"]] {
        let groups = labels.map(|label| named(label, panel("group", &["A"])));
        let json = engine
            .inspect_gene_set_groups(&source, &source, &groups, Format::Json)
            .unwrap();
        assert_eq!(json.groups[0].label, labels[0]);
        assert_eq!(json.groups[1].label, labels[1]);
        assert!(json.tsv.is_none());

        let error = engine
            .inspect_gene_set_groups(&source, &source, &groups, Format::Tsv)
            .unwrap_err();
        assert_eq!(error.code, gentle_protocol::ErrorCode::InvalidInput);
        assert!(error.message.contains("TSV formula protection"));
        for label in labels {
            assert!(error.message.contains(&format!("{label:?}")));
        }
    }
}

#[test]
fn gene_set_groups_distinguish_id_only_from_missing_or_incompatible_universes() {
    let engine = GentleEngine::new();
    let partial = |name| {
        let mut input = panel(name, &["A"]);
        input.biological_contexts = Default::default();
        input
    };
    let report = engine
        .inspect_gene_set_groups(
            &embedded(partial("chosen")),
            &embedded(partial("all")),
            &[named("ids", partial("term"))],
            Format::Json,
        )
        .unwrap();
    assert_eq!(report.groups[0].status, Status::IdOnly);
    assert!(report.needs_review);
    assert_eq!(
        report.groups[0].overlap.as_ref().unwrap().foreground_hits,
        1
    );
    for (fg, bg, status) in [
        (
            panel("fg", &["A"]),
            panel("bg", &[]),
            Status::NoUsableBackgroundIds,
        ),
        (
            panel("fg", &[]),
            panel("bg", &["A"]),
            Status::NoUsableForegroundIds,
        ),
        (
            panel("fg", &["B"]),
            panel("bg", &["A"]),
            Status::NoForegroundInBackground,
        ),
        (
            panel("fg", &["A"]),
            partial("bg"),
            Status::IncompatibleContext,
        ),
    ] {
        let report = engine
            .inspect_gene_set_groups(
                &embedded(fg),
                &embedded(bg),
                &[named("group", panel("term", &["A"]))],
                Format::Json,
            )
            .unwrap();
        assert_eq!(report.groups[0].status, status);
        assert!(report.groups[0].overlap.is_none() && report.needs_review);
    }
}

#[test]
fn gene_set_groups_require_distinct_labels_and_explicit_valid_sources() {
    let engine = GentleEngine::new();
    let source = embedded(panel("set", &["A"]));
    let group = |label: &str| GeneSetGroup {
        label: label.into(),
        source: source.clone(),
    };
    let mut bad = panel("wrong", &["A"]);
    bad.schema = "not-a-resolution".into();
    for groups in [
        vec![],
        vec![group("")],
        vec![group(" x")],
        vec![group("x\ty")],
        vec![group("x"), group("x")],
        vec![group("x"), named("y", bad)],
        vec![GeneSetGroup {
            label: "unknown".into(),
            source: Source::ResolutionId("missing".into()),
        }],
    ] {
        assert!(
            engine
                .inspect_gene_set_groups(&source, &source, &groups, Format::Json)
                .is_err()
        );
    }
}
