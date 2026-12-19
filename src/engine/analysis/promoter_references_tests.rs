//! Handwritten local fixtures; only the explicitly ignored P0 replay needs release files.

use super::*;
use crate::engine::{DisplayTarget, Engine, Operation};
use std::path::Path;
use tempfile::tempdir;

// Deliberately shuffled, overlapping, and not derivable from the release symbol.
const BED: &str = "chr1 150 210 ALT_2 900 - 150 161\n\
chr1 51 111 ALT_10 900 + 100 111\n\
chr1 51 111 ALT_1 900 + 100 111\n";
const NAMES: &str = "ALT_2\tGENE\t\nALT_1\tGENE\ta\nALT_10\tGENE-AS2\tb\n";
const LINKS: &str = "ALT_1\tENSG00000000002\nALT_1\tENSG00000000001\n\
ALT_1\tENSG00000000001\nALT_10\tENSG00000000001\n";

fn write_file(dir: &Path, name: &str, body: &str) -> PromoterReferenceFile {
    let path = dir.join(name);
    std::fs::write(&path, body).unwrap();
    PromoterReferenceFile {
        path: path.to_str().unwrap().into(),
        expected_sha256: Some(sha256_prefixed_str(body)),
        expected_rows: Some(body.lines().count()),
    }
}

fn request(dir: &Path) -> PromoterReferenceRequest {
    PromoterReferenceRequest {
        query: PromoterReferenceQuery::GeneSymbol("GENE".into()),
        source: EpdReferenceSource {
            module: "H_sapiens".into(),
            release: "006".into(),
            taxon_id: 9606,
            assembly: "hg38".into(),
            bed: write_file(dir, "entries.bed", BED),
            symbols: Some(write_file(dir, "names.txt", NAMES)),
            ensembl: Some(write_file(dir, "links.txt", LINKS)),
        },
    }
}

fn ids(report: &PromoterReferenceReport) -> Vec<&str> {
    report.hits.iter().map(|h| h.promoter_id.as_str()).collect()
}

#[test]
fn promoter_reference_keys_are_independent_and_preserve_every_direct_link() {
    let dir = tempdir().unwrap();
    let mut req = request(dir.path());
    let engine = GentleEngine::new();
    let report = engine.inspect_promoter_references(&req).unwrap();
    assert_eq!(report.status, PromoterReferenceStatus::Matches);
    assert!(report.query_files_verified);
    assert_eq!(ids(&report), ["ALT_1", "ALT_2"]);
    assert_eq!(
        report.candidate_gene_ids,
        ["ENSG00000000001", "ENSG00000000002"]
    );
    let a = &report.hits[0];
    assert_eq!((a.tss_0based, a.tss_1based, a.strand), (100, 101, '+'));
    assert_eq!(a.ensembl_gene_ids, report.candidate_gene_ids);
    let b = &report.hits[1];
    assert_eq!((b.tss_0based, b.tss_1based, b.strand), (160, 161, '-'));
    assert_eq!(
        (b.window_start_0based, b.window_end_0based_exclusive),
        (150, 210)
    );
    assert!(b.ensembl_gene_ids.is_empty());
    assert_eq!(
        report.ensembl_coverage,
        Some(PromoterMappingCoverage {
            missing_bed_ids: 1,
            orphan_ids: 0,
            repeated_pairs: 1,
            multi_value_ids: 1,
        })
    );
    req.query = PromoterReferenceQuery::EnsemblGeneId("ENSG00000000001".into());
    req.source.symbols = None;
    let direct = engine.inspect_promoter_references(&req).unwrap();
    assert_eq!(ids(&direct), ["ALT_1", "ALT_10"]);
    assert!(direct.hits.iter().all(|h| h.gene_symbol.is_none()));
    req.query = PromoterReferenceQuery::EnsemblGeneId("ENSG00000000003".into());
    assert_eq!(
        engine.inspect_promoter_references(&req).unwrap().status,
        PromoterReferenceStatus::NoDirectMapping
    );
    req.source.ensembl = None;
    req.query = PromoterReferenceQuery::PromoterId("ALT_1".into());
    assert_eq!(
        ids(&engine.inspect_promoter_references(&req).unwrap()),
        ["ALT_1"]
    );
    req.query = PromoterReferenceQuery::PromoterId("alt_1".into());
    let absent = engine.inspect_promoter_references(&req).unwrap();
    assert!(absent.hits.is_empty());
    assert_eq!(absent.status, PromoterReferenceStatus::NotAssessable);
}

#[test]
fn promoter_reference_coincident_ids_keep_errata_and_stable_order() {
    let dir = tempdir().unwrap();
    let mut req = request(dir.path());
    // Synthetic coordinates, using an actual release erratum ID to exercise the warning.
    let first = "chr1 51 111 TXNIP_1 900 + 100 111";
    let second = "chr1 51 111 TXNIP_2 900 + 100 111";
    req.source.ensembl = None;
    req.source.symbols = Some(write_file(
        dir.path(),
        "names.txt",
        "TXNIP_2\tGENE\t\nTXNIP_1\tGENE\t\n",
    ));
    let engine = GentleEngine::new();
    req.source.bed = write_file(dir.path(), "entries.bed", &format!("{second}\n{first}\n"));
    let before = engine.inspect_promoter_references(&req).unwrap();
    assert_eq!(ids(&before), ["TXNIP_1", "TXNIP_2"]);
    assert!(before.hits[0].erratum_url.is_none());
    assert!(
        before.hits[1]
            .erratum_url
            .as_ref()
            .unwrap()
            .ends_with("/errata/TXNIP_2.err")
    );
    req.source.bed = write_file(dir.path(), "entries.bed", &format!("{first}\n{second}\n"));
    let after = engine.inspect_promoter_references(&req).unwrap();
    assert_eq!(before.hits, after.hits);
    assert_ne!(before.bed.sha256, after.bed.sha256);
}

#[test]
fn promoter_reference_missing_incomplete_and_unpinned_are_not_negative_results() {
    let dir = tempdir().unwrap();
    let mut req = request(dir.path());
    let engine = GentleEngine::new();
    req.source.ensembl = None;
    assert_eq!(
        ids(&engine.inspect_promoter_references(&req).unwrap()),
        ["ALT_1", "ALT_2"]
    );
    req.query = PromoterReferenceQuery::GeneSymbol("OTHER".into());
    let inspect = |r: &PromoterReferenceRequest| engine.inspect_promoter_references(r).unwrap();
    assert!(inspect(&req).query_files_verified);
    assert_eq!(inspect(&req).status, PromoterReferenceStatus::NotAssessable);
    req.source.symbols.as_mut().unwrap().expected_sha256 = None;
    assert_eq!(inspect(&req).symbols.status, ReferenceFileStatus::Unpinned);
    assert_eq!(inspect(&req).status, PromoterReferenceStatus::NotAssessable);
    req.source.symbols = Some(write_file(
        dir.path(),
        "subset.txt",
        "ALT_1\tGENE\t\nOTHER_1\tOTHER\t\n",
    ));
    let incomplete = inspect(&req);
    assert_eq!(incomplete.status, PromoterReferenceStatus::NotAssessable);
    let coverage = incomplete.symbol_coverage.unwrap();
    assert_eq!((coverage.missing_bed_ids, coverage.orphan_ids), (2, 1));
    std::fs::remove_file(dir.path().join("subset.txt")).unwrap();
    assert_eq!(inspect(&req).symbols.status, ReferenceFileStatus::Missing);
    assert_eq!(inspect(&req).status, PromoterReferenceStatus::NotAssessable);
    req.source.symbols = None;
    assert_eq!(
        inspect(&req).symbols.status,
        ReferenceFileStatus::NotSupplied
    );
    assert_eq!(inspect(&req).status, PromoterReferenceStatus::NotAssessable);
}

#[test]
fn promoter_reference_rejects_mismatched_metadata_bytes_and_bad_rows() {
    let dir = tempdir().unwrap();
    let req = request(dir.path());
    let engine = GentleEngine::new();
    let reject =
        |r: &PromoterReferenceRequest| assert!(engine.inspect_promoter_references(r).is_err());
    for (field, wrong) in [
        ("module", serde_json::json!("H_sapiens_nc")),
        ("release", serde_json::json!("005")),
        ("taxon_id", serde_json::json!(10090)),
        ("assembly", serde_json::json!("hg19")),
    ] {
        let mut v = serde_json::to_value(&req).unwrap();
        v["source"][field] = wrong;
        reject(&serde_json::from_value(v).unwrap());
    }
    let mut bad = req.clone();
    bad.query = PromoterReferenceQuery::EnsemblGeneId("ENSG00000000001.2".into());
    reject(&bad);
    let mut bad = req.clone();
    bad.source.bed.expected_rows = Some(4);
    reject(&bad);
    for text in [
        "ALT_1\tX\n",
        "ALT_1\t\tmissing\n",
        "ALT_1\tX\t\nALT_1\tY\t\n",
    ] {
        let mut bad = req.clone();
        bad.source.symbols = Some(write_file(dir.path(), "bad.txt", text));
        reject(&bad);
    }
    let mut bad = req.clone();
    bad.source.ensembl = Some(write_file(
        dir.path(),
        "bad.txt",
        "ALT_1\tENST00000000001\n",
    ));
    reject(&bad);
    bad.source.ensembl = None;
    bad.source.bed = write_file(dir.path(), "bom.bed", &format!("\u{feff}{BED}"));
    reject(&bad);
    std::fs::write(&req.source.bed.path, BED.replace('\n', "\r\n")).unwrap();
    reject(&req);
    let mut crlf = req.clone();
    crlf.source.bed.expected_sha256 = Some(sha256_prefixed_str(&BED.replace('\n', "\r\n")));
    assert_eq!(
        ids(&engine.inspect_promoter_references(&crlf).unwrap()),
        ["ALT_1", "ALT_2"]
    );
    std::fs::write(
        &crlf.source.ensembl.as_ref().unwrap().path,
        LINKS.replace("00001", "00003"),
    )
    .unwrap();
    reject(&crlf);
}

#[test]
fn promoter_reference_operation_only_advances_journal_and_execution() {
    let dir = tempdir().unwrap();
    let req = request(dir.path());
    let mut engine = GentleEngine::new();
    for target in [DisplayTarget::Features, DisplayTarget::Tfbs] {
        engine
            .apply(Operation::SetDisplayVisibility {
                target,
                visible: false,
            })
            .unwrap();
    }
    engine.undo_last_operation().unwrap();
    let state = serde_json::to_value(engine.snapshot()).unwrap();
    let revisions = (engine.mutation_revision(), engine.structural_revision());
    let execution = engine.execution_revision();
    let journal = engine.journal_len();
    let expected = engine.inspect_promoter_references(&req).unwrap();
    assert_eq!(engine.journal_len(), journal);
    let op = Operation::InspectPromoterReferences {
        request: Box::new(req.clone()),
    };
    let actual = engine.apply(op.clone()).unwrap();
    assert_eq!(actual.promoter_references.as_deref(), Some(&expected));
    assert_eq!(engine.journal_len(), journal + 1);
    assert_ne!(engine.execution_revision(), execution);
    std::fs::remove_file(&req.source.bed.path).unwrap();
    assert!(engine.apply(op).is_err());
    assert_eq!(engine.journal_len(), journal + 1);
    assert_eq!(
        (engine.mutation_revision(), engine.structural_revision()),
        revisions
    );
    assert_eq!(serde_json::to_value(engine.snapshot()).unwrap(), state);
    assert_eq!((engine.undo_available(), engine.redo_available()), (1, 1));
    engine.redo_last_operation().unwrap();
}

#[test]
#[ignore = "requires original H_sapiens 006 files in GENTLE_TEST_EPD_006_DIR"]
fn promoter_reference_epdnew_006_p0() {
    // Independent SGA/FP controls and raw file hashes: docs/promoter_database_epdnew_006_p0.md.
    let directory = std::env::var("GENTLE_TEST_EPD_006_DIR")
        .expect("set GENTLE_TEST_EPD_006_DIR to the local 006 release root");
    assert!(!directory.trim().is_empty());
    let file = |name: &str, rows: usize, hash: &str| PromoterReferenceFile {
        path: Path::new(&directory).join(name).to_str().unwrap().into(),
        expected_sha256: Some(format!("sha256:{hash}")),
        expected_rows: Some(rows),
    };
    let source = EpdReferenceSource {
        module: "H_sapiens".into(),
        release: "006".into(),
        taxon_id: 9606,
        assembly: "hg38".into(),
        bed: file(
            "Hs_EPDnew_006_hg38.bed",
            29598,
            "3ecac81b26ed99cc4d91e84f9dedd123de250a42981920d8d065e09c2ca114f8",
        ),
        symbols: Some(file(
            "db/gene_description.txt",
            29598,
            "5596af6893a49aa6331b88247c1cf612dcab27fa1f86a000cebcaf185b55966e",
        )),
        ensembl: Some(file(
            "db/promoter_ensembl.txt",
            27064,
            "a06ad839dd09a7ae211515abec5eb9b08c9e9cf7bc6b46042f06d1ddc1f93dd4",
        )),
    };
    let engine = GentleEngine::new();
    let inspect = |query| {
        engine
            .inspect_promoter_references(&PromoterReferenceRequest {
                source: source.clone(),
                query,
            })
            .unwrap()
    };
    type Control<'a> = (&'a str, &'a str, &'a str, char, &'a [(&'a str, usize)]);
    let cases: [Control<'_>; 4] = [
        (
            "TP73",
            "ENSG00000078900",
            "chr1",
            '+',
            &[
                ("TP73_1", 3652516),
                ("TP73_3", 3690672),
                ("TP73_2", 3698046),
            ],
        ),
        (
            "TP53",
            "ENSG00000141510",
            "chr17",
            '-',
            &[("TP53_1", 7687487), ("TP53_2", 7687595)],
        ),
        (
            "PATZ1",
            "ENSG00000100105",
            "chr22",
            '-',
            &[
                ("PATZ1_2", 31345728),
                ("PATZ1_3", 31346323),
                ("PATZ1_1", 31346574),
            ],
        ),
        (
            "E2F1",
            "ENSG00000101412",
            "chr20",
            '-',
            &[("E2F1_1", 33686383)],
        ),
    ];
    for (symbol, gene, chromosome, strand, expected) in cases {
        let report = inspect(PromoterReferenceQuery::GeneSymbol(symbol.into()));
        assert!(report.query_files_verified);
        assert_eq!(
            report.ensembl_coverage,
            Some(PromoterMappingCoverage {
                missing_bed_ids: 2564,
                orphan_ids: 0,
                repeated_pairs: 4,
                multi_value_ids: 23,
            })
        );
        assert_eq!(report.hits.len(), expected.len());
        let mut linked = Vec::new();
        for (h, &(id, tss)) in report.hits.iter().zip(expected) {
            assert_eq!(h.promoter_id, id);
            assert_eq!(h.contig, chromosome);
            assert_eq!(h.strand, strand);
            assert_eq!(h.gene_symbol.as_deref(), Some(symbol));
            assert_eq!((h.tss_0based, h.tss_1based), (tss - 1, tss));
            if id == "TP73_2" {
                assert!(h.ensembl_gene_ids.is_empty());
            } else {
                assert_eq!(h.ensembl_gene_ids, [gene]);
                linked.push(id);
            }
        }
        let direct = inspect(PromoterReferenceQuery::EnsemblGeneId(gene.into()));
        assert!(direct.query_files_verified);
        assert_eq!(ids(&direct), linked);
    }
    let multi = inspect(PromoterReferenceQuery::PromoterId("PRSS50_1".into()));
    assert_eq!(
        multi.candidate_gene_ids,
        ["ENSG00000206549", "ENSG00000283706"]
    );
    for query in [
        PromoterReferenceQuery::PromoterId("GENtle_negative_control_1".into()),
        PromoterReferenceQuery::GeneSymbol("GENtle_negative_control".into()),
    ] {
        assert_eq!(
            inspect(query).status,
            PromoterReferenceStatus::NotListedInModule
        );
    }
}
