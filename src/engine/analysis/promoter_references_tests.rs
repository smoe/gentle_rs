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
        locus: None,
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

// Exercise the real manifest / FAI / interval readers in a temporary directory.
// All bases, coordinates, metadata and checksum tokens are synthetic. The source
// string selects the catalog policy; no provider file is fetched or installed.
pub(crate) fn locus_case(dir: &Path, reverse: bool) -> (GentleEngine, PromoterReferenceRequest) {
    let mut engine = crate::engine::synthetic_tss_engine(reverse);
    let source = "https://ftp.ensembl.org/pub/release-116/fasta/homo_sapiens/dna/Homo_sapiens.GRCh38.dna_sm.toplevel.fa.gz";
    let checksum = "a".repeat(40);
    let extraction =
        &mut engine.state.metadata.get_mut("provenance").unwrap()["genome_extractions"][0];
    for (key, value) in [
        ("genome_id", serde_json::json!("toy_catalog_key")),
        ("recorded_at_unix_ms", serde_json::json!(1)),
        ("operation", serde_json::json!("ExtractGenomeRegion")),
        ("catalog_path", serde_json::json!("synthetic.json")),
        ("anchor_verified", serde_json::json!(true)),
        ("sequence_source", serde_json::json!(source)),
        ("sequence_sha1", serde_json::json!(checksum)),
    ] {
        extraction[key] = value;
    }
    let fasta = dir.join("sequence.fa");
    let index = dir.join("sequence.fa.fai");
    let manifest = dir.join("manifest.json");
    let genomic = if reverse { "TCACGGTT" } else { "AACCGTGA" }.repeat(125);
    std::fs::write(&fasta, format!(">1\n{}{}\n", "N".repeat(1000), genomic)).unwrap();
    std::fs::write(&index, "1\t2000\t3\t2000\t2001\n").unwrap();
    let prepared = serde_json::json!({
        "genome_id":"toy_catalog_key", "sequence_source":source, "sequence_sha1":checksum,
        "sequence_path":fasta, "fasta_index_path":index, "annotation_source":"synthetic",
        "annotation_path":"unused", "installed_at_unix_ms":1
    });
    std::fs::write(&manifest, prepared.to_string()).unwrap();

    let mut req = request(dir);
    req.source.ensembl = None;
    req.source.symbols = Some(write_file(
        dir,
        "names.txt",
        "A\tGENE\t\nB\tGENE\t\nC\tGENE\t\nD\tGENE\t\nE\tGENE\t\n",
    ));
    req.source.bed = write_file(
        dir,
        "entries.bed",
        concat!(
            "chr1 1251 1311 A 900 + 1300 1311\n",
            "chr1 1301 1361 B 900 + 1350 1361\n",
            "chr1 1639 1699 C 900 - 1639 1650\n",
            "chr1 950 1010 D 900 + 999 1010\n",
            "chr2 1301 1361 E 900 + 1350 1361\n",
        ),
    );
    req.locus = Some(PromoterLocusRequest {
        seq_id: "locus".into(),
        gene_query: "TOY".into(),
        prepared_manifest_path: manifest.to_str().unwrap().into(),
    });
    (engine, req)
}

#[test]
fn promoter_reference_locus_all_starts_ties_and_reversed_anchor() {
    for reverse in [false, true] {
        let dir = tempdir().unwrap();
        let (mut engine, req) = locus_case(dir.path(), reverse);
        let before = serde_json::to_value(engine.snapshot()).unwrap();
        let expected = engine.inspect_promoter_references(&req).unwrap();
        let op = Operation::InspectPromoterReferences {
            request: Box::new(req.clone()),
        };
        assert_eq!(
            engine.apply(op).unwrap().promoter_references.as_deref(),
            Some(&expected)
        );
        let arg = crate::engine_shell::quote_shell_arg(&serde_json::to_string(&req).unwrap());
        let command =
            crate::engine_shell::parse_shell_line(&format!("promoters reference-inspect {arg}"))
                .unwrap();
        let output = crate::engine_shell::execute_shell_command(&mut engine, &command).unwrap();
        assert!(!output.state_changed);
        assert_eq!(
            output.output["result"]["promoter_references"],
            serde_json::to_value(&expected).unwrap()
        );
        assert_eq!(serde_json::to_value(engine.snapshot()).unwrap(), before);
        assert_eq!(engine.undo_available(), 0);
        let Some(PromoterLocusComparison::Evaluated {
            binding,
            inventory,
            rows,
        }) = &expected.locus_comparison
        else {
            panic!("Unexpected comparison: {:?}", expected.locus_comparison);
        };
        assert_eq!(binding.epd_contig, "chr1");
        assert_eq!(binding.refseq_contig, "NC_000001.11");
        assert_eq!(inventory.rows.len(), 2);
        assert_eq!(
            inventory
                .rows
                .iter()
                .map(|r| r.transcript_ids.len())
                .sum::<usize>(),
            3
        );
        assert_eq!(rows.len(), expected.hits.len());
        let row = |id: &str| rows.iter().find(|r| r.promoter_id == id).unwrap();
        let offsets = |id: &str| {
            row(id)
                .offsets
                .iter()
                .map(|s| (s.annotated_tss_1based, s.offset_bp))
                .collect::<Vec<_>>()
        };
        let tied = row(if reverse { "C" } else { "B" });
        assert_eq!(tied.status, PromoterLocusStatus::Compared);
        assert_eq!(tied.tss_local_0based, Some(350));
        for (pair, start) in tied.offsets.iter().zip(&inventory.rows) {
            assert_eq!(pair.tss_id, start.tss_id);
        }
        if reverse {
            assert_eq!(offsets("C"), [(1600, -50), (1700, 50)]);
            assert_eq!(row("B").status, PromoterLocusStatus::NoSameStrandStart);
            assert!(offsets("B").is_empty());
        } else {
            assert_eq!(offsets("A"), [(1301, 0), (1401, -100)]);
            assert_eq!(offsets("B"), [(1301, 50), (1401, -50)]);
            assert_eq!(row("C").status, PromoterLocusStatus::NoSameStrandStart);
            assert!(offsets("C").is_empty());
        }
        assert_eq!(row("D").status, PromoterLocusStatus::OutsideLocus);
        assert_eq!(row("E").status, PromoterLocusStatus::DifferentContig);
        for id in ["D", "E"] {
            assert_eq!(row(id).tss_local_0based, None);
            assert!(offsets(id).is_empty());
        }
        let mut plain = req.clone();
        plain.locus = None;
        let plain = engine.inspect_promoter_references(&plain).unwrap();
        assert_eq!(expected.hits, plain.hits);
        let json = serde_json::to_value(plain).unwrap();
        assert!(json.get("locus_comparison").is_none());
        assert!(json["request"].get("locus").is_none());
    }
}

#[test]
fn promoter_reference_locus_same_interval_reoriented_and_truncated_starts() {
    let dir = tempdir().unwrap();
    let (mut engine, req) = locus_case(dir.path(), false);
    let compare = |engine: &GentleEngine| {
        let report = engine.inspect_promoter_references(&req).unwrap();
        let Some(PromoterLocusComparison::Evaluated {
            inventory, rows, ..
        }) = report.locus_comparison
        else {
            panic!("Expected an evaluated interval")
        };
        (
            inventory,
            rows.into_iter().find(|r| r.promoter_id == "B").unwrap(),
        )
    };
    let (_, forward) = compare(&engine);
    let dna = engine.state.sequences.get_mut("locus").unwrap();
    *dna = crate::dna_sequence::DNAsequence::from_genbank_seq(dna.clone_seq_record().revcomp());
    engine.state.metadata.get_mut("provenance").unwrap()["genome_extractions"][0]["anchor_strand"] =
        serde_json::json!("-");
    let (_, reversed) = compare(&engine);
    assert_eq!(forward.tss_local_0based, Some(350));
    assert_eq!(reversed.tss_local_0based, Some(649));
    assert_eq!(forward.offsets.len(), 2);
    assert_eq!(forward.offsets, reversed.offsets);

    for feature in engine
        .state
        .sequences
        .get_mut("locus")
        .unwrap()
        .features_mut()
    {
        if feature.qualifier_values("gene").any(|name| name == "TOY") {
            feature
                .qualifiers
                .push(("gentle_transcript_5prime_truncated".into(), None));
        }
    }
    let (inventory, truncated) = compare(&engine);
    assert_eq!(inventory.excluded_transcripts.len(), 3);
    assert_eq!(truncated.status, PromoterLocusStatus::NoExactStarts);
    assert!(truncated.offsets.is_empty());
}

fn assert_blocked(
    engine: &GentleEngine,
    req: &PromoterReferenceRequest,
    blocker: PromoterComparisonBlocker,
) {
    let report = engine.inspect_promoter_references(req).unwrap();
    assert_eq!(report.status, PromoterReferenceStatus::Matches);
    assert_eq!(ids(&report), ["D", "A", "B", "C", "E"]);
    match report.locus_comparison {
        Some(PromoterLocusComparison::Unavailable { reason, .. }) => assert_eq!(reason, blocker),
        other => panic!("Expected comparison to be blocked, got {other:?}"),
    }
}

#[test]
fn promoter_reference_locus_preserves_the_two_human_116_source_spellings() {
    use PromoterComparisonBlocker::*;
    let dir = tempdir().unwrap();
    let (mut engine, req) = locus_case(dir.path(), false);
    let path = dir.path().join("manifest.json");
    let mut manifest: serde_json::Value =
        serde_json::from_slice(&std::fs::read(&path).unwrap()).unwrap();
    let current = manifest["sequence_source"].as_str().unwrap().to_owned();
    let legacy = current.replace("/fasta/", "/vertebrates/fasta/");
    let key = "Human GRCh38 Ensembl 116";
    let set_extraction = |engine: &mut GentleEngine, source: &str, id: &str| {
        let row =
            &mut engine.state.metadata.get_mut("provenance").unwrap()["genome_extractions"][0];
        row["genome_id"] = id.into();
        row["sequence_source"] = source.into();
    };
    let save = |value: &serde_json::Value| {
        std::fs::write(&path, serde_json::to_vec(value).unwrap()).unwrap();
    };
    manifest["genome_id"] = key.into();
    for extracted in [&current, &legacy] {
        set_extraction(&mut engine, extracted, key);
        let mut digests = Vec::new();
        for prepared in [&current, &legacy] {
            manifest["sequence_source"] = prepared.as_str().into();
            save(&manifest);
            let report = engine.inspect_promoter_references(&req).unwrap();
            let Some(PromoterLocusComparison::Evaluated { binding, .. }) = &report.locus_comparison
            else {
                panic!("Unexpected comparison: {:?}", report.locus_comparison);
            };
            assert_eq!(&binding.sequence_source, extracted);
            assert_eq!(
                report
                    .warnings
                    .iter()
                    .any(|w| { w.contains(current.as_str()) && w.contains(legacy.as_str()) }),
                extracted != prepared
            );
            digests.push(report.content_sha256);
        }
        assert_ne!(digests[0], digests[1]);
    }

    set_extraction(&mut engine, &current, key);
    for wrong in [
        legacy.replace("release-116", "release-113"),
        current.replace("release-116", "release-113"),
        legacy.replace("ftp.ensembl.org", "example.invalid"),
        format!("{legacy}?mirror=1"),
    ] {
        manifest["sequence_source"] = wrong.into();
        save(&manifest);
        assert_blocked(&engine, &req, PreparedReferenceMismatch);
    }
    manifest["sequence_source"] = legacy.clone().into();
    manifest["genome_id"] = "another key".into();
    save(&manifest);
    assert_blocked(&engine, &req, PreparedReferenceMismatch);
    set_extraction(&mut engine, &current, "another key");
    assert_blocked(&engine, &req, PreparedReferenceMismatch);
    set_extraction(&mut engine, &current, key);
    manifest["genome_id"] = key.into();
    manifest["sequence_sha1"] = "b".repeat(40).into();
    save(&manifest);
    assert_blocked(&engine, &req, PreparedReferenceMismatch);
    manifest["sequence_sha1"] = "a".repeat(40).into();
    save(&manifest);
    let fasta = dir.path().join("sequence.fa");
    let mut bytes = std::fs::read(&fasta).unwrap();
    bytes[1003] = b'T';
    std::fs::write(fasta, bytes).unwrap();
    assert_blocked(&engine, &req, SequenceMismatch);
}

#[test]
fn promoter_reference_locus_refuses_unsupported_or_stale_extractions_without_losing_hits() {
    use PromoterComparisonBlocker::*;
    for (key, wrong, blocker) in [
        (
            "anchor_verified",
            serde_json::json!(false),
            AnchorUnverified,
        ),
        ("anchor_strand", serde_json::json!(null), AnchorUnverified),
        ("end_1based", serde_json::json!(1999), AnchorUnverified),
        ("sequence_sha1", serde_json::json!(null), AnchorUnverified),
        (
            "sequence_sha1",
            serde_json::json!("b".repeat(40)),
            PreparedReferenceMismatch,
        ),
        (
            "sequence_source",
            serde_json::json!(
                "https://ftp.ensembl.org/pub/grch37/current/fasta/homo_sapiens/dna/Homo_sapiens.GRCh37.dna_sm.toplevel.fa.gz"
            ),
            UnsupportedReference,
        ),
        (
            "sequence_source",
            serde_json::json!("Mouse GRCm39"),
            UnsupportedReference,
        ),
        (
            "chromosome",
            serde_json::json!("chr1"),
            UnsupportedReference,
        ),
        (
            "chromosome",
            serde_json::json!("NC_000001.10"),
            UnsupportedReference,
        ),
        (
            "chromosome",
            serde_json::json!("2"),
            PreparedReferenceMismatch,
        ),
        (
            "genome_id",
            serde_json::json!("GRCh38"),
            PreparedReferenceMismatch,
        ),
    ] {
        let dir = tempdir().unwrap();
        let (mut engine, req) = locus_case(dir.path(), false);
        let extractions =
            &mut engine.state.metadata.get_mut("provenance").unwrap()["genome_extractions"];
        let mut newest = extractions[0].clone();
        newest["recorded_at_unix_ms"] = serde_json::json!(2);
        newest[key] = wrong;
        extractions.as_array_mut().unwrap().push(newest);
        assert_blocked(&engine, &req, blocker);
    }
}

#[test]
fn promoter_reference_locus_refuses_missing_files_wrong_header_and_changed_bases() {
    use PromoterComparisonBlocker::*;
    let dir = tempdir().unwrap();
    let (engine, mut req) = locus_case(dir.path(), false);
    req.locus.as_mut().unwrap().gene_query = "NOT_HERE".into();
    assert_blocked(&engine, &req, InventoryUnavailable);
    req.locus.as_mut().unwrap().gene_query = "TOY".into();
    let index = dir.path().join("sequence.fa.fai");
    let record = std::fs::read_to_string(&index).unwrap();
    std::fs::write(&index, record.repeat(2)).unwrap();
    assert_blocked(&engine, &req, PreparedReferenceMismatch);
    std::fs::write(&index, record).unwrap();
    let fasta = dir.path().join("sequence.fa");
    let mut bytes = std::fs::read(&fasta).unwrap();
    bytes[1003] = b'T';
    std::fs::write(&fasta, &bytes).unwrap();
    assert_blocked(&engine, &req, SequenceMismatch);
    bytes[1] = b'2';
    std::fs::write(&fasta, &bytes).unwrap();
    assert_blocked(&engine, &req, PreparedReferenceMismatch);
    std::fs::remove_file(dir.path().join("manifest.json")).unwrap();
    assert_blocked(&engine, &req, PreparedReferenceMismatch);
    req.source.bed.expected_sha256 = None;
    assert_blocked(&engine, &req, UnverifiedQueryFiles);
}

#[test]
fn promoter_reference_human_006_preset_is_pinned_before_reading_any_files() {
    let dir = tempdir().unwrap();
    let root = dir.path().join("Human 006");
    let source = EpdReferenceSource::human_006(&root).unwrap();
    assert!(!root.exists());
    assert_eq!(source.bed.expected_rows, Some(29598));
    assert_eq!(
        source.bed.expected_sha256.as_deref(),
        Some("sha256:3ecac81b26ed99cc4d91e84f9dedd123de250a42981920d8d065e09c2ca114f8")
    );
    let names = source.symbols.as_ref().unwrap();
    assert_eq!(names.expected_rows, Some(29598));
    assert_eq!(Path::new(&names.path), root.join("db/gene_description.txt"));
    assert_eq!(source.ensembl.as_ref().unwrap().expected_rows, Some(27064));
    std::fs::create_dir(&root).unwrap();
    std::fs::write(&source.bed.path, BED).unwrap();
    let request = PromoterReferenceRequest {
        source,
        query: PromoterReferenceQuery::PromoterId("ALT_1".into()),
        locus: None,
    };
    assert!(
        GentleEngine::new()
            .inspect_promoter_references(&request)
            .unwrap_err()
            .message
            .contains("SHA-256 mismatch")
    );
}

fn table(path: &Path) -> Vec<BTreeMap<String, String>> {
    csv::ReaderBuilder::new()
        .delimiter(b'\t')
        .from_path(path)
        .unwrap()
        .deserialize()
        .collect::<Result<_, _>>()
        .unwrap()
}

#[test]
fn promoter_reference_export_matches_reviewed_report_and_retains_all_starts() {
    for reverse in [false, true] {
        let dir = tempdir().unwrap();
        let (mut engine, request) = locus_case(dir.path(), reverse);
        let before = serde_json::to_value(engine.snapshot()).unwrap();
        let report = engine.inspect_promoter_references(&request).unwrap();
        let mut unsigned = report.clone();
        unsigned.content_sha256.clear();
        assert_eq!(
            report.content_sha256,
            sha256_prefixed_bytes(&serde_json::to_vec(&unsigned).unwrap())
        );
        let input = dir.path().join("EPD request.json");
        std::fs::write(&input, serde_json::to_vec(&request).unwrap()).unwrap();
        let output = dir.path().join("reviewer's EPD.tsv");
        let command = crate::engine_shell::parse_shell_line(&format!(
            "promoters reference-export {} --output {} --approve {}",
            crate::engine_shell::quote_shell_arg(&format!("@{}", input.display())),
            crate::engine_shell::quote_shell_arg(output.to_str().unwrap()),
            report.content_sha256,
        ))
        .unwrap();
        let run = crate::engine_shell::execute_shell_command(&mut engine, &command).unwrap();
        assert!(!run.state_changed);
        let rows = table(&output);
        assert_eq!(rows.len(), if reverse { 6 } else { 7 });
        assert!(
            rows.iter()
                .all(|r| r["report_sha256"] == report.content_sha256)
        );
        assert_eq!(rows[0]["promoter_id"], "D");
        assert_eq!(rows[0]["locus_status"], "outside_locus");
        assert_eq!(rows[0]["epd_local_1based"], "");
        assert_eq!(rows.last().unwrap()["locus_status"], "different_contig");
        let tied = rows
            .iter()
            .filter(|r| r["promoter_id"] == if reverse { "C" } else { "B" })
            .collect::<Vec<_>>();
        assert_eq!(tied.len(), 2);
        assert_eq!(tied[0]["epd_local_1based"], "351");
        assert_eq!(tied[0]["offset_bp"], if reverse { "-50" } else { "50" });
        assert_eq!(tied[1]["offset_bp"], if reverse { "50" } else { "-50" });
        assert_ne!(tied[0]["tss_id"], tied[1]["tss_id"]);
        assert!(!tied[0]["annotation_source"].is_empty());
        assert_eq!(tied[0]["comparison"], "evaluated");
        let json = dir.path().join("epd.json");
        let export = Operation::ExportPromoterReferences {
            request: Box::new(request),
            path: json.to_str().unwrap().into(),
            expected_report_sha256: Some(report.content_sha256.clone()),
        };
        assert!(crate::engine::LifecycleRequest::Operation(&export).preserves_project_content());
        engine.apply(export.clone()).unwrap();
        assert_eq!(
            serde_json::from_slice::<PromoterReferenceReport>(&std::fs::read(&json).unwrap())
                .unwrap(),
            report
        );
        std::fs::write(&json, "existing file").unwrap();
        assert!(engine.apply(export).is_err());
        assert_eq!(std::fs::read_to_string(&json).unwrap(), "existing file");
        assert_eq!(engine.undo_available(), 0);
        assert_eq!(serde_json::to_value(engine.snapshot()).unwrap(), before);
    }
}

#[test]
fn promoter_reference_export_keeps_unavailable_and_empty_lookups_and_rejects_drift() {
    let dir = tempdir().unwrap();
    let (mut engine, mut req) = locus_case(dir.path(), false);
    let reserved = dir.path().join("reserved project.json");
    engine.set_host_project_path(Some(&reserved)).unwrap();
    let blocked = engine
        .export_promoter_references(&req, reserved.to_str().unwrap(), None)
        .unwrap_err();
    assert!(blocked.message.contains("protected_path"));
    assert!(!reserved.exists());
    let path = dir.path().join("report.tsv");
    let export = |req: &PromoterReferenceRequest, expected: Option<&str>| {
        engine.export_promoter_references(req, path.to_str().unwrap(), expected)
    };
    let digest = engine
        .inspect_promoter_references(&req)
        .unwrap()
        .content_sha256;
    req.source.bed.expected_rows = None;
    assert!(export(&req, Some(&digest)).is_err());
    assert!(!path.exists());
    export(&req, None).unwrap();
    let rows = table(&path);
    assert_eq!(rows.len(), 5);
    assert!(
        rows.iter()
            .all(|r| r["blocker"] == "unverified_query_files" && r["offset_bp"].is_empty())
    );
    let empty = dir.path().join("empty.tsv");
    req.locus = None;
    req.query = PromoterReferenceQuery::GeneSymbol("=missing".into());
    engine
        .export_promoter_references(&req, empty.to_str().unwrap(), None)
        .unwrap();
    let rows = table(&empty);
    assert_eq!(rows.len(), 1);
    assert_eq!(rows[0]["lookup"], "not_assessable");
    assert_eq!(rows[0]["comparison"], "not_requested");
    assert_eq!(rows[0]["query_value"], "'=missing");
    assert!(rows[0]["promoter_id"].is_empty());
}

fn adoption(request: &PromoterReferenceRequest, digest: &str, ids: &[&str]) -> Operation {
    Operation::MaterializePromoterReferences {
        request: Box::new(request.clone()),
        expected_report_sha256: digest.into(),
        promoter_ids: ids.iter().map(|id| id.to_string()).collect(),
    }
}

#[test]
fn promoter_reference_materialize_applies_only_selected_bases_and_undoes_one_batch() {
    use gb_io::seq::Location;
    for reverse in [false, true] {
        let dir = tempdir().unwrap();
        let (mut engine, request) = locus_case(dir.path(), reverse);
        let digest = engine
            .inspect_promoter_references(&request)
            .unwrap()
            .content_sha256;
        let before = engine.state().sequences["locus"].features().to_vec();
        let line = format!(
            "promoters reference-materialize {} --approve {digest} --id C --id A",
            crate::engine_shell::quote_shell_arg(&serde_json::to_string(&request).unwrap())
        );
        let cmd = crate::engine_shell::parse_shell_line(&line).unwrap();
        let result = crate::engine_shell::execute_shell_command(&mut engine, &cmd).unwrap();
        assert!(result.state_changed);
        assert_eq!(engine.undo_available(), 1);
        let after = engine.state().sequences["locus"].features().to_vec();
        assert_eq!(after.len(), before.len() + 2);
        assert_eq!(&after[..before.len()], before.as_slice());
        for (marker, (id, pos, strand_minus)) in after[before.len()..].iter().zip([
            ("A", if reverse { 699 } else { 300 }, reverse),
            ("C", if reverse { 350 } else { 649 }, !reverse),
        ]) {
            let range = Location::simple_range(pos, pos + 1);
            assert_eq!(
                marker.location,
                if strand_minus {
                    Location::Complement(Box::new(range))
                } else {
                    range
                }
            );
            assert_eq!(marker.qualifier_values("epd_reference_id").next(), Some(id));
            assert_eq!(
                marker.qualifier_values("epd_report_sha256").next(),
                Some(digest.as_str())
            );
            assert_eq!(
                marker.qualifier_values("epd_bed_sha256").next(),
                request.source.bed.expected_sha256.as_deref()
            );
            assert!(marker.qualifier_values("gene").next().is_none());
            assert!(marker.qualifier_values("transcript_id").next().is_none());
        }
        assert!(engine.apply(adoption(&request, &digest, &["B"])).is_err());
        let updated = engine
            .inspect_promoter_references(&request)
            .unwrap()
            .content_sha256;
        assert_ne!(updated, digest);
        assert!(
            engine
                .apply(adoption(&request, &updated, &["B", "A"]))
                .is_err()
        );
        assert_eq!(engine.state().sequences["locus"].features(), &after);
        engine.undo_last_operation().unwrap();
        assert_eq!(engine.state().sequences["locus"].features(), &before);
        engine.redo_last_operation().unwrap();
        assert_eq!(engine.state().sequences["locus"].features(), &after);
    }
}

#[test]
fn promoter_reference_materialize_refuses_mixed_stale_or_unverified_batches_atomically() {
    let dir = tempdir().unwrap();
    let (mut engine, mut req) = locus_case(dir.path(), false);
    let before = serde_json::to_value(engine.snapshot()).unwrap();
    let digest = engine
        .inspect_promoter_references(&req)
        .unwrap()
        .content_sha256;
    for ids in [
        &[][..],
        &["A", "A"],
        &["A", "D"],
        &["A", "E"],
        &["A", "unknown"],
    ] {
        assert!(engine.apply(adoption(&req, &digest, ids)).is_err());
    }
    assert!(engine.apply(adoption(&req, "bad digest", &["A"])).is_err());
    let original = req.clone();
    req.source.bed.expected_sha256 = None;
    let unverified = engine
        .inspect_promoter_references(&req)
        .unwrap()
        .content_sha256;
    assert!(engine.apply(adoption(&req, &unverified, &["A"])).is_err());
    req.locus = None;
    let lookup = engine
        .inspect_promoter_references(&req)
        .unwrap()
        .content_sha256;
    assert!(engine.apply(adoption(&req, &lookup, &["A"])).is_err());
    let changed = std::fs::read_to_string(&original.source.bed.path)
        .unwrap()
        .replace("1251 1311 A 900 + 1300 1311", "1252 1312 A 900 + 1301 1312");
    std::fs::write(&original.source.bed.path, changed).unwrap();
    let err = engine
        .apply(adoption(&original, &digest, &["A", "B"]))
        .unwrap_err();
    assert!(err.message.contains("SHA-256 mismatch"));
    assert_eq!(engine.undo_available(), 0);
    assert_eq!(engine.journal_len(), 0);
    assert_eq!(serde_json::to_value(engine.snapshot()).unwrap(), before);
}

#[test]
#[ignore = "requires original H_sapiens 006 files in GENTLE_TEST_EPD_006_DIR"]
fn promoter_reference_epdnew_006_p0() {
    // Independent SGA/FP controls and raw file hashes: docs/promoter_database_epdnew_006_p0.md.
    let directory = std::env::var("GENTLE_TEST_EPD_006_DIR")
        .expect("set GENTLE_TEST_EPD_006_DIR to the local 006 release root");
    assert!(!directory.trim().is_empty());
    let source = EpdReferenceSource::human_006(Path::new(&directory)).unwrap();
    let engine = GentleEngine::new();
    let inspect = |query| {
        engine
            .inspect_promoter_references(&PromoterReferenceRequest {
                locus: None,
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
