//! Hand-crafted transcript/exon geometries and invented counts; no organism fixture.

use super::*;
use crate::engine::{Operation, ProjectState};
use crate::engine_shell::{ShellCommand, execute_shell_command};
use gentle_protocol::taxonomy::*;
use serde_json::json;

const TAX: u32 = 4_000_000_081;

fn interval(start_1based: u64, end_1based: u64) -> Interval {
    Interval {
        start_1based,
        end_1based,
    }
}

fn span(id: &str, begin: usize, end: usize, peptide: &str, evidence: Evidence) -> Orf {
    Orf {
        id: id.into(),
        evidence,
        source: "hand-crafted peptide and transcript span".into(),
        geometry: Geometry::TranscriptSpan {
            start_0based: begin,
            end_0based_exclusive: end,
        },
        expected_length_aa: Some(peptide.len()),
        expected_protein: Some(peptide.into()),
    }
}

fn counts(root: &std::path::Path, newline: &str) -> CodonOptimizationPreparationRequest {
    let taxon = json!({"taxonomy":{
        "tax_id":TAX, "rank":"SPECIES", "current_scientific_name":{"name":"Invented taxon"},
        "genetic_code":{"primary":{"id":1,"name":"Standard"}}
    }});
    let mut profile = BTreeMap::new();
    for a in b"ACGT" {
        for b in b"ACGT" {
            for c in b"ACGT" {
                let codon = String::from_utf8(vec![*a, *b, *c]).unwrap();
                let n = match codon.as_str() {
                    "AAT" => 0,
                    "AAC" => 10,
                    "AAA" => 2,
                    "AAG" => 4,
                    _ => 1,
                };
                profile.insert(codon, n);
            }
        }
    }
    let record = json!({
        "schema":USAGE_SCHEMA, "tax_id":TAX, "compartment":"primary", "genetic_code_id":1,
        "source":"invented", "version":"test only", "derivation":"hand-crafted counts", "counts":profile,
    });
    let write = |name, value: serde_json::Value| {
        let path = root.join(name);
        let content = serde_json::to_string_pretty(&value)
            .unwrap()
            .replace('\n', newline);
        std::fs::write(&path, &content).unwrap();
        (
            path.to_str().unwrap().to_owned(),
            crate::digest_utils::sha256_prefixed_str(&content),
        )
    };
    let (path, hash) = write("invented taxon's snapshot.json", taxon);
    let (profile_path, profile_hash) = write("invented codon counts.json", record);
    CodonOptimizationPreparationRequest {
        schema: PREPARE_SCHEMA.into(),
        host: TaxonomyQuery {
            schema: QUERY_SCHEMA.into(),
            query: TAX.to_string(),
            snapshot: TaxonomySnapshot {
                path,
                snapshot_label: "synthetic".into(),
                expected_sha256: Some(hash),
            },
        },
        compartment: GeneticCodeCompartment::Primary,
        usage_profile: Some(
            serde_json::from_value(json!({
                "path":profile_path, "expected_sha256":profile_hash
            }))
            .unwrap(),
        ),
    }
}

fn key(locus: &str, transcript: &str, orf: &str) -> TrackKey {
    TrackKey {
        locus: locus.into(),
        transcript: transcript.into(),
        orf: orf.into(),
    }
}

fn native(id: &str, start: u64, sequence: &str, transcripts: Vec<Transcript>) -> Locus {
    Locus {
        id: id.into(),
        tax_id: TAX,
        genetic_code_id: 1,
        reference: Reference::Inline {
            assembly: format!("toy-{id}"),
            contig: format!("contig-{id}"),
            start_1based: start,
            sequence: sequence.into(),
            sequence_sha256: sha256_hex_str(sequence),
            source: "invented bases with explicit exon geometry".into(),
            transcripts,
        },
        selected_transcripts: vec![],
        additional_orfs: vec![],
        usage: None,
    }
}

fn example() -> Request {
    // Forward spliced: ATG AAT GAA AAA TAA, alternate starts at spliced offset 4.
    let principal = Transcript {
        id: "plus".into(),
        version: Some(1),
        label: "Forward".into(),
        biotype: "nonsense_mediated_decay".into(),
        strand: 1,
        exons: vec![interval(100, 107), interval(115, 125)],
        orfs: vec![span("primary", 0, 15, "MNEK", Evidence::Annotated)],
    };
    let noncoding = Transcript {
        id: "noncoding".into(),
        biotype: "lncRNA".into(),
        orfs: vec![],
        ..principal.clone()
    };
    let partial = Transcript {
        id: "partial".into(),
        orfs: vec![Orf {
            geometry: Geometry::Partial,
            ..principal.orfs[0].clone()
        }],
        ..principal.clone()
    };
    let mut left = native(
        "A",
        100,
        "ATGAATGANNNNNNNAAAATAATTAG",
        vec![principal, noncoding, partial],
    );
    left.additional_orfs = vec![
        AdditionalOrf {
            transcript: "plus.1".into(),
            orf: span("alternative", 4, 19, "MKNN", Evidence::PredictedMapping),
        },
        AdditionalOrf {
            transcript: "plus.1".into(),
            orf: Orf {
                geometry: Geometry::Unresolved {
                    reason: "Two compatible mappings; no unique binding".into(),
                },
                ..span("ambiguous", 0, 0, "M", Evidence::PredictedMapping)
            },
        },
        AdditionalOrf {
            transcript: "plus.2".into(),
            orf: span("wrong-version", 4, 19, "MKNN", Evidence::PredictedMapping),
        },
    ];
    // Reverse spliced: ATG AAT TAA, internal triplet crosses a different junction.
    let right = native(
        "B",
        196,
        "TTAANNNNTTCAT",
        vec![Transcript {
            id: "minus".into(),
            version: Some(4),
            label: "Reverse".into(),
            biotype: "protein_coding".into(),
            strand: -1,
            exons: vec![interval(196, 199), interval(204, 208)],
            orfs: vec![span("reverse", 0, 9, "MN", Evidence::Annotated)],
        }],
    );
    let first = key("A", "plus.1", "primary");
    let second = key("B", "minus.4", "reverse");
    Request {
        schema: REQUEST_SCHEMA.into(),
        loci: vec![left, right],
        feature_profiles: vec![],
        include_svg: true,
        overlaps: vec![Overlap {
            id: "two-frames".into(),
            first: first.clone(),
            second: key("A", "plus.1", "alternative"),
        }],
        alignments: vec![Alignment {
            id: "hand-aligned".into(),
            source: "synthetic alignment with a gap and unaligned residue".into(),
            kind: AlignmentKind::PfamMatchColumns,
            relationship: Relationship::ProteinDomain,
            members: vec![
                AlignmentMember {
                    track: first,
                    lineage: Some("left".into()),
                    aligned: "MNE".into(),
                    residues_1based: vec![Some(1), Some(2), Some(3)],
                },
                AlignmentMember {
                    track: second,
                    lineage: Some("right".into()),
                    aligned: "MN-".into(),
                    residues_1based: vec![Some(1), Some(2), None],
                },
            ],
        }],
    }
}

#[test]
fn genomic_codon_profile_projects_both_strands_through_op_without_mutation() {
    let root = tempfile::tempdir().unwrap();
    let mut engine = GentleEngine::from_state(ProjectState::default());
    let before = serde_json::to_value(engine.state()).unwrap();
    for newline in ["\n", "\r\n"] {
        let mut request = example();
        request.loci[0].usage = Some(counts(root.path(), newline));
        let op = Operation::BuildGenomicCodonProfile {
            request: Box::new(request),
        };
        assert!(
            super::super::operation_lifecycle::LifecycleRequest::Operation(&op)
                .preserves_project_content()
        );
        let result = execute_shell_command(
            &mut engine,
            &ShellCommand::Op {
                payload: serde_json::to_string(&op).unwrap(),
            },
        )
        .unwrap();
        assert!(!result.state_changed);
        let report: Report =
            serde_json::from_value(result.output["result"]["genomic_codon_profile"].clone())
                .unwrap();
        let left = &report.loci[0];
        let right = &report.loci[1];
        let forward = &left.transcripts[0];
        assert_eq!(forward.biotype, "nonsense_mediated_decay");
        assert_eq!(
            forward.orfs[0].translation_check.as_deref(),
            Some("exact_peptide")
        );
        assert_eq!(
            forward.orfs[0].codons[2].genomic_positions_1based,
            [106, 107, 115]
        );
        assert_eq!(
            forward.orfs[1].codons[1].genomic_positions_1based,
            [107, 115, 116]
        );
        assert_eq!(
            forward.orfs[1].codons[1]
                .usage
                .as_ref()
                .unwrap()
                .reference_count,
            "2"
        );
        assert_eq!(forward.orfs[2].status, "unresolved");
        assert_eq!(left.transcripts[1].status, "no_annotated_cds");
        assert_eq!(left.transcripts[2].orfs[0].status, "partial_cds");
        assert_eq!(left.transcripts[3].status, "invalid_binding");
        assert_ne!(left.assembly, right.assembly);
        let columns = &report.alignments[0].columns;
        let zero = columns[1].cells[0]
            .as_ref()
            .unwrap()
            .usage
            .as_ref()
            .unwrap();
        assert_eq!(
            (&*zero.reference_count, &*zero.reference_synonym_max_count),
            ("0", "10")
        );
        let missing = columns[1].cells[1].as_ref().unwrap();
        assert!(missing.usage.is_none());
        assert_eq!(missing.genomic_positions_1based, [205, 204, 199]);
        assert!(columns[2].cells[1].is_none());
        assert_eq!(columns[1].stats.eligible, 2);
        assert_eq!(columns[1].stats.scored, 1);
        assert_eq!(columns[1].stats.mean, Some(0.));
        assert_eq!(
            columns[1].residue_strata[&'N'].represented_lineages,
            Some(2)
        );
        let overlap = &report.overlaps[0];
        assert_eq!(overlap.shared_bases, 11);
        assert_eq!(overlap.first.included_codon_indices_1based, [3, 4]);
        assert_eq!(overlap.second.included_codon_indices_1based, [2, 3]);
        assert_eq!(overlap.first.mean, Some(0.75));
        assert_eq!(overlap.second.mean, Some(0.25));
        assert_eq!(report.figures.len(), 4);
        assert!(
            report
                .figures
                .iter()
                .any(|f| f.svg.contains("Alignment gap"))
        );
        assert_eq!(serde_json::to_value(engine.state()).unwrap(), before);
    }
}

// Invented FT rows for the versioned transcripts in example(), not UniProt data.
const FORWARD_ENTRY: &str = r#"ID   FORWARD_TOY Reviewed; 4 AA.
AC   TOY1;
OX   NCBI_TaxID=4000000081;
CC   -!- ALTERNATIVE PRODUCTS:
CC       Event=Alternative splicing; Named isoforms=2;
CC         Name=1;
CC           IsoId=TOY1-1; Sequence=Displayed;
CC         Name=2;
CC           IsoId=TOY1-2; Sequence=VSP_000001;
FT   DOMAIN 2..4
FT                   /evidence="invented"
FT   TRANSMEM 2
FT   TRANSMEM 4
FT   REGION <2..3
FT   SIGNAL 1
SQ   SEQUENCE 4 AA;
     MNEK
//
"#;

const REVERSE_ENTRY: &str = "ID   REVERSE_TOY Reviewed; 2 AA.
AC   TOY2;
OX   NCBI_TaxID=4000000081;
FT   TOPO_DOM 2
SQ   SEQUENCE 2 AA;
     MN
//
";

fn saved_feature_example(raw: &str) -> (GentleEngine, Request) {
    let mut engine = GentleEngine::from_state(ProjectState::default());
    let mut request = example();
    for (record, track, isoform, indices) in [
        (
            raw,
            key("A", "plus.1", "primary"),
            "TOY1-1",
            vec![1, 2, 3, 4, 5],
        ),
        (
            REVERSE_ENTRY,
            key("B", "minus.4", "reverse"),
            "TOY2",
            vec![1],
        ),
    ] {
        let entry =
            crate::uniprot::parse_swiss_prot_text(record, "synthetic-v1", None, None).unwrap();
        request.feature_profiles.push(FeatureSelection {
            track,
            entry_id: entry.entry_id.clone(),
            uniprot_sha256: sha256_hex_str(record),
            isoform: isoform.into(),
            feature_indices_1based: indices,
            flank_residues: 3,
        });
        engine.upsert_uniprot_entry(entry).unwrap();
    }
    let saved = serde_json::to_vec(engine.state()).unwrap();
    (
        GentleEngine::from_state(serde_json::from_slice(&saved).unwrap()),
        request,
    )
}

#[test]
fn genomic_codon_profile_saved_features_preserve_positions_counts_and_scores_through_op() {
    let root = tempfile::tempdir().unwrap();
    for newline in ["\n", "\r\n"] {
        let (mut engine, mut request) =
            saved_feature_example(&FORWARD_ENTRY.replace('\n', newline));
        request.loci[0].usage = Some(counts(root.path(), newline));
        let before = serde_json::to_value(engine.state()).unwrap();
        let op = Operation::BuildGenomicCodonProfile {
            request: Box::new(request),
        };
        let result = execute_shell_command(
            &mut engine,
            &ShellCommand::Op {
                payload: serde_json::to_string(&op).unwrap(),
            },
        )
        .unwrap();
        assert!(!result.state_changed);
        assert_eq!(serde_json::to_value(engine.state()).unwrap(), before);
        let report: Report =
            serde_json::from_value(result.output["result"]["genomic_codon_profile"].clone())
                .unwrap();
        let forward = &report.feature_profiles[0];
        assert_eq!(forward.status, "exact_peptide");
        assert_eq!(forward.peptide_sha256, sha256_hex_str("MNEK"));
        let domain = &forward.features[0];
        assert_eq!(domain.qualifiers["evidence"], "invented");
        assert_eq!(domain.windows[0].points[0].status, "excluded_start");
        assert!(domain.windows[0].amino_acid_counts.is_empty());
        assert_eq!(domain.windows[2].covered_residues, 0);
        let core = &domain.windows[1];
        assert_eq!(
            (core.eligible, core.scored, core.zero_count, core.missing),
            (3, 2, 1, 0)
        );
        assert_eq!(core.gc3_fraction, Some(0.0));
        assert_eq!(core.amino_acid_counts[&'K'], 1);
        assert_eq!(core.points[0].status, "zero_count");
        assert!(core.points[0].bits.is_none());
        let (_, orf) = track(&report.loci, &forward.selection.track).unwrap();
        assert_eq!(
            orf.codons[core.points[1].residue_1based - 1].genomic_positions_1based,
            [106, 107, 115]
        );
        let last = &core.points[2];
        let k = last.bits.unwrap();
        assert!((k.synonymous_centered + 2.0 / 3.0).abs() < 1e-12);
        assert!((k.relative_to_mean_sense - (2.0_f64 * 61.0 / 73.0).log2()).abs() < 1e-12);
        assert!((last.cumulative_bits.unwrap().synonymous_centered + 2.0 / 3.0).abs() < 1e-12);
        assert!((core.mean_bits.unwrap().synonymous_centered + 1.0 / 3.0).abs() < 1e-12);
        assert!(
            (core.mean_bits.unwrap().relative_to_mean_sense - 0.2409127786828691).abs() < 1e-12
        );
        assert_eq!(forward.features[3].status, "unresolved_bounds");
        assert_eq!(forward.features[4].status, "unsupported_feature");
        assert!(forward.features[3..].iter().all(|f| f.windows.is_empty()));
        let reverse = &report.feature_profiles[1];
        let core = &reverse.features[0].windows[1];
        assert_eq!((core.missing, core.zero_count, core.scored), (1, 0, 0));
        assert!(core.mean_bits.is_none());
        let (_, orf) = track(&report.loci, &reverse.selection.track).unwrap();
        assert_eq!(
            orf.codons[core.points[0].residue_1based - 1].genomic_positions_1based,
            [205, 204, 199]
        );
    }
}

#[test]
fn genomic_codon_profile_feature_flanks_stop_at_neighbor_and_flag_shared_residues() {
    let (engine, mut request) = saved_feature_example(FORWARD_ENTRY);
    request.feature_profiles[0].feature_indices_1based = vec![2, 3];
    let report = engine.build_genomic_codon_profile(request).unwrap();
    let rows = &report.feature_profiles[0].features;
    for window in [&rows[0].windows[2], &rows[1].windows[0]] {
        assert_eq!(window.covered_residues, 1);
        assert_eq!(window.points[0].residue_1based, 3);
        assert!(window.points[0].shared);
    }
    assert!(!rows[0].windows[1].points[0].shared);
    assert_eq!(rows[1].windows[2].covered_residues, 0);
}

#[test]
fn genomic_codon_profile_unselected_helix_clips_without_sharing() {
    let (engine, mut request) = saved_feature_example(FORWARD_ENTRY);
    request.feature_profiles[0].feature_indices_1based = vec![2];
    let report = engine.build_genomic_codon_profile(request).unwrap();
    let rows = &report.feature_profiles[0].features;
    assert_eq!(rows.len(), 1);
    let flank = &rows[0].windows[2];
    assert_eq!(flank.region, "c_flank");
    assert_eq!(flank.points.len(), 1);
    assert_eq!(flank.points[0].residue_1based, 3);
    assert!(!flank.points[0].shared);
}

#[test]
fn genomic_codon_profile_uncertain_neighbor_only_blocks_flanked_comparison() {
    let raw = FORWARD_ENTRY.replace("TRANSMEM 4", "TRANSMEM <4");
    let (engine, mut request) = saved_feature_example(&raw);
    request.feature_profiles[0].feature_indices_1based = vec![2];
    let report = engine.build_genomic_codon_profile(request.clone()).unwrap();
    let helix = &report.feature_profiles[0].features[0];
    assert_eq!(helix.status, "unresolved_neighbor");
    assert!(helix.windows.is_empty());

    request.feature_profiles[0].flank_residues = 0;
    request.feature_profiles[0].feature_indices_1based = vec![2, 3];
    let report = engine.build_genomic_codon_profile(request).unwrap();
    let rows = &report.feature_profiles[0].features;
    assert_eq!(rows[0].status, "mapped");
    let windows = &rows[0].windows;
    assert_eq!(windows.len(), 3);
    assert!(windows[0].points.is_empty() && windows[2].points.is_empty());
    assert_eq!(windows[1].points.len(), 1);
    assert_eq!(windows[1].points[0].residue_1based, 2);
    assert_eq!(rows[1].status, "unresolved_bounds");
    assert!(rows[1].windows.is_empty());
}

#[test]
fn genomic_codon_profile_overlapping_and_adjacent_helices_are_distinct() {
    let (engine, mut request) =
        saved_feature_example(&FORWARD_ENTRY.replace("TRANSMEM 4", "TRANSMEM 2..4"));
    request.feature_profiles[0].feature_indices_1based = vec![2];
    let report = engine.build_genomic_codon_profile(request).unwrap();
    let helix = &report.feature_profiles[0].features[0];
    assert_eq!(helix.status, "overlapping_helices");
    assert!(helix.windows.is_empty());

    let (engine, mut request) =
        saved_feature_example(&FORWARD_ENTRY.replace("TRANSMEM 4", "TRANSMEM 3..4"));
    request.feature_profiles[0].feature_indices_1based = vec![2, 3];
    let report = engine.build_genomic_codon_profile(request).unwrap();
    let rows = &report.feature_profiles[0].features;
    assert_eq!(rows.len(), 2);
    for (row, facing) in [(&rows[0], 2), (&rows[1], 0)] {
        assert_eq!(row.status, "mapped");
        assert_eq!(row.windows[facing].covered_residues, 0);
        assert!(row.windows[facing].points.is_empty());
    }
}

#[test]
fn genomic_codon_profile_changed_saved_qualifier_invalidates_old_request() {
    let (_, original) = saved_feature_example(FORWARD_ENTRY);
    let changed = FORWARD_ENTRY.replace("invented", "revised");
    let (reopened, current) = saved_feature_example(&changed);
    let report = reopened.build_genomic_codon_profile(current).unwrap();
    assert_eq!(report.feature_profiles[0].status, "exact_peptide");
    assert_eq!(
        report.feature_profiles[0].features[0].qualifiers["evidence"],
        "revised"
    );
    let err = reopened.build_genomic_codon_profile(original).unwrap_err();
    assert!(err.to_string().contains("UniProt record SHA-256 mismatch"));
}

#[test]
fn genomic_codon_profile_feature_binding_refuses_ambiguous_mismatched_or_stale_evidence() {
    for (from, to, status) in [
        ("VSP_000001", "Displayed", "ambiguous_isoform"),
        ("TOY1-2", "TOY1-1", "ambiguous_isoform"),
        ("MNEK", "MNEQ", "peptide_mismatch"),
        ("Reviewed;", "Unreviewed;", "not_reviewed"),
        ("4000000081", "42", "taxon_unresolved_or_mismatched"),
    ] {
        let (engine, request) = saved_feature_example(&FORWARD_ENTRY.replace(from, to));
        let report = engine.build_genomic_codon_profile(request).unwrap();
        assert_eq!(report.feature_profiles[0].status, status);
        assert!(report.feature_profiles[0].features.is_empty());
    }
    let (engine, mut request) = saved_feature_example(FORWARD_ENTRY);
    request.feature_profiles[0].isoform = "TOY1-2".into();
    let report = engine.build_genomic_codon_profile(request.clone()).unwrap();
    assert_eq!(report.feature_profiles[0].status, "isoform_mismatch");
    assert!(report.feature_profiles[0].features.is_empty());
    request.feature_profiles[0].uniprot_sha256 = "0".repeat(64);
    assert!(
        engine
            .build_genomic_codon_profile(request)
            .unwrap_err()
            .to_string()
            .contains("UniProt record SHA-256 mismatch")
    );
}

#[test]
fn genomic_codon_profile_features_are_opt_in_and_indices_are_checked() {
    let (engine, mut request) = saved_feature_example(FORWARD_ENTRY);
    for indices in [vec![], vec![0], vec![6], vec![2, 2]] {
        request.feature_profiles[0].feature_indices_1based = indices;
        assert!(engine.build_genomic_codon_profile(request.clone()).is_err());
    }
    let wire = serde_json::to_value(example()).unwrap();
    assert!(wire.get("feature_profiles").is_none());
    let report = engine
        .build_genomic_codon_profile(serde_json::from_value(wire).unwrap())
        .unwrap();
    assert!(
        serde_json::to_value(report)
            .unwrap()
            .get("feature_profiles")
            .is_none()
    );
}

#[test]
fn genomic_codon_profile_rejects_stale_sources_and_invalid_columns() {
    let mut request = example();
    request.alignments[0].members[0].aligned = "MPE".into();
    let engine = GentleEngine::from_state(ProjectState::default());
    assert!(
        engine
            .build_genomic_codon_profile(request)
            .unwrap_err()
            .to_string()
            .contains("residue 2")
    );
    let mut request = example();
    if let Reference::Inline { sequence, .. } = &mut request.loci[0].reference {
        sequence.push('A');
    }
    assert!(
        engine
            .build_genomic_codon_profile(request)
            .unwrap_err()
            .to_string()
            .contains("SHA-256 mismatch")
    );
}

#[test]
fn genomic_codon_profile_uses_pinned_ensembl_bytes_not_the_cached_summary() {
    let lookup = json!({
        "id":"SyntheticGene", "version":3, "assembly_name":"ToyAssembly",
        "seq_region_name":"SyntheticContig", "start":196, "end":208, "strand":-1,
        "Transcript":[{
            "id":"SyntheticTranscript", "version":2, "biotype":"protein_coding", "strand":-1,
            "Exon":[{"id":"high", "start":204, "end":208}, {"id":"low", "start":196, "end":199}],
            "Translation":{"id":"SyntheticProtein", "version":4, "start":199, "end":208, "length":2}
        }]
    });
    // Ensembl's gene sequence is in gene orientation, not reference-forward.
    let sequence = json!({
        "id":"SyntheticGene",
        "desc":"chromosome:ToyAssembly:SyntheticContig:196:208:-1",
        "seq":"ATGAANNNNTTAA"
    });
    for newline in ["\n", "\r\n"] {
        let lookup = serde_json::to_string_pretty(&lookup)
            .unwrap()
            .replace('\n', newline);
        let sequence = serde_json::to_string_pretty(&sequence)
            .unwrap()
            .replace('\n', newline);
        let mut engine = GentleEngine::from_state(ProjectState::default());
        engine
            .upsert_ensembl_gene_entry(crate::ensembl_gene::EnsemblGeneEntry {
                entry_id: "synthetic-entry".into(),
                assembly_name: Some("WrongCachedAssembly".into()),
                sequence: "AAAA".into(),
                lookup_source_url: "synthetic lookup payload".into(),
                sequence_source_url: "synthetic sequence payload".into(),
                raw_lookup_json: lookup.clone(),
                raw_sequence_json: sequence.clone(),
                ..Default::default()
            })
            .unwrap();
        let mut locus = native("stored", 1, "N", vec![]);
        locus.reference = Reference::EnsemblEntry {
            entry_id: "synthetic-entry".into(),
            assembly: "ToyAssembly".into(),
            lookup_sha256: sha256_hex_str(&lookup),
            sequence_sha256: sha256_hex_str(&sequence),
        };
        let request = Request {
            schema: REQUEST_SCHEMA.into(),
            loci: vec![locus],
            feature_profiles: vec![],
            alignments: vec![],
            overlaps: vec![],
            include_svg: false,
        };
        let report = engine.build_genomic_codon_profile(request.clone()).unwrap();
        let codons = &report.loci[0].transcripts[0].orfs[0].codons;
        assert_eq!(report.loci[0].assembly, "ToyAssembly");
        assert_eq!(codons[1].triplet, "AAT");
        assert_eq!(codons[1].genomic_positions_1based, [205, 204, 199]);
        assert_eq!(codons[2].residue, '*');

        let mut stale = engine.get_ensembl_gene_entry("synthetic-entry").unwrap();
        stale.raw_lookup_json.push(' ');
        engine.upsert_ensembl_gene_entry(stale).unwrap();
        assert!(
            engine
                .build_genomic_codon_profile(request)
                .unwrap_err()
                .to_string()
                .contains("Ensembl annotation SHA-256 mismatch")
        );
    }
}
