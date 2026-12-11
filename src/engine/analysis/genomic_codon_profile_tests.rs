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
