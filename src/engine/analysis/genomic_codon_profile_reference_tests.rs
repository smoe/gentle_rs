//! Offline human Swiss-Prot / Ensembl 116 cases; see the fixture README for provenance.

use super::*;
use crate::engine::{Engine, Operation, ProjectState};
use crate::engine_shell::{ShellCommand, execute_shell_command};
use std::path::Path;

const DATA: &str = concat!(
    env!("CARGO_MANIFEST_DIR"),
    "/test_files/fixtures/uniprot_feature_windows/data"
);

#[derive(serde::Deserialize)]
struct Expected {
    peptide_sha256: String,
    positions_sha256: String,
    features: Vec<(usize, String, String)>,
}

fn saved_panel(accessions: &[&str], request_file: &str) -> (GentleEngine, Request) {
    let data = Path::new(DATA);
    let mut engine = GentleEngine::from_state(ProjectState::default());
    for accession in accessions {
        engine
            .apply(Operation::ImportUniprotSwissProt {
                path: data
                    .join(format!("{accession}.txt"))
                    .to_str()
                    .unwrap()
                    .into(),
                entry_id: None,
            })
            .unwrap();
    }
    let dir = tempfile::tempdir().unwrap();
    let path = dir.path().join("Saved panel.gentle.json");
    engine.state().save_to_path(path.to_str().unwrap()).unwrap();
    let saved = ProjectState::load_from_path(path.to_str().unwrap()).unwrap();
    let request = std::fs::read(data.join(request_file)).unwrap();
    (
        GentleEngine::from_state(saved),
        serde_json::from_slice(&request).unwrap(),
    )
}

fn saved_four() -> (GentleEngine, Request) {
    saved_panel(&["P04637", "O15350", "Q01094", "Q9HBE1"], "request.json")
}

fn check_mapped_windows(
    features: &[FeatureObservation],
    expected: &[(usize, String, String)],
    length: usize,
) {
    let mut visits = vec![0usize; length + 1];
    assert_eq!(features.len(), expected.len());
    for (feature, (index, key, location)) in features.iter().zip(expected) {
        assert_eq!(feature.feature_index_1based, *index);
        assert_eq!(&feature.kind, key);
        assert_eq!(&feature.raw_location, location);
        assert_eq!(feature.status, "mapped");
        let (a, b) = location.split_once("..").unwrap();
        let (first, last) = (a.parse::<usize>().unwrap(), b.parse::<usize>().unwrap());
        let ranges = [
            ("n_flank", first.saturating_sub(5).max(1)..first),
            ("core", first..last + 1),
            ("c_flank", last + 1..(last + 5).min(length) + 1),
        ];
        assert_eq!(feature.windows.len(), ranges.len());
        for (window, (name, residues)) in feature.windows.iter().zip(ranges) {
            assert_eq!(window.region, name);
            assert_eq!(window.covered_residues, residues.len());
            assert_eq!(window.points.len(), residues.len());
            assert_eq!(
                window.eligible,
                residues.len() - usize::from(residues.contains(&1))
            );
            assert_eq!(window.missing, window.eligible);
            assert_eq!((window.scored, window.zero_count), (0, 0));
            assert!(window.mean_bits.is_none());
            for (point, position) in window.points.iter().zip(residues) {
                visits[position] += 1;
                assert_eq!(point.residue_1based, position);
                let status = if position == 1 {
                    "excluded_start"
                } else {
                    "missing_reference"
                };
                assert_eq!(point.status, status);
                assert!(point.bits.is_none() && point.cumulative_bits.is_none());
            }
        }
    }
    for feature in features {
        for point in feature.windows.iter().flat_map(|w| &w.points) {
            assert_eq!(point.shared, visits[point.residue_1based] > 1);
        }
    }
}

fn replay(engine: &mut GentleEngine, request: Request) -> Report {
    let before = serde_json::to_value(engine.state()).unwrap();
    let op = Operation::BuildGenomicCodonProfile {
        request: Box::new(request),
    };
    let run = execute_shell_command(
        engine,
        &ShellCommand::Op {
            payload: serde_json::to_string(&op).unwrap(),
        },
    )
    .unwrap();
    assert!(!run.state_changed);
    assert_eq!(serde_json::to_value(engine.state()).unwrap(), before);
    serde_json::from_value(run.output["result"]["genomic_codon_profile"].clone()).unwrap()
}

// Full genomic coordinates from the separate GTF CDS and stop blocks,
// including split triplets in translation order.
fn positions_digest(codons: &[Codon]) -> String {
    let positions = codons
        .iter()
        .flat_map(|c| c.genomic_positions_1based)
        .map(|p| p.to_string())
        .collect::<Vec<_>>()
        .join(",");
    sha256_hex_str(&positions)
}

fn check_translation(codons: &[Codon], length: usize, case: &Expected, gene: &str) {
    assert_eq!(codons.len(), length + 1);
    assert_eq!(codons[length].kind, CodonKind::Stop);
    assert_eq!(positions_digest(codons), case.positions_sha256, "{gene}");
    let peptide: String = codons[..length].iter().map(|c| c.residue).collect();
    assert_eq!(sha256_hex_str(&peptide), case.peptide_sha256, "{gene}");
}

#[test]
fn genomic_codon_profile_reference_saved_human_windows_match_cds_blocks() {
    let (mut engine, request) = saved_four();
    let expected: BTreeMap<String, Expected> =
        serde_json::from_slice(&std::fs::read(Path::new(DATA).join("expected.json")).unwrap())
            .unwrap();
    let report = replay(&mut engine, request);
    assert_eq!(report.loci.len(), 4);
    assert_eq!(report.feature_profiles.len(), 4);
    for (gene, accession, strand, length, count) in [
        ("TP53", "P04637", -1, 393, 20),
        ("TP73", "O15350", 1, 636, 7),
        ("E2F1", "Q01094", -1, 437, 10),
        ("PATZ1", "Q9HBE1", -1, 687, 4),
    ] {
        let case = &expected[gene];
        let profile = report
            .feature_profiles
            .iter()
            .find(|p| p.selection.track.locus == gene)
            .unwrap();
        assert_eq!(profile.accession, accession);
        assert_eq!(profile.status, "exact_peptide", "{gene}");
        assert_eq!(profile.peptide_sha256, case.peptide_sha256);
        assert_eq!(profile.features.len(), count);
        let domains: Vec<_> = profile
            .features
            .iter()
            .filter(|row| row.kind == "DOMAIN")
            .collect();
        match gene {
            "TP73" => {
                assert_eq!(domains.len(), 1);
                assert_eq!(domains[0].note.as_deref(), Some("SAM"));
                assert!(!domains[0].qualifiers.contains_key("evidence"));
            }
            "PATZ1" => {
                assert_eq!(domains.len(), 1);
                assert_eq!(domains[0].note.as_deref(), Some("BTB"));
                assert_eq!(
                    domains[0].qualifiers["evidence"],
                    "ECO:0000255|PROSITE-ProRule:PRU00037"
                );
            }
            _ => assert!(domains.is_empty()),
        }
        let (locus, orf) = track(&report.loci, &profile.selection.track).unwrap();
        assert_eq!(locus.assembly, "GRCh38");
        assert_eq!(locus.transcripts[0].strand, strand);
        assert_eq!(locus.usage.status, "reference_unavailable");
        check_translation(&orf.codons, length, case, gene);
        // A visible splice junction within a selected core for each protein.
        let (residue, triplet): (usize, [u64; 3]) = match gene {
            "TP53" => (25, [7_676_522, 7_676_521, 7_676_403]),
            "TP73" => (495, [3_731_064, 3_731_065, 3_731_463]),
            "E2F1" => (118, [33_680_326, 33_679_974, 33_679_973]),
            "PATZ1" => (549, [31_328_787, 31_327_309, 31_327_308]),
            _ => unreachable!(),
        };
        assert_eq!(
            orf.codons[residue - 1].genomic_positions_1based,
            triplet,
            "{gene}"
        );
        assert_eq!(profile.selection.flank_residues, 5);
        check_mapped_windows(&profile.features, &case.features, length);
    }
}

#[test]
fn genomic_codon_profile_reference_missing_ambiguous_and_conflicting_evidence() {
    let (mut engine, mut request) = saved_four();
    let empty = GentleEngine::from_state(ProjectState::default());
    let error = empty
        .build_genomic_codon_profile(request.clone())
        .unwrap_err();
    assert!(error.to_string().contains("not found in project metadata"));

    // Keep both real proteins, but deliberately cross their MANE tracks.
    let profiles = &mut request.feature_profiles;
    let tp53 = profiles
        .iter()
        .position(|p| p.track.locus == "TP53")
        .unwrap();
    let tp73 = profiles
        .iter()
        .position(|p| p.track.locus == "TP73")
        .unwrap();
    let original = profiles[tp53].track.clone();
    profiles[tp53].track = profiles[tp73].track.clone();
    profiles[tp73].track = original;

    // Synthetic fault only in memory. Re-pin it so the isoform guard, rather
    // than a stale-record refusal, is what prevents the PATZ1 mapping.
    let patz = profiles
        .iter_mut()
        .find(|p| p.track.locus == "PATZ1")
        .unwrap();
    let raw = engine
        .get_uniprot_entry(&patz.entry_id)
        .unwrap()
        .raw_swiss_prot_text;
    let ambiguous = raw.replace("Sequence=VSP_008799, VSP_008800;", "Sequence=Displayed;");
    assert_ne!(raw, ambiguous);
    patz.uniprot_sha256 = sha256_hex_str(&ambiguous);
    let entry =
        crate::uniprot::parse_swiss_prot_text(&ambiguous, "synthetic fault", None, None).unwrap();
    engine.upsert_uniprot_entry(entry).unwrap();
    let report = engine.build_genomic_codon_profile(request).unwrap();
    let mut accessions: Vec<_> = report
        .feature_profiles
        .iter()
        .map(|profile| profile.accession.as_str())
        .collect();
    accessions.sort_unstable();
    assert_eq!(accessions, ["O15350", "P04637", "Q01094", "Q9HBE1"]);
    for profile in report.feature_profiles {
        match profile.accession.as_str() {
            "P04637" | "O15350" => assert_eq!(profile.status, "peptide_mismatch"),
            "Q9HBE1" => assert_eq!(profile.status, "ambiguous_isoform"),
            "Q01094" => {
                assert_eq!(profile.status, "exact_peptide");
                assert_eq!(profile.features.len(), 10);
                continue;
            }
            other => panic!("Unexpected accession {other}"),
        }
        assert!(profile.features.is_empty());
    }
}

fn saved_egfr() -> (GentleEngine, Request) {
    saved_panel(&["P00533"], "egfr_request.json")
}

fn egfr_track(report: &Report) -> (&FeatureProfile, &[Codon]) {
    assert_eq!(report.loci.len(), 1);
    assert_eq!(report.feature_profiles.len(), 1);
    let profile = &report.feature_profiles[0];
    let selection = &profile.selection;
    assert_eq!(profile.accession, "P00533");
    assert_eq!(profile.status, "exact_peptide");
    assert_eq!(selection.isoform, "P00533-1");
    assert_eq!(selection.flank_residues, 5);
    assert_eq!(selection.track.locus, "EGFR");
    assert_eq!(selection.track.transcript, "ENST00000275493.7");
    assert_eq!(selection.track.orf, "ENSP00000275493.2");
    let (locus, orf) = track(&report.loci, &selection.track).unwrap();
    assert_eq!(locus.assembly, "GRCh38");
    assert_eq!(locus.contig, "7");
    assert_eq!(locus.transcripts[0].strand, 1);
    assert_eq!(locus.usage.status, "reference_unavailable");
    (profile, &orf.codons)
}

fn check_egfr_windows(profile: &FeatureProfile, codons: &[Codon], with_topology: bool) {
    let expected: BTreeMap<String, Expected> =
        serde_json::from_slice(&std::fs::read(Path::new(DATA).join("egfr_expected.json")).unwrap())
            .unwrap();
    let case = &expected["EGFR"];
    assert_eq!(case.features.len(), 7);
    assert_eq!(
        case.features[0],
        (1, "SIGNAL".to_owned(), "1..24".to_owned())
    );
    assert_eq!(profile.peptide_sha256, case.peptide_sha256);
    check_translation(codons, 1210, case, "EGFR");
    let (signal, mapped) = profile.features.split_first().unwrap();
    assert_eq!(signal.feature_index_1based, 1);
    assert_eq!(signal.kind, "SIGNAL");
    assert_eq!(signal.raw_location, "1..24");
    assert_eq!(signal.status, "unsupported_feature");
    assert!(signal.windows.is_empty());
    assert_eq!(
        signal.qualifiers["evidence"],
        "ECO:0000269|PubMed:15340161, ECO:0000269|PubMed:6328312, ECO:0000269|Ref.16"
    );
    let rows: Vec<_> = case.features[1..]
        .iter()
        .filter(|(_, key, _)| with_topology || key != "TOPO_DOM")
        .cloned()
        .collect();
    assert_eq!(mapped.len(), if with_topology { 6 } else { 4 });
    check_mapped_windows(mapped, &rows, 1210);
    // Fixed intersections of the selected precursor intervals plus five-residue flanks.
    // Unlike the general visit counter this expectation is independent of the report.
    for point in mapped
        .iter()
        .flat_map(|f| &f.windows)
        .flat_map(|w| &w.points)
    {
        let pos = point.residue_1based;
        let shared = if with_topology {
            matches!(pos, 641..=650 | 664..=673 | 683..=984 | 1092..=1142)
        } else {
            (707..=709).contains(&pos)
        };
        assert_eq!(point.shared, shared, "EGFR precursor position {pos}");
    }
}

#[test]
fn genomic_codon_profile_egfr_saved_precursor_maps_domain_helix_and_topology() {
    let (mut engine, request) = saved_egfr();
    let report = replay(&mut engine, request);
    let (profile, codons) = egfr_track(&report);
    check_egfr_windows(profile, codons, true);
    let rows = &profile.features[1..];
    assert_eq!(rows[0].note.as_deref(), Some("Extracellular"));
    assert_eq!(rows[1].note.as_deref(), Some("Helical"));
    assert_eq!(rows[2].note.as_deref(), Some("Cytoplasmic"));
    for row in &rows[..3] {
        assert_eq!(row.qualifiers["evidence"], "ECO:0000255");
    }
    assert_eq!(rows[3].note.as_deref(), Some("Protein kinase"));
    assert_eq!(
        rows[3].qualifiers["evidence"],
        "ECO:0000255|PROSITE-ProRule:PRU00159"
    );
    assert_eq!(
        rows[4].note.as_deref(),
        Some("Important for dimerization, phosphorylation and activation")
    );
    assert!(!rows[4].qualifiers.contains_key("evidence"));
    assert_eq!(rows[5].note.as_deref(), Some("Disordered"));
    assert_eq!(
        rows[5].qualifiers["evidence"],
        "ECO:0000256|SAM:MobiDB-lite"
    );

    // The positions index the precursor, not the mature chain starting at residue 25.
    for (row, (index, kind, first, last)) in rows.iter().zip([
        (
            3,
            "TOPO_DOM",
            (25usize, 'L', 55_019_350u64),
            (645, 'S', 55_172_996u64),
        ),
        (
            4,
            "TRANSMEM",
            (646, 'I', 55_172_999),
            (668, 'M', 55_173_065),
        ),
        (
            5,
            "TOPO_DOM",
            (669, 'R', 55_173_068),
            (1210, 'A', 55_205_612),
        ),
        (8, "DOMAIN", (712, 'F', 55_173_993), (979, 'L', 55_200_402)),
        (9, "REGION", (688, 'L', 55_173_921), (704, 'L', 55_173_969)),
        (
            10,
            "REGION",
            (1097, 'V', 55_205_273),
            (1137, 'E', 55_205_393),
        ),
    ]) {
        assert_eq!(row.feature_index_1based, index);
        assert_eq!(row.kind, kind);
        assert_eq!(row.raw_location, format!("{}..{}", first.0, last.0));
        for (residue, letter, start) in [first, last] {
            let codon = &codons[residue - 1];
            assert_eq!(codon.residue, letter);
            assert_eq!(
                codon.genomic_positions_1based,
                [start, start + 1, start + 2]
            );
        }
    }
}

#[test]
fn genomic_codon_profile_egfr_without_topology_only_shares_kinase_and_region_flanks() {
    let (mut engine, mut request) = saved_egfr();
    request.feature_profiles[0].feature_indices_1based = vec![1, 4, 8, 9, 10];
    let report = replay(&mut engine, request);
    let (profile, codons) = egfr_track(&report);
    check_egfr_windows(profile, codons, false);
}

#[test]
fn genomic_codon_profile_egfr_junction_shift_changes_positions_not_peptide() {
    let (mut engine, mut request) = saved_egfr();
    let original = replay(&mut engine, request.clone());
    let (_, native) = egfr_track(&original);
    // Synthetic perturbation of the inline model only. The two boundary bases
    // are identical, so neither the DNA hash nor a peptide match guards this join.
    let Reference::Inline { transcripts, .. } = &mut request.loci[0].reference else {
        panic!("Expected an inline EGFR reference");
    };
    let exons = &mut transcripts[0].exons;
    assert_eq!(exons[0].end_1based, 55_019_365);
    assert_eq!(exons[1].start_1based, 55_142_286);
    exons[0].end_1based -= 1;
    exons[1].start_1based -= 1;
    let shifted = replay(&mut engine, request);
    let (_, altered) = egfr_track(&shifted);
    assert!(
        native
            .iter()
            .map(|c| (&c.triplet, c.residue))
            .eq(altered.iter().map(|c| (&c.triplet, c.residue)))
    );
    assert_eq!(
        native[29].genomic_positions_1based,
        [55_019_365, 55_142_286, 55_142_287]
    );
    assert_eq!(
        altered[29].genomic_positions_1based,
        [55_142_285, 55_142_286, 55_142_287]
    );
    let shifted_digest = positions_digest(altered);
    assert_ne!(positions_digest(native), shifted_digest);
    // Independent shifted-junction projection in docs/protein_domain_codon_profiles_plan.md.
    assert_eq!(
        shifted_digest,
        "80701cd8b7e8c3a8e586e8d022d7aa91a8f7bb211b42a5945e39ca62fcb3cd96"
    );
}
