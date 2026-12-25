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

fn saved_panel() -> (GentleEngine, Request) {
    let data = Path::new(DATA);
    let mut engine = GentleEngine::from_state(ProjectState::default());
    for accession in ["P04637", "O15350", "Q01094", "Q9HBE1"] {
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
    let request = std::fs::read(data.join("request.json")).unwrap();
    (
        GentleEngine::from_state(saved),
        serde_json::from_slice(&request).unwrap(),
    )
}

fn check_windows(profile: &FeatureProfile, expected: &Expected, length: usize) {
    let mut visits = vec![0usize; length + 1];
    assert_eq!(profile.features.len(), expected.features.len());
    assert_eq!(profile.selection.flank_residues, 5);
    for (feature, (index, key, location)) in profile.features.iter().zip(&expected.features) {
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
    for feature in &profile.features {
        for point in feature.windows.iter().flat_map(|w| &w.points) {
            assert_eq!(point.shared, visits[point.residue_1based] > 1);
        }
    }
}

#[test]
fn genomic_codon_profile_reference_saved_human_windows_match_cds_blocks() {
    let (mut engine, request) = saved_panel();
    let expected: BTreeMap<String, Expected> =
        serde_json::from_slice(&std::fs::read(Path::new(DATA).join("expected.json")).unwrap())
            .unwrap();
    let before = serde_json::to_value(engine.state()).unwrap();
    let op = Operation::BuildGenomicCodonProfile {
        request: Box::new(request),
    };
    let run = execute_shell_command(
        &mut engine,
        &ShellCommand::Op {
            payload: serde_json::to_string(&op).unwrap(),
        },
    )
    .unwrap();
    assert!(!run.state_changed);
    assert_eq!(serde_json::to_value(engine.state()).unwrap(), before);
    let report: Report =
        serde_json::from_value(run.output["result"]["genomic_codon_profile"].clone()).unwrap();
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
        assert_eq!(orf.codons.len(), length + 1);
        assert_eq!(orf.codons[length].kind, CodonKind::Stop);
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
        // The independent digest covers every genomic base in translation order,
        // including split triplets and the separately annotated terminal stop.
        let positions = orf
            .codons
            .iter()
            .flat_map(|c| c.genomic_positions_1based)
            .map(|p| p.to_string())
            .collect::<Vec<_>>()
            .join(",");
        assert_eq!(sha256_hex_str(&positions), case.positions_sha256, "{gene}");
        let peptide: String = orf.codons[..length].iter().map(|c| c.residue).collect();
        assert_eq!(sha256_hex_str(&peptide), case.peptide_sha256, "{gene}");
        check_windows(profile, case, length);
    }
}

#[test]
fn genomic_codon_profile_reference_missing_ambiguous_and_conflicting_evidence() {
    let (mut engine, mut request) = saved_panel();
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
    assert_eq!(report.feature_profiles.len(), 4);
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
