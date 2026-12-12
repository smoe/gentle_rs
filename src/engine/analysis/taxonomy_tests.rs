//! Hand-crafted NCBI-shaped JSON and invented codon counts, recreated inline.
//! Arbitrary TaxIds/name/code combinations test contracts, not actual taxonomy,
//! measured host usage or expression. All files are private temporary inputs.

use super::*;
use gentle_protocol::sequence_design::{DesignInterval, DnaDesignTarget};
use serde_json::json;

const HOST: u32 = 4_000_000_001;
const OTHER: u32 = 4_000_000_002;

fn raw(id: u32, name: &str) -> serde_json::Value {
    json!({"taxonomy": {
        "tax_id":id,"rank":"SPECIES","current_scientific_name":{"name":name},
        "curator_common_name":"shared synthetic host", "secondary_tax_ids":[4_000_000_003u32],
        "parents":[1,99],"classification":{"species":{"id":id,"name":name}},
        "genetic_code":{"primary":{"id":1,"name":"Standard"},
            "mitochondrial":{"id":2,"name":"Vertebrate Mitochondrial"}}
    }})
}

fn snapshot(root: &std::path::Path, value: &serde_json::Value, query: &str) -> TaxonomyQuery {
    let path = root.join("synthetic taxonomy's snapshot.json");
    let bytes = serde_json::to_vec_pretty(value).unwrap();
    std::fs::write(&path, &bytes).unwrap();
    TaxonomyQuery {
        schema: QUERY_SCHEMA.into(),
        query: query.into(),
        snapshot: TaxonomySnapshot {
            path: path.to_string_lossy().into(),
            snapshot_label: "hand-crafted test v1".into(),
            expected_sha256: Some(hash(&bytes)),
        },
    }
}

fn preparation(host: TaxonomyQuery) -> CodonOptimizationPreparationRequest {
    CodonOptimizationPreparationRequest {
        schema: PREPARE_SCHEMA.into(),
        host,
        compartment: GeneticCodeCompartment::Primary,
        usage_profile: None,
    }
}

fn engine() -> GentleEngine {
    GentleEngine::from_state(ProjectState::default())
}

fn usage(
    root: &std::path::Path,
    code: u32,
    compartment: GeneticCodeCompartment,
) -> CodonUsageInput {
    let mut counts = BTreeMap::new();
    for a in b"ACGT" {
        for b in b"ACGT" {
            for c in b"ACGT" {
                counts.insert(String::from_utf8(vec![*a, *b, *c]).unwrap(), 1);
            }
        }
    }
    let profile = CodonUsageProfile {
        schema: USAGE_SCHEMA.into(),
        tax_id: HOST,
        compartment,
        genetic_code_id: code,
        source: "Invented uniform counts".into(),
        version: "test v1".into(),
        derivation: "64 hand-crafted unit counts, not measured host usage".into(),
        counts,
    };
    let bytes = serde_json::to_vec(&profile).unwrap();
    let path = root.join("synthetic codon counts.json");
    std::fs::write(&path, &bytes).unwrap();
    CodonUsageInput {
        path: path.to_string_lossy().into(),
        expected_sha256: hash(&bytes),
        format: CodonUsageInputFormat::ProfileJson,
    }
}

// Invented flanked CDS: initial ATG, two Lys codons, internal Met, then stop.
const ASSESSMENT_DNA: &str = "AAGATGAAAAAAATGTAAAAG";

fn codon_usage_request(root: &std::path::Path, code: u32) -> CodonUsageAssessmentRequest {
    let mut taxon = raw(HOST, "synthetic assessment host");
    taxon["taxonomy"]["genetic_code"]["primary"]["id"] = json!(code);
    let mut preparation = preparation(snapshot(root, &taxon, &HOST.to_string()));
    preparation.usage_profile = Some(usage(root, code, GeneticCodeCompartment::Primary));
    CodonUsageAssessmentRequest {
        schema: ASSESS_USAGE_REQUEST_SCHEMA.into(),
        purpose: "synthetic_coding_insert".into(),
        target: DnaDesignTarget::InlineSequence {
            sequence: ASSESSMENT_DNA.into(),
        },
        cds: DesignInterval {
            start_0based: 3,
            end_0based_exclusive: 18,
        },
        protein_sequence: "MKKM".into(),
        preparation,
    }
}

fn codon_usage_edit_profile(
    request: &mut CodonUsageAssessmentRequest,
    edit: impl FnOnce(&mut serde_json::Value),
) {
    let input = request.preparation.usage_profile.as_mut().unwrap();
    let mut profile = serde_json::from_slice(&std::fs::read(&input.path).unwrap()).unwrap();
    edit(&mut profile);
    let bytes = serde_json::to_vec(&profile).unwrap();
    std::fs::write(&input.path, &bytes).unwrap();
    input.expected_sha256 = hash(&bytes);
}

// Hand-crafted HTML in the observed two-block layout, with invented counts.
fn genscript_table_html() -> String {
    use std::fmt::Write as _;

    let header = "<th>Triplet</th><th>Amino acid</th><th>Fraction</th><th>Frequency/<br>Thousand</th><th>Number</th>";
    let mut html = format!(
        "<p>synthetic assessment host: (Genetic code: Standard)</p>\n\
         <div><table><tr>{header}{header}</tr>\n"
    );
    let mut entries = Vec::new();
    for a in b"ACGT" {
        for b in b"ACGT" {
            for c in b"ACGT" {
                let bytes = [*a, *b, *c];
                let codon = String::from_utf8(bytes.to_vec()).unwrap();
                let residue = match crate::AMINO_ACIDS.codon2aa(bytes, Some(1)) {
                    crate::amino_acids::STOP_CODON => '*',
                    residue => residue,
                };
                let count = match codon.as_str() {
                    "AAA" => 0,
                    "AAG" => 9_007_199_254_740_993u64,
                    _ => 1,
                };
                entries.push((codon, residue, count));
            }
        }
    }
    for row in entries.chunks_exact(8) {
        html.push_str("<tr>");
        for group in row.chunks_exact(4) {
            let triplets = group.iter().map(|(codon, _, _)| codon.as_str()).collect::<Vec<_>>().join("<br>");
            let residues = group.iter().map(|(_, residue, _)| residue.to_string()).collect::<Vec<_>>().join("<br>");
            let counts = group.iter().map(|(_, _, count)| count.to_string()).collect::<Vec<_>>().join("<br>");
            write!(html, "<td>{triplets}</td><td>{residues}</td><td>0.00<br>0.00<br>0.00<br>0.00</td><td>0<br>0<br>0<br>0</td><td>{counts}</td>").unwrap();
        }
        html.push_str("</tr>\n");
    }
    html.push_str("</table></div>");
    html
}

fn genscript_input(root: &std::path::Path, html: &str) -> CodonUsageInput {
    let path = root.join("GenScript's saved page.html");
    std::fs::write(&path, html).unwrap();
    CodonUsageInput {
        path: path.to_string_lossy().into_owned(),
        expected_sha256: hash(html.as_bytes()),
        format: CodonUsageInputFormat::GenScriptHtml {
            snapshot_label: "synthetic browser capture".into(),
        },
    }
}

#[test]
fn codon_usage_genscript_snapshot_uses_exact_number_columns_through_op() {
    use crate::engine_shell::{ShellCommand, execute_shell_command};

    let root = tempfile::tempdir().unwrap();
    let mut request = codon_usage_request(root.path(), 1);
    let mut engine = engine();
    let state_before = serde_json::to_value(engine.state()).unwrap();
    let html = genscript_table_html();
    for snapshot in [html.clone(), html.replace('\n', "\r\n")] {
        let input = genscript_input(root.path(), &snapshot);
        request.preparation.usage_profile = Some(input.clone());
        let payload = json!({"AssessCodonUsage":{"request":request}}).to_string();
        let result = execute_shell_command(&mut engine, &ShellCommand::Op { payload }).unwrap();
        assert!(!result.state_changed);
        let report = &result.output["result"]["codon_usage_assessment"];
        assert_eq!(report["status"], "assessed");
        assert_eq!(report["profile"]["sha256"], input.expected_sha256);
        assert_eq!(report["profile"]["source"], "https://www.genscript.com/tools/codon-frequency-table");
        assert_eq!(report["profile"]["total_reference_codons"], "9007199254741055");
        assert_eq!(report["rows"][0]["codon"], "AAA");
        assert_eq!(report["rows"][0]["reference_count"], "0");
        assert_eq!(report["rows"][0]["reference_family_total"], "9007199254740993");
    }
    assert_eq!(serde_json::to_value(engine.state()).unwrap(), state_before);
}

#[test]
fn codon_usage_genscript_snapshot_refuses_wrong_or_incomplete_evidence() {
    let root = tempfile::tempdir().unwrap();
    let html = genscript_table_html();
    let incomplete = format!("{}</table></div>", &html[..html.rfind("<tr>").unwrap()]);
    let mut request = codon_usage_request(root.path(), 1);
    let engine = engine();
    for (input, message) in [
        (html.replace("synthetic assessment host:", "different host:"), "does not match"),
        (html.replace("Genetic code: Standard", "Genetic code: ambiguous"), "code 1 match"),
        (html.replacen('*', "|", 1), "triplet or residue"),
        (html.replacen("AAA<br>", "AAG<br>", 1), "duplicate triplets"),
        (html.replacen("9007199254740993", "0.12", 1), "unsigned integer counts"),
        (incomplete, "64 distinct"),
        (format!("{html}{html}"), "more than one"),
    ] {
        request.preparation.usage_profile = Some(genscript_input(root.path(), &input));
        let error = engine.assess_codon_usage(request.clone()).unwrap_err().to_string();
        assert!(error.contains(message), "{error}");
    }
    let input = genscript_input(root.path(), &html);
    request.preparation.usage_profile = Some(input.clone());
    std::fs::write(&input.path, html.replace('\n', "\r\n")).unwrap();
    assert!(engine.assess_codon_usage(request).unwrap_err().to_string().contains("SHA-256 mismatch"));

    let mut code_11 = codon_usage_request(root.path(), 11);
    code_11.preparation.usage_profile = Some(genscript_input(root.path(), &html));
    assert!(engine.assess_codon_usage(code_11).unwrap_err().to_string().contains("code 1 match"));
}

#[test]
fn codon_usage_counts_exact_ratios_and_keeps_code_identity() {
    const LARGE: u64 = 9_007_199_254_740_993;
    let mut first_mapping = None;
    for code in [1, 11] {
        let root = tempfile::tempdir().unwrap();
        let mut request = codon_usage_request(root.path(), code);
        codon_usage_edit_profile(&mut request, |profile| {
            profile["counts"]["AAA"] = json!(0);
            profile["counts"]["AAG"] = json!(LARGE);
            profile["derivation"] = json!("  Hand-crafted uneven counts; not measured usage.  ");
        });
        let mut engine = engine();
        let before = serde_json::to_value(engine.state()).unwrap();
        let history = engine.history_summary();
        let expected = engine.assess_codon_usage(request.clone()).unwrap();
        let operation = Operation::AssessCodonUsage {
            request: Box::new(request.clone()),
        };
        assert!(LifecycleRequest::Operation(&operation).preserves_project_content());
        assert!(GentleEngine::operation_checkpoint_kind(&operation).is_none());
        let result = serde_json::to_value(engine.apply(operation).unwrap()).unwrap();
        let report = &result["codon_usage_assessment"];
        assert_eq!(*report, serde_json::to_value(&expected).unwrap());
        assert_eq!(report["status"], "assessed");
        assert_eq!(report["tax_id"], HOST);
        assert_eq!(report["genetic_code"]["id"], code);
        assert_eq!(report["sequence_sha256"], hash(ASSESSMENT_DNA.as_bytes()));
        assert_eq!(
            report["taxonomy_source"]["sha256"],
            request.preparation.host.snapshot.expected_sha256.unwrap()
        );
        assert_eq!(
            report["profile"]["sha256"],
            request.preparation.usage_profile.unwrap().expected_sha256
        );
        assert_eq!(
            report["profile"]["derivation"],
            "  Hand-crafted uneven counts; not measured usage.  "
        );
        assert_eq!(
            report["profile"]["total_reference_codons"],
            (LARGE + 62).to_string()
        );
        assert_eq!(report["start_codon"], "ATG");
        assert_eq!(report["stop_codon"], "TAA");
        assert_eq!(
            report["rows"],
            json!([
                {"codon":"AAA", "residue":"K", "cds_occurrences":2, "reference_count":"0",
                 "reference_synonym_max_count":LARGE.to_string(), "reference_family_total":LARGE.to_string()},
                {"codon":"ATG", "residue":"M", "cds_occurrences":1, "reference_count":"1",
                 "reference_synonym_max_count":"1", "reference_family_total":"1"}
            ])
        );
        if code == 1 {
            first_mapping = expected.elongation_mapping_sha256;
        } else {
            assert_eq!(first_mapping, expected.elongation_mapping_sha256);
        }
        for field in [
            "score",
            "weights",
            "cai",
            "output_sequence",
            "approval_digest",
        ] {
            assert!(report.get(field).is_none(), "{field}");
        }
        assert!(result.get("codon_optimization_preparation").is_none());
        assert_eq!(serde_json::to_value(engine.state()).unwrap(), before);
        assert_eq!(engine.history_summary().undo_count, history.undo_count);
        assert_eq!(engine.history_summary().redo_count, history.redo_count);
    }
}

#[test]
fn codon_usage_withholds_missing_evidence_and_unobserved_families() {
    let root = tempfile::tempdir().unwrap();
    let mut request = codon_usage_request(root.path(), 1);
    let engine = engine();
    let usage = request.preparation.usage_profile.take().unwrap();
    let absent = engine.assess_codon_usage(request.clone()).unwrap();
    assert_eq!(
        absent.status,
        CodonUsageAssessmentStatus::ReferenceUnavailable
    );
    assert_eq!(absent.reason.as_deref(), Some("needs_usage_profile"));
    assert!(absent.rows.is_empty() && absent.profile.is_none());
    request.preparation.usage_profile = Some(usage);
    // Phe is absent from the target but still required by preparation's profile policy.
    codon_usage_edit_profile(&mut request, |profile| {
        profile["counts"]["TTC"] = json!(0);
        profile["counts"]["TTT"] = json!(0);
    });
    let incomplete = engine.assess_codon_usage(request.clone()).unwrap();
    assert_eq!(
        incomplete.status,
        CodonUsageAssessmentStatus::ReferenceUnavailable
    );
    assert_eq!(
        incomplete.reason.as_deref(),
        Some("usage_profile_incomplete")
    );
    assert!(incomplete.rows.is_empty());
    assert_eq!(incomplete.profile.unwrap().unobserved_residues, ["F"]);
    for bad_binding in ["tax_id", "genetic_code_id", "compartment"] {
        let mut bad = codon_usage_request(root.path(), 1);
        codon_usage_edit_profile(&mut bad, |profile| {
            profile[bad_binding] = match bad_binding {
                "tax_id" => json!(OTHER),
                "genetic_code_id" => json!(11),
                _ => json!("mitochondrial"),
            };
        });
        assert!(
            engine
                .assess_codon_usage(bad)
                .unwrap_err()
                .to_string()
                .contains("does not match")
        );
    }
    let mut request = codon_usage_request(root.path(), 1);
    let valid_hash = request.preparation.host.snapshot.expected_sha256.take();
    assert!(
        engine
            .assess_codon_usage(request.clone())
            .unwrap_err()
            .to_string()
            .contains("expected SHA-256")
    );
    request.preparation.host.snapshot.expected_sha256 = Some(hash(b"other taxonomy"));
    assert!(
        engine
            .assess_codon_usage(request.clone())
            .unwrap_err()
            .to_string()
            .contains("SHA-256 mismatch")
    );
    request.preparation.host.snapshot.expected_sha256 = valid_hash;
    request
        .preparation
        .usage_profile
        .as_mut()
        .unwrap()
        .expected_sha256 = hash(b"other profile");
    assert!(
        engine
            .assess_codon_usage(request)
            .unwrap_err()
            .to_string()
            .contains("SHA-256 mismatch")
    );
}

#[test]
fn codon_usage_distinguishes_unresolved_evidence_from_compartment_scope() {
    let root = tempfile::tempdir().unwrap();
    let engine = engine();
    let mut unresolved = codon_usage_request(root.path(), 1);
    unresolved.preparation.host.query = OTHER.to_string();
    let unavailable = engine.assess_codon_usage(unresolved.clone()).unwrap();
    assert_eq!(
        unavailable.status,
        CodonUsageAssessmentStatus::ReferenceUnavailable
    );
    assert_eq!(unavailable.reason.as_deref(), Some("needs_host_resolution"));
    assert_eq!(unavailable.taxonomy_status, TaxonomyMatchStatus::NotFound);
    assert!(unavailable.genetic_code.is_none() && unavailable.rows.is_empty());

    unresolved.preparation.compartment = GeneticCodeCompartment::Mitochondrial;
    let outside = engine.assess_codon_usage(unresolved).unwrap();
    assert_eq!(outside.status, CodonUsageAssessmentStatus::UnsupportedScope);
    assert_eq!(
        outside.reason.as_deref(),
        Some("assessment_requires_primary_compartment")
    );
    assert_eq!(outside.taxonomy_status, TaxonomyMatchStatus::NotFound);
    assert!(outside.genetic_code.is_none() && outside.rows.is_empty());

    let mut no_code = codon_usage_request(root.path(), 1);
    let mut taxon = raw(HOST, "synthetic assessment host");
    taxon["taxonomy"]
        .as_object_mut()
        .unwrap()
        .remove("genetic_code");
    no_code.preparation.host = snapshot(root.path(), &taxon, &HOST.to_string());
    let unavailable = engine.assess_codon_usage(no_code).unwrap();
    assert_eq!(
        unavailable.status,
        CodonUsageAssessmentStatus::ReferenceUnavailable
    );
    assert_eq!(
        unavailable.reason.as_deref(),
        Some("genetic_code_unavailable")
    );
    assert_eq!(unavailable.taxonomy_status, TaxonomyMatchStatus::Resolved);
    assert!(unavailable.genetic_code.is_none() && unavailable.rows.is_empty());
}

#[test]
fn codon_usage_requires_primary_compartment_even_with_supported_code() {
    let root = tempfile::tempdir().unwrap();
    let compartment = GeneticCodeCompartment::Mitochondrial;
    let mut request = codon_usage_request(root.path(), 11);
    let mut taxon = raw(HOST, "synthetic assessment host");
    // Invented assignment: the code alone must not admit this compartment.
    taxon["taxonomy"]["genetic_code"]["mitochondrial"] = json!({"id": 11, "name": "Synthetic"});
    request.preparation.host = snapshot(root.path(), &taxon, &HOST.to_string());
    request.preparation.compartment = compartment;
    request.preparation.usage_profile = Some(usage(root.path(), 11, compartment));

    let outside = engine().assess_codon_usage(request).unwrap();
    assert_eq!(outside.status, CodonUsageAssessmentStatus::UnsupportedScope);
    assert_eq!(
        outside.reason.as_deref(),
        Some("assessment_requires_primary_compartment")
    );
    assert_eq!(outside.taxonomy_status, TaxonomyMatchStatus::Resolved);
    assert_eq!(outside.genetic_code.unwrap().id, 11);
    assert!(outside.rows.is_empty() && outside.profile.is_some());
}

#[test]
fn codon_usage_scope_and_explicit_cds_are_enforced() {
    let root = tempfile::tempdir().unwrap();
    let engine = engine();
    let mut mitochondria = codon_usage_request(root.path(), 1);
    mitochondria.preparation.compartment = GeneticCodeCompartment::Mitochondrial;
    mitochondria.preparation.usage_profile =
        Some(usage(root.path(), 2, GeneticCodeCompartment::Mitochondrial));
    let outside = engine.assess_codon_usage(mitochondria).unwrap();
    assert_eq!(outside.status, CodonUsageAssessmentStatus::UnsupportedScope);
    assert_eq!(
        outside.reason.as_deref(),
        Some("assessment_requires_primary_compartment")
    );
    assert_eq!(outside.genetic_code.unwrap().id, 2);
    assert!(outside.rows.is_empty() && outside.profile.is_some());
    // Invented primary assignments keep the code gate independent of compartment.
    for code in [2, 9999] {
        let unsupported = engine
            .assess_codon_usage(codon_usage_request(root.path(), code))
            .unwrap();
        assert_eq!(
            unsupported.status,
            CodonUsageAssessmentStatus::UnsupportedScope
        );
        assert_eq!(
            unsupported.reason.as_deref(),
            Some("assessment_requires_code_1_or_11")
        );
        assert_eq!(unsupported.genetic_code.unwrap().id, code);
        assert!(unsupported.rows.is_empty());
    }

    for (dna, protein, message) in [
        ("GTGAAATAA", "MK", "literal ATG"),
        ("ATGNANTAA", "MK", "uppercase A/C/G/T"),
        ("ATGAAA", "M", "terminal stop"),
        ("ATGTAATAA", "MK", "internal stops"),
        ("ATGAAATAA", "MF", "translation"),
        ("ATGT", "M", "complete forward CDS"),
    ] {
        let mut request = codon_usage_request(root.path(), 11);
        request.target = DnaDesignTarget::InlineSequence {
            sequence: dna.into(),
        };
        request.cds = DesignInterval {
            start_0based: 0,
            end_0based_exclusive: dna.len(),
        };
        request.protein_sequence = protein.into();
        let error = engine.assess_codon_usage(request).unwrap_err().to_string();
        assert!(error.contains(message), "{error}");
    }
    let mut request = codon_usage_request(root.path(), 1);
    request.target = DnaDesignTarget::InlineSequence {
        sequence: "ATGTAA".into(),
    };
    request.cds = DesignInterval {
        start_0based: 0,
        end_0based_exclusive: 6,
    };
    request.protein_sequence = "M".into();
    let mut forbidden = serde_json::to_value(&request).unwrap();
    forbidden["cds"]["strand"] = json!("reverse");
    assert!(serde_json::from_value::<CodonUsageAssessmentRequest>(forbidden).is_err());
    let report = engine.assess_codon_usage(request).unwrap();
    assert_eq!(report.status, CodonUsageAssessmentStatus::NotApplicable);
    assert_eq!(report.reason.as_deref(), Some("no_internal_sense_codons"));
    assert!(report.rows.is_empty());
}

#[test]
fn codon_usage_loaded_shell_worker_reads_snapshot_without_committing() {
    use crate::command_execution::CommandExecutionService;
    use crate::engine_shell::{parse_shell_line, quote_shell_arg};
    use std::{
        sync::{Arc, RwLock},
        time::{Duration, Instant},
    };

    let root = tempfile::tempdir().unwrap();
    let mut request = codon_usage_request(root.path(), 1);
    request.target = DnaDesignTarget::LoadedSequence {
        seq_id: "synthetic".into(),
    };
    let mut state = ProjectState::default();
    let mut dna = DNAsequence::from_sequence(ASSESSMENT_DNA).unwrap();
    dna.set_circular(true);
    state.sequences.insert("synthetic".into(), dna.clone());
    assert!(
        GentleEngine::from_state(state.clone())
            .assess_codon_usage(request.clone())
            .is_err()
    );
    dna.set_circular(false);
    state.sequences.insert("synthetic".into(), dna);
    let live = Arc::new(RwLock::new(GentleEngine::from_state(state)));
    let before = serde_json::to_value(live.read().unwrap().state()).unwrap();
    let history = serde_json::to_value(live.read().unwrap().history_summary()).unwrap();
    let expected = live
        .read()
        .unwrap()
        .assess_codon_usage(request.clone())
        .unwrap();
    let path = root.path().join("assessment's request.json");
    std::fs::write(&path, serde_json::to_vec(&request).unwrap()).unwrap();
    let line = format!(
        "codon-optimization assess {}",
        quote_shell_arg(&format!("@{}", path.display()))
    );
    let command = parse_shell_line(&line).unwrap();
    assert!(!command.is_state_mutating());
    let service = CommandExecutionService::default();
    let id = service
        .submit_parsed(live.clone(), command, line, Default::default())
        .unwrap();
    let deadline = Instant::now() + Duration::from_secs(30);
    let run = loop {
        if let Some(result) = service.take_result(id) {
            break result.unwrap();
        }
        assert!(
            Instant::now() < deadline,
            "assessment worker did not finish"
        );
        std::thread::yield_now();
    };
    assert!(!run.state_changed);
    assert_eq!(
        run.output["result"]["codon_usage_assessment"]["source_seq_id"],
        "synthetic"
    );
    assert_eq!(
        run.output["result"]["codon_usage_assessment"],
        serde_json::to_value(expected).unwrap()
    );
    assert_eq!(
        service.status(id).unwrap().publication,
        "observation_control"
    );
    assert!(!service.status(id).unwrap().requires_project_commit);
    assert_eq!(
        serde_json::to_value(live.read().unwrap().state()).unwrap(),
        before
    );
    assert_eq!(
        serde_json::to_value(live.read().unwrap().history_summary()).unwrap(),
        history
    );
}

#[test]
fn taxonomy_resolves_exact_ids_names_and_explicit_secondary_ids_without_state_changes() {
    let root = tempfile::tempdir().unwrap();
    let engine = engine();
    let before = serde_json::to_value(engine.state()).unwrap();
    for query in [
        HOST.to_string(),
        "synthetic host A".into(),
        "SYNTHETIC HOST A".into(),
        "4000000003".into(),
    ] {
        let request = snapshot(
            root.path(),
            &json!({"reports":[raw(HOST,"synthetic host A")],"total_count":1}),
            &query,
        );
        let report = engine.resolve_ncbi_taxonomy(request.clone()).unwrap();
        assert_eq!(report.status, TaxonomyMatchStatus::Resolved);
        assert_eq!(report.candidates[0].tax_id, HOST);
        assert_eq!(report.candidates[0].parent_tax_ids, vec![1, 99]);
        assert_eq!(
            report.candidates[0].genetic_codes[&GeneticCodeCompartment::Mitochondrial].id,
            2
        );
        assert_eq!(
            report.source.sha256.as_str(),
            request.snapshot.expected_sha256.as_deref().unwrap()
        );
        assert_eq!(
            serde_json::to_value(engine.resolve_ncbi_taxonomy(request).unwrap()).unwrap(),
            serde_json::to_value(report).unwrap()
        );
    }
    assert_eq!(serde_json::to_value(engine.state()).unwrap(), before);
}

#[test]
fn taxonomy_preserves_ambiguity_absence_and_paginated_name_uncertainty() {
    let root = tempfile::tempdir().unwrap();
    let engine = engine();
    let source = json!({"reports":[raw(OTHER,"synthetic host B"),raw(HOST,"synthetic host A")],"total_count":2});
    let report = engine
        .resolve_ncbi_taxonomy(snapshot(root.path(), &source, "shared synthetic host"))
        .unwrap();
    assert_eq!(report.status, TaxonomyMatchStatus::Ambiguous);
    assert!(report.match_kind.is_none());
    assert_eq!(
        report
            .candidates
            .iter()
            .map(|r| r.tax_id)
            .collect::<Vec<_>>(),
        vec![HOST, OTHER]
    );
    assert_eq!(
        engine
            .resolve_ncbi_taxonomy(snapshot(root.path(), &source, "12345"))
            .unwrap()
            .status,
        TaxonomyMatchStatus::NotFound
    );
    let partial =
        json!({"reports":[raw(HOST,"synthetic host A")],"total_count":2,"next_page_token":"more"});
    assert_eq!(
        engine
            .resolve_ncbi_taxonomy(snapshot(root.path(), &partial, "synthetic host A"))
            .unwrap()
            .status,
        TaxonomyMatchStatus::IncompleteSource
    );
    assert_eq!(
        engine
            .resolve_ncbi_taxonomy(snapshot(root.path(), &partial, &HOST.to_string()))
            .unwrap()
            .status,
        TaxonomyMatchStatus::Resolved
    );
    assert_eq!(
        engine
            .resolve_ncbi_taxonomy(snapshot(root.path(), &partial, "12345"))
            .unwrap()
            .status,
        TaxonomyMatchStatus::IncompleteSource
    );
    assert_eq!(
        engine
            .resolve_ncbi_taxonomy(snapshot(root.path(), &partial, "4000000003"))
            .unwrap()
            .status,
        TaxonomyMatchStatus::IncompleteSource
    );
}

#[test]
fn taxonomy_rejects_duplicate_primary_ids_malformed_records_and_resource_overflow() {
    let root = tempfile::tempdir().unwrap();
    for source in [
        json!({"reports":[raw(HOST,"A"),raw(HOST,"B")]}),
        json!({"taxonomy":{"tax_id":0}}),
        json!({"error":"not a report"}),
        json!({"reports":[raw(HOST,"A")],"total_count":0}),
    ] {
        assert!(
            engine()
                .resolve_ncbi_taxonomy(snapshot(root.path(), &source, "1"))
                .is_err()
        );
    }
    let mut request = snapshot(root.path(), &raw(HOST, "A"), &HOST.to_string());
    request.query.clear();
    assert!(engine().resolve_ncbi_taxonomy(request).is_err());
    let mut request = snapshot(root.path(), &raw(HOST, "A"), &HOST.to_string());
    std::fs::write(&request.snapshot.path, vec![b' '; MAX_BYTES + 1]).unwrap();
    request.snapshot.expected_sha256 = None;
    assert!(
        engine()
            .resolve_ncbi_taxonomy(request)
            .unwrap_err()
            .to_string()
            .contains("8 MiB")
    );
}

#[test]
fn taxonomy_wire_requests_reject_unknown_fields_and_require_explicit_compartments() {
    let root = tempfile::tempdir().unwrap();
    let query = snapshot(root.path(), &raw(HOST, "A"), &HOST.to_string());
    let mut invalid = serde_json::to_value(&query).unwrap();
    invalid["allow_species_fallback"] = json!(true);
    assert!(serde_json::from_value::<TaxonomyQuery>(invalid).is_err());
    let request = preparation(query);
    let mut invalid = serde_json::to_value(&request).unwrap();
    invalid.as_object_mut().unwrap().remove("compartment");
    assert!(serde_json::from_value::<CodonOptimizationPreparationRequest>(invalid).is_err());
    let mut invalid = serde_json::to_value(request).unwrap();
    invalid["optimize_now"] = json!(true);
    assert!(serde_json::from_value::<CodonOptimizationPreparationRequest>(invalid).is_err());
}

#[test]
fn taxonomy_accepts_camelcase_and_jsonl_but_binds_raw_lf_crlf_bytes() {
    let root = tempfile::tempdir().unwrap();
    let camel = json!({"taxonomy":{"taxId":HOST,"rank":"SPECIES","currentScientificName":{"name":"A"},"geneticCode":{"primary":{"id":11,"name":"Bacterial"}}}});
    let request = snapshot(root.path(), &camel, &HOST.to_string());
    assert_eq!(
        engine().resolve_ncbi_taxonomy(request).unwrap().candidates[0].genetic_codes
            [&GeneticCodeCompartment::Primary]
            .id,
        11
    );
    let mut request = snapshot(root.path(), &raw(HOST, "A"), &HOST.to_string());
    for newline in ["\n", "\r\n"] {
        let bytes = format!(
            "{}{}{}{}",
            raw(HOST, "A"),
            newline,
            raw(OTHER, "B"),
            newline
        )
        .into_bytes();
        std::fs::write(&request.snapshot.path, &bytes).unwrap();
        request.snapshot.expected_sha256 = Some(hash(&bytes));
        let report = engine().resolve_ncbi_taxonomy(request.clone()).unwrap();
        assert_eq!(report.status, TaxonomyMatchStatus::Resolved);
        request.snapshot.expected_sha256 = Some(format!("sha256:{}", "0".repeat(64)));
        assert!(
            engine()
                .resolve_ncbi_taxonomy(request.clone())
                .unwrap_err()
                .to_string()
                .contains("SHA-256 mismatch")
        );
    }
}

#[test]
fn taxonomy_fetch_transport_is_injected_and_never_uses_network_in_tests() {
    let bytes = serde_json::to_vec(&json!({"reports":[raw(HOST,"A")],"total_count":1})).unwrap();
    let report = fetch_record(HOST, Some(123), |url| {
        assert_eq!(url, format!("{API}/{HOST}/dataset_report"));
        Ok(bytes.clone())
    })
    .unwrap();
    assert_eq!(report.source.retrieved_at_unix_ms, Some(123));
    assert_eq!(report.source.sha256, hash(&bytes));
    assert_eq!(report.status, TaxonomyMatchStatus::Resolved);
    assert!(
        fetch_record(0, None, |_| panic!(
            "invalid TaxId must not start transport"
        ))
        .is_err()
    );
    assert!(fetch_record(HOST, None, |_| Err(invalid("injected HTTP failure"))).is_err());
    assert!(fetch_record(HOST, None, |_| Ok(vec![b' '; MAX_BYTES + 1])).is_err());
}

#[test]
fn taxonomy_missing_optional_names_and_code_ids_remain_unavailable() {
    let root = tempfile::tempdir().unwrap();
    for codes in [
        json!(null),
        json!({"primary":{},"mitochondrial":null}),
        json!({"primary":{"id":0}}),
    ] {
        let mut source = raw(HOST, "A");
        source["taxonomy"]["curator_common_name"] = json!("");
        source["taxonomy"]["genetic_code"] = codes;
        let query = snapshot(root.path(), &source, &HOST.to_string());
        let report = engine().resolve_ncbi_taxonomy(query.clone()).unwrap();
        assert_eq!(report.status, TaxonomyMatchStatus::Resolved);
        assert!(report.candidates[0].common_name.is_none());
        assert!(report.candidates[0].genetic_codes.is_empty());
        let report = engine()
            .prepare_codon_optimization(preparation(query))
            .unwrap();
        assert_eq!(report.status, "genetic_code_unavailable");
        assert!(report.elongation_mapping.is_empty());
    }
}

#[test]
fn taxonomy_codon_preparation_requires_usage_and_never_reuses_preferred_codons() {
    let root = tempfile::tempdir().unwrap();
    let query = snapshot(root.path(), &raw(HOST, "A"), &HOST.to_string());
    let report = engine()
        .prepare_codon_optimization(preparation(query))
        .unwrap();
    assert_eq!(report.status, "needs_usage_profile");
    assert!(!report.optimization_performed && !report.optimizer_available);
    assert_eq!(report.elongation_mapping.len(), 64);
    assert!(report.usage.is_none());
    assert_eq!(
        report
            .elongation_mapping
            .iter()
            .find(|c| c.codon == "TGA")
            .unwrap()
            .residue,
        "*"
    );
}

#[test]
fn taxonomy_codon_preparation_is_compartment_specific_without_primary_fallback() {
    let root = tempfile::tempdir().unwrap();
    let query = snapshot(root.path(), &raw(HOST, "A"), &HOST.to_string());
    let mut request = preparation(query);
    request.compartment = GeneticCodeCompartment::Mitochondrial;
    let report = engine()
        .prepare_codon_optimization(request.clone())
        .unwrap();
    assert_eq!(report.genetic_code.unwrap().id, 2);
    assert_eq!(
        report
            .elongation_mapping
            .iter()
            .find(|c| c.codon == "TGA")
            .unwrap()
            .residue,
        "W"
    );
    request.compartment = GeneticCodeCompartment::Plastid;
    let report = engine().prepare_codon_optimization(request).unwrap();
    assert_eq!(report.status, "genetic_code_unavailable");
    assert!(report.genetic_code.is_none() && report.elongation_mapping.is_empty());
}

#[test]
fn taxonomy_codon_preparation_withholds_unknown_codes_and_ambiguous_hosts() {
    let root = tempfile::tempdir().unwrap();
    let mut source = raw(HOST, "A");
    source["taxonomy"]["genetic_code"]["primary"]["id"] = json!(9999);
    let report = engine()
        .prepare_codon_optimization(preparation(snapshot(
            root.path(),
            &source,
            &HOST.to_string(),
        )))
        .unwrap();
    assert_eq!(report.status, "genetic_code_unsupported");
    let source = json!({"reports":[raw(HOST,"A"),raw(OTHER,"B")]});
    let report = engine()
        .prepare_codon_optimization(preparation(snapshot(
            root.path(),
            &source,
            "shared synthetic host",
        )))
        .unwrap();
    assert_eq!(report.status, "needs_host_resolution");
    assert!(report.elongation_mapping.is_empty());
}

#[test]
fn taxonomy_codon_usage_validates_exact_identity_complete_counts_and_no_optimisation_claim() {
    let root = tempfile::tempdir().unwrap();
    let query = snapshot(root.path(), &raw(HOST, "A"), &HOST.to_string());
    let mut request = preparation(query);
    request.usage_profile = Some(usage(root.path(), 1, GeneticCodeCompartment::Primary));
    let engine = engine();
    let state = serde_json::to_value(engine.state()).unwrap();
    let report = engine.prepare_codon_optimization(request.clone()).unwrap();
    assert_eq!(report.status, "inputs_prepared");
    assert!(!report.optimizer_available && !report.optimization_performed);
    assert_eq!(report.usage.as_ref().unwrap().total_codons, 64);
    assert!(report.usage.unwrap().unobserved_residues.is_empty());
    assert_eq!(serde_json::to_value(engine.state()).unwrap(), state);
    for key in ["tax_id", "genetic_code_id", "compartment"] {
        let input = request.usage_profile.as_mut().unwrap();
        let mut profile: serde_json::Value =
            serde_json::from_slice(&std::fs::read(&input.path).unwrap()).unwrap();
        let original = profile[key].clone();
        profile[key] = if key == "compartment" {
            json!("mitochondrial")
        } else {
            json!(123)
        };
        let bytes = serde_json::to_vec(&profile).unwrap();
        std::fs::write(&input.path, &bytes).unwrap();
        input.expected_sha256 = hash(&bytes);
        assert!(
            engine
                .prepare_codon_optimization(request.clone())
                .unwrap_err()
                .to_string()
                .contains("does not match")
        );
        profile[key] = original;
        let bytes = serde_json::to_vec(&profile).unwrap();
        let input = request.usage_profile.as_mut().unwrap();
        std::fs::write(&input.path, &bytes).unwrap();
        input.expected_sha256 = hash(&bytes);
    }
}

#[test]
fn taxonomy_codon_usage_missing_zero_duplicate_and_overflow_counts_are_not_repaired() {
    let root = tempfile::tempdir().unwrap();
    let query = snapshot(root.path(), &raw(HOST, "A"), &HOST.to_string());
    let mut request = preparation(query);
    for mode in ["missing", "zero", "overflow", "negative", "duplicate"] {
        let mut input = usage(root.path(), 1, GeneticCodeCompartment::Primary);
        let mut profile: serde_json::Value =
            serde_json::from_slice(&std::fs::read(&input.path).unwrap()).unwrap();
        match mode {
            "missing" => {
                profile["counts"].as_object_mut().unwrap().remove("ATG");
            }
            "zero" => {
                profile["counts"]["ATG"] = json!(0);
            }
            "overflow" => {
                profile["counts"]["AAA"] = json!(u64::MAX);
            }
            "negative" => {
                profile["counts"]["ATG"] = json!(-1);
            }
            _ => {}
        }
        let mut bytes = serde_json::to_vec(&profile).unwrap();
        if mode == "duplicate" {
            bytes = String::from_utf8(bytes)
                .unwrap()
                .replace("\"ATG\":1", "\"ATG\":1,\"ATG\":2")
                .into_bytes();
        }
        std::fs::write(&input.path, &bytes).unwrap();
        input.expected_sha256 = hash(&bytes);
        request.usage_profile = Some(input);
        let outcome = engine().prepare_codon_optimization(request.clone());
        if mode == "zero" {
            let report = outcome.unwrap();
            assert_eq!(report.status, "usage_profile_incomplete");
            assert_eq!(report.usage.unwrap().unobserved_residues, vec!["M"]);
        } else {
            assert!(outcome.is_err(), "{mode}");
        }
    }
}

#[test]
fn taxonomy_operations_keep_project_history_and_public_omission_contracts() {
    let root = tempfile::tempdir().unwrap();
    let request = snapshot(root.path(), &raw(HOST, "A"), &HOST.to_string());
    let mut engine = engine();
    let before = serde_json::to_value(engine.state()).unwrap();
    let history = engine.history_summary();
    let op = Operation::ResolveNcbiTaxonomy {
        request: Box::new(request.clone()),
    };
    assert!(LifecycleRequest::Operation(&op).preserves_project_content());
    assert!(GentleEngine::operation_checkpoint_kind(&op).is_none());
    let result = serde_json::to_value(engine.apply(op).unwrap()).unwrap();
    assert_eq!(result["ncbi_taxonomy"]["schema"], REPORT_SCHEMA);
    assert!(result.get("codon_optimization_preparation").is_none());
    let result = serde_json::to_value(
        engine
            .apply(Operation::PrepareCodonOptimization {
                request: Box::new(preparation(request)),
            })
            .unwrap(),
    )
    .unwrap();
    assert_eq!(
        result["codon_optimization_preparation"]["schema"],
        PREPARATION_SCHEMA
    );
    assert!(result.get("ncbi_taxonomy").is_none());
    assert_eq!(serde_json::to_value(engine.state()).unwrap(), before);
    assert_eq!(engine.history_summary().undo_count, history.undo_count);
}
