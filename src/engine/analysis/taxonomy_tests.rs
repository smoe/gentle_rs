//! Hand-crafted NCBI-shaped JSON and invented codon counts, recreated inline.
//! Arbitrary TaxIds/name/code combinations test contracts, not actual taxonomy,
//! measured host usage or expression. All files are private temporary inputs.

use super::*;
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
    }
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
