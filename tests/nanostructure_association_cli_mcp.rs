//! Real processes, independent project files, existing synthetic two-helix fixture.
use gentle::{
    dna_sequence::DNAsequence,
    engine::{Engine, GentleEngine, Operation, ProjectState},
};
use serde_json::{Value, json};
use std::{
    io::Write,
    process::{Command, Stdio},
};

fn invoke(mcp: bool, file: &str, op: &Value) -> Value {
    let output = if mcp {
        let body=json!({"jsonrpc":"2.0","id":1,"method":"tools/call","params":{"name":"op","arguments":{"confirm":true,"operation":op}}}).to_string();
        let mut child = Command::new(env!("CARGO_BIN_EXE_gentle_mcp"))
            .args(["--state", file])
            .stdin(Stdio::piped())
            .stdout(Stdio::piped())
            .stderr(Stdio::piped())
            .spawn()
            .unwrap();
        write!(
            child.stdin.take().unwrap(),
            "Content-Length: {}\r\n\r\n{}",
            body.len(),
            body
        )
        .unwrap();
        child.wait_with_output().unwrap()
    } else {
        Command::new(env!("CARGO_BIN_EXE_gentle_cli"))
            .args(["--state", file, "op", &op.to_string()])
            .output()
            .unwrap()
    };
    assert!(output.status.success(), "{:?}", output);
    let text = String::from_utf8(output.stdout).unwrap();
    if mcp {
        let reply: Value = serde_json::from_str(text.split_once("\r\n\r\n").unwrap().1).unwrap();
        assert!(
            reply.get("error").is_none() && reply["result"]["isError"] != true,
            "{reply}"
        );
        reply
            .pointer("/result/structuredContent/result")
            .expect("MCP op response must contain a structured operation result")
            .clone()
    } else {
        serde_json::from_str(&text).expect("CLI op response must be JSON")
    }
}

#[test]
fn nanostructure_association_cli_mcp_matches_engine_after_reopen() {
    let tmp = tempfile::tempdir().unwrap();
    let mut state = ProjectState::default();
    state.sequences.insert(
        "selected-scaffold".into(),
        DNAsequence::from_sequence(
            "ACGTTGCAAGTCACGTTGCAAGTCACGTTGCAAGTCACGTTGCAAGTCACGTTGCAAGTCACGT",
        )
        .unwrap(),
    );
    let mut engine = GentleEngine::from_state(state.clone());
    let request = json!({"path":concat!(env!("CARGO_MANIFEST_DIR"),"/test_files/fixtures/nanostructures/two_helix/two-helix.sc"),"format":"auto","scaffold_binding":{"project_sequence_id":"selected-scaffold","orientation":"forward"}});
    let preview = json!({"InspectNanostructureDesign":{"request":request}});
    let hash = engine
        .apply(serde_json::from_value(preview.clone()).unwrap())
        .unwrap()
        .nanostructure_design
        .unwrap()
        .scaffold_binding_preview
        .unwrap()
        .report_sha256;
    eprintln!("forward reviewed preview: {hash}");
    let approve = json!({"PersistNanostructureScaffoldAssociation":{"request":{"association_id":"review","inspection":request,"approved_preview_sha256":hash}}});
    engine
        .apply(serde_json::from_value(approve.clone()).unwrap())
        .unwrap();
    let inspect = || Operation::InspectNanostructureScaffoldAssociations {
        request: Box::default(),
    };
    let continuous = engine
        .apply(inspect())
        .unwrap()
        .nanostructure_scaffold_associations
        .unwrap()
        .associations;
    // CLI and MCP start a fresh engine for each invocation. Compare like
    // lifecycles without stripping provenance or normalising the digest.
    let mut restarted = GentleEngine::from_state(state.clone());
    restarted
        .apply(serde_json::from_value(approve.clone()).unwrap())
        .unwrap();
    let expected = restarted
        .apply(inspect())
        .unwrap()
        .nanostructure_scaffold_associations
        .unwrap()
        .associations;
    assert_eq!(expected.len(), 1);
    assert_eq!(continuous.len(), 1);
    assert_eq!(continuous[0].design_report, expected[0].design_report);
    assert_eq!(
        continuous[0].approved_preview_sha256,
        expected[0].approved_preview_sha256
    );
    assert_ne!(
        continuous[0].persisted_by_op_id,
        expected[0].persisted_by_op_id
    );
    assert_ne!(
        continuous[0].association_sha256,
        expected[0].association_sha256
    );
    for mcp in [false, true] {
        let file = tmp.path().join(if mcp { "mcp.json" } else { "cli.json" });
        let path = file.to_str().unwrap();
        state.save_to_path(path).unwrap();
        let result = invoke(mcp, path, &preview);
        assert_eq!(
            result["nanostructure_design"]["scaffold_binding_preview"]["report_sha256"].as_str(),
            Some(hash.as_str()),
            "{} preview digest must match the engine",
            if mcp { "MCP" } else { "CLI" }
        );
        invoke(mcp, path, &approve);
        let mut reopened = GentleEngine::from_state(ProjectState::load_from_path(path).unwrap());
        assert_eq!(
            reopened
                .apply(inspect())
                .unwrap()
                .nanostructure_scaffold_associations
                .unwrap()
                .associations,
            expected
        );
    }
}
