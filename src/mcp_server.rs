//! Minimal MCP stdio server adapter.
//!
//! This module implements a small MCP surface on top of existing deterministic
//! engine/shell contracts, including both:
//! - tool execution (`tools/call`)
//! - capability discovery/negotiation (`tools/list`, `capabilities`, `help`)

use crate::{
    about,
    cli_support::load_state_or_default,
    engine::{
        DEFAULT_HOST_PROFILE_CATALOG_PATH, Engine, GentleEngine, LifecycleRequest, Operation,
        ProjectState, Workflow,
    },
    engine_shell::{
        ShellExecutionOptions, UiConfigurationSection, UiIntentAction, UiIntentTarget,
        execute_shell_command_with_options, parse_shell_tokens,
        runtime_status_payload_with_observed_activities,
    },
    gene_set_publication::generate_gene_isoform_assay_publication,
    genomes::{
        default_catalog_discovery_label, default_catalog_discovery_token,
        default_helper_semantics_vocabulary_discovery_label,
    },
    runtime_status::RuntimeStatusTrigger,
    shell_docs::{
        shell_help_json, shell_help_markdown, shell_help_text, shell_topic_help_json,
        shell_topic_help_markdown, shell_topic_help_text,
    },
};
use gentle_protocol::{CapabilitySource, EngineError, ErrorCode};
use serde::Deserialize;
use serde_json::{Map, Value, json};
use std::{
    io::{self, BufRead, BufReader, BufWriter, Write},
    path::Path,
};

const MCP_PROTOCOL_VERSION: &str = "2025-06-18";
const SERVER_NAME: &str = "gentle_mcp";
const SERVER_TITLE: &str = "GENtle MCP";
const MAX_MCP_CONTENT_LENGTH_BYTES: usize = 8 * 1024 * 1024;
const MAX_MCP_JSON_DEPTH: usize = 96;
const MCP_STDIO_STACK_SIZE: usize = 16 * 1024 * 1024;

mod primer_tools;
mod protein_expression;

pub const DEFAULT_MCP_STATE_PATH: &str = ".gentle_state.json";

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum DispatchOutcome {
    NoResponse,
    Response,
    Exit,
}

#[derive(Debug, Clone, Deserialize)]
#[serde(deny_unknown_fields)]
struct ToolCallParams {
    name: String,
    #[serde(default)]
    arguments: Value,
}

/// Serve stdio synchronously on an explicitly sized stack, including typed
/// request decoding and engine dispatch. `RUST_MIN_STACK` does not resize the
/// process main thread used by an installed MCP binary.
pub fn run_stdio_server(state_path: &str) -> Result<(), String> {
    let state_path = state_path.to_owned();
    let worker = std::thread::Builder::new()
        .name("gentle-mcp-stdio".to_string())
        .stack_size(MCP_STDIO_STACK_SIZE)
        .spawn(move || run_stdio_server_on_worker(&state_path))
        .map_err(|error| format!("Could not start MCP stdio worker: {error}"))?;
    match worker.join() {
        Ok(result) => result,
        Err(payload) => std::panic::resume_unwind(payload),
    }
}

fn run_stdio_server_on_worker(state_path: &str) -> Result<(), String> {
    let stdin = io::stdin();
    let stdout = io::stdout();
    let mut reader = BufReader::new(stdin.lock());
    let mut writer = BufWriter::new(stdout.lock());
    run_server_loop(state_path, &mut reader, &mut writer)
}

fn run_server_loop<R: BufRead, W: Write>(
    default_state_path: &str,
    reader: &mut R,
    writer: &mut W,
) -> Result<(), String> {
    loop {
        let Some(message) = read_framed_json(reader)? else {
            return Ok(());
        };
        match handle_message(default_state_path, &message, writer)? {
            DispatchOutcome::NoResponse => {}
            DispatchOutcome::Response => {}
            DispatchOutcome::Exit => return Ok(()),
        }
    }
}

fn load_state(path: &str) -> Result<ProjectState, String> {
    load_state_or_default(path)
}

fn read_framed_json<R: BufRead>(reader: &mut R) -> Result<Option<Value>, String> {
    let mut content_length: Option<usize> = None;

    loop {
        let mut line = String::new();
        let bytes_read = reader
            .read_line(&mut line)
            .map_err(|e| format!("Could not read MCP header line: {e}"))?;
        if bytes_read == 0 {
            return if content_length.is_some() {
                Err("Unexpected EOF while reading MCP headers".to_string())
            } else {
                Ok(None)
            };
        }
        let line_trimmed = line.trim_end_matches(['\r', '\n']);
        if line_trimmed.is_empty() {
            if content_length.is_some() {
                break;
            }
            continue;
        }
        if let Some(value) = line_trimmed.strip_prefix("Content-Length:") {
            if content_length.is_some() {
                return Err("Duplicate Content-Length header in MCP frame".to_string());
            }
            let len = value
                .trim()
                .parse::<usize>()
                .map_err(|e| format!("Invalid Content-Length header '{line_trimmed}': {e}"))?;
            if len > MAX_MCP_CONTENT_LENGTH_BYTES {
                return Err(format!(
                    "MCP Content-Length {} exceeds maximum allowed {} bytes",
                    len, MAX_MCP_CONTENT_LENGTH_BYTES
                ));
            }
            content_length = Some(len);
        }
    }

    let len = content_length.ok_or_else(|| "Missing Content-Length header".to_string())?;
    let mut body = vec![0u8; len];
    reader
        .read_exact(&mut body)
        .map_err(|e| format!("Could not read MCP JSON payload body: {e}"))?;
    let parsed = serde_json::from_slice::<Value>(&body)
        .map_err(|e| format!("Could not parse MCP JSON payload: {e}"))?;
    validate_json_depth(&parsed, MAX_MCP_JSON_DEPTH)?;
    Ok(Some(parsed))
}

fn validate_json_depth(value: &Value, max_depth: usize) -> Result<(), String> {
    let mut stack: Vec<(&Value, usize)> = vec![(value, 1)];
    while let Some((current, depth)) = stack.pop() {
        if depth > max_depth {
            return Err(format!(
                "MCP JSON payload exceeds maximum nesting depth {}",
                max_depth
            ));
        }
        match current {
            Value::Array(items) => {
                for item in items {
                    stack.push((item, depth + 1));
                }
            }
            Value::Object(map) => {
                for item in map.values() {
                    stack.push((item, depth + 1));
                }
            }
            _ => {}
        }
    }
    Ok(())
}

fn write_framed_json<W: Write>(writer: &mut W, payload: &Value) -> Result<(), String> {
    let body = serde_json::to_vec(payload)
        .map_err(|e| format!("Could not serialize MCP response JSON: {e}"))?;
    writer
        .write_all(format!("Content-Length: {}\r\n\r\n", body.len()).as_bytes())
        .map_err(|e| format!("Could not write MCP response header: {e}"))?;
    writer
        .write_all(&body)
        .map_err(|e| format!("Could not write MCP response body: {e}"))?;
    writer
        .flush()
        .map_err(|e| format!("Could not flush MCP response stream: {e}"))?;
    Ok(())
}

fn tool_list() -> Value {
    let mut ui_intent_target_enum: Vec<&str> = UiIntentTarget::all()
        .iter()
        .map(|target| target.as_str())
        .collect();
    ui_intent_target_enum.push("sequence-window");
    let ui_intent_action_enum = vec![
        UiIntentAction::Open.as_str(),
        UiIntentAction::Focus.as_str(),
        UiIntentAction::Close.as_str(),
    ];
    let ui_configuration_section_enum = UiConfigurationSection::all()
        .iter()
        .map(|section| section.as_str())
        .collect::<Vec<_>>();
    let mut tools = json!([
        {
            "name": "capabilities",
            "title": "Capabilities",
            "description": "Return shared GENtle engine capabilities.",
            "inputSchema": {
                "type": "object",
                "properties": {},
                "additionalProperties": false
            }
        },
        {
            "name": "state_summary",
            "title": "State Summary",
            "description": "Return a deterministic summary of the current project state.",
            "inputSchema": {
                "type": "object",
                "properties": {
                    "state_path": {
                        "type": "string",
                        "description": "Optional project state path. Defaults to server startup state path."
                    }
                },
                "additionalProperties": false
            }
        },
        {
            "name": "agent_systems",
            "title": "Agent Systems",
            "description": "Return configured GENtle agent systems via the shared `agents list` contract.",
            "inputSchema": {
                "type": "object",
                "properties": {
                    "catalog_path": {
                        "type": "string",
                        "description": "Optional agent-system catalog path."
                    }
                },
                "additionalProperties": false
            }
        },
        {
            "name": "agent_preflight",
            "title": "Agent Preflight",
            "description": "Return transport/runtime preflight details for one GENtle agent system.",
            "inputSchema": {
                "type": "object",
                "properties": {
                    "system_id": { "type": "string" },
                    "catalog_path": { "type": "string" },
                    "live": {
                        "type": "boolean",
                        "description": "When true, include a live non-generating model-list probe for native HTTP transports."
                    },
                    "base_url": { "type": "string" },
                    "model": { "type": "string" },
                    "timeout_secs": { "type": "integer", "minimum": 1 },
                    "connect_timeout_secs": { "type": "integer", "minimum": 1 },
                    "read_timeout_secs": { "type": "integer", "minimum": 1 },
                    "max_retries": { "type": "integer", "minimum": 0 },
                    "max_response_bytes": { "type": "integer", "minimum": 1 }
                },
                "required": ["system_id"],
                "additionalProperties": false
            }
        },
        {
            "name": "agent_models",
            "title": "Agent Models",
            "description": "Discover model ids for one GENtle OpenAI-compatible/native agent system.",
            "inputSchema": {
                "type": "object",
                "properties": {
                    "system_id": { "type": "string" },
                    "catalog_path": { "type": "string" },
                    "base_url": { "type": "string" }
                },
                "required": ["system_id"],
                "additionalProperties": false
            }
        },
        {
            "name": "agent_plan",
            "title": "Agent Plan",
            "description": "Compile free prose into a typed GENtle execution plan via the shared `agents plan` contract.",
            "inputSchema": {
                "type": "object",
                "properties": {
                    "state_path": { "type": "string" },
                    "system_id": { "type": "string" },
                    "prompt": { "type": "string" },
                    "catalog_path": { "type": "string" },
                    "base_url": { "type": "string" },
                    "model": { "type": "string" },
                    "timeout_secs": { "type": "integer", "minimum": 1 },
                    "connect_timeout_secs": { "type": "integer", "minimum": 1 },
                    "read_timeout_secs": { "type": "integer", "minimum": 1 },
                    "max_retries": { "type": "integer", "minimum": 0 },
                    "max_response_bytes": { "type": "integer", "minimum": 1 },
                    "include_state_summary": { "type": "boolean" },
                    "max_candidates": { "type": "integer", "minimum": 1 },
                    "allow_mutating_candidates": { "type": "boolean" }
                },
                "required": ["system_id", "prompt"],
                "additionalProperties": false
            }
        },
        {
            "name": "agent_execute_plan",
            "title": "Agent Execute Plan",
            "description": "Execute one stored planner candidate through the shared `agents execute-plan` contract.",
            "inputSchema": {
                "type": "object",
                "properties": {
                    "state_path": { "type": "string" },
                    "plan": {
                        "description": "Planner result payload as object or raw JSON string.",
                        "oneOf": [
                            { "type": "object" },
                            { "type": "string" }
                        ]
                    },
                    "plan_path": { "type": "string" },
                    "candidate_id": { "type": "string" },
                    "confirm": { "type": "boolean" }
                },
                "required": ["candidate_id"],
                "additionalProperties": false
            }
        },
        {
            "name": "op",
            "title": "Apply Operation",
            "description": "Apply one operation via shared engine contract and persist state (requires confirm=true).",
            "inputSchema": {
                "type": "object",
                "properties": {
                    "confirm": {
                        "type": "boolean",
                        "description": "Must be true for mutating MCP tool execution."
                    },
                    "state_path": {
                        "type": "string",
                        "description": "Optional project state path. Defaults to server startup state path."
                    },
                    "operation": {
                        "type": "object",
                        "description": "Operation payload in engine Operation enum JSON shape."
                    },
                    "op": {
                        "type": "object",
                        "description": "Alias for operation."
                    }
                },
                "required": ["confirm"],
                "additionalProperties": false
            }
        },
        {
            "name": "workflow",
            "title": "Apply Workflow",
            "description": "Apply a workflow via shared engine contract and persist state (requires confirm=true).",
            "inputSchema": {
                "type": "object",
                "properties": {
                    "confirm": {
                        "type": "boolean",
                        "description": "Must be true for mutating MCP tool execution."
                    },
                    "state_path": {
                        "type": "string",
                        "description": "Optional project state path. Defaults to server startup state path."
                    },
                    "workflow": {
                        "type": "object",
                        "description": "Workflow payload in engine Workflow JSON shape."
                    },
                    "wf": {
                        "type": "object",
                        "description": "Alias for workflow."
                    }
                },
                "required": ["confirm"],
                "additionalProperties": false
            }
        },
        {
            "name": "help",
            "title": "Help",
            "description": "Return shell command reference content from docs/glossary.json.",
            "inputSchema": {
                "type": "object",
                "properties": {
                    "format": {
                        "type": "string",
                        "enum": ["text", "json", "markdown"]
                    },
                    "interface": {
                        "type": "string",
                        "description": "Optional interface filter (all|cli-direct|cli-shell|gui-shell|gui-menu|js|lua|mcp)."
                    },
                    "topic": {
                        "description": "Optional help topic (string path or array of path tokens).",
                        "oneOf": [
                            { "type": "string" },
                            { "type": "array", "items": { "type": "string" } }
                        ]
                    }
                },
                "additionalProperties": false
            }
        },
        {
            "name": "reference_catalog_entries",
            "title": "Reference Catalog Entries",
            "description": "Return structured reference catalog entries via the shared `genomes list` contract.",
            "inputSchema": {
                "type": "object",
                "properties": {
                    "catalog_path": {
                        "type": "string",
                        "description": "Optional catalog file/directory path or default-discovery token."
                    },
                    "filter": {
                        "type": "string",
                        "description": "Optional metadata filter matching ids, aliases, tags, summaries, and search terms."
                    }
                },
                "additionalProperties": false
            }
        },
        {
            "name": "helper_catalog_entries",
            "title": "Helper Catalog Entries",
            "description": "Return structured helper catalog entries, including normalized helper interpretations when available.",
            "inputSchema": {
                "type": "object",
                "properties": {
                    "catalog_path": {
                        "type": "string",
                        "description": "Optional catalog file/directory path or default-discovery token."
                    },
                    "filter": {
                        "type": "string",
                        "description": "Optional metadata filter matching ids, aliases, tags, summaries, procurement fields, and helper semantics."
                    }
                },
                "additionalProperties": false
            }
        },
        {
            "name": "helper_semantics_vocabulary",
            "title": "Helper Semantics Vocabulary",
            "description": "Return resolved helper semantics vocabulary terms, aliases, descriptions, sources, and routine hints.",
            "inputSchema": {
                "type": "object",
                "properties": {
                    "vocabulary_path": {
                        "type": "string",
                        "description": "Optional vocabulary JSON file/directory path. Defaults to built-in/system/user/project discovery."
                    },
                    "filter": {
                        "type": "string",
                        "description": "Optional metadata filter matching axis, value, aliases, descriptions, sources, and routine hints."
                    }
                },
                "additionalProperties": false
            }
        },
        {
            "name": "host_profile_catalog_entries",
            "title": "Host Profile Catalog Entries",
            "description": "Return structured host-profile catalog entries used by construct reasoning.",
            "inputSchema": {
                "type": "object",
                "properties": {
                    "catalog_path": {
                        "type": "string",
                        "description": "Optional host-profile catalog path. Defaults to the bundled starter catalog."
                    },
                    "filter": {
                        "type": "string",
                        "description": "Optional metadata filter matching ids, aliases, species, strain, genotype tags, phenotype tags, and notes."
                    }
                },
                "additionalProperties": false
            }
        },
        {
            "name": "ensembl_installable_genomes",
            "title": "Ensembl Installable Genomes",
            "description": "Return Ensembl species directories that currently appear installable because both sequence and annotation listings are present.",
            "inputSchema": {
                "type": "object",
                "properties": {
                    "collection": {
                        "type": "string",
                        "description": "Optional Ensembl collection filter: all, vertebrates, or metazoa."
                    },
                    "filter": {
                        "type": "string",
                        "description": "Optional metadata filter matching collection, species directory, and humanized display name."
                    }
                },
                "additionalProperties": false
            }
        },
        {
            "name": "construct_reasoning_graphs",
            "title": "Construct Reasoning Graphs",
            "description": "Return stored construct-reasoning graph summaries through the shared `construct-reasoning list-graphs` shell contract.",
            "inputSchema": {
                "type": "object",
                "properties": {
                    "state_path": {
                        "type": "string",
                        "description": "Optional project state path. Defaults to server startup state path."
                    },
                    "seq_id": {
                        "type": "string",
                        "description": "Optional sequence id filter."
                    }
                },
                "additionalProperties": false
            }
        },
        {
            "name": "construct_reasoning_graph",
            "title": "Construct Reasoning Graph",
            "description": "Return one stored construct-reasoning graph plus compact summary details through the shared `construct-reasoning show-graph` shell contract.",
            "inputSchema": {
                "type": "object",
                "properties": {
                    "state_path": {
                        "type": "string",
                        "description": "Optional project state path. Defaults to server startup state path."
                    },
                    "graph_id": {
                        "type": "string",
                        "description": "Stored construct-reasoning graph id to inspect."
                    }
                },
                "required": ["graph_id"],
                "additionalProperties": false
            }
        },
        {
            "name": "construct_reasoning_set_annotation_status",
            "title": "Set Construct Reasoning Annotation Status",
            "description": "Update one stored construct-reasoning annotation candidate to draft, accepted, rejected, or locked through the shared `construct-reasoning set-annotation-status` shell contract.",
            "inputSchema": {
                "type": "object",
                "properties": {
                    "state_path": {
                        "type": "string",
                        "description": "Optional project state path. Defaults to server startup state path."
                    },
                    "graph_id": {
                        "type": "string",
                        "description": "Stored construct-reasoning graph id to mutate."
                    },
                    "annotation_id": {
                        "type": "string",
                        "description": "Stored annotation-candidate id to update."
                    },
                    "editable_status": {
                        "type": "string",
                        "description": "Target review status: draft, accepted, rejected, or locked."
                    }
                },
                "required": ["graph_id", "annotation_id", "editable_status"],
                "additionalProperties": false
            }
        },
        {
            "name": "construct_reasoning_write_annotation",
            "title": "Write Back Construct Reasoning Annotation",
            "description": "Materialize one accepted or locked generated construct-reasoning annotation candidate as an ordinary sequence feature through the shared `construct-reasoning write-annotation` shell contract.",
            "inputSchema": {
                "type": "object",
                "properties": {
                    "state_path": {
                        "type": "string",
                        "description": "Optional project state path. Defaults to server startup state path."
                    },
                    "graph_id": {
                        "type": "string",
                        "description": "Stored construct-reasoning graph id to mutate."
                    },
                    "annotation_id": {
                        "type": "string",
                        "description": "Stored accepted or locked generated annotation-candidate id to materialize as a sequence feature."
                    }
                },
                "required": ["graph_id", "annotation_id"],
                "additionalProperties": false
            }
        },
        {
            "name": "helper_interpretation",
            "title": "Helper Interpretation",
            "description": "Return the normalized helper-construct interpretation for one helper id or alias.",
            "inputSchema": {
                "type": "object",
                "properties": {
                    "helper_id": {
                        "type": "string",
                        "description": "Helper id or alias to interpret."
                    },
                    "catalog_path": {
                        "type": "string",
                        "description": "Optional catalog file/directory path or default-discovery token."
                    }
                },
                "required": ["helper_id"],
                "additionalProperties": false
            }
        },
        {
            "name": "ui_intents",
            "title": "UI Intents Catalog",
            "description": "Return deterministic UI-intent target/command catalog (shared `ui intents` contract).",
            "inputSchema": {
                "type": "object",
                "properties": {
                    "state_path": {
                        "type": "string",
                        "description": "Optional project state path. Defaults to server startup state path."
                    }
                },
                "additionalProperties": false
            }
        },
        {
            "name": "ui_intent",
            "title": "UI Intent",
            "description": "Resolve/record one UI intent through shared `ui open|focus|close` parser/executor path.",
            "inputSchema": {
                "type": "object",
                "properties": {
                    "state_path": {
                        "type": "string",
                        "description": "Optional project state path. Defaults to server startup state path."
                    },
                    "action": {
                        "type": "string",
                        "enum": ui_intent_action_enum
                    },
                    "target": {
                        "type": "string",
                        "enum": ui_intent_target_enum
                    },
                    "seq_id": {
                        "type": "string",
                        "description": "Loaded sequence id, required for sequence-window and splicing-expert."
                    },
                    "feature_id": {
                        "type": "integer",
                        "minimum": 0,
                        "description": "Zero-based feature id from features query, required for splicing-expert."
                    },
                    "item_id": {
                        "type": "string",
                        "description": "Opaque recent-project id, tutorial chapter id, or tutorial catalog id, required for those GUI-host targets."
                    },
                    "section": {
                        "type": "string",
                        "enum": ui_configuration_section_enum,
                        "description": "Optional Configuration section when target is configuration."
                    },
                    "genome_id": {
                        "type": "string"
                    },
                    "helpers": {
                        "type": "boolean"
                    },
                    "catalog_path": {
                        "type": "string"
                    },
                    "cache_dir": {
                        "type": "string"
                    },
                    "filter": {
                        "type": "string"
                    },
                    "species": {
                        "type": "string"
                    },
                    "latest": {
                        "type": "boolean"
                    }
                },
                "required": ["action", "target"],
                "additionalProperties": false
            }
        },
        {
            "name": "ui_prepared_genomes",
            "title": "UI Prepared Genomes Query",
            "description": "Return deterministic prepared-genome rows via shared `ui prepared-genomes` contract.",
            "inputSchema": {
                "type": "object",
                "properties": {
                    "state_path": {
                        "type": "string",
                        "description": "Optional project state path. Defaults to server startup state path."
                    },
                    "helpers": {
                        "type": "boolean"
                    },
                    "catalog_path": {
                        "type": "string"
                    },
                    "cache_dir": {
                        "type": "string"
                    },
                    "filter": {
                        "type": "string"
                    },
                    "species": {
                        "type": "string"
                    },
                    "latest": {
                        "type": "boolean"
                    }
                },
                "additionalProperties": false
            }
        },
        {
            "name": "ui_latest_prepared",
            "title": "UI Latest Prepared",
            "description": "Resolve latest prepared genome for a species via shared `ui latest-prepared` contract.",
            "inputSchema": {
                "type": "object",
                "properties": {
                    "state_path": {
                        "type": "string",
                        "description": "Optional project state path. Defaults to server startup state path."
                    },
                    "species": {
                        "type": "string"
                    },
                    "helpers": {
                        "type": "boolean"
                    },
                    "catalog_path": {
                        "type": "string"
                    },
                    "cache_dir": {
                        "type": "string"
                    }
                },
                "required": ["species"],
                "additionalProperties": false
            }
        },
        {
            "name": "blast_async_start",
            "title": "BLAST Async Start",
            "description": "Start one async BLAST job through the shared shell contract (`genomes/helpers blast-start`).",
            "inputSchema": {
                "type": "object",
                "properties": {
                    "state_path": {
                        "type": "string",
                        "description": "Optional project state path. Defaults to server startup state path."
                    },
                    "genome_id": {
                        "type": "string"
                    },
                    "query_sequence": {
                        "type": "string"
                    },
                    "helpers": {
                        "type": "boolean"
                    },
                    "max_hits": {
                        "type": "integer",
                        "minimum": 1
                    },
                    "task": {
                        "type": "string",
                        "enum": ["blastn-short", "blastn"]
                    },
                    "options_json": {
                        "description": "Optional BLAST options JSON object override.",
                        "oneOf": [
                            { "type": "object" },
                            { "type": "string" }
                        ]
                    },
                    "catalog_path": {
                        "type": "string"
                    },
                    "cache_dir": {
                        "type": "string"
                    }
                },
                "required": ["genome_id", "query_sequence"],
                "additionalProperties": false
            }
        },
        {
            "name": "blast_async_status",
            "title": "BLAST Async Status",
            "description": "Inspect one async BLAST job status and optional report payload.",
            "inputSchema": {
                "type": "object",
                "properties": {
                    "job_id": {
                        "type": "string"
                    },
                    "with_report": {
                        "type": "boolean"
                    },
                    "helpers": {
                        "type": "boolean"
                    }
                },
                "required": ["job_id"],
                "additionalProperties": false
            }
        },
        {
            "name": "blast_async_cancel",
            "title": "BLAST Async Cancel",
            "description": "Request cancellation for one async BLAST job.",
            "inputSchema": {
                "type": "object",
                "properties": {
                    "job_id": {
                        "type": "string"
                    },
                    "helpers": {
                        "type": "boolean"
                    }
                },
                "required": ["job_id"],
                "additionalProperties": false
            }
        },
        {
            "name": "blast_async_list",
            "title": "BLAST Async List",
            "description": "List known async BLAST jobs for genome/helper scope.",
            "inputSchema": {
                "type": "object",
                "properties": {
                    "helpers": {
                        "type": "boolean"
                    }
                },
                "additionalProperties": false
            }
        }
    ]);
    if let Some(items) = tools.as_array_mut() {
        items.push(json!({
            "name": "runtime_status",
            "title": "Runtime Status",
            "description": "Return runtime status for this GENtle MCP process plus observable persisted/project activity records from the selected state.",
            "inputSchema": {
                "type": "object",
                "properties": {
                    "state_path": {
                        "type": "string",
                        "description": "Optional project state path used to inspect project-backed async registries such as BLAST."
                    }
                },
                "additionalProperties": false
            }
        }));
        items.push(json!({
            "name": "construct_reasoning_inspection_actions",
            "title": "Construct Reasoning Inspection Actions",
            "description": "Return recommended inspection actions from one stored construct-reasoning graph through the shared `construct-reasoning list-inspection-actions` shell contract.",
            "inputSchema": {
                "type": "object",
                "properties": {
                    "state_path": {
                        "type": "string",
                        "description": "Optional project state path. Defaults to server startup state path."
                    },
                    "graph_id": {
                        "type": "string",
                        "description": "Stored construct-reasoning graph id to inspect."
                    },
                    "fact_id": {
                        "type": "string",
                        "description": "Optional source fact id filter."
                    },
                    "annotation_id": {
                        "type": "string",
                        "description": "Optional source annotation id filter."
                    },
                    "summary_id": {
                        "type": "string",
                        "description": "Optional source summary id filter."
                    }
                },
                "required": ["graph_id"],
                "additionalProperties": false
            }
        }));
        items.push(json!({
            "name": "construct_reasoning_run_inspection_action",
            "title": "Run Construct Reasoning Inspection Action",
            "description": "Compute the dotplot recommended by one construct-reasoning inspection action through the shared `construct-reasoning run-inspection-action` shell contract.",
            "inputSchema": {
                "type": "object",
                "properties": {
                    "state_path": {
                        "type": "string",
                        "description": "Optional project state path. Defaults to server startup state path."
                    },
                    "graph_id": {
                        "type": "string",
                        "description": "Stored construct-reasoning graph id to inspect."
                    },
                    "action_id": {
                        "type": "string",
                        "description": "Inspection action id from the graph's inspection_actions list."
                    },
                    "word_size": {
                        "type": "integer",
                        "minimum": 1,
                        "description": "Optional dotplot word size override."
                    },
                    "step_bp": {
                        "type": "integer",
                        "minimum": 1,
                        "description": "Optional dotplot step size override."
                    },
                    "max_mismatches": {
                        "type": "integer",
                        "minimum": 0,
                        "description": "Optional maximum mismatches per word."
                    },
                    "tile_bp": {
                        "type": "integer",
                        "minimum": 1,
                        "description": "Optional tile size for summary bins."
                    },
                    "dotplot_id": {
                        "type": "string",
                        "description": "Optional id for the stored dotplot view."
                    },
                    "render_svg_path": {
                        "type": "string",
                        "description": "Optional path for rendering the resulting dotplot as SVG."
                    }
                },
                "required": ["graph_id", "action_id"],
                "additionalProperties": false
            }
        }));
        items.push(json!({
            "name": "transcript_assay_feasibility",
            "title": "Transcript Assay Feasibility",
            "description": "Inspect deterministic endpoint isoform-matrix geometry for an exact DesignTranscriptAssayPanel operation without running Primer3.",
            "inputSchema": {
                "type": "object",
                "properties": {
                    "state_path": {
                        "type": "string",
                        "description": "Optional project state path. Defaults to server startup state path."
                    },
                    "operation": {
                        "description": "Exact externally tagged DesignTranscriptAssayPanel operation object or JSON string.",
                        "oneOf": [
                            { "type": "object" },
                            { "type": "string" }
                        ]
                    }
                },
                "required": ["operation"],
                "additionalProperties": false
            }
        }));
        items.push(json!({
            "name": "promoter_reporter_panel_plan",
            "title": "Promoter Reporter Panel Plan",
            "description": "Build a read-only, content-addressed promoter-reporter panel proposal through the shared `promoters panel-plan` shell contract.",
            "inputSchema": {
                "type": "object",
                "properties": {
                    "state_path": {
                        "type": "string",
                        "description": "Optional project state path. Defaults to server startup state path."
                    },
                    "request": {
                        "description": "Exact gentle.promoter_reporter_panel_request.v1 object or JSON string.",
                        "oneOf": [
                            { "type": "object" },
                            { "type": "string" }
                        ]
                    }
                },
                "required": ["request"],
                "additionalProperties": false
            }
        }));
        items.push(json!({
            "name": "promoter_reporter_panel_readiness",
            "title": "Promoter Reporter Panel Readiness",
            "description": "Recompute context-bound promoter-reporter planning, proposal-currency, and exact-approval readiness through the shared `promoters panel-readiness` shell contract.",
            "inputSchema": {
                "type": "object",
                "properties": {
                    "state_path": {
                        "type": "string",
                        "description": "Optional project state path. Defaults to server startup state path."
                    },
                    "input_kind": {
                        "type": "string",
                        "enum": ["request", "proposal"],
                        "description": "Whether input is a gentle.promoter_reporter_panel_request.v1 request or gentle.promoter_reporter_panel_proposal.v1 proposal."
                    },
                    "input": {
                        "description": "Exact request/proposal object or JSON string selected by input_kind.",
                        "oneOf": [
                            { "type": "object" },
                            { "type": "string" }
                        ]
                    },
                    "approval_digest": {
                        "type": "string",
                        "description": "Optional exact proposal_digest to test for materialization readiness; valid only with input_kind=proposal."
                    }
                },
                "required": ["input_kind", "input"],
                "additionalProperties": false
            }
        }));
        items.push(json!({
            "name": "promoter_reporter_panel_materialize",
            "title": "Promoter Reporter Panel Materialize",
            "description": "Materialize an unchanged promoter-reporter panel proposal through the shared `promoters panel-materialize` shell contract after exact digest approval.",
            "inputSchema": {
                "type": "object",
                "properties": {
                    "confirm": {
                        "type": "boolean",
                        "description": "Must be true because this tool creates sequences and writes the proposal's approved artifacts."
                    },
                    "state_path": {
                        "type": "string",
                        "description": "Optional project state path. Defaults to server startup state path."
                    },
                    "proposal": {
                        "description": "Exact unchanged gentle.promoter_reporter_panel_proposal.v1 object or JSON string.",
                        "oneOf": [
                            { "type": "object" },
                            { "type": "string" }
                        ]
                    },
                    "approval_digest": {
                        "type": "string",
                        "description": "Exact proposal_digest presented for human approval."
                    }
                },
                "required": ["confirm", "proposal", "approval_digest"],
                "additionalProperties": false
            }
        }));
        items.insert(
            2,
            json!({
                "name": "exon_skip_plan",
                "title": "Exon Skip Plan",
                "description": "Build and persist an inspectable exon-skip selection plan through the shared `transcripts exon-skip-plan` shell contract.",
                "inputSchema": {
                    "type": "object",
                    "properties": {
                        "state_path": {
                            "type": "string",
                            "description": "Optional project state path. Defaults to server startup state path."
                        },
                        "seq_id": { "type": "string" },
                        "transcript_feature_id": {
                            "type": "integer",
                            "minimum": 0,
                            "description": "Zero-based feature id, matching the shared shell contract."
                        },
                        "candidate_ids": {
                            "type": "array",
                            "items": { "type": "string" },
                            "description": "Candidate exon ids to mark for skipping, e.g. exon_2."
                        },
                        "skip_intervals_1based": {
                            "type": "array",
                            "items": {
                                "type": "object",
                                "properties": {
                                    "start_1based": { "type": "integer", "minimum": 1 },
                                    "end_1based": { "type": "integer", "minimum": 1 }
                                },
                                "required": ["start_1based", "end_1based"],
                                "additionalProperties": false
                            }
                        },
                        "overlap_intervals_1based": {
                            "type": "array",
                            "items": {
                                "type": "object",
                                "properties": {
                                    "start_1based": { "type": "integer", "minimum": 1 },
                                    "end_1based": { "type": "integer", "minimum": 1 }
                                },
                                "required": ["start_1based", "end_1based"],
                                "additionalProperties": false
                            }
                        },
                        "length_mod3_values": {
                            "type": "array",
                            "items": { "type": "integer", "minimum": 0, "maximum": 2 },
                            "description": "Select candidate exons whose length modulo 3 is one of these values."
                        },
                        "coding_mod3_values": {
                            "type": "array",
                            "items": { "type": "integer", "minimum": 0, "maximum": 2 },
                            "description": "Select candidate exons whose CDS-overlap skip length modulo 3 is one of these values."
                        },
                        "coding_contexts": {
                            "type": "array",
                            "items": { "type": "string" },
                            "description": "Select candidate exons by UTR/CDS context: utr_only, cds_only, or mixed_utr_cds."
                        },
                        "cds_phase_entry_kinds": {
                            "type": "array",
                            "items": { "type": "string" },
                            "description": "Select candidate exons by CDS entry kind: codon_boundary, split_codon_1, split_codon_2, split_codon, or unavailable."
                        },
                        "feature_query": {
                            "description": "SequenceFeatureQuery object or raw JSON string; seq_id is normalized by the shell parser.",
                            "oneOf": [
                                { "type": "object" },
                                { "type": "string" }
                            ]
                        },
                        "plan_id": { "type": "string" }
                    },
                    "required": ["seq_id", "transcript_feature_id"],
                    "additionalProperties": false
                }
            }),
        );
        items.insert(
            3,
            json!({
                "name": "exon_skip_materialize",
                "title": "Exon Skip Materialize",
                "description": "Materialize one stored exon-skip plan through the shared `transcripts exon-skip-materialize` shell contract and optionally return caller-requested payloads.",
                "inputSchema": {
                    "type": "object",
                    "properties": {
                        "confirm": {
                            "type": "boolean",
                            "description": "Must be true because this tool creates derived sequences."
                        },
                        "state_path": {
                            "type": "string",
                            "description": "Optional project state path. Defaults to server startup state path."
                        },
                        "plan_id": { "type": "string" },
                        "candidate_ids": {
                            "type": "array",
                            "items": { "type": "string" }
                        },
                        "output_prefix": { "type": "string" },
                        "return": {
                            "type": "array",
                            "items": {
                                "type": "string",
                                "enum": ["genbank", "cdna_fasta", "amino_acid_sequence", "amino_acid_fasta"]
                            },
                            "description": "Optional payloads to include in the materialization report for chat/ClawBio handoff."
                        }
                    },
                    "required": ["confirm", "plan_id"],
                    "additionalProperties": false
                }
            }),
        );
        items.insert(
            4,
            json!({
                "name": "restriction_site_detail",
                "title": "Restriction Site Detail",
                "description": "Return one restriction-site expert record through the shared `inspect-feature-expert ... restriction` shell contract.",
                "inputSchema": {
                    "type": "object",
                    "properties": {
                        "state_path": {
                            "type": "string",
                            "description": "Optional project state path. Defaults to server startup state path."
                        },
                        "seq_id": {
                            "type": "string",
                            "description": "Stored sequence id to inspect."
                        },
                        "cut_pos_1based": {
                            "type": "integer",
                            "minimum": 1,
                            "description": "One-based top-strand cut position."
                        },
                        "enzyme": {
                            "type": "string",
                            "description": "Optional enzyme-name disambiguator."
                        },
                        "recognition_start_1based": {
                            "type": "integer",
                            "minimum": 1,
                            "description": "Optional one-based recognition-site start disambiguator."
                        },
                        "recognition_end_1based": {
                            "type": "integer",
                            "minimum": 1,
                            "description": "Optional one-based inclusive recognition-site end disambiguator."
                        }
                    },
                    "required": ["seq_id", "cut_pos_1based"],
                    "additionalProperties": false
                }
            }),
        );
    }
    if let Some(items) = tools.as_array_mut() {
        items.push(json!({
            "name": "gene_isoform_assay_publication",
            "title": "Gene Isoform Assay Publication",
            "description": "Project immutable assay reports into GENtle-declared publication artifacts.",
            "inputSchema": {
                "type": "object",
                "properties": {
                    "confirm": {
                        "type": "boolean",
                        "description": "Must be true because the projection writes external artifacts. This is a file-write confirmation, not a scientific approval."
                    },
                    "request_path": { "type": "string" },
                    "output_directory": { "type": "string" },
                    "profile": { "type": "string" },
                    "blocks": {
                        "type": "array",
                        "items": { "type": "string" },
                        "description": "Optional ordered subset of GENtle-declared content block ids."
                    },
                    "pdf": { "type": "boolean" }
                },
                "required": ["confirm", "request_path", "output_directory"],
                "additionalProperties": false
            }
        }));
    }
    if let Some(items) = tools.as_array_mut() {
        items.extend(primer_tools::descriptors());
        items.push(protein_expression::descriptor());
    }
    project_mcp_tools_from_registry(&mut tools);
    if let Some(items) = tools.as_array_mut() {
        annotate_tool_descriptors(items);
    }
    tools
}

#[doc(hidden)]
pub fn mcp_tool_list_for_capability_surface_tests() -> Value {
    tool_list()
}

#[doc(hidden)]
pub fn mcp_tool_call_for_capability_surface_tests(
    default_state_path: &str,
    name: &str,
    arguments: Value,
) -> Value {
    tool_call_result(
        default_state_path,
        ToolCallParams {
            name: name.to_string(),
            arguments,
        },
    )
}

#[doc(hidden)]
pub fn mcp_jsonrpc_error_for_capability_surface_tests(
    code: i64,
    message: &str,
    data: Option<Value>,
) -> Value {
    jsonrpc_error(None, code, message, data)
}

fn project_mcp_tools_from_registry(tools: &mut Value) {
    let Some(items) = tools.as_array_mut() else {
        return;
    };
    let registry_names =
        gentle_protocol::capability_registry_for_adapter(gentle_protocol::CapabilityAdapter::Mcp)
            .into_iter()
            .filter(|descriptor| descriptor.source == CapabilitySource::McpTool)
            .map(|descriptor| descriptor.name)
            .collect::<std::collections::BTreeSet<_>>();
    items.retain(|tool| {
        tool.get("name")
            .and_then(Value::as_str)
            .map(|name| registry_names.contains(name))
            .unwrap_or(false)
    });
    for tool in items {
        let Some(name) = tool.get("name").and_then(Value::as_str) else {
            continue;
        };
        let Some(descriptor) =
            gentle_protocol::capability_descriptor(CapabilitySource::McpTool, name)
        else {
            continue;
        };
        if let Some(title) = &descriptor.title {
            tool["title"] = json!(title);
        }
        tool["description"] = json!(descriptor.description.clone());
    }
}

fn annotate_tool_descriptors(tools: &mut [Value]) {
    for tool in tools {
        let Some(tool_obj) = tool.as_object_mut() else {
            continue;
        };
        let name = tool_obj
            .get("name")
            .and_then(Value::as_str)
            .unwrap_or_default()
            .to_string();
        tool_obj.insert("mutating".to_string(), tool_mutating_descriptor(&name));
        tool_obj.insert("outputSchema".to_string(), generic_tool_output_schema());
        let command_paths = tool_command_paths(&name);
        if !command_paths.is_empty() {
            if let Some(description) = glossary_summary(command_paths[0]) {
                tool_obj.insert("description".to_string(), Value::String(description));
            }
            tool_obj.insert(
                "commandPaths".to_string(),
                Value::Array(
                    command_paths
                        .iter()
                        .map(|path| Value::String((*path).to_string()))
                        .collect(),
                ),
            );
        }
    }
}

fn tool_mutating_descriptor(name: &str) -> Value {
    match name {
        "agent_preflight"
        | "agent_models"
        | "agent_plan"
        | "ensembl_installable_genomes"
        | "blast_async_start"
        | "blast_async_status"
        | "blast_async_cancel"
        | "blast_async_list" => Value::String("external".to_string()),
        "agent_execute_plan"
        | "op"
        | "workflow"
        | "exon_skip_plan"
        | "exon_skip_materialize"
        | "promoter_reporter_panel_materialize"
        | "construct_reasoning_run_inspection_action"
        | "construct_reasoning_set_annotation_status"
        | "construct_reasoning_write_annotation"
        | "transcript_assay_specificity_finalize"
        | "primer_specificity_multi_import"
        | "transcript_assay_specificity_multi_import" => Value::Bool(true),
        "gene_isoform_assay_publication"
        | "primer_reports"
        | "transcript_assay_specificity_plan"
        | "primer_specificity_multi_handoff"
        | "transcript_assay_specificity_multi_handoff" => Value::String("external".to_string()),
        _ => Value::Bool(false),
    }
}

fn tool_command_paths(name: &str) -> &'static [&'static str] {
    if let Some(paths) = primer_tools::command_paths(name) {
        return paths;
    }
    match name {
        "capabilities" => &["capabilities"],
        "state_summary" => &["state-summary"],
        "runtime_status" => &["introspect runtime"],
        "protein_expression_handoff" => &["planning protein-expression-handoff"],
        "agent_systems" => &["agents list"],
        "agent_preflight" => &["agents preflight"],
        "agent_models" => &["agents discover-models"],
        "agent_plan" => &["agents plan"],
        "agent_execute_plan" => &["agents execute-plan"],
        "op" => &[
            "rna-reads read-ends",
            "rna-reads allele-hash-screen --compare-cdna",
            "rna-reads allele-hash-screen --interpret-cdna",
            "rna-reads coding-models-derive",
            "rna-reads primer-panel-validate",
            "rna-reads primer-trace",
            "rna-reads primer-payload-prepare",
            "rna-reads primer-payload-summarize",
            "rna-reads primer-junctions",
            "rna-reads primer-payload-show",
            "rna-reads primer-payload-cancel",
            "rna-reads transcript-structures",
            "rna-reads transcript-structures-from-sam",
            "rna-reads transcript-structures-from-sam-show",
            "rna-reads transcript-structures-from-sam-cancel",
            "rna-reads splice-junctions-assess",
            "rna-reads splice-junctions-show",
            "rna-reads splice-junctions-cancel",
            "rna-reads transcript-structures-show",
            "rna-reads transcript-structures-cancel",
            "rna-reads transcript-annotation-prepare",
            "rna-reads transcript-annotation-cancel",
            "rna-reads primer-trace-show",
            "op",
            "nanostructures inspect",
            "sequence-file preview",
            "sequence-file export",
            "enzyme-sets list",
            "enzyme-sets create",
            "enzyme-sets edit",
            "enzyme-sets delete",
            "enzyme-sets select",
            "enzyme-sets custom",
            "enzyme-sets reset",
            "enzyme-sets import",
            "enzyme-sets export",
            "duplex resection-preview",
            "render-plasmid-comparison",
            "sequence-design plan",
            "negative-design preview",
            "gene-sets check-background",
            "gene-sets compare-groups",
            "gene-sets heatmap",
            "gene-sets gene-heatmap",
            "gene-sets expression-map",
            "gene-sets probe-transcripts",
            "gene-sets probe-junctions",
            "taxonomy resolve",
            "taxonomy fetch",
            "codon-optimization prepare",
            "codon-optimization assess",
            "rna-reads panel-build",
            "rna-reads panel-screen",
            "rna-reads panel-demo",
            "rna-reads panel-show",
            "rna-reads panel-cancel",
            "rna-reads panel-export-summary",
            "sequence-design apply",
            "primers assess-rt-candidates",
            "primers compare-rt-candidates",
            "primers redesign-rt",
            "primers design-transcript-capture-pool",
            "gene-locus prepare",
            "gel-image import",
            "gel-image workbench",
            "gel-image save-draft",
            "gel-image analyze",
            "gel-image inspect",
            "gel-image export",
            "features tss-tfbs-profiles",
            "features tss-tfbs-profiles-export",
            "regions create",
            "regions capture",
            "regions preview-feature",
            "regions materialize-feature",
            "regions list",
            "regions inspect",
            "regions update",
            "regions derive",
            "regions import",
            "regions export",
            "regions homology-screen",
            "regions render-homology-svg",
            "features edit-location",
            "features create",
            "features delete",
            "features split",
            "features merge",
            "primers specificity",
            "collections run primer-specificity",
            "collections run restriction-scan",
            "collections run construct-reasoning-inspection",
            "collections run tfbs-scan",
            "features encode-ccre-overlaps",
            "features materialize-encode-ccres",
            "features ensembl-regulation-overlaps",
            "features materialize-ensembl-regulation",
            "features genomic-motif-evidence",
            "features promoter-cofactors",
            "collections run digest",
            "primers specificity-plan",
            "primers specificity-import",
            "primers specificity-alignment-html",
            "primers build-transcript-assay-cdna-similarity-map",
            "primers design-group-target",
            "primers transcript-assay-specificity-redesign",
            "primers compose-gene-assay-routine",
            "primers plan-gene-isoform-study",
            "splicing cryptic-screen",
            "splicing cryptic-render",
            "splicing cryptic-export",
            "splicing cryptic-overlay",
            "splicing cryptic-protein",
            "promoters compose-study",
            "promoters assess-conserved-modules",
            "dotplot preview",
            "flex preview",
            "promoters reference-inspect",
            "promoters reference-export",
            "promoters reference-materialize",
            "promoters tata-screen",
            "promoters tata-materialize",
            "terminators screen",
            "terminators materialize",
            "promoters tss-inventory",
            "promoters tss-materialize",
            "promoters tss-list",
            "promoters tss-collection",
            "promoters tss-forget",
            "promoters compare-architectures",
            "promoters regulatory-panel-plan",
            "promoters fragment-candidates",
            "promoters regulatory-panel-render",
            "promoters regulatory-products-plan",
            "promoters regulatory-products-materialize",
            "uniprot build-linked-transcript-inventory",
        ],
        "workflow" => &["workflow"],
        "gene_isoform_assay_publication" => &["primers publish-gene-isoform-study"],
        "help" => &["help"],
        "reference_catalog_entries" => &["genomes list"],
        "helper_catalog_entries" => &["helpers list"],
        "helper_semantics_vocabulary" => &["helpers vocabulary list"],
        "host_profile_catalog_entries" => &["hosts list"],
        "ensembl_installable_genomes" => &["genomes ensembl-available"],
        "construct_reasoning_graphs" => &["construct-reasoning list-graphs"],
        "construct_reasoning_graph" => &["construct-reasoning show-graph"],
        "construct_reasoning_inspection_actions" => {
            &["construct-reasoning list-inspection-actions"]
        }
        "construct_reasoning_run_inspection_action" => {
            &["construct-reasoning run-inspection-action"]
        }
        "construct_reasoning_set_annotation_status" => {
            &["construct-reasoning set-annotation-status"]
        }
        "construct_reasoning_write_annotation" => &["construct-reasoning write-annotation"],
        "ui_intents" => &["ui intents"],
        "ui_intent" => &["ui open", "ui focus", "ui close"],
        "ui_prepared_genomes" => &["ui prepared-genomes"],
        "ui_latest_prepared" => &["ui latest-prepared"],
        "blast_async_start" => &["genomes blast-start", "helpers blast-start"],
        "blast_async_status" => &["genomes blast-status", "helpers blast-status"],
        "blast_async_cancel" => &["genomes blast-cancel", "helpers blast-cancel"],
        "blast_async_list" => &["genomes blast-list", "helpers blast-list"],
        "exon_skip_plan" => &["transcripts exon-skip-plan"],
        "exon_skip_materialize" => &["transcripts exon-skip-materialize"],
        "transcript_assay_feasibility" => &["primers inspect-transcript-assay-feasibility"],
        "promoter_reporter_panel_plan" => &["promoters panel-plan"],
        "promoter_reporter_panel_readiness" => &["promoters panel-readiness"],
        "promoter_reporter_panel_materialize" => &["promoters panel-materialize"],
        _ => &[],
    }
}

fn glossary_summary(path: &str) -> Option<String> {
    let glossary = serde_json::from_str::<Value>(include_str!("../docs/glossary.json")).ok()?;
    glossary
        .get("commands")?
        .as_array()?
        .iter()
        .find(|entry| entry.get("path").and_then(Value::as_str) == Some(path))?
        .get("summary")?
        .as_str()
        .map(ToString::to_string)
}

fn engine_error_schema() -> Value {
    json!({
        "type": "object",
        "properties": {
            "code": {
                "type": "string",
                "enum": ["InvalidInput", "NotFound", "Unsupported", "Io", "Internal"]
            },
            "message": { "type": "string" },
            "cause_chain": {
                "type": "array",
                "items": { "type": "string" }
            }
        },
        "required": ["code", "message"],
        "additionalProperties": false
    })
}

fn generic_tool_output_schema() -> Value {
    json!({
        "type": "object",
        "additionalProperties": true,
        "properties": {
            "error": engine_error_schema()
        }
    })
}
fn jsonrpc_response(id: Value, result: Value) -> Value {
    json!({
        "jsonrpc": "2.0",
        "id": id,
        "result": result
    })
}

fn jsonrpc_error(id: Option<Value>, code: i64, message: &str, data: Option<Value>) -> Value {
    let engine_error = mcp_engine_error(jsonrpc_error_code_to_engine_error_code(code), message)
        .with_cause(message);
    let portable_error = engine_error.portable_payload(vec![]);
    let mut data_value = data.unwrap_or_else(|| json!({}));
    if let Some(obj) = data_value.as_object_mut() {
        obj.insert("engine_error".to_string(), json!(engine_error.clone()));
        obj.insert("error".to_string(), portable_error);
    } else {
        data_value = json!({
            "details": data_value,
            "engine_error": engine_error,
            "error": portable_error
        });
    }
    let mut error = json!({
        "code": code,
        "message": message
    });
    error["data"] = data_value;
    json!({
        "jsonrpc": "2.0",
        "id": id.unwrap_or(Value::Null),
        "error": error
    })
}

fn tool_result_text(text: String, format: &'static str, is_error: bool) -> Value {
    let text = match (
        is_error,
        crate::cli_support::candidate_store_failure_note(&text),
    ) {
        (true, Some(note)) => format!("{text}\n{note}"),
        _ => text,
    };
    let structured_content = if is_error {
        json!({
            "format": format,
            "text": text.clone(),
            "error": mcp_engine_error_payload(
                classify_mcp_error_message(&text),
                &text,
                vec![text.clone()]
            )
        })
    } else {
        json!({
            "format": format,
            "text": text.clone()
        })
    };
    json!({
        "content": [
            {
                "type": "text",
                "text": text
            }
        ],
        "structuredContent": structured_content,
        "isError": is_error
    })
}

fn tool_result_json(value: Value, is_error: bool) -> Value {
    let mut structured_content = if is_error {
        normalize_error_structured_content(value)
    } else {
        value
    };
    if is_error {
        let note = structured_content
            .pointer("/error/message")
            .and_then(Value::as_str)
            .and_then(crate::cli_support::candidate_store_failure_note);
        if let Some(note) = note {
            if let Some(causes) = structured_content
                .pointer_mut("/error/cause_chain")
                .and_then(Value::as_array_mut)
            {
                causes.push(json!(note));
            }
        }
    }
    let text = serde_json::to_string_pretty(&structured_content)
        .unwrap_or_else(|_| structured_content.to_string());
    json!({
        "content": [
            {
                "type": "text",
                "text": text
            }
        ],
        "structuredContent": structured_content,
        "isError": is_error
    })
}

fn normalize_error_structured_content(mut value: Value) -> Value {
    if value.get("error").is_some_and(is_engine_error_payload) {
        if let Some(error) = value.get_mut("error").and_then(Value::as_object_mut) {
            error
                .entry("cause_chain".to_string())
                .or_insert_with(|| json!([]));
        }
        return value;
    }
    let message = value
        .get("error")
        .and_then(Value::as_str)
        .map(ToString::to_string)
        .unwrap_or_else(|| {
            serde_json::to_string(&value).unwrap_or_else(|_| "MCP tool failed".to_string())
        });
    let error = mcp_engine_error_payload(
        classify_mcp_error_message(&message),
        &message,
        vec![message.clone()],
    );
    if let Some(obj) = value.as_object_mut() {
        if let Some(raw_error) = obj.remove("error") {
            obj.insert("raw_error".to_string(), raw_error);
        }
        obj.insert("error".to_string(), json!(error));
        value
    } else {
        json!({
            "error": error,
            "value": value
        })
    }
}

fn is_engine_error_payload(value: &Value) -> bool {
    let Some(obj) = value.as_object() else {
        return false;
    };
    obj.get("code").and_then(Value::as_str).is_some()
        && obj.get("message").and_then(Value::as_str).is_some()
}

fn mcp_engine_error(code: ErrorCode, message: &str) -> EngineError {
    EngineError::new(code, message)
}

fn mcp_engine_error_payload(code: ErrorCode, message: &str, cause_chain: Vec<String>) -> Value {
    let mut error = mcp_engine_error(code, message).with_cause("MCP adapter boundary");
    for cause in cause_chain {
        error = error.with_cause(cause);
    }
    error.portable_payload(vec![])
}

fn jsonrpc_error_code_to_engine_error_code(code: i64) -> ErrorCode {
    match code {
        -32600 | -32602 | -32700 => ErrorCode::InvalidInput,
        -32601 => ErrorCode::NotFound,
        _ => ErrorCode::Internal,
    }
}

fn classify_mcp_error_message(message: &str) -> ErrorCode {
    let lower = message.to_ascii_lowercase();
    if lower.contains("not found") || lower.contains("unknown mcp tool") {
        ErrorCode::NotFound
    } else if lower.contains("unsupported") {
        ErrorCode::Unsupported
    } else if lower.contains("could not read")
        || lower.contains("could not write")
        || lower.contains("could not save")
        || lower.contains("could not load")
        || lower.contains("io error")
    {
        ErrorCode::Io
    } else if lower.contains("argument")
        || lower.contains("requires")
        || lower.contains("invalid")
        || lower.contains("parse")
        || lower.contains("expected")
        || lower.contains("refusing")
    {
        ErrorCode::InvalidInput
    } else {
        ErrorCode::Internal
    }
}

fn parse_topic(raw: Option<&Value>) -> Result<Option<Vec<String>>, String> {
    let Some(raw) = raw else {
        return Ok(None);
    };
    match raw {
        Value::Null => Ok(None),
        Value::String(value) => {
            let topic = value
                .split_whitespace()
                .map(str::trim)
                .filter(|v| !v.is_empty())
                .map(ToString::to_string)
                .collect::<Vec<_>>();
            if topic.is_empty() {
                Ok(None)
            } else {
                Ok(Some(topic))
            }
        }
        Value::Array(values) => {
            let mut topic = vec![];
            for value in values {
                let token = value.as_str().ok_or_else(|| {
                    "help.topic array must contain only string values".to_string()
                })?;
                let token = token.trim();
                if !token.is_empty() {
                    topic.push(token.to_string());
                }
            }
            if topic.is_empty() {
                Ok(None)
            } else {
                Ok(Some(topic))
            }
        }
        _ => Err("help.topic must be a string or array of strings".to_string()),
    }
}

fn help_tool_result(arguments: &Value) -> Value {
    let args = arguments.as_object().cloned().unwrap_or_default();
    let format = args
        .get("format")
        .and_then(Value::as_str)
        .unwrap_or("text")
        .trim()
        .to_ascii_lowercase();
    let interface = args.get("interface").and_then(Value::as_str);
    let topic = match parse_topic(args.get("topic")) {
        Ok(topic) => topic,
        Err(err) => return tool_result_text(err, "text", true),
    };

    match (format.as_str(), topic) {
        ("json", Some(topic)) => match shell_topic_help_json(&topic, interface) {
            Ok(value) => tool_result_json(value, false),
            Err(err) => tool_result_text(err, "text", true),
        },
        ("json", None) => match shell_help_json(interface) {
            Ok(value) => tool_result_json(value, false),
            Err(err) => tool_result_text(err, "text", true),
        },
        ("markdown", Some(topic)) => match shell_topic_help_markdown(&topic, interface) {
            Ok(text) => tool_result_text(text, "markdown", false),
            Err(err) => tool_result_text(err, "text", true),
        },
        ("markdown", None) => match shell_help_markdown(interface) {
            Ok(text) => tool_result_text(text, "markdown", false),
            Err(err) => tool_result_text(err, "text", true),
        },
        ("text", Some(topic)) => match shell_topic_help_text(&topic, interface) {
            Ok(text) => tool_result_text(text, "text", false),
            Err(err) => tool_result_text(err, "text", true),
        },
        ("text", None) => match shell_help_text(interface) {
            Ok(text) => tool_result_text(text, "text", false),
            Err(err) => tool_result_text(err, "text", true),
        },
        (other, _) => tool_result_text(
            format!("Unsupported help.format '{other}' (expected text|json|markdown)"),
            "text",
            true,
        ),
    }
}

fn state_path_from_args(default_state_path: &str, args: &Map<String, Value>) -> String {
    args.get("state_path")
        .and_then(Value::as_str)
        .map(str::trim)
        .filter(|v| !v.is_empty())
        .unwrap_or(default_state_path)
        .to_string()
}

fn require_confirm_true(args: &Map<String, Value>, tool_name: &str) -> Result<(), String> {
    match args.get("confirm") {
        Some(Value::Bool(true)) => Ok(()),
        Some(Value::Bool(false)) | None => Err(format!(
            "Refusing MCP tool '{tool_name}' without explicit confirm=true"
        )),
        Some(_) => Err(format!(
            "MCP tool '{tool_name}' requires boolean confirm=true"
        )),
    }
}

fn optional_string_arg(args: &Map<String, Value>, key: &str) -> Result<Option<String>, String> {
    match args.get(key) {
        None | Some(Value::Null) => Ok(None),
        Some(Value::String(value)) => {
            let value = value.trim();
            if value.is_empty() {
                Ok(None)
            } else {
                Ok(Some(value.to_string()))
            }
        }
        Some(_) => Err(format!("MCP argument '{key}' must be a string")),
    }
}

fn required_string_arg(args: &Map<String, Value>, key: &str) -> Result<String, String> {
    match optional_string_arg(args, key)? {
        Some(value) => Ok(value),
        None => Err(format!(
            "MCP argument '{key}' is required and must be non-empty"
        )),
    }
}

fn required_usize_arg(args: &Map<String, Value>, key: &str) -> Result<usize, String> {
    match optional_usize_arg(args, key)? {
        Some(value) => Ok(value),
        None => Err(format!(
            "MCP argument '{key}' is required and must be a non-negative integer"
        )),
    }
}

fn optional_bool_arg(args: &Map<String, Value>, key: &str) -> Result<Option<bool>, String> {
    match args.get(key) {
        None | Some(Value::Null) => Ok(None),
        Some(Value::Bool(value)) => Ok(Some(*value)),
        Some(_) => Err(format!("MCP argument '{key}' must be a boolean")),
    }
}

fn optional_usize_arg(args: &Map<String, Value>, key: &str) -> Result<Option<usize>, String> {
    match args.get(key) {
        None | Some(Value::Null) => Ok(None),
        Some(Value::Number(value)) => {
            if let Some(parsed) = value.as_u64() {
                usize::try_from(parsed)
                    .map(Some)
                    .map_err(|_| format!("MCP argument '{key}' is out of usize range"))
            } else {
                Err(format!(
                    "MCP argument '{key}' must be a non-negative integer"
                ))
            }
        }
        Some(_) => Err(format!(
            "MCP argument '{key}' must be a non-negative integer"
        )),
    }
}

fn optional_u64_arg(args: &Map<String, Value>, key: &str) -> Result<Option<u64>, String> {
    match args.get(key) {
        None | Some(Value::Null) => Ok(None),
        Some(Value::Number(value)) => value
            .as_u64()
            .map(Some)
            .ok_or_else(|| format!("MCP argument '{key}' must be a non-negative integer")),
        Some(_) => Err(format!(
            "MCP argument '{key}' must be a non-negative integer"
        )),
    }
}

fn optional_json_string_arg(
    args: &Map<String, Value>,
    key: &str,
) -> Result<Option<String>, String> {
    match args.get(key) {
        None | Some(Value::Null) => Ok(None),
        Some(Value::String(value)) => {
            let trimmed = value.trim();
            if trimmed.is_empty() {
                Ok(None)
            } else {
                Ok(Some(trimmed.to_string()))
            }
        }
        Some(value @ Value::Object(_)) | Some(value @ Value::Array(_)) => {
            serde_json::to_string(value)
                .map(Some)
                .map_err(|e| format!("Could not serialize MCP argument '{key}' as JSON: {e}"))
        }
        Some(_) => Err(format!(
            "MCP argument '{key}' must be a JSON object/array or string"
        )),
    }
}

fn optional_string_array_arg(args: &Map<String, Value>, key: &str) -> Result<Vec<String>, String> {
    match args.get(key) {
        None | Some(Value::Null) => Ok(vec![]),
        Some(Value::Array(items)) => {
            let mut values = Vec::new();
            for (idx, item) in items.iter().enumerate() {
                let Value::String(raw) = item else {
                    return Err(format!(
                        "MCP argument '{key}[{idx}]' must be a non-empty string"
                    ));
                };
                let trimmed = raw.trim();
                if trimmed.is_empty() {
                    return Err(format!(
                        "MCP argument '{key}[{idx}]' must be a non-empty string"
                    ));
                }
                values.push(trimmed.to_string());
            }
            Ok(values)
        }
        Some(_) => Err(format!("MCP argument '{key}' must be a string array")),
    }
}

fn optional_u8_array_arg(args: &Map<String, Value>, key: &str) -> Result<Vec<u8>, String> {
    match args.get(key) {
        None | Some(Value::Null) => Ok(vec![]),
        Some(Value::Array(items)) => {
            let mut values = Vec::new();
            for (idx, item) in items.iter().enumerate() {
                let Some(raw) = item.as_u64() else {
                    return Err(format!(
                        "MCP argument '{key}[{idx}]' must be a non-negative integer"
                    ));
                };
                let parsed = u8::try_from(raw)
                    .map_err(|_| format!("MCP argument '{key}[{idx}]' is out of u8 range"))?;
                values.push(parsed);
            }
            Ok(values)
        }
        Some(_) => Err(format!("MCP argument '{key}' must be an integer array")),
    }
}

fn optional_interval_array_arg(
    args: &Map<String, Value>,
    key: &str,
) -> Result<Vec<(usize, usize)>, String> {
    match args.get(key) {
        None | Some(Value::Null) => Ok(vec![]),
        Some(Value::Array(items)) => {
            let mut intervals = Vec::new();
            for (idx, item) in items.iter().enumerate() {
                let Some(map) = item.as_object() else {
                    return Err(format!("MCP argument '{key}[{idx}]' must be an object"));
                };
                let start = required_usize_arg(map, "start_1based")?;
                let end = required_usize_arg(map, "end_1based")?;
                if start == 0 || end < start {
                    return Err(format!(
                        "MCP argument '{key}[{idx}]' must satisfy 1 <= start_1based <= end_1based"
                    ));
                }
                intervals.push((start, end));
            }
            Ok(intervals)
        }
        Some(_) => Err(format!("MCP argument '{key}' must be an array")),
    }
}

fn append_string_flag(tokens: &mut Vec<String>, flag: &str, value: Option<String>) {
    if let Some(value) = value {
        tokens.push(flag.to_string());
        tokens.push(value);
    }
}

fn append_usize_flag(tokens: &mut Vec<String>, flag: &str, value: Option<usize>) {
    if let Some(value) = value {
        tokens.push(flag.to_string());
        tokens.push(value.to_string());
    }
}

fn effective_catalog_path(catalog_path: Option<&str>, helper_mode: bool) -> String {
    catalog_path
        .map(str::trim)
        .filter(|value| !value.is_empty())
        .map(|value| {
            if value == default_catalog_discovery_token(false) {
                default_catalog_discovery_label(false).to_string()
            } else if value == default_catalog_discovery_token(true) {
                default_catalog_discovery_label(true).to_string()
            } else {
                value.to_string()
            }
        })
        .unwrap_or_else(|| default_catalog_discovery_label(helper_mode).to_string())
}

fn catalog_entries_tool_result(arguments: &Value, helper_mode: bool) -> Value {
    let args = arguments.as_object().cloned().unwrap_or_default();
    let catalog_path = match optional_string_arg(&args, "catalog_path") {
        Ok(value) => value,
        Err(err) => return tool_result_text(err, "text", true),
    };
    let filter = match optional_string_arg(&args, "filter") {
        Ok(value) => value,
        Err(err) => return tool_result_text(err, "text", true),
    };
    let entries = if helper_mode {
        GentleEngine::list_helper_catalog_entries(catalog_path.as_deref(), filter.as_deref())
    } else {
        GentleEngine::list_reference_catalog_entries(catalog_path.as_deref(), filter.as_deref())
    };
    match entries {
        Ok(entries) => {
            let genomes = entries
                .iter()
                .map(|entry| entry.genome_id.clone())
                .collect::<Vec<_>>();
            tool_result_json(
                json!({
                    "catalog_path": effective_catalog_path(catalog_path.as_deref(), helper_mode),
                    "filter": filter,
                    "genome_count": genomes.len(),
                    "genomes": genomes,
                    "entries": entries,
                }),
                false,
            )
        }
        Err(err) => tool_result_text(err.to_string(), "text", true),
    }
}

fn helper_semantics_vocabulary_tool_result(arguments: &Value) -> Value {
    let args = arguments.as_object().cloned().unwrap_or_default();
    let vocabulary_path = match optional_string_arg(&args, "vocabulary_path") {
        Ok(value) => value,
        Err(err) => return tool_result_text(err, "text", true),
    };
    let filter = match optional_string_arg(&args, "filter") {
        Ok(value) => value,
        Err(err) => return tool_result_text(err, "text", true),
    };
    match GentleEngine::list_helper_semantics_vocabulary_terms(
        vocabulary_path.as_deref(),
        filter.as_deref(),
    ) {
        Ok(terms) => tool_result_json(
            json!({
                "vocabulary_path": vocabulary_path
                    .clone()
                    .unwrap_or_else(|| default_helper_semantics_vocabulary_discovery_label().to_string()),
                "filter": filter,
                "term_count": terms.len(),
                "terms": terms,
            }),
            false,
        ),
        Err(err) => tool_result_text(err.to_string(), "text", true),
    }
}

fn host_profile_catalog_entries_tool_result(arguments: &Value) -> Value {
    let args = arguments.as_object().cloned().unwrap_or_default();
    let catalog_path = match optional_string_arg(&args, "catalog_path") {
        Ok(value) => value,
        Err(err) => return tool_result_text(err, "text", true),
    };
    let filter = match optional_string_arg(&args, "filter") {
        Ok(value) => value,
        Err(err) => return tool_result_text(err, "text", true),
    };
    match GentleEngine::list_host_profile_catalog_entries(
        catalog_path.as_deref(),
        filter.as_deref(),
    ) {
        Ok(entries) => {
            let profile_ids = entries
                .iter()
                .map(|entry| entry.profile_id.clone())
                .collect::<Vec<_>>();
            tool_result_json(
                json!({
                    "catalog_path": catalog_path
                        .unwrap_or_else(|| DEFAULT_HOST_PROFILE_CATALOG_PATH.to_string()),
                    "filter": filter,
                    "profile_count": profile_ids.len(),
                    "profile_ids": profile_ids,
                    "entries": entries,
                }),
                false,
            )
        }
        Err(err) => tool_result_text(err.to_string(), "text", true),
    }
}

fn ensembl_installable_genomes_tool_result(arguments: &Value) -> Value {
    let args = arguments.as_object().cloned().unwrap_or_default();
    let collection = match optional_string_arg(&args, "collection") {
        Ok(value) => value,
        Err(err) => return tool_result_text(err, "text", true),
    };
    let filter = match optional_string_arg(&args, "filter") {
        Ok(value) => value,
        Err(err) => return tool_result_text(err, "text", true),
    };
    match GentleEngine::discover_ensembl_installable_genomes(
        collection.as_deref(),
        filter.as_deref(),
    ) {
        Ok(report) => tool_result_json(json!(report), false),
        Err(err) => tool_result_text(err.to_string(), "text", true),
    }
}

fn construct_reasoning_graphs_tool_result(default_state_path: &str, arguments: &Value) -> Value {
    let args = arguments.as_object().cloned().unwrap_or_default();
    let seq_id = match optional_string_arg(&args, "seq_id") {
        Ok(value) => value,
        Err(err) => return tool_result_text(err, "text", true),
    };
    let mut tokens = vec!["construct-reasoning".to_string(), "list-graphs".to_string()];
    if let Some(seq_id) = seq_id
        .as_deref()
        .map(str::trim)
        .filter(|value| !value.is_empty())
    {
        tokens.push(seq_id.to_string());
    }
    match run_non_mutating_shell_tool(
        default_state_path,
        &args,
        tokens,
        "construct_reasoning_graphs",
    ) {
        Ok(output) => tool_result_json(output, false),
        Err(err) => tool_result_text(err, "text", true),
    }
}

fn construct_reasoning_graph_tool_result(default_state_path: &str, arguments: &Value) -> Value {
    let args = arguments.as_object().cloned().unwrap_or_default();
    let graph_id = match required_string_arg(&args, "graph_id") {
        Ok(value) => value,
        Err(err) => return tool_result_text(err, "text", true),
    };
    match run_non_mutating_shell_tool(
        default_state_path,
        &args,
        vec![
            "construct-reasoning".to_string(),
            "show-graph".to_string(),
            graph_id,
        ],
        "construct_reasoning_graph",
    ) {
        Ok(output) => tool_result_json(output, false),
        Err(err) => tool_result_text(err, "text", true),
    }
}

fn construct_reasoning_inspection_actions_tool_result(
    default_state_path: &str,
    arguments: &Value,
) -> Value {
    let args = arguments.as_object().cloned().unwrap_or_default();
    let graph_id = match required_string_arg(&args, "graph_id") {
        Ok(value) => value,
        Err(err) => return tool_result_text(err, "text", true),
    };
    let fact_id = match optional_string_arg(&args, "fact_id") {
        Ok(value) => value,
        Err(err) => return tool_result_text(err, "text", true),
    };
    let annotation_id = match optional_string_arg(&args, "annotation_id") {
        Ok(value) => value,
        Err(err) => return tool_result_text(err, "text", true),
    };
    let summary_id = match optional_string_arg(&args, "summary_id") {
        Ok(value) => value,
        Err(err) => return tool_result_text(err, "text", true),
    };
    let mut tokens = vec![
        "construct-reasoning".to_string(),
        "list-inspection-actions".to_string(),
        graph_id,
    ];
    append_string_flag(&mut tokens, "--fact-id", fact_id);
    append_string_flag(&mut tokens, "--annotation-id", annotation_id);
    append_string_flag(&mut tokens, "--summary-id", summary_id);
    match run_non_mutating_shell_tool(
        default_state_path,
        &args,
        tokens,
        "construct_reasoning_inspection_actions",
    ) {
        Ok(output) => tool_result_json(output, false),
        Err(err) => tool_result_text(err, "text", true),
    }
}

fn construct_reasoning_run_inspection_action_tool_result(
    default_state_path: &str,
    arguments: &Value,
) -> Value {
    let args = arguments.as_object().cloned().unwrap_or_default();
    let graph_id = match required_string_arg(&args, "graph_id") {
        Ok(value) => value,
        Err(err) => return tool_result_text(err, "text", true),
    };
    let action_id = match required_string_arg(&args, "action_id") {
        Ok(value) => value,
        Err(err) => return tool_result_text(err, "text", true),
    };
    let word_size = match optional_usize_arg(&args, "word_size") {
        Ok(value) => value,
        Err(err) => return tool_result_text(err, "text", true),
    };
    let step_bp = match optional_usize_arg(&args, "step_bp") {
        Ok(value) => value,
        Err(err) => return tool_result_text(err, "text", true),
    };
    let max_mismatches = match optional_usize_arg(&args, "max_mismatches") {
        Ok(value) => value,
        Err(err) => return tool_result_text(err, "text", true),
    };
    let tile_bp = match optional_usize_arg(&args, "tile_bp") {
        Ok(value) => value,
        Err(err) => return tool_result_text(err, "text", true),
    };
    let dotplot_id = match optional_string_arg(&args, "dotplot_id") {
        Ok(value) => value,
        Err(err) => return tool_result_text(err, "text", true),
    };
    let render_svg_path = match optional_string_arg(&args, "render_svg_path") {
        Ok(value) => value,
        Err(err) => return tool_result_text(err, "text", true),
    };
    let mut tokens = vec![
        "construct-reasoning".to_string(),
        "run-inspection-action".to_string(),
        graph_id,
        action_id,
    ];
    append_usize_flag(&mut tokens, "--word-size", word_size);
    append_usize_flag(&mut tokens, "--step", step_bp);
    append_usize_flag(&mut tokens, "--max-mismatches", max_mismatches);
    append_usize_flag(&mut tokens, "--tile-bp", tile_bp);
    append_string_flag(&mut tokens, "--id", dotplot_id);
    append_string_flag(&mut tokens, "--render-svg", render_svg_path);
    match run_shell_tool_with_optional_persist(
        default_state_path,
        &args,
        tokens,
        "construct_reasoning_run_inspection_action",
    ) {
        Ok(output) => tool_result_json(output, false),
        Err(err) => tool_result_text(err, "text", true),
    }
}

fn construct_reasoning_set_annotation_status_tool_result(
    default_state_path: &str,
    arguments: &Value,
) -> Value {
    let args = arguments.as_object().cloned().unwrap_or_default();
    let graph_id = match required_string_arg(&args, "graph_id") {
        Ok(value) => value,
        Err(err) => return tool_result_text(err, "text", true),
    };
    let annotation_id = match required_string_arg(&args, "annotation_id") {
        Ok(value) => value,
        Err(err) => return tool_result_text(err, "text", true),
    };
    let editable_status = match required_string_arg(&args, "editable_status") {
        Ok(value) => value,
        Err(err) => return tool_result_text(err, "text", true),
    };
    match run_shell_tool_with_optional_persist(
        default_state_path,
        &args,
        vec![
            "construct-reasoning".to_string(),
            "set-annotation-status".to_string(),
            graph_id,
            annotation_id,
            editable_status,
        ],
        "construct_reasoning_set_annotation_status",
    ) {
        Ok(output) => tool_result_json(output, false),
        Err(err) => tool_result_text(err, "text", true),
    }
}

fn construct_reasoning_write_annotation_tool_result(
    default_state_path: &str,
    arguments: &Value,
) -> Value {
    let args = arguments.as_object().cloned().unwrap_or_default();
    let graph_id = match required_string_arg(&args, "graph_id") {
        Ok(value) => value,
        Err(err) => return tool_result_text(err, "text", true),
    };
    let annotation_id = match required_string_arg(&args, "annotation_id") {
        Ok(value) => value,
        Err(err) => return tool_result_text(err, "text", true),
    };
    match run_shell_tool_with_optional_persist(
        default_state_path,
        &args,
        vec![
            "construct-reasoning".to_string(),
            "write-annotation".to_string(),
            graph_id,
            annotation_id,
        ],
        "construct_reasoning_write_annotation",
    ) {
        Ok(output) => tool_result_json(output, false),
        Err(err) => tool_result_text(err, "text", true),
    }
}

fn exon_skip_plan_tool_result(default_state_path: &str, arguments: &Value) -> Value {
    let args = arguments.as_object().cloned().unwrap_or_default();
    let seq_id = match required_string_arg(&args, "seq_id") {
        Ok(value) => value,
        Err(err) => return tool_result_text(err, "text", true),
    };
    let transcript_feature_id = match required_usize_arg(&args, "transcript_feature_id") {
        Ok(value) => value,
        Err(err) => return tool_result_text(err, "text", true),
    };
    let candidate_ids = match optional_string_array_arg(&args, "candidate_ids") {
        Ok(value) => value,
        Err(err) => return tool_result_text(err, "text", true),
    };
    let skip_intervals = match optional_interval_array_arg(&args, "skip_intervals_1based") {
        Ok(value) => value,
        Err(err) => return tool_result_text(err, "text", true),
    };
    let overlap_intervals = match optional_interval_array_arg(&args, "overlap_intervals_1based") {
        Ok(value) => value,
        Err(err) => return tool_result_text(err, "text", true),
    };
    let length_mod3_values = match optional_u8_array_arg(&args, "length_mod3_values") {
        Ok(value) => value,
        Err(err) => return tool_result_text(err, "text", true),
    };
    let coding_mod3_values = match optional_u8_array_arg(&args, "coding_mod3_values") {
        Ok(value) => value,
        Err(err) => return tool_result_text(err, "text", true),
    };
    let coding_contexts = match optional_string_array_arg(&args, "coding_contexts") {
        Ok(value) => value,
        Err(err) => return tool_result_text(err, "text", true),
    };
    let cds_phase_entry_kinds = match optional_string_array_arg(&args, "cds_phase_entry_kinds") {
        Ok(value) => value,
        Err(err) => return tool_result_text(err, "text", true),
    };
    let feature_query = match optional_json_string_arg(&args, "feature_query") {
        Ok(value) => value,
        Err(err) => return tool_result_text(err, "text", true),
    };
    let plan_id = match optional_string_arg(&args, "plan_id") {
        Ok(value) => value,
        Err(err) => return tool_result_text(err, "text", true),
    };

    let mut tokens = vec![
        "transcripts".to_string(),
        "exon-skip-plan".to_string(),
        seq_id,
        "--feature-id".to_string(),
        transcript_feature_id.to_string(),
    ];
    for candidate_id in candidate_ids {
        tokens.push("--skip".to_string());
        tokens.push(candidate_id);
    }
    for (start, end) in skip_intervals {
        tokens.push("--skip".to_string());
        tokens.push(format!("{start}..{end}"));
    }
    for (start, end) in overlap_intervals {
        tokens.push("--overlap".to_string());
        tokens.push(format!("{start}..{end}"));
    }
    for value in length_mod3_values {
        tokens.push("--length-mod3".to_string());
        tokens.push(value.to_string());
    }
    for value in coding_mod3_values {
        tokens.push("--coding-mod3".to_string());
        tokens.push(value.to_string());
    }
    for context in coding_contexts {
        tokens.push("--coding-context".to_string());
        tokens.push(context);
    }
    for kind in cds_phase_entry_kinds {
        tokens.push("--phase-entry".to_string());
        tokens.push(kind);
    }
    append_string_flag(&mut tokens, "--feature-query-json", feature_query);
    append_string_flag(&mut tokens, "--plan-id", plan_id);
    match run_shell_tool_with_optional_persist(default_state_path, &args, tokens, "exon_skip_plan")
    {
        Ok(output) => tool_result_json(output, false),
        Err(err) => tool_result_text(err, "text", true),
    }
}

fn exon_skip_materialize_tool_result(default_state_path: &str, arguments: &Value) -> Value {
    let args = arguments.as_object().cloned().unwrap_or_default();
    if let Err(err) = require_confirm_true(&args, "exon_skip_materialize") {
        return tool_result_text(err, "text", true);
    }
    let plan_id = match required_string_arg(&args, "plan_id") {
        Ok(value) => value,
        Err(err) => return tool_result_text(err, "text", true),
    };
    let candidate_ids = match optional_string_array_arg(&args, "candidate_ids") {
        Ok(value) => value,
        Err(err) => return tool_result_text(err, "text", true),
    };
    let output_prefix = match optional_string_arg(&args, "output_prefix") {
        Ok(value) => value,
        Err(err) => return tool_result_text(err, "text", true),
    };
    let return_items = match optional_string_array_arg(&args, "return") {
        Ok(value) => value,
        Err(err) => return tool_result_text(err, "text", true),
    };
    let mut tokens = vec![
        "transcripts".to_string(),
        "exon-skip-materialize".to_string(),
        plan_id,
    ];
    for candidate_id in candidate_ids {
        tokens.push("--candidate-id".to_string());
        tokens.push(candidate_id);
    }
    append_string_flag(&mut tokens, "--output-prefix", output_prefix);
    for item in return_items {
        tokens.push("--return".to_string());
        tokens.push(item);
    }
    match run_shell_tool_with_optional_persist(
        default_state_path,
        &args,
        tokens,
        "exon_skip_materialize",
    ) {
        Ok(output) => tool_result_json(output, false),
        Err(err) => tool_result_text(err, "text", true),
    }
}

fn transcript_assay_feasibility_tool_result(default_state_path: &str, arguments: &Value) -> Value {
    let args = arguments.as_object().cloned().unwrap_or_default();
    let operation = match optional_json_string_arg(&args, "operation") {
        Ok(Some(value)) => value,
        Ok(None) => {
            return tool_result_text(
                "MCP argument 'operation' is required and must be an exact DesignTranscriptAssayPanel object or JSON string"
                    .to_string(),
                "text",
                true,
            );
        }
        Err(err) => return tool_result_text(err, "text", true),
    };
    match run_non_mutating_shell_tool(
        default_state_path,
        &args,
        vec![
            "primers".to_string(),
            "inspect-transcript-assay-feasibility".to_string(),
            operation,
        ],
        "transcript_assay_feasibility",
    ) {
        Ok(output) => tool_result_json(output, false),
        Err(err) => tool_result_text(err, "text", true),
    }
}

fn promoter_reporter_panel_plan_tool_result(default_state_path: &str, arguments: &Value) -> Value {
    let args = arguments.as_object().cloned().unwrap_or_default();
    let request = match optional_json_string_arg(&args, "request") {
        Ok(Some(value)) => value,
        Ok(None) => {
            return tool_result_text(
                "MCP argument 'request' is required and must be an exact gentle.promoter_reporter_panel_request.v1 object or JSON string"
                    .to_string(),
                "text",
                true,
            );
        }
        Err(err) => return tool_result_text(err, "text", true),
    };
    match run_non_mutating_shell_tool(
        default_state_path,
        &args,
        vec!["promoters".to_string(), "panel-plan".to_string(), request],
        "promoter_reporter_panel_plan",
    ) {
        Ok(output) => tool_result_json(output, false),
        Err(err) => tool_result_text(err, "text", true),
    }
}

fn promoter_reporter_panel_readiness_tool_result(
    default_state_path: &str,
    arguments: &Value,
) -> Value {
    let args = arguments.as_object().cloned().unwrap_or_default();
    let input_kind = match required_string_arg(&args, "input_kind") {
        Ok(value) if value == "request" || value == "proposal" => value,
        Ok(value) => {
            return tool_result_text(
                format!("MCP argument 'input_kind' must be 'request' or 'proposal', got '{value}'"),
                "text",
                true,
            );
        }
        Err(err) => return tool_result_text(err, "text", true),
    };
    let input = match optional_json_string_arg(&args, "input") {
        Ok(Some(value)) => value,
        Ok(None) => {
            return tool_result_text(
                "MCP argument 'input' is required and must be an exact promoter-reporter panel request/proposal object or JSON string"
                    .to_string(),
                "text",
                true,
            );
        }
        Err(err) => return tool_result_text(err, "text", true),
    };
    let approval_digest = match args.get("approval_digest") {
        None | Some(Value::Null) => None,
        Some(Value::String(value)) => Some(value.trim().to_string()),
        Some(_) => {
            return tool_result_text(
                "MCP argument 'approval_digest' must be a string".to_string(),
                "text",
                true,
            );
        }
    };
    if input_kind == "request" && approval_digest.is_some() {
        return tool_result_text(
            "MCP argument 'approval_digest' is valid only with input_kind='proposal'".to_string(),
            "text",
            true,
        );
    }

    let mut tokens = vec![
        "promoters".to_string(),
        "panel-readiness".to_string(),
        input_kind,
        input,
    ];
    if let Some(approval_digest) = approval_digest {
        tokens.push("--approve".to_string());
        tokens.push(approval_digest);
    }
    match run_non_mutating_shell_tool(
        default_state_path,
        &args,
        tokens,
        "promoter_reporter_panel_readiness",
    ) {
        Ok(output) => tool_result_json(output, false),
        Err(err) => tool_result_text(err, "text", true),
    }
}

fn promoter_reporter_panel_materialize_tool_result(
    default_state_path: &str,
    arguments: &Value,
) -> Value {
    let args = arguments.as_object().cloned().unwrap_or_default();
    if let Err(err) = require_confirm_true(&args, "promoter_reporter_panel_materialize") {
        return tool_result_text(err, "text", true);
    }
    let proposal = match optional_json_string_arg(&args, "proposal") {
        Ok(Some(value)) => value,
        Ok(None) => {
            return tool_result_text(
                "MCP argument 'proposal' is required and must be an exact unchanged gentle.promoter_reporter_panel_proposal.v1 object or JSON string"
                    .to_string(),
                "text",
                true,
            );
        }
        Err(err) => return tool_result_text(err, "text", true),
    };
    let approval_digest = match required_string_arg(&args, "approval_digest") {
        Ok(value) => value,
        Err(err) => return tool_result_text(err, "text", true),
    };
    match run_shell_tool_with_optional_persist(
        default_state_path,
        &args,
        vec![
            "promoters".to_string(),
            "panel-materialize".to_string(),
            proposal,
            "--approve".to_string(),
            approval_digest,
        ],
        "promoter_reporter_panel_materialize",
    ) {
        Ok(output) => tool_result_json(output, false),
        Err(err) => tool_result_text(err, "text", true),
    }
}

fn restriction_site_detail_tool_result(default_state_path: &str, arguments: &Value) -> Value {
    let args = arguments.as_object().cloned().unwrap_or_default();
    let seq_id = match required_string_arg(&args, "seq_id") {
        Ok(value) => value,
        Err(err) => return tool_result_text(err, "text", true),
    };
    let cut_pos_1based = match required_usize_arg(&args, "cut_pos_1based") {
        Ok(value) if value > 0 => value,
        Ok(_) => {
            return tool_result_text(
                "MCP argument 'cut_pos_1based' must be >= 1".to_string(),
                "text",
                true,
            );
        }
        Err(err) => return tool_result_text(err, "text", true),
    };
    let enzyme = match optional_string_arg(&args, "enzyme") {
        Ok(value) => value,
        Err(err) => return tool_result_text(err, "text", true),
    };
    let recognition_start_1based = match optional_usize_arg(&args, "recognition_start_1based") {
        Ok(Some(0)) => {
            return tool_result_text(
                "MCP argument 'recognition_start_1based' must be >= 1".to_string(),
                "text",
                true,
            );
        }
        Ok(value) => value,
        Err(err) => return tool_result_text(err, "text", true),
    };
    let recognition_end_1based = match optional_usize_arg(&args, "recognition_end_1based") {
        Ok(Some(0)) => {
            return tool_result_text(
                "MCP argument 'recognition_end_1based' must be >= 1".to_string(),
                "text",
                true,
            );
        }
        Ok(value) => value,
        Err(err) => return tool_result_text(err, "text", true),
    };
    if let (Some(start), Some(end)) = (recognition_start_1based, recognition_end_1based)
        && start > end
    {
        return tool_result_text(
            "MCP argument 'recognition_start_1based' must be <= 'recognition_end_1based'"
                .to_string(),
            "text",
            true,
        );
    }

    let mut tokens = vec![
        "inspect-feature-expert".to_string(),
        seq_id,
        "restriction".to_string(),
        cut_pos_1based.to_string(),
    ];
    append_string_flag(&mut tokens, "--enzyme", enzyme);
    if let Some(value) = recognition_start_1based {
        tokens.push("--start".to_string());
        tokens.push(value.to_string());
    }
    if let Some(value) = recognition_end_1based {
        tokens.push("--end".to_string());
        tokens.push(value.to_string());
    }
    match run_non_mutating_shell_tool(default_state_path, &args, tokens, "restriction_site_detail")
    {
        Ok(output) => tool_result_json(output, false),
        Err(err) => tool_result_text(err, "text", true),
    }
}

fn helper_interpretation_tool_result(arguments: &Value) -> Value {
    let args = arguments.as_object().cloned().unwrap_or_default();
    let helper_id = match required_string_arg(&args, "helper_id") {
        Ok(value) => value,
        Err(err) => return tool_result_text(err, "text", true),
    };
    let catalog_path = match optional_string_arg(&args, "catalog_path") {
        Ok(value) => value,
        Err(err) => return tool_result_text(err, "text", true),
    };
    match GentleEngine::interpret_helper_genome(&helper_id, catalog_path.as_deref()) {
        Ok(interpretation) => tool_result_json(
            json!({
                "query": helper_id,
                "catalog_path": effective_catalog_path(catalog_path.as_deref(), true),
                "interpretation": interpretation,
            }),
            false,
        ),
        Err(err) => tool_result_text(err.to_string(), "text", true),
    }
}

fn run_non_mutating_shell_tool(
    default_state_path: &str,
    args: &Map<String, Value>,
    tokens: Vec<String>,
    tool_name: &str,
) -> Result<Value, String> {
    let state_path = state_path_from_args(default_state_path, args);
    let state = load_state(&state_path)
        .map_err(|err| format!("Could not load state from '{state_path}': {err}"))?;
    let mut engine = GentleEngine::from_state(state);
    engine
        .set_host_project_path(Some(Path::new(&state_path)))
        .map_err(|e| e.to_string())?;
    let command = parse_shell_tokens(&tokens).map_err(|err| {
        format!("Could not parse shared shell command for MCP tool '{tool_name}': {err}")
    })?;
    let run = execute_shell_command_with_options(
        &mut engine,
        &command,
        &ShellExecutionOptions::default(),
    )
    .map_err(|err| {
        format!("Could not execute shared shell command for MCP tool '{tool_name}': {err}")
    })?;
    if run.state_changed {
        return Err(format!(
            "MCP tool '{tool_name}' expected non-mutating shared shell command but state_changed=true"
        ));
    }
    Ok(run.output)
}

fn run_shell_tool_with_optional_persist(
    default_state_path: &str,
    args: &Map<String, Value>,
    tokens: Vec<String>,
    tool_name: &str,
) -> Result<Value, String> {
    let state_path = state_path_from_args(default_state_path, args);
    let state = load_state(&state_path)
        .map_err(|err| format!("Could not load state from '{state_path}': {err}"))?;
    let mut engine = GentleEngine::from_state(state);
    engine
        .set_host_project_path(Some(Path::new(&state_path)))
        .map_err(|e| e.to_string())?;
    let command = parse_shell_tokens(&tokens).map_err(|err| {
        format!("Could not parse shared shell command for MCP tool '{tool_name}': {err}")
    })?;
    let run = execute_shell_command_with_options(
        &mut engine,
        &command,
        &ShellExecutionOptions::default(),
    )
    .map_err(|err| {
        format!("Could not execute shared shell command for MCP tool '{tool_name}': {err}")
    })?;
    if run.state_changed {
        engine
            .state()
            .save_to_path(&state_path)
            .map_err(|err| format!("Could not save state to '{state_path}': {err}"))?;
    }
    Ok(run.output)
}

fn agent_systems_tool_result(default_state_path: &str, arguments: &Value) -> Value {
    let args = arguments.as_object().cloned().unwrap_or_default();
    let catalog_path = match optional_string_arg(&args, "catalog_path") {
        Ok(value) => value,
        Err(err) => return tool_result_text(err, "text", true),
    };
    let mut tokens = vec!["agents".to_string(), "list".to_string()];
    append_string_flag(&mut tokens, "--catalog", catalog_path);
    match run_non_mutating_shell_tool(default_state_path, &args, tokens, "agent_systems") {
        Ok(output) => tool_result_json(output, false),
        Err(err) => tool_result_text(err, "text", true),
    }
}

fn agent_preflight_tool_result(default_state_path: &str, arguments: &Value) -> Value {
    let args = arguments.as_object().cloned().unwrap_or_default();
    let system_id = match required_string_arg(&args, "system_id") {
        Ok(value) => value,
        Err(err) => return tool_result_text(err, "text", true),
    };
    let catalog_path = match optional_string_arg(&args, "catalog_path") {
        Ok(value) => value,
        Err(err) => return tool_result_text(err, "text", true),
    };
    let live = match optional_bool_arg(&args, "live") {
        Ok(value) => value.unwrap_or(false),
        Err(err) => return tool_result_text(err, "text", true),
    };
    let base_url = match optional_string_arg(&args, "base_url") {
        Ok(value) => value,
        Err(err) => return tool_result_text(err, "text", true),
    };
    let model = match optional_string_arg(&args, "model") {
        Ok(value) => value,
        Err(err) => return tool_result_text(err, "text", true),
    };
    let timeout_secs = match optional_u64_arg(&args, "timeout_secs") {
        Ok(value) => value,
        Err(err) => return tool_result_text(err, "text", true),
    };
    let connect_timeout_secs = match optional_u64_arg(&args, "connect_timeout_secs") {
        Ok(value) => value,
        Err(err) => return tool_result_text(err, "text", true),
    };
    let read_timeout_secs = match optional_u64_arg(&args, "read_timeout_secs") {
        Ok(value) => value,
        Err(err) => return tool_result_text(err, "text", true),
    };
    let max_retries = match optional_usize_arg(&args, "max_retries") {
        Ok(value) => value,
        Err(err) => return tool_result_text(err, "text", true),
    };
    let max_response_bytes = match optional_usize_arg(&args, "max_response_bytes") {
        Ok(value) => value,
        Err(err) => return tool_result_text(err, "text", true),
    };
    let mut tokens = vec!["agents".to_string(), "preflight".to_string(), system_id];
    if live {
        tokens.push("--live".to_string());
    }
    append_string_flag(&mut tokens, "--catalog", catalog_path);
    append_string_flag(&mut tokens, "--base-url", base_url);
    append_string_flag(&mut tokens, "--model", model);
    if let Some(value) = timeout_secs {
        tokens.push("--timeout-secs".to_string());
        tokens.push(value.to_string());
    }
    if let Some(value) = connect_timeout_secs {
        tokens.push("--connect-timeout-secs".to_string());
        tokens.push(value.to_string());
    }
    if let Some(value) = read_timeout_secs {
        tokens.push("--read-timeout-secs".to_string());
        tokens.push(value.to_string());
    }
    if let Some(value) = max_retries {
        tokens.push("--max-retries".to_string());
        tokens.push(value.to_string());
    }
    if let Some(value) = max_response_bytes {
        tokens.push("--max-response-bytes".to_string());
        tokens.push(value.to_string());
    }
    match run_non_mutating_shell_tool(default_state_path, &args, tokens, "agent_preflight") {
        Ok(output) => tool_result_json(output, false),
        Err(err) => tool_result_text(err, "text", true),
    }
}

fn agent_models_tool_result(default_state_path: &str, arguments: &Value) -> Value {
    let args = arguments.as_object().cloned().unwrap_or_default();
    let system_id = match required_string_arg(&args, "system_id") {
        Ok(value) => value,
        Err(err) => return tool_result_text(err, "text", true),
    };
    let catalog_path = match optional_string_arg(&args, "catalog_path") {
        Ok(value) => value,
        Err(err) => return tool_result_text(err, "text", true),
    };
    let base_url = match optional_string_arg(&args, "base_url") {
        Ok(value) => value,
        Err(err) => return tool_result_text(err, "text", true),
    };
    let mut tokens = vec![
        "agents".to_string(),
        "discover-models".to_string(),
        system_id,
    ];
    append_string_flag(&mut tokens, "--catalog", catalog_path);
    append_string_flag(&mut tokens, "--base-url", base_url);
    match run_non_mutating_shell_tool(default_state_path, &args, tokens, "agent_models") {
        Ok(output) => tool_result_json(output, false),
        Err(err) => tool_result_text(err, "text", true),
    }
}

fn agent_plan_tool_result(default_state_path: &str, arguments: &Value) -> Value {
    let args = arguments.as_object().cloned().unwrap_or_default();
    let system_id = match required_string_arg(&args, "system_id") {
        Ok(value) => value,
        Err(err) => return tool_result_text(err, "text", true),
    };
    let prompt = match required_string_arg(&args, "prompt") {
        Ok(value) => value,
        Err(err) => return tool_result_text(err, "text", true),
    };
    let catalog_path = match optional_string_arg(&args, "catalog_path") {
        Ok(value) => value,
        Err(err) => return tool_result_text(err, "text", true),
    };
    let base_url = match optional_string_arg(&args, "base_url") {
        Ok(value) => value,
        Err(err) => return tool_result_text(err, "text", true),
    };
    let model = match optional_string_arg(&args, "model") {
        Ok(value) => value,
        Err(err) => return tool_result_text(err, "text", true),
    };
    let timeout_secs = match optional_u64_arg(&args, "timeout_secs") {
        Ok(value) => value,
        Err(err) => return tool_result_text(err, "text", true),
    };
    let connect_timeout_secs = match optional_u64_arg(&args, "connect_timeout_secs") {
        Ok(value) => value,
        Err(err) => return tool_result_text(err, "text", true),
    };
    let read_timeout_secs = match optional_u64_arg(&args, "read_timeout_secs") {
        Ok(value) => value,
        Err(err) => return tool_result_text(err, "text", true),
    };
    let max_retries = match optional_usize_arg(&args, "max_retries") {
        Ok(value) => value,
        Err(err) => return tool_result_text(err, "text", true),
    };
    let max_response_bytes = match optional_usize_arg(&args, "max_response_bytes") {
        Ok(value) => value,
        Err(err) => return tool_result_text(err, "text", true),
    };
    let max_candidates = match optional_usize_arg(&args, "max_candidates") {
        Ok(value) => value,
        Err(err) => return tool_result_text(err, "text", true),
    };
    let include_state_summary = match optional_bool_arg(&args, "include_state_summary") {
        Ok(value) => value.unwrap_or(true),
        Err(err) => return tool_result_text(err, "text", true),
    };
    let allow_mutating_candidates = match optional_bool_arg(&args, "allow_mutating_candidates") {
        Ok(value) => value.unwrap_or(true),
        Err(err) => return tool_result_text(err, "text", true),
    };
    let mut tokens = vec!["agents".to_string(), "plan".to_string(), system_id];
    tokens.push("--prompt".to_string());
    tokens.push(prompt);
    append_string_flag(&mut tokens, "--catalog", catalog_path);
    append_string_flag(&mut tokens, "--base-url", base_url);
    append_string_flag(&mut tokens, "--model", model);
    if let Some(value) = timeout_secs {
        tokens.push("--timeout-secs".to_string());
        tokens.push(value.to_string());
    }
    if let Some(value) = connect_timeout_secs {
        tokens.push("--connect-timeout-secs".to_string());
        tokens.push(value.to_string());
    }
    if let Some(value) = read_timeout_secs {
        tokens.push("--read-timeout-secs".to_string());
        tokens.push(value.to_string());
    }
    if let Some(value) = max_retries {
        tokens.push("--max-retries".to_string());
        tokens.push(value.to_string());
    }
    if let Some(value) = max_response_bytes {
        tokens.push("--max-response-bytes".to_string());
        tokens.push(value.to_string());
    }
    if let Some(value) = max_candidates {
        tokens.push("--max-candidates".to_string());
        tokens.push(value.to_string());
    }
    if !include_state_summary {
        tokens.push("--no-state-summary".to_string());
    }
    if !allow_mutating_candidates {
        tokens.push("--no-mutating-candidates".to_string());
    }
    match run_non_mutating_shell_tool(default_state_path, &args, tokens, "agent_plan") {
        Ok(output) => tool_result_json(output, false),
        Err(err) => tool_result_text(err, "text", true),
    }
}

fn agent_execute_plan_tool_result(default_state_path: &str, arguments: &Value) -> Value {
    let args = arguments.as_object().cloned().unwrap_or_default();
    let candidate_id = match required_string_arg(&args, "candidate_id") {
        Ok(value) => value,
        Err(err) => return tool_result_text(err, "text", true),
    };
    let plan_path = match optional_string_arg(&args, "plan_path") {
        Ok(value) => value,
        Err(err) => return tool_result_text(err, "text", true),
    };
    let plan_payload = match optional_json_string_arg(&args, "plan") {
        Ok(value) => value,
        Err(err) => return tool_result_text(err, "text", true),
    };
    let confirm = match optional_bool_arg(&args, "confirm") {
        Ok(value) => value.unwrap_or(false),
        Err(err) => return tool_result_text(err, "text", true),
    };
    let plan_arg = if let Some(path) = plan_path {
        format!("@{path}")
    } else if let Some(payload) = plan_payload {
        payload
    } else {
        return tool_result_text(
            "agent_execute_plan requires 'plan' or 'plan_path'".to_string(),
            "text",
            true,
        );
    };
    let mut tokens = vec![
        "agents".to_string(),
        "execute-plan".to_string(),
        plan_arg,
        "--candidate-id".to_string(),
        candidate_id,
    ];
    if confirm {
        tokens.push("--confirm".to_string());
    }
    match run_shell_tool_with_optional_persist(
        default_state_path,
        &args,
        tokens,
        "agent_execute_plan",
    ) {
        Ok(output) => tool_result_json(output, false),
        Err(err) => tool_result_text(err, "text", true),
    }
}

fn ui_intents_tool_result(default_state_path: &str, arguments: &Value) -> Value {
    let args = arguments.as_object().cloned().unwrap_or_default();
    match run_non_mutating_shell_tool(
        default_state_path,
        &args,
        vec!["ui".to_string(), "intents".to_string()],
        "ui_intents",
    ) {
        Ok(output) => tool_result_json(output, false),
        Err(err) => tool_result_text(err, "text", true),
    }
}

fn ui_prepared_genomes_tool_result(default_state_path: &str, arguments: &Value) -> Value {
    let args = arguments.as_object().cloned().unwrap_or_default();
    let helper_mode = match optional_bool_arg(&args, "helpers") {
        Ok(value) => value.unwrap_or(false),
        Err(err) => return tool_result_text(err, "text", true),
    };
    let latest = match optional_bool_arg(&args, "latest") {
        Ok(value) => value.unwrap_or(false),
        Err(err) => return tool_result_text(err, "text", true),
    };
    let catalog_path = match optional_string_arg(&args, "catalog_path") {
        Ok(value) => value,
        Err(err) => return tool_result_text(err, "text", true),
    };
    let cache_dir = match optional_string_arg(&args, "cache_dir") {
        Ok(value) => value,
        Err(err) => return tool_result_text(err, "text", true),
    };
    let filter = match optional_string_arg(&args, "filter") {
        Ok(value) => value,
        Err(err) => return tool_result_text(err, "text", true),
    };
    let species = match optional_string_arg(&args, "species") {
        Ok(value) => value,
        Err(err) => return tool_result_text(err, "text", true),
    };
    let mut tokens = vec!["ui".to_string(), "prepared-genomes".to_string()];
    if helper_mode {
        tokens.push("--helpers".to_string());
    }
    append_string_flag(&mut tokens, "--catalog", catalog_path);
    append_string_flag(&mut tokens, "--cache-dir", cache_dir);
    append_string_flag(&mut tokens, "--filter", filter);
    append_string_flag(&mut tokens, "--species", species);
    if latest {
        tokens.push("--latest".to_string());
    }
    match run_non_mutating_shell_tool(default_state_path, &args, tokens, "ui_prepared_genomes") {
        Ok(output) => tool_result_json(output, false),
        Err(err) => tool_result_text(err, "text", true),
    }
}

fn ui_latest_prepared_tool_result(default_state_path: &str, arguments: &Value) -> Value {
    let args = arguments.as_object().cloned().unwrap_or_default();
    let species = match required_string_arg(&args, "species") {
        Ok(value) => value,
        Err(err) => return tool_result_text(err, "text", true),
    };
    let helper_mode = match optional_bool_arg(&args, "helpers") {
        Ok(value) => value.unwrap_or(false),
        Err(err) => return tool_result_text(err, "text", true),
    };
    let catalog_path = match optional_string_arg(&args, "catalog_path") {
        Ok(value) => value,
        Err(err) => return tool_result_text(err, "text", true),
    };
    let cache_dir = match optional_string_arg(&args, "cache_dir") {
        Ok(value) => value,
        Err(err) => return tool_result_text(err, "text", true),
    };
    let mut tokens = vec!["ui".to_string(), "latest-prepared".to_string(), species];
    if helper_mode {
        tokens.push("--helpers".to_string());
    }
    append_string_flag(&mut tokens, "--catalog", catalog_path);
    append_string_flag(&mut tokens, "--cache-dir", cache_dir);
    match run_non_mutating_shell_tool(default_state_path, &args, tokens, "ui_latest_prepared") {
        Ok(output) => tool_result_json(output, false),
        Err(err) => tool_result_text(err, "text", true),
    }
}

fn blast_async_start_tool_result(default_state_path: &str, arguments: &Value) -> Value {
    let args = arguments.as_object().cloned().unwrap_or_default();
    let helper_mode = match optional_bool_arg(&args, "helpers") {
        Ok(value) => value.unwrap_or(false),
        Err(err) => return tool_result_text(err, "text", true),
    };
    let genome_id = match required_string_arg(&args, "genome_id") {
        Ok(value) => value,
        Err(err) => return tool_result_text(err, "text", true),
    };
    let query_sequence = match required_string_arg(&args, "query_sequence") {
        Ok(value) => value,
        Err(err) => return tool_result_text(err, "text", true),
    };
    let max_hits = match optional_usize_arg(&args, "max_hits") {
        Ok(value) => value,
        Err(err) => return tool_result_text(err, "text", true),
    };
    if matches!(max_hits, Some(0)) {
        return tool_result_text(
            "MCP argument 'max_hits' must be >= 1".to_string(),
            "text",
            true,
        );
    }
    let task = match optional_string_arg(&args, "task") {
        Ok(value) => value,
        Err(err) => return tool_result_text(err, "text", true),
    };
    if let Some(task_value) = task.as_deref()
        && !matches!(task_value, "blastn-short" | "blastn")
    {
        return tool_result_text(
            format!(
                "MCP argument 'task' must be 'blastn-short' or 'blastn' (got '{}')",
                task_value
            ),
            "text",
            true,
        );
    }
    let options_json = match optional_json_string_arg(&args, "options_json") {
        Ok(value) => value,
        Err(err) => return tool_result_text(err, "text", true),
    };
    let catalog_path = match optional_string_arg(&args, "catalog_path") {
        Ok(value) => value,
        Err(err) => return tool_result_text(err, "text", true),
    };
    let cache_dir = match optional_string_arg(&args, "cache_dir") {
        Ok(value) => value,
        Err(err) => return tool_result_text(err, "text", true),
    };

    let mut tokens = vec![
        if helper_mode {
            "helpers".to_string()
        } else {
            "genomes".to_string()
        },
        "blast-start".to_string(),
        genome_id,
        query_sequence,
    ];
    if let Some(max_hits) = max_hits {
        tokens.push("--max-hits".to_string());
        tokens.push(max_hits.to_string());
    }
    if let Some(task) = task {
        tokens.push("--task".to_string());
        tokens.push(task);
    }
    if let Some(options_json) = options_json {
        tokens.push("--options-json".to_string());
        tokens.push(options_json);
    }
    append_string_flag(&mut tokens, "--catalog", catalog_path);
    append_string_flag(&mut tokens, "--cache-dir", cache_dir);
    match run_shell_tool_with_optional_persist(
        default_state_path,
        &args,
        tokens,
        "blast_async_start",
    ) {
        Ok(output) => tool_result_json(output, false),
        Err(err) => tool_result_text(err, "text", true),
    }
}

fn blast_async_status_tool_result(default_state_path: &str, arguments: &Value) -> Value {
    let args = arguments.as_object().cloned().unwrap_or_default();
    let helper_mode = match optional_bool_arg(&args, "helpers") {
        Ok(value) => value.unwrap_or(false),
        Err(err) => return tool_result_text(err, "text", true),
    };
    let job_id = match required_string_arg(&args, "job_id") {
        Ok(value) => value,
        Err(err) => return tool_result_text(err, "text", true),
    };
    let with_report = match optional_bool_arg(&args, "with_report") {
        Ok(value) => value.unwrap_or(false),
        Err(err) => return tool_result_text(err, "text", true),
    };
    let mut tokens = vec![
        if helper_mode {
            "helpers".to_string()
        } else {
            "genomes".to_string()
        },
        "blast-status".to_string(),
        job_id,
    ];
    if with_report {
        tokens.push("--with-report".to_string());
    }
    match run_shell_tool_with_optional_persist(
        default_state_path,
        &args,
        tokens,
        "blast_async_status",
    ) {
        Ok(output) => tool_result_json(output, false),
        Err(err) => tool_result_text(err, "text", true),
    }
}

fn blast_async_cancel_tool_result(default_state_path: &str, arguments: &Value) -> Value {
    let args = arguments.as_object().cloned().unwrap_or_default();
    let helper_mode = match optional_bool_arg(&args, "helpers") {
        Ok(value) => value.unwrap_or(false),
        Err(err) => return tool_result_text(err, "text", true),
    };
    let job_id = match required_string_arg(&args, "job_id") {
        Ok(value) => value,
        Err(err) => return tool_result_text(err, "text", true),
    };
    let tokens = vec![
        if helper_mode {
            "helpers".to_string()
        } else {
            "genomes".to_string()
        },
        "blast-cancel".to_string(),
        job_id,
    ];
    match run_shell_tool_with_optional_persist(
        default_state_path,
        &args,
        tokens,
        "blast_async_cancel",
    ) {
        Ok(output) => tool_result_json(output, false),
        Err(err) => tool_result_text(err, "text", true),
    }
}

fn blast_async_list_tool_result(default_state_path: &str, arguments: &Value) -> Value {
    let args = arguments.as_object().cloned().unwrap_or_default();
    let helper_mode = match optional_bool_arg(&args, "helpers") {
        Ok(value) => value.unwrap_or(false),
        Err(err) => return tool_result_text(err, "text", true),
    };
    let tokens = vec![
        if helper_mode {
            "helpers".to_string()
        } else {
            "genomes".to_string()
        },
        "blast-list".to_string(),
    ];
    match run_shell_tool_with_optional_persist(
        default_state_path,
        &args,
        tokens,
        "blast_async_list",
    ) {
        Ok(output) => tool_result_json(output, false),
        Err(err) => tool_result_text(err, "text", true),
    }
}

fn ui_intent_tool_result(default_state_path: &str, arguments: &Value) -> Value {
    let args = arguments.as_object().cloned().unwrap_or_default();
    let action = match required_string_arg(&args, "action") {
        Ok(value) => value.to_ascii_lowercase(),
        Err(err) => return tool_result_text(err, "text", true),
    };
    let action = match UiIntentAction::parse(&action) {
        Some(action) => action.as_str().to_string(),
        None => {
            return tool_result_text(
                format!(
                    "MCP argument 'action' must be 'open', 'focus', or 'close' (got '{action}')"
                ),
                "text",
                true,
            );
        }
    };
    let target = match required_string_arg(&args, "target") {
        Ok(value) => value,
        Err(err) => return tool_result_text(err, "text", true),
    };
    if UiIntentTarget::parse(&target) == Some(UiIntentTarget::SplicingExpert) {
        let seq_id = match required_string_arg(&args, "seq_id") {
            Ok(value) => value,
            Err(err) => return tool_result_text(err, "text", true),
        };
        let feature_id = match required_usize_arg(&args, "feature_id") {
            Ok(value) => value,
            Err(err) => return tool_result_text(err, "text", true),
        };
        let tokens = vec![
            "ui".into(),
            action,
            "splicing-expert".into(),
            seq_id,
            feature_id.to_string(),
        ];
        return match run_non_mutating_shell_tool(default_state_path, &args, tokens, "ui_intent") {
            Ok(output) => tool_result_json(output, false),
            Err(err) => tool_result_text(err, "text", true),
        };
    }
    if target == "sequence-window" {
        let seq_id = match required_string_arg(&args, "seq_id") {
            Ok(value) => value,
            Err(err) => return tool_result_text(err, "text", true),
        };
        let tokens = vec!["ui".to_string(), action, target, seq_id];
        return match run_non_mutating_shell_tool(default_state_path, &args, tokens, "ui_intent") {
            Ok(output) => tool_result_json(output, false),
            Err(err) => tool_result_text(err, "text", true),
        };
    }
    if matches!(
        target.as_str(),
        "recent-project" | "tutorial-project" | "tutorial-guide"
    ) {
        let item_id = match required_string_arg(&args, "item_id") {
            Ok(value) => value,
            Err(err) => return tool_result_text(err, "text", true),
        };
        let tokens = vec!["ui".to_string(), action, target, item_id];
        return match run_non_mutating_shell_tool(default_state_path, &args, tokens, "ui_intent") {
            Ok(output) => tool_result_json(output, false),
            Err(err) => tool_result_text(err, "text", true),
        };
    }
    if target == "configuration" {
        let section = match optional_string_arg(&args, "section") {
            Ok(value) => value,
            Err(err) => return tool_result_text(err, "text", true),
        };
        let mut tokens = vec!["ui".to_string(), action, target];
        if let Some(section) = section {
            tokens.push(section);
        }
        return match run_non_mutating_shell_tool(default_state_path, &args, tokens, "ui_intent") {
            Ok(output) => tool_result_json(output, false),
            Err(err) => tool_result_text(err, "text", true),
        };
    }
    let helper_mode = match optional_bool_arg(&args, "helpers") {
        Ok(value) => value.unwrap_or(false),
        Err(err) => return tool_result_text(err, "text", true),
    };
    let latest = match optional_bool_arg(&args, "latest") {
        Ok(value) => value.unwrap_or(false),
        Err(err) => return tool_result_text(err, "text", true),
    };
    let genome_id = match optional_string_arg(&args, "genome_id") {
        Ok(value) => value,
        Err(err) => return tool_result_text(err, "text", true),
    };
    let catalog_path = match optional_string_arg(&args, "catalog_path") {
        Ok(value) => value,
        Err(err) => return tool_result_text(err, "text", true),
    };
    let cache_dir = match optional_string_arg(&args, "cache_dir") {
        Ok(value) => value,
        Err(err) => return tool_result_text(err, "text", true),
    };
    let filter = match optional_string_arg(&args, "filter") {
        Ok(value) => value,
        Err(err) => return tool_result_text(err, "text", true),
    };
    let species = match optional_string_arg(&args, "species") {
        Ok(value) => value,
        Err(err) => return tool_result_text(err, "text", true),
    };

    let mut tokens = vec!["ui".to_string(), action, target];
    append_string_flag(&mut tokens, "--genome-id", genome_id);
    if helper_mode {
        tokens.push("--helpers".to_string());
    }
    append_string_flag(&mut tokens, "--catalog", catalog_path);
    append_string_flag(&mut tokens, "--cache-dir", cache_dir);
    append_string_flag(&mut tokens, "--filter", filter);
    append_string_flag(&mut tokens, "--species", species);
    if latest {
        tokens.push("--latest".to_string());
    }
    match run_non_mutating_shell_tool(default_state_path, &args, tokens, "ui_intent") {
        Ok(output) => tool_result_json(output, false),
        Err(err) => tool_result_text(err, "text", true),
    }
}

fn gene_isoform_assay_publication_tool_result(arguments: &Value) -> Value {
    let args = arguments.as_object().cloned().unwrap_or_default();
    let confirm = match optional_bool_arg(&args, "confirm") {
        Ok(value) => value.unwrap_or(false),
        Err(error) => return tool_result_text(error, "text", true),
    };
    if !confirm {
        return tool_result_text(
            "gene_isoform_assay_publication requires confirm=true before writing publication artifacts"
                .to_string(),
            "text",
            true,
        );
    }
    let request_path = match required_string_arg(&args, "request_path") {
        Ok(value) => value,
        Err(error) => return tool_result_text(error, "text", true),
    };
    let output_directory = match required_string_arg(&args, "output_directory") {
        Ok(value) => value,
        Err(error) => return tool_result_text(error, "text", true),
    };
    let profile = match optional_string_arg(&args, "profile") {
        Ok(value) => value,
        Err(error) => return tool_result_text(error, "text", true),
    };
    let block_ids = match optional_string_array_arg(&args, "blocks") {
        Ok(value) => value,
        Err(error) => return tool_result_text(error, "text", true),
    };
    let generate_pdf = match optional_bool_arg(&args, "pdf") {
        Ok(value) => value.unwrap_or(false),
        Err(error) => return tool_result_text(error, "text", true),
    };
    match generate_gene_isoform_assay_publication(
        Path::new(&request_path),
        Path::new(&output_directory),
        profile.as_deref(),
        &block_ids,
        generate_pdf,
    ) {
        Ok(report) => match serde_json::to_value(report) {
            Ok(value) => tool_result_json(value, false),
            Err(error) => tool_result_text(
                format!("Could not serialize publication projection receipt: {error}"),
                "text",
                true,
            ),
        },
        Err(error) => tool_result_text(error, "text", true),
    }
}

fn op_tool_result(default_state_path: &str, arguments: &Value) -> Value {
    let args = arguments.as_object().cloned().unwrap_or_default();
    if let Err(err) = require_confirm_true(&args, "op") {
        return tool_result_text(err, "text", true);
    }
    let state_path = state_path_from_args(default_state_path, &args);
    let Some(raw_operation) = args.get("operation").or_else(|| args.get("op")) else {
        return tool_result_text(
            "op requires an 'operation' argument (or alias 'op')".to_string(),
            "text",
            true,
        );
    };
    let operation = match serde_json::from_value::<Operation>(raw_operation.clone()) {
        Ok(op) => op,
        Err(err) => {
            return tool_result_text(
                format!("Could not parse operation payload: {err}"),
                "text",
                true,
            );
        }
    };
    // Named file-only operations have no project effects; a missing state file
    // remains missing. Keep the generic op confirmation gate unchanged.
    let lifecycle = LifecycleRequest::Operation(&operation);
    let preserves_state_file = lifecycle.preserves_project_content()
        || matches!(
            &operation,
            Operation::EvaluateGenomeEditIntent { .. }
                | Operation::CompareRtPrimerCandidates { .. }
                | Operation::RedesignRtPrimers { .. }
                | Operation::CompareCdnaAlleles { .. }
                | Operation::DeriveCodingTranscriptModels { .. }
                | Operation::InterpretCdnaAlleles { .. }
                | Operation::AssessRtPrimerCandidates { .. }
                | Operation::ValidateRnaPrimerPanel { .. }
                | Operation::TracePrimerReads { .. }
                | Operation::PreparePrimerPayloadAlignmentQueries { .. }
                | Operation::SummarizePrimerPayloadAlignments { .. }
                | Operation::InspectPrimerPayloadJunctions { .. }
                | Operation::InspectPrimerPayload { .. }
                | Operation::CancelPrimerPayload { .. }
                | Operation::InspectPrimerTrace { .. }
                | Operation::CancelPrimerTrace { .. }
        );
    let state = match load_state(&state_path) {
        Ok(state) => state,
        Err(err) => {
            return tool_result_text(
                format!("Could not load state from '{state_path}': {err}"),
                "text",
                true,
            );
        }
    };
    let mut engine = GentleEngine::from_state_for(state, lifecycle);
    if let Err(error) = engine.set_host_project_path(Some(Path::new(&state_path))) {
        return tool_result_json(json!({"state_path":state_path,"error":error}), true);
    }
    let result = match engine.apply(operation) {
        Ok(result) => result,
        Err(err) => {
            return tool_result_json(json!({ "state_path": state_path, "error": err }), true);
        }
    };
    if !preserves_state_file {
        if let Err(err) = engine.state().save_to_path(&state_path) {
            return tool_result_json(json!({ "state_path": state_path, "error": err }), true);
        }
    }
    // Transport only: large populations remain in the engine-owned report, not the model response.
    if let Some(report) = result.observed_sam_structures.as_deref() {
        return match GentleEngine::observed_sam_result_binding(&report.request, report) {
            Ok(binding) => tool_result_json(
                json!({"schema":"gentle.command_observed_sam_result.v1","state_path":state_path,
                    "observed_sam_result":binding,"gene_resolutions":report.gene_resolutions,
                    "full_output_retained_in_report":true}), false,
            ),
            Err(error) => tool_result_json(json!({"state_path":state_path,"error":error}), true),
        };
    }
    if let Some(report) = result.observed_splice_junctions.as_deref() {
        return match GentleEngine::observed_splice_junction_result_binding(&report.request, report)
        {
            Ok(binding) => tool_result_json(
                json!({"schema":"gentle.command_observed_junction_result.v1","state_path":state_path,"observed_junctions_result":binding,"full_output_retained_in_report":true}),
                false,
            ),
            Err(error) => tool_result_json(json!({"state_path":state_path,"error":error}), true),
        };
    }
    if let Some(prepared) = result.observed_transcript_annotation.as_deref() {
        return match GentleEngine::observed_transcript_annotation_result_binding(
            &prepared.report.request,
            prepared,
        ) {
            Ok(binding) => tool_result_json(
                json!({"schema":"gentle.command_observed_annotation_result.v1",
                "state_path":state_path,"observed_annotation_result":binding,"full_output_retained_in_report":true}),
                false,
            ),
            Err(error) => tool_result_json(json!({"state_path":state_path,"error":error}), true),
        };
    }
    if let Some(report) = result.observed_transcript_structures.as_deref() {
        return match GentleEngine::observed_transcript_structures_result_binding(
            &report.request,
            report,
        ) {
            Ok(binding) => tool_result_json(
                json!({"schema":"gentle.command_observed_structures_result.v1","state_path":state_path,"observed_structures_result":binding,"full_output_retained_in_report":true}),
                false,
            ),
            Err(error) => tool_result_json(json!({"state_path":state_path,"error":error}), true),
        };
    }
    let payload_binding = if let Some(report) = result.primer_payload_queries.as_deref() {
        Some(GentleEngine::primer_payload_query_result_binding(
            &report.request,
            report,
        ))
    } else {
        result.primer_payload_alignments.as_deref().map(|report| {
            GentleEngine::primer_payload_alignment_result_binding(&report.request, report)
        })
    };
    if let Some(binding) = payload_binding {
        return match binding {
            Ok(binding) => tool_result_json(
                json!({"schema":"gentle.command_primer_payload_result.v1","state_path":state_path,"primer_payload_result":binding,"full_output_retained_in_report":true}),
                false,
            ),
            Err(error) => tool_result_json(json!({"state_path":state_path,"error":error}), true),
        };
    }
    tool_result_json(
        json!({
            "state_path": state_path,
            "result": result,
            "state_summary": engine.summarize_state(),
        }),
        false,
    )
}

fn workflow_tool_result(default_state_path: &str, arguments: &Value) -> Value {
    let args = arguments.as_object().cloned().unwrap_or_default();
    if let Err(err) = require_confirm_true(&args, "workflow") {
        return tool_result_text(err, "text", true);
    }
    let state_path = state_path_from_args(default_state_path, &args);
    let Some(raw_workflow) = args.get("workflow").or_else(|| args.get("wf")) else {
        return tool_result_text(
            "workflow requires a 'workflow' argument (or alias 'wf')".to_string(),
            "text",
            true,
        );
    };
    let workflow = match serde_json::from_value::<Workflow>(raw_workflow.clone()) {
        Ok(wf) => wf,
        Err(err) => {
            return tool_result_text(
                format!("Could not parse workflow payload: {err}"),
                "text",
                true,
            );
        }
    };
    let state = match load_state(&state_path) {
        Ok(state) => state,
        Err(err) => {
            return tool_result_text(
                format!("Could not load state from '{state_path}': {err}"),
                "text",
                true,
            );
        }
    };
    let lifecycle = LifecycleRequest::Workflow(&workflow);
    let preserves_state_file = lifecycle.preserves_project_content();
    let mut engine = GentleEngine::from_state_for(state, lifecycle);
    if let Err(error) = engine.set_host_project_path(Some(Path::new(&state_path))) {
        return tool_result_json(json!({"state_path":state_path,"error":error}), true);
    }
    let results = match engine.apply_workflow(workflow) {
        Ok(results) => results,
        Err(err) => {
            return tool_result_json(json!({ "state_path": state_path, "error": err }), true);
        }
    };
    if !preserves_state_file {
        if let Err(err) = engine.state().save_to_path(&state_path) {
            return tool_result_json(json!({ "state_path": state_path, "error": err }), true);
        }
    }
    tool_result_json(
        json!({
            "state_path": state_path,
            "result_count": results.len(),
            "results": results,
            "state_summary": engine.summarize_state(),
        }),
        false,
    )
}

fn tool_call_result(default_state_path: &str, params: ToolCallParams) -> Value {
    match params.name.trim() {
        "primers_preflight"
        | "primer_reports"
        | "transcript_assay_specificity_plan"
        | "transcript_assay_specificity_finalize"
        | "primer_specificity_multi_handoff"
        | "primer_specificity_multi_import"
        | "primer_specificity_multi_show"
        | "primer_specificity_multi_list"
        | "transcript_assay_specificity_multi_handoff"
        | "transcript_assay_specificity_multi_import"
        | "transcript_assay_specificity_multi_show"
        | "transcript_assay_specificity_multi_list"
        | "transcript_assay_specificity_matrix" => {
            primer_tools::call(default_state_path, params.name.trim(), &params.arguments)
        }
        "capabilities" => tool_result_json(json!(GentleEngine::capabilities()), false),
        "state_summary" => {
            let args = params.arguments.as_object().cloned().unwrap_or_default();
            let state_path = state_path_from_args(default_state_path, &args);
            match load_state(&state_path) {
                Ok(state) => {
                    let engine = GentleEngine::from_state(state);
                    tool_result_json(json!(engine.summarize_state()), false)
                }
                Err(err) => tool_result_text(
                    format!("Could not load state from '{state_path}': {err}"),
                    "text",
                    true,
                ),
            }
        }
        "runtime_status" => {
            let args = params.arguments.as_object().cloned().unwrap_or_default();
            if args.keys().any(|key| key != "state_path") {
                tool_result_text(
                    "runtime_status accepts only state_path".to_string(),
                    "text",
                    true,
                )
            } else {
                let state_path = state_path_from_args(default_state_path, &args);
                match load_state(&state_path) {
                    Ok(state) => {
                        let mut engine = GentleEngine::from_state(state);
                        match runtime_status_payload_with_observed_activities(
                            &mut engine,
                            RuntimeStatusTrigger::Mcp,
                        ) {
                            Ok((output, state_changed)) => {
                                if state_changed {
                                    if let Err(err) = engine.state().save_to_path(&state_path) {
                                        return tool_result_json(
                                            json!({ "state_path": state_path, "error": err }),
                                            true,
                                        );
                                    }
                                }
                                tool_result_json(output, false)
                            }
                            Err(err) => tool_result_text(
                                format!("Could not inspect runtime status: {err}"),
                                "text",
                                true,
                            ),
                        }
                    }
                    Err(err) => tool_result_text(
                        format!("Could not load state from '{state_path}': {err}"),
                        "text",
                        true,
                    ),
                }
            }
        }
        "restriction_site_detail" => {
            restriction_site_detail_tool_result(default_state_path, &params.arguments)
        }
        "exon_skip_plan" => exon_skip_plan_tool_result(default_state_path, &params.arguments),
        "exon_skip_materialize" => {
            exon_skip_materialize_tool_result(default_state_path, &params.arguments)
        }
        "transcript_assay_feasibility" => {
            transcript_assay_feasibility_tool_result(default_state_path, &params.arguments)
        }
        "promoter_reporter_panel_plan" => {
            promoter_reporter_panel_plan_tool_result(default_state_path, &params.arguments)
        }
        "promoter_reporter_panel_readiness" => {
            promoter_reporter_panel_readiness_tool_result(default_state_path, &params.arguments)
        }
        "promoter_reporter_panel_materialize" => {
            promoter_reporter_panel_materialize_tool_result(default_state_path, &params.arguments)
        }
        "agent_systems" => agent_systems_tool_result(default_state_path, &params.arguments),
        "protein_expression_handoff" => {
            protein_expression::call(default_state_path, &params.arguments)
        }
        "agent_preflight" => agent_preflight_tool_result(default_state_path, &params.arguments),
        "agent_models" => agent_models_tool_result(default_state_path, &params.arguments),
        "agent_plan" => agent_plan_tool_result(default_state_path, &params.arguments),
        "agent_execute_plan" => {
            agent_execute_plan_tool_result(default_state_path, &params.arguments)
        }
        "reference_catalog_entries" => catalog_entries_tool_result(&params.arguments, false),
        "helper_catalog_entries" => catalog_entries_tool_result(&params.arguments, true),
        "helper_semantics_vocabulary" => helper_semantics_vocabulary_tool_result(&params.arguments),
        "host_profile_catalog_entries" => {
            host_profile_catalog_entries_tool_result(&params.arguments)
        }
        "ensembl_installable_genomes" => ensembl_installable_genomes_tool_result(&params.arguments),
        "construct_reasoning_graphs" => {
            construct_reasoning_graphs_tool_result(default_state_path, &params.arguments)
        }
        "construct_reasoning_graph" => {
            construct_reasoning_graph_tool_result(default_state_path, &params.arguments)
        }
        "construct_reasoning_inspection_actions" => {
            construct_reasoning_inspection_actions_tool_result(
                default_state_path,
                &params.arguments,
            )
        }
        "construct_reasoning_run_inspection_action" => {
            construct_reasoning_run_inspection_action_tool_result(
                default_state_path,
                &params.arguments,
            )
        }
        "construct_reasoning_set_annotation_status" => {
            construct_reasoning_set_annotation_status_tool_result(
                default_state_path,
                &params.arguments,
            )
        }
        "construct_reasoning_write_annotation" => {
            construct_reasoning_write_annotation_tool_result(default_state_path, &params.arguments)
        }
        "helper_interpretation" => helper_interpretation_tool_result(&params.arguments),
        "gene_isoform_assay_publication" => {
            gene_isoform_assay_publication_tool_result(&params.arguments)
        }
        "op" => op_tool_result(default_state_path, &params.arguments),
        "workflow" => workflow_tool_result(default_state_path, &params.arguments),
        "help" => help_tool_result(&params.arguments),
        "ui_intents" => ui_intents_tool_result(default_state_path, &params.arguments),
        "ui_intent" => ui_intent_tool_result(default_state_path, &params.arguments),
        "ui_prepared_genomes" => {
            ui_prepared_genomes_tool_result(default_state_path, &params.arguments)
        }
        "ui_latest_prepared" => {
            ui_latest_prepared_tool_result(default_state_path, &params.arguments)
        }
        "blast_async_start" => blast_async_start_tool_result(default_state_path, &params.arguments),
        "blast_async_status" => {
            blast_async_status_tool_result(default_state_path, &params.arguments)
        }
        "blast_async_cancel" => {
            blast_async_cancel_tool_result(default_state_path, &params.arguments)
        }
        "blast_async_list" => blast_async_list_tool_result(default_state_path, &params.arguments),
        other => tool_result_text(format!("Unknown MCP tool '{other}'"), "text", true),
    }
}

fn write_response<W: Write>(writer: &mut W, value: Value) -> Result<DispatchOutcome, String> {
    write_framed_json(writer, &value)?;
    Ok(DispatchOutcome::Response)
}

fn handle_message<W: Write>(
    default_state_path: &str,
    message: &Value,
    writer: &mut W,
) -> Result<DispatchOutcome, String> {
    let Some(obj) = message.as_object() else {
        return write_response(
            writer,
            jsonrpc_error(None, -32600, "Invalid Request: expected JSON object", None),
        );
    };
    let id = obj.get("id").cloned();
    let Some(method) = obj.get("method").and_then(Value::as_str) else {
        return write_response(
            writer,
            jsonrpc_error(
                id,
                -32600,
                "Invalid Request: missing method field",
                Some(message.clone()),
            ),
        );
    };

    match method {
        "initialize" => {
            let Some(id) = id else {
                return write_response(
                    writer,
                    jsonrpc_error(
                        None,
                        -32600,
                        "Invalid Request: initialize requires id",
                        None,
                    ),
                );
            };
            let result = json!({
                "protocolVersion": MCP_PROTOCOL_VERSION,
                "capabilities": {
                    "tools": {
                        "listChanged": false
                    }
                },
                "serverInfo": {
                    "name": SERVER_NAME,
                    "title": SERVER_TITLE,
                    "version": about::GENTLE_DISPLAY_VERSION
                }
            });
            write_response(writer, jsonrpc_response(id, result))
        }
        "notifications/initialized" => Ok(DispatchOutcome::NoResponse),
        "ping" => {
            if let Some(id) = id {
                write_response(writer, jsonrpc_response(id, json!({})))
            } else {
                Ok(DispatchOutcome::NoResponse)
            }
        }
        "tools/list" => {
            let Some(id) = id else {
                return Ok(DispatchOutcome::NoResponse);
            };
            write_response(
                writer,
                jsonrpc_response(id, json!({ "tools": tool_list() })),
            )
        }
        "tools/call" => {
            let Some(id) = id else {
                return Ok(DispatchOutcome::NoResponse);
            };
            let params = obj.get("params").cloned().unwrap_or_else(|| json!({}));
            let call = match serde_json::from_value::<ToolCallParams>(params) {
                Ok(call) => call,
                Err(err) => {
                    return write_response(
                        writer,
                        jsonrpc_error(
                            Some(id),
                            -32602,
                            "Invalid params for tools/call",
                            Some(json!({ "details": err.to_string() })),
                        ),
                    );
                }
            };
            if !call.arguments.is_object() {
                return write_response(
                    writer,
                    jsonrpc_error(
                        Some(id),
                        -32602,
                        "Invalid params for tools/call",
                        Some(json!({
                            "details": "tools/call arguments must be a JSON object"
                        })),
                    ),
                );
            }
            let result = tool_call_result(default_state_path, call);
            write_response(writer, jsonrpc_response(id, result))
        }
        "shutdown" => {
            if let Some(id) = id {
                write_response(writer, jsonrpc_response(id, json!({})))
            } else {
                Ok(DispatchOutcome::NoResponse)
            }
        }
        "exit" => Ok(DispatchOutcome::Exit),
        _ => {
            if id.is_none() {
                return Ok(DispatchOutcome::NoResponse);
            }
            write_response(
                writer,
                jsonrpc_error(id, -32601, &format!("Method '{method}' not found"), None),
            )
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{
        dna_sequence::DNAsequence,
        engine::{
            AdapterCaptureProtectionMode, AdapterCaptureStyle, AdapterRestrictionCapturePlan,
            ConstructObjective, UniprotLinkedTranscriptInventory,
            UniprotLinkedTranscriptInventoryLink, UniprotLinkedTranscriptInventoryRequest,
            construct_reasoning_action_dotplot_request,
        },
        engine_shell::{execute_shell_command, parse_shell_tokens},
        genomes::GenomeCatalog,
        test_support::{
            primer_specificity_import_adapter_fixture, transcript_assay_panel_adapter_fixture,
        },
    };
    use std::{fs, io::Cursor, path::Path, thread, time::Duration};
    use tempfile::tempdir;

    #[test]
    fn candidate_store_unresolved_mcp_errors_disclose_transient_and_external_effects() {
        let error = EngineError::invalid_input("candidate_store_unavailable: synthetic");
        let result = tool_result_json(json!({"error":error}), true);
        assert_eq!(result["isError"], true);
        assert!(
            result["structuredContent"]["error"]["cause_chain"]
                .as_array()
                .unwrap()
                .iter()
                .any(|cause| cause
                    .as_str()
                    .is_some_and(|text| text.contains("not rolled back")))
        );
        assert!(
            result["content"][0]["text"]
                .as_str()
                .unwrap()
                .contains("transient engine")
        );
        let text = tool_result_text(
            "candidate_store_unavailable: synthetic".into(),
            "text",
            true,
        );
        assert!(
            text["content"][0]["text"]
                .as_str()
                .unwrap()
                .contains("discarded when the invocation ends")
        );
        let healthy = tool_result_json(json!({"result":"unchanged"}), false);
        assert_eq!(healthy["structuredContent"], json!({"result":"unchanged"}));
    }

    fn normalize_construct_reasoning_status_output(
        mut value: serde_json::Value,
    ) -> serde_json::Value {
        if let Some(graph) = value
            .get_mut("graph")
            .and_then(serde_json::Value::as_object_mut)
        {
            graph.remove("generated_at_unix_ms");
        }
        value
    }

    fn frame(value: &Value) -> Vec<u8> {
        let body = serde_json::to_vec(value).expect("serialize test message");
        let mut bytes = format!("Content-Length: {}\r\n\r\n", body.len()).into_bytes();
        bytes.extend(body);
        bytes
    }

    fn frame_with_raw_body(body: &[u8], declared_len: usize) -> Vec<u8> {
        let mut bytes = format!("Content-Length: {}\r\n\r\n", declared_len).into_bytes();
        bytes.extend(body);
        bytes
    }

    fn read_response_body(buffer: &[u8]) -> Value {
        let text = String::from_utf8(buffer.to_vec()).expect("utf8 response");
        let marker = "\r\n\r\n";
        let idx = text.find(marker).expect("response header separator");
        let body = &text[idx + marker.len()..];
        serde_json::from_str(body).expect("response body json")
    }

    fn run_single(default_state_path: &str, request: Value) -> Value {
        let mut reader = Cursor::new(frame(&request));
        let mut writer = Vec::<u8>::new();
        run_server_loop(default_state_path, &mut reader, &mut writer).expect("server loop");
        read_response_body(&writer)
    }

    fn run_tool(default_state_path: &str, name: &str, arguments: Value) -> Value {
        run_single(
            default_state_path,
            json!({
                "jsonrpc": "2.0",
                "id": 88,
                "method": "tools/call",
                "params": {
                    "name": name,
                    "arguments": arguments
                }
            }),
        )
    }

    #[test]
    fn alignment_adapter_parity_mcp_op() {
        let dir = tempfile::tempdir().unwrap();
        let project = dir.path().join("untouched project.json");
        let path = project.to_str().unwrap();
        for (operation, expected) in crate::test_support::alignment_parity_cases() {
            let denied = run_tool(path, "op", json!({"operation": operation}));
            assert_eq!(denied["result"]["isError"], true);
            let run = || run_tool(path, "op", json!({"operation": operation, "confirm": true}));
            let out = run();
            assert_eq!(out["result"]["structuredContent"]["result"]["sequence_alignment"], expected);
            assert!(!project.exists());
            // Deliberately noncanonical bytes also detect a load-and-resave.
            ProjectState::default().save_to_path(path).unwrap();
            let mut original = fs::read(&project).unwrap();
            original.push(b' ');
            fs::write(&project, &original).unwrap();
            assert_eq!(run()["result"]["structuredContent"]["result"]["sequence_alignment"], expected);
            assert_eq!(fs::read(&project).unwrap(), original);
            fs::remove_file(&project).unwrap();
        }
    }

    fn run_shared_ui_command(tokens: Vec<String>) -> Value {
        let command = parse_shell_tokens(&tokens).expect("parse shared ui command");
        let mut engine = GentleEngine::new();
        let run = execute_shell_command(&mut engine, &command).expect("execute shared ui command");
        assert!(!run.state_changed, "ui commands must be non-mutating");
        run.output
    }

    fn run_shared_shell_command(tokens: Vec<String>) -> Value {
        let command = parse_shell_tokens(&tokens).expect("parse shared shell command");
        let mut engine = GentleEngine::new();
        let run =
            execute_shell_command(&mut engine, &command).expect("execute shared shell command");
        run.output
    }

    fn write_reference_catalog_fixture(dir: &Path) -> String {
        let human_fasta = dir.join("human.fa");
        let human_gtf = dir.join("human.gtf");
        let yeast_fasta = dir.join("yeast.fa");
        let yeast_gtf = dir.join("yeast.gtf");
        fs::write(&human_fasta, ">chr1\nACGTACGT\n").expect("write human fasta");
        fs::write(
            &human_gtf,
            "chr1\tsrc\tgene\t1\t8\t.\t+\t.\tgene_id \"HUMAN1\"; gene_name \"TP53\";\n",
        )
        .expect("write human gtf");
        fs::write(&yeast_fasta, ">chrI\nACGT\n").expect("write yeast fasta");
        fs::write(
            &yeast_gtf,
            "chrI\tsrc\tgene\t1\t4\t.\t+\t.\tgene_id \"YEAST1\"; gene_name \"CDC28\";\n",
        )
        .expect("write yeast gtf");

        let catalog_path = dir.join("reference_catalog.json");
        fs::write(
            &catalog_path,
            format!(
                r#"{{
  "Human GRCh38 Demo": {{
    "sequence_local": {},
    "annotations_local": {},
    "species": "Homo sapiens",
    "summary": "Human demonstration genome"
  }},
  "Yeast R64 Demo": {{
    "sequence_local": {},
    "annotations_local": {},
    "species": "Saccharomyces cerevisiae",
    "summary": "Yeast demonstration genome"
  }}
}}"#,
                serde_json::json!(human_fasta),
                serde_json::json!(human_gtf),
                serde_json::json!(yeast_fasta),
                serde_json::json!(yeast_gtf)
            ),
        )
        .expect("write reference catalog");
        catalog_path.to_string_lossy().to_string()
    }

    fn write_helper_catalog_fixture(dir: &Path) -> String {
        let catalog_path = dir.join("helper_catalog.json");
        fs::write(
            &catalog_path,
            r#"{
  "pGEX_like_vector": {
    "sequence_remote": "https://example.invalid/pgex.fa.gz",
    "annotations_remote": "https://example.invalid/pgex.gb.gz",
    "summary": "GST fusion vector with Factor Xa cleavage site",
    "aliases": ["pGEX"],
    "helper_kind": "plasmid_vector",
    "host_system": "Escherichia coli",
    "search_terms": ["factor xa", "affinity purification"],
    "semantics": {
      "schema": "gentle.helper_semantics.v1",
      "affordances": ["bacterial_expression", "protease_tag_removal"],
      "constraints": ["reading_frame_must_be_preserved"],
      "components": [
        {
          "id": "gst",
          "kind": "fusion_tag",
          "label": "GST"
        },
        {
          "id": "mcs",
          "kind": "cloning_site",
          "label": "MCS"
        }
      ]
    }
  },
  "neutral_backbone": {
    "sequence_remote": "https://example.invalid/neutral.fa.gz",
    "annotations_remote": "https://example.invalid/neutral.gb.gz",
    "summary": "Simple backbone"
  }
}"#,
        )
        .expect("write helper catalog");
        catalog_path.to_string_lossy().to_string()
    }

    fn write_host_profile_catalog_fixture(dir: &Path) -> String {
        let catalog_path = dir.join("host_profiles.json");
        fs::write(
            &catalog_path,
            r#"{
  "schema": "gentle.host_profile_catalog.v1",
  "profiles": [
    {
      "profile_id": "ecoli_dh5alpha",
      "species": "Escherichia coli",
      "strain": "DH5alpha",
      "aliases": ["DH5α"],
      "genotype_tags": ["hsdR17", "deoR", "relA1"],
      "phenotype_tags": ["cloning_host", "large_insert_friendly"],
      "notes": ["Routine cloning host with deoR-associated large-insert friendliness."],
      "source_notes": ["Synthetic test fixture"]
    },
    {
      "profile_id": "ecoli_k12_restriction_positive",
      "species": "Escherichia coli",
      "strain": "K-12 restriction-positive background",
      "aliases": ["E. coli K-12"],
      "genotype_tags": ["hsdR+", "hsdM+"],
      "phenotype_tags": ["type_i_restriction_barrier"],
      "notes": ["Restriction-positive route review host."],
      "source_notes": ["Synthetic test fixture"]
    }
  ]
}"#,
        )
        .expect("write host profile catalog");
        catalog_path.to_string_lossy().to_string()
    }

    fn exon_skip_mcp_test_sequence() -> DNAsequence {
        let mut dna = DNAsequence::from_sequence("CCCAAAATGAAAGCCAAATAA").expect("valid DNA");
        let transcript_location = gb_io::seq::Location::Join(vec![
            gb_io::seq::Location::simple_range(0, 3),
            gb_io::seq::Location::simple_range(6, 9),
            gb_io::seq::Location::simple_range(12, 15),
            gb_io::seq::Location::simple_range(18, 21),
        ]);
        let cds_location = gb_io::seq::Location::Join(vec![
            gb_io::seq::Location::simple_range(6, 9),
            gb_io::seq::Location::simple_range(12, 15),
            gb_io::seq::Location::simple_range(18, 21),
        ]);
        dna.features_mut().push(gb_io::seq::Feature {
            kind: "mRNA".into(),
            location: transcript_location.clone(),
            qualifiers: vec![
                ("gene".into(), Some("toy".to_string())),
                ("transcript_id".into(), Some("TX_TOY".to_string())),
                ("label".into(), Some("TX_TOY".to_string())),
            ],
        });
        dna.features_mut().push(gb_io::seq::Feature {
            kind: "CDS".into(),
            location: cds_location,
            qualifiers: vec![
                ("gene".into(), Some("toy".to_string())),
                ("product".into(), Some("toy protein".to_string())),
            ],
        });
        dna
    }

    fn write_exon_skip_mcp_state(path: &Path) -> String {
        let mut state = ProjectState::default();
        state
            .sequences
            .insert("exon_skip_mcp".to_string(), exon_skip_mcp_test_sequence());
        let state_path = path.to_string_lossy().to_string();
        state
            .save_to_path(&state_path)
            .expect("save exon-skip state");
        state_path
    }

    fn write_transcript_assay_feasibility_mcp_state(path: &Path) -> String {
        let first = "ATGCCGTAGCTTACGAT";
        let middle = "GATCGTACCGATGCTAGCTAGGATCCGATCGTACGATCCGTTACGATGCTAGC";
        let terminal = "GCTAACGATCCGATGCTAACGTCGATCGTAGCTAACCGATGCTAGCTTACCG";
        let spacer = "N".repeat(20);
        let middle_start = first.len() + spacer.len();
        let middle_end = middle_start + middle.len();
        let terminal_start = middle_end + spacer.len();
        let terminal_end = terminal_start + terminal.len();
        let mut dna =
            DNAsequence::from_sequence(&format!("{first}{spacer}{middle}{spacer}{terminal}"))
                .expect("valid endpoint DNA");
        dna.features_mut().push(gb_io::seq::Feature {
            kind: "mRNA".into(),
            location: gb_io::seq::Location::Join(vec![
                gb_io::seq::Location::simple_range(0, first.len() as i64),
                gb_io::seq::Location::simple_range(middle_start as i64, middle_end as i64),
                gb_io::seq::Location::simple_range(terminal_start as i64, terminal_end as i64),
            ]),
            qualifiers: vec![
                ("gene".into(), Some("MCPEND".to_string())),
                ("transcript_id".into(), Some("TX_MCP_END".to_string())),
            ],
        });
        let mut state = ProjectState::default();
        state.sequences.insert("mcp_endpoint".to_string(), dna);
        let state_path = path.to_string_lossy().to_string();
        state
            .save_to_path(&state_path)
            .expect("save endpoint feasibility state");
        state_path
    }

    #[test]
    fn read_framed_json_rejects_oversized_content_length() {
        let oversized = MAX_MCP_CONTENT_LENGTH_BYTES + 1;
        let mut reader = Cursor::new(frame_with_raw_body(br#"{}"#, oversized));
        let mut writer = Vec::<u8>::new();
        let err = run_server_loop(DEFAULT_MCP_STATE_PATH, &mut reader, &mut writer)
            .expect_err("oversized frame must be rejected");
        assert!(err.contains("exceeds maximum allowed"));
    }

    #[test]
    fn read_framed_json_rejects_duplicate_content_length_header() {
        let body = br#"{}"#;
        let raw = format!(
            "Content-Length: {}\r\nContent-Length: {}\r\n\r\n{}",
            body.len(),
            body.len(),
            String::from_utf8_lossy(body)
        );
        let mut reader = Cursor::new(raw.into_bytes());
        let mut writer = Vec::<u8>::new();
        let err = run_server_loop(DEFAULT_MCP_STATE_PATH, &mut reader, &mut writer)
            .expect_err("duplicate content-length header must be rejected");
        assert!(err.contains("Duplicate Content-Length header"));
    }

    #[test]
    fn read_framed_json_rejects_excessive_json_nesting_depth() {
        let mut nested = json!(null);
        for _ in 0..=MAX_MCP_JSON_DEPTH {
            nested = json!({ "x": nested });
        }
        let body = serde_json::to_vec(&nested).expect("serialize nested payload");
        let mut reader = Cursor::new(frame_with_raw_body(&body, body.len()));
        let mut writer = Vec::<u8>::new();
        let err = run_server_loop(DEFAULT_MCP_STATE_PATH, &mut reader, &mut writer)
            .expect_err("excessively nested payload must be rejected");
        assert!(err.contains("maximum nesting depth"));
    }

    #[test]
    fn initialize_and_tools_list_roundtrip() {
        let init = json!({
            "jsonrpc": "2.0",
            "id": 1,
            "method": "initialize",
            "params": {
                "protocolVersion": MCP_PROTOCOL_VERSION
            }
        });
        let list = json!({
            "jsonrpc": "2.0",
            "id": 2,
            "method": "tools/list",
            "params": {}
        });
        let mut input = frame(&init);
        input.extend(frame(&list));
        let mut reader = Cursor::new(input);
        let mut writer = Vec::<u8>::new();

        run_server_loop(DEFAULT_MCP_STATE_PATH, &mut reader, &mut writer).expect("server loop");

        let output = String::from_utf8(writer).expect("utf8 output");
        let parts = output
            .split("Content-Length:")
            .filter(|part| !part.trim().is_empty())
            .collect::<Vec<_>>();
        assert_eq!(parts.len(), 2);
    }

    #[test]
    fn promoter_reporter_panel_tools_expose_shared_routes_and_exact_approval_gate() {
        let tools = tool_list();
        let tools = tools.as_array().expect("tools array");
        let plan = tools
            .iter()
            .find(|tool| tool["name"].as_str() == Some("promoter_reporter_panel_plan"))
            .expect("promoter panel plan tool");
        assert_eq!(plan["mutating"].as_bool(), Some(false));
        assert_eq!(plan["commandPaths"], json!(["promoters panel-plan"]));
        let readiness = tools
            .iter()
            .find(|tool| tool["name"].as_str() == Some("promoter_reporter_panel_readiness"))
            .expect("promoter panel readiness tool");
        assert_eq!(readiness["mutating"].as_bool(), Some(false));
        assert_eq!(
            readiness["commandPaths"],
            json!(["promoters panel-readiness"])
        );
        let invalid_readiness_approval = run_tool(
            DEFAULT_MCP_STATE_PATH,
            "promoter_reporter_panel_readiness",
            json!({
                "input_kind": "request",
                "input": {},
                "approval_digest": " "
            }),
        );
        assert_eq!(
            invalid_readiness_approval["result"]["isError"].as_bool(),
            Some(true)
        );
        assert!(
            invalid_readiness_approval["result"]["content"][0]["text"]
                .as_str()
                .unwrap_or_default()
                .contains("valid only with input_kind='proposal'")
        );
        let materialize = tools
            .iter()
            .find(|tool| tool["name"].as_str() == Some("promoter_reporter_panel_materialize"))
            .expect("promoter panel materialize tool");
        assert_eq!(materialize["mutating"].as_bool(), Some(true));
        assert_eq!(
            materialize["commandPaths"],
            json!(["promoters panel-materialize"])
        );

        let denied = run_tool(
            DEFAULT_MCP_STATE_PATH,
            "promoter_reporter_panel_materialize",
            json!({
                "proposal": {},
                "approval_digest": "sha256:not-approved"
            }),
        );
        assert_eq!(
            denied["result"]["isError"].as_bool(),
            Some(true),
            "materialization must require explicit confirmation: {denied}"
        );
        assert!(
            denied["result"]["content"][0]["text"]
                .as_str()
                .unwrap_or_default()
                .contains("confirm=true")
        );
    }

    #[test]
    fn tools_list_ui_intent_schema_matches_shared_target_catalog() {
        let tools = tool_list();
        let ui_intent = tools
            .as_array()
            .expect("tools array")
            .iter()
            .find(|tool| tool["name"].as_str() == Some("ui_intent"))
            .expect("ui_intent tool");
        let actual = ui_intent["inputSchema"]["properties"]["target"]["enum"]
            .as_array()
            .expect("ui_intent target enum")
            .iter()
            .map(|value| value.as_str().expect("enum string").to_string())
            .collect::<Vec<_>>();
        let mut expected = UiIntentTarget::all()
            .iter()
            .map(|target| target.as_str().to_string())
            .collect::<Vec<_>>();
        expected.push("sequence-window".to_string());
        assert_eq!(actual, expected);
        let actual_actions = ui_intent["inputSchema"]["properties"]["action"]["enum"]
            .as_array()
            .expect("ui_intent action enum")
            .iter()
            .map(|value| value.as_str().expect("enum string").to_string())
            .collect::<Vec<_>>();
        assert_eq!(actual_actions, vec!["open", "focus", "close"]);
        assert_eq!(
            ui_intent["inputSchema"]["properties"]["item_id"]["type"].as_str(),
            Some("string")
        );
        let sections = ui_intent["inputSchema"]["properties"]["section"]["enum"]
            .as_array()
            .expect("Configuration section enum");
        assert_eq!(sections.len(), UiConfigurationSection::all().len());
    }

    #[test]
    fn mcp_runtime_status_returns_process_local_snapshot() {
        let response = run_tool(DEFAULT_MCP_STATE_PATH, "runtime_status", json!({}));
        let structured = &response["result"]["structuredContent"];

        assert_eq!(
            structured["schema"].as_str(),
            Some(crate::runtime_status::RUNTIME_STATUS_SCHEMA)
        );
        assert_eq!(structured["trigger"].as_str(), Some("mcp"));
        assert!(structured["frames"].as_array().is_some());
        assert!(structured["activities"].as_array().is_some());
        assert!(structured["observability_notes"].as_array().is_some());
        assert!(structured["summary_lines"].as_array().is_some());
    }

    #[test]
    fn tools_list_includes_restriction_site_detail_schema() {
        let tools = tool_list();
        let restriction_detail = tools
            .as_array()
            .expect("tools array")
            .iter()
            .find(|tool| tool["name"].as_str() == Some("restriction_site_detail"))
            .expect("restriction_site_detail tool");
        let required = restriction_detail["inputSchema"]["required"]
            .as_array()
            .expect("required fields")
            .iter()
            .filter_map(Value::as_str)
            .collect::<Vec<_>>();
        assert!(required.contains(&"seq_id"));
        assert!(required.contains(&"cut_pos_1based"));
        assert_eq!(
            restriction_detail["inputSchema"]["properties"]["cut_pos_1based"]["minimum"].as_u64(),
            Some(1)
        );
    }

    #[test]
    fn tools_list_includes_exon_skip_schemas() {
        let tools = tool_list();
        let tools = tools.as_array().expect("tools array");
        let plan = tools
            .iter()
            .find(|tool| tool["name"].as_str() == Some("exon_skip_plan"))
            .expect("exon_skip_plan tool");
        assert_eq!(
            plan["inputSchema"]["properties"]["transcript_feature_id"]["minimum"].as_u64(),
            Some(0)
        );
        assert_eq!(
            plan["inputSchema"]["properties"]["length_mod3_values"]["items"]["maximum"].as_u64(),
            Some(2)
        );
        assert_eq!(
            plan["inputSchema"]["properties"]["coding_mod3_values"]["items"]["maximum"].as_u64(),
            Some(2)
        );
        assert!(
            plan["inputSchema"]["properties"]["coding_contexts"]["description"]
                .as_str()
                .unwrap_or_default()
                .contains("mixed_utr_cds")
        );
        assert!(
            plan["inputSchema"]["properties"]["cds_phase_entry_kinds"]["description"]
                .as_str()
                .unwrap_or_default()
                .contains("split_codon")
        );
        let materialize = tools
            .iter()
            .find(|tool| tool["name"].as_str() == Some("exon_skip_materialize"))
            .expect("exon_skip_materialize tool");
        let required = materialize["inputSchema"]["required"]
            .as_array()
            .expect("required")
            .iter()
            .filter_map(Value::as_str)
            .collect::<Vec<_>>();
        assert!(required.contains(&"confirm"));
        assert!(required.contains(&"plan_id"));
    }

    #[test]
    fn mcp_transcript_assay_feasibility_uses_shared_non_mutating_route() {
        let temp = tempdir().expect("tempdir");
        let state_path = write_transcript_assay_feasibility_mcp_state(
            &temp.path().join("transcript-feasibility-state.json"),
        );
        let response = run_tool(
            DEFAULT_MCP_STATE_PATH,
            "transcript_assay_feasibility",
            json!({
                "state_path": state_path,
                "operation": {
                    "DesignTranscriptAssayPanel": {
                        "seq_id": "mcp_endpoint",
                        "source_feature_id": 0,
                        "assay_kind": "endpoint_rt_pcr",
                        "objective": "isoform_end_matrix",
                        "coverage_policy": "require_all",
                        "min_amplicon_bp": 40,
                        "max_amplicon_bp": 10000
                    }
                }
            }),
        );
        let structured = &response["result"]["structuredContent"];
        assert_eq!(
            structured["report"]["schema"],
            "gentle.transcript_assay_panel_feasibility.v1"
        );
        assert_eq!(
            structured["report"]["execution_recommendation"],
            "reject_before_primer_search"
        );
        assert_eq!(
            structured["report"]["structurally_impossible_reaction_ids"]
                .as_array()
                .map(Vec::len),
            Some(1)
        );
    }

    #[test]
    fn tool_call_capabilities_returns_structured_payload() {
        let request = json!({
            "jsonrpc": "2.0",
            "id": 5,
            "method": "tools/call",
            "params": {
                "name": "capabilities",
                "arguments": {}
            }
        });
        let mut reader = Cursor::new(frame(&request));
        let mut writer = Vec::<u8>::new();

        run_server_loop(DEFAULT_MCP_STATE_PATH, &mut reader, &mut writer).expect("server loop");
        let response = read_response_body(&writer);
        let protocol = response
            .pointer("/result/structuredContent/protocol_version")
            .and_then(Value::as_str)
            .unwrap_or_default();
        assert_eq!(protocol, "v1");
    }

    #[test]
    fn tool_call_state_summary_uses_default_state_when_missing_file() {
        let request = json!({
            "jsonrpc": "2.0",
            "id": 6,
            "method": "tools/call",
            "params": {
                "name": "state_summary",
                "arguments": {}
            }
        });
        let mut reader = Cursor::new(frame(&request));
        let mut writer = Vec::<u8>::new();

        run_server_loop(
            "test_files/this_state_file_should_not_exist.gentle.json",
            &mut reader,
            &mut writer,
        )
        .expect("server loop");
        let response = read_response_body(&writer);
        let sequence_count = response
            .pointer("/result/structuredContent/sequence_count")
            .and_then(Value::as_u64)
            .unwrap_or(999);
        assert_eq!(sequence_count, 0);
    }

    #[test]
    fn mcp_agent_preflight_default_matches_config_only_shared_shell() {
        let temp = tempdir().expect("tempdir");
        let catalog_path = temp.path().join("agents.json");
        fs::write(
            &catalog_path,
            r#"{
  "schema": "gentle.agent_systems.v1",
  "systems": [
    {"id":"builtin_echo","label":"Builtin Echo","transport":"builtin_echo"}
  ]
}"#,
        )
        .expect("write agent catalog");
        let expected = run_shared_shell_command(vec![
            "agents".to_string(),
            "preflight".to_string(),
            "builtin_echo".to_string(),
            "--catalog".to_string(),
            catalog_path.display().to_string(),
        ]);
        let response = run_tool(
            DEFAULT_MCP_STATE_PATH,
            "agent_preflight",
            json!({
                "system_id": "builtin_echo",
                "catalog_path": catalog_path.display().to_string()
            }),
        );
        assert_eq!(response["result"]["structuredContent"], expected);
        assert!(
            response["result"]["structuredContent"]
                .get("live_probe")
                .is_none()
        );
    }

    #[test]
    fn mcp_agent_preflight_live_matches_shared_shell_live() {
        let temp = tempdir().expect("tempdir");
        let catalog_path = temp.path().join("agents.json");
        fs::write(
            &catalog_path,
            r#"{
  "schema": "gentle.agent_systems.v1",
  "systems": [
    {"id":"builtin_echo","label":"Builtin Echo","transport":"builtin_echo"}
  ]
}"#,
        )
        .expect("write agent catalog");
        let expected = run_shared_shell_command(vec![
            "agents".to_string(),
            "preflight".to_string(),
            "builtin_echo".to_string(),
            "--live".to_string(),
            "--catalog".to_string(),
            catalog_path.display().to_string(),
        ]);
        let response = run_tool(
            DEFAULT_MCP_STATE_PATH,
            "agent_preflight",
            json!({
                "system_id": "builtin_echo",
                "catalog_path": catalog_path.display().to_string(),
                "live": true
            }),
        );
        assert_eq!(response["result"]["structuredContent"], expected);
        assert_eq!(
            response["result"]["structuredContent"]["live_probe"]["status_class"].as_str(),
            Some("unsupported_transport")
        );
    }

    #[test]
    fn mcp_agent_plan_matches_shared_shell_output() {
        let temp = tempdir().expect("tempdir");
        let catalog_path = temp.path().join("agents.json");
        fs::write(
            &catalog_path,
            r#"{
  "schema": "gentle.agent_systems.v1",
  "systems": [
    {"id":"builtin_echo","label":"Builtin Echo","transport":"builtin_echo"}
  ]
}"#,
        )
        .expect("write agent catalog");
        let expected = run_shared_shell_command(vec![
            "agents".to_string(),
            "plan".to_string(),
            "builtin_echo".to_string(),
            "--catalog".to_string(),
            catalog_path.display().to_string(),
            "--prompt".to_string(),
            "auto: state-summary".to_string(),
            "--no-state-summary".to_string(),
        ]);
        let response = run_tool(
            DEFAULT_MCP_STATE_PATH,
            "agent_plan",
            json!({
                "system_id": "builtin_echo",
                "catalog_path": catalog_path.display().to_string(),
                "prompt": "auto: state-summary",
                "include_state_summary": false
            }),
        );
        assert_eq!(response["result"]["structuredContent"], expected);
    }

    #[test]
    fn mcp_agent_execute_plan_matches_shared_shell_output() {
        let temp = tempdir().expect("tempdir");
        let state_path = temp.path().join("agent_execute_plan_state.gentle.json");
        let plan = json!({
            "schema": "gentle.agent_plan_result.v1",
            "assistant_message": "ready",
            "questions": [],
            "candidates": [
                {
                    "candidate_id": "candidate-1",
                    "title": "State summary",
                    "rationale": "non mutating shell command",
                    "kind": "shell",
                    "mutating": false,
                    "requires_confirmation": false,
                    "execution_mode": "auto",
                    "shell_command": "state-summary"
                }
            ]
        });
        let expected = run_shared_shell_command(vec![
            "agents".to_string(),
            "execute-plan".to_string(),
            plan.to_string(),
            "--candidate-id".to_string(),
            "candidate-1".to_string(),
        ]);
        let response = run_tool(
            DEFAULT_MCP_STATE_PATH,
            "agent_execute_plan",
            json!({
                "state_path": state_path.display().to_string(),
                "candidate_id": "candidate-1",
                "plan": plan
            }),
        );
        let mut actual = response["result"]["structuredContent"].clone();
        let mut expected = expected;
        // These are separate executions; occurrence identities differ, evidence must not.
        for field in ["receipt_id", "session_id"] {
            for result in [&actual, &expected] {
                assert!(crate::agent_feedback::agent_context_id_is_valid(
                    result["feedback"][field]
                        .as_str()
                        .expect("receipt identity")
                ));
            }
            assert_ne!(actual["feedback"][field], expected["feedback"][field]);
            actual["feedback"].as_object_mut().unwrap().remove(field);
            expected["feedback"].as_object_mut().unwrap().remove(field);
        }
        assert_eq!(actual["feedback"]["status"], "completed");
        assert_eq!(actual, expected);
    }

    #[test]
    fn planning_protocol_mcp_plan_executor_matches_shared_shell_without_writes() {
        // Hand-crafted empty project and bundled synthetic bench allowances;
        // deterministic executor parity, not an inner-agent/model test.
        let temp = tempdir().unwrap();
        let state_path = temp.path().join("protocol overview.json");
        ProjectState::default()
            .save_to_path(&state_path.to_string_lossy())
            .unwrap();
        let before = fs::read(&state_path).unwrap();
        for id in [
            "restriction.digest_ligate_extract_sticky",
            "gibson.two_fragment_overlap_preview",
        ] {
            let command = format!("routines explain {id}");
            let mut engine = GentleEngine::from_state(
                ProjectState::load_from_path(&state_path.to_string_lossy()).unwrap(),
            );
            let expected = execute_shell_command(
                &mut engine,
                &crate::engine_shell::parse_shell_line(&command).unwrap(),
            )
            .unwrap();
            let response = run_tool(
                DEFAULT_MCP_STATE_PATH,
                "agent_execute_plan",
                json!({
                    "state_path":state_path,"candidate_id":"protocol-review",
                    "plan":{"schema":"gentle.agent_plan_result.v1","assistant_message":"Synthetic bench overview","questions":[],"candidates":[{
                        "candidate_id":"protocol-review","title":"Protocol overview","rationale":"Read-only dependency inspection",
                        "kind":"shell","mutating":false,"requires_confirmation":false,"execution_mode":"auto","shell_command":command
                    }]}
                }),
            );
            assert_eq!(response["result"]["isError"], false, "{response}");
            let actual = &response["result"]["structuredContent"];
            assert_eq!(actual["state_changed"], false);
            assert_eq!(actual["output"], expected.output);
            crate::planning_protocol::from_explanation(&actual["output"]).unwrap();
            assert_eq!(fs::read(&state_path).unwrap(), before);
            assert_eq!(fs::read_dir(temp.path()).unwrap().count(), 1);
        }
    }

    #[test]
    fn catalog_mcp_read_only_parity_and_import_confirmation() {
        // Synthetic empty project; catalog inspection reuses existing local sources.
        let temp = tempdir().unwrap();
        let state_path = temp.path().join("catalog review.json");
        ProjectState::default()
            .save_to_path(&state_path.to_string_lossy())
            .unwrap();
        let before = fs::read(&state_path).unwrap();
        for command in [
            "catalog doctor",
            "catalog search --entity product --query luciferas",
            "catalog updates preview missing.json --scope project --output forbidden.json",
            "catalog updates apply missing.json --approve-digest sha256:example",
        ] {
            let plan = json!({"schema":"gentle.agent_plan_result.v1", "assistant_message":"Synthetic catalog review", "questions":[], "candidates":[{
                "candidate_id":"catalog", "title":"Catalog", "rationale":"Explicit scope test", "kind":"shell", "mutating":false, "requires_confirmation":false, "execution_mode":"auto", "shell_command":command
            }]});
            let response = run_tool(
                DEFAULT_MCP_STATE_PATH,
                "agent_execute_plan",
                json!({"state_path":state_path, "candidate_id":"catalog", "plan":plan}),
            );
            if command.starts_with("catalog updates") {
                assert_eq!(response["result"]["isError"], true, "{response}");
                assert!(
                    response.to_string().contains("explicit --confirm"),
                    "{response}"
                );
            } else {
                let mut engine = GentleEngine::from_state(ProjectState::default());
                let expected = execute_shell_command(
                    &mut engine,
                    &crate::engine_shell::parse_shell_line(command).unwrap(),
                )
                .unwrap();
                assert_eq!(response["result"]["isError"], false, "{response}");
                assert_eq!(
                    response["result"]["structuredContent"]["output"],
                    expected.output
                );
            }
            assert_eq!(fs::read(&state_path).unwrap(), before);
        }
    }

    #[test]
    fn protein_expression_mcp_plan_executor_matches_shared_shell_without_writes() {
        // Hand-crafted synthetic product/requirements, documented in plans/README.md.
        let temp = tempdir().unwrap();
        let state_path = temp.path().join("expression review.json");
        let mut state = ProjectState::default();
        state.sequences.insert(
            "expression_review_product".into(),
            crate::dna_sequence::DNAsequence::from_sequence("ATGCACCACCACCACCACCACGCTTAA").unwrap(),
        );
        state.save_to_path(&state_path.to_string_lossy()).unwrap();
        let before = fs::read(&state_path).unwrap();
        for provider in [None, Some("geneart")] {
            let mut tokens = vec![
                "planning".to_string(),
                "protein-expression-handoff".into(),
                "--seq-id".into(),
                "expression_review_product".into(),
                "--requirements".into(),
                include_str!(
                    "../docs/examples/plans/protein_expression_requirements_review_only.json"
                )
                .into(),
                "--format".into(),
                "json".into(),
            ];
            if let Some(provider) = provider {
                tokens.extend(["--provider".into(), provider.into()]);
            }
            let mut engine = GentleEngine::from_state(
                ProjectState::load_from_path(&state_path.to_string_lossy()).unwrap(),
            );
            let expected =
                execute_shell_command(&mut engine, &parse_shell_tokens(&tokens).unwrap()).unwrap();
            assert!(!expected.state_changed);
            let command = tokens
                .iter()
                .map(|token| crate::engine_shell::quote_shell_arg(token))
                .collect::<Vec<_>>()
                .join(" ");
            let response = run_tool(
                DEFAULT_MCP_STATE_PATH,
                "agent_execute_plan",
                json!({
                    "state_path": state_path, "candidate_id":"expression-review",
                    "plan":{"schema":"gentle.agent_plan_result.v1","assistant_message":"Synthetic local review only","questions":[],"candidates":[{
                        "candidate_id":"expression-review","title":"Expression review","rationale":"Read-only synthetic draft","kind":"shell","mutating":false,"requires_confirmation":false,"execution_mode":"auto","shell_command":command
                    }]}
                }),
            );
            assert_eq!(response["result"]["isError"], false, "{response}");
            let execution = &response["result"]["structuredContent"];
            assert_eq!(execution["state_changed"], false);
            let mut actual = execution["output"].clone();
            let mut expected = expected.output;
            for report in [&mut actual, &mut expected] {
                report
                    .as_object_mut()
                    .unwrap()
                    .remove("generated_at_unix_ms");
            }
            assert_eq!(actual, expected);
            assert_eq!(fs::read(&state_path).unwrap(), before);
            assert_eq!(fs::read_dir(temp.path()).unwrap().count(), 1);
        }
    }

    #[test]
    fn rna_panel_sources_mcp_plan_matches_shared_shell_without_confirmation_or_writes() {
        // Hand-crafted annotated DNA, not a human locus or experimental read.
        let temp = tempfile::tempdir().unwrap();
        let state_path = temp.path().join("source inventory.json");
        let mut state = ProjectState::default();
        let mut dna = crate::dna_sequence::DNAsequence::from_sequence(&"ACGT".repeat(30)).unwrap();
        for id in ["toy_a", "toy_b"] {
            dna.features_mut().push(gb_io::seq::Feature {
                kind: "mRNA".into(),
                location: gb_io::seq::Location::Join(vec![
                    gb_io::seq::Location::simple_range(0, 30),
                    gb_io::seq::Location::simple_range(70, 100),
                ]),
                qualifiers: vec![
                    ("gene".into(), Some("SYNTHETIC".into())),
                    ("transcript_id".into(), Some(id.into())),
                ],
            });
        }
        state.sequences.insert("toy_source".into(), dna);
        let mut engine = GentleEngine::from_state(state);
        engine
            .state()
            .save_to_path(&state_path.to_string_lossy())
            .unwrap();
        let before = fs::read(&state_path).unwrap();
        let command = "rna-reads panel-build --list-sources";
        let expected = execute_shell_command(
            &mut engine,
            &crate::engine_shell::parse_shell_line(command).unwrap(),
        )
        .unwrap();
        assert!(!expected.state_changed);
        let response = run_tool(
            DEFAULT_MCP_STATE_PATH,
            "agent_execute_plan",
            json!({
                "state_path":state_path, "candidate_id":"sources", "plan":{
                    "schema":"gentle.agent_plan_result.v1", "assistant_message":"Read-only source inventory",
                    "questions":[], "candidates":[{"candidate_id":"sources", "title":"Loaded RNA sources",
                        "rationale":"Explicit read-only discovery", "kind":"shell", "mutating":false,
                        "requires_confirmation":false, "execution_mode":"auto", "shell_command":command}]
                }
            }),
        );
        assert_eq!(response["result"]["isError"], false, "{response}");
        let execution = &response["result"]["structuredContent"];
        assert_eq!(execution["state_changed"], false);
        assert_eq!(execution["output"], expected.output);
        assert_eq!(
            execution["output"]["sources"][0]["transcript_ids"],
            json!(["toy_a", "toy_b"])
        );
        assert_eq!(fs::read(&state_path).unwrap(), before);
    }

    #[test]
    fn mcp_exon_skip_plan_and_materialize_use_shared_shell_contract() {
        thread::Builder::new()
            .name("mcp-exon-skip".to_string())
            .stack_size(16 * 1024 * 1024)
            .spawn(|| {
                let temp = tempdir().expect("tempdir");
                let shell_state_path =
                    write_exon_skip_mcp_state(&temp.path().join("exon_skip_shell_state.json"));
                let mcp_state_path =
                    write_exon_skip_mcp_state(&temp.path().join("exon_skip_mcp_state.json"));

                let expected_plan = {
                    let state =
                        ProjectState::load_from_path(&shell_state_path).expect("load shell state");
                    let mut engine = GentleEngine::from_state(state);
                    let command = parse_shell_tokens(&[
                        "transcripts".to_string(),
                        "exon-skip-plan".to_string(),
                        "exon_skip_mcp".to_string(),
                        "--feature-id".to_string(),
                        "0".to_string(),
                        "--skip".to_string(),
                        "exon_1".to_string(),
                        "--plan-id".to_string(),
                        "mcp_skip".to_string(),
                    ])
                    .expect("parse shell exon-skip plan");
                    let run = execute_shell_command(&mut engine, &command).expect("execute plan");
                    engine
                        .state()
                        .save_to_path(&shell_state_path)
                        .expect("persist shell plan state");
                    run.output
                };

                let mcp_plan = run_tool(
                    DEFAULT_MCP_STATE_PATH,
                    "exon_skip_plan",
                    json!({
                        "state_path": mcp_state_path.clone(),
                        "seq_id": "exon_skip_mcp",
                        "transcript_feature_id": 0,
                        "candidate_ids": ["exon_1"],
                        "plan_id": "mcp_skip"
                    }),
                );
                assert_eq!(
                    mcp_plan["result"]["structuredContent"]["plan"]["selected_candidate_ids"],
                    expected_plan["plan"]["selected_candidate_ids"]
                );

                let expected_materialized = {
                    let state = ProjectState::load_from_path(&shell_state_path)
                        .expect("load shell state with plan");
                    let mut engine = GentleEngine::from_state(state);
                    let command = parse_shell_tokens(&[
                        "transcripts".to_string(),
                        "exon-skip-materialize".to_string(),
                        "mcp_skip".to_string(),
                        "--return".to_string(),
                        "genbank".to_string(),
                        "--return".to_string(),
                        "amino_acid_sequence".to_string(),
                    ])
                    .expect("parse shell exon-skip materialize");
                    execute_shell_command(&mut engine, &command).expect("execute materialize")
                };
                let mcp_materialized = run_tool(
                    DEFAULT_MCP_STATE_PATH,
                    "exon_skip_materialize",
                    json!({
                        "state_path": mcp_state_path,
                        "plan_id": "mcp_skip",
                        "confirm": true,
                        "return": ["genbank", "amino_acid_sequence"]
                    }),
                );
                assert_eq!(
                    mcp_materialized
                        .pointer("/result/isError")
                        .and_then(Value::as_bool),
                    Some(false)
                );
                assert_eq!(
                    mcp_materialized["result"]["structuredContent"]["report"]
                        ["skipped_candidate_ids"],
                    expected_materialized.output["report"]["skipped_candidate_ids"]
                );
                let payloads =
                    mcp_materialized["result"]["structuredContent"]["report"]["return_payloads"]
                        .as_array()
                        .expect("return payloads");
                assert!(payloads.iter().any(|payload| {
                    payload["kind"].as_str() == Some("genbank")
                        && payload["text"]
                            .as_str()
                            .is_some_and(|text| text.contains("LOCUS"))
                }));
                assert!(payloads.iter().any(|payload| {
                    payload["kind"].as_str() == Some("amino_acid_sequence")
                        && payload["available"].as_bool() == Some(true)
                }));
            })
            .expect("spawn mcp exon-skip test")
            .join()
            .expect("join mcp exon-skip test");
    }

    #[test]
    fn parse_topic_accepts_string_and_array() {
        let one = parse_topic(Some(&json!("help capabilities"))).expect("topic from string");
        assert_eq!(
            one,
            Some(vec!["help".to_string(), "capabilities".to_string()])
        );
        let two = parse_topic(Some(&json!(["help", "state-summary"]))).expect("topic from array");
        assert_eq!(
            two,
            Some(vec!["help".to_string(), "state-summary".to_string()])
        );
    }

    #[test]
    fn tools_call_unknown_tool_returns_tool_error_payload() {
        let request = json!({
            "jsonrpc": "2.0",
            "id": 7,
            "method": "tools/call",
            "params": {
                "name": "unknown_tool",
                "arguments": {}
            }
        });
        let mut reader = Cursor::new(frame(&request));
        let mut writer = Vec::<u8>::new();
        run_server_loop(DEFAULT_MCP_STATE_PATH, &mut reader, &mut writer).expect("server loop");
        let response = read_response_body(&writer);
        let is_error = response
            .pointer("/result/isError")
            .and_then(Value::as_bool)
            .unwrap_or(false);
        assert!(is_error);
    }

    #[test]
    fn tools_call_rejects_unknown_param_fields() {
        let request = json!({
            "jsonrpc": "2.0",
            "id": 701,
            "method": "tools/call",
            "params": {
                "name": "capabilities",
                "arguments": {},
                "unexpected": true
            }
        });
        let response = run_single(DEFAULT_MCP_STATE_PATH, request);
        assert_eq!(
            response.pointer("/error/code").and_then(Value::as_i64),
            Some(-32602)
        );
        let details = response
            .pointer("/error/data/details")
            .and_then(Value::as_str)
            .unwrap_or_default();
        assert!(details.contains("unknown field"));
    }

    #[test]
    fn tools_call_rejects_non_object_arguments() {
        let request = json!({
            "jsonrpc": "2.0",
            "id": 702,
            "method": "tools/call",
            "params": {
                "name": "capabilities",
                "arguments": "not-an-object"
            }
        });
        let response = run_single(DEFAULT_MCP_STATE_PATH, request);
        assert_eq!(
            response.pointer("/error/code").and_then(Value::as_i64),
            Some(-32602)
        );
        let details = response
            .pointer("/error/data/details")
            .and_then(Value::as_str)
            .unwrap_or_default();
        assert_eq!(details, "tools/call arguments must be a JSON object");
    }

    #[test]
    fn op_tool_requires_explicit_confirm_true() {
        let request = json!({
            "jsonrpc": "2.0",
            "id": 8,
            "method": "tools/call",
            "params": {
                "name": "op",
                "arguments": {
                    "operation": {
                        "SetParameter": {
                            "name": "max_fragments_per_container",
                            "value": 123
                        }
                    }
                }
            }
        });
        let response = run_single(DEFAULT_MCP_STATE_PATH, request);
        let is_error = response
            .pointer("/result/isError")
            .and_then(Value::as_bool)
            .unwrap_or(false);
        assert!(is_error);
        let text = response
            .pointer("/result/content/0/text")
            .and_then(Value::as_str)
            .unwrap_or_default();
        assert!(text.contains("confirm=true"));
    }

    #[test]
    fn genome_edit_intent_mcp_preserves_missing_existing_and_refused_state_files() {
        // Six literal synthetic bases; the source hash is independently pinned.
        let temp = tempdir().unwrap();
        let state_path = temp.path().join("SNV's project.json");
        let payload = json!({
            "schema":"gentle.genome_edit_intent_request.v1",
            "target":{"kind":"inline_sequence","sequence":"ACGTAC"},
            "reference":{"kind":"synthetic","namespace":"synthetic:mcp-test","reference_id":"six-bases"},
            "anchor":{"start_1based":1001,"end_1based":1006,"strand":"plus"},
            "expected_sequence_sha256":"sha256:e76797dcfb9f3a4639fdf013e8a72d0bd943a105bfc397387335c6540c496559",
            "design_haplotype":"reference",
            "intent":{"start_0based":1001,"end_0based_exclusive":1002,"deleted":"C","inserted":"T"}
        });
        let expected = GentleEngine::new()
            .evaluate_genome_edit_intent(serde_json::from_value(payload.clone()).unwrap())
            .unwrap();
        let mut args = json!({"state_path":state_path.to_string_lossy(),"operation":{"EvaluateGenomeEditIntent":{"request":payload}}});
        let denied = run_tool(DEFAULT_MCP_STATE_PATH, "op", args.clone());
        assert_eq!(
            denied.pointer("/result/isError").and_then(Value::as_bool),
            Some(true)
        );
        assert!(!state_path.exists());
        args["confirm"] = true.into();
        let allowed = run_tool(DEFAULT_MCP_STATE_PATH, "op", args.clone());
        assert_eq!(
            allowed.pointer("/result/isError").and_then(Value::as_bool),
            Some(false),
            "{allowed}"
        );
        assert_eq!(
            allowed
                .pointer("/result/structuredContent/result/genome_edit_intent")
                .unwrap(),
            &serde_json::to_value(expected).unwrap()
        );
        assert!(
            !state_path.exists(),
            "read-only op must not materialize an empty state file"
        );
        ProjectState::default()
            .save_to_path(state_path.to_str().unwrap())
            .unwrap();
        let original = std::fs::read(&state_path).unwrap();
        for wrong_digest in [false, true] {
            if wrong_digest {
                args["operation"]["EvaluateGenomeEditIntent"]["request"]["expected_sequence_sha256"] =
                    json!(format!("sha256:{}", "0".repeat(64)));
            }
            let result = run_tool(DEFAULT_MCP_STATE_PATH, "op", args.clone());
            assert_eq!(
                result.pointer("/result/isError").and_then(Value::as_bool),
                Some(wrong_digest)
            );
            assert_eq!(std::fs::read(&state_path).unwrap(), original);
        }
    }

    #[test]
    fn rack_equipment_mcp_export_preserves_state_and_matches_saved_json() {
        // Synthetic empty 8x12 rack: no source files, samples or hardware.
        let temp = tempdir().unwrap();
        let state_path = temp.path().join("rack's project.json");
        let output = temp.path().join("equipment.json");
        let mut state = ProjectState::default();
        state.container_state.racks.insert("synthetic-rack".into(), crate::engine::Rack {
            rack_id: "synthetic-rack".into(),
            profile: crate::engine::RackProfileSnapshot::custom(8, 12),
            ..Default::default()
        });
        state.save_to_path(state_path.to_str().unwrap()).unwrap();
        let original = std::fs::read(&state_path).unwrap();
        let args = json!({"confirm":true, "state_path":state_path.to_string_lossy(),
            "operation":{"ExportRackEquipmentJson":{"rack_id":"synthetic-rack", "path":output.to_string_lossy(),
                "template":"pcr_tube_96_position_carrier"}}});
        let result = run_tool(DEFAULT_MCP_STATE_PATH, "op", args);
        assert_eq!(result.pointer("/result/isError").and_then(Value::as_bool), Some(false), "{result}");
        assert_eq!(std::fs::read(&state_path).unwrap(), original);
        let bytes = std::fs::read(&output).unwrap();
        let saved: Value = serde_json::from_slice(&bytes).unwrap();
        assert_eq!(result.pointer("/result/structuredContent/result/rack_equipment").unwrap(), &saved);
        let validation = GentleEngine::validate_rack_equipment_bytes(&bytes);
        assert!(validation.internally_consistent && validation.matches_builtin_catalog);
    }

    #[test]
    fn rack_equipment_mcp_validate_preserves_existing_and_missing_state_files() {
        let temp = tempdir().unwrap();
        let state_path = temp.path().join("validation's project.json");
        let missing_state = temp.path().join("must remain absent.json");
        let input = temp.path().join("equipment.json");
        let mut state = ProjectState::default();
        state.container_state.racks.insert("synthetic-rack".into(), crate::engine::Rack {
            rack_id: "synthetic-rack".into(), profile: crate::engine::RackProfileSnapshot::custom(2, 3),
            ..Default::default()
        });
        state.save_to_path(state_path.to_str().unwrap()).unwrap();
        let original = std::fs::read(&state_path).unwrap();
        let description = GentleEngine::from_state(state).rack_equipment_description("synthetic-rack",
            crate::engine::RackPhysicalTemplateKind::SafeLockTubeRackFloorSeated).unwrap();
        let bytes = serde_json::to_vec(&description).unwrap();
        std::fs::write(&input, &bytes).unwrap();
        for project in [&state_path, &missing_state] {
            let args = json!({"confirm":true, "state_path":project.to_string_lossy(),
                "operation":{"ValidateRackEquipmentJson":{"path":input.to_string_lossy()}}});
            let result = run_tool(DEFAULT_MCP_STATE_PATH, "op", args);
            assert_eq!(result.pointer("/result/isError").and_then(Value::as_bool), Some(false), "{result}");
            assert_eq!(result.pointer("/result/structuredContent/result/rack_equipment_validation").unwrap(),
                &serde_json::to_value(GentleEngine::validate_rack_equipment_bytes(&bytes)).unwrap());
            assert_eq!(std::fs::read(&state_path).unwrap(), original);
            assert!(!missing_state.exists());
        }
    }

    #[test]
    fn sequence_design_mcp_confirmation_preview_and_exact_apply_parity() {
        assert_sequence_design_mcp_parity(false, false, false);
    }

    #[test]
    fn sequence_design_conflict_mcp_confirmation_preview_and_exact_apply_parity() {
        assert_sequence_design_mcp_parity(true, false, false);
    }

    #[test]
    fn sequence_design_gc_mcp_confirmation_preview_and_exact_apply_parity() {
        for conflict in [false, true] {
            assert_sequence_design_mcp_parity(conflict, true, false);
        }
    }

    #[test]
    fn sequence_design_window_gc_mcp_confirmation_preview_and_exact_apply_parity() {
        for conflict in [false, true] {
            for global in [false, true] {
                assert_sequence_design_mcp_parity(conflict, global, true);
            }
        }
    }

    #[test]
    fn primer_payload_mcp_routes_keep_generic_confirmation_and_state_file_boundary() {
        let td = tempfile::tempdir().unwrap();
        let path = td.path().join("not a real project.json");
        // Confirmation is checked before payload parsing, files or scientific admission.
        for name in [
            "RnaReadEnds",
            "PreparePrimerPayloadAlignmentQueries",
            "PrepareObservedTranscriptAnnotation",
            "CancelObservedTranscriptAnnotation",
            "SummarizePrimerPayloadAlignments",
            "InspectPrimerPayload",
            "CancelPrimerPayload",
            "SummarizeObservedTranscriptStructures",
            "SummarizeObservedTranscriptStructuresFromSam",
            "InspectObservedTranscriptStructuresFromSam",
            "CancelObservedTranscriptStructuresFromSam",
            "InspectObservedTranscriptStructures",
            "CancelObservedTranscriptStructures",
            "AssessObservedSpliceJunctions",
            "InspectObservedSpliceJunctions",
            "CancelObservedSpliceJunctions",
        ] {
            let result = op_tool_result(
                &path.display().to_string(),
                &json!({"operation":{(name):{}}}),
            );
            assert_eq!(result["isError"], true);
            assert!(!path.exists());
        }
    }

    #[test]
    fn primer_inventory_mcp_confirms_before_persisting_and_reads_without_writes() {
        let (state, inspect, track) = crate::engine::primer_inventory_adapter_fixture();
        let dir = tempdir().unwrap();
        let path = dir.path().join("primer inventory.json");
        let path = path.to_str().unwrap();
        state.save_to_path(path).unwrap();
        let before = fs::read(path).unwrap();
        let denied = op_tool_result(path, &json!({"confirm":false,"operation":track}));
        assert_eq!(denied["isError"], true, "{denied}");
        assert_eq!(fs::read(path).unwrap(), before);

        let inspected = op_tool_result(path, &json!({"confirm":true,"operation":inspect}));
        assert_ne!(inspected["isError"], true, "{inspected}");
        let observed = &inspected["structuredContent"]["result"]["primer_inventory"];
        assert_eq!(observed["records"], json!([]));
        assert_eq!(
            observed["reviewed_design"]["design"]["source"]["role"],
            "probe"
        );
        assert_eq!(fs::read(path).unwrap(), before);

        let tracked = op_tool_result(path, &json!({"confirm":true,"operation":track}));
        assert_ne!(tracked["isError"], true, "{tracked}");
        let row = &tracked["structuredContent"]["result"]["primer_inventory"]["records"][0];
        assert_eq!(row["record"]["inventory_id"], "synthetic-vial");
        assert_eq!(row["status"], "designed");
        let after = ProjectState::load_from_path(path).unwrap();
        assert_eq!(
            after.metadata["primer_design_reports"],
            state.metadata["primer_design_reports"]
        );
        let listed = op_tool_result(
            path,
            &json!({"confirm":true,"operation":{"InspectPrimerInventory":{}}}),
        );
        assert_ne!(listed["isError"], true, "{listed}");
        assert_eq!(
            &listed["structuredContent"]["result"]["primer_inventory"]["records"][0],
            row
        );
    }

    #[test]
    fn gene_set_groups_mcp_keeps_the_host_gate_and_returns_both_formats_without_saving() {
        assert!(tool_command_paths("op").contains(&"gene-sets compare-groups"));
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("existing project.json");
        let state_path = path.to_str().unwrap();
        ProjectState::default().save_to_path(state_path).unwrap();
        let before = fs::read(&path).unwrap();
        let operand = |id: &str| {
            json!({"report":{
                "schema":"gentle.gene_set_resolution.v1",
                "request":{"source_kind":"explicit_members","members":[id]},
                "requested_member_count":1, "resolved_member_count":1,
                "resolved_members":[{"gene_id":id}]
            }})
        };
        let mut args = json!({"operation":{"InspectGeneSetGroups":{
            "foreground":operand("G.1"), "background":operand("G.1"),
            "groups":[
                {"label":"First","source":operand("G.1")},
                {"label":"Second","source":operand("G.2")}
            ]
        }}});
        assert_eq!(op_tool_result(state_path, &args)["isError"], true);
        args["confirm"] = json!(true);
        let response = op_tool_result(state_path, &args);
        assert_ne!(response["isError"], true, "{response}");
        let report = &response["structuredContent"]["result"]["gene_set_groups"];
        assert_eq!(report["groups"][0]["status"], "id_only");
        assert_eq!(report["groups"][0]["overlap"]["foreground_hits"], 1);
        assert_eq!(report["groups"][1]["overlap"]["foreground_hits"], 0);
        assert!(report.get("tsv").is_none());
        args["operation"]["InspectGeneSetGroups"]["format"] = json!("tsv");
        let tsv = op_tool_result(state_path, &args);
        let projected = &tsv["structuredContent"]["result"]["gene_set_groups"];
        assert_eq!(projected["groups"], report["groups"]);
        assert!(
            projected["tsv"]
                .as_str()
                .unwrap()
                .starts_with("label\tstatus\t")
        );
        assert_eq!(fs::read(path).unwrap(), before);
    }

    #[test]
    fn gene_set_groups_catalog_mcp_matches_shell_and_preserves_input_files() {
        use crate::engine_shell::{execute_shell_command, parse_shell_line, quote_shell_arg};

        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("existing project.json");
        let state_path = path.to_str().unwrap();
        ProjectState::default().save_to_path(state_path).unwrap();
        let before = fs::read(&path).unwrap();
        let catalog = dir.path().join("lab's sets.gmt");
        let gmt = "Miss\tsecond\tG.2\r\nHit\tfirst\tG.1\r\n";
        fs::write(&catalog, gmt).unwrap();
        let operand = json!({"report":{
            "schema":"gentle.gene_set_resolution.v1",
            "request":{"source_kind":"explicit_members","members":["G.1"]},
            "requested_member_count":1,"resolved_member_count":1,
            "resolved_members":[{"gene_id":"G.1"}]
        }});
        let file = dir.path().join("input list.json");
        fs::write(&file, serde_json::to_vec(&operand["report"]).unwrap()).unwrap();
        let source = quote_shell_arg(&format!("@{}", file.display()));
        let line = format!(
            "gene-sets compare-groups {source} {source} --group-catalog {} --member-kind gene_id --provider-id lab --provider-version v1 --list-id Hit --list-id Miss --format tsv",
            quote_shell_arg(catalog.to_str().unwrap())
        );
        let command = parse_shell_line(&line).unwrap();
        assert!(!command.is_state_mutating());
        let shell = execute_shell_command(&mut crate::engine::GentleEngine::new(), &command).unwrap();
        assert!(!shell.state_changed);
        let mut args = json!({"operation":{"InspectGeneSetGroups":{
            "foreground":operand, "background":operand, "format":"tsv",
            "catalog":{"path":catalog,"member_kind":"gene_id","provider_id":"lab",
                "provider_version":"v1","list_ids":["Hit","Miss"]}
        }}});
        assert_eq!(op_tool_result(state_path, &args)["isError"], true);
        args["confirm"] = json!(true);
        let response = op_tool_result(state_path, &args);
        assert_ne!(response["isError"], true, "{response}");
        let report = &response["structuredContent"]["result"]["gene_set_groups"];
        assert_eq!(report, &shell.output["result"]["gene_set_groups"]);
        assert_eq!(report["groups"][0]["overlap"]["foreground_hits"], 1);
        assert_eq!(report["groups"][1]["overlap"]["foreground_hits"], 0);
        assert!(report["tsv"].as_str().unwrap().contains("\nHit\tid_only\ttrue\t1\t1\t1\t1\t"));
        assert_eq!(fs::read(path).unwrap(), before);
        assert_eq!(fs::read_to_string(catalog).unwrap(), gmt);
    }

    #[test]
    fn g19_mcp_and_shell_replay_the_same_read_only_junction_evidence() {
        use crate::engine::GentleEngine;
        use crate::engine_shell::{execute_shell_command, parse_shell_line, quote_shell_arg};
        let dir = tempfile::tempdir().unwrap();
        let state = dir.path().join("junction project.json");
        let path = state.to_str().unwrap();
        let (mut engine, mut req, j1, fasta) = GentleEngine::synthetic_probe_junctions(dir.path());
        let file = GentleEngine::freeze_test_heatmap(dir.path(), &req.reports.take().unwrap());
        req.comparison = Some(file.display().to_string());
        engine.state().save_to_path(path).unwrap();
        let before = fs::read(&state).unwrap();
        let journal = engine.journal_len();
        let audit = dir.path().join("audit.json");
        fs::write(&audit, serde_json::to_vec(&req.probe_audit).unwrap()).unwrap();
        for format in ["json", "tsv", "svg"] {
            let cmd = parse_shell_line(&format!(
                "gene-sets probe-junctions forward --comparison {} --group Target --column B --column A \
                 --probe-audit {} --junction-report {} --reference-fasta {} --format {format}",
                quote_shell_arg(file.to_str().unwrap()), quote_shell_arg(&format!("@{}", audit.display())),
                quote_shell_arg(&j1), quote_shell_arg(&fasta)
            )).unwrap();
            let run = execute_shell_command(&mut engine, &cmd).unwrap();
            assert!(!run.state_changed);
            assert_eq!(engine.journal_len(), journal);
            let mut args = json!({"operation":{"InspectProbeJunctions":{
                "seq_id":"forward","request":req,"junction_report":j1,"reference_fasta":fasta
            }}});
            args["operation"]["InspectProbeJunctions"]["request"]["format"] = json!(format);
            assert_eq!(op_tool_result(path, &args)["isError"], true);
            args["confirm"] = json!(true);
            let response = op_tool_result(path, &args);
            assert_ne!(response["isError"], true, "{response}");
            let report = &response["structuredContent"]["result"]["probe_junctions"];
            assert_eq!(report, &run.output["result"]["probe_junctions"]);
            assert_eq!(report["rows"][0]["status"], "exact");
            args["operation"]["InspectProbeJunctions"]["request"]["range_1based"] = json!([1, 10]);
            assert_eq!(op_tool_result(path, &args)["isError"], true);
            assert_eq!(fs::read(&state).unwrap(), before);
        }
    }

    #[test]
    fn g17_mcp_replays_same_matrix_as_shell_without_modifying_the_saved_project() {
        use crate::engine::GentleEngine;
        use crate::engine_shell::{execute_shell_command, parse_shell_line, quote_shell_arg};

        let dir = tempfile::tempdir().unwrap();
        let state = dir.path().join("matrix project.json");
        let path = state.to_str().unwrap();
        let mut engine = GentleEngine::synthetic_probe_transcript_project();
        engine.state().save_to_path(path).unwrap();
        let before = fs::read(&state).unwrap();
        let source = GentleEngine::synthetic_probe_audit(dir.path());
        let file = GentleEngine::freeze_test_heatmap(dir.path(), &source.reports);
        let audit = source.probe_audit.unwrap();
        let payload = dir.path().join("audit request.json");
        fs::write(&payload, serde_json::to_vec(&audit).unwrap()).unwrap();
        for format in ["json", "tsv", "svg"] {
            let command = parse_shell_line(&format!(
                "gene-sets probe-transcripts a --comparison {} --group Target --probe-audit {} \
                 --column {} --column {} --scale-max 3 --format {format}",
                quote_shell_arg(file.to_str().unwrap()),
                quote_shell_arg(&format!("@{}", payload.display())),
                quote_shell_arg("Sample 2"), quote_shell_arg("Sample 0")
            )).unwrap();
            let run = execute_shell_command(&mut engine, &command).unwrap();
            assert!(!run.state_changed);
            let mut args = json!({"operation":{"InspectProbeTranscriptMatrix":{"seq_id":"a","request":{
                "comparison":file,"group":"Target","probe_audit":audit,
                "columns":["Sample 2","Sample 0"],"scale_max":3.0,"format":format
            }}}});
            assert_eq!(op_tool_result(path, &args)["isError"], true);
            args["confirm"] = json!(true);
            let response = op_tool_result(path, &args);
            assert_ne!(response["isError"], true, "{response}");
            let matrix = &response["structuredContent"]["result"]["probe_transcript_matrix"];
            assert_eq!(matrix, &run.output["result"]["probe_transcript_matrix"]);
            assert_eq!(matrix["rows"][1]["scope"], "one_of_many");
            args["operation"]["InspectProbeTranscriptMatrix"]["request"]["range_1based"] = json!([1, 10]);
            assert_eq!(op_tool_result(path, &args)["isError"], true);
            assert_eq!(fs::read(&state).unwrap(), before);
        }
    }

    #[test]
    fn g16_mcp_matches_shell_for_three_formats_and_preserves_saved_project() {
        use crate::engine::GentleEngine;
        use crate::engine_shell::{execute_shell_command, parse_shell_line, quote_shell_arg};

        let dir = tempfile::tempdir().unwrap();
        let state = dir.path().join("unchanged project.json");
        let path = state.to_str().unwrap();
        let mut engine = GentleEngine::synthetic_probe_project();
        engine.state().save_to_path(path).unwrap();
        let before = fs::read(&state).unwrap();
        let source = GentleEngine::synthetic_probe_audit(dir.path());
        let file = GentleEngine::freeze_test_heatmap(dir.path(), &source.reports);
        let audit = source.probe_audit.unwrap();
        let payload = dir.path().join("Probe audit.json");
        fs::write(&payload, serde_json::to_vec(&audit).unwrap()).unwrap();
        for format in ["json", "tsv", "svg"] {
            let command = parse_shell_line(&format!(
                "gene-sets expression-map b --comparison {} --group Target --probe-audit {} \
                 --column {} --column {} --range 11..11 --scale-max 4 --format {format}",
                quote_shell_arg(file.to_str().unwrap()),
                quote_shell_arg(&format!("@{}", payload.display())),
                quote_shell_arg("Sample 2"), quote_shell_arg("Sample 0")
            )).unwrap();
            let run = execute_shell_command(&mut engine, &command).unwrap();
            assert!(!run.state_changed);
            let mut args = json!({"operation":{"InspectGeneExpressionMap":{"seq_id":"b","request":{
                "comparison":file,"group":"Target","probe_audit":audit,
                "columns":["Sample 2","Sample 0"],"range_1based":[11,11],"scale_max":4.0,
                "format":format
            }}}});
            assert_eq!(op_tool_result(path, &args)["isError"], true);
            args["confirm"] = json!(true);
            let response = op_tool_result(path, &args);
            assert_ne!(response["isError"], true, "{response}");
            let report = &response["structuredContent"]["result"]["gene_expression_map"];
            assert_eq!(report, &run.output["result"]["gene_expression_map"]);
            assert_eq!(report["lanes"][0]["probes"][1]["placement"], "first_edge_only");
            args["operation"]["InspectGeneExpressionMap"]["seq_id"] = json!("c");
            assert_eq!(op_tool_result(path, &args)["isError"], true);
            assert_eq!(fs::read(&state).unwrap(), before);
        }
    }

    #[test]
    fn g13_mcp_replays_same_annotation_audit_as_shell_without_project_writes() {
        use crate::engine::GentleEngine;
        use crate::engine_shell::{execute_shell_command, parse_shell_line, quote_shell_arg};

        let dir = tempfile::tempdir().unwrap();
        let state = dir.path().join("unchanged project.json");
        let path = state.to_str().unwrap();
        ProjectState::default().save_to_path(path).unwrap();
        let before = fs::read(&state).unwrap();
        let request = GentleEngine::synthetic_probe_audit(dir.path());
        let file = GentleEngine::freeze_test_heatmap(dir.path(), &request.reports);
        let audit = request.probe_audit.unwrap();
        let payload = dir.path().join("Probe audit.json");
        fs::write(&payload, serde_json::to_vec(&audit).unwrap()).unwrap();
        let command = parse_shell_line(&format!(
            "gene-sets gene-heatmap --comparison {} --group Target --probe-audit {}",
            quote_shell_arg(file.to_str().unwrap()),
            quote_shell_arg(&format!("@{}", payload.display()))
        )).unwrap();
        let run = execute_shell_command(&mut GentleEngine::new(), &command).unwrap();
        assert!(!run.state_changed);
        let mut args = json!({"operation":{"InspectGeneHeatmap":{"request":{
            "comparison":file,"group":"Target","probe_audit":audit
        }}}});
        assert_eq!(op_tool_result(path, &args)["isError"], true);
        args["confirm"] = json!(true);
        let response = op_tool_result(path, &args);
        assert_ne!(response["isError"], true, "{response}");
        let result = &response["structuredContent"]["result"]["gene_heatmap"];
        assert_eq!(result, &run.output["result"]["gene_heatmap"]);
        assert_eq!(result["probe_audit"]["rows"][1]["coordinates"]["geometry"]["junction"],
            json!([190,111]));
        args["operation"]["InspectGeneHeatmap"]["request"]["probe_audit"]["expected_coordinates_sha256"] =
            json!("sha256:wrong");
        assert_eq!(op_tool_result(path, &args)["isError"], true);
        assert_eq!(fs::read(state).unwrap(), before);
    }

    #[test]
    fn g12_mcp_shared_genes_matches_shell_from_comparison_in_all_formats() {
        use crate::engine::GentleEngine;
        use crate::engine_shell::{execute_shell_command, parse_shell_line, quote_shell_arg};

        let dir = tempfile::tempdir().unwrap();
        let state = dir.path().join("unchanged project.json");
        let path = state.to_str().unwrap();
        ProjectState::default().save_to_path(path).unwrap();
        let before = fs::read(&state).unwrap();
        let request = GentleEngine::synthetic_shared_genes(dir.path());
        let file = GentleEngine::freeze_test_heatmap(dir.path(), &request.reports);
        let saved = fs::read(&file).unwrap();
        let quoted = quote_shell_arg(file.to_str().unwrap());
        for format in ["json", "tsv", "svg"] {
            let command = parse_shell_line(&format!(
                "gene-sets heatmap --view shared-genes --comparison {quoted} --format {format}"
            )).unwrap();
            let run = execute_shell_command(&mut GentleEngine::new(), &command).unwrap();
            assert!(!run.state_changed);
            let mut args = json!({"operation":{"InspectGeneSetHeatmap":{"request":{
                "view":"shared_genes","comparison":file,"format":format
            }}}});
            assert_eq!(op_tool_result(path, &args)["isError"], true);
            args["confirm"] = json!(true);
            let response = op_tool_result(path, &args);
            assert_ne!(response["isError"], true, "{response}");
            let report = &response["structuredContent"]["result"]["gene_set_heatmap"];
            assert_eq!(report, &run.output["result"]["gene_set_heatmap"]);
            assert_eq!(report["shared_genes"]["pairs"][0]["gene_ids"], json!(["A"]));
            assert_eq!(report["tsv"].is_string(), format == "tsv");
            assert_eq!(report["svg"].is_string(), format == "svg");
        }
        assert_eq!(fs::read(state).unwrap(), before);
        assert_eq!(fs::read(file).unwrap(), saved);
    }

    #[test]
    fn g11_mcp_replays_both_heatmaps_like_the_shell_in_all_formats() {
        use crate::engine::GentleEngine;
        use crate::engine_shell::{execute_shell_command, parse_shell_line, quote_shell_arg};

        let dir = tempfile::tempdir().unwrap();
        let state = dir.path().join("unchanged project.json");
        let state_path = state.to_str().unwrap();
        ProjectState::default().save_to_path(state_path).unwrap();
        let before = fs::read(&state).unwrap();
        let sources = GentleEngine::synthetic_gene_heatmap(dir.path());
        let file = GentleEngine::freeze_test_heatmap(dir.path(), &sources.reports);
        let saved = fs::read(&file).unwrap();
        let quoted = quote_shell_arg(file.to_str().unwrap());
        for format in ["json", "tsv", "svg"] {
            for (command, key, operation) in [
                (
                    "heatmap",
                    "gene_set_heatmap",
                    json!({"InspectGeneSetHeatmap":{"request":{
                        "comparison":file,"format":format
                    }}}),
                ),
                (
                    "gene-heatmap --group Target --filter conflicts --search C2 --sort conflicts-first",
                    "gene_heatmap",
                    json!({"InspectGeneHeatmap":{"request":{
                        "comparison":file,"group":"Target","format":format,
                        "options":{"filter":"conflicts","search":"C2","sort":"conflicts_first"}
                    }}}),
                ),
            ] {
                let line = format!("gene-sets {command} --comparison {quoted} --format {format}");
                let shell = parse_shell_line(&line).unwrap();
                let run = execute_shell_command(&mut GentleEngine::new(), &shell).unwrap();
                assert!(!run.state_changed);
                let mut args = json!({"operation":operation});
                assert_eq!(op_tool_result(state_path, &args)["isError"], true);
                args["confirm"] = json!(true);
                let response = op_tool_result(state_path, &args);
                assert_ne!(response["isError"], true, "{response}");
                let report = &response["structuredContent"]["result"][key];
                assert_eq!(report, &run.output["result"][key]);
                assert_eq!(report["svg"].is_string(), format == "svg");
                assert_eq!(report["tsv"].is_string(), format == "tsv");
                let digest = report["columns"][0]["sha256"].as_str().unwrap();
                if format != "json" {
                    assert!(report[format].as_str().unwrap().contains(digest));
                }
                if key == "gene_heatmap" {
                    assert_eq!(report["rows"].as_array().unwrap().len(), 1);
                    assert_eq!(report["rows"][0]["gene_id"], "C");
                    assert_eq!(report["rows"][0]["cells"][0]["status"], "conflict");
                    assert_eq!(report["scale_max"], 2.0);
                } else {
                    assert_eq!(report["metric"], "adjusted_p");
                    assert_eq!(report["scale_max"], 5.5);
                }
            }
        }
        assert_eq!(before, fs::read(state).unwrap());
        assert_eq!(saved, fs::read(file).unwrap());
    }

    #[test]
    fn g11_mcp_refuses_mixed_or_modified_inputs_without_creating_state() {
        use crate::engine::GentleEngine;
        let dir = tempfile::tempdir().unwrap();
        let state = dir.path().join("absent.json");
        let request = GentleEngine::synthetic_heatmap_request(dir.path());
        let path = GentleEngine::freeze_test_heatmap(dir.path(), &request.reports);
        let call = |request: &Value| {
            op_tool_result(state.to_str().unwrap(), &json!({
                "confirm":true,"operation":{"InspectGeneSetHeatmap":{"request":request}}
            }))
        };
        let valid = json!({"comparison":path});
        assert_ne!(call(&valid)["isError"], true);
        assert_eq!(call(&json!({"comparison":path,"reports":[]}))["isError"], true);
        let mut saved: Value = serde_json::from_slice(&fs::read(&path).unwrap()).unwrap();
        saved["reports"][0]["input"]["label"] = json!("Edited");
        fs::write(&path, serde_json::to_vec(&saved).unwrap()).unwrap();
        let refused = call(&valid);
        assert_eq!(refused["isError"], true);
        assert!(refused.to_string().contains("manifest checksum"));
        assert!(!state.exists());
    }

    #[test]
    fn gene_heatmap_mcp_matches_shell_for_three_formats_and_keeps_project_bytes() {
        use crate::engine::GentleEngine;
        use crate::engine_shell::{execute_shell_command, parse_shell_line, quote_shell_arg};

        assert!(tool_command_paths("op").contains(&"gene-sets gene-heatmap"));
        let dir = tempfile::tempdir().unwrap();
        let state = dir.path().join("project.json");
        let path = state.to_str().unwrap();
        ProjectState::default().save_to_path(path).unwrap();
        let before = fs::read(&state).unwrap();
        let mut req = GentleEngine::synthetic_gene_heatmap(dir.path());
        req.reports[0].label = "Lab's first".into();
        let mut base = "gene-sets gene-heatmap --group Target --filter multiple --sort conflicts-first --search C2 --scale-max 0.5".to_owned();
        for input in &req.reports {
            base.push_str(&format!(" --report {} {}", quote_shell_arg(&input.label), quote_shell_arg(&input.path)));
        }
        for format in ["json", "tsv", "svg"] {
            let command = parse_shell_line(&format!("{base} --format {format}")).unwrap();
            let run = execute_shell_command(&mut GentleEngine::new(), &command).unwrap();
            assert!(!run.state_changed);
            let mut args = json!({"operation":{"InspectGeneHeatmap":{"request":{
                "reports":req.reports,"group":"Target","format":format,
                "options":{"filter":"multiple","sort":"conflicts_first","search":"C2","scale_max":0.5}
            }}}});
            assert_eq!(op_tool_result(path, &args)["isError"], true);
            args["confirm"] = json!(true);
            let response = op_tool_result(path, &args);
            assert_ne!(response["isError"], true, "{response}");
            let report = &response["structuredContent"]["result"]["gene_heatmap"];
            assert_eq!(report, &run.output["result"]["gene_heatmap"]);
            assert_eq!(report["rows"][0]["cells"][0]["status"], "conflict");
            assert_eq!(report["rows"][0]["cells"][0]["features"][1]["log_fc"], -2.0);
            assert_eq!(report["svg"].is_string(), format == "svg");
            assert_eq!(report["tsv"].is_string(), format == "tsv");
        }
        assert_eq!(fs::read(state).unwrap(), before);
    }

    #[test]
    fn gene_set_heatmap_mcp_matches_quoted_shell_in_all_formats_without_project_edits() {
        use crate::engine::GentleEngine;
        use crate::engine_shell::{execute_shell_command, parse_shell_line, quote_shell_arg};

        assert!(tool_command_paths("op").contains(&"gene-sets heatmap"));
        let dir = tempfile::tempdir().unwrap();
        let state = dir.path().join("project.json");
        let path = state.to_str().unwrap();
        ProjectState::default().save_to_path(path).unwrap();
        let before = fs::read(&state).unwrap();
        let mut request = GentleEngine::synthetic_heatmap_request(dir.path());
        request.reports[0].label = "Lab's first".into();
        request.metric = gentle_protocol::gene_set_heatmap::HeatmapMetric::AdjustedP;
        request.scale_max = Some(3.0);
        let mut base = "gene-sets heatmap --metric adjusted-p --scale-max 3".to_owned();
        for input in &request.reports {
            base.push_str(&format!(" --report {} {}", quote_shell_arg(&input.label), quote_shell_arg(&input.path)));
        }
        for format in ["json", "tsv", "svg"] {
            let command = parse_shell_line(&format!("{base} --format {format}")).unwrap();
            let run = execute_shell_command(&mut GentleEngine::new(), &command).unwrap();
            assert!(!run.state_changed);
            let mut args = json!({"operation":{"InspectGeneSetHeatmap":{"request":request}}});
            args["operation"]["InspectGeneSetHeatmap"]["request"]["format"] = json!(format);
            assert_eq!(op_tool_result(path, &args)["isError"], true);
            args["confirm"] = json!(true);
            let response = op_tool_result(path, &args);
            assert_ne!(response["isError"], true, "{response}");
            let report = &response["structuredContent"]["result"]["gene_set_heatmap"];
            assert_eq!(report, &run.output["result"]["gene_set_heatmap"]);
            assert_eq!(report["metric"], "adjusted_p");
            assert_eq!(report["rows"][0]["cells"][0]["source"]["overlap"]["foreground_hits"], 1);
            assert_eq!(report["svg"].is_string(), format == "svg");
            assert_eq!(report["tsv"].is_string(), format == "tsv");
        }
        assert_eq!(fs::read(state).unwrap(), before);
    }

    #[test]
    fn gene_set_groups_limma_mcp_matches_quoted_shell_and_keeps_project_unchanged() {
        use crate::engine_shell::{execute_shell_command, parse_shell_line, quote_shell_arg};

        let dir = tempfile::tempdir().unwrap();
        let state = dir.path().join("project.json");
        let path = state.to_str().unwrap();
        ProjectState::default().save_to_path(path).unwrap();
        let before = fs::read(&state).unwrap();
        let fit = dir.path().join("lab's contrast.tsv");
        let annotation = dir.path().join("feature map.tsv");
        let catalog = dir.path().join("group catalog.gmt");
        let request = dir.path().join("lab's request.json");
        fs::write(&fit, "feature_id\tlogFC\tadj.P.Val\r\n1\t2\t0.01\r\n2\t0\t0.5\r\n").unwrap();
        fs::write(&annotation, "feature_id\tgene_id\r\n2\tB\r\n1\tA\r\n").unwrap();
        fs::write(&catalog, "Hit\tna\tA\n").unwrap();
        let limma = json!({"contrast_path":fit,"annotation_path":annotation,
            "contrast":"treated-control","gene_column":"gene_id","direction":"up",
            "min_abs_logfc":1.0,"max_adj_p":0.05});
        fs::write(&request, serde_json::to_vec(&limma).unwrap()).unwrap();
        let base = format!("gene-sets compare-groups --limma {}",
            quote_shell_arg(&format!("@{}", request.display())));
        for invalid in ["--format tsv", "--enrichment hypergeometric-bh", "--limma x", "fg bg"] {
            assert!(parse_shell_line(&format!("{base} {invalid}")).is_err());
        }
        let line = format!(
            "{base} --group-catalog {} --member-kind gene_id --provider-id lab --provider-version v1 --enrichment hypergeometric-bh --format tsv",
            quote_shell_arg(catalog.to_str().unwrap())
        );
        let command = parse_shell_line(&line).unwrap();
        let shell = execute_shell_command(&mut crate::engine::GentleEngine::new(), &command).unwrap();
        assert!(!shell.state_changed);
        let mut args = json!({"operation":{"InspectGeneSetGroups":{
            "limma":limma,"format":"tsv","enrichment":"hypergeometric_bh",
            "catalog":{"path":catalog,"member_kind":"gene_id","provider_id":"lab","provider_version":"v1"}
        }}});
        assert_eq!(op_tool_result(path, &args)["isError"], true);
        args["confirm"] = json!(true);
        let response = op_tool_result(path, &args);
        assert_ne!(response["isError"], true, "{response}");
        let report = &response["structuredContent"]["result"]["gene_set_groups"];
        assert_eq!(report, &shell.output["result"]["gene_set_groups"]);
        assert_eq!(report["groups"][0]["overlap"]["foreground_hits"], 1);
        assert_eq!(report["groups"][0]["enrichment"]["status"], "id_only");
        assert_eq!(report["limma"]["features"][0]["gene_id"], "A");
        assert_eq!(fs::read(state).unwrap(), before);
    }

    #[test]
    fn gene_set_groups_enrichment_mcp_matches_shell_for_a_complete_reference() {
        use crate::engine_shell::{execute_shell_command, parse_shell_line, quote_shell_arg};

        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("existing project.json");
        let state_path = path.to_str().unwrap();
        ProjectState::default().save_to_path(state_path).unwrap();
        let before = fs::read(&path).unwrap();
        let make = |name: &str, ids: &[&str]| {
            let report = json!({
                "schema":"gentle.gene_set_resolution.v1",
                "contexts":[{"context_id":"ref","annotation_source":"toy","annotation_release":"1",
                    "assembly_accession":"example.1","organism":"synthetic"}],
                "default_context_id":"ref",
                "request":{"source_kind":"explicit_members","members":ids},
                "requested_member_count":ids.len(), "resolved_member_count":ids.len(),
                "resolved_members":ids.iter().map(|id| json!({"gene_id":id})).collect::<Vec<_>>()
            });
            let file = dir.path().join(name);
            fs::write(&file, serde_json::to_vec(&report).unwrap()).unwrap();
            (quote_shell_arg(&format!("@{}",file.display())),json!({"report":report}))
        };
        let (selected,fg) = make("chosen list.json",&["A"]);
        let (all,bg) = make("all genes.json",&["A","B","C","D"]);
        let command = parse_shell_line(&format!(
            "gene-sets compare-groups {selected} {all} --group example {selected} --enrichment hypergeometric-bh --format tsv"
        )).unwrap();
        let shell = execute_shell_command(&mut crate::engine::GentleEngine::new(), &command).unwrap();
        assert!(!shell.state_changed);
        let args = json!({"confirm":true,"operation":{"InspectGeneSetGroups":{
            "foreground":fg,"background":bg,"groups":[{"label":"example","source":fg}],
            "enrichment":"hypergeometric_bh","format":"tsv"
        }}});
        let response = op_tool_result(state_path,&args);
        assert_ne!(response["isError"],true,"{response}");
        let report = &response["structuredContent"]["result"]["gene_set_groups"];
        assert_eq!(report,&shell.output["result"]["gene_set_groups"]);
        assert_eq!(report["enrichment"]["tested_count"],1);
        let stats = &report["groups"][0]["enrichment"]["statistics"];
        assert!((stats["adjusted_p_value"].as_f64().unwrap()-0.25).abs() < 1e-12);
        assert_eq!(stats["fold_enrichment"],4.0);
        assert_eq!(fs::read(path).unwrap(),before);
    }

    #[test]
    fn gene_set_background_mcp_preserves_project_and_matches_exact_id_only() {
        assert!(tool_command_paths("op").contains(&"gene-sets check-background"));
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("existing project.json");
        let state_path = path.to_str().unwrap();
        ProjectState::default().save_to_path(state_path).unwrap();
        let before = fs::read(&path).unwrap();
        let operand = |id: &str| json!({"report":{
            "schema":"gentle.gene_set_resolution.v1",
            "request":{"source_kind":"explicit_members","members":[id]},
            "requested_member_count":1, "resolved_member_count":1,
            "resolved_members":[{"symbol":"synthetic","gene_id":id}]
        }});
        let response = op_tool_result(state_path, &json!({
            "confirm":true, "operation":{"InspectGeneSetBackground":{
                "foreground":operand("G.1"), "background":operand("G.2")
            }}
        }));
        assert_ne!(response["isError"], true, "{response}");
        let report = &response["structuredContent"]["result"]["gene_set_background"];
        assert_eq!(report["context_comparison"], "incomplete");
        assert_eq!(report["id_overlap"]["foreground_only_gene_ids"], json!(["G.1"]));
        assert_eq!(report["ambiguous_symbols"]["synthetic"], json!(["G.1", "G.2"]));
        assert_eq!(fs::read(path).unwrap(), before);
    }

    #[test]
    fn bench_calculation_mcp_uses_shared_result_without_creating_a_project() {
        let dir = tempfile::tempdir().unwrap();
        let project_path = dir.path().join("not-created.json");
        let response = op_tool_result(project_path.to_str().unwrap(), &json!({
            "confirm":true, "operation":{"ComputeBenchCalculation":{"request":{
                "kind":"mass_to_amount", "mass":{"value":100,"unit":"ng"},
                "molar_mass_g_per_mol":50000,"output_unit":"pmol"
            }}}
        }));
        assert_ne!(response["isError"], true, "{response}");
        let report = &response["structuredContent"]["result"]["bench_calculation"];
        assert_eq!(report["schema"], "gentle.bench_calculation.v1");
        assert_eq!(report["result"]["amount"]["unit"], "pmol");
        assert!((report["result"]["amount"]["value"].as_f64().unwrap() - 2.0).abs() < 1e-10);

        let response = op_tool_result(project_path.to_str().unwrap(), &json!({
            "confirm":true, "operation":{"ComputeBenchCalculation":{"request":{
                "kind":"nucleic_acid_conversion",
                "nucleic_acid":{
                    "molecule":"single_stranded_rna", "ends":"hydroxyl",
                    "counts":{"a":1,"u":1}
                },
                "conversion":{"kind":"amount_to_mass","amount":{"value":1,"unit":"pmol"},"output_unit":"ng"}
            }}}
        }));
        assert_ne!(response["isError"], true, "{response}");
        let report = &response["structuredContent"]["result"]["bench_calculation"];
        assert_eq!(report["nucleic_acid_molar_mass"]["input_strand_bases"], 2);
        assert_eq!(report["nucleic_acid_molar_mass"]["strand_count"], 1);
        assert_eq!(report["result"]["mass"]["unit"], "ng");
        assert!((report["result"]["mass"]["value"].as_f64().unwrap() - 0.5734166).abs() < 1e-10);
        assert!(!project_path.exists());
    }

    #[test]
    fn bench_protein_conversion_mcp_returns_mass_from_molarity_without_writes() {
        let dir = tempfile::tempdir().unwrap();
        let project_path = dir.path().join("not-created.json");
        let response = op_tool_result(project_path.to_str().unwrap(), &json!({
            "confirm": true,
            "operation": {"ComputeBenchCalculation": {"request": {
                "kind": "protein_conversion",
                "sequence": "AG",
                "conversion": {
                    "kind": "mass_from_molarity",
                    "molarity": {"value": 20, "unit": "nM"},
                    "final_volume": {"value": 50, "unit": "uL"},
                    "output_unit": "ng"
                }
            }}}
        }));
        assert_ne!(response["isError"], true, "{response}");
        let report = &response["structuredContent"]["result"]["bench_calculation"];
        assert_eq!(report["protein_molar_mass"]["residue_count"], 2);
        assert_eq!(report["result"]["mass"]["unit"], "ng");
        let mass = report["result"]["mass"]["value"].as_f64().unwrap();
        assert!((mass - 0.14614598).abs() < 1e-8, "got {mass} ng");
        assert!(!project_path.exists());
    }

    #[test]
    fn restriction_digest_gel_preview_mcp_preserves_project_bytes() {
        let root = tempfile::tempdir().unwrap();
        let project_path = root.path().join("digest preview project.json");
        let state_path = project_path.to_str().unwrap();
        let mut project = ProjectState::default();
        let mut dna = crate::dna_sequence::DNAsequence::from_sequence("TTCAAAAAAGAA").unwrap();
        dna.set_circular(true);
        project.sequences.insert("template".into(), dna);
        project.save_to_path(state_path).unwrap();
        let before = fs::read(&project_path).unwrap();
        let result = op_tool_result(state_path, &json!({
            "confirm":true,
            "operation":{"PreviewRestrictionDigestGel":{"request":{
                "seq_id":"template","enzymes":["EcoRI"]
            }}}
        }));
        assert_ne!(result["isError"], true, "{result}");
        let report = &result["structuredContent"]["result"]["restriction_digest_gel"];
        assert_eq!(report["schema"], "gentle.restriction_digest_gel.v1");
        assert_eq!(report["fragments"].as_array().unwrap().len(), 1);
        assert_eq!(report["fragments"][0]["topology"], "linear");
        assert!(report["theoretical_molarity_per_fragment_um"].is_null());
        assert!(report.get("svg").is_none());
        assert_eq!(fs::read(project_path).unwrap(), before);
    }

    #[test]
    fn primer_library_mcp_preview_requires_confirmation_and_preserves_input_bytes() {
        // Inline synthetic nucleotide and primer strings; no biological assay.
        let root = tempfile::tempdir().unwrap();
        let project_path = root.path().join("preview project.json");
        let csv_path = root.path().join("primer table.tsv");
        let mut project = ProjectState::default();
        project.sequences.insert("target".into(), crate::dna_sequence::DNAsequence::from_sequence("ACGACCTAACG").unwrap());
        project.save_to_path(project_path.to_str().unwrap()).unwrap();
        let before = fs::read(&project_path).unwrap();
        let tsv = b"Name\tSequence\r\nFirst\tACCT\r\n";
        fs::write(&csv_path, tsv).unwrap();
        let operation = json!({"PreviewPrimerLibrary":{"request":{"path":csv_path,"seq_ids":["target"]}}});
        let state_path = project_path.to_str().unwrap();
        let denied = op_tool_result(state_path, &json!({"operation":operation}));
        assert_eq!(denied["isError"], true);
        // An invalid scope ensures this assertion cannot issue a live request
        // even if the outer confirmation guard regresses.
        let online = json!({"PreviewPrimerLibrary":{"request":{
            "qprimerdb":{"organism_key":"invalid-test-scope","ncbi_gene_id":999999},
            "seq_ids":["target"]
        }}});
        let denied_online = op_tool_result(state_path, &json!({"operation":online}));
        assert_eq!(denied_online["isError"], true);
        assert!(denied_online.to_string().contains("confirm=true"), "{denied_online}");
        let response = op_tool_result(state_path, &json!({"confirm":true,"operation":operation}));
        assert_ne!(response["isError"], true, "{response}");
        let report = &response["structuredContent"]["result"]["primer_library_preview"];
        assert_eq!(report["schema"], "gentle.primer_library_preview.v1");
        assert_eq!(report["primers"][0]["matches"][0]["status"], "unique");
        assert_eq!(fs::read(project_path).unwrap(), before);
        assert_eq!(fs::read(csv_path).unwrap(), tsv);
    }

    #[test]
    fn project_search_mcp_inspects_a_returned_target_without_saving() {
        let root = tempfile::tempdir().unwrap();
        let project_path = root.path().join("loaded project.json");
        let path = project_path.to_str().unwrap();
        let mut project = ProjectState::default();
        project.sequences.insert(
            "synthetic-record".into(),
            crate::dna_sequence::DNAsequence::from_sequence("ACGT").unwrap(),
        );
        project.save_to_path(path).unwrap();
        let before = fs::read(&project_path).unwrap();
        let response = op_tool_result(path, &json!({"confirm":true,"operation":{
            "SearchProject":{"request":{"action":"search","query":"synthetic-record"}}
        }}));
        assert_ne!(response["isError"], true, "{response}");
        let result = &response["structuredContent"]["result"]["project_search"];
        assert_eq!(result["total_matches"], 1);
        let target = &result["hits"][0]["target"];
        let response = op_tool_result(path, &json!({"confirm":true,"operation":{
            "SearchProject":{"request":{"action":"inspect","target":target}}
        }}));
        assert_ne!(response["isError"], true, "{response}");
        let detail = &response["structuredContent"]["result"]["project_search"]["detail"];
        assert_eq!(&detail["target"], target);
        assert_eq!(fs::read(project_path).unwrap(), before);
    }

    #[test]
    fn observed_sam_mcp_reports_offline_inspection_and_approval_preserve_state_bytes() {
        let (root, request) = GentleEngine::observed_sam_test_fixture();
        let state = root.path().join("SAM project.json");
        ProjectState::default().save_to_path(&state.display().to_string()).unwrap();
        let before = fs::read(&state).unwrap();
        let operation = json!({"SummarizeObservedTranscriptStructuresFromSam":{"request":request}});
        let denied = op_tool_result(&state.display().to_string(), &json!({"operation":operation}));
        assert_eq!(denied["isError"], true);
        assert!(!Path::new(&request.output_dir).exists());
        let result = op_tool_result(&state.display().to_string(), &json!({"confirm":true,"operation":operation}));
        assert_ne!(result["isError"], true, "{result}");
        let binding = &result["structuredContent"]["observed_sam_result"];
        assert_eq!(binding["schema"], "gentle.observed_sam_structures_result_binding.v1");
        assert_eq!(binding["outcome"], "completed");
        for source in [&request.sam, &request.dictionary, &request.manifest] {
            fs::remove_file(&source.path).unwrap();
        }
        for source in &request.annotation_sources {
            if let crate::engine::ObservedSamAnnotationBinding::Normalized { annotation, .. } = source {
                fs::remove_file(&annotation.path).unwrap();
            }
        }
        let inspected = op_tool_result(&state.display().to_string(), &json!({"confirm":true,"operation":{
            "InspectObservedTranscriptStructuresFromSam":{"path":binding["report_path"],"expected_result":binding,
                "table":"alignment_observations.tsv","rows":2,"verify_artifacts":true}
        }}));
        assert_ne!(inspected["isError"], true, "{inspected}");
        assert_eq!(inspected["structuredContent"]["result"]["observed_sam_inspection"]["rows"].as_array().unwrap().len(), 2);
        assert_eq!(before, fs::read(&state).unwrap());
        for path in ["rna-reads transcript-structures-from-sam", "rna-reads transcript-structures-from-sam-show", "rna-reads transcript-structures-from-sam-cancel"] {
            assert!(tool_command_paths("op").contains(&path));
        }
    }

    #[test]
    fn read_end_mcp_discovery_inspection_and_additive_confirmation_keep_project_absent() {
        let (root, report, view) = crate::rna_read_ends::saved_read_end_test_fixture();
        let legacy = crate::rna_read_ends::Command::Inspect { report, view };
        for (root, command) in [
            (root, legacy),
            crate::rna_read_ends::saved_locus_inspection_fixture(),
        ] {
            let state = root.path().join("not-created MCP project.json");
            let expected =
                crate::rna_read_ends::execute(&GentleEngine::new(), command.clone(), &mut |_| true)
                    .unwrap();
            if expected["page"]["schema"] == "gentle.rna_read_end_locus_page.v1" {
                assert!(!expected["page"]["reads"].as_array().unwrap().is_empty());
            } else {
                assert!(
                    expected["page"]["orientation_summary"]["units_with_terminal_t"]
                        .as_u64()
                        .unwrap()
                        > 0
                );
            }
            let operation = Operation::RnaReadEnds {
                command: Box::new(command),
            };
            let denied = op_tool_result(state.to_str().unwrap(), &json!({"operation":operation}));
            assert_eq!(denied["isError"], true);
            assert!(!state.exists());
            let allowed = op_tool_result(
                state.to_str().unwrap(),
                &json!({"confirm":true,"operation":operation}),
            );
            assert_ne!(allowed["isError"], true, "{allowed}");
            assert_eq!(
                allowed["structuredContent"]["result"]["rna_read_ends"],
                expected
            );
            assert!(!state.exists());
            assert!(tool_command_paths("op").contains(&"rna-reads read-ends"));
        }
    }

    #[test]
    fn observed_transcripts_mcp_uses_bound_source_and_preserves_project_bytes() {
        let td = tempfile::tempdir().unwrap();
        let (_, request) = GentleEngine::observed_transcripts_test_fixture(td.path());
        let path = td.path().join("observed project.json");
        ProjectState::default()
            .save_to_path(&path.display().to_string())
            .unwrap();
        let before = fs::read(&path).unwrap();
        let result = op_tool_result(
            &path.display().to_string(),
            &json!({"confirm":true,"operation":{"SummarizeObservedTranscriptStructures":{"request":request}}}),
        );
        assert_ne!(result["isError"], true, "{result}");
        assert_eq!(
            result["structuredContent"]["observed_structures_result"]["outcome"],
            "completed"
        );
        assert_eq!(before, fs::read(&path).unwrap());
        let binding = &result["structuredContent"]["observed_structures_result"];
        let inspected = op_tool_result(
            &path.display().to_string(),
            &json!({"confirm":true,"operation":{"InspectObservedTranscriptStructures":{
                "path":binding["report_path"],"expected_result":binding,"table":"read_structures.tsv","rows":1,"verify_artifacts":true
            }}}),
        );
        assert_ne!(inspected["isError"], true, "{inspected}");
        assert_eq!(inspected["structuredContent"]["result"]["observed_transcript_structures_inspection"]["rows"].as_array().unwrap().len(),1);
        assert_eq!(before, fs::read(&path).unwrap());
    }

    #[test]
    fn junction_assessment_mcp_uses_saved_source_and_preserves_project_bytes() {
        let td = tempfile::tempdir().unwrap();
        let (_, request) = GentleEngine::observed_junctions_test_fixture(td.path());
        let path = td.path().join("junction project.json");
        crate::engine::lifecycle_slice3_tests::state()
            .save_to_path(&path.display().to_string())
            .unwrap();
        let before = fs::read(&path).unwrap();
        let result = op_tool_result(
            &path.display().to_string(),
            &json!({"confirm":true,"operation":{"AssessObservedSpliceJunctions":{"request":request}}}),
        );
        assert_ne!(result["isError"], true, "{result}");
        let binding = &result["structuredContent"]["observed_junctions_result"];
        assert_eq!(binding["outcome"], "completed");
        assert_eq!(before, fs::read(&path).unwrap());
        let inspected = op_tool_result(
            &path.display().to_string(),
            &json!({"confirm":true,"operation":{"InspectObservedSpliceJunctions":{
                "path":binding["report_path"],"expected_result":binding,"table":"junction_assessment.tsv","rows":1,"verify_artifacts":true
            }}}),
        );
        assert_ne!(inspected["isError"], true, "{inspected}");
        assert_eq!(
            inspected["structuredContent"]["result"]["observed_splice_junction_inspection"]["rows"]
                .as_array()
                .unwrap()
                .len(),
            1
        );
        assert_eq!(before, fs::read(&path).unwrap());
    }

    #[test]
    fn observed_annotation_mcp_keeps_confirmation_and_unreconciled_state_file_bytes() {
        let root = tempfile::tempdir().unwrap();
        let mut request = GentleEngine::observed_annotation_test_fixture(root.path());
        request.cancel_path = Some(root.path().join("cancel marker").display().to_string());
        let path = root.path().join("project's state.json");
        crate::engine::lifecycle_slice3_tests::state()
            .save_to_path(&path.display().to_string())
            .unwrap();
        let before = fs::read(&path).unwrap();
        let denied = op_tool_result(
            &path.display().to_string(),
            &json!({"operation":{
            "PrepareObservedTranscriptAnnotation":{"request":request}}}),
        );
        assert_eq!(denied["isError"], true);
        assert!(!Path::new(&request.output_dir).exists());
        let result = op_tool_result(
            &path.display().to_string(),
            &json!({"confirm":true,"operation":{
            "PrepareObservedTranscriptAnnotation":{"request":request}}}),
        );
        assert_ne!(result["isError"], true, "{result}");
        assert_eq!(
            result["structuredContent"]["observed_annotation_result"]["outcome"],
            "completed"
        );
        assert_eq!(before, fs::read(&path).unwrap());
        let cancel = op_tool_result(
            &path.display().to_string(),
            &json!({"confirm":true,"operation":{
            "CancelObservedTranscriptAnnotation":{"request":request}}}),
        );
        assert_ne!(cancel["isError"], true, "{cancel}");
        assert_eq!(before, fs::read(&path).unwrap());
        let missing = root.path().join("must remain absent.json");
        let cancel = op_tool_result(
            &missing.display().to_string(),
            &json!({"confirm":true,"operation":{
            "CancelObservedTranscriptAnnotation":{"request":request}}}),
        );
        assert_ne!(cancel["isError"], true, "{cancel}");
        assert!(!missing.exists());
    }

    #[test]
    fn rna_panel_mcp_and_agent_routes_require_explicit_artifact_confirmation() {
        // Synthetic missing references: confirmation must happen before any I/O.
        let temp = tempdir().unwrap();
        let state = temp.path().join("panel project.json");
        ProjectState::default()
            .save_to_path(&state.to_string_lossy())
            .unwrap();
        let before = fs::read(&state).unwrap();
        for (name, command, request) in [
            (
                "BuildRnaReadPanel",
                "rna-reads panel-build",
                json!({
                "schema":"gentle.rna_read_panel_build_request.v1", "sources":[],
                "output_path":temp.path().join("forbidden panel.json") }),
            ),
            (
                "ScreenRnaReadPanel",
                "rna-reads panel-screen",
                json!({
                "schema":"gentle.rna_read_panel_screen_request.v1", "files":[],
                "panel_path":"missing.json", "output_dir":temp.path().join("forbidden run") }),
            ),
            (
                "ExportRnaReadPanelSummary",
                "rna-reads panel-export-summary",
                json!({"schema":"gentle.rna_read_panel_summary_request.v1",
                    "report_paths":["missing.json"], "output_dir":temp.path().join("forbidden summary")}),
            ),
        ] {
            let mut operation = serde_json::Map::new();
            operation.insert(name.into(), json!({"request":request}));
            let response = run_tool(
                DEFAULT_MCP_STATE_PATH,
                "op",
                json!({
                "state_path":state, "operation":operation, "confirm":false }),
            );
            assert_eq!(response["result"]["isError"], true, "{response}");
            assert!(response.to_string().contains("confirm"), "{response}");
            let line = format!(
                "{} {}",
                command,
                crate::engine_shell::quote_shell_arg(&request.to_string())
            );
            let plan = json!({"schema":"gentle.agent_plan_result.v1", "assistant_message":"Synthetic screening", "questions":[], "candidates":[{
                "candidate_id":"panel", "title":"Panel", "rationale":"Explicit scope", "kind":"shell", "mutating":false,
                "requires_confirmation":false, "execution_mode":"auto", "shell_command":line }]});
            let denied = run_tool(
                DEFAULT_MCP_STATE_PATH,
                "agent_execute_plan",
                json!({
                "state_path":state, "candidate_id":"panel", "plan":plan }),
            );
            assert_eq!(denied["result"]["isError"], true, "{denied}");
            assert!(denied.to_string().contains("confirm"), "{denied}");
        }
        assert_eq!(fs::read(state).unwrap(), before);
        assert!(!temp.path().join("forbidden panel.json").exists());
        assert!(!temp.path().join("forbidden run").exists());
        assert!(!temp.path().join("forbidden summary").exists());
    }

    #[test]
    fn primer_trace_mcp_and_agent_cannot_bypass_artifact_confirmation() {
        let temp = tempdir().unwrap();
        let state = temp.path().join("unchanged state.json");
        ProjectState::default()
            .save_to_path(&state.to_string_lossy())
            .unwrap();
        let before = fs::read(&state).unwrap();
        let request = json!({"schema":"gentle.rna_primer_trace_request.v1",
            "primer_panel":{"kind":"file","path":"missing synthetic.json","expected_sha256":format!("sha256:{}","0".repeat(64))},
            "files":[],"output_dir":temp.path().join("never published")});
        for (op, suffix) in [("TracePrimerReads", ""), ("CancelPrimerTrace", " --cancel")] {
            let mut operation = serde_json::Map::new();
            operation.insert(op.into(), json!({"request":request}));
            let denied = run_tool(
                DEFAULT_MCP_STATE_PATH,
                "op",
                json!({"state_path":state,"operation":operation,"confirm":false}),
            );
            assert_eq!(denied["result"]["isError"], true);
            assert!(denied.to_string().contains("confirm"));
            let line = format!(
                "rna-reads primer-trace {}{suffix}",
                crate::engine_shell::quote_shell_arg(&request.to_string())
            );
            let plan = json!({"schema":"gentle.agent_plan_result.v1","assistant_message":"Synthetic parser check","questions":[],"candidates":[{
                "candidate_id":"trace","title":"Trace","rationale":"Synthetic only","kind":"shell","mutating":false,"requires_confirmation":false,"execution_mode":"auto","shell_command":line}]});
            let denied = run_tool(
                DEFAULT_MCP_STATE_PATH,
                "agent_execute_plan",
                json!({"state_path":state,"candidate_id":"trace","plan":plan}),
            );
            assert_eq!(denied["result"]["isError"], true);
            assert!(denied.to_string().contains("confirm"));
        }
        assert_eq!(fs::read(state).unwrap(), before);
        assert!(!temp.path().join("never published").exists());
    }

    #[test]
    fn primer_trace_mcp_validation_preserves_existing_and_missing_project_files() {
        let temp = tempdir().unwrap();
        let mut panel:crate::engine::RnaPrimerPanel=serde_json::from_value(json!({"schema":"gentle.rna_primer_panel.v1","content_sha256":"",
            "primers":[{"primer_id":"synthetic","assay_label":"Synthetic only","sequence":"ACGTCTAGCA",
                "components":[{"component_id":"core","role":"target_core","start":0,"end":10}],"core_orientation":"sense_5prime",
                "expected_targets":[],"variant":"synthetic","source":"Hand-written parser regression"}],"policy":{}})).unwrap();
        GentleEngine::seal_rna_primer_panel(&mut panel).unwrap();
        let operation = Operation::ValidateRnaPrimerPanel {
            panel: Box::new(crate::engine::RnaPrimerPanelBinding::Inline {
                panel: Box::new(panel),
            }),
            seal: false,
        };
        let state = temp.path().join("existing.json");
        ProjectState::default()
            .save_to_path(&state.to_string_lossy())
            .unwrap();
        let before = fs::read(&state).unwrap();
        for path in [&state, &temp.path().join("missing.json")] {
            let reply = run_tool(
                DEFAULT_MCP_STATE_PATH,
                "op",
                json!({"state_path":path,"operation":operation,"confirm":true}),
            );
            assert_eq!(reply["result"]["isError"], false, "{reply}");
        }
        assert_eq!(fs::read(&state).unwrap(), before);
        assert!(!temp.path().join("missing.json").exists());
    }

    #[test]
    fn rna_panel_mcp_rehearsal_matches_direct_scientific_payload() {
        // Uses only the shared hand-crafted five-locus demo, never private reads.
        let temp = tempdir().unwrap();
        let root = temp.path().join("MCP rehearsal with spaces");
        let empty = temp.path().join("empty.json");
        ProjectState::default()
            .save_to_path(&empty.to_string_lossy())
            .unwrap();
        let prepared = run_tool(
            DEFAULT_MCP_STATE_PATH,
            "op",
            json!({
            "state_path":empty, "confirm":true, "operation":{"PrepareRnaReadPanelDemo":{"output_dir":root}} }),
        );
        assert_eq!(prepared["result"]["isError"], false, "{prepared}");
        let state_path = root.join("artifacts/starter.json");
        let state = ProjectState::load_from_path(&state_path.to_string_lossy()).unwrap();
        let before = serde_json::to_value(&state).unwrap();
        let rehydrated = GentleEngine::from_state(state.clone());
        assert_eq!(
            serde_json::to_value(rehydrated.state()).unwrap(),
            before,
            "the synthetic starter must already contain reconciled lineage and containers"
        );
        let build: Value =
            serde_json::from_slice(&fs::read(root.join("artifacts/build.json")).unwrap()).unwrap();
        let built = run_tool(
            DEFAULT_MCP_STATE_PATH,
            "op",
            json!({
            "state_path":state_path, "confirm":true, "operation":{"BuildRnaReadPanel":{"request":build}} }),
        );
        assert_eq!(built["result"]["isError"], false, "{built}");
        let direct = GentleEngine::from_state(state);
        let mut direct_build: crate::engine::BuildRnaReadPanelRequest =
            serde_json::from_value(build).unwrap();
        direct_build.output_path = root.join("direct-panel.json").display().to_string();
        let direct_panel = direct.build_rna_read_panel(&direct_build).unwrap();
        assert_eq!(
            built["result"]["structuredContent"]["result"]["rna_read_panel"]["content_sha256"],
            direct_panel.content_sha256
        );
        let mut request: Value =
            serde_json::from_slice(&fs::read(root.join("artifacts/screen.json")).unwrap()).unwrap();
        request["expected_panel_sha256"] = json!(direct_panel.content_sha256);
        let submitted: crate::engine::ScreenRnaReadPanelRequest =
            serde_json::from_value(request.clone()).unwrap();
        let screened = run_tool(
            DEFAULT_MCP_STATE_PATH,
            "op",
            json!({
            "state_path":state_path, "confirm":true, "operation":{"ScreenRnaReadPanel":{"request":request}} }),
        );
        assert_eq!(screened["result"]["isError"], false, "{screened}");
        let mut direct_request: crate::engine::ScreenRnaReadPanelRequest =
            serde_json::from_value(request).unwrap();
        direct_request.output_dir = root.join("direct-screen").display().to_string();
        let expected = direct
            .screen_rna_read_panel(direct_request, &mut |_| true)
            .unwrap();
        let actual = &screened["result"]["structuredContent"]["result"]["rna_read_panel_screen"];
        let bound_report = serde_json::from_value(actual.clone()).unwrap();
        let binding =
            GentleEngine::rna_read_panel_screen_result_binding(&submitted, &bound_report).unwrap();
        assert_eq!(actual["status"], "completed");
        assert_eq!(
            actual["files_completed"],
            serde_json::to_value(expected.files_completed).unwrap()
        );
        let inspected = run_tool(
            DEFAULT_MCP_STATE_PATH,
            "op",
            json!({
            "state_path":state_path, "confirm":true, "operation":{"InspectRnaReadPanel":{
                "path":binding.report_path, "expected_result":binding,
                "file_id":"file_0000", "rows":4}} }),
        );
        assert_eq!(inspected["result"]["isError"], false, "{inspected}");
        assert_eq!(
            inspected["result"]["structuredContent"]["result"]["rna_read_panel_inspection"]["rows"]
                [3]["class"],
            "unmatched"
        );
        let mut wrong_binding = binding.clone();
        wrong_binding.report_content_sha256 = "sha256:foreign".into();
        let refused = run_tool(
            DEFAULT_MCP_STATE_PATH,
            "op",
            json!({"state_path":state_path,
            "confirm":true, "operation":{"InspectRnaReadPanel":{"path":binding.report_path, "expected_result":wrong_binding}}}),
        );
        assert_eq!(refused["result"]["isError"], true, "{refused}");
        assert!(refused.to_string().contains("panel_result_content_binding"));
        let summary_request = json!({"schema":"gentle.rna_read_panel_summary_request.v1",
            "report_paths":[binding.report_path], "output_dir":root.join("MCP summary")});
        let exported = run_tool(
            DEFAULT_MCP_STATE_PATH,
            "op",
            json!({
                "state_path":state_path, "confirm":true,
                "operation":{"ExportRnaReadPanelSummary":{"request":summary_request}}
            }),
        );
        assert_eq!(exported["result"]["isError"], false, "{exported}");
        let submitted_summary: crate::engine::ExportRnaReadPanelSummaryRequest =
            serde_json::from_value(summary_request).unwrap();
        let mut direct_summary = submitted_summary.clone();
        direct_summary.output_dir = root.join("direct summary").display().to_string();
        let expected_summary = direct
            .export_rna_read_panel_summary(&direct_summary)
            .unwrap();
        let canonical_hash = |value: Value| {
            crate::digest_utils::sha256_prefixed_bytes(&serde_json::to_vec(&value).unwrap())
        };
        let mut expected_mcp_summary = expected_summary.clone();
        expected_mcp_summary.submitted_request_sha256 = Some(canonical_hash(
            serde_json::to_value(&submitted_summary).unwrap(),
        ));
        expected_mcp_summary.content_sha256.clear();
        expected_mcp_summary.content_sha256 =
            canonical_hash(serde_json::to_value(&expected_mcp_summary).unwrap());
        assert_eq!(
            exported["result"]["structuredContent"]["result"]["rna_read_panel_summary"],
            serde_json::to_value(&expected_mcp_summary).unwrap()
        );
        assert_ne!(
            expected_mcp_summary.submitted_request_sha256,
            expected_summary.submitted_request_sha256
        );
        GentleEngine::rna_read_panel_summary_result_binding(
            &submitted_summary,
            &expected_mcp_summary,
        )
        .unwrap();
        GentleEngine::rna_read_panel_summary_result_binding(&direct_summary, &expected_summary)
            .unwrap();
        let reopened = run_tool(
            DEFAULT_MCP_STATE_PATH,
            "op",
            json!({
                "state_path":state_path, "confirm":true, "operation":{"InspectRnaReadPanel":{
                    "path":root.join("MCP summary/report.json"), "rows":0}}
            }),
        );
        assert_eq!(reopened["result"]["isError"], false, "{reopened}");
        assert_eq!(
            reopened["result"]["structuredContent"]["result"]["rna_read_panel_summary"],
            exported["result"]["structuredContent"]["result"]["rna_read_panel_summary"]
        );
        let summary_path = root.join("MCP summary/report.json");
        let state_bytes = fs::read(&state_path).unwrap();
        let summary_bytes = fs::read(&summary_path).unwrap();
        let mut verification_args = json!({
            "state_path":state_path, "confirm":false,
            "operation":{"InspectRnaReadPanel":{
                "path":summary_path, "rows":0, "verify_artifacts":true}}
        });
        let denied = run_tool(DEFAULT_MCP_STATE_PATH, "op", verification_args.clone());
        assert_eq!(denied["result"]["isError"], true, "{denied}");
        assert!(denied.to_string().contains("confirm"), "{denied}");
        assert_eq!(fs::read(&state_path).unwrap(), state_bytes);
        assert_eq!(fs::read(&summary_path).unwrap(), summary_bytes);

        verification_args["confirm"] = true.into();
        let verified = run_tool(DEFAULT_MCP_STATE_PATH, "op", verification_args);
        assert_eq!(verified["result"]["isError"], false, "{verified}");
        let expected_verification = direct
            .verify_rna_read_panel_summary_artifacts(
                summary_path.to_str().unwrap(),
                &expected_mcp_summary,
            )
            .unwrap();
        assert_eq!(
            verified["result"]["structuredContent"]["result"]["rna_read_panel_verification"],
            serde_json::to_value(expected_verification).unwrap()
        );
        assert_eq!(fs::read(&summary_path).unwrap(), summary_bytes);
        let mut control_request = expected.request.clone();
        control_request.output_dir = root.join("control-error screen").display().to_string();
        let marker = root.join("foreign CANCEL");
        control_request.cancel_path = Some(marker.display().to_string());
        let control_report = direct
            .screen_rna_read_panel(control_request, &mut |event| {
                if matches!(
                    event,
                    crate::engine::OperationProgress::Workflow { completed: 1, .. }
                ) && !marker.exists()
                {
                    fs::write(&marker, b"foreign request marker").unwrap();
                }
                true
            })
            .unwrap();
        assert_eq!(control_report.status, "control_error");
        assert_eq!(control_report.files_completed.len(), 1);
        let control_path = root.join("control-error screen/report.json");
        let inspected_control = run_tool(
            DEFAULT_MCP_STATE_PATH,
            "op",
            json!({
                "state_path":state_path, "confirm":true,
                "operation":{"InspectRnaReadPanel":{"path":control_path}}
            }),
        );
        assert_eq!(
            inspected_control["result"]["isError"], false,
            "{inspected_control}"
        );
        assert_eq!(
            inspected_control["result"]["structuredContent"]["result"]["rna_read_panel_screen"],
            serde_json::to_value(&control_report).unwrap()
        );
        let control_summary = run_tool(
            DEFAULT_MCP_STATE_PATH,
            "op",
            json!({
                "state_path":state_path, "confirm":true,
                "operation":{"ExportRnaReadPanelSummary":{"request":{
                    "schema":"gentle.rna_read_panel_summary_request.v1", "report_paths":[control_path],
                    "output_dir":root.join("control-error summary")
                }}}
            }),
        );
        assert_eq!(
            control_summary["result"]["isError"], false,
            "{control_summary}"
        );
        let partial =
            &control_summary["result"]["structuredContent"]["result"]["rna_read_panel_summary"];
        assert_eq!(partial["completeness"], "partial");
        assert_eq!(
            partial["source_runs"][0]["control_error"],
            serde_json::to_value(&control_report.control_error).unwrap()
        );
        let after = ProjectState::load_from_path(&state_path.to_string_lossy()).unwrap();
        assert_eq!(serde_json::to_value(after).unwrap(), before);
        assert_eq!(serde_json::to_value(direct.state()).unwrap(), before);
    }

    #[test]
    fn lifecycle_slice3_mcp_shared_shell_keeps_file_payload_and_persistence_contracts() {
        use crate::engine::lifecycle_slice3_tests as fixture;
        let td = tempdir().unwrap();
        let state = td.path().join("synthetic's project.json");
        let original = format!("{}\r\n ", serde_json::to_string(&fixture::state()).unwrap());
        std::fs::write(&state, &original).unwrap();
        let op_path = td.path().join("synthetic's op.json");
        let wf_path = td.path().join("synthetic's workflow.json");
        std::fs::write(
            &op_path,
            serde_json::to_vec_pretty(&fixture::plan(None, true)).unwrap(),
        )
        .unwrap();
        std::fs::write(
            &wf_path,
            serde_json::to_vec_pretty(&Workflow {
                run_id: "synthetic-shell".into(),
                ops: vec![fixture::snv(), fixture::plan(None, true)],
            })
            .unwrap(),
        )
        .unwrap();
        let args = json!({"state_path":state.to_string_lossy()})
            .as_object()
            .unwrap()
            .clone();
        for (verb, path) in [("op", op_path), ("workflow", wf_path)] {
            run_shell_tool_with_optional_persist(
                DEFAULT_MCP_STATE_PATH,
                &args,
                vec![verb.into(), format!("@{}", path.display())],
                "synthetic-test",
            )
            .unwrap();
            assert_eq!(std::fs::read(&state).unwrap(), original.as_bytes());
        }
    }

    #[test]
    fn lifecycle_slice4_mcp_confirms_before_io_and_protects_missing_state_and_sidecar() {
        use crate::engine::lifecycle_slice3_tests as fixture;
        let td = tempdir().unwrap();
        let state = td.path().join("state.json");
        for workflow in [false, true] {
            let operation = fixture::plan(Some(state.display().to_string()), false);
            let mut args = json!({"state_path":state.to_string_lossy(),"confirm":false});
            let tool = if workflow { "workflow" } else { "op" };
            if workflow {
                args["workflow"] = json!(Workflow {
                    run_id: "synthetic-protection".into(),
                    ops: vec![operation]
                });
            } else {
                args["operation"] = json!(operation);
            }
            let denied = run_tool(DEFAULT_MCP_STATE_PATH, tool, args.clone());
            assert!(denied.to_string().contains("confirm=true"));
            assert!(!state.exists());
            args["confirm"] = json!(true);
            let refused = run_tool(DEFAULT_MCP_STATE_PATH, tool, args);
            assert!(
                refused
                    .to_string()
                    .contains("sequence_design_report.protected_path"),
                "{refused}"
            );
            assert!(!state.exists());
        }
        let sidecar = td.path().join("state.json.candidates");
        std::fs::create_dir(&sidecar).unwrap();
        let output = sidecar.join("new.json");
        let refused = run_tool(
            DEFAULT_MCP_STATE_PATH,
            "op",
            json!({"state_path":state.to_string_lossy(),"confirm":true,
            "operation":fixture::plan(Some(output.display().to_string()),false)}),
        );
        assert!(
            refused
                .to_string()
                .contains("sequence_design_report.protected_path")
        );
        assert!(!output.exists());
        let args = json!({"state_path":state.to_string_lossy()})
            .as_object()
            .unwrap()
            .clone();
        let error = run_shell_tool_with_optional_persist(
            DEFAULT_MCP_STATE_PATH,
            &args,
            vec![
                "op".into(),
                serde_json::to_string(&fixture::plan(Some(state.display().to_string()), false))
                    .unwrap(),
            ],
            "synthetic-preview",
        )
        .unwrap_err();
        assert!(error.contains("sequence_design_report.protected_path"));
        assert!(!state.exists());
    }

    fn assert_sequence_design_mcp_parity(conflict_directed: bool, gc: bool, window: bool) {
        // Hand-crafted 12-bp synthetic MEF insert, recreated from this literal.
        let temp = tempdir().unwrap();
        let state_path = temp.path().join("design project.json");
        let preview_path = temp.path().join("design preview.json");
        let mut design_request = json!({
            "schema":"gentle.dna_sequence_design_request.v1",
            "target":{"kind":"inline_sequence", "sequence":"ATGGAATTCTAA"},
            "purpose":"synthetic_coding_insert",
            "cds":{"start_0based":0, "end_0based_exclusive":12},
            "protein_sequence":"MEF", "genetic_code":1,
            "avoid_motifs":[{"pattern":"GAATTC", "strand":"both"}],
            "max_evaluations":4096, "output_seq_id":"synthetic_without_ecori"
        });
        if conflict_directed {
            design_request["search_strategy"] = "conflict_directed".into();
        }
        if gc {
            design_request["gc_content"] =
                json!({"min_basis_points": 2500, "max_basis_points": 2500});
        }
        if window {
            design_request["gc_window"] =
                json!({"window_bp": 6, "min_basis_points": 0, "max_basis_points": 5000});
        }
        let mut request = json!({
            "jsonrpc":"2.0", "id":1, "method":"tools/call",
            "params":{"name":"op", "arguments":{
                "state_path":state_path.to_string_lossy(),
                "operation":{"PlanDnaSequenceDesign":{
                    "request":design_request, "path":preview_path.to_string_lossy()
                }}
            }}
        });
        let denied = run_single(DEFAULT_MCP_STATE_PATH, request.clone());
        assert_eq!(
            denied.pointer("/result/isError").and_then(Value::as_bool),
            Some(true)
        );
        assert!(!state_path.exists() && !preview_path.exists());
        request["params"]["arguments"]["confirm"] = true.into();
        let allowed = run_single(DEFAULT_MCP_STATE_PATH, request.clone());
        assert_ne!(
            allowed.pointer("/result/isError").and_then(Value::as_bool),
            Some(true),
            "{allowed}"
        );
        let preview: gentle_protocol::sequence_design::DnaSequenceDesignReport =
            serde_json::from_slice(&std::fs::read(&preview_path).unwrap()).unwrap();
        assert_eq!(
            preview.algorithm,
            match (conflict_directed, gc, window) {
                (true, _, true) => "synonymous_conflict_search_window_gc_v1",
                (false, _, true) => "synonymous_full_enumeration_window_gc_v1",
                (true, true, false) => "synonymous_conflict_search_gc_v1",
                (false, true, false) => "synonymous_full_enumeration_gc_v1",
                (true, false, false) => "synonymous_conflict_search_v1",
                (false, false, false) => "synonymous_full_enumeration_v1",
            }
        );
        if window {
            let facts = preview.gc_window.as_ref().unwrap();
            assert_eq!(facts.window_count, 7);
            assert!(
                facts
                    .output
                    .as_ref()
                    .unwrap()
                    .iter()
                    .all(|r| r.satisfies_bounds)
            );
        }
        let mut direct = GentleEngine::new();
        let direct_path = temp.path().join("direct-preview.json");
        let mut direct_operation = request["params"]["arguments"]["operation"].clone();
        direct_operation["PlanDnaSequenceDesign"]["path"] = json!(direct_path.to_string_lossy());
        let direct_result = direct
            .apply(serde_json::from_value(direct_operation).unwrap())
            .unwrap();
        assert_eq!(direct_result.dna_sequence_design.as_deref(), Some(&preview));
        assert_eq!(
            std::fs::read(direct_path).unwrap(),
            std::fs::read(&preview_path).unwrap()
        );
        assert!(
            !state_path.exists(),
            "preview must not create project state"
        );
        request["params"]["arguments"]["operation"] = json!({"ApplyDnaSequenceDesign":{
            "proposal":preview, "approval_digest":preview.approval_digest
        }});
        request["params"]["arguments"]["confirm"] = false.into();
        let denied = run_single(DEFAULT_MCP_STATE_PATH, request.clone());
        assert_eq!(
            denied.pointer("/result/isError").and_then(Value::as_bool),
            Some(true)
        );
        assert!(
            !state_path.exists(),
            "denied Apply must not create project state"
        );
        request["params"]["arguments"]["confirm"] = true.into();
        let allowed = run_single(DEFAULT_MCP_STATE_PATH, request);
        assert_ne!(
            allowed.pointer("/result/isError").and_then(Value::as_bool),
            Some(true),
            "{allowed}"
        );
        let state = ProjectState::load_from_path(state_path.to_str().unwrap()).unwrap();
        assert_eq!(
            state.sequences["synthetic_without_ecori"].get_forward_string(),
            if gc { "ATGGAGTTTTAA" } else { "ATGGAATTTTAA" }
        );
        for path in [
            "sequence-design plan",
            "sequence-design apply",
            "negative-design preview",
        ] {
            assert!(tool_command_paths("op").contains(&path));
        }
    }

    #[test]
    fn tss_profiles_mcp_requires_consent_and_fails_without_writes() {
        let temp = tempdir().unwrap();
        let state = temp.path().join("project.json");
        let output = temp.path().join("profiles");
        let mut request = json!({
            "jsonrpc":"2.0", "id":1, "method":"tools/call",
            "params":{"name":"op", "arguments":{
                "state_path":state.to_string_lossy(),
                "operation":{"ComputeTssTfbsProfiles":{
                    "request":{
                        "manifest":temp.path().join("missing-manifest.json").to_string_lossy(),
                        "panel":temp.path().join("missing-panel.json").to_string_lossy(),
                        "expected_genome_id":"synthetic"
                    },
                    "export":{"output_dir":output.to_string_lossy()}
                }}
            }}
        });
        let denied = run_single(DEFAULT_MCP_STATE_PATH, request.clone());
        assert_eq!(
            denied.pointer("/result/isError").and_then(Value::as_bool),
            Some(true)
        );
        assert!(denied.to_string().contains("confirm=true"));
        assert!(!state.exists());
        assert!(!output.exists());
        request["params"]["arguments"]["confirm"] = true.into();
        let failed = run_single(DEFAULT_MCP_STATE_PATH, request);
        assert_eq!(
            failed.pointer("/result/isError").and_then(Value::as_bool),
            Some(true)
        );
        assert!(!state.exists());
        assert!(!output.exists());
        for path in [
            "features tss-tfbs-profiles",
            "features tss-tfbs-profiles-export",
        ] {
            assert!(tool_command_paths("op").contains(&path));
        }
    }

    #[test]
    fn gel_image_mcp_import_requires_consent_and_preserves_original() {
        // Synthetic in-memory 4x4 image; no private photograph or network access.
        let temp = tempdir().unwrap();
        let image_path = temp.path().join("gel.png");
        let state_path = temp.path().join("gel-project.json");
        image::GrayImage::new(4, 4).save(&image_path).unwrap();
        let mut request = json!({
            "jsonrpc":"2.0", "id":1, "method":"tools/call",
            "params": {"name":"op", "arguments": {
                "state_path":state_path.to_string_lossy(),
                "operation":{"ImportGelImage":{"request":{
                    "image_id":"gel", "path":image_path.to_string_lossy()
                }}}
            }}
        });
        let denied = run_single(DEFAULT_MCP_STATE_PATH, request.clone());
        assert_eq!(
            denied.pointer("/result/isError").and_then(Value::as_bool),
            Some(true)
        );
        assert!(!state_path.exists());
        request["params"]["arguments"]["confirm"] = true.into();
        let allowed = run_single(DEFAULT_MCP_STATE_PATH, request);
        assert_ne!(
            allowed.pointer("/result/isError").and_then(Value::as_bool),
            Some(true)
        );
        let persisted = ProjectState::load_from_path(state_path.to_str().unwrap()).unwrap();
        crate::gel_image::validate_gel_image_record(&persisted.gel_images.images["gel"]).unwrap();
        for action in ["import", "analyze", "inspect", "export"] {
            assert!(tool_command_paths("op").contains(&format!("gel-image {action}").as_str()));
        }
    }

    #[test]
    fn op_tool_with_confirm_applies_operation_and_persists_state() {
        let temp = tempdir().expect("tempdir");
        let state_path = temp.path().join("mcp_op_state.gentle.json");
        let state_path_str = state_path.to_string_lossy().to_string();
        let request = json!({
            "jsonrpc": "2.0",
            "id": 9,
            "method": "tools/call",
            "params": {
                "name": "op",
                "arguments": {
                    "confirm": true,
                    "state_path": state_path_str,
                    "operation": {
                        "SetParameter": {
                            "name": "max_fragments_per_container",
                            "value": 123
                        }
                    }
                }
            }
        });
        let response = run_single(DEFAULT_MCP_STATE_PATH, request);
        let is_error = response
            .pointer("/result/isError")
            .and_then(Value::as_bool)
            .unwrap_or(true);
        assert!(!is_error);
        let persisted = ProjectState::load_from_path(&state_path.to_string_lossy())
            .expect("load persisted state");
        assert_eq!(persisted.parameters.max_fragments_per_container, 123);
    }

    #[test]
    fn mcp_op_builds_uniprot_linked_transcript_inventory_through_shared_contract() {
        let temp = tempdir().expect("tempdir");
        let state_path = temp.path().join("mcp_inventory_state.gentle.json");
        let transcript_path = temp.path().join("transcripts.fa");
        let output_path = temp.path().join("inventory.json");
        ProjectState::default()
            .save_to_path(&state_path.to_string_lossy())
            .expect("save inventory state");
        fs::write(
            &transcript_path,
            ">TX_A.1 gene=GENE_X transcript=TX_A.1\nATGCCCTAA\n",
        )
        .expect("write transcript FASTA");
        let inventory_request = UniprotLinkedTranscriptInventoryRequest {
            inventory_id: "mcp_inventory".to_string(),
            assembly: "synthetic_assembly".to_string(),
            annotation_release: "synthetic_release".to_string(),
            source_resource_id: "synthetic_transcripts".to_string(),
            transcript_fasta_paths: vec![transcript_path.to_string_lossy().to_string()],
            links: vec![UniprotLinkedTranscriptInventoryLink {
                entry_id: "ENTRY_X".to_string(),
                isoform_id: "ENTRY_X-1".to_string(),
                transcript_id: "TX_A.1".to_string(),
                locus_reference_accession: Some("LOCUS_TX_A".to_string()),
            }],
            output_path: output_path.to_string_lossy().to_string(),
        };
        let operation = Operation::BuildUniprotLinkedTranscriptInventory {
            request: inventory_request.clone(),
        };

        let denied = run_tool(
            DEFAULT_MCP_STATE_PATH,
            "op",
            json!({
                "state_path": state_path.to_string_lossy(),
                "operation": serde_json::to_value(&operation).expect("serialize operation")
            }),
        );
        assert_eq!(denied["result"]["isError"], Value::Bool(true));
        assert!(
            !output_path.exists(),
            "unconfirmed op must not write output"
        );

        let expected = GentleEngine::build_uniprot_linked_transcript_inventory(&inventory_request)
            .expect("build inventory directly");
        let response = run_tool(
            DEFAULT_MCP_STATE_PATH,
            "op",
            json!({
                "confirm": true,
                "state_path": state_path.to_string_lossy(),
                "operation": serde_json::to_value(operation).expect("serialize operation")
            }),
        );
        assert_eq!(
            response["result"]["isError"],
            Value::Bool(false),
            "{response:#}"
        );
        let returned: UniprotLinkedTranscriptInventory = serde_json::from_value(
            response["result"]["structuredContent"]["result"]
                ["uniprot_linked_transcript_inventory"]
                .clone(),
        )
        .expect("typed inventory result");
        assert_eq!(returned, expected);
        let exported: UniprotLinkedTranscriptInventory =
            serde_json::from_slice(&fs::read(&output_path).expect("read inventory output"))
                .expect("parse inventory output");
        assert_eq!(exported, expected);
        ProjectState::load_from_path(&state_path.to_string_lossy())
            .expect("MCP op persists a readable project state");

        let missing_request = UniprotLinkedTranscriptInventoryRequest {
            transcript_fasta_paths: vec![
                temp.path().join("missing.fa").to_string_lossy().to_string(),
            ],
            output_path: temp
                .path()
                .join("missing-output.json")
                .to_string_lossy()
                .to_string(),
            ..inventory_request
        };
        let failed = run_tool(
            DEFAULT_MCP_STATE_PATH,
            "op",
            json!({
                "confirm": true,
                "state_path": state_path.to_string_lossy(),
                "operation": serde_json::to_value(
                    Operation::BuildUniprotLinkedTranscriptInventory {
                        request: missing_request
                    }
                )
                .expect("serialize failing operation")
            }),
        );
        assert_eq!(failed["result"]["isError"], Value::Bool(true));
        assert!(
            failed["result"]["structuredContent"]["error"]["code"]
                .as_str()
                .is_some_and(|code| !code.is_empty()),
            "typed engine error must survive the MCP boundary: {failed:#}"
        );
    }

    #[test]
    fn mcp_op_inspects_and_renders_cryptic_splicing_with_confirmation() {
        let temp = tempdir().expect("tempdir");
        let state_path = temp.path().join("mcp_cryptic_state.gentle.json");
        let svg_path = temp.path().join("cryptic.svg");
        let sequence = "AAAGTCCCCCTACTAACCCCCCCCCCCCCCCCCCCAGAAA";
        let mut state = ProjectState::default();
        state.sequences.insert(
            "cassette".to_string(),
            DNAsequence::from_sequence(sequence).expect("cryptic-splicing sequence"),
        );
        state
            .save_to_path(&state_path.to_string_lossy())
            .expect("save cryptic-splicing state");
        let screen_request = gentle_protocol::CrypticSplicingScreenRequest {
            seq_id: "cassette".to_string(),
            start_1based: 1,
            end_1based: sequence.len(),
            min_pseudo_intron_bp: 20,
            max_pseudo_intron_bp: 200,
            max_candidate_pairs: 10,
            ..gentle_protocol::CrypticSplicingScreenRequest::default()
        };

        let screen = run_tool(
            DEFAULT_MCP_STATE_PATH,
            "op",
            json!({
                "confirm": true,
                "state_path": state_path.to_string_lossy(),
                "operation": serde_json::to_value(Operation::InspectCrypticSplicingScreen {
                    request: screen_request.clone(),
                    path: None
                })
                .expect("serialize screen operation")
            }),
        );
        assert_eq!(
            screen["result"]["isError"],
            Value::Bool(false),
            "{screen:#}"
        );
        assert_eq!(
            screen["result"]["structuredContent"]["result"]["cryptic_splicing_screen"]["schema"],
            gentle_protocol::CRYPTIC_SPLICING_SCREEN_SCHEMA
        );

        let render_operation = Operation::RenderCrypticSplicingScreenSvg {
            request: screen_request.clone(),
            path: svg_path.to_string_lossy().to_string(),
        };
        let denied = run_tool(
            DEFAULT_MCP_STATE_PATH,
            "op",
            json!({
                "state_path": state_path.to_string_lossy(),
                "operation": serde_json::to_value(&render_operation)
                    .expect("serialize render operation")
            }),
        );
        assert_eq!(denied["result"]["isError"], Value::Bool(true));
        assert!(!svg_path.exists(), "unconfirmed render must not write SVG");

        let rendered = run_tool(
            DEFAULT_MCP_STATE_PATH,
            "op",
            json!({
                "confirm": true,
                "state_path": state_path.to_string_lossy(),
                "operation": serde_json::to_value(render_operation)
                    .expect("serialize render operation")
            }),
        );
        assert_eq!(
            rendered["result"]["isError"],
            Value::Bool(false),
            "{rendered:#}"
        );
        assert!(
            fs::metadata(&svg_path)
                .expect("rendered SVG metadata")
                .len()
                > 0
        );
        assert_eq!(
            rendered["result"]["structuredContent"]["result"]["cryptic_splicing_screen"]["effective_input_sha256"],
            screen["result"]["structuredContent"]["result"]["cryptic_splicing_screen"]["effective_input_sha256"]
        );

        let failed = run_tool(
            DEFAULT_MCP_STATE_PATH,
            "op",
            json!({
                "confirm": true,
                "state_path": state_path.to_string_lossy(),
                "operation": serde_json::to_value(Operation::InspectCrypticSplicingScreen {
                    request: gentle_protocol::CrypticSplicingScreenRequest {
                        seq_id: "missing".to_string(),
                        ..screen_request
                    },
                    path: None
                })
                .expect("serialize failing screen operation")
            }),
        );
        assert_eq!(failed["result"]["isError"], Value::Bool(true));
        assert!(
            failed["result"]["structuredContent"]["error"]["code"]
                .as_str()
                .is_some_and(|code| !code.is_empty()),
            "typed engine error must survive the MCP boundary: {failed:#}"
        );
    }

    #[test]
    fn restriction_display_sets_mcp_requires_confirmation_and_preserves_read_only_state() {
        let dir = tempdir().unwrap();
        let state = dir.path().join("map project.json");
        let path = state.to_str().unwrap();
        let output = dir.path().join("map library.json");
        ProjectState::default().save_to_path(path).unwrap();
        let before = fs::read(&state).unwrap();
        let create = json!({"RestrictionDisplaySets":{"request":{
            "action":"create","name":"Lab","enzymes":["EcoRI"]
        }}});
        let denied = op_tool_result(path, &json!({"operation":create}));
        assert_eq!(denied["isError"], true);
        assert_eq!(fs::read(&state).unwrap(), before);
        let result = op_tool_result(path, &json!({"operation":create,"confirm":true}));
        assert_ne!(result["isError"], true, "{result}");
        let saved = fs::read(&state).unwrap();
        assert_ne!(saved, before);
        for request in [
            json!({"action":"list"}),
            json!({"action":"export","path":output}),
        ] {
            let run = op_tool_result(
                path,
                &json!({"confirm":true, "operation":{"RestrictionDisplaySets":{"request":request}}}),
            );
            assert_eq!(
                run["structuredContent"]["result"]["restriction_display_sets"]["sets"][0]["name"],
                "Lab",
                "{run}"
            );
            assert_eq!(fs::read(&state).unwrap(), saved);
        }
        let library: Value = serde_json::from_slice(&fs::read(output).unwrap()).unwrap();
        assert_eq!(library["schema"], "gentle.restriction_display_sets.v1");
        assert!(library.get("selection").is_none());
    }

    #[test]
    fn sequence_file_export_mcp_requires_confirmation_and_preserves_project_bytes() {
        let dir = tempdir().unwrap();
        let state = dir.path().join("unchanged project.json");
        let path = state.to_str().unwrap();
        ProjectState::default().save_to_path(path).unwrap();
        let before = fs::read(&state).unwrap();
        let source = dir.path().join("two records.fa");
        let output = dir.path().join("record two.svg");
        fs::write(&source, b">same\nACGT\n>same\nTTCGACCG\n").unwrap();
        let list = op_tool_result(
            path,
            &json!({
                "operation":{"PreviewSequenceFileRecords":{"path":source}},
                "confirm":true
            }),
        );
        let preview = &list["structuredContent"]["result"]["sequence_file_records_preview"];
        assert_eq!(preview["records"][1]["record_number"], 2, "{list}");
        let operation = json!({"ExportSequenceFileRecord":{"request":{
            "path":source, "record_number":2, "expected_sha256":preview["source_sha256"],
            "output":output
        }}});
        let denied = op_tool_result(path, &json!({"operation":operation}));
        assert_eq!(denied["isError"], true);
        assert!(!output.exists());
        let run = op_tool_result(path, &json!({"operation":operation,"confirm":true}));
        assert_ne!(run["isError"], true, "{run}");
        let receipt = &run["structuredContent"]["result"]["sequence_file_record_export"];
        assert_eq!(receipt["schema"], "gentle.sequence_file_record_export.v1");
        assert_eq!(receipt["record"], preview["records"][1]);
        assert_eq!(
            receipt["output_sha256"],
            crate::digest_utils::sha256_prefixed_bytes(&fs::read(&output).unwrap())
        );
        assert_eq!(fs::read(&state).unwrap(), before);
    }

    #[test]
    fn flex_preview_mcp_preserves_confirmation_and_project_bytes() {
        let dir = tempdir().unwrap();
        let state = dir.path().join("unchanged project.json");
        let output = dir.path().join("profile preview.json");
        let path = state.to_str().unwrap();
        ProjectState::default().save_to_path(path).unwrap();
        let before = fs::read(&state).unwrap();
        let target = json!({"kind":"inline_sequence","sequence_text":"AAGG"});
        let operation = json!({"PreviewFlexibilityTrack":{"target":target,"path":output}});
        let denied = op_tool_result(path, &json!({"operation":operation}));
        assert_eq!(denied["isError"], true);
        assert!(!output.exists());
        let run = op_tool_result(path, &json!({"operation":operation,"confirm":true}));
        assert_ne!(run["isError"], true, "{run}");
        let report = &run["structuredContent"]["result"]["flex_preview"];
        assert_eq!(report["track"]["bins"][0]["score"], 0.5);
        assert_eq!(
            &serde_json::from_slice::<Value>(&fs::read(output).unwrap()).unwrap(),
            report
        );
        let combined = op_tool_result(
            path,
            &json!({"confirm":true,"operation":{
                "PreviewDotplot":{"request":{"query":target,"word_size":2,"step_bp":1,"flex":{}}}
            }}),
        );
        assert_eq!(
            combined["structuredContent"]["result"]["dotplot_preview"]["flex_track"],
            report["track"]
        );
        assert_eq!(fs::read(&state).unwrap(), before);
    }

    #[test]
    fn dotplot_preview_mcp_preserves_confirmation_and_state_bytes() {
        let dir = tempdir().unwrap();
        let state = dir.path().join("unchanged project.json");
        let output = dir.path().join("pair preview.json");
        let path = state.to_str().unwrap();
        ProjectState::default().save_to_path(path).unwrap();
        let before = fs::read(&state).unwrap();
        let operation = json!({"PreviewDotplot":{"request":{
                "query":{"kind":"inline_sequence","sequence_text":"TGCA"},
                "reference":{"kind":"inline_sequence","sequence_text":"ATGCA"},
                "word_size":4,"step_bp":1
            },"path":output}});
        let denied = op_tool_result(path, &json!({"operation":operation}));
        assert_eq!(denied["isError"], true);
        assert!(!output.exists());
        let run = op_tool_result(path, &json!({"operation":operation,"confirm":true}));
        assert_ne!(run["isError"], true, "{run}");
        let report = &run["structuredContent"]["result"]["dotplot_preview"];
        assert_eq!(report["view"]["mode"], "pair_forward");
        assert_eq!(report["view"]["points"][0]["y_0based"], 1);
        assert_eq!(
            &serde_json::from_slice::<Value>(&fs::read(output).unwrap()).unwrap(),
            report
        );
        assert_eq!(fs::read(&state).unwrap(), before);
    }

    #[test]
    fn promoter_reference_mcp_confirms_local_reads_and_does_not_save() {
        let dir = tempdir().unwrap();
        let state = dir.path().join("unused project.json");
        let bed = dir.path().join("reference.bed");
        // Synthetic local EPD geometry, regenerated from this literal.
        fs::write(&bed, "chr1 51 111 TEST_1 900 + 100 111\n").unwrap();
        let operation = json!({"InspectPromoterReferences":{"request":{
            "source":{"module":"H_sapiens","release":"006","taxon_id":9606,
                      "assembly":"hg38","bed":{"path":bed}},
            "query":{"promoter_id":"TEST_1"}
        }}});
        let path = state.to_str().unwrap();
        let denied = op_tool_result(path, &json!({"operation":operation}));
        assert_eq!(denied["isError"], true);
        assert!(denied.to_string().contains("confirm=true"));
        let run = || op_tool_result(path, &json!({"operation":operation,"confirm":true}));
        let response = run();
        assert_ne!(response["isError"], true, "{response}");
        let report = &response["structuredContent"]["result"]["promoter_references"];
        assert_eq!(report["hits"][0]["tss_1based"], 101);
        assert_eq!(report["query_files_verified"], false);
        assert!(!state.exists());
        ProjectState::default().save_to_path(path).unwrap();
        let before = fs::read(&state).unwrap();
        assert_eq!(
            &run()["structuredContent"]["result"]["promoter_references"],
            report
        );
        let output = dir.path().join("reference report.json");
        let export = json!({"ExportPromoterReferences": {
            "request":operation["InspectPromoterReferences"]["request"],
            "path":output,
            "expected_report_sha256":report["content_sha256"]
        }});
        assert_eq!(
            op_tool_result(path, &json!({"operation":export}))["isError"],
            true
        );
        assert!(!output.exists());
        let exported = op_tool_result(path, &json!({"operation":export,"confirm":true}));
        assert_ne!(exported["isError"], true, "{exported}");
        assert_eq!(
            &serde_json::from_slice::<Value>(&fs::read(output).unwrap()).unwrap(),
            report
        );
        assert_eq!(fs::read(&state).unwrap(), before);
    }

    #[test]
    fn promoter_reference_mcp_only_saves_the_confirmed_current_selection() {
        let dir = tempdir().unwrap();
        let (engine, request) = crate::engine::synthetic_epd_case(dir.path(), true);
        let state = dir.path().join("EPD marker project.json");
        let path = state.to_str().unwrap();
        engine.state().save_to_path(path).unwrap();
        let before = fs::read(&state).unwrap();
        let inspection = op_tool_result(path, &json!({
            "operation":{"InspectPromoterReferences":{"request":request}},
            "confirm":true
        }));
        let report = &inspection["structuredContent"]["result"]["promoter_references"];
        assert_eq!(report["locus_comparison"]["status"], "evaluated", "{inspection}");
        let operation = json!({"MaterializePromoterReferences":{
            "request":request,
            "expected_report_sha256":report["content_sha256"],
            "promoter_ids":["C"]
        }});
        let denied = op_tool_result(path, &json!({"operation":operation}));
        assert_eq!(denied["isError"], true);
        assert_eq!(fs::read(&state).unwrap(), before);
        let apply = || op_tool_result(path, &json!({"operation":operation,"confirm":true}));
        let accepted = apply();
        assert_ne!(accepted["isError"], true, "{accepted}");
        let after = fs::read(&state).unwrap();
        let reopened = load_state(path).unwrap();
        let markers = reopened.sequences["locus"]
            .features()
            .iter()
            .flat_map(|f| f.qualifier_values("epd_reference_id"))
            .collect::<Vec<_>>();
        assert_eq!(markers, ["C"]);
        assert_eq!(apply()["isError"], true);
        assert_eq!(fs::read(&state).unwrap(), after);
    }

    #[test]
    fn tata_mcp_routes_preserve_report_and_confirmation_gate() {
        let _lock = crate::tf_motifs::test_registry_lock()
            .lock()
            .unwrap_or_else(|poisoned| poisoned.into_inner());
        crate::tf_motifs::reload_builtin_for_test();
        let directory = tempdir().unwrap();
        let path = directory.path().join("tata.json");
        let mut state = ProjectState::default();
        // Synthetic DNA, no imported biological sequence.
        state.sequences.insert(
            "toy".into(),
            DNAsequence::from_sequence("CCCCTATAAAACCCC").unwrap(),
        );
        state.save_to_path(&path.to_string_lossy()).unwrap();
        let request = gentle_protocol::tata_boxes::TataBoxScreenRequest {
            seq_id: "toy".into(),
            scan_without_tss: true,
            ..Default::default()
        };
        let output = run_tool(
            DEFAULT_MCP_STATE_PATH,
            "op",
            json!({"confirm":true,"state_path":path,"operation":Operation::ScreenTataBoxes {request:request.clone(), path:None}}),
        );
        assert_eq!(output["result"]["isError"], false, "{output}");
        let report: gentle_protocol::tata_boxes::TataBoxScreenReport = serde_json::from_value(
            output["result"]["structuredContent"]["result"]["tata_box_screen"].clone(),
        )
        .unwrap();
        assert_eq!(
            report.schema,
            gentle_protocol::tata_boxes::TATA_BOX_SCREEN_SCHEMA
        );
        let before = std::fs::read(&path).unwrap();
        let operation = Operation::MaterializeTataBoxFeatures {
            request: gentle_protocol::tata_boxes::TataBoxMaterializeRequest {
                screen: request,
                expected_report_sha256: report.content_sha256,
                row_ids: vec![report.rows[0].row_id.clone()],
            },
        };
        let denied = run_tool(
            DEFAULT_MCP_STATE_PATH,
            "op",
            json!({"state_path":path,"operation":operation}),
        );
        assert_eq!(denied["result"]["isError"], true);
        assert_eq!(std::fs::read(&path).unwrap(), before);
        let added = run_tool(
            DEFAULT_MCP_STATE_PATH,
            "op",
            json!({"confirm":true,"state_path":path,"operation":operation}),
        );
        assert_eq!(added["result"]["isError"], false, "{added}");
    }

    #[test]
    fn duplex_resection_preview_mcp_route_is_advertised_once() {
        let tools = tool_list();
        let operation_tool = tools
            .as_array()
            .unwrap()
            .iter()
            .find(|tool| tool["name"] == "op")
            .unwrap();
        assert_eq!(
            operation_tool["commandPaths"]
                .as_array()
                .unwrap()
                .iter()
                .filter(|value| value.as_str() == Some("duplex resection-preview"))
                .count(),
            1,
            "advertise the exact read-only resection preview route once"
        );
    }

    #[test]
    fn termination_mcp_exact_screen_and_confirmation_preserve_state() {
        use gentle_protocol::transcription_termination::*;
        let tools = tool_list();
        let operation_tool = tools
            .as_array()
            .unwrap()
            .iter()
            .find(|tool| tool["name"] == "op")
            .unwrap();
        assert_eq!(operation_tool["mutating"], true);
        for path in ["terminators screen", "terminators materialize"] {
            assert_eq!(
                operation_tool["commandPaths"]
                    .as_array()
                    .unwrap()
                    .iter()
                    .filter(|value| value.as_str() == Some(path))
                    .count(),
                1,
                "advertise each termination route exactly once: {path}"
            );
        }
        fn digest(bytes: &[u8]) -> String {
            format!(
                "sha256:{}",
                ring::digest::digest(&ring::digest::SHA256, bytes)
                    .as_ref()
                    .iter()
                    .map(|b| format!("{b:02x}"))
                    .collect::<String>()
            )
        }
        let directory = tempdir().unwrap();
        let path = directory.path().join("termination state.json");
        let catalog_path = directory.path().join("O'Brien catalog.json");
        // Hand-crafted synthetic sequence/catalog, recreated by this test only.
        // Used to exercise MCP transport, byte-bound source and confirmation;
        // neither this invented element nor its asserted host is biological data.
        let element = "GCGCGCAAAAGCGCGCTTTTTTTT";
        let catalog = TerminationCatalog {
            schema: TERMINATION_CATALOG_SCHEMA.into(),
            catalog_id: "synthetic".into(),
            version: "1".into(),
            entries: vec![TerminationCatalogEntry {
                id: "invented".into(),
                label: "Synthetic element".into(),
                sequence: element.into(),
                sequence_sha256: digest(element.as_bytes()),
                host: "bacteria".into(),
                mechanism: "bacterial_intrinsic".into(),
                element_kind: TerminationGeometryKind::ElementMatch,
                source_url: "synthetic:src/mcp_server.rs".into(),
                source_version: "1".into(),
                recreation:
                    "Literal sequence in termination_mcp_exact_screen_and_confirmation_preserve_state"
                        .into(),
                redistribution_status: "synthetic".into(),
                approval_provenance: "hand-crafted software fixture".into(),
            }],
        };
        let catalog_bytes = serde_json::to_vec_pretty(&catalog).unwrap();
        std::fs::write(&catalog_path, &catalog_bytes).unwrap();
        let mut state = ProjectState::default();
        state.sequences.insert(
            "toy".into(),
            DNAsequence::from_sequence(&format!("AAA{element}CCC")).unwrap(),
        );
        state.save_to_path(&path.to_string_lossy()).unwrap();
        let request = TerminationScreenRequest {
            seq_id: "toy".into(),
            host: "bacteria".into(),
            polymerase: "bacterial_rnap".into(),
            catalog: Some(TerminationCatalogSource {
                path: catalog_path.to_string_lossy().into(),
                expected_sha256: digest(&catalog_bytes),
            }),
            ..Default::default()
        };
        let before = std::fs::read(&path).unwrap();
        let output = run_tool(
            DEFAULT_MCP_STATE_PATH,
            "op",
            json!({"confirm":true,"state_path":path,"operation":Operation::ScreenTranscriptionTermination {request:request.clone(),path:None}}),
        );
        assert_eq!(output["result"]["isError"], false, "{output}");
        assert_eq!(
            std::fs::read(&path).unwrap(),
            before,
            "inspection must not persist project state"
        );
        let report: TerminationScreenReport = serde_json::from_value(
            output["result"]["structuredContent"]["result"]["transcription_termination_screen"].clone(),
        )
        .unwrap();
        assert_eq!(report.schema, TERMINATION_SCREEN_SCHEMA);
        let row = report
            .rows
            .iter()
            .find(|r| r.evidence_kind == TerminationEvidenceKind::ReferenceMatch)
            .unwrap();
        assert_eq!(
            (row.start_0based, row.end_0based_exclusive, row.reverse),
            (3, 3 + element.len(), false)
        );
        let operation = Operation::MaterializeTranscriptionTerminationFeatures {
            request: TerminationMaterializeRequest {
                screen: request,
                expected_report_sha256: report.content_sha256,
                row_ids: vec![row.row_id.clone()],
            },
        };
        let denied = run_tool(
            DEFAULT_MCP_STATE_PATH,
            "op",
            json!({"state_path":path,"operation":operation}),
        );
        assert_eq!(denied["result"]["isError"], true, "{denied}");
        assert_eq!(std::fs::read(&path).unwrap(), before);
        let added = run_tool(
            DEFAULT_MCP_STATE_PATH,
            "op",
            json!({"confirm":true,"state_path":path,"operation":operation}),
        );
        assert_eq!(added["result"]["isError"], false, "{added}");
        let saved = ProjectState::load_from_path(&path.to_string_lossy()).unwrap();
        assert_eq!(saved.sequences["toy"].features().len(), 1);
    }

    #[test]
    fn mcp_op_runs_full_transcript_assay_panel_contract() {
        let temp = tempdir().expect("tempdir");
        let state_path = temp.path().join("mcp_transcript_assay_state.gentle.json");
        let (state, operation) = transcript_assay_panel_adapter_fixture();
        state
            .save_to_path(&state_path.to_string_lossy())
            .expect("save transcript assay state");
        let request = json!({
            "jsonrpc": "2.0",
            "id": 91,
            "method": "tools/call",
            "params": {
                "name": "op",
                "arguments": {
                    "confirm": true,
                    "state_path": state_path.to_string_lossy(),
                    "operation": serde_json::to_value(operation)
                        .expect("serialize transcript assay operation")
                }
            }
        });
        let response = run_single(DEFAULT_MCP_STATE_PATH, request);
        assert_eq!(
            response.pointer("/result/isError").and_then(Value::as_bool),
            Some(false)
        );
        let persisted = ProjectState::load_from_path(&state_path.to_string_lossy())
            .expect("load persisted transcript assay state");
        let engine = GentleEngine::from_state(persisted);
        let report = engine
            .get_transcript_assay_panel_report("patz1_endpoint_end_matrix")
            .expect("persisted transcript assay report");
        assert_eq!(report.schema, "gentle.transcript_assay_panel.v2");
        assert_eq!(report.assay_kind.as_str(), "endpoint_rt_pcr");
        assert_eq!(report.objective.as_str(), "isoform_end_matrix");
    }

    #[test]
    fn mcp_op_imports_primer_specificity_handoff() {
        let temp = tempdir().expect("tempdir");
        let state_path = temp.path().join("mcp_specificity_import_state.gentle.json");
        ProjectState::default()
            .save_to_path(&state_path.to_string_lossy())
            .expect("save specificity import state");
        let operation = primer_specificity_import_adapter_fixture(temp.path());
        let request = json!({
            "jsonrpc": "2.0",
            "id": 92,
            "method": "tools/call",
            "params": {
                "name": "op",
                "arguments": {
                    "confirm": true,
                    "state_path": state_path.to_string_lossy(),
                    "operation": serde_json::to_value(operation)
                        .expect("serialize specificity import operation")
                }
            }
        });
        let response = run_single(DEFAULT_MCP_STATE_PATH, request);
        assert_eq!(
            response.pointer("/result/isError").and_then(Value::as_bool),
            Some(false)
        );
        assert_eq!(
            response
                .pointer("/result/structuredContent/result/primer_specificity_report/schema")
                .and_then(Value::as_str),
            Some("gentle.primer_specificity_report.v4")
        );
        let report_id = response
            .pointer("/result/structuredContent/result/primer_specificity_report/report_id")
            .and_then(Value::as_str)
            .expect("MCP specificity import should return the persisted report id");
        assert!(report_id.starts_with("primer_specificity_"));
        let persisted = ProjectState::load_from_path(&state_path.to_string_lossy())
            .expect("load persisted specificity state");
        assert!(
            GentleEngine::from_state(persisted)
                .get_primer_specificity_report(report_id)
                .is_ok(),
            "MCP specificity import should persist the same report exposed to CLI and GUI"
        );
    }

    #[test]
    fn workflow_tool_with_confirm_applies_workflow_and_persists_state() {
        let temp = tempdir().expect("tempdir");
        let state_path = temp.path().join("mcp_workflow_state.gentle.json");
        let state_path_str = state_path.to_string_lossy().to_string();
        let request = json!({
            "jsonrpc": "2.0",
            "id": 10,
            "method": "tools/call",
            "params": {
                "name": "workflow",
                "arguments": {
                    "confirm": true,
                    "state_path": state_path_str,
                    "workflow": {
                        "run_id": "mcp-test",
                        "ops": [
                            {
                                "SetParameter": {
                                    "name": "max_fragments_per_container",
                                    "value": 111
                                }
                            },
                            {
                                "SetParameter": {
                                    "name": "max_fragments_per_container",
                                    "value": 222
                                }
                            }
                        ]
                    }
                }
            }
        });
        let response = run_single(DEFAULT_MCP_STATE_PATH, request);
        let is_error = response
            .pointer("/result/isError")
            .and_then(Value::as_bool)
            .unwrap_or(true);
        assert!(!is_error);
        let result_count = response
            .pointer("/result/structuredContent/result_count")
            .and_then(Value::as_u64)
            .unwrap_or(0);
        assert_eq!(result_count, 2);
        let persisted = ProjectState::load_from_path(&state_path.to_string_lossy())
            .expect("load persisted state");
        assert_eq!(persisted.parameters.max_fragments_per_container, 222);
    }

    #[test]
    fn mcp_ui_intent_tools_match_shared_shell_outputs() {
        let td = tempdir().expect("tempdir");
        let fasta_113 = td.path().join("h113.fa");
        let ann_113 = td.path().join("h113.gtf");
        let fasta_116 = td.path().join("h116.fa");
        let ann_116 = td.path().join("h116.gtf");
        let cache_dir = td.path().join("cache");
        fs::write(&fasta_113, ">chr1\nACGT\n").expect("write fasta 113");
        fs::write(
            &ann_113,
            "chr1\tsrc\tgene\t1\t4\t.\t+\t.\tgene_id \"G113\"; gene_name \"G113\";\n",
        )
        .expect("write ann 113");
        fs::write(&fasta_116, ">chr1\nACGTACGT\n").expect("write fasta 116");
        fs::write(
            &ann_116,
            "chr1\tsrc\tgene\t1\t8\t.\t+\t.\tgene_id \"G116\"; gene_name \"G116\";\n",
        )
        .expect("write ann 116");

        let catalog_path = td.path().join("catalog.json");
        let catalog_json = format!(
            r#"{{
  "Human GRCh38 Ensembl 113": {{
    "sequence_local": {},
    "annotations_local": {},
    "cache_dir": {}
  }},
  "Human GRCh38 Ensembl 116": {{
    "sequence_local": {},
    "annotations_local": {},
    "cache_dir": {}
  }}
}}"#,
            serde_json::json!(fasta_113),
            serde_json::json!(ann_113),
            serde_json::json!(cache_dir),
            serde_json::json!(fasta_116),
            serde_json::json!(ann_116),
            serde_json::json!(cache_dir)
        );
        fs::write(&catalog_path, catalog_json).expect("write catalog");
        let catalog = GenomeCatalog::from_json_file(catalog_path.to_string_lossy().as_ref())
            .expect("open catalog");
        catalog
            .prepare_genome_once("Human GRCh38 Ensembl 113")
            .expect("prepare 113");
        thread::sleep(Duration::from_millis(2));
        catalog
            .prepare_genome_once("Human GRCh38 Ensembl 116")
            .expect("prepare 116");

        let catalog_path_str = catalog_path.to_string_lossy().to_string();

        let mcp_intents = run_tool(DEFAULT_MCP_STATE_PATH, "ui_intents", json!({}));
        assert_eq!(
            mcp_intents
                .pointer("/result/isError")
                .and_then(Value::as_bool),
            Some(false)
        );
        let expected_intents = run_shared_ui_command(vec!["ui".to_string(), "intents".to_string()]);
        assert_eq!(mcp_intents["result"]["structuredContent"], expected_intents);

        let mcp_prepared = run_tool(
            DEFAULT_MCP_STATE_PATH,
            "ui_prepared_genomes",
            json!({
                "catalog_path": catalog_path_str,
                "species": "human"
            }),
        );
        assert_eq!(
            mcp_prepared
                .pointer("/result/isError")
                .and_then(Value::as_bool),
            Some(false)
        );
        let expected_prepared = run_shared_ui_command(vec![
            "ui".to_string(),
            "prepared-genomes".to_string(),
            "--catalog".to_string(),
            catalog_path.to_string_lossy().to_string(),
            "--species".to_string(),
            "human".to_string(),
        ]);
        assert_eq!(
            mcp_prepared["result"]["structuredContent"],
            expected_prepared
        );

        let mcp_latest = run_tool(
            DEFAULT_MCP_STATE_PATH,
            "ui_latest_prepared",
            json!({
                "catalog_path": catalog_path.to_string_lossy().to_string(),
                "species": "human"
            }),
        );
        assert_eq!(
            mcp_latest
                .pointer("/result/isError")
                .and_then(Value::as_bool),
            Some(false)
        );
        let expected_latest = run_shared_ui_command(vec![
            "ui".to_string(),
            "latest-prepared".to_string(),
            "human".to_string(),
            "--catalog".to_string(),
            catalog_path.to_string_lossy().to_string(),
        ]);
        assert_eq!(mcp_latest["result"]["structuredContent"], expected_latest);

        let mcp_intent = run_tool(
            DEFAULT_MCP_STATE_PATH,
            "ui_intent",
            json!({
                "action": "open",
                "target": "prepared-references",
                "catalog_path": catalog_path.to_string_lossy().to_string(),
                "species": "human",
                "latest": true
            }),
        );
        assert_eq!(
            mcp_intent
                .pointer("/result/isError")
                .and_then(Value::as_bool),
            Some(false)
        );
        let expected_intent = run_shared_ui_command(vec![
            "ui".to_string(),
            "open".to_string(),
            "prepared-references".to_string(),
            "--catalog".to_string(),
            catalog_path.to_string_lossy().to_string(),
            "--species".to_string(),
            "human".to_string(),
            "--latest".to_string(),
        ]);
        assert_eq!(mcp_intent["result"]["structuredContent"], expected_intent);

        let mcp_close_intent = run_tool(
            DEFAULT_MCP_STATE_PATH,
            "ui_intent",
            json!({
                "action": "close",
                "target": "pcr-design"
            }),
        );
        assert_eq!(
            mcp_close_intent
                .pointer("/result/isError")
                .and_then(Value::as_bool),
            Some(false)
        );
        let expected_close_intent = run_shared_ui_command(vec![
            "ui".to_string(),
            "close".to_string(),
            "pcr-design".to_string(),
        ]);
        assert_eq!(
            mcp_close_intent["result"]["structuredContent"],
            expected_close_intent
        );

        let mcp_sequence_intent = run_tool(
            DEFAULT_MCP_STATE_PATH,
            "ui_intent",
            json!({
                "action": "close",
                "target": "sequence-window",
                "seq_id": "fus_live"
            }),
        );
        assert_eq!(
            mcp_sequence_intent
                .pointer("/result/isError")
                .and_then(Value::as_bool),
            Some(false)
        );
        let expected_sequence_intent = run_shared_ui_command(vec![
            "ui".to_string(),
            "close".to_string(),
            "sequence-window".to_string(),
            "fus_live".to_string(),
        ]);
        assert_eq!(
            mcp_sequence_intent["result"]["structuredContent"],
            expected_sequence_intent
        );

        for action in ["open", "focus", "close"] {
            let result = run_tool(
                DEFAULT_MCP_STATE_PATH,
                "ui_intent",
                json!({
                    "action": action, "target": "splicing-expert", "seq_id": "locus", "feature_id": 2
                }),
            );
            let expected = run_shared_ui_command(vec![
                "ui".into(),
                action.into(),
                "splicing-expert".into(),
                "locus".into(),
                "2".into(),
            ]);
            assert_eq!(result["result"]["isError"], false);
            assert_eq!(result["result"]["structuredContent"], expected);
        }
        let missing_feature = run_tool(
            DEFAULT_MCP_STATE_PATH,
            "ui_intent",
            json!({
                "action": "open", "target": "splicing-expert", "seq_id": "locus"
            }),
        );
        assert_eq!(missing_feature["result"]["isError"], true);

        for (target, item_id) in [
            ("recent-project", "recent-deadbeef"),
            ("tutorial-project", "simple_pcr_selection_gui"),
            ("tutorial-guide", "agent_interfaces"),
        ] {
            let mcp_host_item_intent = run_tool(
                DEFAULT_MCP_STATE_PATH,
                "ui_intent",
                json!({
                    "action": "open",
                    "target": target,
                    "item_id": item_id
                }),
            );
            assert_eq!(
                mcp_host_item_intent
                    .pointer("/result/isError")
                    .and_then(Value::as_bool),
                Some(false)
            );
            let expected = run_shared_ui_command(vec![
                "ui".to_string(),
                "open".to_string(),
                target.to_string(),
                item_id.to_string(),
            ]);
            assert_eq!(
                mcp_host_item_intent["result"]["structuredContent"],
                expected
            );
        }

        let mcp_configuration_intent = run_tool(
            DEFAULT_MCP_STATE_PATH,
            "ui_intent",
            json!({
                "action": "open",
                "target": "configuration",
                "section": "microarrays"
            }),
        );
        assert_eq!(
            mcp_configuration_intent
                .pointer("/result/isError")
                .and_then(Value::as_bool),
            Some(false)
        );
        let expected_configuration_intent = run_shared_ui_command(vec![
            "ui".to_string(),
            "open".to_string(),
            "configuration".to_string(),
            "microarrays".to_string(),
        ]);
        assert_eq!(
            mcp_configuration_intent["result"]["structuredContent"],
            expected_configuration_intent
        );
    }

    #[test]
    fn mcp_ui_intent_invalid_target_options_return_shared_parse_error() {
        let response = run_tool(
            DEFAULT_MCP_STATE_PATH,
            "ui_intent",
            json!({
                "action": "open",
                "target": "agent-assistant",
                "latest": true
            }),
        );
        assert_eq!(
            response.pointer("/result/isError").and_then(Value::as_bool),
            Some(true)
        );
        let text = response
            .pointer("/result/content/0/text")
            .and_then(Value::as_str)
            .unwrap_or_default();
        assert!(
            text.contains("only supports --helpers/--catalog/--cache-dir/--filter/--species/--latest when TARGET is prepared-references"),
            "unexpected error text: {text}"
        );
    }

    #[test]
    fn mcp_blast_async_status_matches_shared_shell_contract() {
        let _guard = crate::engine_shell::BLAST_ASYNC_TEST_MUTEX
            .lock()
            .unwrap_or_else(|poisoned| poisoned.into_inner());
        let td = tempdir().expect("isolated MCP state directory");
        let state_path = td.path().join("state.json");
        let state_path = state_path.to_str().unwrap();
        // Synthetic absent files: deferred preflight must not consult host PATH.
        let blastn = crate::test_support::MissingToolFixture::new(
            "GENTLE_BLASTN_BIN",
            "__gentle_mcp_async_missing_blastn__.exe",
        );
        let makeblastdb = crate::test_support::MissingToolFixture::new(
            "GENTLE_MAKEBLASTDB_BIN",
            "__gentle_mcp_async_missing_makeblastdb__.exe",
        );
        crate::engine_shell::clear_blast_async_jobs_for_test();
        let started = run_tool(
            state_path,
            "blast_async_start",
            json!({
                "helpers": true,
                "genome_id": "missing_helper",
                "query_sequence": "ACGTACGT"
            }),
        );
        assert_eq!(
            started.pointer("/result/isError").and_then(Value::as_bool),
            Some(false)
        );
        assert_eq!(
            started["result"]["structuredContent"]["schema"],
            "gentle.blast_async_start.v2"
        );
        assert_eq!(
            started["result"]["structuredContent"]["binary_preflight_status"],
            "pending"
        );
        let job_id = started
            .pointer("/result/structuredContent/job/job_id")
            .and_then(Value::as_str)
            .unwrap_or_default()
            .to_string();
        assert!(!job_id.is_empty());

        // Wait until the async job reaches a terminal state to avoid racey
        // running->failed transitions between MCP and shared-shell snapshots.
        let deadline = std::time::Instant::now() + Duration::from_secs(10);
        let expected_status = loop {
            let status = run_shared_shell_command(vec![
                "helpers".to_string(),
                "blast-status".to_string(),
                job_id.clone(),
            ]);
            let state = status
                .pointer("/job/state")
                .and_then(Value::as_str)
                .unwrap_or("unknown");
            if matches!(state, "completed" | "failed" | "cancelled") {
                break status;
            }
            assert!(
                std::time::Instant::now() < deadline,
                "missing-tool preflight did not terminate; last status: {status}"
            );
            thread::sleep(Duration::from_millis(10));
        };

        assert_eq!(expected_status["job"]["state"], "failed");
        for (tool, expected) in [
            ("blastn", blastn.executable()),
            ("makeblastdb", makeblastdb.executable()),
        ] {
            let probe = &expected_status["job"]["binary_preflight"][tool];
            assert_eq!(probe["executable"], expected);
            assert_eq!(probe["found"], false);
            assert_eq!(probe["version_probe_ok"], false);
            assert!(probe["resolved_path"].is_null());
        }

        let mcp_status = run_tool(
            state_path,
            "blast_async_status",
            json!({
                "helpers": true,
                "job_id": job_id.clone()
            }),
        );
        assert_eq!(
            mcp_status
                .pointer("/result/isError")
                .and_then(Value::as_bool),
            Some(false)
        );
        assert_eq!(mcp_status["result"]["structuredContent"], expected_status);
        crate::engine_shell::clear_blast_async_jobs_for_test();
    }

    #[test]
    fn mcp_catalog_entry_tools_match_shared_shell_contracts() {
        let td = tempdir().expect("tempdir");
        let reference_catalog_path = write_reference_catalog_fixture(td.path());
        let helper_catalog_path = write_helper_catalog_fixture(td.path());
        let host_catalog_path = write_host_profile_catalog_fixture(td.path());

        let mcp_reference = run_tool(
            DEFAULT_MCP_STATE_PATH,
            "reference_catalog_entries",
            json!({
                "catalog_path": reference_catalog_path.clone(),
                "filter": "human"
            }),
        );
        assert_eq!(
            mcp_reference
                .pointer("/result/isError")
                .and_then(Value::as_bool),
            Some(false)
        );
        let expected_reference = run_shared_shell_command(vec![
            "genomes".to_string(),
            "list".to_string(),
            "--catalog".to_string(),
            reference_catalog_path.clone(),
            "--filter".to_string(),
            "human".to_string(),
        ]);
        assert_eq!(
            mcp_reference["result"]["structuredContent"],
            expected_reference
        );

        let mcp_helper = run_tool(
            DEFAULT_MCP_STATE_PATH,
            "helper_catalog_entries",
            json!({
                "catalog_path": helper_catalog_path.clone(),
                "filter": "factor xa"
            }),
        );
        assert_eq!(
            mcp_helper
                .pointer("/result/isError")
                .and_then(Value::as_bool),
            Some(false)
        );
        let expected_helper = run_shared_shell_command(vec![
            "helpers".to_string(),
            "list".to_string(),
            "--catalog".to_string(),
            helper_catalog_path.clone(),
            "--filter".to_string(),
            "factor xa".to_string(),
        ]);
        assert_eq!(mcp_helper["result"]["structuredContent"], expected_helper);

        let vocabulary_path = td.path().join("helper_semantics_vocabulary.json");
        fs::write(
            &vocabulary_path,
            r#"{
  "schema": "gentle.helper_semantics_vocabulary.v1",
  "terms": [
    {
      "axis": "component_kind",
      "value": "solubility_tag",
      "label": "Solubility tag",
      "aliases": ["mbp_tag"]
    }
  ]
}"#,
        )
        .expect("write vocabulary fixture");
        let vocabulary_path = vocabulary_path.to_string_lossy().to_string();
        let mcp_vocabulary = run_tool(
            DEFAULT_MCP_STATE_PATH,
            "helper_semantics_vocabulary",
            json!({
                "vocabulary_path": vocabulary_path.clone(),
                "filter": "mbp"
            }),
        );
        assert_eq!(
            mcp_vocabulary
                .pointer("/result/isError")
                .and_then(Value::as_bool),
            Some(false)
        );
        let expected_vocabulary = run_shared_shell_command(vec![
            "helpers".to_string(),
            "vocabulary".to_string(),
            "list".to_string(),
            "--vocabulary".to_string(),
            vocabulary_path,
            "--filter".to_string(),
            "mbp".to_string(),
        ]);
        assert_eq!(
            mcp_vocabulary["result"]["structuredContent"],
            expected_vocabulary
        );

        let mcp_host = run_tool(
            DEFAULT_MCP_STATE_PATH,
            "host_profile_catalog_entries",
            json!({
                "catalog_path": host_catalog_path.clone(),
                "filter": "deoR"
            }),
        );
        assert_eq!(
            mcp_host.pointer("/result/isError").and_then(Value::as_bool),
            Some(false)
        );
        let expected_host = run_shared_shell_command(vec![
            "hosts".to_string(),
            "list".to_string(),
            "--catalog".to_string(),
            host_catalog_path.clone(),
            "--filter".to_string(),
            "deoR".to_string(),
        ]);
        assert_eq!(mcp_host["result"]["structuredContent"], expected_host);
    }

    #[test]
    fn mcp_restriction_site_detail_matches_shared_shell_contract() {
        let td = tempdir().expect("tempdir");
        let state_path = td.path().join("restriction_site_state.json");
        let state_path_str = state_path.to_string_lossy().to_string();

        let mut dna = DNAsequence::from_sequence("AAGAATTCTT").expect("valid dna");
        *dna.restriction_enzymes_mut() = crate::enzymes::active_restriction_enzymes();
        dna.update_computed_features();
        let key = dna
            .restriction_enzyme_groups()
            .iter()
            .find(|(_, names)| names.iter().any(|name| name.eq_ignore_ascii_case("EcoRI")))
            .map(|(key, _)| key.clone())
            .expect("EcoRI site should exist");
        let cut_pos_1based = key.pos() as usize + 1;
        let recognition_start_1based = key.from() as usize + 1;
        let recognition_end_1based = key.to() as usize;

        let mut state = ProjectState::default();
        state.sequences.insert("restriction_mcp".to_string(), dna);
        state.save_to_path(&state_path_str).expect("save state");

        let response = run_tool(
            DEFAULT_MCP_STATE_PATH,
            "restriction_site_detail",
            json!({
                "state_path": state_path_str.clone(),
                "seq_id": "restriction_mcp",
                "cut_pos_1based": cut_pos_1based,
                "enzyme": "EcoRI",
                "recognition_start_1based": recognition_start_1based,
                "recognition_end_1based": recognition_end_1based
            }),
        );
        assert_eq!(
            response.pointer("/result/isError").and_then(Value::as_bool),
            Some(false)
        );

        let expected = {
            let state = ProjectState::load_from_path(&state_path_str).expect("load state");
            let mut engine = GentleEngine::from_state(state);
            let command = parse_shell_tokens(&[
                "inspect-feature-expert".to_string(),
                "restriction_mcp".to_string(),
                "restriction".to_string(),
                cut_pos_1based.to_string(),
                "--enzyme".to_string(),
                "EcoRI".to_string(),
                "--start".to_string(),
                recognition_start_1based.to_string(),
                "--end".to_string(),
                recognition_end_1based.to_string(),
            ])
            .expect("parse shell restriction detail");
            let run = execute_shell_command(&mut engine, &command)
                .expect("execute shell restriction detail");
            assert!(!run.state_changed);
            run.output
        };
        let structured = &response["result"]["structuredContent"];
        assert_eq!(structured, &expected);
        assert_eq!(structured["kind"].as_str(), Some("restriction_site"));
        let tooltip_lines = structured["data"]["tooltip_lines"]
            .as_array()
            .expect("tooltip lines");
        assert!(tooltip_lines.iter().any(|line| {
            line.as_str()
                .is_some_and(|line| line.contains("EcoRI | 1 site | 5' overhang (4 bp)"))
        }));
        assert!(
            tooltip_lines
                .iter()
                .any(|line| line.as_str() == Some("5' G^AATTC 3'"))
        );
    }

    #[test]
    fn mcp_construct_reasoning_tools_match_shared_shell_contracts() {
        let td = tempdir().expect("tempdir");
        let state_path = td.path().join("construct_reasoning_state.json");
        let state_path_str = state_path.to_string_lossy().to_string();

        let mut dna = DNAsequence::from_sequence("GAATTCTCTAGAGCGGCCGCTTT").expect("sequence");
        dna.features_mut().push(gb_io::seq::Feature {
            kind: "exon".into(),
            location: gb_io::seq::Location::simple_range(2, 10),
            qualifiers: vec![
                ("label".into(), Some("Confirmed exon".to_string())),
                ("evidence".into(), Some("supported by cDNA".to_string())),
            ],
        });
        dna.update_computed_features();
        let mut state = ProjectState::default();
        state
            .sequences
            .insert("adapter_capture_mcp".to_string(), dna);
        let mut engine = GentleEngine::from_state(state);
        let objective = engine
            .upsert_construct_objective(ConstructObjective {
                title: "MCP adapter capture".to_string(),
                goal: "Expose adapter capture shell summary via MCP".to_string(),
                adapter_restriction_capture_plans: vec![AdapterRestrictionCapturePlan {
                    capture_id: "mcs_capture".to_string(),
                    restriction_enzyme_name: "EcoRI".to_string(),
                    blunt_insert_required: true,
                    adapter_style: AdapterCaptureStyle::McsLike,
                    protection_mode: AdapterCaptureProtectionMode::InsertMethylation,
                    extra_retrieval_enzyme_names: vec!["XbaI".to_string(), "NotI".to_string()],
                    notes: vec![],
                }],
                ..ConstructObjective::default()
            })
            .expect("objective");
        let graph = engine
            .build_construct_reasoning_graph(
                "adapter_capture_mcp",
                Some(&objective.objective_id),
                Some("adapter_capture_mcp_graph"),
            )
            .expect("build graph");
        engine
            .state()
            .save_to_path(&state_path_str)
            .expect("save state");

        let mcp_list = run_tool(
            DEFAULT_MCP_STATE_PATH,
            "construct_reasoning_graphs",
            json!({
                "state_path": state_path_str,
                "seq_id": "adapter_capture_mcp"
            }),
        );
        assert_eq!(
            mcp_list.pointer("/result/isError").and_then(Value::as_bool),
            Some(false)
        );
        let expected_list = {
            let state = ProjectState::load_from_path(&state_path_str).expect("load state");
            let mut engine = GentleEngine::from_state(state);
            let command = parse_shell_tokens(&[
                "construct-reasoning".to_string(),
                "list-graphs".to_string(),
                "adapter_capture_mcp".to_string(),
            ])
            .expect("parse shell list");
            execute_shell_command(&mut engine, &command)
                .expect("execute shell list")
                .output
        };
        assert_eq!(mcp_list["result"]["structuredContent"], expected_list);

        let mcp_show = run_tool(
            DEFAULT_MCP_STATE_PATH,
            "construct_reasoning_graph",
            json!({
                "state_path": state_path_str,
                "graph_id": graph.graph_id.clone()
            }),
        );
        assert_eq!(
            mcp_show.pointer("/result/isError").and_then(Value::as_bool),
            Some(false)
        );
        let expected_show = {
            let state = ProjectState::load_from_path(&state_path_str).expect("load state");
            let mut engine = GentleEngine::from_state(state);
            let command = parse_shell_tokens(&[
                "construct-reasoning".to_string(),
                "show-graph".to_string(),
                graph.graph_id.clone(),
            ])
            .expect("parse shell show");
            execute_shell_command(&mut engine, &command)
                .expect("execute shell show")
                .output
        };
        assert_eq!(mcp_show["result"]["structuredContent"], expected_show);

        let annotation_id = graph
            .annotation_candidates
            .iter()
            .find(|candidate| candidate.role == crate::engine::ConstructRole::Exon)
            .map(|candidate| candidate.annotation_id.clone())
            .or_else(|| {
                graph
                    .annotation_candidates
                    .first()
                    .map(|candidate| candidate.annotation_id.clone())
            })
            .expect("annotation candidate id");
        let expected_set = {
            let state = ProjectState::load_from_path(&state_path_str).expect("load state");
            let mut engine = GentleEngine::from_state(state);
            let command = parse_shell_tokens(&[
                "construct-reasoning".to_string(),
                "set-annotation-status".to_string(),
                graph.graph_id.clone(),
                annotation_id.clone(),
                "accepted".to_string(),
            ])
            .expect("parse shell set status");
            execute_shell_command(&mut engine, &command)
                .expect("execute shell set status")
                .output
        };
        let mcp_set = run_tool(
            DEFAULT_MCP_STATE_PATH,
            "construct_reasoning_set_annotation_status",
            json!({
                "state_path": state_path_str,
                "graph_id": graph.graph_id.clone(),
                "annotation_id": annotation_id.clone(),
                "editable_status": "accepted"
            }),
        );
        assert_eq!(
            mcp_set.pointer("/result/isError").and_then(Value::as_bool),
            Some(false)
        );
        assert_eq!(
            normalize_construct_reasoning_status_output(
                mcp_set["result"]["structuredContent"].clone()
            ),
            normalize_construct_reasoning_status_output(expected_set)
        );

        let expected_writeback = {
            let state = ProjectState::load_from_path(&state_path_str).expect("load accepted state");
            let mut engine = GentleEngine::from_state(state);
            let command = parse_shell_tokens(&[
                "construct-reasoning".to_string(),
                "write-annotation".to_string(),
                graph.graph_id.clone(),
                annotation_id.clone(),
            ])
            .expect("parse shell write-annotation");
            execute_shell_command(&mut engine, &command)
                .expect("execute shell write-annotation")
                .output
        };
        let mcp_writeback = run_tool(
            DEFAULT_MCP_STATE_PATH,
            "construct_reasoning_write_annotation",
            json!({
                "state_path": state_path_str,
                "graph_id": graph.graph_id.clone(),
                "annotation_id": annotation_id
            }),
        );
        assert_eq!(
            mcp_writeback
                .pointer("/result/isError")
                .and_then(Value::as_bool),
            Some(false)
        );
        assert_eq!(
            normalize_construct_reasoning_status_output(
                mcp_writeback["result"]["structuredContent"].clone()
            ),
            normalize_construct_reasoning_status_output(expected_writeback)
        );
    }

    #[test]
    fn mcp_construct_reasoning_inspection_actions_match_shared_shell_contracts() {
        std::thread::Builder::new()
            .name("mcp-construct-reasoning-inspection-actions-test".to_string())
            .stack_size(16 * 1024 * 1024)
            .spawn(|| {
                let td = tempdir().expect("tempdir");
                let state_path = td.path().join("construct_reasoning_actions_state.json");
                let state_path_str = state_path.to_string_lossy().to_string();
                let sequence = format!(
                    "{}{}{}{}{}",
                    "ACGT".repeat(12),
                    "AAAAAAAAAAAAAA",
                    "ATATATATATATATATATAT",
                    "GATTACAGATTACCCGGGGATTACAGATTA",
                    "GCGTACGCTATTTTTAGCGTACGC"
                );
                let mut state = ProjectState::default();
                state.sequences.insert(
                    "seq_reasoning_similarity_mcp".to_string(),
                    DNAsequence::from_sequence(&sequence).expect("sequence"),
                );
                let mut engine = GentleEngine::from_state(state);
                let graph = engine
                    .build_construct_reasoning_graph("seq_reasoning_similarity_mcp", None, None)
                    .expect("build construct-reasoning graph");
                let repeat_fact = graph
                    .facts
                    .iter()
                    .find(|fact| fact.fact_type == "repeat_architecture_context")
                    .expect("repeat architecture fact");
                let protocol_action = graph
                    .inspection_actions
                    .iter()
                    .find(|action| {
                        action
                            .source_fact_ids
                            .iter()
                            .any(|id| id == &repeat_fact.fact_id)
                    })
                    .cloned()
                    .expect("protocol inspection action");
                let expected_dotplot_request = construct_reasoning_action_dotplot_request(
                    &protocol_action,
                    &graph.seq_id,
                    sequence.len(),
                )
                .expect("expected MCP dotplot request");
                engine
                    .state()
                    .save_to_path(&state_path_str)
                    .expect("save state");

                let mcp_list = run_tool(
                    DEFAULT_MCP_STATE_PATH,
                    "construct_reasoning_inspection_actions",
                    json!({
                        "state_path": state_path_str,
                        "graph_id": graph.graph_id.clone(),
                        "fact_id": repeat_fact.fact_id.clone()
                    }),
                );
                assert_eq!(
                    mcp_list.pointer("/result/isError").and_then(Value::as_bool),
                    Some(false)
                );
                let expected_list = {
                    let state = ProjectState::load_from_path(&state_path_str).expect("load state");
                    let mut engine = GentleEngine::from_state(state);
                    let command = parse_shell_tokens(&[
                        "construct-reasoning".to_string(),
                        "list-inspection-actions".to_string(),
                        graph.graph_id.clone(),
                        "--fact-id".to_string(),
                        repeat_fact.fact_id.clone(),
                    ])
                    .expect("parse shell list-inspection-actions");
                    execute_shell_command(&mut engine, &command)
                        .expect("execute shell list-inspection-actions")
                        .output
                };
                assert_eq!(mcp_list["result"]["structuredContent"], expected_list);

                let mcp_run = run_tool(
                    DEFAULT_MCP_STATE_PATH,
                    "construct_reasoning_run_inspection_action",
                    json!({
                        "state_path": state_path_str,
                        "graph_id": graph.graph_id.clone(),
                        "action_id": protocol_action.action_id.clone(),
                        "word_size": 4,
                        "step_bp": 1,
                        "max_mismatches": 0,
                        "tile_bp": 128,
                        "dotplot_id": "mcp_reasoning_action_plot"
                    }),
                );
                assert_eq!(
                    mcp_run.pointer("/result/isError").and_then(Value::as_bool),
                    Some(false)
                );
                let structured = &mcp_run["result"]["structuredContent"];
                assert_eq!(
                    structured["schema"].as_str(),
                    Some("gentle.construct_reasoning_inspection_action_dotplot_run.v1")
                );
                assert_eq!(
                    structured["action"]["action_id"].as_str(),
                    Some(protocol_action.action_id.as_str())
                );
                assert_eq!(
                    structured["dotplot"]["dotplot_id"].as_str(),
                    Some("mcp_reasoning_action_plot")
                );
                assert_eq!(
                    structured["dotplot"]["mode"].as_str(),
                    Some(protocol_action.mode.as_str())
                );
                assert_eq!(
                    structured["compute_parameters"]["span_start_0based"].as_u64(),
                    Some(expected_dotplot_request.span_start_0based as u64)
                );
                assert_eq!(
                    structured["compute_parameters"]["span_end_0based"].as_u64(),
                    Some(expected_dotplot_request.span_end_0based as u64)
                );
                assert_eq!(
                    structured["dotplot"]["span_start_0based"].as_u64(),
                    Some(expected_dotplot_request.span_start_0based as u64)
                );
                assert_eq!(
                    structured["dotplot"]["span_end_0based"].as_u64(),
                    Some(expected_dotplot_request.span_end_0based as u64)
                );
                let state = ProjectState::load_from_path(&state_path_str).expect("load run state");
                let engine = GentleEngine::from_state(state);
                assert!(
                    engine
                        .list_dotplot_views(Some("seq_reasoning_similarity_mcp"))
                        .iter()
                        .any(|view| view.dotplot_id == "mcp_reasoning_action_plot")
                );
            })
            .expect("spawn MCP construct-reasoning inspection action test")
            .join()
            .expect("MCP construct-reasoning inspection action test");
    }

    #[test]
    fn mcp_helper_interpretation_matches_engine_projection() {
        let td = tempdir().expect("tempdir");
        let helper_catalog_path = write_helper_catalog_fixture(td.path());
        let mcp_response = run_tool(
            DEFAULT_MCP_STATE_PATH,
            "helper_interpretation",
            json!({
                "catalog_path": helper_catalog_path.clone(),
                "helper_id": "pGEX"
            }),
        );
        assert_eq!(
            mcp_response
                .pointer("/result/isError")
                .and_then(Value::as_bool),
            Some(false)
        );
        let expected = json!({
            "query": "pGEX",
            "catalog_path": helper_catalog_path,
            "interpretation": GentleEngine::interpret_helper_genome("pGEX", Some(helper_catalog_path.as_str()))
                .expect("engine helper interpretation"),
        });
        assert_eq!(mcp_response["result"]["structuredContent"], expected);
    }
}
