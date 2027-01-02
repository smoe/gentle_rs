//! CLI binary entry point exposing direct commands and shared shell routing.

#[path = "gentle_cli/allele_hash_screen.rs"]
mod gentle_cli_allele_hash_screen;
#[path = "gentle_cli/args.rs"]
mod gentle_cli_args;
#[path = "gentle_cli/candidates.rs"]
mod gentle_cli_candidates;
#[path = "gentle_cli/doctor.rs"]
mod gentle_cli_doctor;
#[path = "gentle_cli/hosts.rs"]
mod gentle_cli_hosts;
#[path = "gentle_cli/pools.rs"]
mod gentle_cli_pools;
#[path = "gentle_cli/protocol_cartoon.rs"]
mod gentle_cli_protocol_cartoon;
#[path = "gentle_cli/reference.rs"]
mod gentle_cli_reference;
#[path = "gentle_cli/rendering.rs"]
mod gentle_cli_rendering;
#[path = "gentle_cli/reporters.rs"]
mod gentle_cli_reporters;
#[path = "gentle_cli/rescue_screen.rs"]
mod gentle_cli_rescue_screen;
#[path = "gentle_cli/resources.rs"]
mod gentle_cli_resources;
#[path = "gentle_cli/services.rs"]
mod gentle_cli_services;
#[path = "gentle_cli/tss_output.rs"]
mod gentle_cli_tss_output;

use gentle::{
    about,
    cli_support::load_state_or_default,
    engine::{
        DEFAULT_HOST_PROFILE_CATALOG_PATH, DEFAULT_JASPAR_PRESENTATION_RANDOM_SEED,
        DEFAULT_JASPAR_PRESENTATION_RANDOM_SEQUENCE_LENGTH_BP, DbSnpFetchProgress, Engine,
        EngineStateSummary, GenomeAnnotationScope, GenomeGeneExtractMode,
        GenomeTrackImportProgress, GentleEngine, LifecycleRequest, Operation, OperationProgress,
        PrimerDesignProgress, ProjectState, ReporterConstraints, ReporterCorpusExportFormat,
        RnaReadInterpretProgress, SharedAssetActivityStatus, TfbsProgress,
    },
    engine_shell::{
        DEFAULT_CLONING_ROUTINE_CATALOG_PATH, ShellCommand, ShellExecutionOptions,
        ShellProgressCallback, cloning_routine_families_from_catalog,
        execute_shell_command_with_options, parse_shell_line, parse_shell_tokens,
        parse_workflow_json_payload, shell_help_text,
    },
    genomes::{
        GenomeGeneRecord, PrepareGenomeProgress, default_catalog_discovery_label,
        default_catalog_discovery_token, default_helper_semantics_vocabulary_discovery_label,
    },
    resource_status::resource_catalog_status,
    runtime_status,
    service_readiness::service_readiness_status,
};
#[cfg(test)]
use gentle_protocol::CollectionSubjectRef;
use gentle_protocol::{EngineError, ErrorCode};
use regex::{Regex, RegexBuilder};
use serde::{Deserialize, Serialize};
use serde_json::json;
use std::{
    collections::{BTreeSet, HashMap},
    env, fs,
    path::Path,
    sync::{Arc, Mutex},
};

#[cfg(test)]
use gentle::engine::{
    QpcrTranscriptSpecificityEvidence, QpcrTranscriptTargetingMode, TranslationSpeedMark,
    TranslationSpeedProfile,
};

const DEFAULT_STATE_PATH: &str = ".gentle_state.json";
const CLI_STACK_SIZE: usize = 16 * 1024 * 1024;
const DEFAULT_REBASE_RESOURCE_PATH: &str = "data/resources/rebase.enzymes.json";
const DEFAULT_JASPAR_RESOURCE_PATH: &str = "data/resources/jaspar.motifs.json";
const DEFAULT_JASPAR_REMOTE_METADATA_PATH: &str = "data/resources/jaspar.remote_metadata.json";
const DEFAULT_JASPAR_BENCHMARK_PATH: &str = "data/resources/jaspar.registry_benchmark.json";
const DEFAULT_PROMOTER_EXTRACT_UPSTREAM_BP: usize = 1000;
const DEFAULT_PROMOTER_EXTRACT_DOWNSTREAM_BP: usize = 200;

fn parse_bool_flag(raw: &str) -> Option<bool> {
    match raw.trim().to_ascii_lowercase().as_str() {
        "true" | "1" | "yes" | "y" | "on" => Some(true),
        "false" | "0" | "no" | "n" | "off" => Some(false),
        _ => None,
    }
}

fn explicit_catalog_arg(catalog_path: &Option<String>) -> Option<&str> {
    catalog_path
        .as_deref()
        .map(str::trim)
        .filter(|v| !v.is_empty())
}

fn effective_catalog_label(catalog_path: &Option<String>, helper_mode: bool) -> String {
    explicit_catalog_arg(catalog_path)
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

fn operation_catalog_arg(catalog_path: &Option<String>, helper_mode: bool) -> Option<String> {
    explicit_catalog_arg(catalog_path)
        .map(|value| value.to_string())
        .or_else(|| helper_mode.then(|| default_catalog_discovery_token(true).to_string()))
}

#[derive(Debug, Clone, Serialize, Deserialize)]
struct RebaseEnzymeRecord {
    id: usize,
    name: String,
    sequence: String,
    cut: isize,
    overlap: isize,
    #[serde(rename = "type")]
    enzyme_type: String,
    #[serde(skip_serializing_if = "Option::is_none")]
    note: Option<String>,
    #[serde(skip_serializing_if = "Option::is_none")]
    prototype: Option<String>,
    #[serde(skip_serializing_if = "Option::is_none")]
    suppliers: Option<Vec<String>>,
    #[serde(skip_serializing_if = "Option::is_none")]
    commercial: Option<bool>,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
struct JasparMotifRecord {
    id: String,
    #[serde(skip_serializing_if = "Option::is_none")]
    name: Option<String>,
    consensus_iupac: String,
    length: usize,
    pfm: JasparPfmRows,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
struct JasparPfmRows {
    a: Vec<f64>,
    c: Vec<f64>,
    g: Vec<f64>,
    t: Vec<f64>,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
struct JasparMotifSnapshot {
    schema: String,
    source: String,
    fetched_at_unix_ms: u128,
    motif_count: usize,
    motifs: Vec<JasparMotifRecord>,
}

fn now_unix_ms() -> u128 {
    std::time::SystemTime::now()
        .duration_since(std::time::UNIX_EPOCH)
        .map(|d| d.as_millis())
        .unwrap_or(0)
}

fn is_iupac_base(c: char) -> bool {
    matches!(
        c.to_ascii_uppercase(),
        'A' | 'C'
            | 'G'
            | 'T'
            | 'U'
            | 'W'
            | 'S'
            | 'M'
            | 'K'
            | 'R'
            | 'Y'
            | 'B'
            | 'D'
            | 'H'
            | 'V'
            | 'N'
    )
}

fn parse_int_pair_in_parens(spec: &str) -> Option<(isize, isize)> {
    let start = spec.find('(')?;
    let end = spec[start + 1..].find(')')? + start + 1;
    let inside = &spec[start + 1..end];
    let slash = inside.find('/')?;
    let left = inside[..slash].trim().parse::<isize>().ok()?;
    let right = inside[slash + 1..].trim().parse::<isize>().ok()?;
    Some((left, right))
}

fn parse_rebase_site(spec: &str) -> Option<(String, isize, isize)> {
    let sequence: String = spec
        .chars()
        .filter(|c| is_iupac_base(*c))
        .map(|c| c.to_ascii_uppercase())
        .collect();
    if sequence.is_empty() {
        return None;
    }

    if let Some((top, bottom)) = parse_int_pair_in_parens(spec) {
        let cut = if top == 0 { 1 } else { top };
        return Some((sequence, cut, bottom - top));
    }

    let mut pos = 0isize;
    let mut top_cut: Option<isize> = None;
    let mut bottom_cut: Option<isize> = None;
    for ch in spec.chars() {
        if is_iupac_base(ch) {
            pos += 1;
            continue;
        }
        if ch == '^' {
            top_cut = Some(pos);
        } else if ch == '_' {
            bottom_cut = Some(pos);
        }
    }

    let cut = top_cut.unwrap_or(1);
    let overlap = match (top_cut, bottom_cut) {
        (Some(t), Some(b)) => b - t,
        _ => 0,
    };
    Some((sequence, cut, overlap))
}

fn parse_suppliers(field: Option<&String>) -> Vec<String> {
    let Some(value) = field else {
        return vec![];
    };
    value
        .chars()
        .filter(|c| c.is_ascii_alphanumeric())
        .map(|c| c.to_string())
        .collect()
}

fn parse_rebase_withrefm(text: &str, commercial_only: bool) -> Vec<RebaseEnzymeRecord> {
    let mut fields: HashMap<String, String> = HashMap::new();
    let mut last_tag: Option<String> = None;
    let mut out: Vec<RebaseEnzymeRecord> = vec![];

    let push_entry = |fields: &HashMap<String, String>, out: &mut Vec<RebaseEnzymeRecord>| {
        let Some(name) = fields.get("1").cloned() else {
            return;
        };
        let Some(spec) = fields.get("3").cloned() else {
            return;
        };
        let Some((sequence, cut, overlap)) = parse_rebase_site(&spec) else {
            return;
        };
        let suppliers = parse_suppliers(fields.get("7"));
        let commercial = !suppliers.is_empty();
        if commercial_only && !commercial {
            return;
        }
        let id = out.len() + 1;
        out.push(RebaseEnzymeRecord {
            id,
            name: name.trim().to_string(),
            sequence,
            cut,
            overlap,
            enzyme_type: "restriction".to_string(),
            note: fields.get("5").cloned().filter(|s| !s.trim().is_empty()),
            prototype: fields.get("2").cloned().filter(|s| !s.trim().is_empty()),
            suppliers: if suppliers.is_empty() {
                None
            } else {
                Some(suppliers)
            },
            commercial: Some(commercial),
        });
    };

    for raw in text.lines() {
        let line = raw.trim_end();
        if line.trim() == "//" {
            push_entry(&fields, &mut out);
            fields.clear();
            last_tag = None;
            continue;
        }
        if let Some(rest) = line.strip_prefix('<')
            && let Some(pos) = rest.find('>')
        {
            let tag = rest[..pos].trim().to_string();
            let value = rest[pos + 1..].trim().to_string();
            fields.insert(tag.clone(), value);
            last_tag = Some(tag);
            continue;
        }
        if let Some(tag) = &last_tag {
            let extra = line.trim();
            if !extra.is_empty() {
                let entry = fields.entry(tag.clone()).or_default();
                if !entry.is_empty() {
                    entry.push(' ');
                }
                entry.push_str(extra);
            }
        }
    }
    if !fields.is_empty() {
        push_entry(&fields, &mut out);
    }
    out
}

fn parse_jaspar_row(line: &str) -> Result<(char, Vec<f64>), String> {
    let trimmed = line.trim();
    if trimmed.is_empty() {
        return Err("Empty JASPAR row".to_string());
    }
    let base = trimmed
        .chars()
        .next()
        .ok_or_else(|| "Missing JASPAR base row label".to_string())?
        .to_ascii_uppercase();
    if !matches!(base, 'A' | 'C' | 'G' | 'T') {
        return Err(format!("Unsupported JASPAR row label '{base}'"));
    }
    let payload = trimmed[1..].replace(['[', ']', ','], " ");
    let values = payload
        .split_whitespace()
        .map(|v| {
            v.parse::<f64>()
                .map_err(|e| format!("Invalid JASPAR matrix number '{v}': {e}"))
        })
        .collect::<Result<Vec<_>, _>>()?;
    if values.is_empty() {
        return Err("JASPAR row has no values".to_string());
    }
    Ok((base, values))
}

fn bases_to_iupac(mut bases: Vec<char>) -> char {
    bases.sort_unstable();
    bases.dedup();
    match bases.as_slice() {
        ['A'] => 'A',
        ['C'] => 'C',
        ['G'] => 'G',
        ['T'] => 'T',
        ['A', 'C'] => 'M',
        ['A', 'G'] => 'R',
        ['A', 'T'] => 'W',
        ['C', 'G'] => 'S',
        ['C', 'T'] => 'Y',
        ['G', 'T'] => 'K',
        ['A', 'C', 'G'] => 'V',
        ['A', 'C', 'T'] => 'H',
        ['A', 'G', 'T'] => 'D',
        ['C', 'G', 'T'] => 'B',
        _ => 'N',
    }
}

fn matrix_consensus_iupac(a: &[f64], c: &[f64], g: &[f64], t: &[f64]) -> Result<String, String> {
    if !(a.len() == c.len() && c.len() == g.len() && g.len() == t.len()) {
        return Err("JASPAR rows do not have equal length".to_string());
    }
    let mut out = String::with_capacity(a.len());
    for i in 0..a.len() {
        let max_val = a[i].max(c[i]).max(g[i]).max(t[i]);
        if max_val <= 0.0 {
            out.push('N');
            continue;
        }
        let mut winners = Vec::new();
        if (a[i] - max_val).abs() < f64::EPSILON {
            winners.push('A');
        }
        if (c[i] - max_val).abs() < f64::EPSILON {
            winners.push('C');
        }
        if (g[i] - max_val).abs() < f64::EPSILON {
            winners.push('G');
        }
        if (t[i] - max_val).abs() < f64::EPSILON {
            winners.push('T');
        }
        out.push(bases_to_iupac(winners));
    }
    Ok(out)
}

fn parse_jaspar_motifs(text: &str) -> Result<Vec<JasparMotifRecord>, String> {
    let lines = text.lines().collect::<Vec<_>>();
    let mut i = 0usize;
    let mut motifs = Vec::new();

    while i < lines.len() {
        let line = lines[i].trim();
        i += 1;
        if line.is_empty() {
            continue;
        }
        if !line.starts_with('>') {
            continue;
        }
        let header = line.trim_start_matches('>').trim();
        let mut parts = header.splitn(2, char::is_whitespace);
        let id = parts
            .next()
            .ok_or_else(|| "Malformed JASPAR header".to_string())?
            .trim()
            .to_string();
        let name = parts
            .next()
            .map(|s| s.trim().to_string())
            .filter(|s| !s.is_empty());

        let mut rows: HashMap<char, Vec<f64>> = HashMap::new();
        while i < lines.len() {
            let row_line = lines[i].trim();
            if row_line.is_empty() {
                i += 1;
                continue;
            }
            if row_line.starts_with('>') {
                break;
            }
            let (base, vals) = parse_jaspar_row(row_line)?;
            rows.insert(base, vals);
            i += 1;
            if rows.len() == 4 {
                break;
            }
        }

        let (Some(a), Some(c), Some(g), Some(t)) = (
            rows.get(&'A'),
            rows.get(&'C'),
            rows.get(&'G'),
            rows.get(&'T'),
        ) else {
            return Err(format!(
                "JASPAR motif '{id}' is missing one or more A/C/G/T rows"
            ));
        };
        let consensus = matrix_consensus_iupac(a, c, g, t)?;
        motifs.push(JasparMotifRecord {
            id,
            name,
            length: consensus.len(),
            consensus_iupac: consensus,
            pfm: JasparPfmRows {
                a: a.clone(),
                c: c.clone(),
                g: g.clone(),
                t: t.clone(),
            },
        });
    }

    Ok(motifs)
}

fn ensure_parent_dir(path: &str) -> Result<(), String> {
    let parent = Path::new(path)
        .parent()
        .map(|p| p.to_path_buf())
        .unwrap_or_else(|| Path::new(".").to_path_buf());
    fs::create_dir_all(parent)
        .map_err(|e| format!("Could not create output directory for '{path}': {e}"))
}

fn usage_text() -> String {
    format!(
        "Usage:\n  \
  gentle_cli --help\n  \
  gentle_cli --version\n  \
  gentle_cli help [COMMAND ...] [--format text|json|markdown] [--interface all|cli-direct|cli-shell|gui-shell|gui-menu|js|lua|mcp]\n  \
  gentle_cli [--state PATH|--project PATH] [--progress|--progress-stderr|--progress-stdout] [--full-report] COMMAND ...\n\n  \
  gentle_cli [--state PATH|--project PATH] capabilities\n  \
  gentle_cli [--state PATH|--project PATH] introspect facts|capabilities|readiness|verify-effects|all [...]\n  \
  gentle_cli [--state PATH|--project PATH] doctor --agent\n  \
  gentle_cli [--state PATH|--project PATH] op '<operation-json>'|JSON_FILE\n  \
  gentle_cli [--state PATH|--project PATH] workflow '<workflow-json>'|JSON_FILE\n  \
  gentle_cli [--state PATH|--project PATH] state-summary\n  \
  gentle_cli [--state PATH|--project PATH] export-state PATH\n  \
  gentle_cli [--state PATH|--project PATH] import-state PATH\n  \
  gentle_cli [--state PATH|--project PATH] save-project PATH\n  \
  gentle_cli [--state PATH|--project PATH] load-project PATH\n  \
  gentle_cli [--state PATH|--project PATH] shell 'COMMAND ...'\n\n  \
  gentle_cli reporters list [--filter TEXT] [--limit N] [--output PATH]\n  \
  gentle_cli reporters recommend [--assay NAME] [--chassis HOST] [--color COLOR] [--class CLASS] [--max-length-bp N]\n  \
  gentle_cli reporters export-corpus OUTPUT.json|OUTPUT.jsonl [--format json|jsonl]\n\n  \
  gentle_cli reporters plan-handoff CANDIDATE_SET.json [--candidate-id ID] [--catalog PATH] [--backbone-seq-id ID] [--backbone-path PATH] [--backbone-catalog-id ID] [--helper-catalog PATH] [--reference-fragment-seq-id ID] [--alternate-fragment-seq-id ID] [--output-prefix PREFIX] [--output FILE.json]\n\n  \
  gentle_cli [--state PATH|--project PATH] dotplot preview (SEQ_ID|--sequence-text DNA) [--reference-seq ID|--reference-sequence-text DNA] [--mode MODE] [--start N] [--end N] [--ref-start N] [--ref-end N] [--word-size N] [--step N] [--max-mismatches N] [--tile-bp N] [--flex-model at_richness|at_skew [--flex-bin-bp N] [--flex-smoothing-bp N]] [--output FILE.svg|FILE.json]\n  \
  gentle_cli sequence-file preview PATH\n  \
  gentle_cli [--state PATH] sequence-file export PATH --record N --expected-sha256 HASH --output FILE.svg|FILE.gb|FILE.embl [--enzyme-set NAME]\n  \
  gentle_cli [--state PATH] enzyme-sets list|reset|select NAME|delete NAME|import PATH|export PATH\n  \
  gentle_cli [--state PATH] enzyme-sets create NAME --enzymes CSV | edit NAME [--rename NEW_NAME] [--enzymes CSV] | custom --enzymes CSV\n  \
  gentle_cli [--state PATH|--project PATH] flex preview (SEQ_ID|--sequence-text DNA) [--start N] [--end N] [--model at_richness|at_skew] [--bin-bp N] [--smoothing-bp N] [--output FILE.svg|FILE.json]\n  \
  gentle_cli [--state PATH|--project PATH] promoters reference-inspect REQUEST_JSON_OR_@FILE\n  \
  gentle_cli [--state PATH|--project PATH] promoters reference-export REQUEST_JSON_OR_@FILE --output FILE.json|FILE.tsv [--approve SHA256]\n  \
  gentle_cli [--state PATH|--project PATH] promoters reference-materialize REQUEST_JSON_OR_@FILE --approve SHA256 --id EPD_ID [--id EPD_ID ...]\n  \
  gentle_cli [--state PATH|--project PATH] promoters panel-readiness request REQUEST_JSON_OR_@FILE [--path REPORT.json]\n  \
  gentle_cli [--state PATH|--project PATH] promoters panel-readiness proposal PROPOSAL_JSON_OR_@FILE [--approve DIGEST] [--path REPORT.json]\n  \
  gentle_cli [--state PATH|--project PATH] promoters panel-plan REQUEST_JSON_OR_@FILE [--path PROPOSAL.json]\n  \
  gentle_cli [--state PATH|--project PATH] promoters panel-materialize PROPOSAL_JSON_OR_@FILE --approve DIGEST\n\n  \
  gentle_cli rescue-screen --transcript-fasta PATH [--transcript-fasta PATH ...] --genes SYM[,SYM,...] [--gene SYM ...] (--reads PATH [--reads PATH ...] | --read-pair R1,R2 [--read-pair R1,R2 ...]) [--exon-fasta PATH] [--junction-fasta PATH] [--exon-intron-boundary-fasta PATH] [--intron-fasta PATH] [--genomic-region-fasta PATH] [--read-id-allowlist PATH] [--salmon-unmapped-names PATH] [--salmon-mappings-sam PATH] [--kmer-len N] [--min-kmer-hits N] [--gene-symbol-tag KEY ...] --output-prefix PREFIX\n\n  \
  gentle_cli [--state PATH|--project PATH] allele-hash-screen --gene GENE --transcript-fasta PATH (--variant-table PATH | --vcf PATH --transcript-map PATH [--vcf-sample SAMPLE]) [--from-rna-report REPORT_ID] [--read-file PATH ...] [--read-pair R1,R2 ...] [--salmon-unmapped-names PATH] [--salmon-mappings-sam PATH] [--read-id-allowlist PATH] [--kmer-len N] [--min-unique-kmer-hits N] [--min-informative-reads N] [--balanced-band-lo F] [--balanced-band-hi F] [--max-inline-read-calls N] --out OUT_DIR\n\n  \
  gentle_cli allele-hash-screen --interpret-cdna REQUEST_JSON_OR_@FILE [--format json|tsv|summary]\n\n  \
  Tip: pass @file.json instead of inline JSON\n  \
  --project is an alias of --state for project.gentle.json files\n  \
  TSS exports print a compact summary by default; --full-report restores complete result JSON on stdout.\n  \
  Full scored data is always saved as OUTPUT_DIR/report.json when exporting.\n\n  \
  Shared command reference (generated from docs/glossary.json):\n  \
  {shell_help}",
        shell_help = shell_help_text()
    )
}
fn usage() {
    println!("{}", usage_text());
}

const SHELL_FORWARDED_COMMANDS: &[&str] = &[
    "batch",
    "cache",
    "hosts",
    "genomes",
    "helpers",
    "agents",
    "ui",
    "routines",
    "gene-groups",
    "gene-sets",
    "gene-locus",
    "nanostructures",
    "gel-image",
    "promoters",
    "terminators",
    "collections",
    "planning",
    "gibson",
    "panels",
    "macros",
    "resources",
    "services",
    "catalog",
    "import-pool",
    "ladders",
    "proteases",
    "racks",
    "guides",
    "features",
    "mirna",
    "primers",
    "dotplot",
    "transcripts",
    "flex",
    "splicing-refs",
    "align",
    "reverse-translate",
    "sequence-design",
    "sequence-file",
    "enzyme-sets",
    "taxonomy",
    "codon-optimization",
    "rna-reads",
    "cutrun",
    "tracks",
    "arrays",
    "genbank",
    "dbsnp",
    "variant",
    "uniprot",
    "ensembl-gene",
    "ensembl-region",
    "ensembl-protein",
    "screenshot-window",
    "inspect-feature-expert",
    "render-feature-expert-svg",
];

fn is_shell_forwarded_command(command: &str) -> bool {
    SHELL_FORWARDED_COMMANDS.contains(&command)
}

fn parse_forwarded_shell_command(
    args: &[String],
    cmd_idx: usize,
) -> Result<Option<ShellCommand>, String> {
    if args.len() <= cmd_idx {
        return Ok(None);
    }
    let command = &args[cmd_idx];
    if !is_shell_forwarded_command(command.as_str()) {
        return Ok(None);
    }
    let tokens = args[cmd_idx..].to_vec();
    let shell_command = parse_shell_tokens(&tokens)?;
    Ok(Some(shell_command))
}

fn load_json_arg(value: &str) -> Result<String, String> {
    fn strip_shebang_line(raw: &str) -> String {
        if !raw.starts_with("#!") {
            return raw.to_string();
        }
        match raw.split_once('\n') {
            Some((_, rest)) => rest.to_string(),
            None => String::new(),
        }
    }

    let trimmed = value.trim();
    if let Some(path) = trimmed.strip_prefix('@') {
        let path = path.trim();
        if path.is_empty() {
            return Err("Could not read JSON file '': empty path".to_string());
        }
        let text = fs::read_to_string(path)
            .map_err(|e| format!("Could not read JSON file '{path}': {e}"))?;
        return Ok(strip_shebang_line(&text));
    }
    if trimmed.starts_with('{') || trimmed.starts_with('[') {
        return Ok(value.to_string());
    }
    let candidate = Path::new(trimmed);
    if candidate.is_file() {
        let text = fs::read_to_string(candidate).map_err(|e| {
            format!(
                "Could not read JSON file '{}': {e}",
                candidate.to_string_lossy()
            )
        })?;
        return Ok(strip_shebang_line(&text));
    }
    Ok(value.to_string())
}

fn execute_direct_operation(
    operation: Operation,
    state_path: &str,
    progress_sink: Option<ProgressSink>,
) -> Result<gentle::engine::OpResult, String> {
    // Preserve the legacy save policy for other operations. Inspection must
    // neither create a missing project nor rewrite an existing representation.
    let lifecycle = LifecycleRequest::Operation(&operation);
    let preserves_state_file = lifecycle.preserves_project_content();
    let mut engine = GentleEngine::from_state_for(load_state(state_path)?, lifecycle);
    engine
        .set_host_project_path(Some(Path::new(state_path)))
        .map_err(|e| e.to_string())?;
    let result = if let Some(sink) = progress_sink {
        let mut printer = ProgressPrinter::new(sink);
        engine
            .apply_with_progress(operation, |p| {
                printer.on_progress(p);
                true
            })
            .map_err(|e| e.to_string())?
    } else {
        engine.apply(operation).map_err(|e| e.to_string())?
    };
    if !preserves_state_file {
        engine
            .state()
            .save_to_path(state_path)
            .map_err(|e| e.to_string())?;
    }
    Ok(result)
}

fn is_text_input_url(path_or_url: &str) -> bool {
    path_or_url.starts_with("http://") || path_or_url.starts_with("https://")
}

fn read_text_url(url: &str) -> Result<String, String> {
    let response = std::panic::catch_unwind(|| reqwest::blocking::get(url))
        .map_err(|_| format!("Could not fetch URL '{url}': networking backend panicked"))?
        .map_err(|e| format!("Could not fetch URL '{url}': {e}"))?;
    if !response.status().is_success() {
        return Err(format!(
            "Could not fetch URL '{url}': HTTP {}",
            response.status()
        ));
    }
    response
        .text()
        .map_err(|e| format!("Could not read URL response '{url}': {e}"))
}

fn read_text_file(path: &str) -> Result<String, String> {
    fs::read_to_string(path).map_err(|e| format!("Could not read file '{path}': {e}"))
}

fn read_text_input(path_or_url: &str) -> Result<String, String> {
    if is_text_input_url(path_or_url) {
        read_text_url(path_or_url)
    } else {
        read_text_file(path_or_url)
    }
}

fn load_state(path: &str) -> Result<ProjectState, String> {
    load_state_or_default(path)
}

fn shell_text_projection(value: &serde_json::Value) -> Option<&str> {
    let junctions = &value["result"]["probe_junctions"];
    if junctions["schema"] == gentle::engine::PROBE_JUNCTION_SCHEMA {
        return junctions["tsv"].as_str().or_else(|| junctions["svg"].as_str());
    }
    let matrix = &value["result"]["probe_transcript_matrix"];
    if matrix["schema"] == gentle_protocol::probe_transcripts::PROBE_TRANSCRIPT_MATRIX_SCHEMA {
        return matrix["tsv"].as_str().or_else(|| matrix["svg"].as_str());
    }
    let map = &value["result"]["gene_expression_map"];
    if map["schema"] == gentle_protocol::gene_expression_map::GENE_EXPRESSION_MAP_SCHEMA {
        return map["tsv"].as_str().or_else(|| map["svg"].as_str());
    }
    let genes = &value["result"]["gene_heatmap"];
    if genes["schema"] == gentle_protocol::gene_heatmap::GENE_HEATMAP_SCHEMA {
        return genes["tsv"].as_str().or_else(|| genes["svg"].as_str());
    }
    let heatmap = &value["result"]["gene_set_heatmap"];
    if heatmap["schema"] == gentle_protocol::gene_set_heatmap::GENE_SET_HEATMAP_SCHEMA {
        return heatmap["tsv"].as_str().or_else(|| heatmap["svg"].as_str());
    }
    let groups = &value["result"]["gene_set_groups"];
    if groups["schema"] == gentle_protocol::gene_set_groups::GENE_SET_GROUPS_SCHEMA {
        return groups["tsv"].as_str();
    }
    if value["result"]["cdna_allele_interpretation"]["schema"] == "gentle.cdna_allele_interpretation.v1"
        && let Some(projection) = value.get("cdna_interpretation_projection")
        && matches!(projection["format"].as_str(), Some("tsv" | "summary"))
    {
        return projection["text"].as_str();
    }
    None
}

fn print_shell_output(value: &serde_json::Value) -> Result<(), String> {
    if let Some(text) = shell_text_projection(value) {
        print!("{text}");
        return Ok(());
    }
    print_json(value)
}

fn print_json<T: Serialize>(value: &T) -> Result<(), String> {
    let text = serde_json::to_string_pretty(value)
        .map_err(|e| format!("Could not serialize JSON output: {e}"))?;
    println!("{text}");
    Ok(())
}

#[allow(dead_code)]
fn print_help_output(output: &serde_json::Value) -> Result<(), String> {
    if let Some(help) = output.get("help").and_then(|v| v.as_str()) {
        println!("{help}");
        return Ok(());
    }
    if let Some(help_markdown) = output.get("help_markdown").and_then(|v| v.as_str()) {
        println!("{help_markdown}");
        return Ok(());
    }
    print_json(output)
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum ProgressSink {
    Stdout,
    Stderr,
}

#[derive(Clone, Debug)]
struct GlobalCliArgs {
    state_path: String,
    cmd_idx: usize,
    progress_sink: Option<ProgressSink>,
    allow_screenshots: bool,
    full_report: bool,
}

fn parse_global_args(args: &[String]) -> Result<GlobalCliArgs, String> {
    let mut state_path = DEFAULT_STATE_PATH.to_string();
    let mut progress_sink: Option<ProgressSink> = None;
    let allow_screenshots = false;
    let mut full_report = false;
    let mut idx = 1usize;

    while idx < args.len() {
        match args[idx].as_str() {
            "--state" | "--project" => {
                if idx + 1 >= args.len() {
                    return Err(format!("Missing PATH after {}", args[idx]));
                }
                state_path = args[idx + 1].clone();
                idx += 2;
            }
            "--progress" | "--progress-stderr" => {
                progress_sink = Some(ProgressSink::Stderr);
                idx += 1;
            }
            "--progress-stdout" => {
                progress_sink = Some(ProgressSink::Stdout);
                idx += 1;
            }
            "--full-report" => {
                full_report = true;
                idx += 1;
            }
            "--allow-screenshots" => {
                return Err("--allow-screenshots is disabled by security policy".to_string());
            }
            _ => break,
        }
    }

    Ok(GlobalCliArgs {
        state_path,
        cmd_idx: idx,
        progress_sink,
        allow_screenshots,
        full_report,
    })
}

struct ProgressPrinter {
    sink: ProgressSink,
    last_total_tenths: Option<i64>,
    last_motif_index: Option<usize>,
    last_genome_phase: Option<String>,
    last_genome_percent_tenths: Option<i64>,
    last_genome_bytes_bucket: Option<u64>,
    last_dbsnp_stage: Option<String>,
}

impl ProgressPrinter {
    fn new(sink: ProgressSink) -> Self {
        Self {
            sink,
            last_total_tenths: None,
            last_motif_index: None,
            last_genome_phase: None,
            last_genome_percent_tenths: None,
            last_genome_bytes_bucket: None,
            last_dbsnp_stage: None,
        }
    }

    fn print_line(&self, line: &str) {
        match self.sink {
            ProgressSink::Stdout => println!("{line}"),
            ProgressSink::Stderr => eprintln!("{line}"),
        }
    }

    fn on_tfbs_progress(&mut self, p: TfbsProgress) {
        let total_tenths = (p.total_percent * 10.0).floor() as i64;
        let motif_changed = self.last_motif_index != Some(p.motif_index);
        let progressed = self
            .last_total_tenths
            .map(|prev| total_tenths > prev)
            .unwrap_or(true);
        let done = (p.total_percent - 100.0).abs() < f64::EPSILON;
        if motif_changed || progressed || done {
            self.last_motif_index = Some(p.motif_index);
            self.last_total_tenths = Some(total_tenths);
            self.print_line(&format!(
                "progress tfbs seq={} motif={}/{} id={} motif_pct={:.1} total_pct={:.1} steps={}/{}",
                p.seq_id,
                p.motif_index,
                p.motif_count,
                p.motif_id,
                p.motif_percent,
                p.total_percent,
                p.scanned_steps,
                p.total_steps
            ));
        }
    }

    fn on_genome_prepare_progress(&mut self, p: PrepareGenomeProgress) {
        let phase_changed = self
            .last_genome_phase
            .as_ref()
            .map(|prev| prev != &p.phase)
            .unwrap_or(true);
        let percent_tenths = p.percent.map(|v| (v * 10.0).floor() as i64);
        let percent_progressed = percent_tenths
            .map(|value| {
                self.last_genome_percent_tenths
                    .map(|prev| value > prev)
                    .unwrap_or(true)
            })
            .unwrap_or(false);
        let bytes_bucket = p.bytes_done / (8 * 1024 * 1024);
        let bytes_progressed = self
            .last_genome_bytes_bucket
            .map(|prev| bytes_bucket > prev)
            .unwrap_or(true);
        let done = p.phase == "ready"
            || p.percent
                .map(|v| (v - 100.0).abs() < f64::EPSILON)
                .unwrap_or(false);
        if phase_changed || percent_progressed || bytes_progressed || done {
            self.last_genome_phase = Some(p.phase.clone());
            if let Some(v) = percent_tenths {
                self.last_genome_percent_tenths = Some(v);
            }
            self.last_genome_bytes_bucket = Some(bytes_bucket);
            let total = p
                .bytes_total
                .map(|v| v.to_string())
                .unwrap_or_else(|| "?".to_string());
            let pct = p
                .percent
                .map(|v| format!("{v:.1}"))
                .unwrap_or_else(|| "?".to_string());
            self.print_line(&format!(
                "progress genome id={} phase={} pct={} bytes={}/{} item={}",
                p.genome_id, p.phase, pct, p.bytes_done, total, p.item
            ));
        }
    }

    fn on_genome_track_import_progress(&mut self, p: GenomeTrackImportProgress) {
        if p.done || p.parsed_records.is_multiple_of(1_000) {
            self.print_line(&format!(
                "progress track-import seq={} source={} parsed={} imported={} skipped={} done={} path={}",
                p.seq_id,
                p.source,
                p.parsed_records,
                p.imported_features,
                p.skipped_records,
                p.done,
                p.path
            ));
        }
    }

    fn on_rna_read_interpret_progress(&mut self, p: RnaReadInterpretProgress) {
        let stride = p.update_every_reads.max(1);
        if p.done || p.reads_processed.is_multiple_of(stride) {
            let percent = if p.reads_total == 0 {
                100.0
            } else {
                (p.reads_processed as f64 / p.reads_total as f64) * 100.0
            };
            self.print_line(&format!(
                "progress rna-reads seq={} reads={}/{} ({:.1}%) seed_passed={} aligned={} matched_kmers={} tested_kmers={} done={}",
                p.seq_id,
                p.reads_processed,
                p.reads_total,
                percent,
                p.seed_passed,
                p.aligned,
                p.matched_kmers,
                p.tested_kmers,
                p.done
            ));
        }
    }

    fn on_dbsnp_fetch_progress(&mut self, p: DbSnpFetchProgress) {
        let stage = p.stage.as_str().to_string();
        if self.last_dbsnp_stage.as_deref() != Some(stage.as_str()) {
            self.last_dbsnp_stage = Some(stage.clone());
            self.print_line(&format!(
                "progress dbsnp rs_id={} genome={} stage={} detail={}",
                p.rs_id, p.genome_id, stage, p.detail
            ));
        }
    }

    fn on_primer_design_progress(&mut self, p: PrimerDesignProgress) {
        let mut parts = vec![
            format!("progress primers seq={}", p.seq_id),
            format!("kind={}", p.design_kind),
            format!("stage={}", p.stage),
            format!("backend={}", p.backend_used),
        ];
        if let Some(count) = p.forward_candidate_count {
            parts.push(format!("forward={count}"));
        }
        if let Some(count) = p.reverse_candidate_count {
            parts.push(format!("reverse={count}"));
        }
        if let Some(count) = p.probe_candidate_count {
            parts.push(format!("probe={count}"));
        }
        if let Some(count) = p.pair_candidate_combinations {
            parts.push(format!("pair_combos={count}"));
        }
        if let Some(count) = p.pair_evaluated {
            parts.push(format!("pair_eval={count}"));
        }
        if let Some(count) = p.pair_evaluation_limit {
            parts.push(format!("pair_limit={count}"));
        }
        if let Some(limited) = p.pair_evaluation_limited {
            parts.push(format!("pair_limited={limited}"));
        }
        if let Some(count) = p.accepted_pair_count {
            parts.push(format!("accepted_pairs={count}"));
        }
        if let Some(count) = p.assay_candidate_combinations {
            parts.push(format!("assay_combos={count}"));
        }
        if let Some(count) = p.assays_evaluated {
            parts.push(format!("assays_eval={count}"));
        }
        if let Some(count) = p.accepted_assay_count {
            parts.push(format!("accepted_assays={count}"));
        }
        if let Some(progress) = p.primer3_progress.as_ref() {
            parts.push(format!("primer3_record={}", progress.record));
            parts.push(format!(
                "primer3_work={}/{}",
                progress.completed, progress.bound
            ));
            if let Some(fraction) = progress.fraction() {
                parts.push(format!("primer3_percent={:.1}", fraction * 100.0));
            }
            if let Some(target_id) = progress.search_target_id.as_deref() {
                parts.push(format!("search_target={target_id}"));
            }
            if let Some(record_id) = progress.search_record_id.as_deref() {
                parts.push(format!("search_record={record_id}"));
            }
            if let (Some(ordinal), Some(count)) = (
                progress.bounded_record_ordinal,
                progress.bounded_record_count,
            ) {
                parts.push(format!("bounded_record={ordinal}/{count}"));
            }
            if let Some(bound) = progress.bounded_candidate_pair_upper_bound {
                parts.push(format!("bounded_pair_upper={bound}"));
            }
            if let Some(bound) = progress.bounded_candidate_pair_total_upper_bound {
                parts.push(format!("bounded_pair_total_upper={bound}"));
            }
            if let Some(elapsed_ms) = progress.elapsed_ms {
                parts.push(format!("primer3_elapsed_ms={elapsed_ms}"));
            }
            if let Some(remaining) = progress.work_remaining {
                parts.push(format!("primer3_work_remaining={remaining}"));
            }
            if let Some(projected_total_ms) = progress.projected_total_ms {
                parts.push(format!(
                    "primer3_uncertain_projected_total_ms={projected_total_ms}"
                ));
            }
            if let Some(assessment) = progress.runtime_assessment.as_deref() {
                parts.push(format!("primer3_runtime_assessment={assessment}"));
            }
        }
        parts.push(format!("max_output={}", p.max_output));
        parts.push(format!("done={}", p.done));
        parts.push(format!("detail={}", p.detail));
        self.print_line(&parts.join(" "));
    }

    fn on_read_acquisition_progress(&mut self, p: SharedAssetActivityStatus) {
        let mut parts = vec![
            "progress read-acquisition".to_string(),
            format!("resource={}", p.resource_key),
            format!("status={}", p.lifecycle_status),
        ];
        if let Some(phase) = p.phase {
            parts.push(format!("phase={phase}"));
        }
        if let Some(item) = p.item {
            parts.push(format!("item={item}"));
        }
        parts.push(format!("bytes_done={}", p.bytes_done));
        if let Some(free) = p.monitored_free_bytes {
            parts.push(format!("monitored_free_bytes={free}"));
        }
        if let Some(minimum) = p.minimum_free_bytes {
            parts.push(format!("minimum_free_bytes={minimum}"));
        }
        if let Some(cancel_path) = p.cancel_path {
            parts.push(format!("cancel_path={cancel_path}"));
        }
        self.print_line(&parts.join(" "));
    }

    fn on_progress(&mut self, progress: OperationProgress) {
        match progress {
            OperationProgress::SequenceDesign {
                evaluated_candidates,
                requested_candidate_budget,
            } => {
                self.print_line(&format!("progress sequence-design evaluated_candidates={evaluated_candidates} requested_budget={requested_candidate_budget}"));
            }
            OperationProgress::Workflow { completed, total } => {
                self.print_line(&format!(
                    "progress workflow completed={completed} total={total}"
                ));
            }
            OperationProgress::Tfbs(p) => self.on_tfbs_progress(p),
            OperationProgress::RnaReadPanel(p) => self.print_line(&format!(
                "progress rna-panel file={}/{} file_id={} sample_id={} phase={} processed_reads={} compressed_bytes_read={}/{} (decoder read-ahead; not checksum success)",
                p.file_ordinal, p.files_total, p.file_id, p.sample_id, p.phase,
                p.processed_reads, p.compressed_bytes_read, p.compressed_bytes_total
            )),
            OperationProgress::GenomePrepare(p) => self.on_genome_prepare_progress(p),
            OperationProgress::GenomeTrackImport(p) => self.on_genome_track_import_progress(p),
            OperationProgress::DbSnpFetch(p) => self.on_dbsnp_fetch_progress(p),
            OperationProgress::PrimerDesign(p) => self.on_primer_design_progress(p),
            OperationProgress::ReadAcquisition(p) => self.on_read_acquisition_progress(p),
            OperationProgress::RnaReadInterpret(p) => self.on_rna_read_interpret_progress(p),
            OperationProgress::GenomicRegionHomology(p) => {
                let target = p
                    .target_genome_id
                    .as_deref()
                    .map(|value| format!(" target={value}"))
                    .unwrap_or_default();
                self.print_line(&format!(
                    "progress region-homology phase={} target_ordinal={}/{}{} done={} detail={}",
                    p.phase, p.target_ordinal, p.target_count, target, p.done, p.detail
                ));
            }
        }
    }
}

fn make_shell_progress_callback(sink: Option<ProgressSink>) -> Option<ShellProgressCallback> {
    sink.map(|sink| {
        let printer = Arc::new(Mutex::new(ProgressPrinter::new(sink)));
        let callback_printer = Arc::clone(&printer);
        Arc::new(Mutex::new(Box::new(move |progress: OperationProgress| {
            let mut guard = callback_printer
                .lock()
                .expect("progress printer mutex poisoned");
            guard.on_progress(progress);
            true
        })
            as Box<dyn FnMut(OperationProgress) -> bool + Send>))
    })
}

fn summarize_state(engine: &GentleEngine) -> EngineStateSummary {
    engine.summarize_state()
}

fn compile_gene_filter_regex(filter: &str) -> Result<Option<Regex>, String> {
    let pattern = filter.trim();
    if pattern.is_empty() {
        return Ok(None);
    }
    RegexBuilder::new(pattern)
        .case_insensitive(true)
        .build()
        .map(Some)
        .map_err(|e| format!("Invalid --filter regex '{}': {}", pattern, e))
}

fn genome_gene_matches_regex_filter(gene: &GenomeGeneRecord, regex: &Regex) -> bool {
    gene.gene_name
        .as_ref()
        .map(|name| regex.is_match(name))
        .unwrap_or(false)
        || gene
            .gene_id
            .as_ref()
            .map(|id| regex.is_match(id))
            .unwrap_or(false)
        || regex.is_match(&gene.chromosome)
}

fn collect_biotypes(genes: &[GenomeGeneRecord]) -> Vec<String> {
    let mut biotypes: BTreeSet<String> = BTreeSet::new();
    for gene in genes {
        let Some(biotype) = gene.biotype.as_ref() else {
            continue;
        };
        let trimmed = biotype.trim();
        if !trimmed.is_empty() {
            biotypes.insert(trimmed.to_string());
        }
    }
    biotypes.into_iter().collect()
}

fn genome_gene_matches_filter(
    gene: &GenomeGeneRecord,
    filter_regex: Option<&Regex>,
    allowed_biotypes_lower: &[String],
) -> bool {
    let regex_ok = filter_regex
        .map(|re| genome_gene_matches_regex_filter(gene, re))
        .unwrap_or(true);
    if !regex_ok {
        return false;
    }
    if allowed_biotypes_lower.is_empty() {
        return true;
    }
    gene.biotype
        .as_ref()
        .map(|b| b.trim().to_ascii_lowercase())
        .map(|probe| allowed_biotypes_lower.iter().any(|b| b == &probe))
        .unwrap_or(false)
}

fn main() {
    if let Err(error) = runtime_status::install_sigusr1_stderr_dump_thread() {
        eprintln!("Warning: could not install SIGUSR1 runtime-status diagnostics: {error}");
    }
    if let Err(e) = run_on_worker() {
        eprintln!("{}", cli_error_payload(&e));
        std::process::exit(1);
    }
}

fn run_on_worker() -> Result<(), String> {
    // Cover parsing and direct engine routes, not only shared-shell workers.
    // RUST_MIN_STACK cannot enlarge the Windows process main thread.
    let worker = std::thread::Builder::new()
        .name("gentle-cli".to_string())
        .stack_size(CLI_STACK_SIZE)
        .spawn(run)
        .map_err(|error| format!("Could not start CLI worker: {error}"))?;
    match worker.join() {
        Ok(result) => result,
        Err(payload) => std::panic::resume_unwind(payload),
    }
}

fn cli_error_payload(message: &str) -> String {
    let error = EngineError::new(classify_cli_error(message), "CLI adapter command failed")
        .with_cause(message);
    let notes = gentle::cli_support::candidate_store_failure_note(message)
        .map(str::to_string)
        .into_iter()
        .collect();
    serde_json::to_string(&error.portable_payload(notes)).unwrap_or_else(|_| message.to_string())
}

fn classify_cli_error(message: &str) -> ErrorCode {
    let lower = message.to_ascii_lowercase();
    if lower.contains("not found") || lower.contains("missing file") {
        ErrorCode::NotFound
    } else if lower.contains("could not read")
        || lower.contains("could not write")
        || lower.contains("permission denied")
    {
        ErrorCode::Io
    } else if lower.contains("unsupported") {
        ErrorCode::Unsupported
    } else {
        ErrorCode::InvalidInput
    }
}

fn run() -> Result<(), String> {
    let args: Vec<String> = env::args().collect();
    if args.len() <= 1 {
        usage();
        return Err("Missing command".to_string());
    }
    if args.iter().any(|a| a == "--help" || a == "-h") {
        usage();
        return Ok(());
    }
    if args.iter().any(|a| a == "--version" || a == "-V") {
        println!("{}", about::version_cli_text());
        return Ok(());
    }

    let global = parse_global_args(&args)?;
    let state_path = global.state_path.clone();
    let cmd_idx = global.cmd_idx;
    let shell_progress_callback = make_shell_progress_callback(global.progress_sink);
    let shell_options = ShellExecutionOptions {
        allow_screenshots: global.allow_screenshots,
        allow_agent_commands: true,
        progress_callback: shell_progress_callback,
    };
    if args.len() <= cmd_idx {
        usage();
        return Err("Missing command".to_string());
    }

    let command = &args[cmd_idx];

    if let Some(shell_command) = parse_forwarded_shell_command(&args, cmd_idx)? {
        let export_dir = gentle_cli_tss_output::shell_export_directory(&shell_command);
        let mut engine = GentleEngine::from_state(load_state(&state_path)?);
        engine
            .set_host_project_path(Some(Path::new(&state_path)))
            .map_err(|e| e.to_string())?;
        let run = execute_shell_command_with_options(&mut engine, &shell_command, &shell_options)?;
        if run.state_changed {
            engine
                .state()
                .save_to_path(&state_path)
                .map_err(|e| e.to_string())?;
        }
        return print_shell_output(&gentle_cli_tss_output::shell_output(
            run.output,
            export_dir.as_deref(),
            global.full_report,
        ));
    }

    match command.as_str() {
        "help" => {
            let tokens = args[cmd_idx..].to_vec();
            let shell_command = parse_shell_tokens(&tokens)?;
            if !matches!(shell_command, ShellCommand::Help { .. }) {
                return Err("Expected help command".to_string());
            }
            let mut engine = GentleEngine::from_state(ProjectState::default());
            let run =
                execute_shell_command_with_options(&mut engine, &shell_command, &shell_options)?;
            print_help_output(&run.output)
        }
        "genomes" | "helpers" => gentle_cli_reference::handle_reference_family(
            &args,
            cmd_idx,
            command,
            &state_path,
            &global,
        ),
        "hosts" => gentle_cli_hosts::handle_hosts_family(&args, cmd_idx),
        "resources" => gentle_cli_resources::handle_resources_family(&args, cmd_idx),
        "services" => gentle_cli_services::handle_services_family(&args, cmd_idx),
        "reporters" => gentle_cli_reporters::handle_reporters_family(&args, cmd_idx),
        "rescue-screen" => gentle_cli_rescue_screen::handle_rescue_screen(&args, cmd_idx),
        "allele-hash-screen" => {
            gentle_cli_allele_hash_screen::handle_allele_hash_screen(&args, cmd_idx, &state_path)
        }
        "shell" => {
            if args.len() <= cmd_idx + 1 {
                usage();
                return Err(
                    "shell requires a command string, e.g.: shell 'state-summary'".to_string(),
                );
            }
            let line = args[cmd_idx + 1..].join(" ");
            let command = parse_shell_line(&line)?;
            let export_dir = gentle_cli_tss_output::shell_export_directory(&command);
            let mut engine = GentleEngine::from_state(load_state(&state_path)?);
            engine
                .set_host_project_path(Some(Path::new(&state_path)))
                .map_err(|e| e.to_string())?;
            let run = execute_shell_command_with_options(&mut engine, &command, &shell_options)?;
            if run.state_changed {
                engine
                    .state()
                    .save_to_path(&state_path)
                    .map_err(|e| e.to_string())?;
            }
            print_shell_output(&gentle_cli_tss_output::shell_output(
                run.output,
                export_dir.as_deref(),
                global.full_report,
            ))
        }
        "candidates" => gentle_cli_candidates::handle_candidates_family(
            &args,
            cmd_idx,
            &state_path,
            &shell_options,
        ),
        "capabilities" => {
            print_json(&GentleEngine::capabilities())?;
            Ok(())
        }
        "introspect" => {
            let line = args[cmd_idx..].join(" ");
            let command = parse_shell_line(&line)?;
            let mut engine = GentleEngine::from_state(load_state(&state_path)?);
            engine
                .set_host_project_path(Some(Path::new(&state_path)))
                .map_err(|e| e.to_string())?;
            let run = execute_shell_command_with_options(&mut engine, &command, &shell_options)?;
            print_json(&run.output)
        }
        "doctor" => {
            if args.len() != cmd_idx + 2 || args[cmd_idx + 1] != "--agent" {
                usage();
                return Err("doctor requires --agent".to_string());
            }
            gentle_cli_doctor::run_agent_doctor(&state_path)
        }
        "import-state" | "load-project" => {
            if args.len() <= cmd_idx + 1 {
                usage();
                return Err(format!("Missing path for {command}"));
            }
            let source = &args[cmd_idx + 1];
            let state = ProjectState::load_from_path(source).map_err(|e| e.to_string())?;
            state.save_to_path(&state_path).map_err(|e| e.to_string())?;
            println!("Loaded project from '{source}' into '{state_path}'");
            Ok(())
        }
        "export-state" | "save-project" => {
            if args.len() <= cmd_idx + 1 {
                usage();
                return Err(format!("Missing path for {command}"));
            }
            let target = &args[cmd_idx + 1];
            let state = load_state(&state_path)?;
            state.save_to_path(target).map_err(|e| e.to_string())?;
            println!("Saved project from '{state_path}' to '{target}'");
            Ok(())
        }
        "state-summary" => {
            let state = load_state(&state_path)?;
            let engine = GentleEngine::from_state(state);
            print_json(&summarize_state(&engine))
        }
        cmd if gentle_cli_rendering::is_rendering_command(cmd) => {
            gentle_cli_rendering::handle_rendering_family(cmd, &args, cmd_idx, &state_path)
        }
        "protocol-cartoon" => {
            gentle_cli_protocol_cartoon::handle_protocol_cartoon_family(&args, cmd_idx, &state_path)
        }
        cmd if gentle_cli_pools::is_pool_command(cmd) => {
            gentle_cli_pools::handle_pool_family(cmd, &args, cmd_idx, &state_path)
        }
        "op" => {
            if args.len() <= cmd_idx + 1 {
                usage();
                return Err("Missing operation JSON".to_string());
            }
            let json = load_json_arg(&args[cmd_idx + 1])?;
            let op: Operation =
                serde_json::from_str(&json).map_err(|e| format!("Invalid operation JSON: {e}"))?;
            let export_dir = gentle_cli_tss_output::export_directory(&op);

            let result = execute_direct_operation(op, &state_path, global.progress_sink)?;
            print_json(&gentle_cli_tss_output::operation_output(
                result,
                export_dir.as_deref(),
                global.full_report,
            )?)
        }
        "workflow" => {
            if args.len() <= cmd_idx + 1 {
                usage();
                return Err("Missing workflow JSON".to_string());
            }
            let json = load_json_arg(&args[cmd_idx + 1])?;
            let workflow = parse_workflow_json_payload(&json)?;
            let export_dirs: Vec<_> = workflow
                .ops
                .iter()
                .map(gentle_cli_tss_output::export_directory)
                .collect();

            let lifecycle = LifecycleRequest::Workflow(&workflow);
            let preserves_state_file = lifecycle.preserves_project_content();
            let mut engine = GentleEngine::from_state_for(load_state(&state_path)?, lifecycle);
            engine
                .set_host_project_path(Some(Path::new(&state_path)))
                .map_err(|e| e.to_string())?;
            let results = if let Some(sink) = global.progress_sink {
                let mut printer = ProgressPrinter::new(sink);
                engine
                    .apply_workflow_with_progress(workflow, |p| {
                        printer.on_progress(p);
                        true
                    })
                    .map_err(|e| e.to_string())?
            } else {
                engine.apply_workflow(workflow).map_err(|e| e.to_string())?
            };
            if !preserves_state_file {
                engine
                    .state()
                    .save_to_path(&state_path)
                    .map_err(|e| e.to_string())?;
            }
            let output = results
                .into_iter()
                .zip(export_dirs)
                .map(|(result, directory)| {
                    gentle_cli_tss_output::operation_output(
                        result,
                        directory.as_deref(),
                        global.full_report,
                    )
                })
                .collect::<Result<Vec<_>, _>>()?;
            print_json(&output)
        }
        _ => {
            usage();
            Err(format!("Unknown command '{command}'"))
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use gentle::dna_sequence::DNAsequence;
    use gentle::test_support::{
        demo_jaspar_pfm_text, demo_rebase_withrefm_text, write_demo_jaspar_pfm,
        write_demo_pool_json, write_demo_rebase_withrefm, write_demo_workflow_json,
        write_demo_workflow_with_shebang,
    };
    use std::fs;
    use std::sync::{Mutex, OnceLock};
    use tempfile::tempdir;

    static TEST_ENV_LOCK: Mutex<()> = Mutex::new(());

    #[test]
    fn candidate_store_unresolved_cli_error_discloses_transient_results_and_external_effects() {
        let payload: serde_json::Value = serde_json::from_str(&cli_error_payload(
            "InvalidInput: candidate_store_unavailable: synthetic",
        ))
        .unwrap();
        let causes = payload["cause_chain"].as_array().unwrap();
        assert!(causes.iter().any(|cause| {
            cause.as_str().is_some_and(|text| {
                text.contains("discarded when the invocation ends")
                    && text.contains("not rolled back")
            })
        }));
        let ordinary: serde_json::Value =
            serde_json::from_str(&cli_error_payload("synthetic ordinary refusal")).unwrap();
        assert_eq!(
            ordinary["cause_chain"],
            serde_json::json!(["synthetic ordinary refusal"])
        );
    }

    #[test]
    fn genome_edit_intent_cli_preserves_missing_existing_and_refused_state_files() {
        // Literal synthetic DNA and pinned semantic hash; no real locus or editor.
        let temp = tempdir().unwrap();
        let request_path = temp.path().join("SNV's request.json");
        let operation = json!({"EvaluateGenomeEditIntent":{"request":{
            "schema":"gentle.genome_edit_intent_request.v1",
            "target":{"kind":"inline_sequence","sequence":"ACGTAC"},
            "reference":{"kind":"synthetic","namespace":"synthetic:cli-test","reference_id":"six-bases"},
            "anchor":{"start_1based":1001,"end_1based":1006,"strand":"plus"},
            "expected_sequence_sha256":"sha256:e76797dcfb9f3a4639fdf013e8a72d0bd943a105bfc397387335c6540c496559",
            "design_haplotype":"reference",
            "intent":{"start_0based":1001,"end_0based_exclusive":1002,"deleted":"C","inserted":"T"}
        }}});
        let json = serde_json::to_string_pretty(&operation).unwrap();
        for (ending_index, ending) in ["\n", "\r\n"].into_iter().enumerate() {
            fs::write(&request_path, json.replace('\n', ending)).unwrap();
            let payload = load_json_arg(&format!("@{}", request_path.display())).unwrap();
            for (mode_index, progress) in [None, Some(ProgressSink::Stderr)].into_iter().enumerate()
            {
                let state = temp
                    .path()
                    .join(format!("SNV's state-{ending_index}-{mode_index}.json"));
                let state_path = state.to_str().unwrap();
                let result = execute_direct_operation(
                    serde_json::from_str(&payload).unwrap(),
                    state_path,
                    progress,
                )
                .unwrap();
                let output = serde_json::to_value(
                    gentle_cli_tss_output::operation_output(result, None, false).unwrap(),
                )
                .unwrap();
                assert_eq!(
                    output["genome_edit_intent"]["desired_genomic_forward_sequence"],
                    "ATGTAC"
                );
                assert!(!state.exists(), "inspection must not create a project");

                // Compact JSON plus trailing CRLF whitespace makes any rewrite
                // detectable independently of object ordering or timestamps.
                let mut original = serde_json::to_vec(&ProjectState::default()).unwrap();
                original.extend_from_slice(b"\r\n \r\n");
                fs::write(&state, &original).unwrap();
                execute_direct_operation(
                    serde_json::from_str(&payload).unwrap(),
                    state_path,
                    progress,
                )
                .unwrap();
                assert_eq!(fs::read(&state).unwrap(), original);
                let mut refused = operation.clone();
                refused["EvaluateGenomeEditIntent"]["request"]["expected_sequence_sha256"] =
                    json!(format!("sha256:{}", "0".repeat(64)));
                assert!(
                    execute_direct_operation(
                        serde_json::from_value(refused).unwrap(),
                        state_path,
                        progress,
                    )
                    .is_err()
                );
                assert_eq!(fs::read(&state).unwrap(), original);
            }
        }
        let legacy = temp.path().join("legacy control.json");
        execute_direct_operation(
            Operation::CreateSequenceFromText {
                sequence_text: "AAAA".into(),
                output_id: Some("legacy_control".into()),
                name: None,
                circular: false,
            },
            legacy.to_str().unwrap(),
            None,
        )
        .unwrap();
        assert!(
            load_state(legacy.to_str().unwrap())
                .unwrap()
                .sequences
                .contains_key("legacy_control")
        );
    }

    fn jaspar_test_lock() -> &'static Mutex<()> {
        static LOCK: OnceLock<Mutex<()>> = OnceLock::new();
        LOCK.get_or_init(|| Mutex::new(()))
    }

    struct JasparReloadResetGuard;

    impl Drop for JasparReloadResetGuard {
        fn drop(&mut self) {
            gentle::tf_motifs::reload();
        }
    }

    fn lock_jaspar_tests() -> std::sync::MutexGuard<'static, ()> {
        jaspar_test_lock()
            .lock()
            .unwrap_or_else(|poisoned| poisoned.into_inner())
    }

    struct EnvVarGuard {
        key: String,
        previous: Option<String>,
    }

    impl EnvVarGuard {
        fn set(key: &str, value: &str) -> Self {
            let previous = std::env::var(key).ok();
            // SAFETY: Test-only mutation is serialized by TEST_ENV_LOCK.
            unsafe { std::env::set_var(key, value) };
            Self {
                key: key.to_string(),
                previous,
            }
        }
    }

    impl Drop for EnvVarGuard {
        fn drop(&mut self) {
            if let Some(value) = &self.previous {
                // SAFETY: Test-only mutation is serialized by TEST_ENV_LOCK.
                unsafe { std::env::set_var(&self.key, value) };
            } else {
                // SAFETY: Test-only mutation is serialized by TEST_ENV_LOCK.
                unsafe { std::env::remove_var(&self.key) };
            }
        }
    }

    #[inline(never)]
    fn execute_forwarded_like_cli(
        state: ProjectState,
        args: Vec<String>,
    ) -> (bool, serde_json::Value, ProjectState) {
        let parsed = parse_forwarded_shell_command(&args, 1)
            .expect("parse forwarded command")
            .expect("expected forwarded shell command");
        let mut engine = GentleEngine::from_state(state);
        let run = execute_shell_command_with_options(
            &mut engine,
            &parsed,
            &ShellExecutionOptions {
                allow_screenshots: false,
                allow_agent_commands: true,
                progress_callback: None,
            },
        )
        .expect("execute forwarded command");
        (run.state_changed, run.output, engine.state().clone())
    }

    #[inline(never)]
    fn execute_shared_shell_tokens(
        state: ProjectState,
        tokens: Vec<String>,
    ) -> (bool, serde_json::Value, ProjectState) {
        let parsed = parse_shell_tokens(&tokens).expect("parse shared shell tokens");
        let mut engine = GentleEngine::from_state(state);
        let run = execute_shell_command_with_options(
            &mut engine,
            &parsed,
            &ShellExecutionOptions {
                allow_screenshots: false,
                allow_agent_commands: true,
                progress_callback: None,
            },
        )
        .expect("execute shared shell command");
        (run.state_changed, run.output, engine.state().clone())
    }

    #[test]
    fn sequence_design_cli_and_shared_shell_preview_apply_parity() {
        assert_sequence_design_cli_parity(false, false, false);
    }

    #[test]
    fn sequence_design_conflict_cli_and_shared_shell_preview_apply_parity() {
        assert_sequence_design_cli_parity(true, false, false);
    }

    #[test]
    fn sequence_design_gc_cli_and_shared_shell_preview_apply_parity() {
        for conflict in [false, true] {
            assert_sequence_design_cli_parity(conflict, true, false);
        }
    }

    #[test]
    fn sequence_design_window_gc_cli_and_shared_shell_preview_apply_parity() {
        for conflict in [false, true] {
            for global in [false, true] {
                assert_sequence_design_cli_parity(conflict, global, true);
            }
        }
    }

    fn assert_sequence_design_cli_parity(conflict_directed: bool, gc: bool, window: bool) {
        // Literal synthetic MEF insert, not a natural assay template.
        let mut request = serde_json::json!({
            "schema":"gentle.dna_sequence_design_request.v1",
            "target":{"kind":"inline_sequence", "sequence":"ATGGAATTCTAA"},
            "purpose":"synthetic_coding_insert",
            "cds":{"start_0based":0, "end_0based_exclusive":12},
            "protein_sequence":"MEF", "genetic_code":1,
            "avoid_motifs":[{"pattern":"GAATTC", "strand":"both"}],
            "max_evaluations":4096, "output_seq_id":"synthetic_without_ecori"
        });
        if conflict_directed {
            request["search_strategy"] = "conflict_directed".into();
        }
        if gc {
            request["gc_content"] =
                serde_json::json!({"min_basis_points": 2500, "max_basis_points": 2500});
        }
        if window {
            request["gc_window"] = serde_json::json!({"window_bp": 6, "min_basis_points": 0, "max_basis_points": 5000});
        }
        let tokens = vec!["sequence-design".into(), "plan".into(), request.to_string()];
        let mut args = vec!["gentle_cli".into()];
        args.extend(tokens.clone());
        let state = ProjectState::default();
        let (changed, cli_output, planned_state) = execute_forwarded_like_cli(state.clone(), args);
        let (shell_changed, shell_output, _) = execute_shared_shell_tokens(state.clone(), tokens);
        assert!(!changed && !shell_changed);
        assert_eq!(cli_output, shell_output);
        assert_eq!(
            serde_json::to_value(&planned_state).unwrap(),
            serde_json::to_value(&state).unwrap()
        );
        let preview = &cli_output["result"]["dna_sequence_design"];
        assert_eq!(
            preview["output_sequence"],
            if gc { "ATGGAGTTTTAA" } else { "ATGGAATTTTAA" }
        );
        assert_eq!(
            preview["algorithm"],
            match (conflict_directed, gc, window) {
                (true, _, true) => "synonymous_conflict_search_window_gc_v1",
                (false, _, true) => "synonymous_full_enumeration_window_gc_v1",
                (true, true, false) => "synonymous_conflict_search_gc_v1",
                (false, true, false) => "synonymous_full_enumeration_gc_v1",
                (true, false, false) => "synonymous_conflict_search_v1",
                (false, false, false) => "synonymous_full_enumeration_v1",
            }
        );
        if gc {
            assert_eq!(preview["gc_content"]["output"]["gc_bases"], 3);
        }
        if window {
            assert_eq!(preview["gc_window"]["window_count"], 7);
            assert!(
                preview["gc_window"]["output"]
                    .as_array()
                    .unwrap()
                    .iter()
                    .all(|r| r["satisfies_bounds"] == true)
            );
        }
        let tokens = vec![
            "sequence-design".into(),
            "apply".into(),
            preview.to_string(),
            "--approve".into(),
            preview["approval_digest"].as_str().unwrap().into(),
        ];
        let mut args = vec!["gentle_cli".into()];
        args.extend(tokens.clone());
        let (changed, cli_output, cli_state) = execute_forwarded_like_cli(state.clone(), args);
        let (shell_changed, shell_output, shell_state) = execute_shared_shell_tokens(state, tokens);
        assert!(changed && shell_changed);
        assert_eq!(cli_output, shell_output);
        assert_eq!(
            cli_state.sequences["synthetic_without_ecori"].get_forward_string(),
            shell_state.sequences["synthetic_without_ecori"].get_forward_string()
        );
    }

    #[test]
    fn test_parse_rebase_site_with_slash_notation() {
        let (seq, cut, overlap) = parse_rebase_site("GAATTC (1/5)").unwrap();
        assert_eq!(seq, "GAATTC");
        assert_eq!(cut, 1);
        assert_eq!(overlap, 4);
    }

    #[test]
    fn test_parse_rebase_withrefm_minimal() {
        let text = demo_rebase_withrefm_text();
        let items = parse_rebase_withrefm(text, true);
        assert_eq!(items.len(), 1);
        assert_eq!(items[0].name, "EcoRI");
        assert_eq!(items[0].sequence, "GAATTC");
        assert_eq!(items[0].overlap, 4);
    }

    #[test]
    fn test_parse_jaspar_motifs_consensus() {
        let text = demo_jaspar_pfm_text();
        let motifs = parse_jaspar_motifs(text).unwrap();
        assert_eq!(motifs.len(), 1);
        assert_eq!(motifs[0].id, "MA0001.1");
        assert_eq!(motifs[0].consensus_iupac, "ACGT");
    }

    #[test]
    fn test_load_json_arg_reads_existing_file_without_at_prefix() {
        let dir = tempdir().expect("temp dir");
        let path = write_demo_workflow_json(dir.path(), "workflow.json", "from_file");
        let loaded = load_json_arg(path.to_str().expect("utf-8 path")).expect("load json");
        assert_eq!(loaded, r#"{"run_id":"from_file","ops":[]}"#);
    }

    #[test]
    fn test_load_json_arg_strips_shebang_from_file() {
        let dir = tempdir().expect("temp dir");
        let path = write_demo_workflow_with_shebang(dir.path(), "workflow.gsh", "with_shebang");
        let loaded = load_json_arg(path.to_str().expect("utf-8 path")).expect("load json");
        assert_eq!(loaded.trim(), r#"{"run_id":"with_shebang","ops":[]}"#);
    }

    #[test]
    fn test_load_json_arg_keeps_inline_json_payload() {
        let payload = r#"{"run_id":"inline","ops":[]}"#;
        let loaded = load_json_arg(payload).expect("load inline json");
        assert_eq!(loaded, payload);
    }

    #[test]
    fn test_parse_global_args_progress_stdout_and_state() {
        let args = vec![
            "gentle_cli".to_string(),
            "--state".to_string(),
            "x.json".to_string(),
            "--progress-stdout".to_string(),
            "op".to_string(),
            "{}".to_string(),
        ];
        let parsed = parse_global_args(&args).unwrap();
        assert_eq!(parsed.state_path, "x.json");
        assert_eq!(parsed.progress_sink, Some(ProgressSink::Stdout));
        assert!(!parsed.allow_screenshots);
        assert!(!parsed.full_report);
        assert_eq!(parsed.cmd_idx, 4);
    }

    #[test]
    fn test_parse_global_args_full_report_precedes_command() {
        let args = [
            "gentle_cli",
            "--full-report",
            "--state",
            "x.json",
            "features",
            "tss-tfbs-profiles",
        ]
        .map(str::to_string);
        let parsed = parse_global_args(&args).unwrap();
        assert!(parsed.full_report);
        assert_eq!(parsed.cmd_idx, 4);
        assert_eq!(parsed.state_path, "x.json");
        assert!(usage_text().contains("--full-report"));
    }

    #[test]
    fn test_parse_global_args_progress_stderr_default_flag() {
        let args = vec![
            "gentle_cli".to_string(),
            "--progress".to_string(),
            "capabilities".to_string(),
        ];
        let parsed = parse_global_args(&args).unwrap();
        assert_eq!(parsed.state_path, DEFAULT_STATE_PATH);
        assert_eq!(parsed.progress_sink, Some(ProgressSink::Stderr));
        assert!(!parsed.allow_screenshots);
        assert_eq!(parsed.cmd_idx, 2);
    }

    #[test]
    fn test_parse_global_args_project_alias() {
        let args = vec![
            "gentle_cli".to_string(),
            "--project".to_string(),
            "project.gentle.json".to_string(),
            "state-summary".to_string(),
        ];
        let parsed = parse_global_args(&args).unwrap();
        assert_eq!(parsed.state_path, "project.gentle.json");
        assert!(!parsed.allow_screenshots);
        assert_eq!(parsed.cmd_idx, 3);
    }

    #[test]
    fn test_read_text_input_reads_local_file() {
        let td = tempdir().expect("tempdir");
        let path = td.path().join("input.txt");
        fs::write(&path, "hello from file").expect("write input");
        let text = read_text_input(&path.to_string_lossy()).expect("read text input");
        assert_eq!(text, "hello from file");
    }

    #[test]
    fn test_read_text_input_reports_missing_local_file() {
        let td = tempdir().expect("tempdir");
        let path = td.path().join("missing.txt");
        let err = read_text_input(&path.to_string_lossy()).expect_err("missing file should fail");
        assert!(err.starts_with("Could not read file '"));
        assert!(err.contains("missing.txt"));
    }

    #[test]
    fn test_is_text_input_url_classifies_http_and_https_only() {
        assert!(is_text_input_url("http://example.invalid/data.txt"));
        assert!(is_text_input_url("https://example.invalid/data.txt"));
        assert!(!is_text_input_url("ftp://example.invalid/data.txt"));
        assert!(!is_text_input_url("/tmp/http://literal.txt"));
    }

    #[test]
    fn test_load_state_returns_default_for_empty_or_whitespace_file() {
        let td = tempdir().expect("tempdir");
        let empty_path = td.path().join("empty_state.json");
        fs::write(&empty_path, "").expect("write empty state");
        let empty_state = load_state(empty_path.to_string_lossy().as_ref())
            .expect("empty file should initialize default state");
        assert!(empty_state.sequences.is_empty());
        assert!(empty_state.metadata.is_empty());
        assert!(empty_state.container_state.containers.is_empty());
        assert!(empty_state.container_state.arrangements.is_empty());

        let whitespace_path = td.path().join("whitespace_state.json");
        fs::write(&whitespace_path, " \n\t\r ").expect("write whitespace state");
        let whitespace_state = load_state(whitespace_path.to_string_lossy().as_ref())
            .expect("whitespace file should initialize default state");
        assert!(whitespace_state.sequences.is_empty());
        assert!(whitespace_state.metadata.is_empty());
        assert!(whitespace_state.container_state.containers.is_empty());
        assert!(whitespace_state.container_state.arrangements.is_empty());
    }

    #[test]
    fn restriction_display_sets_cli_forwards_names_and_preserves_analysis_defaults() {
        let state = ProjectState::default();
        let defaults = state.display.preferred_restriction_enzymes.clone();
        let (changed, _, state) = execute_forwarded_like_cli(
            state,
            [
                "gentle_cli",
                "enzyme-sets",
                "create",
                "Lab set",
                "--enzymes",
                "EcoRI, BamHI",
            ]
            .into_iter()
            .map(String::from)
            .collect(),
        );
        assert!(changed);
        let (changed, result, state) = execute_forwarded_like_cli(
            state,
            ["gentle_cli", "enzyme-sets", "select", "Lab set"]
                .into_iter()
                .map(String::from)
                .collect(),
        );
        assert!(changed);
        assert_eq!(
            result["result"]["restriction_display_sets"]["selection"]["name"],
            "Lab set"
        );
        assert_eq!(state.display.map_restriction_enzymes(), ["EcoRI", "BamHI"]);
        assert_eq!(state.display.preferred_restriction_enzymes, defaults);
    }

    #[test]
    fn sequence_file_export_cli_forwards_preview_and_export_without_import() {
        let dir = tempdir().unwrap();
        let source = dir.path().join("two records.fa");
        let destination = dir.path().join("second record.embl");
        fs::write(&source, b">same\nACGT\n>same\nTTCGACCG\n").unwrap();
        let input = source.to_str().unwrap();
        let (changed, list, state) = execute_forwarded_like_cli(
            ProjectState::default(),
            ["gentle_cli", "sequence-file", "preview", input]
                .into_iter()
                .map(String::from)
                .collect(),
        );
        assert!(!changed);
        let preview = &list["result"]["sequence_file_records_preview"];
        assert_eq!(preview["records"][1]["length_bp"], 8);
        let (changed, result, state) = execute_forwarded_like_cli(
            state,
            [
                "gentle_cli",
                "sequence-file",
                "export",
                input,
                "--record",
                "2",
                "--expected-sha256",
                preview["source_sha256"].as_str().unwrap(),
                "--output",
                destination.to_str().unwrap(),
            ]
            .into_iter()
            .map(String::from)
            .collect(),
        );
        assert!(!changed);
        assert!(state.sequences.is_empty() && state.metadata.is_empty());
        let receipt = &result["result"]["sequence_file_record_export"];
        assert_eq!(receipt["record"], preview["records"][1]);
        assert_eq!(receipt["source_sha256"], preview["source_sha256"]);
        assert_eq!(receipt["output_format"], "embl");
        let text = fs::read_to_string(destination)
            .unwrap()
            .to_ascii_uppercase();
        assert!(text.contains("TTCGACCG"));
    }

    #[test]
    fn flex_preview_cli_and_direct_operation_agree_without_project() {
        let dir = tempdir().unwrap();
        let path = dir.path().join("no project.json");
        let (changed, output, state) = execute_forwarded_like_cli(
            ProjectState::default(),
            [
                "gentle_cli",
                "flex",
                "preview",
                "--sequence-text",
                "cc aa TT",
                "--start",
                "2",
                "--model",
                "at_skew",
                "--bin-bp",
                "2",
            ]
            .into_iter()
            .map(String::from)
            .collect(),
        );
        assert!(!changed);
        assert!(state.sequences.is_empty() && state.metadata.is_empty());
        let op = serde_json::from_value(json!({"PreviewFlexibilityTrack":{
            "target":{"kind":"inline_sequence","sequence_text":"CCAATT","span_start_0based":2},
            "options":{"model":"at_skew","bin_bp":2}
        }}))
        .unwrap();
        let direct = execute_direct_operation(op, path.to_str().unwrap(), None).unwrap();
        let report = direct.flex_preview.unwrap();
        assert_eq!(report.track.span_start_0based, 2);
        assert_eq!(report.track.bins[1].score, -1.0);
        assert_eq!(
            output["result"]["flex_preview"],
            serde_json::to_value(report).unwrap()
        );
        assert!(!path.exists());
    }

    #[test]
    fn dotplot_preview_cli_forwarding_and_direct_operation_need_no_project() {
        let dir = tempdir().unwrap();
        let path = dir.path().join("no project.json");
        let (changed, output, _) = execute_forwarded_like_cli(
            ProjectState::default(),
            vec![
                "gentle_cli".into(),
                "dotplot".into(),
                "preview".into(),
                "--sequence-text".into(),
                "acgt ACGT".into(),
                "--start".into(),
                "1".into(),
                "--word-size".into(),
                "4".into(),
            ],
        );
        assert!(!changed);
        let op = serde_json::from_value(json!({"PreviewDotplot":{"request":{
            "query":{"kind":"inline_sequence","sequence_text":"ACGTACGT","span_start_0based":1},
            "word_size":4,"step_bp":2
        }}}))
        .unwrap();
        let direct = execute_direct_operation(op, path.to_str().unwrap(), None).unwrap();
        let report = direct.dotplot_preview.unwrap();
        assert_eq!(report.view.mode.as_str(), "self_forward");
        assert_eq!(report.view.span_start_0based, 1);
        assert_eq!(
            output["result"]["dotplot_preview"],
            serde_json::to_value(report).unwrap()
        );
        assert!(!path.exists());
    }

    #[test]
    fn promoter_reference_cli_forwarded_and_direct_preserve_project() {
        let dir = tempdir().unwrap();
        let bed = dir.path().join("reference with spaces.bed");
        let path = dir.path().join("promoter request.json");
        // A single synthetic local entry, no catalog or remote resources.
        fs::write(&bed, "chr1 51 111 TEST_1 900 + 100 111\n").unwrap();
        let request = json!({
            "source": {"module":"H_sapiens","release":"006","taxon_id":9606,
                "assembly":"hg38","bed":{"path":bed}},
            "query":{"promoter_id":"TEST_1"}
        });
        fs::write(&path, request.to_string()).unwrap();
        let (changed, output, _) = execute_forwarded_like_cli(
            ProjectState::default(),
            vec![
                "gentle_cli".into(),
                "promoters".into(),
                "reference-inspect".into(),
                format!("@{}", path.display()),
            ],
        );
        assert!(!changed);
        let state = dir.path().join("not created.json");
        let op = serde_json::from_value(json!({"InspectPromoterReferences":{"request":request}}))
            .unwrap();
        let direct = execute_direct_operation(op, state.to_str().unwrap(), None).unwrap();
        let report = direct.promoter_references.unwrap();
        assert_eq!(report.hits[0].tss_1based, 101);
        assert_eq!(
            output["result"]["promoter_references"],
            serde_json::to_value(report).unwrap()
        );
        assert!(!state.exists());
    }

    #[test]
    fn test_parse_forwarded_shell_command_routes_nanostructure_inspection() {
        let args = vec!["gentle_cli".to_string(), "nanostructures".to_string(), "inspect".to_string(), "design.sc".to_string(), "--format".to_string(), "scadnano".to_string()];
        let command = parse_forwarded_shell_command(&args, 1).unwrap().unwrap();
        let ShellCommand::Op { payload } = command else { panic!("expected shared op") };
        let operation: Operation = serde_json::from_str(&payload).unwrap();
        assert!(matches!(operation, Operation::InspectNanostructureDesign { .. }));
    }

    #[test]
    fn test_shell_forwarded_command_allowlist_contains_shared_shell_commands() {
        for command in SHELL_FORWARDED_COMMANDS {
            assert!(
                is_shell_forwarded_command(command),
                "expected '{command}' to be shell-forwarded"
            );
        }
        for command in ["capabilities", "op", "workflow", "state-summary"] {
            assert!(
                !is_shell_forwarded_command(command),
                "expected '{command}' to be handled by direct CLI branch"
            );
        }
    }

    #[test]
    fn test_shell_forwarded_commands_are_documented_in_glossary() {
        let glossary: serde_json::Value =
            serde_json::from_str(include_str!("../../docs/glossary.json"))
                .expect("parse docs/glossary.json");
        let commands = glossary
            .get("commands")
            .and_then(|value| value.as_array())
            .expect("glossary commands array");
        assert!(
            glossary.get("command_count").is_none(),
            "docs/glossary.json should not carry a hand-maintained command_count; derive it from commands.len() when needed"
        );
        let paths: Vec<&str> = commands
            .iter()
            .filter_map(|entry| entry.get("path").and_then(|value| value.as_str()))
            .collect();
        for command in SHELL_FORWARDED_COMMANDS {
            let expected_prefix = format!("{command} ");
            assert!(
                paths
                    .iter()
                    .any(|path| *path == *command || path.starts_with(&expected_prefix)),
                "shell-forwarded command '{command}' is missing from docs/glossary.json"
            );
        }
    }

    #[test]
    fn test_usage_text_includes_cli_glossary_paths() {
        let glossary: serde_json::Value =
            serde_json::from_str(include_str!("../../docs/glossary.json"))
                .expect("parse docs/glossary.json");
        let commands = glossary
            .get("commands")
            .and_then(|value| value.as_array())
            .expect("glossary commands array");
        let help = usage_text();
        let mut missing = Vec::new();
        for command in commands {
            let interfaces = command
                .get("interfaces")
                .and_then(|value| value.as_array())
                .expect("glossary command interfaces");
            let is_cli = interfaces.iter().any(|interface| {
                matches!(interface.as_str(), Some("cli-direct") | Some("cli-shell"))
            });
            if !is_cli {
                continue;
            }
            let path = command
                .get("path")
                .and_then(|value| value.as_str())
                .expect("glossary command path");
            if !help.contains(path) {
                missing.push(path.to_string());
            }
        }
        assert!(
            missing.is_empty(),
            "gentle_cli --help must mention every CLI glossary command path:\n{}",
            missing.join("\n")
        );
    }

    #[test]
    fn test_usage_text_keeps_release_sensitive_options_current() {
        let help = usage_text();
        for token in [
            "--seed-stride-bp",
            "--record-indices i,j,k",
            "--svg OUTPUT.svg",
            "--materialize-products",
            "--product-output-prefix PREFIX",
            "--product-gel-svg OUTPUT.svg",
            "--product-gel-ladder NAME",
        ] {
            assert!(help.contains(token), "missing current help token {token}");
        }
        for stale in ["--short-max-bp", "--long-window-bp", "--long-window-count"] {
            assert!(
                !help.contains(stale),
                "gentle_cli --help still mentions stale RNA-read option {stale}"
            );
        }
    }

    #[test]
    fn test_forwarded_commands_use_shared_shell_parser_shapes() {
        let resources = parse_shell_tokens(&[
            "resources".to_string(),
            "sync-jaspar".to_string(),
            "motifs.pfm".to_string(),
            "out.json".to_string(),
        ])
        .expect("parse resources sync-jaspar");
        assert!(matches!(
            resources,
            ShellCommand::ResourcesSyncJaspar { .. }
        ));

        let batch = parse_shell_tokens(&[
            "batch".to_string(),
            "plan".to_string(),
            "samples.tsv".to_string(),
            "--template".to_string(),
            "template.workflow.json".to_string(),
            "--out-dir".to_string(),
            "runs/demo".to_string(),
        ])
        .expect("parse batch plan");
        assert!(matches!(batch, ShellCommand::BatchPlan { .. }));

        let summarize = parse_shell_tokens(&[
            "resources".to_string(),
            "summarize-jaspar".to_string(),
            "--motif".to_string(),
            "SP1".to_string(),
            "--random-length".to_string(),
            "512".to_string(),
            "--seed".to_string(),
            "99".to_string(),
            "--output".to_string(),
            "jaspar.json".to_string(),
        ])
        .expect("parse resources summarize-jaspar");
        assert!(matches!(
            summarize,
            ShellCommand::ResourcesSummarizeJaspar { .. }
        ));

        let benchmark = parse_shell_tokens(&[
            "resources".to_string(),
            "benchmark-jaspar".to_string(),
            "--random-length".to_string(),
            "4096".to_string(),
            "--seed".to_string(),
            "11".to_string(),
            "--output".to_string(),
            "jaspar.benchmark.json".to_string(),
        ])
        .expect("parse resources benchmark-jaspar");
        assert!(matches!(
            benchmark,
            ShellCommand::ResourcesBenchmarkJaspar { .. }
        ));

        let list = parse_shell_tokens(&[
            "resources".to_string(),
            "list-jaspar".to_string(),
            "--filter".to_string(),
            "TP".to_string(),
            "--limit".to_string(),
            "25".to_string(),
            "--fetch-remote".to_string(),
            "--output".to_string(),
            "jaspar.catalog.json".to_string(),
        ])
        .expect("parse resources list-jaspar");
        assert!(matches!(list, ShellCommand::ResourcesListJaspar { .. }));

        let inspect = parse_shell_tokens(&[
            "resources".to_string(),
            "inspect-jaspar".to_string(),
            "SP1".to_string(),
            "--random-length".to_string(),
            "2048".to_string(),
            "--seed".to_string(),
            "5".to_string(),
            "--fetch-remote".to_string(),
            "--output".to_string(),
            "jaspar.expert.json".to_string(),
        ])
        .expect("parse resources inspect-jaspar");
        assert!(matches!(
            inspect,
            ShellCommand::ResourcesInspectJaspar { .. }
        ));

        let import_pool = parse_shell_tokens(&[
            "import-pool".to_string(),
            "demo.pool.gentle.json".to_string(),
            "pref".to_string(),
        ])
        .expect("parse import-pool");
        assert!(matches!(import_pool, ShellCommand::ImportPool { .. }));

        let extend = parse_shell_tokens(&[
            "genomes".to_string(),
            "extend-anchor".to_string(),
            "anch".to_string(),
            "5p".to_string(),
            "25".to_string(),
        ])
        .expect("parse genomes extend-anchor");
        assert!(matches!(extend, ShellCommand::ReferenceExtendAnchor { .. }));

        let verify = parse_shell_tokens(&[
            "genomes".to_string(),
            "verify-anchor".to_string(),
            "anch".to_string(),
        ])
        .expect("parse genomes verify-anchor");
        assert!(matches!(verify, ShellCommand::ReferenceVerifyAnchor { .. }));

        let agents = parse_shell_tokens(&[
            "agents".to_string(),
            "ask".to_string(),
            "builtin_echo".to_string(),
            "--prompt".to_string(),
            "hello".to_string(),
            "--allow-auto-exec".to_string(),
        ])
        .expect("parse agents ask");
        assert!(matches!(agents, ShellCommand::AgentsAsk { .. }));

        let macros_template_run = parse_shell_tokens(&[
            "macros".to_string(),
            "template-run".to_string(),
            "clone".to_string(),
            "--bind".to_string(),
            "seq_id=seqA".to_string(),
        ])
        .expect("parse macros template-run");
        assert!(matches!(
            macros_template_run,
            ShellCommand::MacrosTemplateRun { .. }
        ));

        let macros_template_import = parse_shell_tokens(&[
            "macros".to_string(),
            "template-import".to_string(),
            "assets/cloning_patterns.json".to_string(),
        ])
        .expect("parse macros template-import");
        assert!(matches!(
            macros_template_import,
            ShellCommand::MacrosTemplateImport { .. }
        ));

        let routines_list = parse_shell_tokens(&[
            "routines".to_string(),
            "list".to_string(),
            "--family".to_string(),
            "crispr".to_string(),
            "--query".to_string(),
            "scan".to_string(),
        ])
        .expect("parse routines list");
        assert!(matches!(routines_list, ShellCommand::RoutinesList { .. }));

        let routines_explain = parse_shell_tokens(&[
            "routines".to_string(),
            "explain".to_string(),
            "golden_gate.type_iis_single_insert".to_string(),
        ])
        .expect("parse routines explain");
        assert!(matches!(
            routines_explain,
            ShellCommand::RoutinesExplain { .. }
        ));

        let routines_compare = parse_shell_tokens(&[
            "routines".to_string(),
            "compare".to_string(),
            "golden_gate.type_iis_single_insert".to_string(),
            "gibson.two_fragment_overlap_preview".to_string(),
        ])
        .expect("parse routines compare");
        assert!(matches!(
            routines_compare,
            ShellCommand::RoutinesCompare { .. }
        ));

        let features_export_bed = parse_shell_tokens(&[
            "features".to_string(),
            "export-bed".to_string(),
            "seq_a".to_string(),
            "/tmp/seq_a.features.bed".to_string(),
            "--include-restriction-sites".to_string(),
            "--restriction-enzyme".to_string(),
            "EcoRI".to_string(),
        ])
        .expect("parse features export-bed");
        assert!(matches!(
            features_export_bed,
            ShellCommand::FeaturesExportBed { .. }
        ));

        let variant_promoter_context = parse_shell_tokens(&[
            "variant".to_string(),
            "promoter-context".to_string(),
            "seq_a".to_string(),
            "--variant".to_string(),
            "rs9923231".to_string(),
            "--gene-label".to_string(),
            "VKORC1".to_string(),
        ])
        .expect("parse variant promoter-context");
        assert!(matches!(
            variant_promoter_context,
            ShellCommand::VariantPromoterContext { .. }
        ));

        let ui_open = parse_shell_tokens(&[
            "ui".to_string(),
            "open".to_string(),
            "prepared-references".to_string(),
        ])
        .expect("parse ui open");
        assert!(matches!(ui_open, ShellCommand::UiIntent { .. }));

        let panels_import = parse_shell_tokens(&[
            "panels".to_string(),
            "import-isoform".to_string(),
            "seqA".to_string(),
            "assets/panels/tp53_isoforms_v1.json".to_string(),
            "--panel-id".to_string(),
            "tp53_isoforms_v1".to_string(),
        ])
        .expect("parse panels import-isoform");
        assert!(matches!(
            panels_import,
            ShellCommand::PanelsImportIsoform { .. }
        ));

        let panels_validate = parse_shell_tokens(&[
            "panels".to_string(),
            "validate-isoform".to_string(),
            "assets/panels/tp53_isoforms_v1.json".to_string(),
        ])
        .expect("parse panels validate-isoform");
        assert!(matches!(
            panels_validate,
            ShellCommand::PanelsValidateIsoform { .. }
        ));

        let primers_design_qpcr = parse_shell_tokens(&[
            "primers".to_string(),
            "design-qpcr".to_string(),
            "{\"DesignQpcrAssays\":{}}".to_string(),
            "--backend".to_string(),
            "internal".to_string(),
            "--primer3-exec".to_string(),
            "primer3_core".to_string(),
        ])
        .expect("parse primers design-qpcr");
        assert!(matches!(
            primers_design_qpcr,
            ShellCommand::PrimersDesignQpcr {
                backend: Some(_),
                primer3_executable: Some(_),
                ..
            }
        ));

        let primerbank_search = parse_shell_tokens(&[
            "primers".to_string(),
            "primerbank".to_string(),
            "search".to_string(),
            "TP73".to_string(),
            "--by".to_string(),
            "gene-symbol".to_string(),
            "--species".to_string(),
            "human".to_string(),
        ])
        .expect("parse PrimerBank search");
        assert!(matches!(
            primerbank_search,
            ShellCommand::PrimersPrimerBankSearch { .. }
        ));

        let primers_test_cdna_pcr = parse_shell_tokens(&[
            "primers".to_string(),
            "test-cdna-pcr".to_string(),
            "seqA".to_string(),
            "7".to_string(),
            "--forward".to_string(),
            "AAACCC".to_string(),
            "--reverse".to_string(),
            "CCCAAA".to_string(),
            "--require-3prime-exact-bases".to_string(),
            "4".to_string(),
        ])
        .expect("parse primers test-cdna-pcr");
        assert!(matches!(
            primers_test_cdna_pcr,
            ShellCommand::PrimersTestCdnaPcr { .. }
        ));

        let primers_test_cdna_qpcr = parse_shell_tokens(&[
            "primers".to_string(),
            "test-cdna-qpcr".to_string(),
            "seqA".to_string(),
            "7".to_string(),
            "--forward".to_string(),
            "AAACCC".to_string(),
            "--reverse".to_string(),
            "CCCAAA".to_string(),
            "--probe".to_string(),
            "GGGCCC".to_string(),
            "--transcript-id".to_string(),
            "TX1".to_string(),
            "--svg".to_string(),
            "qpcr_map.svg".to_string(),
        ])
        .expect("parse primers test-cdna-qpcr");
        assert!(matches!(
            primers_test_cdna_qpcr,
            ShellCommand::PrimersTestCdnaQpcr {
                svg_path: Some(path),
                ..
            } if path == "qpcr_map.svg"
        ));

        let primers_test_cdna_qpcr_fasta = parse_shell_tokens(&[
            "primers".to_string(),
            "test-cdna-qpcr-fasta".to_string(),
            "cdna.fa.gz".to_string(),
            "ncrna.fa.gz".to_string(),
            "--forward".to_string(),
            "AAACCC".to_string(),
            "--reverse".to_string(),
            "CCCAAA".to_string(),
            "--probe".to_string(),
            "GGGCCC".to_string(),
        ])
        .expect("parse primers test-cdna-qpcr-fasta");
        assert!(matches!(
            primers_test_cdna_qpcr_fasta,
            ShellCommand::PrimersTestCdnaQpcrFasta {
                cdna_fasta_paths,
                ..
            } if cdna_fasta_paths.len() == 2
        ));

        let primers_preflight = parse_shell_tokens(&[
            "primers".to_string(),
            "preflight".to_string(),
            "--backend".to_string(),
            "primer3".to_string(),
            "--primer3-exec".to_string(),
            "/opt/primer3/primer3_core".to_string(),
        ])
        .expect("parse primers preflight");
        assert!(matches!(
            primers_preflight,
            ShellCommand::PrimersPreflight {
                backend: Some(_),
                primer3_executable: Some(_),
            }
        ));

        let primers_seed_feature = parse_shell_tokens(&[
            "primers".to_string(),
            "seed-from-feature".to_string(),
            "seqA".to_string(),
            "5".to_string(),
        ])
        .expect("parse primers seed-from-feature");
        assert!(matches!(
            primers_seed_feature,
            ShellCommand::PrimersSeedFromFeature { .. }
        ));

        let primers_seed_splicing = parse_shell_tokens(&[
            "primers".to_string(),
            "seed-from-splicing".to_string(),
            "seqA".to_string(),
            "7".to_string(),
        ])
        .expect("parse primers seed-from-splicing");
        assert!(matches!(
            primers_seed_splicing,
            ShellCommand::PrimersSeedFromSplicing { .. }
        ));

        let primers_seed_qpcr_feature = parse_shell_tokens(&[
            "primers".to_string(),
            "seed-qpcr-from-feature".to_string(),
            "seqA".to_string(),
            "5".to_string(),
        ])
        .expect("parse primers seed-qpcr-from-feature");
        assert!(matches!(
            primers_seed_qpcr_feature,
            ShellCommand::PrimersSeedQpcrFromFeature { .. }
        ));

        let primers_seed_qpcr_splicing = parse_shell_tokens(&[
            "primers".to_string(),
            "seed-qpcr-from-splicing".to_string(),
            "seqA".to_string(),
            "7".to_string(),
        ])
        .expect("parse primers seed-qpcr-from-splicing");
        assert!(matches!(
            primers_seed_qpcr_splicing,
            ShellCommand::PrimersSeedQpcrFromSplicing { .. }
        ));

        let primers_seed_qpcr_splicing_distinguish = parse_shell_tokens(&[
            "primers".to_string(),
            "seed-qpcr-from-splicing".to_string(),
            "seqA".to_string(),
            "7".to_string(),
            "--mode".to_string(),
            "distinguish_transcript".to_string(),
            "--transcript-id".to_string(),
            "NR_187362.1".to_string(),
            "--specificity-evidence".to_string(),
            "either_prefer_junction".to_string(),
        ])
        .expect("parse primers seed-qpcr-from-splicing distinguish");
        assert!(matches!(
            primers_seed_qpcr_splicing_distinguish,
            ShellCommand::PrimersSeedQpcrFromSplicing {
                mode: QpcrTranscriptTargetingMode::DistinguishTranscript,
                transcript_id,
                specificity_evidence,
                ..
            } if transcript_id.as_deref() == Some("NR_187362.1")
                && specificity_evidence
                    == Some(QpcrTranscriptSpecificityEvidence::EitherPreferJunction)
        ));

        let primers_export_qpcr = parse_shell_tokens(&[
            "primers".to_string(),
            "export-qpcr-report".to_string(),
            "report_a".to_string(),
            "out.json".to_string(),
        ])
        .expect("parse primers export-qpcr-report");
        assert!(matches!(
            primers_export_qpcr,
            ShellCommand::PrimersExportQpcrReport { .. }
        ));

        let rna_reads_interpret = parse_shell_tokens(&[
            "rna-reads".to_string(),
            "interpret".to_string(),
            "seqA".to_string(),
            "7".to_string(),
            "reads.fa".to_string(),
            "--scope".to_string(),
            "all_overlapping_any_strand".to_string(),
        ])
        .expect("parse rna-reads interpret");
        assert!(matches!(
            rna_reads_interpret,
            ShellCommand::RnaReadsInterpret {
                scope: gentle::engine::SplicingScopePreset::AllOverlappingAnyStrand,
                ..
            }
        ));

        let splicing_refs = parse_shell_tokens(&[
            "splicing-refs".to_string(),
            "derive".to_string(),
            "seqA".to_string(),
            "10".to_string(),
            "210".to_string(),
            "--scope".to_string(),
            "target_group_any_strand".to_string(),
        ])
        .expect("parse splicing-refs derive");
        assert!(matches!(
            splicing_refs,
            ShellCommand::SplicingRefsDerive {
                scope: gentle::engine::SplicingScopePreset::TargetGroupAnyStrand,
                ..
            }
        ));

        let align = parse_shell_tokens(&[
            "align".to_string(),
            "compute".to_string(),
            "query".to_string(),
            "target".to_string(),
            "--mode".to_string(),
            "local".to_string(),
            "--match".to_string(),
            "3".to_string(),
            "--mismatch".to_string(),
            "-4".to_string(),
        ])
        .expect("parse align compute");
        assert!(matches!(
            align,
            ShellCommand::AlignCompute {
                mode: gentle::engine::PairwiseAlignmentMode::Local,
                match_score: 3,
                mismatch_score: -4,
                ..
            }
        ));
    }

    #[test]
    fn test_termination_cli_forwarding_preserves_inline_json_and_output_path() {
        // Synthetic parser fixture; no catalog I/O or biological claim.
        let request = serde_json::json!({
            "seq_id": "toy", "host": "Escherichia coli", "polymerase": "bacterial",
            "catalog": { "path": r"C:\Catalog folder\owner's elements.json", "expected_sha256": "sha256:parser-only" }
        });
        let args = vec![
            "gentle_cli".to_string(), "terminators".to_string(), "screen".to_string(),
            request.to_string(), "--output".to_string(), "a report's output.json".to_string(),
        ];
        let command = parse_forwarded_shell_command(&args, 1).unwrap().unwrap();
        let ShellCommand::Op { payload } = command else { panic!("shared operation expected") };
        let operation: Operation = serde_json::from_str(&payload).unwrap();
        let Operation::ScreenTranscriptionTermination { request: parsed, path } = operation else { panic!("screen operation expected") };
        assert_eq!(parsed.catalog.unwrap().path, r"C:\Catalog folder\owner's elements.json");
        assert_eq!(path.as_deref(), Some("a report's output.json"));
    }

    #[test]
    fn test_parse_forwarded_shell_command_routes_resources_through_shared_parser() {
        let args = vec![
            "gentle_cli".to_string(),
            "resources".to_string(),
            "sync-rebase".to_string(),
            "input.withrefm".to_string(),
            "--bad-flag".to_string(),
        ];
        let err = parse_forwarded_shell_command(&args, 1).expect_err("expected parse failure");
        assert!(
            err.contains("Unknown option '--bad-flag' for resources sync-rebase"),
            "unexpected error: {err}"
        );
    }

    #[test]
    fn test_parse_forwarded_shell_command_routes_services_through_shared_parser() {
        let args = vec![
            "gentle_cli".to_string(),
            "services".to_string(),
            "providers".to_string(),
            "list".to_string(),
        ];
        let parsed = parse_forwarded_shell_command(&args, 1).expect("parse forwarded");
        assert!(matches!(parsed, Some(ShellCommand::ServicesProvidersList)));
    }

    fn synthetic_gene_heatmap_reports(
        dir: &tempfile::TempDir,
    ) -> Vec<gentle_protocol::gene_set_heatmap::HeatmapInput> {
        let fit = dir.path().join("fit.tsv");
        let map = dir.path().join("map.tsv");
        let catalog = dir.path().join("groups.gmt");
        std::fs::write(&fit, "feature_id\tlogFC\tadj.P.Val\np1\t-2\t0.01\np2\t2\t0.02\n").unwrap();
        std::fs::write(&map, "feature_id\tgene_id\np1\tA\np2\tB\n").unwrap();
        std::fs::write(&catalog, "Target\tna\tA\tB\n").unwrap();
        let mut inputs = Vec::new();
        for direction in ["up", "down"] {
            let req = serde_json::json!({"contrast_path":fit,"annotation_path":map,
                "contrast":"T-C","gene_column":"gene_id","direction":direction,
                "min_abs_logfc":1.0,"max_adj_p":0.05});
            let source = dir.path().join("request.json");
            std::fs::write(&source, serde_json::to_vec(&req).unwrap()).unwrap();
            let (_, group, _) = execute_forwarded_like_cli(ProjectState::default(), vec![
                "gentle_cli".into(), "gene-sets".into(), "compare-groups".into(),
                "--limma".into(), format!("@{}", source.display()),
                "--group-catalog".into(), catalog.display().to_string(), "--member-kind".into(), "gene_id".into(),
                "--provider-id".into(), "lab".into(), "--provider-version".into(), "1".into(),
            ]);
            let path = dir.path().join(format!("Report {direction}.json"));
            std::fs::write(&path, serde_json::to_vec(&group).unwrap()).unwrap();
            inputs.push(gentle_protocol::gene_set_heatmap::HeatmapInput {
                label: direction.into(),
                path: path.display().to_string(),
            });
        }
        inputs
    }

    fn synthetic_expression_inputs(dir: &tempfile::TempDir, command: &str) -> (ProjectState, Vec<String>) {
        let inputs = synthetic_gene_heatmap_reports(dir);
        let locations = dir.path().join("additional positions.tsv");
        fs::write(&locations, "feature_id\tgene_id\tchrom\tstart\tstop\np1\tA\tchr2\t10\t19\n").unwrap();
        let spec = serde_json::json!({
            "column": "down", "gene_id": "A", "original_path": dir.path().join("map.tsv"),
            "coordinates_path": locations, "genome_id":"assembly.1",
            "coordinate_system":"one_based_inclusive"
        });
        let file = dir.path().join("audit request.json");
        fs::write(&file, serde_json::to_vec(&spec).unwrap()).unwrap();
        let mut state = ProjectState::default();
        state.sequences.insert("locus".into(), DNAsequence::from_sequence(&"ACGT".repeat(25)).unwrap());
        state.metadata.insert("provenance".into(), serde_json::json!({"genome_extractions":[{
            "seq_id":"locus", "anchor_strand":"+", "anchor_verified":true,
            "genome_id":"assembly.1","chromosome":"chr2","start_1based":1,"end_1based":100
        }]}));
        let mut args = vec![
            "gentle_cli".into(), "gene-sets".into(), command.into(), "locus".into(),
            "--group".into(), "Target".into(), "--probe-audit".into(), format!("@{}", file.display()),
            "--column".into(), "up".into(),
        ];
        for input in inputs {
            args.extend(["--report".to_owned(), input.label, input.path]);
        }
        (state, args)
    }

    #[test]
    fn g19_cli_only_projects_text_for_the_matching_junction_schema() {
        let mut out = serde_json::json!({"result":{"probe_junctions":{"schema":"gentle.probe_junctions.v1","rows":[]}}});
        assert!(shell_text_projection(&out).is_none());
        for (format, value) in [("tsv", "gene_id\tstatus\n"), ("svg", "<svg/>")] {
            out["result"]["probe_junctions"][format] = serde_json::json!(value);
            assert_eq!(shell_text_projection(&out), Some(value));
            out["result"]["probe_junctions"][format] = serde_json::Value::Null;
        }
        out["result"]["probe_junctions"]["schema"] = serde_json::json!("unrelated");
        out["result"]["probe_junctions"]["svg"] = serde_json::json!("not a projection");
        assert!(shell_text_projection(&out).is_none());
    }

    #[test]
    fn g17_cli_returns_a_matrix_or_only_the_requested_tsv_or_svg() {
        use gb_io::seq::{Feature, Location};
        let dir = tempfile::tempdir().unwrap();
        let (mut state, args) = synthetic_expression_inputs(&dir, "probe-transcripts");
        state.sequences.get_mut("locus").unwrap().features_mut().push(Feature {
            kind: "mRNA".into(),
            location: Location::Join(vec![Location::simple_range(0, 20), Location::simple_range(60, 90)]),
            qualifiers: vec![("gene_id".into(), Some("A".into())), ("transcript_id".into(), Some("T".into()))],
        });
        let (changed, result, _) = execute_forwarded_like_cli(state.clone(), args.clone());
        assert!(!changed && shell_text_projection(&result).is_none());
        let matrix = &result["result"]["probe_transcript_matrix"];
        assert_eq!(matrix["schema"], "gentle.probe_transcript_matrix.v1");
        assert_eq!(matrix["rows"][0]["cells"][0]["kind"], "full_exon");
        for (format, prefix) in [("tsv", "seq_id\tgroup\tgene_id\tfeature_id\t"), ("svg", "<svg ")] {
            let mut export = args.clone();
            export.extend(["--format".to_owned(), format.into()]);
            let (changed, output, _) = execute_forwarded_like_cli(state.clone(), export);
            assert!(!changed);
            let report = &output["result"]["probe_transcript_matrix"];
            assert_eq!(report["rows"], matrix["rows"]);
            assert_eq!(report["source"], matrix["source"]);
            assert_eq!(shell_text_projection(&output), report[format].as_str());
            let exported = shell_text_projection(&output).unwrap();
            assert!(exported.starts_with(prefix));
            if format == "svg" {
                assert!(exported.contains("Probes: 1 | Local transcript models: 1"));
            }
        }
    }

    #[test]
    fn g16_cli_maps_local_reports_and_prints_only_the_requested_projection() {
        let dir = tempfile::tempdir().unwrap();
        let (state, mut args) = synthetic_expression_inputs(&dir, "expression-map");
        args.extend(["--range".to_owned(), "12..30".into()]);
        let (changed, result, _) = execute_forwarded_like_cli(state.clone(), args.clone());
        assert!(!changed && shell_text_projection(&result).is_none());
        let map = &result["result"]["gene_expression_map"];
        assert_eq!(map["schema"], "gentle.gene_expression_map.v1");
        assert_eq!(map["lanes"][0]["probes"][0]["placement"], "clipped_interval");
        for (format, prefix) in [("tsv", "seq_id\tgroup\tgene_id\t"), ("svg", "<svg")] {
            let mut export = args.clone();
            export.extend(["--format".to_owned(), format.into()]);
            let (changed, output, _) = execute_forwarded_like_cli(state.clone(), export);
            assert!(!changed);
            let report = &output["result"]["gene_expression_map"];
            assert_eq!(report["lanes"], map["lanes"]);
            assert_eq!(shell_text_projection(&output), report[format].as_str());
            assert!(shell_text_projection(&output).unwrap().starts_with(prefix));
        }
    }

    #[test]
    fn g13_cli_audits_exact_gene_and_column_from_local_group_reports() {
        let dir = tempfile::tempdir().unwrap();
        let inputs = synthetic_gene_heatmap_reports(&dir);
        let locations = dir.path().join("additional positions.tsv");
        fs::write(&locations, "feature_id\tgene_id\tchrom\tstart\tstop\np1\tA\tchr2\t10\t19\n").unwrap();
        let spec = serde_json::json!({
            "column": "down", "gene_id": "A", "original_path": dir.path().join("map.tsv"),
            "coordinates_path": locations, "genome_id":"assembly.1",
            "coordinate_system":"one_based_inclusive"
        });
        let file = dir.path().join("audit request.json");
        fs::write(&file, serde_json::to_vec(&spec).unwrap()).unwrap();
        let mut args = vec![
            "gentle_cli".into(), "gene-sets".into(), "gene-heatmap".into(), "--group".into(),
            "Target".into(), "--probe-audit".into(), format!("@{}", file.display()),
        ];
        for input in inputs {
            args.extend(["--report".to_owned(), input.label, input.path]);
        }
        let (changed, result, _) = execute_forwarded_like_cli(ProjectState::default(), args);
        assert!(!changed && shell_text_projection(&result).is_none());
        let audit = &result["result"]["gene_heatmap"]["probe_audit"];
        assert_eq!(audit["schema"], "gentle.probe_annotation_audit.v1");
        assert_eq!(audit["rows"][0]["feature_id"], "p1");
        assert_eq!(audit["rows"][0]["status"], "matched");
        assert_eq!(audit["rows"][0]["coordinates"]["geometry"]["interval"], serde_json::json!([10,19]));
    }

    #[test]
    fn g12_cli_shared_genes_projects_only_the_requested_export() {
        let dir = tempfile::tempdir().unwrap();
        let mut args = vec![
            "gentle_cli".into(), "gene-sets".into(), "heatmap".into(),
            "--view".into(), "shared-genes".into(),
        ];
        for input in synthetic_gene_heatmap_reports(&dir) {
            args.extend(["--report".to_owned(), input.label, input.path]);
        }
        for format in ["json", "tsv", "svg"] {
            let mut projected = args.clone();
            projected.extend(["--format".to_owned(), format.into()]);
            let (changed, output, _) = execute_forwarded_like_cli(ProjectState::default(), projected);
            assert!(!changed);
            let shared = &output["result"]["gene_set_heatmap"]["shared_genes"];
            assert_eq!(shared["schema"], "gentle.shared_genes.v1");
            assert_eq!(shared["rows"].as_array().unwrap().len(), 2);
            assert_eq!(shared["pairs"], serde_json::json!([]));
            let text = shell_text_projection(&output);
            match format {
                "json" => assert!(text.is_none()),
                "tsv" => assert!(text.unwrap().starts_with("scope\tcolumn\tsource_sha256\t")),
                _ => assert!(text.unwrap().starts_with("<svg ")),
            }
        }
    }

    #[test]
    fn g11_cli_replays_comparison_as_structured_json_or_plain_tsv_and_svg() {
        use gentle_protocol::gene_set_heatmap::{HeatmapMetric, HeatmapSource};

        let dir = tempfile::tempdir().unwrap();
        let files = synthetic_gene_heatmap_reports(&dir);
        let sources = files.iter().cloned().map(HeatmapSource::File).collect::<Vec<_>>();
        let (matrix, reports) =
            GentleEngine::compare_heatmap_sources(&sources, HeatmapMetric::Fold, Some(7.0)).unwrap();
        let snapshots = reports.into_iter().map(HeatmapSource::Snapshot).collect::<Vec<_>>();
        let path = dir.path().join("Lab's G9 comparison.json");
        GentleEngine::stage_heatmap_comparison(
            &path, &matrix, &snapshots, matrix.metric, matrix.scale_max,
        )
        .unwrap()
        .persist_noclobber(&path)
        .unwrap();
        for file in files {
            fs::remove_file(file.path).unwrap();
        }
        let before = fs::read(&path).unwrap();
        for (command, key, header) in [
            ("heatmap", "gene_set_heatmap", "group\tcolumn\t"),
            ("gene-heatmap", "gene_heatmap", "scope\tgroup\tgene_id\t"),
        ] {
            for format in ["json", "tsv", "svg"] {
                let mut args = vec![
                    "gentle_cli".into(), "gene-sets".into(), command.into(),
                    "--comparison".into(), path.display().to_string(),
                    "--format".into(), format.into(),
                ];
                if command == "gene-heatmap" {
                    args.extend(["--group".to_owned(), "Target".into(), "--search".into(), "p1".into()]);
                }
                let (changed, output, _) = execute_forwarded_like_cli(ProjectState::default(), args);
                assert!(!changed);
                let result = &output["result"][key];
                assert_eq!(result["columns"][0]["sha256"], matrix.columns[0].sha256);
                assert_eq!(result["rows"].as_array().unwrap().len(), 1);
                let projection = shell_text_projection(&output);
                match format {
                    "json" => assert!(projection.is_none()),
                    "tsv" => assert!(projection.unwrap().starts_with(header)),
                    _ => assert!(projection.unwrap().starts_with("<svg ")),
                }
            }
        }
        assert_eq!(fs::read(path).unwrap(), before);
    }

    #[test]
    fn gene_heatmap_cli_prints_only_requested_projection_from_saved_reports() {
        let dir = tempfile::tempdir().unwrap();
        let mut args = vec!["gentle_cli".into(), "gene-sets".into(), "gene-heatmap".into(), "--group".into(), "Target".into()];
        for input in synthetic_gene_heatmap_reports(&dir) {
            args.extend(["--report".to_owned(), input.label, input.path]);
        }
        let (changed, json, _) = execute_forwarded_like_cli(ProjectState::default(), args.clone());
        assert!(!changed && shell_text_projection(&json).is_none());
        assert_eq!(json["result"]["gene_heatmap"]["rows"][0]["cells"][0]["selected"], false);
        for (format, prefix) in [("svg", "<svg "), ("tsv", "scope\tgroup\tgene_id\t")] {
            let mut projected = args.clone();
            projected.extend(["--format".to_owned(), format.into()]);
            let (changed, output, _) = execute_forwarded_like_cli(ProjectState::default(), projected);
            assert!(!changed);
            assert!(shell_text_projection(&output).unwrap().starts_with(prefix));
            assert_eq!(output["result"]["gene_heatmap"]["rows"], json["result"]["gene_heatmap"]["rows"]);
        }
    }

    #[test]
    fn gene_set_heatmap_cli_projects_svg_tsv_or_structured_json_from_saved_results() {
        let dir = tempfile::tempdir().unwrap();
        let mut args = vec!["gentle_cli".into(), "gene-sets".into(), "heatmap".into()];
        for label in ["Set A", "Set B"] {
            let path = dir.path().join(format!("{label}.json"));
            let input = serde_json::json!({
                "schema":"gentle.gene_set_resolution.v1",
                "request":{"source_kind":"explicit_members","members":[label]},
                "requested_member_count":1,"resolved_member_count":1,
                "resolved_members":[{"gene_id":label}]
            });
            std::fs::write(&path, serde_json::to_vec(&input).unwrap()).unwrap();
            let source = format!("@{}", path.display());
            let (_, group, _) = execute_forwarded_like_cli(ProjectState::default(), vec![
                "gentle_cli".into(), "gene-sets".into(), "compare-groups".into(),
                source.clone(), source.clone(), "--group".into(), "Example".into(), source,
            ]);
            let report = dir.path().join(format!("Report {label}.json"));
            std::fs::write(&report, serde_json::to_vec(&group).unwrap()).unwrap();
            args.extend(["--report".to_owned(), label.into(), report.display().to_string()]);
        }
        let (changed, json, _) = execute_forwarded_like_cli(ProjectState::default(), args.clone());
        assert!(!changed && shell_text_projection(&json).is_none());
        assert_eq!(json["result"]["gene_set_heatmap"]["columns"][0]["input"]["label"], "Set A");
        for (format, prefix) in [("svg", "<svg "), ("tsv", "group\tcolumn\t")] {
            let mut projected = args.clone();
            projected.extend(["--format".to_owned(), format.into()]);
            let (changed, output, _) = execute_forwarded_like_cli(ProjectState::default(), projected);
            assert!(!changed);
            assert!(shell_text_projection(&output).unwrap().starts_with(prefix));
            assert_eq!(output["result"]["gene_set_heatmap"]["rows"], json["result"]["gene_set_heatmap"]["rows"]);
        }
    }

    #[test]
    fn gene_set_groups_cli_projects_tsv_only_when_requested() {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("synthetic set.json");
        let bytes = serde_json::to_vec(&serde_json::json!({
            "schema":"gentle.gene_set_resolution.v1",
            "request":{"source_kind":"explicit_members","members":["G"]},
            "requested_member_count":1,"resolved_member_count":1,
            "resolved_members":[{"gene_id":"G"}]
        }))
        .unwrap();
        std::fs::write(&path, &bytes).unwrap();
        let source = format!("@{}", path.display());
        let mut args = vec![
            "gentle_cli".into(),
            "gene-sets".into(),
            "compare-groups".into(),
            source.clone(),
            source.clone(),
            "--group".into(),
            "Custom list".into(),
            source,
        ];
        let (changed, json, _) = execute_forwarded_like_cli(ProjectState::default(), args.clone());
        assert!(!changed);
        assert!(shell_text_projection(&json).is_none());
        args.extend(["--format".to_string(), "tsv".to_string()]);
        let (changed, projected, _) = execute_forwarded_like_cli(ProjectState::default(), args);
        assert!(!changed);
        let report = &projected["result"]["gene_set_groups"];
        assert_eq!(
            report["groups"],
            json["result"]["gene_set_groups"]["groups"]
        );
        let tsv = shell_text_projection(&projected).unwrap();
        assert!(tsv.starts_with("label\tstatus\tneeds_review\tforeground_hits\t"));
        assert!(tsv.contains("\nCustom list\tid_only\ttrue\t1\t1\t1\t1\t"));
        assert_eq!(std::fs::read(path).unwrap(), bytes);
    }

    #[test]
    fn gene_set_groups_limma_cli_projects_tsv_and_preserves_audit_json() {
        let dir = tempfile::tempdir().unwrap();
        let fit = dir.path().join("contrast.tsv");
        let map = dir.path().join("feature map.tsv");
        let config = dir.path().join("A's request.json");
        let gmt = dir.path().join("test.gmt");
        std::fs::write(&fit, "feature_id\tlogFC\tadj.P.Val\np1\t-2\t0.01\np2\t1\t0.2\n").unwrap();
        std::fs::write(&map, "gene_id\tfeature_id\nA\tp1\nB\tp2\n").unwrap();
        std::fs::write(&gmt, "Hit\tna\tA\n").unwrap();
        let request = serde_json::json!({"contrast_path":fit,"annotation_path":map,
            "contrast":"=A-B","direction":"down","min_abs_logfc":1,
            "max_adj_p":0.05,"gene_column":"gene_id"});
        std::fs::write(&config, serde_json::to_vec(&request).unwrap()).unwrap();
        let source = format!("@{}", config.display());
        let base = ["gentle_cli", "gene-sets", "compare-groups", "--limma", &source];
        let (changed, output, _) = execute_forwarded_like_cli(
            ProjectState::default(), base.into_iter().map(str::to_owned).collect(),
        );
        assert!(!changed);
        let report = &output["result"]["gene_set_groups"];
        assert_eq!(report["limma"]["request"]["contrast"], "=A-B");
        assert_eq!(report["background_gene_ids"], serde_json::json!(["A","B"]));
        assert_eq!(report["background_check"]["id_overlap"]["shared_gene_ids"], serde_json::json!(["A"]));
        assert!(report.get("tsv").is_none());
        let args = base.into_iter().chain(["--group-catalog", gmt.to_str().unwrap(),
            "--member-kind", "gene_id", "--provider-id", "lab", "--provider-version", "1",
            "--format", "tsv"]).map(str::to_owned).collect();
        let (changed, output, _) = execute_forwarded_like_cli(ProjectState::default(), args);
        assert!(!changed);
        let tsv = shell_text_projection(&output).unwrap();
        assert!(tsv.contains("\tlimma_contrast\tlimma_direction\t"));
        assert!(tsv.contains("\t'=A-B\tdown\t"), "{tsv}");
        assert!(tsv.contains(report["limma"]["contrast_sha256"].as_str().unwrap()));
    }

    #[test]
    fn gene_set_groups_catalog_cli_distinguishes_zero_from_unavailable() {
        let dir = tempfile::tempdir().unwrap();
        let file = dir.path().join("input report.json");
        let catalog = dir.path().join("lab's catalog.tsv");
        std::fs::write(&file, serde_json::to_vec(&serde_json::json!({
            "schema":"gentle.gene_set_resolution.v1",
            "request":{"source_kind":"explicit_members","members":["G"]},
            "requested_member_count":1,"resolved_member_count":1,
            "resolved_members":[{"gene_id":"G"}]
        })).unwrap()).unwrap();
        std::fs::write(
            &catalog,
            "list_id\tgene_id\ttaxon_id\nzero\tX\t\nconflict\tG\t123\n",
        ).unwrap();
        let source = format!("@{}", file.display());
        let args = [
            "gentle_cli", "gene-sets", "compare-groups", &source, &source,
            "--group-catalog", catalog.to_str().unwrap(), "--member-kind", "gene_id",
            "--provider-id", "lab", "--provider-version", "1", "--format", "tsv",
        ];
        let (changed, output, _) = execute_forwarded_like_cli(
            ProjectState::default(), args.into_iter().map(str::to_owned).collect(),
        );
        assert!(!changed);
        let tsv = shell_text_projection(&output).unwrap();
        assert!(tsv.contains("\nzero\tid_only\ttrue\t0\t1\t0\t1\t"), "{tsv}");
        assert!(tsv.contains("\nconflict\tincompatible_context\ttrue\t\t\t\t\t"), "{tsv}");
        assert!(!tsv.contains("adjusted_p_value"));
        let args = args.into_iter().chain(["--enrichment","hypergeometric-bh"])
            .map(str::to_owned).collect();
        let (changed, output, _) = execute_forwarded_like_cli(ProjectState::default(), args);
        assert!(!changed);
        let tsv = shell_text_projection(&output).unwrap();
        assert!(tsv.contains("\tadjusted_p_value\t"));
        assert!(tsv.contains("\thypergeometric_bh\t2\t0\tno_counts\t\t"));
        assert!(tsv.contains("\thypergeometric_bh\t2\t0\tid_only\t\t"));
    }

    #[test]
    fn test_parse_forwarded_shell_command_routes_gene_locus_through_shared_parser() {
        let args = vec![
            "gentle_cli".to_string(),
            "gene-locus".to_string(),
            "prepare".to_string(),
            r#"{"schema":"gentle.gene_locus_evidence_preparation_request.v1","gene_query":"SERPINE1","species":"homo_sapiens","assembly":"GRCh38","allow_ensembl_network":false,"svg_path":"serpine1.svg"}"#.to_string(),
        ];
        let parsed = parse_forwarded_shell_command(&args, 1).expect("parse forwarded");
        assert!(matches!(
            parsed,
            Some(ShellCommand::PrepareGeneLocusEvidence { request })
                if request.gene_query == "SERPINE1" && request.svg_path == "serpine1.svg"
        ));
    }

    #[test]
    fn test_parse_forwarded_shell_command_routes_primerbank_through_shared_parser() {
        let args = vec![
            "gentle_cli".to_string(),
            "primers".to_string(),
            "primerbank".to_string(),
            "show".to_string(),
            "100000001a1".to_string(),
            "--html".to_string(),
            "saved.html".to_string(),
        ];
        let parsed = parse_forwarded_shell_command(&args, 1).expect("parse forwarded");
        assert!(matches!(
            parsed,
            Some(ShellCommand::PrimersPrimerBankSearch {
                source_html_path: Some(path),
                ..
            }) if path == "saved.html"
        ));
    }

    #[test]
    fn test_parse_forwarded_shell_command_routes_primer_specificity_through_shared_parser() {
        let args = vec![
            "gentle_cli".to_string(),
            "primers".to_string(),
            "specificity".to_string(),
            "primer_report_1".to_string(),
            "--pair-rank".to_string(),
            "2".to_string(),
            "--target-genome".to_string(),
            "GRCh38.p14".to_string(),
        ];
        let parsed = parse_forwarded_shell_command(&args, 1)
            .expect("parse forwarded primer specificity")
            .expect("primers is a forwarded shell root");
        assert!(matches!(
            parsed,
            ShellCommand::PrimersSpecificity {
                primer_report_id,
                pair_rank: Some(2),
                target_genome_id,
                ..
            } if primer_report_id.as_deref() == Some("primer_report_1")
                && target_genome_id == "GRCh38.p14"
        ));
    }

    #[test]
    fn test_parse_forwarded_shell_command_routes_collection_primer_specificity() {
        let args = vec![
            "gentle_cli".to_string(),
            "collections".to_string(),
            "run".to_string(),
            "primer-specificity".to_string(),
            "resolution:cofactors".to_string(),
            "--member-report".to_string(),
            "gene_id:ensg1=primer_report_1".to_string(),
            "--pair-rank".to_string(),
            "1".to_string(),
            "--target-genome".to_string(),
            "GRCh38.p14".to_string(),
        ];
        let parsed = parse_forwarded_shell_command(&args, 1)
            .expect("parse forwarded collection specificity")
            .expect("collections is a forwarded shell root");
        assert!(matches!(
            parsed,
            ShellCommand::CollectionsRunPrimerSpecificity {
                collection_subject:
                    CollectionSubjectRef::GeneSetResolution { report_id },
                member_bindings,
                pair_rank: Some(1),
                target_genome_id,
                ..
            } if report_id == "resolution:cofactors"
                && member_bindings.len() == 1
                && target_genome_id == "GRCh38.p14"
        ));
    }

    #[test]
    fn test_parse_forwarded_shell_command_routes_collection_restriction_scan() {
        let args = vec![
            "gentle_cli".to_string(),
            "collections".to_string(),
            "run".to_string(),
            "restriction-scan".to_string(),
            "resolution:cofactors".to_string(),
            "--member-sequence".to_string(),
            "gene_id:ensg1=seq_a".to_string(),
            "--enzyme".to_string(),
            "EcoRI".to_string(),
        ];
        let parsed = parse_forwarded_shell_command(&args, 1)
            .expect("parse forwarded collection restriction scan")
            .expect("collections is a forwarded shell root");
        assert!(matches!(
            parsed,
            ShellCommand::CollectionsRunRestrictionScan {
                collection_subject:
                    CollectionSubjectRef::GeneSetResolution { report_id },
                member_bindings,
                enzymes,
                ..
            } if report_id == "resolution:cofactors"
                && member_bindings.len() == 1
                && enzymes == ["EcoRI"]
        ));
    }

    #[test]
    fn test_parse_forwarded_shell_command_routes_collection_tfbs_scan() {
        let args = vec![
            "gentle_cli".to_string(),
            "collections".to_string(),
            "run".to_string(),
            "tfbs-scan".to_string(),
            "resolution:promoters".to_string(),
            "--member-sequence".to_string(),
            "gene_id:ensg1=seq_a".to_string(),
            "--motif".to_string(),
            "SP1".to_string(),
        ];
        let parsed = parse_forwarded_shell_command(&args, 1)
            .expect("parse forwarded collection TFBS scan")
            .expect("collections is a forwarded shell root");
        assert!(matches!(
            parsed,
            ShellCommand::CollectionsRunTfbsScan {
                collection_subject:
                    CollectionSubjectRef::GeneSetResolution { report_id },
                member_bindings,
                motifs,
                ..
            } if report_id == "resolution:promoters"
                && member_bindings.len() == 1
                && motifs == ["SP1"]
        ));
    }

    #[test]
    fn test_parse_forwarded_shell_command_routes_hosts_through_shared_parser() {
        let args = vec![
            "gentle_cli".to_string(),
            "hosts".to_string(),
            "list".to_string(),
            "--catalog".to_string(),
            "assets/host_profiles.json".to_string(),
            "--filter".to_string(),
            "deoR".to_string(),
        ];
        let parsed = parse_forwarded_shell_command(&args, 1).expect("parse forwarded");
        assert!(matches!(
            parsed,
            Some(ShellCommand::HostsList {
                catalog_path,
                filter,
            }) if catalog_path.as_deref() == Some("assets/host_profiles.json")
                && filter.as_deref() == Some("deoR")
        ));
    }

    #[test]
    fn test_parse_forwarded_shell_command_routes_import_pool_through_shared_parser() {
        let args = vec![
            "gentle_cli".to_string(),
            "import-pool".to_string(),
            "demo.pool.gentle.json".to_string(),
            "pref".to_string(),
        ];
        let parsed = parse_forwarded_shell_command(&args, 1).expect("parse forwarded");
        assert!(matches!(parsed, Some(ShellCommand::ImportPool { .. })));
    }

    #[test]
    fn test_parse_forwarded_shell_command_routes_genbank_fetch() {
        let args = vec![
            "gentle_cli".to_string(),
            "genbank".to_string(),
            "fetch".to_string(),
            "AY738222".to_string(),
            "--as-id".to_string(),
            "luc_promega".to_string(),
        ];
        let parsed = parse_forwarded_shell_command(&args, 1).expect("parse forwarded");
        match parsed {
            Some(ShellCommand::GenbankFetch { accession, as_id }) => {
                assert_eq!(accession, "AY738222");
                assert_eq!(as_id.as_deref(), Some("luc_promega"));
            }
            other => panic!("unexpected parsed shell command: {other:?}"),
        }
    }

    #[test]
    fn test_parse_forwarded_shell_command_routes_uniprot_fetch() {
        let args = vec![
            "gentle_cli".to_string(),
            "uniprot".to_string(),
            "fetch".to_string(),
            "P04637".to_string(),
            "--entry-id".to_string(),
            "tp53_human".to_string(),
        ];
        let parsed = parse_forwarded_shell_command(&args, 1).expect("parse forwarded");
        match parsed {
            Some(ShellCommand::UniprotFetch { query, entry_id }) => {
                assert_eq!(query, "P04637");
                assert_eq!(entry_id.as_deref(), Some("tp53_human"));
            }
            other => panic!("unexpected parsed shell command: {other:?}"),
        }
    }

    #[test]
    fn test_parse_forwarded_shell_command_routes_mirna_scan_target() {
        let args = vec![
            "gentle_cli".to_string(),
            "mirna".to_string(),
            "scan-target".to_string(),
            "hsa-miR-96-5p".to_string(),
            "TP73".to_string(),
            "--regions".to_string(),
            "3utr,exon,intron,boundary".to_string(),
            "--seed-classes".to_string(),
            "8mer,7mer-m8,7mer-A1,6mer".to_string(),
            "--format".to_string(),
            "json".to_string(),
        ];
        let parsed = parse_forwarded_shell_command(&args, 1).expect("parse forwarded");
        match parsed.expect("mirna should be shell-forwarded") {
            ShellCommand::MirnaScanTarget {
                mirna,
                target,
                regions,
                seed_classes,
                ..
            } => {
                assert_eq!(mirna, "hsa-miR-96-5p");
                assert_eq!(target, "TP73");
                assert!(regions.len() >= 6);
                assert_eq!(seed_classes.len(), 4);
            }
            other => panic!("unexpected parsed shell command: {other:?}"),
        }
    }

    #[test]
    fn test_parse_forwarded_shell_command_routes_mirna_explain_seed() {
        let args = vec![
            "gentle_cli".to_string(),
            "mirna".to_string(),
            "explain-seed".to_string(),
            "hsa-miR-96-5p".to_string(),
            "--mature-sequence".to_string(),
            "UUUGGCACUAGCACAUUUUUGCU".to_string(),
            "--format".to_string(),
            "json".to_string(),
        ];
        let parsed = parse_forwarded_shell_command(&args, 1).expect("parse forwarded");
        match parsed.expect("mirna should be shell-forwarded") {
            ShellCommand::MirnaExplainSeed {
                mirna,
                mature_sequence,
            } => {
                assert_eq!(mirna, "hsa-miR-96-5p");
                assert_eq!(mature_sequence.as_deref(), Some("UUUGGCACUAGCACAUUUUUGCU"));
            }
            other => panic!("unexpected parsed shell command: {other:?}"),
        }
    }

    #[test]
    fn test_parse_forwarded_shell_command_routes_mirna_catalog_show() {
        let args = vec![
            "gentle_cli".to_string(),
            "mirna".to_string(),
            "catalog-show".to_string(),
            "hsa-miR-96-5p".to_string(),
        ];
        let parsed = parse_forwarded_shell_command(&args, 1).expect("parse forwarded");
        match parsed.expect("mirna should be shell-forwarded") {
            ShellCommand::MirnaCatalogShow { mirna } => {
                assert_eq!(mirna, "hsa-miR-96-5p");
            }
            other => panic!("unexpected parsed shell command: {other:?}"),
        }
    }

    #[test]
    fn test_parse_forwarded_shell_command_routes_ensembl_region_fetch() {
        let args = vec![
            "gentle_cli".to_string(),
            "ensembl-region".to_string(),
            "fetch".to_string(),
            "homo_sapiens".to_string(),
            "17:7668402..7687550:-1".to_string(),
            "--output-id".to_string(),
            "tp53_roi".to_string(),
        ];
        let parsed = parse_forwarded_shell_command(&args, 1).expect("parse forwarded");
        match parsed {
            Some(ShellCommand::EnsemblRegionFetch {
                species,
                chromosome,
                start_1based,
                end_1based,
                strand,
                output_id,
                ..
            }) => {
                assert_eq!(species, "homo_sapiens");
                assert_eq!(chromosome, "17");
                assert_eq!(start_1based, 7668402);
                assert_eq!(end_1based, 7687550);
                assert_eq!(strand, Some('-'));
                assert_eq!(output_id.as_deref(), Some("tp53_roi"));
            }
            other => panic!("unexpected parsed shell command: {other:?}"),
        }
    }

    #[test]
    fn test_parse_forwarded_shell_command_routes_reverse_translate() {
        let args = vec![
            "gentle_cli".to_string(),
            "reverse-translate".to_string(),
            "run".to_string(),
            "prot".to_string(),
            "--output-id".to_string(),
            "prot_coding".to_string(),
            "--speed-profile".to_string(),
            "ecoli".to_string(),
            "--speed-mark".to_string(),
            "slow".to_string(),
        ];
        let parsed = parse_forwarded_shell_command(&args, 1).expect("parse forwarded");
        match parsed {
            Some(ShellCommand::ReverseTranslateRun {
                seq_id,
                output_id,
                speed_profile,
                speed_mark,
                ..
            }) => {
                assert_eq!(seq_id, "prot");
                assert_eq!(output_id.as_deref(), Some("prot_coding"));
                assert_eq!(speed_profile, Some(TranslationSpeedProfile::Ecoli));
                assert_eq!(speed_mark, Some(TranslationSpeedMark::Slow));
            }
            other => panic!("unexpected parsed shell command: {other:?}"),
        }
    }

    #[test]
    fn test_parse_forwarded_shell_command_routes_rna_reads_summarize_gene_support() {
        let args = vec![
            "gentle_cli".to_string(),
            "rna-reads".to_string(),
            "summarize-gene-support".to_string(),
            "tp53_reads".to_string(),
            "--gene".to_string(),
            "TP53".to_string(),
            "--gene".to_string(),
            "TP73".to_string(),
            "--record-indices".to_string(),
            "1,4".to_string(),
            "--complete-rule".to_string(),
            "exact".to_string(),
            "--output".to_string(),
            "tp53_support.json".to_string(),
        ];
        let parsed = parse_forwarded_shell_command(&args, 1).expect("parse forwarded");
        assert!(matches!(
            parsed,
            Some(ShellCommand::RnaReadsSummarizeGeneSupport {
                report_id,
                gene_ids,
                selected_record_indices,
                complete_rule,
                output_path,
            })
                if report_id == "tp53_reads"
                    && gene_ids == vec!["TP53".to_string(), "TP73".to_string()]
                    && selected_record_indices == vec![1, 4]
                    && complete_rule == gentle::engine::RnaReadGeneSupportCompleteRule::Exact
                    && output_path.as_deref() == Some("tp53_support.json")
        ));
    }

    #[test]
    fn test_parse_forwarded_shell_command_routes_rna_reads_inspect_gene_support() {
        let args = vec![
            "gentle_cli".to_string(),
            "rna-reads".to_string(),
            "inspect-gene-support".to_string(),
            "tp53_reads".to_string(),
            "--gene".to_string(),
            "TP53".to_string(),
            "--gene".to_string(),
            "TP73".to_string(),
            "--record-indices".to_string(),
            "1,4".to_string(),
            "--complete-rule".to_string(),
            "strict".to_string(),
            "--cohort".to_string(),
            "rejected".to_string(),
            "--output".to_string(),
            "tp53_support_rows.json".to_string(),
        ];
        let parsed = parse_forwarded_shell_command(&args, 1).expect("parse forwarded");
        assert!(matches!(
            parsed,
            Some(ShellCommand::RnaReadsInspectGeneSupport {
                report_id,
                gene_ids,
                selected_record_indices,
                complete_rule,
                cohort_filter,
                output_path,
            })
                if report_id == "tp53_reads"
                    && gene_ids == vec!["TP53".to_string(), "TP73".to_string()]
                    && selected_record_indices == vec![1, 4]
                    && complete_rule == gentle::engine::RnaReadGeneSupportCompleteRule::Strict
                    && cohort_filter
                        == gentle::engine::RnaReadGeneSupportAuditCohortFilter::Rejected
                    && output_path.as_deref() == Some("tp53_support_rows.json")
        ));
    }

    #[test]
    fn test_parse_forwarded_shell_command_routes_rna_reads_export_sample_sheet() {
        let args = vec![
            "gentle_cli".to_string(),
            "rna-reads".to_string(),
            "export-sample-sheet".to_string(),
            "samples.tsv".to_string(),
            "--seq-id".to_string(),
            "seq_a".to_string(),
            "--report-id".to_string(),
            "tp53_reads".to_string(),
            "--gene".to_string(),
            "TP53".to_string(),
            "--gene".to_string(),
            "TP73".to_string(),
            "--complete-rule".to_string(),
            "strict".to_string(),
            "--append".to_string(),
        ];
        let parsed = parse_forwarded_shell_command(&args, 1).expect("parse forwarded");
        assert!(matches!(
            parsed,
            Some(ShellCommand::RnaReadsExportSampleSheet {
                path,
                seq_id,
                report_ids,
                gene_ids,
                complete_rule,
                append,
            })
                if path == "samples.tsv"
                    && seq_id.as_deref() == Some("seq_a")
                    && report_ids == vec!["tp53_reads".to_string()]
                    && gene_ids == vec!["TP53".to_string(), "TP73".to_string()]
                    && complete_rule == gentle::engine::RnaReadGeneSupportCompleteRule::Strict
                    && append
        ));
    }

    #[test]
    fn test_parse_forwarded_shell_command_routes_cutrun_project() {
        let args = vec![
            "gentle_cli".to_string(),
            "cutrun".to_string(),
            "project".to_string(),
            "toy_slice".to_string(),
            "toy_ctcf".to_string(),
            "--no-signal".to_string(),
            "--clear-existing".to_string(),
            "--catalog".to_string(),
            "assets/cutrun.json".to_string(),
            "--cache-dir".to_string(),
            "data/cutrun".to_string(),
        ];
        let parsed = parse_forwarded_shell_command(&args, 1).expect("parse forwarded");
        assert!(matches!(
            parsed,
            Some(ShellCommand::CutRunProject {
                seq_id,
                dataset_id,
                include_peaks,
                include_signal,
                clear_existing,
                catalog_path,
                cache_dir,
            })
                if seq_id == "toy_slice"
                    && dataset_id == "toy_ctcf"
                    && include_peaks
                    && !include_signal
                    && clear_existing
                    && catalog_path.as_deref() == Some("assets/cutrun.json")
                    && cache_dir.as_deref() == Some("data/cutrun")
        ));
    }

    #[test]
    fn test_parse_forwarded_shell_command_routes_cutrun_interpret() {
        let args = vec![
            "gentle_cli".to_string(),
            "cutrun".to_string(),
            "interpret".to_string(),
            "toy_slice".to_string(),
            "reads_r1.fastq.gz".to_string(),
            "reads_r2.fastq.gz".to_string(),
            "--format".to_string(),
            "fastq".to_string(),
            "--layout".to_string(),
            "paired_end".to_string(),
            "--flank-bp".to_string(),
            "0".to_string(),
            "--report-id".to_string(),
            "toy_cutrun_reads".to_string(),
            "--seed-kmer-len".to_string(),
            "3".to_string(),
            "--min-seed-matches".to_string(),
            "1".to_string(),
            "--max-mismatches".to_string(),
            "0".to_string(),
            "--min-identity".to_string(),
            "1.0".to_string(),
            "--max-fragment-span-bp".to_string(),
            "64".to_string(),
            "--no-deduplicate-fragments".to_string(),
        ];
        let parsed = parse_forwarded_shell_command(&args, 1).expect("parse forwarded");
        assert!(matches!(
            parsed,
            Some(ShellCommand::CutRunInterpret {
                seq_id,
                input_r1_path,
                input_r2_path,
                dataset_id,
                catalog_path,
                cache_dir,
                input_format,
                read_layout,
                roi_flank_bp,
                seed_filter,
                align_config,
                deduplicate_fragments,
                report_id,
                checkpoint_path,
                checkpoint_every_reads,
            })
                if seq_id == "toy_slice"
                    && input_r1_path.as_deref() == Some("reads_r1.fastq.gz")
                    && input_r2_path.as_deref() == Some("reads_r2.fastq.gz")
                    && dataset_id.is_none()
                    && catalog_path.is_none()
                    && cache_dir.is_none()
                    && input_format == gentle::engine::CutRunInputFormat::Fastq
                    && read_layout == gentle::engine::CutRunReadLayout::PairedEnd
                    && roi_flank_bp == 0
                    && seed_filter.kmer_len == 3
                    && seed_filter.min_seed_matches == 1
                    && align_config.max_mismatches == 0
                    && (align_config.min_identity_fraction - 1.0).abs() < f64::EPSILON
                    && align_config.max_fragment_span_bp == 64
                    && !deduplicate_fragments
                    && report_id.as_deref() == Some("toy_cutrun_reads")
                    && checkpoint_path.is_none()
                    && checkpoint_every_reads == 500
        ));
    }

    #[test]
    fn test_parse_forwarded_shell_command_routes_cutrun_interpret_dataset_backed() {
        let args = vec![
            "gentle_cli".to_string(),
            "cutrun".to_string(),
            "interpret".to_string(),
            "toy_slice".to_string(),
            "--dataset".to_string(),
            "toy_ctcf_reads".to_string(),
            "--catalog".to_string(),
            "assets/cutrun.json".to_string(),
            "--cache-dir".to_string(),
            "data/cutrun".to_string(),
            "--report-id".to_string(),
            "toy_cutrun_reads".to_string(),
        ];
        let parsed = parse_forwarded_shell_command(&args, 1).expect("parse forwarded");
        assert!(matches!(
            parsed,
            Some(ShellCommand::CutRunInterpret {
                seq_id,
                input_r1_path,
                input_r2_path,
                dataset_id,
                catalog_path,
                cache_dir,
                report_id,
                ..
            })
                if seq_id == "toy_slice"
                    && input_r1_path.is_none()
                    && input_r2_path.is_none()
                    && dataset_id.as_deref() == Some("toy_ctcf_reads")
                    && catalog_path.as_deref() == Some("assets/cutrun.json")
                    && cache_dir.as_deref() == Some("data/cutrun")
                    && report_id.as_deref() == Some("toy_cutrun_reads")
        ));
    }

    #[test]
    fn test_parse_forwarded_shell_command_routes_cutrun_export_coverage() {
        let args = vec![
            "gentle_cli".to_string(),
            "cutrun".to_string(),
            "export-coverage".to_string(),
            "toy_cutrun_reads".to_string(),
            "coverage.tsv".to_string(),
            "--kind".to_string(),
            "cut_sites".to_string(),
        ];
        let parsed = parse_forwarded_shell_command(&args, 1).expect("parse forwarded");
        assert!(matches!(
            parsed,
            Some(ShellCommand::CutRunExportCoverage {
                report_id,
                path,
                kind,
            })
                if report_id == "toy_cutrun_reads"
                    && path == "coverage.tsv"
                    && kind == gentle::engine::CutRunCoverageKind::CutSites
        ));
    }

    #[test]
    fn test_parse_forwarded_shell_command_routes_cutrun_inspect_regulatory_support() {
        let args = vec![
            "gentle_cli".to_string(),
            "cutrun".to_string(),
            "inspect-regulatory-support".to_string(),
            "toy_slice".to_string(),
            "--dataset".to_string(),
            "toy_ctcf".to_string(),
            "--read-report".to_string(),
            "toy_cutrun_reads".to_string(),
            "--catalog".to_string(),
            "cutrun.json".to_string(),
            "--cache-dir".to_string(),
            "cutrun-cache".to_string(),
            "--promoter-search-start".to_string(),
            "10".to_string(),
            "--promoter-search-end".to_string(),
            "180".to_string(),
            "--neighbor-window-bp".to_string(),
            "42".to_string(),
            "--species-filter".to_string(),
            "human".to_string(),
            "--species-filter".to_string(),
            "mouse".to_string(),
            "--path".to_string(),
            "support.json".to_string(),
        ];
        let parsed = parse_forwarded_shell_command(&args, 1).expect("parse forwarded");
        assert!(matches!(
            parsed,
            Some(ShellCommand::CutRunInspectRegulatorySupport {
                seq_id,
                dataset_ids,
                read_report_ids,
                catalog_path,
                cache_dir,
                promoter_search_start_0based,
                promoter_search_end_0based_exclusive,
                neighbor_window_bp,
                species_filters,
                output_path,
            })
                if seq_id == "toy_slice"
                    && dataset_ids == vec!["toy_ctcf".to_string()]
                    && read_report_ids == vec!["toy_cutrun_reads".to_string()]
                    && catalog_path.as_deref() == Some("cutrun.json")
                    && cache_dir.as_deref() == Some("cutrun-cache")
                    && promoter_search_start_0based == Some(10)
                    && promoter_search_end_0based_exclusive == Some(180)
                    && neighbor_window_bp == 42
                    && species_filters == vec!["human".to_string(), "mouse".to_string()]
                    && output_path.as_deref() == Some("support.json")
        ));
    }

    #[test]
    fn test_forwarded_resources_sync_rebase_dispatch_matches_shared_shell_execution() {
        let td = tempdir().expect("tempdir");
        let input_path = write_demo_rebase_withrefm(td.path());
        let output_path = td.path().join("rebase.json");

        let forwarded_args = vec![
            "gentle_cli".to_string(),
            "resources".to_string(),
            "sync-rebase".to_string(),
            input_path.to_string_lossy().to_string(),
            output_path.to_string_lossy().to_string(),
            "--commercial-only".to_string(),
        ];
        let shared_tokens = forwarded_args[1..].to_vec();

        let (forwarded_changed, forwarded_output, forwarded_state) =
            execute_forwarded_like_cli(ProjectState::default(), forwarded_args);
        let (shared_changed, shared_output, shared_state) =
            execute_shared_shell_tokens(ProjectState::default(), shared_tokens);

        assert_eq!(forwarded_changed, shared_changed);
        let forwarded_report = &forwarded_output["result"]["jaspar_entry_presentation"];
        let shared_report = &shared_output["result"]["jaspar_entry_presentation"];
        assert_eq!(forwarded_report["schema"], shared_report["schema"]);
        assert_eq!(
            forwarded_report["requested_motifs"],
            shared_report["requested_motifs"]
        );
        assert_eq!(
            forwarded_report["resolved_entry_count"],
            shared_report["resolved_entry_count"]
        );
        assert_eq!(
            forwarded_report["random_sequence_length_bp"],
            shared_report["random_sequence_length_bp"]
        );
        assert_eq!(
            forwarded_report["random_seed"],
            shared_report["random_seed"]
        );
        assert_eq!(forwarded_report["rows"], shared_report["rows"]);
        assert_eq!(
            forwarded_output["result"]["messages"],
            shared_output["result"]["messages"]
        );
        assert_eq!(
            forwarded_output["result"]["warnings"],
            shared_output["result"]["warnings"]
        );
        assert_eq!(
            forwarded_state
                .sequences
                .keys()
                .cloned()
                .collect::<std::collections::BTreeSet<_>>(),
            shared_state
                .sequences
                .keys()
                .cloned()
                .collect::<std::collections::BTreeSet<_>>()
        );
    }

    #[test]
    fn test_forwarded_resources_sync_jaspar_dispatch_matches_shared_shell_execution() {
        let _serial = lock_jaspar_tests();
        gentle::tf_motifs::reload();
        let _guard = JasparReloadResetGuard;
        let td = tempdir().expect("tempdir");
        let input_path = write_demo_jaspar_pfm(td.path());
        let output_path = td.path().join("motifs.json");

        let forwarded_args = vec![
            "gentle_cli".to_string(),
            "resources".to_string(),
            "sync-jaspar".to_string(),
            input_path.to_string_lossy().to_string(),
            output_path.to_string_lossy().to_string(),
        ];
        let shared_tokens = forwarded_args[1..].to_vec();

        let (forwarded_changed, forwarded_output, forwarded_state) =
            execute_forwarded_like_cli(ProjectState::default(), forwarded_args);
        let (shared_changed, shared_output, shared_state) =
            execute_shared_shell_tokens(ProjectState::default(), shared_tokens);

        assert_eq!(forwarded_changed, shared_changed);
        let forwarded_report = &forwarded_output["result"]["jaspar_entry_presentation"];
        let shared_report = &shared_output["result"]["jaspar_entry_presentation"];
        assert_eq!(forwarded_report["schema"], shared_report["schema"]);
        assert_eq!(
            forwarded_report["requested_motifs"],
            shared_report["requested_motifs"]
        );
        assert_eq!(
            forwarded_report["resolved_entry_count"],
            shared_report["resolved_entry_count"]
        );
        assert_eq!(
            forwarded_report["random_sequence_length_bp"],
            shared_report["random_sequence_length_bp"]
        );
        assert_eq!(
            forwarded_report["random_seed"],
            shared_report["random_seed"]
        );
        assert_eq!(forwarded_report["rows"], shared_report["rows"]);
        assert_eq!(
            forwarded_output["result"]["messages"],
            shared_output["result"]["messages"]
        );
        assert_eq!(
            forwarded_output["result"]["warnings"],
            shared_output["result"]["warnings"]
        );
        assert_eq!(
            forwarded_state
                .sequences
                .keys()
                .cloned()
                .collect::<std::collections::BTreeSet<_>>(),
            shared_state
                .sequences
                .keys()
                .cloned()
                .collect::<std::collections::BTreeSet<_>>()
        );
    }

    #[test]
    fn test_forwarded_resources_summarize_jaspar_dispatch_matches_shared_shell_execution() {
        let _serial = lock_jaspar_tests();
        gentle::tf_motifs::reload();
        let td = tempdir().expect("tempdir");
        let output_path = td.path().join("jaspar.summary.json");

        let forwarded_args = vec![
            "gentle_cli".to_string(),
            "resources".to_string(),
            "summarize-jaspar".to_string(),
            "--motif".to_string(),
            "SP1".to_string(),
            "--random-length".to_string(),
            "512".to_string(),
            "--seed".to_string(),
            "7".to_string(),
            "--output".to_string(),
            output_path.to_string_lossy().to_string(),
        ];
        let shared_tokens = forwarded_args[1..].to_vec();

        let (forwarded_changed, forwarded_output, forwarded_state) =
            execute_forwarded_like_cli(ProjectState::default(), forwarded_args);
        let (shared_changed, shared_output, shared_state) =
            execute_shared_shell_tokens(ProjectState::default(), shared_tokens);

        assert_eq!(forwarded_changed, shared_changed);
        let forwarded_report = &forwarded_output["result"]["jaspar_entry_presentation"];
        let shared_report = &shared_output["result"]["jaspar_entry_presentation"];
        assert_eq!(forwarded_report["schema"], shared_report["schema"]);
        assert_eq!(
            forwarded_report["requested_motifs"],
            shared_report["requested_motifs"]
        );
        assert_eq!(
            forwarded_report["resolved_entry_count"],
            shared_report["resolved_entry_count"]
        );
        assert_eq!(
            forwarded_report["random_sequence_length_bp"],
            shared_report["random_sequence_length_bp"]
        );
        assert_eq!(
            forwarded_report["random_seed"],
            shared_report["random_seed"]
        );
        assert_eq!(forwarded_report["rows"], shared_report["rows"]);
        assert_eq!(
            forwarded_output["result"]["messages"],
            shared_output["result"]["messages"]
        );
        assert_eq!(
            forwarded_output["result"]["warnings"],
            shared_output["result"]["warnings"]
        );
        assert_eq!(
            forwarded_state
                .sequences
                .keys()
                .cloned()
                .collect::<std::collections::BTreeSet<_>>(),
            shared_state
                .sequences
                .keys()
                .cloned()
                .collect::<std::collections::BTreeSet<_>>()
        );
    }

    #[test]
    fn test_forwarded_resources_benchmark_jaspar_dispatch_matches_shared_shell_execution() {
        let _serial = lock_jaspar_tests();
        gentle::tf_motifs::reload();
        let td = tempdir().expect("tempdir");
        let output_path = td.path().join("jaspar.benchmark.json");

        let forwarded_args = vec![
            "gentle_cli".to_string(),
            "resources".to_string(),
            "benchmark-jaspar".to_string(),
            "--random-length".to_string(),
            "512".to_string(),
            "--seed".to_string(),
            "7".to_string(),
            "--output".to_string(),
            output_path.to_string_lossy().to_string(),
        ];
        let shared_tokens = forwarded_args[1..].to_vec();

        let (forwarded_changed, forwarded_output, forwarded_state) =
            execute_forwarded_like_cli(ProjectState::default(), forwarded_args);
        let (shared_changed, shared_output, shared_state) =
            execute_shared_shell_tokens(ProjectState::default(), shared_tokens);

        assert_eq!(forwarded_changed, shared_changed);
        let forwarded_report = &forwarded_output["result"]["jaspar_registry_benchmark"];
        let shared_report = &shared_output["result"]["jaspar_registry_benchmark"];
        assert_eq!(forwarded_report["schema"], shared_report["schema"]);
        assert_eq!(
            forwarded_report["benchmarked_entry_count"],
            shared_report["benchmarked_entry_count"]
        );
        assert_eq!(
            forwarded_report["random_sequence_length_bp"],
            shared_report["random_sequence_length_bp"]
        );
        assert_eq!(
            forwarded_report["score_family_summaries"],
            shared_report["score_family_summaries"]
        );
        assert_eq!(
            forwarded_state
                .sequences
                .keys()
                .cloned()
                .collect::<std::collections::BTreeSet<_>>(),
            shared_state
                .sequences
                .keys()
                .cloned()
                .collect::<std::collections::BTreeSet<_>>()
        );
    }

    #[test]
    fn test_forwarded_resources_list_jaspar_dispatch_matches_shared_shell_execution() {
        let _serial = lock_jaspar_tests();
        gentle::tf_motifs::reload();
        let td = tempdir().expect("tempdir");
        let output_path = td.path().join("jaspar.catalog.json");

        let forwarded_args = vec![
            "gentle_cli".to_string(),
            "resources".to_string(),
            "list-jaspar".to_string(),
            "--filter".to_string(),
            "SP1".to_string(),
            "--limit".to_string(),
            "10".to_string(),
            "--output".to_string(),
            output_path.to_string_lossy().to_string(),
        ];
        let shared_tokens = forwarded_args[1..].to_vec();

        let (forwarded_changed, forwarded_output, forwarded_state) =
            execute_forwarded_like_cli(ProjectState::default(), forwarded_args);
        let (shared_changed, shared_output, shared_state) =
            execute_shared_shell_tokens(ProjectState::default(), shared_tokens);

        assert_eq!(forwarded_changed, shared_changed);
        let forwarded_report = &forwarded_output["result"]["jaspar_catalog_report"];
        let shared_report = &shared_output["result"]["jaspar_catalog_report"];
        assert_eq!(forwarded_report["schema"], shared_report["schema"]);
        assert_eq!(forwarded_report["filter"], shared_report["filter"]);
        assert_eq!(
            forwarded_report["returned_entry_count"],
            shared_report["returned_entry_count"]
        );
        assert_eq!(forwarded_report["rows"], shared_report["rows"]);
        assert_eq!(
            forwarded_state
                .sequences
                .keys()
                .cloned()
                .collect::<std::collections::BTreeSet<_>>(),
            shared_state
                .sequences
                .keys()
                .cloned()
                .collect::<std::collections::BTreeSet<_>>()
        );
    }

    #[test]
    fn test_forwarded_resources_inspect_jaspar_dispatch_matches_shared_shell_execution() {
        let _serial = lock_jaspar_tests();
        gentle::tf_motifs::reload();
        let td = tempdir().expect("tempdir");
        let output_path = td.path().join("jaspar.expert.json");

        let forwarded_args = vec![
            "gentle_cli".to_string(),
            "resources".to_string(),
            "inspect-jaspar".to_string(),
            "SP1".to_string(),
            "--random-length".to_string(),
            "512".to_string(),
            "--seed".to_string(),
            "7".to_string(),
            "--output".to_string(),
            output_path.to_string_lossy().to_string(),
        ];
        let shared_tokens = forwarded_args[1..].to_vec();

        let (forwarded_changed, forwarded_output, forwarded_state) =
            execute_forwarded_like_cli(ProjectState::default(), forwarded_args);
        let (shared_changed, shared_output, shared_state) =
            execute_shared_shell_tokens(ProjectState::default(), shared_tokens);

        assert_eq!(forwarded_changed, shared_changed);
        let forwarded_report = &forwarded_output["result"]["jaspar_entry_expert_view"];
        let shared_report = &shared_output["result"]["jaspar_entry_expert_view"];
        assert_eq!(forwarded_report["schema"], shared_report["schema"]);
        assert_eq!(forwarded_report["motif_id"], shared_report["motif_id"]);
        assert_eq!(forwarded_report["motif_name"], shared_report["motif_name"]);
        assert_eq!(
            forwarded_report["random_sequence_length_bp"],
            shared_report["random_sequence_length_bp"]
        );
        assert_eq!(
            forwarded_report["random_seed"],
            shared_report["random_seed"]
        );
        assert_eq!(
            forwarded_report["consensus_iupac"],
            shared_report["consensus_iupac"]
        );
        assert_eq!(forwarded_report["columns"], shared_report["columns"]);
        assert_eq!(
            forwarded_report["score_panels"],
            shared_report["score_panels"]
        );
        assert_eq!(
            forwarded_state
                .sequences
                .keys()
                .cloned()
                .collect::<std::collections::BTreeSet<_>>(),
            shared_state
                .sequences
                .keys()
                .cloned()
                .collect::<std::collections::BTreeSet<_>>()
        );
    }

    fn assert_forwarded_services_dispatch_matches_shared_shell_execution(
        forwarded_args: Vec<String>,
    ) {
        // Status, handoff and guide read JASPAR. Keep sync-jaspar's temporary
        // registry replacement/reset outside this entire two-adapter comparison.
        let _serial = lock_jaspar_tests();

        fn normalize_macos_dyld_pid(text: &str) -> Option<String> {
            let mut rest = text;
            let mut normalized = String::new();
            let mut changed = false;
            while let Some(start) = rest.find("dyld[") {
                let after_prefix = &rest[start + "dyld[".len()..];
                let Some(end) = after_prefix.find(']') else {
                    break;
                };
                let pid = &after_prefix[..end];
                if pid.is_empty() || !pid.chars().all(|ch| ch.is_ascii_digit()) {
                    normalized.push_str(&rest[..start + "dyld[".len() + end + 1]);
                    rest = &after_prefix[end + 1..];
                    continue;
                }
                normalized.push_str(&rest[..start]);
                normalized.push_str("dyld[pid]");
                rest = &after_prefix[end + 1..];
                changed = true;
            }
            if !changed {
                return None;
            }
            normalized.push_str(rest);
            Some(normalized)
        }

        fn strip_nondeterministic_service_fields(value: &mut serde_json::Value) {
            match value {
                serde_json::Value::Object(map) => {
                    map.remove("generated_at_unix_ms");
                    map.remove("source");
                    map.remove("sequence_source");
                    map.remove("annotation_source");
                    for value in map.values_mut() {
                        strip_nondeterministic_service_fields(value);
                    }
                }
                serde_json::Value::Array(values) => {
                    for value in values {
                        strip_nondeterministic_service_fields(value);
                    }
                }
                serde_json::Value::String(text) => {
                    if let Some(normalized) = normalize_macos_dyld_pid(text) {
                        *text = normalized;
                    }
                }
                _ => {}
            }
        }

        let shared_tokens = forwarded_args[1..].to_vec();

        let (forwarded_changed, forwarded_output, forwarded_state) =
            execute_forwarded_like_cli(ProjectState::default(), forwarded_args);
        let (shared_changed, shared_output, shared_state) =
            execute_shared_shell_tokens(ProjectState::default(), shared_tokens);
        let mut forwarded_output_stable = forwarded_output;
        let mut shared_output_stable = shared_output;
        strip_nondeterministic_service_fields(&mut forwarded_output_stable);
        strip_nondeterministic_service_fields(&mut shared_output_stable);

        assert_eq!(forwarded_changed, shared_changed);
        assert_eq!(forwarded_output_stable, shared_output_stable);
        assert_eq!(
            forwarded_state
                .sequences
                .keys()
                .cloned()
                .collect::<std::collections::BTreeSet<_>>(),
            shared_state
                .sequences
                .keys()
                .cloned()
                .collect::<std::collections::BTreeSet<_>>()
        );
    }

    #[test]
    fn test_forwarded_services_status_dispatch_matches_shared_shell_execution() {
        assert_forwarded_services_dispatch_matches_shared_shell_execution(vec![
            "gentle_cli".to_string(),
            "services".to_string(),
            "status".to_string(),
        ]);
    }

    #[test]
    fn test_forwarded_services_providers_list_dispatch_matches_shared_shell_execution() {
        assert_forwarded_services_dispatch_matches_shared_shell_execution(vec![
            "gentle_cli".to_string(),
            "services".to_string(),
            "providers".to_string(),
            "list".to_string(),
        ]);
    }

    #[test]
    fn test_forwarded_services_providers_doctor_dispatch_matches_shared_shell_execution() {
        assert_forwarded_services_dispatch_matches_shared_shell_execution(vec![
            "gentle_cli".to_string(),
            "services".to_string(),
            "providers".to_string(),
            "doctor".to_string(),
            "--catalog".to_string(),
            "assets/external_service_providers.json".to_string(),
        ]);
    }

    #[test]
    fn test_forwarded_services_project_preflight_dispatch_matches_shared_shell_execution() {
        let request = serde_json::json!({
            "schema": "gentle.external_service_request.v1",
            "provider": "geneart",
            "service_kind": "cloned_gene",
            "source_target": {
                "kind": "inline_dna",
                "sequence": "ATGGCTTAA"
            },
            "vector_spec": {
                "helper_profile_id": "Plasmid pUC19 (online)"
            },
            "return_spec": {
                "requested_payloads": ["genbank", "quote_metadata"]
            }
        })
        .to_string();
        assert_forwarded_services_dispatch_matches_shared_shell_execution(vec![
            "gentle_cli".to_string(),
            "services".to_string(),
            "project-preflight".to_string(),
            request,
        ]);
    }

    #[test]
    fn test_forwarded_services_project_quote_dispatch_matches_shared_shell_execution() {
        let request = serde_json::json!({
            "schema": "gentle.external_service_request.v1",
            "provider": "geneart",
            "service_kind": "cloned_gene",
            "source_target": {
                "kind": "inline_dna",
                "sequence": "ATGGCTTAA"
            },
            "vector_spec": {
                "helper_profile_id": "Plasmid pUC19 (online)"
            },
            "return_spec": {
                "requested_payloads": ["genbank", "quote_metadata"]
            }
        })
        .to_string();
        assert_forwarded_services_dispatch_matches_shared_shell_execution(vec![
            "gentle_cli".to_string(),
            "services".to_string(),
            "project-quote".to_string(),
            request,
        ]);
    }

    #[test]
    fn test_forwarded_services_handoff_dispatch_matches_shared_shell_execution() {
        assert_forwarded_services_dispatch_matches_shared_shell_execution(vec![
            "gentle_cli".to_string(),
            "services".to_string(),
            "handoff".to_string(),
            "--scope".to_string(),
            "telegram".to_string(),
        ]);
    }

    #[test]
    fn test_forwarded_services_guide_dispatch_matches_shared_shell_execution() {
        assert_forwarded_services_dispatch_matches_shared_shell_execution(vec![
            "gentle_cli".to_string(),
            "services".to_string(),
            "guide".to_string(),
            "--channel".to_string(),
            "telegram".to_string(),
            "--section".to_string(),
            "tfbs".to_string(),
            "--gene".to_string(),
            "TERT".to_string(),
        ]);
    }

    #[test]
    fn test_forwarded_hosts_list_dispatch_matches_shared_shell_execution() {
        let forwarded_args = vec![
            "gentle_cli".to_string(),
            "hosts".to_string(),
            "list".to_string(),
            "--catalog".to_string(),
            "assets/host_profiles.json".to_string(),
            "--filter".to_string(),
            "deoR".to_string(),
        ];
        let shared_tokens = forwarded_args[1..].to_vec();

        let (forwarded_changed, forwarded_output, forwarded_state) =
            execute_forwarded_like_cli(ProjectState::default(), forwarded_args);
        let (shared_changed, shared_output, shared_state) =
            execute_shared_shell_tokens(ProjectState::default(), shared_tokens);

        assert_eq!(forwarded_changed, shared_changed);
        assert_eq!(forwarded_output, shared_output);
        assert_eq!(
            forwarded_state
                .sequences
                .keys()
                .cloned()
                .collect::<std::collections::BTreeSet<_>>(),
            shared_state
                .sequences
                .keys()
                .cloned()
                .collect::<std::collections::BTreeSet<_>>()
        );
    }

    #[test]
    fn test_forwarded_genbank_fetch_dispatch_matches_shared_shell_execution() {
        let _env_lock = TEST_ENV_LOCK.lock().expect("env lock");
        let td = tempdir().expect("tempdir");
        let mock_dir = td.path().join("mock_genbank");
        fs::create_dir_all(&mock_dir).expect("create mock dir");
        fs::copy(
            "test_files/tp73.ncbi.gb",
            mock_dir.join("NC_000001.gbwithparts"),
        )
        .expect("copy mocked genbank payload");
        let efetch_template = format!("file://{}/{{accession}}.{{rettype}}", mock_dir.display());
        let _efetch_env = EnvVarGuard::set("GENTLE_NCBI_EFETCH_URL", &efetch_template);

        let forwarded_args = vec![
            "gentle_cli".to_string(),
            "genbank".to_string(),
            "fetch".to_string(),
            "NC_000001".to_string(),
            "--as-id".to_string(),
            "tp73_fetch".to_string(),
        ];
        let shared_tokens = forwarded_args[1..].to_vec();

        let (forwarded_changed, forwarded_output, forwarded_state) =
            execute_forwarded_like_cli(ProjectState::default(), forwarded_args);
        let (shared_changed, shared_output, shared_state) =
            execute_shared_shell_tokens(ProjectState::default(), shared_tokens);

        assert_eq!(forwarded_changed, shared_changed);
        assert_eq!(forwarded_output, shared_output);
        assert_eq!(
            forwarded_state
                .sequences
                .keys()
                .cloned()
                .collect::<std::collections::BTreeSet<_>>(),
            shared_state
                .sequences
                .keys()
                .cloned()
                .collect::<std::collections::BTreeSet<_>>()
        );
    }

    fn write_dbsnp_test_catalog(
        catalog_path: &Path,
        fasta_path: &Path,
        ann_path: &Path,
        cache_dir: &Path,
    ) {
        fs::write(
            catalog_path,
            json!({
                "ToyGenome": {
                    "description": "toy dbsnp genome",
                    "sequence_local": fasta_path,
                    "annotations_local": ann_path,
                    "cache_dir": cache_dir,
                }
            })
            .to_string(),
        )
        .expect("write catalog");
    }

    #[test]
    fn test_dbsnp_fixture_catalog_preserves_escaped_paths() {
        let td = tempdir().expect("tempdir");
        let catalog_path = td.path().join("catalog.json");
        // Synthetic path strings exercise JSON escaping on every host, without
        // requiring foreign-platform paths to exist or resolve locally.
        for root in [
            r"C:\Users\RUNNER~1\AppData\Local\Temp\toy genome",
            r"\\server\share\toy genome",
            r"\\?\C:\Users\runneradmin\toy genome",
            r#"/tmp/toy "quoted" genome"#,
        ] {
            let fasta_path = Path::new(root).join("toy.fa");
            let ann_path = Path::new(root).join("toy.gtf");
            let cache_dir = Path::new(root).join("cache");
            write_dbsnp_test_catalog(&catalog_path, &fasta_path, &ann_path, &cache_dir);
            let catalog = gentle::genomes::GenomeCatalog::from_json_file(
                catalog_path.to_str().expect("UTF-8 catalog path"),
            )
            .expect("fixture must load through the production catalog parser");
            assert_eq!(catalog.list_genomes(), vec!["ToyGenome".to_string()]);
            let entries: HashMap<String, gentle::genomes::GenomeCatalogEntry> =
                serde_json::from_slice(&fs::read(&catalog_path).expect("read catalog"))
                    .expect("typed catalog entries");
            let entry = &entries["ToyGenome"];
            assert_eq!(entry.sequence_local.as_deref(), fasta_path.to_str());
            assert_eq!(entry.annotations_local.as_deref(), ann_path.to_str());
            assert_eq!(entry.cache_dir.as_deref(), cache_dir.to_str());
        }
    }

    #[inline(never)]
    fn run_forwarded_dbsnp_fetch_dispatch_parity_test() {
        let _env_lock = TEST_ENV_LOCK.lock().expect("env lock");
        let td = tempdir().expect("tempdir");
        let fasta_path = td.path().join("toy.fa");
        let ann_path = td.path().join("toy.gtf");
        let cache_dir = td.path().join("cache");
        let cache_dir_str = cache_dir.to_string_lossy().to_string();
        fs::write(
            &fasta_path,
            ">chr1\nACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGT\n",
        )
        .expect("write fasta");
        fs::write(
            &ann_path,
            "chr1\tsrc\tgene\t1\t60\t.\t+\t.\tgene_id \"GENE1\"; gene_name \"ONE\";\n",
        )
        .expect("write gtf");
        let catalog_path = td.path().join("catalog.json");
        write_dbsnp_test_catalog(&catalog_path, &fasta_path, &ann_path, &cache_dir);
        let catalog_path_str = catalog_path.to_string_lossy().to_string();
        let mock_dir = td.path().join("mock_dbsnp");
        fs::create_dir_all(&mock_dir).expect("create mock dir");
        fs::write(
            mock_dir.join("123.json"),
            r#"{
  "refsnp_id": "123",
  "primary_snapshot_data": {
    "placements_with_allele": [
      {
        "seq_id": "chr1",
        "is_ptlp": true,
        "placement_annot": {
          "seq_id_traits_by_assembly": [
            {
              "assembly_name": "ToyGenome.1",
              "is_top_level": true,
              "is_alt": false,
              "is_patch": false,
              "is_chromosome": true
            }
          ]
        },
        "alleles": [
          {
            "allele": {
              "spdi": {
                "seq_id": "chr1",
                "position": 29,
                "deleted_sequence": "A",
                "inserted_sequence": "G"
              }
            }
          }
        ]
      }
    ]
  }
}
"#,
        )
        .expect("write mock dbsnp payload");
        let refsnp_template = format!("file://{}/{{refsnp_id}}.json", mock_dir.display());
        let _dbsnp_env = EnvVarGuard::set("GENTLE_NCBI_DBSNP_REFSNP_URL", &refsnp_template);

        let mut prep_engine = GentleEngine::new();
        prep_engine
            .apply(Operation::PrepareGenome {
                genome_id: "ToyGenome".to_string(),
                catalog_path: Some(catalog_path_str.clone()),
                cache_dir: Some(cache_dir_str.clone()),
                timeout_seconds: None,
            })
            .expect("prepare ToyGenome");

        let forwarded_args = vec![
            "gentle_cli".to_string(),
            "dbsnp".to_string(),
            "fetch".to_string(),
            "rs123".to_string(),
            "ToyGenome".to_string(),
            "--flank-bp".to_string(),
            "20".to_string(),
            "--output-id".to_string(),
            "rs123_fetch".to_string(),
            "--catalog".to_string(),
            catalog_path_str.clone(),
            "--cache-dir".to_string(),
            cache_dir_str.clone(),
        ];
        let shared_tokens = forwarded_args[1..].to_vec();

        let (forwarded_changed, forwarded_output, forwarded_state) =
            execute_forwarded_like_cli(ProjectState::default(), forwarded_args);
        let (shared_changed, shared_output, shared_state) =
            execute_shared_shell_tokens(ProjectState::default(), shared_tokens);

        assert_eq!(forwarded_changed, shared_changed);
        assert_eq!(forwarded_output, shared_output);
        assert_eq!(
            forwarded_state
                .sequences
                .keys()
                .cloned()
                .collect::<std::collections::BTreeSet<_>>(),
            shared_state
                .sequences
                .keys()
                .cloned()
                .collect::<std::collections::BTreeSet<_>>()
        );
        assert!(forwarded_state.sequences.contains_key("rs123_fetch"));
    }

    #[test]
    fn test_forwarded_dbsnp_fetch_dispatch_matches_shared_shell_execution() {
        run_forwarded_dbsnp_fetch_dispatch_parity_test();
    }

    #[test]
    fn test_forwarded_variant_materialize_allele_dispatch_matches_shared_shell_execution() {
        let mut state = ProjectState::default();
        let mut dna = DNAsequence::from_sequence("ACCGT").expect("sequence");
        dna.features_mut().push(gb_io::seq::Feature {
            kind: "variation".into(),
            location: gb_io::seq::Location::simple_range(2, 3),
            qualifiers: vec![
                ("label".into(), Some("rsDemo".to_string())),
                ("db_xref".into(), Some("dbSNP:rsDemo".to_string())),
                ("vcf_ref".into(), Some("C".to_string())),
                ("vcf_alt".into(), Some("A".to_string())),
            ],
        });
        state.sequences.insert("demo".to_string(), dna);

        let forwarded_args = vec![
            "gentle_cli".to_string(),
            "variant".to_string(),
            "materialize-allele".to_string(),
            "demo".to_string(),
            "--allele".to_string(),
            "alternate".to_string(),
            "--variant".to_string(),
            "rsDemo".to_string(),
            "--output-id".to_string(),
            "demo_alt".to_string(),
        ];
        let shared_tokens = forwarded_args[1..].to_vec();

        let (forwarded_changed, forwarded_output, forwarded_state) =
            execute_forwarded_like_cli(state.clone(), forwarded_args);
        let (shared_changed, shared_output, shared_state) =
            execute_shared_shell_tokens(state, shared_tokens);

        assert_eq!(forwarded_changed, shared_changed);
        assert_eq!(forwarded_output, shared_output);
        assert_eq!(
            forwarded_state
                .sequences
                .get("demo_alt")
                .expect("forwarded demo_alt")
                .get_forward_string(),
            shared_state
                .sequences
                .get("demo_alt")
                .expect("shared demo_alt")
                .get_forward_string()
        );
    }

    #[test]
    fn test_forwarded_import_pool_dispatch_matches_shared_shell_execution() {
        let td = tempdir().expect("tempdir");
        let pool_path = write_demo_pool_json(td.path());

        let forwarded_args = vec![
            "gentle_cli".to_string(),
            "import-pool".to_string(),
            pool_path.to_string_lossy().to_string(),
            "pref".to_string(),
        ];
        let shared_tokens = forwarded_args[1..].to_vec();

        let (forwarded_changed, forwarded_output, forwarded_state) =
            execute_forwarded_like_cli(ProjectState::default(), forwarded_args);
        let (shared_changed, shared_output, shared_state) =
            execute_shared_shell_tokens(ProjectState::default(), shared_tokens);

        assert_eq!(forwarded_changed, shared_changed);
        assert_eq!(forwarded_output, shared_output);
        assert_eq!(
            forwarded_state
                .sequences
                .keys()
                .cloned()
                .collect::<std::collections::BTreeSet<_>>(),
            shared_state
                .sequences
                .keys()
                .cloned()
                .collect::<std::collections::BTreeSet<_>>()
        );
    }

    #[test]
    fn test_forwarded_primers_list_dispatch_matches_shared_shell_execution() {
        let forwarded_args = vec![
            "gentle_cli".to_string(),
            "primers".to_string(),
            "list-reports".to_string(),
        ];
        let shared_tokens = forwarded_args[1..].to_vec();

        let (forwarded_changed, forwarded_output, forwarded_state) =
            execute_forwarded_like_cli(ProjectState::default(), forwarded_args);
        let (shared_changed, shared_output, shared_state) =
            execute_shared_shell_tokens(ProjectState::default(), shared_tokens);

        assert_eq!(forwarded_changed, shared_changed);
        assert_eq!(forwarded_output, shared_output);
        assert_eq!(
            forwarded_state
                .sequences
                .keys()
                .cloned()
                .collect::<std::collections::BTreeSet<_>>(),
            shared_state
                .sequences
                .keys()
                .cloned()
                .collect::<std::collections::BTreeSet<_>>()
        );
    }

    #[test]
    fn test_forwarded_primers_list_qpcr_dispatch_matches_shared_shell_execution() {
        let forwarded_args = vec![
            "gentle_cli".to_string(),
            "primers".to_string(),
            "list-qpcr-reports".to_string(),
        ];
        let shared_tokens = forwarded_args[1..].to_vec();

        let (forwarded_changed, forwarded_output, forwarded_state) =
            execute_forwarded_like_cli(ProjectState::default(), forwarded_args);
        let (shared_changed, shared_output, shared_state) =
            execute_shared_shell_tokens(ProjectState::default(), shared_tokens);

        assert_eq!(forwarded_changed, shared_changed);
        assert_eq!(forwarded_output, shared_output);
        assert_eq!(
            forwarded_state
                .sequences
                .keys()
                .cloned()
                .collect::<std::collections::BTreeSet<_>>(),
            shared_state
                .sequences
                .keys()
                .cloned()
                .collect::<std::collections::BTreeSet<_>>()
        );
    }

    #[test]
    fn test_forwarded_primers_preflight_dispatch_matches_shared_shell_execution() {
        let forwarded_args = vec![
            "gentle_cli".to_string(),
            "primers".to_string(),
            "preflight".to_string(),
            "--backend".to_string(),
            "primer3".to_string(),
            "--primer3-exec".to_string(),
            "__gentle_missing_primer3_for_forwarded_cli_parity_test__".to_string(),
        ];
        let shared_tokens = forwarded_args[1..].to_vec();

        let (forwarded_changed, forwarded_output, forwarded_state) =
            execute_forwarded_like_cli(ProjectState::default(), forwarded_args);
        let (shared_changed, shared_output, shared_state) =
            execute_shared_shell_tokens(ProjectState::default(), shared_tokens);

        assert_eq!(forwarded_changed, shared_changed);
        let mut forwarded_output_normalized = forwarded_output.clone();
        let mut shared_output_normalized = shared_output.clone();
        if let Some(preflight) = forwarded_output_normalized
            .get_mut("preflight")
            .and_then(|value| value.as_object_mut())
        {
            preflight.remove("probe_time_ms");
        }
        if let Some(preflight) = shared_output_normalized
            .get_mut("preflight")
            .and_then(|value| value.as_object_mut())
        {
            preflight.remove("probe_time_ms");
        }
        assert_eq!(forwarded_output_normalized, shared_output_normalized);
        assert_eq!(
            forwarded_output["preflight"]["reachable"].as_bool(),
            Some(false)
        );
        assert_eq!(
            forwarded_state
                .sequences
                .keys()
                .cloned()
                .collect::<std::collections::BTreeSet<_>>(),
            shared_state
                .sequences
                .keys()
                .cloned()
                .collect::<std::collections::BTreeSet<_>>()
        );
    }

    #[test]
    fn test_forwarded_transcript_assay_operation_json_matches_shared_shell_execution() {
        fn strip_generated_at(value: &mut serde_json::Value) {
            match value {
                serde_json::Value::Object(map) => {
                    map.remove("generated_at_unix_ms");
                    for value in map.values_mut() {
                        strip_generated_at(value);
                    }
                }
                serde_json::Value::Array(values) => {
                    for value in values {
                        strip_generated_at(value);
                    }
                }
                _ => {}
            }
        }

        let mut setup = GentleEngine::default();
        setup
            .apply(Operation::LoadFile {
                path:
                    "test_files/fixtures/transcript_assay_panel/patz1/patz1_assay_minus_strand.gb"
                        .to_string(),
                as_id: Some("patz1_transcript_assay_demo".to_string()),
            })
            .expect("load transcript assay fixture");
        let state = setup.state().clone();

        let workflow: serde_json::Value = serde_json::from_str(include_str!(
            "../../docs/examples/workflows/patz1_endpoint_sybr_transcript_assay_panel_offline.json"
        ))
        .expect("parse PATZ1 transcript assay workflow");
        let mut operation = workflow["workflow"]["ops"][2].clone();
        operation["DesignTranscriptAssayPanel"]
            .as_object_mut()
            .expect("endpoint operation payload")
            .remove("path");

        let td = tempdir().expect("tempdir");
        let request_path = td.path().join("endpoint_operation.json");
        fs::write(
            &request_path,
            serde_json::to_vec_pretty(&operation).expect("serialize operation"),
        )
        .expect("write operation request");
        let operand = format!("@{}", request_path.display());
        let forwarded_args = vec![
            "gentle_cli".to_string(),
            "primers".to_string(),
            "design-transcript-assay-panel".to_string(),
            operand,
            "--backend".to_string(),
            "internal".to_string(),
        ];
        let shared_tokens = forwarded_args[1..].to_vec();

        let (forwarded_changed, mut forwarded_output, forwarded_state) =
            execute_forwarded_like_cli(state.clone(), forwarded_args);
        let (shared_changed, mut shared_output, shared_state) =
            execute_shared_shell_tokens(state, shared_tokens);
        strip_generated_at(&mut forwarded_output);
        strip_generated_at(&mut shared_output);

        assert_eq!(forwarded_changed, shared_changed);
        assert_eq!(forwarded_output, shared_output);
        assert_eq!(
            forwarded_output["report"]["assay_kind"].as_str(),
            Some("endpoint_rt_pcr")
        );
        assert_eq!(
            forwarded_output["report"]["objective"].as_str(),
            Some("isoform_end_matrix")
        );
        assert_eq!(
            forwarded_state
                .metadata
                .get("primer_design_reports")
                .is_some(),
            shared_state.metadata.get("primer_design_reports").is_some()
        );
    }

    #[test]
    fn test_forwarded_primers_design_roundtrip_preserves_non_annealing_5prime_tail() {
        let mut state = ProjectState::default();
        state.sequences.insert(
            "tpl".to_string(),
            gentle::dna_sequence::DNAsequence::from_sequence(
                "ACGTTGCATGTCAGTACGATCGTACGTAGCTAGTCGATCGTACGATCGTAGCTAGCATCGATGCTAGCTAGTACGTAGCATCGATCGTAGCTAGCATGCTAGCTAGTCGATCGATCGTACGATCG",
            )
            .expect("sequence"),
        );

        let request = serde_json::to_string(&Operation::DesignPrimerPairs {
            template: "tpl".to_string(),
            roi_start_0based: 40,
            roi_end_0based: 80,
            forward: gentle::engine::PrimerDesignSideConstraint {
                min_length: 20,
                max_length: 20,
                location_0based: Some(5),
                start_0based: None,
                end_0based: None,
                min_tm_c: 40.0,
                max_tm_c: 90.0,
                min_gc_fraction: 0.0,
                max_gc_fraction: 1.0,
                max_anneal_hits: 1000,
                non_annealing_5prime_tail: Some("GAATTC".to_string()),
                ..Default::default()
            },
            reverse: gentle::engine::PrimerDesignSideConstraint {
                min_length: 20,
                max_length: 20,
                location_0based: Some(90),
                start_0based: None,
                end_0based: None,
                min_tm_c: 40.0,
                max_tm_c: 90.0,
                min_gc_fraction: 0.0,
                max_gc_fraction: 1.0,
                max_anneal_hits: 1000,
                non_annealing_5prime_tail: Some("CTCGAG".to_string()),
                ..Default::default()
            },
            min_amplicon_bp: 40,
            max_amplicon_bp: 150,
            pair_constraints: gentle::engine::PrimerDesignPairConstraint::default(),
            max_tm_delta_c: Some(100.0),
            max_pairs: Some(10),
            report_id: Some("tail_roundtrip".to_string()),
        })
        .expect("serialize request");

        let (design_changed, design_output, state) = execute_forwarded_like_cli(
            state,
            vec![
                "gentle_cli".to_string(),
                "primers".to_string(),
                "design".to_string(),
                request,
                "--backend".to_string(),
                "internal".to_string(),
            ],
        );
        assert!(design_changed);
        assert_eq!(
            design_output["report"]["report_id"].as_str(),
            Some("tail_roundtrip")
        );
        assert!(
            design_output["report"]["pair_count"]
                .as_u64()
                .unwrap_or_default()
                >= 1
        );

        let design_first_pair = &design_output["report"]["pairs"][0];
        assert_eq!(
            design_first_pair["forward"]["anneal_length_bp"].as_u64(),
            Some(20)
        );
        assert_eq!(
            design_first_pair["reverse"]["anneal_length_bp"].as_u64(),
            Some(20)
        );
        assert_eq!(
            design_first_pair["forward"]["non_annealing_5prime_tail_bp"].as_u64(),
            Some(6)
        );
        assert_eq!(
            design_first_pair["reverse"]["non_annealing_5prime_tail_bp"].as_u64(),
            Some(6)
        );
        assert!(
            design_first_pair["forward"]["sequence"]
                .as_str()
                .unwrap_or_default()
                .starts_with("GAATTC")
        );
        assert!(
            design_first_pair["reverse"]["sequence"]
                .as_str()
                .unwrap_or_default()
                .starts_with("CTCGAG")
        );

        let (show_changed, shown_output, _state) = execute_forwarded_like_cli(
            state,
            vec![
                "gentle_cli".to_string(),
                "primers".to_string(),
                "show-report".to_string(),
                "tail_roundtrip".to_string(),
            ],
        );
        assert!(!show_changed);
        let shown_first_pair = &shown_output["report"]["pairs"][0];
        assert_eq!(
            shown_first_pair["forward"]["non_annealing_5prime_tail_bp"].as_u64(),
            Some(6)
        );
        assert_eq!(
            shown_first_pair["reverse"]["non_annealing_5prime_tail_bp"].as_u64(),
            Some(6)
        );
        assert!(
            shown_first_pair["forward"]["sequence"]
                .as_str()
                .unwrap_or_default()
                .starts_with("GAATTC")
        );
        assert!(
            shown_first_pair["reverse"]["sequence"]
                .as_str()
                .unwrap_or_default()
                .starts_with("CTCGAG")
        );
    }

    #[test]
    fn test_parse_forwarded_shell_command_routes_macros_template_run() {
        let args = vec![
            "gentle_cli".to_string(),
            "macros".to_string(),
            "template-run".to_string(),
            "clone".to_string(),
            "--bind".to_string(),
            "seq_id=seqA".to_string(),
            "--transactional".to_string(),
        ];
        let parsed = parse_forwarded_shell_command(&args, 1).expect("parse forwarded");
        match parsed {
            Some(ShellCommand::MacrosTemplateRun {
                name,
                bindings,
                transactional,
                validate_only,
            }) => {
                assert_eq!(name, "clone");
                assert_eq!(bindings.get("seq_id").map(String::as_str), Some("seqA"));
                assert!(transactional);
                assert!(!validate_only);
            }
            other => panic!("unexpected parsed shell command: {other:?}"),
        }
    }

    #[test]
    fn test_parse_forwarded_shell_command_routes_macros_template_run_validate_only() {
        let args = vec![
            "gentle_cli".to_string(),
            "macros".to_string(),
            "template-run".to_string(),
            "clone".to_string(),
            "--validate-only".to_string(),
        ];
        let parsed = parse_forwarded_shell_command(&args, 1).expect("parse forwarded");
        match parsed {
            Some(ShellCommand::MacrosTemplateRun { validate_only, .. }) => {
                assert!(validate_only);
            }
            other => panic!("unexpected parsed shell command: {other:?}"),
        }
    }

    #[test]
    fn test_parse_forwarded_shell_command_routes_macros_template_import() {
        let args = vec![
            "gentle_cli".to_string(),
            "macros".to_string(),
            "template-import".to_string(),
            "assets/cloning_patterns.json".to_string(),
        ];
        let parsed = parse_forwarded_shell_command(&args, 1).expect("parse forwarded");
        match parsed {
            Some(ShellCommand::MacrosTemplateImport { path }) => {
                assert_eq!(path, "assets/cloning_patterns.json");
            }
            other => panic!("unexpected parsed shell command: {other:?}"),
        }
    }

    #[test]
    fn test_parse_forwarded_shell_command_routes_routines_list() {
        let args = vec![
            "gentle_cli".to_string(),
            "routines".to_string(),
            "list".to_string(),
            "--family".to_string(),
            "crispr".to_string(),
        ];
        let parsed = parse_forwarded_shell_command(&args, 1).expect("parse forwarded");
        match parsed {
            Some(ShellCommand::RoutinesList { family, .. }) => {
                assert_eq!(family.as_deref(), Some("crispr"));
            }
            other => panic!("unexpected parsed shell command: {other:?}"),
        }
    }

    #[test]
    fn test_parse_forwarded_shell_command_routes_routines_compare() {
        let args = vec![
            "gentle_cli".to_string(),
            "routines".to_string(),
            "compare".to_string(),
            "golden_gate.type_iis_single_insert".to_string(),
            "gibson.two_fragment_overlap_preview".to_string(),
        ];
        let parsed = parse_forwarded_shell_command(&args, 1).expect("parse forwarded");
        match parsed {
            Some(ShellCommand::RoutinesCompare {
                left_routine_id,
                right_routine_id,
                ..
            }) => {
                assert_eq!(left_routine_id, "golden_gate.type_iis_single_insert");
                assert_eq!(right_routine_id, "gibson.two_fragment_overlap_preview");
            }
            other => panic!("unexpected parsed shell command: {other:?}"),
        }
    }

    #[test]
    fn test_parse_forwarded_shell_command_routes_gibson_preview() {
        let args = vec![
            "gentle_cli".to_string(),
            "gibson".to_string(),
            "preview".to_string(),
            "@plan.json".to_string(),
            "--output".to_string(),
            "preview.json".to_string(),
        ];
        let parsed = parse_forwarded_shell_command(&args, 1).expect("parse forwarded");
        match parsed {
            Some(ShellCommand::GibsonPreview {
                request_json,
                output_path,
            }) => {
                assert_eq!(request_json, "@plan.json");
                assert_eq!(output_path.as_deref(), Some("preview.json"));
            }
            other => panic!("unexpected parsed shell command: {other:?}"),
        }
    }

    #[test]
    fn test_parse_forwarded_shell_command_routes_gibson_apply() {
        let args = vec![
            "gentle_cli".to_string(),
            "gibson".to_string(),
            "apply".to_string(),
            "@plan.json".to_string(),
        ];
        let parsed = parse_forwarded_shell_command(&args, 1).expect("parse forwarded");
        match parsed {
            Some(ShellCommand::GibsonApply { request_json }) => {
                assert_eq!(request_json, "@plan.json");
            }
            other => panic!("unexpected parsed shell command: {other:?}"),
        }
    }

    #[test]
    fn test_parse_forwarded_shell_command_routes_cache_inspect() {
        let args = vec![
            "gentle_cli".to_string(),
            "cache".to_string(),
            "inspect".to_string(),
            "--both".to_string(),
            "--cache-dir".to_string(),
            "data/genomes".to_string(),
            "--cache-dir".to_string(),
            "data/helper_genomes".to_string(),
        ];
        let parsed = parse_forwarded_shell_command(&args, 1).expect("parse forwarded");
        match parsed {
            Some(ShellCommand::CacheInspect { scope, cache_dirs }) => {
                assert_eq!(scope.label(), "both");
                assert_eq!(cache_dirs.len(), 2);
            }
            other => panic!("unexpected parsed shell command: {other:?}"),
        }
    }

    #[test]
    fn test_parse_forwarded_shell_command_routes_cache_clear() {
        let args = vec![
            "gentle_cli".to_string(),
            "cache".to_string(),
            "clear".to_string(),
            "derived-indexes-only".to_string(),
            "--helpers".to_string(),
            "--cache-dir".to_string(),
            "data/helper_genomes".to_string(),
            "--prepared-id".to_string(),
            "localproject".to_string(),
        ];
        let parsed = parse_forwarded_shell_command(&args, 1).expect("parse forwarded");
        match parsed {
            Some(ShellCommand::CacheClear {
                mode,
                scope,
                cache_dirs,
                prepared_ids,
                prepared_paths,
                ..
            }) => {
                assert_eq!(
                    mode,
                    gentle::genomes::PreparedCacheCleanupMode::DerivedIndexesOnly
                );
                assert_eq!(scope.label(), "helpers");
                assert_eq!(cache_dirs, vec!["data/helper_genomes".to_string()]);
                assert_eq!(prepared_ids, vec!["localproject".to_string()]);
                assert!(prepared_paths.is_empty());
            }
            other => panic!("unexpected parsed shell command: {other:?}"),
        }
    }

    #[test]
    fn test_parse_forwarded_shell_command_routes_cache_clear_with_prepared_path() {
        let args = vec![
            "gentle_cli".to_string(),
            "cache".to_string(),
            "clear".to_string(),
            "selected-prepared".to_string(),
            "--references".to_string(),
            "--cache-dir".to_string(),
            "data/genomes".to_string(),
            "--prepared-path".to_string(),
            "data/genomes/localproject".to_string(),
        ];
        let parsed = parse_forwarded_shell_command(&args, 1).expect("parse forwarded");
        match parsed {
            Some(ShellCommand::CacheClear {
                mode,
                scope,
                cache_dirs,
                prepared_ids,
                prepared_paths,
                ..
            }) => {
                assert_eq!(
                    mode,
                    gentle::genomes::PreparedCacheCleanupMode::SelectedPreparedInstalls
                );
                assert_eq!(scope.label(), "references");
                assert_eq!(cache_dirs, vec!["data/genomes".to_string()]);
                assert!(prepared_ids.is_empty());
                assert_eq!(
                    prepared_paths,
                    vec!["data/genomes/localproject".to_string()]
                );
            }
            other => panic!("unexpected parsed shell command: {other:?}"),
        }
    }

    #[test]
    fn test_parse_forwarded_shell_command_non_forwarded_returns_none() {
        let args = vec!["gentle_cli".to_string(), "state-summary".to_string()];
        let parsed = parse_forwarded_shell_command(&args, 1).expect("parse forwarded");
        assert!(parsed.is_none());
    }

    #[test]
    fn test_parse_forwarded_shell_command_doctor_is_direct() {
        let args = vec![
            "gentle_cli".to_string(),
            "doctor".to_string(),
            "--agent".to_string(),
        ];
        let parsed = parse_forwarded_shell_command(&args, 1).expect("parse forwarded");
        assert!(parsed.is_none());
    }
}
