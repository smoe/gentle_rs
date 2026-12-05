//! Lua adapter wrappers over shared engine contracts.

use crate::dna_sequence::{self, DNAsequence};
use crate::engine::{
    Engine, FeatureExpertTarget, GenomeAnchorSide, GenomeAnnotationScope, GenomeGeneExtractMode,
    GentleEngine, LifecycleRequest, Operation, ProjectState, Workflow,
};
use crate::engine_shell::{ShellCommand, execute_shell_command};
use crate::enzymes::active_restriction_enzymes;
use crate::methylation_sites::MethylationMode;
use crate::resource_sync;
use gentle_protocol::{EngineError, ErrorCode};
use mlua::prelude::*;
use mlua::{Error, Value};
use mlua::{IntoLuaMulti, Lua, MultiValue, Result as LuaResult};
use serde::Serialize;
use serde_json::json;

#[derive(Clone, Debug, Default)]
pub struct LuaInterface {
    lua: Lua,
}

#[derive(Serialize)]
struct ShellUtilityResponse {
    state: ProjectState,
    state_changed: bool,
    output: serde_json::Value,
}

impl LuaInterface {
    pub fn new() -> Self {
        Self { lua: Lua::new() }
    }

    pub fn lua(&self) -> &Lua {
        &self.lua
    }

    pub fn load_dna(path: &str) -> LuaResult<DNAsequence> {
        let mut dna = dna_sequence::load_from_file(path)
            .map_err(|e| LuaError::RuntimeError(e.to_string()))?;

        // Add default enzymes and stuff
        *dna.restriction_enzymes_mut() = active_restriction_enzymes();
        dna.set_max_restriction_enzyme_sites(None);
        dna.set_methylation_mode(MethylationMode::both());
        dna.update_computed_features();
        Ok(dna)
    }

    fn err(s: &str) -> Error {
        Error::RuntimeError(s.to_string())
    }

    fn engine_err(source: EngineError) -> Error {
        Self::adapter_err(source.code, "Lua adapter command failed", source)
    }

    fn adapter_err(code: ErrorCode, message: &str, source: impl std::fmt::Display) -> Error {
        let error = EngineError::new(code, message).with_cause(source);
        let payload = serde_json::to_string(&error).unwrap_or_else(|_| error.to_string());
        Error::RuntimeError(payload)
    }

    fn sync_report_from_shell_output(
        output: serde_json::Value,
        context: &str,
    ) -> LuaResult<resource_sync::SyncReport> {
        let Some(report_value) = output.get("report").cloned() else {
            return Err(Self::err(&format!(
                "{context}: missing 'report' field in shell output"
            )));
        };
        serde_json::from_value(report_value)
            .map_err(|e| Self::err(&format!("{context}: invalid sync report output: {e}")))
    }

    pub fn help_main() {
        println!("Interactive Lua Shell (type 'exit' to quit)");
        println!("Available Rust functions:");
        println!("  - load_dna(filename): Loads a DNA sequence from a file");
        println!("  - write_gb(seq, filename): Writes a DNA sequence to a GenBank file");
        println!("  - load_project(filename): Loads a GENtle project JSON");
        println!("  - save_project(state, filename): Saves a GENtle project JSON");
        println!("  - capabilities(): Returns engine capabilities");
        println!("  - state_summary(project): Returns sequence/container summary");
        println!("  - inspect_dna_ladders([name_filter]): Returns built-in DNA ladder catalog");
        println!("  - export_dna_ladders(output_json, [name_filter]): Writes ladder catalog JSON");
        println!("  - inspect_rna_ladders([name_filter]): Returns built-in RNA ladder catalog");
        println!(
            "  - export_rna_ladders(output_json, [name_filter]): Writes RNA ladder catalog JSON"
        );
        println!(
            "  - apply_operation(project, op): Applies an operation (Lua table or JSON string)"
        );
        println!("  - set_parameter(project, name, value): Helper for Operation::SetParameter");
        println!(
            "  - primers_preflight(project, [backend], [primer3_executable]): Probes Primer3 through the shared shell without changing project settings"
        );
        println!(
            "  - protein_expression_handoff(project, [options]): Returns the shared read-only expression draft; never submits or contacts providers"
        );
        println!(
            "  - set_vcf_display_filter(project, opts): Convenience helper for VCF display criteria updates"
        );
        println!("  - apply_workflow(project, wf): Applies a workflow (Lua table or JSON string)");
        println!(
            "  - inspect_feature_expert(project, seq_id, target): Returns TFBS/restriction expert JSON (target table or JSON string)"
        );
        println!(
            "  - render_feature_expert_svg(project, seq_id, target, output_svg): Writes expert-view SVG via shared engine operation"
        );
        println!(
            "  - render_dotplot_svg(project, seq_id, dotplot_id, output_svg, [flex_track_id], [display_density_threshold], [display_intensity_gain]): Writes dotplot SVG via shared engine operation"
        );
        println!("  - list_reference_genomes([catalog_path]): Lists catalog genome names");
        println!(
            "  - list_reference_catalog_entries([catalog_path], [filter]): Lists structured reference catalog entries"
        );
        println!(
            "  - list_helper_catalog_entries([catalog_path], [filter]): Lists structured helper catalog entries"
        );
        println!(
            "  - list_helper_semantics_vocabulary([vocabulary_path], [filter]): Lists resolved helper semantics vocabulary terms"
        );
        println!(
            "  - list_host_profile_catalog_entries([catalog_path], [filter]): Lists structured host-profile catalog entries"
        );
        println!(
            "  - list_ensembl_installable_genomes([collection], [filter]): Lists Ensembl species directories that currently appear installable"
        );
        println!(
            "  - list_construct_reasoning_graphs(project, [seq_id]): Lists stored construct-reasoning graphs plus summary rows"
        );
        println!(
            "  - show_construct_reasoning_graph(project, graph_id): Shows one construct-reasoning graph plus compact summary details"
        );
        println!(
            "  - list_construct_reasoning_inspection_actions(project, graph_id, [fact_id], [annotation_id], [summary_id]): Lists recommended construct-reasoning inspection actions"
        );
        println!(
            "  - run_construct_reasoning_inspection_action(project, graph_id, action_id, [word_size], [step_bp], [max_mismatches], [tile_bp], [dotplot_id], [render_svg_path]): Runs a recommended inspection action and stores the resulting view"
        );
        println!(
            "  - set_construct_reasoning_annotation_status(project, graph_id, annotation_id, status): Updates one stored annotation-candidate review status"
        );
        println!(
            "  - write_back_construct_reasoning_annotation(project, graph_id, annotation_id): Writes one accepted generated annotation candidate back as a sequence feature"
        );
        println!(
            "  - list_agent_systems([catalog_path]): Lists external/internal AI systems from agent catalog"
        );
        println!(
            "  - ask_agent_system(project_or_nil, system_id, prompt, [catalog_path], [allow_auto_exec], [execute_all], [execute_indices], [include_state_summary]): Asks one configured AI system"
        );
        println!(
            "  - plan_agent_system(project_or_nil, system_id, prompt, [catalog_path], [include_state_summary], [max_candidates], [allow_mutating_candidates]): Compiles prose into a typed agent plan"
        );
        println!(
            "  - execute_agent_plan(project_or_nil, plan_json_or_table, candidate_id, [confirm]): Executes one stored agent-plan candidate"
        );
        println!(
            "  - is_reference_genome_prepared(genome_id, [catalog_path], [cache_dir]): Prepared check"
        );
        println!(
            "  - list_reference_genome_genes(genome_id, [catalog_path], [cache_dir]): Lists indexed genes"
        );
        println!(
            "  - blast_reference_genome(genome_id, query_sequence, [max_hits], [task], [catalog_path], [cache_dir], [options_json]): BLAST query against prepared genome"
        );
        println!(
            "  - blast_helper_genome(helper_id, query_sequence, [max_hits], [task], [catalog_path], [cache_dir], [options_json]): BLAST query against helper catalog genome"
        );
        println!(
            "  - prepare_genome(project, genome_id, [catalog_path], [cache_dir]): Engine op helper"
        );
        println!(
            "  - extract_genome_region(project, genome_id, chr, start, end, [output_id], [catalog_path], [cache_dir], [annotation_scope], [max_annotation_features]): Engine op helper"
        );
        println!(
            "  - extract_genome_gene(project, genome_id, gene_query, [occurrence], [output_id], [catalog_path], [cache_dir], [annotation_scope], [max_annotation_features], [extract_mode], [promoter_upstream_bp]): Engine op helper"
        );
        println!(
            "  - extend_genome_anchor(project, seq_id, side_5p_or_3p, length_bp, [output_id], [catalog_path], [cache_dir]): Engine op helper"
        );
        println!(
            "  - import_genome_bed_track(project, seq_id, path, [track_name], [min_score], [max_score], [clear_existing]): BED/BED.GZ overlay helper"
        );
        println!(
            "  - import_genome_bigwig_track(project, seq_id, path, [track_name], [min_score], [max_score], [clear_existing]): BigWig overlay helper"
        );
        println!(
            "  - import_genome_vcf_track(project, seq_id, path, [track_name], [min_score], [max_score], [clear_existing]): VCF/VCF.GZ variant overlay helper"
        );
        println!(
            "  - render_pool_gel_svg(project, ids_csv, output_svg, [ladders_csv]): Engine op helper"
        );
        println!(
            "  - import_pool(project, input_pool_json, [prefix]): Shared adapter helper (returns updated state + report)"
        );
        println!("  - sync_rebase(input, [output], [commercial_only]): Sync REBASE data");
        println!("  - sync_jaspar(input, [output]): Sync JASPAR motif data");
        println!(
            "A sequence has the following properties:\n- seq.restriction_enzymes\n- seq.restriction_enzyme_sites\n- seq.open_reading_frames\n- seq.methylation_sites"
        );
    }

    fn write_gb(seq: DNAsequence, filename: String) -> LuaResult<bool> {
        // lua.to_value(seq.restriction_enzyme_sites())
        seq.write_genbank_file(&filename)
            .map_err(|e| Self::err(&format!("{}", e)))?;
        Ok(true)
    }

    fn sync_rebase(
        input: String,
        output: Option<String>,
        commercial_only: Option<bool>,
    ) -> LuaResult<resource_sync::SyncReport> {
        let mut engine = GentleEngine::from_state(ProjectState::default());
        let output = output
            .as_deref()
            .map(str::trim)
            .filter(|s| !s.is_empty())
            .map(str::to_string);
        let command = ShellCommand::ResourcesSyncRebase {
            input,
            output,
            commercial_only: commercial_only.unwrap_or(false),
        };
        let run = execute_shell_command(&mut engine, &command)
            .map_err(|e| Self::err(&format!("resources sync-rebase failed: {e}")))?;
        Self::sync_report_from_shell_output(run.output, "resources sync-rebase")
    }

    fn sync_jaspar(input: String, output: Option<String>) -> LuaResult<resource_sync::SyncReport> {
        let mut engine = GentleEngine::from_state(ProjectState::default());
        let output = output
            .as_deref()
            .map(str::trim)
            .filter(|s| !s.is_empty())
            .map(str::to_string);
        let command = ShellCommand::ResourcesSyncJaspar { input, output };
        let run = execute_shell_command(&mut engine, &command)
            .map_err(|e| Self::err(&format!("resources sync-jaspar failed: {e}")))?;
        Self::sync_report_from_shell_output(run.output, "resources sync-jaspar")
    }

    fn import_pool(
        state: ProjectState,
        input: String,
        prefix: Option<String>,
    ) -> LuaResult<ShellUtilityResponse> {
        let mut engine = GentleEngine::from_state(state);
        let command = ShellCommand::ImportPool {
            input,
            prefix: prefix
                .as_deref()
                .map(str::trim)
                .filter(|v| !v.is_empty())
                .unwrap_or("pool")
                .to_string(),
        };
        let run = execute_shell_command(&mut engine, &command)
            .map_err(|e| Self::err(&format!("import-pool failed: {e}")))?;
        Ok(ShellUtilityResponse {
            state: engine.state().clone(),
            state_changed: run.state_changed,
            output: run.output,
        })
    }

    fn list_reference_genomes(catalog_path: Option<String>) -> LuaResult<Vec<String>> {
        let catalog_path = catalog_path
            .as_deref()
            .map(str::trim)
            .filter(|v| !v.is_empty());
        GentleEngine::list_reference_genomes(catalog_path).map_err(Self::engine_err)
    }

    fn list_reference_catalog_entries(
        catalog_path: Option<String>,
        filter: Option<String>,
    ) -> LuaResult<Vec<crate::genomes::GenomeCatalogListEntry>> {
        let catalog_path = catalog_path
            .as_deref()
            .map(str::trim)
            .filter(|v| !v.is_empty());
        let filter = filter.as_deref().map(str::trim).filter(|v| !v.is_empty());
        GentleEngine::list_reference_catalog_entries(catalog_path, filter).map_err(Self::engine_err)
    }

    fn list_helper_catalog_entries(
        catalog_path: Option<String>,
        filter: Option<String>,
    ) -> LuaResult<Vec<crate::genomes::GenomeCatalogListEntry>> {
        let catalog_path = catalog_path
            .as_deref()
            .map(str::trim)
            .filter(|v| !v.is_empty());
        let filter = filter.as_deref().map(str::trim).filter(|v| !v.is_empty());
        GentleEngine::list_helper_catalog_entries(catalog_path, filter).map_err(Self::engine_err)
    }

    fn list_helper_semantics_vocabulary(
        vocabulary_path: Option<String>,
        filter: Option<String>,
    ) -> LuaResult<Vec<crate::genomes::HelperConstructVocabularyTerm>> {
        let vocabulary_path = vocabulary_path
            .as_deref()
            .map(str::trim)
            .filter(|v| !v.is_empty());
        let filter = filter.as_deref().map(str::trim).filter(|v| !v.is_empty());
        GentleEngine::list_helper_semantics_vocabulary_terms(vocabulary_path, filter)
            .map_err(Self::engine_err)
    }

    fn list_host_profile_catalog_entries(
        catalog_path: Option<String>,
        filter: Option<String>,
    ) -> LuaResult<Vec<crate::engine::HostProfileRecord>> {
        let catalog_path = catalog_path
            .as_deref()
            .map(str::trim)
            .filter(|v| !v.is_empty());
        let filter = filter.as_deref().map(str::trim).filter(|v| !v.is_empty());
        GentleEngine::list_host_profile_catalog_entries(catalog_path, filter)
            .map_err(Self::engine_err)
    }

    fn list_ensembl_installable_genomes(
        collection: Option<String>,
        filter: Option<String>,
    ) -> LuaResult<crate::genomes::EnsemblInstallableGenomeCatalog> {
        let collection = collection
            .as_deref()
            .map(str::trim)
            .filter(|v| !v.is_empty());
        let filter = filter.as_deref().map(str::trim).filter(|v| !v.is_empty());
        GentleEngine::discover_ensembl_installable_genomes(collection, filter)
            .map_err(|e| Self::err(&e.to_string()))
    }

    fn primers_preflight(
        state: ProjectState,
        backend: Option<String>,
        primer3_executable: Option<String>,
    ) -> LuaResult<serde_json::Value> {
        let mut tokens = vec!["primers".to_string(), "preflight".to_string()];
        for (flag, value) in [
            ("--backend", backend),
            ("--primer3-exec", primer3_executable),
        ] {
            if let Some(value) = value.as_deref().map(str::trim).filter(|s| !s.is_empty()) {
                tokens.extend([flag.to_string(), value.to_string()]);
            }
        }
        let command = crate::engine_shell::parse_shell_tokens(&tokens)
            .map_err(|e| Self::err(&format!("Invalid primers preflight arguments: {e}")))?;
        let mut engine = GentleEngine::from_state(state);
        let run = execute_shell_command(&mut engine, &command)
            .map_err(|e| Self::err(&format!("primers preflight failed: {e}")))?;
        Ok(run.output)
    }

    fn list_construct_reasoning_graphs(
        state: ProjectState,
        seq_id: Option<String>,
    ) -> LuaResult<serde_json::Value> {
        let mut engine = GentleEngine::from_state(state);
        let command = ShellCommand::ConstructReasoningListGraphs {
            seq_id: seq_id
                .as_deref()
                .map(str::trim)
                .filter(|v| !v.is_empty())
                .map(str::to_string),
        };
        let run = execute_shell_command(&mut engine, &command)
            .map_err(|e| Self::err(&format!("construct-reasoning list-graphs failed: {e}")))?;
        Ok(run.output)
    }

    fn show_construct_reasoning_graph(
        state: ProjectState,
        graph_id: String,
    ) -> LuaResult<serde_json::Value> {
        let mut engine = GentleEngine::from_state(state);
        let command = ShellCommand::ConstructReasoningShowGraph { graph_id };
        let run = execute_shell_command(&mut engine, &command)
            .map_err(|e| Self::err(&format!("construct-reasoning show-graph failed: {e}")))?;
        Ok(run.output)
    }

    fn list_construct_reasoning_inspection_actions(
        state: ProjectState,
        graph_id: String,
        fact_id: Option<String>,
        annotation_id: Option<String>,
        summary_id: Option<String>,
    ) -> LuaResult<serde_json::Value> {
        let mut engine = GentleEngine::from_state(state);
        let command = ShellCommand::ConstructReasoningListInspectionActions {
            graph_id: graph_id.trim().to_string(),
            fact_id: fact_id
                .as_deref()
                .map(str::trim)
                .filter(|v| !v.is_empty())
                .map(str::to_string),
            annotation_id: annotation_id
                .as_deref()
                .map(str::trim)
                .filter(|v| !v.is_empty())
                .map(str::to_string),
            candidate_id: None,
            evidence_id: None,
            seq_id: None,
            action_kind: None,
            summary_id: summary_id
                .as_deref()
                .map(str::trim)
                .filter(|v| !v.is_empty())
                .map(str::to_string),
        };
        let run = execute_shell_command(&mut engine, &command).map_err(|e| {
            Self::err(&format!(
                "construct-reasoning list-inspection-actions failed: {e}"
            ))
        })?;
        Ok(run.output)
    }

    #[allow(clippy::too_many_arguments)]
    fn run_construct_reasoning_inspection_action(
        state: ProjectState,
        graph_id: String,
        action_id: String,
        word_size: Option<usize>,
        step_bp: Option<usize>,
        max_mismatches: Option<usize>,
        tile_bp: Option<usize>,
        dotplot_id: Option<String>,
        render_svg_path: Option<String>,
    ) -> LuaResult<ShellUtilityResponse> {
        let mut engine = GentleEngine::from_state(state);
        let command = ShellCommand::ConstructReasoningRunInspectionAction {
            graph_id: graph_id.trim().to_string(),
            action_id: action_id.trim().to_string(),
            word_size: word_size.unwrap_or(12),
            step_bp: step_bp.unwrap_or(2),
            max_mismatches: max_mismatches.unwrap_or(0),
            tile_bp,
            dotplot_id: dotplot_id
                .as_deref()
                .map(str::trim)
                .filter(|v| !v.is_empty())
                .map(str::to_string),
            render_svg_path: render_svg_path
                .as_deref()
                .map(str::trim)
                .filter(|v| !v.is_empty())
                .map(str::to_string),
        };
        let run = execute_shell_command(&mut engine, &command).map_err(|e| {
            Self::err(&format!(
                "construct-reasoning run-inspection-action failed: {e}"
            ))
        })?;
        Ok(ShellUtilityResponse {
            state: engine.state().clone(),
            state_changed: run.state_changed,
            output: run.output,
        })
    }

    fn set_construct_reasoning_annotation_status(
        state: ProjectState,
        graph_id: String,
        annotation_id: String,
        editable_status: String,
    ) -> LuaResult<ShellUtilityResponse> {
        let editable_status = match editable_status.trim().to_ascii_lowercase().as_str() {
            "draft" => crate::engine::EditableStatus::Draft,
            "accepted" => crate::engine::EditableStatus::Accepted,
            "rejected" => crate::engine::EditableStatus::Rejected,
            "locked" => crate::engine::EditableStatus::Locked,
            other => {
                return Err(Self::err(&format!(
                    "Unsupported construct-reasoning annotation status '{other}' (expected draft|accepted|rejected|locked)"
                )));
            }
        };
        let mut engine = GentleEngine::from_state(state);
        let command = ShellCommand::ConstructReasoningSetAnnotationStatus {
            graph_id,
            annotation_id,
            editable_status,
        };
        let run = execute_shell_command(&mut engine, &command).map_err(|e| {
            Self::err(&format!(
                "construct-reasoning set-annotation-status failed: {e}"
            ))
        })?;
        Ok(ShellUtilityResponse {
            state: engine.state().clone(),
            state_changed: run.state_changed,
            output: run.output,
        })
    }

    fn write_back_construct_reasoning_annotation(
        state: ProjectState,
        graph_id: String,
        annotation_id: String,
    ) -> LuaResult<ShellUtilityResponse> {
        let mut engine = GentleEngine::from_state(state);
        let command = ShellCommand::ConstructReasoningWriteAnnotation {
            graph_id,
            annotation_id,
        };
        let run = execute_shell_command(&mut engine, &command)
            .map_err(|e| Self::err(&format!("construct-reasoning write-annotation failed: {e}")))?;
        Ok(ShellUtilityResponse {
            state: engine.state().clone(),
            state_changed: run.state_changed,
            output: run.output,
        })
    }

    fn list_agent_systems(catalog_path: Option<String>) -> LuaResult<serde_json::Value> {
        let mut engine = GentleEngine::from_state(ProjectState::default());
        let command = ShellCommand::AgentsList {
            catalog_path: catalog_path
                .as_deref()
                .map(str::trim)
                .filter(|v| !v.is_empty())
                .map(str::to_string),
        };
        let run = execute_shell_command(&mut engine, &command)
            .map_err(|e| Self::err(&format!("agents list failed: {e}")))?;
        Ok(run.output)
    }

    #[allow(clippy::too_many_arguments)]
    fn ask_agent_system(
        state: Option<ProjectState>,
        system_id: String,
        prompt: String,
        catalog_path: Option<String>,
        allow_auto_exec: Option<bool>,
        execute_all: Option<bool>,
        execute_indices: Option<Vec<usize>>,
        include_state_summary: Option<bool>,
    ) -> LuaResult<ShellUtilityResponse> {
        let mut engine = GentleEngine::from_state(state.unwrap_or_default());
        let command = ShellCommand::AgentsAsk {
            system_id,
            prompt,
            catalog_path: catalog_path
                .as_deref()
                .map(str::trim)
                .filter(|v| !v.is_empty())
                .map(str::to_string),
            base_url_override: None,
            model_override: None,
            timeout_seconds: None,
            connect_timeout_seconds: None,
            read_timeout_seconds: None,
            max_retries: None,
            max_response_bytes: None,
            include_state_summary: include_state_summary.unwrap_or(true),
            allow_auto_exec: allow_auto_exec.unwrap_or(false),
            allow_web_research: false,
            execute_all: execute_all.unwrap_or(false),
            execute_indices: execute_indices.unwrap_or_default(),
        };
        let run = execute_shell_command(&mut engine, &command)
            .map_err(|e| Self::err(&format!("agents ask failed: {e}")))?;
        Ok(ShellUtilityResponse {
            state: engine.state().clone(),
            state_changed: run.state_changed,
            output: run.output,
        })
    }

    fn plan_agent_system(
        state: Option<ProjectState>,
        system_id: String,
        prompt: String,
        catalog_path: Option<String>,
        include_state_summary: Option<bool>,
        max_candidates: Option<usize>,
        allow_mutating_candidates: Option<bool>,
    ) -> LuaResult<serde_json::Value> {
        let mut engine = GentleEngine::from_state(state.unwrap_or_default());
        let command = ShellCommand::AgentsPlan {
            system_id,
            prompt,
            catalog_path: catalog_path
                .as_deref()
                .map(str::trim)
                .filter(|v| !v.is_empty())
                .map(str::to_string),
            base_url_override: None,
            model_override: None,
            timeout_seconds: None,
            connect_timeout_seconds: None,
            read_timeout_seconds: None,
            max_retries: None,
            max_response_bytes: None,
            include_state_summary: include_state_summary.unwrap_or(true),
            max_candidates,
            allow_mutating_candidates: allow_mutating_candidates.unwrap_or(false),
        };
        let run = execute_shell_command(&mut engine, &command)
            .map_err(|e| Self::err(&format!("agents plan failed: {e}")))?;
        Ok(run.output)
    }

    fn execute_agent_plan(
        state: Option<ProjectState>,
        plan_input: String,
        candidate_id: String,
        confirm: Option<bool>,
    ) -> LuaResult<ShellUtilityResponse> {
        let mut engine = GentleEngine::from_state(state.unwrap_or_default());
        let command = ShellCommand::AgentsExecutePlan {
            plan_input,
            candidate_id,
            confirm: confirm.unwrap_or(false),
        };
        let run = execute_shell_command(&mut engine, &command)
            .map_err(|e| Self::err(&format!("agents execute-plan failed: {e}")))?;
        Ok(ShellUtilityResponse {
            state: engine.state().clone(),
            state_changed: run.state_changed,
            output: run.output,
        })
    }

    fn protein_expression_handoff(
        lua: &Lua,
        project: Value,
        options: Value,
    ) -> LuaResult<serde_json::Value> {
        let invalid =
            |cause| Self::adapter_err(ErrorCode::InvalidInput, "Lua adapter command failed", cause);
        if matches!(project, Value::Nil) || project == Value::NULL {
            return Err(invalid(
                "protein_expression_handoff requires a project".to_string(),
            ));
        }
        let state: ProjectState = lua
            .from_value(project)
            .map_err(|error| invalid(format!("Invalid project value: {error}")))?;
        let is_explicit_array = |table: &mlua::Table| {
            table
                .metatable()
                .is_some_and(|meta| meta.to_pointer() == lua.array_metatable().to_pointer())
        };
        let mut fields = serde_json::Map::new();
        match options {
            Value::Nil => {}
            Value::Table(table) if !is_explicit_array(&table) => {
                for pair in table.pairs::<String, Value>() {
                    let (key, value) =
                        pair.map_err(|error| invalid(format!("Invalid options table: {error}")))?;
                    // Decode known records directly, so an empty Lua list stays
                    // a list without changing global table/JSON codec settings.
                    let normalized = match (key.as_str(), &value) {
                        ("objective", Value::Table(table)) if !is_explicit_array(table) => {
                            let record: crate::engine::PlanningObjective = lua
                                .from_value(value)
                                .map_err(|error| invalid(format!("Invalid objective: {error}")))?;
                            serde_json::to_value(record)
                                .map_err(|error| invalid(error.to_string()))?
                        }
                        ("requirements", Value::Table(table)) if !is_explicit_array(table) => {
                            let record: crate::engine::ProteinExpressionRequirements =
                                lua.from_value(value).map_err(|error| {
                                    invalid(format!("Invalid requirements: {error}"))
                                })?;
                            serde_json::to_value(record)
                                .map_err(|error| invalid(error.to_string()))?
                        }
                        _ => lua
                            .from_value::<serde_json::Value>(value)
                            .map_err(|error| invalid(format!("Invalid option '{key}': {error}")))?,
                    };
                    fields.insert(key, normalized);
                }
            }
            _ => {
                return Err(invalid(
                    "Options must be a table with named fields".to_string(),
                ));
            }
        }
        crate::engine_shell::protein_expression_handoff::inspect(
            state,
            &serde_json::Value::Object(fields),
        )
        .map_err(Self::engine_err)
    }

    fn inspect_dna_ladders(
        name_filter: Option<String>,
    ) -> LuaResult<crate::engine::DnaLadderCatalog> {
        let name_filter = name_filter
            .as_deref()
            .map(str::trim)
            .filter(|v| !v.is_empty());
        Ok(GentleEngine::inspect_dna_ladders(name_filter))
    }

    fn export_dna_ladders(
        output_json: String,
        name_filter: Option<String>,
    ) -> LuaResult<crate::engine::DnaLadderExportReport> {
        let name_filter = name_filter
            .as_deref()
            .map(str::trim)
            .filter(|v| !v.is_empty());
        GentleEngine::export_dna_ladders(&output_json, name_filter).map_err(Self::engine_err)
    }

    fn inspect_rna_ladders(
        name_filter: Option<String>,
    ) -> LuaResult<crate::engine::RnaLadderCatalog> {
        let name_filter = name_filter
            .as_deref()
            .map(str::trim)
            .filter(|v| !v.is_empty());
        Ok(GentleEngine::inspect_rna_ladders(name_filter))
    }

    fn export_rna_ladders(
        output_json: String,
        name_filter: Option<String>,
    ) -> LuaResult<crate::engine::RnaLadderExportReport> {
        let name_filter = name_filter
            .as_deref()
            .map(str::trim)
            .filter(|v| !v.is_empty());
        GentleEngine::export_rna_ladders(&output_json, name_filter).map_err(Self::engine_err)
    }

    fn is_reference_genome_prepared(
        genome_id: String,
        catalog_path: Option<String>,
        cache_dir: Option<String>,
    ) -> LuaResult<bool> {
        GentleEngine::is_reference_genome_prepared(
            catalog_path
                .as_deref()
                .map(str::trim)
                .filter(|v| !v.is_empty()),
            &genome_id,
            cache_dir
                .as_deref()
                .map(str::trim)
                .filter(|v| !v.is_empty()),
        )
        .map_err(Self::engine_err)
    }

    fn list_reference_genome_genes(
        genome_id: String,
        catalog_path: Option<String>,
        cache_dir: Option<String>,
    ) -> LuaResult<Vec<crate::genomes::GenomeGeneRecord>> {
        GentleEngine::list_reference_genome_genes(
            catalog_path
                .as_deref()
                .map(str::trim)
                .filter(|v| !v.is_empty()),
            &genome_id,
            cache_dir
                .as_deref()
                .map(str::trim)
                .filter(|v| !v.is_empty()),
        )
        .map_err(Self::engine_err)
    }

    fn blast_reference_genome(
        genome_id: String,
        query_sequence: String,
        max_hits: Option<usize>,
        task: Option<String>,
        catalog_path: Option<String>,
        cache_dir: Option<String>,
        options_json: Option<String>,
    ) -> LuaResult<crate::genomes::GenomeBlastReport> {
        let mut request = serde_json::Map::new();
        request.insert(
            "max_hits".to_string(),
            serde_json::Value::from(max_hits.unwrap_or(25).max(1)),
        );
        if let Some(task) = task.as_deref().map(str::trim).filter(|v| !v.is_empty()) {
            request.insert("task".to_string(), serde_json::Value::from(task));
        }
        if let Some(raw) = options_json
            .as_deref()
            .map(str::trim)
            .filter(|v| !v.is_empty())
        {
            let parsed: serde_json::Value = serde_json::from_str(raw)
                .map_err(|e| Self::err(&format!("Invalid BLAST options_json payload: {e}")))?;
            let obj = parsed.as_object().ok_or_else(|| {
                Self::err("BLAST options_json payload must decode to a JSON object")
            })?;
            for (k, v) in obj {
                request.insert(k.clone(), v.clone());
            }
        }
        let request_json = serde_json::Value::Object(request);
        GentleEngine::blast_reference_genome_with_request_options(
            catalog_path
                .as_deref()
                .map(str::trim)
                .filter(|v| !v.is_empty()),
            &genome_id,
            &query_sequence,
            Some(&request_json),
            cache_dir
                .as_deref()
                .map(str::trim)
                .filter(|v| !v.is_empty()),
        )
        .map_err(Self::engine_err)
    }

    fn blast_helper_genome(
        genome_id: String,
        query_sequence: String,
        max_hits: Option<usize>,
        task: Option<String>,
        catalog_path: Option<String>,
        cache_dir: Option<String>,
        options_json: Option<String>,
    ) -> LuaResult<crate::genomes::GenomeBlastReport> {
        let mut request = serde_json::Map::new();
        request.insert(
            "max_hits".to_string(),
            serde_json::Value::from(max_hits.unwrap_or(25).max(1)),
        );
        if let Some(task) = task.as_deref().map(str::trim).filter(|v| !v.is_empty()) {
            request.insert("task".to_string(), serde_json::Value::from(task));
        }
        if let Some(raw) = options_json
            .as_deref()
            .map(str::trim)
            .filter(|v| !v.is_empty())
        {
            let parsed: serde_json::Value = serde_json::from_str(raw)
                .map_err(|e| Self::err(&format!("Invalid BLAST options_json payload: {e}")))?;
            let obj = parsed.as_object().ok_or_else(|| {
                Self::err("BLAST options_json payload must decode to a JSON object")
            })?;
            for (k, v) in obj {
                request.insert(k.clone(), v.clone());
            }
        }
        let request_json = serde_json::Value::Object(request);
        GentleEngine::blast_helper_genome_with_request_options(
            &genome_id,
            &query_sequence,
            Some(&request_json),
            catalog_path
                .as_deref()
                .map(str::trim)
                .filter(|v| !v.is_empty()),
            cache_dir
                .as_deref()
                .map(str::trim)
                .filter(|v| !v.is_empty()),
        )
        .map_err(Self::engine_err)
    }

    // fn restriction_enzyme_digest(seq: DNAsequence, enzymes: String) -> LuaResult<Vec<DNAsequence>> {
    //     let enzymes = enzymes.split(',').map(|s| s.trim()).collect::<Vec<_>>();
    //     Ok(vec![])
    // }

    fn parse_or_decode<T>(lua: &Lua, input: Value) -> LuaResult<T>
    where
        T: serde::de::DeserializeOwned,
    {
        match input {
            Value::String(s) => {
                let s = s.to_str().map_err(|e| Self::err(&e.to_string()))?;
                serde_json::from_str(s.as_ref()).map_err(|e| Self::err(&format!("{e}")))
            }
            other => {
                let json_value = lua
                    .from_value::<serde_json::Value>(other)
                    .map_err(|e| Self::err(&format!("{e}")))?;
                serde_json::from_value(json_value).map_err(|e| Self::err(&format!("{e}")))
            }
        }
    }

    pub fn register_rust_functions(&self) -> LuaResult<()> {
        self.lua.globals().set(
            "load_dna",
            self.lua
                .create_function(|_lua, filename: String| Self::load_dna(&filename))?,
        )?;

        self.lua.globals().set(
            "write_gb",
            self.lua
                .create_function(|lua, (seq_value, filename): (Value, String)| {
                    let seq: DNAsequence = lua
                        .from_value(seq_value)
                        .map_err(|e| Self::err(&format!("Invalid sequence value: {e}")))?;
                    Self::write_gb(seq, filename)
                })?,
        )?;

        self.lua.globals().set(
            "load_project",
            self.lua.create_function(|lua, filename: String| {
                let state = ProjectState::load_from_path(&filename).map_err(Self::engine_err)?;
                lua.to_value(&state)
            })?,
        )?;

        self.lua.globals().set(
            "save_project",
            self.lua
                .create_function(|lua, (state, filename): (Value, String)| {
                    let state: ProjectState = lua
                        .from_value(state)
                        .map_err(|e| Self::err(&format!("Invalid project value: {e}")))?;
                    state.save_to_path(&filename).map_err(Self::engine_err)?;
                    Ok(true)
                })?,
        )?;

        self.lua.globals().set(
            "capabilities",
            self.lua
                .create_function(|lua, _: ()| lua.to_value(&GentleEngine::capabilities()))?,
        )?;

        self.lua.globals().set(
            "state_summary",
            self.lua.create_function(|lua, state: Value| {
                let state: ProjectState = lua
                    .from_value(state)
                    .map_err(|e| Self::err(&format!("Invalid project value: {e}")))?;
                let engine = GentleEngine::from_state(state);
                lua.to_value(&engine.summarize_state())
            })?,
        )?;

        self.lua.globals().set(
            "inspect_dna_ladders",
            self.lua
                .create_function(|lua, name_filter: Option<String>| {
                    let ladders = Self::inspect_dna_ladders(name_filter)?;
                    lua.to_value(&ladders)
                })?,
        )?;

        self.lua.globals().set(
            "list_dna_ladders",
            self.lua
                .create_function(|lua, name_filter: Option<String>| {
                    let ladders = Self::inspect_dna_ladders(name_filter)?;
                    lua.to_value(&ladders)
                })?,
        )?;

        self.lua.globals().set(
            "export_dna_ladders",
            self.lua.create_function(
                |lua, (output_json, name_filter): (String, Option<String>)| {
                    let report = Self::export_dna_ladders(output_json, name_filter)?;
                    lua.to_value(&report)
                },
            )?,
        )?;

        self.lua.globals().set(
            "inspect_rna_ladders",
            self.lua
                .create_function(|lua, name_filter: Option<String>| {
                    let ladders = Self::inspect_rna_ladders(name_filter)?;
                    lua.to_value(&ladders)
                })?,
        )?;

        self.lua.globals().set(
            "list_rna_ladders",
            self.lua
                .create_function(|lua, name_filter: Option<String>| {
                    let ladders = Self::inspect_rna_ladders(name_filter)?;
                    lua.to_value(&ladders)
                })?,
        )?;

        self.lua.globals().set(
            "export_rna_ladders",
            self.lua.create_function(
                |lua, (output_json, name_filter): (String, Option<String>)| {
                    let report = Self::export_rna_ladders(output_json, name_filter)?;
                    lua.to_value(&report)
                },
            )?,
        )?;

        self.lua.globals().set(
            "list_reference_genomes",
            self.lua
                .create_function(|lua, catalog_path: Option<String>| {
                    let genomes = Self::list_reference_genomes(catalog_path)?;
                    lua.to_value(&genomes)
                })?,
        )?;

        self.lua.globals().set(
            "list_reference_catalog_entries",
            self.lua.create_function(
                |lua, (catalog_path, filter): (Option<String>, Option<String>)| {
                    let entries = Self::list_reference_catalog_entries(catalog_path, filter)?;
                    lua.to_value(&entries)
                },
            )?,
        )?;

        self.lua.globals().set(
            "list_helper_catalog_entries",
            self.lua.create_function(
                |lua, (catalog_path, filter): (Option<String>, Option<String>)| {
                    let entries = Self::list_helper_catalog_entries(catalog_path, filter)?;
                    lua.to_value(&entries)
                },
            )?,
        )?;

        self.lua.globals().set(
            "list_helper_semantics_vocabulary",
            self.lua.create_function(
                |lua, (vocabulary_path, filter): (Option<String>, Option<String>)| {
                    let entries = Self::list_helper_semantics_vocabulary(vocabulary_path, filter)?;
                    lua.to_value(&entries)
                },
            )?,
        )?;

        self.lua.globals().set(
            "list_host_profile_catalog_entries",
            self.lua.create_function(
                |lua, (catalog_path, filter): (Option<String>, Option<String>)| {
                    let entries = Self::list_host_profile_catalog_entries(catalog_path, filter)?;
                    lua.to_value(&entries)
                },
            )?,
        )?;

        self.lua.globals().set(
            "list_ensembl_installable_genomes",
            self.lua.create_function(
                |lua, (collection, filter): (Option<String>, Option<String>)| {
                    let report = Self::list_ensembl_installable_genomes(collection, filter)?;
                    lua.to_value(&report)
                },
            )?,
        )?;

        self.lua.globals().set(
            "primers_preflight",
            self.lua.create_function(
                |lua, (state, backend, executable): (Value, Option<String>, Option<String>)| {
                    let state: ProjectState = lua
                        .from_value(state)
                        .map_err(|e| Self::err(&format!("Invalid project value: {e}")))?;
                    let output = Self::primers_preflight(state, backend, executable)?;
                    lua.to_value(&output)
                },
            )?,
        )?;

        self.lua.globals().set(
            "protein_expression_handoff",
            self.lua
                .create_function(|lua, (project, options): (Value, Value)| {
                    let report = Self::protein_expression_handoff(lua, project, options)?;
                    lua.to_value(&report)
                })?,
        )?;

        self.lua.globals().set(
            "list_construct_reasoning_graphs",
            self.lua
                .create_function(|lua, (state, seq_id): (Value, Option<String>)| {
                    let state: ProjectState = lua
                        .from_value(state)
                        .map_err(|e| Self::err(&format!("Invalid project value: {e}")))?;
                    let output = Self::list_construct_reasoning_graphs(state, seq_id)?;
                    lua.to_value(&output)
                })?,
        )?;

        self.lua.globals().set(
            "show_construct_reasoning_graph",
            self.lua
                .create_function(|lua, (state, graph_id): (Value, String)| {
                    let state: ProjectState = lua
                        .from_value(state)
                        .map_err(|e| Self::err(&format!("Invalid project value: {e}")))?;
                    let output = Self::show_construct_reasoning_graph(state, graph_id)?;
                    lua.to_value(&output)
                })?,
        )?;

        self.lua.globals().set(
            "list_construct_reasoning_inspection_actions",
            self.lua.create_function(
                |lua,
                 (state, graph_id, fact_id, annotation_id, summary_id): (
                    Value,
                    String,
                    Option<String>,
                    Option<String>,
                    Option<String>,
                )| {
                    let state: ProjectState = lua
                        .from_value(state)
                        .map_err(|e| Self::err(&format!("Invalid project value: {e}")))?;
                    let output = Self::list_construct_reasoning_inspection_actions(
                        state,
                        graph_id,
                        fact_id,
                        annotation_id,
                        summary_id,
                    )?;
                    lua.to_value(&output)
                },
            )?,
        )?;

        self.lua.globals().set(
            "run_construct_reasoning_inspection_action",
            self.lua.create_function(
                |lua,
                 (
                    state,
                    graph_id,
                    action_id,
                    word_size,
                    step_bp,
                    max_mismatches,
                    tile_bp,
                    dotplot_id,
                    render_svg_path,
                ): (
                    Value,
                    String,
                    String,
                    Option<usize>,
                    Option<usize>,
                    Option<usize>,
                    Option<usize>,
                    Option<String>,
                    Option<String>,
                )| {
                    let state: ProjectState = lua
                        .from_value(state)
                        .map_err(|e| Self::err(&format!("Invalid project value: {e}")))?;
                    let output = Self::run_construct_reasoning_inspection_action(
                        state,
                        graph_id,
                        action_id,
                        word_size,
                        step_bp,
                        max_mismatches,
                        tile_bp,
                        dotplot_id,
                        render_svg_path,
                    )?;
                    lua.to_value(&output)
                },
            )?,
        )?;

        self.lua.globals().set(
            "set_construct_reasoning_annotation_status",
            self.lua.create_function(
                |lua,
                 (state, graph_id, annotation_id, editable_status): (
                    Value,
                    String,
                    String,
                    String,
                )| {
                    let state: ProjectState = lua
                        .from_value(state)
                        .map_err(|e| Self::err(&format!("Invalid project value: {e}")))?;
                    let output = Self::set_construct_reasoning_annotation_status(
                        state,
                        graph_id,
                        annotation_id,
                        editable_status,
                    )?;
                    lua.to_value(&output)
                },
            )?,
        )?;

        self.lua.globals().set(
            "write_back_construct_reasoning_annotation",
            self.lua.create_function(
                |lua, (state, graph_id, annotation_id): (Value, String, String)| {
                    let state: ProjectState = lua
                        .from_value(state)
                        .map_err(|e| Self::err(&format!("Invalid project value: {e}")))?;
                    let output = Self::write_back_construct_reasoning_annotation(
                        state,
                        graph_id,
                        annotation_id,
                    )?;
                    lua.to_value(&output)
                },
            )?,
        )?;

        self.lua.globals().set(
            "list_agent_systems",
            self.lua
                .create_function(|lua, catalog_path: Option<String>| {
                    let systems = Self::list_agent_systems(catalog_path)?;
                    lua.to_value(&systems)
                })?,
        )?;

        self.lua.globals().set(
            "ask_agent_system",
            self.lua.create_function(
                |lua,
                 (
                    state,
                    system_id,
                    prompt,
                    catalog_path,
                    allow_auto_exec,
                    execute_all,
                    execute_indices,
                    include_state_summary,
                ): (
                    Value,
                    String,
                    String,
                    Option<String>,
                    Option<bool>,
                    Option<bool>,
                    Option<Vec<usize>>,
                    Option<bool>,
                )| {
                    let state = if matches!(state, Value::Nil) {
                        None
                    } else {
                        Some(
                            lua.from_value(state)
                                .map_err(|e| Self::err(&format!("Invalid project value: {e}")))?,
                        )
                    };
                    let response = Self::ask_agent_system(
                        state,
                        system_id,
                        prompt,
                        catalog_path,
                        allow_auto_exec,
                        execute_all,
                        execute_indices,
                        include_state_summary,
                    )?;
                    lua.to_value(&response)
                },
            )?,
        )?;

        self.lua.globals().set(
            "plan_agent_system",
            self.lua.create_function(
                |lua,
                 (
                    state,
                    system_id,
                    prompt,
                    catalog_path,
                    include_state_summary,
                    max_candidates,
                    allow_mutating_candidates,
                ): (
                    Value,
                    String,
                    String,
                    Option<String>,
                    Option<bool>,
                    Option<usize>,
                    Option<bool>,
                )| {
                    let state = if matches!(state, Value::Nil) {
                        None
                    } else {
                        Some(
                            lua.from_value(state)
                                .map_err(|e| Self::err(&format!("Invalid project value: {e}")))?,
                        )
                    };
                    let plan = Self::plan_agent_system(
                        state,
                        system_id,
                        prompt,
                        catalog_path,
                        include_state_summary,
                        max_candidates,
                        allow_mutating_candidates,
                    )?;
                    lua.to_value(&plan)
                },
            )?,
        )?;

        self.lua.globals().set(
            "execute_agent_plan",
            self.lua.create_function(
                |lua, (state, plan, candidate_id, confirm): (Value, Value, String, Option<bool>)| {
                    let state = if matches!(state, Value::Nil) {
                        None
                    } else {
                        Some(
                            lua.from_value(state)
                                .map_err(|e| Self::err(&format!("Invalid project value: {e}")))?,
                        )
                    };
                    let plan_input = match plan {
                        Value::String(value) => value
                            .to_str()
                            .map_err(|e| Self::err(&format!("Invalid plan JSON string: {e}")))?
                            .to_string(),
                        other => {
                            let json: serde_json::Value = lua.from_value(other).map_err(|e| {
                                Self::err(&format!("Invalid plan JSON/table value: {e}"))
                            })?;
                            serde_json::to_string(&json).map_err(|e| {
                                Self::err(&format!("Could not serialize plan payload: {e}"))
                            })?
                        }
                    };
                    let response =
                        Self::execute_agent_plan(state, plan_input, candidate_id, confirm)?;
                    lua.to_value(&response)
                },
            )?,
        )?;

        self.lua.globals().set(
            "is_reference_genome_prepared",
            self.lua.create_function(
                |lua, (genome_id, catalog_path, cache_dir): (String, Option<String>, Option<String>)| {
                    let prepared =
                        Self::is_reference_genome_prepared(genome_id, catalog_path, cache_dir)?;
                    lua.to_value(&prepared)
                },
            )?,
        )?;

        self.lua.globals().set(
            "list_reference_genome_genes",
            self.lua.create_function(
                |lua, (genome_id, catalog_path, cache_dir): (String, Option<String>, Option<String>)| {
                    let genes = Self::list_reference_genome_genes(genome_id, catalog_path, cache_dir)?;
                    lua.to_value(&genes)
                },
            )?,
        )?;

        self.lua.globals().set(
            "blast_reference_genome",
            self.lua.create_function(
                |lua,
                 (
                    genome_id,
                    query_sequence,
                    max_hits,
                    task,
                    catalog_path,
                    cache_dir,
                    options_json,
                ): (
                    String,
                    String,
                    Option<usize>,
                    Option<String>,
                    Option<String>,
                    Option<String>,
                    Option<String>,
                )| {
                    let report = Self::blast_reference_genome(
                        genome_id,
                        query_sequence,
                        max_hits,
                        task,
                        catalog_path,
                        cache_dir,
                        options_json,
                    )?;
                    lua.to_value(&report)
                },
            )?,
        )?;

        self.lua.globals().set(
            "blast_helper_genome",
            self.lua.create_function(
                |lua,
                 (
                    genome_id,
                    query_sequence,
                    max_hits,
                    task,
                    catalog_path,
                    cache_dir,
                    options_json,
                ): (
                    String,
                    String,
                    Option<usize>,
                    Option<String>,
                    Option<String>,
                    Option<String>,
                    Option<String>,
                )| {
                    let report = Self::blast_helper_genome(
                        genome_id,
                        query_sequence,
                        max_hits,
                        task,
                        catalog_path,
                        cache_dir,
                        options_json,
                    )?;
                    lua.to_value(&report)
                },
            )?,
        )?;

        self.lua.globals().set(
            "apply_operation",
            self.lua
                .create_function(|lua, (state, op): (Value, Value)| {
                    let state: ProjectState = lua
                        .from_value(state)
                        .map_err(|e| Self::err(&format!("Invalid project value: {e}")))?;
                    let op: Operation = Self::parse_or_decode(lua, op)?;
                    let mut engine =
                        GentleEngine::from_state_for(state, LifecycleRequest::Operation(&op));
                    let result = engine.apply(op).map_err(Self::engine_err)?;
                    #[derive(Serialize)]
                    struct Response {
                        state: ProjectState,
                        result: crate::engine::OpResult,
                    }
                    let response = Response {
                        state: engine.state().clone(),
                        result,
                    };
                    lua.to_value(&response)
                })?,
        )?;

        self.lua.globals().set(
            "inspect_feature_expert",
            self.lua
                .create_function(|lua, (state, seq_id, target): (Value, String, Value)| {
                    let state: ProjectState = lua
                        .from_value(state)
                        .map_err(|e| Self::err(&format!("Invalid project value: {e}")))?;
                    let target: FeatureExpertTarget = Self::parse_or_decode(lua, target)?;
                    let engine = GentleEngine::from_state(state);
                    let view = engine
                        .inspect_feature_expert(&seq_id, &target)
                        .map_err(Self::engine_err)?;
                    lua.to_value(&view)
                })?,
        )?;

        self.lua.globals().set(
            "render_feature_expert_svg",
            self.lua.create_function(
                |lua, (state, seq_id, target, path): (Value, String, Value, String)| {
                    let state: ProjectState = lua
                        .from_value(state)
                        .map_err(|e| Self::err(&format!("Invalid project value: {e}")))?;
                    let target: FeatureExpertTarget = Self::parse_or_decode(lua, target)?;
                    let mut engine = GentleEngine::from_state(state);
                    let result = engine
                        .apply(Operation::RenderFeatureExpertSvg {
                            seq_id,
                            target,
                            path,
                        })
                        .map_err(Self::engine_err)?;
                    #[derive(Serialize)]
                    struct Response {
                        state: ProjectState,
                        result: crate::engine::OpResult,
                    }
                    lua.to_value(&Response {
                        state: engine.state().clone(),
                        result,
                    })
                },
            )?,
        )?;

        self.lua.globals().set(
            "render_dotplot_svg",
            self.lua.create_function(
                |lua,
                 (
                    state,
                    seq_id,
                    dotplot_id,
                    path,
                    flex_track_id,
                    display_density_threshold,
                    display_intensity_gain,
                ): (
                    Value,
                    String,
                    String,
                    String,
                    Option<String>,
                    Option<f32>,
                    Option<f32>,
                )| {
                    let state: ProjectState = lua
                        .from_value(state)
                        .map_err(|e| Self::err(&format!("Invalid project value: {e}")))?;
                    let mut engine = GentleEngine::from_state(state);
                    let result = engine
                        .apply(Operation::RenderDotplotSvg {
                            seq_id,
                            dotplot_id,
                            path,
                            flex_track_id,
                            display_density_threshold,
                            display_intensity_gain,
                            overlay_x_axis_mode: Default::default(),
                            overlay_anchor_exon: None,
                        })
                        .map_err(|e| Self::err(&e.to_string()))?;
                    #[derive(Serialize)]
                    struct Response {
                        state: ProjectState,
                        result: crate::engine::OpResult,
                    }
                    lua.to_value(&Response {
                        state: engine.state().clone(),
                        result,
                    })
                },
            )?,
        )?;

        self.lua.globals().set(
            "set_parameter",
            self.lua
                .create_function(|lua, (state, name, value): (Value, String, Value)| {
                    let state: ProjectState = lua
                        .from_value(state)
                        .map_err(|e| Self::err(&format!("Invalid project value: {e}")))?;
                    let value: serde_json::Value = lua
                        .from_value(value)
                        .map_err(|e| Self::err(&format!("Invalid parameter value: {e}")))?;
                    let mut engine = GentleEngine::from_state(state);
                    let result = engine
                        .apply(Operation::SetParameter { name, value })
                        .map_err(|e| Self::err(&e.to_string()))?;
                    #[derive(Serialize)]
                    struct Response {
                        state: ProjectState,
                        result: crate::engine::OpResult,
                    }
                    lua.to_value(&Response {
                        state: engine.state().clone(),
                        result,
                    })
                })?,
        )?;

        self.lua.globals().set(
            "set_vcf_display_filter",
            self.lua
                .create_function(|lua, (state, options): (Value, Value)| {
                    let state: ProjectState = lua
                        .from_value(state)
                        .map_err(|e| Self::err(&format!("Invalid project value: {e}")))?;
                    let options: serde_json::Value = lua
                        .from_value(options)
                        .map_err(|e| Self::err(&format!("Invalid options table: {e}")))?;
                    let obj = options.as_object().ok_or_else(|| {
                        Self::err(
                            "set_vcf_display_filter expects a Lua table/object with optional fields",
                        )
                    })?;
                    let mut engine = GentleEngine::from_state(state);
                    let mut results: Vec<crate::engine::OpResult> = vec![];
                    let mut apply_one = |name: &str, value: serde_json::Value| -> LuaResult<()> {
                        let result = engine
                            .apply(Operation::SetParameter {
                                name: name.to_string(),
                                value,
                            })
                            .map_err(|e| Self::err(&e.to_string()))?;
                        results.push(result);
                        Ok(())
                    };
                    if let Some(v) = obj.get("show_snp") {
                        apply_one("vcf_display_show_snp", v.clone())?;
                    }
                    if let Some(v) = obj.get("show_ins") {
                        apply_one("vcf_display_show_ins", v.clone())?;
                    }
                    if let Some(v) = obj.get("show_del") {
                        apply_one("vcf_display_show_del", v.clone())?;
                    }
                    if let Some(v) = obj.get("show_sv") {
                        apply_one("vcf_display_show_sv", v.clone())?;
                    }
                    if let Some(v) = obj.get("show_other") {
                        apply_one("vcf_display_show_other", v.clone())?;
                    }
                    if let Some(v) = obj.get("pass_only") {
                        apply_one("vcf_display_pass_only", v.clone())?;
                    }
                    if let Some(v) = obj.get("use_min_qual") {
                        apply_one("vcf_display_use_min_qual", v.clone())?;
                    }
                    if let Some(v) = obj.get("min_qual") {
                        apply_one("vcf_display_min_qual", v.clone())?;
                    }
                    if let Some(v) = obj.get("use_max_qual") {
                        apply_one("vcf_display_use_max_qual", v.clone())?;
                    }
                    if let Some(v) = obj.get("max_qual") {
                        apply_one("vcf_display_max_qual", v.clone())?;
                    }
                    if let Some(v) = obj.get("required_info_keys") {
                        apply_one("vcf_display_required_info_keys", v.clone())?;
                    }
                    #[derive(Serialize)]
                    struct Response {
                        state: ProjectState,
                        applied: usize,
                        results: Vec<crate::engine::OpResult>,
                    }
                    lua.to_value(&Response {
                        state: engine.state().clone(),
                        applied: results.len(),
                        results,
                    })
                })?,
        )?;

        self.lua.globals().set(
            "prepare_genome",
            self.lua.create_function(
                |lua,
                 (state, genome_id, catalog_path, cache_dir): (
                    Value,
                    String,
                    Option<String>,
                    Option<String>,
                )| {
                    let state: ProjectState = lua
                        .from_value(state)
                        .map_err(|e| Self::err(&format!("Invalid project value: {e}")))?;
                    let mut engine = GentleEngine::from_state(state);
                    let result = engine
                        .apply(Operation::PrepareGenome {
                            genome_id,
                            catalog_path,
                            cache_dir,
                            timeout_seconds: None,
                        })
                        .map_err(|e| Self::err(&e.to_string()))?;
                    #[derive(Serialize)]
                    struct Response {
                        state: ProjectState,
                        result: crate::engine::OpResult,
                    }
                    lua.to_value(&Response {
                        state: engine.state().clone(),
                        result,
                    })
                },
            )?,
        )?;

        self.lua.globals().set(
            "extract_genome_region",
            self.lua.create_function(
                |lua,
                 (
                    state,
                    genome_id,
                    chromosome,
                    start_1based,
                    end_1based,
                    output_id,
                    catalog_path,
                    cache_dir,
                    annotation_scope,
                    max_annotation_features,
                ): (
                    Value,
                    String,
                    String,
                    usize,
                    usize,
                    Option<String>,
                    Option<String>,
                    Option<String>,
                    Option<String>,
                    Option<usize>,
                )| {
                    let state: ProjectState = lua
                        .from_value(state)
                        .map_err(|e| Self::err(&format!("Invalid project value: {e}")))?;
                    let parsed_scope = match annotation_scope
                        .as_deref()
                        .map(|value| value.trim().to_ascii_lowercase())
                    {
                        None => None,
                        Some(value) if value.is_empty() => None,
                        Some(value) if value == "none" => Some(GenomeAnnotationScope::None),
                        Some(value) if value == "core" => Some(GenomeAnnotationScope::Core),
                        Some(value) if value == "full" => Some(GenomeAnnotationScope::Full),
                        Some(other) => {
                            return Err(Self::err(&format!(
                                "Invalid annotation_scope '{other}' (expected none|core|full)"
                            )));
                        }
                    };
                    let mut engine = GentleEngine::from_state(state);
                    let result = engine
                        .apply(Operation::ExtractGenomeRegion {
                            genome_id,
                            chromosome,
                            start_1based,
                            end_1based,
                            output_id,
                            annotation_scope: parsed_scope,
                            max_annotation_features,
                            include_genomic_annotation: None,
                            catalog_path,
                            cache_dir,
                        })
                        .map_err(|e| Self::err(&e.to_string()))?;
                    #[derive(Serialize)]
                    struct Response {
                        state: ProjectState,
                        result: crate::engine::OpResult,
                    }
                    lua.to_value(&Response {
                        state: engine.state().clone(),
                        result,
                    })
                },
            )?,
        )?;

        self.lua.globals().set(
            "extract_genome_gene",
            self.lua.create_function(
                |lua,
                 (
                    state,
                    genome_id,
                    gene_query,
                    occurrence,
                    output_id,
                    catalog_path,
                    cache_dir,
                    annotation_scope,
                    max_annotation_features,
                    extract_mode,
                    promoter_upstream_bp,
                ): (
                    Value,
                    String,
                    String,
                    Option<usize>,
                    Option<String>,
                    Option<String>,
                    Option<String>,
                    Option<String>,
                    Option<usize>,
                    Option<String>,
                    Option<usize>,
                )| {
                    let state: ProjectState = lua
                        .from_value(state)
                        .map_err(|e| Self::err(&format!("Invalid project value: {e}")))?;
                    let parsed_scope = match annotation_scope
                        .as_deref()
                        .map(str::trim)
                        .filter(|value| !value.is_empty())
                    {
                        None => None,
                        Some(raw) => {
                            let parsed = match raw.to_ascii_lowercase().as_str() {
                                "none" => crate::engine::GenomeAnnotationScope::None,
                                "core" => crate::engine::GenomeAnnotationScope::Core,
                                "full" => crate::engine::GenomeAnnotationScope::Full,
                                other => {
                                    return Err(Self::err(&format!(
                                        "Invalid annotation_scope '{other}' (expected none|core|full)"
                                    )));
                                }
                            };
                            Some(parsed)
                        }
                    };
                    let parsed_extract_mode = match extract_mode
                        .as_deref()
                        .map(str::trim)
                        .filter(|value| !value.is_empty())
                    {
                        None => None,
                        Some(raw) => {
                            let parsed = match raw.to_ascii_lowercase().as_str() {
                                "gene" => GenomeGeneExtractMode::Gene,
                                "coding_with_promoter" => {
                                    GenomeGeneExtractMode::CodingWithPromoter
                                }
                                other => {
                                    return Err(Self::err(&format!(
                                        "Invalid extract_mode '{other}' (expected gene|coding_with_promoter)"
                                    )));
                                }
                            };
                            Some(parsed)
                        }
                    };
                    let mut engine = GentleEngine::from_state(state);
                    let result = engine
                        .apply(Operation::ExtractGenomeGene {
                            genome_id,
                            gene_query,
                            occurrence,
                            output_id,
                            extract_mode: parsed_extract_mode,
                            promoter_upstream_bp,
                            annotation_scope: parsed_scope,
                            max_annotation_features,
                            include_genomic_annotation: None,
                            catalog_path,
                            cache_dir,
                        })
                        .map_err(|e| Self::err(&e.to_string()))?;
                    #[derive(Serialize)]
                    struct Response {
                        state: ProjectState,
                        result: crate::engine::OpResult,
                    }
                    lua.to_value(&Response {
                        state: engine.state().clone(),
                        result,
                    })
                },
            )?,
        )?;

        self.lua.globals().set(
            "extend_genome_anchor",
            self.lua.create_function(
                |lua,
                 (state, seq_id, side_raw, length_bp, output_id, catalog_path, cache_dir): (
                    Value,
                    String,
                    String,
                    usize,
                    Option<String>,
                    Option<String>,
                    Option<String>,
                )| {
                    let side = match side_raw.trim().to_ascii_lowercase().as_str() {
                        "5" | "5p" | "5prime" | "5'" | "five_prime" | "five-prime" => {
                            GenomeAnchorSide::FivePrime
                        }
                        "3" | "3p" | "3prime" | "3'" | "three_prime" | "three-prime" => {
                            GenomeAnchorSide::ThreePrime
                        }
                        _ => return Err(Self::err("extend_genome_anchor side must be 5p or 3p")),
                    };
                    let state: ProjectState = lua
                        .from_value(state)
                        .map_err(|e| Self::err(&format!("Invalid project value: {e}")))?;
                    let mut engine = GentleEngine::from_state(state);
                    let result = engine
                        .apply(Operation::ExtendGenomeAnchor {
                            seq_id,
                            side,
                            length_bp,
                            output_id,
                            catalog_path,
                            cache_dir,
                            prepared_genome_id: None,
                        })
                        .map_err(|e| Self::err(&e.to_string()))?;
                    #[derive(Serialize)]
                    struct Response {
                        state: ProjectState,
                        result: crate::engine::OpResult,
                    }
                    lua.to_value(&Response {
                        state: engine.state().clone(),
                        result,
                    })
                },
            )?,
        )?;

        self.lua.globals().set(
            "import_genome_bed_track",
            self.lua.create_function(
                |lua,
                 (state, seq_id, path, track_name, min_score, max_score, clear_existing): (
                    Value,
                    String,
                    String,
                    Option<String>,
                    Option<f64>,
                    Option<f64>,
                    Option<bool>,
                )| {
                    let state: ProjectState = lua
                        .from_value(state)
                        .map_err(|e| Self::err(&format!("Invalid project value: {e}")))?;
                    let mut engine = GentleEngine::from_state(state);
                    let result = engine
                        .apply(Operation::ImportGenomeBedTrack {
                            seq_id,
                            path,
                            track_name,
                            min_score,
                            max_score,
                            clear_existing,
                        })
                        .map_err(|e| Self::err(&e.to_string()))?;
                    #[derive(Serialize)]
                    struct Response {
                        state: ProjectState,
                        result: crate::engine::OpResult,
                    }
                    lua.to_value(&Response {
                        state: engine.state().clone(),
                        result,
                    })
                },
            )?,
        )?;

        self.lua.globals().set(
            "import_genome_bigwig_track",
            self.lua.create_function(
                |lua,
                 (state, seq_id, path, track_name, min_score, max_score, clear_existing): (
                    Value,
                    String,
                    String,
                    Option<String>,
                    Option<f64>,
                    Option<f64>,
                    Option<bool>,
                )| {
                    let state: ProjectState = lua
                        .from_value(state)
                        .map_err(|e| Self::err(&format!("Invalid project value: {e}")))?;
                    let mut engine = GentleEngine::from_state(state);
                    let result = engine
                        .apply(Operation::ImportGenomeBigWigTrack {
                            seq_id,
                            path,
                            track_name,
                            min_score,
                            max_score,
                            clear_existing,
                        })
                        .map_err(|e| Self::err(&e.to_string()))?;
                    #[derive(Serialize)]
                    struct Response {
                        state: ProjectState,
                        result: crate::engine::OpResult,
                    }
                    lua.to_value(&Response {
                        state: engine.state().clone(),
                        result,
                    })
                },
            )?,
        )?;

        self.lua.globals().set(
            "import_genome_vcf_track",
            self.lua.create_function(
                |lua,
                 (state, seq_id, path, track_name, min_score, max_score, clear_existing): (
                    Value,
                    String,
                    String,
                    Option<String>,
                    Option<f64>,
                    Option<f64>,
                    Option<bool>,
                )| {
                    let state: ProjectState = lua
                        .from_value(state)
                        .map_err(|e| Self::err(&format!("Invalid project value: {e}")))?;
                    let mut engine = GentleEngine::from_state(state);
                    let result = engine
                        .apply(Operation::ImportGenomeVcfTrack {
                            seq_id,
                            path,
                            track_name,
                            min_score,
                            max_score,
                            clear_existing,
                        })
                        .map_err(|e| Self::err(&e.to_string()))?;
                    #[derive(Serialize)]
                    struct Response {
                        state: ProjectState,
                        result: crate::engine::OpResult,
                    }
                    lua.to_value(&Response {
                        state: engine.state().clone(),
                        result,
                    })
                },
            )?,
        )?;

        self.lua.globals().set(
            "render_pool_gel_svg",
            self.lua.create_function(
                |lua,
                 (state, ids_csv, output_svg, ladders_csv): (
                    Value,
                    String,
                    String,
                    Option<String>,
                )| {
                    let state: ProjectState = lua
                        .from_value(state)
                        .map_err(|e| Self::err(&format!("Invalid project value: {e}")))?;
                    let inputs = ids_csv
                        .split(',')
                        .map(|s| s.trim())
                        .filter(|s| !s.is_empty())
                        .map(|s| s.to_string())
                        .collect::<Vec<_>>();
                    if inputs.is_empty() {
                        return Err(Self::err(
                            "render_pool_gel_svg requires at least one sequence id",
                        ));
                    }
                    let ladders = ladders_csv
                        .as_deref()
                        .map(|s| {
                            s.split(',')
                                .map(|v| v.trim())
                                .filter(|v| !v.is_empty())
                                .map(|v| v.to_string())
                                .collect::<Vec<_>>()
                        })
                        .filter(|v| !v.is_empty());
                    let mut engine = GentleEngine::from_state(state);
                    let result = engine
                        .apply(Operation::RenderPoolGelSvg {
                            inputs,
                            path: output_svg,
                            ladders,
                            container_ids: None,
                            arrangement_id: None,
                            conditions: None,
                            render_options: None,
                        })
                        .map_err(|e| Self::err(&e.to_string()))?;
                    #[derive(Serialize)]
                    struct Response {
                        state: ProjectState,
                        result: crate::engine::OpResult,
                    }
                    lua.to_value(&Response {
                        state: engine.state().clone(),
                        result,
                    })
                },
            )?,
        )?;

        self.lua.globals().set(
            "apply_workflow",
            self.lua
                .create_function(|lua, (state, workflow): (Value, Value)| {
                    let state: ProjectState = lua
                        .from_value(state)
                        .map_err(|e| Self::err(&format!("Invalid project value: {e}")))?;
                    let workflow: Workflow = Self::parse_or_decode(lua, workflow)?;
                    let mut engine =
                        GentleEngine::from_state_for(state, LifecycleRequest::Workflow(&workflow));
                    let results = engine.apply_workflow(workflow).map_err(Self::engine_err)?;
                    #[derive(Serialize)]
                    struct Response {
                        state: ProjectState,
                        results: Vec<crate::engine::OpResult>,
                    }
                    let response = Response {
                        state: engine.state().clone(),
                        results,
                    };
                    lua.to_value(&response)
                })?,
        )?;

        self.lua.globals().set(
            "sync_rebase",
            self.lua.create_function(
                |lua, (input, output, commercial_only): (String, Option<String>, Option<bool>)| {
                    let report = Self::sync_rebase(input, output, commercial_only)?;
                    lua.to_value(&report)
                },
            )?,
        )?;

        self.lua.globals().set(
            "sync_jaspar",
            self.lua
                .create_function(|lua, (input, output): (String, Option<String>)| {
                    let report = Self::sync_jaspar(input, output)?;
                    lua.to_value(&report)
                })?,
        )?;

        self.lua.globals().set(
            "import_pool",
            self.lua.create_function(
                |lua, (state, input, prefix): (Value, String, Option<String>)| {
                    let state: ProjectState = lua
                        .from_value(state)
                        .map_err(|e| Self::err(&format!("Invalid project value: {e}")))?;
                    let response = Self::import_pool(state, input, prefix)?;
                    lua.to_value(&response)
                },
            )?,
        )?;

        Ok(())
    }

    pub fn format_lua_value(value: &Value) -> String {
        format!("{}", json!(value))
    }
}

impl IntoLuaMulti for DNAsequence {
    fn into_lua_multi(self, lua: &Lua) -> LuaResult<MultiValue> {
        // Convert the struct to a Lua table using serde
        let table = lua.to_value(&self)?;
        let mut ret = vec![table];
        json!(self).as_object().unwrap().iter().for_each(|(_k, v)| {
            let value = lua.to_value(v).unwrap();
            ret.push(value);
        });

        // Return both the table and individual values
        Ok(MultiValue::from_vec(ret))
    }
}

impl FromLuaMulti for DNAsequence {
    fn from_lua_multi(values: MultiValue, _lua: &Lua) -> LuaResult<Self> {
        let table = values.front().unwrap();
        let table = json!(table);
        let ret: DNAsequence = serde_json::from_value(table).unwrap();
        Ok(ret)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::dna_sequence::DNAsequence;
    use crate::engine::{
        AdapterCaptureProtectionMode, AdapterCaptureStyle, AdapterRestrictionCapturePlan,
        ConstructObjective, GentleEngine, ProjectState,
    };
    use crate::engine_shell::execute_shell_command;
    use crate::test_support::{
        decision_trace_fixture_state, transcript_assay_panel_adapter_fixture,
        write_demo_jaspar_pfm, write_demo_pool_json, write_demo_rebase_withrefm,
    };
    use std::fs;
    use tempfile::tempdir;

    #[test]
    fn lua_protein_expression_handoff_matches_shell_oracle_without_state_or_file_changes() {
        use crate::test_support::protein_expression as fixture;
        let temp = tempdir().unwrap();
        let path = temp.path().join("expression review's \u{3bc}.json");
        fixture::fixture_state()
            .save_to_path(path.to_str().unwrap())
            .unwrap();
        let before = fs::read(&path).unwrap();
        let state = ProjectState::load_from_path(path.to_str().unwrap()).unwrap();
        let interface = LuaInterface::new();
        interface.register_rust_functions().unwrap();
        let lua = interface.lua();
        lua.globals()
            .set("project_path", path.to_str().unwrap())
            .unwrap();
        lua.load("project = load_project(project_path)")
            .exec()
            .unwrap();
        lua.load(r#"
            for _, row in ipairs(capabilities().capability_registry) do
              if row.name == 'planning protein-expression-handoff' then
                signature = row.input_schema['x-gentle-usage-by-interface'].lua
              end
            end
            assert(type(_G[signature:match('^([^%(]+)')]) == 'function', 'Missing discovered Lua export')
        "#).exec().unwrap();
        for mut options in fixture::cases() {
            for format in ["json", "text"] {
                options["format"] = json!(format);
                let expected = fixture::oracle(&state, &options);
                let project: Value = lua.globals().get("project").unwrap();
                let actual = LuaInterface::protein_expression_handoff(
                    lua,
                    project,
                    lua.to_value(&options).unwrap(),
                )
                .unwrap();
                assert_eq!(
                    fixture::canonical(actual),
                    fixture::canonical(expected.clone())
                );
                lua.globals()
                    .set("options", lua.to_value(&options).unwrap())
                    .unwrap();
                lua.load("report = protein_expression_handoff(project, options)")
                    .exec()
                    .unwrap();
                let actual: serde_json::Value = lua
                    .from_value(lua.globals().get::<Value>("report").unwrap())
                    .unwrap();
                assert_eq!(fixture::canonical(actual), fixture::canonical(expected));
            }
        }
        // Literal REPL tables, not serde-created array metatables: false and
        // empty reviewed lists must survive direct typed nested decoding.
        lua.load(r#"
            literal = {seq_id='expression_review_product', provider='geneart', objective={required_capabilities={}}, requirements={schema='gentle.protein_expression_requirements.v1', folding={}, outsourcing={allowed=false, approved_providers={}}, notes={}, reviewed_at_unix_ms=42}}
            report = protein_expression_handoff(project, literal)
        "#).exec().unwrap();
        let expected = fixture::oracle(
            &state,
            &json!({
                "seq_id":fixture::PRODUCT,"provider":"geneart","objective":{"required_capabilities":[]},
                "requirements":{"schema":"gentle.protein_expression_requirements.v1","folding":{},"outsourcing":{"allowed":false,"approved_providers":[]},"notes":[],"reviewed_at_unix_ms":42}
            }),
        );
        let actual: serde_json::Value = lua
            .from_value(lua.globals().get::<Value>("report").unwrap())
            .unwrap();
        assert_eq!(actual["requirements"]["outsourcing"]["allowed"], false);
        assert_eq!(
            actual["requirements"]["folding"]["required_ptms"],
            json!([])
        );
        assert_eq!(actual["provider_binding"]["status"], "withheld");
        assert_eq!(fixture::canonical(actual), fixture::canonical(expected));
        // The tutorial uses separate one-line REPL chunks and global variables.
        lua.load("inhouse = {schema = 'gentle.protein_expression_requirements.v1', outsourcing = {allowed = false, approved_providers = {}}}").exec().unwrap();
        lua.load("report = protein_expression_handoff(project, {seq_id = 'expression_review_product', requirements = inhouse, provider = 'geneart'})").exec().unwrap();
        let actual: serde_json::Value = lua
            .from_value(lua.globals().get::<Value>("report").unwrap())
            .unwrap();
        let expected = fixture::oracle(
            &state,
            &json!({
                "seq_id":fixture::PRODUCT,"provider":"geneart",
                "requirements":{"schema":"gentle.protein_expression_requirements.v1","outsourcing":{"allowed":false,"approved_providers":[]}}
            }),
        );
        assert_eq!(fixture::canonical(actual), fixture::canonical(expected));
        for line in [
            "report = protein_expression_handoff(project)",
            "report = protein_expression_handoff(project, {})",
        ] {
            lua.load(line).exec().unwrap();
            let actual: serde_json::Value = lua
                .from_value(lua.globals().get::<Value>("report").unwrap())
                .unwrap();
            assert_eq!(
                fixture::canonical(actual),
                fixture::canonical(fixture::oracle(&state, &json!({})))
            );
        }
        let after: ProjectState = lua
            .from_value(lua.globals().get::<Value>("project").unwrap())
            .unwrap();
        assert_eq!(
            serde_json::to_value(after).unwrap(),
            serde_json::to_value(&state).unwrap()
        );
        assert_eq!(fs::read(&path).unwrap(), before);
        assert_eq!(fs::read_dir(temp.path()).unwrap().count(), 1);
    }

    #[test]
    fn lua_protein_expression_handoff_rejects_unknown_null_path_and_invalid_options() {
        use crate::test_support::protein_expression as fixture;
        let temp = tempdir().unwrap();
        let path = temp.path().join("review.json");
        fixture::fixture_state()
            .save_to_path(path.to_str().unwrap())
            .unwrap();
        let before = fs::read(&path).unwrap();
        let state = ProjectState::load_from_path(path.to_str().unwrap()).unwrap();
        let interface = LuaInterface::new();
        interface.register_rust_functions().unwrap();
        let lua = interface.lua();
        lua.globals()
            .set("project_path", path.to_str().unwrap())
            .unwrap();
        lua.load("project = load_project(project_path)")
            .exec()
            .unwrap();
        for options in json!([
            [], true, "@private.json", {"confirm":true}, {"format":"yaml"},
            {"profile_scope":"global"}, {"provider":true}, {"provider":""},
            {"requirements":null}, {"objective":null}, {"format":null},
            {"requirements":"@private.json"}, {"objective":"existing.json"},
            {"requirements":[]}, {"objective":[]},
            {"requirements":{"schema":"gentle.protein_expression_requirements.v1","invented":true}}
        ])
        .as_array()
        .unwrap()
        {
            lua.globals()
                .set("invalid", lua.to_value(options).unwrap())
                .unwrap();
            let error = lua
                .load("return protein_expression_handoff(project, invalid)")
                .eval::<Value>()
                .unwrap_err();
            assert!(
                error.to_string().contains("\"code\":\"InvalidInput\""),
                "{error}"
            );
        }
        lua.globals().set("null_sentinel", Value::NULL).unwrap();
        for call in [
            "return protein_expression_handoff()",
            "return protein_expression_handoff(nil, {})",
            "return protein_expression_handoff(project, null_sentinel)",
            "return protein_expression_handoff(project, {requirements=null_sentinel})",
            "return protein_expression_handoff(project, {objective=null_sentinel})",
        ] {
            let error = lua.load(call).eval::<Value>().unwrap_err();
            assert!(
                error.to_string().contains("\"code\":\"InvalidInput\""),
                "{error}"
            );
        }
        let after: ProjectState = lua
            .from_value(lua.globals().get::<Value>("project").unwrap())
            .unwrap();
        assert_eq!(
            serde_json::to_value(after).unwrap(),
            serde_json::to_value(&state).unwrap()
        );
        assert_eq!(fs::read(&path).unwrap(), before);
        assert_eq!(fs::read_dir(temp.path()).unwrap().count(), 1);
    }

    fn lifecycle_output_state_json(lua: &Lua, global: &str) -> serde_json::Value {
        let output: mlua::Table = lua.globals().get(global).unwrap();
        let state: ProjectState = lua
            .from_value(output.get::<Value>("state").unwrap())
            .unwrap();
        serde_json::to_value(state).unwrap()
    }

    #[test]
    fn junction_assessment_lua_vm_assess_and_inspect_match_engine_without_project_writes() {
        let td = tempdir().unwrap();
        let (engine, mut request) = GentleEngine::observed_junctions_test_fixture(td.path());
        let mut expected = engine
            .assess_observed_splice_junctions(request.clone(), &mut |_| true)
            .unwrap();
        request.output_dir = td
            .path()
            .join("Lua junction's result")
            .display()
            .to_string();
        let project = td.path().join("Lua project's state.json");
        engine
            .state()
            .save_to_path(project.to_str().unwrap())
            .unwrap();
        let before = fs::read(&project).unwrap();
        let expected_state = serde_json::to_value(engine.state()).unwrap();
        let interface = LuaInterface::new();
        interface.register_rust_functions().unwrap();
        let lua = interface.lua();
        lua.globals()
            .set("project", project.to_str().unwrap())
            .unwrap();
        let operation = crate::engine::Operation::AssessObservedSpliceJunctions {
            request: Box::new(request.clone()),
        };
        lua.globals()
            .set("operation", serde_json::to_string(&operation).unwrap())
            .unwrap();
        lua.load("input = load_project(project); assessed = apply_operation(input, operation)")
            .exec()
            .unwrap();
        let output: serde_json::Value = lua
            .from_value(lua.globals().get::<Value>("assessed").unwrap())
            .unwrap();
        let mut actual: crate::engine::ObservedSpliceJunctionAssessmentReport =
            serde_json::from_value(output["result"]["observed_splice_junctions"].clone()).unwrap();
        assert_eq!(actual.status, "completed");
        assert_ne!(actual.request_sha256, expected.request_sha256);
        let binding =
            GentleEngine::observed_splice_junction_result_binding(&request, &actual).unwrap();
        // Normalize only the fresh output location and its two envelope hashes.
        for report in [&mut actual, &mut expected] {
            report.request.output_dir.clear();
            report.request_sha256.clear();
            report.content_sha256.clear();
        }
        assert_eq!(
            serde_json::to_value(actual).unwrap(),
            serde_json::to_value(expected).unwrap()
        );
        assert_eq!(lifecycle_output_state_json(lua, "assessed"), expected_state);
        let expected = GentleEngine::inspect_observed_splice_junctions(
            &binding.report_path,
            Some(&binding),
            "junction_assessment.tsv",
            1,
            true,
        )
        .unwrap();
        let operation = crate::engine::Operation::InspectObservedSpliceJunctions {
            path: binding.report_path.clone(),
            expected_result: Some(Box::new(binding)),
            table: "junction_assessment.tsv".into(),
            rows: 1,
            verify_artifacts: true,
        };
        lua.globals()
            .set("operation", serde_json::to_string(&operation).unwrap())
            .unwrap();
        lua.load("inspected = apply_operation(input, operation)")
            .exec()
            .unwrap();
        let output: serde_json::Value = lua
            .from_value(lua.globals().get::<Value>("inspected").unwrap())
            .unwrap();
        let actual: crate::engine::ObservedSpliceJunctionInspection =
            serde_json::from_value(output["result"]["observed_splice_junction_inspection"].clone())
                .unwrap();
        assert_eq!(
            serde_json::to_value(actual).unwrap(),
            serde_json::to_value(expected).unwrap()
        );
        assert_eq!(
            lifecycle_output_state_json(lua, "inspected"),
            expected_state
        );
        let input: ProjectState = lua
            .from_value(lua.globals().get::<Value>("input").unwrap())
            .unwrap();
        assert_eq!(serde_json::to_value(input).unwrap(), expected_state);
        assert_eq!(fs::read(&project).unwrap(), before);
    }

    #[test]
    fn candidate_store_unresolved_lua_load_and_save_refuse_without_io() {
        let td = tempdir().unwrap();
        let target = td.path().join("absent folder's name/project.json");
        let mut state = ProjectState::default();
        state.metadata.insert(
            "candidate_sets_load_warning".into(),
            serde_json::json!({"message":"synthetic legacy lost reference"}),
        );
        let source = td.path().join("source's project.json");
        let before = serde_json::to_vec(&state).unwrap();
        std::fs::write(&source, &before).unwrap();
        let interface = LuaInterface::new();
        interface.register_rust_functions().unwrap();
        let lua = interface.lua();
        lua.globals()
            .set("source", source.to_str().unwrap())
            .unwrap();
        lua.globals()
            .set("target", target.to_str().unwrap())
            .unwrap();
        lua.load(
            r#"
            input = load_project(source)
            for _, destination in ipairs({source, target}) do
                local ok, err = pcall(save_project, input, destination)
                assert(not ok and tostring(err):find('candidate_store_unavailable', 1, true))
            end
        "#,
        )
        .exec()
        .unwrap();
        let retained: ProjectState = lua
            .from_value(lua.globals().get::<Value>("input").unwrap())
            .unwrap();
        assert_eq!(
            serde_json::to_value(retained).unwrap(),
            serde_json::to_value(state).unwrap()
        );
        assert_eq!(std::fs::read(&source).unwrap(), before);
        assert!(!target.parent().unwrap().exists());
    }

    #[test]
    fn lifecycle_slice3_lua_runtime_preserves_state_and_legacy_controls() {
        use crate::engine::lifecycle_slice3_tests as fixture;
        let interface = LuaInterface::new();
        interface.register_rust_functions().unwrap();
        let lua = interface.lua();
        let state = fixture::state();
        let expected = serde_json::to_value(&state).unwrap();
        lua.globals()
            .set("input", lua.to_value(&state).unwrap())
            .unwrap();
        for op in [
            fixture::plan(None, false),
            fixture::plan(None, true),
            fixture::snv(),
        ] {
            lua.globals()
                .set("request", serde_json::to_string(&op).unwrap())
                .unwrap();
            lua.load("out = apply_operation(input, request)")
                .exec()
                .unwrap();
            assert_eq!(lifecycle_output_state_json(lua, "out"), expected);
        }
        for (covered, ops) in [
            (true, vec![fixture::snv(), fixture::plan(None, true)]),
            (true, vec![fixture::plan(None, false), fixture::snv()]),
            (false, vec![]),
            (false, vec![fixture::snv(), fixture::create()]),
        ] {
            let wf = Workflow {
                run_id: "synthetic-lua".into(),
                ops,
            };
            lua.globals()
                .set("request", serde_json::to_string(&wf).unwrap())
                .unwrap();
            lua.load("out = apply_workflow(input, request)")
                .exec()
                .unwrap();
            assert_eq!(lifecycle_output_state_json(lua, "out") == expected, covered);
        }
        let mut invalid = fixture::plan(None, true);
        if let Operation::PlanDnaSequenceDesign { request, .. } = &mut invalid {
            request.target = gentle_protocol::sequence_design::DnaDesignTarget::LoadedSequence {
                seq_id: "missing".into(),
            };
        }
        lua.globals()
            .set("request", serde_json::to_string(&invalid).unwrap())
            .unwrap();
        assert!(
            lua.load("out = apply_operation(input, request)")
                .exec()
                .is_err()
        );
        let unchanged: ProjectState = lua
            .from_value(lua.globals().get::<Value>("input").unwrap())
            .unwrap();
        assert_eq!(serde_json::to_value(unchanged).unwrap(), expected);
    }

    #[test]
    fn lifecycle_slice3_lua_opaque_agent_plan_keeps_legacy_construction() {
        use crate::engine::lifecycle_slice3_tests as fixture;
        let plan = serde_json::json!({"schema":"gentle.agent_plan_result.v1","assistant_message":"synthetic",
            "questions":[],"candidates":[{"candidate_id":"inspect","title":"Synthetic inspection","rationale":"legacy wrapper control",
            "kind":"shell","mutating":false,"requires_confirmation":false,"execution_mode":"auto",
            "shell_command":format!("op {}",crate::engine_shell::shell_quote(&serde_json::to_string(&fixture::snv()).unwrap()))}]});
        let input = fixture::state();
        let out = LuaInterface::execute_agent_plan(
            Some(input.clone()),
            plan.to_string(),
            "inspect".into(),
            Some(true),
        )
        .unwrap();
        assert_ne!(
            serde_json::to_value(out.state).unwrap(),
            serde_json::to_value(input).unwrap(),
            "opaque wrapper intentionally still repairs on construction"
        );
    }

    #[test]
    fn lifecycle_slice4_lua_runtime_state_only_writer_is_fresh_only() {
        use crate::engine::lifecycle_slice3_tests as fixture;
        let td = tempdir().unwrap();
        let output = td.path().join("script-state.json");
        let operation = fixture::plan(Some(output.display().to_string()), false);
        let interface = LuaInterface::new();
        interface.register_rust_functions().unwrap();
        let lua = interface.lua();
        let state = fixture::state();
        let expected = serde_json::to_value(&state).unwrap();
        lua.globals()
            .set("input", lua.to_value(&state).unwrap())
            .unwrap();
        lua.globals()
            .set("operation", serde_json::to_string(&operation).unwrap())
            .unwrap();
        lua.load("out = apply_operation(input, operation)")
            .exec()
            .unwrap();
        assert_eq!(lifecycle_output_state_json(lua, "out"), expected);
        lua.globals()
            .set(
                "empty_workflow",
                serde_json::to_string(&Workflow {
                    run_id: "synthetic-negative-oracle".into(),
                    ops: vec![],
                })
                .unwrap(),
            )
            .unwrap();
        lua.load("legacy = apply_workflow(input, empty_workflow)")
            .exec()
            .unwrap();
        assert_ne!(
            lifecycle_output_state_json(lua, "legacy"),
            expected,
            "the same typed oracle must detect legacy construction repair"
        );
        let before = fs::read(&output).unwrap();
        let error = lua
            .load("out = apply_operation(input, operation)")
            .exec()
            .unwrap_err();
        assert!(error.to_string().contains("destination_exists"));
        assert_eq!(fs::read(output).unwrap(), before);
        let unchanged: ProjectState = lua
            .from_value(lua.globals().get::<Value>("input").unwrap())
            .unwrap();
        assert_eq!(serde_json::to_value(unchanged).unwrap(), expected);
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

    struct JasparReloadResetGuard;

    impl Drop for JasparReloadResetGuard {
        fn drop(&mut self) {
            crate::tf_motifs::reload();
        }
    }

    fn lock_jaspar_registry_for_test() -> std::sync::MutexGuard<'static, ()> {
        crate::tf_motifs::test_registry_lock()
            .lock()
            .unwrap_or_else(|poisoned| poisoned.into_inner())
    }

    #[test]
    fn alignment_adapter_parity_lua_vm() {
        let state = ProjectState::default();
        let lua = LuaInterface::new();
        lua.register_rust_functions().unwrap();
        let vm = lua.lua();
        vm.globals().set("project", vm.to_value(&state).unwrap()).unwrap();
        for (operation, expected) in crate::test_support::alignment_parity_cases() {
            vm.globals().set("op_json", operation.to_string()).unwrap();
            let out: Value = vm.load("return apply_operation(project, op_json)").eval().unwrap();
            let out: serde_json::Value = vm.from_value(out).unwrap();
            let report: gentle_protocol::SequenceAlignmentReport =
                serde_json::from_value(out["result"]["sequence_alignment"].clone()).unwrap();
            assert_eq!(serde_json::to_value(report).unwrap(), expected);
            let returned: ProjectState = serde_json::from_value(out["state"].clone()).unwrap();
            assert_eq!(serde_json::to_value(returned).unwrap(), serde_json::to_value(&state).unwrap());
        }
    }

    #[test]
    fn termination_lua_adapter_matches_engine_without_state_changes() {
        use gentle_protocol::transcription_termination::*;
        // Synthetic hairpin followed by T tract, recreated inline; used solely
        // for shared adapter/report parity, not a validated biological example.
        let mut state = ProjectState::default();
        state.sequences.insert(
            "termination_toy".into(),
            crate::dna_sequence::DNAsequence::from_sequence("GCGCGCAAAAGCGCGCTTTTTTTT").unwrap(),
        );
        let before = serde_json::to_value(&state).unwrap();
        let operation = Operation::ScreenTranscriptionTermination {
            request: TerminationScreenRequest {
                seq_id: "termination_toy".into(),
                host: "bacteria".into(),
                polymerase: "bacterial_rnap".into(),
                bacterial_intrinsic: true,
                ..Default::default()
            },
            path: None,
        };
        let mut oracle = GentleEngine::from_state(state.clone());
        let expected = oracle
            .apply(operation.clone())
            .unwrap()
            .transcription_termination_screen
            .unwrap();
        assert!(!expected.rows.is_empty());
        let lua = LuaInterface::new();
        lua.register_rust_functions().unwrap();
        lua.lua()
            .globals()
            .set("state_in", lua.lua().to_value(&state).unwrap())
            .unwrap();
        lua.lua()
            .globals()
            .set("op_json", serde_json::to_string(&operation).unwrap())
            .unwrap();
        lua.lua()
            .load("out = apply_operation(state_in, op_json)")
            .exec()
            .unwrap();
        let out: Value = lua.lua().globals().get("out").unwrap();
        let out: serde_json::Value = lua.lua().from_value(out).unwrap();
        // Lua omits nil-valued optional keys. Compare the decoded project,
        // preserving the typed engine contract rather than JSON null spelling.
        let returned: ProjectState = serde_json::from_value(out["state"].clone()).unwrap();
        assert_eq!(serde_json::to_value(returned).unwrap(), before);
        assert_eq!(
            out["result"]["transcription_termination_screen"]["content_sha256"],
            expected.content_sha256
        );
    }

    #[test]
    fn observed_sam_lua_operation_preserves_portable_report_and_project_content() {
        let (_root, request) = GentleEngine::observed_sam_test_fixture();
        let state = ProjectState::default();
        let before = serde_json::to_value(&state).unwrap();
        let operation = Operation::SummarizeObservedTranscriptStructuresFromSam {
            request: Box::new(request.clone()),
        };
        let lua = LuaInterface::new();
        lua.register_rust_functions().unwrap();
        lua.lua().globals().set("state_in", lua.lua().to_value(&state).unwrap()).unwrap();
        lua.lua().globals().set("op_json", serde_json::to_string(&operation).unwrap()).unwrap();
        lua.lua().load("out = apply_operation(state_in, op_json)").exec().unwrap();
        let out: Value = lua.lua().globals().get("out").unwrap();
        let out: serde_json::Value = lua.lua().from_value(out).unwrap();
        assert_eq!(out["state"], before);
        let report: crate::engine::ObservedSamReport = serde_json::from_value(out["result"]["observed_sam_structures"].clone()).unwrap();
        assert_eq!(report.counts.as_ref().unwrap().query_units, 4);
        let binding = GentleEngine::observed_sam_result_binding(&request, &report).unwrap();
        for source in [&request.sam, &request.manifest, &request.dictionary] {
            std::fs::remove_file(&source.path).unwrap();
        }
        let operation = Operation::InspectObservedTranscriptStructuresFromSam {
            path: binding.report_path.clone(), expected_result: Some(Box::new(binding)),
            table: "query_structures.tsv".into(), rows: 1, verify_artifacts: true,
        };
        lua.lua().globals().set("op_json", serde_json::to_string(&operation).unwrap()).unwrap();
        lua.lua().load("out = apply_operation(state_in, op_json)").exec().unwrap();
        let out: Value = lua.lua().globals().get("out").unwrap();
        let out: serde_json::Value = lua.lua().from_value(out).unwrap();
        assert_eq!(out["result"]["observed_sam_inspection"]["rows"].as_array().unwrap().len(), 1);
        assert_eq!(out["state"], before);
    }

    #[test]
    fn read_end_lua_runtime_inspection_preserves_state_and_matches_saved_engine_page() {
        let (root, report, view) = crate::rna_read_ends::saved_read_end_test_fixture();
        let legacy = crate::rna_read_ends::Command::Inspect { report, view };
        for (_root, command) in [
            (root, legacy),
            crate::rna_read_ends::saved_locus_inspection_fixture(),
        ] {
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
            let state = ProjectState::default();
            let before = serde_json::to_value(&state).unwrap();
            let lua = LuaInterface::new();
            lua.register_rust_functions().unwrap();
            lua.lua()
                .globals()
                .set("state_in", lua.lua().to_value(&state).unwrap())
                .unwrap();
            lua.lua()
                .globals()
                .set("operation", serde_json::to_string(&operation).unwrap())
                .unwrap();
            lua.lua()
                .load("result = apply_operation(state_in,operation)")
                .exec()
                .unwrap();
            let value: Value = lua.lua().globals().get("result").unwrap();
            let result: serde_json::Value = lua.lua().from_value(value).unwrap();
            assert_eq!(result["state"], before);
            assert_eq!(result["result"]["rna_read_ends"], expected);
        }
    }

    #[test]
    fn primer_inventory_lua_vm_matches_engine_and_keeps_source_file() {
        let (state, inspect, track) = crate::engine::primer_inventory_adapter_fixture();
        let dir = tempdir().unwrap();
        let path = dir.path().join("primer inventory.json");
        state.save_to_path(path.to_str().unwrap()).unwrap();
        let before = fs::read(&path).unwrap();
        let persisted = ProjectState::load_from_path(path.to_str().unwrap()).unwrap();
        let mut inspection_engine =
            GentleEngine::from_state_for(persisted.clone(), LifecycleRequest::Operation(&inspect));
        let mut change_engine =
            GentleEngine::from_state_for(persisted, LifecycleRequest::Operation(&track));
        let expected_inspection = inspection_engine
            .apply(inspect.clone())
            .unwrap()
            .primer_inventory
            .unwrap();
        let expected_write = change_engine
            .apply(track.clone())
            .unwrap()
            .primer_inventory
            .unwrap();
        let interface = LuaInterface::new();
        interface.register_rust_functions().unwrap();
        let lua = interface.lua();
        lua.globals()
            .set("project", path.to_str().unwrap())
            .unwrap();
        for (name, op) in [("inspect_json", inspect), ("track_json", track)] {
            lua.globals()
                .set(name, serde_json::to_string(&op).unwrap())
                .unwrap();
        }
        lua.load(
            "input = load_project(project); inspected = apply_operation(input, inspect_json); written = apply_operation(inspected.state, track_json)"
        ).exec().unwrap();
        let reports = [
            ("inspected", expected_inspection, inspection_engine.state()),
            ("written", expected_write, change_engine.state()),
        ];
        for (name, report, expected) in reports {
            let actual: serde_json::Value = lua
                .from_value(lua.globals().get::<Value>(name).unwrap())
                .unwrap();
            assert_eq!(
                actual["result"]["primer_inventory"],
                serde_json::to_value(report).unwrap()
            );
            let actual_state: ProjectState =
                serde_json::from_value(actual["state"].clone()).unwrap();
            assert_eq!(
                serde_json::to_value(actual_state).unwrap(),
                serde_json::to_value(expected).unwrap()
            );
        }
        assert_eq!(fs::read(path).unwrap(), before);
    }

    #[test]
    fn lua_apply_operation_runs_full_transcript_assay_panel_contract() {
        let (state, operation) = transcript_assay_panel_adapter_fixture();
        let lua = LuaInterface::new();
        lua.register_rust_functions()
            .expect("register rust functions");
        lua.lua()
            .globals()
            .set(
                "state_in",
                lua.lua().to_value(&state).expect("serialize project state"),
            )
            .expect("set project state");
        lua.lua()
            .globals()
            .set(
                "op_json",
                serde_json::to_string(&operation).expect("serialize transcript assay operation"),
            )
            .expect("set operation JSON");
        lua.lua()
            .load("out = apply_operation(state_in, op_json)")
            .exec()
            .expect("Lua apply_operation transcript assay panel");
        let out_value: Value = lua.lua().globals().get("out").expect("out value");
        let out_json: serde_json::Value = lua
            .lua()
            .from_value(out_value)
            .expect("Lua output JSON conversion");
        assert_eq!(
            out_json["result"]["transcript_assay_panel"]["schema"].as_str(),
            Some("gentle.transcript_assay_panel.v2")
        );
        assert_eq!(
            out_json["result"]["transcript_assay_panel"]["assay_kind"].as_str(),
            Some("endpoint_rt_pcr")
        );
        assert!(out_json["state"]["metadata"]["primer_design_reports"].is_object());
    }

    #[test]
    fn transcript_assay_panel_multi_lua_reads_through_apply_operation() {
        let interface = LuaInterface::new();
        interface.register_rust_functions().unwrap();
        let lua = interface.lua();
        lua.globals()
            .set("project", lua.to_value(&ProjectState::default()).unwrap())
            .unwrap();
        let op =
            crate::engine::Operation::ListTranscriptAssayPanelMultiReferenceSpecificitySummaries {};
        lua.globals()
            .set("list_op", serde_json::to_string(&op).unwrap())
            .unwrap();
        let op =
            crate::engine::Operation::GetTranscriptAssayPanelMultiReferenceSpecificitySummary {
                summary_id: "unknown".into(),
            };
        lua.globals()
            .set("show_op", serde_json::to_string(&op).unwrap())
            .unwrap();
        lua.load("out=apply_operation(project,list_op); assert(out.result ~= nil); local ok,err=pcall(apply_operation,out.state,show_op); assert(not ok and string.find(tostring(err),'Unknown panel multi',1,true))").exec().unwrap();
    }

    #[test]
    fn lua_apply_operation_imports_primer_specificity_handoff() {
        let temp = tempdir().expect("tempdir");
        let operation = crate::test_support::primer_specificity_import_adapter_fixture(temp.path());
        let lua = LuaInterface::new();
        lua.register_rust_functions()
            .expect("register rust functions");
        lua.lua()
            .globals()
            .set(
                "state_in",
                lua.lua()
                    .to_value(&ProjectState::default())
                    .expect("serialize project state"),
            )
            .expect("set project state");
        lua.lua()
            .globals()
            .set(
                "op_json",
                serde_json::to_string(&operation).expect("serialize specificity import operation"),
            )
            .expect("set operation JSON");
        lua.lua()
            .load("out = apply_operation(state_in, op_json)")
            .exec()
            .expect("Lua apply_operation specificity import");
        let out_value: Value = lua.lua().globals().get("out").expect("out value");
        let out_json: serde_json::Value = lua
            .lua()
            .from_value(out_value)
            .expect("Lua output JSON conversion");
        assert_eq!(
            out_json["result"]["primer_specificity_report"]["schema"].as_str(),
            Some("gentle.primer_specificity_report.v4")
        );
    }

    #[test]
    fn lua_sync_rebase_wrapper_writes_snapshot() {
        let td = tempdir().expect("tempdir");
        let input_path = write_demo_rebase_withrefm(td.path());
        let output_path = td.path().join("rebase.json");
        let report = LuaInterface::sync_rebase(
            input_path.to_string_lossy().to_string(),
            Some(output_path.to_string_lossy().to_string()),
            Some(true),
        )
        .expect("sync rebase");
        assert_eq!(report.resource, "rebase-commercial");
        assert_eq!(report.item_count, 1);
        assert!(output_path.exists());
    }

    #[test]
    fn lua_sync_jaspar_wrapper_writes_snapshot() {
        let _serial = lock_jaspar_registry_for_test();
        crate::tf_motifs::reload();
        let _reset = JasparReloadResetGuard;

        let td = tempdir().expect("tempdir");
        let input_path = write_demo_jaspar_pfm(td.path());
        let output_path = td.path().join("motifs.json");
        let report = LuaInterface::sync_jaspar(
            input_path.to_string_lossy().to_string(),
            Some(output_path.to_string_lossy().to_string()),
        )
        .expect("sync jaspar");
        assert_eq!(report.resource, "jaspar");
        assert_eq!(report.item_count, 1);
        assert!(output_path.exists());
    }

    #[test]
    fn lua_import_pool_wrapper_loads_member_into_state() {
        let td = tempdir().expect("tempdir");
        let pool_path = write_demo_pool_json(td.path());
        let out = LuaInterface::import_pool(
            ProjectState::default(),
            pool_path.to_string_lossy().to_string(),
            Some("lua_pool".to_string()),
        )
        .expect("import pool");
        assert!(out.state_changed);
        assert_eq!(out.output["pool_id"].as_str(), Some("demo_pool"));
        assert_eq!(out.output["member_count"].as_u64(), Some(1));
        let imported_ids = out
            .output
            .get("imported_ids")
            .and_then(|v| v.as_array())
            .expect("imported_ids array");
        assert_eq!(imported_ids.len(), 1);
        let imported_id = imported_ids[0].as_str().expect("imported id string");
        assert!(out.state.sequences.contains_key(imported_id));
    }

    #[test]
    fn lua_sync_rebase_wrapper_matches_shared_shell_report() {
        let td = tempdir().expect("tempdir");
        let input_path = write_demo_rebase_withrefm(td.path());
        let output_path = td.path().join("rebase.json");

        let wrapper_report = LuaInterface::sync_rebase(
            input_path.to_string_lossy().to_string(),
            Some(output_path.to_string_lossy().to_string()),
            Some(true),
        )
        .expect("wrapper sync rebase");

        let mut engine = GentleEngine::from_state(ProjectState::default());
        let shell_run = execute_shell_command(
            &mut engine,
            &ShellCommand::ResourcesSyncRebase {
                input: input_path.to_string_lossy().to_string(),
                output: Some(output_path.to_string_lossy().to_string()),
                commercial_only: true,
            },
        )
        .expect("shell sync rebase");
        let shell_report =
            LuaInterface::sync_report_from_shell_output(shell_run.output, "resources shell rebase")
                .expect("shell report");

        assert_eq!(
            serde_json::to_value(wrapper_report).expect("serialize wrapper report"),
            serde_json::to_value(shell_report).expect("serialize shell report")
        );
    }

    #[test]
    fn lua_sync_jaspar_wrapper_matches_shared_shell_report() {
        let _serial = lock_jaspar_registry_for_test();
        crate::tf_motifs::reload();
        let _reset = JasparReloadResetGuard;

        let td = tempdir().expect("tempdir");
        let input_path = write_demo_jaspar_pfm(td.path());
        let output_path = td.path().join("motifs.json");

        let wrapper_report = LuaInterface::sync_jaspar(
            input_path.to_string_lossy().to_string(),
            Some(output_path.to_string_lossy().to_string()),
        )
        .expect("wrapper sync jaspar");

        let mut engine = GentleEngine::from_state(ProjectState::default());
        let shell_run = execute_shell_command(
            &mut engine,
            &ShellCommand::ResourcesSyncJaspar {
                input: input_path.to_string_lossy().to_string(),
                output: Some(output_path.to_string_lossy().to_string()),
            },
        )
        .expect("shell sync jaspar");
        let shell_report =
            LuaInterface::sync_report_from_shell_output(shell_run.output, "resources shell jaspar")
                .expect("shell report");

        assert_eq!(
            serde_json::to_value(wrapper_report).expect("serialize wrapper report"),
            serde_json::to_value(shell_report).expect("serialize shell report")
        );
    }

    #[test]
    fn lua_import_pool_wrapper_matches_shared_shell_output_and_state() {
        let td = tempdir().expect("tempdir");
        let pool_path = write_demo_pool_json(td.path());

        let wrapper = LuaInterface::import_pool(
            ProjectState::default(),
            pool_path.to_string_lossy().to_string(),
            Some("lua_pool".to_string()),
        )
        .expect("wrapper import pool");

        let mut shell_engine = GentleEngine::from_state(ProjectState::default());
        let shell_run = execute_shell_command(
            &mut shell_engine,
            &ShellCommand::ImportPool {
                input: pool_path.to_string_lossy().to_string(),
                prefix: "lua_pool".to_string(),
            },
        )
        .expect("shell import pool");

        assert_eq!(wrapper.state_changed, shell_run.state_changed);
        assert_eq!(wrapper.output, shell_run.output);
        assert_eq!(
            wrapper
                .state
                .sequences
                .keys()
                .cloned()
                .collect::<std::collections::BTreeSet<_>>(),
            shell_engine
                .state()
                .sequences
                .keys()
                .cloned()
                .collect::<std::collections::BTreeSet<_>>(),
            "wrapper and shared-shell import_pool should yield same sequence ids"
        );
    }

    #[test]
    fn lua_list_agent_systems_wrapper_reads_catalog() {
        let td = tempdir().expect("tempdir");
        let catalog_path = td.path().join("agents.json");
        fs::write(
            &catalog_path,
            r#"{
  "schema": "gentle.agent_systems.v1",
  "systems": [
    { "id": "builtin_echo", "label": "Built-in Echo", "transport": "builtin_echo" }
  ]
}"#,
        )
        .expect("write agent catalog");
        let out =
            LuaInterface::list_agent_systems(Some(catalog_path.to_string_lossy().to_string()))
                .expect("list agent systems");
        assert_eq!(out["schema"].as_str(), Some("gentle.agent_systems_list.v1"));
        assert_eq!(out["system_count"].as_u64(), Some(1));
        assert_eq!(out["systems"][0]["id"].as_str(), Some("builtin_echo"));
    }

    #[test]
    fn lua_ask_agent_system_wrapper_uses_builtin_echo() {
        let td = tempdir().expect("tempdir");
        let catalog_path = td.path().join("agents.json");
        fs::write(
            &catalog_path,
            r#"{
  "schema": "gentle.agent_systems.v1",
  "systems": [
    { "id": "builtin_echo", "label": "Built-in Echo", "transport": "builtin_echo" }
  ]
}"#,
        )
        .expect("write agent catalog");
        let out = LuaInterface::ask_agent_system(
            Some(ProjectState::default()),
            "builtin_echo".to_string(),
            "hello".to_string(),
            Some(catalog_path.to_string_lossy().to_string()),
            Some(false),
            Some(false),
            Some(vec![]),
            Some(true),
        )
        .expect("ask agent");
        assert!(!out.state_changed);
        assert_eq!(
            out.output["schema"].as_str(),
            Some("gentle.agent_ask_result.v1")
        );
        assert_eq!(
            out.output["invocation"]["system_id"].as_str(),
            Some("builtin_echo")
        );
    }

    #[test]
    fn lua_plan_agent_system_wrapper_uses_builtin_echo() {
        let td = tempdir().expect("tempdir");
        let catalog_path = td.path().join("agents.json");
        fs::write(
            &catalog_path,
            r#"{
  "schema": "gentle.agent_systems.v1",
  "systems": [
    { "id": "builtin_echo", "label": "Built-in Echo", "transport": "builtin_echo" }
  ]
}"#,
        )
        .expect("write agent catalog");
        let out = LuaInterface::plan_agent_system(
            Some(ProjectState::default()),
            "builtin_echo".to_string(),
            "auto: state-summary".to_string(),
            Some(catalog_path.to_string_lossy().to_string()),
            Some(false),
            Some(1),
            Some(false),
        )
        .expect("plan agent");
        assert_eq!(out["schema"].as_str(), Some("gentle.agent_plan_result.v1"));
        assert_eq!(out["candidates"].as_array().map(Vec::len), Some(1));
        assert_eq!(
            out["candidates"][0]["shell_command"].as_str(),
            Some("state-summary")
        );
    }

    #[test]
    fn lua_execute_agent_plan_wrapper_runs_shell_candidate() {
        let plan = serde_json::json!({
            "schema": "gentle.agent_plan_result.v1",
            "assistant_message": "ready",
            "questions": [],
            "candidates": [
                {
                    "candidate_id": "candidate-1",
                    "title": "Set parameter",
                    "rationale": "test shell execution",
                    "kind": "shell",
                    "mutating": true,
                    "requires_confirmation": false,
                    "execution_mode": "auto",
                    "shell_command": "set-param max_fragments_per_container 123"
                }
            ]
        });
        let out = LuaInterface::execute_agent_plan(
            Some(ProjectState::default()),
            plan.to_string(),
            "candidate-1".to_string(),
            Some(false),
        )
        .expect("execute agent plan");
        assert!(out.state_changed);
        assert_eq!(
            out.output["schema"].as_str(),
            Some("gentle.agent_execution_result.v1")
        );
        assert_eq!(out.output["candidate_id"].as_str(), Some("candidate-1"));
    }

    #[test]
    fn lua_ask_agent_system_wrapper_accepts_nil_state() {
        let td = tempdir().expect("tempdir");
        let catalog_path = td.path().join("agents.json");
        fs::write(
            &catalog_path,
            r#"{
  "schema": "gentle.agent_systems.v1",
  "systems": [
    { "id": "builtin_echo", "label": "Built-in Echo", "transport": "builtin_echo" }
  ]
}"#,
        )
        .expect("write agent catalog");
        let out = LuaInterface::ask_agent_system(
            None,
            "builtin_echo".to_string(),
            "hello".to_string(),
            Some(catalog_path.to_string_lossy().to_string()),
            Some(false),
            Some(false),
            Some(vec![]),
            Some(true),
        )
        .expect("ask agent with nil state");
        assert!(!out.state_changed);
        assert_eq!(
            out.output["schema"].as_str(),
            Some("gentle.agent_ask_result.v1")
        );
        assert_eq!(
            out.output["invocation"]["system_id"].as_str(),
            Some("builtin_echo")
        );
    }

    #[test]
    fn lua_dotplot_svg_wrapper_is_registered() {
        let lua = LuaInterface::new();
        lua.register_rust_functions()
            .expect("register rust functions");
        lua.lua()
            .load("assert(type(render_dotplot_svg) == 'function')")
            .exec()
            .expect("render_dotplot_svg wrapper should be registered");
    }

    #[test]
    fn lua_primers_preflight_matches_shell_and_vm_without_mutating_settings() {
        let missing = crate::test_support::MissingToolFixture::new(
            "GENTLE_TEST_PRIMER3_PREFLIGHT",
            "primer3 missing",
        );
        let mut state = ProjectState::default();
        state.parameters.primer_design_backend = gentle_protocol::PrimerDesignBackend::Primer3;
        state.parameters.primer3_executable = missing.executable().into();
        let override_executable = format!("{}-override", missing.executable());
        let original = serde_json::to_value(&state).unwrap();
        let lua = LuaInterface::new();
        lua.register_rust_functions().unwrap();
        lua.lua()
            .globals()
            .set("project", lua.lua().to_value(&state).unwrap())
            .unwrap();
        lua.lua()
            .globals()
            .set("override_executable", override_executable.clone())
            .unwrap();
        for backend in [None, Some("baseline".to_string())] {
            let mut tokens = vec!["primers".into(), "preflight".into()];
            if let Some(backend) = &backend {
                tokens.extend([
                    "--backend".into(),
                    backend.clone(),
                    "--primer3-exec".into(),
                    override_executable.clone(),
                ]);
            }
            let command = crate::engine_shell::parse_shell_tokens(&tokens).unwrap();
            let mut engine = GentleEngine::from_state(state.clone());
            let expected = execute_shell_command(&mut engine, &command).unwrap();
            assert!(!expected.state_changed);
            assert_eq!(serde_json::to_value(engine.state()).unwrap(), original);
            let executable = backend.as_ref().map(|_| override_executable.clone());
            let actual =
                LuaInterface::primers_preflight(state.clone(), backend.clone(), executable)
                    .unwrap();
            crate::test_support::assert_primer3_preflight_parity(actual, expected.output.clone());
            let script = if backend.is_some() {
                "return primers_preflight(project, 'baseline', override_executable)"
            } else {
                "return primers_preflight(project)"
            };
            let actual: Value = lua.lua().load(script).eval().unwrap();
            let actual: serde_json::Value = lua.lua().from_value(actual).unwrap();
            crate::test_support::assert_primer3_preflight_parity(actual, expected.output);
        }
        lua.lua()
            .load("assert(not pcall(primers_preflight, project, 'bad-backend'))")
            .exec()
            .unwrap();
        let after: ProjectState = lua
            .lua()
            .from_value(lua.lua().globals().get("project").unwrap())
            .unwrap();
        assert_eq!(serde_json::to_value(after).unwrap(), original);
    }

    #[test]
    fn lua_reference_and_helper_catalog_entry_wrappers_are_registered() {
        let lua = LuaInterface::new();
        lua.register_rust_functions()
            .expect("register rust functions");
        lua.lua()
            .load(
                "assert(type(list_reference_catalog_entries) == 'function')\nassert(type(list_helper_catalog_entries) == 'function')\nassert(type(list_helper_semantics_vocabulary) == 'function')\nassert(type(list_host_profile_catalog_entries) == 'function')\nassert(type(list_ensembl_installable_genomes) == 'function')\nassert(type(list_construct_reasoning_graphs) == 'function')\nassert(type(show_construct_reasoning_graph) == 'function')\nassert(type(list_construct_reasoning_inspection_actions) == 'function')\nassert(type(run_construct_reasoning_inspection_action) == 'function')\nassert(type(set_construct_reasoning_annotation_status) == 'function')\nassert(type(write_back_construct_reasoning_annotation) == 'function')",
            )
            .exec()
            .expect("catalog entry wrappers should be registered");
    }

    #[test]
    fn lua_helper_catalog_entry_wrapper_exposes_interpretation() {
        let td = tempdir().expect("tempdir");
        let catalog_path = td.path().join("helpers.json");
        fs::write(
            &catalog_path,
            r#"{
  "pGEX-demo": {
    "sequence_remote": "https://example.invalid/pgex.fa.gz",
    "annotations_remote": "https://example.invalid/pgex.gb.gz",
    "summary": "GST fusion expression vector",
    "helper_kind": "plasmid_vector",
    "host_system": "Escherichia coli",
    "search_terms": ["factor xa"],
    "semantics": {
      "schema": "gentle.helper_semantics.v1",
      "affordances": ["affinity_purification", "protease_tag_removal"],
      "components": [
        {"id": "gst", "kind": "fusion_tag", "label": "GST"},
        {"id": "mcs", "kind": "cloning_site", "label": "MCS"}
      ]
    }
  }
}"#,
        )
        .expect("write helpers catalog");

        let lua = LuaInterface::new();
        lua.register_rust_functions()
            .expect("register rust functions");
        lua.lua()
            .globals()
            .set("catalog_path", catalog_path.to_string_lossy().to_string())
            .expect("set catalog path");
        lua.lua()
            .load(
                r#"
                    rows = list_helper_catalog_entries(catalog_path, "factor xa")
                    assert(#rows == 1)
                    assert(rows[1].interpretation ~= nil)
                    assert(rows[1].interpretation.helper_kinds[1] == "plasmid_vector")
                "#,
            )
            .exec()
            .expect("list helper catalog entries");
        let rows_value: Value = lua.lua().globals().get("rows").expect("rows value");
        let rows: Vec<crate::genomes::GenomeCatalogListEntry> =
            lua.lua().from_value(rows_value).expect("rows decode");
        assert!(
            rows[0]
                .interpretation
                .as_ref()
                .expect("interpretation")
                .offered_functions
                .contains(&"fusion_tagging".to_string())
        );
    }

    #[test]
    fn lua_helper_semantics_vocabulary_wrapper_exposes_terms() {
        let td = tempdir().expect("tempdir");
        let vocabulary_path = td.path().join("vocabulary.json");
        fs::write(
            &vocabulary_path,
            r#"{
  "schema": "gentle.helper_semantics_vocabulary.v1",
  "terms": [
    {
      "axis": "component_kind",
      "value": "solubility_tag",
      "label": "Solubility tag",
      "description": "Project solubility tag",
      "aliases": ["mbp_tag"]
    }
  ]
}"#,
        )
        .expect("write vocabulary");

        let lua = LuaInterface::new();
        lua.register_rust_functions()
            .expect("register rust functions");
        lua.lua()
            .globals()
            .set(
                "vocabulary_path",
                vocabulary_path.to_string_lossy().to_string(),
            )
            .expect("set vocabulary path");
        lua.lua()
            .load(
                r#"
                    rows = list_helper_semantics_vocabulary(vocabulary_path, "mbp")
                    assert(#rows == 1)
                    assert(rows[1].axis == "component_kind")
                    assert(rows[1].value == "solubility_tag")
                    assert(rows[1].aliases[1] == "mbp_tag")
                "#,
            )
            .exec()
            .expect("list helper semantics vocabulary");
    }

    #[test]
    fn lua_host_profile_catalog_entry_wrapper_lists_rows() {
        let td = tempdir().expect("tempdir");
        let catalog_path = td.path().join("host_profiles.json");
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
      "genotype_tags": ["deoR", "endA1"],
      "phenotype_tags": ["large_insert_friendly"],
      "notes": ["Common cloning host"],
      "source_notes": ["Synthetic regression fixture"]
    }
  ]
}"#,
        )
        .expect("write host profile catalog");

        let lua = LuaInterface::new();
        lua.register_rust_functions()
            .expect("register rust functions");
        lua.lua()
            .globals()
            .set("catalog_path", catalog_path.to_string_lossy().to_string())
            .expect("set catalog path");
        lua.lua()
            .load(
                r#"
                    rows = list_host_profile_catalog_entries(catalog_path, "deoR")
                    assert(#rows == 1)
                    assert(rows[1].profile_id == "ecoli_dh5alpha")
                "#,
            )
            .exec()
            .expect("list host profile catalog entries");
    }

    #[test]
    fn lua_construct_reasoning_graph_wrappers_match_shared_shell_output() {
        let mut state = ProjectState::default();
        state.sequences.insert(
            "adapter_capture_lua".to_string(),
            DNAsequence::from_sequence("GAATTCTCTAGAGCGGCCGCTTT").expect("sequence"),
        );
        let mut engine = GentleEngine::from_state(state.clone());
        let objective = engine
            .upsert_construct_objective(ConstructObjective {
                title: "Lua adapter capture".to_string(),
                goal: "Expose adapter capture shell summary via Lua".to_string(),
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
                "adapter_capture_lua",
                Some(&objective.objective_id),
                Some("adapter_capture_lua_graph"),
            )
            .expect("build graph");
        state = engine.state().clone();

        let wrapper_list = LuaInterface::list_construct_reasoning_graphs(
            state.clone(),
            Some("adapter_capture_lua".to_string()),
        )
        .expect("lua list wrapper");
        let wrapper_show =
            LuaInterface::show_construct_reasoning_graph(state.clone(), graph.graph_id.clone())
                .expect("lua show wrapper");

        let mut shell_engine = GentleEngine::from_state(state);
        let shell_list = execute_shell_command(
            &mut shell_engine,
            &ShellCommand::ConstructReasoningListGraphs {
                seq_id: Some("adapter_capture_lua".to_string()),
            },
        )
        .expect("shell list");
        let shell_show = execute_shell_command(
            &mut shell_engine,
            &ShellCommand::ConstructReasoningShowGraph {
                graph_id: graph.graph_id.clone(),
            },
        )
        .expect("shell show");

        assert_eq!(wrapper_list, shell_list.output);
        assert_eq!(wrapper_show, shell_show.output);
        assert!(
            wrapper_show["summary"]["fact_summaries"]
                .as_array()
                .map(|rows| rows.iter().any(|row| {
                    row["fact_type"].as_str() == Some("adapter_restriction_capture_context")
                }))
                .unwrap_or(false)
        );
    }

    #[test]
    fn lua_construct_reasoning_inspection_action_wrappers_match_shared_shell_output() {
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
            "construct_reasoning_lua_inspection".to_string(),
            DNAsequence::from_sequence(&sequence).expect("sequence"),
        );
        let mut engine = GentleEngine::from_state(state);
        let graph = engine
            .build_construct_reasoning_graph("construct_reasoning_lua_inspection", None, None)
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
                action.mode == gentle_protocol::DotplotMode::SelfReverseComplement
                    && action
                        .source_fact_ids
                        .iter()
                        .any(|id| id == &repeat_fact.fact_id)
            })
            .cloned()
            .expect("revcomp repeat inspection action");
        let direct_action = graph
            .inspection_actions
            .iter()
            .find(|action| {
                action.mode == gentle_protocol::DotplotMode::SelfForward
                    && action
                        .source_fact_ids
                        .iter()
                        .any(|id| id == &repeat_fact.fact_id)
            })
            .cloned()
            .expect("direct repeat inspection action");
        assert_ne!(direct_action.action_id, protocol_action.action_id);
        state = engine.state().clone();

        let wrapper_list = LuaInterface::list_construct_reasoning_inspection_actions(
            state.clone(),
            graph.graph_id.clone(),
            Some(repeat_fact.fact_id.clone()),
            None,
            None,
        )
        .expect("lua inspection-action list wrapper");
        let mut shell_engine = GentleEngine::from_state(state.clone());
        let shell_list = execute_shell_command(
            &mut shell_engine,
            &ShellCommand::ConstructReasoningListInspectionActions {
                graph_id: graph.graph_id.clone(),
                fact_id: Some(repeat_fact.fact_id.clone()),
                annotation_id: None,
                candidate_id: None,
                evidence_id: None,
                seq_id: None,
                action_kind: None,
                summary_id: None,
            },
        )
        .expect("shell inspection-action list");
        assert_eq!(wrapper_list, shell_list.output);
        assert!(wrapper_list["actions"].as_array().is_some_and(|actions| {
            actions
                .iter()
                .any(|row| row["action_id"].as_str() == Some(protocol_action.action_id.as_str()))
        }));
        assert!(wrapper_list["actions"].as_array().is_some_and(|actions| {
            actions.iter().any(|row| {
                row["action_id"].as_str() == Some(direct_action.action_id.as_str())
                    && row["mode"].as_str()
                        == Some(gentle_protocol::DotplotMode::SelfForward.as_str())
            }) && actions.iter().any(|row| {
                row["action_id"].as_str() == Some(protocol_action.action_id.as_str())
                    && row["mode"].as_str()
                        == Some(gentle_protocol::DotplotMode::SelfReverseComplement.as_str())
            })
        }));

        let filtered = LuaInterface::list_construct_reasoning_inspection_actions(
            state.clone(),
            graph.graph_id.clone(),
            Some("missing_fact".to_string()),
            None,
            None,
        )
        .expect("lua filtered inspection-action list");
        assert_eq!(filtered["action_count"].as_u64(), Some(0));
        assert!(
            LuaInterface::list_construct_reasoning_inspection_actions(
                state.clone(),
                "missing_graph".to_string(),
                None,
                None,
                None,
            )
            .is_err()
        );

        let wrapper_run = LuaInterface::run_construct_reasoning_inspection_action(
            state.clone(),
            graph.graph_id.clone(),
            protocol_action.action_id.clone(),
            Some(4),
            Some(1),
            Some(0),
            Some(128),
            Some("lua_reasoning_action_plot".to_string()),
            None,
        )
        .expect("lua inspection-action run wrapper");
        assert!(wrapper_run.state_changed);
        assert_eq!(
            wrapper_run.output["schema"].as_str(),
            Some("gentle.construct_reasoning_inspection_action_dotplot_run.v1")
        );
        assert_eq!(
            wrapper_run.output["action"]["action_id"].as_str(),
            Some(protocol_action.action_id.as_str())
        );
        assert_eq!(
            wrapper_run.output["dotplot"]["dotplot_id"].as_str(),
            Some("lua_reasoning_action_plot")
        );
        assert_eq!(
            wrapper_run.output["compute_parameters"]["span_start_0based"],
            wrapper_run.output["dotplot"]["span_start_0based"]
        );
        assert_eq!(
            wrapper_run.output["compute_parameters"]["span_end_0based"],
            wrapper_run.output["dotplot"]["span_end_0based"]
        );
        let stored = GentleEngine::from_state(wrapper_run.state.clone())
            .list_dotplot_views(Some("construct_reasoning_lua_inspection"));
        assert!(
            stored
                .iter()
                .any(|row| row.dotplot_id == "lua_reasoning_action_plot")
        );
        assert!(
            LuaInterface::run_construct_reasoning_inspection_action(
                state,
                graph.graph_id,
                "missing_action".to_string(),
                Some(4),
                Some(1),
                Some(0),
                Some(128),
                Some("lua_missing_action_plot".to_string()),
                None,
            )
            .is_err()
        );
    }

    #[test]
    fn lua_construct_reasoning_annotation_status_wrapper_matches_shared_shell_output() {
        let mut dna = DNAsequence::from_sequence("ATGCGTATGCGT").expect("sequence");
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
            .insert("construct_reasoning_lua_status".to_string(), dna);
        let mut engine = GentleEngine::from_state(state.clone());
        let graph = engine
            .build_construct_reasoning_graph(
                "construct_reasoning_lua_status",
                None,
                Some("construct_reasoning_lua_status_graph"),
            )
            .expect("build graph");
        let annotation_id = graph
            .annotation_candidates
            .iter()
            .find(|candidate| candidate.role == crate::engine::ConstructRole::Exon)
            .map(|candidate| candidate.annotation_id.clone())
            .expect("annotation candidate id");
        state = engine.state().clone();

        let wrapper = LuaInterface::set_construct_reasoning_annotation_status(
            state.clone(),
            graph.graph_id.clone(),
            annotation_id.clone(),
            "accepted".to_string(),
        )
        .expect("lua status wrapper");

        let mut shell_engine = GentleEngine::from_state(state);
        let shell_run = execute_shell_command(
            &mut shell_engine,
            &ShellCommand::ConstructReasoningSetAnnotationStatus {
                graph_id: graph.graph_id,
                annotation_id,
                editable_status: crate::engine::EditableStatus::Accepted,
            },
        )
        .expect("shell status command");

        assert_eq!(wrapper.state_changed, shell_run.state_changed);
        assert_eq!(
            normalize_construct_reasoning_status_output(wrapper.output),
            normalize_construct_reasoning_status_output(shell_run.output)
        );
    }

    #[test]
    fn lua_construct_reasoning_annotation_writeback_wrapper_matches_shared_shell_output() {
        let mut dna = DNAsequence::from_sequence(&"A".repeat(6001)).expect("sequence");
        dna.features_mut().push(gb_io::seq::Feature {
            kind: "mRNA".into(),
            location: gb_io::seq::Location::Complement(Box::new(
                gb_io::seq::Location::simple_range(2000, 2613),
            )),
            qualifiers: vec![
                ("gene".into(), Some("VKORC1".to_string())),
                ("transcript_id".into(), Some("ENSTVKORC1".to_string())),
                ("label".into(), Some("VKORC1-201".to_string())),
            ],
        });
        dna.update_computed_features();

        let mut state = ProjectState::default();
        state
            .sequences
            .insert("construct_reasoning_lua_writeback".to_string(), dna);
        let mut engine = GentleEngine::from_state(state.clone());
        let graph = engine
            .build_construct_reasoning_graph(
                "construct_reasoning_lua_writeback",
                None,
                Some("construct_reasoning_lua_writeback_graph"),
            )
            .expect("build graph");
        let annotation_id = graph
            .annotation_candidates
            .iter()
            .find(|candidate| candidate.role == crate::engine::ConstructRole::Promoter)
            .map(|candidate| candidate.annotation_id.clone())
            .expect("annotation candidate id");
        engine
            .set_construct_reasoning_annotation_candidate_status(
                &graph.graph_id,
                &annotation_id,
                crate::engine::EditableStatus::Accepted,
            )
            .expect("accept annotation candidate");
        state = engine.state().clone();

        let wrapper = LuaInterface::write_back_construct_reasoning_annotation(
            state.clone(),
            graph.graph_id.clone(),
            annotation_id.clone(),
        )
        .expect("lua writeback wrapper");

        let mut shell_engine = GentleEngine::from_state(state);
        let shell_run = execute_shell_command(
            &mut shell_engine,
            &ShellCommand::ConstructReasoningWriteAnnotation {
                graph_id: graph.graph_id,
                annotation_id,
            },
        )
        .expect("shell writeback command");

        assert_eq!(wrapper.state_changed, shell_run.state_changed);
        assert_eq!(
            normalize_construct_reasoning_status_output(wrapper.output),
            normalize_construct_reasoning_status_output(shell_run.output)
        );
    }

    #[test]
    fn lua_apply_operation_export_run_bundle_matches_engine_decision_traces() {
        let td = tempdir().expect("tempdir");
        let wrapper_path = td.path().join("wrapper.run_bundle.json");
        let engine_path = td.path().join("engine.run_bundle.json");

        let lua = LuaInterface::new();
        lua.register_rust_functions()
            .expect("register rust functions");
        lua.lua()
            .globals()
            .set(
                "state_in",
                lua.lua()
                    .to_value(&decision_trace_fixture_state())
                    .expect("state"),
            )
            .expect("set state");
        lua.lua()
            .globals()
            .set(
                "op_json",
                serde_json::to_string(&Operation::ExportProcessRunBundle {
                    path: wrapper_path.to_string_lossy().to_string(),
                    run_id: None,
                })
                .expect("serialize operation"),
            )
            .expect("set op json");
        lua.lua()
            .load(
                r#"
                    out = apply_operation(state_in, op_json)
                "#,
            )
            .exec()
            .expect("lua apply_operation");
        let out_value: Value = lua.lua().globals().get("out").expect("out value");
        let out_json: serde_json::Value = lua
            .lua()
            .from_value(out_value)
            .expect("lua out json conversion");
        assert!(out_json["result"]["error"].is_null());

        let wrapper_bundle_text =
            fs::read_to_string(&wrapper_path).expect("read wrapper bundle output");
        let wrapper_bundle: crate::engine::ProcessRunBundleExport =
            serde_json::from_str(&wrapper_bundle_text).expect("parse wrapper bundle");

        let mut engine = GentleEngine::from_state(decision_trace_fixture_state());
        engine
            .apply(Operation::ExportProcessRunBundle {
                path: engine_path.to_string_lossy().to_string(),
                run_id: None,
            })
            .expect("engine export run bundle");
        let engine_bundle_text = fs::read_to_string(&engine_path).expect("read engine bundle");
        let engine_bundle: crate::engine::ProcessRunBundleExport =
            serde_json::from_str(&engine_bundle_text).expect("parse engine bundle");

        assert_eq!(
            serde_json::to_value(&wrapper_bundle.decision_traces)
                .expect("serialize wrapper traces"),
            serde_json::to_value(&engine_bundle.decision_traces).expect("serialize engine traces")
        );
        assert_eq!(wrapper_bundle.decision_traces.len(), 1);
        assert_eq!(
            wrapper_bundle.decision_traces[0].status,
            "preflight_failed".to_string()
        );
        assert_eq!(
            wrapper_bundle.decision_traces[0]
                .preflight_snapshot
                .as_ref()
                .expect("snapshot derived from history")
                .errors,
            vec!["missing sequence".to_string()]
        );
    }
}
