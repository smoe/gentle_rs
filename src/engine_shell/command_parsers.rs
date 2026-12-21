//! Extracted command parser helpers for candidate/guide/macro/routine/planning
//! families.
//!
//! Keep large command-family token parsing here so `engine_shell.rs` can remain
//! the readable public contract surface while still routing every family
//! through one shared parser.
//!
//! Look here for:
//! - token-to-`ShellCommand` parsing for the larger command families
//! - family-specific option validation that should stay shared across GUI shell
//!   and CLI shell mode
//! - places to extend when a shell family gets too large for `engine_shell.rs`

use super::*;
pub(super) fn parse_sequence_design_command(tokens: &[String]) -> Result<ShellCommand, String> {
    use gentle_protocol::sequence_design::{DnaSequenceDesignReport, DnaSequenceDesignRequest};
    let operation = match tokens.get(1).map(String::as_str) {
        Some("plan") if tokens.len() == 3 || (tokens.len() == 5 && tokens[3] == "--path") => {
            Operation::PlanDnaSequenceDesign {
                request: Box::new(parse_required_json_payload::<DnaSequenceDesignRequest>(&tokens[2], "synthetic sequence-design request")?),
                path: tokens.get(4).cloned(),
            }
        }
        Some("apply") if tokens.len() == 5 && tokens[3] == "--approve" => {
            Operation::ApplyDnaSequenceDesign {
                proposal: Box::new(parse_required_json_payload::<DnaSequenceDesignReport>(&tokens[2], "exact sequence-design preview")?),
                approval_digest: tokens[4].clone(),
            }
        }
        _ => return Err("Use sequence-design plan REQUEST_JSON_OR_@FILE [--path PREVIEW.json] or sequence-design apply PREVIEW_JSON_OR_@FILE --approve DIGEST".into()),
    };
    Ok(ShellCommand::Op {
        payload: serde_json::to_string(&operation).map_err(|e| e.to_string())?,
    })
}

use crate::engine::{
    CdnaAssayTranscriptMapCoordinateMode, CdnaAssayTranscriptOrder, CutRunAlignConfig,
    CutRunCoverageKind, CutRunInputFormat, CutRunReadLayout, CutRunSeedFilterConfig,
    DEFAULT_GENOMIC_MOTIF_EVIDENCE_MAX_PAYLOAD_FILES, DEFAULT_GENOMIC_MOTIF_EVIDENCE_MAX_ROWS,
    DEFAULT_GENOMIC_MOTIF_EVIDENCE_TIMEOUT_SECONDS, PrimerSpecificityAmpliconCeilingSource,
    PrimerSpecificityCheckMode, PrimerSpecificityFullAlignmentMode, PrimerSpecificityPolicy,
    PrimerSpecificityReportDetailMode, PrimerSpecificityReviewedOffTargetAllowance,
    QpcrTranscriptSpecificityEvidence, QpcrTranscriptTargeting, QpcrTranscriptTargetingMode,
    ReadAcquisitionAnalysisFormat, ReadAcquisitionReadLayout, RepeatEnvironmentGeometryMode,
    TfbsScoreTrackCorrelationMetric, TfbsScoreTrackCorrelationSignalSource,
    TfbsScoreTrackValueKind, TfbsTrackSimilarityRankingMetric, TranscriptAssayCdnaSynthesis,
    TranscriptAssayCoveragePolicy, TranscriptAssayCoverageUniverse,
    TranscriptAssayJunctionPriority, TranscriptAssayKind, TranscriptAssayPanelObjective,
    TranscriptAssayPracticalityPolicy, TranscriptAssaySpecificityRequest, TranscriptAssayUseTier,
};

fn parse_primer_specificity_report_detail_mode(
    raw: &str,
) -> Result<PrimerSpecificityReportDetailMode, String> {
    match raw.trim().to_ascii_lowercase().as_str() {
        "compact" => Ok(PrimerSpecificityReportDetailMode::Compact),
        "full" | "lossless" | "audit" => Ok(PrimerSpecificityReportDetailMode::Full),
        other => Err(format!(
            "Unknown primer-specificity report detail '{other}' (expected compact|full)"
        )),
    }
}

fn parse_primer_specificity_full_alignment_mode(
    raw: &str,
) -> Result<PrimerSpecificityFullAlignmentMode, String> {
    match raw.trim().to_ascii_lowercase().as_str() {
        "disabled" | "none" => Ok(PrimerSpecificityFullAlignmentMode::Disabled),
        "best_effort" | "best-effort" | "auto" => {
            Ok(PrimerSpecificityFullAlignmentMode::BestEffort)
        }
        "required" | "require" => Ok(PrimerSpecificityFullAlignmentMode::Required),
        other => Err(format!(
            "Unknown full-primer alignment mode '{other}' (expected disabled|best-effort|required)"
        )),
    }
}

fn parse_read_acquisition_analysis_format(
    raw: &str,
) -> Result<ReadAcquisitionAnalysisFormat, String> {
    match raw.trim().to_ascii_lowercase().as_str() {
        "fasta" | "fa" => Ok(ReadAcquisitionAnalysisFormat::Fasta),
        "fastq" | "fq" => Ok(ReadAcquisitionAnalysisFormat::Fastq),
        other => Err(format!(
            "Unknown read acquisition analysis format '{other}' (expected fasta|fastq)"
        )),
    }
}

fn parse_read_acquisition_read_layout(raw: &str) -> Result<ReadAcquisitionReadLayout, String> {
    match raw.trim().to_ascii_lowercase().as_str() {
        "single_end" | "single-end" | "single" | "se" => Ok(ReadAcquisitionReadLayout::SingleEnd),
        "paired_end" | "paired-end" | "paired" | "pe" => Ok(ReadAcquisitionReadLayout::PairedEnd),
        "split_spot" | "split-spot" | "splitspot" => Ok(ReadAcquisitionReadLayout::SplitSpot),
        other => Err(format!(
            "Unknown read acquisition layout '{other}' (expected single_end|paired_end|split_spot)"
        )),
    }
}

pub(super) fn parse_reads_command(tokens: &[String]) -> Result<ShellCommand, String> {
    if tokens.len() < 2 {
        return Err("reads requires a subcommand: acquire".to_string());
    }
    match tokens[1].as_str() {
        "acquire" => {
            if tokens.len() < 3 {
                return Err("reads acquire requires status|prepare|inspect|cancel".to_string());
            }
            match tokens[2].as_str() {
                "status" => {
                    if tokens.len() < 4 {
                        return Err(
                            "reads acquire status requires MANIFEST.tsv --cache-dir DIR --work-dir DIR"
                                .to_string(),
                        );
                    }
                    let manifest_path = tokens[3].trim().to_string();
                    let mut cache_dir: Option<String> = None;
                    let mut work_dir: Option<String> = None;
                    let mut idx = 4usize;
                    while idx < tokens.len() {
                        match tokens[idx].as_str() {
                            "--cache-dir" => {
                                cache_dir = Some(parse_option_path(
                                    tokens,
                                    &mut idx,
                                    "--cache-dir",
                                    "reads acquire status",
                                )?);
                            }
                            "--work-dir" => {
                                work_dir = Some(parse_option_path(
                                    tokens,
                                    &mut idx,
                                    "--work-dir",
                                    "reads acquire status",
                                )?);
                            }
                            other => {
                                return Err(format!(
                                    "Unknown option '{other}' for reads acquire status"
                                ));
                            }
                        }
                    }
                    Ok(ShellCommand::ReadsAcquireStatus {
                        manifest_path,
                        cache_dir: cache_dir.ok_or_else(|| {
                            "reads acquire status requires --cache-dir DIR".to_string()
                        })?,
                        work_dir: work_dir.ok_or_else(|| {
                            "reads acquire status requires --work-dir DIR".to_string()
                        })?,
                    })
                }
                "prepare" => {
                    if tokens.len() < 4 {
                        return Err(
                            "reads acquire prepare requires MANIFEST.tsv --cache-dir DIR --work-dir DIR [--analysis-format fasta|fastq] [--read-layout single_end|paired_end|split_spot] [--threads N] [--max-size SIZE] [--min-free-gb N] [--drop-intermediate-fastq] [--continue-on-error]"
                                .to_string(),
                        );
                    }
                    let manifest_path = tokens[3].trim().to_string();
                    let mut cache_dir: Option<String> = None;
                    let mut work_dir: Option<String> = None;
                    let mut analysis_format = ReadAcquisitionAnalysisFormat::Fasta;
                    let mut read_layout = ReadAcquisitionReadLayout::SingleEnd;
                    let mut threads: Option<usize> = None;
                    let mut max_size: Option<String> = None;
                    let mut min_free_gb: Option<u64> = None;
                    let mut drop_intermediate_fastq = false;
                    let mut continue_on_error = false;
                    let mut idx = 4usize;
                    while idx < tokens.len() {
                        match tokens[idx].as_str() {
                            "--cache-dir" => {
                                cache_dir = Some(parse_option_path(
                                    tokens,
                                    &mut idx,
                                    "--cache-dir",
                                    "reads acquire prepare",
                                )?);
                            }
                            "--work-dir" => {
                                work_dir = Some(parse_option_path(
                                    tokens,
                                    &mut idx,
                                    "--work-dir",
                                    "reads acquire prepare",
                                )?);
                            }
                            "--analysis-format" | "--format" => {
                                let flag = tokens[idx].clone();
                                let raw = parse_option_path(
                                    tokens,
                                    &mut idx,
                                    &flag,
                                    "reads acquire prepare",
                                )?;
                                analysis_format = parse_read_acquisition_analysis_format(&raw)?;
                            }
                            "--read-layout" | "--layout" => {
                                let flag = tokens[idx].clone();
                                let raw = parse_option_path(
                                    tokens,
                                    &mut idx,
                                    &flag,
                                    "reads acquire prepare",
                                )?;
                                read_layout = parse_read_acquisition_read_layout(&raw)?;
                            }
                            "--threads" => {
                                let raw = parse_option_path(
                                    tokens,
                                    &mut idx,
                                    "--threads",
                                    "reads acquire prepare",
                                )?;
                                threads = Some(raw.parse::<usize>().map_err(|e| {
                                    format!(
                                        "Invalid --threads value '{raw}' for reads acquire prepare: {e}"
                                    )
                                })?);
                            }
                            "--max-size" => {
                                max_size = Some(parse_option_path(
                                    tokens,
                                    &mut idx,
                                    "--max-size",
                                    "reads acquire prepare",
                                )?);
                            }
                            "--min-free-gb" => {
                                let raw = parse_option_path(
                                    tokens,
                                    &mut idx,
                                    "--min-free-gb",
                                    "reads acquire prepare",
                                )?;
                                min_free_gb = Some(raw.parse::<u64>().map_err(|e| {
                                    format!(
                                        "Invalid --min-free-gb value '{raw}' for reads acquire prepare: {e}"
                                    )
                                })?);
                            }
                            "--drop-intermediate-fastq" => {
                                drop_intermediate_fastq = true;
                                idx += 1;
                            }
                            "--keep-intermediate-fastq" | "--no-drop-intermediate-fastq" => {
                                drop_intermediate_fastq = false;
                                idx += 1;
                            }
                            "--continue-on-error" => {
                                continue_on_error = true;
                                idx += 1;
                            }
                            "--fail-fast" | "--no-continue-on-error" => {
                                continue_on_error = false;
                                idx += 1;
                            }
                            other => {
                                return Err(format!(
                                    "Unknown option '{other}' for reads acquire prepare"
                                ));
                            }
                        }
                    }
                    Ok(ShellCommand::ReadsAcquirePrepare {
                        manifest_path,
                        cache_dir: cache_dir.ok_or_else(|| {
                            "reads acquire prepare requires --cache-dir DIR".to_string()
                        })?,
                        work_dir: work_dir.ok_or_else(|| {
                            "reads acquire prepare requires --work-dir DIR".to_string()
                        })?,
                        analysis_format,
                        read_layout,
                        threads,
                        max_size,
                        min_free_gb,
                        drop_intermediate_fastq,
                        continue_on_error,
                    })
                }
                "inspect" => {
                    if tokens.len() < 4 {
                        return Err(
                            "reads acquire inspect requires RUN_ACCESSION --cache-dir DIR --work-dir DIR"
                                .to_string(),
                        );
                    }
                    let sra_accession = tokens[3].trim().to_string();
                    let mut cache_dir: Option<String> = None;
                    let mut work_dir: Option<String> = None;
                    let mut idx = 4usize;
                    while idx < tokens.len() {
                        match tokens[idx].as_str() {
                            "--cache-dir" => {
                                cache_dir = Some(parse_option_path(
                                    tokens,
                                    &mut idx,
                                    "--cache-dir",
                                    "reads acquire inspect",
                                )?);
                            }
                            "--work-dir" => {
                                work_dir = Some(parse_option_path(
                                    tokens,
                                    &mut idx,
                                    "--work-dir",
                                    "reads acquire inspect",
                                )?);
                            }
                            other => {
                                return Err(format!(
                                    "Unknown option '{other}' for reads acquire inspect"
                                ));
                            }
                        }
                    }
                    Ok(ShellCommand::ReadsAcquireInspect {
                        sra_accession,
                        cache_dir: cache_dir.ok_or_else(|| {
                            "reads acquire inspect requires --cache-dir DIR".to_string()
                        })?,
                        work_dir: work_dir.ok_or_else(|| {
                            "reads acquire inspect requires --work-dir DIR".to_string()
                        })?,
                    })
                }
                "cancel" => {
                    if tokens.len() < 4 {
                        return Err(
                            "reads acquire cancel requires RUN_ACCESSION --cache-dir DIR --work-dir DIR"
                                .to_string(),
                        );
                    }
                    let sra_accession = tokens[3].trim().to_string();
                    let mut cache_dir: Option<String> = None;
                    let mut work_dir: Option<String> = None;
                    let mut idx = 4usize;
                    while idx < tokens.len() {
                        match tokens[idx].as_str() {
                            "--cache-dir" => {
                                cache_dir = Some(parse_option_path(
                                    tokens,
                                    &mut idx,
                                    "--cache-dir",
                                    "reads acquire cancel",
                                )?);
                            }
                            "--work-dir" => {
                                work_dir = Some(parse_option_path(
                                    tokens,
                                    &mut idx,
                                    "--work-dir",
                                    "reads acquire cancel",
                                )?);
                            }
                            other => {
                                return Err(format!(
                                    "Unknown option '{other}' for reads acquire cancel"
                                ));
                            }
                        }
                    }
                    Ok(ShellCommand::ReadsAcquireCancel {
                        sra_accession,
                        cache_dir: cache_dir.ok_or_else(|| {
                            "reads acquire cancel requires --cache-dir DIR".to_string()
                        })?,
                        work_dir: work_dir.ok_or_else(|| {
                            "reads acquire cancel requires --work-dir DIR".to_string()
                        })?,
                    })
                }
                other => Err(format!(
                    "Unknown reads acquire subcommand '{other}' (expected status|prepare|inspect|cancel)"
                )),
            }
        }
        other => Err(format!(
            "Unknown reads subcommand '{other}' (expected acquire)"
        )),
    }
}

pub(super) fn parse_containers_command(tokens: &[String]) -> Result<ShellCommand, String> {
    if tokens.len() < 2 {
        return Err("containers requires a subcommand: set-exclusive".to_string());
    }
    match tokens[1].as_str() {
        "set-exclusive" => {
            if tokens.len() != 4 {
                return Err("containers set-exclusive requires CONTAINER_ID true|false".to_string());
            }
            let container_id = tokens[2].trim().to_string();
            if container_id.is_empty() {
                return Err(
                    "containers set-exclusive requires a non-empty CONTAINER_ID".to_string()
                );
            }
            let exclusive = match tokens[3].trim().to_ascii_lowercase().as_str() {
                "true" | "yes" | "on" | "exclusive" | "declared_only" | "declared-only" => true,
                "false" | "no" | "off" | "subset" | "known_subset" | "known-subset" => false,
                other => {
                    return Err(format!(
                        "Unsupported exclusivity value '{other}', expected true|false"
                    ));
                }
            };
            Ok(ShellCommand::ContainersSetExclusive {
                container_id,
                exclusive,
            })
        }
        other => Err(format!(
            "Unknown containers subcommand '{other}' (expected set-exclusive)"
        )),
    }
}

pub(super) fn parse_candidates_command(tokens: &[String]) -> Result<ShellCommand, String> {
    if tokens.len() < 2 {
        return Err(
            "candidates requires a subcommand: list, delete, generate, generate-between-anchors, show, metrics, score, score-distance, score-weighted, top-k, pareto, filter, set-op, macro, template-list, template-show, template-put, template-delete, template-run"
                .to_string(),
        );
    }
    match tokens[1].as_str() {
        "list" => {
            if tokens.len() > 2 {
                return Err("candidates list takes no options".to_string());
            }
            Ok(ShellCommand::CandidatesList)
        }
        "delete" => {
            if tokens.len() != 3 {
                return Err("candidates delete requires SET_NAME".to_string());
            }
            Ok(ShellCommand::CandidatesDelete {
                set_name: tokens[2].clone(),
            })
        }
        "generate" => {
            if tokens.len() < 4 {
                return Err(
                    "candidates generate requires SET_NAME SEQ_ID --length N [--step N] [--feature-kind KIND] [--feature-label-regex REGEX] [--max-distance N] [--feature-geometry MODE] [--feature-boundary MODE] [--strand-relation MODE] [--limit N]"
                        .to_string(),
                );
            }
            let set_name = tokens[2].clone();
            let seq_id = tokens[3].clone();
            let mut length_bp: Option<usize> = None;
            let mut step_bp: usize = 1;
            let mut feature_kinds: Vec<String> = vec![];
            let mut feature_label_regex: Option<String> = None;
            let mut max_distance_bp: Option<usize> = None;
            let mut feature_geometry_mode: Option<CandidateFeatureGeometryMode> = None;
            let mut feature_boundary_mode: Option<CandidateFeatureBoundaryMode> = None;
            let mut feature_strand_relation: Option<CandidateFeatureStrandRelation> = None;
            let mut limit: usize = DEFAULT_CANDIDATE_SET_LIMIT;
            let mut idx = 4usize;
            while idx < tokens.len() {
                match tokens[idx].as_str() {
                    "--length" => {
                        let raw =
                            parse_option_path(tokens, &mut idx, "--length", "candidates generate")?;
                        let parsed = raw
                            .parse::<usize>()
                            .map_err(|e| format!("Invalid --length value '{raw}': {e}"))?;
                        if parsed == 0 {
                            return Err("--length must be >= 1".to_string());
                        }
                        length_bp = Some(parsed);
                    }
                    "--step" => {
                        let raw =
                            parse_option_path(tokens, &mut idx, "--step", "candidates generate")?;
                        step_bp = raw
                            .parse::<usize>()
                            .map_err(|e| format!("Invalid --step value '{raw}': {e}"))?;
                        if step_bp == 0 {
                            return Err("--step must be >= 1".to_string());
                        }
                    }
                    "--feature-kind" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--feature-kind",
                            "candidates generate",
                        )?;
                        let trimmed = raw.trim();
                        if !trimmed.is_empty() {
                            feature_kinds.push(trimmed.to_string());
                        }
                    }
                    "--feature-label-regex" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--feature-label-regex",
                            "candidates generate",
                        )?;
                        if raw.trim().is_empty() {
                            feature_label_regex = None;
                        } else {
                            feature_label_regex = Some(raw);
                        }
                    }
                    "--max-distance" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--max-distance",
                            "candidates generate",
                        )?;
                        max_distance_bp =
                            Some(raw.parse::<usize>().map_err(|e| {
                                format!("Invalid --max-distance value '{raw}': {e}")
                            })?);
                    }
                    "--feature-geometry" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--feature-geometry",
                            "candidates generate",
                        )?;
                        feature_geometry_mode = Some(parse_candidate_feature_geometry_mode(&raw)?);
                    }
                    "--feature-boundary" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--feature-boundary",
                            "candidates generate",
                        )?;
                        feature_boundary_mode = Some(parse_candidate_feature_boundary_mode(&raw)?);
                    }
                    "--strand-relation" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--strand-relation",
                            "candidates generate",
                        )?;
                        feature_strand_relation =
                            Some(parse_candidate_feature_strand_relation(&raw)?);
                    }
                    "--limit" => {
                        let raw =
                            parse_option_path(tokens, &mut idx, "--limit", "candidates generate")?;
                        limit = raw
                            .parse::<usize>()
                            .map_err(|e| format!("Invalid --limit value '{raw}': {e}"))?;
                        if limit == 0 {
                            return Err("--limit must be >= 1".to_string());
                        }
                    }
                    other => {
                        return Err(format!("Unknown option '{other}' for candidates generate"));
                    }
                }
            }
            let Some(length_bp) = length_bp else {
                return Err("candidates generate requires --length N".to_string());
            };
            Ok(ShellCommand::CandidatesGenerate {
                set_name,
                seq_id,
                length_bp,
                step_bp,
                feature_kinds,
                feature_label_regex,
                max_distance_bp,
                feature_geometry_mode,
                feature_boundary_mode,
                feature_strand_relation,
                limit,
            })
        }
        "generate-between-anchors" | "generate-between" => {
            if tokens.len() < 4 {
                return Err(
                    "candidates generate-between-anchors requires SET_NAME SEQ_ID --length N (--anchor-a-pos N | --anchor-a-json JSON) (--anchor-b-pos N | --anchor-b-json JSON) [--step N] [--limit N]"
                        .to_string(),
                );
            }
            let set_name = tokens[2].clone();
            let seq_id = tokens[3].clone();
            let mut length_bp: Option<usize> = None;
            let mut step_bp: usize = 1;
            let mut limit: usize = DEFAULT_CANDIDATE_SET_LIMIT;
            let mut anchor_a: Option<SequenceAnchor> = None;
            let mut anchor_b: Option<SequenceAnchor> = None;
            let mut idx = 4usize;
            while idx < tokens.len() {
                match tokens[idx].as_str() {
                    "--length" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--length",
                            "candidates generate-between-anchors",
                        )?;
                        let parsed = raw
                            .parse::<usize>()
                            .map_err(|e| format!("Invalid --length value '{raw}': {e}"))?;
                        if parsed == 0 {
                            return Err("--length must be >= 1".to_string());
                        }
                        length_bp = Some(parsed);
                    }
                    "--step" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--step",
                            "candidates generate-between-anchors",
                        )?;
                        step_bp = raw
                            .parse::<usize>()
                            .map_err(|e| format!("Invalid --step value '{raw}': {e}"))?;
                        if step_bp == 0 {
                            return Err("--step must be >= 1".to_string());
                        }
                    }
                    "--limit" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--limit",
                            "candidates generate-between-anchors",
                        )?;
                        limit = raw
                            .parse::<usize>()
                            .map_err(|e| format!("Invalid --limit value '{raw}': {e}"))?;
                        if limit == 0 {
                            return Err("--limit must be >= 1".to_string());
                        }
                    }
                    "--anchor-a-pos" => {
                        if anchor_a.is_some() {
                            return Err("Anchor A was already specified".to_string());
                        }
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--anchor-a-pos",
                            "candidates generate-between-anchors",
                        )?;
                        let parsed = raw
                            .parse::<usize>()
                            .map_err(|e| format!("Invalid --anchor-a-pos value '{raw}': {e}"))?;
                        anchor_a = Some(SequenceAnchor::Position { zero_based: parsed });
                    }
                    "--anchor-b-pos" => {
                        if anchor_b.is_some() {
                            return Err("Anchor B was already specified".to_string());
                        }
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--anchor-b-pos",
                            "candidates generate-between-anchors",
                        )?;
                        let parsed = raw
                            .parse::<usize>()
                            .map_err(|e| format!("Invalid --anchor-b-pos value '{raw}': {e}"))?;
                        anchor_b = Some(SequenceAnchor::Position { zero_based: parsed });
                    }
                    "--anchor-a-json" => {
                        if anchor_a.is_some() {
                            return Err("Anchor A was already specified".to_string());
                        }
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--anchor-a-json",
                            "candidates generate-between-anchors",
                        )?;
                        anchor_a = Some(parse_sequence_anchor_json(&raw, "--anchor-a-json")?);
                    }
                    "--anchor-b-json" => {
                        if anchor_b.is_some() {
                            return Err("Anchor B was already specified".to_string());
                        }
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--anchor-b-json",
                            "candidates generate-between-anchors",
                        )?;
                        anchor_b = Some(parse_sequence_anchor_json(&raw, "--anchor-b-json")?);
                    }
                    other => {
                        return Err(format!(
                            "Unknown option '{other}' for candidates generate-between-anchors"
                        ));
                    }
                }
            }
            let Some(length_bp) = length_bp else {
                return Err("candidates generate-between-anchors requires --length N".to_string());
            };
            let anchor_a = anchor_a.ok_or_else(|| {
                "candidates generate-between-anchors requires --anchor-a-pos N or --anchor-a-json JSON"
                    .to_string()
            })?;
            let anchor_b = anchor_b.ok_or_else(|| {
                "candidates generate-between-anchors requires --anchor-b-pos N or --anchor-b-json JSON"
                    .to_string()
            })?;
            Ok(ShellCommand::CandidatesGenerateBetweenAnchors {
                set_name,
                seq_id,
                anchor_a,
                anchor_b,
                length_bp,
                step_bp,
                limit,
            })
        }
        "show" => {
            if tokens.len() < 3 {
                return Err(
                    "candidates show requires SET_NAME [--limit N] [--offset N]".to_string()
                );
            }
            let set_name = tokens[2].clone();
            let mut limit = DEFAULT_CANDIDATE_PAGE_SIZE;
            let mut offset = 0usize;
            let mut idx = 3usize;
            while idx < tokens.len() {
                match tokens[idx].as_str() {
                    "--limit" => {
                        let raw =
                            parse_option_path(tokens, &mut idx, "--limit", "candidates show")?;
                        limit = raw
                            .parse::<usize>()
                            .map_err(|e| format!("Invalid --limit value '{raw}': {e}"))?;
                        if limit == 0 {
                            return Err("--limit must be >= 1".to_string());
                        }
                    }
                    "--offset" => {
                        let raw =
                            parse_option_path(tokens, &mut idx, "--offset", "candidates show")?;
                        offset = raw
                            .parse::<usize>()
                            .map_err(|e| format!("Invalid --offset value '{raw}': {e}"))?;
                    }
                    other => {
                        return Err(format!("Unknown option '{other}' for candidates show"));
                    }
                }
            }
            Ok(ShellCommand::CandidatesShow {
                set_name,
                limit,
                offset,
            })
        }
        "metrics" => {
            if tokens.len() != 3 {
                return Err("candidates metrics requires SET_NAME".to_string());
            }
            Ok(ShellCommand::CandidatesMetrics {
                set_name: tokens[2].clone(),
            })
        }
        "score" => {
            if tokens.len() < 5 {
                return Err("candidates score requires SET_NAME METRIC_NAME EXPRESSION".to_string());
            }
            let set_name = tokens[2].clone();
            let metric = tokens[3].clone();
            let expression = tokens[4..].join(" ");
            if expression.trim().is_empty() {
                return Err("candidates score requires non-empty EXPRESSION".to_string());
            }
            Ok(ShellCommand::CandidatesScoreExpression {
                set_name,
                metric,
                expression,
            })
        }
        "score-distance" => {
            if tokens.len() < 4 {
                return Err(
                    "candidates score-distance requires SET_NAME METRIC_NAME [--feature-kind KIND] [--feature-label-regex REGEX] [--feature-geometry MODE] [--feature-boundary MODE] [--strand-relation MODE]"
                        .to_string(),
                );
            }
            let set_name = tokens[2].clone();
            let metric = tokens[3].clone();
            let mut feature_kinds: Vec<String> = vec![];
            let mut feature_label_regex: Option<String> = None;
            let mut feature_geometry_mode: Option<CandidateFeatureGeometryMode> = None;
            let mut feature_boundary_mode: Option<CandidateFeatureBoundaryMode> = None;
            let mut feature_strand_relation: Option<CandidateFeatureStrandRelation> = None;
            let mut idx = 4usize;
            while idx < tokens.len() {
                match tokens[idx].as_str() {
                    "--feature-kind" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--feature-kind",
                            "candidates score-distance",
                        )?;
                        let trimmed = raw.trim();
                        if !trimmed.is_empty() {
                            feature_kinds.push(trimmed.to_string());
                        }
                    }
                    "--feature-label-regex" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--feature-label-regex",
                            "candidates score-distance",
                        )?;
                        feature_label_regex = Some(raw);
                    }
                    "--feature-geometry" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--feature-geometry",
                            "candidates score-distance",
                        )?;
                        feature_geometry_mode = Some(parse_candidate_feature_geometry_mode(&raw)?);
                    }
                    "--feature-boundary" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--feature-boundary",
                            "candidates score-distance",
                        )?;
                        feature_boundary_mode = Some(parse_candidate_feature_boundary_mode(&raw)?);
                    }
                    "--strand-relation" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--strand-relation",
                            "candidates score-distance",
                        )?;
                        feature_strand_relation =
                            Some(parse_candidate_feature_strand_relation(&raw)?);
                    }
                    other => {
                        return Err(format!(
                            "Unknown option '{other}' for candidates score-distance"
                        ));
                    }
                }
            }
            Ok(ShellCommand::CandidatesScoreDistance {
                set_name,
                metric,
                feature_kinds,
                feature_label_regex,
                feature_geometry_mode,
                feature_boundary_mode,
                feature_strand_relation,
            })
        }
        "score-weighted" => {
            if tokens.len() < 5 {
                return Err(
                    "candidates score-weighted requires SET_NAME METRIC_NAME --term METRIC:WEIGHT[:max|min] [--term ...] [--normalize|--no-normalize]"
                        .to_string(),
                );
            }
            let set_name = tokens[2].clone();
            let metric = tokens[3].clone();
            let mut objectives: Vec<CandidateWeightedObjectiveTerm> = vec![];
            let mut normalize_metrics = true;
            let mut idx = 4usize;
            while idx < tokens.len() {
                match tokens[idx].as_str() {
                    "--term" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--term",
                            "candidates score-weighted",
                        )?;
                        objectives.push(parse_weighted_objective_term(&raw)?);
                    }
                    "--normalize" => {
                        normalize_metrics = true;
                        idx += 1;
                    }
                    "--no-normalize" => {
                        normalize_metrics = false;
                        idx += 1;
                    }
                    other => {
                        return Err(format!(
                            "Unknown option '{other}' for candidates score-weighted"
                        ));
                    }
                }
            }
            if objectives.is_empty() {
                return Err(
                    "candidates score-weighted requires at least one --term METRIC:WEIGHT[:max|min]"
                        .to_string(),
                );
            }
            Ok(ShellCommand::CandidatesScoreWeightedObjective {
                set_name,
                metric,
                objectives,
                normalize_metrics,
            })
        }
        "top-k" => {
            if tokens.len() < 4 {
                return Err(
                    "candidates top-k requires INPUT_SET OUTPUT_SET --metric METRIC_NAME --k N [--direction max|min] [--tie-break POLICY]"
                        .to_string(),
                );
            }
            let input_set = tokens[2].clone();
            let output_set = tokens[3].clone();
            let mut metric: Option<String> = None;
            let mut k: Option<usize> = None;
            let mut direction = CandidateObjectiveDirection::Maximize;
            let mut tie_break = CandidateTieBreakPolicy::SeqStartEnd;
            let mut idx = 4usize;
            while idx < tokens.len() {
                match tokens[idx].as_str() {
                    "--metric" => {
                        metric = Some(parse_option_path(
                            tokens,
                            &mut idx,
                            "--metric",
                            "candidates top-k",
                        )?);
                    }
                    "--k" => {
                        let raw = parse_option_path(tokens, &mut idx, "--k", "candidates top-k")?;
                        let parsed = raw
                            .parse::<usize>()
                            .map_err(|e| format!("Invalid --k value '{raw}': {e}"))?;
                        if parsed == 0 {
                            return Err("--k must be >= 1".to_string());
                        }
                        k = Some(parsed);
                    }
                    "--direction" => {
                        let raw =
                            parse_option_path(tokens, &mut idx, "--direction", "candidates top-k")?;
                        direction = parse_candidate_objective_direction(&raw)?;
                    }
                    "--tie-break" => {
                        let raw =
                            parse_option_path(tokens, &mut idx, "--tie-break", "candidates top-k")?;
                        tie_break = parse_candidate_tie_break_policy(&raw)?;
                    }
                    other => return Err(format!("Unknown option '{other}' for candidates top-k")),
                }
            }
            let metric = metric.ok_or_else(|| "candidates top-k requires --metric".to_string())?;
            let k = k.ok_or_else(|| "candidates top-k requires --k N".to_string())?;
            Ok(ShellCommand::CandidatesTopK {
                input_set,
                output_set,
                metric,
                k,
                direction,
                tie_break,
            })
        }
        "pareto" => {
            if tokens.len() < 4 {
                return Err(
                    "candidates pareto requires INPUT_SET OUTPUT_SET --objective METRIC[:max|min] [--objective ...] [--max-candidates N] [--tie-break POLICY]"
                        .to_string(),
                );
            }
            let input_set = tokens[2].clone();
            let output_set = tokens[3].clone();
            let mut objectives: Vec<CandidateObjectiveSpec> = vec![];
            let mut max_candidates: Option<usize> = None;
            let mut tie_break = CandidateTieBreakPolicy::SeqStartEnd;
            let mut idx = 4usize;
            while idx < tokens.len() {
                match tokens[idx].as_str() {
                    "--objective" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--objective",
                            "candidates pareto",
                        )?;
                        objectives.push(parse_pareto_objective(&raw)?);
                    }
                    "--max-candidates" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--max-candidates",
                            "candidates pareto",
                        )?;
                        let parsed = raw
                            .parse::<usize>()
                            .map_err(|e| format!("Invalid --max-candidates value '{raw}': {e}"))?;
                        if parsed == 0 {
                            return Err("--max-candidates must be >= 1".to_string());
                        }
                        max_candidates = Some(parsed);
                    }
                    "--tie-break" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--tie-break",
                            "candidates pareto",
                        )?;
                        tie_break = parse_candidate_tie_break_policy(&raw)?;
                    }
                    other => return Err(format!("Unknown option '{other}' for candidates pareto")),
                }
            }
            if objectives.is_empty() {
                return Err(
                    "candidates pareto requires at least one --objective METRIC[:max|min]"
                        .to_string(),
                );
            }
            Ok(ShellCommand::CandidatesParetoFrontier {
                input_set,
                output_set,
                objectives,
                max_candidates,
                tie_break,
            })
        }
        "filter" => {
            if tokens.len() < 5 {
                return Err("candidates filter requires INPUT_SET OUTPUT_SET --metric METRIC_NAME [--min N] [--max N] [--min-quantile Q] [--max-quantile Q]".to_string());
            }
            let input_set = tokens[2].clone();
            let output_set = tokens[3].clone();
            let mut metric: Option<String> = None;
            let mut min: Option<f64> = None;
            let mut max: Option<f64> = None;
            let mut min_quantile: Option<f64> = None;
            let mut max_quantile: Option<f64> = None;
            let mut idx = 4usize;
            while idx < tokens.len() {
                match tokens[idx].as_str() {
                    "--metric" => {
                        metric = Some(parse_option_path(
                            tokens,
                            &mut idx,
                            "--metric",
                            "candidates filter",
                        )?);
                    }
                    "--min" => {
                        let raw =
                            parse_option_path(tokens, &mut idx, "--min", "candidates filter")?;
                        min = Some(
                            raw.parse::<f64>()
                                .map_err(|e| format!("Invalid --min value '{raw}': {e}"))?,
                        );
                    }
                    "--max" => {
                        let raw =
                            parse_option_path(tokens, &mut idx, "--max", "candidates filter")?;
                        max = Some(
                            raw.parse::<f64>()
                                .map_err(|e| format!("Invalid --max value '{raw}': {e}"))?,
                        );
                    }
                    "--min-quantile" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--min-quantile",
                            "candidates filter",
                        )?;
                        min_quantile =
                            Some(raw.parse::<f64>().map_err(|e| {
                                format!("Invalid --min-quantile value '{raw}': {e}")
                            })?);
                    }
                    "--max-quantile" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--max-quantile",
                            "candidates filter",
                        )?;
                        max_quantile =
                            Some(raw.parse::<f64>().map_err(|e| {
                                format!("Invalid --max-quantile value '{raw}': {e}")
                            })?);
                    }
                    other => {
                        return Err(format!("Unknown option '{other}' for candidates filter"));
                    }
                }
            }
            let metric = metric.ok_or_else(|| "candidates filter requires --metric".to_string())?;
            if min.zip(max).map(|(lo, hi)| lo > hi).unwrap_or(false) {
                return Err("--min must be <= --max".to_string());
            }
            if min_quantile
                .zip(max_quantile)
                .map(|(lo, hi)| lo > hi)
                .unwrap_or(false)
            {
                return Err("--min-quantile must be <= --max-quantile".to_string());
            }
            for (name, value) in [
                ("min-quantile", min_quantile),
                ("max-quantile", max_quantile),
            ] {
                if let Some(q) = value
                    && !(0.0..=1.0).contains(&q)
                {
                    return Err(format!("--{name} must be between 0 and 1"));
                }
            }
            if min.is_none() && max.is_none() && min_quantile.is_none() && max_quantile.is_none() {
                return Err(
                    "candidates filter requires at least one of --min/--max/--min-quantile/--max-quantile"
                        .to_string(),
                );
            }
            Ok(ShellCommand::CandidatesFilter {
                input_set,
                output_set,
                metric,
                min,
                max,
                min_quantile,
                max_quantile,
            })
        }
        "set-op" => {
            if tokens.len() != 6 {
                return Err(
                    "candidates set-op requires union|intersect|subtract LEFT_SET RIGHT_SET OUTPUT_SET"
                        .to_string(),
                );
            }
            let op = CandidateSetOperator::parse(&tokens[2]).ok_or_else(|| {
                format!(
                    "Unsupported candidates set-op '{}'; expected union|intersect|subtract",
                    tokens[2]
                )
            })?;
            Ok(ShellCommand::CandidatesSetOp {
                op,
                left_set: tokens[3].clone(),
                right_set: tokens[4].clone(),
                output_set: tokens[5].clone(),
            })
        }
        "macro" => {
            if tokens.len() < 3 {
                return Err(
                    "candidates macro requires SCRIPT_OR_@FILE (or --file PATH), optionally with --transactional".to_string(),
                );
            }
            let mut idx = 2usize;
            let mut transactional = false;
            let mut script_file: Option<String> = None;
            while idx < tokens.len() {
                match tokens[idx].as_str() {
                    "--transactional" | "--atomic" => {
                        transactional = true;
                        idx += 1;
                    }
                    "--file" => {
                        if script_file.is_some() {
                            return Err(
                                "candidates macro --file may only be specified once".to_string()
                            );
                        }
                        idx += 1;
                        if idx >= tokens.len() {
                            return Err("candidates macro --file requires PATH".to_string());
                        }
                        script_file = Some(tokens[idx].trim().to_string());
                        idx += 1;
                    }
                    _ => break,
                }
            }
            let script = if let Some(path) = script_file {
                if idx != tokens.len() {
                    return Err(
                        "candidates macro does not accept inline script after --file PATH"
                            .to_string(),
                    );
                }
                format!("@{path}")
            } else {
                if idx >= tokens.len() {
                    return Err("candidates macro requires SCRIPT_OR_@FILE".to_string());
                }
                tokens[idx..].join(" ")
            };
            if script.trim().is_empty() {
                return Err("candidates macro requires non-empty script".to_string());
            }
            Ok(ShellCommand::CandidatesMacro {
                script,
                transactional,
            })
        }
        "template-list" => {
            if tokens.len() != 2 {
                return Err("candidates template-list takes no options".to_string());
            }
            Ok(ShellCommand::CandidatesTemplateList)
        }
        "template-show" => {
            if tokens.len() != 3 {
                return Err("candidates template-show requires TEMPLATE_NAME".to_string());
            }
            Ok(ShellCommand::CandidatesTemplateShow {
                name: tokens[2].clone(),
            })
        }
        "template-put" | "template-upsert" => {
            if tokens.len() < 4 {
                return Err(
                    "candidates template-put requires TEMPLATE_NAME (--script SCRIPT_OR_@FILE | --file PATH) [--description TEXT] [--details-url URL] [--param NAME|NAME=DEFAULT ...]"
                        .to_string(),
                );
            }
            let name = tokens[2].clone();
            let mut description: Option<String> = None;
            let mut details_url: Option<String> = None;
            let mut parameters: Vec<CandidateMacroTemplateParam> = vec![];
            let mut script: Option<String> = None;
            let mut idx = 3usize;
            while idx < tokens.len() {
                match tokens[idx].as_str() {
                    "--description" => {
                        description = Some(parse_option_path(
                            tokens,
                            &mut idx,
                            "--description",
                            "candidates template-put",
                        )?);
                    }
                    "--details-url" | "--url" => {
                        if details_url.is_some() {
                            return Err(
                                "candidates template-put details URL was already specified"
                                    .to_string(),
                            );
                        }
                        details_url = Some(parse_option_path(
                            tokens,
                            &mut idx,
                            "--details-url",
                            "candidates template-put",
                        )?);
                    }
                    "--param" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--param",
                            "candidates template-put",
                        )?;
                        parameters.push(parse_candidate_template_param_spec(&raw)?);
                    }
                    "--script" => {
                        if script.is_some() {
                            return Err(
                                "candidates template-put script was already specified".to_string()
                            );
                        }
                        script = Some(parse_option_path(
                            tokens,
                            &mut idx,
                            "--script",
                            "candidates template-put",
                        )?);
                    }
                    "--file" => {
                        if script.is_some() {
                            return Err(
                                "candidates template-put script was already specified".to_string()
                            );
                        }
                        let path = parse_option_path(
                            tokens,
                            &mut idx,
                            "--file",
                            "candidates template-put",
                        )?;
                        script = Some(format!("@{path}"));
                    }
                    other => {
                        return Err(format!(
                            "Unknown option '{other}' for candidates template-put"
                        ));
                    }
                }
            }
            let script = script.ok_or_else(|| {
                "candidates template-put requires --script SCRIPT_OR_@FILE or --file PATH"
                    .to_string()
            })?;
            Ok(ShellCommand::CandidatesTemplateUpsert {
                name,
                description,
                details_url,
                parameters,
                script,
            })
        }
        "template-delete" => {
            if tokens.len() != 3 {
                return Err("candidates template-delete requires TEMPLATE_NAME".to_string());
            }
            Ok(ShellCommand::CandidatesTemplateDelete {
                name: tokens[2].clone(),
            })
        }
        "template-run" => {
            if tokens.len() < 3 {
                return Err(
                    "candidates template-run requires TEMPLATE_NAME [--bind KEY=VALUE ...] [--transactional]"
                        .to_string(),
                );
            }
            let name = tokens[2].clone();
            let mut bindings: HashMap<String, String> = HashMap::new();
            let mut transactional = false;
            let mut idx = 3usize;
            while idx < tokens.len() {
                match tokens[idx].as_str() {
                    "--bind" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--bind",
                            "candidates template-run",
                        )?;
                        let (key, value) = parse_template_binding(&raw)?;
                        if bindings.insert(key.clone(), value).is_some() {
                            return Err(format!(
                                "Duplicate --bind key '{}' in candidates template-run",
                                key
                            ));
                        }
                    }
                    "--transactional" | "--atomic" => {
                        transactional = true;
                        idx += 1;
                    }
                    other => {
                        return Err(format!(
                            "Unknown option '{other}' for candidates template-run"
                        ));
                    }
                }
            }
            Ok(ShellCommand::CandidatesTemplateRun {
                name,
                bindings,
                transactional,
            })
        }
        other => Err(format!(
            "Unknown candidates subcommand '{other}' (expected list, delete, generate, generate-between-anchors, show, metrics, score, score-distance, score-weighted, top-k, pareto, filter, set-op, macro, template-list, template-show, template-put, template-delete, template-run)"
        )),
    }
}

pub(super) fn parse_guides_command(tokens: &[String]) -> Result<ShellCommand, String> {
    if tokens.len() < 2 {
        return Err(
            "guides requires a subcommand: list, show, put, delete, filter, filter-show, oligos-generate, oligos-list, oligos-show, oligos-export, protocol-export, off-target-import, off-target-list, off-target-show"
                .to_string(),
        );
    }
    match tokens[1].as_str() {
        "list" => {
            if tokens.len() > 2 {
                return Err("guides list takes no options".to_string());
            }
            Ok(ShellCommand::GuidesList)
        }
        "show" => {
            if tokens.len() < 3 {
                return Err(
                    "guides show requires GUIDE_SET_ID [--limit N] [--offset N]".to_string()
                );
            }
            let guide_set_id = tokens[2].clone();
            let mut limit = DEFAULT_GUIDE_PAGE_SIZE;
            let mut offset = 0usize;
            let mut idx = 3usize;
            while idx < tokens.len() {
                match tokens[idx].as_str() {
                    "--limit" => {
                        let raw = parse_option_path(tokens, &mut idx, "--limit", "guides show")?;
                        limit = raw
                            .parse::<usize>()
                            .map_err(|e| format!("Invalid --limit value '{raw}': {e}"))?;
                        if limit == 0 {
                            return Err("--limit must be >= 1".to_string());
                        }
                    }
                    "--offset" => {
                        let raw = parse_option_path(tokens, &mut idx, "--offset", "guides show")?;
                        offset = raw
                            .parse::<usize>()
                            .map_err(|e| format!("Invalid --offset value '{raw}': {e}"))?;
                    }
                    other => return Err(format!("Unknown option '{other}' for guides show")),
                }
            }
            Ok(ShellCommand::GuidesShow {
                guide_set_id,
                limit,
                offset,
            })
        }
        "put" | "upsert" => {
            if tokens.len() < 4 {
                return Err(
                    "guides put requires GUIDE_SET_ID (--json JSON|@FILE | --file PATH)"
                        .to_string(),
                );
            }
            let guide_set_id = tokens[2].clone();
            let mut guides_json: Option<String> = None;
            let mut idx = 3usize;
            while idx < tokens.len() {
                match tokens[idx].as_str() {
                    "--json" => {
                        if guides_json.is_some() {
                            return Err("guides put JSON payload was already specified".to_string());
                        }
                        guides_json =
                            Some(parse_option_path(tokens, &mut idx, "--json", "guides put")?);
                    }
                    "--file" => {
                        if guides_json.is_some() {
                            return Err("guides put JSON payload was already specified".to_string());
                        }
                        let path = parse_option_path(tokens, &mut idx, "--file", "guides put")?;
                        guides_json = Some(format!("@{path}"));
                    }
                    other => return Err(format!("Unknown option '{other}' for guides put")),
                }
            }
            let guides_json = guides_json.ok_or_else(|| {
                "guides put requires --json JSON|@FILE or --file PATH".to_string()
            })?;
            Ok(ShellCommand::GuidesPut {
                guide_set_id,
                guides_json,
            })
        }
        "delete" => {
            if tokens.len() != 3 {
                return Err("guides delete requires GUIDE_SET_ID".to_string());
            }
            Ok(ShellCommand::GuidesDelete {
                guide_set_id: tokens[2].clone(),
            })
        }
        "filter" => {
            if tokens.len() < 3 {
                return Err(
                    "guides filter requires GUIDE_SET_ID [--config JSON|@FILE] [--config-file PATH] [--output-set GUIDE_SET_ID]"
                        .to_string(),
                );
            }
            let guide_set_id = tokens[2].clone();
            let mut config_json: Option<String> = None;
            let mut output_guide_set_id: Option<String> = None;
            let mut idx = 3usize;
            while idx < tokens.len() {
                match tokens[idx].as_str() {
                    "--config" => {
                        if config_json.is_some() {
                            return Err("guides filter config was already specified".to_string());
                        }
                        config_json = Some(parse_option_path(
                            tokens,
                            &mut idx,
                            "--config",
                            "guides filter",
                        )?);
                    }
                    "--config-file" => {
                        if config_json.is_some() {
                            return Err("guides filter config was already specified".to_string());
                        }
                        let path =
                            parse_option_path(tokens, &mut idx, "--config-file", "guides filter")?;
                        config_json = Some(format!("@{path}"));
                    }
                    "--output-set" => {
                        output_guide_set_id = Some(parse_option_path(
                            tokens,
                            &mut idx,
                            "--output-set",
                            "guides filter",
                        )?);
                    }
                    other => return Err(format!("Unknown option '{other}' for guides filter")),
                }
            }
            Ok(ShellCommand::GuidesFilter {
                guide_set_id,
                config_json,
                output_guide_set_id,
            })
        }
        "filter-show" => {
            if tokens.len() != 3 {
                return Err("guides filter-show requires GUIDE_SET_ID".to_string());
            }
            Ok(ShellCommand::GuidesFilterShow {
                guide_set_id: tokens[2].clone(),
            })
        }
        "oligos-generate" => {
            if tokens.len() < 4 {
                return Err(
                    "guides oligos-generate requires GUIDE_SET_ID TEMPLATE_ID [--apply-5prime-g-extension] [--output-oligo-set ID] [--passed-only]"
                        .to_string(),
                );
            }
            let guide_set_id = tokens[2].clone();
            let template_id = tokens[3].clone();
            let mut apply_5prime_g_extension = false;
            let mut output_oligo_set_id: Option<String> = None;
            let mut passed_only = false;
            let mut idx = 4usize;
            while idx < tokens.len() {
                match tokens[idx].as_str() {
                    "--apply-5prime-g-extension" => {
                        apply_5prime_g_extension = true;
                        idx += 1;
                    }
                    "--output-oligo-set" => {
                        output_oligo_set_id = Some(parse_option_path(
                            tokens,
                            &mut idx,
                            "--output-oligo-set",
                            "guides oligos-generate",
                        )?);
                    }
                    "--passed-only" => {
                        passed_only = true;
                        idx += 1;
                    }
                    other => {
                        return Err(format!(
                            "Unknown option '{other}' for guides oligos-generate"
                        ));
                    }
                }
            }
            Ok(ShellCommand::GuidesOligosGenerate {
                guide_set_id,
                template_id,
                apply_5prime_g_extension,
                output_oligo_set_id,
                passed_only,
            })
        }
        "oligos-list" => {
            let mut guide_set_id: Option<String> = None;
            let mut idx = 2usize;
            while idx < tokens.len() {
                match tokens[idx].as_str() {
                    "--guide-set" => {
                        guide_set_id = Some(parse_option_path(
                            tokens,
                            &mut idx,
                            "--guide-set",
                            "guides oligos-list",
                        )?);
                    }
                    other => {
                        return Err(format!("Unknown option '{other}' for guides oligos-list"));
                    }
                }
            }
            Ok(ShellCommand::GuidesOligosList { guide_set_id })
        }
        "oligos-show" => {
            if tokens.len() != 3 {
                return Err("guides oligos-show requires OLIGO_SET_ID".to_string());
            }
            Ok(ShellCommand::GuidesOligosShow {
                oligo_set_id: tokens[2].clone(),
            })
        }
        "oligos-export" => {
            if tokens.len() < 4 {
                return Err(
                    "guides oligos-export requires GUIDE_SET_ID OUTPUT_PATH [--format csv_table|plate_csv|fasta] [--plate 96|384] [--oligo-set ID]"
                        .to_string(),
                );
            }
            let guide_set_id = tokens[2].clone();
            let path = tokens[3].clone();
            let mut format = GuideOligoExportFormat::CsvTable;
            let mut plate_format: Option<GuideOligoPlateFormat> = None;
            let mut oligo_set_id: Option<String> = None;
            let mut idx = 4usize;
            while idx < tokens.len() {
                match tokens[idx].as_str() {
                    "--format" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--format",
                            "guides oligos-export",
                        )?;
                        format = parse_guide_export_format(&raw)?;
                    }
                    "--plate" => {
                        let raw =
                            parse_option_path(tokens, &mut idx, "--plate", "guides oligos-export")?;
                        plate_format = Some(parse_guide_plate_format(&raw)?);
                    }
                    "--oligo-set" => {
                        oligo_set_id = Some(parse_option_path(
                            tokens,
                            &mut idx,
                            "--oligo-set",
                            "guides oligos-export",
                        )?);
                    }
                    other => {
                        return Err(format!("Unknown option '{other}' for guides oligos-export"));
                    }
                }
            }
            Ok(ShellCommand::GuidesOligosExport {
                guide_set_id,
                oligo_set_id,
                format,
                path,
                plate_format,
            })
        }
        "protocol-export" => {
            if tokens.len() < 4 {
                return Err(
                    "guides protocol-export requires GUIDE_SET_ID OUTPUT_PATH [--oligo-set ID] [--no-qc]"
                        .to_string(),
                );
            }
            let guide_set_id = tokens[2].clone();
            let path = tokens[3].clone();
            let mut oligo_set_id: Option<String> = None;
            let mut include_qc_checklist = true;
            let mut idx = 4usize;
            while idx < tokens.len() {
                match tokens[idx].as_str() {
                    "--oligo-set" => {
                        oligo_set_id = Some(parse_option_path(
                            tokens,
                            &mut idx,
                            "--oligo-set",
                            "guides protocol-export",
                        )?);
                    }
                    "--no-qc" => {
                        include_qc_checklist = false;
                        idx += 1;
                    }
                    "--with-qc" => {
                        include_qc_checklist = true;
                        idx += 1;
                    }
                    other => {
                        return Err(format!(
                            "Unknown option '{other}' for guides protocol-export"
                        ));
                    }
                }
            }
            Ok(ShellCommand::GuidesProtocolExport {
                guide_set_id,
                oligo_set_id,
                path,
                include_qc_checklist,
            })
        }
        "off-target-import" => {
            if tokens.len() < 6 {
                return Err(
                    "guides off-target-import requires --path FILE --sha256 DIGEST [--max-hits N]"
                        .to_string(),
                );
            }
            let mut path = None;
            let mut expected_sha256 = None;
            let mut max_hits = None;
            let mut index = 2;
            while index < tokens.len() {
                match tokens[index].as_str() {
                    "--path" if index + 1 < tokens.len() => {
                        path = Some(tokens[index + 1].clone());
                        index += 2;
                    }
                    "--sha256" if index + 1 < tokens.len() => {
                        expected_sha256 = Some(tokens[index + 1].clone());
                        index += 2;
                    }
                    "--max-hits" if index + 1 < tokens.len() => {
                        max_hits = Some(tokens[index + 1].parse::<usize>().map_err(|_| {
                            "guides off-target-import --max-hits must be an integer".to_string()
                        })?);
                        index += 2;
                    }
                    other => {
                        return Err(format!(
                            "Unknown option '{other}' for guides off-target-import"
                        ));
                    }
                }
            }
            Ok(ShellCommand::GuidesOffTargetImport {
                path: path
                    .ok_or_else(|| "guides off-target-import requires --path FILE".to_string())?,
                expected_sha256: expected_sha256.ok_or_else(|| {
                    "guides off-target-import requires --sha256 DIGEST".to_string()
                })?,
                max_hits,
            })
        }
        "off-target-list" => {
            if tokens.len() != 2 {
                return Err("guides off-target-list takes no options".to_string());
            }
            Ok(ShellCommand::GuidesOffTargetList)
        }
        "off-target-show" => {
            if tokens.len() != 3 {
                return Err("guides off-target-show requires REPORT_ID".to_string());
            }
            Ok(ShellCommand::GuidesOffTargetShow {
                report_id: tokens[2].clone(),
            })
        }
        other => Err(format!(
            "Unknown guides subcommand '{other}' (expected list, show, put, delete, filter, filter-show, oligos-generate, oligos-list, oligos-show, oligos-export, protocol-export, off-target-import, off-target-list, off-target-show)"
        )),
    }
}

pub(super) fn sequence_feature_roi_range_0based(
    dna: &DNAsequence,
    feature_id: usize,
) -> Result<(usize, usize), String> {
    let feature = dna
        .features()
        .get(feature_id)
        .ok_or_else(|| format!("Feature id {feature_id} is out of range"))?;
    let mut ranges: Vec<(usize, usize)> = Vec::new();
    collect_location_ranges_usize(&feature.location, &mut ranges);
    if ranges.is_empty() {
        let (from, to) = feature
            .location
            .find_bounds()
            .map_err(|e| format!("Could not read bounds for feature id {feature_id}: {e}"))?;
        if from < 0 || to < 0 {
            return Err(format!("Feature id {feature_id} has negative bounds"));
        }
        ranges.push((from as usize, to as usize));
    }
    let seq_len = dna.len();
    if seq_len == 0 {
        return Err("Template sequence is empty".to_string());
    }
    let start = ranges
        .iter()
        .map(|(start, _)| *start)
        .min()
        .ok_or_else(|| format!("Feature id {feature_id} has no usable ranges"))?;
    if start >= seq_len {
        return Err(format!(
            "Feature id {feature_id} starts outside sequence length {seq_len}"
        ));
    }
    let end_exclusive = ranges
        .iter()
        .map(|(_, end)| *end)
        .max()
        .ok_or_else(|| format!("Feature id {feature_id} has no usable ranges"))?
        .min(seq_len);
    if end_exclusive <= start {
        return Err(format!(
            "Feature id {feature_id} has invalid range {}..{} for sequence length {seq_len}",
            start, end_exclusive
        ));
    }
    Ok((start, end_exclusive))
}

fn parse_feature_range(raw: &str, context: &str) -> Result<(usize, usize), String> {
    let trimmed = raw.trim();
    let (left, right) = if let Some((left, right)) = trimmed.split_once("..") {
        (left.trim(), right.trim())
    } else if let Some((left, right)) = trimmed.split_once(':') {
        (left.trim(), right.trim())
    } else {
        return Err(format!(
            "Invalid --range value '{raw}' for {context}; expected START..END"
        ));
    };
    let start = left
        .parse::<usize>()
        .map_err(|e| format!("Invalid range start '{left}' for {context}: {e}"))?;
    let end_exclusive = right
        .parse::<usize>()
        .map_err(|e| format!("Invalid range end '{right}' for {context}: {e}"))?;
    if end_exclusive <= start {
        return Err(format!(
            "Invalid --range value '{raw}' for {context}: end must be > start"
        ));
    }
    Ok((start, end_exclusive))
}

fn parse_genomic_motif_interval(
    raw: &str,
    generated_index: usize,
) -> Result<GenomicMotifEvidenceInterval, String> {
    let trimmed = raw.trim();
    let (explicit_id, coordinates) = match trimmed.split_once('=') {
        Some((id, coordinates)) => (Some(id.trim()), coordinates.trim()),
        None => (None, trimmed),
    };
    let (chromosome, span) = coordinates.rsplit_once(':').ok_or_else(|| {
        format!(
            "Invalid --region value '{raw}' for features genomic-motif-evidence; expected [ID=]CHR:START..END"
        )
    })?;
    let chromosome = chromosome.trim();
    if chromosome.is_empty() {
        return Err("features genomic-motif-evidence chromosome must not be empty".to_string());
    }
    let (start, end) = span.split_once("..").ok_or_else(|| {
        format!(
            "Invalid --region value '{raw}' for features genomic-motif-evidence; expected [ID=]CHR:START..END"
        )
    })?;
    let start_0based = start.trim().parse::<u64>().map_err(|error| {
        format!(
            "Invalid genomic interval start '{}' for features genomic-motif-evidence: {error}",
            start.trim()
        )
    })?;
    let end_0based_exclusive = end.trim().parse::<u64>().map_err(|error| {
        format!(
            "Invalid genomic interval end '{}' for features genomic-motif-evidence: {error}",
            end.trim()
        )
    })?;
    if end_0based_exclusive <= start_0based {
        return Err(format!(
            "Invalid --region value '{raw}' for features genomic-motif-evidence: end must be greater than start"
        ));
    }
    let interval_id = explicit_id
        .filter(|value| !value.is_empty())
        .map(str::to_string)
        .unwrap_or_else(|| format!("region-{generated_index}"));
    Ok(GenomicMotifEvidenceInterval {
        interval_id,
        label: None,
        chromosome: chromosome.to_string(),
        start_0based,
        end_0based_exclusive,
    })
}

fn parse_feature_query_strand(raw: &str) -> Result<SequenceFeatureStrandFilter, String> {
    match raw.trim().to_ascii_lowercase().as_str() {
        "any" => Ok(SequenceFeatureStrandFilter::Any),
        "forward" | "+" | "plus" => Ok(SequenceFeatureStrandFilter::Forward),
        "reverse" | "-" | "minus" => Ok(SequenceFeatureStrandFilter::Reverse),
        other => Err(format!(
            "Unsupported --strand value '{other}' (expected any|forward|reverse)"
        )),
    }
}

fn parse_feature_query_sort(raw: &str) -> Result<SequenceFeatureSortBy, String> {
    match raw.trim().to_ascii_lowercase().as_str() {
        "feature_id" | "id" => Ok(SequenceFeatureSortBy::FeatureId),
        "start" => Ok(SequenceFeatureSortBy::Start),
        "end" => Ok(SequenceFeatureSortBy::End),
        "kind" => Ok(SequenceFeatureSortBy::Kind),
        "length" | "len" => Ok(SequenceFeatureSortBy::Length),
        other => Err(format!(
            "Unsupported --sort value '{other}' (expected feature_id|start|end|kind|length)"
        )),
    }
}

fn parse_feature_qual_key_value(raw: &str, flag: &str) -> Result<(String, String), String> {
    let Some((key, value)) = raw.split_once('=') else {
        return Err(format!("{flag} requires KEY=VALUE (received '{raw}')"));
    };
    let key = key.trim().to_string();
    let value = value.trim().to_string();
    if key.is_empty() {
        return Err(format!("{flag} requires non-empty KEY"));
    }
    if value.is_empty() {
        return Err(format!("{flag} requires non-empty VALUE"));
    }
    Ok((key, value))
}

#[derive(Default)]
struct FeatureQueryOptionState {
    range_arg: Option<(usize, usize)>,
    start_arg: Option<usize>,
    end_arg: Option<usize>,
    nearest_to_arg: Option<usize>,
}

fn parse_feature_bed_coordinate_mode(raw: &str) -> Result<FeatureBedCoordinateMode, String> {
    match raw.trim().to_ascii_lowercase().as_str() {
        "auto" => Ok(FeatureBedCoordinateMode::Auto),
        "local" => Ok(FeatureBedCoordinateMode::Local),
        "genomic" => Ok(FeatureBedCoordinateMode::Genomic),
        other => Err(format!(
            "Unsupported --coordinate-mode value '{other}' (expected auto|local|genomic)"
        )),
    }
}

fn parse_inline_sequence_topology(raw: &str) -> Result<InlineSequenceTopology, String> {
    match raw.trim().to_ascii_lowercase().as_str() {
        "linear" | "lin" => Ok(InlineSequenceTopology::Linear),
        "circular" | "circ" => Ok(InlineSequenceTopology::Circular),
        other => Err(format!(
            "Unsupported --topology value '{other}' (expected linear|circular)"
        )),
    }
}

fn parse_tf_threshold_override_value(
    raw: &str,
    flag: &str,
    context: &str,
) -> Result<(String, f64), String> {
    let Some((tf, value)) = raw.split_once('=') else {
        return Err(format!(
            "{flag} for {context} requires TF=VALUE (received '{raw}')"
        ));
    };
    let tf = tf.trim().to_string();
    if tf.is_empty() {
        return Err(format!("{flag} for {context} requires non-empty TF"));
    }
    let value = value
        .trim()
        .parse::<f64>()
        .map_err(|e| format!("Invalid {flag} value '{raw}' for {context}: {e}"))?;
    Ok((tf, value))
}

fn try_parse_feature_query_option(
    tokens: &[String],
    idx: &mut usize,
    context: &str,
    query: &mut SequenceFeatureQuery,
    state: &mut FeatureQueryOptionState,
) -> Result<bool, String> {
    match tokens[*idx].as_str() {
        "--kind" => {
            let raw = parse_option_path(tokens, idx, "--kind", context)?;
            let trimmed = raw.trim();
            if !trimmed.is_empty() {
                query.kind_in.push(trimmed.to_string());
            }
            Ok(true)
        }
        "--kind-not" => {
            let raw = parse_option_path(tokens, idx, "--kind-not", context)?;
            let trimmed = raw.trim();
            if !trimmed.is_empty() {
                query.kind_not_in.push(trimmed.to_string());
            }
            Ok(true)
        }
        "--range" => {
            let raw = parse_option_path(tokens, idx, "--range", context)?;
            if state.range_arg.is_some() {
                return Err("--range was specified multiple times".to_string());
            }
            state.range_arg = Some(parse_feature_range(&raw, context)?);
            Ok(true)
        }
        "--start" => {
            let raw = parse_option_path(tokens, idx, "--start", context)?;
            let parsed = raw
                .parse::<usize>()
                .map_err(|e| format!("Invalid --start value '{raw}': {e}"))?;
            state.start_arg = Some(parsed);
            Ok(true)
        }
        "--end" => {
            let raw = parse_option_path(tokens, idx, "--end", context)?;
            let parsed = raw
                .parse::<usize>()
                .map_err(|e| format!("Invalid --end value '{raw}': {e}"))?;
            state.end_arg = Some(parsed);
            Ok(true)
        }
        "--overlap" => {
            query.range_relation = SequenceFeatureRangeRelation::Overlap;
            *idx += 1;
            Ok(true)
        }
        "--within" => {
            query.range_relation = SequenceFeatureRangeRelation::Within;
            *idx += 1;
            Ok(true)
        }
        "--contains" => {
            query.range_relation = SequenceFeatureRangeRelation::Contains;
            *idx += 1;
            Ok(true)
        }
        "--strand" => {
            let raw = parse_option_path(tokens, idx, "--strand", context)?;
            query.strand = parse_feature_query_strand(&raw)?;
            Ok(true)
        }
        "--label" => {
            query.label_contains = Some(parse_option_path(tokens, idx, "--label", context)?);
            Ok(true)
        }
        "--label-regex" => {
            query.label_regex = Some(parse_option_path(tokens, idx, "--label-regex", context)?);
            Ok(true)
        }
        "--qual" => {
            let key = parse_option_path(tokens, idx, "--qual", context)?;
            query
                .qualifier_filters
                .push(SequenceFeatureQualifierFilter {
                    key,
                    ..SequenceFeatureQualifierFilter::default()
                });
            Ok(true)
        }
        "--qual-contains" => {
            let raw = parse_option_path(tokens, idx, "--qual-contains", context)?;
            let (key, value_contains) = parse_feature_qual_key_value(&raw, "--qual-contains")?;
            query
                .qualifier_filters
                .push(SequenceFeatureQualifierFilter {
                    key,
                    value_contains: Some(value_contains),
                    ..SequenceFeatureQualifierFilter::default()
                });
            Ok(true)
        }
        "--qual-regex" => {
            let raw = parse_option_path(tokens, idx, "--qual-regex", context)?;
            let (key, value_regex) = parse_feature_qual_key_value(&raw, "--qual-regex")?;
            query
                .qualifier_filters
                .push(SequenceFeatureQualifierFilter {
                    key,
                    value_regex: Some(value_regex),
                    ..SequenceFeatureQualifierFilter::default()
                });
            Ok(true)
        }
        "--min-len" => {
            let raw = parse_option_path(tokens, idx, "--min-len", context)?;
            let parsed = raw
                .parse::<usize>()
                .map_err(|e| format!("Invalid --min-len value '{raw}': {e}"))?;
            query.min_len_bp = Some(parsed);
            Ok(true)
        }
        "--max-len" => {
            let raw = parse_option_path(tokens, idx, "--max-len", context)?;
            let parsed = raw
                .parse::<usize>()
                .map_err(|e| format!("Invalid --max-len value '{raw}': {e}"))?;
            query.max_len_bp = Some(parsed);
            Ok(true)
        }
        "--nearest-to" | "--nearest" => {
            let flag = tokens[*idx].clone();
            let raw = parse_option_path(tokens, idx, &flag, context)?;
            if state.nearest_to_arg.is_some() {
                return Err("--nearest-to was specified multiple times".to_string());
            }
            state.nearest_to_arg = Some(
                raw.parse::<usize>()
                    .map_err(|e| format!("Invalid {flag} value '{raw}': {e}"))?,
            );
            Ok(true)
        }
        "--limit" => {
            let raw = parse_option_path(tokens, idx, "--limit", context)?;
            let parsed = raw
                .parse::<usize>()
                .map_err(|e| format!("Invalid --limit value '{raw}': {e}"))?;
            if parsed == 0 {
                return Err("--limit must be >= 1".to_string());
            }
            query.limit = Some(parsed);
            Ok(true)
        }
        "--offset" => {
            let raw = parse_option_path(tokens, idx, "--offset", context)?;
            query.offset = raw
                .parse::<usize>()
                .map_err(|e| format!("Invalid --offset value '{raw}': {e}"))?;
            Ok(true)
        }
        "--sort" => {
            let raw = parse_option_path(tokens, idx, "--sort", context)?;
            query.sort_by = parse_feature_query_sort(&raw)?;
            Ok(true)
        }
        "--desc" => {
            query.descending = true;
            *idx += 1;
            Ok(true)
        }
        "--asc" => {
            query.descending = false;
            *idx += 1;
            Ok(true)
        }
        "--include-source" => {
            query.include_source = true;
            *idx += 1;
            Ok(true)
        }
        "--include-qualifiers" => {
            query.include_qualifiers = true;
            *idx += 1;
            Ok(true)
        }
        _ => Ok(false),
    }
}

fn finalize_feature_query_options(
    state: FeatureQueryOptionState,
    context: &str,
    query: &mut SequenceFeatureQuery,
) -> Result<(), String> {
    if state.range_arg.is_some() && (state.start_arg.is_some() || state.end_arg.is_some()) {
        return Err(format!(
            "{context} accepts either --range START..END or --start/--end, not both"
        ));
    }
    if let Some((start, end_exclusive)) = state.range_arg {
        query.start_0based = Some(start);
        query.end_0based_exclusive = Some(end_exclusive);
    } else if state.start_arg.is_some() || state.end_arg.is_some() {
        let start = state
            .start_arg
            .ok_or_else(|| format!("{context} --start requires matching --end"))?;
        let end_exclusive = state
            .end_arg
            .ok_or_else(|| format!("{context} --end requires matching --start"))?;
        if end_exclusive <= start {
            return Err("--end must be > --start".to_string());
        }
        query.start_0based = Some(start);
        query.end_0based_exclusive = Some(end_exclusive);
    }
    query.nearest_to_0based = state.nearest_to_arg;
    Ok(())
}

fn build_sequence_scan_target_from_feature_state(
    seq_id: Option<String>,
    sequence_text: Option<String>,
    topology: InlineSequenceTopology,
    id_hint: Option<String>,
    state: FeatureQueryOptionState,
    context: &str,
) -> Result<SequenceScanTarget, String> {
    let (span_start_0based, span_end_0based_exclusive) =
        if state.range_arg.is_some() || state.start_arg.is_some() || state.end_arg.is_some() {
            let mut query = SequenceFeatureQuery::default();
            finalize_feature_query_options(state, context, &mut query)?;
            (query.start_0based, query.end_0based_exclusive)
        } else {
            (None, None)
        };
    match (seq_id, sequence_text) {
        (Some(seq_id), None) => Ok(SequenceScanTarget::SeqId {
            seq_id,
            span_start_0based,
            span_end_0based_exclusive,
        }),
        (None, Some(sequence_text)) => Ok(SequenceScanTarget::InlineSequence {
            sequence_text,
            topology,
            id_hint,
            span_start_0based,
            span_end_0based_exclusive,
        }),
        (Some(_), Some(_)) => Err(format!(
            "{context} accepts either SEQ_ID or --sequence-text DNA, not both"
        )),
        (None, None) => Err(format!(
            "{context} requires either SEQ_ID or --sequence-text DNA"
        )),
    }
}

fn build_sequence_scan_target_from_alignment_state(
    seq_id: Option<String>,
    sequence_text: Option<String>,
    topology: InlineSequenceTopology,
    id_hint: Option<String>,
    state: FeatureQueryOptionState,
    context: &str,
) -> Result<SequenceScanTarget, String> {
    if state.range_arg.is_some() && (state.start_arg.is_some() || state.end_arg.is_some()) {
        return Err(format!(
            "{context} accepts either --*-range START..END or --*-start/--*-end, not both"
        ));
    }
    let (span_start_0based, span_end_0based_exclusive) =
        if let Some((start, end_exclusive)) = state.range_arg {
            (Some(start), Some(end_exclusive))
        } else {
            (state.start_arg, state.end_arg)
        };
    match (seq_id, sequence_text) {
        (Some(seq_id), None) => Ok(SequenceScanTarget::SeqId {
            seq_id,
            span_start_0based,
            span_end_0based_exclusive,
        }),
        (None, Some(sequence_text)) => Ok(SequenceScanTarget::InlineSequence {
            sequence_text,
            topology,
            id_hint,
            span_start_0based,
            span_end_0based_exclusive,
        }),
        (Some(_), Some(_)) => Err(format!(
            "{context} accepts either SEQ_ID or inline sequence text, not both"
        )),
        (None, None) => Err(format!(
            "{context} requires either SEQ_ID or inline sequence text"
        )),
    }
}

fn parse_required_value(tokens: &[String], idx: &mut usize, flag: &str) -> Result<String, String> {
    if *idx >= tokens.len() {
        return Err(format!("{flag} requires a value"));
    }
    let value = tokens[*idx].clone();
    *idx += 1;
    Ok(value)
}

fn parse_repeat_environment_geometry_mode(
    raw: &str,
) -> Result<RepeatEnvironmentGeometryMode, String> {
    match raw.trim().to_ascii_lowercase().as_str() {
        "repeat_midpoint" | "repeat-midpoint" | "repeat" | "midpoint" => {
            Ok(RepeatEnvironmentGeometryMode::RepeatMidpoint)
        }
        "transcript_5utr_start" | "transcript-5utr-start" | "5utr" | "5utr_start" => {
            Ok(RepeatEnvironmentGeometryMode::Transcript5utrStart)
        }
        "pol2_promoter_upstream" | "pol2-promoter-upstream" | "promoter" | "promoter_upstream" => {
            Ok(RepeatEnvironmentGeometryMode::Pol2PromoterUpstream)
        }
        "cds_stop_context" | "cds-stop-context" | "stop" | "stop_context" => {
            Ok(RepeatEnvironmentGeometryMode::CdsStopContext)
        }
        other => Err(format!(
            "Unsupported repeat geometry mode '{other}', expected repeat_midpoint|transcript_5utr_start|pol2_promoter_upstream|cds_stop_context"
        )),
    }
}

fn parse_repeat_filter_option(
    tokens: &[String],
    idx: &mut usize,
    filter: &mut RepeatAnnotationFilter,
) -> Result<bool, String> {
    match tokens[*idx].as_str() {
        "--rep-name" | "--name" => {
            *idx += 1;
            filter
                .rep_names
                .push(parse_required_value(tokens, idx, "--rep-name")?);
            Ok(true)
        }
        "--rep-class" | "--class" => {
            *idx += 1;
            filter
                .rep_classes
                .push(parse_required_value(tokens, idx, "--rep-class")?);
            Ok(true)
        }
        "--rep-family" | "--family" => {
            *idx += 1;
            filter
                .rep_families
                .push(parse_required_value(tokens, idx, "--rep-family")?);
            Ok(true)
        }
        "--alias" | "--normalized-alias" => {
            *idx += 1;
            filter
                .normalized_aliases
                .push(parse_required_value(tokens, idx, "--alias")?);
            Ok(true)
        }
        "--chromosome" | "--chrom" => {
            *idx += 1;
            filter.chromosome = Some(parse_required_value(tokens, idx, "--chromosome")?);
            Ok(true)
        }
        _ => Ok(false),
    }
}

fn parse_promoter_expression_input_json(
    raw: &str,
) -> Result<Vec<PromoterExpressionEvidenceInput>, String> {
    let value: serde_json::Value = serde_json::from_str(raw)
        .map_err(|e| format!("Invalid promoter expression evidence JSON: {e}"))?;
    if value.is_array() {
        serde_json::from_value::<Vec<PromoterExpressionEvidenceInput>>(value)
            .map_err(|e| format!("Invalid promoter expression evidence JSON array: {e}"))
    } else {
        serde_json::from_value::<PromoterExpressionEvidenceInput>(value)
            .map(|row| vec![row])
            .map_err(|e| format!("Invalid promoter expression evidence JSON object: {e}"))
    }
}

fn parse_promoter_artifact_manifest_entry_json(
    raw: &str,
) -> Result<Vec<PromoterArtifactManifestEntry>, String> {
    let value: serde_json::Value =
        serde_json::from_str(raw).map_err(|e| format!("Invalid promoter artifact JSON: {e}"))?;
    if value.is_array() {
        serde_json::from_value::<Vec<PromoterArtifactManifestEntry>>(value)
            .map_err(|e| format!("Invalid promoter artifact JSON array: {e}"))
    } else {
        serde_json::from_value::<PromoterArtifactManifestEntry>(value)
            .map(|row| vec![row])
            .map_err(|e| format!("Invalid promoter artifact JSON object: {e}"))
    }
}

pub(super) fn parse_features_command(tokens: &[String]) -> Result<ShellCommand, String> {
    if matches!(
        tokens.get(1).map(String::as_str),
        Some("tss-tfbs-profiles" | "tss-tfbs-profiles-export")
    ) {
        return super::tss_profiles::parse_tss_profiles_command(tokens);
    }
    if tokens.len() < 2 {
        return Err(
            "features requires a subcommand: formula, edit-location, create, delete, split, merge, query, export-bed, repeat-query, repeat-overlaps, materialize-repeats, encode-ccre-overlaps, materialize-encode-ccres, ensembl-regulation-overlaps, materialize-ensembl-regulation, repeat-cohort, window-cohort-tfbs, promoter-evidence-matrix, promoter-isoform-comparison, promoter-expression-evidence, promoter-artifact-manifest, tfbs-summary, tfbs-score-tracks-svg, tfbs-track-similarity, tfbs-score-track-correlation-svg, tfbs-scan, genomic-motif-evidence, restriction-scan"
                .to_string(),
        );
    }
    match tokens[1].as_str() {
        "promoter-cofactors" => {
            if tokens.len() != 3 {
                return Err("features promoter-cofactors REQUEST_JSON_OR_@FILE".into());
            }
            let raw = if let Some(path) = tokens[2].strip_prefix('@') {
                let mut bytes = Vec::new();
                use std::io::Read;
                std::fs::File::open(path)
                    .map_err(|e| e.to_string())?
                    .take(1024 * 1024 + 1)
                    .read_to_end(&mut bytes)
                    .map_err(|e| e.to_string())?;
                if bytes.len() > 1024 * 1024 {
                    return Err("Request exceeds 1 MiB".into());
                }
                String::from_utf8(bytes).map_err(|e| e.to_string())?
            } else {
                tokens[2].clone()
            };
            let request = serde_json::from_str(&raw)
                .map_err(|e| format!("Invalid promoter-cofactor request: {e}"))?;
            crate::promoter_cofactors::validate_request(&request)?;
            Ok(ShellCommand::FeaturesPromoterCofactors { request })
        }
        "formula" | "resolve-formula" | "resolve_formula" => {
            if tokens.len() < 4 {
                return Err(
                    "features formula requires SEQ_ID EXPR (for example: features formula seq '=gene.upstream(1000) .. gene.tss')"
                        .to_string(),
                );
            }
            let seq_id = tokens[2].trim().to_string();
            if seq_id.is_empty() {
                return Err("features formula SEQ_ID must not be empty".to_string());
            }
            let expression = if matches!(tokens[3].as_str(), "--expr" | "--expression") {
                if tokens.len() < 5 {
                    return Err("features formula --expr requires a formula expression".to_string());
                }
                tokens[4..].join(" ")
            } else {
                tokens[3..].join(" ")
            };
            let expression = expression.trim().to_string();
            if expression.is_empty() {
                return Err("features formula expression must not be empty".to_string());
            }
            Ok(ShellCommand::FeaturesResolveFormula { seq_id, expression })
        }
        "edit-location" | "edit_location" => {
            if tokens.len() < 4 {
                return Err(
                    "features edit-location requires SEQ_ID FEATURE_INDEX --start-1based N --end-1based-inclusive M [--dry-run] [--expected-feature-fingerprint-sha256 SHA] [--path OUT.json]"
                        .to_string(),
                );
            }
            let seq_id = tokens[2].trim().to_string();
            if seq_id.is_empty() {
                return Err("features edit-location SEQ_ID must not be empty".to_string());
            }
            let feature_index = tokens[3].parse::<usize>().map_err(|_| {
                "features edit-location FEATURE_INDEX must be an integer".to_string()
            })?;
            let mut start_1based = None;
            let mut end_1based_inclusive = None;
            let mut segment_index = None;
            let mut dry_run = false;
            let mut expected_feature_fingerprint_sha256 = None;
            let mut path = None;
            let mut idx = 4usize;
            while idx < tokens.len() {
                match tokens[idx].as_str() {
                    "--start-1based" => {
                        idx += 1;
                        let raw = parse_required_value(tokens, &mut idx, "--start-1based")?;
                        start_1based = Some(parse_usize_option_value(&raw, "--start-1based")?);
                    }
                    "--end-1based-inclusive" => {
                        idx += 1;
                        let raw = parse_required_value(tokens, &mut idx, "--end-1based-inclusive")?;
                        end_1based_inclusive =
                            Some(parse_usize_option_value(&raw, "--end-1based-inclusive")?);
                    }
                    "--segment-index" => {
                        idx += 1;
                        let raw = parse_required_value(tokens, &mut idx, "--segment-index")?;
                        segment_index = Some(parse_usize_option_value(&raw, "--segment-index")?);
                    }
                    "--dry-run" => {
                        dry_run = true;
                        idx += 1;
                    }
                    "--expected-feature-fingerprint-sha256" | "--expected-fingerprint" => {
                        idx += 1;
                        expected_feature_fingerprint_sha256 = Some(parse_required_value(
                            tokens,
                            &mut idx,
                            "--expected-feature-fingerprint-sha256",
                        )?);
                    }
                    "--path" | "--output" => {
                        idx += 1;
                        path = Some(parse_required_value(tokens, &mut idx, "--path")?);
                    }
                    other => {
                        return Err(format!("Unknown features edit-location option '{other}'"));
                    }
                }
            }
            let start_1based = start_1based
                .ok_or_else(|| "features edit-location requires --start-1based N".to_string())?;
            let end_1based_inclusive = end_1based_inclusive.ok_or_else(|| {
                "features edit-location requires --end-1based-inclusive M".to_string()
            })?;
            if start_1based == 0 {
                return Err("features edit-location --start-1based must be at least 1".to_string());
            }
            if end_1based_inclusive < start_1based {
                return Err(
                    "features edit-location end must be greater than or equal to start".to_string(),
                );
            }
            if !dry_run && expected_feature_fingerprint_sha256.is_none() {
                return Err(
                    "features edit-location apply requires --expected-feature-fingerprint-sha256 from a dry-run preview"
                        .to_string(),
                );
            }
            Ok(ShellCommand::FeaturesEditLocation {
                seq_id,
                feature_index,
                segment_index,
                start_1based,
                end_1based_inclusive,
                dry_run,
                expected_feature_fingerprint_sha256,
                path,
            })
        }
        "create" => {
            if tokens.len() < 3 {
                return Err(
                    "features create requires SEQ_ID --kind KIND --start-1based N --end-1based-inclusive M [--strand forward|reverse] [--qualifier KEY[=VALUE] ...] [--dry-run] [--expected-annotation-state-fingerprint-sha256 SHA] [--path OUT.json]"
                        .to_string(),
                );
            }
            let seq_id = tokens[2].trim().to_string();
            if seq_id.is_empty() {
                return Err("features create SEQ_ID must not be empty".to_string());
            }
            let mut feature_kind = None;
            let mut start_1based = None;
            let mut end_1based_inclusive = None;
            let mut strand = FeatureLocationEditStrand::Forward;
            let mut qualifiers = Vec::new();
            let mut dry_run = false;
            let mut expected_annotation_state_fingerprint_sha256 = None;
            let mut path = None;
            let mut idx = 3usize;
            while idx < tokens.len() {
                match tokens[idx].as_str() {
                    "--kind" | "--feature-kind" => {
                        idx += 1;
                        feature_kind = Some(parse_required_value(tokens, &mut idx, "--kind")?);
                    }
                    "--start-1based" => {
                        idx += 1;
                        let raw = parse_required_value(tokens, &mut idx, "--start-1based")?;
                        start_1based = Some(parse_usize_option_value(&raw, "--start-1based")?);
                    }
                    "--end-1based-inclusive" => {
                        idx += 1;
                        let raw = parse_required_value(tokens, &mut idx, "--end-1based-inclusive")?;
                        end_1based_inclusive =
                            Some(parse_usize_option_value(&raw, "--end-1based-inclusive")?);
                    }
                    "--strand" => {
                        idx += 1;
                        let raw = parse_required_value(tokens, &mut idx, "--strand")?;
                        strand = match raw.trim().to_ascii_lowercase().as_str() {
                            "forward" | "plus" | "+" => FeatureLocationEditStrand::Forward,
                            "reverse" | "minus" | "-" => FeatureLocationEditStrand::Reverse,
                            _ => {
                                return Err(format!(
                                    "Unknown feature strand '{raw}' (expected forward|reverse)"
                                ));
                            }
                        };
                    }
                    "--qualifier" => {
                        idx += 1;
                        let raw = parse_required_value(tokens, &mut idx, "--qualifier")?;
                        let (key, value) = raw
                            .split_once('=')
                            .map_or((raw.as_str(), None), |(key, value)| {
                                (key, Some(value.to_string()))
                            });
                        if key.trim().is_empty() {
                            return Err(
                                "features create --qualifier key must not be empty".to_string()
                            );
                        }
                        qualifiers.push(FeatureRecordQualifier {
                            key: key.to_string(),
                            value,
                        });
                    }
                    "--dry-run" => {
                        dry_run = true;
                        idx += 1;
                    }
                    "--expected-annotation-state-fingerprint-sha256"
                    | "--expected-annotation-fingerprint" => {
                        idx += 1;
                        expected_annotation_state_fingerprint_sha256 = Some(parse_required_value(
                            tokens,
                            &mut idx,
                            "--expected-annotation-state-fingerprint-sha256",
                        )?);
                    }
                    "--path" | "--output" => {
                        idx += 1;
                        path = Some(parse_required_value(tokens, &mut idx, "--path")?);
                    }
                    other => return Err(format!("Unknown features create option '{other}'")),
                }
            }
            let feature_kind =
                feature_kind.ok_or_else(|| "features create requires --kind KIND".to_string())?;
            let start_1based = start_1based
                .ok_or_else(|| "features create requires --start-1based N".to_string())?;
            let end_1based_inclusive = end_1based_inclusive
                .ok_or_else(|| "features create requires --end-1based-inclusive M".to_string())?;
            if start_1based == 0 {
                return Err("features create --start-1based must be at least 1".to_string());
            }
            if end_1based_inclusive < start_1based {
                return Err(
                    "features create end must be greater than or equal to start".to_string()
                );
            }
            if !dry_run && expected_annotation_state_fingerprint_sha256.is_none() {
                return Err(
                    "features create apply requires --expected-annotation-state-fingerprint-sha256 from a dry-run preview"
                        .to_string(),
                );
            }
            Ok(ShellCommand::FeaturesCreate {
                seq_id,
                feature_kind,
                start_1based,
                end_1based_inclusive,
                strand,
                qualifiers,
                dry_run,
                expected_annotation_state_fingerprint_sha256,
                path,
            })
        }
        "delete" => {
            if tokens.len() < 4 {
                return Err(
                    "features delete requires SEQ_ID FEATURE_INDEX [--dry-run] [--expected-feature-fingerprint-sha256 SHA] [--expected-annotation-state-fingerprint-sha256 SHA] [--path OUT.json]"
                        .to_string(),
                );
            }
            let seq_id = tokens[2].trim().to_string();
            if seq_id.is_empty() {
                return Err("features delete SEQ_ID must not be empty".to_string());
            }
            let feature_index = tokens[3]
                .parse::<usize>()
                .map_err(|_| "features delete FEATURE_INDEX must be an integer".to_string())?;
            let mut dry_run = false;
            let mut expected_feature_fingerprint_sha256 = None;
            let mut expected_annotation_state_fingerprint_sha256 = None;
            let mut path = None;
            let mut idx = 4usize;
            while idx < tokens.len() {
                match tokens[idx].as_str() {
                    "--dry-run" => {
                        dry_run = true;
                        idx += 1;
                    }
                    "--expected-feature-fingerprint-sha256" | "--expected-fingerprint" => {
                        idx += 1;
                        expected_feature_fingerprint_sha256 = Some(parse_required_value(
                            tokens,
                            &mut idx,
                            "--expected-feature-fingerprint-sha256",
                        )?);
                    }
                    "--expected-annotation-state-fingerprint-sha256"
                    | "--expected-annotation-fingerprint" => {
                        idx += 1;
                        expected_annotation_state_fingerprint_sha256 = Some(parse_required_value(
                            tokens,
                            &mut idx,
                            "--expected-annotation-state-fingerprint-sha256",
                        )?);
                    }
                    "--path" | "--output" => {
                        idx += 1;
                        path = Some(parse_required_value(tokens, &mut idx, "--path")?);
                    }
                    other => return Err(format!("Unknown features delete option '{other}'")),
                }
            }
            if !dry_run
                && (expected_feature_fingerprint_sha256.is_none()
                    || expected_annotation_state_fingerprint_sha256.is_none())
            {
                return Err(
                    "features delete apply requires both --expected-feature-fingerprint-sha256 and --expected-annotation-state-fingerprint-sha256 from a dry-run preview"
                        .to_string(),
                );
            }
            Ok(ShellCommand::FeaturesDelete {
                seq_id,
                feature_index,
                dry_run,
                expected_feature_fingerprint_sha256,
                expected_annotation_state_fingerprint_sha256,
                path,
            })
        }
        "split" => {
            if tokens.len() < 4 {
                return Err(
                    "features split requires SEQ_ID FEATURE_INDEX --split-before-1based N [--dry-run] [--expected-feature-fingerprint-sha256 SHA] [--expected-annotation-state-fingerprint-sha256 SHA] [--path OUT.json]"
                        .to_string(),
                );
            }
            let seq_id = tokens[2].trim().to_string();
            if seq_id.is_empty() {
                return Err("features split SEQ_ID must not be empty".to_string());
            }
            let feature_index = tokens[3]
                .parse::<usize>()
                .map_err(|_| "features split FEATURE_INDEX must be an integer".to_string())?;
            let mut split_before_1based = None;
            let mut dry_run = false;
            let mut expected_feature_fingerprint_sha256 = None;
            let mut expected_annotation_state_fingerprint_sha256 = None;
            let mut path = None;
            let mut idx = 4usize;
            while idx < tokens.len() {
                match tokens[idx].as_str() {
                    "--split-before-1based" => {
                        idx += 1;
                        let raw = parse_required_value(tokens, &mut idx, "--split-before-1based")?;
                        split_before_1based =
                            Some(parse_usize_option_value(&raw, "--split-before-1based")?);
                    }
                    "--dry-run" => {
                        dry_run = true;
                        idx += 1;
                    }
                    "--expected-feature-fingerprint-sha256" | "--expected-fingerprint" => {
                        idx += 1;
                        expected_feature_fingerprint_sha256 = Some(parse_required_value(
                            tokens,
                            &mut idx,
                            "--expected-feature-fingerprint-sha256",
                        )?);
                    }
                    "--expected-annotation-state-fingerprint-sha256"
                    | "--expected-annotation-fingerprint" => {
                        idx += 1;
                        expected_annotation_state_fingerprint_sha256 = Some(parse_required_value(
                            tokens,
                            &mut idx,
                            "--expected-annotation-state-fingerprint-sha256",
                        )?);
                    }
                    "--path" | "--output" => {
                        idx += 1;
                        path = Some(parse_required_value(tokens, &mut idx, "--path")?);
                    }
                    other => return Err(format!("Unknown features split option '{other}'")),
                }
            }
            let split_before_1based = split_before_1based
                .ok_or_else(|| "features split requires --split-before-1based N".to_string())?;
            if split_before_1based == 0 {
                return Err("features split --split-before-1based must be at least 1".to_string());
            }
            if !dry_run
                && (expected_feature_fingerprint_sha256.is_none()
                    || expected_annotation_state_fingerprint_sha256.is_none())
            {
                return Err(
                    "features split apply requires both --expected-feature-fingerprint-sha256 and --expected-annotation-state-fingerprint-sha256 from a dry-run preview"
                        .to_string(),
                );
            }
            Ok(ShellCommand::FeaturesSplit {
                seq_id,
                feature_index,
                split_before_1based,
                dry_run,
                expected_feature_fingerprint_sha256,
                expected_annotation_state_fingerprint_sha256,
                path,
            })
        }
        "merge" => {
            if tokens.len() < 5 {
                return Err(
                    "features merge requires SEQ_ID FIRST_FEATURE_INDEX SECOND_FEATURE_INDEX [--dry-run] [--expected-first-feature-fingerprint-sha256 SHA] [--expected-second-feature-fingerprint-sha256 SHA] [--expected-annotation-state-fingerprint-sha256 SHA] [--path OUT.json]"
                        .to_string(),
                );
            }
            let seq_id = tokens[2].trim().to_string();
            if seq_id.is_empty() {
                return Err("features merge SEQ_ID must not be empty".to_string());
            }
            let first_feature_index = tokens[3]
                .parse::<usize>()
                .map_err(|_| "features merge FIRST_FEATURE_INDEX must be an integer".to_string())?;
            let second_feature_index = tokens[4].parse::<usize>().map_err(|_| {
                "features merge SECOND_FEATURE_INDEX must be an integer".to_string()
            })?;
            if first_feature_index == second_feature_index {
                return Err("features merge requires two distinct feature indices".to_string());
            }
            let mut dry_run = false;
            let mut expected_first_feature_fingerprint_sha256 = None;
            let mut expected_second_feature_fingerprint_sha256 = None;
            let mut expected_annotation_state_fingerprint_sha256 = None;
            let mut path = None;
            let mut idx = 5usize;
            while idx < tokens.len() {
                match tokens[idx].as_str() {
                    "--dry-run" => {
                        dry_run = true;
                        idx += 1;
                    }
                    "--expected-first-feature-fingerprint-sha256" => {
                        idx += 1;
                        expected_first_feature_fingerprint_sha256 = Some(parse_required_value(
                            tokens,
                            &mut idx,
                            "--expected-first-feature-fingerprint-sha256",
                        )?);
                    }
                    "--expected-second-feature-fingerprint-sha256" => {
                        idx += 1;
                        expected_second_feature_fingerprint_sha256 = Some(parse_required_value(
                            tokens,
                            &mut idx,
                            "--expected-second-feature-fingerprint-sha256",
                        )?);
                    }
                    "--expected-annotation-state-fingerprint-sha256"
                    | "--expected-annotation-fingerprint" => {
                        idx += 1;
                        expected_annotation_state_fingerprint_sha256 = Some(parse_required_value(
                            tokens,
                            &mut idx,
                            "--expected-annotation-state-fingerprint-sha256",
                        )?);
                    }
                    "--path" | "--output" => {
                        idx += 1;
                        path = Some(parse_required_value(tokens, &mut idx, "--path")?);
                    }
                    other => return Err(format!("Unknown features merge option '{other}'")),
                }
            }
            if !dry_run
                && (expected_first_feature_fingerprint_sha256.is_none()
                    || expected_second_feature_fingerprint_sha256.is_none()
                    || expected_annotation_state_fingerprint_sha256.is_none())
            {
                return Err(
                    "features merge apply requires --expected-first-feature-fingerprint-sha256, --expected-second-feature-fingerprint-sha256, and --expected-annotation-state-fingerprint-sha256 from a dry-run preview"
                        .to_string(),
                );
            }
            Ok(ShellCommand::FeaturesMerge {
                seq_id,
                first_feature_index,
                second_feature_index,
                dry_run,
                expected_first_feature_fingerprint_sha256,
                expected_second_feature_fingerprint_sha256,
                expected_annotation_state_fingerprint_sha256,
                path,
            })
        }
        "repeat-query" | "repeats-query" => {
            if tokens.len() < 5 {
                return Err(
                    "features repeat-query requires GENOME_ID --rmsk PATH [--rep-class CLASS] [--rep-family FAMILY] [--rep-name NAME] [--alias ALIAS] [--chromosome CHR] [--range START..END] [--limit N] [--path PATH]"
                        .to_string(),
                );
            }
            let genome_id = tokens[2].clone();
            let mut rmsk_path: Option<String> = None;
            let mut filter = RepeatAnnotationFilter::default();
            let mut limit = None;
            let mut path = None;
            let mut idx = 3usize;
            while idx < tokens.len() {
                if parse_repeat_filter_option(tokens, &mut idx, &mut filter)? {
                    continue;
                }
                match tokens[idx].as_str() {
                    "--rmsk" | "--rmsk-path" => {
                        idx += 1;
                        rmsk_path = Some(parse_required_value(tokens, &mut idx, "--rmsk")?);
                    }
                    "--range" => {
                        idx += 1;
                        let raw = parse_required_value(tokens, &mut idx, "--range")?;
                        let (start, end) = parse_feature_range(&raw, "features repeat-query")?;
                        filter.span_start_0based = Some(start);
                        filter.span_end_0based_exclusive = Some(end);
                    }
                    "--limit" => {
                        idx += 1;
                        let raw = parse_required_value(tokens, &mut idx, "--limit")?;
                        limit = Some(parse_usize_option_value(&raw, "--limit")?);
                    }
                    "--path" | "--output" => {
                        idx += 1;
                        path = Some(parse_required_value(tokens, &mut idx, "--path")?);
                    }
                    other => {
                        return Err(format!("Unknown features repeat-query option '{other}'"));
                    }
                }
            }
            Ok(ShellCommand::FeaturesRepeatQuery {
                genome_id,
                rmsk_path: rmsk_path
                    .ok_or_else(|| "features repeat-query requires --rmsk PATH".to_string())?,
                filter,
                limit,
                path,
            })
        }
        "repeat-overlaps" | "rmsk-overlaps" => {
            if tokens.len() < 5 {
                return Err(
                    "features repeat-overlaps SEQ_ID --index PATH [--range START..END] [--limit N] [--path PATH]"
                        .to_string(),
                );
            }
            let seq_id = tokens[2].clone();
            let mut rmsk_index_path: Option<String> = None;
            let mut start_0based = None;
            let mut end_0based_exclusive = None;
            let mut limit = None;
            let mut path = None;
            let mut idx = 3usize;
            while idx < tokens.len() {
                match tokens[idx].as_str() {
                    "--index" | "--rmsk-index" | "--rmsk-index-path" => {
                        idx += 1;
                        rmsk_index_path = Some(parse_required_value(tokens, &mut idx, "--index")?);
                    }
                    "--range" => {
                        idx += 1;
                        let raw = parse_required_value(tokens, &mut idx, "--range")?;
                        let (start, end) = parse_feature_range(&raw, "features repeat-overlaps")?;
                        start_0based = Some(start);
                        end_0based_exclusive = Some(end);
                    }
                    "--limit" => {
                        idx += 1;
                        let raw = parse_required_value(tokens, &mut idx, "--limit")?;
                        limit = Some(parse_usize_option_value(&raw, "--limit")?);
                    }
                    "--path" | "--output" => {
                        idx += 1;
                        path = Some(parse_required_value(tokens, &mut idx, "--path")?);
                    }
                    other => {
                        return Err(format!("Unknown features repeat-overlaps option '{other}'"));
                    }
                }
            }
            Ok(ShellCommand::FeaturesRepeatOverlaps {
                seq_id,
                rmsk_index_path: rmsk_index_path
                    .ok_or_else(|| "features repeat-overlaps requires --index PATH".to_string())?,
                start_0based,
                end_0based_exclusive,
                limit,
                path,
            })
        }
        "materialize-repeats" | "materialize-rmsk-repeats" => {
            if tokens.len() < 5 {
                return Err(
                    "features materialize-repeats SEQ_ID --index PATH [--max-features N] [--append] [--path PATH]"
                        .to_string(),
                );
            }
            let seq_id = tokens[2].clone();
            let mut rmsk_index_path: Option<String> = None;
            let mut max_features = None;
            let mut clear_existing = true;
            let mut path = None;
            let mut idx = 3usize;
            while idx < tokens.len() {
                match tokens[idx].as_str() {
                    "--index" | "--rmsk-index" | "--rmsk-index-path" => {
                        idx += 1;
                        rmsk_index_path = Some(parse_required_value(tokens, &mut idx, "--index")?);
                    }
                    "--max-features" | "--limit" => {
                        idx += 1;
                        let raw = parse_required_value(tokens, &mut idx, "--max-features")?;
                        max_features = Some(parse_usize_option_value(&raw, "--max-features")?);
                    }
                    "--append" | "--keep-existing" => {
                        clear_existing = false;
                        idx += 1;
                    }
                    "--clear-existing" => {
                        clear_existing = true;
                        idx += 1;
                    }
                    "--path" | "--output" => {
                        idx += 1;
                        path = Some(parse_required_value(tokens, &mut idx, "--path")?);
                    }
                    other => {
                        return Err(format!(
                            "Unknown features materialize-repeats option '{other}'"
                        ));
                    }
                }
            }
            Ok(ShellCommand::FeaturesMaterializeRepeats {
                seq_id,
                rmsk_index_path: rmsk_index_path.ok_or_else(|| {
                    "features materialize-repeats requires --index PATH".to_string()
                })?,
                max_features,
                clear_existing,
                path,
            })
        }
        "encode-ccre-overlaps" | "screen-ccre-overlaps" => {
            if tokens.len() < 5 {
                return Err(
                    "features encode-ccre-overlaps SEQ_ID --index PATH [--bed PATH] [--range START..END] [--class pELS|dELS] [--limit N] [--path PATH]"
                        .to_string(),
                );
            }
            let seq_id = tokens[2].clone();
            let mut index_path: Option<String> = None;
            let mut bed_path: Option<String> = None;
            let mut start_0based = None;
            let mut end_0based_exclusive = None;
            let mut classes = Vec::new();
            let mut limit = None;
            let mut path = None;
            let mut idx = 3usize;
            while idx < tokens.len() {
                match tokens[idx].as_str() {
                    "--index" | "--ccre-index" => {
                        idx += 1;
                        index_path = Some(parse_required_value(tokens, &mut idx, "--index")?);
                    }
                    "--bed" | "--resource" => {
                        idx += 1;
                        bed_path = Some(parse_required_value(tokens, &mut idx, "--bed")?);
                    }
                    "--range" => {
                        idx += 1;
                        let raw = parse_required_value(tokens, &mut idx, "--range")?;
                        let (start, end) =
                            parse_feature_range(&raw, "features encode-ccre-overlaps")?;
                        start_0based = Some(start);
                        end_0based_exclusive = Some(end);
                    }
                    "--class" => {
                        idx += 1;
                        classes.push(parse_required_value(tokens, &mut idx, "--class")?);
                    }
                    "--classes" => {
                        idx += 1;
                        let raw = parse_required_value(tokens, &mut idx, "--classes")?;
                        classes.extend(
                            raw.split(',')
                                .map(str::trim)
                                .filter(|value| !value.is_empty())
                                .map(str::to_string),
                        );
                    }
                    "--limit" => {
                        idx += 1;
                        let raw = parse_required_value(tokens, &mut idx, "--limit")?;
                        limit = Some(parse_usize_option_value(&raw, "--limit")?);
                    }
                    "--path" | "--output" => {
                        idx += 1;
                        path = Some(parse_required_value(tokens, &mut idx, "--path")?);
                    }
                    other => {
                        return Err(format!(
                            "Unknown features encode-ccre-overlaps option '{other}'"
                        ));
                    }
                }
            }
            Ok(ShellCommand::FeaturesEncodeCcreOverlaps {
                seq_id,
                index_path: index_path.ok_or_else(|| {
                    "features encode-ccre-overlaps requires --index PATH".to_string()
                })?,
                bed_path,
                start_0based,
                end_0based_exclusive,
                classes,
                limit,
                path,
            })
        }
        "materialize-encode-ccres" | "materialize-screen-ccres" => {
            if tokens.len() < 5 {
                return Err(
                    "features materialize-encode-ccres SEQ_ID --index PATH [--bed PATH] [--class pELS|dELS] [--max-features N] [--append] [--path PATH]"
                        .to_string(),
                );
            }
            let seq_id = tokens[2].clone();
            let mut index_path: Option<String> = None;
            let mut bed_path: Option<String> = None;
            let mut classes = Vec::new();
            let mut max_features = None;
            let mut clear_existing = true;
            let mut path = None;
            let mut idx = 3usize;
            while idx < tokens.len() {
                match tokens[idx].as_str() {
                    "--index" | "--ccre-index" => {
                        idx += 1;
                        index_path = Some(parse_required_value(tokens, &mut idx, "--index")?);
                    }
                    "--bed" | "--resource" => {
                        idx += 1;
                        bed_path = Some(parse_required_value(tokens, &mut idx, "--bed")?);
                    }
                    "--class" => {
                        idx += 1;
                        classes.push(parse_required_value(tokens, &mut idx, "--class")?);
                    }
                    "--classes" => {
                        idx += 1;
                        let raw = parse_required_value(tokens, &mut idx, "--classes")?;
                        classes.extend(
                            raw.split(',')
                                .map(str::trim)
                                .filter(|value| !value.is_empty())
                                .map(str::to_string),
                        );
                    }
                    "--max-features" | "--limit" => {
                        idx += 1;
                        let raw = parse_required_value(tokens, &mut idx, "--max-features")?;
                        max_features = Some(parse_usize_option_value(&raw, "--max-features")?);
                    }
                    "--append" | "--keep-existing" => {
                        clear_existing = false;
                        idx += 1;
                    }
                    "--clear-existing" => {
                        clear_existing = true;
                        idx += 1;
                    }
                    "--path" | "--output" => {
                        idx += 1;
                        path = Some(parse_required_value(tokens, &mut idx, "--path")?);
                    }
                    other => {
                        return Err(format!(
                            "Unknown features materialize-encode-ccres option '{other}'"
                        ));
                    }
                }
            }
            Ok(ShellCommand::FeaturesMaterializeEncodeCcres {
                seq_id,
                index_path: index_path.ok_or_else(|| {
                    "features materialize-encode-ccres requires --index PATH".to_string()
                })?,
                bed_path,
                classes,
                max_features,
                clear_existing,
                path,
            })
        }
        "ensembl-regulation-overlaps" => {
            if tokens.len() < 5 {
                return Err(
                    "features ensembl-regulation-overlaps SEQ_ID --index PATH [--intervals PATH] [--range START..END] [--feature-type TYPE] [--limit N] [--path PATH]"
                        .to_string(),
                );
            }
            let seq_id = tokens[2].clone();
            let mut index_path = None;
            let mut intervals_path = None;
            let mut start_0based = None;
            let mut end_0based_exclusive = None;
            let mut feature_types = Vec::new();
            let mut limit = None;
            let mut path = None;
            let mut idx = 3usize;
            while idx < tokens.len() {
                match tokens[idx].as_str() {
                    "--index" => {
                        idx += 1;
                        index_path = Some(parse_required_value(tokens, &mut idx, "--index")?);
                    }
                    "--intervals" | "--resource" => {
                        idx += 1;
                        intervals_path =
                            Some(parse_required_value(tokens, &mut idx, "--intervals")?);
                    }
                    "--range" => {
                        idx += 1;
                        let raw = parse_required_value(tokens, &mut idx, "--range")?;
                        let (start, end) =
                            parse_feature_range(&raw, "features ensembl-regulation-overlaps")?;
                        start_0based = Some(start);
                        end_0based_exclusive = Some(end);
                    }
                    "--feature-type" | "--type" => {
                        idx += 1;
                        feature_types.push(parse_required_value(
                            tokens,
                            &mut idx,
                            "--feature-type",
                        )?);
                    }
                    "--feature-types" | "--types" => {
                        idx += 1;
                        let raw = parse_required_value(tokens, &mut idx, "--feature-types")?;
                        feature_types.extend(
                            raw.split(',')
                                .map(str::trim)
                                .filter(|value| !value.is_empty())
                                .map(str::to_string),
                        );
                    }
                    "--limit" => {
                        idx += 1;
                        let raw = parse_required_value(tokens, &mut idx, "--limit")?;
                        limit = Some(parse_usize_option_value(&raw, "--limit")?);
                    }
                    "--path" | "--output" => {
                        idx += 1;
                        path = Some(parse_required_value(tokens, &mut idx, "--path")?);
                    }
                    other => {
                        return Err(format!(
                            "Unknown features ensembl-regulation-overlaps option '{other}'"
                        ));
                    }
                }
            }
            Ok(ShellCommand::FeaturesEnsemblRegulationOverlaps {
                seq_id,
                index_path: index_path.ok_or_else(|| {
                    "features ensembl-regulation-overlaps requires --index PATH".to_string()
                })?,
                intervals_path,
                start_0based,
                end_0based_exclusive,
                feature_types,
                limit,
                path,
            })
        }
        "materialize-ensembl-regulation" => {
            if tokens.len() < 5 {
                return Err(
                    "features materialize-ensembl-regulation SEQ_ID --index PATH [--intervals PATH] [--feature-type TYPE] [--max-features N] [--append] [--path PATH]"
                        .to_string(),
                );
            }
            let seq_id = tokens[2].clone();
            let mut index_path = None;
            let mut intervals_path = None;
            let mut feature_types = Vec::new();
            let mut max_features = None;
            let mut clear_existing = true;
            let mut path = None;
            let mut idx = 3usize;
            while idx < tokens.len() {
                match tokens[idx].as_str() {
                    "--index" => {
                        idx += 1;
                        index_path = Some(parse_required_value(tokens, &mut idx, "--index")?);
                    }
                    "--intervals" | "--resource" => {
                        idx += 1;
                        intervals_path =
                            Some(parse_required_value(tokens, &mut idx, "--intervals")?);
                    }
                    "--feature-type" | "--type" => {
                        idx += 1;
                        feature_types.push(parse_required_value(
                            tokens,
                            &mut idx,
                            "--feature-type",
                        )?);
                    }
                    "--feature-types" | "--types" => {
                        idx += 1;
                        let raw = parse_required_value(tokens, &mut idx, "--feature-types")?;
                        feature_types.extend(
                            raw.split(',')
                                .map(str::trim)
                                .filter(|value| !value.is_empty())
                                .map(str::to_string),
                        );
                    }
                    "--max-features" | "--limit" => {
                        idx += 1;
                        let raw = parse_required_value(tokens, &mut idx, "--max-features")?;
                        max_features = Some(parse_usize_option_value(&raw, "--max-features")?);
                    }
                    "--append" | "--keep-existing" => {
                        clear_existing = false;
                        idx += 1;
                    }
                    "--clear-existing" => {
                        clear_existing = true;
                        idx += 1;
                    }
                    "--path" | "--output" => {
                        idx += 1;
                        path = Some(parse_required_value(tokens, &mut idx, "--path")?);
                    }
                    other => {
                        return Err(format!(
                            "Unknown features materialize-ensembl-regulation option '{other}'"
                        ));
                    }
                }
            }
            Ok(ShellCommand::FeaturesMaterializeEnsemblRegulation {
                seq_id,
                index_path: index_path.ok_or_else(|| {
                    "features materialize-ensembl-regulation requires --index PATH".to_string()
                })?,
                intervals_path,
                feature_types,
                max_features,
                clear_existing,
                path,
            })
        }
        "repeat-cohort" => {
            if tokens.len() < 5 {
                return Err(
                    "features repeat-cohort requires GENOME_ID --rmsk PATH [--rep-class CLASS] [--geometry MODE] [--upstream-bp N] [--downstream-bp N] [--limit N] [--catalog PATH] [--cache DIR] [--path PATH]"
                        .to_string(),
                );
            }
            let genome_id = tokens[2].clone();
            let mut rmsk_path: Option<String> = None;
            let mut filter = RepeatAnnotationFilter::default();
            let mut upstream_bp = 2000usize;
            let mut downstream_bp = 2000usize;
            let mut geometry_mode = RepeatEnvironmentGeometryMode::RepeatMidpoint;
            let mut limit = None;
            let mut catalog_path = None;
            let mut cache_dir = None;
            let mut path = None;
            let mut idx = 3usize;
            while idx < tokens.len() {
                if parse_repeat_filter_option(tokens, &mut idx, &mut filter)? {
                    continue;
                }
                match tokens[idx].as_str() {
                    "--rmsk" | "--rmsk-path" => {
                        idx += 1;
                        rmsk_path = Some(parse_required_value(tokens, &mut idx, "--rmsk")?);
                    }
                    "--range" => {
                        idx += 1;
                        let raw = parse_required_value(tokens, &mut idx, "--range")?;
                        let (start, end) = parse_feature_range(&raw, "features repeat-cohort")?;
                        filter.span_start_0based = Some(start);
                        filter.span_end_0based_exclusive = Some(end);
                    }
                    "--upstream-bp" | "--upstream" => {
                        idx += 1;
                        let raw = parse_required_value(tokens, &mut idx, "--upstream-bp")?;
                        upstream_bp = parse_usize_option_value(&raw, "--upstream-bp")?;
                    }
                    "--downstream-bp" | "--downstream" => {
                        idx += 1;
                        let raw = parse_required_value(tokens, &mut idx, "--downstream-bp")?;
                        downstream_bp = parse_usize_option_value(&raw, "--downstream-bp")?;
                    }
                    "--geometry" | "--geometry-mode" => {
                        idx += 1;
                        let raw = parse_required_value(tokens, &mut idx, "--geometry")?;
                        geometry_mode = parse_repeat_environment_geometry_mode(&raw)?;
                    }
                    "--limit" => {
                        idx += 1;
                        let raw = parse_required_value(tokens, &mut idx, "--limit")?;
                        limit = Some(parse_usize_option_value(&raw, "--limit")?);
                    }
                    "--catalog" | "--catalog-path" => {
                        idx += 1;
                        catalog_path = Some(parse_required_value(tokens, &mut idx, "--catalog")?);
                    }
                    "--cache" | "--cache-dir" => {
                        idx += 1;
                        cache_dir = Some(parse_required_value(tokens, &mut idx, "--cache")?);
                    }
                    "--path" | "--output" => {
                        idx += 1;
                        path = Some(parse_required_value(tokens, &mut idx, "--path")?);
                    }
                    other => {
                        return Err(format!("Unknown features repeat-cohort option '{other}'"));
                    }
                }
            }
            Ok(ShellCommand::FeaturesRepeatCohort {
                genome_id,
                rmsk_path: rmsk_path
                    .ok_or_else(|| "features repeat-cohort requires --rmsk PATH".to_string())?,
                filter,
                upstream_bp,
                downstream_bp,
                geometry_mode,
                limit,
                catalog_path,
                cache_dir,
                path,
            })
        }
        "window-cohort-tfbs" => {
            if tokens.len() < 5 {
                return Err(
                    "features window-cohort-tfbs requires COHORT_JSON --motif MOTIF [--score-kind KIND] [--allow-negative] [--catalog PATH] [--cache DIR] [--path PATH]"
                        .to_string(),
                );
            }
            let cohort_path = tokens[2].clone();
            let mut motifs = vec![];
            let mut score_kind = TfbsScoreTrackValueKind::LlrBits;
            let mut clip_negative = true;
            let mut catalog_path = None;
            let mut cache_dir = None;
            let mut path = None;
            let mut idx = 3usize;
            while idx < tokens.len() {
                match tokens[idx].as_str() {
                    "--motif" | "--tf" => {
                        idx += 1;
                        motifs.push(parse_required_value(tokens, &mut idx, "--motif")?);
                    }
                    "--motifs" => {
                        idx += 1;
                        let raw = parse_required_value(tokens, &mut idx, "--motifs")?;
                        for token in raw
                            .split(',')
                            .map(str::trim)
                            .filter(|value| !value.is_empty())
                        {
                            motifs.push(token.to_string());
                        }
                    }
                    "--score-kind" => {
                        idx += 1;
                        let raw = parse_required_value(tokens, &mut idx, "--score-kind")?;
                        score_kind = parse_tfbs_score_track_value_kind_shell(
                            &raw,
                            "features window-cohort-tfbs --score-kind",
                        )?;
                    }
                    "--allow-negative" => {
                        idx += 1;
                        clip_negative = false;
                    }
                    "--clip-negative" => {
                        idx += 1;
                        clip_negative = true;
                    }
                    "--catalog" | "--catalog-path" => {
                        idx += 1;
                        catalog_path = Some(parse_required_value(tokens, &mut idx, "--catalog")?);
                    }
                    "--cache" | "--cache-dir" => {
                        idx += 1;
                        cache_dir = Some(parse_required_value(tokens, &mut idx, "--cache")?);
                    }
                    "--path" | "--output" => {
                        idx += 1;
                        path = Some(parse_required_value(tokens, &mut idx, "--path")?);
                    }
                    other => {
                        return Err(format!(
                            "Unknown features window-cohort-tfbs option '{other}'"
                        ));
                    }
                }
            }
            if motifs.is_empty() {
                return Err("features window-cohort-tfbs requires at least one --motif".to_string());
            }
            Ok(ShellCommand::FeaturesWindowCohortTfbs {
                cohort_path,
                motifs,
                score_kind,
                clip_negative,
                catalog_path,
                cache_dir,
                path,
            })
        }
        "promoter-evidence-matrix" => {
            if tokens.len() < 3 {
                return Err(
                    "features promoter-evidence-matrix requires SEQ_ID [--gene-label LABEL] [--transcript-id ID] [--promoter-upstream-bp N] [--promoter-downstream-bp N] [--no-feature-overlaps] [--path FILE.json]"
                        .to_string(),
                );
            }
            let seq_id = tokens[2].trim().to_string();
            if seq_id.is_empty() {
                return Err(
                    "features promoter-evidence-matrix SEQ_ID must not be empty".to_string()
                );
            }
            let mut gene_label: Option<String> = None;
            let mut transcript_id: Option<String> = None;
            let mut promoter_upstream_bp = DEFAULT_PROMOTER_WINDOW_UPSTREAM_BP;
            let mut promoter_downstream_bp = DEFAULT_PROMOTER_WINDOW_DOWNSTREAM_BP;
            let mut include_feature_overlaps = true;
            let mut path: Option<String> = None;
            let mut idx = 3usize;
            while idx < tokens.len() {
                match tokens[idx].as_str() {
                    "--gene-label" | "--gene" => {
                        idx += 1;
                        gene_label = Some(parse_required_value(tokens, &mut idx, "--gene-label")?);
                    }
                    "--transcript-id" | "--transcript" => {
                        idx += 1;
                        transcript_id =
                            Some(parse_required_value(tokens, &mut idx, "--transcript-id")?);
                    }
                    "--promoter-upstream-bp" | "--upstream-bp" => {
                        idx += 1;
                        let raw = parse_required_value(tokens, &mut idx, "--promoter-upstream-bp")?;
                        promoter_upstream_bp =
                            parse_usize_option_value(&raw, "--promoter-upstream-bp")?;
                    }
                    "--promoter-downstream-bp" | "--downstream-bp" => {
                        idx += 1;
                        let raw =
                            parse_required_value(tokens, &mut idx, "--promoter-downstream-bp")?;
                        promoter_downstream_bp =
                            parse_usize_option_value(&raw, "--promoter-downstream-bp")?;
                    }
                    "--no-feature-overlaps" => {
                        idx += 1;
                        include_feature_overlaps = false;
                    }
                    "--include-feature-overlaps" => {
                        idx += 1;
                        include_feature_overlaps = true;
                    }
                    "--path" | "--output" => {
                        idx += 1;
                        path = Some(parse_required_value(tokens, &mut idx, "--path")?);
                    }
                    other => {
                        return Err(format!(
                            "Unknown option '{other}' for features promoter-evidence-matrix"
                        ));
                    }
                }
            }
            Ok(ShellCommand::FeaturesPromoterEvidenceMatrix {
                seq_id,
                gene_label,
                transcript_id,
                promoter_upstream_bp,
                promoter_downstream_bp,
                include_feature_overlaps,
                path,
            })
        }
        "promoter-isoform-comparison" | "promoter-isoforms" => {
            if tokens.len() < 3 {
                return Err(
                    "features promoter-isoform-comparison requires SEQ_ID [--gene-label LABEL] [--transcript-id ID] [--promoter-upstream-bp N] [--promoter-downstream-bp N] [--no-feature-overlaps] [--path FILE.json]"
                        .to_string(),
                );
            }
            let seq_id = tokens[2].trim().to_string();
            if seq_id.is_empty() {
                return Err(
                    "features promoter-isoform-comparison SEQ_ID must not be empty".to_string(),
                );
            }
            let mut gene_label: Option<String> = None;
            let mut transcript_id: Option<String> = None;
            let mut promoter_upstream_bp = DEFAULT_PROMOTER_WINDOW_UPSTREAM_BP;
            let mut promoter_downstream_bp = DEFAULT_PROMOTER_WINDOW_DOWNSTREAM_BP;
            let mut include_feature_overlaps = true;
            let mut path: Option<String> = None;
            let mut idx = 3usize;
            while idx < tokens.len() {
                match tokens[idx].as_str() {
                    "--gene-label" | "--gene" => {
                        idx += 1;
                        gene_label = Some(parse_required_value(tokens, &mut idx, "--gene-label")?);
                    }
                    "--transcript-id" | "--transcript" => {
                        idx += 1;
                        transcript_id =
                            Some(parse_required_value(tokens, &mut idx, "--transcript-id")?);
                    }
                    "--promoter-upstream-bp" | "--upstream-bp" => {
                        idx += 1;
                        let raw = parse_required_value(tokens, &mut idx, "--promoter-upstream-bp")?;
                        promoter_upstream_bp =
                            parse_usize_option_value(&raw, "--promoter-upstream-bp")?;
                    }
                    "--promoter-downstream-bp" | "--downstream-bp" => {
                        idx += 1;
                        let raw =
                            parse_required_value(tokens, &mut idx, "--promoter-downstream-bp")?;
                        promoter_downstream_bp =
                            parse_usize_option_value(&raw, "--promoter-downstream-bp")?;
                    }
                    "--no-feature-overlaps" => {
                        idx += 1;
                        include_feature_overlaps = false;
                    }
                    "--include-feature-overlaps" => {
                        idx += 1;
                        include_feature_overlaps = true;
                    }
                    "--path" | "--output" => {
                        idx += 1;
                        path = Some(parse_required_value(tokens, &mut idx, "--path")?);
                    }
                    other => {
                        return Err(format!(
                            "Unknown option '{other}' for features promoter-isoform-comparison"
                        ));
                    }
                }
            }
            Ok(ShellCommand::FeaturesPromoterIsoformComparison {
                seq_id,
                gene_label,
                transcript_id,
                promoter_upstream_bp,
                promoter_downstream_bp,
                include_feature_overlaps,
                path,
            })
        }
        "promoter-expression-evidence" | "promoter-expression" => {
            if tokens.len() < 3 {
                return Err(
                    "features promoter-expression-evidence requires SEQ_ID [--gene-label LABEL] [--transcript-id ID] [--promoter-upstream-bp N] [--promoter-downstream-bp N] [--expression-json JSON] [--source-label LABEL] [--path FILE.json]"
                        .to_string(),
                );
            }
            let seq_id = tokens[2].trim().to_string();
            if seq_id.is_empty() {
                return Err(
                    "features promoter-expression-evidence SEQ_ID must not be empty".to_string(),
                );
            }
            let mut gene_label: Option<String> = None;
            let mut transcript_id: Option<String> = None;
            let mut promoter_upstream_bp = DEFAULT_PROMOTER_WINDOW_UPSTREAM_BP;
            let mut promoter_downstream_bp = DEFAULT_PROMOTER_WINDOW_DOWNSTREAM_BP;
            let mut expression_rows: Vec<PromoterExpressionEvidenceInput> = vec![];
            let mut expression_source_label: Option<String> = None;
            let mut path: Option<String> = None;
            let mut idx = 3usize;
            while idx < tokens.len() {
                match tokens[idx].as_str() {
                    "--gene-label" | "--gene" => {
                        idx += 1;
                        gene_label = Some(parse_required_value(tokens, &mut idx, "--gene-label")?);
                    }
                    "--transcript-id" | "--transcript" => {
                        idx += 1;
                        transcript_id =
                            Some(parse_required_value(tokens, &mut idx, "--transcript-id")?);
                    }
                    "--promoter-upstream-bp" | "--upstream-bp" => {
                        idx += 1;
                        let raw = parse_required_value(tokens, &mut idx, "--promoter-upstream-bp")?;
                        promoter_upstream_bp =
                            parse_usize_option_value(&raw, "--promoter-upstream-bp")?;
                    }
                    "--promoter-downstream-bp" | "--downstream-bp" => {
                        idx += 1;
                        let raw =
                            parse_required_value(tokens, &mut idx, "--promoter-downstream-bp")?;
                        promoter_downstream_bp =
                            parse_usize_option_value(&raw, "--promoter-downstream-bp")?;
                    }
                    "--expression-json" | "--expression-row-json" => {
                        idx += 1;
                        let raw = parse_required_value(tokens, &mut idx, "--expression-json")?;
                        expression_rows.extend(parse_promoter_expression_input_json(&raw)?);
                    }
                    "--source-label" | "--expression-source-label" => {
                        idx += 1;
                        expression_source_label =
                            Some(parse_required_value(tokens, &mut idx, "--source-label")?);
                    }
                    "--path" | "--output" => {
                        idx += 1;
                        path = Some(parse_required_value(tokens, &mut idx, "--path")?);
                    }
                    other => {
                        return Err(format!(
                            "Unknown option '{other}' for features promoter-expression-evidence"
                        ));
                    }
                }
            }
            Ok(ShellCommand::FeaturesPromoterExpressionEvidence {
                seq_id,
                gene_label,
                transcript_id,
                promoter_upstream_bp,
                promoter_downstream_bp,
                expression_rows,
                expression_source_label,
                path,
            })
        }
        "promoter-artifact-manifest" | "promoter-artifacts" => {
            if tokens.len() < 3 {
                return Err(
                    "features promoter-artifact-manifest requires SEQ_ID --artifact-json JSON --path FILE.json [--gene-label LABEL]"
                        .to_string(),
                );
            }
            let seq_id = tokens[2].trim().to_string();
            if seq_id.is_empty() {
                return Err(
                    "features promoter-artifact-manifest SEQ_ID must not be empty".to_string(),
                );
            }
            let mut gene_label: Option<String> = None;
            let mut artifacts: Vec<PromoterArtifactManifestEntry> = vec![];
            let mut path: Option<String> = None;
            let mut idx = 3usize;
            while idx < tokens.len() {
                match tokens[idx].as_str() {
                    "--gene-label" | "--gene" => {
                        idx += 1;
                        gene_label = Some(parse_required_value(tokens, &mut idx, "--gene-label")?);
                    }
                    "--artifact-json" => {
                        idx += 1;
                        let raw = parse_required_value(tokens, &mut idx, "--artifact-json")?;
                        artifacts.extend(parse_promoter_artifact_manifest_entry_json(&raw)?);
                    }
                    "--path" | "--output" => {
                        idx += 1;
                        path = Some(parse_required_value(tokens, &mut idx, "--path")?);
                    }
                    other => {
                        return Err(format!(
                            "Unknown option '{other}' for features promoter-artifact-manifest"
                        ));
                    }
                }
            }
            if artifacts.is_empty() {
                return Err(
                    "features promoter-artifact-manifest requires at least one --artifact-json JSON"
                        .to_string(),
                );
            }
            let path = path.ok_or_else(|| {
                "features promoter-artifact-manifest requires --path FILE.json".to_string()
            })?;
            Ok(ShellCommand::FeaturesPromoterArtifactManifest {
                seq_id,
                gene_label,
                artifacts,
                path,
            })
        }
        "query" => {
            if tokens.len() < 3 {
                return Err(
                    "features query requires SEQ_ID [--kind KIND] [--kind-not KIND] [--range START..END|--start N --end N] [--overlap|--within|--contains] [--strand any|forward|reverse] [--label TEXT] [--label-regex REGEX] [--qual KEY] [--qual-contains KEY=VALUE] [--qual-regex KEY=REGEX] [--min-len N] [--max-len N] [--nearest-to POSITION] [--limit N] [--offset N] [--sort feature_id|start|end|kind|length] [--desc] [--include-source] [--include-qualifiers]"
                        .to_string(),
                );
            }
            let mut query = SequenceFeatureQuery {
                seq_id: tokens[2].clone(),
                ..SequenceFeatureQuery::default()
            };
            let mut state = FeatureQueryOptionState::default();
            let mut idx = 3usize;
            while idx < tokens.len() {
                if !try_parse_feature_query_option(
                    tokens,
                    &mut idx,
                    "features query",
                    &mut query,
                    &mut state,
                )? {
                    return Err(format!(
                        "Unknown option '{}' for features query",
                        tokens[idx]
                    ));
                }
            }
            finalize_feature_query_options(state, "features query", &mut query)?;
            Ok(ShellCommand::FeaturesQuery { query })
        }
        "export-bed" => {
            if tokens.len() < 4 {
                return Err(
                    "features export-bed requires SEQ_ID OUTPUT.bed [--coordinate-mode auto|local|genomic] [--include-restriction-sites] [--restriction-enzyme NAME] [--kind KIND] [--kind-not KIND] [--range START..END|--start N --end N] [--overlap|--within|--contains] [--strand any|forward|reverse] [--label TEXT] [--label-regex REGEX] [--qual KEY] [--qual-contains KEY=VALUE] [--qual-regex KEY=REGEX] [--min-len N] [--max-len N] [--nearest-to POSITION] [--limit N] [--offset N] [--sort feature_id|start|end|kind|length] [--desc] [--include-source] [--include-qualifiers]"
                        .to_string(),
                );
            }
            let mut query = SequenceFeatureQuery {
                seq_id: tokens[2].clone(),
                ..SequenceFeatureQuery::default()
            };
            let output = tokens[3].clone();
            let mut coordinate_mode = FeatureBedCoordinateMode::Auto;
            let mut include_restriction_sites = false;
            let mut restriction_enzymes: Vec<String> = vec![];
            let mut state = FeatureQueryOptionState::default();
            let mut idx = 4usize;
            while idx < tokens.len() {
                match tokens[idx].as_str() {
                    "--coordinate-mode" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--coordinate-mode",
                            "features export-bed",
                        )?;
                        coordinate_mode = parse_feature_bed_coordinate_mode(&raw)?;
                    }
                    "--include-restriction-sites" => {
                        include_restriction_sites = true;
                        idx += 1;
                    }
                    "--restriction-enzyme" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--restriction-enzyme",
                            "features export-bed",
                        )?;
                        let trimmed = raw.trim();
                        if !trimmed.is_empty() {
                            restriction_enzymes.push(trimmed.to_string());
                        }
                    }
                    other => {
                        if !try_parse_feature_query_option(
                            tokens,
                            &mut idx,
                            "features export-bed",
                            &mut query,
                            &mut state,
                        )? {
                            return Err(format!(
                                "Unknown option '{other}' for features export-bed"
                            ));
                        }
                    }
                }
            }
            finalize_feature_query_options(state, "features export-bed", &mut query)?;
            Ok(ShellCommand::FeaturesExportBed {
                query,
                output,
                coordinate_mode,
                include_restriction_sites,
                restriction_enzymes,
            })
        }
        "tfbs-summary" => {
            if tokens.len() < 3 {
                return Err(
                    "features tfbs-summary requires SEQ_ID --focus START..END [--context START..END] [--min-focus-count N] [--min-context-count N] [--limit N]"
                        .to_string(),
                );
            }
            let mut request = TfbsRegionSummaryRequest {
                seq_id: tokens[2].clone(),
                ..TfbsRegionSummaryRequest::default()
            };
            let mut focus_range: Option<(usize, usize)> = None;
            let mut context_range: Option<(usize, usize)> = None;
            let mut idx = 3usize;
            while idx < tokens.len() {
                match tokens[idx].as_str() {
                    "--focus" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--focus",
                            "features tfbs-summary",
                        )?;
                        if focus_range.is_some() {
                            return Err("--focus was specified multiple times".to_string());
                        }
                        focus_range = Some(parse_feature_range(&raw, "features tfbs-summary")?);
                    }
                    "--context" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--context",
                            "features tfbs-summary",
                        )?;
                        if context_range.is_some() {
                            return Err("--context was specified multiple times".to_string());
                        }
                        context_range = Some(parse_feature_range(&raw, "features tfbs-summary")?);
                    }
                    "--min-focus-count" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--min-focus-count",
                            "features tfbs-summary",
                        )?;
                        request.min_focus_occurrences = raw
                            .parse::<usize>()
                            .map_err(|e| format!("Invalid --min-focus-count value '{raw}': {e}"))?;
                    }
                    "--min-context-count" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--min-context-count",
                            "features tfbs-summary",
                        )?;
                        request.min_context_occurrences = raw.parse::<usize>().map_err(|e| {
                            format!("Invalid --min-context-count value '{raw}': {e}")
                        })?;
                    }
                    "--limit" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--limit",
                            "features tfbs-summary",
                        )?;
                        let parsed = raw
                            .parse::<usize>()
                            .map_err(|e| format!("Invalid --limit value '{raw}': {e}"))?;
                        if parsed == 0 {
                            return Err("--limit must be >= 1".to_string());
                        }
                        request.limit = Some(parsed);
                    }
                    other => {
                        return Err(format!(
                            "Unknown option '{other}' for features tfbs-summary"
                        ));
                    }
                }
            }
            let (focus_start, focus_end) = focus_range
                .ok_or_else(|| "features tfbs-summary requires --focus START..END".to_string())?;
            request.focus_start_0based = focus_start;
            request.focus_end_0based_exclusive = focus_end;
            if let Some((context_start, context_end)) = context_range {
                request.context_start_0based = Some(context_start);
                request.context_end_0based_exclusive = Some(context_end);
            }
            Ok(ShellCommand::FeaturesTfbsSummary { request })
        }
        "tfbs-score-tracks-svg" => {
            if tokens.len() < 4 {
                return Err(
                    "features tfbs-score-tracks-svg requires either SEQ_ID OUTPUT.svg or --sequence-text DNA --output OUTPUT.svg [--topology linear|circular] [--id-hint TEXT] --motif TOKEN [--motif TOKEN ...] [--range START..END|--start N --end N] [--score-kind llr_bits|llr_quantile|llr_background_quantile|llr_background_tail_log10|true_log_odds_bits|true_log_odds_quantile|true_log_odds_background_quantile|true_log_odds_background_tail_log10] [--allow-negative]"
                        .to_string(),
                );
            }
            let mut seq_id: Option<String> = None;
            let mut sequence_text: Option<String> = None;
            let mut topology = InlineSequenceTopology::Linear;
            let mut id_hint: Option<String> = None;
            let mut output: Option<String> = None;
            let mut motifs: Vec<String> = vec![];
            let mut score_kind = TfbsScoreTrackValueKind::LlrBits;
            let mut clip_negative = true;
            let mut state = FeatureQueryOptionState::default();
            let mut idx = 2usize;
            if tokens[2].starts_with("--") {
                // options-only inline form
            } else {
                let raw = tokens[2].trim().to_string();
                if raw.is_empty() {
                    return Err(
                        "features tfbs-score-tracks-svg requires non-empty SEQ_ID".to_string()
                    );
                }
                seq_id = Some(raw);
                output = Some(tokens[3].clone());
                idx = 4usize;
            }
            while idx < tokens.len() {
                match tokens[idx].as_str() {
                    "--sequence-text" => {
                        sequence_text = Some(parse_option_path(
                            tokens,
                            &mut idx,
                            "--sequence-text",
                            "features tfbs-score-tracks-svg",
                        )?);
                    }
                    "--topology" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--topology",
                            "features tfbs-score-tracks-svg",
                        )?;
                        topology = parse_inline_sequence_topology(&raw)?;
                    }
                    "--id-hint" => {
                        id_hint = Some(parse_option_path(
                            tokens,
                            &mut idx,
                            "--id-hint",
                            "features tfbs-score-tracks-svg",
                        )?);
                    }
                    "--output" => {
                        let value = parse_option_path(
                            tokens,
                            &mut idx,
                            "--output",
                            "features tfbs-score-tracks-svg",
                        )?;
                        if output.replace(value).is_some() {
                            return Err("--output was specified multiple times".to_string());
                        }
                    }
                    "--motif" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--motif",
                            "features tfbs-score-tracks-svg",
                        )?;
                        let normalized = raw.trim();
                        if normalized.is_empty() {
                            return Err("--motif must not be empty".to_string());
                        }
                        motifs.push(normalized.to_string());
                    }
                    "--motifs" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--motifs",
                            "features tfbs-score-tracks-svg",
                        )?;
                        for token in raw
                            .split(',')
                            .map(str::trim)
                            .filter(|value| !value.is_empty())
                        {
                            motifs.push(token.to_string());
                        }
                    }
                    "--range" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--range",
                            "features tfbs-score-tracks-svg",
                        )?;
                        if state.range_arg.is_some() {
                            return Err("--range was specified multiple times".to_string());
                        }
                        state.range_arg =
                            Some(parse_feature_range(&raw, "features tfbs-score-tracks-svg")?);
                    }
                    "--start" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--start",
                            "features tfbs-score-tracks-svg",
                        )?;
                        state.start_arg = Some(
                            raw.parse::<usize>()
                                .map_err(|e| format!("Invalid --start value '{raw}': {e}"))?,
                        );
                    }
                    "--end" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--end",
                            "features tfbs-score-tracks-svg",
                        )?;
                        state.end_arg = Some(
                            raw.parse::<usize>()
                                .map_err(|e| format!("Invalid --end value '{raw}': {e}"))?,
                        );
                    }
                    "--score-kind" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--score-kind",
                            "features tfbs-score-tracks-svg",
                        )?;
                        score_kind = match raw.trim() {
                            "llr_bits" => TfbsScoreTrackValueKind::LlrBits,
                            "llr_quantile" => TfbsScoreTrackValueKind::LlrQuantile,
                            "llr_background_quantile" => {
                                TfbsScoreTrackValueKind::LlrBackgroundQuantile
                            }
                            "llr_background_tail_log10" => {
                                TfbsScoreTrackValueKind::LlrBackgroundTailLog10
                            }
                            "true_log_odds_bits" => TfbsScoreTrackValueKind::TrueLogOddsBits,
                            "true_log_odds_quantile" => {
                                TfbsScoreTrackValueKind::TrueLogOddsQuantile
                            }
                            "true_log_odds_background_quantile" => {
                                TfbsScoreTrackValueKind::TrueLogOddsBackgroundQuantile
                            }
                            "true_log_odds_background_tail_log10" => {
                                TfbsScoreTrackValueKind::TrueLogOddsBackgroundTailLog10
                            }
                            other => {
                                return Err(format!(
                                    "Unsupported --score-kind value '{other}' (expected llr_bits, llr_quantile, llr_background_quantile, llr_background_tail_log10, true_log_odds_bits, true_log_odds_quantile, true_log_odds_background_quantile, or true_log_odds_background_tail_log10)"
                                ));
                            }
                        };
                    }
                    "--allow-negative" => {
                        clip_negative = false;
                        idx += 1;
                    }
                    other => {
                        return Err(format!(
                            "Unknown option '{other}' for features tfbs-score-tracks-svg"
                        ));
                    }
                }
            }
            if motifs.is_empty() {
                return Err(
                    "features tfbs-score-tracks-svg requires at least one --motif TOKEN"
                        .to_string(),
                );
            }
            let output = output.ok_or_else(|| {
                "features tfbs-score-tracks-svg requires OUTPUT.svg or --output OUTPUT.svg"
                    .to_string()
            })?;
            let target = build_sequence_scan_target_from_feature_state(
                seq_id,
                sequence_text,
                topology,
                id_hint,
                state,
                "features tfbs-score-tracks-svg",
            )?;
            Ok(ShellCommand::FeaturesTfbsScoreTracksSvg {
                target,
                motifs,
                score_kind,
                clip_negative,
                output,
            })
        }
        "tfbs-track-similarity" => {
            if tokens.len() < 3 {
                return Err(
                    "features tfbs-track-similarity requires either SEQ_ID or --sequence-text DNA [--topology linear|circular] [--id-hint TEXT] --anchor-motif TOKEN [--candidate-motif TOKEN ...|--candidate-motifs CSV|--candidate-motif ALL] [--range START..END|--start N --end N] [--ranking-metric raw_pearson|smoothed_pearson|raw_spearman|smoothed_spearman] [--score-kind llr_bits|llr_quantile|llr_background_quantile|llr_background_tail_log10|true_log_odds_bits|true_log_odds_quantile|true_log_odds_background_quantile|true_log_odds_background_tail_log10] [--allow-negative] [--species TEXT] [--include-remote-metadata] [--limit N] [--path FILE.json]"
                        .to_string(),
                );
            }
            let mut seq_id: Option<String> = None;
            let mut sequence_text: Option<String> = None;
            let mut topology = InlineSequenceTopology::Linear;
            let mut id_hint: Option<String> = None;
            let mut anchor_motif: Option<String> = None;
            let mut candidate_motifs: Vec<String> = vec![];
            let mut ranking_metric = TfbsTrackSimilarityRankingMetric::SmoothedSpearman;
            let mut score_kind = TfbsScoreTrackValueKind::LlrBits;
            let mut clip_negative = true;
            let mut species_filters: Vec<String> = vec![];
            let mut include_remote_metadata = false;
            let mut limit: Option<usize> = None;
            let mut path: Option<String> = None;
            let mut state = FeatureQueryOptionState::default();
            let mut idx = 2usize;
            if tokens[2].starts_with("--") {
                // options-only inline form
            } else {
                let raw = tokens[2].trim().to_string();
                if !raw.is_empty() {
                    seq_id = Some(raw);
                }
                idx = 3usize;
            }
            while idx < tokens.len() {
                match tokens[idx].as_str() {
                    "--sequence-text" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--sequence-text",
                            "features tfbs-track-similarity",
                        )?;
                        if raw.trim().is_empty() {
                            return Err("--sequence-text must not be empty".to_string());
                        }
                        sequence_text = Some(raw);
                    }
                    "--topology" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--topology",
                            "features tfbs-track-similarity",
                        )?;
                        topology = match raw.trim() {
                            "linear" => InlineSequenceTopology::Linear,
                            "circular" => InlineSequenceTopology::Circular,
                            other => {
                                return Err(format!(
                                    "Unsupported --topology value '{other}' (expected linear or circular)"
                                ));
                            }
                        };
                    }
                    "--id-hint" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--id-hint",
                            "features tfbs-track-similarity",
                        )?;
                        let trimmed = raw.trim();
                        if trimmed.is_empty() {
                            id_hint = None;
                        } else {
                            id_hint = Some(trimmed.to_string());
                        }
                    }
                    "--anchor-motif" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--anchor-motif",
                            "features tfbs-track-similarity",
                        )?;
                        let trimmed = raw.trim();
                        if trimmed.is_empty() {
                            return Err("--anchor-motif must not be empty".to_string());
                        }
                        anchor_motif = Some(trimmed.to_string());
                    }
                    "--candidate-motif" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--candidate-motif",
                            "features tfbs-track-similarity",
                        )?;
                        let trimmed = raw.trim();
                        if trimmed.is_empty() {
                            return Err("--candidate-motif must not be empty".to_string());
                        }
                        candidate_motifs.push(trimmed.to_string());
                    }
                    "--candidate-motifs" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--candidate-motifs",
                            "features tfbs-track-similarity",
                        )?;
                        for token in raw
                            .split(',')
                            .map(str::trim)
                            .filter(|value| !value.is_empty())
                        {
                            candidate_motifs.push(token.to_string());
                        }
                    }
                    "--range" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--range",
                            "features tfbs-track-similarity",
                        )?;
                        if state.range_arg.is_some() {
                            return Err("--range was specified multiple times".to_string());
                        }
                        state.range_arg =
                            Some(parse_feature_range(&raw, "features tfbs-track-similarity")?);
                    }
                    "--start" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--start",
                            "features tfbs-track-similarity",
                        )?;
                        state.start_arg = Some(
                            raw.parse::<usize>()
                                .map_err(|e| format!("Invalid --start value '{raw}': {e}"))?,
                        );
                    }
                    "--end" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--end",
                            "features tfbs-track-similarity",
                        )?;
                        state.end_arg = Some(
                            raw.parse::<usize>()
                                .map_err(|e| format!("Invalid --end value '{raw}': {e}"))?,
                        );
                    }
                    "--ranking-metric" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--ranking-metric",
                            "features tfbs-track-similarity",
                        )?;
                        ranking_metric = match raw.trim() {
                            "raw_pearson" => TfbsTrackSimilarityRankingMetric::RawPearson,
                            "smoothed_pearson" => TfbsTrackSimilarityRankingMetric::SmoothedPearson,
                            "raw_spearman" => TfbsTrackSimilarityRankingMetric::RawSpearman,
                            "smoothed_spearman" => {
                                TfbsTrackSimilarityRankingMetric::SmoothedSpearman
                            }
                            other => {
                                return Err(format!(
                                    "Unsupported --ranking-metric value '{other}' (expected raw_pearson, smoothed_pearson, raw_spearman, or smoothed_spearman)"
                                ));
                            }
                        };
                    }
                    "--score-kind" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--score-kind",
                            "features tfbs-track-similarity",
                        )?;
                        score_kind = match raw.trim() {
                            "llr_bits" => TfbsScoreTrackValueKind::LlrBits,
                            "llr_quantile" => TfbsScoreTrackValueKind::LlrQuantile,
                            "llr_background_quantile" => {
                                TfbsScoreTrackValueKind::LlrBackgroundQuantile
                            }
                            "llr_background_tail_log10" => {
                                TfbsScoreTrackValueKind::LlrBackgroundTailLog10
                            }
                            "true_log_odds_bits" => TfbsScoreTrackValueKind::TrueLogOddsBits,
                            "true_log_odds_quantile" => {
                                TfbsScoreTrackValueKind::TrueLogOddsQuantile
                            }
                            "true_log_odds_background_quantile" => {
                                TfbsScoreTrackValueKind::TrueLogOddsBackgroundQuantile
                            }
                            "true_log_odds_background_tail_log10" => {
                                TfbsScoreTrackValueKind::TrueLogOddsBackgroundTailLog10
                            }
                            other => {
                                return Err(format!(
                                    "Unsupported --score-kind value '{other}' (expected llr_bits, llr_quantile, llr_background_quantile, llr_background_tail_log10, true_log_odds_bits, true_log_odds_quantile, true_log_odds_background_quantile, or true_log_odds_background_tail_log10)"
                                ));
                            }
                        };
                    }
                    "--allow-negative" => {
                        clip_negative = false;
                        idx += 1;
                    }
                    "--species" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--species",
                            "features tfbs-track-similarity",
                        )?;
                        let trimmed = raw.trim();
                        if trimmed.is_empty() {
                            return Err("--species must not be empty".to_string());
                        }
                        species_filters.push(trimmed.to_string());
                    }
                    "--species-filter" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--species-filter",
                            "features tfbs-track-similarity",
                        )?;
                        let trimmed = raw.trim();
                        if trimmed.is_empty() {
                            return Err("--species must not be empty".to_string());
                        }
                        species_filters.push(trimmed.to_string());
                    }
                    "--include-remote-metadata" => {
                        include_remote_metadata = true;
                        idx += 1;
                    }
                    "--limit" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--limit",
                            "features tfbs-track-similarity",
                        )?;
                        let parsed = raw
                            .parse::<usize>()
                            .map_err(|e| format!("Invalid --limit value '{raw}': {e}"))?;
                        if parsed == 0 {
                            return Err("--limit must be >= 1".to_string());
                        }
                        limit = Some(parsed);
                    }
                    "--path" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--path",
                            "features tfbs-track-similarity",
                        )?;
                        let trimmed = raw.trim();
                        if trimmed.is_empty() {
                            path = None;
                        } else {
                            path = Some(trimmed.to_string());
                        }
                    }
                    other => {
                        return Err(format!(
                            "Unknown option '{other}' for features tfbs-track-similarity"
                        ));
                    }
                }
            }
            let anchor_motif = anchor_motif.ok_or_else(|| {
                "features tfbs-track-similarity requires --anchor-motif TOKEN".to_string()
            })?;
            let target = build_sequence_scan_target_from_feature_state(
                seq_id,
                sequence_text,
                topology,
                id_hint,
                state,
                "features tfbs-track-similarity",
            )?;
            Ok(ShellCommand::FeaturesTfbsTrackSimilarity {
                target,
                anchor_motif,
                candidate_motifs,
                ranking_metric,
                score_kind,
                clip_negative,
                species_filters,
                include_remote_metadata,
                limit,
                path,
            })
        }
        "tfbs-score-track-correlation-svg" => {
            const CONTEXT: &str = "features tfbs-score-track-correlation-svg";
            if tokens.len() < 4 {
                return Err(
                    "features tfbs-score-track-correlation-svg requires SEQ_ID OUTPUT.svg or --sequence-text DNA --output OUTPUT.svg, plus --motif TOKEN"
                        .to_string(),
                );
            }
            let inline = tokens[2] == "--sequence-text";
            let seq_id = tokens[2].trim();
            if !inline && seq_id.is_empty() {
                return Err(
                    "features tfbs-score-track-correlation-svg requires non-empty SEQ_ID"
                        .to_string(),
                );
            }
            let mut output = (!inline).then(|| tokens[3].clone());
            let mut topology = InlineSequenceTopology::Linear;
            let mut id_hint = None;
            let mut motifs: Vec<String> = vec![];
            let mut start_0based: Option<usize> = None;
            let mut end_0based_exclusive: Option<usize> = None;
            let mut score_kind = TfbsScoreTrackValueKind::LlrBits;
            let mut correlation_metric = TfbsScoreTrackCorrelationMetric::Pearson;
            let mut correlation_signal_source = TfbsScoreTrackCorrelationSignalSource::MaxStrands;
            let mut clip_negative = true;
            let mut idx = 4usize;
            while idx < tokens.len() {
                match tokens[idx].as_str() {
                    "--output" if inline => {
                        let value = parse_option_path(tokens, &mut idx, "--output", CONTEXT)?;
                        if output.replace(value).is_some() {
                            return Err("--output was specified multiple times".to_string());
                        }
                    }
                    "--topology" if inline => {
                        let raw = parse_option_path(tokens, &mut idx, "--topology", CONTEXT)?;
                        topology = parse_inline_sequence_topology(&raw)?;
                    }
                    "--id-hint" if inline => {
                        id_hint = Some(parse_option_path(tokens, &mut idx, "--id-hint", CONTEXT)?);
                    }
                    "--sequence-text" => {
                        return Err(format!("{CONTEXT} accepts only one sequence operand"));
                    }
                    "--motif" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--motif",
                            "features tfbs-score-track-correlation-svg",
                        )?;
                        let normalized = raw.trim();
                        if normalized.is_empty() {
                            return Err("--motif must not be empty".to_string());
                        }
                        motifs.push(normalized.to_string());
                    }
                    "--motifs" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--motifs",
                            "features tfbs-score-track-correlation-svg",
                        )?;
                        for token in raw
                            .split(',')
                            .map(str::trim)
                            .filter(|value| !value.is_empty())
                        {
                            motifs.push(token.to_string());
                        }
                    }
                    "--range" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--range",
                            "features tfbs-score-track-correlation-svg",
                        )?;
                        let (start, end) =
                            parse_feature_range(&raw, "features tfbs-score-track-correlation-svg")?;
                        start_0based = Some(start);
                        end_0based_exclusive = Some(end);
                    }
                    "--start" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--start",
                            "features tfbs-score-track-correlation-svg",
                        )?;
                        start_0based = Some(
                            raw.parse::<usize>()
                                .map_err(|e| format!("Invalid --start value '{raw}': {e}"))?,
                        );
                    }
                    "--end" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--end",
                            "features tfbs-score-track-correlation-svg",
                        )?;
                        end_0based_exclusive = Some(
                            raw.parse::<usize>()
                                .map_err(|e| format!("Invalid --end value '{raw}': {e}"))?,
                        );
                    }
                    "--score-kind" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--score-kind",
                            "features tfbs-score-track-correlation-svg",
                        )?;
                        score_kind = match raw.trim() {
                            "llr_bits" => TfbsScoreTrackValueKind::LlrBits,
                            "llr_quantile" => TfbsScoreTrackValueKind::LlrQuantile,
                            "llr_background_quantile" => {
                                TfbsScoreTrackValueKind::LlrBackgroundQuantile
                            }
                            "llr_background_tail_log10" => {
                                TfbsScoreTrackValueKind::LlrBackgroundTailLog10
                            }
                            "true_log_odds_bits" => TfbsScoreTrackValueKind::TrueLogOddsBits,
                            "true_log_odds_quantile" => {
                                TfbsScoreTrackValueKind::TrueLogOddsQuantile
                            }
                            "true_log_odds_background_quantile" => {
                                TfbsScoreTrackValueKind::TrueLogOddsBackgroundQuantile
                            }
                            "true_log_odds_background_tail_log10" => {
                                TfbsScoreTrackValueKind::TrueLogOddsBackgroundTailLog10
                            }
                            other => {
                                return Err(format!(
                                    "Unsupported --score-kind value '{other}' (expected llr_bits, llr_quantile, llr_background_quantile, llr_background_tail_log10, true_log_odds_bits, true_log_odds_quantile, true_log_odds_background_quantile, or true_log_odds_background_tail_log10)"
                                ));
                            }
                        };
                    }
                    "--correlation-metric" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--correlation-metric",
                            "features tfbs-score-track-correlation-svg",
                        )?;
                        correlation_metric = match raw.trim() {
                            "pearson" => TfbsScoreTrackCorrelationMetric::Pearson,
                            "spearman" => TfbsScoreTrackCorrelationMetric::Spearman,
                            other => {
                                return Err(format!(
                                    "Unsupported --correlation-metric value '{other}' (expected pearson or spearman)"
                                ));
                            }
                        };
                    }
                    "--signal-source" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--signal-source",
                            "features tfbs-score-track-correlation-svg",
                        )?;
                        correlation_signal_source = match raw.trim() {
                            "max_strands" => TfbsScoreTrackCorrelationSignalSource::MaxStrands,
                            "forward_only" => TfbsScoreTrackCorrelationSignalSource::ForwardOnly,
                            "reverse_only" => TfbsScoreTrackCorrelationSignalSource::ReverseOnly,
                            other => {
                                return Err(format!(
                                    "Unsupported --signal-source value '{other}' (expected max_strands, forward_only, or reverse_only)"
                                ));
                            }
                        };
                    }
                    "--allow-negative" => {
                        clip_negative = false;
                        idx += 1;
                    }
                    other => {
                        return Err(format!(
                            "Unknown option '{other}' for features tfbs-score-track-correlation-svg"
                        ));
                    }
                }
            }
            if motifs.is_empty() {
                return Err(
                    "features tfbs-score-track-correlation-svg requires at least one --motif TOKEN"
                        .to_string(),
                );
            }
            let output = output.ok_or_else(|| format!("{CONTEXT} requires --output OUTPUT.svg"))?;
            if inline {
                if tokens[3].trim().is_empty() || tokens[3].starts_with("--") {
                    return Err("--sequence-text requires non-empty DNA".to_string());
                }
                if start_0based.is_some() && end_0based_exclusive.is_none() {
                    return Err(format!("{CONTEXT} --start requires --end"));
                }
                let op = Operation::RenderInlineTfbsScoreTrackCorrelationSvg {
                    target: SequenceScanTarget::InlineSequence {
                        sequence_text: tokens[3].clone(),
                        topology,
                        id_hint,
                        span_start_0based: end_0based_exclusive.map(|_| start_0based.unwrap_or(0)),
                        span_end_0based_exclusive: end_0based_exclusive,
                    },
                    motifs,
                    score_kind,
                    correlation_metric,
                    correlation_signal_source,
                    clip_negative,
                    path: output,
                };
                return Ok(ShellCommand::Op {
                    payload: serde_json::to_string(&op).map_err(|error| error.to_string())?,
                });
            }
            let start_0based = start_0based.unwrap_or(0);
            let end_0based_exclusive = end_0based_exclusive.ok_or_else(|| {
                "features tfbs-score-track-correlation-svg requires --range START..END or --end N"
                    .to_string()
            })?;
            if start_0based >= end_0based_exclusive {
                return Err(format!(
                    "features tfbs-score-track-correlation-svg requires start < end (got {}..{})",
                    start_0based, end_0based_exclusive
                ));
            }
            Ok(ShellCommand::FeaturesTfbsScoreTrackCorrelationSvg {
                seq_id: seq_id.to_string(),
                motifs,
                start_0based,
                end_0based_exclusive,
                score_kind,
                correlation_metric,
                correlation_signal_source,
                clip_negative,
                output,
            })
        }
        "tfbs-scan" => {
            if tokens.len() < 3 {
                return Err(
                    "features tfbs-scan requires either SEQ_ID or --sequence-text DNA [--topology linear|circular] [--id-hint TEXT] --motif TOKEN [--motif TOKEN ...] [--motifs CSV] [--range START..END|--start N --end N] [--min-llr-bits VALUE] [--min-llr-quantile VALUE] [--per-tf-min-llr-bits TF=VALUE] [--per-tf-min-llr-quantile TF=VALUE] [--max-hits N] [--path FILE.json]"
                        .to_string(),
                );
            }
            let mut seq_id: Option<String> = None;
            let mut sequence_text: Option<String> = None;
            let mut topology = InlineSequenceTopology::Linear;
            let mut id_hint: Option<String> = None;
            let mut motifs: Vec<String> = vec![];
            let mut min_llr_bits: Option<f64> = None;
            let mut min_llr_quantile: Option<f64> = None;
            let mut per_tf_thresholds: std::collections::BTreeMap<String, TfThresholdOverride> =
                std::collections::BTreeMap::new();
            let mut max_hits: Option<usize> = None;
            let mut path: Option<String> = None;
            let mut state = FeatureQueryOptionState::default();
            let mut idx = 2usize;
            if tokens[2].starts_with("--") {
                // options-only inline form
            } else {
                let raw = tokens[2].trim().to_string();
                if !raw.is_empty() {
                    seq_id = Some(raw);
                }
                idx = 3usize;
            }
            while idx < tokens.len() {
                match tokens[idx].as_str() {
                    "--sequence-text" => {
                        sequence_text = Some(parse_option_path(
                            tokens,
                            &mut idx,
                            "--sequence-text",
                            "features tfbs-scan",
                        )?);
                    }
                    "--topology" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--topology",
                            "features tfbs-scan",
                        )?;
                        topology = parse_inline_sequence_topology(&raw)?;
                    }
                    "--id-hint" => {
                        id_hint = Some(parse_option_path(
                            tokens,
                            &mut idx,
                            "--id-hint",
                            "features tfbs-scan",
                        )?);
                    }
                    "--motif" => {
                        let raw =
                            parse_option_path(tokens, &mut idx, "--motif", "features tfbs-scan")?;
                        let normalized = raw.trim();
                        if normalized.is_empty() {
                            return Err("--motif must not be empty".to_string());
                        }
                        motifs.push(normalized.to_string());
                    }
                    "--motifs" => {
                        let raw =
                            parse_option_path(tokens, &mut idx, "--motifs", "features tfbs-scan")?;
                        for token in raw
                            .split(',')
                            .map(str::trim)
                            .filter(|value| !value.is_empty())
                        {
                            motifs.push(token.to_string());
                        }
                    }
                    "--min-llr-bits" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--min-llr-bits",
                            "features tfbs-scan",
                        )?;
                        min_llr_bits = Some(raw.parse::<f64>().map_err(|e| {
                            format!(
                                "Invalid --min-llr-bits value '{raw}' for features tfbs-scan: {e}"
                            )
                        })?);
                    }
                    "--min-llr-quantile" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--min-llr-quantile",
                            "features tfbs-scan",
                        )?;
                        min_llr_quantile = Some(raw.parse::<f64>().map_err(|e| {
                            format!(
                                "Invalid --min-llr-quantile value '{raw}' for features tfbs-scan: {e}"
                            )
                        })?);
                    }
                    "--per-tf-min-llr-bits" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--per-tf-min-llr-bits",
                            "features tfbs-scan",
                        )?;
                        let (tf, value) = parse_tf_threshold_override_value(
                            &raw,
                            "--per-tf-min-llr-bits",
                            "features tfbs-scan",
                        )?;
                        per_tf_thresholds
                            .entry(tf.clone())
                            .or_insert_with(|| TfThresholdOverride {
                                tf: tf.clone(),
                                min_llr_bits: None,
                                min_llr_quantile: None,
                            })
                            .min_llr_bits = Some(value);
                    }
                    "--per-tf-min-llr-quantile" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--per-tf-min-llr-quantile",
                            "features tfbs-scan",
                        )?;
                        let (tf, value) = parse_tf_threshold_override_value(
                            &raw,
                            "--per-tf-min-llr-quantile",
                            "features tfbs-scan",
                        )?;
                        per_tf_thresholds
                            .entry(tf.clone())
                            .or_insert_with(|| TfThresholdOverride {
                                tf: tf.clone(),
                                min_llr_bits: None,
                                min_llr_quantile: None,
                            })
                            .min_llr_quantile = Some(value);
                    }
                    "--max-hits" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--max-hits",
                            "features tfbs-scan",
                        )?;
                        let parsed = raw.parse::<usize>().map_err(|e| {
                            format!("Invalid --max-hits value '{raw}' for features tfbs-scan: {e}")
                        })?;
                        if parsed == 0 {
                            return Err("--max-hits must be >= 1".to_string());
                        }
                        max_hits = Some(parsed);
                    }
                    "--path" => {
                        path = Some(parse_option_path(
                            tokens,
                            &mut idx,
                            "--path",
                            "features tfbs-scan",
                        )?);
                    }
                    "--range" => {
                        let raw =
                            parse_option_path(tokens, &mut idx, "--range", "features tfbs-scan")?;
                        if state.range_arg.is_some() {
                            return Err("--range was specified multiple times".to_string());
                        }
                        state.range_arg = Some(parse_feature_range(&raw, "features tfbs-scan")?);
                    }
                    "--start" => {
                        let raw =
                            parse_option_path(tokens, &mut idx, "--start", "features tfbs-scan")?;
                        let parsed = raw.parse::<usize>().map_err(|e| {
                            format!("Invalid --start value '{raw}' for features tfbs-scan: {e}")
                        })?;
                        state.start_arg = Some(parsed);
                    }
                    "--end" => {
                        let raw =
                            parse_option_path(tokens, &mut idx, "--end", "features tfbs-scan")?;
                        let parsed = raw.parse::<usize>().map_err(|e| {
                            format!("Invalid --end value '{raw}' for features tfbs-scan: {e}")
                        })?;
                        state.end_arg = Some(parsed);
                    }
                    other => {
                        return Err(format!("Unknown option '{other}' for features tfbs-scan"));
                    }
                }
            }
            if motifs.is_empty() {
                return Err("features tfbs-scan requires at least one --motif TOKEN".to_string());
            }
            let target = build_sequence_scan_target_from_feature_state(
                seq_id,
                sequence_text,
                topology,
                id_hint,
                state,
                "features tfbs-scan",
            )?;
            Ok(ShellCommand::FeaturesTfbsScan {
                target,
                motifs,
                min_llr_bits,
                min_llr_quantile,
                per_tf_thresholds: per_tf_thresholds.into_values().collect(),
                max_hits,
                path,
            })
        }
        "genomic-motif-evidence" => {
            if tokens.len() < 3 {
                return Err(
                    "features genomic-motif-evidence requires SEQ_ID, --region-set ID, --region [ID=]CHR:START..END, --gene EXACT_ID_OR_NAME, or --tss-id ID plus --motif TOKEN; alternatively --inspect [--search TEXT] [--catalog-offset N] [--catalog-limit N]. Options: [--motifs CSV] [--range START..END] [--package DIR] [--database FILE] [--duckdb FILE] [--genome-id ID] [--min-score VALUE] [--min-pwm-relative-score VALUE] [--max-rows N] [--max-payload-files N] [--timeout-seconds N] [--path FILE.json]"
                        .to_string(),
                );
            }
            let mut seq_id: Option<String> = None;
            let mut region_set_id: Option<String> = None;
            let mut inspect = false;
            let mut search = String::new();
            let mut catalog_offset = 0usize;
            let mut catalog_limit = 100usize;
            let mut catalog_options = false;
            let mut gene_query = None;
            let mut tss_id = None;
            let mut span_start_0based: Option<usize> = None;
            let mut span_end_0based_exclusive: Option<usize> = None;
            let mut intervals = vec![];
            let mut motif_ids = vec![];
            let mut package_root: Option<String> = None;
            let mut database_path: Option<String> = None;
            let mut duckdb_executable: Option<String> = None;
            let mut expected_genome_id: Option<String> = None;
            let mut minimum_score: Option<f64> = None;
            let mut minimum_pwm_relative_score: Option<f64> = None;
            let mut max_rows = DEFAULT_GENOMIC_MOTIF_EVIDENCE_MAX_ROWS;
            let mut max_payload_files = DEFAULT_GENOMIC_MOTIF_EVIDENCE_MAX_PAYLOAD_FILES;
            let mut timeout_seconds = DEFAULT_GENOMIC_MOTIF_EVIDENCE_TIMEOUT_SECONDS;
            let mut path: Option<String> = None;
            let mut idx = 2usize;
            if !tokens[idx].starts_with("--") {
                let value = tokens[idx].trim();
                if value.is_empty() {
                    return Err(
                        "features genomic-motif-evidence SEQ_ID must not be empty".to_string()
                    );
                }
                seq_id = Some(value.to_string());
                idx += 1;
            }
            while idx < tokens.len() {
                match tokens[idx].as_str() {
                    "--inspect" => {
                        inspect = true;
                        idx += 1;
                    }
                    "--search" => {
                        search = parse_option_path(
                            tokens,
                            &mut idx,
                            "--search",
                            "features genomic-motif-evidence",
                        )?;
                        catalog_options = true;
                    }
                    "--catalog-offset" | "--catalog-limit" => {
                        let option = tokens[idx].clone();
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            &option,
                            "features genomic-motif-evidence",
                        )?;
                        let value = raw
                            .parse::<usize>()
                            .map_err(|e| format!("Invalid {option}: {e}"))?;
                        if option == "--catalog-offset" {
                            catalog_offset = value;
                        } else {
                            catalog_limit = value;
                        }
                        catalog_options = true;
                    }
                    "--gene" => {
                        gene_query = Some(parse_option_path(
                            tokens,
                            &mut idx,
                            "--gene",
                            "features genomic-motif-evidence",
                        )?);
                    }
                    "--tss-id" => {
                        tss_id = Some(parse_option_path(
                            tokens,
                            &mut idx,
                            "--tss-id",
                            "features genomic-motif-evidence",
                        )?);
                    }
                    "--region-set" => {
                        region_set_id = Some(parse_option_path(
                            tokens,
                            &mut idx,
                            "--region-set",
                            "features genomic-motif-evidence",
                        )?);
                    }
                    "--region" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--region",
                            "features genomic-motif-evidence",
                        )?;
                        intervals.push(parse_genomic_motif_interval(&raw, intervals.len() + 1)?);
                    }
                    "--range" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--range",
                            "features genomic-motif-evidence",
                        )?;
                        if span_start_0based.is_some() || span_end_0based_exclusive.is_some() {
                            return Err(
                                "features genomic-motif-evidence --range was specified more than once"
                                    .to_string(),
                            );
                        }
                        let (start, end) =
                            parse_feature_range(&raw, "features genomic-motif-evidence")?;
                        span_start_0based = Some(start);
                        span_end_0based_exclusive = Some(end);
                    }
                    "--motif" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--motif",
                            "features genomic-motif-evidence",
                        )?;
                        let motif = raw.trim();
                        if motif.is_empty() {
                            return Err("--motif must not be empty".to_string());
                        }
                        if !motif_ids.iter().any(|existing| existing == motif) {
                            motif_ids.push(motif.to_string());
                        }
                    }
                    "--motifs" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--motifs",
                            "features genomic-motif-evidence",
                        )?;
                        for motif in raw
                            .split(',')
                            .map(str::trim)
                            .filter(|value| !value.is_empty())
                        {
                            if !motif_ids.iter().any(|existing| existing == motif) {
                                motif_ids.push(motif.to_string());
                            }
                        }
                    }
                    "--package" => {
                        package_root = Some(parse_option_path(
                            tokens,
                            &mut idx,
                            "--package",
                            "features genomic-motif-evidence",
                        )?);
                    }
                    "--database" => {
                        database_path = Some(parse_option_path(
                            tokens,
                            &mut idx,
                            "--database",
                            "features genomic-motif-evidence",
                        )?);
                    }
                    "--duckdb" => {
                        duckdb_executable = Some(parse_option_path(
                            tokens,
                            &mut idx,
                            "--duckdb",
                            "features genomic-motif-evidence",
                        )?);
                    }
                    "--genome-id" => {
                        expected_genome_id = Some(parse_option_path(
                            tokens,
                            &mut idx,
                            "--genome-id",
                            "features genomic-motif-evidence",
                        )?);
                    }
                    "--min-score" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--min-score",
                            "features genomic-motif-evidence",
                        )?;
                        minimum_score = Some(raw.parse::<f64>().map_err(|error| {
                            format!("Invalid --min-score value '{raw}': {error}")
                        })?);
                    }
                    "--min-pwm-relative-score" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--min-pwm-relative-score",
                            "features genomic-motif-evidence",
                        )?;
                        minimum_pwm_relative_score = Some(raw.parse::<f64>().map_err(|error| {
                            format!("Invalid --min-pwm-relative-score value '{raw}': {error}")
                        })?);
                    }
                    "--max-rows" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--max-rows",
                            "features genomic-motif-evidence",
                        )?;
                        max_rows = raw.parse::<usize>().map_err(|error| {
                            format!("Invalid --max-rows value '{raw}': {error}")
                        })?;
                    }
                    "--max-payload-files" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--max-payload-files",
                            "features genomic-motif-evidence",
                        )?;
                        max_payload_files = raw.parse::<usize>().map_err(|error| {
                            format!("Invalid --max-payload-files value '{raw}': {error}")
                        })?;
                    }
                    "--timeout-seconds" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--timeout-seconds",
                            "features genomic-motif-evidence",
                        )?;
                        timeout_seconds = raw.parse::<u64>().map_err(|error| {
                            format!("Invalid --timeout-seconds value '{raw}': {error}")
                        })?;
                    }
                    "--path" => {
                        path = Some(parse_option_path(
                            tokens,
                            &mut idx,
                            "--path",
                            "features genomic-motif-evidence",
                        )?);
                    }
                    other => {
                        return Err(format!(
                            "Unknown option '{other}' for features genomic-motif-evidence"
                        ));
                    }
                }
            }
            if catalog_options && !inspect {
                return Err("Catalog options require --inspect".into());
            }
            if inspect
                && (!motif_ids.is_empty()
                    || minimum_score.is_some()
                    || minimum_pwm_relative_score.is_some())
            {
                return Err(
                    "--inspect reads metadata only; use --search, not motif/score filters".into(),
                );
            }
            if motif_ids.is_empty() && !inspect {
                return Err(
                    "features genomic-motif-evidence requires at least one --motif TOKEN"
                        .to_string(),
                );
            }
            let target_count = usize::from(seq_id.is_some())
                + usize::from(!intervals.is_empty())
                + usize::from(region_set_id.is_some())
                + usize::from(inspect)
                + usize::from(gene_query.is_some())
                + usize::from(tss_id.is_some());
            if target_count != 1 {
                return Err(
                    "features genomic-motif-evidence requires exactly one target: SEQ_ID, --region values, --region-set ID, --inspect, --gene, or --tss-id"
                        .to_string(),
                );
            }
            let target = if inspect || gene_query.is_some() || tss_id.is_some() {
                if span_start_0based.is_some() {
                    return Err("--range requires SEQ_ID".into());
                }
                if inspect {
                    GenomicMotifEvidenceTarget::PackageCatalog {
                        search,
                        offset: catalog_offset,
                        limit: catalog_limit,
                    }
                } else {
                    GenomicMotifEvidenceTarget::PackageTssWindows { gene_query, tss_id }
                }
            } else {
                match (seq_id, intervals.is_empty(), region_set_id) {
                    (Some(seq_id), true, None) => GenomicMotifEvidenceTarget::AnchoredSequence {
                        seq_id,
                        span_start_0based,
                        span_end_0based_exclusive,
                    },
                    (None, false, None) if span_start_0based.is_none() => {
                        GenomicMotifEvidenceTarget::GenomicIntervals { intervals }
                    }
                    (None, true, Some(region_set_id)) if span_start_0based.is_none() => {
                        GenomicMotifEvidenceTarget::StoredRegionSet { region_set_id }
                    }
                    (_, _, _) if span_start_0based.is_some() => {
                        return Err(
                            "features genomic-motif-evidence --range is valid only with SEQ_ID"
                                .to_string(),
                        );
                    }
                    _ => unreachable!("target count validated above"),
                }
            };
            Ok(ShellCommand::FeaturesGenomicMotifEvidence {
                request: GenomicMotifEvidenceRequest {
                    package_root,
                    database_path,
                    duckdb_executable,
                    expected_genome_id,
                    target,
                    motif_ids,
                    minimum_score,
                    minimum_pwm_relative_score,
                    max_rows,
                    max_payload_files,
                    timeout_seconds,
                },
                path,
            })
        }
        "restriction-scan" => {
            if tokens.len() < 3 {
                return Err(
                    "features restriction-scan requires either SEQ_ID or --sequence-text DNA [--topology linear|circular] [--id-hint TEXT] [--range START..END|--start N --end N] [--enzyme NAME] [--max-sites-per-enzyme N] [--no-cut-geometry] [--path FILE.json]"
                        .to_string(),
                );
            }
            let mut seq_id: Option<String> = None;
            let mut sequence_text: Option<String> = None;
            let mut topology = InlineSequenceTopology::Linear;
            let mut id_hint: Option<String> = None;
            let mut enzymes: Vec<String> = vec![];
            let mut max_sites_per_enzyme: Option<usize> = None;
            let mut include_cut_geometry = true;
            let mut path: Option<String> = None;
            let mut state = FeatureQueryOptionState::default();
            let mut idx = 2usize;
            if tokens[2].starts_with("--") {
                // options-only inline form
            } else {
                let raw = tokens[2].trim().to_string();
                if !raw.is_empty() {
                    seq_id = Some(raw);
                }
                idx = 3usize;
            }
            while idx < tokens.len() {
                match tokens[idx].as_str() {
                    "--sequence-text" => {
                        sequence_text = Some(parse_option_path(
                            tokens,
                            &mut idx,
                            "--sequence-text",
                            "features restriction-scan",
                        )?);
                    }
                    "--topology" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--topology",
                            "features restriction-scan",
                        )?;
                        topology = parse_inline_sequence_topology(&raw)?;
                    }
                    "--id-hint" => {
                        id_hint = Some(parse_option_path(
                            tokens,
                            &mut idx,
                            "--id-hint",
                            "features restriction-scan",
                        )?);
                    }
                    "--enzyme" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--enzyme",
                            "features restriction-scan",
                        )?;
                        let trimmed = raw.trim();
                        if !trimmed.is_empty() {
                            enzymes.push(trimmed.to_string());
                        }
                    }
                    "--max-sites-per-enzyme" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--max-sites-per-enzyme",
                            "features restriction-scan",
                        )?;
                        let parsed = raw.parse::<usize>().map_err(|e| {
                            format!(
                                "Invalid --max-sites-per-enzyme value '{raw}' for features restriction-scan: {e}"
                            )
                        })?;
                        if parsed == 0 {
                            return Err("--max-sites-per-enzyme must be >= 1".to_string());
                        }
                        max_sites_per_enzyme = Some(parsed);
                    }
                    "--no-cut-geometry" => {
                        include_cut_geometry = false;
                        idx += 1;
                    }
                    "--path" => {
                        path = Some(parse_option_path(
                            tokens,
                            &mut idx,
                            "--path",
                            "features restriction-scan",
                        )?);
                    }
                    "--range" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--range",
                            "features restriction-scan",
                        )?;
                        if state.range_arg.is_some() {
                            return Err("--range was specified multiple times".to_string());
                        }
                        state.range_arg =
                            Some(parse_feature_range(&raw, "features restriction-scan")?);
                    }
                    "--start" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--start",
                            "features restriction-scan",
                        )?;
                        let parsed = raw.parse::<usize>().map_err(|e| {
                            format!(
                                "Invalid --start value '{raw}' for features restriction-scan: {e}"
                            )
                        })?;
                        state.start_arg = Some(parsed);
                    }
                    "--end" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--end",
                            "features restriction-scan",
                        )?;
                        let parsed = raw.parse::<usize>().map_err(|e| {
                            format!(
                                "Invalid --end value '{raw}' for features restriction-scan: {e}"
                            )
                        })?;
                        state.end_arg = Some(parsed);
                    }
                    other => {
                        return Err(format!(
                            "Unknown option '{other}' for features restriction-scan"
                        ));
                    }
                }
            }
            let target = build_sequence_scan_target_from_feature_state(
                seq_id,
                sequence_text,
                topology,
                id_hint,
                state,
                "features restriction-scan",
            )?;
            Ok(ShellCommand::FeaturesRestrictionScan {
                target,
                enzymes,
                max_sites_per_enzyme,
                include_cut_geometry,
                path,
            })
        }
        other => Err(format!(
            "Unknown features subcommand '{other}' (expected formula, query, export-bed, tfbs-summary, tfbs-score-tracks-svg, tfbs-score-track-correlation-svg, tfbs-scan, genomic-motif-evidence, or restriction-scan)"
        )),
    }
}

pub(super) fn build_seeded_primer_pair_operation(
    template: &str,
    roi_start_0based: usize,
    roi_end_0based_exclusive: usize,
) -> Operation {
    Operation::DesignPrimerPairs {
        template: template.to_string(),
        roi_start_0based,
        roi_end_0based: roi_end_0based_exclusive,
        forward: PrimerDesignSideConstraint::default(),
        reverse: PrimerDesignSideConstraint::default(),
        min_amplicon_bp: 120,
        max_amplicon_bp: 1200,
        pair_constraints: PrimerDesignPairConstraint::default(),
        max_tm_delta_c: Some(2.0),
        max_pairs: Some(200),
        report_id: None,
    }
}

pub(super) fn build_seeded_qpcr_operation(
    template: &str,
    roi_start_0based: usize,
    roi_end_0based_exclusive: usize,
    transcript_targeting: Option<QpcrTranscriptTargeting>,
) -> Operation {
    Operation::DesignQpcrAssays {
        template: template.to_string(),
        roi_start_0based,
        roi_end_0based: roi_end_0based_exclusive,
        forward: seeded_qpcr_primer_constraint(),
        reverse: seeded_qpcr_primer_constraint(),
        probe: seeded_qpcr_probe_constraint(),
        min_amplicon_bp: 80,
        max_amplicon_bp: 200,
        pair_constraints: PrimerDesignPairConstraint::default(),
        max_tm_delta_c: Some(3.0),
        max_probe_tm_delta_c: Some(10.0),
        max_assays: Some(200),
        transcript_targeting,
        report_id: None,
    }
}

fn seeded_qpcr_primer_constraint() -> PrimerDesignSideConstraint {
    PrimerDesignSideConstraint {
        min_length: 18,
        max_length: 24,
        min_tm_c: 63.0,
        max_tm_c: 73.0,
        min_gc_fraction: 0.35,
        max_gc_fraction: 0.75,
        max_anneal_hits: 1,
        ..PrimerDesignSideConstraint::default()
    }
}

fn seeded_qpcr_probe_constraint() -> PrimerDesignSideConstraint {
    PrimerDesignSideConstraint {
        min_length: 20,
        max_length: 30,
        min_tm_c: 71.0,
        max_tm_c: 80.0,
        min_gc_fraction: 0.35,
        max_gc_fraction: 0.80,
        max_anneal_hits: 1,
        ..PrimerDesignSideConstraint::default()
    }
}

fn parse_qpcr_transcript_targeting_mode(raw: &str) -> Result<QpcrTranscriptTargetingMode, String> {
    match raw.trim().to_ascii_lowercase().as_str() {
        "shared_gene" | "shared-gene" | "shared" => Ok(QpcrTranscriptTargetingMode::SharedGene),
        "distinguish_transcript" | "distinguish-transcript" | "distinguish" => {
            Ok(QpcrTranscriptTargetingMode::DistinguishTranscript)
        }
        other => Err(format!(
            "Unsupported qPCR transcript targeting mode '{other}', expected shared_gene|distinguish_transcript"
        )),
    }
}

fn parse_qpcr_transcript_specificity_evidence(
    raw: &str,
) -> Result<QpcrTranscriptSpecificityEvidence, String> {
    match raw.trim().to_ascii_lowercase().as_str() {
        "junction_only" | "junction-only" | "junction" => {
            Ok(QpcrTranscriptSpecificityEvidence::JunctionOnly)
        }
        "unique_exon_or_chain" | "unique-exon-or-chain" | "unique_exon" | "unique-chain" => {
            Ok(QpcrTranscriptSpecificityEvidence::UniqueExonOrChain)
        }
        "either_prefer_junction" | "either-prefer-junction" | "either" => {
            Ok(QpcrTranscriptSpecificityEvidence::EitherPreferJunction)
        }
        other => Err(format!(
            "Unsupported qPCR transcript specificity evidence '{other}', expected junction_only|unique_exon_or_chain|either_prefer_junction"
        )),
    }
}

fn parse_restriction_cloning_handoff_mode(
    raw: &str,
) -> Result<RestrictionCloningPcrHandoffMode, String> {
    match raw.trim().to_ascii_lowercase().as_str() {
        "single_site" | "single-site" | "single" => {
            Ok(RestrictionCloningPcrHandoffMode::SingleSite)
        }
        "directed_pair" | "directed-pair" | "directed" | "pair" => {
            Ok(RestrictionCloningPcrHandoffMode::DirectedPair)
        }
        other => Err(format!(
            "Unsupported restriction-cloning handoff mode '{other}', expected single_site|directed_pair"
        )),
    }
}

#[derive(Debug, Default)]
struct ParsedCdnaAssayTestOptions {
    forward_primer: Option<String>,
    reverse_primer: Option<String>,
    probe: Option<String>,
    transcript_id: Option<String>,
    min_amplicon_bp: Option<usize>,
    max_amplicon_bp: Option<usize>,
    max_mismatches: Option<usize>,
    require_3prime_exact_bases: Option<usize>,
    transcript_order: Option<CdnaAssayTranscriptOrder>,
    transcript_map_coordinate_mode: Option<CdnaAssayTranscriptMapCoordinateMode>,
    path: Option<String>,
    svg_path: Option<String>,
    materialize_products: bool,
    product_output_prefix: Option<String>,
    product_gel_svg_path: Option<String>,
    product_gel_ladders: Vec<String>,
}

fn parse_usize_option_value(raw: &str, flag: &str) -> Result<usize, String> {
    raw.parse::<usize>()
        .map_err(|e| format!("Invalid {flag} value '{raw}': {e}"))
}

fn parse_f64_option_value(raw: &str, flag: &str) -> Result<f64, String> {
    raw.parse::<f64>()
        .map_err(|e| format!("Invalid {flag} value '{raw}': {e}"))
}

fn parse_cdna_assay_transcript_order(raw: &str) -> Result<CdnaAssayTranscriptOrder, String> {
    match raw.trim().to_ascii_lowercase().as_str() {
        "transcript_id" | "transcript-id" | "id" | "ensembl_id" | "ensembl-id" => {
            Ok(CdnaAssayTranscriptOrder::TranscriptId)
        }
        "genomic_first_exon" | "genomic-first-exon" | "first_exon" | "first-exon" | "first" => {
            Ok(CdnaAssayTranscriptOrder::GenomicFirstExon)
        }
        "genomic_last_exon" | "genomic-last-exon" | "last_exon" | "last-exon" | "last" => {
            Ok(CdnaAssayTranscriptOrder::GenomicLastExon)
        }
        "antisense_first_exon"
        | "antisense-first-exon"
        | "antisense"
        | "first_exon_reverse"
        | "first-exon-reverse"
        | "reverse_first_exon"
        | "reverse-first-exon" => Ok(CdnaAssayTranscriptOrder::AntisenseFirstExon),
        other => Err(format!(
            "Unsupported cDNA assay transcript order '{other}', expected transcript_id|genomic_first_exon|genomic_last_exon|antisense_first_exon"
        )),
    }
}

fn parse_cdna_assay_transcript_map_coordinate_mode(
    raw: &str,
) -> Result<CdnaAssayTranscriptMapCoordinateMode, String> {
    match raw.trim().to_ascii_lowercase().as_str() {
        "cdna" | "transcript" | "transcript_cdna" | "transcript-cdna" => {
            Ok(CdnaAssayTranscriptMapCoordinateMode::Cdna)
        }
        "genomic" | "genomic_aligned" | "genomic-aligned" | "source" | "source_aligned"
        | "source-aligned" => Ok(CdnaAssayTranscriptMapCoordinateMode::GenomicAligned),
        other => Err(format!(
            "Unsupported cDNA assay transcript-map coordinate mode '{other}', expected cdna|genomic_aligned"
        )),
    }
}

fn parse_cdna_assay_test_options(
    tokens: &[String],
    idx: &mut usize,
    context: &str,
    require_probe: bool,
) -> Result<ParsedCdnaAssayTestOptions, String> {
    let mut options = ParsedCdnaAssayTestOptions::default();
    while *idx < tokens.len() {
        match tokens[*idx].as_str() {
            "--forward" | "--forward-primer" => {
                let flag = tokens[*idx].clone();
                options.forward_primer = Some(parse_option_path(tokens, idx, &flag, context)?);
            }
            "--reverse" | "--reverse-primer" => {
                let flag = tokens[*idx].clone();
                options.reverse_primer = Some(parse_option_path(tokens, idx, &flag, context)?);
            }
            "--probe" => {
                options.probe = Some(parse_option_path(tokens, idx, "--probe", context)?);
            }
            "--transcript-id" => {
                options.transcript_id =
                    Some(parse_option_path(tokens, idx, "--transcript-id", context)?);
            }
            "--min-amplicon-bp" => {
                let raw = parse_option_path(tokens, idx, "--min-amplicon-bp", context)?;
                options.min_amplicon_bp =
                    Some(parse_usize_option_value(&raw, "--min-amplicon-bp")?);
            }
            "--max-amplicon-bp" => {
                let raw = parse_option_path(tokens, idx, "--max-amplicon-bp", context)?;
                options.max_amplicon_bp =
                    Some(parse_usize_option_value(&raw, "--max-amplicon-bp")?);
            }
            "--max-mismatches" => {
                let raw = parse_option_path(tokens, idx, "--max-mismatches", context)?;
                options.max_mismatches = Some(parse_usize_option_value(&raw, "--max-mismatches")?);
            }
            "--require-3prime-exact-bases" | "--require-3-prime-exact-bases" => {
                let flag = tokens[*idx].clone();
                let raw = parse_option_path(tokens, idx, &flag, context)?;
                options.require_3prime_exact_bases = Some(parse_usize_option_value(&raw, &flag)?);
            }
            "--transcript-order" | "--row-order" => {
                let flag = tokens[*idx].clone();
                let raw = parse_option_path(tokens, idx, &flag, context)?;
                options.transcript_order = Some(parse_cdna_assay_transcript_order(&raw)?);
            }
            "--map-coordinate-mode" | "--coordinate-mode" | "--map-mode" => {
                let flag = tokens[*idx].clone();
                let raw = parse_option_path(tokens, idx, &flag, context)?;
                options.transcript_map_coordinate_mode =
                    Some(parse_cdna_assay_transcript_map_coordinate_mode(&raw)?);
            }
            "--path" | "--output" => {
                let flag = tokens[*idx].clone();
                options.path = Some(parse_option_path(tokens, idx, &flag, context)?);
            }
            "--svg" | "--svg-path" | "--transcript-map-svg" => {
                let flag = tokens[*idx].clone();
                options.svg_path = Some(parse_option_path(tokens, idx, &flag, context)?);
            }
            "--materialize-products" => {
                options.materialize_products = true;
                *idx += 1;
            }
            "--product-output-prefix" => {
                options.product_output_prefix = Some(parse_option_path(
                    tokens,
                    idx,
                    "--product-output-prefix",
                    context,
                )?);
            }
            "--product-gel-svg" | "--products-gel-svg" => {
                let flag = tokens[*idx].clone();
                options.product_gel_svg_path =
                    Some(parse_option_path(tokens, idx, &flag, context)?);
            }
            "--product-gel-ladder" | "--products-gel-ladder" => {
                let flag = tokens[*idx].clone();
                options
                    .product_gel_ladders
                    .push(parse_option_path(tokens, idx, &flag, context)?);
            }
            other => return Err(format!("Unknown option '{other}' for {context}")),
        }
    }
    if options
        .forward_primer
        .as_deref()
        .unwrap_or_default()
        .trim()
        .is_empty()
    {
        return Err(format!("{context} requires --forward SEQ"));
    }
    if options
        .reverse_primer
        .as_deref()
        .unwrap_or_default()
        .trim()
        .is_empty()
    {
        return Err(format!("{context} requires --reverse SEQ"));
    }
    if require_probe
        && options
            .probe
            .as_deref()
            .unwrap_or_default()
            .trim()
            .is_empty()
    {
        return Err(format!("{context} requires --probe SEQ"));
    }
    Ok(options)
}

fn parse_oligo_order_rank_csv(raw: &str, flag: &str) -> Result<Vec<usize>, String> {
    let ranks = split_csv_tokens_with_empty_error(raw)?
        .into_iter()
        .map(|token| {
            let rank = parse_usize_option_value(&token, flag)?;
            if rank == 0 {
                return Err(format!("{flag} ranks must be >= 1"));
            }
            Ok(rank)
        })
        .collect::<Result<Vec<_>, String>>()?;
    if ranks.is_empty() {
        return Err(format!("{flag} requires at least one rank"));
    }
    Ok(ranks)
}

fn parse_primers_oligo_order_command(tokens: &[String]) -> Result<ShellCommand, String> {
    if tokens.len() < 3 {
        return Err(
            "primers oligo-order requires create|from-primer-report|from-qpcr-report|from-experimental-handoff|list|show|export|route|quote|review-dedup"
                .to_string(),
        );
    }
    match tokens[2].as_str() {
        "create" => {
            if tokens.len() != 4 {
                return Err("primers oligo-order create requires REQUEST_JSON_OR_@FILE".to_string());
            }
            Ok(ShellCommand::PrimersOligoOrderCreate {
                request_json: tokens[3].clone(),
            })
        }
        "from-primer-report" => {
            if tokens.len() < 4 {
                return Err(
                    "primers oligo-order from-primer-report requires REPORT_ID --pair-rank N[,N...] [--form-id ID] [--scale TEXT] [--purification TEXT] [--modification TEXT ...]"
                        .to_string(),
                );
            }
            let report_id = tokens[3].clone();
            let mut pair_ranks: Option<Vec<usize>> = None;
            let mut form_id: Option<String> = None;
            let mut scale: Option<String> = None;
            let mut purification: Option<String> = None;
            let mut modifications = Vec::<String>::new();
            let mut idx = 4usize;
            while idx < tokens.len() {
                match tokens[idx].as_str() {
                    "--pair-rank" | "--pair-ranks" => {
                        let flag = tokens[idx].clone();
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            &flag,
                            "primers oligo-order from-primer-report",
                        )?;
                        pair_ranks = Some(parse_oligo_order_rank_csv(&raw, &flag)?);
                    }
                    "--form-id" => {
                        form_id = Some(parse_option_path(
                            tokens,
                            &mut idx,
                            "--form-id",
                            "primers oligo-order from-primer-report",
                        )?);
                    }
                    "--scale" => {
                        scale = Some(parse_option_path(
                            tokens,
                            &mut idx,
                            "--scale",
                            "primers oligo-order from-primer-report",
                        )?);
                    }
                    "--purification" => {
                        purification = Some(parse_option_path(
                            tokens,
                            &mut idx,
                            "--purification",
                            "primers oligo-order from-primer-report",
                        )?);
                    }
                    "--modification" => {
                        modifications.push(parse_option_path(
                            tokens,
                            &mut idx,
                            "--modification",
                            "primers oligo-order from-primer-report",
                        )?);
                    }
                    other => {
                        return Err(format!(
                            "Unknown option '{other}' for primers oligo-order from-primer-report"
                        ));
                    }
                }
            }
            Ok(ShellCommand::PrimersOligoOrderFromPrimerReport {
                report_id,
                pair_ranks: pair_ranks.ok_or_else(|| {
                    "primers oligo-order from-primer-report requires --pair-rank N[,N...]"
                        .to_string()
                })?,
                form_id,
                scale,
                purification,
                modifications,
            })
        }
        "from-qpcr-report" => {
            if tokens.len() < 4 {
                return Err(
                    "primers oligo-order from-qpcr-report requires REPORT_ID --assay-rank N[,N...] [--include-probe true|false] [--form-id ID] [--scale TEXT] [--purification TEXT] [--modification TEXT ...]"
                        .to_string(),
                );
            }
            let report_id = tokens[3].clone();
            let mut assay_ranks: Option<Vec<usize>> = None;
            let mut include_probe = true;
            let mut form_id: Option<String> = None;
            let mut scale: Option<String> = None;
            let mut purification: Option<String> = None;
            let mut modifications = Vec::<String>::new();
            let mut idx = 4usize;
            while idx < tokens.len() {
                match tokens[idx].as_str() {
                    "--assay-rank" | "--assay-ranks" => {
                        let flag = tokens[idx].clone();
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            &flag,
                            "primers oligo-order from-qpcr-report",
                        )?;
                        assay_ranks = Some(parse_oligo_order_rank_csv(&raw, &flag)?);
                    }
                    "--include-probe" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--include-probe",
                            "primers oligo-order from-qpcr-report",
                        )?;
                        include_probe = parse_bool_binding(&raw).ok_or_else(|| {
                            format!("Invalid --include-probe value '{raw}', expected true|false")
                        })?;
                    }
                    "--form-id" => {
                        form_id = Some(parse_option_path(
                            tokens,
                            &mut idx,
                            "--form-id",
                            "primers oligo-order from-qpcr-report",
                        )?);
                    }
                    "--scale" => {
                        scale = Some(parse_option_path(
                            tokens,
                            &mut idx,
                            "--scale",
                            "primers oligo-order from-qpcr-report",
                        )?);
                    }
                    "--purification" => {
                        purification = Some(parse_option_path(
                            tokens,
                            &mut idx,
                            "--purification",
                            "primers oligo-order from-qpcr-report",
                        )?);
                    }
                    "--modification" => {
                        modifications.push(parse_option_path(
                            tokens,
                            &mut idx,
                            "--modification",
                            "primers oligo-order from-qpcr-report",
                        )?);
                    }
                    other => {
                        return Err(format!(
                            "Unknown option '{other}' for primers oligo-order from-qpcr-report"
                        ));
                    }
                }
            }
            Ok(ShellCommand::PrimersOligoOrderFromQpcrReport {
                report_id,
                assay_ranks: assay_ranks.ok_or_else(|| {
                    "primers oligo-order from-qpcr-report requires --assay-rank N[,N...]"
                        .to_string()
                })?,
                include_probe,
                form_id,
                scale,
                purification,
                modifications,
            })
        }
        "from-experimental-handoff" => {
            if tokens.len() < 4 {
                return Err(
                    "primers oligo-order from-experimental-handoff HANDOFF.json --expected-sha256 SHA256 [--form-id ID] [--scale TEXT] [--purification TEXT] [--modification TEXT ...]"
                        .to_string(),
                );
            }
            let handoff_path = tokens[3].clone();
            let mut expected_sha256 = None;
            let mut form_id = None;
            let mut scale = None;
            let mut purification = None;
            let mut modifications = vec![];
            let context = "primers oligo-order from-experimental-handoff";
            let mut idx = 4usize;
            while idx < tokens.len() {
                match tokens[idx].as_str() {
                    "--expected-sha256" => {
                        expected_sha256 = Some(parse_option_path(
                            tokens,
                            &mut idx,
                            "--expected-sha256",
                            context,
                        )?);
                    }
                    "--form-id" => {
                        form_id = Some(parse_option_path(tokens, &mut idx, "--form-id", context)?);
                    }
                    "--scale" => {
                        scale = Some(parse_option_path(tokens, &mut idx, "--scale", context)?);
                    }
                    "--purification" => {
                        purification = Some(parse_option_path(
                            tokens,
                            &mut idx,
                            "--purification",
                            context,
                        )?);
                    }
                    "--modification" => {
                        modifications.push(parse_option_path(
                            tokens,
                            &mut idx,
                            "--modification",
                            context,
                        )?);
                    }
                    other => {
                        return Err(format!("Unknown option '{other}' for {context}"));
                    }
                }
            }
            Ok(ShellCommand::PrimersOligoOrderFromExperimentalHandoff {
                handoff_path,
                expected_sha256: Some(expected_sha256.ok_or_else(|| {
                    "primers oligo-order from-experimental-handoff requires --expected-sha256 SHA256 from the approved handoff"
                        .to_string()
                })?),
                form_id,
                scale,
                purification,
                modifications,
            })
        }
        "list" => {
            if tokens.len() != 3 {
                return Err("primers oligo-order list takes no extra arguments".to_string());
            }
            Ok(ShellCommand::PrimersOligoOrderList)
        }
        "show" => {
            if tokens.len() != 4 {
                return Err("primers oligo-order show requires FORM_ID".to_string());
            }
            Ok(ShellCommand::PrimersOligoOrderShow {
                form_id: tokens[3].clone(),
            })
        }
        "export" => {
            if tokens.len() != 5 {
                return Err("primers oligo-order export requires FORM_ID OUTPUT.json".to_string());
            }
            Ok(ShellCommand::PrimersOligoOrderExport {
                form_id: tokens[3].clone(),
                path: tokens[4].clone(),
            })
        }
        "route" => {
            if tokens.len() != 4 {
                return Err("primers oligo-order route requires FORM_ID".to_string());
            }
            Ok(ShellCommand::PrimersOligoOrderRoute {
                form_id: tokens[3].clone(),
            })
        }
        "quote" => {
            if tokens.len() < 4 {
                return Err(
                    "primers oligo-order quote requires FORM_ID [--provider metabion|geneart] [--service-kind KIND] [--output-dir DIR]"
                        .to_string(),
                );
            }
            let form_id = tokens[3].clone();
            let mut provider: Option<String> = None;
            let mut service_kind: Option<String> = None;
            let mut output_dir: Option<String> = None;
            let mut idx = 4usize;
            while idx < tokens.len() {
                match tokens[idx].as_str() {
                    "--provider" => {
                        provider = Some(parse_option_path(
                            tokens,
                            &mut idx,
                            "--provider",
                            "primers oligo-order quote",
                        )?);
                    }
                    "--service-kind" => {
                        service_kind = Some(parse_option_path(
                            tokens,
                            &mut idx,
                            "--service-kind",
                            "primers oligo-order quote",
                        )?);
                    }
                    "--output-dir" => {
                        output_dir = Some(parse_option_path(
                            tokens,
                            &mut idx,
                            "--output-dir",
                            "primers oligo-order quote",
                        )?);
                    }
                    other => {
                        return Err(format!(
                            "Unknown option '{other}' for primers oligo-order quote"
                        ));
                    }
                }
            }
            Ok(ShellCommand::PrimersOligoOrderQuote {
                form_id,
                provider,
                service_kind,
                output_dir,
            })
        }
        "review-dedup" => {
            if tokens.len() < 4 {
                return Err(
                    "primers oligo-order review-dedup requires FORM_ID [--reviewer NAME] [--duplicate-action keep-separate] [--note TEXT]"
                        .to_string(),
                );
            }
            let form_id = tokens[3].clone();
            let mut reviewer: Option<String> = None;
            let mut duplicate_action: Option<String> = None;
            let mut note: Option<String> = None;
            let mut idx = 4usize;
            while idx < tokens.len() {
                match tokens[idx].as_str() {
                    "--reviewer" => {
                        reviewer = Some(parse_option_path(
                            tokens,
                            &mut idx,
                            "--reviewer",
                            "primers oligo-order review-dedup",
                        )?);
                    }
                    "--duplicate-action" => {
                        duplicate_action = Some(parse_option_path(
                            tokens,
                            &mut idx,
                            "--duplicate-action",
                            "primers oligo-order review-dedup",
                        )?);
                    }
                    "--note" => {
                        note = Some(parse_option_path(
                            tokens,
                            &mut idx,
                            "--note",
                            "primers oligo-order review-dedup",
                        )?);
                    }
                    other => {
                        return Err(format!(
                            "Unknown option '{other}' for primers oligo-order review-dedup"
                        ));
                    }
                }
            }
            Ok(ShellCommand::PrimersOligoOrderReviewDedup {
                form_id,
                reviewer,
                duplicate_action,
                note,
            })
        }
        other => Err(format!(
            "Unknown primers oligo-order subcommand '{other}' (expected create|from-primer-report|from-qpcr-report|from-experimental-handoff|list|show|export|route|quote|review-dedup)"
        )),
    }
}

fn parse_primerbank_lookup_options(
    tokens: &[String],
    idx: &mut usize,
    context: &str,
    request: &mut PrimerBankSearchRequest,
    source_html_path: &mut Option<String>,
    path: &mut Option<String>,
) -> Result<(), String> {
    while *idx < tokens.len() {
        match tokens[*idx].as_str() {
            "--by" | "--query-kind" => {
                let flag = tokens[*idx].clone();
                let raw = parse_option_path(tokens, idx, &flag, context)?;
                request.query_kind = PrimerBankQueryKind::parse(&raw).ok_or_else(|| {
                    format!(
                        "Unsupported PrimerBank query kind '{raw}', expected gene-symbol|gene-id|genbank|protein|primerbank-id|keyword"
                    )
                })?;
            }
            "--species" => {
                let raw = parse_option_path(tokens, idx, "--species", context)?;
                request.species = PrimerBankSpecies::parse(&raw).ok_or_else(|| {
                    format!("Unsupported PrimerBank species '{raw}', expected human|mouse|all")
                })?;
            }
            "--html" | "--source-html" => {
                let flag = tokens[*idx].clone();
                *source_html_path = Some(parse_option_path(tokens, idx, &flag, context)?);
            }
            "--path" | "--output" => {
                let flag = tokens[*idx].clone();
                *path = Some(parse_option_path(tokens, idx, &flag, context)?);
            }
            other => return Err(format!("Unknown option '{other}' for {context}")),
        }
    }
    Ok(())
}

fn parse_primers_primerbank_command(tokens: &[String]) -> Result<ShellCommand, String> {
    if tokens.len() < 3 {
        return Err("primers primerbank requires search|show|test-cdna".to_string());
    }
    match tokens[2].as_str() {
        "search" => {
            if tokens.len() < 4 {
                return Err(
                    "primers primerbank search requires QUERY [--by gene-symbol|gene-id|genbank|protein|primerbank-id|keyword] [--species human|mouse|all] [--html SAVED.html] [--path OUTPUT.json]"
                        .to_string(),
                );
            }
            let mut request = PrimerBankSearchRequest {
                query: tokens[3].clone(),
                ..PrimerBankSearchRequest::default()
            };
            let mut source_html_path = None;
            let mut path = None;
            let mut idx = 4usize;
            parse_primerbank_lookup_options(
                tokens,
                &mut idx,
                "primers primerbank search",
                &mut request,
                &mut source_html_path,
                &mut path,
            )?;
            Ok(ShellCommand::PrimersPrimerBankSearch {
                request,
                source_html_path,
                path,
            })
        }
        "show" => {
            if tokens.len() < 4 {
                return Err(
                    "primers primerbank show requires PRIMERBANK_ID [--species human|mouse|all] [--html SAVED.html] [--path OUTPUT.json]"
                        .to_string(),
                );
            }
            let mut request = PrimerBankSearchRequest {
                query: tokens[3].clone(),
                query_kind: PrimerBankQueryKind::PrimerbankId,
                species: PrimerBankSpecies::All,
            };
            let mut source_html_path = None;
            let mut path = None;
            let mut idx = 4usize;
            parse_primerbank_lookup_options(
                tokens,
                &mut idx,
                "primers primerbank show",
                &mut request,
                &mut source_html_path,
                &mut path,
            )?;
            request.query_kind = PrimerBankQueryKind::PrimerbankId;
            Ok(ShellCommand::PrimersPrimerBankSearch {
                request,
                source_html_path,
                path,
            })
        }
        "test-cdna" => {
            if tokens.len() < 6 {
                return Err(
                    "primers primerbank test-cdna requires SEQ_ID FEATURE_ID PRIMERBANK_ID --species human|mouse [--html SAVED.html] [--transcript-id ID] [--min-amplicon-bp N] [--max-amplicon-bp N] [--max-mismatches N] [--require-3prime-exact-bases N] [--transcript-order MODE] [--map-coordinate-mode MODE] [--path OUTPUT.json] [--svg OUTPUT.svg]"
                        .to_string(),
                );
            }
            let seq_id = tokens[3].clone();
            let feature_id = tokens[4].parse::<usize>().map_err(|error| {
                format!(
                    "Invalid feature id '{}' for primers primerbank test-cdna: {error}",
                    tokens[4]
                )
            })?;
            let primerbank_id = tokens[5].clone();
            let mut expected_species = None;
            let mut source_html_path = None;
            let mut transcript_id = None;
            let mut min_amplicon_bp = None;
            let mut max_amplicon_bp = None;
            let mut max_mismatches = None;
            let mut require_3prime_exact_bases = None;
            let mut transcript_order = None;
            let mut transcript_map_coordinate_mode = None;
            let mut path = None;
            let mut svg_path = None;
            let mut idx = 6usize;
            while idx < tokens.len() {
                match tokens[idx].as_str() {
                    "--species" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--species",
                            "primers primerbank test-cdna",
                        )?;
                        let species = PrimerBankSpecies::parse(&raw).ok_or_else(|| {
                            format!("Unknown PrimerBank species '{raw}' (expected human or mouse)")
                        })?;
                        if species == PrimerBankSpecies::All {
                            return Err(
                                "primers primerbank test-cdna requires a concrete species: human or mouse"
                                    .to_string(),
                            );
                        }
                        expected_species = Some(species);
                    }
                    "--html" | "--source-html" => {
                        let flag = tokens[idx].clone();
                        source_html_path = Some(parse_option_path(
                            tokens,
                            &mut idx,
                            &flag,
                            "primers primerbank test-cdna",
                        )?);
                    }
                    "--transcript-id" => {
                        transcript_id = Some(parse_option_path(
                            tokens,
                            &mut idx,
                            "--transcript-id",
                            "primers primerbank test-cdna",
                        )?);
                    }
                    "--min-amplicon-bp"
                    | "--max-amplicon-bp"
                    | "--max-mismatches"
                    | "--require-3prime-exact-bases"
                    | "--require-3-prime-exact-bases" => {
                        let flag = tokens[idx].clone();
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            &flag,
                            "primers primerbank test-cdna",
                        )?;
                        let value = parse_usize_option_value(&raw, &flag)?;
                        match flag.as_str() {
                            "--min-amplicon-bp" => min_amplicon_bp = Some(value),
                            "--max-amplicon-bp" => max_amplicon_bp = Some(value),
                            "--max-mismatches" => max_mismatches = Some(value),
                            _ => require_3prime_exact_bases = Some(value),
                        }
                    }
                    "--transcript-order" | "--row-order" => {
                        let flag = tokens[idx].clone();
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            &flag,
                            "primers primerbank test-cdna",
                        )?;
                        transcript_order = Some(parse_cdna_assay_transcript_order(&raw)?);
                    }
                    "--map-coordinate-mode" | "--coordinate-mode" | "--map-mode" => {
                        let flag = tokens[idx].clone();
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            &flag,
                            "primers primerbank test-cdna",
                        )?;
                        transcript_map_coordinate_mode =
                            Some(parse_cdna_assay_transcript_map_coordinate_mode(&raw)?);
                    }
                    "--path" | "--output" => {
                        let flag = tokens[idx].clone();
                        path = Some(parse_option_path(
                            tokens,
                            &mut idx,
                            &flag,
                            "primers primerbank test-cdna",
                        )?);
                    }
                    "--svg" | "--svg-path" | "--transcript-map-svg" => {
                        let flag = tokens[idx].clone();
                        svg_path = Some(parse_option_path(
                            tokens,
                            &mut idx,
                            &flag,
                            "primers primerbank test-cdna",
                        )?);
                    }
                    other => {
                        return Err(format!(
                            "Unknown option '{other}' for primers primerbank test-cdna"
                        ));
                    }
                }
            }
            let expected_species = expected_species.ok_or_else(|| {
                "primers primerbank test-cdna requires --species human|mouse so the catalog record is cross-checked before testing"
                    .to_string()
            })?;
            Ok(ShellCommand::PrimersPrimerBankTestCdna {
                seq_id,
                feature_id,
                primerbank_id,
                expected_species,
                source_html_path,
                transcript_id,
                min_amplicon_bp,
                max_amplicon_bp,
                max_mismatches,
                require_3prime_exact_bases,
                transcript_order,
                transcript_map_coordinate_mode,
                path,
                svg_path,
            })
        }
        other => Err(format!(
            "Unknown primers primerbank subcommand '{other}' (expected search|show|test-cdna)"
        )),
    }
}

pub(super) fn parse_primers_command(tokens: &[String]) -> Result<ShellCommand, String> {
    if tokens.len() < 2 {
        return Err(
            "primers requires a subcommand: primerbank, design, design-terminal-exon-rt-pool, design-qpcr, design-group-target, build-transcript-assay-cdna-similarity-map, design-transcript-assay-panel, plan-gene-isoform-study, execute-gene-isoform-study-workflow, compose-gene-isoform-study-workflow-batch, execute-gene-isoform-study-workflow-batch, publish-gene-isoform-study, compose-gene-assay-routine, experimental-handoff, import-external-pairs, screen-variants, specificity, specificity-plan, specificity-import, specificity-alignment-html, transcript-assay-specificity-plan, transcript-assay-specificity-finalize, transcript-assay-specificity-redesign, test-cdna-pcr, test-cdna-qpcr, test-cdna-qpcr-fasta, screen-cdna-qpcr, prepare-restriction-cloning, seed-restriction-cloning-handoff, restriction-cloning-vector-suggestions, list-restriction-cloning-handoffs, show-restriction-cloning-handoff, export-restriction-cloning-handoff, preflight, seed-from-feature, seed-from-splicing, seed-qpcr-from-feature, seed-qpcr-from-splicing, list-reports, show-report, export-report, list-qpcr-reports, show-qpcr-report, export-qpcr-report, list-transcript-assay-panels, show-transcript-assay-panel, export-transcript-assay-panel, list-transcript-assay-fallbacks, show-transcript-assay-fallback, export-transcript-assay-fallback, oligo-order"
                .to_string(),
        );
    }
    match tokens[1].as_str() {
        "primerbank" => parse_primers_primerbank_command(tokens),
        "oligo-order" => parse_primers_oligo_order_command(tokens),
        "transcript-assay-specificity-matrix" => {
            if tokens.len() != 3 {
                return Err("primers transcript-assay-specificity-matrix PANEL_REPORT_ID".into());
            }
            Ok(ShellCommand::Op {
                payload: serde_json::to_string(
                    &Operation::InspectTranscriptAssayPanelSpecificityMatrix {
                        panel_report_id: tokens[2].clone(),
                    },
                )
                .map_err(|e| e.to_string())?,
            })
        }
        "transcript-assay-specificity-multi-handoff" => {
            if tokens.len() != 4 {
                return Err(
                    "primers transcript-assay-specificity-multi-handoff REQUEST_JSON_OR_@FILE OUTPUT_DIR".into(),
                );
            }
            let request = parse_required_json_payload::<
                crate::engine::TranscriptAssayPanelMultiReferenceRequest,
            >(&tokens[2], "multi-reference specificity request")?;
            Ok(ShellCommand::Op {
                payload: serde_json::to_string(
                    &Operation::PrepareTranscriptAssayPanelMultiReferenceSpecificityHandoff {
                        request: Box::new(request),
                        output_dir: tokens[3].clone(),
                    },
                )
                .map_err(|e| e.to_string())?,
            })
        }
        "transcript-assay-specificity-multi-import"
        | "transcript-assay-specificity-multi-show"
        | "transcript-assay-specificity-multi-list" => {
            let operation = match tokens[1].as_str() {
                "transcript-assay-specificity-multi-import" if tokens.len() == 4 => Operation::ImportTranscriptAssayPanelMultiReferenceSpecificity { handoff_path: tokens[2].clone(), manifest_path: tokens[3].clone() },
                "transcript-assay-specificity-multi-show" if tokens.len() == 3 => Operation::GetTranscriptAssayPanelMultiReferenceSpecificitySummary { summary_id: tokens[2].clone() },
                "transcript-assay-specificity-multi-list" if tokens.len() == 2 => Operation::ListTranscriptAssayPanelMultiReferenceSpecificitySummaries {},
                _ => return Err("Use primers transcript-assay-specificity-multi-import HANDOFF_PATH MANIFEST_PATH, transcript-assay-specificity-multi-show SUMMARY_ID or transcript-assay-specificity-multi-list".into()),
            };
            Ok(ShellCommand::Op {
                payload: serde_json::to_string(&operation).map_err(|e| e.to_string())?,
            })
        }
        "specificity-multi-handoff" => {
            if tokens.len() != 4 {
                return Err(
                    "primers specificity-multi-handoff REQUEST_JSON_OR_@FILE OUTPUT_DIR".into(),
                );
            }
            let request = parse_required_json_payload::<
                crate::engine::PrimerSpecificityMultiRequest,
            >(&tokens[2], "multi-reference specificity request")?;
            Ok(ShellCommand::Op {
                payload: serde_json::to_string(
                    &Operation::PreparePrimerPairMultiReferenceSpecificityHandoff {
                        request: Box::new(request),
                        output_dir: tokens[3].clone(),
                    },
                )
                .map_err(|e| e.to_string())?,
            })
        }
        "specificity-multi-import" | "specificity-multi-show" | "specificity-multi-list" => {
            let operation = match tokens[1].as_str() {
                "specificity-multi-import" if tokens.len() == 4 => Operation::ImportPrimerPairMultiReferenceSpecificity { handoff_path: tokens[2].clone(), manifest_path: tokens[3].clone() },
                "specificity-multi-show" if tokens.len() == 3 => Operation::GetPrimerPairMultiReferenceSpecificitySummary { summary_id: tokens[2].clone() },
                "specificity-multi-list" if tokens.len() == 2 => Operation::ListPrimerPairMultiReferenceSpecificitySummaries {},
                _ => return Err("Use primers specificity-multi-import HANDOFF_PATH MANIFEST_PATH, specificity-multi-show SUMMARY_ID or specificity-multi-list".into()),
            };
            Ok(ShellCommand::Op {
                payload: serde_json::to_string(&operation).map_err(|e| e.to_string())?,
            })
        }
        "redesign-rt" => {
            if tokens.len() != 3 {
                return Err("primers redesign-rt requires REQUEST_JSON_OR_@FILE".into());
            }
            let request = parse_required_json_payload::<crate::engine::RedesignRtPrimersRequest>(
                &tokens[2], "RT primer redesign request",
            )?;
            Ok(ShellCommand::Op {
                payload: serde_json::to_string(&Operation::RedesignRtPrimers {
                    request: Box::new(request),
                }).map_err(|e| e.to_string())?,
            })
        }
        "compare-rt-candidates" => {
            if tokens.len() != 3 {
                return Err("primers compare-rt-candidates requires REQUEST_JSON_OR_@FILE".into());
            }
            let request = parse_required_json_payload::<crate::engine::CompareRtPrimerCandidatesRequest>(
                &tokens[2], "RT primer comparison request",
            )?;
            Ok(ShellCommand::Op {
                payload: serde_json::to_string(&Operation::CompareRtPrimerCandidates {
                    request: Box::new(request),
                }).map_err(|e| e.to_string())?,
            })
        }
        "assess-rt-candidates" => {
            if tokens.len() != 3 {
                return Err("primers assess-rt-candidates requires REQUEST_JSON_OR_@FILE".into());
            }
            let request = parse_required_json_payload::<crate::engine::AssessRtPrimerCandidatesRequest>(
                &tokens[2], "RT primer assessment request",
            )?;
            Ok(ShellCommand::Op {
                payload: serde_json::to_string(&Operation::AssessRtPrimerCandidates {
                    request: Box::new(request),
                }).map_err(|e| e.to_string())?,
            })
        }
        "design-transcript-capture-pool" => {
            if tokens.len() != 3 {
                return Err(
                    "primers design-transcript-capture-pool requires REQUEST_JSON_OR_@FILE".into(),
                );
            }
            let request: crate::engine::TranscriptCapturePoolRequest =
                serde_json::from_str(&parse_json_payload(&tokens[2])?)
                    .map_err(|error| format!("Invalid transcript capture request JSON: {error}"))?;
            Ok(ShellCommand::Op {
                payload: serde_json::to_string(&Operation::DesignTranscriptCapturePool { request })
                    .map_err(|error| error.to_string())?,
            })
        }
        "design" => {
            if tokens.len() < 3 {
                return Err(
                    "primers design requires REQUEST_JSON_OR_@FILE [--backend auto|internal|primer3] [--primer3-exec PATH]"
                        .to_string(),
                );
            }
            let request_json = tokens[2].clone();
            let mut backend: Option<PrimerDesignBackend> = None;
            let mut primer3_executable: Option<String> = None;
            let mut idx = 3usize;
            while idx < tokens.len() {
                match tokens[idx].as_str() {
                    "--backend" => {
                        let raw =
                            parse_option_path(tokens, &mut idx, "--backend", "primers design")?;
                        backend = Some(parse_primer_design_backend(&raw)?);
                    }
                    "--primer3-exec" | "--primer3-executable" => {
                        let flag = tokens[idx].clone();
                        primer3_executable = Some(parse_option_path(
                            tokens,
                            &mut idx,
                            &flag,
                            "primers design",
                        )?);
                    }
                    other => {
                        return Err(format!("Unknown option '{other}' for primers design"));
                    }
                }
            }
            Ok(ShellCommand::PrimersDesign {
                request_json,
                backend,
                primer3_executable,
            })
        }
        "design-terminal-exon-rt-pool" => {
            if tokens.len() != 3 {
                return Err(
                    "primers design-terminal-exon-rt-pool requires REQUEST_JSON_OR_@FILE"
                        .to_string(),
                );
            }
            Ok(ShellCommand::PrimersDesignTerminalExonRtPool {
                request_json: tokens[2].clone(),
            })
        }
        "design-qpcr" => {
            if tokens.len() < 3 {
                return Err(
                    "primers design-qpcr requires REQUEST_JSON_OR_@FILE [--backend auto|internal|primer3] [--primer3-exec PATH]"
                        .to_string(),
                );
            }
            let request_json = tokens[2].clone();
            let mut backend: Option<PrimerDesignBackend> = None;
            let mut primer3_executable: Option<String> = None;
            let mut idx = 3usize;
            while idx < tokens.len() {
                match tokens[idx].as_str() {
                    "--backend" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--backend",
                            "primers design-qpcr",
                        )?;
                        backend = Some(parse_primer_design_backend(&raw)?);
                    }
                    "--primer3-exec" | "--primer3-executable" => {
                        let flag = tokens[idx].clone();
                        primer3_executable = Some(parse_option_path(
                            tokens,
                            &mut idx,
                            &flag,
                            "primers design-qpcr",
                        )?);
                    }
                    other => {
                        return Err(format!("Unknown option '{other}' for primers design-qpcr"));
                    }
                }
            }
            Ok(ShellCommand::PrimersDesignQpcr {
                request_json,
                backend,
                primer3_executable,
            })
        }
        "specificity" | "specificity-plan" => {
            let plan_only = tokens[1] == "specificity-plan";
            let command_name = if plan_only {
                "primers specificity-plan"
            } else {
                "primers specificity"
            };
            if tokens.len() < 3 {
                return Err(format!(
                    "{command_name} requires REPORT_ID --pair-rank N --target-genome GENOME_ID or --forward SEQ --reverse SEQ --target-genome GENOME_ID{}",
                    if plan_only { " --output-dir DIR" } else { "" }
                ));
            }
            let mut primer_report_id: Option<String> = None;
            let mut idx = 2usize;
            if !tokens[idx].starts_with("--") {
                primer_report_id = Some(tokens[idx].clone());
                idx += 1;
            }
            let mut pair_rank: Option<usize> = None;
            let mut pair_index: Option<usize> = None;
            let mut forward_primer: Option<String> = None;
            let mut reverse_primer: Option<String> = None;
            let mut target_genome_id: Option<String> = None;
            let mut policy = PrimerSpecificityPolicy::default();
            let mut catalog_path: Option<String> = None;
            let mut cache_dir: Option<String> = None;
            let mut path: Option<String> = None;
            let mut output_dir: Option<String> = None;
            while idx < tokens.len() {
                match tokens[idx].as_str() {
                    "--pair-rank" => {
                        let raw = parse_option_path(tokens, &mut idx, "--pair-rank", command_name)?;
                        let rank = parse_usize_option_value(&raw, "--pair-rank")?;
                        if rank == 0 {
                            return Err("--pair-rank must be >= 1".to_string());
                        }
                        pair_rank = Some(rank);
                    }
                    "--pair-index" => {
                        let raw =
                            parse_option_path(tokens, &mut idx, "--pair-index", command_name)?;
                        pair_index = Some(parse_usize_option_value(&raw, "--pair-index")?);
                    }
                    "--forward" | "--forward-primer" => {
                        let flag = tokens[idx].clone();
                        forward_primer =
                            Some(parse_option_path(tokens, &mut idx, &flag, command_name)?);
                    }
                    "--reverse" | "--reverse-primer" => {
                        let flag = tokens[idx].clone();
                        reverse_primer =
                            Some(parse_option_path(tokens, &mut idx, &flag, command_name)?);
                    }
                    "--target-genome" | "--target-genome-id" => {
                        let flag = tokens[idx].clone();
                        target_genome_id =
                            Some(parse_option_path(tokens, &mut idx, &flag, command_name)?);
                    }
                    "--max-target-amplicon-bp" | "--max-amplicon-bp" => {
                        let flag = tokens[idx].clone();
                        let raw = parse_option_path(tokens, &mut idx, &flag, command_name)?;
                        let ceiling = parse_usize_option_value(&raw, &flag)?;
                        policy.max_target_amplicon_bp = ceiling;
                        policy.readiness_max_target_amplicon_bp = Some(ceiling);
                        policy.readiness_max_target_amplicon_bp_source =
                            PrimerSpecificityAmpliconCeilingSource::ExplicitOverride;
                    }
                    "--readiness-max-amplicon-bp" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--readiness-max-amplicon-bp",
                            command_name,
                        )?;
                        policy.readiness_max_target_amplicon_bp = Some(parse_usize_option_value(
                            &raw,
                            "--readiness-max-amplicon-bp",
                        )?);
                        policy.readiness_max_target_amplicon_bp_source =
                            PrimerSpecificityAmpliconCeilingSource::ExplicitOverride;
                    }
                    "--exploratory-max-amplicon-bp" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--exploratory-max-amplicon-bp",
                            command_name,
                        )?;
                        policy.max_target_amplicon_bp =
                            parse_usize_option_value(&raw, "--exploratory-max-amplicon-bp")?;
                    }
                    "--report-detail" => {
                        let raw =
                            parse_option_path(tokens, &mut idx, "--report-detail", command_name)?;
                        policy.report_detail_mode =
                            parse_primer_specificity_report_detail_mode(&raw)?;
                    }
                    "--full-alignment" => {
                        let raw =
                            parse_option_path(tokens, &mut idx, "--full-alignment", command_name)?;
                        policy.full_alignment.mode =
                            parse_primer_specificity_full_alignment_mode(&raw)?;
                    }
                    "--reviewed-off-target-allowlist" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--reviewed-off-target-allowlist",
                            command_name,
                        )?;
                        let payload = parse_json_payload(&raw)?;
                        policy.reviewed_off_target_allowlist = serde_json::from_str::<
                            Vec<PrimerSpecificityReviewedOffTargetAllowance>,
                        >(&payload)
                        .map_err(|error| {
                            format!(
                                "Could not parse reviewed off-target allowlist JSON from '{raw}': {error}"
                            )
                        })?;
                    }
                    "--min-primer-coverage-fraction" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--min-primer-coverage-fraction",
                            command_name,
                        )?;
                        policy.min_primer_coverage_fraction =
                            parse_f64_option_value(&raw, "--min-primer-coverage-fraction")?;
                    }
                    "--max-3prime-mismatches" | "--max-3-prime-mismatches" => {
                        let flag = tokens[idx].clone();
                        let raw = parse_option_path(tokens, &mut idx, &flag, command_name)?;
                        policy.max_3prime_mismatches = parse_usize_option_value(&raw, &flag)?;
                    }
                    "--three-prime-window-bp" | "--3prime-window-bp" => {
                        let flag = tokens[idx].clone();
                        let raw = parse_option_path(tokens, &mut idx, &flag, command_name)?;
                        policy.three_prime_window_bp = parse_usize_option_value(&raw, &flag)?;
                    }
                    "--min-total-mismatches-to-unintended-target" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--min-total-mismatches-to-unintended-target",
                            command_name,
                        )?;
                        policy.min_total_mismatches_to_unintended_target =
                            parse_usize_option_value(
                                &raw,
                                "--min-total-mismatches-to-unintended-target",
                            )?;
                    }
                    "--allow-same-gene-splice-variants" => {
                        policy.allow_same_gene_splice_variants = true;
                        idx += 1;
                    }
                    "--max-hits-per-primer" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--max-hits-per-primer",
                            command_name,
                        )?;
                        policy.max_hits_per_primer =
                            parse_usize_option_value(&raw, "--max-hits-per-primer")?;
                    }
                    "--avoid-known-variants" => {
                        policy.avoid_known_variants = true;
                        idx += 1;
                    }
                    "--avoid-rmsk-repeats" => {
                        policy.avoid_rmsk_repeats = true;
                        idx += 1;
                    }
                    "--avoid-low-complexity" => {
                        policy.avoid_low_complexity = true;
                        idx += 1;
                    }
                    "--catalog" | "--catalog-path" => {
                        let flag = tokens[idx].clone();
                        catalog_path =
                            Some(parse_option_path(tokens, &mut idx, &flag, command_name)?);
                    }
                    "--cache-dir" => {
                        cache_dir = Some(parse_option_path(
                            tokens,
                            &mut idx,
                            "--cache-dir",
                            command_name,
                        )?);
                    }
                    "--path" | "--output" if !plan_only => {
                        let flag = tokens[idx].clone();
                        path = Some(parse_option_path(tokens, &mut idx, &flag, command_name)?);
                    }
                    "--output-dir" if plan_only => {
                        output_dir = Some(parse_option_path(
                            tokens,
                            &mut idx,
                            "--output-dir",
                            command_name,
                        )?);
                    }
                    other => {
                        return Err(format!("Unknown option '{other}' for {command_name}"));
                    }
                }
            }
            let target_genome_id = target_genome_id
                .map(|value| value.trim().to_string())
                .filter(|value| !value.is_empty())
                .ok_or_else(|| format!("{command_name} requires --target-genome GENOME_ID"))?;
            if primer_report_id.is_some() && (forward_primer.is_some() || reverse_primer.is_some())
            {
                return Err(format!(
                    "{command_name} accepts either REPORT_ID or --forward/--reverse, not both"
                ));
            }
            if primer_report_id.is_none()
                && (forward_primer
                    .as_deref()
                    .unwrap_or_default()
                    .trim()
                    .is_empty()
                    || reverse_primer
                        .as_deref()
                        .unwrap_or_default()
                        .trim()
                        .is_empty())
            {
                return Err(format!(
                    "{command_name} without REPORT_ID requires --forward SEQ --reverse SEQ"
                ));
            }
            policy.specificity_target_genome_id = Some(target_genome_id.clone());
            if plan_only {
                let output_dir = output_dir
                    .map(|value| value.trim().to_string())
                    .filter(|value| !value.is_empty())
                    .ok_or_else(|| {
                        "primers specificity-plan requires --output-dir DIR".to_string()
                    })?;
                Ok(ShellCommand::PrimersSpecificityPlan {
                    primer_report_id,
                    pair_rank,
                    pair_index,
                    forward_primer,
                    reverse_primer,
                    target_genome_id,
                    policy,
                    catalog_path,
                    cache_dir,
                    output_dir,
                })
            } else {
                Ok(ShellCommand::PrimersSpecificity {
                    primer_report_id,
                    pair_rank,
                    pair_index,
                    forward_primer,
                    reverse_primer,
                    target_genome_id,
                    policy,
                    catalog_path,
                    cache_dir,
                    path,
                })
            }
        }
        "specificity-import" => {
            if tokens.len() < 3 {
                return Err(
                    "primers specificity-import requires HANDOFF.json [--path OUTPUT.json]"
                        .to_string(),
                );
            }
            let handoff_path = tokens[2].clone();
            let mut path: Option<String> = None;
            let mut idx = 3usize;
            while idx < tokens.len() {
                match tokens[idx].as_str() {
                    "--path" | "--output" => {
                        let flag = tokens[idx].clone();
                        path = Some(parse_option_path(
                            tokens,
                            &mut idx,
                            &flag,
                            "primers specificity-import",
                        )?);
                    }
                    other => {
                        return Err(format!(
                            "Unknown option '{other}' for primers specificity-import"
                        ));
                    }
                }
            }
            Ok(ShellCommand::PrimersSpecificityImport { handoff_path, path })
        }
        "specificity-alignment-html" => {
            if tokens.len() != 4 {
                return Err("primers specificity-alignment-html REPORT_ID OUTPUT.html".to_string());
            }
            Ok(ShellCommand::PrimersSpecificityAlignmentHtml {
                report_id: tokens[2].clone(),
                path: tokens[3].clone(),
            })
        }
        "transcript-assay-specificity-plan" => {
            const USAGE: &str = "primers transcript-assay-specificity-plan PANEL_REPORT_ID --target-genome GENOME_ID --output-dir DIR [--max-target-amplicon-bp N | --readiness-max-amplicon-bp N --exploratory-max-amplicon-bp N] [--report-detail compact|full] [--full-alignment disabled|best-effort|required] [--reviewed-off-target-allowlist JSON_ARRAY_OR_@FILE] [--min-primer-coverage-fraction F] [--max-3prime-mismatches N] [--three-prime-window-bp N] [--min-total-mismatches-to-unintended-target N] [--allow-same-gene-splice-variants] [--max-hits-per-primer N] [--avoid-known-variants] [--avoid-rmsk-repeats] [--avoid-low-complexity] [--catalog PATH] [--cache-dir DIR]";
            if tokens.len() < 3 {
                return Err(USAGE.to_string());
            }
            let panel_report_id = tokens[2].clone();
            let mut target_genome_id = None;
            let mut output_dir = None;
            let mut catalog_path = None;
            let mut cache_dir = None;
            let mut policy = PrimerSpecificityPolicy::default();
            policy.specificity_check = PrimerSpecificityCheckMode::RequirePass;
            let mut idx = 3usize;
            while idx < tokens.len() {
                match tokens[idx].as_str() {
                    "--target-genome" | "--target-genome-id" => {
                        let flag = tokens[idx].clone();
                        target_genome_id = Some(parse_option_path(
                            tokens,
                            &mut idx,
                            &flag,
                            "primers transcript-assay-specificity-plan",
                        )?);
                    }
                    "--output-dir" => {
                        output_dir = Some(parse_option_path(
                            tokens,
                            &mut idx,
                            "--output-dir",
                            "primers transcript-assay-specificity-plan",
                        )?);
                    }
                    "--max-target-amplicon-bp" | "--max-amplicon-bp" => {
                        let flag = tokens[idx].clone();
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            &flag,
                            "primers transcript-assay-specificity-plan",
                        )?;
                        let ceiling = parse_usize_option_value(&raw, &flag)?;
                        policy.max_target_amplicon_bp = ceiling;
                        policy.readiness_max_target_amplicon_bp = Some(ceiling);
                        policy.readiness_max_target_amplicon_bp_source =
                            PrimerSpecificityAmpliconCeilingSource::ExplicitOverride;
                    }
                    "--readiness-max-amplicon-bp" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--readiness-max-amplicon-bp",
                            "primers transcript-assay-specificity-plan",
                        )?;
                        policy.readiness_max_target_amplicon_bp = Some(parse_usize_option_value(
                            &raw,
                            "--readiness-max-amplicon-bp",
                        )?);
                        policy.readiness_max_target_amplicon_bp_source =
                            PrimerSpecificityAmpliconCeilingSource::ExplicitOverride;
                    }
                    "--exploratory-max-amplicon-bp" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--exploratory-max-amplicon-bp",
                            "primers transcript-assay-specificity-plan",
                        )?;
                        policy.max_target_amplicon_bp =
                            parse_usize_option_value(&raw, "--exploratory-max-amplicon-bp")?;
                    }
                    "--report-detail" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--report-detail",
                            "primers transcript-assay-specificity-plan",
                        )?;
                        policy.report_detail_mode =
                            parse_primer_specificity_report_detail_mode(&raw)?;
                    }
                    "--full-alignment" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--full-alignment",
                            "primers transcript-assay-specificity-plan",
                        )?;
                        policy.full_alignment.mode =
                            parse_primer_specificity_full_alignment_mode(&raw)?;
                    }
                    "--reviewed-off-target-allowlist" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--reviewed-off-target-allowlist",
                            "primers transcript-assay-specificity-plan",
                        )?;
                        let payload = parse_json_payload(&raw)?;
                        policy.reviewed_off_target_allowlist = serde_json::from_str::<
                            Vec<PrimerSpecificityReviewedOffTargetAllowance>,
                        >(&payload)
                        .map_err(|error| {
                            format!(
                                "Could not parse reviewed off-target allowlist JSON from '{raw}': {error}"
                            )
                        })?;
                    }
                    "--min-primer-coverage-fraction" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--min-primer-coverage-fraction",
                            "primers transcript-assay-specificity-plan",
                        )?;
                        policy.min_primer_coverage_fraction =
                            parse_f64_option_value(&raw, "--min-primer-coverage-fraction")?;
                    }
                    "--max-3prime-mismatches" | "--max-3-prime-mismatches" => {
                        let flag = tokens[idx].clone();
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            &flag,
                            "primers transcript-assay-specificity-plan",
                        )?;
                        policy.max_3prime_mismatches = parse_usize_option_value(&raw, &flag)?;
                    }
                    "--three-prime-window-bp" | "--3prime-window-bp" => {
                        let flag = tokens[idx].clone();
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            &flag,
                            "primers transcript-assay-specificity-plan",
                        )?;
                        policy.three_prime_window_bp = parse_usize_option_value(&raw, &flag)?;
                    }
                    "--min-total-mismatches-to-unintended-target" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--min-total-mismatches-to-unintended-target",
                            "primers transcript-assay-specificity-plan",
                        )?;
                        policy.min_total_mismatches_to_unintended_target =
                            parse_usize_option_value(
                                &raw,
                                "--min-total-mismatches-to-unintended-target",
                            )?;
                    }
                    "--allow-same-gene-splice-variants" => {
                        policy.allow_same_gene_splice_variants = true;
                        idx += 1;
                    }
                    "--max-hits-per-primer" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--max-hits-per-primer",
                            "primers transcript-assay-specificity-plan",
                        )?;
                        policy.max_hits_per_primer =
                            parse_usize_option_value(&raw, "--max-hits-per-primer")?;
                    }
                    "--avoid-known-variants" => {
                        policy.avoid_known_variants = true;
                        idx += 1;
                    }
                    "--avoid-rmsk-repeats" => {
                        policy.avoid_rmsk_repeats = true;
                        idx += 1;
                    }
                    "--avoid-low-complexity" => {
                        policy.avoid_low_complexity = true;
                        idx += 1;
                    }
                    "--catalog" | "--catalog-path" => {
                        let flag = tokens[idx].clone();
                        catalog_path = Some(parse_option_path(
                            tokens,
                            &mut idx,
                            &flag,
                            "primers transcript-assay-specificity-plan",
                        )?);
                    }
                    "--cache-dir" => {
                        cache_dir = Some(parse_option_path(
                            tokens,
                            &mut idx,
                            "--cache-dir",
                            "primers transcript-assay-specificity-plan",
                        )?);
                    }
                    other => {
                        return Err(format!(
                            "Unknown option '{other}' for primers transcript-assay-specificity-plan"
                        ));
                    }
                }
            }
            let target_genome_id = target_genome_id
                .filter(|value: &String| !value.trim().is_empty())
                .ok_or_else(|| format!("{USAGE}\n--target-genome is required"))?;
            let output_dir = output_dir
                .filter(|value: &String| !value.trim().is_empty())
                .ok_or_else(|| format!("{USAGE}\n--output-dir is required"))?;
            policy.specificity_target_genome_id = Some(target_genome_id.clone());
            Ok(ShellCommand::PrimersTranscriptAssaySpecificityPlan {
                panel_report_id,
                target_genome_id,
                policy,
                catalog_path,
                cache_dir,
                output_dir,
            })
        }
        "transcript-assay-specificity-finalize" => {
            if tokens.len() < 4 {
                return Err(
                    "primers transcript-assay-specificity-finalize HANDOFF.json EXECUTION_MANIFEST_JSON_OR_@FILE [--path OUTPUT.json]"
                        .to_string(),
                );
            }
            let handoff_path = tokens[2].clone();
            let execution_manifest_json = tokens[3].clone();
            let mut path = None;
            let mut idx = 4usize;
            while idx < tokens.len() {
                match tokens[idx].as_str() {
                    "--path" | "--output" => {
                        let flag = tokens[idx].clone();
                        path = Some(parse_option_path(
                            tokens,
                            &mut idx,
                            &flag,
                            "primers transcript-assay-specificity-finalize",
                        )?);
                    }
                    other => {
                        return Err(format!(
                            "Unknown option '{other}' for primers transcript-assay-specificity-finalize"
                        ));
                    }
                }
            }
            Ok(ShellCommand::PrimersTranscriptAssaySpecificityFinalize {
                handoff_path,
                execution_manifest_json,
                path,
            })
        }
        "transcript-assay-specificity-redesign" => {
            const USAGE: &str = "primers transcript-assay-specificity-redesign REQUEST_JSON_OR_@FILE [--path OUTPUT.json]";
            if tokens.len() < 3 {
                return Err(USAGE.to_string());
            }
            let request_json = tokens[2].clone();
            let mut path = None;
            let mut idx = 3usize;
            while idx < tokens.len() {
                match tokens[idx].as_str() {
                    "--path" | "--output" => {
                        let flag = tokens[idx].clone();
                        path = Some(parse_option_path(
                            tokens,
                            &mut idx,
                            &flag,
                            "primers transcript-assay-specificity-redesign",
                        )?);
                    }
                    other => {
                        return Err(format!(
                            "Unknown option '{other}' for primers transcript-assay-specificity-redesign"
                        ));
                    }
                }
            }
            Ok(ShellCommand::PrimersTranscriptAssaySpecificityRedesign { request_json, path })
        }
        "import-external-pairs" => {
            const USAGE: &str = "primers import-external-pairs INPUT.json|tsv SEQ_ID FEATURE_ID [--format auto|json|tsv] [--report-id ID] [--transcript-id ID] [--transcript-order transcript_id|genomic_first_exon|genomic_last_exon|antisense_first_exon] [--map-coordinate-mode cdna|genomic_aligned] [--min-amplicon-bp N] [--max-amplicon-bp N] [--max-mismatches N] [--require-3prime-exact-bases N] [--specificity-target-genome GENOME_ID] [--specificity-catalog PATH] [--specificity-cache-dir DIR] [--artifact-output-dir DIR] [--materialize-products] [--product-gel-ladder NAME] [--path OUTPUT.json]";
            if tokens.len() < 5 {
                return Err(USAGE.to_string());
            }
            let input_path = tokens[2].clone();
            let seq_id = tokens[3].clone();
            let feature_id = tokens[4].parse::<usize>().map_err(|error| {
                format!(
                    "Invalid feature id '{}' for primers import-external-pairs: {error}",
                    tokens[4]
                )
            })?;
            let mut input_format = None;
            let mut report_id = None;
            let mut transcript_id = None;
            let mut min_amplicon_bp = None;
            let mut max_amplicon_bp = None;
            let mut max_mismatches = None;
            let mut require_3prime_exact_bases = None;
            let mut transcript_order = None;
            let mut transcript_map_coordinate_mode = None;
            let mut specificity_target_genome_id = None;
            let mut specificity_catalog_path = None;
            let mut specificity_cache_dir = None;
            let mut artifact_output_dir = None;
            let mut materialize_products = false;
            let mut product_gel_ladders = vec![];
            let mut path = None;
            let mut idx = 5usize;
            while idx < tokens.len() {
                match tokens[idx].as_str() {
                    "--format" => {
                        let value = parse_option_path(
                            tokens,
                            &mut idx,
                            "--format",
                            "primers import-external-pairs",
                        )?
                        .to_ascii_lowercase();
                        if !matches!(value.as_str(), "auto" | "json" | "tsv") {
                            return Err(format!(
                                "Invalid --format '{value}' for primers import-external-pairs; expected auto, json, or tsv"
                            ));
                        }
                        input_format = Some(value);
                    }
                    "--report-id" => {
                        report_id = Some(parse_option_path(
                            tokens,
                            &mut idx,
                            "--report-id",
                            "primers import-external-pairs",
                        )?);
                    }
                    "--transcript-id" => {
                        transcript_id = Some(parse_option_path(
                            tokens,
                            &mut idx,
                            "--transcript-id",
                            "primers import-external-pairs",
                        )?);
                    }
                    "--min-amplicon-bp" => {
                        let value = parse_option_path(
                            tokens,
                            &mut idx,
                            "--min-amplicon-bp",
                            "primers import-external-pairs",
                        )?;
                        min_amplicon_bp =
                            Some(parse_usize_option_value(&value, "--min-amplicon-bp")?);
                    }
                    "--max-amplicon-bp" => {
                        let value = parse_option_path(
                            tokens,
                            &mut idx,
                            "--max-amplicon-bp",
                            "primers import-external-pairs",
                        )?;
                        max_amplicon_bp =
                            Some(parse_usize_option_value(&value, "--max-amplicon-bp")?);
                    }
                    "--max-mismatches" => {
                        let value = parse_option_path(
                            tokens,
                            &mut idx,
                            "--max-mismatches",
                            "primers import-external-pairs",
                        )?;
                        max_mismatches =
                            Some(parse_usize_option_value(&value, "--max-mismatches")?);
                    }
                    "--require-3prime-exact-bases" => {
                        let value = parse_option_path(
                            tokens,
                            &mut idx,
                            "--require-3prime-exact-bases",
                            "primers import-external-pairs",
                        )?;
                        require_3prime_exact_bases = Some(parse_usize_option_value(
                            &value,
                            "--require-3prime-exact-bases",
                        )?);
                    }
                    "--transcript-order" => {
                        let value = parse_option_path(
                            tokens,
                            &mut idx,
                            "--transcript-order",
                            "primers import-external-pairs",
                        )?;
                        transcript_order = Some(parse_cdna_assay_transcript_order(&value)?);
                    }
                    "--map-coordinate-mode" => {
                        let value = parse_option_path(
                            tokens,
                            &mut idx,
                            "--map-coordinate-mode",
                            "primers import-external-pairs",
                        )?;
                        transcript_map_coordinate_mode =
                            Some(parse_cdna_assay_transcript_map_coordinate_mode(&value)?);
                    }
                    "--specificity-target-genome" | "--target-genome" => {
                        let flag = tokens[idx].clone();
                        specificity_target_genome_id = Some(parse_option_path(
                            tokens,
                            &mut idx,
                            &flag,
                            "primers import-external-pairs",
                        )?);
                    }
                    "--specificity-catalog" => {
                        specificity_catalog_path = Some(parse_option_path(
                            tokens,
                            &mut idx,
                            "--specificity-catalog",
                            "primers import-external-pairs",
                        )?);
                    }
                    "--specificity-cache-dir" => {
                        specificity_cache_dir = Some(parse_option_path(
                            tokens,
                            &mut idx,
                            "--specificity-cache-dir",
                            "primers import-external-pairs",
                        )?);
                    }
                    "--artifact-output-dir" => {
                        artifact_output_dir = Some(parse_option_path(
                            tokens,
                            &mut idx,
                            "--artifact-output-dir",
                            "primers import-external-pairs",
                        )?);
                    }
                    "--materialize-products" => {
                        materialize_products = true;
                        idx += 1;
                    }
                    "--product-gel-ladder" => {
                        product_gel_ladders.push(parse_option_path(
                            tokens,
                            &mut idx,
                            "--product-gel-ladder",
                            "primers import-external-pairs",
                        )?);
                    }
                    "--path" | "--output" => {
                        let flag = tokens[idx].clone();
                        path = Some(parse_option_path(
                            tokens,
                            &mut idx,
                            &flag,
                            "primers import-external-pairs",
                        )?);
                    }
                    other => {
                        return Err(format!(
                            "Unknown option '{other}' for primers import-external-pairs"
                        ));
                    }
                }
            }
            if (specificity_catalog_path.is_some() || specificity_cache_dir.is_some())
                && specificity_target_genome_id.is_none()
            {
                return Err(
                    "primers import-external-pairs requires --specificity-target-genome when specificity catalog/cache options are supplied"
                        .to_string(),
                );
            }
            Ok(ShellCommand::PrimersImportExternalPairs {
                input_path,
                input_format,
                seq_id,
                feature_id,
                report_id,
                transcript_id,
                min_amplicon_bp,
                max_amplicon_bp,
                max_mismatches,
                require_3prime_exact_bases,
                transcript_order,
                transcript_map_coordinate_mode,
                specificity_target_genome_id,
                specificity_catalog_path,
                specificity_cache_dir,
                artifact_output_dir,
                materialize_products,
                product_gel_ladders,
                path,
            })
        }
        "screen-variants" => {
            const USAGE: &str = "primers screen-variants REQUEST_JSON_OR_@FILE [--path OUTPUT.json] [--evidence-dir DIR]";
            if tokens.len() < 3 {
                return Err(USAGE.to_string());
            }
            let request_json = tokens[2].clone();
            let mut path = None;
            let mut evidence_dir = None;
            let mut idx = 3usize;
            while idx < tokens.len() {
                match tokens[idx].as_str() {
                    "--path" | "--output" => {
                        let flag = tokens[idx].clone();
                        path = Some(parse_option_path(
                            tokens,
                            &mut idx,
                            &flag,
                            "primers screen-variants",
                        )?);
                    }
                    "--evidence-dir" => {
                        evidence_dir = Some(parse_option_path(
                            tokens,
                            &mut idx,
                            "--evidence-dir",
                            "primers screen-variants",
                        )?);
                    }
                    other => {
                        return Err(format!(
                            "Unknown option '{other}' for primers screen-variants\n       {USAGE}"
                        ));
                    }
                }
            }
            Ok(ShellCommand::PrimersScreenVariants {
                request_json,
                path,
                evidence_dir,
            })
        }
        "test-cdna-pcr" => {
            if tokens.len() < 4 {
                return Err(
                    "primers test-cdna-pcr requires SEQ_ID FEATURE_ID --forward SEQ --reverse SEQ [--transcript-id ID] [--transcript-order transcript_id|genomic_first_exon|genomic_last_exon|antisense_first_exon] [--map-coordinate-mode cdna|genomic_aligned] [--min-amplicon-bp N] [--max-amplicon-bp N] [--max-mismatches N] [--require-3prime-exact-bases N] [--path OUTPUT.json] [--svg OUTPUT.svg] [--materialize-products] [--product-output-prefix PREFIX] [--product-gel-svg OUTPUT.svg] [--product-gel-ladder NAME]"
                        .to_string(),
                );
            }
            let seq_id = tokens[2].clone();
            let feature_id = tokens[3].parse::<usize>().map_err(|e| {
                format!(
                    "Invalid feature id '{}' for primers test-cdna-pcr: {e}",
                    tokens[3]
                )
            })?;
            let mut idx = 4usize;
            let options =
                parse_cdna_assay_test_options(tokens, &mut idx, "primers test-cdna-pcr", false)?;
            Ok(ShellCommand::PrimersTestCdnaPcr {
                seq_id,
                feature_id,
                forward_primer: options.forward_primer.unwrap_or_default(),
                reverse_primer: options.reverse_primer.unwrap_or_default(),
                transcript_id: options.transcript_id,
                min_amplicon_bp: options.min_amplicon_bp,
                max_amplicon_bp: options.max_amplicon_bp,
                max_mismatches: options.max_mismatches,
                require_3prime_exact_bases: options.require_3prime_exact_bases,
                transcript_order: options.transcript_order,
                transcript_map_coordinate_mode: options.transcript_map_coordinate_mode,
                path: options.path,
                svg_path: options.svg_path,
                materialize_products: options.materialize_products,
                product_output_prefix: options.product_output_prefix,
                product_gel_svg_path: options.product_gel_svg_path,
                product_gel_ladders: (!options.product_gel_ladders.is_empty())
                    .then_some(options.product_gel_ladders),
            })
        }
        "test-cdna-qpcr" => {
            if tokens.len() < 4 {
                return Err(
                    "primers test-cdna-qpcr requires SEQ_ID FEATURE_ID --forward SEQ --reverse SEQ --probe SEQ [--transcript-id ID] [--transcript-order transcript_id|genomic_first_exon|genomic_last_exon|antisense_first_exon] [--map-coordinate-mode cdna|genomic_aligned] [--min-amplicon-bp N] [--max-amplicon-bp N] [--max-mismatches N] [--require-3prime-exact-bases N] [--path OUTPUT.json] [--svg OUTPUT.svg] [--materialize-products] [--product-output-prefix PREFIX] [--product-gel-svg OUTPUT.svg] [--product-gel-ladder NAME]"
                        .to_string(),
                );
            }
            let seq_id = tokens[2].clone();
            let feature_id = tokens[3].parse::<usize>().map_err(|e| {
                format!(
                    "Invalid feature id '{}' for primers test-cdna-qpcr: {e}",
                    tokens[3]
                )
            })?;
            let mut idx = 4usize;
            let options =
                parse_cdna_assay_test_options(tokens, &mut idx, "primers test-cdna-qpcr", true)?;
            Ok(ShellCommand::PrimersTestCdnaQpcr {
                seq_id,
                feature_id,
                forward_primer: options.forward_primer.unwrap_or_default(),
                reverse_primer: options.reverse_primer.unwrap_or_default(),
                probe: options.probe.unwrap_or_default(),
                transcript_id: options.transcript_id,
                min_amplicon_bp: options.min_amplicon_bp,
                max_amplicon_bp: options.max_amplicon_bp,
                max_mismatches: options.max_mismatches,
                require_3prime_exact_bases: options.require_3prime_exact_bases,
                transcript_order: options.transcript_order,
                transcript_map_coordinate_mode: options.transcript_map_coordinate_mode,
                path: options.path,
                svg_path: options.svg_path,
                materialize_products: options.materialize_products,
                product_output_prefix: options.product_output_prefix,
                product_gel_svg_path: options.product_gel_svg_path,
                product_gel_ladders: (!options.product_gel_ladders.is_empty())
                    .then_some(options.product_gel_ladders),
            })
        }
        "transcript-qpcr-panel" => {
            if tokens.len() < 5 {
                return Err(
                    "primers transcript-qpcr-panel requires SEQ_ID FEATURE_ID SHARED_QPCR_REPORT_ID [--path OUTPUT.json]"
                        .to_string(),
                );
            }
            let seq_id = tokens[2].clone();
            let feature_id = tokens[3].parse::<usize>().map_err(|e| {
                format!(
                    "Invalid feature id '{}' for primers transcript-qpcr-panel: {e}",
                    tokens[3]
                )
            })?;
            let shared_qpcr_report_id = tokens[4].clone();
            let mut path: Option<String> = None;
            let mut idx = 5usize;
            while idx < tokens.len() {
                match tokens[idx].as_str() {
                    "--path" => {
                        path = Some(parse_option_path(
                            tokens,
                            &mut idx,
                            "--path",
                            "primers transcript-qpcr-panel",
                        )?);
                    }
                    other => {
                        return Err(format!(
                            "Unknown option '{other}' for primers transcript-qpcr-panel"
                        ));
                    }
                }
            }
            Ok(ShellCommand::PrimersTranscriptQpcrPanel {
                seq_id,
                feature_id,
                shared_qpcr_report_id,
                path,
            })
        }
        "build-transcript-assay-cdna-similarity-map" => {
            const USAGE: &str = "primers build-transcript-assay-cdna-similarity-map REQUEST_JSON_OR_@FILE [--path OUTPUT.json]";
            if tokens.len() < 3 {
                return Err(USAGE.to_string());
            }
            let request_json = tokens[2].clone();
            let mut path = None;
            let mut idx = 3usize;
            while idx < tokens.len() {
                match tokens[idx].as_str() {
                    "--path" | "--output" => {
                        let flag = tokens[idx].clone();
                        path = Some(parse_option_path(
                            tokens,
                            &mut idx,
                            &flag,
                            "primers build-transcript-assay-cdna-similarity-map",
                        )?);
                    }
                    other => {
                        return Err(format!(
                            "Unknown option '{other}' for primers build-transcript-assay-cdna-similarity-map\n       {USAGE}"
                        ));
                    }
                }
            }
            Ok(ShellCommand::PrimersBuildTranscriptAssayCdnaSimilarityMap { request_json, path })
        }
        "design-group-target" => {
            const USAGE: &str = "primers design-group-target REQUEST_JSON_OR_@FILE [--path OUTPUT.json] [--backend auto|internal|primer3] [--primer3-exec PATH]";
            if tokens.len() < 3 {
                return Err(format!(
                    "primers design-group-target requires a request payload:\n       {USAGE}"
                ));
            }
            let request_json = tokens[2].clone();
            let context = "primers design-group-target";
            let mut path = None;
            let mut backend = None;
            let mut primer3_executable = None;
            let mut idx = 3usize;
            while idx < tokens.len() {
                match tokens[idx].as_str() {
                    "--path" => {
                        path = Some(parse_option_path(tokens, &mut idx, "--path", context)?);
                    }
                    "--backend" => {
                        let raw = parse_option_path(tokens, &mut idx, "--backend", context)?;
                        backend = Some(parse_primer_design_backend(&raw)?);
                    }
                    "--primer3-exec" | "--primer3-executable" => {
                        let flag = tokens[idx].clone();
                        primer3_executable =
                            Some(parse_option_path(tokens, &mut idx, &flag, context)?);
                    }
                    other => {
                        return Err(format!(
                            "Unknown option '{other}' for {context}\n       {USAGE}"
                        ));
                    }
                }
            }
            Ok(ShellCommand::PrimersDesignGroupTarget {
                request_json,
                path,
                backend,
                primer3_executable,
            })
        }
        "design-transcript-assay-panel" => {
            const USAGE: &str = "primers design-transcript-assay-panel SEQ_ID FEATURE_ID [--assay-kind endpoint-rt-pcr|sybr-qpcr|taqman-qpcr] [--cdna-synthesis oligo-dt|random-hexamers|gene-specific|mixed] [--objective pan-transcript|one-per-class|minimal-discrimination-panel|maximally-informative-panel|isoform-end-matrix] [--assay-tier routine-common-region-screen|isoform-discrimination|long-range-structure-discovery] [--coverage-policy require-all|best-effort] [--coverage-universe JSON_OR_@FILE] [--preferred-min-amplicon-bp N --preferred-max-amplicon-bp N] [--junctions JSON_OR_@FILE] [--junction-evidence PATH ...] [--junction-evidence-priority required|preferred] [--min-3prime-junction-overlap-bp N] [--min-5prime-junction-overlap-bp N] [--annotation-release TEXT] [--min-amplicon-bp N] [--max-amplicon-bp N] [--max-assays-per-class N] [--max-mismatches N] [--require-3prime-exact-bases N] [--oligo-dt-5prime-risk-threshold-bp N] [--specificity-check none|report-only|require-pass] [--specificity-target-genome ID] [--specificity-catalog PATH] [--specificity-cache-dir DIR] [--report-id ID] [--path OUTPUT.json] [--backend auto|internal|primer3] [--primer3-exec PATH]\n       primers design-transcript-assay-panel OPERATION_JSON_OR_@FILE [--backend auto|internal|primer3] [--primer3-exec PATH]";
            if tokens.len() < 3 {
                return Err(format!(
                    "primers design-transcript-assay-panel requires either:\n       {USAGE}"
                ));
            }
            let operation_operand = tokens[2].trim();
            if operation_operand.starts_with('@') || operation_operand.starts_with('{') {
                let operation_json = tokens[2].clone();
                let mut backend = None;
                let mut primer3_executable = None;
                let context = "primers design-transcript-assay-panel";
                let mut idx = 3usize;
                while idx < tokens.len() {
                    match tokens[idx].as_str() {
                        "--backend" => {
                            let raw = parse_option_path(tokens, &mut idx, "--backend", context)?;
                            backend = Some(parse_primer_design_backend(&raw)?);
                        }
                        "--primer3-exec" | "--primer3-executable" => {
                            let flag = tokens[idx].clone();
                            primer3_executable =
                                Some(parse_option_path(tokens, &mut idx, &flag, context)?);
                        }
                        other => {
                            return Err(format!(
                                "Unknown option '{other}' for the operation-JSON form of {context}"
                            ));
                        }
                    }
                }
                return Ok(ShellCommand::PrimersDesignTranscriptAssayPanelRequest {
                    operation_json,
                    backend,
                    primer3_executable,
                });
            }
            if tokens.len() < 4 {
                return Err(format!(
                    "primers design-transcript-assay-panel requires either:\n       {USAGE}"
                ));
            }
            let seq_id = tokens[2].clone();
            let feature_id = tokens[3].parse::<usize>().map_err(|e| {
                format!(
                    "Invalid feature id '{}' for primers design-transcript-assay-panel: {e}",
                    tokens[3]
                )
            })?;
            let mut assay_kind = TranscriptAssayKind::default();
            let mut cdna_synthesis = TranscriptAssayCdnaSynthesis::default();
            let mut objective = TranscriptAssayPanelObjective::default();
            let mut coverage_policy = TranscriptAssayCoveragePolicy::default();
            let mut coverage_universe = TranscriptAssayCoverageUniverse::default();
            let mut assay_tier = TranscriptAssayUseTier::default();
            let mut preferred_min_amplicon_bp = None;
            let mut preferred_max_amplicon_bp = None;
            let mut min_amplicon_bp = None;
            let mut max_amplicon_bp = None;
            let mut max_assays_per_class = None;
            let mut max_mismatches = None;
            let mut require_3prime_exact_bases = None;
            let mut oligo_dt_5prime_risk_threshold_bp = None;
            let mut junctions_json = None;
            let mut junction_evidence_paths = vec![];
            let mut junction_evidence_priority = TranscriptAssayJunctionPriority::default();
            let mut min_3prime_junction_overlap_bp = None;
            let mut min_5prime_junction_overlap_bp = None;
            let mut annotation_release = None;
            let mut specificity_check = None;
            let mut specificity_target_genome_id = None;
            let mut specificity_catalog_path = None;
            let mut specificity_cache_dir = None;
            let mut report_id = None;
            let mut path = None;
            let mut backend = None;
            let mut primer3_executable = None;
            let context = "primers design-transcript-assay-panel";
            let mut idx = 4usize;
            while idx < tokens.len() {
                match tokens[idx].as_str() {
                    "--assay-kind" | "--mode" => {
                        let flag = tokens[idx].clone();
                        let raw = parse_option_path(tokens, &mut idx, &flag, context)?;
                        assay_kind = parse_transcript_assay_kind(&raw)?;
                    }
                    "--cdna-synthesis" => {
                        let raw = parse_option_path(tokens, &mut idx, "--cdna-synthesis", context)?;
                        cdna_synthesis = parse_transcript_assay_cdna_synthesis(&raw)?;
                    }
                    "--objective" => {
                        let raw = parse_option_path(tokens, &mut idx, "--objective", context)?;
                        objective = parse_transcript_assay_panel_objective(&raw)?;
                    }
                    "--coverage-policy" => {
                        let raw =
                            parse_option_path(tokens, &mut idx, "--coverage-policy", context)?;
                        coverage_policy = parse_transcript_assay_coverage_policy(&raw)?;
                    }
                    "--coverage-universe" => {
                        let raw =
                            parse_option_path(tokens, &mut idx, "--coverage-universe", context)?;
                        let payload = parse_json_payload(&raw)?;
                        coverage_universe = serde_json::from_str(&payload).map_err(|error| {
                            format!(
                                "Could not parse transcript coverage-universe JSON from '{}': {error}",
                                raw
                            )
                        })?;
                    }
                    "--assay-tier" | "--use-tier" => {
                        let flag = tokens[idx].clone();
                        let raw = parse_option_path(tokens, &mut idx, &flag, context)?;
                        assay_tier = parse_transcript_assay_use_tier(&raw)?;
                    }
                    "--preferred-min-amplicon-bp" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--preferred-min-amplicon-bp",
                            context,
                        )?;
                        preferred_min_amplicon_bp = Some(parse_usize_option_value(
                            &raw,
                            "--preferred-min-amplicon-bp",
                        )?);
                    }
                    "--preferred-max-amplicon-bp" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--preferred-max-amplicon-bp",
                            context,
                        )?;
                        preferred_max_amplicon_bp = Some(parse_usize_option_value(
                            &raw,
                            "--preferred-max-amplicon-bp",
                        )?);
                    }
                    "--min-amplicon-bp" => {
                        let raw =
                            parse_option_path(tokens, &mut idx, "--min-amplicon-bp", context)?;
                        min_amplicon_bp =
                            Some(parse_usize_option_value(&raw, "--min-amplicon-bp")?);
                    }
                    "--max-amplicon-bp" => {
                        let raw =
                            parse_option_path(tokens, &mut idx, "--max-amplicon-bp", context)?;
                        max_amplicon_bp =
                            Some(parse_usize_option_value(&raw, "--max-amplicon-bp")?);
                    }
                    "--max-assays-per-class" => {
                        let raw =
                            parse_option_path(tokens, &mut idx, "--max-assays-per-class", context)?;
                        max_assays_per_class =
                            Some(parse_usize_option_value(&raw, "--max-assays-per-class")?);
                    }
                    "--max-mismatches" => {
                        let raw = parse_option_path(tokens, &mut idx, "--max-mismatches", context)?;
                        max_mismatches = Some(parse_usize_option_value(&raw, "--max-mismatches")?);
                    }
                    "--require-3prime-exact-bases" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--require-3prime-exact-bases",
                            context,
                        )?;
                        require_3prime_exact_bases = Some(parse_usize_option_value(
                            &raw,
                            "--require-3prime-exact-bases",
                        )?);
                    }
                    "--oligo-dt-5prime-risk-threshold-bp" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--oligo-dt-5prime-risk-threshold-bp",
                            context,
                        )?;
                        oligo_dt_5prime_risk_threshold_bp = Some(parse_usize_option_value(
                            &raw,
                            "--oligo-dt-5prime-risk-threshold-bp",
                        )?);
                    }
                    "--junctions" => {
                        junctions_json =
                            Some(parse_option_path(tokens, &mut idx, "--junctions", context)?);
                    }
                    "--junction-evidence" => {
                        junction_evidence_paths.push(parse_option_path(
                            tokens,
                            &mut idx,
                            "--junction-evidence",
                            context,
                        )?);
                    }
                    "--junction-evidence-priority" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--junction-evidence-priority",
                            context,
                        )?;
                        junction_evidence_priority =
                            parse_transcript_assay_junction_priority(&raw)?;
                    }
                    "--min-3prime-junction-overlap-bp" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--min-3prime-junction-overlap-bp",
                            context,
                        )?;
                        min_3prime_junction_overlap_bp = Some(parse_usize_option_value(
                            &raw,
                            "--min-3prime-junction-overlap-bp",
                        )?);
                    }
                    "--min-5prime-junction-overlap-bp" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--min-5prime-junction-overlap-bp",
                            context,
                        )?;
                        min_5prime_junction_overlap_bp = Some(parse_usize_option_value(
                            &raw,
                            "--min-5prime-junction-overlap-bp",
                        )?);
                    }
                    "--annotation-release" => {
                        annotation_release = Some(parse_option_path(
                            tokens,
                            &mut idx,
                            "--annotation-release",
                            context,
                        )?);
                    }
                    "--specificity-check" => {
                        let raw =
                            parse_option_path(tokens, &mut idx, "--specificity-check", context)?;
                        specificity_check = Some(parse_primer_specificity_check_mode(&raw)?);
                    }
                    "--specificity-target-genome" => {
                        specificity_target_genome_id = Some(parse_option_path(
                            tokens,
                            &mut idx,
                            "--specificity-target-genome",
                            context,
                        )?);
                    }
                    "--specificity-catalog" => {
                        specificity_catalog_path = Some(parse_option_path(
                            tokens,
                            &mut idx,
                            "--specificity-catalog",
                            context,
                        )?);
                    }
                    "--specificity-cache-dir" => {
                        specificity_cache_dir = Some(parse_option_path(
                            tokens,
                            &mut idx,
                            "--specificity-cache-dir",
                            context,
                        )?);
                    }
                    "--report-id" => {
                        report_id =
                            Some(parse_option_path(tokens, &mut idx, "--report-id", context)?);
                    }
                    "--path" => {
                        path = Some(parse_option_path(tokens, &mut idx, "--path", context)?);
                    }
                    "--backend" => {
                        let raw = parse_option_path(tokens, &mut idx, "--backend", context)?;
                        backend = Some(parse_primer_design_backend(&raw)?);
                    }
                    "--primer3-exec" | "--primer3-executable" => {
                        let flag = tokens[idx].clone();
                        primer3_executable =
                            Some(parse_option_path(tokens, &mut idx, &flag, context)?);
                    }
                    other => {
                        return Err(format!("Unknown option '{other}' for {context}"));
                    }
                }
            }
            let specificity_requested = specificity_check.is_some()
                || specificity_target_genome_id.is_some()
                || specificity_catalog_path.is_some()
                || specificity_cache_dir.is_some();
            let specificity = if specificity_requested {
                let check = specificity_check.unwrap_or(PrimerSpecificityCheckMode::ReportOnly);
                if check != PrimerSpecificityCheckMode::None
                    && specificity_target_genome_id
                        .as_deref()
                        .map(str::trim)
                        .filter(|value| !value.is_empty())
                        .is_none()
                {
                    return Err(format!(
                        "{context} requires --specificity-target-genome ID when --specificity-check is report-only or require-pass"
                    ));
                }
                Some(TranscriptAssaySpecificityRequest {
                    policy: PrimerSpecificityPolicy {
                        specificity_check: check,
                        specificity_target_genome_id,
                        ..PrimerSpecificityPolicy::default()
                    },
                    catalog_path: specificity_catalog_path,
                    cache_dir: specificity_cache_dir,
                })
            } else {
                None
            };
            let practicality = match (preferred_min_amplicon_bp, preferred_max_amplicon_bp) {
                (Some(min_bp), Some(max_bp)) => Some(TranscriptAssayPracticalityPolicy {
                    preferred_amplicon_bp: Some(TranscriptAssayAmpliconRange { min_bp, max_bp }),
                    allowed_amplicon_bp: None,
                }),
                (None, None) => None,
                _ => {
                    return Err(format!(
                        "{context} requires --preferred-min-amplicon-bp and --preferred-max-amplicon-bp together"
                    ));
                }
            };
            Ok(ShellCommand::PrimersDesignTranscriptAssayPanel {
                seq_id,
                feature_id,
                assay_kind,
                cdna_synthesis,
                objective,
                coverage_policy,
                coverage_universe,
                assay_tier,
                practicality,
                min_amplicon_bp,
                max_amplicon_bp,
                max_assays_per_class,
                max_mismatches,
                require_3prime_exact_bases,
                oligo_dt_5prime_risk_threshold_bp,
                junctions_json,
                junction_evidence_paths,
                junction_evidence_priority,
                min_3prime_junction_overlap_bp,
                min_5prime_junction_overlap_bp,
                annotation_release,
                specificity,
                report_id,
                path,
                backend,
                primer3_executable,
            })
        }
        "inspect-transcript-assay-feasibility" => {
            const USAGE: &str = "primers inspect-transcript-assay-feasibility OPERATION_JSON_OR_@FILE [--path OUTPUT.json]";
            if tokens.len() < 3 {
                return Err(format!(
                    "primers inspect-transcript-assay-feasibility requires an exact DesignTranscriptAssayPanel operation:\n       {USAGE}"
                ));
            }
            let operation_json = tokens[2].clone();
            let mut path = None;
            let mut idx = 3usize;
            while idx < tokens.len() {
                match tokens[idx].as_str() {
                    "--path" => {
                        path = Some(parse_option_path(
                            tokens,
                            &mut idx,
                            "--path",
                            "primers inspect-transcript-assay-feasibility",
                        )?);
                    }
                    other => {
                        return Err(format!(
                            "Unknown option '{other}' for primers inspect-transcript-assay-feasibility"
                        ));
                    }
                }
            }
            Ok(ShellCommand::PrimersInspectTranscriptAssayFeasibility {
                operation_json,
                path,
            })
        }
        "test-cdna-qpcr-fasta" | "screen-cdna-qpcr" => {
            if tokens.len() < 3 {
                return Err(
                    "primers test-cdna-qpcr-fasta requires CDNA_FASTA[.gz] [CDNA_FASTA[.gz] ...] --forward SEQ --reverse SEQ --probe SEQ [--transcript-id ID] [--min-amplicon-bp N] [--max-amplicon-bp N] [--max-mismatches N] [--require-3prime-exact-bases N] [--path OUTPUT.json] [--svg OUTPUT.svg]"
                        .to_string(),
                );
            }
            let mut idx = 2usize;
            let mut cdna_fasta_paths = Vec::<String>::new();
            while idx < tokens.len() && !tokens[idx].starts_with("--") {
                let path = tokens[idx].trim();
                if !path.is_empty() {
                    cdna_fasta_paths.push(path.to_string());
                }
                idx += 1;
            }
            if cdna_fasta_paths.is_empty() {
                return Err(
                    "primers test-cdna-qpcr-fasta requires at least one CDNA_FASTA path before options"
                        .to_string(),
                );
            }
            let options = parse_cdna_assay_test_options(
                tokens,
                &mut idx,
                "primers test-cdna-qpcr-fasta",
                true,
            )?;
            if options.transcript_order.is_some() {
                return Err(
                    "--transcript-order is only supported for transcript-derived cDNA PCR/qPCR tests"
                        .to_string(),
                );
            }
            if options.transcript_map_coordinate_mode
                == Some(CdnaAssayTranscriptMapCoordinateMode::GenomicAligned)
            {
                return Err(
                    "--map-coordinate-mode genomic_aligned is only supported for transcript-derived cDNA PCR/qPCR tests"
                        .to_string(),
                );
            }
            Ok(ShellCommand::PrimersTestCdnaQpcrFasta {
                cdna_fasta_paths,
                forward_primer: options.forward_primer.unwrap_or_default(),
                reverse_primer: options.reverse_primer.unwrap_or_default(),
                probe: options.probe.unwrap_or_default(),
                transcript_id: options.transcript_id,
                min_amplicon_bp: options.min_amplicon_bp,
                max_amplicon_bp: options.max_amplicon_bp,
                max_mismatches: options.max_mismatches,
                require_3prime_exact_bases: options.require_3prime_exact_bases,
                path: options.path,
                svg_path: options.svg_path,
            })
        }
        "prepare-restriction-cloning" => {
            if tokens.len() != 3 {
                return Err(
                    "primers prepare-restriction-cloning requires REQUEST_JSON_OR_@FILE"
                        .to_string(),
                );
            }
            Ok(ShellCommand::PrimersPrepareRestrictionCloning {
                request_json: tokens[2].clone(),
            })
        }
        "seed-restriction-cloning-handoff" => {
            if tokens.len() < 4 {
                return Err(
                    "primers seed-restriction-cloning-handoff requires PRIMER_REPORT_ID VECTOR_SEQ_ID [--pair-rank N] [--mode single_site|directed_pair] [--forward-enzyme NAME] [--reverse-enzyme NAME] [--forward-leader SEQ] [--reverse-leader SEQ]"
                        .to_string(),
                );
            }
            let primer_report_id = tokens[2].clone();
            let destination_vector_seq_id = tokens[3].clone();
            let mut pair_rank_1based = 1usize;
            let mut mode = RestrictionCloningPcrHandoffMode::SingleSite;
            let mut forward_enzyme: Option<String> = None;
            let mut reverse_enzyme: Option<String> = None;
            let mut forward_leader_5prime: Option<String> = None;
            let mut reverse_leader_5prime: Option<String> = None;
            let mut idx = 4usize;
            while idx < tokens.len() {
                match tokens[idx].as_str() {
                    "--pair-rank" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--pair-rank",
                            "primers seed-restriction-cloning-handoff",
                        )?;
                        pair_rank_1based = raw
                            .parse::<usize>()
                            .map_err(|e| format!("Invalid --pair-rank value '{raw}': {e}"))?;
                        if pair_rank_1based == 0 {
                            return Err("--pair-rank must be >= 1".to_string());
                        }
                    }
                    "--mode" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--mode",
                            "primers seed-restriction-cloning-handoff",
                        )?;
                        mode = parse_restriction_cloning_handoff_mode(&raw)?;
                    }
                    "--forward-enzyme" => {
                        forward_enzyme = Some(parse_option_path(
                            tokens,
                            &mut idx,
                            "--forward-enzyme",
                            "primers seed-restriction-cloning-handoff",
                        )?);
                    }
                    "--reverse-enzyme" => {
                        reverse_enzyme = Some(parse_option_path(
                            tokens,
                            &mut idx,
                            "--reverse-enzyme",
                            "primers seed-restriction-cloning-handoff",
                        )?);
                    }
                    "--forward-leader" => {
                        forward_leader_5prime = Some(parse_option_path(
                            tokens,
                            &mut idx,
                            "--forward-leader",
                            "primers seed-restriction-cloning-handoff",
                        )?);
                    }
                    "--reverse-leader" => {
                        reverse_leader_5prime = Some(parse_option_path(
                            tokens,
                            &mut idx,
                            "--reverse-leader",
                            "primers seed-restriction-cloning-handoff",
                        )?);
                    }
                    other => {
                        return Err(format!(
                            "Unknown option '{other}' for primers seed-restriction-cloning-handoff"
                        ));
                    }
                }
            }
            Ok(ShellCommand::PrimersSeedRestrictionCloningHandoff {
                primer_report_id,
                destination_vector_seq_id,
                pair_rank_1based,
                mode,
                forward_enzyme,
                reverse_enzyme,
                forward_leader_5prime,
                reverse_leader_5prime,
            })
        }
        "restriction-cloning-vector-suggestions" => {
            if tokens.len() != 3 {
                return Err(
                    "primers restriction-cloning-vector-suggestions requires SEQ_ID".to_string(),
                );
            }
            Ok(ShellCommand::PrimersRestrictionCloningVectorSuggestions {
                seq_id: tokens[2].clone(),
            })
        }
        "list-restriction-cloning-handoffs" => {
            if tokens.len() != 2 {
                return Err(
                    "primers list-restriction-cloning-handoffs takes no extra arguments"
                        .to_string(),
                );
            }
            Ok(ShellCommand::PrimersListRestrictionCloningHandoffs)
        }
        "show-restriction-cloning-handoff" => {
            if tokens.len() != 3 {
                return Err(
                    "primers show-restriction-cloning-handoff requires REPORT_ID".to_string(),
                );
            }
            Ok(ShellCommand::PrimersShowRestrictionCloningHandoff {
                report_id: tokens[2].clone(),
            })
        }
        "export-restriction-cloning-handoff" => {
            if tokens.len() != 4 {
                return Err(
                    "primers export-restriction-cloning-handoff requires REPORT_ID OUTPUT.json"
                        .to_string(),
                );
            }
            Ok(ShellCommand::PrimersExportRestrictionCloningHandoff {
                report_id: tokens[2].clone(),
                path: tokens[3].clone(),
            })
        }
        "preflight" => {
            let mut backend: Option<PrimerDesignBackend> = None;
            let mut primer3_executable: Option<String> = None;
            let mut idx = 2usize;
            while idx < tokens.len() {
                match tokens[idx].as_str() {
                    "--backend" => {
                        let raw =
                            parse_option_path(tokens, &mut idx, "--backend", "primers preflight")?;
                        backend = Some(parse_primer_design_backend(&raw)?);
                    }
                    "--primer3-exec" | "--primer3-executable" => {
                        let flag = tokens[idx].clone();
                        primer3_executable = Some(parse_option_path(
                            tokens,
                            &mut idx,
                            &flag,
                            "primers preflight",
                        )?);
                    }
                    other => {
                        return Err(format!("Unknown option '{other}' for primers preflight"));
                    }
                }
            }
            Ok(ShellCommand::PrimersPreflight {
                backend,
                primer3_executable,
            })
        }
        "seed-from-feature" => {
            if tokens.len() != 4 {
                return Err("primers seed-from-feature requires SEQ_ID FEATURE_ID".to_string());
            }
            let seq_id = tokens[2].clone();
            let feature_id = tokens[3].parse::<usize>().map_err(|e| {
                format!(
                    "Invalid feature id '{}' for primers seed-from-feature: {e}",
                    tokens[3]
                )
            })?;
            Ok(ShellCommand::PrimersSeedFromFeature { seq_id, feature_id })
        }
        "seed-from-splicing" => {
            if tokens.len() != 4 {
                return Err("primers seed-from-splicing requires SEQ_ID FEATURE_ID".to_string());
            }
            let seq_id = tokens[2].clone();
            let feature_id = tokens[3].parse::<usize>().map_err(|e| {
                format!(
                    "Invalid feature id '{}' for primers seed-from-splicing: {e}",
                    tokens[3]
                )
            })?;
            Ok(ShellCommand::PrimersSeedFromSplicing { seq_id, feature_id })
        }
        "seed-qpcr-from-feature" => {
            if tokens.len() != 4 {
                return Err("primers seed-qpcr-from-feature requires SEQ_ID FEATURE_ID".to_string());
            }
            let seq_id = tokens[2].clone();
            let feature_id = tokens[3].parse::<usize>().map_err(|e| {
                format!(
                    "Invalid feature id '{}' for primers seed-qpcr-from-feature: {e}",
                    tokens[3]
                )
            })?;
            Ok(ShellCommand::PrimersSeedQpcrFromFeature { seq_id, feature_id })
        }
        "seed-qpcr-from-splicing" => {
            if tokens.len() < 4 {
                return Err(
                    "primers seed-qpcr-from-splicing requires SEQ_ID FEATURE_ID [--mode shared_gene|distinguish_transcript] [--transcript-id ID] [--specificity-evidence junction_only|unique_exon_or_chain|either_prefer_junction]"
                        .to_string()
                );
            }
            let seq_id = tokens[2].clone();
            let feature_id = tokens[3].parse::<usize>().map_err(|e| {
                format!(
                    "Invalid feature id '{}' for primers seed-qpcr-from-splicing: {e}",
                    tokens[3]
                )
            })?;
            let mut mode = QpcrTranscriptTargetingMode::SharedGene;
            let mut transcript_id: Option<String> = None;
            let mut specificity_evidence: Option<QpcrTranscriptSpecificityEvidence> = None;
            let mut idx = 4usize;
            while idx < tokens.len() {
                match tokens[idx].as_str() {
                    "--mode" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--mode",
                            "primers seed-qpcr-from-splicing",
                        )?;
                        mode = parse_qpcr_transcript_targeting_mode(&raw)?;
                    }
                    "--specificity-evidence" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--specificity-evidence",
                            "primers seed-qpcr-from-splicing",
                        )?;
                        specificity_evidence =
                            Some(parse_qpcr_transcript_specificity_evidence(&raw)?);
                    }
                    "--transcript-id" => {
                        transcript_id = Some(parse_option_path(
                            tokens,
                            &mut idx,
                            "--transcript-id",
                            "primers seed-qpcr-from-splicing",
                        )?);
                    }
                    other => {
                        return Err(format!(
                            "Unknown option '{other}' for primers seed-qpcr-from-splicing"
                        ));
                    }
                }
            }
            if mode == QpcrTranscriptTargetingMode::DistinguishTranscript
                && transcript_id
                    .as_deref()
                    .unwrap_or_default()
                    .trim()
                    .is_empty()
            {
                return Err(
                    "primers seed-qpcr-from-splicing --mode distinguish_transcript requires --transcript-id ID"
                        .to_string(),
                );
            }
            if mode == QpcrTranscriptTargetingMode::SharedGene && transcript_id.is_some() {
                return Err(
                    "primers seed-qpcr-from-splicing --transcript-id can only be used with --mode distinguish_transcript"
                        .to_string(),
                );
            }
            if mode == QpcrTranscriptTargetingMode::SharedGene && specificity_evidence.is_some() {
                return Err(
                    "primers seed-qpcr-from-splicing --specificity-evidence can only be used with --mode distinguish_transcript"
                        .to_string(),
                );
            }
            Ok(ShellCommand::PrimersSeedQpcrFromSplicing {
                seq_id,
                feature_id,
                mode,
                transcript_id,
                specificity_evidence,
            })
        }
        "list-reports" => {
            if tokens.len() != 2 {
                return Err("primers list-reports takes no options".to_string());
            }
            Ok(ShellCommand::PrimersListReports)
        }
        "show-report" => {
            if tokens.len() != 3 {
                return Err("primers show-report requires REPORT_ID".to_string());
            }
            Ok(ShellCommand::PrimersShowReport {
                report_id: tokens[2].clone(),
            })
        }
        "export-report" => {
            if tokens.len() != 4 {
                return Err("primers export-report requires REPORT_ID OUTPUT.json".to_string());
            }
            Ok(ShellCommand::PrimersExportReport {
                report_id: tokens[2].clone(),
                path: tokens[3].clone(),
            })
        }
        "list-qpcr-reports" => {
            if tokens.len() != 2 {
                return Err("primers list-qpcr-reports takes no options".to_string());
            }
            Ok(ShellCommand::PrimersListQpcrReports)
        }
        "show-qpcr-report" => {
            if tokens.len() != 3 {
                return Err("primers show-qpcr-report requires REPORT_ID".to_string());
            }
            Ok(ShellCommand::PrimersShowQpcrReport {
                report_id: tokens[2].clone(),
            })
        }
        "export-qpcr-report" => {
            if tokens.len() != 4 {
                return Err("primers export-qpcr-report requires REPORT_ID OUTPUT.json".to_string());
            }
            Ok(ShellCommand::PrimersExportQpcrReport {
                report_id: tokens[2].clone(),
                path: tokens[3].clone(),
            })
        }
        "list-transcript-assay-panels" => {
            if tokens.len() != 2 {
                return Err("primers list-transcript-assay-panels takes no options".to_string());
            }
            Ok(ShellCommand::PrimersListTranscriptAssayPanels)
        }
        "show-transcript-assay-panel" => {
            if tokens.len() != 3 {
                return Err("primers show-transcript-assay-panel requires REPORT_ID".to_string());
            }
            Ok(ShellCommand::PrimersShowTranscriptAssayPanel {
                report_id: tokens[2].clone(),
            })
        }
        "export-transcript-assay-panel" => {
            if tokens.len() != 4 {
                return Err(
                    "primers export-transcript-assay-panel requires REPORT_ID OUTPUT.json"
                        .to_string(),
                );
            }
            Ok(ShellCommand::PrimersExportTranscriptAssayPanel {
                report_id: tokens[2].clone(),
                path: tokens[3].clone(),
            })
        }
        "list-transcript-assay-fallbacks" => {
            if tokens.len() != 2 {
                return Err("primers list-transcript-assay-fallbacks takes no options".to_string());
            }
            Ok(ShellCommand::PrimersListTranscriptAssayFallbacks)
        }
        "show-transcript-assay-fallback" => {
            if tokens.len() != 3 {
                return Err(
                    "primers show-transcript-assay-fallback requires EXECUTION_ID".to_string(),
                );
            }
            Ok(ShellCommand::PrimersShowTranscriptAssayFallback {
                execution_id: tokens[2].clone(),
            })
        }
        "export-transcript-assay-fallback" => {
            if tokens.len() != 4 {
                return Err(
                    "primers export-transcript-assay-fallback requires EXECUTION_ID OUTPUT.json"
                        .to_string(),
                );
            }
            Ok(ShellCommand::PrimersExportTranscriptAssayFallback {
                execution_id: tokens[2].clone(),
                path: tokens[3].clone(),
            })
        }
        "plan-gene-isoform-study" => {
            const USAGE: &str = "primers plan-gene-isoform-study REQUEST_JSON_OR_@FILE [--normalize-only] [--normalized-request OUTPUT.json] [--path PLAN.json] [--workflow WORKFLOW.json]";
            if tokens.len() < 3 {
                return Err(format!(
                    "primers plan-gene-isoform-study requires:\n       {USAGE}"
                ));
            }
            let request_json = tokens[2].clone();
            let mut normalize_only = false;
            let mut normalized_request_path = None;
            let mut path = None;
            let mut workflow_path = None;
            let context = "primers plan-gene-isoform-study";
            let mut idx = 3usize;
            while idx < tokens.len() {
                match tokens[idx].as_str() {
                    "--normalize-only" => {
                        normalize_only = true;
                        idx += 1;
                    }
                    "--normalized-request" => {
                        normalized_request_path = Some(parse_option_path(
                            tokens,
                            &mut idx,
                            "--normalized-request",
                            context,
                        )?);
                    }
                    "--path" | "--output" => {
                        let flag = tokens[idx].clone();
                        path = Some(parse_option_path(tokens, &mut idx, &flag, context)?);
                    }
                    "--workflow" => {
                        workflow_path =
                            Some(parse_option_path(tokens, &mut idx, "--workflow", context)?);
                    }
                    other => {
                        return Err(format!(
                            "Unknown option '{other}' for {context}\n       {USAGE}"
                        ));
                    }
                }
            }
            if normalize_only && (path.is_some() || workflow_path.is_some()) {
                return Err(
                    "--normalize-only cannot be combined with --path or --workflow; use --normalized-request to save the approval input"
                        .to_string(),
                );
            }
            Ok(ShellCommand::PrimersPlanGeneIsoformAssayStudy {
                request_json,
                normalize_only,
                normalized_request_path,
                path,
                workflow_path,
            })
        }
        "execute-gene-isoform-study-workflow" => {
            const USAGE: &str = "primers execute-gene-isoform-study-workflow PLAN_JSON_OR_@FILE WORKFLOW_JSON_OR_@FILE";
            if tokens.len() != 4 {
                return Err(format!(
                    "primers execute-gene-isoform-study-workflow requires:\n       {USAGE}"
                ));
            }
            Ok(ShellCommand::PrimersExecuteGeneIsoformAssayStudyWorkflow {
                plan_json: tokens[2].clone(),
                workflow_json: tokens[3].clone(),
            })
        }
        "compose-gene-isoform-study-workflow-batch" => {
            const USAGE: &str =
                "primers compose-gene-isoform-study-workflow-batch REQUEST_JSON_OR_@FILE";
            if tokens.len() != 3 {
                return Err(format!(
                    "primers compose-gene-isoform-study-workflow-batch requires:\n       {USAGE}"
                ));
            }
            Ok(
                ShellCommand::PrimersComposeGeneIsoformAssayStudyWorkflowBatch {
                    request_json: tokens[2].clone(),
                },
            )
        }
        "inspect-gene-isoform-study-reuse" => {
            const USAGE: &str = "primers inspect-gene-isoform-study-reuse BATCH_JSON_OR_@FILE --checkpoint-dir DIR [--path OUTPUT.json]";
            if tokens.len() < 5 {
                return Err(format!(
                    "primers inspect-gene-isoform-study-reuse requires:\n       {USAGE}"
                ));
            }
            let batch_json = tokens[2].clone();
            let context = "primers inspect-gene-isoform-study-reuse";
            let mut checkpoint_dir = None;
            let mut path = None;
            let mut idx = 3usize;
            while idx < tokens.len() {
                match tokens[idx].as_str() {
                    "--checkpoint-dir" => {
                        checkpoint_dir = Some(parse_option_path(
                            tokens,
                            &mut idx,
                            "--checkpoint-dir",
                            context,
                        )?);
                    }
                    "--path" | "--output" => {
                        let flag = tokens[idx].clone();
                        path = Some(parse_option_path(tokens, &mut idx, &flag, context)?);
                    }
                    other => {
                        return Err(format!(
                            "Unknown option '{other}' for {context}\n       {USAGE}"
                        ));
                    }
                }
            }
            let checkpoint_dir = checkpoint_dir.ok_or_else(|| {
                format!("{context} requires --checkpoint-dir DIR\n       {USAGE}")
            })?;
            Ok(ShellCommand::PrimersInspectGeneIsoformAssayStudyReuse {
                batch_json,
                checkpoint_dir,
                path,
            })
        }
        "execute-gene-isoform-study-workflow-batch" => {
            const USAGE: &str = "primers execute-gene-isoform-study-workflow-batch BATCH_JSON_OR_@FILE [--checkpoint-dir DIR] [--reuse-proposal PROPOSAL_JSON_OR_@FILE --approve-reuse-sha256 SHA256] [--on-gene-failure abort|continue]";
            if tokens.len() < 3 {
                return Err(format!(
                    "primers execute-gene-isoform-study-workflow-batch requires:\n       {USAGE}"
                ));
            }
            let batch_json = tokens[2].clone();
            let context = "primers execute-gene-isoform-study-workflow-batch";
            let mut checkpoint_dir = None;
            let mut reuse_proposal_json = None;
            let mut approve_reuse_sha256 = None;
            let mut on_gene_failure = GeneIsoformAssayStudyGeneFailurePolicy::default();
            let mut idx = 3usize;
            while idx < tokens.len() {
                match tokens[idx].as_str() {
                    "--checkpoint-dir" => {
                        checkpoint_dir = Some(parse_option_path(
                            tokens,
                            &mut idx,
                            "--checkpoint-dir",
                            context,
                        )?);
                    }
                    "--reuse-proposal" => {
                        reuse_proposal_json = Some(parse_option_path(
                            tokens,
                            &mut idx,
                            "--reuse-proposal",
                            context,
                        )?);
                    }
                    "--approve-reuse-sha256" => {
                        approve_reuse_sha256 = Some(parse_option_path(
                            tokens,
                            &mut idx,
                            "--approve-reuse-sha256",
                            context,
                        )?);
                    }
                    "--on-gene-failure" => {
                        let value =
                            parse_option_path(tokens, &mut idx, "--on-gene-failure", context)?;
                        on_gene_failure = GeneIsoformAssayStudyGeneFailurePolicy::parse(&value)
                            .map_err(|error| format!("{error} for {context}\n       {USAGE}"))?;
                    }
                    other => {
                        return Err(format!(
                            "Unknown option '{other}' for {context}\n       {USAGE}"
                        ));
                    }
                }
            }
            if reuse_proposal_json.is_some() != approve_reuse_sha256.is_some() {
                return Err(format!(
                    "{context} requires --reuse-proposal and --approve-reuse-sha256 together\n       {USAGE}"
                ));
            }
            Ok(
                ShellCommand::PrimersExecuteGeneIsoformAssayStudyWorkflowBatch {
                    batch_json,
                    checkpoint_dir,
                    reuse_proposal_json,
                    approve_reuse_sha256,
                    on_gene_failure,
                },
            )
        }
        "publish-gene-isoform-study" => {
            const USAGE: &str = "primers publish-gene-isoform-study REQUEST.json OUTPUT_DIR [--profile ID] [--blocks ID,ID] [--pdf]";
            if tokens.len() < 4 {
                return Err(format!(
                    "primers publish-gene-isoform-study requires:\n       {USAGE}"
                ));
            }
            let request_path = tokens[2].clone();
            let output_directory = tokens[3].clone();
            let mut profile = None;
            let mut block_ids = vec![];
            let mut generate_pdf = false;
            let context = "primers publish-gene-isoform-study";
            let mut idx = 4usize;
            while idx < tokens.len() {
                match tokens[idx].as_str() {
                    "--profile" => {
                        profile = Some(parse_option_path(tokens, &mut idx, "--profile", context)?);
                    }
                    "--blocks" => {
                        let raw = parse_option_path(tokens, &mut idx, "--blocks", context)?;
                        block_ids = raw
                            .split(',')
                            .map(str::trim)
                            .filter(|value| !value.is_empty())
                            .map(ToString::to_string)
                            .collect();
                        if block_ids.is_empty() {
                            return Err(format!("--blocks for {context} cannot be empty"));
                        }
                    }
                    "--pdf" => {
                        generate_pdf = true;
                        idx += 1;
                    }
                    other => {
                        return Err(format!(
                            "Unknown option '{other}' for {context}\n       {USAGE}"
                        ));
                    }
                }
            }
            Ok(ShellCommand::PrimersPublishGeneIsoformAssayStudy {
                request_path,
                output_directory,
                profile,
                block_ids,
                generate_pdf,
            })
        }
        "compose-gene-assay-routine" => {
            const USAGE: &str =
                "primers compose-gene-assay-routine REQUEST_JSON_OR_@FILE [--path OUTPUT.json]";
            if tokens.len() < 3 {
                return Err(format!(
                    "primers compose-gene-assay-routine requires:\n       {USAGE}"
                ));
            }
            let request_json = tokens[2].clone();
            let mut path = None;
            let context = "primers compose-gene-assay-routine";
            let mut idx = 3usize;
            while idx < tokens.len() {
                match tokens[idx].as_str() {
                    "--path" | "--output" => {
                        let flag = tokens[idx].clone();
                        path = Some(parse_option_path(tokens, &mut idx, &flag, context)?);
                    }
                    other => {
                        return Err(format!(
                            "Unknown option '{other}' for {context}\n       {USAGE}"
                        ));
                    }
                }
            }
            Ok(ShellCommand::PrimersComposeGeneTranscriptAssayRoutine { request_json, path })
        }
        "experimental-handoff" => {
            const USAGE: &str = "primers experimental-handoff PANEL_REPORT_ID [--policy JSON_OR_@FILE] [--variant-evidence PATH ...] [--order-form-id ID] [--path OUTPUT.json] [--order-table OUTPUT.tsv] [--gel-svg OUTPUT.svg] [--gel-ladder NAME ...]";
            if tokens.len() < 3 {
                return Err(format!(
                    "primers experimental-handoff requires PANEL_REPORT_ID\n       {USAGE}"
                ));
            }
            let panel_report_id = tokens[2].clone();
            let context = "primers experimental-handoff";
            let mut policy_json = None;
            let mut variant_evidence_paths = vec![];
            let mut order_form_id = None;
            let mut path = None;
            let mut order_table_path = None;
            let mut virtual_gel_svg_path = None;
            let mut virtual_gel_ladders = vec![];
            let mut idx = 3usize;
            while idx < tokens.len() {
                match tokens[idx].as_str() {
                    "--policy" => {
                        policy_json =
                            Some(parse_option_path(tokens, &mut idx, "--policy", context)?);
                    }
                    "--variant-evidence" => {
                        variant_evidence_paths.push(parse_option_path(
                            tokens,
                            &mut idx,
                            "--variant-evidence",
                            context,
                        )?);
                    }
                    "--order-form-id" => {
                        order_form_id = Some(parse_option_path(
                            tokens,
                            &mut idx,
                            "--order-form-id",
                            context,
                        )?);
                    }
                    "--path" => {
                        path = Some(parse_option_path(tokens, &mut idx, "--path", context)?);
                    }
                    "--order-table" => {
                        order_table_path = Some(parse_option_path(
                            tokens,
                            &mut idx,
                            "--order-table",
                            context,
                        )?);
                    }
                    "--gel-svg" | "--virtual-gel-svg" => {
                        let flag = tokens[idx].clone();
                        virtual_gel_svg_path =
                            Some(parse_option_path(tokens, &mut idx, &flag, context)?);
                    }
                    "--gel-ladder" | "--virtual-gel-ladder" => {
                        let flag = tokens[idx].clone();
                        virtual_gel_ladders
                            .push(parse_option_path(tokens, &mut idx, &flag, context)?);
                    }
                    other => {
                        return Err(format!(
                            "Unknown option '{other}' for {context}\n       {USAGE}"
                        ));
                    }
                }
            }
            Ok(ShellCommand::PrimersExperimentalHandoff {
                panel_report_id,
                policy_json,
                variant_evidence_paths,
                order_form_id,
                path,
                order_table_path,
                virtual_gel_svg_path,
                virtual_gel_ladders,
            })
        }
        other => Err(format!(
            "Unknown primers subcommand '{other}' (expected design, design-terminal-exon-rt-pool, design-qpcr, design-group-target, build-transcript-assay-cdna-similarity-map, design-transcript-assay-panel, plan-gene-isoform-study, execute-gene-isoform-study-workflow, compose-gene-isoform-study-workflow-batch, execute-gene-isoform-study-workflow-batch, publish-gene-isoform-study, compose-gene-assay-routine, experimental-handoff, import-external-pairs, screen-variants, specificity, specificity-plan, specificity-import, specificity-alignment-html, transcript-assay-specificity-plan, transcript-assay-specificity-finalize, transcript-assay-specificity-redesign, test-cdna-pcr, test-cdna-qpcr, transcript-qpcr-panel, test-cdna-qpcr-fasta, screen-cdna-qpcr, prepare-restriction-cloning, seed-restriction-cloning-handoff, restriction-cloning-vector-suggestions, list-restriction-cloning-handoffs, show-restriction-cloning-handoff, export-restriction-cloning-handoff, preflight, seed-from-feature, seed-from-splicing, seed-qpcr-from-feature, seed-qpcr-from-splicing, list-reports, show-report, export-report, list-transcript-assay-panels, show-transcript-assay-panel, export-transcript-assay-panel, list-transcript-assay-fallbacks, show-transcript-assay-fallback, export-transcript-assay-fallback, oligo-order)"
        )),
    }
}

pub(super) fn parse_collections_command(tokens: &[String]) -> Result<ShellCommand, String> {
    if tokens.len() >= 3
        && tokens.get(1).map(String::as_str) == Some("run")
        && matches!(
            tokens.get(2).map(String::as_str),
            Some(
                "construct-reasoning-inspection"
                    | "construct_reasoning_inspection"
                    | "construct-reasoning"
                    | "construct_reasoning"
            )
        )
    {
        return parse_collections_run_construct_reasoning_inspection(tokens);
    }
    if tokens.len() >= 3
        && tokens.get(1).map(String::as_str) == Some("run")
        && matches!(
            tokens.get(2).map(String::as_str),
            Some("export-pool" | "export_pool")
        )
    {
        return parse_collections_run_export_pool(tokens);
    }
    if tokens.len() >= 3
        && tokens.get(1).map(String::as_str) == Some("run")
        && tokens.get(2).map(String::as_str) == Some("digest")
    {
        return parse_collections_run_digest(tokens);
    }
    if tokens.len() >= 3
        && tokens.get(1).map(String::as_str) == Some("run")
        && matches!(
            tokens.get(2).map(String::as_str),
            Some("tfbs-scan" | "tfbs_scan")
        )
    {
        return parse_collections_run_tfbs_scan(tokens);
    }
    if tokens.len() >= 3
        && tokens.get(1).map(String::as_str) == Some("run")
        && matches!(
            tokens.get(2).map(String::as_str),
            Some("restriction-scan" | "restriction_scan")
        )
    {
        return parse_collections_run_restriction_scan(tokens);
    }
    const COMMAND: &str = "collections run primer-specificity";
    if tokens.len() < 3
        || tokens.get(1).map(String::as_str) != Some("run")
        || !matches!(
            tokens.get(2).map(String::as_str),
            Some("primer-specificity" | "primer_specificity")
        )
    {
        return Err(
            "collections requires: run primer-specificity|construct-reasoning-inspection|restriction-scan|tfbs-scan|digest|export-pool SUBJECT [operation options]"
                .to_string(),
        );
    }

    let mut gene_set_report_id: Option<String> = None;
    let mut seq_ids = Vec::new();
    let mut member_bindings = Vec::new();
    let mut tss_collection_id: Option<String> = None;
    let mut pair_rank: Option<usize> = None;
    let mut pair_index: Option<usize> = None;
    let mut target_genome_id: Option<String> = None;
    let mut policy = PrimerSpecificityPolicy::default();
    let mut catalog_path: Option<String> = None;
    let mut cache_dir: Option<String> = None;
    let mut path: Option<String> = None;
    let mut idx = 3usize;
    if let Some(value) = tokens.get(idx)
        && !value.starts_with("--")
    {
        gene_set_report_id = Some(value.trim().to_string());
        idx += 1;
    }

    while idx < tokens.len() {
        match tokens[idx].as_str() {
            "--seq-id" => {
                let seq_id = parse_option_path(tokens, &mut idx, "--seq-id", COMMAND)?;
                if seq_id.trim().is_empty() {
                    return Err("--seq-id must not be empty".to_string());
                }
                seq_ids.push(seq_id.trim().to_string());
            }
            "--seq-ids" => {
                let raw = parse_option_path(tokens, &mut idx, "--seq-ids", COMMAND)?;
                let parsed = raw
                    .split(',')
                    .map(str::trim)
                    .filter(|value| !value.is_empty())
                    .map(str::to_string)
                    .collect::<Vec<_>>();
                if parsed.is_empty() {
                    return Err("--seq-ids requires at least one non-empty sequence id".to_string());
                }
                seq_ids.extend(parsed);
            }
            "--tss-collection" => {
                let id = parse_option_path(tokens, &mut idx, "--tss-collection", COMMAND)?;
                if id.trim().is_empty() || tss_collection_id.is_some() {
                    return Err("--tss-collection requires one nonempty collection ID".into());
                }
                tss_collection_id = Some(id);
            }
            "--member-report" | "--member-binding" => {
                let flag = tokens[idx].clone();
                let raw = parse_option_path(tokens, &mut idx, &flag, COMMAND)?;
                let (member_id, report_id) = raw
                    .split_once('=')
                    .ok_or_else(|| format!("{flag} requires MEMBER_ID=PRIMER_REPORT_ID"))?;
                let member_id = member_id.trim();
                let report_id = report_id.trim();
                if member_id.is_empty() || report_id.is_empty() {
                    return Err(format!(
                        "{flag} requires non-empty MEMBER_ID=PRIMER_REPORT_ID"
                    ));
                }
                member_bindings.push(PrimerSpecificityCollectionMemberBinding {
                    stable_member_id: member_id.to_string(),
                    primer_report_id: report_id.to_string(),
                });
            }
            "--pair-rank" => {
                let raw = parse_option_path(tokens, &mut idx, "--pair-rank", COMMAND)?;
                let rank = parse_usize_option_value(&raw, "--pair-rank")?;
                if rank == 0 {
                    return Err("--pair-rank must be >= 1".to_string());
                }
                pair_rank = Some(rank);
            }
            "--pair-index" => {
                let raw = parse_option_path(tokens, &mut idx, "--pair-index", COMMAND)?;
                pair_index = Some(parse_usize_option_value(&raw, "--pair-index")?);
            }
            "--target-genome" | "--target-genome-id" => {
                let flag = tokens[idx].clone();
                target_genome_id = Some(parse_option_path(tokens, &mut idx, &flag, COMMAND)?);
            }
            "--policy" => {
                let raw = parse_option_path(tokens, &mut idx, "--policy", COMMAND)?;
                policy = parse_required_json_payload::<PrimerSpecificityPolicy>(&raw, "policy")?;
            }
            "--catalog" | "--catalog-path" => {
                let flag = tokens[idx].clone();
                catalog_path = Some(parse_option_path(tokens, &mut idx, &flag, COMMAND)?);
            }
            "--cache-dir" => {
                cache_dir = Some(parse_option_path(tokens, &mut idx, "--cache-dir", COMMAND)?);
            }
            "--path" | "--output" => {
                let flag = tokens[idx].clone();
                path = Some(parse_option_path(tokens, &mut idx, &flag, COMMAND)?);
            }
            other => return Err(format!("Unknown option '{other}' for {COMMAND}")),
        }
    }

    if gene_set_report_id.is_some() && !seq_ids.is_empty() {
        return Err(format!(
            "{COMMAND} accepts either GENE_SET_REPORT_ID or --seq-ids, not both"
        ));
    }
    let collection_subject = parse_tss_or_sequence_collection_subject(
        COMMAND,
        tss_collection_id,
        gene_set_report_id,
        seq_ids,
    )?;
    if pair_rank.is_some() == pair_index.is_some() {
        return Err(format!(
            "{COMMAND} requires exactly one of --pair-rank N or --pair-index N"
        ));
    }
    let target_genome_id = target_genome_id
        .map(|value| value.trim().to_string())
        .filter(|value| !value.is_empty())
        .ok_or_else(|| format!("{COMMAND} requires --target-genome GENOME_ID"))?;
    policy.specificity_target_genome_id = Some(target_genome_id.clone());

    Ok(ShellCommand::CollectionsRunPrimerSpecificity {
        collection_subject,
        member_bindings,
        pair_rank,
        pair_index,
        target_genome_id,
        policy,
        catalog_path,
        cache_dir,
        path,
    })
}

fn parse_collections_run_construct_reasoning_inspection(
    tokens: &[String],
) -> Result<ShellCommand, String> {
    const COMMAND: &str = "collections run construct-reasoning-inspection";
    let mut gene_set_report_id: Option<String> = None;
    let mut seq_ids = Vec::new();
    let mut member_bindings = Vec::new();
    let mut path = None;
    let mut idx = 3usize;
    if let Some(value) = tokens.get(idx)
        && !value.starts_with("--")
    {
        gene_set_report_id = Some(value.trim().to_string());
        idx += 1;
    }

    while idx < tokens.len() {
        match tokens[idx].as_str() {
            "--seq-id" => {
                let seq_id = parse_option_path(tokens, &mut idx, "--seq-id", COMMAND)?;
                if seq_id.trim().is_empty() {
                    return Err("--seq-id must not be empty".to_string());
                }
                seq_ids.push(seq_id.trim().to_string());
            }
            "--seq-ids" => {
                let raw = parse_option_path(tokens, &mut idx, "--seq-ids", COMMAND)?;
                let parsed = raw
                    .split(',')
                    .map(str::trim)
                    .filter(|value| !value.is_empty())
                    .map(str::to_string)
                    .collect::<Vec<_>>();
                if parsed.is_empty() {
                    return Err("--seq-ids requires at least one non-empty sequence id".to_string());
                }
                seq_ids.extend(parsed);
            }
            "--member-sequence" | "--member-binding" => {
                let flag = tokens[idx].clone();
                let raw = parse_option_path(tokens, &mut idx, &flag, COMMAND)?;
                let (member_id, seq_id) = raw
                    .split_once('=')
                    .ok_or_else(|| format!("{flag} requires MEMBER_ID=SEQ_ID"))?;
                let member_id = member_id.trim();
                let seq_id = seq_id.trim();
                if member_id.is_empty() || seq_id.is_empty() {
                    return Err(format!("{flag} requires non-empty MEMBER_ID=SEQ_ID"));
                }
                member_bindings.push(ConstructReasoningCollectionMemberBinding {
                    stable_member_id: member_id.to_string(),
                    seq_id: seq_id.to_string(),
                });
            }
            "--path" | "--output" => {
                let flag = tokens[idx].clone();
                path = Some(parse_option_path(tokens, &mut idx, &flag, COMMAND)?);
            }
            other => return Err(format!("Unknown option '{other}' for {COMMAND}")),
        }
    }

    if gene_set_report_id.is_some() && !seq_ids.is_empty() {
        return Err(format!(
            "{COMMAND} accepts either GENE_SET_REPORT_ID or --seq-ids, not both"
        ));
    }
    let collection_subject = if let Some(report_id) = gene_set_report_id {
        if report_id.is_empty() {
            return Err("GENE_SET_REPORT_ID must not be empty".to_string());
        }
        CollectionSubjectRef::GeneSetResolution { report_id }
    } else {
        if seq_ids.is_empty() {
            return Err(format!(
                "{COMMAND} requires GENE_SET_REPORT_ID or --seq-ids ID,..."
            ));
        }
        CollectionSubjectRef::ProjectSequences { seq_ids }
    };

    Ok(ShellCommand::CollectionsRunConstructReasoningInspection {
        collection_subject,
        member_bindings,
        path,
    })
}

fn parse_collections_run_export_pool(tokens: &[String]) -> Result<ShellCommand, String> {
    const COMMAND: &str = "collections run export-pool";
    let container_id = tokens
        .get(3)
        .map(String::as_str)
        .filter(|value| !value.starts_with("--"))
        .map(str::trim)
        .filter(|value| !value.is_empty())
        .ok_or_else(|| format!("{COMMAND} requires CONTAINER_ID"))?
        .to_string();
    let mut output = None;
    let mut pool_id = None;
    let mut human_id = None;
    let mut idx = 4usize;
    while idx < tokens.len() {
        match tokens[idx].as_str() {
            "--path" | "--output" => {
                let flag = tokens[idx].clone();
                output = Some(parse_option_path(tokens, &mut idx, &flag, COMMAND)?);
            }
            "--pool-id" => {
                pool_id = Some(parse_option_path(tokens, &mut idx, "--pool-id", COMMAND)?);
            }
            "--human-id" => {
                human_id = Some(parse_option_path(tokens, &mut idx, "--human-id", COMMAND)?);
            }
            other => return Err(format!("Unknown option '{other}' for {COMMAND}")),
        }
    }
    let output = output
        .map(|value| value.trim().to_string())
        .filter(|value| !value.is_empty())
        .ok_or_else(|| format!("{COMMAND} requires --path OUTPUT.pool.gentle.json"))?;
    Ok(ShellCommand::CollectionsRunExportPool {
        collection_subject: CollectionSubjectRef::Container { container_id },
        output,
        pool_id,
        human_id,
    })
}

pub(super) fn parse_digest_command(tokens: &[String]) -> Result<ShellCommand, String> {
    const COMMAND: &str = "digest";
    if tokens.len() < 2 {
        return Err(
            "digest requires SEQ_ID --enzyme NAME [--enzyme NAME ...] [--enzymes CSV] [--output-prefix PREFIX]"
                .to_string(),
        );
    }
    let input = tokens[1].trim().to_string();
    if input.is_empty() || input.starts_with("--") {
        return Err("digest requires a non-empty SEQ_ID".to_string());
    }
    let mut enzymes = Vec::new();
    let mut output_prefix = None;
    let mut idx = 2usize;
    while idx < tokens.len() {
        match tokens[idx].as_str() {
            "--enzyme" => {
                let enzyme = parse_option_path(tokens, &mut idx, "--enzyme", COMMAND)?;
                if enzyme.trim().is_empty() {
                    return Err("--enzyme must not be empty".to_string());
                }
                enzymes.push(enzyme.trim().to_string());
            }
            "--enzymes" => {
                let raw = parse_option_path(tokens, &mut idx, "--enzymes", COMMAND)?;
                enzymes.extend(
                    raw.split(',')
                        .map(str::trim)
                        .filter(|value| !value.is_empty())
                        .map(str::to_string),
                );
            }
            "--output-prefix" => {
                output_prefix = Some(parse_option_path(
                    tokens,
                    &mut idx,
                    "--output-prefix",
                    COMMAND,
                )?);
            }
            other => return Err(format!("Unknown option '{other}' for {COMMAND}")),
        }
    }
    if enzymes.is_empty() {
        return Err("digest requires at least one --enzyme NAME".to_string());
    }
    Ok(ShellCommand::Digest {
        input,
        enzymes,
        output_prefix,
    })
}

fn parse_tss_or_sequence_collection_subject(
    command: &str,
    tss_collection_id: Option<String>,
    gene_set_report_id: Option<String>,
    seq_ids: Vec<String>,
) -> Result<CollectionSubjectRef, String> {
    if let Some(collection_id) = tss_collection_id {
        if gene_set_report_id.is_some() || !seq_ids.is_empty() {
            return Err(
                "--tss-collection cannot be combined with gene-set or sequence arguments".into(),
            );
        }
        return Ok(CollectionSubjectRef::TssCollection { collection_id });
    }
    if let Some(report_id) = gene_set_report_id {
        if report_id.is_empty() || !seq_ids.is_empty() {
            return Err(format!(
                "{command} requires a nonempty GENE_SET_REPORT_ID, exclusive with --seq-ids"
            ));
        }
        Ok(CollectionSubjectRef::GeneSetResolution { report_id })
    } else if seq_ids.is_empty() {
        Err(format!(
            "{command} requires GENE_SET_REPORT_ID, --seq-ids ID,... or --tss-collection ID"
        ))
    } else {
        Ok(CollectionSubjectRef::ProjectSequences { seq_ids })
    }
}

fn parse_collections_run_digest(tokens: &[String]) -> Result<ShellCommand, String> {
    const COMMAND: &str = "collections run digest";
    let mut gene_set_report_id: Option<String> = None;
    let mut tss_collection_id: Option<String> = None;
    let mut seq_ids = Vec::new();
    let mut member_bindings = Vec::new();
    let mut enzymes = Vec::new();
    let mut output_prefix = None;
    let mut dry_run = true;
    let mut expected_plan_fingerprint_sha256 = None;
    let mut path = None;
    let mut idx = 3usize;
    if let Some(value) = tokens.get(idx)
        && !value.starts_with("--")
    {
        gene_set_report_id = Some(value.trim().to_string());
        idx += 1;
    }

    while idx < tokens.len() {
        match tokens[idx].as_str() {
            "--seq-id" => {
                let seq_id = parse_option_path(tokens, &mut idx, "--seq-id", COMMAND)?;
                if seq_id.trim().is_empty() {
                    return Err("--seq-id must not be empty".to_string());
                }
                seq_ids.push(seq_id.trim().to_string());
            }
            "--seq-ids" => {
                let raw = parse_option_path(tokens, &mut idx, "--seq-ids", COMMAND)?;
                let parsed = raw
                    .split(',')
                    .map(str::trim)
                    .filter(|value| !value.is_empty())
                    .map(str::to_string)
                    .collect::<Vec<_>>();
                if parsed.is_empty() {
                    return Err("--seq-ids requires at least one non-empty sequence id".to_string());
                }
                seq_ids.extend(parsed);
            }
            "--member-sequence" | "--member-binding" => {
                let flag = tokens[idx].clone();
                let raw = parse_option_path(tokens, &mut idx, &flag, COMMAND)?;
                let (member_id, seq_id) = raw
                    .split_once('=')
                    .ok_or_else(|| format!("{flag} requires MEMBER_ID=SEQ_ID"))?;
                let member_id = member_id.trim();
                let seq_id = seq_id.trim();
                if member_id.is_empty() || seq_id.is_empty() {
                    return Err(format!("{flag} requires non-empty MEMBER_ID=SEQ_ID"));
                }
                member_bindings.push(DigestCollectionMemberBinding {
                    stable_member_id: member_id.to_string(),
                    seq_id: seq_id.to_string(),
                });
            }
            "--tss-collection" => {
                let id = parse_option_path(tokens, &mut idx, "--tss-collection", COMMAND)?;
                if id.trim().is_empty() || tss_collection_id.is_some() {
                    return Err("--tss-collection requires one nonempty collection ID".into());
                }
                tss_collection_id = Some(id);
            }
            "--enzyme" => {
                let enzyme = parse_option_path(tokens, &mut idx, "--enzyme", COMMAND)?;
                if enzyme.trim().is_empty() {
                    return Err("--enzyme must not be empty".to_string());
                }
                enzymes.push(enzyme.trim().to_string());
            }
            "--enzymes" => {
                let raw = parse_option_path(tokens, &mut idx, "--enzymes", COMMAND)?;
                enzymes.extend(
                    raw.split(',')
                        .map(str::trim)
                        .filter(|value| !value.is_empty())
                        .map(str::to_string),
                );
            }
            "--output-prefix" => {
                output_prefix = Some(parse_option_path(
                    tokens,
                    &mut idx,
                    "--output-prefix",
                    COMMAND,
                )?);
            }
            "--dry-run" | "--preview" => {
                dry_run = true;
                idx += 1;
            }
            "--apply" => {
                dry_run = false;
                idx += 1;
            }
            "--expected-plan-fingerprint-sha256" => {
                expected_plan_fingerprint_sha256 = Some(parse_option_path(
                    tokens,
                    &mut idx,
                    "--expected-plan-fingerprint-sha256",
                    COMMAND,
                )?);
            }
            "--path" | "--output" => {
                let flag = tokens[idx].clone();
                path = Some(parse_option_path(tokens, &mut idx, &flag, COMMAND)?);
            }
            other => return Err(format!("Unknown option '{other}' for {COMMAND}")),
        }
    }

    if enzymes.is_empty() {
        return Err(format!("{COMMAND} requires at least one --enzyme NAME"));
    }
    if gene_set_report_id.is_some() && !seq_ids.is_empty() {
        return Err(format!(
            "{COMMAND} accepts either GENE_SET_REPORT_ID or --seq-ids, not both"
        ));
    }
    if tss_collection_id.is_some() && !member_bindings.is_empty() {
        return Err("--tss-collection cannot be combined with member-sequence bindings".into());
    }
    let collection_subject = parse_tss_or_sequence_collection_subject(
        COMMAND,
        tss_collection_id,
        gene_set_report_id,
        seq_ids,
    )?;
    if !dry_run
        && expected_plan_fingerprint_sha256
            .as_deref()
            .map(str::trim)
            .is_none_or(str::is_empty)
    {
        return Err(format!(
            "{COMMAND} --apply requires --expected-plan-fingerprint-sha256 SHA256"
        ));
    }
    if dry_run && expected_plan_fingerprint_sha256.is_some() {
        return Err(format!(
            "{COMMAND} accepts --expected-plan-fingerprint-sha256 only with --apply"
        ));
    }

    Ok(ShellCommand::CollectionsRunDigest {
        collection_subject,
        member_bindings,
        enzymes,
        output_prefix,
        dry_run,
        expected_plan_fingerprint_sha256,
        path,
    })
}

fn parse_collections_run_restriction_scan(tokens: &[String]) -> Result<ShellCommand, String> {
    const COMMAND: &str = "collections run restriction-scan";
    let mut gene_set_report_id: Option<String> = None;
    let mut tss_collection_id: Option<String> = None;
    let mut seq_ids = Vec::new();
    let mut member_bindings = Vec::new();
    let mut enzymes = Vec::new();
    let mut max_sites_per_enzyme = None;
    let mut include_cut_geometry = true;
    let mut path = None;
    let mut idx = 3usize;
    if let Some(value) = tokens.get(idx)
        && !value.starts_with("--")
    {
        gene_set_report_id = Some(value.trim().to_string());
        idx += 1;
    }

    while idx < tokens.len() {
        match tokens[idx].as_str() {
            "--seq-id" => {
                let seq_id = parse_option_path(tokens, &mut idx, "--seq-id", COMMAND)?;
                if seq_id.trim().is_empty() {
                    return Err("--seq-id must not be empty".to_string());
                }
                seq_ids.push(seq_id.trim().to_string());
            }
            "--seq-ids" => {
                let raw = parse_option_path(tokens, &mut idx, "--seq-ids", COMMAND)?;
                let parsed = raw
                    .split(',')
                    .map(str::trim)
                    .filter(|value| !value.is_empty())
                    .map(str::to_string)
                    .collect::<Vec<_>>();
                if parsed.is_empty() {
                    return Err("--seq-ids requires at least one non-empty sequence id".to_string());
                }
                seq_ids.extend(parsed);
            }
            "--member-sequence" | "--member-binding" => {
                let flag = tokens[idx].clone();
                let raw = parse_option_path(tokens, &mut idx, &flag, COMMAND)?;
                let (member_id, seq_id) = raw
                    .split_once('=')
                    .ok_or_else(|| format!("{flag} requires MEMBER_ID=SEQ_ID"))?;
                let member_id = member_id.trim();
                let seq_id = seq_id.trim();
                if member_id.is_empty() || seq_id.is_empty() {
                    return Err(format!("{flag} requires non-empty MEMBER_ID=SEQ_ID"));
                }
                member_bindings.push(RestrictionSiteScanCollectionMemberBinding {
                    stable_member_id: member_id.to_string(),
                    seq_id: seq_id.to_string(),
                });
            }
            "--tss-collection" => {
                let id = parse_option_path(tokens, &mut idx, "--tss-collection", COMMAND)?;
                if id.trim().is_empty() || tss_collection_id.is_some() {
                    return Err("--tss-collection requires one nonempty collection ID".into());
                }
                tss_collection_id = Some(id);
            }
            "--enzyme" => {
                let enzyme = parse_option_path(tokens, &mut idx, "--enzyme", COMMAND)?;
                if enzyme.trim().is_empty() {
                    return Err("--enzyme must not be empty".to_string());
                }
                enzymes.push(enzyme.trim().to_string());
            }
            "--enzymes" => {
                let raw = parse_option_path(tokens, &mut idx, "--enzymes", COMMAND)?;
                let parsed = raw
                    .split(',')
                    .map(str::trim)
                    .filter(|value| !value.is_empty())
                    .map(str::to_string)
                    .collect::<Vec<_>>();
                if parsed.is_empty() {
                    return Err("--enzymes requires at least one non-empty enzyme name".to_string());
                }
                enzymes.extend(parsed);
            }
            "--max-sites-per-enzyme" => {
                let raw = parse_option_path(tokens, &mut idx, "--max-sites-per-enzyme", COMMAND)?;
                max_sites_per_enzyme =
                    Some(parse_usize_option_value(&raw, "--max-sites-per-enzyme")?);
            }
            "--no-cut-geometry" => {
                include_cut_geometry = false;
                idx += 1;
            }
            "--path" | "--output" => {
                let flag = tokens[idx].clone();
                path = Some(parse_option_path(tokens, &mut idx, &flag, COMMAND)?);
            }
            other => return Err(format!("Unknown option '{other}' for {COMMAND}")),
        }
    }

    if gene_set_report_id.is_some() && !seq_ids.is_empty() {
        return Err(format!(
            "{COMMAND} accepts either GENE_SET_REPORT_ID or --seq-ids, not both"
        ));
    }
    if tss_collection_id.is_some() && !member_bindings.is_empty() {
        return Err("--tss-collection cannot be combined with member-sequence bindings".into());
    }
    let collection_subject = parse_tss_or_sequence_collection_subject(
        COMMAND,
        tss_collection_id,
        gene_set_report_id,
        seq_ids,
    )?;

    Ok(ShellCommand::CollectionsRunRestrictionScan {
        collection_subject,
        member_bindings,
        enzymes,
        max_sites_per_enzyme,
        include_cut_geometry,
        path,
    })
}

fn parse_collections_run_tfbs_scan(tokens: &[String]) -> Result<ShellCommand, String> {
    const COMMAND: &str = "collections run tfbs-scan";
    let mut gene_set_report_id: Option<String> = None;
    let mut tss_collection_id: Option<String> = None;
    let mut seq_ids = Vec::new();
    let mut member_bindings = Vec::new();
    let mut motifs = Vec::new();
    let mut min_llr_bits = None;
    let mut min_llr_quantile = None;
    let mut per_tf_thresholds = std::collections::BTreeMap::<String, TfThresholdOverride>::new();
    let mut max_hits_per_member = None;
    let mut path = None;
    let mut idx = 3usize;
    if let Some(value) = tokens.get(idx)
        && !value.starts_with("--")
    {
        gene_set_report_id = Some(value.trim().to_string());
        idx += 1;
    }

    while idx < tokens.len() {
        match tokens[idx].as_str() {
            "--tss-collection" => {
                let id = parse_option_path(tokens, &mut idx, "--tss-collection", COMMAND)?;
                if id.trim().is_empty() || tss_collection_id.is_some() {
                    return Err("--tss-collection requires one nonempty collection ID".into());
                }
                tss_collection_id = Some(id);
            }
            "--seq-id" => {
                let seq_id = parse_option_path(tokens, &mut idx, "--seq-id", COMMAND)?;
                if seq_id.trim().is_empty() {
                    return Err("--seq-id must not be empty".to_string());
                }
                seq_ids.push(seq_id.trim().to_string());
            }
            "--seq-ids" => {
                let raw = parse_option_path(tokens, &mut idx, "--seq-ids", COMMAND)?;
                let parsed = raw
                    .split(',')
                    .map(str::trim)
                    .filter(|value| !value.is_empty())
                    .map(str::to_string)
                    .collect::<Vec<_>>();
                if parsed.is_empty() {
                    return Err("--seq-ids requires at least one non-empty sequence id".to_string());
                }
                seq_ids.extend(parsed);
            }
            "--member-sequence" | "--member-binding" => {
                let flag = tokens[idx].clone();
                let raw = parse_option_path(tokens, &mut idx, &flag, COMMAND)?;
                let (member_id, seq_id) = raw
                    .split_once('=')
                    .ok_or_else(|| format!("{flag} requires MEMBER_ID=SEQ_ID"))?;
                let member_id = member_id.trim();
                let seq_id = seq_id.trim();
                if member_id.is_empty() || seq_id.is_empty() {
                    return Err(format!("{flag} requires non-empty MEMBER_ID=SEQ_ID"));
                }
                member_bindings.push(TfbsHitScanCollectionMemberBinding {
                    stable_member_id: member_id.to_string(),
                    seq_id: seq_id.to_string(),
                });
            }
            "--motif" => {
                let motif = parse_option_path(tokens, &mut idx, "--motif", COMMAND)?;
                if motif.trim().is_empty() {
                    return Err("--motif must not be empty".to_string());
                }
                motifs.push(motif.trim().to_string());
            }
            "--motifs" => {
                let raw = parse_option_path(tokens, &mut idx, "--motifs", COMMAND)?;
                motifs.extend(
                    raw.split(',')
                        .map(str::trim)
                        .filter(|value| !value.is_empty())
                        .map(str::to_string),
                );
            }
            "--min-llr-bits" => {
                let raw = parse_option_path(tokens, &mut idx, "--min-llr-bits", COMMAND)?;
                min_llr_bits = Some(raw.parse::<f64>().map_err(|error| {
                    format!("Invalid --min-llr-bits value '{raw}' for {COMMAND}: {error}")
                })?);
            }
            "--min-llr-quantile" => {
                let raw = parse_option_path(tokens, &mut idx, "--min-llr-quantile", COMMAND)?;
                min_llr_quantile = Some(raw.parse::<f64>().map_err(|error| {
                    format!("Invalid --min-llr-quantile value '{raw}' for {COMMAND}: {error}")
                })?);
            }
            "--per-tf-min-llr-bits" => {
                let raw = parse_option_path(tokens, &mut idx, "--per-tf-min-llr-bits", COMMAND)?;
                let (tf, value) =
                    parse_tf_threshold_override_value(&raw, "--per-tf-min-llr-bits", COMMAND)?;
                per_tf_thresholds
                    .entry(tf.clone())
                    .or_insert_with(|| TfThresholdOverride {
                        tf: tf.clone(),
                        min_llr_bits: None,
                        min_llr_quantile: None,
                    })
                    .min_llr_bits = Some(value);
            }
            "--per-tf-min-llr-quantile" => {
                let raw =
                    parse_option_path(tokens, &mut idx, "--per-tf-min-llr-quantile", COMMAND)?;
                let (tf, value) =
                    parse_tf_threshold_override_value(&raw, "--per-tf-min-llr-quantile", COMMAND)?;
                per_tf_thresholds
                    .entry(tf.clone())
                    .or_insert_with(|| TfThresholdOverride {
                        tf: tf.clone(),
                        min_llr_bits: None,
                        min_llr_quantile: None,
                    })
                    .min_llr_quantile = Some(value);
            }
            "--max-hits" => {
                let raw = parse_option_path(tokens, &mut idx, "--max-hits", COMMAND)?;
                let parsed = parse_usize_option_value(&raw, "--max-hits")?;
                if parsed == 0 {
                    return Err("--max-hits must be >= 1".to_string());
                }
                max_hits_per_member = Some(parsed);
            }
            "--path" | "--output" => {
                let flag = tokens[idx].clone();
                path = Some(parse_option_path(tokens, &mut idx, &flag, COMMAND)?);
            }
            other => return Err(format!("Unknown option '{other}' for {COMMAND}")),
        }
    }

    if motifs.is_empty() {
        return Err(format!("{COMMAND} requires at least one --motif TOKEN"));
    }
    if tss_collection_id.is_some()
        && (gene_set_report_id.is_some() || !seq_ids.is_empty() || !member_bindings.is_empty())
    {
        return Err(
            "--tss-collection cannot be combined with gene-set, sequence or member bindings".into(),
        );
    }
    if gene_set_report_id.is_some() && !seq_ids.is_empty() {
        return Err(format!(
            "{COMMAND} accepts either GENE_SET_REPORT_ID or --seq-ids, not both"
        ));
    }
    let collection_subject = if let Some(collection_id) = tss_collection_id {
        CollectionSubjectRef::TssCollection { collection_id }
    } else if let Some(report_id) = gene_set_report_id {
        if report_id.is_empty() {
            return Err("GENE_SET_REPORT_ID must not be empty".to_string());
        }
        CollectionSubjectRef::GeneSetResolution { report_id }
    } else {
        if seq_ids.is_empty() {
            return Err(format!(
                "{COMMAND} requires GENE_SET_REPORT_ID or --seq-ids ID,..."
            ));
        }
        CollectionSubjectRef::ProjectSequences { seq_ids }
    };

    Ok(ShellCommand::CollectionsRunTfbsScan {
        collection_subject,
        member_bindings,
        motifs,
        min_llr_bits,
        min_llr_quantile,
        per_tf_thresholds: per_tf_thresholds.into_values().collect(),
        max_hits_per_member,
        path,
    })
}

pub(super) fn parse_dotplot_mode(raw: &str) -> Result<DotplotMode, String> {
    match raw.trim().to_ascii_lowercase().as_str() {
        "self_forward" | "self-forward" | "forward" | "self" => Ok(DotplotMode::SelfForward),
        "self_reverse_complement"
        | "self-reverse-complement"
        | "self_revcomp"
        | "self-revcomp"
        | "revcomp"
        | "reverse_complement"
        | "reverse-complement" => Ok(DotplotMode::SelfReverseComplement),
        "pair_forward" | "pair-forward" | "pair" => Ok(DotplotMode::PairForward),
        "pair_reverse_complement" | "pair-reverse-complement" | "pair_revcomp" | "pair-revcomp" => {
            Ok(DotplotMode::PairReverseComplement)
        }
        other => Err(format!(
            "Unsupported dotplot mode '{other}', expected self_forward|self_reverse_complement|pair_forward|pair_reverse_complement"
        )),
    }
}

pub(super) fn parse_flexibility_model(raw: &str) -> Result<FlexibilityModel, String> {
    match raw.trim().to_ascii_lowercase().as_str() {
        "at_richness" | "at-richness" | "at" | "at_content" | "at-content" => {
            Ok(FlexibilityModel::AtRichness)
        }
        "at_skew" | "at-skew" | "skew" => Ok(FlexibilityModel::AtSkew),
        other => Err(format!(
            "Unsupported flexibility model '{other}', expected at_richness or at_skew"
        )),
    }
}

pub(super) fn parse_pairwise_alignment_mode(raw: &str) -> Result<PairwiseAlignmentMode, String> {
    match raw.trim().to_ascii_lowercase().as_str() {
        "global" => Ok(PairwiseAlignmentMode::Global),
        "local" => Ok(PairwiseAlignmentMode::Local),
        other => Err(format!(
            "Unsupported alignment mode '{other}', expected global or local"
        )),
    }
}

pub(super) fn parse_rna_read_profile(raw: &str) -> Result<RnaReadInterpretationProfile, String> {
    match raw.trim().to_ascii_lowercase().as_str() {
        "nanopore_cdna_v1" | "nanopore" | "nanopore_cdna" => {
            Ok(RnaReadInterpretationProfile::NanoporeCdnaV1)
        }
        "short_read_v1" | "shortread" | "short_read" => {
            Ok(RnaReadInterpretationProfile::ShortReadV1)
        }
        "transposon_v1" | "transposon" => Ok(RnaReadInterpretationProfile::TransposonV1),
        other => Err(format!(
            "Unsupported RNA-read profile '{other}', expected nanopore_cdna_v1|short_read_v1|transposon_v1"
        )),
    }
}

pub(super) fn parse_rna_read_input_format(raw: &str) -> Result<RnaReadInputFormat, String> {
    match raw.trim().to_ascii_lowercase().as_str() {
        "fasta" | "fa" => Ok(RnaReadInputFormat::Fasta),
        other => Err(format!(
            "Unsupported RNA-read input format '{other}', expected fasta"
        )),
    }
}

pub(super) fn parse_splicing_scope_preset(raw: &str) -> Result<SplicingScopePreset, String> {
    match raw.trim().to_ascii_lowercase().as_str() {
        "all_overlapping_any_strand"
        | "all-overlapping-any-strand"
        | "all_any"
        | "all-any"
        | "all"
        | "broad" => Ok(SplicingScopePreset::AllOverlappingAnyStrand),
        "target_group_any_strand" | "target_group" | "group" => {
            Ok(SplicingScopePreset::TargetGroupAnyStrand)
        }
        "all_overlapping_target_strand" | "target_strand" | "strand" => {
            Ok(SplicingScopePreset::AllOverlappingTargetStrand)
        }
        "target_group_target_strand" | "group_strand" | "legacy" => {
            Ok(SplicingScopePreset::TargetGroupTargetStrand)
        }
        other => Err(format!(
            "Unsupported scope preset '{other}', expected all_overlapping_any_strand|target_group_any_strand|all_overlapping_target_strand|target_group_target_strand"
        )),
    }
}

pub(super) fn parse_rna_read_origin_mode(raw: &str) -> Result<RnaReadOriginMode, String> {
    match raw.trim().to_ascii_lowercase().as_str() {
        "single_gene" | "single-gene" | "single" | "legacy" => Ok(RnaReadOriginMode::SingleGene),
        "multi_gene_sparse" | "multi-gene-sparse" | "multi_sparse" | "multi" => {
            Ok(RnaReadOriginMode::MultiGeneSparse)
        }
        other => Err(format!(
            "Unsupported origin mode '{other}', expected single_gene|multi_gene_sparse"
        )),
    }
}

pub(super) fn parse_rna_read_report_mode(raw: &str) -> Result<RnaReadReportMode, String> {
    match raw.trim().to_ascii_lowercase().as_str() {
        "full" => Ok(RnaReadReportMode::Full),
        "seed_passed_only" | "seed-passed-only" | "seed_passed" | "seed-only" => {
            Ok(RnaReadReportMode::SeedPassedOnly)
        }
        other => Err(format!(
            "Unsupported report mode '{other}', expected full|seed_passed_only"
        )),
    }
}

pub(super) fn parse_rna_read_hit_selection(raw: &str) -> Result<RnaReadHitSelection, String> {
    match raw.trim().to_ascii_lowercase().as_str() {
        "all" => Ok(RnaReadHitSelection::All),
        "seed_passed" | "seed" => Ok(RnaReadHitSelection::SeedPassed),
        "aligned" => Ok(RnaReadHitSelection::Aligned),
        other => Err(format!(
            "Unsupported hit selection '{other}', expected all|seed_passed|aligned"
        )),
    }
}

pub(super) fn parse_rna_read_gene_support_complete_rule(
    raw: &str,
) -> Result<RnaReadGeneSupportCompleteRule, String> {
    match raw.trim().to_ascii_lowercase().as_str() {
        "near" => Ok(RnaReadGeneSupportCompleteRule::Near),
        "strict" => Ok(RnaReadGeneSupportCompleteRule::Strict),
        "exact" => Ok(RnaReadGeneSupportCompleteRule::Exact),
        other => Err(format!(
            "Unsupported RNA-read gene-support complete rule '{other}', expected near|strict|exact"
        )),
    }
}

pub(super) fn parse_rna_read_gene_support_audit_cohort_filter(
    raw: &str,
) -> Result<RnaReadGeneSupportAuditCohortFilter, String> {
    match raw.trim().to_ascii_lowercase().as_str() {
        "all" => Ok(RnaReadGeneSupportAuditCohortFilter::All),
        "accepted" => Ok(RnaReadGeneSupportAuditCohortFilter::Accepted),
        "fragment" => Ok(RnaReadGeneSupportAuditCohortFilter::Fragment),
        "complete" => Ok(RnaReadGeneSupportAuditCohortFilter::Complete),
        "rejected" => Ok(RnaReadGeneSupportAuditCohortFilter::Rejected),
        other => Err(format!(
            "Unsupported RNA-read gene-support cohort filter '{other}', expected all|accepted|fragment|complete|rejected"
        )),
    }
}

pub(super) fn parse_rna_read_alignment_effect_filter(
    raw: &str,
) -> Result<RnaReadAlignmentInspectionEffectFilter, String> {
    match raw.trim().to_ascii_lowercase().as_str() {
        "all_aligned" | "all-aligned" | "all" => {
            Ok(RnaReadAlignmentInspectionEffectFilter::AllAligned)
        }
        "confirmed_only" | "confirmed-only" | "confirmed" => {
            Ok(RnaReadAlignmentInspectionEffectFilter::ConfirmedOnly)
        }
        "disagreement_only" | "disagreement-only" | "disagreement" => {
            Ok(RnaReadAlignmentInspectionEffectFilter::DisagreementOnly)
        }
        "reassigned_only" | "reassigned-only" | "reassigned" => {
            Ok(RnaReadAlignmentInspectionEffectFilter::ReassignedOnly)
        }
        "no_phase1_only" | "no-phase1-only" | "no_phase1" | "no-phase1" => {
            Ok(RnaReadAlignmentInspectionEffectFilter::NoPhase1Only)
        }
        "selected_only" | "selected-only" | "selected" => {
            Ok(RnaReadAlignmentInspectionEffectFilter::SelectedOnly)
        }
        other => Err(format!(
            "Unsupported RNA-read alignment effect filter '{other}', expected all_aligned|confirmed_only|disagreement_only|reassigned_only|no_phase1_only|selected_only"
        )),
    }
}

pub(super) fn parse_rna_read_alignment_sort_key(
    raw: &str,
) -> Result<RnaReadAlignmentInspectionSortKey, String> {
    match raw.trim().to_ascii_lowercase().as_str() {
        "rank" => Ok(RnaReadAlignmentInspectionSortKey::Rank),
        "identity" => Ok(RnaReadAlignmentInspectionSortKey::Identity),
        "coverage" => Ok(RnaReadAlignmentInspectionSortKey::Coverage),
        "score" => Ok(RnaReadAlignmentInspectionSortKey::Score),
        other => Err(format!(
            "Unsupported RNA-read alignment sort key '{other}', expected rank|identity|coverage|score"
        )),
    }
}

pub(super) fn parse_rna_read_score_density_variant(
    raw: &str,
) -> Result<RnaReadScoreDensityVariant, String> {
    match raw.trim().to_ascii_lowercase().as_str() {
        "all_scored" | "all-scored" | "all" => Ok(RnaReadScoreDensityVariant::AllScored),
        "composite_seed_gate"
        | "composite-seed-gate"
        | "composite_gate"
        | "composite-gate"
        | "composite" => Ok(RnaReadScoreDensityVariant::CompositeSeedGate),
        other => Err(format!(
            "Unsupported RNA-read score-density variant '{other}', expected all_scored|composite_seed_gate"
        )),
    }
}

pub(super) fn parse_rna_read_record_indices(raw: &str) -> Result<Vec<usize>, String> {
    let mut indices = raw
        .split(',')
        .map(str::trim)
        .filter(|token| !token.is_empty())
        .map(|token| {
            token.parse::<usize>().map_err(|e| {
                format!("Invalid record index '{token}' (expected comma-separated non-negative integers): {e}")
            })
        })
        .collect::<Result<Vec<_>, _>>()?;
    if indices.is_empty() {
        return Err(
            "Invalid --record-indices value: expected comma-separated non-negative integers"
                .to_string(),
        );
    }
    indices.sort_unstable();
    indices.dedup();
    Ok(indices)
}

pub(super) fn parse_rna_read_score_density_scale(
    raw: &str,
) -> Result<RnaReadScoreDensityScale, String> {
    match raw.trim().to_ascii_lowercase().as_str() {
        "linear" | "lin" => Ok(RnaReadScoreDensityScale::Linear),
        "log" | "log1p" => Ok(RnaReadScoreDensityScale::Log),
        other => Err(format!(
            "Unsupported score-density scale '{other}', expected linear|log"
        )),
    }
}

fn parse_positive_usize_token(raw: &str, label: &str) -> Result<usize, String> {
    let parsed = raw
        .trim()
        .parse::<usize>()
        .map_err(|e| format!("Invalid {label} value '{raw}': {e}"))?;
    if parsed == 0 {
        return Err(format!("{label} must be >= 1"));
    }
    Ok(parsed)
}

fn parse_exon_skip_interval_1based(raw: &str, context: &str) -> Result<SplicingRange, String> {
    let trimmed = raw.trim();
    let (left, right) = trimmed
        .split_once("..")
        .or_else(|| trimmed.split_once(':'))
        .ok_or_else(|| {
            format!(
                "Invalid interval '{raw}' for {context}; expected START..END (1-based inclusive)"
            )
        })?;
    let start_1based = left.trim().parse::<usize>().map_err(|e| {
        format!(
            "Invalid interval start '{}' for {context}: {e}",
            left.trim()
        )
    })?;
    let end_1based = right
        .trim()
        .parse::<usize>()
        .map_err(|e| format!("Invalid interval end '{}' for {context}: {e}", right.trim()))?;
    if start_1based == 0 || end_1based < start_1based {
        return Err(format!(
            "Invalid interval '{raw}' for {context}: expected 1-based START <= END"
        ));
    }
    Ok(SplicingRange {
        start_1based,
        end_1based,
    })
}

fn parse_exon_skip_return_kind(raw: &str) -> Result<ExonSkipReturnKind, String> {
    match raw.trim().to_ascii_lowercase().replace('-', "_").as_str() {
        "genbank" | "gb" | "genbank_entry" | "adjusted_genbank" => Ok(ExonSkipReturnKind::Genbank),
        "cdna_fasta" | "cdna" | "mrna_fasta" | "transcript_fasta" => {
            Ok(ExonSkipReturnKind::CdnaFasta)
        }
        "amino_acid_sequence" | "amino_acid" | "aa" | "protein_sequence" | "protein" => {
            Ok(ExonSkipReturnKind::AminoAcidSequence)
        }
        "amino_acid_fasta" | "aa_fasta" | "protein_fasta" => Ok(ExonSkipReturnKind::AminoAcidFasta),
        other => Err(format!(
            "Unsupported exon-skip --return value '{other}', expected genbank|cdna_fasta|amino_acid_sequence|amino_acid_fasta"
        )),
    }
}

pub(super) fn parse_transcripts_command(tokens: &[String]) -> Result<ShellCommand, String> {
    if tokens.len() < 2 {
        return Err(
            "transcripts requires a subcommand: derive, exon-skip-plan, exon-skip-materialize, or residue-genomic-coordinates".to_string(),
        );
    }
    match tokens[1].as_str() {
        "derive" => {
            if tokens.len() < 3 {
                return Err(
                    "transcripts derive requires SEQ_ID [--feature-id N ...] [--scope SCOPE] [--output-prefix PREFIX]"
                        .to_string(),
                );
            }
            let seq_id = tokens[2].trim().to_string();
            if seq_id.is_empty() {
                return Err("transcripts derive SEQ_ID must not be empty".to_string());
            }
            let mut feature_ids: Vec<usize> = vec![];
            let mut scope: Option<SplicingScopePreset> = None;
            let mut output_prefix: Option<String> = None;
            let mut idx = 3usize;
            while idx < tokens.len() {
                match tokens[idx].as_str() {
                    "--feature-id" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--feature-id",
                            "transcripts derive",
                        )?;
                        let parsed = raw.parse::<usize>().map_err(|e| {
                            format!(
                                "Invalid --feature-id value '{}' for transcripts derive: {e}",
                                raw
                            )
                        })?;
                        feature_ids.push(parsed);
                    }
                    "--scope" => {
                        let raw =
                            parse_option_path(tokens, &mut idx, "--scope", "transcripts derive")?;
                        scope = Some(parse_splicing_scope_preset(&raw)?);
                    }
                    "--output-prefix" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--output-prefix",
                            "transcripts derive",
                        )?;
                        let trimmed = raw.trim();
                        output_prefix = if trimmed.is_empty() {
                            None
                        } else {
                            Some(trimmed.to_string())
                        };
                    }
                    other => {
                        return Err(format!("Unknown option '{}' for transcripts derive", other));
                    }
                }
            }
            if scope.is_some() && feature_ids.len() != 1 {
                return Err(
                    "transcripts derive --scope requires exactly one --feature-id seed".to_string(),
                );
            }
            Ok(ShellCommand::TranscriptsDerive {
                seq_id,
                feature_ids,
                scope,
                output_prefix,
            })
        }
        "exon-skip-plan" => {
            if tokens.len() < 3 {
                return Err(
                    "transcripts exon-skip-plan requires SEQ_ID --feature-id N [--skip exon_2|START..END ...] [--overlap START..END ...] [--length-mod3 0|1|2] [--coding-mod3 0|1|2] [--coding-context utr-only|cds-only|mixed-utr-cds] [--phase-entry codon-boundary|split-codon|split-codon-1|split-codon-2] [--feature-query-json JSON] [--plan-id ID]"
                        .to_string(),
                );
            }
            let seq_id = tokens[2].trim().to_string();
            if seq_id.is_empty() {
                return Err("transcripts exon-skip-plan SEQ_ID must not be empty".to_string());
            }
            let mut transcript_feature_id: Option<usize> = None;
            let mut manual_ids: Vec<String> = vec![];
            let mut explicit_intervals: Vec<SplicingRange> = vec![];
            let mut selection_intervals: Vec<SplicingRange> = vec![];
            let mut feature_queries: Vec<SequenceFeatureQuery> = vec![];
            let mut length_mod3_values: Vec<u8> = vec![];
            let mut coding_mod3_values: Vec<u8> = vec![];
            let mut coding_contexts: Vec<String> = vec![];
            let mut phase_entry_kinds: Vec<String> = vec![];
            let mut plan_id: Option<String> = None;
            let mut idx = 3usize;
            while idx < tokens.len() {
                match tokens[idx].as_str() {
                    "--feature-id" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--feature-id",
                            "transcripts exon-skip-plan",
                        )?;
                        let parsed = raw.parse::<usize>().map_err(|e| {
                            format!(
                                "Invalid --feature-id value '{}' for transcripts exon-skip-plan: {e}",
                                raw
                            )
                        })?;
                        transcript_feature_id = Some(parsed);
                    }
                    "--skip" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--skip",
                            "transcripts exon-skip-plan",
                        )?;
                        if raw.contains("..") || raw.contains(':') {
                            explicit_intervals.push(parse_exon_skip_interval_1based(
                                &raw,
                                "transcripts exon-skip-plan --skip",
                            )?);
                        } else {
                            let trimmed = raw.trim();
                            if trimmed.is_empty() {
                                return Err("transcripts exon-skip-plan --skip must not be empty"
                                    .to_string());
                            }
                            manual_ids.push(trimmed.to_string());
                        }
                    }
                    "--overlap" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--overlap",
                            "transcripts exon-skip-plan",
                        )?;
                        selection_intervals.push(parse_exon_skip_interval_1based(
                            &raw,
                            "transcripts exon-skip-plan --overlap",
                        )?);
                    }
                    "--feature-query-json" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--feature-query-json",
                            "transcripts exon-skip-plan",
                        )?;
                        let mut query: SequenceFeatureQuery =
                            serde_json::from_str(&raw).map_err(|e| {
                                format!(
                                    "Invalid --feature-query-json for transcripts exon-skip-plan: {e}"
                                )
                        })?;
                        query.seq_id = seq_id.clone();
                        feature_queries.push(query);
                    }
                    "--length-mod3" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--length-mod3",
                            "transcripts exon-skip-plan",
                        )?;
                        for value in raw.split(',') {
                            let value = value.trim();
                            if value.is_empty() {
                                continue;
                            }
                            let parsed = value.parse::<u8>().map_err(|e| {
                                format!(
                                    "Invalid --length-mod3 value '{}' for transcripts exon-skip-plan: {e}",
                                    value
                                )
                            })?;
                            if parsed > 2 {
                                return Err(format!(
                                    "Invalid --length-mod3 value '{}' for transcripts exon-skip-plan: expected 0, 1, or 2",
                                    value
                                ));
                            }
                            length_mod3_values.push(parsed);
                        }
                    }
                    "--phase-entry" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--phase-entry",
                            "transcripts exon-skip-plan",
                        )?;
                        for value in raw.split(',') {
                            let trimmed = value.trim();
                            if trimmed.is_empty() {
                                continue;
                            }
                            phase_entry_kinds.push(trimmed.to_string());
                        }
                    }
                    "--coding-mod3" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--coding-mod3",
                            "transcripts exon-skip-plan",
                        )?;
                        for value in raw.split(',') {
                            let value = value.trim();
                            if value.is_empty() {
                                continue;
                            }
                            let parsed = value.parse::<u8>().map_err(|e| {
                                format!(
                                    "Invalid --coding-mod3 value '{}' for transcripts exon-skip-plan: {e}",
                                    value
                                )
                            })?;
                            if parsed > 2 {
                                return Err(format!(
                                    "Invalid --coding-mod3 value '{}' for transcripts exon-skip-plan: expected 0, 1, or 2",
                                    value
                                ));
                            }
                            coding_mod3_values.push(parsed);
                        }
                    }
                    "--coding-context" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--coding-context",
                            "transcripts exon-skip-plan",
                        )?;
                        for value in raw.split(',') {
                            let trimmed = value.trim();
                            if trimmed.is_empty() {
                                continue;
                            }
                            coding_contexts.push(trimmed.to_string());
                        }
                    }
                    "--plan-id" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--plan-id",
                            "transcripts exon-skip-plan",
                        )?;
                        let trimmed = raw.trim();
                        plan_id = if trimmed.is_empty() {
                            None
                        } else {
                            Some(trimmed.to_string())
                        };
                    }
                    other => {
                        return Err(format!(
                            "Unknown option '{}' for transcripts exon-skip-plan",
                            other
                        ));
                    }
                }
            }
            let transcript_feature_id = transcript_feature_id
                .ok_or_else(|| "transcripts exon-skip-plan requires --feature-id N".to_string())?;
            let mut criteria: Vec<ExonSkipSelectionCriterion> = vec![];
            if !manual_ids.is_empty() {
                criteria.push(ExonSkipSelectionCriterion::ManualExonIds {
                    candidate_ids: manual_ids,
                });
            }
            if !explicit_intervals.is_empty() {
                criteria.push(ExonSkipSelectionCriterion::ExplicitIntervals {
                    intervals_1based: explicit_intervals,
                });
            }
            for interval in selection_intervals {
                criteria.push(ExonSkipSelectionCriterion::CurrentMapSelection {
                    start_1based: interval.start_1based,
                    end_1based: interval.end_1based,
                });
            }
            for query in feature_queries {
                criteria.push(ExonSkipSelectionCriterion::FeatureOverlap { query });
            }
            if !length_mod3_values.is_empty() {
                length_mod3_values.sort_unstable();
                length_mod3_values.dedup();
                criteria.push(ExonSkipSelectionCriterion::LengthMod3 {
                    values: length_mod3_values,
                });
            }
            if !coding_mod3_values.is_empty() {
                coding_mod3_values.sort_unstable();
                coding_mod3_values.dedup();
                criteria.push(ExonSkipSelectionCriterion::CodingMod3 {
                    values: coding_mod3_values,
                });
            }
            if !coding_contexts.is_empty() {
                coding_contexts.sort_unstable();
                coding_contexts.dedup();
                criteria.push(ExonSkipSelectionCriterion::CodingContext {
                    contexts: coding_contexts,
                });
            }
            if !phase_entry_kinds.is_empty() {
                phase_entry_kinds.sort_unstable();
                phase_entry_kinds.dedup();
                criteria.push(ExonSkipSelectionCriterion::CdsPhaseEntryKind {
                    kinds: phase_entry_kinds,
                });
            }
            Ok(ShellCommand::TranscriptsExonSkipPlan {
                seq_id,
                transcript_feature_id,
                criteria,
                plan_id,
            })
        }
        "exon-skip-materialize" => {
            if tokens.len() < 3 {
                return Err(
                    "transcripts exon-skip-materialize requires PLAN_ID [--candidate-id ID ...] [--output-prefix PREFIX] [--return genbank|cdna_fasta|amino_acid_sequence|amino_acid_fasta ...]"
                        .to_string(),
                );
            }
            let plan_id = tokens[2].trim().to_string();
            if plan_id.is_empty() {
                return Err(
                    "transcripts exon-skip-materialize PLAN_ID must not be empty".to_string(),
                );
            }
            let mut selected_candidate_ids: Vec<String> = vec![];
            let mut output_prefix: Option<String> = None;
            let mut return_kinds: Vec<ExonSkipReturnKind> = vec![];
            let mut idx = 3usize;
            while idx < tokens.len() {
                match tokens[idx].as_str() {
                    "--candidate-id" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--candidate-id",
                            "transcripts exon-skip-materialize",
                        )?;
                        let trimmed = raw.trim();
                        if trimmed.is_empty() {
                            return Err(
                                "transcripts exon-skip-materialize --candidate-id must not be empty"
                                    .to_string(),
                            );
                        }
                        selected_candidate_ids.push(trimmed.to_string());
                    }
                    "--output-prefix" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--output-prefix",
                            "transcripts exon-skip-materialize",
                        )?;
                        let trimmed = raw.trim();
                        output_prefix = if trimmed.is_empty() {
                            None
                        } else {
                            Some(trimmed.to_string())
                        };
                    }
                    "--return" | "--return-kind" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--return",
                            "transcripts exon-skip-materialize",
                        )?;
                        for value in raw.split(',') {
                            let trimmed = value.trim();
                            if trimmed.is_empty() {
                                continue;
                            }
                            return_kinds.push(parse_exon_skip_return_kind(trimmed)?);
                        }
                    }
                    other => {
                        return Err(format!(
                            "Unknown option '{}' for transcripts exon-skip-materialize",
                            other
                        ));
                    }
                }
            }
            selected_candidate_ids.sort();
            selected_candidate_ids.dedup();
            return_kinds.sort_by_key(|kind| kind.as_str());
            return_kinds.dedup();
            Ok(ShellCommand::TranscriptsExonSkipMaterialize {
                plan_id,
                selected_candidate_ids,
                output_prefix,
                return_kinds,
            })
        }
        "residue-genomic-coordinates" | "residue-coordinates" | "protein-residue-coordinates" => {
            if tokens.len() < 4 {
                return Err(
                    "transcripts residue-genomic-coordinates requires SEQ_ID RESIDUE_START [RESIDUE_END] [--transcript ID]"
                        .to_string(),
                );
            }
            let seq_id = tokens[2].trim().to_string();
            if seq_id.is_empty() {
                return Err(
                    "transcripts residue-genomic-coordinates SEQ_ID must not be empty".to_string(),
                );
            }
            let residue_start_1based = parse_positive_usize_token(&tokens[3], "RESIDUE_START")?;
            let mut residue_end_1based = residue_start_1based;
            let mut transcript_id: Option<String> = None;
            let mut idx = 4usize;
            if idx < tokens.len() && !tokens[idx].starts_with("--") {
                residue_end_1based = parse_positive_usize_token(&tokens[idx], "RESIDUE_END")?;
                idx += 1;
            }
            while idx < tokens.len() {
                match tokens[idx].as_str() {
                    "--transcript" | "--transcript-id" => {
                        transcript_id = Some(parse_option_path(
                            tokens,
                            &mut idx,
                            "--transcript",
                            "transcripts residue-genomic-coordinates",
                        )?);
                    }
                    other => {
                        return Err(format!(
                            "Unknown option '{other}' for transcripts residue-genomic-coordinates"
                        ));
                    }
                }
            }
            if residue_end_1based < residue_start_1based {
                return Err(format!(
                    "RESIDUE_END {residue_end_1based} is before RESIDUE_START {residue_start_1based}"
                ));
            }
            Ok(ShellCommand::TranscriptsResidueGenomicCoordinates {
                seq_id,
                transcript_id,
                residue_start_1based,
                residue_end_1based,
            })
        }
        other => Err(format!(
            "Unknown transcripts subcommand '{}' (expected derive or residue-genomic-coordinates)",
            other
        )),
    }
}

fn parse_dotplot_preview(args: &[String]) -> Result<ShellCommand, String> {
    let (query_id, options) = match args.split_first() {
        Some((id, options)) if !id.starts_with("--") => (Some(id.trim().to_owned()), options),
        _ => (None, args),
    };
    let mut query_text = None;
    let mut reference_id = None;
    let mut reference_text = None;
    let mut query_span = FeatureQueryOptionState::default();
    let mut reference_span = FeatureQueryOptionState::default();
    let mut mode = None;
    let mut word_size = 12;
    let mut step_bp = 2;
    let mut max_mismatches = 0;
    let mut tile_bp = None;
    let mut flex = crate::engine::FlexibilityPreviewOptions::default();
    let mut path = None;
    let mut seen = std::collections::BTreeSet::new();
    for pair in options.chunks(2) {
        let flag = match pair[0].as_str() {
            "--ref-seq" => "--reference-seq",
            "--reference-text" => "--reference-sequence-text",
            "--step-bp" => "--step",
            name => name,
        };
        if !seen.insert(flag) {
            return Err(format!("Duplicate {flag} for dotplot preview"));
        }
        let value = pair
            .get(1)
            .filter(|s| !s.trim().is_empty() && !s.starts_with("--"))
            .ok_or_else(|| format!("Missing value for {flag} in dotplot preview"))?;
        let number = || parse_usize_option_value(value, flag);
        match flag {
            "--sequence-text" => query_text = Some(value.clone()),
            "--reference-seq" => reference_id = Some(value.trim().to_owned()),
            "--reference-sequence-text" => reference_text = Some(value.clone()),
            "--start" => query_span.start_arg = Some(number()?),
            "--end" => query_span.end_arg = Some(number()?),
            "--ref-start" => reference_span.start_arg = Some(number()?),
            "--ref-end" => reference_span.end_arg = Some(number()?),
            "--mode" => mode = Some(parse_dotplot_mode(value)?),
            "--word-size" => word_size = number()?,
            "--step" => step_bp = number()?,
            "--max-mismatches" => max_mismatches = number()?,
            "--tile-bp" => tile_bp = Some(number()?),
            "--flex-model" => flex.model = parse_flexibility_model(value)?,
            "--flex-bin-bp" => flex.bin_bp = number()?,
            "--flex-smoothing-bp" => flex.smoothing_bp = Some(number()?),
            "--output" => path = Some(value.clone()),
            _ => return Err(format!("Unknown option '{flag}' for dotplot preview")),
        }
    }
    let operand = |id, text, span| {
        build_sequence_scan_target_from_alignment_state(
            id,
            text,
            InlineSequenceTopology::Linear,
            None,
            span,
            "dotplot preview",
        )
    };
    let query = operand(query_id, query_text, query_span)?;
    let reference = if reference_id.is_some() || reference_text.is_some() {
        Some(operand(reference_id, reference_text, reference_span)?)
    } else {
        if reference_span.start_arg.is_some() || reference_span.end_arg.is_some() {
            return Err("Reference coordinates require a reference operand".into());
        }
        None
    };
    let flex = if seen.contains("--flex-model") {
        Some(flex)
    } else if seen.contains("--flex-bin-bp") || seen.contains("--flex-smoothing-bp") {
        return Err("Dotplot profile settings require --flex-model at_richness|at_skew".into());
    } else {
        None
    };
    let op = Operation::PreviewDotplot {
        request: Box::new(crate::engine::DotplotPreviewRequest {
            query,
            reference,
            mode,
            word_size,
            step_bp,
            max_mismatches,
            tile_bp,
            flex,
        }),
        path,
    };
    Ok(ShellCommand::Op {
        payload: serde_json::to_string(&op).map_err(|e| e.to_string())?,
    })
}

pub(super) fn parse_dotplot_command(tokens: &[String]) -> Result<ShellCommand, String> {
    if tokens.len() < 2 {
        return Err(
            "dotplot requires a subcommand: preview, compute, overlay-compute, list, show, render-svg"
                .to_string(),
        );
    }
    match tokens[1].as_str() {
        "preview" => parse_dotplot_preview(&tokens[2..]),
        "compute" => {
            if tokens.len() < 3 {
                return Err(
                    "dotplot compute requires SEQ_ID [--reference-seq REF_SEQ_ID] [--start N] [--end N] [--ref-start N] [--ref-end N] [--mode MODE] [--word-size N] [--step N] [--max-mismatches N] [--tile-bp N] [--id DOTPLOT_ID]"
                        .to_string(),
                );
            }
            let seq_id = tokens[2].trim().to_string();
            if seq_id.is_empty() {
                return Err("dotplot compute SEQ_ID must not be empty".to_string());
            }
            let mut reference_seq_id: Option<String> = None;
            let mut span_start_0based: Option<usize> = None;
            let mut span_end_0based: Option<usize> = None;
            let mut reference_span_start_0based: Option<usize> = None;
            let mut reference_span_end_0based: Option<usize> = None;
            let mut mode = DotplotMode::SelfForward;
            let mut word_size = 12usize;
            let mut step_bp = 2usize;
            let mut max_mismatches = 0usize;
            let mut tile_bp: Option<usize> = None;
            let mut dotplot_id: Option<String> = None;
            let mut idx = 3usize;
            while idx < tokens.len() {
                match tokens[idx].as_str() {
                    "--reference-seq" | "--ref-seq" => {
                        let flag = tokens[idx].clone();
                        let raw = parse_option_path(tokens, &mut idx, &flag, "dotplot compute")?;
                        let trimmed = raw.trim();
                        if trimmed.is_empty() {
                            return Err(format!("{flag} requires a non-empty sequence id"));
                        }
                        reference_seq_id = Some(trimmed.to_string());
                    }
                    "--start" => {
                        let raw =
                            parse_option_path(tokens, &mut idx, "--start", "dotplot compute")?;
                        span_start_0based = Some(raw.parse::<usize>().map_err(|e| {
                            format!("Invalid --start value '{raw}' for dotplot compute: {e}")
                        })?);
                    }
                    "--end" => {
                        let raw = parse_option_path(tokens, &mut idx, "--end", "dotplot compute")?;
                        span_end_0based = Some(raw.parse::<usize>().map_err(|e| {
                            format!("Invalid --end value '{raw}' for dotplot compute: {e}")
                        })?);
                    }
                    "--ref-start" => {
                        let raw =
                            parse_option_path(tokens, &mut idx, "--ref-start", "dotplot compute")?;
                        reference_span_start_0based = Some(raw.parse::<usize>().map_err(|e| {
                            format!("Invalid --ref-start value '{raw}' for dotplot compute: {e}")
                        })?);
                    }
                    "--ref-end" => {
                        let raw =
                            parse_option_path(tokens, &mut idx, "--ref-end", "dotplot compute")?;
                        reference_span_end_0based = Some(raw.parse::<usize>().map_err(|e| {
                            format!("Invalid --ref-end value '{raw}' for dotplot compute: {e}")
                        })?);
                    }
                    "--mode" => {
                        let raw = parse_option_path(tokens, &mut idx, "--mode", "dotplot compute")?;
                        mode = parse_dotplot_mode(&raw)?;
                    }
                    "--word-size" => {
                        let raw =
                            parse_option_path(tokens, &mut idx, "--word-size", "dotplot compute")?;
                        word_size = raw.parse::<usize>().map_err(|e| {
                            format!("Invalid --word-size value '{raw}' for dotplot compute: {e}")
                        })?;
                    }
                    "--step" | "--step-bp" => {
                        let flag = tokens[idx].clone();
                        let raw = parse_option_path(tokens, &mut idx, &flag, "dotplot compute")?;
                        step_bp = raw.parse::<usize>().map_err(|e| {
                            format!("Invalid {flag} value '{raw}' for dotplot compute: {e}")
                        })?;
                    }
                    "--max-mismatches" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--max-mismatches",
                            "dotplot compute",
                        )?;
                        max_mismatches = raw.parse::<usize>().map_err(|e| {
                            format!(
                                "Invalid --max-mismatches value '{raw}' for dotplot compute: {e}"
                            )
                        })?;
                    }
                    "--tile-bp" => {
                        let raw =
                            parse_option_path(tokens, &mut idx, "--tile-bp", "dotplot compute")?;
                        tile_bp = Some(raw.parse::<usize>().map_err(|e| {
                            format!("Invalid --tile-bp value '{raw}' for dotplot compute: {e}")
                        })?);
                    }
                    "--id" => {
                        let raw = parse_option_path(tokens, &mut idx, "--id", "dotplot compute")?;
                        dotplot_id = Some(raw);
                    }
                    other => {
                        return Err(format!("Unknown option '{other}' for dotplot compute"));
                    }
                }
            }
            Ok(ShellCommand::DotplotCompute {
                seq_id,
                reference_seq_id,
                span_start_0based,
                span_end_0based,
                reference_span_start_0based,
                reference_span_end_0based,
                mode,
                word_size,
                step_bp,
                max_mismatches,
                tile_bp,
                dotplot_id,
            })
        }
        "overlay-compute" => {
            if tokens.len() < 3 {
                return Err(
                    "dotplot overlay-compute requires OWNER_SEQ_ID [--reference-seq REF_SEQ_ID] --query-spec JSON_OR_@FILE [--query-spec JSON_OR_@FILE ...] [--ref-start N] [--ref-end N] [--word-size N] [--step N] [--max-mismatches N] [--tile-bp N] [--id DOTPLOT_ID]"
                        .to_string(),
                );
            }
            let owner_seq_id = tokens[2].trim().to_string();
            if owner_seq_id.is_empty() {
                return Err("dotplot overlay-compute OWNER_SEQ_ID must not be empty".to_string());
            }
            let mut reference_seq_id: Option<String> = None;
            let mut reference_span_start_0based: Option<usize> = None;
            let mut reference_span_end_0based: Option<usize> = None;
            let mut queries: Vec<DotplotOverlayQuerySpec> = vec![];
            let mut word_size = 12usize;
            let mut step_bp = 2usize;
            let mut max_mismatches = 0usize;
            let mut tile_bp: Option<usize> = None;
            let mut dotplot_id: Option<String> = None;
            let mut idx = 3usize;
            while idx < tokens.len() {
                match tokens[idx].as_str() {
                    "--reference-seq" | "--ref-seq" => {
                        let flag = tokens[idx].clone();
                        let raw =
                            parse_option_path(tokens, &mut idx, &flag, "dotplot overlay-compute")?;
                        let trimmed = raw.trim();
                        if trimmed.is_empty() {
                            return Err(format!("{flag} requires a non-empty sequence id"));
                        }
                        reference_seq_id = Some(trimmed.to_string());
                    }
                    "--query-spec" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--query-spec",
                            "dotplot overlay-compute",
                        )?;
                        let parsed = parse_required_json_payload::<DotplotOverlayQuerySpec>(
                            &raw,
                            "dotplot overlay query spec",
                        )?;
                        queries.push(parsed);
                    }
                    "--ref-start" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--ref-start",
                            "dotplot overlay-compute",
                        )?;
                        reference_span_start_0based = Some(raw.parse::<usize>().map_err(|e| {
                            format!(
                                "Invalid --ref-start value '{raw}' for dotplot overlay-compute: {e}"
                            )
                        })?);
                    }
                    "--ref-end" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--ref-end",
                            "dotplot overlay-compute",
                        )?;
                        reference_span_end_0based = Some(raw.parse::<usize>().map_err(|e| {
                            format!(
                                "Invalid --ref-end value '{raw}' for dotplot overlay-compute: {e}"
                            )
                        })?);
                    }
                    "--word-size" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--word-size",
                            "dotplot overlay-compute",
                        )?;
                        word_size = raw.parse::<usize>().map_err(|e| {
                            format!(
                                "Invalid --word-size value '{raw}' for dotplot overlay-compute: {e}"
                            )
                        })?;
                    }
                    "--step" | "--step-bp" => {
                        let flag = tokens[idx].clone();
                        let raw =
                            parse_option_path(tokens, &mut idx, &flag, "dotplot overlay-compute")?;
                        step_bp = raw.parse::<usize>().map_err(|e| {
                            format!("Invalid {flag} value '{raw}' for dotplot overlay-compute: {e}")
                        })?;
                    }
                    "--max-mismatches" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--max-mismatches",
                            "dotplot overlay-compute",
                        )?;
                        max_mismatches = raw.parse::<usize>().map_err(|e| {
                            format!(
                                "Invalid --max-mismatches value '{raw}' for dotplot overlay-compute: {e}"
                            )
                        })?;
                    }
                    "--tile-bp" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--tile-bp",
                            "dotplot overlay-compute",
                        )?;
                        tile_bp = Some(raw.parse::<usize>().map_err(|e| {
                            format!(
                                "Invalid --tile-bp value '{raw}' for dotplot overlay-compute: {e}"
                            )
                        })?);
                    }
                    "--id" => {
                        let raw =
                            parse_option_path(tokens, &mut idx, "--id", "dotplot overlay-compute")?;
                        dotplot_id = Some(raw);
                    }
                    other => {
                        return Err(format!(
                            "Unknown option '{other}' for dotplot overlay-compute"
                        ));
                    }
                }
            }
            if queries.is_empty() {
                return Err(
                    "dotplot overlay-compute requires at least one --query-spec JSON_OR_@FILE"
                        .to_string(),
                );
            }
            Ok(ShellCommand::DotplotOverlayCompute {
                owner_seq_id,
                reference_seq_id,
                reference_span_start_0based,
                reference_span_end_0based,
                queries,
                word_size,
                step_bp,
                max_mismatches,
                tile_bp,
                dotplot_id,
            })
        }
        "list" => {
            if tokens.len() > 3 {
                return Err("dotplot list expects at most one optional SEQ_ID".to_string());
            }
            let seq_id = if tokens.len() == 3 {
                let value = tokens[2].trim();
                if value.is_empty() {
                    None
                } else {
                    Some(value.to_string())
                }
            } else {
                None
            };
            Ok(ShellCommand::DotplotList { seq_id })
        }
        "show" => {
            if tokens.len() != 3 {
                return Err("dotplot show requires DOTPLOT_ID".to_string());
            }
            Ok(ShellCommand::DotplotShow {
                dotplot_id: tokens[2].clone(),
            })
        }
        "render-svg" => {
            if tokens.len() < 5 {
                return Err(
                    "dotplot render-svg requires SEQ_ID DOTPLOT_ID OUTPUT.svg [--flex-track ID] [--display-threshold N] [--intensity-gain N] [--overlay-x-axis percent_length|left_aligned_bp|right_aligned_bp|shared_exon_anchor|query_anchor_bp] [--overlay-anchor-exon START..END]"
                        .to_string(),
                );
            }
            let seq_id = tokens[2].trim();
            let dotplot_id = tokens[3].trim();
            if seq_id.is_empty() {
                return Err("dotplot render-svg requires non-empty SEQ_ID".to_string());
            }
            if dotplot_id.is_empty() {
                return Err("dotplot render-svg requires non-empty DOTPLOT_ID".to_string());
            }
            let output = tokens[4].clone();
            let mut flex_track_id: Option<String> = None;
            let mut display_density_threshold: Option<f32> = None;
            let mut display_intensity_gain: Option<f32> = None;
            let mut overlay_x_axis_mode = DotplotOverlayXAxisMode::PercentLength;
            let mut overlay_anchor_exon: Option<DotplotOverlayAnchorExonRef> = None;
            let mut idx = 5usize;
            while idx < tokens.len() {
                match tokens[idx].as_str() {
                    "--flex-track" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--flex-track",
                            "dotplot render-svg",
                        )?;
                        let trimmed = raw.trim();
                        if !trimmed.is_empty() {
                            flex_track_id = Some(trimmed.to_string());
                        }
                    }
                    "--display-threshold" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--display-threshold",
                            "dotplot render-svg",
                        )?;
                        display_density_threshold = Some(raw.parse::<f32>().map_err(|e| {
                            format!(
                                "Invalid --display-threshold value '{raw}' for dotplot render-svg: {e}"
                            )
                        })?);
                    }
                    "--intensity-gain" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--intensity-gain",
                            "dotplot render-svg",
                        )?;
                        display_intensity_gain = Some(raw.parse::<f32>().map_err(|e| {
                            format!(
                                "Invalid --intensity-gain value '{raw}' for dotplot render-svg: {e}"
                            )
                        })?);
                    }
                    "--overlay-x-axis" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--overlay-x-axis",
                            "dotplot render-svg",
                        )?;
                        overlay_x_axis_mode = match raw.trim() {
                            "percent_length" => DotplotOverlayXAxisMode::PercentLength,
                            "left_aligned_bp" => DotplotOverlayXAxisMode::LeftAlignedBp,
                            "right_aligned_bp" => DotplotOverlayXAxisMode::RightAlignedBp,
                            "shared_exon_anchor" => DotplotOverlayXAxisMode::SharedExonAnchor,
                            "query_anchor_bp" => DotplotOverlayXAxisMode::QueryAnchorBp,
                            other => {
                                return Err(format!(
                                    "Invalid --overlay-x-axis value '{other}' for dotplot render-svg: expected percent_length, left_aligned_bp, right_aligned_bp, shared_exon_anchor, or query_anchor_bp"
                                ));
                            }
                        };
                    }
                    "--overlay-anchor-exon" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--overlay-anchor-exon",
                            "dotplot render-svg",
                        )?;
                        overlay_anchor_exon = Some(DotplotOverlayAnchorExonRef::parse(&raw)?);
                    }
                    other => {
                        return Err(format!("Unknown option '{other}' for dotplot render-svg"));
                    }
                }
            }
            Ok(ShellCommand::RenderDotplotSvg {
                seq_id: seq_id.to_string(),
                dotplot_id: dotplot_id.to_string(),
                output,
                flex_track_id,
                display_density_threshold,
                display_intensity_gain,
                overlay_x_axis_mode,
                overlay_anchor_exon,
            })
        }
        other => Err(format!(
            "Unknown dotplot subcommand '{other}' (expected compute, list, show, render-svg)"
        )),
    }
}

fn parse_flex_preview(args: &[String]) -> Result<ShellCommand, String> {
    let (id, flags) = match args.split_first() {
        Some((id, _)) if id.trim().is_empty() => return Err("Empty flex preview SEQ_ID".into()),
        Some((id, flags)) if !id.starts_with("--") => (Some(id.trim().to_owned()), flags),
        _ => (None, args),
    };
    let mut text = None;
    let mut span = FeatureQueryOptionState::default();
    let mut options = crate::engine::FlexibilityPreviewOptions::default();
    let mut path = None;
    let mut seen = std::collections::BTreeSet::new();
    for pair in flags.chunks(2) {
        let flag = pair[0].as_str();
        if !seen.insert(flag) {
            return Err(format!("Duplicate {flag} for flex preview"));
        }
        let value = pair
            .get(1)
            .filter(|s| !s.trim().is_empty() && !s.starts_with("--"))
            .ok_or_else(|| format!("Missing value for {flag} in flex preview"))?;
        let number = || parse_usize_option_value(value, flag);
        match flag {
            "--sequence-text" => text = Some(value.clone()),
            "--start" => span.start_arg = Some(number()?),
            "--end" => span.end_arg = Some(number()?),
            "--model" => options.model = parse_flexibility_model(value)?,
            "--bin-bp" => options.bin_bp = number()?,
            "--smoothing-bp" => options.smoothing_bp = Some(number()?),
            "--output" => path = Some(value.clone()),
            _ => return Err(format!("Unknown option '{flag}' for flex preview")),
        }
    }
    let target = build_sequence_scan_target_from_alignment_state(
        id,
        text,
        InlineSequenceTopology::Linear,
        None,
        span,
        "flex preview",
    )?;
    let op = Operation::PreviewFlexibilityTrack {
        target: Box::new(target),
        options,
        path,
    };
    Ok(ShellCommand::Op {
        payload: serde_json::to_string(&op).map_err(|e| e.to_string())?,
    })
}

pub(super) fn parse_flex_command(tokens: &[String]) -> Result<ShellCommand, String> {
    if tokens.len() < 2 {
        return Err("flex requires a subcommand: preview, compute, list, show".to_string());
    }
    match tokens[1].as_str() {
        "preview" => parse_flex_preview(&tokens[2..]),
        "compute" => {
            if tokens.len() < 3 {
                return Err(
                    "flex compute requires SEQ_ID [--start N] [--end N] [--model MODEL] [--bin-bp N] [--smoothing-bp N] [--id TRACK_ID]"
                        .to_string(),
                );
            }
            let seq_id = tokens[2].trim().to_string();
            if seq_id.is_empty() {
                return Err("flex compute SEQ_ID must not be empty".to_string());
            }
            let mut span_start_0based: Option<usize> = None;
            let mut span_end_0based: Option<usize> = None;
            let mut model = FlexibilityModel::AtRichness;
            let mut bin_bp = 25usize;
            let mut smoothing_bp: Option<usize> = None;
            let mut track_id: Option<String> = None;
            let mut idx = 3usize;
            while idx < tokens.len() {
                match tokens[idx].as_str() {
                    "--start" => {
                        let raw = parse_option_path(tokens, &mut idx, "--start", "flex compute")?;
                        span_start_0based = Some(raw.parse::<usize>().map_err(|e| {
                            format!("Invalid --start value '{raw}' for flex compute: {e}")
                        })?);
                    }
                    "--end" => {
                        let raw = parse_option_path(tokens, &mut idx, "--end", "flex compute")?;
                        span_end_0based = Some(raw.parse::<usize>().map_err(|e| {
                            format!("Invalid --end value '{raw}' for flex compute: {e}")
                        })?);
                    }
                    "--model" => {
                        let raw = parse_option_path(tokens, &mut idx, "--model", "flex compute")?;
                        model = parse_flexibility_model(&raw)?;
                    }
                    "--bin-bp" => {
                        let raw = parse_option_path(tokens, &mut idx, "--bin-bp", "flex compute")?;
                        bin_bp = raw.parse::<usize>().map_err(|e| {
                            format!("Invalid --bin-bp value '{raw}' for flex compute: {e}")
                        })?;
                    }
                    "--smoothing-bp" => {
                        let raw =
                            parse_option_path(tokens, &mut idx, "--smoothing-bp", "flex compute")?;
                        smoothing_bp = Some(raw.parse::<usize>().map_err(|e| {
                            format!("Invalid --smoothing-bp value '{raw}' for flex compute: {e}")
                        })?);
                    }
                    "--id" => {
                        let raw = parse_option_path(tokens, &mut idx, "--id", "flex compute")?;
                        track_id = Some(raw);
                    }
                    other => return Err(format!("Unknown option '{other}' for flex compute")),
                }
            }
            Ok(ShellCommand::FlexCompute {
                seq_id,
                span_start_0based,
                span_end_0based,
                model,
                bin_bp,
                smoothing_bp,
                track_id,
            })
        }
        "list" => {
            if tokens.len() > 3 {
                return Err("flex list expects at most one optional SEQ_ID".to_string());
            }
            let seq_id = if tokens.len() == 3 {
                let value = tokens[2].trim();
                if value.is_empty() {
                    None
                } else {
                    Some(value.to_string())
                }
            } else {
                None
            };
            Ok(ShellCommand::FlexList { seq_id })
        }
        "show" => {
            if tokens.len() != 3 {
                return Err("flex show requires TRACK_ID".to_string());
            }
            Ok(ShellCommand::FlexShow {
                track_id: tokens[2].clone(),
            })
        }
        other => Err(format!(
            "Unknown flex subcommand '{other}' (expected preview, compute, list, show)"
        )),
    }
}

pub(super) fn parse_splicing_refs_command(tokens: &[String]) -> Result<ShellCommand, String> {
    if tokens.len() < 2 {
        return Err("splicing-refs requires a subcommand: derive".to_string());
    }
    match tokens[1].as_str() {
        "derive" => {
            if tokens.len() < 5 {
                return Err(
                    "splicing-refs derive requires SEQ_ID START_0BASED END_0BASED [--seed-feature-id N] [--scope all_overlapping_any_strand|target_group_any_strand|all_overlapping_target_strand|target_group_target_strand] [--output-prefix PREFIX]"
                        .to_string(),
                );
            }
            let seq_id = tokens[2].trim().to_string();
            if seq_id.is_empty() {
                return Err("splicing-refs derive SEQ_ID must not be empty".to_string());
            }
            let span_start_0based = tokens[3].parse::<usize>().map_err(|e| {
                format!(
                    "Invalid START_0BASED '{}' for splicing-refs derive: {e}",
                    tokens[3]
                )
            })?;
            let span_end_0based = tokens[4].parse::<usize>().map_err(|e| {
                format!(
                    "Invalid END_0BASED '{}' for splicing-refs derive: {e}",
                    tokens[4]
                )
            })?;
            let mut seed_feature_id: Option<usize> = None;
            let mut scope = SplicingScopePreset::TargetGroupTargetStrand;
            let mut output_prefix: Option<String> = None;
            let mut idx = 5usize;
            while idx < tokens.len() {
                match tokens[idx].as_str() {
                    "--seed-feature-id" | "--seed-feature" => {
                        let flag = tokens[idx].clone();
                        let raw =
                            parse_option_path(tokens, &mut idx, &flag, "splicing-refs derive")?;
                        seed_feature_id = Some(raw.parse::<usize>().map_err(|e| {
                            format!("Invalid {flag} value '{raw}' for splicing-refs derive: {e}")
                        })?);
                    }
                    "--scope" => {
                        let raw =
                            parse_option_path(tokens, &mut idx, "--scope", "splicing-refs derive")?;
                        scope = parse_splicing_scope_preset(&raw)?;
                    }
                    "--output-prefix" | "--prefix" => {
                        let flag = tokens[idx].clone();
                        let raw =
                            parse_option_path(tokens, &mut idx, &flag, "splicing-refs derive")?;
                        let trimmed = raw.trim();
                        output_prefix = if trimmed.is_empty() {
                            None
                        } else {
                            Some(trimmed.to_string())
                        };
                    }
                    other => {
                        return Err(format!("Unknown option '{other}' for splicing-refs derive"));
                    }
                }
            }
            Ok(ShellCommand::SplicingRefsDerive {
                seq_id,
                span_start_0based,
                span_end_0based,
                seed_feature_id,
                scope,
                output_prefix,
            })
        }
        other => Err(format!(
            "Unknown splicing-refs subcommand '{other}' (expected derive)"
        )),
    }
}

pub(super) fn parse_align_command(tokens: &[String]) -> Result<ShellCommand, String> {
    if tokens.len() < 2 {
        return Err("align requires a subcommand: compute".to_string());
    }
    match tokens[1].as_str() {
        "compute" => {
            if tokens.len() < 3 {
                return Err(
                    "align compute requires QUERY_SEQ_ID TARGET_SEQ_ID or --query-sequence-text TEXT --target-sequence-text TEXT [--query-id-hint TEXT] [--target-id-hint TEXT] [--query-range START..END|--query-start N --query-end N] [--target-range START..END|--target-start N --target-end N] [--mode global|local] [--comparison dna|protein|translated-dna] [--query-frame N] [--target-frame N] [--match N] [--mismatch N] [--gap-open N] [--gap-extend N]"
                        .to_string(),
                );
            }
            let mut query_seq_id: Option<String> = None;
            let mut target_seq_id: Option<String> = None;
            let mut idx = 2usize;
            if idx < tokens.len() && !tokens[idx].starts_with("--") {
                let value = tokens[idx].trim().to_string();
                if value.is_empty() {
                    return Err("align compute QUERY_SEQ_ID must not be empty".to_string());
                }
                query_seq_id = Some(value);
                idx += 1;
            }
            if idx < tokens.len() && !tokens[idx].starts_with("--") {
                let value = tokens[idx].trim().to_string();
                if value.is_empty() {
                    return Err("align compute TARGET_SEQ_ID must not be empty".to_string());
                }
                target_seq_id = Some(value);
                idx += 1;
            }
            let mut query_sequence_text: Option<String> = None;
            let mut target_sequence_text: Option<String> = None;
            let mut query_topology = InlineSequenceTopology::Linear;
            let mut target_topology = InlineSequenceTopology::Linear;
            let mut query_id_hint: Option<String> = None;
            let mut target_id_hint: Option<String> = None;
            let mut query_state = FeatureQueryOptionState::default();
            let mut target_state = FeatureQueryOptionState::default();
            let mut mode = PairwiseAlignmentMode::Global;
            let mut comparison = "dna".to_string();
            let (mut query_frame, mut target_frame) = (None, None);
            let mut scalar_scores_supplied = false;
            let mut match_score = 2i32;
            let mut mismatch_score = -3i32;
            let mut gap_open = -5i32;
            let mut gap_extend = -1i32;
            while idx < tokens.len() {
                match tokens[idx].as_str() {
                    "--query-seq-id" => {
                        if query_seq_id.is_some() {
                            return Err("align compute query seq id was specified multiple times"
                                .to_string());
                        }
                        let raw =
                            parse_option_path(tokens, &mut idx, "--query-seq-id", "align compute")?;
                        if raw.trim().is_empty() {
                            return Err("--query-seq-id must not be empty".to_string());
                        }
                        query_seq_id = Some(raw);
                    }
                    "--target-seq-id" => {
                        if target_seq_id.is_some() {
                            return Err("align compute target seq id was specified multiple times"
                                .to_string());
                        }
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--target-seq-id",
                            "align compute",
                        )?;
                        if raw.trim().is_empty() {
                            return Err("--target-seq-id must not be empty".to_string());
                        }
                        target_seq_id = Some(raw);
                    }
                    "--query-sequence-text" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--query-sequence-text",
                            "align compute",
                        )?;
                        if raw.trim().is_empty() {
                            return Err("--query-sequence-text must not be empty".to_string());
                        }
                        query_sequence_text = Some(raw);
                    }
                    "--target-sequence-text" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--target-sequence-text",
                            "align compute",
                        )?;
                        if raw.trim().is_empty() {
                            return Err("--target-sequence-text must not be empty".to_string());
                        }
                        target_sequence_text = Some(raw);
                    }
                    "--query-topology" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--query-topology",
                            "align compute",
                        )?;
                        query_topology = parse_inline_sequence_topology(&raw)?;
                    }
                    "--target-topology" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--target-topology",
                            "align compute",
                        )?;
                        target_topology = parse_inline_sequence_topology(&raw)?;
                    }
                    "--query-id-hint" => {
                        query_id_hint = Some(parse_option_path(
                            tokens,
                            &mut idx,
                            "--query-id-hint",
                            "align compute",
                        )?);
                    }
                    "--target-id-hint" => {
                        target_id_hint = Some(parse_option_path(
                            tokens,
                            &mut idx,
                            "--target-id-hint",
                            "align compute",
                        )?);
                    }
                    "--query-range" => {
                        let raw =
                            parse_option_path(tokens, &mut idx, "--query-range", "align compute")?;
                        if query_state.range_arg.is_some() {
                            return Err("--query-range was specified multiple times".to_string());
                        }
                        query_state.range_arg = Some(parse_feature_range(&raw, "align compute")?);
                    }
                    "--target-range" => {
                        let raw =
                            parse_option_path(tokens, &mut idx, "--target-range", "align compute")?;
                        if target_state.range_arg.is_some() {
                            return Err("--target-range was specified multiple times".to_string());
                        }
                        target_state.range_arg = Some(parse_feature_range(&raw, "align compute")?);
                    }
                    "--query-start" => {
                        let raw =
                            parse_option_path(tokens, &mut idx, "--query-start", "align compute")?;
                        query_state.start_arg = Some(raw.parse::<usize>().map_err(|e| {
                            format!("Invalid --query-start value '{raw}' for align compute: {e}")
                        })?);
                    }
                    "--query-end" => {
                        let raw =
                            parse_option_path(tokens, &mut idx, "--query-end", "align compute")?;
                        query_state.end_arg = Some(raw.parse::<usize>().map_err(|e| {
                            format!("Invalid --query-end value '{raw}' for align compute: {e}")
                        })?);
                    }
                    "--target-start" => {
                        let raw =
                            parse_option_path(tokens, &mut idx, "--target-start", "align compute")?;
                        target_state.start_arg = Some(raw.parse::<usize>().map_err(|e| {
                            format!("Invalid --target-start value '{raw}' for align compute: {e}")
                        })?);
                    }
                    "--target-end" => {
                        let raw =
                            parse_option_path(tokens, &mut idx, "--target-end", "align compute")?;
                        target_state.end_arg = Some(raw.parse::<usize>().map_err(|e| {
                            format!("Invalid --target-end value '{raw}' for align compute: {e}")
                        })?);
                    }
                    "--mode" => {
                        let raw = parse_option_path(tokens, &mut idx, "--mode", "align compute")?;
                        mode = parse_pairwise_alignment_mode(&raw)?;
                    }
                    "--comparison" => {
                        comparison = parse_option_path(tokens, &mut idx, "--comparison", "align compute")?;
                    }
                    "--query-frame" | "--target-frame" => {
                        let flag = tokens[idx].clone();
                        let raw = parse_option_path(tokens, &mut idx, &flag, "align compute")?;
                        let frame = raw.parse::<i8>().ok().filter(|n| matches!(*n, -3..=-1 | 1..=3))
                            .ok_or_else(|| format!("{flag} requires a reading frame from +/-1 to +/-3"))?;
                        if flag == "--query-frame" { query_frame = Some(frame); } else { target_frame = Some(frame); }
                    }
                    "--match" | "--match-score" => {
                        scalar_scores_supplied = true;
                        let flag = tokens[idx].clone();
                        let raw = parse_option_path(tokens, &mut idx, &flag, "align compute")?;
                        match_score = raw.parse::<i32>().map_err(|e| {
                            format!("Invalid {flag} value '{raw}' for align compute: {e}")
                        })?;
                    }
                    "--mismatch" | "--mismatch-score" => {
                        scalar_scores_supplied = true;
                        let flag = tokens[idx].clone();
                        let raw = parse_option_path(tokens, &mut idx, &flag, "align compute")?;
                        mismatch_score = raw.parse::<i32>().map_err(|e| {
                            format!("Invalid {flag} value '{raw}' for align compute: {e}")
                        })?;
                    }
                    "--gap-open" => {
                        let raw =
                            parse_option_path(tokens, &mut idx, "--gap-open", "align compute")?;
                        gap_open = raw.parse::<i32>().map_err(|e| {
                            format!("Invalid --gap-open value '{raw}' for align compute: {e}")
                        })?;
                    }
                    "--gap-extend" => {
                        let raw =
                            parse_option_path(tokens, &mut idx, "--gap-extend", "align compute")?;
                        gap_extend = raw.parse::<i32>().map_err(|e| {
                            format!("Invalid --gap-extend value '{raw}' for align compute: {e}")
                        })?;
                    }
                    other => return Err(format!("Unknown option '{other}' for align compute")),
                }
            }
            let query = build_sequence_scan_target_from_alignment_state(
                query_seq_id,
                query_sequence_text,
                query_topology,
                query_id_hint,
                query_state,
                "align compute query",
            )?;
            let target = build_sequence_scan_target_from_alignment_state(
                target_seq_id,
                target_sequence_text,
                target_topology,
                target_id_hint,
                target_state,
                "align compute target",
            )?;
            Ok(ShellCommand::AlignCompute {
                comparison: match comparison.as_str() {
                    "dna" | "protein" if query_frame.is_some() || target_frame.is_some() => {
                        return Err("Reading frames apply only to translated-dna comparisons".into());
                    }
                    "protein" | "translated-dna" if scalar_scores_supplied => {
                        return Err("Protein and translated-dna comparisons use BLOSUM62, not --match/--mismatch".into());
                    }
                    "dna" => AlignmentComparison::Dna,
                    "protein" => AlignmentComparison::Protein,
                    "translated-dna" => AlignmentComparison::TranslatedDna {
                        query_frame: query_frame.unwrap_or(1), target_frame: target_frame.unwrap_or(1),
                    },
                    _ => return Err("--comparison must be dna, protein or translated-dna".into()),
                },
                query,
                target,
                mode,
                match_score,
                mismatch_score,
                gap_open,
                gap_extend,
            })
        }
        other => Err(format!(
            "Unknown align subcommand '{other}' (expected compute)"
        )),
    }
}

pub(super) fn parse_seq_trace_command(tokens: &[String]) -> Result<ShellCommand, String> {
    if tokens.len() < 2 {
        return Err("seq-trace requires a subcommand: import, list, show".to_string());
    }
    match tokens[1].as_str() {
        "import" => {
            if tokens.len() < 3 {
                return Err(
                    "seq-trace import requires PATH [--trace-id ID] [--seq-id ID]".to_string(),
                );
            }
            let path = tokens[2].clone();
            let mut trace_id: Option<String> = None;
            let mut seq_id: Option<String> = None;
            let mut idx = 3usize;
            while idx < tokens.len() {
                match tokens[idx].as_str() {
                    "--trace-id" => {
                        let raw =
                            parse_option_path(tokens, &mut idx, "--trace-id", "seq-trace import")?;
                        let trimmed = raw.trim();
                        if !trimmed.is_empty() {
                            trace_id = Some(trimmed.to_string());
                        }
                    }
                    "--seq-id" => {
                        let raw =
                            parse_option_path(tokens, &mut idx, "--seq-id", "seq-trace import")?;
                        let trimmed = raw.trim();
                        if !trimmed.is_empty() {
                            seq_id = Some(trimmed.to_string());
                        }
                    }
                    other => {
                        return Err(format!("Unknown option '{other}' for seq-trace import"));
                    }
                }
            }
            Ok(ShellCommand::SeqTraceImport {
                path,
                trace_id,
                seq_id,
            })
        }
        "list" => {
            let mut seq_id: Option<String> = None;
            let mut idx = 2usize;
            while idx < tokens.len() {
                match tokens[idx].as_str() {
                    "--seq-id" => {
                        let raw =
                            parse_option_path(tokens, &mut idx, "--seq-id", "seq-trace list")?;
                        let trimmed = raw.trim();
                        seq_id = if trimmed.is_empty() {
                            None
                        } else {
                            Some(trimmed.to_string())
                        };
                    }
                    other => {
                        if seq_id.is_none() && !other.starts_with('-') {
                            seq_id = Some(other.to_string());
                            idx += 1;
                        } else {
                            return Err(format!("Unknown option '{other}' for seq-trace list"));
                        }
                    }
                }
            }
            Ok(ShellCommand::SeqTraceList { seq_id })
        }
        "show" => {
            if tokens.len() != 3 {
                return Err("seq-trace show requires TRACE_ID".to_string());
            }
            Ok(ShellCommand::SeqTraceShow {
                trace_id: tokens[2].trim().to_string(),
            })
        }
        other => Err(format!(
            "Unknown seq-trace subcommand '{other}' (expected import, list, show)"
        )),
    }
}

pub(super) fn parse_seq_confirm_command(tokens: &[String]) -> Result<ShellCommand, String> {
    if tokens.len() < 2 {
        return Err(
            "seq-confirm requires a subcommand: run, list-reports, show-report, export-report, export-support-tsv"
                .to_string(),
        );
    }
    match tokens[1].as_str() {
        "run" => {
            if tokens.len() < 4 {
                return Err(
                    "seq-confirm run requires EXPECTED_SEQ_ID plus at least one --reads/--read or --trace-ids/--trace-id value [--baseline BASELINE_SEQ_ID] [--junction LEFT_END_0BASED]... [--junction-flank N] [--report-id ID] [--mode global|local] [--match N] [--mismatch N] [--gap-open N] [--gap-extend N] [--min-identity F] [--min-target-coverage F] [--allow-reverse-complement|--no-reverse-complement]"
                        .to_string(),
                );
            }
            let expected_seq_id = tokens[2].trim().to_string();
            if expected_seq_id.is_empty() {
                return Err("seq-confirm run EXPECTED_SEQ_ID must not be empty".to_string());
            }
            let mut baseline_seq_id: Option<String> = None;
            let mut read_seq_ids: Vec<String> = vec![];
            let mut trace_ids: Vec<String> = vec![];
            let mut targets: Vec<SequencingConfirmationTargetSpec> = vec![];
            let mut alignment_mode = PairwiseAlignmentMode::Local;
            let mut match_score = 2i32;
            let mut mismatch_score = -3i32;
            let mut gap_open = -5i32;
            let mut gap_extend = -1i32;
            let mut min_identity_fraction = 0.80f64;
            let mut min_target_coverage_fraction = 1.0f64;
            let mut allow_reverse_complement = true;
            let mut report_id: Option<String> = None;
            let mut junction_flank = 12usize;
            let mut junction_positions: Vec<usize> = vec![];
            let mut idx = 3usize;
            while idx < tokens.len() {
                match tokens[idx].as_str() {
                    "--baseline" | "--baseline-seq-id" => {
                        let flag = tokens[idx].clone();
                        let raw = parse_option_path(tokens, &mut idx, &flag, "seq-confirm run")?;
                        let trimmed = raw.trim();
                        baseline_seq_id = if trimmed.is_empty() {
                            None
                        } else {
                            Some(trimmed.to_string())
                        };
                    }
                    "--reads" => {
                        let raw =
                            parse_option_path(tokens, &mut idx, "--reads", "seq-confirm run")?;
                        let parsed = raw
                            .split(',')
                            .map(str::trim)
                            .filter(|value| !value.is_empty())
                            .map(|value| value.to_string())
                            .collect::<Vec<_>>();
                        if parsed.is_empty() {
                            return Err("--reads for seq-confirm run must include at least one ID"
                                .to_string());
                        }
                        read_seq_ids.extend(parsed);
                    }
                    "--read" => {
                        let raw = parse_option_path(tokens, &mut idx, "--read", "seq-confirm run")?;
                        let trimmed = raw.trim();
                        if trimmed.is_empty() {
                            return Err("--read for seq-confirm run must not be empty".to_string());
                        }
                        read_seq_ids.push(trimmed.to_string());
                    }
                    // Keep imported trace evidence flags symmetrical with the
                    // called-read flags so CLI shell and GUI shell stay in
                    // lockstep as trace-aware confirmation expands.
                    "--trace-ids" => {
                        let raw =
                            parse_option_path(tokens, &mut idx, "--trace-ids", "seq-confirm run")?;
                        let parsed = raw
                            .split(',')
                            .map(str::trim)
                            .filter(|value| !value.is_empty())
                            .map(|value| value.to_string())
                            .collect::<Vec<_>>();
                        if parsed.is_empty() {
                            return Err(
                                "--trace-ids for seq-confirm run must include at least one ID"
                                    .to_string(),
                            );
                        }
                        trace_ids.extend(parsed);
                    }
                    "--trace-id" | "--trace" => {
                        let flag = tokens[idx].clone();
                        let raw = parse_option_path(tokens, &mut idx, &flag, "seq-confirm run")?;
                        let trimmed = raw.trim();
                        if trimmed.is_empty() {
                            return Err(format!("{flag} for seq-confirm run must not be empty"));
                        }
                        trace_ids.push(trimmed.to_string());
                    }
                    "--junction" => {
                        let raw =
                            parse_option_path(tokens, &mut idx, "--junction", "seq-confirm run")?;
                        let left_end = raw.parse::<usize>().map_err(|e| {
                            format!("Invalid --junction value '{raw}' for seq-confirm run: {e}")
                        })?;
                        junction_positions.push(left_end);
                    }
                    "--junction-flank" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--junction-flank",
                            "seq-confirm run",
                        )?;
                        junction_flank = raw.parse::<usize>().map_err(|e| {
                            format!(
                                "Invalid --junction-flank value '{raw}' for seq-confirm run: {e}"
                            )
                        })?;
                        if junction_flank == 0 {
                            return Err(
                                "--junction-flank for seq-confirm run must be >= 1".to_string()
                            );
                        }
                    }
                    "--report-id" => {
                        report_id = Some(parse_option_path(
                            tokens,
                            &mut idx,
                            "--report-id",
                            "seq-confirm run",
                        )?);
                    }
                    "--mode" => {
                        let raw = parse_option_path(tokens, &mut idx, "--mode", "seq-confirm run")?;
                        alignment_mode = parse_pairwise_alignment_mode(&raw)?;
                    }
                    "--match" | "--match-score" => {
                        let flag = tokens[idx].clone();
                        let raw = parse_option_path(tokens, &mut idx, &flag, "seq-confirm run")?;
                        match_score = raw.parse::<i32>().map_err(|e| {
                            format!("Invalid {flag} value '{raw}' for seq-confirm run: {e}")
                        })?;
                    }
                    "--mismatch" | "--mismatch-score" => {
                        let flag = tokens[idx].clone();
                        let raw = parse_option_path(tokens, &mut idx, &flag, "seq-confirm run")?;
                        mismatch_score = raw.parse::<i32>().map_err(|e| {
                            format!("Invalid {flag} value '{raw}' for seq-confirm run: {e}")
                        })?;
                    }
                    "--gap-open" => {
                        let raw =
                            parse_option_path(tokens, &mut idx, "--gap-open", "seq-confirm run")?;
                        gap_open = raw.parse::<i32>().map_err(|e| {
                            format!("Invalid --gap-open value '{raw}' for seq-confirm run: {e}")
                        })?;
                    }
                    "--gap-extend" => {
                        let raw =
                            parse_option_path(tokens, &mut idx, "--gap-extend", "seq-confirm run")?;
                        gap_extend = raw.parse::<i32>().map_err(|e| {
                            format!("Invalid --gap-extend value '{raw}' for seq-confirm run: {e}")
                        })?;
                    }
                    "--min-identity" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--min-identity",
                            "seq-confirm run",
                        )?;
                        min_identity_fraction = raw.parse::<f64>().map_err(|e| {
                            format!("Invalid --min-identity value '{raw}' for seq-confirm run: {e}")
                        })?;
                    }
                    "--min-target-coverage" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--min-target-coverage",
                            "seq-confirm run",
                        )?;
                        min_target_coverage_fraction = raw.parse::<f64>().map_err(|e| {
                            format!(
                                "Invalid --min-target-coverage value '{raw}' for seq-confirm run: {e}"
                            )
                        })?;
                    }
                    "--allow-reverse-complement" => {
                        allow_reverse_complement = true;
                        idx += 1;
                    }
                    "--no-reverse-complement" => {
                        allow_reverse_complement = false;
                        idx += 1;
                    }
                    other => {
                        return Err(format!("Unknown option '{other}' for seq-confirm run"));
                    }
                }
            }
            if read_seq_ids.is_empty() && trace_ids.is_empty() {
                return Err(
                    "seq-confirm run requires at least one read via --reads/--read or one trace via --trace-ids/--trace-id"
                        .to_string(),
                );
            }
            if !junction_positions.is_empty() {
                targets.extend(
                    junction_positions
                        .iter()
                        .enumerate()
                        .map(|(idx, left_end)| SequencingConfirmationTargetSpec {
                            target_id: format!("junction_{}", idx + 1),
                            label: format!("Junction @ {left_end}"),
                            kind: SequencingConfirmationTargetKind::Junction,
                            start_0based: left_end.saturating_sub(junction_flank),
                            end_0based_exclusive: left_end.saturating_add(junction_flank),
                            junction_left_end_0based: Some(*left_end),
                            expected_bases: None,
                            baseline_bases: None,
                            required: true,
                        }),
                );
            }
            Ok(ShellCommand::SeqConfirmRun {
                expected_seq_id,
                baseline_seq_id,
                read_seq_ids,
                trace_ids,
                targets,
                alignment_mode,
                match_score,
                mismatch_score,
                gap_open,
                gap_extend,
                min_identity_fraction,
                min_target_coverage_fraction,
                allow_reverse_complement,
                report_id,
            })
        }
        "list-reports" => {
            let mut expected_seq_id: Option<String> = None;
            let mut idx = 2usize;
            while idx < tokens.len() {
                match tokens[idx].as_str() {
                    "--expected" | "--expected-seq-id" => {
                        let flag = tokens[idx].clone();
                        let raw =
                            parse_option_path(tokens, &mut idx, &flag, "seq-confirm list-reports")?;
                        let trimmed = raw.trim();
                        expected_seq_id = if trimmed.is_empty() {
                            None
                        } else {
                            Some(trimmed.to_string())
                        };
                    }
                    other => {
                        if expected_seq_id.is_none() && !other.starts_with('-') {
                            expected_seq_id = Some(other.to_string());
                            idx += 1;
                        } else {
                            return Err(format!(
                                "Unknown option '{other}' for seq-confirm list-reports"
                            ));
                        }
                    }
                }
            }
            Ok(ShellCommand::SeqConfirmListReports { expected_seq_id })
        }
        "show-report" => {
            if tokens.len() != 3 {
                return Err("seq-confirm show-report requires REPORT_ID".to_string());
            }
            Ok(ShellCommand::SeqConfirmShowReport {
                report_id: tokens[2].trim().to_string(),
            })
        }
        "export-report" => {
            if tokens.len() != 4 {
                return Err("seq-confirm export-report requires REPORT_ID OUTPUT.json".to_string());
            }
            Ok(ShellCommand::SeqConfirmExportReport {
                report_id: tokens[2].trim().to_string(),
                path: tokens[3].clone(),
            })
        }
        "export-support-tsv" => {
            if tokens.len() != 4 {
                return Err(
                    "seq-confirm export-support-tsv requires REPORT_ID OUTPUT.tsv".to_string(),
                );
            }
            Ok(ShellCommand::SeqConfirmExportSupportTsv {
                report_id: tokens[2].trim().to_string(),
                path: tokens[3].clone(),
            })
        }
        other => Err(format!(
            "Unknown seq-confirm subcommand '{other}' (expected run, list-reports, show-report, export-report, export-support-tsv)"
        )),
    }
}

fn parse_translation_speed_profile_for_shell(
    raw: &str,
    context: &str,
) -> Result<TranslationSpeedProfile, String> {
    match raw.trim().to_ascii_lowercase().as_str() {
        "human" => Ok(TranslationSpeedProfile::Human),
        "mouse" => Ok(TranslationSpeedProfile::Mouse),
        "yeast" => Ok(TranslationSpeedProfile::Yeast),
        "ecoli" | "e_coli" | "e-coli" => Ok(TranslationSpeedProfile::Ecoli),
        other => Err(format!(
            "Unknown --speed-profile '{other}' for {context} (expected human, mouse, yeast, or ecoli)"
        )),
    }
}

fn parse_translation_speed_mark_for_shell(
    raw: &str,
    context: &str,
) -> Result<TranslationSpeedMark, String> {
    match raw.trim().to_ascii_lowercase().as_str() {
        "fast" => Ok(TranslationSpeedMark::Fast),
        "slow" => Ok(TranslationSpeedMark::Slow),
        other => Err(format!(
            "Unknown --speed-mark '{other}' for {context} (expected fast or slow)"
        )),
    }
}

fn parse_protein_to_dna_handoff_ranking_goal(
    raw: &str,
    context: &str,
) -> Result<ProteinToDnaHandoffRankingGoal, String> {
    match raw.trim().to_ascii_lowercase().as_str() {
        "balanced" | "balanced_provenance" | "balanced-provenance" => {
            Ok(ProteinToDnaHandoffRankingGoal::BalancedProvenance)
        }
        "native" | "native_fidelity" | "native-fidelity" => {
            Ok(ProteinToDnaHandoffRankingGoal::NativeFidelity)
        }
        "expression" | "expression_optimized" | "expression-optimized" | "optimized" => {
            Ok(ProteinToDnaHandoffRankingGoal::ExpressionOptimized)
        }
        other => Err(format!(
            "Unsupported ranking goal '{other}' for {context}; expected balanced_provenance, native_fidelity, or expression_optimized"
        )),
    }
}

pub(super) fn parse_reverse_translate_command(tokens: &[String]) -> Result<ShellCommand, String> {
    if tokens.len() < 2 {
        return Err(
            "reverse-translate requires a subcommand: run, list-reports, show-report, export-report"
                .to_string(),
        );
    }
    match tokens[1].as_str() {
        "run" => {
            if tokens.len() < 3 {
                return Err(
                    "reverse-translate run requires PROTEIN_SEQ_ID [--output-id ID] [--speed-profile human|mouse|yeast|ecoli] [--speed-mark fast|slow] [--translation-table N] [--target-anneal-tm-c F] [--anneal-window-bp N]"
                        .to_string(),
                );
            }
            let seq_id = tokens[2].trim().to_string();
            if seq_id.is_empty() {
                return Err("reverse-translate run PROTEIN_SEQ_ID must not be empty".to_string());
            }
            let mut output_id: Option<String> = None;
            let mut speed_profile: Option<TranslationSpeedProfile> = None;
            let mut speed_mark: Option<TranslationSpeedMark> = None;
            let mut translation_table: Option<usize> = None;
            let mut target_anneal_tm_c: Option<f64> = None;
            let mut anneal_window_bp: Option<usize> = None;
            let mut idx = 3usize;
            while idx < tokens.len() {
                match tokens[idx].as_str() {
                    "--output-id" | "--output" => {
                        let flag = tokens[idx].clone();
                        let raw =
                            parse_option_path(tokens, &mut idx, &flag, "reverse-translate run")?;
                        let trimmed = raw.trim();
                        output_id = if trimmed.is_empty() {
                            None
                        } else {
                            Some(trimmed.to_string())
                        };
                    }
                    "--speed-profile" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--speed-profile",
                            "reverse-translate run",
                        )?;
                        speed_profile = Some(parse_translation_speed_profile_for_shell(
                            &raw,
                            "reverse-translate run",
                        )?);
                    }
                    "--speed-mark" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--speed-mark",
                            "reverse-translate run",
                        )?;
                        speed_mark = Some(parse_translation_speed_mark_for_shell(
                            &raw,
                            "reverse-translate run",
                        )?);
                    }
                    "--translation-table" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--translation-table",
                            "reverse-translate run",
                        )?;
                        let parsed = raw.parse::<usize>().map_err(|e| {
                            format!(
                                "Invalid --translation-table value '{raw}' for reverse-translate run: {e}"
                            )
                        })?;
                        if parsed == 0 {
                            return Err(
                                "--translation-table for reverse-translate run must be >= 1"
                                    .to_string(),
                            );
                        }
                        translation_table = Some(parsed);
                    }
                    "--target-anneal-tm-c" | "--target-anneal-tm" => {
                        let flag = tokens[idx].clone();
                        let raw =
                            parse_option_path(tokens, &mut idx, &flag, "reverse-translate run")?;
                        target_anneal_tm_c = Some(raw.parse::<f64>().map_err(|e| {
                            format!("Invalid {flag} value '{raw}' for reverse-translate run: {e}")
                        })?);
                    }
                    "--anneal-window-bp" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--anneal-window-bp",
                            "reverse-translate run",
                        )?;
                        let parsed = raw.parse::<usize>().map_err(|e| {
                            format!(
                                "Invalid --anneal-window-bp value '{raw}' for reverse-translate run: {e}"
                            )
                        })?;
                        if parsed == 0 {
                            return Err(
                                "--anneal-window-bp for reverse-translate run must be >= 1"
                                    .to_string(),
                            );
                        }
                        anneal_window_bp = Some(parsed);
                    }
                    other => {
                        return Err(format!(
                            "Unknown option '{other}' for reverse-translate run"
                        ));
                    }
                }
            }
            Ok(ShellCommand::ReverseTranslateRun {
                seq_id,
                output_id,
                speed_profile,
                speed_mark,
                translation_table,
                target_anneal_tm_c,
                anneal_window_bp,
            })
        }
        "list-reports" => {
            let mut protein_seq_id: Option<String> = None;
            let mut idx = 2usize;
            while idx < tokens.len() {
                match tokens[idx].as_str() {
                    "--protein" | "--protein-seq-id" | "--seq-id" => {
                        let flag = tokens[idx].clone();
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            &flag,
                            "reverse-translate list-reports",
                        )?;
                        let trimmed = raw.trim();
                        protein_seq_id = if trimmed.is_empty() {
                            None
                        } else {
                            Some(trimmed.to_string())
                        };
                    }
                    other => {
                        if protein_seq_id.is_none() && !other.starts_with('-') {
                            protein_seq_id = Some(other.to_string());
                            idx += 1;
                        } else {
                            return Err(format!(
                                "Unknown option '{other}' for reverse-translate list-reports"
                            ));
                        }
                    }
                }
            }
            Ok(ShellCommand::ReverseTranslateListReports { protein_seq_id })
        }
        "show-report" => {
            if tokens.len() != 3 {
                return Err("reverse-translate show-report requires REPORT_ID".to_string());
            }
            Ok(ShellCommand::ReverseTranslateShowReport {
                report_id: tokens[2].trim().to_string(),
            })
        }
        "export-report" => {
            if tokens.len() != 4 {
                return Err(
                    "reverse-translate export-report requires REPORT_ID OUTPUT.json".to_string(),
                );
            }
            Ok(ShellCommand::ReverseTranslateExportReport {
                report_id: tokens[2].trim().to_string(),
                path: tokens[3].clone(),
            })
        }
        other => Err(format!(
            "Unknown reverse-translate subcommand '{other}' (expected run, list-reports, show-report, export-report)"
        )),
    }
}

pub(super) fn parse_construct_reasoning_command(tokens: &[String]) -> Result<ShellCommand, String> {
    if tokens.len() < 2 {
        return Err(
            "construct-reasoning requires a subcommand: build-protein-dna-handoff, list-graphs, show-graph, list-inspection-actions, run-inspection-action, set-annotation-status, export-graph"
                .to_string(),
        );
    }
    match tokens[1].as_str() {
        "build-protein-dna-handoff" | "build-protein-handoff" => {
            if tokens.len() < 4 {
                return Err(
                    "construct-reasoning build-protein-dna-handoff requires SEQ_ID PROTEIN_SEQ_ID [--transcript TRANSCRIPT_ID] [--projection-id ID] [--ensembl-entry ID] [--feature-query TEXT] [--ranking-goal GOAL] [--speed-profile PROFILE] [--speed-mark MARK] [--translation-table N] [--target-anneal-tm-c N] [--anneal-window-bp N] [--objective-id ID] [--graph-id ID]"
                        .to_string(),
                );
            }
            let seq_id = tokens[2].trim().to_string();
            let protein_seq_id = tokens[3].trim().to_string();
            if seq_id.is_empty() || protein_seq_id.is_empty() {
                return Err(
                    "construct-reasoning build-protein-dna-handoff requires non-empty SEQ_ID and PROTEIN_SEQ_ID"
                        .to_string(),
                );
            }
            let mut transcript_filter: Option<String> = None;
            let mut projection_id: Option<String> = None;
            let mut ensembl_entry_id: Option<String> = None;
            let mut feature_query: Option<String> = None;
            let mut ranking_goal = ProteinToDnaHandoffRankingGoal::BalancedProvenance;
            let mut speed_profile: Option<TranslationSpeedProfile> = None;
            let mut speed_mark: Option<TranslationSpeedMark> = None;
            let mut translation_table: Option<usize> = None;
            let mut target_anneal_tm_c: Option<f64> = None;
            let mut anneal_window_bp: Option<usize> = None;
            let mut objective_id: Option<String> = None;
            let mut graph_id: Option<String> = None;
            let mut idx = 4usize;
            while idx < tokens.len() {
                match tokens[idx].as_str() {
                    "--transcript" | "--transcript-filter" => {
                        let flag = tokens[idx].clone();
                        transcript_filter = Some(parse_option_path(
                            tokens,
                            &mut idx,
                            &flag,
                            "construct-reasoning build-protein-dna-handoff",
                        )?);
                    }
                    "--projection-id" | "--projection" => {
                        let flag = tokens[idx].clone();
                        projection_id = Some(parse_option_path(
                            tokens,
                            &mut idx,
                            &flag,
                            "construct-reasoning build-protein-dna-handoff",
                        )?);
                    }
                    "--ensembl-entry" | "--ensembl-entry-id" => {
                        let flag = tokens[idx].clone();
                        ensembl_entry_id = Some(parse_option_path(
                            tokens,
                            &mut idx,
                            &flag,
                            "construct-reasoning build-protein-dna-handoff",
                        )?);
                    }
                    "--feature-query" | "--feature" => {
                        let flag = tokens[idx].clone();
                        feature_query = Some(parse_option_path(
                            tokens,
                            &mut idx,
                            &flag,
                            "construct-reasoning build-protein-dna-handoff",
                        )?);
                    }
                    "--ranking-goal" | "--goal" => {
                        let flag = tokens[idx].clone();
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            &flag,
                            "construct-reasoning build-protein-dna-handoff",
                        )?;
                        ranking_goal = parse_protein_to_dna_handoff_ranking_goal(
                            &raw,
                            "construct-reasoning build-protein-dna-handoff",
                        )?;
                    }
                    "--speed-profile" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--speed-profile",
                            "construct-reasoning build-protein-dna-handoff",
                        )?;
                        speed_profile = Some(parse_translation_speed_profile_for_shell(
                            &raw,
                            "construct-reasoning build-protein-dna-handoff",
                        )?);
                    }
                    "--speed-mark" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--speed-mark",
                            "construct-reasoning build-protein-dna-handoff",
                        )?;
                        speed_mark = Some(parse_translation_speed_mark_for_shell(
                            &raw,
                            "construct-reasoning build-protein-dna-handoff",
                        )?);
                    }
                    "--translation-table" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--translation-table",
                            "construct-reasoning build-protein-dna-handoff",
                        )?;
                        let parsed = raw.parse::<usize>().map_err(|e| {
                            format!(
                                "Invalid --translation-table value '{raw}' for construct-reasoning build-protein-dna-handoff: {e}"
                            )
                        })?;
                        if parsed == 0 {
                            return Err(
                                "--translation-table for construct-reasoning build-protein-dna-handoff must be >= 1"
                                    .to_string(),
                            );
                        }
                        translation_table = Some(parsed);
                    }
                    "--target-anneal-tm-c" | "--target-anneal-tm" => {
                        let flag = tokens[idx].clone();
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            &flag,
                            "construct-reasoning build-protein-dna-handoff",
                        )?;
                        target_anneal_tm_c = Some(raw.parse::<f64>().map_err(|e| {
                            format!(
                                "Invalid {flag} value '{raw}' for construct-reasoning build-protein-dna-handoff: {e}"
                            )
                        })?);
                    }
                    "--anneal-window-bp" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--anneal-window-bp",
                            "construct-reasoning build-protein-dna-handoff",
                        )?;
                        let parsed = raw.parse::<usize>().map_err(|e| {
                            format!(
                                "Invalid --anneal-window-bp value '{raw}' for construct-reasoning build-protein-dna-handoff: {e}"
                            )
                        })?;
                        if parsed == 0 {
                            return Err(
                                "--anneal-window-bp for construct-reasoning build-protein-dna-handoff must be >= 1"
                                    .to_string(),
                            );
                        }
                        anneal_window_bp = Some(parsed);
                    }
                    "--objective-id" => {
                        objective_id = Some(parse_option_path(
                            tokens,
                            &mut idx,
                            "--objective-id",
                            "construct-reasoning build-protein-dna-handoff",
                        )?);
                    }
                    "--graph-id" => {
                        graph_id = Some(parse_option_path(
                            tokens,
                            &mut idx,
                            "--graph-id",
                            "construct-reasoning build-protein-dna-handoff",
                        )?);
                    }
                    other => {
                        return Err(format!(
                            "Unknown option '{other}' for construct-reasoning build-protein-dna-handoff"
                        ));
                    }
                }
            }
            Ok(ShellCommand::ConstructReasoningBuildProteinDnaHandoff {
                seq_id,
                protein_seq_id,
                transcript_filter,
                projection_id,
                ensembl_entry_id,
                feature_query,
                ranking_goal,
                speed_profile,
                speed_mark,
                translation_table,
                target_anneal_tm_c,
                anneal_window_bp,
                objective_id,
                graph_id,
            })
        }
        "list-graphs" => {
            let mut seq_id: Option<String> = None;
            let mut idx = 2usize;
            while idx < tokens.len() {
                match tokens[idx].as_str() {
                    "--seq-id" => {
                        seq_id = Some(parse_option_path(
                            tokens,
                            &mut idx,
                            "--seq-id",
                            "construct-reasoning list-graphs",
                        )?);
                    }
                    other => {
                        if seq_id.is_none() && !other.starts_with('-') {
                            seq_id = Some(other.to_string());
                            idx += 1;
                        } else {
                            return Err(format!(
                                "Unknown option '{other}' for construct-reasoning list-graphs"
                            ));
                        }
                    }
                }
            }
            Ok(ShellCommand::ConstructReasoningListGraphs { seq_id })
        }
        "show-graph" => {
            if tokens.len() != 3 {
                return Err("construct-reasoning show-graph requires GRAPH_ID".to_string());
            }
            Ok(ShellCommand::ConstructReasoningShowGraph {
                graph_id: tokens[2].trim().to_string(),
            })
        }
        "list-inspection-actions" | "list-actions" => {
            if tokens.len() < 3 {
                return Err(
                    "construct-reasoning list-inspection-actions requires GRAPH_ID [--fact-id ID] [--annotation-id ID] [--candidate-id ID] [--evidence-id ID] [--seq-id ID] [--action-kind KIND] [--summary-id ID]"
                        .to_string(),
                );
            }
            let graph_id = tokens[2].trim().to_string();
            if graph_id.is_empty() {
                return Err(
                    "construct-reasoning list-inspection-actions requires non-empty GRAPH_ID"
                        .to_string(),
                );
            }
            let mut fact_id: Option<String> = None;
            let mut annotation_id: Option<String> = None;
            let mut candidate_id: Option<String> = None;
            let mut evidence_id: Option<String> = None;
            let mut seq_id: Option<String> = None;
            let mut action_kind: Option<String> = None;
            let mut summary_id: Option<String> = None;
            let mut idx = 3usize;
            while idx < tokens.len() {
                match tokens[idx].as_str() {
                    "--fact-id" | "--fact" => {
                        let flag = tokens[idx].clone();
                        fact_id = Some(parse_option_path(
                            tokens,
                            &mut idx,
                            &flag,
                            "construct-reasoning list-inspection-actions",
                        )?);
                    }
                    "--annotation-id" | "--annotation" => {
                        let flag = tokens[idx].clone();
                        annotation_id = Some(parse_option_path(
                            tokens,
                            &mut idx,
                            &flag,
                            "construct-reasoning list-inspection-actions",
                        )?);
                    }
                    "--candidate-id" | "--candidate" => {
                        let flag = tokens[idx].clone();
                        candidate_id = Some(parse_option_path(
                            tokens,
                            &mut idx,
                            &flag,
                            "construct-reasoning list-inspection-actions",
                        )?);
                    }
                    "--evidence-id" | "--evidence" => {
                        let flag = tokens[idx].clone();
                        evidence_id = Some(parse_option_path(
                            tokens,
                            &mut idx,
                            &flag,
                            "construct-reasoning list-inspection-actions",
                        )?);
                    }
                    "--seq-id" | "--seq" | "--sequence-id" | "--sequence" => {
                        let flag = tokens[idx].clone();
                        seq_id = Some(parse_option_path(
                            tokens,
                            &mut idx,
                            &flag,
                            "construct-reasoning list-inspection-actions",
                        )?);
                    }
                    "--action-kind" | "--kind" => {
                        let flag = tokens[idx].clone();
                        action_kind = Some(parse_option_path(
                            tokens,
                            &mut idx,
                            &flag,
                            "construct-reasoning list-inspection-actions",
                        )?);
                    }
                    "--summary-id" | "--summary" => {
                        let flag = tokens[idx].clone();
                        summary_id = Some(parse_option_path(
                            tokens,
                            &mut idx,
                            &flag,
                            "construct-reasoning list-inspection-actions",
                        )?);
                    }
                    other => {
                        return Err(format!(
                            "Unknown option '{other}' for construct-reasoning list-inspection-actions"
                        ));
                    }
                }
            }
            Ok(ShellCommand::ConstructReasoningListInspectionActions {
                graph_id,
                fact_id,
                annotation_id,
                candidate_id,
                evidence_id,
                seq_id,
                action_kind,
                summary_id,
            })
        }
        "run-inspection-action" | "compute-inspection-action-dotplot" | "dotplot-action" => {
            if tokens.len() < 4 {
                return Err(
                    "construct-reasoning run-inspection-action requires GRAPH_ID ACTION_ID [--word-size N] [--step N] [--max-mismatches N] [--tile-bp N] [--id DOTPLOT_ID] [--render-svg OUTPUT.svg]"
                        .to_string(),
                );
            }
            let graph_id = tokens[2].trim().to_string();
            let action_id = tokens[3].trim().to_string();
            if graph_id.is_empty() || action_id.is_empty() {
                return Err(
                    "construct-reasoning run-inspection-action requires non-empty GRAPH_ID and ACTION_ID"
                        .to_string(),
                );
            }
            let mut word_size = 12usize;
            let mut step_bp = 2usize;
            let mut max_mismatches = 0usize;
            let mut tile_bp: Option<usize> = None;
            let mut dotplot_id: Option<String> = None;
            let mut render_svg_path: Option<String> = None;
            let mut idx = 4usize;
            while idx < tokens.len() {
                match tokens[idx].as_str() {
                    "--word-size" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--word-size",
                            "construct-reasoning run-inspection-action",
                        )?;
                        word_size = raw.parse::<usize>().map_err(|e| {
                            format!(
                                "Invalid --word-size value '{raw}' for construct-reasoning run-inspection-action: {e}"
                            )
                        })?;
                    }
                    "--step" | "--step-bp" => {
                        let flag = tokens[idx].clone();
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            &flag,
                            "construct-reasoning run-inspection-action",
                        )?;
                        step_bp = raw.parse::<usize>().map_err(|e| {
                            format!(
                                "Invalid {flag} value '{raw}' for construct-reasoning run-inspection-action: {e}"
                            )
                        })?;
                    }
                    "--max-mismatches" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--max-mismatches",
                            "construct-reasoning run-inspection-action",
                        )?;
                        max_mismatches = raw.parse::<usize>().map_err(|e| {
                            format!(
                                "Invalid --max-mismatches value '{raw}' for construct-reasoning run-inspection-action: {e}"
                            )
                        })?;
                    }
                    "--tile-bp" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--tile-bp",
                            "construct-reasoning run-inspection-action",
                        )?;
                        tile_bp = Some(raw.parse::<usize>().map_err(|e| {
                            format!(
                                "Invalid --tile-bp value '{raw}' for construct-reasoning run-inspection-action: {e}"
                            )
                        })?);
                    }
                    "--id" | "--dotplot-id" => {
                        let flag = tokens[idx].clone();
                        dotplot_id = Some(parse_option_path(
                            tokens,
                            &mut idx,
                            &flag,
                            "construct-reasoning run-inspection-action",
                        )?);
                    }
                    "--render-svg" | "--output-svg" => {
                        let flag = tokens[idx].clone();
                        render_svg_path = Some(parse_option_path(
                            tokens,
                            &mut idx,
                            &flag,
                            "construct-reasoning run-inspection-action",
                        )?);
                    }
                    other => {
                        return Err(format!(
                            "Unknown option '{other}' for construct-reasoning run-inspection-action"
                        ));
                    }
                }
            }
            Ok(ShellCommand::ConstructReasoningRunInspectionAction {
                graph_id,
                action_id,
                word_size,
                step_bp,
                max_mismatches,
                tile_bp,
                dotplot_id,
                render_svg_path,
            })
        }
        "set-annotation-status" => {
            if tokens.len() != 5 {
                return Err(
                    "construct-reasoning set-annotation-status requires GRAPH_ID ANNOTATION_ID STATUS"
                        .to_string(),
                );
            }
            let graph_id = tokens[2].trim().to_string();
            let annotation_id = tokens[3].trim().to_string();
            if graph_id.is_empty() || annotation_id.is_empty() {
                return Err(
                    "construct-reasoning set-annotation-status requires non-empty GRAPH_ID and ANNOTATION_ID"
                        .to_string(),
                );
            }
            let editable_status = match tokens[4].trim().to_ascii_lowercase().as_str() {
                "draft" => EditableStatus::Draft,
                "accepted" => EditableStatus::Accepted,
                "rejected" => EditableStatus::Rejected,
                "locked" => EditableStatus::Locked,
                other => {
                    return Err(format!(
                        "Unsupported construct-reasoning annotation status '{other}' (expected draft|accepted|rejected|locked)"
                    ));
                }
            };
            Ok(ShellCommand::ConstructReasoningSetAnnotationStatus {
                graph_id,
                annotation_id,
                editable_status,
            })
        }
        "write-annotation" => {
            if tokens.len() != 4 {
                return Err(
                    "construct-reasoning write-annotation requires GRAPH_ID ANNOTATION_ID"
                        .to_string(),
                );
            }
            let graph_id = tokens[2].trim().to_string();
            let annotation_id = tokens[3].trim().to_string();
            if graph_id.is_empty() || annotation_id.is_empty() {
                return Err(
                    "construct-reasoning write-annotation requires non-empty GRAPH_ID and ANNOTATION_ID"
                        .to_string(),
                );
            }
            Ok(ShellCommand::ConstructReasoningWriteAnnotation {
                graph_id,
                annotation_id,
            })
        }
        "export-graph" => {
            if tokens.len() != 4 {
                return Err(
                    "construct-reasoning export-graph requires GRAPH_ID OUTPUT.json".to_string(),
                );
            }
            Ok(ShellCommand::ConstructReasoningExportGraph {
                graph_id: tokens[2].trim().to_string(),
                path: tokens[3].clone(),
            })
        }
        other => Err(format!(
            "Unknown construct-reasoning subcommand '{other}' (expected build-protein-dna-handoff, list-graphs, show-graph, set-annotation-status, write-annotation, export-graph)"
        )),
    }
}

pub(super) fn parse_seq_primer_command(tokens: &[String]) -> Result<ShellCommand, String> {
    if tokens.len() < 2 {
        return Err("seq-primer requires a subcommand: suggest".to_string());
    }
    match tokens[1].as_str() {
        "suggest" => {
            if tokens.len() < 4 {
                return Err(
                    "seq-primer suggest requires EXPECTED_SEQ_ID plus optional --primers/--primer values and/or --confirmation-report REPORT_ID [--min-3prime-anneal-bp N] [--predicted-read-length-bp N]"
                        .to_string(),
                );
            }
            let expected_seq_id = tokens[2].trim().to_string();
            if expected_seq_id.is_empty() {
                return Err("seq-primer suggest EXPECTED_SEQ_ID must not be empty".to_string());
            }
            let mut primer_seq_ids: Vec<String> = vec![];
            let mut confirmation_report_id: Option<String> = None;
            let mut min_3prime_anneal_bp = 18usize;
            let mut predicted_read_length_bp = 800usize;
            let mut idx = 3usize;
            while idx < tokens.len() {
                match tokens[idx].as_str() {
                    "--primers" => {
                        let raw =
                            parse_option_path(tokens, &mut idx, "--primers", "seq-primer suggest")?;
                        let parsed = raw
                            .split(',')
                            .map(str::trim)
                            .filter(|value| !value.is_empty())
                            .map(|value| value.to_string())
                            .collect::<Vec<_>>();
                        if parsed.is_empty() {
                            return Err(
                                "--primers for seq-primer suggest must include at least one ID"
                                    .to_string(),
                            );
                        }
                        primer_seq_ids.extend(parsed);
                    }
                    "--primer" => {
                        let raw =
                            parse_option_path(tokens, &mut idx, "--primer", "seq-primer suggest")?;
                        let trimmed = raw.trim();
                        if trimmed.is_empty() {
                            return Err(
                                "--primer for seq-primer suggest must not be empty".to_string()
                            );
                        }
                        primer_seq_ids.push(trimmed.to_string());
                    }
                    "--confirmation-report" | "--report-id" => {
                        let flag = tokens[idx].clone();
                        let raw = parse_option_path(tokens, &mut idx, &flag, "seq-primer suggest")?;
                        let trimmed = raw.trim();
                        confirmation_report_id = if trimmed.is_empty() {
                            None
                        } else {
                            Some(trimmed.to_string())
                        };
                    }
                    "--min-3prime-anneal-bp" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--min-3prime-anneal-bp",
                            "seq-primer suggest",
                        )?;
                        min_3prime_anneal_bp = raw.parse::<usize>().map_err(|e| {
                            format!(
                                "Invalid --min-3prime-anneal-bp value '{raw}' for seq-primer suggest: {e}"
                            )
                        })?;
                    }
                    "--predicted-read-length-bp" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--predicted-read-length-bp",
                            "seq-primer suggest",
                        )?;
                        predicted_read_length_bp = raw.parse::<usize>().map_err(|e| {
                            format!(
                                "Invalid --predicted-read-length-bp value '{raw}' for seq-primer suggest: {e}"
                            )
                        })?;
                    }
                    other => {
                        return Err(format!("Unknown option '{other}' for seq-primer suggest"));
                    }
                }
            }
            if primer_seq_ids.is_empty() && confirmation_report_id.is_none() {
                return Err(
                    "seq-primer suggest requires at least one primer via --primers/--primer or a saved report via --confirmation-report"
                        .to_string(),
                );
            }
            Ok(ShellCommand::SeqPrimerSuggest {
                expected_seq_id,
                primer_seq_ids,
                confirmation_report_id,
                min_3prime_anneal_bp,
                predicted_read_length_bp,
            })
        }
        other => Err(format!(
            "Unknown seq-primer subcommand '{other}' (expected suggest)"
        )),
    }
}

pub(super) fn parse_cutrun_command(tokens: &[String]) -> Result<ShellCommand, String> {
    if tokens.len() < 2 {
        return Err("cutrun requires a subcommand: list, status, prepare, or project".to_string());
    }
    match tokens[1].as_str() {
        "list" => {
            let mut filter: Option<String> = None;
            let mut catalog_path: Option<String> = None;
            let mut idx = 2usize;
            while idx < tokens.len() {
                match tokens[idx].as_str() {
                    "--filter" => {
                        filter = Some(parse_option_path(
                            tokens,
                            &mut idx,
                            "--filter",
                            "cutrun list",
                        )?);
                    }
                    "--catalog" => {
                        catalog_path = Some(parse_option_path(
                            tokens,
                            &mut idx,
                            "--catalog",
                            "cutrun list",
                        )?);
                    }
                    other => return Err(format!("Unknown option '{other}' for cutrun list")),
                }
            }
            Ok(ShellCommand::CutRunList {
                filter,
                catalog_path,
            })
        }
        "status" => {
            if tokens.len() < 3 {
                return Err(
                    "cutrun status requires DATASET_ID [--catalog PATH] [--cache-dir PATH]"
                        .to_string(),
                );
            }
            let dataset_id = tokens[2].trim().to_string();
            if dataset_id.is_empty() {
                return Err("cutrun status requires a non-empty DATASET_ID".to_string());
            }
            let mut catalog_path: Option<String> = None;
            let mut cache_dir: Option<String> = None;
            let mut idx = 3usize;
            while idx < tokens.len() {
                match tokens[idx].as_str() {
                    "--catalog" => {
                        catalog_path = Some(parse_option_path(
                            tokens,
                            &mut idx,
                            "--catalog",
                            "cutrun status",
                        )?);
                    }
                    "--cache-dir" => {
                        cache_dir = Some(parse_option_path(
                            tokens,
                            &mut idx,
                            "--cache-dir",
                            "cutrun status",
                        )?);
                    }
                    other => return Err(format!("Unknown option '{other}' for cutrun status")),
                }
            }
            Ok(ShellCommand::CutRunStatus {
                dataset_id,
                catalog_path,
                cache_dir,
            })
        }
        "prepare" => {
            if tokens.len() < 3 {
                return Err(
                    "cutrun prepare requires DATASET_ID [--catalog PATH] [--cache-dir PATH]"
                        .to_string(),
                );
            }
            let dataset_id = tokens[2].trim().to_string();
            if dataset_id.is_empty() {
                return Err("cutrun prepare requires a non-empty DATASET_ID".to_string());
            }
            let mut catalog_path: Option<String> = None;
            let mut cache_dir: Option<String> = None;
            let mut idx = 3usize;
            while idx < tokens.len() {
                match tokens[idx].as_str() {
                    "--catalog" => {
                        catalog_path = Some(parse_option_path(
                            tokens,
                            &mut idx,
                            "--catalog",
                            "cutrun prepare",
                        )?);
                    }
                    "--cache-dir" => {
                        cache_dir = Some(parse_option_path(
                            tokens,
                            &mut idx,
                            "--cache-dir",
                            "cutrun prepare",
                        )?);
                    }
                    other => return Err(format!("Unknown option '{other}' for cutrun prepare")),
                }
            }
            Ok(ShellCommand::CutRunPrepare {
                dataset_id,
                catalog_path,
                cache_dir,
            })
        }
        "project" => {
            if tokens.len() < 4 {
                return Err(
                    "cutrun project requires SEQ_ID DATASET_ID [--no-peaks] [--no-signal] [--clear-existing] [--catalog PATH] [--cache-dir PATH]"
                        .to_string(),
                );
            }
            let seq_id = tokens[2].trim().to_string();
            let dataset_id = tokens[3].trim().to_string();
            if seq_id.is_empty() {
                return Err("cutrun project requires a non-empty SEQ_ID".to_string());
            }
            if dataset_id.is_empty() {
                return Err("cutrun project requires a non-empty DATASET_ID".to_string());
            }
            let mut include_peaks = true;
            let mut include_signal = true;
            let mut clear_existing = false;
            let mut catalog_path: Option<String> = None;
            let mut cache_dir: Option<String> = None;
            let mut idx = 4usize;
            while idx < tokens.len() {
                match tokens[idx].as_str() {
                    "--no-peaks" => {
                        include_peaks = false;
                        idx += 1;
                    }
                    "--no-signal" => {
                        include_signal = false;
                        idx += 1;
                    }
                    "--clear-existing" => {
                        clear_existing = true;
                        idx += 1;
                    }
                    "--catalog" => {
                        catalog_path = Some(parse_option_path(
                            tokens,
                            &mut idx,
                            "--catalog",
                            "cutrun project",
                        )?);
                    }
                    "--cache-dir" => {
                        cache_dir = Some(parse_option_path(
                            tokens,
                            &mut idx,
                            "--cache-dir",
                            "cutrun project",
                        )?);
                    }
                    other => return Err(format!("Unknown option '{other}' for cutrun project")),
                }
            }
            if !include_peaks && !include_signal {
                return Err(
                    "cutrun project requires at least one of peaks or signal to remain enabled"
                        .to_string(),
                );
            }
            Ok(ShellCommand::CutRunProject {
                seq_id,
                dataset_id,
                include_peaks,
                include_signal,
                clear_existing,
                catalog_path,
                cache_dir,
            })
        }
        "interpret" => {
            if tokens.len() < 3 {
                return Err(
                    "cutrun interpret requires SEQ_ID plus either INPUT_R1 [INPUT_R2] or --dataset DATASET_ID [--catalog PATH] [--cache-dir PATH] [--format fasta|fastq] [--layout single_end|paired_end] [--flank-bp N] [--report-id ID] [--checkpoint-path PATH] [--checkpoint-every-reads N] [--seed-kmer-len N] [--min-seed-matches N] [--max-mismatches N] [--min-identity F] [--max-fragment-span-bp N] [--deduplicate-fragments|--no-deduplicate-fragments]"
                        .to_string(),
                );
            }
            let seq_id = tokens[2].trim().to_string();
            if seq_id.is_empty() {
                return Err("cutrun interpret requires a non-empty SEQ_ID".to_string());
            }
            let mut idx = 3usize;
            let mut input_r1_path: Option<String> = None;
            let mut input_r2_path: Option<String> = None;
            if idx < tokens.len() && !tokens[idx].starts_with("--") {
                let raw = tokens[idx].trim();
                if raw.is_empty() {
                    return Err("cutrun interpret INPUT_R1 must not be empty".to_string());
                }
                input_r1_path = Some(raw.to_string());
                idx += 1;
                if idx < tokens.len() && !tokens[idx].starts_with("--") {
                    let raw = tokens[idx].trim();
                    if raw.is_empty() {
                        return Err("cutrun interpret INPUT_R2 must not be empty".to_string());
                    }
                    input_r2_path = Some(raw.to_string());
                    idx += 1;
                }
            }
            let mut dataset_id: Option<String> = None;
            let mut catalog_path: Option<String> = None;
            let mut cache_dir: Option<String> = None;
            let mut input_format = CutRunInputFormat::Fasta;
            let mut read_layout = CutRunReadLayout::SingleEnd;
            let mut roi_flank_bp = 150usize;
            let mut report_id: Option<String> = None;
            let mut checkpoint_path: Option<String> = None;
            let mut checkpoint_every_reads = 500usize;
            let mut seed_filter = CutRunSeedFilterConfig::default();
            let mut align_config = CutRunAlignConfig::default();
            let mut deduplicate_fragments = true;
            while idx < tokens.len() {
                match tokens[idx].as_str() {
                    "--dataset" => {
                        let raw =
                            parse_option_path(tokens, &mut idx, "--dataset", "cutrun interpret")?;
                        if raw.trim().is_empty() {
                            return Err("cutrun interpret --dataset must not be empty".to_string());
                        }
                        dataset_id = Some(raw);
                    }
                    "--catalog" => {
                        catalog_path = Some(parse_option_path(
                            tokens,
                            &mut idx,
                            "--catalog",
                            "cutrun interpret",
                        )?);
                    }
                    "--cache-dir" => {
                        cache_dir = Some(parse_option_path(
                            tokens,
                            &mut idx,
                            "--cache-dir",
                            "cutrun interpret",
                        )?);
                    }
                    "--format" => {
                        let raw =
                            parse_option_path(tokens, &mut idx, "--format", "cutrun interpret")?;
                        input_format = match raw.trim().to_ascii_lowercase().as_str() {
                            "fasta" => CutRunInputFormat::Fasta,
                            "fastq" => CutRunInputFormat::Fastq,
                            other => {
                                return Err(format!(
                                    "Unknown CUT&RUN input format '{other}' (expected fasta or fastq)"
                                ));
                            }
                        };
                    }
                    "--layout" => {
                        let raw =
                            parse_option_path(tokens, &mut idx, "--layout", "cutrun interpret")?;
                        read_layout = match raw.trim().to_ascii_lowercase().as_str() {
                            "single_end" | "single-end" | "single" => CutRunReadLayout::SingleEnd,
                            "paired_end" | "paired-end" | "paired" => CutRunReadLayout::PairedEnd,
                            other => {
                                return Err(format!(
                                    "Unknown CUT&RUN read layout '{other}' (expected single_end or paired_end)"
                                ));
                            }
                        };
                    }
                    "--flank-bp" | "--roi-flank-bp" => {
                        let flag = tokens[idx].clone();
                        let raw = parse_option_path(tokens, &mut idx, &flag, "cutrun interpret")?;
                        roi_flank_bp = raw.parse::<usize>().map_err(|e| {
                            format!("Invalid {flag} value '{raw}' for cutrun interpret: {e}")
                        })?;
                    }
                    "--report-id" => {
                        report_id = Some(parse_option_path(
                            tokens,
                            &mut idx,
                            "--report-id",
                            "cutrun interpret",
                        )?);
                    }
                    "--checkpoint-path" => {
                        checkpoint_path = Some(parse_option_path(
                            tokens,
                            &mut idx,
                            "--checkpoint-path",
                            "cutrun interpret",
                        )?);
                    }
                    "--checkpoint-every-reads" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--checkpoint-every-reads",
                            "cutrun interpret",
                        )?;
                        checkpoint_every_reads = raw.parse::<usize>().map_err(|e| {
                            format!(
                                "Invalid --checkpoint-every-reads value '{raw}' for cutrun interpret: {e}"
                            )
                        })?;
                    }
                    "--seed-kmer-len" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--seed-kmer-len",
                            "cutrun interpret",
                        )?;
                        seed_filter.kmer_len = raw.parse::<usize>().map_err(|e| {
                            format!(
                                "Invalid --seed-kmer-len value '{raw}' for cutrun interpret: {e}"
                            )
                        })?;
                    }
                    "--min-seed-matches" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--min-seed-matches",
                            "cutrun interpret",
                        )?;
                        seed_filter.min_seed_matches = raw.parse::<usize>().map_err(|e| {
                            format!(
                                "Invalid --min-seed-matches value '{raw}' for cutrun interpret: {e}"
                            )
                        })?;
                    }
                    "--max-mismatches" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--max-mismatches",
                            "cutrun interpret",
                        )?;
                        align_config.max_mismatches = raw.parse::<usize>().map_err(|e| {
                            format!(
                                "Invalid --max-mismatches value '{raw}' for cutrun interpret: {e}"
                            )
                        })?;
                    }
                    "--min-identity" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--min-identity",
                            "cutrun interpret",
                        )?;
                        align_config.min_identity_fraction = raw.parse::<f64>().map_err(|e| {
                            format!(
                                "Invalid --min-identity value '{raw}' for cutrun interpret: {e}"
                            )
                        })?;
                    }
                    "--max-fragment-span-bp" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--max-fragment-span-bp",
                            "cutrun interpret",
                        )?;
                        align_config.max_fragment_span_bp = raw.parse::<usize>().map_err(|e| {
                            format!("Invalid --max-fragment-span-bp value '{raw}' for cutrun interpret: {e}")
                        })?;
                    }
                    "--deduplicate-fragments" => {
                        deduplicate_fragments = true;
                        idx += 1;
                    }
                    "--no-deduplicate-fragments" => {
                        deduplicate_fragments = false;
                        idx += 1;
                    }
                    other => return Err(format!("Unknown option '{other}' for cutrun interpret")),
                }
            }
            if dataset_id.is_some() && input_r1_path.is_some() {
                return Err(
                    "cutrun interpret accepts either positional INPUT_R1 [INPUT_R2] or --dataset DATASET_ID, not both"
                        .to_string(),
                );
            }
            if dataset_id.is_none() && input_r1_path.is_none() {
                return Err(
                    "cutrun interpret requires INPUT_R1 [INPUT_R2] or --dataset DATASET_ID"
                        .to_string(),
                );
            }
            Ok(ShellCommand::CutRunInterpret {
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
        }
        "list-read-reports" => {
            if tokens.len() > 3 {
                return Err(
                    "cutrun list-read-reports expects at most one optional SEQ_ID".to_string(),
                );
            }
            let seq_id = if tokens.len() == 3 {
                let raw = tokens[2].trim();
                if raw.is_empty() {
                    None
                } else {
                    Some(raw.to_string())
                }
            } else {
                None
            };
            Ok(ShellCommand::CutRunListReadReports { seq_id })
        }
        "show-read-report" => {
            if tokens.len() != 3 {
                return Err("cutrun show-read-report requires REPORT_ID".to_string());
            }
            let report_id = tokens[2].trim().to_string();
            if report_id.is_empty() {
                return Err("cutrun show-read-report REPORT_ID must not be empty".to_string());
            }
            Ok(ShellCommand::CutRunShowReadReport { report_id })
        }
        "export-coverage" => {
            if tokens.len() < 4 {
                return Err(
                    "cutrun export-coverage requires REPORT_ID OUTPUT.tsv [--kind coverage|cut_sites|fragments]"
                        .to_string(),
                );
            }
            let report_id = tokens[2].trim().to_string();
            let path = tokens[3].trim().to_string();
            if report_id.is_empty() {
                return Err("cutrun export-coverage REPORT_ID must not be empty".to_string());
            }
            if path.is_empty() {
                return Err("cutrun export-coverage OUTPUT.tsv must not be empty".to_string());
            }
            let mut kind = CutRunCoverageKind::Coverage;
            let mut idx = 4usize;
            while idx < tokens.len() {
                match tokens[idx].as_str() {
                    "--kind" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--kind",
                            "cutrun export-coverage",
                        )?;
                        kind = match raw.trim().to_ascii_lowercase().as_str() {
                            "coverage" => CutRunCoverageKind::Coverage,
                            "cut_sites" | "cut-sites" => CutRunCoverageKind::CutSites,
                            "fragments" => CutRunCoverageKind::Fragments,
                            other => {
                                return Err(format!(
                                    "Unknown CUT&RUN coverage kind '{other}' (expected coverage, cut_sites, or fragments)"
                                ));
                            }
                        };
                    }
                    other => {
                        return Err(format!(
                            "Unknown option '{other}' for cutrun export-coverage"
                        ));
                    }
                }
            }
            Ok(ShellCommand::CutRunExportCoverage {
                report_id,
                path,
                kind,
            })
        }
        "inspect-regulatory-support" => {
            if tokens.len() < 3 {
                return Err(
                    "cutrun inspect-regulatory-support requires SEQ_ID [--dataset DATASET_ID]... [--read-report REPORT_ID]... [--catalog PATH] [--cache-dir PATH] [--promoter-search-start N] [--promoter-search-end N] [--neighbor-window-bp N] [--species-filter NAME]... [--path FILE.json]"
                        .to_string(),
                );
            }
            let seq_id = tokens[2].trim().to_string();
            if seq_id.is_empty() {
                return Err(
                    "cutrun inspect-regulatory-support requires a non-empty SEQ_ID".to_string(),
                );
            }
            let mut dataset_ids = vec![];
            let mut read_report_ids = vec![];
            let mut catalog_path: Option<String> = None;
            let mut cache_dir: Option<String> = None;
            let mut promoter_search_start_0based: Option<usize> = None;
            let mut promoter_search_end_0based_exclusive: Option<usize> = None;
            let mut neighbor_window_bp = 150usize;
            let mut species_filters = vec![];
            let mut output_path: Option<String> = None;
            let mut idx = 3usize;
            while idx < tokens.len() {
                match tokens[idx].as_str() {
                    "--dataset" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--dataset",
                            "cutrun inspect-regulatory-support",
                        )?;
                        let trimmed = raw.trim();
                        if trimmed.is_empty() {
                            return Err(
                                "cutrun inspect-regulatory-support --dataset must not be empty"
                                    .to_string(),
                            );
                        }
                        dataset_ids.push(trimmed.to_string());
                    }
                    "--read-report" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--read-report",
                            "cutrun inspect-regulatory-support",
                        )?;
                        let trimmed = raw.trim();
                        if trimmed.is_empty() {
                            return Err(
                                "cutrun inspect-regulatory-support --read-report must not be empty"
                                    .to_string(),
                            );
                        }
                        read_report_ids.push(trimmed.to_string());
                    }
                    "--catalog" => {
                        catalog_path = Some(parse_option_path(
                            tokens,
                            &mut idx,
                            "--catalog",
                            "cutrun inspect-regulatory-support",
                        )?);
                    }
                    "--cache-dir" | "--cache_dir" => {
                        let flag = tokens[idx].clone();
                        cache_dir = Some(parse_option_path(
                            tokens,
                            &mut idx,
                            &flag,
                            "cutrun inspect-regulatory-support",
                        )?);
                    }
                    "--promoter-search-start" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--promoter-search-start",
                            "cutrun inspect-regulatory-support",
                        )?;
                        promoter_search_start_0based =
                            Some(raw.parse::<usize>().map_err(|e| {
                                format!("Invalid --promoter-search-start value '{raw}' for cutrun inspect-regulatory-support: {e}")
                            })?);
                    }
                    "--promoter-search-end" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--promoter-search-end",
                            "cutrun inspect-regulatory-support",
                        )?;
                        promoter_search_end_0based_exclusive =
                            Some(raw.parse::<usize>().map_err(|e| {
                                format!("Invalid --promoter-search-end value '{raw}' for cutrun inspect-regulatory-support: {e}")
                            })?);
                    }
                    "--neighbor-window-bp" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--neighbor-window-bp",
                            "cutrun inspect-regulatory-support",
                        )?;
                        neighbor_window_bp = raw.parse::<usize>().map_err(|e| {
                            format!("Invalid --neighbor-window-bp value '{raw}' for cutrun inspect-regulatory-support: {e}")
                        })?;
                    }
                    "--species-filter" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--species-filter",
                            "cutrun inspect-regulatory-support",
                        )?;
                        let trimmed = raw.trim();
                        if !trimmed.is_empty() {
                            species_filters.push(trimmed.to_string());
                        }
                    }
                    "--path" => {
                        output_path = Some(parse_option_path(
                            tokens,
                            &mut idx,
                            "--path",
                            "cutrun inspect-regulatory-support",
                        )?);
                    }
                    other => {
                        return Err(format!(
                            "Unknown option '{other}' for cutrun inspect-regulatory-support"
                        ));
                    }
                }
            }
            if dataset_ids.is_empty() && read_report_ids.is_empty() {
                return Err(
                    "cutrun inspect-regulatory-support requires at least one --dataset or --read-report"
                        .to_string(),
                );
            }
            Ok(ShellCommand::CutRunInspectRegulatorySupport {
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
        }
        "gene-set-regulatory-support" | "gene_set_regulatory_support" => {
            let context = "cutrun gene-set-regulatory-support";
            let mut idx = 2usize;
            let mut genome_id: Option<String> = None;
            if idx < tokens.len() && !tokens[idx].starts_with("--") {
                genome_id = Some(tokens[idx].trim().to_string());
                idx += 1;
            }
            let mut source_args = GeneSetSourceArgs::default();
            let mut resolution: Option<GeneSetResolutionReport> = None;
            let mut promoter_cohort: Option<GeneSetPromoterCohortReport> = None;
            let mut relationship = GeneSetCohortRelationship::Unspecified;
            let mut dataset_ids = vec![];
            let mut read_report_ids = vec![];
            let mut upstream_bp = DEFAULT_PROMOTER_WINDOW_UPSTREAM_BP;
            let mut downstream_bp = DEFAULT_PROMOTER_WINDOW_DOWNSTREAM_BP;
            let mut neighbor_window_bp = 150usize;
            let mut species_filters = vec![];
            let mut gene_group_catalog_path: Option<String> = None;
            let mut genome_catalog_path: Option<String> = None;
            let mut cache_dir: Option<String> = None;
            let mut allow_draft = false;
            let mut allow_deprecated = false;
            let mut output_path: Option<String> = None;
            while idx < tokens.len() {
                if parse_gene_set_source_option(tokens, &mut idx, context, &mut source_args)? {
                    continue;
                }
                match tokens[idx].as_str() {
                    "--genome" | "--genome-id" | "--genome_id" => {
                        let flag = tokens[idx].clone();
                        genome_id = Some(parse_option_path(tokens, &mut idx, &flag, context)?);
                    }
                    "--resolution" | "--gene-set-resolution" | "--gene_set_resolution" => {
                        let flag = tokens[idx].clone();
                        let raw = parse_option_path(tokens, &mut idx, &flag, context)?;
                        resolution = Some(parse_required_json_payload::<GeneSetResolutionReport>(
                            &raw,
                            "gene-set resolution",
                        )?);
                    }
                    "--promoter-cohort" | "--promoter_cohort" => {
                        let flag = tokens[idx].clone();
                        let raw = parse_option_path(tokens, &mut idx, &flag, context)?;
                        promoter_cohort = Some(parse_required_json_payload::<
                            GeneSetPromoterCohortReport,
                        >(
                            &raw, "gene-set promoter cohort"
                        )?);
                    }
                    "--relationship" => {
                        let raw = parse_option_path(tokens, &mut idx, "--relationship", context)?;
                        relationship = parse_gene_set_relationship(&raw, context)?;
                    }
                    "--dataset" => {
                        let raw = parse_option_path(tokens, &mut idx, "--dataset", context)?;
                        let trimmed = raw.trim();
                        if trimmed.is_empty() {
                            return Err(format!("{context} --dataset must not be empty"));
                        }
                        dataset_ids.push(trimmed.to_string());
                    }
                    "--read-report" => {
                        let raw = parse_option_path(tokens, &mut idx, "--read-report", context)?;
                        let trimmed = raw.trim();
                        if trimmed.is_empty() {
                            return Err(format!("{context} --read-report must not be empty"));
                        }
                        read_report_ids.push(trimmed.to_string());
                    }
                    "--upstream-bp" | "--upstream_bp" => {
                        let flag = tokens[idx].clone();
                        let raw = parse_option_path(tokens, &mut idx, &flag, context)?;
                        upstream_bp = raw.parse::<usize>().map_err(|e| {
                            format!("Invalid {flag} value '{raw}' for {context}: {e}")
                        })?;
                    }
                    "--downstream-bp" | "--downstream_bp" => {
                        let flag = tokens[idx].clone();
                        let raw = parse_option_path(tokens, &mut idx, &flag, context)?;
                        downstream_bp = raw.parse::<usize>().map_err(|e| {
                            format!("Invalid {flag} value '{raw}' for {context}: {e}")
                        })?;
                    }
                    "--neighbor-window-bp" | "--neighbor_window_bp" => {
                        let flag = tokens[idx].clone();
                        let raw = parse_option_path(tokens, &mut idx, &flag, context)?;
                        neighbor_window_bp = raw.parse::<usize>().map_err(|e| {
                            format!("Invalid {flag} value '{raw}' for {context}: {e}")
                        })?;
                    }
                    "--species-filter" => {
                        let raw = parse_option_path(tokens, &mut idx, "--species-filter", context)?;
                        let trimmed = raw.trim();
                        if !trimmed.is_empty() {
                            species_filters.push(trimmed.to_string());
                        }
                    }
                    "--catalog" | "--gene-group-catalog" | "--gene_group_catalog" => {
                        let flag = tokens[idx].clone();
                        gene_group_catalog_path =
                            Some(parse_option_path(tokens, &mut idx, &flag, context)?);
                    }
                    "--genome-catalog" | "--genome_catalog" => {
                        let flag = tokens[idx].clone();
                        genome_catalog_path =
                            Some(parse_option_path(tokens, &mut idx, &flag, context)?);
                    }
                    "--cache-dir" | "--cache_dir" => {
                        let flag = tokens[idx].clone();
                        cache_dir = Some(parse_option_path(tokens, &mut idx, &flag, context)?);
                    }
                    "--allow-draft" | "--allow_draft" => {
                        allow_draft = true;
                        idx += 1;
                    }
                    "--allow-deprecated" | "--allow_deprecated" => {
                        allow_deprecated = true;
                        idx += 1;
                    }
                    "--path" | "--output" => {
                        let flag = tokens[idx].clone();
                        output_path = Some(parse_option_path(tokens, &mut idx, &flag, context)?);
                    }
                    other => return Err(format!("Unknown option '{other}' for {context}")),
                }
            }
            if dataset_ids.is_empty() && read_report_ids.is_empty() {
                return Err(format!(
                    "{context} requires at least one --dataset or --read-report"
                ));
            }
            let source = build_gene_set_request_from_args(source_args, context)?;
            if promoter_cohort.is_none() && source.is_none() && resolution.is_none() {
                return Err(format!(
                    "{context} requires --promoter-cohort JSON, --resolution JSON, or a gene-set source"
                ));
            }
            if promoter_cohort.is_none() && genome_id.is_none() {
                return Err(format!(
                    "{context} requires GENOME_ID or --genome when not using --promoter-cohort"
                ));
            }
            Ok(ShellCommand::CutRunGeneSetRegulatorySupport {
                genome_id,
                source,
                resolution: resolution.map(Box::new),
                promoter_cohort: promoter_cohort.map(Box::new),
                relationship,
                dataset_ids,
                read_report_ids,
                upstream_bp,
                downstream_bp,
                neighbor_window_bp,
                species_filters,
                gene_group_catalog_path,
                genome_catalog_path,
                cache_dir,
                allow_draft,
                allow_deprecated,
                output_path,
            })
        }
        other => Err(format!(
            "Unknown cutrun subcommand '{other}' (expected list, status, prepare, project, interpret, list-read-reports, show-read-report, export-coverage, inspect-regulatory-support, or gene-set-regulatory-support)"
        )),
    }
}

pub(super) fn parse_rna_reads_command(tokens: &[String]) -> Result<ShellCommand, String> {
    if tokens.len() < 2 {
        return Err(
            "rna-reads requires a subcommand: preflight-isoforms, interpret, batch-map, align-report, list-reports, show-report, show-alignment, summarize-gene-support, inspect-gene-support, inspect-alignments, inspect-concatemers, build-transcript-index, allele-hash-screen, materialize-hits, export-report, export-hits-fasta, export-sample-sheet, export-target-quality, export-paths-tsv, export-abundance-tsv, export-dexseq-annotation-gff, export-dexseq-counts-tsv, export-score-density-svg, export-alignments-tsv, export-isoform-triage-tsv, export-alignment-dotplot-svg"
                .to_string(),
        );
    }
    match tokens[1].as_str() {
        "primer-panel-validate" => {
            if tokens.len() != 3 && !(tokens.len() == 4 && tokens[3] == "--seal") {
                return Err(
                    "Use rna-reads primer-panel-validate PANEL_BINDING_JSON_OR_@FILE [--seal]"
                        .into(),
                );
            }
            let panel = parse_required_json_payload::<crate::engine::RnaPrimerPanelBinding>(
                &tokens[2],
                "primer panel binding",
            )?;
            Ok(ShellCommand::Op {
                payload: serde_json::to_string(&Operation::ValidateRnaPrimerPanel {
                    panel: Box::new(panel),
                    seal: tokens.len() == 4,
                })
                .map_err(|e| e.to_string())?,
            })
        }
        "coding-models-derive" => {
            if tokens.len() != 3 {
                return Err("Use rna-reads coding-models-derive REQUEST_JSON_OR_@FILE".into());
            }
            let request = parse_required_json_payload::<crate::allele_hash_screen::CodingTranscriptModelsRequest>(
                &tokens[2], "coding transcript models request",
            )?;
            Ok(ShellCommand::Op {
                payload: serde_json::to_string(&Operation::DeriveCodingTranscriptModels {
                    request: Box::new(request),
                }).map_err(|e| e.to_string())?,
            })
        }
        "transcript-annotation-prepare" | "transcript-annotation-cancel" => {
            if tokens.len() != 3 {
                return Err("Use rna-reads transcript-annotation-prepare|transcript-annotation-cancel REQUEST_JSON_OR_@FILE".into());
            }
            let request = Box::new(parse_required_json_payload::<
                crate::engine::PrepareObservedTranscriptAnnotationRequest,
            >(
                &tokens[2], "observed transcript annotation request"
            )?);
            let op = if tokens[1] == "transcript-annotation-prepare" {
                Operation::PrepareObservedTranscriptAnnotation { request }
            } else {
                Operation::CancelObservedTranscriptAnnotation { request }
            };
            Ok(ShellCommand::Op {
                payload: serde_json::to_string(&op).map_err(|e| e.to_string())?,
            })
        }
        "splice-junctions-assess" | "splice-junctions-cancel" => {
            if tokens.len() != 3 {
                return Err("Use rna-reads splice-junctions-assess|splice-junctions-cancel REQUEST_JSON_OR_@FILE".into());
            }
            let request = Box::new(parse_required_json_payload::<
                crate::engine::AssessObservedSpliceJunctionsRequest,
            >(&tokens[2], "observed junction request")?);
            let op = if tokens[1] == "splice-junctions-assess" {
                Operation::AssessObservedSpliceJunctions { request }
            } else {
                Operation::CancelObservedSpliceJunctions { request }
            };
            Ok(ShellCommand::Op {
                payload: serde_json::to_string(&op).map_err(|e| e.to_string())?,
            })
        }
        "splice-junctions-show" => {
            if tokens.len() < 3 {
                return Err("Use rna-reads splice-junctions-show REPORT [--table TABLE.tsv] [--rows N] [--binding JSON_OR_@FILE] [--verify-artifacts]".into());
            }
            let (mut rows, mut binding, mut table, mut verify) = (None, None, None, false);
            let mut i = 3;
            while i < tokens.len() {
                if tokens[i] == "--verify-artifacts" && !verify {
                    verify = true;
                    i += 1;
                    continue;
                }
                let value = tokens.get(i + 1).ok_or("Missing option value")?;
                match tokens[i].as_str() {
                    "--rows" if rows.is_none() => {
                        rows = Some(value.parse::<usize>().map_err(|_| "Invalid row count")?)
                    }
                    "--table" if table.is_none() => table = Some(value.clone()),
                    "--binding" if binding.is_none() => {
                        binding = Some(Box::new(parse_required_json_payload::<
                            crate::engine::ObservedSpliceJunctionResultBinding,
                        >(
                            value, "observed junction result binding"
                        )?))
                    }
                    _ => return Err("Unknown or duplicate splice-junctions-show option".into()),
                }
                i += 2;
            }
            let rows = rows.unwrap_or(0);
            if rows > 1000 {
                return Err("Rows must be 0..1000".into());
            }
            let op = Operation::InspectObservedSpliceJunctions {
                path: tokens[2].clone(),
                expected_result: binding,
                table: table.unwrap_or_else(|| "junction_assessment.tsv".into()),
                rows,
                verify_artifacts: verify,
            };
            Ok(ShellCommand::Op {
                payload: serde_json::to_string(&op).map_err(|e| e.to_string())?,
            })
        }
        "read-ends" => {
            if tokens.len() != 3 {
                return Err("Use rna-reads read-ends COMMAND_JSON_OR_@FILE".into());
            }
            let command = Box::new(
                parse_required_json_payload::<crate::rna_read_ends::Command>(
                    &tokens[2],
                    "read-end command",
                )?,
            );
            Ok(ShellCommand::Op {
                payload: serde_json::to_string(&Operation::RnaReadEnds { command })
                    .map_err(|e| e.to_string())?,
            })
        }
        "transcript-structures-from-sam" | "transcript-structures-from-sam-cancel" => {
            if tokens.len() != 3 {
                return Err("Use rna-reads transcript-structures-from-sam|transcript-structures-from-sam-cancel REQUEST_JSON_OR_@FILE".into());
            }
            let request = Box::new(parse_required_json_payload::<
                crate::engine::SummarizeObservedTranscriptStructuresFromSamRequest,
            >(&tokens[2], "observed SAM request")?);
            let op = if tokens[1] == "transcript-structures-from-sam" {
                Operation::SummarizeObservedTranscriptStructuresFromSam { request }
            } else {
                Operation::CancelObservedTranscriptStructuresFromSam { request }
            };
            Ok(ShellCommand::Op {
                payload: serde_json::to_string(&op).map_err(|e| e.to_string())?,
            })
        }
        "transcript-structures" | "transcript-structures-cancel" => {
            if tokens.len() != 3 {
                return Err("Use rna-reads transcript-structures|transcript-structures-cancel REQUEST_JSON_OR_@FILE".into());
            }
            let request = Box::new(parse_required_json_payload::<
                crate::engine::SummarizeObservedTranscriptStructuresRequest,
            >(&tokens[2], "observed transcript request")?);
            let op = if tokens[1] == "transcript-structures" {
                Operation::SummarizeObservedTranscriptStructures { request }
            } else {
                Operation::CancelObservedTranscriptStructures { request }
            };
            Ok(ShellCommand::Op {
                payload: serde_json::to_string(&op).map_err(|e| e.to_string())?,
            })
        }
        "transcript-structures-show" | "transcript-structures-from-sam-show" => {
            if tokens.len() < 3 {
                return Err("Use rna-reads transcript-structures-show REPORT [--table TABLE.tsv] [--rows N] [--binding JSON_OR_@FILE] [--verify-artifacts]".into());
            }
            let (mut rows, mut binding, mut table, mut verify) = (None, None, None, false);
            let mut i = 3;
            while i < tokens.len() {
                if tokens[i] == "--verify-artifacts" && !verify {
                    verify = true;
                    i += 1;
                    continue;
                }
                let value = tokens.get(i + 1).ok_or("Missing option value")?;
                match tokens[i].as_str() {
                    "--rows" if rows.is_none() => {
                        rows = Some(value.parse::<usize>().map_err(|_| "Invalid row count")?)
                    }
                    "--table" if table.is_none() => table = Some(value.clone()),
                    "--binding" if binding.is_none() => {
                        binding = Some(value.clone())
                    }
                    _ => {
                        return Err("Unknown or duplicate transcript-structures-show option".into());
                    }
                }
                i += 2;
            }
            let rows = rows.unwrap_or(0);
            if rows > 1000 {
                return Err("Rows must be 0..1000".into());
            }
            let op = if tokens[1] == "transcript-structures-from-sam-show" {
                Operation::InspectObservedTranscriptStructuresFromSam {
                    path: tokens[2].clone(),
                    expected_result: binding.map(|raw| parse_required_json_payload::<
                        crate::engine::ObservedSamResultBinding,
                    >(&raw, "observed SAM result binding").map(Box::new)).transpose()?,
                    table: table.unwrap_or_else(|| "query_structures.tsv".into()),
                    rows,
                    verify_artifacts: verify,
                }
            } else {
                Operation::InspectObservedTranscriptStructures {
                    path: tokens[2].clone(),
                    expected_result: binding.map(|raw| parse_required_json_payload::<
                        crate::engine::ObservedTranscriptStructuresResultBinding,
                    >(&raw, "observed transcript result binding").map(Box::new)).transpose()?,
                    table: table.unwrap_or_else(|| "read_structures.tsv".into()),
                    rows,
                    verify_artifacts: verify,
                }
            };
            Ok(ShellCommand::Op {
                payload: serde_json::to_string(&op).map_err(|e| e.to_string())?,
            })
        }
        "primer-junctions" => {
            if tokens.len() != 3 {
                return Err("rna-reads primer-junctions requires REQUEST_JSON_OR_@FILE".into());
            }
            let request = parse_required_json_payload::<crate::engine::InspectPrimerPayloadJunctionsRequest>(
                &tokens[2], "primer-payload junction inspection request",
            )?;
            Ok(ShellCommand::Op { payload: serde_json::to_string(
                &Operation::InspectPrimerPayloadJunctions { request: Box::new(request) },
            ).map_err(|e|e.to_string())? })
        }
        "primer-payload-prepare" | "primer-payload-summarize" | "primer-payload-cancel" => {
            if tokens.len() != 3 {
                return Err("Use rna-reads primer-payload-prepare|primer-payload-summarize|primer-payload-cancel REQUEST_JSON_OR_@FILE".into());
            }
            let operation = match tokens[1].as_str() {
                "primer-payload-prepare" => Operation::PreparePrimerPayloadAlignmentQueries {
                    request: Box::new(parse_required_json_payload::<
                        crate::engine::PreparePrimerPayloadAlignmentQueriesRequest,
                    >(
                        &tokens[2], "primer payload preparation"
                    )?),
                },
                "primer-payload-summarize" => Operation::SummarizePrimerPayloadAlignments {
                    request: Box::new(parse_required_json_payload::<
                        crate::engine::SummarizePrimerPayloadAlignmentsRequest,
                    >(
                        &tokens[2], "primer payload alignment request"
                    )?),
                },
                _ => Operation::CancelPrimerPayload {
                    request: Box::new(parse_required_json_payload::<
                        crate::engine::PrimerPayloadControlRequest,
                    >(
                        &tokens[2], "primer payload control request"
                    )?),
                },
            };
            Ok(ShellCommand::Op {
                payload: serde_json::to_string(&operation).map_err(|e| e.to_string())?,
            })
        }
        "primer-payload-show" => {
            if tokens.len() < 3 {
                return Err("Use rna-reads primer-payload-show REPORT [--rows N] [--binding JSON_OR_@FILE] [--verify-artifacts]".into());
            }
            let (mut rows, mut expected_result, mut verify_artifacts) = (None, None, false);
            let mut i = 3;
            while i < tokens.len() {
                match tokens[i].as_str() {
                    "--verify-artifacts" if !verify_artifacts => {
                        verify_artifacts = true;
                        i += 1;
                        continue;
                    }
                    "--rows" if rows.is_none() => {
                        rows = Some(
                            tokens
                                .get(i + 1)
                                .ok_or("Missing row count")?
                                .parse::<usize>()
                                .map_err(|_| "Invalid row count")?,
                        );
                    }
                    "--binding" if expected_result.is_none() => {
                        expected_result = Some(Box::new(parse_required_json_payload::<
                            crate::engine::PrimerPayloadResultBinding,
                        >(
                            tokens.get(i + 1).ok_or("Missing binding")?,
                            "primer payload result binding",
                        )?));
                    }
                    _ => return Err("Unknown or duplicate primer-payload-show option".into()),
                }
                i += 2;
            }
            let rows = rows.unwrap_or(0);
            if rows > 1000 {
                return Err("Rows must be 0..1000".into());
            }
            Ok(ShellCommand::Op {
                payload: serde_json::to_string(&Operation::InspectPrimerPayload {
                    path: tokens[2].clone(),
                    expected_result,
                    rows,
                    verify_artifacts,
                })
                .map_err(|e| e.to_string())?,
            })
        }
        "primer-trace" => {
            if tokens.len() != 3 && !(tokens.len() == 4 && tokens[3] == "--cancel") {
                return Err("Use rna-reads primer-trace REQUEST_JSON_OR_@FILE [--cancel]".into());
            }
            let request = Box::new(parse_required_json_payload::<
                crate::engine::TracePrimerReadsRequest,
            >(&tokens[2], "primer trace request")?);
            let operation = if tokens.len() == 4 {
                Operation::CancelPrimerTrace { request }
            } else {
                Operation::TracePrimerReads { request }
            };
            Ok(ShellCommand::Op {
                payload: serde_json::to_string(&operation).map_err(|e| e.to_string())?,
            })
        }
        "primer-trace-show" => {
            if tokens.len() < 3 {
                return Err("Use rna-reads primer-trace-show REPORT [--file-id ID --rows 0..1000] [--binding JSON_OR_@FILE]".into());
            }
            let (mut file_id, mut rows, mut expected_result) = (None, None, None);
            let mut i = 3;
            while i < tokens.len() {
                let value = tokens
                    .get(i + 1)
                    .ok_or("Missing primer-trace-show option value")?;
                match tokens[i].as_str() {
                    "--file-id" if file_id.is_none() => file_id = Some(value.clone()),
                    "--rows" if rows.is_none() => {
                        rows = Some(value.parse::<usize>().map_err(|_| "Invalid row count")?)
                    }
                    "--binding" if expected_result.is_none() => {
                        expected_result = Some(Box::new(parse_required_json_payload::<
                            crate::engine::RnaPrimerTraceResultBinding,
                        >(
                            value, "primer trace result binding"
                        )?))
                    }
                    _ => return Err("Unknown or duplicate primer-trace-show option".into()),
                }
                i += 2;
            }
            let rows = rows.unwrap_or(0);
            if rows > 1000 || (rows > 0 && file_id.is_none()) {
                return Err("Rows require --file-id and must be 0..1000".into());
            }
            Ok(ShellCommand::Op {
                payload: serde_json::to_string(&Operation::InspectPrimerTrace {
                    path: tokens[2].clone(),
                    expected_result,
                    file_id,
                    rows,
                })
                .map_err(|e| e.to_string())?,
            })
        }
        "panel-screen" if tokens.get(2).is_some_and(|s| s == "--request") => {
            if tokens.len() != 4 && !(tokens.len() == 6 && tokens[4] == "--save") {
                return Err(
                    "Use rna-reads panel-screen --request REQUEST_JSON_OR_@FILE [--save NEW_FILE]"
                        .into(),
                );
            }
            if tokens.len() == 4
                && let Some(path) = tokens[3].trim().strip_prefix('@')
            {
                return Ok(ShellCommand::RnaReadPanelLoadDraft {
                    path: path.trim().into(),
                });
            }
            let request = parse_required_json_payload::<crate::engine::ScreenRnaReadPanelRequest>(
                &tokens[3],
                "RNA screen request",
            )?;
            Ok(ShellCommand::RnaReadPanelScreenDraft {
                request: Box::new(request),
                output_path: tokens.get(5).cloned(),
            })
        }
        "panel-build" if (3..=4).contains(&tokens.len()) && tokens[2] == "--list-sources" => {
            Ok(ShellCommand::RnaReadPanelSources {
                gene_set_id: tokens.get(3).cloned(),
            })
        }
        "panel-export-summary" => {
            if tokens.len() != 3 {
                return Err("Use rna-reads panel-export-summary REQUEST_JSON_OR_@FILE".into());
            }
            let request = parse_required_json_payload::<
                crate::engine::ExportRnaReadPanelSummaryRequest,
            >(&tokens[2], "RNA panel summary request")?;
            Ok(ShellCommand::Op {
                payload: serde_json::to_string(&Operation::ExportRnaReadPanelSummary {
                    request: Box::new(request),
                })
                .map_err(|e| e.to_string())?,
            })
        }
        "panel-demo" if tokens.len() == 3 => Ok(ShellCommand::Op {
            payload: serde_json::to_string(&Operation::PrepareRnaReadPanelDemo {
                output_dir: tokens[2].clone(),
            })
            .map_err(|e| e.to_string())?,
        }),
        "panel-cancel" if tokens.len() == 3 => {
            let request = serde_json::from_str(&parse_json_payload(&tokens[2])?)
                .map_err(|e| e.to_string())?;
            Ok(ShellCommand::Op {
                payload: serde_json::to_string(&Operation::CancelRnaReadPanel { request })
                    .map_err(|e| e.to_string())?,
            })
        }
        "panel-show" => {
            if tokens.len() < 3 {
                return Err("Use rna-reads panel-show PATH [--file-id ID] [--rows 0..1000]".into());
            }
            let mut file_id = None;
            let mut rows = 0;
            let mut rows_seen = false;
            let mut verify_artifacts = false;
            let mut expected_result = None;
            let mut i = 3;
            while i < tokens.len() {
                if tokens[i] == "--verify-artifacts" && !verify_artifacts {
                    verify_artifacts = true;
                    i += 1;
                    continue;
                }
                let value = tokens
                    .get(i + 1)
                    .ok_or_else(|| "Missing panel-show option value".to_string())?;
                match tokens[i].as_str() {
                    "--binding" if expected_result.is_none() => {
                        expected_result = Some(Box::new(parse_required_json_payload::<
                            crate::engine::RnaReadPanelResultBinding,
                        >(
                            value, "RNA result binding"
                        )?));
                    }
                    "--file-id" if file_id.is_none() => file_id = Some(value.clone()),
                    "--rows" if !rows_seen => {
                        rows_seen = true;
                        rows = value
                            .parse::<usize>()
                            .map_err(|_| "Invalid row count".to_string())?
                    }
                    _ => return Err("Unknown/duplicate panel-show option".into()),
                }
                i += 2;
            }
            Ok(ShellCommand::Op {
                payload: serde_json::to_string(&Operation::InspectRnaReadPanel {
                    path: tokens[2].clone(),
                    expected_result,
                    verify_artifacts,
                    file_id,
                    rows,
                })
                .map_err(|e| e.to_string())?,
            })
        }
        "panel-build" | "panel-screen" => {
            if tokens.len() != 3 {
                return Err("Use rna-reads panel-build|panel-screen REQUEST_JSON_OR_@FILE".into());
            }
            let payload = parse_json_payload(&tokens[2])?;
            let operation = if tokens[1] == "panel-build" {
                Operation::BuildRnaReadPanel {
                    request: Box::new(
                        serde_json::from_str::<crate::engine::BuildRnaReadPanelRequest>(&payload)
                            .map_err(|e| e.to_string())?,
                    ),
                }
            } else {
                Operation::ScreenRnaReadPanel {
                    request: Box::new(
                        serde_json::from_str::<crate::engine::ScreenRnaReadPanelRequest>(&payload)
                            .map_err(|e| e.to_string())?,
                    ),
                }
            };
            Ok(ShellCommand::Op {
                payload: serde_json::to_string(&operation).map_err(|e| e.to_string())?,
            })
        }
        "allele-hash-screen" => {
            if tokens.get(2).is_some_and(|s| s == "--interpret-cdna") {
                if tokens.len()!=4 && !(tokens.len()==6 && tokens[4]=="--format") {
                    return Err("Use rna-reads allele-hash-screen --interpret-cdna REQUEST_JSON_OR_@FILE [--format json|tsv|summary]".into());
                }
                let mut request=parse_required_json_payload::<crate::allele_hash_screen::interpretation::Request>(&tokens[3],"cDNA allele interpretation request")?;
                if let Some(format)=tokens.get(5) {
                    request.format=match format.as_str() {"json"=>crate::allele_hash_screen::interpretation::Format::Json,
                        "tsv"=>crate::allele_hash_screen::interpretation::Format::Tsv,"summary"=>crate::allele_hash_screen::interpretation::Format::Summary,
                        _=>return Err("Interpretation format must be json, tsv or summary".into())};
                }
                return Ok(ShellCommand::Op{payload:serde_json::to_string(&Operation::InterpretCdnaAlleles{request:Box::new(request)}).map_err(|e|e.to_string())?});
            }
            if tokens.get(2).is_some_and(|s| s == "--compare-cdna") {
                if tokens.len() != 4 {
                    return Err("rna-reads allele-hash-screen --compare-cdna requires REQUEST_JSON_OR_@FILE".into());
                }
                let request = parse_required_json_payload::<crate::allele_hash_screen::CdnaFileComparisonRequest>(
                    &tokens[3], "cDNA allele comparison request",
                )?;
                return Ok(ShellCommand::Op {
                    payload: serde_json::to_string(&Operation::CompareCdnaAlleles {
                        request: Box::new(request),
                    }).map_err(|e| e.to_string())?,
                });
            }
            let mut gene: Option<String> = None;
            let mut transcript_fasta: Option<String> = None;
            let mut variant_table: Option<String> = None;
            let mut vcf: Option<String> = None;
            let mut transcript_map: Option<String> = None;
            let mut vcf_sample: Option<String> = None;
            let mut read_files = Vec::<String>::new();
            let mut read_pairs = Vec::<(String, String)>::new();
            let mut read_id_allowlist: Option<String> = None;
            let mut from_rna_report: Option<String> = None;
            let mut salmon_unmapped_names: Option<String> = None;
            let mut salmon_mappings_sam: Option<String> = None;
            let mut out_dir: Option<String> = None;
            let mut kmer_len = 21usize;
            let mut min_unique_kmer_hits = 1u64;
            let mut min_informative_reads = 10u64;
            let mut balanced_band_lo = 0.40f64;
            let mut balanced_band_hi = 0.60f64;
            let mut max_inline_read_calls = 10_000usize;
            let mut idx = 2usize;
            while idx < tokens.len() {
                match tokens[idx].as_str() {
                    "--gene" => {
                        gene = Some(parse_option_path(
                            tokens,
                            &mut idx,
                            "--gene",
                            "rna-reads allele-hash-screen",
                        )?);
                    }
                    "--transcript-fasta" => {
                        transcript_fasta = Some(parse_option_path(
                            tokens,
                            &mut idx,
                            "--transcript-fasta",
                            "rna-reads allele-hash-screen",
                        )?);
                    }
                    "--variant-table" => {
                        variant_table = Some(parse_option_path(
                            tokens,
                            &mut idx,
                            "--variant-table",
                            "rna-reads allele-hash-screen",
                        )?);
                    }
                    "--vcf" => {
                        vcf = Some(parse_option_path(
                            tokens,
                            &mut idx,
                            "--vcf",
                            "rna-reads allele-hash-screen",
                        )?);
                    }
                    "--transcript-map" => {
                        transcript_map = Some(parse_option_path(
                            tokens,
                            &mut idx,
                            "--transcript-map",
                            "rna-reads allele-hash-screen",
                        )?);
                    }
                    "--vcf-sample" => {
                        vcf_sample = Some(parse_option_path(
                            tokens,
                            &mut idx,
                            "--vcf-sample",
                            "rna-reads allele-hash-screen",
                        )?);
                    }
                    "--read-file" => {
                        read_files.push(parse_option_path(
                            tokens,
                            &mut idx,
                            "--read-file",
                            "rna-reads allele-hash-screen",
                        )?);
                    }
                    "--read-pair" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--read-pair",
                            "rna-reads allele-hash-screen",
                        )?;
                        let (read1, read2) = raw.split_once(',').ok_or_else(|| {
                            format!("Invalid --read-pair value '{raw}': expected R1,R2")
                        })?;
                        if read1.trim().is_empty() || read2.trim().is_empty() {
                            return Err(format!(
                                "Invalid --read-pair value '{raw}': both paths are required"
                            ));
                        }
                        read_pairs.push((read1.trim().to_string(), read2.trim().to_string()));
                    }
                    "--read-id-allowlist" => {
                        read_id_allowlist = Some(parse_option_path(
                            tokens,
                            &mut idx,
                            "--read-id-allowlist",
                            "rna-reads allele-hash-screen",
                        )?);
                    }
                    "--from-rna-report" => {
                        from_rna_report = Some(parse_option_path(
                            tokens,
                            &mut idx,
                            "--from-rna-report",
                            "rna-reads allele-hash-screen",
                        )?);
                    }
                    "--salmon-unmapped-names" => {
                        salmon_unmapped_names = Some(parse_option_path(
                            tokens,
                            &mut idx,
                            "--salmon-unmapped-names",
                            "rna-reads allele-hash-screen",
                        )?);
                    }
                    "--salmon-mappings-sam" => {
                        salmon_mappings_sam = Some(parse_option_path(
                            tokens,
                            &mut idx,
                            "--salmon-mappings-sam",
                            "rna-reads allele-hash-screen",
                        )?);
                    }
                    "--out" => {
                        out_dir = Some(parse_option_path(
                            tokens,
                            &mut idx,
                            "--out",
                            "rna-reads allele-hash-screen",
                        )?);
                    }
                    "--kmer-len" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--kmer-len",
                            "rna-reads allele-hash-screen",
                        )?;
                        kmer_len = raw.parse::<usize>().map_err(|e| {
                            format!(
                                "Invalid --kmer-len value '{raw}' for rna-reads allele-hash-screen: {e}"
                            )
                        })?;
                    }
                    "--min-unique-kmer-hits" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--min-unique-kmer-hits",
                            "rna-reads allele-hash-screen",
                        )?;
                        min_unique_kmer_hits = raw.parse::<u64>().map_err(|e| {
                            format!(
                                "Invalid --min-unique-kmer-hits value '{raw}' for rna-reads allele-hash-screen: {e}"
                            )
                        })?;
                    }
                    "--min-informative-reads" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--min-informative-reads",
                            "rna-reads allele-hash-screen",
                        )?;
                        min_informative_reads = raw.parse::<u64>().map_err(|e| {
                            format!(
                                "Invalid --min-informative-reads value '{raw}' for rna-reads allele-hash-screen: {e}"
                            )
                        })?;
                    }
                    "--balanced-band-lo" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--balanced-band-lo",
                            "rna-reads allele-hash-screen",
                        )?;
                        balanced_band_lo = raw.parse::<f64>().map_err(|e| {
                            format!(
                                "Invalid --balanced-band-lo value '{raw}' for rna-reads allele-hash-screen: {e}"
                            )
                        })?;
                    }
                    "--balanced-band-hi" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--balanced-band-hi",
                            "rna-reads allele-hash-screen",
                        )?;
                        balanced_band_hi = raw.parse::<f64>().map_err(|e| {
                            format!(
                                "Invalid --balanced-band-hi value '{raw}' for rna-reads allele-hash-screen: {e}"
                            )
                        })?;
                    }
                    "--max-inline-read-calls" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--max-inline-read-calls",
                            "rna-reads allele-hash-screen",
                        )?;
                        max_inline_read_calls = raw.parse::<usize>().map_err(|e| {
                            format!(
                                "Invalid --max-inline-read-calls value '{raw}' for rna-reads allele-hash-screen: {e}"
                            )
                        })?;
                    }
                    other => {
                        return Err(format!(
                            "Unknown option '{other}' for rna-reads allele-hash-screen"
                        ));
                    }
                }
            }
            let gene = gene
                .filter(|value| !value.trim().is_empty())
                .ok_or_else(|| "rna-reads allele-hash-screen requires --gene GENE".to_string())?;
            let transcript_fasta = transcript_fasta
                .filter(|value| !value.trim().is_empty())
                .ok_or_else(|| {
                    "rna-reads allele-hash-screen requires --transcript-fasta PATH".to_string()
                })?;
            let out_dir = out_dir
                .filter(|value| !value.trim().is_empty())
                .ok_or_else(|| "rna-reads allele-hash-screen requires --out OUT_DIR".to_string())?;
            if (salmon_unmapped_names.is_some() || salmon_mappings_sam.is_some())
                && read_files.is_empty()
                && read_pairs.is_empty()
            {
                return Err(
                    "rna-reads allele-hash-screen Salmon selectors require --read-file PATH or --read-pair R1,R2 as a sequence source"
                        .to_string(),
                );
            }
            if read_files.is_empty() && read_pairs.is_empty() && from_rna_report.is_none() {
                return Err(
                    "rna-reads allele-hash-screen requires --from-rna-report REPORT_ID, --read-file PATH, or --read-pair R1,R2"
                        .to_string(),
                );
            }
            Ok(ShellCommand::RnaReadsAlleleHashScreen {
                gene,
                transcript_fasta,
                variant_table,
                vcf,
                transcript_map,
                vcf_sample,
                read_files,
                read_pairs,
                read_id_allowlist,
                from_rna_report,
                salmon_unmapped_names,
                salmon_mappings_sam,
                out_dir,
                kmer_len,
                min_unique_kmer_hits,
                min_informative_reads,
                balanced_band_lo,
                balanced_band_hi,
                max_inline_read_calls,
            })
        }
        "preflight-isoforms" | "preflight-isoform" => {
            if tokens.len() < 4 {
                return Err(
                    "rna-reads preflight-isoforms requires SEQ_ID FEATURE_ID [--scope SCOPE] [--positive-transcript-fasta PATH ...] [--must-pass-transcript-fasta PATH ...] [--control-transcript-fasta PATH ...] [--optimize-parameters] [--max-control-match-probability F] [seed filter options]"
                        .to_string(),
                );
            }
            let seq_id = tokens[2].trim().to_string();
            if seq_id.is_empty() {
                return Err("rna-reads preflight-isoforms SEQ_ID must not be empty".to_string());
            }
            let seed_feature_id = tokens[3].parse::<usize>().map_err(|e| {
                format!(
                    "Invalid FEATURE_ID '{}' for rna-reads preflight-isoforms: {e}",
                    tokens[3]
                )
            })?;
            let mut scope = SplicingScopePreset::AllOverlappingAnyStrand;
            let mut seed_filter = RnaReadSeedFilterConfig::default();
            let mut optimize_parameters = false;
            let mut positive_transcript_fasta_paths = Vec::<String>::new();
            let mut control_transcript_fasta_paths = Vec::<String>::new();
            let mut max_control_match_probability = 0.0_f64;
            let mut idx = 4usize;
            while idx < tokens.len() {
                match tokens[idx].as_str() {
                    "--scope" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--scope",
                            "rna-reads preflight-isoforms",
                        )?;
                        scope = parse_splicing_scope_preset(&raw)?;
                    }
                    "--positive-transcript-fasta" | "--must-pass-transcript-fasta" => {
                        let flag = tokens[idx].clone();
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            flag.as_str(),
                            "rna-reads preflight-isoforms",
                        )?;
                        if raw.trim().is_empty() {
                            return Err(
                                "rna-reads preflight-isoforms --positive-transcript-fasta requires a non-empty path"
                                    .to_string(),
                            );
                        }
                        positive_transcript_fasta_paths.push(raw);
                    }
                    "--control-transcript-fasta" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--control-transcript-fasta",
                            "rna-reads preflight-isoforms",
                        )?;
                        if raw.trim().is_empty() {
                            return Err(
                                "rna-reads preflight-isoforms --control-transcript-fasta requires a non-empty path"
                                    .to_string(),
                            );
                        }
                        control_transcript_fasta_paths.push(raw);
                    }
                    "--optimize-parameters" => {
                        optimize_parameters = true;
                        idx += 1;
                    }
                    "--no-optimize-parameters" => {
                        optimize_parameters = false;
                        idx += 1;
                    }
                    "--max-control-match-probability" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--max-control-match-probability",
                            "rna-reads preflight-isoforms",
                        )?;
                        max_control_match_probability = raw.parse::<f64>().map_err(|e| {
                            format!(
                                "Invalid --max-control-match-probability value '{raw}' for rna-reads preflight-isoforms: {e}"
                            )
                        })?;
                    }
                    "--kmer-len" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--kmer-len",
                            "rna-reads preflight-isoforms",
                        )?;
                        seed_filter.kmer_len = raw.parse::<usize>().map_err(|e| {
                            format!(
                                "Invalid --kmer-len value '{raw}' for rna-reads preflight-isoforms: {e}"
                            )
                        })?;
                    }
                    "--seed-stride-bp" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--seed-stride-bp",
                            "rna-reads preflight-isoforms",
                        )?;
                        seed_filter.seed_stride_bp = raw.parse::<usize>().map_err(|e| {
                            format!(
                                "Invalid --seed-stride-bp value '{raw}' for rna-reads preflight-isoforms: {e}"
                            )
                        })?;
                    }
                    "--min-seed-hit-fraction" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--min-seed-hit-fraction",
                            "rna-reads preflight-isoforms",
                        )?;
                        seed_filter.min_seed_hit_fraction =
                            raw.parse::<f64>().map_err(|e| {
                                format!(
                                    "Invalid --min-seed-hit-fraction value '{raw}' for rna-reads preflight-isoforms: {e}"
                                )
                            })?;
                    }
                    "--min-weighted-seed-hit-fraction" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--min-weighted-seed-hit-fraction",
                            "rna-reads preflight-isoforms",
                        )?;
                        seed_filter.min_weighted_seed_hit_fraction =
                            raw.parse::<f64>().map_err(|e| {
                                format!(
                                    "Invalid --min-weighted-seed-hit-fraction value '{raw}' for rna-reads preflight-isoforms: {e}"
                                )
                            })?;
                    }
                    "--min-unique-matched-kmers" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--min-unique-matched-kmers",
                            "rna-reads preflight-isoforms",
                        )?;
                        seed_filter.min_unique_matched_kmers =
                            raw.parse::<usize>().map_err(|e| {
                                format!(
                                    "Invalid --min-unique-matched-kmers value '{raw}' for rna-reads preflight-isoforms: {e}"
                                )
                            })?;
                    }
                    "--max-median-transcript-gap" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--max-median-transcript-gap",
                            "rna-reads preflight-isoforms",
                        )?;
                        seed_filter.max_median_transcript_gap =
                            raw.parse::<f64>().map_err(|e| {
                                format!(
                                    "Invalid --max-median-transcript-gap value '{raw}' for rna-reads preflight-isoforms: {e}"
                                )
                            })?;
                    }
                    "--min-chain-consistency-fraction" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--min-chain-consistency-fraction",
                            "rna-reads preflight-isoforms",
                        )?;
                        seed_filter.min_chain_consistency_fraction =
                            raw.parse::<f64>().map_err(|e| {
                                format!(
                                    "Invalid --min-chain-consistency-fraction value '{raw}' for rna-reads preflight-isoforms: {e}"
                                )
                            })?;
                    }
                    "--min-confirmed-transitions" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--min-confirmed-transitions",
                            "rna-reads preflight-isoforms",
                        )?;
                        seed_filter.min_confirmed_exon_transitions =
                            raw.parse::<usize>().map_err(|e| {
                                format!(
                                    "Invalid --min-confirmed-transitions value '{raw}' for rna-reads preflight-isoforms: {e}"
                                )
                            })?;
                    }
                    "--min-transition-support-fraction" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--min-transition-support-fraction",
                            "rna-reads preflight-isoforms",
                        )?;
                        seed_filter.min_transition_support_fraction =
                            raw.parse::<f64>().map_err(|e| {
                                format!(
                                    "Invalid --min-transition-support-fraction value '{raw}' for rna-reads preflight-isoforms: {e}"
                                )
                            })?;
                    }
                    "--cdna-poly-t-flip" => {
                        seed_filter.cdna_poly_t_flip_enabled = true;
                        idx += 1;
                    }
                    "--no-cdna-poly-t-flip" => {
                        seed_filter.cdna_poly_t_flip_enabled = false;
                        idx += 1;
                    }
                    "--poly-t-prefix-min-bp" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--poly-t-prefix-min-bp",
                            "rna-reads preflight-isoforms",
                        )?;
                        seed_filter.poly_t_prefix_min_bp =
                            raw.parse::<usize>().map_err(|e| {
                                format!(
                                    "Invalid --poly-t-prefix-min-bp value '{raw}' for rna-reads preflight-isoforms: {e}"
                                )
                            })?;
                    }
                    other => {
                        return Err(format!(
                            "Unknown option '{other}' for rna-reads preflight-isoforms"
                        ));
                    }
                }
            }
            Ok(ShellCommand::RnaReadsPreflightIsoforms {
                seq_id,
                seed_feature_id,
                scope,
                seed_filter,
                optimize_parameters,
                positive_transcript_fasta_paths,
                control_transcript_fasta_paths,
                max_control_match_probability,
            })
        }
        "interpret" => {
            if tokens.len() < 5 {
                return Err(
                    "rna-reads interpret requires SEQ_ID FEATURE_ID INPUT.fa[.gz] [--report-id ID] [--report-mode full|seed_passed_only] [--checkpoint-path PATH] [--checkpoint-every-reads N] [--resume-from-checkpoint|--no-resume-from-checkpoint] [--profile PROFILE] [--format fasta] [--scope SCOPE] [--origin-mode single_gene|multi_gene_sparse] [--target-gene GENE_ID]... [--roi-seed-capture|--no-roi-seed-capture] [--kmer-len N] [--seed-stride-bp N] [--min-seed-hit-fraction F] [--min-weighted-seed-hit-fraction F] [--min-unique-matched-kmers N] [--min-chain-consistency-fraction F] [--max-median-transcript-gap F] [--min-confirmed-transitions N] [--min-transition-support-fraction F] [--cdna-poly-t-flip|--no-cdna-poly-t-flip] [--poly-t-prefix-min-bp N] [--align-band-bp N] [--align-min-identity F] [--max-secondary-mappings N]"
                        .to_string(),
                );
            }
            let seq_id = tokens[2].trim().to_string();
            if seq_id.is_empty() {
                return Err("rna-reads interpret SEQ_ID must not be empty".to_string());
            }
            let seed_feature_id = tokens[3].parse::<usize>().map_err(|e| {
                format!(
                    "Invalid FEATURE_ID '{}' for rna-reads interpret: {e}",
                    tokens[3]
                )
            })?;
            let input_path = tokens[4].trim().to_string();
            if input_path.is_empty() {
                return Err("rna-reads interpret INPUT.fa[.gz] must not be empty".to_string());
            }
            let mut profile = RnaReadInterpretationProfile::NanoporeCdnaV1;
            let mut input_format = RnaReadInputFormat::Fasta;
            let mut scope = SplicingScopePreset::AllOverlappingAnyStrand;
            let mut origin_mode = RnaReadOriginMode::SingleGene;
            let mut target_gene_ids: Vec<String> = vec![];
            let mut roi_seed_capture_enabled = false;
            let mut seed_filter = RnaReadSeedFilterConfig::default();
            let mut align_config = RnaReadAlignConfig::default();
            let mut report_id: Option<String> = None;
            let mut report_mode = RnaReadReportMode::Full;
            let mut checkpoint_path: Option<String> = None;
            let mut checkpoint_every_reads = 10_000usize;
            let mut resume_from_checkpoint = false;
            let mut idx = 5usize;
            while idx < tokens.len() {
                match tokens[idx].as_str() {
                    "--report-id" => {
                        report_id = Some(parse_option_path(
                            tokens,
                            &mut idx,
                            "--report-id",
                            "rna-reads interpret",
                        )?);
                    }
                    "--profile" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--profile",
                            "rna-reads interpret",
                        )?;
                        profile = parse_rna_read_profile(&raw)?;
                    }
                    "--report-mode" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--report-mode",
                            "rna-reads interpret",
                        )?;
                        report_mode = parse_rna_read_report_mode(&raw)?;
                    }
                    "--checkpoint-path" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--checkpoint-path",
                            "rna-reads interpret",
                        )?;
                        checkpoint_path = Some(raw);
                    }
                    "--checkpoint-every-reads" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--checkpoint-every-reads",
                            "rna-reads interpret",
                        )?;
                        checkpoint_every_reads = raw.parse::<usize>().map_err(|e| {
                            format!(
                                "Invalid --checkpoint-every-reads value '{raw}' for rna-reads interpret: {e}"
                            )
                        })?;
                    }
                    "--resume-from-checkpoint" => {
                        resume_from_checkpoint = true;
                        idx += 1;
                    }
                    "--no-resume-from-checkpoint" => {
                        resume_from_checkpoint = false;
                        idx += 1;
                    }
                    "--format" => {
                        let raw =
                            parse_option_path(tokens, &mut idx, "--format", "rna-reads interpret")?;
                        input_format = parse_rna_read_input_format(&raw)?;
                    }
                    "--scope" => {
                        let raw =
                            parse_option_path(tokens, &mut idx, "--scope", "rna-reads interpret")?;
                        scope = parse_splicing_scope_preset(&raw)?;
                    }
                    "--origin-mode" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--origin-mode",
                            "rna-reads interpret",
                        )?;
                        origin_mode = parse_rna_read_origin_mode(&raw)?;
                    }
                    "--target-gene" | "--target-gene-id" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--target-gene",
                            "rna-reads interpret",
                        )?;
                        let gene_id = raw.trim();
                        if gene_id.is_empty() {
                            return Err(
                                "--target-gene requires a non-empty gene identifier".to_string()
                            );
                        }
                        target_gene_ids.push(gene_id.to_string());
                    }
                    "--roi-seed-capture" => {
                        roi_seed_capture_enabled = true;
                        idx += 1;
                    }
                    "--no-roi-seed-capture" => {
                        roi_seed_capture_enabled = false;
                        idx += 1;
                    }
                    "--kmer-len" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--kmer-len",
                            "rna-reads interpret",
                        )?;
                        seed_filter.kmer_len = raw.parse::<usize>().map_err(|e| {
                            format!("Invalid --kmer-len value '{raw}' for rna-reads interpret: {e}")
                        })?;
                    }
                    "--seed-stride-bp" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--seed-stride-bp",
                            "rna-reads interpret",
                        )?;
                        seed_filter.seed_stride_bp = raw.parse::<usize>().map_err(|e| {
                            format!(
                                "Invalid --seed-stride-bp value '{raw}' for rna-reads interpret: {e}"
                            )
                        })?;
                    }
                    "--min-seed-hit-fraction" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--min-seed-hit-fraction",
                            "rna-reads interpret",
                        )?;
                        seed_filter.min_seed_hit_fraction =
                            raw.parse::<f64>().map_err(|e| {
                                format!(
                                    "Invalid --min-seed-hit-fraction value '{raw}' for rna-reads interpret: {e}"
                                )
                            })?;
                    }
                    "--min-weighted-seed-hit-fraction" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--min-weighted-seed-hit-fraction",
                            "rna-reads interpret",
                        )?;
                        seed_filter.min_weighted_seed_hit_fraction =
                            raw.parse::<f64>().map_err(|e| {
                                format!(
                                    "Invalid --min-weighted-seed-hit-fraction value '{raw}' for rna-reads interpret: {e}"
                                )
                            })?;
                    }
                    "--min-unique-matched-kmers" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--min-unique-matched-kmers",
                            "rna-reads interpret",
                        )?;
                        seed_filter.min_unique_matched_kmers =
                            raw.parse::<usize>().map_err(|e| {
                                format!(
                                    "Invalid --min-unique-matched-kmers value '{raw}' for rna-reads interpret: {e}"
                                )
                            })?;
                    }
                    "--max-median-transcript-gap" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--max-median-transcript-gap",
                            "rna-reads interpret",
                        )?;
                        seed_filter.max_median_transcript_gap =
                            raw.parse::<f64>().map_err(|e| {
                                format!(
                                    "Invalid --max-median-transcript-gap value '{raw}' for rna-reads interpret: {e}"
                                )
                            })?;
                    }
                    "--min-chain-consistency-fraction" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--min-chain-consistency-fraction",
                            "rna-reads interpret",
                        )?;
                        seed_filter.min_chain_consistency_fraction =
                            raw.parse::<f64>().map_err(|e| {
                                format!(
                                    "Invalid --min-chain-consistency-fraction value '{raw}' for rna-reads interpret: {e}"
                                )
                            })?;
                    }
                    "--min-confirmed-transitions" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--min-confirmed-transitions",
                            "rna-reads interpret",
                        )?;
                        seed_filter.min_confirmed_exon_transitions =
                            raw.parse::<usize>().map_err(|e| {
                                format!(
                                    "Invalid --min-confirmed-transitions value '{raw}' for rna-reads interpret: {e}"
                                )
                            })?;
                    }
                    "--min-transition-support-fraction" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--min-transition-support-fraction",
                            "rna-reads interpret",
                        )?;
                        seed_filter.min_transition_support_fraction =
                            raw.parse::<f64>().map_err(|e| {
                                format!(
                                    "Invalid --min-transition-support-fraction value '{raw}' for rna-reads interpret: {e}"
                                )
                            })?;
                    }
                    "--cdna-poly-t-flip" => {
                        seed_filter.cdna_poly_t_flip_enabled = true;
                        idx += 1;
                    }
                    "--no-cdna-poly-t-flip" => {
                        seed_filter.cdna_poly_t_flip_enabled = false;
                        idx += 1;
                    }
                    "--poly-t-prefix-min-bp" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--poly-t-prefix-min-bp",
                            "rna-reads interpret",
                        )?;
                        seed_filter.poly_t_prefix_min_bp = raw.parse::<usize>().map_err(|e| {
                            format!(
                                "Invalid --poly-t-prefix-min-bp value '{raw}' for rna-reads interpret: {e}"
                            )
                        })?;
                    }
                    "--align-band-bp" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--align-band-bp",
                            "rna-reads interpret",
                        )?;
                        align_config.band_width_bp = raw.parse::<usize>().map_err(|e| {
                            format!(
                                "Invalid --align-band-bp value '{raw}' for rna-reads interpret: {e}"
                            )
                        })?;
                    }
                    "--align-min-identity" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--align-min-identity",
                            "rna-reads interpret",
                        )?;
                        align_config.min_identity_fraction = raw.parse::<f64>().map_err(|e| {
                            format!(
                                "Invalid --align-min-identity value '{raw}' for rna-reads interpret: {e}"
                            )
                        })?;
                    }
                    "--max-secondary-mappings" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--max-secondary-mappings",
                            "rna-reads interpret",
                        )?;
                        align_config.max_secondary_mappings =
                            raw.parse::<usize>().map_err(|e| {
                                format!(
                                    "Invalid --max-secondary-mappings value '{raw}' for rna-reads interpret: {e}"
                                )
                            })?;
                    }
                    other => {
                        return Err(format!("Unknown option '{other}' for rna-reads interpret"));
                    }
                }
            }
            Ok(ShellCommand::RnaReadsInterpret {
                seq_id,
                seed_feature_id,
                input_path,
                profile,
                input_format,
                scope,
                origin_mode,
                target_gene_ids,
                roi_seed_capture_enabled,
                seed_filter,
                align_config,
                report_id,
                report_mode,
                checkpoint_path,
                checkpoint_every_reads,
                resume_from_checkpoint,
            })
        }
        "batch-map" => {
            if tokens.len() < 3 {
                return Err(
                    "rna-reads batch-map requires MANIFEST.tsv --seq-id SEQ_ID --seed-feature-id FEATURE_ID --gene GENE_ID... --out-dir OUT [--target-gene GENE_ID]... [--origin-mode single_gene|multi_gene_sparse] [--report-mode full|seed_passed_only] [--align-selection all|seed_passed|aligned] [--complete-rule near|strict|exact] [--max-secondary-mappings N] [--transcript-fasta PATH]... [--transcript-index PATH]..."
                        .to_string(),
                );
            }
            let manifest_path = tokens[2].trim().to_string();
            if manifest_path.is_empty() {
                return Err("rna-reads batch-map MANIFEST.tsv must not be empty".to_string());
            }
            let mut seq_id: Option<String> = None;
            let mut seed_feature_id: Option<usize> = None;
            let mut gene_ids: Vec<String> = vec![];
            let mut out_dir: Option<String> = None;
            let mut profile = RnaReadInterpretationProfile::NanoporeCdnaV1;
            let mut input_format = RnaReadInputFormat::Fasta;
            let mut scope = SplicingScopePreset::AllOverlappingAnyStrand;
            let mut origin_mode: Option<RnaReadOriginMode> = None;
            let mut target_gene_ids: Vec<String> = vec![];
            let mut roi_seed_capture_enabled = false;
            let mut seed_filter = RnaReadSeedFilterConfig::default();
            let mut align_config = RnaReadAlignConfig {
                max_secondary_mappings: 5,
                ..RnaReadAlignConfig::default()
            };
            let mut report_mode = RnaReadReportMode::Full;
            let mut align_selection = RnaReadHitSelection::All;
            let mut complete_rule = RnaReadGeneSupportCompleteRule::Near;
            let mut concatemer_settings = RnaReadConcatemerInspectionSettings::default();
            let mut concatemer_limit = 5_000usize;
            let mut continue_on_error = true;
            let mut prepare_sra = false;
            let mut read_cache_dir: Option<String> = None;
            let mut read_work_dir: Option<String> = None;
            let mut drop_intermediate_fastq = false;
            let mut idx = 3usize;
            while idx < tokens.len() {
                match tokens[idx].as_str() {
                    "--seq-id" => {
                        let raw =
                            parse_option_path(tokens, &mut idx, "--seq-id", "rna-reads batch-map")?;
                        if raw.trim().is_empty() {
                            return Err("--seq-id requires a non-empty sequence id".to_string());
                        }
                        seq_id = Some(raw.trim().to_string());
                    }
                    "--seed-feature-id" | "--feature-id" => {
                        let flag = tokens[idx].clone();
                        let raw =
                            parse_option_path(tokens, &mut idx, &flag, "rna-reads batch-map")?;
                        seed_feature_id = Some(raw.parse::<usize>().map_err(|e| {
                            format!(
                                "Invalid --seed-feature-id value '{raw}' for rna-reads batch-map: {e}"
                            )
                        })?);
                    }
                    "--gene" | "--gene-id" => {
                        let raw =
                            parse_option_path(tokens, &mut idx, "--gene", "rna-reads batch-map")?;
                        let gene_id = raw.trim();
                        if gene_id.is_empty() {
                            return Err("--gene requires a non-empty gene identifier".to_string());
                        }
                        gene_ids.push(gene_id.to_string());
                    }
                    "--target-gene" | "--target-gene-id" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--target-gene",
                            "rna-reads batch-map",
                        )?;
                        let gene_id = raw.trim();
                        if gene_id.is_empty() {
                            return Err(
                                "--target-gene requires a non-empty gene identifier".to_string()
                            );
                        }
                        target_gene_ids.push(gene_id.to_string());
                    }
                    "--out-dir" | "--output-dir" => {
                        let flag = tokens[idx].clone();
                        let raw =
                            parse_option_path(tokens, &mut idx, &flag, "rna-reads batch-map")?;
                        if raw.trim().is_empty() {
                            return Err("--out-dir requires a non-empty path".to_string());
                        }
                        out_dir = Some(raw);
                    }
                    "--profile" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--profile",
                            "rna-reads batch-map",
                        )?;
                        profile = parse_rna_read_profile(&raw)?;
                    }
                    "--format" => {
                        let raw =
                            parse_option_path(tokens, &mut idx, "--format", "rna-reads batch-map")?;
                        input_format = parse_rna_read_input_format(&raw)?;
                    }
                    "--scope" => {
                        let raw =
                            parse_option_path(tokens, &mut idx, "--scope", "rna-reads batch-map")?;
                        scope = parse_splicing_scope_preset(&raw)?;
                    }
                    "--origin-mode" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--origin-mode",
                            "rna-reads batch-map",
                        )?;
                        origin_mode = Some(parse_rna_read_origin_mode(&raw)?);
                    }
                    "--roi-seed-capture" => {
                        roi_seed_capture_enabled = true;
                        idx += 1;
                    }
                    "--no-roi-seed-capture" => {
                        roi_seed_capture_enabled = false;
                        idx += 1;
                    }
                    "--report-mode" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--report-mode",
                            "rna-reads batch-map",
                        )?;
                        report_mode = parse_rna_read_report_mode(&raw)?;
                    }
                    "--align-selection" | "--selection" => {
                        let flag = tokens[idx].clone();
                        let raw =
                            parse_option_path(tokens, &mut idx, &flag, "rna-reads batch-map")?;
                        align_selection = parse_rna_read_hit_selection(&raw)?;
                    }
                    "--complete-rule" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--complete-rule",
                            "rna-reads batch-map",
                        )?;
                        complete_rule = parse_rna_read_gene_support_complete_rule(&raw)?;
                    }
                    "--continue-on-error" => {
                        continue_on_error = true;
                        idx += 1;
                    }
                    "--fail-fast" | "--no-continue-on-error" => {
                        continue_on_error = false;
                        idx += 1;
                    }
                    "--prepare-sra" => {
                        prepare_sra = true;
                        idx += 1;
                    }
                    "--no-prepare-sra" => {
                        prepare_sra = false;
                        idx += 1;
                    }
                    "--read-cache-dir" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--read-cache-dir",
                            "rna-reads batch-map",
                        )?;
                        read_cache_dir = Some(raw);
                    }
                    "--read-work-dir" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--read-work-dir",
                            "rna-reads batch-map",
                        )?;
                        read_work_dir = Some(raw);
                    }
                    "--drop-intermediate-fastq" => {
                        drop_intermediate_fastq = true;
                        idx += 1;
                    }
                    "--keep-intermediate-fastq" | "--no-drop-intermediate-fastq" => {
                        drop_intermediate_fastq = false;
                        idx += 1;
                    }
                    "--kmer-len" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--kmer-len",
                            "rna-reads batch-map",
                        )?;
                        seed_filter.kmer_len = raw.parse::<usize>().map_err(|e| {
                            format!("Invalid --kmer-len value '{raw}' for rna-reads batch-map: {e}")
                        })?;
                    }
                    "--seed-stride-bp" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--seed-stride-bp",
                            "rna-reads batch-map",
                        )?;
                        seed_filter.seed_stride_bp = raw.parse::<usize>().map_err(|e| {
                            format!(
                                "Invalid --seed-stride-bp value '{raw}' for rna-reads batch-map: {e}"
                            )
                        })?;
                    }
                    "--min-seed-hit-fraction" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--min-seed-hit-fraction",
                            "rna-reads batch-map",
                        )?;
                        seed_filter.min_seed_hit_fraction =
                            raw.parse::<f64>().map_err(|e| {
                                format!(
                                    "Invalid --min-seed-hit-fraction value '{raw}' for rna-reads batch-map: {e}"
                                )
                            })?;
                    }
                    "--min-weighted-seed-hit-fraction" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--min-weighted-seed-hit-fraction",
                            "rna-reads batch-map",
                        )?;
                        seed_filter.min_weighted_seed_hit_fraction =
                            raw.parse::<f64>().map_err(|e| {
                                format!(
                                    "Invalid --min-weighted-seed-hit-fraction value '{raw}' for rna-reads batch-map: {e}"
                                )
                            })?;
                    }
                    "--min-unique-matched-kmers" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--min-unique-matched-kmers",
                            "rna-reads batch-map",
                        )?;
                        seed_filter.min_unique_matched_kmers =
                            raw.parse::<usize>().map_err(|e| {
                                format!(
                                    "Invalid --min-unique-matched-kmers value '{raw}' for rna-reads batch-map: {e}"
                                )
                            })?;
                    }
                    "--max-median-transcript-gap" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--max-median-transcript-gap",
                            "rna-reads batch-map",
                        )?;
                        seed_filter.max_median_transcript_gap =
                            raw.parse::<f64>().map_err(|e| {
                                format!(
                                    "Invalid --max-median-transcript-gap value '{raw}' for rna-reads batch-map: {e}"
                                )
                            })?;
                    }
                    "--min-chain-consistency-fraction" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--min-chain-consistency-fraction",
                            "rna-reads batch-map",
                        )?;
                        seed_filter.min_chain_consistency_fraction =
                            raw.parse::<f64>().map_err(|e| {
                                format!(
                                    "Invalid --min-chain-consistency-fraction value '{raw}' for rna-reads batch-map: {e}"
                                )
                            })?;
                    }
                    "--min-confirmed-transitions" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--min-confirmed-transitions",
                            "rna-reads batch-map",
                        )?;
                        seed_filter.min_confirmed_exon_transitions =
                            raw.parse::<usize>().map_err(|e| {
                                format!(
                                    "Invalid --min-confirmed-transitions value '{raw}' for rna-reads batch-map: {e}"
                                )
                            })?;
                    }
                    "--min-transition-support-fraction" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--min-transition-support-fraction",
                            "rna-reads batch-map",
                        )?;
                        seed_filter.min_transition_support_fraction =
                            raw.parse::<f64>().map_err(|e| {
                                format!(
                                    "Invalid --min-transition-support-fraction value '{raw}' for rna-reads batch-map: {e}"
                                )
                            })?;
                    }
                    "--cdna-poly-t-flip" => {
                        seed_filter.cdna_poly_t_flip_enabled = true;
                        idx += 1;
                    }
                    "--no-cdna-poly-t-flip" => {
                        seed_filter.cdna_poly_t_flip_enabled = false;
                        idx += 1;
                    }
                    "--poly-t-prefix-min-bp" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--poly-t-prefix-min-bp",
                            "rna-reads batch-map",
                        )?;
                        seed_filter.poly_t_prefix_min_bp = raw.parse::<usize>().map_err(|e| {
                            format!(
                                "Invalid --poly-t-prefix-min-bp value '{raw}' for rna-reads batch-map: {e}"
                            )
                        })?;
                    }
                    "--align-band-bp" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--align-band-bp",
                            "rna-reads batch-map",
                        )?;
                        align_config.band_width_bp = raw.parse::<usize>().map_err(|e| {
                            format!(
                                "Invalid --align-band-bp value '{raw}' for rna-reads batch-map: {e}"
                            )
                        })?;
                    }
                    "--align-min-identity" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--align-min-identity",
                            "rna-reads batch-map",
                        )?;
                        align_config.min_identity_fraction = raw.parse::<f64>().map_err(|e| {
                            format!(
                                "Invalid --align-min-identity value '{raw}' for rna-reads batch-map: {e}"
                            )
                        })?;
                    }
                    "--max-secondary-mappings" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--max-secondary-mappings",
                            "rna-reads batch-map",
                        )?;
                        align_config.max_secondary_mappings =
                            raw.parse::<usize>().map_err(|e| {
                                format!(
                                    "Invalid --max-secondary-mappings value '{raw}' for rna-reads batch-map: {e}"
                                )
                            })?;
                    }
                    "--concatemer-limit" | "--limit" => {
                        let flag = tokens[idx].clone();
                        let raw =
                            parse_option_path(tokens, &mut idx, &flag, "rna-reads batch-map")?;
                        concatemer_limit = raw.parse::<usize>().map_err(|e| {
                            format!(
                                "Invalid --concatemer-limit value '{raw}' for rna-reads batch-map: {e}"
                            )
                        })?;
                    }
                    "--adapter-fasta" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--adapter-fasta",
                            "rna-reads batch-map",
                        )?;
                        concatemer_settings.adapter_fasta_path = Some(raw);
                    }
                    "--transcript-fasta" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--transcript-fasta",
                            "rna-reads batch-map",
                        )?;
                        concatemer_settings.transcript_fasta_paths.push(raw);
                    }
                    "--transcript-index" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--transcript-index",
                            "rna-reads batch-map",
                        )?;
                        concatemer_settings.transcript_index_paths.push(raw);
                    }
                    "--fragment-min-bp" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--fragment-min-bp",
                            "rna-reads batch-map",
                        )?;
                        concatemer_settings.fragment_min_bp =
                            raw.parse::<usize>().map_err(|e| {
                                format!(
                                    "Invalid --fragment-min-bp value '{raw}' for rna-reads batch-map: {e}"
                                )
                            })?;
                    }
                    "--fragment-max-parts" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--fragment-max-parts",
                            "rna-reads batch-map",
                        )?;
                        concatemer_settings.fragment_max_parts =
                            raw.parse::<usize>().map_err(|e| {
                                format!(
                                    "Invalid --fragment-max-parts value '{raw}' for rna-reads batch-map: {e}"
                                )
                            })?;
                    }
                    "--fragment-min-identity" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--fragment-min-identity",
                            "rna-reads batch-map",
                        )?;
                        concatemer_settings.fragment_min_identity_fraction =
                            raw.parse::<f64>().map_err(|e| {
                                format!(
                                    "Invalid --fragment-min-identity value '{raw}' for rna-reads batch-map: {e}"
                                )
                            })?;
                    }
                    "--fragment-min-query-cov" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--fragment-min-query-cov",
                            "rna-reads batch-map",
                        )?;
                        concatemer_settings.fragment_min_query_coverage_fraction =
                            raw.parse::<f64>().map_err(|e| {
                                format!(
                                    "Invalid --fragment-min-query-cov value '{raw}' for rna-reads batch-map: {e}"
                                )
                            })?;
                    }
                    other => {
                        return Err(format!("Unknown option '{other}' for rna-reads batch-map"));
                    }
                }
            }
            if gene_ids.is_empty() {
                return Err("rna-reads batch-map requires at least one --gene".to_string());
            }
            Ok(ShellCommand::RnaReadsBatchMap {
                manifest_path,
                seq_id: seq_id
                    .ok_or_else(|| "rna-reads batch-map requires --seq-id SEQ_ID".to_string())?,
                seed_feature_id: seed_feature_id.ok_or_else(|| {
                    "rna-reads batch-map requires --seed-feature-id FEATURE_ID".to_string()
                })?,
                gene_ids,
                out_dir: out_dir
                    .ok_or_else(|| "rna-reads batch-map requires --out-dir OUT".to_string())?,
                profile,
                input_format,
                scope,
                origin_mode,
                target_gene_ids,
                roi_seed_capture_enabled,
                seed_filter,
                align_config,
                report_mode,
                align_selection,
                complete_rule,
                concatemer_settings,
                concatemer_limit,
                continue_on_error,
                prepare_sra,
                read_cache_dir,
                read_work_dir,
                drop_intermediate_fastq,
            })
        }
        "align-report" => {
            if tokens.len() < 3 {
                return Err(
                    "rna-reads align-report requires REPORT_ID [--selection all|seed_passed|aligned] [--record-indices i,j,k] [--align-band-bp N] [--align-min-identity F] [--max-secondary-mappings N]"
                        .to_string(),
                );
            }
            let report_id = tokens[2].trim().to_string();
            if report_id.is_empty() {
                return Err("rna-reads align-report REPORT_ID must not be empty".to_string());
            }
            let mut selection = RnaReadHitSelection::SeedPassed;
            let mut align_config_override: Option<RnaReadAlignConfig> = None;
            let mut selected_record_indices: Vec<usize> = vec![];
            let mut idx = 3usize;
            while idx < tokens.len() {
                match tokens[idx].as_str() {
                    "--selection" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--selection",
                            "rna-reads align-report",
                        )?;
                        selection = parse_rna_read_hit_selection(&raw)?;
                    }
                    "--record-indices" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--record-indices",
                            "rna-reads align-report",
                        )?;
                        selected_record_indices = parse_rna_read_record_indices(&raw)?;
                    }
                    "--align-band-bp" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--align-band-bp",
                            "rna-reads align-report",
                        )?;
                        let cfg =
                            align_config_override.get_or_insert_with(RnaReadAlignConfig::default);
                        cfg.band_width_bp = raw.parse::<usize>().map_err(|e| {
                            format!(
                                "Invalid --align-band-bp value '{raw}' for rna-reads align-report: {e}"
                            )
                        })?;
                    }
                    "--align-min-identity" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--align-min-identity",
                            "rna-reads align-report",
                        )?;
                        let cfg =
                            align_config_override.get_or_insert_with(RnaReadAlignConfig::default);
                        cfg.min_identity_fraction = raw.parse::<f64>().map_err(|e| {
                            format!(
                                "Invalid --align-min-identity value '{raw}' for rna-reads align-report: {e}"
                            )
                        })?;
                    }
                    "--max-secondary-mappings" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--max-secondary-mappings",
                            "rna-reads align-report",
                        )?;
                        let cfg =
                            align_config_override.get_or_insert_with(RnaReadAlignConfig::default);
                        cfg.max_secondary_mappings = raw.parse::<usize>().map_err(|e| {
                            format!(
                                "Invalid --max-secondary-mappings value '{raw}' for rna-reads align-report: {e}"
                            )
                        })?;
                    }
                    other => {
                        return Err(format!(
                            "Unknown option '{other}' for rna-reads align-report"
                        ));
                    }
                }
            }
            Ok(ShellCommand::RnaReadsAlignReport {
                report_id,
                selection,
                align_config_override,
                selected_record_indices,
            })
        }
        "list-reports" => {
            if tokens.len() > 3 {
                return Err(
                    "rna-reads list-reports expects at most one optional SEQ_ID".to_string()
                );
            }
            let seq_id = if tokens.len() == 3 {
                let value = tokens[2].trim();
                if value.is_empty() {
                    None
                } else {
                    Some(value.to_string())
                }
            } else {
                None
            };
            Ok(ShellCommand::RnaReadsListReports { seq_id })
        }
        "show-report" => {
            if tokens.len() != 3 {
                return Err("rna-reads show-report requires REPORT_ID".to_string());
            }
            Ok(ShellCommand::RnaReadsShowReport {
                report_id: tokens[2].clone(),
            })
        }
        "show-alignment" => {
            if tokens.len() != 4 {
                return Err("rna-reads show-alignment requires REPORT_ID RECORD_INDEX".to_string());
            }
            let report_id = tokens[2].trim().to_string();
            if report_id.is_empty() {
                return Err("rna-reads show-alignment REPORT_ID must not be empty".to_string());
            }
            let record_index = tokens[3].parse::<usize>().map_err(|e| {
                format!(
                    "Invalid RECORD_INDEX '{}' for rna-reads show-alignment: {e}",
                    tokens[3]
                )
            })?;
            Ok(ShellCommand::RnaReadsShowAlignment {
                report_id,
                record_index,
            })
        }
        "show-alignments" => {
            if tokens.len() < 3 {
                return Err(
                    "rna-reads show-alignments requires REPORT_ID (--gene GENE [--gene GENE ...] [--cohort all|accepted|fragment|complete|rejected] [--complete-rule near|strict|exact] | --record-indices i,j,k) [--limit N] [--output PATH]"
                        .to_string(),
                );
            }
            let report_id = tokens[2].trim().to_string();
            if report_id.is_empty() {
                return Err("rna-reads show-alignments REPORT_ID must not be empty".to_string());
            }
            let mut gene_ids = Vec::<String>::new();
            let mut selected_record_indices = Vec::<usize>::new();
            let mut complete_rule = RnaReadGeneSupportCompleteRule::Near;
            let mut cohort_filter = RnaReadGeneSupportAuditCohortFilter::All;
            let mut complete_rule_set = false;
            let mut cohort_filter_set = false;
            let mut limit: Option<usize> = None;
            let mut output_path: Option<String> = None;
            let mut idx = 3usize;
            while idx < tokens.len() {
                match tokens[idx].as_str() {
                    "--gene" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--gene",
                            "rna-reads show-alignments",
                        )?;
                        gene_ids.push(raw);
                    }
                    "--record-indices" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--record-indices",
                            "rna-reads show-alignments",
                        )?;
                        selected_record_indices = parse_rna_read_record_indices(&raw)?;
                    }
                    "--complete-rule" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--complete-rule",
                            "rna-reads show-alignments",
                        )?;
                        complete_rule = parse_rna_read_gene_support_complete_rule(&raw)?;
                        complete_rule_set = true;
                    }
                    "--cohort" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--cohort",
                            "rna-reads show-alignments",
                        )?;
                        cohort_filter = parse_rna_read_gene_support_audit_cohort_filter(&raw)?;
                        cohort_filter_set = true;
                    }
                    "--limit" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--limit",
                            "rna-reads show-alignments",
                        )?;
                        limit = Some(raw.parse::<usize>().map_err(|e| {
                            format!(
                                "Invalid --limit value '{raw}' for rna-reads show-alignments: {e}"
                            )
                        })?);
                    }
                    "--output" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--output",
                            "rna-reads show-alignments",
                        )?;
                        output_path = Some(raw);
                    }
                    other => {
                        return Err(format!(
                            "Unknown option '{other}' for rna-reads show-alignments"
                        ));
                    }
                }
            }
            if selected_record_indices.is_empty() && gene_ids.is_empty() {
                return Err(
                    "rna-reads show-alignments requires either --record-indices i,j,k or at least one --gene GENE"
                        .to_string(),
                );
            }
            if !selected_record_indices.is_empty()
                && (!gene_ids.is_empty() || complete_rule_set || cohort_filter_set)
            {
                return Err(
                    "rna-reads show-alignments --record-indices cannot be combined with --gene, --cohort, or --complete-rule"
                        .to_string(),
                );
            }
            Ok(ShellCommand::RnaReadsShowAlignments {
                report_id,
                gene_ids,
                selected_record_indices,
                complete_rule,
                cohort_filter,
                limit,
                output_path,
            })
        }
        "summarize-gene-support" => {
            if tokens.len() < 3 {
                return Err(
                    "rna-reads summarize-gene-support requires REPORT_ID --gene GENE [--gene GENE ...] [--record-indices i,j,k] [--complete-rule near|strict|exact] [--output PATH]"
                        .to_string(),
                );
            }
            let report_id = tokens[2].trim().to_string();
            if report_id.is_empty() {
                return Err(
                    "rna-reads summarize-gene-support REPORT_ID must not be empty".to_string(),
                );
            }
            let mut gene_ids = Vec::<String>::new();
            let mut selected_record_indices = Vec::<usize>::new();
            let mut complete_rule = RnaReadGeneSupportCompleteRule::Near;
            let mut output_path: Option<String> = None;
            let mut idx = 3usize;
            while idx < tokens.len() {
                match tokens[idx].as_str() {
                    "--gene" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--gene",
                            "rna-reads summarize-gene-support",
                        )?;
                        gene_ids.push(raw);
                    }
                    "--record-indices" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--record-indices",
                            "rna-reads summarize-gene-support",
                        )?;
                        selected_record_indices = parse_rna_read_record_indices(&raw)?;
                    }
                    "--complete-rule" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--complete-rule",
                            "rna-reads summarize-gene-support",
                        )?;
                        complete_rule = parse_rna_read_gene_support_complete_rule(&raw)?;
                    }
                    "--output" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--output",
                            "rna-reads summarize-gene-support",
                        )?;
                        output_path = Some(raw);
                    }
                    other => {
                        return Err(format!(
                            "Unknown option '{other}' for rna-reads summarize-gene-support"
                        ));
                    }
                }
            }
            if gene_ids.is_empty() {
                return Err(
                    "rna-reads summarize-gene-support requires at least one --gene GENE"
                        .to_string(),
                );
            }
            Ok(ShellCommand::RnaReadsSummarizeGeneSupport {
                report_id,
                gene_ids,
                selected_record_indices,
                complete_rule,
                output_path,
            })
        }
        "inspect-gene-support" => {
            if tokens.len() < 3 {
                return Err(
                    "rna-reads inspect-gene-support requires REPORT_ID --gene GENE [--gene GENE ...] [--record-indices i,j,k] [--complete-rule near|strict|exact] [--cohort all|accepted|fragment|complete|rejected] [--output PATH]"
                        .to_string(),
                );
            }
            let report_id = tokens[2].trim().to_string();
            if report_id.is_empty() {
                return Err(
                    "rna-reads inspect-gene-support REPORT_ID must not be empty".to_string()
                );
            }
            let mut gene_ids = Vec::<String>::new();
            let mut selected_record_indices = Vec::<usize>::new();
            let mut complete_rule = RnaReadGeneSupportCompleteRule::Near;
            let mut cohort_filter = RnaReadGeneSupportAuditCohortFilter::All;
            let mut output_path: Option<String> = None;
            let mut idx = 3usize;
            while idx < tokens.len() {
                match tokens[idx].as_str() {
                    "--gene" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--gene",
                            "rna-reads inspect-gene-support",
                        )?;
                        gene_ids.push(raw);
                    }
                    "--record-indices" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--record-indices",
                            "rna-reads inspect-gene-support",
                        )?;
                        selected_record_indices = parse_rna_read_record_indices(&raw)?;
                    }
                    "--complete-rule" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--complete-rule",
                            "rna-reads inspect-gene-support",
                        )?;
                        complete_rule = parse_rna_read_gene_support_complete_rule(&raw)?;
                    }
                    "--cohort" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--cohort",
                            "rna-reads inspect-gene-support",
                        )?;
                        cohort_filter = parse_rna_read_gene_support_audit_cohort_filter(&raw)?;
                    }
                    "--output" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--output",
                            "rna-reads inspect-gene-support",
                        )?;
                        output_path = Some(raw);
                    }
                    other => {
                        return Err(format!(
                            "Unknown option '{other}' for rna-reads inspect-gene-support"
                        ));
                    }
                }
            }
            if gene_ids.is_empty() {
                return Err(
                    "rna-reads inspect-gene-support requires at least one --gene GENE".to_string(),
                );
            }
            Ok(ShellCommand::RnaReadsInspectGeneSupport {
                report_id,
                gene_ids,
                selected_record_indices,
                complete_rule,
                cohort_filter,
                output_path,
            })
        }
        "inspect-alignments" => {
            if tokens.len() < 3 {
                return Err(
                    "rna-reads inspect-alignments requires REPORT_ID [--selection all|seed_passed|aligned] [--limit N] [--effect-filter all_aligned|confirmed_only|disagreement_only|reassigned_only|no_phase1_only|selected_only] [--sort rank|identity|coverage|score] [--search TEXT] [--record-indices i,j,k] [--score-bin-index N] [--score-bin-count M]"
                        .to_string(),
                );
            }
            let report_id = tokens[2].trim().to_string();
            if report_id.is_empty() {
                return Err("rna-reads inspect-alignments REPORT_ID must not be empty".to_string());
            }
            let mut selection = RnaReadHitSelection::Aligned;
            let mut limit = 50usize;
            let mut effect_filter = RnaReadAlignmentInspectionEffectFilter::AllAligned;
            let mut sort_key = RnaReadAlignmentInspectionSortKey::Rank;
            let mut search = String::new();
            let mut selected_record_indices: Vec<usize> = vec![];
            let mut score_density_variant = RnaReadScoreDensityVariant::AllScored;
            let mut score_bin_index: Option<usize> = None;
            let mut score_bin_count = 0usize;
            let mut idx = 3usize;
            while idx < tokens.len() {
                match tokens[idx].as_str() {
                    "--selection" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--selection",
                            "rna-reads inspect-alignments",
                        )?;
                        selection = parse_rna_read_hit_selection(&raw)?;
                    }
                    "--limit" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--limit",
                            "rna-reads inspect-alignments",
                        )?;
                        limit = raw.parse::<usize>().map_err(|e| {
                            format!(
                                "Invalid --limit value '{raw}' for rna-reads inspect-alignments: {e}"
                            )
                        })?;
                    }
                    "--effect-filter" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--effect-filter",
                            "rna-reads inspect-alignments",
                        )?;
                        effect_filter = parse_rna_read_alignment_effect_filter(&raw)?;
                    }
                    "--sort" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--sort",
                            "rna-reads inspect-alignments",
                        )?;
                        sort_key = parse_rna_read_alignment_sort_key(&raw)?;
                    }
                    "--search" => {
                        search = parse_option_path(
                            tokens,
                            &mut idx,
                            "--search",
                            "rna-reads inspect-alignments",
                        )?;
                    }
                    "--score-bin-variant" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--score-bin-variant",
                            "rna-reads inspect-alignments",
                        )?;
                        score_density_variant = parse_rna_read_score_density_variant(&raw)?;
                    }
                    "--record-indices" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--record-indices",
                            "rna-reads inspect-alignments",
                        )?;
                        selected_record_indices = parse_rna_read_record_indices(&raw)?;
                    }
                    "--score-bin-index" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--score-bin-index",
                            "rna-reads inspect-alignments",
                        )?;
                        score_bin_index = Some(raw.parse::<usize>().map_err(|e| {
                            format!(
                                "Invalid --score-bin-index value '{raw}' for rna-reads inspect-alignments: {e}"
                            )
                        })?);
                    }
                    "--score-bin-count" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--score-bin-count",
                            "rna-reads inspect-alignments",
                        )?;
                        score_bin_count = raw.parse::<usize>().map_err(|e| {
                            format!(
                                "Invalid --score-bin-count value '{raw}' for rna-reads inspect-alignments: {e}"
                            )
                        })?;
                    }
                    other => {
                        return Err(format!(
                            "Unknown option '{other}' for rna-reads inspect-alignments"
                        ));
                    }
                }
            }
            Ok(ShellCommand::RnaReadsInspectAlignments {
                report_id,
                selection,
                limit,
                effect_filter,
                sort_key,
                search,
                selected_record_indices,
                score_density_variant,
                score_bin_index,
                score_bin_count,
            })
        }
        "inspect-concatemers" => {
            if tokens.len() < 3 {
                return Err(
                    "rna-reads inspect-concatemers requires REPORT_ID [--selection all|seed_passed|aligned] [--limit N] [--record-indices i,j,k] [--internal-homopolymer-min-bp N] [--end-margin-bp N] [--max-primary-query-cov F] [--min-secondary-identity F] [--max-secondary-query-overlap F] [--adapter-fasta PATH] [--adapter-min-match-bp N] [--fragment-min-bp N] [--fragment-max-parts N] [--fragment-min-identity F] [--fragment-min-query-cov F] [--transcript-fasta PATH]... [--transcript-index PATH]..."
                        .to_string(),
                );
            }
            let report_id = tokens[2].trim().to_string();
            if report_id.is_empty() {
                return Err("rna-reads inspect-concatemers REPORT_ID must not be empty".to_string());
            }
            let mut selection = RnaReadHitSelection::All;
            let mut limit = 50usize;
            let mut selected_record_indices: Vec<usize> = vec![];
            let mut settings = RnaReadConcatemerInspectionSettings::default();
            let mut idx = 3usize;
            while idx < tokens.len() {
                match tokens[idx].as_str() {
                    "--selection" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--selection",
                            "rna-reads inspect-concatemers",
                        )?;
                        selection = parse_rna_read_hit_selection(&raw)?;
                    }
                    "--limit" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--limit",
                            "rna-reads inspect-concatemers",
                        )?;
                        limit = raw.parse::<usize>().map_err(|e| {
                            format!(
                                "Invalid --limit value '{raw}' for rna-reads inspect-concatemers: {e}"
                            )
                        })?;
                    }
                    "--record-indices" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--record-indices",
                            "rna-reads inspect-concatemers",
                        )?;
                        selected_record_indices = parse_rna_read_record_indices(&raw)?;
                    }
                    "--internal-homopolymer-min-bp" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--internal-homopolymer-min-bp",
                            "rna-reads inspect-concatemers",
                        )?;
                        settings.internal_homopolymer_min_bp =
                            raw.parse::<usize>().map_err(|e| {
                                format!(
                                    "Invalid --internal-homopolymer-min-bp value '{raw}' for rna-reads inspect-concatemers: {e}"
                                )
                            })?;
                    }
                    "--end-margin-bp" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--end-margin-bp",
                            "rna-reads inspect-concatemers",
                        )?;
                        settings.end_margin_bp = raw.parse::<usize>().map_err(|e| {
                            format!(
                                "Invalid --end-margin-bp value '{raw}' for rna-reads inspect-concatemers: {e}"
                            )
                        })?;
                    }
                    "--max-primary-query-cov" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--max-primary-query-cov",
                            "rna-reads inspect-concatemers",
                        )?;
                        settings.max_primary_query_coverage_fraction =
                            raw.parse::<f64>().map_err(|e| {
                                format!(
                                    "Invalid --max-primary-query-cov value '{raw}' for rna-reads inspect-concatemers: {e}"
                                )
                            })?;
                    }
                    "--min-secondary-identity" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--min-secondary-identity",
                            "rna-reads inspect-concatemers",
                        )?;
                        settings.min_secondary_identity_fraction =
                            raw.parse::<f64>().map_err(|e| {
                                format!(
                                    "Invalid --min-secondary-identity value '{raw}' for rna-reads inspect-concatemers: {e}"
                                )
                            })?;
                    }
                    "--max-secondary-query-overlap" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--max-secondary-query-overlap",
                            "rna-reads inspect-concatemers",
                        )?;
                        settings.max_secondary_query_overlap_fraction =
                            raw.parse::<f64>().map_err(|e| {
                                format!(
                                    "Invalid --max-secondary-query-overlap value '{raw}' for rna-reads inspect-concatemers: {e}"
                                )
                            })?;
                    }
                    "--adapter-fasta" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--adapter-fasta",
                            "rna-reads inspect-concatemers",
                        )?;
                        settings.adapter_fasta_path = Some(raw);
                    }
                    "--adapter-min-match-bp" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--adapter-min-match-bp",
                            "rna-reads inspect-concatemers",
                        )?;
                        settings.adapter_min_match_bp = raw.parse::<usize>().map_err(|e| {
                            format!(
                                "Invalid --adapter-min-match-bp value '{raw}' for rna-reads inspect-concatemers: {e}"
                            )
                        })?;
                    }
                    "--fragment-min-bp" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--fragment-min-bp",
                            "rna-reads inspect-concatemers",
                        )?;
                        settings.fragment_min_bp = raw.parse::<usize>().map_err(|e| {
                            format!(
                                "Invalid --fragment-min-bp value '{raw}' for rna-reads inspect-concatemers: {e}"
                            )
                        })?;
                    }
                    "--fragment-max-parts" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--fragment-max-parts",
                            "rna-reads inspect-concatemers",
                        )?;
                        settings.fragment_max_parts = raw.parse::<usize>().map_err(|e| {
                            format!(
                                "Invalid --fragment-max-parts value '{raw}' for rna-reads inspect-concatemers: {e}"
                            )
                        })?;
                    }
                    "--fragment-min-identity" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--fragment-min-identity",
                            "rna-reads inspect-concatemers",
                        )?;
                        settings.fragment_min_identity_fraction =
                            raw.parse::<f64>().map_err(|e| {
                                format!(
                                    "Invalid --fragment-min-identity value '{raw}' for rna-reads inspect-concatemers: {e}"
                                )
                            })?;
                    }
                    "--fragment-min-query-cov" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--fragment-min-query-cov",
                            "rna-reads inspect-concatemers",
                        )?;
                        settings.fragment_min_query_coverage_fraction =
                            raw.parse::<f64>().map_err(|e| {
                                format!(
                                    "Invalid --fragment-min-query-cov value '{raw}' for rna-reads inspect-concatemers: {e}"
                                )
                            })?;
                    }
                    "--transcript-fasta" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--transcript-fasta",
                            "rna-reads inspect-concatemers",
                        )?;
                        settings.transcript_fasta_paths.push(raw);
                    }
                    "--transcript-index" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--transcript-index",
                            "rna-reads inspect-concatemers",
                        )?;
                        settings.transcript_index_paths.push(raw);
                    }
                    other => {
                        return Err(format!(
                            "Unknown option '{other}' for rna-reads inspect-concatemers"
                        ));
                    }
                }
            }
            Ok(ShellCommand::RnaReadsInspectConcatemers {
                report_id,
                selection,
                limit,
                selected_record_indices,
                settings,
            })
        }
        "build-transcript-index" => {
            if tokens.len() < 4 {
                return Err(
                    "rna-reads build-transcript-index requires OUTPUT.json --transcript-fasta PATH [--transcript-fasta PATH ...] [--kmer-len N]"
                        .to_string(),
                );
            }
            let path = tokens[2].trim().to_string();
            if path.is_empty() {
                return Err(
                    "rna-reads build-transcript-index OUTPUT.json must not be empty".to_string(),
                );
            }
            let mut seed_kmer_len = 10usize;
            let mut transcript_fasta_paths = Vec::<String>::new();
            let mut idx = 3usize;
            while idx < tokens.len() {
                match tokens[idx].as_str() {
                    "--transcript-fasta" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--transcript-fasta",
                            "rna-reads build-transcript-index",
                        )?;
                        transcript_fasta_paths.push(raw);
                    }
                    "--kmer-len" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--kmer-len",
                            "rna-reads build-transcript-index",
                        )?;
                        seed_kmer_len = raw.parse::<usize>().map_err(|e| {
                            format!(
                                "Invalid --kmer-len value '{raw}' for rna-reads build-transcript-index: {e}"
                            )
                        })?;
                    }
                    other => {
                        return Err(format!(
                            "Unknown option '{other}' for rna-reads build-transcript-index"
                        ));
                    }
                }
            }
            if transcript_fasta_paths.is_empty() {
                return Err(
                    "rna-reads build-transcript-index requires at least one --transcript-fasta PATH"
                        .to_string(),
                );
            }
            Ok(ShellCommand::RnaReadsBuildTranscriptIndex {
                path,
                seed_kmer_len,
                transcript_fasta_paths,
            })
        }
        "materialize-hits" => {
            if tokens.len() < 3 {
                return Err(
                    "rna-reads materialize-hits requires REPORT_ID [--selection all|seed_passed|aligned] [--record-indices i,j,k] [--output-prefix PREFIX]"
                        .to_string(),
                );
            }
            let report_id = tokens[2].trim().to_string();
            if report_id.is_empty() {
                return Err("rna-reads materialize-hits REPORT_ID must not be empty".to_string());
            }
            let mut selection = RnaReadHitSelection::All;
            let mut selected_record_indices: Vec<usize> = vec![];
            let mut output_prefix: Option<String> = None;
            let mut idx = 3usize;
            while idx < tokens.len() {
                match tokens[idx].as_str() {
                    "--selection" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--selection",
                            "rna-reads materialize-hits",
                        )?;
                        selection = parse_rna_read_hit_selection(&raw)?;
                    }
                    "--record-indices" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--record-indices",
                            "rna-reads materialize-hits",
                        )?;
                        selected_record_indices = parse_rna_read_record_indices(&raw)?;
                    }
                    "--output-prefix" | "--prefix" => {
                        let flag = tokens[idx].clone();
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            &flag,
                            "rna-reads materialize-hits",
                        )?;
                        let trimmed = raw.trim();
                        output_prefix = if trimmed.is_empty() {
                            None
                        } else {
                            Some(trimmed.to_string())
                        };
                    }
                    other => {
                        return Err(format!(
                            "Unknown option '{other}' for rna-reads materialize-hits"
                        ));
                    }
                }
            }
            Ok(ShellCommand::RnaReadsMaterializeHits {
                report_id,
                selection,
                selected_record_indices,
                output_prefix,
            })
        }
        "export-report" => {
            if tokens.len() != 4 {
                return Err("rna-reads export-report requires REPORT_ID OUTPUT.json".to_string());
            }
            Ok(ShellCommand::RnaReadsExportReport {
                report_id: tokens[2].clone(),
                path: tokens[3].clone(),
            })
        }
        "export-hits-fasta" => {
            if tokens.len() < 4 {
                return Err(
                    "rna-reads export-hits-fasta requires REPORT_ID OUTPUT.fa [--selection all|seed_passed|aligned] [--record-indices i,j,k] [--subset-spec TEXT]"
                        .to_string(),
                );
            }
            let report_id = tokens[2].clone();
            let path = tokens[3].clone();
            let mut selection = RnaReadHitSelection::Aligned;
            let mut selected_record_indices: Vec<usize> = vec![];
            let mut subset_spec: Option<String> = None;
            let mut idx = 4usize;
            while idx < tokens.len() {
                match tokens[idx].as_str() {
                    "--selection" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--selection",
                            "rna-reads export-hits-fasta",
                        )?;
                        selection = parse_rna_read_hit_selection(&raw)?;
                    }
                    "--record-indices" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--record-indices",
                            "rna-reads export-hits-fasta",
                        )?;
                        selected_record_indices = parse_rna_read_record_indices(&raw)?;
                    }
                    "--subset-spec" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--subset-spec",
                            "rna-reads export-hits-fasta",
                        )?;
                        subset_spec = Some(raw);
                    }
                    other => {
                        return Err(format!(
                            "Unknown option '{other}' for rna-reads export-hits-fasta"
                        ));
                    }
                }
            }
            Ok(ShellCommand::RnaReadsExportHitsFasta {
                report_id,
                path,
                selection,
                selected_record_indices,
                subset_spec,
            })
        }
        "export-sample-sheet" => {
            if tokens.len() < 3 {
                return Err(
                    "rna-reads export-sample-sheet requires OUTPUT.tsv [--seq-id ID] [--report-id ID]... [--gene GENE_ID]... [--complete-rule near|strict|exact] [--append]"
                        .to_string(),
                );
            }
            let path = tokens[2].clone();
            let mut seq_id: Option<String> = None;
            let mut report_ids: Vec<String> = vec![];
            let mut gene_ids: Vec<String> = vec![];
            let mut complete_rule = RnaReadGeneSupportCompleteRule::Near;
            let mut append = false;
            let mut idx = 3usize;
            while idx < tokens.len() {
                match tokens[idx].as_str() {
                    "--seq-id" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--seq-id",
                            "rna-reads export-sample-sheet",
                        )?;
                        seq_id = Some(raw);
                    }
                    "--report-id" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--report-id",
                            "rna-reads export-sample-sheet",
                        )?;
                        report_ids.push(raw);
                    }
                    "--gene" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--gene",
                            "rna-reads export-sample-sheet",
                        )?;
                        gene_ids.push(raw);
                    }
                    "--complete-rule" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--complete-rule",
                            "rna-reads export-sample-sheet",
                        )?;
                        complete_rule = parse_rna_read_gene_support_complete_rule(&raw)?;
                    }
                    "--append" => {
                        append = true;
                        idx += 1;
                    }
                    other => {
                        return Err(format!(
                            "Unknown option '{other}' for rna-reads export-sample-sheet"
                        ));
                    }
                }
            }
            Ok(ShellCommand::RnaReadsExportSampleSheet {
                path,
                seq_id,
                report_ids,
                gene_ids,
                complete_rule,
                append,
            })
        }
        "export-target-quality" => {
            if tokens.len() < 4 {
                return Err(
                    "rna-reads export-target-quality requires REPORT_ID OUTPUT.{svg|json} --gene GENE_ID [--gene GENE_ID ...] [--complete-rule near|strict|exact]"
                        .to_string(),
                );
            }
            let report_id = tokens[2].clone();
            let path = tokens[3].clone();
            let mut gene_ids: Vec<String> = vec![];
            let mut complete_rule = RnaReadGeneSupportCompleteRule::Near;
            let mut idx = 4usize;
            while idx < tokens.len() {
                match tokens[idx].as_str() {
                    "--gene" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--gene",
                            "rna-reads export-target-quality",
                        )?;
                        let trimmed = raw.trim();
                        if trimmed.is_empty() {
                            return Err(
                                "rna-reads export-target-quality requires non-empty --gene"
                                    .to_string(),
                            );
                        }
                        gene_ids.push(trimmed.to_string());
                    }
                    "--complete-rule" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--complete-rule",
                            "rna-reads export-target-quality",
                        )?;
                        complete_rule = parse_rna_read_gene_support_complete_rule(&raw)?;
                    }
                    other => {
                        return Err(format!(
                            "Unknown option '{other}' for rna-reads export-target-quality"
                        ));
                    }
                }
            }
            if gene_ids.is_empty() {
                return Err(
                    "rna-reads export-target-quality requires at least one --gene GENE_ID"
                        .to_string(),
                );
            }
            Ok(ShellCommand::RnaReadsExportTargetQuality {
                report_id,
                path,
                gene_ids,
                complete_rule,
            })
        }
        "export-paths-tsv" => {
            if tokens.len() < 4 {
                return Err(
                    "rna-reads export-paths-tsv requires REPORT_ID OUTPUT.tsv [--selection all|seed_passed|aligned] [--record-indices i,j,k] [--subset-spec TEXT]"
                        .to_string(),
                );
            }
            let report_id = tokens[2].clone();
            let path = tokens[3].clone();
            let mut selection = RnaReadHitSelection::All;
            let mut selected_record_indices: Vec<usize> = vec![];
            let mut subset_spec: Option<String> = None;
            let mut idx = 4usize;
            while idx < tokens.len() {
                match tokens[idx].as_str() {
                    "--selection" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--selection",
                            "rna-reads export-paths-tsv",
                        )?;
                        selection = parse_rna_read_hit_selection(&raw)?;
                    }
                    "--record-indices" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--record-indices",
                            "rna-reads export-paths-tsv",
                        )?;
                        selected_record_indices = parse_rna_read_record_indices(&raw)?;
                    }
                    "--subset-spec" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--subset-spec",
                            "rna-reads export-paths-tsv",
                        )?;
                        subset_spec = Some(raw);
                    }
                    other => {
                        return Err(format!(
                            "Unknown option '{other}' for rna-reads export-paths-tsv"
                        ));
                    }
                }
            }
            Ok(ShellCommand::RnaReadsExportExonPathsTsv {
                report_id,
                path,
                selection,
                selected_record_indices,
                subset_spec,
            })
        }
        "export-abundance-tsv" => {
            if tokens.len() < 4 {
                return Err(
                    "rna-reads export-abundance-tsv requires REPORT_ID OUTPUT.tsv [--selection all|seed_passed|aligned] [--record-indices i,j,k] [--subset-spec TEXT]"
                        .to_string(),
                );
            }
            let report_id = tokens[2].clone();
            let path = tokens[3].clone();
            let mut selection = RnaReadHitSelection::All;
            let mut selected_record_indices: Vec<usize> = vec![];
            let mut subset_spec: Option<String> = None;
            let mut idx = 4usize;
            while idx < tokens.len() {
                match tokens[idx].as_str() {
                    "--selection" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--selection",
                            "rna-reads export-abundance-tsv",
                        )?;
                        selection = parse_rna_read_hit_selection(&raw)?;
                    }
                    "--record-indices" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--record-indices",
                            "rna-reads export-abundance-tsv",
                        )?;
                        selected_record_indices = parse_rna_read_record_indices(&raw)?;
                    }
                    "--subset-spec" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--subset-spec",
                            "rna-reads export-abundance-tsv",
                        )?;
                        subset_spec = Some(raw);
                    }
                    other => {
                        return Err(format!(
                            "Unknown option '{other}' for rna-reads export-abundance-tsv"
                        ));
                    }
                }
            }
            Ok(ShellCommand::RnaReadsExportExonAbundanceTsv {
                report_id,
                path,
                selection,
                selected_record_indices,
                subset_spec,
            })
        }
        "export-dexseq-annotation-gff" => {
            if tokens.len() != 4 {
                return Err(
                    "rna-reads export-dexseq-annotation-gff requires REPORT_ID OUTPUT.gff"
                        .to_string(),
                );
            }
            Ok(ShellCommand::RnaReadsExportDexseqAnnotationGff {
                report_id: tokens[2].clone(),
                path: tokens[3].clone(),
            })
        }
        "export-dexseq-counts-tsv" => {
            if tokens.len() < 4 {
                return Err(
                    "rna-reads export-dexseq-counts-tsv requires REPORT_ID OUTPUT.tsv [--selection all|seed_passed|aligned] [--record-indices i,j,k] [--subset-spec TEXT]"
                        .to_string(),
                );
            }
            let report_id = tokens[2].clone();
            let path = tokens[3].clone();
            let mut selection = RnaReadHitSelection::All;
            let mut selected_record_indices: Vec<usize> = vec![];
            let mut subset_spec: Option<String> = None;
            let mut idx = 4usize;
            while idx < tokens.len() {
                match tokens[idx].as_str() {
                    "--selection" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--selection",
                            "rna-reads export-dexseq-counts-tsv",
                        )?;
                        selection = parse_rna_read_hit_selection(&raw)?;
                    }
                    "--record-indices" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--record-indices",
                            "rna-reads export-dexseq-counts-tsv",
                        )?;
                        selected_record_indices = parse_rna_read_record_indices(&raw)?;
                    }
                    "--subset-spec" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--subset-spec",
                            "rna-reads export-dexseq-counts-tsv",
                        )?;
                        subset_spec = Some(raw);
                    }
                    other => {
                        return Err(format!(
                            "Unknown option '{other}' for rna-reads export-dexseq-counts-tsv"
                        ));
                    }
                }
            }
            Ok(ShellCommand::RnaReadsExportDexseqCountsTsv {
                report_id,
                path,
                selection,
                selected_record_indices,
                subset_spec,
            })
        }
        "verify-dexseq" => {
            if tokens.len() < 5 {
                return Err(
                    "rna-reads verify-dexseq requires REPORT_ID OUTPUT.gff OUTPUT.tsv [--selection all|seed_passed|aligned] [--record-indices i,j,k] [--subset-spec TEXT] [--r-library-path PATH ...]"
                        .to_string(),
                );
            }
            let report_id = tokens[2].clone();
            let gff_path = tokens[3].clone();
            let counts_path = tokens[4].clone();
            let mut selection = RnaReadHitSelection::All;
            let mut selected_record_indices: Vec<usize> = vec![];
            let mut subset_spec: Option<String> = None;
            let mut r_library_paths: Vec<String> = vec![];
            let mut idx = 5usize;
            while idx < tokens.len() {
                match tokens[idx].as_str() {
                    "--selection" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--selection",
                            "rna-reads verify-dexseq",
                        )?;
                        selection = parse_rna_read_hit_selection(&raw)?;
                    }
                    "--record-indices" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--record-indices",
                            "rna-reads verify-dexseq",
                        )?;
                        selected_record_indices = parse_rna_read_record_indices(&raw)?;
                    }
                    "--subset-spec" => {
                        subset_spec = Some(parse_option_path(
                            tokens,
                            &mut idx,
                            "--subset-spec",
                            "rna-reads verify-dexseq",
                        )?);
                    }
                    "--r-library-path" => {
                        r_library_paths.push(parse_option_path(
                            tokens,
                            &mut idx,
                            "--r-library-path",
                            "rna-reads verify-dexseq",
                        )?);
                    }
                    other => {
                        return Err(format!(
                            "Unknown option '{other}' for rna-reads verify-dexseq"
                        ));
                    }
                }
            }
            Ok(ShellCommand::RnaReadsVerifyDexseq {
                report_id,
                gff_path,
                counts_path,
                selection,
                selected_record_indices,
                subset_spec,
                r_library_paths,
            })
        }
        "export-score-density-svg" => {
            if tokens.len() < 4 {
                return Err(
                    "rna-reads export-score-density-svg requires REPORT_ID OUTPUT.svg [--scale linear|log] [--variant all_scored|composite_seed_gate]"
                        .to_string(),
                );
            }
            let report_id = tokens[2].clone();
            let path = tokens[3].clone();
            let mut scale = RnaReadScoreDensityScale::Log;
            let mut variant = RnaReadScoreDensityVariant::AllScored;
            let mut idx = 4usize;
            while idx < tokens.len() {
                match tokens[idx].as_str() {
                    "--scale" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--scale",
                            "rna-reads export-score-density-svg",
                        )?;
                        scale = parse_rna_read_score_density_scale(&raw)?;
                    }
                    "--variant" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--variant",
                            "rna-reads export-score-density-svg",
                        )?;
                        variant = parse_rna_read_score_density_variant(&raw)?;
                    }
                    other => {
                        return Err(format!(
                            "Unknown option '{other}' for rna-reads export-score-density-svg"
                        ));
                    }
                }
            }
            Ok(ShellCommand::RnaReadsExportScoreDensitySvg {
                report_id,
                path,
                scale,
                variant,
            })
        }
        "export-alignments-tsv" => {
            if tokens.len() < 4 {
                return Err(
                    "rna-reads export-alignments-tsv requires REPORT_ID OUTPUT.tsv [--selection all|seed_passed|aligned] [--limit N] [--record-indices i,j,k] [--subset-spec TEXT]"
                        .to_string(),
                );
            }
            let report_id = tokens[2].clone();
            let path = tokens[3].clone();
            let mut selection = RnaReadHitSelection::Aligned;
            let mut limit: Option<usize> = None;
            let mut selected_record_indices: Vec<usize> = vec![];
            let mut subset_spec: Option<String> = None;
            let mut idx = 4usize;
            while idx < tokens.len() {
                match tokens[idx].as_str() {
                    "--selection" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--selection",
                            "rna-reads export-alignments-tsv",
                        )?;
                        selection = parse_rna_read_hit_selection(&raw)?;
                    }
                    "--limit" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--limit",
                            "rna-reads export-alignments-tsv",
                        )?;
                        limit = Some(raw.parse::<usize>().map_err(|e| {
                            format!(
                                "Invalid --limit value '{raw}' for rna-reads export-alignments-tsv: {e}"
                            )
                        })?);
                    }
                    "--record-indices" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--record-indices",
                            "rna-reads export-alignments-tsv",
                        )?;
                        selected_record_indices = parse_rna_read_record_indices(&raw)?;
                    }
                    "--subset-spec" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--subset-spec",
                            "rna-reads export-alignments-tsv",
                        )?;
                        subset_spec = Some(raw);
                    }
                    other => {
                        return Err(format!(
                            "Unknown option '{other}' for rna-reads export-alignments-tsv"
                        ));
                    }
                }
            }
            Ok(ShellCommand::RnaReadsExportAlignmentsTsv {
                report_id,
                path,
                selection,
                limit,
                selected_record_indices,
                subset_spec,
            })
        }
        "export-isoform-triage-tsv" => {
            if tokens.len() < 4 {
                return Err(
                    "rna-reads export-isoform-triage-tsv requires REPORT_ID OUTPUT.tsv [--selection all|seed_passed|aligned] [--limit N] [--record-indices i,j,k] [--subset-spec TEXT] [--min-identity F] [--min-query-coverage F] [--min-confirmed-transition-fraction F] [--max-secondary-mappings N]"
                        .to_string(),
                );
            }
            let report_id = tokens[2].clone();
            let path = tokens[3].clone();
            let mut selection = RnaReadHitSelection::Aligned;
            let mut limit: Option<usize> = None;
            let mut selected_record_indices: Vec<usize> = vec![];
            let mut subset_spec: Option<String> = None;
            let mut min_identity_fraction: Option<f64> = None;
            let mut min_query_coverage_fraction: Option<f64> = None;
            let mut min_confirmed_transition_fraction: Option<f64> = None;
            let mut max_secondary_mappings: Option<usize> = None;
            let mut idx = 4usize;
            while idx < tokens.len() {
                match tokens[idx].as_str() {
                    "--selection" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--selection",
                            "rna-reads export-isoform-triage-tsv",
                        )?;
                        selection = parse_rna_read_hit_selection(&raw)?;
                    }
                    "--limit" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--limit",
                            "rna-reads export-isoform-triage-tsv",
                        )?;
                        limit = Some(raw.parse::<usize>().map_err(|e| {
                            format!(
                                "Invalid --limit value '{raw}' for rna-reads export-isoform-triage-tsv: {e}"
                            )
                        })?);
                    }
                    "--record-indices" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--record-indices",
                            "rna-reads export-isoform-triage-tsv",
                        )?;
                        selected_record_indices = parse_rna_read_record_indices(&raw)?;
                    }
                    "--subset-spec" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--subset-spec",
                            "rna-reads export-isoform-triage-tsv",
                        )?;
                        subset_spec = Some(raw);
                    }
                    "--min-identity" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--min-identity",
                            "rna-reads export-isoform-triage-tsv",
                        )?;
                        min_identity_fraction = Some(raw.parse::<f64>().map_err(|e| {
                            format!(
                                "Invalid --min-identity value '{raw}' for rna-reads export-isoform-triage-tsv: {e}"
                            )
                        })?);
                    }
                    "--min-query-coverage" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--min-query-coverage",
                            "rna-reads export-isoform-triage-tsv",
                        )?;
                        min_query_coverage_fraction = Some(raw.parse::<f64>().map_err(|e| {
                            format!(
                                "Invalid --min-query-coverage value '{raw}' for rna-reads export-isoform-triage-tsv: {e}"
                            )
                        })?);
                    }
                    "--min-confirmed-transition-fraction" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--min-confirmed-transition-fraction",
                            "rna-reads export-isoform-triage-tsv",
                        )?;
                        min_confirmed_transition_fraction =
                            Some(raw.parse::<f64>().map_err(|e| {
                                format!(
                                    "Invalid --min-confirmed-transition-fraction value '{raw}' for rna-reads export-isoform-triage-tsv: {e}"
                                )
                            })?);
                    }
                    "--max-secondary-mappings" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--max-secondary-mappings",
                            "rna-reads export-isoform-triage-tsv",
                        )?;
                        max_secondary_mappings = Some(raw.parse::<usize>().map_err(|e| {
                            format!(
                                "Invalid --max-secondary-mappings value '{raw}' for rna-reads export-isoform-triage-tsv: {e}"
                            )
                        })?);
                    }
                    other => {
                        return Err(format!(
                            "Unknown option '{other}' for rna-reads export-isoform-triage-tsv"
                        ));
                    }
                }
            }
            Ok(ShellCommand::RnaReadsExportIsoformTriageTsv {
                report_id,
                path,
                selection,
                limit,
                selected_record_indices,
                subset_spec,
                min_identity_fraction,
                min_query_coverage_fraction,
                min_confirmed_transition_fraction,
                max_secondary_mappings,
            })
        }
        "export-alignment-dotplot-svg" => {
            if tokens.len() < 4 {
                return Err(
                    "rna-reads export-alignment-dotplot-svg requires REPORT_ID OUTPUT.svg [--selection all|seed_passed|aligned] [--max-points N]"
                        .to_string(),
                );
            }
            let report_id = tokens[2].clone();
            let path = tokens[3].clone();
            let mut selection = RnaReadHitSelection::Aligned;
            let mut max_points = 2_500usize;
            let mut idx = 4usize;
            while idx < tokens.len() {
                match tokens[idx].as_str() {
                    "--selection" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--selection",
                            "rna-reads export-alignment-dotplot-svg",
                        )?;
                        selection = parse_rna_read_hit_selection(&raw)?;
                    }
                    "--max-points" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--max-points",
                            "rna-reads export-alignment-dotplot-svg",
                        )?;
                        max_points = raw.parse::<usize>().map_err(|e| {
                            format!(
                                "Invalid --max-points value '{raw}' for rna-reads export-alignment-dotplot-svg: {e}"
                            )
                        })?;
                    }
                    other => {
                        return Err(format!(
                            "Unknown option '{other}' for rna-reads export-alignment-dotplot-svg"
                        ));
                    }
                }
            }
            Ok(ShellCommand::RnaReadsExportAlignmentDotplotSvg {
                report_id,
                path,
                selection,
                max_points,
            })
        }
        other => Err(format!(
            "Unknown rna-reads subcommand '{other}' (expected preflight-isoforms, interpret, batch-map, align-report, list-reports, show-report, show-alignment, show-alignments, summarize-gene-support, inspect-gene-support, inspect-alignments, inspect-concatemers, build-transcript-index, allele-hash-screen, materialize-hits, export-report, export-hits-fasta, export-sample-sheet, export-target-quality, export-paths-tsv, export-abundance-tsv, export-dexseq-annotation-gff, export-dexseq-counts-tsv, export-score-density-svg, export-alignments-tsv, export-isoform-triage-tsv, export-alignment-dotplot-svg)"
        )),
    }
}

pub(super) fn parse_macros_command(tokens: &[String]) -> Result<ShellCommand, String> {
    if tokens.len() < 2 {
        return Err(
            "macros requires a subcommand: run, instance-list, instance-show, template-list, template-show, template-put, template-delete, template-import, template-run"
                .to_string(),
        );
    }
    match tokens[1].as_str() {
        "run" => {
            if tokens.len() < 3 {
                return Err(
                    "macros run requires SCRIPT_OR_@FILE (or --file PATH), optionally with --transactional".to_string(),
                );
            }
            let mut idx = 2usize;
            let mut transactional = false;
            let mut script_file: Option<String> = None;
            while idx < tokens.len() {
                match tokens[idx].as_str() {
                    "--transactional" | "--atomic" => {
                        transactional = true;
                        idx += 1;
                    }
                    "--file" => {
                        if script_file.is_some() {
                            return Err("macros run --file may only be specified once".to_string());
                        }
                        idx += 1;
                        if idx >= tokens.len() {
                            return Err("macros run --file requires PATH".to_string());
                        }
                        script_file = Some(tokens[idx].trim().to_string());
                        idx += 1;
                    }
                    _ => break,
                }
            }
            let script = if let Some(path) = script_file {
                if idx != tokens.len() {
                    return Err(
                        "macros run does not accept inline script after --file PATH".to_string()
                    );
                }
                format!("@{path}")
            } else {
                if idx >= tokens.len() {
                    return Err("macros run requires SCRIPT_OR_@FILE".to_string());
                }
                tokens[idx..].join(" ")
            };
            if script.trim().is_empty() {
                return Err("macros run requires non-empty script".to_string());
            }
            Ok(ShellCommand::MacrosRun {
                script,
                transactional,
            })
        }
        "instance-list" => {
            if tokens.len() != 2 {
                return Err("macros instance-list takes no options".to_string());
            }
            Ok(ShellCommand::MacrosInstanceList)
        }
        "instance-show" => {
            if tokens.len() != 3 {
                return Err("macros instance-show requires MACRO_INSTANCE_ID".to_string());
            }
            Ok(ShellCommand::MacrosInstanceShow {
                macro_instance_id: tokens[2].clone(),
            })
        }
        "template-list" => {
            if tokens.len() != 2 {
                return Err("macros template-list takes no options".to_string());
            }
            Ok(ShellCommand::MacrosTemplateList)
        }
        "template-show" => {
            if tokens.len() != 3 {
                return Err("macros template-show requires TEMPLATE_NAME".to_string());
            }
            Ok(ShellCommand::MacrosTemplateShow {
                name: tokens[2].clone(),
            })
        }
        "template-put" | "template-upsert" => {
            if tokens.len() < 4 {
                return Err(
                    "macros template-put requires TEMPLATE_NAME (--script SCRIPT_OR_@FILE | --file PATH) [--description TEXT] [--details-url URL] [--param NAME|NAME=DEFAULT ...] [--input-port PORT_ID:KIND[:one|many][:required|optional][:description]] [--output-port ...]"
                        .to_string(),
                );
            }
            let name = tokens[2].clone();
            let mut description: Option<String> = None;
            let mut details_url: Option<String> = None;
            let mut parameters: Vec<WorkflowMacroTemplateParam> = vec![];
            let mut input_ports: Vec<WorkflowMacroTemplatePort> = vec![];
            let mut output_ports: Vec<WorkflowMacroTemplatePort> = vec![];
            let mut script: Option<String> = None;
            let mut idx = 3usize;
            while idx < tokens.len() {
                match tokens[idx].as_str() {
                    "--description" => {
                        description = Some(parse_option_path(
                            tokens,
                            &mut idx,
                            "--description",
                            "macros template-put",
                        )?);
                    }
                    "--details-url" | "--url" => {
                        if details_url.is_some() {
                            return Err(
                                "macros template-put details URL was already specified".to_string()
                            );
                        }
                        details_url = Some(parse_option_path(
                            tokens,
                            &mut idx,
                            "--details-url",
                            "macros template-put",
                        )?);
                    }
                    "--param" => {
                        let raw =
                            parse_option_path(tokens, &mut idx, "--param", "macros template-put")?;
                        parameters.push(parse_workflow_template_param_spec(&raw)?);
                    }
                    "--input-port" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--input-port",
                            "macros template-put",
                        )?;
                        input_ports.push(parse_workflow_template_port_spec(&raw)?);
                    }
                    "--output-port" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--output-port",
                            "macros template-put",
                        )?;
                        output_ports.push(parse_workflow_template_port_spec(&raw)?);
                    }
                    "--script" => {
                        if script.is_some() {
                            return Err(
                                "macros template-put script was already specified".to_string()
                            );
                        }
                        script = Some(parse_option_path(
                            tokens,
                            &mut idx,
                            "--script",
                            "macros template-put",
                        )?);
                    }
                    "--file" => {
                        if script.is_some() {
                            return Err(
                                "macros template-put script was already specified".to_string()
                            );
                        }
                        let path =
                            parse_option_path(tokens, &mut idx, "--file", "macros template-put")?;
                        script = Some(format!("@{path}"));
                    }
                    other => {
                        return Err(format!("Unknown option '{other}' for macros template-put"));
                    }
                }
            }
            let script = script.ok_or_else(|| {
                "macros template-put requires --script SCRIPT_OR_@FILE or --file PATH".to_string()
            })?;
            Ok(ShellCommand::MacrosTemplateUpsert {
                name,
                description,
                details_url,
                parameters,
                input_ports,
                output_ports,
                script,
            })
        }
        "template-delete" => {
            if tokens.len() != 3 {
                return Err("macros template-delete requires TEMPLATE_NAME".to_string());
            }
            Ok(ShellCommand::MacrosTemplateDelete {
                name: tokens[2].clone(),
            })
        }
        "template-import" => {
            if tokens.len() != 3 {
                return Err("macros template-import requires PATH".to_string());
            }
            Ok(ShellCommand::MacrosTemplateImport {
                path: tokens[2].clone(),
            })
        }
        "template-run" => {
            if tokens.len() < 3 {
                return Err(
                    "macros template-run requires TEMPLATE_NAME [--bind KEY=VALUE ...] [--transactional] [--validate-only]"
                        .to_string(),
                );
            }
            let name = tokens[2].clone();
            let mut bindings: HashMap<String, String> = HashMap::new();
            let mut transactional = false;
            let mut validate_only = false;
            let mut idx = 3usize;
            while idx < tokens.len() {
                match tokens[idx].as_str() {
                    "--bind" => {
                        let raw =
                            parse_option_path(tokens, &mut idx, "--bind", "macros template-run")?;
                        let (key, value) = parse_template_binding(&raw)?;
                        if bindings.insert(key.clone(), value).is_some() {
                            return Err(format!(
                                "Duplicate --bind key '{}' in macros template-run",
                                key
                            ));
                        }
                    }
                    "--transactional" | "--atomic" => {
                        transactional = true;
                        idx += 1;
                    }
                    "--validate-only" | "--dry-run" => {
                        validate_only = true;
                        idx += 1;
                    }
                    other => {
                        return Err(format!("Unknown option '{other}' for macros template-run"));
                    }
                }
            }
            Ok(ShellCommand::MacrosTemplateRun {
                name,
                bindings,
                transactional,
                validate_only,
            })
        }
        other => Err(format!(
            "Unknown macros subcommand '{other}' (expected run, instance-list, instance-show, template-list, template-show, template-put, template-delete, template-import, template-run)"
        )),
    }
}

pub(super) fn parse_routines_command(tokens: &[String]) -> Result<ShellCommand, String> {
    if tokens.len() < 2 {
        return Err("routines requires a subcommand: list, explain, compare".to_string());
    }
    match tokens[1].as_str() {
        "list" => {
            let mut catalog_path: Option<String> = None;
            let mut family: Option<String> = None;
            let mut status: Option<String> = None;
            let mut tag: Option<String> = None;
            let mut query: Option<String> = None;
            let mut seq_id: Option<String> = None;
            let mut idx = 2usize;
            while idx < tokens.len() {
                match tokens[idx].as_str() {
                    "--catalog" => {
                        catalog_path = Some(parse_option_path(
                            tokens,
                            &mut idx,
                            "--catalog",
                            "routines list",
                        )?);
                    }
                    "--family" => {
                        family = Some(parse_option_path(
                            tokens,
                            &mut idx,
                            "--family",
                            "routines list",
                        )?);
                    }
                    "--status" => {
                        status = Some(parse_option_path(
                            tokens,
                            &mut idx,
                            "--status",
                            "routines list",
                        )?);
                    }
                    "--tag" => {
                        tag = Some(parse_option_path(
                            tokens,
                            &mut idx,
                            "--tag",
                            "routines list",
                        )?);
                    }
                    "--query" => {
                        query = Some(parse_option_path(
                            tokens,
                            &mut idx,
                            "--query",
                            "routines list",
                        )?);
                    }
                    "--seq-id" => {
                        seq_id = Some(parse_option_path(
                            tokens,
                            &mut idx,
                            "--seq-id",
                            "routines list",
                        )?);
                    }
                    other => {
                        return Err(format!("Unknown option '{other}' for routines list"));
                    }
                }
            }
            Ok(ShellCommand::RoutinesList {
                catalog_path,
                family,
                status,
                tag,
                query,
                seq_id,
            })
        }
        "explain" => {
            if tokens.len() < 3 {
                return Err(
                    "routines explain requires ROUTINE_ID [--catalog PATH] [--seq-id SEQ_ID]"
                        .to_string(),
                );
            }
            let routine_id = tokens[2].trim().to_string();
            if routine_id.is_empty() {
                return Err("routines explain ROUTINE_ID cannot be empty".to_string());
            }
            let mut catalog_path: Option<String> = None;
            let mut seq_id: Option<String> = None;
            let mut idx = 3usize;
            while idx < tokens.len() {
                match tokens[idx].as_str() {
                    "--catalog" => {
                        catalog_path = Some(parse_option_path(
                            tokens,
                            &mut idx,
                            "--catalog",
                            "routines explain",
                        )?);
                    }
                    "--seq-id" => {
                        seq_id = Some(parse_option_path(
                            tokens,
                            &mut idx,
                            "--seq-id",
                            "routines explain",
                        )?);
                    }
                    other => {
                        return Err(format!("Unknown option '{other}' for routines explain"));
                    }
                }
            }
            Ok(ShellCommand::RoutinesExplain {
                catalog_path,
                routine_id,
                seq_id,
            })
        }
        "compare" => {
            if tokens.len() < 4 {
                return Err(
                    "routines compare requires ROUTINE_A ROUTINE_B [--catalog PATH] [--seq-id SEQ_ID]".to_string(),
                );
            }
            let left_routine_id = tokens[2].trim().to_string();
            let right_routine_id = tokens[3].trim().to_string();
            if left_routine_id.is_empty() || right_routine_id.is_empty() {
                return Err("routines compare routine ids cannot be empty".to_string());
            }
            let mut catalog_path: Option<String> = None;
            let mut seq_id: Option<String> = None;
            let mut idx = 4usize;
            while idx < tokens.len() {
                match tokens[idx].as_str() {
                    "--catalog" => {
                        catalog_path = Some(parse_option_path(
                            tokens,
                            &mut idx,
                            "--catalog",
                            "routines compare",
                        )?);
                    }
                    "--seq-id" => {
                        seq_id = Some(parse_option_path(
                            tokens,
                            &mut idx,
                            "--seq-id",
                            "routines compare",
                        )?);
                    }
                    other => {
                        return Err(format!("Unknown option '{other}' for routines compare"));
                    }
                }
            }
            Ok(ShellCommand::RoutinesCompare {
                catalog_path,
                left_routine_id,
                right_routine_id,
                seq_id,
            })
        }
        other => Err(format!(
            "Unknown routines subcommand '{other}' (expected list, explain, compare)"
        )),
    }
}

pub(super) fn parse_planning_profile_scope(raw: &str) -> Result<PlanningProfileScope, String> {
    match raw.trim().to_ascii_lowercase().as_str() {
        "global" => Ok(PlanningProfileScope::Global),
        "project" | "project_override" | "project-override" => {
            Ok(PlanningProfileScope::ProjectOverride)
        }
        "agent" | "agent_overlay" | "confirmed_agent_overlay" | "confirmed-agent-overlay" => {
            Ok(PlanningProfileScope::ConfirmedAgentOverlay)
        }
        "effective" => Ok(PlanningProfileScope::Effective),
        other => Err(format!(
            "Unsupported planning profile scope '{other}' (expected global|project_override|confirmed_agent_overlay|effective)"
        )),
    }
}

pub(super) fn parse_planning_suggestion_status(
    raw: &str,
) -> Result<PlanningSuggestionStatus, String> {
    match raw.trim().to_ascii_lowercase().as_str() {
        "pending" => Ok(PlanningSuggestionStatus::Pending),
        "accepted" => Ok(PlanningSuggestionStatus::Accepted),
        "rejected" => Ok(PlanningSuggestionStatus::Rejected),
        other => Err(format!(
            "Unsupported planning suggestion status '{other}' (expected pending|accepted|rejected)"
        )),
    }
}

pub(super) fn parse_planning_command(tokens: &[String]) -> Result<ShellCommand, String> {
    if tokens.len() < 2 {
        return Err(
            "planning requires a subcommand: consult, profile, objective, suggestions, sync"
                .to_string(),
        );
    }
    match tokens[1].as_str() {
        "consult" => {
            if tokens.len() < 3 {
                return Err("planning consult requires a subcommand: cloning".to_string());
            }
            match tokens[2].as_str() {
                "cloning" => {
                    let mut seq_id: Option<String> = None;
                    let mut objective_json: Option<String> = None;
                    let mut profile_scope = PlanningProfileScope::Effective;
                    let mut output_format = "json".to_string();
                    let mut idx = 3usize;
                    while idx < tokens.len() {
                        match tokens[idx].as_str() {
                            "--seq-id" => {
                                let raw = parse_option_path(
                                    tokens,
                                    &mut idx,
                                    "--seq-id",
                                    "planning consult cloning",
                                )?;
                                seq_id = Some(raw);
                            }
                            "--objective" => {
                                objective_json = Some(parse_option_path(
                                    tokens,
                                    &mut idx,
                                    "--objective",
                                    "planning consult cloning",
                                )?);
                            }
                            "--profile-scope" => {
                                let raw = parse_option_path(
                                    tokens,
                                    &mut idx,
                                    "--profile-scope",
                                    "planning consult cloning",
                                )?;
                                profile_scope = parse_planning_profile_scope(&raw)?;
                            }
                            "--format" => {
                                let raw = parse_option_path(
                                    tokens,
                                    &mut idx,
                                    "--format",
                                    "planning consult cloning",
                                )?;
                                let normalized = raw.trim().to_ascii_lowercase();
                                if !matches!(normalized.as_str(), "json" | "text") {
                                    return Err(format!(
                                        "Invalid --format value '{raw}' for planning consult cloning; expected json or text"
                                    ));
                                }
                                output_format = normalized;
                            }
                            other => {
                                return Err(format!(
                                    "Unknown option '{other}' for planning consult cloning"
                                ));
                            }
                        }
                    }
                    if profile_scope != PlanningProfileScope::Effective {
                        return Err(
                            "planning consult cloning currently supports --profile-scope effective only"
                                .to_string(),
                        );
                    }
                    Ok(ShellCommand::PlanningConsultCloning {
                        seq_id,
                        objective_json,
                        profile_scope,
                        output_format,
                    })
                }
                other => Err(format!(
                    "Unknown planning consult subcommand '{other}' (expected cloning)"
                )),
            }
        }
        "protein-expression-handoff" | "protein_expression_handoff" => {
            let mut seq_id: Option<String> = None;
            let mut objective_json: Option<String> = None;
            let mut requirements_json: Option<String> = None;
            let mut provider: Option<String> = None;
            let mut profile_scope = PlanningProfileScope::Effective;
            let mut output_format = "json".to_string();
            let mut idx = 2usize;
            while idx < tokens.len() {
                match tokens[idx].as_str() {
                    "--seq-id" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--seq-id",
                            "planning protein-expression-handoff",
                        )?;
                        seq_id = Some(raw);
                    }
                    "--objective" => {
                        objective_json = Some(parse_option_path(
                            tokens,
                            &mut idx,
                            "--objective",
                            "planning protein-expression-handoff",
                        )?);
                    }
                    "--requirements" => {
                        requirements_json = Some(parse_option_path(
                            tokens,
                            &mut idx,
                            "--requirements",
                            "planning protein-expression-handoff",
                        )?);
                    }
                    "--provider" => {
                        if provider.is_some() {
                            return Err(
                                "planning protein-expression-handoff accepts --provider only once"
                                    .to_string(),
                            );
                        }
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--provider",
                            "planning protein-expression-handoff",
                        )?;
                        if raw.trim().is_empty() || raw.starts_with("--") {
                            return Err("planning protein-expression-handoff --provider requires a provider ID".to_string());
                        }
                        provider = Some(raw);
                    }
                    "--profile-scope" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--profile-scope",
                            "planning protein-expression-handoff",
                        )?;
                        profile_scope = parse_planning_profile_scope(&raw)?;
                    }
                    "--format" => {
                        let raw = parse_option_path(
                            tokens,
                            &mut idx,
                            "--format",
                            "planning protein-expression-handoff",
                        )?;
                        let normalized = raw.trim().to_ascii_lowercase();
                        if !matches!(normalized.as_str(), "json" | "text") {
                            return Err(format!(
                                "Invalid --format value '{raw}' for planning protein-expression-handoff; expected json or text"
                            ));
                        }
                        output_format = normalized;
                    }
                    other => {
                        return Err(format!(
                            "Unknown option '{other}' for planning protein-expression-handoff"
                        ));
                    }
                }
            }
            if profile_scope != PlanningProfileScope::Effective {
                return Err(
                    "planning protein-expression-handoff currently supports --profile-scope effective only"
                        .to_string(),
                );
            }
            Ok(ShellCommand::PlanningProteinExpressionHandoff {
                seq_id,
                objective_json,
                requirements_json,
                provider,
                profile_scope,
                output_format,
            })
        }
        "profile" => {
            if tokens.len() < 3 {
                return Err("planning profile requires a subcommand: show, set, clear".to_string());
            }
            match tokens[2].as_str() {
                "show" => {
                    let mut scope = PlanningProfileScope::Effective;
                    let mut idx = 3usize;
                    while idx < tokens.len() {
                        match tokens[idx].as_str() {
                            "--scope" => {
                                let raw = parse_option_path(
                                    tokens,
                                    &mut idx,
                                    "--scope",
                                    "planning profile show",
                                )?;
                                scope = parse_planning_profile_scope(&raw)?;
                            }
                            other => {
                                return Err(format!(
                                    "Unknown option '{other}' for planning profile show"
                                ));
                            }
                        }
                    }
                    Ok(ShellCommand::PlanningProfileShow { scope })
                }
                "set" => {
                    if tokens.len() < 4 {
                        return Err(
                            "planning profile set requires JSON_OR_@FILE [--scope SCOPE]"
                                .to_string(),
                        );
                    }
                    let mut scope = PlanningProfileScope::ProjectOverride;
                    let payload_json = tokens[3].clone();
                    let mut idx = 4usize;
                    while idx < tokens.len() {
                        match tokens[idx].as_str() {
                            "--scope" => {
                                let raw = parse_option_path(
                                    tokens,
                                    &mut idx,
                                    "--scope",
                                    "planning profile set",
                                )?;
                                scope = parse_planning_profile_scope(&raw)?;
                            }
                            other => {
                                return Err(format!(
                                    "Unknown option '{other}' for planning profile set"
                                ));
                            }
                        }
                    }
                    if scope == PlanningProfileScope::Effective {
                        return Err(
                            "planning profile set does not support --scope effective".to_string()
                        );
                    }
                    Ok(ShellCommand::PlanningProfileSet {
                        scope,
                        payload_json,
                    })
                }
                "clear" => {
                    let mut scope = PlanningProfileScope::ProjectOverride;
                    let mut idx = 3usize;
                    while idx < tokens.len() {
                        match tokens[idx].as_str() {
                            "--scope" => {
                                let raw = parse_option_path(
                                    tokens,
                                    &mut idx,
                                    "--scope",
                                    "planning profile clear",
                                )?;
                                scope = parse_planning_profile_scope(&raw)?;
                            }
                            other => {
                                return Err(format!(
                                    "Unknown option '{other}' for planning profile clear"
                                ));
                            }
                        }
                    }
                    if scope == PlanningProfileScope::Effective {
                        return Err(
                            "planning profile clear does not support --scope effective".to_string()
                        );
                    }
                    Ok(ShellCommand::PlanningProfileSet {
                        scope,
                        payload_json: "null".to_string(),
                    })
                }
                other => Err(format!(
                    "Unknown planning profile subcommand '{other}' (expected show, set, clear)"
                )),
            }
        }
        "objective" => {
            if tokens.len() < 3 {
                return Err(
                    "planning objective requires a subcommand: show, set, clear".to_string()
                );
            }
            match tokens[2].as_str() {
                "show" => {
                    if tokens.len() > 3 {
                        return Err("planning objective show takes no options".to_string());
                    }
                    Ok(ShellCommand::PlanningObjectiveShow)
                }
                "set" => {
                    if tokens.len() != 4 {
                        return Err("planning objective set requires JSON_OR_@FILE".to_string());
                    }
                    Ok(ShellCommand::PlanningObjectiveSet {
                        payload_json: tokens[3].clone(),
                    })
                }
                "clear" => {
                    if tokens.len() > 3 {
                        return Err("planning objective clear takes no options".to_string());
                    }
                    Ok(ShellCommand::PlanningObjectiveSet {
                        payload_json: "null".to_string(),
                    })
                }
                other => Err(format!(
                    "Unknown planning objective subcommand '{other}' (expected show, set, clear)"
                )),
            }
        }
        "suggestions" => {
            if tokens.len() < 3 {
                return Err(
                    "planning suggestions requires a subcommand: list, accept, reject".to_string(),
                );
            }
            match tokens[2].as_str() {
                "list" => {
                    let mut status: Option<PlanningSuggestionStatus> = None;
                    let mut idx = 3usize;
                    while idx < tokens.len() {
                        match tokens[idx].as_str() {
                            "--status" => {
                                let raw = parse_option_path(
                                    tokens,
                                    &mut idx,
                                    "--status",
                                    "planning suggestions list",
                                )?;
                                status = Some(parse_planning_suggestion_status(&raw)?);
                            }
                            other => {
                                return Err(format!(
                                    "Unknown option '{other}' for planning suggestions list"
                                ));
                            }
                        }
                    }
                    Ok(ShellCommand::PlanningSuggestionsList { status })
                }
                "accept" => {
                    if tokens.len() != 4 {
                        return Err(
                            "planning suggestions accept requires SUGGESTION_ID".to_string()
                        );
                    }
                    let suggestion_id = tokens[3].trim().to_string();
                    if suggestion_id.is_empty() {
                        return Err(
                            "planning suggestions accept SUGGESTION_ID cannot be empty".to_string()
                        );
                    }
                    Ok(ShellCommand::PlanningSuggestionAccept { suggestion_id })
                }
                "reject" => {
                    if tokens.len() < 4 {
                        return Err(
                            "planning suggestions reject requires SUGGESTION_ID [--reason TEXT]"
                                .to_string(),
                        );
                    }
                    let suggestion_id = tokens[3].trim().to_string();
                    if suggestion_id.is_empty() {
                        return Err(
                            "planning suggestions reject SUGGESTION_ID cannot be empty".to_string()
                        );
                    }
                    let mut reason: Option<String> = None;
                    let mut idx = 4usize;
                    while idx < tokens.len() {
                        match tokens[idx].as_str() {
                            "--reason" => {
                                reason = Some(parse_option_path(
                                    tokens,
                                    &mut idx,
                                    "--reason",
                                    "planning suggestions reject",
                                )?);
                            }
                            other => {
                                return Err(format!(
                                    "Unknown option '{other}' for planning suggestions reject"
                                ));
                            }
                        }
                    }
                    Ok(ShellCommand::PlanningSuggestionReject {
                        suggestion_id,
                        reason,
                    })
                }
                other => Err(format!(
                    "Unknown planning suggestions subcommand '{other}' (expected list, accept, reject)"
                )),
            }
        }
        "sync" => {
            if tokens.len() < 3 {
                return Err("planning sync requires a subcommand: status, pull, push".to_string());
            }
            match tokens[2].as_str() {
                "status" => {
                    if tokens.len() > 3 {
                        return Err("planning sync status takes no options".to_string());
                    }
                    Ok(ShellCommand::PlanningSyncStatus)
                }
                "pull" | "push" => {
                    if tokens.len() < 4 {
                        return Err(format!(
                            "planning sync {} requires JSON_OR_@FILE [--source ID] [--confidence N] [--snapshot-id ID]",
                            tokens[2]
                        ));
                    }
                    let payload_json = tokens[3].clone();
                    let mut source: Option<String> = None;
                    let mut confidence: Option<f64> = None;
                    let mut snapshot_id: Option<String> = None;
                    let mut idx = 4usize;
                    while idx < tokens.len() {
                        match tokens[idx].as_str() {
                            "--source" => {
                                source = Some(parse_option_path(
                                    tokens,
                                    &mut idx,
                                    "--source",
                                    "planning sync",
                                )?);
                            }
                            "--confidence" => {
                                let raw = parse_option_path(
                                    tokens,
                                    &mut idx,
                                    "--confidence",
                                    "planning sync",
                                )?;
                                let parsed = raw.parse::<f64>().map_err(|e| {
                                    format!("Invalid --confidence value '{raw}': {e}")
                                })?;
                                confidence = Some(parsed);
                            }
                            "--snapshot-id" => {
                                snapshot_id = Some(parse_option_path(
                                    tokens,
                                    &mut idx,
                                    "--snapshot-id",
                                    "planning sync",
                                )?);
                            }
                            other => {
                                return Err(format!("Unknown option '{other}' for planning sync"));
                            }
                        }
                    }
                    if tokens[2].eq_ignore_ascii_case("pull") {
                        Ok(ShellCommand::PlanningSyncPull {
                            payload_json,
                            source,
                            confidence,
                            snapshot_id,
                        })
                    } else {
                        Ok(ShellCommand::PlanningSyncPush {
                            payload_json,
                            source,
                            confidence,
                            snapshot_id,
                        })
                    }
                }
                other => Err(format!(
                    "Unknown planning sync subcommand '{other}' (expected status, pull, push)"
                )),
            }
        }
        other => Err(format!(
            "Unknown planning subcommand '{other}' (expected consult, profile, objective, suggestions, sync)"
        )),
    }
}

pub(super) fn parse_taxonomy_command(tokens: &[String]) -> Result<ShellCommand, String> {
    let usage = "taxonomy resolve REQUEST_JSON_OR_@FILE | taxonomy fetch TAX_ID | codon-optimization prepare REQUEST_JSON_OR_@FILE | codon-optimization assess REQUEST_JSON_OR_@FILE";
    if tokens.len() != 3 { return Err(usage.into()); }
    let op = match (tokens[0].as_str(), tokens[1].as_str()) {
        ("taxonomy", "resolve") => Operation::ResolveNcbiTaxonomy {
            request: Box::new(parse_required_json_payload(&tokens[2], "NCBI taxonomy query")?),
        },
        ("taxonomy", "fetch") => {
            let tax_id = tokens[2].parse::<u32>().ok().filter(|id| *id > 0)
                .ok_or_else(|| "taxonomy fetch requires a positive numeric NCBI TaxId".to_string())?;
            Operation::FetchNcbiTaxonomy { tax_id }
        }
        ("codon-optimization", "prepare") => Operation::PrepareCodonOptimization {
            request: Box::new(parse_required_json_payload(&tokens[2], "codon-optimisation preparation")?),
        },
        ("codon-optimization", "assess") => Operation::AssessCodonUsage {
            request: Box::new(parse_required_json_payload(&tokens[2], "codon-usage assessment")?),
        },
        _ => return Err(usage.into()),
    };
    Ok(ShellCommand::Op { payload: serde_json::to_string(&op).map_err(|e| e.to_string())? })
}

pub(super) fn parse_duplex_command(tokens: &[String]) -> Result<ShellCommand, String> {
    use gentle_protocol::duplex_resection::{
        FivePrimeResectionPreviewRequest, ResectionEndpointModel,
    };
    let usage = "Use duplex resection-preview SEQ_ID --left N --right N";
    if tokens.len() < 3 || tokens[1] != "resection-preview" {
        return Err(usage.into());
    }
    let seq_id = tokens[2].trim();
    if seq_id.is_empty() {
        return Err("duplex resection-preview requires non-empty SEQ_ID".into());
    }
    let mut left = None;
    let mut right = None;
    let mut idx = 3usize;
    while idx < tokens.len() {
        if idx + 1 >= tokens.len() {
            return Err(usage.into());
        }
        let value = tokens[idx + 1]
            .parse::<usize>()
            .map_err(|_| usage.to_string())?;
        match tokens[idx].as_str() {
            "--left" if left.is_none() => left = Some(value),
            "--right" if right.is_none() => right = Some(value),
            _ => return Err(usage.into()),
        }
        idx += 2;
    }
    let request = FivePrimeResectionPreviewRequest {
        seq_id: seq_id.into(),
        left_5prime_resection_nt: left.ok_or_else(|| usage.to_string())?,
        right_5prime_resection_nt: right.ok_or_else(|| usage.to_string())?,
        endpoint_model: ResectionEndpointModel::ExactIdealised,
    };
    let op = Operation::PreviewFivePrimeResection {
        request: Box::new(request),
    };
    Ok(ShellCommand::Op {
        payload: serde_json::to_string(&op).map_err(|error| error.to_string())?,
    })
}


pub(super) fn parse_enzyme_sets_command(tokens: &[String]) -> Result<ShellCommand, String> {
    use crate::engine::RestrictionDisplayRequest as Request;
    let usage = "enzyme-sets list | create NAME --enzymes CSV | edit NAME [--rename NEW_NAME] [--enzymes CSV] | delete NAME | select NAME | custom --enzymes CSV | reset | import PATH | export PATH";
    let operand = |s: &String| !s.trim().is_empty() && !s.starts_with("--");
    let csv = |s: &str| {
        s.split(',')
            .map(|v| v.trim().to_owned())
            .collect::<Vec<_>>()
    };
    let request = match &tokens[1..] {
        [cmd] if cmd == "list" => Request::List,
        [cmd] if cmd == "reset" => Request::Reset,
        [cmd, value] if operand(value) => match cmd.as_str() {
            "delete" => Request::Delete {
                name: value.clone(),
            },
            "select" => Request::Select {
                name: value.clone(),
            },
            "import" => Request::Import {
                path: value.clone(),
            },
            "export" => Request::Export {
                path: value.clone(),
            },
            _ => return Err(usage.into()),
        },
        [cmd, flag, value] if cmd == "custom" && flag == "--enzymes" && operand(value) => {
            Request::Custom {
                enzymes: csv(value),
            }
        }
        [cmd, name, flags @ ..]
            if matches!(cmd.as_str(), "create" | "edit") && operand(name) && !flags.is_empty() =>
        {
            let mut enzymes = None;
            let mut rename = None;
            for pair in flags.chunks(2) {
                let [flag, value] = pair else {
                    return Err(usage.into());
                };
                if !operand(value) {
                    return Err(usage.into());
                }
                match flag.as_str() {
                    "--enzymes" if enzymes.is_none() => enzymes = Some(csv(value)),
                    "--rename" if cmd == "edit" && rename.is_none() => rename = Some(value.clone()),
                    _ => return Err(usage.into()),
                }
            }
            if cmd == "create" {
                Request::Create {
                    name: name.clone(),
                    enzymes: enzymes.ok_or(usage)?,
                }
            } else {
                Request::Edit {
                    name: name.clone(),
                    rename,
                    enzymes,
                }
            }
        }
        _ => return Err(usage.into()),
    };
    let op = Operation::RestrictionDisplaySets {
        request: Box::new(request),
    };
    Ok(ShellCommand::Op {
        payload: serde_json::to_string(&op).map_err(|error| error.to_string())?,
    })
}

pub(super) fn parse_sequence_file_command(tokens: &[String]) -> Result<ShellCommand, String> {
    let usage = "sequence-file preview PATH | sequence-file export PATH --record N --expected-sha256 HASH --output FILE [--enzyme-set NAME]";
    let Some([action, path, flags @ ..]) = tokens.get(1..) else {
        return Err(usage.into());
    };
    if path.trim().is_empty() || path.starts_with("--") {
        return Err(usage.into());
    }
    let op = match action.as_str() {
        "preview" if flags.is_empty() => {
            Operation::PreviewSequenceFileRecords { path: path.clone() }
        }
        "export" => {
            let mut record_number = None;
            let mut expected_sha256 = None;
            let mut enzyme_set = None;
            let mut output = None;
            for pair in flags.chunks(2) {
                let flag = pair[0].as_str();
                let value = pair
                    .get(1)
                    .filter(|s| !s.trim().is_empty() && !s.starts_with("--"))
                    .ok_or_else(|| format!("Missing value for {flag} in sequence-file export"))?;
                match flag {
                    "--record" if record_number.is_none() => {
                        let number = parse_usize_option_value(value, flag)?;
                        if number == 0 {
                            return Err("Record numbers start at 1".into());
                        }
                        record_number = Some(number);
                    }
                    "--expected-sha256" if expected_sha256.is_none() => {
                        expected_sha256 = Some(value.clone())
                    }
                    "--output" if output.is_none() => output = Some(value.clone()),
                    "--enzyme-set" if enzyme_set.is_none() => enzyme_set = Some(value.clone()),
                    _ => {
                        return Err(format!(
                            "Unexpected or duplicate option '{flag}' in sequence-file export"
                        ));
                    }
                }
            }
            Operation::ExportSequenceFileRecord {
                request: Box::new(
                    gentle_protocol::sequence_file_records::ExportSequenceFileRecordRequest {
                        path: path.clone(),
                        record_number: record_number.ok_or(usage)?,
                        enzyme_set,
                        expected_sha256: expected_sha256.ok_or(usage)?,
                        output: output.ok_or(usage)?,
                    },
                ),
            }
        }
        _ => return Err(usage.into()),
    };
    Ok(ShellCommand::Op {
        payload: serde_json::to_string(&op).map_err(|error| error.to_string())?,
    })
}

pub(super) fn parse_nanostructure_command(tokens: &[String]) -> Result<ShellCommand, String> {
    use gentle_protocol::nanostructure::{NanostructureFormatHint, NanostructureInspectionRequest,
        NanostructureScaffoldBindingRequest, NanostructureScaffoldOrientation};
    let usage = "Use nanostructures inspect PATH [--format auto|scadnano|cadnano-v2] [--scaffold PROJECT_SEQ_ID --orientation forward|reverse-complement [--start OFFSET_0BASED]]";
    if tokens.len() < 3 || tokens[1] != "inspect" {
        return Err(usage.into());
    }
    let path = tokens[2].trim();
    if path.is_empty() { return Err("nanostructures inspect requires non-empty PATH".into()); }
    let mut format = NanostructureFormatHint::Auto;
    let mut scaffold_id = None;
    let mut orientation = None;
    let mut start_offset_0based = None;
    let mut idx = 3;
    while idx < tokens.len() {
        if idx + 1 >= tokens.len() {
            return Err(usage.into());
        }
        let value = tokens[idx + 1].trim();
        match tokens[idx].as_str() {
            "--format" => format = match value.to_ascii_lowercase().as_str() {
                "auto" => NanostructureFormatHint::Auto,
                "scadnano" | "sc" => NanostructureFormatHint::Scadnano,
                "cadnano-v2" | "cadnano_v2" | "cadnano" => NanostructureFormatHint::CadnanoV2,
                other => return Err(format!("Unknown nanostructure format '{other}' (expected auto|scadnano|cadnano-v2)")),
            },
            "--scaffold" if !value.is_empty() && scaffold_id.is_none() => scaffold_id = Some(value.to_string()),
            "--orientation" if orientation.is_none() => orientation = Some(match value.to_ascii_lowercase().as_str() {
                "forward" => NanostructureScaffoldOrientation::Forward,
                "reverse-complement" | "reverse_complement" | "revcomp" => NanostructureScaffoldOrientation::ReverseComplement,
                other => return Err(format!("Unknown scaffold orientation '{other}' (expected forward|reverse-complement)")),
            }),
            "--start" if start_offset_0based.is_none() => start_offset_0based = Some(value.parse::<usize>()
                .map_err(|_| "--start requires a non-negative zero-based integer".to_string())?),
            _ => return Err(usage.into()),
        }
        idx += 2;
    }
    let scaffold_binding = match (scaffold_id, orientation) {
        (None, None) if start_offset_0based.is_none() => None,
        (Some(project_sequence_id), Some(orientation)) => Some(NanostructureScaffoldBindingRequest {
            project_sequence_id, orientation, start_offset_0based,
        }),
        _ => return Err("--scaffold and --orientation must be supplied together; --start is only valid with both".into()),
    };
    let op = Operation::InspectNanostructureDesign { request: Box::new(NanostructureInspectionRequest {
        path: path.into(), format, scaffold_binding,
    }) };
    Ok(ShellCommand::Op { payload: serde_json::to_string(&op).map_err(|e| e.to_string())? })
}
