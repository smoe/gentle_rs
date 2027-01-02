//! RNA-read report storage, parsing, scoring, and export helper routines.
//!
//! The RNA-read pipeline is large enough to deserve its own implementation
//! slice, but it still extends the shared engine contract rather than creating
//! a separate subsystem.
//!
//! Look here for:
//! - phase-1 `InterpretRnaReads` report creation, score-bin handling, and
//!   checkpoint/resume logic
//! - phase-2 `AlignRnaReadReport` selection, pairwise alignment, and mapped
//!   support aggregation
//! - RNA-read inspection/export/report-store helpers used across GUI and CLI

use super::*;
use std::fmt::Write as _;
use std::fs;
use std::time::{SystemTime, UNIX_EPOCH};

const RNA_READ_TARGET_QUERY_COVERAGE_BIN_COUNT: usize = 101;
pub(crate) const RNA_READ_DEXSEQ_VERIFY_HELPER: &str = "scripts/rna_read_dexseq_verify.R";
pub(crate) const RNA_READ_DEXSEQ_VERIFY_REQUIRED_R_PACKAGES: [&str; 1] = ["DEXSeq"];
const RNA_READ_DEXSEQ_VERIFY_TIMEOUT: std::time::Duration = std::time::Duration::from_secs(120);

#[derive(Debug, Clone, Default)]
struct RnaReadConcatemerTranscriptCatalogSummary {
    suspicious_read_count: usize,
    fragment_count: usize,
}

#[derive(Debug, Clone, Default)]
struct RnaReadConcatemerPartnerTranscriptAccumulator {
    transcript_label: String,
    gene_id: String,
    suspicious_read_count: usize,
    fragment_count: usize,
}

#[derive(Debug, Clone)]
struct RnaReadAlignmentScatterPoint {
    rank: RnaReadRetentionRank,
    record_index: usize,
    header_id: String,
    transcript_id: String,
    identity_fraction: f64,
    query_coverage_fraction: f64,
    score: isize,
}

#[derive(Debug, Clone)]
struct RnaReadComputedAlignment {
    mapping: RnaReadMappingHit,
    alignment: bio::alignment::Alignment,
    backend: RnaReadAlignmentBackend,
    aligned_columns: usize,
    insertions: usize,
    deletions: usize,
    cigar: String,
}

#[derive(Debug, Clone, Copy, Default)]
struct RnaReadFullLengthClassification {
    target_coverage_fraction: f64,
    full_length_exact: bool,
    full_length_near: bool,
    full_length_strict: bool,
}

#[derive(Debug, Clone, Copy)]
struct RnaReadIsoformTriageThresholds {
    min_identity_fraction: f64,
    min_query_coverage_fraction: f64,
    min_confirmed_transition_fraction: f64,
    max_secondary_mappings: usize,
}

#[derive(Debug, Clone)]
struct RnaReadGeneSupportContext {
    group_label: String,
    splicing: SplicingExpertView,
    transcript_lengths: HashMap<usize, usize>,
    transcript_ordered_exons: HashMap<usize, Vec<(usize, usize, usize)>>,
}

#[derive(Debug, Clone)]
struct RnaReadGeneSupportPrepared {
    report: RnaReadInterpretationReport,
    requested_gene_ids: Vec<String>,
    matched_gene_ids: Vec<String>,
    missing_gene_ids: Vec<String>,
    selected_record_indices: Vec<usize>,
    context_feature_ids: BTreeMap<String, usize>,
    contexts: BTreeMap<String, RnaReadGeneSupportContext>,
    transcript_gene_lookup: HashMap<usize, String>,
}

#[derive(Debug, Clone)]
struct RnaReadGeneSupportEvaluatedRow {
    row: RnaReadGeneSupportAuditRow,
    gene_id: Option<String>,
}

#[derive(Debug, Clone)]
struct RnaReadGeneSupportEvaluation {
    prepared: RnaReadGeneSupportPrepared,
    evaluated_row_count: usize,
    aligned_base_count: usize,
    accepted_target_record_indices: Vec<usize>,
    fragment_record_indices: Vec<usize>,
    complete_record_indices: Vec<usize>,
    complete_strict_record_indices: Vec<usize>,
    complete_exact_record_indices: Vec<usize>,
    rows: Vec<RnaReadGeneSupportEvaluatedRow>,
}

#[derive(Debug, Clone, Default)]
struct RnaReadBatchManifestRow {
    row_number: usize,
    sample_id: String,
    sample_name: Option<String>,
    sample_description: Option<String>,
    input_path: Option<String>,
    sra_accession: Option<String>,
    report_id: Option<String>,
}

#[derive(Debug, Clone, Default)]
struct RnaReadBatchIsoformAccumulator {
    sample_id: String,
    report_id: String,
    seq_id: String,
    gene_id: String,
    transcript_feature_id: Option<usize>,
    transcript_id: String,
    transcript_label: String,
    aligned_count: usize,
    fragment_count: usize,
    complete_count: usize,
    complete_strict_count: usize,
    complete_exact_count: usize,
    total_read_length_bp: usize,
    identity_fraction_sum: f64,
    query_coverage_fraction_sum: f64,
    exon_counts: BTreeMap<usize, usize>,
    exon_pair_counts: BTreeMap<(usize, usize), usize>,
    direct_transition_counts: BTreeMap<(usize, usize), usize>,
}

#[derive(Debug, Default)]
struct RnaReadGeneSupportAccumulator {
    read_count: usize,
    exon_counts: BTreeMap<(String, usize), usize>,
    exon_pair_counts: BTreeMap<(String, usize, usize), usize>,
    direct_transition_counts: BTreeMap<(String, usize, usize), usize>,
}

#[derive(Debug, Clone)]
struct RnaReadAdapterSignature {
    label: String,
    sequence: Vec<u8>,
    internal_scan: bool,
}

#[derive(Debug, Clone)]
struct RnaReadConcatemerFragmentContext {
    templates: Vec<SplicingTranscriptTemplate>,
    transcript_gene_lookup: HashMap<usize, String>,
    transcript_gene_lookup_by_id: HashMap<String, String>,
    align_config: RnaReadAlignConfig,
    seed_kmer_len: usize,
}

#[derive(Debug, Clone)]
struct RnaReadPreflightScoringContext {
    templates: Vec<SplicingTranscriptTemplate>,
    seed_index: HashSet<u32>,
    seed_occurrence_counts: HashMap<u32, usize>,
    seed_template_positions: HashMap<u32, Vec<SeedTemplatePosition>>,
    seed_to_exons: HashMap<u32, Vec<usize>>,
    seed_to_transitions: HashMap<u32, Vec<(usize, usize)>>,
    transcript_exon_models: Vec<TranscriptExonPathModel>,
}

#[derive(Debug, Clone)]
struct RnaReadExonicPartPartitionBin {
    start_1based: usize,
    end_1based: usize,
    supporting_transcript_feature_ids: Vec<usize>,
    constitutive: bool,
}

impl RnaReadExonicPartPartitionBin {
    fn summary(&self) -> SplicingExonSummary {
        SplicingExonSummary {
            start_1based: self.start_1based,
            end_1based: self.end_1based,
            support_transcript_count: self.supporting_transcript_feature_ids.len(),
            constitutive: self.constitutive,
        }
    }
}

#[derive(Debug, Clone, Default)]
struct RnaReadPreflightControlAccumulator {
    source_paths: BTreeSet<String>,
    transcript_count: usize,
    passed_transcript_count: usize,
    best_score: Option<RnaReadIsoformPreflightScore>,
}

impl RnaReadGeneSupportAccumulator {
    fn add_read(
        &mut self,
        gene_id: &str,
        exon_ordinals: &[usize],
        direct_transitions: &[(usize, usize)],
    ) {
        self.read_count = self.read_count.saturating_add(1);

        let mut seen_exons = BTreeSet::<usize>::new();
        for exon_ordinal in exon_ordinals.iter().copied() {
            if seen_exons.insert(exon_ordinal) {
                *self
                    .exon_counts
                    .entry((gene_id.to_string(), exon_ordinal))
                    .or_insert(0) += 1;
            }
        }

        for (from, to) in GentleEngine::collect_rna_read_gene_support_exon_pairs(exon_ordinals) {
            *self
                .exon_pair_counts
                .entry((gene_id.to_string(), from, to))
                .or_insert(0) += 1;
        }

        for (from, to) in GentleEngine::normalize_rna_read_gene_support_direct_transition_pairs(
            direct_transitions,
        ) {
            *self
                .direct_transition_counts
                .entry((gene_id.to_string(), from, to))
                .or_insert(0) += 1;
        }
    }
}

impl GentleEngine {
    pub(super) fn read_rna_read_report_store_from_metadata(
        value: Option<&serde_json::Value>,
    ) -> RnaReadReportStore {
        let mut store = value
            .cloned()
            .and_then(|v| serde_json::from_value::<RnaReadReportStore>(v).ok())
            .unwrap_or_default();
        if store.schema.trim().is_empty() {
            store.schema = RNA_READ_REPORTS_SCHEMA.to_string();
        }
        store
    }

    pub(super) fn read_rna_read_report_store(&self) -> RnaReadReportStore {
        Self::read_rna_read_report_store_from_metadata(
            self.state.metadata.get(RNA_READ_REPORTS_METADATA_KEY),
        )
    }

    pub(super) fn write_rna_read_report_store(
        &mut self,
        mut store: RnaReadReportStore,
    ) -> Result<(), EngineError> {
        if store.reports.is_empty() {
            self.state.metadata.remove(RNA_READ_REPORTS_METADATA_KEY);
            return Ok(());
        }
        store.schema = RNA_READ_REPORTS_SCHEMA.to_string();
        store.updated_at_unix_ms = Self::now_unix_ms();
        let value = serde_json::to_value(store).map_err(|e| EngineError {
            code: ErrorCode::Internal,
            message: format!("Could not serialize RNA-read report metadata: {e}"),

            cause_chain: vec![],
        })?;
        self.state
            .metadata
            .insert(RNA_READ_REPORTS_METADATA_KEY.to_string(), value);
        Ok(())
    }

    pub(super) fn upsert_rna_read_report(
        &mut self,
        report: RnaReadInterpretationReport,
    ) -> Result<(), EngineError> {
        let mut store = self.read_rna_read_report_store();
        store.reports.insert(report.report_id.clone(), report);
        self.write_rna_read_report_store(store)
    }

    pub(super) fn normalize_rna_read_report_id(raw: &str) -> Result<String, EngineError> {
        let trimmed = raw.trim();
        if trimmed.is_empty() {
            return Err(EngineError {
                code: ErrorCode::InvalidInput,
                message: "report_id cannot be empty".to_string(),

                cause_chain: vec![],
            });
        }
        let mut out = String::with_capacity(trimmed.len());
        for ch in trimmed.chars() {
            if ch.is_ascii_alphanumeric() || matches!(ch, '_' | '-' | '.') {
                out.push(ch);
            } else {
                out.push('_');
            }
        }
        if out.is_empty() {
            return Err(EngineError {
                code: ErrorCode::InvalidInput,
                message: "report_id must contain at least one ASCII letter, digit, '-', '_' or '.'"
                    .to_string(),

                cause_chain: vec![],
            });
        }
        Ok(out)
    }

    pub(super) fn normalize_rna_read_checkpoint_path(raw: Option<&str>) -> Option<String> {
        raw.map(str::trim)
            .filter(|value| !value.is_empty())
            .map(|value| value.to_string())
    }

    pub(super) fn read_rna_read_interpret_checkpoint(
        path: &str,
    ) -> Result<RnaReadInterpretCheckpoint, EngineError> {
        let text = std::fs::read_to_string(path).map_err(|e| EngineError {
            code: ErrorCode::Io,
            message: format!("Could not read RNA-read checkpoint '{}': {e}", path),

            cause_chain: vec![],
        })?;
        let mut checkpoint =
            serde_json::from_str::<RnaReadInterpretCheckpoint>(&text).map_err(|e| EngineError {
                code: ErrorCode::InvalidInput,
                message: format!("Could not parse RNA-read checkpoint '{}': {e}", path),

                cause_chain: vec![],
            })?;
        if checkpoint.schema.trim().is_empty() {
            checkpoint.schema = RNA_READ_CHECKPOINT_SCHEMA.to_string();
        }
        if checkpoint.schema != RNA_READ_CHECKPOINT_SCHEMA {
            return Err(EngineError {
                code: ErrorCode::InvalidInput,
                message: format!(
                    "Unsupported RNA-read checkpoint schema '{}' in '{}'",
                    checkpoint.schema, path
                ),

                cause_chain: vec![],
            });
        }
        Ok(checkpoint)
    }

    pub(super) fn write_rna_read_interpret_checkpoint(
        path: &str,
        checkpoint: &RnaReadInterpretCheckpoint,
    ) -> Result<(), EngineError> {
        let text = serde_json::to_string_pretty(checkpoint).map_err(|e| EngineError {
            code: ErrorCode::Internal,
            message: format!(
                "Could not serialize RNA-read checkpoint for '{}': {e}",
                path
            ),

            cause_chain: vec![],
        })?;
        std::fs::write(path, text).map_err(|e| EngineError {
            code: ErrorCode::Io,
            message: format!("Could not write RNA-read checkpoint '{}': {e}", path),

            cause_chain: vec![],
        })
    }

    pub fn list_rna_read_reports(
        &self,
        seq_id_filter: Option<&str>,
    ) -> Vec<RnaReadInterpretationReportSummary> {
        let filter = seq_id_filter
            .map(str::trim)
            .filter(|value| !value.is_empty())
            .map(|value| value.to_ascii_lowercase());
        let mut rows = self
            .read_rna_read_report_store()
            .reports
            .values()
            .filter(|report| {
                filter.as_ref().is_none_or(|needle| {
                    report
                        .seq_id
                        .to_ascii_lowercase()
                        .eq_ignore_ascii_case(needle)
                })
            })
            .map(|report| RnaReadInterpretationReportSummary {
                report_id: report.report_id.clone(),
                report_mode: report.report_mode,
                seq_id: report.seq_id.clone(),
                generated_at_unix_ms: report.generated_at_unix_ms,
                op_id: report.op_id.clone(),
                run_id: report.run_id.clone(),
                profile: report.profile,
                input_path: report.input_path.clone(),
                input_format: report.input_format,
                seed_feature_id: report.seed_feature_id,
                scope: report.scope,
                origin_mode: report.origin_mode,
                input_orientation_mode: report.seed_filter.input_orientation_mode().to_string(),
                input_orientation_label: report.seed_filter.input_orientation_label().to_string(),
                target_gene_count: report.target_gene_ids.len(),
                roi_seed_capture_enabled: report.roi_seed_capture_enabled,
                read_count_total: report.read_count_total,
                read_count_seed_passed: report.read_count_seed_passed,
                read_count_aligned: report.read_count_aligned,
                retained_count_msa_eligible: report.retained_count_msa_eligible,
            })
            .collect::<Vec<_>>();
        rows.sort_by(|left, right| {
            left.seq_id
                .to_ascii_lowercase()
                .cmp(&right.seq_id.to_ascii_lowercase())
                .then(left.generated_at_unix_ms.cmp(&right.generated_at_unix_ms))
                .then(
                    left.report_id
                        .to_ascii_lowercase()
                        .cmp(&right.report_id.to_ascii_lowercase()),
                )
        });
        rows
    }

    pub(crate) fn format_rna_read_report_summary_row(
        row: &RnaReadInterpretationReportSummary,
    ) -> String {
        let seed_pass_pct = if row.read_count_total == 0 {
            0.0
        } else {
            (row.read_count_seed_passed as f64 / row.read_count_total as f64) * 100.0
        };
        format!(
            "{} seq={} mode={} input_orientation={} input_orientation_label={} origin={} targets={} roi_capture={} reads={} seed_passed={} ({:.2}%) aligned={} msa_eligible(retained)={}",
            row.report_id,
            row.seq_id,
            row.report_mode.as_str(),
            row.input_orientation_mode,
            row.input_orientation_label,
            row.origin_mode.as_str(),
            row.target_gene_count,
            row.roi_seed_capture_enabled,
            row.read_count_total,
            row.read_count_seed_passed,
            seed_pass_pct,
            row.read_count_aligned,
            row.retained_count_msa_eligible
        )
    }

    pub(crate) fn format_rna_read_report_detail_summary(
        report: &RnaReadInterpretationReport,
    ) -> String {
        let seed_pass_pct = if report.read_count_total == 0 {
            0.0
        } else {
            (report.read_count_seed_passed as f64 / report.read_count_total as f64) * 100.0
        };
        let aligned_pct = if report.read_count_total == 0 {
            0.0
        } else {
            (report.read_count_aligned as f64 / report.read_count_total as f64) * 100.0
        };
        let full_exact = Self::sum_read_length_counts(&report.read_length_counts_full_length_exact);
        let full_near = Self::sum_read_length_counts(&report.read_length_counts_full_length_near);
        let full_strict =
            Self::sum_read_length_counts(&report.read_length_counts_full_length_strict);
        let full_exact_pct = if report.read_count_aligned == 0 {
            0.0
        } else {
            (full_exact as f64 / report.read_count_aligned as f64) * 100.0
        };
        let full_near_pct = if report.read_count_aligned == 0 {
            0.0
        } else {
            (full_near as f64 / report.read_count_aligned as f64) * 100.0
        };
        let full_strict_pct = if report.read_count_aligned == 0 {
            0.0
        } else {
            (full_strict as f64 / report.read_count_aligned as f64) * 100.0
        };
        let lengths_all =
            Self::format_read_length_distribution_compact(&report.read_length_counts_all, 10, 8);
        let lengths_seed = Self::format_read_length_distribution_compact(
            &report.read_length_counts_seed_passed,
            10,
            8,
        );
        let lengths_aligned = Self::format_read_length_distribution_compact(
            &report.read_length_counts_aligned,
            10,
            8,
        );
        let lengths_exact = Self::format_read_length_distribution_compact(
            &report.read_length_counts_full_length_exact,
            10,
            8,
        );
        let lengths_near = Self::format_read_length_distribution_compact(
            &report.read_length_counts_full_length_near,
            10,
            8,
        );
        let lengths_strict = Self::format_read_length_distribution_compact(
            &report.read_length_counts_full_length_strict,
            10,
            8,
        );
        format!(
            "{} seq={} profile={} mode={} input_orientation={} input_orientation_label={} origin={} targets={} roi_capture={} reads={} seed_passed={} ({:.2}%) aligned={} ({:.2}%) full_length(exact/near/strict)={}/{}/{} ({:.2}%/{:.2}%/{:.2}% aligned) msa_eligible(retained)={} len_bp_bins(all|seed|aligned|exact|near|strict)={} | {} | {} | {} | {} | {}",
            report.report_id,
            report.seq_id,
            report.profile.as_str(),
            report.report_mode.as_str(),
            report.seed_filter.input_orientation_mode(),
            report.seed_filter.input_orientation_label(),
            report.origin_mode.as_str(),
            report.target_gene_ids.len(),
            report.roi_seed_capture_enabled,
            report.read_count_total,
            report.read_count_seed_passed,
            seed_pass_pct,
            report.read_count_aligned,
            aligned_pct,
            full_exact,
            full_near,
            full_strict,
            full_exact_pct,
            full_near_pct,
            full_strict_pct,
            report.retained_count_msa_eligible,
            lengths_all,
            lengths_seed,
            lengths_aligned,
            lengths_exact,
            lengths_near,
            lengths_strict
        )
    }

    pub fn get_rna_read_report(
        &self,
        report_id: &str,
    ) -> Result<RnaReadInterpretationReport, EngineError> {
        let report_id = Self::normalize_rna_read_report_id(report_id)?;
        self.read_rna_read_report_store()
            .reports
            .get(report_id.as_str())
            .cloned()
            .ok_or_else(|| EngineError {
                code: ErrorCode::NotFound,
                message: format!("RNA-read report '{}' not found", report_id),

                cause_chain: vec![],
            })
    }

    /// Resolve persisted RNA-report membership before running the shared allele screen.
    pub fn run_allele_hash_screen_with_project_sources(
        &self,
        mut request: crate::allele_hash_screen::AlleleHashScreenRequest,
    ) -> Result<crate::allele_hash_screen::AlleleHashScreenReport, String> {
        let Some(report_id) = request.from_rna_report.clone() else {
            return crate::allele_hash_screen::run_allele_hash_screen(request);
        };
        let audit = self
            .inspect_rna_read_gene_support(
                &report_id,
                std::slice::from_ref(&request.gene),
                &[],
                RnaReadGeneSupportCompleteRule::Near,
                RnaReadGeneSupportAuditCohortFilter::Accepted,
            )
            .map_err(|error| error.to_string())?;
        if audit.matched_gene_ids.is_empty() {
            return Err(format!(
                "RNA-read report '{}' does not resolve requested gene '{}'",
                report_id, request.gene
            ));
        }
        if audit.accepted_target_record_indices.is_empty() {
            return Err(format!(
                "RNA-read report '{}' contains no aligned retained reads assigned to gene '{}'",
                report_id, request.gene
            ));
        }
        let expression_summary = self
            .summarize_rna_read_gene_support(
                &report_id,
                std::slice::from_ref(&request.gene),
                &[],
                RnaReadGeneSupportCompleteRule::Near,
            )
            .map_err(|error| error.to_string())?;

        let report = self
            .get_rna_read_report(&report_id)
            .map_err(|error| error.to_string())?;
        let accepted_indices = audit
            .accepted_target_record_indices
            .into_iter()
            .collect::<HashSet<_>>();
        let mut resolved_reads = Vec::with_capacity(accepted_indices.len());
        let mut transcript_retained_read_support = BTreeMap::<String, u64>::new();
        for hit in &report.hits {
            if !accepted_indices.contains(&hit.record_index) {
                continue;
            }
            if hit.sequence.trim().is_empty() {
                return Err(format!(
                    "RNA-read report '{}' record_index {} has no stored sequence and cannot feed allele-hash-screen",
                    report.report_id, hit.record_index
                ));
            }
            if let Some(mapping) = hit.best_mapping.as_ref() {
                let count = transcript_retained_read_support
                    .entry(mapping.transcript_id.clone())
                    .or_default();
                *count = count.saturating_add(1);
            }
            resolved_reads.push(crate::allele_hash_screen::AlleleRnaReportReadInput {
                read_id: hit.header_id.clone(),
                sequence: hit.sequence.clone(),
                report_id: report.report_id.clone(),
                record_index: hit.record_index,
            });
        }
        if resolved_reads.len() != accepted_indices.len() {
            return Err(format!(
                "RNA-read report '{}' resolved {} accepted record indices but only {} stored read rows",
                report.report_id,
                accepted_indices.len(),
                resolved_reads.len()
            ));
        }
        request.from_rna_report = Some(report.report_id.clone());
        request.rna_report_reads = resolved_reads;
        let target_gene_retained_read_support = u64::try_from(
            expression_summary.all_target.read_count,
        )
        .map_err(|_| {
            format!(
                "RNA-read report '{}' retained-read support exceeds the allele-screen count range",
                report.report_id
            )
        })?;
        request.rna_report_expression_support = Some(
            crate::allele_hash_screen::AlleleRnaReportExpressionSupport {
                report_id: report.report_id.clone(),
                target_gene_retained_read_support,
                transcript_retained_read_support,
            },
        );
        crate::allele_hash_screen::run_allele_hash_screen(request)
    }

    pub fn export_rna_read_report(
        &self,
        report_id: &str,
        path: &str,
    ) -> Result<RnaReadInterpretationReport, EngineError> {
        let report = self.get_rna_read_report(report_id)?;
        let text = serde_json::to_string_pretty(&Self::rna_read_report_export_value(&report)?)
            .map_err(|e| EngineError {
                code: ErrorCode::Internal,
                message: format!(
                    "Could not serialize RNA-read report '{}': {e}",
                    report.report_id
                ),

                cause_chain: vec![],
            })?;
        std::fs::write(path, text).map_err(|e| EngineError {
            code: ErrorCode::Io,
            message: format!("Could not write RNA-read report to '{path}': {e}"),

            cause_chain: vec![],
        })?;
        Ok(report)
    }

    pub(crate) fn rna_read_report_export_value(
        report: &RnaReadInterpretationReport,
    ) -> Result<serde_json::Value, EngineError> {
        let mut value = serde_json::to_value(report).map_err(|e| EngineError {
            code: ErrorCode::Internal,
            message: format!(
                "Could not serialize RNA-read report '{}': {e}",
                report.report_id
            ),

            cause_chain: vec![],
        })?;
        if let serde_json::Value::Object(map) = &mut value {
            map.insert(
                "input_orientation_mode".to_string(),
                serde_json::Value::String(report.seed_filter.input_orientation_mode().to_string()),
            );
            map.insert(
                "input_orientation_label".to_string(),
                serde_json::Value::String(report.seed_filter.input_orientation_label().to_string()),
            );
        }
        Ok(value)
    }

    fn normalize_rna_read_gene_support_ids(
        gene_ids: &[String],
    ) -> Result<Vec<String>, EngineError> {
        let mut normalized = gene_ids
            .iter()
            .map(|raw| raw.trim())
            .filter(|raw| !raw.is_empty())
            .map(|raw| raw.to_string())
            .collect::<Vec<_>>();
        normalized.sort_by_key(|left| left.to_ascii_lowercase());
        normalized.dedup_by(|left, right| left.eq_ignore_ascii_case(right));
        if normalized.is_empty() {
            return Err(EngineError {
                code: ErrorCode::InvalidInput,
                message: "RNA-read gene-support commands require at least one gene id".to_string(),

                cause_chain: vec![],
            });
        }
        Ok(normalized)
    }

    fn collect_rna_read_gene_support_exon_pairs(exon_ordinals: &[usize]) -> Vec<(usize, usize)> {
        let mut seen = BTreeSet::<(usize, usize)>::new();
        let mut pairs = Vec::<(usize, usize)>::new();
        for (idx, from_exon_ordinal) in exon_ordinals.iter().copied().enumerate() {
            for to_exon_ordinal in exon_ordinals.iter().copied().skip(idx + 1) {
                if from_exon_ordinal == to_exon_ordinal {
                    continue;
                }
                let pair = (from_exon_ordinal, to_exon_ordinal);
                if seen.insert(pair) {
                    pairs.push(pair);
                }
            }
        }
        pairs
    }

    fn normalize_rna_read_gene_support_direct_transition_pairs(
        direct_transitions: &[(usize, usize)],
    ) -> Vec<(usize, usize)> {
        let mut seen = BTreeSet::<(usize, usize)>::new();
        let mut normalized = Vec::<(usize, usize)>::new();
        for (from_exon_ordinal, to_exon_ordinal) in direct_transitions.iter().copied() {
            if from_exon_ordinal == to_exon_ordinal
                || from_exon_ordinal.abs_diff(to_exon_ordinal) != 1
            {
                continue;
            }
            let pair = (from_exon_ordinal, to_exon_ordinal);
            if seen.insert(pair) {
                normalized.push(pair);
            }
        }
        normalized
    }

    fn rna_read_gene_support_group_scope(scope: SplicingScopePreset) -> SplicingScopePreset {
        if scope.restrict_to_target_strand() {
            SplicingScopePreset::TargetGroupTargetStrand
        } else {
            SplicingScopePreset::TargetGroupAnyStrand
        }
    }

    fn rna_read_gene_support_context_from_splicing(
        splicing: SplicingExpertView,
    ) -> RnaReadGeneSupportContext {
        let unique_exons = splicing
            .unique_exons
            .iter()
            .enumerate()
            .map(|(idx, exon)| (idx + 1, exon.start_1based, exon.end_1based))
            .collect::<Vec<_>>();
        let mut transcript_lengths = HashMap::<usize, usize>::new();
        let mut transcript_ordered_exons = HashMap::<usize, Vec<(usize, usize, usize)>>::new();
        for transcript in &splicing.transcripts {
            let reverse_order = transcript.strand.trim() == "-";
            let ordered = if reverse_order {
                transcript.exons.iter().rev().collect::<Vec<_>>()
            } else {
                transcript.exons.iter().collect::<Vec<_>>()
            };
            let mut ordered_exons = Vec::<(usize, usize, usize)>::new();
            let mut transcript_len = 0usize;
            for exon in ordered {
                let start_1based = exon.start_1based.min(exon.end_1based);
                let end_1based = exon.start_1based.max(exon.end_1based);
                let exon_len = end_1based.saturating_sub(start_1based).saturating_add(1);
                if exon_len == 0 {
                    continue;
                }
                let mut matching_unique_exons = unique_exons
                    .iter()
                    .copied()
                    .filter(|(_, unique_start_1based, unique_end_1based)| {
                        *unique_start_1based >= start_1based && *unique_end_1based <= end_1based
                    })
                    .collect::<Vec<_>>();
                matching_unique_exons.sort_by(|left, right| {
                    if reverse_order {
                        right.1.cmp(&left.1).then(right.2.cmp(&left.2))
                    } else {
                        left.1.cmp(&right.1).then(left.2.cmp(&right.2))
                    }
                });
                for (ordinal, unique_start_1based, unique_end_1based) in matching_unique_exons {
                    ordered_exons.push((ordinal, unique_start_1based, unique_end_1based));
                }
                transcript_len = transcript_len.saturating_add(exon_len);
            }
            transcript_lengths.insert(transcript.transcript_feature_id, transcript_len);
            transcript_ordered_exons.insert(transcript.transcript_feature_id, ordered_exons);
        }
        RnaReadGeneSupportContext {
            group_label: splicing.group_label.clone(),
            splicing,
            transcript_lengths,
            transcript_ordered_exons,
        }
    }

    fn rna_read_gene_support_matches_complete_rule(
        full_length: RnaReadFullLengthClassification,
        complete_rule: RnaReadGeneSupportCompleteRule,
    ) -> bool {
        match complete_rule {
            RnaReadGeneSupportCompleteRule::Near => full_length.full_length_near,
            RnaReadGeneSupportCompleteRule::Strict => full_length.full_length_strict,
            RnaReadGeneSupportCompleteRule::Exact => full_length.full_length_exact,
        }
    }

    fn collect_rna_read_gene_support_for_mapping(
        mapping: &RnaReadMappingHit,
        context: &RnaReadGeneSupportContext,
    ) -> (Vec<usize>, Vec<(usize, usize)>) {
        let Some(ordered_exons) = context
            .transcript_ordered_exons
            .get(&mapping.transcript_feature_id)
        else {
            return (vec![], vec![]);
        };
        if ordered_exons.is_empty() {
            return (vec![], vec![]);
        }

        let mut exon_ordinals = Vec::<usize>::new();
        let mut direct_transitions = Vec::<(usize, usize)>::new();
        if mapping.target_end_offset_0based_exclusive > mapping.target_start_offset_0based {
            let aligned_start = mapping.target_start_offset_0based;
            let aligned_end = mapping.target_end_offset_0based_exclusive;
            let mut template_cursor = 0usize;
            for idx in 0..ordered_exons.len() {
                let (ordinal, start_1based, end_1based) = ordered_exons[idx];
                let exon_len = end_1based.saturating_sub(start_1based).saturating_add(1);
                let exon_offset_start = template_cursor;
                let exon_offset_end = template_cursor.saturating_add(exon_len);
                if aligned_start < exon_offset_end
                    && aligned_end > exon_offset_start
                    && exon_ordinals.last().copied() != Some(ordinal)
                {
                    exon_ordinals.push(ordinal);
                }
                if idx + 1 < ordered_exons.len()
                    && aligned_start < exon_offset_end
                    && aligned_end > exon_offset_end
                {
                    let next_ordinal = ordered_exons[idx + 1].0;
                    if direct_transitions.last().copied() != Some((ordinal, next_ordinal)) {
                        direct_transitions.push((ordinal, next_ordinal));
                    }
                }
                template_cursor = exon_offset_end;
                if template_cursor >= aligned_end {
                    break;
                }
            }
            return (exon_ordinals, direct_transitions);
        }

        let span_start = mapping.target_start_1based.min(mapping.target_end_1based);
        let span_end = mapping.target_start_1based.max(mapping.target_end_1based);
        for idx in 0..ordered_exons.len() {
            let (ordinal, start_1based, end_1based) = ordered_exons[idx];
            if span_start <= end_1based && span_end >= start_1based {
                exon_ordinals.push(ordinal);
            }
            if idx + 1 >= ordered_exons.len() {
                continue;
            }
            let (_, next_start_1based, next_end_1based) = ordered_exons[idx + 1];
            let (donor_1based, acceptor_1based) = if start_1based <= next_start_1based {
                (end_1based, next_start_1based)
            } else {
                (next_end_1based, start_1based)
            };
            if span_start <= donor_1based && span_end >= acceptor_1based {
                direct_transitions.push((ordinal, ordered_exons[idx + 1].0));
            }
        }
        exon_ordinals.dedup();
        direct_transitions.dedup();
        (exon_ordinals, direct_transitions)
    }

    fn build_rna_read_gene_support_audit_pair(
        context: &RnaReadGeneSupportContext,
        from_exon_ordinal: usize,
        to_exon_ordinal: usize,
    ) -> Option<RnaReadGeneSupportAuditPair> {
        let from_exon = context
            .splicing
            .unique_exons
            .get(from_exon_ordinal.saturating_sub(1))?;
        let to_exon = context
            .splicing
            .unique_exons
            .get(to_exon_ordinal.saturating_sub(1))?;
        Some(RnaReadGeneSupportAuditPair {
            from_exon_ordinal,
            from_start_1based: from_exon.start_1based,
            from_end_1based: from_exon.end_1based,
            to_exon_ordinal,
            to_start_1based: to_exon.start_1based,
            to_end_1based: to_exon.end_1based,
        })
    }

    fn build_rna_read_gene_support_audit_pairs(
        context: &RnaReadGeneSupportContext,
        pairs: &[(usize, usize)],
    ) -> Vec<RnaReadGeneSupportAuditPair> {
        pairs
            .iter()
            .copied()
            .filter_map(|(from_exon_ordinal, to_exon_ordinal)| {
                Self::build_rna_read_gene_support_audit_pair(
                    context,
                    from_exon_ordinal,
                    to_exon_ordinal,
                )
            })
            .collect()
    }

    fn prepare_rna_read_gene_support(
        &self,
        report_id: &str,
        gene_ids: &[String],
        selected_record_indices: &[usize],
    ) -> Result<RnaReadGeneSupportPrepared, EngineError> {
        let requested_gene_ids = Self::normalize_rna_read_gene_support_ids(gene_ids)?;
        let mut selected_record_indices = selected_record_indices.to_vec();
        selected_record_indices.sort_unstable();
        selected_record_indices.dedup();

        let report = self.get_rna_read_report(report_id)?;
        let dna = self
            .state
            .sequences
            .get(&report.seq_id)
            .ok_or_else(|| EngineError {
                code: ErrorCode::NotFound,
                message: format!("Sequence '{}' not found", report.seq_id),

                cause_chain: vec![],
            })?;
        let (_base_splicing, transcript_lanes) =
            self.collect_rna_read_report_transcript_lanes(dna, &report)?;
        let features = dna.features();

        let mut canonical_by_lower = BTreeMap::<String, String>::new();
        let mut representative_feature_id_by_lower = HashMap::<String, usize>::new();
        for lane in &transcript_lanes {
            let Some(feature) = features.get(lane.transcript_feature_id) else {
                continue;
            };
            let group_label = Self::splicing_group_label(feature, lane.transcript_feature_id);
            let key = group_label.to_ascii_lowercase();
            canonical_by_lower
                .entry(key.clone())
                .or_insert_with(|| group_label.clone());
            representative_feature_id_by_lower
                .entry(key)
                .or_insert(lane.transcript_feature_id);
        }

        let mut matched_gene_ids = Vec::<String>::new();
        let mut missing_gene_ids = Vec::<String>::new();
        for gene_id in &requested_gene_ids {
            let key = gene_id.to_ascii_lowercase();
            if let Some(canonical) = canonical_by_lower.get(&key) {
                matched_gene_ids.push(canonical.clone());
            } else {
                missing_gene_ids.push(gene_id.clone());
            }
        }

        let group_scope = Self::rna_read_gene_support_group_scope(report.scope);
        let mut context_feature_ids = BTreeMap::<String, usize>::new();
        for (key, canonical_gene_id) in &canonical_by_lower {
            let Some(feature_id) = representative_feature_id_by_lower.get(key).copied() else {
                continue;
            };
            context_feature_ids.insert(canonical_gene_id.clone(), feature_id);
        }

        let mut contexts = BTreeMap::<String, RnaReadGeneSupportContext>::new();
        for matched_gene_id in &matched_gene_ids {
            let Some(feature_id) = context_feature_ids.get(matched_gene_id).copied() else {
                continue;
            };
            let splicing =
                self.build_splicing_expert_view(&report.seq_id, feature_id, group_scope)?;
            let context = Self::rna_read_gene_support_context_from_splicing(splicing);
            contexts.insert(matched_gene_id.clone(), context);
        }

        let mut transcript_gene_lookup = HashMap::<usize, String>::new();
        for lane in &transcript_lanes {
            let Some(feature) = features.get(lane.transcript_feature_id) else {
                continue;
            };
            let group_label = Self::splicing_group_label(feature, lane.transcript_feature_id);
            let key = group_label.to_ascii_lowercase();
            let canonical_gene_id = canonical_by_lower
                .get(&key)
                .cloned()
                .unwrap_or(group_label.clone());
            transcript_gene_lookup.insert(lane.transcript_feature_id, canonical_gene_id);
        }

        Ok(RnaReadGeneSupportPrepared {
            report,
            requested_gene_ids,
            matched_gene_ids,
            missing_gene_ids,
            selected_record_indices,
            context_feature_ids,
            contexts,
            transcript_gene_lookup,
        })
    }

    fn evaluate_rna_read_gene_support(
        &self,
        report_id: &str,
        gene_ids: &[String],
        selected_record_indices: &[usize],
        complete_rule: RnaReadGeneSupportCompleteRule,
    ) -> Result<RnaReadGeneSupportEvaluation, EngineError> {
        let mut prepared =
            self.prepare_rna_read_gene_support(report_id, gene_ids, selected_record_indices)?;
        let explicit_record_filter = prepared
            .selected_record_indices
            .iter()
            .copied()
            .collect::<HashSet<_>>();
        let matched_gene_ids_lower = prepared
            .matched_gene_ids
            .iter()
            .map(|gene_id| gene_id.to_ascii_lowercase())
            .collect::<HashSet<_>>();

        let mut evaluated_row_count = 0usize;
        let mut aligned_base_count = 0usize;
        let mut accepted_target_record_indices = Vec::<usize>::new();
        let mut fragment_record_indices = Vec::<usize>::new();
        let mut complete_record_indices = Vec::<usize>::new();
        let mut complete_strict_record_indices = Vec::<usize>::new();
        let mut complete_exact_record_indices = Vec::<usize>::new();
        let mut rows = Vec::<RnaReadGeneSupportEvaluatedRow>::new();

        for hit in &prepared.report.hits {
            if !explicit_record_filter.is_empty()
                && !explicit_record_filter.contains(&hit.record_index)
            {
                continue;
            }

            evaluated_row_count = evaluated_row_count.saturating_add(1);
            let mut row = RnaReadGeneSupportAuditRow {
                record_index: hit.record_index,
                header_id: hit.header_id.clone(),
                status: RnaReadGeneSupportAuditStatus::Unaligned,
                status_reason: "no_best_mapping".to_string(),
                passed_seed_filter: hit.passed_seed_filter,
                ..RnaReadGeneSupportAuditRow::default()
            };
            let mut resolved_gene_id: Option<String> = None;

            if let Some(mapping) = hit.best_mapping.as_ref() {
                aligned_base_count = aligned_base_count.saturating_add(1);
                row.transcript_feature_id = Some(mapping.transcript_feature_id);
                row.transcript_id = Some(mapping.transcript_id.clone());
                row.transcript_label = Some(mapping.transcript_label.clone());
                row.score = Some(mapping.score);
                row.identity_fraction = Some(mapping.identity_fraction);
                row.query_coverage_fraction = Some(mapping.query_coverage_fraction);
                resolved_gene_id = prepared
                    .transcript_gene_lookup
                    .get(&mapping.transcript_feature_id)
                    .cloned();
                row.gene_id = resolved_gene_id.clone();

                if let Some(gene_id) = resolved_gene_id.as_deref()
                    && !prepared.contexts.contains_key(gene_id)
                    && let Some(feature_id) = prepared.context_feature_ids.get(gene_id).copied()
                {
                    let group_scope =
                        Self::rna_read_gene_support_group_scope(prepared.report.scope);
                    let splicing = self.build_splicing_expert_view(
                        &prepared.report.seq_id,
                        feature_id,
                        group_scope,
                    )?;
                    let context = Self::rna_read_gene_support_context_from_splicing(splicing);
                    prepared.contexts.insert(gene_id.to_string(), context);
                }

                let target_length_bp = resolved_gene_id
                    .as_deref()
                    .and_then(|gene_id| prepared.contexts.get(gene_id))
                    .and_then(|context| {
                        context
                            .transcript_lengths
                            .get(&mapping.transcript_feature_id)
                            .copied()
                    })
                    .unwrap_or_else(|| {
                        mapping
                            .target_end_offset_0based_exclusive
                            .saturating_sub(mapping.target_start_offset_0based)
                            .max(1)
                    });
                let full_length = Self::classify_rna_read_full_length_for_mapping(
                    mapping,
                    target_length_bp,
                    prepared.report.align_config.min_identity_fraction,
                );
                row.full_length_exact = full_length.full_length_exact;
                row.full_length_near = full_length.full_length_near;
                row.full_length_strict = full_length.full_length_strict;
                row.full_length_class = Some(
                    Self::rna_read_full_length_class_label(
                        full_length.full_length_exact,
                        full_length.full_length_near,
                        full_length.full_length_strict,
                    )
                    .to_string(),
                );

                if let Some(context) = resolved_gene_id
                    .as_deref()
                    .and_then(|gene_id| prepared.contexts.get(gene_id))
                {
                    let (exon_ordinals, direct_transitions) =
                        Self::collect_rna_read_gene_support_for_mapping(mapping, context);
                    let exon_pairs = Self::collect_rna_read_gene_support_exon_pairs(&exon_ordinals);
                    let direct_transition_pairs =
                        Self::normalize_rna_read_gene_support_direct_transition_pairs(
                            &direct_transitions,
                        );
                    row.mapped_exon_ordinals = exon_ordinals;
                    row.exon_pairs =
                        Self::build_rna_read_gene_support_audit_pairs(context, &exon_pairs);
                    row.direct_transition_pairs = Self::build_rna_read_gene_support_audit_pairs(
                        context,
                        &direct_transition_pairs,
                    );
                }

                if let Some(gene_id) = resolved_gene_id.as_ref() {
                    if matched_gene_ids_lower.contains(&gene_id.to_ascii_lowercase()) {
                        accepted_target_record_indices.push(hit.record_index);
                        if full_length.full_length_strict {
                            complete_strict_record_indices.push(hit.record_index);
                        }
                        if full_length.full_length_exact {
                            complete_exact_record_indices.push(hit.record_index);
                        }
                        if Self::rna_read_gene_support_matches_complete_rule(
                            full_length,
                            complete_rule,
                        ) {
                            row.status = RnaReadGeneSupportAuditStatus::AcceptedComplete;
                            row.status_reason = "requested_gene_meets_complete_rule".to_string();
                            complete_record_indices.push(hit.record_index);
                        } else {
                            row.status = RnaReadGeneSupportAuditStatus::AcceptedFragment;
                            row.status_reason = "requested_gene_below_complete_rule".to_string();
                            fragment_record_indices.push(hit.record_index);
                        }
                    } else {
                        row.status = RnaReadGeneSupportAuditStatus::AlignedOtherGene;
                        row.status_reason = "best_mapping_gene_not_requested".to_string();
                    }
                } else {
                    row.status = RnaReadGeneSupportAuditStatus::AlignedOtherGene;
                    row.status_reason = "best_mapping_gene_unresolved".to_string();
                }
            }

            rows.push(RnaReadGeneSupportEvaluatedRow {
                row,
                gene_id: resolved_gene_id,
            });
        }

        rows.sort_by_key(|evaluated| evaluated.row.record_index);
        accepted_target_record_indices.sort_unstable();
        fragment_record_indices.sort_unstable();
        complete_record_indices.sort_unstable();
        complete_strict_record_indices.sort_unstable();
        complete_exact_record_indices.sort_unstable();

        Ok(RnaReadGeneSupportEvaluation {
            prepared,
            evaluated_row_count,
            aligned_base_count,
            accepted_target_record_indices,
            fragment_record_indices,
            complete_record_indices,
            complete_strict_record_indices,
            complete_exact_record_indices,
            rows,
        })
    }

    fn build_rna_read_gene_support_exon_rows(
        accumulator: &RnaReadGeneSupportAccumulator,
        contexts: &BTreeMap<String, RnaReadGeneSupportContext>,
    ) -> Vec<RnaReadGeneExonSupportRow> {
        let denominator = accumulator.read_count as f64;
        let mut rows = accumulator
            .exon_counts
            .iter()
            .filter_map(|((gene_id, exon_ordinal), support_read_count)| {
                let context = contexts.get(gene_id)?;
                let exon = context
                    .splicing
                    .unique_exons
                    .get(exon_ordinal.saturating_sub(1))?;
                Some(RnaReadGeneExonSupportRow {
                    gene_id: context.group_label.clone(),
                    exon_ordinal: *exon_ordinal,
                    start_1based: exon.start_1based,
                    end_1based: exon.end_1based,
                    support_read_count: *support_read_count,
                    support_fraction: if accumulator.read_count == 0 {
                        0.0
                    } else {
                        *support_read_count as f64 / denominator
                    },
                })
            })
            .collect::<Vec<_>>();
        rows.sort_by(|left, right| {
            left.gene_id
                .to_ascii_lowercase()
                .cmp(&right.gene_id.to_ascii_lowercase())
                .then(left.exon_ordinal.cmp(&right.exon_ordinal))
                .then(left.start_1based.cmp(&right.start_1based))
                .then(left.end_1based.cmp(&right.end_1based))
        });
        rows
    }

    fn build_rna_read_gene_support_pair_rows(
        pair_counts: &BTreeMap<(String, usize, usize), usize>,
        read_count: usize,
        contexts: &BTreeMap<String, RnaReadGeneSupportContext>,
    ) -> Vec<RnaReadGeneExonPairSupportRow> {
        let denominator = read_count as f64;
        let mut rows = pair_counts
            .iter()
            .filter_map(
                |((gene_id, from_exon_ordinal, to_exon_ordinal), support_read_count)| {
                    let context = contexts.get(gene_id)?;
                    let from_exon = context
                        .splicing
                        .unique_exons
                        .get(from_exon_ordinal.saturating_sub(1))?;
                    let to_exon = context
                        .splicing
                        .unique_exons
                        .get(to_exon_ordinal.saturating_sub(1))?;
                    Some(RnaReadGeneExonPairSupportRow {
                        gene_id: context.group_label.clone(),
                        from_exon_ordinal: *from_exon_ordinal,
                        from_start_1based: from_exon.start_1based,
                        from_end_1based: from_exon.end_1based,
                        to_exon_ordinal: *to_exon_ordinal,
                        to_start_1based: to_exon.start_1based,
                        to_end_1based: to_exon.end_1based,
                        support_read_count: *support_read_count,
                        support_fraction: if read_count == 0 {
                            0.0
                        } else {
                            *support_read_count as f64 / denominator
                        },
                    })
                },
            )
            .collect::<Vec<_>>();
        rows.sort_by(|left, right| {
            left.gene_id
                .to_ascii_lowercase()
                .cmp(&right.gene_id.to_ascii_lowercase())
                .then(left.from_exon_ordinal.cmp(&right.from_exon_ordinal))
                .then(left.to_exon_ordinal.cmp(&right.to_exon_ordinal))
                .then(left.from_start_1based.cmp(&right.from_start_1based))
                .then(left.to_start_1based.cmp(&right.to_start_1based))
        });
        rows
    }

    fn build_rna_read_gene_support_cohort_summary(
        accumulator: &RnaReadGeneSupportAccumulator,
        contexts: &BTreeMap<String, RnaReadGeneSupportContext>,
    ) -> RnaReadGeneSupportCohortSummary {
        RnaReadGeneSupportCohortSummary {
            read_count: accumulator.read_count,
            exon_support: Self::build_rna_read_gene_support_exon_rows(accumulator, contexts),
            exon_pair_support: Self::build_rna_read_gene_support_pair_rows(
                &accumulator.exon_pair_counts,
                accumulator.read_count,
                contexts,
            ),
            direct_transition_support: Self::build_rna_read_gene_support_pair_rows(
                &accumulator.direct_transition_counts,
                accumulator.read_count,
                contexts,
            ),
        }
    }

    pub(crate) fn write_rna_read_gene_support_summary_json(
        &self,
        summary: &RnaReadGeneSupportSummary,
        path: &str,
    ) -> Result<(), EngineError> {
        let text = serde_json::to_string_pretty(summary).map_err(|e| EngineError {
            code: ErrorCode::Internal,
            message: format!(
                "Could not serialize RNA-read gene-support summary '{}': {e}",
                summary.report_id
            ),

            cause_chain: vec![],
        })?;
        std::fs::write(path, text).map_err(|e| EngineError {
            code: ErrorCode::Io,
            message: format!("Could not write RNA-read gene-support summary to '{path}': {e}"),

            cause_chain: vec![],
        })
    }

    pub(crate) fn write_rna_read_gene_support_audit_json(
        &self,
        audit: &RnaReadGeneSupportAudit,
        path: &str,
    ) -> Result<(), EngineError> {
        let text = serde_json::to_string_pretty(audit).map_err(|e| EngineError {
            code: ErrorCode::Internal,
            message: format!(
                "Could not serialize RNA-read gene-support audit '{}': {e}",
                audit.report_id
            ),

            cause_chain: vec![],
        })?;
        std::fs::write(path, text).map_err(|e| EngineError {
            code: ErrorCode::Io,
            message: format!("Could not write RNA-read gene-support audit to '{path}': {e}"),

            cause_chain: vec![],
        })
    }

    fn build_rna_read_target_quality_comparison_entry(
        &self,
        report: &RnaReadInterpretationReport,
        summary: RnaReadGeneSupportSummary,
        complete_rule: RnaReadGeneSupportCompleteRule,
    ) -> RnaReadTargetQualityComparisonEntry {
        let target_label = if summary.matched_gene_ids.is_empty() {
            if summary.requested_gene_ids.is_empty() {
                "target".to_string()
            } else {
                summary.requested_gene_ids.join("+")
            }
        } else {
            summary.matched_gene_ids.join("+")
        };
        let entry_id = format!(
            "{}|genes={}|complete={}|src={}|gentle={}|profile={}|scope={}|origin={}|mode={}",
            report.report_id,
            summary.requested_gene_ids.join(","),
            complete_rule.as_str(),
            summary.source_report_generated_at_unix_ms,
            crate::about::GENTLE_PACKAGE_VERSION,
            report.profile.as_str(),
            report.scope.as_str(),
            report.origin_mode.as_str(),
            report.report_mode.as_str(),
        );
        let comparison_label = format!(
            "{} | {} | {} | {}",
            target_label,
            report.report_id,
            crate::about::GENTLE_PACKAGE_VERSION,
            complete_rule.as_str()
        );
        RnaReadTargetQualityComparisonEntry {
            entry_id,
            comparison_label,
            gentle_version: crate::about::GENTLE_PACKAGE_VERSION.to_string(),
            report_id: report.report_id.clone(),
            seq_id: report.seq_id.clone(),
            report_generated_at_unix_ms: report.generated_at_unix_ms,
            report_op_id: report.op_id.clone(),
            report_run_id: report.run_id.clone(),
            requested_gene_ids: summary.requested_gene_ids.clone(),
            matched_gene_ids: summary.matched_gene_ids.clone(),
            missing_gene_ids: summary.missing_gene_ids.clone(),
            report_target_gene_ids: report.target_gene_ids.clone(),
            complete_rule,
            profile: report.profile,
            scope: report.scope,
            origin_mode: report.origin_mode,
            report_mode: report.report_mode,
            seed_filter: report.seed_filter.clone(),
            align_config: report.align_config.clone(),
            all_read_lengths: Self::build_rna_read_length_distribution_summary(
                &report.read_length_counts_all,
            ),
            summary,
        }
    }

    fn build_legacy_rna_read_target_quality_entry_from_summary(
        summary: RnaReadGeneSupportSummary,
    ) -> RnaReadTargetQualityComparisonEntry {
        let target_label = if summary.matched_gene_ids.is_empty() {
            if summary.requested_gene_ids.is_empty() {
                "legacy-target".to_string()
            } else {
                summary.requested_gene_ids.join("+")
            }
        } else {
            summary.matched_gene_ids.join("+")
        };
        let entry_id = format!(
            "{}|genes={}|complete={}|src={}|gentle=legacy_import",
            summary.report_id,
            summary.requested_gene_ids.join(","),
            summary.complete_rule.as_str(),
            summary.source_report_generated_at_unix_ms,
        );
        RnaReadTargetQualityComparisonEntry {
            entry_id,
            comparison_label: format!("{target_label} | {} | legacy import", summary.report_id),
            gentle_version: "legacy_import".to_string(),
            report_id: summary.report_id.clone(),
            seq_id: summary.seq_id.clone(),
            report_generated_at_unix_ms: summary.source_report_generated_at_unix_ms,
            report_op_id: summary.source_report_op_id.clone(),
            report_run_id: summary.source_report_run_id.clone(),
            requested_gene_ids: summary.requested_gene_ids.clone(),
            matched_gene_ids: summary.matched_gene_ids.clone(),
            missing_gene_ids: summary.missing_gene_ids.clone(),
            report_target_gene_ids: vec![],
            complete_rule: summary.complete_rule,
            profile: RnaReadInterpretationProfile::default(),
            scope: SplicingScopePreset::default(),
            origin_mode: RnaReadOriginMode::default(),
            report_mode: RnaReadReportMode::default(),
            seed_filter: RnaReadSeedFilterConfig::default(),
            align_config: RnaReadAlignConfig::default(),
            all_read_lengths: summary.evaluated_read_lengths.clone(),
            summary,
        }
    }

    fn read_rna_read_target_quality_bundle_or_legacy(
        path: &str,
    ) -> Result<Option<RnaReadTargetQualityComparisonBundle>, EngineError> {
        let path = path.trim();
        if path.is_empty() {
            return Ok(None);
        }
        if !Path::new(path).exists() {
            return Ok(None);
        }
        let text = std::fs::read_to_string(path).map_err(|e| EngineError {
            code: ErrorCode::Io,
            message: format!("Could not read RNA-read target-quality bundle '{path}': {e}"),

            cause_chain: vec![],
        })?;
        if text.trim().is_empty() {
            return Ok(None);
        }
        if let Ok(bundle) = serde_json::from_str::<RnaReadTargetQualityComparisonBundle>(&text) {
            return Ok(Some(bundle));
        }
        if let Ok(summary) = serde_json::from_str::<RnaReadGeneSupportSummary>(&text) {
            return Ok(Some(RnaReadTargetQualityComparisonBundle {
                schema: RNA_READ_TARGET_QUALITY_COMPARISON_BUNDLE_SCHEMA.to_string(),
                generated_at_unix_ms: Self::now_unix_ms(),
                entries: vec![
                    Self::build_legacy_rna_read_target_quality_entry_from_summary(summary),
                ],
            }));
        }
        Err(EngineError {
            code: ErrorCode::InvalidInput,
            message: format!(
                "Existing file '{path}' is neither a RNA-read target-quality comparison bundle nor a legacy gene-support summary JSON"
            ),

            cause_chain: vec![],
        })
    }

    fn merge_rna_read_target_quality_entry(
        mut bundle: RnaReadTargetQualityComparisonBundle,
        entry: RnaReadTargetQualityComparisonEntry,
    ) -> (RnaReadTargetQualityComparisonBundle, bool, bool) {
        let bundle_had_entries = !bundle.entries.is_empty();
        let mut reused_existing_entry_slot = false;
        if let Some(existing) = bundle
            .entries
            .iter_mut()
            .find(|candidate| candidate.entry_id == entry.entry_id)
        {
            *existing = entry;
            reused_existing_entry_slot = true;
        } else {
            bundle.entries.push(entry);
        }
        bundle.schema = RNA_READ_TARGET_QUALITY_COMPARISON_BUNDLE_SCHEMA.to_string();
        bundle.generated_at_unix_ms = Self::now_unix_ms();
        bundle.entries.sort_by(|left, right| {
            left.comparison_label
                .to_ascii_lowercase()
                .cmp(&right.comparison_label.to_ascii_lowercase())
                .then(
                    left.report_generated_at_unix_ms
                        .cmp(&right.report_generated_at_unix_ms),
                )
                .then(left.entry_id.cmp(&right.entry_id))
        });
        (
            bundle,
            bundle_had_entries && !reused_existing_entry_slot,
            reused_existing_entry_slot,
        )
    }

    fn write_rna_read_target_quality_bundle_json(
        &self,
        bundle: &RnaReadTargetQualityComparisonBundle,
        path: &str,
    ) -> Result<(), EngineError> {
        let text = serde_json::to_string_pretty(bundle).map_err(|e| EngineError {
            code: ErrorCode::Internal,
            message: format!(
                "Could not serialize RNA-read target-quality comparison bundle for '{path}': {e}"
            ),

            cause_chain: vec![],
        })?;
        std::fs::write(path, text).map_err(|e| EngineError {
            code: ErrorCode::Io,
            message: format!(
                "Could not write RNA-read target-quality comparison bundle to '{path}': {e}"
            ),

            cause_chain: vec![],
        })
    }

    fn rna_read_target_quality_svg_sidecar_path(svg_path: &str) -> String {
        format!("{svg_path}.bundle.json")
    }

    fn rna_read_target_quality_fallback_svg_path(requested_path: &str) -> String {
        let path = Path::new(requested_path);
        let parent = path.parent().unwrap_or_else(|| Path::new(""));
        let stem = path
            .file_stem()
            .map(|value| value.to_string_lossy().to_string())
            .filter(|value| !value.is_empty())
            .unwrap_or_else(|| "rna_target_quality".to_string());
        let extension = path
            .extension()
            .map(|value| value.to_string_lossy().to_string());
        let file_name = if let Some(ext) = extension.as_deref() {
            format!("{stem}_compare.{ext}")
        } else {
            format!("{stem}_compare")
        };
        parent.join(file_name).display().to_string()
    }

    fn svg_escape_text(raw: &str) -> String {
        raw.replace('&', "&amp;")
            .replace('<', "&lt;")
            .replace('>', "&gt;")
            .replace('\"', "&quot;")
    }

    fn rebin_counts(counts: &[u64], max_bins: usize) -> Vec<u64> {
        if counts.is_empty() || max_bins == 0 || counts.len() <= max_bins {
            return counts.to_vec();
        }
        let chunk = counts.len().div_ceil(max_bins);
        counts
            .chunks(chunk.max(1))
            .map(|group| group.iter().copied().sum::<u64>())
            .collect::<Vec<_>>()
    }

    fn render_rna_read_target_quality_histogram_panel_svg(
        out: &mut String,
        x: f32,
        y: f32,
        width: f32,
        height: f32,
        title: &str,
        x_axis_label: &str,
        counts: &[u64],
        color: &str,
    ) {
        let _ = write!(
            out,
            "<text x=\"{:.1}\" y=\"{:.1}\" font-size=\"11\" font-family=\"Helvetica,Arial,sans-serif\" fill=\"#0f172a\">{}</text>",
            x,
            y - 6.0,
            Self::svg_escape_text(title)
        );
        let _ = write!(
            out,
            "<rect x=\"{:.1}\" y=\"{:.1}\" width=\"{:.1}\" height=\"{:.1}\" fill=\"#ffffff\" stroke=\"#cbd5e1\" stroke-width=\"1\" />",
            x, y, width, height
        );
        Self::render_rna_read_target_quality_panel_axes_svg(
            out,
            x,
            y,
            width,
            height,
            x_axis_label,
            "relative read count",
            "max",
            "0",
        );
        if counts.is_empty() {
            return;
        }
        let counts = Self::rebin_counts(counts, 24);
        let max_count = counts.iter().copied().max().unwrap_or(0) as f32;
        if max_count <= 0.0 {
            return;
        }
        let bar_w = width / counts.len().max(1) as f32;
        for (idx, count) in counts.iter().enumerate() {
            if *count == 0 {
                continue;
            }
            let bar_h = (*count as f32 / max_count) * (height - 8.0).max(1.0);
            let bx = x + idx as f32 * bar_w + 0.5;
            let by = y + height - bar_h - 1.5;
            let bw = (bar_w - 1.0).max(0.8);
            let _ = write!(
                out,
                "<rect x=\"{:.1}\" y=\"{:.1}\" width=\"{:.1}\" height=\"{:.1}\" fill=\"{}\" opacity=\"0.90\" />",
                bx, by, bw, bar_h, color
            );
        }
    }

    fn render_rna_read_target_share_panel_svg(
        out: &mut String,
        x: f32,
        y: f32,
        width: f32,
        height: f32,
        title: &str,
        total_counts: &[u64],
        target_counts: &[u64],
        color: &str,
    ) {
        let _ = write!(
            out,
            "<text x=\"{:.1}\" y=\"{:.1}\" font-size=\"11\" font-family=\"Helvetica,Arial,sans-serif\" fill=\"#0f172a\">{}</text>",
            x,
            y - 6.0,
            Self::svg_escape_text(title)
        );
        let _ = write!(
            out,
            "<rect x=\"{:.1}\" y=\"{:.1}\" width=\"{:.1}\" height=\"{:.1}\" fill=\"#ffffff\" stroke=\"#cbd5e1\" stroke-width=\"1\" />",
            x, y, width, height
        );
        Self::render_rna_read_target_quality_panel_axes_svg(
            out,
            x,
            y,
            width,
            height,
            "read length bins (bp)",
            "target-positive share",
            "100%",
            "0%",
        );
        if total_counts.is_empty() {
            return;
        }
        let bins = Self::auto_bin_read_length_counts(total_counts, 24);
        if bins.is_empty() {
            return;
        }
        let bar_w = width / bins.len().max(1) as f32;
        for (idx, (start, end, total)) in bins.iter().enumerate() {
            if *total == 0 {
                continue;
            }
            let target = target_counts
                .iter()
                .enumerate()
                .skip(*start)
                .take(end.saturating_sub(*start).saturating_add(1))
                .map(|(_, count)| *count)
                .sum::<u64>();
            let share = target as f32 / (*total).max(1) as f32;
            let bar_h = share * (height - 8.0).max(1.0);
            let bx = x + idx as f32 * bar_w + 0.5;
            let by = y + height - bar_h - 1.5;
            let bw = (bar_w - 1.0).max(0.8);
            let _ = write!(
                out,
                "<rect x=\"{:.1}\" y=\"{:.1}\" width=\"{:.1}\" height=\"{:.1}\" fill=\"{}\" opacity=\"0.90\" />",
                bx, by, bw, bar_h, color
            );
        }
    }

    fn render_rna_read_target_quality_panel_axes_svg(
        out: &mut String,
        x: f32,
        y: f32,
        width: f32,
        height: f32,
        x_axis_label: &str,
        y_axis_label: &str,
        y_top_label: &str,
        y_bottom_label: &str,
    ) {
        let axis_color = "#64748b";
        let label_color = "#475569";
        let _ = write!(
            out,
            "<line x1=\"{:.1}\" y1=\"{:.1}\" x2=\"{:.1}\" y2=\"{:.1}\" stroke=\"{}\" stroke-width=\"0.8\" />",
            x + 0.5,
            y + height - 1.5,
            x + width - 0.5,
            y + height - 1.5,
            axis_color
        );
        let _ = write!(
            out,
            "<line x1=\"{:.1}\" y1=\"{:.1}\" x2=\"{:.1}\" y2=\"{:.1}\" stroke=\"{}\" stroke-width=\"0.8\" />",
            x + 0.5,
            y + 0.5,
            x + 0.5,
            y + height - 1.5,
            axis_color
        );
        let _ = write!(
            out,
            "<text x=\"{:.1}\" y=\"{:.1}\" font-size=\"8\" font-family=\"Helvetica,Arial,sans-serif\" fill=\"{}\">{}</text>",
            x + 4.0,
            y + 10.0,
            label_color,
            Self::svg_escape_text(y_top_label)
        );
        let _ = write!(
            out,
            "<text x=\"{:.1}\" y=\"{:.1}\" font-size=\"8\" font-family=\"Helvetica,Arial,sans-serif\" fill=\"{}\">{}</text>",
            x + 4.0,
            y + height - 4.0,
            label_color,
            Self::svg_escape_text(y_bottom_label)
        );
        let _ = write!(
            out,
            "<text x=\"{:.1}\" y=\"{:.1}\" font-size=\"8\" font-family=\"Helvetica,Arial,sans-serif\" fill=\"{}\">y-axis: {}</text>",
            x + 28.0,
            y + 10.0,
            label_color,
            Self::svg_escape_text(y_axis_label)
        );
        let _ = write!(
            out,
            "<text x=\"{:.1}\" y=\"{:.1}\" font-size=\"9\" font-family=\"Helvetica,Arial,sans-serif\" fill=\"{}\">x-axis: {}</text>",
            x + 4.0,
            y + height + 13.0,
            label_color,
            Self::svg_escape_text(x_axis_label)
        );
    }

    fn render_rna_read_target_quality_comparison_svg_text(
        bundle: &RnaReadTargetQualityComparisonBundle,
    ) -> String {
        let entry_count = bundle.entries.len().max(1);
        let margin = 18.0f32;
        let panel_w = 180.0f32;
        let panel_h = 82.0f32;
        let entry_h = 184.0f32;
        let total_w = margin * 2.0 + panel_w * 4.0 + 16.0 * 3.0;
        let total_h = margin * 2.0 + entry_h * entry_count as f32;
        let mut svg = String::new();
        let _ = write!(
            svg,
            "<svg xmlns=\"http://www.w3.org/2000/svg\" width=\"{:.0}\" height=\"{:.0}\" viewBox=\"0 0 {:.0} {:.0}\">",
            total_w, total_h, total_w, total_h
        );
        let _ = write!(
            svg,
            "<rect width=\"100%\" height=\"100%\" fill=\"#f8fafc\"/><text x=\"{:.1}\" y=\"{:.1}\" font-size=\"16\" font-weight=\"700\" font-family=\"Helvetica,Arial,sans-serif\" fill=\"#0f172a\">RNA-read target quality comparison</text>",
            margin,
            margin + 2.0
        );
        for (entry_idx, entry) in bundle.entries.iter().enumerate() {
            let top = margin + 24.0 + entry_idx as f32 * entry_h;
            let target_label = if entry.matched_gene_ids.is_empty() {
                if entry.requested_gene_ids.is_empty() {
                    "target".to_string()
                } else {
                    entry.requested_gene_ids.join(", ")
                }
            } else {
                entry.matched_gene_ids.join(", ")
            };
            let subtitle = format!(
                "{} | report={} | seq={} | version={} | complete_rule={} | profile={}/{}",
                target_label,
                entry.report_id,
                entry.seq_id,
                entry.gentle_version,
                entry.complete_rule.as_str(),
                entry.profile.as_str(),
                entry.scope.as_str()
            );
            let stat_line = format!(
                "all n={} mean={:.1} bp; target n={} mean={:.1} bp; fragment mean={:.1} bp; target/read median={:.1}%",
                entry.all_read_lengths.sample_count,
                entry.all_read_lengths.mean_length_bp,
                entry.summary.accepted_target_read_lengths.sample_count,
                entry.summary.accepted_target_read_lengths.mean_length_bp,
                entry
                    .summary
                    .accepted_target_fragment_lengths
                    .mean_length_bp,
                entry.summary.accepted_target_query_coverage.median_fraction * 100.0
            );
            let _ = write!(
                svg,
                "<text x=\"{:.1}\" y=\"{:.1}\" font-size=\"13\" font-weight=\"700\" font-family=\"Helvetica,Arial,sans-serif\" fill=\"#0f172a\">{}</text>",
                margin,
                top,
                Self::svg_escape_text(&entry.comparison_label)
            );
            let _ = write!(
                svg,
                "<text x=\"{:.1}\" y=\"{:.1}\" font-size=\"10\" font-family=\"Helvetica,Arial,sans-serif\" fill=\"#334155\">{}</text>",
                margin,
                top + 14.0,
                Self::svg_escape_text(&subtitle)
            );
            let _ = write!(
                svg,
                "<text x=\"{:.1}\" y=\"{:.1}\" font-size=\"10\" font-family=\"Helvetica,Arial,sans-serif\" fill=\"#475569\">{}</text>",
                margin,
                top + 27.0,
                Self::svg_escape_text(&stat_line)
            );
            let panel_y = top + 42.0;
            let panel1_x = margin;
            let panel2_x = panel1_x + panel_w + 16.0;
            let panel3_x = panel2_x + panel_w + 16.0;
            let panel4_x = panel3_x + panel_w + 16.0;
            Self::render_rna_read_target_quality_histogram_panel_svg(
                &mut svg,
                panel1_x,
                panel_y,
                panel_w,
                panel_h,
                "All read lengths",
                "read length bins (bp)",
                &entry.all_read_lengths.length_counts,
                "#94a3b8",
            );
            Self::render_rna_read_target_share_panel_svg(
                &mut svg,
                panel2_x,
                panel_y,
                panel_w,
                panel_h,
                "Target-positive share",
                &entry.all_read_lengths.length_counts,
                &entry.summary.accepted_target_read_lengths.length_counts,
                "#059669",
            );
            Self::render_rna_read_target_quality_histogram_panel_svg(
                &mut svg,
                panel3_x,
                panel_y,
                panel_w,
                panel_h,
                "Target fragment lengths",
                "target fragment length bins (bp)",
                &entry.summary.accepted_target_fragment_lengths.length_counts,
                "#0d9488",
            );
            Self::render_rna_read_target_quality_histogram_panel_svg(
                &mut svg,
                panel4_x,
                panel_y,
                panel_w,
                panel_h,
                "Target/read coverage %",
                "target/read coverage (%)",
                &Self::rebin_counts(&entry.summary.accepted_target_query_coverage.bin_counts, 24),
                "#0284c7",
            );
        }
        svg.push_str("</svg>");
        svg
    }

    pub fn export_rna_read_target_quality(
        &self,
        report_id: &str,
        path: &str,
        gene_ids: &[String],
        complete_rule: RnaReadGeneSupportCompleteRule,
    ) -> Result<RnaReadTargetQualityExport, EngineError> {
        let path = path.trim();
        if path.is_empty() {
            return Err(EngineError {
                code: ErrorCode::InvalidInput,
                message: "RNA-read target-quality export requires non-empty path".to_string(),

                cause_chain: vec![],
            });
        }
        let report = self.get_rna_read_report(report_id)?;
        let summary =
            self.summarize_rna_read_gene_support(report_id, gene_ids, &[], complete_rule)?;
        let entry =
            self.build_rna_read_target_quality_comparison_entry(&report, summary, complete_rule);
        let requested_path = path.to_string();
        let extension = Path::new(path)
            .extension()
            .and_then(|ext| ext.to_str())
            .unwrap_or("svg")
            .to_ascii_lowercase();
        if extension == "json" {
            let existing = Self::read_rna_read_target_quality_bundle_or_legacy(path)?
                .unwrap_or_else(|| RnaReadTargetQualityComparisonBundle {
                    schema: RNA_READ_TARGET_QUALITY_COMPARISON_BUNDLE_SCHEMA.to_string(),
                    generated_at_unix_ms: Self::now_unix_ms(),
                    entries: vec![],
                });
            let (bundle, appended_to_existing_bundle, reused_existing_entry_slot) =
                Self::merge_rna_read_target_quality_entry(existing, entry);
            self.write_rna_read_target_quality_bundle_json(&bundle, path)?;
            return Ok(RnaReadTargetQualityExport {
                schema: RNA_READ_TARGET_QUALITY_EXPORT_SCHEMA.to_string(),
                requested_path,
                written_path: path.to_string(),
                bundle_path: None,
                format: "json".to_string(),
                report_id: report.report_id,
                requested_gene_ids: gene_ids.to_vec(),
                complete_rule,
                entry_count: bundle.entries.len(),
                appended_to_existing_bundle,
                reused_existing_entry_slot,
            });
        }

        let requested_svg_path = path.to_string();
        let requested_sidecar_path = Self::rna_read_target_quality_svg_sidecar_path(path);
        let mut written_svg_path = requested_svg_path.clone();
        let mut bundle_path = requested_sidecar_path.clone();
        let bundle_seed = if Path::new(&requested_sidecar_path).exists() {
            Self::read_rna_read_target_quality_bundle_or_legacy(&requested_sidecar_path)?
        } else if Path::new(path).exists() {
            written_svg_path = Self::rna_read_target_quality_fallback_svg_path(path);
            bundle_path = Self::rna_read_target_quality_svg_sidecar_path(&written_svg_path);
            Self::read_rna_read_target_quality_bundle_or_legacy(&bundle_path)?
        } else {
            None
        };
        let existing = bundle_seed.unwrap_or_else(|| RnaReadTargetQualityComparisonBundle {
            schema: RNA_READ_TARGET_QUALITY_COMPARISON_BUNDLE_SCHEMA.to_string(),
            generated_at_unix_ms: Self::now_unix_ms(),
            entries: vec![],
        });
        let (bundle, appended_to_existing_bundle, reused_existing_entry_slot) =
            Self::merge_rna_read_target_quality_entry(existing, entry);
        self.write_rna_read_target_quality_bundle_json(&bundle, &bundle_path)?;
        let svg = Self::render_rna_read_target_quality_comparison_svg_text(&bundle);
        std::fs::write(&written_svg_path, svg).map_err(|e| EngineError {
            code: ErrorCode::Io,
            message: format!(
                "Could not write RNA-read target-quality SVG to '{}': {e}",
                written_svg_path
            ),

            cause_chain: vec![],
        })?;
        Ok(RnaReadTargetQualityExport {
            schema: RNA_READ_TARGET_QUALITY_EXPORT_SCHEMA.to_string(),
            requested_path,
            written_path: written_svg_path,
            bundle_path: Some(bundle_path),
            format: "svg".to_string(),
            report_id: report.report_id,
            requested_gene_ids: gene_ids.to_vec(),
            complete_rule,
            entry_count: bundle.entries.len(),
            appended_to_existing_bundle,
            reused_existing_entry_slot,
        })
    }

    fn rna_read_gene_support_audit_matches_cohort_filter(
        status: RnaReadGeneSupportAuditStatus,
        cohort_filter: RnaReadGeneSupportAuditCohortFilter,
    ) -> bool {
        match cohort_filter {
            RnaReadGeneSupportAuditCohortFilter::All => true,
            RnaReadGeneSupportAuditCohortFilter::Accepted => matches!(
                status,
                RnaReadGeneSupportAuditStatus::AcceptedFragment
                    | RnaReadGeneSupportAuditStatus::AcceptedComplete
            ),
            RnaReadGeneSupportAuditCohortFilter::Fragment => {
                status == RnaReadGeneSupportAuditStatus::AcceptedFragment
            }
            RnaReadGeneSupportAuditCohortFilter::Complete => {
                status == RnaReadGeneSupportAuditStatus::AcceptedComplete
            }
            RnaReadGeneSupportAuditCohortFilter::Rejected => matches!(
                status,
                RnaReadGeneSupportAuditStatus::Unaligned
                    | RnaReadGeneSupportAuditStatus::AlignedOtherGene
            ),
        }
    }

    pub fn inspect_rna_read_gene_support(
        &self,
        report_id: &str,
        gene_ids: &[String],
        selected_record_indices: &[usize],
        complete_rule: RnaReadGeneSupportCompleteRule,
        cohort_filter: RnaReadGeneSupportAuditCohortFilter,
    ) -> Result<RnaReadGeneSupportAudit, EngineError> {
        let evaluation = self.evaluate_rna_read_gene_support(
            report_id,
            gene_ids,
            selected_record_indices,
            complete_rule,
        )?;
        let rows = evaluation
            .rows
            .into_iter()
            .filter(|evaluated| {
                Self::rna_read_gene_support_audit_matches_cohort_filter(
                    evaluated.row.status,
                    cohort_filter,
                )
            })
            .map(|evaluated| evaluated.row)
            .collect::<Vec<_>>();

        Ok(RnaReadGeneSupportAudit {
            schema: RNA_READ_GENE_SUPPORT_AUDIT_SCHEMA.to_string(),
            report_id: evaluation.prepared.report.report_id.clone(),
            seq_id: evaluation.prepared.report.seq_id.clone(),
            generated_at_unix_ms: 0,
            op_id: None,
            run_id: None,
            source_report_generated_at_unix_ms: evaluation.prepared.report.generated_at_unix_ms,
            source_report_op_id: evaluation.prepared.report.op_id.clone(),
            source_report_run_id: evaluation.prepared.report.run_id.clone(),
            requested_gene_ids: evaluation.prepared.requested_gene_ids.clone(),
            matched_gene_ids: evaluation.prepared.matched_gene_ids.clone(),
            missing_gene_ids: evaluation.prepared.missing_gene_ids.clone(),
            selected_record_indices: evaluation.prepared.selected_record_indices.clone(),
            complete_rule,
            cohort_filter,
            evaluated_row_count: evaluation.evaluated_row_count,
            row_count: rows.len(),
            accepted_target_record_indices: evaluation.accepted_target_record_indices.clone(),
            fragment_record_indices: evaluation.fragment_record_indices.clone(),
            complete_record_indices: evaluation.complete_record_indices.clone(),
            complete_strict_record_indices: evaluation.complete_strict_record_indices.clone(),
            complete_exact_record_indices: evaluation.complete_exact_record_indices.clone(),
            rows,
        })
    }

    fn build_rna_read_gene_support_summary_from_evaluation(
        evaluation: &RnaReadGeneSupportEvaluation,
        complete_rule: RnaReadGeneSupportCompleteRule,
    ) -> RnaReadGeneSupportSummary {
        let mut all_target = RnaReadGeneSupportAccumulator::default();
        let mut fragments = RnaReadGeneSupportAccumulator::default();
        let mut complete = RnaReadGeneSupportAccumulator::default();
        let mut evaluated_read_length_counts = vec![0u64; 1];
        let mut accepted_target_read_length_counts = vec![0u64; 1];
        let mut accepted_target_fragment_length_counts = vec![0u64; 1];
        let mut accepted_target_query_coverage_bins =
            vec![0u64; RNA_READ_TARGET_QUERY_COVERAGE_BIN_COUNT];
        let mut accepted_target_query_coverage_sum = 0.0f64;
        let hits_by_record_index = evaluation
            .prepared
            .report
            .hits
            .iter()
            .map(|hit| (hit.record_index, hit))
            .collect::<HashMap<_, _>>();

        for evaluated in &evaluation.rows {
            if let Some(hit) = hits_by_record_index.get(&evaluated.row.record_index) {
                Self::update_read_length_counts(
                    &mut evaluated_read_length_counts,
                    hit.read_length_bp,
                );
            }
            let Some(gene_id) = evaluated.gene_id.as_deref() else {
                continue;
            };
            let direct_transitions = evaluated
                .row
                .direct_transition_pairs
                .iter()
                .map(|pair| (pair.from_exon_ordinal, pair.to_exon_ordinal))
                .collect::<Vec<_>>();
            match evaluated.row.status {
                RnaReadGeneSupportAuditStatus::AcceptedFragment => {
                    if let Some(hit) = hits_by_record_index.get(&evaluated.row.record_index) {
                        Self::update_read_length_counts(
                            &mut accepted_target_read_length_counts,
                            hit.read_length_bp,
                        );
                        if let Some(mapping) = hit.best_mapping.as_ref() {
                            let fragment_length_bp = mapping
                                .query_end_0based_exclusive
                                .saturating_sub(mapping.query_start_0based)
                                .min(hit.read_length_bp);
                            Self::update_read_length_counts(
                                &mut accepted_target_fragment_length_counts,
                                fragment_length_bp,
                            );
                            Self::update_fraction_bin_counts(
                                &mut accepted_target_query_coverage_bins,
                                mapping.query_coverage_fraction,
                            );
                            accepted_target_query_coverage_sum +=
                                mapping.query_coverage_fraction.clamp(0.0, 1.0);
                        }
                    }
                    all_target.add_read(
                        gene_id,
                        &evaluated.row.mapped_exon_ordinals,
                        &direct_transitions,
                    );
                    fragments.add_read(
                        gene_id,
                        &evaluated.row.mapped_exon_ordinals,
                        &direct_transitions,
                    );
                }
                RnaReadGeneSupportAuditStatus::AcceptedComplete => {
                    if let Some(hit) = hits_by_record_index.get(&evaluated.row.record_index) {
                        Self::update_read_length_counts(
                            &mut accepted_target_read_length_counts,
                            hit.read_length_bp,
                        );
                        if let Some(mapping) = hit.best_mapping.as_ref() {
                            let fragment_length_bp = mapping
                                .query_end_0based_exclusive
                                .saturating_sub(mapping.query_start_0based)
                                .min(hit.read_length_bp);
                            Self::update_read_length_counts(
                                &mut accepted_target_fragment_length_counts,
                                fragment_length_bp,
                            );
                            Self::update_fraction_bin_counts(
                                &mut accepted_target_query_coverage_bins,
                                mapping.query_coverage_fraction,
                            );
                            accepted_target_query_coverage_sum +=
                                mapping.query_coverage_fraction.clamp(0.0, 1.0);
                        }
                    }
                    all_target.add_read(
                        gene_id,
                        &evaluated.row.mapped_exon_ordinals,
                        &direct_transitions,
                    );
                    complete.add_read(
                        gene_id,
                        &evaluated.row.mapped_exon_ordinals,
                        &direct_transitions,
                    );
                }
                _ => {}
            }
        }

        RnaReadGeneSupportSummary {
            schema: RNA_READ_GENE_SUPPORT_SUMMARY_SCHEMA.to_string(),
            report_id: evaluation.prepared.report.report_id.clone(),
            seq_id: evaluation.prepared.report.seq_id.clone(),
            generated_at_unix_ms: 0,
            op_id: None,
            run_id: None,
            source_report_generated_at_unix_ms: evaluation.prepared.report.generated_at_unix_ms,
            source_report_op_id: evaluation.prepared.report.op_id.clone(),
            source_report_run_id: evaluation.prepared.report.run_id.clone(),
            requested_gene_ids: evaluation.prepared.requested_gene_ids.clone(),
            matched_gene_ids: evaluation.prepared.matched_gene_ids.clone(),
            missing_gene_ids: evaluation.prepared.missing_gene_ids.clone(),
            selected_record_indices: evaluation.prepared.selected_record_indices.clone(),
            complete_rule,
            aligned_base_count: evaluation.aligned_base_count,
            accepted_target_count: evaluation.accepted_target_record_indices.len(),
            fragment_count: evaluation.fragment_record_indices.len(),
            complete_count: evaluation.complete_record_indices.len(),
            complete_strict_count: evaluation.complete_strict_record_indices.len(),
            complete_exact_count: evaluation.complete_exact_record_indices.len(),
            evaluated_read_lengths: Self::build_rna_read_length_distribution_summary(
                &evaluated_read_length_counts,
            ),
            accepted_target_read_lengths: Self::build_rna_read_length_distribution_summary(
                &accepted_target_read_length_counts,
            ),
            accepted_target_fragment_lengths: Self::build_rna_read_length_distribution_summary(
                &accepted_target_fragment_length_counts,
            ),
            accepted_target_query_coverage: Self::build_rna_read_fraction_distribution_summary(
                &accepted_target_query_coverage_bins,
                evaluation.accepted_target_record_indices.len(),
                accepted_target_query_coverage_sum,
            ),
            all_target: Self::build_rna_read_gene_support_cohort_summary(
                &all_target,
                &evaluation.prepared.contexts,
            ),
            fragments: Self::build_rna_read_gene_support_cohort_summary(
                &fragments,
                &evaluation.prepared.contexts,
            ),
            complete: Self::build_rna_read_gene_support_cohort_summary(
                &complete,
                &evaluation.prepared.contexts,
            ),
        }
    }

    pub fn summarize_rna_read_gene_support(
        &self,
        report_id: &str,
        gene_ids: &[String],
        selected_record_indices: &[usize],
        complete_rule: RnaReadGeneSupportCompleteRule,
    ) -> Result<RnaReadGeneSupportSummary, EngineError> {
        let evaluation = self.evaluate_rna_read_gene_support(
            report_id,
            gene_ids,
            selected_record_indices,
            complete_rule,
        )?;
        Ok(Self::build_rna_read_gene_support_summary_from_evaluation(
            &evaluation,
            complete_rule,
        ))
    }

    pub fn export_rna_read_hits_fasta(
        &self,
        report_id: &str,
        path: &str,
        selection: RnaReadHitSelection,
        selected_record_indices: &[usize],
        subset_spec: Option<&str>,
    ) -> Result<usize, EngineError> {
        let report = self.get_rna_read_report(report_id)?;
        let mut writer = BufWriter::new(File::create(path).map_err(|e| EngineError {
            code: ErrorCode::Io,
            message: format!("Could not create RNA-read FASTA output '{}': {e}", path),

            cause_chain: vec![],
        })?);
        let explicit_record_filter = selected_record_indices
            .iter()
            .copied()
            .collect::<HashSet<_>>();
        let mut written = 0usize;
        for hit in &report.hits {
            if !Self::include_rna_read_hit_by_selection_and_indices(
                hit,
                selection,
                &explicit_record_filter,
            ) {
                continue;
            }
            // Report payload keeps detailed mapping metrics while FASTA headers provide compact
            // human-readable context for quick triage.
            let mapping_header = if let Some(best) = &hit.best_mapping {
                format!(
                    "best={} mode={} strand={} target={}..{} identity={:.3} coverage={:.3}",
                    best.transcript_id,
                    best.alignment_mode.as_str(),
                    best.strand,
                    best.target_start_1based,
                    best.target_end_1based,
                    best.identity_fraction,
                    best.query_coverage_fraction
                )
            } else {
                "best=none".to_string()
            };
            let seed_gap_median = if hit.seed_transcript_gap_count == 0 {
                "na".to_string()
            } else {
                format!("{:.2}", hit.seed_median_transcript_gap)
            };
            let header = format!(
                "{} record_index={} byte_offset={} seed_hit_fraction={:.3} seed_gap_median={} seed_gap_count={} seed_chain_support={} seed_chain_frac={:.3} seed_chain_tx={} origin_class={} origin_conf={:.3} strand_conf={:.3} perfect={} rc_applied={} msa_eligible={} msa_reason={} exon_path_tx={} transcript_exon_path={} exon_path={} exon_transitions={}/{} subset_spec={} {}",
                hit.header_id,
                hit.record_index,
                hit.source_byte_offset,
                hit.seed_hit_fraction,
                seed_gap_median,
                hit.seed_transcript_gap_count,
                hit.seed_chain_support_kmers,
                hit.seed_chain_support_fraction,
                if hit.seed_chain_transcript_id.is_empty() {
                    "none"
                } else {
                    hit.seed_chain_transcript_id.as_str()
                },
                hit.origin_class.as_str(),
                hit.origin_confidence,
                hit.strand_confidence,
                hit.perfect_seed_match,
                hit.reverse_complement_applied,
                hit.msa_eligible,
                Self::sanitize_tsv_cell(&hit.msa_eligibility_reason),
                if hit.exon_path_transcript_id.is_empty() {
                    "none"
                } else {
                    hit.exon_path_transcript_id.as_str()
                },
                if hit.transcript_exon_path.is_empty() {
                    "none"
                } else {
                    hit.transcript_exon_path.as_str()
                },
                if hit.exon_path.is_empty() {
                    "none"
                } else {
                    hit.exon_path.as_str()
                },
                hit.exon_transitions_confirmed,
                hit.exon_transitions_total,
                Self::format_subset_spec_for_metadata(subset_spec),
                mapping_header
            );
            writeln!(writer, ">{header}").map_err(|e| EngineError {
                code: ErrorCode::Io,
                message: format!("Could not write FASTA header to '{}': {e}", path),

                cause_chain: vec![],
            })?;
            writeln!(writer, "{}", hit.sequence).map_err(|e| EngineError {
                code: ErrorCode::Io,
                message: format!("Could not write FASTA sequence to '{}': {e}", path),

                cause_chain: vec![],
            })?;
            written += 1;
        }
        writer.flush().map_err(|e| EngineError {
            code: ErrorCode::Io,
            message: format!("Could not flush FASTA output '{}': {e}", path),

            cause_chain: vec![],
        })?;
        Ok(written)
    }

    pub(super) fn include_rna_read_hit_by_selection(
        hit: &RnaReadInterpretationHit,
        selection: RnaReadHitSelection,
    ) -> bool {
        match selection {
            RnaReadHitSelection::All => true,
            RnaReadHitSelection::SeedPassed => hit.passed_seed_filter,
            RnaReadHitSelection::Aligned => hit.best_mapping.is_some(),
        }
    }

    fn collect_rna_read_alignment_phase_selected_indices(
        report: &RnaReadInterpretationReport,
        selection: RnaReadHitSelection,
        explicit_record_filter: &HashSet<usize>,
    ) -> (Vec<usize>, Option<String>) {
        let mut selected_indices = report
            .hits
            .iter()
            .enumerate()
            .filter_map(|(idx, hit)| {
                if !explicit_record_filter.is_empty() {
                    explicit_record_filter
                        .contains(&hit.record_index)
                        .then_some(idx)
                } else {
                    Self::include_rna_read_hit_by_selection(hit, selection).then_some(idx)
                }
            })
            .collect::<Vec<_>>();
        if !explicit_record_filter.is_empty()
            || !selected_indices.is_empty()
            || !matches!(selection, RnaReadHitSelection::SeedPassed)
        {
            return (selected_indices, None);
        }

        selected_indices = report
            .hits
            .iter()
            .enumerate()
            .filter_map(|(idx, hit)| {
                (hit.seed_hit_fraction >= report.seed_filter.min_seed_hit_fraction).then_some(idx)
            })
            .collect::<Vec<_>>();
        if !selected_indices.is_empty() {
            let fallback_count = selected_indices.len();
            return (
                selected_indices,
                Some(format!(
                    "alignment phase selection 'seed_passed' matched no retained hits; fell back to {} retained row(s) at or above raw min_hit={:.3} so phase-2 can score them",
                    fallback_count, report.seed_filter.min_seed_hit_fraction,
                )),
            );
        }

        if let Some((best_idx, best_hit)) = report.hits.iter().enumerate().max_by(|left, right| {
            Self::rna_read_phase1_score_rank(left.1).cmp(&Self::rna_read_phase1_score_rank(right.1))
        }) {
            return (
                vec![best_idx],
                Some(format!(
                    "alignment phase selection 'seed_passed' matched no retained hits above raw min_hit={:.3}; fell back to highest phase-1 score retained row #{} ({:.3}) so round 2 still yields a similarity check",
                    report.seed_filter.min_seed_hit_fraction,
                    best_hit.record_index + 1,
                    best_hit.seed_hit_fraction,
                )),
            );
        }

        (selected_indices, None)
    }

    fn include_rna_read_hit_by_selection_and_indices(
        hit: &RnaReadInterpretationHit,
        selection: RnaReadHitSelection,
        explicit_record_filter: &HashSet<usize>,
    ) -> bool {
        if !explicit_record_filter.is_empty() {
            explicit_record_filter.contains(&hit.record_index)
        } else {
            Self::include_rna_read_hit_by_selection(hit, selection)
        }
    }

    fn primary_phase1_transcript_id(hit: &RnaReadInterpretationHit) -> &str {
        if !hit.exon_path_transcript_id.trim().is_empty() {
            hit.exon_path_transcript_id.as_str()
        } else {
            hit.seed_chain_transcript_id.as_str()
        }
    }

    fn alignment_effect_for_hit(
        hit: &RnaReadInterpretationHit,
        mapping: &RnaReadMappingHit,
    ) -> RnaReadAlignmentEffect {
        let phase1_transcript_id = Self::primary_phase1_transcript_id(hit).trim();
        if phase1_transcript_id.is_empty() {
            RnaReadAlignmentEffect::AlignedWithoutPhase1Assignment
        } else if phase1_transcript_id == mapping.transcript_id.trim() {
            RnaReadAlignmentEffect::ConfirmedAssignment
        } else {
            RnaReadAlignmentEffect::ReassignedTranscript
        }
    }

    fn normalize_rna_read_alignment_inspection_subset_spec(
        subset_spec: Option<RnaReadAlignmentInspectionSubsetSpec>,
    ) -> RnaReadAlignmentInspectionSubsetSpec {
        let mut subset_spec = subset_spec.unwrap_or_default();
        if subset_spec.score_density_variant
            != RnaReadScoreDensityVariant::RetainedReplayCurrentControls
        {
            subset_spec.score_density_seed_filter_override = None;
        }
        subset_spec.search = subset_spec.search.trim().to_string();
        subset_spec.selected_record_indices.sort_unstable();
        subset_spec.selected_record_indices.dedup();
        if let Some(score_bin_index) = subset_spec.score_bin_index {
            subset_spec.score_bin_count = subset_spec.score_bin_count.max(1);
            subset_spec.score_bin_index =
                Some(score_bin_index.min(subset_spec.score_bin_count.saturating_sub(1)));
        } else {
            subset_spec.score_bin_count = 0;
        }
        subset_spec
    }

    fn rna_read_interpretation_hit_matches_score_bin(
        hit: &RnaReadInterpretationHit,
        score_density_variant: RnaReadScoreDensityVariant,
        score_density_seed_filter_override: Option<&RnaReadSeedFilterConfig>,
        score_bin_index: Option<usize>,
        score_bin_count: usize,
    ) -> bool {
        let Some(score_bin_index) = score_bin_index else {
            return true;
        };
        if !Self::rna_read_hit_matches_score_density_variant(
            hit,
            score_density_variant,
            score_density_seed_filter_override,
        ) {
            return false;
        }
        let score_bin_count = score_bin_count.max(1);
        let clamped = hit.seed_hit_fraction.clamp(0.0, 1.0);
        let scaled = (clamped * score_bin_count as f64).floor() as usize;
        scaled.min(score_bin_count.saturating_sub(1)) == score_bin_index
    }

    fn rna_read_alignment_effect_search_label(effect: RnaReadAlignmentEffect) -> &'static str {
        match effect {
            RnaReadAlignmentEffect::ConfirmedAssignment => "confirmed",
            RnaReadAlignmentEffect::ReassignedTranscript => "reassigned",
            RnaReadAlignmentEffect::AlignedWithoutPhase1Assignment => "aligned_without_phase1",
        }
    }

    fn rna_read_alignment_inspection_matches_filter(
        row: &RnaReadAlignmentInspectionRow,
        effect_filter: RnaReadAlignmentInspectionEffectFilter,
        selected_record_indices: &[usize],
    ) -> bool {
        match effect_filter {
            RnaReadAlignmentInspectionEffectFilter::AllAligned => true,
            RnaReadAlignmentInspectionEffectFilter::ConfirmedOnly => {
                row.alignment_effect == RnaReadAlignmentEffect::ConfirmedAssignment
            }
            RnaReadAlignmentInspectionEffectFilter::DisagreementOnly => {
                row.alignment_effect != RnaReadAlignmentEffect::ConfirmedAssignment
            }
            RnaReadAlignmentInspectionEffectFilter::ReassignedOnly => {
                row.alignment_effect == RnaReadAlignmentEffect::ReassignedTranscript
            }
            RnaReadAlignmentInspectionEffectFilter::NoPhase1Only => {
                row.alignment_effect == RnaReadAlignmentEffect::AlignedWithoutPhase1Assignment
            }
            RnaReadAlignmentInspectionEffectFilter::SelectedOnly => selected_record_indices
                .binary_search(&row.record_index)
                .is_ok(),
        }
    }

    fn rna_read_alignment_inspection_matches_search(
        row: &RnaReadAlignmentInspectionRow,
        search: &str,
    ) -> bool {
        let needle = search.trim().to_ascii_lowercase();
        if needle.is_empty() {
            return true;
        }
        let effect_label = Self::rna_read_alignment_effect_search_label(row.alignment_effect);
        let effect_schema = row.alignment_effect.as_str();
        let record_index_label = format!("#{}", row.record_index + 1);
        let rank_label = row.rank.to_string();
        [
            row.header_id.as_str(),
            row.phase1_primary_transcript_id.as_str(),
            row.seed_chain_transcript_id.as_str(),
            row.exon_path_transcript_id.as_str(),
            row.transcript_exon_path.as_str(),
            row.exon_path.as_str(),
            row.transcript_id.as_str(),
            row.transcript_label.as_str(),
            row.strand.as_str(),
            row.selected_strand.as_str(),
            row.origin_class.as_str(),
            effect_label,
            effect_schema,
            record_index_label.as_str(),
            rank_label.as_str(),
        ]
        .iter()
        .any(|field| field.to_ascii_lowercase().contains(&needle))
    }

    fn compare_rna_read_alignment_inspection_rows(
        left: &RnaReadAlignmentInspectionRow,
        right: &RnaReadAlignmentInspectionRow,
        sort_key: RnaReadAlignmentInspectionSortKey,
    ) -> Ordering {
        match sort_key {
            RnaReadAlignmentInspectionSortKey::Rank => left
                .rank
                .cmp(&right.rank)
                .then_with(|| left.record_index.cmp(&right.record_index)),
            RnaReadAlignmentInspectionSortKey::Identity => right
                .identity_fraction
                .partial_cmp(&left.identity_fraction)
                .unwrap_or(Ordering::Equal)
                .then_with(|| {
                    right
                        .query_coverage_fraction
                        .partial_cmp(&left.query_coverage_fraction)
                        .unwrap_or(Ordering::Equal)
                })
                .then_with(|| right.score.cmp(&left.score))
                .then_with(|| left.rank.cmp(&right.rank)),
            RnaReadAlignmentInspectionSortKey::Coverage => right
                .query_coverage_fraction
                .partial_cmp(&left.query_coverage_fraction)
                .unwrap_or(Ordering::Equal)
                .then_with(|| {
                    right
                        .identity_fraction
                        .partial_cmp(&left.identity_fraction)
                        .unwrap_or(Ordering::Equal)
                })
                .then_with(|| right.score.cmp(&left.score))
                .then_with(|| left.rank.cmp(&right.rank)),
            RnaReadAlignmentInspectionSortKey::Score => right
                .score
                .cmp(&left.score)
                .then_with(|| {
                    right
                        .identity_fraction
                        .partial_cmp(&left.identity_fraction)
                        .unwrap_or(Ordering::Equal)
                })
                .then_with(|| {
                    right
                        .query_coverage_fraction
                        .partial_cmp(&left.query_coverage_fraction)
                        .unwrap_or(Ordering::Equal)
                })
                .then_with(|| left.rank.cmp(&right.rank)),
        }
    }

    fn longest_internal_homopolymer_run(sequence: &str, base: u8, end_margin_bp: usize) -> usize {
        let normalized = sequence
            .as_bytes()
            .iter()
            .map(|raw| Self::normalize_nucleotide_base(*raw))
            .collect::<Vec<_>>();
        let len = normalized.len();
        if len == 0 {
            return 0;
        }
        let margin = end_margin_bp.min(len / 2);
        let mut best = 0usize;
        let mut current = 0usize;
        for (idx, current_base) in normalized.iter().copied().enumerate() {
            if current_base == base {
                current = current.saturating_add(1);
                let start = idx.saturating_add(1).saturating_sub(current);
                let end_exclusive = idx.saturating_add(1);
                if start >= margin && end_exclusive <= len.saturating_sub(margin) {
                    best = best.max(current);
                }
            } else {
                current = 0;
            }
        }
        best
    }

    fn query_interval_overlap_fraction(
        left_start: usize,
        left_end_exclusive: usize,
        right_start: usize,
        right_end_exclusive: usize,
    ) -> f64 {
        let left_len = left_end_exclusive.saturating_sub(left_start);
        let right_len = right_end_exclusive.saturating_sub(right_start);
        let denom = left_len.min(right_len);
        if denom == 0 {
            return 0.0;
        }
        let overlap_start = left_start.max(right_start);
        let overlap_end = left_end_exclusive.min(right_end_exclusive);
        let overlap_len = overlap_end.saturating_sub(overlap_start);
        overlap_len as f64 / denom as f64
    }

    fn normalize_rna_read_adapter_header(raw: &str) -> (String, bool) {
        let mut parts = raw.split_whitespace();
        let label = parts
            .next()
            .map(str::trim)
            .filter(|value| !value.is_empty())
            .unwrap_or("adapter")
            .to_string();
        let mut internal_scan = true;
        for token in parts {
            let Some((key, value)) = token.split_once('=') else {
                continue;
            };
            if key.eq_ignore_ascii_case("internal_scan")
                && matches!(
                    value,
                    "false" | "False" | "FALSE" | "0" | "no" | "No" | "NO"
                )
            {
                internal_scan = false;
            }
        }
        (label, internal_scan)
    }

    fn strip_rna_read_concatemer_header_metadata_value(raw: &str) -> String {
        raw.trim_matches(|c: char| {
            c.is_ascii_whitespace() || matches!(c, '"' | '\'' | ',' | ';' | '[' | ']')
        })
        .to_string()
    }

    fn parse_rna_read_concatemer_header_metadata(header: &str) -> HashMap<String, String> {
        let mut out = HashMap::<String, String>::new();
        for raw in header.split_whitespace() {
            let token = raw.trim_matches(|c: char| matches!(c, ',' | ';' | '[' | ']'));
            let (key, value) = token
                .split_once('=')
                .or_else(|| token.split_once(':'))
                .unwrap_or(("", ""));
            if key.is_empty() {
                continue;
            }
            let value = Self::strip_rna_read_concatemer_header_metadata_value(value);
            if value.is_empty() {
                continue;
            }
            out.insert(key.to_ascii_lowercase(), value);
        }
        out
    }

    fn rna_read_concatemer_header_metadata_value<'a>(
        metadata: &'a HashMap<String, String>,
        keys: &[&str],
    ) -> Option<&'a str> {
        keys.iter()
            .find_map(|key| metadata.get(&key.to_ascii_lowercase()))
            .map(String::as_str)
    }

    fn infer_rna_read_concatemer_header_parenthesized_gene_symbol(header: &str) -> Option<String> {
        let start = header.find('(')?;
        let rest = &header[start + 1..];
        let end = rest.find(')')?;
        let candidate = rest[..end].trim();
        if candidate.is_empty()
            || candidate.len() > 32
            || candidate.contains(char::is_whitespace)
            || !candidate
                .chars()
                .all(|ch| ch.is_ascii_alphanumeric() || matches!(ch, '_' | '-' | '.'))
        {
            return None;
        }
        Some(candidate.to_string())
    }

    fn infer_rna_read_concatemer_external_catalog_identity(
        record: &ParsedFastaReadRecord,
    ) -> (String, String, String) {
        let metadata = Self::parse_rna_read_concatemer_header_metadata(&record.header_text);
        let transcript_id = Self::rna_read_concatemer_header_metadata_value(
            &metadata,
            &[
                "transcript",
                "transcript_id",
                "mrna",
                "rna",
                "refseq",
                "accession",
                "id",
            ],
        )
        .filter(|value| !value.trim().is_empty())
        .map(str::to_string)
        .unwrap_or_else(|| record.header_id.clone());
        let transcript_label = Self::rna_read_concatemer_header_metadata_value(
            &metadata,
            &[
                "transcript_name",
                "transcript_symbol",
                "label",
                "name",
                "gene_symbol",
                "gene",
            ],
        )
        .filter(|value| !value.trim().is_empty())
        .map(str::to_string)
        .unwrap_or_else(|| transcript_id.clone());
        let gene_id = Self::rna_read_concatemer_header_metadata_value(
            &metadata,
            &[
                "gene_symbol",
                "gene",
                "gene_id",
                "gene_name",
                "symbol",
                "locus",
            ],
        )
        .filter(|value| !value.trim().is_empty())
        .map(str::to_string)
        .or_else(|| {
            Self::infer_rna_read_concatemer_header_parenthesized_gene_symbol(&record.header_text)
        })
        .unwrap_or_else(|| transcript_label.clone());
        (transcript_id, transcript_label, gene_id)
    }

    fn make_rna_read_concatemer_catalog_template(
        transcript_feature_id: usize,
        transcript_id: String,
        transcript_label: String,
        gene_id: String,
        sequence: Vec<u8>,
        strand: String,
        kmer_len: usize,
    ) -> (SplicingTranscriptTemplate, String) {
        let mut kmer_positions = HashMap::<u32, Vec<usize>>::new();
        if kmer_len > 0 && sequence.len() >= kmer_len {
            for start in 0..=sequence.len() - kmer_len {
                let window = &sequence[start..start + kmer_len];
                let Some(bits) = Self::encode_kmer_bits(window) else {
                    continue;
                };
                kmer_positions.entry(bits).or_default().push(start);
            }
        }
        (
            SplicingTranscriptTemplate {
                transcript_feature_id,
                transcript_id,
                transcript_label,
                strand,
                sequence,
                genomic_positions_1based: Vec::new(),
                transcript_local_exon_ordinals: Vec::new(),
                kmer_positions,
            },
            gene_id,
        )
    }

    fn load_external_rna_read_concatemer_templates(
        path: &str,
        kmer_len: usize,
        next_feature_id_start: usize,
        warnings: &mut Vec<String>,
    ) -> Result<
        (
            Vec<SplicingTranscriptTemplate>,
            HashMap<usize, String>,
            HashMap<String, String>,
        ),
        EngineError,
    > {
        let mut templates = Vec::<SplicingTranscriptTemplate>::new();
        let mut transcript_gene_lookup = HashMap::<usize, String>::new();
        let mut transcript_gene_lookup_by_id = HashMap::<String, String>::new();
        let mut seen_transcript_ids = HashSet::<String>::new();
        let mut next_feature_id = next_feature_id_start;
        Self::visit_fasta_records_with_offsets(path, &mut |record, _progress| {
            let (mut transcript_id, transcript_label, gene_id) =
                Self::infer_rna_read_concatemer_external_catalog_identity(&record);
            if !seen_transcript_ids.insert(transcript_id.clone()) {
                let original = transcript_id.clone();
                transcript_id = format!("{original}#record{}", record.record_index + 1);
                warnings.push(format!(
                    "external transcript FASTA '{}' repeated transcript id '{}'; using '{}' for record {}",
                    path,
                    original,
                    transcript_id,
                    record.record_index + 1
                ));
                seen_transcript_ids.insert(transcript_id.clone());
            }
            let (template, mapped_gene_id) = Self::make_rna_read_concatemer_catalog_template(
                next_feature_id,
                transcript_id.clone(),
                transcript_label,
                gene_id,
                record.sequence,
                "+".to_string(),
                kmer_len,
            );
            next_feature_id = next_feature_id.saturating_add(1);
            transcript_gene_lookup.insert(template.transcript_feature_id, mapped_gene_id.clone());
            transcript_gene_lookup_by_id.insert(transcript_id, mapped_gene_id);
            templates.push(template);
            Ok(())
        })?;
        Ok((
            templates,
            transcript_gene_lookup,
            transcript_gene_lookup_by_id,
        ))
    }

    fn make_rna_read_transcript_catalog_template_record(
        template: SplicingTranscriptTemplate,
        gene_id: String,
    ) -> RnaReadTranscriptCatalogTemplateRecord {
        RnaReadTranscriptCatalogTemplateRecord {
            transcript_id: template.transcript_id,
            transcript_label: template.transcript_label,
            gene_id,
            strand: template.strand,
            sequence: String::from_utf8_lossy(&template.sequence).into_owned(),
            kmer_positions: template.kmer_positions.into_iter().collect(),
        }
    }

    pub fn build_rna_read_transcript_catalog_index(
        fasta_paths: &[String],
        seed_kmer_len: usize,
    ) -> Result<RnaReadTranscriptCatalogIndex, EngineError> {
        if fasta_paths.is_empty() {
            return Err(EngineError {
                code: ErrorCode::InvalidInput,
                message: "RNA-read transcript catalog index requires at least one --transcript-fasta path".to_string(),
                cause_chain: vec![],});
        }
        if seed_kmer_len == 0 || seed_kmer_len > 16 {
            return Err(EngineError {
                code: ErrorCode::InvalidInput,
                message: "RNA-read transcript catalog index requires --kmer-len within 1..=16"
                    .to_string(),

                cause_chain: vec![],
            });
        }
        let mut warnings = Vec::<String>::new();
        let mut next_feature_id = 1usize;
        let mut records = Vec::<RnaReadTranscriptCatalogTemplateRecord>::new();
        for path in fasta_paths {
            let (templates, transcript_gene_lookup, _transcript_gene_lookup_by_id) =
                Self::load_external_rna_read_concatemer_templates(
                    path,
                    seed_kmer_len,
                    next_feature_id,
                    &mut warnings,
                )?;
            next_feature_id = templates
                .iter()
                .map(|template| template.transcript_feature_id)
                .max()
                .unwrap_or(next_feature_id.saturating_sub(1))
                .saturating_add(1);
            for template in templates {
                let gene_id = transcript_gene_lookup
                    .get(&template.transcript_feature_id)
                    .cloned()
                    .unwrap_or_else(|| template.transcript_label.clone());
                records.push(Self::make_rna_read_transcript_catalog_template_record(
                    template, gene_id,
                ));
            }
        }
        let gene_count = records
            .iter()
            .map(|record| record.gene_id.clone())
            .collect::<HashSet<_>>()
            .len();
        let generated_at_unix_ms = SystemTime::now()
            .duration_since(UNIX_EPOCH)
            .unwrap_or_default()
            .as_millis();
        Ok(RnaReadTranscriptCatalogIndex {
            schema: RNA_READ_TRANSCRIPT_CATALOG_INDEX_SCHEMA.to_string(),
            generated_at_unix_ms,
            seed_kmer_len,
            source_paths: fasta_paths.to_vec(),
            transcript_count: records.len(),
            gene_count,
            warnings,
            templates: records,
        })
    }

    pub fn export_rna_read_transcript_catalog_index(
        fasta_paths: &[String],
        seed_kmer_len: usize,
        output_path: &str,
    ) -> Result<RnaReadTranscriptCatalogIndex, EngineError> {
        let index = Self::build_rna_read_transcript_catalog_index(fasta_paths, seed_kmer_len)?;
        let payload = serde_json::to_string_pretty(&index).map_err(|e| EngineError {
            code: ErrorCode::Internal,
            message: format!(
                "Could not serialize RNA-read transcript catalog index for '{}': {}",
                output_path, e
            ),

            cause_chain: vec![],
        })?;
        std::fs::write(output_path, payload).map_err(|e| EngineError {
            code: ErrorCode::Io,
            message: format!(
                "Could not write RNA-read transcript catalog index to '{}': {}",
                output_path, e
            ),

            cause_chain: vec![],
        })?;
        Ok(index)
    }

    pub fn build_uniprot_linked_transcript_inventory(
        request: &UniprotLinkedTranscriptInventoryRequest,
    ) -> Result<UniprotLinkedTranscriptInventory, EngineError> {
        for (name, value) in [
            ("inventory_id", request.inventory_id.trim()),
            ("assembly", request.assembly.trim()),
            ("annotation_release", request.annotation_release.trim()),
            ("source_resource_id", request.source_resource_id.trim()),
            ("output_path", request.output_path.trim()),
        ] {
            if value.is_empty() {
                return Err(EngineError::invalid_input(format!(
                    "UniProt linked-transcript inventory requires non-empty {name}"
                )));
            }
        }
        if request.transcript_fasta_paths.is_empty() || request.links.is_empty() {
            return Err(EngineError::invalid_input(
                "UniProt linked-transcript inventory requires transcript_fasta_paths and links",
            ));
        }

        let mut warnings = Vec::new();
        let mut sources = Vec::new();
        let mut sequences = BTreeMap::<String, BTreeSet<String>>::new();
        let mut next_feature_id = 1usize;
        for path in &request.transcript_fasta_paths {
            let bytes = fs::read(path).map_err(|error| EngineError {
                code: ErrorCode::Io,
                message: format!("Could not read transcript FASTA '{path}': {error}"),
                cause_chain: vec![],
            })?;
            sources.push(UniprotLinkedTranscriptInventorySource {
                path: path.clone(),
                sha256: crate::digest_utils::sha256_prefixed_bytes(&bytes),
            });
            let (templates, _, _) = Self::load_external_rna_read_concatemer_templates(
                path,
                8,
                next_feature_id,
                &mut warnings,
            )?;
            next_feature_id = templates
                .iter()
                .map(|template| template.transcript_feature_id)
                .max()
                .unwrap_or(next_feature_id.saturating_sub(1))
                .saturating_add(1);
            for template in templates {
                sequences
                    .entry(template.transcript_id)
                    .or_default()
                    .insert(String::from_utf8_lossy(&template.sequence).to_ascii_uppercase());
            }
        }
        sources.sort_by(|left, right| left.path.cmp(&right.path));

        let stable_id = |value: &str| {
            value
                .trim()
                .rsplit_once('.')
                .filter(|(_, suffix)| suffix.chars().all(|ch| ch.is_ascii_digit()))
                .map(|(stable, _)| stable)
                .unwrap_or_else(|| value.trim())
                .to_string()
        };
        let mut records = Vec::new();
        for link in &request.links {
            if link.entry_id.trim().is_empty()
                || link.isoform_id.trim().is_empty()
                || link.transcript_id.trim().is_empty()
            {
                return Err(EngineError::invalid_input(
                    "UniProt linked-transcript inventory links require entry_id, isoform_id, and transcript_id",
                ));
            }
            let stable = stable_id(&link.transcript_id);
            let matched = sequences
                .get(link.transcript_id.trim())
                .cloned()
                .unwrap_or_else(|| {
                    sequences
                        .iter()
                        .filter(|(id, _)| stable_id(id) == stable)
                        .flat_map(|(_, values)| values.iter().cloned())
                        .collect()
                });
            let (status, mature_cdna_sha256, mature_cdna_length_bp, diagnostics) = match matched
                .len()
            {
                0 => (
                    UniprotLinkedTranscriptInventoryStatus::MissingTranscriptSequence,
                    None,
                    None,
                    vec![format!(
                        "Transcript '{}' was not found in the declared transcript FASTA resources.",
                        link.transcript_id
                    )],
                ),
                1 => {
                    let sequence = matched.iter().next().ok_or_else(|| {
                        EngineError::internal(
                            "UniProt inventory lost its single resolved transcript sequence",
                        )
                    })?;
                    (
                        UniprotLinkedTranscriptInventoryStatus::Resolved,
                        Some(crate::digest_utils::sha256_prefixed_str(sequence)),
                        Some(sequence.len()),
                        Vec::new(),
                    )
                }
                count => (
                    UniprotLinkedTranscriptInventoryStatus::AmbiguousTranscriptSequence,
                    None,
                    None,
                    vec![format!(
                        "Transcript '{}' resolves to {count} distinct mature-cDNA sequences.",
                        link.transcript_id
                    )],
                ),
            };
            records.push(UniprotLinkedTranscriptInventoryRecord {
                entry_id: link.entry_id.trim().to_string(),
                isoform_id: link.isoform_id.trim().to_string(),
                transcript_id: link.transcript_id.trim().to_string(),
                locus_reference_accession: link
                    .locus_reference_accession
                    .as_deref()
                    .map(str::trim)
                    .filter(|value| !value.is_empty())
                    .map(str::to_string),
                status,
                mature_cdna_sha256,
                mature_cdna_length_bp,
                diagnostics,
            });
        }
        records.sort_by(|left, right| {
            left.entry_id
                .cmp(&right.entry_id)
                .then(left.isoform_id.cmp(&right.isoform_id))
                .then(left.transcript_id.cmp(&right.transcript_id))
        });
        records.dedup_by(|left, right| {
            left.entry_id == right.entry_id
                && left.isoform_id == right.isoform_id
                && left.transcript_id == right.transcript_id
        });
        let mut inventory = UniprotLinkedTranscriptInventory {
            schema: UNIPROT_LINKED_TRANSCRIPT_INVENTORY_SCHEMA.to_string(),
            inventory_id: request.inventory_id.trim().to_string(),
            assembly: request.assembly.trim().to_string(),
            annotation_release: request.annotation_release.trim().to_string(),
            source_resource_id: request.source_resource_id.trim().to_string(),
            sources,
            records,
            content_sha256: String::new(),
            warnings,
        };
        let canonical = serde_json::to_vec(&inventory).map_err(|error| {
            EngineError::internal(format!(
                "Could not serialize UniProt linked-transcript inventory identity: {error}"
            ))
        })?;
        inventory.content_sha256 = crate::digest_utils::sha256_prefixed_bytes(&canonical);
        Ok(inventory)
    }

    fn load_external_rna_read_concatemer_templates_from_index(
        path: &str,
        expected_kmer_len: usize,
        next_feature_id_start: usize,
        warnings: &mut Vec<String>,
    ) -> Result<
        (
            Vec<SplicingTranscriptTemplate>,
            HashMap<usize, String>,
            HashMap<String, String>,
        ),
        EngineError,
    > {
        let text = std::fs::read_to_string(path).map_err(|e| EngineError {
            code: ErrorCode::Io,
            message: format!(
                "Could not read RNA-read transcript catalog index '{}': {}",
                path, e
            ),

            cause_chain: vec![],
        })?;
        let index: RnaReadTranscriptCatalogIndex =
            serde_json::from_str(&text).map_err(|e| EngineError {
                code: ErrorCode::InvalidInput,
                message: format!(
                    "Could not parse RNA-read transcript catalog index '{}': {}",
                    path, e
                ),

                cause_chain: vec![],
            })?;
        if index.schema != RNA_READ_TRANSCRIPT_CATALOG_INDEX_SCHEMA {
            return Err(EngineError {
                code: ErrorCode::InvalidInput,
                message: format!(
                    "RNA-read transcript catalog index '{}' uses unsupported schema '{}' (expected '{}')",
                    path, index.schema, RNA_READ_TRANSCRIPT_CATALOG_INDEX_SCHEMA
                ),

                cause_chain: vec![],
            });
        }
        if index.seed_kmer_len != expected_kmer_len {
            return Err(EngineError {
                code: ErrorCode::InvalidInput,
                message: format!(
                    "RNA-read transcript catalog index '{}' was built with kmer_len={} but the report requires kmer_len={}",
                    path, index.seed_kmer_len, expected_kmer_len
                ),

                cause_chain: vec![],
            });
        }
        for warning in &index.warnings {
            warnings.push(format!("transcript index '{}': {}", path, warning));
        }
        let mut templates = Vec::<SplicingTranscriptTemplate>::with_capacity(index.templates.len());
        let mut transcript_gene_lookup = HashMap::<usize, String>::new();
        let mut transcript_gene_lookup_by_id = HashMap::<String, String>::new();
        let mut next_feature_id = next_feature_id_start;
        for record in index.templates {
            let feature_id = next_feature_id;
            next_feature_id = next_feature_id.saturating_add(1);
            transcript_gene_lookup.insert(feature_id, record.gene_id.clone());
            transcript_gene_lookup_by_id.insert(record.transcript_id.clone(), record.gene_id);
            templates.push(SplicingTranscriptTemplate {
                transcript_feature_id: feature_id,
                transcript_id: record.transcript_id,
                transcript_label: record.transcript_label,
                strand: record.strand,
                sequence: record.sequence.into_bytes(),
                genomic_positions_1based: Vec::new(),
                transcript_local_exon_ordinals: Vec::new(),
                kmer_positions: record.kmer_positions.into_iter().collect(),
            });
        }
        Ok((
            templates,
            transcript_gene_lookup,
            transcript_gene_lookup_by_id,
        ))
    }

    fn lookup_rna_read_concatemer_transcript_gene(
        context: &RnaReadConcatemerFragmentContext,
        transcript_feature_id: usize,
        transcript_id: &str,
        transcript_label: &str,
    ) -> String {
        context
            .transcript_gene_lookup
            .get(&transcript_feature_id)
            .cloned()
            .or_else(|| {
                context
                    .transcript_gene_lookup_by_id
                    .get(transcript_id)
                    .cloned()
            })
            .unwrap_or_else(|| transcript_label.to_string())
    }

    fn iupac_matches_adapter_base(adapter_base: u8, read_base: u8) -> bool {
        let read_base = Self::normalize_nucleotide_base(read_base);
        match Self::normalize_nucleotide_base(adapter_base) {
            b'A' => read_base == b'A',
            b'C' => read_base == b'C',
            b'G' => read_base == b'G',
            b'T' => read_base == b'T',
            b'R' => matches!(read_base, b'A' | b'G'),
            b'Y' => matches!(read_base, b'C' | b'T'),
            b'S' => matches!(read_base, b'G' | b'C'),
            b'W' => matches!(read_base, b'A' | b'T'),
            b'K' => matches!(read_base, b'G' | b'T'),
            b'M' => matches!(read_base, b'A' | b'C'),
            b'B' => matches!(read_base, b'C' | b'G' | b'T'),
            b'D' => matches!(read_base, b'A' | b'G' | b'T'),
            b'H' => matches!(read_base, b'A' | b'C' | b'T'),
            b'V' => matches!(read_base, b'A' | b'C' | b'G'),
            b'N' => matches!(read_base, b'A' | b'C' | b'G' | b'T'),
            _ => false,
        }
    }

    fn complement_iupac_base(base: u8) -> u8 {
        match Self::normalize_nucleotide_base(base) {
            b'A' => b'T',
            b'C' => b'G',
            b'G' => b'C',
            b'T' => b'A',
            b'R' => b'Y',
            b'Y' => b'R',
            b'S' => b'S',
            b'W' => b'W',
            b'K' => b'M',
            b'M' => b'K',
            b'B' => b'V',
            b'D' => b'H',
            b'H' => b'D',
            b'V' => b'B',
            b'N' => b'N',
            _ => b'N',
        }
    }

    fn reverse_complement_iupac_sequence(sequence: &[u8]) -> Vec<u8> {
        sequence
            .iter()
            .rev()
            .map(|base| Self::complement_iupac_base(*base))
            .collect()
    }

    fn load_rna_read_adapter_signatures(
        path: &str,
    ) -> Result<Vec<RnaReadAdapterSignature>, EngineError> {
        let text = std::fs::read_to_string(path).map_err(|e| EngineError {
            code: ErrorCode::Io,
            message: format!("Could not read RNA-read adapter FASTA '{}': {e}", path),

            cause_chain: vec![],
        })?;
        let mut signatures = Vec::<RnaReadAdapterSignature>::new();
        let mut current_header = None::<String>;
        let mut current_sequence = String::new();
        for raw_line in text.lines() {
            let line = raw_line.trim();
            if line.is_empty() {
                continue;
            }
            if let Some(stripped) = line.strip_prefix('>') {
                if let Some(header) = current_header.take() {
                    let (label, internal_scan) = Self::normalize_rna_read_adapter_header(&header);
                    let sequence = current_sequence
                        .as_bytes()
                        .iter()
                        .map(|base| base.to_ascii_uppercase())
                        .filter(|base| !base.is_ascii_whitespace())
                        .collect::<Vec<_>>();
                    if !sequence.is_empty() {
                        signatures.push(RnaReadAdapterSignature {
                            label,
                            sequence,
                            internal_scan,
                        });
                    }
                    current_sequence.clear();
                }
                current_header = Some(stripped.trim().to_string());
            } else if !line.starts_with('#') && !line.starts_with(';') {
                current_sequence.push_str(line);
            }
        }
        if let Some(header) = current_header.take() {
            let (label, internal_scan) = Self::normalize_rna_read_adapter_header(&header);
            let sequence = current_sequence
                .as_bytes()
                .iter()
                .map(|base| base.to_ascii_uppercase())
                .filter(|base| !base.is_ascii_whitespace())
                .collect::<Vec<_>>();
            if !sequence.is_empty() {
                signatures.push(RnaReadAdapterSignature {
                    label,
                    sequence,
                    internal_scan,
                });
            }
        }
        if signatures.is_empty() {
            return Err(EngineError {
                code: ErrorCode::InvalidInput,
                message: format!(
                    "RNA-read adapter FASTA '{}' did not contain any readable sequences",
                    path
                ),

                cause_chain: vec![],
            });
        }
        Ok(signatures)
    }

    fn find_internal_rna_read_adapter_hits(
        sequence: &str,
        signatures: &[RnaReadAdapterSignature],
        min_match_bp: usize,
        end_margin_bp: usize,
    ) -> Vec<RnaReadConcatemerAdapterHit> {
        let query = sequence
            .as_bytes()
            .iter()
            .map(|base| Self::normalize_nucleotide_base(*base))
            .collect::<Vec<_>>();
        let len = query.len();
        if len == 0 {
            return vec![];
        }
        let mut hits = Vec::<RnaReadConcatemerAdapterHit>::new();
        for signature in signatures
            .iter()
            .filter(|signature| signature.internal_scan)
        {
            let orientations = [
                ("forward", signature.sequence.clone()),
                (
                    "reverse_complement",
                    Self::reverse_complement_iupac_sequence(&signature.sequence),
                ),
            ];
            let mut best_hit = None::<RnaReadConcatemerAdapterHit>;
            for (orientation, adapter) in orientations {
                if adapter.is_empty() {
                    continue;
                }
                for read_start in 0..len {
                    for adapter_start in 0..adapter.len() {
                        let mut matched = 0usize;
                        while read_start + matched < len
                            && adapter_start + matched < adapter.len()
                            && Self::iupac_matches_adapter_base(
                                adapter[adapter_start + matched],
                                query[read_start + matched],
                            )
                        {
                            matched = matched.saturating_add(1);
                        }
                        if matched < min_match_bp {
                            continue;
                        }
                        let hit_end = read_start.saturating_add(matched);
                        let effective_margin = end_margin_bp.min(len.saturating_sub(matched) / 2);
                        if read_start < effective_margin
                            || hit_end > len.saturating_sub(effective_margin)
                        {
                            continue;
                        }
                        let candidate = RnaReadConcatemerAdapterHit {
                            label: signature.label.clone(),
                            orientation: orientation.to_string(),
                            start_0based: read_start,
                            end_0based_exclusive: hit_end,
                            matched_bp: matched,
                        };
                        if best_hit.as_ref().is_none_or(|current| {
                            candidate.matched_bp > current.matched_bp
                                || (candidate.matched_bp == current.matched_bp
                                    && candidate.start_0based < current.start_0based)
                        }) {
                            best_hit = Some(candidate);
                        }
                    }
                }
            }
            if let Some(hit) = best_hit {
                hits.push(hit);
            }
        }
        hits.sort_by(|left, right| {
            right
                .matched_bp
                .cmp(&left.matched_bp)
                .then(left.start_0based.cmp(&right.start_0based))
                .then(left.label.cmp(&right.label))
        });
        hits
    }

    fn collect_unmasked_query_segments(masked: &[bool], min_bp: usize) -> Vec<(usize, usize)> {
        let mut out = Vec::<(usize, usize)>::new();
        let mut current_start = None::<usize>;
        for (idx, is_masked) in masked.iter().copied().enumerate() {
            match (current_start, is_masked) {
                (None, false) => current_start = Some(idx),
                (Some(start), true) => {
                    if idx.saturating_sub(start) >= min_bp {
                        out.push((start, idx));
                    }
                    current_start = None;
                }
                _ => {}
            }
        }
        if let Some(start) = current_start
            && masked.len().saturating_sub(start) >= min_bp
        {
            out.push((start, masked.len()));
        }
        out
    }

    fn build_rna_read_concatemer_fragment_context(
        &self,
        report: &RnaReadInterpretationReport,
        warnings: &mut Vec<String>,
        settings: &RnaReadConcatemerInspectionSettings,
    ) -> Result<Option<RnaReadConcatemerFragmentContext>, EngineError> {
        if report.seq_id.trim().is_empty() {
            return Ok(None);
        }
        let Some(dna) = self.state.sequences.get(&report.seq_id) else {
            return Ok(None);
        };
        let Ok((_splicing, transcript_lanes)) =
            self.collect_rna_read_report_transcript_lanes(dna, report)
        else {
            return Ok(None);
        };
        let templates = transcript_lanes
            .iter()
            .map(|lane| Self::make_transcript_template(dna, lane, report.seed_filter.kmer_len))
            .filter(|template| !template.sequence.is_empty())
            .collect::<Vec<_>>();
        let mut transcript_gene_lookup = HashMap::<usize, String>::new();
        let mut transcript_gene_lookup_by_id = HashMap::<String, String>::new();
        for lane in &transcript_lanes {
            let gene_id = dna
                .features()
                .get(lane.transcript_feature_id)
                .map(|feature| Self::splicing_group_label(feature, lane.transcript_feature_id))
                .filter(|label| !label.trim().is_empty())
                .unwrap_or_else(|| lane.label.clone());
            transcript_gene_lookup.insert(lane.transcript_feature_id, gene_id.clone());
            transcript_gene_lookup_by_id.insert(lane.transcript_id.clone(), gene_id);
        }
        let mut templates = templates;
        if !settings.transcript_index_paths.is_empty()
            || !settings.transcript_fasta_paths.is_empty()
        {
            let mut next_feature_id_start = transcript_gene_lookup
                .keys()
                .max()
                .copied()
                .unwrap_or(0)
                .saturating_add(1);
            let mut existing_transcript_ids = templates
                .iter()
                .map(|template| template.transcript_id.clone())
                .collect::<HashSet<_>>();
            for path in &settings.transcript_index_paths {
                let (external_templates, external_gene_lookup, external_gene_lookup_by_id) =
                    Self::load_external_rna_read_concatemer_templates_from_index(
                        path,
                        report.seed_filter.kmer_len,
                        next_feature_id_start,
                        warnings,
                    )?;
                next_feature_id_start = external_gene_lookup
                    .keys()
                    .max()
                    .copied()
                    .unwrap_or(next_feature_id_start.saturating_sub(1))
                    .saturating_add(1);
                for template in external_templates {
                    if existing_transcript_ids.insert(template.transcript_id.clone()) {
                        if let Some(gene_id) =
                            external_gene_lookup.get(&template.transcript_feature_id)
                        {
                            transcript_gene_lookup
                                .insert(template.transcript_feature_id, gene_id.clone());
                        }
                        if let Some(gene_id) =
                            external_gene_lookup_by_id.get(&template.transcript_id)
                        {
                            transcript_gene_lookup_by_id
                                .insert(template.transcript_id.clone(), gene_id.clone());
                        }
                        templates.push(template);
                    }
                }
            }
            for path in &settings.transcript_fasta_paths {
                let (external_templates, external_gene_lookup, external_gene_lookup_by_id) =
                    Self::load_external_rna_read_concatemer_templates(
                        path,
                        report.seed_filter.kmer_len,
                        next_feature_id_start,
                        warnings,
                    )?;
                next_feature_id_start = external_gene_lookup
                    .keys()
                    .max()
                    .copied()
                    .unwrap_or(next_feature_id_start.saturating_sub(1))
                    .saturating_add(1);
                for template in external_templates {
                    if existing_transcript_ids.insert(template.transcript_id.clone()) {
                        if let Some(gene_id) =
                            external_gene_lookup.get(&template.transcript_feature_id)
                        {
                            transcript_gene_lookup
                                .insert(template.transcript_feature_id, gene_id.clone());
                        }
                        if let Some(gene_id) =
                            external_gene_lookup_by_id.get(&template.transcript_id)
                        {
                            transcript_gene_lookup_by_id
                                .insert(template.transcript_id.clone(), gene_id.clone());
                        }
                        templates.push(template);
                    }
                }
            }
        }
        if templates.is_empty() {
            return Ok(None);
        }
        let mut align_config = report.align_config.clone();
        align_config.min_identity_fraction =
            settings.fragment_min_identity_fraction.clamp(0.0, 1.0);
        align_config.max_secondary_mappings = 0;
        Ok(Some(RnaReadConcatemerFragmentContext {
            templates,
            transcript_gene_lookup,
            transcript_gene_lookup_by_id,
            align_config,
            seed_kmer_len: report.seed_filter.kmer_len,
        }))
    }

    fn decompose_rna_read_fragment_origins(
        sequence: &str,
        context: &RnaReadConcatemerFragmentContext,
        settings: &RnaReadConcatemerInspectionSettings,
    ) -> Vec<RnaReadConcatemerFragmentOrigin> {
        let query = sequence
            .as_bytes()
            .iter()
            .map(|base| Self::normalize_nucleotide_base(*base))
            .collect::<Vec<_>>();
        if query.len() < settings.fragment_min_bp || settings.fragment_max_parts == 0 {
            return vec![];
        }
        let mut masked = vec![false; query.len()];
        let mut fragments = Vec::<RnaReadConcatemerFragmentOrigin>::new();
        while fragments.len() < settings.fragment_max_parts {
            let mut best_candidate = None::<RnaReadConcatemerFragmentOrigin>;
            for (segment_start, segment_end) in
                Self::collect_unmasked_query_segments(&masked, settings.fragment_min_bp)
            {
                let segment = &query[segment_start..segment_end];
                let Some(mapping) = Self::align_read_to_templates(
                    segment,
                    &context.templates,
                    &context.align_config,
                    context.seed_kmer_len,
                )
                .0
                else {
                    continue;
                };
                let matched_bp = mapping
                    .query_end_0based_exclusive
                    .saturating_sub(mapping.query_start_0based);
                if matched_bp < settings.fragment_min_bp
                    || mapping.query_coverage_fraction + f64::EPSILON
                        < settings.fragment_min_query_coverage_fraction
                {
                    continue;
                }
                let global_start = segment_start.saturating_add(mapping.query_start_0based);
                let global_end = segment_start.saturating_add(mapping.query_end_0based_exclusive);
                let gene_id = Self::lookup_rna_read_concatemer_transcript_gene(
                    context,
                    mapping.transcript_feature_id,
                    &mapping.transcript_id,
                    &mapping.transcript_label,
                );
                let candidate = RnaReadConcatemerFragmentOrigin {
                    fragment_rank: fragments.len().saturating_add(1),
                    query_start_0based: global_start,
                    query_end_0based_exclusive: global_end,
                    query_length_bp: global_end.saturating_sub(global_start),
                    transcript_feature_id: mapping.transcript_feature_id,
                    transcript_id: mapping.transcript_id,
                    transcript_label: mapping.transcript_label,
                    gene_id,
                    strand: mapping.strand,
                    identity_fraction: mapping.identity_fraction,
                    query_coverage_fraction: mapping.query_coverage_fraction,
                    score: mapping.score,
                };
                if best_candidate.as_ref().is_none_or(|current| {
                    candidate.query_length_bp > current.query_length_bp
                        || (candidate.query_length_bp == current.query_length_bp
                            && candidate.score > current.score)
                        || (candidate.query_length_bp == current.query_length_bp
                            && candidate.score == current.score
                            && candidate.identity_fraction > current.identity_fraction)
                }) {
                    best_candidate = Some(candidate);
                }
            }
            let Some(best) = best_candidate else {
                break;
            };
            for idx in best.query_start_0based..best.query_end_0based_exclusive.min(masked.len()) {
                masked[idx] = true;
            }
            fragments.push(best);
        }
        for (idx, fragment) in fragments.iter_mut().enumerate() {
            fragment.fragment_rank = idx.saturating_add(1);
        }
        fragments
    }

    fn summarize_rna_read_concatemer_partner_genes(
        rows: &[RnaReadConcatemerSuspicionRow],
    ) -> Vec<RnaReadConcatemerPartnerGeneSummary> {
        let mut counts = BTreeMap::<String, RnaReadConcatemerTranscriptCatalogSummary>::new();
        for row in rows {
            let mut row_fragment_counts = BTreeMap::<String, usize>::new();
            for fragment in &row.fragment_origins {
                if row
                    .partner_gene_ids
                    .iter()
                    .any(|gene_id| gene_id == &fragment.gene_id)
                {
                    *row_fragment_counts
                        .entry(fragment.gene_id.clone())
                        .or_insert(0) += 1;
                }
            }
            for gene_id in &row.partner_gene_ids {
                let entry = counts.entry(gene_id.clone()).or_default();
                entry.suspicious_read_count = entry.suspicious_read_count.saturating_add(1);
                entry.fragment_count = entry
                    .fragment_count
                    .saturating_add(row_fragment_counts.get(gene_id).copied().unwrap_or(0));
            }
        }
        let mut summaries = counts
            .into_iter()
            .map(|(gene_id, summary)| RnaReadConcatemerPartnerGeneSummary {
                rank: 0,
                gene_id,
                suspicious_read_count: summary.suspicious_read_count,
                fragment_count: summary.fragment_count,
            })
            .collect::<Vec<_>>();
        summaries.sort_by(|left, right| {
            right
                .suspicious_read_count
                .cmp(&left.suspicious_read_count)
                .then_with(|| right.fragment_count.cmp(&left.fragment_count))
                .then_with(|| left.gene_id.cmp(&right.gene_id))
        });
        for (idx, summary) in summaries.iter_mut().enumerate() {
            summary.rank = idx.saturating_add(1);
        }
        summaries
    }

    fn summarize_rna_read_concatemer_partner_transcripts(
        rows: &[RnaReadConcatemerSuspicionRow],
    ) -> Vec<RnaReadConcatemerPartnerTranscriptSummary> {
        let mut counts = BTreeMap::<String, RnaReadConcatemerPartnerTranscriptAccumulator>::new();
        for row in rows {
            let mut row_seen = HashSet::<String>::new();
            for fragment in &row.fragment_origins {
                if !row
                    .partner_transcript_ids
                    .iter()
                    .any(|transcript_id| transcript_id == &fragment.transcript_id)
                {
                    continue;
                }
                let entry = counts
                    .entry(fragment.transcript_id.clone())
                    .or_insert_with(|| RnaReadConcatemerPartnerTranscriptAccumulator {
                        transcript_label: fragment.transcript_label.clone(),
                        gene_id: fragment.gene_id.clone(),
                        suspicious_read_count: 0,
                        fragment_count: 0,
                    });
                if row_seen.insert(fragment.transcript_id.clone()) {
                    entry.suspicious_read_count = entry.suspicious_read_count.saturating_add(1);
                }
                entry.fragment_count = entry.fragment_count.saturating_add(1);
            }
        }
        let mut summaries = counts
            .into_iter()
            .map(
                |(transcript_id, summary)| RnaReadConcatemerPartnerTranscriptSummary {
                    rank: 0,
                    transcript_id,
                    transcript_label: summary.transcript_label,
                    gene_id: summary.gene_id,
                    suspicious_read_count: summary.suspicious_read_count,
                    fragment_count: summary.fragment_count,
                },
            )
            .collect::<Vec<_>>();
        summaries.sort_by(|left, right| {
            right
                .suspicious_read_count
                .cmp(&left.suspicious_read_count)
                .then_with(|| right.fragment_count.cmp(&left.fragment_count))
                .then_with(|| left.transcript_id.cmp(&right.transcript_id))
        });
        for (idx, summary) in summaries.iter_mut().enumerate() {
            summary.rank = idx.saturating_add(1);
        }
        summaries
    }

    fn rna_read_concatemer_origin_partial(origin_class: RnaReadOriginClass) -> bool {
        matches!(
            origin_class,
            RnaReadOriginClass::TargetPartialLocalBlock
                | RnaReadOriginClass::RoiSameStrandLocalBlock
                | RnaReadOriginClass::RoiReverseStrandLocalBlock
                | RnaReadOriginClass::TpFamilyAmbiguous
        )
    }

    fn rna_read_concatemer_suspicion_level_sort_key(
        level: RnaReadConcatemerSuspicionLevel,
    ) -> usize {
        match level {
            RnaReadConcatemerSuspicionLevel::Background => 0,
            RnaReadConcatemerSuspicionLevel::Weak => 1,
            RnaReadConcatemerSuspicionLevel::Moderate => 2,
            RnaReadConcatemerSuspicionLevel::Strong => 3,
        }
    }

    pub fn inspect_rna_read_concatemers(
        &self,
        report_id: &str,
        selection: RnaReadHitSelection,
        limit: usize,
        selected_record_indices: Vec<usize>,
        settings: RnaReadConcatemerInspectionSettings,
    ) -> Result<RnaReadConcatemerInspection, EngineError> {
        if limit == 0 {
            return Err(EngineError {
                code: ErrorCode::InvalidInput,
                message: "RNA-read concatemer inspection requires --limit >= 1".to_string(),

                cause_chain: vec![],
            });
        }
        let mut settings = settings;
        settings.internal_homopolymer_min_bp = settings.internal_homopolymer_min_bp.max(1);
        settings.end_margin_bp = settings.end_margin_bp.max(1);
        settings.adapter_min_match_bp = settings.adapter_min_match_bp.max(1);
        settings.fragment_min_bp = settings.fragment_min_bp.max(1);
        settings.max_primary_query_coverage_fraction =
            settings.max_primary_query_coverage_fraction.clamp(0.0, 1.0);
        settings.min_secondary_identity_fraction =
            settings.min_secondary_identity_fraction.clamp(0.0, 1.0);
        settings.max_secondary_query_overlap_fraction = settings
            .max_secondary_query_overlap_fraction
            .clamp(0.0, 1.0);
        settings.fragment_min_identity_fraction =
            settings.fragment_min_identity_fraction.clamp(0.0, 1.0);
        settings.fragment_min_query_coverage_fraction = settings
            .fragment_min_query_coverage_fraction
            .clamp(0.0, 1.0);

        let report = self.get_rna_read_report(report_id)?;
        let mut selected_record_indices = selected_record_indices;
        selected_record_indices.sort_unstable();
        selected_record_indices.dedup();
        let explicit_record_filter = selected_record_indices
            .iter()
            .copied()
            .collect::<HashSet<_>>();
        let mut warnings = Vec::<String>::new();
        if report.align_config.max_secondary_mappings == 0 {
            warnings.push(
                "alignment phase ran with max_secondary_mappings=0; disjoint secondary-mapping evidence is unavailable unless the report is re-aligned with retained secondaries"
                    .to_string(),
            );
        }
        let adapter_signatures = settings
            .adapter_fasta_path
            .as_deref()
            .map(Self::load_rna_read_adapter_signatures)
            .transpose()?;
        let fragment_context = if settings.fragment_max_parts == 0 {
            None
        } else {
            self.build_rna_read_concatemer_fragment_context(&report, &mut warnings, &settings)?
        };

        let mut inspected_count = 0usize;
        let mut suspicious_count = 0usize;
        let mut strong_count = 0usize;
        let mut low_query_coverage_count = 0usize;
        let mut internal_poly_a_count = 0usize;
        let mut internal_poly_t_count = 0usize;
        let mut internal_adapter_match_count = 0usize;
        let mut disjoint_secondary_mapping_count = 0usize;
        let mut phase1_partial_origin_count = 0usize;
        let mut multi_gene_fragment_count = 0usize;
        let mut rows = Vec::<RnaReadConcatemerSuspicionRow>::new();

        for hit in report.hits.iter().filter(|hit| {
            Self::include_rna_read_hit_by_selection_and_indices(
                hit,
                selection,
                &explicit_record_filter,
            )
        }) {
            inspected_count = inspected_count.saturating_add(1);
            let best_mapping = hit.best_mapping.as_ref();
            let low_query_coverage = best_mapping.is_some_and(|mapping| {
                mapping.query_coverage_fraction + f64::EPSILON
                    < settings.max_primary_query_coverage_fraction
            });
            if low_query_coverage {
                low_query_coverage_count = low_query_coverage_count.saturating_add(1);
            }

            let internal_poly_a_run_bp =
                Self::longest_internal_homopolymer_run(&hit.sequence, b'A', settings.end_margin_bp);
            let internal_poly_t_run_bp =
                Self::longest_internal_homopolymer_run(&hit.sequence, b'T', settings.end_margin_bp);
            let internal_poly_a = internal_poly_a_run_bp >= settings.internal_homopolymer_min_bp;
            let internal_poly_t = internal_poly_t_run_bp >= settings.internal_homopolymer_min_bp;
            if internal_poly_a {
                internal_poly_a_count = internal_poly_a_count.saturating_add(1);
            }
            if internal_poly_t {
                internal_poly_t_count = internal_poly_t_count.saturating_add(1);
            }

            let phase1_partial_origin = Self::rna_read_concatemer_origin_partial(hit.origin_class);
            if phase1_partial_origin {
                phase1_partial_origin_count = phase1_partial_origin_count.saturating_add(1);
            }
            let adapter_hits = adapter_signatures
                .as_ref()
                .map(|signatures| {
                    Self::find_internal_rna_read_adapter_hits(
                        &hit.sequence,
                        signatures,
                        settings.adapter_min_match_bp,
                        settings.end_margin_bp,
                    )
                })
                .unwrap_or_default();
            let has_internal_adapter = !adapter_hits.is_empty();
            if has_internal_adapter {
                internal_adapter_match_count = internal_adapter_match_count.saturating_add(1);
            }
            let fragment_origins = fragment_context
                .as_ref()
                .map(|context| {
                    Self::decompose_rna_read_fragment_origins(&hit.sequence, context, &settings)
                })
                .unwrap_or_default();
            let fragment_origin_gene_ids = fragment_origins
                .iter()
                .map(|fragment| fragment.gene_id.clone())
                .collect::<BTreeSet<_>>()
                .into_iter()
                .collect::<Vec<_>>();
            let best_gene_id = best_mapping.and_then(|mapping| {
                fragment_context.as_ref().map(|context| {
                    Self::lookup_rna_read_concatemer_transcript_gene(
                        context,
                        mapping.transcript_feature_id,
                        &mapping.transcript_id,
                        &mapping.transcript_label,
                    )
                })
            });
            let phase1_primary_transcript_id =
                Self::primary_phase1_transcript_id(hit).trim().to_string();
            let phase1_gene_id = if phase1_primary_transcript_id.is_empty() {
                None
            } else {
                fragment_context.as_ref().and_then(|context| {
                    context
                        .transcript_gene_lookup_by_id
                        .get(phase1_primary_transcript_id.as_str())
                        .cloned()
                })
            };
            let primary_gene_id = best_gene_id.clone().or(phase1_gene_id);
            let partner_gene_ids = fragment_origin_gene_ids
                .iter()
                .filter(|gene_id| {
                    primary_gene_id
                        .as_deref()
                        .is_none_or(|primary| !gene_id.eq_ignore_ascii_case(primary))
                })
                .cloned()
                .collect::<Vec<_>>();
            let primary_transcript_id = best_mapping
                .map(|mapping| mapping.transcript_id.clone())
                .filter(|value| !value.trim().is_empty())
                .or_else(|| {
                    (!phase1_primary_transcript_id.is_empty())
                        .then_some(phase1_primary_transcript_id.clone())
                });
            let partner_transcript_ids = fragment_origins
                .iter()
                .map(|fragment| fragment.transcript_id.clone())
                .collect::<BTreeSet<_>>()
                .into_iter()
                .filter(|transcript_id| {
                    primary_transcript_id
                        .as_deref()
                        .is_none_or(|primary| !transcript_id.eq_ignore_ascii_case(primary))
                })
                .collect::<Vec<_>>();
            let multi_gene_fragment = fragment_origin_gene_ids.len() > 1;
            if multi_gene_fragment {
                multi_gene_fragment_count = multi_gene_fragment_count.saturating_add(1);
            }

            let disjoint_secondary_mappings = best_mapping
                .map(|best| {
                    let mut filtered = hit
                        .secondary_mappings
                        .iter()
                        .filter(|secondary| {
                            secondary.identity_fraction + f64::EPSILON
                                >= settings.min_secondary_identity_fraction
                                && Self::query_interval_overlap_fraction(
                                    best.query_start_0based,
                                    best.query_end_0based_exclusive,
                                    secondary.query_start_0based,
                                    secondary.query_end_0based_exclusive,
                                ) <= settings.max_secondary_query_overlap_fraction + f64::EPSILON
                        })
                        .cloned()
                        .collect::<Vec<_>>();
                    filtered.sort_by(|left, right| {
                        right
                            .identity_fraction
                            .partial_cmp(&left.identity_fraction)
                            .unwrap_or(Ordering::Equal)
                            .then_with(|| {
                                right
                                    .query_coverage_fraction
                                    .partial_cmp(&left.query_coverage_fraction)
                                    .unwrap_or(Ordering::Equal)
                            })
                            .then_with(|| right.score.cmp(&left.score))
                    });
                    filtered
                })
                .unwrap_or_default();
            if !disjoint_secondary_mappings.is_empty() {
                disjoint_secondary_mapping_count =
                    disjoint_secondary_mapping_count.saturating_add(1);
            }

            let mut suspicion_signals = Vec::<String>::new();
            if low_query_coverage {
                suspicion_signals.push("low_query_coverage".to_string());
            }
            if internal_poly_a {
                suspicion_signals.push("internal_poly_a".to_string());
            }
            if internal_poly_t {
                suspicion_signals.push("internal_poly_t".to_string());
            }
            if has_internal_adapter {
                suspicion_signals.push("internal_adapter_match".to_string());
            }
            if !disjoint_secondary_mappings.is_empty() {
                suspicion_signals.push("disjoint_secondary_mapping".to_string());
            }
            if phase1_partial_origin {
                suspicion_signals.push("phase1_partial_origin".to_string());
            }
            if multi_gene_fragment {
                suspicion_signals.push("multi_gene_fragment".to_string());
            }

            let suspicion_score = (low_query_coverage as usize).saturating_mul(2)
                + (internal_poly_a as usize)
                + (internal_poly_t as usize)
                + (has_internal_adapter as usize).saturating_mul(2)
                + ((!disjoint_secondary_mappings.is_empty()) as usize).saturating_mul(3)
                + (phase1_partial_origin as usize)
                + (multi_gene_fragment as usize).saturating_mul(2);
            let suspicion_level = if !disjoint_secondary_mappings.is_empty()
                && (low_query_coverage
                    || internal_poly_a
                    || internal_poly_t
                    || has_internal_adapter
                    || phase1_partial_origin
                    || multi_gene_fragment)
            {
                RnaReadConcatemerSuspicionLevel::Strong
            } else if suspicion_signals.len() >= 2 {
                RnaReadConcatemerSuspicionLevel::Moderate
            } else if suspicion_signals.is_empty() {
                RnaReadConcatemerSuspicionLevel::Background
            } else {
                RnaReadConcatemerSuspicionLevel::Weak
            };
            if suspicion_level == RnaReadConcatemerSuspicionLevel::Background {
                continue;
            }

            suspicious_count = suspicious_count.saturating_add(1);
            if suspicion_level == RnaReadConcatemerSuspicionLevel::Strong {
                strong_count = strong_count.saturating_add(1);
            }
            let top_disjoint_secondary = disjoint_secondary_mappings.first();
            let suspicion_summary = if multi_gene_fragment {
                format!(
                    "{} signal(s): fragment decomposition suggests {} distinct gene/group origins within one retained read",
                    suspicion_signals.len(),
                    fragment_origin_gene_ids.len()
                )
            } else if has_internal_adapter {
                format!(
                    "{} signal(s): internal adapter-like sequence plus partial mapping support a fragment-fusion hypothesis",
                    suspicion_signals.len()
                )
            } else if !disjoint_secondary_mappings.is_empty() {
                format!(
                    "{} signal(s): low primary query coverage plus a disjoint secondary mapping make this read look fragmentary or concatemer-like",
                    suspicion_signals.len()
                )
            } else if low_query_coverage && (internal_poly_a || internal_poly_t) {
                format!(
                    "{} signal(s): low primary query coverage plus an internal homopolymer bridge support a fragment-fusion hypothesis",
                    suspicion_signals.len()
                )
            } else if phase1_partial_origin {
                format!(
                    "{} signal(s): phase-1 classified this read as a local/partial block rather than a coherent target transcript",
                    suspicion_signals.len()
                )
            } else {
                format!(
                    "{} signal(s): weak fragment/concatemer suspicion only",
                    suspicion_signals.len()
                )
            };
            rows.push(RnaReadConcatemerSuspicionRow {
                rank: 0,
                record_index: hit.record_index,
                header_id: hit.header_id.clone(),
                read_length_bp: hit.read_length_bp,
                phase1_primary_transcript_id: (!phase1_primary_transcript_id.is_empty())
                    .then_some(phase1_primary_transcript_id),
                best_transcript_id: best_mapping.map(|mapping| mapping.transcript_id.clone()),
                best_transcript_label: best_mapping.map(|mapping| mapping.transcript_label.clone()),
                best_gene_id,
                best_identity_fraction: best_mapping.map(|mapping| mapping.identity_fraction),
                best_query_coverage_fraction: best_mapping
                    .map(|mapping| mapping.query_coverage_fraction),
                secondary_mapping_count: hit.secondary_mappings.len(),
                internal_poly_a_run_bp,
                internal_poly_t_run_bp,
                internal_adapter_hit_count: adapter_hits.len(),
                top_internal_adapter_label: adapter_hits.first().map(|hit| hit.label.clone()),
                top_internal_adapter_match_bp: adapter_hits.first().map(|hit| hit.matched_bp),
                disjoint_secondary_mapping_count: disjoint_secondary_mappings.len(),
                top_disjoint_secondary_transcript_id: top_disjoint_secondary
                    .map(|mapping| mapping.transcript_id.clone()),
                top_disjoint_secondary_identity_fraction: top_disjoint_secondary
                    .map(|mapping| mapping.identity_fraction),
                top_disjoint_secondary_query_coverage_fraction: top_disjoint_secondary
                    .map(|mapping| mapping.query_coverage_fraction),
                origin_class: hit.origin_class,
                suspicion_score,
                suspicion_level,
                suspicion_signals,
                suspicion_summary,
                fragment_origin_gene_count: fragment_origin_gene_ids.len(),
                fragment_origin_gene_ids,
                partner_gene_count: partner_gene_ids.len(),
                partner_gene_ids,
                partner_transcript_count: partner_transcript_ids.len(),
                partner_transcript_ids,
                adapter_hits,
                fragment_origins,
            });
        }

        let partner_gene_summaries = Self::summarize_rna_read_concatemer_partner_genes(&rows);
        let partner_transcript_summaries =
            Self::summarize_rna_read_concatemer_partner_transcripts(&rows);

        rows.sort_by(|left, right| {
            Self::rna_read_concatemer_suspicion_level_sort_key(right.suspicion_level)
                .cmp(&Self::rna_read_concatemer_suspicion_level_sort_key(
                    left.suspicion_level,
                ))
                .then_with(|| right.suspicion_score.cmp(&left.suspicion_score))
                .then_with(|| {
                    left.best_query_coverage_fraction
                        .unwrap_or(1.0)
                        .partial_cmp(&right.best_query_coverage_fraction.unwrap_or(1.0))
                        .unwrap_or(Ordering::Equal)
                })
                .then_with(|| right.read_length_bp.cmp(&left.read_length_bp))
                .then_with(|| left.record_index.cmp(&right.record_index))
        });
        for (idx, row) in rows.iter_mut().enumerate() {
            row.rank = idx.saturating_add(1);
        }
        rows.truncate(limit);

        Ok(RnaReadConcatemerInspection {
            schema: RNA_READ_CONCATEMER_INSPECTION_SCHEMA.to_string(),
            report_id: report.report_id,
            seq_id: report.seq_id,
            selection,
            selected_record_indices,
            subset_match_count: inspected_count,
            inspected_count,
            suspicious_count,
            strong_count,
            low_query_coverage_count,
            internal_poly_a_count,
            internal_poly_t_count,
            internal_adapter_match_count,
            disjoint_secondary_mapping_count,
            phase1_partial_origin_count,
            multi_gene_fragment_count,
            limit,
            max_secondary_mappings: report.align_config.max_secondary_mappings,
            settings,
            warnings,
            partner_gene_summaries,
            partner_transcript_summaries,
            rows,
        })
    }

    pub fn inspect_rna_read_alignments(
        &self,
        report_id: &str,
        selection: RnaReadHitSelection,
        limit: usize,
    ) -> Result<RnaReadAlignmentInspection, EngineError> {
        self.inspect_rna_read_alignments_with_subset(report_id, selection, limit, None)
    }

    pub fn inspect_rna_read_alignments_with_subset(
        &self,
        report_id: &str,
        selection: RnaReadHitSelection,
        limit: usize,
        subset_spec: Option<RnaReadAlignmentInspectionSubsetSpec>,
    ) -> Result<RnaReadAlignmentInspection, EngineError> {
        if limit == 0 {
            return Err(EngineError {
                code: ErrorCode::InvalidInput,
                message: "RNA-read alignment inspection requires --limit >= 1".to_string(),

                cause_chain: vec![],
            });
        }
        let subset_spec = Self::normalize_rna_read_alignment_inspection_subset_spec(subset_spec);
        let report = self.get_rna_read_report(report_id)?;
        let splicing_view = self
            .build_splicing_expert_view(&report.seq_id, report.seed_feature_id, report.scope)
            .ok();
        let transcript_template_lengths = splicing_view
            .as_ref()
            .map(|splicing| {
                splicing
                    .transcripts
                    .iter()
                    .map(|transcript| {
                        (
                            transcript.transcript_id.clone(),
                            transcript
                                .exons
                                .iter()
                                .map(|exon| {
                                    exon.end_1based
                                        .saturating_sub(exon.start_1based)
                                        .saturating_add(1)
                                })
                                .sum::<usize>(),
                        )
                    })
                    .collect::<BTreeMap<_, _>>()
            })
            .unwrap_or_default();
        let mut ranked_rows = report
            .hits
            .iter()
            .filter(|hit| Self::include_rna_read_hit_by_selection(hit, selection))
            .filter(|hit| {
                Self::rna_read_interpretation_hit_matches_score_bin(
                    hit,
                    subset_spec.score_density_variant,
                    subset_spec.score_density_seed_filter_override.as_ref(),
                    subset_spec.score_bin_index,
                    subset_spec.score_bin_count,
                )
            })
            .filter_map(|hit| {
                let mapping = hit.best_mapping.as_ref()?;
                let rank = Self::rna_read_retention_rank(hit);
                let (mapped_exon_support, mapped_junction_support) = splicing_view
                    .as_ref()
                    .map(|splicing| {
                        Self::collect_mapped_support_attribution_rows(mapping, splicing)
                    })
                    .unwrap_or_default();
                let aligned_target_length_bp = mapping
                    .target_end_offset_0based_exclusive
                    .saturating_sub(mapping.target_start_offset_0based);
                let target_length_bp = transcript_template_lengths
                    .get(&mapping.transcript_id)
                    .copied()
                    .unwrap_or(aligned_target_length_bp.max(1));
                let full_length = Self::classify_rna_read_full_length_for_mapping(
                    mapping,
                    target_length_bp,
                    report.align_config.min_identity_fraction,
                );
                Some((
                    rank,
                    RnaReadAlignmentInspectionRow {
                        rank: 0,
                        record_index: hit.record_index,
                        header_id: hit.header_id.clone(),
                        phase1_primary_transcript_id: Self::primary_phase1_transcript_id(hit)
                            .to_string(),
                        seed_chain_transcript_id: hit.seed_chain_transcript_id.clone(),
                        exon_path_transcript_id: hit.exon_path_transcript_id.clone(),
                        transcript_exon_path: hit.transcript_exon_path.clone(),
                        exon_path: hit.exon_path.clone(),
                        exon_transitions_confirmed: hit.exon_transitions_confirmed,
                        exon_transitions_total: hit.exon_transitions_total,
                        selected_strand: hit.strand_diagnostics.selected_strand.clone(),
                        reverse_complement_applied: hit.reverse_complement_applied,
                        alignment_effect: Self::alignment_effect_for_hit(hit, mapping),
                        transcript_id: mapping.transcript_id.clone(),
                        transcript_label: mapping.transcript_label.clone(),
                        strand: mapping.strand.clone(),
                        alignment_mode: mapping.alignment_mode,
                        target_start_1based: mapping.target_start_1based,
                        target_end_1based: mapping.target_end_1based,
                        target_length_bp,
                        score: mapping.score,
                        identity_fraction: mapping.identity_fraction,
                        query_coverage_fraction: mapping.query_coverage_fraction,
                        target_coverage_fraction: full_length.target_coverage_fraction,
                        full_length_exact: full_length.full_length_exact,
                        full_length_near: full_length.full_length_near,
                        full_length_strict: full_length.full_length_strict,
                        secondary_mapping_count: hit.secondary_mappings.len(),
                        seed_hit_fraction: hit.seed_hit_fraction,
                        weighted_seed_hit_fraction: hit.weighted_seed_hit_fraction,
                        passed_seed_filter: hit.passed_seed_filter,
                        msa_eligible: hit.msa_eligible,
                        origin_class: hit.origin_class,
                        mapped_exon_support,
                        mapped_junction_support,
                    },
                ))
            })
            .collect::<Vec<_>>();
        ranked_rows.sort_by(|left, right| right.0.cmp(&left.0));
        let aligned_count = ranked_rows.len();
        let mut rows = ranked_rows
            .into_iter()
            .enumerate()
            .map(|(idx, (_, mut row))| {
                row.rank = idx + 1;
                row
            })
            .collect::<Vec<_>>();
        rows.retain(|row| {
            Self::rna_read_alignment_inspection_matches_filter(
                row,
                subset_spec.effect_filter,
                &subset_spec.selected_record_indices,
            ) && Self::rna_read_alignment_inspection_matches_search(row, &subset_spec.search)
        });
        rows.sort_by(|left, right| {
            Self::compare_rna_read_alignment_inspection_rows(left, right, subset_spec.sort_key)
        });
        let subset_match_count = rows.len();
        rows.truncate(limit);
        Ok(RnaReadAlignmentInspection {
            schema: RNA_READ_ALIGNMENT_INSPECTION_SCHEMA.to_string(),
            report_id: report.report_id,
            seq_id: report.seq_id,
            selection,
            row_count: rows.len(),
            aligned_count,
            subset_match_count,
            limit,
            subset_spec,
            align_min_identity_fraction: report.align_config.min_identity_fraction,
            max_secondary_mappings: report.align_config.max_secondary_mappings,
            rows,
        })
    }

    pub fn inspect_rna_read_alignment_detail(
        &self,
        report_id: &str,
        record_index: usize,
    ) -> Result<RnaReadPairwiseAlignmentDetail, EngineError> {
        let report = self.get_rna_read_report(report_id)?;
        let hit = report
            .hits
            .iter()
            .find(|row| row.record_index == record_index)
            .ok_or_else(|| EngineError {
                code: ErrorCode::NotFound,
                message: format!(
                    "RNA-read report '{}' has no retained row with record_index={}",
                    report.report_id, record_index
                ),

                cause_chain: vec![],
            })?;
        let mapping = hit.best_mapping.as_ref().ok_or_else(|| EngineError {
            code: ErrorCode::NotFound,
            message: format!(
                "RNA-read report '{}' retained row #{} has no stored phase-2 alignment",
                report.report_id,
                record_index + 1
            ),

            cause_chain: vec![],
        })?;
        let dna = self
            .state
            .sequences
            .get(&report.seq_id)
            .ok_or_else(|| EngineError {
                code: ErrorCode::NotFound,
                message: format!("Sequence '{}' not found", report.seq_id),

                cause_chain: vec![],
            })?;
        let (_splicing, transcript_lanes) =
            self.collect_rna_read_report_transcript_lanes(dna, &report)?;
        let template_lane = transcript_lanes
            .iter()
            .find(|lane| lane.transcript_feature_id == mapping.transcript_feature_id)
            .ok_or_else(|| EngineError {
                code: ErrorCode::NotFound,
                message: format!(
                    "Could not rebuild transcript template '{}' for RNA-read report '{}'",
                    mapping.transcript_id, report.report_id
                ),

                cause_chain: vec![],
            })?;
        let template =
            Self::make_transcript_template(dna, template_lane, report.seed_filter.kmer_len);
        if template.sequence.is_empty() {
            return Err(EngineError {
                code: ErrorCode::NotFound,
                message: format!(
                    "Transcript template '{}' is empty for RNA-read alignment detail",
                    mapping.transcript_id
                ),

                cause_chain: vec![],
            });
        }
        let normalized_read = hit
            .sequence
            .as_bytes()
            .iter()
            .map(|base| Self::normalize_nucleotide_base(*base))
            .collect::<Vec<_>>();
        let oriented_query = if mapping.query_reverse_complemented {
            Self::reverse_complement_bytes(&normalized_read)
        } else {
            normalized_read.clone()
        };
        let computed = Self::align_read_to_template_candidates(
            &normalized_read,
            &template,
            &report.align_config,
            report.seed_filter.kmer_len,
        )
        .into_iter()
        .find(|candidate| {
            candidate.mapping.alignment_mode == mapping.alignment_mode
                && candidate.mapping.query_reverse_complemented
                    == mapping.query_reverse_complemented
        })
        .ok_or_else(|| EngineError {
            code: ErrorCode::Internal,
            message: format!(
                "Could not reconstruct phase-2 alignment detail for retained row #{} in report '{}'",
                record_index + 1,
                report.report_id
            ),
            cause_chain: vec![],})?;
        let (aligned_query, aligned_relation, aligned_target, _insertions, _deletions) =
            Self::format_rna_read_alignment_strings(
                &oriented_query,
                &template.sequence,
                &computed.alignment,
            );
        Ok(RnaReadPairwiseAlignmentDetail {
            schema: RNA_READ_ALIGNMENT_DETAIL_SCHEMA.to_string(),
            report_id: report.report_id,
            seq_id: report.seq_id,
            record_index,
            header_id: hit.header_id.clone(),
            transcript_id: computed.mapping.transcript_id.clone(),
            transcript_label: computed.mapping.transcript_label.clone(),
            strand: computed.mapping.strand.clone(),
            alignment_mode: computed.mapping.alignment_mode,
            backend: computed.backend,
            query_length_bp: hit.read_length_bp,
            target_length_bp: template.sequence.len(),
            aligned_query_start_0based: computed.mapping.query_start_0based,
            aligned_query_end_0based_exclusive: computed.mapping.query_end_0based_exclusive,
            aligned_target_start_offset_0based: computed.mapping.target_start_offset_0based,
            aligned_target_end_offset_0based_exclusive: computed
                .mapping
                .target_end_offset_0based_exclusive,
            target_start_1based: computed.mapping.target_start_1based,
            target_end_1based: computed.mapping.target_end_1based,
            aligned_columns: computed.aligned_columns,
            matches: computed.mapping.matches,
            mismatches: computed.mapping.mismatches,
            insertions: computed.insertions,
            deletions: computed.deletions,
            score: computed.mapping.score,
            identity_fraction: computed.mapping.identity_fraction,
            query_coverage_fraction: computed.mapping.query_coverage_fraction,
            target_coverage_fraction: if template.sequence.is_empty() {
                0.0
            } else {
                computed
                    .mapping
                    .target_end_offset_0based_exclusive
                    .saturating_sub(computed.mapping.target_start_offset_0based)
                    as f64
                    / template.sequence.len() as f64
            },
            cigar: computed.cigar.clone(),
            aligned_query,
            aligned_relation,
            aligned_target,
        })
    }

    pub fn export_rna_read_alignments_tsv(
        &self,
        report_id: &str,
        path: &str,
        selection: RnaReadHitSelection,
        limit: Option<usize>,
        selected_record_indices: &[usize],
        subset_spec: Option<&str>,
    ) -> Result<RnaReadAlignmentTsvExport, EngineError> {
        let path = path.trim();
        if path.is_empty() {
            return Err(EngineError {
                code: ErrorCode::InvalidInput,
                message: "RNA-read alignment TSV export requires non-empty path".to_string(),

                cause_chain: vec![],
            });
        }
        if let Some(value) = limit
            && value == 0
        {
            return Err(EngineError {
                code: ErrorCode::InvalidInput,
                message: "RNA-read alignment TSV export requires --limit >= 1".to_string(),

                cause_chain: vec![],
            });
        }
        let report = self.get_rna_read_report(report_id)?;
        let mut inspection = self.inspect_rna_read_alignments(report_id, selection, usize::MAX)?;
        let explicit_record_filter = selected_record_indices
            .iter()
            .copied()
            .collect::<HashSet<_>>();
        if !explicit_record_filter.is_empty() {
            inspection
                .rows
                .retain(|row| explicit_record_filter.contains(&row.record_index));
            inspection.row_count = inspection.rows.len();
            inspection.aligned_count = inspection.row_count;
        }
        if let Some(value) = limit {
            inspection.rows.truncate(value);
            inspection.row_count = inspection.rows.len();
        }
        let file = File::create(path).map_err(|e| EngineError {
            code: ErrorCode::Io,
            message: format!(
                "Could not create RNA-read alignment TSV export '{}': {e}",
                path
            ),

            cause_chain: vec![],
        })?;
        let mut writer = BufWriter::new(file);
        for line in Self::rna_read_alignment_tsv_metadata_lines(
            &report,
            &inspection,
            selection,
            limit,
            selected_record_indices,
            subset_spec,
        ) {
            writeln!(writer, "{line}").map_err(|e| EngineError {
                code: ErrorCode::Io,
                message: format!(
                    "Could not write RNA-read alignment TSV metadata to '{}': {e}",
                    path
                ),

                cause_chain: vec![],
            })?;
        }
        writeln!(
            writer,
            "report_id\tseq_id\trank\trecord_index\theader_id\tphase1_primary_transcript_id\tseed_chain_transcript_id\texon_path_transcript_id\ttranscript_exon_path\texon_path\texon_transitions_confirmed\texon_transitions_total\tselected_strand\treverse_complement_applied\talignment_effect\ttranscript_id\ttranscript_label\tstrand\talignment_mode\ttarget_start_1based\ttarget_end_1based\tscore\tidentity_fraction\tquery_coverage_fraction\ttarget_coverage_fraction\tfull_length_exact\tfull_length_near\tfull_length_strict\tfull_length_class\tsecondary_mapping_count\tseed_hit_fraction\tweighted_seed_hit_fraction\tpassed_seed_filter\tmsa_eligible\torigin_class\tmapped_exon_support\tmapped_junction_support"
        )
        .map_err(|e| EngineError {
            code: ErrorCode::Io,
            message: format!(
                "Could not write RNA-read alignment TSV header to '{}': {e}",
                path
            ),
            cause_chain: vec![],})?;
        for row in &inspection.rows {
            let full_length_class = Self::rna_read_full_length_class_label(
                row.full_length_exact,
                row.full_length_near,
                row.full_length_strict,
            );
            writeln!(
                writer,
                "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{:.6}\t{:.6}\t{:.6}\t{}\t{}\t{}\t{}\t{}\t{:.6}\t{:.6}\t{}\t{}\t{}\t{}\t{}",
                Self::sanitize_tsv_cell(&inspection.report_id),
                Self::sanitize_tsv_cell(&inspection.seq_id),
                row.rank,
                row.record_index,
                Self::sanitize_tsv_cell(&row.header_id),
                Self::sanitize_tsv_cell(&row.phase1_primary_transcript_id),
                Self::sanitize_tsv_cell(&row.seed_chain_transcript_id),
                Self::sanitize_tsv_cell(&row.exon_path_transcript_id),
                Self::sanitize_tsv_cell(&row.transcript_exon_path),
                Self::sanitize_tsv_cell(&row.exon_path),
                row.exon_transitions_confirmed,
                row.exon_transitions_total,
                Self::sanitize_tsv_cell(&row.selected_strand),
                row.reverse_complement_applied,
                row.alignment_effect.as_str(),
                Self::sanitize_tsv_cell(&row.transcript_id),
                Self::sanitize_tsv_cell(&row.transcript_label),
                Self::sanitize_tsv_cell(&row.strand),
                row.alignment_mode.as_str(),
                row.target_start_1based,
                row.target_end_1based,
                row.score,
                row.identity_fraction,
                row.query_coverage_fraction,
                row.target_coverage_fraction,
                row.full_length_exact,
                row.full_length_near,
                row.full_length_strict,
                full_length_class,
                row.secondary_mapping_count,
                row.seed_hit_fraction,
                row.weighted_seed_hit_fraction,
                row.passed_seed_filter,
                row.msa_eligible,
                row.origin_class.as_str(),
                Self::sanitize_tsv_cell(&Self::format_mapped_exon_support_for_tsv(
                    &row.mapped_exon_support
                )),
                Self::sanitize_tsv_cell(&Self::format_mapped_junction_support_for_tsv(
                    &row.mapped_junction_support
                )),
            )
            .map_err(|e| EngineError {
                code: ErrorCode::Io,
                message: format!(
                    "Could not write RNA-read alignment TSV row to '{}': {e}",
                    path
                ),
                cause_chain: vec![],})?;
        }
        writer.flush().map_err(|e| EngineError {
            code: ErrorCode::Io,
            message: format!("Could not flush RNA-read alignment TSV '{}': {e}", path),

            cause_chain: vec![],
        })?;
        Ok(RnaReadAlignmentTsvExport {
            schema: RNA_READ_ALIGNMENT_TSV_EXPORT_SCHEMA.to_string(),
            path: path.to_string(),
            report_id: inspection.report_id,
            selection,
            row_count: inspection.row_count,
            aligned_count: inspection.aligned_count,
            limit,
        })
    }

    pub fn export_rna_read_isoform_triage_tsv(
        &self,
        report_id: &str,
        path: &str,
        selection: RnaReadHitSelection,
        limit: Option<usize>,
        selected_record_indices: &[usize],
        subset_spec: Option<&str>,
        min_identity_fraction: Option<f64>,
        min_query_coverage_fraction: Option<f64>,
        min_confirmed_transition_fraction: Option<f64>,
        max_secondary_mappings: Option<usize>,
    ) -> Result<RnaReadIsoformTriageTsvExport, EngineError> {
        let path = path.trim();
        if path.is_empty() {
            return Err(EngineError::invalid_input(
                "RNA-read isoform triage TSV export requires non-empty path",
            ));
        }
        if let Some(value) = limit
            && value == 0
        {
            return Err(EngineError::invalid_input(
                "RNA-read isoform triage TSV export requires --limit >= 1",
            ));
        }
        let report = self.get_rna_read_report(report_id)?;
        let defaults = Self::default_rna_read_isoform_triage_thresholds(
            report.align_config.min_identity_fraction,
        );
        let thresholds = RnaReadIsoformTriageThresholds {
            min_identity_fraction: Self::validate_optional_fraction(
                min_identity_fraction,
                "--min-identity",
            )?
            .unwrap_or(defaults.min_identity_fraction),
            min_query_coverage_fraction: Self::validate_optional_fraction(
                min_query_coverage_fraction,
                "--min-query-coverage",
            )?
            .unwrap_or(defaults.min_query_coverage_fraction),
            min_confirmed_transition_fraction: Self::validate_optional_fraction(
                min_confirmed_transition_fraction,
                "--min-confirmed-transition-fraction",
            )?
            .unwrap_or(defaults.min_confirmed_transition_fraction),
            max_secondary_mappings: max_secondary_mappings
                .unwrap_or(defaults.max_secondary_mappings),
        };
        let explicit_record_filter = selected_record_indices
            .iter()
            .copied()
            .collect::<HashSet<_>>();
        let file = File::create(path).map_err(|e| {
            EngineError::new(
                ErrorCode::Io,
                format!(
                    "Could not create RNA-read isoform triage TSV export '{}'",
                    path
                ),
            )
            .with_cause(e)
        })?;
        let mut writer = BufWriter::new(file);
        for line in Self::rna_read_isoform_triage_tsv_metadata_lines(
            &report,
            selection,
            limit,
            selected_record_indices,
            subset_spec,
            thresholds,
        ) {
            writeln!(writer, "{line}").map_err(|e| {
                EngineError::new(
                    ErrorCode::Io,
                    format!(
                        "Could not write RNA-read isoform triage TSV metadata to '{}'",
                        path
                    ),
                )
                .with_cause(e)
            })?;
        }
        writeln!(
            writer,
            "report_id\tseq_id\trecord_index\theader_id\ttriage_bin\ttriage_reason\tread_length_bp\tpassed_seed_filter\torigin_class\tphase1_primary_transcript_id\tseed_chain_transcript_id\texon_path_transcript_id\ttranscript_exon_path\tbest_transcript_id\tbest_transcript_label\tbest_strand\talignment_effect\tidentity_fraction\tquery_coverage_fraction\tsecondary_mapping_count\texon_path\texon_transitions_confirmed\texon_transitions_total\tconfirmed_transition_fraction\tseed_hit_fraction\tweighted_seed_hit_fraction\tmsa_eligible"
        )
        .map_err(|e| {
            EngineError::new(
                ErrorCode::Io,
                format!(
                    "Could not write RNA-read isoform triage TSV header to '{}'",
                    path
                ),
            )
            .with_cause(e)
        })?;
        let mut row_count = 0usize;
        let mut bin_counts = BTreeMap::<String, usize>::new();
        for hit in &report.hits {
            if !Self::include_rna_read_hit_by_selection_and_indices(
                hit,
                selection,
                &explicit_record_filter,
            ) {
                continue;
            }
            if let Some(value) = limit
                && row_count >= value
            {
                break;
            }
            let triage = Self::classify_rna_read_isoform_triage_hit(hit, thresholds);
            *bin_counts.entry(triage.0.as_str().to_string()).or_default() += 1;
            let primary_transcript_id = Self::primary_phase1_transcript_id(hit);
            let transition_fraction = Self::rna_read_confirmed_transition_fraction(hit);
            let (best_transcript_id, best_transcript_label, best_strand, alignment_effect) =
                if let Some(mapping) = hit.best_mapping.as_ref() {
                    (
                        mapping.transcript_id.as_str(),
                        mapping.transcript_label.as_str(),
                        mapping.strand.as_str(),
                        Self::alignment_effect_for_hit(hit, mapping).as_str(),
                    )
                } else {
                    ("", "", "", "none")
                };
            let (identity, query_coverage, secondary_mapping_count) =
                if let Some(mapping) = hit.best_mapping.as_ref() {
                    (
                        format!("{:.6}", mapping.identity_fraction),
                        format!("{:.6}", mapping.query_coverage_fraction),
                        hit.secondary_mappings.len().to_string(),
                    )
                } else {
                    (String::new(), String::new(), String::new())
                };
            writeln!(
                writer,
                "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{:.6}\t{:.6}\t{:.6}\t{}",
                Self::sanitize_tsv_cell(&report.report_id),
                Self::sanitize_tsv_cell(&report.seq_id),
                hit.record_index,
                Self::sanitize_tsv_cell(&hit.header_id),
                triage.0.as_str(),
                Self::sanitize_tsv_cell(&triage.1),
                hit.read_length_bp,
                hit.passed_seed_filter,
                hit.origin_class.as_str(),
                Self::sanitize_tsv_cell(primary_transcript_id),
                Self::sanitize_tsv_cell(&hit.seed_chain_transcript_id),
                Self::sanitize_tsv_cell(&hit.exon_path_transcript_id),
                Self::sanitize_tsv_cell(&hit.transcript_exon_path),
                Self::sanitize_tsv_cell(best_transcript_id),
                Self::sanitize_tsv_cell(best_transcript_label),
                Self::sanitize_tsv_cell(best_strand),
                alignment_effect,
                identity,
                query_coverage,
                secondary_mapping_count,
                Self::sanitize_tsv_cell(&hit.exon_path),
                hit.exon_transitions_confirmed,
                hit.exon_transitions_total,
                transition_fraction,
                hit.seed_hit_fraction,
                hit.weighted_seed_hit_fraction,
                hit.msa_eligible,
            )
            .map_err(|e| {
                EngineError::new(
                    ErrorCode::Io,
                    format!("Could not write RNA-read isoform triage TSV row to '{}'", path),
                )
                .with_cause(e)
            })?;
            row_count = row_count.saturating_add(1);
        }
        writer.flush().map_err(|e| {
            EngineError::new(
                ErrorCode::Io,
                format!("Could not flush RNA-read isoform triage TSV '{}'", path),
            )
            .with_cause(e)
        })?;
        Ok(RnaReadIsoformTriageTsvExport {
            schema: RNA_READ_ISOFORM_TRIAGE_TSV_EXPORT_SCHEMA.to_string(),
            path: path.to_string(),
            report_id: report.report_id,
            selection,
            row_count,
            limit,
            min_identity_fraction: thresholds.min_identity_fraction,
            min_query_coverage_fraction: thresholds.min_query_coverage_fraction,
            min_confirmed_transition_fraction: thresholds.min_confirmed_transition_fraction,
            max_secondary_mappings: thresholds.max_secondary_mappings,
            bin_counts,
        })
    }

    fn validate_optional_fraction(
        value: Option<f64>,
        flag: &str,
    ) -> Result<Option<f64>, EngineError> {
        match value {
            Some(value) if value.is_finite() && (0.0..=1.0).contains(&value) => Ok(Some(value)),
            Some(value) => Err(EngineError::invalid_input(format!(
                "{flag} must be a finite fraction between 0 and 1 (got {value})"
            ))),
            None => Ok(None),
        }
    }

    fn rna_read_confirmed_transition_fraction(hit: &RnaReadInterpretationHit) -> f64 {
        if hit.exon_transitions_total == 0 {
            1.0
        } else {
            hit.exon_transitions_confirmed as f64 / hit.exon_transitions_total as f64
        }
    }

    fn default_rna_read_isoform_triage_thresholds(
        min_identity_fraction: f64,
    ) -> RnaReadIsoformTriageThresholds {
        RnaReadIsoformTriageThresholds {
            min_identity_fraction,
            min_query_coverage_fraction: 0.80,
            min_confirmed_transition_fraction: 0.80,
            max_secondary_mappings: 0,
        }
    }

    fn rna_read_isoform_transcript_signals(hit: &RnaReadInterpretationHit) -> BTreeSet<String> {
        [
            Self::primary_phase1_transcript_id(hit),
            hit.seed_chain_transcript_id.as_str(),
            hit.exon_path_transcript_id.as_str(),
        ]
        .into_iter()
        .map(str::trim)
        .filter(|value| !value.is_empty())
        .map(ToOwned::to_owned)
        .collect()
    }

    fn classify_rna_read_isoform_triage_hit(
        hit: &RnaReadInterpretationHit,
        thresholds: RnaReadIsoformTriageThresholds,
    ) -> (RnaReadIsoformTriageBin, String) {
        if !hit.passed_seed_filter {
            return (
                RnaReadIsoformTriageBin::OffTargetOrBadSeed,
                "seed filter failed".to_string(),
            );
        }
        if matches!(
            hit.origin_class,
            RnaReadOriginClass::RoiReverseStrandLocalBlock
                | RnaReadOriginClass::TpFamilyAmbiguous
                | RnaReadOriginClass::BackgroundLikely
        ) {
            return (
                RnaReadIsoformTriageBin::OffTargetOrBadSeed,
                format!("origin_class={}", hit.origin_class.as_str()),
            );
        }
        let Some(mapping) = hit.best_mapping.as_ref() else {
            return (
                RnaReadIsoformTriageBin::GeneSupportedNoIsoformCall,
                "seed-supported read has no phase-2 transcript alignment".to_string(),
            );
        };
        let transition_fraction = Self::rna_read_confirmed_transition_fraction(hit);
        let transcript_signals = Self::rna_read_isoform_transcript_signals(hit);
        let all_transcript_signals_match = !transcript_signals.is_empty()
            && transcript_signals
                .iter()
                .all(|transcript_id| transcript_id == &mapping.transcript_id);
        let has_conflicting_transcript_signal = transcript_signals
            .iter()
            .any(|transcript_id| transcript_id != &mapping.transcript_id);
        let secondary_mapping_count = hit.secondary_mappings.len();
        let alignment_effect = Self::alignment_effect_for_hit(hit, mapping);

        if all_transcript_signals_match
            && mapping.identity_fraction >= thresholds.min_identity_fraction
            && mapping.query_coverage_fraction >= thresholds.min_query_coverage_fraction
            && transition_fraction >= thresholds.min_confirmed_transition_fraction
            && secondary_mapping_count <= thresholds.max_secondary_mappings
            && hit.origin_class == RnaReadOriginClass::TargetCoherent
        {
            return (
                RnaReadIsoformTriageBin::KnownIsoformConfirmed,
                "phase-1 transcript, phase-2 alignment, seed, transition, and ambiguity gates agree"
                    .to_string(),
            );
        }

        if has_conflicting_transcript_signal
            || secondary_mapping_count > thresholds.max_secondary_mappings
            || alignment_effect == RnaReadAlignmentEffect::ReassignedTranscript
        {
            return (
                RnaReadIsoformTriageBin::KnownIsoformAmbiguous,
                format!(
                    "known-transcript evidence is not unique (signals={}, secondary_mappings={}, alignment_effect={})",
                    transcript_signals.into_iter().collect::<Vec<_>>().join(","),
                    secondary_mapping_count,
                    alignment_effect.as_str()
                ),
            );
        }

        (
            RnaReadIsoformTriageBin::GeneSupportedNoIsoformCall,
            format!(
                "gene-supported read does not satisfy isoform-confirmation gates (identity={:.3}, query_coverage={:.3}, transition_fraction={:.3}, origin_class={})",
                mapping.identity_fraction,
                mapping.query_coverage_fraction,
                transition_fraction,
                hit.origin_class.as_str()
            ),
        )
    }

    pub(super) fn alignment_scatter_color_hex(
        score: isize,
        min_score: isize,
        max_score: isize,
    ) -> String {
        let t = if max_score <= min_score {
            0.5
        } else {
            ((score - min_score) as f64 / (max_score - min_score) as f64).clamp(0.0, 1.0)
        };
        let low = (37u8, 99u8, 235u8);
        let high = (220u8, 38u8, 38u8);
        let mix = |a: u8, b: u8| -> u8 { (a as f64 + (b as f64 - a as f64) * t).round() as u8 };
        let r = mix(low.0, high.0);
        let g = mix(low.1, high.1);
        let b = mix(low.2, high.2);
        format!("#{r:02x}{g:02x}{b:02x}")
    }

    fn render_rna_read_alignment_dotplot_svg_text(
        report: &RnaReadInterpretationReport,
        selection: RnaReadHitSelection,
        points: &[RnaReadAlignmentScatterPoint],
        total_points: usize,
        max_points: usize,
        min_score: isize,
        max_score: isize,
    ) -> String {
        let width = 960.0f64;
        let height = 620.0f64;
        let margin_left = 72.0f64;
        let margin_right = 28.0f64;
        let margin_top = 58.0f64;
        let margin_bottom = 72.0f64;
        let chart_left = margin_left;
        let chart_right = width - margin_right;
        let chart_top = margin_top;
        let chart_bottom = height - margin_bottom;
        let chart_width = (chart_right - chart_left).max(1.0);
        let chart_height = (chart_bottom - chart_top).max(1.0);
        let identity_threshold = report.align_config.min_identity_fraction.clamp(0.0, 1.0);

        let mut svg = String::new();
        svg.push_str(&format!(
            "<svg xmlns=\"http://www.w3.org/2000/svg\" width=\"{width:.0}\" height=\"{height:.0}\" viewBox=\"0 0 {width:.0} {height:.0}\">\n"
        ));
        svg.push_str("<rect x=\"0\" y=\"0\" width=\"100%\" height=\"100%\" fill=\"#ffffff\"/>\n");
        svg.push_str(&format!(
            "<text x=\"{x:.1}\" y=\"24\" font-family=\"monospace\" font-size=\"15\" fill=\"#111827\">{title}</text>\n",
            x = chart_left,
            title = Self::escape_svg_text(&format!(
                "RNA-read alignment dotplot (coverage vs identity): {}",
                report.report_id
            ))
        ));
        svg.push_str(&format!(
            "<text x=\"{x:.1}\" y=\"40\" font-family=\"monospace\" font-size=\"11\" fill=\"#4b5563\">{subtitle}</text>\n",
            x = chart_left,
            subtitle = Self::escape_svg_text(&format!(
                "selection={} rendered_points={} total_points={} max_points={} min_identity={:.3} score_range=[{}, {}]",
                selection.as_str(),
                points.len(),
                total_points,
                max_points,
                identity_threshold,
                min_score,
                max_score
            ))
        ));

        for tick in [0.0f64, 0.25, 0.50, 0.75, 1.0] {
            let x = chart_left + tick * chart_width;
            let y = chart_bottom - tick * chart_height;
            svg.push_str(&format!(
                "<line x1=\"{x:.2}\" y1=\"{top:.2}\" x2=\"{x:.2}\" y2=\"{bottom:.2}\" stroke=\"#e5e7eb\" stroke-width=\"1\"/>\n",
                top = chart_top,
                bottom = chart_bottom
            ));
            svg.push_str(&format!(
                "<line x1=\"{left:.2}\" y1=\"{y:.2}\" x2=\"{right:.2}\" y2=\"{y:.2}\" stroke=\"#e5e7eb\" stroke-width=\"1\"/>\n",
                left = chart_left,
                right = chart_right
            ));
            svg.push_str(&format!(
                "<text x=\"{x:.2}\" y=\"{label_y:.2}\" text-anchor=\"middle\" font-family=\"monospace\" font-size=\"10\" fill=\"#6b7280\">{tick:.2}</text>\n",
                label_y = chart_bottom + 16.0
            ));
            svg.push_str(&format!(
                "<text x=\"{label_x:.2}\" y=\"{y_plus:.2}\" text-anchor=\"end\" font-family=\"monospace\" font-size=\"10\" fill=\"#6b7280\">{tick:.2}</text>\n",
                label_x = chart_left - 8.0,
                y_plus = y + 3.0
            ));
        }

        svg.push_str(&format!(
            "<rect x=\"{x:.2}\" y=\"{y:.2}\" width=\"{w:.2}\" height=\"{h:.2}\" fill=\"none\" stroke=\"#9ca3af\" stroke-width=\"1.2\"/>\n",
            x = chart_left,
            y = chart_top,
            w = chart_width,
            h = chart_height
        ));
        svg.push_str(&format!(
            "<line x1=\"{left:.2}\" y1=\"{y:.2}\" x2=\"{right:.2}\" y2=\"{y:.2}\" stroke=\"#ef4444\" stroke-width=\"1\" stroke-dasharray=\"4 3\"/>\n",
            left = chart_left,
            right = chart_right,
            y = chart_bottom - identity_threshold * chart_height
        ));
        svg.push_str(&format!(
            "<text x=\"{x:.2}\" y=\"{y:.2}\" font-family=\"monospace\" font-size=\"10\" fill=\"#b91c1c\">min identity={:.3}</text>\n",
            identity_threshold,
            x = chart_right - 180.0,
            y = chart_bottom - identity_threshold * chart_height - 6.0
        ));
        svg.push_str(&format!(
            "<text x=\"{x:.2}\" y=\"{y:.2}\" text-anchor=\"middle\" font-family=\"monospace\" font-size=\"11\" fill=\"#111827\">query coverage fraction</text>\n",
            x = (chart_left + chart_right) * 0.5,
            y = height - 24.0
        ));
        svg.push_str(&format!(
            "<text x=\"18\" y=\"{y:.2}\" transform=\"rotate(-90 18 {y:.2})\" text-anchor=\"middle\" font-family=\"monospace\" font-size=\"11\" fill=\"#111827\">identity fraction</text>\n",
            y = (chart_top + chart_bottom) * 0.5
        ));

        for point in points {
            let coverage = point.query_coverage_fraction.clamp(0.0, 1.0);
            let identity = point.identity_fraction.clamp(0.0, 1.0);
            let x = chart_left + coverage * chart_width;
            let y = chart_bottom - identity * chart_height;
            let color = Self::alignment_scatter_color_hex(point.score, min_score, max_score);
            svg.push_str(&format!(
                "<circle cx=\"{x:.2}\" cy=\"{y:.2}\" r=\"2.3\" fill=\"{color}\" fill-opacity=\"0.72\" stroke=\"#0f172a\" stroke-opacity=\"0.20\" stroke-width=\"0.35\"><title>{tip}</title></circle>\n",
                tip = Self::escape_svg_text(&format!(
                    "record={} tx={} score={} identity={:.4} coverage={:.4} header={}",
                    point.record_index,
                    point.transcript_id,
                    point.score,
                    point.identity_fraction,
                    point.query_coverage_fraction,
                    point.header_id
                ))
            ));
        }

        svg.push_str("</svg>\n");
        svg
    }

    pub fn export_rna_read_alignment_dotplot_svg(
        &self,
        report_id: &str,
        path: &str,
        selection: RnaReadHitSelection,
        max_points: usize,
    ) -> Result<RnaReadAlignmentDotplotSvgExport, EngineError> {
        let report = self.get_rna_read_report(report_id)?;
        let path = path.trim();
        if path.is_empty() {
            return Err(EngineError {
                code: ErrorCode::InvalidInput,
                message: "RNA-read alignment dotplot export requires non-empty path".to_string(),

                cause_chain: vec![],
            });
        }
        if max_points == 0 {
            return Err(EngineError {
                code: ErrorCode::InvalidInput,
                message: "RNA-read alignment dotplot export requires max_points >= 1".to_string(),

                cause_chain: vec![],
            });
        }

        let mut points = report
            .hits
            .iter()
            .filter(|hit| Self::include_rna_read_hit_by_selection(hit, selection))
            .filter_map(|hit| {
                let mapping = hit.best_mapping.as_ref()?;
                Some(RnaReadAlignmentScatterPoint {
                    rank: Self::rna_read_retention_rank(hit),
                    record_index: hit.record_index,
                    header_id: hit.header_id.clone(),
                    transcript_id: mapping.transcript_id.clone(),
                    identity_fraction: mapping.identity_fraction,
                    query_coverage_fraction: mapping.query_coverage_fraction,
                    score: mapping.score,
                })
            })
            .collect::<Vec<_>>();
        points.sort_by(|left, right| right.rank.cmp(&left.rank));
        let point_count = points.len();
        if points.len() > max_points {
            points.truncate(max_points);
        }
        let rendered_point_count = points.len();
        let min_score = points.iter().map(|point| point.score).min().unwrap_or(0);
        let max_score = points.iter().map(|point| point.score).max().unwrap_or(0);
        let svg = Self::render_rna_read_alignment_dotplot_svg_text(
            &report,
            selection,
            &points,
            point_count,
            max_points,
            min_score,
            max_score,
        );
        std::fs::write(path, svg).map_err(|e| EngineError {
            code: ErrorCode::Io,
            message: format!(
                "Could not write RNA-read alignment dotplot SVG '{}': {e}",
                path
            ),

            cause_chain: vec![],
        })?;
        Ok(RnaReadAlignmentDotplotSvgExport {
            schema: RNA_READ_ALIGNMENT_DOTPLOT_SVG_EXPORT_SCHEMA.to_string(),
            path: path.to_string(),
            report_id: report.report_id,
            selection,
            point_count,
            rendered_point_count,
            max_points,
            min_score,
            max_score,
        })
    }

    pub(super) fn parse_exon_path(path: &str) -> (Vec<usize>, Vec<char>) {
        if path.trim().is_empty() {
            return (vec![], vec![]);
        }
        let mut ordinals = Vec::<usize>::new();
        let mut transitions = Vec::<char>::new();
        let mut current = String::new();
        for ch in path.chars() {
            if ch.is_ascii_digit() {
                current.push(ch);
                continue;
            }
            if ch == ':' || ch == '-' || ch == '_' {
                if current.is_empty() {
                    continue;
                }
                if let Ok(value) = current.parse::<usize>() {
                    ordinals.push(value);
                    transitions.push(ch);
                }
                current.clear();
                continue;
            }
            if !current.is_empty() {
                if let Ok(value) = current.parse::<usize>() {
                    ordinals.push(value);
                }
                current.clear();
            }
        }
        if !current.is_empty()
            && let Ok(value) = current.parse::<usize>()
        {
            ordinals.push(value);
        }
        while transitions.len() > ordinals.len().saturating_sub(1) {
            let _ = transitions.pop();
        }
        (ordinals, transitions)
    }

    pub fn export_rna_read_exon_paths_tsv(
        &self,
        report_id: &str,
        path: &str,
        selection: RnaReadHitSelection,
        selected_record_indices: &[usize],
        subset_spec: Option<&str>,
    ) -> Result<RnaReadExonPathsExport, EngineError> {
        let report = self.get_rna_read_report(report_id)?;
        let path = path.trim();
        if path.is_empty() {
            return Err(EngineError {
                code: ErrorCode::InvalidInput,
                message: "RNA-read exon-path export requires non-empty path".to_string(),

                cause_chain: vec![],
            });
        }
        let file = File::create(path).map_err(|e| EngineError {
            code: ErrorCode::Io,
            message: format!("Could not create RNA-read exon-path export '{}': {e}", path),

            cause_chain: vec![],
        })?;
        let mut writer = BufWriter::new(file);
        for line in Self::rna_read_tsv_common_metadata_lines(
            &report,
            selection,
            selected_record_indices,
            subset_spec,
        ) {
            writeln!(writer, "{line}").map_err(|e| EngineError {
                code: ErrorCode::Io,
                message: format!(
                    "Could not write RNA-read exon-path export metadata to '{}': {e}",
                    path
                ),

                cause_chain: vec![],
            })?;
        }
        writeln!(
            writer,
            "report_id\tseq_id\trecord_index\theader_id\tsource_byte_offset\tread_length_bp\tseed_hit_fraction\tweighted_seed_hit_fraction\tweighted_matched_kmers\tseed_chain_transcript_id\tseed_chain_support_kmers\tseed_chain_support_fraction\tseed_median_transcript_gap\tseed_transcript_gap_count\tmatched_kmers\ttested_kmers\tpassed_seed_filter\treverse_complement_applied\torigin_class\torigin_reason\torigin_confidence\tstrand_confidence\tmsa_eligible\tmsa_eligibility_reason\texon_path_transcript_id\ttranscript_exon_path\texon_path\texon_transitions_confirmed\texon_transitions_total\tbest_transcript_id\tbest_alignment_mode\tbest_strand\tbest_target_start_1based\tbest_target_end_1based\tbest_identity_fraction\tbest_query_coverage_fraction"
        )
        .map_err(|e| EngineError {
            code: ErrorCode::Io,
            message: format!(
                "Could not write RNA-read exon-path export header to '{}': {e}",
                path
            ),
            cause_chain: vec![],})?;
        let explicit_record_filter = selected_record_indices
            .iter()
            .copied()
            .collect::<HashSet<_>>();
        let mut row_count = 0usize;
        for hit in &report.hits {
            if !Self::include_rna_read_hit_by_selection_and_indices(
                hit,
                selection,
                &explicit_record_filter,
            ) {
                continue;
            }
            let (
                best_transcript_id,
                best_alignment_mode,
                best_strand,
                best_target_start_1based,
                best_target_end_1based,
                best_identity_fraction,
                best_query_coverage_fraction,
            ) = if let Some(best) = &hit.best_mapping {
                (
                    best.transcript_id.as_str(),
                    best.alignment_mode.as_str(),
                    best.strand.as_str(),
                    best.target_start_1based.to_string(),
                    best.target_end_1based.to_string(),
                    format!("{:.6}", best.identity_fraction),
                    format!("{:.6}", best.query_coverage_fraction),
                )
            } else {
                (
                    "none",
                    "none",
                    "none",
                    String::new(),
                    String::new(),
                    String::new(),
                    String::new(),
                )
            };
            let row = [
                Self::sanitize_tsv_cell(&report.report_id),
                Self::sanitize_tsv_cell(&report.seq_id),
                hit.record_index.to_string(),
                Self::sanitize_tsv_cell(&hit.header_id),
                hit.source_byte_offset.to_string(),
                hit.read_length_bp.to_string(),
                format!("{:.6}", hit.seed_hit_fraction),
                format!("{:.6}", hit.weighted_seed_hit_fraction),
                format!("{:.6}", hit.weighted_matched_kmers),
                Self::sanitize_tsv_cell(&hit.seed_chain_transcript_id),
                hit.seed_chain_support_kmers.to_string(),
                format!("{:.6}", hit.seed_chain_support_fraction),
                format!("{:.6}", hit.seed_median_transcript_gap),
                hit.seed_transcript_gap_count.to_string(),
                hit.matched_kmers.to_string(),
                hit.tested_kmers.to_string(),
                hit.passed_seed_filter.to_string(),
                hit.reverse_complement_applied.to_string(),
                Self::sanitize_tsv_cell(hit.origin_class.as_str()),
                Self::sanitize_tsv_cell(&hit.origin_reason),
                format!("{:.6}", hit.origin_confidence),
                format!("{:.6}", hit.strand_confidence),
                hit.msa_eligible.to_string(),
                Self::sanitize_tsv_cell(&hit.msa_eligibility_reason),
                Self::sanitize_tsv_cell(&hit.exon_path_transcript_id),
                Self::sanitize_tsv_cell(&hit.transcript_exon_path),
                Self::sanitize_tsv_cell(&hit.exon_path),
                hit.exon_transitions_confirmed.to_string(),
                hit.exon_transitions_total.to_string(),
                Self::sanitize_tsv_cell(best_transcript_id),
                Self::sanitize_tsv_cell(best_alignment_mode),
                Self::sanitize_tsv_cell(best_strand),
                best_target_start_1based,
                best_target_end_1based,
                best_identity_fraction,
                best_query_coverage_fraction,
            ]
            .join("\t");
            writeln!(writer, "{row}").map_err(|e| EngineError {
                code: ErrorCode::Io,
                message: format!("Could not write RNA-read exon-path row to '{}': {e}", path),

                cause_chain: vec![],
            })?;
            row_count = row_count.saturating_add(1);
        }
        writer.flush().map_err(|e| EngineError {
            code: ErrorCode::Io,
            message: format!("Could not flush RNA-read exon-path export '{}': {e}", path),

            cause_chain: vec![],
        })?;
        Ok(RnaReadExonPathsExport {
            schema: RNA_READ_EXON_PATHS_EXPORT_SCHEMA.to_string(),
            path: path.to_string(),
            report_id: report.report_id,
            selection,
            row_count,
        })
    }

    pub fn export_rna_read_exon_abundance_tsv(
        &self,
        report_id: &str,
        path: &str,
        selection: RnaReadHitSelection,
        selected_record_indices: &[usize],
        subset_spec: Option<&str>,
    ) -> Result<RnaReadExonAbundanceExport, EngineError> {
        let report = self.get_rna_read_report(report_id)?;
        let path = path.trim();
        if path.is_empty() {
            return Err(EngineError {
                code: ErrorCode::InvalidInput,
                message: "RNA-read exon-abundance export requires non-empty path".to_string(),

                cause_chain: vec![],
            });
        }
        let file = File::create(path).map_err(|e| EngineError {
            code: ErrorCode::Io,
            message: format!(
                "Could not create RNA-read exon-abundance export '{}': {e}",
                path
            ),

            cause_chain: vec![],
        })?;
        let mut writer = BufWriter::new(file);
        for line in Self::rna_read_tsv_common_metadata_lines(
            &report,
            selection,
            selected_record_indices,
            subset_spec,
        ) {
            writeln!(writer, "{line}").map_err(|e| EngineError {
                code: ErrorCode::Io,
                message: format!(
                    "Could not write RNA-read exon-abundance metadata to '{}': {e}",
                    path
                ),

                cause_chain: vec![],
            })?;
        }
        writeln!(
            writer,
            "report_id\tseq_id\tselection\trow_kind\texon_ordinal\tfrom_exon_ordinal\tto_exon_ordinal\tsupport_read_count\tsupport_fraction\tconfirmed_read_count\tconfirmed_fraction\tunconfirmed_read_count\tunconfirmed_fraction"
        )
        .map_err(|e| EngineError {
            code: ErrorCode::Io,
            message: format!(
                "Could not write RNA-read exon-abundance header to '{}': {e}",
                path
            ),
            cause_chain: vec![],})?;
        let mut exon_counts = BTreeMap::<usize, usize>::new();
        let mut transition_counts = BTreeMap::<(usize, usize), (usize, usize)>::new();
        let explicit_record_filter = selected_record_indices
            .iter()
            .copied()
            .collect::<HashSet<_>>();
        let mut selected_read_count = 0usize;
        for hit in &report.hits {
            if !Self::include_rna_read_hit_by_selection_and_indices(
                hit,
                selection,
                &explicit_record_filter,
            ) {
                continue;
            }
            selected_read_count = selected_read_count.saturating_add(1);
            let (ordinals, transitions) = Self::parse_exon_path(&hit.exon_path);
            if ordinals.is_empty() {
                continue;
            }
            let mut touched = BTreeSet::<usize>::new();
            for exon_ordinal in ordinals.iter().copied() {
                touched.insert(exon_ordinal);
            }
            for exon_ordinal in touched {
                *exon_counts.entry(exon_ordinal).or_insert(0) += 1;
            }
            for (idx, transition) in transitions.iter().enumerate() {
                if idx + 1 >= ordinals.len() {
                    break;
                }
                if *transition == '_' {
                    continue;
                }
                let pair = (ordinals[idx], ordinals[idx + 1]);
                let entry = transition_counts.entry(pair).or_insert((0, 0));
                entry.1 = entry.1.saturating_add(1);
                if *transition == ':' {
                    entry.0 = entry.0.saturating_add(1);
                }
            }
        }
        let denominator = selected_read_count.max(1) as f64;
        for (exon_ordinal, count) in &exon_counts {
            let support_fraction = *count as f64 / denominator;
            writeln!(
                writer,
                "{}\t{}\t{}\texon\t{}\t\t\t{}\t{:.6}\t\t\t\t",
                Self::sanitize_tsv_cell(&report.report_id),
                Self::sanitize_tsv_cell(&report.seq_id),
                selection.as_str(),
                exon_ordinal,
                count,
                support_fraction,
            )
            .map_err(|e| EngineError {
                code: ErrorCode::Io,
                message: format!("Could not write exon-abundance row to '{}': {e}", path),

                cause_chain: vec![],
            })?;
        }
        for ((from_exon, to_exon), (confirmed, total)) in &transition_counts {
            let support_fraction = *total as f64 / denominator;
            let confirmed_fraction = *confirmed as f64 / denominator;
            let unconfirmed = total.saturating_sub(*confirmed);
            let unconfirmed_fraction = unconfirmed as f64 / denominator;
            writeln!(
                writer,
                "{}\t{}\t{}\ttransition\t\t{}\t{}\t{}\t{:.6}\t{}\t{:.6}\t{}\t{:.6}",
                Self::sanitize_tsv_cell(&report.report_id),
                Self::sanitize_tsv_cell(&report.seq_id),
                selection.as_str(),
                from_exon,
                to_exon,
                total,
                support_fraction,
                confirmed,
                confirmed_fraction,
                unconfirmed,
                unconfirmed_fraction,
            )
            .map_err(|e| EngineError {
                code: ErrorCode::Io,
                message: format!(
                    "Could not write transition-abundance row to '{}': {e}",
                    path
                ),

                cause_chain: vec![],
            })?;
        }
        writer.flush().map_err(|e| EngineError {
            code: ErrorCode::Io,
            message: format!(
                "Could not flush RNA-read exon-abundance export '{}': {e}",
                path
            ),

            cause_chain: vec![],
        })?;
        Ok(RnaReadExonAbundanceExport {
            schema: RNA_READ_EXON_ABUNDANCE_EXPORT_SCHEMA.to_string(),
            path: path.to_string(),
            report_id: report.report_id,
            selection,
            selected_read_count,
            exon_row_count: exon_counts.len(),
            transition_row_count: transition_counts.len(),
        })
    }

    fn validated_rna_read_dexseq_bins<'a>(
        report: &'a RnaReadInterpretationReport,
    ) -> Result<&'a [RnaReadExonicPartBin], EngineError> {
        if report.exonic_part_bins.is_empty() {
            return Err(EngineError {
                code: ErrorCode::InvalidInput,
                message: format!(
                    "RNA-read report '{}' predates DEXSeq export; re-run alignment to persist the exonic-part bin table",
                    report.report_id
                ),
                cause_chain: vec![],
            });
        }

        let mut global_ordinals = BTreeSet::<usize>::new();
        let mut parts_by_gene = BTreeMap::<String, Vec<&RnaReadExonicPartBin>>::new();
        for bin in &report.exonic_part_bins {
            if bin.global_ordinal == 0
                || bin.exonic_part_number == 0
                || bin.gene_id.trim().is_empty()
                || bin.start_1based == 0
                || bin.end_1based < bin.start_1based
            {
                return Err(EngineError {
                    code: ErrorCode::InvalidInput,
                    message: format!(
                        "RNA-read report '{}' contains an invalid persisted DEXSeq exonic-part bin",
                        report.report_id
                    ),
                    cause_chain: vec![],
                });
            }
            if !global_ordinals.insert(bin.global_ordinal) {
                return Err(EngineError {
                    code: ErrorCode::InvalidInput,
                    message: format!(
                        "RNA-read report '{}' contains duplicate DEXSeq global ordinal {}",
                        report.report_id, bin.global_ordinal
                    ),
                    cause_chain: vec![],
                });
            }
            parts_by_gene
                .entry(bin.gene_id.clone())
                .or_default()
                .push(bin);
        }
        if global_ordinals
            .iter()
            .copied()
            .ne(1..=global_ordinals.len())
        {
            return Err(EngineError {
                code: ErrorCode::InvalidInput,
                message: format!(
                    "RNA-read report '{}' has a non-contiguous DEXSeq global-ordinal table",
                    report.report_id
                ),
                cause_chain: vec![],
            });
        }
        for (gene_id, parts) in &mut parts_by_gene {
            parts.sort_by_key(|bin| (bin.start_1based, bin.end_1based, bin.global_ordinal));
            for (index, bin) in parts.iter().enumerate() {
                if bin.exonic_part_number != index + 1 {
                    return Err(EngineError {
                        code: ErrorCode::InvalidInput,
                        message: format!(
                            "RNA-read report '{}' has non-contiguous DEXSeq part numbering for aggregate gene '{}'",
                            report.report_id, gene_id
                        ),
                        cause_chain: vec![],
                    });
                }
            }
        }
        Ok(&report.exonic_part_bins)
    }

    fn ordered_rna_read_dexseq_bin_groups(
        bins: &[RnaReadExonicPartBin],
    ) -> Vec<(String, Vec<&RnaReadExonicPartBin>)> {
        let mut grouped = BTreeMap::<String, Vec<&RnaReadExonicPartBin>>::new();
        for bin in bins {
            grouped.entry(bin.gene_id.clone()).or_default().push(bin);
        }
        let mut groups = grouped.into_iter().collect::<Vec<_>>();
        for (_, parts) in &mut groups {
            parts.sort_by_key(|bin| {
                (
                    bin.exonic_part_number,
                    bin.start_1based,
                    bin.end_1based,
                    bin.global_ordinal,
                )
            });
        }
        groups.sort_by(|(left_gene, left_parts), (right_gene, right_parts)| {
            let left_start = left_parts
                .iter()
                .map(|bin| bin.start_1based)
                .min()
                .unwrap_or(usize::MAX);
            let right_start = right_parts
                .iter()
                .map(|bin| bin.start_1based)
                .min()
                .unwrap_or(usize::MAX);
            left_start
                .cmp(&right_start)
                .then_with(|| left_gene.cmp(right_gene))
        });
        groups
    }

    fn sanitize_rna_read_dexseq_gff_attribute(value: &str) -> String {
        value
            .replace('\\', "\\\\")
            .replace('"', "\\\"")
            .replace(['\t', '\r', '\n'], " ")
    }

    fn sanitize_rna_read_dexseq_seqname(value: &str) -> String {
        let value = value.trim();
        if value.is_empty() {
            return "GENtle_sequence".to_string();
        }
        value
            .chars()
            .map(|ch| if ch.is_whitespace() { '_' } else { ch })
            .collect()
    }

    pub fn export_rna_read_dexseq_annotation_gff(
        &self,
        report_id: &str,
        path: &str,
    ) -> Result<RnaReadDexseqAnnotationGffExport, EngineError> {
        let report = self.get_rna_read_report(report_id)?;
        let bins = Self::validated_rna_read_dexseq_bins(&report)?;
        let path = path.trim();
        if path.is_empty() {
            return Err(EngineError {
                code: ErrorCode::InvalidInput,
                message: "RNA-read DEXSeq annotation export requires non-empty path".to_string(),
                cause_chain: vec![],
            });
        }
        let groups = Self::ordered_rna_read_dexseq_bin_groups(bins);
        let file = File::create(path).map_err(|e| EngineError {
            code: ErrorCode::Io,
            message: format!("Could not create RNA-read DEXSeq GFF '{}': {e}", path),
            cause_chain: vec![],
        })?;
        let mut writer = BufWriter::new(file);
        let seqname = Self::sanitize_rna_read_dexseq_seqname(&report.seq_id);
        for (gene_id, parts) in &groups {
            let gene_start = parts.iter().map(|bin| bin.start_1based).min().unwrap_or(1);
            let gene_end = parts
                .iter()
                .map(|bin| bin.end_1based)
                .max()
                .unwrap_or(gene_start);
            let strands = parts
                .iter()
                .map(|bin| bin.strand.as_str())
                .filter(|strand| *strand == "+" || *strand == "-")
                .collect::<BTreeSet<_>>();
            let strand = if strands.len() == 1 {
                strands.into_iter().next().unwrap_or(".")
            } else {
                "."
            };
            writeln!(
                writer,
                "{}\tGENtle_dexseq\taggregate_gene\t{}\t{}\t.\t{}\t.\tgene_id \"{}\"",
                seqname,
                gene_start,
                gene_end,
                strand,
                Self::sanitize_rna_read_dexseq_gff_attribute(gene_id),
            )
            .map_err(|e| EngineError {
                code: ErrorCode::Io,
                message: format!(
                    "Could not write RNA-read DEXSeq gene row to '{}': {e}",
                    path
                ),
                cause_chain: vec![],
            })?;
            for bin in parts {
                writeln!(
                    writer,
                    "{}\tGENtle_dexseq\texonic_part\t{}\t{}\t.\t{}\t.\ttranscripts \"{}\"; exonic_part_number \"{:03}\"; gene_id \"{}\"",
                    seqname,
                    bin.start_1based,
                    bin.end_1based,
                    bin.strand,
                    Self::sanitize_rna_read_dexseq_gff_attribute(&bin.transcripts.join("+")),
                    bin.exonic_part_number,
                    Self::sanitize_rna_read_dexseq_gff_attribute(&bin.gene_id),
                )
                .map_err(|e| EngineError {
                    code: ErrorCode::Io,
                    message: format!(
                        "Could not write RNA-read DEXSeq exonic-part row to '{}': {e}",
                        path
                    ),
                    cause_chain: vec![],
                })?;
            }
        }
        writer.flush().map_err(|e| EngineError {
            code: ErrorCode::Io,
            message: format!("Could not flush RNA-read DEXSeq GFF '{}': {e}", path),
            cause_chain: vec![],
        })?;
        Ok(RnaReadDexseqAnnotationGffExport {
            schema: RNA_READ_DEXSEQ_ANNOTATION_GFF_EXPORT_SCHEMA.to_string(),
            path: path.to_string(),
            report_id: report.report_id.clone(),
            seq_id: report.seq_id.clone(),
            row_count: groups.len().saturating_add(bins.len()),
            aggregate_gene_count: groups.len(),
            exonic_part_count: bins.len(),
        })
    }

    pub fn export_rna_read_dexseq_counts_tsv(
        &self,
        report_id: &str,
        path: &str,
        selection: RnaReadHitSelection,
        selected_record_indices: &[usize],
        subset_spec: Option<&str>,
    ) -> Result<RnaReadDexseqCountsTsvExport, EngineError> {
        let report = self.get_rna_read_report(report_id)?;
        let bins = Self::validated_rna_read_dexseq_bins(&report)?;
        let path = path.trim();
        if path.is_empty() {
            return Err(EngineError {
                code: ErrorCode::InvalidInput,
                message: "RNA-read DEXSeq count export requires non-empty path".to_string(),
                cause_chain: vec![],
            });
        }
        let groups = Self::ordered_rna_read_dexseq_bin_groups(bins);
        let bins_by_ordinal = bins
            .iter()
            .map(|bin| (bin.global_ordinal, bin))
            .collect::<HashMap<_, _>>();
        let explicit_record_filter = selected_record_indices
            .iter()
            .copied()
            .collect::<HashSet<_>>();
        let mut counts_by_ordinal = HashMap::<usize, usize>::new();
        let mut selected_read_count = 0usize;
        let ambiguous_count = 0usize;
        let mut empty_count = 0usize;
        let mut lowaqual_count = 0usize;
        let mut notaligned_count = 0usize;
        for hit in &report.hits {
            if !Self::include_rna_read_hit_by_selection_and_indices(
                hit,
                selection,
                &explicit_record_filter,
            ) {
                continue;
            }
            selected_read_count = selected_read_count.saturating_add(1);
            if !hit.passed_seed_filter {
                lowaqual_count = lowaqual_count.saturating_add(1);
            }
            if hit.best_mapping.is_none() {
                notaligned_count = notaligned_count.saturating_add(1);
            }
            let (ordinals, _) = Self::parse_exon_path(&hit.exon_path);
            if ordinals.is_empty() {
                empty_count = empty_count.saturating_add(1);
                continue;
            }
            let touched = ordinals.into_iter().collect::<BTreeSet<_>>();
            if let Some(unknown_ordinal) = touched
                .iter()
                .find(|ordinal| !bins_by_ordinal.contains_key(ordinal))
            {
                return Err(EngineError {
                    code: ErrorCode::InvalidInput,
                    message: format!(
                        "RNA-read report '{}' has exon_path ordinal {} without a matching persisted DEXSeq bin",
                        report.report_id, unknown_ordinal
                    ),
                    cause_chain: vec![],
                });
            }
            for ordinal in touched {
                *counts_by_ordinal.entry(ordinal).or_insert(0) += 1;
            }
        }

        let file = File::create(path).map_err(|e| EngineError {
            code: ErrorCode::Io,
            message: format!(
                "Could not create RNA-read DEXSeq count table '{}': {e}",
                path
            ),
            cause_chain: vec![],
        })?;
        let mut writer = BufWriter::new(file);
        for (_, parts) in &groups {
            for bin in parts {
                writeln!(
                    writer,
                    "{}:E{:03}\t{}",
                    bin.gene_id,
                    bin.exonic_part_number,
                    counts_by_ordinal
                        .get(&bin.global_ordinal)
                        .copied()
                        .unwrap_or(0),
                )
                .map_err(|e| EngineError {
                    code: ErrorCode::Io,
                    message: format!(
                        "Could not write RNA-read DEXSeq count row to '{}': {e}",
                        path
                    ),
                    cause_chain: vec![],
                })?;
            }
        }
        for (label, count) in [
            ("_ambiguous", ambiguous_count),
            ("_empty", empty_count),
            ("_ambiguous_readpair", 0),
            ("_lowaqual", lowaqual_count),
            ("_notaligned", notaligned_count),
        ] {
            writeln!(writer, "{label}\t{count}").map_err(|e| EngineError {
                code: ErrorCode::Io,
                message: format!(
                    "Could not write RNA-read DEXSeq special row to '{}': {e}",
                    path
                ),
                cause_chain: vec![],
            })?;
        }
        writer.flush().map_err(|e| EngineError {
            code: ErrorCode::Io,
            message: format!(
                "Could not flush RNA-read DEXSeq count table '{}': {e}",
                path
            ),
            cause_chain: vec![],
        })?;

        let mut selected_record_indices = selected_record_indices.to_vec();
        selected_record_indices.sort_unstable();
        selected_record_indices.dedup();
        Ok(RnaReadDexseqCountsTsvExport {
            schema: RNA_READ_DEXSEQ_COUNTS_TSV_EXPORT_SCHEMA.to_string(),
            path: path.to_string(),
            report_id: report.report_id.clone(),
            selection,
            selected_record_indices,
            subset_spec: subset_spec.map(str::to_string),
            selected_read_count,
            row_count: bins.len().saturating_add(5),
            aggregate_gene_count: groups.len(),
            exonic_part_count: bins.len(),
            ambiguous_count,
            empty_count,
            ambiguous_readpair_count: 0,
            lowaqual_count,
            notaligned_count,
        })
    }

    pub fn verify_rna_read_dexseq_exports(
        &self,
        report_id: &str,
        gff_path: &str,
        counts_path: &str,
        selection: RnaReadHitSelection,
        selected_record_indices: &[usize],
        subset_spec: Option<&str>,
        r_library_paths: &[String],
    ) -> Result<RnaReadDexseqVerification, EngineError> {
        self.verify_rna_read_dexseq_exports_with_program(
            report_id,
            gff_path,
            counts_path,
            selection,
            selected_record_indices,
            subset_spec,
            r_library_paths,
            "Rscript",
            RNA_READ_DEXSEQ_VERIFY_TIMEOUT,
            RNA_READ_DEXSEQ_VERIFY_TIMEOUT,
        )
    }

    #[allow(clippy::too_many_arguments)]
    pub(crate) fn verify_rna_read_dexseq_exports_with_program(
        &self,
        report_id: &str,
        gff_path: &str,
        counts_path: &str,
        selection: RnaReadHitSelection,
        selected_record_indices: &[usize],
        subset_spec: Option<&str>,
        r_library_paths: &[String],
        rscript_program: &str,
        preflight_timeout: std::time::Duration,
        verifier_timeout: std::time::Duration,
    ) -> Result<RnaReadDexseqVerification, EngineError> {
        let annotation_export = self.export_rna_read_dexseq_annotation_gff(report_id, gff_path)?;
        let counts_export = self.export_rna_read_dexseq_counts_tsv(
            report_id,
            counts_path,
            selection,
            selected_record_indices,
            subset_spec,
        )?;

        let mut seen_library_paths = BTreeSet::new();
        let r_library_paths_requested = r_library_paths
            .iter()
            .map(|path| path.trim())
            .filter(|path| !path.is_empty())
            .filter(|path| seen_library_paths.insert((*path).to_string()))
            .map(str::to_string)
            .collect::<Vec<_>>();
        let rscript_dependency = Self::probe_region_command_dependency_with_program(
            "Rscript",
            rscript_program,
            "command",
            true,
            &["--version"],
            preflight_timeout,
        );
        let rscript_available = rscript_dependency.status == "present";
        let packages = RNA_READ_DEXSEQ_VERIFY_REQUIRED_R_PACKAGES
            .iter()
            .map(|package| ((*package).to_string(), true))
            .collect::<Vec<_>>();
        let package_probe = Self::probe_region_r_package_dependencies_with_program(
            &packages,
            rscript_available,
            &r_library_paths_requested,
            rscript_program,
            preflight_timeout,
        );
        let mut dependency_checks = vec![rscript_dependency];
        dependency_checks.extend(package_probe.dependencies);

        let mut command_tokens = vec![
            "Rscript".to_string(),
            RNA_READ_DEXSEQ_VERIFY_HELPER.to_string(),
            annotation_export.path.clone(),
            counts_export.path.clone(),
        ];
        command_tokens.extend(r_library_paths_requested.iter().cloned());
        let command = command_tokens
            .iter()
            .map(|token| Self::rna_read_batch_shell_quote(token))
            .collect::<Vec<_>>()
            .join(" ");
        let base_result = RnaReadDexseqVerification {
            schema: RNA_READ_DEXSEQ_VERIFICATION_SCHEMA.to_string(),
            report_id: report_id.to_string(),
            annotation_export,
            counts_export,
            dependency_checks,
            r_library_paths_requested,
            r_library_paths_checked: package_probe.library_paths_checked,
            command,
            verifier_status: String::new(),
            verifier_stdout_summary: None,
            verifier_detail: None,
        };

        if base_result
            .dependency_checks
            .iter()
            .any(|row| row.required && row.status != "present")
        {
            let mut result = base_result;
            result.verifier_status = if result
                .dependency_checks
                .iter()
                .any(|row| row.status == "timed_out")
            {
                "dependency_timed_out".to_string()
            } else if result
                .dependency_checks
                .iter()
                .any(|row| matches!(row.status.as_str(), "missing" | "unchecked"))
            {
                "dependency_missing".to_string()
            } else {
                "dependency_probe_failed".to_string()
            };
            result.verifier_detail = Some(
                result
                    .dependency_checks
                    .iter()
                    .filter(|row| row.required && row.status != "present")
                    .map(|row| {
                        let detail = row
                            .detail
                            .as_deref()
                            .map(str::trim)
                            .filter(|detail| !detail.is_empty())
                            .map(|detail| format!(": {detail}"))
                            .unwrap_or_default();
                        format!("{} [{}]{}", row.name, row.status, detail)
                    })
                    .collect::<Vec<_>>()
                    .join("; "),
            );
            return Ok(result);
        }

        let args = command_tokens[1..].to_vec();
        let verifier_output =
            Self::probe_region_bounded_command_output(rscript_program, &args, verifier_timeout);
        let mut result = base_result;
        match verifier_output {
            Ok(output) => {
                let stdout = String::from_utf8_lossy(&output.stdout);
                let stderr = String::from_utf8_lossy(&output.stderr);
                let summary = stdout
                    .lines()
                    .map(str::trim)
                    .find(|line| line.starts_with("DEXSEQ_OK "))
                    .map(str::to_string);
                if output.status.success() {
                    if let Some(summary) = summary {
                        result.verifier_status = "verified".to_string();
                        result.verifier_stdout_summary = Some(summary);
                    } else {
                        result.verifier_status = "verification_failed".to_string();
                        result.verifier_detail = Some(
                            "DEXSeq verifier exited successfully without a DEXSEQ_OK summary"
                                .to_string(),
                        );
                    }
                } else {
                    result.verifier_status = "verification_failed".to_string();
                    result.verifier_detail = stdout
                        .lines()
                        .chain(stderr.lines())
                        .map(str::trim)
                        .find(|line| line.starts_with("DEXSEQ_FAIL ") || !line.is_empty())
                        .map(str::to_string)
                        .or_else(|| {
                            Some(format!(
                                "DEXSeq verifier exited with status {}",
                                output.status
                            ))
                        });
                }
            }
            Err(
                crate::engine::probe_regions::planning_backend::ProbeRegionBoundedCommandError::TimedOut {
                    elapsed_ms,
                },
            ) => {
                result.verifier_status = "verification_timed_out".to_string();
                result.verifier_detail = Some(format!(
                    "DEXSeq verifier timed out after {elapsed_ms} ms"
                ));
            }
            Err(
                crate::engine::probe_regions::planning_backend::ProbeRegionBoundedCommandError::Spawn {
                    message,
                    ..
                },
            ) => {
                result.verifier_status = "verification_failed".to_string();
                result.verifier_detail =
                    Some(format!("Could not start DEXSeq verifier: {message}"));
            }
            Err(
                crate::engine::probe_regions::planning_backend::ProbeRegionBoundedCommandError::Poll(
                    error,
                ),
            ) => {
                result.verifier_status = "verification_failed".to_string();
                result.verifier_detail =
                    Some(format!("Could not monitor DEXSeq verifier: {error}"));
            }
        }
        Ok(result)
    }

    pub(super) fn derive_score_density_bins_from_report(
        report: &RnaReadInterpretationReport,
    ) -> (Vec<u64>, bool) {
        if !report.score_density_bins.is_empty() {
            return (report.score_density_bins.clone(), false);
        }
        let mut bins = vec![0u64; RNA_READ_SCORE_DENSITY_BIN_COUNT];
        for hit in &report.hits {
            let idx = Self::score_density_bin_index(hit.seed_hit_fraction);
            if let Some(bucket) = bins.get_mut(idx) {
                *bucket = bucket.saturating_add(1);
            }
        }
        (bins, true)
    }

    pub(super) fn derive_seed_pass_score_density_bins_from_report(
        report: &RnaReadInterpretationReport,
    ) -> (Vec<u64>, bool) {
        if !report.seed_pass_score_density_bins.is_empty() {
            return (report.seed_pass_score_density_bins.clone(), false);
        }
        let mut bins = vec![0u64; RNA_READ_SCORE_DENSITY_BIN_COUNT];
        for hit in &report.hits {
            if !hit.passed_seed_filter {
                continue;
            }
            let idx = Self::score_density_bin_index(hit.seed_hit_fraction);
            if let Some(bucket) = bins.get_mut(idx) {
                *bucket = bucket.saturating_add(1);
            }
        }
        (bins, true)
    }

    pub(crate) fn replay_rna_read_hit_passes_seed_filter(
        hit: &RnaReadInterpretationHit,
        seed_filter: &RnaReadSeedFilterConfig,
    ) -> bool {
        Self::seed_filter_passes(
            hit.seed_hit_fraction,
            hit.weighted_seed_hit_fraction,
            hit.tested_kmers,
            hit.matched_kmers,
            hit.seed_chain_support_fraction,
            hit.seed_median_transcript_gap,
            hit.seed_transcript_gap_count,
            hit.exon_transitions_confirmed,
            hit.exon_transitions_total,
            seed_filter,
        )
    }

    pub(crate) fn rna_read_hit_matches_score_density_variant(
        hit: &RnaReadInterpretationHit,
        variant: RnaReadScoreDensityVariant,
        seed_filter_override: Option<&RnaReadSeedFilterConfig>,
    ) -> bool {
        match variant {
            RnaReadScoreDensityVariant::AllScored => true,
            RnaReadScoreDensityVariant::CompositeSeedGate => hit.passed_seed_filter,
            RnaReadScoreDensityVariant::RetainedReplayCurrentControls => seed_filter_override
                .is_some_and(|seed_filter| {
                    Self::replay_rna_read_hit_passes_seed_filter(hit, seed_filter)
                }),
        }
    }

    pub(crate) fn derive_replayed_score_density_bins_from_report(
        report: &RnaReadInterpretationReport,
        seed_filter: &RnaReadSeedFilterConfig,
    ) -> Vec<u64> {
        let mut bins = vec![0u64; RNA_READ_SCORE_DENSITY_BIN_COUNT];
        for hit in &report.hits {
            if !Self::replay_rna_read_hit_passes_seed_filter(hit, seed_filter) {
                continue;
            }
            let idx = Self::score_density_bin_index(hit.seed_hit_fraction);
            if let Some(bucket) = bins.get_mut(idx) {
                *bucket = bucket.saturating_add(1);
            }
        }
        bins
    }

    pub(crate) fn score_density_bins_for_report_with_override(
        report: &RnaReadInterpretationReport,
        variant: RnaReadScoreDensityVariant,
        seed_filter_override: Option<&RnaReadSeedFilterConfig>,
    ) -> (Vec<u64>, bool) {
        match variant {
            RnaReadScoreDensityVariant::AllScored => {
                Self::derive_score_density_bins_from_report(report)
            }
            RnaReadScoreDensityVariant::CompositeSeedGate => {
                Self::derive_seed_pass_score_density_bins_from_report(report)
            }
            RnaReadScoreDensityVariant::RetainedReplayCurrentControls => (
                seed_filter_override
                    .map(|seed_filter| {
                        Self::derive_replayed_score_density_bins_from_report(report, seed_filter)
                    })
                    .unwrap_or_default(),
                true,
            ),
        }
    }

    pub(super) fn escape_svg_text(raw: &str) -> String {
        raw.replace('&', "&amp;")
            .replace('<', "&lt;")
            .replace('>', "&gt;")
            .replace('"', "&quot;")
            .replace('\'', "&apos;")
    }

    fn format_score_density_count_compact(count: u64) -> String {
        if count >= 1_000_000 {
            let value = count as f64 / 1_000_000.0;
            if value >= 10.0 {
                format!("{value:.0}M")
            } else {
                format!("{value:.1}M")
            }
        } else if count >= 1_000 {
            let value = count as f64 / 1_000.0;
            if value >= 10.0 {
                format!("{value:.0}k")
            } else {
                format!("{value:.1}k")
            }
        } else {
            count.to_string()
        }
    }

    pub(super) fn render_rna_read_score_density_svg_text(
        report: &RnaReadInterpretationReport,
        bins: &[u64],
        scale: RnaReadScoreDensityScale,
        variant: RnaReadScoreDensityVariant,
        seed_filter_override: Option<&RnaReadSeedFilterConfig>,
    ) -> String {
        let width = 960.0f64;
        let height = 300.0f64;
        let margin_left = 56.0f64;
        let margin_right = 24.0f64;
        let margin_top = 66.0f64;
        let margin_bottom = 40.0f64;
        let axis_bottom = height - margin_bottom;
        let plot_top = margin_top + 16.0;
        let plot_height = (axis_bottom - plot_top).max(1.0);
        let chart_left = margin_left;
        let chart_right = width - margin_right;
        let chart_width = (chart_right - chart_left).max(1.0);
        let max_count = bins.iter().copied().max().unwrap_or(0);
        let max_scaled = if scale == RnaReadScoreDensityScale::Log {
            (max_count as f64 + 1.0).ln().max(1.0)
        } else {
            (max_count.max(1)) as f64
        };
        let threshold = report.seed_filter.min_seed_hit_fraction.clamp(0.0, 1.0);
        let threshold_x = chart_left + chart_width * threshold;
        let bar_count = bins.len().max(1);
        let bin_width = chart_width / bar_count as f64;
        let scale_text = if scale == RnaReadScoreDensityScale::Log {
            "log(1+count)"
        } else {
            "linear count"
        };
        let variant_text = match variant {
            RnaReadScoreDensityVariant::AllScored => "all scored reads",
            RnaReadScoreDensityVariant::CompositeSeedGate => "composite seed-gate reads",
            RnaReadScoreDensityVariant::RetainedReplayCurrentControls => {
                "retained replay under current controls"
            }
        };
        let title = format!("RNA-read seed-hit score density ({scale_text}; {variant_text})");
        let subtitle = format!(
            "report={} | reads={} seed-passed={} aligned={}",
            report.report_id,
            report.read_count_total,
            report.read_count_seed_passed,
            report.read_count_aligned
        );
        let provenance = format!(
            "profile={} mode={} scope={} origin={} variant={} | {}{}",
            report.profile.as_str(),
            report.report_mode.as_str(),
            report.scope.as_str(),
            report.origin_mode.as_str(),
            variant.as_str(),
            Self::rna_read_seed_filter_summary(&report.seed_filter),
            seed_filter_override
                .map(|seed_filter| format!(
                    " | replay_seed_filter={}",
                    Self::rna_read_seed_filter_summary(seed_filter)
                ))
                .unwrap_or_default(),
        );
        let bins_source = match variant {
            RnaReadScoreDensityVariant::AllScored => {
                if report.score_density_bins.is_empty() {
                    "score-density bins derived from retained hits"
                } else {
                    "score-density bins stored in report"
                }
            }
            RnaReadScoreDensityVariant::CompositeSeedGate => {
                if report.seed_pass_score_density_bins.is_empty() {
                    "composite-gate score-density bins derived from retained hits"
                } else {
                    "composite-gate score-density bins stored in report"
                }
            }
            RnaReadScoreDensityVariant::RetainedReplayCurrentControls => {
                "retained-replay score-density bins derived from retained hits under current controls"
            }
        };

        let mut svg = String::new();
        svg.push_str(&format!(
            "<svg xmlns=\"http://www.w3.org/2000/svg\" width=\"{width:.0}\" height=\"{height:.0}\" viewBox=\"0 0 {width:.0} {height:.0}\">\n"
        ));
        svg.push_str("<rect x=\"0\" y=\"0\" width=\"100%\" height=\"100%\" fill=\"#ffffff\"/>\n");
        svg.push_str(&format!(
            "<text x=\"{x:.1}\" y=\"22\" font-family=\"monospace\" font-size=\"14\" fill=\"#111827\">{title}</text>\n",
            x = chart_left,
            title = Self::escape_svg_text(&title)
        ));
        svg.push_str(&format!(
            "<text x=\"{x:.1}\" y=\"36\" font-family=\"monospace\" font-size=\"11\" fill=\"#4b5563\">{subtitle}</text>\n",
            x = chart_left,
            subtitle = Self::escape_svg_text(&subtitle)
        ));
        svg.push_str(&format!(
            "<text x=\"{x:.1}\" y=\"50\" font-family=\"monospace\" font-size=\"10\" fill=\"#4b5563\">{provenance}</text>\n",
            x = chart_left,
            provenance = Self::escape_svg_text(&provenance)
        ));
        svg.push_str(&format!(
            "<text x=\"{x:.1}\" y=\"62\" font-family=\"monospace\" font-size=\"10\" fill=\"#6b7280\">{bins_source}</text>\n",
            x = chart_left,
            bins_source = Self::escape_svg_text(bins_source)
        ));
        svg.push_str(&format!(
            "<rect x=\"{x:.1}\" y=\"{y:.1}\" width=\"{w:.1}\" height=\"{h:.1}\" fill=\"none\" stroke=\"#9ca3af\" stroke-width=\"1\"/>\n",
            x = chart_left,
            y = plot_top,
            w = chart_width,
            h = axis_bottom - plot_top
        ));
        for (idx, count) in bins.iter().enumerate() {
            if *count == 0 {
                continue;
            }
            let x0 = chart_left + idx as f64 * bin_width + 0.6;
            let x1 = if idx + 1 == bins.len() {
                chart_right - 0.6
            } else {
                chart_left + (idx + 1) as f64 * bin_width - 0.6
            };
            if x1 <= x0 {
                continue;
            }
            let scaled = if scale == RnaReadScoreDensityScale::Log {
                (*count as f64 + 1.0).ln()
            } else {
                *count as f64
            };
            let bar_height = (scaled / max_scaled) * plot_height;
            let y = axis_bottom - bar_height;
            svg.push_str(&format!(
                "<rect x=\"{x:.2}\" y=\"{y:.2}\" width=\"{w:.2}\" height=\"{h:.2}\" fill=\"#10b981\"/>\n",
                x = x0,
                y = y,
                w = (x1 - x0).max(0.2),
                h = (axis_bottom - y).max(0.2)
            ));
            if (x1 - x0) >= 22.0 {
                let label =
                    Self::escape_svg_text(&Self::format_score_density_count_compact(*count));
                if bar_height >= 12.0 {
                    svg.push_str(&format!(
                        "<text x=\"{x:.2}\" y=\"{y:.2}\" text-anchor=\"middle\" font-family=\"monospace\" font-size=\"8\" fill=\"#071811\">{label}</text>\n",
                        x = (x0 + x1) * 0.5,
                        y = (y + 8.0).max(plot_top + 8.0),
                    ));
                } else {
                    svg.push_str(&format!(
                        "<text x=\"{x:.2}\" y=\"{y:.2}\" text-anchor=\"middle\" font-family=\"monospace\" font-size=\"8\" fill=\"#121212\">{label}</text>\n",
                        x = (x0 + x1) * 0.5,
                        y = (y - 2.0).max(plot_top + 8.0),
                    ));
                }
            }
        }
        svg.push_str(&format!(
            "<line x1=\"{x1:.1}\" y1=\"{y:.1}\" x2=\"{x2:.1}\" y2=\"{y:.1}\" stroke=\"#6b7280\" stroke-width=\"1\"/>\n",
            x1 = chart_left,
            x2 = chart_right,
            y = axis_bottom
        ));
        svg.push_str(&format!(
            "<line x1=\"{x:.2}\" y1=\"{y1:.1}\" x2=\"{x:.2}\" y2=\"{y2:.1}\" stroke=\"#dc2626\" stroke-width=\"1\"/>\n",
            x = threshold_x,
            y1 = plot_top,
            y2 = axis_bottom
        ));
        svg.push_str(&format!(
            "<text x=\"{x:.2}\" y=\"{y:.1}\" font-family=\"monospace\" font-size=\"10\" fill=\"#dc2626\">{label}</text>\n",
            x = threshold_x + 2.0,
            y = plot_top + 10.0,
            label = format!("{threshold:.2}")
        ));
        svg.push_str(&format!(
            "<text x=\"{x:.1}\" y=\"{y:.1}\" font-family=\"monospace\" font-size=\"10\" fill=\"#6b7280\">0.0</text>\n",
            x = chart_left,
            y = axis_bottom + 14.0
        ));
        svg.push_str(&format!(
            "<text x=\"{x:.1}\" y=\"{y:.1}\" text-anchor=\"end\" font-family=\"monospace\" font-size=\"10\" fill=\"#6b7280\">1.0</text>\n",
            x = chart_right,
            y = axis_bottom + 14.0
        ));
        svg.push_str(&format!(
            "<text x=\"{x:.1}\" y=\"{y:.1}\" font-family=\"monospace\" font-size=\"10\" fill=\"#4b5563\">bins={bins} max_count={max_count} total_scored={total_scored}</text>\n",
            x = chart_left,
            y = height - 8.0,
            bins = bins.len(),
            max_count = max_count,
            total_scored = bins.iter().copied().sum::<u64>()
        ));
        svg.push_str("</svg>\n");
        svg
    }

    pub fn export_rna_read_score_density_svg(
        &self,
        report_id: &str,
        path: &str,
        scale: RnaReadScoreDensityScale,
        variant: RnaReadScoreDensityVariant,
        seed_filter_override: Option<&RnaReadSeedFilterConfig>,
    ) -> Result<RnaReadScoreDensitySvgExport, EngineError> {
        let report = self.get_rna_read_report(report_id)?;
        let path = path.trim();
        if path.is_empty() {
            return Err(EngineError {
                code: ErrorCode::InvalidInput,
                message: "RNA-read score-density SVG export requires non-empty path".to_string(),

                cause_chain: vec![],
            });
        }
        let (bins, derived_from_report_hits_only) =
            Self::score_density_bins_for_report_with_override(
                &report,
                variant,
                seed_filter_override,
            );
        let svg = Self::render_rna_read_score_density_svg_text(
            &report,
            &bins,
            scale,
            variant,
            seed_filter_override,
        );
        std::fs::write(path, svg).map_err(|e| EngineError {
            code: ErrorCode::Io,
            message: format!("Could not write RNA-read score-density SVG to '{path}': {e}"),

            cause_chain: vec![],
        })?;
        Ok(RnaReadScoreDensitySvgExport {
            schema: RNA_READ_SCORE_DENSITY_SVG_EXPORT_SCHEMA.to_string(),
            path: path.to_string(),
            report_id: report.report_id,
            scale,
            variant,
            bin_count: bins.len(),
            max_bin_count: bins.iter().copied().max().unwrap_or(0),
            total_scored_reads: bins.iter().copied().sum::<u64>(),
            derived_from_report_hits_only,
        })
    }

    pub(super) fn sanitize_tsv_cell(raw: &str) -> String {
        raw.replace(['\t', '\n', '\r'], " ")
    }

    pub(crate) fn rna_read_full_length_class_label(
        full_length_exact: bool,
        full_length_near: bool,
        full_length_strict: bool,
    ) -> &'static str {
        if full_length_exact {
            "exact"
        } else if full_length_strict {
            "strict_end"
        } else if full_length_near {
            "near"
        } else {
            "partial"
        }
    }

    fn ordered_window_overlap_summary(window_len: usize, step_bp: usize) -> String {
        let safe_step = step_bp.max(1);
        let overlap_bp = window_len.saturating_sub(safe_step);
        let windows_per_base = (window_len.saturating_add(safe_step).saturating_sub(1)) / safe_step;
        if safe_step == 1 {
            format!(
                "adjacent windows overlap by {overlap_bp} bp; each interior base participates in {windows_per_base} consecutive ordered windows (dense sliding)"
            )
        } else if safe_step < window_len {
            format!(
                "adjacent windows overlap by {overlap_bp} bp; each interior base participates in up to {windows_per_base} consecutive ordered windows (subsampled sliding)"
            )
        } else if safe_step == window_len {
            "adjacent windows do not overlap; each interior base participates in at most 1 ordered window (edge-touching sampling)".to_string()
        } else {
            format!(
                "adjacent windows do not overlap and can leave up to {} bp unsampled between starts; each interior base participates in at most 1 ordered window (sparse sampling)",
                safe_step - window_len
            )
        }
    }

    fn rna_read_seed_filter_summary(seed_filter: &RnaReadSeedFilterConfig) -> String {
        format!(
            "seed_filter: k={} stride={} min_seed_hit_fraction={:.2} min_weighted_seed_hit_fraction={:.2} min_unique_matched_kmers={} max_median_transcript_gap={:.2} min_chain_consistency_fraction={:.2} min_confirmed_exon_transitions={} min_transition_support_fraction={:.2} input_orientation_mode={} input_orientation_label={} poly_t_flip={} poly_t_prefix_min_bp={} | {}",
            seed_filter.kmer_len,
            seed_filter.seed_stride_bp,
            seed_filter.min_seed_hit_fraction,
            seed_filter.min_weighted_seed_hit_fraction,
            seed_filter.min_unique_matched_kmers,
            seed_filter.max_median_transcript_gap,
            seed_filter.min_chain_consistency_fraction,
            seed_filter.min_confirmed_exon_transitions,
            seed_filter.min_transition_support_fraction,
            seed_filter.input_orientation_mode(),
            seed_filter.input_orientation_label(),
            seed_filter.cdna_poly_t_flip_enabled,
            seed_filter.poly_t_prefix_min_bp,
            Self::ordered_window_overlap_summary(
                seed_filter.kmer_len.max(1),
                seed_filter.seed_stride_bp.max(1),
            ),
        )
    }

    fn format_selected_record_indices_for_metadata(selected_record_indices: &[usize]) -> String {
        if selected_record_indices.is_empty() {
            "none".to_string()
        } else {
            selected_record_indices
                .iter()
                .map(|value| value.to_string())
                .collect::<Vec<_>>()
                .join(",")
        }
    }

    fn format_subset_spec_for_metadata(subset_spec: Option<&str>) -> String {
        subset_spec
            .map(str::trim)
            .filter(|value| !value.is_empty())
            .map(Self::sanitize_tsv_cell)
            .unwrap_or_else(|| "none".to_string())
    }

    fn rna_read_tsv_common_metadata_lines(
        report: &RnaReadInterpretationReport,
        selection: RnaReadHitSelection,
        selected_record_indices: &[usize],
        subset_spec: Option<&str>,
    ) -> Vec<String> {
        let target_gene_ids = if report.target_gene_ids.is_empty() {
            "none".to_string()
        } else {
            report.target_gene_ids.join(",")
        };
        vec![
            format!(
                "# report_id={} seq_id={} selection={} selected_record_indices={} subset_spec={}",
                Self::sanitize_tsv_cell(&report.report_id),
                Self::sanitize_tsv_cell(&report.seq_id),
                selection.as_str(),
                Self::format_selected_record_indices_for_metadata(selected_record_indices),
                Self::format_subset_spec_for_metadata(subset_spec),
            ),
            format!(
                "# profile={} report_mode={} input_format={} input_orientation_mode={} input_orientation_label={} scope={} origin_mode={} roi_seed_capture_enabled={} target_gene_ids={}",
                report.profile.as_str(),
                report.report_mode.as_str(),
                report.input_format.as_str(),
                report.seed_filter.input_orientation_mode(),
                report.seed_filter.input_orientation_label(),
                report.scope.as_str(),
                report.origin_mode.as_str(),
                report.roi_seed_capture_enabled,
                Self::sanitize_tsv_cell(&target_gene_ids),
            ),
            format!(
                "# {}",
                Self::rna_read_seed_filter_summary(&report.seed_filter)
            ),
        ]
    }

    fn rna_read_alignment_tsv_metadata_lines(
        report: &RnaReadInterpretationReport,
        inspection: &RnaReadAlignmentInspection,
        selection: RnaReadHitSelection,
        limit: Option<usize>,
        selected_record_indices: &[usize],
        subset_spec: Option<&str>,
    ) -> Vec<String> {
        let limit_text = limit
            .map(|value| value.to_string())
            .unwrap_or_else(|| "all".to_string());
        let mut lines = Self::rna_read_tsv_common_metadata_lines(
            report,
            selection,
            selected_record_indices,
            subset_spec,
        );
        lines[0] = format!(
            "# report_id={} seq_id={} selection={} selected_record_indices={} subset_spec={} limit={} row_count={} aligned_count={}",
            Self::sanitize_tsv_cell(&inspection.report_id),
            Self::sanitize_tsv_cell(&inspection.seq_id),
            selection.as_str(),
            Self::format_selected_record_indices_for_metadata(selected_record_indices),
            Self::format_subset_spec_for_metadata(subset_spec),
            limit_text,
            inspection.row_count,
            inspection.aligned_count,
        );
        lines.push(format!(
            "# align_config: min_identity_fraction={:.2} max_secondary_mappings={}",
            report.align_config.min_identity_fraction, report.align_config.max_secondary_mappings,
        ));
        lines
    }

    fn rna_read_isoform_triage_tsv_metadata_lines(
        report: &RnaReadInterpretationReport,
        selection: RnaReadHitSelection,
        limit: Option<usize>,
        selected_record_indices: &[usize],
        subset_spec: Option<&str>,
        thresholds: RnaReadIsoformTriageThresholds,
    ) -> Vec<String> {
        let limit_text = limit
            .map(|value| value.to_string())
            .unwrap_or_else(|| "all".to_string());
        let mut lines = Self::rna_read_tsv_common_metadata_lines(
            report,
            selection,
            selected_record_indices,
            subset_spec,
        );
        lines[0] = format!(
            "# report_id={} seq_id={} selection={} selected_record_indices={} subset_spec={} limit={}",
            Self::sanitize_tsv_cell(&report.report_id),
            Self::sanitize_tsv_cell(&report.seq_id),
            selection.as_str(),
            Self::format_selected_record_indices_for_metadata(selected_record_indices),
            Self::format_subset_spec_for_metadata(subset_spec),
            limit_text,
        );
        lines.push(format!(
            "# isoform_triage_thresholds: min_identity_fraction={:.3} min_query_coverage_fraction={:.3} min_confirmed_transition_fraction={:.3} max_secondary_mappings={}",
            thresholds.min_identity_fraction,
            thresholds.min_query_coverage_fraction,
            thresholds.min_confirmed_transition_fraction,
            thresholds.max_secondary_mappings,
        ));
        lines.push(
            "# isoform_triage: v1 bins are conservative read-triage labels, not novel-isoform calls or expression values"
                .to_string(),
        );
        lines
    }

    pub fn export_rna_read_sample_sheet(
        &self,
        path: &str,
        seq_id_filter: Option<&str>,
        report_ids: &[String],
        gene_ids: &[String],
        complete_rule: RnaReadGeneSupportCompleteRule,
        append: bool,
    ) -> Result<RnaReadSampleSheetExport, EngineError> {
        let path = path.trim();
        if path.is_empty() {
            return Err(EngineError {
                code: ErrorCode::InvalidInput,
                message: "RNA-read sample sheet export requires non-empty path".to_string(),

                cause_chain: vec![],
            });
        }
        let seq_filter = seq_id_filter
            .map(str::trim)
            .filter(|value| !value.is_empty())
            .map(str::to_ascii_lowercase);
        let store = self.read_rna_read_report_store();
        let mut selected = if report_ids.is_empty() {
            store.reports.values().cloned().collect::<Vec<_>>()
        } else {
            let mut out = Vec::<RnaReadInterpretationReport>::with_capacity(report_ids.len());
            for raw_id in report_ids {
                let normalized = Self::normalize_rna_read_report_id(raw_id)?;
                let Some(report) = store.reports.get(normalized.as_str()) else {
                    return Err(EngineError {
                        code: ErrorCode::NotFound,
                        message: format!("RNA-read report '{}' not found", normalized),

                        cause_chain: vec![],
                    });
                };
                out.push(report.clone());
            }
            out
        };
        if let Some(filter) = seq_filter.as_deref() {
            selected.retain(|report| report.seq_id.eq_ignore_ascii_case(filter));
        }
        if selected.is_empty() {
            return Err(EngineError {
                code: ErrorCode::NotFound,
                message: "No RNA-read reports matched the requested sample-sheet selection"
                    .to_string(),

                cause_chain: vec![],
            });
        }
        selected.sort_by(|left, right| {
            left.seq_id
                .to_ascii_lowercase()
                .cmp(&right.seq_id.to_ascii_lowercase())
                .then(left.generated_at_unix_ms.cmp(&right.generated_at_unix_ms))
                .then(
                    left.report_id
                        .to_ascii_lowercase()
                        .cmp(&right.report_id.to_ascii_lowercase()),
                )
        });

        let existing_nonempty = append
            && std::fs::metadata(path)
                .map(|meta| meta.len() > 0)
                .unwrap_or(false);
        let file = OpenOptions::new()
            .create(true)
            .write(true)
            .truncate(!append)
            .append(append)
            .open(path)
            .map_err(|e| EngineError {
                code: ErrorCode::Io,
                message: format!("Could not open RNA-read sample sheet '{}': {e}", path),

                cause_chain: vec![],
            })?;
        let mut writer = BufWriter::new(file);
        if !existing_nonempty {
            writeln!(
                writer,
                "sample_id\tsample_name\tsample_description\treport_id\tseq_id\tseed_feature_id\tgenerated_at_unix_ms\tinput_path\tprofile\tinput_orientation_mode\tinput_orientation_label\tscope\treport_mode\torigin_mode\ttarget_gene_count\ttarget_gene_ids_json\troi_seed_capture_enabled\tread_count_total\tread_count_seed_passed\tread_count_aligned\tseed_pass_fraction\taligned_fraction\tmean_read_length_bp\tgene_support_requested_gene_ids_json\tgene_support_matched_gene_ids_json\tgene_support_missing_gene_ids_json\tgene_support_complete_rule\tgene_support_aligned_base_count\tgene_support_accepted_target_count\tgene_support_accepted_target_fraction_total\tgene_support_accepted_target_fraction_aligned\tgene_support_fragment_count\tgene_support_complete_count\tgene_support_complete_strict_count\tgene_support_complete_exact_count\tgene_support_mean_assigned_read_length_bp\tgene_support_exon_support_json\tgene_support_exon_pair_support_json\tgene_support_direct_transition_support_json\texon_support_frequencies_json\tjunction_support_frequencies_json\torigin_class_counts_json"
            )
            .map_err(|e| EngineError {
                code: ErrorCode::Io,
                message: format!("Could not write sample-sheet header to '{}': {e}", path),
                cause_chain: vec![],})?;
        }

        for report in &selected {
            let sample_name = Path::new(&report.input_path)
                .file_stem()
                .map(|stem| stem.to_string_lossy().to_string())
                .filter(|value| !value.trim().is_empty())
                .unwrap_or_else(|| report.report_id.clone());
            let sample_description = format!(
                "input={} profile={} scope={}",
                report.input_path,
                report.profile.as_str(),
                report.scope.as_str()
            );
            let seed_pass_fraction = if report.read_count_total == 0 {
                0.0
            } else {
                report.read_count_seed_passed as f64 / report.read_count_total as f64
            };
            let aligned_fraction = if report.read_count_total == 0 {
                0.0
            } else {
                report.read_count_aligned as f64 / report.read_count_total as f64
            };
            let mean_read_length_bp = if report.read_count_total == 0 {
                0.0
            } else {
                Self::sum_read_length_bases(&report.read_length_counts_all) as f64
                    / report.read_count_total as f64
            };
            let (
                gene_support_requested_gene_ids_json,
                gene_support_matched_gene_ids_json,
                gene_support_missing_gene_ids_json,
                gene_support_complete_rule,
                gene_support_aligned_base_count,
                gene_support_accepted_target_count,
                gene_support_accepted_target_fraction_total,
                gene_support_accepted_target_fraction_aligned,
                gene_support_fragment_count,
                gene_support_complete_count,
                gene_support_complete_strict_count,
                gene_support_complete_exact_count,
                gene_support_mean_assigned_read_length_bp,
                gene_support_exon_support_json,
                gene_support_exon_pair_support_json,
                gene_support_direct_transition_support_json,
            ) = if gene_ids.is_empty() {
                (
                    "[]".to_string(),
                    "[]".to_string(),
                    "[]".to_string(),
                    String::new(),
                    0usize,
                    0usize,
                    0.0,
                    0.0,
                    0usize,
                    0usize,
                    0usize,
                    0usize,
                    0.0,
                    "[]".to_string(),
                    "[]".to_string(),
                    "[]".to_string(),
                )
            } else {
                let evaluation = self.evaluate_rna_read_gene_support(
                    &report.report_id,
                    gene_ids,
                    &[],
                    complete_rule,
                )?;
                let summary = Self::build_rna_read_gene_support_summary_from_evaluation(
                    &evaluation,
                    complete_rule,
                );
                let hit_lengths_by_record_index = evaluation
                    .prepared
                    .report
                    .hits
                    .iter()
                    .map(|hit| (hit.record_index, hit.read_length_bp))
                    .collect::<HashMap<_, _>>();
                let accepted_bases = evaluation
                    .accepted_target_record_indices
                    .iter()
                    .filter_map(|record_index| {
                        hit_lengths_by_record_index
                            .get(record_index)
                            .copied()
                            .map(|length_bp| length_bp as u64)
                    })
                    .sum::<u64>();
                let mean_assigned_length = if summary.accepted_target_count == 0 {
                    0.0
                } else {
                    accepted_bases as f64 / summary.accepted_target_count as f64
                };
                (
                    serde_json::to_string(&summary.requested_gene_ids).map_err(|e| EngineError {
                        code: ErrorCode::Internal,
                        message: format!(
                            "Could not serialize gene-support requested_gene_ids for report '{}': {e}",
                            report.report_id
                        ),
                        cause_chain: vec![],})?,
                    serde_json::to_string(&summary.matched_gene_ids).map_err(|e| EngineError {
                        code: ErrorCode::Internal,
                        message: format!(
                            "Could not serialize gene-support matched_gene_ids for report '{}': {e}",
                            report.report_id
                        ),
                        cause_chain: vec![],})?,
                    serde_json::to_string(&summary.missing_gene_ids).map_err(|e| EngineError {
                        code: ErrorCode::Internal,
                        message: format!(
                            "Could not serialize gene-support missing_gene_ids for report '{}': {e}",
                            report.report_id
                        ),
                        cause_chain: vec![],})?,
                    summary.complete_rule.as_str().to_string(),
                    summary.aligned_base_count,
                    summary.accepted_target_count,
                    if report.read_count_total == 0 {
                        0.0
                    } else {
                        summary.accepted_target_count as f64 / report.read_count_total as f64
                    },
                    if summary.aligned_base_count == 0 {
                        0.0
                    } else {
                        summary.accepted_target_count as f64 / summary.aligned_base_count as f64
                    },
                    summary.fragment_count,
                    summary.complete_count,
                    summary.complete_strict_count,
                    summary.complete_exact_count,
                    mean_assigned_length,
                    serde_json::to_string(&summary.all_target.exon_support).map_err(|e| {
                        EngineError {
                            code: ErrorCode::Internal,
                            message: format!(
                                "Could not serialize gene-support exon rows for report '{}': {e}",
                                report.report_id
                            ),
                            cause_chain: vec![],}
                    })?,
                    serde_json::to_string(&summary.all_target.exon_pair_support).map_err(
                        |e| EngineError {
                            code: ErrorCode::Internal,
                            message: format!(
                                "Could not serialize gene-support exon-pair rows for report '{}': {e}",
                                report.report_id
                            ),
                            cause_chain: vec![],},
                    )?,
                    serde_json::to_string(&summary.all_target.direct_transition_support).map_err(
                        |e| EngineError {
                            code: ErrorCode::Internal,
                            message: format!(
                                "Could not serialize gene-support direct-transition rows for report '{}': {e}",
                                report.report_id
                            ),
                            cause_chain: vec![],},
                    )?,
                )
            };
            let exon_json =
                serde_json::to_string(&report.exon_support_frequencies).map_err(|e| {
                    EngineError {
                        code: ErrorCode::Internal,
                        message: format!(
                            "Could not serialize exon support frequencies for report '{}': {e}",
                            report.report_id
                        ),

                        cause_chain: vec![],
                    }
                })?;
            let junction_json = serde_json::to_string(&report.junction_support_frequencies)
                .map_err(|e| EngineError {
                    code: ErrorCode::Internal,
                    message: format!(
                        "Could not serialize junction support frequencies for report '{}': {e}",
                        report.report_id
                    ),

                    cause_chain: vec![],
                })?;
            let target_gene_ids_json =
                serde_json::to_string(&report.target_gene_ids).map_err(|e| EngineError {
                    code: ErrorCode::Internal,
                    message: format!(
                        "Could not serialize target_gene_ids for report '{}': {e}",
                        report.report_id
                    ),

                    cause_chain: vec![],
                })?;
            let origin_class_counts_json = serde_json::to_string(&report.origin_class_counts)
                .map_err(|e| EngineError {
                    code: ErrorCode::Internal,
                    message: format!(
                        "Could not serialize origin_class_counts for report '{}': {e}",
                        report.report_id
                    ),

                    cause_chain: vec![],
                })?;
            writeln!(
                writer,
                "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{:.6}\t{:.6}\t{:.6}\t{}\t{}\t{}\t{}\t{}\t{}\t{:.6}\t{:.6}\t{}\t{}\t{}\t{}\t{:.6}\t{}\t{}\t{}\t{}\t{}\t{}",
                Self::sanitize_tsv_cell(&report.report_id),
                Self::sanitize_tsv_cell(&sample_name),
                Self::sanitize_tsv_cell(&sample_description),
                Self::sanitize_tsv_cell(&report.report_id),
                Self::sanitize_tsv_cell(&report.seq_id),
                report.seed_feature_id,
                report.generated_at_unix_ms,
                Self::sanitize_tsv_cell(&report.input_path),
                report.profile.as_str(),
                report.seed_filter.input_orientation_mode(),
                report.seed_filter.input_orientation_label(),
                report.scope.as_str(),
                report.report_mode.as_str(),
                report.origin_mode.as_str(),
                report.target_gene_ids.len(),
                Self::sanitize_tsv_cell(&target_gene_ids_json),
                report.roi_seed_capture_enabled,
                report.read_count_total,
                report.read_count_seed_passed,
                report.read_count_aligned,
                seed_pass_fraction,
                aligned_fraction,
                mean_read_length_bp,
                Self::sanitize_tsv_cell(&gene_support_requested_gene_ids_json),
                Self::sanitize_tsv_cell(&gene_support_matched_gene_ids_json),
                Self::sanitize_tsv_cell(&gene_support_missing_gene_ids_json),
                Self::sanitize_tsv_cell(&gene_support_complete_rule),
                gene_support_aligned_base_count,
                gene_support_accepted_target_count,
                gene_support_accepted_target_fraction_total,
                gene_support_accepted_target_fraction_aligned,
                gene_support_fragment_count,
                gene_support_complete_count,
                gene_support_complete_strict_count,
                gene_support_complete_exact_count,
                gene_support_mean_assigned_read_length_bp,
                Self::sanitize_tsv_cell(&gene_support_exon_support_json),
                Self::sanitize_tsv_cell(&gene_support_exon_pair_support_json),
                Self::sanitize_tsv_cell(&gene_support_direct_transition_support_json),
                Self::sanitize_tsv_cell(&exon_json),
                Self::sanitize_tsv_cell(&junction_json),
                Self::sanitize_tsv_cell(&origin_class_counts_json),
            )
            .map_err(|e| EngineError {
                code: ErrorCode::Io,
                message: format!(
                    "Could not write RNA-read sample sheet row to '{}': {e}",
                    path
                ),
                cause_chain: vec![],})?;
        }
        writer.flush().map_err(|e| EngineError {
            code: ErrorCode::Io,
            message: format!("Could not flush RNA-read sample sheet '{}': {e}", path),

            cause_chain: vec![],
        })?;
        Ok(RnaReadSampleSheetExport {
            schema: RNA_READ_SAMPLE_SHEET_EXPORT_SCHEMA.to_string(),
            path: path.to_string(),
            report_count: selected.len(),
            appended: append,
            gene_ids: gene_ids.to_vec(),
            complete_rule: match complete_rule {
                RnaReadGeneSupportCompleteRule::Near => {
                    gentle_protocol::RnaReadGeneSupportCompleteRule::Near
                }
                RnaReadGeneSupportCompleteRule::Strict => {
                    gentle_protocol::RnaReadGeneSupportCompleteRule::Strict
                }
                RnaReadGeneSupportCompleteRule::Exact => {
                    gentle_protocol::RnaReadGeneSupportCompleteRule::Exact
                }
            },
        })
    }

    fn rna_read_batch_invalid_input(message: impl Into<String>) -> EngineError {
        EngineError {
            code: ErrorCode::InvalidInput,
            message: message.into(),
            cause_chain: vec![],
        }
    }

    fn rna_read_batch_io_error(path: &Path, action: &str, err: std::io::Error) -> EngineError {
        EngineError {
            code: ErrorCode::Io,
            message: format!("Could not {action} '{}': {err}", path.display()),
            cause_chain: vec![],
        }
    }

    fn rna_read_batch_path_string(path: &Path) -> String {
        path.to_string_lossy().to_string()
    }

    fn rna_read_batch_file_token(raw: &str) -> String {
        let mut out = String::with_capacity(raw.len().max(1));
        for ch in raw.trim().chars() {
            if ch.is_ascii_alphanumeric() || matches!(ch, '_' | '-' | '.') {
                out.push(ch);
            } else {
                out.push('_');
            }
        }
        if out.is_empty() {
            "sample".to_string()
        } else {
            out
        }
    }

    fn rna_read_batch_shell_quote(raw: &str) -> String {
        if raw.is_empty() {
            "''".to_string()
        } else if raw
            .chars()
            .all(|ch| ch.is_ascii_alphanumeric() || matches!(ch, '/' | '.' | '_' | '-' | ':'))
        {
            raw.to_string()
        } else {
            format!("'{}'", raw.replace('\'', "'\\''"))
        }
    }

    fn rna_read_batch_json_string<T: Serialize>(
        value: &T,
        label: &str,
    ) -> Result<String, EngineError> {
        serde_json::to_string(value).map_err(|e| EngineError {
            code: ErrorCode::Internal,
            message: format!("Could not serialize RNA-read batch {label}: {e}"),

            cause_chain: vec![],
        })
    }

    fn write_rna_read_batch_json<T: Serialize>(
        value: &T,
        path: &Path,
        label: &str,
    ) -> Result<(), EngineError> {
        let text = serde_json::to_string_pretty(value).map_err(|e| EngineError {
            code: ErrorCode::Internal,
            message: format!("Could not serialize RNA-read batch {label}: {e}"),

            cause_chain: vec![],
        })?;
        std::fs::write(path, text)
            .map_err(|e| Self::rna_read_batch_io_error(path, "write RNA-read batch JSON", e))
    }

    fn parse_rna_read_batch_manifest(
        manifest_path: &str,
    ) -> Result<Vec<RnaReadBatchManifestRow>, EngineError> {
        let manifest_path = manifest_path.trim();
        if manifest_path.is_empty() {
            return Err(Self::rna_read_batch_invalid_input(
                "rna-reads batch-map requires a non-empty manifest path",
            ));
        }
        let text = std::fs::read_to_string(manifest_path).map_err(|e| EngineError {
            code: ErrorCode::Io,
            message: format!("Could not read RNA-read batch manifest '{manifest_path}': {e}"),

            cause_chain: vec![],
        })?;
        let mut meaningful_lines = text.lines().enumerate().filter(|(_, line)| {
            let trimmed = line.trim();
            !trimmed.is_empty() && !trimmed.starts_with('#')
        });
        let Some((header_index, header_line)) = meaningful_lines.next() else {
            return Err(Self::rna_read_batch_invalid_input(format!(
                "RNA-read batch manifest '{manifest_path}' is empty"
            )));
        };
        let headers = header_line
            .trim_start_matches('\u{feff}')
            .split('\t')
            .map(|value| value.trim().to_ascii_lowercase())
            .collect::<Vec<_>>();
        let header_index_of = |name: &str| headers.iter().position(|header| header == name);
        let sample_id_idx = header_index_of("sample_id").ok_or_else(|| {
            Self::rna_read_batch_invalid_input(
                "RNA-read batch manifest requires a 'sample_id' column",
            )
        })?;
        let input_path_idx = header_index_of("input_path");
        let sra_accession_idx = header_index_of("sra_accession");
        if input_path_idx.is_none() && sra_accession_idx.is_none() {
            return Err(Self::rna_read_batch_invalid_input(
                "RNA-read batch manifest requires either 'input_path' or 'sra_accession' column",
            ));
        }
        let sample_name_idx = header_index_of("sample_name");
        let sample_description_idx = header_index_of("sample_description");
        let report_id_idx = header_index_of("report_id");
        let manifest_dir = Path::new(manifest_path)
            .parent()
            .filter(|path| !path.as_os_str().is_empty())
            .map(Path::to_path_buf)
            .unwrap_or_else(|| PathBuf::from("."));
        let mut rows = Vec::<RnaReadBatchManifestRow>::new();
        for (line_index, line) in meaningful_lines {
            let columns = line.split('\t').collect::<Vec<_>>();
            let field = |idx: Option<usize>| -> Option<String> {
                idx.and_then(|idx| columns.get(idx))
                    .map(|value| value.trim())
                    .filter(|value| !value.is_empty())
                    .map(ToString::to_string)
            };
            let sample_id = columns
                .get(sample_id_idx)
                .map(|value| value.trim())
                .filter(|value| !value.is_empty())
                .ok_or_else(|| {
                    Self::rna_read_batch_invalid_input(format!(
                        "RNA-read batch manifest line {} has empty sample_id",
                        line_index + 1
                    ))
                })?
                .to_string();
            let input_path = field(input_path_idx).map(|raw| {
                let path = Path::new(&raw);
                if path.is_absolute() {
                    raw
                } else {
                    Self::rna_read_batch_path_string(&manifest_dir.join(path))
                }
            });
            let sra_accession = field(sra_accession_idx);
            if input_path.is_none() && sra_accession.is_none() {
                return Err(Self::rna_read_batch_invalid_input(format!(
                    "RNA-read batch manifest line {} sample '{}' needs input_path or sra_accession",
                    line_index + 1,
                    sample_id
                )));
            }
            rows.push(RnaReadBatchManifestRow {
                row_number: line_index.saturating_add(1).max(header_index + 2),
                sample_id,
                sample_name: field(sample_name_idx),
                sample_description: field(sample_description_idx),
                input_path,
                sra_accession,
                report_id: field(report_id_idx),
            });
        }
        if rows.is_empty() {
            return Err(Self::rna_read_batch_invalid_input(format!(
                "RNA-read batch manifest '{manifest_path}' contains no sample rows"
            )));
        }
        Ok(rows)
    }

    fn rna_read_batch_input_path_supported(path: &str) -> bool {
        let lower = path.trim().to_ascii_lowercase();
        lower.ends_with(".fa")
            || lower.ends_with(".fasta")
            || lower.ends_with(".fa.gz")
            || lower.ends_with(".fasta.gz")
    }

    fn rna_read_batch_sra_preparation_row(
        out_dir: &Path,
        row: &RnaReadBatchManifestRow,
    ) -> RnaReadBatchMapSraPreparationRow {
        let sample_token = Self::rna_read_batch_file_token(&row.sample_id);
        let planned_fasta_path = out_dir
            .join("reads")
            .join(format!("{sample_token}.fasta.gz"));
        let planned = Self::rna_read_batch_path_string(&planned_fasta_path);
        let sra = row.sra_accession.clone().unwrap_or_default();
        let command = format!(
            "# Prepare {sra} for GENtle batch-map, then rerun this manifest with input_path={}\nmkdir -p {}\nfasterq-dump --fasta --stdout {} | gzip -c > {}",
            Self::rna_read_batch_shell_quote(&planned),
            Self::rna_read_batch_shell_quote(&Self::rna_read_batch_path_string(
                &out_dir.join("reads")
            )),
            Self::rna_read_batch_shell_quote(&sra),
            Self::rna_read_batch_shell_quote(&planned),
        );
        RnaReadBatchMapSraPreparationRow {
            sample_id: row.sample_id.clone(),
            sra_accession: sra,
            planned_fasta_path: planned,
            preparation_command: command,
        }
    }

    fn build_rna_read_batch_isoform_support_rows(
        sample_id: &str,
        report: &RnaReadInterpretationReport,
        audit: &RnaReadGeneSupportAudit,
    ) -> Result<Vec<RnaReadBatchIsoformSupportRow>, EngineError> {
        let hits_by_record_index = report
            .hits
            .iter()
            .map(|hit| (hit.record_index, hit))
            .collect::<HashMap<_, _>>();
        let mut accumulators = BTreeMap::<
            (String, Option<usize>, String, String),
            RnaReadBatchIsoformAccumulator,
        >::new();
        for row in audit.rows.iter().filter(|row| {
            matches!(
                row.status,
                RnaReadGeneSupportAuditStatus::AcceptedFragment
                    | RnaReadGeneSupportAuditStatus::AcceptedComplete
            )
        }) {
            let gene_id = row.gene_id.clone().unwrap_or_default();
            let transcript_id = row.transcript_id.clone().unwrap_or_default();
            let transcript_label = row.transcript_label.clone().unwrap_or_default();
            let key = (
                gene_id.clone(),
                row.transcript_feature_id,
                transcript_id.clone(),
                transcript_label.clone(),
            );
            let accumulator =
                accumulators
                    .entry(key)
                    .or_insert_with(|| RnaReadBatchIsoformAccumulator {
                        sample_id: sample_id.to_string(),
                        report_id: report.report_id.clone(),
                        seq_id: report.seq_id.clone(),
                        gene_id: gene_id.clone(),
                        transcript_feature_id: row.transcript_feature_id,
                        transcript_id: transcript_id.clone(),
                        transcript_label: transcript_label.clone(),
                        ..Default::default()
                    });
            accumulator.aligned_count = accumulator.aligned_count.saturating_add(1);
            if !row.full_length_near {
                accumulator.fragment_count = accumulator.fragment_count.saturating_add(1);
            }
            if row.full_length_near {
                accumulator.complete_count = accumulator.complete_count.saturating_add(1);
            }
            if row.full_length_strict {
                accumulator.complete_strict_count =
                    accumulator.complete_strict_count.saturating_add(1);
            }
            if row.full_length_exact {
                accumulator.complete_exact_count =
                    accumulator.complete_exact_count.saturating_add(1);
            }
            if let Some(hit) = hits_by_record_index.get(&row.record_index) {
                accumulator.total_read_length_bp = accumulator
                    .total_read_length_bp
                    .saturating_add(hit.read_length_bp);
            }
            if let Some(value) = row.identity_fraction {
                accumulator.identity_fraction_sum += value;
            }
            if let Some(value) = row.query_coverage_fraction {
                accumulator.query_coverage_fraction_sum += value;
            }
            for ordinal in &row.mapped_exon_ordinals {
                *accumulator.exon_counts.entry(*ordinal).or_insert(0) += 1;
            }
            for pair in &row.exon_pairs {
                *accumulator
                    .exon_pair_counts
                    .entry((pair.from_exon_ordinal, pair.to_exon_ordinal))
                    .or_insert(0) += 1;
            }
            for pair in &row.direct_transition_pairs {
                *accumulator
                    .direct_transition_counts
                    .entry((pair.from_exon_ordinal, pair.to_exon_ordinal))
                    .or_insert(0) += 1;
            }
        }

        let mut rows = Vec::<RnaReadBatchIsoformSupportRow>::new();
        for accumulator in accumulators.into_values() {
            let denom = accumulator.aligned_count.max(1) as f64;
            let exon_support = accumulator
                .exon_counts
                .iter()
                .map(|(ordinal, count)| {
                    json!({
                        "exon_ordinal": ordinal,
                        "support_read_count": count,
                        "support_fraction": *count as f64 / denom,
                    })
                })
                .collect::<Vec<_>>();
            let exon_pair_support = accumulator
                .exon_pair_counts
                .iter()
                .map(|((from, to), count)| {
                    json!({
                        "from_exon_ordinal": from,
                        "to_exon_ordinal": to,
                        "support_read_count": count,
                        "support_fraction": *count as f64 / denom,
                    })
                })
                .collect::<Vec<_>>();
            let direct_transition_support = accumulator
                .direct_transition_counts
                .iter()
                .map(|((from, to), count)| {
                    json!({
                        "from_exon_ordinal": from,
                        "to_exon_ordinal": to,
                        "support_read_count": count,
                        "support_fraction": *count as f64 / denom,
                    })
                })
                .collect::<Vec<_>>();
            rows.push(RnaReadBatchIsoformSupportRow {
                sample_id: accumulator.sample_id,
                report_id: accumulator.report_id,
                seq_id: accumulator.seq_id,
                gene_id: accumulator.gene_id,
                transcript_feature_id: accumulator.transcript_feature_id,
                transcript_id: accumulator.transcript_id,
                transcript_label: accumulator.transcript_label,
                aligned_count: accumulator.aligned_count,
                fragment_count: accumulator.fragment_count,
                complete_count: accumulator.complete_count,
                complete_strict_count: accumulator.complete_strict_count,
                complete_exact_count: accumulator.complete_exact_count,
                mean_read_length_bp: accumulator.total_read_length_bp as f64 / denom,
                mean_identity_fraction: accumulator.identity_fraction_sum / denom,
                mean_query_coverage_fraction: accumulator.query_coverage_fraction_sum / denom,
                exon_support_json: Self::rna_read_batch_json_string(
                    &exon_support,
                    "isoform exon support",
                )?,
                exon_pair_support_json: Self::rna_read_batch_json_string(
                    &exon_pair_support,
                    "isoform exon-pair support",
                )?,
                direct_transition_support_json: Self::rna_read_batch_json_string(
                    &direct_transition_support,
                    "isoform direct-transition support",
                )?,
            });
        }
        Ok(rows)
    }

    fn build_rna_read_batch_partner_rows(
        sample_id: &str,
        report: &RnaReadInterpretationReport,
        inspection: &RnaReadConcatemerInspection,
    ) -> Vec<RnaReadBatchConcatemerPartnerRow> {
        let mut rows = Vec::<RnaReadBatchConcatemerPartnerRow>::new();
        rows.extend(inspection.partner_gene_summaries.iter().map(|summary| {
            RnaReadBatchConcatemerPartnerRow {
                sample_id: sample_id.to_string(),
                report_id: report.report_id.clone(),
                seq_id: report.seq_id.clone(),
                partner_kind: "gene".to_string(),
                gene_id: summary.gene_id.clone(),
                transcript_id: String::new(),
                transcript_label: String::new(),
                suspicious_read_count: summary.suspicious_read_count,
                fragment_count: summary.fragment_count,
            }
        }));
        rows.extend(
            inspection
                .partner_transcript_summaries
                .iter()
                .map(|summary| RnaReadBatchConcatemerPartnerRow {
                    sample_id: sample_id.to_string(),
                    report_id: report.report_id.clone(),
                    seq_id: report.seq_id.clone(),
                    partner_kind: "transcript".to_string(),
                    gene_id: summary.gene_id.clone(),
                    transcript_id: summary.transcript_id.clone(),
                    transcript_label: summary.transcript_label.clone(),
                    suspicious_read_count: summary.suspicious_read_count,
                    fragment_count: summary.fragment_count,
                }),
        );
        rows
    }

    fn target_partner_gene_fragment_count(
        inspection: &RnaReadConcatemerInspection,
        requested_gene_ids: &[String],
    ) -> usize {
        let requested = requested_gene_ids
            .iter()
            .map(|gene_id| gene_id.trim().to_ascii_lowercase())
            .filter(|gene_id| !gene_id.is_empty())
            .collect::<BTreeSet<_>>();
        if requested.is_empty() {
            return 0;
        }
        inspection
            .rows
            .iter()
            .filter(|row| {
                let mut has_target = false;
                let mut has_partner = false;
                for gene_id in &row.fragment_origin_gene_ids {
                    if requested.contains(&gene_id.to_ascii_lowercase()) {
                        has_target = true;
                    } else {
                        has_partner = true;
                    }
                }
                has_target && has_partner
            })
            .count()
    }

    fn build_rna_read_batch_sample_row(
        manifest_row: &RnaReadBatchManifestRow,
        report: &RnaReadInterpretationReport,
        summary: &RnaReadGeneSupportSummary,
        audit: &RnaReadGeneSupportAudit,
        inspection: &RnaReadConcatemerInspection,
        requested_gene_ids: &[String],
        elapsed_ms: u128,
        gene_support_summary_json_path: &Path,
        gene_support_audit_json_path: &Path,
        concatemer_json_path: &Path,
        isoform_support_count: usize,
    ) -> RnaReadBatchMapSampleRow {
        let all_read_count = Self::sum_read_length_counts(&report.read_length_counts_all);
        let all_mean_bp = if all_read_count == 0 {
            None
        } else {
            Some(
                Self::sum_read_length_bases(&report.read_length_counts_all) as f64
                    / all_read_count as f64,
            )
        };
        let seed_read_count = Self::sum_read_length_counts(&report.read_length_counts_seed_passed);
        let seed_mean_bp = if seed_read_count == 0 {
            None
        } else {
            Some(
                Self::sum_read_length_bases(&report.read_length_counts_seed_passed) as f64
                    / seed_read_count as f64,
            )
        };
        let accepted_bases = summary.accepted_target_read_lengths.mean_length_bp
            * summary.accepted_target_read_lengths.sample_count as f64;
        let mean_assigned_read_length_bp = if summary.accepted_target_count == 0 {
            0.0
        } else {
            accepted_bases / summary.accepted_target_count as f64
        };
        let aligned_other_gene_count = audit
            .rows
            .iter()
            .filter(|row| row.status == RnaReadGeneSupportAuditStatus::AlignedOtherGene)
            .count();
        RnaReadBatchMapSampleRow {
            sample_id: manifest_row.sample_id.clone(),
            sample_name: manifest_row.sample_name.clone(),
            sample_description: manifest_row.sample_description.clone(),
            status: RnaReadBatchMapSampleStatus::Ok,
            input_path: manifest_row.input_path.clone(),
            sra_accession: manifest_row.sra_accession.clone(),
            report_id: Some(report.report_id.clone()),
            seq_id: report.seq_id.clone(),
            seed_feature_id: report.seed_feature_id,
            elapsed_ms: Some(elapsed_ms),
            warnings: report
                .warnings
                .iter()
                .chain(inspection.warnings.iter())
                .cloned()
                .collect(),
            gene_support_summary_json_path: Some(Self::rna_read_batch_path_string(
                gene_support_summary_json_path,
            )),
            gene_support_audit_json_path: Some(Self::rna_read_batch_path_string(
                gene_support_audit_json_path,
            )),
            concatemer_json_path: Some(Self::rna_read_batch_path_string(concatemer_json_path)),
            read_count_total: report.read_count_total,
            read_count_seed_passed: report.read_count_seed_passed,
            read_count_aligned: report.read_count_aligned,
            seed_pass_fraction: if report.read_count_total == 0 {
                0.0
            } else {
                report.read_count_seed_passed as f64 / report.read_count_total as f64
            },
            aligned_fraction: if report.read_count_total == 0 {
                0.0
            } else {
                report.read_count_aligned as f64 / report.read_count_total as f64
            },
            mean_read_length_bp: all_mean_bp.unwrap_or(0.0),
            all_q0_bp: (all_read_count > 0).then(|| {
                Self::quantile_read_length_from_counts(
                    &report.read_length_counts_all,
                    all_read_count,
                    0.0,
                )
            }),
            all_q25_bp: (all_read_count > 0).then(|| {
                Self::quantile_read_length_from_counts(
                    &report.read_length_counts_all,
                    all_read_count,
                    0.25,
                )
            }),
            all_q50_bp: (all_read_count > 0).then(|| {
                Self::quantile_read_length_from_counts(
                    &report.read_length_counts_all,
                    all_read_count,
                    0.50,
                )
            }),
            all_q75_bp: (all_read_count > 0).then(|| {
                Self::quantile_read_length_from_counts(
                    &report.read_length_counts_all,
                    all_read_count,
                    0.75,
                )
            }),
            all_q90_bp: (all_read_count > 0).then(|| {
                Self::quantile_read_length_from_counts(
                    &report.read_length_counts_all,
                    all_read_count,
                    0.90,
                )
            }),
            all_q95_bp: (all_read_count > 0).then(|| {
                Self::quantile_read_length_from_counts(
                    &report.read_length_counts_all,
                    all_read_count,
                    0.95,
                )
            }),
            all_q99_bp: (all_read_count > 0).then(|| {
                Self::quantile_read_length_from_counts(
                    &report.read_length_counts_all,
                    all_read_count,
                    0.99,
                )
            }),
            all_q100_bp: (all_read_count > 0).then(|| {
                Self::quantile_read_length_from_counts(
                    &report.read_length_counts_all,
                    all_read_count,
                    1.0,
                )
            }),
            origin_class_counts: report.origin_class_counts.clone(),
            requested_gene_ids: summary.requested_gene_ids.clone(),
            matched_gene_ids: summary.matched_gene_ids.clone(),
            missing_gene_ids: summary.missing_gene_ids.clone(),
            aligned_base_count: summary.aligned_base_count,
            accepted_target_count: summary.accepted_target_count,
            accepted_target_fraction_total: if report.read_count_total == 0 {
                0.0
            } else {
                summary.accepted_target_count as f64 / report.read_count_total as f64
            },
            accepted_target_fraction_aligned: if summary.aligned_base_count == 0 {
                0.0
            } else {
                summary.accepted_target_count as f64 / summary.aligned_base_count as f64
            },
            aligned_other_gene_count,
            aligned_other_gene_fraction_aligned: if summary.aligned_base_count == 0 {
                0.0
            } else {
                aligned_other_gene_count as f64 / summary.aligned_base_count as f64
            },
            fragment_count: summary.fragment_count,
            complete_count: summary.complete_count,
            complete_strict_count: summary.complete_strict_count,
            complete_exact_count: summary.complete_exact_count,
            mean_assigned_read_length_bp,
            isoform_support_count,
            concatemer_inspected_count: inspection.inspected_count,
            concatemer_suspicious_count: inspection.suspicious_count,
            concatemer_strong_count: inspection.strong_count,
            concatemer_multi_gene_fragment_count: inspection.multi_gene_fragment_count,
            target_partner_gene_fragment_count: Self::target_partner_gene_fragment_count(
                inspection,
                requested_gene_ids,
            ),
            internal_adapter_match_count: inspection.internal_adapter_match_count,
            disjoint_secondary_mapping_count: inspection.disjoint_secondary_mapping_count,
            low_primary_coverage_count: inspection.low_query_coverage_count,
            internal_poly_a_count: inspection.internal_poly_a_count,
            internal_poly_t_count: inspection.internal_poly_t_count,
            phase1_partial_origin_count: inspection.phase1_partial_origin_count,
            seed_passed_q90_bp: (seed_read_count > 0).then(|| {
                Self::quantile_read_length_from_counts(
                    &report.read_length_counts_seed_passed,
                    seed_read_count,
                    0.90,
                )
            }),
            seed_passed_q95_bp: (seed_read_count > 0).then(|| {
                Self::quantile_read_length_from_counts(
                    &report.read_length_counts_seed_passed,
                    seed_read_count,
                    0.95,
                )
            }),
            seed_passed_q99_bp: (seed_read_count > 0).then(|| {
                Self::quantile_read_length_from_counts(
                    &report.read_length_counts_seed_passed,
                    seed_read_count,
                    0.99,
                )
            }),
            seed_passed_max_bp: (seed_read_count > 0).then(|| {
                Self::quantile_read_length_from_counts(
                    &report.read_length_counts_seed_passed,
                    seed_read_count,
                    1.0,
                )
            }),
            seed_passed_mean_bp: seed_mean_bp,
            accepted_target_max_bp: (summary.accepted_target_count > 0)
                .then_some(summary.accepted_target_read_lengths.max_length_bp),
            accepted_target_mean_bp: (summary.accepted_target_count > 0)
                .then_some(summary.accepted_target_read_lengths.mean_length_bp),
            ..Default::default()
        }
    }

    fn rna_read_batch_optional_usize(value: Option<usize>) -> String {
        value.map(|value| value.to_string()).unwrap_or_default()
    }

    fn rna_read_batch_optional_f64(value: Option<f64>) -> String {
        value.map(|value| format!("{value:.6}")).unwrap_or_default()
    }

    fn rna_read_batch_per_million(count: usize, total: usize) -> f64 {
        if total == 0 {
            0.0
        } else {
            count as f64 * 1_000_000.0 / total as f64
        }
    }

    fn rna_read_batch_extract_srr_token(text: &str) -> Option<String> {
        let bytes = text.as_bytes();
        for idx in 0..bytes.len() {
            if idx + 3 >= bytes.len() || &bytes[idx..idx + 3] != b"SRR" {
                continue;
            }
            let mut end = idx + 3;
            while end < bytes.len() && bytes[end].is_ascii_digit() {
                end += 1;
            }
            if end > idx + 3 {
                return Some(text[idx..end].to_string());
            }
        }
        None
    }

    fn rna_read_batch_run_accession(row: &RnaReadBatchMapSampleRow) -> String {
        for value in [
            row.sra_accession.as_deref(),
            row.report_id.as_deref(),
            row.input_path.as_deref(),
            Some(row.sample_id.as_str()),
        ]
        .into_iter()
        .flatten()
        {
            if let Some(token) = Self::rna_read_batch_extract_srr_token(value) {
                return token;
            }
        }
        row.sra_accession
            .clone()
            .unwrap_or_else(|| row.sample_id.clone())
    }

    fn rna_read_batch_gene_label(
        row: &RnaReadBatchMapSampleRow,
        fallback_gene_ids: &[String],
    ) -> String {
        let ids = if row.requested_gene_ids.is_empty() {
            fallback_gene_ids
        } else {
            &row.requested_gene_ids
        };
        ids.join(",")
    }

    fn write_tsv_fields(
        writer: &mut BufWriter<File>,
        path: &Path,
        fields: Vec<String>,
        context: &str,
    ) -> Result<(), EngineError> {
        writeln!(writer, "{}", fields.join("\t"))
            .map_err(|e| Self::rna_read_batch_io_error(path, context, e))
    }

    fn write_rna_read_batch_summary_tsv(
        path: &Path,
        rows: &[RnaReadBatchMapSampleRow],
    ) -> Result<(), EngineError> {
        let file = File::create(path)
            .map_err(|e| Self::rna_read_batch_io_error(path, "create batch summary TSV", e))?;
        let mut writer = BufWriter::new(file);
        Self::write_tsv_fields(
            &mut writer,
            path,
            [
                "sample_id",
                "sample_name",
                "sample_description",
                "status",
                "error",
                "warnings_json",
                "elapsed_ms",
                "report_id",
                "seq_id",
                "seed_feature_id",
                "input_path",
                "sra_accession",
                "total_reads",
                "seed_passed_reads",
                "aligned_reads",
                "seed_pass_fraction",
                "aligned_fraction",
                "mean_read_length_bp",
                "all_q0_bp",
                "all_q25_bp",
                "all_q50_bp",
                "all_q75_bp",
                "all_q90_bp",
                "all_q95_bp",
                "all_q99_bp",
                "all_q100_bp",
                "seed_passed_q90_bp",
                "seed_passed_q95_bp",
                "seed_passed_q99_bp",
                "seed_passed_max_bp",
                "seed_passed_mean_bp",
                "accepted_target_max_bp",
                "accepted_target_mean_bp",
                "origin_class_counts_json",
                "requested_gene_ids_json",
                "matched_gene_ids_json",
                "missing_gene_ids_json",
                "accepted_target_count",
                "accepted_target_fraction_total",
                "accepted_target_fraction_aligned",
                "aligned_other_gene_count",
                "aligned_other_gene_fraction_aligned",
                "fragment_count",
                "complete_near_count",
                "complete_strict_count",
                "complete_exact_count",
                "mean_assigned_read_length_bp",
                "isoform_support_count",
                "concatemer_inspected_count",
                "concatemer_suspicious_count",
                "concatemer_strong_count",
                "concatemer_multi_gene_fragment_count",
                "target_partner_gene_fragment_count",
                "internal_adapter_match_count",
                "disjoint_secondary_mapping_count",
                "low_primary_coverage_count",
                "internal_poly_a_count",
                "internal_poly_t_count",
                "phase1_partial_origin_count",
                "gene_support_summary_json_path",
                "gene_support_audit_json_path",
                "concatemer_json_path",
            ]
            .iter()
            .map(|value| value.to_string())
            .collect(),
            "write batch summary TSV header",
        )?;
        for row in rows {
            let warnings_json = Self::rna_read_batch_json_string(&row.warnings, "warnings")?;
            let origin_json =
                Self::rna_read_batch_json_string(&row.origin_class_counts, "origin counts")?;
            let requested_json =
                Self::rna_read_batch_json_string(&row.requested_gene_ids, "requested genes")?;
            let matched_json =
                Self::rna_read_batch_json_string(&row.matched_gene_ids, "matched genes")?;
            let missing_json =
                Self::rna_read_batch_json_string(&row.missing_gene_ids, "missing genes")?;
            Self::write_tsv_fields(
                &mut writer,
                path,
                vec![
                    Self::sanitize_tsv_cell(&row.sample_id),
                    Self::sanitize_tsv_cell(row.sample_name.as_deref().unwrap_or("")),
                    Self::sanitize_tsv_cell(row.sample_description.as_deref().unwrap_or("")),
                    row.status.as_str().to_string(),
                    Self::sanitize_tsv_cell(row.error.as_deref().unwrap_or("")),
                    Self::sanitize_tsv_cell(&warnings_json),
                    row.elapsed_ms
                        .map(|value| value.to_string())
                        .unwrap_or_default(),
                    Self::sanitize_tsv_cell(row.report_id.as_deref().unwrap_or("")),
                    Self::sanitize_tsv_cell(&row.seq_id),
                    row.seed_feature_id.to_string(),
                    Self::sanitize_tsv_cell(row.input_path.as_deref().unwrap_or("")),
                    Self::sanitize_tsv_cell(row.sra_accession.as_deref().unwrap_or("")),
                    row.read_count_total.to_string(),
                    row.read_count_seed_passed.to_string(),
                    row.read_count_aligned.to_string(),
                    format!("{:.6}", row.seed_pass_fraction),
                    format!("{:.6}", row.aligned_fraction),
                    format!("{:.6}", row.mean_read_length_bp),
                    Self::rna_read_batch_optional_usize(row.all_q0_bp),
                    Self::rna_read_batch_optional_usize(row.all_q25_bp),
                    Self::rna_read_batch_optional_usize(row.all_q50_bp),
                    Self::rna_read_batch_optional_usize(row.all_q75_bp),
                    Self::rna_read_batch_optional_usize(row.all_q90_bp),
                    Self::rna_read_batch_optional_usize(row.all_q95_bp),
                    Self::rna_read_batch_optional_usize(row.all_q99_bp),
                    Self::rna_read_batch_optional_usize(row.all_q100_bp),
                    Self::rna_read_batch_optional_usize(row.seed_passed_q90_bp),
                    Self::rna_read_batch_optional_usize(row.seed_passed_q95_bp),
                    Self::rna_read_batch_optional_usize(row.seed_passed_q99_bp),
                    Self::rna_read_batch_optional_usize(row.seed_passed_max_bp),
                    Self::rna_read_batch_optional_f64(row.seed_passed_mean_bp),
                    Self::rna_read_batch_optional_usize(row.accepted_target_max_bp),
                    Self::rna_read_batch_optional_f64(row.accepted_target_mean_bp),
                    Self::sanitize_tsv_cell(&origin_json),
                    Self::sanitize_tsv_cell(&requested_json),
                    Self::sanitize_tsv_cell(&matched_json),
                    Self::sanitize_tsv_cell(&missing_json),
                    row.accepted_target_count.to_string(),
                    format!("{:.6}", row.accepted_target_fraction_total),
                    format!("{:.6}", row.accepted_target_fraction_aligned),
                    row.aligned_other_gene_count.to_string(),
                    format!("{:.6}", row.aligned_other_gene_fraction_aligned),
                    row.fragment_count.to_string(),
                    row.complete_count.to_string(),
                    row.complete_strict_count.to_string(),
                    row.complete_exact_count.to_string(),
                    format!("{:.6}", row.mean_assigned_read_length_bp),
                    row.isoform_support_count.to_string(),
                    row.concatemer_inspected_count.to_string(),
                    row.concatemer_suspicious_count.to_string(),
                    row.concatemer_strong_count.to_string(),
                    row.concatemer_multi_gene_fragment_count.to_string(),
                    row.target_partner_gene_fragment_count.to_string(),
                    row.internal_adapter_match_count.to_string(),
                    row.disjoint_secondary_mapping_count.to_string(),
                    row.low_primary_coverage_count.to_string(),
                    row.internal_poly_a_count.to_string(),
                    row.internal_poly_t_count.to_string(),
                    row.phase1_partial_origin_count.to_string(),
                    Self::sanitize_tsv_cell(
                        row.gene_support_summary_json_path.as_deref().unwrap_or(""),
                    ),
                    Self::sanitize_tsv_cell(
                        row.gene_support_audit_json_path.as_deref().unwrap_or(""),
                    ),
                    Self::sanitize_tsv_cell(row.concatemer_json_path.as_deref().unwrap_or("")),
                ],
                "write batch summary TSV row",
            )?;
        }
        writer
            .flush()
            .map_err(|e| Self::rna_read_batch_io_error(path, "flush batch summary TSV", e))
    }

    fn write_rna_read_gene_screen_summary_tsv(
        path: &Path,
        rows: &[RnaReadBatchMapSampleRow],
        fallback_gene_ids: &[String],
        source_path: &Path,
        align_selection: RnaReadHitSelection,
    ) -> Result<(), EngineError> {
        let file = File::create(path).map_err(|e| {
            Self::rna_read_batch_io_error(path, "create gene-screen summary TSV", e)
        })?;
        let mut writer = BufWriter::new(file);
        Self::write_tsv_fields(
            &mut writer,
            path,
            [
                "schema",
                "gene",
                "run_accession",
                "sample_id",
                "sample_name",
                "source_kind",
                "source_path",
                "analysis_phase",
                "report_id",
                "seq_id",
                "seed_feature_id",
                "input_path",
                "total_reads",
                "all_q0_bp",
                "all_q25_bp",
                "all_q50_bp",
                "all_q75_bp",
                "all_q90_bp",
                "all_q95_bp",
                "all_q99_bp",
                "all_q100_bp",
                "all_mean_bp",
                "seed_passed_reads",
                "seed_passed_per_million",
                "seed_passed_q90_bp",
                "seed_passed_q95_bp",
                "seed_passed_q99_bp",
                "seed_passed_max_bp",
                "seed_passed_mean_bp",
                "accepted_target_count",
                "accepted_target_per_million",
                "accepted_target_max_bp",
                "accepted_target_mean_bp",
                "align_selection",
            ]
            .iter()
            .map(|value| value.to_string())
            .collect(),
            "write gene-screen summary TSV header",
        )?;
        let source_path = Self::rna_read_batch_path_string(source_path);
        for row in rows {
            Self::write_tsv_fields(
                &mut writer,
                path,
                vec![
                    RNA_READ_GENE_SCREEN_SUMMARY_SCHEMA.to_string(),
                    Self::sanitize_tsv_cell(&Self::rna_read_batch_gene_label(
                        row,
                        fallback_gene_ids,
                    )),
                    Self::sanitize_tsv_cell(&Self::rna_read_batch_run_accession(row)),
                    Self::sanitize_tsv_cell(&row.sample_id),
                    Self::sanitize_tsv_cell(row.sample_name.as_deref().unwrap_or("")),
                    "rna_reads_batch_map".to_string(),
                    Self::sanitize_tsv_cell(&source_path),
                    "with_alignment".to_string(),
                    Self::sanitize_tsv_cell(row.report_id.as_deref().unwrap_or("")),
                    Self::sanitize_tsv_cell(&row.seq_id),
                    row.seed_feature_id.to_string(),
                    Self::sanitize_tsv_cell(row.input_path.as_deref().unwrap_or("")),
                    row.read_count_total.to_string(),
                    Self::rna_read_batch_optional_usize(row.all_q0_bp),
                    Self::rna_read_batch_optional_usize(row.all_q25_bp),
                    Self::rna_read_batch_optional_usize(row.all_q50_bp),
                    Self::rna_read_batch_optional_usize(row.all_q75_bp),
                    Self::rna_read_batch_optional_usize(row.all_q90_bp),
                    Self::rna_read_batch_optional_usize(row.all_q95_bp),
                    Self::rna_read_batch_optional_usize(row.all_q99_bp),
                    Self::rna_read_batch_optional_usize(row.all_q100_bp),
                    format!("{:.6}", row.mean_read_length_bp),
                    row.read_count_seed_passed.to_string(),
                    format!(
                        "{:.6}",
                        Self::rna_read_batch_per_million(
                            row.read_count_seed_passed,
                            row.read_count_total,
                        )
                    ),
                    Self::rna_read_batch_optional_usize(row.seed_passed_q90_bp),
                    Self::rna_read_batch_optional_usize(row.seed_passed_q95_bp),
                    Self::rna_read_batch_optional_usize(row.seed_passed_q99_bp),
                    Self::rna_read_batch_optional_usize(row.seed_passed_max_bp),
                    Self::rna_read_batch_optional_f64(row.seed_passed_mean_bp),
                    row.accepted_target_count.to_string(),
                    format!(
                        "{:.6}",
                        Self::rna_read_batch_per_million(
                            row.accepted_target_count,
                            row.read_count_total,
                        )
                    ),
                    Self::rna_read_batch_optional_usize(row.accepted_target_max_bp),
                    Self::rna_read_batch_optional_f64(row.accepted_target_mean_bp),
                    align_selection.as_str().to_string(),
                ],
                "write gene-screen summary TSV row",
            )?;
        }
        writer
            .flush()
            .map_err(|e| Self::rna_read_batch_io_error(path, "flush gene-screen summary TSV", e))
    }

    fn write_rna_read_batch_isoform_tsv(
        path: &Path,
        rows: &[RnaReadBatchIsoformSupportRow],
    ) -> Result<(), EngineError> {
        let file = File::create(path)
            .map_err(|e| Self::rna_read_batch_io_error(path, "create isoform support TSV", e))?;
        let mut writer = BufWriter::new(file);
        writeln!(
            writer,
            "sample_id\treport_id\tseq_id\tgene_id\ttranscript_feature_id\ttranscript_id\ttranscript_label\taligned_count\tfragment_count\tcomplete_near_count\tcomplete_strict_count\tcomplete_exact_count\tmean_read_length_bp\tmean_identity_fraction\tmean_query_coverage_fraction\texon_support_json\texon_pair_support_json\tdirect_transition_support_json"
        )
        .map_err(|e| Self::rna_read_batch_io_error(path, "write isoform support TSV header", e))?;
        for row in rows {
            writeln!(
                writer,
                "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{:.6}\t{:.6}\t{:.6}\t{}\t{}\t{}",
                Self::sanitize_tsv_cell(&row.sample_id),
                Self::sanitize_tsv_cell(&row.report_id),
                Self::sanitize_tsv_cell(&row.seq_id),
                Self::sanitize_tsv_cell(&row.gene_id),
                row.transcript_feature_id
                    .map(|value| value.to_string())
                    .unwrap_or_default(),
                Self::sanitize_tsv_cell(&row.transcript_id),
                Self::sanitize_tsv_cell(&row.transcript_label),
                row.aligned_count,
                row.fragment_count,
                row.complete_count,
                row.complete_strict_count,
                row.complete_exact_count,
                row.mean_read_length_bp,
                row.mean_identity_fraction,
                row.mean_query_coverage_fraction,
                Self::sanitize_tsv_cell(&row.exon_support_json),
                Self::sanitize_tsv_cell(&row.exon_pair_support_json),
                Self::sanitize_tsv_cell(&row.direct_transition_support_json),
            )
            .map_err(|e| Self::rna_read_batch_io_error(path, "write isoform support TSV row", e))?;
        }
        writer
            .flush()
            .map_err(|e| Self::rna_read_batch_io_error(path, "flush isoform support TSV", e))
    }

    fn write_rna_read_batch_partner_tsv(
        path: &Path,
        rows: &[RnaReadBatchConcatemerPartnerRow],
    ) -> Result<(), EngineError> {
        let file = File::create(path)
            .map_err(|e| Self::rna_read_batch_io_error(path, "create concatemer partner TSV", e))?;
        let mut writer = BufWriter::new(file);
        writeln!(
            writer,
            "sample_id\treport_id\tseq_id\tpartner_kind\tgene_id\ttranscript_id\ttranscript_label\tsuspicious_read_count\tfragment_count"
        )
        .map_err(|e| Self::rna_read_batch_io_error(path, "write partner TSV header", e))?;
        for row in rows {
            writeln!(
                writer,
                "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
                Self::sanitize_tsv_cell(&row.sample_id),
                Self::sanitize_tsv_cell(&row.report_id),
                Self::sanitize_tsv_cell(&row.seq_id),
                Self::sanitize_tsv_cell(&row.partner_kind),
                Self::sanitize_tsv_cell(&row.gene_id),
                Self::sanitize_tsv_cell(&row.transcript_id),
                Self::sanitize_tsv_cell(&row.transcript_label),
                row.suspicious_read_count,
                row.fragment_count,
            )
            .map_err(|e| Self::rna_read_batch_io_error(path, "write partner TSV row", e))?;
        }
        writer
            .flush()
            .map_err(|e| Self::rna_read_batch_io_error(path, "flush partner TSV", e))
    }

    fn write_rna_read_batch_sra_plan(
        plan_path: &Path,
        commands_path: &Path,
        rows: &[RnaReadBatchMapSraPreparationRow],
    ) -> Result<(), EngineError> {
        let file = File::create(plan_path)
            .map_err(|e| Self::rna_read_batch_io_error(plan_path, "create SRA plan TSV", e))?;
        let mut writer = BufWriter::new(file);
        writeln!(
            writer,
            "sample_id\tsra_accession\tplanned_fasta_path\tpreparation_command"
        )
        .map_err(|e| Self::rna_read_batch_io_error(plan_path, "write SRA plan header", e))?;
        for row in rows {
            writeln!(
                writer,
                "{}\t{}\t{}\t{}",
                Self::sanitize_tsv_cell(&row.sample_id),
                Self::sanitize_tsv_cell(&row.sra_accession),
                Self::sanitize_tsv_cell(&row.planned_fasta_path),
                Self::sanitize_tsv_cell(&row.preparation_command),
            )
            .map_err(|e| Self::rna_read_batch_io_error(plan_path, "write SRA plan row", e))?;
        }
        writer
            .flush()
            .map_err(|e| Self::rna_read_batch_io_error(plan_path, "flush SRA plan TSV", e))?;

        let mut script = String::from("#!/usr/bin/env bash\nset -euo pipefail\n\n");
        for row in rows {
            script.push_str(&row.preparation_command);
            script.push_str("\n\n");
        }
        std::fs::write(commands_path, script).map_err(|e| {
            Self::rna_read_batch_io_error(commands_path, "write SRA preparation commands", e)
        })
    }

    fn write_empty_rna_read_batch_sample_sheet(path: &Path) -> Result<(), EngineError> {
        let mut writer =
            BufWriter::new(File::create(path).map_err(|e| {
                Self::rna_read_batch_io_error(path, "create empty sample sheet", e)
            })?);
        writeln!(writer, "# no prepared RNA-read reports were produced")
            .map_err(|e| Self::rna_read_batch_io_error(path, "write empty sample sheet", e))?;
        writer
            .flush()
            .map_err(|e| Self::rna_read_batch_io_error(path, "flush empty sample sheet", e))
    }

    pub fn run_rna_read_batch_map(
        &mut self,
        manifest_path: &str,
        seq_id: &str,
        seed_feature_id: usize,
        gene_ids: &[String],
        out_dir: &str,
        profile: RnaReadInterpretationProfile,
        input_format: RnaReadInputFormat,
        scope: SplicingScopePreset,
        origin_mode: Option<RnaReadOriginMode>,
        target_gene_ids: &[String],
        roi_seed_capture_enabled: bool,
        seed_filter: &RnaReadSeedFilterConfig,
        align_config: &RnaReadAlignConfig,
        report_mode: RnaReadReportMode,
        align_selection: RnaReadHitSelection,
        complete_rule: RnaReadGeneSupportCompleteRule,
        concatemer_settings: &RnaReadConcatemerInspectionSettings,
        concatemer_limit: usize,
        continue_on_error: bool,
        prepare_sra: bool,
        read_cache_dir: Option<&str>,
        read_work_dir: Option<&str>,
        drop_intermediate_fastq: bool,
        op_id: &str,
        run_id: &str,
        on_progress: &mut dyn FnMut(OperationProgress) -> bool,
    ) -> Result<RnaReadBatchMapReport, EngineError> {
        let gene_ids = gene_ids
            .iter()
            .map(|value| value.trim().to_string())
            .filter(|value| !value.is_empty())
            .collect::<Vec<_>>();
        if gene_ids.is_empty() {
            return Err(Self::rna_read_batch_invalid_input(
                "rna-reads batch-map requires at least one --gene",
            ));
        }
        let out_dir = out_dir.trim();
        if out_dir.is_empty() {
            return Err(Self::rna_read_batch_invalid_input(
                "rna-reads batch-map requires a non-empty --out-dir",
            ));
        }
        if concatemer_limit == 0 {
            return Err(Self::rna_read_batch_invalid_input(
                "rna-reads batch-map requires --concatemer-limit >= 1",
            ));
        }
        let mut manifest_rows = Self::parse_rna_read_batch_manifest(manifest_path)?;
        let out_root = PathBuf::from(out_dir);
        std::fs::create_dir_all(&out_root)
            .map_err(|e| Self::rna_read_batch_io_error(&out_root, "create batch output dir", e))?;
        let gene_support_dir = out_root.join("gene_support");
        let concatemer_dir = out_root.join("concatemers");
        std::fs::create_dir_all(&gene_support_dir).map_err(|e| {
            Self::rna_read_batch_io_error(&gene_support_dir, "create gene-support output dir", e)
        })?;
        std::fs::create_dir_all(&concatemer_dir).map_err(|e| {
            Self::rna_read_batch_io_error(&concatemer_dir, "create concatemer output dir", e)
        })?;
        std::fs::create_dir_all(out_root.join("reads")).map_err(|e| {
            Self::rna_read_batch_io_error(&out_root.join("reads"), "create reads output dir", e)
        })?;

        let target_gene_ids = if target_gene_ids.is_empty() {
            gene_ids.clone()
        } else {
            target_gene_ids
                .iter()
                .map(|value| value.trim().to_string())
                .filter(|value| !value.is_empty())
                .collect::<Vec<_>>()
        };
        let origin_mode = origin_mode.unwrap_or({
            if gene_ids.len() > 1 || target_gene_ids.len() > 1 {
                RnaReadOriginMode::MultiGeneSparse
            } else {
                RnaReadOriginMode::SingleGene
            }
        });

        let batch_report_json_path = out_root.join("batch_report.json");
        let batch_summary_tsv_path = out_root.join("batch_summary.tsv");
        let gene_screen_summary_tsv_path = out_root.join("gene_screen_summary.tsv");
        let sample_sheet_tsv_path = out_root.join("sample_sheet.tsv");
        let isoform_support_tsv_path = out_root.join("isoform_support.tsv");
        let concatemer_partner_summary_tsv_path = out_root.join("concatemer_partner_summary.tsv");
        let sra_preparation_plan_tsv_path = out_root.join("sra_preparation_plan.tsv");
        let sra_preparation_commands_sh_path = out_root.join("sra_preparation_commands.sh");
        let read_acquisition_report = if prepare_sra
            && manifest_rows
                .iter()
                .any(|row| row.input_path.is_none() && row.sra_accession.is_some())
        {
            let cache_dir = read_cache_dir
                .filter(|value| !value.trim().is_empty())
                .map(PathBuf::from)
                .unwrap_or_else(|| out_root.join("read_cache"));
            let work_dir = read_work_dir
                .filter(|value| !value.trim().is_empty())
                .map(PathBuf::from)
                .unwrap_or_else(|| out_root.join("read_work"));
            let acquisition = self.read_acquisition_prepare_with_progress(
                manifest_path,
                &Self::rna_read_batch_path_string(&cache_dir),
                &Self::rna_read_batch_path_string(&work_dir),
                ReadAcquisitionAnalysisFormat::Fasta,
                ReadAcquisitionReadLayout::SingleEnd,
                None,
                None,
                None,
                drop_intermediate_fastq,
                continue_on_error,
                on_progress,
            )?;
            for row in &mut manifest_rows {
                if row.input_path.is_some() {
                    continue;
                }
                let Some(accession) = row.sra_accession.as_deref() else {
                    continue;
                };
                if let Some(prepared) = acquisition.rows.iter().find(|prepared| {
                    prepared.sample_id == row.sample_id && prepared.sra_accession == accession
                }) && prepared.lifecycle_status == "ready"
                    && let Some(first_output) = prepared.output_paths.first()
                {
                    row.input_path = Some(first_output.path.clone());
                }
            }
            Some(acquisition)
        } else {
            None
        };

        let mut rows = Vec::<RnaReadBatchMapSampleRow>::new();
        let mut isoform_support_rows = Vec::<RnaReadBatchIsoformSupportRow>::new();
        let mut concatemer_partner_rows = Vec::<RnaReadBatchConcatemerPartnerRow>::new();
        let mut sra_preparation_rows = Vec::<RnaReadBatchMapSraPreparationRow>::new();
        let mut ok_report_ids = Vec::<String>::new();
        let mut used_report_ids = BTreeSet::<String>::new();
        let mut batch_warnings = Vec::<String>::new();
        if concatemer_settings.transcript_fasta_paths.is_empty()
            && concatemer_settings.transcript_index_paths.is_empty()
        {
            batch_warnings.push(
                "No external transcript FASTA/index was supplied; target-partner gene evidence is limited to retained report templates and lightweight suspicion signals"
                    .to_string(),
            );
        }

        for manifest_row in manifest_rows {
            let sample_started = Instant::now();
            if manifest_row.input_path.is_none() && manifest_row.sra_accession.is_some() {
                let prep_row = Self::rna_read_batch_sra_preparation_row(&out_root, &manifest_row);
                let sample_row = RnaReadBatchMapSampleRow {
                    sample_id: manifest_row.sample_id.clone(),
                    sample_name: manifest_row.sample_name.clone(),
                    sample_description: manifest_row.sample_description.clone(),
                    status: RnaReadBatchMapSampleStatus::NeedsPreparation,
                    sra_accession: manifest_row.sra_accession.clone(),
                    seq_id: seq_id.to_string(),
                    seed_feature_id,
                    elapsed_ms: Some(sample_started.elapsed().as_millis()),
                    warnings: vec![
                        "SRA rows are not fetched in batch-map v1; see sra_preparation_plan.tsv"
                            .to_string(),
                    ],
                    ..Default::default()
                };
                sra_preparation_rows.push(prep_row);
                rows.push(sample_row);
                continue;
            }

            let sample_result = (|| -> Result<
                (
                    RnaReadBatchMapSampleRow,
                    Vec<RnaReadBatchIsoformSupportRow>,
                    Vec<RnaReadBatchConcatemerPartnerRow>,
                    String,
                ),
                EngineError,
            > {
                let input_path = manifest_row.input_path.as_deref().ok_or_else(|| {
                    Self::rna_read_batch_invalid_input(format!(
                        "sample '{}' has no input_path",
                        manifest_row.sample_id
                    ))
                })?;
                if !Self::rna_read_batch_input_path_supported(input_path) {
                    return Err(Self::rna_read_batch_invalid_input(format!(
                        "sample '{}' input_path '{}' is not supported yet; expected .fa/.fasta/.fa.gz/.fasta.gz",
                        manifest_row.sample_id, input_path
                    )));
                }
                if !Path::new(input_path).exists() {
                    return Err(EngineError {
                        code: ErrorCode::NotFound,
                        message: format!(
                            "sample '{}' input_path '{}' does not exist",
                            manifest_row.sample_id, input_path
                        ),
                        cause_chain: vec![],});
                }
                let report_id = match manifest_row.report_id.as_deref() {
                    Some(raw) => Self::normalize_rna_read_report_id(raw)?,
                    None => Self::normalize_rna_read_report_id(&format!(
                        "rna_batch_{}",
                        Self::rna_read_batch_file_token(&manifest_row.sample_id)
                    ))?,
                };
                let report_key = report_id.to_ascii_lowercase();
                if !used_report_ids.insert(report_key) {
                    return Err(Self::rna_read_batch_invalid_input(format!(
                        "RNA-read batch report_id '{}' is duplicated; add a report_id column to disambiguate samples",
                        report_id
                    )));
                }

                let mut keep_running = || true;
                let mut report = self.compute_rna_read_report_with_options_and_progress_and_cancel(
                    seq_id,
                    seed_feature_id,
                    profile,
                    input_path,
                    input_format,
                    scope,
                    origin_mode,
                    &target_gene_ids,
                    roi_seed_capture_enabled,
                    seed_filter,
                    align_config,
                    Some(report_id.as_str()),
                    &RnaReadInterpretOptions {
                        report_mode,
                        checkpoint_path: None,
                        checkpoint_every_reads: RNA_READ_CHECKPOINT_DEFAULT_EVERY_READS,
                        resume_from_checkpoint: false,
                    },
                    on_progress,
                    &mut keep_running,
                )?;
                report.op_id = Some(op_id.to_string());
                report.run_id = Some(run_id.to_string());
                self.upsert_rna_read_report(report)?;

                let mut aligned_report = self.align_rna_read_report_with_progress_and_cancel(
                    &report_id,
                    align_selection,
                    Some(align_config.clone()),
                    &[],
                    on_progress,
                    &mut keep_running,
                )?;
                aligned_report.op_id = Some(op_id.to_string());
                aligned_report.run_id = Some(run_id.to_string());
                self.upsert_rna_read_report(aligned_report.clone())?;

                let file_token = Self::rna_read_batch_file_token(&report_id);
                let gene_support_summary_json_path =
                    gene_support_dir.join(format!("{file_token}.gene_support.summary.json"));
                let gene_support_audit_json_path =
                    gene_support_dir.join(format!("{file_token}.gene_support.audit.json"));
                let concatemer_json_path =
                    concatemer_dir.join(format!("{file_token}.concatemers.json"));

                let mut summary = self.summarize_rna_read_gene_support(
                    &report_id,
                    &gene_ids,
                    &[],
                    complete_rule,
                )?;
                summary.generated_at_unix_ms = Self::now_unix_ms();
                summary.op_id = Some(op_id.to_string());
                summary.run_id = Some(run_id.to_string());
                self.write_rna_read_gene_support_summary_json(
                    &summary,
                    &Self::rna_read_batch_path_string(&gene_support_summary_json_path),
                )?;

                let mut audit = self.inspect_rna_read_gene_support(
                    &report_id,
                    &gene_ids,
                    &[],
                    complete_rule,
                    RnaReadGeneSupportAuditCohortFilter::All,
                )?;
                audit.generated_at_unix_ms = Self::now_unix_ms();
                audit.op_id = Some(op_id.to_string());
                audit.run_id = Some(run_id.to_string());
                self.write_rna_read_gene_support_audit_json(
                    &audit,
                    &Self::rna_read_batch_path_string(&gene_support_audit_json_path),
                )?;

                let inspection = self.inspect_rna_read_concatemers(
                    &report_id,
                    RnaReadHitSelection::Aligned,
                    concatemer_limit,
                    vec![],
                    concatemer_settings.clone(),
                )?;
                Self::write_rna_read_batch_json(
                    &inspection,
                    &concatemer_json_path,
                    "concatemer inspection",
                )?;

                let sample_isoform_rows = Self::build_rna_read_batch_isoform_support_rows(
                    &manifest_row.sample_id,
                    &aligned_report,
                    &audit,
                )?;
                let sample_partner_rows = Self::build_rna_read_batch_partner_rows(
                    &manifest_row.sample_id,
                    &aligned_report,
                    &inspection,
                );
                let sample_row = Self::build_rna_read_batch_sample_row(
                    &manifest_row,
                    &aligned_report,
                    &summary,
                    &audit,
                    &inspection,
                    &gene_ids,
                    sample_started.elapsed().as_millis(),
                    &gene_support_summary_json_path,
                    &gene_support_audit_json_path,
                    &concatemer_json_path,
                    sample_isoform_rows.len(),
                );
                Ok((
                    sample_row,
                    sample_isoform_rows,
                    sample_partner_rows,
                    report_id,
                ))
            })();

            match sample_result {
                Ok((sample_row, sample_isoform_rows, sample_partner_rows, report_id)) => {
                    ok_report_ids.push(report_id);
                    isoform_support_rows.extend(sample_isoform_rows);
                    concatemer_partner_rows.extend(sample_partner_rows);
                    rows.push(sample_row);
                }
                Err(err) => {
                    if !continue_on_error {
                        return Err(err);
                    }
                    rows.push(RnaReadBatchMapSampleRow {
                        sample_id: manifest_row.sample_id,
                        sample_name: manifest_row.sample_name,
                        sample_description: manifest_row.sample_description,
                        status: RnaReadBatchMapSampleStatus::Failed,
                        input_path: manifest_row.input_path,
                        sra_accession: manifest_row.sra_accession,
                        report_id: manifest_row.report_id,
                        seq_id: seq_id.to_string(),
                        seed_feature_id,
                        elapsed_ms: Some(sample_started.elapsed().as_millis()),
                        error: Some(err.message),
                        warnings: vec![format!(
                            "sample row {} failed but continue-on-error is enabled",
                            manifest_row.row_number
                        )],
                        ..Default::default()
                    });
                }
            }
        }

        if ok_report_ids.is_empty() {
            Self::write_empty_rna_read_batch_sample_sheet(&sample_sheet_tsv_path)?;
        } else {
            self.export_rna_read_sample_sheet(
                &Self::rna_read_batch_path_string(&sample_sheet_tsv_path),
                Some(seq_id),
                &ok_report_ids,
                &gene_ids,
                complete_rule,
                false,
            )?;
        }
        Self::write_rna_read_batch_summary_tsv(&batch_summary_tsv_path, &rows)?;
        Self::write_rna_read_gene_screen_summary_tsv(
            &gene_screen_summary_tsv_path,
            &rows,
            &gene_ids,
            &batch_report_json_path,
            align_selection,
        )?;
        Self::write_rna_read_batch_isoform_tsv(&isoform_support_tsv_path, &isoform_support_rows)?;
        Self::write_rna_read_batch_partner_tsv(
            &concatemer_partner_summary_tsv_path,
            &concatemer_partner_rows,
        )?;
        let (sra_plan_path, sra_commands_path) = if sra_preparation_rows.is_empty() {
            (None, None)
        } else {
            Self::write_rna_read_batch_sra_plan(
                &sra_preparation_plan_tsv_path,
                &sra_preparation_commands_sh_path,
                &sra_preparation_rows,
            )?;
            (
                Some(Self::rna_read_batch_path_string(
                    &sra_preparation_plan_tsv_path,
                )),
                Some(Self::rna_read_batch_path_string(
                    &sra_preparation_commands_sh_path,
                )),
            )
        };

        let ok_count = rows
            .iter()
            .filter(|row| row.status == RnaReadBatchMapSampleStatus::Ok)
            .count();
        let failed_count = rows
            .iter()
            .filter(|row| row.status == RnaReadBatchMapSampleStatus::Failed)
            .count();
        let needs_preparation_count = rows
            .iter()
            .filter(|row| row.status == RnaReadBatchMapSampleStatus::NeedsPreparation)
            .count();
        let report = RnaReadBatchMapReport {
            schema: RNA_READ_BATCH_MAP_REPORT_SCHEMA.to_string(),
            manifest_path: manifest_path.to_string(),
            out_dir: out_dir.to_string(),
            generated_at_unix_ms: Self::now_unix_ms(),
            seq_id: seq_id.to_string(),
            seed_feature_id,
            requested_gene_ids: gene_ids,
            target_gene_ids,
            profile: profile.as_str().to_string(),
            input_format: input_format.as_str().to_string(),
            scope: scope.as_str().to_string(),
            origin_mode: origin_mode.as_str().to_string(),
            report_mode: report_mode.as_str().to_string(),
            align_selection: align_selection.as_str().to_string(),
            complete_rule: complete_rule.as_str().to_string(),
            max_secondary_mappings: align_config.max_secondary_mappings,
            continue_on_error,
            batch_report_json_path: Self::rna_read_batch_path_string(&batch_report_json_path),
            batch_summary_tsv_path: Self::rna_read_batch_path_string(&batch_summary_tsv_path),
            gene_screen_summary_tsv_path: Self::rna_read_batch_path_string(
                &gene_screen_summary_tsv_path,
            ),
            sample_sheet_tsv_path: Self::rna_read_batch_path_string(&sample_sheet_tsv_path),
            isoform_support_tsv_path: Self::rna_read_batch_path_string(&isoform_support_tsv_path),
            concatemer_partner_summary_tsv_path: Self::rna_read_batch_path_string(
                &concatemer_partner_summary_tsv_path,
            ),
            sra_preparation_plan_tsv_path: sra_plan_path,
            sra_preparation_commands_sh_path: sra_commands_path,
            read_acquisition_report,
            sample_count: rows.len(),
            ok_count,
            failed_count,
            needs_preparation_count,
            rows,
            isoform_support_rows,
            concatemer_partner_rows,
            sra_preparation_rows,
            warnings: batch_warnings,
        };
        Self::write_rna_read_batch_json(&report, &batch_report_json_path, "report")?;
        Ok(report)
    }

    pub fn collect_rna_seed_hash_catalog(
        &self,
        seq_id: &str,
        seed_feature_id: usize,
        scope: SplicingScopePreset,
        seed_filter: &RnaReadSeedFilterConfig,
    ) -> Result<Vec<RnaSeedHashCatalogEntry>, EngineError> {
        let templates =
            self.collect_rna_seed_templates(seq_id, seed_feature_id, scope, seed_filter)?;
        Ok(Self::collect_rna_seed_hash_catalog_rows(
            &templates,
            seed_filter.kmer_len,
        ))
    }

    pub fn collect_rna_seed_hash_template_audit(
        &self,
        seq_id: &str,
        seed_feature_id: usize,
        scope: SplicingScopePreset,
        seed_filter: &RnaReadSeedFilterConfig,
    ) -> Result<Vec<RnaSeedHashTemplateAuditEntry>, EngineError> {
        let templates =
            self.collect_rna_seed_templates(seq_id, seed_feature_id, scope, seed_filter)?;
        Ok(Self::collect_rna_seed_hash_template_audit_rows(&templates))
    }

    pub(super) fn collect_rna_seed_templates(
        &self,
        seq_id: &str,
        seed_feature_id: usize,
        scope: SplicingScopePreset,
        seed_filter: &RnaReadSeedFilterConfig,
    ) -> Result<Vec<SplicingTranscriptTemplate>, EngineError> {
        if seed_filter.kmer_len == 0 || seed_filter.kmer_len > 16 {
            return Err(EngineError {
                code: ErrorCode::InvalidInput,
                message: "kmer_len must be within 1..=16".to_string(),

                cause_chain: vec![],
            });
        }
        let dna = self
            .state
            .sequences
            .get(seq_id)
            .ok_or_else(|| EngineError {
                code: ErrorCode::NotFound,
                message: format!("Sequence '{seq_id}' not found"),

                cause_chain: vec![],
            })?;
        let splicing = self.build_splicing_expert_view(seq_id, seed_feature_id, scope)?;
        let templates = splicing
            .transcripts
            .iter()
            .map(|lane| Self::make_transcript_template(dna, lane, seed_filter.kmer_len))
            .filter(|template| !template.sequence.is_empty())
            .collect::<Vec<_>>();
        if templates.is_empty() {
            return Err(EngineError {
                code: ErrorCode::NotFound,
                message: format!(
                    "No transcript templates available for splicing scope '{}' on '{}'",
                    scope.as_str(),
                    seq_id
                ),

                cause_chain: vec![],
            });
        }
        Ok(templates)
    }

    fn build_rna_read_preflight_scoring_context(
        transcript_lanes: &[SplicingTranscriptLane],
        templates: &[SplicingTranscriptTemplate],
        seed_filter: &RnaReadSeedFilterConfig,
    ) -> Result<RnaReadPreflightScoringContext, EngineError> {
        let seed_catalog_rows =
            Self::collect_rna_seed_hash_catalog_rows(templates, seed_filter.kmer_len);
        let seed_index = seed_catalog_rows
            .iter()
            .map(|row| row.seed_bits)
            .collect::<HashSet<_>>();
        if seed_index.is_empty() {
            return Err(EngineError {
                code: ErrorCode::NotFound,
                message: "No directional k-mer seeds could be generated from transcript templates"
                    .to_string(),

                cause_chain: vec![],
            });
        }
        let mut seed_occurrence_counts = HashMap::<u32, usize>::new();
        for row in &seed_catalog_rows {
            *seed_occurrence_counts.entry(row.seed_bits).or_insert(0) += 1;
        }
        let seed_support_exons = Self::collect_seed_support_exon_summaries(transcript_lanes);
        let (seed_to_exons, seed_to_transitions, transcript_exon_models, _transition_rows) =
            Self::build_seed_support_indexes(&seed_support_exons, templates, seed_filter.kmer_len);
        Ok(RnaReadPreflightScoringContext {
            templates: templates.to_vec(),
            seed_index,
            seed_occurrence_counts,
            seed_template_positions: Self::build_seed_template_position_index(templates),
            seed_to_exons,
            seed_to_transitions,
            transcript_exon_models,
        })
    }

    fn score_rna_read_isoform_preflight_sequence(
        sequence: &[u8],
        transcript_id: &str,
        transcript_label: &str,
        context: &RnaReadPreflightScoringContext,
        seed_filter: &RnaReadSeedFilterConfig,
    ) -> RnaReadIsoformPreflightScore {
        let (normalized, _reverse_complemented) =
            Self::normalize_rna_read_sequence_for_scoring(sequence, seed_filter);
        let windows = Self::full_read_hash_windows(normalized.len());
        let histogram_index = HashMap::<u32, Vec<SeedHistogramWeight>>::new();
        let mut bins = vec![RnaReadSeedHistogramBin {
            start_1based: 1,
            end_1based: 1,
            confirmed_plus: 0,
            confirmed_minus: 0,
        }];
        let mut tested_kmers = 0usize;
        let mut matched_kmers = 0usize;
        let mut matched_seed_bits = HashSet::<u32>::new();
        let mut matched_seed_observations = Vec::<SeedMatchObservation>::new();
        for (start, end) in windows {
            let (tested, matched, matched_bits, matched_observations) =
                Self::count_seed_hits_in_window_with_histogram(
                    &normalized[start..end],
                    start,
                    seed_filter.kmer_len,
                    seed_filter.seed_stride_bp,
                    &context.seed_index,
                    &histogram_index,
                    &mut bins,
                    &context.seed_occurrence_counts,
                );
            tested_kmers = tested_kmers.saturating_add(tested);
            matched_kmers = matched_kmers.saturating_add(matched);
            matched_seed_bits.extend(matched_bits);
            matched_seed_observations.extend(matched_observations);
        }
        let (raw_hit_fraction, _perfect, _raw_pass) = Self::seed_hit_metrics(
            tested_kmers,
            matched_kmers,
            seed_filter.min_seed_hit_fraction,
        );
        let weighted_hit_fraction = if tested_kmers == 0 {
            0.0
        } else {
            Self::weighted_seed_support_from_occurrences(
                &matched_seed_bits,
                &context.seed_occurrence_counts,
            ) / tested_kmers as f64
        };
        let spacing = Self::compute_seed_chain_spacing_metrics(
            &matched_seed_observations,
            &context.seed_template_positions,
            &context.templates,
        );
        let mut supported_exons = HashSet::<usize>::new();
        let mut supported_transitions = HashSet::<(usize, usize)>::new();
        for bits in &matched_seed_bits {
            if let Some(exons) = context.seed_to_exons.get(bits) {
                supported_exons.extend(exons.iter().copied());
            }
            if let Some(transitions) = context.seed_to_transitions.get(bits) {
                supported_transitions.extend(transitions.iter().copied());
            }
        }
        let path_inference = Self::infer_read_exon_path(
            &context.transcript_exon_models,
            &supported_exons,
            &supported_transitions,
            &spacing.transcript_id,
        );
        let passed_seed_filter = Self::seed_filter_passes(
            raw_hit_fraction,
            weighted_hit_fraction,
            tested_kmers,
            matched_seed_bits.len(),
            spacing.support_fraction,
            spacing.median_transcript_gap,
            spacing.transcript_gap_count,
            path_inference.confirmed_transitions,
            path_inference.total_transitions,
            seed_filter,
        );
        RnaReadIsoformPreflightScore {
            transcript_id: transcript_id.to_string(),
            transcript_label: transcript_label.to_string(),
            sequence_length_bp: normalized.len(),
            passed_seed_filter,
            raw_hit_fraction,
            weighted_hit_fraction,
            unique_matched_kmers: matched_seed_bits.len(),
            chain_consistency_fraction: spacing.support_fraction,
            seed_median_transcript_gap: spacing.median_transcript_gap,
            confirmed_transitions: path_inference.confirmed_transitions,
            total_transitions: path_inference.total_transitions,
        }
    }

    fn infer_rna_read_preflight_control_id(path: &str, gene_id: &str) -> String {
        let path_upper = Path::new(path)
            .file_name()
            .and_then(|name| name.to_str())
            .unwrap_or(path)
            .to_ascii_uppercase();
        for symbol in ["TP53", "TP63", "TP73", "TRP73"] {
            if path_upper.contains(symbol) {
                return symbol.to_string();
            }
        }
        let gene = gene_id.trim();
        if gene.is_empty() {
            "unknown_control".to_string()
        } else {
            gene.to_string()
        }
    }

    fn score_rna_read_preflight_control_summaries(
        control_transcript_fasta_paths: &[String],
        context: &RnaReadPreflightScoringContext,
        seed_filter: &RnaReadSeedFilterConfig,
        warnings: &mut Vec<String>,
    ) -> Result<Vec<RnaReadIsoformPreflightControlSummary>, EngineError> {
        let mut groups = BTreeMap::<String, RnaReadPreflightControlAccumulator>::new();
        let mut next_feature_id = 1_000_000usize;
        for path in control_transcript_fasta_paths {
            let (templates, transcript_gene_lookup, _transcript_gene_lookup_by_id) =
                Self::load_external_rna_read_concatemer_templates(
                    path,
                    seed_filter.kmer_len,
                    next_feature_id,
                    warnings,
                )?;
            next_feature_id = templates
                .iter()
                .map(|template| template.transcript_feature_id)
                .max()
                .unwrap_or(next_feature_id.saturating_sub(1))
                .saturating_add(1);
            if templates.is_empty() {
                warnings.push(format!(
                    "control transcript FASTA '{}' did not contain any usable transcript records",
                    path
                ));
            }
            for template in templates {
                let gene_id = transcript_gene_lookup
                    .get(&template.transcript_feature_id)
                    .map(String::as_str)
                    .unwrap_or(template.transcript_label.as_str());
                let control_id = Self::infer_rna_read_preflight_control_id(path, gene_id);
                let score = Self::score_rna_read_isoform_preflight_sequence(
                    &template.sequence,
                    &template.transcript_id,
                    &template.transcript_label,
                    context,
                    seed_filter,
                );
                let accumulator = groups.entry(control_id).or_default();
                accumulator.source_paths.insert(path.clone());
                accumulator.transcript_count = accumulator.transcript_count.saturating_add(1);
                if score.passed_seed_filter {
                    accumulator.passed_transcript_count =
                        accumulator.passed_transcript_count.saturating_add(1);
                }
                let replace_best = accumulator.best_score.as_ref().is_none_or(|best| {
                    score
                        .raw_hit_fraction
                        .partial_cmp(&best.raw_hit_fraction)
                        .unwrap_or(Ordering::Equal)
                        .then_with(|| {
                            score
                                .weighted_hit_fraction
                                .partial_cmp(&best.weighted_hit_fraction)
                                .unwrap_or(Ordering::Equal)
                        })
                        .then_with(|| score.unique_matched_kmers.cmp(&best.unique_matched_kmers))
                        .is_gt()
                });
                if replace_best {
                    accumulator.best_score = Some(score);
                }
            }
        }
        Ok(groups
            .into_iter()
            .map(|(control_id, accumulator)| {
                let transcript_count = accumulator.transcript_count;
                let weighted_pass_probability = if transcript_count == 0 {
                    0.0
                } else {
                    accumulator.passed_transcript_count as f64 / transcript_count as f64
                };
                let best_score = accumulator.best_score;
                RnaReadIsoformPreflightControlSummary {
                    control_id,
                    source_paths: accumulator.source_paths.into_iter().collect(),
                    transcript_count,
                    passed_transcript_count: accumulator.passed_transcript_count,
                    weighted_pass_probability,
                    best_transcript_id: best_score
                        .as_ref()
                        .map(|score| score.transcript_id.clone()),
                    best_transcript_label: best_score
                        .as_ref()
                        .map(|score| score.transcript_label.clone()),
                    best_raw_hit_fraction: best_score
                        .as_ref()
                        .map(|score| score.raw_hit_fraction)
                        .unwrap_or(0.0),
                    best_weighted_hit_fraction: best_score
                        .as_ref()
                        .map(|score| score.weighted_hit_fraction)
                        .unwrap_or(0.0),
                    best_unique_matched_kmers: best_score
                        .as_ref()
                        .map(|score| score.unique_matched_kmers)
                        .unwrap_or(0),
                    best_chain_consistency_fraction: best_score
                        .as_ref()
                        .map(|score| score.chain_consistency_fraction)
                        .unwrap_or(0.0),
                    best_seed_median_transcript_gap: best_score
                        .as_ref()
                        .map(|score| score.seed_median_transcript_gap)
                        .unwrap_or(0.0),
                    best_confirmed_transitions: best_score
                        .as_ref()
                        .map(|score| score.confirmed_transitions)
                        .unwrap_or(0),
                    best_total_transitions: best_score
                        .as_ref()
                        .map(|score| score.total_transitions)
                        .unwrap_or(0),
                    worst_case_ambiguity: best_score
                        .as_ref()
                        .map(|score| score.raw_hit_fraction)
                        .unwrap_or(0.0),
                }
            })
            .collect())
    }

    fn score_rna_read_preflight_positive_transcripts(
        positive_transcript_fasta_paths: &[String],
        context: &RnaReadPreflightScoringContext,
        seed_filter: &RnaReadSeedFilterConfig,
        warnings: &mut Vec<String>,
    ) -> Result<Vec<RnaReadIsoformPreflightScore>, EngineError> {
        let mut scores = Vec::<RnaReadIsoformPreflightScore>::new();
        let mut next_feature_id = 2_000_000usize;
        for path in positive_transcript_fasta_paths {
            let (templates, _transcript_gene_lookup, _transcript_gene_lookup_by_id) =
                Self::load_external_rna_read_concatemer_templates(
                    path,
                    seed_filter.kmer_len,
                    next_feature_id,
                    warnings,
                )?;
            next_feature_id = templates
                .iter()
                .map(|template| template.transcript_feature_id)
                .max()
                .unwrap_or(next_feature_id.saturating_sub(1))
                .saturating_add(1);
            if templates.is_empty() {
                warnings.push(format!(
                    "positive transcript FASTA '{}' did not contain any usable transcript records",
                    path
                ));
            }
            for template in templates {
                scores.push(Self::score_rna_read_isoform_preflight_sequence(
                    &template.sequence,
                    &template.transcript_id,
                    &template.transcript_label,
                    context,
                    seed_filter,
                ));
            }
        }
        Ok(scores)
    }

    fn rna_read_preflight_candidate_filters(
        requested: &RnaReadSeedFilterConfig,
    ) -> Vec<RnaReadSeedFilterConfig> {
        let raw_thresholds = [requested.min_seed_hit_fraction, 0.30, 0.35, 0.40, 0.50];
        let weighted_thresholds = [requested.min_weighted_seed_hit_fraction, 0.05, 0.075, 0.10];
        let unique_thresholds = [requested.min_unique_matched_kmers, 12, 16, 20, 24];
        let chain_thresholds = [requested.min_chain_consistency_fraction, 0.40, 0.50, 0.60];
        let mut filters = Vec::<RnaReadSeedFilterConfig>::new();
        let mut seen = HashSet::<String>::new();
        for raw in raw_thresholds {
            for weighted in weighted_thresholds {
                for unique in unique_thresholds {
                    for chain in chain_thresholds {
                        let mut candidate = requested.clone();
                        candidate.min_seed_hit_fraction = raw.clamp(0.0, 1.0);
                        candidate.min_weighted_seed_hit_fraction = weighted.clamp(0.0, 1.0);
                        candidate.min_unique_matched_kmers = unique;
                        candidate.min_chain_consistency_fraction = chain.clamp(0.0, 1.0);
                        let key = format!(
                            "{}:{:.6}:{:.6}:{}:{:.6}:{:.6}:{}:{:.6}:{}:{}",
                            candidate.kmer_len,
                            candidate.min_seed_hit_fraction,
                            candidate.min_weighted_seed_hit_fraction,
                            candidate.min_unique_matched_kmers,
                            candidate.max_median_transcript_gap,
                            candidate.min_chain_consistency_fraction,
                            candidate.min_confirmed_exon_transitions,
                            candidate.min_transition_support_fraction,
                            candidate.cdna_poly_t_flip_enabled,
                            candidate.poly_t_prefix_min_bp
                        );
                        if seen.insert(key) {
                            filters.push(candidate);
                        }
                    }
                }
            }
        }
        filters
    }

    fn quote_rna_read_preflight_command_arg(raw: &str) -> String {
        if raw.is_empty() {
            "''".to_string()
        } else if raw
            .chars()
            .all(|ch| ch.is_ascii_alphanumeric() || matches!(ch, '_' | '-' | '.' | '/' | ':'))
        {
            raw.to_string()
        } else {
            format!("'{}'", raw.replace('\'', "'\"'\"'"))
        }
    }

    fn build_rna_read_seed_filter_cli_fragment(seed_filter: &RnaReadSeedFilterConfig) -> String {
        let mut fragment = format!(
            "--kmer-len {} --seed-stride-bp {} --min-seed-hit-fraction {:.3} --min-weighted-seed-hit-fraction {:.3} --min-unique-matched-kmers {} --min-chain-consistency-fraction {:.2} --max-median-transcript-gap {:.2} --min-confirmed-transitions {} --min-transition-support-fraction {:.2}",
            seed_filter.kmer_len,
            seed_filter.seed_stride_bp,
            seed_filter.min_seed_hit_fraction,
            seed_filter.min_weighted_seed_hit_fraction,
            seed_filter.min_unique_matched_kmers,
            seed_filter.min_chain_consistency_fraction,
            seed_filter.max_median_transcript_gap,
            seed_filter.min_confirmed_exon_transitions,
            seed_filter.min_transition_support_fraction,
        );
        if seed_filter.cdna_poly_t_flip_enabled {
            fragment.push_str(" --cdna-poly-t-flip");
        } else {
            fragment.push_str(" --no-cdna-poly-t-flip");
        }
        fragment.push_str(&format!(
            " --poly-t-prefix-min-bp {}",
            seed_filter.poly_t_prefix_min_bp
        ));
        fragment
    }

    fn build_rna_read_interpret_threshold_command_fragment(
        seq_id: &str,
        seed_feature_id: usize,
        scope: SplicingScopePreset,
        seed_filter: &RnaReadSeedFilterConfig,
    ) -> String {
        format!(
            "rna-reads interpret {} {} INPUT.fa[.gz] --scope {} {}",
            Self::quote_rna_read_preflight_command_arg(seq_id),
            seed_feature_id,
            scope.as_str(),
            Self::build_rna_read_seed_filter_cli_fragment(seed_filter)
        )
    }

    fn build_rna_read_preflight_threshold_recommendation(
        seq_id: &str,
        seed_feature_id: usize,
        scope: SplicingScopePreset,
        recommended_seed_filter: &RnaReadSeedFilterConfig,
        target_pass_probability: f64,
        positive_pass_probability: f64,
        control_summaries: &[RnaReadIsoformPreflightControlSummary],
    ) -> RnaReadIsoformPreflightThresholdRecommendation {
        let limiting_control = control_summaries.iter().max_by(|left, right| {
            left.weighted_pass_probability
                .partial_cmp(&right.weighted_pass_probability)
                .unwrap_or(Ordering::Equal)
                .then_with(|| {
                    left.worst_case_ambiguity
                        .partial_cmp(&right.worst_case_ambiguity)
                        .unwrap_or(Ordering::Equal)
                })
                .then_with(|| {
                    left.best_unique_matched_kmers
                        .cmp(&right.best_unique_matched_kmers)
                })
        });
        let max_control_pass_probability = control_summaries
            .iter()
            .map(|summary| summary.weighted_pass_probability)
            .fold(0.0_f64, f64::max);
        let max_control_raw = control_summaries
            .iter()
            .map(|summary| summary.best_raw_hit_fraction)
            .fold(0.0_f64, f64::max);
        let max_control_weighted = control_summaries
            .iter()
            .map(|summary| summary.best_weighted_hit_fraction)
            .fold(0.0_f64, f64::max);
        let max_control_unique = control_summaries
            .iter()
            .map(|summary| summary.best_unique_matched_kmers)
            .max()
            .unwrap_or(0);
        let basis = if control_summaries.is_empty() {
            "target_only".to_string()
        } else {
            "target_vs_control_gene_margin".to_string()
        };
        let seed_filter_cli_fragment =
            Self::build_rna_read_seed_filter_cli_fragment(recommended_seed_filter);
        let interpret_command_fragment = Self::build_rna_read_interpret_threshold_command_fragment(
            seq_id,
            seed_feature_id,
            scope,
            recommended_seed_filter,
        );
        RnaReadIsoformPreflightThresholdRecommendation {
            basis,
            target_pass_probability,
            positive_pass_probability,
            max_control_pass_probability,
            limiting_control_id: limiting_control.map(|summary| summary.control_id.clone()),
            limiting_control_transcript_id: limiting_control
                .and_then(|summary| summary.best_transcript_id.clone()),
            limiting_control_transcript_label: limiting_control
                .and_then(|summary| summary.best_transcript_label.clone()),
            control_raw_hit_margin: recommended_seed_filter.min_seed_hit_fraction - max_control_raw,
            control_weighted_hit_margin: recommended_seed_filter.min_weighted_seed_hit_fraction
                - max_control_weighted,
            control_unique_kmer_margin: recommended_seed_filter.min_unique_matched_kmers as isize
                - max_control_unique as isize,
            seed_filter_cli_fragment,
            interpret_command_fragment,
        }
    }

    fn build_rna_read_preflight_command_fragment(
        seq_id: &str,
        seed_feature_id: usize,
        scope: SplicingScopePreset,
        seed_filter: &RnaReadSeedFilterConfig,
        positive_transcript_fasta_paths: &[String],
        control_transcript_fasta_paths: &[String],
        optimize_parameters: bool,
        max_control_match_probability: f64,
    ) -> String {
        let mut command = format!(
            "rna-reads preflight-isoforms {} {} --scope {} {}",
            Self::quote_rna_read_preflight_command_arg(seq_id),
            seed_feature_id,
            scope.as_str(),
            Self::build_rna_read_seed_filter_cli_fragment(seed_filter),
        );
        for path in positive_transcript_fasta_paths {
            command.push_str(" --positive-transcript-fasta ");
            command.push_str(&Self::quote_rna_read_preflight_command_arg(path));
        }
        for path in control_transcript_fasta_paths {
            command.push_str(" --control-transcript-fasta ");
            command.push_str(&Self::quote_rna_read_preflight_command_arg(path));
        }
        if optimize_parameters {
            command.push_str(" --optimize-parameters");
            command.push_str(&format!(
                " --max-control-match-probability {:.6}",
                max_control_match_probability
            ));
        }
        command
    }

    fn evaluate_rna_read_isoform_preflight_for_filter(
        &self,
        seq_id: &str,
        seed_feature_id: usize,
        scope: SplicingScopePreset,
        seed_filter: &RnaReadSeedFilterConfig,
        positive_transcript_fasta_paths: &[String],
        control_transcript_fasta_paths: &[String],
    ) -> Result<
        (
            Vec<RnaReadIsoformPreflightScore>,
            Vec<RnaReadIsoformPreflightScore>,
            Vec<RnaReadIsoformPreflightControlSummary>,
            Vec<String>,
        ),
        EngineError,
    > {
        if seed_filter.kmer_len == 0 || seed_filter.kmer_len > 16 {
            return Err(EngineError {
                code: ErrorCode::InvalidInput,
                message: "kmer_len must be within 1..=16".to_string(),

                cause_chain: vec![],
            });
        }
        let dna = self
            .state
            .sequences
            .get(seq_id)
            .ok_or_else(|| EngineError {
                code: ErrorCode::NotFound,
                message: format!("Sequence '{seq_id}' not found"),

                cause_chain: vec![],
            })?;
        let splicing = self.build_splicing_expert_view(seq_id, seed_feature_id, scope)?;
        let transcript_lanes = splicing.transcripts;
        let templates = transcript_lanes
            .iter()
            .map(|lane| Self::make_transcript_template(dna, lane, seed_filter.kmer_len))
            .filter(|template| !template.sequence.is_empty())
            .collect::<Vec<_>>();
        if templates.is_empty() {
            return Err(EngineError {
                code: ErrorCode::NotFound,
                message: format!(
                    "No transcript templates available for splicing scope '{}' on '{}'",
                    scope.as_str(),
                    seq_id
                ),

                cause_chain: vec![],
            });
        }
        let context = Self::build_rna_read_preflight_scoring_context(
            &transcript_lanes,
            &templates,
            seed_filter,
        )?;
        let target_transcripts = templates
            .iter()
            .map(|template| {
                Self::score_rna_read_isoform_preflight_sequence(
                    &template.sequence,
                    &template.transcript_id,
                    &template.transcript_label,
                    &context,
                    seed_filter,
                )
            })
            .collect::<Vec<_>>();
        let mut warnings = Vec::<String>::new();
        let positive_control_transcripts = Self::score_rna_read_preflight_positive_transcripts(
            positive_transcript_fasta_paths,
            &context,
            seed_filter,
            &mut warnings,
        )?;
        let control_summaries = Self::score_rna_read_preflight_control_summaries(
            control_transcript_fasta_paths,
            &context,
            seed_filter,
            &mut warnings,
        )?;
        Ok((
            target_transcripts,
            positive_control_transcripts,
            control_summaries,
            warnings,
        ))
    }

    pub fn preflight_rna_read_isoforms(
        &self,
        seq_id: &str,
        seed_feature_id: usize,
        scope: SplicingScopePreset,
        seed_filter: &RnaReadSeedFilterConfig,
        optimize_parameters: bool,
        positive_transcript_fasta_paths: &[String],
        control_transcript_fasta_paths: &[String],
        max_control_match_probability: f64,
    ) -> Result<RnaReadIsoformPreflightReport, EngineError> {
        if optimize_parameters && control_transcript_fasta_paths.is_empty() {
            return Err(EngineError {
                code: ErrorCode::InvalidInput,
                message: "rna-reads preflight-isoforms --optimize-parameters requires at least one --control-transcript-fasta"
                    .to_string(),
                cause_chain: vec![],});
        }
        if !(0.0..=1.0).contains(&max_control_match_probability) {
            return Err(EngineError {
                code: ErrorCode::InvalidInput,
                message: "max_control_match_probability must be within 0.0..=1.0".to_string(),

                cause_chain: vec![],
            });
        }

        let mut recommended_seed_filter = seed_filter.clone();
        let mut search_candidate_filters = optimize_parameters;
        if optimize_parameters {
            let (target_transcripts, positive_control_transcripts, control_summaries, _warnings) =
                self.evaluate_rna_read_isoform_preflight_for_filter(
                    seq_id,
                    seed_feature_id,
                    scope,
                    seed_filter,
                    positive_transcript_fasta_paths,
                    control_transcript_fasta_paths,
                )?;
            let target_count = target_transcripts.len();
            let target_passed = target_transcripts
                .iter()
                .filter(|score| score.passed_seed_filter)
                .count();
            let positive_count = positive_control_transcripts.len();
            let positive_passed = positive_control_transcripts
                .iter()
                .filter(|score| score.passed_seed_filter)
                .count();
            let max_control_probability = control_summaries
                .iter()
                .map(|summary| summary.weighted_pass_probability)
                .fold(0.0_f64, f64::max);
            if target_count > 0
                && target_passed == target_count
                && positive_passed == positive_count
                && max_control_probability
                    <= max_control_match_probability.clamp(0.0, 1.0) + f64::EPSILON
            {
                search_candidate_filters = false;
            }
        }
        if search_candidate_filters {
            let mut best_filter: Option<RnaReadSeedFilterConfig> = None;
            let mut best_key: Option<(usize, u64, usize)> = None;
            for candidate in Self::rna_read_preflight_candidate_filters(seed_filter) {
                let (
                    target_transcripts,
                    positive_control_transcripts,
                    control_summaries,
                    _warnings,
                ) = self.evaluate_rna_read_isoform_preflight_for_filter(
                    seq_id,
                    seed_feature_id,
                    scope,
                    &candidate,
                    positive_transcript_fasta_paths,
                    control_transcript_fasta_paths,
                )?;
                let target_count = target_transcripts.len();
                let target_passed = target_transcripts
                    .iter()
                    .filter(|score| score.passed_seed_filter)
                    .count();
                let positive_count = positive_control_transcripts.len();
                let positive_passed = positive_control_transcripts
                    .iter()
                    .filter(|score| score.passed_seed_filter)
                    .count();
                if target_passed != target_count || positive_passed != positive_count {
                    continue;
                }
                let max_control_probability = control_summaries
                    .iter()
                    .map(|summary| summary.weighted_pass_probability)
                    .fold(0.0_f64, f64::max);
                if max_control_probability
                    > max_control_match_probability.clamp(0.0, 1.0) + f64::EPSILON
                {
                    continue;
                }
                let strictness = candidate.min_unique_matched_kmers
                    + (candidate.min_seed_hit_fraction * 1000.0).round() as usize
                    + (candidate.min_weighted_seed_hit_fraction * 1000.0).round() as usize
                    + (candidate.min_chain_consistency_fraction * 1000.0).round() as usize;
                let control_penalty = (max_control_probability * 1_000_000.0).round() as u64;
                let key = (
                    target_passed * 1_000_000 / target_count.max(1),
                    u64::MAX - control_penalty,
                    strictness,
                );
                if best_key.as_ref().is_none_or(|current| key > *current) {
                    best_key = Some(key);
                    best_filter = Some(candidate);
                }
            }
            if let Some(filter) = best_filter {
                recommended_seed_filter = filter;
            }
        }

        let (target_transcripts, positive_control_transcripts, control_summaries, mut warnings) =
            self.evaluate_rna_read_isoform_preflight_for_filter(
                seq_id,
                seed_feature_id,
                scope,
                &recommended_seed_filter,
                positive_transcript_fasta_paths,
                control_transcript_fasta_paths,
            )?;
        let target_transcript_count = target_transcripts.len();
        let target_passed_transcript_count = target_transcripts
            .iter()
            .filter(|score| score.passed_seed_filter)
            .count();
        let target_pass_probability = if target_transcript_count == 0 {
            0.0
        } else {
            target_passed_transcript_count as f64 / target_transcript_count as f64
        };
        let positive_control_transcript_count = positive_control_transcripts.len();
        let positive_control_passed_transcript_count = positive_control_transcripts
            .iter()
            .filter(|score| score.passed_seed_filter)
            .count();
        let positive_control_pass_probability = if positive_control_transcript_count == 0 {
            1.0
        } else {
            positive_control_passed_transcript_count as f64
                / positive_control_transcript_count as f64
        };
        if optimize_parameters {
            if target_passed_transcript_count != target_transcript_count
                || positive_control_passed_transcript_count != positive_control_transcript_count
            {
                warnings.push(format!(
                    "No candidate seed filter retained all target/positive transcripts; retained target={}/{} positive={}/{}",
                    target_passed_transcript_count,
                    target_transcript_count,
                    positive_control_passed_transcript_count,
                    positive_control_transcript_count
                ));
            }
            let max_control_probability = control_summaries
                .iter()
                .map(|summary| summary.weighted_pass_probability)
                .fold(0.0_f64, f64::max);
            if max_control_probability
                > max_control_match_probability.clamp(0.0, 1.0) + f64::EPSILON
            {
                warnings.push(format!(
                    "No candidate seed filter kept control-match probability <= {:.6}; best retained max control probability is {:.6}",
                    max_control_match_probability,
                    max_control_probability
                ));
            }
        }
        let recommended_command_fragment = Self::build_rna_read_preflight_command_fragment(
            seq_id,
            seed_feature_id,
            scope,
            &recommended_seed_filter,
            positive_transcript_fasta_paths,
            control_transcript_fasta_paths,
            optimize_parameters,
            max_control_match_probability,
        );
        let threshold_recommendation = Self::build_rna_read_preflight_threshold_recommendation(
            seq_id,
            seed_feature_id,
            scope,
            &recommended_seed_filter,
            target_pass_probability,
            positive_control_pass_probability,
            &control_summaries,
        );
        Ok(RnaReadIsoformPreflightReport {
            schema: RNA_READ_ISOFORM_PREFLIGHT_SCHEMA.to_string(),
            seq_id: seq_id.to_string(),
            seed_feature_id,
            scope,
            seed_filter: seed_filter.clone(),
            optimize_parameters,
            positive_transcript_fasta_paths: positive_transcript_fasta_paths.to_vec(),
            control_transcript_fasta_paths: control_transcript_fasta_paths.to_vec(),
            max_control_match_probability,
            target_transcript_count,
            target_passed_transcript_count,
            target_pass_probability,
            positive_control_transcript_count,
            positive_control_passed_transcript_count,
            positive_control_pass_probability,
            target_transcripts,
            positive_control_transcripts,
            control_summaries,
            recommended_seed_filter,
            threshold_recommendation,
            recommended_command_fragment,
            warnings,
        })
    }

    pub fn export_rna_seed_hash_catalog(
        &self,
        seq_id: &str,
        seed_feature_id: usize,
        scope: SplicingScopePreset,
        seed_filter: &RnaReadSeedFilterConfig,
        path: &str,
    ) -> Result<(usize, usize), EngineError> {
        let rows =
            self.collect_rna_seed_hash_catalog(seq_id, seed_feature_id, scope, seed_filter)?;

        let path = path.trim();
        if path.is_empty() {
            return Err(EngineError {
                code: ErrorCode::InvalidInput,
                message: "RNA seed-hash catalog export requires non-empty path".to_string(),

                cause_chain: vec![],
            });
        }
        let file = File::create(path).map_err(|e| EngineError {
            code: ErrorCode::Io,
            message: format!("Could not create RNA seed-hash catalog '{}': {e}", path),

            cause_chain: vec![],
        })?;
        let mut writer = BufWriter::new(file);
        writeln!(
            writer,
            "seed_bits\tseed_bits_hex\tkmer_sequence\ttranscript_feature_id\ttranscript_id\ttranscript_label\tstrand\ttemplate_offset_0based\tgenomic_pos_1based"
        )
        .map_err(|e| EngineError {
            code: ErrorCode::Io,
            message: format!("Could not write RNA seed-hash catalog header to '{}': {e}", path),
            cause_chain: vec![],})?;

        let mut unique_hashes = HashSet::<u32>::new();
        for row in &rows {
            unique_hashes.insert(row.seed_bits);
            writeln!(
                writer,
                "{}\t{:08X}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
                row.seed_bits,
                row.seed_bits,
                Self::sanitize_tsv_cell(&row.kmer_sequence),
                row.transcript_feature_id,
                Self::sanitize_tsv_cell(&row.transcript_id),
                Self::sanitize_tsv_cell(&row.transcript_label),
                Self::sanitize_tsv_cell(&row.strand),
                row.template_offset_0based,
                row.genomic_pos_1based,
            )
            .map_err(|e| EngineError {
                code: ErrorCode::Io,
                message: format!("Could not write RNA seed-hash row to '{}': {e}", path),

                cause_chain: vec![],
            })?;
        }
        writer.flush().map_err(|e| EngineError {
            code: ErrorCode::Io,
            message: format!("Could not flush RNA seed-hash catalog '{}': {e}", path),

            cause_chain: vec![],
        })?;
        Ok((rows.len(), unique_hashes.len()))
    }

    pub(super) fn collect_rna_seed_hash_catalog_rows(
        templates: &[SplicingTranscriptTemplate],
        kmer_len: usize,
    ) -> Vec<RnaSeedHashCatalogEntry> {
        if kmer_len == 0 {
            return Vec::new();
        }
        let mut seen = HashSet::<(u32, usize, bool)>::new();
        let mut rows = Vec::<RnaSeedHashCatalogEntry>::new();
        for template in templates {
            let strand_minus = template.strand.trim() == "-";
            if template.sequence.len() < kmer_len {
                continue;
            }
            for start in 0..=template.sequence.len() - kmer_len {
                let window = &template.sequence[start..start + kmer_len];
                let Some(seed_bits) = Self::encode_kmer_bits(window) else {
                    continue;
                };
                let genomic_pos_1based = template
                    .genomic_positions_1based
                    .get(start)
                    .copied()
                    .unwrap_or(1);
                if !seen.insert((seed_bits, genomic_pos_1based, strand_minus)) {
                    continue;
                }
                rows.push(RnaSeedHashCatalogEntry {
                    seed_bits,
                    kmer_sequence: String::from_utf8_lossy(window).to_string(),
                    transcript_feature_id: template.transcript_feature_id,
                    transcript_id: template.transcript_id.clone(),
                    transcript_label: template.transcript_label.clone(),
                    strand: template.strand.clone(),
                    template_offset_0based: start,
                    genomic_pos_1based,
                });
            }
        }
        rows.sort_by(|left, right| {
            left.genomic_pos_1based
                .cmp(&right.genomic_pos_1based)
                .then_with(|| left.strand.cmp(&right.strand))
                .then_with(|| left.transcript_feature_id.cmp(&right.transcript_feature_id))
                .then_with(|| {
                    left.template_offset_0based
                        .cmp(&right.template_offset_0based)
                })
                .then_with(|| left.seed_bits.cmp(&right.seed_bits))
        });
        rows
    }

    pub(super) fn collect_rna_seed_hash_template_audit_rows(
        templates: &[SplicingTranscriptTemplate],
    ) -> Vec<RnaSeedHashTemplateAuditEntry> {
        let mut rows = templates
            .iter()
            .map(|template| RnaSeedHashTemplateAuditEntry {
                transcript_feature_id: template.transcript_feature_id,
                transcript_id: template.transcript_id.clone(),
                transcript_label: template.transcript_label.clone(),
                strand: template.strand.clone(),
                template_sequence: String::from_utf8_lossy(&template.sequence).to_string(),
                template_length_bp: template.sequence.len(),
                template_first_genomic_pos_1based: template
                    .genomic_positions_1based
                    .first()
                    .copied()
                    .unwrap_or(0),
                template_last_genomic_pos_1based: template
                    .genomic_positions_1based
                    .last()
                    .copied()
                    .unwrap_or(0),
                reverse_complemented_from_genome: template.strand.trim() == "-",
            })
            .collect::<Vec<_>>();
        rows.sort_by(|left, right| {
            left.strand
                .cmp(&right.strand)
                .then_with(|| left.transcript_id.cmp(&right.transcript_id))
                .then_with(|| left.transcript_feature_id.cmp(&right.transcript_feature_id))
        });
        rows
    }

    pub(super) fn visit_fasta_records_with_offsets(
        path: &str,
        on_record: &mut dyn FnMut(
            ParsedFastaReadRecord,
            FastaVisitProgress,
        ) -> Result<(), EngineError>,
    ) -> Result<FastaVisitProgress, EngineError> {
        let file = File::open(path).map_err(|e| EngineError {
            code: ErrorCode::Io,
            message: format!("Could not open FASTA input '{}': {e}", path),

            cause_chain: vec![],
        })?;
        let input_bytes_total = file.metadata().map(|meta| meta.len()).unwrap_or(0);
        let source_bytes_read = Arc::new(AtomicU64::new(0));
        let counted_file = CountingReader::new(file, Arc::clone(&source_bytes_read));
        let lower = path.to_ascii_lowercase();
        let mut reader: Box<dyn BufRead> = if lower.ends_with(".gz") {
            let decoder = MultiGzDecoder::new(BufReader::new(counted_file));
            Box::new(BufReader::new(decoder))
        } else {
            Box::new(BufReader::new(counted_file))
        };
        let mut processed = 0usize;
        let mut current_header: Option<String> = None;
        let mut current_header_offset: usize = 0usize;
        let mut current_sequence = String::new();
        let mut offset = 0usize;
        let mut line = String::new();
        let io_read_ms = Cell::new(0.0f64);
        let record_parse_ms = Cell::new(0.0f64);
        let mut flush_record = |header: Option<String>,
                                header_offset: usize,
                                sequence: &mut String|
         -> Result<(), EngineError> {
            let Some(header_text) = header else {
                return Ok(());
            };
            let parse_started = Instant::now();
            let normalized = sequence
                .chars()
                .filter(|ch| !ch.is_whitespace())
                .map(|ch| {
                    let upper = ch.to_ascii_uppercase();
                    if upper == 'U' { 'T' } else { upper }
                })
                .collect::<String>();
            sequence.clear();
            if normalized.is_empty() {
                return Ok(());
            }
            let record_index = processed;
            let header_id = header_text
                .trim()
                .split_ascii_whitespace()
                .next()
                .filter(|v| !v.is_empty())
                .map(str::to_string)
                .unwrap_or_else(|| format!("record_{}", record_index + 1));
            processed = processed.saturating_add(1);
            let input_bytes_processed = if input_bytes_total > 0 {
                source_bytes_read
                    .load(AtomicOrdering::Relaxed)
                    .min(input_bytes_total)
            } else {
                source_bytes_read.load(AtomicOrdering::Relaxed)
            };
            record_parse_ms
                .set(record_parse_ms.get() + parse_started.elapsed().as_secs_f64() * 1000.0);
            on_record(
                ParsedFastaReadRecord {
                    record_index,
                    source_byte_offset: header_offset,
                    header_id,
                    header_text,
                    sequence: normalized.as_bytes().to_vec(),
                },
                FastaVisitProgress {
                    records_processed: processed,
                    input_bytes_processed,
                    input_bytes_total,
                    io_read_ms: io_read_ms.get(),
                    record_parse_ms: record_parse_ms.get(),
                },
            )?;
            Ok(())
        };

        loop {
            line.clear();
            let read_started = Instant::now();
            let bytes = reader.read_line(&mut line).map_err(|e| EngineError {
                code: ErrorCode::Io,
                message: format!("Could not read FASTA input '{}': {e}", path),

                cause_chain: vec![],
            })?;
            io_read_ms.set(io_read_ms.get() + read_started.elapsed().as_secs_f64() * 1000.0);
            if bytes == 0 {
                break;
            }
            let line_start_offset = offset;
            offset = offset.saturating_add(bytes);
            if line.starts_with('>') {
                flush_record(
                    current_header.take(),
                    current_header_offset,
                    &mut current_sequence,
                )?;
                current_header = Some(line[1..].trim().to_string());
                current_header_offset = line_start_offset;
                continue;
            }
            if current_header.is_none() {
                if !line.trim().is_empty() && !line.starts_with(';') {
                    return Err(EngineError::invalid_input(
                        "FASTA requires a > header before sequence data; use rna-reads panel-screen for FASTQ/gzip, not this FASTA path",
                    ));
                }
                continue;
            }
            current_sequence.push_str(line.trim());
        }
        flush_record(
            current_header.take(),
            current_header_offset,
            &mut current_sequence,
        )?;
        if processed == 0 {
            return Err(EngineError {
                code: ErrorCode::InvalidInput,
                message: format!("No FASTA records found in '{}'", path),

                cause_chain: vec![],
            });
        }
        let input_bytes_processed = if input_bytes_total > 0 {
            input_bytes_total
        } else {
            source_bytes_read.load(AtomicOrdering::Relaxed)
        };
        Ok(FastaVisitProgress {
            records_processed: processed,
            input_bytes_processed,
            input_bytes_total,
            io_read_ms: io_read_ms.get(),
            record_parse_ms: record_parse_ms.get(),
        })
    }

    #[cfg(test)]
    pub(super) fn parse_fasta_records_with_offsets_with_progress(
        path: &str,
        on_record_progress: &mut dyn FnMut(usize) -> bool,
    ) -> Result<Vec<ParsedFastaReadRecord>, EngineError> {
        let mut out = Vec::<ParsedFastaReadRecord>::new();
        let mut processed = 0usize;
        Self::visit_fasta_records_with_offsets(path, &mut |record, progress| {
            out.push(record);
            processed = progress.records_processed;
            if (processed.is_multiple_of(RNA_READ_PROGRESS_UPDATE_EVERY_READS) || processed <= 3)
                && !on_record_progress(processed)
            {
                return Err(EngineError {
                    code: ErrorCode::Internal,
                    message: "RNA-read FASTA parsing cancelled during progress reporting"
                        .to_string(),

                    cause_chain: vec![],
                });
            }
            Ok(())
        })?;
        if !on_record_progress(processed) {
            return Err(EngineError {
                code: ErrorCode::Internal,
                message: "RNA-read FASTA parsing cancelled at completion".to_string(),

                cause_chain: vec![],
            });
        }
        Ok(out)
    }

    #[cfg(test)]
    pub(super) fn parse_fasta_records_with_offsets(
        path: &str,
    ) -> Result<Vec<ParsedFastaReadRecord>, EngineError> {
        let mut noop = |_processed: usize| true;
        Self::parse_fasta_records_with_offsets_with_progress(path, &mut noop)
    }

    pub(super) fn normalize_nucleotide_base(base: u8) -> u8 {
        match base.to_ascii_uppercase() {
            b'U' => b'T',
            other => other,
        }
    }

    pub(super) fn complement_nucleotide_base(base: u8) -> u8 {
        match Self::normalize_nucleotide_base(base) {
            b'A' => b'T',
            b'T' => b'A',
            b'C' => b'G',
            b'G' => b'C',
            b'N' => b'N',
            _ => b'N',
        }
    }

    pub(super) fn reverse_complement_sequence(sequence: &[u8]) -> Vec<u8> {
        sequence
            .iter()
            .rev()
            .map(|base| Self::complement_nucleotide_base(*base))
            .collect::<Vec<_>>()
    }

    // Nanopore cDNA tails are often T-rich but can contain a few interruptions
    // (e.g. one or two mismatching bases) near the read head.
    pub(super) fn has_poly_t_prefix(sequence: &[u8], min_prefix_bp: usize) -> bool {
        const POLY_T_HEAD_MAX_SCAN_BP: usize = 96;
        const POLY_T_HEAD_WINDOW_PADDING_BP: usize = 8;
        const POLY_T_HEAD_MAX_WINDOW_START_BP: usize = 24;
        const POLY_T_HEAD_MIN_WINDOW_FRACTION: f64 = 0.60;
        const POLY_T_HEAD_MIN_CONTIGUOUS_RUN_BP: usize = 8;

        let required = min_prefix_bp.max(1);
        if sequence.len() < required {
            return false;
        }

        let scan_len = sequence
            .len()
            .min((required.saturating_add(POLY_T_HEAD_WINDOW_PADDING_BP)).max(32))
            .min(POLY_T_HEAD_MAX_SCAN_BP);
        if scan_len < required {
            return false;
        }

        let mut head = Vec::<u8>::with_capacity(scan_len);
        for base in sequence.iter().take(scan_len) {
            head.push(Self::normalize_nucleotide_base(*base));
        }

        let mut leading_t = 0usize;
        for base in &head {
            if *base == b'T' {
                leading_t = leading_t.saturating_add(1);
            } else {
                break;
            }
        }
        if leading_t >= required {
            return true;
        }

        let mut longest_t_run = 0usize;
        let mut current_t_run = 0usize;
        for base in &head {
            if *base == b'T' {
                current_t_run = current_t_run.saturating_add(1);
                longest_t_run = longest_t_run.max(current_t_run);
            } else {
                current_t_run = 0;
            }
        }
        if longest_t_run < POLY_T_HEAD_MIN_CONTIGUOUS_RUN_BP {
            return false;
        }

        let window_len = required
            .saturating_add(POLY_T_HEAD_WINDOW_PADDING_BP)
            .max(required)
            .min(scan_len);
        if window_len == 0 {
            return false;
        }
        let max_start = scan_len
            .saturating_sub(window_len)
            .min(POLY_T_HEAD_MAX_WINDOW_START_BP);
        for start in 0..=max_start {
            let end = start.saturating_add(window_len);
            let t_count = head[start..end]
                .iter()
                .filter(|base| **base == b'T')
                .count();
            if t_count < required {
                continue;
            }
            let fraction = t_count as f64 / window_len as f64;
            if fraction >= POLY_T_HEAD_MIN_WINDOW_FRACTION {
                return true;
            }
        }
        false
    }

    pub(super) fn normalize_rna_read_sequence_for_scoring(
        sequence: &[u8],
        seed_filter: &RnaReadSeedFilterConfig,
    ) -> (Vec<u8>, bool) {
        if seed_filter.cdna_poly_t_flip_enabled
            && Self::has_poly_t_prefix(sequence, seed_filter.poly_t_prefix_min_bp)
        {
            (Self::reverse_complement_sequence(sequence), true)
        } else {
            (
                sequence
                    .iter()
                    .map(|base| Self::normalize_nucleotide_base(*base))
                    .collect::<Vec<_>>(),
                false,
            )
        }
    }

    pub(super) fn base_to_2bit(base: u8) -> Option<u32> {
        match Self::normalize_nucleotide_base(base) {
            b'A' => Some(0),
            b'C' => Some(1),
            b'G' => Some(2),
            b'T' => Some(3),
            _ => None,
        }
    }

    pub(super) fn encode_kmer_bits(window: &[u8]) -> Option<u32> {
        let mut bits = 0u32;
        for base in window {
            let value = Self::base_to_2bit(*base)?;
            bits = (bits << 2) | value;
        }
        Some(bits)
    }

    pub(super) fn full_read_hash_windows(read_len: usize) -> Vec<(usize, usize)> {
        if read_len == 0 {
            return vec![];
        }
        vec![(0, read_len)]
    }

    pub(super) fn build_rna_read_seed_histogram_bins(
        seq_len_bp: usize,
    ) -> Vec<RnaReadSeedHistogramBin> {
        if seq_len_bp == 0 {
            return vec![];
        }
        let bin_count = seq_len_bp.min(RNA_READ_PROGRESS_MAX_HISTOGRAM_BINS).max(1);
        let bin_size_bp = seq_len_bp.div_ceil(bin_count);
        (0..bin_count)
            .map(|idx| {
                let start_1based = idx.saturating_mul(bin_size_bp).saturating_add(1);
                let end_1based = ((idx + 1).saturating_mul(bin_size_bp)).min(seq_len_bp);
                RnaReadSeedHistogramBin {
                    start_1based,
                    end_1based,
                    confirmed_plus: 0,
                    confirmed_minus: 0,
                }
            })
            .collect()
    }

    pub(super) fn build_rna_read_seed_histogram_index(
        templates: &[SplicingTranscriptTemplate],
        seq_len_bp: usize,
        bins: &[RnaReadSeedHistogramBin],
    ) -> HashMap<u32, Vec<SeedHistogramWeight>> {
        if seq_len_bp == 0 || bins.is_empty() {
            return HashMap::new();
        }
        let bin_size_bp = bins[0]
            .end_1based
            .saturating_sub(bins[0].start_1based)
            .saturating_add(1)
            .max(1);
        let mut expanded_positions: HashMap<u32, HashSet<(usize, bool)>> = HashMap::new();
        for template in templates {
            let strand_minus = template.strand.trim() == "-";
            for (bits, starts) in &template.kmer_positions {
                let entry = expanded_positions.entry(*bits).or_default();
                for start in starts {
                    let Some(pos_1based) = template.genomic_positions_1based.get(*start).copied()
                    else {
                        continue;
                    };
                    let pos_0based = pos_1based
                        .saturating_sub(1)
                        .min(seq_len_bp.saturating_sub(1));
                    entry.insert((pos_0based, strand_minus));
                }
            }
        }
        expanded_positions
            .into_iter()
            .map(|(bits, by_pos)| {
                let mut by_bin = HashSet::<(usize, bool)>::new();
                for (pos_0based, strand_minus) in by_pos {
                    let bin_index = (pos_0based / bin_size_bp).min(bins.len().saturating_sub(1));
                    by_bin.insert((bin_index, strand_minus));
                }
                let mut weights = by_bin
                    .into_iter()
                    .map(|(bin_index, strand_minus)| SeedHistogramWeight {
                        bin_index,
                        strand_minus,
                    })
                    .collect::<Vec<_>>();
                weights.sort_by(|left, right| {
                    left.bin_index
                        .cmp(&right.bin_index)
                        .then(left.strand_minus.cmp(&right.strand_minus))
                });
                (bits, weights)
            })
            .collect()
    }

    pub(super) fn build_seed_template_position_index(
        templates: &[SplicingTranscriptTemplate],
    ) -> HashMap<u32, Vec<SeedTemplatePosition>> {
        let mut index = HashMap::<u32, HashSet<(usize, usize)>>::new();
        for (template_idx, template) in templates.iter().enumerate() {
            for (bits, starts) in &template.kmer_positions {
                let entry = index.entry(*bits).or_default();
                for start in starts {
                    entry.insert((template_idx, *start));
                }
            }
        }
        index
            .into_iter()
            .map(|(bits, rows)| {
                let mut positions = rows
                    .into_iter()
                    .map(|(template_idx, template_pos)| SeedTemplatePosition {
                        template_idx,
                        template_pos,
                    })
                    .collect::<Vec<_>>();
                positions.sort_by(|left, right| {
                    left.template_idx
                        .cmp(&right.template_idx)
                        .then(left.template_pos.cmp(&right.template_pos))
                });
                (bits, positions)
            })
            .collect()
    }

    pub(super) fn count_seed_hits_in_window_with_histogram(
        sequence: &[u8],
        read_start_offset: usize,
        kmer_len: usize,
        seed_stride_bp: usize,
        seed_index: &HashSet<u32>,
        histogram_index: &HashMap<u32, Vec<SeedHistogramWeight>>,
        bins: &mut [RnaReadSeedHistogramBin],
        _seed_occurrence_counts: &HashMap<u32, usize>,
    ) -> (usize, usize, HashSet<u32>, Vec<SeedMatchObservation>) {
        if kmer_len == 0 || sequence.len() < kmer_len {
            return (0, 0, HashSet::new(), vec![]);
        }
        let mut tested = 0usize;
        let mut matched = 0usize;
        let mut matched_seed_bits = HashSet::<u32>::new();
        let mut matched_seed_observations = Vec::<SeedMatchObservation>::new();
        let mut plus_bins_touched = HashSet::<usize>::new();
        let mut minus_bins_touched = HashSet::<usize>::new();
        let stride = seed_stride_bp.max(1);
        for start in (0..=sequence.len() - kmer_len).step_by(stride) {
            let window = &sequence[start..start + kmer_len];
            let Some(bits) = Self::encode_kmer_bits(window) else {
                continue;
            };
            tested += 1;
            if seed_index.contains(&bits) {
                matched += 1;
                matched_seed_bits.insert(bits);
                matched_seed_observations.push(SeedMatchObservation {
                    read_start: read_start_offset.saturating_add(start),
                    bits,
                });
            }
        }
        for bits in &matched_seed_bits {
            if let Some(weights) = histogram_index.get(bits) {
                for weight in weights {
                    if weight.strand_minus {
                        minus_bins_touched.insert(weight.bin_index);
                    } else {
                        plus_bins_touched.insert(weight.bin_index);
                    }
                }
            }
        }
        for bin_index in plus_bins_touched {
            if let Some(bin) = bins.get_mut(bin_index) {
                bin.confirmed_plus = bin.confirmed_plus.saturating_add(1);
            }
        }
        for bin_index in minus_bins_touched {
            if let Some(bin) = bins.get_mut(bin_index) {
                bin.confirmed_minus = bin.confirmed_minus.saturating_add(1);
            }
        }
        (
            tested,
            matched,
            matched_seed_bits,
            matched_seed_observations,
        )
    }

    pub(super) fn seed_hit_metrics(
        tested_kmers: usize,
        matched_kmers: usize,
        min_seed_hit_fraction: f64,
    ) -> (f64, bool, bool) {
        let seed_hit_fraction = if tested_kmers == 0 {
            0.0
        } else {
            matched_kmers as f64 / tested_kmers as f64
        };
        let perfect_seed_match = tested_kmers > 0 && tested_kmers == matched_kmers;
        let passed_seed_filter = seed_hit_fraction + f64::EPSILON >= min_seed_hit_fraction;
        (seed_hit_fraction, perfect_seed_match, passed_seed_filter)
    }

    pub(super) fn weighted_seed_support_from_occurrences(
        matched_seed_bits: &HashSet<u32>,
        seed_occurrence_counts: &HashMap<u32, usize>,
    ) -> f64 {
        matched_seed_bits
            .iter()
            .map(|bits| {
                let occurrence_count = seed_occurrence_counts
                    .get(bits)
                    .copied()
                    .unwrap_or(1)
                    .max(1);
                1.0 / occurrence_count as f64
            })
            .sum::<f64>()
    }

    pub(super) fn score_density_bin_index(seed_hit_fraction: f64) -> usize {
        if RNA_READ_SCORE_DENSITY_BIN_COUNT <= 1 {
            return 0;
        }
        let clamped = seed_hit_fraction.clamp(0.0, 1.0);
        let scaled = (clamped * RNA_READ_SCORE_DENSITY_BIN_COUNT as f64).floor() as usize;
        scaled.min(RNA_READ_SCORE_DENSITY_BIN_COUNT - 1)
    }

    pub(super) fn ensure_read_length_counts_initialized(length_counts: &mut Vec<u64>) {
        if length_counts.is_empty() {
            length_counts.push(0);
        }
    }

    pub(super) fn update_read_length_counts(length_counts: &mut Vec<u64>, read_length_bp: usize) {
        Self::ensure_read_length_counts_initialized(length_counts);
        if length_counts.len() <= read_length_bp {
            length_counts.resize(read_length_bp.saturating_add(1), 0);
        }
        if let Some(bucket) = length_counts.get_mut(read_length_bp) {
            *bucket = bucket.saturating_add(1);
        }
    }

    pub(super) fn sum_read_length_counts(length_counts: &[u64]) -> usize {
        length_counts
            .iter()
            .copied()
            .fold(0usize, |acc, count| acc.saturating_add(count as usize))
    }

    pub(super) fn sum_read_length_bases(length_counts: &[u64]) -> u64 {
        length_counts
            .iter()
            .enumerate()
            .fold(0u64, |acc, (length_bp, count)| {
                acc.saturating_add((length_bp as u64).saturating_mul(*count))
            })
    }

    fn update_fraction_bin_counts(bin_counts: &mut Vec<u64>, fraction: f64) {
        if bin_counts.len() != RNA_READ_TARGET_QUERY_COVERAGE_BIN_COUNT {
            bin_counts.resize(RNA_READ_TARGET_QUERY_COVERAGE_BIN_COUNT, 0);
        }
        let clamped = fraction.clamp(0.0, 1.0);
        let idx = (clamped * (RNA_READ_TARGET_QUERY_COVERAGE_BIN_COUNT.saturating_sub(1)) as f64)
            .round() as usize;
        if let Some(bucket) =
            bin_counts.get_mut(idx.min(RNA_READ_TARGET_QUERY_COVERAGE_BIN_COUNT - 1))
        {
            *bucket = bucket.saturating_add(1);
        }
    }

    fn quantile_fraction_from_bins(bin_counts: &[u64], total_samples: usize, q: f64) -> f64 {
        if total_samples == 0 || bin_counts.is_empty() {
            return 0.0;
        }
        let target_rank = ((total_samples as f64 - 1.0) * q.clamp(0.0, 1.0)).floor() as usize;
        let mut seen = 0usize;
        for (idx, count) in bin_counts.iter().copied().enumerate() {
            if count == 0 {
                continue;
            }
            seen = seen.saturating_add(count as usize);
            if seen > target_rank {
                return idx as f64 / bin_counts.len().saturating_sub(1).max(1) as f64;
            }
        }
        1.0
    }

    fn build_rna_read_length_distribution_summary(
        length_counts: &[u64],
    ) -> RnaReadLengthDistributionSummary {
        Self::summarize_read_length_distribution(length_counts)
    }

    pub(crate) fn summarize_read_length_distribution(
        length_counts: &[u64],
    ) -> RnaReadLengthDistributionSummary {
        let sample_count = Self::sum_read_length_counts(length_counts);
        let total_bases = Self::sum_read_length_bases(length_counts);
        let (mean_length_bp, median_length_bp, p95_length_bp) =
            Self::summarize_read_lengths(length_counts, sample_count, total_bases);
        RnaReadLengthDistributionSummary {
            sample_count,
            mean_length_bp,
            min_length_bp: Self::quantile_read_length_from_counts(length_counts, sample_count, 0.0),
            q25_length_bp: Self::quantile_read_length_from_counts(
                length_counts,
                sample_count,
                0.25,
            ),
            median_length_bp,
            q75_length_bp: Self::quantile_read_length_from_counts(
                length_counts,
                sample_count,
                0.75,
            ),
            max_length_bp: Self::quantile_read_length_from_counts(length_counts, sample_count, 1.0),
            p95_length_bp,
            length_counts: length_counts.to_vec(),
        }
    }

    fn build_rna_read_fraction_distribution_summary(
        bin_counts: &[u64],
        sample_count: usize,
        fraction_sum: f64,
    ) -> RnaReadFractionDistributionSummary {
        RnaReadFractionDistributionSummary {
            sample_count,
            mean_fraction: if sample_count == 0 {
                0.0
            } else {
                fraction_sum / sample_count as f64
            },
            median_fraction: Self::quantile_fraction_from_bins(bin_counts, sample_count, 0.50),
            p95_fraction: Self::quantile_fraction_from_bins(bin_counts, sample_count, 0.95),
            bin_counts: bin_counts.to_vec(),
        }
    }

    fn classify_rna_read_full_length(
        target_start_offset_0based: usize,
        target_end_offset_0based_exclusive: usize,
        target_length_bp: usize,
        identity_fraction: f64,
        min_identity_fraction: f64,
    ) -> RnaReadFullLengthClassification {
        if target_length_bp == 0 {
            return RnaReadFullLengthClassification::default();
        }
        let aligned_target_bp = target_end_offset_0based_exclusive
            .saturating_sub(target_start_offset_0based)
            .min(target_length_bp);
        let target_coverage_fraction = aligned_target_bp as f64 / target_length_bp as f64;
        let full_length_exact = aligned_target_bp >= target_length_bp;
        let full_length_near = target_coverage_fraction + f64::EPSILON >= 0.95;
        let left_end_within_tolerance = target_start_offset_0based <= 15;
        let right_end_slack = target_length_bp.saturating_sub(target_end_offset_0based_exclusive);
        let right_end_within_tolerance = right_end_slack <= 15;
        let full_length_strict = full_length_near
            && left_end_within_tolerance
            && right_end_within_tolerance
            && identity_fraction + f64::EPSILON >= min_identity_fraction;
        RnaReadFullLengthClassification {
            target_coverage_fraction,
            full_length_exact,
            full_length_near,
            full_length_strict,
        }
    }

    fn classify_rna_read_full_length_for_mapping(
        mapping: &RnaReadMappingHit,
        target_length_bp: usize,
        min_identity_fraction: f64,
    ) -> RnaReadFullLengthClassification {
        Self::classify_rna_read_full_length(
            mapping.target_start_offset_0based,
            mapping.target_end_offset_0based_exclusive,
            target_length_bp,
            mapping.identity_fraction,
            min_identity_fraction,
        )
    }

    pub(super) fn collect_read_length_counts_for_hits<F>(
        hits: &[RnaReadInterpretationHit],
        mut include: F,
    ) -> Vec<u64>
    where
        F: FnMut(&RnaReadInterpretationHit) -> bool,
    {
        let mut counts = vec![0u64; 1];
        for hit in hits {
            if include(hit) {
                Self::update_read_length_counts(&mut counts, hit.read_length_bp);
            }
        }
        counts
    }

    pub(crate) fn auto_bin_read_length_counts(
        length_counts: &[u64],
        max_bins: usize,
    ) -> Vec<(usize, usize, u64)> {
        let max_bins = max_bins.max(1);
        let non_empty = length_counts
            .iter()
            .enumerate()
            .skip(1)
            .filter_map(|(len_bp, count)| (*count > 0).then_some((len_bp, *count)))
            .collect::<Vec<_>>();
        if non_empty.is_empty() {
            return vec![];
        }
        if non_empty.len() <= max_bins {
            return non_empty
                .into_iter()
                .map(|(len_bp, count)| (len_bp, len_bp, count))
                .collect::<Vec<_>>();
        }
        let min_len = non_empty.first().map(|(len_bp, _)| *len_bp).unwrap_or(1);
        let max_len = non_empty
            .last()
            .map(|(len_bp, _)| *len_bp)
            .unwrap_or(min_len);
        let span = max_len.saturating_sub(min_len).saturating_add(1);
        let bin_width = span.div_ceil(max_bins).max(1);
        let mut bins = Vec::<(usize, usize, u64)>::new();
        let mut start = min_len;
        loop {
            let end = (start.saturating_add(bin_width).saturating_sub(1)).min(max_len);
            let mut count = 0u64;
            for len_bp in start..=end {
                count = count.saturating_add(*length_counts.get(len_bp).unwrap_or(&0));
            }
            if count > 0 {
                bins.push((start, end, count));
            }
            if end >= max_len {
                break;
            }
            start = end.saturating_add(1);
        }
        bins
    }

    pub(crate) fn format_read_length_distribution_compact(
        length_counts: &[u64],
        max_bins: usize,
        max_segments: usize,
    ) -> String {
        let bins = Self::auto_bin_read_length_counts(length_counts, max_bins);
        if bins.is_empty() {
            return "none".to_string();
        }
        let keep = max_segments.max(1);
        let mut parts = bins
            .iter()
            .take(keep)
            .map(|(start, end, count)| {
                if start == end {
                    format!("{start}bp:{count}")
                } else {
                    format!("{start}-{end}bp:{count}")
                }
            })
            .collect::<Vec<_>>();
        if bins.len() > keep {
            parts.push(format!("+{} bins", bins.len() - keep));
        }
        parts.join(", ")
    }

    pub(super) fn quantile_read_length_from_counts(
        length_counts: &[u64],
        total_reads: usize,
        quantile: f64,
    ) -> usize {
        if total_reads == 0 || length_counts.is_empty() {
            return 0;
        }
        let q = quantile.clamp(0.0, 1.0);
        let rank = ((total_reads as f64 * q).ceil() as usize).clamp(1, total_reads);
        let mut cumulative = 0usize;
        for (len_bp, count) in length_counts.iter().enumerate() {
            cumulative = cumulative.saturating_add((*count).min(usize::MAX as u64) as usize);
            if cumulative >= rank {
                return len_bp;
            }
        }
        length_counts.len().saturating_sub(1)
    }

    pub(super) fn summarize_read_lengths(
        length_counts: &[u64],
        total_reads: usize,
        total_bases: u64,
    ) -> (f64, usize, usize) {
        if total_reads == 0 {
            return (0.0, 0, 0);
        }
        let mean = total_bases as f64 / total_reads as f64;
        let median = Self::quantile_read_length_from_counts(length_counts, total_reads, 0.50);
        let p95 = Self::quantile_read_length_from_counts(length_counts, total_reads, 0.95);
        (mean, median, p95)
    }

    pub(super) fn seed_filter_passes(
        seed_hit_fraction: f64,
        weighted_seed_hit_fraction: f64,
        tested_kmers: usize,
        unique_matched_kmers: usize,
        chain_consistency_fraction: f64,
        median_transcript_gap: f64,
        transcript_gap_count: usize,
        confirmed_transitions: usize,
        total_transitions: usize,
        seed_filter: &RnaReadSeedFilterConfig,
    ) -> bool {
        let raw_pass = seed_hit_fraction + f64::EPSILON >= seed_filter.min_seed_hit_fraction;
        let weighted_pass =
            weighted_seed_hit_fraction + f64::EPSILON >= seed_filter.min_weighted_seed_hit_fraction;
        let unique_required = seed_filter
            .min_unique_matched_kmers
            .min(tested_kmers.max(1));
        let unique_pass = unique_matched_kmers >= unique_required;
        let chain_pass =
            chain_consistency_fraction + f64::EPSILON >= seed_filter.min_chain_consistency_fraction;
        let gap_pass = if transcript_gap_count == 0 {
            tested_kmers <= 1
        } else {
            median_transcript_gap <= seed_filter.max_median_transcript_gap + f64::EPSILON
        };
        let transition_pass =
            Self::transition_gate_passes(confirmed_transitions, total_transitions, seed_filter);
        raw_pass && weighted_pass && unique_pass && chain_pass && gap_pass && transition_pass
    }

    pub(super) fn compute_msa_eligibility(
        hit: &RnaReadInterpretationHit,
        seed_filter: &RnaReadSeedFilterConfig,
    ) -> (bool, String) {
        if !hit.passed_seed_filter {
            return (false, "seed gate failed".to_string());
        }
        let Some(mapping) = &hit.best_mapping else {
            return (false, "no transcript alignment".to_string());
        };
        if mapping.query_coverage_fraction + f64::EPSILON < 0.60 {
            return (
                false,
                format!(
                    "low query coverage {:.3} < 0.600",
                    mapping.query_coverage_fraction
                ),
            );
        }
        if hit.seed_transcript_gap_count > 0
            && hit.seed_median_transcript_gap > seed_filter.max_median_transcript_gap + f64::EPSILON
        {
            return (
                false,
                format!(
                    "seed gap median {:.2} > {:.2}",
                    hit.seed_median_transcript_gap, seed_filter.max_median_transcript_gap
                ),
            );
        }
        if !Self::transition_gate_passes(
            hit.exon_transitions_confirmed,
            hit.exon_transitions_total,
            seed_filter,
        ) {
            return (
                false,
                format!(
                    "transition gate failed ({}/{})",
                    hit.exon_transitions_confirmed, hit.exon_transitions_total
                ),
            );
        }
        (
            true,
            format!(
                "seed+alignment support (identity {:.3}, coverage {:.3})",
                mapping.identity_fraction, mapping.query_coverage_fraction
            ),
        )
    }

    pub(super) fn classify_rna_read_origin(
        seed_hit_fraction: f64,
        weighted_seed_hit_fraction: f64,
        passed_seed_filter: bool,
        spacing_metrics: &SeedChainSpacingMetrics,
        path_inference: &ReadExonPathInference,
        target_feature_strand: &str,
        seed_filter: &RnaReadSeedFilterConfig,
    ) -> RnaReadOriginClassification {
        let selected_strand = path_inference.strand.trim();
        let target_strand = target_feature_strand.trim();
        let has_target_strand = !target_strand.is_empty();
        let has_selected_strand = !selected_strand.is_empty();
        let strand_matches_target =
            has_target_strand && has_selected_strand && selected_strand == target_strand;
        let transition_fraction = if path_inference.total_transitions == 0 {
            0.0
        } else {
            path_inference.confirmed_transitions as f64 / path_inference.total_transitions as f64
        };
        let has_local_block = seed_hit_fraction + f64::EPSILON >= seed_filter.min_seed_hit_fraction
            || weighted_seed_hit_fraction + f64::EPSILON
                >= seed_filter.min_weighted_seed_hit_fraction;
        let coherent_chain = spacing_metrics.support_fraction + f64::EPSILON
            >= seed_filter.min_chain_consistency_fraction;
        let strand_confidence = if !has_selected_strand {
            0.0
        } else if path_inference.strand_diagnostics.ambiguous_near_tie {
            0.35
        } else if path_inference.strand_diagnostics.competing_opposite_strand {
            0.70
        } else {
            1.0
        };
        let origin_confidence = (weighted_seed_hit_fraction.clamp(0.0, 1.0) * 0.45
            + spacing_metrics.support_fraction.clamp(0.0, 1.0) * 0.35
            + transition_fraction.clamp(0.0, 1.0) * 0.20)
            .clamp(0.0, 1.0);
        let (origin_class, reason) = if passed_seed_filter && coherent_chain {
            (
                RnaReadOriginClass::TargetCoherent,
                "passed strict seed gate with coherent transcript-chain support".to_string(),
            )
        } else if has_local_block && coherent_chain {
            (
                RnaReadOriginClass::TargetPartialLocalBlock,
                "strong local seed support with coherent chain, but strict gate not fully met"
                    .to_string(),
            )
        } else if has_local_block && has_target_strand && has_selected_strand {
            if strand_matches_target {
                (
                    RnaReadOriginClass::RoiSameStrandLocalBlock,
                    "local ROI support on target-feature strand".to_string(),
                )
            } else {
                (
                    RnaReadOriginClass::RoiReverseStrandLocalBlock,
                    "local ROI support on reverse strand relative to target feature".to_string(),
                )
            }
        } else if path_inference.strand_diagnostics.ambiguous_near_tie
            || path_inference.strand_diagnostics.competing_opposite_strand
        {
            (
                RnaReadOriginClass::TpFamilyAmbiguous,
                "cross-strand competition/ambiguity suggests family-like or shared-domain seed support"
                    .to_string(),
            )
        } else {
            (
                RnaReadOriginClass::BackgroundLikely,
                "insufficient coherent local support under current seed/coherence model"
                    .to_string(),
            )
        };
        RnaReadOriginClassification {
            origin_class,
            reason,
            origin_confidence,
            strand_confidence,
        }
    }

    pub(super) fn build_rna_read_origin_candidates(
        path_inference: &ReadExonPathInference,
        spacing_metrics: &SeedChainSpacingMetrics,
        transcript_models_by_id: &HashMap<String, TranscriptExonPathModel>,
    ) -> Vec<RnaReadOriginCandidateContribution> {
        let mut rows = Vec::<RnaReadOriginCandidateContribution>::new();
        let mut seen = HashSet::<String>::new();
        let mut push_row = |candidate_role: &str,
                            transcript_id: &str,
                            strand: &str,
                            transition_hits: usize,
                            exon_hits: usize| {
            let tid = transcript_id.trim();
            if tid.is_empty() || !seen.insert(tid.to_string()) {
                return;
            }
            rows.push(RnaReadOriginCandidateContribution {
                candidate_role: candidate_role.to_string(),
                transcript_id: tid.to_string(),
                strand: strand.to_string(),
                transition_hits,
                exon_hits,
            });
        };
        push_row(
            "selected_path",
            &path_inference.transcript_id,
            &path_inference.strand,
            path_inference.confirmed_transitions,
            path_inference.strand_diagnostics.selected_exon_hits,
        );
        push_row(
            "plus_best",
            &path_inference.strand_diagnostics.plus_best_transcript_id,
            "+",
            path_inference.strand_diagnostics.plus_best_transition_hits,
            path_inference.strand_diagnostics.plus_best_exon_hits,
        );
        push_row(
            "minus_best",
            &path_inference.strand_diagnostics.minus_best_transcript_id,
            "-",
            path_inference.strand_diagnostics.minus_best_transition_hits,
            path_inference.strand_diagnostics.minus_best_exon_hits,
        );
        if !spacing_metrics.transcript_id.trim().is_empty() {
            let seed_chain_strand = transcript_models_by_id
                .get(spacing_metrics.transcript_id.as_str())
                .map(|model| model.strand.as_str())
                .unwrap_or("");
            push_row(
                "seed_chain_best",
                spacing_metrics.transcript_id.as_str(),
                seed_chain_strand,
                0,
                spacing_metrics.support_kmers,
            );
        }
        rows
    }

    pub(super) fn build_read_seed_support_sets(
        matched_seed_bits: &HashSet<u32>,
        seed_to_exons: &HashMap<u32, Vec<usize>>,
        seed_to_transitions: &HashMap<u32, Vec<(usize, usize)>>,
    ) -> (HashSet<usize>, HashSet<(usize, usize)>) {
        let mut read_supported_exons = HashSet::<usize>::new();
        let mut read_supported_transitions = HashSet::<(usize, usize)>::new();
        for bits in matched_seed_bits {
            if let Some(exons) = seed_to_exons.get(bits) {
                read_supported_exons.extend(exons.iter().copied());
            }
            if let Some(transitions) = seed_to_transitions.get(bits) {
                read_supported_transitions.extend(transitions.iter().copied());
            }
        }
        (read_supported_exons, read_supported_transitions)
    }

    pub(super) fn compute_seed_chain_spacing_metrics(
        matched_seed_observations: &[SeedMatchObservation],
        seed_template_positions: &HashMap<u32, Vec<SeedTemplatePosition>>,
        templates: &[SplicingTranscriptTemplate],
    ) -> SeedChainSpacingMetrics {
        let mut key_counts = HashMap::<(usize, isize), usize>::new();
        for observation in matched_seed_observations {
            let Some(positions) = seed_template_positions.get(&observation.bits) else {
                continue;
            };
            for pos in positions
                .iter()
                .take(RNA_READ_SEED_CHAIN_MAX_CANDIDATES_PER_BIT)
            {
                let delta = pos.template_pos as isize - observation.read_start as isize;
                *key_counts.entry((pos.template_idx, delta)).or_insert(0) += 1;
            }
        }
        let Some(((best_template_idx, best_delta), best_support)) =
            key_counts.into_iter().max_by(|left, right| {
                left.1
                    .cmp(&right.1)
                    .then_with(|| right.0.0.cmp(&left.0.0))
                    .then_with(|| right.0.1.cmp(&left.0.1))
            })
        else {
            return SeedChainSpacingMetrics {
                median_transcript_gap: -1.0,
                ..SeedChainSpacingMetrics::default()
            };
        };
        let support_fraction = if matched_seed_observations.is_empty() {
            0.0
        } else {
            best_support as f64 / matched_seed_observations.len() as f64
        };
        let mut transcript_positions = Vec::<usize>::new();
        for observation in matched_seed_observations {
            let Some(positions) = seed_template_positions.get(&observation.bits) else {
                continue;
            };
            if let Some(pos) = positions
                .iter()
                .take(RNA_READ_SEED_CHAIN_MAX_CANDIDATES_PER_BIT)
                .find(|pos| {
                    pos.template_idx == best_template_idx
                        && (pos.template_pos as isize - observation.read_start as isize)
                            == best_delta
                })
            {
                transcript_positions.push(pos.template_pos);
            }
        }
        transcript_positions.sort_unstable();
        transcript_positions.dedup();
        let mut gaps = transcript_positions
            .windows(2)
            .map(|pair| pair[1].saturating_sub(pair[0]))
            .collect::<Vec<_>>();
        let transcript_gap_count = gaps.len();
        let median_transcript_gap = if gaps.is_empty() {
            -1.0
        } else {
            gaps.sort_unstable();
            let mid = gaps.len() / 2;
            if gaps.len() % 2 == 0 {
                (gaps[mid - 1] as f64 + gaps[mid] as f64) * 0.5
            } else {
                gaps[mid] as f64
            }
        };
        SeedChainSpacingMetrics {
            transcript_id: templates
                .get(best_template_idx)
                .map(|template| template.transcript_id.clone())
                .unwrap_or_default(),
            support_kmers: best_support,
            support_fraction,
            median_transcript_gap,
            transcript_gap_count,
        }
    }

    pub(super) fn rna_read_retention_rank(hit: &RnaReadInterpretationHit) -> RnaReadRetentionRank {
        let weighted_support_milli = (hit.weighted_matched_kmers.max(0.0) * 1000.0).round() as u64;
        let weighted_seed_hit_ppm =
            (hit.weighted_seed_hit_fraction.clamp(0.0, 1.0) * 1_000_000.0).round() as u32;
        let seed_hit_ppm = (hit.seed_hit_fraction.clamp(0.0, 1.0) * 1_000_000.0).round() as u32;
        let (has_alignment, alignment_identity_ppm, alignment_query_coverage_ppm, alignment_score) =
            if let Some(mapping) = hit.best_mapping.as_ref() {
                (
                    true,
                    (mapping.identity_fraction.clamp(0.0, 1.0) * 1_000_000.0).round() as u32,
                    (mapping.query_coverage_fraction.clamp(0.0, 1.0) * 1_000_000.0).round() as u32,
                    mapping.score as i64,
                )
            } else {
                (false, 0, 0, i64::MIN)
            };
        RnaReadRetentionRank {
            passed_seed_filter: hit.passed_seed_filter,
            has_alignment,
            alignment_identity_ppm,
            alignment_query_coverage_ppm,
            alignment_score,
            weighted_support_milli,
            weighted_seed_hit_ppm,
            seed_hit_ppm,
            matched_kmers: hit.matched_kmers,
            tested_kmers: hit.tested_kmers,
            read_length_bp: hit.read_length_bp,
            record_index: hit.record_index,
        }
    }

    pub(super) fn rna_read_phase1_score_rank(
        hit: &RnaReadInterpretationHit,
    ) -> RnaReadPhase1ScoreRank {
        let weighted_support_milli = (hit.weighted_matched_kmers.max(0.0) * 1000.0).round() as u64;
        let weighted_seed_hit_ppm =
            (hit.weighted_seed_hit_fraction.clamp(0.0, 1.0) * 1_000_000.0).round() as u32;
        let seed_hit_ppm = (hit.seed_hit_fraction.clamp(0.0, 1.0) * 1_000_000.0).round() as u32;
        RnaReadPhase1ScoreRank {
            seed_hit_ppm,
            weighted_seed_hit_ppm,
            weighted_support_milli,
            matched_kmers: hit.matched_kmers,
            tested_kmers: hit.tested_kmers,
            read_length_bp: hit.read_length_bp,
            record_index: hit.record_index,
        }
    }

    pub(super) fn sort_rna_read_hits_by_retention_rank(hits: &mut [RnaReadInterpretationHit]) {
        hits.sort_by(|left, right| {
            let left_rank = Self::rna_read_retention_rank(left);
            let right_rank = Self::rna_read_retention_rank(right);
            right_rank.cmp(&left_rank)
        });
    }

    pub(super) fn high_score_density_guarantee_bin_start(min_seed_hit_fraction: f64) -> usize {
        let threshold_bin = Self::score_density_bin_index(min_seed_hit_fraction);
        RNA_READ_SCORE_DENSITY_BIN_COUNT
            .saturating_sub(RNA_READ_RETAINED_HIGH_SCORE_BIN_GUARANTEE_COUNT)
            .max(threshold_bin)
    }

    pub(super) fn should_guarantee_rna_read_hit_by_high_score_bin(
        hit: &RnaReadInterpretationHit,
        min_seed_hit_fraction: f64,
    ) -> bool {
        hit.seed_hit_fraction + f64::EPSILON >= min_seed_hit_fraction
            && Self::score_density_bin_index(hit.seed_hit_fraction)
                >= Self::high_score_density_guarantee_bin_start(min_seed_hit_fraction)
    }

    pub(super) fn should_emit_rna_read_progress(
        reads_processed: usize,
        elapsed_since_last_emit: Duration,
        update_every_reads: usize,
    ) -> bool {
        let update_every_reads = update_every_reads.max(1);
        reads_processed <= 3
            || reads_processed.is_multiple_of(update_every_reads)
            || elapsed_since_last_emit >= RNA_READ_PROGRESS_UPDATE_MAX_INTERVAL
    }

    pub(super) fn retain_top_rna_read_hit(
        retained_hits: &mut BinaryHeap<RetainedRnaReadHit>,
        hit: RnaReadInterpretationHit,
    ) {
        let rank = Self::rna_read_retention_rank(&hit);
        if retained_hits.len() < RNA_READ_RETAINED_HITS_MAX {
            retained_hits.push(RetainedRnaReadHit { rank, hit });
            return;
        }
        let should_replace = retained_hits
            .peek()
            .map(|worst| rank > worst.rank)
            .unwrap_or(true);
        if should_replace {
            let _ = retained_hits.pop();
            retained_hits.push(RetainedRnaReadHit { rank, hit });
        }
    }

    pub(super) fn retain_top_rna_read_score_hit(
        retained_hits: &mut BinaryHeap<RetainedRnaReadScoreHit>,
        hit: &RnaReadInterpretationHit,
    ) {
        let rank = Self::rna_read_phase1_score_rank(hit);
        if retained_hits.len() < RNA_READ_RETAINED_TOP_SCORE_GUARANTEE_COUNT {
            retained_hits.push(RetainedRnaReadScoreHit {
                rank,
                hit: hit.clone(),
            });
            return;
        }
        let should_replace = retained_hits
            .peek()
            .map(|worst| rank > worst.rank)
            .unwrap_or(true);
        if should_replace {
            let _ = retained_hits.pop();
            retained_hits.push(RetainedRnaReadScoreHit {
                rank,
                hit: hit.clone(),
            });
        }
    }

    pub(super) fn retained_rna_read_hit_heap_from_rows(
        rows: &[RnaReadInterpretationHit],
    ) -> BinaryHeap<RetainedRnaReadHit> {
        let mut heap = BinaryHeap::<RetainedRnaReadHit>::new();
        for hit in rows.iter().cloned() {
            Self::retain_top_rna_read_hit(&mut heap, hit);
        }
        heap
    }

    pub(super) fn retained_rna_read_score_hit_heap_from_rows(
        rows: &[RnaReadInterpretationHit],
    ) -> BinaryHeap<RetainedRnaReadScoreHit> {
        let mut heap = BinaryHeap::<RetainedRnaReadScoreHit>::new();
        for hit in rows {
            Self::retain_top_rna_read_score_hit(&mut heap, hit);
        }
        heap
    }

    pub(super) fn retain_high_score_bin_rna_read_hit(
        retained_hits: &mut BTreeMap<usize, RnaReadInterpretationHit>,
        hit: &RnaReadInterpretationHit,
        min_seed_hit_fraction: f64,
    ) {
        if Self::should_guarantee_rna_read_hit_by_high_score_bin(hit, min_seed_hit_fraction) {
            retained_hits.insert(hit.record_index, hit.clone());
        }
    }

    pub(super) fn retained_high_score_bin_hits_from_rows(
        rows: &[RnaReadInterpretationHit],
        min_seed_hit_fraction: f64,
    ) -> BTreeMap<usize, RnaReadInterpretationHit> {
        let mut retained = BTreeMap::<usize, RnaReadInterpretationHit>::new();
        for hit in rows {
            Self::retain_high_score_bin_rna_read_hit(&mut retained, hit, min_seed_hit_fraction);
        }
        retained
    }

    pub(super) fn collect_retained_rna_read_hits_union(
        retained_hits: &BinaryHeap<RetainedRnaReadHit>,
        guaranteed_score_hits: &BinaryHeap<RetainedRnaReadScoreHit>,
        guaranteed_high_bin_hits: &BTreeMap<usize, RnaReadInterpretationHit>,
    ) -> Vec<RnaReadInterpretationHit> {
        let mut by_record_index = BTreeMap::<usize, RnaReadInterpretationHit>::new();
        for row in retained_hits.iter() {
            by_record_index.insert(row.hit.record_index, row.hit.clone());
        }
        for row in guaranteed_score_hits.iter() {
            by_record_index.insert(row.hit.record_index, row.hit.clone());
        }
        for (record_index, hit) in guaranteed_high_bin_hits {
            by_record_index.insert(*record_index, hit.clone());
        }
        let mut hits = by_record_index.into_values().collect::<Vec<_>>();
        Self::sort_rna_read_hits_by_retention_rank(&mut hits);
        hits
    }

    pub(super) fn make_rna_read_top_hit_preview(
        hit: &RnaReadInterpretationHit,
    ) -> RnaReadTopHitPreview {
        let sequence_preview = hit.sequence.chars().take(80).collect::<String>();
        let (
            aligned,
            best_alignment_mode,
            best_alignment_transcript_id,
            best_alignment_transcript_label,
            best_alignment_strand,
            best_alignment_target_start_1based,
            best_alignment_target_end_1based,
            best_alignment_identity_fraction,
            best_alignment_query_coverage_fraction,
            best_alignment_score,
        ) = if let Some(best) = &hit.best_mapping {
            (
                true,
                best.alignment_mode.as_str().to_string(),
                best.transcript_id.clone(),
                best.transcript_label.clone(),
                best.strand.clone(),
                best.target_start_1based,
                best.target_end_1based,
                best.identity_fraction,
                best.query_coverage_fraction,
                best.score,
            )
        } else {
            (
                false,
                String::new(),
                String::new(),
                String::new(),
                String::new(),
                0,
                0,
                0.0,
                0.0,
                0,
            )
        };
        RnaReadTopHitPreview {
            record_index: hit.record_index,
            header_id: hit.header_id.clone(),
            seed_hit_fraction: hit.seed_hit_fraction,
            weighted_seed_hit_fraction: hit.weighted_seed_hit_fraction,
            weighted_matched_kmers: hit.weighted_matched_kmers,
            seed_chain_transcript_id: hit.seed_chain_transcript_id.clone(),
            seed_chain_support_kmers: hit.seed_chain_support_kmers,
            seed_chain_support_fraction: hit.seed_chain_support_fraction,
            seed_median_transcript_gap: hit.seed_median_transcript_gap,
            seed_transcript_gap_count: hit.seed_transcript_gap_count,
            matched_kmers: hit.matched_kmers,
            tested_kmers: hit.tested_kmers,
            passed_seed_filter: hit.passed_seed_filter,
            reverse_complement_applied: hit.reverse_complement_applied,
            selected_strand: hit.strand_diagnostics.selected_strand.clone(),
            competing_opposite_strand: hit.strand_diagnostics.competing_opposite_strand,
            ambiguous_strand_tie: hit.strand_diagnostics.ambiguous_near_tie,
            origin_class: hit.origin_class,
            origin_reason: hit.origin_reason.clone(),
            origin_confidence: hit.origin_confidence,
            strand_confidence: hit.strand_confidence,
            origin_candidates: hit.origin_candidates.clone(),
            msa_eligible: hit.msa_eligible,
            msa_eligibility_reason: hit.msa_eligibility_reason.clone(),
            aligned,
            best_alignment_mode,
            best_alignment_transcript_id,
            best_alignment_transcript_label,
            best_alignment_strand,
            best_alignment_target_start_1based,
            best_alignment_target_end_1based,
            best_alignment_identity_fraction,
            best_alignment_query_coverage_fraction,
            best_alignment_score,
            secondary_mapping_count: hit.secondary_mappings.len(),
            read_length_bp: hit.read_length_bp,
            sequence: hit.sequence.clone(),
            sequence_preview,
        }
    }

    pub(super) fn retain_top_rna_read_preview_hit(
        retained_hits: &mut BinaryHeap<RetainedRnaReadPreviewHit>,
        hit: &RnaReadInterpretationHit,
    ) {
        let rank = Self::rna_read_retention_rank(hit);
        let preview = Self::make_rna_read_top_hit_preview(hit);
        if retained_hits.len() < RNA_READ_PROGRESS_TOP_HITS_PREVIEW_MAX {
            retained_hits.push(RetainedRnaReadPreviewHit { rank, preview });
            return;
        }
        let should_replace = retained_hits
            .peek()
            .map(|worst| rank > worst.rank)
            .unwrap_or(true);
        if should_replace {
            let _ = retained_hits.pop();
            retained_hits.push(RetainedRnaReadPreviewHit { rank, preview });
        }
    }

    pub(super) fn retained_rna_read_preview_heap_from_rows(
        rows: &[RnaReadInterpretationHit],
    ) -> BinaryHeap<RetainedRnaReadPreviewHit> {
        let mut heap = BinaryHeap::<RetainedRnaReadPreviewHit>::new();
        for hit in rows {
            Self::retain_top_rna_read_preview_hit(&mut heap, hit);
        }
        heap
    }

    pub(super) fn apply_rna_read_report_mode_to_hits(
        report_mode: RnaReadReportMode,
        min_seed_hit_fraction: f64,
        hits: Vec<RnaReadInterpretationHit>,
    ) -> Vec<RnaReadInterpretationHit> {
        match report_mode {
            RnaReadReportMode::Full => hits,
            RnaReadReportMode::SeedPassedOnly => hits
                .into_iter()
                .filter(|hit| {
                    hit.passed_seed_filter
                        || hit.seed_hit_fraction + f64::EPSILON >= min_seed_hit_fraction
                })
                .collect::<Vec<_>>(),
        }
    }

    pub(super) fn collect_rna_read_top_hit_previews(
        retained_hits: &BinaryHeap<RetainedRnaReadPreviewHit>,
    ) -> Vec<RnaReadTopHitPreview> {
        let mut rows = retained_hits.iter().cloned().collect::<Vec<_>>();
        rows.sort_by(|left, right| right.rank.cmp(&left.rank));
        rows.into_iter().map(|row| row.preview).collect::<Vec<_>>()
    }

    fn mapped_support_indices_for_mapping_by_genomic_span(
        mapping: &RnaReadMappingHit,
        splicing: &SplicingExpertView,
    ) -> (Vec<usize>, Vec<usize>) {
        let span_start = mapping.target_start_1based.min(mapping.target_end_1based);
        let span_end = mapping.target_start_1based.max(mapping.target_end_1based);
        let mut exon_indices = Vec::<usize>::new();
        for (idx, exon) in splicing.unique_exons.iter().enumerate() {
            if span_start <= exon.end_1based && span_end >= exon.start_1based {
                exon_indices.push(idx);
            }
        }
        let mut junction_indices = Vec::<usize>::new();
        for (idx, junction) in splicing.junctions.iter().enumerate() {
            let donor = junction.donor_1based.min(junction.acceptor_1based);
            let acceptor = junction.donor_1based.max(junction.acceptor_1based);
            if span_start <= donor && span_end >= acceptor {
                junction_indices.push(idx);
            }
        }
        (exon_indices, junction_indices)
    }

    fn mapped_support_indices_for_mapping_by_transcript_offsets(
        mapping: &RnaReadMappingHit,
        splicing: &SplicingExpertView,
    ) -> Option<(Vec<usize>, Vec<usize>)> {
        if mapping.target_end_offset_0based_exclusive <= mapping.target_start_offset_0based {
            return None;
        }
        let Some(transcript) = splicing
            .transcripts
            .iter()
            .find(|row| row.transcript_feature_id == mapping.transcript_feature_id)
        else {
            return None;
        };
        if transcript.exons.is_empty() {
            return None;
        }
        let exon_index = splicing
            .unique_exons
            .iter()
            .enumerate()
            .map(|(idx, exon)| ((exon.start_1based, exon.end_1based), idx))
            .collect::<HashMap<_, _>>();
        let junction_index = splicing
            .junctions
            .iter()
            .enumerate()
            .map(|(idx, junction)| ((junction.donor_1based, junction.acceptor_1based), idx))
            .collect::<HashMap<_, _>>();
        let ordered_exons = if transcript.strand.trim() == "-" {
            transcript.exons.iter().rev().collect::<Vec<_>>()
        } else {
            transcript.exons.iter().collect::<Vec<_>>()
        };
        let aligned_start = mapping.target_start_offset_0based;
        let aligned_end = mapping.target_end_offset_0based_exclusive;
        let mut template_cursor = 0usize;
        let mut exon_indices = BTreeSet::<usize>::new();
        let mut junction_indices = BTreeSet::<usize>::new();
        for (idx, exon) in ordered_exons.iter().enumerate() {
            let exon_start_1based = exon.start_1based.min(exon.end_1based);
            let exon_end_1based = exon.start_1based.max(exon.end_1based);
            let exon_len = exon_end_1based
                .saturating_sub(exon_start_1based)
                .saturating_add(1);
            if exon_len == 0 {
                continue;
            }
            let exon_offset_start = template_cursor;
            let exon_offset_end = template_cursor.saturating_add(exon_len);
            if aligned_start < exon_offset_end
                && aligned_end > exon_offset_start
                && let Some(exon_idx) = exon_index.get(&(exon_start_1based, exon_end_1based))
            {
                exon_indices.insert(*exon_idx);
            }
            if idx + 1 < ordered_exons.len() {
                let boundary_offset = exon_offset_end;
                if aligned_start < boundary_offset && aligned_end > boundary_offset {
                    let next_exon = ordered_exons[idx + 1];
                    let next_start_1based = next_exon.start_1based.min(next_exon.end_1based);
                    let next_end_1based = next_exon.start_1based.max(next_exon.end_1based);
                    let (donor_1based, acceptor_1based) = if exon_start_1based <= next_start_1based
                    {
                        (exon_end_1based, next_start_1based)
                    } else {
                        (next_end_1based, exon_start_1based)
                    };
                    if let Some(junction_idx) = junction_index.get(&(donor_1based, acceptor_1based))
                    {
                        junction_indices.insert(*junction_idx);
                    }
                }
            }
            template_cursor = exon_offset_end;
            if template_cursor >= aligned_end {
                break;
            }
        }
        Some((
            exon_indices.into_iter().collect::<Vec<_>>(),
            junction_indices.into_iter().collect::<Vec<_>>(),
        ))
    }

    fn mapped_support_indices_for_mapping(
        mapping: &RnaReadMappingHit,
        splicing: &SplicingExpertView,
    ) -> (Vec<usize>, Vec<usize>) {
        Self::mapped_support_indices_for_mapping_by_transcript_offsets(mapping, splicing)
            .unwrap_or_else(|| {
                Self::mapped_support_indices_for_mapping_by_genomic_span(mapping, splicing)
            })
    }

    fn collect_mapped_support_attribution_rows(
        mapping: &RnaReadMappingHit,
        splicing: &SplicingExpertView,
    ) -> (
        Vec<RnaReadMappedSupportExonAttribution>,
        Vec<RnaReadMappedSupportJunctionAttribution>,
    ) {
        let (exon_indices, junction_indices) =
            Self::mapped_support_indices_for_mapping(mapping, splicing);
        let mapped_exon_support = exon_indices
            .into_iter()
            .filter_map(|idx| {
                let exon = splicing.unique_exons.get(idx)?;
                Some(RnaReadMappedSupportExonAttribution {
                    start_1based: exon.start_1based,
                    end_1based: exon.end_1based,
                })
            })
            .collect::<Vec<_>>();
        let mapped_junction_support = junction_indices
            .into_iter()
            .filter_map(|idx| {
                let junction = splicing.junctions.get(idx)?;
                Some(RnaReadMappedSupportJunctionAttribution {
                    donor_1based: junction.donor_1based,
                    acceptor_1based: junction.acceptor_1based,
                })
            })
            .collect::<Vec<_>>();
        (mapped_exon_support, mapped_junction_support)
    }

    fn format_mapped_exon_support_for_tsv(rows: &[RnaReadMappedSupportExonAttribution]) -> String {
        rows.iter()
            .map(|row| format!("{}..{}", row.start_1based, row.end_1based))
            .collect::<Vec<_>>()
            .join(";")
    }

    fn format_mapped_junction_support_for_tsv(
        rows: &[RnaReadMappedSupportJunctionAttribution],
    ) -> String {
        rows.iter()
            .map(|row| format!("{}->{}", row.donor_1based, row.acceptor_1based))
            .collect::<Vec<_>>()
            .join(";")
    }

    pub(super) fn accumulate_support_counts_for_mapping(
        mapping: &RnaReadMappingHit,
        splicing: &SplicingExpertView,
        exon_counts: &mut [usize],
        junction_counts: &mut [usize],
    ) {
        let (exon_indices, junction_indices) =
            Self::mapped_support_indices_for_mapping(mapping, splicing);
        for idx in exon_indices {
            if let Some(count) = exon_counts.get_mut(idx) {
                *count = count.saturating_add(1);
            }
        }
        for idx in junction_indices {
            if let Some(count) = junction_counts.get_mut(idx) {
                *count = count.saturating_add(1);
            }
        }
    }

    pub(super) fn build_rna_read_support_frequencies_from_counts(
        splicing: &SplicingExpertView,
        exon_counts: &[usize],
        junction_counts: &[usize],
        aligned_reads: usize,
    ) -> (
        Vec<RnaReadExonSupportFrequency>,
        Vec<RnaReadJunctionSupportFrequency>,
    ) {
        let denom = aligned_reads as f64;
        let exon = splicing
            .unique_exons
            .iter()
            .enumerate()
            .map(|(idx, exon)| {
                let support_read_count = exon_counts[idx];
                let support_fraction = if aligned_reads == 0 {
                    0.0
                } else {
                    support_read_count as f64 / denom
                };
                RnaReadExonSupportFrequency {
                    start_1based: exon.start_1based,
                    end_1based: exon.end_1based,
                    support_read_count,
                    support_fraction,
                }
            })
            .collect::<Vec<_>>();
        let junction = splicing
            .junctions
            .iter()
            .enumerate()
            .map(|(idx, j)| {
                let support_read_count = junction_counts[idx];
                let support_fraction = if aligned_reads == 0 {
                    0.0
                } else {
                    support_read_count as f64 / denom
                };
                RnaReadJunctionSupportFrequency {
                    donor_1based: j.donor_1based,
                    acceptor_1based: j.acceptor_1based,
                    support_read_count,
                    support_fraction,
                }
            })
            .collect::<Vec<_>>();
        (exon, junction)
    }

    pub(super) fn make_transcript_template(
        dna: &DNAsequence,
        lane: &SplicingTranscriptLane,
        kmer_len: usize,
    ) -> SplicingTranscriptTemplate {
        let forward = dna.forward_bytes();
        let is_reverse = lane.strand.trim() == "-";
        let mut sequence = Vec::<u8>::new();
        let mut genomic_positions_1based = Vec::<usize>::new();
        let mut transcript_local_exon_ordinals = Vec::<usize>::new();

        if is_reverse {
            for (local_idx, exon) in lane.exons.iter().rev().enumerate() {
                let transcript_local_ordinal = local_idx + 1;
                for pos_1based in (exon.start_1based..=exon.end_1based).rev() {
                    let idx = pos_1based.saturating_sub(1);
                    if idx >= forward.len() {
                        continue;
                    }
                    sequence.push(Self::complement_nucleotide_base(forward[idx]));
                    genomic_positions_1based.push(pos_1based);
                    transcript_local_exon_ordinals.push(transcript_local_ordinal);
                }
            }
        } else {
            for (local_idx, exon) in lane.exons.iter().enumerate() {
                let transcript_local_ordinal = local_idx + 1;
                for pos_1based in exon.start_1based..=exon.end_1based {
                    let idx = pos_1based.saturating_sub(1);
                    if idx >= forward.len() {
                        continue;
                    }
                    sequence.push(Self::normalize_nucleotide_base(forward[idx]));
                    genomic_positions_1based.push(pos_1based);
                    transcript_local_exon_ordinals.push(transcript_local_ordinal);
                }
            }
        }

        let mut kmer_positions: HashMap<u32, Vec<usize>> = HashMap::new();
        if kmer_len > 0 && sequence.len() >= kmer_len {
            for start in 0..=sequence.len() - kmer_len {
                let window = &sequence[start..start + kmer_len];
                let Some(bits) = Self::encode_kmer_bits(window) else {
                    continue;
                };
                kmer_positions.entry(bits).or_default().push(start);
            }
        }

        SplicingTranscriptTemplate {
            transcript_feature_id: lane.transcript_feature_id,
            transcript_id: lane.transcript_id.clone(),
            transcript_label: lane.label.clone(),
            strand: lane.strand.clone(),
            sequence,
            genomic_positions_1based,
            transcript_local_exon_ordinals,
            kmer_positions,
        }
    }

    pub(super) fn build_exon_position_ordinal_map(
        exon_summaries: &[SplicingExonSummary],
    ) -> HashMap<usize, (usize, usize, usize)> {
        let mut map = HashMap::<usize, (usize, usize, usize)>::new();
        for (idx, exon) in exon_summaries.iter().enumerate() {
            let ordinal = idx + 1;
            for pos in exon.start_1based..=exon.end_1based {
                let previous = map.insert(pos, (ordinal, exon.start_1based, exon.end_1based));
                debug_assert!(
                    previous.is_none(),
                    "RNA-read exonic-part projection generated overlapping bins"
                );
            }
        }
        map
    }

    fn collect_seed_support_exonic_part_partition(
        transcript_lanes: &[SplicingTranscriptLane],
    ) -> Vec<RnaReadExonicPartPartitionBin> {
        let mut breakpoints = BTreeSet::<usize>::new();
        let mut exon_intervals = Vec::<(usize, usize, usize)>::new();
        let mut transcript_ids = HashSet::<usize>::new();
        for lane in transcript_lanes {
            transcript_ids.insert(lane.transcript_feature_id);
            for exon in &lane.exons {
                let start_1based = exon.start_1based.min(exon.end_1based);
                let end_1based = exon.start_1based.max(exon.end_1based);
                if start_1based == 0 || end_1based < start_1based {
                    continue;
                }
                breakpoints.insert(start_1based);
                breakpoints.insert(end_1based.saturating_add(1));
                exon_intervals.push((start_1based, end_1based, lane.transcript_feature_id));
            }
        }
        let transcript_count = transcript_ids.len().max(1);
        let breakpoints = breakpoints.into_iter().collect::<Vec<_>>();
        let mut exonic_parts = Vec::<RnaReadExonicPartPartitionBin>::new();
        for window in breakpoints.windows(2) {
            let start_1based = window[0];
            let end_exclusive_1based = window[1];
            if end_exclusive_1based <= start_1based {
                continue;
            }
            let end_1based = end_exclusive_1based - 1;
            let mut supporting_transcripts = exon_intervals
                .iter()
                .filter(|(exon_start, exon_end, _)| {
                    *exon_start <= start_1based && *exon_end >= end_1based
                })
                .map(|(_, _, transcript_feature_id)| *transcript_feature_id)
                .collect::<HashSet<_>>()
                .into_iter()
                .collect::<Vec<_>>();
            if supporting_transcripts.is_empty() {
                continue;
            }
            supporting_transcripts.sort_unstable();
            let constitutive = supporting_transcripts.len() == transcript_count;
            exonic_parts.push(RnaReadExonicPartPartitionBin {
                start_1based,
                end_1based,
                supporting_transcript_feature_ids: supporting_transcripts,
                constitutive,
            });
        }
        exonic_parts
    }

    pub(super) fn collect_seed_support_exon_summaries(
        transcript_lanes: &[SplicingTranscriptLane],
    ) -> Vec<SplicingExonSummary> {
        Self::collect_seed_support_exonic_part_partition(transcript_lanes)
            .iter()
            .map(RnaReadExonicPartPartitionBin::summary)
            .collect()
    }

    fn synthesized_rna_read_dexseq_gene_id(seq_id: &str) -> String {
        let mut token = seq_id
            .trim()
            .chars()
            .map(|ch| {
                if ch.is_ascii_alphanumeric() || matches!(ch, '.' | '_' | '-') {
                    ch
                } else {
                    '_'
                }
            })
            .collect::<String>();
        while token.contains("__") {
            token = token.replace("__", "_");
        }
        let token = token.trim_matches('_');
        if token.is_empty() {
            "GENtle_unassigned_sequence".to_string()
        } else {
            format!("GENtle_unassigned_{token}")
        }
    }

    fn build_rna_read_exonic_part_bins(
        dna: &DNAsequence,
        seq_id: &str,
        transcript_lanes: &[SplicingTranscriptLane],
        target_gene_ids: &[String],
        default_group_label: &str,
        partition: &[RnaReadExonicPartPartitionBin],
    ) -> Vec<RnaReadExonicPartBin> {
        let fallback_gene_id = Self::synthesized_rna_read_dexseq_gene_id(seq_id);
        let mut normalized_target_gene_ids = target_gene_ids
            .iter()
            .map(|gene_id| gene_id.trim())
            .filter(|gene_id| !gene_id.is_empty())
            .map(str::to_string)
            .collect::<Vec<_>>();
        normalized_target_gene_ids.sort_by_key(|gene_id| gene_id.to_ascii_lowercase());
        normalized_target_gene_ids.dedup_by(|left, right| left.eq_ignore_ascii_case(right));
        let sole_target_gene_id =
            (normalized_target_gene_ids.len() == 1).then(|| normalized_target_gene_ids[0].clone());
        let default_group_label = default_group_label.trim();
        let usable_default_group = (!default_group_label.is_empty()
            && !default_group_label.starts_with("mRNA-group-"))
        .then(|| default_group_label.to_string());

        let mut lane_by_feature_id = HashMap::<usize, &SplicingTranscriptLane>::new();
        let mut gene_by_feature_id = HashMap::<usize, String>::new();
        for lane in transcript_lanes {
            lane_by_feature_id.insert(lane.transcript_feature_id, lane);
            let annotated_gene =
                dna.features()
                    .get(lane.transcript_feature_id)
                    .and_then(|feature| {
                        Self::first_nonempty_feature_qualifier(
                            feature,
                            &[
                                "gene",
                                "gene_id",
                                "locus_tag",
                                "standard_name",
                                "gene_synonym",
                            ],
                        )
                    });
            let gene_id = annotated_gene
                .or_else(|| sole_target_gene_id.clone())
                .or_else(|| {
                    if lane.has_target_feature {
                        usable_default_group.clone()
                    } else {
                        None
                    }
                })
                .unwrap_or_else(|| fallback_gene_id.clone());
            gene_by_feature_id.insert(lane.transcript_feature_id, gene_id);
        }

        let mut bins = Vec::<RnaReadExonicPartBin>::with_capacity(partition.len());
        for (index, part) in partition.iter().enumerate() {
            let mut gene_ids = BTreeSet::<String>::new();
            let mut transcript_ids = BTreeSet::<String>::new();
            let mut strands = BTreeSet::<String>::new();
            for transcript_feature_id in &part.supporting_transcript_feature_ids {
                if let Some(gene_id) = gene_by_feature_id.get(transcript_feature_id) {
                    gene_ids.insert(gene_id.clone());
                }
                if let Some(lane) = lane_by_feature_id.get(transcript_feature_id) {
                    if !lane.transcript_id.trim().is_empty() {
                        transcript_ids.insert(lane.transcript_id.trim().to_string());
                    }
                    let strand = lane.strand.trim();
                    if strand == "+" || strand == "-" {
                        strands.insert(strand.to_string());
                    }
                }
            }
            if gene_ids.is_empty() {
                gene_ids.insert(fallback_gene_id.clone());
            }
            let strand = if strands.len() == 1 {
                strands
                    .into_iter()
                    .next()
                    .unwrap_or_else(|| ".".to_string())
            } else {
                ".".to_string()
            };
            bins.push(RnaReadExonicPartBin {
                global_ordinal: index + 1,
                gene_id: gene_ids.into_iter().collect::<Vec<_>>().join("+"),
                exonic_part_number: 0,
                start_1based: part.start_1based,
                end_1based: part.end_1based,
                strand,
                transcripts: transcript_ids.into_iter().collect(),
                constitutive: part.constitutive,
            });
        }

        let mut indices_by_gene = BTreeMap::<String, Vec<usize>>::new();
        for (index, bin) in bins.iter().enumerate() {
            indices_by_gene
                .entry(bin.gene_id.clone())
                .or_default()
                .push(index);
        }
        for indices in indices_by_gene.values_mut() {
            indices.sort_by_key(|index| {
                let bin = &bins[*index];
                (bin.start_1based, bin.end_1based, bin.global_ordinal)
            });
            for (part_index, bin_index) in indices.iter().copied().enumerate() {
                bins[bin_index].exonic_part_number = part_index + 1;
            }
        }
        bins
    }

    #[cfg(test)]
    pub(super) fn collect_rna_read_exonic_part_bins(
        dna: &DNAsequence,
        seq_id: &str,
        transcript_lanes: &[SplicingTranscriptLane],
        target_gene_ids: &[String],
        default_group_label: &str,
    ) -> Vec<RnaReadExonicPartBin> {
        let partition = Self::collect_seed_support_exonic_part_partition(transcript_lanes);
        Self::build_rna_read_exonic_part_bins(
            dna,
            seq_id,
            transcript_lanes,
            target_gene_ids,
            default_group_label,
            &partition,
        )
    }

    pub(super) fn build_seed_support_indexes(
        exon_summaries: &[SplicingExonSummary],
        templates: &[SplicingTranscriptTemplate],
        kmer_len: usize,
    ) -> (
        HashMap<u32, Vec<usize>>,
        HashMap<u32, Vec<(usize, usize)>>,
        Vec<TranscriptExonPathModel>,
        Vec<RnaReadTransitionSupportRow>,
    ) {
        if kmer_len == 0 {
            return (HashMap::new(), HashMap::new(), vec![], vec![]);
        }
        let exon_position_ordinal = Self::build_exon_position_ordinal_map(exon_summaries);
        let mut seed_to_exons = HashMap::<u32, HashSet<usize>>::new();
        let mut seed_to_transitions = HashMap::<u32, HashSet<(usize, usize)>>::new();
        let mut transcript_models = Vec::<TranscriptExonPathModel>::new();
        let mut transition_catalog = BTreeSet::<(usize, usize)>::new();

        for template in templates {
            let mut transcript_exons = Vec::<usize>::new();
            let mut transcript_exon_local_ordinals = Vec::<usize>::new();
            let mut transcript_path_segments = Vec::<(usize, usize)>::new();
            for (offset, pos) in template.genomic_positions_1based.iter().enumerate() {
                let Some((ordinal, _, _)) = exon_position_ordinal.get(pos).copied() else {
                    continue;
                };
                let transcript_local_ordinal = template
                    .transcript_local_exon_ordinals
                    .get(offset)
                    .copied()
                    .unwrap_or_default();
                if transcript_exons.last().copied() != Some(ordinal) {
                    transcript_exons.push(ordinal);
                    transcript_exon_local_ordinals.push(transcript_local_ordinal);
                }
                if transcript_local_ordinal > 0
                    && transcript_path_segments.last().copied()
                        != Some((ordinal, transcript_local_ordinal))
                {
                    transcript_path_segments.push((ordinal, transcript_local_ordinal));
                }
            }
            if transcript_exons.is_empty() {
                continue;
            }
            let mut transcript_local_ordinals = Vec::<usize>::new();
            let mut transcript_local_transition_edges = Vec::<(usize, usize)>::new();
            let mut previous_global_ordinal = None::<usize>;
            for (global_ordinal, local_ordinal) in &transcript_path_segments {
                if transcript_local_ordinals.last().copied() != Some(*local_ordinal) {
                    if !transcript_local_ordinals.is_empty()
                        && let Some(previous) = previous_global_ordinal
                    {
                        transcript_local_transition_edges.push((previous, *global_ordinal));
                    }
                    transcript_local_ordinals.push(*local_ordinal);
                }
                previous_global_ordinal = Some(*global_ordinal);
            }
            let transcript_transitions = transcript_exons
                .windows(2)
                .zip(transcript_exon_local_ordinals.windows(2))
                .filter_map(|(pair, local_pair)| {
                    if local_pair[0] > 0 && local_pair[0] == local_pair[1] {
                        None
                    } else {
                        Some((pair[0], pair[1]))
                    }
                })
                .collect::<Vec<_>>();
            for transition in &transcript_transitions {
                transition_catalog.insert(*transition);
            }
            transcript_models.push(TranscriptExonPathModel {
                transcript_feature_id: template.transcript_feature_id,
                transcript_id: template.transcript_id.clone(),
                transcript_label: template.transcript_label.clone(),
                strand: template.strand.clone(),
                exon_ordinals: transcript_exons.clone(),
                exon_local_ordinals: transcript_exon_local_ordinals.clone(),
                transitions: transcript_transitions.clone(),
                transcript_local_ordinals,
                transcript_local_transition_edges,
            });

            if template.sequence.len() < kmer_len {
                continue;
            }
            for start in 0..=template.sequence.len() - kmer_len {
                let window = &template.sequence[start..start + kmer_len];
                let Some(bits) = Self::encode_kmer_bits(window) else {
                    continue;
                };
                let mut touched_segments = Vec::<(usize, usize)>::new();
                for offset in start..start + kmer_len {
                    let Some(pos_1based) = template.genomic_positions_1based.get(offset).copied()
                    else {
                        continue;
                    };
                    let Some((ordinal, _, _)) = exon_position_ordinal.get(&pos_1based).copied()
                    else {
                        continue;
                    };
                    let transcript_local_ordinal = template
                        .transcript_local_exon_ordinals
                        .get(offset)
                        .copied()
                        .unwrap_or_default();
                    let segment = (ordinal, transcript_local_ordinal);
                    if touched_segments.last().copied() != Some(segment) {
                        touched_segments.push(segment);
                    }
                }
                let mut touched_exons = touched_segments
                    .iter()
                    .map(|(ordinal, _)| *ordinal)
                    .collect::<Vec<_>>();
                touched_exons.dedup();
                if touched_exons.is_empty() {
                    continue;
                }
                seed_to_exons
                    .entry(bits)
                    .or_default()
                    .extend(touched_exons.iter().copied());
                if touched_segments.len() >= 2 {
                    let row = seed_to_transitions.entry(bits).or_default();
                    for pair in touched_segments.windows(2) {
                        let (from_ordinal, from_local_ordinal) = pair[0];
                        let (to_ordinal, to_local_ordinal) = pair[1];
                        if from_ordinal == to_ordinal
                            || (from_local_ordinal > 0 && from_local_ordinal == to_local_ordinal)
                        {
                            continue;
                        }
                        row.insert((from_ordinal, to_ordinal));
                    }
                }
            }
        }

        let mut seed_to_exons_vec = seed_to_exons
            .into_iter()
            .map(|(bits, ordinals)| {
                let mut rows = ordinals.into_iter().collect::<Vec<_>>();
                rows.sort_unstable();
                (bits, rows)
            })
            .collect::<HashMap<_, _>>();
        for rows in seed_to_exons_vec.values_mut() {
            rows.dedup();
        }

        let mut seed_to_transitions_vec = seed_to_transitions
            .into_iter()
            .map(|(bits, transitions)| {
                let mut rows = transitions.into_iter().collect::<Vec<_>>();
                rows.sort_unstable_by(|left, right| {
                    left.0.cmp(&right.0).then(left.1.cmp(&right.1))
                });
                (bits, rows)
            })
            .collect::<HashMap<_, _>>();
        for rows in seed_to_transitions_vec.values_mut() {
            rows.dedup();
        }

        transcript_models.sort_by(|left, right| {
            left.transcript_feature_id
                .cmp(&right.transcript_feature_id)
                .then_with(|| left.transcript_id.cmp(&right.transcript_id))
        });

        let transition_support_rows = transition_catalog
            .into_iter()
            .map(|(from_ord, to_ord)| {
                let from_exon = exon_summaries.get(from_ord.saturating_sub(1));
                let to_exon = exon_summaries.get(to_ord.saturating_sub(1));
                RnaReadTransitionSupportRow {
                    from_exon_ordinal: from_ord,
                    to_exon_ordinal: to_ord,
                    from_start_1based: from_exon.map(|row| row.start_1based).unwrap_or(0),
                    from_end_1based: from_exon.map(|row| row.end_1based).unwrap_or(0),
                    to_start_1based: to_exon.map(|row| row.start_1based).unwrap_or(0),
                    to_end_1based: to_exon.map(|row| row.end_1based).unwrap_or(0),
                    support_read_count: 0,
                }
            })
            .collect::<Vec<_>>();

        (
            seed_to_exons_vec,
            seed_to_transitions_vec,
            transcript_models,
            transition_support_rows,
        )
    }

    pub(super) fn collect_sparse_target_transcript_lanes(
        dna: &DNAsequence,
        seed_feature_id: usize,
        scope: SplicingScopePreset,
        target_feature_strand: &str,
        target_gene_ids: &[String],
        already_present_feature_ids: &HashSet<usize>,
    ) -> Result<(Vec<SplicingTranscriptLane>, Vec<String>, Vec<String>), EngineError> {
        if target_gene_ids.is_empty() {
            return Ok((vec![], vec![], vec![]));
        }
        let features = dna.features();
        let target_feature = features.get(seed_feature_id).ok_or_else(|| EngineError {
            code: ErrorCode::NotFound,
            message: format!("Feature id '{}' was not found in sequence", seed_feature_id),

            cause_chain: vec![],
        })?;
        let target_is_reverse = feature_is_reverse(target_feature);
        let restrict_to_target_strand = scope.restrict_to_target_strand();

        let mut requested = target_gene_ids
            .iter()
            .map(|raw| raw.trim())
            .filter(|raw| !raw.is_empty())
            .map(|raw| raw.to_string())
            .collect::<Vec<_>>();
        requested.sort_by_key(|left| left.to_ascii_lowercase());
        requested.dedup_by(|left, right| left.eq_ignore_ascii_case(right));
        let requested_lower = requested
            .iter()
            .map(|gene| gene.to_ascii_lowercase())
            .collect::<HashSet<_>>();

        let mut matched_requested = HashSet::<String>::new();
        let mut lanes = Vec::<SplicingTranscriptLane>::new();
        for (idx, feature) in features.iter().enumerate() {
            if !Self::is_splicing_transcript_feature(feature) {
                continue;
            }
            let group = Self::splicing_group_label(feature, idx);
            if !requested_lower.contains(&group.to_ascii_lowercase()) {
                continue;
            }
            let is_reverse = feature_is_reverse(feature);
            if restrict_to_target_strand && is_reverse != target_is_reverse {
                continue;
            }
            matched_requested.insert(group.to_ascii_lowercase());
            if already_present_feature_ids.contains(&idx) {
                continue;
            }
            let mut exon_ranges = vec![];
            collect_location_ranges_usize(&feature.location, &mut exon_ranges);
            if exon_ranges.is_empty() {
                let (from, to) = feature.location.find_bounds().map_err(|e| EngineError {
                    code: ErrorCode::InvalidInput,
                    message: format!("Could not parse transcript range: {e}"),

                    cause_chain: vec![],
                })?;
                if from >= 0 && to >= 0 {
                    exon_ranges.push((from as usize, to as usize));
                }
            }
            exon_ranges.sort_unstable_by(|a, b| a.0.cmp(&b.0).then(a.1.cmp(&b.1)));
            exon_ranges.retain(|(start, end)| end > start);
            if exon_ranges.is_empty() {
                continue;
            }
            let mut introns = Vec::<(usize, usize)>::new();
            for pair in exon_ranges.windows(2) {
                let left = pair[0];
                let right = pair[1];
                if right.0 > left.1 {
                    introns.push((left.1, right.0));
                }
            }
            let exon_cds_phases =
                Self::exon_cds_phases_for_transcript(feature, &exon_ranges, is_reverse);
            lanes.push(SplicingTranscriptLane {
                transcript_feature_id: idx,
                transcript_id: Self::feature_transcript_id(feature, idx),
                label: Self::feature_display_label(feature, idx),
                strand: if is_reverse {
                    "-".to_string()
                } else {
                    "+".to_string()
                },
                exons: Self::range_vec_to_splicing(exon_ranges),
                exon_cds_phases,
                introns: Self::range_vec_to_splicing(introns),
                has_target_feature: idx == seed_feature_id,
            });
        }
        lanes.sort_by(|left, right| {
            left.transcript_id
                .cmp(&right.transcript_id)
                .then(left.transcript_feature_id.cmp(&right.transcript_feature_id))
        });
        let mut matched_gene_ids = requested
            .iter()
            .filter(|gene| matched_requested.contains(&gene.to_ascii_lowercase()))
            .cloned()
            .collect::<Vec<_>>();
        let mut missing_gene_ids = requested
            .iter()
            .filter(|gene| !matched_requested.contains(&gene.to_ascii_lowercase()))
            .cloned()
            .collect::<Vec<_>>();
        matched_gene_ids.sort_by_key(|left| left.to_ascii_lowercase());
        missing_gene_ids.sort_by_key(|left| left.to_ascii_lowercase());
        if restrict_to_target_strand && target_feature_strand.trim().is_empty() {
            missing_gene_ids = requested;
            lanes.clear();
            matched_gene_ids.clear();
        }
        Ok((lanes, matched_gene_ids, missing_gene_ids))
    }

    pub(super) fn build_isoform_support_accumulators(
        transcript_models: &[TranscriptExonPathModel],
    ) -> BTreeMap<String, IsoformSupportAccumulator> {
        let mut out = BTreeMap::<String, IsoformSupportAccumulator>::new();
        for model in transcript_models {
            out.insert(
                model.transcript_id.clone(),
                IsoformSupportAccumulator {
                    transcript_feature_id: model.transcript_feature_id,
                    transcript_id: model.transcript_id.clone(),
                    transcript_label: model.transcript_label.clone(),
                    strand: model.strand.clone(),
                    exon_count: model.exon_ordinals.len(),
                    expected_transition_count: model.transitions.len(),
                    ..IsoformSupportAccumulator::default()
                },
            );
        }
        out
    }

    pub(super) fn update_isoform_support_accumulator(
        accumulators: &mut BTreeMap<String, IsoformSupportAccumulator>,
        assigned_transcript_id: &str,
        assigned_strand: &str,
        passed_seed_filter: bool,
        seed_median_gap: f64,
        transition_confirmed: usize,
        transition_total: usize,
        seed_hit_fraction: f64,
        weighted_seed_hit_fraction: f64,
        chain_preferred_strand: &str,
        competing_opposite_strand: bool,
        ambiguous_strand_tie: bool,
        read_supported_transitions: &HashSet<(usize, usize)>,
        transcript_models_by_id: &HashMap<String, TranscriptExonPathModel>,
    ) {
        let Some(row) = accumulators.get_mut(assigned_transcript_id) else {
            return;
        };
        row.reads_assigned = row.reads_assigned.saturating_add(1);
        if passed_seed_filter {
            row.reads_seed_passed = row.reads_seed_passed.saturating_add(1);
        }
        if seed_median_gap.is_finite() && seed_median_gap >= 0.0 {
            row.seed_gap_sum += seed_median_gap;
            row.seed_gap_count = row.seed_gap_count.saturating_add(1);
        }
        if passed_seed_filter && transition_total > 0 {
            row.confirmed_transition_fraction_sum +=
                transition_confirmed as f64 / transition_total as f64;
            row.confirmed_transition_fraction_count =
                row.confirmed_transition_fraction_count.saturating_add(1);
        }
        row.best_seed_hit_fraction = row.best_seed_hit_fraction.max(seed_hit_fraction);
        row.best_weighted_seed_hit_fraction = row
            .best_weighted_seed_hit_fraction
            .max(weighted_seed_hit_fraction);
        if !chain_preferred_strand.is_empty() && chain_preferred_strand == assigned_strand {
            row.reads_chain_same_strand = row.reads_chain_same_strand.saturating_add(1);
        }
        if competing_opposite_strand {
            row.reads_with_opposite_strand_competition =
                row.reads_with_opposite_strand_competition.saturating_add(1);
        }
        if ambiguous_strand_tie {
            row.reads_ambiguous_strand_ties = row.reads_ambiguous_strand_ties.saturating_add(1);
        }
        if passed_seed_filter
            && let Some(model) = transcript_models_by_id.get(assigned_transcript_id)
        {
            for transition in &model.transitions {
                if read_supported_transitions.contains(transition) {
                    row.transition_rows_supported.insert(*transition);
                }
            }
        }
    }

    pub(super) fn collect_isoform_support_rows(
        accumulators: &BTreeMap<String, IsoformSupportAccumulator>,
    ) -> Vec<RnaReadIsoformSupportRow> {
        let mut rows = accumulators
            .values()
            .map(|row| {
                let transition_rows_supported = row.transition_rows_supported.len();
                let transition_rows_supported_fraction = if row.expected_transition_count == 0 {
                    0.0
                } else {
                    transition_rows_supported as f64 / row.expected_transition_count as f64
                };
                let mean_seed_median_gap = if row.seed_gap_count == 0 {
                    -1.0
                } else {
                    row.seed_gap_sum / row.seed_gap_count as f64
                };
                let mean_confirmed_transition_fraction =
                    if row.confirmed_transition_fraction_count == 0 {
                        0.0
                    } else {
                        row.confirmed_transition_fraction_sum
                            / row.confirmed_transition_fraction_count as f64
                    };
                RnaReadIsoformSupportRow {
                    transcript_feature_id: row.transcript_feature_id,
                    transcript_id: row.transcript_id.clone(),
                    transcript_label: row.transcript_label.clone(),
                    strand: row.strand.clone(),
                    exon_count: row.exon_count,
                    expected_transition_count: row.expected_transition_count,
                    reads_assigned: row.reads_assigned,
                    reads_seed_passed: row.reads_seed_passed,
                    transition_rows_supported,
                    transition_rows_supported_fraction,
                    mean_seed_median_gap,
                    mean_confirmed_transition_fraction,
                    best_seed_hit_fraction: row.best_seed_hit_fraction,
                    best_weighted_seed_hit_fraction: row.best_weighted_seed_hit_fraction,
                    reads_chain_same_strand: row.reads_chain_same_strand,
                    reads_with_opposite_strand_competition: row
                        .reads_with_opposite_strand_competition,
                    reads_ambiguous_strand_ties: row.reads_ambiguous_strand_ties,
                }
            })
            .collect::<Vec<_>>();
        rows.sort_by(|left, right| {
            right
                .reads_seed_passed
                .cmp(&left.reads_seed_passed)
                .then(right.reads_assigned.cmp(&left.reads_assigned))
                .then_with(|| {
                    right
                        .mean_confirmed_transition_fraction
                        .partial_cmp(&left.mean_confirmed_transition_fraction)
                        .unwrap_or(Ordering::Equal)
                })
                .then_with(|| {
                    right
                        .best_weighted_seed_hit_fraction
                        .partial_cmp(&left.best_weighted_seed_hit_fraction)
                        .unwrap_or(Ordering::Equal)
                })
                .then_with(|| left.transcript_id.cmp(&right.transcript_id))
        });
        rows
    }

    pub(super) fn collect_mapped_isoform_support_rows(
        hits: &[RnaReadInterpretationHit],
        min_identity_fraction: f64,
    ) -> Vec<RnaReadMappedIsoformSupportRow> {
        let thresholds = Self::default_rna_read_isoform_triage_thresholds(min_identity_fraction);
        #[derive(Default)]
        struct Accumulator {
            transcript_feature_id: usize,
            transcript_id: String,
            transcript_label: String,
            strand: String,
            aligned_read_count: usize,
            msa_eligible_read_count: usize,
            identity_sum: f64,
            query_coverage_sum: f64,
            best_alignment_score: isize,
            secondary_mapping_total: usize,
            triage_bin_counts: BTreeMap<String, usize>,
        }

        let mut accumulators = BTreeMap::<String, Accumulator>::new();
        for hit in hits {
            let Some(mapping) = hit.best_mapping.as_ref() else {
                continue;
            };
            let row = accumulators
                .entry(mapping.transcript_id.clone())
                .or_insert_with(|| Accumulator {
                    transcript_feature_id: mapping.transcript_feature_id,
                    transcript_id: mapping.transcript_id.clone(),
                    transcript_label: mapping.transcript_label.clone(),
                    strand: mapping.strand.clone(),
                    best_alignment_score: isize::MIN,
                    ..Accumulator::default()
                });
            row.aligned_read_count = row.aligned_read_count.saturating_add(1);
            if hit.msa_eligible {
                row.msa_eligible_read_count = row.msa_eligible_read_count.saturating_add(1);
            }
            row.identity_sum += mapping.identity_fraction;
            row.query_coverage_sum += mapping.query_coverage_fraction;
            row.best_alignment_score = row.best_alignment_score.max(mapping.score);
            row.secondary_mapping_total = row
                .secondary_mapping_total
                .saturating_add(hit.secondary_mappings.len());
            let triage = Self::classify_rna_read_isoform_triage_hit(hit, thresholds);
            *row.triage_bin_counts
                .entry(triage.0.as_str().to_string())
                .or_default() += 1;
        }

        let mut rows = accumulators
            .into_values()
            .map(|row| {
                let denom = row.aligned_read_count.max(1) as f64;
                let dominant_triage_bin =
                    Self::dominant_rna_read_isoform_triage_bin(&row.triage_bin_counts);
                RnaReadMappedIsoformSupportRow {
                    transcript_feature_id: row.transcript_feature_id,
                    transcript_id: row.transcript_id,
                    transcript_label: row.transcript_label,
                    strand: row.strand,
                    aligned_read_count: row.aligned_read_count,
                    msa_eligible_read_count: row.msa_eligible_read_count,
                    mean_identity_fraction: row.identity_sum / denom,
                    mean_query_coverage_fraction: row.query_coverage_sum / denom,
                    best_alignment_score: if row.best_alignment_score == isize::MIN {
                        0
                    } else {
                        row.best_alignment_score
                    },
                    secondary_mapping_total: row.secondary_mapping_total,
                    dominant_triage_bin,
                    triage_bin_counts: row.triage_bin_counts,
                }
            })
            .collect::<Vec<_>>();
        rows.sort_by(|left, right| {
            right
                .aligned_read_count
                .cmp(&left.aligned_read_count)
                .then(
                    right
                        .msa_eligible_read_count
                        .cmp(&left.msa_eligible_read_count),
                )
                .then_with(|| {
                    right
                        .mean_identity_fraction
                        .partial_cmp(&left.mean_identity_fraction)
                        .unwrap_or(Ordering::Equal)
                })
                .then_with(|| {
                    right
                        .mean_query_coverage_fraction
                        .partial_cmp(&left.mean_query_coverage_fraction)
                        .unwrap_or(Ordering::Equal)
                })
                .then(right.best_alignment_score.cmp(&left.best_alignment_score))
                .then_with(|| left.transcript_id.cmp(&right.transcript_id))
        });
        rows
    }

    fn dominant_rna_read_isoform_triage_bin(
        counts: &BTreeMap<String, usize>,
    ) -> Option<RnaReadIsoformTriageBin> {
        let mut best = None::<(RnaReadIsoformTriageBin, usize)>;
        for bin in [
            RnaReadIsoformTriageBin::KnownIsoformConfirmed,
            RnaReadIsoformTriageBin::KnownIsoformAmbiguous,
            RnaReadIsoformTriageBin::GeneSupportedNoIsoformCall,
            RnaReadIsoformTriageBin::OffTargetOrBadSeed,
        ] {
            let count = counts.get(bin.as_str()).copied().unwrap_or_default();
            if count == 0 {
                continue;
            }
            if best.is_none_or(|(_best_bin, best_count)| count > best_count) {
                best = Some((bin, count));
            }
        }
        best.map(|(bin, _count)| bin)
    }

    pub(super) fn transition_gate_passes(
        confirmed_transitions: usize,
        total_transitions: usize,
        seed_filter: &RnaReadSeedFilterConfig,
    ) -> bool {
        if total_transitions == 0 {
            return true;
        }
        let count_pass = confirmed_transitions >= seed_filter.min_confirmed_exon_transitions;
        let fraction_pass = (confirmed_transitions as f64 / total_transitions as f64)
            + f64::EPSILON
            >= seed_filter.min_transition_support_fraction;
        count_pass && fraction_pass
    }

    pub(super) fn prefer_transcript_score(
        candidate: TranscriptSupportScore<'_>,
        current: TranscriptSupportScore<'_>,
        chain_preferred_strand: Option<&str>,
    ) -> bool {
        if candidate.transition_hits != current.transition_hits {
            return candidate.transition_hits > current.transition_hits;
        }
        if candidate.exon_hits != current.exon_hits {
            return candidate.exon_hits > current.exon_hits;
        }
        if candidate.model.strand != current.model.strand
            && let Some(preferred) = chain_preferred_strand
        {
            let candidate_pref = candidate.model.strand == preferred;
            let current_pref = current.model.strand == preferred;
            if candidate_pref != current_pref {
                return candidate_pref;
            }
        }
        candidate.model.transcript_feature_id < current.model.transcript_feature_id
    }

    pub(super) fn infer_read_exon_path(
        transcript_models: &[TranscriptExonPathModel],
        supported_exons: &HashSet<usize>,
        supported_transitions: &HashSet<(usize, usize)>,
        seed_chain_transcript_id: &str,
    ) -> ReadExonPathInference {
        let chain_preferred_strand = transcript_models
            .iter()
            .find(|model| model.transcript_id == seed_chain_transcript_id)
            .map(|model| model.strand.as_str());
        let mut best: Option<TranscriptSupportScore<'_>> = None;
        let mut best_plus: Option<TranscriptSupportScore<'_>> = None;
        let mut best_minus: Option<TranscriptSupportScore<'_>> = None;
        for model in transcript_models {
            if model.exon_ordinals.is_empty() {
                continue;
            }
            let exon_hits = model
                .exon_ordinals
                .iter()
                .filter(|ordinal| supported_exons.contains(ordinal))
                .count();
            let transition_hits = model
                .transitions
                .iter()
                .filter(|pair| supported_transitions.contains(pair))
                .count();
            let candidate = TranscriptSupportScore {
                model,
                exon_hits,
                transition_hits,
            };
            let should_replace = match best {
                None => true,
                Some(current) => {
                    Self::prefer_transcript_score(candidate, current, chain_preferred_strand)
                }
            };
            if should_replace {
                best = Some(candidate);
            }

            if model.strand.trim() == "-" {
                let should_replace_minus = match best_minus {
                    None => true,
                    Some(current) => {
                        Self::prefer_transcript_score(candidate, current, chain_preferred_strand)
                    }
                };
                if should_replace_minus {
                    best_minus = Some(candidate);
                }
            } else {
                let should_replace_plus = match best_plus {
                    None => true,
                    Some(current) => {
                        Self::prefer_transcript_score(candidate, current, chain_preferred_strand)
                    }
                };
                if should_replace_plus {
                    best_plus = Some(candidate);
                }
            }
        }
        let Some(selected) = best else {
            return ReadExonPathInference {
                strand_diagnostics: RnaReadStrandAssignmentDiagnostics {
                    selected_reason: "no transcript model matched".to_string(),
                    chain_preferred_strand: chain_preferred_strand.unwrap_or("").to_string(),
                    ..RnaReadStrandAssignmentDiagnostics::default()
                },
                ..ReadExonPathInference::default()
            };
        };
        let model = selected.model;
        let confirmed_transitions = selected.transition_hits;
        if model.exon_ordinals.is_empty() {
            return ReadExonPathInference {
                strand_diagnostics: RnaReadStrandAssignmentDiagnostics {
                    selected_reason: "selected transcript had no exons".to_string(),
                    chain_preferred_strand: chain_preferred_strand.unwrap_or("").to_string(),
                    ..RnaReadStrandAssignmentDiagnostics::default()
                },
                ..ReadExonPathInference::default()
            };
        }
        let mut path = model.exon_ordinals[0].to_string();
        for (idx, pair) in model.exon_ordinals.windows(2).enumerate() {
            let edge = (pair[0], pair[1]);
            let same_transcript_local_exon = model
                .exon_local_ordinals
                .get(idx)
                .zip(model.exon_local_ordinals.get(idx + 1))
                .map(|(left, right)| *left > 0 && left == right)
                .unwrap_or(false);
            let sep = if same_transcript_local_exon {
                '_'
            } else if supported_transitions.contains(&edge) {
                ':'
            } else {
                '-'
            };
            path.push(sep);
            path.push_str(pair[1].to_string().as_str());
        }
        let local_ordinals = if model.transcript_local_ordinals.is_empty() {
            model.exon_ordinals.as_slice()
        } else {
            model.transcript_local_ordinals.as_slice()
        };
        let local_transition_edges = if model.transcript_local_transition_edges.is_empty() {
            model.transitions.as_slice()
        } else {
            model.transcript_local_transition_edges.as_slice()
        };
        let mut transcript_exon_path = local_ordinals
            .first()
            .map(|ordinal| ordinal.to_string())
            .unwrap_or_default();
        for (idx, pair) in local_ordinals.windows(2).enumerate() {
            let fallback_edge = model
                .transitions
                .get(idx)
                .copied()
                .unwrap_or((pair[0], pair[1]));
            let edge = local_transition_edges
                .get(idx)
                .copied()
                .unwrap_or(fallback_edge);
            let sep = if supported_transitions.contains(&edge) {
                ':'
            } else {
                '-'
            };
            transcript_exon_path.push(sep);
            transcript_exon_path.push_str(pair[1].to_string().as_str());
        }
        let plus_best = best_plus;
        let minus_best = best_minus;
        let opposite_best = if model.strand.trim() == "-" {
            plus_best
        } else {
            minus_best
        };
        let competing_opposite_strand = opposite_best
            .map(|row| row.transition_hits > 0 || row.exon_hits > 0)
            .unwrap_or(false);
        let ambiguous_near_tie = opposite_best
            .map(|row| {
                row.transition_hits == selected.transition_hits
                    && row.exon_hits == selected.exon_hits
                    && (row.transition_hits > 0 || row.exon_hits > 0)
            })
            .unwrap_or(false);
        let selected_reason = if let Some(opposite) = opposite_best {
            if selected.transition_hits != opposite.transition_hits {
                format!(
                    "selected higher transition support {}>{}",
                    selected.transition_hits, opposite.transition_hits
                )
            } else if selected.exon_hits != opposite.exon_hits {
                format!(
                    "selected higher exon support {}>{}",
                    selected.exon_hits, opposite.exon_hits
                )
            } else if let Some(preferred) = chain_preferred_strand {
                if model.strand == preferred && opposite.model.strand != preferred {
                    format!("tie resolved by chain-preferred strand '{}'", preferred)
                } else {
                    format!(
                        "tie resolved by transcript feature id {}<={}",
                        model.transcript_feature_id, opposite.model.transcript_feature_id
                    )
                }
            } else {
                format!(
                    "tie resolved by transcript feature id {}<={}",
                    model.transcript_feature_id, opposite.model.transcript_feature_id
                )
            }
        } else {
            format!("only strand '{}' has indexed support", model.strand)
        };
        ReadExonPathInference {
            path,
            transcript_exon_path,
            confirmed_transitions,
            total_transitions: model.transitions.len(),
            transcript_id: model.transcript_id.clone(),
            strand: model.strand.clone(),
            strand_diagnostics: RnaReadStrandAssignmentDiagnostics {
                selected_strand: model.strand.clone(),
                selected_reason,
                selected_transition_hits: selected.transition_hits,
                selected_exon_hits: selected.exon_hits,
                plus_best_transcript_id: plus_best
                    .map(|row| row.model.transcript_id.clone())
                    .unwrap_or_default(),
                plus_best_transition_hits: plus_best.map(|row| row.transition_hits).unwrap_or(0),
                plus_best_exon_hits: plus_best.map(|row| row.exon_hits).unwrap_or(0),
                minus_best_transcript_id: minus_best
                    .map(|row| row.model.transcript_id.clone())
                    .unwrap_or_default(),
                minus_best_transition_hits: minus_best.map(|row| row.transition_hits).unwrap_or(0),
                minus_best_exon_hits: minus_best.map(|row| row.exon_hits).unwrap_or(0),
                competing_opposite_strand,
                ambiguous_near_tie,
                chain_preferred_strand: chain_preferred_strand.unwrap_or("").to_string(),
            },
        }
    }

    fn align_read_to_template_dense_with_mode(
        oriented_read: &[u8],
        original_read_len: usize,
        template: &SplicingTranscriptTemplate,
        config: &RnaReadAlignConfig,
        mode: RnaReadAlignmentMode,
        query_reverse_complemented: bool,
    ) -> Option<RnaReadComputedAlignment> {
        let backend = RnaReadAlignmentBackend::DenseFallback;
        let mut aligner = bio::alignment::pairwise::Aligner::new(-5, -1, &|a: u8, b: u8| {
            if a.eq_ignore_ascii_case(&b) {
                2i32
            } else {
                -3i32
            }
        });
        let alignment = match mode {
            RnaReadAlignmentMode::Local => aligner.local(oriented_read, &template.sequence),
            RnaReadAlignmentMode::Semiglobal => {
                aligner.semiglobal(oriented_read, &template.sequence)
            }
        };
        Self::rna_computed_alignment_from_alignment(
            original_read_len,
            template,
            config,
            mode,
            query_reverse_complemented,
            backend,
            alignment,
        )
    }

    fn effective_banded_k(seed_kmer_len: usize, read_len: usize, template_len: usize) -> usize {
        let min_len = read_len.min(template_len);
        if min_len <= 2 {
            return min_len.max(1);
        }
        seed_kmer_len.clamp(3, min_len)
    }

    fn align_read_to_template_banded_with_mode(
        oriented_read: &[u8],
        original_read_len: usize,
        template: &SplicingTranscriptTemplate,
        config: &RnaReadAlignConfig,
        seed_kmer_len: usize,
        mode: RnaReadAlignmentMode,
        query_reverse_complemented: bool,
    ) -> Option<RnaReadComputedAlignment> {
        let k =
            Self::effective_banded_k(seed_kmer_len, oriented_read.len(), template.sequence.len());
        let backend = RnaReadAlignmentBackend::Banded;
        let w = config.band_width_bp.max(1);
        let mut aligner = bio::alignment::pairwise::banded::Aligner::new(
            -5,
            -1,
            |a: u8, b: u8| {
                if a.eq_ignore_ascii_case(&b) {
                    2i32
                } else {
                    -3i32
                }
            },
            k,
            w,
        );
        let alignment = match mode {
            RnaReadAlignmentMode::Local => aligner.local(oriented_read, &template.sequence),
            RnaReadAlignmentMode::Semiglobal => {
                aligner.semiglobal(oriented_read, &template.sequence)
            }
        };
        Self::rna_computed_alignment_from_alignment(
            original_read_len,
            template,
            config,
            mode,
            query_reverse_complemented,
            backend,
            alignment,
        )
    }

    fn rna_computed_alignment_from_alignment(
        original_read_len: usize,
        template: &SplicingTranscriptTemplate,
        config: &RnaReadAlignConfig,
        mode: RnaReadAlignmentMode,
        query_reverse_complemented: bool,
        backend: RnaReadAlignmentBackend,
        alignment: bio::alignment::Alignment,
    ) -> Option<RnaReadComputedAlignment> {
        if alignment.operations.is_empty() {
            return None;
        }
        let query_span = alignment.xend.saturating_sub(alignment.xstart);
        if query_span == 0 {
            return None;
        }
        if alignment.yend <= alignment.ystart {
            return None;
        }
        let mut matches = 0usize;
        let mut mismatches = 0usize;
        let mut insertions = 0usize;
        let mut deletions = 0usize;
        let mut cigar = String::new();
        let mut run_len = 0usize;
        let mut run_code = 'M';
        for op in &alignment.operations {
            let code = match op {
                bio::alignment::AlignmentOperation::Match => {
                    matches += 1;
                    Some('=')
                }
                bio::alignment::AlignmentOperation::Subst => {
                    mismatches += 1;
                    Some('X')
                }
                bio::alignment::AlignmentOperation::Ins => {
                    insertions += 1;
                    Some('I')
                }
                bio::alignment::AlignmentOperation::Del => {
                    deletions += 1;
                    Some('D')
                }
                bio::alignment::AlignmentOperation::Xclip(_) => Some('S'),
                bio::alignment::AlignmentOperation::Yclip(_) => None,
            };
            let Some(code) = code else {
                continue;
            };
            if run_len == 0 {
                run_code = code;
                run_len = 1;
            } else if run_code == code {
                run_len += 1;
            } else {
                cigar.push_str(&format!("{run_len}{run_code}"));
                run_code = code;
                run_len = 1;
            }
        }
        if run_len > 0 {
            cigar.push_str(&format!("{run_len}{run_code}"));
        }
        if cigar.is_empty() {
            cigar = "*".to_string();
        }
        let aligned_columns = matches + mismatches + insertions + deletions;
        if aligned_columns == 0 {
            return None;
        }
        let identity_fraction = matches as f64 / aligned_columns as f64;
        if identity_fraction + f64::EPSILON < config.min_identity_fraction {
            return None;
        }
        let query_coverage_fraction = if original_read_len == 0 {
            0.0
        } else {
            query_span as f64 / original_read_len as f64
        };
        let (query_start_0based, query_end_0based_exclusive) = if query_reverse_complemented {
            (
                original_read_len.saturating_sub(alignment.xend),
                original_read_len.saturating_sub(alignment.xstart),
            )
        } else {
            (alignment.xstart, alignment.xend)
        };
        let target_start_1based = template
            .genomic_positions_1based
            .get(alignment.ystart)
            .copied()
            .unwrap_or(1);
        let target_end_1based = template
            .genomic_positions_1based
            .get(alignment.yend.saturating_sub(1))
            .copied()
            .unwrap_or(target_start_1based);
        let (target_start_1based, target_end_1based) = if target_start_1based <= target_end_1based {
            (target_start_1based, target_end_1based)
        } else {
            (target_end_1based, target_start_1based)
        };
        Some(RnaReadComputedAlignment {
            mapping: RnaReadMappingHit {
                alignment_mode: mode,
                transcript_feature_id: template.transcript_feature_id,
                transcript_id: template.transcript_id.clone(),
                transcript_label: template.transcript_label.clone(),
                strand: template.strand.clone(),
                query_start_0based,
                query_end_0based_exclusive,
                query_reverse_complemented,
                target_start_1based,
                target_end_1based,
                target_start_offset_0based: alignment.ystart,
                target_end_offset_0based_exclusive: alignment.yend,
                matches,
                mismatches,
                score: alignment.score as isize,
                identity_fraction,
                query_coverage_fraction,
            },
            backend,
            alignment,
            aligned_columns,
            insertions,
            deletions,
            cigar,
        })
    }

    fn align_read_to_template_candidates(
        read: &[u8],
        template: &SplicingTranscriptTemplate,
        config: &RnaReadAlignConfig,
        seed_kmer_len: usize,
    ) -> Vec<RnaReadComputedAlignment> {
        let original_read_len = read.len();
        let reverse_complement_read = Self::reverse_complement_bytes(read);
        let orientations = [(read, false), (reverse_complement_read.as_slice(), true)];
        let mut candidates = Vec::<RnaReadComputedAlignment>::new();
        for (oriented_read, query_reverse_complemented) in orientations {
            for mode in [
                RnaReadAlignmentMode::Semiglobal,
                RnaReadAlignmentMode::Local,
            ] {
                let candidate = Self::align_read_to_template_banded_with_mode(
                    oriented_read,
                    original_read_len,
                    template,
                    config,
                    seed_kmer_len,
                    mode,
                    query_reverse_complemented,
                )
                .or_else(|| {
                    Self::align_read_to_template_dense_with_mode(
                        oriented_read,
                        original_read_len,
                        template,
                        config,
                        mode,
                        query_reverse_complemented,
                    )
                });
                if let Some(candidate) = candidate {
                    candidates.push(candidate);
                }
            }
        }
        candidates
    }

    pub(super) fn align_read_to_template(
        read: &[u8],
        template: &SplicingTranscriptTemplate,
        config: &RnaReadAlignConfig,
        seed_kmer_len: usize,
    ) -> Option<RnaReadMappingHit> {
        if read.is_empty() || template.sequence.is_empty() {
            return None;
        }
        Self::align_read_to_template_candidates(read, template, config, seed_kmer_len)
            .into_iter()
            .max_by(|left, right| Self::compare_mapping_quality(&left.mapping, &right.mapping))
            .map(|candidate| candidate.mapping)
    }

    fn compare_mapping_quality(left: &RnaReadMappingHit, right: &RnaReadMappingHit) -> Ordering {
        left.query_coverage_fraction
            .partial_cmp(&right.query_coverage_fraction)
            .unwrap_or(Ordering::Equal)
            .then_with(|| {
                left.identity_fraction
                    .partial_cmp(&right.identity_fraction)
                    .unwrap_or(Ordering::Equal)
            })
            .then(left.matches.cmp(&right.matches))
            .then(right.mismatches.cmp(&left.mismatches))
            .then(left.score.cmp(&right.score))
            .then_with(|| match (left.alignment_mode, right.alignment_mode) {
                (RnaReadAlignmentMode::Semiglobal, RnaReadAlignmentMode::Local) => {
                    Ordering::Greater
                }
                (RnaReadAlignmentMode::Local, RnaReadAlignmentMode::Semiglobal) => Ordering::Less,
                _ => Ordering::Equal,
            })
            .then_with(|| {
                match (
                    left.query_reverse_complemented,
                    right.query_reverse_complemented,
                ) {
                    (false, true) => Ordering::Greater,
                    (true, false) => Ordering::Less,
                    _ => Ordering::Equal,
                }
            })
            .then(left.transcript_feature_id.cmp(&right.transcript_feature_id))
            .then(left.target_start_1based.cmp(&right.target_start_1based))
    }

    fn format_rna_read_alignment_strings(
        query: &[u8],
        template: &[u8],
        alignment: &bio::alignment::Alignment,
    ) -> (String, String, String, usize, usize) {
        let mut query_pos = 0usize;
        let mut template_pos = 0usize;
        let mut aligned_query = String::new();
        let mut aligned_midline = String::new();
        let mut aligned_target = String::new();
        let mut insertions = 0usize;
        let mut deletions = 0usize;
        for op in &alignment.operations {
            match *op {
                bio::alignment::AlignmentOperation::Match => {
                    let query_base = query
                        .get(query_pos)
                        .copied()
                        .unwrap_or(b'N')
                        .to_ascii_uppercase();
                    let target_base = template
                        .get(template_pos)
                        .copied()
                        .unwrap_or(b'N')
                        .to_ascii_uppercase();
                    aligned_query.push(char::from(query_base));
                    aligned_target.push(char::from(target_base));
                    aligned_midline.push('|');
                    query_pos = query_pos.saturating_add(1);
                    template_pos = template_pos.saturating_add(1);
                }
                bio::alignment::AlignmentOperation::Subst => {
                    let query_base = query
                        .get(query_pos)
                        .copied()
                        .unwrap_or(b'N')
                        .to_ascii_uppercase();
                    let target_base = template
                        .get(template_pos)
                        .copied()
                        .unwrap_or(b'N')
                        .to_ascii_uppercase();
                    aligned_query.push(char::from(query_base));
                    aligned_target.push(char::from(target_base));
                    aligned_midline.push('.');
                    query_pos = query_pos.saturating_add(1);
                    template_pos = template_pos.saturating_add(1);
                }
                bio::alignment::AlignmentOperation::Del => {
                    let target_base = template
                        .get(template_pos)
                        .copied()
                        .unwrap_or(b'N')
                        .to_ascii_uppercase();
                    aligned_query.push('-');
                    aligned_target.push(char::from(target_base));
                    aligned_midline.push(' ');
                    deletions = deletions.saturating_add(1);
                    template_pos = template_pos.saturating_add(1);
                }
                bio::alignment::AlignmentOperation::Ins => {
                    let query_base = query
                        .get(query_pos)
                        .copied()
                        .unwrap_or(b'N')
                        .to_ascii_uppercase();
                    aligned_query.push(char::from(query_base));
                    aligned_target.push('-');
                    aligned_midline.push(' ');
                    insertions = insertions.saturating_add(1);
                    query_pos = query_pos.saturating_add(1);
                }
                bio::alignment::AlignmentOperation::Xclip(len) => {
                    query_pos = query_pos.saturating_add(len);
                }
                bio::alignment::AlignmentOperation::Yclip(len) => {
                    template_pos = template_pos.saturating_add(len);
                }
            }
        }
        (
            aligned_query,
            aligned_midline,
            aligned_target,
            insertions,
            deletions,
        )
    }

    fn build_alignment_display_from_computed(
        query: &[u8],
        template: &SplicingTranscriptTemplate,
        computed: &RnaReadComputedAlignment,
    ) -> RnaReadAlignmentDisplay {
        let (aligned_query, aligned_midline, aligned_target, _insertions, _deletions) =
            Self::format_rna_read_alignment_strings(query, &template.sequence, &computed.alignment);
        RnaReadAlignmentDisplay {
            transcript_feature_id: computed.mapping.transcript_feature_id,
            transcript_id: computed.mapping.transcript_id.clone(),
            transcript_label: computed.mapping.transcript_label.clone(),
            strand: computed.mapping.strand.clone(),
            alignment_mode: computed.mapping.alignment_mode,
            query_reverse_complemented: computed.mapping.query_reverse_complemented,
            query_start_0based: computed.mapping.query_start_0based,
            query_end_0based_exclusive: computed.mapping.query_end_0based_exclusive,
            target_start_1based: computed.mapping.target_start_1based,
            target_end_1based: computed.mapping.target_end_1based,
            target_start_offset_0based: computed.mapping.target_start_offset_0based,
            target_end_offset_0based_exclusive: computed.mapping.target_end_offset_0based_exclusive,
            target_length_bp: template.sequence.len(),
            score: computed.mapping.score,
            identity_fraction: computed.mapping.identity_fraction,
            query_coverage_fraction: computed.mapping.query_coverage_fraction,
            target_coverage_fraction: if template.sequence.is_empty() {
                0.0
            } else {
                computed
                    .mapping
                    .target_end_offset_0based_exclusive
                    .saturating_sub(computed.mapping.target_start_offset_0based)
                    as f64
                    / template.sequence.len() as f64
            },
            matches: computed.mapping.matches,
            mismatches: computed.mapping.mismatches,
            insertions: computed.insertions,
            deletions: computed.deletions,
            aligned_columns: computed.aligned_columns,
            aligned_query,
            aligned_midline,
            aligned_target,
        }
    }

    fn collect_rna_read_report_transcript_lanes(
        &self,
        dna: &DNAsequence,
        report: &RnaReadInterpretationReport,
    ) -> Result<(SplicingExpertView, Vec<SplicingTranscriptLane>), EngineError> {
        let splicing =
            self.build_splicing_expert_view(&report.seq_id, report.seed_feature_id, report.scope)?;
        let mut transcript_lanes = splicing.transcripts.clone();
        if matches!(report.origin_mode, RnaReadOriginMode::MultiGeneSparse) {
            let existing_feature_ids = transcript_lanes
                .iter()
                .map(|lane| lane.transcript_feature_id)
                .collect::<HashSet<_>>();
            let (extra_lanes, _matched_genes, _missing_genes) =
                Self::collect_sparse_target_transcript_lanes(
                    dna,
                    report.seed_feature_id,
                    report.scope,
                    splicing.strand.as_str(),
                    &report.target_gene_ids,
                    &existing_feature_ids,
                )?;
            if !extra_lanes.is_empty() {
                transcript_lanes.extend(extra_lanes);
                transcript_lanes.sort_by(|left, right| {
                    left.transcript_id
                        .cmp(&right.transcript_id)
                        .then(left.transcript_feature_id.cmp(&right.transcript_feature_id))
                });
            }
        }
        Ok((splicing, transcript_lanes))
    }

    fn build_rna_read_alignment_display_for_hit(
        report: &RnaReadInterpretationReport,
        hit: &RnaReadInterpretationHit,
        mapping: &RnaReadMappingHit,
        dna: &DNAsequence,
        transcript_lanes: &[SplicingTranscriptLane],
    ) -> Result<RnaReadAlignmentDisplay, EngineError> {
        let template_lane = transcript_lanes
            .iter()
            .find(|lane| lane.transcript_feature_id == mapping.transcript_feature_id)
            .ok_or_else(|| EngineError {
                code: ErrorCode::NotFound,
                message: format!(
                    "Transcript feature {} for RNA-read alignment detail is no longer available",
                    mapping.transcript_feature_id
                ),

                cause_chain: vec![],
            })?;
        let template =
            Self::make_transcript_template(dna, template_lane, report.seed_filter.kmer_len);
        if template.sequence.is_empty() {
            return Err(EngineError {
                code: ErrorCode::NotFound,
                message: format!(
                    "Transcript template '{}' is empty for RNA-read alignment detail",
                    mapping.transcript_id
                ),

                cause_chain: vec![],
            });
        }
        let normalized_read = hit
            .sequence
            .as_bytes()
            .iter()
            .map(|base| Self::normalize_nucleotide_base(*base))
            .collect::<Vec<_>>();
        let oriented_query = if mapping.query_reverse_complemented {
            Self::reverse_complement_bytes(&normalized_read)
        } else {
            normalized_read.clone()
        };
        let computed = Self::align_read_to_template_candidates(
            &normalized_read,
            &template,
            &report.align_config,
            report.seed_filter.kmer_len,
        )
        .into_iter()
        .find(|candidate| {
            candidate.mapping.alignment_mode == mapping.alignment_mode
                && candidate.mapping.query_reverse_complemented
                    == mapping.query_reverse_complemented
        })
        .ok_or_else(|| EngineError {
            code: ErrorCode::Internal,
            message: format!(
                "Could not reconstruct RNA-read alignment detail for record_index {}",
                hit.record_index
            ),

            cause_chain: vec![],
        })?;
        Ok(Self::build_alignment_display_from_computed(
            &oriented_query,
            &template,
            &computed,
        ))
    }

    pub fn build_rna_read_alignment_display(
        &self,
        report_id: &str,
        record_index: usize,
    ) -> Result<RnaReadAlignmentDisplay, EngineError> {
        let report = self.get_rna_read_report(report_id)?;
        let hit = report
            .hits
            .iter()
            .find(|hit| hit.record_index == record_index)
            .ok_or_else(|| EngineError {
                code: ErrorCode::NotFound,
                message: format!(
                    "RNA-read report '{}' does not contain record_index {}",
                    report.report_id, record_index
                ),

                cause_chain: vec![],
            })?;
        let mapping = hit.best_mapping.as_ref().ok_or_else(|| EngineError {
            code: ErrorCode::NotFound,
            message: format!(
                "RNA-read report '{}' record_index {} has no best_mapping",
                report.report_id, record_index
            ),

            cause_chain: vec![],
        })?;
        let dna = self
            .state
            .sequences
            .get(&report.seq_id)
            .ok_or_else(|| EngineError {
                code: ErrorCode::NotFound,
                message: format!("Sequence '{}' not found", report.seq_id),

                cause_chain: vec![],
            })?;
        let (_splicing, transcript_lanes) =
            self.collect_rna_read_report_transcript_lanes(dna, &report)?;
        Self::build_rna_read_alignment_display_for_hit(
            &report,
            hit,
            mapping,
            dna,
            &transcript_lanes,
        )
    }

    pub fn build_rna_read_alignment_displays(
        &self,
        report_id: &str,
        record_indices: &[usize],
    ) -> Result<
        (
            Vec<RnaReadAlignmentDisplayBatchEntry>,
            Vec<RnaReadAlignmentDisplayBatchSkippedRecord>,
        ),
        EngineError,
    > {
        let report = self.get_rna_read_report(report_id)?;
        let dna = self
            .state
            .sequences
            .get(&report.seq_id)
            .ok_or_else(|| EngineError {
                code: ErrorCode::NotFound,
                message: format!("Sequence '{}' not found", report.seq_id),

                cause_chain: vec![],
            })?;
        let (_splicing, transcript_lanes) =
            self.collect_rna_read_report_transcript_lanes(dna, &report)?;
        let hits_by_record_index = report
            .hits
            .iter()
            .map(|hit| (hit.record_index, hit))
            .collect::<HashMap<_, _>>();
        let mut entries = Vec::<RnaReadAlignmentDisplayBatchEntry>::new();
        let mut skipped_records = Vec::<RnaReadAlignmentDisplayBatchSkippedRecord>::new();

        for record_index in record_indices {
            let hit = hits_by_record_index
                .get(record_index)
                .copied()
                .ok_or_else(|| EngineError {
                    code: ErrorCode::NotFound,
                    message: format!(
                        "RNA-read report '{}' does not contain record_index {}",
                        report.report_id, record_index
                    ),

                    cause_chain: vec![],
                })?;
            let Some(mapping) = hit.best_mapping.as_ref() else {
                skipped_records.push(RnaReadAlignmentDisplayBatchSkippedRecord {
                    record_index: *record_index,
                    header_id: hit.header_id.clone(),
                    reason: "no_best_mapping".to_string(),
                });
                continue;
            };
            let alignment = Self::build_rna_read_alignment_display_for_hit(
                &report,
                hit,
                mapping,
                dna,
                &transcript_lanes,
            )?;
            entries.push(RnaReadAlignmentDisplayBatchEntry {
                record_index: *record_index,
                header_id: hit.header_id.clone(),
                alignment,
            });
        }

        Ok((entries, skipped_records))
    }

    pub(super) fn align_read_to_templates(
        read: &[u8],
        templates: &[SplicingTranscriptTemplate],
        config: &RnaReadAlignConfig,
        seed_kmer_len: usize,
    ) -> (Option<RnaReadMappingHit>, Vec<RnaReadMappingHit>) {
        let mut mappings = templates
            .iter()
            .filter_map(|template| {
                Self::align_read_to_template(read, template, config, seed_kmer_len)
            })
            .collect::<Vec<_>>();
        mappings.sort_by(|left, right| {
            right
                .score
                .cmp(&left.score)
                .then_with(|| {
                    right
                        .identity_fraction
                        .partial_cmp(&left.identity_fraction)
                        .unwrap_or(Ordering::Equal)
                })
                .then_with(|| {
                    right
                        .query_coverage_fraction
                        .partial_cmp(&left.query_coverage_fraction)
                        .unwrap_or(Ordering::Equal)
                })
                .then(left.transcript_feature_id.cmp(&right.transcript_feature_id))
                .then(left.strand.cmp(&right.strand))
                .then(left.target_start_1based.cmp(&right.target_start_1based))
        });
        if mappings.is_empty() {
            return (None, vec![]);
        }
        let best = mappings.first().cloned();
        let secondary = mappings
            .into_iter()
            .skip(1)
            .take(config.max_secondary_mappings)
            .collect::<Vec<_>>();
        (best, secondary)
    }

    #[allow(dead_code)]
    pub(super) fn compute_rna_read_support_frequencies(
        hits: &[RnaReadInterpretationHit],
        splicing: &SplicingExpertView,
    ) -> (
        Vec<RnaReadExonSupportFrequency>,
        Vec<RnaReadJunctionSupportFrequency>,
    ) {
        let mut exon_counts = vec![0usize; splicing.unique_exons.len()];
        let mut junction_counts = vec![0usize; splicing.junctions.len()];
        let mut aligned_reads = 0usize;
        for hit in hits {
            let Some(mapping) = &hit.best_mapping else {
                continue;
            };
            aligned_reads = aligned_reads.saturating_add(1);
            Self::accumulate_support_counts_for_mapping(
                mapping,
                splicing,
                &mut exon_counts,
                &mut junction_counts,
            );
        }
        Self::build_rna_read_support_frequencies_from_counts(
            splicing,
            &exon_counts,
            &junction_counts,
            aligned_reads,
        )
    }

    pub(super) fn push_rna_read_report_result_message(
        &mut self,
        report: RnaReadInterpretationReport,
        result: &mut OpResult,
    ) -> Result<(), EngineError> {
        let origin_summary = if report.origin_class_counts.is_empty() {
            "origin_classes=none".to_string()
        } else {
            let parts = report
                .origin_class_counts
                .iter()
                .map(|(class, count)| format!("{class}:{count}"))
                .collect::<Vec<_>>();
            format!("origin_classes={}", parts.join(","))
        };
        let replaced = self
            .read_rna_read_report_store()
            .reports
            .contains_key(report.report_id.as_str());
        self.upsert_rna_read_report(report.clone())?;
        result.messages.push(format!(
            "{} RNA-read report '{}' (profile={}, origin_mode={}, report_mode={}, targets={}, reads={}, retained_hits={}, seed_passed={}, aligned={}, msa_eligible(retained)={}, {})",
            if replaced { "Updated" } else { "Created" },
            report.report_id,
            report.profile.as_str(),
            report.origin_mode.as_str(),
            report.report_mode.as_str(),
            report.target_gene_ids.len(),
            report.read_count_total,
            report.hits.len(),
            report.read_count_seed_passed,
            report.read_count_aligned,
            report.retained_count_msa_eligible,
            origin_summary
        ));
        Ok(())
    }

    pub fn compute_rna_read_report_with_progress(
        &self,
        seq_id: &str,
        seed_feature_id: usize,
        profile: RnaReadInterpretationProfile,
        input_path: &str,
        input_format: RnaReadInputFormat,
        scope: SplicingScopePreset,
        origin_mode: RnaReadOriginMode,
        target_gene_ids: &[String],
        roi_seed_capture_enabled: bool,
        seed_filter: &RnaReadSeedFilterConfig,
        align_config: &RnaReadAlignConfig,
        report_id: Option<&str>,
        on_progress: &mut dyn FnMut(OperationProgress) -> bool,
    ) -> Result<RnaReadInterpretationReport, EngineError> {
        let mut keep_running = || true;
        self.compute_rna_read_report_with_progress_and_cancel(
            seq_id,
            seed_feature_id,
            profile,
            input_path,
            input_format,
            scope,
            origin_mode,
            target_gene_ids,
            roi_seed_capture_enabled,
            seed_filter,
            align_config,
            report_id,
            on_progress,
            &mut keep_running,
        )
    }

    pub fn compute_rna_read_report_with_progress_and_cancel(
        &self,
        seq_id: &str,
        seed_feature_id: usize,
        profile: RnaReadInterpretationProfile,
        input_path: &str,
        input_format: RnaReadInputFormat,
        scope: SplicingScopePreset,
        origin_mode: RnaReadOriginMode,
        target_gene_ids: &[String],
        roi_seed_capture_enabled: bool,
        seed_filter: &RnaReadSeedFilterConfig,
        align_config: &RnaReadAlignConfig,
        report_id: Option<&str>,
        on_progress: &mut dyn FnMut(OperationProgress) -> bool,
        should_continue: &mut dyn FnMut() -> bool,
    ) -> Result<RnaReadInterpretationReport, EngineError> {
        self.interpret_rna_reads_report_with_progress(
            seq_id,
            seed_feature_id,
            profile,
            input_path,
            input_format,
            scope,
            origin_mode,
            target_gene_ids,
            roi_seed_capture_enabled,
            seed_filter,
            align_config,
            report_id,
            &RnaReadInterpretOptions::default(),
            on_progress,
            should_continue,
        )
    }

    pub fn compute_rna_read_report_with_runtime_options_and_progress_and_cancel(
        &self,
        seq_id: &str,
        seed_feature_id: usize,
        profile: RnaReadInterpretationProfile,
        input_path: &str,
        input_format: RnaReadInputFormat,
        scope: SplicingScopePreset,
        origin_mode: RnaReadOriginMode,
        target_gene_ids: &[String],
        roi_seed_capture_enabled: bool,
        seed_filter: &RnaReadSeedFilterConfig,
        align_config: &RnaReadAlignConfig,
        report_id: Option<&str>,
        report_mode: RnaReadReportMode,
        checkpoint_path: Option<&str>,
        checkpoint_every_reads: usize,
        resume_from_checkpoint: bool,
        on_progress: &mut dyn FnMut(OperationProgress) -> bool,
        should_continue: &mut dyn FnMut() -> bool,
    ) -> Result<RnaReadInterpretationReport, EngineError> {
        let options = RnaReadInterpretOptions {
            report_mode,
            checkpoint_path: checkpoint_path.map(|raw| raw.to_string()),
            checkpoint_every_reads,
            resume_from_checkpoint,
        };
        self.compute_rna_read_report_with_options_and_progress_and_cancel(
            seq_id,
            seed_feature_id,
            profile,
            input_path,
            input_format,
            scope,
            origin_mode,
            target_gene_ids,
            roi_seed_capture_enabled,
            seed_filter,
            align_config,
            report_id,
            &options,
            on_progress,
            should_continue,
        )
    }

    pub fn align_rna_read_report_with_progress(
        &self,
        report_id: &str,
        selection: RnaReadHitSelection,
        align_config_override: Option<RnaReadAlignConfig>,
        selected_record_indices: &[usize],
        on_progress: &mut dyn FnMut(OperationProgress) -> bool,
    ) -> Result<RnaReadInterpretationReport, EngineError> {
        let mut keep_running = || true;
        self.align_rna_read_report_with_progress_and_cancel(
            report_id,
            selection,
            align_config_override,
            selected_record_indices,
            on_progress,
            &mut keep_running,
        )
    }

    pub fn align_rna_read_report_with_progress_and_cancel(
        &self,
        report_id: &str,
        selection: RnaReadHitSelection,
        align_config_override: Option<RnaReadAlignConfig>,
        selected_record_indices: &[usize],
        on_progress: &mut dyn FnMut(OperationProgress) -> bool,
        should_continue: &mut dyn FnMut() -> bool,
    ) -> Result<RnaReadInterpretationReport, EngineError> {
        let mut report = self.get_rna_read_report(report_id)?;
        if !should_continue() {
            return Err(EngineError {
                code: ErrorCode::Internal,
                message: "RNA-read alignment phase cancelled before start".to_string(),

                cause_chain: vec![],
            });
        }
        let align_config = align_config_override.unwrap_or_else(|| report.align_config.clone());
        if align_config.band_width_bp == 0 {
            return Err(EngineError {
                code: ErrorCode::InvalidInput,
                message: "align_band_width_bp must be > 0".to_string(),

                cause_chain: vec![],
            });
        }
        if !(0.0..=1.0).contains(&align_config.min_identity_fraction) {
            return Err(EngineError {
                code: ErrorCode::InvalidInput,
                message: "align_min_identity_fraction must be within 0.0..=1.0".to_string(),

                cause_chain: vec![],
            });
        }
        let dna = self
            .state
            .sequences
            .get(&report.seq_id)
            .ok_or_else(|| EngineError {
                code: ErrorCode::NotFound,
                message: format!("Sequence '{}' not found", report.seq_id),

                cause_chain: vec![],
            })?;
        let (splicing, transcript_lanes) =
            self.collect_rna_read_report_transcript_lanes(dna, &report)?;
        let templates = transcript_lanes
            .iter()
            .map(|lane| Self::make_transcript_template(dna, lane, report.seed_filter.kmer_len))
            .filter(|template| !template.sequence.is_empty())
            .collect::<Vec<_>>();
        if templates.is_empty() {
            return Err(EngineError {
                code: ErrorCode::NotFound,
                message: format!(
                    "No transcript templates available for splicing scope '{}' on '{}'",
                    report.scope.as_str(),
                    report.seq_id
                ),

                cause_chain: vec![],
            });
        }
        let transcript_template_lengths = templates
            .iter()
            .map(|template| {
                (
                    template.transcript_id.clone(),
                    template.sequence.len().max(1),
                )
            })
            .collect::<HashMap<_, _>>();
        let mut seed_index: HashSet<u32> = HashSet::new();
        for template in &templates {
            seed_index.extend(template.kmer_positions.keys().copied());
        }
        if seed_index.is_empty() {
            return Err(EngineError {
                code: ErrorCode::NotFound,
                message: "No directional k-mer seeds could be generated from transcript templates"
                    .to_string(),

                cause_chain: vec![],
            });
        }
        let seed_catalog_rows =
            Self::collect_rna_seed_hash_catalog_rows(&templates, report.seed_filter.kmer_len);
        let mut seed_occurrence_counts = HashMap::<u32, usize>::new();
        for row in &seed_catalog_rows {
            *seed_occurrence_counts.entry(row.seed_bits).or_insert(0) += 1;
        }
        let seed_support_partition =
            Self::collect_seed_support_exonic_part_partition(&transcript_lanes);
        let seed_support_exons = seed_support_partition
            .iter()
            .map(RnaReadExonicPartPartitionBin::summary)
            .collect::<Vec<_>>();
        if report.exonic_part_bins.is_empty() {
            report.exonic_part_bins = Self::build_rna_read_exonic_part_bins(
                dna,
                &report.seq_id,
                &transcript_lanes,
                &report.target_gene_ids,
                &splicing.group_label,
                &seed_support_partition,
            );
        }
        let (
            seed_to_exons,
            seed_to_transitions,
            transcript_exon_models,
            mut transition_support_rows,
        ) = Self::build_seed_support_indexes(
            &seed_support_exons,
            &templates,
            report.seed_filter.kmer_len,
        );
        let transcript_models_by_id = transcript_exon_models
            .iter()
            .map(|model| (model.transcript_id.clone(), model.clone()))
            .collect::<HashMap<_, _>>();
        let transition_row_index = transition_support_rows
            .iter()
            .enumerate()
            .map(|(idx, row)| ((row.from_exon_ordinal, row.to_exon_ordinal), idx))
            .collect::<HashMap<_, _>>();
        let seed_template_positions = Self::build_seed_template_position_index(&templates);
        let mut bins = Self::build_rna_read_seed_histogram_bins(dna.len());
        let histogram_index =
            Self::build_rna_read_seed_histogram_index(&templates, dna.len(), &bins);
        let explicit_record_filter = selected_record_indices
            .iter()
            .copied()
            .collect::<HashSet<_>>();
        let (selected_indices, selection_fallback_warning) =
            Self::collect_rna_read_alignment_phase_selected_indices(
                &report,
                selection,
                &explicit_record_filter,
            );
        let selected_total = selected_indices.len();
        let mut cumulative_read_bases_processed = 0u64;
        let mut processed_read_length_counts = vec![0u64; 1];
        let mut read_length_counts_all = if report.read_length_counts_all.is_empty() {
            Self::collect_read_length_counts_for_hits(&report.hits, |_| true)
        } else {
            report.read_length_counts_all.clone()
        };
        let mut read_length_counts_seed_passed = if report.read_length_counts_seed_passed.is_empty()
        {
            Self::collect_read_length_counts_for_hits(&report.hits, |hit| hit.passed_seed_filter)
        } else {
            report.read_length_counts_seed_passed.clone()
        };
        Self::ensure_read_length_counts_initialized(&mut read_length_counts_all);
        Self::ensure_read_length_counts_initialized(&mut read_length_counts_seed_passed);
        let mut cumulative_tested_kmers = 0usize;
        let mut cumulative_matched_kmers = 0usize;
        let mut cumulative_seed_compute_ms = 0.0f64;
        let mut cumulative_align_compute_ms = 0.0f64;
        let mut cumulative_normalize_compute_ms = 0.0f64;
        let mut cumulative_inference_compute_ms = 0.0f64;
        let mut cumulative_progress_emit_ms = 0.0f64;
        let mut reads_processed = 0usize;
        let mut seed_passed = 0usize;
        let mut aligned = 0usize;
        let mut support_aligned_reads = 0usize;
        let mut support_exon_counts = vec![0usize; splicing.unique_exons.len()];
        let mut support_junction_counts = vec![0usize; splicing.junctions.len()];
        let mut reads_with_transition_support = 0usize;
        let mut transition_confirmations = 0usize;
        let mut isoform_support_accumulators =
            Self::build_isoform_support_accumulators(&transcript_exon_models);
        let junction_crossing_seed_bits_indexed = seed_to_transitions.len();
        let mut progress_top_hits = Self::retained_rna_read_preview_heap_from_rows(&report.hits);
        if !on_progress(OperationProgress::RnaReadInterpret(
            RnaReadInterpretProgress {
                seq_id: report.seq_id.clone(),
                reads_processed: 0,
                reads_total: selected_total,
                read_bases_processed: 0,
                mean_read_length_bp: 0.0,
                median_read_length_bp: 0,
                p95_read_length_bp: 0,
                input_bytes_processed: 0,
                input_bytes_total: 0,
                seed_passed: 0,
                aligned: 0,
                tested_kmers: 0,
                matched_kmers: 0,
                seed_compute_ms: 0.0,
                align_compute_ms: 0.0,
                io_read_ms: 0.0,
                fasta_parse_ms: 0.0,
                normalize_compute_ms: 0.0,
                inference_compute_ms: 0.0,
                progress_emit_ms: 0.0,
                update_every_reads: RNA_READ_ALIGNMENT_PROGRESS_UPDATE_EVERY_READS,
                done: false,
                bins: bins.clone(),
                score_density_bins: report.score_density_bins.clone(),
                seed_pass_score_density_bins: report.seed_pass_score_density_bins.clone(),
                top_hits_preview: Self::collect_rna_read_top_hit_previews(&progress_top_hits),
                transition_support_rows: transition_support_rows.clone(),
                isoform_support_rows: Self::collect_isoform_support_rows(
                    &isoform_support_accumulators,
                ),
                mapped_exon_support_frequencies: vec![],
                mapped_junction_support_frequencies: vec![],
                mapped_isoform_support_rows: vec![],
                reads_with_transition_support,
                transition_confirmations,
                junction_crossing_seed_bits_indexed,
                origin_class_counts: BTreeMap::new(),
            },
        )) {
            return Err(EngineError {
                code: ErrorCode::Internal,
                message: "RNA-read alignment phase cancelled during progress reporting".to_string(),

                cause_chain: vec![],
            });
        }
        let mut last_progress_emit_at = Instant::now();
        for idx in selected_indices {
            if !should_continue() {
                return Err(EngineError {
                    code: ErrorCode::Internal,
                    message: "RNA-read alignment phase cancelled during processing".to_string(),

                    cause_chain: vec![],
                });
            }
            let Some(hit) = report.hits.get_mut(idx) else {
                continue;
            };
            let normalize_started = Instant::now();
            let normalized_sequence = hit
                .sequence
                .as_bytes()
                .iter()
                .map(|base| Self::normalize_nucleotide_base(*base))
                .collect::<Vec<_>>();
            cumulative_normalize_compute_ms += normalize_started.elapsed().as_secs_f64() * 1000.0;
            cumulative_read_bases_processed =
                cumulative_read_bases_processed.saturating_add(normalized_sequence.len() as u64);
            Self::update_read_length_counts(
                &mut processed_read_length_counts,
                normalized_sequence.len(),
            );
            let seed_started = Instant::now();
            let windows = Self::full_read_hash_windows(normalized_sequence.len());
            let mut tested_kmers = 0usize;
            let mut matched_kmers = 0usize;
            let mut matched_seed_bits = HashSet::<u32>::new();
            let mut matched_seed_observations = Vec::<SeedMatchObservation>::new();
            for (start, end) in windows {
                let (tested, matched, matched_bits, matched_observations) =
                    Self::count_seed_hits_in_window_with_histogram(
                        &normalized_sequence[start..end],
                        start,
                        report.seed_filter.kmer_len,
                        report.seed_filter.seed_stride_bp,
                        &seed_index,
                        &histogram_index,
                        &mut bins,
                        &seed_occurrence_counts,
                    );
                tested_kmers = tested_kmers.saturating_add(tested);
                matched_kmers = matched_kmers.saturating_add(matched);
                matched_seed_bits.extend(matched_bits);
                matched_seed_observations.extend(matched_observations);
            }
            cumulative_seed_compute_ms += seed_started.elapsed().as_secs_f64() * 1000.0;
            cumulative_tested_kmers = cumulative_tested_kmers.saturating_add(tested_kmers);
            cumulative_matched_kmers = cumulative_matched_kmers.saturating_add(matched_kmers);
            let weighted_matched_kmers = Self::weighted_seed_support_from_occurrences(
                &matched_seed_bits,
                &seed_occurrence_counts,
            );
            let weighted_seed_hit_fraction = if tested_kmers == 0 {
                0.0
            } else {
                weighted_matched_kmers / tested_kmers as f64
            };
            let inference_started = Instant::now();
            let (read_supported_exons, read_supported_transitions) =
                Self::build_read_seed_support_sets(
                    &matched_seed_bits,
                    &seed_to_exons,
                    &seed_to_transitions,
                );
            let spacing_metrics = Self::compute_seed_chain_spacing_metrics(
                &matched_seed_observations,
                &seed_template_positions,
                &templates,
            );
            let (seed_hit_fraction, perfect_seed_match, _raw_seed_pass) = Self::seed_hit_metrics(
                tested_kmers,
                matched_kmers,
                report.seed_filter.min_seed_hit_fraction,
            );
            let path_inference = Self::infer_read_exon_path(
                &transcript_exon_models,
                &read_supported_exons,
                &read_supported_transitions,
                &spacing_metrics.transcript_id,
            );
            let passed_seed_filter = Self::seed_filter_passes(
                seed_hit_fraction,
                weighted_seed_hit_fraction,
                tested_kmers,
                matched_seed_bits.len(),
                spacing_metrics.support_fraction,
                spacing_metrics.median_transcript_gap,
                spacing_metrics.transcript_gap_count,
                path_inference.confirmed_transitions,
                path_inference.total_transitions,
                &report.seed_filter,
            );
            let target_feature_strand = splicing.strand.as_str();
            let origin_classification = Self::classify_rna_read_origin(
                seed_hit_fraction,
                weighted_seed_hit_fraction,
                passed_seed_filter,
                &spacing_metrics,
                &path_inference,
                target_feature_strand,
                &report.seed_filter,
            );
            let origin_candidates = Self::build_rna_read_origin_candidates(
                &path_inference,
                &spacing_metrics,
                &transcript_models_by_id,
            );
            if passed_seed_filter && !read_supported_transitions.is_empty() {
                reads_with_transition_support = reads_with_transition_support.saturating_add(1);
                transition_confirmations =
                    transition_confirmations.saturating_add(read_supported_transitions.len());
                for transition in &read_supported_transitions {
                    let Some(row_idx) = transition_row_index.get(transition).copied() else {
                        continue;
                    };
                    if let Some(row) = transition_support_rows.get_mut(row_idx) {
                        row.support_read_count = row.support_read_count.saturating_add(1);
                    }
                }
            }
            if !path_inference.transcript_id.is_empty() {
                Self::update_isoform_support_accumulator(
                    &mut isoform_support_accumulators,
                    &path_inference.transcript_id,
                    &path_inference.strand,
                    passed_seed_filter,
                    spacing_metrics.median_transcript_gap,
                    path_inference.confirmed_transitions,
                    path_inference.total_transitions,
                    seed_hit_fraction,
                    weighted_seed_hit_fraction,
                    &path_inference.strand_diagnostics.chain_preferred_strand,
                    path_inference.strand_diagnostics.competing_opposite_strand,
                    path_inference.strand_diagnostics.ambiguous_near_tie,
                    &read_supported_transitions,
                    &transcript_models_by_id,
                );
            }
            cumulative_inference_compute_ms += inference_started.elapsed().as_secs_f64() * 1000.0;
            let align_started = Instant::now();
            let (best_mapping, secondary_mappings) = Self::align_read_to_templates(
                &normalized_sequence,
                &templates,
                &align_config,
                report.seed_filter.kmer_len,
            );
            cumulative_align_compute_ms += align_started.elapsed().as_secs_f64() * 1000.0;
            if passed_seed_filter {
                seed_passed = seed_passed.saturating_add(1);
            }
            if let Some(mapping) = &best_mapping {
                aligned = aligned.saturating_add(1);
                support_aligned_reads = support_aligned_reads.saturating_add(1);
                Self::accumulate_support_counts_for_mapping(
                    mapping,
                    &splicing,
                    &mut support_exon_counts,
                    &mut support_junction_counts,
                );
            }
            hit.read_length_bp = normalized_sequence.len();
            hit.tested_kmers = tested_kmers;
            hit.matched_kmers = matched_kmers;
            hit.seed_hit_fraction = seed_hit_fraction;
            hit.weighted_seed_hit_fraction = weighted_seed_hit_fraction;
            hit.weighted_matched_kmers = weighted_matched_kmers;
            hit.seed_chain_transcript_id = spacing_metrics.transcript_id;
            hit.seed_chain_support_kmers = spacing_metrics.support_kmers;
            hit.seed_chain_support_fraction = spacing_metrics.support_fraction;
            hit.seed_median_transcript_gap = spacing_metrics.median_transcript_gap;
            hit.seed_transcript_gap_count = spacing_metrics.transcript_gap_count;
            hit.exon_path_transcript_id = path_inference.transcript_id;
            hit.transcript_exon_path = path_inference.transcript_exon_path;
            hit.exon_path = path_inference.path;
            hit.exon_transitions_confirmed = path_inference.confirmed_transitions;
            hit.exon_transitions_total = path_inference.total_transitions;
            hit.strand_diagnostics = path_inference.strand_diagnostics;
            hit.origin_class = origin_classification.origin_class;
            hit.origin_reason = origin_classification.reason;
            hit.origin_confidence = origin_classification.origin_confidence;
            hit.strand_confidence = origin_classification.strand_confidence;
            hit.origin_candidates = origin_candidates;
            hit.perfect_seed_match = perfect_seed_match;
            hit.passed_seed_filter = passed_seed_filter;
            hit.best_mapping = best_mapping;
            hit.secondary_mappings = secondary_mappings;
            let (msa_eligible, msa_reason) =
                Self::compute_msa_eligibility(hit, &report.seed_filter);
            hit.msa_eligible = msa_eligible;
            hit.msa_eligibility_reason = msa_reason;
            reads_processed = reads_processed.saturating_add(1);
            if Self::should_emit_rna_read_progress(
                reads_processed,
                last_progress_emit_at.elapsed(),
                RNA_READ_ALIGNMENT_PROGRESS_UPDATE_EVERY_READS,
            ) {
                let (mean_len, median_len, p95_len) = Self::summarize_read_lengths(
                    &processed_read_length_counts,
                    reads_processed,
                    cumulative_read_bases_processed,
                );
                progress_top_hits = Self::retained_rna_read_preview_heap_from_rows(&report.hits);
                let emit_started = Instant::now();
                let mut origin_class_counts = BTreeMap::<String, usize>::new();
                for row in &report.hits {
                    *origin_class_counts
                        .entry(row.origin_class.as_str().to_string())
                        .or_insert(0) += 1;
                }
                let (mapped_exon_support_frequencies, mapped_junction_support_frequencies) =
                    Self::build_rna_read_support_frequencies_from_counts(
                        &splicing,
                        &support_exon_counts,
                        &support_junction_counts,
                        support_aligned_reads,
                    );
                let mapped_isoform_support_rows = Self::collect_mapped_isoform_support_rows(
                    &report.hits,
                    align_config.min_identity_fraction,
                );
                if !on_progress(OperationProgress::RnaReadInterpret(
                    RnaReadInterpretProgress {
                        seq_id: report.seq_id.clone(),
                        reads_processed,
                        reads_total: selected_total,
                        read_bases_processed: cumulative_read_bases_processed,
                        mean_read_length_bp: mean_len,
                        median_read_length_bp: median_len,
                        p95_read_length_bp: p95_len,
                        input_bytes_processed: 0,
                        input_bytes_total: 0,
                        seed_passed,
                        aligned,
                        tested_kmers: cumulative_tested_kmers,
                        matched_kmers: cumulative_matched_kmers,
                        seed_compute_ms: cumulative_seed_compute_ms,
                        align_compute_ms: cumulative_align_compute_ms,
                        io_read_ms: 0.0,
                        fasta_parse_ms: 0.0,
                        normalize_compute_ms: cumulative_normalize_compute_ms,
                        inference_compute_ms: cumulative_inference_compute_ms,
                        progress_emit_ms: cumulative_progress_emit_ms,
                        update_every_reads: RNA_READ_ALIGNMENT_PROGRESS_UPDATE_EVERY_READS,
                        done: false,
                        bins: bins.clone(),
                        score_density_bins: report.score_density_bins.clone(),
                        seed_pass_score_density_bins: report.seed_pass_score_density_bins.clone(),
                        top_hits_preview: Self::collect_rna_read_top_hit_previews(
                            &progress_top_hits,
                        ),
                        transition_support_rows: transition_support_rows.clone(),
                        isoform_support_rows: Self::collect_isoform_support_rows(
                            &isoform_support_accumulators,
                        ),
                        mapped_exon_support_frequencies,
                        mapped_junction_support_frequencies,
                        mapped_isoform_support_rows,
                        reads_with_transition_support,
                        transition_confirmations,
                        junction_crossing_seed_bits_indexed,
                        origin_class_counts,
                    },
                )) {
                    return Err(EngineError {
                        code: ErrorCode::Internal,
                        message: "RNA-read alignment phase cancelled during progress reporting"
                            .to_string(),

                        cause_chain: vec![],
                    });
                }
                cumulative_progress_emit_ms += emit_started.elapsed().as_secs_f64() * 1000.0;
                last_progress_emit_at = Instant::now();
            }
            if reads_processed.is_multiple_of(RNA_READ_COOPERATIVE_YIELD_EVERY_READS) {
                std::thread::yield_now();
            }
        }
        Self::sort_rna_read_hits_by_retention_rank(&mut report.hits);
        let mut origin_class_counts = BTreeMap::<String, usize>::new();
        for row in &report.hits {
            *origin_class_counts
                .entry(row.origin_class.as_str().to_string())
                .or_insert(0) += 1;
        }
        let (exon_support_frequencies, junction_support_frequencies) =
            Self::build_rna_read_support_frequencies_from_counts(
                &splicing,
                &support_exon_counts,
                &support_junction_counts,
                support_aligned_reads,
            );
        let mut read_length_counts_aligned = vec![0u64; 1];
        let mut read_length_counts_full_length_exact = vec![0u64; 1];
        let mut read_length_counts_full_length_near = vec![0u64; 1];
        let mut read_length_counts_full_length_strict = vec![0u64; 1];
        for hit in &report.hits {
            let Some(mapping) = &hit.best_mapping else {
                continue;
            };
            Self::update_read_length_counts(&mut read_length_counts_aligned, hit.read_length_bp);
            let aligned_target_length_bp = mapping
                .target_end_offset_0based_exclusive
                .saturating_sub(mapping.target_start_offset_0based);
            let target_length_bp = transcript_template_lengths
                .get(&mapping.transcript_id)
                .copied()
                .unwrap_or(aligned_target_length_bp.max(1));
            let full_length = Self::classify_rna_read_full_length_for_mapping(
                mapping,
                target_length_bp,
                report.align_config.min_identity_fraction,
            );
            if full_length.full_length_exact {
                Self::update_read_length_counts(
                    &mut read_length_counts_full_length_exact,
                    hit.read_length_bp,
                );
            }
            if full_length.full_length_near {
                Self::update_read_length_counts(
                    &mut read_length_counts_full_length_near,
                    hit.read_length_bp,
                );
            }
            if full_length.full_length_strict {
                Self::update_read_length_counts(
                    &mut read_length_counts_full_length_strict,
                    hit.read_length_bp,
                );
            }
        }
        Self::ensure_read_length_counts_initialized(&mut read_length_counts_all);
        Self::ensure_read_length_counts_initialized(&mut read_length_counts_seed_passed);
        Self::ensure_read_length_counts_initialized(&mut read_length_counts_aligned);
        Self::ensure_read_length_counts_initialized(&mut read_length_counts_full_length_exact);
        Self::ensure_read_length_counts_initialized(&mut read_length_counts_full_length_near);
        Self::ensure_read_length_counts_initialized(&mut read_length_counts_full_length_strict);
        report.align_config = align_config;
        report.generated_at_unix_ms = Self::now_unix_ms();
        report.read_length_counts_all = read_length_counts_all;
        report.read_length_counts_seed_passed = read_length_counts_seed_passed;
        report.read_length_counts_aligned = read_length_counts_aligned;
        report.read_length_counts_full_length_exact = read_length_counts_full_length_exact;
        report.read_length_counts_full_length_near = read_length_counts_full_length_near;
        report.read_length_counts_full_length_strict = read_length_counts_full_length_strict;
        report.read_count_aligned =
            Self::sum_read_length_counts(&report.read_length_counts_aligned);
        report.retained_count_msa_eligible =
            report.hits.iter().filter(|hit| hit.msa_eligible).count();
        report.exon_support_frequencies = exon_support_frequencies;
        report.junction_support_frequencies = junction_support_frequencies;
        report.transition_support_rows = transition_support_rows.clone();
        report.isoform_support_rows =
            Self::collect_isoform_support_rows(&isoform_support_accumulators);
        report.mapped_isoform_support_rows = Self::collect_mapped_isoform_support_rows(
            &report.hits,
            report.align_config.min_identity_fraction,
        );
        report.origin_class_counts = origin_class_counts.clone();
        report
            .warnings
            .retain(|warning| !warning.contains("alignment is deferred to a later pass"));
        report.warnings.push(format!(
            "alignment phase completed over retained-hit selection '{}'{} (selected={}, aligned={}, msa_eligible={}); retained hits were re-ranked by alignment-aware retention rank",
            selection.as_str(),
            if explicit_record_filter.is_empty() {
                String::new()
            } else {
                format!(" with explicit_record_indices={}", explicit_record_filter.len())
            },
            selected_total,
            report.read_count_aligned,
            report.retained_count_msa_eligible,
        ));
        if let Some(warning) = selection_fallback_warning {
            report.warnings.push(warning);
        }
        if selected_total == 0 {
            if explicit_record_filter.is_empty() {
                report.warnings.push(format!(
                    "alignment phase selection '{}' matched no retained hits; use selection='all' to align every retained row regardless of seed-pass state",
                    selection.as_str(),
                ));
            } else {
                report.warnings.push(format!(
                    "alignment phase explicit_record_indices={} matched no retained hits",
                    explicit_record_filter.len()
                ));
            }
        }
        if report.align_config.max_secondary_mappings == 0 {
            report.warnings.push(
                "alignment phase ran with max_secondary_mappings=0; only best mapping is retained"
                    .to_string(),
            );
        }
        progress_top_hits = Self::retained_rna_read_preview_heap_from_rows(&report.hits);
        let (mean_len, median_len, p95_len) = Self::summarize_read_lengths(
            &processed_read_length_counts,
            reads_processed,
            cumulative_read_bases_processed,
        );
        let mapped_isoform_support_rows = Self::collect_mapped_isoform_support_rows(
            &report.hits,
            report.align_config.min_identity_fraction,
        );
        if !on_progress(OperationProgress::RnaReadInterpret(
            RnaReadInterpretProgress {
                seq_id: report.seq_id.clone(),
                reads_processed,
                reads_total: selected_total,
                read_bases_processed: cumulative_read_bases_processed,
                mean_read_length_bp: mean_len,
                median_read_length_bp: median_len,
                p95_read_length_bp: p95_len,
                input_bytes_processed: 0,
                input_bytes_total: 0,
                seed_passed,
                aligned,
                tested_kmers: cumulative_tested_kmers,
                matched_kmers: cumulative_matched_kmers,
                seed_compute_ms: cumulative_seed_compute_ms,
                align_compute_ms: cumulative_align_compute_ms,
                io_read_ms: 0.0,
                fasta_parse_ms: 0.0,
                normalize_compute_ms: cumulative_normalize_compute_ms,
                inference_compute_ms: cumulative_inference_compute_ms,
                progress_emit_ms: cumulative_progress_emit_ms,
                update_every_reads: RNA_READ_ALIGNMENT_PROGRESS_UPDATE_EVERY_READS,
                done: true,
                bins,
                score_density_bins: report.score_density_bins.clone(),
                seed_pass_score_density_bins: report.seed_pass_score_density_bins.clone(),
                top_hits_preview: Self::collect_rna_read_top_hit_previews(&progress_top_hits),
                transition_support_rows,
                isoform_support_rows: report.isoform_support_rows.clone(),
                mapped_exon_support_frequencies: report.exon_support_frequencies.clone(),
                mapped_junction_support_frequencies: report.junction_support_frequencies.clone(),
                mapped_isoform_support_rows,
                reads_with_transition_support,
                transition_confirmations,
                junction_crossing_seed_bits_indexed,
                origin_class_counts,
            },
        )) {
            return Err(EngineError {
                code: ErrorCode::Internal,
                message: "RNA-read alignment phase cancelled at completion".to_string(),

                cause_chain: vec![],
            });
        }
        Ok(report)
    }

    pub(super) fn compute_rna_read_report_with_options_and_progress_and_cancel(
        &self,
        seq_id: &str,
        seed_feature_id: usize,
        profile: RnaReadInterpretationProfile,
        input_path: &str,
        input_format: RnaReadInputFormat,
        scope: SplicingScopePreset,
        origin_mode: RnaReadOriginMode,
        target_gene_ids: &[String],
        roi_seed_capture_enabled: bool,
        seed_filter: &RnaReadSeedFilterConfig,
        align_config: &RnaReadAlignConfig,
        report_id: Option<&str>,
        options: &RnaReadInterpretOptions,
        on_progress: &mut dyn FnMut(OperationProgress) -> bool,
        should_continue: &mut dyn FnMut() -> bool,
    ) -> Result<RnaReadInterpretationReport, EngineError> {
        self.interpret_rna_reads_report_with_progress(
            seq_id,
            seed_feature_id,
            profile,
            input_path,
            input_format,
            scope,
            origin_mode,
            target_gene_ids,
            roi_seed_capture_enabled,
            seed_filter,
            align_config,
            report_id,
            options,
            on_progress,
            should_continue,
        )
    }

    pub fn commit_rna_read_report(
        &mut self,
        mut report: RnaReadInterpretationReport,
    ) -> Result<OpResult, EngineError> {
        let op = Operation::InterpretRnaReads {
            seq_id: report.seq_id.clone(),
            seed_feature_id: report.seed_feature_id,
            profile: report.profile,
            input_path: report.input_path.clone(),
            input_format: report.input_format,
            scope: report.scope,
            origin_mode: report.origin_mode,
            target_gene_ids: report.target_gene_ids.clone(),
            roi_seed_capture_enabled: report.roi_seed_capture_enabled,
            seed_filter: report.seed_filter.clone(),
            align_config: report.align_config.clone(),
            report_id: Some(report.report_id.clone()),
            report_mode: report.report_mode,
            checkpoint_path: report.checkpoint_path.clone(),
            checkpoint_every_reads: report.checkpoint_every_reads,
            resume_from_checkpoint: report.resumed_from_checkpoint,
        };
        let run_id = "interactive".to_string();
        let checkpoint = self.maybe_capture_checkpoint(&op);
        let mut result = OpResult {
            site_directed_mutagenesis: None,
            guide_off_target_report: None,
            rna_primer_panel: None,
            rt_primer_assessment: None,
            cdna_allele_comparison: None,
            coding_transcript_models: None,
            cdna_allele_interpretation: None,
            rt_primer_comparison: None,
            rt_primer_redesign: None,
            rna_primer_trace: None,
            primer_payload_queries: None,
            primer_payload_alignments: None,
            primer_payload_inspection: None,
            primer_payload_junctions: None,
            observed_transcript_structures: None,
            observed_sam_structures: None,
            rna_read_ends: None,
            observed_sam_inspection: None,
            observed_transcript_structures_inspection: None,
            observed_transcript_annotation: None,
            observed_splice_junctions: None,
            observed_splice_junction_inspection: None,
            rna_primer_trace_inspection: None,
            genome_edit_intent: None,
            tube_profiles: None,
            rack_equipment: None,
            rack_equipment_validation: None,
            rna_read_panel: None,
            rna_read_panel_screen: None,
            rna_read_panel_inspection: None,
            rna_read_panel_summary: None,
            rna_read_panel_verification: None,
            dna_sequence_design: None,
            negative_design_preview: None,
            synonymous_restriction: None,
            ncbi_taxonomy: None,
            codon_optimization_preparation: None,
            codon_usage_assessment: None,
            genomic_codon_profile: None,
            bench_calculation: None,
            restriction_digest_gel: None,
            product_primer_pair: None,
            sequence_map_comparison: None,
            dna_sequence_design_receipt: None,
            primer_group_target_design: None,
            cryptic_splicing_screen: None,
            flex_preview: None,
            dotplot_preview: None,
            promoter_references: None,
            tata_box_screen: None,
            transcription_termination_screen: None,
            cryptic_splicing_evidence_overlay: None,
            cryptic_splicing_protein_projection: None,
            gene_locus_evidence_preparation: None,
            op_id: self.next_op_id(),
            created_seq_ids: vec![],
            changed_seq_ids: vec![],
            warnings: vec![],
            messages: vec![],
            protocol_cartoon_preview: None,
            genome_annotation_projection: None,
            sequence_alignment: None,
            protein_derivation_report: None,
            reverse_translation_report: None,
            protease_digest_report: None,
            protein_residue_genomic_coordinates: None,
            exon_skip_selection_plan: None,
            exon_skip_materialization: None,
            cdna_assay_test_report: None,
            cdna_assay_product_materialization: None,
            gene_transcript_assay_routine: None,
            primerbank_search_report: None,
            external_primer_pair_import_report: None,
            terminal_exon_rt_primer_pool: None,
            transcript_capture_pool: None,
            primer_variant_screen: None,
            transcript_qpcr_panel: None,
            transcript_assay_panel: None,
            transcript_assay_fallback_execution: None,
            transcript_assay_cdna_similarity_map: None,
            transcript_assay_specificity_redesign: None,
            gene_isoform_assay_study_plan: None,
            experimental_assay_handoff: None,
            primer_specificity_handoff: None,
            primer_specificity_multi_handoff: None,
            primer_specificity_multi_summary: None,
            primer_specificity_multi_summaries: vec![],
            transcript_assay_specificity_matrix: None,
            transcript_assay_panel_multi_handoff: None,
            transcript_assay_panel_multi_summary: None,
            transcript_assay_panel_multi_summaries: vec![],
            primer_specificity_report: None,
            construct_reasoning_graph: None,
            molecular_operation_product_graph: None,
            molecular_navigation_map: None,
            sequencing_confirmation_report: None,
            sequencing_primer_overlay_report: None,
            sequencing_trace_import_report: None,
            sequencing_trace_record: None,
            sequencing_trace_summaries: None,
            cutrun_dataset_list: None,
            cutrun_dataset_status: None,
            cutrun_read_report: None,
            cutrun_read_report_summaries: None,
            cutrun_read_coverage_export: None,
            cutrun_regulatory_support: None,
            gene_set_resolution: None,
            gene_set_background: None,
            gene_set_groups: None,
            gene_set_heatmap: None,
            gene_heatmap: None,
            gene_expression_map: None,
            probe_transcript_matrix: None,
            probe_junctions: None,
            gene_set_promoter_cohort: None,
            collection_operation: None,
            collection_restriction_site_scan: None,
            collection_construct_reasoning_inspection: None,
            collection_tfbs_hit_scan: None,
            collection_digest: None,
            collection_pool_export: None,
            gene_set_pool_creation: None,
            gene_set_cutrun_regulatory_support: None,
            regulatory_partner_screen: None,
            ortholog_promoter_cohort: None,
            ortholog_promoter_comparison: None,
            read_acquisition_report: None,
            cutrun_dataset_projection: None,
            microarray_projection: None,
            probe_region_evidence_interpretation: None,
            genome_coordinate_projection: None,
            rna_read_gene_support_summary: None,
            rna_read_gene_support_audit: None,
            rna_read_target_quality_export: None,
            rna_read_batch_map_report: None,
            rna_read_isoform_preflight: None,
            rna_read_dexseq_verification: None,
            tfbs_region_summary: None,
            tfbs_score_tracks: None,
            tfbs_track_similarity: None,
            multi_gene_promoter_tfbs: None,
            promoter_cohort_comparison: None,
            repeat_annotation_query: None,
            sequence_repeat_overlaps: None,
            repeat_feature_materialization: None,
            encode_ccre_overlaps: None,
            encode_ccre_materialization: None,
            ensembl_regulation_overlaps: None,
            ensembl_regulation_materialization: None,
            repeat_environment_cohort: None,
            window_cohort_tfbs: None,
            tfbs_hit_scan: None,
            genomic_motif_evidence: None,
            promoter_cofactors: None,
            restriction_site_scan: None,
            jaspar_remote_metadata_snapshot: None,
            jaspar_catalog_report: None,
            tf_query_resolution_report: None,
            jaspar_entry_expert_view: None,
            jaspar_registry_benchmark: None,
            jaspar_entry_presentation: None,
            sequence_context_view: None,
            sequence_context_bundle: None,
            alternative_promoter_comparison: None,
            promoter_reporter_architecture_comparison: None,
            variant_promoter_context: None,
            promoter_evidence_matrix: None,
            isoform_promoter_comparison: None,
            promoter_expression_evidence: None,
            promoter_artifact_manifest: None,
            promoter_reporter_candidates: None,
            reporter_catalog: None,
            reporter_recommendation: None,
            reporter_corpus_export: None,
            reporter_construct_handoff: None,
            reporter_vector_validation: None,
            promoter_reporter_panel_proposal: None,
            regulatory_reporter_study: None,
            reporter_fragment_selection: None,
            tss_window_geometry: None,
            regulatory_fragment_panel_plan: None,
            regulatory_fragment_materialization_proposal: None,
            regulatory_fragment_materialization_receipt: None,
            promoter_reporter_panel_readiness: None,
            promoter_reporter_panel_receipt: None,
            uniprot_projection_audit: None,
            uniprot_linked_transcript_inventory: None,
            uniprot_projection_audit_parity: None,
            lab_assistant_instructions: None,
            genomic_region_operation: None,
            genomic_region_homology: None,
            promoter_module_assessment: None,
            feature_location_edit_report: None,
            feature_record_curation_report: None,
            primer_inventory: None,
            primer_library_preview: None,
            project_search: None,
            sequence_file_records_preview: None,
            sequence_file_record_export: None,
            restriction_display_sets: None,
            nanostructure_design: None,
            nanostructure_scaffold_associations: None,
            five_prime_resection_preview: None,
            vendor_annotation_review: None,
            local_annotation_review: None,
            tss_inventory: None,
            tss_collection: None,
            tss_collection_list: None,
            tss_tfbs_profiles: None,
            tss_tfbs_profile_receipt: None,
            tss_view_svg_export: None,
            plasmid_comparison_export: None,
            gel_image: None,
            gel_image_analysis: None,
            gel_workbench: None,
        };
        report.op_id = Some(result.op_id.clone());
        report.run_id = Some(run_id.clone());
        self.push_rna_read_report_result_message(report, &mut result)?;
        self.journal.push(OperationRecord {
            run_id,
            op,
            result: result.clone(),
        });
        if let Some(checkpoint) = checkpoint {
            self.push_undo_checkpoint(checkpoint);
        }
        Ok(result)
    }

    pub fn commit_aligned_rna_read_report(
        &mut self,
        mut report: RnaReadInterpretationReport,
        selection: RnaReadHitSelection,
        align_config_override: Option<RnaReadAlignConfig>,
        selected_record_indices: Vec<usize>,
    ) -> Result<OpResult, EngineError> {
        let op = Operation::AlignRnaReadReport {
            report_id: report.report_id.clone(),
            selection,
            align_config_override,
            selected_record_indices,
        };
        let run_id = "interactive".to_string();
        let checkpoint = self.maybe_capture_checkpoint(&op);
        let mut result = OpResult {
            site_directed_mutagenesis: None,
            guide_off_target_report: None,
            rna_primer_panel: None,
            rt_primer_assessment: None,
            cdna_allele_comparison: None,
            coding_transcript_models: None,
            cdna_allele_interpretation: None,
            rt_primer_comparison: None,
            rt_primer_redesign: None,
            rna_primer_trace: None,
            primer_payload_queries: None,
            primer_payload_alignments: None,
            primer_payload_inspection: None,
            primer_payload_junctions: None,
            observed_transcript_structures: None,
            observed_sam_structures: None,
            rna_read_ends: None,
            observed_sam_inspection: None,
            observed_transcript_structures_inspection: None,
            observed_transcript_annotation: None,
            observed_splice_junctions: None,
            observed_splice_junction_inspection: None,
            rna_primer_trace_inspection: None,
            genome_edit_intent: None,
            tube_profiles: None,
            rack_equipment: None,
            rack_equipment_validation: None,
            rna_read_panel: None,
            rna_read_panel_screen: None,
            rna_read_panel_inspection: None,
            rna_read_panel_summary: None,
            rna_read_panel_verification: None,
            dna_sequence_design: None,
            negative_design_preview: None,
            synonymous_restriction: None,
            ncbi_taxonomy: None,
            codon_optimization_preparation: None,
            codon_usage_assessment: None,
            genomic_codon_profile: None,
            bench_calculation: None,
            restriction_digest_gel: None,
            product_primer_pair: None,
            sequence_map_comparison: None,
            dna_sequence_design_receipt: None,
            primer_group_target_design: None,
            cryptic_splicing_screen: None,
            flex_preview: None,
            dotplot_preview: None,
            promoter_references: None,
            tata_box_screen: None,
            transcription_termination_screen: None,
            cryptic_splicing_evidence_overlay: None,
            cryptic_splicing_protein_projection: None,
            gene_locus_evidence_preparation: None,
            op_id: self.next_op_id(),
            created_seq_ids: vec![],
            changed_seq_ids: vec![],
            warnings: vec![],
            messages: vec![],
            protocol_cartoon_preview: None,
            genome_annotation_projection: None,
            sequence_alignment: None,
            protein_derivation_report: None,
            reverse_translation_report: None,
            protease_digest_report: None,
            protein_residue_genomic_coordinates: None,
            exon_skip_selection_plan: None,
            exon_skip_materialization: None,
            cdna_assay_test_report: None,
            cdna_assay_product_materialization: None,
            gene_transcript_assay_routine: None,
            primerbank_search_report: None,
            external_primer_pair_import_report: None,
            terminal_exon_rt_primer_pool: None,
            transcript_capture_pool: None,
            primer_variant_screen: None,
            transcript_qpcr_panel: None,
            transcript_assay_panel: None,
            transcript_assay_fallback_execution: None,
            transcript_assay_cdna_similarity_map: None,
            transcript_assay_specificity_redesign: None,
            gene_isoform_assay_study_plan: None,
            experimental_assay_handoff: None,
            primer_specificity_handoff: None,
            primer_specificity_multi_handoff: None,
            primer_specificity_multi_summary: None,
            primer_specificity_multi_summaries: vec![],
            transcript_assay_specificity_matrix: None,
            transcript_assay_panel_multi_handoff: None,
            transcript_assay_panel_multi_summary: None,
            transcript_assay_panel_multi_summaries: vec![],
            primer_specificity_report: None,
            construct_reasoning_graph: None,
            molecular_operation_product_graph: None,
            molecular_navigation_map: None,
            sequencing_confirmation_report: None,
            sequencing_primer_overlay_report: None,
            sequencing_trace_import_report: None,
            sequencing_trace_record: None,
            sequencing_trace_summaries: None,
            cutrun_dataset_list: None,
            cutrun_dataset_status: None,
            cutrun_read_report: None,
            cutrun_read_report_summaries: None,
            cutrun_read_coverage_export: None,
            cutrun_regulatory_support: None,
            gene_set_resolution: None,
            gene_set_background: None,
            gene_set_groups: None,
            gene_set_heatmap: None,
            gene_heatmap: None,
            gene_expression_map: None,
            probe_transcript_matrix: None,
            probe_junctions: None,
            gene_set_promoter_cohort: None,
            collection_operation: None,
            collection_restriction_site_scan: None,
            collection_construct_reasoning_inspection: None,
            collection_tfbs_hit_scan: None,
            collection_digest: None,
            collection_pool_export: None,
            gene_set_pool_creation: None,
            gene_set_cutrun_regulatory_support: None,
            regulatory_partner_screen: None,
            ortholog_promoter_cohort: None,
            ortholog_promoter_comparison: None,
            read_acquisition_report: None,
            cutrun_dataset_projection: None,
            microarray_projection: None,
            probe_region_evidence_interpretation: None,
            genome_coordinate_projection: None,
            rna_read_gene_support_summary: None,
            rna_read_gene_support_audit: None,
            rna_read_target_quality_export: None,
            rna_read_batch_map_report: None,
            rna_read_isoform_preflight: None,
            rna_read_dexseq_verification: None,
            tfbs_region_summary: None,
            tfbs_score_tracks: None,
            tfbs_track_similarity: None,
            multi_gene_promoter_tfbs: None,
            promoter_cohort_comparison: None,
            repeat_annotation_query: None,
            sequence_repeat_overlaps: None,
            repeat_feature_materialization: None,
            encode_ccre_overlaps: None,
            encode_ccre_materialization: None,
            ensembl_regulation_overlaps: None,
            ensembl_regulation_materialization: None,
            repeat_environment_cohort: None,
            window_cohort_tfbs: None,
            tfbs_hit_scan: None,
            genomic_motif_evidence: None,
            promoter_cofactors: None,
            restriction_site_scan: None,
            jaspar_remote_metadata_snapshot: None,
            jaspar_catalog_report: None,
            tf_query_resolution_report: None,
            jaspar_entry_expert_view: None,
            jaspar_registry_benchmark: None,
            jaspar_entry_presentation: None,
            sequence_context_view: None,
            sequence_context_bundle: None,
            alternative_promoter_comparison: None,
            promoter_reporter_architecture_comparison: None,
            variant_promoter_context: None,
            promoter_evidence_matrix: None,
            isoform_promoter_comparison: None,
            promoter_expression_evidence: None,
            promoter_artifact_manifest: None,
            promoter_reporter_candidates: None,
            reporter_catalog: None,
            reporter_recommendation: None,
            reporter_corpus_export: None,
            reporter_construct_handoff: None,
            reporter_vector_validation: None,
            promoter_reporter_panel_proposal: None,
            regulatory_reporter_study: None,
            reporter_fragment_selection: None,
            tss_window_geometry: None,
            regulatory_fragment_panel_plan: None,
            promoter_reporter_panel_readiness: None,
            regulatory_fragment_materialization_proposal: None,
            regulatory_fragment_materialization_receipt: None,
            promoter_reporter_panel_receipt: None,
            uniprot_projection_audit: None,
            uniprot_linked_transcript_inventory: None,
            uniprot_projection_audit_parity: None,
            lab_assistant_instructions: None,
            genomic_region_operation: None,
            genomic_region_homology: None,
            promoter_module_assessment: None,
            feature_location_edit_report: None,
            feature_record_curation_report: None,
            primer_inventory: None,
            primer_library_preview: None,
            project_search: None,
            sequence_file_records_preview: None,
            sequence_file_record_export: None,
            restriction_display_sets: None,
            nanostructure_design: None,
            nanostructure_scaffold_associations: None,
            five_prime_resection_preview: None,
            vendor_annotation_review: None,
            local_annotation_review: None,
            tss_inventory: None,
            tss_collection: None,
            tss_collection_list: None,
            tss_tfbs_profiles: None,
            tss_tfbs_profile_receipt: None,
            tss_view_svg_export: None,
            plasmid_comparison_export: None,
            gel_image: None,
            gel_image_analysis: None,
            gel_workbench: None,
        };
        report.op_id = Some(result.op_id.clone());
        report.run_id = Some(run_id.clone());
        self.push_rna_read_report_result_message(report, &mut result)?;
        self.journal.push(OperationRecord {
            run_id,
            op,
            result: result.clone(),
        });
        if let Some(checkpoint) = checkpoint {
            self.push_undo_checkpoint(checkpoint);
        }
        Ok(result)
    }

    #[allow(dead_code)]
    pub(super) fn interpret_rna_reads_report(
        &self,
        seq_id: &str,
        seed_feature_id: usize,
        profile: RnaReadInterpretationProfile,
        input_path: &str,
        input_format: RnaReadInputFormat,
        scope: SplicingScopePreset,
        origin_mode: RnaReadOriginMode,
        target_gene_ids: &[String],
        roi_seed_capture_enabled: bool,
        seed_filter: &RnaReadSeedFilterConfig,
        align_config: &RnaReadAlignConfig,
        report_id: Option<&str>,
    ) -> Result<RnaReadInterpretationReport, EngineError> {
        let mut on_progress = |_progress: OperationProgress| true;
        let mut keep_running = || true;
        self.interpret_rna_reads_report_with_progress(
            seq_id,
            seed_feature_id,
            profile,
            input_path,
            input_format,
            scope,
            origin_mode,
            target_gene_ids,
            roi_seed_capture_enabled,
            seed_filter,
            align_config,
            report_id,
            &RnaReadInterpretOptions::default(),
            &mut on_progress,
            &mut keep_running,
        )
    }

    pub(super) fn interpret_rna_reads_report_with_progress(
        &self,
        seq_id: &str,
        seed_feature_id: usize,
        profile: RnaReadInterpretationProfile,
        input_path: &str,
        input_format: RnaReadInputFormat,
        scope: SplicingScopePreset,
        origin_mode: RnaReadOriginMode,
        target_gene_ids: &[String],
        roi_seed_capture_enabled: bool,
        seed_filter: &RnaReadSeedFilterConfig,
        align_config: &RnaReadAlignConfig,
        report_id: Option<&str>,
        options: &RnaReadInterpretOptions,
        on_progress: &mut dyn FnMut(OperationProgress) -> bool,
        should_continue: &mut dyn FnMut() -> bool,
    ) -> Result<RnaReadInterpretationReport, EngineError> {
        let mut normalized_target_gene_ids = target_gene_ids
            .iter()
            .map(|id| id.trim())
            .filter(|id| !id.is_empty())
            .map(|id| id.to_string())
            .collect::<Vec<_>>();
        normalized_target_gene_ids.sort_by_key(|left| left.to_ascii_lowercase());
        normalized_target_gene_ids.dedup_by(|left, right| left.eq_ignore_ascii_case(right));
        let mut origin_mode_warnings = Vec::<String>::new();
        if matches!(origin_mode, RnaReadOriginMode::SingleGene)
            && !normalized_target_gene_ids.is_empty()
        {
            origin_mode_warnings.push(
                "target_gene_ids were provided but origin_mode=single_gene; extra target genes are ignored unless origin_mode=multi_gene_sparse"
                    .to_string(),
            );
        }
        if roi_seed_capture_enabled {
            origin_mode_warnings.push(
                "roi_seed_capture_enabled=true requested; ROI capture layer is planned but not active in phase-1 scoring"
                    .to_string(),
            );
        }
        if !matches!(profile, RnaReadInterpretationProfile::NanoporeCdnaV1) {
            return Err(EngineError {
                code: ErrorCode::Unsupported,
                message: format!(
                    "Profile '{}' is not implemented yet in phase 1",
                    profile.as_str()
                ),

                cause_chain: vec![],
            });
        }
        if !matches!(input_format, RnaReadInputFormat::Fasta) {
            return Err(EngineError {
                code: ErrorCode::Unsupported,
                message: format!(
                    "Input format '{}' is not supported yet in phase 1",
                    input_format.as_str()
                ),

                cause_chain: vec![],
            });
        }
        if input_path.trim().to_ascii_lowercase().ends_with(".sra") {
            return Err(EngineError {
                code: ErrorCode::Unsupported,
                message: "Direct .sra input is not supported; convert externally to FASTA first"
                    .to_string(),

                cause_chain: vec![],
            });
        }
        if seed_filter.kmer_len == 0 || seed_filter.kmer_len > 16 {
            return Err(EngineError {
                code: ErrorCode::InvalidInput,
                message: "kmer_len must be within 1..=16".to_string(),

                cause_chain: vec![],
            });
        }
        if !(0.0..=1.0).contains(&seed_filter.min_seed_hit_fraction) {
            return Err(EngineError {
                code: ErrorCode::InvalidInput,
                message: "min_seed_hit_fraction must be within 0.0..=1.0".to_string(),

                cause_chain: vec![],
            });
        }
        if !(0.0..=1.0).contains(&seed_filter.min_weighted_seed_hit_fraction) {
            return Err(EngineError {
                code: ErrorCode::InvalidInput,
                message: "min_weighted_seed_hit_fraction must be within 0.0..=1.0".to_string(),

                cause_chain: vec![],
            });
        }
        if !seed_filter.max_median_transcript_gap.is_finite()
            || seed_filter.max_median_transcript_gap < 1.0
        {
            return Err(EngineError {
                code: ErrorCode::InvalidInput,
                message: "max_median_transcript_gap must be >= 1.0".to_string(),

                cause_chain: vec![],
            });
        }
        if !(0.0..=1.0).contains(&seed_filter.min_chain_consistency_fraction) {
            return Err(EngineError {
                code: ErrorCode::InvalidInput,
                message: "min_chain_consistency_fraction must be within 0.0..=1.0".to_string(),

                cause_chain: vec![],
            });
        }
        if !(0.0..=1.0).contains(&seed_filter.min_transition_support_fraction) {
            return Err(EngineError {
                code: ErrorCode::InvalidInput,
                message: "min_transition_support_fraction must be within 0.0..=1.0".to_string(),

                cause_chain: vec![],
            });
        }

        let dna = self
            .state
            .sequences
            .get(seq_id)
            .ok_or_else(|| EngineError {
                code: ErrorCode::NotFound,
                message: format!("Sequence '{seq_id}' not found"),

                cause_chain: vec![],
            })?;
        let splicing = self.build_splicing_expert_view(seq_id, seed_feature_id, scope)?;
        let target_feature_strand = splicing.strand.clone();
        let mut transcript_lanes = splicing.transcripts.clone();
        if matches!(origin_mode, RnaReadOriginMode::MultiGeneSparse) {
            let existing_feature_ids = transcript_lanes
                .iter()
                .map(|lane| lane.transcript_feature_id)
                .collect::<HashSet<_>>();
            let (extra_lanes, matched_genes, missing_genes) =
                Self::collect_sparse_target_transcript_lanes(
                    dna,
                    seed_feature_id,
                    scope,
                    target_feature_strand.as_str(),
                    &normalized_target_gene_ids,
                    &existing_feature_ids,
                )?;
            if !extra_lanes.is_empty() {
                let added = extra_lanes.len();
                transcript_lanes.extend(extra_lanes);
                transcript_lanes.sort_by(|left, right| {
                    left.transcript_id
                        .cmp(&right.transcript_id)
                        .then(left.transcript_feature_id.cmp(&right.transcript_feature_id))
                });
                origin_mode_warnings.push(format!(
                    "origin_mode=multi_gene_sparse active: added {} transcript lane(s) from target_gene_ids; total indexed transcript lanes={}",
                    added,
                    transcript_lanes.len()
                ));
            } else if normalized_target_gene_ids.is_empty() {
                origin_mode_warnings.push(
                    "origin_mode=multi_gene_sparse active with empty target_gene_ids; using baseline transcript scope only"
                        .to_string(),
                );
            } else {
                origin_mode_warnings.push(
                    "origin_mode=multi_gene_sparse active: no additional transcript lanes were added from target_gene_ids (baseline scope already covered requested genes or none matched)"
                        .to_string(),
                );
            }
            if !matched_genes.is_empty() {
                origin_mode_warnings.push(format!(
                    "multi_gene_sparse matched target genes: {}",
                    matched_genes.join(",")
                ));
            }
            if !missing_genes.is_empty() {
                origin_mode_warnings.push(format!(
                    "multi_gene_sparse target genes not found in local annotation: {}",
                    missing_genes.join(",")
                ));
            }
        }
        let templates = transcript_lanes
            .iter()
            .map(|lane| Self::make_transcript_template(dna, lane, seed_filter.kmer_len))
            .filter(|template| !template.sequence.is_empty())
            .collect::<Vec<_>>();
        if templates.is_empty() {
            return Err(EngineError {
                code: ErrorCode::NotFound,
                message: format!(
                    "No transcript templates available for splicing scope '{}' on '{}'",
                    scope.as_str(),
                    seq_id
                ),

                cause_chain: vec![],
            });
        }
        let transcript_template_lengths = templates
            .iter()
            .map(|template| {
                (
                    template.transcript_id.clone(),
                    template.sequence.len().max(1),
                )
            })
            .collect::<HashMap<_, _>>();
        let mut seed_index: HashSet<u32> = HashSet::new();
        for template in &templates {
            seed_index.extend(template.kmer_positions.keys().copied());
        }
        if seed_index.is_empty() {
            return Err(EngineError {
                code: ErrorCode::NotFound,
                message: "No directional k-mer seeds could be generated from transcript templates"
                    .to_string(),

                cause_chain: vec![],
            });
        }
        let seed_catalog_rows =
            Self::collect_rna_seed_hash_catalog_rows(&templates, seed_filter.kmer_len);
        let mut seed_occurrence_counts = HashMap::<u32, usize>::new();
        for row in &seed_catalog_rows {
            *seed_occurrence_counts.entry(row.seed_bits).or_insert(0) += 1;
        }
        let seed_support_partition =
            Self::collect_seed_support_exonic_part_partition(&transcript_lanes);
        let seed_support_exons = seed_support_partition
            .iter()
            .map(RnaReadExonicPartPartitionBin::summary)
            .collect::<Vec<_>>();
        let exonic_part_bins = Self::build_rna_read_exonic_part_bins(
            dna,
            seq_id,
            &transcript_lanes,
            &normalized_target_gene_ids,
            &splicing.group_label,
            &seed_support_partition,
        );
        let (
            seed_to_exons,
            seed_to_transitions,
            transcript_exon_models,
            mut transition_support_rows,
        ) = Self::build_seed_support_indexes(&seed_support_exons, &templates, seed_filter.kmer_len);
        let transcript_models_by_id = transcript_exon_models
            .iter()
            .map(|model| (model.transcript_id.clone(), model.clone()))
            .collect::<HashMap<_, _>>();
        let mut isoform_support_accumulators =
            Self::build_isoform_support_accumulators(&transcript_exon_models);
        let mut isoform_support_rows: Vec<RnaReadIsoformSupportRow>;
        let transition_row_index = transition_support_rows
            .iter()
            .enumerate()
            .map(|(idx, row)| ((row.from_exon_ordinal, row.to_exon_ordinal), idx))
            .collect::<HashMap<_, _>>();
        let junction_crossing_seed_bits_indexed = seed_to_transitions.len();
        let mut bins = Self::build_rna_read_seed_histogram_bins(dna.len());
        let histogram_index =
            Self::build_rna_read_seed_histogram_index(&templates, dna.len(), &bins);
        let seed_template_positions = Self::build_seed_template_position_index(&templates);
        let report_mode = options.report_mode;
        let checkpoint_path =
            Self::normalize_rna_read_checkpoint_path(options.checkpoint_path.as_deref());
        if options.resume_from_checkpoint && checkpoint_path.is_none() {
            return Err(EngineError {
                code: ErrorCode::InvalidInput,
                message: "resume_from_checkpoint=true requires checkpoint_path to be set"
                    .to_string(),

                cause_chain: vec![],
            });
        }
        let checkpoint_every_reads = options.checkpoint_every_reads.max(1);
        let loaded_checkpoint = if options.resume_from_checkpoint {
            let path = checkpoint_path.as_deref().ok_or_else(|| EngineError {
                code: ErrorCode::InvalidInput,
                message: "resume_from_checkpoint=true requires checkpoint_path to be set"
                    .to_string(),

                cause_chain: vec![],
            })?;
            let checkpoint = Self::read_rna_read_interpret_checkpoint(path)?;
            if checkpoint.seq_id != seq_id
                || checkpoint.seed_feature_id != seed_feature_id
                || checkpoint.profile != profile
                || checkpoint.input_path != input_path
                || checkpoint.input_format != input_format
                || checkpoint.scope != scope
                || checkpoint.origin_mode != origin_mode
                || checkpoint.target_gene_ids != normalized_target_gene_ids
                || checkpoint.roi_seed_capture_enabled != roi_seed_capture_enabled
                || checkpoint.seed_filter != *seed_filter
                || checkpoint.align_config != *align_config
                || checkpoint.report_mode != report_mode
            {
                return Err(EngineError {
                    code: ErrorCode::InvalidInput,
                    message: format!(
                        "RNA-read checkpoint '{}' does not match requested interpret parameters",
                        path
                    ),

                    cause_chain: vec![],
                });
            }
            Some(checkpoint)
        } else {
            None
        };
        let report_id = match report_id {
            Some(raw) => Self::normalize_rna_read_report_id(raw)?,
            None => {
                if let Some(checkpoint) = loaded_checkpoint.as_ref() {
                    Self::normalize_rna_read_report_id(&checkpoint.report_id)?
                } else {
                    Self::normalize_rna_read_report_id(&format!(
                        "rna_reads_{}_{}",
                        seq_id,
                        Self::now_unix_ms()
                    ))?
                }
            }
        };
        if let Some(checkpoint) = loaded_checkpoint.as_ref() {
            let checkpoint_report_id = Self::normalize_rna_read_report_id(&checkpoint.report_id)?;
            if checkpoint_report_id != report_id {
                return Err(EngineError {
                    code: ErrorCode::InvalidInput,
                    message: format!(
                        "Checkpoint report_id '{}' does not match requested report_id '{}'",
                        checkpoint_report_id, report_id
                    ),

                    cause_chain: vec![],
                });
            }
        }
        let mut score_density_bins = loaded_checkpoint
            .as_ref()
            .map(|checkpoint| checkpoint.score_density_bins.clone())
            .unwrap_or_else(|| vec![0u64; RNA_READ_SCORE_DENSITY_BIN_COUNT]);
        if score_density_bins.len() != RNA_READ_SCORE_DENSITY_BIN_COUNT {
            score_density_bins.resize(RNA_READ_SCORE_DENSITY_BIN_COUNT, 0);
        }
        let mut seed_pass_score_density_bins = loaded_checkpoint
            .as_ref()
            .map(|checkpoint| checkpoint.seed_pass_score_density_bins.clone())
            .unwrap_or_else(|| vec![0u64; RNA_READ_SCORE_DENSITY_BIN_COUNT]);
        if seed_pass_score_density_bins.len() != RNA_READ_SCORE_DENSITY_BIN_COUNT {
            seed_pass_score_density_bins.resize(RNA_READ_SCORE_DENSITY_BIN_COUNT, 0);
        }
        if let Some(checkpoint) = loaded_checkpoint.as_ref() {
            if !checkpoint.bins.is_empty() {
                bins = checkpoint.bins.clone();
            }
            if !checkpoint.transition_support_rows.is_empty()
                && checkpoint.transition_support_rows.len() == transition_support_rows.len()
            {
                transition_support_rows = checkpoint.transition_support_rows.clone();
            }
            if !checkpoint.isoform_support_accumulators.is_empty() {
                isoform_support_accumulators = checkpoint.isoform_support_accumulators.clone();
            }
        }
        isoform_support_rows = Self::collect_isoform_support_rows(&isoform_support_accumulators);
        let mut input_bytes_processed = loaded_checkpoint
            .as_ref()
            .map(|checkpoint| checkpoint.input_bytes_processed)
            .unwrap_or(0);
        let mut input_bytes_total = std::fs::metadata(input_path)
            .map(|meta| meta.len())
            .unwrap_or(0);
        if let Some(checkpoint) = loaded_checkpoint.as_ref() {
            input_bytes_total = input_bytes_total.max(checkpoint.input_bytes_total);
        }
        let mut retained_hits = loaded_checkpoint
            .as_ref()
            .map(|checkpoint| Self::retained_rna_read_hit_heap_from_rows(&checkpoint.retained_hits))
            .unwrap_or_default();
        let mut guaranteed_score_hits = loaded_checkpoint
            .as_ref()
            .map(|checkpoint| {
                Self::retained_rna_read_score_hit_heap_from_rows(&checkpoint.retained_hits)
            })
            .unwrap_or_default();
        let mut guaranteed_high_bin_hits = loaded_checkpoint
            .as_ref()
            .map(|checkpoint| {
                Self::retained_high_score_bin_hits_from_rows(
                    &checkpoint.retained_hits,
                    seed_filter.min_seed_hit_fraction,
                )
            })
            .unwrap_or_default();
        let mut progress_top_hits = loaded_checkpoint
            .as_ref()
            .map(|checkpoint| {
                Self::retained_rna_read_preview_heap_from_rows(&checkpoint.retained_hits)
            })
            .unwrap_or_default();
        let mut seed_passed = loaded_checkpoint
            .as_ref()
            .map(|checkpoint| checkpoint.read_count_seed_passed)
            .unwrap_or(0);
        let mut aligned = loaded_checkpoint
            .as_ref()
            .map(|checkpoint| checkpoint.read_count_aligned)
            .unwrap_or(0);
        let mut reads_processed = loaded_checkpoint
            .as_ref()
            .map(|checkpoint| checkpoint.reads_processed)
            .unwrap_or(0);
        let mut cumulative_tested_kmers = loaded_checkpoint
            .as_ref()
            .map(|checkpoint| checkpoint.cumulative_tested_kmers)
            .unwrap_or(0);
        let mut cumulative_matched_kmers = loaded_checkpoint
            .as_ref()
            .map(|checkpoint| checkpoint.cumulative_matched_kmers)
            .unwrap_or(0);
        let mut cumulative_seed_compute_ms = loaded_checkpoint
            .as_ref()
            .map(|checkpoint| checkpoint.cumulative_seed_compute_ms)
            .unwrap_or(0.0);
        let mut cumulative_align_compute_ms = loaded_checkpoint
            .as_ref()
            .map(|checkpoint| checkpoint.cumulative_align_compute_ms)
            .unwrap_or(0.0);
        let resume_io_read_ms_base = loaded_checkpoint
            .as_ref()
            .map(|checkpoint| checkpoint.cumulative_io_read_ms)
            .unwrap_or(0.0);
        let resume_fasta_parse_ms_base = loaded_checkpoint
            .as_ref()
            .map(|checkpoint| checkpoint.cumulative_fasta_parse_ms)
            .unwrap_or(0.0);
        let mut cumulative_io_read_ms = resume_io_read_ms_base;
        let mut cumulative_fasta_parse_ms = resume_fasta_parse_ms_base;
        let mut cumulative_normalize_compute_ms = loaded_checkpoint
            .as_ref()
            .map(|checkpoint| checkpoint.cumulative_normalize_compute_ms)
            .unwrap_or(0.0);
        let mut cumulative_inference_compute_ms = loaded_checkpoint
            .as_ref()
            .map(|checkpoint| checkpoint.cumulative_inference_compute_ms)
            .unwrap_or(0.0);
        let mut cumulative_progress_emit_ms = loaded_checkpoint
            .as_ref()
            .map(|checkpoint| checkpoint.cumulative_progress_emit_ms)
            .unwrap_or(0.0);
        let mut cumulative_read_bases_processed = loaded_checkpoint
            .as_ref()
            .map(|checkpoint| checkpoint.cumulative_read_bases_processed)
            .unwrap_or(0);
        let mut read_length_counts_all = loaded_checkpoint
            .as_ref()
            .map(|checkpoint| checkpoint.read_length_counts_all.clone())
            .unwrap_or_else(|| vec![0u64; 1]);
        Self::ensure_read_length_counts_initialized(&mut read_length_counts_all);
        let mut read_length_counts_seed_passed = loaded_checkpoint
            .as_ref()
            .map(|checkpoint| checkpoint.read_length_counts_seed_passed.clone())
            .unwrap_or_else(|| vec![0u64; 1]);
        Self::ensure_read_length_counts_initialized(&mut read_length_counts_seed_passed);
        let mut read_length_counts_aligned = loaded_checkpoint
            .as_ref()
            .map(|checkpoint| checkpoint.read_length_counts_aligned.clone())
            .unwrap_or_else(|| vec![0u64; 1]);
        Self::ensure_read_length_counts_initialized(&mut read_length_counts_aligned);
        let mut read_length_counts_full_length_exact = loaded_checkpoint
            .as_ref()
            .map(|checkpoint| checkpoint.read_length_counts_full_length_exact.clone())
            .unwrap_or_else(|| vec![0u64; 1]);
        Self::ensure_read_length_counts_initialized(&mut read_length_counts_full_length_exact);
        let mut read_length_counts_full_length_near = loaded_checkpoint
            .as_ref()
            .map(|checkpoint| checkpoint.read_length_counts_full_length_near.clone())
            .unwrap_or_else(|| vec![0u64; 1]);
        Self::ensure_read_length_counts_initialized(&mut read_length_counts_full_length_near);
        let mut read_length_counts_full_length_strict = loaded_checkpoint
            .as_ref()
            .map(|checkpoint| checkpoint.read_length_counts_full_length_strict.clone())
            .unwrap_or_else(|| vec![0u64; 1]);
        Self::ensure_read_length_counts_initialized(&mut read_length_counts_full_length_strict);
        let mut support_aligned_reads = loaded_checkpoint
            .as_ref()
            .map(|checkpoint| checkpoint.support_aligned_reads)
            .unwrap_or(0);
        let mut support_exon_counts = loaded_checkpoint
            .as_ref()
            .map(|checkpoint| checkpoint.support_exon_counts.clone())
            .unwrap_or_else(|| vec![0usize; splicing.unique_exons.len()]);
        if support_exon_counts.len() != splicing.unique_exons.len() {
            support_exon_counts.resize(splicing.unique_exons.len(), 0);
        }
        let mut support_junction_counts = loaded_checkpoint
            .as_ref()
            .map(|checkpoint| checkpoint.support_junction_counts.clone())
            .unwrap_or_else(|| vec![0usize; splicing.junctions.len()]);
        if support_junction_counts.len() != splicing.junctions.len() {
            support_junction_counts.resize(splicing.junctions.len(), 0);
        }
        let mut reads_with_transition_support = loaded_checkpoint
            .as_ref()
            .map(|checkpoint| checkpoint.reads_with_transition_support)
            .unwrap_or(0);
        let mut transition_confirmations = loaded_checkpoint
            .as_ref()
            .map(|checkpoint| checkpoint.transition_confirmations)
            .unwrap_or(0);
        let mut origin_class_counts = loaded_checkpoint
            .as_ref()
            .map(|checkpoint| checkpoint.origin_class_counts.clone())
            .unwrap_or_default();
        let resume_skip_records = reads_processed;
        let resumed_from_checkpoint = loaded_checkpoint.is_some();
        if resumed_from_checkpoint {
            let checkpoint_origin = checkpoint_path.as_deref().unwrap_or("<unknown>");
            origin_mode_warnings.push(format!(
                "resumed from checkpoint '{}' at record {}",
                checkpoint_origin, resume_skip_records
            ));
        }
        if checkpoint_path.is_some() {
            origin_mode_warnings.push(format!(
                "checkpoint snapshots enabled every {} reads",
                checkpoint_every_reads
            ));
        }
        if !on_progress(OperationProgress::RnaReadInterpret(
            RnaReadInterpretProgress {
                seq_id: seq_id.to_string(),
                reads_processed,
                reads_total: 0,
                read_bases_processed: cumulative_read_bases_processed,
                mean_read_length_bp: 0.0,
                median_read_length_bp: 0,
                p95_read_length_bp: 0,
                input_bytes_processed,
                input_bytes_total,
                seed_passed,
                aligned,
                tested_kmers: cumulative_tested_kmers,
                matched_kmers: cumulative_matched_kmers,
                seed_compute_ms: cumulative_seed_compute_ms,
                align_compute_ms: cumulative_align_compute_ms,
                io_read_ms: cumulative_io_read_ms,
                fasta_parse_ms: cumulative_fasta_parse_ms,
                normalize_compute_ms: cumulative_normalize_compute_ms,
                inference_compute_ms: cumulative_inference_compute_ms,
                progress_emit_ms: cumulative_progress_emit_ms,
                update_every_reads: RNA_READ_PROGRESS_UPDATE_EVERY_READS,
                done: false,
                bins: bins.clone(),
                score_density_bins: score_density_bins.clone(),
                seed_pass_score_density_bins: seed_pass_score_density_bins.clone(),
                top_hits_preview: Self::collect_rna_read_top_hit_previews(&progress_top_hits),
                transition_support_rows: transition_support_rows.clone(),
                isoform_support_rows: isoform_support_rows.clone(),
                mapped_exon_support_frequencies: vec![],
                mapped_junction_support_frequencies: vec![],
                mapped_isoform_support_rows: vec![],
                reads_with_transition_support,
                transition_confirmations,
                junction_crossing_seed_bits_indexed,
                origin_class_counts: origin_class_counts.clone(),
            },
        )) {
            return Err(EngineError {
                code: ErrorCode::Internal,
                message: "RNA-read interpretation cancelled before FASTA scan started".to_string(),

                cause_chain: vec![],
            });
        }
        let mut last_progress_emit_at = Instant::now();
        if !should_continue() {
            return Err(EngineError {
                code: ErrorCode::Internal,
                message: "RNA-read interpretation cancelled before processing started".to_string(),

                cause_chain: vec![],
            });
        }
        let alignment_enabled = !matches!(profile, RnaReadInterpretationProfile::NanoporeCdnaV1)
            && align_config.max_secondary_mappings > 0;
        let final_visit_progress =
            Self::visit_fasta_records_with_offsets(input_path, &mut |record, visit_progress| {
                if !should_continue() {
                    return Err(EngineError {
                        code: ErrorCode::Internal,
                        message: "RNA-read interpretation cancelled during FASTA scan".to_string(),

                        cause_chain: vec![],
                    });
                }
                input_bytes_processed =
                    input_bytes_processed.max(visit_progress.input_bytes_processed);
                input_bytes_total = input_bytes_total.max(visit_progress.input_bytes_total);
                cumulative_io_read_ms = resume_io_read_ms_base + visit_progress.io_read_ms;
                cumulative_fasta_parse_ms =
                    resume_fasta_parse_ms_base + visit_progress.record_parse_ms;
                if record.record_index < resume_skip_records {
                    return Ok(());
                }
                let normalize_started = Instant::now();
                let (normalized_sequence, reverse_complement_applied) =
                    Self::normalize_rna_read_sequence_for_scoring(&record.sequence, seed_filter);
                cumulative_normalize_compute_ms +=
                    normalize_started.elapsed().as_secs_f64() * 1000.0;
                cumulative_read_bases_processed = cumulative_read_bases_processed
                    .saturating_add(normalized_sequence.len() as u64);
                Self::update_read_length_counts(
                    &mut read_length_counts_all,
                    normalized_sequence.len(),
                );
                let windows = Self::full_read_hash_windows(normalized_sequence.len());
                let mut tested_kmers = 0usize;
                let mut matched_kmers = 0usize;
                let mut matched_seed_bits = HashSet::<u32>::new();
                let mut matched_seed_observations = Vec::<SeedMatchObservation>::new();
                let seed_started = Instant::now();
                for (start, end) in windows {
                    if !should_continue() {
                        return Err(EngineError {
                            code: ErrorCode::Internal,
                            message: "RNA-read interpretation cancelled during seed scanning"
                                .to_string(),

                            cause_chain: vec![],
                        });
                    }
                    let (tested, matched, matched_bits, matched_observations) =
                        Self::count_seed_hits_in_window_with_histogram(
                            &normalized_sequence[start..end],
                            start,
                            seed_filter.kmer_len,
                            seed_filter.seed_stride_bp,
                            &seed_index,
                            &histogram_index,
                            &mut bins,
                            &seed_occurrence_counts,
                        );
                    tested_kmers = tested_kmers.saturating_add(tested);
                    matched_kmers = matched_kmers.saturating_add(matched);
                    matched_seed_bits.extend(matched_bits);
                    matched_seed_observations.extend(matched_observations);
                }
                cumulative_seed_compute_ms += seed_started.elapsed().as_secs_f64() * 1000.0;
                cumulative_tested_kmers = cumulative_tested_kmers.saturating_add(tested_kmers);
                cumulative_matched_kmers = cumulative_matched_kmers.saturating_add(matched_kmers);
                let weighted_matched_kmers = Self::weighted_seed_support_from_occurrences(
                    &matched_seed_bits,
                    &seed_occurrence_counts,
                );
                let weighted_seed_hit_fraction = if tested_kmers == 0 {
                    0.0
                } else {
                    weighted_matched_kmers / tested_kmers as f64
                };
                let inference_started = Instant::now();
                let should_parallelize_infer = matched_seed_bits.len()
                    >= RNA_READ_INFER_PARALLEL_MIN_MATCHED_BITS
                    || matched_seed_observations.len()
                        >= RNA_READ_INFER_PARALLEL_MIN_MATCHED_OBSERVATIONS;
                let ((read_supported_exons, read_supported_transitions), spacing_metrics) =
                    if should_parallelize_infer {
                        join(
                            || {
                                Self::build_read_seed_support_sets(
                                    &matched_seed_bits,
                                    &seed_to_exons,
                                    &seed_to_transitions,
                                )
                            },
                            || {
                                Self::compute_seed_chain_spacing_metrics(
                                    &matched_seed_observations,
                                    &seed_template_positions,
                                    &templates,
                                )
                            },
                        )
                    } else {
                        (
                            Self::build_read_seed_support_sets(
                                &matched_seed_bits,
                                &seed_to_exons,
                                &seed_to_transitions,
                            ),
                            Self::compute_seed_chain_spacing_metrics(
                                &matched_seed_observations,
                                &seed_template_positions,
                                &templates,
                            ),
                        )
                    };
                let (seed_hit_fraction, perfect_seed_match, _raw_passed_seed_filter) =
                    Self::seed_hit_metrics(
                        tested_kmers,
                        matched_kmers,
                        seed_filter.min_seed_hit_fraction,
                    );
                let path_inference = Self::infer_read_exon_path(
                    &transcript_exon_models,
                    &read_supported_exons,
                    &read_supported_transitions,
                    &spacing_metrics.transcript_id,
                );
                let passed_seed_filter = Self::seed_filter_passes(
                    seed_hit_fraction,
                    weighted_seed_hit_fraction,
                    tested_kmers,
                    matched_seed_bits.len(),
                    spacing_metrics.support_fraction,
                    spacing_metrics.median_transcript_gap,
                    spacing_metrics.transcript_gap_count,
                    path_inference.confirmed_transitions,
                    path_inference.total_transitions,
                    seed_filter,
                );
                let origin_classification = Self::classify_rna_read_origin(
                    seed_hit_fraction,
                    weighted_seed_hit_fraction,
                    passed_seed_filter,
                    &spacing_metrics,
                    &path_inference,
                    target_feature_strand.as_str(),
                    seed_filter,
                );
                let origin_candidates = Self::build_rna_read_origin_candidates(
                    &path_inference,
                    &spacing_metrics,
                    &transcript_models_by_id,
                );
                *origin_class_counts
                    .entry(origin_classification.origin_class.as_str().to_string())
                    .or_insert(0) += 1;
                if passed_seed_filter && !read_supported_transitions.is_empty() {
                    reads_with_transition_support = reads_with_transition_support.saturating_add(1);
                    transition_confirmations =
                        transition_confirmations.saturating_add(read_supported_transitions.len());
                    for transition in &read_supported_transitions {
                        let Some(row_idx) = transition_row_index.get(transition).copied() else {
                            continue;
                        };
                        if let Some(row) = transition_support_rows.get_mut(row_idx) {
                            row.support_read_count = row.support_read_count.saturating_add(1);
                        }
                    }
                }
                if !path_inference.transcript_id.is_empty() {
                    Self::update_isoform_support_accumulator(
                        &mut isoform_support_accumulators,
                        &path_inference.transcript_id,
                        &path_inference.strand,
                        passed_seed_filter,
                        spacing_metrics.median_transcript_gap,
                        path_inference.confirmed_transitions,
                        path_inference.total_transitions,
                        seed_hit_fraction,
                        weighted_seed_hit_fraction,
                        &path_inference.strand_diagnostics.chain_preferred_strand,
                        path_inference.strand_diagnostics.competing_opposite_strand,
                        path_inference.strand_diagnostics.ambiguous_near_tie,
                        &read_supported_transitions,
                        &transcript_models_by_id,
                    );
                }
                cumulative_inference_compute_ms +=
                    inference_started.elapsed().as_secs_f64() * 1000.0;
                let density_idx = Self::score_density_bin_index(seed_hit_fraction);
                if let Some(bin) = score_density_bins.get_mut(density_idx) {
                    *bin = bin.saturating_add(1);
                }
                if passed_seed_filter
                    && let Some(bin) = seed_pass_score_density_bins.get_mut(density_idx)
                {
                    *bin = bin.saturating_add(1);
                }
                let align_started = Instant::now();
                let (best_mapping, secondary_mappings) = if passed_seed_filter && alignment_enabled
                {
                    if !should_continue() {
                        return Err(EngineError {
                            code: ErrorCode::Internal,
                            message: "RNA-read interpretation cancelled before alignment"
                                .to_string(),

                            cause_chain: vec![],
                        });
                    }
                    Self::align_read_to_templates(
                        &normalized_sequence,
                        &templates,
                        align_config,
                        seed_filter.kmer_len,
                    )
                } else {
                    (None, vec![])
                };
                if passed_seed_filter && alignment_enabled {
                    cumulative_align_compute_ms += align_started.elapsed().as_secs_f64() * 1000.0;
                }
                if passed_seed_filter {
                    seed_passed += 1;
                    Self::update_read_length_counts(
                        &mut read_length_counts_seed_passed,
                        normalized_sequence.len(),
                    );
                }
                if let Some(mapping) = &best_mapping {
                    aligned += 1;
                    Self::update_read_length_counts(
                        &mut read_length_counts_aligned,
                        normalized_sequence.len(),
                    );
                    let aligned_target_length_bp = mapping
                        .target_end_offset_0based_exclusive
                        .saturating_sub(mapping.target_start_offset_0based);
                    let target_length_bp = transcript_template_lengths
                        .get(&mapping.transcript_id)
                        .copied()
                        .unwrap_or(aligned_target_length_bp.max(1));
                    let full_length = Self::classify_rna_read_full_length_for_mapping(
                        mapping,
                        target_length_bp,
                        align_config.min_identity_fraction,
                    );
                    if full_length.full_length_exact {
                        Self::update_read_length_counts(
                            &mut read_length_counts_full_length_exact,
                            normalized_sequence.len(),
                        );
                    }
                    if full_length.full_length_near {
                        Self::update_read_length_counts(
                            &mut read_length_counts_full_length_near,
                            normalized_sequence.len(),
                        );
                    }
                    if full_length.full_length_strict {
                        Self::update_read_length_counts(
                            &mut read_length_counts_full_length_strict,
                            normalized_sequence.len(),
                        );
                    }
                    support_aligned_reads = support_aligned_reads.saturating_add(1);
                    Self::accumulate_support_counts_for_mapping(
                        mapping,
                        &splicing,
                        &mut support_exon_counts,
                        &mut support_junction_counts,
                    );
                }
                let hit = RnaReadInterpretationHit {
                    record_index: record.record_index,
                    source_byte_offset: record.source_byte_offset,
                    header_id: record.header_id,
                    sequence: String::from_utf8_lossy(&normalized_sequence).to_string(),
                    read_length_bp: normalized_sequence.len(),
                    tested_kmers,
                    matched_kmers,
                    seed_hit_fraction,
                    weighted_seed_hit_fraction,
                    weighted_matched_kmers,
                    seed_chain_transcript_id: spacing_metrics.transcript_id,
                    seed_chain_support_kmers: spacing_metrics.support_kmers,
                    seed_chain_support_fraction: spacing_metrics.support_fraction,
                    seed_median_transcript_gap: spacing_metrics.median_transcript_gap,
                    seed_transcript_gap_count: spacing_metrics.transcript_gap_count,
                    exon_path_transcript_id: path_inference.transcript_id,
                    transcript_exon_path: path_inference.transcript_exon_path,
                    exon_path: path_inference.path,
                    exon_transitions_confirmed: path_inference.confirmed_transitions,
                    exon_transitions_total: path_inference.total_transitions,
                    reverse_complement_applied,
                    strand_diagnostics: path_inference.strand_diagnostics,
                    origin_class: origin_classification.origin_class,
                    origin_reason: origin_classification.reason,
                    origin_confidence: origin_classification.origin_confidence,
                    strand_confidence: origin_classification.strand_confidence,
                    origin_candidates,
                    perfect_seed_match,
                    passed_seed_filter,
                    msa_eligible: false,
                    msa_eligibility_reason: String::new(),
                    best_mapping,
                    secondary_mappings,
                };
                let mut hit = hit;
                let (msa_eligible, msa_reason) = Self::compute_msa_eligibility(&hit, seed_filter);
                hit.msa_eligible = msa_eligible;
                hit.msa_eligibility_reason = msa_reason;
                Self::retain_top_rna_read_preview_hit(&mut progress_top_hits, &hit);
                Self::retain_top_rna_read_score_hit(&mut guaranteed_score_hits, &hit);
                Self::retain_high_score_bin_rna_read_hit(
                    &mut guaranteed_high_bin_hits,
                    &hit,
                    seed_filter.min_seed_hit_fraction,
                );
                Self::retain_top_rna_read_hit(&mut retained_hits, hit);
                reads_processed = reads_processed.saturating_add(1);
                let should_emit = Self::should_emit_rna_read_progress(
                    reads_processed,
                    last_progress_emit_at.elapsed(),
                    RNA_READ_PROGRESS_UPDATE_EVERY_READS,
                );
                if should_emit {
                    isoform_support_rows =
                        Self::collect_isoform_support_rows(&isoform_support_accumulators);
                    let (mean_len, median_len, p95_len) = Self::summarize_read_lengths(
                        &read_length_counts_all,
                        reads_processed,
                        cumulative_read_bases_processed,
                    );
                    let emit_started = Instant::now();
                    let progress_event =
                        OperationProgress::RnaReadInterpret(RnaReadInterpretProgress {
                            seq_id: seq_id.to_string(),
                            reads_processed,
                            reads_total: 0,
                            read_bases_processed: cumulative_read_bases_processed,
                            mean_read_length_bp: mean_len,
                            median_read_length_bp: median_len,
                            p95_read_length_bp: p95_len,
                            input_bytes_processed,
                            input_bytes_total,
                            seed_passed,
                            aligned,
                            tested_kmers: cumulative_tested_kmers,
                            matched_kmers: cumulative_matched_kmers,
                            seed_compute_ms: cumulative_seed_compute_ms,
                            align_compute_ms: cumulative_align_compute_ms,
                            io_read_ms: cumulative_io_read_ms,
                            fasta_parse_ms: cumulative_fasta_parse_ms,
                            normalize_compute_ms: cumulative_normalize_compute_ms,
                            inference_compute_ms: cumulative_inference_compute_ms,
                            progress_emit_ms: cumulative_progress_emit_ms,
                            update_every_reads: RNA_READ_PROGRESS_UPDATE_EVERY_READS,
                            done: false,
                            bins: bins.clone(),
                            score_density_bins: score_density_bins.clone(),
                            seed_pass_score_density_bins: seed_pass_score_density_bins.clone(),
                            top_hits_preview: Self::collect_rna_read_top_hit_previews(
                                &progress_top_hits,
                            ),
                            transition_support_rows: transition_support_rows.clone(),
                            isoform_support_rows: isoform_support_rows.clone(),
                            mapped_exon_support_frequencies: vec![],
                            mapped_junction_support_frequencies: vec![],
                            mapped_isoform_support_rows: vec![],
                            reads_with_transition_support,
                            transition_confirmations,
                            junction_crossing_seed_bits_indexed,
                            origin_class_counts: origin_class_counts.clone(),
                        });
                    if !on_progress(progress_event) {
                        return Err(EngineError {
                            code: ErrorCode::Internal,
                            message: "RNA-read interpretation cancelled during progress reporting"
                                .to_string(),

                            cause_chain: vec![],
                        });
                    }
                    cumulative_progress_emit_ms += emit_started.elapsed().as_secs_f64() * 1000.0;
                    last_progress_emit_at = Instant::now();
                }
                // Cooperative scheduler yield to keep GUI/event-loop responsiveness while
                // high-throughput mapping saturates available CPU.
                if reads_processed % RNA_READ_COOPERATIVE_YIELD_EVERY_READS == 0 {
                    std::thread::yield_now();
                }
                if let Some(path) = checkpoint_path.as_deref()
                    && reads_processed > 0
                    && reads_processed % checkpoint_every_reads == 0
                {
                    let retained_rows = Self::collect_retained_rna_read_hits_union(
                        &retained_hits,
                        &guaranteed_score_hits,
                        &guaranteed_high_bin_hits,
                    );
                    let checkpoint = RnaReadInterpretCheckpoint {
                        schema: RNA_READ_CHECKPOINT_SCHEMA.to_string(),
                        created_at_unix_ms: Self::now_unix_ms(),
                        report_id: report_id.clone(),
                        report_mode,
                        seq_id: seq_id.to_string(),
                        seed_feature_id,
                        profile,
                        input_path: input_path.to_string(),
                        input_format,
                        scope,
                        origin_mode,
                        target_gene_ids: normalized_target_gene_ids.clone(),
                        roi_seed_capture_enabled,
                        seed_filter: seed_filter.clone(),
                        align_config: align_config.clone(),
                        checkpoint_path: checkpoint_path.clone(),
                        checkpoint_every_reads,
                        reads_processed,
                        read_count_seed_passed: seed_passed,
                        read_count_aligned: aligned,
                        input_bytes_processed,
                        input_bytes_total,
                        cumulative_tested_kmers,
                        cumulative_matched_kmers,
                        cumulative_seed_compute_ms,
                        cumulative_align_compute_ms,
                        cumulative_io_read_ms,
                        cumulative_fasta_parse_ms,
                        cumulative_normalize_compute_ms,
                        cumulative_inference_compute_ms,
                        cumulative_progress_emit_ms,
                        cumulative_read_bases_processed,
                        read_length_counts_all: read_length_counts_all.clone(),
                        read_length_counts_seed_passed: read_length_counts_seed_passed.clone(),
                        read_length_counts_aligned: read_length_counts_aligned.clone(),
                        read_length_counts_full_length_exact: read_length_counts_full_length_exact
                            .clone(),
                        read_length_counts_full_length_near: read_length_counts_full_length_near
                            .clone(),
                        read_length_counts_full_length_strict:
                            read_length_counts_full_length_strict.clone(),
                        support_aligned_reads,
                        support_exon_counts: support_exon_counts.clone(),
                        support_junction_counts: support_junction_counts.clone(),
                        reads_with_transition_support,
                        transition_confirmations,
                        transition_support_rows: transition_support_rows.clone(),
                        isoform_support_accumulators: isoform_support_accumulators.clone(),
                        origin_class_counts: origin_class_counts.clone(),
                        bins: bins.clone(),
                        score_density_bins: score_density_bins.clone(),
                        seed_pass_score_density_bins: seed_pass_score_density_bins.clone(),
                        retained_hits: retained_rows,
                    };
                    Self::write_rna_read_interpret_checkpoint(path, &checkpoint)?;
                }
                Ok(())
            })?;
        input_bytes_processed = final_visit_progress.input_bytes_processed;
        input_bytes_total = final_visit_progress.input_bytes_total;
        let reads_total = final_visit_progress.records_processed;
        let retained_by_rank_count = retained_hits.len();
        let retained_by_rank_record_indices = retained_hits
            .iter()
            .map(|row| row.hit.record_index)
            .collect::<HashSet<_>>();
        let retained_hits = Self::collect_retained_rna_read_hits_union(
            &retained_hits,
            &guaranteed_score_hits,
            &guaranteed_high_bin_hits,
        );
        let retained_hit_count = retained_hits.len();
        let retained_rescue_count = retained_hit_count.saturating_sub(retained_by_rank_count);
        let hits = Self::apply_rna_read_report_mode_to_hits(
            report_mode,
            seed_filter.min_seed_hit_fraction,
            retained_hits.clone(),
        );
        let report_hit_count = hits.len();
        let retained_count_msa_eligible = hits.iter().filter(|hit| hit.msa_eligible).count();
        isoform_support_rows = Self::collect_isoform_support_rows(&isoform_support_accumulators);
        let (mapped_exon_support_frequencies, mapped_junction_support_frequencies) =
            Self::build_rna_read_support_frequencies_from_counts(
                &splicing,
                &support_exon_counts,
                &support_junction_counts,
                support_aligned_reads,
            );
        let mapped_isoform_support_rows =
            Self::collect_mapped_isoform_support_rows(&hits, align_config.min_identity_fraction);
        let (mean_len, median_len, p95_len) = Self::summarize_read_lengths(
            &read_length_counts_all,
            reads_total,
            cumulative_read_bases_processed,
        );
        let final_emit_started = Instant::now();
        let final_progress = OperationProgress::RnaReadInterpret(RnaReadInterpretProgress {
            seq_id: seq_id.to_string(),
            reads_processed: reads_total,
            reads_total,
            read_bases_processed: cumulative_read_bases_processed,
            mean_read_length_bp: mean_len,
            median_read_length_bp: median_len,
            p95_read_length_bp: p95_len,
            input_bytes_processed,
            input_bytes_total,
            seed_passed,
            aligned,
            tested_kmers: cumulative_tested_kmers,
            matched_kmers: cumulative_matched_kmers,
            seed_compute_ms: cumulative_seed_compute_ms,
            align_compute_ms: cumulative_align_compute_ms,
            io_read_ms: cumulative_io_read_ms,
            fasta_parse_ms: cumulative_fasta_parse_ms,
            normalize_compute_ms: cumulative_normalize_compute_ms,
            inference_compute_ms: cumulative_inference_compute_ms,
            progress_emit_ms: cumulative_progress_emit_ms,
            update_every_reads: RNA_READ_PROGRESS_UPDATE_EVERY_READS,
            done: true,
            bins: bins.clone(),
            score_density_bins: score_density_bins.clone(),
            seed_pass_score_density_bins: seed_pass_score_density_bins.clone(),
            top_hits_preview: Self::collect_rna_read_top_hit_previews(&progress_top_hits),
            transition_support_rows: transition_support_rows.clone(),
            isoform_support_rows: isoform_support_rows.clone(),
            mapped_exon_support_frequencies: mapped_exon_support_frequencies.clone(),
            mapped_junction_support_frequencies: mapped_junction_support_frequencies.clone(),
            mapped_isoform_support_rows: mapped_isoform_support_rows.clone(),
            reads_with_transition_support,
            transition_confirmations,
            junction_crossing_seed_bits_indexed,
            origin_class_counts: origin_class_counts.clone(),
        });
        if !on_progress(final_progress) {
            return Err(EngineError {
                code: ErrorCode::Internal,
                message: "RNA-read interpretation cancelled at completion".to_string(),

                cause_chain: vec![],
            });
        }
        let _final_emit_ms = final_emit_started.elapsed().as_secs_f64() * 1000.0;
        if let Some(path) = checkpoint_path.as_deref() {
            let checkpoint = RnaReadInterpretCheckpoint {
                schema: RNA_READ_CHECKPOINT_SCHEMA.to_string(),
                created_at_unix_ms: Self::now_unix_ms(),
                report_id: report_id.clone(),
                report_mode,
                seq_id: seq_id.to_string(),
                seed_feature_id,
                profile,
                input_path: input_path.to_string(),
                input_format,
                scope,
                origin_mode,
                target_gene_ids: normalized_target_gene_ids.clone(),
                roi_seed_capture_enabled,
                seed_filter: seed_filter.clone(),
                align_config: align_config.clone(),
                checkpoint_path: checkpoint_path.clone(),
                checkpoint_every_reads,
                reads_processed: reads_total,
                read_count_seed_passed: seed_passed,
                read_count_aligned: aligned,
                input_bytes_processed,
                input_bytes_total,
                cumulative_tested_kmers,
                cumulative_matched_kmers,
                cumulative_seed_compute_ms,
                cumulative_align_compute_ms,
                cumulative_io_read_ms,
                cumulative_fasta_parse_ms,
                cumulative_normalize_compute_ms,
                cumulative_inference_compute_ms,
                cumulative_progress_emit_ms,
                cumulative_read_bases_processed,
                read_length_counts_all: read_length_counts_all.clone(),
                read_length_counts_seed_passed: read_length_counts_seed_passed.clone(),
                read_length_counts_aligned: read_length_counts_aligned.clone(),
                read_length_counts_full_length_exact: read_length_counts_full_length_exact.clone(),
                read_length_counts_full_length_near: read_length_counts_full_length_near.clone(),
                read_length_counts_full_length_strict: read_length_counts_full_length_strict
                    .clone(),
                support_aligned_reads,
                support_exon_counts: support_exon_counts.clone(),
                support_junction_counts: support_junction_counts.clone(),
                reads_with_transition_support,
                transition_confirmations,
                transition_support_rows: transition_support_rows.clone(),
                isoform_support_accumulators: isoform_support_accumulators.clone(),
                origin_class_counts: origin_class_counts.clone(),
                bins: bins.clone(),
                score_density_bins: score_density_bins.clone(),
                seed_pass_score_density_bins: seed_pass_score_density_bins.clone(),
                retained_hits: retained_hits.clone(),
            };
            Self::write_rna_read_interpret_checkpoint(path, &checkpoint)?;
        }

        let mut warnings = origin_mode_warnings;
        if !alignment_enabled {
            warnings.push(
                "phase-1 profile runs seed filtering only; alignment is deferred to a later pass"
                    .to_string(),
            );
        }
        warnings.push(
            "phase-1 seed filtering hashes full read span for every read; short/long window knobs are compatibility fields and currently have no effect"
                .to_string(),
        );
        warnings.push(format!(
            "seed-pass gate: raw>={:.3} and weighted>={:.3} and unique_matched_kmers>={} and chain_consistency>={:.2} and median_transcript_gap<={:.2} and confirmed_transitions>={} and transition_fraction>={:.2}",
            seed_filter.min_seed_hit_fraction,
            seed_filter.min_weighted_seed_hit_fraction,
            seed_filter.min_unique_matched_kmers,
            seed_filter.min_chain_consistency_fraction,
            seed_filter.max_median_transcript_gap,
            seed_filter.min_confirmed_exon_transitions,
            seed_filter.min_transition_support_fraction,
        ));
        if reads_total > retained_hit_count {
            warnings.push(format!(
                "retained_hits={} out of total_reads={} (baseline top {} by retention rank, guaranteed top {} by phase-1 score, and guaranteed highest {} score-density bins at/above min_hit={:.3})",
                retained_hit_count,
                reads_total,
                RNA_READ_RETAINED_HITS_MAX,
                RNA_READ_RETAINED_TOP_SCORE_GUARANTEE_COUNT,
                RNA_READ_RETAINED_HIGH_SCORE_BIN_GUARANTEE_COUNT,
                seed_filter.min_seed_hit_fraction,
            ));
        }
        if retained_rescue_count > 0 {
            let high_bin_rescue_count = guaranteed_high_bin_hits
                .keys()
                .filter(|record_index| !retained_by_rank_record_indices.contains(record_index))
                .count();
            warnings.push(format!(
                "retention rescue kept {} additional read(s) beyond the baseline top-{} set ({} via high-score bins; overlap with top-score guarantees is possible)",
                retained_rescue_count,
                RNA_READ_RETAINED_HITS_MAX,
                high_bin_rescue_count
            ));
        }
        if report_mode == RnaReadReportMode::SeedPassedOnly {
            warnings.push(format!(
                "report_mode=seed_passed_only kept {} of {} retained hits (composite seed-pass rows plus retained rows at or above raw min_hit={:.3})",
                report_hit_count,
                retained_hit_count,
                seed_filter.min_seed_hit_fraction,
            ));
        }

        Ok(RnaReadInterpretationReport {
            schema: RNA_READ_REPORT_SCHEMA.to_string(),
            report_id,
            report_mode,
            seq_id: seq_id.to_string(),
            source_sequence_sha256: Some(crate::digest_utils::sha256_prefixed_bytes(
                dna.forward_bytes(),
            )),
            coordinate_space: gentle_protocol::RNA_READ_LOADED_SEQUENCE_COORDINATE_SPACE
                .to_string(),
            coordinate_convention: gentle_protocol::RNA_READ_LOADED_SEQUENCE_COORDINATE_CONVENTION
                .to_string(),
            seed_feature_id,
            generated_at_unix_ms: Self::now_unix_ms(),
            op_id: None,
            run_id: None,
            profile,
            input_path: input_path.to_string(),
            input_format,
            scope,
            origin_mode,
            target_gene_ids: normalized_target_gene_ids,
            exonic_part_bins,
            roi_seed_capture_enabled,
            checkpoint_path,
            checkpoint_every_reads,
            resumed_from_checkpoint,
            seed_filter: seed_filter.clone(),
            align_config: align_config.clone(),
            read_count_total: reads_total,
            read_count_seed_passed: seed_passed,
            read_count_aligned: aligned,
            read_length_counts_all,
            read_length_counts_seed_passed,
            read_length_counts_aligned,
            read_length_counts_full_length_exact,
            read_length_counts_full_length_near,
            read_length_counts_full_length_strict,
            retained_count_msa_eligible,
            warnings,
            hits,
            exon_support_frequencies: mapped_exon_support_frequencies,
            junction_support_frequencies: mapped_junction_support_frequencies,
            transition_support_rows,
            isoform_support_rows,
            mapped_isoform_support_rows,
            origin_class_counts,
            score_density_bins,
            seed_pass_score_density_bins,
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{dna_sequence::DNAsequence, feature_expert::SplicingRange};

    fn range(start_1based: usize, end_1based: usize) -> SplicingRange {
        SplicingRange {
            start_1based,
            end_1based,
        }
    }

    fn test_rna_read_hit(
        record_index: usize,
        seed_hit_fraction: f64,
        passed_seed_filter: bool,
    ) -> RnaReadInterpretationHit {
        RnaReadInterpretationHit {
            record_index,
            header_id: format!("read_{record_index}"),
            sequence: "ACGTACGT".to_string(),
            read_length_bp: 8,
            tested_kmers: 64,
            matched_kmers: (seed_hit_fraction * 64.0).round() as usize,
            seed_hit_fraction,
            weighted_seed_hit_fraction: seed_hit_fraction,
            weighted_matched_kmers: seed_hit_fraction * 64.0,
            passed_seed_filter,
            ..RnaReadInterpretationHit::default()
        }
    }

    fn test_mapping(transcript_id: &str) -> RnaReadMappingHit {
        RnaReadMappingHit {
            transcript_feature_id: 7,
            transcript_id: transcript_id.to_string(),
            transcript_label: transcript_id.to_string(),
            strand: "+".to_string(),
            query_start_0based: 0,
            query_end_0based_exclusive: 100,
            target_start_1based: 1,
            target_end_1based: 100,
            target_start_offset_0based: 0,
            target_end_offset_0based_exclusive: 100,
            matches: 98,
            mismatches: 2,
            score: 96,
            identity_fraction: 0.98,
            query_coverage_fraction: 0.95,
            ..RnaReadMappingHit::default()
        }
    }

    fn triage_thresholds() -> RnaReadIsoformTriageThresholds {
        RnaReadIsoformTriageThresholds {
            min_identity_fraction: 0.90,
            min_query_coverage_fraction: 0.80,
            min_confirmed_transition_fraction: 0.75,
            max_secondary_mappings: 0,
        }
    }

    #[test]
    fn classify_isoform_triage_confirmed_requires_consistent_transcript_evidence() {
        let mut hit = test_rna_read_hit(0, 0.95, true);
        hit.origin_class = RnaReadOriginClass::TargetCoherent;
        hit.seed_chain_transcript_id = "TP73-201".to_string();
        hit.exon_path_transcript_id = "TP73-201".to_string();
        hit.exon_transitions_confirmed = 3;
        hit.exon_transitions_total = 3;
        hit.best_mapping = Some(test_mapping("TP73-201"));

        let (bin, reason) =
            GentleEngine::classify_rna_read_isoform_triage_hit(&hit, triage_thresholds());

        assert_eq!(bin, RnaReadIsoformTriageBin::KnownIsoformConfirmed);
        assert!(reason.contains("gates agree"));
    }

    #[test]
    fn classify_isoform_triage_conflicting_known_transcripts_as_ambiguous() {
        let mut hit = test_rna_read_hit(0, 0.95, true);
        hit.origin_class = RnaReadOriginClass::TargetCoherent;
        hit.seed_chain_transcript_id = "TP73-201".to_string();
        hit.exon_path_transcript_id = "TP73-202".to_string();
        hit.exon_transitions_confirmed = 3;
        hit.exon_transitions_total = 3;
        hit.best_mapping = Some(test_mapping("TP73-201"));

        let (bin, reason) =
            GentleEngine::classify_rna_read_isoform_triage_hit(&hit, triage_thresholds());

        assert_eq!(bin, RnaReadIsoformTriageBin::KnownIsoformAmbiguous);
        assert!(reason.contains("not unique"));
    }

    #[test]
    fn classify_isoform_triage_avoids_novel_label_for_unmapped_gene_supported_read() {
        let mut hit = test_rna_read_hit(0, 0.95, true);
        hit.origin_class = RnaReadOriginClass::TargetPartialLocalBlock;

        let (bin, reason) =
            GentleEngine::classify_rna_read_isoform_triage_hit(&hit, triage_thresholds());

        assert_eq!(bin, RnaReadIsoformTriageBin::GeneSupportedNoIsoformCall);
        assert!(reason.contains("no phase-2 transcript alignment"));
    }

    #[test]
    fn mapped_isoform_support_rows_accumulate_triage_bins_with_priority() {
        let mut confirmed = test_rna_read_hit(0, 0.95, true);
        confirmed.origin_class = RnaReadOriginClass::TargetCoherent;
        confirmed.seed_chain_transcript_id = "TP73-201".to_string();
        confirmed.exon_path_transcript_id = "TP73-201".to_string();
        confirmed.exon_transitions_confirmed = 3;
        confirmed.exon_transitions_total = 3;
        confirmed.best_mapping = Some(test_mapping("TP73-201"));

        let mut ambiguous = test_rna_read_hit(1, 0.95, true);
        ambiguous.origin_class = RnaReadOriginClass::TargetCoherent;
        ambiguous.seed_chain_transcript_id = "TP73-201".to_string();
        ambiguous.exon_path_transcript_id = "TP73-202".to_string();
        ambiguous.exon_transitions_confirmed = 3;
        ambiguous.exon_transitions_total = 3;
        ambiguous.best_mapping = Some(test_mapping("TP73-201"));

        let mut off_target = test_rna_read_hit(2, 0.95, true);
        off_target.origin_class = RnaReadOriginClass::BackgroundLikely;
        off_target.best_mapping = Some(test_mapping("TP73-202"));

        let rows = GentleEngine::collect_mapped_isoform_support_rows(
            &[confirmed, ambiguous, off_target],
            0.90,
        );

        let tp73_201 = rows
            .iter()
            .find(|row| row.transcript_id == "TP73-201")
            .expect("TP73-201 row");
        assert_eq!(tp73_201.aligned_read_count, 2);
        assert_eq!(
            tp73_201
                .triage_bin_counts
                .get(RnaReadIsoformTriageBin::KnownIsoformConfirmed.as_str()),
            Some(&1)
        );
        assert_eq!(
            tp73_201
                .triage_bin_counts
                .get(RnaReadIsoformTriageBin::KnownIsoformAmbiguous.as_str()),
            Some(&1)
        );
        assert_eq!(
            tp73_201.dominant_triage_bin,
            Some(RnaReadIsoformTriageBin::KnownIsoformConfirmed)
        );

        let tp73_202 = rows
            .iter()
            .find(|row| row.transcript_id == "TP73-202")
            .expect("TP73-202 row");
        assert_eq!(
            tp73_202.dominant_triage_bin,
            Some(RnaReadIsoformTriageBin::OffTargetOrBadSeed)
        );
    }

    fn feed_retention_trackers(
        retained_hits: &mut BinaryHeap<RetainedRnaReadHit>,
        guaranteed_score_hits: &mut BinaryHeap<RetainedRnaReadScoreHit>,
        guaranteed_high_bin_hits: &mut BTreeMap<usize, RnaReadInterpretationHit>,
        hit: RnaReadInterpretationHit,
        min_seed_hit_fraction: f64,
    ) {
        GentleEngine::retain_top_rna_read_score_hit(guaranteed_score_hits, &hit);
        GentleEngine::retain_high_score_bin_rna_read_hit(
            guaranteed_high_bin_hits,
            &hit,
            min_seed_hit_fraction,
        );
        GentleEngine::retain_top_rna_read_hit(retained_hits, hit);
    }

    #[test]
    fn make_transcript_template_reverse_strand_uses_reverse_complemented_exon_concat() {
        let dna = DNAsequence::from_sequence("AACCGGTT").expect("sequence");
        let lane = SplicingTranscriptLane {
            transcript_feature_id: 73,
            transcript_id: "tp73_tx".to_string(),
            label: "TP73 transcript".to_string(),
            strand: "-".to_string(),
            exons: vec![range(1, 2), range(5, 6)],
            exon_cds_phases: vec![],
            introns: vec![range(3, 4)],
            has_target_feature: true,
        };

        let template = GentleEngine::make_transcript_template(&dna, &lane, 2);

        assert_eq!(String::from_utf8_lossy(&template.sequence), "CCTT");
        assert_eq!(template.genomic_positions_1based, vec![6, 5, 2, 1]);

        let rows = GentleEngine::collect_rna_seed_hash_catalog_rows(&[template], 2);
        assert!(rows.iter().any(|row| {
            row.strand == "-"
                && row.kmer_sequence == "CC"
                && row.template_offset_0based == 0
                && row.genomic_pos_1based == 6
        }));
    }

    #[test]
    fn seed_hash_template_audit_rows_expose_exact_template_sequence_and_orientation() {
        let template = SplicingTranscriptTemplate {
            transcript_feature_id: 73,
            transcript_id: "tp73_tx".to_string(),
            transcript_label: "TP73 transcript".to_string(),
            strand: "-".to_string(),
            sequence: b"CCTT".to_vec(),
            genomic_positions_1based: vec![6, 5, 2, 1],
            transcript_local_exon_ordinals: vec![1, 1, 2, 2],
            kmer_positions: HashMap::new(),
        };

        let rows = GentleEngine::collect_rna_seed_hash_template_audit_rows(&[template]);
        assert_eq!(rows.len(), 1);
        let row = &rows[0];
        assert_eq!(row.transcript_feature_id, 73);
        assert_eq!(row.transcript_id, "tp73_tx");
        assert_eq!(row.strand, "-");
        assert_eq!(row.template_sequence, "CCTT");
        assert_eq!(row.template_length_bp, 4);
        assert_eq!(row.template_first_genomic_pos_1based, 6);
        assert_eq!(row.template_last_genomic_pos_1based, 1);
        assert!(row.reverse_complemented_from_genome);
    }

    #[test]
    fn retained_hit_union_keeps_top_phase1_scores_beyond_retention_cap() {
        let mut retained_hits = BinaryHeap::<RetainedRnaReadHit>::new();
        let mut guaranteed_score_hits = BinaryHeap::<RetainedRnaReadScoreHit>::new();
        let mut guaranteed_high_bin_hits = BTreeMap::<usize, RnaReadInterpretationHit>::new();
        let min_seed_hit_fraction = 0.30;

        for record_index in 0..RNA_READ_RETAINED_HITS_MAX {
            feed_retention_trackers(
                &mut retained_hits,
                &mut guaranteed_score_hits,
                &mut guaranteed_high_bin_hits,
                test_rna_read_hit(record_index, 0.31, true),
                min_seed_hit_fraction,
            );
        }

        let rescued = test_rna_read_hit(99_999, 0.49, false);
        assert!(
            !GentleEngine::should_guarantee_rna_read_hit_by_high_score_bin(
                &rescued,
                min_seed_hit_fraction
            ),
            "0.49 should stay below the high-score-bin rescue band at the default threshold"
        );
        feed_retention_trackers(
            &mut retained_hits,
            &mut guaranteed_score_hits,
            &mut guaranteed_high_bin_hits,
            rescued.clone(),
            min_seed_hit_fraction,
        );

        let retained = GentleEngine::collect_retained_rna_read_hits_union(
            &retained_hits,
            &guaranteed_score_hits,
            &guaranteed_high_bin_hits,
        );

        assert_eq!(retained.len(), RNA_READ_RETAINED_HITS_MAX + 1);
        assert!(
            retained
                .iter()
                .any(|hit| hit.record_index == rescued.record_index)
        );
    }

    #[test]
    fn retained_hit_union_keeps_high_score_bin_rows_even_when_not_top_2000_scores() {
        let mut retained_hits = BinaryHeap::<RetainedRnaReadHit>::new();
        let mut guaranteed_score_hits = BinaryHeap::<RetainedRnaReadScoreHit>::new();
        let mut guaranteed_high_bin_hits = BTreeMap::<usize, RnaReadInterpretationHit>::new();
        let min_seed_hit_fraction = 0.30;

        for record_index in 0..RNA_READ_RETAINED_HITS_MAX {
            feed_retention_trackers(
                &mut retained_hits,
                &mut guaranteed_score_hits,
                &mut guaranteed_high_bin_hits,
                test_rna_read_hit(record_index, 0.95, true),
                min_seed_hit_fraction,
            );
        }

        let rescued = test_rna_read_hit(100_000, 0.79, false);
        assert!(
            GentleEngine::should_guarantee_rna_read_hit_by_high_score_bin(
                &rescued,
                min_seed_hit_fraction
            ),
            "0.79 should be rescued because it sits in one of the highest score-density bins above threshold"
        );
        feed_retention_trackers(
            &mut retained_hits,
            &mut guaranteed_score_hits,
            &mut guaranteed_high_bin_hits,
            rescued.clone(),
            min_seed_hit_fraction,
        );

        let retained = GentleEngine::collect_retained_rna_read_hits_union(
            &retained_hits,
            &guaranteed_score_hits,
            &guaranteed_high_bin_hits,
        );

        assert_eq!(retained.len(), RNA_READ_RETAINED_HITS_MAX + 1);
        assert!(
            retained
                .iter()
                .any(|hit| hit.record_index == rescued.record_index)
        );
    }

    #[test]
    fn classify_rna_read_full_length_boundaries_are_deterministic() {
        let exact = GentleEngine::classify_rna_read_full_length(0, 100, 100, 0.95, 0.90);
        assert!(exact.full_length_exact);
        assert!(exact.full_length_near);
        assert!(exact.full_length_strict);
        assert!((exact.target_coverage_fraction - 1.0).abs() <= f64::EPSILON);

        let near_strict = GentleEngine::classify_rna_read_full_length(0, 95, 100, 0.95, 0.90);
        assert!(!near_strict.full_length_exact);
        assert!(near_strict.full_length_near);
        assert!(near_strict.full_length_strict);

        let exact_not_strict = GentleEngine::classify_rna_read_full_length(0, 100, 100, 0.80, 0.90);
        assert!(exact_not_strict.full_length_exact);
        assert!(exact_not_strict.full_length_near);
        assert!(!exact_not_strict.full_length_strict);

        let partial = GentleEngine::classify_rna_read_full_length(10, 70, 100, 0.95, 0.90);
        assert!(!partial.full_length_exact);
        assert!(!partial.full_length_near);
        assert!(!partial.full_length_strict);
    }

    #[test]
    fn auto_bin_read_length_counts_respects_bin_budget_and_totals() {
        let mut counts = vec![0u64; 120];
        for len_bp in 100..110 {
            counts[len_bp] = 1;
        }
        let bins = GentleEngine::auto_bin_read_length_counts(&counts, 4);
        assert_eq!(bins.len(), 4);
        assert_eq!(bins[0], (100, 102, 3));
        assert_eq!(bins[1], (103, 105, 3));
        assert_eq!(bins[2], (106, 108, 3));
        assert_eq!(bins[3], (109, 109, 1));
        assert_eq!(
            bins.iter().map(|(_, _, count)| *count).sum::<u64>(),
            10,
            "auto-binning must preserve total read count",
        );
    }

    #[test]
    fn read_length_histograms_split_all_seed_aligned_and_full_length_subsets() {
        let mapping_exact_strict = RnaReadMappingHit {
            transcript_id: "TX".to_string(),
            target_start_offset_0based: 0,
            target_end_offset_0based_exclusive: 100,
            identity_fraction: 0.99,
            ..RnaReadMappingHit::default()
        };
        let mapping_near_strict = RnaReadMappingHit {
            transcript_id: "TX".to_string(),
            target_start_offset_0based: 0,
            target_end_offset_0based_exclusive: 95,
            identity_fraction: 0.96,
            ..RnaReadMappingHit::default()
        };
        let mapping_partial = RnaReadMappingHit {
            transcript_id: "TX".to_string(),
            target_start_offset_0based: 0,
            target_end_offset_0based_exclusive: 70,
            identity_fraction: 0.95,
            ..RnaReadMappingHit::default()
        };
        let mapping_exact_low_identity = RnaReadMappingHit {
            transcript_id: "TX".to_string(),
            target_start_offset_0based: 0,
            target_end_offset_0based_exclusive: 100,
            identity_fraction: 0.75,
            ..RnaReadMappingHit::default()
        };
        let hits = vec![
            RnaReadInterpretationHit {
                read_length_bp: 100,
                passed_seed_filter: false,
                best_mapping: None,
                ..RnaReadInterpretationHit::default()
            },
            RnaReadInterpretationHit {
                read_length_bp: 101,
                passed_seed_filter: true,
                best_mapping: None,
                ..RnaReadInterpretationHit::default()
            },
            RnaReadInterpretationHit {
                read_length_bp: 102,
                passed_seed_filter: true,
                best_mapping: Some(mapping_exact_strict),
                ..RnaReadInterpretationHit::default()
            },
            RnaReadInterpretationHit {
                read_length_bp: 103,
                passed_seed_filter: true,
                best_mapping: Some(mapping_near_strict),
                ..RnaReadInterpretationHit::default()
            },
            RnaReadInterpretationHit {
                read_length_bp: 104,
                passed_seed_filter: true,
                best_mapping: Some(mapping_partial),
                ..RnaReadInterpretationHit::default()
            },
            RnaReadInterpretationHit {
                read_length_bp: 105,
                passed_seed_filter: true,
                best_mapping: Some(mapping_exact_low_identity),
                ..RnaReadInterpretationHit::default()
            },
        ];

        let all = GentleEngine::collect_read_length_counts_for_hits(&hits, |_| true);
        let seed_passed =
            GentleEngine::collect_read_length_counts_for_hits(&hits, |hit| hit.passed_seed_filter);
        let aligned = GentleEngine::collect_read_length_counts_for_hits(&hits, |hit| {
            hit.best_mapping.is_some()
        });

        let mut full_exact = vec![0u64; 1];
        let mut full_near = vec![0u64; 1];
        let mut full_strict = vec![0u64; 1];
        for hit in hits.iter().filter(|hit| hit.best_mapping.is_some()) {
            let mapping = hit.best_mapping.as_ref().expect("checked");
            let class = GentleEngine::classify_rna_read_full_length_for_mapping(mapping, 100, 0.90);
            if class.full_length_exact {
                GentleEngine::update_read_length_counts(&mut full_exact, hit.read_length_bp);
            }
            if class.full_length_near {
                GentleEngine::update_read_length_counts(&mut full_near, hit.read_length_bp);
            }
            if class.full_length_strict {
                GentleEngine::update_read_length_counts(&mut full_strict, hit.read_length_bp);
            }
        }

        assert_eq!(GentleEngine::sum_read_length_counts(&all), 6);
        assert_eq!(GentleEngine::sum_read_length_counts(&seed_passed), 5);
        assert_eq!(GentleEngine::sum_read_length_counts(&aligned), 4);
        assert_eq!(GentleEngine::sum_read_length_counts(&full_exact), 2);
        assert_eq!(GentleEngine::sum_read_length_counts(&full_near), 3);
        assert_eq!(GentleEngine::sum_read_length_counts(&full_strict), 2);
        assert_eq!(all.get(100).copied().unwrap_or(0), 1);
        assert_eq!(seed_passed.get(101).copied().unwrap_or(0), 1);
        assert_eq!(aligned.get(104).copied().unwrap_or(0), 1);
        assert_eq!(full_exact.get(105).copied().unwrap_or(0), 1);
        assert_eq!(full_near.get(103).copied().unwrap_or(0), 1);
        assert_eq!(full_strict.get(103).copied().unwrap_or(0), 1);
    }

    #[test]
    fn report_and_checkpoint_deserialize_with_missing_length_histograms() {
        let report: RnaReadInterpretationReport =
            serde_json::from_str("{\"report_id\":\"legacy\",\"seq_id\":\"seq\"}")
                .expect("legacy report json should deserialize");
        assert!(
            report.read_length_counts_all.is_empty()
                && report.read_length_counts_seed_passed.is_empty()
                && report.read_length_counts_aligned.is_empty()
                && report.read_length_counts_full_length_exact.is_empty()
                && report.read_length_counts_full_length_near.is_empty()
                && report.read_length_counts_full_length_strict.is_empty()
        );

        let checkpoint: RnaReadInterpretCheckpoint =
            serde_json::from_str("{\"report_id\":\"legacy\"}")
                .expect("legacy checkpoint json should deserialize");
        assert!(
            checkpoint.read_length_counts_all.is_empty()
                && checkpoint.read_length_counts_seed_passed.is_empty()
                && checkpoint.read_length_counts_aligned.is_empty()
                && checkpoint.read_length_counts_full_length_exact.is_empty()
                && checkpoint.read_length_counts_full_length_near.is_empty()
                && checkpoint.read_length_counts_full_length_strict.is_empty()
        );
    }

    #[test]
    fn detail_summary_mentions_full_length_and_length_bins() {
        let report = RnaReadInterpretationReport {
            report_id: "r1".to_string(),
            seq_id: "seq1".to_string(),
            read_count_total: 10,
            read_count_seed_passed: 8,
            read_count_aligned: 6,
            retained_count_msa_eligible: 4,
            read_length_counts_all: vec![0, 0, 1, 2],
            read_length_counts_seed_passed: vec![0, 0, 0, 2],
            read_length_counts_aligned: vec![0, 0, 0, 1],
            read_length_counts_full_length_exact: vec![0, 0, 0, 1],
            read_length_counts_full_length_near: vec![0, 0, 0, 2],
            read_length_counts_full_length_strict: vec![0, 0, 0, 1],
            ..RnaReadInterpretationReport::default()
        };
        let summary = GentleEngine::format_rna_read_report_detail_summary(&report);
        assert!(summary.contains("full_length(exact/near/strict)="));
        assert!(summary.contains("len_bp_bins(all|seed|aligned|exact|near|strict)="));
    }
}
