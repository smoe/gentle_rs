//! Deterministic, read-only screens for explicitly supplied DNA candidates.
//!
//! The result is a bounded no-hit receipt, never a claim of biological neutrality.

use crate::{
    digest_utils::{canonical_json_string, sha256_prefixed_str},
    engine::{EngineError, GentleEngine},
};
use gentle_protocol::negative_design::{
    CATALOG_CONTENT_SCHEMA, NegativeDesignCatalogBinding, NegativeDesignCatalogReceipt,
    NegativeDesignGcAssessment, NegativeDesignMotifFinding, NegativeDesignPolicy,
    NegativeDesignPreviewReport, NegativeDesignPreviewRequest, NegativeDesignRuleFinding,
    NegativeDesignRuleKind, NegativeDesignStatus, NegativeDesignStrand, NegativeDesignTarget,
    NegativeDesignTopology, REPORT_SCHEMA, REQUEST_SCHEMA,
};
use serde_json::json;
use std::collections::BTreeSet;

const MAX_SEQUENCE_BP: usize = 100_000;
const MAX_CATALOGS: usize = 16;
const MAX_MOTIFS: usize = 64;
const MAX_MOTIF_BP: usize = 64;
const MAX_REPORTED_FINDINGS: usize = 4_096;
const MAX_TANDEM_UNIT_BP: usize = 12;
const MAX_TANDEM_COPIES: usize = 16;
const MAX_SCAN_WORK: u64 = 50_000_000;

#[derive(Clone)]
struct Candidate {
    id: String,
    sequence: String,
    topology: NegativeDesignTopology,
}

/// Own only the requested source and policy while a preview runs off the UI thread.
pub(crate) struct PreparedNegativeDesign {
    request: NegativeDesignPreviewRequest,
    candidate: Candidate,
}

impl PreparedNegativeDesign {
    #[cfg(feature = "desktop-gui")]
    pub(crate) fn candidate_sha256(&self) -> String {
        sha256_prefixed_str(&self.candidate.sequence)
    }

    pub(crate) fn run(self) -> Result<NegativeDesignPreviewReport, EngineError> {
        scan_candidate(self.request, self.candidate)
    }
}

fn mask(base: u8) -> Option<u8> {
    Some(match base {
        b'A' => 1,
        b'C' => 2,
        b'G' => 4,
        b'T' => 8,
        b'R' => 5,
        b'Y' => 10,
        b'S' => 6,
        b'W' => 9,
        b'K' => 12,
        b'M' => 3,
        b'B' => 14,
        b'D' => 13,
        b'H' => 11,
        b'V' => 7,
        b'N' => 15,
        _ => return None,
    })
}

fn complement(value: u8) -> u8 {
    ((value & 1) << 3) | ((value & 2) << 1) | ((value & 4) >> 1) | ((value & 8) >> 3)
}

fn normalize_candidate(raw: &str) -> Result<String, EngineError> {
    let sequence = raw
        .chars()
        .filter(|value| !value.is_ascii_whitespace())
        .map(|value| value.to_ascii_uppercase())
        .collect::<String>();
    if sequence.is_empty()
        || sequence.len() > MAX_SEQUENCE_BP
        || !sequence
            .bytes()
            .all(|base| matches!(base, b'A' | b'C' | b'G' | b'T'))
    {
        return Err(EngineError::invalid_input(format!(
            "Negative-design preview requires 1..={MAX_SEQUENCE_BP} unambiguous A/C/G/T bases"
        )));
    }
    Ok(sequence)
}

pub(crate) fn catalog_content_sha256(
    catalog: &NegativeDesignCatalogBinding,
) -> Result<String, EngineError> {
    let content = json!({
        "schema": CATALOG_CONTENT_SCHEMA,
        "catalog_id": catalog.catalog_id,
        "version": catalog.version,
        "kind": catalog.kind,
        "motifs": catalog.motifs,
    });
    canonical_json_string(&content)
        .map(|value| sha256_prefixed_str(&value))
        .map_err(|error| EngineError::internal(format!("Could not hash motif catalog: {error}")))
}

fn validate_policy(policy: &NegativeDesignPolicy, sequence_len: usize) -> Result<(), EngineError> {
    if policy.policy_id.trim().is_empty() {
        return Err(EngineError::invalid_input(
            "Negative-design policy_id is required",
        ));
    }
    if policy.max_reported_findings == 0 || policy.max_reported_findings > MAX_REPORTED_FINDINGS {
        return Err(EngineError::invalid_input(format!(
            "max_reported_findings requires 1..={MAX_REPORTED_FINDINGS}"
        )));
    }
    if policy.catalogs.len() > MAX_CATALOGS {
        return Err(EngineError::invalid_input(format!(
            "Negative-design preview admits at most {MAX_CATALOGS} catalogs"
        )));
    }
    let mut catalog_ids = BTreeSet::new();
    let mut motif_count = 0usize;
    for catalog in &policy.catalogs {
        if catalog.catalog_id.trim().is_empty()
            || catalog.version.trim().is_empty()
            || !catalog_ids.insert(catalog.catalog_id.as_str())
        {
            return Err(EngineError::invalid_input(
                "Catalog IDs and versions must be non-empty and catalog IDs unique",
            ));
        }
        let expected = catalog_content_sha256(catalog)?;
        if catalog.content_sha256 != expected {
            return Err(EngineError::invalid_input(format!(
                "Catalog '{}' content hash mismatch: expected {expected}",
                catalog.catalog_id
            )));
        }
        let mut motif_ids = BTreeSet::new();
        for motif in &catalog.motifs {
            motif_count += 1;
            if motif.id.trim().is_empty()
                || motif.label.trim().is_empty()
                || !motif_ids.insert(motif.id.as_str())
                || motif.pattern_iupac.is_empty()
                || motif.pattern_iupac.len() > MAX_MOTIF_BP
                || motif.pattern_iupac.len() > sequence_len
                || !motif.pattern_iupac.bytes().all(|base| mask(base).is_some())
            {
                return Err(EngineError::invalid_input(format!(
                    "Catalog '{}' contains an invalid, duplicate or overlong motif",
                    catalog.catalog_id
                )));
            }
        }
    }
    if motif_count > MAX_MOTIFS {
        return Err(EngineError::invalid_input(format!(
            "Negative-design preview admits at most {MAX_MOTIFS} motifs"
        )));
    }
    if let Some(bounds) = &policy.rules.gc_content
        && (bounds.min_basis_points > bounds.max_basis_points || bounds.max_basis_points > 10_000)
    {
        return Err(EngineError::invalid_input(
            "GC bounds require inclusive ordered basis points in 0..=10000",
        ));
    }
    if policy.rules.max_homopolymer_bp == Some(0) {
        return Err(EngineError::invalid_input(
            "max_homopolymer_bp must be positive when supplied",
        ));
    }
    if let Some(rule) = &policy.rules.tandem_repeat {
        if !(2..=MAX_TANDEM_UNIT_BP).contains(&rule.max_unit_bp)
            || !(2..=MAX_TANDEM_COPIES).contains(&rule.min_copies)
        {
            return Err(EngineError::invalid_input(format!(
                "Tandem repeats require max_unit_bp 2..={MAX_TANDEM_UNIT_BP} and min_copies 2..={MAX_TANDEM_COPIES}"
            )));
        }
        let unit_sum = (2..=rule.max_unit_bp).sum::<usize>() as u64;
        let work = sequence_len as u64 * rule.min_copies as u64 * unit_sum;
        if work > MAX_SCAN_WORK {
            return Err(EngineError::invalid_input(format!(
                "Tandem-repeat scan work {work} exceeds {MAX_SCAN_WORK}"
            )));
        }
    }
    if motif_count == 0
        && policy.rules.max_homopolymer_bp.is_none()
        && policy.rules.tandem_repeat.is_none()
        && policy.rules.gc_content.is_none()
    {
        return Err(EngineError::invalid_input(
            "Negative-design preview requires at least one bound motif or explicit rule",
        ));
    }
    let motif_work = policy
        .catalogs
        .iter()
        .flat_map(|catalog| &catalog.motifs)
        .map(|motif| sequence_len as u64 * motif.pattern_iupac.len() as u64 * 2)
        .sum::<u64>();
    if motif_work > MAX_SCAN_WORK {
        return Err(EngineError::invalid_input(format!(
            "Motif scan work {motif_work} exceeds {MAX_SCAN_WORK}"
        )));
    }
    Ok(())
}

fn base_at(sequence: &[u8], index: usize, topology: NegativeDesignTopology) -> Option<u8> {
    match topology {
        NegativeDesignTopology::Linear => sequence.get(index).copied(),
        NegativeDesignTopology::Circular => Some(sequence[index % sequence.len()]),
    }
}

fn motif_fits(
    sequence: &[u8],
    start: usize,
    pattern: &[u8],
    topology: NegativeDesignTopology,
) -> bool {
    pattern.iter().enumerate().all(|(offset, allowed)| {
        base_at(sequence, start + offset, topology)
            .and_then(mask)
            .is_some_and(|candidate| candidate & allowed != 0)
    })
}

fn scan_motifs(
    sequence: &[u8],
    topology: NegativeDesignTopology,
    policy: &NegativeDesignPolicy,
    reported: &mut Vec<NegativeDesignMotifFinding>,
) -> (usize, u64) {
    let mut total = 0usize;
    let mut evaluated = 0u64;
    for catalog in &policy.catalogs {
        for motif in &catalog.motifs {
            let forward = motif
                .pattern_iupac
                .bytes()
                .map(mask)
                .map(Option::unwrap)
                .collect::<Vec<_>>();
            let reverse = forward
                .iter()
                .rev()
                .map(|value| complement(*value))
                .collect::<Vec<_>>();
            let starts = match topology {
                NegativeDesignTopology::Linear => sequence.len() - forward.len() + 1,
                NegativeDesignTopology::Circular => sequence.len(),
            };
            for start in 0..starts {
                let forward_hit = motif.strand != NegativeDesignStrand::Reverse
                    && motif_fits(sequence, start, &forward, topology);
                let reverse_hit = motif.strand != NegativeDesignStrand::Forward
                    && motif_fits(sequence, start, &reverse, topology);
                evaluated += match motif.strand {
                    NegativeDesignStrand::Forward | NegativeDesignStrand::Reverse => 1,
                    NegativeDesignStrand::Both if forward == reverse => 1,
                    NegativeDesignStrand::Both => 2,
                };
                let mut record = |strand| {
                    total += 1;
                    if reported.len() < policy.max_reported_findings {
                        reported.push(NegativeDesignMotifFinding {
                            catalog_id: catalog.catalog_id.clone(),
                            motif_id: motif.id.clone(),
                            motif_label: motif.label.clone(),
                            pattern_iupac: motif.pattern_iupac.clone(),
                            strand,
                            start_0based: start,
                            end_0based_exclusive_unwrapped: start + forward.len(),
                            wraps_origin: start + forward.len() > sequence.len(),
                        });
                    }
                };
                if motif.strand == NegativeDesignStrand::Both && forward == reverse {
                    if forward_hit {
                        record(NegativeDesignStrand::Both);
                    }
                } else {
                    if forward_hit {
                        record(NegativeDesignStrand::Forward);
                    }
                    if reverse_hit {
                        record(NegativeDesignStrand::Reverse);
                    }
                }
            }
        }
    }
    (total, evaluated)
}

fn homopolymer_runs(sequence: &[u8], topology: NegativeDesignTopology) -> Vec<(usize, usize)> {
    if topology == NegativeDesignTopology::Linear {
        let mut out = vec![];
        let mut start = 0;
        while start < sequence.len() {
            let mut end = start + 1;
            while end < sequence.len() && sequence[end] == sequence[start] {
                end += 1;
            }
            out.push((start, end - start));
            start = end;
        }
        return out;
    }
    if sequence.iter().all(|base| *base == sequence[0]) {
        return vec![(0, sequence.len())];
    }
    let start = (0..sequence.len())
        .find(|index| sequence[*index] != sequence[(*index + sequence.len() - 1) % sequence.len()])
        .unwrap();
    let mut out = vec![];
    let mut consumed = 0;
    while consumed < sequence.len() {
        let run_start = (start + consumed) % sequence.len();
        let base = sequence[run_start];
        let mut length = 1;
        while consumed + length < sequence.len()
            && sequence[(run_start + length) % sequence.len()] == base
        {
            length += 1;
        }
        out.push((run_start, length));
        consumed += length;
    }
    out
}

fn scan_rules(
    sequence: &[u8],
    topology: NegativeDesignTopology,
    policy: &NegativeDesignPolicy,
    reported: &mut Vec<NegativeDesignRuleFinding>,
) -> (usize, Option<NegativeDesignGcAssessment>) {
    let mut total = 0usize;
    let mut record = |finding: NegativeDesignRuleFinding| {
        total += 1;
        if reported.len() < policy.max_reported_findings {
            reported.push(finding);
        }
    };
    if let Some(maximum) = policy.rules.max_homopolymer_bp {
        for (start, length) in homopolymer_runs(sequence, topology) {
            if length > maximum {
                record(NegativeDesignRuleFinding {
                    kind: NegativeDesignRuleKind::Homopolymer,
                    start_0based: Some(start),
                    length_bp: Some(length),
                    repeat_unit: Some((sequence[start] as char).to_string()),
                    copies: Some(length),
                    wraps_origin: start + length > sequence.len(),
                    detail: format!("homopolymer length {length} exceeds {maximum}"),
                });
            }
        }
    }
    if let Some(rule) = &policy.rules.tandem_repeat {
        for unit_bp in 2..=rule.max_unit_bp {
            let required = unit_bp * rule.min_copies;
            let starts = match topology {
                NegativeDesignTopology::Linear => sequence.len().saturating_sub(required) + 1,
                NegativeDesignTopology::Circular if required <= sequence.len() => sequence.len(),
                NegativeDesignTopology::Circular => 0,
            };
            for start in 0..starts {
                let matches = (unit_bp..required).all(|offset| {
                    base_at(sequence, start + offset, topology)
                        == base_at(sequence, start + (offset % unit_bp), topology)
                });
                if matches {
                    let unit = (0..unit_bp)
                        .map(|offset| base_at(sequence, start + offset, topology).unwrap() as char)
                        .collect::<String>();
                    record(NegativeDesignRuleFinding {
                        kind: NegativeDesignRuleKind::TandemRepeat,
                        start_0based: Some(start),
                        length_bp: Some(required),
                        repeat_unit: Some(unit),
                        copies: Some(rule.min_copies),
                        wraps_origin: start + required > sequence.len(),
                        detail: format!(
                            "at least {} consecutive copies of a {}-bp unit",
                            rule.min_copies, unit_bp
                        ),
                    });
                }
            }
        }
    }
    let gc = policy.rules.gc_content.as_ref().map(|bounds| {
        let gc_bases = sequence
            .iter()
            .filter(|base| matches!(base, b'G' | b'C'))
            .count();
        let gc_basis_points = ((gc_bases as u64 * 10_000) / sequence.len() as u64) as u16;
        let satisfies_bounds = gc_basis_points >= bounds.min_basis_points
            && gc_basis_points <= bounds.max_basis_points;
        if !satisfies_bounds {
            record(NegativeDesignRuleFinding {
                kind: NegativeDesignRuleKind::GcContent,
                start_0based: None,
                length_bp: Some(sequence.len()),
                repeat_unit: None,
                copies: None,
                wraps_origin: false,
                detail: format!(
                    "GC content {gc_basis_points} bp is outside {}..={} bp",
                    bounds.min_basis_points, bounds.max_basis_points
                ),
            });
        }
        NegativeDesignGcAssessment {
            gc_bases,
            total_bases: sequence.len(),
            gc_basis_points,
            bounds: bounds.clone(),
            satisfies_bounds,
        }
    });
    (total, gc)
}

fn scan_candidate(
    request: NegativeDesignPreviewRequest,
    candidate: Candidate,
) -> Result<NegativeDesignPreviewReport, EngineError> {
    if request.schema != REQUEST_SCHEMA {
        return Err(EngineError::invalid_input(format!(
            "Unsupported negative-design schema '{}'",
            request.schema
        )));
    }
    validate_policy(&request.policy, candidate.sequence.len())?;
    let policy_json = canonical_json_string(&request.policy).map_err(|error| {
        EngineError::internal(format!("Could not hash negative-design policy: {error}"))
    })?;
    let catalogs = request
        .policy
        .catalogs
        .iter()
        .map(|catalog| NegativeDesignCatalogReceipt {
            catalog_id: catalog.catalog_id.clone(),
            version: catalog.version.clone(),
            kind: catalog.kind,
            content_sha256: catalog.content_sha256.clone(),
            motif_count: catalog.motifs.len(),
        })
        .collect();
    let mut motif_findings = vec![];
    let (total_motif_finding_count, evaluated_motif_windows) = scan_motifs(
        candidate.sequence.as_bytes(),
        candidate.topology,
        &request.policy,
        &mut motif_findings,
    );
    let mut rule_findings = vec![];
    let (total_rule_finding_count, gc_assessment) = scan_rules(
        candidate.sequence.as_bytes(),
        candidate.topology,
        &request.policy,
        &mut rule_findings,
    );
    let total = total_motif_finding_count + total_rule_finding_count;
    let status = if total == 0 {
        NegativeDesignStatus::NoHitsInBoundScreens
    } else {
        NegativeDesignStatus::FindingsDetected
    };
    let reported = motif_findings.len() + rule_findings.len();
    Ok(NegativeDesignPreviewReport {
        schema: REPORT_SCHEMA.into(),
        request,
        candidate_id: candidate.id,
        candidate_sha256: sha256_prefixed_str(&candidate.sequence),
        candidate_length_bp: candidate.sequence.len(),
        topology: candidate.topology,
        policy_sha256: sha256_prefixed_str(&policy_json),
        catalogs,
        status,
        scan_complete: true,
        no_hits_in_bound_screens: total == 0,
        evaluated_motif_windows,
        total_motif_finding_count,
        total_rule_finding_count,
        reported_findings_truncated: reported < total,
        motif_findings,
        rule_findings,
        gc_assessment,
        nonclaims: vec![
            "No-hit status applies only to the exact bound catalogs, rules and thresholds.".into(),
            "A no-hit result is not evidence that the sequence is biologically neutral or function-free.".into(),
            "This preview does not create DNA, mutate a project or establish experimental safety.".into(),
        ],
    })
}

impl GentleEngine {
    fn resolve_negative_design_candidate(
        &self,
        target: &NegativeDesignTarget,
    ) -> Result<Candidate, EngineError> {
        match target {
            NegativeDesignTarget::InlineSequence {
                sequence_text,
                topology,
                id_hint,
            } => Ok(Candidate {
                id: id_hint
                    .as_deref()
                    .map(str::trim)
                    .filter(|value| !value.is_empty())
                    .unwrap_or("inline_sequence")
                    .to_string(),
                sequence: normalize_candidate(sequence_text)?,
                topology: *topology,
            }),
            NegativeDesignTarget::LoadedSequence {
                seq_id,
                span_start_0based,
                span_end_0based_exclusive,
            } => {
                let seq_id = seq_id.trim();
                let dna = self.state().sequences.get(seq_id).ok_or_else(|| {
                    EngineError::invalid_input(format!("Sequence '{seq_id}' is not loaded"))
                })?;
                let full = dna.get_forward_string();
                let (start, end) = match (*span_start_0based, *span_end_0based_exclusive) {
                    (None, None) => (0, full.len()),
                    (Some(start), Some(end)) if start < end && end <= full.len() => (start, end),
                    _ => {
                        return Err(EngineError::invalid_input(
                            "Loaded negative-design target requires both valid span bounds or neither",
                        ));
                    }
                };
                let whole = start == 0 && end == full.len();
                Ok(Candidate {
                    id: if whole {
                        seq_id.to_string()
                    } else {
                        format!("{seq_id}:{start}..{end}")
                    },
                    sequence: normalize_candidate(&full[start..end])?,
                    topology: if whole && dna.is_circular() {
                        NegativeDesignTopology::Circular
                    } else {
                        NegativeDesignTopology::Linear
                    },
                })
            }
        }
    }

    pub(crate) fn prepare_negative_design_preview(
        &self,
        request: NegativeDesignPreviewRequest,
    ) -> Result<PreparedNegativeDesign, EngineError> {
        let candidate = self.resolve_negative_design_candidate(&request.target)?;
        Ok(PreparedNegativeDesign { request, candidate })
    }

    pub fn preview_negative_design(
        &self,
        request: NegativeDesignPreviewRequest,
    ) -> Result<NegativeDesignPreviewReport, EngineError> {
        self.prepare_negative_design_preview(request)?.run()
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::engine::{Engine, Operation};
    use gentle_protocol::negative_design::{
        NegativeDesignCatalogKind, NegativeDesignGcBounds, NegativeDesignMotif,
        NegativeDesignRules, NegativeDesignTandemRepeatRule,
    };

    fn catalog(pattern: &str, strand: NegativeDesignStrand) -> NegativeDesignCatalogBinding {
        let mut catalog = NegativeDesignCatalogBinding {
            catalog_id: "synthetic_motifs".into(),
            version: "test-v1".into(),
            kind: NegativeDesignCatalogKind::ExactIupacMotifs,
            content_sha256: String::new(),
            motifs: vec![NegativeDesignMotif {
                id: "motif.1".into(),
                label: "Synthetic motif".into(),
                pattern_iupac: pattern.into(),
                strand,
            }],
        };
        catalog.content_sha256 = catalog_content_sha256(&catalog).unwrap();
        catalog
    }

    fn request(sequence: &str, topology: NegativeDesignTopology) -> NegativeDesignPreviewRequest {
        NegativeDesignPreviewRequest {
            schema: REQUEST_SCHEMA.into(),
            target: NegativeDesignTarget::InlineSequence {
                sequence_text: sequence.into(),
                topology,
                id_hint: Some("candidate".into()),
            },
            policy: NegativeDesignPolicy {
                policy_id: "synthetic_policy".into(),
                catalogs: vec![catalog("AAG", NegativeDesignStrand::Both)],
                rules: Default::default(),
                max_reported_findings: 128,
            },
        }
    }

    #[test]
    fn circular_iupac_scan_reports_origin_and_reverse_hits() {
        let report = GentleEngine::new()
            .preview_negative_design(request("GCTTAA", NegativeDesignTopology::Circular))
            .unwrap();
        assert_eq!(report.status, NegativeDesignStatus::FindingsDetected);
        assert!(report.motif_findings.iter().any(|hit| {
            hit.start_0based == 4 && hit.wraps_origin && hit.strand == NegativeDesignStrand::Forward
        }));
        assert!(
            report
                .motif_findings
                .iter()
                .any(|hit| hit.strand == NegativeDesignStrand::Reverse)
        );
        assert!(!report.no_hits_in_bound_screens);
    }

    #[test]
    fn palindromic_both_strands_is_reported_once() {
        let mut request = request("GAATTC", NegativeDesignTopology::Linear);
        request.policy.catalogs = vec![catalog("GAATTC", NegativeDesignStrand::Both)];
        let report = GentleEngine::new()
            .preview_negative_design(request)
            .unwrap();
        assert_eq!(report.total_motif_finding_count, 1);
        assert_eq!(report.motif_findings[0].strand, NegativeDesignStrand::Both);
    }

    #[test]
    fn rules_detect_wrapped_homopolymer_tandem_repeat_and_gc() {
        let mut request = request("AAATATATCCCAAA", NegativeDesignTopology::Circular);
        request.policy.catalogs.clear();
        request.policy.rules = NegativeDesignRules {
            max_homopolymer_bp: Some(4),
            tandem_repeat: Some(NegativeDesignTandemRepeatRule {
                max_unit_bp: 2,
                min_copies: 3,
            }),
            gc_content: Some(NegativeDesignGcBounds {
                min_basis_points: 5_000,
                max_basis_points: 6_000,
            }),
        };
        let report = GentleEngine::new()
            .preview_negative_design(request)
            .unwrap();
        assert!(report.rule_findings.iter().any(|finding| {
            finding.kind == NegativeDesignRuleKind::Homopolymer && finding.wraps_origin
        }));
        assert!(
            report
                .rule_findings
                .iter()
                .any(|finding| finding.kind == NegativeDesignRuleKind::TandemRepeat)
        );
        assert!(
            report
                .rule_findings
                .iter()
                .any(|finding| finding.kind == NegativeDesignRuleKind::GcContent)
        );
    }

    #[test]
    fn operation_is_journaled_but_keeps_project_revision_and_undo_unchanged() {
        let mut engine = GentleEngine::new();
        let before_state = serde_json::to_value(engine.state()).unwrap();
        let before_mutation = engine.mutation_revision();
        let before_structure = engine.structural_revision();
        let before_undo = engine.undo_available();
        let before_journal = engine.journal_len();
        let result = engine
            .apply(Operation::PreviewNegativeDesign {
                request: Box::new(request("CCCCCC", NegativeDesignTopology::Linear)),
            })
            .unwrap();
        assert_eq!(
            result.negative_design_preview.unwrap().status,
            NegativeDesignStatus::NoHitsInBoundScreens
        );
        assert_eq!(serde_json::to_value(engine.state()).unwrap(), before_state);
        assert_eq!(engine.mutation_revision(), before_mutation);
        assert_eq!(engine.structural_revision(), before_structure);
        assert_eq!(engine.undo_available(), before_undo);
        assert_eq!(engine.journal_len(), before_journal + 1);
    }

    #[test]
    fn exact_no_hit_status_is_bound_and_bad_catalog_hash_fails_closed() {
        let request = request("CCCCCC", NegativeDesignTopology::Linear);
        let report = GentleEngine::new()
            .preview_negative_design(request.clone())
            .unwrap();
        assert_eq!(report.status, NegativeDesignStatus::NoHitsInBoundScreens);
        assert!(report.no_hits_in_bound_screens && report.scan_complete);
        let mut changed = request;
        changed.policy.catalogs[0].version = "changed".into();
        let error = GentleEngine::new()
            .preview_negative_design(changed)
            .unwrap_err();
        assert!(error.message.contains("content hash mismatch"));
    }
}
