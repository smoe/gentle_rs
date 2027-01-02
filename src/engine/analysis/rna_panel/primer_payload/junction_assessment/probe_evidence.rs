//! G19 intake: verify the entire J1 bundle and the DNA visible in the G17 window.
use super::*;
use gentle_protocol::gene_expression_map::GeneExpressionMapReport;

pub(crate) struct VerifiedProbeEvidence {
    pub binding: ObservedSpliceJunctionResultBinding,
    pub assessment_sha256: String,
    pub fasta_sha256: String,
    pub counts: ObservedJunctionAssessmentCounts,
    pub recurrence_policy: Option<ObservedRecurrencePolicy>,
    pub data: ObservedJunctionAssessmentData,
}

// Hash original bytes (including line endings) while retaining just the requested
// window. A J1 excerpt or a project contig alias is not a full reference binding.
fn reference_digest(raw: &str, map: &GeneExpressionMapReport) -> Result<String, EngineError> {
    let path = publication::raw_path(raw)?;
    let before = regular(path)?;
    if before.len() > 64_000_000_000 {
        return Err(bad("probe_junctions_reference_budget"));
    }
    let [start, end] = map.anchor_1based;
    if start == 0 || start > end || !matches!(map.anchor_strand, '+' | '-') {
        return Err(bad("probe_junctions_anchor"));
    }
    let mut reader = BufReader::new(fs::File::open(path).map_err(|e| bad(e.to_string()))?);
    let mut hash = Context::new(&SHA256);
    let mut seen = BTreeSet::new();
    let mut names = 0usize;
    let mut offset = 0usize;
    let mut selected = false;
    let mut window = Vec::new();
    let mut raw_line = Vec::new();
    let mut bytes = 0u64;
    loop {
        raw_line.clear();
        let n = (&mut reader)
            .take(1_048_577)
            .read_until(b'\n', &mut raw_line)
            .map_err(|e| bad(e.to_string()))?;
        if n == 0 {
            break;
        }
        bytes += n as u64;
        if n > 1_048_576 || bytes > before.len() {
            return Err(bad("probe_junctions_reference_budget"));
        }
        hash.update(&raw_line);
        if raw_line.last() == Some(&b'\n') {
            raw_line.pop();
        }
        if raw_line.last() == Some(&b'\r') {
            raw_line.pop();
        }
        if let Some(header) = raw_line.strip_prefix(b">") {
            let name = std::str::from_utf8(header)
                .ok()
                .and_then(|h| h.split_ascii_whitespace().next())
                .ok_or_else(|| bad("probe_junctions_reference_header"))?;
            names += name.len();
            if name.len() > 4096
                || names > 8_000_000
                || seen.len() >= 100_000
                || !seen.insert(name.to_owned())
            {
                return Err(bad("probe_junctions_reference_header"));
            }
            selected = name == map.chromosome;
            offset = 0;
        } else {
            if seen.is_empty()
                || raw_line.is_empty()
                || !raw_line
                    .iter()
                    .all(|b| b"ACGTRYSWKMBDHVNacgtryswkmbdhvn".contains(b))
            {
                return Err(bad("probe_junctions_reference_sequence"));
            }
            if selected {
                let next = offset
                    .checked_add(raw_line.len())
                    .ok_or_else(|| bad("probe_junctions_reference_length"))?;
                let lo = offset.max(start - 1);
                let hi = next.min(end);
                if lo < hi {
                    window.extend_from_slice(&raw_line[lo - offset..hi - offset]);
                }
                offset = next;
            }
        }
    }
    let after = regular(path)?;
    let opened = reader
        .get_ref()
        .metadata()
        .map_err(|e| bad(e.to_string()))?;
    if bytes != before.len()
        || [after, opened]
            .iter()
            .any(|m| m.len() != bytes || m.modified().ok() != before.modified().ok())
    {
        return Err(bad("probe_junctions_reference_changed"));
    }
    window.make_ascii_uppercase();
    if map.anchor_strand == '-' {
        window = bio::alphabets::dna::revcomp(&window);
    }
    if window.len() != end - start + 1
        || crate::digest_utils::sha256_prefixed_bytes(&window) != map.dna_sha256
    {
        return Err(bad("probe_junctions_reference_window_mismatch"));
    }
    Ok(format!("sha256:{}", input::hex(hash.finish().as_ref())))
}

impl GentleEngine {
    pub(crate) fn verified_probe_evidence(
        path: &str,
        fasta: &str,
        map: &GeneExpressionMapReport,
    ) -> Result<VerifiedProbeEvidence, EngineError> {
        let report = Self::inspect_observed_splice_junctions(
            path,
            None,
            "junction_assessment.tsv",
            0,
            true,
        )?
        .report;
        if report.status != "completed" || report.source_status != "completed" {
            return Err(bad("probe_junctions_requires_completed_j1"));
        }
        let binding = validate_report(&report)?;
        let counts = report
            .counts
            .ok_or_else(|| bad("probe_junctions_missing_counts"))?;
        // Never join against inspection's paginated TSV. Verify the bytes actually parsed too.
        let a = report
            .artifacts
            .iter()
            .find(|a| a.path == "assessment.json")
            .ok_or_else(|| bad("probe_junctions_missing_assessment"))?;
        let root = Path::new(path)
            .parent()
            .unwrap_or(Path::new("."))
            .join("artifacts");
        let mut reader = BufReader::new(VerifiedReader::open(
            &artifact_file(&root, a)?,
            report.request.budgets.max_output_bytes,
        )?);
        let data: ObservedJunctionAssessmentData = serde_json::from_reader(&mut reader)
            .map_err(|e| bad(format!("probe_junctions_assessment: {e}")))?;
        reader.into_inner().finish()?;
        if data.schema != OBSERVED_JUNCTION_DATA_SCHEMA
            || data.junctions.len() != counts.distinct_junctions
        {
            return Err(bad("probe_junctions_assessment_counts"));
        }
        if data.junctions.is_empty() {
            return Err(bad("probe_junctions_no_j1_id_to_verify_reference"));
        }
        let reference = s1::ReferenceBinding {
            assembly: map.genome_id.clone(),
            fasta_sha256: reference_digest(fasta, map)?,
        };
        let mut seen = BTreeSet::new();
        for row in &data.junctions {
            // J1 IDs bind the exact assembly token, FASTA digest, contig and both skip endpoints.
            if row.junction_id != junction_id(&reference, &row.contig, row.skipped_interval)? {
                return Err(bad("probe_junctions_reference_binding_mismatch"));
            }
            let (start, end) = row.skipped_interval;
            if start >= end
                || row.intron_first_base_1based != start + 1
                || row.intron_last_base_1based != end
                || !seen.insert(&row.junction_id)
                || row.support != support::counts(&row.records)
                || row.records.windows(2).any(|p| p[0].record >= p[1].record)
                || row.records.iter().any(|r| {
                    !matches!(r.certainty.as_str(), "definite" | "possible")
                        || !matches!(
                            r.qualification.as_str(),
                            "qualified_only" | "insufficient_only" | "unassessed_only" | "mixed"
                        )
                })
            {
                return Err(bad("probe_junctions_invalid_j1_row"));
            }
        }
        Ok(VerifiedProbeEvidence {
            binding,
            assessment_sha256: a.sha256.clone(),
            fasta_sha256: reference.fasta_sha256,
            counts,
            recurrence_policy: report.request.recurrence_policy,
            data,
        })
    }
}
