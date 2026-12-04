//! Read-only codon observations bound to the existing local taxonomy evidence.

use super::*;
use gentle_protocol::sequence_design::DnaDesignTarget;

impl GentleEngine {
    /// Describe a declared CDS; never choose codons or change project state.
    pub fn assess_codon_usage(
        &self,
        request: CodonUsageAssessmentRequest,
    ) -> Result<CodonUsageAssessmentReport, EngineError> {
        if request.schema != ASSESS_USAGE_REQUEST_SCHEMA
            || request.purpose != "synthetic_coding_insert"
        {
            return Err(invalid(
                "Declare gentle.codon_usage_assessment_request.v1 and purpose=synthetic_coding_insert",
            ));
        }
        if request.preparation.host.snapshot.expected_sha256.is_none() {
            return Err(invalid(
                "Codon assessment requires the taxonomy snapshot's expected SHA-256",
            ));
        }
        let sequence;
        let (source_seq_id, dna) = match &request.target {
            DnaDesignTarget::InlineSequence { sequence } => (None, sequence.as_str()),
            DnaDesignTarget::LoadedSequence { seq_id } => {
                text(seq_id, "assessment source sequence ID")?;
                let source = self.state.sequences.get(seq_id).ok_or_else(|| {
                    invalid(format!(
                        "Codon assessment source sequence '{seq_id}' is not loaded"
                    ))
                })?;
                if source.is_circular()
                    || source.len() > gentle_sequence_design::MAX_SEQUENCE_BP
                    || source
                        .molecule_type()
                        .is_some_and(|kind| !kind.eq_ignore_ascii_case("DNA"))
                {
                    return Err(invalid(
                        "Codon assessment requires bounded linear DNA, not circular DNA, RNA or protein",
                    ));
                }
                sequence = source.get_forward_string();
                (Some(seq_id.clone()), sequence.as_str())
            }
        };
        if dna.len() > gentle_sequence_design::MAX_SEQUENCE_BP
            || !dna.bytes().all(|base| b"ACGT".contains(&base))
        {
            return Err(invalid(
                "Codon assessment requires at most 12000 uppercase A/C/G/T bases",
            ));
        }
        let cds = dna
            .get(request.cds.start_0based..request.cds.end_0based_exclusive)
            .filter(|cds| cds.len() >= 6 && cds.len().is_multiple_of(3))
            .ok_or_else(|| invalid("Codon assessment requires one complete forward CDS in local half-open coordinates"))?;
        if !cds.starts_with("ATG") {
            return Err(invalid("Codon assessment requires literal ATG initiation"));
        }
        if request.protein_sequence.len() != cds.len() / 3 - 1 {
            return Err(invalid(
                "Expected protein length must match the CDS, excluding the terminal stop",
            ));
        }

        let preparation = self.prepare_codon_optimization(request.preparation)?;
        let host = (preparation.host.status == TaxonomyMatchStatus::Resolved)
            .then(|| &preparation.host.candidates[0]);
        let mut report = CodonUsageAssessmentReport {
            schema: ASSESS_USAGE_REPORT_SCHEMA.into(),
            status: CodonUsageAssessmentStatus::ReferenceUnavailable,
            reason: Some(preparation.status.clone()),
            source_seq_id,
            sequence_sha256: hash(dna.as_bytes()),
            cds: request.cds,
            taxonomy_query: preparation.host.query,
            taxonomy_status: preparation.host.status,
            taxonomy_source: preparation.host.source,
            tax_id: host.map(|host| host.tax_id),
            scientific_name: host.map(|host| host.scientific_name.clone()),
            compartment: preparation.compartment,
            genetic_code: preparation.genetic_code,
            local_genetic_code_asset_sha256: preparation.local_genetic_code_asset_sha256,
            elongation_mapping_sha256: preparation.elongation_mapping_sha256,
            profile: preparation
                .usage
                .as_ref()
                .map(|usage| CodonUsageProfileCitation {
                    sha256: usage.profile_sha256.clone(),
                    source: usage.profile.source.clone(),
                    version: usage.profile.version.clone(),
                    derivation: usage.profile.derivation.clone(),
                    total_reference_codons: usage.total_codons.to_string(),
                    unobserved_residues: usage.unobserved_residues.clone(),
                }),
            start_codon: None,
            stop_codon: None,
            rows: vec![],
        };
        let scope_reason = if report.compartment != GeneticCodeCompartment::Primary {
            Some("assessment_requires_primary_compartment")
        } else if report
            .genetic_code
            .as_ref()
            .is_some_and(|code| !matches!(code.id, 1 | 11))
        {
            Some("assessment_requires_code_1_or_11")
        } else {
            None
        };
        if let Some(reason) = scope_reason {
            report.status = CodonUsageAssessmentStatus::UnsupportedScope;
            report.reason = Some(reason.into());
            return Ok(report);
        }
        if preparation.status != "inputs_prepared" {
            return Ok(report);
        }
        let usage = preparation
            .usage
            .ok_or_else(|| invalid("Prepared reference counts are absent"))?;
        let mapping: BTreeMap<_, _> = preparation
            .elongation_mapping
            .iter()
            .map(|entry| (entry.codon.as_str(), entry.residue.as_str()))
            .collect();
        let last = cds.len() - 3;
        let stop = &cds[last..];
        if mapping.get(stop) != Some(&"*") {
            return Err(invalid("Codon assessment requires a terminal stop"));
        }
        let mut occurrences = BTreeMap::<&str, usize>::new();
        for (i, start) in (0..last).step_by(3).enumerate() {
            let codon = &cds[start..start + 3];
            let residue = mapping
                .get(codon)
                .ok_or_else(|| invalid("CDS contains an unmapped codon"))?;
            if *residue == "*" {
                return Err(invalid("Codon assessment does not admit internal stops"));
            }
            if residue.as_bytes() != &request.protein_sequence.as_bytes()[i..i + 1] {
                return Err(invalid(
                    "Supplied protein does not match the CDS translation",
                ));
            }
            if start != 0 {
                *occurrences.entry(codon).or_default() += 1;
            }
        }
        report.start_codon = Some("ATG".into());
        report.stop_codon = Some(stop.into());
        if occurrences.is_empty() {
            report.status = CodonUsageAssessmentStatus::NotApplicable;
            report.reason = Some("no_internal_sense_codons".into());
            return Ok(report);
        }

        let mut families = BTreeMap::<&str, (u64, u64)>::new();
        for (&codon, &residue) in &mapping {
            if residue != "*" {
                let count = usage.profile.counts[codon];
                let (maximum, total) = families.entry(residue).or_default();
                *maximum = (*maximum).max(count);
                // Preparation checked all counts and sums before allowing assessment.
                *total += count;
            }
        }
        for (codon, cds_occurrences) in occurrences {
            let residue = mapping[codon];
            report.rows.push(CodonUsageCountRow {
                codon: codon.into(),
                residue: residue.into(),
                cds_occurrences,
                reference_count: usage.profile.counts[codon].to_string(),
                reference_synonym_max_count: families[residue].0.to_string(),
                reference_family_total: families[residue].1.to_string(),
            });
        }
        report.status = CodonUsageAssessmentStatus::Assessed;
        report.reason = None;
        Ok(report)
    }
}
