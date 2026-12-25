//! Read-only projection of declared ORFs and comparison of verified protein columns.

use super::{EngineError, GentleEngine};
use crate::digest_utils::sha256_hex_str;
use crate::ensembl_gene::{parse_gene_lookup_json, parse_gene_sequence_json};
use gentle_protocol::genomic_codon_profile::*;
use std::collections::{BTreeMap, BTreeSet};

#[path = "genomic_codon_profile_features.rs"]
mod features;
#[path = "genomic_codon_profile_figures.rs"]
mod figures;
#[cfg(test)]
#[path = "genomic_codon_profile_tests.rs"]
mod tests;
#[cfg(test)]
#[path = "genomic_codon_profile_reference_tests.rs"]
mod reference_tests;

const MAX_LOCUS_BP: usize = 2_000_000;
const MAX_SPLICED_BASES: usize = 5_000_000;
const MAX_CODONS: usize = 150_000;
type Scores = BTreeMap<String, (u64, u64)>;

fn invalid(message: impl Into<String>) -> EngineError {
    EngineError::invalid_input(message)
}

fn text(value: &str) -> bool {
    !value.trim().is_empty() && value.len() <= 4096 && !value.chars().any(char::is_control)
}

fn pin(content: &str, digest: &str, source: &str) -> Result<(), EngineError> {
    if sha256_hex_str(content) != digest {
        return Err(invalid(format!("{source} SHA-256 mismatch")));
    }
    Ok(())
}

fn accession(id: &str, version: Option<usize>) -> String {
    match version {
        Some(version) => format!("{id}.{version}"),
        None => id.into(),
    }
}

struct NativeReference {
    assembly: String,
    contig: String,
    species: Option<String>,
    interval: Interval,
    bases: Vec<u8>,
    sources: Vec<SourceBinding>,
    transcripts: Vec<Transcript>,
}

impl GentleEngine {
    fn genomic_codon_reference(
        &self,
        reference: &Reference,
    ) -> Result<NativeReference, EngineError> {
        let (assembly, contig, species, start, sequence, sources, transcripts) = match reference {
            Reference::Inline {
                assembly,
                contig,
                start_1based,
                sequence,
                sequence_sha256,
                source,
                transcripts,
            } => {
                pin(sequence, sequence_sha256, "Inline reference")?;
                (
                    assembly.clone(),
                    contig.clone(),
                    None,
                    *start_1based,
                    sequence.as_bytes().to_vec(),
                    vec![SourceBinding {
                        source: source.clone(),
                        sha256: sequence_sha256.clone(),
                        retrieved_at_unix_ms: None,
                    }],
                    transcripts.clone(),
                )
            }
            Reference::EnsemblEntry {
                entry_id,
                assembly,
                lookup_sha256,
                sequence_sha256,
            } => {
                let entry = self.get_ensembl_gene_entry(entry_id)?;
                pin(&entry.raw_lookup_json, lookup_sha256, "Ensembl annotation")?;
                pin(
                    &entry.raw_sequence_json,
                    sequence_sha256,
                    "Ensembl sequence",
                )?;
                let lookup = parse_gene_lookup_json(&entry.raw_lookup_json).map_err(invalid)?;
                let seq = parse_gene_sequence_json(&entry.raw_sequence_json).map_err(invalid)?;
                let region: Vec<_> = seq
                    .description
                    .as_deref()
                    .unwrap_or("")
                    .split(':')
                    .collect();
                let contig = lookup.seq_region_name.unwrap_or_default();
                let start = lookup.genomic_start_1based.unwrap_or_default();
                let end = lookup.genomic_end_1based.unwrap_or_default();
                let strand = lookup.strand.unwrap_or_default();
                if region.len() != 6
                    || region[1] != assembly
                    || region[2] != contig
                    || region[3].parse::<usize>().ok() != Some(start)
                    || region[4].parse::<usize>().ok() != Some(end)
                    || region[5].parse::<i8>().ok() != Some(strand)
                    || !matches!(strand, -1 | 1)
                    || lookup.assembly_name.as_deref() != Some(assembly)
                    || seq.id.split('.').next() != Some(lookup.gene_id.as_str())
                    || end.checked_sub(start).and_then(|n| n.checked_add(1))
                        != Some(seq.sequence.len())
                {
                    return Err(invalid(
                        "Ensembl raw lookup and sequence do not bind the same exact locus",
                    ));
                }
                let transcripts = lookup
                    .transcripts
                    .into_iter()
                    .map(|t| {
                        let strand = t.strand.unwrap_or_default();
                        let valid = t.exons.iter().all(|e| {
                            e.strand.is_none_or(|s| s == strand)
                                && e.seq_region_name.as_deref().is_none_or(|c| c == contig)
                        });
                        Transcript {
                            label: t.display_name.unwrap_or_else(|| t.transcript_id.clone()),
                            id: t.transcript_id,
                            version: t.transcript_version,
                            biotype: t.biotype.unwrap_or_default(),
                            strand: if valid { strand } else { 0 },
                            exons: t
                                .exons
                                .into_iter()
                                .map(|e| Interval {
                                    start_1based: e.start_1based as u64,
                                    end_1based: e.end_1based as u64,
                                })
                                .collect(),
                            orfs: t
                                .translation
                                .into_iter()
                                .map(|p| Orf {
                                    id: accession(&p.translation_id, p.translation_version),
                                    evidence: Evidence::Annotated,
                                    source: entry.lookup_source_url.clone(),
                                    geometry: match (p.genomic_start_1based, p.genomic_end_1based) {
                                        (Some(start), Some(end)) => Geometry::GenomicEndpoints {
                                            start_1based: start as u64,
                                            end_1based: end as u64,
                                        },
                                        _ => Geometry::Unresolved {
                                            reason: "Annotation omits CDS endpoints".into(),
                                        },
                                    },
                                    expected_length_aa: p.length_aa,
                                    expected_protein: None,
                                })
                                .collect(),
                        }
                    })
                    .collect();
                let sequence = if strand == -1 {
                    bio::alphabets::dna::revcomp(seq.sequence.bytes())
                } else {
                    seq.sequence.into_bytes()
                };
                (
                    assembly.clone(),
                    contig,
                    lookup.species,
                    start as u64,
                    sequence,
                    vec![
                        SourceBinding {
                            source: entry.lookup_source_url,
                            sha256: lookup_sha256.clone(),
                            retrieved_at_unix_ms: Some(entry.imported_at_unix_ms.to_string()),
                        },
                        SourceBinding {
                            source: entry.sequence_source_url,
                            sha256: sequence_sha256.clone(),
                            retrieved_at_unix_ms: Some(entry.imported_at_unix_ms.to_string()),
                        },
                    ],
                    transcripts,
                )
            }
        };
        if !text(&assembly)
            || !text(&contig)
            || sources.iter().any(|s| !text(&s.source))
            || sequence.is_empty()
            || sequence.len() > MAX_LOCUS_BP
            || start == 0
            || !sequence.iter().all(|base| b"ACGTN".contains(base))
        {
            return Err(invalid("Invalid or oversized native reference interval"));
        }
        let end = start
            .checked_add(sequence.len() as u64 - 1)
            .ok_or_else(|| invalid("Native reference coordinates overflow"))?;
        Ok(NativeReference {
            assembly,
            contig,
            species,
            interval: Interval {
                start_1based: start,
                end_1based: end,
            },
            bases: sequence,
            sources,
            transcripts,
        })
    }

    fn genomic_codon_counts(
        &self,
        locus: &Locus,
        species: Option<&str>,
        include_feature_scores: bool,
    ) -> Result<(UsageEvidence, Scores, features::LogTable), EngineError> {
        let mut logs = features::LogTable::new();
        let (mut evidence, mut scores) = (
            UsageEvidence {
                status: "reference_unavailable".into(),
                sha256: None,
                source: None,
                version: None,
                derivation: None,
                compartment: None,
                taxonomy: None,
            },
            Scores::new(),
        );
        let Some(request) = locus.usage.clone() else {
            return Ok((evidence, scores, logs));
        };
        if request.host.snapshot.expected_sha256.is_none() {
            return Err(invalid(
                "Genomic codon usage requires a pinned taxonomy snapshot",
            ));
        }
        let report = self.prepare_codon_optimization(request)?;
        if report.host.candidates.len() != 1
            || report.host.candidates[0].tax_id != locus.tax_id
            || report.genetic_code.as_ref().map(|code| code.id) != Some(locus.genetic_code_id)
            || species.is_some_and(|s| {
                s != report.host.candidates[0]
                    .scientific_name
                    .to_ascii_lowercase()
                    .replace(' ', "_")
            })
        {
            return Err(invalid(
                "Reference counts do not bind the locus species and translation table",
            ));
        }
        evidence.compartment = Some(report.compartment);
        evidence.taxonomy = Some(report.host.source);
        if let Some(usage) = report.usage {
            if include_feature_scores {
                logs = features::log_table(&report.elongation_mapping, &usage.profile.counts);
            }
            let mut maxima = BTreeMap::<&str, u64>::new();
            for codon in &report.elongation_mapping {
                let maximum = maxima.entry(&codon.residue).or_default();
                *maximum = (*maximum).max(usage.profile.counts[&codon.codon]);
            }
            for codon in &report.elongation_mapping {
                let maximum = maxima[codon.residue.as_str()];
                if maximum > 0 && codon.residue != "*" {
                    scores.insert(
                        codon.codon.clone(),
                        (usage.profile.counts[&codon.codon], maximum),
                    );
                }
            }
            evidence.status = "assessed".into();
            evidence.sha256 = Some(usage.profile_sha256);
            evidence.source = Some(usage.profile.source);
            evidence.version = Some(usage.profile.version);
            evidence.derivation = Some(usage.profile.derivation);
        }
        Ok((evidence, scores, logs))
    }

    /// Reads bound inputs and returns a report without writing project state or artifacts.
    pub fn build_genomic_codon_profile(&self, request: Request) -> Result<Report, EngineError> {
        if request.schema != REQUEST_SCHEMA
            || request.loci.is_empty()
            || request.loci.len() > 16
            || request.alignments.len() > 16
            || request.overlaps.len() > 16
            || request.feature_profiles.len() > 16
        {
            return Err(invalid(
                "Unsupported genomic-codon schema or invalid number of inputs",
            ));
        }
        let mut report = Report {
            schema: REPORT_SCHEMA.into(),
            genomic_coordinates: "1-based reference positions in translation order; inclusive native locus/exon intervals".into(),
            metric: "Exact reference codon count / maximum synonymous reference count; internal sense codons only; not translation speed".into(),
            loci: vec![], alignments: vec![], overlaps: vec![], feature_profiles: vec![], figures: vec![],
        };
        let mut log_tables = BTreeMap::new();
        let mut ids = BTreeSet::new();
        let mut budget = Budget::default();
        for locus in request.loci {
            if !text(&locus.id)
                || !ids.insert(locus.id.clone())
                || locus.tax_id == 0
                || !crate::AMINO_ACIDS
                    .codon_tables
                    .contains_key(&(locus.genetic_code_id as usize))
                || locus.additional_orfs.len() > 512
                || locus.selected_transcripts.len() > 512
            {
                return Err(invalid(
                    "Invalid locus ID, TaxId, translation table or transcript selection",
                ));
            }
            let reference = self.genomic_codon_reference(&locus.reference)?;
            let selected = request
                .feature_profiles
                .iter()
                .any(|p| p.track.locus == locus.id);
            let (usage, scores, logs) =
                self.genomic_codon_counts(&locus, reference.species.as_deref(), selected)?;
            if selected {
                log_tables.insert(locus.id.clone(), logs);
            }
            let mut rows = Vec::new();
            if reference.transcripts.len() > 512 {
                return Err(invalid("Native reference exceeds the transcript limit"));
            }
            let selected: BTreeSet<_> = locus.selected_transcripts.iter().cloned().collect();
            if selected.len() != locus.selected_transcripts.len() {
                return Err(invalid("Duplicate selected transcript"));
            }
            let mut found = BTreeSet::new();
            let mut added = BTreeMap::<String, Vec<Orf>>::new();
            for binding in locus.additional_orfs {
                added
                    .entry(binding.transcript)
                    .or_default()
                    .push(binding.orf);
            }
            for mut transcript in reference.transcripts.iter().cloned() {
                let key = accession(&transcript.id, transcript.version);
                if !found.insert(key.clone()) {
                    return Err(invalid(format!("Duplicate transcript binding {key}")));
                }
                if !selected.is_empty() && !selected.contains(&key) {
                    continue;
                }
                transcript
                    .orfs
                    .extend(added.remove(&key).unwrap_or_default());
                rows.push(project_transcript(
                    &reference,
                    transcript,
                    locus.genetic_code_id,
                    &scores,
                    &mut budget,
                )?);
            }
            for missing in selected
                .difference(&found)
                .chain(added.keys().filter(|key| !found.contains(*key)))
            {
                if rows.iter().any(|r| r.transcript == *missing) {
                    continue;
                }
                rows.push(TranscriptReport {
                    transcript: missing.clone(),
                    label: missing.clone(),
                    biotype: String::new(),
                    strand: 0,
                    exons: vec![],
                    status: "invalid_binding".into(),
                    reason: Some(
                        "No matching versioned transcript in the supplied reference".into(),
                    ),
                    orfs: added
                        .get(missing)
                        .into_iter()
                        .flatten()
                        .map(|orf| {
                            failed_orf(orf, "invalid_binding", "No matching versioned transcript")
                        })
                        .collect(),
                });
            }
            report.loci.push(LocusReport {
                id: locus.id,
                tax_id: locus.tax_id,
                genetic_code_id: locus.genetic_code_id,
                assembly: reference.assembly,
                contig: reference.contig,
                interval: reference.interval,
                sources: reference.sources,
                usage,
                transcripts: rows,
            });
        }
        if !request.feature_profiles.is_empty() {
            report.feature_profiles =
                features::compare(self, &report.loci, request.feature_profiles, &log_tables)?;
            report.metric.push_str(
                ". Feature windows: centered within-amino-acid and mean-sense-relative log2 frequencies; means over positive counts only",
            );
        }
        let mut alignment_cells = 0usize;
        for alignment in request.alignments {
            if !ids.insert(alignment.id.clone()) {
                return Err(invalid("Duplicate alignment ID"));
            }
            let cells = alignment
                .members
                .iter()
                .try_fold(alignment_cells, |n, member| {
                    n.checked_add(member.aligned.len())
                        .filter(|n| *n <= 100_000)
                })
                .ok_or_else(|| invalid("Alignment cell budget exceeded"))?;
            alignment_cells = cells;
            report
                .alignments
                .push(compare_alignment(&report.loci, alignment)?);
        }
        for overlap in request.overlaps {
            if !ids.insert(overlap.id.clone()) {
                return Err(invalid("Duplicate overlap ID"));
            }
            let (left, first) = track(&report.loci, &overlap.first)?;
            let (right, second) = track(&report.loci, &overlap.second)?;
            if !text(&overlap.id) || overlap.first == overlap.second || left.id != right.id {
                return Err(invalid(
                    "Overlap requires two distinct ORFs on the same bound locus",
                ));
            }
            let shared = footprint(first);
            let shared: BTreeSet<_> = footprint(second).intersection(&shared).copied().collect();
            if request.include_svg && !shared.is_empty() {
                let interval = Interval {
                    start_1based: *shared.first().unwrap(),
                    end_1based: *shared.last().unwrap(),
                };
                report
                    .figures
                    .push(figures::overlap(&overlap, left, interval));
            }
            report.overlaps.push(OverlapReport {
                id: overlap.id,
                shared_bases: shared.len(),
                first: overlap_side(overlap.first, first, &shared),
                second: overlap_side(overlap.second, second, &shared),
            });
        }
        if request.include_svg {
            report
                .figures
                .extend(report.loci.iter().map(figures::native));
            report
                .figures
                .extend(report.alignments.iter().map(figures::alignment));
        }
        Ok(report)
    }
}

#[derive(Default)]
struct Budget {
    bases: usize,
    codons: usize,
}

fn failed_orf(orf: &Orf, status: &str, reason: &str) -> OrfReport {
    OrfReport {
        id: orf.id.clone(),
        evidence: orf.evidence,
        source: orf.source.clone(),
        status: status.into(),
        reason: Some(reason.into()),
        translation_check: None,
        codons: vec![],
    }
}

fn project_transcript(
    reference: &NativeReference,
    mut t: Transcript,
    code: u32,
    scores: &Scores,
    budget: &mut Budget,
) -> Result<TranscriptReport, EngineError> {
    t.exons.sort_unstable_by_key(|e| e.start_1based);
    let problem = if !text(&t.id) || t.version.is_none_or(|version| version == 0) {
        Some("Transcript lacks a valid versioned accession")
    } else if !matches!(t.strand, 1 | -1)
        || t.exons.is_empty()
        || t.exons.iter().any(|e| {
            e.start_1based < reference.interval.start_1based
                || e.end_1based > reference.interval.end_1based
                || e.start_1based > e.end_1based
        })
        || t.exons
            .windows(2)
            .any(|p| p[0].end_1based >= p[1].start_1based)
    {
        Some("Transcript exon chain or strand does not bind the native reference")
    } else {
        None
    };
    if t.strand == -1 {
        t.exons.reverse();
    }
    let mut row = TranscriptReport {
        transcript: accession(&t.id, t.version),
        label: t.label,
        biotype: t.biotype,
        strand: t.strand,
        exons: t.exons,
        status: "mapped".into(),
        reason: None,
        orfs: vec![],
    };
    if let Some(reason) = problem {
        row.status = "invalid_binding".into();
        row.reason = Some(reason.into());
        row.orfs = t
            .orfs
            .iter()
            .map(|orf| failed_orf(orf, "invalid_binding", reason))
            .collect();
        return Ok(row);
    }
    if t.orfs.len() > 64 {
        return Err(invalid("Too many declared ORFs on one transcript"));
    }
    if t.orfs.is_empty() {
        row.status = if matches!(
            row.biotype.as_str(),
            "protein_coding" | "nonsense_mediated_decay"
        ) {
            "missing_cds"
        } else {
            "no_annotated_cds"
        }
        .into();
        row.reason = Some("No CDS or alternative ORF geometry was supplied".into());
        return Ok(row);
    }
    budget.bases += row
        .exons
        .iter()
        .map(|e| (e.end_1based - e.start_1based + 1) as usize)
        .sum::<usize>();
    if budget.bases > MAX_SPLICED_BASES {
        return Err(invalid("Spliced-base budget exceeded"));
    }
    let mut positions = Vec::new();
    for exon in &row.exons {
        let span = exon.start_1based..=exon.end_1based;
        if t.strand == -1 {
            positions.extend(span.rev());
        } else {
            positions.extend(span);
        }
    }
    let spliced: Vec<_> = positions
        .iter()
        .map(|p| {
            let b = reference.bases[(p - reference.interval.start_1based) as usize];
            if t.strand == -1 {
                bio::alphabets::dna::complement(b)
            } else {
                b
            }
        })
        .collect();
    let mut seen = BTreeSet::new();
    for orf in t.orfs {
        if !text(&orf.id) || !text(&orf.source) || !seen.insert(orf.id.clone()) {
            return Err(invalid(format!(
                "Invalid or duplicate ORF in {}",
                row.transcript
            )));
        }
        row.orfs.push(project_orf(
            &orf, &positions, &spliced, code, scores, budget,
        )?);
    }
    if row.orfs.iter().all(|o| o.status != "mapped") {
        row.status = "no_mappable_orf".into();
        row.reason = Some("See individual ORF validation results".into());
    }
    Ok(row)
}

fn project_orf(
    orf: &Orf,
    positions: &[u64],
    spliced: &[u8],
    code: u32,
    scores: &Scores,
    budget: &mut Budget,
) -> Result<OrfReport, EngineError> {
    let fail = |status, reason| Ok(failed_orf(orf, status, reason));
    match &orf.geometry {
        Geometry::Partial => return fail("partial_cds", "Declared partial CDS"),
        Geometry::Unresolved { reason } => return fail("unresolved", reason),
        _ => {}
    }
    let peptide = orf.expected_protein.as_deref();
    let Some(n) = orf.expected_length_aa.or_else(|| peptide.map(str::len)) else {
        return fail("missing_cds", "No declared peptide or translation length");
    };
    if n == 0
        || n >= MAX_CODONS
        || peptide.is_some_and(|p| {
            p.len() != n || !p.bytes().all(|c| b"ACDEFGHIKLMNPQRSTVWY".contains(&c))
        })
    {
        return fail(
            "invalid_binding",
            "Invalid declared peptide or translation length",
        );
    }
    let translated = n * 3;
    let (begin, end) = match &orf.geometry {
        Geometry::TranscriptSpan {
            start_0based,
            end_0based_exclusive,
        } => (*start_0based, *end_0based_exclusive),
        Geometry::GenomicEndpoints {
            start_1based,
            end_1based,
        } => {
            let (Some(a), Some(b)) = (
                positions.iter().position(|p| p == start_1based),
                positions.iter().position(|p| p == end_1based),
            ) else {
                return fail(
                    "invalid_binding",
                    "CDS endpoints do not lie in transcript exons",
                );
            };
            let (start, end) = (a.min(b), a.max(b) + 1);
            (
                start,
                if end - start == translated {
                    end + 3
                } else {
                    end
                },
            )
        }
        _ => unreachable!(),
    };
    let Some(coding) = spliced.get(begin..end) else {
        return fail(
            "partial_cds",
            "Declared complete CDS exceeds the spliced transcript",
        );
    };
    if coding.len() != translated + 3 {
        return fail(
            "translation_mismatch",
            "CDS length does not match the declared peptide plus terminal stop",
        );
    }
    if !coding.starts_with(b"ATG") {
        return fail(
            "unsupported_start",
            "Only an explicit ATG start is supported",
        );
    }
    budget.codons += coding.len() / 3;
    if budget.codons > MAX_CODONS {
        return Err(invalid("Genomic codon budget exceeded"));
    }
    let mut codons = Vec::with_capacity(n + 1);
    for (i, triplet) in coding.chunks_exact(3).enumerate() {
        if triplet.contains(&b'N') {
            return fail("ambiguous_base", "CDS includes an ambiguous genomic base");
        }
        let residue = crate::AMINO_ACIDS.codon2aa(triplet.try_into().unwrap(), Some(code as usize));
        let stop = residue == crate::amino_acids::STOP_CODON;
        if stop != (i == n)
            || residue == crate::amino_acids::UNKNOWN_CODON
            || (i < n && peptide.is_some_and(|p| p.as_bytes()[i] != residue as u8))
        {
            return fail(
                "translation_mismatch",
                "CDS translation does not match peptide or stop boundaries",
            );
        }
        let kind = if i == 0 {
            CodonKind::Start
        } else if stop {
            CodonKind::Stop
        } else {
            CodonKind::Internal
        };
        let triplet = std::str::from_utf8(triplet).unwrap().to_owned();
        let usage = if kind == CodonKind::Internal {
            scores.get(&triplet).map(|(count, maximum)| Counts {
                reference_count: count.to_string(),
                reference_synonym_max_count: maximum.to_string(),
            })
        } else {
            None
        };
        let offset = begin + i * 3;
        codons.push(Codon {
            index_1based: i + 1,
            triplet,
            residue: if stop { '*' } else { residue },
            kind,
            genomic_positions_1based: positions[offset..offset + 3].try_into().unwrap(),
            usage,
        });
    }
    Ok(OrfReport {
        id: orf.id.clone(),
        evidence: orf.evidence,
        source: orf.source.clone(),
        status: "mapped".into(),
        reason: None,
        codons,
        translation_check: Some(
            if peptide.is_some() {
                "exact_peptide"
            } else {
                "annotated_length_and_stop"
            }
            .into(),
        ),
    })
}

fn track<'a>(
    loci: &'a [LocusReport],
    key: &TrackKey,
) -> Result<(&'a LocusReport, &'a OrfReport), EngineError> {
    let locus = loci
        .iter()
        .find(|l| l.id == key.locus)
        .ok_or_else(|| invalid(format!("Unknown locus {}", key.locus)))?;
    let orf = locus
        .transcripts
        .iter()
        .find(|t| t.transcript == key.transcript)
        .and_then(|t| t.orfs.iter().find(|o| o.id == key.orf))
        .ok_or_else(|| invalid(format!("Unknown versioned ORF binding {key:?}")))?;
    if orf.status != "mapped" {
        return Err(invalid(format!(
            "ORF {key:?} cannot be compared: {}",
            orf.status
        )));
    }
    Ok((locus, orf))
}

fn score(codon: &Codon) -> Option<f64> {
    let usage = codon.usage.as_ref()?;
    Some(
        usage.reference_count.parse::<f64>().ok()?
            / usage.reference_synonym_max_count.parse::<f64>().ok()?,
    )
}

fn stats<'a>(cells: impl Iterator<Item = (&'a Codon, Option<&'a str>)>) -> ColumnStats {
    let mut stats = ColumnStats::default();
    let mut lineages = BTreeSet::new();
    for (codon, lineage) in cells {
        if codon.kind != CodonKind::Internal {
            continue;
        }
        stats.eligible += 1;
        if let Some(lineage) = lineage {
            lineages.insert(lineage);
        }
        if let Some(value) = score(codon) {
            stats.scored += 1;
            stats.sum += value;
        }
    }
    stats.mean = (stats.scored > 0).then(|| stats.sum / stats.scored as f64);
    stats.represented_lineages = (!lineages.is_empty()).then_some(lineages.len());
    stats
}

fn compare_alignment(
    loci: &[LocusReport],
    alignment: Alignment,
) -> Result<AlignmentReport, EngineError> {
    if !text(&alignment.id)
        || !text(&alignment.source)
        || !(2..=64).contains(&alignment.members.len())
    {
        return Err(invalid(
            "Alignment needs a source, ID, and 2–64 explicit ORF members",
        ));
    }
    let width = alignment.members[0].aligned.len();
    if width == 0 || width > 10_000 {
        return Err(invalid("Invalid alignment width"));
    }
    let mut columns = vec![Vec::with_capacity(alignment.members.len()); width];
    let mut seen = BTreeSet::new();
    let mut scored_compartments = BTreeSet::new();
    for member in &alignment.members {
        if member.aligned.len() != width
            || member.residues_1based.len() != width
            || !seen.insert(&member.track)
            || member.lineage.as_deref().is_some_and(|s| !text(s))
        {
            return Err(invalid(
                "Alignment member width, lineage, or duplicate track is invalid",
            ));
        }
        let (locus, orf) = track(loci, &member.track)?;
        if locus.usage.status == "assessed" {
            scored_compartments.insert(locus.usage.compartment);
        }
        let mut last = 0;
        for ((column, residue), position) in columns
            .iter_mut()
            .zip(member.aligned.bytes())
            .zip(&member.residues_1based)
        {
            match position {
                None if residue == b'-' => column.push(None),
                Some(i) if *i > last => {
                    let Some(codon) = orf
                        .codons
                        .get(i - 1)
                        .filter(|c| c.kind != CodonKind::Stop && c.residue as u8 == residue)
                    else {
                        return Err(invalid(format!(
                            "Alignment disagrees with {} residue {i}",
                            orf.id
                        )));
                    };
                    last = *i;
                    column.push(Some(codon.clone()));
                }
                _ => return Err(invalid("Alignment gaps or residue positions are invalid")),
            }
        }
        if last == 0 {
            return Err(invalid("Alignment contains an all-gap member"));
        }
    }
    if scored_compartments.len() > 1 {
        return Err(invalid(
            "Alignment cannot aggregate incompatible reference compartments",
        ));
    }
    let columns = columns
        .into_iter()
        .enumerate()
        .map(|(i, cells)| {
            let present = || {
                cells
                    .iter()
                    .zip(&alignment.members)
                    .filter_map(|(c, m)| c.as_ref().map(|c| (c, m.lineage.as_deref())))
            };
            let strata: BTreeSet<_> = present().map(|(c, _)| c.residue).collect();
            let residue_strata = strata
                .into_iter()
                .map(|aa| (aa, stats(present().filter(|(c, _)| c.residue == aa))))
                .collect();
            Column {
                index_1based: i + 1,
                stats: stats(present()),
                residue_strata,
                cells,
            }
        })
        .collect::<Vec<_>>();
    if columns.iter().any(|c| c.cells.iter().all(Option::is_none)) {
        return Err(invalid("Alignment contains an all-gap column"));
    }
    Ok(AlignmentReport {
        id: alignment.id,
        relationship: alignment.relationship,
        kind: alignment.kind,
        source: alignment.source,
        members: alignment.members,
        columns,
    })
}

fn footprint(orf: &OrfReport) -> BTreeSet<u64> {
    orf.codons
        .iter()
        .flat_map(|c| c.genomic_positions_1based)
        .collect()
}

fn overlap_side(track: TrackKey, orf: &OrfReport, shared: &BTreeSet<u64>) -> OverlapSide {
    let included: Vec<_> = orf
        .codons
        .iter()
        .filter(|c| {
            c.kind == CodonKind::Internal
                && c.genomic_positions_1based
                    .iter()
                    .all(|p| shared.contains(p))
        })
        .collect();
    let mut scores: Vec<_> = included.iter().filter_map(|c| score(c)).collect();
    scores.sort_by(f64::total_cmp);
    let n = scores.len();
    OverlapSide {
        track,
        included_codon_indices_1based: included.iter().map(|c| c.index_1based).collect(),
        eligible: included.len(),
        scored: n,
        mean: (n > 0).then(|| scores.iter().sum::<f64>() / n as f64),
        min: scores.first().copied(),
        median: (n > 0).then(|| (scores[(n - 1) / 2] + scores[n / 2]) / 2.0),
        max: scores.last().copied(),
    }
}
