//! Three-source TATA-box inspection and explicitly approved map annotations.
//! No external software or network access is needed; EPD files are optional.

use super::epd::{EpdPromoter, parse_epd_bed};
use super::promoter_references::{bind_epd_locus, is_human_006, read_source, validate_human_bed};
use super::*;
use gentle_protocol::promoter_references::{PromoterReferenceFile, ReferenceFileStatus};
use gentle_protocol::tata_boxes::*;

fn invalid(message: impl Into<String>) -> EngineError {
    EngineError::new(ErrorCode::InvalidInput, message)
}

fn json_hash(value: &impl serde::Serialize) -> Result<String, EngineError> {
    serde_json::to_vec(value)
        .map(|v| sha256_prefixed_bytes(&v))
        .map_err(|e| invalid(format!("TATA evidence serialization: {e}")))
}

fn exact_location(location: &gb_io::seq::Location) -> bool {
    use gb_io::seq::Location;
    match location {
        Location::Range((start, before), (end, after)) => {
            !before.0 && !after.0 && *start >= 0 && end > start
        }
        Location::Complement(inner) => exact_location(inner),
        Location::Join(parts) => !parts.is_empty() && parts.iter().all(exact_location),
        _ => false,
    }
}

fn unavailable_epd(
    source: &TataBoxEpdSource,
    report: &mut TataBoxScreenReport,
    status: &str,
    detail: impl Into<String>,
) -> Result<(), EngineError> {
    if source.required {
        return Err(invalid(detail));
    }
    report.epd_status = status.into();
    report.warnings.push(detail.into());
    Ok(())
}

fn parse_epd(
    bed: &str,
    motifs: &str,
) -> Result<(Vec<EpdPromoter>, BTreeMap<String, bool>), EngineError> {
    let mut classes = BTreeMap::new();
    let mut lines = motifs.lines().filter(|line| !line.trim().is_empty());
    let header = lines
        .next()
        .ok_or_else(|| invalid("Empty EPD motif table"))?
        .split_whitespace()
        .collect::<Vec<_>>();
    let name_col = header
        .iter()
        .position(|v| *v == "#Name")
        .ok_or_else(|| invalid("EPD motif table requires #Name header"))?;
    let tata_col = header
        .iter()
        .position(|v| *v == "TATA-box")
        .ok_or_else(|| invalid("EPD motif table requires TATA-box header"))?;
    for line in lines {
        let fields = line.split_whitespace().collect::<Vec<_>>();
        if fields.len() != header.len() {
            return Err(invalid("Malformed EPD motif row"));
        }
        let value = match fields[tata_col] {
            "1" => true,
            "0" => false,
            _ => return Err(invalid("EPD TATA-box must be 0 or 1")),
        };
        if classes
            .insert(fields[name_col].to_string(), value)
            .is_some()
        {
            return Err(invalid("Duplicate EPD motif promoter ID"));
        }
    }
    Ok((parse_epd_bed(bed)?, classes))
}

fn associated_tss(
    start: usize,
    end: usize,
    reverse: bool,
    tss: &[TataBoxTss],
    request: &TataBoxScreenRequest,
) -> Vec<TataBoxTssAssociation> {
    let first = if reverse { end - 1 } else { start } as i64;
    tss.iter()
        .filter(|t| t.reverse == reverse)
        .filter_map(|t| {
            let distance = if reverse {
                t.position_0based as i64 - first
            } else {
                first - t.position_0based as i64
            };
            (distance >= i64::from(request.minimum_tss_offset)
                && distance <= i64::from(request.maximum_tss_offset))
            .then(|| TataBoxTssAssociation {
                tss_id: t.id.clone(),
                source: t.source.clone(),
                signed_distance_bp: distance,
            })
        })
        .collect()
}

fn search_ranges(
    request: &TataBoxScreenRequest,
    end: usize,
    width: usize,
    reverse: bool,
    tss: &[TataBoxTss],
) -> Vec<(usize, usize)> {
    if width > end - request.start_0based {
        return vec![];
    }
    let first = request.start_0based as i64;
    let last_exclusive = (end - width + 1) as i64;
    if request.scan_without_tss {
        return vec![(first as usize, last_exclusive as usize)];
    }
    let mut ranges = tss
        .iter()
        .filter(|t| t.reverse == reverse)
        .filter_map(|t| {
            let position = t.position_0based as i64;
            let (start, stop) = if reverse {
                (
                    position - i64::from(request.maximum_tss_offset) - width as i64 + 1,
                    position - i64::from(request.minimum_tss_offset) - width as i64 + 2,
                )
            } else {
                (
                    position + i64::from(request.minimum_tss_offset),
                    position + i64::from(request.maximum_tss_offset) + 1,
                )
            };
            let (start, stop) = (start.max(first), stop.min(last_exclusive));
            (start < stop).then_some((start as usize, stop as usize))
        })
        .collect::<Vec<_>>();
    ranges.sort_unstable();
    let mut merged: Vec<(usize, usize)> = vec![];
    for (start, stop) in ranges {
        if let Some(last) = merged.last_mut()
            && start <= last.1
        {
            last.1 = last.1.max(stop);
        } else {
            merged.push((start, stop));
        }
    }
    merged
}

impl GentleEngine {
    /// Deterministic read-only inspection; no missing input triggers a download.
    pub fn screen_tata_boxes(
        &self,
        request: &TataBoxScreenRequest,
    ) -> Result<TataBoxScreenReport, EngineError> {
        let dna = self
            .state
            .sequences
            .get(&request.seq_id)
            .ok_or_else(|| invalid(format!("Unknown sequence '{}'", request.seq_id)))?;
        let end = request.end_0based_exclusive.unwrap_or(dna.len());
        if request.start_0based >= end
            || end > dna.len()
            || end - request.start_0based > 2_000_000
            || dna.len() > i64::MAX as usize
            || request.max_rows == 0
            || request.max_rows > 50_000
            || !request.minimum_llr_bits.is_finite()
            || request.minimum_tss_offset > request.maximum_tss_offset
            || request.minimum_tss_offset < -100_000
            || request.maximum_tss_offset > 100_000
        {
            return Err(invalid(
                "TATA screen needs a valid range (at most 2 Mb), finite score, ordered offsets within +/-100000, and 1..50000 rows",
            ));
        }
        let mut effective_request = request.clone();
        effective_request.end_0based_exclusive = Some(end);
        let anchor = self.sequence_genome_anchor_summary(&request.seq_id).ok();
        let mut report = TataBoxScreenReport {
            schema: TATA_BOX_SCREEN_SCHEMA.into(), report_id: String::new(), content_sha256: String::new(),
            request: effective_request, sequence_sha256: sha256_prefixed_bytes(dna.forward_bytes()),
            annotation_sha256: json_hash(dna.features())?, anchor_sha256: json_hash(&anchor)?,
            genome_id: anchor.as_ref().map(|a| a.genome_id.clone()), chromosome: anchor.as_ref().map(|a| a.chromosome.clone()),
            genomic_start_1based: anchor.as_ref().map(|a| a.start_1based), genomic_end_1based: anchor.as_ref().map(|a| a.end_1based),
            genomic_reverse: anchor.as_ref().map(|a| a.strand == Some('-')),
            motif_id: None, matrix_sha256: None,
            score_policy: "GENtle LLR bits; shared smoothing; uniform A/C/G/T background; threshold is not a p-value".into(),
            epd_status: "not_requested".into(), epd_bed_sha256: None, epd_motifs_sha256: None,
            epd_locus: None,
            tss: vec![], rows: vec![], scored_windows: 0, ambiguous_windows: 0, warnings: vec![], non_claim: TATA_BOX_NON_CLAIM.into(),
        };
        for t in &request.additional_tss {
            if t.id.trim().is_empty()
                || t.source.trim().is_empty()
                || t.position_0based >= dna.len()
            {
                return Err(invalid(
                    "Explicit TSS requires id, source and an in-sequence position",
                ));
            }
            report.tss.push(t.clone());
        }
        for t in self.derive_promoter_window_records(
            dna,
            None,
            None,
            0,
            0,
            PromoterWindowCollapseMode::Transcript,
        ) {
            if t.transcript_feature_id
                .and_then(|id| dna.features().get(id))
                .is_some_and(|f| exact_location(&f.location))
            {
                report.tss.push(TataBoxTss {
                    id: t.transcript_id,
                    position_0based: t.tss_local_0based,
                    reverse: t.strand == "-",
                    source: "annotated_transcript_5prime_boundary_not_experimentally_confirmed_TSS"
                        .into(),
                });
            } else {
                report.warnings.push(format!(
                    "Skipped imprecise transcript boundary for {}",
                    t.transcript_id
                ));
            }
        }
        if let Some(source) = &request.epd {
            self.tata_epd_rows(source, &mut report)?;
        }
        report.tss.sort();
        report.tss.dedup();
        if request.include_annotations {
            for (feature_id, feature) in dna.features().iter().enumerate() {
                if feature
                    .qualifier_values("gentle_generated")
                    .any(|v| v == "tata_box_screen")
                {
                    continue;
                }
                let is_tata = feature.kind.eq_ignore_ascii_case("TATA_signal")
                    || (feature.kind.eq_ignore_ascii_case("regulatory")
                        && feature
                            .qualifier_values("regulatory_class")
                            .any(|v| v.eq_ignore_ascii_case("TATA_box")));
                if !is_tata {
                    continue;
                }
                let mut ranges = vec![];
                collect_location_ranges_usize(&feature.location, &mut ranges);
                if !exact_location(&feature.location) || ranges.len() != 1 {
                    report.warnings.push(format!("TATA annotation feature {feature_id} has imprecise/compound geometry; not projected as an exact site"));
                    continue;
                }
                let (start, stop) = ranges[0];
                if start < request.start_0based || stop > end {
                    continue;
                }
                let reverse = feature_is_reverse(feature);
                report.rows.push(TataBoxEvidenceRow {
                    row_id: format!("annotation_{feature_id}"),
                    evidence_kind: TataBoxEvidenceKind::SourceAnnotation,
                    label: Self::feature_display_label(feature, feature_id),
                    start_0based: start,
                    end_0based_exclusive: stop,
                    reverse,
                    geometry_kind: "exact_site".into(),
                    source_feature_id: Some(feature_id),
                    source_qualifiers: feature
                        .qualifiers
                        .iter()
                        .map(|(k, v)| (k.to_string(), v.clone()))
                        .collect(),
                    tata_positive: None,
                    llr_bits: None,
                    sequence_5prime_to_3prime: None,
                    tss_associations: associated_tss(start, stop, reverse, &report.tss, request),
                });
            }
        }
        if request.predict {
            let motif = crate::tf_motifs::resolve_motif_definition(&request.motif_id)
                .ok_or_else(|| invalid(format!("TBP matrix '{}' unavailable", request.motif_id)))?;
            if motif.id != request.motif_id
                || !motif.has_full_pfm
                || !motif
                    .name
                    .as_deref()
                    .is_some_and(|v| v.eq_ignore_ascii_case("TBP"))
                || motif.matrix_counts.is_empty()
                || motif.matrix_counts.iter().any(|column| {
                    column.iter().any(|v| !v.is_finite() || *v < 0.0)
                        || column.iter().sum::<f64>() <= 0.0
                })
            {
                return Err(invalid(
                    "TATA prediction requires an exact versioned full-PFM TBP matrix ID",
                ));
            }
            let (llr, _) = Self::prepare_scoring_matrices(&motif.matrix_counts);
            report.motif_id = Some(motif.id.clone());
            report.matrix_sha256 = Some(json_hash(&motif.matrix_counts)?);
            let width = llr.len();
            if width <= end - request.start_0based {
                let sequence = dna.forward_bytes();
                for reverse in [false, true] {
                    for start in search_ranges(request, end, width, reverse, &report.tss)
                        .into_iter()
                        .flat_map(|(start, stop)| start..stop)
                    {
                        let forward = &sequence[start..start + width];
                        let reversed;
                        let window = if reverse {
                            reversed = forward
                                .iter()
                                .rev()
                                .map(|b| match b.to_ascii_uppercase() {
                                    b'A' => b'T',
                                    b'C' => b'G',
                                    b'G' => b'C',
                                    b'T' => b'A',
                                    _ => b'N',
                                })
                                .collect::<Vec<_>>();
                            reversed.as_slice()
                        } else {
                            forward
                        };
                        let Some(score) = Self::score_matrix_window(window, &llr) else {
                            report.ambiguous_windows += 1;
                            continue;
                        };
                        report.scored_windows += 1;
                        if score < request.minimum_llr_bits {
                            continue;
                        }
                        let associations =
                            associated_tss(start, start + width, reverse, &report.tss, request);
                        report.rows.push(TataBoxEvidenceRow {
                            row_id: format!(
                                "tbp_{}_{}_{}",
                                motif.id,
                                start,
                                if reverse { "minus" } else { "plus" }
                            ),
                            evidence_kind: TataBoxEvidenceKind::MotifPrediction,
                            label: format!("TBP {} candidate", motif.id),
                            start_0based: start,
                            end_0based_exclusive: start + width,
                            reverse,
                            geometry_kind: "exact_site".into(),
                            source_feature_id: None,
                            source_qualifiers: vec![],
                            tata_positive: None,
                            llr_bits: Some(score),
                            sequence_5prime_to_3prime: Some(
                                String::from_utf8_lossy(window).to_ascii_uppercase(),
                            ),
                            tss_associations: associations,
                        });
                        if report.rows.len() > request.max_rows {
                            return Err(invalid(
                                "TATA result exceeds max_rows; narrow the range or increase the score threshold",
                            ));
                        }
                    }
                }
            }
            if !request.scan_without_tss && report.tss.is_empty() {
                report.warnings.push("No exact TSS context available; motif prediction not evaluated. Supply a TSS or explicitly enable scan_without_tss.".into());
            }
        }
        if report.rows.len() > request.max_rows {
            return Err(invalid("TATA evidence exceeds max_rows; narrow the range"));
        }
        report.rows.sort_by(|a, b| {
            (
                a.start_0based,
                a.end_0based_exclusive,
                a.reverse,
                a.evidence_kind,
                &a.row_id,
            )
                .cmp(&(
                    b.start_0based,
                    b.end_0based_exclusive,
                    b.reverse,
                    b.evidence_kind,
                    &b.row_id,
                ))
        });
        report.warnings.sort();
        report.warnings.dedup();
        report.report_id = short_sha256_id("tata_screen", &json_hash(&report)?);
        report.content_sha256 = json_hash(&report)?;
        Ok(report)
    }

    fn tata_epd_rows(
        &self,
        source: &TataBoxEpdSource,
        report: &mut TataBoxScreenReport,
    ) -> Result<(), EngineError> {
        if report.genome_id.is_none() {
            return unavailable_epd(
                source,
                report,
                "unavailable_no_genome_anchor",
                "EPD projection requires a genome-anchored sequence",
            );
        }
        if !is_human_006(&source.release, source.taxon_id, &source.assembly)
            || source.source_url.trim().is_empty()
        {
            return unavailable_epd(
                source,
                report,
                "unavailable_reference",
                "EPD projection requires Human release 006, hg38, taxon 9606 and a source URL",
            );
        }
        let Some(manifest) = source
            .prepared_manifest_path
            .as_deref()
            .filter(|s| !s.is_empty() && s.trim() == *s)
        else {
            return unavailable_epd(
                source,
                report,
                "unavailable_reference",
                "EPD projection requires an explicit prepared_manifest_path without surrounding whitespace",
            );
        };
        let (bed_info, bed) = read_source(
            "BED",
            Some(&PromoterReferenceFile {
                path: source.bed_path.clone(),
                expected_sha256: source.expected_bed_sha256.clone(),
                expected_rows: source.expected_bed_rows,
            }),
        )?;
        let (motifs_info, motifs) = read_source(
            "motifs",
            Some(&PromoterReferenceFile {
                path: source.motifs_path.clone(),
                expected_sha256: source.expected_motifs_sha256.clone(),
                expected_rows: source.expected_motifs_rows,
            }),
        )?;
        let (Some(bed), Some(motifs)) = (bed, motifs) else {
            return unavailable_epd(
                source,
                report,
                "unavailable_missing_files",
                "EPD BED or motif table missing; no EPD classification was inferred",
            );
        };
        report.epd_bed_sha256 = bed_info.sha256;
        report.epd_motifs_sha256 = motifs_info.sha256;
        if bed_info.status != ReferenceFileStatus::Verified
            || motifs_info.status != ReferenceFileStatus::Verified
        {
            return unavailable_epd(
                source,
                report,
                "unavailable_unpinned_files",
                "Pin the SHA-256 and row count of both EPD files before projection",
            );
        }
        let (promoters, classes) = parse_epd(&bed, &motifs)?;
        validate_human_bed(&bed)?;
        let binding =
            match bind_epd_locus(self, &report.request.seq_id, manifest, &mut report.warnings) {
                Ok(binding) => binding,
                Err((reason, detail)) => {
                    return unavailable_epd(
                        source,
                        report,
                        "unavailable_reference",
                        format!("EPD locus {reason:?}: {detail}"),
                    );
                }
            };
        report.epd_status = "available".into();
        for promoter in promoters {
            if promoter.chromosome != binding.epd_contig
                || promoter.tss < binding.start_1based - 1
                || promoter.tss >= binding.end_1based
            {
                continue;
            }
            let local = if binding.anchor_strand == '-' {
                binding.end_1based - promoter.tss - 1
            } else {
                promoter.tss - (binding.start_1based - 1)
            };
            let reverse = promoter.reverse != (binding.anchor_strand == '-');
            report.tss.push(TataBoxTss {
                id: promoter.id.clone(),
                position_0based: local,
                reverse,
                source: format!("EPDnew:{}", source.release),
            });
            if local < report.request.start_0based
                || report
                    .request
                    .end_0based_exclusive
                    .is_some_and(|end| local >= end)
            {
                continue;
            }
            let positive = classes.get(&promoter.id).copied();
            if positive.is_none() {
                report.warnings.push(format!(
                    "EPD promoter {} has no TATA classification row",
                    promoter.id
                ));
            }
            report.rows.push(TataBoxEvidenceRow {
                row_id: format!("epd_{}", promoter.id),
                evidence_kind: TataBoxEvidenceKind::EpdClassification,
                label: promoter.id,
                start_0based: local,
                end_0based_exclusive: local + 1,
                reverse,
                geometry_kind: "tss_marker_not_tata_site".into(),
                source_feature_id: None,
                source_qualifiers: vec![],
                tata_positive: positive,
                llr_bits: None,
                sequence_5prime_to_3prime: None,
                tss_associations: vec![],
            });
        }
        report.epd_locus = Some(binding);
        Ok(())
    }

    /// Add only reviewed rows, retaining source identity. Original annotations
    /// are already on the map and are not duplicated; EPD rows become TSS markers.
    pub fn materialize_tata_boxes(
        &mut self,
        request: &TataBoxMaterializeRequest,
    ) -> Result<TataBoxScreenReport, EngineError> {
        let report = self.screen_tata_boxes(&request.screen)?;
        if report.content_sha256 != request.expected_report_sha256 {
            return Err(invalid(
                "TATA evidence changed since review; inspect again before adding features",
            ));
        }
        let selected = request.row_ids.iter().collect::<BTreeSet<_>>();
        if selected.is_empty()
            || selected.len() != request.row_ids.len()
            || selected
                .iter()
                .any(|id| !report.rows.iter().any(|r| &r.row_id == *id))
        {
            return Err(invalid("Select unique existing TATA evidence row IDs"));
        }
        let dna = self
            .state
            .sequences
            .get_mut(&request.screen.seq_id)
            .ok_or_else(|| invalid("TATA sequence no longer available"))?;
        let original_feature_count = dna.features().len();
        for row in report.rows.iter().filter(|r| selected.contains(&r.row_id)) {
            if row.evidence_kind == TataBoxEvidenceKind::SourceAnnotation {
                continue;
            }
            let key = json_hash(&(
                &report.sequence_sha256,
                &report.anchor_sha256,
                row,
                &report.matrix_sha256,
                &report.epd_bed_sha256,
                &report.epd_motifs_sha256,
            ))?;
            if dna
                .features()
                .iter()
                .any(|f| f.qualifier_values("tata_evidence_id").any(|v| v == key))
            {
                continue;
            }
            let mut location = gb_io::seq::Location::simple_range(
                row.start_0based as i64,
                row.end_0based_exclusive as i64,
            );
            if row.reverse {
                location = gb_io::seq::Location::Complement(Box::new(location));
            }
            let classification = match row.tata_positive {
                Some(true) => "positive",
                Some(false) => "negative",
                None => "unavailable",
            };
            let label = if row.evidence_kind == TataBoxEvidenceKind::EpdClassification {
                format!("EPD {}: TATA {classification} (TSS)", row.label)
            } else {
                format!("TATA candidate {}", row.label)
            };
            dna.features_mut().push(gb_io::seq::Feature {
                kind: "regulatory".into(),
                location,
                qualifiers: vec![
                    ("label".into(), Some(label)),
                    (
                        "regulatory_class".into(),
                        Some(
                            if row.evidence_kind == TataBoxEvidenceKind::EpdClassification {
                                "promoter"
                            } else {
                                "TATA_box"
                            }
                            .into(),
                        ),
                    ),
                    ("gentle_generated".into(), Some("tata_box_screen".into())),
                    (
                        "gentle_feature_source".into(),
                        Some(
                            if row.evidence_kind == TataBoxEvidenceKind::EpdClassification {
                                "EPDnew_classification"
                            } else {
                                "GENtle_TBP_prediction"
                            }
                            .into(),
                        ),
                    ),
                    ("tata_evidence_id".into(), Some(key)),
                    (
                        "tata_report_sha256".into(),
                        Some(report.content_sha256.clone()),
                    ),
                    (
                        "tata_evidence_json".into(),
                        Some(serde_json::to_string(row).map_err(|e| invalid(e.to_string()))?),
                    ),
                    (
                        "tata_request_json".into(),
                        Some(
                            serde_json::to_string(&report.request)
                                .map_err(|e| invalid(e.to_string()))?,
                        ),
                    ),
                    ("tata_matrix_sha256".into(), report.matrix_sha256.clone()),
                    ("tata_epd_bed_sha256".into(), report.epd_bed_sha256.clone()),
                    (
                        "tata_epd_motifs_sha256".into(),
                        report.epd_motifs_sha256.clone(),
                    ),
                    ("note".into(), Some(TATA_BOX_NON_CLAIM.into())),
                ],
            });
        }
        if dna.features().len() != original_feature_count {
            Self::prepare_sequence(dna);
        }
        Ok(report)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use gb_io::seq::{Feature, Location};
    use tempfile::tempdir;

    // Hand-crafted, non-biological test sequences and EPD-format rows. No
    // experimental promoter or vendor data are copied. Recreated by these tests.
    fn engine(reverse: bool) -> GentleEngine {
        let mut bases = vec![b'C'; 220];
        bases[72..79].copy_from_slice(b"TATAAAA");
        let bases = if reverse {
            bases
                .iter()
                .rev()
                .map(|b| match b {
                    b'C' => b'G',
                    b'T' => b'A',
                    _ => b'T',
                })
                .collect::<Vec<_>>()
        } else {
            bases
        };
        let mut dna = DNAsequence::from_sequence(&String::from_utf8(bases).unwrap()).unwrap();
        let location = if reverse {
            Location::Complement(Box::new(Location::simple_range(20, 120)))
        } else {
            Location::simple_range(100, 200)
        };
        dna.features_mut().push(Feature {
            kind: "mRNA".into(),
            location,
            qualifiers: vec![("transcript_id".into(), Some("synthetic_transcript".into()))],
        });
        let mut engine = GentleEngine::new();
        engine.state_mut().sequences.insert("toy".into(), dna);
        engine.state_mut().metadata.insert(PROVENANCE_METADATA_KEY.into(), serde_json::json!({GENOME_EXTRACTIONS_METADATA_KEY: [{
            "seq_id":"toy", "genome_id":"GRCh38.p14", "chromosome":"1", "start_1based":1001, "end_1based":1220, "anchor_strand":if reverse {"-"} else {"+"}
        }]}));
        GentleEngine::from_state(engine.snapshot().clone())
    }

    fn request() -> TataBoxScreenRequest {
        TataBoxScreenRequest {
            seq_id: "toy".into(),
            ..Default::default()
        }
    }

    // Match the preparation reader, including the actual FASTA header and index.
    // The URL selects a reviewed naming policy; all file contents are synthetic.
    fn epd_engine(dir: &std::path::Path, reverse: bool, chromosome: &str) -> GentleEngine {
        let mut engine = engine(reverse);
        let bases = engine.state().sequences["toy"].forward_bytes();
        let forward = std::str::from_utf8(bases).unwrap();
        let genomic = if reverse {
            GentleEngine::reverse_complement(forward)
        } else {
            forward.to_owned()
        };
        let source = if chromosome.starts_with("NC_") {
            "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/001/405/GCF_000001405.40_GRCh38.p14/GCF_000001405.40_GRCh38.p14_genomic.fna.gz"
        } else {
            "https://ftp.ensembl.org/pub/release-116/fasta/homo_sapiens/dna/Homo_sapiens.GRCh38.dna_sm.toplevel.fa.gz"
        };
        let fasta = dir.join("sequence.fa");
        let index = dir.join("sequence.fa.fai");
        let header = format!(">{chromosome}\n");
        std::fs::write(&fasta, format!("{header}{}{genomic}\n", "N".repeat(1000))).unwrap();
        std::fs::write(
            &index,
            format!("{chromosome}\t1220\t{}\t1220\t1221\n", header.len()),
        )
        .unwrap();
        let checksum = "a".repeat(40);
        let manifest = serde_json::json!({
            "genome_id":"GRCh38.p14", "sequence_source":source, "sequence_sha1":checksum,
            "sequence_path":fasta, "fasta_index_path":index, "annotation_source":"synthetic",
            "annotation_path":"unused", "installed_at_unix_ms":1
        });
        std::fs::write(dir.join("manifest.json"), manifest.to_string()).unwrap();
        let extraction = &mut engine
            .state_mut()
            .metadata
            .get_mut(PROVENANCE_METADATA_KEY)
            .unwrap()[GENOME_EXTRACTIONS_METADATA_KEY][0];
        extraction["chromosome"] = chromosome.into();
        extraction["recorded_at_unix_ms"] = 1.into();
        extraction["operation"] = "ExtractGenomeRegion".into();
        extraction["catalog_path"] = "synthetic.json".into();
        extraction["anchor_verified"] = true.into();
        extraction["sequence_source"] = source.into();
        extraction["sequence_sha1"] = checksum.into();
        engine
    }

    fn epd_source(directory: &std::path::Path) -> TataBoxEpdSource {
        let bed_path = directory.join("toy.bed");
        let motifs_path = directory.join("motifs.txt");
        std::fs::write(&bed_path, "chr1 1051 1111 SYNTH_1 900 + 1100 1111\nchr1 1150 1210 SYNTH_2 900 - 1150 1161\nchr1 1061 1121 SYNTH_3 900 + 1110 1121\n").unwrap();
        std::fs::write(
            &motifs_path,
            "#Name\tTATA-box\tInr\nSYNTH_1\t1\t0\nSYNTH_2\t0\t1\n",
        )
        .unwrap();
        TataBoxEpdSource {
            bed_path: bed_path.to_string_lossy().into(),
            motifs_path: motifs_path.to_string_lossy().into(),
            source_url: "synthetic:epd-format".into(),
            expected_bed_sha256: Some(sha256_prefixed_bytes(&std::fs::read(bed_path).unwrap())),
            expected_motifs_sha256: Some(sha256_prefixed_bytes(
                &std::fs::read(motifs_path).unwrap(),
            )),
            expected_bed_rows: Some(3),
            expected_motifs_rows: Some(3),
            prepared_manifest_path: Some(directory.join("manifest.json").to_str().unwrap().into()),
            ..TataBoxEpdSource::human_006_template()
        }
    }

    fn normalized_epd_report_hash(mut report: TataBoxScreenReport) -> String {
        let source = report
            .request
            .epd
            .as_mut()
            .expect("EPD report keeps its source request");
        source.bed_path = "<EPD_BED>".into();
        source.motifs_path = "<EPD_MOTIFS>".into();
        source.prepared_manifest_path = Some("<MANIFEST>".into());
        // The public report identifier is derived from the unnormalised report,
        // so it necessarily includes the caller's local source paths too.
        report.report_id.clear();
        report.content_sha256.clear();
        json_hash(&report).unwrap()
    }

    #[test]
    fn tata_tss_scan_is_strand_aware_and_deterministic_read_only() {
        let _lock = crate::tf_motifs::test_registry_lock().lock().unwrap();
        for reverse in [false, true] {
            let mut engine = engine(reverse);
            let before = serde_json::to_value(engine.state()).unwrap();
            let a = engine.screen_tata_boxes(&request()).unwrap();
            let b = engine.screen_tata_boxes(&request()).unwrap();
            assert_eq!(a, b);
            let row = a
                .rows
                .iter()
                .find(|r| r.sequence_5prime_to_3prime.as_deref() == Some("TATAAAA"))
                .unwrap();
            assert_eq!(row.reverse, reverse);
            assert_eq!(
                (row.start_0based, row.end_0based_exclusive),
                if reverse { (141, 148) } else { (72, 79) }
            );
            assert_eq!(row.tss_associations[0].signed_distance_bp, -28);
            assert_eq!(a.scored_windows, 26);
            assert_eq!(a.motif_id.as_deref(), Some("MA0108.3"));
            assert!(a.matrix_sha256.is_some());
            let mut hashable = a.clone();
            hashable.content_sha256.clear();
            assert_eq!(a.content_sha256, json_hash(&hashable).unwrap());
            let result = engine
                .apply(Operation::ScreenTataBoxes {
                    request: request(),
                    path: None,
                })
                .unwrap();
            assert!(result.tata_box_screen.is_some());
            assert_eq!(serde_json::to_value(engine.state()).unwrap(), before);
            assert_eq!(engine.undo_available(), 0);
        }
    }

    #[test]
    fn tata_source_annotations_are_separate_and_keep_provenance() {
        let _lock = crate::tf_motifs::test_registry_lock().lock().unwrap();
        let mut engine = engine(false);
        let dna = engine.state_mut().sequences.get_mut("toy").unwrap();
        dna.features_mut().push(Feature {
            kind: "regulatory".into(),
            location: Location::simple_range(72, 79),
            qualifiers: vec![
                ("regulatory_class".into(), Some("TATA_box".into())),
                ("inference".into(), Some("synthetic:test".into())),
            ],
        });
        dna.features_mut().push(Feature {
            kind: "TATA_signal".into(),
            location: Location::simple_range(40, 47),
            qualifiers: vec![],
        });
        dna.features_mut().push(Feature {
            kind: "misc_feature".into(),
            location: Location::simple_range(20, 27),
            qualifiers: vec![("note".into(), Some("not a curated TATA annotation".into()))],
        });
        let report = engine.screen_tata_boxes(&request()).unwrap();
        assert_eq!(
            report
                .rows
                .iter()
                .filter(|r| r.evidence_kind == TataBoxEvidenceKind::SourceAnnotation)
                .count(),
            2
        );
        let row = report
            .rows
            .iter()
            .find(|r| r.source_feature_id == Some(1))
            .unwrap();
        assert!(
            row.source_qualifiers
                .iter()
                .any(|(k, v)| k == "inference" && v.as_deref() == Some("synthetic:test"))
        );
        assert_eq!(row.llr_bits, None);
    }

    #[test]
    fn tata_epd_bed8_tss_classification_never_invents_site_coordinates() {
        let _lock = crate::tf_motifs::test_registry_lock().lock().unwrap();
        let dir = tempdir().unwrap();
        let source = epd_source(dir.path());
        let mut hashes = Vec::new();
        for reverse in [false, true] {
            let engine = epd_engine(dir.path(), reverse, "1");
            let mut request = request();
            request.epd = Some(source.clone());
            let report = engine.screen_tata_boxes(&request).unwrap();
            let binding = report.epd_locus.as_ref().unwrap();
            assert_eq!(binding.epd_contig, "chr1");
            assert_eq!(binding.refseq_contig, "NC_000001.11");
            assert_eq!(binding.anchor_strand, if reverse { '-' } else { '+' });
            let epd = report
                .rows
                .iter()
                .filter(|r| r.evidence_kind == TataBoxEvidenceKind::EpdClassification)
                .collect::<Vec<_>>();
            assert_eq!(epd.len(), 3);
            let positive = epd.iter().find(|r| r.label == "SYNTH_1").unwrap();
            assert_eq!(positive.start_0based, if reverse { 119 } else { 100 });
            assert_eq!(positive.end_0based_exclusive - positive.start_0based, 1);
            assert_eq!(positive.geometry_kind, "tss_marker_not_tata_site");
            assert_eq!(positive.reverse, reverse);
            assert_eq!(positive.tata_positive, Some(true));
            let negative = epd.iter().find(|r| r.label == "SYNTH_2").unwrap();
            assert_eq!(negative.start_0based, if reverse { 59 } else { 160 });
            assert_eq!(negative.reverse, !reverse);
            assert_eq!(negative.tata_positive, Some(false));
            assert_eq!(
                epd.iter()
                    .find(|r| r.label == "SYNTH_3")
                    .unwrap()
                    .tata_positive,
                None
            );
            assert!(report.epd_bed_sha256.is_some() && report.epd_motifs_sha256.is_some());
            assert_eq!(report.request.epd.as_ref(), Some(&source));
            hashes.push(normalized_epd_report_hash(report.clone()));
            let mut original = report.clone();
            original.content_sha256.clear();
            assert_eq!(report.content_sha256, json_hash(&original).unwrap());
            assert_eq!(report, engine.screen_tata_boxes(&request).unwrap());
        }
        drop(_lock);
        assert_eq!(
            hashes,
            [
                "sha256:e05e89b9e47534735e5fe0c8f40fbc937abdd3cf87fd69802814394f8a9f40e8",
                "sha256:4ac480c13e71ebbe04ec10e3ea57bf64d31d1eab323de9f4e8c5b39cdbd18798",
            ],
            "normalized TATA EPD reports in forward and reverse orientation"
        );
    }

    #[test]
    fn tata_epd_missing_mismatched_and_stale_sources_fail_honestly() {
        let _lock = crate::tf_motifs::test_registry_lock().lock().unwrap();
        let dir = tempdir().unwrap();
        let source = epd_source(dir.path());
        let engine = epd_engine(dir.path(), false, "1");
        let mut req = request();
        req.epd = Some(source.clone());
        for wrong in ["assembly", "alias", "taxon", "release", "rows", "hash"] {
            let mut bad = source.clone();
            match wrong {
                "assembly" => bad.assembly = "hg19".into(),
                "alias" => bad.assembly = "hg19_liftover_from_GRCh38".into(),
                "taxon" => bad.taxon_id = 10090,
                "release" => bad.release = "005".into(),
                "rows" => bad.expected_bed_rows = Some(2),
                _ => bad.expected_motifs_sha256 = Some("sha256:wrong".into()),
            }
            req.epd = Some(bad);
            assert!(engine.screen_tata_boxes(&req).is_err());
        }
        std::fs::remove_file(&source.bed_path).unwrap();
        req.epd = Some(source.clone());
        assert!(engine.screen_tata_boxes(&req).is_err());
        req.epd.as_mut().unwrap().required = false;
        let report = engine.screen_tata_boxes(&req).unwrap();
        assert_eq!(report.epd_status, "unavailable_missing_files");
        assert!(
            report
                .rows
                .iter()
                .any(|r| r.evidence_kind == TataBoxEvidenceKind::MotifPrediction)
        );
        assert!(
            !report
                .rows
                .iter()
                .any(|r| r.evidence_kind == TataBoxEvidenceKind::EpdClassification)
        );
    }

    #[test]
    fn tata_epd_requires_exact_reference_and_verified_extraction() {
        let dir = tempdir().unwrap();
        let mut req = request();
        req.predict = false;
        req.epd = Some(epd_source(dir.path()));
        for chromosome in ["NC_000001.10", "NC_000001", "chr1"] {
            let engine = epd_engine(dir.path(), false, chromosome);
            let error = engine.screen_tata_boxes(&req).unwrap_err();
            assert!(error.message.contains("UnsupportedReference"), "{error}");
        }
        let mut engine = epd_engine(dir.path(), false, "NC_000001.11");
        let report = engine.screen_tata_boxes(&req).unwrap();
        assert_eq!(report.epd_locus.unwrap().epd_contig, "chr1");
        assert_eq!(report.rows.len(), 3);
        for (field, wrong, reason) in [
            ("anchor_verified", false.into(), "AnchorUnverified"),
            (
                "sequence_sha1",
                "b".repeat(40).into(),
                "PreparedReferenceMismatch",
            ),
            (
                "genome_id",
                "hg19_liftover_from_GRCh38".into(),
                "PreparedReferenceMismatch",
            ),
            ("sequence_source", "GRCh38".into(), "UnsupportedReference"),
        ] {
            let metadata = engine
                .state_mut()
                .metadata
                .get_mut(PROVENANCE_METADATA_KEY)
                .unwrap();
            let old = std::mem::replace(
                &mut metadata[GENOME_EXTRACTIONS_METADATA_KEY][0][field],
                wrong,
            );
            let error = engine.screen_tata_boxes(&req).unwrap_err();
            assert!(error.message.contains(reason), "{field}: {error}");
            engine
                .state_mut()
                .metadata
                .get_mut(PROVENANCE_METADATA_KEY)
                .unwrap()[GENOME_EXTRACTIONS_METADATA_KEY][0][field] = old;
        }
    }

    #[test]
    fn tata_epd_unverified_inputs_never_seed_tss_windows() {
        let _lock = crate::tf_motifs::test_registry_lock().lock().unwrap();
        let dir = tempdir().unwrap();
        let engine = epd_engine(dir.path(), false, "1");
        let local = engine.screen_tata_boxes(&request()).unwrap();
        let source = epd_source(dir.path());
        for (key, status) in [
            ("prepared_manifest_path", "unavailable_reference"),
            ("expected_bed_sha256", "unavailable_unpinned_files"),
            ("expected_motifs_rows", "unavailable_unpinned_files"),
        ] {
            let mut json = serde_json::to_value(&source).unwrap();
            json.as_object_mut().unwrap().remove(key);
            let mut req = request();
            req.epd = Some(serde_json::from_value(json).unwrap());
            assert!(engine.screen_tata_boxes(&req).is_err());
            req.epd.as_mut().unwrap().required = false;
            let report = engine.screen_tata_boxes(&req).unwrap();
            assert_eq!(report.epd_status, status);
            assert!(report.epd_locus.is_none() && !report.warnings.is_empty());
            assert_eq!(report.tss, local.tss);
            assert_eq!(report.rows, local.rows);
        }
    }

    #[test]
    fn tata_epd_rechecks_preparation_before_materialization() {
        let dir = tempdir().unwrap();
        let mut engine = epd_engine(dir.path(), false, "1");
        let mut screen = request();
        screen.predict = false;
        screen.epd = Some(epd_source(dir.path()));
        let report = engine.screen_tata_boxes(&screen).unwrap();
        let apply = TataBoxMaterializeRequest {
            screen,
            expected_report_sha256: report.content_sha256,
            row_ids: vec!["epd_SYNTH_1".into()],
        };
        // A different preparation can contain identical local bases. Even if
        // it verifies, a review of the previous binding cannot authorize it.
        let manifest_path = dir.path().join("manifest.json");
        let mut manifest: serde_json::Value =
            serde_json::from_slice(&std::fs::read(&manifest_path).unwrap()).unwrap();
        let checksum = "b".repeat(40);
        manifest["sequence_sha1"] = checksum.clone().into();
        std::fs::write(manifest_path, manifest.to_string()).unwrap();
        engine
            .state_mut()
            .metadata
            .get_mut(PROVENANCE_METADATA_KEY)
            .unwrap()[GENOME_EXTRACTIONS_METADATA_KEY][0]["sequence_sha1"] = checksum.into();
        let before = serde_json::to_value(engine.state()).unwrap();
        let rebound = engine.screen_tata_boxes(&apply.screen).unwrap();
        assert_eq!(report.rows, rebound.rows);
        assert_eq!(report.anchor_sha256, rebound.anchor_sha256);
        assert_ne!(report.epd_locus, rebound.epd_locus);
        assert_ne!(apply.expected_report_sha256, rebound.content_sha256);
        let error = engine.materialize_tata_boxes(&apply).unwrap_err();
        assert!(error.message.contains("changed since review"), "{error}");
        assert_eq!(serde_json::to_value(engine.state()).unwrap(), before);

        let fasta = dir.path().join("sequence.fa");
        let mut bytes = std::fs::read(&fasta).unwrap();
        bytes[1003] = b'T';
        std::fs::write(fasta, bytes).unwrap();
        let error = engine.materialize_tata_boxes(&apply).unwrap_err();
        assert!(error.message.contains("SequenceMismatch"), "{error}");
        assert_eq!(serde_json::to_value(engine.state()).unwrap(), before);
    }

    #[test]
    fn tata_epd_parser_rejects_generic_bed_and_duplicate_ids() {
        assert!(parse_epd("chr1 10 20 X 0 +\n", "#Name TATA-box\nX 1\n").is_err());
        let bed = "chr1 51 111 X 900 + 100 111\n";
        assert!(parse_epd(bed, "#Name TATA-box\nX 1\nX 0\n").is_err());
        assert!(parse_epd(bed, "#Name TATA-box\nX NA\n").is_err());
        let motifs = "#Name TATA-box\nX 1\n";
        assert!(parse_epd(&bed.repeat(2), motifs).is_err());
        for malformed in [
            "chr1 52 111 X 900 + 100 111",
            "chr1 50 111 X 900 + 100 111",
            "chr1 51 111 X 900 + 101 111",
            "chr1 51 111 X 900 + 99 111",
            "chr1 51 111 X 900 + 51 62",
            "chr1 51 111 X 900 - 100 111",
        ] {
            assert!(parse_epd(malformed, motifs).is_err(), "{malformed}");
        }
        // The existing TATA path validates motifs first and accepts trailing BED fields.
        assert!(
            parse_epd("bad", "")
                .unwrap_err()
                .to_string()
                .contains("Empty EPD motif table")
        );
        assert!(parse_epd("chr1 51 111 X 0 + 100 111 extra", motifs).is_ok());
    }

    #[test]
    fn tata_missing_tss_and_ambiguous_sequence_are_not_negative_evidence() {
        let _lock = crate::tf_motifs::test_registry_lock().lock().unwrap();
        let mut engine = engine(false);
        engine
            .state_mut()
            .sequences
            .get_mut("toy")
            .unwrap()
            .features_mut()
            .clear();
        let report = engine.screen_tata_boxes(&request()).unwrap();
        assert_eq!(report.scored_windows, 0);
        assert!(!report.warnings.is_empty());
        let mut req = request();
        req.scan_without_tss = true;
        assert!(engine.screen_tata_boxes(&req).unwrap().scored_windows > 0);
        engine.state_mut().sequences.insert(
            "toy".into(),
            DNAsequence::from_sequence(&"N".repeat(100)).unwrap(),
        );
        let report = engine.screen_tata_boxes(&req).unwrap();
        assert_eq!(report.scored_windows, 0);
        assert_eq!(report.ambiguous_windows, 188);
        req.max_rows = 1;
        req.minimum_llr_bits = -1000.0;
        engine.state_mut().sequences.insert(
            "toy".into(),
            DNAsequence::from_sequence(&"A".repeat(100)).unwrap(),
        );
        assert!(
            engine
                .screen_tata_boxes(&req)
                .unwrap_err()
                .message
                .contains("max_rows")
        );
    }

    #[test]
    fn tata_materialization_is_digest_gated_explicit_and_undoable() {
        let _lock = crate::tf_motifs::test_registry_lock().lock().unwrap();
        let dir = tempdir().unwrap();
        let mut engine = epd_engine(dir.path(), false, "1");
        let mut req = request();
        req.epd = Some(epd_source(dir.path()));
        let report = engine.screen_tata_boxes(&req).unwrap();
        let before = serde_json::to_value(engine.state()).unwrap();
        let mut apply = TataBoxMaterializeRequest {
            screen: req,
            expected_report_sha256: "wrong".into(),
            row_ids: report.rows.iter().map(|r| r.row_id.clone()).collect(),
        };
        assert!(
            engine
                .apply(Operation::MaterializeTataBoxFeatures {
                    request: apply.clone()
                })
                .is_err()
        );
        assert_eq!(serde_json::to_value(engine.state()).unwrap(), before);
        apply.expected_report_sha256 = report.content_sha256;
        engine
            .apply(Operation::MaterializeTataBoxFeatures {
                request: apply.clone(),
            })
            .unwrap();
        let features = engine.state().sequences["toy"].features();
        assert!(features.iter().any(|f| {
            f.qualifier_values("regulatory_class")
                .any(|v| v == "TATA_box")
        }));
        assert!(features.iter().any(|f| {
            f.qualifier_values("gentle_feature_source")
                .any(|v| v == "EPDnew_classification")
                && f.qualifier_values("regulatory_class")
                    .any(|v| v == "promoter")
        }));
        assert!(
            engine
                .apply(Operation::MaterializeTataBoxFeatures { request: apply })
                .is_err()
        );
        engine.undo_last_operation().unwrap();
        assert_eq!(serde_json::to_value(engine.state()).unwrap(), before);
    }

    #[test]
    fn tata_reinspection_does_not_duplicate_map_features() {
        let _lock = crate::tf_motifs::test_registry_lock().lock().unwrap();
        let mut engine = engine(false);
        for _ in 0..2 {
            let report = engine.screen_tata_boxes(&request()).unwrap();
            engine
                .apply(Operation::MaterializeTataBoxFeatures {
                    request: TataBoxMaterializeRequest {
                        screen: request(),
                        expected_report_sha256: report.content_sha256,
                        row_ids: report.rows.iter().map(|r| r.row_id.clone()).collect(),
                    },
                })
                .unwrap();
        }
        let count = engine.state().sequences["toy"]
            .features()
            .iter()
            .filter(|f| {
                f.qualifier_values("gentle_generated")
                    .any(|v| v == "tata_box_screen")
            })
            .count();
        assert_eq!(
            count,
            engine.screen_tata_boxes(&request()).unwrap().rows.len()
        );
    }

    #[test]
    #[ignore = "requires local Human 006 GENTLE_TEST_EPD_BED and GENTLE_TEST_EPD_MOTIFS"]
    fn tata_epd_published_files_opt_in() {
        let read = |key| {
            let path = std::env::var(key).unwrap_or_else(|_| panic!("Set {key} for Human 006"));
            super::super::epd::text_file(&path)
                .unwrap()
                .expect("missing Human 006 input")
        };
        let bed = read("GENTLE_TEST_EPD_BED");
        let motifs = read("GENTLE_TEST_EPD_MOTIFS");
        let pins = TataBoxEpdSource::human_006_template();
        assert_eq!(Some(sha256_prefixed_str(&bed)), pins.expected_bed_sha256);
        assert_eq!(
            Some(sha256_prefixed_str(&motifs)),
            pins.expected_motifs_sha256
        );
        assert_eq!(Some(bed.lines().count()), pins.expected_bed_rows);
        assert_eq!(Some(motifs.lines().count()), pins.expected_motifs_rows);
        validate_human_bed(&bed).unwrap();
        let (rows, classes) = parse_epd(&bed, &motifs).unwrap();
        assert_eq!((rows.len(), classes.len()), (29_598, 29_598));
        for (id, chromosome, reverse, tss) in [
            ("TP73_1", "chr1", false, 3_652_515),
            ("PATZ1_1", "chr22", true, 31_346_573),
        ] {
            let row = rows.iter().find(|r| r.id == id).unwrap();
            assert_eq!(
                (row.chromosome.as_str(), row.reverse, row.tss),
                (chromosome, reverse, tss)
            );
        }
        assert!(classes.values().any(|v| *v) && classes.values().any(|v| !v));
        assert!(rows.iter().all(|r| classes.contains_key(&r.id)));
    }
}
