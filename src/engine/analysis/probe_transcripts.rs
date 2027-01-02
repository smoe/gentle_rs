//! G17: project G16 placements onto exact, same-gene transcript models.
//! No array features are materialized and no expression values are reclassified.

use super::{EngineError, GentleEngine};
use crate::engine::gene_probe_navigation::exact_local;
use crate::feature_location::{collect_location_ranges_usize, transcript_five_prime_endpoint};
use crate::feature_record_curation::annotation_state_fingerprint_sha256;
use gb_io::seq::Feature;
use gentle_protocol::gene_expression_map::{GeneExpressionMapReport, GeneExpressionMapRequest};
use gentle_protocol::gene_heatmap::ProbeGeometry;
use gentle_protocol::gene_set_heatmap::HeatmapFormat;
use gentle_protocol::probe_transcripts::*;
use std::collections::{BTreeMap, BTreeSet};

#[path = "probe_transcripts_display.rs"]
mod display;

fn values(feature: &Feature, keys: &[&str]) -> BTreeSet<String> {
    keys.iter()
        .flat_map(|key| feature.qualifier_values(key))
        .flat_map(|v| v.split([',', ';']))
        .map(str::trim)
        .filter(|v| !v.is_empty())
        .map(str::to_owned)
        .collect()
}

fn transcript_ids(feature: &Feature) -> BTreeSet<String> {
    let ids = values(feature, &["transcript_id", "transcript"]);
    if ids.is_empty() {
        values(feature, &["ID", "id"])
    } else {
        ids
    }
}

fn segments(feature: &Feature, len: usize) -> Result<(bool, Vec<(usize, usize)>), &'static str> {
    if !exact_local(&feature.location)
        || feature
            .qualifiers
            .iter()
            .any(|(key, _)| key.as_ref() == "partial")
    {
        return Err("partial_or_inexact_location");
    }
    let reverse = transcript_five_prime_endpoint(feature)
        .ok_or("mixed_or_unknown_strand")?
        .reverse;
    for strand in feature.qualifier_values("strand") {
        match strand.trim().to_ascii_lowercase().as_str() {
            "-" | "-1" | "minus" | "reverse" if reverse => (),
            "+" | "+1" | "1" | "plus" | "forward" if !reverse => (),
            _ => return Err("strand_conflict"),
        }
    }
    let mut parts = Vec::new();
    collect_location_ranges_usize(&feature.location, &mut parts);
    parts.sort_unstable();
    if parts.is_empty() || parts.iter().any(|&(_, end)| end > len) {
        return Err("outside_sequence");
    }
    Ok((reverse, parts))
}

fn resolve_exons(
    feature: &Feature,
    children: &[&Feature],
    len: usize,
    gene: &str,
) -> Result<(char, Vec<[usize; 2]>), &'static str> {
    let (reverse, mut parts) = segments(feature, len)?;
    let mut exons = Vec::new();
    for child in children {
        if values(child, &["gene_id"]).iter().any(|id| id != gene) {
            return Err("exon_gene_conflict");
        }
        let (strand, ranges) = segments(child, len)?;
        if strand != reverse {
            return Err("exon_strand_conflict");
        }
        exons.extend(ranges);
    }
    exons.sort_unstable();
    exons.dedup();
    if parts.len() == 1 {
        // A bare span might include any number of introns. Only linked
        // exon rows can resolve it, including an explicit single exon.
        if exons.is_empty() {
            return Err("span_without_exons");
        }
        if exons.first().unwrap().0 != parts[0].0 || exons.last().unwrap().1 != parts[0].1 {
            return Err("exon_span_conflict");
        }
        parts = exons;
    } else if !exons.is_empty() && parts != exons {
        return Err("inconsistent_exon_chain");
    }
    if parts.windows(2).any(|p| p[0].1 >= p[1].0) {
        return Err("overlapping_or_touching_exons");
    }
    if reverse {
        parts.reverse();
    }
    Ok((
        if reverse { '-' } else { '+' },
        parts.into_iter().map(|(a, b)| [a + 1, b]).collect(),
    ))
}

fn models(
    features: &[Feature],
    len: usize,
    gene: &str,
) -> Result<Vec<ProbeTranscriptModel>, EngineError> {
    let mut children: BTreeMap<String, Vec<&Feature>> = BTreeMap::new();
    let mut counts = BTreeMap::<String, usize>::new();
    let mut candidates = Vec::new();
    for (index, f) in features.iter().enumerate() {
        if f.kind.eq_ignore_ascii_case("exon") {
            for id in values(f, &["transcript_id", "transcript", "Parent", "parent"]) {
                children.entry(id).or_default().push(f);
            }
        } else if GentleEngine::probe_region_is_transcript_feature(f) {
            let ids = transcript_ids(f);
            for id in &ids {
                *counts.entry(id.clone()).or_default() += 1;
            }
            let genes = values(f, &["gene_id"]);
            if genes.contains(gene) {
                candidates.push((index, ids, genes.len()));
            }
        }
    }
    if candidates.is_empty() {
        return Err(EngineError::invalid_input(
            "No transcript feature with this exact gene_id on the selected sequence; labels and symbols are not substitutes",
        ));
    }
    let mut models = Vec::with_capacity(candidates.len());
    for (feature_index, ids, n_genes) in candidates {
        let id = if ids.len() == 1 {
            ids.into_iter().next()
        } else {
            None
        };
        let resolved = match id.as_deref() {
            _ if n_genes != 1 => Err("ambiguous_gene_id"),
            None => Err("missing_or_ambiguous_transcript_id"),
            Some(key) if counts[key] != 1 => Err("duplicate_transcript_id"),
            Some(key) => resolve_exons(
                &features[feature_index],
                children.get(key).map(Vec::as_slice).unwrap_or_default(),
                len,
                gene,
            ),
        };
        let (local_strand, exons_1based, issue) = match resolved {
            Ok((strand, exons)) => (Some(strand), exons, None),
            Err(reason) => (None, Vec::new(), Some(reason.into())),
        };
        models.push(ProbeTranscriptModel {
            feature_index,
            transcript_id: id,
            local_strand,
            exons_1based,
            issue,
        });
    }
    models.sort_by(|a, b| {
        a.transcript_id
            .cmp(&b.transcript_id)
            .then(a.feature_index.cmp(&b.feature_index))
    });
    Ok(models)
}

fn cell(model: &ProbeTranscriptModel, loc: Option<ProbeGeometry>) -> ProbeTranscriptCell {
    use ProbeTranscriptMatch::*;
    let mut hits = Vec::new();
    let mut overlap_bp = None;
    let kind = match loc.filter(|_| model.issue.is_none()) {
        None => Unknown,
        Some(ProbeGeometry::Interval(a, b)) => {
            let mut overlap = 0;
            for (index, &[start, end]) in model.exons_1based.iter().enumerate() {
                let shared =
                    GentleEngine::probe_region_range_overlap_bp(&(a - 1, b), &(start - 1, end));
                if shared != 0 {
                    hits.push(index + 1);
                    overlap += shared;
                }
            }
            overlap_bp = Some(overlap);
            if overlap == 0 {
                NoMatch
            } else if overlap == b - a + 1 {
                FullExon
            } else {
                PartialExon
            }
        }
        Some(ProbeGeometry::Junction(a, b)) => {
            // G13 supplies two bases in source order, not donor/acceptor
            // direction. Compare positions, then report in transcript order.
            let (lo, hi) = (a.min(b), a.max(b));
            for (i, pair) in model.exons_1based.windows(2).enumerate() {
                let (left, right) = if model.local_strand == Some('-') {
                    (1, 0)
                } else {
                    (0, 1)
                };
                if pair[left][1] == lo {
                    hits.push(i + left + 1);
                }
                if pair[right][0] == hi {
                    hits.push(i + right + 1);
                }
                if pair[left][1] == lo && pair[right][0] == hi {
                    return ProbeTranscriptCell {
                        kind: ExactJunction,
                        exon_ordinals: vec![i + 1, i + 2],
                        overlap_bp: None,
                    };
                }
            }
            hits.sort_unstable();
            hits.dedup();
            match hits.len() {
                0 => NoMatch,
                1 => UnpairedEdge,
                _ => NonAdjacentEdges,
            }
        }
    };
    ProbeTranscriptCell {
        kind,
        exon_ordinals: hits,
        overlap_bp,
    }
}

fn scope(cells: &[ProbeTranscriptCell]) -> ProbeModelScope {
    use ProbeModelScope::*;
    use ProbeTranscriptMatch::*;
    if cells.iter().any(|c| c.kind == Unknown) {
        return Unresolved;
    }
    let exact = cells
        .iter()
        .filter(|c| matches!(c.kind, FullExon | ExactJunction))
        .count();
    match (exact, cells.len()) {
        (0, _) => NoExactMatch,
        (1, 1) => SingleModel,
        (1, _) => OneOfMany,
        (n, total) if n == total => AllModels,
        _ => SharedSubset,
    }
}

impl GentleEngine {
    /// Matching and navigation must agree on one location across all assigned lanes.
    pub(crate) fn probe_transcript_locations(
        source: &GeneExpressionMapReport,
    ) -> BTreeMap<&str, Option<ProbeGeometry>> {
        let mut locations = BTreeMap::new();
        for p in source.lanes.iter().flat_map(|lane| &lane.probes) {
            locations
                .entry(p.feature_id.as_str())
                .and_modify(|previous| {
                    if *previous != p.local_1based {
                        *previous = None;
                    }
                })
                .or_insert(p.local_1based);
        }
        locations
    }
}

fn project(
    source: &GeneExpressionMapReport,
    models: &[ProbeTranscriptModel],
) -> Result<Vec<ProbeTranscriptRow>, EngineError> {
    let locations = GentleEngine::probe_transcript_locations(source);
    if locations.is_empty() {
        return Err(EngineError::invalid_input(
            "No assigned probes for this gene in the selected columns",
        ));
    }
    let n = locations.len();
    let exons = models.iter().map(|t| t.exons_1based.len()).sum::<usize>();
    if n.saturating_mul(models.len())
        .saturating_mul(source.lanes.len())
        > 100_000
        || n.saturating_mul(exons) > 5_000_000
    {
        return Err(EngineError::invalid_input(
            "Probe/transcript matrix too large; choose fewer contrasts or a smaller annotated locus",
        ));
    }
    Ok(locations
        .into_iter()
        .map(|(id, loc)| {
            let cells = models.iter().map(|t| cell(t, loc)).collect::<Vec<_>>();
            ProbeTranscriptRow {
                feature_id: id.to_owned(),
                scope: scope(&cells),
                cells,
            }
        })
        .collect())
}

impl GentleEngine {
    /// Compare complete checked locations, not the current viewport or heatmap colours.
    pub fn inspect_probe_transcript_matrix(
        &self,
        seq_id: &str,
        request: &GeneExpressionMapRequest,
    ) -> Result<ProbeTranscriptMatrixReport, EngineError> {
        if request.range_1based.is_some() {
            return Err(EngineError::invalid_input(
                "Transcript comparisons use the entire loaded window; omit range_1based",
            ));
        }
        let source = self.inspect_gene_expression_map(
            seq_id,
            &GeneExpressionMapRequest {
                format: HeatmapFormat::Json,
                ..request.clone()
            },
        )?;
        Self::transcript_matrix(&self.state().sequences[seq_id], source, request.format)
    }

    /// Project the live comparison, never file paths carried by its saved columns.
    #[cfg(feature = "desktop-gui")]
    pub(crate) fn live_probe_transcript_matrix(
        dna: &crate::dna_sequence::DNAsequence,
        report: &std::sync::Arc<gentle_protocol::gene_heatmap::GeneHeatmapReport>,
        tracks: &crate::engine::gene_probe_navigation::expression::ExpressionTracks,
        scale: f64,
    ) -> Result<ProbeTranscriptMatrixReport, EngineError> {
        if !tracks.matches_bases(dna.forward_bytes()) || !(0.01..=1000.0).contains(&scale) {
            return Err(EngineError::invalid_input(
                "Invalid DNA target or colour limit",
            ));
        }
        let mut source = Self::expression_map_report(report, tracks, [1, dna.len()])?;
        source.scale_max = scale;
        Self::transcript_matrix(dna, source, HeatmapFormat::Json)
    }

    fn transcript_matrix(
        dna: &crate::dna_sequence::DNAsequence,
        source: GeneExpressionMapReport,
        format: HeatmapFormat,
    ) -> Result<ProbeTranscriptMatrixReport, EngineError> {
        let transcripts = models(dna.features(), dna.len(), &source.gene_id)?;
        let rows = project(&source, &transcripts)?;
        let limitations = vec![
            "Only local transcript models with this exact gene_id were compared.".into(),
            "Local exon numbers may differ from full-length annotation.".into(),
            "No probe sequence or target-strand specificity, isoform abundance or observed splicing is inferred.".into(),
        ];
        let mut report = ProbeTranscriptMatrixReport {
            schema: PROBE_TRANSCRIPT_MATRIX_SCHEMA.into(),
            annotation_sha256: annotation_state_fingerprint_sha256(
                &source.seq_id,
                dna.len(),
                false,
                dna.features(),
            )?,
            source,
            transcripts,
            rows,
            limitations,
            svg: None,
            tsv: None,
        };
        match format {
            HeatmapFormat::Json => (),
            HeatmapFormat::Tsv => report.tsv = Some(display::tsv(&report)?),
            HeatmapFormat::Svg => report.svg = Some(display::svg(&report)?),
        }
        Ok(report)
    }

    /// Export the complete displayed snapshot, not a filtered list of visible rows.
    #[cfg(feature = "desktop-gui")]
    pub(crate) fn probe_transcript_export(
        report: &ProbeTranscriptMatrixReport,
        format: HeatmapFormat,
    ) -> Result<String, String> {
        match format {
            HeatmapFormat::Json => serde_json::to_string_pretty(report).map_err(|e| e.to_string()),
            HeatmapFormat::Tsv => display::tsv(report).map_err(|e| e.message),
            HeatmapFormat::Svg => display::svg(report).map_err(|e| e.message),
        }
    }
}
