//! G16: materialize a read-only report from the same verified probe tracks as the DNA window.

use super::super::super::groups::text;
use super::display::{code, unique_labels};
use super::{EngineError, GentleEngine};
use crate::engine::gene_probe_navigation::{LiveProbeAudit, expression::ExpressionTracks};
use gentle_protocol::gene_expression_map::*;
use gentle_protocol::gene_heatmap::*;
use gentle_protocol::gene_set_heatmap::HeatmapFormat;
use std::collections::{BTreeMap, BTreeSet};
use std::sync::Arc;

fn load(request: &GeneExpressionMapRequest) -> Result<GeneHeatmapReport, EngineError> {
    let options = GeneHeatmapOptions {
        search: request.probe_audit.gene_id.clone(),
        scale_max: request.scale_max,
        ..Default::default()
    };
    let group = request.group.clone();
    // Never consume an embedded audit. Check the two user-supplied TSVs against
    // the same freshly reconstructed measurements used to produce the map.
    let query = match (&request.comparison, &request.reports) {
        (Some(path), None) => GeneHeatmapQuery::Comparison {
            comparison: path.clone(),
            group,
            probe_audit: None,
            options,
            format: HeatmapFormat::Json,
        },
        (None, Some(reports)) => GeneHeatmapQuery::Reports(GeneHeatmapRequest {
            reports: reports.clone(),
            group,
            probe_audit: None,
            options,
            format: HeatmapFormat::Json,
        }),
        _ => {
            return Err(EngineError::invalid_input(
                "Supply either comparison or reports, not both",
            ));
        }
    };
    GentleEngine::inspect_gene_heatmap_query(&query)
}

fn project_lanes(
    report: &GeneHeatmapReport,
    tracks: &ExpressionTracks,
    [start, end]: [usize; 2],
) -> Result<Vec<ExpressionMapLane>, EngineError> {
    let audit = tracks.audit.report();
    let row = report
        .rows
        .iter()
        .find(|r| r.gene_id == tracks.gene)
        .ok_or_else(|| EngineError::invalid_input("Missing checked gene"))?;
    let mut lanes = Vec::new();
    for lane in &tracks.lanes {
        let cell = &row.cells[lane.column];
        let positions = lane
            .marks
            .iter()
            .map(|m| (m.feature_id.as_str(), m.local))
            .collect::<BTreeMap<_, _>>();
        let mut probes = Vec::with_capacity(cell.features.len());
        for f in &cell.features {
            let proof = audit
                .rows
                .binary_search_by(|p| p.feature_id.cmp(&f.feature_id))
                .ok()
                .map(|i| &audit.rows[i]);
            let local = positions.get(f.feature_id.as_str()).copied();
            let placement = match local {
                Some(mark) => mark.placement(start - 1, end),
                None => *lane
                    .omissions
                    .get(&f.feature_id)
                    .ok_or_else(|| EngineError::internal("Missing probe disposition"))?,
            };
            let genomic = proof
                .filter(|p| {
                    p.status == ProbeAnnotationStatus::Matched
                        && placement != ProbePlacement::AssignmentMismatch
                })
                .and_then(|p| p.coordinates.clone());
            probes.push(ExpressionMapProbe {
                feature_id: f.feature_id.clone(),
                log_fc: f.log_fc,
                adj_p: f.adj_p,
                call: f.status,
                audit_status: proof.map(|p| p.status),
                audit_reason: proof.map(|p| p.reason.clone()),
                placement,
                genomic,
                local_1based: local.map(|m| m.one_based()),
            });
        }
        lanes.push(ExpressionMapLane {
            column: lane.label.clone(),
            contrast: lane.contrast.clone(),
            report_sha256: lane.report_sha256.clone(),
            contrast_sha256: lane.contrast_sha256.clone(),
            cell_status: cell.status,
            probes,
        });
    }
    Ok(lanes)
}

impl GentleEngine {
    /// Resolve explicit contrast labels in comparison order, without executing
    /// any saved analysis or opening file paths embedded in a saved report.
    pub fn inspect_gene_expression_map(
        &self,
        seq_id: &str,
        request: &GeneExpressionMapRequest,
    ) -> Result<GeneExpressionMapReport, EngineError> {
        let dna = self.state().sequences.get(seq_id).ok_or_else(|| {
            EngineError::invalid_input(format!("Unknown DNA sequence '{seq_id}'"))
        })?;
        let range = request.range_1based.unwrap_or([1, dna.len()]);
        let [start, end] = range;
        if start == 0 || start > end || end > dna.len() {
            return Err(EngineError::invalid_input(
                "Expected a 1-based inclusive range within the loaded sequence",
            ));
        }
        if !(1..=64).contains(&request.columns.len()) {
            return Err(EngineError::invalid_input(
                "Select 1 to 64 distinct contrast columns",
            ));
        }
        let report = Arc::new(load(request)?);
        let mut columns = BTreeSet::new();
        for label in &request.columns {
            let i = report
                .columns
                .iter()
                .position(|c| c.input.label == *label)
                .ok_or_else(|| {
                    EngineError::invalid_input(format!("Unknown contrast column '{label}'"))
                })?;
            if !columns.insert(i) {
                return Err(EngineError::invalid_input(format!(
                    "Duplicate contrast column '{label}'"
                )));
            }
        }
        let audit = Arc::new(
            LiveProbeAudit::check(&report, &request.probe_audit)
                .map_err(EngineError::invalid_input)?,
        );
        let tracks = audit
            .project_window(self, seq_id, &report, &columns, None)
            .map_err(EngineError::invalid_input)?;
        let mut result = Self::expression_map_report(&report, &tracks, range)?;
        match request.format {
            HeatmapFormat::Json => {}
            HeatmapFormat::Tsv => result.tsv = Some(expression_tsv(&result)?),
            HeatmapFormat::Svg => {
                if tracks.lanes.iter().all(|l| l.marks.is_empty()) {
                    return Err(EngineError::invalid_input(
                        "No corroborated probes on this sequence; inspect JSON or TSV for reasons",
                    ));
                }
                audit
                    .recheck_sources()
                    .map_err(EngineError::invalid_input)?;
                result.svg = Some(
                    crate::render_export::export_expression_svg(
                        self,
                        &tracks,
                        tracks.scale,
                        start - 1,
                        end - start + 1,
                    )
                    .map_err(EngineError::invalid_input)?,
                );
            }
        }
        Ok(result)
    }

    pub(super) fn expression_map_report(
        report: &Arc<GeneHeatmapReport>,
        tracks: &ExpressionTracks,
        range: [usize; 2],
    ) -> Result<GeneExpressionMapReport, EngineError> {
        if !tracks.source.ptr_eq(&Arc::downgrade(report)) {
            return Err(EngineError::invalid_input("The source heatmap has changed"));
        }
        let anchor = &tracks.anchor;
        let checked = tracks.audit.report();
        let mut result = GeneExpressionMapReport {
            schema: GENE_EXPRESSION_MAP_SCHEMA.into(),
            seq_id: tracks.seq_id.clone(),
            dna_sha256: tracks.dna_sha256.clone(),
            genome_id: tracks.genome.clone(),
            chromosome: anchor.chromosome.clone(),
            anchor_1based: [anchor.start_1based, anchor.end_1based],
            anchor_strand: anchor
                .strand
                .ok_or_else(|| EngineError::invalid_input("Missing anchor strand"))?,
            range_1based: range,
            group: report.group.clone(),
            gene_id: tracks.gene.clone(),
            gene_column: checked.gene_column,
            audit_column: checked.request.column.clone(),
            audit_report_sha256: checked.report_sha256.clone(),
            audit_contrast_sha256: checked.contrast_sha256.clone(),
            original_sha256: checked.original_sha256.clone(),
            coordinates_sha256: checked.coordinates_sha256.clone(),
            scale_max: tracks.scale,
            lanes: project_lanes(report, tracks, range)?,
            limitations: report.limitations.clone(),
            tsv: None,
            svg: None,
        };
        result.limitations.push("Saved probe measurements only. Coordinate overlap does not establish isoform identity or splicing.".into());
        Ok(result)
    }
}

fn geometry(geometry: Option<ProbeGeometry>) -> [String; 3] {
    match geometry {
        Some(ProbeGeometry::Interval(a, b)) => ["interval".into(), a.to_string(), b.to_string()],
        Some(ProbeGeometry::Junction(a, b)) => ["junction".into(), a.to_string(), b.to_string()],
        None => Default::default(),
    }
}

fn expression_tsv(report: &GeneExpressionMapReport) -> Result<String, EngineError> {
    fn error(e: impl std::fmt::Display) -> EngineError {
        EngineError::internal(format!("Cannot export expression map TSV: {e}"))
    }
    unique_labels(report.lanes.iter().map(|l| l.column.as_str()))?;
    unique_labels(
        report
            .lanes
            .iter()
            .flat_map(|l| l.probes.iter().map(|p| p.feature_id.as_str())),
    )?;
    let mut writer = csv::WriterBuilder::new()
        .delimiter(b'\t')
        .from_writer(Vec::new());
    writer
        .write_record([
            "seq_id",
            "group",
            "gene_id",
            "column",
            "contrast",
            "cell_status",
            "feature_id",
            "log_fc",
            "adj_p",
            "call",
            "audit_status",
            "placement",
            "probe_chromosome",
            "probe_strand",
            "genomic_kind",
            "genomic_a_1based",
            "genomic_b_1based",
            "local_kind",
            "local_a_1based",
            "local_b_1based",
            "view_start_1based",
            "view_end_1based",
            "scale_max",
            "genome_id",
            "chromosome",
            "anchor_start_1based",
            "anchor_end_1based",
            "anchor_strand",
            "dna_sha256",
            "gene_column",
            "audit_column",
            "audit_report_sha256",
            "audit_contrast_sha256",
            "original_sha256",
            "coordinates_sha256",
            "report_sha256",
            "contrast_sha256",
            "exon_id",
            "audit_reason",
        ])
        .map_err(error)?;
    for lane in &report.lanes {
        // Preserve empty columns without inventing a feature or a zero value.
        for i in 0..lane.probes.len().max(1) {
            let p = lane.probes.get(i);
            let genomic = p.and_then(|p| p.genomic.as_ref());
            let [kind, a, b] = geometry(genomic.map(|g| g.geometry));
            let [local, x, y] = geometry(p.and_then(|p| p.local_1based));
            writer
                .write_record([
                    text(&report.seq_id),
                    text(&report.group),
                    text(&report.gene_id),
                    text(&lane.column),
                    text(&lane.contrast),
                    code(Some(lane.cell_status))?,
                    p.map(|p| text(&p.feature_id)).unwrap_or_default(),
                    p.and_then(|p| p.log_fc)
                        .map(|v| v.to_string())
                        .unwrap_or_default(),
                    p.and_then(|p| p.adj_p)
                        .map(|v| v.to_string())
                        .unwrap_or_default(),
                    code(p.map(|p| p.call))?,
                    code(p.and_then(|p| p.audit_status))?,
                    code(p.map(|p| p.placement))?,
                    genomic.map(|g| text(&g.chromosome)).unwrap_or_default(),
                    genomic.and_then(|g| g.strand.clone()).unwrap_or_default(),
                    kind,
                    a,
                    b,
                    local,
                    x,
                    y,
                    report.range_1based[0].to_string(),
                    report.range_1based[1].to_string(),
                    report.scale_max.to_string(),
                    text(&report.genome_id),
                    text(&report.chromosome),
                    report.anchor_1based[0].to_string(),
                    report.anchor_1based[1].to_string(),
                    report.anchor_strand.to_string(),
                    report.dna_sha256.clone(),
                    code(Some(report.gene_column))?,
                    text(&report.audit_column),
                    report.audit_report_sha256.clone(),
                    report.audit_contrast_sha256.clone(),
                    report.original_sha256.clone(),
                    report.coordinates_sha256.clone(),
                    lane.report_sha256.clone(),
                    lane.contrast_sha256.clone(),
                    genomic
                        .and_then(|g| g.exon_id.as_deref())
                        .map(text)
                        .unwrap_or_default(),
                    p.and_then(|p| p.audit_reason.as_deref())
                        .map(text)
                        .unwrap_or_default(),
                ])
                .map_err(error)?;
        }
    }
    String::from_utf8(writer.into_inner().map_err(error)?).map_err(error)
}
