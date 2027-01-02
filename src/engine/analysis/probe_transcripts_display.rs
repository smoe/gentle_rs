//! Long-form evidence table and matrix figure from the same G17 cells.
use super::super::super::super::groups::text;
use super::super::super::display::{compact, escape, label, rgb};
use super::super::display::{code, unique_labels};
use super::*;
use gentle_protocol::gene_expression_map::ExpressionMapProbe;
use std::fmt::Write;

fn index(source: &GeneExpressionMapReport) -> Vec<BTreeMap<&str, &ExpressionMapProbe>> {
    source
        .lanes
        .iter()
        .map(|lane| {
            lane.probes
                .iter()
                .map(|p| (p.feature_id.as_str(), p))
                .collect()
        })
        .collect()
}

fn ordinals(cell: &ProbeTranscriptCell) -> String {
    cell.exon_ordinals
        .iter()
        .map(|n| n.to_string())
        .collect::<Vec<_>>()
        .join(",")
}

fn geometry(loc: Option<ProbeGeometry>) -> String {
    match loc {
        Some(ProbeGeometry::Interval(a, b)) => format!("{a}..{b}"),
        Some(ProbeGeometry::Junction(a, b)) => format!("edges:{a},{b}"),
        None => String::new(),
    }
}

fn number(n: Option<f64>) -> String {
    n.map(|v| v.to_string()).unwrap_or_default()
}

pub(super) fn tsv(r: &ProbeTranscriptMatrixReport) -> Result<String, EngineError> {
    fn error(e: impl std::fmt::Display) -> EngineError {
        EngineError::internal(format!("Cannot export probe/transcript TSV: {e}"))
    }
    let s = &r.source;
    unique_labels(s.lanes.iter().map(|l| l.column.as_str()))?;
    unique_labels(r.rows.iter().map(|row| row.feature_id.as_str()))?;
    unique_labels(
        r.transcripts
            .iter()
            .filter_map(|t| t.transcript_id.as_deref()),
    )?;
    let probes = index(s);
    let mut w = csv::WriterBuilder::new()
        .delimiter(b'\t')
        .from_writer(Vec::new());
    w.write_record([
        "seq_id",
        "group",
        "gene_id",
        "feature_id",
        "scope",
        "transcript_id",
        "feature_index",
        "model_issue",
        "local_strand",
        "match",
        "exon_ordinals",
        "overlap_bp",
        "column",
        "contrast",
        "cell_status",
        "probe_present",
        "log_fc",
        "adj_p",
        "call",
        "placement",
        "audit_status",
        "audit_reason",
        "local_1based",
        "genomic_1based",
        "probe_chromosome",
        "probe_strand",
        "genome_id",
        "chromosome",
        "anchor_start_1based",
        "anchor_end_1based",
        "anchor_strand",
        "dna_sha256",
        "annotation_sha256",
        "audit_column",
        "original_sha256",
        "coordinates_sha256",
        "audit_report_sha256",
        "audit_contrast_sha256",
        "report_sha256",
        "contrast_sha256",
    ])
    .map_err(error)?;
    for row in &r.rows {
        for (t, c) in r.transcripts.iter().zip(&row.cells) {
            for (lane, lookup) in s.lanes.iter().zip(&probes) {
                let p = lookup.get(row.feature_id.as_str()).copied();
                let g = p.and_then(|p| p.genomic.as_ref());
                w.write_record([
                    text(&s.seq_id),
                    text(&s.group),
                    text(&s.gene_id),
                    text(&row.feature_id),
                    code(Some(row.scope))?,
                    t.transcript_id.as_deref().map(text).unwrap_or_default(),
                    t.feature_index.to_string(),
                    t.issue.clone().unwrap_or_default(),
                    t.local_strand.map(|c| c.to_string()).unwrap_or_default(),
                    code(Some(c.kind))?,
                    ordinals(c),
                    c.overlap_bp.map(|n| n.to_string()).unwrap_or_default(),
                    text(&lane.column),
                    text(&lane.contrast),
                    code(Some(lane.cell_status))?,
                    p.is_some().to_string(),
                    number(p.and_then(|p| p.log_fc)),
                    number(p.and_then(|p| p.adj_p)),
                    code(p.map(|p| p.call))?,
                    code(p.map(|p| p.placement))?,
                    code(p.and_then(|p| p.audit_status))?,
                    p.and_then(|p| p.audit_reason.as_deref())
                        .map(text)
                        .unwrap_or_default(),
                    geometry(p.and_then(|p| p.local_1based)),
                    geometry(g.map(|g| g.geometry)),
                    g.map(|g| text(&g.chromosome)).unwrap_or_default(),
                    g.and_then(|g| g.strand.clone()).unwrap_or_default(),
                    text(&s.genome_id),
                    text(&s.chromosome),
                    s.anchor_1based[0].to_string(),
                    s.anchor_1based[1].to_string(),
                    s.anchor_strand.to_string(),
                    s.dna_sha256.clone(),
                    r.annotation_sha256.clone(),
                    text(&s.audit_column),
                    s.original_sha256.clone(),
                    s.coordinates_sha256.clone(),
                    s.audit_report_sha256.clone(),
                    s.audit_contrast_sha256.clone(),
                    lane.report_sha256.clone(),
                    lane.contrast_sha256.clone(),
                ])
                .map_err(error)?;
            }
        }
    }
    String::from_utf8(w.into_inner().map_err(error)?).map_err(error)
}

impl GentleEngine {
    pub(crate) fn probe_transcript_badge(c: &ProbeTranscriptCell) -> ([u8; 3], String) {
        use ProbeTranscriptMatch::*;
        const EXACT: [u8; 3] = [200, 238, 229];
        const PARTIAL: [u8; 3] = [255, 232, 183];
        match c.kind {
            FullExon => (EXACT, format!("E{}", ordinals(c))),
            ExactJunction => (
                EXACT,
                format!("E{} > E{}", c.exon_ordinals[0], c.exon_ordinals[1]),
            ),
            PartialExon => (PARTIAL, format!("partial E{}", ordinals(c))),
            UnpairedEdge => (PARTIAL, "edge only".into()),
            NonAdjacentEdges => (PARTIAL, "not adjacent".into()),
            NoMatch => ([239, 243, 246], "-".into()),
            Unknown => ([225, 227, 231], "?".into()),
        }
    }

    pub(crate) fn probe_transcript_measurement(
        p: Option<&ExpressionMapProbe>,
        scale: f64,
    ) -> ([u8; 3], &'static str, String) {
        if let Some(p) = p
            && let (Some(fc), Some(_)) = (p.log_fc, p.adj_p)
        {
            let v = fc / scale;
            let fg = if v.abs() > 0.68 { "white" } else { "#172d40" };
            return (
                GentleEngine::gene_heatmap_color(v),
                fg,
                format!(
                    "{}{}",
                    if fc < 0.0 {
                        "-"
                    } else if fc > 0.0 {
                        "+"
                    } else {
                        ""
                    },
                    compact(fc.abs())
                ),
            );
        }
        (
            [239, 243, 246],
            "#526375",
            if p.is_some() { "NA" } else { "absent" }.into(),
        )
    }
}

pub(super) fn svg(r: &ProbeTranscriptMatrixReport) -> Result<String, EngineError> {
    let s = &r.source;
    let probes = index(s);
    let start = 368;
    let count = r.transcripts.len() + s.lanes.len();
    let w = (start + count * 174 + 22).max(990);
    let h = 208 + r.rows.len() * 34;
    let mut out = format!(
        r##"<svg xmlns="http://www.w3.org/2000/svg" width="{w}" height="{h}" viewBox="0 0 {w} {h}"><title>Probe and transcript geometry: {}</title><desc>DNA {} | annotation {} | original {} | coordinates {}</desc><rect width="100%" height="100%" fill="white"/><g font-family="monospace" font-size="12" fill="#172d40"><text x="20" y="32" font-weight="bold" font-size="19">{} / {}</text><text x="20" y="56">{} | {} | Probes: {} | Local transcript models: {} | saved logFC +/-{}</text><text x="20" y="79">E = fully within exon   E &gt; E = exact junction   partial / edge only / non-adjacent = not exact   - = no match   ? = unresolved</text><text x="20" y="99">Geometry only, not isoform expression or specificity. NA = incomplete measurement; absent = no assigned probe.</text><text x="20" y="157">PROBE</text><text x="218" y="157">EXACT MATCHES</text>"##,
        escape(&s.gene_id),
        escape(&s.dna_sha256),
        escape(&r.annotation_sha256),
        escape(&s.original_sha256),
        escape(&s.coordinates_sha256),
        label(&s.gene_id, 35),
        label(&s.group, 38),
        label(&s.seq_id, 26),
        label(&s.genome_id, 26),
        r.rows.len(),
        r.transcripts.len(),
        s.scale_max
    );
    for (i, t) in r.transcripts.iter().enumerate() {
        let x = start + 174 * i + 8;
        let id = t.transcript_id.as_deref().unwrap_or("unknown ID");
        let detail = format!(
            "{} | feature {} | {} | local exons {:?}",
            id,
            t.feature_index,
            t.issue.as_deref().unwrap_or("resolved"),
            t.exons_1based
        );
        let _ = write!(
            out,
            r##"<g><title>{}</title><text x="{x}" y="133" fill="#11715f">MODEL {} / {}</text><text x="{x}" y="157">{}</text></g>"##,
            escape(&detail),
            i + 1,
            t.local_strand.unwrap_or('?'),
            label(id, 20)
        );
    }
    for (i, lane) in s.lanes.iter().enumerate() {
        let x = start + 174 * (i + r.transcripts.len()) + 8;
        let _ = write!(
            out,
            r##"<g><title>{} / {} | {} | {}</title><text x="{x}" y="133" fill="#3457a4">logFC / {}</text><text x="{x}" y="157">{}</text></g>"##,
            escape(&lane.column),
            escape(&lane.contrast),
            escape(&lane.report_sha256),
            escape(&lane.contrast_sha256),
            i + 1,
            label(&lane.column, 20)
        );
    }
    for (i, row) in r.rows.iter().enumerate() {
        let y = 172 + 34 * i;
        let baseline = y + 20;
        let _ = write!(
            out,
            r##"<g><title>{}</title><text x="20" y="{baseline}">{}</text><text x="218" y="{baseline}">{}</text>"##,
            escape(&row.feature_id),
            label(&row.feature_id, 24),
            code(Some(row.scope))?.replace('_', " ")
        );
        for (j, c) in row.cells.iter().enumerate() {
            let x = start + 174 * j;
            let (fill, caption) = GentleEngine::probe_transcript_badge(c);
            let fill = rgb(fill);
            let _ = write!(
                out,
                r#"<g><title>{}; exons {}; overlap {} bp</title><rect x="{x}" y="{y}" width="170" height="30" rx="4" fill="{fill}"/><text x="{}" y="{baseline}">{}</text></g>"#,
                code(Some(c.kind))?,
                ordinals(c),
                c.overlap_bp
                    .map(|n| n.to_string())
                    .unwrap_or_else(|| "NA".into()),
                x + 8,
                label(&caption, 20)
            );
        }
        for (j, lookup) in probes.iter().enumerate() {
            let x = start + 174 * (j + r.transcripts.len());
            let p = lookup.get(row.feature_id.as_str()).copied();
            let (bg, fg, caption) = GentleEngine::probe_transcript_measurement(p, s.scale_max);
            let bg = rgb(bg);
            let detail = match p {
                Some(p) => format!(
                    "{} | {} | logFC {} | adjusted p {} | {} | {}",
                    code(Some(p.placement))?,
                    geometry(p.local_1based),
                    number(p.log_fc),
                    number(p.adj_p),
                    code(Some(p.call))?,
                    p.audit_reason.as_deref().unwrap_or("")
                ),
                None => "No assigned probe in this lane".into(),
            };
            let _ = write!(
                out,
                r#"<g><title>{}</title><rect x="{x}" y="{y}" width="170" height="30" rx="4" fill="{bg}"/><text x="{}" y="{baseline}" fill="{fg}">{caption}</text></g>"#,
                escape(&detail),
                x + 8
            );
        }
        out.push_str("</g>");
    }
    out.push_str("</g></svg>");
    Ok(out)
}
