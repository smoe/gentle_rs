//! Array columns and J1 partitions have different denominators. Missing is never zero.
use super::super::super::super::groups::text;
use super::super::super::display::{escape, label, rgb};
use super::super::display::{code, unique_labels};
use super::*;
use crate::engine::ObservedQualifiedCounts;
use gentle_protocol::gene_expression_map::ExpressionMapProbe;
use gentle_protocol::probe_transcripts::{ProbeTranscriptMatch, ProbeTranscriptRow};
use std::fmt::Write;

fn index(s: &GeneExpressionMapReport) -> Vec<BTreeMap<&str, &ExpressionMapProbe>> {
    s.lanes
        .iter()
        .map(|l| {
            l.probes
                .iter()
                .map(|p| (p.feature_id.as_str(), p))
                .collect()
        })
        .collect()
}

fn models(r: &ProbeJunctionReport, row: &ProbeTranscriptRow) -> String {
    r.matrix
        .transcripts
        .iter()
        .zip(&row.cells)
        .filter(|(_, c)| c.kind == ProbeTranscriptMatch::ExactJunction)
        .map(|(t, _)| {
            format!(
                "{}#{}",
                t.transcript_id.as_deref().unwrap_or("?"),
                t.feature_index
            )
        })
        .collect::<Vec<_>>()
        .join("; ")
}

fn counts(q: &ObservedQualifiedCounts) -> [String; 4] {
    [
        q.qualified_only,
        q.insufficient_only,
        q.unassessed_only,
        q.mixed,
    ]
    .map(|n| n.to_string())
}

pub(super) fn tsv(r: &ProbeJunctionReport) -> Result<String, EngineError> {
    fn error(e: impl std::fmt::Display) -> EngineError {
        EngineError::internal(format!("Cannot export probe junction TSV: {e}"))
    }
    let s = &r.matrix.source;
    unique_labels(s.lanes.iter().map(|l| l.column.as_str()))?;
    unique_labels(r.rows.iter().map(|row| row.feature_id.as_str()))?;
    let probes = index(s);
    let mut w = csv::WriterBuilder::new()
        .delimiter(b'\t')
        .from_writer(Vec::new());
    w.write_record([
        "seq_id",
        "group",
        "gene_id",
        "feature_id",
        "column",
        "contrast",
        "probe_present",
        "log_fc",
        "adj_p",
        "call",
        "placement",
        "scope",
        "exact_junction_models",
        "genome_id",
        "chromosome",
        "left_exon_base_1based",
        "right_exon_base_1based",
        "skip_start_0based",
        "skip_end_exclusive",
        "status",
        "reason",
        "junction_id",
        "j1_orientation",
        "definite_qualified_only",
        "definite_insufficient_only",
        "definite_unassessed_only",
        "definite_mixed",
        "possible_only_qualified_only",
        "possible_only_insufficient_only",
        "possible_only_unassessed_only",
        "possible_only_mixed",
        "dna_sha256",
        "annotation_sha256",
        "original_sha256",
        "coordinates_sha256",
        "report_sha256",
        "contrast_sha256",
        "reference_fasta_sha256",
        "j1_report_content_sha256",
        "assessment_sha256",
    ])
    .map_err(error)?;
    for (row, model) in r.rows.iter().zip(&r.matrix.rows) {
        let ev = row.junction_id.as_ref().and_then(|id| r.evidence.get(id));
        let pair = |p: Option<[usize; 2]>| p.map(|v| v.map(|n| n.to_string())).unwrap_or_default();
        let matched = text(&models(r, model));
        for (lane, lookup) in s.lanes.iter().zip(&probes) {
            let p = lookup.get(row.feature_id.as_str()).copied();
            let mut fields = vec![
                text(&s.seq_id),
                text(&s.group),
                text(&s.gene_id),
                text(&row.feature_id),
                text(&lane.column),
                text(&lane.contrast),
                p.is_some().to_string(),
                p.and_then(|v| v.log_fc)
                    .map(|x| x.to_string())
                    .unwrap_or_default(),
                p.and_then(|v| v.adj_p)
                    .map(|x| x.to_string())
                    .unwrap_or_default(),
                code(p.map(|v| v.call))?,
                code(p.map(|v| v.placement))?,
                code(Some(model.scope))?,
                matched.clone(),
                text(&s.genome_id),
                text(&s.chromosome),
            ];
            fields.extend(pair(row.exon_edges_1based));
            fields.extend(pair(row.skipped_interval_0based));
            fields.extend([
                code(Some(row.status))?,
                row.reason.clone(),
                row.junction_id.clone().unwrap_or_default(),
                ev.and_then(|v| v.orientation)
                    .map(|c| c.to_string())
                    .unwrap_or_default(),
            ]);
            fields.extend(ev.map(|v| counts(&v.support.definite)).unwrap_or_default());
            fields.extend(
                ev.map(|v| counts(&v.support.possible_only))
                    .unwrap_or_default(),
            );
            fields.extend(
                [
                    &s.dna_sha256,
                    &r.matrix.annotation_sha256,
                    &s.original_sha256,
                    &s.coordinates_sha256,
                    &lane.report_sha256,
                    &lane.contrast_sha256,
                    &r.reference_fasta_sha256,
                    &r.junction_report.report_content_sha256,
                    &r.assessment_sha256,
                ]
                .into_iter()
                .cloned(),
            );
            w.write_record(fields).map_err(error)?;
            if w.get_ref().len() > 64_000_000 {
                return Err(EngineError::invalid_input(
                    "Probe junction TSV exceeds 64 MB",
                ));
            }
        }
    }
    let bytes = w.into_inner().map_err(error)?;
    if bytes.len() > 64_000_000 {
        return Err(EngineError::invalid_input(
            "Probe junction TSV exceeds 64 MB",
        ));
    }
    String::from_utf8(bytes).map_err(error)
}

pub(super) fn svg(r: &ProbeJunctionReport) -> Result<String, EngineError> {
    let s = &r.matrix.source;
    let probes = index(s);
    let w = 1210 + 172 * s.lanes.len();
    let h = 192 + 36 * r.rows.len();
    let mut out = format!(
        r##"<svg xmlns="http://www.w3.org/2000/svg" width="{w}" height="{h}" viewBox="0 0 {w} {h}"><title>Probe and RNA junctions: {}</title><desc>J1 {} | assessment {} | FASTA {} | DNA {} | annotation {} | coordinates {} | original {}</desc><rect width="100%" height="100%" fill="white"/><g font-family="monospace" font-size="12" fill="#163249"><text x="20" y="32" font-size="19" font-weight="bold">{} / {} / {}:{}</text>
<text x="20" y="58">Exact = same physical skip, not isoform expression. Counts are J1 records, not array samples. Do not sum shared skips.</text>
<text x="20" y="80">Counts: qualified only / insufficient only / unassessed only / mixed. NA is not zero. Not observed refers only to the saved report.</text>
<text x="20" y="102">Exon bases: genomic, 1-based. Models: exact junction geometry only. Saved logFC scale +/-{}.</text>
<path d="M20 146 H{w}" stroke="#b1c2cb"/>
<text x="20" y="136">PROBE</text><text x="212" y="136">EXON BASES</text><text x="432" y="136">J1 MATCH</text><text x="634" y="136">DEFINITE</text><text x="816" y="136">POSSIBLE ONLY</text><text x="998" y="136">MODELS</text>"##,
        escape(&s.gene_id),
        escape(&r.junction_report.report_content_sha256),
        escape(&r.assessment_sha256),
        escape(&r.reference_fasta_sha256),
        escape(&s.dna_sha256),
        escape(&r.matrix.annotation_sha256),
        escape(&s.coordinates_sha256),
        escape(&s.original_sha256),
        label(&s.gene_id, 28),
        label(&s.group, 34),
        label(&s.genome_id, 32),
        label(&s.chromosome, 22),
        s.scale_max
    );
    for (i, lane) in s.lanes.iter().enumerate() {
        let _ = write!(
            out,
            r#"<g><title>{} / {} | {} | {}</title><text x="{}" y="118">logFC</text><text x="{}" y="136">{}</text></g>"#,
            escape(&lane.column),
            escape(&lane.contrast),
            escape(&lane.report_sha256),
            escape(&lane.contrast_sha256),
            1208 + 172 * i,
            1208 + 172 * i,
            label(&lane.column, 19)
        );
    }
    for (i, (row, m)) in r.rows.iter().zip(&r.matrix.rows).enumerate() {
        let y = 152 + i * 36;
        let base = y + 20;
        let ev = row.junction_id.as_ref().and_then(|id| r.evidence.get(id));
        let definite = ev
            .map(|e| counts(&e.support.definite).join("/"))
            .unwrap_or_else(|| "NA".into());
        let possible = ev
            .map(|e| counts(&e.support.possible_only).join("/"))
            .unwrap_or_else(|| "NA".into());
        let edges = row
            .exon_edges_1based
            .map(|[a, b]| format!("{a} / {b}"))
            .unwrap_or_else(|| "NA".into());
        let matched = models(r, m);
        let color = match row.status {
            Status::Exact => "#d5f1e7",
            Status::NotObservedInReport => "#e7eef6",
            Status::NotAssessable => "#ffebc5",
            Status::NotJunction => "#f4f4f4",
        };
        let _ = write!(
            out,
            r#"<g><title>{} | {} | {} | {} | {} | {} | {}</title><rect x="424" y="{y}" width="198" height="30" rx="4" fill="{color}"/><text x="20" y="{base}">{}</text><text x="212" y="{base}">{}</text><text x="432" y="{base}">{}</text><text x="634" y="{base}">{}</text><text x="816" y="{base}">{}</text><text x="998" y="{base}">{}</text></g>"#,
            escape(&row.feature_id),
            edges,
            escape(&row.reason),
            escape(row.junction_id.as_deref().unwrap_or("NA")),
            definite,
            possible,
            escape(&matched),
            label(&row.feature_id, 23),
            label(&edges, 26),
            code(Some(row.status))?,
            label(&definite, 21),
            label(&possible, 21),
            label(&matched, 24)
        );
        for (j, lookup) in probes.iter().enumerate() {
            let p = lookup.get(row.feature_id.as_str()).copied();
            let (bg, fg, caption) = GentleEngine::probe_transcript_measurement(p, s.scale_max);
            let x = 1200 + 172 * j;
            let _ = write!(
                out,
                r#"<rect x="{x}" y="{y}" width="168" height="30" rx="4" fill="{}"/><text x="{}" y="{base}" fill="{fg}">{}</text>"#,
                rgb(bg),
                x + 8,
                escape(&caption)
            );
        }
        if out.len() + "</g></svg>".len() > 64_000_000 {
            return Err(EngineError::invalid_input(
                "Probe junction SVG exceeds 64 MB",
            ));
        }
    }
    out.push_str("</g></svg>");
    Ok(out)
}
