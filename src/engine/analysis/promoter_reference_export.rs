//! Portable EPD inspection output: the exact report or a rectangular start comparison.

use super::*;
use std::io::{self, Write};
use std::path::Path;

// Names and transcript lists can be repeated across many comparison rows.
struct LimitedWriter<W> {
    inner: W,
    remaining: usize,
}

impl<W: Write> Write for LimitedWriter<W> {
    fn write(&mut self, bytes: &[u8]) -> io::Result<usize> {
        if bytes.len() > self.remaining {
            return Err(io::Error::other("EPD export exceeds 128 MiB"));
        }
        let n = self.inner.write(bytes)?;
        self.remaining -= n;
        Ok(n)
    }

    fn flush(&mut self) -> io::Result<()> {
        self.inner.flush()
    }
}

fn output_error(error: impl std::fmt::Display) -> EngineError {
    EngineError::new(ErrorCode::Io, format!("Cannot export EPD report: {error}"))
}

impl GentleEngine {
    pub(crate) fn export_promoter_references(
        &self,
        request: &PromoterReferenceRequest,
        path: &str,
        expected: Option<&str>,
    ) -> Result<PromoterReferenceReport, EngineError> {
        let destination = Path::new(path);
        let extension = destination
            .extension()
            .and_then(|ext| ext.to_str())
            .unwrap_or_default();
        if path.trim() != path
            || path.ends_with(['/', '\\'])
            || !(extension.eq_ignore_ascii_case("json") || extension.eq_ignore_ascii_case("tsv"))
        {
            return Err(invalid(
                "Choose a new .json or .tsv file for the EPD report",
            ));
        }
        let output = self.json_report_destination(path, "epd_reference_export")?;
        let report = self.reviewed_promoter_references(request, expected)?;
        output.publish_with(|staged| {
            let mut out = io::BufWriter::new(LimitedWriter {
                inner: &mut *staged,
                remaining: 128 * 1024 * 1024,
            });
            if extension.eq_ignore_ascii_case("json") {
                serde_json::to_writer_pretty(&mut out, &report).map_err(output_error)?;
            } else {
                write_tsv(&report, &mut out)?;
            }
            out.flush().map_err(output_error)?;
            drop(out);
            staged.as_file().sync_all().map_err(output_error)
        })?;
        Ok(report)
    }
}

// Defend text cells against spreadsheet formulas without turning signed offsets into text.
fn text(value: &str) -> String {
    let mut field = value.replace(['\r', '\n', '\t'], " ");
    if field.trim_start().starts_with(['=', '+', '-', '@']) {
        field.insert(0, '\'');
    }
    field
}

#[derive(serde::Serialize)]
struct StartRow<'a> {
    promoter_id: Option<String>,
    gene_symbol: Option<String>,
    ensembl_gene_ids: String,
    contig: Option<String>,
    genomic_strand: Option<char>,
    epd_tss_1based: Option<usize>,
    epd_local_1based: Option<usize>,
    comparison: &'static str,
    blocker: Option<PromoterComparisonBlocker>,
    locus_status: Option<PromoterLocusStatus>,
    tss_id: Option<String>,
    annotated_tss_1based: Option<u64>,
    annotated_local_1based: Option<usize>,
    offset_bp: Option<i64>,
    annotation_source: Option<String>,
    annotated_gene_id: Option<String>,
    transcript_ids_json: Option<String>,
    seq_id: Option<String>,
    project_gene_query: Option<String>,
    query_type: &'static str,
    query_value: &'a str,
    lookup: PromoterReferenceStatus,
    query_files_verified: bool,
    provider: &'a str,
    module: &'a str,
    release: &'a str,
    assembly: &'a str,
    source_url: &'a str,
    erratum_url: Option<&'a str>,
    bed_sha256: Option<&'a str>,
    symbols_sha256: Option<&'a str>,
    ensembl_sha256: Option<&'a str>,
    genome_id: Option<String>,
    anchor_strand: Option<char>,
    prepared_sequence_sha1: Option<&'a str>,
    forward_interval_sha256: Option<&'a str>,
    inventory_sha256: Option<&'a str>,
    report_sha256: &'a str,
}

fn write_tsv(report: &PromoterReferenceReport, out: impl Write) -> Result<(), EngineError> {
    let mut writer = csv::WriterBuilder::new().delimiter(b'\t').from_writer(out);
    let source = &report.request.source;
    let locus = report.request.locus.as_ref();
    let (query_type, key) = match &report.request.query {
        PromoterReferenceQuery::GeneSymbol(key) => ("gene_symbol", key),
        PromoterReferenceQuery::PromoterId(key) => ("promoter_id", key),
        PromoterReferenceQuery::EnsemblGeneId(key) => ("ensembl_gene_id", key),
    };
    let query_value = text(key);
    let (comparison, blocker, binding, inventory, rows) = match &report.locus_comparison {
        Some(PromoterLocusComparison::Evaluated {
            binding,
            inventory,
            rows,
        }) => (
            "evaluated",
            None,
            Some(binding),
            Some(inventory),
            rows.as_slice(),
        ),
        Some(PromoterLocusComparison::Unavailable { reason, .. }) => {
            ("unavailable", Some(*reason), None, None, &[][..])
        }
        None => ("not_requested", None, None, None, &[][..]),
    };
    let by_id: BTreeMap<_, _> = inventory
        .into_iter()
        .flat_map(|inv| &inv.rows)
        .map(|start| (start.tss_id.as_str(), start))
        .collect();
    // Keep a status row even for an empty lookup, and a hit row even without an offset.
    for i in 0..report.hits.len().max(1) {
        let hit = report.hits.get(i);
        let row = rows.get(i);
        let offsets = row.map_or(&[][..], |r| r.offsets.as_slice());
        for j in 0..offsets.len().max(1) {
            let offset = offsets.get(j);
            let start = offset
                .map(|o| {
                    by_id
                        .get(o.tss_id.as_str())
                        .copied()
                        .ok_or_else(|| invalid("EPD offset lacks its inventory row"))
                })
                .transpose()?;
            writer
                .serialize(StartRow {
                    promoter_id: hit.map(|h| text(&h.promoter_id)),
                    gene_symbol: hit.and_then(|h| h.gene_symbol.as_deref()).map(text),
                    ensembl_gene_ids: hit
                        .map(|h| h.ensembl_gene_ids.join(";"))
                        .unwrap_or_default(),
                    contig: hit.map(|h| text(&h.contig)),
                    genomic_strand: hit.map(|h| h.strand),
                    epd_tss_1based: hit.map(|h| h.tss_1based),
                    epd_local_1based: row.and_then(|r| r.tss_local_0based).map(|p| p + 1),
                    comparison,
                    blocker,
                    locus_status: row.map(|r| r.status),
                    tss_id: start.map(|s| text(&s.tss_id)),
                    annotated_tss_1based: offset.map(|o| o.annotated_tss_1based),
                    annotated_local_1based: start.map(|s| s.tss_local_0based + 1),
                    offset_bp: offset.map(|o| o.offset_bp),
                    annotation_source: start.map(|s| text(&s.annotation_source)),
                    annotated_gene_id: start.and_then(|s| s.gene_id.as_deref()).map(text),
                    transcript_ids_json: start
                        .map(|s| serde_json::to_string(&s.transcript_ids))
                        .transpose()
                        .map_err(output_error)?,
                    seq_id: locus.map(|l| text(&l.seq_id)),
                    project_gene_query: locus.map(|l| text(&l.gene_query)),
                    query_type,
                    query_value: &query_value,
                    lookup: report.status,
                    query_files_verified: report.query_files_verified,
                    provider: &report.provider,
                    module: &source.module,
                    release: &source.release,
                    assembly: &source.assembly,
                    source_url: &report.source_url,
                    erratum_url: hit.and_then(|h| h.erratum_url.as_deref()),
                    bed_sha256: report.bed.sha256.as_deref(),
                    symbols_sha256: report.symbols.sha256.as_deref(),
                    ensembl_sha256: report.ensembl.sha256.as_deref(),
                    genome_id: binding.map(|b| text(&b.genome_id)),
                    anchor_strand: binding.map(|b| b.anchor_strand),
                    prepared_sequence_sha1: binding.map(|b| b.prepared_sequence_sha1.as_str()),
                    forward_interval_sha256: binding.map(|b| b.forward_interval_sha256.as_str()),
                    inventory_sha256: inventory.map(|inv| inv.source_snapshot_sha256.as_str()),
                    report_sha256: &report.content_sha256,
                })
                .map_err(output_error)?;
        }
    }
    writer.flush().map_err(output_error)
}
