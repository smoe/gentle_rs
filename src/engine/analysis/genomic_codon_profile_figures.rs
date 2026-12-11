//! Native-reference and protein-column SVGs for the portable codon report.

use super::*;
use std::fmt::Write as _;

const LEFT: f64 = 365.0;
const PLOT: f64 = 860.0;
const WIDTH: f64 = LEFT + PLOT + 36.0;
const TOP: f64 = 114.0;
const ROW: f64 = 24.0;

fn escape(s: &str) -> String {
    s.chars()
        .filter(|c| !c.is_control())
        .collect::<String>()
        .replace('&', "&amp;")
        .replace('<', "&lt;")
        .replace('>', "&gt;")
}

fn label(out: &mut String, x: f64, y: f64, size: usize, value: &str) {
    write!(
        out,
        r##"<text x="{x:.2}" y="{y:.2}" font-size="{size}" fill="#183030">{}</text>"##,
        escape(value)
    )
    .unwrap();
}

fn title(out: &mut String, value: &str) {
    write!(out, "<title>{}</title>", escape(value)).unwrap();
}

fn rect(out: &mut String, x: f64, y: f64, w: f64, h: f64, fill: &str, desc: Option<&str>) {
    write!(
        out,
        r#"<rect x="{x:.3}" y="{y:.2}" width="{w:.3}" height="{h:.2}" fill="{fill}""#
    )
    .unwrap();
    if let Some(desc) = desc {
        out.push('>');
        title(out, desc);
        out.push_str("</rect>");
    } else {
        out.push_str("/>");
    }
}

fn begin(heading: &str, subtitle: &str, height: f64) -> String {
    let mut out = format!(
        r#"<svg xmlns="http://www.w3.org/2000/svg" width="{WIDTH}" height="{height}" viewBox="0 0 {WIDTH} {height}" font-family="sans-serif" role="img">"#
    );
    title(&mut out, heading);
    rect(&mut out, 0., 0., WIDTH, height, "#ffffff", None);
    label(&mut out, 20., 33., 23, heading);
    label(&mut out, 20., 56., 14, subtitle);
    label(
        &mut out,
        20.,
        80.,
        12,
        "Internal codon: reference count / maximum synonymous count",
    );
    let legend = [
        (0., "0", colour(Some(0.))),
        (44., "0.5", colour(Some(0.5))),
        (104., "1", colour(Some(1.))),
        (151., "Missing", "#bcbcb8".into()),
        (237., "Start", "#b9612c".into()),
        (303., "Stop", "#8d4775".into()),
    ];
    for (x, text, fill) in legend {
        rect(&mut out, LEFT + 6. + x, 69., 12., 12., &fill, None);
        label(&mut out, LEFT + 22. + x, 80., 12, text);
    }
    out
}

fn colour(value: Option<f64>) -> String {
    value.map_or_else(
        || "#bcbcb8".into(),
        |value| {
            format!(
                "#{:02x}{:02x}{:02x}",
                (228. - 215. * value) as u8,
                (243. - 145. * value) as u8,
                (241. - 151. * value) as u8
            )
        },
    )
}

fn codon_colour(codon: &Codon) -> String {
    match codon.kind {
        CodonKind::Start => "#b9612c".into(),
        CodonKind::Stop => "#8d4775".into(),
        CodonKind::Internal => colour(score(codon)),
    }
}

fn finish(mut svg: String, id: &str, kind: &str) -> Figure {
    svg.push_str("</svg>");
    Figure {
        id: id.into(),
        kind: kind.into(),
        svg,
    }
}

fn span(interval: Interval) -> u64 {
    interval.end_1based - interval.start_1based + 1
}

fn pixel(interval: Interval, position: u64) -> f64 {
    LEFT + (position - interval.start_1based) as f64 * PLOT / span(interval) as f64
}

fn native_axis(out: &mut String, interval: Interval, y: f64) {
    rect(out, LEFT, y - 10., PLOT, 1., "#546767", None);
    for i in 0..=4 {
        let p = interval.start_1based + (span(interval) - 1) * i / 4;
        let x = pixel(interval, p);
        rect(out, x, y - 14., 1., 7., "#546767", None);
        let x = if i == 4 {
            x - p.to_string().len() as f64 * 6.0
        } else {
            x
        };
        label(out, x, y + 3., 12, &p.to_string());
    }
}

fn track_label(out: &mut String, y: f64, display: &str, full: &str) {
    let mut shortened: String = display.chars().take(46).collect();
    if display.chars().count() > 46 {
        shortened.push_str("...");
    }
    out.push_str("<g>");
    title(out, full);
    label(out, 20., y + 11., 13, &shortened);
    out.push_str("</g>");
}

fn codon_desc(codon: &Codon) -> String {
    let usage = codon
        .usage
        .as_ref()
        .map(|u| {
            format!(
                "; reference {}/{}",
                u.reference_count, u.reference_synonym_max_count
            )
        })
        .unwrap_or_default();
    format!(
        "#{} {} {} at {:?}{usage}",
        codon.index_1based, codon.triplet, codon.residue, codon.genomic_positions_1based
    )
}

fn native_row(
    out: &mut String,
    t: &TranscriptReport,
    orf: Option<&OrfReport>,
    interval: Interval,
    y: f64,
) {
    let display = match orf {
        Some(orf) if orf.status == "mapped" => format!("{} · {}", t.label, orf.id),
        Some(orf) => format!("{} · {} ({})", t.label, orf.id, orf.status),
        None => format!("{} · {}", t.label, t.status),
    };
    track_label(
        out,
        y,
        &display,
        &format!("{} · {display} ({:+})", t.transcript, t.strand),
    );
    let step = PLOT / span(interval) as f64;
    for exon in &t.exons {
        let start = exon.start_1based.max(interval.start_1based);
        let end = exon.end_1based.min(interval.end_1based);
        if start <= end {
            rect(
                out,
                pixel(interval, start),
                y + 2.,
                step * (end - start + 1) as f64,
                13.,
                "#edf1f0",
                None,
            );
        }
    }
    for codon in orf.into_iter().flat_map(|o| &o.codons) {
        let desc = codon_desc(codon);
        let colour = codon_colour(codon);
        let mut positions = codon.genomic_positions_1based;
        positions.sort_unstable();
        let segments = positions.chunk_by(|a, b| *b - *a == 1);
        for segment in segments {
            let start = segment[0].max(interval.start_1based);
            let end = segment[segment.len() - 1].min(interval.end_1based);
            if start <= end {
                let width = step * (end - start + 1) as f64;
                let inset = if step >= 4. { 1. } else { 0. };
                rect(
                    out,
                    pixel(interval, start) + inset,
                    y + 3.,
                    width - 2. * inset,
                    11.,
                    &colour,
                    Some(&desc),
                );
                if step >= 19. && segment.len() == 3 && end - start == 2 {
                    write!(out, r##"<text x="{:.2}" y="{:.2}" fill="#fff" font-size="9" stroke="#132828" stroke-width="2" paint-order="stroke">{}</text>"##, pixel(interval, start)+3., y+12., codon.triplet).unwrap();
                }
            }
        }
    }
}

pub(super) fn native(locus: &LocusReport) -> Figure {
    let count: usize = locus.transcripts.iter().map(|t| t.orfs.len().max(1)).sum();
    let subtitle = format!(
        "{} / {} · 1-based reference coordinates · {} transcripts",
        locus.assembly,
        locus.contig,
        locus.transcripts.len()
    );
    let mut out = begin(
        &format!("{} · Native genomic profile", locus.id),
        &subtitle,
        TOP + ROW * count as f64 + 28.,
    );
    native_axis(&mut out, locus.interval, TOP - 8.);
    let mut y = TOP;
    for t in &locus.transcripts {
        if t.orfs.is_empty() {
            native_row(&mut out, t, None, locus.interval, y);
            y += ROW;
        }
        for orf in &t.orfs {
            native_row(&mut out, t, Some(orf), locus.interval, y);
            y += ROW;
        }
    }
    finish(out, &locus.id, "native_genomic")
}

pub(super) fn overlap(overlap: &Overlap, locus: &LocusReport, interval: Interval) -> Figure {
    let subtitle = format!(
        "{} / {} · Shared genomic span on its native reference",
        locus.assembly, locus.contig
    );
    let mut out = begin(&format!("{} · ORF overlap", overlap.id), &subtitle, 273.);
    native_axis(&mut out, interval, TOP - 8.);
    let detail = Interval {
        end_1based: interval
            .end_1based
            .min(interval.start_1based.saturating_add(35)),
        ..interval
    };
    label(
        &mut out,
        20.,
        196.,
        14,
        "Frame detail · first 36 reference bases",
    );
    native_axis(&mut out, detail, 196.);
    for (i, key) in [&overlap.first, &overlap.second].into_iter().enumerate() {
        let t = locus
            .transcripts
            .iter()
            .find(|t| t.transcript == key.transcript)
            .unwrap();
        let orf = t.orfs.iter().find(|orf| orf.id == key.orf).unwrap();
        native_row(&mut out, t, Some(orf), interval, TOP + ROW * i as f64);
        native_row(&mut out, t, Some(orf), detail, 205. + ROW * i as f64);
    }
    finish(out, &overlap.id, "shared_genomic_overlap")
}

pub(super) fn alignment(alignment: &AlignmentReport) -> Figure {
    const PER_ROW: usize = 60;
    let blocks = alignment.columns.len().div_ceil(PER_ROW);
    let block_height = 30. + alignment.members.len() as f64 * ROW;
    let mut out = begin(
        &format!("{} · Protein alignment columns", alignment.id),
        "Each column links to native positions in the report. Blank dashed boxes are alignment gaps.",
        TOP + blocks as f64 * block_height + 20.,
    );
    let cell = PLOT / PER_ROW as f64;
    for (block, columns) in alignment.columns.chunks(PER_ROW).enumerate() {
        let y = TOP + block as f64 * block_height;
        let start = columns[0].index_1based;
        let end = columns[columns.len() - 1].index_1based;
        label(
            &mut out,
            LEFT,
            y - 5.,
            12,
            &format!("Columns {start}–{end}"),
        );
        for (i, member) in alignment.members.iter().enumerate() {
            let y = y + i as f64 * ROW;
            let name = format!("{} · {}", member.track.locus, member.track.orf);
            track_label(
                &mut out,
                y,
                &name,
                &format!("{name} · {}", member.track.transcript),
            );
            for (j, column) in columns.iter().enumerate() {
                let x = LEFT + j as f64 * cell;
                if let Some(codon) = &column.cells[i] {
                    rect(
                        &mut out,
                        x,
                        y,
                        cell - 1.,
                        14.,
                        &codon_colour(codon),
                        Some(&codon_desc(codon)),
                    );
                    write!(out, r##"<text x="{:.2}" y="{:.2}" fill="#fff" font-size="9" stroke="#132828" stroke-width="1.5" paint-order="stroke">{}</text>"##, x + 3., y + 10., codon.residue).unwrap();
                } else {
                    write!(out, r##"<rect x="{x:.2}" y="{y:.2}" width="{:.2}" height="14" fill="none" stroke="#929a9a" stroke-dasharray="2 2"><title>Alignment gap</title></rect>"##, cell - 1.).unwrap();
                }
            }
        }
    }
    finish(out, &alignment.id, "protein_alignment")
}
