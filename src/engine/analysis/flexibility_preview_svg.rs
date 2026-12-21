//! One fixed-scale profile panel for an SVG on its own or below a preview dotplot.

use super::*;
use std::fmt::Write as _;

impl GentleEngine {
    pub(super) fn flexibility_preview_svg(track: &FlexibilityTrack) -> String {
        let name = Self::dotplot_svg_xml_escape(&track.seq_id);
        let mut label = track.seq_id.chars().take(80).collect::<String>();
        if label.len() < track.seq_id.len() {
            label.push_str("...");
        }
        let start = track.span_start_0based + 1;
        let end = track.span_end_0based;
        let mut svg = format!(
            r##"<svg xmlns="http://www.w3.org/2000/svg" width="1200" height="320" viewBox="0 0 1200 320">
<title>DNA composition: {name} [{start}..{end}]</title>
<rect width="1200" height="320" fill="#ffffff"/>
<g font-family="sans-serif" fill="#18384a">
<text x="76" y="36" font-size="21" font-weight="bold">DNA composition</text>
<text x="1156" y="36" text-anchor="end" font-size="15">{}</text>
<text x="76" y="286" font-size="13">{start}</text>
<text x="616" y="286" font-size="13" text-anchor="middle">Query position (bp, 1-based)</text>
<text x="1156" y="286" font-size="13" text-anchor="end">{end}</text>
</g>"##,
            Self::dotplot_svg_xml_escape(&label)
        );
        Self::push_flexibility_preview_panel(&mut svg, track, 76.0, 98.0, 1080.0, 162.0);
        svg.push_str("</svg>");
        svg
    }

    pub(in crate::engine) fn push_flexibility_preview_panel(
        svg: &mut String,
        track: &FlexibilityTrack,
        left: f32,
        top: f32,
        width: f32,
        height: f32,
    ) {
        let (heading, ticks, color) = match track.model {
            FlexibilityModel::AtRichness => ("AT content", ["100%", "50%", "0%"], "#007769"),
            FlexibilityModel::AtSkew => ("AT skew", ["+1", "0", "-1"], "#225498"),
        };
        let right = left + width;
        let smoothing = match track.smoothing_bp {
            None | Some(0) => "off".to_owned(),
            Some(bp) => format!("{bp} bp"),
        };
        write!(svg,
            r##"<g class="flex-preview" data-model="{}" font-family="sans-serif" font-size="13" fill="#29465a">
<text x="{left}" y="{:.1}" font-weight="bold">{heading} | query [{}..{}]</text>
<text x="{right}" y="{:.1}" text-anchor="end">Bin: {} bp | Smoothing: {smoothing}</text>
<rect x="{left}" y="{top}" width="{width}" height="{height}" fill="#f3f7fa"/>"##,
            track.model.as_str(), top - 10.0, track.span_start_0based + 1,
            track.span_end_0based, top - 10.0, track.bin_bp
        ).unwrap();
        for (index, label) in ticks.iter().enumerate() {
            let y = top + index as f32 * height / 2.0;
            let stroke = if index == 1 && track.model == FlexibilityModel::AtSkew {
                "#839baa"
            } else {
                "#d3dfe5"
            };
            write!(svg,
                r#"<path d="M{left} {y}H{right}" stroke="{stroke}"/><text x="{}" y="{}" text-anchor="end">{label}</text>"#,
                left - 8.0, y + 4.0
            ).unwrap();
        }
        // Dotplot positions span the first through last base centers. Change
        // steps halfway between adjacent bases, not at an equal bin fraction.
        let span = track.span_end_0based - track.span_start_0based;
        write!(
            svg,
            r#"<path fill="none" stroke="{color}" stroke-width="2" d=""#
        )
        .unwrap();
        for (index, bin) in track.bins.iter().enumerate() {
            let fraction = match track.model {
                FlexibilityModel::AtRichness => bin.score,
                FlexibilityModel::AtSkew => (bin.score + 1.0) / 2.0,
            };
            let y = top + height * (1.0 - fraction as f32);
            let end = bin.end_0based_exclusive - track.span_start_0based;
            let x = if end == span {
                right
            } else {
                left + width * ((end as f32 - 0.5) / (span - 1) as f32)
            };
            if index == 0 {
                write!(svg, "M{left} {y:.2}").unwrap();
            } else {
                write!(svg, "V{y:.2}").unwrap();
            }
            write!(svg, "H{x:.2}").unwrap();
        }
        svg.push_str("\"/></g>");
    }
}
