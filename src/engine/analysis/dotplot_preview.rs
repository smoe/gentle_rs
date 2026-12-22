//! Transient dotplots and composition profiles over project or inline DNA.

use super::sequence_design_preview::JsonReportDestination;
use super::*;
use std::io::Write;

#[path = "flexibility_preview_svg.rs"]
mod flex_svg;

#[cfg(test)]
#[path = "flexibility_preview_tests.rs"]
mod flex_tests;
#[cfg(test)]
#[path = "dotplot_preview_tests.rs"]
mod tests;

// Keep validation and export diagnostics specific to the invoking command.
struct PreviewContext {
    name: &'static str,
    namespace: &'static str,
}

const DOTPLOT: PreviewContext = PreviewContext {
    name: "Dotplot",
    namespace: "dotplot_preview",
};
const FLEX: PreviewContext = PreviewContext {
    name: "Flexibility",
    namespace: "flex_preview",
};

/// Coordinates stay relative to the original axis, not the sliced byte array.
#[derive(Clone, Copy)]
pub(super) struct Axis<'a> {
    pub label: &'a str,
    pub bases: &'a [u8],
    pub start: usize,
}

struct Operand {
    label: String,
    bases: Vec<u8>,
    start: usize,
    source: DotplotPreviewSource,
}

impl Operand {
    fn flex_track(
        &self,
        options: FlexibilityPreviewOptions,
    ) -> Result<FlexibilityTrack, EngineError> {
        let FlexibilityPreviewOptions {
            model,
            bin_bp,
            smoothing_bp,
        } = options;
        if bin_bp == 0 {
            return Err(EngineError::invalid_input(
                "Flexibility preview requires bin_bp >= 1",
            ));
        }
        // The stored calculator averages a centered slice for each bin. Bound
        // both the response and the work of those averages before allocating.
        let bins = self.bases.len().div_ceil(bin_bp);
        let radius = smoothing_bp.unwrap_or(0).div_ceil(bin_bp) / 2;
        let window = radius
            .min(bins)
            .saturating_mul(2)
            .saturating_add(1)
            .min(bins);
        if bins > 100_000 || bins.saturating_mul(window) > 50_000_000 {
            return Err(EngineError::invalid_input(
                "Flexibility preview budget exceeded; increase bin size or reduce smoothing or span",
            ));
        }
        GentleEngine::compute_flexibility_track(self.axis(), model, bin_bp, smoothing_bp)
    }

    fn axis(&self) -> Axis<'_> {
        Axis {
            label: &self.label,
            bases: &self.bases,
            start: self.start,
        }
    }
}

impl PreviewContext {
    fn resolve(
        &self,
        engine: &GentleEngine,
        target: SequenceScanTarget,
        fallback: &str,
    ) -> Result<Operand, EngineError> {
        let make = |label: String, seq_id: Option<String>, bytes: &[u8], start, end| {
            let (start, end) = GentleEngine::resolve_analysis_span(bytes.len(), start, end)?;
            // Validate the entire submitted text, but only inspect the requested
            // interval of a potentially very large stored sequence.
            let input = if seq_id.is_some() {
                &bytes[start..end]
            } else {
                bytes
            };
            if !input.iter().all(|b| {
                let upper = b.to_ascii_uppercase();
                upper != b'U' && IupacCode::is_valid_letter(upper)
            }) {
                return Err(EngineError::invalid_input(format!(
                    "{} preview requires ungapped IUPAC DNA",
                    self.name
                )));
            }
            let bases = bytes[start..end].to_ascii_uppercase();
            let source = DotplotPreviewSource {
                seq_id,
                length_bp: bytes.len(),
                span_sha256: sha256_prefixed_bytes(&bases),
            };
            Ok(Operand {
                label,
                bases,
                start,
                source,
            })
        };
        match target {
            SequenceScanTarget::SeqId {
                seq_id,
                span_start_0based,
                span_end_0based_exclusive,
            } => {
                let id = seq_id.trim();
                let dna = engine.state.sequences.get(id).ok_or_else(|| {
                    EngineError::new(ErrorCode::NotFound, format!("Sequence '{id}' not found"))
                })?;
                make(
                    id.into(),
                    Some(id.into()),
                    dna.forward_bytes(),
                    span_start_0based,
                    span_end_0based_exclusive,
                )
            }
            SequenceScanTarget::InlineSequence {
                mut sequence_text,
                id_hint,
                span_start_0based,
                span_end_0based_exclusive,
                ..
            } => {
                sequence_text.retain(|c| !c.is_ascii_whitespace());
                if sequence_text.is_empty() {
                    return Err(EngineError::invalid_input(format!(
                        "{} preview requires nonempty DNA",
                        self.name
                    )));
                }
                let label = id_hint
                    .as_deref()
                    .map(str::trim)
                    .filter(|s| !s.is_empty())
                    .unwrap_or(fallback);
                if label.chars().any(char::is_control) {
                    return Err(EngineError::invalid_input(format!(
                        "Invalid {} label",
                        self.name.to_ascii_lowercase()
                    )));
                }
                make(
                    label.into(),
                    None,
                    sequence_text.as_bytes(),
                    span_start_0based,
                    span_end_0based_exclusive,
                )
            }
        }
    }

    fn output(
        &self,
        engine: &GentleEngine,
        path: Option<&str>,
    ) -> Result<PreviewOutput, EngineError> {
        let Some(path) = path else {
            return Ok(PreviewOutput::ReportOnly);
        };
        let extension = std::path::Path::new(path)
            .extension()
            .and_then(|s| s.to_str())
            .unwrap_or_default();
        if extension.eq_ignore_ascii_case("svg") {
            Ok(PreviewOutput::Svg(
                engine.json_report_destination(path, self.namespace)?,
                self.name,
            ))
        } else if extension.eq_ignore_ascii_case("json") {
            Ok(PreviewOutput::Json(
                engine.json_report_destination(path, self.namespace)?,
            ))
        } else {
            Err(EngineError::invalid_input(format!(
                "Choose a new .svg or .json file for the {} preview",
                self.name.to_ascii_lowercase()
            )))
        }
    }
}

enum PreviewOutput {
    ReportOnly,
    Json(JsonReportDestination),
    Svg(JsonReportDestination, &'static str),
}

impl PreviewOutput {
    fn publish(
        self,
        report: &impl serde::Serialize,
        svg: impl FnOnce() -> String,
    ) -> Result<(), EngineError> {
        match self {
            Self::ReportOnly => Ok(()),
            Self::Json(destination) => destination.write(report),
            Self::Svg(destination, name) => destination.publish_with(|file| {
                file.write_all(svg().as_bytes())
                    .and_then(|_| file.as_file().sync_all())
                    .map_err(|e| EngineError::new(ErrorCode::Io, format!("{name} SVG: {e}")))
            }),
        }
    }
}

impl GentleEngine {
    pub(super) fn preview_flexibility_track(
        &self,
        target: SequenceScanTarget,
        options: FlexibilityPreviewOptions,
        path: Option<&str>,
    ) -> Result<FlexibilityPreviewReport, EngineError> {
        let output = FLEX.output(self, path)?;
        let report = self.inspect_flexibility_track(target, options)?;
        output.publish(&report, || Self::flexibility_preview_svg(&report.track))?;
        Ok(report)
    }

    /// In-memory inspection only: no export destination or operation journal.
    pub(crate) fn inspect_flexibility_track(
        &self,
        target: SequenceScanTarget,
        options: FlexibilityPreviewOptions,
    ) -> Result<FlexibilityPreviewReport, EngineError> {
        let query = FLEX.resolve(self, target, "inline_query")?;
        Ok(FlexibilityPreviewReport {
            schema: "gentle.flexibility_preview.v1".into(),
            track: query.flex_track(options)?,
            source: query.source,
        })
    }

    pub(super) fn preview_dotplot(
        &self,
        request: DotplotPreviewRequest,
        path: Option<&str>,
    ) -> Result<DotplotPreviewReport, EngineError> {
        let output = DOTPLOT.output(self, path)?;
        let report = self.inspect_dotplot(request)?;
        output.publish(&report, || {
            Self::build_dotplot_svg_document_for_export(
                &report.view,
                report.flex_track.as_ref(),
                0.0,
                1.0,
                DotplotOverlayXAxisMode::default(),
                None,
            )
        })?;
        Ok(report)
    }

    /// In-memory inspection only: no export destination or operation journal.
    pub(crate) fn inspect_dotplot(
        &self,
        request: DotplotPreviewRequest,
    ) -> Result<DotplotPreviewReport, EngineError> {
        let pair = request.reference.is_some();
        let mode = request.mode.unwrap_or(if pair {
            DotplotMode::PairForward
        } else {
            DotplotMode::SelfForward
        });
        if matches!(
            mode,
            DotplotMode::PairForward | DotplotMode::PairReverseComplement
        ) != pair
        {
            return Err(EngineError::invalid_input(
                "Pair modes require one reference; self modes require none",
            ));
        }
        let query = DOTPLOT.resolve(self, request.query, "inline_query")?;
        let reference = request
            .reference
            .map(|target| DOTPLOT.resolve(self, target, "inline_reference"))
            .transpose()?;
        let y = reference.as_ref().unwrap_or(&query);
        // The match cap does not bound the index built before the first hit.
        let samples = |n: usize| {
            n.checked_sub(request.word_size)
                .map_or(0, |n| n / request.step_bp.max(1) + 1)
        };
        let windows = samples(query.bases.len()).saturating_add(samples(y.bases.len()));
        if windows > 2_000_000 || windows.saturating_mul(request.word_size) > 64 * 1024 * 1024 {
            return Err(EngineError::invalid_input(
                "Dotplot preview sampling budget exceeded; increase step or reduce the spans or word size",
            ));
        }
        let flex_track = request
            .flex
            .map(|options| query.flex_track(options))
            .transpose()?;
        let (mut view, truncated) = Self::transient_dotplot_view(
            query.axis(),
            reference.as_ref().map(Operand::axis),
            mode,
            request.word_size,
            request.step_bp,
            request.max_mismatches,
            request.tile_bp,
        )?;
        // An inline label can equal a project ID; it never grants an annotation lookup.
        if let Some(id) = &y.source.seq_id {
            view.reference_annotation = self.build_dotplot_reference_annotation_track(
                id,
                view.reference_span_start_0based,
                view.reference_span_end_0based,
            );
        }
        Ok(DotplotPreviewReport {
            schema: "gentle.dotplot_preview.v1".into(),
            reference: y.source.clone(),
            query: query.source,
            truncated,
            view,
            flex_track,
        })
    }
}
