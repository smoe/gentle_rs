//! Transient dotplots over independent project or inline DNA operands.

use super::*;
use std::io::Write;

#[cfg(test)]
#[path = "dotplot_preview_tests.rs"]
mod tests;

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
    fn axis(&self) -> Axis<'_> {
        Axis {
            label: &self.label,
            bases: &self.bases,
            start: self.start,
        }
    }

    fn resolve(
        engine: &GentleEngine,
        target: SequenceScanTarget,
        fallback: &str,
    ) -> Result<Self, EngineError> {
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
                return Err(EngineError::invalid_input(
                    "Dotplot preview requires ungapped IUPAC DNA",
                ));
            }
            let bases = bytes[start..end].to_ascii_uppercase();
            let source = DotplotPreviewSource {
                seq_id,
                length_bp: bytes.len(),
                span_sha256: sha256_prefixed_bytes(&bases),
            };
            Ok(Self {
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
                    return Err(EngineError::invalid_input(
                        "Dotplot preview requires nonempty DNA",
                    ));
                }
                let label = id_hint
                    .as_deref()
                    .map(str::trim)
                    .filter(|s| !s.is_empty())
                    .unwrap_or(fallback);
                if label.chars().any(char::is_control) {
                    return Err(EngineError::invalid_input("Invalid dotplot label"));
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
}

impl GentleEngine {
    pub(super) fn preview_dotplot(
        &self,
        request: DotplotPreviewRequest,
        path: Option<&str>,
    ) -> Result<DotplotPreviewReport, EngineError> {
        let output = path
            .map(|path| {
                let extension = std::path::Path::new(path)
                    .extension()
                    .and_then(|s| s.to_str())
                    .unwrap_or_default();
                let svg = extension.eq_ignore_ascii_case("svg");
                if !svg && !extension.eq_ignore_ascii_case("json") {
                    return Err(EngineError::invalid_input(
                        "Choose a new .svg or .json file for the dotplot preview",
                    ));
                }
                Ok((self.json_report_destination(path, "dotplot_preview")?, svg))
            })
            .transpose()?;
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
        let query = Operand::resolve(self, request.query, "inline_query")?;
        let reference = request
            .reference
            .map(|target| Operand::resolve(self, target, "inline_reference"))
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
        let report = DotplotPreviewReport {
            schema: "gentle.dotplot_preview.v1".into(),
            reference: y.source.clone(),
            query: query.source,
            truncated,
            view,
        };
        if let Some((destination, svg)) = output {
            if svg {
                let document = Self::build_dotplot_svg_document_for_export(
                    &report.view,
                    None,
                    0.0,
                    1.0,
                    DotplotOverlayXAxisMode::default(),
                    None,
                );
                destination.publish_with(|file| {
                    file.write_all(document.as_bytes())
                        .and_then(|_| file.as_file().sync_all())
                        .map_err(|e| EngineError::new(ErrorCode::Io, format!("Dotplot SVG: {e}")))
                })?;
            } else {
                destination.write(&report)?;
            }
        }
        Ok(report)
    }
}
