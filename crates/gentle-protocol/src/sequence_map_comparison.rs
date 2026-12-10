//! Portable coordinates and alignment for two selected DNA map spans.

use crate::{PairwiseAlignmentMode, SequenceAlignmentReport};
use serde::{Deserialize, Serialize};

pub const SCHEMA: &str = "gentle.sequence_map_comparison.v1";

#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct SequenceMapSpan {
    pub seq_id: String,
    pub start_0based: usize,
    /// Circular spans can use an unrolled end, up to one revolution.
    pub end_0based_exclusive: usize,
    #[serde(default)]
    pub reverse: bool,
}

#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct SequenceMapComparisonRequest {
    pub left: SequenceMapSpan,
    pub right: SequenceMapSpan,
    #[serde(default)]
    pub mode: PairwiseAlignmentMode,
}

#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct ComparedSequenceMapSpan {
    pub selection: SequenceMapSpan,
    pub sequence_length_bp: usize,
    pub circular: bool,
    /// Hash of the selected stored bases in forward traversal order, before orientation.
    pub selected_bases_sha256: String,
}

impl ComparedSequenceMapSpan {
    /// Translate an offset in the oriented input to its stored one-based coordinate.
    pub fn stored_position_1based(&self, offset: usize) -> Option<usize> {
        let selection = &self.selection;
        let span_len = selection
            .end_0based_exclusive
            .checked_sub(selection.start_0based)?;
        if offset >= span_len || self.sequence_length_bp == 0 {
            return None;
        }
        let unrolled = if selection.reverse {
            selection.end_0based_exclusive - 1 - offset
        } else {
            selection.start_0based + offset
        };
        Some(unrolled % self.sequence_length_bp + 1)
    }
}

#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct SequenceMapComparison {
    pub schema: String,
    pub left: ComparedSequenceMapSpan,
    pub right: ComparedSequenceMapSpan,
    /// Query and target offsets are relative to the oriented inputs, not stored coordinates.
    pub alignment: SequenceAlignmentReport,
    /// Aligned ASCII letters; '-' is a gap and consumes no source base.
    pub left_aligned: String,
    pub right_aligned: String,
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn sequence_map_comparison_wire_defaults_and_stored_positions() {
        let request: SequenceMapComparisonRequest = serde_json::from_value(serde_json::json!({
            "left": {"seq_id": "ring", "start_0based": 3, "end_0based_exclusive": 8},
            "right": {"seq_id": "linear", "start_0based": 0, "end_0based_exclusive": 5}
        }))
        .unwrap();
        assert_eq!(request.mode, PairwiseAlignmentMode::Global);
        assert!(!request.left.reverse);
        let mut span = ComparedSequenceMapSpan {
            selection: request.left,
            sequence_length_bp: 5,
            circular: true,
            selected_bases_sha256: String::new(),
        };
        let positions = |span: &ComparedSequenceMapSpan| {
            (0..6)
                .map(|offset| span.stored_position_1based(offset))
                .collect::<Vec<_>>()
        };
        assert_eq!(
            positions(&span),
            [Some(4), Some(5), Some(1), Some(2), Some(3), None]
        );
        span.selection.reverse = true;
        assert_eq!(
            positions(&span),
            [Some(3), Some(2), Some(1), Some(5), Some(4), None]
        );
    }
}
