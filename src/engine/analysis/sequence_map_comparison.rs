//! Read-only map-span binding and projection of the shared pairwise DNA alignment.

use super::{
    EngineError, ErrorCode, GentleEngine, PairwiseAlignmentMode, default_pairwise_gap_extend,
    default_pairwise_gap_open, default_pairwise_match_score, default_pairwise_mismatch_score,
};
use bio::alignment::AlignmentOperation::{Del, Ins, Match, Subst, Xclip, Yclip};
use gentle_protocol::sequence_map_comparison::{
    ComparedSequenceMapSpan, SCHEMA, SequenceMapComparison, SequenceMapComparisonRequest,
    SequenceMapSpan,
};

const MAX_SPAN_BP: usize = 4_096;
const MAX_ALIGNMENT_CELLS: usize = 4_000_000;

struct OrientedSpan {
    evidence: ComparedSequenceMapSpan,
    bases: String,
}

/// A bounded snapshot of two inputs; alignment can run without an engine lock.
pub(crate) struct PreparedMapComparison {
    left: OrientedSpan,
    right: OrientedSpan,
    mode: PairwiseAlignmentMode,
}

impl GentleEngine {
    pub(crate) fn prepare_sequence_map_comparison(
        &self,
        request: SequenceMapComparisonRequest,
    ) -> Result<PreparedMapComparison, EngineError> {
        let left = self.read_map_comparison_span(request.left)?;
        let right = self.read_map_comparison_span(request.right)?;
        if left.bases.len() * right.bases.len() > MAX_ALIGNMENT_CELLS {
            return Err(EngineError::invalid_input(
                "The two spans exceed 4 million alignment cells; choose shorter regions",
            ));
        }
        Ok(PreparedMapComparison {
            left,
            right,
            mode: request.mode,
        })
    }

    fn read_map_comparison_span(
        &self,
        selection: SequenceMapSpan,
    ) -> Result<OrientedSpan, EngineError> {
        let id = &selection.seq_id;
        let dna = self.state.sequences.get(id).ok_or_else(|| {
            EngineError::new(
                ErrorCode::NotFound,
                format!("Sequence '{id}' is not loaded"),
            )
        })?;
        if self.sequence_kind(id) != Some("dna") {
            return Err(EngineError::invalid_input(format!("'{id}' is not DNA")));
        }
        let len = dna.len();
        let start = selection.start_0based;
        let end = selection.end_0based_exclusive;
        let span_len = end.saturating_sub(start);
        if start >= len || span_len == 0 || span_len > len || (end > len && !dna.is_circular()) {
            return Err(EngineError::invalid_input(format!(
                "Invalid span {start}..{end} on '{id}' ({len} bp); only circular maps can wrap once",
            )));
        }
        if span_len > MAX_SPAN_BP {
            return Err(EngineError::invalid_input(
                "Select at most 4096 bases on each map",
            ));
        }
        let stored = dna.forward_bytes();
        let mut bases = stored[start..end.min(len)].to_vec();
        if end > len {
            bases.extend_from_slice(&stored[..end - len]);
        }
        let digest = crate::digest_utils::sha256_hex_bytes(&bases);
        bases.make_ascii_uppercase();
        if !bases.iter().all(|base| b"ACGTRYSWKMBDHVN".contains(base)) {
            return Err(EngineError::invalid_input(format!(
                "'{id}' contains non-IUPAC DNA letters in the selected span",
            )));
        }
        if selection.reverse {
            bases = bio::alphabets::dna::revcomp(&bases);
        }
        Ok(OrientedSpan {
            evidence: ComparedSequenceMapSpan {
                selection,
                sequence_length_bp: len,
                circular: dna.is_circular(),
                selected_bases_sha256: digest,
            },
            bases: String::from_utf8(bases).expect("IUPAC DNA is ASCII"),
        })
    }
}

impl PreparedMapComparison {
    pub(crate) fn align(self) -> Result<SequenceMapComparison, EngineError> {
        let computed = GentleEngine::compute_pairwise_alignment_report(
            &self.left.evidence.selection.seq_id,
            &self.left.bases,
            None,
            None,
            &self.right.evidence.selection.seq_id,
            &self.right.bases,
            None,
            None,
            self.mode,
            default_pairwise_match_score(),
            default_pairwise_mismatch_score(),
            default_pairwise_gap_open(),
            default_pairwise_gap_extend(),
        )?;
        let alignment = computed.report;
        let mut left = self
            .left
            .bases
            .bytes()
            .skip(alignment.aligned_query_start_0based);
        let mut right = self
            .right
            .bases
            .bytes()
            .skip(alignment.aligned_target_start_0based);
        let mut left_aligned = String::with_capacity(alignment.aligned_columns);
        let mut right_aligned = String::with_capacity(alignment.aligned_columns);
        let exhausted = || EngineError::invalid_input("Alignment exceeds its selected map spans");
        for op in computed.operations {
            let (a, b) = match op {
                Match | Subst => (left.next(), right.next()),
                Ins => (left.next(), Some(b'-')),
                Del => (Some(b'-'), right.next()),
                Xclip(_) | Yclip(_) => continue,
            };
            left_aligned.push(char::from(a.ok_or_else(exhausted)?));
            right_aligned.push(char::from(b.ok_or_else(exhausted)?));
        }
        Ok(SequenceMapComparison {
            schema: SCHEMA.into(),
            left: self.left.evidence,
            right: self.right.evidence,
            alignment,
            left_aligned,
            right_aligned,
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{
        dna_sequence::DNAsequence,
        engine::{Engine, LifecycleRequest, Operation, ProjectState},
        engine_shell::{ShellCommand, execute_shell_command},
    };

    fn engine(templates: &[(&str, &str, bool)]) -> GentleEngine {
        let mut state = ProjectState::default();
        for &(id, bases, circular) in templates {
            let mut dna = DNAsequence::from_sequence(bases).unwrap();
            dna.set_circular(circular);
            state.sequences.insert(id.into(), dna);
        }
        GentleEngine::from_state(state)
    }

    fn span(seq_id: &str, start: usize, end: usize, reverse: bool) -> SequenceMapSpan {
        SequenceMapSpan {
            seq_id: seq_id.into(),
            start_0based: start,
            end_0based_exclusive: end,
            reverse,
        }
    }

    #[test]
    fn sequence_map_comparison_wraps_reverses_and_preserves_project_state() {
        let mut engine = engine(&[("ring", "AGTCCG", true), ("other", "ACTCGT", false)]);
        let before = serde_json::to_value(engine.state()).unwrap();
        let history = engine.history_summary();
        let request = SequenceMapComparisonRequest {
            left: span("ring", 4, 8, true),
            right: span("other", 1, 5, false),
            mode: PairwiseAlignmentMode::Global,
        };
        let op = Operation::InspectSequenceMapComparison { request };
        assert!(LifecycleRequest::Operation(&op).preserves_project_content());
        assert!(GentleEngine::operation_checkpoint_kind(&op).is_none());
        let command = ShellCommand::Op {
            payload: serde_json::to_string(&op).unwrap(),
        };
        assert!(!command.is_state_mutating());
        let output = execute_shell_command(&mut engine, &command).unwrap();
        assert!(!output.state_changed);
        let report: SequenceMapComparison =
            serde_json::from_value(output.output["result"]["sequence_map_comparison"].clone())
                .unwrap();
        assert_eq!(report.left_aligned, "CTCG");
        assert_eq!(report.right_aligned, "CTCG");
        assert_eq!(report.alignment.cigar, "4=");
        assert_eq!(
            report.left.selected_bases_sha256,
            crate::digest_utils::sha256_hex_bytes(b"CGAG")
        );
        assert_eq!(
            (0..5)
                .map(|offset| report.left.stored_position_1based(offset))
                .collect::<Vec<_>>(),
            [Some(2), Some(1), Some(6), Some(5), None],
        );
        assert_eq!(serde_json::to_value(engine.state()).unwrap(), before);
        assert_eq!(engine.history_summary().undo_count, history.undo_count);
        assert_eq!(engine.history_summary().redo_count, history.redo_count);
    }

    #[test]
    fn sequence_map_comparison_reports_gaps_mismatches_and_local_offsets() {
        let engine = engine(&[
            ("a", "AATGCGGTT", false),
            ("b", "AATGCCGGTG", false),
            ("c", "TTTTACAC", false),
            ("d", "GGACACGG", false),
        ]);
        let report = engine
            .prepare_sequence_map_comparison(SequenceMapComparisonRequest {
                left: span("a", 0, 9, false),
                right: span("b", 0, 10, false),
                mode: PairwiseAlignmentMode::Global,
            })
            .unwrap()
            .align()
            .unwrap();
        assert_eq!(report.alignment.mismatches, 1);
        assert_eq!(report.alignment.insertions + report.alignment.deletions, 1);
        assert_eq!(report.left_aligned.replace("-", ""), "AATGCGGTT");
        assert_eq!(report.right_aligned.replace("-", ""), "AATGCCGGTG");

        let report = engine
            .prepare_sequence_map_comparison(SequenceMapComparisonRequest {
                left: span("c", 1, 8, false),
                right: span("d", 0, 8, false),
                mode: PairwiseAlignmentMode::Local,
            })
            .unwrap()
            .align()
            .unwrap();
        assert_eq!(report.left_aligned, "ACAC");
        assert_eq!(report.right_aligned, "ACAC");
        assert_eq!(report.alignment.aligned_query_start_0based, 3);
        assert_eq!(report.alignment.aligned_target_start_0based, 2);
        assert_eq!(report.left.stored_position_1based(3), Some(5));
        assert_eq!(report.right.stored_position_1based(2), Some(3));
    }

    #[test]
    fn sequence_map_comparison_refuses_invalid_wraps_and_over_budget_work() {
        let long = "A".repeat(2200);
        let engine = engine(&[("short", "AGTCCG", false), ("long", &long, false)]);
        for (left, right, expected) in [
            (
                span("short", 4, 8, false),
                span("short", 0, 4, false),
                "only circular",
            ),
            (
                span("long", 0, 2200, false),
                span("long", 0, 2200, false),
                "4 million",
            ),
        ] {
            let result = engine.prepare_sequence_map_comparison(SequenceMapComparisonRequest {
                left,
                right,
                mode: PairwiseAlignmentMode::Global,
            });
            let Err(error) = result else {
                panic!("expected invalid comparison");
            };
            assert!(error.message.contains(expected), "{}", error.message);
        }
    }
}
