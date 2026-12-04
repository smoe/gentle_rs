//! Prepare protein or translated-DNA operands for the shared pairwise aligner.

use super::*;
use std::ops::Range;

const MAX_RESIDUES: usize = 10_000;

fn invalid(message: impl Into<String>) -> EngineError {
    EngineError {
        code: ErrorCode::InvalidInput,
        message: message.into(),
        cause_chain: vec![],
    }
}

struct Operand {
    residues: Vec<u8>,
    source: Range<usize>,
    frame: Option<i8>,
}

impl Operand {
    fn new(
        text: &str,
        start: Option<usize>,
        end: Option<usize>,
        frame: Option<i8>,
    ) -> Result<Self, EngineError> {
        let (start, end) = GentleEngine::resolve_analysis_span(text.len(), start, end)?;
        let source = start..end;
        let raw = &text.as_bytes()[source.clone()];
        let residues = if let Some(frame) = frame {
            if !matches!(frame, -3..=-1 | 1..=3) {
                return Err(invalid("Reading frame must be +1, +2, +3, -1, -2 or -3"));
            }
            let skip = usize::from(frame.unsigned_abs()) - 1;
            if !(1..=MAX_RESIDUES).contains(&(raw.len().saturating_sub(skip) / 3)) {
                return Err(invalid(
                    "Each translated span must contain 1..=10000 complete codons in the chosen frame",
                ));
            }
            let mut dna = raw.to_ascii_uppercase();
            if !dna.iter().all(|b| b"ACGTRYSWKMBDHVN".contains(b)) {
                return Err(invalid("Translated alignment expects ungapped IUPAC DNA"));
            }
            if frame < 0 {
                dna = bio::alphabets::dna::revcomp(&dna);
            }
            dna[skip..]
                .chunks_exact(3)
                .map(
                    |c| match crate::AMINO_ACIDS.codon2aa([c[0], c[1], c[2]], Some(1)) {
                        crate::amino_acids::STOP_CODON => b'*',
                        crate::amino_acids::UNKNOWN_CODON => b'X',
                        aa => aa as u8,
                    },
                )
                .collect()
        } else {
            if raw.len() > MAX_RESIDUES {
                return Err(invalid(
                    "Protein alignment is limited to 10000 residues per operand",
                ));
            }
            let aa = raw.to_ascii_uppercase();
            if !aa.iter().all(|b| b"ACDEFGHIKLMNPQRSTVWYBJZX*".contains(b)) {
                return Err(invalid(
                    "Protein alignment expects ungapped residues (20 standard amino acids, B/J/Z/X or *)",
                ));
            }
            aa
        };
        Ok(Self {
            residues,
            source,
            frame,
        })
    }

    fn source_interval(&self, first: usize, last: usize) -> (usize, usize) {
        match self.frame {
            None => (self.source.start + first, self.source.start + last),
            Some(f) if f > 0 => {
                let origin = self.source.start + (f as usize - 1);
                (origin + 3 * first, origin + 3 * last)
            }
            Some(f) => {
                let origin = self.source.end - (usize::from(f.unsigned_abs()) - 1);
                (origin - 3 * last, origin - 3 * first)
            }
        }
    }
}

impl GentleEngine {
    pub(in crate::engine) fn compute_residue_alignment(
        query_id: &str,
        query_text: &str,
        query_start: Option<usize>,
        query_end: Option<usize>,
        target_id: &str,
        target_text: &str,
        target_start: Option<usize>,
        target_end: Option<usize>,
        comparison: AlignmentComparison,
        mode: PairwiseAlignmentMode,
        gap_open: i32,
        gap_extend: i32,
    ) -> Result<SequenceAlignmentReport, EngineError> {
        let (qframe, tframe) = match comparison {
            AlignmentComparison::Protein => (None, None),
            AlignmentComparison::TranslatedDna {
                query_frame,
                target_frame,
            } => (Some(query_frame), Some(target_frame)),
            AlignmentComparison::Dna => {
                return Err(invalid("DNA comparison does not use a residue matrix"));
            }
        };
        if !(-32767..=0).contains(&gap_open) || !(-32767..=0).contains(&gap_extend) {
            return Err(invalid(
                "Residue alignment gap scores must be between -32767 and 0",
            ));
        }
        let q = Operand::new(query_text, query_start, query_end, qframe)?;
        let t = Operand::new(target_text, target_start, target_end, tframe)?;
        let computed = Self::align_pairwise_spans(
            query_id,
            0,
            &q.residues,
            target_id,
            0,
            &t.residues,
            mode,
            None,
            gap_open,
            gap_extend,
        );
        let mut report = computed.report;
        let (mut qi, mut ti) = (
            report.aligned_query_start_0based,
            report.aligned_target_start_0based,
        );
        let mut aligned_query = String::with_capacity(report.aligned_columns);
        let mut aligned_target = String::with_capacity(report.aligned_columns);
        use bio::alignment::AlignmentOperation::*;
        for op in computed.operations {
            let (take_query, take_target) = match op {
                Match | Subst => (true, true),
                Ins => (true, false),
                Del => (false, true),
                Xclip(_) | Yclip(_) => continue,
            };
            aligned_query.push(if take_query {
                q.residues[qi] as char
            } else {
                '-'
            });
            aligned_target.push(if take_target {
                t.residues[ti] as char
            } else {
                '-'
            });
            qi += usize::from(take_query);
            ti += usize::from(take_target);
        }
        (
            report.aligned_query_start_0based,
            report.aligned_query_end_0based_exclusive,
        ) = q.source_interval(
            report.aligned_query_start_0based,
            report.aligned_query_end_0based_exclusive,
        );
        (
            report.aligned_target_start_0based,
            report.aligned_target_end_0based_exclusive,
        ) = t.source_interval(
            report.aligned_target_start_0based,
            report.aligned_target_end_0based_exclusive,
        );
        (report.query_span_start_0based, report.query_span_end_0based) =
            (q.source.start, q.source.end);
        (
            report.target_span_start_0based,
            report.target_span_end_0based,
        ) = (t.source.start, t.source.end);
        report.schema = "gentle.sequence_alignment_report.v2".into();
        report.residue_alignment = Some(ResidueAlignment {
            comparison,
            substitution_matrix: "BLOSUM62".into(),
            translation_table: qframe.map(|_| 1),
            aligned_query,
            aligned_target,
        });
        Ok(report)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn align_compute_local_hit_has_source_coordinates_in_all_six_frames() {
        // The middle codon (W) is the only favourable local hit against W.
        for frame in [-3i8, -2, -1, 1, 2, 3] {
            let skip = usize::from(frame.unsigned_abs()) - 1;
            let oriented = format!("{}GCATGGGCAAT", "C".repeat(skip));
            let dna = if frame < 0 {
                String::from_utf8(bio::alphabets::dna::revcomp(oriented.as_bytes())).unwrap()
            } else {
                oriented
            };
            let source = format!("NN{dna}NN");
            let r = GentleEngine::compute_residue_alignment(
                "q",
                &source,
                Some(2),
                Some(2 + dna.len()),
                "t",
                "TGG",
                None,
                None,
                AlignmentComparison::TranslatedDna {
                    query_frame: frame,
                    target_frame: 1,
                },
                PairwiseAlignmentMode::Local,
                -5,
                -1,
            )
            .unwrap();
            let start = if frame < 0 {
                2 + dna.len() - skip - 6
            } else {
                2 + skip + 3
            };
            assert_eq!(r.aligned_query_start_0based, start);
            assert_eq!(r.aligned_query_end_0based_exclusive, start + 3);
            assert_eq!(r.query_coverage_fraction, 1.0 / 3.0);
            assert_eq!(r.cigar, "1=");
            assert_eq!(r.score, 11);
        }
    }

    #[test]
    fn align_compute_rejects_oversize_residue_spans_before_alignment() {
        assert!(Operand::new(&"M".repeat(MAX_RESIDUES + 1), None, None, None).is_err());
        assert!(Operand::new(&"ATG".repeat(MAX_RESIDUES + 1), None, None, Some(-1)).is_err());
    }
}
