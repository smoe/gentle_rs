//! Recorded product coordinates for completed in-silico Gibson assemblies.

use super::GibsonAssemblyPreview;
use crate::{
    digest_utils::sha256_prefixed_bytes,
    dna_sequence::DNAsequence,
    engine::{EngineError, GentleEngine, Operation},
};
use gentle_protocol::{
    SequenceAlignmentReport,
    restriction_digest_gel::{
        RestrictionDigestAssemblyContribution, RestrictionDigestAssemblyOrigins,
        RestrictionDigestAssemblySource, RestrictionDigestAssemblySpanKind,
        RestrictionDigestGelFragment, RestrictionDigestOriginSpan,
    },
};
use serde::{Deserialize, Serialize};
use std::collections::BTreeMap;

pub(crate) const KEY: &str = "gibson_product_origins";
const SCHEMA: &str = "gentle.gibson_product_origins.v1";

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum GibsonSpanKind {
    Destination,
    Insert,
    EngineeredOverlap,
}

#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct GibsonSourceSpan {
    pub seq_id: String,
    pub start_0based: usize,
    pub end_0based_exclusive: usize,
    pub reverse: bool,
}

#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct GibsonProductSpan {
    pub kind: GibsonSpanKind,
    pub fragment_id: Option<String>,
    pub product_start_0based: usize,
    pub product_end_0based_exclusive: usize,
    pub source: Option<GibsonSourceSpan>,
}

#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct GibsonSourceBinding {
    pub node_id: String,
    pub sequence_sha256: String,
}

#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct GibsonProductOrigins {
    pub schema: String,
    pub plan_id: String,
    pub op_id: String,
    pub product_node_id: String,
    pub product_length_bp: usize,
    pub product_circular: bool,
    pub product_sequence_sha256: String,
    pub spans: Vec<GibsonProductSpan>,
    pub sources: BTreeMap<String, GibsonSourceBinding>,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum GibsonOriginUnavailable {
    NotRecorded,
    LegacyProduct,
    Unreadable,
    ProductChanged,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum GibsonSourceStatus {
    Available,
    NotLoaded,
    Unverified,
}

/// Exact, read-only comparison of one recorded origin with its product section.
#[derive(Debug)]
pub struct GibsonFragmentComparison {
    pub source: GibsonSourceSpan,
    pub source_in_product_orientation: String,
    pub product: String,
    /// Query coordinates are span-local; target coordinates refer to the product.
    pub alignment: SequenceAlignmentReport,
}

/// Project the same pieces, in the same order, as the executable assembly.
/// Engineered overlap windows are not attributed base-for-base to a source.
pub(super) fn assembly_spans(preview: &GibsonAssemblyPreview) -> Option<Vec<GibsonProductSpan>> {
    let dest = &preview.destination;
    let mut spans = Vec::new();
    let mut cursor = 0;
    let mut add = |kind, len, fragment_id, source| {
        if len != 0 {
            spans.push(GibsonProductSpan {
                kind,
                fragment_id,
                product_start_0based: cursor,
                product_end_0based_exclusive: cursor + len,
                source,
            });
            cursor += len;
        }
    };
    let dest_source = |start, end| {
        Some(GibsonSourceSpan {
            seq_id: dest.seq_id.clone(),
            start_0based: start,
            end_0based_exclusive: end,
            reverse: false,
        })
    };
    let (start, end) = match dest.opening_mode.as_str() {
        "existing_termini" => (dest.length_bp, dest.length_bp),
        "defined_site" => (
            dest.opening_start_0based?,
            dest.opening_end_0based_exclusive?,
        ),
        _ => return None,
    };
    let engineered = preview
        .unique_restriction_site
        .as_ref()
        .filter(|row| row.status == "engineered");
    let left_overlap = engineered
        .filter(|row| row.terminal_side == "left")
        .map_or(0, |row| row.overlap_sequence.len());
    let right_overlap = engineered
        .filter(|row| row.terminal_side == "right")
        .map_or(0, |row| row.overlap_sequence.len());
    let left_end = start.checked_sub(left_overlap)?;
    add(
        GibsonSpanKind::Destination,
        left_end,
        None,
        dest_source(0, left_end),
    );
    add(GibsonSpanKind::EngineeredOverlap, left_overlap, None, None);
    for insert in &preview.fragments {
        add(
            GibsonSpanKind::Insert,
            insert.length_bp,
            Some(insert.fragment_id.clone()),
            Some(GibsonSourceSpan {
                seq_id: insert.seq_id.clone(),
                start_0based: 0,
                end_0based_exclusive: insert.length_bp,
                reverse: insert.orientation.eq_ignore_ascii_case("reverse"),
            }),
        );
    }
    add(GibsonSpanKind::EngineeredOverlap, right_overlap, None, None);
    let right_start = end.checked_add(right_overlap)?;
    add(
        GibsonSpanKind::Destination,
        dest.length_bp.checked_sub(right_start)?,
        None,
        dest_source(right_start, dest.length_bp),
    );
    Some(spans)
}

impl GibsonProductOrigins {
    pub fn matches_product(&self, dna: &DNAsequence) -> bool {
        self.product_length_bp == dna.len()
            && self.product_circular == dna.is_circular()
            && self.product_sequence_sha256 == sha256_prefixed_bytes(dna.forward_bytes())
    }

    fn has_valid_spans(&self) -> bool {
        let mut cursor = 0;
        for span in &self.spans {
            let end = span.product_end_0based_exclusive;
            if span.product_start_0based != cursor || end <= cursor || end > self.product_length_bp
            {
                return false;
            }
            match (&span.kind, &span.source) {
                (GibsonSpanKind::EngineeredOverlap, None) => {}
                (GibsonSpanKind::Destination | GibsonSpanKind::Insert, Some(source))
                    if source.end_0based_exclusive.checked_sub(source.start_0based)
                        == Some(end - cursor) => {}
                _ => return false,
            }
            cursor = end;
        }
        cursor != 0 && cursor == self.product_length_bp
    }

    fn digest_contributions(
        &self,
        core: &RestrictionDigestOriginSpan,
    ) -> impl Iterator<Item = RestrictionDigestAssemblyContribution> + '_ {
        let start = core.start_0based;
        let end = core.end_0based_exclusive;
        let first = self
            .spans
            .partition_point(|span| span.product_end_0based_exclusive <= start);
        self.spans[first..]
            .iter()
            .take_while(move |span| span.product_start_0based < end)
            .map(move |span| {
                let left = start.max(span.product_start_0based);
                let right = end.min(span.product_end_0based_exclusive);
                let source = span.source.as_ref().map(|source| {
                    let offset_start = left - span.product_start_0based;
                    let offset_end = right - span.product_start_0based;
                    let (start_0based, end_0based_exclusive) = if source.reverse {
                        (
                            source.end_0based_exclusive - offset_end,
                            source.end_0based_exclusive - offset_start,
                        )
                    } else {
                        (
                            source.start_0based + offset_start,
                            source.start_0based + offset_end,
                        )
                    };
                    RestrictionDigestAssemblySource {
                        seq_id: source.seq_id.clone(),
                        span: RestrictionDigestOriginSpan {
                            start_0based,
                            end_0based_exclusive,
                        },
                        reverse: source.reverse,
                    }
                });
                RestrictionDigestAssemblyContribution {
                    kind: match span.kind {
                        GibsonSpanKind::Destination => {
                            RestrictionDigestAssemblySpanKind::Destination
                        }
                        GibsonSpanKind::Insert => RestrictionDigestAssemblySpanKind::Insert,
                        GibsonSpanKind::EngineeredOverlap => {
                            RestrictionDigestAssemblySpanKind::EngineeredOverlap
                        }
                    },
                    product_span: RestrictionDigestOriginSpan {
                        start_0based: left,
                        end_0based_exclusive: right,
                    },
                    fragment_id: span.fragment_id.clone(),
                    source,
                }
            })
    }
}

impl GentleEngine {
    pub(crate) fn capture_gibson_product_origins(
        &self,
        product_seq_id: &str,
        op_id: &str,
        plan_id: &str,
        spans: Vec<GibsonProductSpan>,
    ) -> Option<GibsonProductOrigins> {
        let state = self.state();
        let product = state.sequences.get(product_seq_id)?;
        let product_node_id = state.lineage.seq_to_node.get(product_seq_id)?;
        let mut sources = BTreeMap::new();
        for span in &spans {
            let Some(source) = span.source.as_ref() else {
                continue;
            };
            let dna = state.sequences.get(&source.seq_id)?;
            let source_bytes = dna
                .forward_bytes()
                .get(source.start_0based..source.end_0based_exclusive)?;
            let product_bytes = product
                .forward_bytes()
                .get(span.product_start_0based..span.product_end_0based_exclusive)?;
            // Validate the declared geometry; never search for an alternative placement.
            let agrees = if source.reverse {
                bio::alphabets::dna::revcomp(source_bytes).eq_ignore_ascii_case(product_bytes)
            } else {
                source_bytes.eq_ignore_ascii_case(product_bytes)
            };
            if !agrees {
                return None;
            }
            if !sources.contains_key(&source.seq_id)
                && let Some(node_id) = state.lineage.seq_to_node.get(&source.seq_id)
            {
                sources.insert(
                    source.seq_id.clone(),
                    GibsonSourceBinding {
                        node_id: node_id.clone(),
                        sequence_sha256: sha256_prefixed_bytes(dna.forward_bytes()),
                    },
                );
            }
        }
        let record = GibsonProductOrigins {
            schema: SCHEMA.into(),
            plan_id: plan_id.into(),
            op_id: op_id.into(),
            product_node_id: product_node_id.clone(),
            product_length_bp: product.len(),
            product_circular: product.is_circular(),
            product_sequence_sha256: sha256_prefixed_bytes(product.forward_bytes()),
            spans,
            sources,
        };
        record.has_valid_spans().then_some(record)
    }

    /// Read saved map evidence without resolving a plan against present-day inputs.
    pub fn gibson_product_origins(
        &self,
        seq_id: &str,
    ) -> Result<GibsonProductOrigins, GibsonOriginUnavailable> {
        let state = self.state();
        let node_id = state
            .lineage
            .seq_to_node
            .get(seq_id)
            .ok_or(GibsonOriginUnavailable::NotRecorded)?;
        let node = state
            .lineage
            .nodes
            .get(node_id)
            .ok_or(GibsonOriginUnavailable::NotRecorded)?;
        let store = state.metadata.get(KEY);
        if store.is_some_and(|store| !store.is_object()) {
            return Err(GibsonOriginUnavailable::Unreadable);
        }
        let Some(value) = store.and_then(|store| store.get(node_id)) else {
            let legacy = self.operation_log().iter().rev().any(|entry| {
                node.created_by_op.as_ref() == Some(&entry.result.op_id)
                    && matches!(entry.op, Operation::ApplyGibsonAssemblyPlan { .. })
                    && entry
                        .result
                        .created_seq_ids
                        .last()
                        .is_some_and(|id| id == seq_id)
            });
            return Err(if legacy {
                GibsonOriginUnavailable::LegacyProduct
            } else {
                GibsonOriginUnavailable::NotRecorded
            });
        };
        let record: GibsonProductOrigins = serde_json::from_value(value.clone())
            .map_err(|_| GibsonOriginUnavailable::Unreadable)?;
        if record.schema != SCHEMA
            || &record.product_node_id != node_id
            || node.created_by_op.as_ref() != Some(&record.op_id)
            || !record.has_valid_spans()
        {
            return Err(GibsonOriginUnavailable::Unreadable);
        }
        if !state
            .sequences
            .get(seq_id)
            .is_some_and(|dna| record.matches_product(dna))
        {
            return Err(GibsonOriginUnavailable::ProductChanged);
        }
        Ok(record)
    }

    pub(crate) fn restriction_digest_assembly_origins(
        &self,
        seq_id: &str,
        fragments: &[RestrictionDigestGelFragment],
    ) -> Option<RestrictionDigestAssemblyOrigins> {
        use RestrictionDigestAssemblyOrigins as Attribution;
        let record = match self.gibson_product_origins(seq_id) {
            Ok(record) => record,
            Err(GibsonOriginUnavailable::NotRecorded) => return None,
            Err(GibsonOriginUnavailable::LegacyProduct) => return Some(Attribution::LegacyGibson),
            Err(GibsonOriginUnavailable::Unreadable) => return Some(Attribution::Unreadable),
            Err(GibsonOriginUnavailable::ProductChanged) => {
                return Some(Attribution::ProductChanged);
            }
        };
        let fragments = fragments
            .iter()
            .filter_map(|fragment| {
                let core = fragment.origin.as_ref()?;
                let rows = core
                    .forward_spans
                    .iter()
                    .flat_map(|span| record.digest_contributions(span))
                    .collect();
                Some((fragment.label.clone(), rows))
            })
            .collect();
        Some(Attribution::RecordedGibson {
            plan_id: record.plan_id,
            op_id: record.op_id,
            product_sequence_sha256: record.product_sequence_sha256,
            fragments,
        })
    }

    pub fn gibson_source_status(
        &self,
        source: &GibsonSourceSpan,
        binding: Option<&GibsonSourceBinding>,
    ) -> GibsonSourceStatus {
        let Some(dna) = self.state().sequences.get(&source.seq_id) else {
            return GibsonSourceStatus::NotLoaded;
        };
        if binding.is_some_and(|binding| {
            self.state().lineage.seq_to_node.get(&source.seq_id) == Some(&binding.node_id)
                && source.end_0based_exclusive <= dna.len()
                && sha256_prefixed_bytes(dna.forward_bytes()) == binding.sequence_sha256
        }) {
            GibsonSourceStatus::Available
        } else {
            GibsonSourceStatus::Unverified
        }
    }

    /// Inspect a selected saved origin without creating a sequence or applying an operation.
    pub fn compare_gibson_origin(
        &self,
        product_id: &str,
        displayed: &GibsonProductOrigins,
        index: usize,
    ) -> Result<GibsonFragmentComparison, EngineError> {
        let record = self.gibson_product_origins(product_id).map_err(|status| {
            EngineError::invalid_input(match status {
                GibsonOriginUnavailable::ProductChanged => "Product sequence or topology changed.",
                _ => "The saved Gibson fragment record is unavailable or invalid.",
            })
        })?;
        if &record != displayed {
            return Err(EngineError::invalid_input(
                "Gibson fragment origins changed; select the fragment again.",
            ));
        }
        let span = record.spans.get(index).ok_or_else(|| {
            EngineError::invalid_input("The selected Gibson fragment does not exist.")
        })?;
        let source = span.source.as_ref().ok_or_else(|| {
            EngineError::invalid_input("Engineered overlaps have no unchanged source span.")
        })?;
        match self.gibson_source_status(source, record.sources.get(&source.seq_id)) {
            GibsonSourceStatus::Available => {}
            GibsonSourceStatus::NotLoaded => {
                return Err(EngineError::invalid_input("The recorded source is not loaded."));
            }
            GibsonSourceStatus::Unverified => {
                return Err(EngineError::invalid_input(
                    "The loaded source differs from the recorded source or was not bound.",
                ));
            }
        }
        let sequences = &self.state().sequences;
        let bases = &sequences[&source.seq_id].forward_bytes()
            [source.start_0based..source.end_0based_exclusive];
        let oriented = if source.reverse {
            bio::alphabets::dna::revcomp(bases)
        } else {
            bases.to_vec()
        };
        let product = &sequences[product_id].forward_bytes()
            [span.product_start_0based..span.product_end_0based_exclusive];
        let alignment = Self::report_exact_dna_alignment(
            &source.seq_id,
            &oriented,
            product_id,
            span.product_start_0based,
            product,
        )?;
        let text = |bases: &[u8]| {
            if !bases.is_ascii() {
                return Err(EngineError::invalid_input(
                    "The saved span contains non-ASCII bases.",
                ));
            }
            String::from_utf8(bases.to_ascii_uppercase())
                .map_err(|_| EngineError::invalid_input("The saved span contains invalid text."))
        };
        Ok(GibsonFragmentComparison {
            source: source.clone(),
            source_in_product_orientation: text(&oriented)?,
            product: text(product)?,
            alignment,
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn restriction_digest_origin_keeps_co_migrating_sources_distinct_through_shell() {
        use crate::{
            engine::ProjectState,
            engine_shell::{ShellCommand, execute_shell_command},
        };
        use gentle_protocol::restriction_digest_gel::RestrictionDigestGelReport;

        // A synthetic recording on the same small, equal-band fixture used by
        // the digest drill-down test. Source spans lie inside different cores.
        let bases = "AAAGAATTCTCCAAAGAATTCTCC";
        let pieces = [
            (0, 5, None),
            (5, 14, Some("source-a")),
            (14, 17, None),
            (17, 22, Some("source-b")),
            (22, 24, None),
        ];
        let mut state = ProjectState::default();
        let mut product = DNAsequence::from_sequence(bases).unwrap();
        product.set_circular(true);
        state.sequences.insert("product".into(), product);
        let spans = pieces
            .into_iter()
            .map(|(start, end, id)| GibsonProductSpan {
                kind: if id.is_some() {
                    GibsonSpanKind::Insert
                } else {
                    GibsonSpanKind::EngineeredOverlap
                },
                fragment_id: id.map(str::to_owned),
                product_start_0based: start,
                product_end_0based_exclusive: end,
                source: id.map(|id| {
                    state.sequences.insert(
                        id.into(),
                        DNAsequence::from_sequence(&bases[start..end]).unwrap(),
                    );
                    GibsonSourceSpan {
                        seq_id: id.into(),
                        start_0based: 0,
                        end_0based_exclusive: end - start,
                        reverse: false,
                    }
                }),
            })
            .collect();
        let mut engine = GentleEngine::from_state(state);
        let recording = engine
            .capture_gibson_product_origins("product", "toy-op", "toy-plan", spans)
            .unwrap();
        let node = recording.product_node_id.clone();
        engine
            .state_mut()
            .lineage
            .nodes
            .get_mut(&node)
            .unwrap()
            .created_by_op = Some(recording.op_id.clone());
        engine
            .state_mut()
            .metadata
            .insert(KEY.into(), serde_json::json!({(node): recording}));

        let before = serde_json::to_value(engine.state()).unwrap();
        let undo = engine.undo_available();
        let command = ShellCommand::Op {
            payload: serde_json::json!({"PreviewRestrictionDigestGel": {"request": {
                "seq_id": "product", "enzymes": ["EcoRI"], "include_svg": true
            }}})
            .to_string(),
        };
        let output = execute_shell_command(&mut engine, &command).unwrap();
        assert!(!output.state_changed);
        assert_eq!(serde_json::to_value(engine.state()).unwrap(), before);
        assert_eq!(engine.undo_available(), undo);

        let report: RestrictionDigestGelReport =
            serde_json::from_value(output.output["result"]["restriction_digest_gel"].clone())
                .unwrap();
        assert_eq!(report.bands.len(), 1);
        assert_eq!(report.band_fragment_numbers(0), Some(vec![1, 2]));
        let Some(origins @ RestrictionDigestAssemblyOrigins::RecordedGibson { fragments, .. }) = &report.assembly_origins
        else {
            panic!("expected product-bound provenance");
        };
        let mut distinct = Vec::new();
        for label in &report.bands[0].fragment_labels {
            let sources = fragments[label]
                .iter()
                .filter_map(|row| row.source.as_ref().map(|source| source.seq_id.as_str()))
                .collect::<Vec<_>>();
            assert_eq!(sources.len(), 1);
            distinct.push(sources[0]);
            let svg_label = format!("{label}: {}", origins.fragment_summary(label).unwrap());
            assert!(report.svg.as_ref().unwrap().contains(&svg_label));
        }
        distinct.sort_unstable();
        assert_eq!(distinct, ["source-a", "source-b"]);
    }

    #[test]
    fn restriction_digest_origin_projection_clips_wrapped_cores_and_reverse_sources() {
        let record = GibsonProductOrigins {
            schema: SCHEMA.into(),
            plan_id: "toy".into(),
            op_id: "toy-op".into(),
            product_node_id: "toy-node".into(),
            product_length_bp: 12,
            product_circular: true,
            product_sequence_sha256: String::new(),
            sources: BTreeMap::new(),
            spans: vec![
                GibsonProductSpan {
                    kind: GibsonSpanKind::Destination,
                    fragment_id: None,
                    product_start_0based: 0,
                    product_end_0based_exclusive: 4,
                    source: Some(GibsonSourceSpan {
                        seq_id: "vector".into(),
                        start_0based: 10,
                        end_0based_exclusive: 14,
                        reverse: false,
                    }),
                },
                GibsonProductSpan {
                    kind: GibsonSpanKind::EngineeredOverlap,
                    fragment_id: None,
                    product_start_0based: 4,
                    product_end_0based_exclusive: 6,
                    source: None,
                },
                GibsonProductSpan {
                    kind: GibsonSpanKind::Insert,
                    fragment_id: Some("insert-a".into()),
                    product_start_0based: 6,
                    product_end_0based_exclusive: 12,
                    source: Some(GibsonSourceSpan {
                        seq_id: "source-a".into(),
                        start_0based: 30,
                        end_0based_exclusive: 36,
                        reverse: true,
                    }),
                },
            ],
        };
        let core = |start_0based, end_0based_exclusive| RestrictionDigestOriginSpan {
            start_0based,
            end_0based_exclusive,
        };
        assert!(record.has_valid_spans());
        let parts = [core(8, 12), core(0, 2)];
        let rows: Vec<_> = parts
            .iter()
            .flat_map(|part| record.digest_contributions(part))
            .collect();
        assert_eq!(rows.len(), 2);
        assert_eq!(rows[0].product_span, core(8, 12));
        assert_eq!(rows[0].fragment_id.as_deref(), Some("insert-a"));
        assert_eq!(rows[0].source.as_ref().unwrap().span, core(30, 34));
        assert!(rows[0].source.as_ref().unwrap().reverse);
        assert_eq!(rows[1].product_span, core(0, 2));
        assert_eq!(rows[1].source.as_ref().unwrap().span, core(10, 12));
        let junction: Vec<_> = record.digest_contributions(&core(4, 6)).collect();
        assert_eq!(junction.len(), 1);
        assert_eq!(
            junction[0].kind,
            RestrictionDigestAssemblySpanKind::EngineeredOverlap
        );
        assert!(junction[0].source.is_none());
    }
}
