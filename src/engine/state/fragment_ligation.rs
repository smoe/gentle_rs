//! Shared ordered-pair ligation, overlap checks and bounded desktop review.

use super::{DNAsequence, EngineError, ErrorCode, GentleEngine, LigationProtocol};
#[cfg(any(feature = "desktop-gui", test))]
use crate::gibson_planning::{
    GIBSON_ASSEMBLY_PLAN_SCHEMA, GibsonAssemblyPlan, GibsonAssemblyPreview,
    GibsonPlanAssemblyMember, GibsonPlanDestination, GibsonPlanEndStrategy, GibsonPlanFragment,
    GibsonPlanJunction, GibsonPlanOpening, GibsonPlanOverlapPartition, GibsonPlanProduct,
    GibsonPlanUniquenessChecks, GibsonPlanValidationPolicy,
};

pub(crate) const INFUSION_OVERLAP_POLICY: (&str, usize, usize) = ("In-Fusion", 12, 80);

#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub(crate) struct FragmentOverlapReview {
    pub(crate) errors: Vec<String>,
    pub(crate) warnings: Vec<String>,
}

impl GentleEngine {
    /// Validate pre-existing overlap for explicitly ordered adjacent fragments.
    pub(crate) fn check_fragment_overlap_family(
        &self,
        ids: &[String],
        overlap_bp: usize,
        policy: (&str, usize, usize),
    ) -> FragmentOverlapReview {
        let (family, min, max) = policy;
        let mut review = FragmentOverlapReview::default();
        if overlap_bp == 0 {
            review
                .errors
                .push(format!("{family} preflight requires overlap_bp >= 1"));
            return review;
        }
        if overlap_bp < min {
            review.warnings.push(format!(
                "{family} overlap_bp={overlap_bp} is short for typical design (often >={min} bp)"
            ));
        }
        if overlap_bp > max {
            review.warnings.push(format!(
                "{family} overlap_bp={overlap_bp} is unusually long; verify primer and synthesis practicality"
            ));
        }
        let summarize = |raw: &str| {
            if raw.len() <= 24 {
                raw.to_owned()
            } else {
                format!("{}...", &raw[..24])
            }
        };
        for pair in ids.windows(2) {
            let (left_id, right_id) = (&pair[0], &pair[1]);
            let (Some(left), Some(right)) = (
                self.state().sequences.get(left_id),
                self.state().sequences.get(right_id),
            ) else {
                continue;
            };
            let left = left.get_forward_string().to_ascii_uppercase();
            let right = right.get_forward_string().to_ascii_uppercase();
            if !left.is_ascii() || !right.is_ascii() {
                review.errors.push(format!(
                    "{family} overlap check requires ASCII sequence text for '{left_id}' and '{right_id}'"
                ));
                continue;
            }
            if let Some((id, len)) = [(left_id, left.len()), (right_id, right.len())]
                .into_iter()
                .find(|(_, len)| *len < overlap_bp)
            {
                review.errors.push(format!(
                    "{family} overlap check failed: sequence '{id}' length {len} is shorter than overlap_bp={overlap_bp}"
                ));
                continue;
            }
            let suffix = &left[left.len() - overlap_bp..];
            let prefix = &right[..overlap_bp];
            if suffix != prefix {
                review.errors.push(format!(
                    "{family} overlap mismatch between '{left_id}' and '{right_id}': left suffix '{}' != right prefix '{}' (overlap_bp={overlap_bp})",
                    summarize(suffix), summarize(prefix)
                ));
            }
        }
        review
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum LigationPairStatus {
    Incompatible,
    Product { length_bp: usize, circular: bool },
    EquivalentCircularProduct,
}

pub(super) struct LigationProduct {
    pub(super) left_id: String,
    pub(super) right_id: String,
    pub(super) sequence: String,
    pub(super) circular: bool,
    pub(super) features: Vec<gb_io::seq::Feature>,
}

impl GentleEngine {
    fn ligation_junction(
        left: &DNAsequence,
        right: &DNAsequence,
        protocol: LigationProtocol,
    ) -> Option<Vec<u8>> {
        match protocol {
            LigationProtocol::Sticky => Self::sticky_ligation_junction_sequence(left, right),
            LigationProtocol::Blunt => {
                (Self::right_end_is_blunt(left) && Self::left_end_is_blunt(right)).then(Vec::new)
            }
        }
    }

    pub(super) fn plan_ligation_products(
        &self,
        inputs: &[String],
        protocol: LigationProtocol,
        circularize: bool,
        mut observe_pair: impl FnMut(&str, &str, LigationPairStatus),
    ) -> Result<Vec<LigationProduct>, EngineError> {
        let invalid = |message: String| EngineError {
            code: ErrorCode::InvalidInput,
            message,
            cause_chain: vec![],
        };
        if inputs.len() < 2 {
            return Err(invalid(
                "Ligation requires at least two input sequences".into(),
            ));
        }
        let cap = self.max_fragments_per_container();
        if cap == 0 {
            return Err(invalid(format!(
                "Ligation product count exceeds max_fragments_per_container={cap}"
            )));
        }

        let mut products: Vec<LigationProduct> = vec![];
        let lookup = |id: &str| {
            self.state.sequences.get(id).ok_or_else(|| EngineError {
                code: ErrorCode::NotFound,
                message: format!("Sequence '{id}' not found"),
                cause_chain: vec![],
            })
        };
        for (i, left_id) in inputs.iter().enumerate() {
            for (j, right_id) in inputs.iter().enumerate() {
                if i == j {
                    continue;
                }
                let left = lookup(left_id)?;
                let right = lookup(right_id)?;
                let Some(internal_junction) = Self::ligation_junction(left, right, protocol) else {
                    observe_pair(left_id, right_id, LigationPairStatus::Incompatible);
                    continue;
                };
                let outer_junction = circularize
                    .then(|| Self::ligation_junction(right, left, protocol))
                    .flatten();
                let circular = outer_junction.is_some();
                let mut sequence = left.get_forward_string();
                sequence.push_str(&String::from_utf8_lossy(&internal_junction));
                sequence.push_str(&right.get_forward_string());
                if let Some(outer_junction) = &outer_junction {
                    sequence.push_str(&String::from_utf8_lossy(outer_junction));
                }
                let mut features = left.features().clone();
                let shift = left.len() + internal_junction.len();
                let right_record = right.clone_seq_record();
                for feature in right.features() {
                    let shifted = right_record.relocate_feature(feature.clone(), shift as i64)
                        .map_err(|error| invalid(format!("Could not transfer a feature from ligation input '{right_id}': {error}")))?;
                    features.push(shifted);
                }
                if circular
                    && products.iter().any(|product| {
                        product.circular
                            && Self::circular_sequences_are_rotations(&product.sequence, &sequence)
                    })
                {
                    observe_pair(
                        left_id,
                        right_id,
                        LigationPairStatus::EquivalentCircularProduct,
                    );
                    continue;
                }
                observe_pair(
                    left_id,
                    right_id,
                    LigationPairStatus::Product {
                        length_bp: sequence.len(),
                        circular,
                    },
                );
                products.push(LigationProduct {
                    left_id: left_id.clone(),
                    right_id: right_id.clone(),
                    sequence,
                    circular,
                    features,
                });
                if products.len() > cap {
                    return Err(invalid(format!(
                        "Ligation produced more than max_fragments_per_container={cap}"
                    )));
                }
            }
        }
        Ok(products)
    }
}

#[cfg(any(feature = "desktop-gui", test))]
#[derive(Clone, Debug, PartialEq, Eq)]
pub(crate) struct FragmentLigationReview {
    pub(crate) fragments: [FragmentEnds; 2],
    pub(crate) orders: Vec<LigationOrder>,
    pub(crate) product_count: usize,
    protocol: LigationProtocol,
    circularize: bool,
    input_sha256: [String; 2],
}

#[cfg(any(feature = "desktop-gui", test))]
#[derive(Clone, Debug)]
pub(crate) struct FragmentGibsonReview {
    pub(crate) preview: GibsonAssemblyPreview,
    plan: GibsonAssemblyPlan,
    input_sha256: [String; 2],
}

#[cfg(any(feature = "desktop-gui", test))]
#[derive(Clone, Debug, PartialEq, Eq)]
pub(crate) struct FragmentEnds {
    pub(crate) id: String,
    pub(crate) length_bp: usize,
    pub(crate) left: &'static str,
    pub(crate) right: &'static str,
}

#[cfg(any(feature = "desktop-gui", test))]
#[derive(Clone, Debug, PartialEq, Eq)]
pub(crate) struct LigationOrder {
    pub(crate) left_id: String,
    pub(crate) right_id: String,
    pub(crate) status: LigationPairStatus,
}

#[cfg(any(feature = "desktop-gui", test))]
impl GentleEngine {
    fn fragment_workspace_inputs(
        &self,
        inputs: [&str; 2],
    ) -> Result<([FragmentEnds; 2], [String; 2]), EngineError> {
        use crate::digest_utils::sha256_hex_bytes;

        // The general operations are not restricted by this synchronous UI budget.
        const MAX_TOTAL_BP: usize = 100_000;
        const MAX_TOTAL_FEATURES: usize = 2_000;
        let invalid = |message: String| EngineError {
            code: ErrorCode::InvalidInput,
            message,
            cause_chain: vec![],
        };
        if inputs[0] == inputs[1] {
            return Err(invalid("Select two different stored fragments".into()));
        }
        let lookup = |id: &str| {
            self.state.sequences.get(id).ok_or_else(|| EngineError {
                code: ErrorCode::NotFound,
                message: format!("Fragment '{id}' no longer exists"),
                cause_chain: vec![],
            })
        };
        let a = lookup(inputs[0])?;
        let b = lookup(inputs[1])?;
        if a.len().saturating_add(b.len()) > MAX_TOTAL_BP
            || a.features().len().saturating_add(b.features().len()) > MAX_TOTAL_FEATURES
        {
            return Err(invalid(
                "Workspace review is limited to 100,000 combined bases and 2,000 features".into(),
            ));
        }
        let snapshot =
            |id: &str, dna: &DNAsequence| -> Result<(FragmentEnds, String), EngineError> {
                let overhang = dna.overhang();
                let ends = [
                    &overhang.forward_3,
                    &overhang.forward_5,
                    &overhang.reverse_3,
                    &overhang.reverse_5,
                ];
                let allowed = |base: &u8| b"ACGTRYSWKMBDHVN".contains(&base.to_ascii_uppercase());
                if dna.is_empty()
                    || dna.is_circular()
                    || dna.is_protein_sequence()
                    || dna
                        .molecule_type()
                        .is_some_and(|kind| kind.to_ascii_lowercase().contains("rna"))
                    || !dna.forward_bytes().iter().all(allowed)
                    || ends
                        .iter()
                        .any(|end| end.len() > MAX_TOTAL_BP || !end.iter().all(allowed))
                {
                    return Err(invalid(format!(
                        "Fragment '{id}' must be nonempty linear DNA"
                    )));
                }
                let end = |five: bool, three: bool| match (five, three) {
                    (false, false) => "Blunt",
                    (true, false) => "5' overhang",
                    (false, true) => "3' overhang",
                    (true, true) => "Mixed end evidence",
                };
                let data = serde_json::to_vec(&(
                    dna.forward_bytes(),
                    overhang,
                    dna.features(),
                    dna.molecule_type(),
                ))
                .map_err(|error| invalid(format!("Could not bind fragment '{id}': {error}")))?;
                Ok((
                    FragmentEnds {
                        id: id.into(),
                        length_bp: dna.len(),
                        left: end(
                            !overhang.forward_5.is_empty(),
                            !overhang.reverse_3.is_empty(),
                        ),
                        right: end(
                            !overhang.reverse_5.is_empty(),
                            !overhang.forward_3.is_empty(),
                        ),
                    },
                    sha256_hex_bytes(&data),
                ))
            };
        let (first, first_hash) = snapshot(inputs[0], a)?;
        let (second, second_hash) = snapshot(inputs[1], b)?;
        Ok(([first, second], [first_hash, second_hash]))
    }

    pub(crate) fn fragment_ligation_review(
        &self,
        inputs: [&str; 2],
        protocol: LigationProtocol,
        circularize: bool,
    ) -> Result<FragmentLigationReview, EngineError> {
        let (fragments, input_sha256) = self.fragment_workspace_inputs(inputs)?;
        let mut orders = Vec::with_capacity(2);
        let product_count = self
            .plan_ligation_products(
                &inputs.map(str::to_owned),
                protocol,
                circularize,
                |left, right, status| {
                    orders.push(LigationOrder {
                        left_id: left.into(),
                        right_id: right.into(),
                        status,
                    });
                },
            )?
            .len();
        Ok(FragmentLigationReview {
            fragments,
            orders,
            product_count,
            protocol,
            circularize,
            input_sha256,
        })
    }

    pub(crate) fn apply_fragment_ligation_review(
        &mut self,
        review: &FragmentLigationReview,
    ) -> Result<super::OpResult, EngineError> {
        use super::{Engine, Operation};

        let [first, second] = &review.fragments;
        let current = self.fragment_ligation_review(
            [&first.id, &second.id],
            review.protocol,
            review.circularize,
        )?;
        if &current != review || current.product_count == 0 {
            return Err(EngineError {
                code: ErrorCode::InvalidInput,
                message: "Refresh the ligation review before applying it; inputs changed or no products are available".into(),
                cause_chain: vec![],
            });
        }
        self.apply(Operation::Ligation {
            inputs: vec![first.id.clone(), second.id.clone()],
            circularize_if_possible: review.circularize,
            output_id: None,
            protocol: review.protocol,
            output_prefix: None,
            unique: None,
        })
    }

    pub(crate) fn fragment_gibson_review(
        &self,
        inputs: [&str; 2],
        reverse_insert: bool,
    ) -> Result<FragmentGibsonReview, EngineError> {
        if inputs.iter().any(|id| id.trim() != *id) {
            return Err(EngineError::invalid_input(
                "Choose Gibson fragments without surrounding whitespace in their stored IDs",
            ));
        }
        let (_, input_sha256) = self.fragment_workspace_inputs(inputs)?;
        let plan = fragment_gibson_plan(inputs, reverse_insert);
        let preview = self.preview_gibson_assembly_plan(&plan)?;
        Ok(FragmentGibsonReview {
            preview,
            plan,
            input_sha256,
        })
    }

    pub(crate) fn apply_fragment_gibson_review(
        &mut self,
        review: &FragmentGibsonReview,
    ) -> Result<super::OpResult, EngineError> {
        use super::{Engine, Operation};

        let inputs = [
            &review.plan.destination.seq_id,
            &review.plan.fragments[0].seq_id,
        ];
        let (_, current_sha256) = self.fragment_workspace_inputs(inputs.map(String::as_str))?;
        if current_sha256 != review.input_sha256 || !review.preview.can_execute {
            return Err(EngineError::invalid_input(
                "Refresh the Gibson preview before applying it; inputs changed or the plan is blocked",
            ));
        }
        let plan_json = serde_json::to_string(&review.plan).map_err(|error| {
            EngineError::new(
                ErrorCode::Internal,
                format!("Could not encode reviewed Gibson plan: {error}"),
            )
        })?;
        self.apply(Operation::ApplyGibsonAssemblyPlan { plan_json })
    }

    pub(crate) fn fragment_infusion_review(
        &self,
        inputs: [&str; 2],
        overlap_bp: usize,
    ) -> Result<FragmentOverlapReview, EngineError> {
        self.fragment_workspace_inputs(inputs)?;
        Ok(self.check_fragment_overlap_family(
            &inputs.map(str::to_owned),
            overlap_bp,
            INFUSION_OVERLAP_POLICY,
        ))
    }
}

#[cfg(any(feature = "desktop-gui", test))]
fn fragment_gibson_plan(inputs: [&str; 2], reverse_insert: bool) -> GibsonAssemblyPlan {
    let [destination, insert] = inputs;
    let member = |kind: &str, id: &str| GibsonPlanAssemblyMember {
        kind: kind.into(),
        id: id.into(),
    };
    let left = member("destination_end", "dest_left");
    let right = member("destination_end", "dest_right");
    let fragment = member("fragment", "insert_1");
    let adapt = |junction: &str| {
        Some(GibsonPlanEndStrategy {
            mode: "primer_added_overlap".into(),
            target_junction_id: junction.into(),
        })
    };
    GibsonAssemblyPlan {
        schema: GIBSON_ASSEMBLY_PLAN_SCHEMA.into(),
        id: format!("gibson_plan_{destination}_{insert}"),
        title: format!("Gibson assembly plan: {destination} + {insert}"),
        destination: GibsonPlanDestination {
            seq_id: destination.into(),
            topology_before_opening: "linear".into(),
            opening: GibsonPlanOpening {
                mode: "existing_termini".into(),
                label: "existing termini".into(),
                left_end_id: left.id.clone(),
                right_end_id: right.id.clone(),
                uniqueness_requirement: "must_be_unambiguous".into(),
                ..Default::default()
            },
        },
        product: GibsonPlanProduct {
            topology: "linear".into(),
            ..Default::default()
        },
        fragments: vec![GibsonPlanFragment {
            id: fragment.id.clone(),
            seq_id: insert.into(),
            role: "insert".into(),
            orientation: if reverse_insert {
                "reverse_complement"
            } else {
                "forward"
            }
            .into(),
            left_end_strategy: adapt("junction_left"),
            right_end_strategy: adapt("junction_right"),
            ..Default::default()
        }],
        assembly_order: vec![left.clone(), fragment.clone(), right.clone()],
        junctions: vec![
            GibsonPlanJunction {
                id: "junction_left".into(),
                left_member: left,
                right_member: fragment.clone(),
                overlap_partition: Some(GibsonPlanOverlapPartition::default()),
                overlap_source: "derive_from_destination_left_flank".into(),
                distinct_from: vec!["junction_right".into()],
                ..Default::default()
            },
            GibsonPlanJunction {
                id: "junction_right".into(),
                left_member: fragment,
                right_member: right,
                overlap_partition: Some(GibsonPlanOverlapPartition::default()),
                overlap_source: "derive_from_destination_right_flank".into(),
                distinct_from: vec!["junction_left".into()],
                ..Default::default()
            },
        ],
        validation_policy: GibsonPlanValidationPolicy {
            require_unambiguous_destination_opening: true,
            require_distinct_terminal_junctions: true,
            adjacency_overlap_mismatch: "error".into(),
            uniqueness_checks: GibsonPlanUniquenessChecks {
                destination_context: "warn".into(),
                participating_fragments: "warn".into(),
                ..Default::default()
            },
            ..Default::default()
        },
        ..Default::default()
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::engine::ProjectState;

    fn fragments() -> GentleEngine {
        let mut state = ProjectState::default();
        state
            .sequences
            .insert("a".into(), DNAsequence::from_sequence("ACGT").unwrap());
        state
            .sequences
            .insert("b".into(), DNAsequence::from_sequence("TTAC").unwrap());
        GentleEngine::from_state(state)
    }

    #[test]
    fn fragment_ligation_workspace_review_matches_both_orders_and_circle_deduplication() {
        for circularize in [false, true] {
            let mut engine = fragments();
            let review = engine
                .fragment_ligation_review(["a", "b"], LigationProtocol::Blunt, circularize)
                .unwrap();
            assert_eq!(review.fragments[0].right, "Blunt");
            assert_eq!(review.orders.len(), 2);
            assert_eq!(review.orders[0].left_id, "a");
            assert_eq!(review.orders[1].left_id, "b");
            assert_eq!(
                review.orders[0].status,
                LigationPairStatus::Product {
                    length_bp: 8,
                    circular: circularize
                }
            );
            assert_eq!(review.product_count, if circularize { 1 } else { 2 });
            if circularize {
                assert_eq!(
                    review.orders[1].status,
                    LigationPairStatus::EquivalentCircularProduct
                );
            }
            assert_eq!(engine.state.sequences.len(), 2);
            assert!(engine.journal.is_empty());
            let result = engine.apply_fragment_ligation_review(&review).unwrap();
            assert_eq!(result.created_seq_ids.len(), review.product_count);
            assert_eq!(engine.journal.len(), 1);
            for (index, id) in result.created_seq_ids.iter().enumerate() {
                let product = &engine.state.sequences[id];
                assert_eq!(product.is_circular(), circularize);
                assert_eq!(
                    product.get_forward_string(),
                    ["ACGTTTAC", "TTACACGT"][index]
                );
            }
        }
    }

    #[test]
    fn fragment_ligation_workspace_refuses_stale_and_incompatible_reviews() {
        let mut engine = fragments();
        let incompatible = engine
            .fragment_ligation_review(["a", "b"], LigationProtocol::Sticky, false)
            .unwrap();
        assert_eq!(incompatible.product_count, 0);
        assert!(
            incompatible
                .orders
                .iter()
                .all(|order| order.status == LigationPairStatus::Incompatible)
        );
        assert!(
            engine
                .apply_fragment_ligation_review(&incompatible)
                .is_err()
        );

        let reviewed = engine
            .fragment_ligation_review(["a", "b"], LigationProtocol::Blunt, false)
            .unwrap();
        engine
            .state
            .sequences
            .insert("b".into(), DNAsequence::from_sequence("CCGT").unwrap());
        let current = engine
            .fragment_ligation_review(["a", "b"], LigationProtocol::Blunt, false)
            .unwrap();
        assert_eq!(
            reviewed.orders, current.orders,
            "same displayed counts, different bases"
        );
        assert!(engine.apply_fragment_ligation_review(&reviewed).is_err());
        assert_eq!(engine.state.sequences.len(), 2);
        assert!(engine.journal.is_empty());
    }

    #[test]
    fn fragment_ligation_workspace_retains_the_only_compatible_order() {
        use bio::io::fasta::Record;

        let mut engine = fragments();
        let left = Record::with_attrs("a", Some("molecule=dsdna f3=ACG"), b"ACGT");
        let right = Record::with_attrs("b", Some("molecule=dsdna r3=TGC"), b"TTAC");
        engine
            .state
            .sequences
            .insert("a".into(), DNAsequence::from_fasta_record(&left));
        engine
            .state
            .sequences
            .insert("b".into(), DNAsequence::from_fasta_record(&right));
        let review = engine
            .fragment_ligation_review(["b", "a"], LigationProtocol::Sticky, true)
            .unwrap();
        assert_eq!(review.fragments[0].left, "3' overhang");
        assert_eq!(review.fragments[1].right, "3' overhang");
        assert_eq!(review.orders[0].status, LigationPairStatus::Incompatible);
        assert_eq!(
            review.orders[1].status,
            LigationPairStatus::Product {
                length_bp: 11,
                circular: false
            }
        );
        let result = engine.apply_fragment_ligation_review(&review).unwrap();
        assert_eq!(result.created_seq_ids.len(), 1);
        let product = &engine.state.sequences[&result.created_seq_ids[0]];
        assert!(!product.is_circular());
        assert_eq!(product.get_forward_string(), "ACGTACGTTAC");
    }

    #[test]
    fn fragment_cloning_workspace_gibson_reviews_then_applies_shared_plan() {
        use super::super::Operation;

        // Invented linear DNA only; the insert has distinguishable terminal segments.
        const DESTINATION: &str =
            "AAGTCGTCGCTGATCGACATCGTTACCATGGTCGGATAACCATGACTGCATACTAGCTCAGTGAGGCA";
        const INSERT: &str = "ATGCGTACGTTAGCGTACGATCGTACGTAGCTAGCTAGCATCGATCGA";
        let mut engine = fragments();
        engine
            .state
            .sequences
            .insert("a".into(), DNAsequence::from_sequence(DESTINATION).unwrap());
        engine
            .state
            .sequences
            .insert("b".into(), DNAsequence::from_sequence(INSERT).unwrap());
        let before = serde_json::to_value(engine.state()).unwrap();

        let review = engine.fragment_gibson_review(["a", "b"], true).unwrap();
        assert!(review.preview.can_execute, "{:?}", review.preview.errors);
        assert_eq!(review.preview.destination.opening_mode, "existing_termini");
        assert_eq!(review.preview.insert.orientation, "reverse");
        assert_eq!(review.preview.resolved_junctions.len(), 2);
        let direct = engine.preview_gibson_assembly_plan(&review.plan).unwrap();
        assert_eq!(
            serde_json::to_value(&review.preview).unwrap(),
            serde_json::to_value(direct).unwrap()
        );
        assert_eq!(serde_json::to_value(engine.state()).unwrap(), before);
        assert!(engine.operation_log().is_empty());

        engine.state.sequences.insert(
            "b".into(),
            DNAsequence::from_sequence(&INSERT.replacen('A', "T", 1)).unwrap(),
        );
        let error = engine.apply_fragment_gibson_review(&review).unwrap_err();
        assert!(error.message.contains("inputs changed"));
        assert!(engine.operation_log().is_empty());

        engine
            .state
            .sequences
            .insert("b".into(), DNAsequence::from_sequence(INSERT).unwrap());
        let out = engine.apply_fragment_gibson_review(&review).unwrap();
        assert_eq!(out.created_seq_ids.len(), 3);
        assert!(matches!(
            &engine.operation_log().last().unwrap().op,
            Operation::ApplyGibsonAssemblyPlan { .. }
        ));
        let product = &engine.state().sequences["a_with_b"];
        assert!(!product.is_circular());
        assert_eq!(
            product.get_forward_string(),
            format!("{DESTINATION}{}", GentleEngine::reverse_complement(INSERT)),
        );
        engine.undo_last_operation().unwrap();
        assert_eq!(serde_json::to_value(engine.state()).unwrap(), before);
    }

    #[test]
    fn fragment_cloning_workspace_infusion_checks_only_the_selected_order() {
        let engine = fragments();
        let before = serde_json::to_value(engine.state()).unwrap();
        let matched = engine.fragment_infusion_review(["a", "b"], 1).unwrap();
        assert!(matched.errors.is_empty());
        assert!(matched.warnings[0].starts_with("In-Fusion overlap_bp=1"));
        let mismatch = engine.fragment_infusion_review(["b", "a"], 1).unwrap();
        assert!(mismatch.errors[0].contains("In-Fusion overlap mismatch"));
        let invalid = engine.fragment_infusion_review(["a", "b"], 0).unwrap();
        assert!(invalid.errors[0].contains("overlap_bp >= 1"));
        assert!(engine.fragment_infusion_review(["a", "a"], 1).is_err());
        assert_eq!(serde_json::to_value(engine.state()).unwrap(), before);
        assert!(engine.operation_log().is_empty());
        assert_eq!(engine.undo_available(), 0);
    }
}
