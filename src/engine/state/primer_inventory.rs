//! Project-owned primer inventory. Design snapshots never imply physical status.

use super::{EngineError, ErrorCode, GentleEngine, PrimerDesignPrimerRecord};
use crate::digest_utils::{canonical_json_string, sha256_hex_str};
use gentle_protocol::primer_inventory::*;
use serde::{Deserialize, Serialize};
use std::collections::BTreeMap;

const METADATA_KEY: &str = "primer_inventory";
const MAX_RECORDS: usize = 4096;
const MAX_REFERENCE_BYTES: usize = 240;

#[derive(Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
struct Store {
    schema: String,
    records: BTreeMap<String, PrimerInventoryRecord>,
}

fn digest(value: &impl Serialize) -> Result<String, EngineError> {
    let json = canonical_json_string(value).map_err(|error| {
        EngineError::new(
            ErrorCode::Internal,
            format!("Cannot serialize inventory binding: {error}"),
        )
    })?;
    Ok(sha256_hex_str(&json))
}

#[cfg(test)]
pub(super) mod tests {
    use super::*;
    use crate::{
        engine::{
            Engine, LifecycleRequest, OligoOrderForm, Operation,
            PRIMER_DESIGN_REPORTS_METADATA_KEY, PrimerDesignPairRecord, PrimerDesignReport,
            PrimerDesignStore, ProjectState, QpcrAssayRecord, QpcrDesignReport,
        },
        engine_shell::{ShellCommand, execute_shell_command},
    };

    fn synthetic_store() -> PrimerDesignStore {
        let primer = PrimerDesignPrimerRecord {
            sequence: "GGACGTACGTACGT".into(),
            start_0based: 2,
            end_0based_exclusive: 14,
            non_annealing_5prime_tail_bp: 2,
            tm_c: 54.5,
            gc_fraction: 0.5,
            ..Default::default()
        };
        let pcr = PrimerDesignReport {
            schema: "synthetic-pcr".into(),
            report_id: "pair".into(),
            template: "synthetic-template".into(),
            pair_count: 1,
            pairs: vec![PrimerDesignPairRecord {
                rank: 1,
                forward: primer.clone(),
                reverse: primer.clone(),
                ..Default::default()
            }],
            ..Default::default()
        };
        let qpcr = QpcrDesignReport {
            schema: "synthetic-qpcr".into(),
            report_id: "assay".into(),
            template: "synthetic-template".into(),
            assay_count: 1,
            assays: vec![QpcrAssayRecord {
                rank: 1,
                forward: primer.clone(),
                reverse: primer.clone(),
                probe: primer,
                ..Default::default()
            }],
            ..Default::default()
        };
        PrimerDesignStore {
            reports: [(pcr.report_id.clone(), pcr)].into(),
            qpcr_reports: [(qpcr.report_id.clone(), qpcr)].into(),
            oligo_order_forms: [(
                "draft".into(),
                OligoOrderForm {
                    form_id: "draft".into(),
                    ..Default::default()
                },
            )]
            .into(),
            ..Default::default()
        }
    }

    fn source(
        design_kind: PrimerInventoryDesignKind,
        role: PrimerInventoryRole,
    ) -> PrimerInventorySource {
        PrimerInventorySource {
            report_id: match design_kind {
                PrimerInventoryDesignKind::PrimerPair => "pair",
                PrimerInventoryDesignKind::QpcrAssay => "assay",
            }
            .into(),
            design_kind,
            rank: 1,
            role,
        }
    }

    fn seed() -> GentleEngine {
        let mut engine = GentleEngine::new();
        engine
            .write_primer_design_store_snapshot(synthetic_store())
            .unwrap();
        engine
    }

    fn review(
        engine: &GentleEngine,
        source: &PrimerInventorySource,
    ) -> PrimerInventoryDesignReview {
        engine
            .inspect_primer_inventory(Some(source))
            .unwrap()
            .reviewed_design
            .unwrap()
    }

    fn track(id: &str, review: &PrimerInventoryDesignReview) -> Operation {
        Operation::ApplyPrimerInventoryChange {
            change: PrimerInventoryChange::Track {
                inventory_id: id.into(),
                source: review.design.source.clone(),
                expected_design_sha256: review.design_sha256.clone(),
            },
        }
    }

    pub(crate) fn adapter_fixture() -> (ProjectState, Operation, Operation) {
        let engine = seed();
        let source = source(
            PrimerInventoryDesignKind::QpcrAssay,
            PrimerInventoryRole::Probe,
        );
        let approved_design = review(&engine, &source);
        (
            engine.state().clone(),
            Operation::InspectPrimerInventory {
                source: Some(source),
            },
            track("synthetic-vial", &approved_design),
        )
    }

    fn advance(
        row: &PrimerInventoryRow,
        status: PrimerInventoryStatus,
        reference: &str,
    ) -> Operation {
        Operation::ApplyPrimerInventoryChange {
            change: PrimerInventoryChange::RecordStatus {
                inventory_id: row.record.inventory_id.clone(),
                expected_record_sha256: row.record_sha256.clone(),
                status,
                reference: reference.into(),
            },
        }
    }

    fn applied_row(engine: &mut GentleEngine, op: Operation) -> PrimerInventoryRow {
        engine
            .apply(op)
            .unwrap()
            .primer_inventory
            .unwrap()
            .records
            .remove(0)
    }

    #[test]
    fn primer_inventory_shell_review_preserves_state_and_roles_stay_separate() {
        let mut engine = seed();
        let forward = source(
            PrimerInventoryDesignKind::PrimerPair,
            PrimerInventoryRole::Forward,
        );
        let before = serde_json::to_value(engine.state()).unwrap();
        let inspect = Operation::InspectPrimerInventory {
            source: Some(forward.clone()),
        };
        assert!(LifecycleRequest::Operation(&inspect).preserves_project_content());
        let command = ShellCommand::Op {
            payload: serde_json::to_string(&inspect).unwrap(),
        };
        assert!(!command.is_state_mutating());
        let out = execute_shell_command(&mut engine, &command).unwrap();
        assert!(!out.state_changed);
        let report: PrimerInventoryReport =
            serde_json::from_value(out.output["result"]["primer_inventory"].clone()).unwrap();
        assert!(report.records.is_empty(), "a saved draft is not stock");
        assert_eq!(serde_json::to_value(engine.state()).unwrap(), before);
        assert_eq!(engine.undo_available(), 0);

        let forward = report.reviewed_design.unwrap();
        let reverse = review(
            &engine,
            &source(
                PrimerInventoryDesignKind::PrimerPair,
                PrimerInventoryRole::Reverse,
            ),
        );
        let probe = review(
            &engine,
            &source(
                PrimerInventoryDesignKind::QpcrAssay,
                PrimerInventoryRole::Probe,
            ),
        );
        assert_eq!(forward.design.sequence_5_to_3, "GGACGTACGTACGT");
        assert_eq!(
            forward.design.sequence_5_to_3,
            reverse.design.sequence_5_to_3
        );
        assert_eq!(forward.design.report_sha256, reverse.design.report_sha256);
        assert_ne!(
            forward.design.source.design_kind,
            probe.design.source.design_kind
        );
        assert_ne!(forward.design_sha256, reverse.design_sha256);
        let invalid_probe = source(
            PrimerInventoryDesignKind::PrimerPair,
            PrimerInventoryRole::Probe,
        );
        assert!(
            engine
                .inspect_primer_inventory(Some(&invalid_probe))
                .is_err()
        );
        let op = track("alpha", &forward);
        assert!(!LifecycleRequest::Operation(&op).preserves_project_content());
        let command = ShellCommand::Op {
            payload: serde_json::to_string(&op).unwrap(),
        };
        assert!(command.is_state_mutating());
        let out = execute_shell_command(&mut engine, &command).unwrap();
        assert!(out.state_changed);
        let first = &out.output["result"]["primer_inventory"]["records"][0];
        assert_eq!(first["status"], "designed");
        applied_row(&mut engine, track("beta", &reverse));
        applied_row(&mut engine, track("gamma", &probe));
        let inventory = engine.inspect_primer_inventory(None).unwrap();
        assert_eq!(inventory.records.len(), 3);
        assert_eq!(
            inventory.records[1].record.design.source.role,
            PrimerInventoryRole::Reverse
        );
        assert_eq!(
            inventory.records[2].record.design.source.role,
            PrimerInventoryRole::Probe
        );
        assert_eq!(
            engine.state().metadata[PRIMER_DESIGN_REPORTS_METADATA_KEY],
            before["metadata"][PRIMER_DESIGN_REPORTS_METADATA_KEY]
        );
    }

    #[test]
    fn primer_inventory_status_requires_evidence_and_roundtrips_with_undo() {
        let mut engine = seed();
        let reviewed = review(
            &engine,
            &source(
                PrimerInventoryDesignKind::PrimerPair,
                PrimerInventoryRole::Forward,
            ),
        );
        let mut row = applied_row(&mut engine, track("lot-1", &reviewed));
        let before = serde_json::to_value(engine.state()).unwrap();
        let checkpoints = engine.undo_available();
        assert!(engine.apply(track("lot-1", &reviewed)).is_err());
        assert!(
            engine
                .apply(advance(
                    &row,
                    PrimerInventoryStatus::Ordered,
                    "purchase record"
                ))
                .is_err()
        );
        assert!(
            engine
                .apply(advance(&row, PrimerInventoryStatus::Reviewed, "  "))
                .is_err()
        );
        assert_eq!(serde_json::to_value(engine.state()).unwrap(), before);
        assert_eq!(engine.undo_available(), checkpoints);

        let original = row.clone();
        for (next, reference) in [
            (PrimerInventoryStatus::Reviewed, "lab notebook 10"),
            (PrimerInventoryStatus::Ordered, "purchase receipt 20"),
            (PrimerInventoryStatus::Received, "delivery receipt 30"),
            (PrimerInventoryStatus::AvailableLocally, "freezer slot 40"),
            (PrimerInventoryStatus::Consumed, "lab notebook 50"),
        ] {
            let advanced = applied_row(&mut engine, advance(&row, next, reference));
            assert_ne!(advanced.record_sha256, row.record_sha256);
            assert_eq!(advanced.status, next);
            assert_eq!(
                advanced.record.events.last().unwrap().reference.as_deref(),
                Some(reference)
            );
            row = advanced;
        }
        assert!(
            engine
                .apply(advance(&original, PrimerInventoryStatus::Reviewed, "stale"))
                .is_err()
        );
        assert!(
            engine
                .apply(advance(&row, PrimerInventoryStatus::Consumed, "repeat"))
                .is_err()
        );
        assert_eq!(row.record.events.len(), 6);
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("primer inventory.json");
        let path = path.to_str().unwrap();
        engine.state().save_to_path(path).unwrap();
        let reloaded = GentleEngine::from_state(ProjectState::load_from_path(path).unwrap());
        let reopened = reloaded
            .inspect_primer_inventory(None)
            .unwrap()
            .records
            .remove(0);
        assert_eq!(reopened.record_sha256, row.record_sha256);
        assert_eq!(reopened.record, row.record);
        engine.undo_last_operation().unwrap();
        let undone = engine
            .inspect_primer_inventory(None)
            .unwrap()
            .records
            .remove(0);
        assert_eq!(undone.status, PrimerInventoryStatus::AvailableLocally);
        engine.redo_last_operation().unwrap();
        assert_eq!(
            engine.inspect_primer_inventory(None).unwrap().records[0].record_sha256,
            row.record_sha256
        );
    }

    #[test]
    fn primer_inventory_refuses_changed_design_and_tampered_snapshot() {
        let mut engine = seed();
        let selector = source(
            PrimerInventoryDesignKind::PrimerPair,
            PrimerInventoryRole::Forward,
        );
        let old = review(&engine, &selector);
        let mut store = engine.read_primer_design_store();
        store.reports.get_mut("pair").unwrap().pairs[0].score = 1.0;
        engine.write_primer_design_store_snapshot(store).unwrap();
        assert!(engine.apply(track("stale", &old)).is_err());
        assert!(
            engine
                .inspect_primer_inventory(None)
                .unwrap()
                .records
                .is_empty()
        );
        let fresh = review(&engine, &selector);
        assert_eq!(fresh.design.sequence_5_to_3, old.design.sequence_5_to_3);
        assert_ne!(fresh.design_sha256, old.design_sha256);
        applied_row(&mut engine, track("fresh", &fresh));
        engine.state.metadata.get_mut(METADATA_KEY).unwrap()["records"]["fresh"]["design"]["sequence_5_to_3"] =
            "AAA".into();
        assert!(engine.inspect_primer_inventory(None).is_err());
    }
}

fn valid_id(id: &str) -> bool {
    !id.is_empty()
        && id.len() <= 80
        && id
            .bytes()
            .all(|byte| byte.is_ascii_alphanumeric() || matches!(byte, b'-' | b'_' | b'.'))
}

fn valid_reference(reference: &str) -> bool {
    !reference.is_empty()
        && reference.len() <= MAX_REFERENCE_BYTES
        && reference.trim() == reference
        && !reference.chars().any(char::is_control)
}

fn current_status(record: &PrimerInventoryRecord) -> Result<PrimerInventoryStatus, EngineError> {
    let bad_history =
        || EngineError::invalid_input("Invalid stored primer inventory event history");
    let Some((first, rest)) = record.events.split_first() else {
        return Err(bad_history());
    };
    if first.status != PrimerInventoryStatus::Designed || first.reference.is_some() {
        return Err(bad_history());
    }
    let mut status = first.status;
    for event in rest {
        if status.next() != Some(event.status)
            || !event.reference.as_deref().is_some_and(valid_reference)
        {
            return Err(bad_history());
        }
        status = event.status;
    }
    Ok(status)
}

fn row(record: PrimerInventoryRecord) -> Result<PrimerInventoryRow, EngineError> {
    Ok(PrimerInventoryRow {
        status: current_status(&record)?,
        record_sha256: digest(&record)?,
        record,
    })
}

fn record_molecule<'a>(
    role: PrimerInventoryRole,
    forward: &'a PrimerDesignPrimerRecord,
    reverse: &'a PrimerDesignPrimerRecord,
    probe: Option<&'a PrimerDesignPrimerRecord>,
) -> Result<&'a PrimerDesignPrimerRecord, EngineError> {
    match role {
        PrimerInventoryRole::Forward => Ok(forward),
        PrimerInventoryRole::Reverse => Ok(reverse),
        PrimerInventoryRole::Probe => probe
            .ok_or_else(|| EngineError::invalid_input("The selected design does not have a probe")),
    }
}

fn design_review(
    source: PrimerInventorySource,
    report_schema: String,
    report_sha256: String,
    template: String,
    primer: &PrimerDesignPrimerRecord,
) -> Result<PrimerInventoryDesignReview, EngineError> {
    if primer.sequence.is_empty()
        || primer.sequence.len() > 4096
        || !primer
            .sequence
            .bytes()
            .all(|base| b"ACGTRYSWKMBDHVN".contains(&base.to_ascii_uppercase()))
        || primer.start_0based >= primer.end_0based_exclusive
        || !primer.tm_c.is_finite()
        || !(0.0..=1.0).contains(&primer.gc_fraction)
    {
        return Err(EngineError::invalid_input(
            "Selected report role has no complete DNA oligo design",
        ));
    }
    let design = PrimerInventoryDesign {
        source,
        report_schema,
        report_sha256,
        template,
        sequence_5_to_3: primer.sequence.clone(),
        binding_start_0based: primer.start_0based,
        binding_end_0based_exclusive: primer.end_0based_exclusive,
        tm_c: primer.tm_c,
        gc_fraction: primer.gc_fraction,
    };
    Ok(PrimerInventoryDesignReview {
        design_sha256: digest(&design)?,
        design,
    })
}

impl GentleEngine {
    fn read_primer_inventory(&self) -> Result<Store, EngineError> {
        let Some(value) = self.state.metadata.get(METADATA_KEY) else {
            return Ok(Store {
                schema: PRIMER_INVENTORY_SCHEMA.into(),
                records: BTreeMap::new(),
            });
        };
        let store: Store = serde_json::from_value(value.clone()).map_err(|error| {
            EngineError::invalid_input(format!("Invalid saved primer inventory: {error}"))
        })?;
        if store.schema != PRIMER_INVENTORY_SCHEMA || store.records.len() > MAX_RECORDS {
            return Err(EngineError::invalid_input(
                "Unsupported primer inventory schema or record count",
            ));
        }
        for (id, record) in &store.records {
            if !valid_id(id)
                || id != &record.inventory_id
                || digest(&record.design)? != record.design_sha256
            {
                return Err(EngineError::invalid_input(
                    "A saved primer inventory record does not match its identity or design binding",
                ));
            }
            current_status(record)?;
        }
        Ok(store)
    }

    fn resolve_primer_inventory_design(
        &self,
        source: &PrimerInventorySource,
    ) -> Result<PrimerInventoryDesignReview, EngineError> {
        if source.rank == 0 {
            return Err(EngineError::invalid_input("Select a positive report rank"));
        }
        let bad_rank = || {
            EngineError::invalid_input("The stored design report has no unique row with that rank")
        };
        match source.design_kind {
            PrimerInventoryDesignKind::PrimerPair => {
                let report = self.get_primer_design_report(&source.report_id)?;
                let mut candidates = report.pairs.iter().filter(|pair| pair.rank == source.rank);
                let pair = candidates.next().ok_or_else(bad_rank)?;
                if candidates.next().is_some() {
                    return Err(bad_rank());
                }
                let primer = record_molecule(source.role, &pair.forward, &pair.reverse, None)?;
                design_review(
                    PrimerInventorySource {
                        report_id: report.report_id.clone(),
                        ..source.clone()
                    },
                    report.schema.clone(),
                    digest(&report)?,
                    report.template.clone(),
                    primer,
                )
            }
            PrimerInventoryDesignKind::QpcrAssay => {
                let report = self.get_qpcr_design_report(&source.report_id)?;
                let mut candidates = report
                    .assays
                    .iter()
                    .filter(|assay| assay.rank == source.rank);
                let assay = candidates.next().ok_or_else(bad_rank)?;
                if candidates.next().is_some() {
                    return Err(bad_rank());
                }
                let primer = record_molecule(
                    source.role,
                    &assay.forward,
                    &assay.reverse,
                    Some(&assay.probe),
                )?;
                design_review(
                    PrimerInventorySource {
                        report_id: report.report_id.clone(),
                        ..source.clone()
                    },
                    report.schema.clone(),
                    digest(&report)?,
                    report.template.clone(),
                    primer,
                )
            }
        }
    }

    /// Inspect project inventory or resolve a concrete stored design, without materializing a record.
    pub(crate) fn inspect_primer_inventory(
        &self,
        source: Option<&PrimerInventorySource>,
    ) -> Result<PrimerInventoryReport, EngineError> {
        Ok(PrimerInventoryReport {
            schema: PRIMER_INVENTORY_SCHEMA.into(),
            records: self
                .read_primer_inventory()?
                .records
                .into_values()
                .map(row)
                .collect::<Result<_, _>>()?,
            reviewed_design: source
                .map(|source| self.resolve_primer_inventory_design(source))
                .transpose()?,
        })
    }

    pub(super) fn apply_primer_inventory_change(
        &mut self,
        change: PrimerInventoryChange,
    ) -> Result<PrimerInventoryReport, EngineError> {
        let mut store = self.read_primer_inventory()?;
        let changed = match change {
            PrimerInventoryChange::Track {
                inventory_id,
                source,
                expected_design_sha256,
            } => {
                if !valid_id(&inventory_id)
                    || store.records.contains_key(&inventory_id)
                    || store.records.len() == MAX_RECORDS
                {
                    return Err(EngineError::invalid_input(
                        "Choose a new inventory ID (ASCII letters, digits, dot, underscore or hyphen; at most 80 characters) within the inventory limit",
                    ));
                }
                let review = self.resolve_primer_inventory_design(&source)?;
                if review.design_sha256 != expected_design_sha256 {
                    return Err(EngineError::invalid_input(
                        "Design report changed; inspect it again before tracking",
                    ));
                }
                let record = PrimerInventoryRecord {
                    inventory_id: inventory_id.clone(),
                    design: review.design,
                    design_sha256: review.design_sha256,
                    events: vec![PrimerInventoryEvent {
                        status: PrimerInventoryStatus::Designed,
                        reference: None,
                    }],
                };
                let changed = row(record.clone())?;
                store.records.insert(inventory_id, record);
                changed
            }
            PrimerInventoryChange::RecordStatus {
                inventory_id,
                expected_record_sha256,
                status,
                reference,
            } => {
                let record = store.records.get_mut(&inventory_id).ok_or_else(|| {
                    EngineError::new(ErrorCode::NotFound, "Inventory record not found")
                })?;
                if digest(&*record)? != expected_record_sha256 {
                    return Err(EngineError::invalid_input(
                        "Inventory record changed; refresh it before recording a status",
                    ));
                }
                if current_status(record)?.next() != Some(status) {
                    return Err(EngineError::invalid_input(
                        "Record the next inventory status; skipped, repeated and post-consumption transitions are refused",
                    ));
                }
                let reference = reference.trim().to_owned();
                if !valid_reference(&reference) {
                    return Err(EngineError::invalid_input(
                        "Enter a nonempty local evidence reference (at most 240 bytes)",
                    ));
                }
                record.events.push(PrimerInventoryEvent {
                    status,
                    reference: Some(reference),
                });
                row(record.clone())?
            }
        };
        let encoded = serde_json::to_value(store).map_err(|error| {
            EngineError::new(
                ErrorCode::Internal,
                format!("Cannot save primer inventory: {error}"),
            )
        })?;
        self.state.metadata.insert(METADATA_KEY.into(), encoded);
        Ok(PrimerInventoryReport {
            schema: PRIMER_INVENTORY_SCHEMA.into(),
            records: vec![changed],
            reviewed_design: None,
        })
    }
}
