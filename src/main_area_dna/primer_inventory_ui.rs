//! Project primer inventory over the shared review and evidence operations.

use super::MainAreaDna;
use crate::{
    egui_compat::{HostedWindowSpec, show_hosted_window},
    engine::{GentleEngine, Operation},
};
use eframe::egui;
use gentle_protocol::primer_inventory::{
    PrimerInventoryChange, PrimerInventoryDesign, PrimerInventoryDesignKind,
    PrimerInventoryDesignReview, PrimerInventoryRole, PrimerInventoryRow, PrimerInventorySource,
};
use std::sync::{Arc, RwLock, Weak};

#[derive(Clone, Debug)]
struct ReportChoice {
    kind: PrimerInventoryDesignKind,
    id: String,
    template: String,
}

#[derive(Clone, Debug)]
pub(super) struct PrimerInventoryUi {
    engine: Weak<RwLock<GentleEngine>>,
    open: bool,
    revision: Option<u64>,
    choices: Vec<ReportChoice>,
    rows: Vec<PrimerInventoryRow>,
    source: PrimerInventorySource,
    reviewed: Option<PrimerInventoryDesignReview>,
    new_id: String,
    selected_id: String,
    reference: String,
    message: String,
}

impl Default for PrimerInventoryUi {
    fn default() -> Self {
        Self {
            engine: Weak::new(),
            open: false,
            revision: None,
            choices: Vec::new(),
            rows: Vec::new(),
            source: PrimerInventorySource {
                design_kind: PrimerInventoryDesignKind::PrimerPair,
                report_id: String::new(),
                rank: 1,
                role: PrimerInventoryRole::Forward,
            },
            reviewed: None,
            new_id: String::new(),
            selected_id: String::new(),
            reference: String::new(),
            message: String::new(),
        }
    }
}

fn role_label(role: PrimerInventoryRole) -> &'static str {
    match role {
        PrimerInventoryRole::Forward => "Forward primer",
        PrimerInventoryRole::Reverse => "Reverse primer",
        PrimerInventoryRole::Probe => "Probe",
    }
}

fn render_design(ui: &mut egui::Ui, design: &PrimerInventoryDesign) {
    ui.label(format!(
        "{} rank {} / {} / template {}",
        design.source.report_id,
        design.source.rank,
        role_label(design.source.role),
        design.template
    ));
    ui.label(format!("5' to 3': {}", design.sequence_5_to_3));
    ui.label(format!(
        "Binding {}..{} (0-based, end exclusive) | Tm {:.1} C | GC {:.1}%",
        design.binding_start_0based,
        design.binding_end_0based_exclusive,
        design.tm_c,
        design.gc_fraction * 100.0
    ));
    ui.label("Source report SHA-256")
        .on_hover_text(&design.report_sha256);
}

impl PrimerInventoryUi {
    fn refresh(&mut self, engine: &GentleEngine) {
        let revision = engine.mutation_revision();
        if self.revision == Some(revision) {
            return;
        }
        self.reviewed = None;
        self.revision = Some(revision);
        match engine.inspect_primer_inventory(None) {
            Ok(report) => {
                self.rows = report.records;
                self.choices = engine
                    .list_primer_design_reports()
                    .into_iter()
                    .map(|report| ReportChoice {
                        kind: PrimerInventoryDesignKind::PrimerPair,
                        id: report.report_id,
                        template: report.template,
                    })
                    .chain(engine.list_qpcr_design_reports().into_iter().map(|report| {
                        ReportChoice {
                            kind: PrimerInventoryDesignKind::QpcrAssay,
                            id: report.report_id,
                            template: report.template,
                        }
                    }))
                    .collect();
            }
            Err(error) => {
                self.rows.clear();
                self.choices.clear();
                self.message = error.message;
            }
        }
    }
}

impl MainAreaDna {
    pub(super) fn open_primer_inventory(&mut self) {
        if let Some(engine) = &self.engine {
            let current = Arc::downgrade(engine);
            if !self.primer_inventory.engine.ptr_eq(&current) {
                self.primer_inventory = PrimerInventoryUi {
                    engine: current,
                    ..Default::default()
                };
            }
            self.primer_inventory.open = true;
        }
    }

    pub(super) fn render_primer_inventory(&mut self, ctx: &egui::Context) {
        if !self.primer_inventory.open {
            return;
        }
        let Some(engine) = self
            .engine
            .clone()
            .filter(|engine| self.primer_inventory.engine.ptr_eq(&Arc::downgrade(engine)))
        else {
            self.primer_inventory = PrimerInventoryUi::default();
            return;
        };
        let mut state = std::mem::take(&mut self.primer_inventory);
        let ready = if let Ok(guard) = engine.try_read() {
            state.refresh(&guard);
            true
        } else {
            false
        };
        let mut open = true;
        let mut apply = None;
        let spec = HostedWindowSpec::new(
            "Primer inventory",
            egui::Id::unique(("primer_inventory", self.panel_scope_key())),
            egui::vec2(690.0, 560.0),
            egui::vec2(380.0, 270.0),
        );
        show_hosted_window(ctx, &spec, &mut open, |ui| {
            crate::app::help_topics::button(ui, crate::app::help_topics::HelpTopic::PrimerInventory);
            egui::ScrollArea::vertical().show(ui, |ui| {
                ui.label("A saved PCR or qPCR design is not stock. Record material status only from your own evidence. This window does not place orders.");
                if !ready {
                    ui.label("Project is busy. Review and changes are unavailable.");
                }
                ui.separator();
                ui.heading("Track a saved design");
                let previous = state.source.clone();
                let selected = state.choices.iter().find(|report| {
                    report.kind == state.source.design_kind && report.id == state.source.report_id
                });
                egui::ComboBox::from_id_salt("inventory_source")
                    .selected_text(selected.map_or_else(|| "Choose a design report".into(), report_label))
                    .show_ui(ui, |ui| {
                        for report in &state.choices {
                            let selected = report.kind == state.source.design_kind
                                && report.id == state.source.report_id;
                            if ui.selectable_label(selected, report_label(report)).clicked() && !selected {
                                state.source.design_kind = report.kind;
                                state.source.report_id.clone_from(&report.id);
                                state.source.rank = 1;
                                state.source.role = PrimerInventoryRole::Forward;
                            }
                        }
                    });
                if state.choices.is_empty() && ready {
                    ui.label("No saved designs. Run PCR or qPCR design to create a report.");
                }
                ui.horizontal_wrapped(|ui| {
                    ui.label("Rank");
                    ui.add(egui::DragValue::new(&mut state.source.rank).range(1..=usize::MAX));
                    egui::ComboBox::from_id_salt("inventory_role")
                        .selected_text(role_label(state.source.role))
                        .show_ui(ui, |ui| {
                            for role in [PrimerInventoryRole::Forward, PrimerInventoryRole::Reverse, PrimerInventoryRole::Probe] {
                                if role != PrimerInventoryRole::Probe || state.source.design_kind == PrimerInventoryDesignKind::QpcrAssay {
                                    ui.selectable_value(&mut state.source.role, role, role_label(role));
                                }
                            }
                        });
                });
                if previous != state.source {
                    state.reviewed = None;
                    state.message.clear();
                }
                let has_source = state.choices.iter().any(|report| {
                    report.kind == state.source.design_kind && report.id == state.source.report_id
                });
                if ui.add_enabled(ready && has_source, egui::Button::new("Inspect design")).clicked() {
                    state.reviewed = None;
                    state.message.clear();
                    match engine.try_read() {
                        Ok(guard) => match guard.inspect_primer_inventory(Some(&state.source)) {
                            Ok(report) => state.reviewed = report.reviewed_design,
                            Err(error) => state.message = error.message,
                        },
                        Err(_) => state.message = "Project is busy. Try inspecting again.".into(),
                    }
                }
                if let Some(review) = &state.reviewed {
                    render_design(ui, &review.design);
                    ui.horizontal_wrapped(|ui| {
                        ui.label("New inventory ID");
                        ui.text_edit_singleline(&mut state.new_id);
                        if ui.add_enabled(ready && !state.new_id.trim().is_empty(), egui::Button::new("Track as designed")).clicked() {
                            apply = Some(PrimerInventoryChange::Track {
                                inventory_id: state.new_id.trim().into(),
                                source: review.design.source.clone(),
                                expected_design_sha256: review.design_sha256.clone(),
                            });
                        }
                    });
                }
                ui.separator();
                ui.heading(format!("Tracked records ({})", state.rows.len()));
                if !state.rows.is_empty() {
                    let old_selection = state.selected_id.clone();
                    egui::ComboBox::from_id_salt("inventory_record")
                        .selected_text(if state.selected_id.is_empty() { "Choose an inventory record" } else { &state.selected_id })
                        .show_ui(ui, |ui| {
                            for row in &state.rows {
                                ui.selectable_value(
                                    &mut state.selected_id,
                                    row.record.inventory_id.clone(),
                                    format!("{}: {}", row.record.inventory_id, row.status.label()),
                                );
                            }
                        });
                    if old_selection != state.selected_id {
                        state.reference.clear();
                    }
                }
                if let Some(row) = state.rows.iter().find(|row| row.record.inventory_id == state.selected_id) {
                    render_design(ui, &row.record.design);
                    ui.strong(row.status.label());
                    for event in &row.record.events {
                        if let Some(reference) = &event.reference {
                            ui.label(format!("{}: {}", event.status.label(), reference));
                        }
                    }
                    if let Some(next) = row.status.next() {
                        ui.horizontal_wrapped(|ui| {
                            ui.label("Local evidence reference");
                            ui.text_edit_singleline(&mut state.reference);
                            if ui.add_enabled(ready && !state.reference.trim().is_empty(), egui::Button::new(format!("Record {}", next.label()))).clicked() {
                                apply = Some(PrimerInventoryChange::RecordStatus {
                                    inventory_id: row.record.inventory_id.clone(),
                                    expected_record_sha256: row.record_sha256.clone(),
                                    status: next,
                                    reference: state.reference.clone(),
                                });
                            }
                        });
                    }
                }
                if !state.message.is_empty() {
                    ui.label(&state.message);
                }
            });
        });
        if !open {
            self.primer_inventory = PrimerInventoryUi::default();
            return;
        }
        if let Some(change) = apply {
            state.revision = None;
            let result = self.apply_operation_with_feedback_and_result(
                Operation::ApplyPrimerInventoryChange { change },
            );
            if let Some(row) = result
                .and_then(|out| out.primer_inventory)
                .and_then(|report| report.records.into_iter().next())
            {
                state.selected_id = row.record.inventory_id;
                state.reference.clear();
                state.new_id.clear();
                state.message = format!("Recorded: {}", row.status.label());
            } else {
                state.message.clone_from(&self.op_status);
            }
        }
        self.primer_inventory = state;
    }
}

fn report_label(report: &ReportChoice) -> String {
    let kind = match report.kind {
        PrimerInventoryDesignKind::PrimerPair => "PCR",
        PrimerInventoryDesignKind::QpcrAssay => "qPCR",
    };
    format!("{} ({kind}, {})", report.id, report.template)
}
