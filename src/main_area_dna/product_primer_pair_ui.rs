//! Read-only product primer check, presenting the shared engine report.

use super::{MainAreaDna, egui};
use crate::egui_compat::{HostedWindowSpec, show_hosted_window};
use gentle_protocol::primer_library::{
    PrimerLibraryPlacement, ProductPrimerPairReport, ProductPrimerPairRequest,
};

#[derive(Clone, Debug, Default)]
pub(super) struct ProductPrimerPairUi {
    open: bool,
    forward: String,
    reverse: String,
    inspected: Option<(String, u64, u64)>,
    outcome: Option<Result<ProductPrimerPairReport, String>>,
}

impl MainAreaDna {
    pub(super) fn open_product_primer_pair(&mut self) {
        self.product_primer_pair.open = true;
    }

    pub(super) fn render_product_primer_pair(&mut self, ctx: &egui::Context) {
        if !self.product_primer_pair.open {
            return;
        }
        let spec = HostedWindowSpec::new(
            "Check primer pair on product",
            egui::Id::unique(("product_primer_pair", self.panel_scope_key())),
            egui::vec2(630.0, 480.0),
            egui::vec2(325.0, 230.0),
        );
        let target = self.seq_id.as_deref().zip(self.engine.as_ref());
        let state = &mut self.product_primer_pair;
        if let Some((id, instance, revision)) = &state.inspected {
            let current = target.is_some_and(|(current_id, engine)| {
                id == current_id
                    && !engine.try_read().is_ok_and(|engine| {
                        engine.instance_id() != *instance
                            || engine.structural_revision() != *revision
                    })
            });
            if !current {
                state.inspected = None;
                state.outcome = Some(Err("Product changed. Run the check again.".into()));
            }
        }

        let mut open = true;
        show_hosted_window(ctx, &spec, &mut open, |ui| {
            let target_id = target.map(|(id, _)| id);
            ui.label(format!("Product: {}", target_id.unwrap_or("(none loaded)")));
            ui.small("Exact matches on this product only. No global specificity search or experimental validation.");
            let forward_changed = ui
                .horizontal(|ui| {
                    ui.label("Forward (5' to 3')");
                    ui.text_edit_singleline(&mut state.forward).changed()
                })
                .inner;
            let reverse_changed = ui
                .horizontal(|ui| {
                    ui.label("Reverse (5' to 3')");
                    ui.text_edit_singleline(&mut state.reverse).changed()
                })
                .inner;
            if forward_changed || reverse_changed {
                state.inspected = None;
                state.outcome = None;
            }
            if let Some((id, engine)) = target
                && ui
                    .add_enabled(
                        !state.forward.trim().is_empty() && !state.reverse.trim().is_empty(),
                        egui::Button::new("Check exact matches"),
                    )
                    .clicked()
            {
                state.outcome = Some(match engine.try_read() {
                    Ok(engine) => {
                        state.inspected = Some((
                            id.into(),
                            engine.instance_id(),
                            engine.structural_revision(),
                        ));
                        engine
                            .inspect_product_primer_pair(ProductPrimerPairRequest {
                                seq_id: id.into(),
                                forward_sequence_5_to_3: state.forward.clone(),
                                reverse_sequence_5_to_3: state.reverse.clone(),
                            })
                            .map_err(|error| error.message)
                    }
                    Err(_) => Err("Project is busy; try again.".into()),
                });
            }
            ui.separator();
            match &state.outcome {
                Some(Ok(report)) => render_report(ui, report),
                Some(Err(message)) => {
                    ui.label(message);
                }
                None => {}
            }
        });
        state.open = open;
    }
}

fn display_range(start: usize, end: usize, length: usize) -> String {
    if end > length {
        format!("{}..{length}, 1..{} (wrap)", start + 1, end - length)
    } else {
        format!("{}..{end}", start + 1)
    }
}

fn render_sites(ui: &mut egui::Ui, role: &str, sites: &[PrimerLibraryPlacement], length: usize) {
    ui.collapsing(
        format!("{role} primer: {} exact site(s)", sites.len()),
        |ui| {
            egui::ScrollArea::vertical()
                .id_salt(role)
                .max_height(105.0)
                .show_rows(
                    ui,
                    ui.text_style_height(&egui::TextStyle::Monospace),
                    sites.len(),
                    |ui, rows| {
                        for index in rows {
                            let site = &sites[index];
                            ui.monospace(format!(
                                "#{}  {}  extension {}",
                                index + 1,
                                display_range(site.start_0based, site.end_0based_exclusive, length),
                                if site.reverse { "-" } else { "+" },
                            ));
                        }
                    },
                );
        },
    );
}

fn render_report(ui: &mut egui::Ui, report: &ProductPrimerPairReport) {
    let length = report.target.length_bp;
    ui.small(format!(
        "{length} bp, {}. Positions count from 1 on the stored forward strand.",
        if report.target.circular {
            "circular"
        } else {
            "linear"
        },
    ));
    if report.non_acgt_bases != 0 {
        ui.small(format!(
            "{} non-ACGT product bases do not match unambiguous oligos.",
            report.non_acgt_bases,
        ));
    }
    render_sites(ui, "Forward", &report.forward_sites, length);
    render_sites(ui, "Reverse", &report.reverse_sites, length);
    if report.amplicons.is_empty() {
        ui.label("No exact inward-facing pair on this product.");
        return;
    }
    ui.strong(format!(
        "{} expected amplicon(s) on this product",
        report.amplicons.len()
    ));
    egui::ScrollArea::vertical()
        .id_salt("product_primer_amplicons")
        .max_height(145.0)
        .show_rows(
            ui,
            ui.text_style_height(&egui::TextStyle::Monospace),
            report.amplicons.len(),
            |ui, rows| {
                for index in rows {
                    let row = &report.amplicons[index];
                    ui.monospace(format!(
                        "{} bp  {}  (F #{}, R #{})",
                        row.length_bp,
                        display_range(row.start_0based, row.end_0based_exclusive, length),
                        row.forward_site_1based,
                        row.reverse_site_1based,
                    ));
                }
            },
        );
}
