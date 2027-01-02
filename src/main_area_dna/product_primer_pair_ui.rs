//! Read-only product primer check, presenting the shared engine report.

use super::{MainAreaDna, egui};
use crate::egui_compat::{HostedWindowSpec, show_hosted_window};
use crate::engine::{GentleEngine, PrimerDesignReport};
use gentle_protocol::primer_library::{
    PrimerLibraryPlacement, ProductPrimerPairReport, ProductPrimerPairRequest,
};

#[derive(Clone, Debug)]
struct SavedPairHandoff {
    report_id: String,
    rank: usize,
    product: Option<(String, u64)>,
}

#[derive(Clone, Debug, Default)]
pub(super) struct ProductPrimerPairUi {
    open: bool,
    open_in_specialist: bool,
    forward: String,
    reverse: String,
    saved_pair: Option<SavedPairHandoff>,
    inspected: Option<(String, u64, u64)>,
    outcome: Option<Result<ProductPrimerPairReport, String>>,
}

impl ProductPrimerPairUi {
    fn for_saved_pair(report: &PrimerDesignReport, rank: usize) -> Result<Self, String> {
        let mut matches = report.pairs.iter().filter(|pair| pair.rank == rank);
        let Some(pair) = matches.next() else {
            return Err("Select a pair from this saved report.".into());
        };
        if rank == 0 || matches.next().is_some() {
            return Err("The selected rank does not identify one saved pair.".into());
        }
        if pair.forward.sequence.trim().is_empty() || pair.reverse.sequence.trim().is_empty() {
            return Err("The saved pair does not contain both oligo sequences.".into());
        }
        Ok(Self {
            open: true,
            forward: pair.forward.sequence.clone(),
            reverse: pair.reverse.sequence.clone(),
            saved_pair: Some(SavedPairHandoff {
                report_id: report.report_id.clone(),
                rank,
                product: None,
            }),
            ..Self::default()
        })
    }

    fn target_id<'a>(&'a self, map_id: Option<&'a str>) -> Option<&'a str> {
        match &self.saved_pair {
            Some(saved) => saved.product.as_ref().map(|(id, _)| id.as_str()),
            None => map_id,
        }
    }

    fn clear_result(&mut self) {
        self.inspected = None;
        self.outcome = None;
    }

    fn select_product(&mut self, choice: (String, u64)) {
        if let Some(saved) = &mut self.saved_pair
            && saved.product.as_ref() != Some(&choice)
        {
            saved.product = Some(choice);
            self.clear_result();
        }
    }

    fn check(
        &mut self,
        engine: &GentleEngine,
        map_id: Option<&str>,
    ) -> Result<ProductPrimerPairReport, String> {
        self.inspected = None;
        let id = self
            .target_id(map_id)
            .ok_or("Choose a loaded product first.")?;
        if self
            .saved_pair
            .as_ref()
            .and_then(|saved| saved.product.as_ref())
            .is_some_and(|(_, instance)| *instance != engine.instance_id())
        {
            return Err("The project was replaced. Choose a product again.".into());
        }
        let request = ProductPrimerPairRequest {
            seq_id: id.into(),
            forward_sequence_5_to_3: self.forward.clone(),
            reverse_sequence_5_to_3: self.reverse.clone(),
        };
        self.inspected = Some((
            id.into(),
            engine.instance_id(),
            engine.structural_revision(),
        ));
        engine
            .inspect_product_primer_pair(request)
            .map_err(|error| error.message)
    }
}

impl MainAreaDna {
    pub(super) fn open_product_primer_pair(&mut self) {
        if self.product_primer_pair.saved_pair.take().is_some() {
            self.product_primer_pair.clear_result();
        }
        self.product_primer_pair.open = true;
        self.product_primer_pair.open_in_specialist = self.rendering_pcr_specialist;
    }

    pub(super) fn open_product_primer_pair_from_report(
        &mut self,
        report: &PrimerDesignReport,
        rank: usize,
    ) -> Result<(), String> {
        self.product_primer_pair = ProductPrimerPairUi::for_saved_pair(report, rank)?;
        self.product_primer_pair.open_in_specialist = self.rendering_pcr_specialist;
        Ok(())
    }

    pub(super) fn render_product_primer_pair(&mut self, ctx: &egui::Context) {
        if !self.product_primer_pair.open
            || self.product_primer_pair.open_in_specialist != self.rendering_pcr_specialist
        {
            return;
        }
        let spec = HostedWindowSpec::new(
            "Check primer pair on product",
            egui::Id::unique(("product_primer_pair", self.panel_scope_key())),
            egui::vec2(630.0, 480.0),
            egui::vec2(325.0, 230.0),
        );
        let map_id = self.seq_id.as_deref();
        let engine = self.engine.as_ref();
        let state = &mut self.product_primer_pair;
        if let Some((id, instance, revision)) = &state.inspected {
            let current =
                state
                    .target_id(map_id)
                    .zip(engine)
                    .is_some_and(|(current_id, engine)| {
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
            crate::app::help_topics::button(ui, crate::app::help_topics::HelpTopic::ProductPrimerPair);
            ui.small("Exact matches on this product only. No global specificity search or experimental validation.");
            if let Some(saved) = &state.saved_pair {
                ui.label(format!(
                    "Saved primer report: {} | pair #{}",
                    saved.report_id, saved.rank
                ));
                ui.small("Full saved oligos, including any 5' additions. Choose the DNA product to check them on.");
                ui.monospace(format!("Forward (5' to 3'): {}", state.forward));
                ui.monospace(format!("Reverse (5' to 3'): {}", state.reverse));
                let mut chosen = None;
                egui::ComboBox::from_id_salt("saved_pair_product")
                    .selected_text(state.target_id(map_id).unwrap_or("Choose a loaded product"))
                    .show_ui(ui, |ui| {
                        let Some(engine) = engine.and_then(|engine| engine.try_read().ok()) else {
                            ui.label("Project is unavailable; try again.");
                            return;
                        };
                        let instance = engine.instance_id();
                        let mut ids = engine
                            .state()
                            .sequences
                            .iter()
                            .filter_map(|(id, dna)| {
                                (!dna.is_empty() && engine.sequence_kind(id) == Some("dna"))
                                    .then_some(id)
                            })
                            .collect::<Vec<_>>();
                        ids.sort_unstable();
                        for id in ids {
                            if ui
                                .selectable_label(
                                    saved.product.as_ref().is_some_and(
                                        |(selected, selected_instance)| {
                                            selected == id && *selected_instance == instance
                                        },
                                    ),
                                    id,
                                )
                                .clicked()
                            {
                                chosen = Some((id.clone(), instance));
                            }
                        }
                    });
                if let Some(choice) = chosen {
                    state.select_product(choice);
                }
            } else {
                ui.label(format!("Product: {}", map_id.unwrap_or("(none loaded)")));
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
                    state.clear_result();
                }
            }
            if let Some(engine) = engine
                && ui
                    .add_enabled(
                        state.target_id(map_id).is_some()
                            && !state.forward.trim().is_empty()
                            && !state.reverse.trim().is_empty(),
                        egui::Button::new("Check exact matches"),
                    )
                    .clicked()
            {
                state.outcome = Some(match engine.try_read() {
                    Ok(engine) => state.check(&engine, map_id),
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

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{
        dna_sequence::DNAsequence,
        engine::{PrimerDesignPairRecord, PrimerDesignPrimerRecord, ProjectState},
    };

    fn saved_pair(rank: usize, forward: &str, reverse: &str) -> PrimerDesignPairRecord {
        PrimerDesignPairRecord {
            rank,
            forward: PrimerDesignPrimerRecord {
                sequence: forward.into(),
                ..Default::default()
            },
            reverse: PrimerDesignPrimerRecord {
                sequence: reverse.into(),
                ..Default::default()
            },
            ..Default::default()
        }
    }

    #[test]
    fn product_primer_pair_handoff_checks_only_the_explicit_product_and_rank() {
        let report = PrimerDesignReport {
            report_id: "saved".into(),
            template: "template".into(),
            pairs: vec![saved_pair(1, "GGG", "CCC"), saved_pair(4, "ACG", "TAA")],
            ..Default::default()
        };
        let mut project = ProjectState::default();
        project.sequences.insert(
            "template".into(),
            DNAsequence::from_sequence("GGGCCC").unwrap(),
        );
        project.sequences.insert(
            "product".into(),
            DNAsequence::from_sequence("ACGAAATTA").unwrap(),
        );
        let engine = GentleEngine::from_state(project);
        let before = serde_json::to_value(engine.state()).unwrap();

        let mut dialog = ProductPrimerPairUi::for_saved_pair(&report, 4).unwrap();
        assert_eq!((&*dialog.forward, &*dialog.reverse), ("ACG", "TAA"));
        let source = dialog.saved_pair.as_ref().unwrap();
        assert_eq!((source.report_id.as_str(), source.rank), ("saved", 4));
        assert!(dialog.target_id(Some("template")).is_none());
        assert!(
            dialog
                .check(&engine, Some("template"))
                .unwrap_err()
                .contains("Choose")
        );

        dialog.select_product(("product".into(), engine.instance_id()));
        let checked = dialog.check(&engine, Some("template")).unwrap();
        assert_eq!(&checked.target.seq_id, "product");
        assert_eq!(
            (
                &*checked.forward_sequence_5_to_3,
                &*checked.reverse_sequence_5_to_3
            ),
            ("ACG", "TAA")
        );
        assert_eq!(checked.amplicons.len(), 1);
        assert_eq!(checked.amplicons[0].length_bp, 9);
        dialog.outcome = Some(Ok(checked));
        dialog.select_product(("template".into(), engine.instance_id()));
        assert!(dialog.outcome.is_none());
        assert!(dialog.inspected.is_none());

        let replacement = GentleEngine::from_state(engine.state().clone());
        assert!(
            dialog
                .check(&replacement, Some("template"))
                .unwrap_err()
                .contains("replaced")
        );
        assert_eq!(serde_json::to_value(engine.state()).unwrap(), before);
        assert_eq!(engine.undo_available(), 0);
    }

    #[test]
    fn product_primer_pair_handoff_refuses_missing_and_ambiguous_pairs() {
        let mut report = PrimerDesignReport::default();
        report.pairs.push(saved_pair(1, "ACG", "TAA"));
        assert!(ProductPrimerPairUi::for_saved_pair(&report, 2).is_err());
        report.pairs.push(saved_pair(1, "GGG", "CCC"));
        assert!(ProductPrimerPairUi::for_saved_pair(&report, 1).is_err());
        report.pairs.push(saved_pair(2, "ACG", ""));
        assert!(ProductPrimerPairUi::for_saved_pair(&report, 2).is_err());
    }
}
