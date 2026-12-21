//! Edit project display sets without writing the enzyme defaults used by analyses.

use super::MainAreaDna;
use crate::engine::{
    Engine, Operation, RestrictionDisplayChoice as Choice, RestrictionDisplayRequest as Request,
    RestrictionDisplaySets as Sets,
};
use eframe::egui;

#[derive(Clone, Debug, Default)]
pub(super) struct SetEditor {
    editing: Option<String>,
    name: String,
    csv: Option<String>,
    transfer: String,
    feedback: Option<Result<String, String>>,
}

impl SetEditor {
    fn render(&mut self, ui: &mut egui::Ui, sets: &Sets, current: &[String]) -> Option<Request> {
        let mut action = None;
        ui.separator();
        ui.strong("Project map filters");
        ui.small("Display only. Analysis defaults stay unchanged.");
        let selected = match &sets.selection {
            Choice::Named { name } => Some(name.as_str()),
            Choice::Inherit | Choice::Custom { .. } => None,
        };
        if ui
            .selectable_label(
                matches!(sets.selection, Choice::Inherit),
                "Inherit analysis defaults",
            )
            .on_hover_text("Use the configured enzyme list again. This does not delete any sets.")
            .clicked()
        {
            action = Some(Request::Reset);
        }
        egui::ScrollArea::vertical()
            .id_salt("enzyme_set_list")
            .max_height(136.0)
            .show(ui, |ui| {
                for set in &sets.sets {
                    ui.horizontal(|ui| {
                        if ui
                            .small_button("Edit")
                            .on_hover_text("Edit, rename or delete this set")
                            .clicked()
                        {
                            self.editing = Some(set.name.clone());
                            self.name.clone_from(&set.name);
                            self.csv = Some(set.enzymes.join(", "));
                            self.feedback = None;
                        }
                        if ui
                            .selectable_label(
                                selected == Some(set.name.as_str()),
                                format!("{} ({})", set.name, set.enzymes.len()),
                            )
                            .on_hover_text(set.enzymes.join(", "))
                            .clicked()
                        {
                            action = Some(Request::Select {
                                name: set.name.clone(),
                            });
                        }
                    });
                }
            });
        if matches!(sets.selection, Choice::Custom { .. }) {
            ui.small("Custom map list active");
        }
        ui.horizontal_wrapped(|ui| {
            if ui
                .small_button("pUC MCS")
                .on_hover_text("Show the pUC set on the map only")
                .clicked()
            {
                action = Some(Request::Custom {
                    enzymes: crate::enzymes::default_preferred_restriction_enzyme_names(),
                });
            }
            if ui
                .small_button("Golden Gate Type IIS")
                .on_hover_text("Show available Type IIS names on the map only")
                .clicked()
            {
                action = Some(Request::Custom {
                    enzymes:
                        crate::enzymes::golden_gate_type_iis_preferred_restriction_enzyme_names(),
                });
            }
            if ui
                .small_button("Clear map list")
                .on_hover_text("Keep saved sets and analysis defaults")
                .clicked()
            {
                action = Some(Request::Custom {
                    enzymes: Vec::new(),
                });
            }
        });
        if ui.button("New from current map list").clicked() {
            self.editing = None;
            self.name.clear();
            self.csv = Some(current.join(", "));
            self.feedback = None;
        }
        if let Some(csv) = &mut self.csv {
            ui.add(
                egui::TextEdit::singleline(&mut self.name)
                    .hint_text("Set name")
                    .char_limit(80),
            );
            ui.label("REBASE names, separated by commas");
            ui.add(egui::TextEdit::singleline(csv).hint_text("EcoRI, BamHI"));
            let enzymes = || csv.split(',').map(|s| s.trim().to_owned()).collect();
            ui.horizontal_wrapped(|ui| {
                if let Some(old) = &self.editing {
                    if ui.button("Save changes").clicked() {
                        action = Some(Request::Edit {
                            name: old.clone(),
                            rename: Some(self.name.clone()),
                            enzymes: Some(enzymes()),
                        });
                    }
                    if ui
                        .button("Delete set")
                        .on_hover_text(format!("Delete '{}'. Undo restores the set.", old))
                        .clicked()
                    {
                        action = Some(Request::Delete { name: old.clone() });
                    }
                } else if ui.button("Save new set").clicked() {
                    action = Some(Request::Create {
                        name: self.name.clone(),
                        enzymes: enzymes(),
                    });
                }
                if ui
                    .button("Use without saving a set")
                    .on_hover_text("Use a custom map list instead of a named set")
                    .clicked()
                {
                    action = Some(Request::Custom { enzymes: enzymes() });
                }
            });
            if ui.small_button("Cancel edit").clicked() {
                self.csv = None;
                self.feedback = None;
            }
        }
        ui.collapsing("Share sets as JSON", |ui| {
            if ui
                .button("Copy all sets")
                .on_hover_text("Copy only named sets, not your map selection or analysis settings")
                .clicked()
            {
                self.feedback = Some(
                    serde_json::to_string_pretty(&sets.library())
                        .map(|text| {
                            ui.ctx().copy_text(text);
                            "Copied library JSON".to_owned()
                        })
                        .map_err(|error| error.to_string()),
                );
            }
            ui.add(
                egui::TextEdit::multiline(&mut self.transfer)
                    .desired_rows(3)
                    .hint_text("Paste library JSON"),
            );
            if ui
                .button("Import sets")
                .on_hover_text("Add all entries or none. Names must not already exist.")
                .clicked()
            {
                match serde_json::from_str(&self.transfer) {
                    Ok(library) => action = Some(Request::Merge { library }),
                    Err(error) => self.feedback = Some(Err(error.to_string())),
                }
            }
        });
        if let Some(feedback) = &self.feedback {
            match feedback {
                Ok(text) => ui.small(text),
                Err(error) => ui.colored_label(ui.visuals().error_fg_color, error),
            };
        }
        action
    }
}

impl MainAreaDna {
    pub(super) fn restriction_display_menu(&mut self, ui: &mut egui::Ui, current: &[String]) {
        let Some(engine) = self.engine.clone() else {
            return;
        };
        let Ok(guard) = engine.try_read() else {
            ui.small("Project busy");
            return;
        };
        let sets = guard.state().display.restriction_display_sets.clone();
        drop(guard);
        let Some(request) = self.restriction_set_editor.render(ui, &sets, current) else {
            return;
        };
        let reset_form = matches!(
            request,
            Request::Create { .. } | Request::Edit { .. } | Request::Delete { .. }
        );
        let merged = matches!(request, Request::Merge { .. });
        let result = engine
            .try_write()
            .map_err(|_| "Project busy. Try again.".to_string())
            .and_then(|mut engine| {
                engine
                    .apply(Operation::RestrictionDisplaySets {
                        request: Box::new(request),
                    })
                    .map_err(|e| e.message)
            });
        self.restriction_set_editor.feedback = Some(result.map(|_| {
            if reset_form {
                self.restriction_set_editor.csv = None;
            }
            if merged {
                self.restriction_set_editor.transfer.clear();
            }
            self.sync_from_engine_display();
            "Map settings updated".to_owned()
        }));
    }
}
