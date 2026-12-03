//! Window-local options and asynchronous save for circular presentation SVGs.

use super::MainAreaDna;
use crate::{
    app::native_file_picker::{FileSelection, native_file_sheet_available, poll_file_selection},
    render_export::{circular_title_text, presentation_annotation},
};
use eframe::egui;
use gentle_render::plasmid_presentation::{
    self, LABEL_FONT_PX, MAX_LABEL_CHARS, MAX_REGIONS, Region,
};
use std::{fmt, io::Write, path::Path, sync::Mutex, task::Poll};

const PALETTE: [[u8; 3]; MAX_REGIONS] = [
    [0, 121, 112],
    [179, 72, 43],
    [52, 94, 171],
    [130, 77, 146],
    [157, 101, 9],
    [63, 117, 56],
    [160, 62, 103],
    [73, 99, 123],
];

#[derive(Clone, Debug)]
struct Choice {
    source: String,
    selected: bool,
    region: Region,
}

#[derive(Clone, Debug)]
struct Draft {
    title: String,
    filename: String,
    len: usize,
    font_px: u16,
    choices: Vec<Choice>,
    error: Option<String>,
}

struct PendingSave {
    selection: Mutex<FileSelection>,
    svg: String,
}

#[derive(Default)]
pub(super) struct PresentationExportUi {
    draft: Option<Draft>,
    pending: Option<PendingSave>,
}

impl Clone for PresentationExportUi {
    fn clone(&self) -> Self {
        Self {
            draft: self.draft.clone(),
            pending: None,
        }
    }
}

impl fmt::Debug for PresentationExportUi {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        formatter
            .debug_struct("PresentationExportUi")
            .field("draft_open", &self.draft.is_some())
            .field("save_pending", &self.pending.is_some())
            .finish()
    }
}

impl PresentationExportUi {
    pub(super) fn clear_draft(&mut self) {
        self.draft = None;
    }
}

fn write_new_svg(path: &Path, svg: &str) -> std::io::Result<()> {
    let parent = path
        .parent()
        .filter(|dir| !dir.as_os_str().is_empty())
        .unwrap_or(Path::new("."));
    let mut staged = tempfile::NamedTempFile::new_in(parent)?;
    staged.write_all(svg.as_bytes())?;
    staged
        .persist_noclobber(path)
        .map_err(|error| error.error)?;
    Ok(())
}

impl MainAreaDna {
    pub(super) fn open_plasmid_presentation_export(&mut self) {
        if self.plasmid_presentation.pending.is_some() || self.plasmid_presentation.draft.is_some()
        {
            return;
        }
        let selected = self.get_selected_feature_id();
        let selection = self
            .dna_display
            .read()
            .ok()
            .and_then(|display| display.selection());
        let Ok(dna) = self.dna.read() else {
            return;
        };
        if !dna.is_circular() || dna.is_protein_sequence() || dna.is_empty() {
            return;
        }
        let mut choices = Vec::new();
        let mut selected_count = 0;
        if let Some(selection) = selection {
            let spans: Vec<_> = selection
                .parts()
                .into_iter()
                .filter(|&(from, to)| from < to && to <= dna.len())
                .collect();
            if !spans.is_empty() {
                choices.push(Choice {
                    source: "Current DNA selection".into(),
                    selected: false,
                    region: Region {
                        label: "Selection".into(),
                        rgb: PALETTE[0],
                        spans,
                    },
                });
            }
        }
        for (index, feature) in dna.features().iter().enumerate() {
            let Some((label, spans)) = presentation_annotation(feature, dna.len()) else {
                continue;
            };
            let include = selected_count < MAX_REGIONS
                && (selected == Some(index) || self.multi_selected_feature_ids.contains(&index));
            selected_count += usize::from(include);
            let description = if spans.len() == 1 {
                format!("{}..{}", spans[0].0 + 1, spans[0].1)
            } else {
                format!("{} spans", spans.len())
            };
            choices.push(Choice {
                selected: include,
                source: format!("{label} ({}, {description})", feature.kind),
                region: Region {
                    label,
                    rgb: PALETTE[choices.len() % MAX_REGIONS],
                    spans,
                },
            });
        }
        let title = circular_title_text(&dna);
        let filename = format!(
            "{}.presentation.svg",
            Self::sanitize_export_name_component(&title, "plasmid")
        );
        self.plasmid_presentation.draft = Some(Draft {
            title,
            filename,
            len: dna.len(),
            font_px: 30,
            choices,
            error: None,
        });
    }

    pub(super) fn render_plasmid_presentation_export(&mut self, ctx: &egui::Context) {
        if let Some(pending) = &mut self.plasmid_presentation.pending
            && let Poll::Ready(result) =
                poll_file_selection(ctx, pending.selection.get_mut().unwrap())
        {
            let pending = self.plasmid_presentation.pending.take().unwrap();
            match result {
                Ok(Some(path)) => match write_new_svg(&path, &pending.svg) {
                    Ok(()) => {
                        self.op_status =
                            format!("Exported presentation SVG to '{}'", path.display());
                        self.plasmid_presentation.clear_draft();
                    }
                    Err(error) => {
                        let message = if error.kind() == std::io::ErrorKind::AlreadyExists {
                            "That file already exists. Choose a new filename; nothing was overwritten.".into()
                        } else {
                            format!("Could not save presentation SVG: {error}")
                        };
                        self.presentation_export_error(message);
                    }
                },
                Ok(None) => self.op_status = "Presentation export canceled".into(),
                Err(reason) => self.presentation_export_error(reason.into()),
            }
        }

        let id = egui::Id::unique(("plasmid_presentation_svg", self.panel_scope_key()));
        let Some(draft) = &mut self.plasmid_presentation.draft else {
            return;
        };
        let saving = self.plasmid_presentation.pending.is_some();
        let mut open = true;
        let mut export = false;
        let mut close = false;
        egui::Window::new("Circular map presentation SVG")
            .id(id).open(&mut open).default_width(540.0).show(ctx, |ui| {
                ui.label(format!("Select up to {MAX_REGIONS} regions. Styles apply only to this SVG."));
                ui.horizontal(|ui| {
                    ui.label("Map title");
                    ui.add(egui::TextEdit::singleline(&mut draft.title).char_limit(MAX_LABEL_CHARS));
                    ui.label(format!("{} bp", draft.len));
                });
                ui.horizontal(|ui| {
                    ui.label("Region label size");
                    ui.add(egui::DragValue::new(&mut draft.font_px).range(LABEL_FONT_PX).suffix(" px"));
                });
                ui.separator();
                let mut selected_count = draft.choices.iter().filter(|choice| choice.selected).count();
                if draft.choices.is_empty() {
                    ui.label("No exact local annotations. Select a DNA span on the map, then reopen this export.");
                }
                egui::ScrollArea::vertical().max_height(280.0).show(ui, |ui| {
                    for choice in &mut draft.choices {
                        let was_selected = choice.selected;
                        if ui.add_enabled(
                            was_selected || selected_count < MAX_REGIONS,
                            egui::Checkbox::new(&mut choice.selected, &choice.source),
                        ).on_hover_text("Include this region in the SVG").changed() {
                            if choice.selected { selected_count += 1; } else { selected_count -= 1; }
                        }
                        if choice.selected {
                            ui.horizontal(|ui| {
                                ui.color_edit_button_srgb(&mut choice.region.rgb).on_hover_text("Color only this region in the export");
                                ui.add(egui::TextEdit::singleline(&mut choice.region.label).char_limit(MAX_LABEL_CHARS))
                                    .on_hover_text("Export label; the project annotation is not renamed");
                            });
                        }
                    }
                });
                if let Some(error) = &draft.error {
                    ui.label(error);
                }
                ui.separator();
                ui.horizontal(|ui| {
                    export = ui.add_enabled(!saving && selected_count != 0, egui::Button::new("Save SVG..."))
                        .on_hover_text("Export the selected regions to a new SVG file").clicked();
                    close = ui.button("Close").on_hover_text("Close without changing the project").clicked();
                });
            });
        if !open || close {
            self.plasmid_presentation.clear_draft();
        } else if export {
            let regions: Vec<_> = draft
                .choices
                .iter()
                .filter(|row| row.selected)
                .map(|row| row.region.clone())
                .collect();
            match plasmid_presentation::render(
                draft.title.trim(),
                draft.len,
                draft.font_px,
                &regions,
            ) {
                Ok(svg) => {
                    let filename = draft.filename.clone();
                    draft.error = None;
                    let selection: FileSelection = Box::pin(async move {
                        if !native_file_sheet_available() {
                            return Err("Cannot open the save dialog without a native window");
                        }
                        Ok(rfd::AsyncFileDialog::new()
                            .set_file_name(filename)
                            .add_filter("SVG", &["svg"])
                            .save_file()
                            .await
                            .map(|file| file.path().to_path_buf()))
                    });
                    self.plasmid_presentation.pending = Some(PendingSave {
                        selection: Mutex::new(selection),
                        svg,
                    });
                    ctx.request_repaint();
                }
                Err(error) => draft.error = Some(error),
            }
        }
    }

    fn presentation_export_error(&mut self, message: String) {
        if let Some(draft) = &mut self.plasmid_presentation.draft {
            draft.error = Some(message.clone());
        }
        self.op_status = message;
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{dna_display::Selection, dna_sequence::DNAsequence};
    use gb_io::seq::{Feature, Location};

    #[test]
    fn presentation_draft_preserves_annotations_and_only_offers_local_geometry() {
        let mut dna = DNAsequence::from_sequence(&"N".repeat(100)).unwrap();
        dna.set_circular(true);
        dna.set_name("Synthetic plasmid");
        let annotations = [
            Feature {
                kind: "rep_origin".into(),
                location: Location::simple_range(20, 40),
                qualifiers: vec![],
            },
            Feature {
                kind: "misc_feature".into(),
                location: Location::Join(vec![
                    Location::simple_range(95, 100),
                    Location::simple_range(0, 3),
                ]),
                qualifiers: vec![("note".into(), Some("multiple cloning site".into()))],
            },
            Feature {
                kind: "misc_feature".into(),
                location: Location::Join(vec![
                    Location::simple_range(50, 60),
                    Location::simple_range(-5, 2),
                ]),
                qualifiers: vec![],
            },
        ];
        dna.features_mut().extend(annotations.iter().cloned());
        let mut area = MainAreaDna::new(dna, Some("toy".into()), None);
        area.dna_display
            .write()
            .unwrap()
            .select(Selection::new(5, 10, 100));
        area.multi_selected_feature_ids.insert(1);
        area.open_plasmid_presentation_export();
        let draft = area.plasmid_presentation.draft.as_mut().unwrap();
        assert_eq!(draft.choices.len(), 3);
        assert_eq!(draft.title, "Synthetic plasmid");
        assert_eq!(draft.choices[0].region.spans, [(5, 10)]);
        assert_eq!(draft.choices[1].region.label, "ori");
        let mcs = &mut draft.choices[2];
        assert!(mcs.selected);
        assert_eq!(mcs.region.label, "MCS");
        assert_eq!(mcs.region.spans, [(95, 100), (0, 3)]);
        mcs.region.label = "Export-only name".into();
        mcs.region.rgb = [1, 2, 3];
        assert_eq!(
            area.dna.read().unwrap().features().as_slice(),
            &annotations[..]
        );
    }

    #[test]
    fn presentation_svg_save_never_overwrites_a_destination() {
        let test_dir = tempfile::tempdir().unwrap();
        let path = test_dir
            .path()
            .join("with spaces' and Unicode \u{03bc}.svg");
        write_new_svg(&path, "<svg/>").unwrap();
        let error = write_new_svg(&path, "replacement").unwrap_err();
        assert_eq!(error.kind(), std::io::ErrorKind::AlreadyExists);
        assert_eq!(std::fs::read_to_string(path).unwrap(), "<svg/>");
    }
}
