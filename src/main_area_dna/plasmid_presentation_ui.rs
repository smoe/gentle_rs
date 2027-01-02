//! Window-local SVG/PNG options and asynchronous save for circular presentation maps.

use super::MainAreaDna;
use crate::{
    app::native_file_picker::{FileSelection, native_file_sheet_available, poll_file_selection},
    dna_display::Selection,
    dna_sequence::DNAsequence,
    engine::DisplaySettings,
    render_export::{circular_title_text, presentation_annotation, presentation_restriction_sites},
    restriction_enzyme::{RestrictionEnzyme, restriction_enzyme_catalog},
};
use eframe::egui;
use gentle_protocol::{
    PlasmidRestrictionSelection, PlasmidRestrictionStyle, RestrictionEnzymeDisplayMode,
};
use gentle_render::plasmid_presentation::{
    self, Background, Comparison, LABEL_FONT_PX, MAX_COMPARISON_MAPS, MAX_LABEL_CHARS, MAX_REGIONS,
    Map, REGION_PALETTE, Region, RestrictionLayer,
};
use std::{
    collections::HashMap,
    fmt,
    io::Write,
    path::{Path, PathBuf},
    sync::{Arc, Mutex, mpsc},
    task::Poll,
};

#[derive(Clone, Debug)]
struct Choice {
    source: String,
    selected: bool,
    region: Region,
}

#[derive(Clone, Debug)]
struct MapDraft {
    seq_id: Option<String>,
    title: String,
    len: usize,
    dna: Arc<DNAsequence>,
    show_position_one: bool,
    show_restrictions: bool,
    restriction_mode: RestrictionEnzymeDisplayMode,
    use_named_enzymes: bool,
    enzyme_names: String,
    restriction_font_px: u16,
    preferred_enzymes: Vec<String>,
    choices: Vec<Choice>,
}

#[derive(Clone, Debug)]
struct Draft {
    file_stem: String,
    font_px: u16,
    transparent_background: bool,
    maps: Vec<MapDraft>,
    active_map: usize,
    available_maps: Vec<String>,
    error: Option<String>,
}

#[derive(Clone, Copy)]
enum Format {
    Svg,
    Png,
}

impl Format {
    fn extension(self) -> &'static str {
        match self {
            Self::Svg => "svg",
            Self::Png => "png",
        }
    }

    fn label(self) -> &'static str {
        match self {
            Self::Svg => "SVG",
            Self::Png => "PNG",
        }
    }
}

enum ExportContent {
    Single { svg: String, has_cuts: bool },
    Comparison(Comparison, Vec<String>),
}

struct Export {
    content: ExportContent,
    format: Format,
    background: Background,
}

struct PendingSave {
    selection: Mutex<FileSelection>,
    export: Export,
}

type Publication = Mutex<mpsc::Receiver<Result<PathBuf, String>>>;

#[derive(Default)]
pub(super) struct PresentationExportUi {
    draft: Option<Draft>,
    pending: Option<PendingSave>,
    publication: Option<Publication>,
}

impl Clone for PresentationExportUi {
    fn clone(&self) -> Self {
        Self {
            draft: self.draft.clone(),
            pending: None,
            publication: None,
        }
    }
}

impl fmt::Debug for PresentationExportUi {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        formatter
            .debug_struct("PresentationExportUi")
            .field("draft_open", &self.draft.is_some())
            .field("save_pending", &self.pending.is_some())
            .field("publishing", &self.publication.is_some())
            .finish()
    }
}

impl PresentationExportUi {
    pub(super) fn clear_draft(&mut self) {
        self.draft = None;
    }
}

fn write_new_file(path: &Path, bytes: &[u8]) -> std::io::Result<()> {
    let parent = path
        .parent()
        .filter(|dir| !dir.as_os_str().is_empty())
        .unwrap_or(Path::new("."));
    let mut staged = tempfile::NamedTempFile::new_in(parent)?;
    staged.write_all(bytes)?;
    staged
        .persist_noclobber(path)
        .map_err(|error| error.error)?;
    Ok(())
}

fn export_bytes(
    svg: String,
    format: Format,
    scale: f32,
    crop: Option<Background>,
    allow_native_scale: bool,
) -> Result<Vec<u8>, String> {
    use crate::svg_png::{crop_presentation_card, render_presentation_png};

    if matches!(format, Format::Svg) {
        return Ok(svg.into_bytes());
    }
    let png = render_presentation_png(&svg, scale, allow_native_scale)?;
    match crop {
        Some(background) => crop_presentation_card(&png.bytes, 24, background),
        None => Ok(png.bytes),
    }
}

fn write_comparison(
    folder: &Path,
    comparison: Comparison,
    names: &[String],
    format: Format,
    background: Background,
) -> Result<PathBuf, String> {
    if comparison.cards.len() != names.len() {
        return Err("The comparison does not have a name for every map".into());
    }
    let output = tempfile::Builder::new()
        .prefix("plasmid-comparison-")
        .tempdir_in(folder)
        .map_err(|error| error.to_string())?;
    let extension = format.extension();
    for (index, (svg, name)) in comparison.cards.into_iter().zip(names).enumerate() {
        let card = export_bytes(svg, format, 2.0, Some(background), false)?;
        std::fs::write(
            output
                .path()
                .join(format!("{:02}-{name}.{extension}", index + 1)),
            card,
        )
        .map_err(|error| error.to_string())?;
    }
    let slide = export_bytes(comparison.slide, format, 1.0, None, false)?;
    std::fs::write(
        output.path().join(format!("comparison-16x9.{extension}")),
        slide,
    )
    .map_err(|error| error.to_string())?;
    Ok(output.keep())
}

impl Export {
    fn write_to(self, path: PathBuf) -> Result<PathBuf, String> {
        match self.content {
            ExportContent::Single { svg, has_cuts } => {
                let bytes = export_bytes(svg, self.format, 2.0, None, has_cuts)?;
                write_new_file(&path, &bytes).map_err(|error| {
                    if error.kind() == std::io::ErrorKind::AlreadyExists {
                        "That file already exists. Choose a new filename; nothing was overwritten."
                            .into()
                    } else {
                        format!(
                            "Could not save presentation {}: {error}",
                            self.format.label()
                        )
                    }
                })?;
                Ok(path)
            }
            ExportContent::Comparison(comparison, names) => {
                write_comparison(&path, comparison, &names, self.format, self.background)
            }
        }
    }
}

fn can_present(dna: &DNAsequence) -> bool {
    dna.is_circular() && !dna.is_protein_sequence() && !dna.is_empty()
}

impl MapDraft {
    fn new(
        dna: &DNAsequence,
        seq_id: Option<String>,
        selection: Option<Selection>,
        preselect: impl Fn(usize) -> bool,
    ) -> Self {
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
                        rgb: REGION_PALETTE[0],
                        spans,
                    },
                });
            }
        }
        for (index, feature) in dna.features().iter().enumerate() {
            let Some((label, spans)) = presentation_annotation(feature, dna.len()) else {
                continue;
            };
            let include = selected_count < MAX_REGIONS && preselect(index);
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
                    rgb: REGION_PALETTE[choices.len() % MAX_REGIONS],
                    spans,
                },
            });
        }
        Self {
            seq_id,
            title: circular_title_text(dna),
            len: dna.len(),
            dna: Arc::new(dna.clone()),
            show_position_one: false,
            show_restrictions: false,
            restriction_mode: RestrictionEnzymeDisplayMode::default(),
            use_named_enzymes: false,
            enzyme_names: String::new(),
            restriction_font_px: PlasmidRestrictionStyle::default_label_font_px(),
            preferred_enzymes: DisplaySettings::default_preferred_restriction_enzymes(),
            choices,
        }
    }

    fn restriction_selection(&self) -> PlasmidRestrictionSelection {
        if self.use_named_enzymes {
            PlasmidRestrictionSelection::Explicit {
                enzymes: self.enzyme_names
                    .split(|c: char| c == ',' || c.is_whitespace())
                    .filter(|name| !name.is_empty())
                    .map(str::to_owned)
                    .collect(),
            }
        } else {
            PlasmidRestrictionSelection::Mode(self.restriction_mode)
        }
    }
}

fn render_restriction_options(ui: &mut egui::Ui, map: &mut MapDraft) {
    ui.checkbox(&mut map.show_restrictions, "Show restriction sites")
        .on_hover_text("Include cut positions for this whole map without changing the project's display");
    if !map.show_restrictions {
        return;
    }
    ui.horizontal_wrapped(|ui| {
        ui.checkbox(&mut map.use_named_enzymes, "Choose enzymes by name");
        if map.use_named_enzymes {
            ui.add(egui::TextEdit::singleline(&mut map.enzyme_names)
                .hint_text("HinfI, EcoRI, HindIII"))
                .on_hover_text("Separate enzyme names with commas or spaces. All cuts of each enzyme are shown.");
        } else {
            egui::ComboBox::from_id_salt(("presentation_restriction_mode", &map.seq_id))
                .selected_text(map.restriction_mode.label())
                .show_ui(ui, |ui| {
                    use RestrictionEnzymeDisplayMode::*;
                    for mode in [PreferredOnly, PreferredAndUnique, UniqueOnly, AllInView] {
                        ui.selectable_value(&mut map.restriction_mode, mode, mode.label());
                    }
                });
        }
        ui.label("Cut label size");
        ui.add(egui::DragValue::new(&mut map.restriction_font_px).range(LABEL_FONT_PX).suffix(" px"));
    });
    ui.small("Positions count bases on the reference strand before the cut. Dense maps use a legend.");
}

fn render_region_choices(ui: &mut egui::Ui, map: &mut MapDraft) {
    let mut selected = map.choices.iter().filter(|choice| choice.selected).count();
    if map.choices.is_empty() {
        ui.label("No exact local annotations or selected DNA span are available for this map.");
    }
    egui::ScrollArea::vertical()
        .id_salt(&map.seq_id)
        .max_height(280.0)
        .show(ui, |ui| {
            for choice in &mut map.choices {
                let was_selected = choice.selected;
                if ui
                    .add_enabled(
                        was_selected || selected < MAX_REGIONS,
                        egui::Checkbox::new(&mut choice.selected, &choice.source),
                    )
                    .on_hover_text("Include this region in the export")
                    .changed()
                {
                    if choice.selected {
                        selected += 1;
                    } else {
                        selected -= 1;
                    }
                }
                if choice.selected {
                    ui.horizontal(|ui| {
                        ui.color_edit_button_srgb(&mut choice.region.rgb)
                            .on_hover_text("Color only this region in the export");
                        ui.add(
                            egui::TextEdit::singleline(&mut choice.region.label)
                                .char_limit(MAX_LABEL_CHARS),
                        )
                        .on_hover_text("Export label; the project annotation is not renamed");
                    });
                }
            }
        });
}

impl MainAreaDna {
    pub(super) fn open_plasmid_presentation_export(&mut self) {
        if self.plasmid_presentation.pending.is_some()
            || self.plasmid_presentation.publication.is_some()
            || self.plasmid_presentation.draft.is_some()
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
        if !can_present(&dna) {
            return;
        }
        let mut base = MapDraft::new(&dna, self.seq_id.clone(), selection, |index| {
            selected == Some(index) || self.multi_selected_feature_ids.contains(&index)
        });
        if let Ok(display) = self.dna_display.read() {
            base.restriction_mode = display.restriction_enzyme_display_mode();
            base.preferred_enzymes = display.preferred_restriction_enzymes().to_vec();
        }
        let mut available_maps = self
            .engine
            .as_ref()
            .and_then(|engine| engine.try_read().ok())
            .map(|engine| {
                engine
                    .state()
                    .sequences
                    .iter()
                    .filter(|(id, dna)| self.seq_id.as_ref() != Some(*id) && can_present(dna))
                    .map(|(id, _)| id.clone())
                    .collect::<Vec<_>>()
            })
            .unwrap_or_default();
        available_maps.sort();
        let file_stem = format!(
            "{}.presentation",
            Self::sanitize_export_name_component(&base.title, "plasmid")
        );
        self.plasmid_presentation.draft = Some(Draft {
            file_stem,
            font_px: gentle_protocol::PlasmidFigureStyle::default().label_font_px,
            transparent_background: false,
            maps: vec![base],
            active_map: 0,
            available_maps,
            error: None,
        });
    }

    pub(super) fn render_plasmid_presentation_export(&mut self, ctx: &egui::Context) {
        self.poll_presentation_save(ctx);
        let id = egui::Id::unique(("plasmid_presentation_svg", self.panel_scope_key()));
        let saving = self.plasmid_presentation.pending.is_some()
            || self.plasmid_presentation.publication.is_some();
        let Some(draft) = &mut self.plasmid_presentation.draft else {
            return;
        };
        let comparing = draft.maps.len() > 1;
        let mut open = true;
        let mut export = None;
        let mut close = false;
        let mut add = None;
        let mut remove = false;
        crate::egui_compat::show_hosted_window(
            ctx,
            &crate::egui_compat::HostedWindowSpec::new(
                "Circular map presentation export",
                id,
                egui::vec2(540.0, 480.0),
                egui::vec2(240.0, 160.0),
            )
            .collapsible(true),
            &mut open,
            |ui| {
                crate::app::help_topics::button(ui, crate::app::help_topics::HelpTopic::PresentationExport);
                ui.horizontal_wrapped(|ui| {
                    for (index, map) in draft.maps.iter().enumerate() {
                        if ui.selectable_label(index == draft.active_map, &map.title)
                            .on_hover_text("Edit only this map's export options").clicked()
                        {
                            draft.active_map = index;
                        }
                    }
                    if draft.maps.len() < MAX_COMPARISON_MAPS && !draft.available_maps.is_empty() {
                        ui.menu_button("Add comparison map", |ui| {
                            for seq_id in &draft.available_maps {
                                if !draft.maps.iter().any(|map| map.seq_id.as_ref() == Some(seq_id))
                                    && ui.button(seq_id).on_hover_text("Add this circular project sequence to the comparison").clicked()
                                {
                                    add = Some(seq_id.clone());
                                    ui.close();
                                }
                            }
                        }).response.on_hover_text("Compare up to three circular project sequences at the same scale");
                    }
                    if draft.active_map != 0 {
                        remove = ui.small_button("Remove map").on_hover_text("Remove this map from the export only").clicked();
                    }
                });
                ui.label(format!("Select up to {MAX_REGIONS} regions per map. Changes apply only to this export."));
                ui.horizontal(|ui| {
                    ui.label("Region label size");
                    ui.add(egui::DragValue::new(&mut draft.font_px).range(LABEL_FONT_PX).suffix(" px"));
                });
                ui.checkbox(&mut draft.transparent_background, Self::tr("sequence.presentation_transparent_background"))
                    .on_hover_text("Leave the canvas clear in both formats so the slide background shows through");
                let map = &mut draft.maps[draft.active_map];
                ui.horizontal(|ui| {
                    ui.label("Map title");
                    ui.add(egui::TextEdit::singleline(&mut map.title).char_limit(MAX_LABEL_CHARS));
                    ui.label(format!("{} bp", map.len));
                });
                ui.checkbox(&mut map.show_position_one, "Mark position 1")
                    .on_hover_text("Show the stored sequence's first coordinate at 12 o'clock, not the replication origin");
                render_restriction_options(ui, map);
                ui.separator();
                render_region_choices(ui, map);
                if let Some(error) = &draft.error { ui.label(error); }
                ui.separator();
                let ready = draft.maps.iter().all(|map| map.choices.iter().any(|choice| choice.selected));
                if comparing && !ready { ui.small("Select at least one region on every map."); }
                ui.horizontal_wrapped(|ui| {
                    for format in [Format::Svg, Format::Png] {
                        let label = if comparing { format!("Save comparison {}s...", format.label()) }
                            else { format!("Save {}...", format.label()) };
                        let help = if comparing { "Save same-scale individual maps and the 16:9 slide to a new folder" }
                            else { "Save the selected regions as a new presentation file" };
                        if ui.add_enabled(!saving && ready, egui::Button::new(label)).on_hover_text(help).clicked() {
                            export = Some(format);
                        }
                    }
                    close = ui.button("Close").on_hover_text("Close without changing the project").clicked();
                });
            },
        );
        if !open || close {
            self.plasmid_presentation.clear_draft();
        } else if remove {
            draft.maps.remove(draft.active_map);
            draft.active_map = 0;
            draft.error = None;
        } else if let Some(seq_id) = add {
            let added = self
                .engine
                .as_ref()
                .and_then(|engine| engine.try_read().ok())
                .and_then(|engine| {
                    let dna = engine
                        .state()
                        .sequences
                        .get(&seq_id)
                        .filter(|dna| can_present(dna))?;
                    let mut map = MapDraft::new(dna, Some(seq_id), None, |_| false);
                    map.restriction_mode = engine.state().display.restriction_enzyme_display_mode;
                    map.preferred_enzymes = engine.state().display.map_restriction_enzymes().to_vec();
                    Some(map)
                });
            if let Some(map) = added {
                draft.active_map = draft.maps.len();
                draft.maps.push(map);
                draft.error = None;
            } else {
                draft.error = Some(
                    "The project is busy or this circular sequence is no longer available".into(),
                );
            }
        } else if let Some(format) = export {
            let catalog = if draft.maps.iter().any(|map| map.show_restrictions) {
                let sequences = draft.maps.iter().map(|map| map.dna.as_ref());
                if let Some(engine) = &self.engine {
                    let Ok(engine) = engine.try_read() else {
                        draft.error = Some("The project is busy. Try exporting again.".into());
                        return;
                    };
                    restriction_enzyme_catalog(engine.state().sequences.values().chain(sequences))
                } else {
                    restriction_enzyme_catalog(sequences)
                }
            } else {
                HashMap::new()
            };
            match Self::render_plasmid_export(draft, format, &catalog) {
                Ok(export) => {
                    let filename = format!("{}.{}", draft.file_stem, format.extension());
                    let comparison = matches!(&export.content, ExportContent::Comparison(..));
                    draft.error = None;
                    let selection: FileSelection = Box::pin(async move {
                        if !native_file_sheet_available() {
                            return Err("Cannot open the save dialog without a native window");
                        }
                        let dialog = rfd::AsyncFileDialog::new();
                        let selected = if comparison {
                            dialog.pick_folder().await
                        } else {
                            dialog
                                .set_file_name(filename)
                                .add_filter(format.label(), &[format.extension()])
                                .save_file()
                                .await
                        };
                        Ok(selected.map(|file| file.path().to_path_buf()))
                    });
                    self.plasmid_presentation.pending = Some(PendingSave {
                        selection: Mutex::new(selection),
                        export,
                    });
                    ctx.request_repaint();
                }
                Err(error) => draft.error = Some(error),
            }
        }
    }

    fn render_plasmid_export(
        draft: &Draft,
        format: Format,
        catalog: &HashMap<String, RestrictionEnzyme>,
    ) -> Result<Export, String> {
        let regions: Vec<Vec<_>> = draft
            .maps
            .iter()
            .map(|map| {
                map.choices
                    .iter()
                    .filter(|row| row.selected)
                    .map(|row| row.region.clone())
                    .collect()
            })
            .collect();
        let requests: Vec<_> = draft
            .maps
            .iter()
            .zip(&regions)
            .map(|(map, regions)| Map {
                title: map.title.trim(),
                len: map.len,
                regions,
                show_position_one: map.show_position_one,
            })
            .collect();
        let background = if draft.transparent_background {
            Background::Transparent
        } else {
            Background::White
        };
        let sites = draft.maps.iter().map(|map| {
            map.show_restrictions.then(|| presentation_restriction_sites(
                &map.dna, catalog, &map.preferred_enzymes, &map.restriction_selection(),
            ).map_err(|error| format!("{}: {error}", map.title))).transpose()
        }).collect::<Result<Vec<_>, _>>()?;
        let layers = sites.iter().zip(&draft.maps).map(|(sites, map)| {
            sites.as_deref().map(|sites| RestrictionLayer { sites, label_font_px: map.restriction_font_px })
        }).collect::<Vec<_>>();
        let content = if requests.len() == 1 {
            ExportContent::Single {
                svg: plasmid_presentation::render_single_with_restrictions(
                    &requests[0], draft.font_px, background, layers[0],
                )?,
                has_cuts: layers[0].is_some_and(|layer| !layer.sites.is_empty()),
            }
        } else {
            let comparison = plasmid_presentation::render_comparison_with_restrictions(
                &requests, draft.font_px, background, &layers,
            )?;
            let names = requests
                .iter()
                .map(|map| Self::sanitize_export_name_component(map.title, "plasmid"))
                .collect();
            ExportContent::Comparison(comparison, names)
        };
        Ok(Export {
            content,
            format,
            background,
        })
    }

    fn poll_presentation_save(&mut self, ctx: &egui::Context) {
        let published = self
            .plasmid_presentation
            .publication
            .as_mut()
            .and_then(|receiver| match receiver.get_mut().unwrap().try_recv() {
                Ok(result) => Some(result),
                Err(mpsc::TryRecvError::Empty) => None,
                Err(mpsc::TryRecvError::Disconnected) => {
                    Some(Err("Presentation export stopped before completion".into()))
                }
            });
        if let Some(result) = published {
            self.plasmid_presentation.publication = None;
            match result {
                Ok(path) => {
                    self.op_status = format!("Exported presentation to '{}'", path.display());
                    self.plasmid_presentation.clear_draft();
                }
                Err(reason) => self.presentation_export_error(reason),
            }
        }
        if let Some(pending) = &mut self.plasmid_presentation.pending
            && let Poll::Ready(result) =
                poll_file_selection(ctx, pending.selection.get_mut().unwrap())
        {
            let pending = self.plasmid_presentation.pending.take().unwrap();
            match result {
                Ok(Some(path)) => {
                    let (tx, rx) = mpsc::channel();
                    let viewport = ctx.viewport_id();
                    let ctx = ctx.clone();
                    std::thread::spawn(move || {
                        let _ = tx.send(pending.export.write_to(path));
                        ctx.request_repaint_of(viewport);
                    });
                    self.plasmid_presentation.publication = Some(Mutex::new(rx));
                    self.op_status = "Saving the presentation".into();
                }
                Ok(None) => self.op_status = "Presentation export canceled".into(),
                Err(reason) => self.presentation_export_error(reason.into()),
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
        assert!(!draft.transparent_background);
        let draft = &mut draft.maps[0];
        assert_eq!(draft.choices.len(), 3);
        assert_eq!(draft.title, "Synthetic plasmid");
        assert!(!draft.show_position_one);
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
    fn plasmid_presentation_dialog_shows_named_sites_only_when_enabled() {
        let mut dna = DNAsequence::from_sequence("GAATTCAACCCGGGGAATTCTTGCG").unwrap();
        dna.set_circular(true);
        dna.set_name("Toy circle");
        dna.features_mut().push(Feature {
            kind: "misc_feature".into(),
            location: Location::simple_range(7, 13),
            qualifiers: vec![("label".into(), Some("Toy region".into()))],
        });
        let mut draft = Draft {
            file_stem: "toy".into(),
            font_px: 30,
            transparent_background: true,
            maps: vec![MapDraft::new(&dna, Some("toy".into()), None, |_| true)],
            active_map: 0,
            available_maps: vec![],
            error: None,
        };
        let catalog = restriction_enzyme_catalog([&dna]);
        let render = |draft: &Draft| {
            let export = MainAreaDna::render_plasmid_export(draft, Format::Svg, &catalog).unwrap();
            let ExportContent::Single { svg, .. } = export.content else { panic!("expected one map") };
            svg
        };
        draft.maps[0].use_named_enzymes = true;
        draft.maps[0].enzyme_names = " EcoRI, ecori ".into();
        assert!(!render(&draft).contains("data-cut-after-base"));
        draft.maps[0].show_restrictions = true;
        draft.maps[0].restriction_font_px = 40;
        let svg = render(&draft);
        assert_eq!(svg.matches("data-cut-after-base").count(), 2);
        assert!(svg.contains("font-size=\"40\""));
        assert!(svg.contains("Toy region"));
        assert!(!svg.contains("fill=\"#ffffff\""));
    }

    #[test]
    fn presentation_svg_save_never_overwrites_a_destination() {
        let test_dir = tempfile::tempdir().unwrap();
        let path = test_dir
            .path()
            .join("with spaces' and Unicode \u{03bc}.svg");
        write_new_file(&path, b"<svg/>").unwrap();
        let error = write_new_file(&path, b"replacement").unwrap_err();
        assert_eq!(error.kind(), std::io::ErrorKind::AlreadyExists);
        assert_eq!(std::fs::read_to_string(path).unwrap(), "<svg/>");
    }
}
