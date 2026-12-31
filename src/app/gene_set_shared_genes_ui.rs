//! Inspect saved group intersections and drill into the existing single-group heatmap.

use super::{
    Arc, GentleEngine, HeatmapFormat, HeatmapView, Output, ScrollArea, SharedGeneOverview, Ui, egui,
};
use gentle_protocol::gene_heatmap::GeneHeatmapOptions;

#[derive(Clone, Copy, PartialEq, Eq)]
enum Section {
    Genes,
    Repeated,
    Conflicts,
    Pairs,
}

pub(super) struct SharedView {
    report: Arc<SharedGeneOverview>,
    section: Section,
    search: String,
    visible: Vec<usize>,
    selected: Option<usize>,
    column: usize,
}

impl HeatmapView {
    pub(super) fn open_shared(&mut self) {
        let Some(matrix) = self.matrix.clone() else {
            return;
        };
        self.start("Finding shared hits...", move || {
            let overview = GentleEngine::project_shared_genes(&matrix).map_err(|e| e.message)?;
            Ok(Output::Shared(Box::new(SharedView::new(overview))))
        });
    }

    pub(super) fn render_shared(&mut self, ui: &mut Ui) {
        let Some(view) = &mut self.shared else { return };
        let mut back = false;
        let mut export = None;
        let mut open = None;
        ui.add_enabled_ui(self.pending.is_none(), |ui| {
            ui.horizontal_wrapped(|ui| {
                back = ui.button("Back to groups").clicked();
                ui.heading("Shared genes");
                for (title, format) in [
                    ("Copy JSON", HeatmapFormat::Json),
                    ("Copy TSV", HeatmapFormat::Tsv),
                    ("Copy SVG", HeatmapFormat::Svg),
                ] {
                    if ui
                        .button(title)
                        .on_hover_text("Copy the full overview, regardless of the visible filter.")
                        .clicked()
                    {
                        export = Some(format);
                    }
                }
            });
            open = view.show(ui);
        });
        if back {
            self.shared = None;
            self.status.clear();
        } else if let Some(format) = export {
            let report = view.report.clone();
            self.start("Preparing shared genes export...", move || {
                let text = match format {
                    HeatmapFormat::Json => {
                        serde_json::to_string_pretty(&*report).map_err(|e| e.to_string())?
                    }
                    HeatmapFormat::Tsv => {
                        GentleEngine::shared_genes_tsv(&report).map_err(|e| e.message)?
                    }
                    HeatmapFormat::Svg => GentleEngine::shared_genes_svg(&report),
                };
                Ok(Output::Clipboard(text))
            });
        } else if let Some((group, gene)) = open {
            let column = view.column;
            self.open_genes_at(
                group,
                GeneHeatmapOptions {
                    search: gene,
                    ..Default::default()
                },
                Some(column),
            );
        }
    }
}

impl SharedView {
    fn new(report: SharedGeneOverview) -> Self {
        let mut view = Self {
            report: Arc::new(report),
            section: Section::Genes,
            search: String::new(),
            visible: Vec::new(),
            selected: None,
            column: 0,
        };
        view.filter();
        view
    }

    fn filter(&mut self) {
        self.visible.clear();
        let needle = self.search.trim().to_lowercase();
        let matches = |s: &str| needle.is_empty() || s.to_lowercase().contains(&needle);
        if self.section == Section::Pairs {
            for (i, pair) in self.report.pairs.iter().enumerate() {
                if matches(&pair.left)
                    || matches(&pair.right)
                    || matches(&pair.column)
                    || pair.gene_ids.iter().any(|id| matches(id))
                {
                    self.visible.push(i);
                }
            }
        } else {
            for (i, row) in self.report.rows.iter().enumerate() {
                let include = match self.section {
                    Section::Repeated => row.max_hit_groups > 1,
                    Section::Conflicts => row
                        .cells
                        .iter()
                        .any(|cell| cell.recorded_conflict == Some(true)),
                    _ => true,
                };
                if include && matches(&row.gene_id) {
                    self.visible.push(i);
                }
            }
        }
        self.selected = None;
        if let Some(&first) = self.visible.first() {
            self.select(first);
        }
    }

    fn select(&mut self, index: usize) {
        self.selected = Some(index);
        if self.section != Section::Pairs {
            let row = &self.report.rows[index];
            self.column = row
                .cells
                .iter()
                .position(|c| match self.section {
                    Section::Conflicts => c.recorded_conflict == Some(true),
                    _ if row.max_hit_groups == 0 => {
                        c.recorded_conflict == Some(true) && !c.member_groups.is_empty()
                    }
                    _ => c.hit_groups.len() == row.max_hit_groups,
                })
                .unwrap_or(0);
        }
    }

    fn follow_pair(&mut self, index: usize, gene: String) {
        let column = self
            .report
            .columns
            .iter()
            .position(|col| col.input.label == self.report.pairs[index].column);
        self.section = Section::Genes;
        self.search = gene;
        self.filter();
        self.selected = self
            .visible
            .iter()
            .copied()
            .find(|&i| self.report.rows[i].gene_id == self.search);
        self.column = column.unwrap_or(0);
    }

    fn show(&mut self, ui: &mut Ui) -> Option<(String, String)> {
        ui.small("Hits are counted by group within a column. Repeated hits are not independent experiments.");
        if !self.report.limitations.is_empty() {
            let warning = egui::RichText::new(format!(
                "Review limitations ({})",
                self.report.limitations.len()
            ))
            .color(ui.visuals().warn_fg_color);
            ui.collapsing(warning, |ui| {
                for note in &self.report.limitations {
                    ui.label(note);
                }
            });
        }
        let previous = self.section;
        let mut changed = false;
        ui.horizontal_wrapped(|ui| {
            for (choice, title) in [
                (Section::Genes, "Hits and conflicts"),
                (Section::Repeated, "Multiple hit groups"),
                (Section::Conflicts, "Probe conflicts"),
                (Section::Pairs, "Group pairs"),
            ] {
                ui.selectable_value(&mut self.section, choice, title);
            }
            changed = ui
                .add(
                    egui::TextEdit::singleline(&mut self.search)
                        .desired_width(155.0)
                        .hint_text(if self.section == Section::Pairs {
                            "Group, column or gene"
                        } else {
                            "Gene ID"
                        }),
                )
                .changed();
        });
        if previous != self.section || changed {
            self.filter();
        }
        let h = ui.spacing().interact_size.y;
        let pairs = self.section == Section::Pairs;
        ui.small(if pairs {
            format!(
                "{} pairs with shared hits | Column / Groups / Hits",
                self.visible.len()
            )
        } else {
            format!(
                "{} genes | Gene / Most hit groups in one column / Hit columns",
                self.visible.len()
            )
        });
        let mut clicked = None;
        ScrollArea::both()
            .id_salt(("shared_rows", self.section as u8))
            .max_height(190.0)
            .show_rows(ui, h, self.visible.len(), |ui, range| {
                for &i in &self.visible[range] {
                    let label = if pairs {
                        let p = &self.report.pairs[i];
                        format!(
                            "{}  |  {} + {}  |  {}",
                            p.column,
                            p.left,
                            p.right,
                            p.gene_ids.len()
                        )
                    } else {
                        let row = &self.report.rows[i];
                        let warning = if row.cells.iter().any(|c| c.recorded_conflict == Some(true))
                        {
                            "  |  probe conflict"
                        } else {
                            ""
                        };
                        format!(
                            "{}  |  {}  |  {}{warning}",
                            row.gene_id, row.max_hit_groups, row.hit_columns
                        )
                    };
                    if ui
                        .add(
                            egui::Button::selectable(self.selected == Some(i), label)
                                .wrap_mode(egui::TextWrapMode::Extend),
                        )
                        .clicked()
                    {
                        clicked = Some(i);
                    }
                }
            });
        if let Some(i) = clicked {
            self.select(i);
        }
        ui.separator();
        if pairs {
            let i = self.selected?;
            let pair = &self.report.pairs[i];
            ui.strong(format!("{} / {} + {}", pair.column, pair.left, pair.right));
            ui.small("Choose a shared hit to see its other groups.");
            let mut follow = None;
            ScrollArea::both()
                .id_salt(("shared_pair", i))
                .max_height(180.0)
                .show_rows(ui, h, pair.gene_ids.len(), |ui, range| {
                    for id in &pair.gene_ids[range] {
                        if ui.link(id).clicked() {
                            follow = Some(id.clone());
                        }
                    }
                });
            if let Some(id) = follow {
                self.follow_pair(i, id);
            }
            return None;
        }
        self.details(ui)
    }

    fn details(&mut self, ui: &mut Ui) -> Option<(String, String)> {
        let report = &self.report;
        let selected = self.selected.map(|i| &report.rows[i]);
        ui.horizontal_wrapped(|ui| {
            if let Some(row) = selected {
                ui.strong(&row.gene_id);
            }
            egui::ComboBox::from_id_salt("shared_column")
                .selected_text(&report.columns[self.column].input.label)
                .show_ui(ui, |ui| {
                    for (i, c) in report.columns.iter().enumerate() {
                        let mut label = c.input.label.clone();
                        if let Some(row) = selected {
                            let cell = &row.cells[i];
                            label.push_str(&format!(" | {} hits", cell.hit_groups.len()));
                            if cell.recorded_conflict == Some(true) {
                                label.push_str(" | conflict");
                            }
                        }
                        ui.selectable_value(&mut self.column, i, label);
                    }
                });
        });
        let column = &report.columns[self.column];
        let h = ui.spacing().interact_size.y;
        if !column.id_only_groups.is_empty() {
            ui.colored_label(
                ui.visuals().warn_fg_color,
                "ID-only comparison: reference evidence is incomplete.",
            );
        }
        if let Some(limma) = &column.limma {
            ui.small(format!(
                "{} | {:?} | minimum |logFC| {} | maximum adjusted p {}",
                limma.contrast, limma.direction, limma.min_abs_logfc, limma.max_adj_p
            ));
        }
        ui.collapsing("Source and excluded groups", |ui| {
            ui.monospace(&column.input.path);
            ui.monospace(&column.sha256);
            for (label, items) in [
                ("Missing groups", &column.missing_groups),
                ("No counts", &column.uncounted_groups),
                ("ID-only comparison", &column.id_only_groups),
                ("Review required", &column.review_groups),
                (
                    "Conflicts without known group",
                    &column.conflicts_without_group,
                ),
            ] {
                if !items.is_empty() {
                    ui.collapsing(format!("{label} ({})", items.len()), |ui| {
                        ScrollArea::both()
                            .id_salt((label, self.column))
                            .max_height(110.0)
                            .show_rows(ui, h, items.len(), |ui, range| {
                                for item in &items[range] {
                                    ui.label(item);
                                }
                            });
                    });
                }
            }
        });
        let row = selected?;
        let cell = &row.cells[self.column];
        if cell.recorded_conflict == Some(true) {
            ui.colored_label(
                ui.visuals().warn_fg_color,
                "Opposing qualifying probes, not a selected hit.",
            );
            ScrollArea::both()
                .id_salt(("shared_probes", self.column, &row.gene_id))
                .max_height(120.0)
                .show_rows(ui, h, cell.opposing_probes.len(), |ui, range| {
                    for probe in &cell.opposing_probes[range] {
                        ui.monospace(format!(
                            "{}  |  logFC {}  |  adjusted p {}",
                            probe.feature_id,
                            probe.log_fc.map_or_else(|| "?".into(), |v| v.to_string()),
                            probe.adj_p.map_or_else(|| "?".into(), |v| v.to_string())
                        ));
                    }
                });
        } else if cell.recorded_conflict.is_none() {
            ui.small("No saved probe measurements in this column.");
        }
        if cell.member_groups.is_empty() {
            ui.label("No recorded group membership here.");
            return None;
        }
        if !cell.in_background {
            ui.label("Outside the recorded background.");
        }
        ui.small("Known groups (* selected hit). Open a group to inspect this gene and column.");
        let mut open = None;
        ScrollArea::both()
            .max_height(150.0)
            .id_salt(("shared_groups", self.column, &row.gene_id))
            .show_rows(ui, h, cell.member_groups.len(), |ui, range| {
                for name in &cell.member_groups[range] {
                    let marker = if cell.hit_groups.binary_search(name).is_ok() {
                        "* "
                    } else {
                        ""
                    };
                    if ui
                        .add_enabled(
                            column.limma.is_some(),
                            egui::Button::new(format!("{marker}{name}")),
                        )
                        .on_disabled_hover_text("This column has no limma data.")
                        .clicked()
                    {
                        open = Some((name.clone(), row.gene_id.clone()));
                    }
                }
            });
        open
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn g12_inspector_filters_conflicts_and_follows_a_pair_to_its_own_column() {
        let dir = tempfile::tempdir().unwrap();
        let mut request = GentleEngine::synthetic_shared_genes(dir.path());
        request.reports.reverse();
        let shared = GentleEngine::inspect_gene_set_heatmap(&request)
            .unwrap()
            .shared_genes
            .unwrap();
        let mut view = SharedView::new(*shared);
        assert_eq!(view.visible.len(), 4);
        view.section = Section::Repeated;
        view.filter();
        assert_eq!(view.visible, [0]);
        assert_eq!(view.column, 1);
        view.section = Section::Conflicts;
        view.filter();
        assert_eq!(view.visible.len(), 1);
        assert_eq!(view.report.rows[view.selected.unwrap()].gene_id, "C");
        view.section = Section::Pairs;
        view.search = "gamma".into();
        view.filter();
        assert!(view.visible.is_empty() && view.selected.is_none());
        view.search = "beta".into();
        view.filter();
        assert_eq!(view.visible, [0]);
        view.follow_pair(0, "A".into());
        assert!(view.section == Section::Genes);
        assert_eq!(view.selected, Some(0));
        assert_eq!(view.column, 1);
        assert_eq!(view.search, "A");
    }
}
