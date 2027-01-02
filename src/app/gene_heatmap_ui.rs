//! Inspect saved probe measurements without leaving the selected G7 group.

use super::{
    Arc, GentleEngine, HeatmapFormat, HeatmapView, Output, RichText, ScrollArea, Ui, color, egui,
};
use crate::engine::gene_probe_navigation::expression::ExpressionTracks;
use crate::main_area_dna::expression_tracks::ExpressionPick;
use gentle_protocol::gene_heatmap::*;
use std::collections::BTreeSet;
use std::sync::RwLock;

#[path = "gene_probe_annotation_ui.rs"]
mod annotation;
#[path = "gene_probe_navigation_ui.rs"]
mod navigation;

type Line = (usize, Option<usize>);

pub(super) struct GeneView {
    report: Arc<GeneHeatmapReport>,
    draft: GeneHeatmapOptions,
    expanded: BTreeSet<usize>,
    lines: Vec<Line>,
    selection: Option<(Line, usize)>,
    scroll_to_selection: bool,
    audit_column: usize,
    probe_audit: annotation::AuditPanel,
    locator: navigation::Locator,
}

impl HeatmapView {
    pub(in crate::app::gene_set_ui) fn select_expression_probe(&mut self, pick: &ExpressionPick) {
        if self.pending.is_some() {
            self.status = "Heatmap busy. Click the probe again after completion.".into();
            return;
        }
        if self
            .genes
            .as_mut()
            .is_some_and(|view| view.select_expression_probe(pick))
        {
            self.transcripts = None;
            self.status.clear();
        } else {
            self.status = "The original heatmap is no longer active or has unapplied settings. Locate the probe again.".into();
        }
    }

    pub(super) fn open_genes(&mut self, group: String, options: GeneHeatmapOptions) {
        self.open_genes_at(group, options, None);
    }

    pub(super) fn open_genes_at(
        &mut self,
        group: String,
        options: GeneHeatmapOptions,
        focus_column: Option<usize>,
    ) {
        let Some(matrix) = self.matrix.clone() else {
            return;
        };
        self.start("Reading saved gene measurements...", move || {
            let report = GentleEngine::project_gene_heatmap(&matrix, &group, &options)
                .map_err(|e| e.message)?;
            let mut view = GeneView::new(report);
            if let Some(column) = focus_column {
                // The normal filter also matches probe IDs and substrings.
                let row = view
                    .report
                    .rows
                    .iter()
                    .position(|r| r.gene_id == options.search)
                    .filter(|_| column < view.report.columns.len())
                    .ok_or("Selected gene or column not found in the group")?;
                view.selection = Some(((row, None), column));
                view.audit_column = column;
            }
            Ok(Output::Genes(Box::new(view)))
        });
    }

    pub(super) fn render_genes(&mut self, ui: &mut Ui, engine: &Arc<RwLock<GentleEngine>>) {
        let Some(view) = self.genes.as_mut() else {
            return;
        };
        let mut back = false;
        let mut apply = false;
        let mut export = None;
        let back_label = if self.shared.is_some() {
            "Back to shared genes"
        } else {
            "Back to groups"
        };
        ui.add_enabled_ui(self.pending.is_none(), |ui| {
            ui.horizontal_wrapped(|ui| {
                back = ui.button(back_label).clicked();
                ui.heading(&view.report.group);
                ui.label(format!(
                    "{} of {} genes",
                    view.report.rows.len(),
                    view.report.unfiltered_gene_count
                ));
            });
            controls(ui, &mut view.draft);
            ui.horizontal_wrapped(|ui| {
                let changed = view.report.options != view.draft;
                apply = ui
                    .add_enabled(changed, egui::Button::new("Apply view"))
                    .clicked();
                if changed {
                    ui.small("Showing previous settings until applied.");
                } else {
                    for (label, format) in [
                        ("Copy SVG", HeatmapFormat::Svg),
                        ("Copy TSV", HeatmapFormat::Tsv),
                        ("Copy JSON", HeatmapFormat::Json),
                    ] {
                        if ui.button(label).clicked() {
                            export = Some(format);
                        }
                    }
                }
            });
        });
        if apply || export.is_some() || self.pending.is_some() || view.draft != view.report.options {
            view.probe_audit.clear_navigation();
        }
        if back {
            self.genes = None;
            self.status.clear();
        } else if apply {
            let group = view.report.group.clone();
            let options = view.draft.clone();
            self.open_genes(group, options);
        } else if let Some(format) = export {
            let report = view.report.clone();
            self.start("Preparing gene heatmap export...", move || {
                let text = match format {
                    HeatmapFormat::Json => {
                        serde_json::to_string_pretty(report.as_ref()).map_err(|e| e.to_string())?
                    }
                    HeatmapFormat::Tsv => {
                        GentleEngine::gene_heatmap_tsv(&report).map_err(|e| e.message)?
                    }
                    HeatmapFormat::Svg => GentleEngine::gene_heatmap_svg(&report),
                };
                Ok(Output::Clipboard(text))
            });
        } else {
            view.show(ui);
            if view.draft == view.report.options && self.pending.is_none() {
                let audited = view.probe_audit.show(ui, engine, &view.report, &mut view.selection);
                if let Some(source) = view.probe_audit.take_matrix_request() {
                    self.open_transcripts(engine, source);
                    return;
                }
                if let Some(((r, Some(_)), _)) = view.selection
                    && !view.expanded.contains(&r)
                {
                    view.toggle(r);
                }
                self.focus = view.locator.show(ui, engine, &view.report, view.selection);
                if self.focus.is_some() {
                    view.probe_audit.clear_navigation();
                } else {
                    self.focus = audited;
                }
            }
        }
    }
}

fn choice<T: Copy + PartialEq>(ui: &mut Ui, title: &str, current: &mut T, choices: &[(T, &str)]) {
    ui.label(title);
    let name = choices
        .iter()
        .find(|(value, _)| *value == *current)
        .map_or("", |(_, name)| *name);
    egui::ComboBox::from_id_salt(title)
        .selected_text(name)
        .show_ui(ui, |ui| {
            for &(value, label) in choices {
                ui.selectable_value(current, value, label);
            }
        });
}

fn controls(ui: &mut Ui, options: &mut GeneHeatmapOptions) {
    use GeneHeatmapFilter as F;
    use GeneHeatmapSort as S;
    ui.horizontal_wrapped(|ui| {
        ui.add(
            egui::TextEdit::singleline(&mut options.search)
                .desired_width(140.0)
                .hint_text("Gene or probe ID"),
        );
        choice(
            ui,
            "Show",
            &mut options.filter,
            &[
                (F::All, "All genes"),
                (F::Selected, "Selected hits"),
                (F::Conflicts, "Conflicts"),
                (F::Multiple, "Multiple probes"),
                (F::Missing, "Missing values"),
            ],
        );
        choice(
            ui,
            "Sort",
            &mut options.sort,
            &[
                (S::GeneId, "Gene ID"),
                (S::SelectedFirst, "Selected first"),
                (S::ConflictsFirst, "Conflicts first"),
            ],
        );
        ui.label("Colour limit");
        let mut scale = options.scale_max.unwrap_or(2.0);
        if ui
            .add(
                egui::DragValue::new(&mut scale)
                    .range(0.01..=1000.0)
                    .speed(0.05),
            )
            .on_hover_text("Symmetric logFC colour limit. Does not change selection or values.")
            .changed()
        {
            options.scale_max = Some(scale);
        }
    });
}

impl GeneView {
    fn new(report: GeneHeatmapReport) -> Self {
        Self {
            lines: (0..report.rows.len()).map(|r| (r, None)).collect(),
            draft: report.options.clone(),
            report: Arc::new(report),
            expanded: BTreeSet::new(),
            selection: None,
            scroll_to_selection: false,
            audit_column: 0,
            probe_audit: Default::default(),
            locator: Default::default(),
        }
    }

    pub(super) fn matrix_source(&mut self) -> Option<Arc<GeneHeatmapReport>> {
        if self.draft != self.report.options {
            return None;
        }
        self.probe_audit.clear_navigation();
        self.locator = Default::default();
        Some(self.report.clone())
    }

    fn select_expression_probe(&mut self, pick: &ExpressionPick) -> bool {
        let tracks = &pick.tracks;
        let Some(lane) = tracks.lanes.get(pick.lane) else {
            return false;
        };
        let Some(mark) = lane.marks.get(pick.mark) else {
            return false;
        };
        self.select_feature(tracks, lane.column, &mark.feature_id)
    }

    pub(super) fn select_feature(
        &mut self,
        tracks: &ExpressionTracks,
        column: usize,
        id: &str,
    ) -> bool {
        if self.draft != self.report.options
            || !tracks.source.ptr_eq(&Arc::downgrade(&self.report))
        {
            return false;
        }
        let Some(r) = self
            .report
            .rows
            .iter()
            .position(|row| row.gene_id == tracks.gene)
        else {
            return false;
        };
        let row = &self.report.rows[r];
        if !row.cells.get(column).is_some_and(|cell| {
            cell.features.iter().any(|f| f.feature_id == id)
        }) {
            return false;
        }
        let Some(line) = row.probes.iter().position(|key| {
            key.feature_id == id
                && key.annotation_sha256 == tracks.audit.report().original_sha256
        }) else {
            return false;
        };
        let probe = (row.probes.len() > 1).then_some(line);
        if probe.is_some() && !self.expanded.contains(&r) {
            self.toggle(r);
        }
        self.probe_audit.clear_navigation();
        self.locator = Default::default();
        self.selection = Some(((r, probe), column));
        self.audit_column = column;
        self.scroll_to_selection = true;
        true
    }

    fn toggle(&mut self, row: usize) {
        if self.report.rows[row].probes.len() <= 1 {
            return;
        }
        if !self.expanded.insert(row) {
            self.expanded.remove(&row);
            if let Some(((r, Some(_)), c)) = self.selection
                && r == row
            {
                self.selection = Some(((r, None), c));
            }
        }
        self.lines.clear();
        for (r, gene) in self.report.rows.iter().enumerate() {
            self.lines.push((r, None));
            if self.expanded.contains(&r) {
                self.lines
                    .extend((0..gene.probes.len()).map(|p| (r, Some(p))));
            }
        }
    }

    fn show(&mut self, ui: &mut Ui) {
        let report = &self.report;
        ui.horizontal_wrapped(|ui| {
            ui.small(format!("logFC  -{}", report.scale_max));
            let (bar, _) = ui.allocate_exact_size(egui::vec2(123.0, 12.0), egui::Sense::hover());
            for i in 0..41 {
                let p = bar.min + egui::vec2(i as f32 * 3.0, 0.0);
                let fill = GentleEngine::gene_heatmap_color(i as f64 / 20.0 - 1.0);
                ui.painter().rect_filled(
                    egui::Rect::from_min_size(p, egui::vec2(3.0, 12.0)),
                    0.0,
                    color(fill),
                );
            }
            ui.small(format!(
                "+{}   |   * selected gene   |   Grey: see label   |   - no matching probe",
                report.scale_max
            ));
        });
        ui.small(
            "Recorded values, including below threshold. No averaging or test between columns.",
        );
        if !report.limitations.is_empty() {
            ui.colored_label(ui.visuals().warn_fg_color, report.limitations.join(" "));
        }
        if report.rows.is_empty() {
            ui.label("No genes match this view.");
        } else {
            self.grid(ui);
        }
        let report = &self.report;
        if let Some(((r, p), col)) = self.selection {
            let row = &report.rows[r];
            let column = &report.columns[col];
            let tile = GentleEngine::gene_heatmap_tile(
                column,
                &row.cells[col],
                p.map(|i| &row.probes[i]),
                report.scale_max,
            );
            ui.strong(format!("{} / {}", row.gene_id, column.input.label));
            ui.label(tile.detail);
        } else {
            ui.small(
                "Select a cell for details. Use + beside a gene to inspect individual probes.",
            );
        }
        let count: usize = report.columns.iter().map(|c| c.unassigned.len()).sum();
        if count > 0 {
            ui.collapsing(
                format!("Unassigned probes ({count}, all inputs, membership unknown)"),
                |ui| {
                    let columns = &report.columns;
                    egui::ComboBox::from_id_salt("unassigned_column")
                        .selected_text(&columns[self.audit_column].input.label)
                        .show_ui(ui, |ui| {
                            for (i, c) in columns.iter().enumerate() {
                                ui.selectable_value(
                                    &mut self.audit_column,
                                    i,
                                    format!("{} ({})", c.input.label, c.unassigned.len()),
                                );
                            }
                        });
                    let probes = &columns[self.audit_column].unassigned;
                    let h = ui.text_style_height(&egui::TextStyle::Body);
                    ScrollArea::both()
                        .id_salt(("unassigned", self.audit_column))
                        .max_height(136.0)
                        .show_rows(ui, h, probes.len(), |ui, range| {
                            for f in &probes[range] {
                                ui.add(
                                    egui::Label::new(format!(
                                        "{} | {:?} | {}",
                                        f.feature_id,
                                        f.status,
                                        f.annotations.join(", ")
                                    ))
                                    .extend(),
                                );
                            }
                        });
                },
            );
        }
    }

    fn grid(&mut self, ui: &mut Ui) {
        let report = &self.report;
        let label_width = (ui.available_width() * 0.32).clamp(138.0, 270.0);
        let width = 154.0;
        let h = ui.spacing().interact_size.y.max(28.0);
        let height = (ui.available_height() - 170.0).clamp(76.0, 620.0);
        let mut toggle = None;
        let mut columns = ScrollArea::horizontal();
        let mut rows = ScrollArea::vertical();
        if std::mem::take(&mut self.scroll_to_selection)
            && let Some((line, col)) = self.selection
            && let Some(index) = self.lines.iter().position(|l| *l == line)
        {
            ui.scroll_to_cursor(Some(egui::Align::Min));
            let x = label_width + (width + ui.spacing().item_spacing.x) * col as f32;
            columns = columns
                .horizontal_scroll_offset((x - (ui.available_width() - width) * 0.5).max(0.0));
            let y = (h + ui.spacing().item_spacing.y) * index as f32;
            rows = rows.vertical_scroll_offset((y - (height - h) * 0.5).max(0.0));
        }
        columns
            .id_salt("gene_columns")
            .show(ui, |ui| {
                ui.set_width(
                    label_width
                        + (width + ui.spacing().item_spacing.x) * report.columns.len() as f32
                        + 22.0,
                );
                ui.horizontal(|ui| {
                    ui.add_sized(
                        [label_width, h],
                        egui::Label::new(RichText::new("Gene / probe").strong()),
                    );
                    for c in &report.columns {
                        let info = c
                            .limma
                            .as_ref()
                            .map(|l| {
                                format!(
                                    "{} / {:?} | |logFC| >= {} | adjusted p <= {}",
                                    l.contrast, l.direction, l.min_abs_logfc, l.max_adj_p
                                )
                            })
                            .unwrap_or_else(|| "No saved limma values".into());
                        ui.add_sized(
                            [width, h],
                            egui::Label::new(RichText::new(&c.input.label).strong()).truncate(),
                        )
                        .on_hover_text(format!(
                            "{}\n{}\n{}\n{}",
                            c.input.label, info, c.input.path, c.sha256
                        ));
                    }
                });
                rows.id_salt(("gene_rows", &report.group))
                    .max_height(height)
                    .show_rows(ui, h, self.lines.len(), |ui, range| {
                        for &(r, p) in &self.lines[range] {
                            let line = (r, p);
                            let row = &report.rows[r];
                            let key = p.map(|i| &row.probes[i]);
                            ui.horizontal(|ui| {
                                if let Some(probe) = key {
                                    ui.add_sized(
                                        [label_width, h],
                                        egui::Label::new(format!("    {}", probe.feature_id))
                                            .truncate(),
                                    )
                                    .on_hover_text(format!(
                                        "{} | {}",
                                        probe.feature_id, probe.annotation_sha256
                                    ));
                                } else if row.probes.len() > 1 {
                                    let glyph = if self.expanded.contains(&r) { "-" } else { "+" };
                                    if ui
                                        .add_sized(
                                            [label_width, h],
                                            egui::Button::new(format!("{glyph}  {}", row.gene_id))
                                                .truncate(),
                                        )
                                        .on_hover_text(format!(
                                            "{}: expand or collapse individual probes",
                                            row.gene_id
                                        ))
                                        .clicked()
                                    {
                                        toggle = Some(r);
                                    }
                                } else {
                                    ui.add_sized(
                                        [label_width, h],
                                        egui::Label::new(&row.gene_id).truncate(),
                                    )
                                    .on_hover_text(&row.gene_id);
                                }
                                for (i, (c, cell)) in
                                    report.columns.iter().zip(&row.cells).enumerate()
                                {
                                    let tile = GentleEngine::gene_heatmap_tile(
                                        c,
                                        cell,
                                        key,
                                        report.scale_max,
                                    );
                                    let mut button = egui::Button::new(
                                        RichText::new(tile.caption).color(color(tile.ink)),
                                    )
                                    .fill(color(tile.fill))
                                    .truncate();
                                    if self.selection == Some((line, i)) {
                                        button = button.stroke(egui::Stroke::new(
                                            2.0,
                                            ui.visuals().selection.stroke.color,
                                        ));
                                    }
                                    if ui
                                        .add_sized([width, h], button)
                                        .on_hover_text(format!(
                                            "{} / {}\n{}",
                                            row.gene_id, c.input.label, tile.detail
                                        ))
                                        .clicked()
                                    {
                                        self.selection = Some((line, i));
                                    }
                                }
                            });
                        }
                    });
            });
        if let Some(r) = toggle {
            self.toggle(r);
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn g15_click_selects_the_exact_probe_and_column_only_in_the_original_view() {
        use crate::engine::gene_probe_navigation::LiveProbeAudit;

        let dir = tempfile::tempdir().unwrap();
        let mut req = GentleEngine::synthetic_probe_audit(dir.path());
        let input = req.probe_audit.take().unwrap();
        let mut view = GeneView::new(GentleEngine::inspect_gene_heatmap(&req).unwrap());
        let audit = Arc::new(LiveProbeAudit::check(&view.report, &input).unwrap());
        let engine = GentleEngine::synthetic_probe_project();
        let targets = engine
            .probe_navigation_targets(&audit.checked_location("c1").unwrap(), &input.genome_id)
            .unwrap();
        let tracks = audit
            .project_expression(&engine, &targets[0], &view.report, &BTreeSet::from([0, 2]))
            .unwrap();
        let pick = ExpressionPick {
            tracks: Arc::new(tracks),
            lane: 1,
            mark: 1,
        };
        let mut copy = GeneView::new((*view.report).clone());
        assert!(!copy.select_expression_probe(&pick));
        assert_eq!(copy.selection, None);
        assert!(view.select_expression_probe(&pick));
        assert_eq!(view.selection, Some(((2, Some(1)), 2)));
        assert_eq!(view.audit_column, 2);
        assert!(view.expanded.contains(&2) && view.scroll_to_selection);
        view.draft.search = "different".into();
        assert!(!view.select_expression_probe(&pick));
    }

    #[test]
    fn g12_inspector_keeps_overview_across_drilldown_and_drops_stale_work() {
        use super::super::tests::finish_worker;
        use gentle_protocol::gene_set_heatmap::GroupHeatmapView;

        let dir = tempfile::tempdir().unwrap();
        let mut request = GentleEngine::synthetic_shared_genes(dir.path());
        request.view = GroupHeatmapView::Groups;
        let matrix = Arc::new(GentleEngine::inspect_gene_set_heatmap(&request).unwrap());
        let mut view = HeatmapView::default();
        view.bind_project(1, 1);
        view.matrix = Some(matrix.clone());
        view.open_shared();
        finish_worker(&mut view);
        assert!(view.shared.is_some());
        view.open_genes_at(
            "Alpha".into(),
            GeneHeatmapOptions {
                search: "A".into(),
                ..Default::default()
            },
            Some(1),
        );
        finish_worker(&mut view);
        let genes = view.genes.as_ref().unwrap();
        let ((index, probe), col) = genes.selection.unwrap();
        assert_eq!(genes.report.rows[index].gene_id, "A");
        assert_eq!((probe, col, genes.audit_column), (None, 1, 1));
        view.genes = None;
        assert!(view.shared.is_some());
        assert!(Arc::ptr_eq(&matrix, view.matrix.as_ref().unwrap()));
        view.bind_project(1, 2);
        assert!(view.shared.is_none() && view.matrix.is_none());

        view.matrix = Some(matrix);
        view.open_shared();
        assert!(view.pending.is_some());
        view.bind_project(2, 1);
        assert!(view.pending.is_none() && view.shared.is_none() && view.matrix.is_none());
    }

    #[test]
    fn gene_heatmap_expands_both_conflicting_probes_and_preserves_gene_selection() {
        let dir = tempfile::tempdir().unwrap();
        let req = GentleEngine::synthetic_gene_heatmap(dir.path());
        let mut view = GeneView::new(GentleEngine::inspect_gene_heatmap(&req).unwrap());
        view.toggle(0);
        assert_eq!(view.lines.len(), 6);
        view.toggle(2);
        assert_eq!(&view.lines[2..5], &[(2, None), (2, Some(0)), (2, Some(1))]);
        view.selection = Some(((2, Some(1)), 1));
        view.toggle(2);
        assert_eq!(view.selection, Some(((2, None), 1)));
        assert_eq!(view.lines.len(), 6);
    }

    #[test]
    fn gene_heatmap_inspector_shows_saved_probe_at_two_widths_and_drops_stale_worker() {
        let dir = tempfile::tempdir().unwrap();
        let req = GentleEngine::synthetic_gene_heatmap(dir.path());
        let report = GentleEngine::inspect_gene_heatmap(&req).unwrap();
        let mut genes = GeneView::new(report);
        genes.toggle(2);
        genes.selection = Some(((2, Some(1)), 1));
        let mut view = HeatmapView::default();
        view.bind_project(1, 0);
        view.genes = Some(Box::new(genes));
        let engine = Arc::new(RwLock::new(GentleEngine::new()));
        for width in [600.0, 1100.0] {
            let ctx = egui::Context::default();
            ctx.begin_pass(egui::RawInput {
                screen_rect: Some(egui::Rect::from_min_size(
                    egui::Pos2::ZERO,
                    egui::vec2(width, 720.0),
                )),
                ..Default::default()
            });
            crate::egui_compat::show_central_panel_for_test_context(
                &ctx,
                egui::CentralPanel::default(),
                |ui| view.render(ui, &engine),
            );
            let mut texts = vec![];
            for shape in crate::egui_compat::end_test_pass(&ctx).shapes {
                crate::app::tests::collect_rendered_text_from_shape(&shape.shape, &mut texts);
            }
            assert!(texts.iter().any(|s| s == "C / Sample 1"), "{texts:?}");
            assert!(
                texts.iter().any(|s| s.contains("c2 | Down | logFC -2")),
                "{texts:?}"
            );
        }
        let (tx, rx) = std::sync::mpsc::channel();
        view.pending = Some(rx);
        view.bind_project(1, 1);
        assert!(view.genes.is_none());
        assert!(tx.send(Ok(Output::Clipboard("stale".into()))).is_err());
    }
}
