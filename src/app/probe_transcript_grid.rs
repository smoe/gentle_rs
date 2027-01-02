//! Virtualized G18 grid. Keep probe IDs and model headings in view on both axes.

use super::super::{GentleEngine, HeatmapFormat, color};
use super::{Action, Column, MatrixData, ProbeGeometry, ProbeModelScope, TranscriptView};
use eframe::egui::{self, Color32, Rect, RichText, Ui, pos2, vec2};
use gentle_protocol::probe_transcripts::{ProbeTranscriptMatch as Hit, ProbeTranscriptModel};

fn scope(s: ProbeModelScope) -> &'static str {
    match s {
        ProbeModelScope::OneOfMany => "One of several",
        ProbeModelScope::SharedSubset => "Shared by some",
        ProbeModelScope::AllModels => "All models",
        ProbeModelScope::SingleModel => "Only model available",
        ProbeModelScope::NoExactMatch => "No exact match",
        ProbeModelScope::Unresolved => "Unresolved",
    }
}

fn model_name(model: &ProbeTranscriptModel) -> &str {
    model.transcript_id.as_deref().unwrap_or("Unknown ID")
}

fn model_detail(model: &ProbeTranscriptModel) -> String {
    format!(
        "{} | feature {} | strand {} | {}",
        model_name(model),
        model.feature_index,
        model.local_strand.unwrap_or('?'),
        model.issue.as_ref().map_or_else(
            || format!(
                "{} local exons in transcript order",
                model.exons_1based.len()
            ),
            |reason| reason.replace('_', " ")
        )
    )
}

impl MatrixData {
    fn detail(&self, row: usize, column: Column) -> String {
        let probe = &self.report.rows[row];
        match column {
            Column::Model(i) => {
                let model = &self.report.transcripts[i];
                let cell = &probe.cells[i];
                let label = match cell.kind {
                    Hit::FullExon => "Entire interval within an exon",
                    Hit::PartialExon => "Partial exon overlap",
                    Hit::ExactJunction => "Both boundaries match adjacent exons",
                    Hit::UnpairedEdge => "Only one boundary matches",
                    Hit::NonAdjacentEdges => "Both boundaries match, but exons intervene",
                    Hit::NoMatch => "No matching geometry",
                    Hit::Unknown => "Cannot assess this combination",
                };
                let mut detail = format!("{label} | {}", model_detail(model));
                if let Some(bp) = cell.overlap_bp {
                    detail.push_str(&format!(" | {bp} bp overlap"));
                }
                for &n in &cell.exon_ordinals {
                    let [start, end] = model.exons_1based[n - 1];
                    detail.push_str(&format!(" | E{n}: {start}..{end}"));
                }
                detail
            }
            Column::Lane(i) => {
                let lane = &self.report.source.lanes[i];
                let Some(p) = self.measurement(row, i) else {
                    return format!("{} | No assigned probe in this contrast", lane.column);
                };
                let value = |n: Option<f64>| n.map_or_else(|| "NA".into(), |n| n.to_string());
                format!(
                    "{} / {} | logFC {} | adjusted p {} | {:?} | {:?} | {}",
                    lane.column,
                    lane.contrast,
                    value(p.log_fc),
                    value(p.adj_p),
                    p.call,
                    p.placement,
                    p.audit_reason
                        .as_deref()
                        .unwrap_or("No additional evidence")
                )
            }
        }
    }

    fn header(&self, column: Column) -> (String, String) {
        match column {
            Column::Model(i) => {
                let t = &self.report.transcripts[i];
                (
                    format!("{}  {}", model_name(t), t.local_strand.unwrap_or('?')),
                    model_detail(t),
                )
            }
            Column::Lane(i) => {
                let l = &self.report.source.lanes[i];
                (
                    format!("logFC / {}", l.column),
                    format!(
                        "{} / {}\nReport: {}\nContrast: {}",
                        l.column, l.contrast, l.report_sha256, l.contrast_sha256
                    ),
                )
            }
        }
    }
}

pub(super) fn visible(offset: f32, room: f32, step: f32, count: usize) -> std::ops::Range<usize> {
    let first = (offset / step).floor() as usize;
    let end = ((offset + room.max(0.0)) / step).ceil() as usize;
    first.min(count)..end.min(count)
}

// The first row and column stay fixed. Clip both paint and hit targets at their edges.
fn tile(ui: &mut Ui, salt: impl egui::AsIdSalt, rect: Rect, clip: Rect) -> Ui {
    let mut child = ui.new_child(
        egui::UiBuilder::new()
            .scope_id(ui.scope_id().with(salt))
            .max_rect(rect.shrink(2.0))
            .layout(egui::Layout::centered_and_justified(
                egui::Direction::TopDown,
            )),
    );
    child.shrink_clip_rect(clip.intersect(rect));
    child
}

impl TranscriptView {
    fn grid(&self, ui: &mut Ui) -> Option<(usize, Column)> {
        let data = &self.data;
        let models = data.report.transcripts.len();
        let columns = models + data.report.source.lanes.len();
        let left = (ui.available_width() * 0.27).clamp(128.0, 202.0);
        let width = 145.0;
        let h = (ui.text_style_height(&egui::TextStyle::Body) * 2.0 + 10.0).max(44.0);
        let height = (ui.available_height() - 115.0).clamp(h * 3.0, 490.0);
        let mut clicked = None;
        egui::ScrollArea::both()
            .id_salt((
                "probe_matrix",
                &data.report.source.seq_id,
                &data.report.source.gene_id,
                self.distinguishing,
                &self.search,
            ))
            .auto_shrink([false, true])
            .max_height(height)
            .show_viewport(ui, |ui, viewport| {
                let size = vec2(
                    left + width * columns as f32,
                    h * (1 + self.visible.len()) as f32,
                );
                let (_, content) = ui.allocate_space(size);
                let origin = content.min;
                let screen = viewport.translate(origin.to_vec2());
                let x = screen.left() + left;
                let y = screen.top() + h;
                let body = Rect::from_min_max(pos2(x, y), screen.max);
                let header = Rect::from_min_max(pos2(x, screen.top()), pos2(screen.right(), y));
                let labels = Rect::from_min_max(pos2(screen.left(), y), pos2(x, screen.bottom()));
                let range = visible(viewport.left(), body.width(), width, columns);
                let col = |c: usize| {
                    if c < models {
                        Column::Model(c)
                    } else {
                        Column::Lane(c - models)
                    }
                };
                let col_x = |c: usize| origin.x + left + width * c as f32;
                let label_size = vec2(left, h);
                let cell_size = vec2(width, h);
                let corner = Rect::from_min_size(screen.min, label_size);
                tile(ui, "key", corner, corner).strong("Probe / scope");
                for c in range.clone() {
                    let (title, tip) = data.header(col(c));
                    let rect = Rect::from_min_size(pos2(col_x(c), screen.top()), cell_size);
                    let mut cell = tile(ui, ("head", c), rect, header);
                    let caption = RichText::new(title).strong();
                    cell.add(egui::Label::new(caption).truncate())
                        .on_hover_text(tip);
                }
                for n in visible(viewport.top(), body.height(), h, self.visible.len()) {
                    let r = self.visible[n];
                    let row = &data.report.rows[r];
                    let top = origin.y + h * (n + 1) as f32;
                    let rect = Rect::from_min_size(pos2(screen.left(), top), label_size);
                    let mut label = tile(ui, ("probe", r), rect, labels);
                    let mut top_half = rect.shrink(2.0);
                    top_half.max.y = rect.center().y;
                    label
                        .place(
                            top_half,
                            egui::Label::new(RichText::new(&row.feature_id).strong()).truncate(),
                        )
                        .on_hover_text(&row.feature_id);
                    label
                        .place(
                            top_half.translate(vec2(0.0, top_half.height())),
                            egui::Label::new(RichText::new(scope(row.scope)).small()).truncate(),
                        )
                        .on_hover_text(scope(row.scope));
                    for c in range.clone() {
                        let column = col(c);
                        let (fill, light, caption) = match column {
                            Column::Model(i) => {
                                let (fill, text) =
                                    GentleEngine::probe_transcript_badge(&row.cells[i]);
                                (fill, false, text)
                            }
                            Column::Lane(i) => {
                                let (fill, fg, text) = GentleEngine::probe_transcript_measurement(
                                    data.measurement(r, i),
                                    data.report.source.scale_max,
                                );
                                (fill, fg == "white", text)
                            }
                        };
                        let rect = Rect::from_min_size(pos2(col_x(c), top), cell_size);
                        let mut cell = tile(ui, ("matrix", r, c), rect, body);
                        let ink = if light {
                            Color32::WHITE
                        } else {
                            Color32::from_rgb(23, 45, 64)
                        };
                        let mut button = egui::Button::new(RichText::new(caption).color(ink))
                            .fill(color(fill))
                            .corner_radius(3.0)
                            .truncate();
                        if self.selected == Some((r, column)) {
                            button = button.stroke(egui::Stroke::new(2.0, ink));
                        }
                        if cell
                            .add(button)
                            .on_hover_ui(|ui| {
                                ui.strong(&row.feature_id);
                                ui.label(data.detail(r, column));
                                if let Some(location) = data.geometry(r) {
                                    ui.small(format!("Local, 1-based: {location:?}"));
                                }
                            })
                            .clicked()
                        {
                            clicked = Some((r, column));
                        }
                    }
                }
            });
        clicked
    }

    fn details(&self, ui: &mut Ui) -> Option<Action> {
        let (row, column) = self.selected?;
        let probe = &self.data.report.rows[row];
        let mut action = None;
        ui.separator();
        ui.horizontal_wrapped(|ui| {
            ui.strong(&probe.feature_id);
            ui.label(scope(probe.scope));
            let mut jump = |caption: String, second| {
                if ui.button(caption).clicked() {
                    action = Some(Action::Location(row, second));
                }
            };
            match self.data.geometry(row) {
                Some(ProbeGeometry::Interval(a, b)) => jump(format!("DNA {a}..{b}"), false),
                Some(ProbeGeometry::Junction(a, b)) => {
                    jump(format!("Edge 1: {a}"), false);
                    jump(format!("Edge 2: {b}"), true);
                }
                None => {
                    ui.small("No confirmed location. Inspect the contrast for the reason.");
                }
            }
        });
        ui.label(self.data.detail(row, column));
        action
    }

    pub(super) fn show(&mut self, ui: &mut Ui) -> Option<Action> {
        let mut action = None;
        let report = &self.data.report;
        let source = &report.source;
        ui.horizontal_wrapped(|ui| {
            if ui.button("Back to gene heatmap").clicked() {
                action = Some(Action::Back);
            }
            ui.heading(format!("{} / Probe transcripts", source.gene_id));
            for (name, format) in [
                ("JSON...", HeatmapFormat::Json),
                ("TSV...", HeatmapFormat::Tsv),
                ("SVG...", HeatmapFormat::Svg),
            ] {
                if ui
                    .button(name)
                    .on_hover_text(
                        "Save the complete matrix, including filtered rows, to a new file.",
                    )
                    .clicked()
                {
                    action = Some(Action::Export(format));
                }
            }
        });
        ui.horizontal_wrapped(|ui| {
            ui.label(format!(
                "{} / {}  |  {} models  |  {} contrasts  |  logFC +/-{}",
                source.group,
                source.seq_id,
                report.transcripts.len(),
                source.lanes.len(),
                source.scale_max
            ));
            ui.menu_button("Sources", |ui| {
                ui.label(format!(
                    "{} / {}:{}..{} ({})",
                    source.genome_id,
                    source.chromosome,
                    source.anchor_1based[0],
                    source.anchor_1based[1],
                    source.anchor_strand
                ));
                for (name, digest) in [
                    ("DNA", &source.dna_sha256),
                    ("Transcript annotation", &report.annotation_sha256),
                    ("Original mapping", &source.original_sha256),
                    ("Additional coordinates", &source.coordinates_sha256),
                ] {
                    ui.strong(name);
                    ui.monospace(digest);
                }
            });
        });
        let mut changed = false;
        ui.horizontal_wrapped(|ui| {
            changed |= ui.add(egui::TextEdit::singleline(&mut self.search)
                .desired_width(165.0).hint_text("Find probe ID")).changed();
            changed |= ui.checkbox(&mut self.distinguishing,"Matches only one of several models")
                .on_hover_text("One complete match, at least one alternative, no unresolved models. This filters rows, not models or exports.").changed();
        });
        if changed {
            self.filter();
        }
        ui.small(format!("{} / {} probes   |   E = probe within exon   |   E > E = adjacent edges   |   - = no match   |   ? = unresolved",
            self.visible.len(), self.data.report.rows.len()));
        ui.small("Model: open the probe on DNA (first edge for junctions). logFC: return to the measurement. NA: incomplete. Absent: no assigned probe.");
        ui.strong("Position alone does not establish isoform expression or unique binding.");
        if self.visible.is_empty() {
            ui.label("No probes match these filters.");
        } else if let Some((r, c)) = self.grid(ui) {
            action = self.select(r, c);
        }
        self.details(ui).or(action)
    }
}
