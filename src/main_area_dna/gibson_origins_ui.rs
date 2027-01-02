//! Read-only map legend and presentation cache for recorded Gibson fragments.

use super::{MainAreaDna, egui};
use crate::{
    egui_compat::{HostedWindowSpec, show_hosted_window},
    gibson_planning::product_origins::{
        GibsonFragmentComparison, GibsonOriginUnavailable, GibsonProductOrigins,
        GibsonProductSpan, GibsonSourceStatus, GibsonSpanKind,
    },
    render_dna::GibsonOriginBand,
};
use egui::Color32;
use std::sync::Arc;

#[derive(Clone, Debug, Default)]
pub(super) struct GibsonOriginsUi {
    key: Option<(String, u64, u64, bool)>,
    evidence: Option<Result<Arc<GibsonOriginsMap>, GibsonOriginUnavailable>>,
    visibility: Option<bool>,
    context_span: Option<usize>,
    comparison: Option<Result<Arc<GibsonFragmentComparison>, String>>,
}

#[derive(Debug)]
struct GibsonOriginsMap {
    record: GibsonProductOrigins,
    bands: Vec<GibsonOriginBand>,
    labels: Vec<String>,
    comparable: Vec<bool>,
    unavailable_sources: bool,
}

const DESTINATION_COLOR: Color32 = Color32::from_rgb(39, 101, 153);
const INSERT_COLORS: [Color32; 4] = [
    Color32::from_rgb(36, 132, 106),
    Color32::from_rgb(137, 83, 169),
    Color32::from_rgb(158, 85, 49),
    Color32::from_rgb(44, 125, 141),
];
const ENGINEERED_COLOR: Color32 = Color32::from_rgb(137, 106, 52);
const MISSING_SOURCE_COLOR: Color32 = Color32::from_gray(110);

fn span_text(span: &GibsonProductSpan, status: Option<GibsonSourceStatus>) -> String {
    let start = span.product_start_0based + 1;
    let end = span.product_end_0based_exclusive;
    let kind = match span.kind {
        GibsonSpanKind::Destination => "Destination".to_string(),
        GibsonSpanKind::Insert => format!(
            "Insert {}",
            span.fragment_id.as_deref().unwrap_or("(ID not recorded)")
        ),
        GibsonSpanKind::EngineeredOverlap => "Engineered overlap".to_string(),
    };
    let Some(source) = &span.source else {
        return format!("Product {start}..{end} | {kind} | unchanged source bases not assigned");
    };
    let availability = match status {
        Some(GibsonSourceStatus::Available) => "",
        Some(GibsonSourceStatus::NotLoaded) => " | source sequence not loaded",
        Some(GibsonSourceStatus::Unverified) | None => " | loaded source differs or was not bound",
    };
    format!(
        "Product {start}..{end} | {kind}: {} {}..{} ({}){availability}",
        source.seq_id,
        source.start_0based + 1,
        source.end_0based_exclusive,
        if source.reverse {
            "reverse complement"
        } else {
            "forward"
        },
    )
}

impl GibsonOriginsUi {
    pub(super) fn invalidate(&mut self) {
        self.key = None;
        self.evidence = None;
        self.context_span = None;
        self.comparison = None;
    }

    fn visible(&self) -> bool {
        self.visibility.unwrap_or_else(|| {
            matches!(
                &self.evidence,
                Some(Ok(_))
                    | Some(Err(GibsonOriginUnavailable::LegacyProduct
                        | GibsonOriginUnavailable::ProductChanged
                        | GibsonOriginUnavailable::Unreadable))
            )
        })
    }
}

impl MainAreaDna {
    pub(super) fn refresh_gibson_origins(&mut self) {
        let Some((seq_id, engine)) = self.seq_id.as_deref().zip(self.engine.as_ref()) else {
            self.gibson_origins.invalidate();
            return;
        };
        let Ok(engine) = engine.try_read() else {
            return;
        };
        let context = (
            engine.instance_id(),
            engine.structural_revision(),
            self.map_dna.is_circular(),
        );
        if self
            .gibson_origins
            .key
            .as_ref()
            .is_some_and(|(id, instance, revision, circular)| {
                id == seq_id && (*instance, *revision, *circular) == context
            })
        {
            return;
        }
        let Ok(dna) = self.dna.try_read() else { return };
        let evidence = engine.gibson_product_origins(seq_id).and_then(|record| {
            if !record.matches_product(&dna) {
                return Err(GibsonOriginUnavailable::ProductChanged);
            }
            let mut bands = Vec::new();
            let mut labels = Vec::new();
            let mut comparable = Vec::new();
            let mut next_insert_color = 0;
            let mut unavailable_sources = false;
            for span in &record.spans {
                let color = match span.kind {
                    GibsonSpanKind::Destination => DESTINATION_COLOR,
                    GibsonSpanKind::Insert => {
                        let color = INSERT_COLORS[next_insert_color % INSERT_COLORS.len()];
                        next_insert_color += 1;
                        color
                    }
                    GibsonSpanKind::EngineeredOverlap => ENGINEERED_COLOR,
                };
                let status = span.source.as_ref().map(|source| {
                    engine.gibson_source_status(source, record.sources.get(&source.seq_id))
                });
                let missing = matches!(
                    status,
                    Some(GibsonSourceStatus::NotLoaded | GibsonSourceStatus::Unverified)
                );
                unavailable_sources |= missing;
                bands.push(GibsonOriginBand {
                    start: span.product_start_0based,
                    end: span.product_end_0based_exclusive,
                    color: if missing { MISSING_SOURCE_COLOR } else { color },
                });
                labels.push(span_text(span, status));
                comparable.push(status == Some(GibsonSourceStatus::Available));
            }
            Ok(Arc::new(GibsonOriginsMap {
                record,
                bands,
                labels,
                comparable,
                unavailable_sources,
            }))
        });
        self.gibson_origins.key = Some((seq_id.into(), context.0, context.1, context.2));
        self.gibson_origins.evidence = Some(evidence);
        self.gibson_origins.context_span = None;
        if self.gibson_origins.comparison.is_some() {
            self.gibson_origins.comparison =
                Some(Err("Project changed. Select the origin again on the product map.".into()));
        }
    }

    pub(super) fn render_gibson_origins_legend(&mut self, ui: &mut egui::Ui) {
        if !self.gibson_origins.visible() {
            return;
        }
        let mut compare = None;
        match &self.gibson_origins.evidence {
            Some(Ok(map)) => {
                let title = if map.unavailable_sources {
                    "Gibson fragment origins (simulated; source unavailable)"
                } else {
                    "Gibson fragment origins (simulated)"
                };
                egui::CollapsingHeader::new(title).id_salt("gibson_origins")
                    .show(ui, |ui| {
                        ui.small(format!("Plan: {} | Assembly: {}",
                            if map.record.plan_id.is_empty() { "(not recorded)" } else { &map.record.plan_id },
                            map.record.op_id));
                        ui.small("Positions count from 1. This is assembly history, not experimental verification.");
                        egui::ScrollArea::vertical().id_salt("gibson_origin_rows").max_height(105.0)
                            .show(ui, |ui| {
                                for (index, (band, label)) in map.bands.iter().zip(&map.labels).enumerate() {
                                    ui.horizontal_wrapped(|ui| {
                                        ui.colored_label(band.color, "\u{25a0}");
                                        ui.label(label);
                                        if map.comparable[index]
                                            && ui.small_button("Compare source").clicked()
                                        {
                                            compare = Some(index);
                                        }
                                    });
                                }
                            });
                    });
            }
            unavailable => {
                let text = match unavailable {
                    Some(Err(GibsonOriginUnavailable::ProductChanged)) => {
                        "Product sequence or topology changed; recorded positions are not drawn."
                    }
                    Some(Err(GibsonOriginUnavailable::Unreadable)) => {
                        "The saved fragment record could not be validated."
                    }
                    Some(Err(_)) => "No fragment coordinates were recorded for this sequence.",
                    _ => "Fragment history is not available in this view.",
                };
                ui.small(format!("Gibson fragment origins unavailable: {text}"));
            }
        }
        if let Some(index) = compare {
            self.open_gibson_fragment_comparison(index);
        }
    }

    pub(super) fn paint_gibson_origins(&mut self, ui: &egui::Ui, response: &egui::Response) {
        let mut hovered = None;
        if self.gibson_origins.visible()
            && let Some(Ok(map)) = &self.gibson_origins.evidence
            && let Some(index) = self
                .map_dna
                .paint_gibson_origin_bands(ui, response, &map.bands)
        {
            response.clone().on_hover_text(&map.labels[index]);
            hovered = Some(index);
        }
        if response.secondary_clicked() {
            self.gibson_origins.context_span = hovered;
        }
    }

    pub(super) fn gibson_origins_context_menu(&mut self, ui: &mut egui::Ui) -> bool {
        let mut visible = self.gibson_origins.visible();
        if ui
            .checkbox(&mut visible, "Gibson fragment origins")
            .changed()
        {
            self.gibson_origins.visibility = Some(visible);
            ui.close();
            return true;
        }
        if let Some(index) = self.gibson_origins.context_span
            && let Some(Ok(map)) = &self.gibson_origins.evidence
        {
            let comparable = map.comparable.get(index).copied().unwrap_or(false);
            let button = ui.add_enabled(comparable, egui::Button::new("Compare source with product"));
            if button
                .on_disabled_hover_text("An unchanged, loaded source span is required.")
                .clicked()
            {
                self.open_gibson_fragment_comparison(index);
                ui.close();
                return true;
            }
        }
        false
    }

    fn open_gibson_fragment_comparison(&mut self, index: usize) {
        let Some(Ok(map)) = &self.gibson_origins.evidence else {
            return;
        };
        let Some((id, engine)) = self.seq_id.as_deref().zip(self.engine.as_ref()) else {
            return;
        };
        self.gibson_origins.comparison = Some(match engine.try_read() {
            Ok(engine) => engine.compare_gibson_origin(id, &map.record, index)
                .map(Arc::new)
                .map_err(|error| error.message),
            Err(_) => Err("Project is busy. Select the fragment again.".into()),
        });
    }

    pub(super) fn render_gibson_comparison_window(&mut self, ctx: &egui::Context) {
        if self.gibson_origins.comparison.is_none() {
            return;
        }
        self.refresh_gibson_origins();
        let Some(outcome) = self.gibson_origins.comparison.as_ref() else {
            return;
        };
        let spec = HostedWindowSpec::new(
            "Gibson fragment comparison",
            egui::Id::unique(("gibson_fragment_comparison", self.panel_scope_key())),
            egui::vec2(690.0, 360.0),
            egui::vec2(325.0, 230.0),
        );
        let mut open = true;
        show_hosted_window(ctx, &spec, &mut open, |ui| {
            crate::app::help_topics::button(ui, crate::app::help_topics::HelpTopic::GibsonComparison);
            match outcome {
                Ok(comparison) => render_comparison(ui, comparison),
                Err(message) => {
                    ui.label(message);
                }
            }
        });
        if !open {
            self.gibson_origins.comparison = None;
        }
    }
}

fn render_comparison(ui: &mut egui::Ui, comparison: &GibsonFragmentComparison) {
    let source = &comparison.source;
    let alignment = &comparison.alignment;
    ui.label(format!(
        "Source: {} {}..{} ({})",
        source.seq_id, source.start_0based + 1, source.end_0based_exclusive,
        if source.reverse { "reverse complement" } else { "forward" },
    ));
    ui.label(format!(
        "Product: {} {}..{}",
        alignment.target_seq_id, alignment.target_span_start_0based + 1,
        alignment.target_span_end_0based,
    ));
    ui.label(format!("Exact match across {} bases", alignment.matches));
    ui.small("Positions count from 1. This compares the recorded in-silico assembly, not sequencing data.");
    ui.separator();

    const BASES_PER_BLOCK: usize = 48;
    let row_height = ui.text_style_height(&egui::TextStyle::Monospace) * 2.0;
    egui::ScrollArea::both().show_rows(
        ui,
        row_height,
        comparison.product.len().div_ceil(BASES_PER_BLOCK),
        |ui, rows| {
            for block in rows {
                let start = block * BASES_PER_BLOCK;
                let end = (start + BASES_PER_BLOCK).min(comparison.product.len());
                let (source_first, source_last) = if source.reverse {
                    (source.end_0based_exclusive - start, source.end_0based_exclusive - end + 1)
                } else {
                    (source.start_0based + start + 1, source.start_0based + end)
                };
                let target_start = alignment.target_span_start_0based;
                ui.add(egui::Label::new(egui::RichText::new(format!(
                    "Source  {source_first:>9}  {:<48}  {source_last}\nProduct {:>9}  {:<48}  {}",
                    &comparison.source_in_product_orientation[start..end],
                    target_start + start + 1,
                    &comparison.product[start..end],
                    target_start + end,
                )).monospace()).extend());
            }
        },
    );
}
