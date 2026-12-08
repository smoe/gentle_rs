//! Read-only map legend and presentation cache for recorded Gibson fragments.

use super::{MainAreaDna, egui};
use crate::{
    gibson_planning::product_origins::{
        GibsonOriginUnavailable, GibsonProductOrigins, GibsonProductSpan, GibsonSourceStatus,
        GibsonSpanKind,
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
}

#[derive(Debug)]
struct GibsonOriginsMap {
    record: GibsonProductOrigins,
    bands: Vec<GibsonOriginBand>,
    labels: Vec<String>,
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
            }
            Ok(Arc::new(GibsonOriginsMap {
                record,
                bands,
                labels,
                unavailable_sources,
            }))
        });
        self.gibson_origins.key = Some((seq_id.into(), context.0, context.1, context.2));
        self.gibson_origins.evidence = Some(evidence);
    }

    pub(super) fn render_gibson_origins_legend(&self, ui: &mut egui::Ui) {
        if !self.gibson_origins.visible() {
            return;
        }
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
                                for (band, label) in map.bands.iter().zip(&map.labels) {
                                    ui.horizontal(|ui| {
                                        ui.colored_label(band.color, "\u{25a0}");
                                        ui.label(label);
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
    }

    pub(super) fn paint_gibson_origins(&self, ui: &egui::Ui, response: &egui::Response) {
        if self.gibson_origins.visible()
            && let Some(Ok(map)) = &self.gibson_origins.evidence
            && let Some(index) = self
                .map_dna
                .paint_gibson_origin_bands(ui, response, &map.bands)
        {
            response.clone().on_hover_text(&map.labels[index]);
        }
    }

    pub(super) fn gibson_origins_context_menu(&mut self, ui: &mut egui::Ui) {
        let mut visible = self.gibson_origins.visible();
        if ui
            .checkbox(&mut visible, "Gibson fragment origins")
            .changed()
        {
            self.gibson_origins.visibility = Some(visible);
            ui.close();
        }
    }
}
