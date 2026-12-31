//! Local contrast input and virtualized evidence rows for the Gene Set Inspector.

use super::{GeneSetGroupsReport, GeneSetResolveFormState, Inputs, audit, ids, optional_trimmed};
use eframe::egui;
use gentle_protocol::gene_set_groups::{
    GeneSetLimmaEvidence, GeneSetLimmaRequest, LimmaDirection, LimmaFeatureStatus as Status,
    LimmaGeneColumn,
};

#[derive(Default, Clone, PartialEq, Eq)]
pub(super) struct Form {
    pub active: bool,
    pub with_catalog: bool,
    contrast_path: String,
    annotation_path: String,
    contrast: String,
    column: Option<LimmaGeneColumn>,
    direction: Option<LimmaDirection>,
    min_abs_logfc: String,
    max_adj_p: String,
}

fn file(ui: &mut egui::Ui, name: &str, value: &mut String) {
    ui.horizontal_wrapped(|ui| {
        if ui.button(name).clicked()
            && let Some(path) = rfd::FileDialog::new()
                .add_filter("Local TSV", &["tsv", "txt"])
                .pick_file()
        {
            *value = path.display().to_string();
        }
        ui.add(
            egui::TextEdit::singleline(value)
                .desired_width(360.0)
                .hint_text("Local file"),
        );
    });
}

pub(super) fn inputs(ui: &mut egui::Ui, form: &mut Form) {
    ui.small("Use the full contrast, not a hit list. Selection and background come from the same measurements.");
    file(ui, "limma TSV...", &mut form.contrast_path);
    file(ui, "Annotation TSV...", &mut form.annotation_path);
    ui.horizontal_wrapped(|ui| {
        ui.label("Gene column");
        ui.selectable_value(&mut form.column, Some(LimmaGeneColumn::GeneId), "gene_id");
        ui.selectable_value(
            &mut form.column,
            Some(LimmaGeneColumn::GeneSymbol),
            "gene_symbol",
        );
        ui.label("Contrast");
        ui.add(
            egui::TextEdit::singleline(&mut form.contrast)
                .hint_text("e.g. treated-control")
                .desired_width(160.0),
        );
    });
    ui.horizontal_wrapped(|ui| {
        ui.selectable_value(&mut form.direction, Some(LimmaDirection::Up), "Up");
        ui.selectable_value(&mut form.direction, Some(LimmaDirection::Down), "Down");
        ui.label("Minimum |logFC|");
        ui.add(
            egui::TextEdit::singleline(&mut form.min_abs_logfc)
                .desired_width(65.0)
                .hint_text(">= 0"),
        );
        ui.label("Maximum adj.P.Val");
        ui.add(
            egui::TextEdit::singleline(&mut form.max_adj_p)
                .desired_width(65.0)
                .hint_text("0 to 1"),
        );
    });
    ui.checkbox(&mut form.with_catalog, "Compare with a local group catalog");
}

pub(super) fn request(
    form: &Inputs,
    source: &GeneSetResolveFormState,
) -> Option<GeneSetLimmaRequest> {
    let l = &form.limma;
    let genome_id = optional_trimmed(&form.genome);
    let min_abs_logfc = l.min_abs_logfc.trim().parse::<f64>().ok()?;
    let max_adj_p = l.max_adj_p.trim().parse::<f64>().ok()?;
    let gene_column = l.column?;
    if !min_abs_logfc.is_finite()
        || min_abs_logfc < 0.0
        || !(0.0..=1.0).contains(&max_adj_p)
        || (gene_column == LimmaGeneColumn::GeneSymbol && genome_id.is_none())
    {
        return None;
    }
    Some(GeneSetLimmaRequest {
        contrast_path: optional_trimmed(&l.contrast_path)?,
        annotation_path: optional_trimmed(&l.annotation_path)?,
        contrast: optional_trimmed(&l.contrast)?,
        gene_column,
        direction: l.direction?,
        min_abs_logfc,
        max_adj_p,
        genome_catalog_path: genome_id
            .as_ref()
            .and_then(|_| optional_trimmed(&source.genome_catalog_path)),
        cache_dir: genome_id
            .as_ref()
            .and_then(|_| optional_trimmed(&source.cache_dir)),
        genome_id,
    })
}

fn caption(status: Status) -> &'static str {
    match status {
        Status::Up => "Up",
        Status::Down => "Down",
        Status::BelowThreshold => "Below threshold",
        Status::MissingMeasurement => "Missing logFC or adjusted p",
        Status::MissingAnnotation => "No annotation",
        Status::AmbiguousAnnotation => "Ambiguous annotation",
        Status::UnknownGene => "No exact gene ID",
        Status::AmbiguousGene => "Multiple matching loci",
        Status::AnnotationOnly => "Not in contrast",
    }
}

pub(super) fn evidence(
    ui: &mut egui::Ui,
    report: &GeneSetGroupsReport,
    data: &GeneSetLimmaEvidence,
) {
    let req = &data.request;
    ui.label(format!(
        "{} · {:?} · |logFC| >= {} · adj.P.Val <= {} · {} of {} genes selected",
        req.contrast,
        req.direction,
        req.min_abs_logfc,
        req.max_adj_p,
        report.background_check.foreground.distinct_gene_id_count,
        report.background_gene_ids.len()
    ));
    ui.label(format!(
        "{} features excluded · {} genes with multiple measurements · {} with opposing calls",
        data.excluded_feature_count,
        data.multi_feature_gene_ids.len(),
        data.conflicting_gene_ids.len()
    ));
    if req.genome_id.is_none() {
        ui.strong("IDs only: no prepared reference. Group statistics are unavailable.");
    } else if report.background_check.needs_review {
        ui.strong("Review the mapping and reference before interpreting results.");
    }
    if !data.multi_feature_gene_ids.is_empty() {
        ui.small("Each gene counts once, but more measured features give it more chances to pass the thresholds.");
    }
    egui::CollapsingHeader::new("Selection, background and feature evidence")
        .id_salt(("limma_evidence", report.groups.is_empty()))
        .default_open(report.groups.is_empty())
        .show(ui, |ui| {
            egui::ScrollArea::vertical()
                .id_salt("limma_details")
                .max_height(if report.groups.is_empty() {
                    ui.available_height().max(160.0)
                } else {
                    235.0
                })
                .show(ui, |ui| {
                    if let Some(overlap) = &report.background_check.id_overlap {
                        ids(ui, "Selected genes", &overlap.shared_gene_ids, false);
                    }
                    ids(ui, "Assayed genes", &report.background_gene_ids, false);
                    ids(
                        ui,
                        "Multiple eligible features",
                        &data.multi_feature_gene_ids,
                        false,
                    );
                    ids(
                        ui,
                        "Opposing calls (background only)",
                        &data.conflicting_gene_ids,
                        false,
                    );
                    audit(ui, "Assayed genes", &report.background_check.background);
                    ui.label("Feature / gene ID / logFC / adj.P.Val / feature call");
                    let line = ui.text_style_height(&egui::TextStyle::Monospace);
                    egui::ScrollArea::vertical()
                        .id_salt("limma_features")
                        .max_height(190.0)
                        .show_rows(ui, line, data.features.len(), |ui, range| {
                            for row in &data.features[range] {
                                let number = |x: Option<f64>| {
                                    x.map(|v| v.to_string()).unwrap_or_else(|| "NA".into())
                                };
                                let text = format!(
                                    "{} / {} / {} / {} / {}",
                                    row.feature_id,
                                    row.gene_id.as_deref().unwrap_or("-"),
                                    number(row.log_fc),
                                    number(row.adj_p),
                                    caption(row.status)
                                );
                                ui.add(
                                    egui::Label::new(egui::RichText::new(&text).monospace())
                                        .truncate(),
                                )
                                .on_hover_text(format!(
                                    "{text}\nAnnotation: {}",
                                    row.annotations.join(", ")
                                ));
                            }
                        });
                    ui.label(format!(
                        "Contrast: {}\n{}\nAnnotation: {}\n{}",
                        req.contrast_path,
                        data.contrast_sha256,
                        req.annotation_path,
                        data.annotation_sha256
                    ));
                });
        });
}
