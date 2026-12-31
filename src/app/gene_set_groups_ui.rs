//! Read-only group comparison. Display G2 counts and optional G3 results from the engine.

use super::*;
use gentle_protocol::gene_set_background::{GeneSetBackgroundSource as Source, GeneSetInputAudit};
use gentle_protocol::gene_set_groups::{
    GeneSetEnrichmentMethod, GeneSetEnrichmentRow, GeneSetEnrichmentStatus,
    GeneSetGroupCatalog, GeneSetGroupFormat, GeneSetGroupRow, GeneSetGroupStatus as Status,
    GeneSetGroupsReport, GeneSetMemberKind,
};

type Outcome = Result<Box<GeneSetGroupsReport>, String>;

#[path = "gene_set_background_ui.rs"]
mod background;
#[path = "gene_set_limma_ui.rs"]
mod limma;

#[derive(Default, Clone, PartialEq, Eq)]
struct Inputs {
    limma: limma::Form,
    foreground: String,
    background: String,
    checked: Option<Arc<background::CheckedPair>>,
    path: String,
    provider: String,
    version: String,
    kind: Option<GeneSetMemberKind>,
    genome: String,
    namespace: String,
    enrichment: bool,
}

#[derive(Default)]
pub(super) struct GroupView {
    project: Option<(u64, u64)>,
    check: Box<background::CheckView>,
    inputs: Inputs,
    pending: Option<mpsc::Receiver<Outcome>>,
    report: Option<Arc<GeneSetGroupsReport>>,
    selected: usize,
    status: String,
}

pub(super) fn group_worker<T: Send + 'static>(
    name: &'static str,
    activity: &'static str,
    work: impl FnOnce() -> T + Send + 'static,
) -> std::io::Result<mpsc::Receiver<T>> {
    let (sender, receiver) = mpsc::channel();
    // Native launches do not inherit Cargo's stack setting for engine dispatch.
    std::thread::Builder::new()
        .name(name.into())
        .stack_size(16 * 1024 * 1024)
        .spawn(move || {
            let _frame = runtime_status_registry().push_with_detail(
                RuntimeStatusFrameKind::BackgroundJob,
                activity,
                None,
            );
            let _ = sender.send(work());
        })?;
    Ok(receiver)
}

impl GroupView {
    pub(super) fn bind_project(&mut self, instance: u64, revision: u64) {
        if let Some((previous, old_revision)) = self.project
            && (previous, old_revision) != (instance, revision)
        {
            self.check.invalidate(previous != instance);
            let was_checked = self.inputs.checked.take().is_some();
            if previous != instance {
                self.inputs = Inputs::default();
            }
            if was_checked {
                self.reset("Project changed. Check both lists again.");
            } else if self.pending.is_some() || self.report.is_some() {
                self.reset("Project changed. Reopen the report or compare again.");
            }
        }
        self.project = Some((instance, revision));
    }

    fn reset(&mut self, message: &str) {
        self.pending = None;
        self.report = None;
        self.selected = 0;
        self.status = message.into();
    }

    fn start(&mut self, work: impl FnOnce() -> Outcome + Send + 'static) {
        self.reset("Loading group comparison...");
        match group_worker("gene-set-group-comparison", "Compare gene groups", work) {
            Ok(receiver) => self.pending = Some(receiver),
            Err(error) => self.status = format!("Could not start group comparison: {error}"),
        }
    }

    fn start_comparison(
        &mut self,
        engine: Arc<RwLock<GentleEngine>>,
        build: impl FnOnce() -> Operation + Send + 'static,
    ) {
        let checked = self.inputs.checked.clone();
        self.start(move || {
            let report = crate::background_engine::execute_read_only_operation_on_engine_snapshot(
                &engine, build(),
            )
            .map_err(|error| error.message)?
            .gene_set_groups
            .ok_or_else(|| "No comparison returned".to_owned())?;
            if let Some(pair) = checked {
                pair.verify(&report.background_check)?;
            }
            Ok(report)
        });
    }

    fn start_from_form(
        &mut self,
        engine: Arc<RwLock<GentleEngine>>,
        resolve: &GeneSetResolveFormState,
    ) {
        let form = self.inputs.clone();
        let limma = if form.limma.active {
            let Some(request) = limma::request(&form, resolve) else {
                return;
            };
            Some(Box::new(request))
        } else {
            None
        };
        let with_catalog = !form.limma.active || form.limma.with_catalog;
        let genome_id = optional_trimmed(&form.genome);
        let catalog = with_catalog.then(|| {
            Box::new(GeneSetGroupCatalog {
                path: form.path,
                provider_id: form.provider,
                provider_version: form.version,
                member_kind: form.kind.expect("validated catalog member kind"),
                genome_catalog_path: genome_id.as_ref().and_then(|_| {
                    optional_trimmed(&resolve.genome_catalog_path)
                }),
                cache_dir: genome_id
                    .as_ref()
                    .and_then(|_| optional_trimmed(&resolve.cache_dir)),
                genome_id,
                organism: None,
                taxon_id: None,
                symbol_namespace: optional_trimmed(&form.namespace),
                list_ids: vec![],
            })
        });
        self.start_comparison(engine, move || {
            let (foreground, background) = if let Some(pair) = form.checked {
                pair.operands()
            } else {
                (
                    limma.is_none().then(|| Source::ResolutionId(form.foreground)),
                    limma.is_none().then(|| Source::ResolutionId(form.background)),
                )
            };
            Operation::InspectGeneSetGroups {
                foreground,
                background,
                limma,
                groups: vec![],
                catalog,
                enrichment: (with_catalog && form.enrichment)
                    .then_some(GeneSetEnrichmentMethod::HypergeometricBh),
                format: if with_catalog {
                    GeneSetGroupFormat::Tsv
                } else {
                    GeneSetGroupFormat::Json
                },
            }
        });
    }

    fn poll(&mut self) {
        let Some(rx) = &self.pending else { return };
        let result = match rx.try_recv() {
            Ok(result) => result,
            Err(mpsc::TryRecvError::Disconnected) => Err("Comparison worker disconnected".into()),
            Err(mpsc::TryRecvError::Empty) => return,
        };
        self.reset("");
        match result {
            Ok(report) => self.report = Some(Arc::from(report)),
            Err(message) => self.status = message,
        }
    }
}

fn read_report(path: &std::path::Path) -> Outcome {
    let bytes = std::fs::read(path).map_err(|e| e.to_string())?;
    GentleEngine::decode_group_report(&bytes)
}

fn resolution_picker(
    ui: &mut Ui,
    label: &str,
    id: &mut String,
    choices: &[GeneSetResolutionChoice],
) {
    ui.label(label);
    egui::ComboBox::from_id_salt(label)
        .width(200.0)
        .selected_text(if id.is_empty() {
            "Choose a gene set"
        } else {
            id.as_str()
        })
        .show_ui(ui, |ui| {
            for choice in choices {
                ui.selectable_value(
                    id,
                    choice.report_id.clone(),
                    format!(
                        "{} ({})",
                        choice.report_id, choice.report.resolved_member_count
                    ),
                );
            }
        });
}

fn catalog_form(
    ui: &mut Ui,
    form: &mut Inputs,
    resolutions: &[GeneSetResolutionChoice],
    source: &GeneSetResolveFormState,
) -> bool {
    if let Some(pair) = &form.checked {
        pair.summary(ui);
        if ui.button("Change lists").clicked() {
            form.checked = None;
            return false;
        }
    } else if resolutions.is_empty() {
        form.limma.active = true;
    } else {
        ui.horizontal_wrapped(|ui| {
            ui.selectable_value(&mut form.limma.active, false, "Project lists");
            ui.selectable_value(&mut form.limma.active, true, "Local limma contrast");
        });
    }
    if form.limma.active {
        limma::inputs(ui, &mut form.limma);
    } else if form.checked.is_none() {
        ui.horizontal_wrapped(|ui| {
            resolution_picker(ui, "Selection", &mut form.foreground, resolutions);
            resolution_picker(ui, "Background", &mut form.background, resolutions);
        });
    }
    let catalog = !form.limma.active || form.limma.with_catalog;
    if catalog {
        ui.horizontal_wrapped(|ui| {
            if ui.button("Catalog...").clicked()
                && let Some(path) = rfd::FileDialog::new()
                    .add_filter("Functional groups", &["gmt", "csv", "tsv", "json"])
                    .pick_file()
            {
                form.path = path.display().to_string();
            }
            ui.add(egui::TextEdit::singleline(&mut form.path).hint_text("Local file"));
            ui.selectable_value(&mut form.kind, Some(GeneSetMemberKind::GeneId), "Gene IDs");
            ui.selectable_value(&mut form.kind, Some(GeneSetMemberKind::Symbol), "Symbols");
        });
    }
    ui.horizontal_wrapped(|ui| {
        for (name, value) in [
            ("Provider", &mut form.provider),
            ("Version", &mut form.version),
            ("Genome", &mut form.genome),
            ("Namespace", &mut form.namespace),
        ] {
            if !catalog && name != "Genome" {
                continue;
            }
            ui.label(name);
            ui.add(egui::TextEdit::singleline(value).desired_width(126.0));
        }
    });
    if !form.genome.is_empty() {
        ui.small(format!(
            "Paths from Resolve new set: catalog: {} · cache: {}",
            optional_trimmed(&source.genome_catalog_path)
                .as_deref()
                .unwrap_or("default"),
            optional_trimmed(&source.cache_dir)
                .as_deref()
                .unwrap_or("default")
        ));
    }
    let sources_ready = if form.limma.active {
        limma::request(form, source).is_some()
    } else {
        form.checked.is_some()
            || (!form.foreground.trim().is_empty() && !form.background.trim().is_empty())
    };
    let ready = sources_ready
        && (!catalog
            || ([&form.path, &form.provider, &form.version]
                .iter()
                .all(|s| !s.trim().is_empty())
                && form.kind.is_some()
                && (form.kind != Some(GeneSetMemberKind::Symbol)
                    || !form.genome.trim().is_empty())));
    if catalog {
        ui.checkbox(&mut form.enrichment, "Test for overrepresentation (one-sided, BH correction)")
        .on_hover_text("Use all genes eligible for selection as background. Choose groups before looking at hits. All requested groups count toward the correction.");
    }
    ui.horizontal_wrapped(|ui| {
        let run = ui
            .add_enabled(
                ready,
                egui::Button::new(if catalog {
                    "Compare groups"
                } else {
                    "Inspect selection"
                }),
            )
            .clicked();
        ui.small("Symbols require a prepared genome. Use the same reference as both lists.");
        run
    })
    .inner
}

fn group_page() -> egui::ScrollArea {
    egui::ScrollArea::vertical()
        .id_salt("functional_group_body")
        .auto_shrink([false, false])
}

impl GENtleApp {
    pub(super) fn render_gene_set_background(&mut self, ui: &mut Ui) {
        let inspector = &mut self.gene_set_inspector;
        let view = &mut inspector.groups;
        // A comparison started on the other tab may have finished while it was hidden.
        view.poll();
        if view.background_page(ui, &inspector.resolutions, &self.engine) {
            inspector.mode = GeneSetInspectorMode::FunctionalGroups;
        }
    }

    pub(super) fn render_functional_groups(&mut self, ui: &mut Ui) {
        let view = &mut self.gene_set_inspector.groups;
        view.poll();
        let running = view.pending.is_some();
        let mut open = None;
        ui.horizontal_wrapped(|ui| {
            if ui
                .add_enabled(!running, egui::Button::new("Open group report..."))
                .clicked()
            {
                open = rfd::FileDialog::new()
                    .add_filter("Group comparison", &["json"])
                    .pick_file();
            }
            if running
                && ui
                    .button("Stop waiting")
                    .on_hover_text(
                        "Ignore the result; the read-only worker may finish in the background.",
                    )
                    .clicked()
            {
                view.reset("Stopped waiting.");
            }
            ui.small("Counts within the supplied background. Statistical testing is optional.");
        });
        group_page().show(ui, |ui| self.render_group_body(ui, open));
    }

    fn render_group_body(&mut self, ui: &mut Ui, open: Option<std::path::PathBuf>) {
        let inspector = &mut self.gene_set_inspector;
        let view = &mut inspector.groups;
        let running = view.pending.is_some();
        let mut compare = false;
        {
            let before = view.inputs.clone();
            egui::CollapsingHeader::new("Compare gene lists or inspect a local limma contrast")
                .id_salt((
                    "group_catalog_form",
                    view.report.is_some(),
                    view.inputs.checked.is_some(),
                ))
                .default_open(view.report.is_none())
                .show(ui, |ui| {
                    ui.add_enabled_ui(!running, |ui| {
                        compare = catalog_form(
                            ui,
                            &mut view.inputs,
                            &inspector.resolutions,
                            &inspector.resolve_form,
                        );
                    });
                });
            if view.inputs != before {
                view.reset("");
            }
        }
        if let Some(path) = open {
            view.inputs.checked = None;
            view.start(move || read_report(&path));
        } else if compare {
            view.start_from_form(self.engine.clone(), &inspector.resolve_form);
        }
        if view.pending.is_some() {
            ui.ctx()
                .request_repaint_after(std::time::Duration::from_millis(100));
        }
        if !view.status.is_empty() {
            ui.label(&view.status);
        }
        if let Some(report) = &view.report {
            if ui
                .add_enabled(
                    !report.groups.is_empty() && inspector.heatmap.can_add(),
                    egui::Button::new("Add to heatmap"),
                )
                .on_hover_text("Keep this result as a column, then rename it or add another comparison.")
                .on_disabled_hover_text("Requires named groups and room in an idle heatmap (64 columns maximum).")
                .clicked()
            {
                inspector.heatmap.add_report(report.clone());
                inspector.mode = GeneSetInspectorMode::Heatmap;
                ui.ctx().request_repaint();
            }
            comparison(ui, report, &mut view.selected);
        }
    }
}

fn explanation(status: Status) -> &'static str {
    match status {
        Status::Compared => "Matching references",
        Status::IdOnly => "IDs only: incomplete reference evidence",
        Status::InvalidContext => "Invalid or mixed references",
        Status::IncompatibleContext => "References differ",
        Status::NoUsableBackgroundIds => "No usable background IDs",
        Status::NoUsableForegroundIds => "No usable selection IDs",
        Status::NoForegroundInBackground => "No selected IDs in the background",
        Status::NoUsableGroupIds => "No usable group IDs",
    }
}

fn compact_number(value: f64) -> String {
    if value == 0.0 {
        return "0".into();
    }
    if !(0.001..10_000.0).contains(&value) {
        return format!("{value:.3e}");
    }
    format!("{value:.4}")
        .trim_end_matches('0')
        .trim_end_matches('.')
        .into()
}

fn probability(value: Option<f64>, log10: f64) -> String {
    match value {
        Some(p) => compact_number(p),
        None => format!("10^({log10:.2})"),
    }
}

fn test_caption(test: &GeneSetEnrichmentRow) -> String {
    if let Some(stats) = &test.statistics {
        return format!(
            "BH-adjusted p: {}",
            probability(stats.adjusted_p_value, stats.log10_adjusted_p_value)
        );
    }
    let reason = match test.status {
        GeneSetEnrichmentStatus::IdOnly => "incomplete reference evidence",
        GeneSetEnrichmentStatus::NoCounts => "no comparable counts",
        GeneSetEnrichmentStatus::ReviewRequired => "review input mappings and exclusions",
        GeneSetEnrichmentStatus::NoContrast => "no variation in group or selection membership",
        GeneSetEnrichmentStatus::Tested => "missing statistics",
    };
    format!("Not tested: {reason}")
}

fn overview(ui: &mut Ui, report: &GeneSetGroupsReport, selected: &mut usize, height: f32) {
    ui.strong("Group  /  selection  /  background");
    let lines = if report.enrichment.is_some() {
        4.0
    } else {
        3.0
    };
    let row_height =
        lines * ui.spacing().interact_size.y + (lines - 1.0) * ui.spacing().item_spacing.y;
    egui::ScrollArea::vertical()
        .id_salt("group_overview")
        .max_height(height)
        .show_rows(ui, row_height, report.groups.len(), |ui, range| {
            for i in range {
                let row = &report.groups[i];
                ui.allocate_ui(egui::vec2(ui.available_width(), row_height), |ui| {
                    ui.set_min_height(row_height);
                    if ui
                        .add(egui::Button::selectable(*selected == i, &row.label).truncate())
                        .on_hover_text(&row.label)
                        .clicked()
                    {
                        *selected = i;
                    }
                    if let Some(o) = &row.overlap {
                        ui.columns(2, |cols| {
                            for (column, hits, total) in [
                                (0, o.foreground_hits, o.foreground_total),
                                (1, o.background_hits, o.background_total),
                            ] {
                                let bar = egui::ProgressBar::new(hits as f32 / total as f32)
                                    .text(format!("{hits} / {total}"));
                                if cols[column]
                                    .add(bar)
                                    .interact(egui::Sense::click())
                                    .clicked()
                                {
                                    *selected = i;
                                }
                            }
                        });
                    }
                    let status = explanation(row.status);
                    let caption = if row.status == Status::Compared && !row.needs_review {
                        egui::RichText::new(status).small()
                    } else {
                        egui::RichText::new(format!("Review: {status}")).strong()
                    };
                    ui.add(egui::Label::new(caption).truncate())
                        .on_hover_text(status);
                    if let Some(test) = &row.enrichment {
                        let label = test_caption(test);
                        ui.add(egui::Label::new(&label).truncate())
                            .on_hover_text(label);
                    }
                });
            }
        });
}

fn ids(ui: &mut Ui, label: &str, genes: &[String], expanded: bool) {
    egui::CollapsingHeader::new(format!("{label} ({})", genes.len()))
        .default_open(expanded)
        .show(ui, |ui| {
            let line = ui.text_style_height(&egui::TextStyle::Monospace);
            egui::ScrollArea::vertical()
                .id_salt(label)
                .max_height(180.0)
                .show_rows(ui, line, genes.len(), |ui, range| {
                    for gene in &genes[range] {
                        ui.add(egui::Label::new(egui::RichText::new(gene).monospace()).truncate())
                            .on_hover_text(gene);
                    }
                });
        });
}

fn audit(ui: &mut Ui, name: &str, input: &GeneSetInputAudit) {
    ui.collapsing(
        format!("{name}: {} unresolved", input.unresolved_members.len()),
        |ui| {
            if let Some(ctx) = &input.context {
                ui.label(format!(
                    "Genome: {} · Assembly: {} · Annotation release: {}",
                    ctx.genome_id.as_deref().unwrap_or("unknown"),
                    ctx.assembly_accession.as_deref().unwrap_or("unknown"),
                    ctx.annotation_release.as_deref().unwrap_or("unknown")
                ));
            }
            if let Some(index) = &input.index_evidence {
                if index.build_gene_index_sha256.is_none() {
                    ui.strong("Index checksum at preparation unknown");
                }
                ui.monospace(&index.gene_index_sha256);
            }
            for row in &input.unresolved_members {
                ui.label(format!("{}: {}", row.query, row.reason));
            }
            for message in &input.warnings {
                ui.label(message);
            }
            ui.collapsing(format!("{name} audit JSON"), |ui| {
                if let Ok(json) = serde_json::to_string_pretty(input) {
                    ui.monospace(json);
                }
            });
        },
    );
}

fn detail(ui: &mut Ui, report: &GeneSetGroupsReport, row: &GeneSetGroupRow, height: f32) {
    egui::ScrollArea::vertical()
        .id_salt(("group_details", &row.label))
        .max_height(height)
        .show(ui, |ui| {
            ui.heading(&row.label);
            ui.strong(explanation(row.status));
            if let Some(o) = &row.overlap {
                ui.label(format!(
                    "Selection: {} of {} · Background: {} of {}",
                    o.foreground_hits, o.foreground_total, o.background_hits, o.background_total
                ));
            } else {
                ui.label("No counts available. This is not a zero-hit result.");
            }
            if let Some(test) = &row.enrichment {
                ui.strong(test_caption(test));
                if let Some(stats) = &test.statistics {
                    ui.label(format!(
                        "Expected hits: {} · Observed / expected: {}",
                        compact_number(stats.expected_hits),
                        compact_number(stats.fold_enrichment)
                    ));
                    ui.label(format!(
                        "One-sided p: {}",
                        probability(stats.p_value, stats.log10_p_value)
                    ));
                }
            }
            if let Some(p) = &row.group.producer {
                ui.label(format!(
                    "{} · {}",
                    p.provider_id,
                    p.provider_version.as_deref().unwrap_or("version unknown")
                ));
            }
            if let Some(catalog) = &report.catalog {
                ui.label(match catalog.member_kind {
                    GeneSetMemberKind::GeneId => "Catalog entries: gene IDs",
                    GeneSetMemberKind::Symbol => "Catalog entries: gene symbols",
                })
                .on_hover_text(&catalog.path);
            }
            if let Some(q) = &row.query_metadata {
                if let Some(label) = &q.query_label {
                    ui.label(label);
                }
                ui.small(&q.query_kind);
            }
            if let Some(o) = &row.overlap {
                ids(ui, "Selected hits", &o.foreground_hit_gene_ids, true);
                ids(
                    ui,
                    "Selected non-hits",
                    &o.foreground_non_hit_gene_ids,
                    false,
                );
                ids(ui, "Background hits", &o.background_hit_gene_ids, false);
                ids(
                    ui,
                    "Group outside background",
                    &o.group_outside_background_gene_ids,
                    false,
                );
            }
            let check = &report.background_check;
            if let Some(overlap) = &check.id_overlap {
                ids(
                    ui,
                    "Selection outside background",
                    &overlap.foreground_only_gene_ids,
                    false,
                );
            }
            for (name, values) in &row.ambiguous_symbols {
                ui.label(format!("Ambiguous symbol {name}: {values:?}"));
            }
            audit(ui, "Group", &row.group);
            audit(ui, "Selection", &check.foreground);
            audit(ui, "Background", &check.background);
        });
}

fn side_by_side(width: f32) -> bool {
    width >= 820.0
}

fn comparison(ui: &mut Ui, report: &GeneSetGroupsReport, selected: &mut usize) {
    ui.separator();
    ui.horizontal_wrapped(|ui| {
        let check = &report.background_check;
        if report.limma.is_none() {
            ui.label(format!(
                "Selection: {} · Background: {}",
                check.foreground.resolution_id, check.background.resolution_id
            ));
        }
        if ui.button("Copy JSON").clicked()
            && let Ok(json) = serde_json::to_string_pretty(report)
        {
            ui.ctx().copy_text(json);
        }
        if let Some(tsv) = &report.tsv
            && ui.button("Copy TSV").clicked()
        {
            ui.ctx().copy_text(tsv.clone());
        }
    });
    if let Some(data) = &report.limma {
        limma::evidence(ui, report, data);
        if report.groups.is_empty() {
            return;
        }
    }
    if let Some(summary) = &report.enrichment {
        ui.small(format!(
            "Overrepresentation: {}/{} groups tested · Hypergeometric upper tail · Benjamini-Hochberg across all {} requested groups",
            summary.tested_count, summary.family_size, summary.family_size
        )).on_hover_text("Association with the selection, not evidence of pathway activation or causation.");
    } else {
        ui.small("Counts only. No statistical test requested.");
    }
    let height = (ui.available_height() - 34.0).max(160.0);
    if side_by_side(ui.available_width()) {
        ui.columns(2, |columns| {
            overview(&mut columns[0], report, selected, height);
            detail(&mut columns[1], report, &report.groups[*selected], height);
        });
    } else {
        overview(ui, report, selected, height * 0.45);
        ui.separator();
        detail(ui, report, &report.groups[*selected], height * 0.55);
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use gentle_protocol::gene_set_groups::GeneSetGroup;

    fn example_inputs() -> (Source, Vec<GeneSetGroup>) {
        let operand = |id: Option<&str>| {
            serde_json::from_value::<Source>(serde_json::json!({"report":{
                "schema":"gentle.gene_set_resolution.v1",
                "request":{"source_kind":"explicit_members","members":["query"]},
                "requested_member_count":1,"resolved_member_count":1,
                "resolved_members":[{"gene_id":id,"symbol":"example"}]
            }}))
            .unwrap()
        };
        let groups = [Some("G"), Some("Z"), None]
            .into_iter()
            .enumerate()
            .map(|(i, id)| GeneSetGroup {
                label: format!("Group {i}"),
                source: operand(id),
            })
            .collect::<Vec<_>>();
        (operand(Some("G")), groups)
    }

    fn example_report() -> GeneSetGroupsReport {
        let (source, groups) = example_inputs();
        crate::engine::GentleEngine::new()
            .inspect_gene_set_groups(&source, &source, &groups, GeneSetGroupFormat::Tsv)
            .unwrap()
    }

    #[test]
    fn gene_set_groups_inspector_worker_dispatches_on_a_read_only_snapshot() {
        let engine = Arc::new(RwLock::new(GentleEngine::new()));
        let revision = engine.read().unwrap().execution_revision();
        let mut view = GroupView::default();
        view.start_comparison(engine.clone(), || {
            let (source, groups) = example_inputs();
            Operation::InspectGeneSetGroups {
                foreground: Some(source.clone()),
                background: Some(source),
                groups,
                catalog: None,
                limma: None,
                enrichment: None,
                format: GeneSetGroupFormat::Tsv,
            }
        });
        let report = view
            .pending
            .take()
            .expect("comparison worker")
            .recv_timeout(std::time::Duration::from_secs(30))
            .expect("worker response")
            .expect("group comparison");
        assert_eq!(*report, example_report());
        assert_eq!(engine.read().unwrap().execution_revision(), revision);
    }

    #[test]
    fn gene_set_groups_inspector_keeps_hit_zero_and_unavailable_distinct() {
        let mut report = example_report();
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("groups.json");
        let write = |v| std::fs::write(&path, serde_json::to_vec(&v).unwrap()).unwrap();
        write(serde_json::json!({"result":{"gene_set_groups":report}}));
        let opened = read_report(&path).unwrap();
        assert_eq!(*opened, report);
        assert_eq!(opened.groups[0].status, Status::IdOnly);
        assert_eq!(
            opened.groups[0].overlap.as_ref().unwrap().foreground_hits,
            1
        );
        assert_eq!(
            opened.groups[1].overlap.as_ref().unwrap().foreground_hits,
            0
        );
        assert_eq!(opened.groups[2].status, Status::NoUsableGroupIds);
        assert!(opened.groups[2].overlap.is_none());
        write(serde_json::json!(report));
        assert_eq!(read_report(&path).unwrap(), opened);
        report.groups[1].overlap.as_mut().unwrap().foreground_total = 0;
        write(serde_json::json!(report));
        assert!(read_report(&path).is_err());
    }

    #[test]
    fn gene_set_groups_inspector_reopens_enrichment_and_rejects_changed_probabilities() {
        let operand = |ids: &[&str]| {
            serde_json::from_value::<Source>(serde_json::json!({"report":{
                "schema":"gentle.gene_set_resolution.v1",
                "contexts":[{"context_id":"ref","annotation_source":"toy","annotation_release":"1",
                    "assembly_accession":"example.1","organism":"synthetic"}],
                "default_context_id":"ref",
                "request":{"source_kind":"explicit_members","members":ids},
                "requested_member_count":ids.len(),"resolved_member_count":ids.len(),
                "resolved_members":ids.iter().map(|id| serde_json::json!({"gene_id":id})).collect::<Vec<_>>()
            }})).unwrap()
        };
        let groups = [
            GeneSetGroup {
                label: "Hit".into(),
                source: operand(&["A"]),
            },
            GeneSetGroup {
                label: "Outside".into(),
                source: operand(&["X"]),
            },
        ];
        let report = crate::engine::GentleEngine::new()
            .compare_gene_set_groups(
                &operand(&["A"]),
                &operand(&["A", "B", "C", "D"]),
                &groups,
                None,
                Some(GeneSetEnrichmentMethod::HypergeometricBh),
                GeneSetGroupFormat::Json,
            )
            .unwrap();
        let dir = tempfile::tempdir().unwrap();
        let file = dir.path().join("enrichment.json");
        std::fs::write(&file, serde_json::to_vec(&report).unwrap()).unwrap();
        let opened = read_report(&file).unwrap();
        assert!(
            test_caption(opened.groups[0].enrichment.as_ref().unwrap())
                .starts_with("BH-adjusted p:")
        );
        assert!(
            test_caption(opened.groups[1].enrichment.as_ref().unwrap()).starts_with("Not tested:")
        );
        let mut changed = serde_json::to_value(report).unwrap();
        changed["groups"][0]["enrichment"]["statistics"]["p_value"] = serde_json::json!(0.001);
        std::fs::write(&file, serde_json::to_vec(&changed).unwrap()).unwrap();
        assert!(read_report(&file).is_err());
    }

    #[test]
    fn gene_set_groups_limma_inspector_reopens_without_sources_and_checks_selection() {
        let dir = tempfile::tempdir().unwrap();
        let fit = dir.path().join("fit.tsv");
        let map = dir.path().join("annotation.tsv");
        let file = dir.path().join("audit.json");
        std::fs::write(
            &fit,
            "feature_id\tlogFC\tadj.P.Val\na\t2\t0.01\nb\t0\t0.9\n",
        )
        .unwrap();
        std::fs::write(&map, "feature_id\tgene_id\na\tA\nb\tB\n").unwrap();
        let op = serde_json::from_value(serde_json::json!({"InspectGeneSetGroups":{
            "limma":{"contrast_path":fit,"annotation_path":map,"contrast":"A-B",
              "gene_column":"gene_id","direction":"up","min_abs_logfc":1,"max_adj_p":0.05}
        }}))
        .unwrap();
        let report = crate::engine::GentleEngine::new()
            .inspect_group_request(&op)
            .unwrap();
        std::fs::remove_file(fit).unwrap();
        std::fs::remove_file(map).unwrap();
        let mut saved = serde_json::json!({"result":{"gene_set_groups":report}});
        std::fs::write(&file, serde_json::to_vec(&saved).unwrap()).unwrap();
        let opened = read_report(&file).unwrap();
        assert!(opened.groups.is_empty());
        let ctx = egui::Context::default();
        ctx.begin_pass(egui::RawInput {
            screen_rect: Some(egui::Rect::from_min_size(
                egui::Pos2::ZERO,
                egui::vec2(640.0, 720.0),
            )),
            ..Default::default()
        });
        let mut selected = 0;
        crate::egui_compat::show_central_panel_for_test_context(
            &ctx,
            egui::CentralPanel::default(),
            |ui| comparison(ui, &opened, &mut selected),
        );
        let mut texts = Vec::new();
        for shape in crate::egui_compat::end_test_pass(&ctx).shapes {
            crate::app::tests::collect_rendered_text_from_shape(&shape.shape, &mut texts);
        }
        assert!(
            texts.iter().any(|s| s.contains("1 of 2 genes selected")),
            "{texts:?}"
        );
        for (field, value) in [("direction", "down"), ("contrast", "unrelated")] {
            let mut changed = saved.clone();
            changed["result"]["gene_set_groups"]["limma"]["request"][field] =
                serde_json::json!(value);
            std::fs::write(&file, serde_json::to_vec(&changed).unwrap()).unwrap();
            assert!(read_report(&file).is_err());
        }
        saved["result"]["gene_set_groups"]["limma"]["features"][0]["log_fc"] =
            serde_json::json!(-2);
        std::fs::write(&file, serde_json::to_vec(&saved).unwrap()).unwrap();
        assert!(read_report(&file).is_err());
    }

    #[test]
    fn gene_set_groups_inspector_scrolls_past_expanded_inputs_to_details() {
        let report = example_report();
        let mut inputs = Inputs::default();
        inputs.limma.with_catalog = true;
        let source = GeneSetResolveFormState::default();
        for size in [egui::vec2(800.0, 600.0), egui::vec2(1280.0, 800.0)] {
            let ctx = egui::Context::default();
            let mut offset = 0.0;
            for at_bottom in [false, true] {
                ctx.begin_pass(egui::RawInput {
                    screen_rect: Some(egui::Rect::from_min_size(egui::Pos2::ZERO, size)),
                    ..Default::default()
                });
                let page = crate::egui_compat::show_central_panel_for_test_context(
                    &ctx,
                    egui::CentralPanel::default(),
                    |ui| {
                        ui.add_space(135.0); // Inspector header and toolbar
                        group_page().vertical_scroll_offset(offset).show(ui, |ui| {
                            catalog_form(ui, &mut inputs, &[], &source);
                            ui.add_space(310.0); // Expanded measurement evidence
                            comparison(ui, &report, &mut 0);
                            ui.min_rect().bottom()
                        })
                    },
                )
                .inner;
                let _ = crate::egui_compat::end_test_pass(&ctx);
                assert_eq!(page.inner <= page.inner_rect.bottom() + 1.0, at_bottom);
                offset = page.content_size.y - page.inner_rect.height();
                assert!(offset > 0.0);
            }
        }
    }

    #[test]
    fn gene_set_groups_inspector_updates_details_on_wide_and_narrow_views() {
        let report = example_report();
        for width in [600.0, 1100.0] {
            let ctx = egui::Context::default();
            for mut selected in [0, 1, 2, 0] {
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
                    |ui| comparison(ui, &report, &mut selected),
                );
                let mut texts = Vec::new();
                for shape in crate::egui_compat::end_test_pass(&ctx).shapes {
                    crate::app::tests::collect_rendered_text_from_shape(&shape.shape, &mut texts);
                }
                for group in &report.groups {
                    assert!(texts.contains(&group.label), "{texts:?}");
                }
                let visible = |prefix: &str| texts.iter().any(|text| text.starts_with(prefix));
                assert_eq!(visible("Selection: 1 of 1"), selected == 0, "{texts:?}");
                assert_eq!(visible("Selection: 0 of 1"), selected == 1, "{texts:?}");
                assert_eq!(visible("No counts available."), selected == 2, "{texts:?}");
                assert_eq!(visible("IDs only:"), selected != 2, "{texts:?}");
            }
        }
    }

    #[test]
    fn gene_set_groups_inspector_discards_stale_results_without_losing_same_project_inputs() {
        let mut view = GroupView::default();
        view.bind_project(1, 0);
        view.inputs.foreground = "A".into();
        let (sender, receiver) = mpsc::channel();
        view.pending = Some(receiver);
        view.selected = 2;
        view.bind_project(1, 0);
        assert!(view.pending.is_some());
        view.bind_project(1, 1);
        assert!(sender.send(Err("late".into())).is_err());
        assert_eq!(view.selected, 0);
        assert_eq!(view.inputs.foreground, "A");
        view.bind_project(2, 1);
        assert!(view.inputs.foreground.is_empty());
        assert!(!side_by_side(600.0));
        assert!(side_by_side(1100.0));
    }
}
