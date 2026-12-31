//! Inspect two explicit resolutions without a catalog and hand the checked inputs to G2.

use super::{
    Arc, GeneSetInputAudit, GeneSetResolutionChoice, GentleEngine, GroupView, Operation, RwLock,
    Source, Ui, egui, group_worker, ids, mpsc, resolution_picker,
};
use gentle_protocol::gene_set_background::{
    GeneSetBackgroundReport, GeneSetContextComparison as Context, GeneSetInputIssue as Issue,
};
use std::path::{Path, PathBuf};

#[cfg(test)]
#[path = "gene_set_background_ui_tests.rs"]
mod tests;

#[derive(Clone, Default, PartialEq, Eq)]
struct Choice {
    id: String,
    path: Option<PathBuf>,
}

impl Choice {
    fn ready(&self) -> bool {
        self.path.is_some() || !self.id.is_empty()
    }

    fn source(&self) -> Result<Source, String> {
        match &self.path {
            Some(path) => read_resolution(path).map_err(|e| format!("{}: {e}", path.display())),
            None => Ok(Source::ResolutionId(self.id.clone())),
        }
    }

    fn label(&self) -> String {
        self.path
            .as_ref()
            .map_or_else(|| self.id.clone(), |p| p.display().to_string())
    }

    fn picker(&mut self, ui: &mut Ui, label: &str, choices: &[GeneSetResolutionChoice]) {
        ui.push_id(label, |ui| {
            ui.horizontal_wrapped(|ui| {
                if self.path.is_none() && !choices.is_empty() {
                    resolution_picker(ui, label, &mut self.id, choices);
                } else {
                    ui.strong(label);
                    if self.path.is_some() && ui.button("Clear file").clicked() {
                        self.path = None;
                    }
                }
                if ui
                    .button("Resolution JSON...")
                    .on_hover_text(
                        "Choose a saved gene-set resolution, not a group comparison or a project.",
                    )
                    .clicked()
                    && let Some(path) = rfd::FileDialog::new()
                        .add_filter("Gene-set resolution", &["json"])
                        .pick_file()
                {
                    self.id.clear();
                    self.path = Some(path);
                }
            });
            if let Some(path) = &self.path {
                let name = path.display().to_string();
                ui.add(egui::Label::new(&name).truncate())
                    .on_hover_text(name);
            }
        });
    }
}

fn read_resolution(path: &Path) -> Result<Source, String> {
    let bytes = std::fs::read(path).map_err(|e| e.to_string())?;
    let mut json: serde_json::Value = serde_json::from_slice(&bytes).map_err(|e| e.to_string())?;
    let mut envelope = json
        .get_mut("structuredContent")
        .map(serde_json::Value::take)
        .unwrap_or(json);
    let value = envelope
        .pointer_mut("/result/gene_set_resolution")
        .map(serde_json::Value::take)
        .unwrap_or(envelope);
    if value["schema"] != gentle_protocol::gene_sets::GENE_SET_RESOLUTION_SCHEMA {
        return Err("Expected a gentle.gene_set_resolution.v1 report".into());
    }
    serde_json::from_value(value)
        .map(Source::Report)
        .map_err(|e| e.to_string())
}

#[derive(Debug, PartialEq, Eq)]
pub(super) struct CheckedPair {
    selection: Source,
    background: Source,
    labels: [String; 2],
    report: Box<GeneSetBackgroundReport>,
    diagnostics: Vec<String>,
}

impl CheckedPair {
    fn inspect(
        engine: &Arc<RwLock<GentleEngine>>,
        choices: &[Choice; 2],
    ) -> Result<Arc<Self>, String> {
        let selection = choices[0].source().map_err(|e| format!("Selection: {e}"))?;
        let background = choices[1]
            .source()
            .map_err(|e| format!("Background: {e}"))?;
        let result = crate::background_engine::execute_read_only_operation_on_engine_snapshot(
            engine,
            Operation::InspectGeneSetBackground {
                foreground: selection.clone(),
                background: background.clone(),
            },
        )
        .map_err(|e| e.message)?;
        let report = result
            .gene_set_background
            .ok_or("No background check returned")?;
        let diagnostics = diagnostics(&report);
        Ok(Arc::new(Self {
            selection,
            background,
            labels: [choices[0].label(), choices[1].label()],
            report,
            diagnostics,
        }))
    }

    fn usable(&self) -> bool {
        self.report
            .id_overlap
            .as_ref()
            .is_some_and(|o| !o.shared_gene_ids.is_empty())
    }

    // Clone file-backed resolutions on the worker, not during a repaint. Project IDs
    // are resolved again by G2 and checked against both canonical G1 fingerprints.
    pub(super) fn operands(&self) -> (Option<Source>, Option<Source>) {
        (Some(self.selection.clone()), Some(self.background.clone()))
    }

    pub(super) fn verify(&self, actual: &GeneSetBackgroundReport) -> Result<(), String> {
        if actual != self.report.as_ref() {
            return Err("The comparison inputs changed. Check the background again.".into());
        }
        Ok(())
    }

    pub(super) fn summary(&self, ui: &mut Ui) {
        ui.strong("Using the checked selection and background");
        for (role, label) in ["Selection", "Background"].iter().zip(&self.labels) {
            ui.add(egui::Label::new(format!("{role}: {label}")).truncate())
                .on_hover_text(label);
        }
        status(ui, &self.report);
        ui.small("File inputs are the copies read during the check. Choose a catalog to compare groups. Testing for overrepresentation is optional.");
    }
}

fn issue_text(issue: &Issue) -> String {
    match issue {
        Issue::NoUsableGeneIds => "No usable gene IDs".into(),
        Issue::MissingGeneId { row, symbol } => format!("Row {row}: missing gene ID ({symbol})"),
        Issue::InvalidGeneId { row, value } => format!("Row {row}: invalid gene ID {value:?}"),
        Issue::RequestRowDifference {
            requested,
            retained,
        } => format!("{requested} requested, {retained} retained"),
        Issue::InvalidContext { row, reason } => match row {
            Some(row) => format!("Row {row}: {reason}"),
            None => reason.clone(),
        },
        Issue::MixedContexts { row } => format!("Row {row}: mixed references"),
        Issue::MissingContextField { field } => format!("Missing reference field: {field}"),
        Issue::CountMismatch {
            field,
            declared,
            observed,
        } => format!("{field}: stated {declared}, found {observed}"),
    }
}

fn diagnostics(check: &GeneSetBackgroundReport) -> Vec<String> {
    let mut lines = Vec::new();
    for (name, input) in [
        ("Selection", &check.foreground),
        ("Background", &check.background),
    ] {
        for issue in &input.issues {
            lines.push(format!("{name}: {}", issue_text(issue)));
        }
        for (id, count) in &input.duplicate_gene_ids {
            lines.push(format!("{name}: duplicate ID {id} ({count} occurrences)"));
        }
        for (query, count) in &input.duplicate_queries {
            lines.push(format!(
                "{name}: repeated query {query} ({count} occurrences)"
            ));
        }
        for row in &input.unresolved_members {
            lines.push(format!("{name}: unresolved {}: {}", row.query, row.reason));
        }
        for message in &input.warnings {
            lines.push(format!("{name}: {message}"));
        }
    }
    for (symbol, genes) in &check.ambiguous_symbols {
        lines.push(format!(
            "Ambiguous symbol {symbol}: {}",
            genes.iter().cloned().collect::<Vec<_>>().join(", ")
        ));
    }
    lines
}

fn status(ui: &mut Ui, check: &GeneSetBackgroundReport) {
    let context = match check.context_comparison {
        Context::Matching => "Reference declarations match.",
        Context::Incomplete => "Incomplete references: exact IDs only.",
        Context::Incompatible => "References or indexes differ. Overlap withheld.",
        Context::Invalid => "Invalid or mixed references. Overlap withheld.",
    };
    if check.needs_review {
        ui.colored_label(
            ui.visuals().warn_fg_color,
            format!("Review needed. {context}"),
        );
    } else {
        ui.label(context);
    }
    if let Some(o) = &check.id_overlap {
        ui.label(format!(
            "{} of {} distinct selected IDs in the background | {} outside | {} background only",
            o.shared_gene_ids.len(),
            check.foreground.distinct_gene_id_count,
            o.foreground_only_gene_ids.len(),
            o.background_only_count
        ));
    }
}

fn reference(ui: &mut Ui, role: &str, input: &GeneSetInputAudit) {
    ui.strong(format!(
        "{role}: {} distinct IDs, {} unresolved",
        input.distinct_gene_id_count,
        input.unresolved_members.len()
    ));
    if let Some(ctx) = &input.context {
        let field = |s: &Option<String>| s.clone().unwrap_or_else(|| "unknown".into());
        ui.label(format!(
            "Organism: {} | Taxon: {} | Genome: {} | Assembly: {}",
            field(&ctx.organism),
            field(&ctx.taxon_id),
            field(&ctx.genome_id),
            field(&ctx.assembly_accession)
        ));
        ui.label(format!(
            "Annotation: {} | Release: {} | Symbol namespace: {}",
            field(&ctx.annotation_source),
            field(&ctx.annotation_release),
            field(&ctx.symbol_namespace)
        ));
    } else {
        ui.label("No single reference declared.");
    }
    if let Some(i) = &input.index_evidence {
        ui.label(format!("Gene index: {}", i.gene_index_sha256));
        ui.label(format!(
            "At preparation: {}",
            i.build_gene_index_sha256.as_deref().unwrap_or("unknown")
        ));
        if let Some(hash) = &i.annotation_sha1 {
            ui.label(format!("Annotation SHA-1: {hash}"));
        }
        if let Some(hash) = &i.sequence_sha1 {
            ui.label(format!("Sequence SHA-1: {hash}"));
        }
    }
    ui.label(format!(
        "Resolution: {} | {}",
        input.resolution_id, input.resolution_sha256
    ));
}

fn result(ui: &mut Ui, pair: &CheckedPair) -> bool {
    let check = &pair.report;
    ui.separator();
    status(ui, check);
    let use_pair = ui
        .horizontal_wrapped(|ui| {
            let clicked = ui
                .add_enabled(
                    pair.usable(),
                    egui::Button::new("Use lists in Functional groups"),
                )
                .on_disabled_hover_text("Requires at least one shared gene ID.")
                .on_hover_text("Open the comparison form with both lists. No analysis starts.")
                .clicked();
            if ui.button("Copy check JSON").clicked()
                && let Ok(json) = serde_json::to_string_pretty(check)
            {
                ui.ctx().copy_text(json);
            }
            clicked
        })
        .inner;
    if let Some(o) = &check.id_overlap {
        if o.shared_gene_ids.is_empty() {
            ui.label("No shared IDs. Check the input lists before comparing groups.");
        } else if !o.foreground_only_gene_ids.is_empty() {
            ui.label(
                "Group counts will use only the shared IDs. The original lists are unchanged.",
            );
        }
        ids(
            ui,
            "Selection outside background",
            &o.foreground_only_gene_ids,
            !o.foreground_only_gene_ids.is_empty(),
        );
        ids(ui, "Shared gene IDs", &o.shared_gene_ids, false);
    }
    ids(
        ui,
        "Mapping and reference issues",
        &pair.diagnostics,
        !pair.diagnostics.is_empty(),
    );
    ui.collapsing("References and input fingerprints", |ui| {
        reference(ui, "Selection", &check.foreground);
        reference(ui, "Background", &check.background);
    });
    use_pair
}

type Outcome = Result<Arc<CheckedPair>, String>;

#[derive(Default)]
pub(super) struct CheckView {
    choices: [Choice; 2],
    pending: Option<mpsc::Receiver<Outcome>>,
    pair: Option<Arc<CheckedPair>>,
    status: String,
}

impl CheckView {
    fn reset(&mut self, message: &str) {
        self.pending = None;
        self.pair = None;
        self.status = message.into();
    }

    pub(super) fn invalidate(&mut self, new_project: bool) {
        if new_project {
            self.choices = Default::default();
        }
        if self.pending.is_some() || self.pair.is_some() {
            self.reset("Project changed. Check both lists again.");
        }
    }

    fn start(&mut self, engine: Arc<RwLock<GentleEngine>>) {
        self.reset("Checking background...");
        let choices = self.choices.clone();
        match group_worker(
            "gene-set-background",
            "Check gene list background",
            move || CheckedPair::inspect(&engine, &choices),
        ) {
            Ok(rx) => self.pending = Some(rx),
            Err(error) => self.status = format!("Could not start background check: {error}"),
        }
    }

    fn poll(&mut self) {
        let Some(rx) = &self.pending else { return };
        let outcome = match rx.try_recv() {
            Ok(outcome) => outcome,
            Err(mpsc::TryRecvError::Disconnected) => Err("Background worker disconnected.".into()),
            Err(mpsc::TryRecvError::Empty) => return,
        };
        self.finish(outcome);
    }

    fn finish(&mut self, outcome: Outcome) {
        self.reset("");
        match outcome {
            Ok(pair) => self.pair = Some(pair),
            Err(message) => self.status = message,
        }
    }
}

impl GroupView {
    fn adopt_checked(&mut self) -> bool {
        let Some(pair) = self
            .check
            .pair
            .as_ref()
            .filter(|pair| pair.usable())
            .cloned()
        else {
            return false;
        };
        if self.pending.is_some() {
            return false;
        }
        self.reset("");
        self.inputs.checked = Some(pair);
        self.inputs.foreground.clear();
        self.inputs.background.clear();
        self.inputs.limma.active = false;
        self.inputs.enrichment = false;
        true
    }

    pub(super) fn background_page(
        &mut self,
        ui: &mut Ui,
        resolutions: &[GeneSetResolutionChoice],
        engine: &Arc<RwLock<GentleEngine>>,
    ) -> bool {
        let view = &mut self.check;
        view.poll();
        if self.pending.is_some() || view.pending.is_some() {
            ui.ctx()
                .request_repaint_after(std::time::Duration::from_millis(100));
        }
        if view.pending.is_some()
            && ui
                .button("Stop waiting")
                .on_hover_text(
                    "Discard the result; the read-only check may finish in the background.",
                )
                .clicked()
        {
            view.reset("Stopped waiting.");
        }
        if self.pending.is_some() {
            ui.label(
                "A group comparison is running. Finish or stop waiting in Functional groups first.",
            );
        }
        let enabled = self.pending.is_none() && view.pending.is_none();
        let use_pair = egui::ScrollArea::vertical()
            .id_salt("background_check_page")
            .auto_shrink([false, false])
            .show(ui, |ui| {
                ui.label("Does the background include your selected genes?");
                ui.small(
                    "Choose all genes eligible for selection, not the entire genome by default. \
                     This check compares IDs and references only; it does not test enrichment.",
                );
                ui.add_enabled_ui(enabled, |ui| {
                    let before = view.choices.clone();
                    view.choices[0].picker(ui, "Selection", resolutions);
                    view.choices[1].picker(ui, "Background", resolutions);
                    if before != view.choices {
                        view.reset("");
                    }
                    if ui
                        .add_enabled(
                            view.choices.iter().all(Choice::ready),
                            egui::Button::new("Check background"),
                        )
                        .clicked()
                    {
                        view.start(engine.clone());
                        ui.ctx().request_repaint();
                    }
                });
                if !view.status.is_empty() {
                    ui.label(&view.status);
                }
                view.pair
                    .as_deref()
                    .is_some_and(|pair| ui.add_enabled_ui(enabled, |ui| result(ui, pair)).inner)
            })
            .inner;
        if view.pair.is_none() && self.inputs.checked.take().is_some() {
            self.reset("Background inputs changed. Check both lists again.");
        }
        use_pair && self.adopt_checked()
    }
}
