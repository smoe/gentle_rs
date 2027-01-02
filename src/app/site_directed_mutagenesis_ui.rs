//! Native specialist for QuikChange-style single-base plasmid mutagenesis.

use super::*;
use crate::engine::protocol::{CandidateListDisclosure, MutagenicPrimerPair};
use crate::engine::{
    MethylationApplicability, Operation, SiteDirectedMutagenesisConstraints,
    SiteDirectedMutagenesisReport, SynonymousScreeningMarkerPolicy,
    SynonymousScreeningMarkerSelection,
};
use crate::quikchange_cartoon::{QuikChangeCartoonTarget, project_quikchange_cartoon};

#[derive(Clone, Debug)]
pub(super) struct SiteDirectedMutagenesisUiState {
    pub(super) open: bool,
    template_seq_id: String,
    position_1based: String,
    reference_base: Option<char>,
    desired_base: char,
    constraints: SiteDirectedMutagenesisConstraints,
    diagnostic_enzymes: String,
    marker_search_enabled: bool,
    marker_max_distance_bp: usize,
    marker_max_candidates: usize,
    selected_marker_rank: Option<usize>,
    output_id: String,
    preview: Option<SiteDirectedMutagenesisReport>,
    preview_candidate_limit: Option<usize>,
    preview_signature: Option<String>,
    preview_mutation_revision: Option<u64>,
    preview_template_sha256: Option<String>,
    status: String,
    applied_signature: Option<String>,
    return_viewport: Option<ViewportId>,
}

fn capture_mutagenesis(
    _response: &egui::Response,
    _id: &str,
    _subject: Option<&str>,
    _kind: &str,
    _selected: bool,
    _outcome: Option<&str>,
) {
    #[cfg(feature = "gui-test-support")]
    {
        let kind = match _kind {
            "text" => crate::gui_test_support::GuiTestWidgetKind::TextInput,
            "radio" => crate::gui_test_support::GuiTestWidgetKind::Checkbox,
            "status" => crate::gui_test_support::GuiTestWidgetKind::Status,
            _ => crate::gui_test_support::GuiTestWidgetKind::Button,
        };
        crate::gui_test_support::register_response_with_outcome(
            _response,
            _id,
            "window.site_directed_mutagenesis",
            _subject,
            kind,
            _selected,
            _outcome,
        );
    }
}

impl Default for SiteDirectedMutagenesisUiState {
    fn default() -> Self {
        Self {
            open: false,
            template_seq_id: String::new(),
            position_1based: String::new(),
            reference_base: None,
            desired_base: 'A',
            constraints: SiteDirectedMutagenesisConstraints::default(),
            diagnostic_enzymes: String::new(),
            marker_search_enabled: false,
            marker_max_distance_bp: 20,
            marker_max_candidates: 12,
            selected_marker_rank: None,
            output_id: String::new(),
            preview: None,
            preview_candidate_limit: None,
            preview_signature: None,
            preview_mutation_revision: None,
            preview_template_sha256: None,
            status: String::new(),
            applied_signature: None,
            return_viewport: None,
        }
    }
}

impl SiteDirectedMutagenesisUiState {
    fn diagnostic_names(&self) -> Vec<String> {
        self.diagnostic_enzymes
            .split([',', ';', '\n'])
            .map(str::trim)
            .filter(|value| !value.is_empty())
            .map(str::to_string)
            .collect()
    }

    fn position_0based(&self, sequence_len: usize) -> Result<usize, String> {
        let position = self
            .position_1based
            .trim()
            .parse::<usize>()
            .map_err(|_| "Enter a whole-number position using the displayed 1-based forward-sequence coordinate".to_string())?;
        if position == 0 || position > sequence_len {
            return Err(format!(
                "Position must be between 1 and {sequence_len}; position 1 is engine coordinate 0 at the circular origin"
            ));
        }
        Ok(position - 1)
    }

    fn marker_policy(&self) -> SynonymousScreeningMarkerPolicy {
        SynonymousScreeningMarkerPolicy {
            enabled: self.marker_search_enabled,
            enzyme_names: self.diagnostic_names(),
            max_distance_from_snp_bp: self.marker_max_distance_bp,
            max_candidates: self.marker_max_candidates,
        }
    }

    fn selected_marker(&self) -> Option<SynonymousScreeningMarkerSelection> {
        let rank = self.selected_marker_rank?;
        let candidate = self
            .preview
            .as_ref()?
            .synonymous_screening_marker_plan
            .as_ref()?
            .candidates
            .iter()
            .find(|candidate| candidate.rank == rank)?;
        Some(SynonymousScreeningMarkerSelection {
            position_0based: candidate.position_0based,
            desired_base: candidate.desired_base,
            enzyme_name: candidate.enzyme.clone(),
        })
    }

    fn signature(&self) -> String {
        format!(
            "{}|{}|{}|{}|{}|{}|{}|{}|{}|{}|{}|{}|{}|{}",
            self.template_seq_id,
            self.position_1based.trim(),
            self.desired_base,
            self.constraints.min_primer_length_bp,
            self.constraints.max_primer_length_bp,
            self.constraints.target_tm_c,
            self.constraints.min_gc_fraction,
            self.constraints.max_gc_fraction,
            self.constraints.candidate_limit,
            self.diagnostic_enzymes,
            self.marker_search_enabled,
            self.marker_max_distance_bp,
            self.marker_max_candidates,
            self.output_id
        )
    }

    fn apply_signature(&self) -> String {
        format!(
            "{}|marker_rank={:?}",
            self.signature(),
            self.selected_marker_rank
        )
    }

    fn set_preview(&mut self, report: Option<SiteDirectedMutagenesisReport>) {
        if report.is_none() {
            self.preview_signature = None;
            self.preview_mutation_revision = None;
            self.preview_template_sha256 = None;
            self.selected_marker_rank = None;
        }
        self.preview_candidate_limit = report.as_ref().map(|_| self.constraints.candidate_limit);
        self.preview = report;
    }

    fn invalidate_if_edited(&mut self, before: &str) {
        if self.signature() != before {
            self.set_preview(None);
            self.applied_signature = None;
            self.status =
                "Inputs changed; run Preview again before creating a derived sequence.".into();
        }
    }
}

fn narrative_notices(notices: &[String]) -> impl Iterator<Item = &String> {
    notices.iter().filter(|&notice| {
        CandidateListDisclosure::from_notices(std::slice::from_ref(notice))
            == CandidateListDisclosure::NotReported
    })
}

fn render_candidate_count(
    ui: &mut Ui,
    title: &str,
    shown: usize,
    returned: usize,
    limit: Option<usize>,
    notices: &[String],
) {
    let mut line = format!("{title}: {shown} shown");
    if shown != returned {
        line.push_str(&format!(" · {returned} returned"));
    }
    if let Some(limit) = limit {
        line.push_str(&format!(" · reporting limit {limit}"));
    }
    ui.label(line);
    if CandidateListDisclosure::from_notices(notices) == CandidateListDisclosure::Truncated {
        ui.colored_label(
            ui.visuals().warn_fg_color,
            "Additional rows were omitted. The reporting limit is not evidence that no other solution exists.",
        );
    }
}

fn render_primer_metrics(ui: &mut Ui, details: String, primer: &MutagenicPrimerPair, model: &str) {
    ui.label(format!(
        "{details} · Estimated Tm {:.2} °C · GC {:.1}%",
        primer.tm_c,
        primer.gc_fraction * 100.0
    ));
    ui.small(if model.trim().is_empty() {
        "Tm model not reported."
    } else {
        model
    });
}

impl GENtleApp {
    pub(super) fn site_directed_mutagenesis_viewport_id() -> ViewportId {
        ViewportId::from_hash_of("GENtle QuikChange-style Mutagenesis Viewport")
    }

    pub(super) fn open_site_directed_mutagenesis_dialog(&mut self) {
        if self.site_directed_mutagenesis_ui.open {
            self.mark_window_open_or_focus(Self::site_directed_mutagenesis_viewport_id(), true);
            return;
        }
        let Ok((seq_id, selection)) = self.selected_sequence_context(true) else {
            self.app_status = "Cannot open QuikChange-style plasmid mutagenesis: focus a circular DNA sequence and select one base".into();
            return;
        };
        let Ok(engine) = self.engine.read() else {
            self.app_status = "Cannot open mutagenesis specialist while the project is busy".into();
            return;
        };
        let Some(dna) = engine.state().sequences.get(&seq_id) else {
            self.app_status =
                format!("Cannot open mutagenesis specialist: sequence '{seq_id}' was not found");
            return;
        };
        if !dna.is_circular() {
            self.app_status =
                "QuikChange-style whole-plasmid mutagenesis requires a circular DNA construct"
                    .into();
            return;
        }
        let selected_base = selection.and_then(|(start, end)| (end == start + 1).then_some(start));
        let sequence = dna.get_forward_string().to_ascii_uppercase();
        drop(engine);
        let return_viewport = self
            .find_open_sequence_viewport_id(&seq_id)
            .unwrap_or(ViewportId::ROOT);

        if self.site_directed_mutagenesis_ui.template_seq_id == seq_id
            && !self
                .site_directed_mutagenesis_ui
                .position_1based
                .trim()
                .is_empty()
        {
            self.site_directed_mutagenesis_ui.open = true;
            self.site_directed_mutagenesis_ui.return_viewport = Some(return_viewport);
            self.mark_window_open_or_focus(Self::site_directed_mutagenesis_viewport_id(), false);
            return;
        }

        let ui_state = &mut self.site_directed_mutagenesis_ui;
        ui_state.template_seq_id = seq_id.clone();
        ui_state.open = true;
        ui_state.return_viewport = Some(return_viewport);
        ui_state.set_preview(None);
        ui_state.applied_signature = None;
        if let Some(position) = selected_base.filter(|position| *position < sequence.len()) {
            ui_state.position_1based = (position + 1).to_string();
            ui_state.reference_base = sequence.as_bytes().get(position).map(|base| *base as char);
            ui_state.desired_base = ['A', 'C', 'G', 'T']
                .into_iter()
                .find(|base| Some(*base) != ui_state.reference_base)
                .unwrap_or('A');
            ui_state.status = format!(
                "Selected forward-sequence coordinate {} (engine coordinate {position}); choose the desired forward-sequence base.",
                position + 1
            );
        } else {
            ui_state.position_1based.clear();
            ui_state.reference_base = None;
            ui_state.status = "No single-base selection was available. Enter an explicit 1-based coordinate on the stored forward sequence; reverse-complement display does not reinterpret coordinates or alleles.".into();
        }
        ui_state.output_id = format!("{seq_id}_corrected");
        self.mark_window_open_or_focus(Self::site_directed_mutagenesis_viewport_id(), false);
    }

    fn mutagenesis_preview(&mut self) {
        let state = &self.site_directed_mutagenesis_ui;
        let Ok(engine) = self.engine.read() else {
            self.site_directed_mutagenesis_ui.status =
                "Project is busy; preview was not run".into();
            return;
        };
        let Some(dna) = engine.state().sequences.get(&state.template_seq_id) else {
            drop(engine);
            self.site_directed_mutagenesis_ui.status = "Template no longer exists".into();
            return;
        };
        let position = match state.position_0based(dna.len()) {
            Ok(value) => value,
            Err(error) => {
                drop(engine);
                self.site_directed_mutagenesis_ui.status = error;
                return;
            }
        };
        let diagnostics = state.diagnostic_names();
        let result = engine
            .preview_quikchange_style_plasmid_mutagenesis_with_marker(
                &state.template_seq_id,
                position,
                state.desired_base,
                &state.constraints,
                &diagnostics,
                &state.marker_policy(),
                None,
            )
            .and_then(|(report, _)| {
                let pin = engine.plasmid_template_binding_digest(&state.template_seq_id)?;
                Ok((report, pin))
            });
        let preview_mutation_revision = engine.mutation_revision();
        drop(engine);
        match result {
            Ok((report, pin)) => {
                let signature = self.site_directed_mutagenesis_ui.signature();
                let state = &mut self.site_directed_mutagenesis_ui;
                state.reference_base = Some(report.reference_base);
                state.selected_marker_rank = None;
                state.set_preview(Some(report));
                state.preview_signature = Some(signature);
                state.preview_mutation_revision = Some(preview_mutation_revision);
                state.preview_template_sha256 = Some(pin);
                state.status = "Read-only preview ready; project data, dirty state, journal and undo history were not changed.".into();
            }
            Err(error) => {
                self.site_directed_mutagenesis_ui.set_preview(None);
                self.site_directed_mutagenesis_ui.status = error.message;
            }
        }
    }

    fn apply_mutagenesis_design(&mut self) {
        let preview_signature = self.site_directed_mutagenesis_ui.signature();
        let signature = self.site_directed_mutagenesis_ui.apply_signature();
        if self
            .site_directed_mutagenesis_ui
            .preview_signature
            .as_deref()
            != Some(&preview_signature)
        {
            self.site_directed_mutagenesis_ui.status =
                "Run a current read-only preview before creating a derived sequence.".into();
            return;
        }
        if self
            .site_directed_mutagenesis_ui
            .applied_signature
            .as_deref()
            == Some(&signature)
        {
            self.site_directed_mutagenesis_ui.status = "This preview was already submitted; change inputs or undo before creating another design.".into();
            return;
        }
        let Ok(mut engine) = self.engine.write() else {
            self.site_directed_mutagenesis_ui.status =
                "Could not create the derived sequence; project state was left unchanged.".into();
            return;
        };
        let state = &self.site_directed_mutagenesis_ui;
        if state.preview_mutation_revision != Some(engine.mutation_revision()) {
            self.site_directed_mutagenesis_ui.status =
                "Project state changed after Preview; run a fresh read-only preview before creating a derived sequence.".into();
            return;
        }
        let Some(dna) = engine.state().sequences.get(&state.template_seq_id) else {
            self.site_directed_mutagenesis_ui.status = "Template no longer exists".into();
            return;
        };
        let Ok(position_0based) = state.position_0based(dna.len()) else {
            self.site_directed_mutagenesis_ui.status = "Position is no longer valid".into();
            return;
        };
        let op = Operation::QuikChangeStylePlasmidMutagenesis {
            template: state.template_seq_id.clone(),
            expected_template_sha256: state.preview_template_sha256.clone(),
            position_0based,
            desired_base: state.desired_base,
            constraints: state.constraints.clone(),
            diagnostic_enzyme_names: state.diagnostic_names(),
            synonymous_screening_marker_policy: state.marker_policy(),
            selected_synonymous_screening_marker: state.selected_marker(),
            output_id: Some(state.output_id.trim().to_string()).filter(|value| !value.is_empty()),
        };
        let result = engine.apply(op);
        drop(engine);
        match result {
            Ok(result) => {
                let output = result.created_seq_ids.first().cloned().unwrap_or_default();
                self.site_directed_mutagenesis_ui
                    .set_preview(result.site_directed_mutagenesis.map(|report| *report));
                self.site_directed_mutagenesis_ui.applied_signature = Some(signature);
                self.site_directed_mutagenesis_ui.status = format!(
                    "Created derived sequence-equivalent design '{output}'. Parent data were preserved; normal From/To lineage and one undo checkpoint were added."
                );
                self.refresh_root_engine_summary_cache();
            }
            Err(error) => {
                self.site_directed_mutagenesis_ui.status = error.message;
            }
        }
    }

    fn render_marker_comparison(
        &mut self,
        ui: &mut Ui,
        subject_scope: &str,
        report: &SiteDirectedMutagenesisReport,
    ) {
        let Some(plan) = &report.synonymous_screening_marker_plan else {
            return;
        };
        ui.group(|ui| {
            ui.heading("Requested SNP only vs SNP + synonymous screening marker");
            ui.strong(format!("Marker planner status: {}", plan.status.replace('_', " ")));
            ui.label(&plan.cds_context);
            ui.small(format!("Search bounds: ≤{} bp from the SNP; enzymes: {}",
                plan.max_distance_from_snp_bp,
                if plan.enzyme_names_scanned.is_empty() { "none".into() } else { plan.enzyme_names_scanned.join(", ") }));
            render_candidate_count(
                ui, "Marker candidates", plan.candidates.len(), plan.candidates.len(),
                Some(plan.max_candidates), &plan.limitations,
            );
            for limitation in narrative_notices(&plan.limitations) {
                ui.small(format!("Limitation: {limitation}"));
            }
            let snp_only = ui.radio_value(&mut self.site_directed_mutagenesis_ui.selected_marker_rank, None, "Requested SNP only");
            capture_mutagenesis(&snp_only, "mutagenesis.marker.snp_only", Some(subject_scope), "radio",
                self.site_directed_mutagenesis_ui.selected_marker_rank.is_none(), None);
            if plan.candidates.is_empty() {
                ui.colored_label(egui::Color32::YELLOW, "No eligible marker candidate was found in the stated bounds, or the CDS context is unsupported/ambiguous.");
            }
            for candidate in &plan.candidates {
                let selected = self.site_directed_mutagenesis_ui.selected_marker_rank == Some(candidate.rank);
                let response = ui.radio_value(
                    &mut self.site_directed_mutagenesis_ui.selected_marker_rank,
                    Some(candidate.rank),
                    format!("Candidate {}: position {} {}>{} · {} {}", candidate.rank,
                        candidate.position_0based + 1, candidate.reference_base, candidate.desired_base,
                        candidate.enzyme, candidate.change.replace('_', " ")),
                );
                capture_mutagenesis(&response, &format!("mutagenesis.marker.candidate.{}", candidate.rank),
                    Some(subject_scope), "radio", selected, Some(if candidate.practically_distinguishable { "useful" } else { "limited" }));
                ui.indent(("marker_candidate", candidate.rank), |ui| {
                    ui.label(format!("{} strand · {} codon {}: {}→{}; {}",
                        candidate.feature_label, candidate.strand, candidate.codon_number_1based,
                        candidate.snp_only_codon, candidate.snp_plus_marker_codon, candidate.synonymous_proof));
                    ui.label(format!("Whole plasmid sites (parent / SNP only / combined): {} / {} / {}",
                        candidate.parent_site_count, candidate.snp_only_site_count, candidate.combined_site_count));
                    ui.label(format!("Predicted circular digest fragments (bp): parent {:?}; SNP only {:?}; combined {:?}",
                        candidate.parent_fragment_lengths_bp, candidate.snp_only_fragment_lengths_bp,
                        candidate.combined_fragment_lengths_bp));
                    ui.label(format!("Practical exact-pattern difference: {} · score {}",
                        candidate.practically_distinguishable, candidate.score));
                    let pairs = &candidate.combined_primer_candidates;
                    render_candidate_count(
                        ui, "Combined primer pairs", pairs.len().min(1), pairs.len(),
                        self.site_directed_mutagenesis_ui.preview_candidate_limit, &candidate.warnings,
                    );
                    if let Some(primer) = pairs.first() {
                        render_primer_metrics(
                            ui,
                            format!("Best combined primer pair: {} bp · edit offsets {:?}",
                                primer.length_bp, primer.mutation_offsets_0based),
                            primer,
                            &report.primer_tm_model,
                        );
                        ui.monospace(format!("Forward 5′-{}-3′", primer.forward_sequence_5_to_3));
                        ui.monospace(format!("Reverse 5′-{}-3′", primer.reverse_sequence_5_to_3));
                        for warning in &primer.warnings { ui.colored_label(egui::Color32::YELLOW, format!("Primer warning: {warning}")); }
                    }
                    for basis in &candidate.ranking_basis { ui.small(format!("Ranking: {basis}")); }
                    for warning in narrative_notices(&candidate.warnings) {
                        ui.colored_label(ui.visuals().warn_fg_color, format!("Warning: {warning}"));
                    }
                });
            }
            ui.strong("Selection is read-only and reversible until Create derived sequence. No candidate is selected automatically.");
        });
    }

    fn render_mutagenesis_cartoon(
        &mut self,
        ui: &mut Ui,
        report: &SiteDirectedMutagenesisReport,
        subject_scope: &str,
    ) {
        let projection = project_quikchange_cartoon(report);
        ui.group(|ui| {
            ui.heading("Molecular cartoon — passive report projection");
            ui.small(format!(
                "Identity: {} · {}. Rendering, scrolling and hit-testing do not execute biology or change the project.",
                projection.operation_identity, projection.schema
            ));
            egui::ScrollArea::horizontal()
                .id_salt("mutagenesis_cartoon_scroll")
                .max_height(560.0)
                .show(ui, |ui| {
                    let image = ui.add(
                        egui::Image::from_bytes(
                            format!("bytes://{}.svg", projection.operation_identity),
                            projection.svg.clone().into_bytes(),
                        )
                        .max_height(520.0),
                    );
                    capture_mutagenesis(
                        &image,
                        "mutagenesis.cartoon.svg",
                        Some(subject_scope),
                        "image",
                        false,
                        Some("read_only"),
                    );
                });
            ui.collapsing("Cartoon targets", |ui| {
                let mut seen = std::collections::BTreeSet::new();
                let mut action = None;
                for hit in &projection.hits {
                    if !seen.insert(hit.semantic_id.clone()) {
                        continue;
                    }
                    let scope = match &hit.target {
                        QuikChangeCartoonTarget::Sequence { seq_id } => {
                            format!("sequence object: {seq_id}")
                        }
                        QuikChangeCartoonTarget::ReportField { path } => {
                            format!("report field: {path} (report-scoped; not a persisted sequence object)")
                        }
                    };
                    let response = ui.button(format!("{} — {}", hit.label, scope));
                    capture_mutagenesis(
                        &response,
                        &format!("mutagenesis.cartoon.target.{}", hit.semantic_id),
                        Some(subject_scope),
                        "button",
                        false,
                        Some("read_only"),
                    );
                    if response.clicked() {
                        action = Some((hit.label.clone(), hit.target.clone()));
                    }
                }
                if let Some((label, target)) = action {
                    match target {
                        QuikChangeCartoonTarget::Sequence { seq_id } => {
                            self.open_sequence_window(&seq_id);
                            self.site_directed_mutagenesis_ui.status =
                                format!("Cartoon target '{label}' opened real sequence object '{seq_id}'.");
                        }
                        QuikChangeCartoonTarget::ReportField { path } => {
                            self.site_directed_mutagenesis_ui.status = format!(
                                "Cartoon target '{label}' resolves to exact report field '{path}'; it is report-scoped and is not a persisted sequence object."
                            );
                        }
                    }
                }
            });
        });
    }

    fn render_mutagenesis_summary(ui: &mut Ui, report: &SiteDirectedMutagenesisReport) {
        ui.heading("Read-only prediction");
        ui.label(format!(
            "Substitution: position {} (forward sequence; engine coordinate {}) {}>{}",
            report.position_0based + 1,
            report.position_0based,
            report.reference_base,
            report.desired_base
        ));
        ui.strong(format!(
            "Predicted PCR product: {}",
            report.predicted_pcr_product_form
        ));
        ui.small("A materialized output is a sequence-equivalent design, not proof of an isolated or covalently closed plasmid.");

        for warning in narrative_notices(&report.warnings) {
            ui.colored_label(ui.visuals().warn_fg_color, format!("Warning: {warning}"));
        }
        if !report.nonclaims.is_empty() {
            ui.strong("Scientific nonclaims");
            for item in &report.nonclaims {
                ui.label(item);
            }
        }
    }

    fn render_mutagenesis_report(
        ui: &mut Ui,
        report: &SiteDirectedMutagenesisReport,
        candidate_limit: Option<usize>,
    ) {
        egui::CollapsingHeader::new("Candidate overlapping primer pairs (5′→3′)")
            .default_open(true)
            .show(ui, |ui| {
                render_candidate_count(
                    ui,
                    "Primer pairs",
                    report.candidates.len(),
                    report.candidates.len(),
                    candidate_limit,
                    &report.warnings,
                );
                for candidate in &report.candidates {
                    ui.group(|ui| {
                        ui.strong(format!(
                            "Rank {} · score {:.2}",
                            candidate.rank, candidate.score
                        ));
                        ui.monospace(format!(
                            "Forward  5′-{}-3′",
                            candidate.forward_sequence_5_to_3
                        ));
                        ui.monospace(format!(
                            "Reverse  5′-{}-3′",
                            candidate.reverse_sequence_5_to_3
                        ));
                        render_primer_metrics(
                            ui,
                            format!(
                                "Length {} bp · mutation offset {} (0-based within primer)",
                                candidate.length_bp, candidate.mutation_offset_0based
                            ),
                            candidate,
                            &report.primer_tm_model,
                        );
                        for warning in &candidate.warnings {
                            ui.colored_label(egui::Color32::YELLOW, format!("Warning: {warning}"));
                        }
                    });
                }
            });

        ui.collapsing("CDS consequences", |ui| {
            if report.cds_consequences.is_empty() && report.unresolved_cds_features.is_empty() {
                ui.label("No overlapping CDS consequence was reported.");
            }
            for row in &report.cds_consequences {
                let display = match row.consequence.as_str() {
                    "stop_gained" => "nonsense (stop gained)",
                    "stop_lost" => "stop lost",
                    other => other,
                };
                ui.label(format!(
                    "{} · {} strand · codon {}: {}→{}, {}→{} · {display}",
                    row.feature_label,
                    row.strand,
                    row.codon_number_1based,
                    row.reference_codon,
                    row.alternate_codon,
                    row.reference_amino_acid,
                    row.alternate_amino_acid
                ));
            }
            for label in &report.unresolved_cds_features {
                ui.colored_label(
                    egui::Color32::YELLOW,
                    format!("Unresolved overlapping CDS: {label}"),
                );
            }
        });

        ui.group(|ui| {
            ui.heading("DpnI parental-template-removal protocol step");
            let applicability = match report
                .dpni_parent_template_removal
                .methylation_applicability
            {
                MethylationApplicability::Applicable => "applicable",
                MethylationApplicability::NotApplicable => "not applicable",
                MethylationApplicability::Unknown => "unknown (default)",
            };
            ui.strong(format!(
                "Methylation-dependent applicability: {applicability}"
            ));
            ui.label(&report.dpni_parent_template_removal.applicability_basis);
            ui.label(&report.dpni_parent_template_removal.target);
            ui.small(&report.dpni_parent_template_removal.limitation);
        });

        ui.collapsing("Optional diagnostic restriction screening", |ui| {
            if report.diagnostic_restriction_changes.is_empty() { ui.label("No site-count change was reported for the selected diagnostic enzymes."); }
            for change in &report.diagnostic_restriction_changes {
                ui.label(format!("{} ({}): parent {} site(s) → predicted corrected design {} site(s)", change.enzyme, change.recognition_sequence, change.parent_site_count, change.corrected_site_count));
                ui.small(&change.interpretation);
            }
            ui.strong("A diagnostic screen neither performs nor proves the correction. DpnI is not a diagnostic-screen enzyme here.");
        });

        ui.group(|ui| {
            ui.heading("Sequencing verification required");
            ui.strong(&report.sequencing_verification.statement);
        });
    }

    fn render_site_directed_mutagenesis_contents(&mut self, ui: &mut Ui) {
        help_topics::button(ui, HelpTopic::Mutagenesis);
        #[cfg(feature = "gui-test-support")]
        let subject_scope = crate::gui_test_support::pseudonymous_subject_scope(&[self
            .site_directed_mutagenesis_ui
            .template_seq_id
            .as_str()]);
        #[cfg(not(feature = "gui-test-support"))]
        let subject_scope = String::new();
        #[cfg(feature = "gui-test-support")]
        crate::gui_test_support::register_rect(
            ui.ctx().clone(),
            "window.site_directed_mutagenesis",
            "window.site_directed_mutagenesis",
            Some(&subject_scope),
            crate::gui_test_support::GuiTestWidgetKind::Window,
            ui.max_rect(),
            true,
            true,
            true,
            Some(if self.site_directed_mutagenesis_ui.preview.is_some() {
                "ready"
            } else {
                "draft"
            }),
        );
        ui.horizontal_wrapped(|ui| {
            ui.heading("QuikChange-style plasmid SNP mutagenesis");
            if ui.button("Close").clicked() {
                self.site_directed_mutagenesis_ui.open = false;
            }
        });
        ui.label("Correct one nucleotide in a circular plasmid/construct with complementary overlapping primers. This is in-silico construct design, not genomic correction in cells.");
        ui.small("Coordinates and alleles always refer to the stored forward sequence. Position 1 is engine coordinate 0 at the circular origin. Showing a reverse-complement strand does not reinterpret either value.");
        ui.separator();

        let before = self.site_directed_mutagenesis_ui.signature();
        let state = &mut self.site_directed_mutagenesis_ui;
        ui.label(format!(
            "Template: {} (circular DNA)",
            state.template_seq_id
        ));
        ui.horizontal_wrapped(|ui| {
            ui.label("Position (1-based, forward sequence)");
            let position =
                ui.add(egui::TextEdit::singleline(&mut state.position_1based).desired_width(90.0));
            capture_mutagenesis(
                &position,
                "mutagenesis.position_1based",
                Some(&subject_scope),
                "text",
                false,
                None,
            );
            ui.label(format!(
                "Reference: {}",
                state
                    .reference_base
                    .map(|base| base.to_string())
                    .unwrap_or_else(|| "preview to resolve".into())
            ));
            ui.label("Desired forward-sequence base");
            for base in ['A', 'C', 'G', 'T'] {
                let response = ui.radio_value(&mut state.desired_base, base, base.to_string());
                let id = format!("mutagenesis.desired_base.{}", base.to_ascii_lowercase());
                capture_mutagenesis(
                    &response,
                    &id,
                    Some(&subject_scope),
                    "radio",
                    state.desired_base == base,
                    None,
                );
            }
        });
        ui.collapsing("Engine-owned primer constraints", |ui| {
            ui.horizontal_wrapped(|ui| {
                ui.label("Length min/max (bp)");
                ui.add(egui::DragValue::new(&mut state.constraints.min_primer_length_bp).range(3..=10_000));
                ui.add(egui::DragValue::new(&mut state.constraints.max_primer_length_bp).range(3..=10_000));
                ui.label("Target Tm (°C)");
                ui.add(egui::DragValue::new(&mut state.constraints.target_tm_c).speed(0.1));
            });
            ui.horizontal_wrapped(|ui| {
                ui.label("GC fraction min/max");
                ui.add(egui::DragValue::new(&mut state.constraints.min_gc_fraction).range(0.0..=1.0).speed(0.01));
                ui.add(egui::DragValue::new(&mut state.constraints.max_gc_fraction).range(0.0..=1.0).speed(0.01));
                ui.label("Candidate limit");
                ui.add(egui::DragValue::new(&mut state.constraints.candidate_limit).range(1..=100));
            });
            ui.small("Defaults: 25–45 bp, target 78 °C, GC 0.30–0.70, five candidates. The shared engine validates and scores them.");
        });
        ui.label("Diagnostic restriction enzymes (optional; comma-separated; DpnI is rejected)");
        let diagnostics = ui.add(
            egui::TextEdit::singleline(&mut state.diagnostic_enzymes).desired_width(f32::INFINITY),
        );
        capture_mutagenesis(
            &diagnostics,
            "mutagenesis.diagnostic_enzymes",
            Some(&subject_scope),
            "text",
            false,
            None,
        );
        ui.group(|ui| {
            let marker = ui.checkbox(
                &mut state.marker_search_enabled,
                "Search for an optional synonymous diagnostic marker",
            );
            capture_mutagenesis(
                &marker,
                "mutagenesis.marker_search_enabled",
                Some(&subject_scope),
                "radio",
                state.marker_search_enabled,
                None,
            );
            ui.add_enabled_ui(state.marker_search_enabled, |ui| {
                ui.horizontal_wrapped(|ui| {
                    ui.label("Maximum marker distance from SNP (bp)");
                    ui.add(egui::DragValue::new(&mut state.marker_max_distance_bp).range(1..=500));
                    ui.label("Marker candidate limit");
                    ui.add(egui::DragValue::new(&mut state.marker_max_candidates).range(1..=100));
                });
                ui.small("The comma-separated enzyme set above bounds the search. If empty, the engine uses its preferred diagnostic enzyme set. DpnI is always excluded.");
            });
        });
        ui.label("Derived sequence ID (optional hint)");
        let output =
            ui.add(egui::TextEdit::singleline(&mut state.output_id).desired_width(f32::INFINITY));
        capture_mutagenesis(
            &output,
            "mutagenesis.output_id",
            Some(&subject_scope),
            "text",
            false,
            None,
        );
        state.invalidate_if_edited(&before);

        ui.horizontal_wrapped(|ui| {
            let preview = ui.button("Preview (read-only)");
            capture_mutagenesis(
                &preview,
                "mutagenesis.preview",
                Some(&subject_scope),
                "button",
                false,
                None,
            );
            if preview.clicked() { self.mutagenesis_preview(); }
            let preview_signature = self.site_directed_mutagenesis_ui.signature();
            let apply_signature = self.site_directed_mutagenesis_ui.apply_signature();
            let revision_matches = self.engine.read().ok().is_some_and(|engine| {
                self.site_directed_mutagenesis_ui.preview_mutation_revision
                    == Some(engine.mutation_revision())
            });
            let enabled = self.site_directed_mutagenesis_ui.preview_signature.as_deref() == Some(&preview_signature)
                && revision_matches
                && self.site_directed_mutagenesis_ui.applied_signature.as_deref() != Some(&apply_signature);
            let apply = ui.add_enabled(enabled, egui::Button::new("Create derived sequence")).on_hover_text("The only action in this specialist that executes the mutating engine operation");
            capture_mutagenesis(
                &apply,
                "mutagenesis.apply",
                Some(&subject_scope),
                "button",
                false,
                Some(if enabled { "ready" } else { "blocked" }),
            );
            if apply.clicked() { self.apply_mutagenesis_design(); }
        });
        let status = ui.label(&self.site_directed_mutagenesis_ui.status);
        capture_mutagenesis(
            &status,
            "mutagenesis.status",
            Some(&subject_scope),
            "status",
            false,
            None,
        );
        if let Some(report) = self.site_directed_mutagenesis_ui.preview.clone() {
            Self::render_mutagenesis_summary(ui, &report);
            self.render_marker_comparison(ui, &subject_scope, &report);
            self.render_mutagenesis_cartoon(ui, &report, &subject_scope);
            Self::render_mutagenesis_report(
                ui,
                &report,
                self.site_directed_mutagenesis_ui.preview_candidate_limit,
            );
        }
    }

    pub(super) fn render_site_directed_mutagenesis_dialog(&mut self, ctx: &egui::Context) {
        if !self.site_directed_mutagenesis_ui.open {
            return;
        }
        let was_open = self.site_directed_mutagenesis_ui.open;
        let mut open = true;
        let viewport_id = Self::site_directed_mutagenesis_viewport_id();
        let spec = self.hosted_window_spec_for_viewport(
            "QuikChange-style plasmid mutagenesis",
            egui::Id::unique(("hosted_site_directed_mutagenesis_window", viewport_id)),
            viewport_id,
            Vec2::new(900.0, 700.0),
            Vec2::new(520.0, 360.0),
        );
        if ctx.embed_viewports() {
            crate::egui_compat::show_hosted_window(ctx, &spec, &mut open, |ui| {
                egui::ScrollArea::vertical()
                    .id_salt("mutagenesis_embedded_scroll")
                    .show(ui, |ui| self.render_site_directed_mutagenesis_contents(ui));
            });
        } else {
            let builder = crate::egui_compat::viewport_builder_for_hosted_window(&spec);
            ctx.show_viewport_immediate(viewport_id, builder, |ctx, class| {
                self.note_viewport_focus_if_active(ctx, viewport_id);
                if class == egui::ViewportClass::EmbeddedWindow {
                    crate::egui_compat::show_hosted_window(&mut *ctx, &spec, &mut open, |ui| {
                        egui::ScrollArea::vertical()
                            .id_salt("mutagenesis_embedded_scroll")
                            .show(ui, |ui| self.render_site_directed_mutagenesis_contents(ui));
                    });
                } else {
                    crate::egui_compat::show_central_panel(
                        &mut *ctx,
                        egui::CentralPanel::default(),
                        |ui| {
                            egui::ScrollArea::vertical()
                                .id_salt("mutagenesis_viewport_scroll")
                                .show(ui, |ui| self.render_site_directed_mutagenesis_contents(ui));
                        },
                    );
                    if Self::viewport_close_requested_or_shortcut(ctx) {
                        open = false;
                    }
                }
            });
        }
        self.clear_viewport_foreground_request_after_render(viewport_id);
        if ctx.input(|input| input.key_pressed(Key::Escape)) {
            open = false;
        }
        self.site_directed_mutagenesis_ui.open &= open;
        if was_open
            && !self.site_directed_mutagenesis_ui.open
            && let Some(viewport_id) = self.site_directed_mutagenesis_ui.return_viewport
        {
            self.queue_focus_viewport(viewport_id);
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn visible_origin_position_maps_to_engine_coordinate_zero() {
        let mut state = SiteDirectedMutagenesisUiState::default();
        state.position_1based = "1".into();
        assert_eq!(state.position_0based(100).unwrap(), 0);
        state.position_1based = "0".into();
        assert!(state.position_0based(100).is_err());
    }

    #[test]
    fn diagnostic_input_preserves_names_for_shared_engine_validation() {
        let mut state = SiteDirectedMutagenesisUiState::default();
        state.diagnostic_enzymes = "EcoRI, BamHI\nDpnI".into();
        assert_eq!(state.diagnostic_names(), ["EcoRI", "BamHI", "DpnI"]);
    }

    fn plasmid_app(sequence: &str) -> (GENtleApp, ViewportId) {
        let mut dna = DNAsequence::from_sequence(sequence).expect("DNA");
        dna.set_circular(true);
        let mut project = ProjectState::default();
        project.sequences.insert("plasmid".into(), dna.clone());
        let engine = Arc::new(RwLock::new(GentleEngine::from_state(project)));
        let viewport = ViewportId::from_hash_of("quikchange-test-plasmid");
        let mut window = crate::window::Window::new_dna(dna, "plasmid".into(), engine.clone());
        window.set_selection_range_0based(0, 1).expect("selection");
        let mut app = GENtleApp {
            engine,
            ..Default::default()
        };
        app.windows.insert(viewport, Arc::new(RwLock::new(window)));
        let key = GENtleApp::native_menu_key_for_viewport(viewport);
        app.native_window_key_to_viewport.insert(key, viewport);
        app.active_window_menu_key = Some(key);
        (app, viewport)
    }

    fn engine_snapshot(app: &GENtleApp) -> (serde_json::Value, u64, usize, usize, usize) {
        let engine = app.engine.read().unwrap();
        (
            serde_json::to_value(engine.state()).unwrap(),
            engine.mutation_revision(),
            engine.undo_available(),
            engine.redo_available(),
            engine.operation_log().len(),
        )
    }

    fn render_one_frame(app: &mut GENtleApp) -> Vec<String> {
        fn collect(shape: &egui::epaint::Shape, labels: &mut Vec<String>) {
            match shape {
                egui::epaint::Shape::Text(text) => labels.push(text.galley.job.text.clone()),
                egui::epaint::Shape::Vec(shapes) => {
                    for shape in shapes {
                        collect(shape, labels);
                    }
                }
                _ => {}
            }
        }

        let ctx = egui::Context::default();
        ctx.begin_pass(egui::RawInput {
            screen_rect: Some(egui::Rect::from_min_size(
                egui::Pos2::ZERO,
                egui::vec2(1200.0, 12000.0),
            )),
            ..Default::default()
        });
        crate::egui_compat::show_central_panel_for_test_context(
            &ctx,
            egui::CentralPanel::default(),
            |ui| app.render_site_directed_mutagenesis_contents(ui),
        );
        let mut labels = Vec::new();
        for clipped in crate::egui_compat::end_test_pass(&ctx).shapes {
            collect(&clipped.shape, &mut labels);
        }
        labels
    }

    fn primer_preview(min: usize, max: usize, limit: usize) -> GENtleApp {
        let (mut app, _) = plasmid_app(&"AACCGGTT".repeat(10));
        app.open_site_directed_mutagenesis_dialog();
        let constraints = &mut app.site_directed_mutagenesis_ui.constraints;
        constraints.min_primer_length_bp = min;
        constraints.max_primer_length_bp = max;
        constraints.candidate_limit = limit;
        app.mutagenesis_preview();
        assert!(app.site_directed_mutagenesis_ui.preview.is_some());
        app
    }

    #[test]
    fn preview_shows_the_report_model_beside_every_main_and_combined_tm() {
        // Previously the combined Tm was bare and the main Tm hidden in a closed section.
        let mut app = marker_app();
        app.mutagenesis_preview();
        let report = app.site_directed_mutagenesis_ui.preview.as_mut().unwrap();
        let model = "Model supplied by this report. Keep both sentences.";
        report.primer_tm_model = model.into();
        let expected = report.candidates.len()
            + report
                .synonymous_screening_marker_plan
                .as_ref()
                .unwrap()
                .candidates
                .len();
        let labels = render_one_frame(&mut app);
        let metrics: Vec<_> = labels
            .windows(2)
            .filter(|pair| pair[0].contains("Estimated Tm "))
            .collect();
        assert_eq!(metrics.len(), expected);
        assert!(metrics.iter().any(|pair| pair[0].starts_with("Length ")));
        assert!(
            metrics
                .iter()
                .any(|pair| pair[0].starts_with("Best combined primer pair:"))
        );
        assert!(metrics.iter().all(|pair| pair[1] == model));
    }

    #[test]
    fn short_primer_shows_the_generic_fallback_without_assigning_a_row_method() {
        // Previously the short-primer temperature omitted the fallback explanation.
        let mut app = primer_preview(7, 7, 1);
        let report = app.site_directed_mutagenesis_ui.preview.as_ref().unwrap();
        let primer = &report.candidates[0];
        assert_eq!(primer.length_bp, 7);
        let tm = format!("Estimated Tm {:.2} °C", primer.tm_c);
        let model = report.primer_tm_model.clone();
        assert!(
            model.contains(
                "Very short or ambiguous sequences fall back to the simple 2/4 estimate."
            )
        );
        let labels = render_one_frame(&mut app);
        assert!(
            labels
                .windows(2)
                .any(|pair| pair[0].contains(&tm) && pair[1] == model)
        );
        for label in labels.iter().filter(|label| label.as_str() != model) {
            assert!(
                !label.contains("Wallace")
                    && !label.contains("2/4")
                    && !label.contains("nearest-neighbor")
            );
        }
    }

    #[test]
    fn preview_keeps_warnings_and_nonclaims_visible_in_order_before_details() {
        // Previously warnings followed sequencing and nonclaims required a click.
        let mut app = marker_app();
        app.mutagenesis_preview();
        let report = app.site_directed_mutagenesis_ui.preview.as_mut().unwrap();
        report.warnings = vec![
            "Second alphabetically. Keep this too.".into(),
            "Another warning.".into(),
        ];
        report.nonclaims = vec![
            "Unverified. Preserve this sentence.".into(),
            "Also unknown.".into(),
        ];
        let labels = render_one_frame(&mut app);
        let position = |s: &str| labels.iter().position(|label| label == s).unwrap();
        let order = [
            "Read-only prediction",
            "Warning: Second alphabetically. Keep this too.",
            "Warning: Another warning.",
            "Scientific nonclaims",
            "Unverified. Preserve this sentence.",
            "Also unknown.",
            "Requested SNP only vs SNP + synonymous screening marker",
            "Molecular cartoon — passive report projection",
            "Candidate overlapping primer pairs (5′→3′)",
        ]
        .map(position);
        assert!(order.windows(2).all(|pair| pair[0] < pair[1]));
    }

    #[test]
    fn preview_report_ranks_across_lengths_are_stable_under_truncation() {
        let rows = |limit| {
            let mut app = primer_preview(25, 26, limit);
            app.site_directed_mutagenesis_ui
                .preview
                .take()
                .unwrap()
                .candidates
        };
        let full = rows(2);
        assert_eq!(full.len(), 2);
        let (first, second) = (&full[0], &full[1]);
        let mut lengths = [first.length_bp, second.length_bp];
        lengths.sort_unstable();
        assert_eq!(lengths, [25, 26]);
        assert_eq!((first.rank, second.rank), (1, 2));
        assert!(
            first.score > second.score
                || (first.score == second.score && first.length_bp < second.length_bp)
        );
        assert_eq!(rows(2), full);
        assert_eq!(rows(1).as_slice(), &full[..1]);
    }

    const OMISSION: &str = "Additional rows were omitted. The reporting limit is not evidence that no other solution exists.";

    #[test]
    fn preview_discloses_only_actual_main_list_omissions_at_the_list() {
        // Previously neither list had a count and the truncated one leaked a token at the end.
        for (max, omitted) in [(25, false), (26, true)] {
            let mut app = primer_preview(25, max, 1);
            let labels = render_one_frame(&mut app);
            let count = labels
                .iter()
                .position(|s| s == "Primer pairs: 1 shown · reporting limit 1")
                .unwrap();
            assert_eq!(
                labels[count - 1],
                "Candidate overlapping primer pairs (5′→3′)"
            );
            assert_eq!(labels[count + 1] == OMISSION, omitted);
            assert_eq!(
                labels.iter().filter(|s| s.as_str() == OMISSION).count(),
                usize::from(omitted)
            );
            assert!(
                !labels
                    .iter()
                    .any(|s| s.contains("candidate_list_truncated:"))
            );
        }
    }

    #[test]
    fn marker_limitations_and_combined_omissions_stay_with_their_own_lists() {
        // Previously both marker limitations and combined warnings printed the wire prefix.
        let mut app = marker_app();
        app.site_directed_mutagenesis_ui
            .constraints
            .min_primer_length_bp = 16;
        app.site_directed_mutagenesis_ui.constraints.candidate_limit = 3;
        app.mutagenesis_preview();
        let report = app.site_directed_mutagenesis_ui.preview.as_mut().unwrap();
        assert_eq!(
            CandidateListDisclosure::from_notices(&report.warnings),
            CandidateListDisclosure::NotReported
        );
        let plan = report.synonymous_screening_marker_plan.as_mut().unwrap();
        plan.max_candidates = 2;
        plan.limitations = vec!["One limitation. Preserve its punctuation!".into()];
        CandidateListDisclosure::Truncated.write_to(&mut plan.limitations);
        let mut first = plan.candidates[0].clone();
        assert_eq!(first.combined_primer_candidates.len(), 3);
        CandidateListDisclosure::Truncated.write_to(&mut first.warnings);
        let mut second = first.clone();
        second.rank = 2;
        CandidateListDisclosure::NotReported.write_to(&mut second.warnings);
        plan.candidates = vec![first, second];
        let labels = render_one_frame(&mut app);
        let joined = labels.join("\n");
        assert!(!joined.contains("candidate_list_truncated:"));
        assert!(joined.contains(&format!("Marker candidates: 2 shown · reporting limit 2\n{OMISSION}\nLimitation: One limitation. Preserve its punctuation!")));
        let combined = "Combined primer pairs: 1 shown · 3 returned · reporting limit 3";
        let mut rows = joined.split(combined).skip(1);
        assert!(rows.next().unwrap().starts_with(&format!("\n{OMISSION}")));
        assert!(
            rows.next()
                .unwrap()
                .starts_with("\nBest combined primer pair:")
        );
        assert!(rows.next().is_none());
        assert_eq!(joined.matches(OMISSION).count(), 2);
    }

    #[test]
    fn retained_preview_uses_its_own_limit_until_invalidated() {
        // Previously the list had no limit and the only available value was the live editor.
        let mut app = primer_preview(25, 26, 3);
        let before = app.site_directed_mutagenesis_ui.signature();
        app.site_directed_mutagenesis_ui.constraints.candidate_limit = 8;
        let text = render_one_frame(&mut app).join("\n");
        assert!(text.contains("Primer pairs: 2 shown · reporting limit 3"));
        assert!(!text.contains("reporting limit 8"));
        // Normal in-frame edits still invalidate the preview and block apply.
        let state = &mut app.site_directed_mutagenesis_ui;
        state.invalidate_if_edited(&before);
        assert!(state.preview.is_none() && state.preview_candidate_limit.is_none());
        assert!(state.preview_template_sha256.is_none());
        app.mutagenesis_preview();
        assert!(
            render_one_frame(&mut app)
                .join("\n")
                .contains("Primer pairs: 2 shown · reporting limit 8")
        );
    }

    #[test]
    fn quiet_preview_adds_no_warning_or_omission_line() {
        // Previously a clean result stayed silent about omissions. Keep that silence.
        let mut app = primer_preview(25, 25, 2);
        let report = app.site_directed_mutagenesis_ui.preview.as_ref().unwrap();
        assert!(report.warnings.is_empty() && report.candidates[0].warnings.is_empty());
        let text = render_one_frame(&mut app).join("\n");
        assert!(text.contains("Primer pairs: 1 shown · reporting limit 2"));
        assert!(!text.contains("Warning:") && !text.contains("omitted"));
        assert!(!text.contains("no other solution") && !text.contains("complete list"));
    }

    #[test]
    fn opening_from_selected_origin_uses_forward_coordinate_and_is_read_only() {
        let (mut app, viewport) = plasmid_app(&"AACCGGTT".repeat(10));
        let before = engine_snapshot(&app);
        app.open_site_directed_mutagenesis_dialog();
        assert!(app.site_directed_mutagenesis_ui.open);
        assert_eq!(
            app.site_directed_mutagenesis_ui.return_viewport,
            Some(viewport)
        );
        assert_eq!(app.site_directed_mutagenesis_ui.position_1based, "1");
        assert_eq!(app.site_directed_mutagenesis_ui.reference_base, Some('A'));
        assert!(
            app.site_directed_mutagenesis_ui
                .status
                .contains("engine coordinate 0")
        );
        assert_eq!(engine_snapshot(&app), before);
    }

    #[test]
    fn close_and_reopen_same_subject_preserves_draft_and_preview() {
        let (mut app, _) = plasmid_app(&"AACCGGTT".repeat(10));
        app.open_site_directed_mutagenesis_dialog();
        app.site_directed_mutagenesis_ui.desired_base = 'T';
        app.mutagenesis_preview();
        let signature = app.site_directed_mutagenesis_ui.preview_signature.clone();
        let preview = app.site_directed_mutagenesis_ui.preview.clone();
        app.site_directed_mutagenesis_ui.open = false;
        app.open_site_directed_mutagenesis_dialog();
        assert!(app.site_directed_mutagenesis_ui.open);
        assert_eq!(
            app.site_directed_mutagenesis_ui.preview_signature,
            signature
        );
        assert_eq!(app.site_directed_mutagenesis_ui.preview, preview);
    }

    #[test]
    fn preview_and_one_render_frame_leave_project_revision_dirty_and_history_unchanged() {
        let (mut app, _) = plasmid_app(&"AACCGGTT".repeat(10));
        app.open_site_directed_mutagenesis_dialog();
        app.site_directed_mutagenesis_ui.desired_base = 'T';
        app.site_directed_mutagenesis_ui
            .constraints
            .min_primer_length_bp = 25;
        app.site_directed_mutagenesis_ui
            .constraints
            .max_primer_length_bp = 25;
        app.site_directed_mutagenesis_ui.constraints.candidate_limit = 2;
        let before = engine_snapshot(&app);
        let dirty_before = app.is_project_dirty();
        app.mutagenesis_preview();
        let report = app
            .site_directed_mutagenesis_ui
            .preview
            .as_ref()
            .expect("preview");
        assert_eq!(report.position_0based, 0);
        assert_eq!(
            report
                .dpni_parent_template_removal
                .methylation_applicability,
            MethylationApplicability::Unknown
        );
        assert!(
            report
                .predicted_pcr_product_form
                .contains("nicked circular")
        );
        assert!(report.sequencing_verification.required);
        assert!(!report.nonclaims.is_empty());
        assert_eq!(engine_snapshot(&app), before);
        assert_eq!(app.is_project_dirty(), dirty_before);

        render_one_frame(&mut app);
        assert_eq!(engine_snapshot(&app), before);
        assert_eq!(app.is_project_dirty(), dirty_before);
    }

    #[test]
    fn ordinary_locus_preview_shows_cds_consequence_and_diagnostic_change() {
        let sequence = "AAAAGAATTTAAAACCCCGGGG".repeat(3);
        let (mut app, _) = plasmid_app(&sequence);
        app.engine
            .write()
            .unwrap()
            .state_mut()
            .sequences
            .get_mut("plasmid")
            .unwrap()
            .features_mut()
            .push(gb_io::seq::Feature {
                kind: "CDS".into(),
                location: gb_io::seq::Location::simple_range(0, 21),
                qualifiers: vec![("label".into(), Some("ordinary CDS".into()))],
            });
        app.open_site_directed_mutagenesis_dialog();
        app.site_directed_mutagenesis_ui.position_1based = "10".into();
        app.site_directed_mutagenesis_ui.desired_base = 'C';
        app.site_directed_mutagenesis_ui.diagnostic_enzymes = "EcoRI".into();
        app.site_directed_mutagenesis_ui
            .constraints
            .min_primer_length_bp = 25;
        app.site_directed_mutagenesis_ui
            .constraints
            .max_primer_length_bp = 25;
        let before = engine_snapshot(&app);
        app.mutagenesis_preview();
        let report = app
            .site_directed_mutagenesis_ui
            .preview
            .as_ref()
            .expect("preview");
        assert!(
            report
                .cds_consequences
                .iter()
                .any(|row| row.feature_label == "ordinary CDS" && row.consequence == "stop_lost")
        );
        assert!(
            report
                .diagnostic_restriction_changes
                .iter()
                .any(|row| row.enzyme == "EcoRI"
                    && row.parent_site_count == 0
                    && row.corrected_site_count == 1)
        );
        assert!(report.sequencing_verification.required);
        render_one_frame(&mut app);
        assert_eq!(engine_snapshot(&app), before);
    }

    #[test]
    fn dpni_diagnostic_is_rejected_without_state_change() {
        let (mut app, _) = plasmid_app(&"AACCGGTT".repeat(10));
        app.open_site_directed_mutagenesis_dialog();
        app.site_directed_mutagenesis_ui.desired_base = 'T';
        app.site_directed_mutagenesis_ui.diagnostic_enzymes = "DpnI".into();
        let before = engine_snapshot(&app);
        app.mutagenesis_preview();
        assert!(app.site_directed_mutagenesis_ui.preview.is_none());
        assert!(
            app.site_directed_mutagenesis_ui
                .status
                .contains("methylation context")
        );
        assert_eq!(engine_snapshot(&app), before);
    }

    #[test]
    fn explicit_create_adds_derived_lineage_and_supports_undo_redo() {
        let (mut app, _) = plasmid_app(&"AACCGGTT".repeat(10));
        app.open_site_directed_mutagenesis_dialog();
        app.site_directed_mutagenesis_ui.desired_base = 'T';
        app.site_directed_mutagenesis_ui.output_id = "corrected".into();
        app.mutagenesis_preview();
        let before = engine_snapshot(&app);
        app.apply_mutagenesis_design();
        let engine = app.engine.read().unwrap();
        assert_eq!(
            engine.state().sequences["plasmid"]
                .get_forward_string()
                .as_bytes()[0],
            b'A'
        );
        assert_eq!(
            engine.state().sequences["corrected"]
                .get_forward_string()
                .as_bytes()[0],
            b'T'
        );
        assert!(engine.mutation_revision() > before.1);
        assert_eq!(engine.undo_available(), before.2 + 1);
        let parent_node = &engine.state().lineage.seq_to_node["plasmid"];
        let child_node = &engine.state().lineage.seq_to_node["corrected"];
        assert!(
            engine
                .state()
                .lineage
                .edges
                .iter()
                .any(|edge| &edge.from_node_id == parent_node && &edge.to_node_id == child_node)
        );
        let report = app.site_directed_mutagenesis_ui.preview.as_ref().unwrap();
        assert_eq!(report.output_seq_id.as_deref(), Some("corrected"));
        drop(engine);

        app.engine.write().unwrap().undo_last_operation().unwrap();
        assert!(
            !app.engine
                .read()
                .unwrap()
                .state()
                .sequences
                .contains_key("corrected")
        );
        app.engine.write().unwrap().redo_last_operation().unwrap();
        assert_eq!(
            app.engine.read().unwrap().state().sequences["corrected"]
                .get_forward_string()
                .as_bytes()[0],
            b'T'
        );
    }

    #[test]
    fn project_mutation_after_preview_blocks_apply_until_repreview() {
        let sequence = "GAGTTCAAACCCGAATTCGAGTTCAAACCC";
        let (mut app, _) = plasmid_app(sequence);
        app.open_site_directed_mutagenesis_dialog();
        app.site_directed_mutagenesis_ui.position_1based = "1".into();
        app.site_directed_mutagenesis_ui.desired_base = 'C';
        app.site_directed_mutagenesis_ui
            .constraints
            .min_primer_length_bp = 9;
        app.site_directed_mutagenesis_ui
            .constraints
            .max_primer_length_bp = sequence.len();
        app.site_directed_mutagenesis_ui.output_id = "stale_preview".into();
        app.mutagenesis_preview();
        let preview_revision = app
            .site_directed_mutagenesis_ui
            .preview_mutation_revision
            .expect("preview revision");
        let constraints = app.site_directed_mutagenesis_ui.constraints.clone();
        app.engine
            .write()
            .unwrap()
            .apply(Operation::QuikChangeStylePlasmidMutagenesis {
                template: "plasmid".into(),
                expected_template_sha256: None,
                position_0based: 6,
                desired_base: 'G',
                constraints,
                diagnostic_enzyme_names: vec![],
                synonymous_screening_marker_policy: SynonymousScreeningMarkerPolicy::default(),
                selected_synonymous_screening_marker: None,
                output_id: Some("other_edit".into()),
            })
            .unwrap();
        assert_ne!(
            app.engine.read().unwrap().mutation_revision(),
            preview_revision
        );
        app.apply_mutagenesis_design();
        assert!(
            !app.engine
                .read()
                .unwrap()
                .state()
                .sequences
                .contains_key("stale_preview")
        );
        assert!(
            app.site_directed_mutagenesis_ui
                .status
                .contains("changed after Preview")
        );
    }

    fn marker_app() -> GENtleApp {
        let sequence = "GAGTTCAAACCCGAATTC";
        let (mut app, _) = plasmid_app(sequence);
        app.engine
            .write()
            .unwrap()
            .state_mut()
            .sequences
            .get_mut("plasmid")
            .unwrap()
            .features_mut()
            .push(gb_io::seq::Feature {
                kind: "CDS".into(),
                location: gb_io::seq::Location::simple_range(0, sequence.len() as i64),
                qualifiers: vec![("label".into(), Some("marker_cds".into()))],
            });
        app.open_site_directed_mutagenesis_dialog();
        app.site_directed_mutagenesis_ui.position_1based = "7".into();
        app.site_directed_mutagenesis_ui.desired_base = 'G';
        app.site_directed_mutagenesis_ui.diagnostic_enzymes = "EcoRI".into();
        app.site_directed_mutagenesis_ui.marker_search_enabled = true;
        app.site_directed_mutagenesis_ui.marker_max_distance_bp = 8;
        app.site_directed_mutagenesis_ui
            .constraints
            .min_primer_length_bp = 9;
        app.site_directed_mutagenesis_ui
            .constraints
            .max_primer_length_bp = sequence.len();
        app.site_directed_mutagenesis_ui.output_id = "combined".into();
        app
    }

    #[test]
    fn stale_preview_pin_surfaces_engine_refusal_even_with_matching_revision() {
        let mut app = marker_app();
        app.mutagenesis_preview();
        let state = &mut app.site_directed_mutagenesis_ui;
        let pin = state.preview_template_sha256.clone().expect("preview pin");
        let plan = state
            .preview
            .as_ref()
            .unwrap()
            .synonymous_screening_marker_plan
            .as_ref()
            .unwrap();
        state.selected_marker_rank = Some(plan.candidates[0].rank);

        // Simulate a revision collision after a change elsewhere in the source.
        let current = {
            let mut engine = app.engine.write().unwrap();
            let source = engine.state_mut().sequences.get_mut("plasmid").unwrap();
            let mut bases = source.get_forward_string();
            let last = bases.pop().unwrap();
            bases.push(if last == 'A' { 'C' } else { 'A' });
            *source = source.clone_with_replaced_sequence(&bases);
            state.preview_mutation_revision = Some(engine.mutation_revision());
            engine.plasmid_template_binding_digest("plasmid").unwrap()
        };
        assert_ne!(pin, current);
        let before = engine_snapshot(&app);
        app.apply_mutagenesis_design();
        assert_eq!(engine_snapshot(&app), before);
        let status = app.site_directed_mutagenesis_ui.status.clone();
        assert!(status.contains("digest mismatch"), "{status}");
        assert!(status.contains(&format!("expected {pin}, found {current}")));
        assert!(render_one_frame(&mut app).contains(&status));
    }

    #[test]
    fn marker_selection_is_read_only_reversible_explicit_and_double_submit_safe() {
        let mut app = marker_app();
        let before = engine_snapshot(&app);
        let dirty_before = app.is_project_dirty();
        app.mutagenesis_preview();
        let rank = app
            .site_directed_mutagenesis_ui
            .preview
            .as_ref()
            .unwrap()
            .synonymous_screening_marker_plan
            .as_ref()
            .unwrap()
            .candidates
            .iter()
            .find(|candidate| candidate.position_0based == 2 && candidate.desired_base == 'A')
            .unwrap()
            .rank;
        assert_eq!(app.site_directed_mutagenesis_ui.selected_marker_rank, None);
        app.site_directed_mutagenesis_ui.selected_marker_rank = Some(rank);
        render_one_frame(&mut app);
        assert_eq!(engine_snapshot(&app), before);
        assert_eq!(app.is_project_dirty(), dirty_before);
        app.site_directed_mutagenesis_ui.selected_marker_rank = None;
        assert!(app.site_directed_mutagenesis_ui.selected_marker().is_none());
        app.site_directed_mutagenesis_ui.selected_marker_rank = Some(rank);
        assert_eq!(
            app.site_directed_mutagenesis_ui
                .selected_marker()
                .unwrap()
                .position_0based,
            2
        );

        let expected = app
            .engine
            .read()
            .unwrap()
            .plasmid_template_binding_digest("plasmid")
            .unwrap();
        assert_eq!(
            app.site_directed_mutagenesis_ui
                .preview_template_sha256
                .as_ref(),
            Some(&expected)
        );
        app.apply_mutagenesis_design();
        {
            let engine = app.engine.read().unwrap();
            assert!(matches!(
                &engine.operation_log().last().unwrap().op,
                Operation::QuikChangeStylePlasmidMutagenesis {
                    expected_template_sha256: Some(pin),
                    selected_synonymous_screening_marker: Some(_),
                    ..
                } if pin == &expected
            ));
        }
        assert_eq!(
            app.engine.read().unwrap().state().sequences["combined"].get_forward_string(),
            "GAATTCGAACCCGAATTC"
        );
        let after_first = engine_snapshot(&app);
        app.apply_mutagenesis_design();
        assert_eq!(engine_snapshot(&app), after_first);
        assert!(
            app.site_directed_mutagenesis_ui
                .status
                .contains("already submitted")
        );
    }
}
