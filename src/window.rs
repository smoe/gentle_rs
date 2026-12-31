//! Generic GUI window abstraction.

use crate::{dna_sequence::DNAsequence, engine::GentleEngine, window_dna::WindowDna};
use eframe::egui;
use std::sync::{Arc, RwLock};

#[derive(Clone, Debug)]
pub enum Window {
    Dna(WindowDna),
}

impl Window {
    pub fn new_dna(dna: DNAsequence, seq_id: String, engine: Arc<RwLock<GentleEngine>>) -> Self {
        Self::Dna(WindowDna::new(dna, seq_id, engine))
    }

    pub fn new_dna_lazy(seq_id: String, engine: Arc<RwLock<GentleEngine>>) -> Self {
        Self::Dna(WindowDna::new_lazy(seq_id, engine))
    }

    pub fn update(&mut self, ctx: &egui::Context) {
        match self {
            Self::Dna(window) => window.update(ctx),
        }
    }

    pub fn update_embedded(&mut self, ui: &mut egui::Ui) {
        match self {
            Self::Dna(window) => window.update_embedded(ui),
        }
    }

    pub fn update_auxiliary_windows_only(&mut self, ctx: &egui::Context) {
        match self {
            Self::Dna(window) => window.update_auxiliary_windows_only(ctx),
        }
    }

    pub fn name(&self) -> String {
        match self {
            Self::Dna(window) => window.name(),
        }
    }

    pub(crate) fn open_window_registry_signature(&self) -> Option<u64> {
        match self {
            Self::Dna(window) => window.open_window_registry_signature(),
        }
    }

    pub fn set_pool_context(&mut self, pool_seq_ids: Vec<String>) {
        match self {
            Self::Dna(window) => window.set_pool_context(pool_seq_ids),
        }
    }

    pub fn enable_compact_lane_layout(&mut self) {
        match self {
            Self::Dna(window) => window.enable_compact_lane_layout(),
        }
    }

    pub fn focus_dotplot_analysis(&mut self, dotplot_id: &str) {
        match self {
            Self::Dna(window) => window.focus_dotplot_analysis(dotplot_id),
        }
    }

    pub fn focus_flexibility_track_analysis(&mut self, track_id: &str) {
        match self {
            Self::Dna(window) => window.focus_flexibility_track_analysis(track_id),
        }
    }

    pub fn focus_cryptic_splicing_screen(&mut self) {
        match self {
            Self::Dna(window) => window.focus_cryptic_splicing_screen(),
        }
    }

    pub fn focus_genomic_region_manager(&mut self) {
        match self {
            Self::Dna(window) => window.focus_genomic_region_manager(),
        }
    }

    pub(crate) fn apply_splicing_expert_intent(
        &mut self,
        action: crate::engine_shell::UiIntentAction,
        feature_id: usize,
    ) -> Result<String, String> {
        match self {
            Self::Dna(window) => window.apply_splicing_expert_intent(action, feature_id),
        }
    }

    pub(crate) fn set_tss_view(&mut self, enabled: bool) -> Result<(), String> {
        match self {
            Self::Dna(window) => window.set_tss_view(enabled),
        }
    }

    pub(crate) fn queue_tss_profile(&mut self, path: std::path::PathBuf) -> Result<(), String> {
        match self {
            Self::Dna(window) => window.queue_tss_profile(path),
        }
    }

    pub(crate) fn queue_tss_local_score(
        &mut self,
        request: crate::tss_sequence_view::TssLocalScoreRequest,
    ) -> Result<(), String> {
        match self {
            Self::Dna(window) => window.queue_tss_local_score(request),
        }
    }

    pub(crate) fn focus_tata_boxes(&mut self) {
        match self {
            Self::Dna(window) => window.focus_tata_boxes(),
        }
    }
    pub(crate) fn focus_tss_view(&mut self) {
        match self {
            Self::Dna(window) => window.focus_tss_view(),
        }
    }

    pub(crate) fn focus_heatmap_probe(
        &mut self,
        target: crate::engine::gene_probe_navigation::ProbeFocus,
    ) {
        match self {
            Self::Dna(window) => window.focus_heatmap_probe(target),
        }
    }

    pub(crate) fn focus_project_search_feature(&mut self, index: usize, sha256: String) {
        match self {
            Self::Dna(window) => window.focus_project_search_feature(index, sha256),
        }
    }

    pub(crate) fn focus_tss_inventory(&mut self) {
        match self {
            Self::Dna(window) => window.focus_tss_inventory(),
        }
    }

    #[cfg(test)]
    pub(crate) fn tss_inventory_workspace_open_or_pending(&self) -> bool {
        match self {
            Self::Dna(window) => window.tss_inventory_workspace_open_or_pending(),
        }
    }

    #[cfg(test)]
    pub(crate) fn tata_workspace_open_or_pending(&self) -> bool {
        match self {
            Self::Dna(window) => window.tata_workspace_open_or_pending(),
        }
    }

    pub fn focus_primer_design_report(&mut self, report_id: &str) {
        match self {
            Self::Dna(window) => window.focus_primer_design_report(report_id),
        }
    }

    pub fn focus_primer_specificity_report(&mut self, report_id: &str) {
        match self {
            Self::Dna(window) => window.focus_primer_specificity_report(report_id),
        }
    }

    pub fn focus_rna_read_report(&mut self, report_id: &str) {
        match self {
            Self::Dna(window) => window.focus_rna_read_report(report_id),
        }
    }

    pub fn focus_qpcr_design_report(&mut self, report_id: &str) {
        match self {
            Self::Dna(window) => window.focus_qpcr_design_report(report_id),
        }
    }

    pub fn focus_restriction_cloning_handoff_report(&mut self, report_id: &str) {
        match self {
            Self::Dna(window) => window.focus_restriction_cloning_handoff_report(report_id),
        }
    }

    pub fn focus_sequencing_confirmation_report(&mut self, report_id: &str) {
        match self {
            Self::Dna(window) => window.focus_sequencing_confirmation_report(report_id),
        }
    }

    pub fn focus_construct_reasoning_graph(&mut self, graph_id: &str) {
        match self {
            Self::Dna(window) => window.focus_construct_reasoning_graph(graph_id),
        }
    }

    pub fn focus_uniprot_projection_expert(
        &mut self,
        projection_id: &str,
        protein_feature_filter: gentle_protocol::ProteinFeatureFilter,
    ) {
        match self {
            Self::Dna(window) => {
                window.focus_uniprot_projection_expert(projection_id, protein_feature_filter)
            }
        }
    }

    pub fn focus_transcript_protein_expert(&mut self, transcript_id_filter: Option<&str>) {
        match self {
            Self::Dna(window) => window.focus_transcript_protein_expert(transcript_id_filter),
        }
    }

    pub fn focus_ensembl_entry_protein_expert(
        &mut self,
        transcript_id_filter: Option<&str>,
        entry_id: &str,
        protein_feature_filter: gentle_protocol::ProteinFeatureFilter,
    ) {
        match self {
            Self::Dna(window) => window.focus_ensembl_entry_protein_expert(
                transcript_id_filter,
                entry_id,
                protein_feature_filter,
            ),
        }
    }

    pub fn sequence_id(&self) -> Option<String> {
        match self {
            Self::Dna(window) => window.sequence_id(),
        }
    }

    pub fn is_sequence_opening(&self) -> bool {
        match self {
            Self::Dna(window) => window.is_opening(),
        }
    }

    pub fn sequence_opening_phase(&self) -> &'static str {
        match self {
            Self::Dna(window) => window.opening_phase(),
        }
    }

    pub fn sequence_open_error(&self) -> Option<&str> {
        match self {
            Self::Dna(window) => window.deferred_load_error(),
        }
    }

    #[cfg(test)]
    pub(crate) fn mark_sequence_first_content_painted_for_tests(&mut self) {
        match self {
            Self::Dna(window) => window.mark_first_content_painted_for_tests(),
        }
    }

    pub fn selection_range_0based(&self) -> Option<(usize, usize)> {
        match self {
            Self::Dna(window) => window.selection_range_0based(),
        }
    }

    pub fn focus_feature_location_editor(&mut self, feature_index: Option<usize>) {
        match self {
            Self::Dna(window) => window.focus_feature_location_editor(feature_index),
        }
    }

    pub fn close_feature_location_editor(&mut self) -> bool {
        match self {
            Self::Dna(window) => window.close_feature_location_editor(),
        }
    }

    pub fn close_genomic_region_manager(&mut self) -> bool {
        match self {
            Self::Dna(window) => window.close_genomic_region_manager(),
        }
    }

    pub fn genomic_region_manager_is_open(&self) -> bool {
        match self {
            Self::Dna(window) => window.genomic_region_manager_is_open(),
        }
    }

    pub fn genomic_region_manager_focus_is_pending(&self) -> bool {
        match self {
            Self::Dna(window) => window.genomic_region_manager_focus_is_pending(),
        }
    }

    pub fn feature_location_editor_is_open(&self) -> bool {
        match self {
            Self::Dna(window) => window.feature_location_editor_is_open(),
        }
    }

    pub fn set_selection_range_0based(
        &mut self,
        start: usize,
        end_exclusive: usize,
    ) -> Result<(), String> {
        match self {
            Self::Dna(window) => window.set_selection_range_0based(start, end_exclusive),
        }
    }

    pub fn collect_open_auxiliary_window_entries(&self) -> Vec<(egui::ViewportId, String, String)> {
        match self {
            Self::Dna(window) => window.collect_open_auxiliary_window_entries(),
        }
    }

    pub(crate) fn collect_open_auxiliary_window_entries_with_help(
        &self,
    ) -> Vec<(egui::ViewportId, String, String, crate::app::help_topics::HelpTopic)> {
        match self {
            Self::Dna(window) => window.collect_open_auxiliary_window_entries_with_help(),
        }
    }

    pub fn has_open_auxiliary_windows(&self) -> bool {
        match self {
            Self::Dna(window) => window.has_open_auxiliary_windows(),
        }
    }

    pub fn embedded_auxiliary_window_layer_id(
        &self,
        viewport_id: egui::ViewportId,
    ) -> Option<egui::LayerId> {
        match self {
            Self::Dna(window) => window.embedded_auxiliary_window_layer_id(viewport_id),
        }
    }

    pub fn request_focus_auxiliary_window(&mut self, viewport_id: egui::ViewportId) -> bool {
        match self {
            Self::Dna(window) => window.request_focus_auxiliary_window(viewport_id),
        }
    }

    pub fn render_pcr_designer_specialist(&mut self, ui: &mut egui::Ui, ctx: &egui::Context) {
        match self {
            Self::Dna(window) => window.render_pcr_designer_specialist(ui, ctx),
        }
    }

    pub fn render_sequencing_confirmation_specialist(
        &mut self,
        ui: &mut egui::Ui,
        ctx: &egui::Context,
    ) {
        match self {
            Self::Dna(window) => window.render_sequencing_confirmation_specialist(ui, ctx),
        }
    }

    pub fn refresh_from_engine_settings(&mut self) {
        match self {
            Self::Dna(window) => window.refresh_from_engine_settings(),
        }
    }

    pub fn refresh_from_engine_state(&mut self) {
        match self {
            Self::Dna(window) => window.refresh_from_engine_state(),
        }
    }

    pub fn take_close_requested(&mut self) -> bool {
        match self {
            Self::Dna(window) => window.take_close_requested(),
        }
    }

    pub fn set_window_scope_id(&mut self, scope_id: String) {
        match self {
            Self::Dna(window) => window.set_window_scope_id(scope_id),
        }
    }

    #[cfg(test)]
    pub(crate) fn seed_rna_read_mapping_window_for_tests(
        &mut self,
        seq_id: &str,
        feature_id: usize,
        group_label: &str,
    ) {
        match self {
            Self::Dna(window) => {
                window.seed_rna_read_mapping_window_for_tests(seq_id, feature_id, group_label)
            }
        }
    }

    #[cfg(test)]
    pub(crate) fn seed_splicing_expert_window_for_tests(
        &mut self,
        seq_id: &str,
        feature_id: usize,
        group_label: &str,
    ) {
        match self {
            Self::Dna(window) => {
                window.seed_splicing_expert_window_for_tests(seq_id, feature_id, group_label)
            }
        }
    }

    #[cfg(test)]
    pub(crate) fn seed_variant_followup_window_for_tests(
        &mut self,
        seq_id: &str,
        feature_id: usize,
        gene_label: &str,
    ) {
        match self {
            Self::Dna(window) => {
                window.seed_variant_followup_window_for_tests(seq_id, feature_id, gene_label)
            }
        }
    }

    #[cfg(test)]
    pub(crate) fn splicing_expert_focus_requested_for_tests(&self) -> bool {
        match self {
            Self::Dna(window) => window.splicing_expert_focus_requested_for_tests(),
        }
    }

    #[cfg(test)]
    pub(crate) fn rna_read_mapping_focus_requested_for_tests(&self) -> bool {
        match self {
            Self::Dna(window) => window.rna_read_mapping_focus_requested_for_tests(),
        }
    }

    #[cfg(test)]
    pub(crate) fn variant_followup_focus_requested_for_tests(&self) -> bool {
        match self {
            Self::Dna(window) => window.variant_followup_focus_requested_for_tests(),
        }
    }
}
